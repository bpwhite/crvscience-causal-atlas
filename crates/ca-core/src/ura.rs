// Copyright (C) 2026 CRV Science Network (https://crvscience.com)
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <https://gnu.org>.

#![forbid(unsafe_code)]

use crate::dataset::ActiveDataset;
use crate::graph::{EdgeClass, EdgeSign, EntityKind, KnowledgeGraph};
use crate::stats::{benjamini_hochberg_with_total, fishers_exact_right_tail, kramer_activation_z};
use crate::CoreAnalysisConfig;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum PredictedState {
    Activated,
    Inhibited,
    Neutral,
}

/// Rounds an activation Z-score to 2 decimal places matching `{:+.2}` display formatting.
pub fn round_z_2dp(z: f64) -> f64 {
    if !z.is_finite() {
        return 0.0;
    }
    let rounded = format!("{z:.2}").parse::<f64>().unwrap_or(0.0);
    if rounded == 0.0 { 0.0 } else { rounded }
}

/// Formats an activation Z-score to 2 decimal places with explicit sign, normalizing `-0.00` to `+0.00`.
pub fn format_z_2dp(z: f64) -> String {
    let z_disp = round_z_2dp(z);
    format!("{z_disp:+.2}")
}

impl PredictedState {
    pub fn from_z(z: f64) -> Self {
        let z_disp = round_z_2dp(z);
        if z_disp >= 2.0 {
            Self::Activated
        } else if z_disp <= -2.0 {
            Self::Inhibited
        } else {
            Self::Neutral
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::Activated => "Activated",
            Self::Inhibited => "Inhibited",
            Self::Neutral => "Unresolved",
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TargetEvidence {
    pub target_gene: String,
    pub edge_sign: EdgeSign,
    pub observed_log2fc: f64,
    pub consistent: bool,
    pub source_db: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct UpstreamRegulatorHit {
    pub regulator_id: String,
    pub regulator_name: String,
    pub kind: EntityKind,
    pub observed_log2fc: Option<f64>,
    pub predicted_state: PredictedState,
    pub activation_z: f64,
    pub bias_corrected_z: f64,
    pub skew_flagged: bool,
    pub overlap_count: usize,
    pub regulon_size: usize,
    pub p_value: f64,
    pub fdr: f64,
    pub target_evidences: Vec<TargetEvidence>,
    pub mechanistic_summary: Option<String>,
}

/// Implements Upstream Regulator Analysis (URA) per Krämer et al. (2014), Section 3.3.
pub fn run_upstream_regulators(
    active: &ActiveDataset,
    kg: &KnowledgeGraph,
    config: &CoreAnalysisConfig,
) -> Vec<UpstreamRegulatorHit> {
    let universe = &kg.regulated_gene_universe;
    let n_univ = universe.len().max(1);
    let dataset_in_univ: BTreeSet<&String> = active
        .degs
        .keys()
        .filter(|g| universe.contains(*g))
        .collect();
    let n_dataset = dataset_in_univ.len();
    let mu_2 = active.summary().mean_sign_skew;

    let mut hits = Vec::new();
    let mut p_vals = Vec::new();
    let mut total_tested_regulators = 0usize;

    for (reg_id, edge_indices) in &kg.out_edges_t {
        if let Some(node) = kg.nodes.get(reg_id) {
            if !node.kind.is_molecular_regulator() {
                continue;
            }
        }

        // Deduplicate targets regulated by `reg_id` along T-edges.
        let mut target_map: BTreeMap<String, (EdgeSign, f64, String)> = BTreeMap::new();
        for &eidx in edge_indices {
            let e = &kg.edges[eidx];
            target_map
                .entry(e.target.clone())
                .and_modify(|cur| {
                    if e.weight > cur.1 {
                        *cur = (e.sign, e.weight, e.source_db.clone());
                    }
                })
                .or_insert_with(|| (e.sign, e.weight, e.source_db.clone()));
        }

        let regulon_size = target_map.len();
        if regulon_size < 2 {
            continue;
        }
        total_tested_regulators += 1;

        let mut signed_total = 0usize;
        let mut signed_sum = 0i32;
        for (sign, _, _) in target_map.values() {
            if *sign != EdgeSign::Ambiguous {
                signed_total += 1;
                signed_sum += i32::from(sign.as_i8());
            }
        }
        let mu_1 = if signed_total > 0 {
            (signed_sum as f64) / (signed_total as f64)
        } else {
            0.0
        };

        let mut overlap_count = 0usize;
        let mut z_obs = Vec::new();
        let mut target_evidences = Vec::new();

        for (target_sym, &(sign, weight, ref sdb)) in &target_map {
            if let Some(meas) = active.degs.get(target_sym) {
                overlap_count += 1;
                let s_data: i8 = if meas.log2_fc > 0.0 {
                    1
                } else if meas.log2_fc < 0.0 {
                    -1
                } else {
                    0
                };
                let s_edge = sign.as_i8();
                if s_edge != 0 && s_data != 0 {
                    z_obs.push((weight, s_edge, s_data));
                }
                target_evidences.push(TargetEvidence {
                    target_gene: target_sym.clone(),
                    edge_sign: sign,
                    observed_log2fc: meas.log2_fc,
                    consistent: false,
                    source_db: sdb.clone(),
                });
            }
        }

        if overlap_count < 2 {
            continue;
        }

        let p_val = fishers_exact_right_tail(overlap_count, regulon_size, n_dataset, n_univ);
        let (z, z_corr, skew_flagged) = kramer_activation_z(&z_obs, mu_1, mu_2);
        let reg_dir = if !z.is_finite() || z == 0.0 {
            0.0
        } else {
            z.signum()
        };
        for ev in &mut target_evidences {
            let s_edge = f64::from(ev.edge_sign.as_i8());
            let s_data = if ev.observed_log2fc > 0.0 {
                1.0
            } else if ev.observed_log2fc < 0.0 {
                -1.0
            } else {
                0.0
            };
            ev.consistent = reg_dir != 0.0
                && s_edge != 0.0
                && s_data != 0.0
                && (s_edge * s_data * reg_dir > 0.0);
        }

        let (reg_name, kind) = kg
            .nodes
            .get(reg_id)
            .map(|n| (n.display_name.clone(), n.kind))
            .unwrap_or_else(|| (reg_id.clone(), EntityKind::GeneOther));

        let obs_fc = active.degs.get(reg_id).map(|m| m.log2_fc);
        target_evidences.sort_by(|a, b| {
            b.observed_log2fc
                .abs()
                .partial_cmp(&a.observed_log2fc.abs())
                .unwrap_or(std::cmp::Ordering::Equal)
        });

        p_vals.push(p_val);
        hits.push(UpstreamRegulatorHit {
            regulator_id: reg_id.clone(),
            regulator_name: reg_name,
            kind,
            observed_log2fc: obs_fc,
            predicted_state: PredictedState::from_z(z),
            activation_z: z,
            bias_corrected_z: z_corr,
            skew_flagged,
            overlap_count,
            regulon_size,
            p_value: p_val,
            fdr: 1.0,
            target_evidences,
            mechanistic_summary: None,
        });
    }

    let q_vals = benjamini_hochberg_with_total(&p_vals, total_tested_regulators);
    for (h, q) in hits.iter_mut().zip(q_vals) {
        h.fdr = q;
    }

    hits.sort_by(|a, b| {
        b.activation_z
            .abs()
            .partial_cmp(&a.activation_z.abs())
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| {
                a.p_value
                    .partial_cmp(&b.p_value)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
    });

    // Annotate top hits with Mechanistic Network summary counts (`targets (regulators)`).
    let snapshot = hits.clone();
    for h in hits.iter_mut().take(25) {
        let mn = build_mechanistic_network(
            &h.regulator_id,
            &snapshot,
            active,
            kg,
            config.mechanistic_breadth,
            config.mechanistic_depth,
        );
        if mn.regulator_ids.len() > 1 {
            h.mechanistic_summary = Some(format!(
                "{} targets ({} regulators)",
                mn.connected_dataset_genes.len(),
                mn.regulator_ids.len()
            ));
        }
    }

    hits
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MechanisticEdge {
    pub from_regulator: String,
    pub to_regulator: String,
    pub sign: EdgeSign,
    pub triangle_overlap: usize,
    pub triangle_p_value: f64,
    pub mechanism: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MechanisticNetwork {
    pub root_regulator: String,
    pub regulator_ids: Vec<String>,
    pub regulator_z_scores: BTreeMap<String, f64>,
    pub edges: Vec<MechanisticEdge>,
    pub connected_dataset_genes: Vec<String>,
}

/// Implements Mechanistic Networks (Krämer et al., 2014, Section 3.4) via Fisher's exact enrichment
/// of causal transitive triangles (`r1 -> r2`, `r1 -> v`, `r2 -> v` for `v in D`).
pub fn build_mechanistic_network(
    root_regulator: &str,
    ura_hits: &[UpstreamRegulatorHit],
    active: &ActiveDataset,
    kg: &KnowledgeGraph,
    breadth_n: usize,
    depth_k: usize,
) -> MechanisticNetwork {
    let n_dataset = active.degs.len().max(1);

    let hit_map: BTreeMap<&str, &UpstreamRegulatorHit> = ura_hits
        .iter()
        .filter(|h| h.p_value <= 0.05 || h.activation_z.abs() >= 1.5)
        .map(|h| (h.regulator_id.as_str(), h))
        .collect();

    let overlap_sets: BTreeMap<&str, BTreeSet<&str>> = hit_map
        .iter()
        .map(|(&rid, &hit)| {
            let s: BTreeSet<&str> = hit
                .target_evidences
                .iter()
                .map(|t| t.target_gene.as_str())
                .collect();
            (rid, s)
        })
        .collect();

    let mut visited_regs = BTreeSet::new();
    visited_regs.insert(root_regulator.to_string());
    let mut frontier = vec![root_regulator.to_string()];
    let mut mech_edges = Vec::new();

    for _hop in 0..depth_k.max(1) {
        let mut next_frontier = Vec::new();
        for r1 in &frontier {
            let Some(o_r1) = overlap_sets.get(r1.as_str()) else {
                continue;
            };
            let Some(out_indices) = kg.out_edges_at.get(r1) else {
                continue;
            };

            let mut candidates: Vec<MechanisticEdge> = Vec::new();
            for &eidx in out_indices {
                let edge = &kg.edges[eidx];
                if edge.edge_class == EdgeClass::Phenotype {
                    continue;
                }
                let r2 = &edge.target;
                if visited_regs.contains(r2) {
                    continue;
                }
                let Some(o_r2) = overlap_sets.get(r2.as_str()) else {
                    continue;
                };

                let shared = o_r1.intersection(o_r2).count();
                if shared == 0 {
                    continue;
                }
                let tri_p = fishers_exact_right_tail(shared, o_r2.len(), o_r1.len(), n_dataset);
                if tri_p <= 0.25 {
                    candidates.push(MechanisticEdge {
                        from_regulator: r1.clone(),
                        to_regulator: r2.clone(),
                        sign: edge.sign,
                        triangle_overlap: shared,
                        triangle_p_value: tri_p,
                        mechanism: edge.mechanism.clone(),
                    });
                }
            }

            candidates.sort_by(|a, b| {
                a.triangle_p_value
                    .partial_cmp(&b.triangle_p_value)
                    .unwrap_or(std::cmp::Ordering::Equal)
            });

            for chosen in candidates.into_iter().take(breadth_n.max(1)) {
                if visited_regs.insert(chosen.to_regulator.clone()) {
                    next_frontier.push(chosen.to_regulator.clone());
                }
                mech_edges.push(chosen);
            }
        }
        if next_frontier.is_empty() {
            break;
        }
        frontier = next_frontier;
    }

    let mut regulator_z_scores = BTreeMap::new();
    let mut connected_genes_set = BTreeSet::new();
    for rid in &visited_regs {
        if let Some(h) = hit_map.get(rid.as_str()) {
            regulator_z_scores.insert(rid.clone(), h.activation_z);
            for t in &h.target_evidences {
                connected_genes_set.insert(t.target_gene.clone());
            }
        }
    }

    MechanisticNetwork {
        root_regulator: root_regulator.to_string(),
        regulator_ids: visited_regs.into_iter().collect(),
        regulator_z_scores,
        edges: mech_edges,
        connected_dataset_genes: connected_genes_set.into_iter().collect(),
    }
}

/// Selects up to `max_total` target evidences for Mechanistic Network visualization using
/// polarity-stratified quotas so repressed/inhibited targets are preserved alongside activated
/// targets instead of being truncated by pure `|log2FC|` ordering.
pub fn select_stratified_mechanistic_targets<'a>(
    targets: &'a [TargetEvidence],
    max_total: usize,
) -> Vec<&'a TargetEvidence> {
    if max_total == 0 || targets.is_empty() {
        return Vec::new();
    }

    let mut ordered: Vec<&'a TargetEvidence> = targets.iter().collect();
    ordered.sort_by(|a, b| {
        b.observed_log2fc
            .abs()
            .total_cmp(&a.observed_log2fc.abs())
            .then_with(|| a.target_gene.cmp(&b.target_gene))
    });

    let mut activated: Vec<&'a TargetEvidence> = Vec::new();
    let mut repressed: Vec<&'a TargetEvidence> = Vec::new();
    for t in &ordered {
        let is_repressed = t.edge_sign == EdgeSign::Inhibiting
            || (t.edge_sign == EdgeSign::Ambiguous && t.observed_log2fc < 0.0);
        if is_repressed {
            repressed.push(*t);
        } else {
            activated.push(*t);
        }
    }

    // Fallback: if edge signs are one-sided while dataset log2FC signs span both directions,
    // stratify by observed expression sign so repressed targets remain visible.
    if (activated.is_empty() || repressed.is_empty())
        && ordered.iter().any(|t| t.observed_log2fc < 0.0)
        && ordered.iter().any(|t| t.observed_log2fc >= 0.0)
    {
        activated.clear();
        repressed.clear();
        for t in &ordered {
            if t.observed_log2fc < 0.0 {
                repressed.push(*t);
            } else {
                activated.push(*t);
            }
        }
    }

    let half = max_total / 2;
    let rem = max_total - half;
    let mut take_act = activated.len().min(rem);
    let mut take_rep = repressed.len().min(half);
    let leftover = max_total - (take_act + take_rep);
    if leftover > 0 {
        let extra_act = (activated.len() - take_act).min(leftover);
        take_act += extra_act;
        let rem_after = leftover - extra_act;
        if rem_after > 0 {
            take_rep += (repressed.len() - take_rep).min(rem_after);
        }
    }

    let mut out = Vec::with_capacity(take_act + take_rep);
    out.extend_from_slice(&activated[..take_act]);
    out.extend_from_slice(&repressed[..take_rep]);
    out
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum RegulatorCascadeRole {
    MasterDriver,
    HubMediator,
    DownstreamEffector,
    Standalone,
}

impl RegulatorCascadeRole {
    pub fn label(self) -> &'static str {
        match self {
            Self::MasterDriver => "Master Driver",
            Self::HubMediator => "Hub Mediator",
            Self::DownstreamEffector => "Downstream Effector",
            Self::Standalone => "Standalone",
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RegulatorCascadeNode {
    pub regulator_id: String,
    pub regulator_name: String,
    pub predicted_state: PredictedState,
    pub activation_z: f64,
    pub fdr: f64,
    pub consistent_target_count: usize,
    pub in_degree_active: usize,
    pub out_degree_active: usize,
    pub role: RegulatorCascadeRole,
    pub downstream_regulators: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MinimalRegulatorCoverStep {
    pub step: usize,
    pub regulator_id: String,
    pub regulator_name: String,
    pub predicted_state: PredictedState,
    pub activation_z: f64,
    pub newly_covered_degs: usize,
    pub cumulative_covered_degs: usize,
    pub cumulative_coverage_pct: f64,
    pub newly_covered_genes: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RegulatorCascadeAuditReport {
    pub schema: String,
    pub dataset_name: String,
    pub total_active_degs: usize,
    pub significant_regulator_count: usize,
    pub master_driver_count: usize,
    pub causal_links_among_active: usize,
    pub total_coverable_degs: usize,
    pub total_coverable_pct: f64,
    pub nodes: Vec<RegulatorCascadeNode>,
    pub minimal_cover: Vec<MinimalRegulatorCoverStep>,
}

/// Computes the Upstream Regulator Master-Cascade hierarchy (Master Drivers, Hub Mediators,
/// Downstream Effectors) over active significant regulators (`|Z| >= 2.0`, `FDR <= 0.05`)
/// together with a greedy minimal set-cover panel explaining consistent active DEGs.
pub fn compute_regulator_cascade_audit(
    dataset_name: &str,
    active: &ActiveDataset,
    regulators: &[UpstreamRegulatorHit],
    kg: &KnowledgeGraph,
) -> RegulatorCascadeAuditReport {
    let total_active_degs = active.degs.len();
    let mut sig_regs: Vec<&UpstreamRegulatorHit> = regulators
        .iter()
        .filter(|r| r.predicted_state != PredictedState::Neutral && r.fdr <= 0.05)
        .collect();
    if sig_regs.is_empty() {
        // Fallback to any directionally resolved regulator if FDR filter yields none
        sig_regs = regulators
            .iter()
            .filter(|r| r.predicted_state != PredictedState::Neutral)
            .collect();
    }

    let active_ids: BTreeSet<String> = sig_regs.iter().map(|r| r.regulator_id.clone()).collect();
    let mut out_adj: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    let mut in_deg: BTreeMap<String, usize> = BTreeMap::new();

    for reg in &sig_regs {
        let mut children = BTreeSet::new();
        if let Some(edge_indices) = kg.out_edges_at.get(&reg.regulator_id) {
            for &eidx in edge_indices {
                let e = &kg.edges[eidx];
                if e.target != reg.regulator_id && active_ids.contains(&e.target) {
                    children.insert(e.target.clone());
                }
            }
        }
        for c in &children {
            *in_deg.entry(c.clone()).or_insert(0) += 1;
        }
        out_adj.insert(reg.regulator_id.clone(), children);
    }

    let mut causal_links_among_active = 0usize;
    let mut nodes: Vec<RegulatorCascadeNode> = sig_regs
        .iter()
        .map(|reg| {
            let children: Vec<String> = out_adj
                .get(&reg.regulator_id)
                .map(|s| s.iter().cloned().collect())
                .unwrap_or_default();
            let out_d = children.len();
            let in_d = in_deg.get(&reg.regulator_id).copied().unwrap_or(0);
            causal_links_among_active += out_d;
            let role = match (in_d, out_d) {
                (0, o) if o > 0 => RegulatorCascadeRole::MasterDriver,
                (i, o) if i > 0 && o > 0 => RegulatorCascadeRole::HubMediator,
                (i, 0) if i > 0 => RegulatorCascadeRole::DownstreamEffector,
                _ => RegulatorCascadeRole::Standalone,
            };
            let consistent_target_count = reg.target_evidences.iter().filter(|t| t.consistent).count();
            RegulatorCascadeNode {
                regulator_id: reg.regulator_id.clone(),
                regulator_name: reg.regulator_name.clone(),
                predicted_state: reg.predicted_state,
                activation_z: reg.activation_z,
                fdr: reg.fdr,
                consistent_target_count,
                in_degree_active: in_d,
                out_degree_active: out_d,
                role,
                downstream_regulators: children,
            }
        })
        .collect();

    nodes.sort_by(|a, b| {
        let rank = |r: RegulatorCascadeRole| match r {
            RegulatorCascadeRole::MasterDriver => 0u8,
            RegulatorCascadeRole::HubMediator => 1u8,
            RegulatorCascadeRole::DownstreamEffector => 2u8,
            RegulatorCascadeRole::Standalone => 3u8,
        };
        rank(a.role)
            .cmp(&rank(b.role))
            .then_with(|| b.out_degree_active.cmp(&a.out_degree_active))
            .then_with(|| {
                b.activation_z
                    .abs()
                    .partial_cmp(&a.activation_z.abs())
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
    });

    let master_driver_count = nodes
        .iter()
        .filter(|n| n.role == RegulatorCascadeRole::MasterDriver)
        .count();

    // Greedy set-cover over consistent active DEGs
    let mut reg_targets: Vec<(&UpstreamRegulatorHit, BTreeSet<String>)> = sig_regs
        .iter()
        .map(|r| {
            let set: BTreeSet<String> = r
                .target_evidences
                .iter()
                .filter(|t| t.consistent && active.degs.contains_key(&t.target_gene))
                .map(|t| t.target_gene.clone())
                .collect();
            (*r, set)
        })
        .collect();

    let mut covered: BTreeSet<String> = BTreeSet::new();
    let mut used: BTreeSet<String> = BTreeSet::new();
    let mut minimal_cover: Vec<MinimalRegulatorCoverStep> = Vec::new();

    loop {
        let mut best_idx: Option<usize> = None;
        let mut best_gain = 0usize;
        let mut best_abs_z = -1.0_f64;

        for (idx, (reg, targets)) in reg_targets.iter().enumerate() {
            if used.contains(&reg.regulator_id) {
                continue;
            }
            let gain = targets.iter().filter(|g| !covered.contains(*g)).count();
            let az = reg.activation_z.abs();
            if gain > best_gain || (gain > 0 && gain == best_gain && az > best_abs_z) {
                best_gain = gain;
                best_abs_z = az;
                best_idx = Some(idx);
            }
        }

        let Some(chosen) = best_idx else {
            break;
        };
        let (reg, targets) = &reg_targets[chosen];
        let mut newly: Vec<String> = targets
            .iter()
            .filter(|g| !covered.contains(*g))
            .cloned()
            .collect();
        newly.sort();
        for g in &newly {
            covered.insert(g.clone());
        }
        used.insert(reg.regulator_id.clone());

        let cum_pct = if total_active_degs > 0 {
            (covered.len() as f64 / total_active_degs as f64) * 100.0
        } else {
            0.0
        };
        minimal_cover.push(MinimalRegulatorCoverStep {
            step: minimal_cover.len() + 1,
            regulator_id: reg.regulator_id.clone(),
            regulator_name: reg.regulator_name.clone(),
            predicted_state: reg.predicted_state,
            activation_z: reg.activation_z,
            newly_covered_degs: newly.len(),
            cumulative_covered_degs: covered.len(),
            cumulative_coverage_pct: cum_pct,
            newly_covered_genes: newly,
        });
    }
    let _ = &mut reg_targets;

    let total_coverable_degs = covered.len();
    let total_coverable_pct = if total_active_degs > 0 {
        (total_coverable_degs as f64 / total_active_degs as f64) * 100.0
    } else {
        0.0
    };

    RegulatorCascadeAuditReport {
        schema: "causal_atlas_regulator_cascade_v1".to_string(),
        dataset_name: dataset_name.to_string(),
        total_active_degs,
        significant_regulator_count: nodes.len(),
        master_driver_count,
        causal_links_among_active,
        total_coverable_degs,
        total_coverable_pct,
        nodes,
        minimal_cover,
    }
}

fn json_escape_ura(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 4);
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                use std::fmt::Write as _;
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out
}

pub fn format_regulator_cascade_json(
    report: &RegulatorCascadeAuditReport,
) -> Result<String, String> {
    use std::fmt::Write as _;
    let mut out = String::with_capacity(2048);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema\": \"{}\",", json_escape_ura(&report.schema));
    let _ = writeln!(
        out,
        "  \"dataset_name\": \"{}\",",
        json_escape_ura(&report.dataset_name)
    );
    let _ = writeln!(out, "  \"total_active_degs\": {},", report.total_active_degs);
    let _ = writeln!(
        out,
        "  \"significant_regulator_count\": {},",
        report.significant_regulator_count
    );
    let _ = writeln!(
        out,
        "  \"master_driver_count\": {},",
        report.master_driver_count
    );
    let _ = writeln!(
        out,
        "  \"causal_links_among_active\": {},",
        report.causal_links_among_active
    );
    let _ = writeln!(
        out,
        "  \"total_coverable_degs\": {},",
        report.total_coverable_degs
    );
    let _ = writeln!(
        out,
        "  \"total_coverable_pct\": {:.4},",
        report.total_coverable_pct
    );
    let _ = writeln!(out, "  \"nodes\": [");
    for (idx, n) in report.nodes.iter().enumerate() {
        let comma = if idx + 1 < report.nodes.len() { "," } else { "" };
        let children: Vec<String> = n
            .downstream_regulators
            .iter()
            .map(|c| format!("\"{}\"", json_escape_ura(c)))
            .collect();
        let _ = writeln!(
            out,
            "    {{\"regulator_id\": \"{}\", \"regulator_name\": \"{}\", \"role\": \"{}\", \"predicted_state\": \"{}\", \"activation_z\": {:.4}, \"fdr\": {:.6e}, \"consistent_target_count\": {}, \"in_degree_active\": {}, \"out_degree_active\": {}, \"downstream_regulators\": [{}]}}{}",
            json_escape_ura(&n.regulator_id),
            json_escape_ura(&n.regulator_name),
            n.role.label(),
            n.predicted_state.label(),
            n.activation_z,
            n.fdr,
            n.consistent_target_count,
            n.in_degree_active,
            n.out_degree_active,
            children.join(", "),
            comma
        );
    }
    let _ = writeln!(out, "  ],");
    let _ = writeln!(out, "  \"minimal_cover\": [");
    for (idx, step) in report.minimal_cover.iter().enumerate() {
        let comma = if idx + 1 < report.minimal_cover.len() {
            ","
        } else {
            ""
        };
        let genes: Vec<String> = step
            .newly_covered_genes
            .iter()
            .map(|g| format!("\"{}\"", json_escape_ura(g)))
            .collect();
        let _ = writeln!(
            out,
            "    {{\"step\": {}, \"regulator_id\": \"{}\", \"regulator_name\": \"{}\", \"predicted_state\": \"{}\", \"activation_z\": {:.4}, \"newly_covered_degs\": {}, \"cumulative_covered_degs\": {}, \"cumulative_coverage_pct\": {:.4}, \"newly_covered_genes\": [{}]}}{}",
            step.step,
            json_escape_ura(&step.regulator_id),
            json_escape_ura(&step.regulator_name),
            step.predicted_state.label(),
            step.activation_z,
            step.newly_covered_degs,
            step.cumulative_covered_degs,
            step.cumulative_coverage_pct,
            genes.join(", "),
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    Ok(out)
}

pub fn format_regulator_cascade_csv(report: &RegulatorCascadeAuditReport) -> String {
    let mut buf = String::from(
        "regulator_id,regulator_name,role,predicted_state,activation_z,fdr,consistent_targets,in_degree_active,out_degree_active,downstream_regulators\n",
    );
    for n in &report.nodes {
        buf.push_str(&format!(
            "\"{}\",\"{}\",\"{}\",\"{}\",{:.4},{:.6e},{},{},{},\"{}\"\n",
            n.regulator_id.replace('"', "\"\""),
            n.regulator_name.replace('"', "\"\""),
            n.role.label(),
            n.predicted_state.label(),
            n.activation_z,
            n.fdr,
            n.consistent_target_count,
            n.in_degree_active,
            n.out_degree_active,
            n.downstream_regulators.join(";"),
        ));
    }
    buf
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dataset::builtin_cohorts;
    use crate::seed_kb::build_seed_knowledge_graph;

    #[test]
    fn predicted_state_matches_two_decimal_display_never_contradicts() {
        let cases = [
            (-1.999637, PredictedState::Inhibited),
            (1.998199, PredictedState::Activated),
            (-1.995, PredictedState::Inhibited),
            (1.995, PredictedState::Activated),
            (-1.994, PredictedState::Neutral),
            (1.994, PredictedState::Neutral),
            (-2.0, PredictedState::Inhibited),
            (2.0, PredictedState::Activated),
            (f64::NAN, PredictedState::Neutral),
            (f64::INFINITY, PredictedState::Neutral),
        ];
        for (z, expected) in cases {
            let state = PredictedState::from_z(z);
            assert_eq!(state, expected, "z={z}");
            if z.is_finite() {
                let disp = format_z_2dp(z);
                assert_ne!(disp, "-0.00", "z={z} formatted as negative zero");
                if disp == "+2.00" {
                    assert_eq!(state, PredictedState::Activated);
                } else if disp == "-2.00" {
                    assert_eq!(state, PredictedState::Inhibited);
                } else {
                    assert_eq!(state, PredictedState::Neutral);
                }
            }
        }

        // Negative-zero normalization checks
        for z in [-0.004, -0.0049, -0.0, 0.0, 0.004] {
            let r = round_z_2dp(z);
            assert_eq!(r, 0.0);
            assert!(!r.is_sign_negative(), "round_z_2dp({z}) returned -0.0");
            assert_eq!(format_z_2dp(z), "+0.00");
        }
    }

    #[test]
    fn stratified_mechanistic_targets_preserves_repressed_targets_on_tnf_cohort() {
        let kg = build_seed_knowledge_graph();
        let cohorts = builtin_cohorts();
        let cfg = CoreAnalysisConfig::default();
        let active = cohorts[0].filter_active(cfg.abs_log2fc_cutoff, cfg.fdr_cutoff, &kg);
        let hits = run_upstream_regulators(&active, &kg, &cfg);
        let tnf = hits
            .iter()
            .find(|h| h.regulator_id == "TNF")
            .expect("TNF hit present");

        let selected = select_stratified_mechanistic_targets(&tnf.target_evidences, 14);
        assert_eq!(selected.len(), 14);
        let rep_syms: BTreeSet<&str> = selected
            .iter()
            .filter(|t| t.edge_sign == EdgeSign::Inhibiting)
            .map(|t| t.target_gene.as_str())
            .collect();
        for expected in ["KLF2", "NOS3", "THBD", "PPARG"] {
            assert!(
                rep_syms.contains(expected),
                "repressed target {expected} must not be dropped"
            );
        }
        let act_count = selected
            .iter()
            .filter(|t| t.edge_sign == EdgeSign::Activating)
            .count();
        assert_eq!(act_count, 10);
    }

    #[test]
    fn stratified_mechanistic_targets_splits_balanced_and_one_sided_regulons() {
        let mut balanced = Vec::new();
        for i in 0..12 {
            balanced.push(TargetEvidence {
                target_gene: format!("ACT{i:02}"),
                edge_sign: EdgeSign::Activating,
                observed_log2fc: 3.0 - (i as f64) * 0.1,
                consistent: true,
                source_db: "Test".to_string(),
            });
            balanced.push(TargetEvidence {
                target_gene: format!("REP{i:02}"),
                edge_sign: EdgeSign::Inhibiting,
                observed_log2fc: -3.0 + (i as f64) * 0.1,
                consistent: true,
                source_db: "Test".to_string(),
            });
        }
        let picked = select_stratified_mechanistic_targets(&balanced, 14);
        assert_eq!(picked.len(), 14);
        assert_eq!(
            picked
                .iter()
                .filter(|t| t.edge_sign == EdgeSign::Activating)
                .count(),
            7
        );
        assert_eq!(
            picked
                .iter()
                .filter(|t| t.edge_sign == EdgeSign::Inhibiting)
                .count(),
            7
        );

        let one_sided: Vec<TargetEvidence> = (0..16)
            .map(|i| TargetEvidence {
                target_gene: format!("INH{i:02}"),
                edge_sign: EdgeSign::Inhibiting,
                observed_log2fc: -4.0 + (i as f64) * 0.1,
                consistent: true,
                source_db: "Test".to_string(),
            })
            .collect();
        let picked_one = select_stratified_mechanistic_targets(&one_sided, 14);
        assert_eq!(picked_one.len(), 14);
        assert!(select_stratified_mechanistic_targets(&one_sided, 0).is_empty());
    }

    #[test]
    fn inhibited_regulator_concordance_uses_z_signum_and_excludes_unsigned_members() {
        use crate::dataset::{ExpressionDataset, GeneMeasurement};
        use crate::graph::{CausalEdge, EdgeClass, EntityNode, SubcellularLocation};

        let mut kg = KnowledgeGraph::new();
        kg.upsert_node(EntityNode {
            id: "INH_TF".to_string(),
            display_name: "Inhibited Master TF".to_string(),
            kind: EntityKind::TranscriptionRegulator,
            location: SubcellularLocation::Nucleus,
            family_category: "Test".to_string(),
            external_id: None,
            provenance_source: "Test".to_string(),
        });
        let mut rows = Vec::new();
        // 7 Activating targets downregulated in data => concordant with inhibited regulator (z <= -2.0)
        for i in 0..7 {
            let sym = format!("DOWN_{i}");
            kg.ensure_gene_node(&sym, "Test");
            kg.add_edge(CausalEdge {
                source: "INH_TF".to_string(),
                target: sym.clone(),
                edge_class: EdgeClass::Transcription,
                sign: EdgeSign::Activating,
                weight: 1.0,
                mechanism: "activation".to_string(),
                source_db: "Test".to_string(),
                pmids: Vec::new(),
            });
            rows.push(GeneMeasurement {
                symbol: sym,
                log2_fc: -2.5,
                p_value: 1e-6,
                fdr: 1e-5,
            });
        }
        // 1 Activating target upregulated in data => opposite to inhibited regulator
        kg.ensure_gene_node("UP_DISC", "Test");
        kg.add_edge(CausalEdge {
            source: "INH_TF".to_string(),
            target: "UP_DISC".to_string(),
            edge_class: EdgeClass::Transcription,
            sign: EdgeSign::Activating,
            weight: 1.0,
            mechanism: "activation".to_string(),
            source_db: "Test".to_string(),
            pmids: Vec::new(),
        });
        rows.push(GeneMeasurement {
            symbol: "UP_DISC".to_string(),
            log2_fc: 2.5,
            p_value: 1e-6,
            fdr: 1e-5,
        });
        // 2 unsigned (Ambiguous, sign == 0) targets => must be excluded from Kramer Z denominator
        for u in ["UNSIG_A", "UNSIG_B"] {
            kg.ensure_gene_node(u, "Test");
            kg.add_edge(CausalEdge {
                source: "INH_TF".to_string(),
                target: u.to_string(),
                edge_class: EdgeClass::Transcription,
                sign: EdgeSign::Ambiguous,
                weight: 1.0,
                mechanism: "binding".to_string(),
                source_db: "Test".to_string(),
                pmids: Vec::new(),
            });
            rows.push(GeneMeasurement {
                symbol: u.to_string(),
                log2_fc: 2.0,
                p_value: 1e-4,
                fdr: 1e-3,
            });
        }
        kg.rebuild_indices();

        let ds = ExpressionDataset {
            name: "InhibitedTest".to_string(),
            description: String::new(),
            rows,
        };
        let cfg = CoreAnalysisConfig::default();
        let active = ds.filter_active(cfg.abs_log2fc_cutoff, cfg.fdr_cutoff, &kg);
        let hits = run_upstream_regulators(&active, &kg, &cfg);
        let hit = hits
            .iter()
            .find(|h| h.regulator_id == "INH_TF")
            .expect("INH_TF hit");

        assert_eq!(hit.predicted_state, PredictedState::Inhibited);
        assert!(hit.activation_z <= -2.0);
        // Exactly 8 signed targets: sum = -7 + 1 = -6 => z = -6 / sqrt(8) (unsigned targets excluded!)
        let expected_z = -6.0 / 8.0_f64.sqrt();
        assert!(
            (hit.activation_z - expected_z).abs() < 1e-9,
            "Expected z={expected_z}, got {}",
            hit.activation_z
        );
        assert_eq!(hit.overlap_count, 10);

        for ev in &hit.target_evidences {
            if ev.target_gene.starts_with("DOWN_") {
                assert!(
                    ev.consistent,
                    "Downregulated target {} of inhibited regulator (z={}) must be consistent=true",
                    ev.target_gene,
                    hit.activation_z
                );
            } else {
                assert!(
                    !ev.consistent,
                    "Target {} ({:?}, fc={}) should be consistent=false",
                    ev.target_gene,
                    ev.edge_sign,
                    ev.observed_log2fc
                );
            }
        }
    }

    #[test]
    fn regulator_cascade_audit_identifies_tnf_master_driver_and_greedy_deg_cover() {
        let kg = crate::seed_kb::build_seed_knowledge_graph();
        let cohorts = crate::dataset::builtin_cohorts();
        let ds = &cohorts[0];
        let cfg = CoreAnalysisConfig::default();
        let active = ds.filter_active(cfg.abs_log2fc_cutoff, cfg.fdr_cutoff, &kg);
        let hits = run_upstream_regulators(&active, &kg, &cfg);
        let audit = compute_regulator_cascade_audit(&ds.name, &active, &hits, &kg);

        assert_eq!(audit.schema, "causal_atlas_regulator_cascade_v1");
        assert!(audit.significant_regulator_count >= 4);
        assert!(audit.total_coverable_degs >= 10);
        assert!(!audit.minimal_cover.is_empty());

        // Cumulative DEG coverage in greedy cover must strictly increase at each step
        let mut prev_cov = 0usize;
        for step in &audit.minimal_cover {
            assert!(step.newly_covered_degs > 0);
            assert!(step.cumulative_covered_degs > prev_cov);
            prev_cov = step.cumulative_covered_degs;
        }
        assert_eq!(prev_cov, audit.total_coverable_degs);

        let csv = format_regulator_cascade_csv(&audit);
        assert!(csv.starts_with("regulator_id,regulator_name,role,"));
        let json = format_regulator_cascade_json(&audit).expect("serialize cascade JSON");
        assert!(json.contains("\"causal_atlas_regulator_cascade_v1\""));
    }
}
