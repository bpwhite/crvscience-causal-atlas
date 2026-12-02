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
use crate::graph::{KnowledgeGraph, PathwayDef};
use crate::stats::{benjamini_hochberg_with_total, fishers_exact_right_tail, kramer_activation_z};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CanonicalPathwayHit {
    pub pathway_id: String,
    pub pathway_name: String,
    pub source_db: String,
    pub category: String,
    pub url: String,
    pub pathway_size: usize,
    pub overlap_count: usize,
    pub overlap_ratio: f64,
    pub p_value: f64,
    pub fdr: f64,
    pub neg_log10_fdr: f64,
    pub activation_z: Option<f64>,
    pub upregulated_genes: Vec<String>,
    pub downregulated_genes: Vec<String>,
}

/// Executes Over-Representation Analysis (one-sided Fisher's exact test + BH-FDR) and
/// signed pathway Activation Z-score across all canonical pathways in `kg`.
pub fn run_canonical_pathways(
    active: &ActiveDataset,
    kg: &KnowledgeGraph,
) -> Vec<CanonicalPathwayHit> {
    let universe = &kg.pathway_gene_universe;
    let n_univ = universe.len().max(1);
    let dataset_in_univ: BTreeSet<&String> = active
        .degs
        .keys()
        .filter(|g| universe.contains(*g))
        .collect();
    let n_dataset = dataset_in_univ.len();
    let ds_skew = active.summary().mean_sign_skew;

    let mut raw_hits = Vec::new();
    let mut p_vals = Vec::new();
    let mut total_tested_hypotheses = 0usize;

    for pw in &kg.pathways {
        let unique_members: BTreeSet<&String> = pw
            .members
            .iter()
            .filter(|m| universe.contains(*m))
            .collect();
        let pw_size = unique_members.len();
        if pw_size == 0 {
            continue;
        }
        total_tested_hypotheses += 1;

        let mut up_genes = Vec::new();
        let mut down_genes = Vec::new();
        let mut signed_obs = Vec::new();

        for &m in &unique_members {
            if let Some(meas) = active.degs.get(m) {
                if meas.log2_fc > 0.0 {
                    up_genes.push(m.clone());
                } else if meas.log2_fc < 0.0 {
                    down_genes.push(m.clone());
                }
                let s_data = if meas.log2_fc > 0.0 {
                    1
                } else if meas.log2_fc < 0.0 {
                    -1
                } else {
                    0
                };
                let s_exp = pw.member_expected_signs.get(m).copied().unwrap_or(1);
                if s_exp != 0 && s_data != 0 {
                    signed_obs.push((1.0, s_exp, s_data));
                }
            }
        }

        let overlap = up_genes.len() + down_genes.len();
        if overlap == 0 {
            continue;
        }

        let p_val = fishers_exact_right_tail(overlap, pw_size, n_dataset, n_univ);
        let mean_pw_sign = if pw.member_expected_signs.is_empty() {
            1.0
        } else {
            let mut signed_sum = 0i32;
            let mut signed_cnt = 0usize;
            for &v in pw.member_expected_signs.values() {
                if v != 0 {
                    signed_sum += i32::from(v);
                    signed_cnt += 1;
                }
            }
            if signed_cnt > 0 {
                (signed_sum as f64) / (signed_cnt as f64)
            } else {
                0.0
            }
        };

        let activation_z = if signed_obs.len() >= 2 {
            let (z, _, _) = kramer_activation_z(&signed_obs, mean_pw_sign, ds_skew);
            Some(z)
        } else {
            None
        };

        up_genes.sort();
        down_genes.sort();
        p_vals.push(p_val);

        raw_hits.push(CanonicalPathwayHit {
            pathway_id: pw.id.clone(),
            pathway_name: pw.name.clone(),
            source_db: pw.source_db.clone(),
            category: pw.category.clone(),
            url: pw.url.clone(),
            pathway_size: pw_size,
            overlap_count: overlap,
            overlap_ratio: (overlap as f64) / (pw_size as f64),
            p_value: p_val,
            fdr: 1.0,
            neg_log10_fdr: 0.0,
            activation_z,
            upregulated_genes: up_genes,
            downregulated_genes: down_genes,
        });
    }

    let q_vals = benjamini_hochberg_with_total(&p_vals, total_tested_hypotheses);
    for (hit, q) in raw_hits.iter_mut().zip(q_vals) {
        hit.fdr = q;
        hit.neg_log10_fdr = -q.max(1e-300).log10();
    }

    raw_hits.sort_by(|a, b| {
        a.p_value
            .partial_cmp(&b.p_value)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| {
                b.activation_z
                    .unwrap_or(0.0)
                    .abs()
                    .partial_cmp(&a.activation_z.unwrap_or(0.0).abs())
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
    });

    raw_hits
}

/// Node activity state during Molecule Activity Predictor (MAP) topological propagation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MapNodeState {
    pub node_id: String,
    pub observed_log2fc: Option<f64>,
    pub user_clamp: Option<f64>,
    /// Final signed activity in `[-1.0, +1.0]` (`> +0.15` predicted activated, `< -0.15` predicted inhibited).
    pub predicted_activity: f64,
    pub is_inconsistent: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MapSimulationResult {
    pub pathway_id: String,
    pub states: BTreeMap<String, MapNodeState>,
    /// Edge index -> `(is_consistent, propagated_flux)`
    pub edge_flux: Vec<(bool, f64)>,
}

/// Molecule Activity Predictor (MAP): propagates observed expression states and user in-silico
/// clamps (`+1.0` activate / `-1.0` inhibit) both downstream and upstream along signed pathway topology edges.
pub fn simulate_map(
    pathway: &PathwayDef,
    active: &ActiveDataset,
    user_clamps: &BTreeMap<String, f64>,
    damping: f64,
    iterations: usize,
) -> MapSimulationResult {
    let mut all_nodes: BTreeSet<String> = pathway.members.iter().cloned().collect();
    for e in &pathway.topology_edges {
        all_nodes.insert(e.from.clone());
        all_nodes.insert(e.to.clone());
    }

    let mut states: BTreeMap<String, MapNodeState> = BTreeMap::new();
    for nid in &all_nodes {
        let obs = active.degs.get(nid).map(|m| m.log2_fc);
        let clamp = user_clamps.get(nid).copied();
        let init_val = if let Some(c) = clamp {
            c.clamp(-1.0, 1.0)
        } else if let Some(fc) = obs {
            (fc / 3.0).tanh()
        } else {
            0.0
        };

        states.insert(
            nid.clone(),
            MapNodeState {
                node_id: nid.clone(),
                observed_log2fc: obs,
                user_clamp: clamp,
                predicted_activity: init_val,
                is_inconsistent: false,
            },
        );
    }

    let damp = damping.clamp(0.2, 0.95);
    for _ in 0..iterations.max(1) {
        let prev: BTreeMap<String, f64> = states
            .iter()
            .map(|(k, v)| (k.clone(), v.predicted_activity))
            .collect();

        for (nid, st) in &mut states {
            // User clamps remain strictly pinned; observed DEGs anchor with soft prior unless overridden.
            if let Some(c) = st.user_clamp {
                st.predicted_activity = c.clamp(-1.0, 1.0);
                continue;
            }

            let mut incoming_sum = 0.0f64;
            let mut incoming_cnt = 0.0f64;
            let mut reverse_sum = 0.0f64;
            let mut reverse_cnt = 0.0f64;

            for edge in &pathway.topology_edges {
                let s = edge.sign.as_f64();
                if s == 0.0 {
                    continue;
                }
                if &edge.to == nid {
                    let src_val = prev.get(&edge.from).copied().unwrap_or(0.0);
                    if src_val.abs() > 1e-4 {
                        incoming_sum += src_val * s;
                        incoming_cnt += 1.0;
                    }
                } else if &edge.from == nid && st.observed_log2fc.is_none() {
                    // Weak upstream retro-inference for unmeasured upstream receptors/ligands
                    let dst_val = prev.get(&edge.to).copied().unwrap_or(0.0);
                    if dst_val.abs() > 1e-4 {
                        reverse_sum += dst_val * s * 0.35;
                        reverse_cnt += 0.35;
                    }
                }
            }

            let net_signal = if incoming_cnt + reverse_cnt > 0.0 {
                (incoming_sum + reverse_sum) / (incoming_cnt + reverse_cnt)
            } else {
                0.0
            };

            if let Some(fc) = st.observed_log2fc {
                let obs_anchor = (fc / 3.0).tanh();
                st.predicted_activity = (0.75 * obs_anchor + 0.25 * damp * net_signal).clamp(-1.0, 1.0);
            } else {
                st.predicted_activity = (damp * net_signal).tanh();
            }
        }
    }

    let mut edge_flux = Vec::with_capacity(pathway.topology_edges.len());
    for edge in &pathway.topology_edges {
        let src_a = states
            .get(&edge.from)
            .map(|s| s.predicted_activity)
            .unwrap_or(0.0);
        let dst_a = states
            .get(&edge.to)
            .map(|s| s.predicted_activity)
            .unwrap_or(0.0);
        let s = edge.sign.as_f64();
        let expected_dst = src_a * s;
        let consistent = expected_dst * dst_a >= -0.05;
        if !consistent {
            if let Some(dst_node) = states.get_mut(&edge.to) {
                dst_node.is_inconsistent = true;
            }
        }
        edge_flux.push((consistent, expected_dst));
    }

    MapSimulationResult {
        pathway_id: pathway.id.clone(),
        states,
        edge_flux,
    }
}

/// Molecule Activity Predictor (MAP) with automatic `KnowledgeGraph` causal edge induction
/// so gene-set pathways (e.g. GMT imports) propagate activity across curated interactions.
pub fn simulate_map_in_kg(
    pathway: &PathwayDef,
    active: &ActiveDataset,
    kg: &KnowledgeGraph,
    user_clamps: &BTreeMap<String, f64>,
    damping: f64,
    iterations: usize,
) -> MapSimulationResult {
    let induced = crate::layout::induce_pathway_topology_edges(pathway, kg);
    if induced.len() == pathway.topology_edges.len() {
        return simulate_map(pathway, active, user_clamps, damping, iterations);
    }
    let mut enriched = pathway.clone();
    enriched.topology_edges = induced;
    simulate_map(&enriched, active, user_clamps, damping, iterations)
}

/// Ranked single-node perturbation rescue target for a canonical pathway MAP simulation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PathwayRescueTarget {
    pub node_id: String,
    pub recommended_clamp: f64,
    pub action_label: String,
    pub baseline_activity: f64,
    pub clamped_mean_abs_activity: f64,
    pub rescue_attenuation_pct: f64,
    pub attenuated_nodes: usize,
}

/// Complete in-silico pathway clamp rescue screening summary for a pathway under an active dataset.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PathwayRescueScreenReport {
    pub schema_version: String,
    pub dataset_name: String,
    pub pathway_id: String,
    pub pathway_name: String,
    pub node_count: usize,
    pub baseline_mean_abs_activity: f64,
    pub targets: Vec<PathwayRescueTarget>,
}

/// Screens every member node of `pathway` under `+1.0` (Activate) and `-1.0` (Inhibit) MAP clamps
/// in `kg`, ranking single-node interventions by percent attenuation of baseline pathway activity magnitude.
pub fn screen_pathway_clamps_in_kg(
    pathway: &PathwayDef,
    active: &ActiveDataset,
    kg: &KnowledgeGraph,
    damping: f64,
    iterations: usize,
) -> PathwayRescueScreenReport {
    let induced = crate::layout::induce_pathway_topology_edges(pathway, kg);
    let mut enriched = pathway.clone();
    enriched.topology_edges = induced;

    let baseline = simulate_map(&enriched, active, &BTreeMap::new(), damping, iterations);
    let node_ids: Vec<String> = baseline.states.keys().cloned().collect();
    let node_count = node_ids.len();
    let baseline_mean_abs = if node_count > 0 {
        baseline
            .states
            .values()
            .map(|s| s.predicted_activity.abs())
            .sum::<f64>()
            / (node_count as f64)
    } else {
        0.0
    };

    let mut targets = Vec::with_capacity(node_count);
    for nid in &node_ids {
        let base_act = baseline
            .states
            .get(nid)
            .map(|s| s.predicted_activity)
            .unwrap_or(0.0);

        let mut best_clamp = -1.0_f64;
        let mut best_mean_abs = baseline_mean_abs;
        let mut best_atten_pct = f64::NEG_INFINITY;
        let mut best_atten_nodes = 0usize;

        for clamp_val in [-1.0_f64, 1.0_f64] {
            let mut clamps = BTreeMap::new();
            clamps.insert(nid.clone(), clamp_val);
            let sim = simulate_map(&enriched, active, &clamps, damping, iterations);
            // Measure residual aberrant activity over all non-clamped pathway nodes
            let mut sum_abs = 0.0_f64;
            let mut base_other_abs = 0.0_f64;
            let mut other_cnt = 0usize;
            let mut attenuated = 0usize;
            for (k, st) in &sim.states {
                if k == nid {
                    continue;
                }
                let base_k = baseline
                    .states
                    .get(k)
                    .map(|s| s.predicted_activity)
                    .unwrap_or(0.0);
                sum_abs += st.predicted_activity.abs();
                base_other_abs += base_k.abs();
                other_cnt += 1;
                if st.predicted_activity.abs() + 0.05 < base_k.abs()
                    || (base_k.abs() >= 0.15 && st.predicted_activity * base_k < 0.0)
                {
                    attenuated += 1;
                }
            }
            let mean_other = if other_cnt > 0 {
                sum_abs / (other_cnt as f64)
            } else {
                0.0
            };
            let base_other_mean = if other_cnt > 0 {
                base_other_abs / (other_cnt as f64)
            } else {
                0.0
            };
            let atten_pct = if base_other_mean > 1e-6 {
                ((base_other_mean - mean_other) / base_other_mean) * 100.0
            } else {
                0.0
            };
            if atten_pct > best_atten_pct
                || ((atten_pct - best_atten_pct).abs() < 1e-9 && attenuated > best_atten_nodes)
            {
                best_atten_pct = atten_pct;
                best_clamp = clamp_val;
                best_mean_abs = mean_other;
                best_atten_nodes = attenuated;
            }
        }

        let action_label = if best_clamp < 0.0 {
            "Inhibit (-1)".to_string()
        } else {
            "Activate (+1)".to_string()
        };
        targets.push(PathwayRescueTarget {
            node_id: nid.clone(),
            recommended_clamp: best_clamp,
            action_label,
            baseline_activity: base_act,
            clamped_mean_abs_activity: best_mean_abs,
            rescue_attenuation_pct: if best_atten_pct.is_finite() {
                best_atten_pct
            } else {
                0.0
            },
            attenuated_nodes: best_atten_nodes,
        });
    }

    targets.sort_by(|a, b| {
        b.rescue_attenuation_pct
            .total_cmp(&a.rescue_attenuation_pct)
            .then_with(|| b.attenuated_nodes.cmp(&a.attenuated_nodes))
            .then_with(|| a.node_id.cmp(&b.node_id))
    });

    PathwayRescueScreenReport {
        schema_version: "causal-atlas-rescue-screen/v1".to_string(),
        dataset_name: active.name.clone(),
        pathway_id: pathway.id.clone(),
        pathway_name: pathway.name.clone(),
        node_count,
        baseline_mean_abs_activity: baseline_mean_abs,
        targets,
    }
}

fn json_escape_canonical(s: &str) -> String {
    use std::fmt::Write as _;
    let mut out = String::with_capacity(s.len() + 4);
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if c.is_control() => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out
}

/// Formats a [`PathwayRescueScreenReport`] as pretty-printed JSON.
pub fn format_pathway_rescue_json(report: &PathwayRescueScreenReport) -> Result<String, String> {
    use std::fmt::Write as _;
    let mut out = String::with_capacity(2048);
    let _ = writeln!(out, "{{");
    let _ = writeln!(
        out,
        "  \"schema_version\": \"{}\",",
        json_escape_canonical(&report.schema_version)
    );
    let _ = writeln!(
        out,
        "  \"dataset_name\": \"{}\",",
        json_escape_canonical(&report.dataset_name)
    );
    let _ = writeln!(
        out,
        "  \"pathway_id\": \"{}\",",
        json_escape_canonical(&report.pathway_id)
    );
    let _ = writeln!(
        out,
        "  \"pathway_name\": \"{}\",",
        json_escape_canonical(&report.pathway_name)
    );
    let _ = writeln!(out, "  \"node_count\": {},", report.node_count);
    let base_mean = if report.baseline_mean_abs_activity.is_finite() {
        report.baseline_mean_abs_activity
    } else {
        0.0
    };
    let _ = writeln!(out, "  \"baseline_mean_abs_activity\": {base_mean:.6},");
    let _ = writeln!(out, "  \"targets\": [");
    let n = report.targets.len();
    for (idx, t) in report.targets.iter().enumerate() {
        let comma = if idx + 1 < n { "," } else { "" };
        let base_a = if t.baseline_activity.is_finite() { t.baseline_activity } else { 0.0 };
        let clamp_m = if t.clamped_mean_abs_activity.is_finite() {
            t.clamped_mean_abs_activity
        } else {
            0.0
        };
        let atten = if t.rescue_attenuation_pct.is_finite() {
            t.rescue_attenuation_pct
        } else {
            0.0
        };
        let _ = writeln!(
            out,
            "    {{\"node_id\": \"{}\", \"recommended_clamp\": {:.1}, \"action_label\": \"{}\", \"baseline_activity\": {base_a:.6}, \"clamped_mean_abs_activity\": {clamp_m:.6}, \"rescue_attenuation_pct\": {atten:.4}, \"attenuated_nodes\": {}}}{}",
            json_escape_canonical(&t.node_id),
            t.recommended_clamp,
            json_escape_canonical(&t.action_label),
            t.attenuated_nodes,
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    Ok(out)
}

/// Formats a [`PathwayRescueScreenReport`] as a tidy CSV table.
pub fn format_pathway_rescue_csv(report: &PathwayRescueScreenReport) -> String {
    use std::fmt::Write as _;
    let mut out = String::from(
        "rank,pathway_id,node_id,recommended_clamp,action_label,baseline_activity,clamped_mean_abs_activity,rescue_attenuation_pct,attenuated_nodes\n",
    );
    for (idx, t) in report.targets.iter().enumerate() {
        let _ = writeln!(
            out,
            "{},{},{},{:+.1},{},{:+.4},{:.4},{:.2},{}",
            idx + 1,
            report.pathway_id,
            t.node_id,
            t.recommended_clamp,
            t.action_label,
            t.baseline_activity,
            t.clamped_mean_abs_activity,
            t.rescue_attenuation_pct,
            t.attenuated_nodes
        );
    }
    out
}

/// Pairwise gene-set overlap and directional concordance edge between two enriched canonical pathways.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PathwayCrosstalkEdge {
    pub pathway_a_id: String,
    pub pathway_a_name: String,
    pub pathway_b_id: String,
    pub pathway_b_name: String,
    pub shared_total_genes: usize,
    pub shared_active_degs: Vec<String>,
    pub jaccard_all_genes: f64,
    pub jaccard_active_degs: f64,
    pub overlap_coeff_active_degs: f64,
    pub z_concordance: String,
}

/// Cross-pathway bridge / hub gene shared by multiple enriched canonical pathways.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CrosstalkHubGene {
    pub gene_symbol: String,
    pub pathway_count: usize,
    pub is_active_deg: bool,
    pub log2_fc: Option<f64>,
    pub pathway_ids: Vec<String>,
}

/// Complete Canonical Pathway Crosstalk & Jaccard Overlap Audit report.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PathwayCrosstalkReport {
    pub schema_version: String,
    pub dataset_name: String,
    pub pathways_analyzed: usize,
    pub min_jaccard: f64,
    pub edge_count: usize,
    pub mean_active_jaccard: f64,
    pub edges: Vec<PathwayCrosstalkEdge>,
    pub hub_genes: Vec<CrosstalkHubGene>,
}

/// Computes pairwise canonical pathway crosstalk (all-gene Jaccard, active-DEG Jaccard,
/// Szymkiewicz-Simpson overlap coefficient, activation-Z directional concordance, and
/// multi-pathway bridge hub genes) over all enriched pathways in `hits` (or up to `max_pathways`).
pub fn compute_pathway_crosstalk(
    hits: &[CanonicalPathwayHit],
    active: &ActiveDataset,
    kg: &KnowledgeGraph,
    min_jaccard: f64,
) -> PathwayCrosstalkReport {
    use std::collections::{BTreeMap, BTreeSet};

    let pw_lookup: BTreeMap<&str, &PathwayDef> =
        kg.pathways.iter().map(|p| (p.id.as_str(), p)).collect();

    let mut all_sets: Vec<BTreeSet<String>> = Vec::with_capacity(hits.len());
    let mut deg_sets: Vec<BTreeSet<String>> = Vec::with_capacity(hits.len());
    let mut gene_to_pathways: BTreeMap<String, Vec<String>> = BTreeMap::new();

    for h in hits {
        let mut all_g = BTreeSet::new();
        if let Some(pw) = pw_lookup.get(h.pathway_id.as_str()) {
            for m in &pw.members {
                all_g.insert(m.clone());
            }
        }
        let mut deg_g = BTreeSet::new();
        for g in h.upregulated_genes.iter().chain(h.downregulated_genes.iter()) {
            deg_g.insert(g.clone());
            all_g.insert(g.clone());
            gene_to_pathways
                .entry(g.clone())
                .or_default()
                .push(h.pathway_id.clone());
        }
        all_sets.push(all_g);
        deg_sets.push(deg_g);
    }

    let mut edges = Vec::new();
    let min_j = min_jaccard.clamp(0.0, 1.0);

    for i in 0..hits.len() {
        for j in (i + 1)..hits.len() {
            let shared_all = all_sets[i].intersection(&all_sets[j]).count();
            let union_all = all_sets[i].union(&all_sets[j]).count();
            let shared_degs: Vec<String> = deg_sets[i]
                .intersection(&deg_sets[j])
                .cloned()
                .collect();
            let union_degs = deg_sets[i].union(&deg_sets[j]).count();
            let min_deg_card = deg_sets[i].len().min(deg_sets[j].len());

            if shared_all == 0 && shared_degs.is_empty() {
                continue;
            }

            let jaccard_all = if union_all > 0 {
                (shared_all as f64) / (union_all as f64)
            } else {
                0.0
            };
            let jaccard_deg = if union_degs > 0 {
                (shared_degs.len() as f64) / (union_degs as f64)
            } else {
                0.0
            };
            let overlap_deg = if min_deg_card > 0 {
                (shared_degs.len() as f64) / (min_deg_card as f64)
            } else {
                0.0
            };

            if jaccard_deg < min_j && jaccard_all < min_j {
                continue;
            }

            let z_concordance = match (hits[i].activation_z, hits[j].activation_z) {
                (Some(za), Some(zb)) if za.abs() >= 1.0 && zb.abs() >= 1.0 => {
                    if za * zb > 0.0 {
                        "Concordant".to_string()
                    } else {
                        "Opposing".to_string()
                    }
                }
                _ => "Neutral".to_string(),
            };

            edges.push(PathwayCrosstalkEdge {
                pathway_a_id: hits[i].pathway_id.clone(),
                pathway_a_name: hits[i].pathway_name.clone(),
                pathway_b_id: hits[j].pathway_id.clone(),
                pathway_b_name: hits[j].pathway_name.clone(),
                shared_total_genes: shared_all,
                shared_active_degs: shared_degs,
                jaccard_all_genes: jaccard_all,
                jaccard_active_degs: jaccard_deg,
                overlap_coeff_active_degs: overlap_deg,
                z_concordance,
            });
        }
    }

    edges.sort_by(|a, b| {
        b.jaccard_active_degs
            .partial_cmp(&a.jaccard_active_degs)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| b.shared_active_degs.len().cmp(&a.shared_active_degs.len()))
            .then_with(|| a.pathway_a_id.cmp(&b.pathway_a_id))
            .then_with(|| a.pathway_b_id.cmp(&b.pathway_b_id))
    });

    let mean_active_jaccard = if edges.is_empty() {
        0.0
    } else {
        edges.iter().map(|e| e.jaccard_active_degs).sum::<f64>() / (edges.len() as f64)
    };

    let mut hub_genes: Vec<CrosstalkHubGene> = gene_to_pathways
        .into_iter()
        .filter(|(_, pws)| pws.len() >= 2)
        .map(|(gene, mut pws)| {
            pws.sort();
            pws.dedup();
            let meas = active.degs.get(&gene);
            CrosstalkHubGene {
                gene_symbol: gene,
                pathway_count: pws.len(),
                is_active_deg: meas.is_some(),
                log2_fc: meas.map(|m| m.log2_fc),
                pathway_ids: pws,
            }
        })
        .collect();

    hub_genes.sort_by(|a, b| {
        b.pathway_count
            .cmp(&a.pathway_count)
            .then_with(|| a.gene_symbol.cmp(&b.gene_symbol))
    });

    PathwayCrosstalkReport {
        schema_version: "causal-atlas-pathway-crosstalk/v1".to_string(),
        dataset_name: active.name.clone(),
        pathways_analyzed: hits.len(),
        min_jaccard: min_j,
        edge_count: edges.len(),
        mean_active_jaccard,
        edges,
        hub_genes,
    }
}

/// Formats a [`PathwayCrosstalkReport`] as pretty-printed JSON.
pub fn format_pathway_crosstalk_json(report: &PathwayCrosstalkReport) -> Result<String, String> {
    use std::fmt::Write as _;
    let mut out = String::with_capacity(2048);
    let _ = writeln!(out, "{{");
    let _ = writeln!(
        out,
        "  \"schema_version\": \"{}\",",
        json_escape_canonical(&report.schema_version)
    );
    let _ = writeln!(
        out,
        "  \"dataset_name\": \"{}\",",
        json_escape_canonical(&report.dataset_name)
    );
    let _ = writeln!(out, "  \"pathways_analyzed\": {},", report.pathways_analyzed);
    let _ = writeln!(out, "  \"min_jaccard\": {:.4},", report.min_jaccard);
    let _ = writeln!(out, "  \"edge_count\": {},", report.edge_count);
    let mean_j = if report.mean_active_jaccard.is_finite() {
        report.mean_active_jaccard
    } else {
        0.0
    };
    let _ = writeln!(out, "  \"mean_active_jaccard\": {mean_j:.6},");
    let _ = writeln!(out, "  \"edges\": [");
    let n_edges = report.edges.len();
    for (idx, e) in report.edges.iter().enumerate() {
        let comma = if idx + 1 < n_edges { "," } else { "" };
        let degs_json: Vec<String> = e
            .shared_active_degs
            .iter()
            .map(|g| format!("\"{}\"", json_escape_canonical(g)))
            .collect();
        let _ = writeln!(
            out,
            "    {{\"pathway_a_id\": \"{}\", \"pathway_a_name\": \"{}\", \"pathway_b_id\": \"{}\", \"pathway_b_name\": \"{}\", \"shared_total_genes\": {}, \"shared_active_degs\": [{}], \"jaccard_all_genes\": {:.6}, \"jaccard_active_degs\": {:.6}, \"overlap_coeff_active_degs\": {:.6}, \"z_concordance\": \"{}\"}}{}",
            json_escape_canonical(&e.pathway_a_id),
            json_escape_canonical(&e.pathway_a_name),
            json_escape_canonical(&e.pathway_b_id),
            json_escape_canonical(&e.pathway_b_name),
            e.shared_total_genes,
            degs_json.join(", "),
            e.jaccard_all_genes,
            e.jaccard_active_degs,
            e.overlap_coeff_active_degs,
            json_escape_canonical(&e.z_concordance),
            comma
        );
    }
    let _ = writeln!(out, "  ],");
    let _ = writeln!(out, "  \"hub_genes\": [");
    let n_hubs = report.hub_genes.len();
    for (idx, h) in report.hub_genes.iter().enumerate() {
        let comma = if idx + 1 < n_hubs { "," } else { "" };
        let lfc_str = match h.log2_fc {
            Some(v) if v.is_finite() => format!("{v:.6}"),
            _ => "null".to_string(),
        };
        let pws_json: Vec<String> = h
            .pathway_ids
            .iter()
            .map(|p| format!("\"{}\"", json_escape_canonical(p)))
            .collect();
        let _ = writeln!(
            out,
            "    {{\"gene_symbol\": \"{}\", \"pathway_count\": {}, \"is_active_deg\": {}, \"log2_fc\": {}, \"pathway_ids\": [{}]}}{}",
            json_escape_canonical(&h.gene_symbol),
            h.pathway_count,
            h.is_active_deg,
            lfc_str,
            pws_json.join(", "),
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    Ok(out)
}

/// Formats [`PathwayCrosstalkReport`] edges as RFC 4180 CSV.
pub fn format_pathway_crosstalk_csv(report: &PathwayCrosstalkReport) -> String {
    use std::fmt::Write as _;
    let mut out = String::from(
        "rank,pathway_a_id,pathway_a_name,pathway_b_id,pathway_b_name,shared_total_genes,shared_active_deg_count,jaccard_all_genes,jaccard_active_degs,overlap_coeff_active_degs,z_concordance,shared_active_degs\n",
    );
    for (idx, e) in report.edges.iter().enumerate() {
        let a_esc = format!("\"{}\"", e.pathway_a_name.replace('"', "\"\""));
        let b_esc = format!("\"{}\"", e.pathway_b_name.replace('"', "\"\""));
        let degs_esc = format!("\"{}\"", e.shared_active_degs.join(";"));
        let _ = writeln!(
            out,
            "{},{},{},{},{},{},{},{:.4},{:.4},{:.4},{},{}",
            idx + 1,
            e.pathway_a_id,
            a_esc,
            e.pathway_b_id,
            b_esc,
            e.shared_total_genes,
            e.shared_active_degs.len(),
            e.jaccard_all_genes,
            e.jaccard_active_degs,
            e.overlap_coeff_active_degs,
            e.z_concordance,
            degs_esc,
        );
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dataset::{ExpressionDataset, GeneMeasurement};
    use crate::graph::{EntityKind, EntityNode, KnowledgeGraph, SubcellularLocation};

    #[test]
    fn canonical_bh_fdr_uses_total_tested_hypotheses_m_not_filtered_overlap_subset() {
        let mut kg = KnowledgeGraph::new();
        for i in 0..20 {
            let g = format!("G{i:02}");
            kg.upsert_node(EntityNode {
                id: g.clone(),
                display_name: g,
                kind: EntityKind::GeneOther,
                location: SubcellularLocation::Cytoplasm,
                family_category: "Test".to_string(),
                external_id: None,
                provenance_source: "Test".to_string(),
            });
        }
        // Pathway 0 overlaps 2/2 DEGs; Pathways 1..19 have 0 overlap with the dataset
        kg.pathways.push(PathwayDef {
            id: "PW_HIT".to_string(),
            name: "Hit Pathway".to_string(),
            source_db: "Test".to_string(),
            category: "Test".to_string(),
            url: String::new(),
            members: vec!["G00".to_string(), "G01".to_string()],
            member_expected_signs: BTreeMap::new(),
            topology_edges: Vec::new(),
            node_coords: BTreeMap::new(),
            phospho_nodes: Vec::new(),
            cell_context_label: String::new(),
        });
        for p in 1..20 {
            let a = format!("G{:02}", 2 + (p % 16));
            let b = format!("G{:02}", 3 + (p % 16));
            kg.pathways.push(PathwayDef {
                id: format!("PW_NULL_{p:02}"),
                name: format!("Null Pathway {p}"),
                source_db: "Test".to_string(),
                category: "Test".to_string(),
                url: String::new(),
                members: vec![a, b],
                member_expected_signs: BTreeMap::new(),
                topology_edges: Vec::new(),
                node_coords: BTreeMap::new(),
                phospho_nodes: Vec::new(),
                cell_context_label: String::new(),
            });
        }
        // Empty pathway (0 universe members) must NOT inflate total tested hypotheses m
        kg.pathways.push(PathwayDef {
            id: "PW_EMPTY".to_string(),
            name: "Empty Pathway".to_string(),
            source_db: "Test".to_string(),
            category: "Test".to_string(),
            url: String::new(),
            members: Vec::new(),
            member_expected_signs: BTreeMap::new(),
            topology_edges: Vec::new(),
            node_coords: BTreeMap::new(),
            phospho_nodes: Vec::new(),
            cell_context_label: String::new(),
        });
        kg.rebuild_indices();

        let ds = ExpressionDataset {
            name: "Test".to_string(),
            description: String::new(),
            rows: vec![
                GeneMeasurement {
                    symbol: "G00".to_string(),
                    log2_fc: 2.5,
                    p_value: 1e-5,
                    fdr: 1e-4,
                },
                GeneMeasurement {
                    symbol: "G01".to_string(),
                    log2_fc: 2.1,
                    p_value: 2e-5,
                    fdr: 2e-4,
                },
            ],
        };
        let active = ds.filter_active(1.0, 0.05, &kg);
        let hits = run_canonical_pathways(&active, &kg);
        assert_eq!(hits.len(), 1);
        let hit = &hits[0];
        // p_value = C(2,2)/C(20,2) = 1/190. With m=20 total tested pathways, FDR = 20 * (1/190) = 2/19
        let expected_p: f64 = 1.0 / 190.0;
        let expected_fdr = (expected_p * 20.0).min(1.0);
        assert!((hit.p_value - expected_p).abs() < 1e-12);
        assert!(
            (hit.fdr - expected_fdr).abs() < 1e-12,
            "Expected FDR over m=20 ({expected_fdr}), got {}",
            hit.fdr
        );
    }

    #[test]
    fn canonical_excludes_unsigned_members_from_z_and_mean_sign() {
        let mut kg = KnowledgeGraph::new();
        for sym in ["A", "B", "C", "D"] {
            kg.ensure_gene_node(sym, "Test");
        }
        let mut signs = BTreeMap::new();
        signs.insert("A".to_string(), 1);
        signs.insert("B".to_string(), 1);
        signs.insert("C".to_string(), 0);
        signs.insert("D".to_string(), 0);
        kg.pathways.push(PathwayDef {
            id: "PW_MIX".to_string(),
            name: "Mixed Signed/Unsigned".to_string(),
            source_db: "Test".to_string(),
            category: "Test".to_string(),
            url: String::new(),
            members: vec!["A".into(), "B".into(), "C".into(), "D".into()],
            member_expected_signs: signs,
            topology_edges: Vec::new(),
            node_coords: BTreeMap::new(),
            phospho_nodes: Vec::new(),
            cell_context_label: String::new(),
        });
        kg.rebuild_indices();

        let ds = ExpressionDataset {
            name: "Test".to_string(),
            description: String::new(),
            rows: ["A", "B", "C", "D"]
                .into_iter()
                .map(|s| GeneMeasurement {
                    symbol: s.to_string(),
                    log2_fc: 2.0,
                    p_value: 1e-4,
                    fdr: 1e-3,
                })
                .collect(),
        };
        let active = ds.filter_active(1.0, 0.05, &kg);
        let hits = run_canonical_pathways(&active, &kg);
        let z = hits[0].activation_z.expect("Z present");
        // Only the 2 signed members (A, B) contribute to kramer_activation_z => z = 2 / sqrt(2)
        assert!((z - 2.0_f64.sqrt()).abs() < 1e-9, "got z={z}");
    }

    #[test]
    fn pathway_rescue_screen_ranks_causal_attenuators_and_formats_outputs() {
        let kg = crate::seed_kb::build_seed_knowledge_graph();
        let cohorts = crate::dataset::builtin_cohorts();
        let active = cohorts[0].filter_active(1.0, 0.05, &kg);
        let hits = run_canonical_pathways(&active, &kg);
        let top_hit = &hits[0];
        let pw = kg
            .pathways
            .iter()
            .find(|p| p.id == top_hit.pathway_id)
            .expect("top pathway present in KB");

        let screen = screen_pathway_clamps_in_kg(pw, &active, &kg, 0.82, 16);
        assert_eq!(screen.schema_version, "causal-atlas-rescue-screen/v1");
        assert_eq!(screen.node_count, screen.targets.len());
        assert!(!screen.targets.is_empty());
        assert!(
            screen.targets[0].rescue_attenuation_pct >= screen.targets.last().unwrap().rescue_attenuation_pct
        );
        assert!(screen.targets[0].rescue_attenuation_pct > 0.0);

        let json = format_pathway_rescue_json(&screen).expect("rescue JSON");
        assert!(json.contains("causal-atlas-rescue-screen/v1"));
        let csv = format_pathway_rescue_csv(&screen);
        assert!(csv.starts_with("rank,pathway_id,node_id,recommended_clamp"));
        assert_eq!(csv.lines().count(), screen.targets.len() + 1);
    }

    #[test]
    fn pathway_crosstalk_computes_bounded_jaccard_hub_genes_and_exports() {
        let kg = crate::seed_kb::build_seed_knowledge_graph();
        let cohorts = crate::dataset::builtin_cohorts();
        let active = cohorts[0].filter_active(1.0, 0.05, &kg);
        let hits = run_canonical_pathways(&active, &kg);
        let report = compute_pathway_crosstalk(&hits, &active, &kg, 0.05);

        assert_eq!(report.schema_version, "causal-atlas-pathway-crosstalk/v1");
        assert_eq!(report.pathways_analyzed, hits.len());
        assert_eq!(report.edge_count, report.edges.len());
        assert!(!report.edges.is_empty());
        assert!(!report.hub_genes.is_empty());

        for e in &report.edges {
            assert!((0.0..=1.0).contains(&e.jaccard_all_genes));
            assert!((0.0..=1.0).contains(&e.jaccard_active_degs));
            assert!((0.0..=1.0).contains(&e.overlap_coeff_active_degs));
            assert!(e.overlap_coeff_active_degs + 1e-12 >= e.jaccard_active_degs);
        }
        assert!(report.hub_genes[0].pathway_count >= 2);

        let json = format_pathway_crosstalk_json(&report).expect("crosstalk JSON");
        assert!(json.contains("causal-atlas-pathway-crosstalk/v1"));
        let csv = format_pathway_crosstalk_csv(&report);
        assert!(csv.starts_with("rank,pathway_a_id,pathway_a_name,pathway_b_id"));
        assert_eq!(csv.lines().count(), report.edges.len() + 1);
    }
}
