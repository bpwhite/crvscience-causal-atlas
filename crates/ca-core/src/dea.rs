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
use crate::graph::{EdgeSign, EntityKind, KnowledgeGraph};
use crate::stats::{benjamini_hochberg_with_total, fishers_exact_right_tail, kramer_activation_z};
use crate::ura::{PredictedState, UpstreamRegulatorHit};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DownstreamEffectHit {
    pub term_id: String,
    pub term_name: String,
    pub category: String,
    pub kind: EntityKind,
    pub source_db: String,
    pub predicted_direction: String,
    pub activation_z: f64,
    pub p_value: f64,
    pub fdr: f64,
    pub neg_log10_p: f64,
    pub overlap_genes: Vec<String>,
}

/// Downstream Effects Analysis (DEA) per Krämer et al. (2014), Section 3.7:
/// Evaluates enrichment and directional increase/decrease of biological processes and diseases (`E_p`).
pub fn run_downstream_effects(
    active: &ActiveDataset,
    kg: &KnowledgeGraph,
) -> Vec<DownstreamEffectHit> {
    let universe = &kg.pathway_gene_universe;
    let n_univ = universe.len().max(1);
    let n_dataset = active.degs.len().max(1);
    let mu_2 = active.summary().mean_sign_skew;

    let mut hits = Vec::new();
    let mut p_vals = Vec::new();
    let mut total_tested_terms = 0usize;

    for (proc_id, edge_indices) in &kg.in_edges_p {
        let mut gene_map: BTreeMap<String, (EdgeSign, f64)> = BTreeMap::new();
        for &eidx in edge_indices {
            let e = &kg.edges[eidx];
            gene_map
                .entry(e.source.clone())
                .or_insert((e.sign, e.weight));
        }

        if gene_map.len() < 2 {
            continue;
        }
        total_tested_terms += 1;

        let mut signed_cnt = 0usize;
        let mut signed_sum = 0i32;
        for (s, _) in gene_map.values() {
            if *s != EdgeSign::Ambiguous {
                signed_cnt += 1;
                signed_sum += i32::from(s.as_i8());
            }
        }
        let mu_1 = if signed_cnt > 0 {
            (signed_sum as f64) / (signed_cnt as f64)
        } else {
            0.0
        };

        let mut overlap_genes = Vec::new();
        let mut z_obs = Vec::new();
        for (g, &(sign, weight)) in &gene_map {
            if let Some(meas) = active.degs.get(g) {
                overlap_genes.push(g.clone());
                if sign != EdgeSign::Ambiguous {
                    let s_data = if meas.log2_fc > 0.0 { 1 } else { -1 };
                    z_obs.push((weight, sign.as_i8(), s_data));
                }
            }
        }

        if overlap_genes.len() < 2 {
            continue;
        }

        let p_val = fishers_exact_right_tail(overlap_genes.len(), gene_map.len(), n_dataset, n_univ);
        let (z, _, _) = kramer_activation_z(&z_obs, mu_1, mu_2);

        let (term_name, category, kind, source_db) = kg
            .nodes
            .get(proc_id)
            .map(|n| {
                (
                    n.display_name.clone(),
                    n.family_category.clone(),
                    n.kind,
                    n.provenance_source.clone(),
                )
            })
            .unwrap_or_else(|| {
                (
                    proc_id.clone(),
                    "Biological Process".to_string(),
                    EntityKind::BiologicalProcess,
                    "GO / Open Targets".to_string(),
                )
            });

        let predicted_direction = match PredictedState::from_z(z) {
            PredictedState::Activated => "Increased".to_string(),
            PredictedState::Inhibited => "Decreased".to_string(),
            PredictedState::Neutral => "Affected".to_string(),
        };

        overlap_genes.sort();
        p_vals.push(p_val);
        hits.push(DownstreamEffectHit {
            term_id: proc_id.clone(),
            term_name,
            category,
            kind,
            source_db,
            predicted_direction,
            activation_z: z,
            p_value: p_val,
            fdr: 1.0,
            neg_log10_p: -p_val.max(1e-300).log10(),
            overlap_genes,
        });
    }

    let q_vals = benjamini_hochberg_with_total(&p_vals, total_tested_terms);
    for (h, q) in hits.iter_mut().zip(q_vals) {
        h.fdr = q;
    }

    hits.sort_by(|a, b| {
        a.p_value
            .partial_cmp(&b.p_value)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| {
                b.activation_z
                    .abs()
                    .partial_cmp(&a.activation_z.abs())
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
    });

    hits
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TreeMapRect {
    pub term_id: String,
    pub term_name: String,
    pub category: String,
    pub x: f32,
    pub y: f32,
    pub w: f32,
    pub h: f32,
    pub activation_z: f64,
    pub neg_log10_p: f64,
    pub overlap_count: usize,
}

fn slice_dice_layout(
    items: &[(usize, f64)],
    x: f32,
    y: f32,
    w: f32,
    h: f32,
    horizontal: bool,
    out: &mut Vec<(usize, f32, f32, f32, f32)>,
) {
    if items.is_empty() || w <= 0.0 || h <= 0.0 {
        return;
    }
    if items.len() == 1 {
        out.push((items[0].0, x, y, w, h));
        return;
    }
    let total: f64 = items.iter().map(|it| it.1).sum();
    if total <= 0.0 {
        return;
    }

    let mut acc = 0.0f64;
    let half = total * 0.5;
    let mut split_idx = 1;
    for (i, &(_, weight)) in items.iter().enumerate() {
        acc += weight;
        if acc >= half {
            split_idx = (i + 1).min(items.len() - 1);
            break;
        }
    }

    let left_sum: f64 = items[..split_idx].iter().map(|it| it.1).sum();
    let ratio = (left_sum / total).clamp(0.05, 0.95) as f32;

    if horizontal {
        let w1 = w * ratio;
        slice_dice_layout(&items[..split_idx], x, y, w1, h, !horizontal, out);
        slice_dice_layout(&items[split_idx..], x + w1, y, w - w1, h, !horizontal, out);
    } else {
        let h1 = h * ratio;
        slice_dice_layout(&items[..split_idx], x, y, w, h1, !horizontal, out);
        slice_dice_layout(&items[split_idx..], x, y + h1, w, h - h1, !horizontal, out);
    }
}

/// Computes a two-level hierarchical TreeMap (grouped by functional category, sized by `-log10(p)`).
pub fn compute_treemap(
    effects: &[DownstreamEffectHit],
    width: f32,
    height: f32,
) -> Vec<TreeMapRect> {
    if effects.is_empty() {
        return Vec::new();
    }

    let mut by_cat: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (idx, hit) in effects.iter().take(40).enumerate() {
        by_cat.entry(hit.category.clone()).or_default().push(idx);
    }

    let cat_keys: Vec<String> = by_cat.keys().cloned().collect();
    let mut cat_weights: Vec<(usize, f64)> = cat_keys
        .iter()
        .enumerate()
        .map(|(cidx, k)| {
            let sum_w: f64 = by_cat[k]
                .iter()
                .map(|&i| effects[i].neg_log10_p.max(0.5))
                .sum();
            (cidx, sum_w)
        })
        .collect();
    cat_weights.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));

    let mut cat_boxes = Vec::new();
    slice_dice_layout(&cat_weights, 0.0, 0.0, width, height, width >= height, &mut cat_boxes);

    let mut rects = Vec::new();
    for (cidx, cx, cy, cw, ch) in cat_boxes {
        let cat_name = &cat_keys[cidx];
        let mut leaf_weights: Vec<(usize, f64)> = by_cat[cat_name]
            .iter()
            .map(|&i| (i, effects[i].neg_log10_p.max(0.5)))
            .collect();
        leaf_weights.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));

        let mut leaf_boxes = Vec::new();
        slice_dice_layout(&leaf_weights, cx, cy, cw, ch, cw >= ch, &mut leaf_boxes);

        for (hit_idx, lx, ly, lw, lh) in leaf_boxes {
            let hit = &effects[hit_idx];
            rects.push(TreeMapRect {
                term_id: hit.term_id.clone(),
                term_name: hit.term_name.clone(),
                category: hit.category.clone(),
                x: lx,
                y: ly,
                w: lw,
                h: lh,
                activation_z: hit.activation_z,
                neg_log10_p: hit.neg_log10_p,
                overlap_count: hit.overlap_genes.len(),
            });
        }
    }

    rects
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RegulatorEffectHit {
    pub regulators: Vec<(String, f64)>,
    pub shared_dataset_targets: Vec<(String, f64)>,
    pub downstream_phenotypes: Vec<(String, String, f64)>,
    pub consistency_score: f64,
}

/// Regulator Effects engine: merges top Upstream Regulators with Downstream Effects through
/// shared differentially expressed target molecules and ranks causal 3-tier networks by Consistency Score.
pub fn run_regulator_effects(
    ura_hits: &[UpstreamRegulatorHit],
    dea_hits: &[DownstreamEffectHit],
    active: &ActiveDataset,
    _kg: &KnowledgeGraph,
) -> Vec<RegulatorEffectHit> {
    let sig_ura: Vec<&UpstreamRegulatorHit> = ura_hits
        .iter()
        .filter(|u| u.predicted_state != PredictedState::Neutral && u.p_value <= 0.05)
        .take(15)
        .collect();

    let sig_dea: Vec<&DownstreamEffectHit> = dea_hits
        .iter()
        .filter(|d| d.activation_z.abs() >= 1.5 && d.p_value <= 0.05)
        .take(15)
        .collect();

    let mut results = Vec::new();

    for u in &sig_ura {
        let u_consistent_genes: BTreeSet<&str> = u
            .target_evidences
            .iter()
            .filter(|t| t.consistent)
            .map(|t| t.target_gene.as_str())
            .collect();

        if u_consistent_genes.len() < 2 {
            continue;
        }

        let mut matched_phenos = Vec::new();
        let mut bridged_genes = BTreeSet::new();

        for d in &sig_dea {
            let shared: Vec<&str> = d
                .overlap_genes
                .iter()
                .map(String::as_str)
                .filter(|g| u_consistent_genes.contains(g))
                .collect();

            if shared.len() >= 2 {
                for g in shared {
                    bridged_genes.insert(g.to_string());
                }
                matched_phenos.push((d.term_id.clone(), d.term_name.clone(), d.activation_z));
            }
        }

        if matched_phenos.is_empty() {
            continue;
        }

        matched_phenos.sort_by(|a, b| {
            b.2.abs()
                .partial_cmp(&a.2.abs())
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        matched_phenos.truncate(4);

        let target_tuples: Vec<(String, f64)> = bridged_genes
            .into_iter()
            .filter_map(|g| active.degs.get(&g).map(|m| (g, m.log2_fc)))
            .collect();

        let pheno_z_sum: f64 = matched_phenos.iter().map(|p| p.2.abs()).sum();
        let consistency_score =
            (u.activation_z.abs() + pheno_z_sum) * (target_tuples.len() as f64).sqrt();

        results.push(RegulatorEffectHit {
            regulators: vec![(u.regulator_id.clone(), u.activation_z)],
            shared_dataset_targets: target_tuples,
            downstream_phenotypes: matched_phenos,
            consistency_score,
        });
    }

    results.sort_by(|a, b| {
        b.consistency_score
            .partial_cmp(&a.consistency_score)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    results
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MediatorGeneScore {
    pub rank: usize,
    pub gene_symbol: String,
    pub log2_fc: f64,
    pub fdr: f64,
    pub upstream_regulator_count: usize,
    pub downstream_phenotype_count: usize,
    pub coherent_triads: usize,
    pub incoherent_triads: usize,
    pub coherence_ratio: f64,
    pub mediation_centrality_score: f64,
    pub upstream_regulators: Vec<String>,
    pub downstream_phenotypes: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PhenotypeDriverSummary {
    pub term_id: String,
    pub term_name: String,
    pub category: String,
    pub activation_z: f64,
    pub fdr: f64,
    pub coherent_triad_count: usize,
    pub incoherent_triad_count: usize,
    pub coherence_ratio: f64,
    pub unique_regulators: usize,
    pub unique_mediators: usize,
    pub top_regulator: Option<String>,
    pub top_mediator: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PhenotypeMediationReport {
    pub schema_version: String,
    pub dataset_name: String,
    pub significant_regulators_evaluated: usize,
    pub significant_phenotypes_evaluated: usize,
    pub total_mediation_triads: usize,
    pub coherent_mediation_triads: usize,
    pub overall_coherence_pct: f64,
    pub bottleneck_mediators: Vec<MediatorGeneScore>,
    pub phenotype_drivers: Vec<PhenotypeDriverSummary>,
}

/// Computes a 3-tier Upstream Regulator -> Bottleneck DEG Mediator -> Downstream Phenotype
/// causal mediation audit with exact 2-hop sign-coherence algebra.
///
/// A triad `(R, G, P)` is sign-coherent when:
/// - `R` is a significant directional regulator (`|Z_R| >= 1.5`, `p <= 0.05`) with a signed
///   consistent regulatory edge `R -> G` (`sign(Z_R) * sign(R->G) == sign(log2FC_G)`), and
/// - `P` is a significant directional downstream effect (`|Z_P| >= 1.5`, `p <= 0.05`) with a
///   signed process edge `G -> P` whose causal product satisfies
///   `sign(Z_R) * sign(R->G) * sign(G->P) == sign(Z_P)` (equivalently `sign(log2FC_G) * sign(G->P) == sign(Z_P)`).
pub fn compute_phenotype_mediation_audit(
    dataset_name: &str,
    ura_hits: &[UpstreamRegulatorHit],
    dea_hits: &[DownstreamEffectHit],
    active: &ActiveDataset,
    kg: &KnowledgeGraph,
) -> PhenotypeMediationReport {
    let sig_ura: Vec<&UpstreamRegulatorHit> = ura_hits
        .iter()
        .filter(|u| u.activation_z.is_finite() && u.activation_z.abs() >= 1.5 && u.p_value <= 0.05)
        .collect();

    let sig_dea: Vec<&DownstreamEffectHit> = dea_hits
        .iter()
        .filter(|d| d.activation_z.is_finite() && d.activation_z.abs() >= 1.5 && d.p_value <= 0.05)
        .collect();

    // Map each downstream process term_id -> (gene_symbol -> EdgeSign) from kg.in_edges_p.
    let mut pheno_gene_signs: BTreeMap<&str, BTreeMap<&str, EdgeSign>> = BTreeMap::new();
    for d in &sig_dea {
        if let Some(edge_indices) = kg.in_edges_p.get(&d.term_id) {
            let entry = pheno_gene_signs.entry(d.term_id.as_str()).or_default();
            for &eidx in edge_indices {
                if let Some(e) = kg.edges.get(eidx) {
                    entry.entry(e.source.as_str()).or_insert(e.sign);
                }
            }
        }
    }

    #[derive(Default)]
    struct GeneAccum {
        regulators: BTreeSet<String>,
        phenotypes: BTreeSet<String>,
        coherent: usize,
        incoherent: usize,
    }

    #[derive(Default)]
    struct PhenoAccum {
        regulators: BTreeMap<String, usize>,
        mediators: BTreeMap<String, usize>,
        coherent: usize,
        incoherent: usize,
    }

    let mut gene_acc: BTreeMap<String, GeneAccum> = BTreeMap::new();
    let mut pheno_acc: BTreeMap<String, PhenoAccum> = BTreeMap::new();
    let mut total_triads = 0usize;
    let mut coherent_triads = 0usize;

    for u in &sig_ura {
        let z_r_sign: i8 = if u.activation_z >= 0.0 { 1 } else { -1 };
        for ev in &u.target_evidences {
            if ev.edge_sign == EdgeSign::Ambiguous || !ev.consistent {
                continue;
            }
            if !active.degs.contains_key(&ev.target_gene) {
                continue;
            }
            let r_to_g = ev.edge_sign.as_i8();
            for d in &sig_dea {
                let g_to_p_sign = pheno_gene_signs
                    .get(d.term_id.as_str())
                    .and_then(|m| m.get(ev.target_gene.as_str()))
                    .copied()
                    .unwrap_or(EdgeSign::Ambiguous);
                if g_to_p_sign == EdgeSign::Ambiguous {
                    continue;
                }
                let z_p_sign: i8 = if d.activation_z >= 0.0 { 1 } else { -1 };
                let path_sign = i32::from(z_r_sign) * i32::from(r_to_g) * i32::from(g_to_p_sign.as_i8());
                let is_coherent = path_sign == i32::from(z_p_sign);

                total_triads += 1;
                let ga = gene_acc.entry(ev.target_gene.clone()).or_default();
                let pa = pheno_acc.entry(d.term_id.clone()).or_default();
                if is_coherent {
                    coherent_triads += 1;
                    ga.coherent += 1;
                    ga.regulators.insert(u.regulator_id.clone());
                    ga.phenotypes.insert(d.term_name.clone());
                    pa.coherent += 1;
                    *pa.regulators.entry(u.regulator_id.clone()).or_insert(0) += 1;
                    *pa.mediators.entry(ev.target_gene.clone()).or_insert(0) += 1;
                } else {
                    ga.incoherent += 1;
                    pa.incoherent += 1;
                }
            }
        }
    }

    let mut bottleneck_mediators: Vec<MediatorGeneScore> = gene_acc
        .into_iter()
        .filter_map(|(gene, acc)| {
            let total_g = acc.coherent + acc.incoherent;
            if total_g == 0 {
                return None;
            }
            let meas = active.degs.get(&gene)?;
            let coherence_ratio = (acc.coherent as f64) / (total_g as f64);
            let abs_fc = if meas.log2_fc.is_finite() {
                meas.log2_fc.abs()
            } else {
                0.0
            };
            let score = (acc.coherent as f64) * abs_fc;
            Some(MediatorGeneScore {
                rank: 0,
                gene_symbol: gene,
                log2_fc: if meas.log2_fc.is_finite() {
                    meas.log2_fc
                } else {
                    0.0
                },
                fdr: if meas.fdr.is_finite() {
                    meas.fdr
                } else {
                    1.0
                },
                upstream_regulator_count: acc.regulators.len(),
                downstream_phenotype_count: acc.phenotypes.len(),
                coherent_triads: acc.coherent,
                incoherent_triads: acc.incoherent,
                coherence_ratio,
                mediation_centrality_score: score,
                upstream_regulators: acc.regulators.into_iter().collect(),
                downstream_phenotypes: acc.phenotypes.into_iter().collect(),
            })
        })
        .collect();

    bottleneck_mediators.sort_by(|a, b| {
        b.mediation_centrality_score
            .partial_cmp(&a.mediation_centrality_score)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| b.coherent_triads.cmp(&a.coherent_triads))
            .then_with(|| a.gene_symbol.cmp(&b.gene_symbol))
    });
    for (idx, item) in bottleneck_mediators.iter_mut().enumerate() {
        item.rank = idx + 1;
    }

    let mut phenotype_drivers: Vec<PhenotypeDriverSummary> = sig_dea
        .iter()
        .filter_map(|d| {
            let acc = pheno_acc.get(&d.term_id)?;
            let total_p = acc.coherent + acc.incoherent;
            if total_p == 0 {
                return None;
            }
            let top_regulator = acc
                .regulators
                .iter()
                .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
                .map(|(k, _)| k.clone());
            let top_mediator = acc
                .mediators
                .iter()
                .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
                .map(|(k, _)| k.clone());
            Some(PhenotypeDriverSummary {
                term_id: d.term_id.clone(),
                term_name: d.term_name.clone(),
                category: d.category.clone(),
                activation_z: d.activation_z,
                fdr: d.fdr,
                coherent_triad_count: acc.coherent,
                incoherent_triad_count: acc.incoherent,
                coherence_ratio: (acc.coherent as f64) / (total_p as f64),
                unique_regulators: acc.regulators.len(),
                unique_mediators: acc.mediators.len(),
                top_regulator,
                top_mediator,
            })
        })
        .collect();

    phenotype_drivers.sort_by(|a, b| {
        b.coherent_triad_count
            .cmp(&a.coherent_triad_count)
            .then_with(|| {
                b.activation_z
                    .abs()
                    .partial_cmp(&a.activation_z.abs())
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .then_with(|| a.term_id.cmp(&b.term_id))
    });

    let overall_coherence_pct = if total_triads > 0 {
        100.0 * (coherent_triads as f64) / (total_triads as f64)
    } else {
        0.0
    };

    PhenotypeMediationReport {
        schema_version: "1.0.0".to_string(),
        dataset_name: dataset_name.to_string(),
        significant_regulators_evaluated: sig_ura.len(),
        significant_phenotypes_evaluated: sig_dea.len(),
        total_mediation_triads: total_triads,
        coherent_mediation_triads: coherent_triads,
        overall_coherence_pct,
        bottleneck_mediators,
        phenotype_drivers,
    }
}

fn json_escape_dea(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if c.is_control() => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}

pub fn format_phenotype_mediation_json(report: &PhenotypeMediationReport) -> String {
    use std::fmt::Write as _;
    let mut out = String::from("{\n");
    let _ = writeln!(out, "  \"schema_version\": \"{}\",", json_escape_dea(&report.schema_version));
    let _ = writeln!(out, "  \"dataset_name\": \"{}\",", json_escape_dea(&report.dataset_name));
    let _ = writeln!(out, "  \"significant_regulators_evaluated\": {},", report.significant_regulators_evaluated);
    let _ = writeln!(out, "  \"significant_phenotypes_evaluated\": {},", report.significant_phenotypes_evaluated);
    let _ = writeln!(out, "  \"total_mediation_triads\": {},", report.total_mediation_triads);
    let _ = writeln!(out, "  \"coherent_mediation_triads\": {},", report.coherent_mediation_triads);
    let _ = writeln!(out, "  \"overall_coherence_pct\": {:.4},", report.overall_coherence_pct);
    let _ = writeln!(out, "  \"bottleneck_mediators\": [");
    for (idx, m) in report.bottleneck_mediators.iter().enumerate() {
        let comma = if idx + 1 < report.bottleneck_mediators.len() { "," } else { "" };
        let regs: Vec<String> = m.upstream_regulators.iter().map(|r| format!("\"{}\"", json_escape_dea(r))).collect();
        let phenos: Vec<String> = m.downstream_phenotypes.iter().map(|p| format!("\"{}\"", json_escape_dea(p))).collect();
        let _ = writeln!(
            out,
            "    {{\"rank\": {}, \"gene_symbol\": \"{}\", \"log2_fc\": {:.4}, \"fdr\": {:.6e}, \"upstream_regulator_count\": {}, \"downstream_phenotype_count\": {}, \"coherent_triads\": {}, \"incoherent_triads\": {}, \"coherence_ratio\": {:.4}, \"mediation_centrality_score\": {:.4}, \"upstream_regulators\": [{}], \"downstream_phenotypes\": [{}]}}{}",
            m.rank,
            json_escape_dea(&m.gene_symbol),
            m.log2_fc,
            m.fdr,
            m.upstream_regulator_count,
            m.downstream_phenotype_count,
            m.coherent_triads,
            m.incoherent_triads,
            m.coherence_ratio,
            m.mediation_centrality_score,
            regs.join(", "),
            phenos.join(", "),
            comma
        );
    }
    let _ = writeln!(out, "  ],");
    let _ = writeln!(out, "  \"phenotype_drivers\": [");
    for (idx, p) in report.phenotype_drivers.iter().enumerate() {
        let comma = if idx + 1 < report.phenotype_drivers.len() { "," } else { "" };
        let top_r = p.top_regulator.as_deref().map(|s| format!("\"{}\"", json_escape_dea(s))).unwrap_or_else(|| "null".to_string());
        let top_m = p.top_mediator.as_deref().map(|s| format!("\"{}\"", json_escape_dea(s))).unwrap_or_else(|| "null".to_string());
        let _ = writeln!(
            out,
            "    {{\"term_id\": \"{}\", \"term_name\": \"{}\", \"category\": \"{}\", \"activation_z\": {:.4}, \"fdr\": {:.6e}, \"coherent_triad_count\": {}, \"incoherent_triad_count\": {}, \"coherence_ratio\": {:.4}, \"unique_regulators\": {}, \"unique_mediators\": {}, \"top_regulator\": {}, \"top_mediator\": {}}}{}",
            json_escape_dea(&p.term_id),
            json_escape_dea(&p.term_name),
            json_escape_dea(&p.category),
            p.activation_z,
            p.fdr,
            p.coherent_triad_count,
            p.incoherent_triad_count,
            p.coherence_ratio,
            p.unique_regulators,
            p.unique_mediators,
            top_r,
            top_m,
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    out.push_str("}\n");
    out
}

fn csv_escape_field(s: &str) -> String {
    if s.contains(',') || s.contains('"') || s.contains('\n') || s.contains('\r') {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

pub fn format_phenotype_mediation_csv(report: &PhenotypeMediationReport) -> String {
    let mut out = String::from(
        "rank,gene_symbol,log2_fc,fdr,upstream_regulator_count,downstream_phenotype_count,coherent_triads,incoherent_triads,coherence_ratio,mediation_centrality_score,upstream_regulators,downstream_phenotypes\n",
    );
    for m in &report.bottleneck_mediators {
        out.push_str(&format!(
            "{},{},{:.4},{:.4e},{},{},{},{},{:.4},{:.4},{},{}\n",
            m.rank,
            csv_escape_field(&m.gene_symbol),
            m.log2_fc,
            m.fdr,
            m.upstream_regulator_count,
            m.downstream_phenotype_count,
            m.coherent_triads,
            m.incoherent_triads,
            m.coherence_ratio,
            m.mediation_centrality_score,
            csv_escape_field(&m.upstream_regulators.join("; ")),
            csv_escape_field(&m.downstream_phenotypes.join("; ")),
        ));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dataset::builtin_cohorts;
    use crate::seed_kb::build_seed_knowledge_graph;
    use crate::ura::run_upstream_regulators;
    use crate::CoreAnalysisConfig;

    #[test]
    fn phenotype_mediation_audit_recovers_coherent_inflammatory_bottlenecks() {
        let kg = build_seed_knowledge_graph();
        let cohorts = builtin_cohorts();
        let ds = &cohorts[0];
        let cfg = CoreAnalysisConfig::default();
        let active = ds.filter_active(cfg.abs_log2fc_cutoff, cfg.fdr_cutoff, &kg);
        let ura = run_upstream_regulators(&active, &kg, &cfg);
        let dea = run_downstream_effects(&active, &kg);

        let audit = compute_phenotype_mediation_audit(&ds.name, &ura, &dea, &active, &kg);
        assert!(audit.significant_regulators_evaluated >= 3);
        assert!(audit.significant_phenotypes_evaluated >= 1);
        assert!(audit.total_mediation_triads >= 1);
        assert!(audit.coherent_mediation_triads <= audit.total_mediation_triads);
        assert!(audit.overall_coherence_pct >= 0.0 && audit.overall_coherence_pct <= 100.0);
        assert!(!audit.bottleneck_mediators.is_empty());
        assert_eq!(audit.bottleneck_mediators[0].rank, 1);

        // Verify descending mediation_centrality_score order
        for w in audit.bottleneck_mediators.windows(2) {
            assert!(w[0].mediation_centrality_score >= w[1].mediation_centrality_score - 1e-12);
        }

        let json = format_phenotype_mediation_json(&audit);
        assert!(json.contains("\"bottleneck_mediators\""));
        let csv = format_phenotype_mediation_csv(&audit);
        assert!(csv.starts_with("rank,gene_symbol,log2_fc,fdr,"));
        assert!(csv.lines().count() >= 2);
    }

    #[test]
    fn phenotype_mediation_audit_handles_empty_hits_cleanly() {
        let kg = build_seed_knowledge_graph();
        let cohorts = builtin_cohorts();
        let ds = &cohorts[0];
        let active = ds.filter_active(1.0, 0.05, &kg);
        let audit = compute_phenotype_mediation_audit("empty", &[], &[], &active, &kg);
        assert_eq!(audit.total_mediation_triads, 0);
        assert_eq!(audit.coherent_mediation_triads, 0);
        assert_eq!(audit.overall_coherence_pct, 0.0);
        assert!(audit.bottleneck_mediators.is_empty());
        assert!(audit.phenotype_drivers.is_empty());
    }
}
