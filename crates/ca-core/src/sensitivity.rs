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

//! Multi-Cutoff Robustness & Sensitivity Audit for Causal Atlas.
//!
//! Evaluates upstream regulator Z-scores, canonical pathway enrichments, and
//! perturbation reverser rankings across the three canonical differential-expression
//! threshold presets (`Stringent`, `Standard`, `Exploratory`) to distinguish
//! threshold-invariant biological drivers (`CoreRobust`) from cutoff-fragile or
//! sign-flipping artifacts.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::canonical::run_canonical_pathways;
use crate::dataset::ExpressionDataset;
use crate::graph::KnowledgeGraph;
use crate::perturb::run_perturbation_match;
use crate::ura::run_upstream_regulators;
use crate::CoreAnalysisConfig;

/// Canonical differential-expression threshold preset definition.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CutoffPresetSpec {
    pub label: String,
    pub abs_log2fc_cutoff: f64,
    pub fdr_cutoff: f64,
}

/// Summary telemetry for one cutoff preset run.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CutoffPresetSnapshot {
    pub label: String,
    pub abs_log2fc_cutoff: f64,
    pub fdr_cutoff: f64,
    pub active_genes: usize,
    pub up_genes: usize,
    pub down_genes: usize,
    pub significant_regulators: usize,
    pub significant_pathways: usize,
    pub top_regulator_id: Option<String>,
    pub top_regulator_z: Option<f64>,
    pub top_reverser_id: Option<String>,
    pub top_reverser_score: Option<f64>,
}

/// Cross-cutoff stability classification for an upstream regulator.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum RegulatorStabilityClass {
    /// Significant (`|Z| >= 2.0` & `FDR <= 0.05`) with consistent sign in all 3 presets.
    CoreRobust,
    /// Significant with consistent sign in 2 of 3 presets.
    Moderate,
    /// Significant in exactly 1 preset (cutoff-sensitive).
    ThresholdSensitive,
    /// Exhibits opposite Z-score signs across scored presets.
    SignFlip,
    /// Scored in at least one preset, but never reached significance.
    Subthreshold,
}

impl RegulatorStabilityClass {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::CoreRobust => "CoreRobust",
            Self::Moderate => "Moderate",
            Self::ThresholdSensitive => "ThresholdSensitive",
            Self::SignFlip => "SignFlip",
            Self::Subthreshold => "Subthreshold",
        }
    }
}

/// Per-regulator multi-cutoff sensitivity and rank-stability metrics.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RegulatorSensitivityRow {
    pub regulator_id: String,
    pub regulator_name: String,
    pub stability_class: RegulatorStabilityClass,
    pub significant_presets: usize,
    pub z_stringent: Option<f64>,
    pub z_standard: Option<f64>,
    pub z_exploratory: Option<f64>,
    pub z_span: f64,
    pub mean_abs_z: f64,
    pub mean_rank: f64,
    pub sign_consistent: bool,
}

/// Full multi-cutoff sensitivity and robustness audit report.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CutoffSensitivityReport {
    pub dataset_name: String,
    pub presets: Vec<CutoffPresetSnapshot>,
    pub spearman_rho_stringent_vs_standard: Option<f64>,
    pub spearman_rho_standard_vs_exploratory: Option<f64>,
    pub jaccard_regulators_stringent_vs_standard: f64,
    pub jaccard_regulators_standard_vs_exploratory: f64,
    pub jaccard_pathways_stringent_vs_standard: f64,
    pub jaccard_pathways_standard_vs_exploratory: f64,
    pub core_robust_regulators: usize,
    pub moderate_regulators: usize,
    pub threshold_sensitive_regulators: usize,
    pub sign_flip_regulators: usize,
    pub regulators: Vec<RegulatorSensitivityRow>,
}

/// Returns the three canonical Causal Atlas differential-expression cutoff presets.
pub fn canonical_cutoff_presets() -> [CutoffPresetSpec; 3] {
    [
        CutoffPresetSpec {
            label: "Stringent".to_string(),
            abs_log2fc_cutoff: 1.5,
            fdr_cutoff: 0.01,
        },
        CutoffPresetSpec {
            label: "Standard".to_string(),
            abs_log2fc_cutoff: 1.0,
            fdr_cutoff: 0.05,
        },
        CutoffPresetSpec {
            label: "Exploratory".to_string(),
            abs_log2fc_cutoff: 0.5,
            fdr_cutoff: 0.10,
        },
    ]
}

fn jaccard_sets(a: &BTreeSet<String>, b: &BTreeSet<String>) -> f64 {
    let union = a.union(b).count();
    if union == 0 {
        return 1.0;
    }
    let inter = a.intersection(b).count();
    inter as f64 / union as f64
}

fn average_ranks(values: &[f64]) -> Vec<f64> {
    let n = values.len();
    let mut indexed: Vec<(usize, f64)> = values.iter().copied().enumerate().collect();
    indexed.sort_by(|a, b| a.1.total_cmp(&b.1));
    let mut ranks = vec![0.0; n];
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && (indexed[j].1 - indexed[i].1).abs() <= 1e-12 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for item in &indexed[i..j] {
            ranks[item.0] = avg_rank;
        }
        i = j;
    }
    ranks
}

fn spearman_rho_maps(a: &BTreeMap<String, f64>, b: &BTreeMap<String, f64>) -> Option<f64> {
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    for (k, &va) in a {
        if let Some(&vb) = b.get(k) {
            if va.is_finite() && vb.is_finite() {
                xs.push(va);
                ys.push(vb);
            }
        }
    }
    if xs.len() < 2 {
        return None;
    }
    let rx = average_ranks(&xs);
    let ry = average_ranks(&ys);
    let n = rx.len() as f64;
    let mean_x = rx.iter().sum::<f64>() / n;
    let mean_y = ry.iter().sum::<f64>() / n;
    let mut cov = 0.0;
    let mut vx = 0.0;
    let mut vy = 0.0;
    for i in 0..rx.len() {
        let dx = rx[i] - mean_x;
        let dy = ry[i] - mean_y;
        cov += dx * dy;
        vx += dx * dx;
        vy += dy * dy;
    }
    if vx <= 1e-15 || vy <= 1e-15 {
        return None;
    }
    Some((cov / (vx * vy).sqrt()).clamp(-1.0, 1.0))
}

/// Runs the deterministic Multi-Cutoff Robustness & Sensitivity Audit across
/// `Stringent`, `Standard`, and `Exploratory` DEG thresholds.
pub fn compute_cutoff_sensitivity_audit(
    dataset: &ExpressionDataset,
    kg: &KnowledgeGraph,
) -> CutoffSensitivityReport {
    let specs = canonical_cutoff_presets();
    let mut snapshots = Vec::with_capacity(3);
    let mut sig_reg_sets: Vec<BTreeSet<String>> = Vec::with_capacity(3);
    let mut sig_path_sets: Vec<BTreeSet<String>> = Vec::with_capacity(3);
    let mut z_maps: Vec<BTreeMap<String, f64>> = Vec::with_capacity(3);
    let mut rank_maps: Vec<BTreeMap<String, usize>> = Vec::with_capacity(3);
    let mut reg_names: BTreeMap<String, String> = BTreeMap::new();

    for spec in &specs {
        let active = dataset.filter_active(spec.abs_log2fc_cutoff, spec.fdr_cutoff, kg);
        let summary = active.summary();
        let cfg = CoreAnalysisConfig {
            abs_log2fc_cutoff: spec.abs_log2fc_cutoff,
            fdr_cutoff: spec.fdr_cutoff,
            cna_permutations: 0,
            ..CoreAnalysisConfig::default()
        };
        let pathways = run_canonical_pathways(&active, kg);
        let regulators = run_upstream_regulators(&active, kg, &cfg);
        let perturbations = run_perturbation_match(&active, kg);

        let mut sig_regs = BTreeSet::new();
        let mut z_map = BTreeMap::new();
        let mut r_map = BTreeMap::new();
        for (idx, hit) in regulators.iter().enumerate() {
            reg_names
                .entry(hit.regulator_id.clone())
                .or_insert_with(|| hit.regulator_name.clone());
            z_map.insert(hit.regulator_id.clone(), hit.activation_z);
            r_map.insert(hit.regulator_id.clone(), idx + 1);
            if hit.activation_z.abs() >= 2.0 && hit.fdr <= 0.05 {
                sig_regs.insert(hit.regulator_id.clone());
            }
        }

        let sig_paths: BTreeSet<String> = pathways
            .iter()
            .filter(|p| p.fdr <= 0.05)
            .map(|p| p.pathway_id.clone())
            .collect();

        let top_reg = regulators.first();
        let top_rev = perturbations
            .iter()
            .filter(|p| p.connectivity_score < 0.0)
            .min_by(|a, b| a.connectivity_score.total_cmp(&b.connectivity_score));

        snapshots.push(CutoffPresetSnapshot {
            label: spec.label.clone(),
            abs_log2fc_cutoff: spec.abs_log2fc_cutoff,
            fdr_cutoff: spec.fdr_cutoff,
            active_genes: summary.active_genes,
            up_genes: summary.upregulated_count,
            down_genes: summary.downregulated_count,
            significant_regulators: sig_regs.len(),
            significant_pathways: sig_paths.len(),
            top_regulator_id: top_reg.map(|r| r.regulator_id.clone()),
            top_regulator_z: top_reg.map(|r| r.activation_z),
            top_reverser_id: top_rev.map(|p| p.perturbagen.clone()),
            top_reverser_score: top_rev.map(|p| p.connectivity_score),
        });

        sig_reg_sets.push(sig_regs);
        sig_path_sets.push(sig_paths);
        z_maps.push(z_map);
        rank_maps.push(r_map);
    }

    let spearman_rho_stringent_vs_standard = spearman_rho_maps(&z_maps[0], &z_maps[1]);
    let spearman_rho_standard_vs_exploratory = spearman_rho_maps(&z_maps[1], &z_maps[2]);
    let jaccard_regulators_stringent_vs_standard = jaccard_sets(&sig_reg_sets[0], &sig_reg_sets[1]);
    let jaccard_regulators_standard_vs_exploratory =
        jaccard_sets(&sig_reg_sets[1], &sig_reg_sets[2]);
    let jaccard_pathways_stringent_vs_standard = jaccard_sets(&sig_path_sets[0], &sig_path_sets[1]);
    let jaccard_pathways_standard_vs_exploratory =
        jaccard_sets(&sig_path_sets[1], &sig_path_sets[2]);

    let mut rows = Vec::with_capacity(reg_names.len());
    let mut core_robust = 0usize;
    let mut moderate = 0usize;
    let mut threshold_sensitive = 0usize;
    let mut sign_flip = 0usize;

    for (reg_id, reg_name) in reg_names {
        let z0 = z_maps[0].get(&reg_id).copied();
        let z1 = z_maps[1].get(&reg_id).copied();
        let z2 = z_maps[2].get(&reg_id).copied();
        let scored_zs: Vec<f64> = [z0, z1, z2].into_iter().flatten().collect();

        let has_pos = scored_zs.iter().any(|&z| z > 1e-9);
        let has_neg = scored_zs.iter().any(|&z| z < -1e-9);
        let sign_consistent = !(has_pos && has_neg);

        let sig_count = (0..3)
            .filter(|&i| sig_reg_sets[i].contains(&reg_id))
            .count();

        let stability_class = if !sign_consistent {
            sign_flip += 1;
            RegulatorStabilityClass::SignFlip
        } else if sig_count == 3 {
            core_robust += 1;
            RegulatorStabilityClass::CoreRobust
        } else if sig_count == 2 {
            moderate += 1;
            RegulatorStabilityClass::Moderate
        } else if sig_count == 1 {
            threshold_sensitive += 1;
            RegulatorStabilityClass::ThresholdSensitive
        } else {
            RegulatorStabilityClass::Subthreshold
        };

        let (z_span, mean_abs_z) = if scored_zs.is_empty() {
            (0.0, 0.0)
        } else {
            let min_z = scored_zs.iter().copied().fold(f64::INFINITY, f64::min);
            let max_z = scored_zs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let mean_abs =
                scored_zs.iter().map(|z| z.abs()).sum::<f64>() / scored_zs.len() as f64;
            (max_z - min_z, mean_abs)
        };

        let ranks: Vec<f64> = (0..3)
            .filter_map(|i| rank_maps[i].get(&reg_id).map(|&r| r as f64))
            .collect();
        let mean_rank = if ranks.is_empty() {
            0.0
        } else {
            ranks.iter().sum::<f64>() / ranks.len() as f64
        };

        rows.push(RegulatorSensitivityRow {
            regulator_id: reg_id,
            regulator_name: reg_name,
            stability_class,
            significant_presets: sig_count,
            z_stringent: z0,
            z_standard: z1,
            z_exploratory: z2,
            z_span,
            mean_abs_z,
            mean_rank,
            sign_consistent,
        });
    }

    rows.sort_by(|a, b| {
        b.significant_presets
            .cmp(&a.significant_presets)
            .then_with(|| b.mean_abs_z.total_cmp(&a.mean_abs_z))
            .then_with(|| a.regulator_id.cmp(&b.regulator_id))
    });

    CutoffSensitivityReport {
        dataset_name: dataset.name.clone(),
        presets: snapshots,
        spearman_rho_stringent_vs_standard,
        spearman_rho_standard_vs_exploratory,
        jaccard_regulators_stringent_vs_standard,
        jaccard_regulators_standard_vs_exploratory,
        jaccard_pathways_stringent_vs_standard,
        jaccard_pathways_standard_vs_exploratory,
        core_robust_regulators: core_robust,
        moderate_regulators: moderate,
        threshold_sensitive_regulators: threshold_sensitive,
        sign_flip_regulators: sign_flip,
        regulators: rows,
    }
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push(' '),
            c => out.push(c),
        }
    }
    out
}

fn fmt_json_opt_f64(v: Option<f64>) -> String {
    match v {
        Some(x) if x.is_finite() => format!("{x:.4}"),
        _ => "null".to_string(),
    }
}

fn fmt_json_opt_str(v: Option<&str>) -> String {
    match v {
        Some(s) => format!("\"{}\"", json_escape(s)),
        None => "null".to_string(),
    }
}

/// Serializes a [`CutoffSensitivityReport`] as deterministic pretty-printed JSON.
pub fn format_cutoff_sensitivity_json(report: &CutoffSensitivityReport) -> String {
    use std::fmt::Write as _;
    let mut out = String::from("{\n");
    let _ = writeln!(
        out,
        "  \"dataset_name\": \"{}\",",
        json_escape(&report.dataset_name)
    );
    let _ = writeln!(
        out,
        "  \"spearman_rho_stringent_vs_standard\": {},",
        fmt_json_opt_f64(report.spearman_rho_stringent_vs_standard)
    );
    let _ = writeln!(
        out,
        "  \"spearman_rho_standard_vs_exploratory\": {},",
        fmt_json_opt_f64(report.spearman_rho_standard_vs_exploratory)
    );
    let _ = writeln!(
        out,
        "  \"jaccard_regulators_stringent_vs_standard\": {:.4},",
        report.jaccard_regulators_stringent_vs_standard
    );
    let _ = writeln!(
        out,
        "  \"jaccard_regulators_standard_vs_exploratory\": {:.4},",
        report.jaccard_regulators_standard_vs_exploratory
    );
    let _ = writeln!(
        out,
        "  \"jaccard_pathways_stringent_vs_standard\": {:.4},",
        report.jaccard_pathways_stringent_vs_standard
    );
    let _ = writeln!(
        out,
        "  \"jaccard_pathways_standard_vs_exploratory\": {:.4},",
        report.jaccard_pathways_standard_vs_exploratory
    );
    let _ = writeln!(
        out,
        "  \"core_robust_regulators\": {},",
        report.core_robust_regulators
    );
    let _ = writeln!(
        out,
        "  \"moderate_regulators\": {},",
        report.moderate_regulators
    );
    let _ = writeln!(
        out,
        "  \"threshold_sensitive_regulators\": {},",
        report.threshold_sensitive_regulators
    );
    let _ = writeln!(
        out,
        "  \"sign_flip_regulators\": {},",
        report.sign_flip_regulators
    );
    let _ = writeln!(out, "  \"presets\": [");
    for (idx, p) in report.presets.iter().enumerate() {
        let comma = if idx + 1 < report.presets.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"label\": \"{}\", \"abs_log2fc_cutoff\": {:.2}, \"fdr_cutoff\": {:.4}, \"active_genes\": {}, \"up_genes\": {}, \"down_genes\": {}, \"significant_regulators\": {}, \"significant_pathways\": {}, \"top_regulator_id\": {}, \"top_regulator_z\": {}, \"top_reverser_id\": {}, \"top_reverser_score\": {}}}{}",
            json_escape(&p.label),
            p.abs_log2fc_cutoff,
            p.fdr_cutoff,
            p.active_genes,
            p.up_genes,
            p.down_genes,
            p.significant_regulators,
            p.significant_pathways,
            fmt_json_opt_str(p.top_regulator_id.as_deref()),
            fmt_json_opt_f64(p.top_regulator_z),
            fmt_json_opt_str(p.top_reverser_id.as_deref()),
            fmt_json_opt_f64(p.top_reverser_score),
            comma
        );
    }
    let _ = writeln!(out, "  ],");
    let _ = writeln!(out, "  \"regulators\": [");
    for (idx, r) in report.regulators.iter().enumerate() {
        let comma = if idx + 1 < report.regulators.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            out,
            "    {{\"regulator_id\": \"{}\", \"regulator_name\": \"{}\", \"stability_class\": \"{}\", \"significant_presets\": {}, \"z_stringent\": {}, \"z_standard\": {}, \"z_exploratory\": {}, \"z_span\": {:.4}, \"mean_abs_z\": {:.4}, \"mean_rank\": {:.2}, \"sign_consistent\": {}}}{}",
            json_escape(&r.regulator_id),
            json_escape(&r.regulator_name),
            r.stability_class.as_str(),
            r.significant_presets,
            fmt_json_opt_f64(r.z_stringent),
            fmt_json_opt_f64(r.z_standard),
            fmt_json_opt_f64(r.z_exploratory),
            r.z_span,
            r.mean_abs_z,
            r.mean_rank,
            r.sign_consistent,
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    out.push_str("}\n");
    out
}

fn csv_escape(s: &str) -> String {
    if s.contains(',') || s.contains('"') || s.contains('\n') || s.contains('\r') {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

fn fmt_opt_f64(v: Option<f64>) -> String {
    match v {
        Some(x) if x.is_finite() => format!("{x:.4}"),
        _ => String::new(),
    }
}

/// Formats per-regulator multi-cutoff sensitivity rows as RFC 4180 CSV.
pub fn format_cutoff_sensitivity_csv(report: &CutoffSensitivityReport) -> String {
    let mut out = String::from(
        "regulator_id,regulator_name,stability_class,significant_presets,z_stringent,z_standard,z_exploratory,z_span,mean_abs_z,mean_rank,sign_consistent\n",
    );
    for r in &report.regulators {
        out.push_str(&format!(
            "{},{},{},{},{},{},{},{:.4},{:.4},{:.2},{}\n",
            csv_escape(&r.regulator_id),
            csv_escape(&r.regulator_name),
            r.stability_class.as_str(),
            r.significant_presets,
            fmt_opt_f64(r.z_stringent),
            fmt_opt_f64(r.z_standard),
            fmt_opt_f64(r.z_exploratory),
            r.z_span,
            r.mean_abs_z,
            r.mean_rank,
            r.sign_consistent,
        ));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dataset::builtin_cohorts;
    use crate::seed_kb::build_seed_knowledge_graph;

    #[test]
    fn cutoff_sensitivity_recovers_core_robust_tnf_and_monotonic_degs() {
        let kg = build_seed_knowledge_graph();
        let cohorts = builtin_cohorts();
        let report = compute_cutoff_sensitivity_audit(&cohorts[0], &kg);

        assert_eq!(report.presets.len(), 3);
        assert!(
            report.presets[0].active_genes <= report.presets[1].active_genes
                && report.presets[1].active_genes <= report.presets[2].active_genes,
            "Active DEG counts must increase monotonically from Stringent to Exploratory: {:?}",
            report
                .presets
                .iter()
                .map(|p| p.active_genes)
                .collect::<Vec<_>>()
        );
        assert!(report.core_robust_regulators >= 1);

        let tnf = report
            .regulators
            .iter()
            .find(|r| r.regulator_id == "TNF")
            .expect("TNF must appear in sensitivity audit");
        assert_eq!(tnf.stability_class, RegulatorStabilityClass::CoreRobust);
        assert!(tnf.sign_consistent);
        assert_eq!(tnf.significant_presets, 3);

        if let Some(rho) = report.spearman_rho_stringent_vs_standard {
            assert!(rho.is_finite() && rho > 0.5, "Expected rho > 0.5, got {rho}");
        }
    }

    #[test]
    fn cutoff_sensitivity_json_and_csv_roundtrip() {
        let kg = build_seed_knowledge_graph();
        let cohorts = builtin_cohorts();
        let report = compute_cutoff_sensitivity_audit(&cohorts[0], &kg);

        let json = format_cutoff_sensitivity_json(&report);
        assert!(json.contains("\"core_robust_regulators\""));
        assert!(json.contains("\"TNF\""));
        assert!(json.contains("\"CoreRobust\""));

        let csv = format_cutoff_sensitivity_csv(&report);
        assert!(csv.starts_with("regulator_id,regulator_name,stability_class,"));
        assert!(csv.contains("TNF,"));
        assert!(csv.contains("CoreRobust"));
    }

    #[test]
    fn cutoff_sensitivity_handles_empty_dataset_gracefully() {
        let kg = build_seed_knowledge_graph();
        let empty = ExpressionDataset {
            name: "Empty Control".to_string(),
            description: "No genes".to_string(),
            rows: Vec::new(),
        };
        let report = compute_cutoff_sensitivity_audit(&empty, &kg);
        assert_eq!(report.presets.len(), 3);
        assert_eq!(report.core_robust_regulators, 0);
        assert!(report.regulators.is_empty());
        assert_eq!(report.jaccard_regulators_stringent_vs_standard, 1.0);
    }
}
