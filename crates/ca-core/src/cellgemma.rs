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

use crate::dataset::{ExpressionDataset, GeneMeasurement};
use crate::graph::{PerturbationKind, PerturbationSignature};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use thiserror::Error;

pub const DEFAULT_CELLGEMMA_MODEL_ID: &str = "google/cellgemma-e4b";
pub const CELLGEMMA_HF_URL: &str = "https://huggingface.co/google/cellgemma-e4b";

#[derive(Debug, Error)]
pub enum CellGemmaError {
    #[error("Perturbagen name must not be empty")]
    EmptyPerturbagen,
    #[error("CellGemma input payload is empty")]
    EmptyInput,
    #[error("No valid +GENE / -GENE residual tokens found in CellGemma output")]
    NoValidTokens,
    #[error("Invalid CellGemma payload format: {0}")]
    InvalidFormat(String),
}

/// Perturbation specification matching CellGemma's biological context inputs.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct CellGemmaPerturbationSpec {
    pub perturbagen: String,
    pub kind: PerturbationKind,
    pub cell_context: String,
    #[serde(default)]
    pub dose_or_condition: Option<String>,
    #[serde(default)]
    pub smiles: Option<String>,
    #[serde(default)]
    pub decoder_dataset: Option<String>,
}

impl Default for CellGemmaPerturbationSpec {
    fn default() -> Self {
        Self {
            perturbagen: String::new(),
            kind: PerturbationKind::SmallMoleculeCompound,
            cell_context: "HUVEC".to_string(),
            dose_or_condition: None,
            smiles: None,
            decoder_dataset: None,
        }
    }
}

/// Structured input for building CellGemma's strict non-conversational Gemma 4 prompt.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CellGemmaPromptInput {
    pub spec: CellGemmaPerturbationSpec,
    pub source_genes: Vec<String>,
    #[serde(default)]
    pub mean_global_genes: Vec<String>,
}

/// A single residual gene entry decoded from CellGemma Stage 1 (`+GENE`/`-GENE`) and optional Stage 2 LFC.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ResidualGeneToken {
    pub symbol: String,
    /// `+1` for upregulated (`+GENE`), `-1` for downregulated (`-GENE`).
    pub direction: i8,
    /// 1-based ordinal rank in the residual prediction sequence.
    pub rank: usize,
    #[serde(default)]
    pub predicted_log2_fc: Option<f64>,
    #[serde(default)]
    pub predicted_expression: Option<f64>,
}

/// Cached or imported CellGemma perturbation prediction record.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CellGemmaPrediction {
    pub prediction_id: String,
    pub model_id: String,
    pub spec: CellGemmaPerturbationSpec,
    #[serde(default)]
    pub mechanism_of_action: String,
    #[serde(default)]
    pub stage1_raw_tokens: String,
    pub residual_genes: Vec<ResidualGeneToken>,
    #[serde(default)]
    pub stage2_decoder_used: Option<String>,
    #[serde(default)]
    pub source_url: String,
    #[serde(default)]
    pub created_at_unix: u64,
}

fn normalize_gene_list(genes: &[String]) -> Vec<String> {
    let mut seen = BTreeSet::new();
    let mut out = Vec::with_capacity(genes.len());
    for g in genes {
        let sym = g.trim().to_uppercase();
        if is_valid_gene_symbol(&sym) && seen.insert(sym.clone()) {
            out.push(sym);
        }
    }
    out
}

fn is_valid_gene_symbol(sym: &str) -> bool {
    let bytes = sym.as_bytes();
    if bytes.is_empty() || bytes.len() > 32 {
        return false;
    }
    if !bytes[0].is_ascii_alphabetic() {
        return false;
    }
    bytes
        .iter()
        .all(|b| b.is_ascii_alphanumeric() || *b == b'-' || *b == b'.' || *b == b'_')
}

/// Constructs CellGemma's strict non-conversational Gemma 4 turn prompt.
pub fn build_cellgemma_prompt(input: &CellGemmaPromptInput) -> Result<String, CellGemmaError> {
    let perturbagen = input.spec.perturbagen.trim();
    if perturbagen.is_empty() {
        return Err(CellGemmaError::EmptyPerturbagen);
    }

    let context = if input.spec.cell_context.trim().is_empty() {
        "Unspecified cell context"
    } else {
        input.spec.cell_context.trim()
    };

    let mut pert_line = format!(
        "Perturbation: {} ({}; context: {}",
        perturbagen,
        input.spec.kind.label(),
        context
    );
    if let Some(ref dose) = input.spec.dose_or_condition {
        let d = dose.trim();
        if !d.is_empty() {
            pert_line.push_str(&format!("; dose: {d}"));
        }
    }
    if let Some(ref smiles) = input.spec.smiles {
        let s = smiles.trim();
        if !s.is_empty() {
            pert_line.push_str(&format!("; SMILES: {s}"));
        }
    }
    pert_line.push(')');

    let src_norm = normalize_gene_list(&input.source_genes);
    let mean_norm = if input.mean_global_genes.is_empty() {
        src_norm.clone()
    } else {
        normalize_gene_list(&input.mean_global_genes)
    };

    let src_str = src_norm.join(" ");
    let mean_str = mean_norm.join(" ");

    Ok(format!(
        "<bos><|turn>user\nPredict the transcriptional response for the given perturbation.\n{pert_line}\nSource: {src_str}\nMean Global prediction: {mean_str}\n<turn|>\n<|turn>model\n"
    ))
}

/// Derives a ranked baseline gene symbol list from an [`ExpressionDataset`] (sorted by `|log2_fc|` desc).
pub fn derive_baseline_genes_from_dataset(
    dataset: &ExpressionDataset,
    max_genes: usize,
) -> Vec<String> {
    let mut best: BTreeMap<String, f64> = BTreeMap::new();
    for row in &dataset.rows {
        if !row.log2_fc.is_finite() {
            continue;
        }
        let sym = row.symbol.trim().to_uppercase();
        if !is_valid_gene_symbol(&sym) {
            continue;
        }
        best.entry(sym)
            .and_modify(|prev| {
                if row.log2_fc.abs() > prev.abs() {
                    *prev = row.log2_fc;
                }
            })
            .or_insert(row.log2_fc);
    }

    let mut ranked: Vec<(String, f64)> = best.into_iter().collect();
    ranked.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()).then_with(|| a.0.cmp(&b.0)));
    ranked
        .into_iter()
        .take(max_genes.max(1))
        .map(|(s, _)| s)
        .collect()
}

/// Parses CellGemma Stage 1 residual gene tokens (`+GENE` / `-GENE`), preserving ordinal rank and deduplicating.
pub fn parse_stage1_residual_tokens(raw: &str) -> Result<Vec<ResidualGeneToken>, CellGemmaError> {
    if raw.trim().is_empty() {
        return Err(CellGemmaError::EmptyInput);
    }

    let cleaned = raw
        .replace("<bos>", " ")
        .replace("<eos>", " ")
        .replace("<|turn>", " ")
        .replace("<turn|>", " ");

    let mut seen = BTreeSet::new();
    let mut tokens = Vec::new();

    for part in cleaned.split(|c: char| c.is_whitespace() || c == ',' || c == ';') {
        let tok = part.trim().trim_matches(|c: char| c == '"' || c == '\'');
        if tok.is_empty()
            || tok.eq_ignore_ascii_case("model")
            || tok.eq_ignore_ascii_case("user")
        {
            continue;
        }
        let (dir, rest) = if let Some(s) = tok.strip_prefix('+') {
            (1i8, s)
        } else if let Some(s) = tok.strip_prefix('-') {
            (-1i8, s)
        } else {
            continue;
        };

        let sym = rest.trim().to_uppercase();
        if !is_valid_gene_symbol(&sym) {
            continue;
        }
        if seen.insert(sym.clone()) {
            let rank = tokens.len() + 1;
            tokens.push(ResidualGeneToken {
                symbol: sym,
                direction: dir,
                rank,
                predicted_log2_fc: None,
                predicted_expression: None,
            });
        }
    }

    if tokens.is_empty() {
        return Err(CellGemmaError::NoValidTokens);
    }

    Ok(tokens)
}

/// Parses Stage 2 continuous `log2FC` output from TSV/CSV (`gene`/`symbol` and `log2fc`/`lfc`/`delta_expr`).
pub fn parse_stage2_tsv(raw: &str) -> Result<Vec<(String, f64)>, CellGemmaError> {
    let mut lines = raw
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'));

    let header_line = lines.next().ok_or(CellGemmaError::EmptyInput)?;
    let delimiter = if header_line.contains('\t') {
        b'\t'
    } else if header_line.contains(';') {
        b';'
    } else {
        b','
    };

    let mut rdr = csv::ReaderBuilder::new()
        .delimiter(delimiter)
        .flexible(true)
        .has_headers(true)
        .from_reader(raw.as_bytes());

    let headers = rdr
        .headers()
        .map_err(|e| CellGemmaError::InvalidFormat(e.to_string()))?
        .iter()
        .map(|h| h.trim().trim_matches('"').to_lowercase())
        .collect::<Vec<_>>();

    let gene_col = headers.iter().position(|h| {
        matches!(
            h.as_str(),
            "gene" | "symbol" | "gene_symbol" | "hgnc_symbol" | "id" | "names"
        )
    });

    let lfc_col = headers.iter().position(|h| {
        matches!(
            h.as_str(),
            "log2fc"
                | "log2_fc"
                | "log2foldchange"
                | "lfc"
                | "delta_expr"
                | "predicted_log2fc"
                | "predicted_lfc"
        )
    });

    let (Some(g_idx), Some(l_idx)) = (gene_col, lfc_col) else {
        return Err(CellGemmaError::InvalidFormat(format!(
            "Missing gene symbol or log2FC column in header: {header_line}"
        )));
    };

    let mut best: BTreeMap<String, f64> = BTreeMap::new();
    for rec in rdr.records().flatten() {
        let Some(sym_raw) = rec.get(g_idx) else {
            continue;
        };
        let sym = sym_raw.trim().trim_matches('"').to_uppercase();
        if !is_valid_gene_symbol(&sym) {
            continue;
        }
        let Some(fc_raw) = rec.get(l_idx) else {
            continue;
        };
        let Ok(fc) = fc_raw.trim().trim_matches('"').parse::<f64>() else {
            continue;
        };
        if !fc.is_finite() {
            continue;
        }
        best.entry(sym)
            .and_modify(|prev| {
                if fc.abs() > prev.abs() {
                    *prev = fc;
                }
            })
            .or_insert(fc);
    }

    if best.is_empty() {
        return Err(CellGemmaError::InvalidFormat(
            "No valid finite gene log2FC rows parsed from Stage 2 table".to_string(),
        ));
    }

    let mut out: Vec<(String, f64)> = best.into_iter().collect();
    out.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()).then_with(|| a.0.cmp(&b.0)));
    Ok(out)
}

/// Merges Stage 2 continuous `log2_fc` and optional `predicted_expression` vectors onto Stage 1 tokens.
pub fn merge_stage2_log2fc(
    tokens: &mut Vec<ResidualGeneToken>,
    lfc_pairs: &[(String, f64)],
    expr_pairs: Option<&[(String, f64)]>,
) {
    let mut lfc_map: BTreeMap<String, f64> = BTreeMap::new();
    for (g, v) in lfc_pairs {
        if v.is_finite() {
            let sym = g.trim().to_uppercase();
            if is_valid_gene_symbol(&sym) {
                lfc_map
                    .entry(sym)
                    .and_modify(|prev| {
                        if v.abs() > prev.abs() {
                            *prev = *v;
                        }
                    })
                    .or_insert(*v);
            }
        }
    }

    let mut expr_map: BTreeMap<String, f64> = BTreeMap::new();
    if let Some(ep) = expr_pairs {
        for (g, v) in ep {
            if v.is_finite() {
                let sym = g.trim().to_uppercase();
                if is_valid_gene_symbol(&sym) {
                    expr_map.insert(sym, *v);
                }
            }
        }
    }

    let mut present = BTreeSet::new();
    for tok in tokens.iter_mut() {
        let sym = tok.symbol.trim().to_uppercase();
        present.insert(sym.clone());
        if let Some(&fc) = lfc_map.get(&sym) {
            tok.predicted_log2_fc = Some(fc);
        }
        if let Some(&ex) = expr_map.get(&sym) {
            tok.predicted_expression = Some(ex);
        }
    }

    let mut extra: Vec<(String, f64)> = lfc_map
        .into_iter()
        .filter(|(g, v)| !present.contains(g) && v.abs() > 1e-9)
        .collect();
    extra.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()).then_with(|| a.0.cmp(&b.0)));

    for (sym, fc) in extra {
        let rank = tokens.len() + 1;
        let dir = if fc >= 0.0 { 1 } else { -1 };
        let pred_expr = expr_map.get(&sym).copied();
        tokens.push(ResidualGeneToken {
            symbol: sym,
            direction: dir,
            rank,
            predicted_log2_fc: Some(fc),
            predicted_expression: pred_expr,
        });
    }
}

/// Converts a [`CellGemmaPrediction`] into an [`ExpressionDataset`] ready for `ca-core` Core Analysis.
///
/// Genes with finite Stage 2 `predicted_log2_fc` use that value directly; Stage-1-only tokens receive
/// a monotonic rank-decayed signed pseudo-log2FC in `±[1.05, rank_scale_max_fc]`.
pub fn prediction_to_expression_dataset(
    pred: &CellGemmaPrediction,
    rank_scale_max_fc: f64,
) -> ExpressionDataset {
    let max_fc = if rank_scale_max_fc.is_finite() {
        rank_scale_max_fc.clamp(1.5, 4.0)
    } else {
        2.5
    };
    let total = pred.residual_genes.len().max(1);
    let mut rows = Vec::with_capacity(pred.residual_genes.len());

    for (idx, tok) in pred.residual_genes.iter().enumerate() {
        let sym = tok.symbol.trim().to_uppercase();
        if !is_valid_gene_symbol(&sym) {
            continue;
        }
        let dir = if tok.direction >= 0 { 1.0 } else { -1.0 };
        let fc = match tok.predicted_log2_fc {
            Some(v) if v.is_finite() => v,
            _ => {
                let rank_0 = tok.rank.saturating_sub(1).min(total - 1);
                let frac = if total > 1 {
                    1.0 - (rank_0 as f64) / ((total - 1) as f64)
                } else {
                    1.0
                };
                // Retain monotonic rank order while preserving idx determinism.
                let _ = idx;
                dir * (1.05 + (max_fc - 1.05) * frac)
            }
        };
        let (p_value, fdr) = if fc.abs() >= 1.0 {
            (0.001, 0.001)
        } else {
            (0.25, 0.25)
        };
        rows.push(GeneMeasurement {
            symbol: sym,
            log2_fc: fc,
            p_value,
            fdr,
        });
    }

    let decoder_note = pred
        .stage2_decoder_used
        .as_deref()
        .filter(|s| !s.trim().is_empty())
        .map(|d| format!("Stage 2 decoder '{d}'"))
        .unwrap_or_else(|| "Stage 1 rank-decayed residual tokens".to_string());

    ExpressionDataset {
        name: format!(
            "CellGemma: {} ({})",
            pred.spec.perturbagen, pred.spec.cell_context
        ),
        description: format!(
            "In-silico perturbation prediction ({}; {}; {}) — candidate computational hypothesis requiring experimental validation, not replicate wet-lab Wald statistics.",
            pred.model_id, pred.spec.kind.label(), decoder_note
        ),
        rows,
    }
}

fn extract_leading_gene_symbol(perturbagen: &str) -> Option<String> {
    let token = perturbagen
        .split(|c: char| !c.is_ascii_alphanumeric() && c != '-' && c != '.')
        .find(|s| !s.is_empty())?;
    let upper = token.to_uppercase();
    if is_valid_gene_symbol(&upper) {
        Some(upper)
    } else {
        None
    }
}

/// Converts a [`CellGemmaPrediction`] into a [`PerturbationSignature`] for CMap/L1000 connectivity scoring.
pub fn prediction_to_perturbation_signature(
    pred: &CellGemmaPrediction,
    max_genes_per_side: usize,
) -> PerturbationSignature {
    let cap = max_genes_per_side.max(1);
    let mut up_genes = Vec::new();
    let mut down_genes = Vec::new();

    for tok in &pred.residual_genes {
        let sym = tok.symbol.trim().to_uppercase();
        if !is_valid_gene_symbol(&sym) {
            continue;
        }
        if tok.direction > 0 && up_genes.len() < cap && !up_genes.contains(&sym) {
            up_genes.push(sym);
        } else if tok.direction < 0 && down_genes.len() < cap && !down_genes.contains(&sym) {
            down_genes.push(sym);
        }
    }

    let mut target_clamps = Vec::new();
    match pred.spec.kind {
        PerturbationKind::CrisprKnockout => {
            if let Some(sym) = extract_leading_gene_symbol(&pred.spec.perturbagen) {
                target_clamps.push((sym, -1));
            }
        }
        PerturbationKind::Overexpression => {
            if let Some(sym) = extract_leading_gene_symbol(&pred.spec.perturbagen) {
                target_clamps.push((sym, 1));
            }
        }
        PerturbationKind::SmallMoleculeCompound | PerturbationKind::LigandStimulus => {}
    }

    let moa = if pred.mechanism_of_action.trim().is_empty() {
        "In-silico CellGemma residual prediction (candidate hypothesis)".to_string()
    } else {
        pred.mechanism_of_action.clone()
    };
    let source_url = if pred.source_url.trim().is_empty() {
        CELLGEMMA_HF_URL.to_string()
    } else {
        pred.source_url.clone()
    };

    PerturbationSignature {
        id: pred.prediction_id.clone(),
        perturbagen: pred.spec.perturbagen.clone(),
        kind: pred.spec.kind,
        cell_context: pred.spec.cell_context.clone(),
        mechanism_of_action: moa,
        source_db: format!("CellGemma ({})", pred.model_id),
        source_url,
        up_genes,
        down_genes,
        target_clamps,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{dataset::builtin_cohorts, perturb::run_perturbation_match, run_core_analysis, seed_kb::build_seed_knowledge_graph, CoreAnalysisConfig};

    #[test]
    fn build_prompt_formats_exact_gemma4_template_and_rejects_empty_perturbagen() {
        let empty = CellGemmaPromptInput {
            spec: CellGemmaPerturbationSpec::default(),
            source_genes: vec!["TP53".to_string()],
            mean_global_genes: vec![],
        };
        assert!(matches!(
            build_cellgemma_prompt(&empty),
            Err(CellGemmaError::EmptyPerturbagen)
        ));

        let input = CellGemmaPromptInput {
            spec: CellGemmaPerturbationSpec {
                perturbagen: "Dexamethasone".to_string(),
                kind: PerturbationKind::SmallMoleculeCompound,
                cell_context: "HUVEC".to_string(),
                dose_or_condition: Some("1 uM / 6h".to_string()),
                smiles: Some("CC1CC2C3CCC4=CC(=O)C=CC4(C)C3(F)C(O)CC2(C)C1(O)C(=O)CO".to_string()),
                decoder_dataset: Some("l1000".to_string()),
            },
            source_genes: vec!["  icam1 ".to_string(), "VCAM1".to_string(), "ICAM1".to_string()],
            mean_global_genes: vec![],
        };
        let prompt = build_cellgemma_prompt(&input).expect("valid prompt");
        assert!(prompt.starts_with("<bos><|turn>user\nPredict the transcriptional response"));
        assert!(prompt.contains("Perturbation: Dexamethasone (Small Molecule; context: HUVEC; dose: 1 uM / 6h; SMILES:"));
        assert!(prompt.contains("Source: ICAM1 VCAM1\n"));
        assert!(prompt.contains("Mean Global prediction: ICAM1 VCAM1\n"));
        assert!(prompt.ends_with("<turn|>\n<|turn>model\n"));
    }

    #[test]
    fn stage1_token_parser_deduplicates_and_rejects_noise() {
        let raw = "<bos><|turn>model +TSC22D3 +nfkbia -ICAM1 +TSC22D3 -IL6 invalid_no_sign +1BAD -CCL2 <eos>";
        let toks = parse_stage1_residual_tokens(raw).expect("parse tokens");
        let syms: Vec<(&str, i8, usize)> = toks
            .iter()
            .map(|t| (t.symbol.as_str(), t.direction, t.rank))
            .collect();
        assert_eq!(
            syms,
            vec![
                ("TSC22D3", 1, 1),
                ("NFKBIA", 1, 2),
                ("ICAM1", -1, 3),
                ("IL6", -1, 4),
                ("CCL2", -1, 5),
            ]
        );
        assert!(matches!(
            parse_stage1_residual_tokens("no signed tokens here"),
            Err(CellGemmaError::NoValidTokens)
        ));
    }

    #[test]
    fn stage2_tsv_and_end_to_end_core_and_cmap_scoring() {
        let tsv = "gene\tlog2fc\nICAM1\t-3.20\nVCAM1\t-2.95\nGAPDH\tNaN\nIL6\tinf\nNFKBIA\t1.85\nKLF2\t2.40\n";
        let pairs = parse_stage2_tsv(tsv).expect("stage2 tsv parses");
        assert_eq!(pairs.len(), 4);
        assert_eq!(pairs[0].0, "ICAM1");

        let mut tokens = parse_stage1_residual_tokens("+KLF2 +NFKBIA -ICAM1 -VCAM1 -SELE -CXCL8 -CCL2").expect("stage1");
        merge_stage2_log2fc(&mut tokens, &pairs, None);
        assert_eq!(tokens[0].predicted_log2_fc, Some(2.40));
        assert_eq!(tokens[2].predicted_log2_fc, Some(-3.20));
        assert_eq!(tokens[4].predicted_log2_fc, None);

        let pred = CellGemmaPrediction {
            prediction_id: "CGEMMA_TEST_DEX".to_string(),
            model_id: DEFAULT_CELLGEMMA_MODEL_ID.to_string(),
            spec: CellGemmaPerturbationSpec {
                perturbagen: "Dexamethasone".to_string(),
                kind: PerturbationKind::SmallMoleculeCompound,
                cell_context: "HUVEC".to_string(),
                dose_or_condition: Some("1 uM".to_string()),
                smiles: None,
                decoder_dataset: Some("l1000".to_string()),
            },
            mechanism_of_action: "Glucocorticoid receptor NF-kB repression".to_string(),
            stage1_raw_tokens: "+KLF2 +NFKBIA -ICAM1 -VCAM1 -SELE -CXCL8 -CCL2".to_string(),
            residual_genes: tokens,
            stage2_decoder_used: Some("l1000".to_string()),
            source_url: CELLGEMMA_HF_URL.to_string(),
            created_at_unix: 1_700_000_000,
        };

        let mut kg = build_seed_knowledge_graph();
        let ds = prediction_to_expression_dataset(&pred, 2.5);
        assert_eq!(ds.rows.len(), 7);
        let cfg = CoreAnalysisConfig {
            cna_permutations: 100,
            ..CoreAnalysisConfig::default()
        };
        let rep = run_core_analysis(&ds, &kg, &cfg);
        assert!(rep.summary.active_genes >= 5);

        let sig = prediction_to_perturbation_signature(&pred, 50);
        kg.signatures.push(sig);
        kg.rebuild_indices();
        let tnf_ds = &builtin_cohorts()[0];
        let active_tnf = tnf_ds.filter_active(cfg.abs_log2fc_cutoff, cfg.fdr_cutoff, &kg);
        let hits = run_perturbation_match(&active_tnf, &kg);
        let cg_hit = hits
            .iter()
            .find(|h| h.signature_id == "CGEMMA_TEST_DEX")
            .expect("CellGemma signature must be scored");
        assert!(
            cg_hit.connectivity_score < -25.0,
            "Expected CellGemma Dexamethasone signature to score as Reverser against TNF, got {}",
            cg_hit.connectivity_score
        );
    }
}
