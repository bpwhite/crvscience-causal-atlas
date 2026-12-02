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

use crate::sqlite_store::{unix_now, SqliteKnowledgeStore};
use crate::StreamError;
use ca_core::{
    build_cellgemma_prompt, merge_stage2_log2fc, parse_stage1_residual_tokens, parse_stage2_tsv,
    CellGemmaPerturbationSpec, CellGemmaPrediction, CellGemmaPromptInput, PerturbationKind,
    ResidualGeneToken, CELLGEMMA_HF_URL, DEFAULT_CELLGEMMA_MODEL_ID,
};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::io::Read;
use std::path::Path;
use std::time::Duration;

pub const DEFAULT_LOCAL_CELLGEMMA_ENDPOINT: &str = "http://127.0.0.1:8765/predict";

/// Execution backend for CellGemma (`google/cellgemma-e4b`) Stage 1/2 inference.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub enum CellGemmaBackend {
    LocalHttp {
        endpoint_url: String,
    },
    HuggingFaceInference {
        model_id: String,
        api_token: Option<String>,
    },
}

/// Client configuration for live CellGemma HTTP requests + SQLite WAL caching.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CellGemmaClientConfig {
    pub backend: CellGemmaBackend,
    pub model_id: String,
    pub max_new_tokens: usize,
    pub timeout_secs: u64,
    pub force_refresh: bool,
}

impl Default for CellGemmaClientConfig {
    fn default() -> Self {
        let endpoint = std::env::var("CELLGEMMA_ENDPOINT")
            .ok()
            .filter(|s| !s.trim().is_empty())
            .unwrap_or_else(|| DEFAULT_LOCAL_CELLGEMMA_ENDPOINT.to_string());
        Self {
            backend: CellGemmaBackend::LocalHttp {
                endpoint_url: endpoint,
            },
            model_id: DEFAULT_CELLGEMMA_MODEL_ID.to_string(),
            max_new_tokens: 256,
            timeout_secs: 120,
            force_refresh: false,
        }
    }
}

fn sha256_hex_str(bytes: &[u8]) -> String {
    let mut h = Sha256::new();
    h.update(bytes);
    let d = h.finalize();
    let mut out = String::with_capacity(64);
    for b in d {
        use std::fmt::Write;
        let _ = write!(&mut out, "{b:02x}");
    }
    out
}

/// Computes a deterministic SHA-256 cache key over model ID, perturbation spec, and baseline genes.
pub fn compute_cellgemma_request_hash(model_id: &str, input: &CellGemmaPromptInput) -> String {
    let mut h = Sha256::new();
    h.update(b"cellgemma-v1|");
    h.update(model_id.trim().as_bytes());
    h.update(b"|");
    h.update(input.spec.perturbagen.trim().to_uppercase().as_bytes());
    h.update(b"|");
    h.update(input.spec.kind.label().as_bytes());
    h.update(b"|");
    h.update(input.spec.cell_context.trim().to_uppercase().as_bytes());
    h.update(b"|");
    if let Some(ref dose) = input.spec.dose_or_condition {
        h.update(dose.trim().as_bytes());
    }
    h.update(b"|");
    if let Some(ref smiles) = input.spec.smiles {
        h.update(smiles.trim().as_bytes());
    }
    h.update(b"|");
    if let Some(ref dec) = input.spec.decoder_dataset {
        h.update(dec.trim().as_bytes());
    }
    h.update(b"|");
    for g in &input.source_genes {
        h.update(g.trim().to_uppercase().as_bytes());
        h.update(b",");
    }
    h.update(b"|");
    for g in &input.mean_global_genes {
        h.update(g.trim().to_uppercase().as_bytes());
        h.update(b",");
    }
    let d = h.finalize();
    let mut out = String::with_capacity(64);
    for b in d {
        use std::fmt::Write;
        let _ = write!(&mut out, "{b:02x}");
    }
    out
}

fn kind_from_str_loose(s: &str) -> PerturbationKind {
    let low = s.trim().to_ascii_lowercase();
    if low.contains("crispr") || low.contains("ko") || low.contains("shrna") {
        PerturbationKind::CrisprKnockout
    } else if low.contains("over") || low.contains("cdna") {
        PerturbationKind::Overexpression
    } else if low.contains("ligand") || low.contains("cytokine") || low.contains("stimulus") {
        PerturbationKind::LigandStimulus
    } else {
        PerturbationKind::SmallMoleculeCompound
    }
}

fn extract_stage2_map(val: &serde_json::Value) -> Vec<(String, f64)> {
    let mut pairs = Vec::new();
    if let Some(obj) = val.as_object() {
        for (k, v) in obj {
            if let Some(f) = v.as_f64().filter(|x| x.is_finite()) {
                pairs.push((k.trim().to_uppercase(), f));
            }
        }
    } else if let Some(arr) = val.as_array() {
        for item in arr {
            let sym = item
                .get("symbol")
                .or_else(|| item.get("gene"))
                .and_then(|v| v.as_str());
            let fc = item
                .get("log2_fc")
                .or_else(|| item.get("predicted_log2_fc"))
                .or_else(|| item.get("lfc"))
                .and_then(|v| v.as_f64())
                .filter(|x| x.is_finite());
            if let (Some(s), Some(v)) = (sym, fc) {
                pairs.push((s.trim().to_uppercase(), v));
            }
        }
    }
    pairs
}

fn build_prediction_from_json_object(
    obj: &serde_json::Map<String, serde_json::Value>,
    raw_for_hash: &str,
    fallback_spec: Option<&CellGemmaPerturbationSpec>,
) -> Result<CellGemmaPrediction, StreamError> {
    let generated_text = obj
        .get("generated_text")
        .or_else(|| obj.get("stage1_raw_tokens"))
        .or_else(|| obj.get("output_text"))
        .and_then(|v| v.as_str())
        .map(str::to_string)
        .or_else(|| {
            obj.get("residual_tokens").and_then(|v| v.as_array()).map(|arr| {
                arr.iter()
                    .filter_map(|x| x.as_str())
                    .collect::<Vec<_>>()
                    .join(" ")
            })
        })
        .unwrap_or_default();

    let stage2_lfc = obj
        .get("stage2_log2fc")
        .or_else(|| obj.get("predicted_log2fc"))
        .map(extract_stage2_map)
        .unwrap_or_default();
    let stage2_expr = obj
        .get("stage2_expression")
        .map(extract_stage2_map);

    let mut tokens: Vec<ResidualGeneToken> = if !generated_text.trim().is_empty() {
        parse_stage1_residual_tokens(&generated_text)
            .map_err(|e| StreamError::Parse(e.to_string()))?
    } else if !stage2_lfc.is_empty() {
        Vec::new()
    } else {
        return Err(StreamError::Parse(
            "JSON payload contains neither generated_text/residual_tokens nor stage2_log2fc"
                .to_string(),
        ));
    };

    if !stage2_lfc.is_empty() {
        merge_stage2_log2fc(&mut tokens, &stage2_lfc, stage2_expr.as_deref());
    }

    if tokens.is_empty() {
        return Err(StreamError::Parse(
            "No valid residual gene tokens or Stage 2 log2FC entries found".to_string(),
        ));
    }

    let fb = fallback_spec.cloned().unwrap_or_default();
    let perturbagen = obj
        .get("perturbagen")
        .and_then(|v| v.as_str())
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_string)
        .unwrap_or_else(|| fb.perturbagen.clone());

    if perturbagen.trim().is_empty() {
        return Err(StreamError::Parse(
            "Perturbagen is missing in CellGemma payload and no --perturbagen override was supplied"
                .to_string(),
        ));
    }

    let kind = obj
        .get("kind")
        .and_then(|v| v.as_str())
        .map(kind_from_str_loose)
        .unwrap_or(fb.kind);

    let cell_context = obj
        .get("cell_context")
        .and_then(|v| v.as_str())
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_string)
        .unwrap_or_else(|| fb.cell_context.clone());

    let dose_or_condition = obj
        .get("dose_or_condition")
        .and_then(|v| v.as_str())
        .map(str::to_string)
        .or(fb.dose_or_condition);
    let smiles = obj
        .get("smiles")
        .and_then(|v| v.as_str())
        .map(str::to_string)
        .or(fb.smiles);
    let decoder_dataset = obj
        .get("decoder_dataset")
        .or_else(|| obj.get("stage2_decoder_used"))
        .and_then(|v| v.as_str())
        .map(str::to_string)
        .or(fb.decoder_dataset);

    let model_id = obj
        .get("model_id")
        .and_then(|v| v.as_str())
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .unwrap_or(DEFAULT_CELLGEMMA_MODEL_ID)
        .to_string();

    let mechanism_of_action = obj
        .get("mechanism_of_action")
        .and_then(|v| v.as_str())
        .map(str::to_string)
        .unwrap_or_else(|| "In-silico CellGemma residual prediction (candidate hypothesis)".to_string());

    let stage1_raw = if !generated_text.trim().is_empty() {
        generated_text
    } else {
        tokens
            .iter()
            .map(|t| format!("{}{}", if t.direction >= 0 { "+" } else { "-" }, t.symbol))
            .collect::<Vec<_>>()
            .join(" ")
    };

    let hash = sha256_hex_str(
        format!("{}|{}|{}", perturbagen, cell_context, raw_for_hash).as_bytes(),
    );
    let prediction_id = obj
        .get("prediction_id")
        .and_then(|v| v.as_str())
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_string)
        .unwrap_or_else(|| format!("CGEMMA_{}", &hash[..12]));

    let created_at_unix = obj
        .get("created_at_unix")
        .and_then(|v| v.as_u64())
        .filter(|&t| t > 0)
        .unwrap_or_else(unix_now);

    Ok(CellGemmaPrediction {
        prediction_id,
        model_id,
        spec: CellGemmaPerturbationSpec {
            perturbagen,
            kind,
            cell_context,
            dose_or_condition,
            smiles,
            decoder_dataset: decoder_dataset.clone(),
        },
        mechanism_of_action,
        stage1_raw_tokens: stage1_raw,
        residual_genes: tokens,
        stage2_decoder_used: decoder_dataset,
        source_url: obj
            .get("source_url")
            .and_then(|v| v.as_str())
            .map(str::to_string)
            .unwrap_or_else(|| CELLGEMMA_HF_URL.to_string()),
        created_at_unix,
    })
}

/// Parses a full `CellGemmaPrediction` JSON, a sidecar/Hugging Face JSON response,
/// raw Stage 1 `+GENE/-GENE` text, or a Stage 2 `gene\tlog2fc` TSV table.
pub fn parse_cellgemma_import_payload(
    raw_text: &str,
    fallback_spec: Option<&CellGemmaPerturbationSpec>,
) -> Result<CellGemmaPrediction, StreamError> {
    let trimmed = raw_text.trim();
    if trimmed.is_empty() {
        return Err(StreamError::Parse(
            "CellGemma import payload is empty".to_string(),
        ));
    }

    if trimmed.starts_with('{') || trimmed.starts_with('[') {
        if let Ok(mut pred) = serde_json::from_str::<CellGemmaPrediction>(trimmed) {
            if let Some(fb) = fallback_spec {
                if pred.spec.perturbagen.trim().is_empty() {
                    pred.spec.perturbagen = fb.perturbagen.clone();
                }
                if pred.spec.cell_context.trim().is_empty() {
                    pred.spec.cell_context = fb.cell_context.clone();
                }
            }
            if pred.prediction_id.trim().is_empty() {
                let hash = sha256_hex_str(trimmed.as_bytes());
                pred.prediction_id = format!("CGEMMA_{}", &hash[..12]);
            }
            if pred.model_id.trim().is_empty() {
                pred.model_id = DEFAULT_CELLGEMMA_MODEL_ID.to_string();
            }
            if pred.source_url.trim().is_empty() {
                pred.source_url = CELLGEMMA_HF_URL.to_string();
            }
            if pred.created_at_unix == 0 {
                pred.created_at_unix = unix_now();
            }
            if pred.residual_genes.is_empty() && !pred.stage1_raw_tokens.trim().is_empty() {
                pred.residual_genes = parse_stage1_residual_tokens(&pred.stage1_raw_tokens)
                    .map_err(|e| StreamError::Parse(e.to_string()))?;
            }
            if pred.residual_genes.is_empty() {
                return Err(StreamError::Parse(
                    "CellGemmaPrediction JSON contains zero residual genes".to_string(),
                ));
            }
            return Ok(pred);
        }

        let val: serde_json::Value = serde_json::from_str(trimmed)?;
        let obj_opt = val
            .as_object()
            .or_else(|| val.as_array().and_then(|a| a.first()).and_then(|v| v.as_object()));
        if let Some(obj) = obj_opt {
            return build_prediction_from_json_object(obj, trimmed, fallback_spec);
        }
        return Err(StreamError::Parse(
            "Unsupported JSON structure for CellGemma payload".to_string(),
        ));
    }

    // Raw text fallback: requires fallback_spec with a valid perturbagen.
    let spec = fallback_spec
        .filter(|s| !s.perturbagen.trim().is_empty())
        .ok_or_else(|| {
            StreamError::Parse(
                "Raw Stage 1 tokens or Stage 2 TSV imports require --perturbagen metadata"
                    .to_string(),
            )
        })?
        .clone();

    if let Ok(tokens) = parse_stage1_residual_tokens(trimmed) {
        let hash = sha256_hex_str(trimmed.as_bytes());
        return Ok(CellGemmaPrediction {
            prediction_id: format!("CGEMMA_{}", &hash[..12]),
            model_id: DEFAULT_CELLGEMMA_MODEL_ID.to_string(),
            spec,
            mechanism_of_action: "In-silico CellGemma Stage 1 residual signature (candidate hypothesis)".to_string(),
            stage1_raw_tokens: trimmed.to_string(),
            residual_genes: tokens,
            stage2_decoder_used: None,
            source_url: CELLGEMMA_HF_URL.to_string(),
            created_at_unix: unix_now(),
        });
    }

    if let Ok(pairs) = parse_stage2_tsv(trimmed) {
        let mut tokens = Vec::new();
        merge_stage2_log2fc(&mut tokens, &pairs, None);
        let stage1_repr = tokens
            .iter()
            .map(|t| format!("{}{}", if t.direction >= 0 { "+" } else { "-" }, t.symbol))
            .collect::<Vec<_>>()
            .join(" ");
        let hash = sha256_hex_str(trimmed.as_bytes());
        return Ok(CellGemmaPrediction {
            prediction_id: format!("CGEMMA_{}", &hash[..12]),
            model_id: DEFAULT_CELLGEMMA_MODEL_ID.to_string(),
            stage2_decoder_used: spec.decoder_dataset.clone().or_else(|| Some("stage2-tsv".to_string())),
            spec,
            mechanism_of_action: "In-silico CellGemma Stage 2 continuous log2FC profile (candidate hypothesis)".to_string(),
            stage1_raw_tokens: stage1_repr,
            residual_genes: tokens,
            source_url: CELLGEMMA_HF_URL.to_string(),
            created_at_unix: unix_now(),
        });
    }

    Err(StreamError::Parse(
        "Input was neither valid CellGemma JSON, +GENE/-GENE Stage 1 tokens, nor Stage 2 TSV"
            .to_string(),
    ))
}

/// Imports a local pre-computed CellGemma prediction file into SQLite WAL and registers it in `perturbation_signatures`.
pub fn import_cellgemma_file(
    store: &mut SqliteKnowledgeStore,
    path: &Path,
    fallback_spec: Option<&CellGemmaPerturbationSpec>,
    register_signature: bool,
) -> Result<CellGemmaPrediction, StreamError> {
    let raw = std::fs::read_to_string(path)?;
    let pred = parse_cellgemma_import_payload(&raw, fallback_spec)?;
    let mut h_map: BTreeMap<&str, &str> = BTreeMap::new();
    h_map.insert("id", &pred.prediction_id);
    h_map.insert("model", &pred.model_id);
    h_map.insert("perturbagen", &pred.spec.perturbagen);
    let req_hash = sha256_hex_str(
        format!(
            "import:{}:{}:{}",
            pred.prediction_id, pred.spec.perturbagen, pred.spec.cell_context
        )
        .as_bytes(),
    );
    store.put_cellgemma_prediction(&req_hash, &pred, register_signature)?;
    Ok(pred)
}

/// Executes or retrieves a cached CellGemma prediction over real HTTP inference endpoints (`LocalHttp` or `HuggingFaceInference`).
///
/// Returns `(prediction, was_cache_hit)`. Never synthesizes fake inference results on unreachable endpoints.
pub fn predict_cellgemma_cached(
    store: &mut SqliteKnowledgeStore,
    input: &CellGemmaPromptInput,
    cfg: &CellGemmaClientConfig,
    register_signature: bool,
) -> Result<(CellGemmaPrediction, bool), StreamError> {
    let req_hash = compute_cellgemma_request_hash(&cfg.model_id, input);
    if !cfg.force_refresh {
        if let Some(cached) = store.get_cellgemma_by_hash(&req_hash)? {
            return Ok((cached, true));
        }
    }

    let prompt = build_cellgemma_prompt(input).map_err(|e| StreamError::Parse(e.to_string()))?;
    let timeout = Duration::from_secs(cfg.timeout_secs.max(5));
    let agent = ureq::AgentBuilder::new()
        .timeout_connect(Duration::from_secs(15))
        .timeout_read(timeout)
        .user_agent("causal-atlas/0.2.0 (CellGemma Client)")
        .build();

    let raw_body = match &cfg.backend {
        CellGemmaBackend::LocalHttp { endpoint_url } => {
            let body = serde_json::json!({
                "model_id": cfg.model_id,
                "prompt": prompt,
                "perturbagen": input.spec.perturbagen,
                "kind": input.spec.kind.label(),
                "cell_context": input.spec.cell_context,
                "dose_or_condition": input.spec.dose_or_condition,
                "smiles": input.spec.smiles,
                "decoder_dataset": input.spec.decoder_dataset,
                "source_genes": input.source_genes,
                "mean_global_genes": input.mean_global_genes,
                "max_new_tokens": cfg.max_new_tokens.clamp(16, 2048),
            });
            let resp = agent
                .post(endpoint_url)
                .set("Content-Type", "application/json")
                .send_json(body)
                .map_err(|e| {
                    StreamError::Network(format!(
                        "CellGemma local sidecar request to {endpoint_url} failed: {e}"
                    ))
                })?;
            let mut s = String::new();
            resp.into_reader().read_to_string(&mut s)?;
            s
        }
        CellGemmaBackend::HuggingFaceInference {
            model_id,
            api_token,
        } => {
            let token = api_token
                .clone()
                .or_else(|| std::env::var("HF_TOKEN").ok())
                .map(|t| t.trim().to_string())
                .filter(|t| !t.is_empty())
                .ok_or_else(|| {
                    StreamError::Network(
                        "Hugging Face Inference API requires HF_TOKEN environment variable or explicit token".to_string(),
                    )
                })?;
            let target_model = if model_id.trim().is_empty() {
                cfg.model_id.as_str()
            } else {
                model_id.as_str()
            };
            let url = format!("https://api-inference.huggingface.co/models/{target_model}");
            let body = serde_json::json!({
                "inputs": prompt,
                "parameters": {
                    "max_new_tokens": cfg.max_new_tokens.clamp(16, 2048),
                    "do_sample": false,
                    "return_full_text": false
                }
            });
            let resp = agent
                .post(&url)
                .set("Authorization", &format!("Bearer {token}"))
                .set("Content-Type", "application/json")
                .send_json(body)
                .map_err(|e| {
                    StreamError::Network(format!(
                        "Hugging Face Inference request for '{target_model}' failed: {e}"
                    ))
                })?;
            let mut s = String::new();
            resp.into_reader().read_to_string(&mut s)?;
            s
        }
    };

    let mut pred = parse_cellgemma_import_payload(&raw_body, Some(&input.spec))?;
    pred.prediction_id = format!("CGEMMA_{}", &req_hash[..12]);
    pred.model_id = cfg.model_id.clone();
    store.put_cellgemma_prediction(&req_hash, &pred, register_signature)?;
    Ok((pred, false))
}

#[cfg(test)]
mod tests {
    use super::*;
    use ca_core::seed_kb::build_seed_knowledge_graph;

    #[test]
    fn parses_all_three_import_payload_formats_and_rejects_malformed() {
        // 1. Full CellGemmaPrediction JSON
        let full_json = r#"{
          "prediction_id": "CGEMMA_FIXTURE_1",
          "model_id": "google/cellgemma-e4b",
          "spec": {
            "perturbagen": "Dexamethasone",
            "kind": "SmallMoleculeCompound",
            "cell_context": "HUVEC",
            "dose_or_condition": "1 uM"
          },
          "mechanism_of_action": "Glucocorticoid NF-kB repression",
          "stage1_raw_tokens": "+KLF2 +NFKBIA -ICAM1 -VCAM1",
          "residual_genes": [
            {"symbol": "KLF2", "direction": 1, "rank": 1, "predicted_log2_fc": 2.1},
            {"symbol": "ICAM1", "direction": -1, "rank": 2, "predicted_log2_fc": -3.1}
          ]
        }"#;
        let p1 = parse_cellgemma_import_payload(full_json, None).expect("full JSON");
        assert_eq!(p1.prediction_id, "CGEMMA_FIXTURE_1");
        assert_eq!(p1.residual_genes.len(), 2);

        // 2. Hugging Face array response with fallback spec
        let hf_json = r#"[{"generated_text": "<bos><|turn>model +TSC22D3 +KLF2 -ICAM1 -IL6 <eos>"}]"#;
        let fb = CellGemmaPerturbationSpec {
            perturbagen: "Dexamethasone".to_string(),
            kind: PerturbationKind::SmallMoleculeCompound,
            cell_context: "HUVEC".to_string(),
            ..Default::default()
        };
        let p2 = parse_cellgemma_import_payload(hf_json, Some(&fb)).expect("HF array JSON");
        assert_eq!(p2.residual_genes.len(), 4);
        assert!(p2.prediction_id.starts_with("CGEMMA_"));

        // 3. Sidecar JSON with residual_tokens + stage2_log2fc + Raw TSV fallback
        let sidecar_json = r#"{
            "residual_tokens": ["+DUSP1", "-SELE"],
            "stage2_log2fc": {"DUSP1": 1.9, "SELE": -3.4},
            "decoder_dataset": "tahoe"
        }"#;
        let p3 = parse_cellgemma_import_payload(sidecar_json, Some(&fb)).expect("sidecar JSON");
        assert_eq!(p3.residual_genes[0].predicted_log2_fc, Some(1.9));
        assert_eq!(p3.stage2_decoder_used.as_deref(), Some("tahoe"));

        let raw_tsv = "gene\tlog2fc\nKLF2\t2.2\nVCAM1\t-2.8\n";
        let p4 = parse_cellgemma_import_payload(raw_tsv, Some(&fb)).expect("raw stage2 TSV");
        assert_eq!(p4.residual_genes.len(), 2);

        // Missing perturbagen on raw text fails cleanly
        assert!(parse_cellgemma_import_payload("+KLF2 -ICAM1", None).is_err());
        assert!(parse_cellgemma_import_payload("   ", Some(&fb)).is_err());
    }

    #[test]
    fn sqlite_cached_prediction_lookup_hits_without_network() {
        let mut store = SqliteKnowledgeStore::open_in_memory().unwrap();
        store.ensure_seeded(build_seed_knowledge_graph).unwrap();

        let input = CellGemmaPromptInput {
            spec: CellGemmaPerturbationSpec {
                perturbagen: "Dexamethasone".to_string(),
                kind: PerturbationKind::SmallMoleculeCompound,
                cell_context: "HUVEC".to_string(),
                ..Default::default()
            },
            source_genes: vec!["ICAM1".to_string(), "VCAM1".to_string()],
            mean_global_genes: vec![],
        };
        let cfg = CellGemmaClientConfig::default();
        let req_hash = compute_cellgemma_request_hash(&cfg.model_id, &input);

        let seeded_pred = CellGemmaPrediction {
            prediction_id: format!("CGEMMA_{}", &req_hash[..12]),
            model_id: cfg.model_id.clone(),
            spec: input.spec.clone(),
            mechanism_of_action: "Cached test".to_string(),
            stage1_raw_tokens: "+KLF2 -ICAM1".to_string(),
            residual_genes: parse_stage1_residual_tokens("+KLF2 -ICAM1").unwrap(),
            stage2_decoder_used: None,
            source_url: CELLGEMMA_HF_URL.to_string(),
            created_at_unix: 1_700_000_000,
        };
        store
            .put_cellgemma_prediction(&req_hash, &seeded_pred, true)
            .unwrap();

        let (hit_pred, was_hit) =
            predict_cellgemma_cached(&mut store, &input, &cfg, true).expect("cache hit");
        assert!(was_hit);
        assert_eq!(hit_pred.prediction_id, seeded_pred.prediction_id);
    }
}
