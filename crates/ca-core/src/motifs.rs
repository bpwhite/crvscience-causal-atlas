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

//! Signed Causal Network Motifs, Feedback Loops & Edge Frustration Audit.
//!
//! Enumerates canonical Alon (2007) 3-node Feed-Forward Loops (Coherent C1-C4 vs.
//! Incoherent I1-I4), 2-node and 3-node signed feedback cycles (Positive bistable
//! amplifiers vs. Negative homeostatic/oscillatory loops), and empirical signed
//! edge frustration across observed DEGs and inferred upstream regulators.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::dataset::ActiveDataset;
use crate::graph::{EdgeClass, KnowledgeGraph};
use crate::ura::UpstreamRegulatorHit;

/// Canonical Alon (2007) Feed-Forward Loop classification based on `(s_AB, s_BC, s_AC)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum FflType {
    /// (+, +, +) — Coherent Type 1: sign-sensitive delay element (most common in biology).
    C1,
    /// (-, +, -) — Coherent Type 2.
    C2,
    /// (+, -, -) — Coherent Type 3.
    C3,
    /// (-, -, +) — Coherent Type 4.
    C4,
    /// (+, -, +) — Incoherent Type 1: pulse generator & response-time accelerator.
    I1,
    /// (-, -, -) — Incoherent Type 2.
    I2,
    /// (+, +, -) — Incoherent Type 3.
    I3,
    /// (-, +, +) — Incoherent Type 4.
    I4,
}

impl FflType {
    pub fn classify(s_ab: i8, s_bc: i8, s_ac: i8) -> Option<Self> {
        match (s_ab.signum(), s_bc.signum(), s_ac.signum()) {
            (1, 1, 1) => Some(Self::C1),
            (-1, 1, -1) => Some(Self::C2),
            (1, -1, -1) => Some(Self::C3),
            (-1, -1, 1) => Some(Self::C4),
            (1, -1, 1) => Some(Self::I1),
            (-1, -1, -1) => Some(Self::I2),
            (1, 1, -1) => Some(Self::I3),
            (-1, 1, 1) => Some(Self::I4),
            _ => None,
        }
    }

    pub fn is_coherent(self) -> bool {
        matches!(self, Self::C1 | Self::C2 | Self::C3 | Self::C4)
    }

    pub fn code(self) -> &'static str {
        match self {
            Self::C1 => "C1",
            Self::C2 => "C2",
            Self::C3 => "C3",
            Self::C4 => "C4",
            Self::I1 => "I1",
            Self::I2 => "I2",
            Self::I3 => "I3",
            Self::I4 => "I4",
        }
    }
}

/// Directed 3-node Feed-Forward Loop `master -> intermediate -> target` with shortcut `master -> target`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FeedForwardLoopEntry {
    pub master: String,
    pub intermediate: String,
    pub target: String,
    pub sign_ab: i8,
    pub sign_bc: i8,
    pub sign_ac: i8,
    pub ffl_type: FflType,
    pub is_coherent: bool,
    pub mean_edge_weight: f64,
    pub active_member_count: usize,
    pub concordant_edges: usize,
    pub evaluated_edges: usize,
}

/// Directed 2-node or 3-node signed feedback cycle.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FeedbackLoopEntry {
    pub length: usize,
    pub nodes: Vec<String>,
    pub edge_signs: Vec<i8>,
    pub is_positive_feedback: bool,
    pub loop_class: String,
    pub mean_edge_weight: f64,
    pub active_member_count: usize,
}

/// Directed signed edge whose observed/inferred endpoint signs contradict the curated causal sign.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FrustratedEdgeEntry {
    pub source: String,
    pub target: String,
    pub edge_sign: i8,
    pub edge_weight: f64,
    pub source_state: i8,
    pub target_state: i8,
    pub source_evidence: String,
    pub target_evidence: String,
    pub mechanism: String,
}

/// Summary of nodes participating in the most frustrated causal edges.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FrustrationHubEntry {
    pub symbol: String,
    pub frustrated_edges: usize,
    pub evaluated_edges: usize,
    pub frustration_rate_pct: f64,
}

/// Complete Signed Causal Motif, Feedback Loop & Edge Frustration Audit report.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CausalMotifAuditReport {
    pub schema: String,
    pub dataset_name: String,
    pub signed_edges_in_kg: usize,
    pub active_signed_nodes: usize,
    pub evaluated_signed_edges: usize,
    pub concordant_edges: usize,
    pub frustrated_edges_count: usize,
    pub network_coherence_pct: f64,
    pub frustration_index: f64,
    pub total_ffls: usize,
    pub coherent_ffls: usize,
    pub incoherent_ffls: usize,
    pub ffl_type_counts: BTreeMap<String, usize>,
    pub total_feedback_loops: usize,
    pub positive_feedback_loops: usize,
    pub negative_feedback_loops: usize,
    pub feed_forward_loops: Vec<FeedForwardLoopEntry>,
    pub feedback_loops: Vec<FeedbackLoopEntry>,
    pub frustrated_edges: Vec<FrustratedEdgeEntry>,
    pub frustration_hubs: Vec<FrustrationHubEntry>,
}

/// Resolves canonical single signed directed adjacency map `(source, target) -> (sign, weight, mechanism)`
/// from molecular signaling/transcriptional edges in the knowledge graph.
fn build_signed_adjacency(
    kg: &KnowledgeGraph,
) -> BTreeMap<(String, String), (i8, f64, String)> {
    let mut best: BTreeMap<(String, String), (i8, f64, String)> = BTreeMap::new();
    for edge in &kg.edges {
        if !matches!(edge.edge_class, EdgeClass::Activation | EdgeClass::Transcription) {
            continue;
        }
        let s = edge.sign.as_i8();
        if s == 0 || edge.source == edge.target {
            continue;
        }
        let key = (edge.source.clone(), edge.target.clone());
        let w = if edge.weight.is_finite() && edge.weight > 0.0 {
            edge.weight
        } else {
            0.5
        };
        best.entry(key)
            .and_modify(|prev| {
                if w > prev.1 {
                    *prev = (s, w, edge.mechanism.clone());
                }
            })
            .or_insert_with(|| (s, w, edge.mechanism.clone()));
    }
    best
}

fn canonicalize_cycle(nodes: &[&str], signs: &[i8]) -> (Vec<String>, Vec<i8>) {
    let n = nodes.len();
    if n == 0 {
        return (Vec::new(), Vec::new());
    }
    let mut best_rot = 0usize;
    for r in 1..n {
        let mut better = false;
        for k in 0..n {
            let a = nodes[(r + k) % n];
            let b = nodes[(best_rot + k) % n];
            if a != b {
                better = a < b;
                break;
            }
        }
        if better {
            best_rot = r;
        }
    }
    let mut rot_nodes = Vec::with_capacity(n);
    let mut rot_signs = Vec::with_capacity(n);
    for k in 0..n {
        rot_nodes.push(nodes[(best_rot + k) % n].to_string());
        rot_signs.push(signs[(best_rot + k) % n]);
    }
    (rot_nodes, rot_signs)
}

/// Computes the Signed Causal Motif, Feedback Loop & Edge Frustration Audit over the active
/// expression cohort, inferred upstream regulators, and open-source knowledge graph.
pub fn compute_causal_motif_audit(
    dataset_name: &str,
    active: &ActiveDataset,
    regulators: &[UpstreamRegulatorHit],
    kg: &KnowledgeGraph,
) -> CausalMotifAuditReport {
    let signed_map = build_signed_adjacency(kg);

    // Resolve empirical node signs: observed active DEG log2FC takes priority, supplemented by
    // significant inferred upstream regulator activation Z-scores (|Z| >= 2.0).
    let mut node_state: BTreeMap<String, (i8, String)> = BTreeMap::new();
    for reg in regulators {
        if reg.activation_z.is_finite() && reg.activation_z.abs() >= 2.0 {
            let s = if reg.activation_z > 0.0 { 1 } else { -1 };
            node_state.insert(
                reg.regulator_id.clone(),
                (s, format!("URA Z={:+.2}", reg.activation_z)),
            );
        }
    }
    for (sym, meas) in &active.degs {
        if meas.log2_fc.is_finite() && meas.log2_fc.abs() > 1e-12 {
            let s = if meas.log2_fc > 0.0 { 1 } else { -1 };
            node_state.insert(
                sym.clone(),
                (s, format!("DEG log2FC={:+.2}", meas.log2_fc)),
            );
        }
    }

    // Build outgoing adjacency list for motif enumeration
    let mut out_adj: BTreeMap<&str, Vec<(&str, i8, f64)>> = BTreeMap::new();
    for ((u, v), (s, w, _)) in &signed_map {
        out_adj
            .entry(u.as_str())
            .or_default()
            .push((v.as_str(), *s, *w));
    }

    // 1. Edge frustration & coherence across all signed edges whose endpoints have empirical signs
    let mut evaluated_signed_edges = 0usize;
    let mut concordant_edges = 0usize;
    let mut frustrated_edges: Vec<FrustratedEdgeEntry> = Vec::new();
    let mut node_eval_counts: BTreeMap<String, (usize, usize)> = BTreeMap::new();

    for ((u, v), (s, w, mech)) in &signed_map {
        if let (Some((su, ev_u)), Some((sv, ev_v))) = (node_state.get(u), node_state.get(v)) {
            evaluated_signed_edges += 1;
            let expected_v = (*s) * (*su);
            let is_concordant = expected_v == *sv;
            node_eval_counts.entry(u.clone()).or_insert((0, 0)).1 += 1;
            node_eval_counts.entry(v.clone()).or_insert((0, 0)).1 += 1;
            if is_concordant {
                concordant_edges += 1;
            } else {
                node_eval_counts.entry(u.clone()).or_insert((0, 0)).0 += 1;
                node_eval_counts.entry(v.clone()).or_insert((0, 0)).0 += 1;
                frustrated_edges.push(FrustratedEdgeEntry {
                    source: u.clone(),
                    target: v.clone(),
                    edge_sign: *s,
                    edge_weight: *w,
                    source_state: *su,
                    target_state: *sv,
                    source_evidence: ev_u.clone(),
                    target_evidence: ev_v.clone(),
                    mechanism: mech.clone(),
                });
            }
        }
    }

    frustrated_edges.sort_by(|a, b| {
        b.edge_weight
            .total_cmp(&a.edge_weight)
            .then_with(|| a.source.cmp(&b.source))
            .then_with(|| a.target.cmp(&b.target))
    });

    let mut frustration_hubs: Vec<FrustrationHubEntry> = node_eval_counts
        .into_iter()
        .filter(|(_, (frust, _))| *frust > 0)
        .map(|(symbol, (frust, eval))| FrustrationHubEntry {
            symbol,
            frustrated_edges: frust,
            evaluated_edges: eval,
            frustration_rate_pct: if eval > 0 {
                100.0 * (frust as f64) / (eval as f64)
            } else {
                0.0
            },
        })
        .collect();
    frustration_hubs.sort_by(|a, b| {
        b.frustrated_edges
            .cmp(&a.frustrated_edges)
            .then_with(|| b.frustration_rate_pct.total_cmp(&a.frustration_rate_pct))
            .then_with(|| a.symbol.cmp(&b.symbol))
    });

    // 2. Enumerate Alon 3-node Feed-Forward Loops: A -> B, B -> C, A -> C (distinct A, B, C)
    let mut ffls: Vec<FeedForwardLoopEntry> = Vec::new();
    let mut ffl_type_counts: BTreeMap<String, usize> = BTreeMap::new();
    for (&a, a_outs) in &out_adj {
        let a_targets: BTreeMap<&str, (i8, f64)> =
            a_outs.iter().map(|&(t, s, w)| (t, (s, w))).collect();
        for &(b, s_ab, w_ab) in a_outs {
            if b == a {
                continue;
            }
            if let Some(b_outs) = out_adj.get(b) {
                for &(c, s_bc, w_bc) in b_outs {
                    if c == a || c == b {
                        continue;
                    }
                    if let Some(&(s_ac, w_ac)) = a_targets.get(c) {
                        if let Some(ffl_type) = FflType::classify(s_ab, s_bc, s_ac) {
                            let is_coherent = ffl_type.is_coherent();
                            *ffl_type_counts
                                .entry(ffl_type.code().to_string())
                                .or_insert(0) += 1;

                            let active_member_count = [a, b, c]
                                .iter()
                                .filter(|&&n| node_state.contains_key(n))
                                .count();

                            let mut eval_e = 0usize;
                            let mut conc_e = 0usize;
                            for (src, dst, es) in [(a, b, s_ab), (b, c, s_bc), (a, c, s_ac)] {
                                if let (Some((ss, _)), Some((sd, _))) =
                                    (node_state.get(src), node_state.get(dst))
                                {
                                    eval_e += 1;
                                    if es * ss == *sd {
                                        conc_e += 1;
                                    }
                                }
                            }

                            ffls.push(FeedForwardLoopEntry {
                                master: a.to_string(),
                                intermediate: b.to_string(),
                                target: c.to_string(),
                                sign_ab: s_ab,
                                sign_bc: s_bc,
                                sign_ac: s_ac,
                                ffl_type,
                                is_coherent,
                                mean_edge_weight: (w_ab + w_bc + w_ac) / 3.0,
                                active_member_count,
                                concordant_edges: conc_e,
                                evaluated_edges: eval_e,
                            });
                        }
                    }
                }
            }
        }
    }
    ffls.sort_by(|a, b| {
        b.active_member_count
            .cmp(&a.active_member_count)
            .then_with(|| b.concordant_edges.cmp(&a.concordant_edges))
            .then_with(|| b.mean_edge_weight.total_cmp(&a.mean_edge_weight))
            .then_with(|| a.master.cmp(&b.master))
            .then_with(|| a.intermediate.cmp(&b.intermediate))
            .then_with(|| a.target.cmp(&b.target))
    });

    // 3. Enumerate canonical 2-node and 3-node directed signed feedback cycles
    let mut seen_cycles: BTreeSet<Vec<String>> = BTreeSet::new();
    let mut feedback_loops: Vec<FeedbackLoopEntry> = Vec::new();
    for (&a, a_outs) in &out_adj {
        for &(b, s_ab, w_ab) in a_outs {
            if b == a {
                continue;
            }
            if let Some(b_outs) = out_adj.get(b) {
                for &(c, s_bc, w_bc) in b_outs {
                    if c == a {
                        // 2-node mutual feedback cycle A -> B -> A
                        let (canon_nodes, canon_signs) =
                            canonicalize_cycle(&[a, b], &[s_ab, s_bc]);
                        if seen_cycles.insert(canon_nodes.clone()) {
                            let prod: i8 = canon_signs.iter().copied().product();
                            let is_pos = prod > 0;
                            let active_member_count = canon_nodes
                                .iter()
                                .filter(|n| node_state.contains_key(n.as_str()))
                                .count();
                            feedback_loops.push(FeedbackLoopEntry {
                                length: 2,
                                nodes: canon_nodes,
                                edge_signs: canon_signs,
                                is_positive_feedback: is_pos,
                                loop_class: if is_pos {
                                    "Positive (Bistable/Amplifying)".to_string()
                                } else {
                                    "Negative (Homeostatic/Oscillatory)".to_string()
                                },
                                mean_edge_weight: 0.5 * (w_ab + w_bc),
                                active_member_count,
                            });
                        }
                    } else if c != b {
                        // Check 3-node cycle A -> B -> C -> A
                        if let Some(c_outs) = out_adj.get(c) {
                            if let Some(&(_, s_ca, w_ca)) =
                                c_outs.iter().find(|&&(dst, _, _)| dst == a)
                            {
                                let (canon_nodes, canon_signs) =
                                    canonicalize_cycle(&[a, b, c], &[s_ab, s_bc, s_ca]);
                                if seen_cycles.insert(canon_nodes.clone()) {
                                    let prod: i8 = canon_signs.iter().copied().product();
                                    let is_pos = prod > 0;
                                    let active_member_count = canon_nodes
                                        .iter()
                                        .filter(|n| node_state.contains_key(n.as_str()))
                                        .count();
                                    feedback_loops.push(FeedbackLoopEntry {
                                        length: 3,
                                        nodes: canon_nodes,
                                        edge_signs: canon_signs,
                                        is_positive_feedback: is_pos,
                                        loop_class: if is_pos {
                                            "Positive (Bistable/Amplifying)".to_string()
                                        } else {
                                            "Negative (Homeostatic/Oscillatory)".to_string()
                                        },
                                        mean_edge_weight: (w_ab + w_bc + w_ca) / 3.0,
                                        active_member_count,
                                    });
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    feedback_loops.sort_by(|a, b| {
        b.active_member_count
            .cmp(&a.active_member_count)
            .then_with(|| a.length.cmp(&b.length))
            .then_with(|| b.mean_edge_weight.total_cmp(&a.mean_edge_weight))
            .then_with(|| a.nodes.cmp(&b.nodes))
    });

    let frustrated_edges_count = frustrated_edges.len();
    let network_coherence_pct = if evaluated_signed_edges > 0 {
        100.0 * (concordant_edges as f64) / (evaluated_signed_edges as f64)
    } else {
        100.0
    };
    let frustration_index = if evaluated_signed_edges > 0 {
        (frustrated_edges_count as f64) / (evaluated_signed_edges as f64)
    } else {
        0.0
    };
    let total_ffls = ffls.len();
    let coherent_ffls = ffls.iter().filter(|f| f.is_coherent).count();
    let incoherent_ffls = total_ffls.saturating_sub(coherent_ffls);
    let total_feedback_loops = feedback_loops.len();
    let positive_feedback_loops = feedback_loops
        .iter()
        .filter(|f| f.is_positive_feedback)
        .count();
    let negative_feedback_loops = total_feedback_loops.saturating_sub(positive_feedback_loops);

    CausalMotifAuditReport {
        schema: "causal_atlas_motif_frustration_audit_v1".to_string(),
        dataset_name: dataset_name.to_string(),
        signed_edges_in_kg: signed_map.len(),
        active_signed_nodes: node_state.len(),
        evaluated_signed_edges,
        concordant_edges,
        frustrated_edges_count,
        network_coherence_pct,
        frustration_index,
        total_ffls,
        coherent_ffls,
        incoherent_ffls,
        ffl_type_counts,
        total_feedback_loops,
        positive_feedback_loops,
        negative_feedback_loops,
        feed_forward_loops: ffls,
        feedback_loops,
        frustrated_edges,
        frustration_hubs,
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
            c if (c as u32) < 0x20 => {
                use std::fmt::Write as _;
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out
}

/// Formats a `CausalMotifAuditReport` as deterministic pretty-printed JSON.
pub fn format_causal_motif_json(report: &CausalMotifAuditReport) -> String {
    use std::fmt::Write as _;
    let mut out = String::from("{\n");
    let _ = writeln!(out, "  \"schema\": \"{}\",", json_escape(&report.schema));
    let _ = writeln!(
        out,
        "  \"dataset_name\": \"{}\",",
        json_escape(&report.dataset_name)
    );
    let _ = writeln!(out, "  \"signed_edges_in_kg\": {},", report.signed_edges_in_kg);
    let _ = writeln!(out, "  \"active_signed_nodes\": {},", report.active_signed_nodes);
    let _ = writeln!(
        out,
        "  \"evaluated_signed_edges\": {},",
        report.evaluated_signed_edges
    );
    let _ = writeln!(out, "  \"concordant_edges\": {},", report.concordant_edges);
    let _ = writeln!(
        out,
        "  \"frustrated_edges_count\": {},",
        report.frustrated_edges_count
    );
    let _ = writeln!(
        out,
        "  \"network_coherence_pct\": {:.4},",
        report.network_coherence_pct
    );
    let _ = writeln!(
        out,
        "  \"frustration_index\": {:.6},",
        report.frustration_index
    );
    let _ = writeln!(out, "  \"total_ffls\": {},", report.total_ffls);
    let _ = writeln!(out, "  \"coherent_ffls\": {},", report.coherent_ffls);
    let _ = writeln!(out, "  \"incoherent_ffls\": {},", report.incoherent_ffls);
    let _ = write!(out, "  \"ffl_type_counts\": {{");
    for (idx, (k, v)) in report.ffl_type_counts.iter().enumerate() {
        let sep = if idx > 0 { ", " } else { "" };
        let _ = write!(out, "{sep}\"{}\": {v}", json_escape(k));
    }
    let _ = writeln!(out, "}},");
    let _ = writeln!(
        out,
        "  \"total_feedback_loops\": {},",
        report.total_feedback_loops
    );
    let _ = writeln!(
        out,
        "  \"positive_feedback_loops\": {},",
        report.positive_feedback_loops
    );
    let _ = writeln!(
        out,
        "  \"negative_feedback_loops\": {},",
        report.negative_feedback_loops
    );
    let _ = writeln!(out, "  \"feed_forward_loops\": [");
    for (idx, f) in report.feed_forward_loops.iter().enumerate() {
        let comma = if idx + 1 < report.feed_forward_loops.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"master\": \"{}\", \"intermediate\": \"{}\", \"target\": \"{}\", \"sign_ab\": {}, \"sign_bc\": {}, \"sign_ac\": {}, \"ffl_type\": \"{}\", \"is_coherent\": {}, \"mean_edge_weight\": {:.4}, \"active_member_count\": {}, \"concordant_edges\": {}, \"evaluated_edges\": {}}}{}",
            json_escape(&f.master),
            json_escape(&f.intermediate),
            json_escape(&f.target),
            f.sign_ab,
            f.sign_bc,
            f.sign_ac,
            f.ffl_type.code(),
            f.is_coherent,
            f.mean_edge_weight,
            f.active_member_count,
            f.concordant_edges,
            f.evaluated_edges,
            comma
        );
    }
    let _ = writeln!(out, "  ],");
    let _ = writeln!(out, "  \"feedback_loops\": [");
    for (idx, fb) in report.feedback_loops.iter().enumerate() {
        let comma = if idx + 1 < report.feedback_loops.len() { "," } else { "" };
        let nodes_s = fb
            .nodes
            .iter()
            .map(|n| format!("\"{}\"", json_escape(n)))
            .collect::<Vec<_>>()
            .join(", ");
        let signs_s = fb
            .edge_signs
            .iter()
            .map(|s| s.to_string())
            .collect::<Vec<_>>()
            .join(", ");
        let _ = writeln!(
            out,
            "    {{\"length\": {}, \"nodes\": [{}], \"edge_signs\": [{}], \"is_positive_feedback\": {}, \"loop_class\": \"{}\", \"mean_edge_weight\": {:.4}, \"active_member_count\": {}}}{}",
            fb.length,
            nodes_s,
            signs_s,
            fb.is_positive_feedback,
            json_escape(&fb.loop_class),
            fb.mean_edge_weight,
            fb.active_member_count,
            comma
        );
    }
    let _ = writeln!(out, "  ],");
    let _ = writeln!(out, "  \"frustrated_edges\": [");
    for (idx, fe) in report.frustrated_edges.iter().enumerate() {
        let comma = if idx + 1 < report.frustrated_edges.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"source\": \"{}\", \"target\": \"{}\", \"edge_sign\": {}, \"edge_weight\": {:.4}, \"source_state\": {}, \"target_state\": {}, \"source_evidence\": \"{}\", \"target_evidence\": \"{}\", \"mechanism\": \"{}\"}}{}",
            json_escape(&fe.source),
            json_escape(&fe.target),
            fe.edge_sign,
            fe.edge_weight,
            fe.source_state,
            fe.target_state,
            json_escape(&fe.source_evidence),
            json_escape(&fe.target_evidence),
            json_escape(&fe.mechanism),
            comma
        );
    }
    let _ = writeln!(out, "  ],");
    let _ = writeln!(out, "  \"frustration_hubs\": [");
    for (idx, h) in report.frustration_hubs.iter().enumerate() {
        let comma = if idx + 1 < report.frustration_hubs.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"symbol\": \"{}\", \"frustrated_edges\": {}, \"evaluated_edges\": {}, \"frustration_rate_pct\": {:.2}}}{}",
            json_escape(&h.symbol),
            h.frustrated_edges,
            h.evaluated_edges,
            h.frustration_rate_pct,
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

/// Formats FFL motifs, feedback loops, and frustrated edges as a structured RFC 4180 CSV table.
pub fn format_causal_motif_csv(report: &CausalMotifAuditReport) -> String {
    let mut out = String::from(
        "record_type,motif_class,nodes_or_edge,sign_pattern,active_members,mean_weight,detail\n",
    );
    for f in &report.feed_forward_loops {
        let triad = format!("{}->{}->{}", f.master, f.intermediate, f.target);
        let signs = format!("{:+}/{:+}/{:+}", f.sign_ab, f.sign_bc, f.sign_ac);
        let detail = format!(
            "{} | concordant={}/{}",
            if f.is_coherent { "Coherent" } else { "Incoherent" },
            f.concordant_edges,
            f.evaluated_edges
        );
        out.push_str(&format!(
            "FFL,{},{},{},{},{:.4},{}\n",
            f.ffl_type.code(),
            csv_escape(&triad),
            signs,
            f.active_member_count,
            f.mean_edge_weight,
            csv_escape(&detail),
        ));
    }
    for fb in &report.feedback_loops {
        let cycle = format!("{}->{}", fb.nodes.join("->"), fb.nodes.first().map(|s| s.as_str()).unwrap_or(""));
        let signs = fb
            .edge_signs
            .iter()
            .map(|s| format!("{s:+}"))
            .collect::<Vec<_>>()
            .join("/");
        out.push_str(&format!(
            "FEEDBACK_{}NODE,{},{},{},{},{:.4},{}\n",
            fb.length,
            csv_escape(&fb.loop_class),
            csv_escape(&cycle),
            signs,
            fb.active_member_count,
            fb.mean_edge_weight,
            csv_escape(&format!("length={}", fb.length)),
        ));
    }
    for fe in &report.frustrated_edges {
        let edge_s = format!("{}->{}", fe.source, fe.target);
        let signs = format!(
            "edge={:+};src={:+};dst={:+}",
            fe.edge_sign, fe.source_state, fe.target_state
        );
        let detail = format!(
            "{} | {} | {}",
            fe.source_evidence, fe.target_evidence, fe.mechanism
        );
        out.push_str(&format!(
            "FRUSTRATED_EDGE,SignConflict,{},{},2,{:.4},{}\n",
            csv_escape(&edge_s),
            csv_escape(&signs),
            fe.edge_weight,
            csv_escape(&detail),
        ));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dataset::{builtin_cohorts, ExpressionDataset, GeneMeasurement};
    use crate::graph::{CausalEdge, EdgeSign, EntityKind, EntityNode, SubcellularLocation};
    use crate::seed_kb::build_seed_knowledge_graph;
    use crate::{run_core_analysis, CoreAnalysisConfig};

    fn dummy_node(id: &str) -> EntityNode {
        EntityNode {
            id: id.to_string(),
            display_name: id.to_string(),
            kind: EntityKind::TranscriptionRegulator,
            location: SubcellularLocation::Nucleus,
            family_category: "Test".to_string(),
            external_id: None,
            provenance_source: "unit_test".to_string(),
        }
    }

    fn signed_edge(src: &str, dst: &str, sign: EdgeSign) -> CausalEdge {
        CausalEdge {
            source: src.to_string(),
            target: dst.to_string(),
            edge_class: EdgeClass::Transcription,
            sign,
            weight: 0.9,
            mechanism: "transcriptional_regulation".to_string(),
            source_db: "unit_test".to_string(),
            pmids: Vec::new(),
        }
    }

    #[test]
    fn synthetic_network_classifies_coherent_incoherent_ffls_feedback_loops_and_frustration() {
        let mut kg = KnowledgeGraph::default();
        for id in ["A", "B", "C", "D", "E"] {
            kg.nodes.insert(id.to_string(), dummy_node(id));
        }
        // C1 Coherent FFL: A ->+ B ->+ C, A ->+ C
        kg.edges.push(signed_edge("A", "B", EdgeSign::Activating));
        kg.edges.push(signed_edge("B", "C", EdgeSign::Activating));
        kg.edges.push(signed_edge("A", "C", EdgeSign::Activating));
        // Negative 2-node feedback: B ->+ D ->- B
        kg.edges.push(signed_edge("B", "D", EdgeSign::Activating));
        kg.edges.push(signed_edge("D", "B", EdgeSign::Inhibiting));
        // I1 Incoherent FFL: A ->+ D, D ->- E, A ->+ E
        kg.edges.push(signed_edge("A", "D", EdgeSign::Activating));
        kg.edges.push(signed_edge("D", "E", EdgeSign::Inhibiting));
        kg.edges.push(signed_edge("A", "E", EdgeSign::Activating));

        // Observed DEG states: A (+2), B (+2), C (+2), D (+2), E (+2)
        // Frustrated edges: D ->- B (expected -1, got +1) and D ->- E (expected -1, got +1)
        let ds = ExpressionDataset {
            name: "Synthetic_Motif_Cohort".to_string(),
            description: "Unit test".to_string(),
            rows: vec![
                GeneMeasurement { symbol: "A".into(), log2_fc: 2.0, p_value: 1e-5, fdr: 1e-4 },
                GeneMeasurement { symbol: "B".into(), log2_fc: 2.0, p_value: 1e-5, fdr: 1e-4 },
                GeneMeasurement { symbol: "C".into(), log2_fc: 2.0, p_value: 1e-5, fdr: 1e-4 },
                GeneMeasurement { symbol: "D".into(), log2_fc: 2.0, p_value: 1e-5, fdr: 1e-4 },
                GeneMeasurement { symbol: "E".into(), log2_fc: 2.0, p_value: 1e-5, fdr: 1e-4 },
            ],
        };
        let active = ds.filter_active(1.0, 0.05, &kg);
        let audit = compute_causal_motif_audit(&ds.name, &active, &[], &kg);

        assert_eq!(audit.signed_edges_in_kg, 8);
        assert_eq!(audit.evaluated_signed_edges, 8);
        assert_eq!(audit.concordant_edges, 6);
        assert_eq!(audit.frustrated_edges_count, 2);
        assert!((audit.network_coherence_pct - 75.0).abs() < 1e-9);
        assert!((audit.frustration_index - 0.25).abs() < 1e-9);
        assert_eq!(audit.ffl_type_counts.get("C1").copied(), Some(2)); // A->B->C and A->B->D
        assert_eq!(audit.ffl_type_counts.get("I1").copied(), Some(2)); // A->D->E and A->D->B
        assert_eq!(audit.negative_feedback_loops, 1);
        assert_eq!(audit.positive_feedback_loops, 0);
        assert_eq!(audit.frustration_hubs.first().map(|h| h.symbol.as_str()), Some("D"));

        let csv = format_causal_motif_csv(&audit);
        assert!(csv.contains("FFL,C1,"));
        assert!(csv.contains("FFL,I1,"));
        assert!(csv.contains("FEEDBACK_2NODE,"));
        assert!(csv.contains("FRUSTRATED_EDGE,SignConflict,D->B"));
    }

    #[test]
    fn builtin_tnf_cohort_produces_non_empty_motif_and_coherence_audit() {
        let kg = build_seed_knowledge_graph();
        let ds = &builtin_cohorts()[0];
        let cfg = CoreAnalysisConfig {
            cna_permutations: 100,
            ..CoreAnalysisConfig::default()
        };
        let report = run_core_analysis(ds, &kg, &cfg);
        let active = ds.filter_active(cfg.abs_log2fc_cutoff, cfg.fdr_cutoff, &kg);
        let audit = compute_causal_motif_audit(&ds.name, &active, &report.upstream_regulators, &kg);

        assert!(audit.signed_edges_in_kg > 20);
        assert!(audit.evaluated_signed_edges > 10);
        assert!(audit.total_ffls >= 1, "Expected FFL motifs in seed KG");
        assert!(audit.network_coherence_pct > 50.0);
        let json = format_causal_motif_json(&audit);
        assert!(json.contains("\"causal_atlas_motif_frustration_audit_v1\""));
    }
}
