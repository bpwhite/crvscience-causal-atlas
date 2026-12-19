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

#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]
#![deny(unsafe_code)]

mod gui;
mod icon;
mod svg_export;
mod theme;
mod tui;

use ca_core::{
    build_cellgemma_prompt, builtin_cohorts, compute_causal_motif_audit,
    compute_cutoff_sensitivity_audit, compute_pathway_crosstalk, compute_phenotype_mediation_audit,
    compute_regulator_cascade_audit, compute_regulator_rank_diff,
    derive_baseline_genes_from_dataset, format_causal_motif_csv, format_causal_motif_json,
    format_cutoff_sensitivity_csv, format_cutoff_sensitivity_json, format_pathway_crosstalk_csv,
    format_pathway_crosstalk_json, format_pathway_rescue_csv, format_pathway_rescue_json,
    format_perturbation_synergy_csv, format_perturbation_synergy_json,
    format_phenotype_mediation_csv, format_phenotype_mediation_json, format_regulator_cascade_csv,
    format_regulator_cascade_json, format_regulator_rank_diff_csv, format_regulator_rank_diff_json,
    parse_expression_table, prediction_to_expression_dataset, run_core_analysis,
    screen_pathway_clamps_in_kg, screen_perturbation_synergy, seed_kb::build_seed_knowledge_graph,
    simulate_map, CellGemmaPerturbationSpec, CellGemmaPromptInput, CoreAnalysisConfig,
    CoreAnalysisReport, ExpressionDataset, KnowledgeGraph, PerturbationKind,
    DEFAULT_CELLGEMMA_MODEL_ID,
};
use ca_streams::{
    client::import_local_stream_file, import_cellgemma_file, predict_cellgemma_cached,
    run_batch_download_and_update, CellGemmaBackend, CellGemmaClientConfig, SqliteKnowledgeStore,
    DEFAULT_LOCAL_CELLGEMMA_ENDPOINT,
};
use clap::{Parser, Subcommand, ValueEnum};
use gui::CausalAtlasApp;
use std::collections::BTreeMap;
use std::path::PathBuf;

#[derive(Debug, Parser)]
#[command(
    name = "causal-atlas",
    version,
    about = "Independent native Rust causal pathway, upstream regulator, and network workbench with SQLite WAL caching"
)]
struct Cli {
    /// Path to the persistent SQLite 3 WAL knowledge & analysis cache database
    #[arg(long, global = true, default_value = "causal_atlas.sqlite3")]
    db: PathBuf,

    /// Render a 1600x1000 offscreen GPU screenshot to a PNG file without opening a GUI window
    #[arg(long, global = true, value_name = "OUT_PNG")]
    screenshot: Option<PathBuf>,

    /// Select which workbench view to capture with --screenshot (1, 2, or 3)
    #[arg(long, global = true, default_value_t = 1, value_name = "VIEW")]
    screenshot_view: u8,

    #[command(subcommand)]
    command: Option<Commands>,
}

#[derive(Debug, Subcommand)]
enum Commands {
    /// Launch the native cross-platform desktop GUI (default when no subcommand is given)
    Gui,

    /// Batch-download & cache all human WikiPathways GPML diagrams, Reactome GMT pathways, and regulatory streams into SQLite
    DownloadAll {
        /// Bypass ETag / TTL cache freshness checks and force full remote re-download
        #[arg(long)]
        force: bool,
        /// Only download Canonical Pathway bundles (WikiPathways GPML zip + Reactome GMT zip)
        #[arg(long)]
        pathways_only: bool,
        /// Optional local file or `.zip` archive (`.gpml`, `.gmt`, `.tsv`, `.gaf.gz`) to import into SQLite
        #[arg(long)]
        local_file: Option<PathBuf>,
    },

    /// Launch the headless terminal UI (SSH/workstation compatible) backed by SQLite cache
    Tui {
        /// Optional path to a differential expression CSV/TSV file (defaults to built-in TNF benchmark)
        #[arg(short, long)]
        input: Option<PathBuf>,
    },

    /// Execute headless Core Analysis using the SQLite knowledge & result cache
    Analyze {
        /// Path to input CSV/TSV differential expression file (`symbol`, `log2FC`, `pvalue`, `padj`)
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Output JSON file path
        #[arg(short, long, default_value = "causal_atlas_report.json")]
        output: PathBuf,
        /// Minimum |log2FC| cutoff
        #[arg(long, default_value_t = 1.0)]
        fc_cutoff: f64,
        /// Maximum BH-FDR cutoff
        #[arg(long, default_value_t = 0.05)]
        fdr_cutoff: f64,
    },

    /// Export vector SVG diagrams (Canonical Pathway MAP & Downstream TreeMap) for a cohort
    ExportSvg {
        /// Input expression CSV/TSV (defaults to built-in TNF benchmark)
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Output directory for generated `.svg` diagrams
        #[arg(short, long, default_value = ".")]
        out_dir: PathBuf,
    },

    /// Compare two perturbation/cohort conditions and export a regulator rank-comparison diff digest (JSON/CSV)
    Diff {
        /// Optional input expression CSV/TSV for Condition A (defaults to built-in cohort 0)
        #[arg(long)]
        input_a: Option<PathBuf>,
        /// Optional input expression CSV/TSV for Condition B (defaults to built-in cohort 1)
        #[arg(long)]
        input_b: Option<PathBuf>,
        /// Output JSON path for the rank-comparison diff digest
        #[arg(long, default_value = "regulator_rank_diff.json")]
        json_out: PathBuf,
        /// Optional output CSV path for the rank-comparison diff ledger
        #[arg(long)]
        csv_out: Option<PathBuf>,
        /// Minimum |log2FC| cutoff
        #[arg(long, default_value_t = 1.0)]
        fc_cutoff: f64,
        /// Maximum BH-FDR cutoff
        #[arg(long, default_value_t = 0.05)]
        fdr_cutoff: f64,
    },

    /// Screen all pathway members under +/-1.0 MAP clamps to rank single-node pathway rescue targets
    RescueScreen {
        /// Optional path to differential expression CSV/TSV (defaults to built-in cohort 0)
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Target pathway ID (defaults to top enriched canonical pathway)
        #[arg(long)]
        pathway: Option<String>,
        /// Output JSON path for ranked single-node rescue targets
        #[arg(long, default_value = "pathway_rescue_screen.json")]
        json_out: PathBuf,
        /// Optional output CSV path for ranked single-node rescue targets
        #[arg(long)]
        csv_out: Option<PathBuf>,
        /// Minimum |log2FC| cutoff
        #[arg(long, default_value_t = 1.0)]
        fc_cutoff: f64,
        /// Maximum BH-FDR cutoff
        #[arg(long, default_value_t = 0.05)]
        fdr_cutoff: f64,
    },

    /// Screen top candidate Reverser pairs for complementary DEG coverage & MAP clamp synergy
    SynergyScreen {
        /// Optional path to differential expression CSV/TSV (defaults to built-in cohort 0)
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Number of top candidate Reversers to pair-screen
        #[arg(long, default_value_t = 10)]
        top: usize,
        /// Output JSON path for ranked pairwise perturbation synergy combinations
        #[arg(long, default_value = "perturbation_synergy_screen.json")]
        json_out: PathBuf,
        /// Optional output CSV path for ranked pairwise perturbation synergy combinations
        #[arg(long)]
        csv_out: Option<PathBuf>,
        /// Minimum |log2FC| cutoff
        #[arg(long, default_value_t = 1.0)]
        fc_cutoff: f64,
        /// Maximum BH-FDR cutoff
        #[arg(long, default_value_t = 0.05)]
        fdr_cutoff: f64,
    },

    /// Compute canonical pathway crosstalk Jaccard overlap network & bridge hub genes
    Crosstalk {
        /// Optional path to differential expression CSV/TSV (defaults to built-in cohort 0)
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Minimum Jaccard similarity (0.0..=1.0) to include a pathway crosstalk edge
        #[arg(long, default_value_t = 0.05)]
        min_jaccard: f64,
        /// Output JSON path for pathway crosstalk & hub-gene audit
        #[arg(long, default_value = "pathway_crosstalk.json")]
        json_out: PathBuf,
        /// Optional output CSV path for pairwise pathway crosstalk edges
        #[arg(long)]
        csv_out: Option<PathBuf>,
        /// Minimum |log2FC| cutoff
        #[arg(long, default_value_t = 1.0)]
        fc_cutoff: f64,
        /// Maximum BH-FDR cutoff
        #[arg(long, default_value_t = 0.05)]
        fdr_cutoff: f64,
    },

    /// Audit upstream master-regulator causal hierarchy & greedy minimal DEG set-cover panel
    MasterRegulators {
        /// Optional path to differential expression CSV/TSV (defaults to built-in cohort 0)
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Output JSON path for master-regulator cascade & set-cover audit
        #[arg(long, default_value = "master_regulators_cascade.json")]
        json_out: PathBuf,
        /// Optional output CSV path for ranked regulator cascade hierarchy
        #[arg(long)]
        csv_out: Option<PathBuf>,
        /// Minimum |log2FC| cutoff
        #[arg(long, default_value_t = 1.0)]
        fc_cutoff: f64,
        /// Maximum BH-FDR cutoff
        #[arg(long, default_value_t = 0.05)]
        fdr_cutoff: f64,
    },

    /// Audit 3-tier Regulator -> Bottleneck DEG Mediator -> Downstream Phenotype causal triads
    MediationAudit {
        /// Optional path to differential expression CSV/TSV (defaults to built-in cohort 0)
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Output JSON path for phenotype mediation & bottleneck mediator audit
        #[arg(long, default_value = "phenotype_mediation_audit.json")]
        json_out: PathBuf,
        /// Optional output CSV path for ranked bottleneck mediator genes
        #[arg(long)]
        csv_out: Option<PathBuf>,
        /// Minimum |log2FC| cutoff
        #[arg(long, default_value_t = 1.0)]
        fc_cutoff: f64,
        /// Maximum BH-FDR cutoff
        #[arg(long, default_value_t = 0.05)]
        fdr_cutoff: f64,
    },

    /// Audit upstream regulator & pathway stability across Stringent, Standard, and Exploratory DEG cutoffs
    SensitivityAudit {
        /// Optional path to differential expression CSV/TSV (defaults to built-in cohort 0)
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Output JSON path for multi-cutoff sensitivity & Spearman/Jaccard stability audit
        #[arg(long, default_value = "cutoff_sensitivity_audit.json")]
        json_out: PathBuf,
        /// Optional output CSV path for per-regulator cutoff stability table
        #[arg(long)]
        csv_out: Option<PathBuf>,
    },

    /// Audit Alon Feed-Forward Loops (C1-C4/I1-I4), signed feedback cycles & empirical edge frustration
    MotifAudit {
        /// Optional path to differential expression CSV/TSV (defaults to built-in cohort 0)
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Output JSON path for signed motif & edge frustration audit
        #[arg(long, default_value = "causal_motif_audit.json")]
        json_out: PathBuf,
        /// Optional output CSV path for FFL, feedback loop, and frustrated edge table
        #[arg(long)]
        csv_out: Option<PathBuf>,
        /// Minimum |log2FC| cutoff
        #[arg(long, default_value_t = 1.0)]
        fc_cutoff: f64,
        /// Maximum BH-FDR cutoff
        #[arg(long, default_value_t = 0.05)]
        fdr_cutoff: f64,
    },

    /// Predict, import, cache, list, and causally analyze CellGemma (google/cellgemma-e4b) perturbations
    Cellgemma {
        #[command(subcommand)]
        action: CellGemmaCommand,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum CellGemmaKindArg {
    Drug,
    Crispr,
    Ligand,
    Overexpression,
}

impl From<CellGemmaKindArg> for PerturbationKind {
    fn from(value: CellGemmaKindArg) -> Self {
        match value {
            CellGemmaKindArg::Drug => Self::SmallMoleculeCompound,
            CellGemmaKindArg::Crispr => Self::CrisprKnockout,
            CellGemmaKindArg::Ligand => Self::LigandStimulus,
            CellGemmaKindArg::Overexpression => Self::Overexpression,
        }
    }
}

#[derive(Debug, Subcommand)]
enum CellGemmaCommand {
    /// Print the formatted Gemma 4 user/model prompt from a cohort or CSV/TSV file
    Prompt {
        /// Optional baseline expression CSV/TSV (defaults to built-in cohort 0)
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Perturbagen name (drug, CRISPR gene, cytokine, or ligand)
        #[arg(long)]
        perturbagen: String,
        /// Perturbation class
        #[arg(long, value_enum, default_value_t = CellGemmaKindArg::Drug)]
        kind: CellGemmaKindArg,
        /// Biological cell line / tissue context
        #[arg(long, default_value = "HUVEC")]
        cell_context: String,
        /// Optional dose or exposure condition string
        #[arg(long)]
        dose: Option<String>,
        /// Optional canonical SMILES string for small molecules
        #[arg(long)]
        smiles: Option<String>,
        /// Maximum baseline genes included in Source / Mean Global lines
        #[arg(long, default_value_t = 250)]
        max_source_genes: usize,
    },

    /// Run live CellGemma prediction via local HTTP sidecar or Hugging Face Inference API and cache in SQLite WAL
    Predict {
        /// Optional baseline expression CSV/TSV (defaults to built-in cohort 0)
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Perturbagen name (drug, CRISPR gene, cytokine, or ligand)
        #[arg(long)]
        perturbagen: String,
        /// Perturbation class
        #[arg(long, value_enum, default_value_t = CellGemmaKindArg::Drug)]
        kind: CellGemmaKindArg,
        /// Biological cell line / tissue context
        #[arg(long, default_value = "HUVEC")]
        cell_context: String,
        /// Optional dose or exposure condition string
        #[arg(long)]
        dose: Option<String>,
        /// Optional canonical SMILES string for small molecules
        #[arg(long)]
        smiles: Option<String>,
        /// Optional Stage 2 ExpressionDecoder dataset name (e.g., tahoe, l1000, k562)
        #[arg(long)]
        decoder: Option<String>,
        /// Maximum baseline genes included in the prompt
        #[arg(long, default_value_t = 250)]
        max_source_genes: usize,
        /// Local HTTP inference sidecar endpoint URL (or CELLGEMMA_ENDPOINT env var)
        #[arg(long)]
        endpoint: Option<String>,
        /// Query Hugging Face Inference API using HF_TOKEN env var instead of local sidecar
        #[arg(long)]
        hf: bool,
        /// Model ID (default: google/cellgemma-e4b)
        #[arg(long, default_value = DEFAULT_CELLGEMMA_MODEL_ID)]
        model: String,
        /// Maximum generated tokens
        #[arg(long, default_value_t = 256)]
        max_new_tokens: usize,
        /// Bypass SQLite cache and force fresh HTTP inference
        #[arg(long)]
        force: bool,
        /// Skip registering prediction as a PerturbationSignature in the knowledge graph
        #[arg(long)]
        no_register_signature: bool,
        /// Optional JSON output path for the prediction record
        #[arg(short, long)]
        output: Option<PathBuf>,
    },

    /// Import a pre-computed CellGemma JSON, Stage 1 +GENE/-GENE text, or Stage 2 TSV into SQLite WAL
    Import {
        /// Path to pre-computed prediction file (`.json`, `.txt`, `.tsv`, `.csv`)
        #[arg(short, long)]
        file: PathBuf,
        /// Perturbagen fallback name (required only for raw text/TSV without JSON metadata)
        #[arg(long)]
        perturbagen: Option<String>,
        /// Perturbation class fallback
        #[arg(long, value_enum, default_value_t = CellGemmaKindArg::Drug)]
        kind: CellGemmaKindArg,
        /// Cell context fallback
        #[arg(long, default_value = "HUVEC")]
        cell_context: String,
        /// Dose fallback string
        #[arg(long)]
        dose: Option<String>,
        /// Skip registering imported prediction as a PerturbationSignature
        #[arg(long)]
        no_register_signature: bool,
    },

    /// List cached CellGemma predictions stored in SQLite WAL
    List {
        /// Output machine-readable JSON array
        #[arg(long)]
        json: bool,
    },

    /// Convert a cached or imported CellGemma prediction into an ExpressionDataset and run full ca-core causal analysis
    Analyze {
        /// Cached prediction ID in SQLite WAL (e.g., CGEMMA_...)
        #[arg(long)]
        id: Option<String>,
        /// Pre-computed prediction file path to import and analyze directly
        #[arg(short, long)]
        file: Option<PathBuf>,
        /// Output CoreAnalysisReport JSON path
        #[arg(short, long, default_value = "cellgemma_causal_report.json")]
        output: PathBuf,
        /// Minimum |log2FC| cutoff
        #[arg(long, default_value_t = 1.0)]
        fc_cutoff: f64,
        /// Maximum BH-FDR cutoff
        #[arg(long, default_value_t = 0.05)]
        fdr_cutoff: f64,
        /// Optional empirical cohort CSV/TSV to compute a Regulator Rank Diff against
        #[arg(long)]
        diff_against: Option<PathBuf>,
        /// Output path for optional Regulator Rank Diff JSON digest
        #[arg(long)]
        diff_out: Option<PathBuf>,
    },
}

fn load_dataset_and_report(
    store: &mut SqliteKnowledgeStore,
    graph: &KnowledgeGraph,
    input: Option<PathBuf>,
    fc_cutoff: f64,
    fdr_cutoff: f64,
) -> Result<(ExpressionDataset, CoreAnalysisConfig, CoreAnalysisReport), Box<dyn std::error::Error>> {
    let dataset = if let Some(in_path) = input {
        let raw = std::fs::read_to_string(&in_path)?;
        let name = in_path
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("Input");
        parse_expression_table(name, &raw)?
    } else {
        builtin_cohorts()
            .into_iter()
            .next()
            .ok_or("No built-in expression cohorts available")?
    };
    let cfg = CoreAnalysisConfig {
        abs_log2fc_cutoff: fc_cutoff,
        fdr_cutoff,
        ..CoreAnalysisConfig::default()
    };
    let report = if let Some(cached) = store.get_cached_analysis(&dataset, &cfg)? {
        cached
    } else {
        let r = run_core_analysis(&dataset, graph, &cfg);
        store.put_cached_analysis(&dataset, &cfg, &r)?;
        r
    };
    Ok((dataset, cfg, report))
}

fn open_seeded_db(path: &PathBuf) -> Result<SqliteKnowledgeStore, Box<dyn std::error::Error>> {
    let mut store = SqliteKnowledgeStore::open(path)?;
    store.ensure_seeded(build_seed_knowledge_graph)?;
    Ok(store)
}

fn block_on<F: std::future::Future>(future: F) -> F::Output {
    use std::sync::Arc;
    use std::task::{Context, Poll, Wake, Waker};

    struct ThreadWaker(std::thread::Thread);
    impl Wake for ThreadWaker {
        fn wake(self: Arc<Self>) {
            self.0.unpark();
        }
        fn wake_by_ref(self: &Arc<Self>) {
            self.0.unpark();
        }
    }

    let waker = Waker::from(Arc::new(ThreadWaker(std::thread::current())));
    let mut cx = Context::from_waker(&waker);
    let mut future = std::pin::pin!(future);
    loop {
        match future.as_mut().poll(&mut cx) {
            Poll::Ready(out) => return out,
            Poll::Pending => std::thread::park(),
        }
    }
}

fn write_rgba_png(
    path: &std::path::Path,
    width: u32,
    height: u32,
    rgba: &[u8],
) -> std::io::Result<()> {
    fn crc32(data: &[u8]) -> u32 {
        let mut crc = 0xFFFF_FFFFu32;
        for &b in data {
            crc ^= b as u32;
            for _ in 0..8 {
                crc = if (crc & 1) != 0 { (crc >> 1) ^ 0xEDB8_8320 } else { crc >> 1 };
            }
        }
        !crc
    }
    fn push_chunk(out: &mut Vec<u8>, tag: &[u8; 4], payload: &[u8]) {
        out.extend_from_slice(&(payload.len() as u32).to_be_bytes());
        let start = out.len();
        out.extend_from_slice(tag);
        out.extend_from_slice(payload);
        out.extend_from_slice(&crc32(&out[start..]).to_be_bytes());
    }
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let row_bytes = width as usize * 4;
    let mut raw = Vec::with_capacity(height as usize * (1 + row_bytes));
    for row in rgba.chunks_exact(row_bytes) {
        raw.push(1); // PNG Sub filter
        for (i, &b) in row.iter().enumerate() {
            let left = if i >= 4 { row[i - 4] } else { 0 };
            raw.push(b.wrapping_sub(left));
        }
    }
    let zlib = {
        use std::io::Write;
        let mut enc =
            flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::best());
        enc.write_all(&raw)?;
        enc.finish()?
    };
    let mut ihdr = Vec::with_capacity(13);
    ihdr.extend_from_slice(&width.to_be_bytes());
    ihdr.extend_from_slice(&height.to_be_bytes());
    ihdr.extend_from_slice(&[8, 6, 0, 0, 0]);
    let mut png = Vec::with_capacity(zlib.len() + 64);
    png.extend_from_slice(b"\x89PNG\r\n\x1a\n");
    push_chunk(&mut png, b"IHDR", &ihdr);
    push_chunk(&mut png, b"IDAT", &zlib);
    push_chunk(&mut png, b"IEND", &[]);
    std::fs::write(path, png)
}

fn capture_headless_screenshot(
    out_png: &std::path::Path,
    db_path: &std::path::Path,
    view: u8,
) -> Result<(), Box<dyn std::error::Error>> {
    use eframe::{egui_wgpu, wgpu};

    const W: u32 = 1600;
    const H: u32 = 1000;

    let use_temp_db = db_path == std::path::Path::new("causal_atlas.sqlite3") || !db_path.exists();
    let effective_db = if db_path == std::path::Path::new("causal_atlas.sqlite3") {
        std::env::temp_dir().join(format!(
            "causal_atlas_screenshot_{}.sqlite3",
            std::process::id()
        ))
    } else {
        db_path.to_path_buf()
    };

    let instance = wgpu::Instance::new(wgpu::InstanceDescriptor {
        backends: wgpu::Backends::all(),
        ..Default::default()
    });
    let adapter = block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
        power_preference: wgpu::PowerPreference::HighPerformance,
        compatible_surface: None,
        force_fallback_adapter: false,
    }))
    .ok_or("No suitable wgpu adapter found for offscreen capture")?;

    let (device, queue) = block_on(adapter.request_device(
        &wgpu::DeviceDescriptor {
            label: Some("causal_atlas_headless_device"),
            required_features: wgpu::Features::empty(),
            required_limits: wgpu::Limits::default(),
            memory_hints: wgpu::MemoryHints::default(),
        },
        None,
    ))?;

    let format = wgpu::TextureFormat::Rgba8Unorm;
    let mut renderer = egui_wgpu::Renderer::new(&device, format, None, 1, false);
    let tex_extent = wgpu::Extent3d {
        width: W,
        height: H,
        depth_or_array_layers: 1,
    };
    let texture = device.create_texture(&wgpu::TextureDescriptor {
        label: Some("causal_atlas_offscreen_target"),
        size: tex_extent,
        mip_level_count: 1,
        sample_count: 1,
        dimension: wgpu::TextureDimension::D2,
        format,
        usage: wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::COPY_SRC,
        view_formats: &[],
    });
    let tex_view = texture.create_view(&wgpu::TextureViewDescriptor::default());
    let bytes_per_row = W * 4;
    let readback_buf = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("causal_atlas_offscreen_readback"),
        size: (bytes_per_row * H) as u64,
        usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
        mapped_at_creation: false,
    });

    let ctx = egui::Context::default();
    ctx.set_pixels_per_point(1.0);
    let mut app = CausalAtlasApp::new_headless(&ctx, effective_db.clone());
    app.configure_screenshot_view(&ctx, view);

    for frame_idx in 0..4u32 {
        let mut raw_input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(W as f32, H as f32),
            )),
            time: Some(frame_idx as f64 * 0.016),
            predicted_dt: 1.0 / 60.0,
            ..Default::default()
        };
        raw_input
            .viewports
            .entry(egui::ViewportId::ROOT)
            .or_default()
            .native_pixels_per_point = Some(1.0);

        let full_output = ctx.run(raw_input, |ctx| app.render_ui_frame(ctx));
        let clipped_primitives =
            ctx.tessellate(full_output.shapes, full_output.pixels_per_point);
        let screen_descriptor = egui_wgpu::ScreenDescriptor {
            size_in_pixels: [W, H],
            pixels_per_point: 1.0,
        };

        let mut encoder = device.create_command_encoder(&wgpu::CommandEncoderDescriptor {
            label: Some("causal_atlas_offscreen_encoder"),
        });
        for (id, image_delta) in &full_output.textures_delta.set {
            renderer.update_texture(&device, &queue, *id, image_delta);
        }
        let user_cmds = renderer.update_buffers(
            &device,
            &queue,
            &mut encoder,
            &clipped_primitives,
            &screen_descriptor,
        );

        let bg = ctx.style().visuals.panel_fill.to_normalized_gamma_f32();
        {
            let mut rpass = encoder
                .begin_render_pass(&wgpu::RenderPassDescriptor {
                    label: Some("causal_atlas_offscreen_pass"),
                    color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                        view: &tex_view,
                        resolve_target: None,
                        ops: wgpu::Operations {
                            load: wgpu::LoadOp::Clear(wgpu::Color {
                                r: bg[0] as f64,
                                g: bg[1] as f64,
                                b: bg[2] as f64,
                                a: 1.0,
                            }),
                            store: wgpu::StoreOp::Store,
                        },
                    })],
                    depth_stencil_attachment: None,
                    occlusion_query_set: None,
                    timestamp_writes: None,
                })
                .forget_lifetime();
            renderer.render(&mut rpass, &clipped_primitives, &screen_descriptor);
        }

        if frame_idx == 3 {
            encoder.copy_texture_to_buffer(
                texture.as_image_copy(),
                wgpu::ImageCopyBuffer {
                    buffer: &readback_buf,
                    layout: wgpu::ImageDataLayout {
                        offset: 0,
                        bytes_per_row: Some(bytes_per_row),
                        rows_per_image: Some(H),
                    },
                },
                tex_extent,
            );
        }

        queue.submit(user_cmds.into_iter().chain(std::iter::once(encoder.finish())));
        for id in &full_output.textures_delta.free {
            renderer.free_texture(id);
        }
    }

    let slice = readback_buf.slice(..);
    let (tx, rx) = std::sync::mpsc::channel();
    slice.map_async(wgpu::MapMode::Read, move |res| {
        let _ = tx.send(res);
    });
    device.poll(wgpu::Maintain::Wait);
    rx.recv()??;
    let rgba = slice.get_mapped_range().to_vec();
    readback_buf.unmap();

    drop(app);
    if use_temp_db {
        for suffix in ["", "-wal", "-shm"] {
            let p = PathBuf::from(format!("{}{}", effective_db.display(), suffix));
            let _ = std::fs::remove_file(p);
        }
    }

    write_rgba_png(out_png, W, H, &rgba)?;
    println!(
        "Saved offscreen GPU screenshot ({}x{} RGBA) to {}",
        W,
        H,
        out_png.display()
    );
    Ok(())
}

#[cfg(windows)]
#[allow(unsafe_code)]
fn attach_parent_console_if_cli() {
    if std::env::args_os().len() > 1 {
        const ATTACH_PARENT_PROCESS: u32 = u32::MAX;
        extern "system" {
            fn AttachConsole(dw_process_id: u32) -> i32;
        }
        // SAFETY: Attaches stdout/stderr to an existing parent console only when CLI
        // arguments are supplied; failure when no parent console exists is harmless.
        unsafe {
            let _ = AttachConsole(ATTACH_PARENT_PROCESS);
        }
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    #[cfg(windows)]
    attach_parent_console_if_cli();

    let cli = Cli::parse();
    let db_path = cli.db;

    if let Some(out_png) = cli.screenshot {
        return capture_headless_screenshot(&out_png, &db_path, cli.screenshot_view);
    }

    match cli.command.unwrap_or(Commands::Gui) {
        Commands::Gui => {
            let native_options = eframe::NativeOptions {
                viewport: egui::ViewportBuilder::default()
                    .with_title("Causal Atlas — Open-Source Pathway & Causal Network Workbench (SQLite WAL)")
                    .with_icon(std::sync::Arc::new(icon::app_icon_data()))
                    .with_inner_size([1500.0, 920.0])
                    .with_min_inner_size([1024.0, 680.0]),
                ..Default::default()
            };
            eframe::run_native(
                "Causal Atlas",
                native_options,
                Box::new(move |cc| Ok(Box::new(CausalAtlasApp::new(cc, db_path)))),
            )
            .map_err(|e| format!("GUI error: {e}"))?;
        }
        Commands::DownloadAll {
            force,
            pathways_only,
            local_file,
        } => {
            let mut store = open_seeded_db(&db_path)?;
            if let Some(lf) = local_file {
                let (delta, cnt, sha) = import_local_stream_file(&lf, None)?;
                store.upsert_knowledge_graph(&delta)?;
                println!(
                    "Imported {cnt} records from {} into {} (SHA-256: {})",
                    lf.display(),
                    db_path.display(),
                    &sha[..16]
                );
            } else {
                println!(
                    "Starting SQLite WAL batch downloader -> {} (force={force})",
                    db_path.display()
                );
                let summary = run_batch_download_and_update(
                    &mut store,
                    true,
                    !pathways_only,
                    force,
                    None,
                    |ev| {
                        println!(
                            "[{}/{}] {} — {}",
                            ev.step_index, ev.total_steps, ev.source_name, ev.message
                        );
                    },
                );
                let stats = store.stats()?;
                println!(
                    "Batch sync complete: {} checked, {} cache hits, {} downloaded | SQLite totals: {} pathways ({} with 2D coords), {} causal edges ({:.1} KB)",
                    summary.streams_checked,
                    summary.cache_hits,
                    summary.streams_downloaded,
                    stats.cached_pathways,
                    stats.cached_diagrams_with_coords,
                    stats.cached_edges,
                    stats.file_size_bytes as f64 / 1024.0
                );
                if !summary.errors.is_empty() {
                    eprintln!(
                        "[WARN] Batch sync reported {} stream error(s):",
                        summary.errors.len()
                    );
                    for err in &summary.errors {
                        eprintln!("  - {err}");
                    }
                }
            }
        }
        Commands::Tui { input } => {
            let store = open_seeded_db(&db_path)?;
            let graph = store.load_knowledge_graph()?;
            let dataset = if let Some(in_path) = input {
                let raw = std::fs::read_to_string(&in_path)?;
                let name = in_path
                    .file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("Input");
                parse_expression_table(name, &raw)?
            } else {
                builtin_cohorts()
                    .into_iter()
                    .next()
                    .ok_or("No built-in expression cohorts available")?
            };
            let cfg = CoreAnalysisConfig::default();
            let report = if let Some(cached) = store.get_cached_analysis(&dataset, &cfg)? {
                cached
            } else {
                let r = run_core_analysis(&dataset, &graph, &cfg);
                store.put_cached_analysis(&dataset, &cfg, &r)?;
                r
            };
            tui::run_headless_tui(&report)?;
        }
        Commands::Analyze {
            input,
            output,
            fc_cutoff,
            fdr_cutoff,
        } => {
            let store = open_seeded_db(&db_path)?;
            let graph = store.load_knowledge_graph()?;
            let dataset = if let Some(in_path) = input {
                let raw = std::fs::read_to_string(&in_path)?;
                let name = in_path
                    .file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("Input");
                parse_expression_table(name, &raw)?
            } else {
                builtin_cohorts()
                    .into_iter()
                    .next()
                    .ok_or("No built-in expression cohorts available")?
            };
            let cfg = CoreAnalysisConfig {
                abs_log2fc_cutoff: fc_cutoff,
                fdr_cutoff,
                ..CoreAnalysisConfig::default()
            };
            let (report, was_hit) = if let Some(cached) = store.get_cached_analysis(&dataset, &cfg)? {
                (cached, true)
            } else {
                let r = run_core_analysis(&dataset, &graph, &cfg);
                store.put_cached_analysis(&dataset, &cfg, &r)?;
                (r, false)
            };
            let json = serde_json::to_string_pretty(&report)?;
            std::fs::write(&output, json)?;
            println!(
                "Saved Core Analysis report [{}] ({} pathways, {} upstream regulators, {} multi-hop causal networks) to {}",
                if was_hit { "SQLite CACHE HIT" } else { "COMPUTED & CACHED" },
                report.canonical_pathways.len(),
                report.upstream_regulators.len(),
                report.causal_networks.len(),
                output.display()
            );
        }
        Commands::ExportSvg { input, out_dir } => {
            std::fs::create_dir_all(&out_dir)?;
            let store = open_seeded_db(&db_path)?;
            let graph = store.load_knowledge_graph()?;
            let dataset = if let Some(in_path) = input {
                let raw = std::fs::read_to_string(&in_path)?;
                let name = in_path
                    .file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("Input");
                parse_expression_table(name, &raw)?
            } else {
                builtin_cohorts()
                    .into_iter()
                    .next()
                    .ok_or("No built-in expression cohorts available")?
            };
            let cfg = CoreAnalysisConfig::default();
            let report = if let Some(cached) = store.get_cached_analysis(&dataset, &cfg)? {
                cached
            } else {
                let r = run_core_analysis(&dataset, &graph, &cfg);
                store.put_cached_analysis(&dataset, &cfg, &r)?;
                r
            };

            let tm_svg = svg_export::render_treemap_svg(&report.dataset_name, &report.treemap_rects);
            let tm_path = out_dir.join("downstream_effects_treemap.svg");
            std::fs::write(&tm_path, tm_svg)?;
            println!("Wrote {}", tm_path.display());

            if let Some(top_pw) = report.canonical_pathways.first() {
                if let Some(pw_def) = graph.pathways.iter().find(|p| p.id == top_pw.pathway_id) {
                    let active =
                        dataset.filter_active(cfg.abs_log2fc_cutoff, cfg.fdr_cutoff, &graph);
                    let map_res = simulate_map(
                        pw_def,
                        &active,
                        &BTreeMap::new(),
                        cfg.map_damping,
                        cfg.map_iterations,
                    );
                    let pw_svg = svg_export::render_pathway_map_svg(pw_def, &map_res, &graph);
                    let pw_path = out_dir.join(format!("{}_pathway_map.svg", pw_def.id));
                    std::fs::write(&pw_path, pw_svg)?;
                    println!("Wrote {}", pw_path.display());
                }
            }
        }
        Commands::Diff {
            input_a,
            input_b,
            json_out,
            csv_out,
            fc_cutoff,
            fdr_cutoff,
        } => {
            let store = open_seeded_db(&db_path)?;
            let graph = store.load_knowledge_graph()?;
            let mut defaults = builtin_cohorts().into_iter();
            let ds_a = if let Some(in_path) = input_a {
                let raw = std::fs::read_to_string(&in_path)?;
                let name = in_path
                    .file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("Condition_A");
                parse_expression_table(name, &raw)?
            } else {
                defaults
                    .next()
                    .ok_or("No built-in Condition A cohort available")?
            };
            let ds_b = if let Some(in_path) = input_b {
                let raw = std::fs::read_to_string(&in_path)?;
                let name = in_path
                    .file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("Condition_B");
                parse_expression_table(name, &raw)?
            } else {
                defaults
                    .next()
                    .ok_or("No built-in Condition B cohort available")?
            };
            let cfg = CoreAnalysisConfig {
                abs_log2fc_cutoff: fc_cutoff,
                fdr_cutoff,
                ..CoreAnalysisConfig::default()
            };
            let rep_a = if let Some(cached) = store.get_cached_analysis(&ds_a, &cfg)? {
                cached
            } else {
                let r = run_core_analysis(&ds_a, &graph, &cfg);
                store.put_cached_analysis(&ds_a, &cfg, &r)?;
                r
            };
            let rep_b = if let Some(cached) = store.get_cached_analysis(&ds_b, &cfg)? {
                cached
            } else {
                let r = run_core_analysis(&ds_b, &graph, &cfg);
                store.put_cached_analysis(&ds_b, &cfg, &r)?;
                r
            };
            let digest = compute_regulator_rank_diff(&rep_a, &rep_b);
            let json_txt = format_regulator_rank_diff_json(&digest)?;
            std::fs::write(&json_out, json_txt)?;
            println!(
                "Saved Regulator Rank Diff JSON ('{}' vs '{}', {} shared, {} flips, rho={:.3}) -> {}",
                digest.cohort_a_name,
                digest.cohort_b_name,
                digest.shared_count,
                digest.direction_flip_count,
                digest.spearman_rank_rho,
                json_out.display()
            );
            if let Some(csv_path) = csv_out {
                std::fs::write(&csv_path, format_regulator_rank_diff_csv(&digest))?;
                println!("Saved Regulator Rank Diff CSV -> {}", csv_path.display());
            }
        }
        Commands::RescueScreen {
            input,
            pathway,
            json_out,
            csv_out,
            fc_cutoff,
            fdr_cutoff,
        } => {
            let mut store = open_seeded_db(&db_path)?;
            let graph = store.load_knowledge_graph()?;
            let (dataset, cfg, report) =
                load_dataset_and_report(&mut store, &graph, input, fc_cutoff, fdr_cutoff)?;
            let active = dataset.filter_active(cfg.abs_log2fc_cutoff, cfg.fdr_cutoff, &graph);
            let pw_def = if let Some(ref pid) = pathway {
                graph
                    .pathways
                    .iter()
                    .find(|p| p.id == *pid)
                    .ok_or_else(|| format!("Pathway ID '{pid}' not found in knowledge graph"))?
            } else {
                let top_id = report
                    .canonical_pathways
                    .first()
                    .map(|p| p.pathway_id.as_str())
                    .ok_or("No enriched canonical pathway found for cohort")?;
                graph
                    .pathways
                    .iter()
                    .find(|p| p.id == top_id)
                    .ok_or("Top enriched pathway missing from knowledge graph")?
            };
            let screen = screen_pathway_clamps_in_kg(
                pw_def,
                &active,
                &graph,
                cfg.map_damping,
                cfg.map_iterations,
            );
            let json_txt = format_pathway_rescue_json(&screen)?;
            std::fs::write(&json_out, json_txt)?;
            let top_str = screen
                .targets
                .first()
                .map(|t| {
                    format!(
                        "{} {} (-{:.1}%)",
                        t.node_id, t.action_label, t.rescue_attenuation_pct
                    )
                })
                .unwrap_or_else(|| "none".to_string());
            println!(
                "Saved Pathway Rescue Screen ({} | {} nodes | top target: {}) -> {}",
                screen.pathway_id,
                screen.node_count,
                top_str,
                json_out.display()
            );
            if let Some(csv_path) = csv_out {
                std::fs::write(&csv_path, format_pathway_rescue_csv(&screen))?;
                println!("Saved Pathway Rescue Screen CSV -> {}", csv_path.display());
            }
        }
        Commands::SynergyScreen {
            input,
            top,
            json_out,
            csv_out,
            fc_cutoff,
            fdr_cutoff,
        } => {
            let mut store = open_seeded_db(&db_path)?;
            let graph = store.load_knowledge_graph()?;
            let (dataset, cfg, report) =
                load_dataset_and_report(&mut store, &graph, input, fc_cutoff, fdr_cutoff)?;
            let active = dataset.filter_active(cfg.abs_log2fc_cutoff, cfg.fdr_cutoff, &graph);
            let syn = screen_perturbation_synergy(&active, &report.perturbation_matches, top);
            let json_txt = format_perturbation_synergy_json(&syn)?;
            std::fs::write(&json_out, json_txt)?;
            let top_pair = syn
                .pairs
                .first()
                .map(|p| {
                    format!(
                        "{} + {} ({:.1}% cov, +{:.1}% gain)",
                        p.perturbagen_a,
                        p.perturbagen_b,
                        p.union_coverage_pct,
                        p.complementary_gain_pct
                    )
                })
                .unwrap_or_else(|| "none".to_string());
            println!(
                "Saved Perturbation Synergy Screen ({} | {} reversers | {} pairs | top: {}) -> {}",
                syn.dataset_name,
                syn.candidate_reverser_count,
                syn.pairs.len(),
                top_pair,
                json_out.display()
            );
            if let Some(csv_path) = csv_out {
                std::fs::write(&csv_path, format_perturbation_synergy_csv(&syn))?;
                println!("Saved Perturbation Synergy Screen CSV -> {}", csv_path.display());
            }
        }
        Commands::Crosstalk {
            input,
            min_jaccard,
            json_out,
            csv_out,
            fc_cutoff,
            fdr_cutoff,
        } => {
            let mut store = open_seeded_db(&db_path)?;
            let graph = store.load_knowledge_graph()?;
            let (dataset, cfg, report) =
                load_dataset_and_report(&mut store, &graph, input, fc_cutoff, fdr_cutoff)?;
            let active = dataset.filter_active(cfg.abs_log2fc_cutoff, cfg.fdr_cutoff, &graph);
            let ct = compute_pathway_crosstalk(
                &report.canonical_pathways,
                &active,
                &graph,
                min_jaccard,
            );
            let json_txt = format_pathway_crosstalk_json(&ct)?;
            std::fs::write(&json_out, json_txt)?;
            let top_hub = ct
                .hub_genes
                .first()
                .map(|h| format!("{} ({} pathways)", h.gene_symbol, h.pathway_count))
                .unwrap_or_else(|| "none".to_string());
            println!(
                "Saved Pathway Crosstalk Audit ({} | {} pathways | {} edges | mean active Jaccard {:.3} | top hub: {}) -> {}",
                ct.dataset_name,
                ct.pathways_analyzed,
                ct.edge_count,
                ct.mean_active_jaccard,
                top_hub,
                json_out.display()
            );
            if let Some(csv_path) = csv_out {
                std::fs::write(&csv_path, format_pathway_crosstalk_csv(&ct))?;
                println!("Saved Pathway Crosstalk CSV -> {}", csv_path.display());
            }
        }
        Commands::MasterRegulators {
            input,
            json_out,
            csv_out,
            fc_cutoff,
            fdr_cutoff,
        } => {
            let mut store = open_seeded_db(&db_path)?;
            let graph = store.load_knowledge_graph()?;
            let (dataset, cfg, report) =
                load_dataset_and_report(&mut store, &graph, input, fc_cutoff, fdr_cutoff)?;
            let active = dataset.filter_active(cfg.abs_log2fc_cutoff, cfg.fdr_cutoff, &graph);
            let audit = compute_regulator_cascade_audit(
                &dataset.name,
                &active,
                &report.upstream_regulators,
                &graph,
            );
            let json_txt = format_regulator_cascade_json(&audit)?;
            std::fs::write(&json_out, json_txt)?;
            println!(
                "Saved Master-Regulator Cascade Audit ({} | {} sig regulators | {} master drivers | {}/{} DEGs covered [{:.1}%]) -> {}",
                audit.dataset_name,
                audit.significant_regulator_count,
                audit.master_driver_count,
                audit.total_coverable_degs,
                audit.total_active_degs,
                audit.total_coverable_pct,
                json_out.display()
            );
            if let Some(csv_path) = csv_out {
                std::fs::write(&csv_path, format_regulator_cascade_csv(&audit))?;
                println!("Saved Master-Regulator Cascade CSV -> {}", csv_path.display());
            }
        }
        Commands::MediationAudit {
            input,
            json_out,
            csv_out,
            fc_cutoff,
            fdr_cutoff,
        } => {
            let mut store = open_seeded_db(&db_path)?;
            let graph = store.load_knowledge_graph()?;
            let (dataset, cfg, report) =
                load_dataset_and_report(&mut store, &graph, input, fc_cutoff, fdr_cutoff)?;
            let active = dataset.filter_active(cfg.abs_log2fc_cutoff, cfg.fdr_cutoff, &graph);
            let audit = compute_phenotype_mediation_audit(
                &dataset.name,
                &report.upstream_regulators,
                &report.downstream_effects,
                &active,
                &graph,
            );
            let json_txt = format_phenotype_mediation_json(&audit);
            std::fs::write(&json_out, json_txt)?;
            println!(
                "Saved Phenotype Mediation Audit ({} | {}/{} coherent triads [{:.1}%] | {} bottleneck mediators) -> {}",
                audit.dataset_name,
                audit.coherent_mediation_triads,
                audit.total_mediation_triads,
                audit.overall_coherence_pct,
                audit.bottleneck_mediators.len(),
                json_out.display()
            );
            if let Some(csv_path) = csv_out {
                std::fs::write(&csv_path, format_phenotype_mediation_csv(&audit))?;
                println!("Saved Phenotype Mediation CSV -> {}", csv_path.display());
            }
        }
        Commands::SensitivityAudit {
            input,
            json_out,
            csv_out,
        } => {
            let mut store = open_seeded_db(&db_path)?;
            let graph = store.load_knowledge_graph()?;
            let (dataset, _, _) = load_dataset_and_report(&mut store, &graph, input, 1.0, 0.05)?;
            let audit = compute_cutoff_sensitivity_audit(&dataset, &graph);
            std::fs::write(&json_out, format_cutoff_sensitivity_json(&audit))?;
            println!(
                "Saved Multi-Cutoff Sensitivity Audit ({} | {} CoreRobust, {} Moderate, {} ThresholdSensitive, {} SignFlip) -> {}",
                audit.dataset_name,
                audit.core_robust_regulators,
                audit.moderate_regulators,
                audit.threshold_sensitive_regulators,
                audit.sign_flip_regulators,
                json_out.display()
            );
            if let Some(csv_path) = csv_out {
                std::fs::write(&csv_path, format_cutoff_sensitivity_csv(&audit))?;
                println!("Saved Multi-Cutoff Sensitivity CSV -> {}", csv_path.display());
            }
        }
        Commands::MotifAudit {
            input,
            json_out,
            csv_out,
            fc_cutoff,
            fdr_cutoff,
        } => {
            let mut store = open_seeded_db(&db_path)?;
            let graph = store.load_knowledge_graph()?;
            let (dataset, cfg, report) =
                load_dataset_and_report(&mut store, &graph, input, fc_cutoff, fdr_cutoff)?;
            let active = dataset.filter_active(cfg.abs_log2fc_cutoff, cfg.fdr_cutoff, &graph);
            let audit = compute_causal_motif_audit(
                &dataset.name,
                &active,
                &report.upstream_regulators,
                &graph,
            );
            std::fs::write(&json_out, format_causal_motif_json(&audit))?;
            println!(
                "Saved Causal Motif & Frustration Audit ({} | {} FFLs [{}C/{}I] | {} feedback loops [{}pos/{}neg] | coherence {:.1}% [{}/{}]) -> {}",
                audit.dataset_name,
                audit.total_ffls,
                audit.coherent_ffls,
                audit.incoherent_ffls,
                audit.total_feedback_loops,
                audit.positive_feedback_loops,
                audit.negative_feedback_loops,
                audit.network_coherence_pct,
                audit.concordant_edges,
                audit.evaluated_signed_edges,
                json_out.display()
            );
            if let Some(csv_path) = csv_out {
                std::fs::write(&csv_path, format_causal_motif_csv(&audit))?;
                println!("Saved Causal Motif & Frustration CSV -> {}", csv_path.display());
            }
        }
        Commands::Cellgemma { action } => {
            let mut store = open_seeded_db(&db_path)?;
            match action {
                CellGemmaCommand::Prompt {
                    input,
                    perturbagen,
                    kind,
                    cell_context,
                    dose,
                    smiles,
                    max_source_genes,
                } => {
                    let dataset = load_input_or_default_cohort(input)?;
                    let source_genes =
                        derive_baseline_genes_from_dataset(&dataset, max_source_genes);
                    let prompt_in = CellGemmaPromptInput {
                        spec: CellGemmaPerturbationSpec {
                            perturbagen,
                            kind: kind.into(),
                            cell_context,
                            dose_or_condition: dose,
                            smiles,
                            decoder_dataset: None,
                        },
                        mean_global_genes: source_genes.clone(),
                        source_genes,
                    };
                    let prompt = build_cellgemma_prompt(&prompt_in)?;
                    println!("{prompt}");
                }
                CellGemmaCommand::Predict {
                    input,
                    perturbagen,
                    kind,
                    cell_context,
                    dose,
                    smiles,
                    decoder,
                    max_source_genes,
                    endpoint,
                    hf,
                    model,
                    max_new_tokens,
                    force,
                    no_register_signature,
                    output,
                } => {
                    let dataset = load_input_or_default_cohort(input)?;
                    let source_genes =
                        derive_baseline_genes_from_dataset(&dataset, max_source_genes);
                    let prompt_in = CellGemmaPromptInput {
                        spec: CellGemmaPerturbationSpec {
                            perturbagen,
                            kind: kind.into(),
                            cell_context,
                            dose_or_condition: dose,
                            smiles,
                            decoder_dataset: decoder,
                        },
                        mean_global_genes: source_genes.clone(),
                        source_genes,
                    };
                    let default_ep = std::env::var("CELLGEMMA_ENDPOINT")
                        .ok()
                        .filter(|s| !s.trim().is_empty())
                        .unwrap_or_else(|| DEFAULT_LOCAL_CELLGEMMA_ENDPOINT.to_string());
                    let backend = if hf {
                        CellGemmaBackend::HuggingFaceInference {
                            model_id: model.clone(),
                            api_token: None,
                        }
                    } else {
                        CellGemmaBackend::LocalHttp {
                            endpoint_url: endpoint.unwrap_or(default_ep),
                        }
                    };
                    let cfg = CellGemmaClientConfig {
                        backend,
                        model_id: model,
                        max_new_tokens,
                        timeout_secs: 120,
                        force_refresh: force,
                    };
                    let (pred, was_hit) = predict_cellgemma_cached(
                        &mut store,
                        &prompt_in,
                        &cfg,
                        !no_register_signature,
                    )?;
                    if let Some(out_path) = output {
                        std::fs::write(&out_path, serde_json::to_string_pretty(&pred)?)?;
                        println!("Saved CellGemma prediction JSON -> {}", out_path.display());
                    }
                    println!(
                        "CellGemma [{}] {} -> {} ({}) | {} residual genes",
                        if was_hit { "SQLite CACHE HIT" } else { "INFERRED & CACHED" },
                        pred.prediction_id,
                        pred.spec.perturbagen,
                        pred.spec.cell_context,
                        pred.residual_genes.len()
                    );
                }
                CellGemmaCommand::Import {
                    file,
                    perturbagen,
                    kind,
                    cell_context,
                    dose,
                    no_register_signature,
                } => {
                    let fb = perturbagen.map(|p| CellGemmaPerturbationSpec {
                        perturbagen: p,
                        kind: kind.into(),
                        cell_context,
                        dose_or_condition: dose,
                        smiles: None,
                        decoder_dataset: None,
                    });
                    let pred = import_cellgemma_file(
                        &mut store,
                        &file,
                        fb.as_ref(),
                        !no_register_signature,
                    )?;
                    println!(
                        "Imported CellGemma prediction {} ({} in {}, {} residual genes, registered_sig={})",
                        pred.prediction_id,
                        pred.spec.perturbagen,
                        pred.spec.cell_context,
                        pred.residual_genes.len(),
                        !no_register_signature
                    );
                }
                CellGemmaCommand::List { json } => {
                    let preds = store.list_cellgemma_predictions()?;
                    if json {
                        println!("{}", serde_json::to_string_pretty(&preds)?);
                    } else if preds.is_empty() {
                        println!("No cached CellGemma predictions in {}", db_path.display());
                    } else {
                        for p in &preds {
                            let up = p.residual_genes.iter().filter(|g| g.direction > 0).count();
                            let down = p.residual_genes.iter().filter(|g| g.direction < 0).count();
                            println!(
                                "{}\t{}\t{}\t{}\t+{} / -{}\t{}",
                                p.prediction_id,
                                p.spec.perturbagen,
                                p.spec.kind.label(),
                                p.spec.cell_context,
                                up,
                                down,
                                p.model_id
                            );
                        }
                    }
                }
                CellGemmaCommand::Analyze {
                    id,
                    file,
                    output,
                    fc_cutoff,
                    fdr_cutoff,
                    diff_against,
                    diff_out,
                } => {
                    let pred = if let Some(ref fpath) = file {
                        import_cellgemma_file(&mut store, fpath, None, true)?
                    } else if let Some(ref pid) = id {
                        store.get_cellgemma_by_id(pid)?.ok_or_else(|| {
                            format!("CellGemma prediction ID '{pid}' not found in SQLite cache")
                        })?
                    } else {
                        store
                            .list_cellgemma_predictions()?
                            .into_iter()
                            .next()
                            .ok_or("No CellGemma predictions found; supply --id or --file")?
                    };

                    let graph = store.load_knowledge_graph()?;
                    let dataset = prediction_to_expression_dataset(&pred, 2.5);
                    let cfg = CoreAnalysisConfig {
                        abs_log2fc_cutoff: fc_cutoff,
                        fdr_cutoff,
                        ..CoreAnalysisConfig::default()
                    };
                    let report = if let Some(cached) = store.get_cached_analysis(&dataset, &cfg)? {
                        cached
                    } else {
                        let r = run_core_analysis(&dataset, &graph, &cfg);
                        store.put_cached_analysis(&dataset, &cfg, &r)?;
                        r
                    };
                    std::fs::write(&output, serde_json::to_string_pretty(&report)?)?;
                    println!(
                        "Analyzed CellGemma {} ('{}', {} active DEGs, {} pathways, {} regulators) -> {}",
                        pred.prediction_id,
                        report.dataset_name,
                        report.summary.active_genes,
                        report.canonical_pathways.len(),
                        report.upstream_regulators.len(),
                        output.display()
                    );

                    if let Some(emp_path) = diff_against {
                        let emp_ds = load_input_or_default_cohort(Some(emp_path))?;
                        let emp_rep = run_core_analysis(&emp_ds, &graph, &cfg);
                        let digest = compute_regulator_rank_diff(&emp_rep, &report);
                        let target_diff = diff_out
                            .unwrap_or_else(|| PathBuf::from("cellgemma_regulator_rank_diff.json"));
                        std::fs::write(
                            &target_diff,
                            format_regulator_rank_diff_json(&digest)?,
                        )?;
                        println!(
                            "Saved CellGemma Regulator Rank Diff ({} shared, {} flips, rho={:.3}) -> {}",
                            digest.shared_count,
                            digest.direction_flip_count,
                            digest.spearman_rank_rho,
                            target_diff.display()
                        );
                    }
                }
            }
        }
    }

    Ok(())
}

fn load_input_or_default_cohort(
    input: Option<PathBuf>,
) -> Result<ExpressionDataset, Box<dyn std::error::Error>> {
    if let Some(in_path) = input {
        let raw = std::fs::read_to_string(&in_path)?;
        let name = in_path
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("Input");
        Ok(parse_expression_table(name, &raw)?)
    } else {
        Ok(builtin_cohorts()
            .into_iter()
            .next()
            .ok_or("No built-in expression cohorts available")?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn write_rgba_png_uses_deflate_compression_under_1mb() {
        let w = 1600u32;
        let h = 1000u32;
        let mut rgba = vec![0u8; (w * h * 4) as usize];
        for y in 0..h {
            for x in 0..w {
                let idx = ((y * w + x) * 4) as usize;
                rgba[idx] = ((x / 32) as u8).wrapping_mul(17);
                rgba[idx + 1] = ((y / 25) as u8).wrapping_mul(19);
                rgba[idx + 2] = 48;
                rgba[idx + 3] = 255;
            }
        }
        let out_path = std::env::temp_dir().join(format!(
            "causal_atlas_deflate_test_{}.png",
            std::process::id()
        ));
        write_rgba_png(&out_path, w, h, &rgba).expect("write PNG");
        let bytes = std::fs::read(&out_path).expect("read PNG");
        let _ = std::fs::remove_file(&out_path);

        assert!(bytes.starts_with(b"\x89PNG\r\n\x1a\n"));
        assert!(bytes.windows(4).any(|w| w == b"IDAT"));
        assert!(bytes.windows(4).any(|w| w == b"IEND"));
        assert!(
            bytes.len() < 1_048_576,
            "DEFLATE PNG should be < 1.0 MB, got {} bytes",
            bytes.len()
        );
    }

    #[test]
    fn cli_parses_synergy_screen_subcommand() {
        let cli = Cli::try_parse_from([
            "causal-atlas",
            "synergy-screen",
            "--top",
            "6",
            "--json-out",
            "syn.json",
            "--csv-out",
            "syn.csv",
        ])
        .expect("synergy-screen CLI parses");
        match cli.command {
            Some(Commands::SynergyScreen { top, json_out, csv_out, .. }) => {
                assert_eq!(top, 6);
                assert_eq!(json_out, PathBuf::from("syn.json"));
                assert_eq!(csv_out, Some(PathBuf::from("syn.csv")));
            }
            other => panic!("Unexpected command: {:?}", other),
        }
    }

    #[test]
    fn cli_parses_cellgemma_subcommands_and_imports_offline_fixture() {
        let cli_prompt = Cli::try_parse_from([
            "causal-atlas",
            "cellgemma",
            "prompt",
            "--perturbagen",
            "Dexamethasone",
            "--kind",
            "drug",
            "--cell-context",
            "HUVEC",
        ])
        .expect("cellgemma prompt parses");
        assert!(matches!(
            cli_prompt.command,
            Some(Commands::Cellgemma {
                action: CellGemmaCommand::Prompt { .. }
            })
        ));

        let cli_analyze = Cli::try_parse_from([
            "causal-atlas",
            "cellgemma",
            "analyze",
            "--file",
            "examples/cellgemma_dexamethasone_huvec.json",
            "--output",
            "out.json",
        ])
        .expect("cellgemma analyze parses");
        assert!(matches!(
            cli_analyze.command,
            Some(Commands::Cellgemma {
                action: CellGemmaCommand::Analyze { .. }
            })
        ));

        let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let fixture = manifest_dir
            .join("..")
            .join("..")
            .join("examples")
            .join("cellgemma_dexamethasone_huvec.json");
        let mut store = SqliteKnowledgeStore::open_in_memory().expect("in-memory sqlite");
        store
            .ensure_seeded(build_seed_knowledge_graph)
            .expect("seed kg");
        let pred = import_cellgemma_file(&mut store, &fixture, None, true)
            .expect("import example fixture");
        assert_eq!(pred.prediction_id, "CGEMMA_EXAMPLE_DEX_HUVEC");
        let graph = store.load_knowledge_graph().expect("load kg");
        let ds = prediction_to_expression_dataset(&pred, 2.5);
        let rep = run_core_analysis(
            &ds,
            &graph,
            &CoreAnalysisConfig {
                cna_permutations: 100,
                ..CoreAnalysisConfig::default()
            },
        );
        assert!(rep.summary.active_genes >= 10);
    }

    #[test]
    fn cli_crosstalk_subcommand_parses_flags() {
        let parsed = Cli::try_parse_from([
            "causal-atlas",
            "crosstalk",
            "--min-jaccard",
            "0.12",
            "--json-out",
            "ct.json",
            "--csv-out",
            "ct.csv",
        ])
        .expect("crosstalk CLI parses");
        match parsed.command {
            Some(Commands::Crosstalk {
                min_jaccard,
                json_out,
                csv_out,
                ..
            }) => {
                assert!((min_jaccard - 0.12).abs() < 1e-9);
                assert_eq!(json_out, PathBuf::from("ct.json"));
                assert_eq!(csv_out, Some(PathBuf::from("ct.csv")));
            }
            other => panic!("Unexpected parsed command: {other:?}"),
        }
    }

    #[test]
    fn cli_master_regulators_subcommand_parses_flags() {
        let parsed = Cli::try_parse_from([
            "causal-atlas",
            "master-regulators",
            "--json-out",
            "mr.json",
            "--csv-out",
            "mr.csv",
            "--fc-cutoff",
            "1.25",
        ])
        .expect("master-regulators CLI parses");
        match parsed.command {
            Some(Commands::MasterRegulators {
                json_out,
                csv_out,
                fc_cutoff,
                ..
            }) => {
                assert_eq!(json_out, PathBuf::from("mr.json"));
                assert_eq!(csv_out, Some(PathBuf::from("mr.csv")));
                assert!((fc_cutoff - 1.25).abs() < 1e-9);
            }
            other => panic!("Unexpected parsed command: {other:?}"),
        }
    }

    #[test]
    fn cli_mediation_audit_subcommand_parses_flags() {
        let parsed = Cli::try_parse_from([
            "causal-atlas",
            "mediation-audit",
            "--json-out",
            "med.json",
            "--csv-out",
            "med.csv",
            "--fc-cutoff",
            "1.5",
        ])
        .expect("mediation-audit CLI parses");
        match parsed.command {
            Some(Commands::MediationAudit {
                json_out,
                csv_out,
                fc_cutoff,
                ..
            }) => {
                assert_eq!(json_out, PathBuf::from("med.json"));
                assert_eq!(csv_out, Some(PathBuf::from("med.csv")));
                assert!((fc_cutoff - 1.5).abs() < 1e-9);
            }
            other => panic!("Unexpected parsed command: {other:?}"),
        }
    }

    #[test]
    fn cli_sensitivity_audit_subcommand_parses_flags() {
        let parsed = Cli::try_parse_from([
            "causal-atlas",
            "sensitivity-audit",
            "--json-out",
            "sens.json",
            "--csv-out",
            "sens.csv",
        ])
        .expect("sensitivity-audit CLI parses");
        match parsed.command {
            Some(Commands::SensitivityAudit {
                json_out, csv_out, ..
            }) => {
                assert_eq!(json_out, PathBuf::from("sens.json"));
                assert_eq!(csv_out, Some(PathBuf::from("sens.csv")));
            }
            other => panic!("Unexpected parsed command: {other:?}"),
        }
    }

    #[test]
    fn cli_motif_audit_subcommand_parses_flags() {
        let parsed = Cli::try_parse_from([
            "causal-atlas",
            "motif-audit",
            "--json-out",
            "motifs.json",
            "--csv-out",
            "motifs.csv",
            "--fc-cutoff",
            "1.2",
        ])
        .expect("motif-audit CLI parses");
        match parsed.command {
            Some(Commands::MotifAudit {
                json_out,
                csv_out,
                fc_cutoff,
                ..
            }) => {
                assert_eq!(json_out, PathBuf::from("motifs.json"));
                assert_eq!(csv_out, Some(PathBuf::from("motifs.csv")));
                assert!((fc_cutoff - 1.2).abs() < 1e-9);
            }
            other => panic!("Unexpected parsed command: {other:?}"),
        }
    }
}
