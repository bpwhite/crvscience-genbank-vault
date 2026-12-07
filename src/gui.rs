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

use crate::exporter::{
    build_multifasta_report, compute_set_biophysical_audit, compute_set_codon_usage_audit,
    compute_set_genomic_summary, compute_set_kmer_audit, compute_set_primer_audit, export_region,
    format_set_biophysical_audit_csv, format_set_biophysical_audit_json,
    format_set_codon_audit_csv, format_set_codon_audit_json, format_set_kmer_audit_csv,
    format_set_kmer_audit_json, format_set_primer_audit_csv, format_set_primer_audit_json,
    format_set_summary_csv, format_set_summary_json, wrap_fasta_sequence,
    MultiFastaAlphabetFilter, MultiFastaHeaderStyle, MultiFastaOptions, MultiFastaReport,
    SetBiophysicalAudit, SetCodonUsageAudit, SetKmerAudit, SetPrimerAudit,
};
use crate::models::{
    AnnotationFeature, ChromosomeSummary, ExportFormat, NcbiDataType, OfflineVaultBundle,
    OrthologSyntenyLink, ParsedAccessionEntry, RecordSet, Strand, SyncQueueJob, VaultRecord,
};
use crate::ncbi_client::{NcbiHarvester, NcbiSearchHit};
use crate::parsers::{
    compute_gc_skew_windows, compute_kyte_doolittle_profile, parse_accession_list,
    translate_dna_frame_with_table, GeneticCode,
};
use crate::query_router::route_search_query;
use crate::vault_sqlite::SqliteGenomeVault;
use egui::{
    Align2, Color32, CornerRadius, FontId, Painter, Pos2, Rect, Sense, Stroke, StrokeKind, Vec2,
};
use std::collections::HashSet;
use std::f32::consts::TAU;
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Arc};
use std::time::Duration;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CentralViewMode {
    RecordViewer,
    SetMultiFasta,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum MultiFastaDisplayMode {
    ColorizedCards,
    RawCombined,
}

fn sanitize_set_filename(set_name: Option<&str>) -> String {
    let raw = set_name.unwrap_or("all_cached_records");
    let safe: String = raw
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' })
        .collect();
    let trimmed = safe.trim_matches('_');
    if trimmed.is_empty() {
        "genbank_vault_set.fasta".to_string()
    } else {
        format!("{}_set.fasta", trimmed)
    }
}

fn truncate_preview_on_line(text: &str, max_chars: usize) -> (&str, bool) {
    if text.len() <= max_chars {
        return (text, false);
    }
    let mut split_at = max_chars.min(text.len());
    while split_at > 0 && !text.is_char_boundary(split_at) {
        split_at -= 1;
    }
    let prefix = &text[..split_at];
    if let Some(last_nl) = prefix.rfind('\n') {
        if last_nl > 0 {
            return (&text[..last_nl], true);
        }
    }
    (prefix, true)
}

fn residue_color(ch: char, is_amino_acid: bool) -> Color32 {
    if ch == '\n' || ch.is_whitespace() {
        return Color32::from_rgb(148, 163, 184);
    }
    let u = ch.to_ascii_uppercase();
    if is_amino_acid {
        match u {
            'A' | 'V' | 'L' | 'I' | 'M' | 'P' => Color32::from_rgb(251, 191, 36),
            'F' | 'W' | 'Y' => Color32::from_rgb(192, 132, 252),
            'S' | 'T' | 'N' | 'Q' | 'C' | 'G' => Color32::from_rgb(52, 211, 153),
            'K' | 'R' | 'H' => Color32::from_rgb(56, 189, 248),
            'D' | 'E' => Color32::from_rgb(251, 113, 133),
            _ => Color32::from_rgb(148, 163, 184),
        }
    } else {
        match u {
            'A' => Color32::from_rgb(52, 211, 153),
            'T' | 'U' => Color32::from_rgb(251, 113, 133),
            'G' => Color32::from_rgb(251, 191, 36),
            'C' => Color32::from_rgb(56, 189, 248),
            _ => Color32::from_rgb(148, 163, 184),
        }
    }
}

fn build_colored_sequence_job(seq_text: &str, is_amino_acid: bool) -> egui::text::LayoutJob {
    let mut job = egui::text::LayoutJob::default();
    let mut iter = seq_text.char_indices();
    let Some((mut run_start, first_ch)) = iter.next() else {
        return job;
    };
    let mut run_col = residue_color(first_ch, is_amino_acid);
    let mut char_pos = first_ch.len_utf8();

    for (idx, ch) in iter {
        let col = residue_color(ch, is_amino_acid);
        if col != run_col {
            job.append(
                &seq_text[run_start..idx],
                0.0_f32,
                egui::TextFormat {
                    font_id: FontId::monospace(11.5),
                    color: run_col,
                    ..Default::default()
                },
            );
            run_start = idx;
            run_col = col;
        }
        char_pos = idx + ch.len_utf8();
    }

    job.append(
        &seq_text[run_start..char_pos],
        0.0_f32,
        egui::TextFormat {
            font_id: FontId::monospace(11.5),
            color: run_col,
            ..Default::default()
        },
    );
    job
}

#[derive(Debug, Clone)]
pub enum InspectorTarget {
    Annotation(AnnotationFeature),
    Ortholog(OrthologSyntenyLink),
    Chromosome(ChromosomeSummary),
}

struct ActiveNetworkJob {
    id: u64,
    label: String,
    completed: usize,
    total: usize,
    detail: String,
    cancel_flag: Arc<AtomicBool>,
}

enum WorkerMessage {
    Progress {
        job_id: u64,
        completed: usize,
        total: usize,
        detail: String,
    },
    SearchFinished {
        job_id: u64,
        query: String,
        gate: NcbiDataType,
        target_set_name: String,
        result: Result<Vec<NcbiSearchHit>, String>,
    },
    DownloadToSetFinished {
        job_id: u64,
        set_name: String,
        query_origin: String,
        cached_accessions: Vec<String>,
        downloaded_records: Vec<VaultRecord>,
        failed_entries: Vec<(String, NcbiDataType, String)>,
        cancelled: bool,
    },
    SyncFinished {
        job_id: u64,
        outcomes: Vec<(i64, Option<String>, String, Result<Vec<VaultRecord>, String>)>,
        cancelled: bool,
    },
    LiveRegionFinished {
        job_id: u64,
        accession: String,
        start: u64,
        end: u64,
        strand: Strand,
        result: Result<String, String>,
    },
}

fn infer_genetic_code(rec: &VaultRecord) -> GeneticCode {
    if rec.accession.contains("NC_012920")
        || rec.title.to_ascii_lowercase().contains("mitochondri")
        || rec.annotations.iter().any(|a| {
            a.chromosome.as_deref() == Some("MT")
                || a.qualifiers
                    .iter()
                    .any(|(k, v)| k == "transl_table" && v == "2")
        })
    {
        GeneticCode::VertebrateMitochondrial
    } else {
        GeneticCode::Standard
    }
}

pub struct GenomeVaultApp {
    vault: SqliteGenomeVault,
    harvester: NcbiHarvester,
    offline_mode: bool,
    auto_route_gate: bool,
    active_gate: NcbiDataType,
    search_query: String,
    search_box_focus_requested: bool,
    route_banner: String,
    status_toast: String,

    cached_records: Vec<VaultRecord>,
    sets: Vec<RecordSet>,
    active_set_filter: Option<String>,
    set_rename_input: String,

    // Search hits + uploaded accession list staging & multi-select -> Download to Set
    live_hits: Vec<NcbiSearchHit>,
    selected_accessions: HashSet<String>,
    target_set_name: String,
    show_accession_upload_modal: bool,
    accession_list_text: String,
    accession_file_path: String,
    show_import_bundle_modal: bool,
    import_bundle_path: String,
    show_settings_modal: bool,
    api_key_input: String,

    active_record: Option<VaultRecord>,
    selected_target: Option<InspectorTarget>,

    zoom: f32,
    pan_norm: f32,
    circular_angle_rad: f32,
    genetic_code: GeneticCode,

    export_start: u64,
    export_end: u64,
    export_strand: Strand,
    export_format: ExportFormat,
    export_chr: Option<String>,
    export_preview: String,
    central_view_mode: CentralViewMode,
    multifasta_display_mode: MultiFastaDisplayMode,
    multifasta_options: MultiFastaOptions,
    multifasta_show_full: bool,
    multifasta_export_path: String,
    cached_multifasta: Option<MultiFastaReport>,
    multifasta_dirty: bool,
    pub show_about_window: bool,
    pub show_kmer_audit_modal: bool,
    kmer_audit_k: usize,
    last_kmer_audit: Option<SetKmerAudit>,
    pub show_codon_audit_modal: bool,
    codon_audit_table: GeneticCode,
    last_codon_audit: Option<SetCodonUsageAudit>,
    pub show_biophysical_audit_modal: bool,
    last_biophysical_audit: Option<SetBiophysicalAudit>,
    pub show_primer_audit_modal: bool,
    primer_audit_na_mm: f64,
    last_primer_audit: Option<SetPrimerAudit>,
    pub show_command_palette: bool,
    command_palette_query: String,
    command_palette_selected: usize,
    focus_command_palette: bool,

    active_network_job: Option<ActiveNetworkJob>,
    next_job_id: u64,
    worker_tx: mpsc::Sender<WorkerMessage>,
    worker_rx: mpsc::Receiver<WorkerMessage>,
}

impl GenomeVaultApp {
    pub fn new(vault: SqliteGenomeVault, api_key: Option<String>) -> Self {
        let cached_records = vault.list_records(None).unwrap_or_default();
        let sets = vault.list_sets().unwrap_or_default();
        let initial_rec = cached_records
            .iter()
            .find(|r| r.data_type == NcbiDataType::LinearChromosome)
            .cloned()
            .or_else(|| cached_records.first().cloned());
        let initial_gate = initial_rec
            .as_ref()
            .map(|r| r.data_type)
            .unwrap_or(NcbiDataType::LinearChromosome);
        let initial_code = initial_rec
            .as_ref()
            .map(infer_genetic_code)
            .unwrap_or(GeneticCode::Standard);
        let initial_sel = initial_rec
            .as_ref()
            .and_then(|r| r.annotations.first().cloned())
            .map(InspectorTarget::Annotation);
        let (es, ee) = initial_rec
            .as_ref()
            .and_then(|r| r.annotations.first().map(|a| (a.start, a.end.min(a.start + 600))))
            .unwrap_or((1, 250));
        let harvester = NcbiHarvester::new(api_key);
        let api_key_input = harvester.current_api_key().unwrap_or("").to_string();
        let (worker_tx, worker_rx) = mpsc::channel();

        let mut app = Self {
            vault,
            harvester,
            offline_mode: false,
            auto_route_gate: true,
            active_gate: initial_gate,
            search_query: "homo sapiens COX1".to_string(),
            search_box_focus_requested: false,
            route_banner: "Ready — 5-gate NCBI router, Accession List Importer & Download-to-Set SQLite Vault initialized.".to_string(),
            status_toast: String::new(),
            cached_records,
            sets,
            active_set_filter: None,
            set_rename_input: String::new(),
            live_hits: Vec::new(),
            selected_accessions: HashSet::new(),
            target_set_name: "Homo sapiens COX1".to_string(),
            show_accession_upload_modal: false,
            accession_list_text: "# Paste or load NCBI accessions (one per line, CSV, or whitespace-separated)\nNC_012920.1_COX1\nYP_003024028.1\nNC_012920.1\nNM_000546.6\nNP_000537.3".to_string(),
            accession_file_path: "accessions.txt".to_string(),
            show_import_bundle_modal: false,
            import_bundle_path: "genbank_vault_bundle.json".to_string(),
            show_settings_modal: false,
            api_key_input,
            active_record: initial_rec,
            selected_target: initial_sel,
            zoom: 1.0,
            pan_norm: 0.5,
            circular_angle_rad: -std::f32::consts::FRAC_PI_2,
            genetic_code: initial_code,
            export_start: es,
            export_end: ee,
            export_strand: Strand::Forward,
            export_format: ExportFormat::Fasta,
            export_chr: None,
            export_preview: String::new(),
            central_view_mode: CentralViewMode::RecordViewer,
            multifasta_display_mode: MultiFastaDisplayMode::ColorizedCards,
            multifasta_options: MultiFastaOptions::default(),
            multifasta_show_full: false,
            multifasta_export_path: sanitize_set_filename(None),
            cached_multifasta: None,
            multifasta_dirty: true,
            show_about_window: false,
            show_kmer_audit_modal: false,
            kmer_audit_k: 11,
            last_kmer_audit: None,
            show_codon_audit_modal: false,
            codon_audit_table: GeneticCode::Standard,
            last_codon_audit: None,
            show_biophysical_audit_modal: false,
            last_biophysical_audit: None,
            show_primer_audit_modal: false,
            primer_audit_na_mm: 50.0,
            last_primer_audit: None,
            show_command_palette: false,
            command_palette_query: String::new(),
            command_palette_selected: 0,
            focus_command_palette: false,
            active_network_job: None,
            next_job_id: 0,
            worker_tx,
            worker_rx,
        };
        app.refresh_export_preview();
        app
    }

    fn reload_vault_lists(&mut self) {
        self.cached_records = self.vault.list_records(None).unwrap_or_default();
        self.sets = self.vault.list_sets().unwrap_or_default();
        self.multifasta_dirty = true;
    }

    fn set_active_set_filter(&mut self, filter: Option<String>) {
        self.active_set_filter = filter;
        self.set_rename_input = self.active_set_filter.clone().unwrap_or_default();
        self.multifasta_export_path = sanitize_set_filename(self.active_set_filter.as_deref());
        self.multifasta_dirty = true;
    }

    fn start_network_job(
        &mut self,
        label: impl Into<String>,
        total: usize,
        detail: impl Into<String>,
    ) -> (u64, Arc<AtomicBool>, mpsc::Sender<WorkerMessage>, Option<String>) {
        if let Some(prev) = self.active_network_job.take() {
            prev.cancel_flag.store(true, Ordering::Relaxed);
        }
        self.next_job_id = self.next_job_id.wrapping_add(1).max(1);
        let id = self.next_job_id;
        let cancel_flag = Arc::new(AtomicBool::new(false));
        self.active_network_job = Some(ActiveNetworkJob {
            id,
            label: label.into(),
            completed: 0,
            total: total.max(1),
            detail: detail.into(),
            cancel_flag: cancel_flag.clone(),
        });
        (
            id,
            cancel_flag,
            self.worker_tx.clone(),
            self.harvester.current_api_key().map(str::to_string),
        )
    }

    fn poll_worker_messages(&mut self) {
        while let Ok(msg) = self.worker_rx.try_recv() {
            match msg {
                WorkerMessage::Progress {
                    job_id,
                    completed,
                    total,
                    detail,
                } => {
                    if let Some(active) = self.active_network_job.as_mut() {
                        if active.id == job_id {
                            active.completed = completed;
                            active.total = total.max(1);
                            active.detail = detail;
                        }
                    }
                }
                WorkerMessage::SearchFinished {
                    job_id,
                    query,
                    gate,
                    target_set_name,
                    result,
                } => {
                    let is_current = self
                        .active_network_job
                        .as_ref()
                        .map(|j| j.id == job_id)
                        .unwrap_or(false);
                    let was_cancelled = self
                        .active_network_job
                        .as_ref()
                        .filter(|j| j.id == job_id)
                        .map(|j| j.cancel_flag.load(Ordering::Relaxed))
                        .unwrap_or(false);
                    if is_current {
                        self.active_network_job = None;
                    }
                    if was_cancelled {
                        self.status_toast = format!("Cancelled live NCBI search for '{}'.", query);
                        continue;
                    }
                    match result {
                        Ok(net_hits) => {
                            for nh in net_hits {
                                if !self.live_hits.iter().any(|h| h.accession == nh.accession) {
                                    self.live_hits.push(nh);
                                }
                            }
                            self.status_toast = format!(
                                "Found {} hit(s) for '{}'. Use Select All -> Download to Set '{}'.",
                                self.live_hits.len(),
                                query,
                                target_set_name
                            );
                        }
                        Err(err) => {
                            let _ = self.vault.enqueue_sync_job_for_set(
                                &query,
                                gate,
                                Some(&target_set_name),
                            );
                            self.status_toast = format!(
                                "Live NCBI offline ({}); showing {} cached hit(s) ready for Set '{}'.",
                                err,
                                self.live_hits.len(),
                                target_set_name
                            );
                        }
                    }
                    self.reload_vault_lists();
                }
                WorkerMessage::DownloadToSetFinished {
                    job_id,
                    set_name,
                    query_origin,
                    mut cached_accessions,
                    downloaded_records,
                    failed_entries,
                    cancelled,
                } => {
                    if self
                        .active_network_job
                        .as_ref()
                        .map(|j| j.id == job_id)
                        .unwrap_or(false)
                    {
                        self.active_network_job = None;
                    }
                    let mut ok_n = cached_accessions.len();
                    for rec in downloaded_records {
                        let acc = rec.accession.clone();
                        if self.vault.upsert_record(&rec).is_ok() {
                            if !cached_accessions.contains(&acc) {
                                cached_accessions.push(acc);
                            }
                            ok_n += 1;
                        }
                    }
                    let queued_n = failed_entries.len();
                    for (acc, gate, _) in failed_entries {
                        let _ = self.vault.enqueue_sync_job_for_set(&acc, gate, Some(&set_name));
                    }
                    if !cached_accessions.is_empty() {
                        match self
                            .vault
                            .upsert_set(&set_name, &query_origin, &cached_accessions)
                        {
                            Ok(saved_set) => {
                                self.set_active_set_filter(Some(saved_set.name.clone()));
                                if let Some(first_acc) = saved_set.member_accessions.first() {
                                    if let Ok(Some(rec)) = self.vault.get_record(first_acc) {
                                        self.select_record(rec);
                                    }
                                }
                                let prefix = if cancelled { "Cancelled partial save:" } else { "Saved" };
                                self.status_toast = format!(
                                    "{} {} accession(s) to Set '{}' ({} cached/downloaded, {} queued offline).",
                                    prefix,
                                    saved_set.member_accessions.len(),
                                    saved_set.name,
                                    ok_n,
                                    queued_n
                                );
                            }
                            Err(err) => {
                                self.status_toast = format!("Save to Set failed: {}", err);
                            }
                        }
                    } else if cancelled {
                        self.status_toast = "Download cancelled before saving records.".into();
                    } else {
                        self.status_toast = format!(
                            "0 records downloaded; {} item(s) queued for offline sync.",
                            queued_n
                        );
                    }
                    self.reload_vault_lists();
                }
                WorkerMessage::SyncFinished {
                    job_id,
                    outcomes,
                    cancelled,
                } => {
                    if self
                        .active_network_job
                        .as_ref()
                        .map(|j| j.id == job_id)
                        .unwrap_or(false)
                    {
                        self.active_network_job = None;
                    }
                    let mut ok_n = 0usize;
                    let mut err_n = 0usize;
                    for (sync_id, target_set, query_origin, outcome) in outcomes {
                        match outcome {
                            Ok(recs) => {
                                for rec in &recs {
                                    let _ = self.vault.upsert_record(rec);
                                    if let Some(sname) = &target_set {
                                        let _ = self.vault.upsert_set(
                                            sname,
                                            &query_origin,
                                            &[rec.accession.clone()],
                                        );
                                    }
                                }
                                let _ = self.vault.mark_sync_job_status(sync_id, "synced", None);
                                ok_n += 1;
                            }
                            Err(err) => {
                                let _ =
                                    self.vault
                                        .mark_sync_job_status(sync_id, "error", Some(&err));
                                err_n += 1;
                            }
                        }
                    }
                    self.reload_vault_lists();
                    self.status_toast = if cancelled {
                        format!("Sync cancelled: {} synced, {} pending/failed.", ok_n, err_n)
                    } else {
                        format!("Sync finished: {} synced, {} pending/failed.", ok_n, err_n)
                    };
                }
                WorkerMessage::LiveRegionFinished {
                    job_id,
                    accession,
                    start,
                    end,
                    strand,
                    result,
                } => {
                    if self
                        .active_network_job
                        .as_ref()
                        .map(|j| j.id == job_id)
                        .unwrap_or(false)
                    {
                        self.active_network_job = None;
                    }
                    match result {
                        Ok(seq) => {
                            let wrapped = wrap_fasta_sequence(&seq, 70);
                            self.export_preview = format!(
                                ">{}:{}-{}({}) [Live NCBI EFetch] ({} residues)\n{}\n",
                                accession,
                                start,
                                end,
                                strand.symbol(),
                                seq.len(),
                                wrapped
                            );
                            self.status_toast = format!(
                                "Fetched live NCBI EFetch region {}:{}-{} ({} residues).",
                                accession,
                                start,
                                end,
                                seq.len()
                            );
                        }
                        Err(err) => {
                            self.status_toast = format!("Fetch Live Region failed: {}", err);
                        }
                    }
                }
            }
        }
    }

    fn refresh_multifasta_cache(&mut self) {
        if !self.multifasta_dirty && self.cached_multifasta.is_some() {
            return;
        }
        let (label, records) = if let Some(sname) = &self.active_set_filter {
            (
                sname.clone(),
                self.vault.get_records_in_set(sname).unwrap_or_default(),
            )
        } else {
            ("All Cached Records".to_string(), self.cached_records.clone())
        };
        self.cached_multifasta = Some(build_multifasta_report(
            &label,
            &records,
            &self.multifasta_options,
        ));
        self.multifasta_dirty = false;
    }

    fn write_fasta_to_path(&mut self, label: &str, out_path: &str, entry_count: usize, contents: &str) {
        let trimmed = out_path.trim();
        if trimmed.is_empty() {
            self.status_toast = "Enter a destination .fasta filename before saving.".into();
            return;
        }
        match std::fs::write(trimmed, contents) {
            Ok(()) => {
                self.status_toast = format!(
                    "Saved {} Multi-FASTA ({} record(s), {} bytes) to ./{}",
                    label,
                    entry_count,
                    contents.len(),
                    trimmed
                );
            }
            Err(err) => {
                self.status_toast = format!("Failed saving ./{}: {}", trimmed, err);
            }
        }
    }

    fn select_record(&mut self, rec: VaultRecord) {
        self.active_gate = rec.data_type;
        self.zoom = 1.0;
        self.pan_norm = 0.5;
        self.circular_angle_rad = -std::f32::consts::FRAC_PI_2;
        self.genetic_code = infer_genetic_code(&rec);
        if let Some(first_ann) = rec.annotations.first().cloned() {
            self.export_start = first_ann.start;
            self.export_end = first_ann
                .end
                .min(first_ann.start.saturating_add(1_200))
                .min(rec.length.max(1));
            self.export_chr = first_ann.chromosome.clone();
            self.selected_target = Some(InspectorTarget::Annotation(first_ann));
        } else if let Some(first_chr) = rec.chromosomes.first().cloned() {
            self.export_start = 1;
            self.export_end = first_chr.length_bp.min(1_000);
            self.export_chr = Some(first_chr.name.clone());
            self.selected_target = Some(InspectorTarget::Chromosome(first_chr));
        } else {
            self.export_start = 1;
            self.export_end = rec.length.min(500).max(1);
            self.export_chr = None;
            self.selected_target = None;
        }
        self.active_record = Some(rec);
        self.refresh_export_preview();
    }

    fn stage_accession_list_from_text(&mut self, raw_text: &str, set_hint: Option<String>) {
        let override_gate = if self.auto_route_gate {
            None
        } else {
            Some(self.active_gate)
        };
        let parsed = parse_accession_list(raw_text, override_gate);
        if parsed.is_empty() {
            self.status_toast = "No valid NCBI accessions detected in uploaded list.".into();
            return;
        }
        if let Some(h) = set_hint.filter(|s| !s.trim().is_empty()) {
            self.target_set_name = h;
        }
        self.live_hits.clear();
        self.selected_accessions.clear();
        for item in parsed {
            self.selected_accessions.insert(item.accession.clone());
            let cached = self.vault.get_record(&item.accession).ok().flatten();
            let title = cached
                .as_ref()
                .map(|r| r.title.clone())
                .or(item.label_hint)
                .unwrap_or_else(|| format!("Uploaded {} Accession", item.inferred_gate.label()));
            let org = cached
                .as_ref()
                .map(|r| r.organism.clone())
                .unwrap_or_else(|| "Staged for NCBI Batch Fetch".to_string());
            let len = cached.as_ref().map(|r| r.length).unwrap_or(0);
            self.live_hits.push(NcbiSearchHit {
                uid: item.accession.clone(),
                source_url: format!("https://www.ncbi.nlm.nih.gov/nuccore/{}", item.accession),
                accession: item.accession,
                title,
                organism: org,
                length: len,
                topology_circular: item.inferred_gate.is_circular(),
                gated_type: item.inferred_gate,
            });
        }
        self.status_toast = format!(
            "Staged {} uploaded accession(s) (all selected) -> ready to Download to Set '{}'.",
            self.live_hits.len(),
            self.target_set_name
        );
    }

    fn execute_search(&mut self) {
        let locked = if self.auto_route_gate {
            None
        } else {
            Some(self.active_gate)
        };
        let routed = route_search_query(&self.search_query, locked);
        self.active_gate = routed.effective_gate;
        if !self.search_query.trim().is_empty() {
            self.target_set_name = self.search_query.trim().to_string();
        }
        self.route_banner = format!(
            "[Gate: {}] {} | DB: {}",
            routed.effective_gate.label(),
            routed.explanation,
            routed.esearch_db
        );

        // 1. Local vault search (across all gates when query matches multi-modal gene like COX1, or scoped gate)
        let mut staged_hits: Vec<NcbiSearchHit> = Vec::new();
        let search_filter = if self.auto_route_gate {
            None
        } else {
            Some(self.active_gate)
        };
        if let Ok(local_matches) = self.vault.search_offline(&self.search_query, search_filter) {
            if let Some(best) = local_matches.first().cloned() {
                self.select_record(best);
            }
            for r in local_matches {
                staged_hits.push(NcbiSearchHit {
                    accession: r.accession.clone(),
                    uid: r.accession,
                    title: r.title,
                    organism: r.organism,
                    length: r.length,
                    topology_circular: r.topology_circular,
                    gated_type: r.data_type,
                    source_url: r.source_url,
                });
            }
        }

        // 2. Live NCBI search runs asynchronously off the UI thread so egui never stalls
        self.selected_accessions.clear();
        self.live_hits = staged_hits;
        self.reload_vault_lists();

        if self.offline_mode {
            let _ = self.vault.enqueue_sync_job_for_set(
                &self.search_query,
                self.active_gate,
                Some(&self.target_set_name),
            );
            self.status_toast = format!(
                "Offline Vault: found {} local hit(s) & queued '{}' for Set '{}'.",
                self.live_hits.len(),
                self.search_query,
                self.target_set_name
            );
        } else {
            let query = self.search_query.clone();
            let gate = self.active_gate;
            let target_set = self.target_set_name.clone();
            let local_n = self.live_hits.len();
            let (job_id, _cancel, tx, api_key) = self.start_network_job(
                "NCBI Search",
                1,
                format!("Querying NCBI {} for '{}'...", gate.label(), query),
            );
            self.status_toast = format!(
                "Showing {} cached hit(s); querying live NCBI {} in background...",
                local_n,
                gate.label()
            );
            std::thread::spawn(move || {
                let mut harvester = NcbiHarvester::new(api_key);
                let result = harvester.search_gated(&query, Some(gate), 12);
                let _ = tx.send(WorkerMessage::SearchFinished {
                    job_id,
                    query,
                    gate,
                    target_set_name: target_set,
                    result,
                });
            });
        }
    }

    fn download_selected_to_set(&mut self, select_all_first: bool) {
        if select_all_first {
            for h in &self.live_hits {
                self.selected_accessions.insert(h.accession.clone());
            }
        }
        let chosen: Vec<ParsedAccessionEntry> = self
            .live_hits
            .iter()
            .filter(|h| self.selected_accessions.contains(&h.accession))
            .map(|h| ParsedAccessionEntry {
                accession: h.accession.clone(),
                inferred_gate: h.gated_type,
                label_hint: Some(h.title.clone()),
            })
            .collect();

        if chosen.is_empty() {
            self.status_toast =
                "Select at least one accession (or click Select All) before downloading to a Set."
                    .into();
            return;
        }
        let set_name = if self.target_set_name.trim().is_empty() {
            "Saved NCBI Set".to_string()
        } else {
            self.target_set_name.trim().to_string()
        };

        if self.offline_mode {
            match self.vault.download_entries_to_set(
                &chosen,
                &set_name,
                &self.search_query,
                true,
                &mut self.harvester,
            ) {
                Ok((saved_set, ok_n, queued_n)) => {
                    self.set_active_set_filter(Some(saved_set.name.clone()));
                    self.reload_vault_lists();
                    if let Some(first_acc) = saved_set.member_accessions.first() {
                        if let Ok(Some(rec)) = self.vault.get_record(first_acc) {
                            self.select_record(rec);
                        }
                    }
                    self.status_toast = format!(
                        "Saved {} accession(s) to Set '{}' ({} cached, {} queued offline).",
                        saved_set.member_accessions.len(),
                        saved_set.name,
                        ok_n,
                        queued_n
                    );
                }
                Err(err) => {
                    self.status_toast = format!("Download to Set failed: {}", err);
                }
            }
            return;
        }

        let mut cached_accessions = Vec::new();
        let mut to_fetch = Vec::new();
        for entry in chosen {
            if let Ok(Some(existing)) = self.vault.get_record(&entry.accession) {
                cached_accessions.push(existing.accession);
            } else {
                to_fetch.push(entry);
            }
        }

        if to_fetch.is_empty() {
            match self
                .vault
                .upsert_set(&set_name, &self.search_query, &cached_accessions)
            {
                Ok(saved_set) => {
                    self.set_active_set_filter(Some(saved_set.name.clone()));
                    self.reload_vault_lists();
                    if let Some(first_acc) = saved_set.member_accessions.first() {
                        if let Ok(Some(rec)) = self.vault.get_record(first_acc) {
                            self.select_record(rec);
                        }
                    }
                    self.status_toast = format!(
                        "Saved {} locally cached accession(s) into Set '{}'.",
                        saved_set.member_accessions.len(),
                        saved_set.name
                    );
                }
                Err(err) => {
                    self.status_toast = format!("Save to Set failed: {}", err);
                }
            }
            return;
        }

        let total = to_fetch.len();
        let query_origin = self.search_query.clone();
        let (job_id, cancel_flag, tx, api_key) = self.start_network_job(
            format!("Fetch -> {}", set_name),
            total,
            format!("Downloading {} uncached accession(s)...", total),
        );
        self.status_toast = format!(
            "Downloading {} accession(s) for Set '{}' in background...",
            total, set_name
        );

        std::thread::spawn(move || {
            let mut harvester = NcbiHarvester::new(api_key);
            let mut downloaded_records = Vec::new();
            let mut failed_entries = Vec::new();
            let mut cancelled = false;

            for (idx, entry) in to_fetch.into_iter().enumerate() {
                if cancel_flag.load(Ordering::Relaxed) {
                    cancelled = true;
                    break;
                }
                let _ = tx.send(WorkerMessage::Progress {
                    job_id,
                    completed: idx,
                    total,
                    detail: format!("Fetching {} ({}/{})", entry.accession, idx + 1, total),
                });
                match harvester.download_gated_record(&entry.accession, entry.inferred_gate, None)
                {
                    Ok(rec) => downloaded_records.push(rec),
                    Err(err) => failed_entries.push((entry.accession, entry.inferred_gate, err)),
                }
            }
            let _ = tx.send(WorkerMessage::DownloadToSetFinished {
                job_id,
                set_name,
                query_origin,
                cached_accessions,
                downloaded_records,
                failed_entries,
                cancelled,
            });
        });
    }

    fn trigger_sync_queue_async(&mut self) {
        if self.offline_mode {
            self.status_toast = "Disable Offline Vault Mode to run live NCBI queue sync.".into();
            return;
        }
        let pending: Vec<SyncQueueJob> = self
            .vault
            .list_sync_jobs()
            .unwrap_or_default()
            .into_iter()
            .filter(|j| j.status == "queued" || j.status == "error")
            .collect();
        if pending.is_empty() {
            self.status_toast = "Sync queue is already empty (0 pending jobs).".into();
            return;
        }

        let total = pending.len();
        let (job_id, cancel_flag, tx, api_key) = self.start_network_job(
            "NCBI Sync Queue",
            total,
            format!("Syncing {} queued job(s)...", total),
        );
        self.status_toast = format!("Running {} queued sync job(s) in background...", total);

        std::thread::spawn(move || {
            let mut harvester = NcbiHarvester::new(api_key);
            let mut outcomes = Vec::with_capacity(pending.len());
            let mut cancelled = false;

            for (idx, job) in pending.into_iter().enumerate() {
                if cancel_flag.load(Ordering::Relaxed) {
                    cancelled = true;
                    break;
                }
                let _ = tx.send(WorkerMessage::Progress {
                    job_id,
                    completed: idx,
                    total,
                    detail: format!(
                        "Syncing {} ({}/{})",
                        job.query_or_accession,
                        idx + 1,
                        total
                    ),
                });
                let outcome = if job.query_or_accession.contains(' ') {
                    harvester
                        .search_gated(&job.query_or_accession, Some(job.gated_type), 5)
                        .and_then(|hits| {
                            let first = hits
                                .first()
                                .ok_or_else(|| "No matching NCBI hits found.".to_string())?;
                            harvester
                                .download_gated_record(&first.accession, job.gated_type, None)
                                .map(|r| vec![r])
                        })
                } else {
                    harvester
                        .download_gated_record(&job.query_or_accession, job.gated_type, None)
                        .map(|r| vec![r])
                };
                outcomes.push((job.id, job.target_set, job.query_or_accession, outcome));
            }
            let _ = tx.send(WorkerMessage::SyncFinished {
                job_id,
                outcomes,
                cancelled,
            });
        });
    }

    fn trigger_fetch_live_region_async(&mut self) {
        if self.offline_mode {
            self.status_toast =
                "Disable Offline Vault Mode to fetch live EFetch regions from NCBI.".into();
            return;
        }
        let Some(rec) = self.active_record.as_ref() else {
            self.status_toast = "Select a record before fetching a live EFetch region.".into();
            return;
        };
        let accession = rec.accession.clone();
        let is_protein = rec.data_type.is_amino_acid();
        let start = self.export_start.max(1);
        let end = self.export_end.max(start);
        let strand = self.export_strand;
        let reverse = strand == Strand::Reverse && !is_protein;

        let (job_id, _cancel_flag, tx, api_key) = self.start_network_job(
            "EFetch Live Region",
            1,
            format!("Fetching {}:{}-{}...", accession, start, end),
        );
        self.status_toast = format!(
            "Fetching live NCBI region {}:{}-{} in background...",
            accession, start, end
        );

        std::thread::spawn(move || {
            let mut harvester = NcbiHarvester::new(api_key);
            let result = harvester.fetch_live_region_fasta(&accession, is_protein, start, end, reverse);
            let _ = tx.send(WorkerMessage::LiveRegionFinished {
                job_id,
                accession,
                start,
                end,
                strand,
                result,
            });
        });
    }

    fn refresh_export_preview(&mut self) {
        if let Some(rec) = &self.active_record {
            match export_region(
                rec,
                self.export_chr.clone(),
                self.export_start,
                self.export_end,
                self.export_strand,
                self.export_format,
            ) {
                Ok(slice) => self.export_preview = slice.payload,
                Err(err) => self.export_preview = format!("// Region export error: {}", err),
            }
        }
    }

    fn visible_bp_window(&self, total_len: u64) -> (u64, u64) {
        let total_f = (total_len.max(1)) as f64;
        let span = (total_f / (self.zoom.max(1.0) as f64)).max(25.0).min(total_f);
        let center = (self.pan_norm.clamp(0.0, 1.0) as f64) * total_f;
        let half = span * 0.5;
        let mut s = (center - half).round() as i64;
        let mut e = (center + half).round() as i64;
        if s < 1 {
            e += 1 - s;
            s = 1;
        }
        if e > total_len as i64 {
            s -= e - (total_len as i64);
            e = total_len as i64;
        }
        s = s.max(1);
        (s as u64, e as u64)
    }
}

impl eframe::App for GenomeVaultApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        self.ui_step(ctx);
    }
}

impl GenomeVaultApp {
    pub fn ui_step(&mut self, ctx: &egui::Context) {
        self.poll_worker_messages();
        if self.active_network_job.is_some() {
            ctx.request_repaint_after(Duration::from_millis(80));
        }

        let any_modal = self.show_accession_upload_modal
            || self.show_import_bundle_modal
            || self.show_settings_modal
            || self.show_kmer_audit_modal
            || self.show_codon_audit_modal
            || self.show_biophysical_audit_modal
            || self.show_primer_audit_modal
            || self.show_about_window
            || self.show_command_palette;
        let wants_kb = ctx.wants_keyboard_input();

        let ctrl_k = ctx.input(|i| {
            (i.modifiers.ctrl || i.modifiers.command || i.modifiers.mac_cmd)
                && i.key_pressed(egui::Key::K)
        });
        if ctrl_k {
            self.show_command_palette = !self.show_command_palette;
            if self.show_command_palette {
                self.command_palette_query.clear();
                self.command_palette_selected = 0;
                self.focus_command_palette = true;
            }
        } else if self.show_command_palette {
            let (esc, up, down, enter) = ctx.input(|i| {
                (
                    i.key_pressed(egui::Key::Escape),
                    i.key_pressed(egui::Key::ArrowUp),
                    i.key_pressed(egui::Key::ArrowDown),
                    i.key_pressed(egui::Key::Enter),
                )
            });
            let matches = self.filtered_palette_items();
            if esc {
                self.show_command_palette = false;
            } else if !matches.is_empty() {
                if self.command_palette_selected >= matches.len() {
                    self.command_palette_selected = 0;
                }
                if up {
                    self.command_palette_selected = self
                        .command_palette_selected
                        .checked_sub(1)
                        .unwrap_or(matches.len() - 1);
                } else if down {
                    self.command_palette_selected =
                        (self.command_palette_selected + 1) % matches.len();
                } else if enter {
                    let action = matches[self.command_palette_selected].action.clone();
                    self.show_command_palette = false;
                    self.execute_palette_action(action);
                }
            }
        } else {
            ctx.input(|i| {
            if i.key_pressed(egui::Key::F1) {
                self.show_about_window = !self.show_about_window;
            }
            if i.key_pressed(egui::Key::Escape) {
                self.show_about_window = false;
                self.show_import_bundle_modal = false;
                self.show_settings_modal = false;
                self.show_kmer_audit_modal = false;
                self.show_codon_audit_modal = false;
                self.show_biophysical_audit_modal = false;
                self.show_primer_audit_modal = false;
            }
            if !any_modal && i.modifiers.command && i.key_pressed(egui::Key::F) {
                self.search_box_focus_requested = true;
            }
            if !wants_kb && !any_modal {
                let gate_idx = if i.key_pressed(egui::Key::Num1) {
                    Some(0)
                } else if i.key_pressed(egui::Key::Num2) {
                    Some(1)
                } else if i.key_pressed(egui::Key::Num3) {
                    Some(2)
                } else if i.key_pressed(egui::Key::Num4) {
                    Some(3)
                } else if i.key_pressed(egui::Key::Num5) {
                    Some(4)
                } else {
                    None
                };
                if let Some(idx) = gate_idx {
                    let gate = NcbiDataType::ALL[idx];
                    self.active_gate = gate;
                    self.central_view_mode = CentralViewMode::RecordViewer;
                    if let Some(rec) = self
                        .cached_records
                        .iter()
                        .find(|r| r.data_type == gate)
                        .cloned()
                    {
                        self.select_record(rec);
                    }
                }
                if i.key_pressed(egui::Key::M) {
                    self.central_view_mode = match self.central_view_mode {
                        CentralViewMode::RecordViewer => {
                            self.multifasta_dirty = true;
                            CentralViewMode::SetMultiFasta
                        }
                        CentralViewMode::SetMultiFasta => CentralViewMode::RecordViewer,
                    };
                }
                if i.key_pressed(egui::Key::Plus) || i.key_pressed(egui::Key::Equals) {
                    self.zoom = (self.zoom * 1.45).min(250.0);
                }
                if i.key_pressed(egui::Key::Minus) {
                    self.zoom = (self.zoom / 1.45).max(1.0);
                }
                if i.key_pressed(egui::Key::Num0) {
                    self.zoom = 1.0;
                    self.pan_norm = 0.5;
                    self.circular_angle_rad = -std::f32::consts::FRAC_PI_2;
                }
            }
        });
        }

        let mut visuals = egui::Visuals::dark();
        visuals.panel_fill = Color32::from_rgb(13, 18, 26);
        visuals.window_fill = Color32::from_rgb(18, 24, 35);
        ctx.set_visuals(visuals);

        // Optional Modal: Upload / Paste NCBI Accession List
        if self.show_accession_upload_modal {
            let mut open = self.show_accession_upload_modal;
            egui::Window::new("Upload / Paste NCBI Accession List")
                .open(&mut open)
                .default_width(500.0)
                .show(ctx, |ui| {
                    ui.label("Load a .txt / .csv / .tsv file from disk or paste accessions below (comments with '#' ignored):");
                    ui.horizontal(|ui| {
                        ui.label("File path:");
                        ui.text_edit_singleline(&mut self.accession_file_path);
                        if ui.button("Read File").clicked() {
                            match std::fs::read_to_string(&self.accession_file_path) {
                                Ok(contents) => {
                                    self.accession_list_text = contents;
                                    let stem = PathBuf::from(&self.accession_file_path)
                                        .file_stem()
                                        .and_then(|s| s.to_str())
                                        .unwrap_or("Uploaded Accession Set")
                                        .to_string();
                                    self.target_set_name = stem;
                                }
                                Err(e) => {
                                    self.status_toast = format!("Could not read {}: {}", self.accession_file_path, e);
                                }
                            }
                        }
                    });
                    ui.add_space(4.0);
                    ui.horizontal(|ui| {
                        ui.label("Target Set Name:");
                        ui.text_edit_singleline(&mut self.target_set_name);
                    });
                    ui.add(
                        egui::TextEdit::multiline(&mut self.accession_list_text)
                            .font(egui::TextStyle::Monospace)
                            .desired_rows(8)
                            .desired_width(f32::INFINITY),
                    );
                    ui.horizontal(|ui| {
                        if ui.button("Stage Accessions (Select All)").clicked() {
                            let txt = self.accession_list_text.clone();
                            let set_n = self.target_set_name.clone();
                            self.stage_accession_list_from_text(&txt, Some(set_n));
                            self.show_accession_upload_modal = false;
                        }
                        if ui.button("Stage & Download Directly to Set").clicked() {
                            let txt = self.accession_list_text.clone();
                            let set_n = self.target_set_name.clone();
                            self.stage_accession_list_from_text(&txt, Some(set_n));
                            self.download_selected_to_set(true);
                            self.show_accession_upload_modal = false;
                        }
                    });
                });
            if !open {
                self.show_accession_upload_modal = false;
            }
        }

        if self.show_import_bundle_modal {
            let mut open = self.show_import_bundle_modal;
            egui::Window::new("Import Portable Vault JSON Bundle")
                .open(&mut open)
                .default_width(460.0)
                .show(ctx, |ui| {
                    ui.label("Import an OfflineVaultBundle JSON file exported by GenBankVault into SQLite:");
                    ui.horizontal(|ui| {
                        ui.label("Bundle file:");
                        ui.text_edit_singleline(&mut self.import_bundle_path);
                    });
                    ui.add_space(6.0);
                    ui.horizontal(|ui| {
                        if ui.button("Import JSON Bundle").clicked() {
                            match std::fs::read_to_string(&self.import_bundle_path) {
                                Ok(raw) => match serde_json::from_str::<OfflineVaultBundle>(&raw) {
                                    Ok(bundle) => match self.vault.import_bundle(&bundle) {
                                        Ok(n) => {
                                            self.reload_vault_lists();
                                            self.status_toast = format!(
                                                "Imported {} record(s) and {} Set(s) from {}.",
                                                n,
                                                bundle.sets.len(),
                                                self.import_bundle_path
                                            );
                                            self.show_import_bundle_modal = false;
                                        }
                                        Err(e) => {
                                            self.status_toast = format!("Vault import error: {}", e);
                                        }
                                    },
                                    Err(e) => {
                                        self.status_toast = format!(
                                            "Invalid OfflineVaultBundle JSON ({}): {}",
                                            self.import_bundle_path, e
                                        );
                                    }
                                },
                                Err(e) => {
                                    self.status_toast = format!(
                                        "Failed reading bundle {}: {}",
                                        self.import_bundle_path, e
                                    );
                                }
                            }
                        }
                        if ui.button("Cancel").clicked() {
                            self.show_import_bundle_modal = false;
                        }
                    });
                });
            if !open {
                self.show_import_bundle_modal = false;
            }
        }

        if self.show_settings_modal {
            let mut open = self.show_settings_modal;
            egui::Window::new("NCBI Entrez / Datasets v2 Settings")
                .open(&mut open)
                .default_width(440.0)
                .show(ctx, |ui| {
                    ui.label("Configure runtime NCBI_API_KEY (increases Entrez limit from 3 req/s to 10 req/s):");
                    ui.horizontal(|ui| {
                        ui.label("NCBI_API_KEY:");
                        ui.add(
                            egui::TextEdit::singleline(&mut self.api_key_input)
                                .password(true)
                                .desired_width(260.0)
                                .hint_text("Paste NCBI API key..."),
                        );
                    });
                    ui.label(
                        egui::RichText::new(format!(
                            "Active rate ceiling: {} req/s ({})",
                            self.harvester.rate_limit_rps(),
                            if self.harvester.has_api_key() {
                                "API key active"
                            } else {
                                "anonymous Entrez default"
                            }
                        ))
                        .small()
                        .color(Color32::from_rgb(125, 211, 252)),
                    );
                    ui.add_space(6.0);
                    ui.horizontal(|ui| {
                        if ui.button("Apply Key").clicked() {
                            self.harvester.set_api_key(Some(self.api_key_input.clone()));
                            self.status_toast = format!(
                                "Updated NCBI_API_KEY (rate limit: {} req/s).",
                                self.harvester.rate_limit_rps()
                            );
                            self.show_settings_modal = false;
                        }
                        if ui.button("Clear Key").clicked() {
                            self.api_key_input.clear();
                            self.harvester.set_api_key(None);
                            self.status_toast =
                                "Cleared NCBI_API_KEY (reverted to 3 req/s rate limit).".into();
                        }
                        if ui.button("Close").clicked() {
                            self.show_settings_modal = false;
                        }
                    });
                });
            if !open {
                self.show_settings_modal = false;
            }
        }

        egui::TopBottomPanel::top("top_search_and_gates").show(ctx, |ui| {
            ui.add_space(4.0);
            ui.horizontal_wrapped(|ui| {
                ui.heading(
                    egui::RichText::new("GenBankVault v1.1")
                        .color(Color32::from_rgb(94, 234, 212))
                        .strong(),
                );
                ui.separator();
                ui.checkbox(&mut self.offline_mode, "Offline Vault Mode")
                    .on_hover_text("Skip live NCBI HTTP requests; stage searches locally and enqueue sync jobs.");
                ui.checkbox(&mut self.auto_route_gate, "Auto-Route Gate")
                    .on_hover_text("Infer the 5-type NCBI biological gate automatically from query terms or accessions.");

                if ui
                    .button("Upload Accession List")
                    .on_hover_text("Stage and batch-download an accession list (.txt/.csv/.tsv) into a named Set.")
                    .clicked()
                {
                    self.show_accession_upload_modal = true;
                }

                if ui
                    .button("Sync Queue Now")
                    .on_hover_text("Process queued offline NCBI fetch jobs asynchronously on a background worker thread.")
                    .clicked()
                {
                    self.trigger_sync_queue_async();
                }
                if ui
                    .button("Export Vault JSON")
                    .on_hover_text("Write all cached records, Sets, and slices to ./genbank_vault_bundle.json.")
                    .clicked()
                {
                    let active_acc = self.active_record.as_ref().map(|r| r.accession.clone());
                    if let Ok(bundle) = self.vault.export_bundle(
                        self.active_gate,
                        active_acc,
                        self.active_set_filter.clone(),
                    ) {
                        if let Ok(json_text) = serde_json::to_string_pretty(&bundle) {
                            let out_path = PathBuf::from("genbank_vault_bundle.json");
                            if std::fs::write(&out_path, json_text).is_ok() {
                                self.status_toast =
                                    "Saved portable bundle to ./genbank_vault_bundle.json".into();
                            }
                        }
                    }
                }
                if ui
                    .button("Import Vault JSON")
                    .on_hover_text("Import records and Sets from a portable OfflineVaultBundle JSON file.")
                    .clicked()
                {
                    self.show_import_bundle_modal = true;
                }
                if ui
                    .button("API Key")
                    .on_hover_text("Set runtime NCBI_API_KEY (raises rate limit to 10 req/s).")
                    .clicked()
                {
                    self.show_settings_modal = true;
                }
                ui.separator();
                if ui
                    .button("About")
                    .on_hover_text("Open version, license, citations & hotkeys (F1).")
                    .clicked()
                {
                    self.show_about_window = !self.show_about_window;
                }
            });

            ui.add_space(4.0);
            ui.horizontal(|ui| {
                let edit = egui::TextEdit::singleline(&mut self.search_query)
                    .desired_width(380.0)
                    .hint_text("Search NCBI (Ctrl+F) e.g. homo sapiens COX1, primates chr 1 orthologs...");
                let resp = ui.add(edit);
                if self.search_box_focus_requested {
                    resp.request_focus();
                    self.search_box_focus_requested = false;
                }
                if (resp.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter)))
                    || ui
                        .button("Search & Stage")
                        .on_hover_text("Search offline SQLite vault immediately and query live NCBI asynchronously.")
                        .clicked()
                {
                    self.execute_search();
                }

                ui.label("Presets:");
                for preset in [
                    "homo sapiens COX1",
                    "primates chromosome 1 human orthologs",
                    "archaea genomes",
                    "human genome map",
                    "NM_000546.6 TP53 mRNA",
                    "NP_000537.3 p53 protein",
                ] {
                    if ui.small_button(preset).clicked() {
                        self.search_query = preset.to_string();
                        self.execute_search();
                    }
                }
            });

            ui.add_space(4.0);
            ui.horizontal_wrapped(|ui| {
                ui.label(egui::RichText::new("Gated Modality:").strong());
                for (idx, gate) in NcbiDataType::ALL.iter().copied().enumerate() {
                    let selected = self.active_gate == gate;
                    let fill = if selected {
                        Color32::from_rgb(15, 118, 110)
                    } else {
                        Color32::from_rgb(30, 41, 59)
                    };
                    let btn = egui::Button::new(
                        egui::RichText::new(gate.label()).color(Color32::WHITE),
                    )
                    .fill(fill)
                    .corner_radius(CornerRadius::same(6));
                    if ui
                        .add(btn)
                        .on_hover_text(format!(
                            "{} [Shortcut: {}] — NCBI DB: {}",
                            gate.viewer_name(),
                            idx + 1,
                            gate.primary_ncbi_db()
                        ))
                        .clicked()
                    {
                        self.active_gate = gate;
                        if let Some(rec) = self
                            .cached_records
                            .iter()
                            .find(|r| r.data_type == gate)
                            .cloned()
                        {
                            self.select_record(rec);
                        }
                    }
                }
            });
            ui.label(
                egui::RichText::new(&self.route_banner)
                    .small()
                    .color(Color32::from_rgb(125, 211, 252)),
            );
            if let Some(job) = &self.active_network_job {
                let frac = (job.completed as f32 / job.total.max(1) as f32).clamp(0.0, 1.0);
                ui.horizontal(|ui| {
                    ui.spinner();
                    ui.label(
                        egui::RichText::new(format!("[{}]", job.label))
                            .small()
                            .strong()
                            .color(Color32::from_rgb(94, 234, 212)),
                    );
                    ui.add(
                        egui::ProgressBar::new(frac)
                            .desired_width(220.0)
                            .text(format!("{}/{} — {}", job.completed, job.total, job.detail)),
                    );
                    if ui.small_button("Cancel").clicked() {
                        job.cancel_flag.store(true, Ordering::Relaxed);
                        self.status_toast = format!("Cancelling {}...", job.label);
                    }
                });
            }
            if !self.status_toast.is_empty() {
                ui.label(
                    egui::RichText::new(&self.status_toast)
                        .small()
                        .color(Color32::from_rgb(253, 224, 71)),
                );
            }
            ui.add_space(2.0);
        });

        egui::TopBottomPanel::bottom("copyright_footer").show(ctx, |ui| {
            ui.add_space(2.0);
            ui.horizontal(|ui| {
                ui.small("Copyright CRV Science Network  |  GPL-3.0-or-later  |  GenBankVault v1.1.0");
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui.small_button("About GenBankVault").clicked() {
                        self.show_about_window = true;
                    }
                });
            });
            ui.add_space(2.0);
        });

        // Left Sidebar: Saved Sets + Offline Vault + Multi-Select Staged Hits -> Download to Set
        egui::SidePanel::left("offline_vault_sidebar")
            .default_width(310.0)
            .show(ctx, |ui| {
                ui.heading("Saved Sets & Offline Vault");
                ui.horizontal_wrapped(|ui| {
                    let all_active = self.active_set_filter.is_none();
                    if ui
                        .selectable_label(all_active, format!("All ({})", self.cached_records.len()))
                        .clicked()
                    {
                        self.set_active_set_filter(None);
                    }
                    for s in &self.sets.clone() {
                        let active = self.active_set_filter.as_deref() == Some(s.name.as_str());
                        if ui
                            .selectable_label(
                                active,
                                format!("{} ({})", s.name, s.member_accessions.len()),
                            )
                            .clicked()
                        {
                            self.set_active_set_filter(Some(s.name.clone()));
                        }
                    }
                });

                ui.horizontal(|ui| {
                    if ui
                        .small_button("Multi-FASTA View")
                        .on_hover_text("Toggle Set Multi-FASTA builder & QA inspector [Shortcut: M]")
                        .clicked()
                    {
                        self.central_view_mode = CentralViewMode::SetMultiFasta;
                        self.multifasta_dirty = true;
                    }
                    if let Some(set_name) = self.active_set_filter.clone() {
                        if ui.small_button("Export .fasta").clicked() {
                            match self
                                .vault
                                .build_set_multifasta_report(&set_name, &self.multifasta_options)
                            {
                                Ok(report) => {
                                    let fname = sanitize_set_filename(Some(&set_name));
                                    self.write_fasta_to_path(
                                        &set_name,
                                        &fname,
                                        report.entries.len(),
                                        &report.combined_fasta,
                                    );
                                }
                                Err(e) => self.status_toast = e,
                            }
                        }
                    }
                });

                if let Some(active_set) = self.active_set_filter.clone() {
                    ui.horizontal(|ui| {
                        ui.add(
                            egui::TextEdit::singleline(&mut self.set_rename_input)
                                .desired_width(135.0)
                                .hint_text("Rename Set..."),
                        );
                        if ui
                            .small_button("Rename")
                            .on_hover_text("Rename the active SQLite Set")
                            .clicked()
                        {
                            let new_name = self.set_rename_input.clone();
                            match self.vault.rename_set(&active_set, &new_name) {
                                Ok(renamed) => {
                                    self.set_active_set_filter(Some(renamed.name.clone()));
                                    self.reload_vault_lists();
                                    self.status_toast = format!(
                                        "Renamed Set '{}' -> '{}'.",
                                        active_set, renamed.name
                                    );
                                }
                                Err(e) => self.status_toast = e,
                            }
                        }
                        if ui
                            .small_button("Delete Set")
                            .on_hover_text("Delete the Set container from SQLite (records remain in All)")
                            .clicked()
                        {
                            match self.vault.delete_set(&active_set) {
                                Ok(n) => {
                                    self.set_active_set_filter(None);
                                    self.reload_vault_lists();
                                    self.status_toast =
                                        format!("Deleted Set '{}' ({} row(s)).", active_set, n);
                                }
                                Err(e) => self.status_toast = e,
                            }
                        }
                    });
                }

                ui.separator();
                let visible_vault_records: Vec<VaultRecord> = if let Some(sname) = &self.active_set_filter {
                    self.vault.get_records_in_set(sname).unwrap_or_default()
                } else {
                    self.cached_records.clone()
                };

                let mut clicked_rec: Option<VaultRecord> = None;
                let mut remove_from_set_acc: Option<String> = None;
                let mut delete_record_acc: Option<String> = None;
                egui::ScrollArea::vertical()
                    .id_salt("vault_records_scroll")
                    .max_height(215.0)
                    .show(ui, |ui| {
                        for rec in &visible_vault_records {
                            let is_active = self
                                .active_record
                                .as_ref()
                                .map(|a| a.accession == rec.accession)
                                .unwrap_or(false);
                            let card_fill = if is_active {
                                Color32::from_rgb(22, 52, 71)
                            } else {
                                Color32::from_rgb(21, 29, 42)
                            };
                            egui::Frame::NONE
                                .fill(card_fill)
                                .corner_radius(CornerRadius::same(6))
                                .inner_margin(6.0)
                                .show(ui, |ui| {
                                    ui.horizontal(|ui| {
                                        ui.strong(&rec.accession);
                                        ui.label(
                                            egui::RichText::new(rec.data_type.label())
                                                .small()
                                                .color(Color32::from_rgb(94, 234, 212)),
                                        );
                                        if ui.small_button("View").clicked() {
                                            clicked_rec = Some(rec.clone());
                                        }
                                        if self.active_set_filter.is_some()
                                            && ui
                                                .small_button("-Set")
                                                .on_hover_text("Remove record from the active Set")
                                                .clicked()
                                        {
                                            remove_from_set_acc = Some(rec.accession.clone());
                                        }
                                        if ui
                                            .small_button("Del")
                                            .on_hover_text("Delete record from local SQLite vault")
                                            .clicked()
                                        {
                                            delete_record_acc = Some(rec.accession.clone());
                                        }
                                    });
                                    ui.label(egui::RichText::new(&rec.organism).small());
                                });
                            ui.add_space(3.0);
                        }
                    });
                if let Some(r) = clicked_rec {
                    self.central_view_mode = CentralViewMode::RecordViewer;
                    self.select_record(r);
                }
                if let (Some(sname), Some(acc)) = (self.active_set_filter.clone(), remove_from_set_acc) {
                    match self.vault.remove_member_from_set(&sname, &acc) {
                        Ok(_) => {
                            self.reload_vault_lists();
                            self.status_toast = format!("Removed {} from Set '{}'.", acc, sname);
                        }
                        Err(e) => self.status_toast = e,
                    }
                }
                if let Some(acc) = delete_record_acc {
                    match self.vault.delete_record(&acc) {
                        Ok(_) => {
                            if self
                                .active_record
                                .as_ref()
                                .map(|r| r.accession == acc)
                                .unwrap_or(false)
                            {
                                self.active_record = None;
                                self.selected_target = None;
                                self.export_preview.clear();
                            }
                            self.reload_vault_lists();
                            self.status_toast = format!("Deleted {} from local SQLite vault.", acc);
                        }
                        Err(e) => self.status_toast = e,
                    }
                }

                ui.separator();
                ui.heading("Search / Uploaded Hits -> Set");
                ui.horizontal(|ui| {
                    if ui.small_button("Select All").clicked() {
                        for h in &self.live_hits {
                            self.selected_accessions.insert(h.accession.clone());
                        }
                    }
                    if ui.small_button("Clear").clicked() {
                        self.selected_accessions.clear();
                    }
                    ui.label(
                        egui::RichText::new(format!(
                            "{}/{} selected",
                            self.selected_accessions.len(),
                            self.live_hits.len()
                        ))
                        .small()
                        .color(Color32::from_rgb(125, 211, 252)),
                    );
                });

                ui.horizontal(|ui| {
                    ui.label("Set:");
                    ui.text_edit_singleline(&mut self.target_set_name);
                });
                ui.horizontal(|ui| {
                    if ui.button("Download Selected to Set").clicked() {
                        self.download_selected_to_set(false);
                    }
                    if ui.small_button("All -> Set").clicked() {
                        self.download_selected_to_set(true);
                    }
                });

                egui::ScrollArea::vertical()
                    .id_salt("staged_hits_scroll")
                    .show(ui, |ui| {
                        if self.live_hits.is_empty() {
                            ui.label(
                                egui::RichText::new(
                                    "Search (e.g. 'homo sapiens COX1') or click 'Upload Accession List' to stage multi-select downloads.",
                                )
                                .small()
                                .color(Color32::GRAY),
                            );
                        }
                        for hit in &self.live_hits {
                            let mut checked = self.selected_accessions.contains(&hit.accession);
                            egui::Frame::NONE
                                .fill(Color32::from_rgb(24, 33, 48))
                                .corner_radius(CornerRadius::same(6))
                                .inner_margin(6.0)
                                .show(ui, |ui| {
                                    ui.horizontal(|ui| {
                                        if ui.checkbox(&mut checked, "").changed() {
                                            if checked {
                                                self.selected_accessions.insert(hit.accession.clone());
                                            } else {
                                                self.selected_accessions.remove(&hit.accession);
                                            }
                                        }
                                        ui.strong(&hit.accession);
                                        ui.label(
                                            egui::RichText::new(hit.gated_type.label())
                                                .small()
                                                .color(Color32::from_rgb(94, 234, 212)),
                                        );
                                    });
                                    ui.label(egui::RichText::new(&hit.title).small());
                                });
                            ui.add_space(4.0);
                        }
                    });
            });

        // Right Panel: Annotation Inspector & Region Sequence Exporter
        egui::SidePanel::right("annotation_and_exporter_panel")
            .default_width(330.0)
            .show(ctx, |ui| {
                ui.heading("Annotation & Locus Inspector");
                if let Some(target) = &self.selected_target {
                    egui::Frame::NONE
                        .fill(Color32::from_rgb(22, 31, 46))
                        .corner_radius(CornerRadius::same(8))
                        .inner_margin(10.0)
                        .show(ui, |ui| match target {
                            InspectorTarget::Annotation(ann) => {
                                ui.strong(format!("{} ({})", ann.symbol, ann.feature_type));
                                ui.label(&ann.product);
                                ui.label(
                                    egui::RichText::new(format!(
                                        "Coordinates: {}..{} ({})",
                                        ann.start,
                                        ann.end,
                                        ann.strand.symbol()
                                    ))
                                    .color(Color32::from_rgb(94, 234, 212)),
                                );
                                if let Some(lt) = &ann.locus_tag {
                                    ui.label(format!("Locus Tag: {}", lt));
                                }
                                if let Some(cb) = &ann.cytoband {
                                    ui.label(format!("Cytogenetic Band: {}", cb));
                                }
                                if !ann.note.is_empty() {
                                    ui.label(egui::RichText::new(&ann.note).small().color(Color32::LIGHT_GRAY));
                                }
                                ui.hyperlink_to("Open Canonical NCBI / Source Record", &ann.source_url);
                            }
                            InspectorTarget::Ortholog(orth) => {
                                ui.strong(format!("Ortholog Synteny: {}", orth.gene_symbol));
                                ui.label(format!("Comparative Taxon: {}", orth.target_organism));
                                ui.label(format!("Target Assembly: {}", orth.target_assembly));
                                ui.label(format!(
                                    "Human Chr1: {}..{} -> {}: {}..{}",
                                    orth.query_start,
                                    orth.query_end,
                                    orth.target_chromosome,
                                    orth.target_start,
                                    orth.target_end
                                ));
                                ui.label(format!(
                                    "Sequence Identity: {:.1}% | Orientation: {}",
                                    orth.identity_pct,
                                    if orth.inverted { "Pericentric Inversion" } else { "Collinear" }
                                ));
                                ui.label(egui::RichText::new(&orth.evolutionary_note).small());
                                ui.hyperlink_to("Open NCBI Datasets Assembly", &orth.source_url);
                            }
                            InspectorTarget::Chromosome(chr) => {
                                ui.strong(format!("Chromosome {} ({})", chr.name, chr.refseq_accession));
                                ui.label(format!("Length: {} bp | GC: {:.1}%", chr.length_bp, chr.gc_percent));
                                if let Some(cen) = chr.centromere_bp {
                                    ui.label(format!("Centromere Midpoint: {} bp", cen));
                                }
                            }
                        });
                } else {
                    ui.label("Click any gene arc, domain block, synteny ribbon, or chromosome bar in the viewer.");
                }

                if let Some(InspectorTarget::Chromosome(chr)) = self.selected_target.clone() {
                    if chr.name == "1" {
                        if ui.button("Drill Down -> Chr 1 Ortholog Map").clicked() {
                            if let Some(c1) = self
                                .cached_records
                                .iter()
                                .find(|r| r.accession == "NC_000001.11")
                                .cloned()
                            {
                                self.select_record(c1);
                            }
                        }
                    } else if chr.name == "MT" {
                        if ui.button("Drill Down -> Circular Mitogenome").clicked() {
                            if let Some(mt) = self
                                .cached_records
                                .iter()
                                .find(|r| r.accession == "NC_012920.1")
                                .cloned()
                            {
                                self.select_record(mt);
                            }
                        }
                    }
                }

                ui.separator();
                ui.heading("Region Sequence Exporter");
                let mut changed = false;
                ui.horizontal(|ui| {
                    ui.label("Start:");
                    changed |= ui
                        .add(egui::DragValue::new(&mut self.export_start).speed(10.0))
                        .changed();
                    ui.label("End:");
                    changed |= ui
                        .add(egui::DragValue::new(&mut self.export_end).speed(10.0))
                        .changed();
                });

                ui.horizontal(|ui| {
                    ui.label("Strand:");
                    changed |= ui
                        .selectable_value(&mut self.export_strand, Strand::Forward, "+ Forward")
                        .changed();
                    changed |= ui
                        .selectable_value(&mut self.export_strand, Strand::Reverse, "- RevComp")
                        .changed();
                });

                ui.horizontal(|ui| {
                    ui.label("Format:");
                    changed |= ui
                        .selectable_value(&mut self.export_format, ExportFormat::Fasta, "FASTA")
                        .changed();
                    changed |= ui
                        .selectable_value(&mut self.export_format, ExportFormat::GenBankSlice, "GenBank")
                        .changed();
                    changed |= ui
                        .selectable_value(&mut self.export_format, ExportFormat::Gff3, "GFF3")
                        .changed();
                });

                if changed {
                    self.refresh_export_preview();
                }

                ui.horizontal_wrapped(|ui| {
                    if ui
                        .button("Copy Sequence")
                        .on_hover_text("Copy the formatted slice preview to the clipboard.")
                        .clicked()
                    {
                        ctx.copy_text(self.export_preview.clone());
                        self.status_toast = "Copied exported sequence slice to clipboard.".into();
                    }
                    if ui
                        .button("Save Slice to Vault")
                        .on_hover_text("Persist slice to SQLite saved_slices and write to local disk.")
                        .clicked()
                    {
                        if let Some(rec) = &self.active_record {
                            if let Ok(slice) = export_region(
                                rec,
                                self.export_chr.clone(),
                                self.export_start,
                                self.export_end,
                                self.export_strand,
                                self.export_format,
                            ) {
                                let _ = self.vault.save_exported_slice(&slice);
                                let fname = format!(
                                    "{}_{}_{}.{}",
                                    rec.accession,
                                    self.export_start,
                                    self.export_end,
                                    self.export_format.extension()
                                );
                                let _ = std::fs::write(&fname, &slice.payload);
                                self.status_toast =
                                    format!("Saved slice to SQLite vault and ./{}", fname);
                            }
                        }
                    }
                    if ui
                        .button("Fetch Live Region")
                        .on_hover_text("Fetch [Start..End] live via NCBI Entrez EFetch seq_start/seq_stop in background.")
                        .clicked()
                    {
                        self.trigger_fetch_live_region_async();
                    }
                });

                egui::ScrollArea::vertical()
                    .max_height(240.0)
                    .show(ui, |ui| {
                        ui.add(
                            egui::TextEdit::multiline(&mut self.export_preview.as_str())
                                .font(egui::TextStyle::Monospace)
                                .desired_width(f32::INFINITY),
                        );
                    });
            });

        // Central Multi-Modal Viewer Canvas / Set Multi-FASTA Workspace
        egui::CentralPanel::default().show(ctx, |ui| {
            ui.horizontal(|ui| {
                for (mode, label) in [
                    (CentralViewMode::RecordViewer, "Single Record Viewer"),
                    (CentralViewMode::SetMultiFasta, "Set Multi-FASTA View"),
                ] {
                    let active = self.central_view_mode == mode;
                    let fill = if active {
                        Color32::from_rgb(15, 118, 110)
                    } else {
                        Color32::from_rgb(30, 41, 59)
                    };
                    let btn = egui::Button::new(egui::RichText::new(label).color(Color32::WHITE))
                        .fill(fill)
                        .corner_radius(CornerRadius::same(6));
                    if ui.add(btn).clicked() {
                        self.central_view_mode = mode;
                        if mode == CentralViewMode::SetMultiFasta {
                            self.multifasta_dirty = true;
                        }
                    }
                }
                ui.separator();
                let active_label = self
                    .active_set_filter
                    .as_deref()
                    .unwrap_or("All Cached Records");
                ui.label(
                    egui::RichText::new(format!("Active Set: {}", active_label))
                        .small()
                        .color(Color32::from_rgb(94, 234, 212)),
                );
            });
            ui.separator();

            match self.central_view_mode {
                CentralViewMode::RecordViewer => self.render_single_record_viewer(ui),
                CentralViewMode::SetMultiFasta => self.render_set_multifasta_panel(ctx, ui),
            }
        });

        if self.show_command_palette {
            self.render_command_palette_modal(ctx);
        }

        if self.show_kmer_audit_modal {
            self.render_kmer_audit_modal(ctx);
        }
        if self.show_codon_audit_modal {
            self.render_codon_audit_modal(ctx);
        }
        if self.show_biophysical_audit_modal {
            self.render_biophysical_audit_modal(ctx);
        }
        if self.show_primer_audit_modal {
            self.render_primer_audit_modal(ctx);
        }

        if self.show_about_window {
            let mut open = self.show_about_window;
            egui::Window::new("About GenBankVault")
                .open(&mut open)
                .collapsible(false)
                .resizable(false)
                .show(ctx, |ui| {
                    ui.heading("GenBankVault v1.1.0");
                    ui.label("Safe-Rust NCBI 5-Gate Downloader, Batch Accession-List Organizer & Interactive Genome Viewer");
                    ui.separator();
                    ui.label(egui::RichText::new("Copyright CRV Science Network").strong());
                    ui.label("License: GPL-3.0-or-later (GNU General Public License v3.0 or later)");
                    ui.add_space(4.0);
                    ui.horizontal(|ui| {
                        ui.label("CRV Science Network:");
                        ui.hyperlink_to("https://crvscience.com", "https://crvscience.com");
                    });
                    ui.horizontal(|ui| {
                        ui.label("Open-Source Apps:");
                        ui.hyperlink_to("https://crvscience.com/apps", "https://crvscience.com/apps");
                    });
                    ui.horizontal(|ui| {
                        ui.label("Source Repository:");
                        ui.hyperlink_to(
                            "https://github.com/bpwhite/crvscience-genbank-vault",
                            "https://github.com/bpwhite/crvscience-genbank-vault",
                        );
                    });
                    ui.separator();
                    ui.strong("Keyboard Shortcuts:");
                    ui.small("Ctrl+F: Focus Search  |  1-5: Switch Gate  |  M: Multi-FASTA View  |  +/-: Zoom  |  0: Reset View  |  F1: About");
                    ui.add_space(6.0);
                    if ui.button("Close").clicked() {
                        self.show_about_window = false;
                    }
                });
            if !open {
                self.show_about_window = false;
            }
        }
    }
}

struct NoopWaker;

impl std::task::Wake for NoopWaker {
    fn wake(self: std::sync::Arc<Self>) {}
}

fn block_on_future<F: std::future::Future>(fut: F) -> F::Output {
    let mut fut = std::pin::pin!(fut);
    let waker = std::task::Waker::from(std::sync::Arc::new(NoopWaker));
    let mut cx = std::task::Context::from_waker(&waker);
    loop {
        match fut.as_mut().poll(&mut cx) {
            std::task::Poll::Ready(val) => return val,
            std::task::Poll::Pending => std::thread::yield_now(),
        }
    }
}

fn write_rgba_png(
    path: &std::path::Path,
    width: u32,
    height: u32,
    rgba: &[u8],
) -> Result<(), Box<dyn std::error::Error>> {
    let expected = (width as usize) * (height as usize) * 4;
    if rgba.len() != expected {
        return Err(format!(
            "Unexpected RGBA buffer length {} (expected {})",
            rgba.len(),
            expected
        )
        .into());
    }
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let file = std::fs::File::create(path)?;
    let writer = std::io::BufWriter::new(file);
    let mut encoder = png::Encoder::new(writer, width, height);
    encoder.set_color(png::ColorType::Rgba);
    encoder.set_depth(png::BitDepth::Eight);
    encoder.set_compression(png::Compression::High);
    encoder.set_filter(png::Filter::Adaptive);
    let mut png_writer = encoder.write_header()?;
    png_writer.write_image_data(rgba)?;
    png_writer.finish()?;
    Ok(())
}

/// Renders an offscreen `1600x1000` hardware-backed `wgpu` PNG screenshot of GenBankVault
/// without opening a visible desktop window or creating disk SQLite files.
pub fn render_headless_screenshot(
    out_path: &std::path::Path,
    view: u8,
) -> Result<(), Box<dyn std::error::Error>> {
    use crate::seed_catalog::{build_verified_seed_catalog, build_verified_seed_sets};
    use eframe::egui_wgpu::{wgpu, Renderer, ScreenDescriptor};

    let width: u32 = 1600;
    let height: u32 = 1000;
    let instance = wgpu::Instance::new(&wgpu::InstanceDescriptor::default());
    let adapter = block_on_future(instance.request_adapter(&wgpu::RequestAdapterOptions {
        power_preference: wgpu::PowerPreference::HighPerformance,
        compatible_surface: None,
        force_fallback_adapter: false,
    }))
    .ok_or("No GPU adapter available for offscreen rendering")?;
    let (device, queue) = block_on_future(adapter.request_device(
        &wgpu::DeviceDescriptor {
            label: Some("genbank-vault-offscreen-device"),
            ..Default::default()
        },
        None,
    ))?;

    let format = wgpu::TextureFormat::Rgba8Unorm;
    let texture = device.create_texture(&wgpu::TextureDescriptor {
        label: Some("genbank-vault-offscreen-target"),
        size: wgpu::Extent3d {
            width,
            height,
            depth_or_array_layers: 1,
        },
        mip_level_count: 1,
        sample_count: 1,
        dimension: wgpu::TextureDimension::D2,
        format,
        usage: wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::COPY_SRC,
        view_formats: &[],
    });
    let texture_view = texture.create_view(&wgpu::TextureViewDescriptor::default());
    let bytes_per_row = width * 4;
    let staging = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("genbank-vault-offscreen-staging"),
        size: (bytes_per_row * height) as u64,
        usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
        mapped_at_creation: false,
    });

    let mut renderer = Renderer::new(&device, format, None, 1, false);
    let egui_ctx = egui::Context::default();

    let vault = SqliteGenomeVault::open_in_memory().map_err(std::io::Error::other)?;
    let baseline = build_verified_seed_catalog();
    let seed_sets = build_verified_seed_sets();
    vault
        .ensure_baseline_seeded(&baseline, &seed_sets)
        .map_err(std::io::Error::other)?;

    let mut app = GenomeVaultApp::new(vault, None);
    app.offline_mode = true;
    match view {
        2 => {
            app.set_active_set_filter(Some("Homo sapiens COX1".to_string()));
            if let Ok(Some(rec)) = app.vault.get_record("NC_012920.1") {
                app.select_record(rec);
            }
            app.export_start = 16_550;
            app.export_end = 20;
            app.export_strand = Strand::Forward;
            app.export_format = ExportFormat::Fasta;
            app.refresh_export_preview();
            app.central_view_mode = CentralViewMode::RecordViewer;
            app.status_toast =
                "Circular Human Mitogenome (NC_012920.1 rCRS, 16,569 bp) + origin-wrap 16550..20 export."
                    .into();
        }
        3 => {
            app.set_active_set_filter(Some("Homo sapiens COX1".to_string()));
            app.central_view_mode = CentralViewMode::SetMultiFasta;
            app.multifasta_display_mode = MultiFastaDisplayMode::ColorizedCards;
            app.multifasta_options.wrap_width = 70;
            app.multifasta_options.header_style = MultiFastaHeaderStyle::Rich;
            app.refresh_multifasta_cache();
            app.status_toast =
                "Set Multi-FASTA View: Homo sapiens COX1 (3 records: DNA CDS + Protein + Circular Mitogenome)."
                    .into();
        }
        _ => {
            app.search_query = "homo sapiens COX1".to_string();
            app.execute_search();
            app.set_active_set_filter(Some("Homo sapiens COX1".to_string()));
            if let Ok(Some(rec)) = app.vault.get_record("NC_000001.11") {
                app.select_record(rec);
            }
            app.central_view_mode = CentralViewMode::RecordViewer;
            app.status_toast =
                "5-Gate NCBI Router + Homo sapiens Chromosome 1 Ortholog Synteny & COX1 Batch Set Ready."
                    .into();
        }
    }

    for frame_idx in 0..4u64 {
        let raw_input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(width as f32, height as f32),
            )),
            viewports: std::iter::once((
                egui::ViewportId::ROOT,
                egui::ViewportInfo {
                    native_pixels_per_point: Some(1.0),
                    ..Default::default()
                },
            ))
            .collect(),
            time: Some(frame_idx as f64 / 60.0),
            predicted_dt: 1.0 / 60.0,
            ..Default::default()
        };
        let full_output = egui_ctx.run(raw_input, |ctx| {
            app.ui_step(ctx);
        });
        for (id, image_delta) in &full_output.textures_delta.set {
            renderer.update_texture(&device, &queue, *id, image_delta);
        }
        let paint_jobs = egui_ctx.tessellate(full_output.shapes, full_output.pixels_per_point);
        let screen_descriptor = ScreenDescriptor {
            size_in_pixels: [width, height],
            pixels_per_point: 1.0,
        };
        let mut encoder = device.create_command_encoder(&wgpu::CommandEncoderDescriptor {
            label: Some("genbank-vault-offscreen-encoder"),
        });
        let user_cmd_bufs = renderer.update_buffers(
            &device,
            &queue,
            &mut encoder,
            &paint_jobs,
            &screen_descriptor,
        );
        {
            let render_pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("genbank-vault-offscreen-pass"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &texture_view,
                    resolve_target: None,
                    ops: wgpu::Operations {
                        load: wgpu::LoadOp::Clear(wgpu::Color::BLACK),
                        store: wgpu::StoreOp::Store,
                    },
                })],
                depth_stencil_attachment: None,
                occlusion_query_set: None,
                timestamp_writes: None,
            });
            let mut render_pass = render_pass.forget_lifetime();
            renderer.render(&mut render_pass, &paint_jobs, &screen_descriptor);
        }
        if frame_idx == 3 {
            encoder.copy_texture_to_buffer(
                wgpu::TexelCopyTextureInfo {
                    texture: &texture,
                    mip_level: 0,
                    origin: wgpu::Origin3d::ZERO,
                    aspect: wgpu::TextureAspect::All,
                },
                wgpu::TexelCopyBufferInfo {
                    buffer: &staging,
                    layout: wgpu::TexelCopyBufferLayout {
                        offset: 0,
                        bytes_per_row: Some(bytes_per_row),
                        rows_per_image: Some(height),
                    },
                },
                wgpu::Extent3d {
                    width,
                    height,
                    depth_or_array_layers: 1,
                },
            );
        }
        queue.submit(user_cmd_bufs.into_iter().chain(std::iter::once(encoder.finish())));
        device.poll(wgpu::Maintain::Wait);
        for id in &full_output.textures_delta.free {
            renderer.free_texture(id);
        }
    }

    let slice = staging.slice(..);
    let (tx, rx) = std::sync::mpsc::channel();
    slice.map_async(wgpu::MapMode::Read, move |res| {
        let _ = tx.send(res);
    });
    device.poll(wgpu::Maintain::Wait);
    rx.recv()??;
    let mapped = slice.get_mapped_range();
    write_rgba_png(out_path, width, height, &mapped)?;
    drop(mapped);
    staging.unmap();
    Ok(())
}

impl GenomeVaultApp {
    fn render_single_record_viewer(&mut self, ui: &mut egui::Ui) {
        let Some(rec) = self.active_record.clone() else {
            ui.centered_and_justified(|ui| {
                ui.label("Select or search a biological record to launch its gated viewer.");
            });
            return;
        };

        ui.horizontal_wrapped(|ui| {
            ui.strong(rec.data_type.viewer_name());
            ui.separator();
            if ui
                .button("Zoom +")
                .on_hover_text("Zoom in [Shortcut: +]")
                .clicked()
            {
                self.zoom = (self.zoom * 1.45).min(250.0);
            }
            if ui
                .button("Zoom -")
                .on_hover_text("Zoom out [Shortcut: -]")
                .clicked()
            {
                self.zoom = (self.zoom / 1.45).max(1.0);
            }
            if ui
                .button("Reset View")
                .on_hover_text("Reset zoom, pan & rotation [Shortcut: 0]")
                .clicked()
            {
                self.zoom = 1.0;
                self.pan_norm = 0.5;
                self.circular_angle_rad = -std::f32::consts::FRAC_PI_2;
            }
            ui.label(format!("Zoom: {:.1}x", self.zoom));
            if matches!(
                rec.data_type,
                NcbiDataType::Nucleotide | NcbiDataType::CircularGenome
            ) {
                ui.separator();
                ui.label("Code:");
                egui::ComboBox::from_id_salt("viewer_genetic_code_combo")
                    .selected_text(self.genetic_code.label())
                    .width(155.0)
                    .show_ui(ui, |ui| {
                        ui.selectable_value(
                            &mut self.genetic_code,
                            GeneticCode::Standard,
                            GeneticCode::Standard.label(),
                        );
                        ui.selectable_value(
                            &mut self.genetic_code,
                            GeneticCode::VertebrateMitochondrial,
                            GeneticCode::VertebrateMitochondrial.label(),
                        );
                    });
            }
            if !rec.topology_circular && rec.data_type != NcbiDataType::LinearGenome {
                let (ws, we) = self.visible_bp_window(rec.length);
                ui.label(
                    egui::RichText::new(format!("Window: {}..{}", ws, we))
                        .color(Color32::from_rgb(125, 211, 252)),
                );
            }
        });
        ui.add_space(4.0);

        let avail = ui.available_size();
        let (rect, response) = ui.allocate_exact_size(avail, Sense::click_and_drag());
        let painter = ui.painter_at(rect);
        painter.rect_filled(rect, CornerRadius::same(8), Color32::from_rgb(10, 15, 24));
        painter.rect_stroke(
            rect,
            CornerRadius::same(8),
            Stroke::new(1.0_f32, Color32::from_rgb(30, 41, 59)),
            StrokeKind::Inside,
        );

        if response.hovered() {
            let scroll_y = ui.input(|i| i.smooth_scroll_delta.y);
            if scroll_y.abs() > 0.5 {
                let factor = if scroll_y > 0.0 { 1.15 } else { 1.0 / 1.15 };
                self.zoom = (self.zoom * factor).clamp(1.0, 250.0);
            }
        }
        if response.dragged() {
            let delta = response.drag_delta();
            if rec.data_type == NcbiDataType::CircularGenome {
                self.circular_angle_rad += delta.x * 0.006;
            } else {
                let sens = 1.0 / (rect.width().max(100.0) * self.zoom.max(1.0));
                self.pan_norm = (self.pan_norm - delta.x * sens).clamp(0.0, 1.0);
            }
        }

        let click_pos = if response.clicked() {
            response.interact_pointer_pos()
        } else {
            None
        };
        let hover_pos = response.hover_pos();

        let mut clicked_target: Option<InspectorTarget> = None;
        let mut hover_tip: Option<String> = None;
        match rec.data_type {
            NcbiDataType::CircularGenome => {
                self.draw_circular_genome_canvas(
                    &painter,
                    rect,
                    &rec,
                    click_pos,
                    hover_pos,
                    &mut clicked_target,
                    &mut hover_tip,
                );
            }
            NcbiDataType::LinearGenome => {
                self.draw_linear_genome_karyotype(
                    &painter,
                    rect,
                    &rec,
                    click_pos,
                    hover_pos,
                    &mut clicked_target,
                    &mut hover_tip,
                );
            }
            NcbiDataType::LinearChromosome => {
                self.draw_linear_chromosome_map(
                    &painter,
                    rect,
                    &rec,
                    click_pos,
                    hover_pos,
                    &mut clicked_target,
                    &mut hover_tip,
                );
            }
            NcbiDataType::Nucleotide => {
                self.draw_nucleotide_track(
                    &painter,
                    rect,
                    &rec,
                    click_pos,
                    hover_pos,
                    &mut clicked_target,
                    &mut hover_tip,
                );
            }
            NcbiDataType::Protein => {
                self.draw_protein_architecture(
                    &painter,
                    rect,
                    &rec,
                    click_pos,
                    hover_pos,
                    &mut clicked_target,
                    &mut hover_tip,
                );
            }
        }
        if let Some(tip) = hover_tip {
            response.on_hover_text(tip);
        }

        if let Some(hit) = clicked_target {
            match &hit {
                InspectorTarget::Annotation(a) => {
                    self.export_start = a.start;
                    self.export_end = a
                        .end
                        .min(a.start.saturating_add(1_500))
                        .min(rec.length.max(1));
                    self.export_strand = a.strand;
                    self.export_chr = a.chromosome.clone();
                }
                InspectorTarget::Ortholog(o) => {
                    self.export_start = o.query_start;
                    self.export_end = o.query_end.min(o.query_start.saturating_add(1_500));
                }
                InspectorTarget::Chromosome(c) => {
                    self.export_chr = Some(c.name.clone());
                    self.export_start = 1;
                    self.export_end = c.length_bp.min(1_000);
                }
            }
            self.selected_target = Some(hit);
            self.refresh_export_preview();
        }
    }

    fn render_set_multifasta_panel(&mut self, ctx: &egui::Context, ui: &mut egui::Ui) {
        self.refresh_multifasta_cache();
        let Some(report) = self.cached_multifasta.clone() else {
            return;
        };

        // Row 1: Set Selector, Display Mode Toggle, Clipboard Copy & Disk Save
        ui.horizontal_wrapped(|ui| {
            ui.label(egui::RichText::new("Set:").strong());
            let selected_set_label = if let Some(s) = &self.active_set_filter {
                s.as_str()
            } else {
                "All Cached Records"
            };
            let mut next_filter = self.active_set_filter.clone();
            let mut filter_changed = false;
            egui::ComboBox::from_id_salt("multifasta_set_combo")
                .selected_text(selected_set_label)
                .width(210.0)
                .show_ui(ui, |ui| {
                    if ui
                        .selectable_label(
                            self.active_set_filter.is_none(),
                            format!("All Cached Records ({})", self.cached_records.len()),
                        )
                        .clicked()
                    {
                        next_filter = None;
                        filter_changed = true;
                    }
                    for s in &self.sets {
                        let is_cur = self.active_set_filter.as_deref() == Some(s.name.as_str());
                        if ui
                            .selectable_label(
                                is_cur,
                                format!("{} ({})", s.name, s.member_accessions.len()),
                            )
                            .clicked()
                        {
                            next_filter = Some(s.name.clone());
                            filter_changed = true;
                        }
                    }
                });
            if filter_changed {
                self.set_active_set_filter(next_filter);
            }

            ui.separator();
            ui.selectable_value(
                &mut self.multifasta_display_mode,
                MultiFastaDisplayMode::ColorizedCards,
                "Colorized Cards",
            );
            ui.selectable_value(
                &mut self.multifasta_display_mode,
                MultiFastaDisplayMode::RawCombined,
                "Combined Raw FASTA",
            );

            ui.separator();
            if ui.button("Copy Multi-FASTA").clicked() {
                ctx.copy_text(report.combined_fasta.clone());
                self.status_toast = format!(
                    "Copied {} Multi-FASTA ({} record(s), {} bytes) to clipboard.",
                    report.set_name,
                    report.entries.len(),
                    report.combined_fasta.len()
                );
            }
            ui.add(
                egui::TextEdit::singleline(&mut self.multifasta_export_path)
                    .desired_width(165.0)
                    .hint_text("set_output.fasta"),
            );
            if ui.button("Save .fasta").clicked() {
                let path_out = self.multifasta_export_path.clone();
                self.write_fasta_to_path(
                    &report.set_name,
                    &path_out,
                    report.entries.len(),
                    &report.combined_fasta,
                );
            }
            if ui
                .button("Summary CSV")
                .on_hover_text("Export Set-wide comparative genomic summary metrics (N50, median, GC%, codon tables) as CSV")
                .clicked()
            {
                self.export_active_set_summary(false);
            }
            if ui
                .button("Summary JSON")
                .on_hover_text("Export Set-wide comparative genomic summary metrics (N50, median, GC%, codon tables) as JSON")
                .clicked()
            {
                self.export_active_set_summary(true);
            }
            if ui
                .button("K-mer & ORF Audit")
                .on_hover_text("Run Set-wide k-mer Jaccard redundancy screening, GC/AT skew & 6-frame ORF audit")
                .clicked()
            {
                self.run_active_set_kmer_audit();
                self.show_kmer_audit_modal = true;
            }
            if ui
                .button("Codon & CpG Audit")
                .on_hover_text("Compute Wright ENC codon usage bias, RSCU, GC1/GC2/GC3, Karlin CpG/TpA O/E & cumulative GC-skew ori/ter")
                .clicked()
            {
                self.run_active_set_codon_audit();
                self.show_codon_audit_modal = true;
            }
            if ui
                .button("Biophysical & Digest")
                .on_hover_text("Compute Protein MW (kDa), theoretical pI, charge at pH 7.4, GRAVY, Ikai aliphatic index, TM helices, Shannon entropy & 8-enzyme restriction sites")
                .clicked()
            {
                self.run_active_set_biophysical_audit();
                self.show_biophysical_audit_modal = true;
            }
            if ui
                .button("Primer & NN-Tm")
                .on_hover_text("Design candidate PCR primer pairs with SantaLucia (1998) Nearest-Neighbor Tm, GC clamp, self-dimer & hairpin QC across nucleotide records")
                .clicked()
            {
                self.run_active_set_primer_audit();
                self.show_primer_audit_modal = true;
            }
        });

        ui.add_space(3.0);

        // Row 2: Alphabet Filter, Header Style, Line Wrap, Inline Search & Full-Sequence Toggle
        ui.horizontal_wrapped(|ui| {
            ui.label(egui::RichText::new("Alphabet:").small());
            for alpha in MultiFastaAlphabetFilter::ALL {
                let selected = self.multifasta_options.alphabet_filter == alpha;
                if ui.selectable_label(selected, alpha.label()).clicked() && !selected {
                    self.multifasta_options.alphabet_filter = alpha;
                    self.multifasta_dirty = true;
                }
            }

            ui.separator();
            ui.label(egui::RichText::new("Header:").small());
            let prev_style = self.multifasta_options.header_style;
            egui::ComboBox::from_id_salt("multifasta_header_style")
                .selected_text(self.multifasta_options.header_style.label())
                .width(125.0)
                .show_ui(ui, |ui| {
                    for hs in MultiFastaHeaderStyle::ALL {
                        ui.selectable_value(
                            &mut self.multifasta_options.header_style,
                            hs,
                            hs.label(),
                        );
                    }
                });
            if self.multifasta_options.header_style != prev_style {
                self.multifasta_dirty = true;
            }

            ui.separator();
            ui.label(egui::RichText::new("Wrap:").small());
            for (width, label) in [(60usize, "60"), (70, "70"), (80, "80"), (0, "Unwrapped")] {
                let selected = self.multifasta_options.wrap_width == width;
                if ui.selectable_label(selected, label).clicked() && !selected {
                    self.multifasta_options.wrap_width = width;
                    self.multifasta_dirty = true;
                }
            }

            ui.separator();
            let search_resp = ui.add(
                egui::TextEdit::singleline(&mut self.multifasta_options.search_filter)
                    .desired_width(175.0)
                    .hint_text("Filter accession, organism, or motif..."),
            );
            if search_resp.changed() {
                self.multifasta_dirty = true;
            }
            if !self.multifasta_options.search_filter.is_empty() && ui.small_button("Clear").clicked() {
                self.multifasta_options.search_filter.clear();
                self.multifasta_dirty = true;
            }

            ui.checkbox(&mut self.multifasta_show_full, "Full seq");
        });

        ui.add_space(4.0);

        let set_summary = compute_set_genomic_summary(
            &report.set_name,
            &self.active_set_records_for_summary(),
        );

        // Aggregate Set Telemetry Strip
        egui::Frame::NONE
            .fill(Color32::from_rgb(17, 24, 39))
            .stroke(Stroke::new(1.0_f32, Color32::from_rgb(30, 41, 59)))
            .corner_radius(CornerRadius::same(6))
            .inner_margin(8.0)
            .show(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.strong(&report.set_name);
                    ui.separator();
                    ui.label(
                        egui::RichText::new(format!(
                            "Records: {}/{}",
                            report.entries.len(),
                            report.total_records_in_set
                        ))
                        .color(Color32::from_rgb(94, 234, 212)),
                    );
                    ui.separator();
                    ui.label(format!("DNA/RNA: {}", report.nucleotide_count));
                    ui.separator();
                    ui.label(format!("Protein: {}", report.protein_count));
                    ui.separator();
                    ui.label(format!("Cached Residues: {}", report.total_cached_residues));
                    ui.separator();
                    ui.label(format!(
                        "Span: {}..{} (Med {:.0}, N50 {})",
                        set_summary.min_length,
                        set_summary.max_length,
                        set_summary.median_length,
                        set_summary.n50_length
                    ));
                    if let Some(mean_gc) = set_summary.gc_mean_percent {
                        ui.separator();
                        let gc_min = set_summary.gc_min_percent.unwrap_or(mean_gc);
                        let gc_max = set_summary.gc_max_percent.unwrap_or(mean_gc);
                        ui.label(
                            egui::RichText::new(format!(
                                "GC: {:.1}% ({:.1}–{:.1}%)",
                                mean_gc, gc_min, gc_max
                            ))
                            .color(Color32::from_rgb(56, 189, 248)),
                        );
                    }
                    if !set_summary.codon_table_summary.is_empty() {
                        ui.separator();
                        let tables: Vec<String> = set_summary
                            .codon_table_summary
                            .iter()
                            .map(|(k, v)| format!("{k}: {v}"))
                            .collect();
                        ui.label(
                            egui::RichText::new(format!("Codon Tables: {}", tables.join(" | ")))
                                .small()
                                .color(Color32::from_rgb(148, 163, 184)),
                        );
                    }
                    ui.separator();
                    ui.label(
                        egui::RichText::new(format!(
                            "FASTA: {:.1} KB",
                            report.combined_fasta.len() as f32 / 1024.0
                        ))
                        .color(Color32::from_rgb(253, 224, 71)),
                    );
                });
            });

        ui.add_space(6.0);

        if report.entries.is_empty() {
            egui::Frame::NONE
                .fill(Color32::from_rgb(10, 15, 24))
                .stroke(Stroke::new(1.0_f32, Color32::from_rgb(30, 41, 59)))
                .corner_radius(CornerRadius::same(8))
                .inner_margin(16.0)
                .show(ui, |ui| {
                    ui.centered_and_justified(|ui| {
                        ui.vertical_centered(|ui| {
                            ui.label("No cached sequences match the selected Set and active filters.");
                            if self.multifasta_options.alphabet_filter != MultiFastaAlphabetFilter::All
                                || !self.multifasta_options.search_filter.is_empty()
                            {
                                ui.add_space(6.0);
                                if ui.button("Reset Filters").clicked() {
                                    self.multifasta_options.alphabet_filter = MultiFastaAlphabetFilter::All;
                                    self.multifasta_options.search_filter.clear();
                                    self.multifasta_dirty = true;
                                }
                            }
                        });
                    });
                });
            return;
        }

        match self.multifasta_display_mode {
            MultiFastaDisplayMode::ColorizedCards => {
                let mut inspect_acc: Option<String> = None;
                let mut copy_entry_toast: Option<(String, String)> = None;

                egui::ScrollArea::vertical()
                    .id_salt("multifasta_cards_scroll")
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        for entry in &report.entries {
                            let is_aa = entry.data_type.is_amino_acid();
                            let unit = if is_aa { "aa" } else { "bp" };

                            egui::Frame::NONE
                                .fill(Color32::from_rgb(18, 26, 39))
                                .stroke(Stroke::new(1.0_f32, Color32::from_rgb(38, 52, 74)))
                                .corner_radius(CornerRadius::same(8))
                                .inner_margin(10.0)
                                .show(ui, |ui| {
                                    ui.horizontal_wrapped(|ui| {
                                        ui.label(
                                            egui::RichText::new(format!(">{}", entry.accession))
                                                .strong()
                                                .color(Color32::from_rgb(56, 189, 248)),
                                        );
                                        ui.label(
                                            egui::RichText::new(entry.data_type.label())
                                                .small()
                                                .color(Color32::from_rgb(94, 234, 212)),
                                        );
                                        ui.separator();
                                        ui.label(egui::RichText::new(&entry.organism).italics());
                                        ui.separator();
                                        ui.label(format!(
                                            "{} {} cached ({} {} record)",
                                            entry.cached_seq_len, unit, entry.reported_length, unit
                                        ));
                                        if let Some(gc) = entry.gc_percent {
                                            ui.separator();
                                            ui.label(
                                                egui::RichText::new(format!("GC {:.1}%", gc))
                                                    .small()
                                                    .color(Color32::from_rgb(52, 211, 153)),
                                            );
                                        }
                                        if entry.ambig_count > 0 {
                                            ui.separator();
                                            ui.label(
                                                egui::RichText::new(format!("Ambig: {}", entry.ambig_count))
                                                    .small()
                                                    .color(Color32::from_rgb(251, 146, 60)),
                                            );
                                        }
                                        ui.with_layout(
                                            egui::Layout::right_to_left(egui::Align::Center),
                                            |ui| {
                                                if ui.small_button("Inspect").clicked() {
                                                    inspect_acc = Some(entry.accession.clone());
                                                }
                                                if ui.small_button("Copy").clicked() {
                                                    let single = format!(
                                                        "{}\n{}\n",
                                                        entry.header_line, entry.wrapped_sequence
                                                    );
                                                    copy_entry_toast =
                                                        Some((entry.accession.clone(), single));
                                                }
                                            },
                                        );
                                    });

                                    ui.add_space(4.0);
                                    ui.label(
                                        egui::RichText::new(&entry.header_line)
                                            .monospace()
                                            .size(11.5)
                                            .color(Color32::from_rgb(253, 224, 71)),
                                    );
                                    ui.add_space(4.0);

                                    let (preview_seq, truncated) = if self.multifasta_show_full {
                                        (entry.wrapped_sequence.as_str(), false)
                                    } else {
                                        truncate_preview_on_line(&entry.wrapped_sequence, 2_100)
                                    };

                                    egui::Frame::NONE
                                        .fill(Color32::from_rgb(10, 15, 24))
                                        .corner_radius(CornerRadius::same(6))
                                        .inner_margin(8.0)
                                        .show(ui, |ui| {
                                            ui.set_min_width(ui.available_width());
                                            if preview_seq.len() <= 8_192 {
                                                ui.label(build_colored_sequence_job(
                                                    preview_seq,
                                                    is_aa,
                                                ));
                                            } else {
                                                ui.label(
                                                    egui::RichText::new(preview_seq)
                                                        .monospace()
                                                        .size(11.5)
                                                        .color(Color32::from_rgb(167, 243, 208)),
                                                );
                                            }
                                            if truncated {
                                                ui.add_space(4.0);
                                                ui.label(
                                                    egui::RichText::new(format!(
                                                        "... (preview capped at ~2,100 chars — enable 'Full seq' to view all {} {}; Copy & Save export 100%)",
                                                        entry.cached_seq_len, unit
                                                    ))
                                                    .small()
                                                    .color(Color32::GRAY),
                                                );
                                            }
                                        });
                                });
                            ui.add_space(8.0);
                        }
                    });

                if let Some((acc, payload)) = copy_entry_toast {
                    ctx.copy_text(payload.clone());
                    self.status_toast = format!(
                        "Copied FASTA entry {} ({} bytes) to clipboard.",
                        acc,
                        payload.len()
                    );
                }
                if let Some(acc) = inspect_acc {
                    if let Ok(Some(rec)) = self.vault.get_record(&acc) {
                        self.select_record(rec);
                        self.central_view_mode = CentralViewMode::RecordViewer;
                    }
                }
            }
            MultiFastaDisplayMode::RawCombined => {
                let (preview_raw, raw_truncated) = if self.multifasta_show_full {
                    (report.combined_fasta.as_str(), false)
                } else {
                    truncate_preview_on_line(&report.combined_fasta, 200_000)
                };
                if raw_truncated {
                    ui.label(
                        egui::RichText::new(format!(
                            "Showing first ~200 KB in preview editor; enable 'Full seq' or use Copy Multi-FASTA / Save .fasta for all {} bytes.",
                            report.combined_fasta.len()
                        ))
                        .small()
                        .color(Color32::from_rgb(253, 224, 71)),
                    );
                }
                let mut preview_str = preview_raw;
                egui::ScrollArea::both()
                    .id_salt("multifasta_raw_scroll")
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        ui.add(
                            egui::TextEdit::multiline(&mut preview_str)
                                .font(egui::TextStyle::Monospace)
                                .desired_width(f32::INFINITY),
                        );
                    });
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn draw_circular_genome_canvas(
        &self,
        painter: &Painter,
        rect: Rect,
        rec: &VaultRecord,
        click_pos: Option<Pos2>,
        hover_pos: Option<Pos2>,
        clicked_target: &mut Option<InspectorTarget>,
        hover_tip: &mut Option<String>,
    ) {
        let center = rect.center();
        let base_r = rect.width().min(rect.height()) * 0.31 * self.zoom.sqrt().min(2.4);
        let r_fwd = base_r * 1.04;
        let r_rev = base_r * 0.87;
        let r_skew = base_r * 0.67;
        let r_ruler = r_fwd + 15.0;

        painter.circle_stroke(center, r_fwd, Stroke::new(1.5_f32, Color32::from_rgb(51, 65, 85)));
        painter.circle_stroke(center, r_rev, Stroke::new(1.5_f32, Color32::from_rgb(51, 65, 85)));
        painter.circle_stroke(center, r_skew, Stroke::new(1.0_f32, Color32::from_rgb(30, 41, 59)));
        painter.circle_stroke(center, r_ruler, Stroke::new(1.0_f32, Color32::from_rgb(40, 52, 72)));

        // Origin (0 bp) mark & outer kb scale ruler
        let total = rec.length.max(1) as f32;
        let ori_a = self.circular_angle_rad;
        let ori_p0 = Pos2::new(center.x + (r_rev - 8.0) * ori_a.cos(), center.y + (r_rev - 8.0) * ori_a.sin());
        let ori_p1 = Pos2::new(center.x + (r_ruler + 7.0) * ori_a.cos(), center.y + (r_ruler + 7.0) * ori_a.sin());
        painter.line_segment([ori_p0, ori_p1], Stroke::new(2.0_f32, Color32::from_rgb(250, 204, 21)));
        let ori_lbl = Pos2::new(center.x + (r_ruler + 18.0) * ori_a.cos(), center.y + (r_ruler + 18.0) * ori_a.sin());
        painter.text(
            ori_lbl,
            Align2::CENTER_CENTER,
            "0 bp / ori",
            FontId::proportional(10.5),
            Color32::from_rgb(250, 204, 21),
        );

        let total_kb = total / 1_000.0;
        let kb_step = [1.0f32, 2.0, 5.0, 10.0, 25.0, 50.0, 100.0, 250.0, 500.0, 1000.0]
            .into_iter()
            .find(|&s| (total_kb / s) <= 10.0)
            .unwrap_or(2000.0);
        let mut kb = kb_step;
        let mut placed_rects: Vec<Rect> = vec![Rect::from_center_size(ori_lbl, Vec2::new(62.0, 15.0))];
        while kb < total_kb * 0.96 {
            let frac = (kb * 1_000.0) / total;
            let a = self.circular_angle_rad + frac * TAU;
            let t0 = Pos2::new(center.x + r_ruler * a.cos(), center.y + r_ruler * a.sin());
            let t1 = Pos2::new(center.x + (r_ruler + 5.0) * a.cos(), center.y + (r_ruler + 5.0) * a.sin());
            painter.line_segment([t0, t1], Stroke::new(1.2_f32, Color32::from_rgb(100, 116, 139)));
            let tl = Pos2::new(center.x + (r_ruler + 15.0) * a.cos(), center.y + (r_ruler + 15.0) * a.sin());
            painter.text(
                tl,
                Align2::CENTER_CENTER,
                format!("{} kb", kb as u64),
                FontId::proportional(9.5),
                Color32::from_rgb(148, 163, 184),
            );
            placed_rects.push(Rect::from_center_size(tl, Vec2::new(36.0, 13.0)));
            kb += kb_step;
        }

        let skew_bins = compute_gc_skew_windows(&rec.sequence, 72);
        for (idx, &(_, skew)) in skew_bins.iter().enumerate() {
            let a0 = self.circular_angle_rad + (idx as f32 / 72.0) * TAU;
            let amp = (skew * 45.0).clamp(-18.0, 18.0);
            let p0 = Pos2::new(center.x + r_skew * a0.cos(), center.y + r_skew * a0.sin());
            let p1 = Pos2::new(
                center.x + (r_skew + amp) * a0.cos(),
                center.y + (r_skew + amp) * a0.sin(),
            );
            let col = if skew >= 0.0 {
                Color32::from_rgb(52, 211, 153)
            } else {
                Color32::from_rgb(244, 114, 182)
            };
            painter.line_segment([p0, p1], Stroke::new(2.5_f32, col));
        }

        for ann in &rec.annotations {
            let ring_r = if ann.strand == Strand::Reverse {
                r_rev
            } else {
                r_fwd
            };
            let start_frac = (ann.start.saturating_sub(1) as f32) / total;
            let mut end_frac = (ann.end as f32) / total;
            if end_frac < start_frac {
                end_frac += 1.0;
            }
            let span_frac = (end_frac - start_frac).max(0.025);
            let a_start = self.circular_angle_rad + start_frac * TAU;
            let a_end = a_start + span_frac * TAU;
            let steps = 18usize;
            let mut pts = Vec::with_capacity(steps + 1);
            for s in 0..=steps {
                let a = a_start + (a_end - a_start) * (s as f32 / steps as f32);
                pts.push(Pos2::new(center.x + ring_r * a.cos(), center.y + ring_r * a.sin()));
            }
            let arc_col = match ann.feature_type.as_str() {
                "rep_origin" | "D-loop" => Color32::from_rgb(250, 204, 21),
                _ if ann.strand == Strand::Reverse => Color32::from_rgb(56, 189, 248),
                _ => Color32::from_rgb(45, 212, 191),
            };
            for pair in pts.windows(2) {
                painter.line_segment([pair[0], pair[1]], Stroke::new(10.0_f32, arc_col));
            }

            // Directional 3' arrowhead on stranded features
            if ann.strand != Strand::Unstranded {
                let (tip_a, sign) = if ann.strand == Strand::Reverse {
                    (a_start, -1.0_f32)
                } else {
                    (a_end, 1.0_f32)
                };
                let rad = Vec2::new(tip_a.cos(), tip_a.sin());
                let tan = Vec2::new(-tip_a.sin(), tip_a.cos()) * sign;
                let base_pt = center + rad * ring_r - tan * 3.0;
                let tip_pt = center + rad * ring_r + tan * 8.0;
                let wing1 = base_pt + rad * 7.5;
                let wing2 = base_pt - rad * 7.5;
                painter.add(egui::Shape::convex_polygon(
                    vec![tip_pt, wing1, wing2],
                    arc_col,
                    Stroke::NONE,
                ));
            }

            let mid_a = 0.5 * (a_start + a_end);
            let arc_mid_pt = Pos2::new(center.x + ring_r * mid_a.cos(), center.y + ring_r * mid_a.sin());
            let est_w = (ann.symbol.len() as f32 * 7.2).max(28.0);
            let base_lbl_r = if ann.strand == Strand::Reverse {
                r_rev - 22.0
            } else {
                r_ruler + 28.0
            };
            let radial_step = if ann.strand == Strand::Reverse { -14.0 } else { 14.0 };
            let mut label_pos = Pos2::new(
                center.x + base_lbl_r * mid_a.cos(),
                center.y + base_lbl_r * mid_a.sin(),
            );
            for tier in 0..5 {
                let cand_r = (base_lbl_r + (tier as f32) * radial_step).max(36.0);
                let cand_pos = Pos2::new(center.x + cand_r * mid_a.cos(), center.y + cand_r * mid_a.sin());
                let cand_rect = Rect::from_center_size(cand_pos, Vec2::new(est_w, 15.0));
                if !placed_rects.iter().any(|r| r.intersects(cand_rect)) {
                    label_pos = cand_pos;
                    placed_rects.push(cand_rect);
                    break;
                }
                if tier == 4 {
                    label_pos = cand_pos;
                    placed_rects.push(cand_rect);
                }
            }
            if arc_mid_pt.distance(label_pos) > 22.0 {
                painter.line_segment(
                    [arc_mid_pt, label_pos],
                    Stroke::new(0.8_f32, Color32::from_rgb(71, 85, 105)),
                );
            }
            painter.text(
                label_pos,
                Align2::CENTER_CENTER,
                &ann.symbol,
                FontId::proportional(11.5),
                Color32::WHITE,
            );

            if let Some(hp) = hover_pos {
                if pts.iter().any(|p| p.distance(hp) <= 13.0) || label_pos.distance(hp) <= 20.0 {
                    *hover_tip = Some(format!(
                        "{} ({}) | {}..{} ({}) | {}",
                        ann.symbol,
                        ann.feature_type,
                        ann.start,
                        ann.end,
                        ann.strand.symbol(),
                        ann.product
                    ));
                }
            }
            if let Some(cp) = click_pos {
                if pts.iter().any(|p| p.distance(cp) <= 14.0) || label_pos.distance(cp) <= 22.0 {
                    *clicked_target = Some(InspectorTarget::Annotation(ann.clone()));
                }
            }
        }

        if let Some(hp) = hover_pos {
            let v = hp - center;
            let dist = v.length();
            if dist >= 24.0 && dist <= r_ruler + 30.0 {
                let mut rel_angle = (v.y.atan2(v.x) - self.circular_angle_rad) % TAU;
                if rel_angle < 0.0 {
                    rel_angle += TAU;
                }
                let cursor_bp = (((rel_angle / TAU) * total) as u64).clamp(1, rec.length.max(1));
                let ray_a = self.circular_angle_rad + rel_angle;
                painter.line_segment(
                    [
                        center + Vec2::new(ray_a.cos(), ray_a.sin()) * (r_skew - 14.0),
                        center + Vec2::new(ray_a.cos(), ray_a.sin()) * (r_ruler + 8.0),
                    ],
                    Stroke::new(1.0_f32, Color32::from_rgba_unmultiplied(148, 163, 184, 150)),
                );
                if hover_tip.is_none() {
                    *hover_tip = Some(format!("{} | Position: {} bp", rec.accession, cursor_bp));
                }
            }
        }

        // Top-left ring legend
        let leg_rect = Rect::from_min_size(rect.left_top() + Vec2::new(10.0, 10.0), Vec2::new(205.0, 62.0));
        painter.rect_filled(leg_rect, CornerRadius::same(6), Color32::from_rgba_unmultiplied(15, 23, 42, 210));
        painter.text(leg_rect.left_top() + Vec2::new(8.0, 8.0), Align2::LEFT_TOP, "Outer ring (+ Forward) / Middle (- Reverse)", FontId::proportional(10.0), Color32::from_rgb(94, 234, 212));
        painter.text(leg_rect.left_top() + Vec2::new(8.0, 24.0), Align2::LEFT_TOP, "Gold: Replication Origin / D-loop (0 bp)", FontId::proportional(10.0), Color32::from_rgb(250, 204, 21));
        painter.text(leg_rect.left_top() + Vec2::new(8.0, 40.0), Align2::LEFT_TOP, "Inner GC-Skew: Green (+G) / Pink (+C)", FontId::proportional(10.0), Color32::from_rgb(148, 163, 184));

        painter.text(
            Pos2::new(center.x, center.y - 12.0),
            Align2::CENTER_CENTER,
            &rec.accession,
            FontId::proportional(15.5),
            Color32::from_rgb(94, 234, 212),
        );
        painter.text(
            Pos2::new(center.x, center.y + 8.0),
            Align2::CENTER_CENTER,
            format!("{} bp circular", rec.length),
            FontId::proportional(12.0),
            Color32::LIGHT_GRAY,
        );
    }

    #[allow(clippy::too_many_arguments)]
    fn draw_linear_genome_karyotype(
        &self,
        painter: &Painter,
        rect: Rect,
        rec: &VaultRecord,
        click_pos: Option<Pos2>,
        hover_pos: Option<Pos2>,
        clicked_target: &mut Option<InspectorTarget>,
        hover_tip: &mut Option<String>,
    ) {
        let chrs = &rec.chromosomes;
        if chrs.is_empty() {
            return;
        }
        let max_len = chrs.iter().map(|c| c.length_bp).max().unwrap_or(1) as f32;
        let pad_x = 32.0;
        let top_y = rect.top() + 56.0;
        let max_bar_h = (rect.height() - 115.0).max(80.0);
        let col_w = ((rect.width() - pad_x * 2.0) / (chrs.len() as f32) * self.zoom.min(3.5)).max(22.0);
        let pan_px = (self.pan_norm - 0.5) * rect.width() * (self.zoom.min(3.5) - 1.0).max(0.0);

        painter.text(
            Pos2::new(rect.left() + 14.0, rect.top() + 18.0),
            Align2::LEFT_CENTER,
            "Karyotype Ideograms (GC% Cyan-Blue)  |  Rose = Annotated Centromere  |  Gold Pin = Gene Locus",
            FontId::proportional(11.0),
            Color32::from_rgb(148, 163, 184),
        );

        let bar_rect_for = |idx: usize, length_bp: u64| -> Option<Rect> {
            let x = rect.left() + pad_x + (idx as f32) * col_w - pan_px;
            if x + col_w < rect.left() || x > rect.right() {
                return None;
            }
            let h = ((length_bp as f32 / max_len) * max_bar_h).max(16.0);
            Some(Rect::from_min_size(
                Pos2::new(x + 3.0, top_y + (max_bar_h - h)),
                Vec2::new((col_w - 8.0).clamp(10.0, 26.0), h),
            ))
        };

        for (i, chr) in chrs.iter().enumerate() {
            let Some(bar_rect) = bar_rect_for(i, chr.length_bp) else {
                continue;
            };
            let gc_norm = ((chr.gc_percent - 34.0) / 16.0).clamp(0.0, 1.0);
            let bar_col = Color32::from_rgb(
                (38.0 + gc_norm * 50.0) as u8,
                (130.0 + gc_norm * 75.0) as u8,
                (195.0 - gc_norm * 35.0) as u8,
            );
            painter.rect_filled(bar_rect, CornerRadius::same(6), bar_col);

            if let Some(cen) = chr.centromere_bp {
                let cen_frac = (cen as f32 / (chr.length_bp.max(1) as f32)).clamp(0.1, 0.9);
                let cy = bar_rect.top() + cen_frac * bar_rect.height();
                let cen_rect = Rect::from_center_size(
                    Pos2::new(bar_rect.center().x, cy),
                    Vec2::new(bar_rect.width(), 5.0),
                );
                painter.rect_filled(cen_rect, CornerRadius::ZERO, Color32::from_rgb(244, 63, 94));
            }

            painter.text(
                Pos2::new(bar_rect.center().x, bar_rect.bottom() + 14.0),
                Align2::CENTER_CENTER,
                &chr.name,
                FontId::proportional(11.5),
                Color32::WHITE,
            );

            if let Some(hp) = hover_pos {
                if bar_rect.expand(4.0).contains(hp) {
                    let cen_str = chr
                        .centromere_bp
                        .map(|c| format!("{} bp", c))
                        .unwrap_or_else(|| "Unknown".to_string());
                    *hover_tip = Some(format!(
                        "Chr {} ({}) | {} bp | GC {:.1}% | Centromere: {}",
                        chr.name, chr.refseq_accession, chr.length_bp, chr.gc_percent, cen_str
                    ));
                }
            }
            if let Some(cp) = click_pos {
                if bar_rect.expand(4.0).contains(cp) {
                    *clicked_target = Some(InspectorTarget::Chromosome(chr.clone()));
                }
            }
        }

        for ann in &rec.annotations {
            if let Some(cname) = &ann.chromosome {
                if let Some((i, chr)) = chrs.iter().enumerate().find(|(_, c)| &c.name == cname) {
                    let Some(bar_rect) = bar_rect_for(i, chr.length_bp) else {
                        continue;
                    };
                    let frac = (ann.start as f32 / chr.length_bp.max(1) as f32).clamp(0.0, 1.0);
                    let py = bar_rect.top() + frac * bar_rect.height();
                    let pin = Pos2::new(bar_rect.center().x, py);
                    painter.circle_filled(pin, 5.0, Color32::from_rgb(250, 204, 21));
                    painter.circle_stroke(pin, 5.0, Stroke::new(1.0_f32, Color32::from_rgb(15, 23, 42)));
                    if let Some(hp) = hover_pos {
                        if pin.distance(hp) <= 9.0 {
                            *hover_tip = Some(format!(
                                "Pin {} on Chr {}: {}..{} ({}) — {}",
                                ann.symbol, cname, ann.start, ann.end, ann.strand.symbol(), ann.product
                            ));
                        }
                    }
                    if let Some(cp) = click_pos {
                        if pin.distance(cp) <= 8.0 {
                            *clicked_target = Some(InspectorTarget::Annotation(ann.clone()));
                        }
                    }
                }
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn draw_linear_chromosome_map(
        &self,
        painter: &Painter,
        rect: Rect,
        rec: &VaultRecord,
        click_pos: Option<Pos2>,
        hover_pos: Option<Pos2>,
        clicked_target: &mut Option<InspectorTarget>,
        hover_tip: &mut Option<String>,
    ) {
        let (win_s, win_e) = self.visible_bp_window(rec.length);
        let span = (win_e.saturating_sub(win_s).max(1)) as f32;
        let left = rect.left() + 44.0;
        let width = (rect.width() - 80.0).max(80.0);

        let ideo_y = rect.top() + 40.0;
        for band in &rec.cytobands {
            let x0 = left + (band.start as f32 / rec.length.max(1) as f32) * width;
            let x1 = left + (band.end as f32 / rec.length.max(1) as f32) * width;
            let col = match band.stain.as_str() {
                "acen" => Color32::from_rgb(225, 29, 72),
                "gpos75" => Color32::from_rgb(51, 65, 85),
                "gpos50" => Color32::from_rgb(71, 85, 105),
                "gpos25" => Color32::from_rgb(100, 116, 139),
                _ => Color32::from_rgb(148, 163, 184),
            };
            let br = Rect::from_min_max(
                Pos2::new(x0, ideo_y),
                Pos2::new(x1.max(x0 + 2.0), ideo_y + 20.0),
            );
            painter.rect_filled(br, CornerRadius::same(3), col);
            if let Some(hp) = hover_pos {
                if br.expand(2.0).contains(hp) {
                    *hover_tip = Some(format!(
                        "Band {} ({}) | {}..{} bp",
                        band.name, band.stain, band.start, band.end
                    ));
                }
            }
        }
        let vx0 = left + (win_s as f32 / rec.length.max(1) as f32) * width;
        let vx1 = left + (win_e as f32 / rec.length.max(1) as f32) * width;
        painter.rect_stroke(
            Rect::from_min_max(
                Pos2::new(vx0, ideo_y - 3.0),
                Pos2::new(vx1.max(vx0 + 4.0), ideo_y + 23.0),
            ),
            CornerRadius::same(2),
            Stroke::new(2.0_f32, Color32::from_rgb(250, 204, 21)),
            StrokeKind::Outside,
        );

        let track_y = rect.top() + 125.0;
        painter.line_segment(
            [Pos2::new(left, track_y), Pos2::new(left + width, track_y)],
            Stroke::new(2.0_f32, Color32::from_rgb(71, 85, 105)),
        );
        for tick in 0..=4 {
            let frac = tick as f32 / 4.0;
            let tx = left + frac * width;
            let bp = win_s + ((win_e.saturating_sub(win_s)) as f32 * frac).round() as u64;
            painter.line_segment(
                [Pos2::new(tx, track_y - 4.0), Pos2::new(tx, track_y + 4.0)],
                Stroke::new(1.0_f32, Color32::from_rgb(100, 116, 139)),
            );
            painter.text(
                Pos2::new(tx, track_y - 28.0),
                Align2::CENTER_CENTER,
                format!("{:.2} Mb", bp as f64 / 1_000_000.0),
                FontId::proportional(9.5),
                Color32::from_rgb(148, 163, 184),
            );
        }

        let mut prev_cx = -999.0f32;
        let mut prev_stagger = false;
        for ann in &rec.annotations {
            if ann.end < win_s || ann.start > win_e {
                continue;
            }
            let x0 = left + ((ann.start.max(win_s).saturating_sub(win_s)) as f32 / span) * width;
            let x1 = left + ((ann.end.min(win_e).saturating_sub(win_s)) as f32 / span) * width;
            let box_rect = Rect::from_min_size(
                Pos2::new(x0, track_y - 14.0),
                Vec2::new((x1 - x0).max(14.0), 28.0),
            );
            let cx = box_rect.center().x;
            let stagger = if (cx - prev_cx).abs() < 56.0 {
                !prev_stagger
            } else {
                false
            };
            prev_cx = cx;
            prev_stagger = stagger;

            if ann.exons.len() > 1 {
                painter.line_segment(
                    [Pos2::new(box_rect.left(), track_y), Pos2::new(box_rect.right(), track_y)],
                    Stroke::new(2.0_f32, Color32::from_rgb(20, 184, 166)),
                );
                for &(es, ee) in &ann.exons {
                    if ee < win_s || es > win_e {
                        continue;
                    }
                    let ex0 = left + ((es.max(win_s).saturating_sub(win_s)) as f32 / span) * width;
                    let ex1 = left + ((ee.min(win_e).saturating_sub(win_s)) as f32 / span) * width;
                    let er = Rect::from_min_size(
                        Pos2::new(ex0, track_y - 12.0),
                        Vec2::new((ex1 - ex0).max(6.0), 24.0),
                    );
                    painter.rect_filled(er, CornerRadius::same(3), Color32::from_rgb(20, 184, 166));
                }
            } else {
                painter.rect_filled(box_rect, CornerRadius::same(5), Color32::from_rgb(20, 184, 166));
            }
            let ly = if stagger {
                box_rect.bottom() + 12.0
            } else {
                box_rect.top() - 12.0
            };
            painter.text(
                Pos2::new(cx, ly),
                Align2::CENTER_CENTER,
                &ann.symbol,
                FontId::proportional(12.0),
                Color32::WHITE,
            );
            if let Some(hp) = hover_pos {
                if box_rect.expand(5.0).contains(hp) {
                    *hover_tip = Some(format!(
                        "{} ({}) | {}..{} ({}) | {}",
                        ann.symbol, ann.feature_type, ann.start, ann.end, ann.strand.symbol(), ann.product
                    ));
                }
            }
            if let Some(cp) = click_pos {
                if box_rect.expand(5.0).contains(cp) {
                    *clicked_target = Some(InspectorTarget::Annotation(ann.clone()));
                }
            }
        }

        let orth_y = rect.top() + 275.0;
        painter.line_segment(
            [Pos2::new(left, orth_y), Pos2::new(left + width, orth_y)],
            Stroke::new(2.0_f32, Color32::from_rgb(99, 102, 241)),
        );
        let synteny_banner = if rec.orthologs.is_empty() {
            format!(
                "Synteny Track: 0 comparative ortholog links loaded for {}",
                rec.accession
            )
        } else {
            let mut targets: Vec<String> = Vec::new();
            for o in &rec.orthologs {
                let tag = format!("{} ({})", o.target_organism, o.target_accession);
                if !targets.contains(&tag) {
                    targets.push(tag);
                }
            }
            format!(
                "Comparative {} {} Synteny -> {}",
                rec.organism,
                rec.accession,
                targets.join(" & ")
            )
        };
        painter.text(
            Pos2::new(left, orth_y + 18.0),
            Align2::LEFT_CENTER,
            synteny_banner,
            FontId::proportional(11.5),
            Color32::from_rgb(165, 180, 252),
        );

        let target_scale_len = rec
            .orthologs
            .iter()
            .map(|o| o.target_end)
            .max()
            .unwrap_or(rec.length)
            .max(rec.length)
            .max(1) as f32;

        let mut prev_orth_x = -999.0f32;
        let mut orth_stagger = false;
        for orth in &rec.orthologs {
            if orth.query_end < win_s || orth.query_start > win_e {
                continue;
            }
            let qx = left + ((orth.query_start.max(win_s).saturating_sub(win_s)) as f32 / span) * width;
            let tx = left + (orth.target_start as f32 / target_scale_len).clamp(0.0, 1.0) * width;
            let ribbon_col = if orth.inverted {
                Color32::from_rgb(251, 146, 60)
            } else {
                Color32::from_rgb(56, 189, 248)
            };
            let p_top = Pos2::new(qx, track_y + 16.0);
            let p_bot = Pos2::new(tx, orth_y - 8.0);
            painter.line_segment([p_top, p_bot], Stroke::new(3.0_f32, ribbon_col));
            let node_rect = Rect::from_center_size(Pos2::new(tx, orth_y), Vec2::new(16.0, 14.0));
            painter.rect_filled(node_rect, CornerRadius::same(4), ribbon_col);

            orth_stagger = if (tx - prev_orth_x).abs() < 64.0 {
                !orth_stagger
            } else {
                false
            };
            prev_orth_x = tx;
            let o_lbl_y = if orth_stagger { orth_y + 46.0 } else { orth_y + 34.0 };
            painter.text(
                Pos2::new(tx, o_lbl_y),
                Align2::CENTER_CENTER,
                &orth.gene_symbol,
                FontId::proportional(10.0),
                Color32::from_rgb(226, 232, 240),
            );

            if let Some(hp) = hover_pos {
                if node_rect.expand(6.0).contains(hp) || p_bot.distance(hp) <= 14.0 {
                    *hover_tip = Some(format!(
                        "{} -> {} {} ({}..{}, {:.1}% ID{})",
                        orth.gene_symbol,
                        orth.target_organism,
                        orth.target_accession,
                        orth.target_start,
                        orth.target_end,
                        orth.identity_pct,
                        if orth.inverted { ", Inverted" } else { "" }
                    ));
                }
            }
            if let Some(cp) = click_pos {
                if node_rect.expand(6.0).contains(cp) || p_bot.distance(cp) <= 14.0 {
                    *clicked_target = Some(InspectorTarget::Ortholog(orth.clone()));
                }
            }
        }

        if let Some(hp) = hover_pos {
            if hp.x >= left && hp.x <= left + width && rect.contains(hp) {
                painter.line_segment(
                    [Pos2::new(hp.x, rect.top() + 72.0), Pos2::new(hp.x, orth_y + 10.0)],
                    Stroke::new(1.0_f32, Color32::from_rgba_unmultiplied(148, 163, 184, 120)),
                );
                if hover_tip.is_none() {
                    let bp = win_s + (((hp.x - left) / width) * span).round() as u64;
                    *hover_tip = Some(format!("{} | Coordinate: {} bp", rec.accession, bp));
                }
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn draw_nucleotide_track(
        &self,
        painter: &Painter,
        rect: Rect,
        rec: &VaultRecord,
        click_pos: Option<Pos2>,
        hover_pos: Option<Pos2>,
        clicked_target: &mut Option<InspectorTarget>,
        hover_tip: &mut Option<String>,
    ) {
        let (win_s, win_e) = self.visible_bp_window(rec.length);
        let span = (win_e.saturating_sub(win_s).max(1)) as f32;
        let left = rect.left() + 48.0;
        let width = (rect.width() - 84.0).max(80.0);
        let axis_y = rect.top() + 92.0;

        painter.line_segment(
            [Pos2::new(left, axis_y), Pos2::new(left + width, axis_y)],
            Stroke::new(2.0_f32, Color32::from_rgb(100, 116, 139)),
        );
        for tick in 0..=4 {
            let frac = tick as f32 / 4.0;
            let tx = left + frac * width;
            let bp = win_s + ((win_e.saturating_sub(win_s)) as f32 * frac).round() as u64;
            painter.line_segment(
                [Pos2::new(tx, axis_y - 4.0), Pos2::new(tx, axis_y + 4.0)],
                Stroke::new(1.0_f32, Color32::from_rgb(100, 116, 139)),
            );
            painter.text(
                Pos2::new(tx, axis_y - 54.0),
                Align2::CENTER_CENTER,
                format!("{} bp", bp),
                FontId::proportional(9.5),
                Color32::from_rgb(148, 163, 184),
            );
        }

        for (idx, ann) in rec.annotations.iter().enumerate() {
            if ann.end < win_s || ann.start > win_e {
                continue;
            }
            let x0 = left + ((ann.start.max(win_s).saturating_sub(win_s)) as f32 / span) * width;
            let x1 = left + ((ann.end.min(win_e).saturating_sub(win_s)) as f32 / span) * width;
            let lane_y = axis_y + if idx % 2 == 0 { -34.0 } else { 16.0 };
            let f_col = match ann.feature_type.as_str() {
                "CDS" => Color32::from_rgb(16, 185, 129),
                "primer_bind" | "variation" => Color32::from_rgb(250, 204, 21),
                _ => Color32::from_rgb(56, 189, 248),
            };
            let f_rect = Rect::from_min_size(
                Pos2::new(x0, lane_y),
                Vec2::new((x1 - x0).max(14.0), 22.0),
            );
            if ann.exons.len() > 1 {
                let mid_y = f_rect.center().y;
                painter.line_segment(
                    [Pos2::new(f_rect.left(), mid_y), Pos2::new(f_rect.right(), mid_y)],
                    Stroke::new(2.0_f32, f_col),
                );
                for &(es, ee) in &ann.exons {
                    if ee < win_s || es > win_e {
                        continue;
                    }
                    let ex0 = left + ((es.max(win_s).saturating_sub(win_s)) as f32 / span) * width;
                    let ex1 = left + ((ee.min(win_e).saturating_sub(win_s)) as f32 / span) * width;
                    let er = Rect::from_min_size(
                        Pos2::new(ex0, lane_y),
                        Vec2::new((ex1 - ex0).max(6.0), 22.0),
                    );
                    painter.rect_filled(er, CornerRadius::same(3), f_col);
                }
            } else {
                painter.rect_filled(f_rect, CornerRadius::same(4), f_col);
            }
            let label = match ann.strand {
                Strand::Forward => format!("{} >", ann.symbol),
                Strand::Reverse => format!("< {}", ann.symbol),
                Strand::Unstranded => ann.symbol.clone(),
            };
            painter.text(
                f_rect.center(),
                Align2::CENTER_CENTER,
                label,
                FontId::proportional(10.5),
                Color32::BLACK,
            );
            if let Some(hp) = hover_pos {
                if f_rect.expand(4.0).contains(hp) {
                    let exon_info = if ann.exons.len() > 1 {
                        format!(" [{} exons]", ann.exons.len())
                    } else {
                        String::new()
                    };
                    *hover_tip = Some(format!(
                        "{} ({}) | {}..{} ({}){} | {}",
                        ann.symbol,
                        ann.feature_type,
                        ann.start,
                        ann.end,
                        ann.strand.symbol(),
                        exon_info,
                        ann.product
                    ));
                }
            }
            if let Some(cp) = click_pos {
                if f_rect.expand(4.0).contains(cp) {
                    *clicked_target = Some(InspectorTarget::Annotation(ann.clone()));
                }
            }
        }

        // Window-aligned GC% plot with explicit 0 / 50 / 100% Y-axis ticks
        let gc_top = rect.top() + 162.0;
        let gc_bot = rect.top() + 248.0;
        let gc_h = (gc_bot - gc_top).max(40.0);
        let gc_mid = gc_top + gc_h * 0.5;
        painter.text(
            Pos2::new(left, gc_top - 12.0),
            Align2::LEFT_CENTER,
            format!("Window GC % ({}..{} bp)", win_s, win_e),
            FontId::proportional(10.5),
            Color32::from_rgb(125, 211, 252),
        );
        for (y, lbl, col) in [
            (gc_top, "100%", Color32::from_rgb(30, 41, 59)),
            (gc_mid, "50%", Color32::from_rgb(51, 65, 85)),
            (gc_bot, "0%", Color32::from_rgb(30, 41, 59)),
        ] {
            painter.line_segment([Pos2::new(left, y), Pos2::new(left + width, y)], Stroke::new(1.0_f32, col));
            painter.text(
                Pos2::new(left - 6.0, y),
                Align2::RIGHT_CENTER,
                lbl,
                FontId::proportional(9.5),
                Color32::from_rgb(148, 163, 184),
            );
        }

        let seq_offset = rec.sequence_offset.max(1);
        let seq_end = seq_offset.saturating_add(rec.sequence.len().saturating_sub(1) as u64);
        let mut cursor_gc_text = String::new();
        if !rec.sequence.is_empty() && win_e >= seq_offset && win_s <= seq_end {
            let sub_s = win_s.max(seq_offset);
            let sub_e = win_e.min(seq_end);
            let ls = (sub_s - seq_offset) as usize;
            let le = ((sub_e - seq_offset + 1) as usize).min(rec.sequence.len());
            if le > ls {
                let win_seq = &rec.sequence[ls..le];
                let num_bins = 64usize.min(win_seq.len().max(1));
                let gc_bins = compute_gc_skew_windows(win_seq, num_bins);
                let x_off = left + ((sub_s - win_s) as f32 / span) * width;
                let x_span = ((sub_e - sub_s + 1) as f32 / span) * width;
                let n = gc_bins.len().max(1) as f32;
                for i in 0..gc_bins.len().saturating_sub(1) {
                    let x0 = x_off + ((i as f32 + 0.5) / n) * x_span;
                    let x1 = x_off + ((i as f32 + 1.5) / n) * x_span;
                    let y0 = gc_bot - (gc_bins[i].0.clamp(0.0, 100.0) / 100.0) * gc_h;
                    let y1 = gc_bot - (gc_bins[i + 1].0.clamp(0.0, 100.0) / 100.0) * gc_h;
                    painter.line_segment(
                        [Pos2::new(x0, y0), Pos2::new(x1, y1)],
                        Stroke::new(2.0_f32, Color32::from_rgb(56, 189, 248)),
                    );
                }
                if let Some(hp) = hover_pos {
                    if hp.x >= x_off && hp.x <= x_off + x_span && !gc_bins.is_empty() {
                        let frac = ((hp.x - x_off) / x_span.max(1.0)).clamp(0.0, 0.999);
                        let b_idx = (frac * gc_bins.len() as f32) as usize;
                        cursor_gc_text = format!(" | GC: {:.1}%", gc_bins[b_idx].0);
                    }
                }
            }
        } else {
            painter.text(
                Pos2::new(left + 10.0, gc_mid),
                Align2::LEFT_CENTER,
                "GC% window outside locally cached sequence — click 'Fetch Live Region' to inspect.",
                FontId::proportional(10.5),
                Color32::GRAY,
            );
        }

        // All 3 reading frames (+1, +2, +3) when zoomed to <= 180 bp
        if win_e - win_s <= 180 && win_s >= seq_offset && win_e <= seq_end {
            let ls = (win_s - seq_offset) as usize;
            let le = ((win_e - seq_offset + 1) as usize).min(rec.sequence.len());
            if le >= ls + 3 {
                let sub_dna = &rec.sequence[ls..le];
                let aa0 = translate_dna_frame_with_table(sub_dna, 0, self.genetic_code);
                let aa1 = translate_dna_frame_with_table(sub_dna, 1, self.genetic_code);
                let aa2 = translate_dna_frame_with_table(sub_dna, 2, self.genetic_code);
                painter.text(
                    Pos2::new(left, rect.bottom() - 80.0),
                    Align2::LEFT_CENTER,
                    format!("5'- {} -3'", sub_dna),
                    FontId::monospace(11.0),
                    Color32::from_rgb(167, 243, 208),
                );
                painter.text(
                    Pos2::new(left, rect.bottom() - 60.0),
                    Align2::LEFT_CENTER,
                    format!("AA (+1) [{}]: {}", self.genetic_code.label(), aa0),
                    FontId::monospace(11.0),
                    Color32::from_rgb(253, 224, 71),
                );
                painter.text(
                    Pos2::new(left, rect.bottom() - 42.0),
                    Align2::LEFT_CENTER,
                    format!("AA (+2): {}", aa1),
                    FontId::monospace(11.0),
                    Color32::from_rgb(125, 211, 252),
                );
                painter.text(
                    Pos2::new(left, rect.bottom() - 24.0),
                    Align2::LEFT_CENTER,
                    format!("AA (+3): {}", aa2),
                    FontId::monospace(11.0),
                    Color32::from_rgb(196, 181, 253),
                );
            }
        }

        if let Some(hp) = hover_pos {
            if hp.x >= left && hp.x <= left + width && rect.contains(hp) {
                painter.line_segment(
                    [Pos2::new(hp.x, rect.top() + 28.0), Pos2::new(hp.x, gc_bot + 6.0)],
                    Stroke::new(1.0_f32, Color32::from_rgba_unmultiplied(148, 163, 184, 120)),
                );
                if hover_tip.is_none() {
                    let bp = win_s + (((hp.x - left) / width) * span).round() as u64;
                    *hover_tip = Some(format!("{} | Position: {} bp{}", rec.accession, bp, cursor_gc_text));
                }
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn draw_protein_architecture(
        &self,
        painter: &Painter,
        rect: Rect,
        rec: &VaultRecord,
        click_pos: Option<Pos2>,
        hover_pos: Option<Pos2>,
        clicked_target: &mut Option<InspectorTarget>,
        hover_tip: &mut Option<String>,
    ) {
        let (win_s, win_e) = self.visible_bp_window(rec.length);
        let span = (win_e.saturating_sub(win_s).max(1)) as f32;
        let left = rect.left() + 48.0;
        let width = (rect.width() - 84.0).max(80.0);
        let backbone_y = rect.top() + 108.0;

        painter.rect_filled(
            Rect::from_min_size(Pos2::new(left, backbone_y - 4.0), Vec2::new(width, 8.0)),
            CornerRadius::same(4),
            Color32::from_rgb(71, 85, 105),
        );
        for tick in 0..=4 {
            let frac = tick as f32 / 4.0;
            let tx = left + frac * width;
            let aa_pos = win_s + ((win_e.saturating_sub(win_s)) as f32 * frac).round() as u64;
            painter.text(
                Pos2::new(tx, backbone_y + 26.0),
                Align2::CENTER_CENTER,
                format!("{} aa", aa_pos),
                FontId::proportional(9.5),
                Color32::from_rgb(148, 163, 184),
            );
        }

        let mut prev_pin_x = -999.0f32;
        let mut pin_stagger = false;
        for ann in &rec.annotations {
            if ann.end < win_s || ann.start > win_e {
                continue;
            }
            let x0 = left + ((ann.start.max(win_s).saturating_sub(win_s)) as f32 / span) * width;
            let x1 = left + ((ann.end.min(win_e).saturating_sub(win_s)) as f32 / span) * width;
            if ann.feature_type == "Site" {
                let pin_pos = Pos2::new(0.5 * (x0 + x1), backbone_y - 34.0);
                painter.line_segment(
                    [Pos2::new(pin_pos.x, backbone_y - 14.0), pin_pos],
                    Stroke::new(2.0_f32, Color32::from_rgb(244, 63, 94)),
                );
                painter.circle_filled(pin_pos, 6.0, Color32::from_rgb(244, 63, 94));
                pin_stagger = if (pin_pos.x - prev_pin_x).abs() < 90.0 {
                    !pin_stagger
                } else {
                    false
                };
                prev_pin_x = pin_pos.x;
                let lbl_y = if pin_stagger {
                    pin_pos.y - 26.0
                } else {
                    pin_pos.y - 14.0
                };
                painter.text(
                    Pos2::new(pin_pos.x, lbl_y),
                    Align2::CENTER_CENTER,
                    &ann.symbol,
                    FontId::proportional(10.5),
                    Color32::from_rgb(254, 205, 211),
                );
                if let Some(hp) = hover_pos {
                    if pin_pos.distance(hp) <= 12.0 {
                        *hover_tip = Some(format!(
                            "Site {} | aa {}..{} | {}",
                            ann.symbol, ann.start, ann.end, ann.product
                        ));
                    }
                }
                if let Some(cp) = click_pos {
                    if pin_pos.distance(cp) <= 10.0 {
                        *clicked_target = Some(InspectorTarget::Annotation(ann.clone()));
                    }
                }
            } else {
                let d_col = match ann.symbol.as_str() {
                    "p53_DBD" | "Cyt_c_Oxidase_I" => Color32::from_rgb(14, 165, 233),
                    "Tetramerization" => Color32::from_rgb(168, 85, 247),
                    "TAD1/TAD2" => Color32::from_rgb(16, 185, 129),
                    _ => Color32::from_rgb(245, 158, 11),
                };
                let d_rect = Rect::from_min_size(
                    Pos2::new(x0, backbone_y - 16.0),
                    Vec2::new((x1 - x0).max(16.0), 32.0),
                );
                painter.rect_filled(d_rect, CornerRadius::same(8), d_col);
                painter.text(
                    d_rect.center(),
                    Align2::CENTER_CENTER,
                    &ann.symbol,
                    FontId::proportional(11.5),
                    Color32::WHITE,
                );
                if let Some(hp) = hover_pos {
                    if d_rect.expand(4.0).contains(hp) {
                        *hover_tip = Some(format!(
                            "{} ({}) | aa {}..{} | {}",
                            ann.symbol, ann.feature_type, ann.start, ann.end, ann.product
                        ));
                    }
                }
                if let Some(cp) = click_pos {
                    if d_rect.expand(4.0).contains(cp) {
                        *clicked_target = Some(InspectorTarget::Annotation(ann.clone()));
                    }
                }
            }
        }

        let hydro = compute_kyte_doolittle_profile(&rec.sequence, 9);
        let hy_mid = rect.top() + 245.0;
        let hy_scale = 12.0_f32;
        let y_pos45 = hy_mid - 4.5 * hy_scale;
        let y_tm = hy_mid - 1.6 * hy_scale;
        let y_neg45 = hy_mid + 4.5 * hy_scale;

        painter.text(
            Pos2::new(left, y_pos45 - 12.0),
            Align2::LEFT_CENTER,
            "Kyte-Doolittle Hydropathy (9-aa window)",
            FontId::proportional(10.5),
            Color32::from_rgb(253, 224, 71),
        );
        for (y, lbl, col) in [
            (y_pos45, "+4.5", Color32::from_rgb(30, 41, 59)),
            (hy_mid, "0.0", Color32::from_rgb(51, 65, 85)),
            (y_neg45, "-4.5", Color32::from_rgb(30, 41, 59)),
        ] {
            painter.line_segment([Pos2::new(left, y), Pos2::new(left + width, y)], Stroke::new(1.0_f32, col));
            painter.text(
                Pos2::new(left - 6.0, y),
                Align2::RIGHT_CENTER,
                lbl,
                FontId::proportional(9.5),
                Color32::from_rgb(148, 163, 184),
            );
        }
        // +1.6 Transmembrane (TM) hydrophobic helix threshold line
        painter.line_segment(
            [Pos2::new(left, y_tm), Pos2::new(left + width, y_tm)],
            Stroke::new(1.2_f32, Color32::from_rgb(249, 115, 22)),
        );
        painter.text(
            Pos2::new(left - 6.0, y_tm),
            Align2::RIGHT_CENTER,
            "+1.6",
            FontId::proportional(9.5),
            Color32::from_rgb(251, 146, 60),
        );
        painter.text(
            Pos2::new(left + width, y_tm - 9.0),
            Align2::RIGHT_CENTER,
            "+1.6 TM threshold",
            FontId::proportional(9.5),
            Color32::from_rgb(251, 146, 60),
        );

        let s_idx = (win_s as usize).saturating_sub(1);
        let e_idx = (win_e as usize).min(hydro.len());
        if e_idx > s_idx + 1 {
            for i in s_idx..(e_idx - 1) {
                let x0 = left + (((i as u64 + 1).saturating_sub(win_s)) as f32 / span) * width;
                let x1 = left + (((i as u64 + 2).saturating_sub(win_s)) as f32 / span) * width;
                let y0 = hy_mid - hydro[i] * hy_scale;
                let y1 = hy_mid - hydro[i + 1] * hy_scale;
                let col = if hydro[i] >= 1.6 {
                    Color32::from_rgb(251, 146, 60)
                } else if hydro[i] >= 0.0 {
                    Color32::from_rgb(250, 204, 21)
                } else {
                    Color32::from_rgb(56, 189, 248)
                };
                painter.line_segment([Pos2::new(x0, y0), Pos2::new(x1, y1)], Stroke::new(2.0_f32, col));
            }
        }

        if let Some(hp) = hover_pos {
            if hp.x >= left && hp.x <= left + width && rect.contains(hp) {
                painter.line_segment(
                    [Pos2::new(hp.x, rect.top() + 28.0), Pos2::new(hp.x, y_neg45 + 6.0)],
                    Stroke::new(1.0_f32, Color32::from_rgba_unmultiplied(148, 163, 184, 120)),
                );
                if hover_tip.is_none() {
                    let aa_pos = win_s + (((hp.x - left) / width) * span).round() as u64;
                    let idx = (aa_pos as usize).saturating_sub(1);
                    let kd_txt = hydro
                        .get(idx)
                        .map(|v| format!(" | KD: {:+.2}", v))
                        .unwrap_or_default();
                    *hover_tip = Some(format!("{} | Residue {} aa{}", rec.accession, aa_pos, kd_txt));
                }
            }
        }
    }

    fn active_set_records_for_summary(&self) -> Vec<VaultRecord> {
        if let Some(ref sname) = self.active_set_filter {
            self.vault.get_records_in_set(sname).unwrap_or_default()
        } else {
            self.cached_records.clone()
        }
    }

    fn export_active_set_summary(&mut self, as_json: bool) {
        let set_name = self
            .active_set_filter
            .clone()
            .unwrap_or_else(|| String::from("All Cached Records"));
        let records = self.active_set_records_for_summary();
        let summary = compute_set_genomic_summary(&set_name, &records);
        let stem = sanitize_set_filename(self.active_set_filter.as_deref())
            .trim_end_matches(".fasta")
            .to_string();
        if as_json {
            let path = format!("{stem}_summary.json");
            match format_set_summary_json(&summary)
                .and_then(|txt| std::fs::write(&path, txt).map_err(|e| e.to_string()))
            {
                Ok(()) => {
                    self.status_toast = format!(
                        "Exported Set Genomic Summary JSON ({} seqs, N50={}) -> ./{}",
                        summary.sequence_count, summary.n50_length, path
                    );
                }
                Err(e) => self.status_toast = format!("Summary JSON export error: {e}"),
            }
        } else {
            let path = format!("{stem}_summary.csv");
            let csv = format_set_summary_csv(&summary);
            match std::fs::write(&path, csv) {
                Ok(()) => {
                    self.status_toast = format!(
                        "Exported Set Genomic Summary CSV ({} seqs, N50={}) -> ./{}",
                        summary.sequence_count, summary.n50_length, path
                    );
                }
                Err(e) => self.status_toast = format!("Summary CSV export error: {e}"),
            }
        }
    }

    fn run_active_set_kmer_audit(&mut self) {
        let set_name = self
            .active_set_filter
            .clone()
            .unwrap_or_else(|| String::from("All Cached Records"));
        let records = self.active_set_records_for_summary();
        let audit = compute_set_kmer_audit(&set_name, &records, self.kmer_audit_k, 0.90);
        self.status_toast = format!(
            "K-mer & ORF Audit ({}): {} records, {} pairs, {} near-duplicate pair(s).",
            audit.set_name, audit.record_count, audit.pair_count, audit.near_duplicate_pairs
        );
        self.last_kmer_audit = Some(audit);
    }

    fn export_active_set_kmer_audit(&mut self, as_json: bool) {
        if self.last_kmer_audit.is_none() {
            self.run_active_set_kmer_audit();
        }
        let Some(audit) = self.last_kmer_audit.as_ref() else {
            return;
        };
        let stem = sanitize_set_filename(self.active_set_filter.as_deref())
            .trim_end_matches(".fasta")
            .to_string();
        if as_json {
            let path = format!("{stem}_kmer_orf_audit.json");
            match format_set_kmer_audit_json(audit)
                .and_then(|txt| std::fs::write(&path, txt).map_err(|e| e.to_string()))
            {
                Ok(()) => {
                    self.status_toast = format!("Exported K-mer & ORF Audit JSON -> ./{path}");
                }
                Err(e) => self.status_toast = format!("K-mer Audit JSON export error: {e}"),
            }
        } else {
            let path = format!("{stem}_kmer_orf_audit.csv");
            let csv = format_set_kmer_audit_csv(audit);
            match std::fs::write(&path, csv) {
                Ok(()) => {
                    self.status_toast = format!("Exported K-mer & ORF Audit CSV -> ./{path}");
                }
                Err(e) => self.status_toast = format!("K-mer Audit CSV export error: {e}"),
            }
        }
    }

    fn render_kmer_audit_modal(&mut self, ctx: &egui::Context) {
        let mut open = self.show_kmer_audit_modal;
        let mut rerun = false;
        let mut export_csv = false;
        let mut export_json = false;
        egui::Window::new("Set K-mer Jaccard & 6-Frame ORF Audit")
            .open(&mut open)
            .collapsible(false)
            .resizable(true)
            .default_width(680.0)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.label("Nucleotide k-mer size:");
                    for k_opt in [7usize, 9, 11, 15] {
                        if ui
                            .selectable_label(self.kmer_audit_k == k_opt, format!("k={k_opt}"))
                            .clicked()
                        {
                            self.kmer_audit_k = k_opt;
                            rerun = true;
                        }
                    }
                    if ui.button("Recompute").clicked() {
                        rerun = true;
                    }
                    if ui.button("Export CSV").clicked() {
                        export_csv = true;
                    }
                    if ui.button("Export JSON").clicked() {
                        export_json = true;
                    }
                });
                ui.separator();
                if let Some(audit) = &self.last_kmer_audit {
                    ui.strong(format!(
                        "Set: {} | Records: {} | Pairs: {} | Near-Duplicates (>=90%): {}",
                        audit.set_name,
                        audit.record_count,
                        audit.pair_count,
                        audit.near_duplicate_pairs
                    ));
                    ui.add_space(4.0);
                    egui::ScrollArea::vertical().max_height(320.0).show(ui, |ui| {
                        ui.label(egui::RichText::new("Per-Record GC/AT Skew & Longest 6-Frame ORF").strong());
                        egui::Grid::new("kmer_record_grid").striped(true).show(ui, |ui| {
                            ui.strong("Accession");
                            ui.strong("Len");
                            ui.strong("K-mers");
                            ui.strong("GC Skew");
                            ui.strong("Longest ORF");
                            ui.end_row();
                            for r in &audit.records {
                                ui.monospace(&r.accession);
                                ui.small(format!("{}", r.cached_len));
                                ui.small(format!("{}", r.distinct_kmers));
                                ui.small(
                                    r.gc_skew
                                        .map(|v| format!("{v:+.3}"))
                                        .unwrap_or_else(|| "-".to_string()),
                                );
                                let orf_txt = match (
                                    r.longest_orf_aa,
                                    r.longest_orf_frame,
                                    &r.longest_orf_coords,
                                ) {
                                    (Some(aa), Some(fr), Some(coords)) => {
                                        format!("{aa} aa (f{fr:+}, {coords})")
                                    }
                                    _ => "-".to_string(),
                                };
                                ui.small(orf_txt);
                                ui.end_row();
                            }
                        });
                        if !audit.pairs.is_empty() {
                            ui.add_space(8.0);
                            ui.label(egui::RichText::new("Pairwise K-mer Jaccard Similarity").strong());
                            egui::Grid::new("kmer_pair_grid").striped(true).show(ui, |ui| {
                                ui.strong("Record A");
                                ui.strong("Record B");
                                ui.strong("Shared");
                                ui.strong("Jaccard");
                                ui.strong("Containment");
                                ui.strong("Flag");
                                ui.end_row();
                                for p in &audit.pairs {
                                    ui.monospace(&p.accession_a);
                                    ui.monospace(&p.accession_b);
                                    ui.small(format!("{}", p.shared_kmers));
                                    ui.small(format!("{:.4}", p.jaccard_similarity));
                                    ui.small(format!("{:.4}", p.containment_max));
                                    if p.near_duplicate_flag {
                                        ui.colored_label(
                                            Color32::from_rgb(251, 191, 36),
                                            "NEAR-DUP",
                                        );
                                    } else {
                                        ui.small("distinct");
                                    }
                                    ui.end_row();
                                }
                            });
                        }
                    });
                }
            });
        self.show_kmer_audit_modal = open;
        if rerun {
            self.run_active_set_kmer_audit();
        }
        if export_csv {
            self.export_active_set_kmer_audit(false);
        }
        if export_json {
            self.export_active_set_kmer_audit(true);
        }
    }

    fn run_active_set_codon_audit(&mut self) {
        let set_name = self
            .active_set_filter
            .clone()
            .unwrap_or_else(|| String::from("All Cached Records"));
        let records = self.active_set_records_for_summary();
        let audit = compute_set_codon_usage_audit(&set_name, &records, self.codon_audit_table);
        self.status_toast = format!(
            "Codon & CpG Audit ({}): {} seqs, mean ENC {:.2}, mean CpG O/E {:.3}, {} CpG-depleted.",
            audit.set_name,
            audit.analyzed_sequences,
            audit.mean_enc,
            audit.mean_cpg_oe,
            audit.cpg_depleted_count
        );
        self.last_codon_audit = Some(audit);
    }

    fn export_active_set_codon_audit(&mut self, as_json: bool) {
        if self.last_codon_audit.is_none() {
            self.run_active_set_codon_audit();
        }
        let Some(audit) = self.last_codon_audit.as_ref() else {
            return;
        };
        let stem = sanitize_set_filename(self.active_set_filter.as_deref())
            .trim_end_matches(".fasta")
            .to_string();
        if as_json {
            let path = format!("{stem}_codon_cpg_audit.json");
            match format_set_codon_audit_json(audit)
                .and_then(|txt| std::fs::write(&path, txt).map_err(|e| e.to_string()))
            {
                Ok(()) => {
                    self.status_toast = format!("Exported Codon & CpG Audit JSON -> ./{path}");
                }
                Err(e) => self.status_toast = format!("Codon Audit JSON export error: {e}"),
            }
        } else {
            let path = format!("{stem}_codon_cpg_audit.csv");
            let csv = format_set_codon_audit_csv(audit);
            match std::fs::write(&path, csv) {
                Ok(()) => {
                    self.status_toast = format!("Exported Codon & CpG Audit CSV -> ./{path}");
                }
                Err(e) => self.status_toast = format!("Codon Audit CSV export error: {e}"),
            }
        }
    }

    fn render_codon_audit_modal(&mut self, ctx: &egui::Context) {
        let mut open = self.show_codon_audit_modal;
        let mut rerun = false;
        let mut export_csv = false;
        let mut export_json = false;
        egui::Window::new("Set Codon Usage Bias (ENC/RSCU) & CpG O/E Audit")
            .open(&mut open)
            .collapsible(false)
            .resizable(true)
            .default_width(740.0)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.label("Genetic Code:");
                    if ui
                        .selectable_label(
                            self.codon_audit_table == GeneticCode::Standard,
                            "Table 1 (Standard)",
                        )
                        .clicked()
                    {
                        self.codon_audit_table = GeneticCode::Standard;
                        rerun = true;
                    }
                    if ui
                        .selectable_label(
                            self.codon_audit_table == GeneticCode::VertebrateMitochondrial,
                            "Table 2 (Vert. Mito)",
                        )
                        .clicked()
                    {
                        self.codon_audit_table = GeneticCode::VertebrateMitochondrial;
                        rerun = true;
                    }
                    if ui.button("Recompute").clicked() {
                        rerun = true;
                    }
                    if ui.button("Export CSV").clicked() {
                        export_csv = true;
                    }
                    if ui.button("Export JSON").clicked() {
                        export_json = true;
                    }
                });
                ui.separator();
                if let Some(audit) = &self.last_codon_audit {
                    ui.strong(format!(
                        "Set: {} | {} | Seqs: {} | Mean ENC: {:.2} | Mean GC3: {:.1}% | Mean CpG O/E: {:.3} (Depleted: {})",
                        audit.set_name,
                        audit.genetic_code,
                        audit.analyzed_sequences,
                        audit.mean_enc,
                        audit.mean_gc3_pct,
                        audit.mean_cpg_oe,
                        audit.cpg_depleted_count
                    ));
                    ui.add_space(4.0);
                    egui::ScrollArea::vertical().max_height(320.0).show(ui, |ui| {
                        egui::Grid::new("codon_audit_grid").striped(true).show(ui, |ui| {
                            ui.strong("Accession");
                            ui.strong("Codons");
                            ui.strong("GC1/2/3%");
                            ui.strong("ENC");
                            ui.strong("Top RSCU");
                            ui.strong("CpG O/E");
                            ui.strong("TpA O/E");
                            ui.strong("Ori / Ter bp");
                            ui.end_row();
                            for r in &audit.rows {
                                ui.monospace(&r.accession);
                                ui.small(format!("{}", r.codon_count));
                                ui.small(format!("{:.0}/{:.0}/{:.0}", r.gc1_pct, r.gc2_pct, r.gc3_pct));
                                ui.small(format!("{:.2}", r.effective_number_of_codons));
                                ui.small(format!("{} ({:.2})", r.dominant_codon, r.dominant_codon_rscu));
                                ui.small(format!("{:.3}", r.cpg_oe));
                                ui.small(format!("{:.3}", r.tpa_oe));
                                let ot = match (r.cum_gc_skew_min_bp, r.cum_gc_skew_max_bp) {
                                    (Some(o), Some(t)) => format!("{o} / {t}"),
                                    _ => "-".to_string(),
                                };
                                ui.small(ot);
                                ui.end_row();
                            }
                        });
                    });
                }
            });
        self.show_codon_audit_modal = open;
        if rerun {
            self.run_active_set_codon_audit();
        }
        if export_csv {
            self.export_active_set_codon_audit(false);
        }
        if export_json {
            self.export_active_set_codon_audit(true);
        }
    }

    fn run_active_set_biophysical_audit(&mut self) {
        let set_name = self
            .active_set_filter
            .clone()
            .unwrap_or_else(|| String::from("All Cached Records"));
        let records = self.active_set_records_for_summary();
        let audit = compute_set_biophysical_audit(&set_name, &records, self.codon_audit_table);
        self.status_toast = format!(
            "Biophysical & Digest Audit ({}): {} recs, mean MW {:.2} kDa, mean pI {:.2}, mean GRAVY {:.3}, {} restriction sites.",
            audit.set_name,
            audit.analyzed_records,
            audit.mean_mw_kda,
            audit.mean_pi,
            audit.mean_gravy,
            audit.total_restriction_sites
        );
        self.last_biophysical_audit = Some(audit);
    }

    fn export_active_set_biophysical_audit(&mut self, as_json: bool) {
        if self.last_biophysical_audit.is_none() {
            self.run_active_set_biophysical_audit();
        }
        let Some(audit) = self.last_biophysical_audit.as_ref() else {
            return;
        };
        let stem = sanitize_set_filename(self.active_set_filter.as_deref())
            .trim_end_matches(".fasta")
            .to_string();
        if as_json {
            let path = format!("{stem}_biophysical_audit.json");
            match format_set_biophysical_audit_json(audit)
                .and_then(|txt| std::fs::write(&path, txt).map_err(|e| e.to_string()))
            {
                Ok(()) => {
                    self.status_toast = format!("Exported Biophysical Audit JSON -> ./{path}");
                }
                Err(e) => self.status_toast = format!("Biophysical Audit JSON export error: {e}"),
            }
        } else {
            let path = format!("{stem}_biophysical_audit.csv");
            let csv = format_set_biophysical_audit_csv(audit);
            match std::fs::write(&path, csv) {
                Ok(()) => {
                    self.status_toast = format!("Exported Biophysical Audit CSV -> ./{path}");
                }
                Err(e) => self.status_toast = format!("Biophysical Audit CSV export error: {e}"),
            }
        }
    }

    fn render_biophysical_audit_modal(&mut self, ctx: &egui::Context) {
        let mut open = self.show_biophysical_audit_modal;
        let mut rerun = false;
        let mut export_csv = false;
        let mut export_json = false;
        egui::Window::new("Set Biophysical (MW / pI / GRAVY / TM) & Restriction Digest Audit")
            .open(&mut open)
            .collapsible(false)
            .resizable(true)
            .default_width(820.0)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.label("ORF Code:");
                    if ui
                        .selectable_label(
                            self.codon_audit_table == GeneticCode::Standard,
                            "Table 1 (Standard)",
                        )
                        .clicked()
                    {
                        self.codon_audit_table = GeneticCode::Standard;
                        rerun = true;
                    }
                    if ui
                        .selectable_label(
                            self.codon_audit_table == GeneticCode::VertebrateMitochondrial,
                            "Table 2 (Vert. Mito)",
                        )
                        .clicked()
                    {
                        self.codon_audit_table = GeneticCode::VertebrateMitochondrial;
                        rerun = true;
                    }
                    if ui.button("Recompute").clicked() {
                        rerun = true;
                    }
                    if ui.button("Export CSV").clicked() {
                        export_csv = true;
                    }
                    if ui.button("Export JSON").clicked() {
                        export_json = true;
                    }
                });
                ui.separator();
                if let Some(audit) = &self.last_biophysical_audit {
                    ui.strong(format!(
                        "Set: {} | Recs: {} | Mean MW: {:.2} kDa | Mean pI: {:.2} | Mean GRAVY: {:.3} | Mean Aliphatic: {:.1} | TM Recs: {} | Digest Sites: {}",
                        audit.set_name,
                        audit.analyzed_records,
                        audit.mean_mw_kda,
                        audit.mean_pi,
                        audit.mean_gravy,
                        audit.mean_aliphatic_index,
                        audit.total_tm_helix_records,
                        audit.total_restriction_sites
                    ));
                    ui.add_space(4.0);
                    egui::ScrollArea::vertical().max_height(320.0).show(ui, |ui| {
                        egui::Grid::new("biophysical_audit_grid").striped(true).show(ui, |ui| {
                            ui.strong("Accession");
                            ui.strong("AA");
                            ui.strong("MW kDa");
                            ui.strong("pI");
                            ui.strong("Q(7.4)");
                            ui.strong("GRAVY");
                            ui.strong("Aliph.");
                            ui.strong("TM");
                            ui.strong("H (bits)");
                            ui.strong("Digest Sites");
                            ui.end_row();
                            for r in &audit.rows {
                                ui.monospace(&r.accession);
                                ui.small(format!("{}", r.aa_length));
                                ui.small(format!("{:.2}", r.molecular_weight_kda));
                                ui.small(format!("{:.2}", r.isoelectric_point_pi));
                                ui.small(format!("{:+.1}", r.net_charge_ph74));
                                ui.small(format!("{:+.2}", r.gravy));
                                ui.small(format!("{:.1}", r.aliphatic_index));
                                ui.small(format!("{}", r.tm_helix_segments));
                                ui.small(format!("{:.2}", r.shannon_entropy_bits));
                                ui.small(format!("{} ({})", r.restriction_sites_total, r.restriction_enzyme_summary));
                                ui.end_row();
                            }
                        });
                    });
                }
            });
        self.show_biophysical_audit_modal = open;
        if rerun {
            self.run_active_set_biophysical_audit();
        }
        if export_csv {
            self.export_active_set_biophysical_audit(false);
        }
        if export_json {
            self.export_active_set_biophysical_audit(true);
        }
    }

    fn run_active_set_primer_audit(&mut self) {
        let set_name = self
            .active_set_filter
            .clone()
            .unwrap_or_else(|| String::from("All Cached Records"));
        let records = self.active_set_records_for_summary();
        let audit = compute_set_primer_audit(&set_name, &records, self.primer_audit_na_mm, 250.0);
        self.status_toast = format!(
            "Primer & NN-Tm Audit ({}): {} nt recs ({} Optimal, {} Acceptable), mean Tm {:.2} C, mean amplicon {:.0} bp.",
            audit.set_name,
            audit.analyzed_nucleotide_records,
            audit.optimal_pairs,
            audit.acceptable_pairs,
            audit.mean_primer_tm_c,
            audit.mean_amplicon_len_bp
        );
        self.last_primer_audit = Some(audit);
    }

    fn export_active_set_primer_audit(&mut self, as_json: bool) {
        if self.last_primer_audit.is_none() {
            self.run_active_set_primer_audit();
        }
        let Some(audit) = self.last_primer_audit.as_ref() else {
            return;
        };
        let stem = sanitize_set_filename(self.active_set_filter.as_deref())
            .trim_end_matches(".fasta")
            .to_string();
        if as_json {
            let path = format!("{stem}_primer_audit.json");
            match format_set_primer_audit_json(audit)
                .and_then(|txt| std::fs::write(&path, txt).map_err(|e| e.to_string()))
            {
                Ok(()) => {
                    self.status_toast = format!("Exported Primer Audit JSON -> ./{path}");
                }
                Err(e) => self.status_toast = format!("Primer Audit JSON export error: {e}"),
            }
        } else {
            let path = format!("{stem}_primer_audit.csv");
            let csv = format_set_primer_audit_csv(audit);
            match std::fs::write(&path, csv) {
                Ok(()) => {
                    self.status_toast = format!("Exported Primer Audit CSV -> ./{path}");
                }
                Err(e) => self.status_toast = format!("Primer Audit CSV export error: {e}"),
            }
        }
    }

    fn render_primer_audit_modal(&mut self, ctx: &egui::Context) {
        let mut open = self.show_primer_audit_modal;
        let mut rerun = false;
        let mut export_csv = false;
        let mut export_json = false;
        egui::Window::new("Set PCR Primer & SantaLucia (1998) NN-Tm Amplicon Audit")
            .open(&mut open)
            .collapsible(false)
            .resizable(true)
            .default_width(860.0)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.label("[Na+] (mM):");
                    for &salt in &[25.0_f64, 50.0, 100.0] {
                        if ui
                            .selectable_label(
                                (self.primer_audit_na_mm - salt).abs() < 0.5,
                                format!("{:.0} mM", salt),
                            )
                            .clicked()
                        {
                            self.primer_audit_na_mm = salt;
                            rerun = true;
                        }
                    }
                    if ui.button("Recompute").clicked() {
                        rerun = true;
                    }
                    if ui.button("Export CSV").clicked() {
                        export_csv = true;
                    }
                    if ui.button("Export JSON").clicked() {
                        export_json = true;
                    }
                });
                ui.separator();
                if let Some(audit) = &self.last_primer_audit {
                    ui.strong(format!(
                        "Set: {} | Nt Recs: {} | Optimal: {} | Acceptable: {} | Caution: {} | Mean Tm: {:.2} C | Mean Amplicon: {:.0} bp",
                        audit.set_name,
                        audit.analyzed_nucleotide_records,
                        audit.optimal_pairs,
                        audit.acceptable_pairs,
                        audit.caution_pairs,
                        audit.mean_primer_tm_c,
                        audit.mean_amplicon_len_bp
                    ));
                    ui.add_space(4.0);
                    egui::ScrollArea::vertical().max_height(320.0).show(ui, |ui| {
                        egui::Grid::new("primer_audit_grid").striped(true).show(ui, |ui| {
                            ui.strong("Accession");
                            ui.strong("Fwd (5'->3')");
                            ui.strong("Fwd Tm");
                            ui.strong("Rev (5'->3')");
                            ui.strong("Rev Tm");
                            ui.strong("dTm");
                            ui.strong("Amp bp");
                            ui.strong("Dimer/HP");
                            ui.strong("Grade");
                            ui.end_row();
                            for r in &audit.rows {
                                ui.monospace(&r.accession);
                                ui.monospace(&r.fwd_primer);
                                ui.small(format!("{:.1} C", r.fwd_tm_c));
                                ui.monospace(&r.rev_primer);
                                ui.small(format!("{:.1} C", r.rev_tm_c));
                                ui.small(format!("{:.1} C", r.tm_delta_c));
                                ui.small(format!("{}", r.amplicon_len_bp));
                                ui.small(format!("{}/{}", r.max_self_dimer_bp, r.max_hairpin_stem_bp));
                                ui.small(&r.qc_grade);
                                ui.end_row();
                            }
                        });
                    });
                }
            });
        self.show_primer_audit_modal = open;
        if rerun {
            self.run_active_set_primer_audit();
        }
        if export_csv {
            self.export_active_set_primer_audit(false);
        }
        if export_json {
            self.export_active_set_primer_audit(true);
        }
    }

    fn filtered_palette_items(&self) -> Vec<VaultPaletteItem> {
        let mut items: Vec<VaultPaletteItem> = Vec::new();
        for (idx, gate) in NcbiDataType::ALL.iter().enumerate() {
            items.push(VaultPaletteItem {
                category: String::from("Gate"),
                label: format!("Switch to Gate {}: {}", idx + 1, gate.label()),
                hotkey: format!("{}", idx + 1),
                keywords: format!("gate {} {} {}", idx + 1, gate.label(), gate.viewer_name()),
                action: VaultPaletteAction::SelectGate(*gate),
            });
        }
        items.push(VaultPaletteItem {
            category: String::from("View"),
            label: String::from("Toggle Set Multi-FASTA / Record Viewer"),
            hotkey: String::from("M"),
            keywords: String::from("view multifasta set record viewer toggle"),
            action: VaultPaletteAction::ToggleSetView,
        });
        items.push(VaultPaletteItem {
            category: String::from("View"),
            label: String::from("Reset Viewer Zoom & Camera"),
            hotkey: String::from("0"),
            keywords: String::from("reset zoom pan circular camera"),
            action: VaultPaletteAction::ResetZoom,
        });
        items.push(VaultPaletteItem {
            category: String::from("Export"),
            label: String::from("Export Format: FASTA Region Slice"),
            hotkey: String::new(),
            keywords: String::from("export format fasta slice"),
            action: VaultPaletteAction::SetExportFormat(ExportFormat::Fasta),
        });
        items.push(VaultPaletteItem {
            category: String::from("Export"),
            label: String::from("Export Format: GenBank Feature Slice"),
            hotkey: String::new(),
            keywords: String::from("export format genbank gbk slice"),
            action: VaultPaletteAction::SetExportFormat(ExportFormat::GenBankSlice),
        });
        items.push(VaultPaletteItem {
            category: String::from("Export"),
            label: String::from("Export Format: GFF3 Annotation Slice"),
            hotkey: String::new(),
            keywords: String::from("export format gff3 slice"),
            action: VaultPaletteAction::SetExportFormat(ExportFormat::Gff3),
        });
        items.push(VaultPaletteItem {
            category: String::from("Export"),
            label: String::from("Export Set Genomic Summary (CSV)"),
            hotkey: String::new(),
            keywords: String::from("export set summary csv n50 gc median codon"),
            action: VaultPaletteAction::ExportSetSummaryCsv,
        });
        items.push(VaultPaletteItem {
            category: String::from("Export"),
            label: String::from("Export Set Genomic Summary (JSON)"),
            hotkey: String::new(),
            keywords: String::from("export set summary json n50 gc median codon"),
            action: VaultPaletteAction::ExportSetSummaryJson,
        });
        items.push(VaultPaletteItem {
            category: String::from("Audit"),
            label: String::from("Run Set K-mer Jaccard & 6-Frame ORF Audit"),
            hotkey: String::new(),
            keywords: String::from("kmer jaccard similarity orf 6-frame skew redundancy audit"),
            action: VaultPaletteAction::RunKmerOrfAudit,
        });
        items.push(VaultPaletteItem {
            category: String::from("Audit"),
            label: String::from("Run Set Codon Usage (ENC/RSCU) & CpG O/E Audit"),
            hotkey: String::new(),
            keywords: String::from("codon usage enc rscu gc3 cpg tpa odds ratio ori ter skew audit"),
            action: VaultPaletteAction::RunCodonUsageAudit,
        });
        items.push(VaultPaletteItem {
            category: String::from("Audit"),
            label: String::from("Run Set Biophysical (MW/pI/GRAVY/TM) & Restriction Digest Audit"),
            hotkey: String::new(),
            keywords: String::from("biophysical protein mw pi isoelectric gravy aliphatic tm helix shannon entropy restriction digest audit"),
            action: VaultPaletteAction::RunBiophysicalAudit,
        });
        items.push(VaultPaletteItem {
            category: String::from("Audit"),
            label: String::from("Run Set PCR Primer & SantaLucia NN-Tm Amplicon Audit"),
            hotkey: String::new(),
            keywords: String::from("primer pcr amplicon santalucia nearest neighbor tm melting dimer hairpin oligo audit"),
            action: VaultPaletteAction::RunPrimerAudit,
        });
        items.push(VaultPaletteItem {
            category: String::from("Set"),
            label: String::from("Filter Set: All Cached Records"),
            hotkey: String::new(),
            keywords: String::from("set all cached records filter"),
            action: VaultPaletteAction::SelectSet(None),
        });
        for s in &self.sets {
            items.push(VaultPaletteItem {
                category: String::from("Set"),
                label: format!("Open Set: {} ({} records)", s.name, s.member_accessions.len()),
                hotkey: String::new(),
                keywords: format!("set {} {}", s.name, s.query_origin),
                action: VaultPaletteAction::SelectSet(Some(s.name.clone())),
            });
        }
        for rec in &self.cached_records {
            items.push(VaultPaletteItem {
                category: String::from("Record"),
                label: format!("Jump to {} — {} ({})", rec.accession, rec.organism, rec.data_type.label()),
                hotkey: String::new(),
                keywords: format!("{} {} {} {}", rec.accession, rec.organism, rec.title, rec.data_type.label()),
                action: VaultPaletteAction::SelectRecord(rec.accession.clone()),
            });
        }
        items.push(VaultPaletteItem {
            category: String::from("Dialog"),
            label: String::from("Open Upload / Paste Accession List"),
            hotkey: String::new(),
            keywords: String::from("upload paste accession list batch"),
            action: VaultPaletteAction::OpenAccessionModal,
        });
        items.push(VaultPaletteItem {
            category: String::from("Dialog"),
            label: String::from("Open Settings / NCBI API Key"),
            hotkey: String::new(),
            keywords: String::from("settings api key ncbi"),
            action: VaultPaletteAction::OpenSettings,
        });
        items.push(VaultPaletteItem {
            category: String::from("Help"),
            label: String::from("Toggle About GenBankVault"),
            hotkey: String::from("F1"),
            keywords: String::from("about help license version"),
            action: VaultPaletteAction::ToggleAbout,
        });

        let mut scored: Vec<(i32, usize, VaultPaletteItem)> = items
            .into_iter()
            .enumerate()
            .filter_map(|(idx, item)| {
                vault_fuzzy_score(&self.command_palette_query, &item.label, &item.keywords)
                    .map(|sc| (sc, idx, item))
            })
            .collect();
        scored.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
        scored.into_iter().map(|(_, _, item)| item).collect()
    }

    fn execute_palette_action(&mut self, action: VaultPaletteAction) {
        match action {
            VaultPaletteAction::SelectGate(gate) => {
                self.active_gate = gate;
                self.central_view_mode = CentralViewMode::RecordViewer;
                if let Some(rec) = self
                    .cached_records
                    .iter()
                    .find(|r| r.data_type == gate)
                    .cloned()
                {
                    self.select_record(rec);
                }
            }
            VaultPaletteAction::ToggleSetView => {
                self.central_view_mode = match self.central_view_mode {
                    CentralViewMode::RecordViewer => {
                        self.multifasta_dirty = true;
                        CentralViewMode::SetMultiFasta
                    }
                    CentralViewMode::SetMultiFasta => CentralViewMode::RecordViewer,
                };
            }
            VaultPaletteAction::ResetZoom => {
                self.zoom = 1.0;
                self.pan_norm = 0.5;
                self.circular_angle_rad = -std::f32::consts::FRAC_PI_2;
            }
            VaultPaletteAction::SetExportFormat(fmt) => {
                self.export_format = fmt;
                self.central_view_mode = CentralViewMode::RecordViewer;
                self.refresh_export_preview();
            }
            VaultPaletteAction::ExportSetSummaryCsv => {
                self.central_view_mode = CentralViewMode::SetMultiFasta;
                self.export_active_set_summary(false);
            }
            VaultPaletteAction::ExportSetSummaryJson => {
                self.central_view_mode = CentralViewMode::SetMultiFasta;
                self.export_active_set_summary(true);
            }
            VaultPaletteAction::RunKmerOrfAudit => {
                self.central_view_mode = CentralViewMode::SetMultiFasta;
                self.run_active_set_kmer_audit();
                self.show_kmer_audit_modal = true;
            }
            VaultPaletteAction::RunCodonUsageAudit => {
                self.central_view_mode = CentralViewMode::SetMultiFasta;
                self.run_active_set_codon_audit();
                self.show_codon_audit_modal = true;
            }
            VaultPaletteAction::RunBiophysicalAudit => {
                self.central_view_mode = CentralViewMode::SetMultiFasta;
                self.run_active_set_biophysical_audit();
                self.show_biophysical_audit_modal = true;
            }
            VaultPaletteAction::RunPrimerAudit => {
                self.central_view_mode = CentralViewMode::SetMultiFasta;
                self.run_active_set_primer_audit();
                self.show_primer_audit_modal = true;
            }
            VaultPaletteAction::SelectSet(set_opt) => {
                self.set_active_set_filter(set_opt);
                self.central_view_mode = CentralViewMode::SetMultiFasta;
            }
            VaultPaletteAction::SelectRecord(acc) => {
                if let Some(rec) = self
                    .cached_records
                    .iter()
                    .find(|r| r.accession == acc)
                    .cloned()
                {
                    self.select_record(rec);
                    self.central_view_mode = CentralViewMode::RecordViewer;
                }
            }
            VaultPaletteAction::OpenAccessionModal => {
                self.show_accession_upload_modal = true;
            }
            VaultPaletteAction::OpenSettings => {
                self.show_settings_modal = true;
            }
            VaultPaletteAction::ToggleAbout => {
                self.show_about_window = !self.show_about_window;
            }
        }
    }

    fn render_command_palette_modal(&mut self, ctx: &egui::Context) {
        let mut chosen: Option<VaultPaletteAction> = None;
        let matches = self.filtered_palette_items();
        if !matches.is_empty() && self.command_palette_selected >= matches.len() {
            self.command_palette_selected = 0;
        }
        egui::Window::new("Command Palette (Ctrl+K)")
            .collapsible(false)
            .resizable(false)
            .fixed_size(Vec2::new(560.0, 380.0))
            .anchor(Align2::CENTER_TOP, Vec2::new(0.0, 64.0))
            .show(ctx, |ui| {
                let edit = ui.add(
                    egui::TextEdit::singleline(&mut self.command_palette_query)
                        .hint_text("Jump to gate (1-5), cached record, Set, or export format...")
                        .desired_width(f32::INFINITY),
                );
                if self.focus_command_palette {
                    edit.request_focus();
                    self.focus_command_palette = false;
                }
                if edit.changed() {
                    self.command_palette_selected = 0;
                }
                ui.label(
                    egui::RichText::new("Up/Down: navigate • Enter: run • Esc: close")
                        .monospace()
                        .size(10.5)
                        .color(Color32::from_rgb(148, 163, 184)),
                );
                ui.separator();
                egui::ScrollArea::vertical()
                    .max_height(280.0)
                    .show(ui, |ui| {
                        if matches.is_empty() {
                            ui.label("No matching gates, records, sets, or commands.");
                        } else {
                            for (idx, item) in matches.iter().enumerate() {
                                let selected = idx == self.command_palette_selected;
                                let row = if item.hotkey.is_empty() {
                                    format!("[{:<6}] {}", item.category, item.label)
                                } else {
                                    format!("[{:<6}] {}   ({})", item.category, item.label, item.hotkey)
                                };
                                let resp = ui.selectable_label(
                                    selected,
                                    egui::RichText::new(row).monospace().size(11.5),
                                );
                                if resp.hovered() {
                                    self.command_palette_selected = idx;
                                }
                                if resp.clicked() {
                                    chosen = Some(item.action.clone());
                                }
                            }
                        }
                    });
            });
        if let Some(action) = chosen {
            self.show_command_palette = false;
            self.execute_palette_action(action);
        }
    }
}

#[derive(Debug, Clone)]
enum VaultPaletteAction {
    SelectGate(NcbiDataType),
    ToggleSetView,
    ResetZoom,
    SetExportFormat(ExportFormat),
    ExportSetSummaryCsv,
    ExportSetSummaryJson,
    RunKmerOrfAudit,
    RunCodonUsageAudit,
    RunBiophysicalAudit,
    RunPrimerAudit,
    SelectSet(Option<String>),
    SelectRecord(String),
    OpenAccessionModal,
    OpenSettings,
    ToggleAbout,
}

#[derive(Debug, Clone)]
struct VaultPaletteItem {
    category: String,
    label: String,
    hotkey: String,
    keywords: String,
    action: VaultPaletteAction,
}

fn vault_fuzzy_score(query: &str, label: &str, keywords: &str) -> Option<i32> {
    let q = query.trim().to_ascii_lowercase();
    if q.is_empty() {
        return Some(1000);
    }
    let hay = format!("{} {}", label, keywords).to_ascii_lowercase();
    if let Some(pos) = label.to_ascii_lowercase().find(&q) {
        return Some(800 - (pos as i32) * 2);
    }
    if let Some(pos) = hay.find(&q) {
        return Some(500 - (pos as i32));
    }
    let mut score = 200_i32;
    let mut hay_iter = hay.chars();
    let mut consecutive = 0_i32;
    for qch in q.chars() {
        if qch.is_whitespace() {
            continue;
        }
        let mut matched = false;
        for hch in hay_iter.by_ref() {
            if hch == qch {
                score += 12 + consecutive * 6;
                consecutive += 1;
                matched = true;
                break;
            }
            consecutive = 0;
        }
        if !matched {
            return None;
        }
    }
    Some(score)
}
