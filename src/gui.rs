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
    build_multifasta_report, export_region, MultiFastaAlphabetFilter, MultiFastaHeaderStyle,
    MultiFastaOptions, MultiFastaReport,
};
use crate::models::{
    AnnotationFeature, ChromosomeSummary, ExportFormat, NcbiDataType, OrthologSyntenyLink,
    ParsedAccessionEntry, RecordSet, Strand, VaultRecord,
};
use crate::ncbi_client::{NcbiHarvester, NcbiSearchHit};
use crate::parsers::{
    compute_gc_skew_windows, compute_kyte_doolittle_profile, parse_accession_list,
    translate_dna_frame,
};
use crate::query_router::route_search_query;
use crate::vault_sqlite::SqliteGenomeVault;
use egui::{
    Align2, Color32, CornerRadius, FontId, Painter, Pos2, Rect, Sense, Stroke, StrokeKind, Vec2,
};
use std::collections::HashSet;
use std::f32::consts::TAU;
use std::path::PathBuf;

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

pub struct GenomeVaultApp {
    vault: SqliteGenomeVault,
    harvester: NcbiHarvester,
    offline_mode: bool,
    auto_route_gate: bool,
    active_gate: NcbiDataType,
    search_query: String,
    route_banner: String,
    status_toast: String,

    cached_records: Vec<VaultRecord>,
    sets: Vec<RecordSet>,
    active_set_filter: Option<String>,

    // Search hits + uploaded accession list staging & multi-select -> Download to Set
    live_hits: Vec<NcbiSearchHit>,
    selected_accessions: HashSet<String>,
    target_set_name: String,
    show_accession_upload_modal: bool,
    accession_list_text: String,
    accession_file_path: String,

    active_record: Option<VaultRecord>,
    selected_target: Option<InspectorTarget>,

    zoom: f32,
    pan_norm: f32,
    circular_angle_rad: f32,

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
        let initial_sel = initial_rec
            .as_ref()
            .and_then(|r| r.annotations.first().cloned())
            .map(InspectorTarget::Annotation);
        let (es, ee) = initial_rec
            .as_ref()
            .and_then(|r| r.annotations.first().map(|a| (a.start, a.end.min(a.start + 600))))
            .unwrap_or((1, 250));

        let mut app = Self {
            vault,
            harvester: NcbiHarvester::new(api_key),
            offline_mode: false,
            auto_route_gate: true,
            active_gate: initial_gate,
            search_query: "homo sapiens COX1".to_string(),
            route_banner: "Ready — 5-gate NCBI router, Accession List Importer & Download-to-Set SQLite Vault initialized.".to_string(),
            status_toast: String::new(),
            cached_records,
            sets,
            active_set_filter: None,
            live_hits: Vec::new(),
            selected_accessions: HashSet::new(),
            target_set_name: "Homo sapiens COX1".to_string(),
            show_accession_upload_modal: false,
            accession_list_text: "# Paste or load NCBI accessions (one per line, CSV, or whitespace-separated)\nNC_012920.1_COX1\nYP_003024028.1\nNC_012920.1\nNM_000546.6\nNP_000537.3".to_string(),
            accession_file_path: "accessions.txt".to_string(),
            active_record: initial_rec,
            selected_target: initial_sel,
            zoom: 1.0,
            pan_norm: 0.5,
            circular_angle_rad: -std::f32::consts::FRAC_PI_2,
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
        self.multifasta_export_path = sanitize_set_filename(self.active_set_filter.as_deref());
        self.multifasta_dirty = true;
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

        // 2. Live NCBI search merged cleanly into staged multi-selectable hits
        if self.offline_mode {
            let _ = self.vault.enqueue_sync_job_for_set(
                &self.search_query,
                self.active_gate,
                Some(&self.target_set_name),
            );
            self.status_toast = format!(
                "Offline Vault: found {} local hit(s) & queued '{}' for Set '{}'.",
                staged_hits.len(),
                self.search_query,
                self.target_set_name
            );
        } else {
            match self
                .harvester
                .search_gated(&self.search_query, Some(self.active_gate), 12)
            {
                Ok(net_hits) => {
                    for nh in net_hits {
                        if !staged_hits.iter().any(|h| h.accession == nh.accession) {
                            staged_hits.push(nh);
                        }
                    }
                    self.status_toast = format!(
                        "Found {} hit(s) for '{}'. Use Select All -> Download to Set '{}'.",
                        staged_hits.len(),
                        self.search_query,
                        self.target_set_name
                    );
                }
                Err(e) => {
                    let _ = self.vault.enqueue_sync_job_for_set(
                        &self.search_query,
                        self.active_gate,
                        Some(&self.target_set_name),
                    );
                    self.status_toast = format!(
                        "Live NCBI offline ({}); showing {} cached hit(s) ready for Set '{}'.",
                        e,
                        staged_hits.len(),
                        self.target_set_name
                    );
                }
            }
        }

        self.selected_accessions.clear();
        self.live_hits = staged_hits;
        self.reload_vault_lists();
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

        match self.vault.download_entries_to_set(
            &chosen,
            &set_name,
            &self.search_query,
            self.offline_mode,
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
                    "Saved {} accession(s) to Set '{}' ({} cached/downloaded, {} queued offline).",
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
        ctx.input(|i| {
            if i.key_pressed(egui::Key::F1) {
                self.show_about_window = !self.show_about_window;
            }
            if i.key_pressed(egui::Key::Escape) && self.show_about_window {
                self.show_about_window = false;
            }
        });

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

        egui::TopBottomPanel::top("top_search_and_gates").show(ctx, |ui| {
            ui.add_space(4.0);
            ui.horizontal_wrapped(|ui| {
                ui.heading(
                    egui::RichText::new("GenBankVault v1.1")
                        .color(Color32::from_rgb(94, 234, 212))
                        .strong(),
                );
                ui.separator();
                ui.checkbox(&mut self.offline_mode, "Offline Vault Mode");
                ui.checkbox(&mut self.auto_route_gate, "Auto-Route Gate");

                if ui.button("Upload Accession List").clicked() {
                    self.show_accession_upload_modal = true;
                }

                if ui.button("Sync Queue Now").clicked() {
                    match self.vault.run_pending_sync(&mut self.harvester) {
                        Ok((ok_n, err_n)) => {
                            self.reload_vault_lists();
                            self.status_toast =
                                format!("Sync finished: {} synced, {} pending/failed.", ok_n, err_n);
                        }
                        Err(e) => self.status_toast = format!("Sync error: {}", e),
                    }
                }
                if ui.button("Export Vault JSON").clicked() {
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
                ui.separator();
                if ui.button("About").clicked() {
                    self.show_about_window = !self.show_about_window;
                }
            });

            ui.add_space(4.0);
            ui.horizontal(|ui| {
                let edit = egui::TextEdit::singleline(&mut self.search_query)
                    .desired_width(380.0)
                    .hint_text("Search NCBI (e.g., homo sapiens COX1, primates chromosome 1 human orthologs)...");
                let resp = ui.add(edit);
                if (resp.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter)))
                    || ui.button("Search & Stage").clicked()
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
                for gate in NcbiDataType::ALL {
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
                    if ui.add(btn).clicked() {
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
                    if ui.small_button("Multi-FASTA View").clicked() {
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

                ui.separator();
                let visible_vault_records: Vec<VaultRecord> = if let Some(sname) = &self.active_set_filter {
                    self.vault.get_records_in_set(sname).unwrap_or_default()
                } else {
                    self.cached_records.clone()
                };

                let mut clicked_rec: Option<VaultRecord> = None;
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

                ui.horizontal(|ui| {
                    if ui.button("Copy Sequence").clicked() {
                        ctx.copy_text(self.export_preview.clone());
                        self.status_toast = "Copied exported sequence slice to clipboard.".into();
                    }
                    if ui.button("Save Slice to Vault").clicked() {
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

        ui.horizontal(|ui| {
            ui.strong(rec.data_type.viewer_name());
            ui.separator();
            if ui.button("Zoom +").clicked() {
                self.zoom = (self.zoom * 1.45).min(250.0);
            }
            if ui.button("Zoom -").clicked() {
                self.zoom = (self.zoom / 1.45).max(1.0);
            }
            if ui.button("Reset View").clicked() {
                self.zoom = 1.0;
                self.pan_norm = 0.5;
                self.circular_angle_rad = -std::f32::consts::FRAC_PI_2;
            }
            ui.label(format!("Zoom: {:.1}x", self.zoom));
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

        let mut clicked_target: Option<InspectorTarget> = None;
        match rec.data_type {
            NcbiDataType::CircularGenome => {
                self.draw_circular_genome_canvas(
                    &painter,
                    rect,
                    &rec,
                    click_pos,
                    &mut clicked_target,
                );
            }
            NcbiDataType::LinearGenome => {
                self.draw_linear_genome_karyotype(
                    &painter,
                    rect,
                    &rec,
                    click_pos,
                    &mut clicked_target,
                );
            }
            NcbiDataType::LinearChromosome => {
                self.draw_linear_chromosome_map(
                    &painter,
                    rect,
                    &rec,
                    click_pos,
                    &mut clicked_target,
                );
            }
            NcbiDataType::Nucleotide => {
                self.draw_nucleotide_track(
                    &painter,
                    rect,
                    &rec,
                    click_pos,
                    &mut clicked_target,
                );
            }
            NcbiDataType::Protein => {
                self.draw_protein_architecture(
                    &painter,
                    rect,
                    &rec,
                    click_pos,
                    &mut clicked_target,
                );
            }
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
                    ui.label(format!("Span: {}..{}", report.min_len, report.max_len));
                    if let Some(mean_gc) = report.mean_gc_percent {
                        ui.separator();
                        ui.label(
                            egui::RichText::new(format!("Mean GC: {:.1}%", mean_gc))
                                .color(Color32::from_rgb(56, 189, 248)),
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

    fn draw_circular_genome_canvas(
        &self,
        painter: &Painter,
        rect: Rect,
        rec: &VaultRecord,
        click_pos: Option<Pos2>,
        clicked_target: &mut Option<InspectorTarget>,
    ) {
        let center = rect.center();
        let base_r = rect.width().min(rect.height()) * 0.34 * self.zoom.sqrt().min(2.4);
        let r_fwd = base_r * 1.05;
        let r_rev = base_r * 0.88;
        let r_skew = base_r * 0.68;

        painter.circle_stroke(center, r_fwd, Stroke::new(1.5_f32, Color32::from_rgb(51, 65, 85)));
        painter.circle_stroke(center, r_rev, Stroke::new(1.5_f32, Color32::from_rgb(51, 65, 85)));
        painter.circle_stroke(center, r_skew, Stroke::new(1.0_f32, Color32::from_rgb(30, 41, 59)));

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

        let total = rec.length.max(1) as f32;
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
                painter.line_segment([pair[0], pair[1]], Stroke::new(11.0_f32, arc_col));
            }
            let mid_a = 0.5 * (a_start + a_end);
            let label_pos = Pos2::new(
                center.x + (ring_r + 20.0) * mid_a.cos(),
                center.y + (ring_r + 20.0) * mid_a.sin(),
            );
            painter.text(
                label_pos,
                Align2::CENTER_CENTER,
                &ann.symbol,
                FontId::proportional(12.0),
                Color32::WHITE,
            );

            if let Some(cp) = click_pos {
                if pts.iter().any(|p| p.distance(cp) <= 14.0) || label_pos.distance(cp) <= 22.0 {
                    *clicked_target = Some(InspectorTarget::Annotation(ann.clone()));
                }
            }
        }

        painter.text(
            Pos2::new(center.x, center.y - 12.0),
            Align2::CENTER_CENTER,
            &rec.accession,
            FontId::proportional(16.0),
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

    fn draw_linear_genome_karyotype(
        &self,
        painter: &Painter,
        rect: Rect,
        rec: &VaultRecord,
        click_pos: Option<Pos2>,
        clicked_target: &mut Option<InspectorTarget>,
    ) {
        let chrs = &rec.chromosomes;
        if chrs.is_empty() {
            return;
        }
        let max_len = chrs.iter().map(|c| c.length_bp).max().unwrap_or(1) as f32;
        let pad_x = 32.0;
        let top_y = rect.top() + 48.0;
        let max_bar_h = (rect.height() - 105.0).max(80.0);
        let col_w = ((rect.width() - pad_x * 2.0) / (chrs.len() as f32) * self.zoom.min(3.5)).max(22.0);
        let pan_px = (self.pan_norm - 0.5) * rect.width() * (self.zoom.min(3.5) - 1.0).max(0.0);

        for (i, chr) in chrs.iter().enumerate() {
            let x = rect.left() + pad_x + (i as f32) * col_w - pan_px;
            if x + col_w < rect.left() || x > rect.right() {
                continue;
            }
            let h = ((chr.length_bp as f32 / max_len) * max_bar_h).max(16.0);
            let bar_rect = Rect::from_min_size(
                Pos2::new(x + 3.0, top_y + (max_bar_h - h)),
                Vec2::new((col_w - 8.0).clamp(10.0, 26.0), h),
            );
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

            if let Some(cp) = click_pos {
                if bar_rect.expand(4.0).contains(cp) {
                    *clicked_target = Some(InspectorTarget::Chromosome(chr.clone()));
                }
            }
        }

        for ann in &rec.annotations {
            if let Some(cname) = &ann.chromosome {
                if let Some((i, chr)) = chrs.iter().enumerate().find(|(_, c)| &c.name == cname) {
                    let x = rect.left() + pad_x + (i as f32) * col_w - pan_px;
                    let h = ((chr.length_bp as f32 / max_len) * max_bar_h).max(16.0);
                    let y_top = top_y + (max_bar_h - h);
                    let py = y_top + (ann.start as f32 / chr.length_bp.max(1) as f32) * h;
                    let pin = Pos2::new(x + 12.0, py);
                    painter.circle_filled(pin, 4.5, Color32::from_rgb(250, 204, 21));
                    if let Some(cp) = click_pos {
                        if pin.distance(cp) <= 8.0 {
                            *clicked_target = Some(InspectorTarget::Annotation(ann.clone()));
                        }
                    }
                }
            }
        }
    }

    fn draw_linear_chromosome_map(
        &self,
        painter: &Painter,
        rect: Rect,
        rec: &VaultRecord,
        click_pos: Option<Pos2>,
        clicked_target: &mut Option<InspectorTarget>,
    ) {
        let (win_s, win_e) = self.visible_bp_window(rec.length);
        let span = (win_e.saturating_sub(win_s).max(1)) as f32;
        let left = rect.left() + 36.0;
        let width = (rect.width() - 72.0).max(80.0);

        let ideo_y = rect.top() + 42.0;
        for band in &rec.cytobands {
            let x0 = left + (band.start as f32 / rec.length as f32) * width;
            let x1 = left + (band.end as f32 / rec.length as f32) * width;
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
        }
        let vx0 = left + (win_s as f32 / rec.length as f32) * width;
        let vx1 = left + (win_e as f32 / rec.length as f32) * width;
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

        let mut prev_cx = -999.0f32;
        let mut prev_stagger = false;
        for ann in &rec.annotations {
            if ann.end < win_s || ann.start > win_e {
                continue;
            }
            let x0 = left + ((ann.start.saturating_sub(win_s)) as f32 / span) * width;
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

            painter.rect_filled(box_rect, CornerRadius::same(5), Color32::from_rgb(20, 184, 166));
            let ly = if stagger {
                box_rect.bottom() + 10.0
            } else {
                box_rect.top() - 10.0
            };
            painter.text(
                Pos2::new(cx, ly),
                Align2::CENTER_CENTER,
                &ann.symbol,
                FontId::proportional(12.0),
                Color32::WHITE,
            );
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
        painter.text(
            Pos2::new(left, orth_y + 18.0),
            Align2::LEFT_CENTER,
            "Comparative Primate Chromosome 1 Ortholog Synteny (Pan troglodytes NC_072398.2 & Macaca mulatta Mmul_10)",
            FontId::proportional(11.5),
            Color32::from_rgb(165, 180, 252),
        );

        for orth in &rec.orthologs {
            if orth.query_end < win_s || orth.query_start > win_e {
                continue;
            }
            let qx = left + ((orth.query_start.saturating_sub(win_s)) as f32 / span) * width;
            let tx = left + (orth.target_start as f32 / 235_000_000.0).clamp(0.0, 1.0) * width;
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

            if let Some(cp) = click_pos {
                if node_rect.expand(6.0).contains(cp) || p_bot.distance(cp) <= 14.0 {
                    *clicked_target = Some(InspectorTarget::Ortholog(orth.clone()));
                }
            }
        }
    }

    fn draw_nucleotide_track(
        &self,
        painter: &Painter,
        rect: Rect,
        rec: &VaultRecord,
        click_pos: Option<Pos2>,
        clicked_target: &mut Option<InspectorTarget>,
    ) {
        let (win_s, win_e) = self.visible_bp_window(rec.length);
        let span = (win_e.saturating_sub(win_s).max(1)) as f32;
        let left = rect.left() + 36.0;
        let width = (rect.width() - 72.0).max(80.0);
        let axis_y = rect.top() + 110.0;

        painter.line_segment(
            [Pos2::new(left, axis_y), Pos2::new(left + width, axis_y)],
            Stroke::new(2.0_f32, Color32::from_rgb(100, 116, 139)),
        );

        for (idx, ann) in rec.annotations.iter().enumerate() {
            if ann.end < win_s || ann.start > win_e {
                continue;
            }
            let x0 = left + ((ann.start.max(win_s) - win_s) as f32 / span) * width;
            let x1 = left + ((ann.end.min(win_e) - win_s) as f32 / span) * width;
            let lane_y = axis_y + if idx % 2 == 0 { -34.0 } else { 18.0 };
            let f_col = match ann.feature_type.as_str() {
                "CDS" => Color32::from_rgb(16, 185, 129),
                "primer_bind" | "variation" => Color32::from_rgb(250, 204, 21),
                _ => Color32::from_rgb(56, 189, 248),
            };
            let f_rect = Rect::from_min_size(Pos2::new(x0, lane_y), Vec2::new((x1 - x0).max(12.0), 22.0));
            painter.rect_filled(f_rect, CornerRadius::same(4), f_col);
            painter.text(
                f_rect.center(),
                Align2::CENTER_CENTER,
                &ann.symbol,
                FontId::proportional(11.0),
                Color32::BLACK,
            );
            if let Some(cp) = click_pos {
                if f_rect.expand(4.0).contains(cp) {
                    *clicked_target = Some(InspectorTarget::Annotation(ann.clone()));
                }
            }
        }

        let gc_bins = compute_gc_skew_windows(&rec.sequence, 64);
        let gc_y = rect.top() + 225.0;
        for i in 0..gc_bins.len().saturating_sub(1) {
            let x0 = left + (i as f32 / 64.0) * width;
            let x1 = left + ((i + 1) as f32 / 64.0) * width;
            let y0 = gc_y - (gc_bins[i].0 - 50.0) * 1.1;
            let y1 = gc_y - (gc_bins[i + 1].0 - 50.0) * 1.1;
            painter.line_segment(
                [Pos2::new(x0, y0), Pos2::new(x1, y1)],
                Stroke::new(2.0_f32, Color32::from_rgb(56, 189, 248)),
            );
        }

        if win_e - win_s <= 180 && (win_e as usize) <= rec.sequence.len() {
            let sub_dna = &rec.sequence[(win_s as usize - 1)..(win_e as usize)];
            let aa0 = translate_dna_frame(sub_dna, 0);
            painter.text(
                Pos2::new(left, rect.bottom() - 48.0),
                Align2::LEFT_CENTER,
                format!("5'- {} -3'", sub_dna),
                FontId::monospace(11.0),
                Color32::from_rgb(167, 243, 208),
            );
            painter.text(
                Pos2::new(left, rect.bottom() - 26.0),
                Align2::LEFT_CENTER,
                format!("AA (+1): {}", aa0),
                FontId::monospace(11.0),
                Color32::from_rgb(253, 224, 71),
            );
        }
    }

    fn draw_protein_architecture(
        &self,
        painter: &Painter,
        rect: Rect,
        rec: &VaultRecord,
        click_pos: Option<Pos2>,
        clicked_target: &mut Option<InspectorTarget>,
    ) {
        let (win_s, win_e) = self.visible_bp_window(rec.length);
        let span = (win_e.saturating_sub(win_s).max(1)) as f32;
        let left = rect.left() + 36.0;
        let width = (rect.width() - 72.0).max(80.0);
        let backbone_y = rect.top() + 105.0;

        painter.rect_filled(
            Rect::from_min_size(Pos2::new(left, backbone_y - 4.0), Vec2::new(width, 8.0)),
            CornerRadius::same(4),
            Color32::from_rgb(71, 85, 105),
        );

        for ann in &rec.annotations {
            if ann.end < win_s || ann.start > win_e {
                continue;
            }
            let x0 = left + ((ann.start.max(win_s) - win_s) as f32 / span) * width;
            let x1 = left + ((ann.end.min(win_e) - win_s) as f32 / span) * width;
            if ann.feature_type == "Site" {
                let pin_pos = Pos2::new(0.5 * (x0 + x1), backbone_y - 34.0);
                painter.line_segment(
                    [Pos2::new(pin_pos.x, backbone_y - 14.0), pin_pos],
                    Stroke::new(2.0_f32, Color32::from_rgb(244, 63, 94)),
                );
                painter.circle_filled(pin_pos, 6.0, Color32::from_rgb(244, 63, 94));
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
                if let Some(cp) = click_pos {
                    if d_rect.expand(4.0).contains(cp) {
                        *clicked_target = Some(InspectorTarget::Annotation(ann.clone()));
                    }
                }
            }
        }

        let hydro = compute_kyte_doolittle_profile(&rec.sequence, 9);
        let hy_mid = rect.top() + 235.0;
        painter.line_segment(
            [Pos2::new(left, hy_mid), Pos2::new(left + width, hy_mid)],
            Stroke::new(1.0_f32, Color32::from_rgb(51, 65, 85)),
        );
        let s_idx = (win_s as usize).saturating_sub(1);
        let e_idx = (win_e as usize).min(hydro.len());
        if e_idx > s_idx + 1 {
            for i in s_idx..(e_idx - 1) {
                let x0 = left + ((i - s_idx) as f32 / span) * width;
                let x1 = left + ((i + 1 - s_idx) as f32 / span) * width;
                let y0 = hy_mid - hydro[i] * 12.0;
                let y1 = hy_mid - hydro[i + 1] * 12.0;
                let col = if hydro[i] >= 0.0 {
                    Color32::from_rgb(250, 204, 21)
                } else {
                    Color32::from_rgb(56, 189, 248)
                };
                painter.line_segment([Pos2::new(x0, y0), Pos2::new(x1, y1)], Stroke::new(2.0_f32, col));
            }
        }
    }
}
