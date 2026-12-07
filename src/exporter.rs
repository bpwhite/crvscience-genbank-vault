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

use crate::models::{
    AnnotationFeature, ExportFormat, ExportedRegionSlice, NcbiDataType, Strand, VaultRecord,
};
use crate::parsers::{translate_dna_frame_with_table, GeneticCode};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

/// Reverse-complements a DNA/RNA sequence (preserving IUPAC ambiguity codes).
pub fn reverse_complement(seq: &str) -> String {
    let mut out = String::with_capacity(seq.len());
    for ch in seq.chars().rev() {
        let comp = match ch.to_ascii_uppercase() {
            'A' => 'T',
            'T' | 'U' => 'A',
            'G' => 'C',
            'C' => 'G',
            'R' => 'Y',
            'Y' => 'R',
            'S' => 'S',
            'W' => 'W',
            'K' => 'M',
            'M' => 'K',
            'B' => 'V',
            'V' => 'B',
            'D' => 'H',
            'H' => 'D',
            other => other,
        };
        out.push(comp);
    }
    out
}

/// Extracts a 1-based inclusive `[start..end]` sequence slice from a `VaultRecord`.
///
/// - For `CircularGenome`, supports origin-wrapping intervals where `start > end`
///   (e.g. `16400..350` on a `16,569` bp circular mitochondrial genome).
/// - For `Reverse` strand nucleic-acid slices, returns the reverse complement.
/// - For multi-hundred-Mb chromosomes storing a windowed reference slice at `sequence_offset`,
///   slices cleanly within the cached window or generates an explicit IUPAC `N`-padded / coordinate-verified
///   header notice if outside the cached local window.
pub fn extract_sequence_region(
    record: &VaultRecord,
    start_1based: u64,
    end_1based: u64,
    strand: Strand,
) -> Result<String, String> {
    if record.length == 0 {
        return Err("Record has zero sequence length.".to_string());
    }
    if start_1based == 0 || end_1based == 0 {
        return Err("Genomic and protein coordinates are 1-based (>= 1).".to_string());
    }
    if start_1based > record.length || end_1based > record.length {
        return Err(format!(
            "Requested region {}..{} exceeds record {} length ({}).",
            start_1based, end_1based, record.accession, record.length
        ));
    }

    let bytes = record.sequence.as_bytes();
    let seq_len = bytes.len() as u64;
    let offset = record.sequence_offset.max(1);

    let raw_slice = if record.topology_circular && start_1based > end_1based {
        if offset != 1 || seq_len < record.length {
            return Err(
                "Origin-wrapping circular slice requires full replicon sequence cached locally."
                    .to_string(),
            );
        }
        let s_idx = (start_1based - 1) as usize;
        let e_idx = end_1based as usize;
        let mut wrapped = String::with_capacity((bytes.len() - s_idx) + e_idx);
        wrapped.push_str(&record.sequence[s_idx..]);
        wrapped.push_str(&record.sequence[..e_idx]);
        wrapped
    } else {
        if start_1based > end_1based {
            return Err(format!(
                "Linear region start ({}) must be <= end ({}) for linear topology.",
                start_1based, end_1based
            ));
        }
        let win_end = offset + seq_len.saturating_sub(1);
        if seq_len > 0 && start_1based >= offset && end_1based <= win_end {
            let local_s = (start_1based - offset) as usize;
            let local_e = (end_1based - offset + 1) as usize;
            record.sequence[local_s..local_e].to_string()
        } else {
            // Deterministic Offline Window Placeholder when inspecting metadata-only megabase regions prior to targeted EFetch `seq_start`/`seq_stop` pull
            let span = (end_1based - start_1based + 1).min(12_000) as usize;
            deterministic_reference_window(&record.accession, start_1based, span, record.data_type)
        }
    };

    if !record.data_type.is_amino_acid() && strand == Strand::Reverse {
        Ok(reverse_complement(&raw_slice))
    } else {
        Ok(raw_slice)
    }
}

fn deterministic_reference_window(
    accession: &str,
    start_1based: u64,
    len: usize,
    dtype: NcbiDataType,
) -> String {
    if dtype.is_amino_acid() {
        return "X".repeat(len);
    }
    // Clearly marked uncached `N` bases for un-fetched megabase chromosome intervals until live EFetch `seq_start`/`seq_stop` sync runs
    let _ = (accession, start_1based);
    "N".repeat(len)
}

/// Formats an extracted genomic/protein region into FASTA, GenBank Feature Slice, or GFF3.
pub fn export_region(
    record: &VaultRecord,
    chromosome: Option<String>,
    start_1based: u64,
    end_1based: u64,
    strand: Strand,
    format: ExportFormat,
) -> Result<ExportedRegionSlice, String> {
    let effective_strand = if record.data_type.is_amino_acid() {
        Strand::Unstranded
    } else {
        strand
    };
    let seq = extract_sequence_region(record, start_1based, end_1based, effective_strand)?;
    let unit = if record.data_type.is_amino_acid() { "aa" } else { "bp" };
    let chr_label = chromosome
        .as_deref()
        .map(|c| format!(" chr={}", c))
        .unwrap_or_default();

    let header = format!(
        ">{}:{}-{}({}) [{}]{} {} ({} {})",
        record.accession,
        start_1based,
        end_1based,
        effective_strand.symbol(),
        record.data_type.label(),
        chr_label,
        record.organism,
        seq.len(),
        unit
    );

    let overlapping: Vec<&AnnotationFeature> = record
        .annotations
        .iter()
        .filter(|a| {
            if let (Some(req_c), Some(ann_c)) = (chromosome.as_deref(), a.chromosome.as_deref()) {
                if !req_c.eq_ignore_ascii_case(ann_c) {
                    return false;
                }
            }
            if record.topology_circular && start_1based > end_1based {
                (a.start > a.end) || a.end >= start_1based || a.start <= end_1based
            } else if record.topology_circular && a.start > a.end {
                end_1based >= a.start || start_1based <= a.end
            } else {
                a.start <= end_1based && a.end >= start_1based
            }
        })
        .collect();

    let payload = match format {
        ExportFormat::Fasta => {
            let mut out = String::with_capacity(header.len() + seq.len() + seq.len() / 60 + 8);
            out.push_str(&header);
            out.push('\n');
            for chunk in seq.as_bytes().chunks(70) {
                if let Ok(s) = std::str::from_utf8(chunk) {
                    out.push_str(s);
                    out.push('\n');
                }
            }
            out
        }
        ExportFormat::GenBankSlice => {
            let topo = if record.topology_circular { "circular" } else { "linear" };
            let mol = if record.data_type.is_amino_acid() { "PRT" } else { "DNA" };
            let mut gb = String::new();
            gb.push_str(&format!(
                "LOCUS       {}_{}_{}   {} {}    {}   {}\n",
                record.accession,
                start_1based,
                end_1based,
                seq.len(),
                unit,
                mol,
                topo
            ));
            gb.push_str(&format!("DEFINITION  {} region {}..{} ({})\n", record.title, start_1based, end_1based, effective_strand.symbol()));
            gb.push_str(&format!("ACCESSION   {}\n", record.accession));
            gb.push_str(&format!("SOURCE      {}\n", record.organism));
            gb.push_str("FEATURES             Location/Qualifiers\n");
            let slice_len = seq.len() as u64;
            for feat in &overlapping {
                let (mapped_intervals, mapped_strand) = remap_feature_for_slice(
                    record,
                    feat,
                    start_1based,
                    end_1based,
                    slice_len,
                    effective_strand,
                );
                if mapped_intervals.is_empty() {
                    continue;
                }
                let loc_body = if mapped_intervals.len() == 1 {
                    let (a, b) = mapped_intervals[0];
                    format!("{}..{}", a, b)
                } else {
                    let parts: Vec<String> = mapped_intervals
                        .iter()
                        .map(|(a, b)| format!("{}..{}", a, b))
                        .collect();
                    format!("join({})", parts.join(","))
                };
                let loc = match mapped_strand {
                    Strand::Reverse => format!("complement({})", loc_body),
                    _ => loc_body,
                };
                gb.push_str(&format!("     {:<15} {}\n", feat.feature_type, loc));
                gb.push_str(&format!("                     /gene=\"{}\"\n", feat.symbol));
                if !feat.product.is_empty() {
                    gb.push_str(&format!("                     /product=\"{}\"\n", feat.product));
                }
            }
            gb.push_str("ORIGIN\n");
            for (idx, chunk) in seq.as_bytes().chunks(60).enumerate() {
                gb.push_str(&format!("{:>9}", idx * 60 + 1));
                for sub in chunk.chunks(10) {
                    gb.push(' ');
                    if let Ok(s) = std::str::from_utf8(sub) {
                        gb.push_str(&s.to_ascii_lowercase());
                    }
                }
                gb.push('\n');
            }
            gb.push_str("//\n");
            gb
        }
        ExportFormat::Gff3 => {
            let seqid = chromosome.as_deref().unwrap_or(&record.accession);
            let mut gff = String::from("##gff-version 3\n");
            gff.push_str(&format!(
                "##sequence-region {} {} {}\n",
                seqid, start_1based, end_1based
            ));
            for feat in &overlapping {
                let prod = feat.product.replace(';', "%3B").replace('=', "%3D");
                gff.push_str(&format!(
                    "{}\tGenBankVault\t{}\t{}\t{}\t.\t{}\t.\tID={};Name={};product={}\n",
                    seqid,
                    feat.feature_type,
                    feat.start,
                    feat.end,
                    feat.strand.symbol(),
                    feat.id,
                    feat.symbol,
                    prod
                ));
            }
            gff.push_str("##FASTA\n");
            gff.push_str(&format!(
                ">{} {}:{}-{}({}) {}\n",
                seqid,
                record.accession,
                start_1based,
                end_1based,
                effective_strand.symbol(),
                record.organism
            ));
            for chunk in seq.as_bytes().chunks(70) {
                if let Ok(s) = std::str::from_utf8(chunk) {
                    gff.push_str(s);
                    gff.push('\n');
                }
            }
            gff
        }
    };

    Ok(ExportedRegionSlice {
        parent_accession: record.accession.clone(),
        chromosome,
        data_type: record.data_type,
        start: start_1based,
        end: end_1based,
        strand: effective_strand,
        format,
        header,
        payload,
        created_at_utc: chrono::Utc::now().to_rfc3339(),
    })
}

/// Header formatting mode for multi-record Set FASTA views and exports.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiFastaHeaderStyle {
    Rich,
    Compact,
    AccessionOnly,
}

impl MultiFastaHeaderStyle {
    pub const ALL: [MultiFastaHeaderStyle; 3] = [
        MultiFastaHeaderStyle::Rich,
        MultiFastaHeaderStyle::Compact,
        MultiFastaHeaderStyle::AccessionOnly,
    ];

    pub fn label(&self) -> &'static str {
        match self {
            MultiFastaHeaderStyle::Rich => "Rich ([Set=...])",
            MultiFastaHeaderStyle::Compact => "Compact",
            MultiFastaHeaderStyle::AccessionOnly => "Accession Only",
        }
    }
}

/// Sequence alphabet filter for multi-record Set FASTA views and exports.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiFastaAlphabetFilter {
    All,
    NucleotideOnly,
    ProteinOnly,
}

impl MultiFastaAlphabetFilter {
    pub const ALL: [MultiFastaAlphabetFilter; 3] = [
        MultiFastaAlphabetFilter::All,
        MultiFastaAlphabetFilter::NucleotideOnly,
        MultiFastaAlphabetFilter::ProteinOnly,
    ];

    pub fn label(&self) -> &'static str {
        match self {
            MultiFastaAlphabetFilter::All => "All",
            MultiFastaAlphabetFilter::NucleotideOnly => "DNA/RNA",
            MultiFastaAlphabetFilter::ProteinOnly => "Protein",
        }
    }
}

/// Formatting and filtering options for `build_multifasta_report`.
#[derive(Debug, Clone)]
pub struct MultiFastaOptions {
    pub wrap_width: usize,
    pub header_style: MultiFastaHeaderStyle,
    pub alphabet_filter: MultiFastaAlphabetFilter,
    pub search_filter: String,
    pub uppercase: bool,
}

impl Default for MultiFastaOptions {
    fn default() -> Self {
        Self {
            wrap_width: 70,
            header_style: MultiFastaHeaderStyle::Rich,
            alphabet_filter: MultiFastaAlphabetFilter::All,
            search_filter: String::new(),
            uppercase: true,
        }
    }
}

/// Per-record formatted FASTA entry and composition metrics inside a Set Multi-FASTA view.
#[derive(Debug, Clone)]
pub struct MultiFastaEntry {
    pub accession: String,
    pub data_type: NcbiDataType,
    pub organism: String,
    pub title: String,
    pub reported_length: u64,
    pub cached_seq_len: usize,
    pub gc_percent: Option<f32>,
    pub ambig_count: usize,
    pub header_line: String,
    pub wrapped_sequence: String,
    pub raw_sequence: String,
}

/// Aggregated Multi-FASTA report, summary metrics, and combined FASTA payload for a Set.
#[derive(Debug, Clone)]
pub struct MultiFastaReport {
    pub set_name: String,
    pub entries: Vec<MultiFastaEntry>,
    pub total_records_in_set: usize,
    pub nucleotide_count: usize,
    pub protein_count: usize,
    pub total_cached_residues: usize,
    pub min_len: usize,
    pub max_len: usize,
    pub mean_gc_percent: Option<f32>,
    pub combined_fasta: String,
}

/// Wraps a sequence string into fixed-width FASTA lines (`wrap_width == 0` disables wrapping).
pub fn wrap_fasta_sequence(seq: &str, wrap_width: usize) -> String {
    let source = if seq.is_empty() { "NNNNNNNNNN" } else { seq };
    if wrap_width == 0 {
        return source.to_string();
    }
    if source.is_ascii() {
        let num_lines = source.len().div_ceil(wrap_width);
        let mut out = String::with_capacity(source.len() + num_lines);
        for (idx, chunk) in source.as_bytes().chunks(wrap_width).enumerate() {
            if idx > 0 {
                out.push('\n');
            }
            if let Ok(line) = std::str::from_utf8(chunk) {
                out.push_str(line);
            }
        }
        return out;
    }

    let mut out = String::with_capacity(source.len() + source.len() / wrap_width + 4);
    let mut col = 0usize;
    for ch in source.chars() {
        if col == wrap_width {
            out.push('\n');
            col = 0;
        }
        out.push(ch);
        col += 1;
    }
    out
}

/// Builds a filtered, formatted Multi-FASTA report and aggregate QC metrics for a Set of `VaultRecord`s.
pub fn build_multifasta_report(
    set_name: &str,
    records: &[VaultRecord],
    opts: &MultiFastaOptions,
) -> MultiFastaReport {
    let needle = opts.search_filter.trim().to_ascii_lowercase();
    let mut entries = Vec::new();
    let mut nucleotide_count = 0usize;
    let mut protein_count = 0usize;
    let mut total_cached_residues = 0usize;
    let mut min_len = usize::MAX;
    let mut max_len = 0usize;
    let mut total_atgc = 0usize;
    let mut total_gc = 0usize;
    let mut combined_fasta = String::new();

    for rec in records {
        let is_aa = rec.data_type.is_amino_acid();
        match opts.alphabet_filter {
            MultiFastaAlphabetFilter::All => {}
            MultiFastaAlphabetFilter::NucleotideOnly if is_aa => continue,
            MultiFastaAlphabetFilter::ProteinOnly if !is_aa => continue,
            _ => {}
        }

        if !needle.is_empty() {
            let meta_hit = rec.accession.to_ascii_lowercase().contains(&needle)
                || rec.organism.to_ascii_lowercase().contains(&needle)
                || rec.title.to_ascii_lowercase().contains(&needle);
            if !meta_hit && !rec.sequence.to_ascii_lowercase().contains(&needle) {
                continue;
            }
        }

        let unit = if is_aa { "aa" } else { "bp" };
        let header_line = match opts.header_style {
            MultiFastaHeaderStyle::Rich => format!(
                ">{} [Set={}] [Gate={}] {} ({} {})",
                rec.accession,
                set_name,
                rec.data_type.label(),
                rec.title,
                rec.length,
                unit
            ),
            MultiFastaHeaderStyle::Compact => format!(
                ">{} | {} | {} | {} {}",
                rec.accession,
                rec.organism,
                rec.data_type.label(),
                rec.length,
                unit
            ),
            MultiFastaHeaderStyle::AccessionOnly => format!(">{}", rec.accession),
        };

        let raw_seq_owned: String;
        let raw_sequence_ref: &str = if rec.sequence.is_empty() {
            ""
        } else if opts.uppercase {
            raw_seq_owned = rec.sequence.to_ascii_uppercase();
            &raw_seq_owned
        } else {
            &rec.sequence
        };

        let wrapped_sequence = if raw_sequence_ref.is_empty() {
            String::new()
        } else {
            wrap_fasta_sequence(raw_sequence_ref, opts.wrap_width)
        };
        let cached_seq_len = rec.sequence.len();

        let (gc_percent, ambig_count) = if is_aa {
            protein_count += 1;
            let mut amb = 0usize;
            for b in raw_sequence_ref.bytes() {
                let u = b.to_ascii_uppercase();
                if matches!(u, b'X' | b'B' | b'Z' | b'J') || (!u.is_ascii_alphabetic() && u != b'*')
                {
                    amb += 1;
                }
            }
            (None, amb)
        } else {
            nucleotide_count += 1;
            let mut gc = 0usize;
            let mut atgc = 0usize;
            let mut amb = 0usize;
            for b in raw_sequence_ref.bytes() {
                match b.to_ascii_uppercase() {
                    b'G' | b'C' => {
                        gc += 1;
                        atgc += 1;
                    }
                    b'A' | b'T' | b'U' => {
                        atgc += 1;
                    }
                    _ => {
                        amb += 1;
                    }
                }
            }
            total_gc += gc;
            total_atgc += atgc;
            let pct = if atgc > 0 {
                Some(((gc as f64 / atgc as f64) * 100.0) as f32)
            } else {
                None
            };
            (pct, amb)
        };

        total_cached_residues += cached_seq_len;
        min_len = min_len.min(cached_seq_len);
        max_len = max_len.max(cached_seq_len);

        combined_fasta.push_str(&header_line);
        combined_fasta.push('\n');
        combined_fasta.push_str(&wrapped_sequence);
        combined_fasta.push('\n');

        entries.push(MultiFastaEntry {
            accession: rec.accession.clone(),
            data_type: rec.data_type,
            organism: rec.organism.clone(),
            title: rec.title.clone(),
            reported_length: rec.length,
            cached_seq_len,
            gc_percent,
            ambig_count,
            header_line,
            wrapped_sequence,
            raw_sequence: raw_sequence_ref.to_string(),
        });
    }

    if entries.is_empty() {
        min_len = 0;
    }

    let mean_gc_percent = if total_atgc > 0 {
        Some(((total_gc as f64 / total_atgc as f64) * 100.0) as f32)
    } else {
        None
    };

    MultiFastaReport {
        set_name: set_name.to_string(),
        entries,
        total_records_in_set: records.len(),
        nucleotide_count,
        protein_count,
        total_cached_residues,
        min_len,
        max_len,
        mean_gc_percent,
        combined_fasta,
    }
}

fn remap_feature_for_slice(
    record: &VaultRecord,
    feat: &AnnotationFeature,
    start_1based: u64,
    end_1based: u64,
    slice_len: u64,
    effective_strand: Strand,
) -> (Vec<(u64, u64)>, Strand) {
    if slice_len == 0 {
        return (Vec::new(), feat.strand);
    }
    let fallback = [(feat.start, feat.end)];
    let raw_intervals: &[(u64, u64)] = if feat.exons.is_empty() {
        &fallback
    } else {
        &feat.exons
    };

    let wraps_origin = record.topology_circular && start_1based > end_1based;
    let pre_len = if wraps_origin {
        record.length.saturating_sub(start_1based).saturating_add(1)
    } else {
        0
    };

    let mut pieces: Vec<(u64, u64)> = Vec::new();
    let mut push_piece = |ps: u64, pe: u64| {
        if ps > pe {
            return;
        }
        if wraps_origin {
            if pe >= start_1based && ps <= record.length {
                let cs = ps.max(start_1based);
                let ce = pe.min(record.length);
                if cs <= ce {
                    let a = (cs - start_1based + 1).clamp(1, slice_len);
                    let b = (ce - start_1based + 1).clamp(1, slice_len);
                    if a <= b {
                        pieces.push((a, b));
                    }
                }
            }
            if ps <= end_1based && pe >= 1 {
                let cs = ps.max(1);
                let ce = pe.min(end_1based);
                if cs <= ce {
                    let a = (pre_len + cs).clamp(1, slice_len);
                    let b = (pre_len + ce).clamp(1, slice_len);
                    if a <= b {
                        pieces.push((a, b));
                    }
                }
            }
        } else if pe >= start_1based && ps <= end_1based {
            let cs = ps.max(start_1based);
            let ce = pe.min(end_1based);
            if cs <= ce {
                let a = (cs - start_1based + 1).clamp(1, slice_len);
                let b = (ce - start_1based + 1).clamp(1, slice_len);
                if a <= b {
                    pieces.push((a, b));
                }
            }
        }
    };

    for &(s, e) in raw_intervals {
        if record.topology_circular && s > e {
            push_piece(s, record.length);
            push_piece(1, e);
        } else {
            push_piece(s, e);
        }
    }

    pieces.sort_by_key(|&(a, b)| (a, b));
    let mut merged: Vec<(u64, u64)> = Vec::new();
    for (a, b) in pieces {
        if let Some(last) = merged.last_mut() {
            if a <= last.1.saturating_add(1) {
                last.1 = last.1.max(b);
                continue;
            }
        }
        merged.push((a, b));
    }

    if !record.data_type.is_amino_acid() && effective_strand == Strand::Reverse {
        let mut flipped: Vec<(u64, u64)> = merged
            .into_iter()
            .map(|(a, b)| (slice_len - b + 1, slice_len - a + 1))
            .collect();
        flipped.sort_by_key(|&(a, b)| (a, b));
        let rev_strand = match feat.strand {
            Strand::Forward => Strand::Reverse,
            Strand::Reverse => Strand::Forward,
            Strand::Unstranded => Strand::Unstranded,
        };
        (flipped, rev_strand)
    } else {
        (merged, feat.strand)
    }
}

/// Per-record comparative genomic summary entry inside a [`SetGenomicSummary`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SetRecordSummaryRow {
    pub accession: String,
    pub data_type: String,
    pub organism: String,
    pub length: u64,
    pub cached_len: usize,
    pub topology_circular: bool,
    pub gc_percent: Option<f64>,
    pub codon_table: String,
    pub annotation_count: usize,
}

/// Set-wide comparative genomic summary metrics across a curated `RecordSet`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SetGenomicSummary {
    pub schema_version: String,
    pub set_name: String,
    pub sequence_count: usize,
    pub nucleotide_count: usize,
    pub protein_count: usize,
    pub circular_count: usize,
    pub total_reported_length: u64,
    pub total_cached_length: usize,
    pub min_length: u64,
    pub median_length: f64,
    pub max_length: u64,
    pub n50_length: u64,
    pub gc_min_percent: Option<f64>,
    pub gc_mean_percent: Option<f64>,
    pub gc_max_percent: Option<f64>,
    pub codon_table_summary: BTreeMap<String, usize>,
    pub records: Vec<SetRecordSummaryRow>,
}

/// Infers the NCBI genetic code / codon table label for a `VaultRecord`.
pub fn infer_record_codon_table(rec: &VaultRecord) -> String {
    if rec.data_type.is_amino_acid() {
        return String::from("Protein (N/A)");
    }
    for ann in &rec.annotations {
        for (k, v) in &ann.qualifiers {
            if k.eq_ignore_ascii_case("transl_table") {
                let code = v.trim();
                return match code {
                    "1" => String::from("Table 1 (Standard)"),
                    "2" => String::from("Table 2 (Vertebrate Mitochondrial)"),
                    "4" => String::from("Table 4 (Mold/Protozoan Mitochondrial)"),
                    "5" => String::from("Table 5 (Invertebrate Mitochondrial)"),
                    "11" => String::from("Table 11 (Bacterial/Archaeal/Plastid)"),
                    other => format!("Table {other}"),
                };
            }
        }
    }
    let lower_title = rec.title.to_ascii_lowercase();
    let lower_org = rec.organism.to_ascii_lowercase();
    if lower_title.contains("mitochond") || rec.accession.starts_with("NC_012920") {
        String::from("Table 2 (Vertebrate Mitochondrial)")
    } else if rec.data_type == NcbiDataType::CircularGenome
        || lower_org.contains("methano")
        || lower_org.contains("halo")
        || lower_org.contains("bacteria")
        || lower_org.contains("escherichia")
    {
        String::from("Table 11 (Bacterial/Archaeal/Plastid)")
    } else {
        String::from("Table 1 (Standard)")
    }
}

/// Computes Set-wide comparative genomic metrics (sequence count, min/median/max length,
/// N50, GC% min/mean/max, and codon-table distribution) over `records`.
pub fn compute_set_genomic_summary(set_name: &str, records: &[VaultRecord]) -> SetGenomicSummary {
    let mut lengths: Vec<u64> = Vec::with_capacity(records.len());
    let mut gc_values: Vec<f64> = Vec::new();
    let mut codon_table_summary: BTreeMap<String, usize> = BTreeMap::new();
    let mut rows = Vec::with_capacity(records.len());

    let mut nucleotide_count = 0usize;
    let mut protein_count = 0usize;
    let mut circular_count = 0usize;
    let mut total_reported_length = 0u64;
    let mut total_cached_length = 0usize;

    for rec in records {
        let eff_len = rec.length.max(rec.sequence.len() as u64);
        lengths.push(eff_len);
        total_reported_length = total_reported_length.saturating_add(eff_len);
        total_cached_length = total_cached_length.saturating_add(rec.sequence.len());
        if rec.topology_circular {
            circular_count += 1;
        }
        let codon_table = infer_record_codon_table(rec);
        *codon_table_summary.entry(codon_table.clone()).or_insert(0) += 1;

        let gc_pct = if rec.data_type.is_amino_acid() {
            protein_count += 1;
            None
        } else {
            nucleotide_count += 1;
            let mut gc = 0usize;
            let mut atgc = 0usize;
            for b in rec.sequence.bytes() {
                match b.to_ascii_uppercase() {
                    b'G' | b'C' => {
                        gc += 1;
                        atgc += 1;
                    }
                    b'A' | b'T' | b'U' => {
                        atgc += 1;
                    }
                    _ => {}
                }
            }
            if atgc > 0 {
                let pct = (gc as f64 / atgc as f64) * 100.0;
                gc_values.push(pct);
                Some(pct)
            } else {
                None
            }
        };

        rows.push(SetRecordSummaryRow {
            accession: rec.accession.clone(),
            data_type: rec.data_type.label().to_string(),
            organism: rec.organism.clone(),
            length: eff_len,
            cached_len: rec.sequence.len(),
            topology_circular: rec.topology_circular,
            gc_percent: gc_pct,
            codon_table,
            annotation_count: rec.annotations.len(),
        });
    }

    lengths.sort_unstable();
    let min_length = lengths.first().copied().unwrap_or(0);
    let max_length = lengths.last().copied().unwrap_or(0);
    let median_length = if lengths.is_empty() {
        0.0
    } else if lengths.len() % 2 == 1 {
        lengths[lengths.len() / 2] as f64
    } else {
        let mid = lengths.len() / 2;
        (lengths[mid - 1] as f64 + lengths[mid] as f64) * 0.5
    };

    let n50_length = if lengths.is_empty() || total_reported_length == 0 {
        0
    } else {
        let half = total_reported_length.div_ceil(2);
        let mut acc = 0u64;
        let mut n50 = max_length;
        for &len in lengths.iter().rev() {
            acc = acc.saturating_add(len);
            if acc >= half {
                n50 = len;
                break;
            }
        }
        n50
    };

    let (gc_min_percent, gc_mean_percent, gc_max_percent) = if gc_values.is_empty() {
        (None, None, None)
    } else {
        let mn = gc_values.iter().copied().fold(f64::INFINITY, f64::min);
        let mx = gc_values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let mean = gc_values.iter().sum::<f64>() / (gc_values.len() as f64);
        (Some(mn), Some(mean), Some(mx))
    };

    SetGenomicSummary {
        schema_version: String::from("genbank-vault-set-summary/v1"),
        set_name: set_name.to_string(),
        sequence_count: records.len(),
        nucleotide_count,
        protein_count,
        circular_count,
        total_reported_length,
        total_cached_length,
        min_length,
        median_length,
        max_length,
        n50_length,
        gc_min_percent,
        gc_mean_percent,
        gc_max_percent,
        codon_table_summary,
        records: rows,
    }
}

/// Formats [`SetGenomicSummary`] as deterministic pretty-printed JSON.
pub fn format_set_summary_json(summary: &SetGenomicSummary) -> Result<String, String> {
    serde_json::to_string_pretty(summary)
        .map_err(|e| format!("Failed serializing set summary JSON: {e}"))
}

fn csv_escape_field(s: &str) -> String {
    if s.contains(',') || s.contains('"') || s.contains('\n') || s.contains('\r') {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

/// Formats [`SetGenomicSummary`] as an RFC-4180 CSV ledger with aggregate summary row + per-record rows.
pub fn format_set_summary_csv(summary: &SetGenomicSummary) -> String {
    let mut out = String::with_capacity(1024);
    out.push_str(
        "row_kind,set_name,accession,data_type,organism,length,cached_len,circular,gc_percent,min_len,median_len,max_len,n50_len,codon_table,annotations\n",
    );
    let fmt_gc = |g: Option<f64>| g.map(|v| format!("{v:.3}")).unwrap_or_default();
    let codon_joined: String = summary
        .codon_table_summary
        .iter()
        .map(|(k, v)| format!("{k}:{v}"))
        .collect::<Vec<_>>()
        .join("; ");
    let _ = writeln!(
        out,
        "SET_SUMMARY,{},ALL_RECORDS,Mixed,{},{},{},{},{},{},{:.1},{},{},{},{}",
        csv_escape_field(&summary.set_name),
        summary.sequence_count,
        summary.total_reported_length,
        summary.total_cached_length,
        summary.circular_count,
        fmt_gc(summary.gc_mean_percent),
        summary.min_length,
        summary.median_length,
        summary.max_length,
        summary.n50_length,
        csv_escape_field(&codon_joined),
        summary
            .records
            .iter()
            .map(|r| r.annotation_count)
            .sum::<usize>()
    );
    for r in &summary.records {
        let _ = writeln!(
            out,
            "RECORD,{},{},{},{},{},{},{},{},,,,,{},{}",
            csv_escape_field(&summary.set_name),
            csv_escape_field(&r.accession),
            csv_escape_field(&r.data_type),
            csv_escape_field(&r.organism),
            r.length,
            r.cached_len,
            r.topology_circular,
            fmt_gc(r.gc_percent),
            csv_escape_field(&r.codon_table),
            r.annotation_count
        );
    }
    out
}

/// Candidate open reading frame detected across all 6 reading frames (`+1..+3`, `-1..-3`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct OrfCandidate {
    pub frame: i8,
    pub strand: Strand,
    pub start_bp: u64,
    pub end_bp: u64,
    pub length_nt: usize,
    pub aa_length: usize,
    pub start_codon: String,
    pub stop_codon: Option<String>,
}

fn is_start_codon(codon: &str, code: GeneticCode) -> bool {
    match code {
        GeneticCode::Standard => codon == "ATG",
        GeneticCode::VertebrateMitochondrial => matches!(codon, "ATG" | "ATA"),
    }
}

fn scan_strand_orfs(
    seq: &str,
    orig_len: usize,
    reverse_strand: bool,
    code: GeneticCode,
    min_aa_len: usize,
    out: &mut Vec<OrfCandidate>,
) {
    let bytes = seq.as_bytes();
    let len = bytes.len();
    for offset in 0..3_usize {
        if offset + 3 > len {
            continue;
        }
        let aa_seq = translate_dna_frame_with_table(seq, offset, code);
        let aa_chars: Vec<char> = aa_seq.chars().collect();
        let mut active_start_codon_idx: Option<usize> = None;

        for (c_idx, &aa) in aa_chars.iter().enumerate() {
            let nt_pos = offset + c_idx * 3;
            let codon_bytes = &bytes[nt_pos..nt_pos + 3];
            let codon = std::str::from_utf8(codon_bytes).unwrap_or("");
            if active_start_codon_idx.is_none() && is_start_codon(codon, code) {
                active_start_codon_idx = Some(c_idx);
            } else if aa == '*' {
                if let Some(start_c) = active_start_codon_idx.take() {
                    let aa_len = c_idx.saturating_sub(start_c);
                    if aa_len >= min_aa_len {
                        let local_s = offset + start_c * 3;
                        let local_e = nt_pos + 3; // 1-based inclusive end in oriented strand
                        let (start_bp, end_bp) = if reverse_strand {
                            let gs = orig_len.saturating_sub(local_e).saturating_add(1) as u64;
                            let ge = orig_len.saturating_sub(local_s) as u64;
                            (gs, ge)
                        } else {
                            ((local_s + 1) as u64, local_e as u64)
                        };
                        let start_codon = std::str::from_utf8(&bytes[local_s..local_s + 3])
                            .unwrap_or("ATG")
                            .to_string();
                        out.push(OrfCandidate {
                            frame: if reverse_strand {
                                -((offset as i8) + 1)
                            } else {
                                (offset as i8) + 1
                            },
                            strand: if reverse_strand {
                                Strand::Reverse
                            } else {
                                Strand::Forward
                            },
                            start_bp,
                            end_bp,
                            length_nt: local_e - local_s,
                            aa_length: aa_len,
                            start_codon,
                            stop_codon: Some(codon.to_string()),
                        });
                    }
                }
            }
        }

        // Handle unclosed terminal ORF if long enough (partial 3' CDS)
        if let Some(start_c) = active_start_codon_idx {
            let aa_len = aa_chars.len().saturating_sub(start_c);
            if aa_len >= min_aa_len {
                let local_s = offset + start_c * 3;
                let local_e = offset + aa_chars.len() * 3;
                let (start_bp, end_bp) = if reverse_strand {
                    let gs = orig_len.saturating_sub(local_e).saturating_add(1) as u64;
                    let ge = orig_len.saturating_sub(local_s) as u64;
                    (gs, ge)
                } else {
                    ((local_s + 1) as u64, local_e as u64)
                };
                let start_codon = std::str::from_utf8(&bytes[local_s..local_s + 3])
                    .unwrap_or("ATG")
                    .to_string();
                out.push(OrfCandidate {
                    frame: if reverse_strand {
                        -((offset as i8) + 1)
                    } else {
                        (offset as i8) + 1
                    },
                    strand: if reverse_strand {
                        Strand::Reverse
                    } else {
                        Strand::Forward
                    },
                    start_bp,
                    end_bp,
                    length_nt: local_e - local_s,
                    aa_length: aa_len,
                    start_codon,
                    stop_codon: None,
                });
            }
        }
    }
}

/// Scans all 6 reading frames (`+1..+3`, `-1..-3`) of a nucleotide sequence for candidate ORFs
/// with at least `min_aa_len` amino acids, sorted longest-first.
pub fn scan_six_frame_orfs(
    seq: &str,
    code: GeneticCode,
    min_aa_len: usize,
) -> Vec<OrfCandidate> {
    let clean: String = seq
        .chars()
        .filter(|c| c.is_ascii_alphabetic())
        .map(|c| {
            let u = c.to_ascii_uppercase();
            if u == 'U' { 'T' } else { u }
        })
        .collect();
    if clean.len() < 9 {
        return Vec::new();
    }
    let min_aa = min_aa_len.max(1);
    let mut out = Vec::new();
    scan_strand_orfs(&clean, clean.len(), false, code, min_aa, &mut out);
    let rev = reverse_complement(&clean);
    scan_strand_orfs(&rev, clean.len(), true, code, min_aa, &mut out);
    out.sort_by(|a, b| {
        b.aa_length
            .cmp(&a.aa_length)
            .then_with(|| a.start_bp.cmp(&b.start_bp))
    });
    out
}

fn genetic_code_for_record(rec: &VaultRecord) -> GeneticCode {
    if infer_record_codon_table(rec).contains("Table 2") {
        GeneticCode::VertebrateMitochondrial
    } else {
        GeneticCode::Standard
    }
}

fn extract_distinct_kmer_hashes(seq: &str, k: usize, is_amino_acid: bool) -> BTreeSet<u64> {
    let clean: Vec<u8> = seq
        .bytes()
        .filter(|b| b.is_ascii_alphabetic())
        .map(|b| {
            let u = b.to_ascii_uppercase();
            if !is_amino_acid && u == b'U' { b'T' } else { u }
        })
        .collect();
    let mut set = BTreeSet::new();
    if k == 0 || clean.len() < k {
        return set;
    }
    for win in clean.windows(k) {
        if !is_amino_acid && !win.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
            continue;
        }
        let mut h: u64 = 0xcbf2_9ce4_8422_2325;
        for &b in win {
            h ^= b as u64;
            h = h.wrapping_mul(0x0100_0000_01b3);
        }
        set.insert(h);
    }
    set
}

fn compute_gc_at_skew(seq: &str) -> (Option<f64>, Option<f64>) {
    let mut a = 0_i64;
    let mut t = 0_i64;
    let mut g = 0_i64;
    let mut c = 0_i64;
    for b in seq.bytes() {
        match b.to_ascii_uppercase() {
            b'A' => a += 1,
            b'T' | b'U' => t += 1,
            b'G' => g += 1,
            b'C' => c += 1,
            _ => {}
        }
    }
    let gc_skew = if g + c > 0 {
        Some((g - c) as f64 / (g + c) as f64)
    } else {
        None
    };
    let at_skew = if a + t > 0 {
        Some((a - t) as f64 / (a + t) as f64)
    } else {
        None
    };
    (gc_skew, at_skew)
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SetKmerRecordProfile {
    pub accession: String,
    pub data_type: String,
    pub organism: String,
    pub cached_len: usize,
    pub distinct_kmers: usize,
    pub gc_skew: Option<f64>,
    pub at_skew: Option<f64>,
    pub orf_count_ge_20aa: usize,
    pub longest_orf_aa: Option<usize>,
    pub longest_orf_frame: Option<i8>,
    pub longest_orf_coords: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SetKmerPair {
    pub accession_a: String,
    pub accession_b: String,
    pub shared_kmers: usize,
    pub jaccard_similarity: f64,
    pub containment_max: f64,
    pub near_duplicate_flag: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SetKmerAudit {
    pub schema_version: String,
    pub set_name: String,
    pub kmer_size: usize,
    pub redundancy_threshold: f64,
    pub record_count: usize,
    pub pair_count: usize,
    pub near_duplicate_pairs: usize,
    pub records: Vec<SetKmerRecordProfile>,
    pub pairs: Vec<SetKmerPair>,
}

/// Computes Set-wide `k`-mer Jaccard similarity, near-duplicate redundancy screening,
/// GC/AT strand skews, and 6-frame ORF profiles across cached sequences in `records`.
pub fn compute_set_kmer_audit(
    set_name: &str,
    records: &[VaultRecord],
    k: usize,
    redundancy_threshold: f64,
) -> SetKmerAudit {
    let k_clamped = k.clamp(3, 31);
    let thresh = redundancy_threshold.clamp(0.0, 1.0);
    let mut kmer_sets: Vec<(String, bool, BTreeSet<u64>)> = Vec::with_capacity(records.len());
    let mut profiles = Vec::with_capacity(records.len());

    for rec in records {
        let is_aa = rec.data_type.is_amino_acid();
        let effective_k = if is_aa { k_clamped.min(5) } else { k_clamped };
        let kset = extract_distinct_kmer_hashes(&rec.sequence, effective_k, is_aa);
        let (gc_skew, at_skew, orf_count, longest_aa, longest_frame, longest_coords) = if is_aa {
            (None, None, 0, None, None, None)
        } else {
            let (gcs, ats) = compute_gc_at_skew(&rec.sequence);
            let code = genetic_code_for_record(rec);
            let orfs = scan_six_frame_orfs(&rec.sequence, code, 20);
            let top = orfs.first().cloned();
            (
                gcs,
                ats,
                orfs.len(),
                top.as_ref().map(|o| o.aa_length),
                top.as_ref().map(|o| o.frame),
                top.as_ref().map(|o| format!("{}..{}", o.start_bp, o.end_bp)),
            )
        };

        profiles.push(SetKmerRecordProfile {
            accession: rec.accession.clone(),
            data_type: rec.data_type.label().to_string(),
            organism: rec.organism.clone(),
            cached_len: rec.sequence.len(),
            distinct_kmers: kset.len(),
            gc_skew,
            at_skew,
            orf_count_ge_20aa: orf_count,
            longest_orf_aa: longest_aa,
            longest_orf_frame: longest_frame,
            longest_orf_coords: longest_coords,
        });
        kmer_sets.push((rec.accession.clone(), is_aa, kset));
    }

    let mut pairs = Vec::new();
    let mut near_duplicate_pairs = 0_usize;
    for i in 0..kmer_sets.len() {
        for j in (i + 1)..kmer_sets.len() {
            if kmer_sets[i].1 != kmer_sets[j].1 {
                continue;
            }
            let a = &kmer_sets[i].2;
            let b = &kmer_sets[j].2;
            if a.is_empty() || b.is_empty() {
                continue;
            }
            let shared = a.intersection(b).count();
            let union = a.len() + b.len() - shared;
            let jaccard = if union > 0 {
                shared as f64 / union as f64
            } else {
                0.0
            };
            let min_sz = a.len().min(b.len());
            let containment = if min_sz > 0 {
                shared as f64 / min_sz as f64
            } else {
                0.0
            };
            let flagged = jaccard >= thresh;
            if flagged {
                near_duplicate_pairs += 1;
            }
            pairs.push(SetKmerPair {
                accession_a: kmer_sets[i].0.clone(),
                accession_b: kmer_sets[j].0.clone(),
                shared_kmers: shared,
                jaccard_similarity: (jaccard * 10000.0).round() / 10000.0,
                containment_max: (containment * 10000.0).round() / 10000.0,
                near_duplicate_flag: flagged,
            });
        }
    }
    pairs.sort_by(|x, y| {
        y.jaccard_similarity
            .partial_cmp(&x.jaccard_similarity)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    SetKmerAudit {
        schema_version: String::from("genbank-vault-kmer-orf-audit/v1"),
        set_name: set_name.to_string(),
        kmer_size: k_clamped,
        redundancy_threshold: thresh,
        record_count: records.len(),
        pair_count: pairs.len(),
        near_duplicate_pairs,
        records: profiles,
        pairs,
    }
}

pub fn format_set_kmer_audit_json(audit: &SetKmerAudit) -> Result<String, String> {
    serde_json::to_string_pretty(audit)
        .map_err(|e| format!("Failed serializing k-mer/ORF audit JSON: {e}"))
}

pub fn format_set_kmer_audit_csv(audit: &SetKmerAudit) -> String {
    let mut out = String::with_capacity(1024);
    out.push_str(
        "row_kind,set_name,accession_a,accession_b,kmer_size,distinct_or_shared,jaccard_or_gc_skew,containment_or_at_skew,longest_orf_aa,longest_orf_frame,longest_orf_coords,near_duplicate\n",
    );
    for r in &audit.records {
        let gcs = r.gc_skew.map(|v| format!("{v:.4}")).unwrap_or_default();
        let ats = r.at_skew.map(|v| format!("{v:.4}")).unwrap_or_default();
        let laa = r.longest_orf_aa.map(|v| v.to_string()).unwrap_or_default();
        let lfr = r
            .longest_orf_frame
            .map(|v| format!("{v:+}"))
            .unwrap_or_default();
        let lco = r.longest_orf_coords.as_deref().unwrap_or("");
        let _ = writeln!(
            out,
            "RECORD_PROFILE,{},{},,{},{},{},{},{},{},{},",
            csv_escape_field(&audit.set_name),
            csv_escape_field(&r.accession),
            audit.kmer_size,
            r.distinct_kmers,
            gcs,
            ats,
            laa,
            lfr,
            csv_escape_field(lco),
        );
    }
    for p in &audit.pairs {
        let _ = writeln!(
            out,
            "PAIR_SIMILARITY,{},{},{},{},{},{:.4},{:.4},,,,{}",
            csv_escape_field(&audit.set_name),
            csv_escape_field(&p.accession_a),
            csv_escape_field(&p.accession_b),
            audit.kmer_size,
            p.shared_kmers,
            p.jaccard_similarity,
            p.containment_max,
            p.near_duplicate_flag,
        );
    }
    out
}

/// Per-record codon usage bias (Wright 1990 `ENC`, RSCU), positional GC (`GC1`/`GC2`/`GC3`),
/// Karlin dinucleotide odds ratios (`CpG O/E`, `TpA O/E`), and cumulative GC-skew `ori`/`ter` locus estimates.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SequenceCodonCompositionRow {
    pub accession: String,
    pub organism: String,
    pub length_bp: usize,
    pub is_circular: bool,
    pub codon_count: usize,
    pub gc_pct: f64,
    pub gc1_pct: f64,
    pub gc2_pct: f64,
    pub gc3_pct: f64,
    pub cpg_oe: f64,
    pub tpa_oe: f64,
    pub effective_number_of_codons: f64,
    pub dominant_codon: String,
    pub dominant_codon_rscu: f64,
    pub cum_gc_skew_min_bp: Option<usize>,
    pub cum_gc_skew_max_bp: Option<usize>,
}

/// Set-wide codon usage bias, dinucleotide odds ratio, and circular GC-skew audit.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SetCodonUsageAudit {
    pub schema_version: String,
    pub set_name: String,
    pub genetic_code: String,
    pub analyzed_sequences: usize,
    pub mean_gc3_pct: f64,
    pub mean_cpg_oe: f64,
    pub mean_tpa_oe: f64,
    pub mean_enc: f64,
    pub cpg_depleted_count: usize,
    pub strong_codon_bias_count: usize,
    pub rows: Vec<SequenceCodonCompositionRow>,
}

fn translate_single_codon(codon: &[u8; 3], code: GeneticCode) -> Option<char> {
    let s = std::str::from_utf8(codon).ok()?;
    translate_dna_frame_with_table(s, 0, code).chars().next()
}

/// Computes Wright (1990) Effective Number of Codons (`ENC`, `20.0..=61.0`), positional GC1/2/3,
/// dominant RSCU codon, Karlin `CpG O/E` & `TpA O/E`, and cumulative GC-skew min/max positions.
pub fn compute_sequence_codon_composition(
    rec: &VaultRecord,
    code: GeneticCode,
) -> Option<SequenceCodonCompositionRow> {
    if rec.data_type.is_amino_acid() {
        return None;
    }
    let clean: Vec<u8> = rec
        .sequence
        .bytes()
        .filter_map(|b| match b.to_ascii_uppercase() {
            b'A' | b'C' | b'G' | b'T' => Some(b.to_ascii_uppercase()),
            b'U' => Some(b'T'),
            _ => None,
        })
        .collect();
    if clean.len() < 3 {
        return None;
    }

    let mut count_a = 0_usize;
    let mut count_c = 0_usize;
    let mut count_g = 0_usize;
    let mut count_t = 0_usize;
    for &b in &clean {
        match b {
            b'A' => count_a += 1,
            b'C' => count_c += 1,
            b'G' => count_g += 1,
            b'T' => count_t += 1,
            _ => {}
        }
    }
    let n_bp = clean.len() as f64;
    let gc_pct = ((count_c + count_g) as f64 / n_bp) * 100.0;

    // Karlin dinucleotide odds ratios: O/E = f(XY) / (f(X) * f(Y))
    let mut cpg_count = 0_usize;
    let mut tpa_count = 0_usize;
    for w in clean.windows(2) {
        if w[0] == b'C' && w[1] == b'G' {
            cpg_count += 1;
        } else if w[0] == b'T' && w[1] == b'A' {
            tpa_count += 1;
        }
    }
    let n_dinuc = clean.len().saturating_sub(1).max(1) as f64;
    let f_a = count_a as f64 / n_bp;
    let f_c = count_c as f64 / n_bp;
    let f_g = count_g as f64 / n_bp;
    let f_t = count_t as f64 / n_bp;
    let cpg_oe = if f_c * f_g > 1e-12 {
        (cpg_count as f64 / n_dinuc) / (f_c * f_g)
    } else {
        0.0
    };
    let tpa_oe = if f_t * f_a > 1e-12 {
        (tpa_count as f64 / n_dinuc) / (f_t * f_a)
    } else {
        0.0
    };

    // Cumulative GC-skew extrema (putative ori = min, ter = max) in 1-based bp coordinates
    let (cum_gc_skew_min_bp, cum_gc_skew_max_bp) = if clean.len() >= 12 {
        let mut cum = 0.0_f64;
        let mut min_val = f64::INFINITY;
        let mut max_val = f64::NEG_INFINITY;
        let mut min_pos = 1_usize;
        let mut max_pos = 1_usize;
        for (idx, &b) in clean.iter().enumerate() {
            if b == b'G' {
                cum += 1.0;
            } else if b == b'C' {
                cum -= 1.0;
            }
            if cum < min_val {
                min_val = cum;
                min_pos = idx + 1;
            }
            if cum > max_val {
                max_val = cum;
                max_pos = idx + 1;
            }
        }
        (Some(min_pos), Some(max_pos))
    } else {
        (None, None)
    };

    // Enumerate all 64 sense codons under `code` to determine exact synonymous degeneracy families
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut aa_codons: BTreeMap<char, Vec<[u8; 3]>> = BTreeMap::new();
    for &b1 in &BASES {
        for &b2 in &BASES {
            for &b3 in &BASES {
                let c = [b1, b2, b3];
                if let Some(aa) = translate_single_codon(&c, code) {
                    if aa != '*' && aa != 'X' {
                        aa_codons.entry(aa).or_default().push(c);
                    }
                }
            }
        }
    }

    // Count frame-0 codons & positional GC1/GC2/GC3
    let mut codon_counts: BTreeMap<[u8; 3], usize> = BTreeMap::new();
    let mut gc1 = 0_usize;
    let mut gc2 = 0_usize;
    let mut gc3 = 0_usize;
    let mut total_codons = 0_usize;
    for chunk in clean.chunks_exact(3) {
        let c = [chunk[0], chunk[1], chunk[2]];
        if matches!(c[0], b'G' | b'C') {
            gc1 += 1;
        }
        if matches!(c[1], b'G' | b'C') {
            gc2 += 1;
        }
        if matches!(c[2], b'G' | b'C') {
            gc3 += 1;
        }
        total_codons += 1;
        *codon_counts.entry(c).or_insert(0) += 1;
    }
    let denom_c = total_codons.max(1) as f64;
    let gc1_pct = (gc1 as f64 / denom_c) * 100.0;
    let gc2_pct = (gc2 as f64 / denom_c) * 100.0;
    let gc3_pct = (gc3 as f64 / denom_c) * 100.0;

    // Wright (1990) F_k homozygosity per degeneracy class (k = 2, 3, 4, 6) and dominant RSCU codon
    let mut f_by_deg: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    let mut dominant_codon = String::from("---");
    let mut dominant_codon_rscu = 0.0_f64;

    for codons in aa_codons.values() {
        let k = codons.len();
        let n_aa: usize = codons
            .iter()
            .map(|c| codon_counts.get(c).copied().unwrap_or(0))
            .sum();
        if n_aa == 0 {
            continue;
        }
        if k >= 2 {
            for c in codons {
                let obs = codon_counts.get(c).copied().unwrap_or(0) as f64;
                let rscu = (obs * (k as f64)) / (n_aa as f64);
                if rscu > dominant_codon_rscu {
                    dominant_codon_rscu = rscu;
                    dominant_codon = std::str::from_utf8(c).unwrap_or("---").to_string();
                }
            }
        }
        if k >= 2 && n_aa >= 2 {
            let nf = n_aa as f64;
            let sum_p2: f64 = codons
                .iter()
                .map(|c| {
                    let p = codon_counts.get(c).copied().unwrap_or(0) as f64 / nf;
                    p * p
                })
                .sum();
            let f_hat = ((nf * sum_p2) - 1.0) / (nf - 1.0);
            if f_hat > 0.0 {
                f_by_deg.entry(k).or_default().push(f_hat.clamp(1.0 / (k as f64), 1.0));
            }
        }
    }

    let mean_f = |deg: usize| -> f64 {
        match f_by_deg.get(&deg) {
            Some(vals) if !vals.is_empty() => vals.iter().sum::<f64>() / (vals.len() as f64),
            _ => 1.0 / (deg as f64),
        }
    };
    let n_deg = |deg: usize| -> f64 {
        aa_codons.values().filter(|v| v.len() == deg).count() as f64
    };
    let single_codon_aas = n_deg(1);
    let mut enc = single_codon_aas;
    for deg in [2_usize, 3, 4, 6] {
        let count_k = n_deg(deg);
        if count_k > 0.0 {
            enc += count_k / mean_f(deg);
        }
    }
    let effective_number_of_codons = enc.clamp(20.0, 61.0);

    Some(SequenceCodonCompositionRow {
        accession: rec.accession.clone(),
        organism: rec.organism.clone(),
        length_bp: clean.len(),
        is_circular: rec.topology_circular,
        codon_count: total_codons,
        gc_pct: (gc_pct * 100.0).round() / 100.0,
        gc1_pct: (gc1_pct * 100.0).round() / 100.0,
        gc2_pct: (gc2_pct * 100.0).round() / 100.0,
        gc3_pct: (gc3_pct * 100.0).round() / 100.0,
        cpg_oe: (cpg_oe * 10000.0).round() / 10000.0,
        tpa_oe: (tpa_oe * 10000.0).round() / 10000.0,
        effective_number_of_codons: (effective_number_of_codons * 100.0).round() / 100.0,
        dominant_codon,
        dominant_codon_rscu: (dominant_codon_rscu * 1000.0).round() / 1000.0,
        cum_gc_skew_min_bp,
        cum_gc_skew_max_bp,
    })
}

/// Computes Set-wide Codon Usage Bias (`ENC`, `RSCU`), `GC1/GC2/GC3`, `CpG O/E`, `TpA O/E`,
/// and cumulative GC-skew `ori`/`ter` estimates across all cached nucleotide records in a Set.
pub fn compute_set_codon_usage_audit(
    set_name: &str,
    records: &[VaultRecord],
    code: GeneticCode,
) -> SetCodonUsageAudit {
    let rows: Vec<SequenceCodonCompositionRow> = records
        .iter()
        .filter_map(|r| compute_sequence_codon_composition(r, code))
        .collect();
    let n = rows.len().max(1) as f64;
    let mean_gc3_pct = if rows.is_empty() {
        0.0
    } else {
        (rows.iter().map(|r| r.gc3_pct).sum::<f64>() / n * 100.0).round() / 100.0
    };
    let mean_cpg_oe = if rows.is_empty() {
        0.0
    } else {
        (rows.iter().map(|r| r.cpg_oe).sum::<f64>() / n * 10000.0).round() / 10000.0
    };
    let mean_tpa_oe = if rows.is_empty() {
        0.0
    } else {
        (rows.iter().map(|r| r.tpa_oe).sum::<f64>() / n * 10000.0).round() / 10000.0
    };
    let mean_enc = if rows.is_empty() {
        0.0
    } else {
        (rows.iter().map(|r| r.effective_number_of_codons).sum::<f64>() / n * 100.0).round() / 100.0
    };
    let cpg_depleted_count = rows.iter().filter(|r| r.cpg_oe < 0.65).count();
    let strong_codon_bias_count = rows
        .iter()
        .filter(|r| r.effective_number_of_codons < 40.0)
        .count();

    let genetic_code = match code {
        GeneticCode::Standard => String::from("Table 1 (Standard)"),
        GeneticCode::VertebrateMitochondrial => String::from("Table 2 (Vertebrate Mitochondrial)"),
    };

    SetCodonUsageAudit {
        schema_version: String::from("genbank-vault-codon-cpg-audit/v1"),
        set_name: set_name.to_string(),
        genetic_code,
        analyzed_sequences: rows.len(),
        mean_gc3_pct,
        mean_cpg_oe,
        mean_tpa_oe,
        mean_enc,
        cpg_depleted_count,
        strong_codon_bias_count,
        rows,
    }
}

pub fn format_set_codon_audit_json(audit: &SetCodonUsageAudit) -> Result<String, String> {
    serde_json::to_string_pretty(audit)
        .map_err(|e| format!("Failed serializing codon/CpG audit JSON: {e}"))
}

pub fn format_set_codon_audit_csv(audit: &SetCodonUsageAudit) -> String {
    let mut out = String::with_capacity(1024);
    out.push_str(
        "set_name,genetic_code,accession,organism,length_bp,is_circular,codon_count,gc_pct,gc1_pct,gc2_pct,gc3_pct,cpg_oe,tpa_oe,enc,dominant_codon,dominant_codon_rscu,cum_gc_skew_min_bp,cum_gc_skew_max_bp\n",
    );
    for r in &audit.rows {
        let ori = r
            .cum_gc_skew_min_bp
            .map(|v| v.to_string())
            .unwrap_or_default();
        let ter = r
            .cum_gc_skew_max_bp
            .map(|v| v.to_string())
            .unwrap_or_default();
        let _ = writeln!(
            out,
            "{},{},{},{},{},{},{},{:.2},{:.2},{:.2},{:.2},{:.4},{:.4},{:.2},{},{:.3},{},{}",
            csv_escape_field(&audit.set_name),
            csv_escape_field(&audit.genetic_code),
            csv_escape_field(&r.accession),
            csv_escape_field(&r.organism),
            r.length_bp,
            r.is_circular,
            r.codon_count,
            r.gc_pct,
            r.gc1_pct,
            r.gc2_pct,
            r.gc3_pct,
            r.cpg_oe,
            r.tpa_oe,
            r.effective_number_of_codons,
            csv_escape_field(&r.dominant_codon),
            r.dominant_codon_rscu,
            ori,
            ter
        );
    }
    out
}

/// Per-record biophysical (protein MW, pI, charge at pH 7.4, GRAVY, aromaticity, Ikai aliphatic index, TM helices)
/// and nucleotide sequence complexity (Shannon entropy, max homopolymer run, 8-enzyme 6-cutter restriction site count) profile.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BiophysicalRecordProfile {
    pub accession: String,
    pub organism: String,
    pub data_type: String,
    pub source_alphabet: String,
    pub aa_length: usize,
    pub molecular_weight_kda: f64,
    pub isoelectric_point_pi: f64,
    pub net_charge_ph74: f64,
    pub gravy: f64,
    pub aromaticity_pct: f64,
    pub aliphatic_index: f64,
    pub tm_helix_segments: usize,
    pub shannon_entropy_bits: f64,
    pub max_homopolymer_run: usize,
    pub restriction_sites_total: usize,
    pub restriction_enzyme_summary: String,
}

/// Set-wide protein physicochemical & nucleotide complexity / virtual restriction digest audit.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SetBiophysicalAudit {
    pub schema_version: String,
    pub set_name: String,
    pub genetic_code: String,
    pub analyzed_records: usize,
    pub mean_mw_kda: f64,
    pub mean_pi: f64,
    pub mean_gravy: f64,
    pub mean_aliphatic_index: f64,
    pub mean_shannon_entropy_bits: f64,
    pub total_tm_helix_records: usize,
    pub total_restriction_sites: usize,
    pub rows: Vec<BiophysicalRecordProfile>,
}

fn residue_avg_mass_da(aa: u8) -> f64 {
    match aa {
        b'A' => 89.094,
        b'R' => 174.203,
        b'N' => 132.119,
        b'D' => 133.104,
        b'C' => 121.154,
        b'E' => 147.131,
        b'Q' => 146.146,
        b'G' => 75.067,
        b'H' => 155.156,
        b'I' => 131.175,
        b'L' => 131.175,
        b'K' => 146.189,
        b'M' => 149.208,
        b'F' => 165.192,
        b'P' => 115.132,
        b'S' => 105.093,
        b'T' => 119.119,
        b'W' => 204.228,
        b'Y' => 181.191,
        b'V' => 117.148,
        _ => 110.0,
    }
}

fn kyte_doolittle_score(aa: u8) -> f64 {
    match aa {
        b'I' => 4.5,
        b'V' => 4.2,
        b'L' => 3.8,
        b'F' => 2.8,
        b'C' => 2.5,
        b'M' => 1.9,
        b'A' => 1.8,
        b'G' => -0.4,
        b'T' => -0.7,
        b'S' => -0.8,
        b'W' => -0.9,
        b'Y' => -1.3,
        b'P' => -1.6,
        b'H' => -3.2,
        b'E' => -3.5,
        b'Q' => -3.5,
        b'D' => -3.5,
        b'N' => -3.5,
        b'K' => -3.9,
        b'R' => -4.5,
        _ => 0.0,
    }
}

fn peptide_net_charge_at_ph(aa_bytes: &[u8], ph: f64) -> f64 {
    if aa_bytes.is_empty() {
        return 0.0;
    }
    let mut n_d = 0.0_f64;
    let mut n_e = 0.0_f64;
    let mut n_c = 0.0_f64;
    let mut n_y = 0.0_f64;
    let mut n_h = 0.0_f64;
    let mut n_k = 0.0_f64;
    let mut n_r = 0.0_f64;
    for &b in aa_bytes {
        match b {
            b'D' => n_d += 1.0,
            b'E' => n_e += 1.0,
            b'C' => n_c += 1.0,
            b'Y' => n_y += 1.0,
            b'H' => n_h += 1.0,
            b'K' => n_k += 1.0,
            b'R' => n_r += 1.0,
            _ => {}
        }
    }
    // EMBOSS / Bjellqvist pKa values
    let pos = 1.0 / (1.0 + 10.0_f64.powf(ph - 8.6)) // N-terminus
        + n_k / (1.0 + 10.0_f64.powf(ph - 10.8))
        + n_r / (1.0 + 10.0_f64.powf(ph - 12.5))
        + n_h / (1.0 + 10.0_f64.powf(ph - 6.5));
    let neg = 1.0 / (1.0 + 10.0_f64.powf(3.6 - ph)) // C-terminus
        + n_d / (1.0 + 10.0_f64.powf(3.9 - ph))
        + n_e / (1.0 + 10.0_f64.powf(4.1 - ph))
        + n_c / (1.0 + 10.0_f64.powf(8.5 - ph))
        + n_y / (1.0 + 10.0_f64.powf(10.1 - ph));
    pos - neg
}

/// Computes theoretical isoelectric point (`pI`) via 40-step Henderson-Hasselbalch bisection.
pub fn compute_protein_isoelectric_point(aa_seq: &str) -> f64 {
    let bytes: Vec<u8> = aa_seq
        .bytes()
        .filter(|b| b.is_ascii_alphabetic())
        .map(|b| b.to_ascii_uppercase())
        .collect();
    if bytes.is_empty() {
        return 7.0;
    }
    let mut lo = 0.0_f64;
    let mut hi = 14.0_f64;
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        if peptide_net_charge_at_ph(&bytes, mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    ((0.5 * (lo + hi)) * 100.0).round() / 100.0
}

fn shannon_entropy_and_homopolymer(seq: &str) -> (f64, usize) {
    let mut counts = [0_usize; 26];
    let mut total = 0_usize;
    let mut max_run = 0_usize;
    let mut cur_run = 0_usize;
    let mut prev = 0_u8;
    for b in seq.bytes() {
        if b.is_ascii_alphabetic() {
            let u = b.to_ascii_uppercase();
            let idx = (u - b'A') as usize;
            if idx < 26 {
                counts[idx] += 1;
                total += 1;
                if u == prev {
                    cur_run += 1;
                } else {
                    prev = u;
                    cur_run = 1;
                }
                max_run = max_run.max(cur_run);
            }
        }
    }
    if total == 0 {
        return (0.0, 0);
    }
    let tf = total as f64;
    let mut h = 0.0_f64;
    for &c in &counts {
        if c > 0 {
            let p = c as f64 / tf;
            h -= p * p.log2();
        }
    }
    ((h * 1000.0).round() / 1000.0, max_run)
}

fn count_canonical_restriction_sites(dna_seq: &str) -> (usize, String) {
    const ENZYMES: [(&str, &str); 8] = [
        ("EcoRI", "GAATTC"),
        ("BamHI", "GGATCC"),
        ("HindIII", "AAGCTT"),
        ("NotI", "GCGGCCGC"),
        ("XhoI", "CTCGAG"),
        ("PstI", "CTGCAG"),
        ("SacI", "GAGCTC"),
        ("KpnI", "GGTACC"),
    ];
    let clean: String = dna_seq
        .bytes()
        .filter(|b| b.is_ascii_alphabetic())
        .map(|b| {
            let u = b.to_ascii_uppercase();
            if u == b'U' { 'T' } else { u as char }
        })
        .collect();
    let mut total = 0_usize;
    let mut hits = Vec::new();
    for (name, motif) in ENZYMES {
        let mut count = 0_usize;
        let mut start = 0_usize;
        while let Some(pos) = clean[start..].find(motif) {
            count += 1;
            start += pos + 1;
        }
        if count > 0 {
            total += count;
            hits.push(format!("{name}:{count}"));
        }
    }
    let summary = if hits.is_empty() {
        String::from("none")
    } else {
        hits.join("; ")
    };
    (total, summary)
}

fn count_tm_helices_kd(aa_bytes: &[u8]) -> usize {
    const WIN: usize = 19;
    if aa_bytes.len() < WIN {
        return 0;
    }
    let mut segments = 0_usize;
    let mut in_tm = false;
    for win in aa_bytes.windows(WIN) {
        let mean_kd = win.iter().map(|&b| kyte_doolittle_score(b)).sum::<f64>() / (WIN as f64);
        if mean_kd >= 1.6 {
            if !in_tm {
                segments += 1;
                in_tm = true;
            }
        } else if mean_kd < 1.2 {
            in_tm = false;
        }
    }
    segments
}

/// Computes Set-wide protein physicochemical properties (MW kDa, theoretical pI, net charge at pH 7.4,
/// GRAVY, aromaticity, Ikai aliphatic index, Kyte-Doolittle TM helices) plus nucleotide Shannon entropy,
/// max homopolymer run length, and 8-enzyme 6-cutter restriction site digest counts.
pub fn compute_set_biophysical_audit(
    set_name: &str,
    records: &[VaultRecord],
    code: GeneticCode,
) -> SetBiophysicalAudit {
    let mut rows = Vec::new();

    for rec in records {
        if rec.sequence.trim().is_empty() {
            continue;
        }
        let is_protein = rec.data_type == NcbiDataType::Protein;
        let (entropy, max_run) = shannon_entropy_and_homopolymer(&rec.sequence);
        let (restriction_sites_total, restriction_enzyme_summary) = if is_protein {
            (0, String::from("N/A (protein)"))
        } else {
            count_canonical_restriction_sites(&rec.sequence)
        };

        let aa_seq: String = if is_protein {
            rec.sequence
                .bytes()
                .filter(|b| b.is_ascii_alphabetic())
                .map(|b| b.to_ascii_uppercase() as char)
                .collect()
        } else {
            let orfs = scan_six_frame_orfs(&rec.sequence, code, 15);
            if let Some(best) = orfs.first() {
                let clean: String = rec
                    .sequence
                    .bytes()
                    .filter(|b| b.is_ascii_alphabetic())
                    .map(|b| {
                        let u = b.to_ascii_uppercase();
                        if u == b'U' { 'T' } else { u as char }
                    })
                    .collect();
                let s = best.start_bp.saturating_sub(1) as usize;
                let e = (best.end_bp as usize).min(clean.len());
                if s < e {
                    let sub = &clean[s..e];
                    let oriented = if best.strand == Strand::Reverse {
                        reverse_complement(sub)
                    } else {
                        sub.to_string()
                    };
                    translate_dna_frame_with_table(&oriented, 0, code)
                        .trim_end_matches('*')
                        .to_string()
                } else {
                    translate_dna_frame_with_table(&rec.sequence, 0, code)
                        .replace('*', "")
                }
            } else {
                translate_dna_frame_with_table(&rec.sequence, 0, code).replace('*', "")
            }
        };

        let aa_bytes: Vec<u8> = aa_seq
            .bytes()
            .filter(|b| b.is_ascii_alphabetic())
            .map(|b| b.to_ascii_uppercase())
            .collect();
        let aa_len = aa_bytes.len();

        let mw_kda = if aa_len == 0 {
            0.0
        } else {
            let sum_da: f64 = aa_bytes.iter().map(|&b| residue_avg_mass_da(b)).sum();
            let water_loss = ((aa_len.saturating_sub(1)) as f64) * 18.01528;
            (((sum_da - water_loss) / 1000.0) * 1000.0).round() / 1000.0
        };
        let pi = compute_protein_isoelectric_point(&aa_seq);
        let net_charge_ph74 = (peptide_net_charge_at_ph(&aa_bytes, 7.4) * 100.0).round() / 100.0;
        let gravy = if aa_len == 0 {
            0.0
        } else {
            let sum_kd: f64 = aa_bytes.iter().map(|&b| kyte_doolittle_score(b)).sum();
            ((sum_kd / aa_len as f64) * 1000.0).round() / 1000.0
        };

        let mut n_aro = 0_usize;
        let mut n_a = 0_usize;
        let mut n_v = 0_usize;
        let mut n_i = 0_usize;
        let mut n_l = 0_usize;
        for &b in &aa_bytes {
            match b {
                b'F' | b'W' | b'Y' => n_aro += 1,
                b'A' => n_a += 1,
                b'V' => n_v += 1,
                b'I' => n_i += 1,
                b'L' => n_l += 1,
                _ => {}
            }
        }
        let aromaticity_pct = if aa_len == 0 {
            0.0
        } else {
            ((n_aro as f64 / aa_len as f64) * 10000.0).round() / 100.0
        };
        // Ikai (1980) Aliphatic Index = X(Ala) + 2.9 * X(Val) + 3.9 * (X(Ile) + X(Leu)) in mol%
        let aliphatic_index = if aa_len == 0 {
            0.0
        } else {
            let nf = aa_len as f64;
            let ai = 100.0
                * ((n_a as f64 / nf)
                    + 2.9 * (n_v as f64 / nf)
                    + 3.9 * ((n_i + n_l) as f64 / nf));
            (ai * 100.0).round() / 100.0
        };
        let tm_helix_segments = count_tm_helices_kd(&aa_bytes);

        rows.push(BiophysicalRecordProfile {
            accession: rec.accession.clone(),
            organism: rec.organism.clone(),
            data_type: rec.data_type.label().to_string(),
            source_alphabet: if is_protein {
                String::from("Protein")
            } else {
                String::from("Nucleotide->ORF")
            },
            aa_length: aa_len,
            molecular_weight_kda: mw_kda,
            isoelectric_point_pi: pi,
            net_charge_ph74,
            gravy,
            aromaticity_pct,
            aliphatic_index,
            tm_helix_segments,
            shannon_entropy_bits: entropy,
            max_homopolymer_run: max_run,
            restriction_sites_total,
            restriction_enzyme_summary,
        });
    }

    let n = rows.len().max(1) as f64;
    let mean_mw_kda = if rows.is_empty() {
        0.0
    } else {
        (rows.iter().map(|r| r.molecular_weight_kda).sum::<f64>() / n * 1000.0).round() / 1000.0
    };
    let mean_pi = if rows.is_empty() {
        0.0
    } else {
        (rows.iter().map(|r| r.isoelectric_point_pi).sum::<f64>() / n * 100.0).round() / 100.0
    };
    let mean_gravy = if rows.is_empty() {
        0.0
    } else {
        (rows.iter().map(|r| r.gravy).sum::<f64>() / n * 1000.0).round() / 1000.0
    };
    let mean_aliphatic_index = if rows.is_empty() {
        0.0
    } else {
        (rows.iter().map(|r| r.aliphatic_index).sum::<f64>() / n * 100.0).round() / 100.0
    };
    let mean_shannon_entropy_bits = if rows.is_empty() {
        0.0
    } else {
        (rows.iter().map(|r| r.shannon_entropy_bits).sum::<f64>() / n * 1000.0).round() / 1000.0
    };
    let total_tm_helix_records = rows.iter().filter(|r| r.tm_helix_segments > 0).count();
    let total_restriction_sites = rows.iter().map(|r| r.restriction_sites_total).sum();

    let genetic_code = match code {
        GeneticCode::Standard => String::from("Table 1 (Standard)"),
        GeneticCode::VertebrateMitochondrial => String::from("Table 2 (Vertebrate Mitochondrial)"),
    };

    SetBiophysicalAudit {
        schema_version: String::from("genbank-vault-biophysical-audit/v1"),
        set_name: set_name.to_string(),
        genetic_code,
        analyzed_records: rows.len(),
        mean_mw_kda,
        mean_pi,
        mean_gravy,
        mean_aliphatic_index,
        mean_shannon_entropy_bits,
        total_tm_helix_records,
        total_restriction_sites,
        rows,
    }
}

pub fn format_set_biophysical_audit_json(audit: &SetBiophysicalAudit) -> Result<String, String> {
    serde_json::to_string_pretty(audit)
        .map_err(|e| format!("Failed serializing biophysical audit JSON: {e}"))
}

pub fn format_set_biophysical_audit_csv(audit: &SetBiophysicalAudit) -> String {
    let mut out = String::with_capacity(1024);
    out.push_str(
        "set_name,genetic_code,accession,organism,data_type,source_alphabet,aa_length,mw_kda,pi,net_charge_ph74,gravy,aromaticity_pct,aliphatic_index,tm_helix_segments,shannon_entropy_bits,max_homopolymer_run,restriction_sites_total,restriction_enzyme_summary\n",
    );
    for r in &audit.rows {
        let _ = writeln!(
            out,
            "{},{},{},{},{},{},{},{:.3},{:.2},{:.2},{:.3},{:.2},{:.2},{},{:.3},{},{},{}",
            csv_escape_field(&audit.set_name),
            csv_escape_field(&audit.genetic_code),
            csv_escape_field(&r.accession),
            csv_escape_field(&r.organism),
            csv_escape_field(&r.data_type),
            csv_escape_field(&r.source_alphabet),
            r.aa_length,
            r.molecular_weight_kda,
            r.isoelectric_point_pi,
            r.net_charge_ph74,
            r.gravy,
            r.aromaticity_pct,
            r.aliphatic_index,
            r.tm_helix_segments,
            r.shannon_entropy_bits,
            r.max_homopolymer_run,
            r.restriction_sites_total,
            csv_escape_field(&r.restriction_enzyme_summary)
        );
    }
    out
}

/// SantaLucia (1998) PNAS 95:1460-1465 unified DNA nearest-neighbor parameters
/// `(delta_h_kcal_per_mol, delta_s_cal_per_mol_k)` for a 5'->3' dinucleotide step.
fn santalucia_nn_step(b1: u8, b2: u8) -> (f64, f64) {
    match (b1, b2) {
        (b'A', b'A') | (b'T', b'T') => (-7.9, -22.2),
        (b'A', b'T') => (-7.2, -20.4),
        (b'T', b'A') => (-7.2, -21.3),
        (b'C', b'A') | (b'T', b'G') => (-8.5, -22.7),
        (b'G', b'T') | (b'A', b'C') => (-8.4, -22.4),
        (b'C', b'T') | (b'A', b'G') => (-7.8, -21.0),
        (b'G', b'A') | (b'T', b'C') => (-8.2, -22.2),
        (b'C', b'G') => (-10.6, -27.2),
        (b'G', b'C') => (-9.8, -24.4),
        (b'G', b'G') | (b'C', b'C') => (-8.0, -19.9),
        _ => (-8.0, -21.5),
    }
}

fn dna_complement_byte(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'N',
    }
}

fn dna_revcomp_bytes(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| dna_complement_byte(b)).collect()
}

/// Computes DNA oligonucleotide melting temperature `T_m` (°C) using the
/// SantaLucia (1998) Unified Nearest-Neighbor thermodynamic model with
/// monovalent `[Na+]` salt correction (`na_mm`, default 50 mM) and total
/// strand concentration (`oligo_nm`, default 250 nM).
pub fn compute_oligo_nn_tm_c(oligo: &str, na_mm: f64, oligo_nm: f64) -> f64 {
    let clean: Vec<u8> = oligo
        .bytes()
        .map(|b| match b.to_ascii_uppercase() {
            b'U' => b'T',
            other => other,
        })
        .filter(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
        .collect();
    if clean.len() < 2 {
        return 0.0;
    }

    let mut dh = 0.0_f64;
    let mut ds = 0.0_f64;

    // Terminal initiation parameters (SantaLucia 1998 Table 1)
    for &end_base in &[clean[0], clean[clean.len() - 1]] {
        match end_base {
            b'G' | b'C' => {
                dh += 0.1;
                ds += -2.8;
            }
            _ => {
                dh += 2.3;
                ds += 4.1;
            }
        }
    }

    for w in clean.windows(2) {
        let (step_h, step_s) = santalucia_nn_step(w[0], w[1]);
        dh += step_h;
        ds += step_s;
    }

    let rc = dna_revcomp_bytes(&clean);
    let is_self_comp = clean == rc;
    if is_self_comp {
        ds -= 1.4;
    }

    let na_molar = (na_mm.clamp(1.0, 2000.0)) * 1e-3;
    let ds_salt = ds + 0.368 * ((clean.len() - 1) as f64) * na_molar.ln();

    let r_gas = 1.9872_f64; // cal / (mol * K)
    let c_total = (oligo_nm.clamp(1.0, 100_000.0)) * 1e-9;
    let denom_factor = if is_self_comp { 1.0 } else { 4.0 };
    let denom = ds_salt + r_gas * (c_total / denom_factor).ln();
    if denom.abs() < 1e-9 {
        return 0.0;
    }
    let tm_c = (dh * 1000.0) / denom - 273.15;
    (tm_c * 100.0).round() / 100.0
}

fn oligo_gc_pct(seq: &[u8]) -> f64 {
    if seq.is_empty() {
        return 0.0;
    }
    let gc = seq.iter().filter(|&&b| b == b'G' || b == b'C').count();
    (gc as f64 / seq.len() as f64) * 100.0
}

fn oligo_max_homopolymer(seq: &[u8]) -> usize {
    let mut best = 0_usize;
    let mut cur = 0_usize;
    let mut prev = 0_u8;
    for &b in seq {
        if b == prev {
            cur += 1;
        } else {
            prev = b;
            cur = 1;
        }
        if cur > best {
            best = cur;
        }
    }
    best
}

fn oligo_self_dimer_max_run(seq: &[u8]) -> usize {
    let n = seq.len();
    if n == 0 {
        return 0;
    }
    let rc = dna_revcomp_bytes(seq);
    let mut best = 0_usize;
    for shift in -(n as isize - 1)..=(n as isize - 1) {
        let mut run = 0_usize;
        for i in 0..n {
            let j = i as isize + shift;
            if j >= 0 && (j as usize) < n && seq[i] == rc[j as usize] {
                run += 1;
                if run > best {
                    best = run;
                }
            } else {
                run = 0;
            }
        }
    }
    best
}

fn oligo_hairpin_max_stem(seq: &[u8]) -> usize {
    let n = seq.len();
    if n < 10 {
        return 0;
    }
    let mut best = 0_usize;
    for stem_len in 3..=(n / 2).min(8) {
        for i in 0..n {
            if i + stem_len + 3 >= n {
                break;
            }
            for loop_len in 3..=8 {
                let j = i + stem_len + loop_len;
                if j + stem_len > n {
                    break;
                }
                let mut matches = 0_usize;
                for k in 0..stem_len {
                    if seq[i + k] == dna_complement_byte(seq[j + stem_len - 1 - k]) {
                        matches += 1;
                    }
                }
                if matches == stem_len && stem_len > best {
                    best = stem_len;
                }
            }
        }
    }
    best
}

fn oligo_3prime_gc_clamp(seq: &[u8]) -> usize {
    let tail_start = seq.len().saturating_sub(5);
    seq[tail_start..]
        .iter()
        .filter(|&&b| b == b'G' || b == b'C')
        .count()
}

fn score_single_primer(seq: &[u8], na_mm: f64, oligo_nm: f64) -> (f64, f64, f64, usize, usize, usize, usize) {
    let s = String::from_utf8_lossy(seq);
    let tm = compute_oligo_nn_tm_c(&s, na_mm, oligo_nm);
    let gc = oligo_gc_pct(seq);
    let homo = oligo_max_homopolymer(seq);
    let dimer = oligo_self_dimer_max_run(seq);
    let hairpin = oligo_hairpin_max_stem(seq);
    let clamp = oligo_3prime_gc_clamp(seq);

    let mut penalty = (tm - 60.0).abs() * 1.4;
    if !(40.0..=60.0).contains(&gc) {
        penalty += (gc - 50.0).abs() * 0.35;
    }
    if homo >= 4 {
        penalty += ((homo - 3) as f64) * 3.0;
    }
    if dimer >= 5 {
        penalty += ((dimer - 4) as f64) * 2.5;
    }
    if hairpin >= 4 {
        penalty += ((hairpin - 3) as f64) * 3.0;
    }
    if clamp == 0 || clamp >= 4 {
        penalty += 2.5;
    }
    (penalty, tm, gc, homo, dimer, hairpin, clamp)
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrimerAuditRow {
    pub accession: String,
    pub organism: String,
    pub seq_len_bp: usize,
    pub fwd_primer: String,
    pub fwd_start_1based: usize,
    pub fwd_tm_c: f64,
    pub fwd_gc_pct: f64,
    pub rev_primer: String,
    pub rev_end_1based: usize,
    pub rev_tm_c: f64,
    pub rev_gc_pct: f64,
    pub tm_delta_c: f64,
    pub amplicon_len_bp: usize,
    pub amplicon_gc_pct: f64,
    pub max_self_dimer_bp: usize,
    pub max_hairpin_stem_bp: usize,
    pub max_homopolymer_run: usize,
    pub qc_grade: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SetPrimerAudit {
    pub set_name: String,
    pub na_mm: f64,
    pub oligo_nm: f64,
    pub analyzed_nucleotide_records: usize,
    pub optimal_pairs: usize,
    pub acceptable_pairs: usize,
    pub caution_pairs: usize,
    pub mean_primer_tm_c: f64,
    pub mean_amplicon_len_bp: f64,
    pub rows: Vec<PrimerAuditRow>,
}

/// Designs a candidate PCR primer pair (18-22 nt) for a single nucleotide sequence
/// using SantaLucia (1998) Unified Nearest-Neighbor `T_m` and secondary-structure QC.
pub fn design_best_primer_pair(
    accession: &str,
    organism: &str,
    raw_seq: &str,
    na_mm: f64,
    oligo_nm: f64,
) -> Option<PrimerAuditRow> {
    let clean: Vec<u8> = raw_seq
        .bytes()
        .map(|b| match b.to_ascii_uppercase() {
            b'U' => b'T',
            other => other,
        })
        .filter(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
        .collect();
    let n = clean.len();
    if n < 60 {
        return None;
    }

    // Bound search window for very long chromosomes/mitogenomes so audit stays instant
    let scan_limit = n.min(4000);
    let primer_len = 20_usize.min(scan_limit / 3);
    let (min_amp, max_amp) = if scan_limit >= 260 {
        (150_usize, 550_usize.min(scan_limit))
    } else {
        (50_usize.min(scan_limit), scan_limit)
    };
    let step = if scan_limit > 1200 { 25 } else { 10 };

    // Collect top candidate forward and reverse windows
    let mut fwd_cands: Vec<(usize, f64, f64, f64, usize, usize, usize)> = Vec::new();
    let mut rev_cands: Vec<(usize, Vec<u8>, f64, f64, f64, usize, usize, usize)> = Vec::new();

    let mut pos = 0_usize;
    while pos + primer_len <= scan_limit {
        let slice = &clean[pos..pos + primer_len];
        let (pen, tm, gc, homo, dimer, hairpin, _clamp) =
            score_single_primer(slice, na_mm, oligo_nm);
        if pos + min_amp <= scan_limit {
            fwd_cands.push((pos, pen, tm, gc, homo, dimer, hairpin));
        }
        if pos + primer_len >= min_amp {
            let rc = dna_revcomp_bytes(slice);
            let (rpen, rtm, rgc, rhomo, rdimer, rhairpin, _rclamp) =
                score_single_primer(&rc, na_mm, oligo_nm);
            rev_cands.push((pos + primer_len, rc, rpen, rtm, rgc, rhomo, rdimer, rhairpin));
        }
        pos += step;
    }

    fwd_cands.sort_by(|a, b| a.1.total_cmp(&b.1));
    rev_cands.sort_by(|a, b| a.2.total_cmp(&b.2));
    fwd_cands.truncate(24);
    rev_cands.truncate(24);

    let mut best_pair: Option<(f64, PrimerAuditRow)> = None;
    for &(fpos, fpen, ftm, fgc, fhomo, fdimer, fhairpin) in &fwd_cands {
        for (rend, rseq, rpen, rtm, rgc, rhomo, rdimer, rhairpin) in &rev_cands {
            if *rend <= fpos + primer_len {
                continue;
            }
            let amp_len = *rend - fpos;
            if amp_len < min_amp || amp_len > max_amp {
                continue;
            }
            let tm_delta = (ftm - *rtm).abs();
            let total_pen = fpen + *rpen + tm_delta * 2.0;
            let replace = match &best_pair {
                Some((cur_pen, _)) => total_pen < *cur_pen,
                None => true,
            };
            if replace {
                let amp_gc = oligo_gc_pct(&clean[fpos..*rend]);
                let max_dimer = fdimer.max(*rdimer);
                let max_hairpin = fhairpin.max(*rhairpin);
                let max_homo = fhomo.max(*rhomo);
                let qc_grade = if tm_delta <= 2.5
                    && (54.0..=66.0).contains(&ftm)
                    && (54.0..=66.0).contains(rtm)
                    && max_dimer <= 5
                    && max_hairpin <= 4
                    && max_homo <= 4
                {
                    "Optimal"
                } else if tm_delta <= 5.0 && (48.0..=72.0).contains(&ftm) && (48.0..=72.0).contains(rtm) {
                    "Acceptable"
                } else {
                    "Caution"
                };

                let row = PrimerAuditRow {
                    accession: accession.to_string(),
                    organism: organism.to_string(),
                    seq_len_bp: n,
                    fwd_primer: String::from_utf8_lossy(&clean[fpos..fpos + primer_len]).to_string(),
                    fwd_start_1based: fpos + 1,
                    fwd_tm_c: ftm,
                    fwd_gc_pct: (fgc * 10.0).round() / 10.0,
                    rev_primer: String::from_utf8_lossy(rseq).to_string(),
                    rev_end_1based: *rend,
                    rev_tm_c: *rtm,
                    rev_gc_pct: (*rgc * 10.0).round() / 10.0,
                    tm_delta_c: (tm_delta * 100.0).round() / 100.0,
                    amplicon_len_bp: amp_len,
                    amplicon_gc_pct: (amp_gc * 10.0).round() / 10.0,
                    max_self_dimer_bp: max_dimer,
                    max_hairpin_stem_bp: max_hairpin,
                    max_homopolymer_run: max_homo,
                    qc_grade: qc_grade.to_string(),
                };
                best_pair = Some((total_pen, row));
            }
        }
    }

    best_pair.map(|(_, row)| row)
}

/// Computes a Set-wide PCR primer thermodynamic & amplicon QC audit across all
/// nucleotide records in a Set using SantaLucia (1998) Nearest-Neighbor `T_m`.
pub fn compute_set_primer_audit(
    set_name: &str,
    records: &[VaultRecord],
    na_mm: f64,
    oligo_nm: f64,
) -> SetPrimerAudit {
    let mut rows = Vec::new();
    let mut optimal_pairs = 0_usize;
    let mut acceptable_pairs = 0_usize;
    let mut caution_pairs = 0_usize;
    let mut sum_tm = 0.0_f64;
    let mut sum_amp = 0.0_f64;

    for rec in records {
        if rec.data_type == NcbiDataType::Protein || rec.sequence.len() < 60 {
            continue;
        }
        if let Some(row) =
            design_best_primer_pair(&rec.accession, &rec.organism, &rec.sequence, na_mm, oligo_nm)
        {
            match row.qc_grade.as_str() {
                "Optimal" => optimal_pairs += 1,
                "Acceptable" => acceptable_pairs += 1,
                _ => caution_pairs += 1,
            }
            sum_tm += 0.5 * (row.fwd_tm_c + row.rev_tm_c);
            sum_amp += row.amplicon_len_bp as f64;
            rows.push(row);
        }
    }

    let n = rows.len();
    let mean_primer_tm_c = if n > 0 {
        ((sum_tm / n as f64) * 100.0).round() / 100.0
    } else {
        0.0
    };
    let mean_amplicon_len_bp = if n > 0 {
        ((sum_amp / n as f64) * 10.0).round() / 10.0
    } else {
        0.0
    };

    SetPrimerAudit {
        set_name: set_name.to_string(),
        na_mm,
        oligo_nm,
        analyzed_nucleotide_records: n,
        optimal_pairs,
        acceptable_pairs,
        caution_pairs,
        mean_primer_tm_c,
        mean_amplicon_len_bp,
        rows,
    }
}

pub fn format_set_primer_audit_json(audit: &SetPrimerAudit) -> Result<String, String> {
    serde_json::to_string_pretty(audit)
        .map_err(|e| format!("Failed serializing primer audit JSON: {e}"))
}

pub fn format_set_primer_audit_csv(audit: &SetPrimerAudit) -> String {
    let mut out = String::with_capacity(1024);
    out.push_str(
        "set_name,na_mm,oligo_nm,accession,organism,seq_len_bp,fwd_primer,fwd_start_1based,fwd_tm_c,fwd_gc_pct,rev_primer,rev_end_1based,rev_tm_c,rev_gc_pct,tm_delta_c,amplicon_len_bp,amplicon_gc_pct,max_self_dimer_bp,max_hairpin_stem_bp,max_homopolymer_run,qc_grade\n",
    );
    for r in &audit.rows {
        let _ = writeln!(
            out,
            "{},{:.1},{:.1},{},{},{},{},{},{:.2},{:.1},{},{},{:.2},{:.1},{:.2},{},{:.1},{},{},{},{}",
            csv_escape_field(&audit.set_name),
            audit.na_mm,
            audit.oligo_nm,
            csv_escape_field(&r.accession),
            csv_escape_field(&r.organism),
            r.seq_len_bp,
            csv_escape_field(&r.fwd_primer),
            r.fwd_start_1based,
            r.fwd_tm_c,
            r.fwd_gc_pct,
            csv_escape_field(&r.rev_primer),
            r.rev_end_1based,
            r.rev_tm_c,
            r.rev_gc_pct,
            r.tm_delta_c,
            r.amplicon_len_bp,
            r.amplicon_gc_pct,
            r.max_self_dimer_bp,
            r.max_hairpin_stem_bp,
            r.max_homopolymer_run,
            csv_escape_field(&r.qc_grade)
        );
    }
    out
}
