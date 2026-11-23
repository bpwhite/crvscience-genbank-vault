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

use crate::models::{AnnotationFeature, NcbiDataType, ParsedAccessionEntry, Strand, VaultRecord};
use sha2::{Digest, Sha256};
use std::collections::HashSet;

/// Parses a user-uploaded accession list (`.txt`, `.csv`, `.tsv`, or multi-line/comma-separated text),
/// ignoring comments (`#`), empty lines, and common header tokens (`accession`, `acc`, `id`, `refseq`),
/// deduplicating in order, and inferring the most appropriate 5-type NCBI gate per accession.
pub fn parse_accession_list(
    raw: &str,
    override_gate: Option<NcbiDataType>,
) -> Vec<ParsedAccessionEntry> {
    let mut seen = HashSet::new();
    let mut out = Vec::new();

    for raw_line in raw.lines() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with("//") {
            continue;
        }
        // FASTA header line (`>ref|NP_000537.3| p53`): only parse the identifier field before whitespace,
        // preserving trailing description text as `label_hint`.
        if line.starts_with('>') {
            let mut parts = line.splitn(2, char::is_whitespace);
            if let Some(first) = parts.next() {
                let label = parts
                    .next()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .map(str::to_string);
                if let Some(entry) = build_accession_entry(first, label, override_gate, &mut seen) {
                    out.push(entry);
                }
            }
            continue;
        }
        // If CSV/TSV with extra metadata columns (`ACCESSION,Gate/Label`), inspect column 0 as accession
        // unless the line is a comma/space-separated flat list of accessions.
        let tokens: Vec<&str> = if line.contains('\t') {
            let cols: Vec<&str> = line.split('\t').map(str::trim).collect();
            if let Some(first) = cols.first().copied() {
                let label = cols.get(1).copied().filter(|s| !s.is_empty()).map(str::to_string);
                if let Some(entry) = build_accession_entry(first, label, override_gate, &mut seen) {
                    out.push(entry);
                }
            }
            continue;
        } else {
            line.split(|c: char| c == ',' || c == ';' || c.is_whitespace())
                .map(|s| s.trim_matches(|c: char| c == '"' || c == '\''))
                .filter(|s| !s.is_empty())
                .collect()
        };

        for tok in tokens {
            if let Some(entry) = build_accession_entry(tok, None, override_gate, &mut seen) {
                out.push(entry);
            }
        }
    }
    out
}

fn build_accession_entry(
    raw_token: &str,
    label_hint: Option<String>,
    override_gate: Option<NcbiDataType>,
    seen: &mut HashSet<String>,
) -> Option<ParsedAccessionEntry> {
    let clean = raw_token
        .trim()
        .trim_start_matches('>')
        .split('|')
        .find(|seg| !seg.is_empty() && !seg.eq_ignore_ascii_case("ref") && !seg.eq_ignore_ascii_case("gb"))
        .unwrap_or(raw_token)
        .trim();

    if clean.len() < 5 || clean.len() > 32 {
        return None;
    }
    let low = clean.to_ascii_lowercase();
    if matches!(
        low.as_str(),
        "accession"
            | "accessions"
            | "accession_id"
            | "refseq"
            | "genbank"
            | "id"
            | "uid"
            | "gene"
            | "organism"
    ) {
        return None;
    }
    // NCBI/INSDC/UniProt accessions and numeric UIDs carry at least 4 ASCII digits in the base stem
    // (filtering out short gene/protein tokens such as `p53`, `TP53`, or `COX1`).
    let base_stem = clean.split('.').next().unwrap_or(clean);
    if base_stem.chars().filter(|c| c.is_ascii_digit()).count() < 4 {
        return None;
    }
    if !clean
        .chars()
        .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '.' || c == ':')
    {
        return None;
    }

    let normalized = clean.to_ascii_uppercase();
    if !seen.insert(normalized.clone()) {
        return None;
    }
    let inferred_gate = override_gate.unwrap_or_else(|| infer_gate_for_accession(&normalized));
    Some(ParsedAccessionEntry {
        accession: normalized,
        inferred_gate,
        label_hint,
    })
}

/// Infers the default 5-type NCBI gate directly from an NCBI RefSeq/GenBank accession prefix.
pub fn infer_gate_for_accession(acc_upper: &str) -> NcbiDataType {
    let upper = acc_upper.trim().to_ascii_uppercase();
    if upper.starts_with("NP_")
        || upper.starts_with("XP_")
        || upper.starts_with("WP_")
        || upper.starts_with("YP_")
        || upper.starts_with("P0")
        || upper.starts_with("Q9")
    {
        NcbiDataType::Protein
    } else if upper.starts_with("GCF_") || upper.starts_with("GCA_") {
        NcbiDataType::LinearGenome
    } else if upper.starts_with("NC_012920")
        || upper.starts_with("J01415")
        || upper.starts_with("NC_000909")
        || upper.starts_with("NC_013967")
        || upper.starts_with("NC_001732")
        || upper.starts_with("NC_001733")
        || upper.starts_with("NZ_CP")
        || (upper.starts_with("CP") && upper.as_bytes().get(2).is_some_and(u8::is_ascii_digit))
    {
        NcbiDataType::CircularGenome
    } else if upper.starts_with("NC_0000") || upper.starts_with("NC_0723") || upper.starts_with("CM0006") {
        NcbiDataType::LinearChromosome
    } else {
        NcbiDataType::Nucleotide
    }
}

/// Computes hex-encoded SHA-256 digest of sequence + accession for offline sync integrity verification.
pub fn compute_record_sha256(accession: &str, sequence: &str, annotation_count: usize) -> String {
    let mut hasher = Sha256::new();
    hasher.update(accession.as_bytes());
    hasher.update(b":");
    hasher.update(sequence.as_bytes());
    hasher.update(b":");
    hasher.update(annotation_count.to_string().as_bytes());
    let digest = hasher.finalize();
    let mut hex = String::with_capacity(64);
    for byte in digest {
        hex.push_str(&format!("{:02x}", byte));
    }
    hex
}

/// Parses FASTA text (`>ACCESSION description\nSEQUENCE...`) into `(accession, title, sequence)`.
pub fn parse_fasta(raw: &str) -> Option<(String, String, String)> {
    let mut lines = raw.lines().map(str::trim).filter(|l| !l.is_empty());
    let header = lines.next()?;
    let header_body = header.strip_prefix('>').unwrap_or(header).trim();
    let mut parts = header_body.splitn(2, char::is_whitespace);
    let accession = parts.next().unwrap_or("UNKNOWN").to_string();
    let title = parts.next().unwrap_or(&accession).trim().to_string();

    let mut seq = String::new();
    for line in lines {
        if line.starts_with('>') {
            break;
        }
        for ch in line.chars() {
            if ch.is_ascii_alphabetic() || ch == '*' || ch == '-' {
                seq.push(ch.to_ascii_uppercase());
            }
        }
    }
    Some((accession, title, seq))
}

/// Parses an NCBI GenBank (`.gb` / `.gbff`) or GenPept (`.gp`) flat file into a gated `VaultRecord`.
pub fn parse_genbank_flatfile(raw: &str, target_gate: NcbiDataType, source_url: &str) -> Result<VaultRecord, String> {
    let mut locus_name = String::new();
    let mut declared_len: u64 = 0;
    let mut topology_circular = target_gate.is_circular();
    let mut definition = String::new();
    let mut accession = String::new();
    let mut organism = String::from("Unknown organism");
    let mut tax_id: u32 = 0;

    let mut in_definition = false;
    let mut in_features = false;
    let mut in_origin = false;
    let mut sequence = String::new();
    let mut annotations: Vec<AnnotationFeature> = Vec::new();
    let mut current_feat: Option<AnnotationFeature> = None;
    let mut last_qual_idx: Option<usize> = None;
    let mut pending_location = String::new();

    for raw_line in raw.lines() {
        if raw_line.starts_with("//") {
            break;
        }
        if !in_features && !in_origin && in_definition {
            if raw_line.starts_with(' ') && !raw_line.trim().is_empty() {
                if !definition.is_empty() {
                    definition.push(' ');
                }
                definition.push_str(raw_line.trim());
                continue;
            }
            in_definition = false;
        }
        if raw_line.starts_with("LOCUS") {
            let tokens: Vec<&str> = raw_line.split_whitespace().collect();
            if tokens.len() >= 3 {
                locus_name = tokens[1].to_string();
                if let Ok(n) = tokens[2].parse::<u64>() {
                    declared_len = n;
                }
            }
            let lower = raw_line.to_lowercase();
            if lower.contains("circular") {
                topology_circular = true;
            } else if lower.contains("linear") {
                topology_circular = false;
            }
            continue;
        }
        if let Some(rest) = raw_line.strip_prefix("DEFINITION") {
            definition = rest.trim().to_string();
            in_definition = true;
            continue;
        }
        if let Some(rest) = raw_line.strip_prefix("VERSION") {
            if let Some(ver) = rest.split_whitespace().next() {
                accession = ver.to_string();
            }
            continue;
        }
        if accession.is_empty() {
            if let Some(rest) = raw_line.strip_prefix("ACCESSION") {
                if let Some(acc) = rest.split_whitespace().next() {
                    accession = acc.to_string();
                }
                continue;
            }
        }
        if let Some(rest) = raw_line.trim_start().strip_prefix("ORGANISM") {
            organism = rest.trim().to_string();
            continue;
        }
        if raw_line.starts_with("FEATURES") {
            in_features = true;
            in_origin = false;
            continue;
        }
        if raw_line.starts_with("ORIGIN") {
            if let Some(feat) = current_feat.take() {
                finalize_genbank_feature(feat, &mut annotations, &mut tax_id);
            }
            in_features = false;
            in_origin = true;
            continue;
        }

        if in_origin {
            for ch in raw_line.chars() {
                if ch.is_ascii_alphabetic() {
                    sequence.push(ch.to_ascii_uppercase());
                }
            }
            continue;
        }

        if in_features {
            let leading_spaces = raw_line.chars().take_while(|c| *c == ' ').count();
            let trimmed = raw_line.trim();
            if trimmed.is_empty() {
                continue;
            }

            if leading_spaces <= 8 && !trimmed.starts_with('/') {
                if let Some(prev) = current_feat.take() {
                    finalize_genbank_feature(prev, &mut annotations, &mut tax_id);
                }
                let mut parts = trimmed.splitn(2, char::is_whitespace);
                let ftype = parts.next().unwrap_or("misc_feature").to_string();
                let loc_str = parts.next().unwrap_or("1..1").trim();
                pending_location = loc_str.to_string();
                let (start, end, strand, exons) = parse_genbank_location_intervals(&pending_location);
                let idx = annotations.len() + 1;
                current_feat = Some(AnnotationFeature {
                    id: format!("feat_{}", idx),
                    feature_type: ftype.clone(),
                    symbol: ftype,
                    product: String::new(),
                    start,
                    end,
                    strand,
                    chromosome: None,
                    locus_tag: None,
                    gene_id: None,
                    protein_accession: None,
                    cytoband: None,
                    note: String::new(),
                    qualifiers: Vec::new(),
                    exons,
                    source_url: source_url.to_string(),
                });
                last_qual_idx = None;
            } else if let Some(feat) = current_feat.as_mut() {
                if let Some(qual_body) = trimmed.strip_prefix('/') {
                    if let Some((k, raw_v)) = qual_body.split_once('=') {
                        let clean_v = raw_v.trim_matches('"').to_string();
                        apply_qualifier_to_feature(feat, k.trim(), &clean_v);
                        feat.qualifiers.push((k.trim().to_string(), clean_v));
                        last_qual_idx = Some(feat.qualifiers.len() - 1);
                    } else {
                        feat.qualifiers.push((qual_body.trim().to_string(), "true".to_string()));
                        last_qual_idx = None;
                    }
                } else if let Some(q_idx) = last_qual_idx {
                    let cont = trimmed.trim_matches('"');
                    if let Some((k, v)) = feat.qualifiers.get_mut(q_idx) {
                        if *k != "translation" {
                            v.push(' ');
                        }
                        v.push_str(cont);
                        let k_clone = k.clone();
                        let v_clone = v.clone();
                        apply_qualifier_to_feature(feat, &k_clone, &v_clone);
                    }
                } else if !pending_location.is_empty() {
                    pending_location.push_str(trimmed);
                    let (start, end, strand, exons) =
                        parse_genbank_location_intervals(&pending_location);
                    feat.start = start;
                    feat.end = end;
                    feat.strand = strand;
                    feat.exons = exons;
                }
            }
        }
    }

    if let Some(prev) = current_feat.take() {
        finalize_genbank_feature(prev, &mut annotations, &mut tax_id);
    }

    if accession.is_empty() {
        accession = if locus_name.is_empty() {
            "UNKNOWN_ACC".to_string()
        } else {
            locus_name
        };
    }
    let final_len = if !sequence.is_empty() {
        sequence.len() as u64
    } else {
        declared_len
    };
    if final_len == 0 && annotations.is_empty() {
        return Err("Empty or unrecognized GenBank/GenPept flatfile.".to_string());
    }

    let actual_gate = if topology_circular && target_gate == NcbiDataType::Nucleotide && final_len >= 10_000 {
        NcbiDataType::CircularGenome
    } else {
        target_gate
    };

    let gc_percent = if actual_gate.is_amino_acid() || sequence.is_empty() {
        None
    } else {
        Some(compute_gc_percent(&sequence))
    };
    let checksum = compute_record_sha256(&accession, &sequence, annotations.len());

    Ok(VaultRecord {
        accession,
        data_type: actual_gate,
        title: if definition.is_empty() {
            format!("NCBI {} Record", actual_gate.label())
        } else {
            definition
        },
        organism,
        tax_id,
        assembly_accession: None,
        length: final_len,
        topology_circular,
        gc_percent,
        sequence,
        sequence_offset: 1,
        annotations,
        cytobands: Vec::new(),
        orthologs: Vec::new(),
        chromosomes: Vec::new(),
        source_url: source_url.to_string(),
        sha256_checksum: checksum,
        synced_at_utc: chrono::Utc::now().to_rfc3339(),
        pinned_offline: true,
    })
}

fn finalize_genbank_feature(
    prev: AnnotationFeature,
    annotations: &mut Vec<AnnotationFeature>,
    tax_id: &mut u32,
) {
    if prev.feature_type == "source" {
        for (k, v) in &prev.qualifiers {
            if k == "db_xref" {
                if let Some(rest) = v.strip_prefix("taxon:") {
                    if let Ok(tid) = rest.trim().parse::<u32>() {
                        *tax_id = tid;
                    }
                }
            }
        }
    } else {
        annotations.push(prev);
    }
}

fn apply_qualifier_to_feature(feat: &mut AnnotationFeature, key: &str, val: &str) {
    match key {
        "gene" | "region_name" | "standard_name" => {
            feat.symbol = val.to_string();
        }
        "locus_tag" => {
            feat.locus_tag = Some(val.to_string());
            if feat.symbol == feat.feature_type {
                feat.symbol = val.to_string();
            }
        }
        "product" => {
            feat.product = val.to_string();
        }
        "protein_id" => {
            feat.protein_accession = Some(val.to_string());
        }
        "map" => {
            feat.cytoband = Some(val.to_string());
        }
        "note" => {
            feat.note = val.to_string();
            if feat.product.is_empty() {
                feat.product = val.to_string();
            }
        }
        "db_xref" => {
            if let Some(gid) = val.strip_prefix("GeneID:") {
                feat.gene_id = Some(gid.to_string());
            }
        }
        _ => {}
    }
}

/// Parses a GenBank location expression (including `complement(...)` and multi-exon `join(...)`)
/// into `(overall_start, overall_end, strand, exon_intervals)`.
pub fn parse_genbank_location_intervals(loc: &str) -> (u64, u64, Strand, Vec<(u64, u64)>) {
    let strand = if loc.contains("complement(") {
        Strand::Reverse
    } else {
        Strand::Forward
    };

    let mut intervals: Vec<(u64, u64)> = Vec::new();
    for segment in loc.split(',') {
        let mut nums: Vec<u64> = Vec::new();
        let mut cur = String::new();
        for ch in segment.chars() {
            if ch.is_ascii_digit() {
                cur.push(ch);
            } else if !cur.is_empty() {
                if let Ok(n) = cur.parse::<u64>() {
                    nums.push(n);
                }
                cur.clear();
            }
        }
        if !cur.is_empty() {
            if let Ok(n) = cur.parse::<u64>() {
                nums.push(n);
            }
        }
        match nums.as_slice() {
            [] => {}
            [single] => intervals.push((*single, *single)),
            [first, .., last] => {
                let s = (*first).min(*last);
                let e = (*first).max(*last);
                intervals.push((s, e));
            }
        }
    }

    if intervals.is_empty() {
        return (1, 1, strand, Vec::new());
    }

    // If reverse-strand intervals were listed 5'->3' in descending genomic order
    // (e.g. join(complement(500..600),complement(100..200))), normalize exon order ascending.
    if strand == Strand::Reverse
        && intervals.len() > 1
        && intervals.windows(2).all(|w| w[0].0 > w[1].0)
    {
        intervals.sort_by_key(|(s, _)| *s);
    }

    let first_s = intervals[0].0;
    let last_e = intervals[intervals.len() - 1].1;
    if intervals.len() == 1 || first_s <= last_e {
        let min_s = intervals.iter().map(|(s, _)| *s).min().unwrap_or(first_s);
        let max_e = intervals.iter().map(|(_, e)| *e).max().unwrap_or(last_e);
        (min_s, max_e, strand, intervals)
    } else {
        // Origin-wrapping circular feature (e.g. join(16024..16569,1..576))
        (first_s, last_e, strand, intervals)
    }
}

pub fn parse_genbank_location(loc: &str) -> (u64, u64, Strand) {
    let (s, e, strand, _) = parse_genbank_location_intervals(loc);
    (s, e, strand)
}

pub fn parse_gff3_annotations(raw: &str, source_url: &str) -> Vec<AnnotationFeature> {
    let mut out = Vec::new();
    for (idx, line) in raw.lines().enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 9 {
            continue;
        }
        let seqid = cols[0];
        let ftype = cols[2];
        let start = cols[3].parse::<u64>().unwrap_or(1);
        let end = cols[4].parse::<u64>().unwrap_or(start);
        let strand = match cols[6] {
            "-" => Strand::Reverse,
            "+" => Strand::Forward,
            _ => Strand::Unstranded,
        };
        let mut symbol = ftype.to_string();
        let mut product = String::new();
        let mut id = format!("gff_{}", idx + 1);
        let mut locus_tag = None;
        let mut gene_id = None;
        let mut note = String::new();
        let mut qualifiers = Vec::new();

        for attr in cols[8].split(';') {
            if let Some((k, v)) = attr.split_once('=') {
                let k_trim = k.trim();
                let v_trim = v.trim().replace("%20", " ").replace("%2C", ",");
                match k_trim {
                    "ID" => id = v_trim.clone(),
                    "Name" | "gene" => symbol = v_trim.clone(),
                    "locus_tag" => locus_tag = Some(v_trim.clone()),
                    "product" | "description" => product = v_trim.clone(),
                    "Note" => note = v_trim.clone(),
                    "Dbxref" => {
                        for xref in v_trim.split(',') {
                            if let Some(gid) = xref.strip_prefix("GeneID:") {
                                gene_id = Some(gid.to_string());
                            }
                        }
                    }
                    _ => {}
                }
                qualifiers.push((k_trim.to_string(), v_trim));
            }
        }

        out.push(AnnotationFeature {
            id,
            feature_type: ftype.to_string(),
            symbol,
            product,
            start,
            end,
            strand,
            chromosome: Some(seqid.to_string()),
            locus_tag,
            gene_id,
            protein_accession: None,
            cytoband: None,
            note,
            qualifiers,
            exons: vec![(start, end)],
            source_url: source_url.to_string(),
        });
    }
    out
}

pub fn compute_gc_percent(seq: &str) -> f32 {
    let mut gc = 0usize;
    let mut total = 0usize;
    for b in seq.bytes() {
        match b.to_ascii_uppercase() {
            b'G' | b'C' => {
                gc += 1;
                total += 1;
            }
            b'A' | b'T' | b'U' => {
                total += 1;
            }
            _ => {}
        }
    }
    if total == 0 {
        0.0
    } else {
        (gc as f32 * 100.0) / (total as f32)
    }
}

pub fn compute_gc_skew_windows(seq: &str, num_bins: usize) -> Vec<(f32, f32)> {
    let bytes = seq.as_bytes();
    if bytes.is_empty() || num_bins == 0 {
        return Vec::new();
    }
    let bin_size = (bytes.len() / num_bins).max(1);
    let mut bins = Vec::with_capacity(num_bins);
    for i in 0..num_bins {
        let s = (i * bin_size).min(bytes.len());
        let e = if i + 1 == num_bins {
            bytes.len()
        } else {
            ((i + 1) * bin_size).min(bytes.len())
        };
        if s >= e {
            bins.push((0.0, 0.0));
            continue;
        }
        let mut g = 0f32;
        let mut c = 0f32;
        let mut at = 0f32;
        for &b in &bytes[s..e] {
            match b.to_ascii_uppercase() {
                b'G' => g += 1.0,
                b'C' => c += 1.0,
                b'A' | b'T' | b'U' => at += 1.0,
                _ => {}
            }
        }
        let tot = g + c + at;
        let gc_pct = if tot > 0.0 { ((g + c) * 100.0) / tot } else { 0.0 };
        let skew = if (g + c) > 0.0 { (g - c) / (g + c) } else { 0.0 };
        bins.push((gc_pct, skew));
    }
    bins
}

pub fn compute_kyte_doolittle_profile(protein_seq: &str, window: usize) -> Vec<f32> {
    let raw: Vec<f32> = protein_seq
        .bytes()
        .map(|aa| match aa.to_ascii_uppercase() {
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
        })
        .collect();

    if raw.is_empty() {
        return Vec::new();
    }
    let half = (window.max(1)) / 2;
    let mut smoothed = Vec::with_capacity(raw.len());
    for i in 0..raw.len() {
        let s = i.saturating_sub(half);
        let e = (i + half + 1).min(raw.len());
        let sum: f32 = raw[s..e].iter().sum();
        smoothed.push(sum / ((e - s) as f32));
    }
    smoothed
}

/// NCBI translation table selector for 3-frame reading-frame translation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum GeneticCode {
    /// NCBI Translation Table 1 (Standard Nuclear Code)
    Standard,
    /// NCBI Translation Table 2 (Vertebrate Mitochondrial Code: ATA=M, TGA=W, AGA/AGG=*)
    VertebrateMitochondrial,
}

impl GeneticCode {
    pub fn ncbi_table_id(&self) -> u8 {
        match self {
            GeneticCode::Standard => 1,
            GeneticCode::VertebrateMitochondrial => 2,
        }
    }

    pub fn label(&self) -> &'static str {
        match self {
            GeneticCode::Standard => "Standard (Table 1)",
            GeneticCode::VertebrateMitochondrial => "Vert. Mito (Table 2)",
        }
    }
}

pub fn translate_dna_frame(dna: &str, frame_offset: usize) -> String {
    translate_dna_frame_with_table(dna, frame_offset, GeneticCode::Standard)
}

pub fn translate_dna_frame_with_table(
    dna: &str,
    frame_offset: usize,
    code: GeneticCode,
) -> String {
    let clean: Vec<u8> = dna
        .bytes()
        .filter(|b| b.is_ascii_alphabetic())
        .map(|b| {
            let u = b.to_ascii_uppercase();
            if u == b'U' { b'T' } else { u }
        })
        .collect();

    if frame_offset >= clean.len() {
        return String::new();
    }
    let mut aa = String::with_capacity((clean.len() - frame_offset) / 3);
    let mut idx = frame_offset;
    while idx + 3 <= clean.len() {
        let residue = match &clean[idx..idx + 3] {
            b"TTT" | b"TTC" => 'F',
            b"TTA" | b"TTG" | b"CTT" | b"CTC" | b"CTA" | b"CTG" => 'L',
            b"ATT" | b"ATC" => 'I',
            b"ATA" => match code {
                GeneticCode::Standard => 'I',
                GeneticCode::VertebrateMitochondrial => 'M',
            },
            b"ATG" => 'M',
            b"GTT" | b"GTC" | b"GTA" | b"GTG" => 'V',
            b"TCT" | b"TCC" | b"TCA" | b"TCG" | b"AGT" | b"AGC" => 'S',
            b"CCT" | b"CCC" | b"CCA" | b"CCG" => 'P',
            b"ACT" | b"ACC" | b"ACA" | b"ACG" => 'T',
            b"GCT" | b"GCC" | b"GCA" | b"GCG" => 'A',
            b"TAT" | b"TAC" => 'Y',
            b"TAA" | b"TAG" => '*',
            b"TGA" => match code {
                GeneticCode::Standard => '*',
                GeneticCode::VertebrateMitochondrial => 'W',
            },
            b"CAT" | b"CAC" => 'H',
            b"CAA" | b"CAG" => 'Q',
            b"AAT" | b"AAC" => 'N',
            b"AAA" | b"AAG" => 'K',
            b"GAT" | b"GAC" => 'D',
            b"GAA" | b"GAG" => 'E',
            b"TGT" | b"TGC" => 'C',
            b"TGG" => 'W',
            b"CGT" | b"CGC" | b"CGA" | b"CGG" => 'R',
            b"AGA" | b"AGG" => match code {
                GeneticCode::Standard => 'R',
                GeneticCode::VertebrateMitochondrial => '*',
            },
            b"GGT" | b"GGC" | b"GGA" | b"GGG" => 'G',
            _ => 'X',
        };
        aa.push(residue);
        idx += 3;
    }
    aa
}
