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

use serde::{Deserialize, Serialize};
use std::fmt;

/// The 5 strictly gated NCBI biological data modalities supported by GenBankVault.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NcbiDataType {
    /// Linear or sub-genomic nucleotide transcripts, cDNAs, barcodes (e.g. COX1), amplicons, or contigs (`nuccore`).
    Nucleotide,
    /// Amino-acid sequences, conserved domains (CDD), and structural features (`protein`).
    Protein,
    /// Complete circular archaeal, bacterial, plasmid, or mitochondrial genomes (`circular_genome`).
    CircularGenome,
    /// Single linear chromosome map with cytogenetic bands & cross-species ortholog synteny (`linear_chromosome`).
    LinearChromosome,
    /// Whole-genome karyotype map of all chromosomes in an assembly (`linear_genome`).
    LinearGenome,
}

impl NcbiDataType {
    pub const ALL: [NcbiDataType; 5] = [
        NcbiDataType::Nucleotide,
        NcbiDataType::Protein,
        NcbiDataType::CircularGenome,
        NcbiDataType::LinearChromosome,
        NcbiDataType::LinearGenome,
    ];

    pub fn label(&self) -> &'static str {
        match self {
            NcbiDataType::Nucleotide => "Nucleotide",
            NcbiDataType::Protein => "Protein",
            NcbiDataType::CircularGenome => "Circular Genome",
            NcbiDataType::LinearChromosome => "Linear Chromosome",
            NcbiDataType::LinearGenome => "Linear Genome",
        }
    }

    pub fn viewer_name(&self) -> &'static str {
        match self {
            NcbiDataType::Nucleotide => "Linear Nucleotide & 3-Frame Track",
            NcbiDataType::Protein => "Protein Domain & Hydropathy Architecture",
            NcbiDataType::CircularGenome => "Concentric Circular Genome & GC-Skew Ring",
            NcbiDataType::LinearChromosome => "Chromosome Ideogram & Ortholog Synteny Map",
            NcbiDataType::LinearGenome => "Whole-Genome Multi-Chromosome Karyotype Map",
        }
    }

    pub fn primary_ncbi_db(&self) -> &'static str {
        match self {
            NcbiDataType::Nucleotide => "nuccore",
            NcbiDataType::Protein => "protein",
            NcbiDataType::CircularGenome => "datasets_genome+nuccore",
            NcbiDataType::LinearChromosome => "datasets_genome+gene_orthologs",
            NcbiDataType::LinearGenome => "datasets_genome",
        }
    }

    pub fn is_amino_acid(&self) -> bool {
        matches!(self, NcbiDataType::Protein)
    }

    pub fn is_circular(&self) -> bool {
        matches!(self, NcbiDataType::CircularGenome)
    }
}

impl fmt::Display for NcbiDataType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.label())
    }
}

/// Strand orientation for nucleic acid features and sequence exports.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Strand {
    Forward,
    Reverse,
    Unstranded,
}

impl Strand {
    pub fn symbol(&self) -> &'static str {
        match self {
            Strand::Forward => "+",
            Strand::Reverse => "-",
            Strand::Unstranded => ".",
        }
    }
}

/// A biological annotation feature (CDS, gene, exon, UTR, rRNA, tRNA, oriC, protein domain, hotspot).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AnnotationFeature {
    pub id: String,
    pub feature_type: String,
    pub symbol: String,
    pub product: String,
    pub start: u64,
    pub end: u64,
    pub strand: Strand,
    pub chromosome: Option<String>,
    pub locus_tag: Option<String>,
    pub gene_id: Option<String>,
    pub protein_accession: Option<String>,
    pub cytoband: Option<String>,
    pub note: String,
    pub qualifiers: Vec<(String, String)>,
    #[serde(default)]
    pub exons: Vec<(u64, u64)>,
    pub source_url: String,
}

/// Cytogenetic band for `LinearChromosome` ideogram rendering.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CytoBand {
    pub name: String,
    pub start: u64,
    pub end: u64,
    pub stain: String,
}

/// Cross-species ortholog / synteny block for `LinearChromosome` comparative view.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OrthologSyntenyLink {
    pub gene_symbol: String,
    pub human_gene_id: String,
    pub query_start: u64,
    pub query_end: u64,
    pub target_organism: String,
    pub target_assembly: String,
    pub target_chromosome: String,
    pub target_accession: String,
    pub target_start: u64,
    pub target_end: u64,
    pub identity_pct: f32,
    pub inverted: bool,
    pub evolutionary_note: String,
    pub source_url: String,
}

/// Single chromosome entry inside a `LinearGenome` karyotype map.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ChromosomeSummary {
    pub name: String,
    pub refseq_accession: String,
    pub genbank_accession: String,
    pub length_bp: u64,
    pub centromere_bp: Option<u64>,
    pub gc_percent: f32,
    pub gene_count: Option<u32>,
    pub is_circular: bool,
}

/// Complete, gated biological record persisted in the offline SQLite WAL vault and synchronized with Canvas JSON bundles.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VaultRecord {
    pub accession: String,
    pub data_type: NcbiDataType,
    pub title: String,
    pub organism: String,
    pub tax_id: u32,
    pub assembly_accession: Option<String>,
    pub length: u64,
    pub topology_circular: bool,
    pub gc_percent: Option<f32>,
    pub sequence: String,
    pub sequence_offset: u64,
    pub annotations: Vec<AnnotationFeature>,
    pub cytobands: Vec<CytoBand>,
    pub orthologs: Vec<OrthologSyntenyLink>,
    pub chromosomes: Vec<ChromosomeSummary>,
    pub source_url: String,
    pub sha256_checksum: String,
    pub synced_at_utc: String,
    pub pinned_offline: bool,
}

/// Named collection ("Set") organizing multiple downloaded NCBI accessions from batch searches
/// (e.g., `"Homo sapiens COX1"`) or uploaded accession lists.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RecordSet {
    pub id: String,
    pub name: String,
    pub query_origin: String,
    pub member_accessions: Vec<String>,
    pub created_at_utc: String,
    pub updated_at_utc: String,
}

/// Parsed item from a user-uploaded NCBI accession list (`.txt`, `.csv`, `.tsv`, or pasted text).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ParsedAccessionEntry {
    pub accession: String,
    pub inferred_gate: NcbiDataType,
    pub label_hint: Option<String>,
}

/// Queued offline search or accession download job for deferred execution when connectivity resumes.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SyncQueueJob {
    pub id: i64,
    pub query_or_accession: String,
    pub gated_type: NcbiDataType,
    #[serde(default)]
    pub target_set: Option<String>,
    pub status: String,
    pub queued_at_utc: String,
    pub last_error: Option<String>,
}

/// Export format for genomic or protein sub-regions.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ExportFormat {
    Fasta,
    GenBankSlice,
    Gff3,
}

impl ExportFormat {
    pub fn extension(&self) -> &'static str {
        match self {
            ExportFormat::Fasta => "fasta",
            ExportFormat::GenBankSlice => "gbk",
            ExportFormat::Gff3 => "gff3",
        }
    }
}

/// Saved sequence slice exported from an interactive genome/protein region.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ExportedRegionSlice {
    pub parent_accession: String,
    pub chromosome: Option<String>,
    pub data_type: NcbiDataType,
    pub start: u64,
    pub end: u64,
    pub strand: Strand,
    pub format: ExportFormat,
    pub header: String,
    pub payload: String,
    pub created_at_utc: String,
}

/// Portable JSON workspace bundle shared seamlessly between the native Rust SQLite vault and the HTML5 Canvas preview.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OfflineVaultBundle {
    pub schema_version: String,
    pub exported_at_utc: String,
    pub active_gate: NcbiDataType,
    pub active_accession: Option<String>,
    #[serde(default)]
    pub active_set_name: Option<String>,
    pub records: Vec<VaultRecord>,
    #[serde(default)]
    pub sets: Vec<RecordSet>,
    pub saved_slices: Vec<ExportedRegionSlice>,
    pub pending_sync_jobs: Vec<SyncQueueJob>,
}
