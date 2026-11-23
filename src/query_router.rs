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

use crate::models::{NcbiDataType, VaultRecord};
use serde::{Deserialize, Serialize};

/// Structured interpretation of a natural-language user search query before hitting NCBI E-utilities / Datasets v2.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RoutedNcbiQuery {
    pub raw_query: String,
    pub inferred_gate: NcbiDataType,
    pub effective_gate: NcbiDataType,
    pub gate_overridden_by_user: bool,
    pub detected_taxon: Option<String>,
    pub detected_chromosome: Option<String>,
    pub include_orthologs: bool,
    pub esearch_db: String,
    pub esearch_term: String,
    pub datasets_v2_endpoint: Option<String>,
    pub explanation: String,
}

/// Classifies natural-language biological queries (such as `"primates chromosome 1 human orthologs"`,
/// `"archaea genomes"`, `"human genome map"`) into the 5 gated NCBI data types and constructs
/// exact NCBI E-utilities + Datasets v2 query strings.
pub fn route_search_query(raw_query: &str, locked_gate: Option<NcbiDataType>) -> RoutedNcbiQuery {
    let q_trim = raw_query.trim();
    let q_low = q_trim.to_lowercase();

    let include_orthologs = q_low.contains("ortholog")
        || q_low.contains("synteny")
        || q_low.contains("homolog")
        || q_low.contains("comparative");

    let detected_chromosome = extract_chromosome_token(&q_low);
    let detected_taxon = extract_taxon_hint(&q_low);

    // Infer the most appropriate 5-type gate from accession prefixes and biological keywords.
    let inferred_gate = infer_gate_from_text(q_trim, &q_low, detected_chromosome.is_some(), include_orthologs);
    let effective_gate = locked_gate.unwrap_or(inferred_gate);
    let gate_overridden_by_user = locked_gate.is_some() && locked_gate != Some(inferred_gate);

    let (esearch_db, esearch_term, datasets_v2_endpoint, explanation) =
        build_gated_ncbi_endpoints(q_trim, effective_gate, detected_taxon.as_deref(), detected_chromosome.as_deref(), include_orthologs);

    RoutedNcbiQuery {
        raw_query: q_trim.to_string(),
        inferred_gate,
        effective_gate,
        gate_overridden_by_user,
        detected_taxon,
        detected_chromosome,
        include_orthologs,
        esearch_db,
        esearch_term,
        datasets_v2_endpoint,
        explanation,
    }
}

fn infer_gate_from_text(
    raw: &str,
    low: &str,
    has_chr: bool,
    has_orthologs: bool,
) -> NcbiDataType {
    let upper = raw.to_ascii_uppercase();
    if upper.starts_with("NP_")
        || upper.starts_with("XP_")
        || upper.starts_with("WP_")
        || upper.starts_with("YP_")
        || low.contains("protein")
        || low.contains("peptide")
        || low.contains("amino acid")
        || low.contains("domain")
        || low.contains("p53 ")
        || low == "p53"
    {
        return NcbiDataType::Protein;
    }

    if upper.starts_with("NM_") || upper.starts_with("NR_") || upper.starts_with("XM_") {
        return NcbiDataType::Nucleotide;
    }

    if has_chr || has_orthologs {
        return NcbiDataType::LinearChromosome;
    }

    if low.contains("archaea")
        || low.contains("bacteria")
        || low.contains("plasmid")
        || low.contains("mitochondr")
        || low.contains("chloroplast")
        || low.contains("circular")
        || low.contains("haloferax")
        || low.contains("methanocaldococcus")
        || low.contains("pyrococcus")
        || low.contains("sulfolobus")
    {
        return NcbiDataType::CircularGenome;
    }

    if upper.starts_with("GCF_")
        || upper.starts_with("GCA_")
        || low.contains("genome map")
        || low.contains("karyotype")
        || low.contains("genomes")
        || low.contains("genome")
        || low.contains("chromosomes")
    {
        return NcbiDataType::LinearGenome;
    }

    NcbiDataType::Nucleotide
}

fn extract_chromosome_token(low: &str) -> Option<String> {
    let tokens: Vec<&str> = low
        .split(|c: char| !c.is_alphanumeric() && c != '_')
        .filter(|s| !s.is_empty())
        .collect();

    for i in 0..tokens.len() {
        if (tokens[i] == "chromosome" || tokens[i] == "chr") && i + 1 < tokens.len() {
            let candidate = tokens[i + 1].to_ascii_uppercase();
            if candidate.chars().all(|c| c.is_ascii_digit())
                || matches!(candidate.as_str(), "X" | "Y" | "MT" | "M" | "I" | "II" | "III" | "IV" | "V")
            {
                return Some(candidate);
            }
        } else if let Some(rest) = tokens[i].strip_prefix("chr") {
            if !rest.is_empty()
                && (rest.chars().all(|c| c.is_ascii_digit())
                    || matches!(rest, "x" | "y" | "mt" | "m"))
            {
                return Some(rest.to_ascii_uppercase());
            }
        }
    }
    None
}

fn extract_taxon_hint(low: &str) -> Option<String> {
    let known = [
        ("primates", "Primates"),
        ("primate", "Primates"),
        ("human", "Homo sapiens"),
        ("homo sapiens", "Homo sapiens"),
        ("chimpanzee", "Pan troglodytes"),
        ("pan troglodytes", "Pan troglodytes"),
        ("macaque", "Macaca mulatta"),
        ("archaea", "Archaea"),
        ("archaeal", "Archaea"),
        ("methanocaldococcus", "Methanocaldococcus jannaschii"),
        ("haloferax", "Haloferax volcanii"),
        ("yeast", "Saccharomyces cerevisiae"),
        ("saccharomyces", "Saccharomyces cerevisiae"),
        ("bacteria", "Bacteria"),
    ];
    // If both "primates" and "human" appear (e.g. "primates chromosome 1 human orthologs"),
    // preserve "Primates" as the comparative clade while anchoring reference to Homo sapiens.
    if low.contains("primates") && low.contains("human") {
        return Some("Primates (Homo sapiens reference)".to_string());
    }
    for (needle, canonical) in known {
        if low.contains(needle) {
            return Some(canonical.to_string());
        }
    }
    None
}

fn build_gated_ncbi_endpoints(
    raw_query: &str,
    gate: NcbiDataType,
    taxon: Option<&str>,
    chromosome: Option<&str>,
    include_orthologs: bool,
) -> (String, String, Option<String>, String) {
    match gate {
        NcbiDataType::Nucleotide => {
            let term = format!(
                "(({}) AND biomol_mrna[PROP]) OR (({}) AND linear[Topology] NOT \"complete genome\"[Title])",
                raw_query, raw_query
            );
            (
                "nuccore".to_string(),
                term,
                None,
                "Gated to NCBI Nucleotide (nuccore): linear mRNA, cDNA, and sub-genomic sequence loci.".to_string(),
            )
        }
        NcbiDataType::Protein => {
            let term = format!("({}) AND refseq[Filter]", raw_query);
            (
                "protein".to_string(),
                term,
                None,
                "Gated to NCBI Protein (RefSeq GenPept + CDD domain features).".to_string(),
            )
        }
        NcbiDataType::CircularGenome => {
            let taxon_clause = taxon
                .map(|t| {
                    let clean = t.split('(').next().unwrap_or(t).trim();
                    format!("\"{}\"[Organism]", clean)
                })
                .unwrap_or_else(|| format!("({})", raw_query));
            let term = format!(
                "{} AND circular[Topology] AND (\"complete genome\"[Title] OR mitochondrion[Filter] OR plasmid[Filter]) AND refseq[Filter]",
                taxon_clause
            );
            let ds_taxon = taxon
                .map(|t| t.split('(').next().unwrap_or(t).trim())
                .unwrap_or("Archaea");
            let endpoint = format!(
                "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{}/dataset_report?filters.assembly_level=complete_genome&filters.assembly_source=refseq",
                url_encode_component(ds_taxon)
            );
            (
                "nuccore".to_string(),
                term,
                Some(endpoint),
                "Gated to Circular Genome: complete circular chromosomes, archaeal/bacterial replicons, plasmids & organelles.".to_string(),
            )
        }
        NcbiDataType::LinearChromosome => {
            let chr = chromosome.unwrap_or("1");
            let org = if raw_query.to_lowercase().contains("human") || taxon.is_none() {
                "Homo sapiens"
            } else {
                taxon.unwrap_or("Homo sapiens").split('(').next().unwrap_or("Homo sapiens").trim()
            };
            let term = format!(
                "\"{}\"[Organism] AND \"chromosome {}\"[Title] AND linear[Topology] AND refseq[Filter]",
                org, chr
            );
            let endpoint = if include_orthologs {
                Some(format!(
                    "https://api.ncbi.nlm.nih.gov/datasets/v2/gene/taxon/{}/dataset_report?chromosomes={}",
                    url_encode_component(org),
                    url_encode_component(chr)
                ))
            } else {
                Some(format!(
                    "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{}/dataset_report?filters.assembly_level=chromosome",
                    url_encode_component(org)
                ))
            };
            let expl = if include_orthologs {
                format!(
                    "Gated to Linear Chromosome Map (Chr {}) + NCBI Datasets v2 Ortholog Synteny across {}.",
                    chr,
                    taxon.unwrap_or("comparative taxa")
                )
            } else {
                format!("Gated to Linear Chromosome Map (Chr {}).", chr)
            };
            ("nuccore".to_string(), term, endpoint, expl)
        }
        NcbiDataType::LinearGenome => {
            let org = taxon
                .map(|t| t.split('(').next().unwrap_or(t).trim())
                .unwrap_or(raw_query);
            let term = format!(
                "(\"{}\"[Organism] OR ({})) AND (\"reference genome\"[Filter] OR \"chromosome\"[Assembly Level])",
                org, raw_query
            );
            let endpoint = format!(
                "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{}/dataset_report?filters.reference_only=true",
                url_encode_component(org)
            );
            (
                "assembly".to_string(),
                term,
                Some(endpoint),
                "Gated to Linear Genome (Multi-Chromosome Karyotype Map via NCBI Datasets v2 Genome Reports).".to_string(),
            )
        }
    }
}

/// Validates that a candidate `VaultRecord` satisfies the structural invariants of a target `NcbiDataType` gate.
pub fn validate_record_against_gate(record: &VaultRecord, gate: NcbiDataType) -> Result<(), String> {
    if record.data_type != gate {
        return Err(format!(
            "Gate mismatch: record {} has type '{}', expected gate '{}'.",
            record.accession,
            record.data_type.label(),
            gate.label()
        ));
    }
    match gate {
        NcbiDataType::CircularGenome => {
            if !record.topology_circular {
                return Err(format!(
                    "Record {} failed Circular Genome gate: topology is linear.",
                    record.accession
                ));
            }
        }
        NcbiDataType::Protein => {
            if record.topology_circular {
                return Err(format!(
                    "Record {} failed Protein gate: proteins cannot have circular DNA topology.",
                    record.accession
                ));
            }
        }
        NcbiDataType::LinearGenome => {
            if record.chromosomes.is_empty() {
                return Err(format!(
                    "Record {} failed Linear Genome gate: karyotype chromosome map requires >= 1 chromosome summary.",
                    record.accession
                ));
            }
        }
        NcbiDataType::LinearChromosome | NcbiDataType::Nucleotide => {
            if record.topology_circular {
                return Err(format!(
                    "Record {} failed {} gate: expected linear topology.",
                    record.accession,
                    gate.label()
                ));
            }
        }
    }
    Ok(())
}

pub fn url_encode_component(input: &str) -> String {
    let mut out = String::with_capacity(input.len() + 8);
    for b in input.bytes() {
        match b {
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'-' | b'_' | b'.' | b'~' => {
                out.push(b as char);
            }
            b' ' => out.push_str("%20"),
            _ => out.push_str(&format!("%{:02X}", b)),
        }
    }
    out
}
