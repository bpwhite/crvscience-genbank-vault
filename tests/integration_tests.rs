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

use ncbi_genome_vault::exporter::{
    export_region, wrap_fasta_sequence, MultiFastaAlphabetFilter, MultiFastaHeaderStyle,
    MultiFastaOptions,
};
use ncbi_genome_vault::icon::app_egui_icon;
use ncbi_genome_vault::models::{ExportFormat, NcbiDataType, ParsedAccessionEntry, Strand};
use ncbi_genome_vault::ncbi_client::NcbiHarvester;
use ncbi_genome_vault::parsers::{
    parse_accession_list, parse_genbank_flatfile, parse_gff3_annotations, translate_dna_frame,
};
use ncbi_genome_vault::query_router::{route_search_query, validate_record_against_gate};
use ncbi_genome_vault::seed_catalog::{build_verified_seed_catalog, build_verified_seed_sets};
use ncbi_genome_vault::vault_sqlite::SqliteGenomeVault;

#[test]
fn test_natural_language_5_gate_routing() {
    let r1 = route_search_query("primates chromosome 1 human orthologs", None);
    assert_eq!(r1.effective_gate, NcbiDataType::LinearChromosome);
    assert!(r1.include_orthologs);
    assert_eq!(r1.detected_chromosome.as_deref(), Some("1"));

    let r2 = route_search_query("archaea genomes", None);
    assert_eq!(r2.effective_gate, NcbiDataType::CircularGenome);

    let r3 = route_search_query("human genome map", None);
    assert_eq!(r3.effective_gate, NcbiDataType::LinearGenome);

    let r4 = route_search_query("homo sapiens COX1", None);
    assert_eq!(r4.effective_gate, NcbiDataType::Nucleotide);

    let r5 = route_search_query("NP_000537.3 p53 protein", None);
    assert_eq!(r5.effective_gate, NcbiDataType::Protein);
}

#[test]
fn test_accession_list_upload_parser_and_deduplication() {
    let raw_list = "\
# Batch accession list upload
accession,description
NC_012920.1,Human mitogenome
YP_003024028.1; NM_000546.6
>ref|NP_000537.3| p53
GCF_000001405.40
NC_000001.11
YP_003024028.1
";
    let entries = parse_accession_list(raw_list, None);
    // "description", "Human", "mitogenome", "p53" have no digits or are header words, and duplicate YP_003024028.1 is deduplicated!
    let accs: Vec<&str> = entries.iter().map(|e| e.accession.as_str()).collect();
    assert_eq!(
        accs,
        vec![
            "NC_012920.1",
            "YP_003024028.1",
            "NM_000546.6",
            "NP_000537.3",
            "GCF_000001405.40",
            "NC_000001.11"
        ]
    );
    assert_eq!(entries[0].inferred_gate, NcbiDataType::CircularGenome);
    assert_eq!(entries[1].inferred_gate, NcbiDataType::Protein);
    assert_eq!(entries[2].inferred_gate, NcbiDataType::Nucleotide);
    assert_eq!(entries[4].inferred_gate, NcbiDataType::LinearGenome);
    assert_eq!(entries[5].inferred_gate, NcbiDataType::LinearChromosome);
}

#[test]
fn test_search_select_all_download_to_set_homo_sapiens_cox1() {
    let vault = SqliteGenomeVault::open_in_memory().expect("in-memory SQLite WAL");
    let catalog = build_verified_seed_catalog();
    let seed_sets = build_verified_seed_sets();
    vault
        .ensure_baseline_seeded(&catalog, &seed_sets)
        .expect("seed");

    for gate in NcbiDataType::ALL {
        let recs = vault.list_records(Some(gate)).expect("list by gate");
        assert!(!recs.is_empty(), "Missing seeded record for gate {:?}", gate);
        for rec in recs {
            validate_record_against_gate(&rec, gate).expect("gate invariant");
        }
    }

    // Search "homo sapiens COX1" -> Select All -> Download to Set "Homo sapiens COX1 Batch"
    let cox1_hits = vault
        .search_offline("homo sapiens COX1", None)
        .expect("cox1 search");
    assert!(cox1_hits.len() >= 2);

    let selected: Vec<ParsedAccessionEntry> = cox1_hits
        .iter()
        .map(|r| ParsedAccessionEntry {
            accession: r.accession.clone(),
            inferred_gate: r.data_type,
            label_hint: Some(r.title.clone()),
        })
        .collect();

    let mut harvester = NcbiHarvester::new(None);
    let (saved_set, ok_n, queued_n) = vault
        .download_entries_to_set(
            &selected,
            "Homo sapiens COX1 Batch",
            "homo sapiens COX1",
            true,
            &mut harvester,
        )
        .expect("download to set");
    assert_eq!(ok_n, selected.len());
    assert_eq!(queued_n, 0);
    assert_eq!(saved_set.name, "Homo sapiens COX1 Batch");

    let multi_fasta = vault
        .export_set_multifasta("Homo sapiens COX1 Batch")
        .expect("export set multifasta");
    assert!(multi_fasta.contains("[Set=Homo sapiens COX1 Batch]"));
    assert!(multi_fasta.contains("NC_012920.1_COX1"));
}

#[test]
fn test_circular_origin_wrap_and_reverse_complement_export() {
    let catalog = build_verified_seed_catalog();
    let mt = catalog
        .iter()
        .find(|r| r.accession == "NC_012920.1")
        .expect("mitogenome");

    let wrapped = export_region(mt, None, 16_550, 20, Strand::Forward, ExportFormat::Fasta)
        .expect("origin wrap export");
    assert!(wrapped.header.contains("NC_012920.1:16550-20(+)"));
    let body_bases: String = wrapped
        .payload
        .lines()
        .skip(1)
        .collect::<Vec<_>>()
        .join("");
    assert_eq!(body_bases.len(), 40);

    let tp53 = catalog
        .iter()
        .find(|r| r.accession == "NM_000546.6")
        .expect("TP53");
    let fwd = export_region(tp53, None, 1, 12, Strand::Forward, ExportFormat::Fasta).unwrap();
    let rev = export_region(tp53, None, 1, 12, Strand::Reverse, ExportFormat::Fasta).unwrap();
    assert_ne!(fwd.payload, rev.payload);
    assert_eq!(translate_dna_frame("ATGGAGGAGCCG", 0), "MEEP");
}

#[test]
fn test_genbank_and_gff3_parsers() {
    let sample_gb = "\
LOCUS       MJ_MINI                  18 bp    DNA     circular BCT 22-NOV-2026
DEFINITION  Methanocaldococcus mini replicon.
ACCESSION   NC_999999
VERSION     NC_999999.1
  ORGANISM  Methanocaldococcus jannaschii
FEATURES             Location/Qualifiers
     CDS             1..18
                     /gene=\"fsr\"
                     /product=\"sulfite reductase\"
ORIGIN
        1 atgaaattaa tagtttaa
//
";
    let rec = parse_genbank_flatfile(
        sample_gb,
        NcbiDataType::CircularGenome,
        "https://www.ncbi.nlm.nih.gov/nuccore/NC_999999.1",
    )
    .expect("parse gb");
    assert_eq!(rec.accession, "NC_999999.1");
    assert!(rec.topology_circular);
    assert_eq!(rec.length, 18);
    assert_eq!(rec.annotations[0].symbol, "fsr");

    let gff = "NC_000909.1\tRefSeq\tCDS\t805200\t807062\t.\t+\t0\tID=cds1;Name=fsr;product=sulfite%20reductase\n";
    let gff_feats = parse_gff3_annotations(gff, "https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000091665");
    assert_eq!(gff_feats.len(), 1);
    assert_eq!(gff_feats[0].symbol, "fsr");
    assert_eq!(gff_feats[0].product, "sulfite reductase");
}

#[test]
fn test_set_multifasta_report_filters_headers_and_wrapping() {
    let vault = SqliteGenomeVault::open_in_memory().expect("in-memory SQLite WAL");
    let catalog = build_verified_seed_catalog();
    let seed_sets = build_verified_seed_sets();
    vault
        .ensure_baseline_seeded(&catalog, &seed_sets)
        .expect("seed");

    let default_report = vault
        .build_set_multifasta_report("Homo sapiens COX1", &MultiFastaOptions::default())
        .expect("default multifasta report");
    assert_eq!(default_report.total_records_in_set, 3);
    assert_eq!(default_report.entries.len(), 3);
    assert_eq!(default_report.nucleotide_count, 2);
    assert_eq!(default_report.protein_count, 1);
    assert!(default_report.mean_gc_percent.is_some());

    let legacy_fasta = vault
        .export_set_multifasta("Homo sapiens COX1")
        .expect("legacy export");
    assert_eq!(default_report.combined_fasta, legacy_fasta);

    let nuc_opts = MultiFastaOptions {
        wrap_width: 60,
        header_style: MultiFastaHeaderStyle::AccessionOnly,
        alphabet_filter: MultiFastaAlphabetFilter::NucleotideOnly,
        ..Default::default()
    };
    let nuc_report = vault
        .build_set_multifasta_report("Homo sapiens COX1", &nuc_opts)
        .expect("nucleotide filtered report");
    assert_eq!(nuc_report.entries.len(), 2);
    assert!(nuc_report.mean_gc_percent.is_some());
    assert_eq!(nuc_report.entries[0].header_line, ">NC_012920.1_COX1");
    for line in nuc_report.entries[0].wrapped_sequence.lines() {
        assert!(line.len() <= 60, "Wrapped FASTA line exceeded 60 chars: {}", line.len());
    }

    let prot_opts = MultiFastaOptions {
        wrap_width: 0,
        header_style: MultiFastaHeaderStyle::Compact,
        alphabet_filter: MultiFastaAlphabetFilter::ProteinOnly,
        search_filter: "YP_003024028".to_string(),
        uppercase: true,
    };
    let prot_report = vault
        .build_set_multifasta_report("Homo sapiens COX1", &prot_opts)
        .expect("protein filtered report");
    assert_eq!(prot_report.entries.len(), 1);
    assert_eq!(prot_report.entries[0].accession, "YP_003024028.1");
    assert!(prot_report.entries[0].header_line.contains("| Homo sapiens | Protein |"));
    assert_eq!(prot_report.entries[0].wrapped_sequence.lines().count(), 1);
}

#[test]
fn test_icon_and_multifasta_wrap_edge_cases() {
    let icon = app_egui_icon();
    assert_eq!(icon.width, 64);
    assert_eq!(icon.height, 64);
    assert_eq!(icon.rgba.len(), 64 * 64 * 4);

    assert_eq!(wrap_fasta_sequence("", 70), "NNNNNNNNNN");
    assert_eq!(wrap_fasta_sequence("ACGTACGTACGT", 0), "ACGTACGTACGT");

    let seq_120 = "ACGT".repeat(30);
    let wrapped_60 = wrap_fasta_sequence(&seq_120, 60);
    let lines: Vec<&str> = wrapped_60.lines().collect();
    assert_eq!(lines.len(), 2);
    assert_eq!(lines[0].len(), 60);
    assert_eq!(lines[1].len(), 60);
}
