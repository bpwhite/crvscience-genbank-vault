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
    build_multifasta_report, compute_set_genomic_summary, compute_set_kmer_audit, export_region,
    format_set_kmer_audit_csv, format_set_kmer_audit_json, format_set_summary_csv,
    format_set_summary_json, infer_record_codon_table, scan_six_frame_orfs, wrap_fasta_sequence,
    MultiFastaAlphabetFilter, MultiFastaHeaderStyle, MultiFastaOptions,
};
use ncbi_genome_vault::gui::GenomeVaultApp;
use ncbi_genome_vault::icon::app_egui_icon;
use ncbi_genome_vault::models::{
    AnnotationFeature, ExportFormat, NcbiDataType, ParsedAccessionEntry, Strand, VaultRecord,
};
use ncbi_genome_vault::ncbi_client::{clamp_chromosome_fetch_window, NcbiHarvester};
use ncbi_genome_vault::parsers::{
    infer_gate_for_accession, parse_accession_list, parse_genbank_flatfile,
    parse_gff3_annotations, translate_dna_frame, translate_dna_frame_with_table, GeneticCode,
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

#[test]
fn test_vertebrate_mitochondrial_translation_and_multiline_genbank() {
    assert_eq!(
        translate_dna_frame_with_table("ATGATATGATAA", 0, GeneticCode::VertebrateMitochondrial),
        "MMW*"
    );
    assert_eq!(
        translate_dna_frame_with_table("AGAAGG", 0, GeneticCode::VertebrateMitochondrial),
        "**"
    );
    assert_eq!(
        translate_dna_frame_with_table("ATGATATGATAA", 0, GeneticCode::Standard),
        "MI**"
    );

    assert_eq!(
        infer_gate_for_accession("NZ_CP012345.1"),
        NcbiDataType::CircularGenome
    );
    assert_eq!(
        infer_gate_for_accession("CP009876.1"),
        NcbiDataType::CircularGenome
    );

    let gb = "\
LOCUS       NZ_CP012345               42 bp    DNA     circular BCT 22-NOV-2026
DEFINITION  Homo sapiens synthetic multi-line test locus,
            complete mitochondrial-style replicon.
ACCESSION   NZ_CP012345
VERSION     NZ_CP012345.1
SOURCE      Homo sapiens
  ORGANISM  Homo sapiens
FEATURES             Location/Qualifiers
     CDS             join(5..14,
                     25..36)
                     /gene=\"SYNTH1\"
                     /transl_table=2
     source          1..42
                     /organism=\"Homo sapiens\"
                     /db_xref=\"taxon:9606\"
ORIGIN
        1 atgatatgat aaacgtacgt acgtacgtac gtacgtacgt ac
//
";
    let rec = parse_genbank_flatfile(gb, NcbiDataType::Nucleotide, "https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP012345.1")
        .expect("parse multiline genbank");
    assert_eq!(
        rec.title,
        "Homo sapiens synthetic multi-line test locus, complete mitochondrial-style replicon."
    );
    assert_eq!(rec.tax_id, 9606);
    assert!(rec.topology_circular);
    assert_eq!(rec.annotations.len(), 1, "source feature must not pollute annotations");
    assert_eq!(rec.annotations[0].symbol, "SYNTH1");
    assert_eq!(rec.annotations[0].exons, vec![(5, 14), (25, 36)]);
    assert_eq!(rec.annotations[0].start, 5);
    assert_eq!(rec.annotations[0].end, 36);
}

#[test]
fn test_circular_origin_wrap_reverse_strand_genbank_slice_and_gff3_seqid() {
    let cat = build_verified_seed_catalog();
    let mut mito = cat
        .into_iter()
        .find(|r| r.accession == "NC_012920.1")
        .expect("NC_012920.1 seeded");

    mito.annotations.push(AnnotationFeature {
        id: "post_origin_marker".into(),
        feature_type: "misc_feature".into(),
        symbol: "POST5".into(),
        product: "Post-origin marker 5..15".into(),
        start: 5,
        end: 15,
        strand: Strand::Forward,
        chromosome: Some("MT".into()),
        locus_tag: None,
        gene_id: None,
        protein_accession: None,
        cytoband: None,
        note: String::new(),
        qualifiers: Vec::new(),
        exons: vec![(5, 15)],
        source_url: mito.source_url.clone(),
    });

    let fwd_slice = export_region(
        &mito,
        Some("MT".into()),
        16_550,
        20,
        Strand::Forward,
        ExportFormat::GenBankSlice,
    )
    .expect("forward circular wrap GenBankSlice");
    assert!(
        fwd_slice.payload.contains("1..40"),
        "expected merged origin-wrapping MT-CR interval 1..40 in:\n{}",
        fwd_slice.payload
    );
    assert!(
        fwd_slice.payload.contains("25..35"),
        "expected post-origin feature 5..15 remapped to 25..35 in:\n{}",
        fwd_slice.payload
    );

    let rev_slice = export_region(
        &mito,
        Some("MT".into()),
        16_550,
        20,
        Strand::Reverse,
        ExportFormat::GenBankSlice,
    )
    .expect("reverse circular wrap GenBankSlice");
    assert!(
        rev_slice.payload.contains("complement(6..16)"),
        "expected reverse-strand post-origin feature 25..35 flipped to complement(6..16) in:\n{}",
        rev_slice.payload
    );

    let gff_slice = export_region(
        &mito,
        Some("MT".into()),
        16_550,
        20,
        Strand::Forward,
        ExportFormat::Gff3,
    )
    .expect("GFF3 seqid match with chromosome=MT");
    assert!(gff_slice.payload.contains("##sequence-region MT 16550 20"));
    assert!(gff_slice.payload.contains("MT\tGenBankVault\t"));
    assert!(gff_slice.payload.contains("##FASTA\n>MT "));

    let gff_acc = export_region(
        &mito,
        None,
        5_900,
        7_450,
        Strand::Forward,
        ExportFormat::Gff3,
    )
    .expect("GFF3 seqid match with accession");
    assert!(gff_acc.payload.contains("##sequence-region NC_012920.1 5900 7450"));
    assert!(gff_acc.payload.contains("NC_012920.1\tGenBankVault\t"));
    assert!(gff_acc.payload.contains("##FASTA\n>NC_012920.1 "));
}

#[test]
fn test_multifasta_empty_sequence_reports_zero_ambiguous_bases() {
    let cat = build_verified_seed_catalog();
    let genome_map = cat
        .into_iter()
        .find(|r| r.sequence.is_empty())
        .expect("seeded LinearGenome with empty cached sequence");

    let report = build_multifasta_report("Empty Seq QA", &[genome_map], &MultiFastaOptions::default());
    assert_eq!(report.entries.len(), 1);
    assert_eq!(report.entries[0].cached_seq_len, 0);
    assert_eq!(report.entries[0].ambig_count, 0);
    assert!(report.entries[0].gc_percent.is_none());
    assert!(report.entries[0].raw_sequence.is_empty());
}

#[test]
fn test_query_router_or_parens_and_chromosome_window_clamp() {
    let routed = route_search_query("TP53", Some(NcbiDataType::Nucleotide));
    assert!(
        routed.esearch_term.starts_with("((") && routed.esearch_term.contains(") OR (("),
        "expected grouped OR clauses in ESearch term: {}",
        routed.esearch_term
    );

    assert_eq!(
        clamp_chromosome_fetch_window(Some(248_956_422), None),
        Some((11_780_000, 11_830_000))
    );
    assert_eq!(
        clamp_chromosome_fetch_window(Some(230_218), None),
        Some((90_109, 140_109))
    );
    assert_eq!(
        clamp_chromosome_fetch_window(Some(150_000), Some((11_780_000, 11_830_000))),
        Some((100_000, 150_000))
    );
    assert_eq!(
        clamp_chromosome_fetch_window(Some(45_000), None),
        Some((1, 45_000))
    );
}

#[test]
fn test_sqlite_vault_set_and_record_crud() {
    let vault = SqliteGenomeVault::open_in_memory().expect("in-memory vault");
    vault
        .ensure_baseline_seeded(&build_verified_seed_catalog(), &build_verified_seed_sets())
        .expect("seed");

    let renamed = vault
        .rename_set("Homo sapiens COX1", "Human COX1 Panel")
        .expect("rename_set");
    assert_eq!(renamed.name, "Human COX1 Panel");
    assert!(vault.get_set_by_name("Homo sapiens COX1").unwrap().is_none());
    assert_eq!(renamed.member_accessions.len(), 3);

    let removed = vault
        .remove_member_from_set("Human COX1 Panel", "YP_003024028.1")
        .expect("remove_member_from_set");
    assert_eq!(removed, 1);
    let after_rem = vault.get_set_by_name("Human COX1 Panel").unwrap().unwrap();
    assert_eq!(after_rem.member_accessions.len(), 2);
    assert!(vault.get_record("YP_003024028.1").unwrap().is_some());

    let deleted_set = vault.delete_set("Human COX1 Panel").expect("delete_set");
    assert_eq!(deleted_set, 1);
    assert!(vault.get_set_by_name("Human COX1 Panel").unwrap().is_none());

    let deleted_rec = vault.delete_record("YP_003024028.1").expect("delete_record");
    assert_eq!(deleted_rec, 1);
    assert!(vault.get_record("YP_003024028.1").unwrap().is_none());
}

#[test]
fn test_set_genomic_summary_n50_median_gc_and_codon_tables() {
    let vault = SqliteGenomeVault::open_in_memory().expect("in-memory vault");
    vault
        .ensure_baseline_seeded(&build_verified_seed_catalog(), &build_verified_seed_sets())
        .expect("seed");

    let summary = vault
        .build_set_genomic_summary("Homo sapiens COX1")
        .expect("set genomic summary");
    assert_eq!(summary.sequence_count, 3);
    assert_eq!(summary.nucleotide_count, 2);
    assert_eq!(summary.protein_count, 1);
    assert!(summary.min_length <= summary.max_length);
    assert!(summary.median_length >= summary.min_length as f64);
    assert!(summary.n50_length >= summary.min_length && summary.n50_length <= summary.max_length);
    assert!(summary.gc_mean_percent.is_some());
    assert!(summary.gc_min_percent.unwrap_or(0.0) <= summary.gc_max_percent.unwrap_or(100.0));
    assert!(!summary.codon_table_summary.is_empty());
}

#[test]
fn test_set_genomic_summary_csv_and_json_export_roundtrip() {
    let vault = SqliteGenomeVault::open_in_memory().expect("in-memory vault");
    vault
        .ensure_baseline_seeded(&build_verified_seed_catalog(), &build_verified_seed_sets())
        .expect("seed");
    let summary = vault
        .build_set_genomic_summary("Homo sapiens COX1")
        .expect("set genomic summary");

    let json = format_set_summary_json(&summary).expect("serialize JSON");
    assert!(json.contains("\"schema_version\": \"genbank-vault-set-summary/v1\""));
    assert!(json.contains("\"n50_length\""));
    assert!(json.contains("\"codon_table_summary\""));

    let csv = format_set_summary_csv(&summary);
    assert!(csv.starts_with("row_kind,set_name,accession,data_type,"));
    assert!(csv.contains("\nSET_SUMMARY,"));
    assert!(csv.contains("\nRECORD,"));
    assert_eq!(csv.lines().count(), 2 + summary.records.len());
}

#[test]
fn test_set_genomic_summary_empty_and_protein_only_edge_cases() {
    let empty_sum = compute_set_genomic_summary("Empty", &[]);
    assert_eq!(empty_sum.sequence_count, 0);
    assert_eq!(empty_sum.min_length, 0);
    assert_eq!(empty_sum.median_length, 0.0);
    assert_eq!(empty_sum.n50_length, 0);
    assert!(empty_sum.gc_mean_percent.is_none());

    let prot = build_verified_seed_catalog()
        .into_iter()
        .filter(|r| r.data_type == NcbiDataType::Protein)
        .collect::<Vec<_>>();
    let prot_sum = compute_set_genomic_summary("Proteins", &prot);
    assert_eq!(prot_sum.protein_count, prot.len());
    assert!(prot_sum.gc_mean_percent.is_none());
    assert!(prot_sum.codon_table_summary.contains_key("Protein (N/A)"));
}

#[test]
fn test_set_genomic_summary_n50_exact_known_contig_lengths() {
    let make_rec = |acc: &str, seq: &str| VaultRecord {
        accession: acc.to_string(),
        data_type: NcbiDataType::Nucleotide,
        title: "Test contig".to_string(),
        organism: "Test sp.".to_string(),
        tax_id: 1,
        assembly_accession: None,
        length: seq.len() as u64,
        topology_circular: false,
        gc_percent: None,
        sequence: seq.to_string(),
        sequence_offset: 1,
        annotations: Vec::new(),
        cytobands: Vec::new(),
        orthologs: Vec::new(),
        chromosomes: Vec::new(),
        source_url: String::new(),
        sha256_checksum: String::new(),
        synced_at_utc: String::new(),
        pinned_offline: false,
    };
    let recs = vec![
        make_rec("C1", &"G".repeat(50)),
        make_rec("C2", &"C".repeat(30)),
        make_rec("C3", &"A".repeat(20)),
        make_rec("C4", &"T".repeat(10)),
    ];
    // Total = 110; half = 55; descending: 50 + 30 = 80 >= 55 => N50 = 30
    // Sorted: [10, 20, 30, 50] => median = (20 + 30)/2 = 25.0
    let sum = compute_set_genomic_summary("Contigs", &recs);
    assert_eq!(sum.min_length, 10);
    assert_eq!(sum.max_length, 50);
    assert!((sum.median_length - 25.0).abs() < 1e-9);
    assert_eq!(sum.n50_length, 30);
    assert!((sum.gc_min_percent.unwrap_or(-1.0) - 0.0).abs() < 1e-9);
    assert!((sum.gc_max_percent.unwrap_or(-1.0) - 100.0).abs() < 1e-9);
    assert!((sum.gc_mean_percent.unwrap_or(-1.0) - 50.0).abs() < 1e-9);
}

#[test]
fn test_infer_record_codon_table_respects_transl_table_and_taxonomy() {
    let cat = build_verified_seed_catalog();
    let mito = cat.iter().find(|r| r.accession == "NC_012920.1").expect("rCRS");
    assert_eq!(infer_record_codon_table(mito), "Table 2 (Vertebrate Mitochondrial)");
    let prot = cat.iter().find(|r| r.data_type == NcbiDataType::Protein).expect("protein");
    assert_eq!(infer_record_codon_table(prot), "Protein (N/A)");
}

#[test]
fn test_ctrl_k_command_palette_switches_gates_and_views_headlessly() {
    let vault = SqliteGenomeVault::open_in_memory().expect("in-memory vault");
    vault
        .ensure_baseline_seeded(&build_verified_seed_catalog(), &build_verified_seed_sets())
        .expect("seed");
    let mut app = GenomeVaultApp::new(vault, None);
    let ctx = egui::Context::default();
    assert!(!app.show_command_palette);

    let send_key = |app: &mut GenomeVaultApp, key: egui::Key, ctrl: bool| {
        let mods = if ctrl {
            egui::Modifiers::CTRL
        } else {
            egui::Modifiers::NONE
        };
        let mut raw = egui::RawInput::default();
        raw.screen_rect = Some(egui::Rect::from_min_size(
            egui::Pos2::ZERO,
            egui::vec2(1280.0, 800.0),
        ));
        raw.modifiers = mods;
        raw.events.push(egui::Event::Key {
            key,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers: mods,
        });
        let _ = ctx.run(raw, |c| app.ui_step(c));
    };

    send_key(&mut app, egui::Key::K, true);
    assert!(app.show_command_palette);
    send_key(&mut app, egui::Key::Escape, false);
    assert!(!app.show_command_palette);
}

#[test]
fn test_export_region_error_guards_zero_coords_and_out_of_bounds() {
    let cat = build_verified_seed_catalog();
    let tp53 = cat.iter().find(|r| r.accession == "NM_000546.6").expect("TP53");
    assert!(export_region(tp53, None, 0, 10, Strand::Forward, ExportFormat::Fasta).is_err());
    assert!(export_region(tp53, None, 10, 5, Strand::Forward, ExportFormat::Fasta).is_err());
    assert!(
        export_region(tp53, None, 1, tp53.length + 10, Strand::Forward, ExportFormat::Fasta).is_err()
    );
}

#[test]
fn test_accession_list_ignores_comments_and_empty_lines() {
    let entries = parse_accession_list("# comment\n\n   \n# another\n", None);
    assert!(entries.is_empty());
}

#[test]
fn test_genbank_parser_handles_minimal_header_and_no_origin() {
    let gb = "\
LOCUS       MINIMAL_01               12 bp    DNA     linear   PRI 22-NOV-2026
DEFINITION  Minimal synthetic test locus.
ACCESSION   NM_000001
VERSION     NM_000001.1
  ORGANISM  Homo sapiens
//
";
    let rec = parse_genbank_flatfile(gb, NcbiDataType::Nucleotide, "https://example.org")
        .expect("parse minimal gb");
    assert_eq!(rec.accession, "NM_000001.1");
    assert_eq!(rec.length, 12);
    assert!(rec.sequence.is_empty());
}

#[test]
fn test_gff3_parser_ignores_comments_and_decodes_percent_encoding() {
    let gff = "##gff-version 3\n# comment line\nNC_012920.1\tRefSeq\tgene\t1\t100\t.\t+\t.\tID=g1;Name=COX1;product=cytochrome%20c%20oxidase%20I\n";
    let feats = parse_gff3_annotations(gff, "https://example.org");
    assert_eq!(feats.len(), 1);
    assert_eq!(feats[0].symbol, "COX1");
    assert_eq!(feats[0].product, "cytochrome c oxidase I");
}

#[test]
fn test_offline_vault_bundle_export_and_reimport_roundtrip() {
    let v1 = SqliteGenomeVault::open_in_memory().expect("v1");
    v1.ensure_baseline_seeded(&build_verified_seed_catalog(), &build_verified_seed_sets())
        .expect("seed v1");
    let bundle = v1
        .export_bundle(NcbiDataType::Nucleotide, None, None)
        .expect("export bundle");
    assert!(!bundle.records.is_empty());

    let v2 = SqliteGenomeVault::open_in_memory().expect("v2");
    let imported = v2.import_bundle(&bundle).expect("import bundle");
    assert_eq!(imported, bundle.records.len());
}

#[test]
fn test_six_frame_orf_scanner_handles_forward_reverse_and_mito_table2() {
    // 25-codon forward ORF in Table 1: ATG + 24x GCT (Ala) + TAA
    let mut seq = String::from("CCCATG");
    for _ in 0..24 {
        seq.push_str("GCT");
    }
    seq.push_str("TAA");
    let orfs = scan_six_frame_orfs(&seq, GeneticCode::Standard, 20);
    assert!(!orfs.is_empty());
    let top = &orfs[0];
    assert_eq!(top.frame, 1);
    assert_eq!(top.strand, Strand::Forward);
    assert_eq!(top.aa_length, 25);
    assert_eq!(top.start_bp, 4);
    assert_eq!(top.end_bp, 81);
    assert_eq!(top.stop_codon.as_deref(), Some("TAA"));

    // Table 2 Vertebrate Mitochondrial: ATA starts Met, TGA is Trp (not stop!), AGA is stop!
    let mut mito_seq = String::from("ATA");
    for _ in 0..21 {
        mito_seq.push_str("TGA"); // 21 Trp codons in Table 2
    }
    mito_seq.push_str("AGA"); // Stop in Table 2
    let mito_orfs = scan_six_frame_orfs(&mito_seq, GeneticCode::VertebrateMitochondrial, 20);
    assert!(!mito_orfs.is_empty());
    assert_eq!(mito_orfs[0].aa_length, 22);
    assert_eq!(mito_orfs[0].start_codon, "ATA");
    assert_eq!(mito_orfs[0].stop_codon.as_deref(), Some("AGA"));
}

#[test]
fn test_set_kmer_audit_flags_identical_and_separates_diverged_sequences() {
    let cat = build_verified_seed_catalog();
    let mut cox1 = cat
        .iter()
        .find(|r| r.accession == "NC_012920.1_COX1")
        .expect("COX1")
        .clone();
    let mut cox1_dup = cox1.clone();
    cox1_dup.accession = "NC_012920.1_COX1_DUP".to_string();
    let mut diverged = cox1.clone();
    diverged.accession = "SYNTH_DIV_01".to_string();
    // Deterministic high-GC synthetic sequence distinct from COX1
    diverged.sequence = "GCGCGTACGTACGCGTACGTAGCTAGCTGCGCGTACGT".repeat(40);
    diverged.length = diverged.sequence.len() as u64;
    cox1.sequence = cox1.sequence.clone();

    let audit = compute_set_kmer_audit("COX1 QC", &[cox1, cox1_dup, diverged], 11, 0.90);
    assert_eq!(audit.record_count, 3);
    assert_eq!(audit.pair_count, 3);
    assert_eq!(audit.near_duplicate_pairs, 1);
    assert!((audit.pairs[0].jaccard_similarity - 1.0).abs() < 1e-9);
    assert!(audit.pairs[0].near_duplicate_flag);
    assert!(audit.pairs[1].jaccard_similarity < 0.25);

    let json = format_set_kmer_audit_json(&audit).expect("json");
    assert!(json.contains("\"schema_version\": \"genbank-vault-kmer-orf-audit/v1\""));
    let csv = format_set_kmer_audit_csv(&audit);
    assert!(csv.contains("RECORD_PROFILE"));
    assert!(csv.contains("PAIR_SIMILARITY"));
}

#[test]
fn test_sqlite_build_set_kmer_audit_on_seeded_cox1_set() {
    let vault = SqliteGenomeVault::open_in_memory().expect("in-memory vault");
    vault
        .ensure_baseline_seeded(&build_verified_seed_catalog(), &build_verified_seed_sets())
        .expect("seed");
    let audit = vault
        .build_set_kmer_audit("Homo sapiens COX1", 11, 0.90)
        .expect("kmer audit on seeded COX1 set");
    assert!(!audit.records.is_empty());
    assert_eq!(audit.set_name, "Homo sapiens COX1");
}

#[test]
fn test_ctrl_k_opens_kmer_orf_audit_modal_headlessly() {
    let vault = SqliteGenomeVault::open_in_memory().expect("in-memory vault");
    vault
        .ensure_baseline_seeded(&build_verified_seed_catalog(), &build_verified_seed_sets())
        .expect("seed");
    let mut app = GenomeVaultApp::new(vault, None);
    let ctx = egui::Context::default();
    assert!(!app.show_kmer_audit_modal);

    // Open Ctrl+K palette, type "kmer", and press Enter
    let mut raw_open = egui::RawInput::default();
    raw_open.screen_rect = Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0)));
    raw_open.modifiers = egui::Modifiers::CTRL;
    raw_open.events.push(egui::Event::Key {
        key: egui::Key::K,
        physical_key: None,
        pressed: true,
        repeat: false,
        modifiers: egui::Modifiers::CTRL,
    });
    let _ = ctx.run(raw_open, |c| app.ui_step(c));
    assert!(app.show_command_palette);

    let mut raw_text = egui::RawInput::default();
    raw_text.screen_rect = Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0)));
    raw_text.events.push(egui::Event::Text("kmer".to_string()));
    let _ = ctx.run(raw_text, |c| app.ui_step(c));

    let mut raw_enter = egui::RawInput::default();
    raw_enter.screen_rect = Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0)));
    raw_enter.events.push(egui::Event::Key {
        key: egui::Key::Enter,
        physical_key: None,
        pressed: true,
        repeat: false,
        modifiers: egui::Modifiers::NONE,
    });
    let _ = ctx.run(raw_enter, |c| app.ui_step(c));

    assert!(!app.show_command_palette);
    assert!(app.show_kmer_audit_modal);
}

#[test]
fn test_codon_usage_enc_rscu_and_cpg_odds_ratios() {
    use ncbi_genome_vault::exporter::{
        compute_sequence_codon_composition, compute_set_codon_usage_audit,
        format_set_codon_audit_csv, format_set_codon_audit_json,
    };
    use ncbi_genome_vault::parsers::GeneticCode;

    // Strongly biased sequence: repeats exclusively one codon per amino acid (GCT=Ala, CTG=Leu, TTT=Phe, AAA=Lys)
    let biased_seq = "GCTCTGTTTAAA".repeat(25);
    // Uniform synonymous usage across Ala (GCT/GCC/GCA/GCG) and Leu (TTA/TTG/CTT/CTC/CTA/CTG)
    let uniform_seq = "GCTGCCGCAGCGTTATTGCTTCTCCTACTG".repeat(12);

    let mut rec_biased = build_verified_seed_catalog()
        .into_iter()
        .find(|r| r.data_type == NcbiDataType::Nucleotide)
        .expect("nucleotide seed");
    rec_biased.accession = "SYN_BIASED_1".to_string();
    rec_biased.sequence = biased_seq;
    rec_biased.length = rec_biased.sequence.len() as u64;

    let mut rec_uniform = rec_biased.clone();
    rec_uniform.accession = "SYN_UNIFORM_1".to_string();
    rec_uniform.sequence = uniform_seq;
    rec_uniform.length = rec_uniform.sequence.len() as u64;

    let row_biased = compute_sequence_codon_composition(&rec_biased, GeneticCode::Standard)
        .expect("biased codon row");
    let row_uniform = compute_sequence_codon_composition(&rec_uniform, GeneticCode::Standard)
        .expect("uniform codon row");

    assert!(
        row_biased.effective_number_of_codons < row_uniform.effective_number_of_codons,
        "Biased ENC ({}) must be strictly lower than uniform ENC ({})",
        row_biased.effective_number_of_codons,
        row_uniform.effective_number_of_codons
    );
    assert!((20.0..=61.0).contains(&row_biased.effective_number_of_codons));
    assert!((20.0..=61.0).contains(&row_uniform.effective_number_of_codons));
    assert!(row_biased.dominant_codon_rscu >= 3.9);
    // GCTCTGTTTAAA has zero CG dinucleotides -> CpG O/E == 0.0
    assert!((row_biased.cpg_oe - 0.0).abs() < 1e-6);
    assert!(row_uniform.cpg_oe > 0.5);

    let set_audit =
        compute_set_codon_usage_audit("Synthetic Panel", &[rec_biased, rec_uniform], GeneticCode::Standard);
    assert_eq!(set_audit.analyzed_sequences, 2);
    assert_eq!(set_audit.cpg_depleted_count, 1);

    let json = format_set_codon_audit_json(&set_audit).expect("codon json");
    assert!(json.contains("\"effective_number_of_codons\""));
    let csv = format_set_codon_audit_csv(&set_audit);
    assert_eq!(csv.lines().count(), 3);
    assert!(csv.contains("cpg_oe,tpa_oe,enc"));
}

#[test]
fn test_sqlite_set_codon_audit_and_ctrl_k_modal() {
    use ncbi_genome_vault::parsers::GeneticCode;

    let vault = SqliteGenomeVault::open_in_memory().expect("in-memory vault");
    vault
        .ensure_baseline_seeded(&build_verified_seed_catalog(), &build_verified_seed_sets())
        .expect("seed");
    let audit = vault
        .build_set_codon_usage_audit("Homo sapiens COX1", GeneticCode::VertebrateMitochondrial)
        .expect("codon audit on seeded COX1 set");
    assert!(audit.analyzed_sequences >= 1);
    assert!((20.0..=61.0).contains(&audit.mean_enc));

    let mut app = GenomeVaultApp::new(vault, None);
    let ctx = egui::Context::default();
    assert!(!app.show_codon_audit_modal);

    let mut raw_open = egui::RawInput::default();
    raw_open.screen_rect = Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0)));
    raw_open.modifiers = egui::Modifiers::CTRL;
    raw_open.events.push(egui::Event::Key {
        key: egui::Key::K,
        physical_key: None,
        pressed: true,
        repeat: false,
        modifiers: egui::Modifiers::CTRL,
    });
    let _ = ctx.run(raw_open, |c| app.ui_step(c));
    assert!(app.show_command_palette);

    let mut raw_text = egui::RawInput::default();
    raw_text.screen_rect = Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0)));
    raw_text.events.push(egui::Event::Text("cpg".to_string()));
    let _ = ctx.run(raw_text, |c| app.ui_step(c));

    let mut raw_enter = egui::RawInput::default();
    raw_enter.screen_rect = Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0)));
    raw_enter.events.push(egui::Event::Key {
        key: egui::Key::Enter,
        physical_key: None,
        pressed: true,
        repeat: false,
        modifiers: egui::Modifiers::NONE,
    });
    let _ = ctx.run(raw_enter, |c| app.ui_step(c));

    assert!(!app.show_command_palette);
    assert!(app.show_codon_audit_modal);
}

#[test]
fn test_biophysical_protein_pi_mw_gravy_tm_and_restriction_digest() {
    use ncbi_genome_vault::exporter::{
        compute_protein_isoelectric_point, compute_set_biophysical_audit,
        format_set_biophysical_audit_csv, format_set_biophysical_audit_json,
    };
    use ncbi_genome_vault::parsers::GeneticCode;

    let pi_acidic = compute_protein_isoelectric_point("DDDDDDEEEEEE");
    let pi_basic = compute_protein_isoelectric_point("KKKKKKRRRRRR");
    assert!(pi_acidic < 4.5, "Acidic peptide pI should be < 4.5, got {pi_acidic}");
    assert!(pi_basic > 10.5, "Basic peptide pI should be > 10.5, got {pi_basic}");

    let mut rec_prot = build_verified_seed_catalog()
        .into_iter()
        .find(|r| r.data_type == NcbiDataType::Protein)
        .expect("protein seed");
    rec_prot.accession = "SYN_TM_PROT".to_string();
    // 25 hydrophobic Ile/Val/Leu residues -> 1 TM helix segment, high GRAVY & aliphatic index
    rec_prot.sequence = "IVLIVLIVLIVLIVLIVLIVLIVLI".to_string();
    rec_prot.length = rec_prot.sequence.len() as u64;

    let mut rec_dna = build_verified_seed_catalog()
        .into_iter()
        .find(|r| r.data_type == NcbiDataType::Nucleotide)
        .expect("nucleotide seed");
    rec_dna.accession = "SYN_DIGEST_DNA".to_string();
    // Contains EcoRI (GAATTC), BamHI (GGATCC), HindIII (AAGCTT), hydrophilic Lys/Asp/Glu codons, and 6-A homopolymer run
    rec_dna.sequence = format!(
        "ATG{}GAATTC{}GGATCC{}AAGCTTAAAAAATAA",
        "AAAGATGAG".repeat(4),
        "AAAGAT".repeat(3),
        "GAGAAA".repeat(3)
    );
    rec_dna.length = rec_dna.sequence.len() as u64;

    let audit = compute_set_biophysical_audit(
        "Biophysical Synthetic",
        &[rec_prot, rec_dna],
        GeneticCode::Standard,
    );
    assert_eq!(audit.analyzed_records, 2);
    assert_eq!(audit.total_tm_helix_records, 1);
    assert!(audit.total_restriction_sites >= 3);

    let prot_row = audit
        .rows
        .iter()
        .find(|r| r.accession == "SYN_TM_PROT")
        .expect("protein row");
    assert_eq!(prot_row.tm_helix_segments, 1);
    assert!(prot_row.gravy > 3.5);
    assert!(prot_row.aliphatic_index > 300.0);
    assert!(prot_row.molecular_weight_kda > 2.5);

    let dna_row = audit
        .rows
        .iter()
        .find(|r| r.accession == "SYN_DIGEST_DNA")
        .expect("dna row");
    assert!(dna_row.restriction_enzyme_summary.contains("EcoRI:1"));
    assert!(dna_row.restriction_enzyme_summary.contains("BamHI:1"));
    assert!(dna_row.restriction_enzyme_summary.contains("HindIII:1"));
    assert!(dna_row.max_homopolymer_run >= 6);
    assert!(dna_row.shannon_entropy_bits > 1.5 && dna_row.shannon_entropy_bits <= 2.01);

    let json = format_set_biophysical_audit_json(&audit).expect("biophysical json");
    assert!(json.contains("\"isoelectric_point_pi\""));
    let csv = format_set_biophysical_audit_csv(&audit);
    assert_eq!(csv.lines().count(), 3);
    assert!(csv.contains("mw_kda,pi,net_charge_ph74,gravy"));
}

#[test]
fn test_sqlite_set_biophysical_audit_and_ctrl_k_modal() {
    use ncbi_genome_vault::parsers::GeneticCode;

    let vault = SqliteGenomeVault::open_in_memory().expect("in-memory vault");
    vault
        .ensure_baseline_seeded(&build_verified_seed_catalog(), &build_verified_seed_sets())
        .expect("seed");
    let audit = vault
        .build_set_biophysical_audit("Homo sapiens COX1", GeneticCode::VertebrateMitochondrial)
        .expect("biophysical audit on seeded COX1 set");
    assert!(audit.analyzed_records >= 1);
    assert!(audit.mean_mw_kda > 0.0);

    let mut app = GenomeVaultApp::new(vault, None);
    let ctx = egui::Context::default();
    assert!(!app.show_biophysical_audit_modal);

    let mut raw_open = egui::RawInput::default();
    raw_open.screen_rect = Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0)));
    raw_open.modifiers = egui::Modifiers::CTRL;
    raw_open.events.push(egui::Event::Key {
        key: egui::Key::K,
        physical_key: None,
        pressed: true,
        repeat: false,
        modifiers: egui::Modifiers::CTRL,
    });
    let _ = ctx.run(raw_open, |c| app.ui_step(c));
    assert!(app.show_command_palette);

    let mut raw_text = egui::RawInput::default();
    raw_text.screen_rect = Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0)));
    raw_text.events.push(egui::Event::Text("biophysical".to_string()));
    let _ = ctx.run(raw_text, |c| app.ui_step(c));

    let mut raw_enter = egui::RawInput::default();
    raw_enter.screen_rect = Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0)));
    raw_enter.events.push(egui::Event::Key {
        key: egui::Key::Enter,
        physical_key: None,
        pressed: true,
        repeat: false,
        modifiers: egui::Modifiers::NONE,
    });
    let _ = ctx.run(raw_enter, |c| app.ui_step(c));

    assert!(!app.show_command_palette);
    assert!(app.show_biophysical_audit_modal);
}

#[test]
fn test_santalucia_nn_primer_tm_monotonicity_and_amplicon_design() {
    use ncbi_genome_vault::exporter::{
        compute_oligo_nn_tm_c, compute_set_primer_audit, format_set_primer_audit_csv,
        format_set_primer_audit_json,
    };

    // GC-rich oligo must have strictly higher Tm than AT-rich oligo of equal length
    let tm_at = compute_oligo_nn_tm_c("ATATATATATATATATATAT", 50.0, 250.0);
    let tm_gc = compute_oligo_nn_tm_c("GCGCGCGCGCGCGCGCGCGC", 50.0, 250.0);
    assert!(
        tm_gc > tm_at + 20.0,
        "GC-rich Tm ({tm_gc}) must exceed AT-rich Tm ({tm_at}) by > 20 C"
    );

    // Higher monovalent [Na+] salt must stabilize duplex and raise Tm
    let tm_low_salt = compute_oligo_nn_tm_c("CGTAGCTGATCGATGCTAGC", 25.0, 250.0);
    let tm_high_salt = compute_oligo_nn_tm_c("CGTAGCTGATCGATGCTAGC", 200.0, 250.0);
    assert!(
        tm_high_salt > tm_low_salt + 5.0,
        "Higher [Na+] ({tm_high_salt}) must increase Tm over lower [Na+] ({tm_low_salt})"
    );

    let seed_records = build_verified_seed_catalog();
    let audit = compute_set_primer_audit("Seeded Panel", &seed_records, 50.0, 250.0);
    assert!(audit.analyzed_nucleotide_records >= 3);
    assert!(audit.mean_primer_tm_c > 45.0 && audit.mean_primer_tm_c < 75.0);
    assert!(audit.mean_amplicon_len_bp >= 100.0);

    let json = format_set_primer_audit_json(&audit).expect("primer audit json");
    assert!(json.contains("\"fwd_tm_c\""));
    let csv = format_set_primer_audit_csv(&audit);
    assert!(csv.starts_with("set_name,na_mm,oligo_nm,accession,organism,seq_len_bp,fwd_primer"));
    assert_eq!(csv.lines().count(), audit.rows.len() + 1);
}

#[test]
fn test_sqlite_set_primer_audit_and_ctrl_k_modal() {
    let vault = SqliteGenomeVault::open_in_memory().expect("in-memory vault");
    vault
        .ensure_baseline_seeded(&build_verified_seed_catalog(), &build_verified_seed_sets())
        .expect("seed");
    let audit = vault
        .build_set_primer_audit("Homo sapiens COX1", 50.0, 250.0)
        .expect("primer audit on seeded COX1 set");
    assert!(audit.analyzed_nucleotide_records >= 1);
    assert!(audit.rows.iter().all(|r| r.fwd_primer.len() >= 18 && r.rev_primer.len() >= 18));

    let mut app = GenomeVaultApp::new(vault, None);
    let ctx = egui::Context::default();
    assert!(!app.show_primer_audit_modal);

    let mut raw_open = egui::RawInput::default();
    raw_open.screen_rect = Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0)));
    raw_open.modifiers = egui::Modifiers::CTRL;
    raw_open.events.push(egui::Event::Key {
        key: egui::Key::K,
        physical_key: None,
        pressed: true,
        repeat: false,
        modifiers: egui::Modifiers::CTRL,
    });
    let _ = ctx.run(raw_open, |c| app.ui_step(c));
    assert!(app.show_command_palette);

    let mut raw_text = egui::RawInput::default();
    raw_text.screen_rect = Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0)));
    raw_text.events.push(egui::Event::Text("santalucia".to_string()));
    let _ = ctx.run(raw_text, |c| app.ui_step(c));

    let mut raw_enter = egui::RawInput::default();
    raw_enter.screen_rect = Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0)));
    raw_enter.events.push(egui::Event::Key {
        key: egui::Key::Enter,
        physical_key: None,
        pressed: true,
        repeat: false,
        modifiers: egui::Modifiers::NONE,
    });
    let _ = ctx.run(raw_enter, |c| app.ui_step(c));

    assert!(!app.show_command_palette);
    assert!(app.show_primer_audit_modal);
}

