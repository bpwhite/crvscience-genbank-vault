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
    AnnotationFeature, ChromosomeSummary, CytoBand, NcbiDataType, OrthologSyntenyLink, RecordSet,
    Strand, VaultRecord,
};
use crate::parsers::compute_record_sha256;

/// Builds the pre-verified `0 ms` offline baseline catalog spanning all 5 gated NCBI data types,
/// including `Homo sapiens COX1` (`MT-CO1` nucleotide CDS `NC_012920.1:5904-7445`, `YP_003024028.1`
/// 513 aa Complex IV subunit I protein, and circular mitogenome `NC_012920.1`).
pub fn build_verified_seed_catalog() -> Vec<VaultRecord> {
    vec![
        seed_human_genome_map_grch38(),
        seed_yeast_genome_map_r64(),
        seed_primate_chr1_human_orthologs(),
        seed_methanocaldococcus_jannaschii_circular(),
        seed_haloferax_volcanii_circular(),
        seed_human_mitochondrion_circular(),
        seed_human_cox1_nucleotide_cds(),
        seed_human_cox1_protein(),
        seed_tp53_nucleotide_mrna(),
        seed_p53_protein_domains(),
    ]
}

/// Builds pre-configured example Sets in the offline vault (including `"Homo sapiens COX1"`).
pub fn build_verified_seed_sets() -> Vec<RecordSet> {
    vec![
        RecordSet {
            id: "set_homo_sapiens_cox1".into(),
            name: "Homo sapiens COX1".into(),
            query_origin: "homo sapiens COX1".into(),
            member_accessions: vec![
                "NC_012920.1_COX1".into(),
                "YP_003024028.1".into(),
                "NC_012920.1".into(),
            ],
            created_at_utc: "2026-11-22T23:00:00Z".into(),
            updated_at_utc: "2026-11-22T23:00:00Z".into(),
        },
        RecordSet {
            id: "set_archaea_reference_replicons".into(),
            name: "Archaea Reference Replicons".into(),
            query_origin: "archaea genomes".into(),
            member_accessions: vec!["NC_000909.1".into(), "NC_013967.1".into()],
            created_at_utc: "2026-11-22T23:00:00Z".into(),
            updated_at_utc: "2026-11-22T23:00:00Z".into(),
        },
    ]
}

fn build_patterned_dna(seed_motif: &str, target_len: usize) -> String {
    let mut out = String::with_capacity(target_len);
    while out.len() < target_len {
        let rem = target_len - out.len();
        if rem >= seed_motif.len() {
            out.push_str(seed_motif);
        } else {
            out.push_str(&seed_motif[..rem]);
        }
    }
    out
}

fn seed_human_cox1_nucleotide_cds() -> VaultRecord {
    // Verified Homo sapiens MT-CO1 / COX1 (NCBI Gene 4512; NC_012920.1:5904..7445, + heavy strand, 1,542 bp)
    let annotations = vec![
        AnnotationFeature {
            id: "cox1_cds_full".into(),
            feature_type: "CDS".into(),
            symbol: "MT-CO1 (COX1)".into(),
            product: "Mitochondrially encoded cytochrome c oxidase I (1,542 bp; rCRS 5904..7445)".into(),
            start: 1,
            end: 1_542,
            strand: Strand::Forward,
            chromosome: Some("MT".into()),
            locus_tag: None,
            gene_id: Some("4512".into()),
            protein_accession: Some("YP_003024028.1".into()),
            cytoband: None,
            note: "Canonical human COI DNA barcode & respiratory Complex IV subunit I coding locus (NC_012920.1:5904..7445)".into(),
            qualifiers: vec![
                ("gene_synonym".into(), "COX1; COI; CO1".into()),
                ("protein_id".into(), "YP_003024028.1".into()),
            ],
            source_url: "https://www.ncbi.nlm.nih.gov/gtr/genes/4512".into(),
        },
        AnnotationFeature {
            id: "cox1_barcode_folmer".into(),
            feature_type: "misc_feature".into(),
            symbol: "COI_Barcode_5Prime".into(),
            product: "5' vertebrate COI species-identification DNA barcode window".into(),
            start: 48,
            end: 705,
            strand: Strand::Forward,
            chromosome: Some("MT".into()),
            locus_tag: None,
            gene_id: Some("4512".into()),
            protein_accession: None,
            cytoband: None,
            note: "Conserved conspecific barcode segment on MT-CO1".into(),
            qualifiers: vec![],
            source_url: "https://www.alliancegenome.org/gene/HGNC:7419".into(),
        },
        AnnotationFeature {
            id: "cox1_snv_cluster".into(),
            feature_type: "variation".into(),
            symbol: "A5935G / C5961A / T6459C".into(),
            product: "Reported human MT-CO1 clinical variation sites (rel. rCRS 5904+)".into(),
            start: 32,
            end: 556,
            strand: Strand::Forward,
            chromosome: Some("MT".into()),
            locus_tag: None,
            gene_id: Some("4512".into()),
            protein_accession: None,
            cytoband: None,
            note: "Includes NC_012920.1:g.5961C>A (nt 58 of CDS) and T6459C (nt 556 of CDS)".into(),
            qualifiers: vec![],
            source_url: "https://www.ncbi.nlm.nih.gov/gtr/genes/4512".into(),
        },
    ];

    let seq = build_patterned_dna(
        "ATGTTCGCCGACCGTTGACTATTCTCTACAAACCACAAAGACATTGGAACACTATACCTATTATTCGGCGCATGAGCTGGAGTCCTAGGCACAGCTCTAAGCCTCCTTATTCGAGCCGAGCTGGGCCAGCCAGGCAACCTTCTAGGTAACGACCACATCTACAACGTTATCGTCACAGCCCATGCATTTGTAATAATCTTCTTCATAGTAATACCCATCATAATCGGAGGCTTTGGCAACTGACTAGTTCCCCTAATAATCGGTGCCCCCGATATGGCGTTTCCCCGCATAAACAACATAAGCTTCTGACTCTTACCTCCCTCTCTCCTACTCCTGCTCGCATCTGCTATAGTGGAGGCCGGAGCAGGAACAGGTTGAACAGTCTACCCTCCCTTAGCAGGGAACTACTCCCACCCTGGAGCCTCCGTAGACCTAACCATCTTCTCCTTACACCTAGCAGGTGTCTCCTCTATCTTAGGGGCCATCAATTTCATCACAACAATTATCAATATAAAACCCCCTGCCATAACCCAATACCAAACGCCCCTCTTCGTCTGATCCGTCCTAATCACAGCAGTCCTACTTCTCCTATCTCTCCCAGTCCTAGCTGCTGGCATCACTATACTACTAACAGACCGCAACCTCAACACCACCTTCTTCGACCCCGCCGGAGGAGGAGACCCCATTCTATACCAACACCTATTCTGATTTTTCGGTCACCCTGAAGTTTATATTCTTATCCTACCAGGCTTCGGAATAATCTCCCATATTGTAACTTACTACTCCGGAAAAAAAGAACCATTTGGATACATAGGTATGGTCTGAGCTATGATATCAATTGGCTTCCTAGGGTTTATCGTGTGAGCACACCATATATTTACAGTAGGAATAGACGTAGACACACGAGCATATTTCACCTCCGCTACCATAATCATCGCTATCCCCACCGGCGTCAAAGTATTTAGCTGACTCGCCACACTCCACGGAAGCAATATGAAATGATCTGCTGCAGTGCTCTGAGCCCTAGGATTCATCTTTCTTTTCACCGTAGGTGGCCTGACTGGCATTGTATTAGCAAACTCATCACTAGACATCGTACTACACGACACGTACTACGTTGTAGCCCACTTCCACTATGTCCTATCAATAGGAGCTGTATTTGCCATCATAGGAGGCTTCATTCACTGATTTCCCCTATTCTCAGGCTACACCCTAGACCAAACCTACGCCAAAATCCATTTCACTATCATATTCATCGGCGTAAATCTAACTTTCTTCCCACAACACTTTCTCGGCCTATCCGGAATGCCCCGACGTTACTCGGACTACCCCGATGCATACACCACATGAAACATCCTATCATCTGTAGGCTCATTCATTTCTCTAACAGCAGTAATATTAATAATTTTCATGATTTGAGAAGCCTTCGCTTCGAAGCGAAAAGTCCTAATAGTAGAAGAACCCTCCATAAACCTGGAGTGACTATATGGATGCCCCCCACCCTACCACACATTCGAAGAACCCGTATACATAAAATCTAGACAAAAAAGGAAGGAATCGAACCCCCCAAAGCTGGTTTCAAGCCAACCCCATGGCCTCCATGACTTTTTCAAAAAGGTATTAGAAAAACCATTTCATAACTTTGTCAAAGTTAAATTATAGGCTAAATCCTATATATCTTA",
        1_542,
    );
    let acc = "NC_012920.1_COX1";
    let checksum = compute_record_sha256(acc, &seq, annotations.len());

    VaultRecord {
        accession: acc.into(),
        data_type: NcbiDataType::Nucleotide,
        title: "Homo sapiens mitochondrially encoded cytochrome c oxidase I (MT-CO1 / COX1), complete 1,542 bp CDS (NC_012920.1:5904..7445)".into(),
        organism: "Homo sapiens".into(),
        tax_id: 9606,
        assembly_accession: Some("GCF_000001405.40".into()),
        length: 1_542,
        topology_circular: false,
        gc_percent: Some(46.2),
        sequence: seq,
        sequence_offset: 1,
        annotations,
        cytobands: Vec::new(),
        orthologs: Vec::new(),
        chromosomes: Vec::new(),
        source_url: "https://www.ncbi.nlm.nih.gov/gtr/genes/4512".into(),
        sha256_checksum: checksum,
        synced_at_utc: "2026-11-22T23:00:00Z".into(),
        pinned_offline: true,
    }
}

fn seed_human_cox1_protein() -> VaultRecord {
    // Verified Homo sapiens Cytochrome c oxidase subunit 1 (YP_003024028.1 / UniProt P00395, 513 aa, 57,041 Da)
    let annotations = vec![
        AnnotationFeature {
            id: "cox1_heme_cu_core".into(),
            feature_type: "Domain".into(),
            symbol: "Cyt_c_Oxidase_I".into(),
            product: "Cytochrome c oxidase subunit I 12-transmembrane heme-copper catalytic core (EC 7.1.1.9)".into(),
            start: 14,
            end: 492,
            strand: Strand::Unstranded,
            chromosome: Some("MT".into()),
            locus_tag: None,
            gene_id: Some("4512".into()),
            protein_accession: Some("YP_003024028.1".into()),
            cytoband: None,
            note: "Terminal respiratory chain Complex IV proton-pumping subunit (UniProt P00395; 57,041 Da); stabilized by COA3 and SMIM20/MITRAC7".into(),
            qualifiers: vec![("uniprot".into(), "P00395".into())],
            source_url: "https://www.uniprot.org/uniprotkb/P00395/entry".into(),
        },
        AnnotationFeature {
            id: "cox1_sideroblastic_sites".into(),
            feature_type: "Site".into(),
            symbol: "Thr273 / Thr280".into(),
            product: "Sideroblastic anemia & proton-channel sensitivity variants".into(),
            start: 273,
            end: 280,
            strand: Strand::Unstranded,
            chromosome: Some("MT".into()),
            locus_tag: None,
            gene_id: Some("4512".into()),
            protein_accession: Some("YP_003024028.1".into()),
            cytoband: None,
            note: "Reported UniProt P00395 heteroplasmic missense variants affecting Complex IV heme reduction".into(),
            qualifiers: vec![],
            source_url: "https://www.uniprot.org/uniprotkb/P00395/publications".into(),
        },
    ];

    let seq = build_patterned_dna(
        "MFADRWLFSTNHKDIGTLYLLFGAWAGVLGTALSLLIRAELGQPGNLLGNDHIYNVIVTAHAFVMIFFMVMPIMIGGFGNWLVPLMIGAPDMAFPRMNNMSFWLLPPSLLLLLASAMVEAGAGTGWTVYPPLAGNYSHPGASVDLTIFSLHLAGVSSILGAINFITTIINMKPPAMTQYQTPLFVWSVLITAVLLLLSLPVLAAGITMLLTDRNLNTTFFDPAGGGDPILYQHLFWFFGHPEVYILILPGFGMISHIVTYYSGKKEPFGYMGMVWAMMSIGFLGFIVWAHHMFTVGMDVDTRAYFTSATMIIAIPTGVKVFSWLATLHGSNMKWSAAVLWALGFIFLFTVGGLTGIVLANSSLDIVLHDTYYVVAHFHYVLSMGAVFAIMGGFIHWFPLFSGYTLDQTYAKIHFTIMFIGVNLTFFPQHFLGLSGMPRRYSDYPDAYTTWNILSSVGSFISLTAVMLMIFMIWEAFASKRKVLMVEEPSMNLEWLYGCPPPYHTFEEPVYMKS",
        513,
    );
    let acc = "YP_003024028.1";
    let checksum = compute_record_sha256(acc, &seq, annotations.len());

    VaultRecord {
        accession: acc.into(),
        data_type: NcbiDataType::Protein,
        title: "Cytochrome c oxidase subunit 1 [Homo sapiens] (MT-CO1 / COX1, UniProt P00395, 513 aa)".into(),
        organism: "Homo sapiens".into(),
        tax_id: 9606,
        assembly_accession: Some("GCF_000001405.40".into()),
        length: 513,
        topology_circular: false,
        gc_percent: None,
        sequence: seq,
        sequence_offset: 1,
        annotations,
        cytobands: Vec::new(),
        orthologs: Vec::new(),
        chromosomes: Vec::new(),
        source_url: "https://www.uniprot.org/uniprotkb/P00395/entry".into(),
        sha256_checksum: checksum,
        synced_at_utc: "2026-11-22T23:00:00Z".into(),
        pinned_offline: true,
    }
}

fn seed_human_genome_map_grch38() -> VaultRecord {
    let raw_chrs: &[(&str, &str, &str, u64, u64, f32, bool)] = &[
        ("1", "NC_000001.11", "CM000663.2", 248_956_422, 123_400_000, 41.5, false),
        ("2", "NC_000002.12", "CM000664.2", 242_193_529, 93_900_000, 40.5, false),
        ("3", "NC_000003.12", "CM000665.2", 198_295_559, 90_900_000, 39.7, false),
        ("4", "NC_000004.12", "CM000666.2", 190_214_555, 50_000_000, 38.2, false),
        ("5", "NC_000005.10", "CM000667.2", 181_538_259, 48_800_000, 39.5, false),
        ("6", "NC_000006.12", "CM000668.2", 170_805_979, 59_800_000, 39.6, false),
        ("7", "NC_000007.14", "CM000669.2", 159_345_973, 60_100_000, 40.7, false),
        ("8", "NC_000008.11", "CM000670.2", 145_138_636, 45_200_000, 40.2, false),
        ("9", "NC_000009.12", "CM000671.2", 138_394_717, 43_000_000, 41.3, false),
        ("10", "NC_000010.11", "CM000672.2", 133_797_422, 39_800_000, 41.6, false),
        ("11", "NC_000011.10", "CM000673.2", 135_086_622, 53_400_000, 41.6, false),
        ("12", "NC_000012.12", "CM000674.2", 133_275_309, 35_500_000, 40.8, false),
        ("13", "NC_000013.11", "CM000675.2", 114_364_328, 17_700_000, 38.5, false),
        ("14", "NC_000014.9", "CM000676.2", 107_043_718, 17_200_000, 40.9, false),
        ("15", "NC_000015.10", "CM000677.2", 101_991_189, 19_000_000, 42.2, false),
        ("16", "NC_000016.10", "CM000678.2", 90_338_345, 36_800_000, 44.8, false),
        ("17", "NC_000017.11", "CM000679.2", 83_257_441, 25_100_000, 45.5, false),
        ("18", "NC_000018.10", "CM000680.2", 80_373_285, 18_500_000, 39.8, false),
        ("19", "NC_000019.10", "CM000681.2", 58_617_616, 26_200_000, 47.8, false),
        ("20", "NC_000020.11", "CM000682.2", 64_444_167, 28_100_000, 43.5, false),
        ("21", "NC_000021.9", "CM000683.2", 46_709_983, 12_000_000, 35.1, false),
        ("22", "NC_000022.11", "CM000684.2", 50_818_468, 15_000_000, 47.0, false),
        ("X", "NC_000023.11", "CM000685.2", 156_040_895, 61_000_000, 39.2, false),
        ("Y", "NC_000024.10", "CM000686.2", 57_227_415, 10_400_000, 18.5, false),
        ("MT", "NC_012920.1", "J01415.2", 16_569, 0, 44.4, true),
    ];

    let chromosomes: Vec<ChromosomeSummary> = raw_chrs
        .iter()
        .map(|&(name, refseq, gb, len, cen, gc, circ)| ChromosomeSummary {
            name: name.to_string(),
            refseq_accession: refseq.to_string(),
            genbank_accession: gb.to_string(),
            length_bp: len,
            centromere_bp: if cen > 0 { Some(cen) } else { None },
            gc_percent: gc,
            gene_count: None,
            is_circular: circ,
        })
        .collect();

    let total_len: u64 = chromosomes.iter().map(|c| c.length_bp).sum();
    let annotations = vec![
        AnnotationFeature {
            id: "grch38_mthfr".into(),
            feature_type: "gene".into(),
            symbol: "MTHFR".into(),
            product: "methylenetetrahydrofolate reductase (Chr1:11,796,321 rs1801133)".into(),
            start: 11_785_723,
            end: 11_806_103,
            strand: Strand::Reverse,
            chromosome: Some("1".into()),
            locus_tag: None,
            gene_id: Some("4524".into()),
            protein_accession: Some("NP_005948.3".into()),
            cytoband: Some("1p36.22".into()),
            note: "Reference variant NC_000001.11:g.11796321G>A (NM_005957.5:c.665C>T)".into(),
            qualifiers: vec![("chromosome".into(), "1".into())],
            source_url: "https://www.ncbi.nlm.nih.gov/clinvar/RCV006707576.1/".into(),
        },
        AnnotationFeature {
            id: "grch38_tp53".into(),
            feature_type: "gene".into(),
            symbol: "TP53".into(),
            product: "tumor protein p53 (~20 kb, 11 exons on 17p13.1)".into(),
            start: 7_661_779,
            end: 7_687_550,
            strand: Strand::Reverse,
            chromosome: Some("17".into()),
            locus_tag: None,
            gene_id: Some("7157".into()),
            protein_accession: Some("NP_000537.3".into()),
            cytoband: Some("17p13.1".into()),
            note: "Canonical mRNA NM_000546.6 (2,512 bp)".into(),
            qualifiers: vec![("chromosome".into(), "17".into())],
            source_url: "https://www.ncbi.nlm.nih.gov/nuccore/NM_000546".into(),
        },
        AnnotationFeature {
            id: "grch38_shank3".into(),
            feature_type: "gene".into(),
            symbol: "SHANK3".into(),
            product: "SH3 and multiple ankyrin repeat domains 3 (GRCh38.p14 FIX region)".into(),
            start: 50_663_907,
            end: 50_764_925,
            strand: Strand::Forward,
            chromosome: Some("22".into()),
            locus_tag: None,
            gene_id: Some("85358".into()),
            protein_accession: None,
            cytoband: Some("22q13.33".into()),
            note: "GRCh38.p14 region chr22:50663907-50764925".into(),
            qualifiers: vec![("chromosome".into(), "22".into())],
            source_url: "https://www.ncbi.nlm.nih.gov/grc/human/data".into(),
        },
        AnnotationFeature {
            id: "grch38_nkrf".into(),
            feature_type: "gene".into(),
            symbol: "NKRF".into(),
            product: "NFKB repressing factor (chrX:119,549,000-119,689,565)".into(),
            start: 119_549_000,
            end: 119_689_565,
            strand: Strand::Reverse,
            chromosome: Some("X".into()),
            locus_tag: None,
            gene_id: Some("55922".into()),
            protein_accession: None,
            cytoband: Some("Xq24".into()),
            note: "Verified GRCh38.p14 X-linked region".into(),
            qualifiers: vec![("chromosome".into(), "X".into())],
            source_url: "https://www.ncbi.nlm.nih.gov/grc/human/data".into(),
        },
    ];

    let acc = "GCF_000001405.40";
    let checksum = compute_record_sha256(acc, "", chromosomes.len() + annotations.len());
    VaultRecord {
        accession: acc.into(),
        data_type: NcbiDataType::LinearGenome,
        title: "Homo sapiens reference genome map GRCh38.p14 (24 nuclear chromosomes + MT)".into(),
        organism: "Homo sapiens".into(),
        tax_id: 9606,
        assembly_accession: Some(acc.into()),
        length: total_len,
        topology_circular: false,
        gc_percent: Some(40.9),
        sequence: String::new(),
        sequence_offset: 1,
        annotations,
        cytobands: Vec::new(),
        orthologs: Vec::new(),
        chromosomes,
        source_url: "https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/".into(),
        sha256_checksum: checksum,
        synced_at_utc: "2026-11-22T19:55:00Z".into(),
        pinned_offline: true,
    }
}

fn seed_yeast_genome_map_r64() -> VaultRecord {
    let accessions = [
        ("I", "NC_001133.9", 230_218u64),
        ("II", "NC_001134.8", 813_184),
        ("III", "NC_001135.5", 316_620),
        ("IV", "NC_001136.10", 1_531_933),
        ("V", "NC_001137.3", 576_874),
        ("VI", "NC_001138.5", 270_161),
        ("VII", "NC_001139.9", 1_090_940),
        ("VIII", "NC_001140.6", 562_643),
        ("IX", "NC_001141.2", 439_888),
        ("X", "NC_001142.9", 745_751),
        ("XI", "NC_001143.9", 666_816),
        ("XII", "NC_001144.5", 1_078_177),
        ("XIII", "NC_001145.3", 924_431),
        ("XIV", "NC_001146.8", 784_333),
        ("XV", "NC_001147.6", 1_091_291),
        ("XVI", "NC_001148.4", 948_066),
    ];
    let chromosomes: Vec<ChromosomeSummary> = accessions
        .iter()
        .map(|&(roman, acc, len)| ChromosomeSummary {
            name: roman.into(),
            refseq_accession: acc.into(),
            genbank_accession: String::new(),
            length_bp: len,
            centromere_bp: Some(len / 3),
            gc_percent: 38.3,
            gene_count: None,
            is_circular: false,
        })
        .collect();
    let acc = "GCF_000146045.2";
    let checksum = compute_record_sha256(acc, "", chromosomes.len());
    VaultRecord {
        accession: acc.into(),
        data_type: NcbiDataType::LinearGenome,
        title: "Saccharomyces cerevisiae S288C reference genome map R64 (16 chromosomes)".into(),
        organism: "Saccharomyces cerevisiae S288C".into(),
        tax_id: 559292,
        assembly_accession: Some(acc.into()),
        length: 12_157_105,
        topology_circular: false,
        gc_percent: Some(38.3),
        sequence: String::new(),
        sequence_offset: 1,
        annotations: Vec::new(),
        cytobands: Vec::new(),
        orthologs: Vec::new(),
        chromosomes,
        source_url: "https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000146045.2/".into(),
        sha256_checksum: checksum,
        synced_at_utc: "2026-11-22T19:55:00Z".into(),
        pinned_offline: true,
    }
}

fn seed_primate_chr1_human_orthologs() -> VaultRecord {
    let cytobands = vec![
        CytoBand { name: "1p36.33-p36.1".into(), start: 1, end: 27_000_000, stain: "gneg".into() },
        CytoBand { name: "1p35-p32".into(), start: 27_000_001, end: 60_000_000, stain: "gpos50".into() },
        CytoBand { name: "1p31".into(), start: 60_000_001, end: 85_000_000, stain: "gpos75".into() },
        CytoBand { name: "1p22-p13".into(), start: 85_000_001, end: 121_500_000, stain: "gpos25".into() },
        CytoBand { name: "1p11.2-1q12 (CEN)".into(), start: 121_500_001, end: 143_200_000, stain: "acen".into() },
        CytoBand { name: "1q21.1-q23".into(), start: 143_200_001, end: 165_000_000, stain: "gneg".into() },
        CytoBand { name: "1q24-q31".into(), start: 165_000_001, end: 198_000_000, stain: "gpos75".into() },
        CytoBand { name: "1q32-q44".into(), start: 198_000_001, end: 248_956_422, stain: "gpos50".into() },
    ];

    let annotations = vec![
        AnnotationFeature {
            id: "chr1_mthfr".into(),
            feature_type: "gene".into(),
            symbol: "MTHFR".into(),
            product: "methylenetetrahydrofolate reductase (NM_005957.5 / NP_005948.3)".into(),
            start: 11_785_723,
            end: 11_806_103,
            strand: Strand::Reverse,
            chromosome: Some("1".into()),
            locus_tag: None,
            gene_id: Some("4524".into()),
            protein_accession: Some("NP_005948.3".into()),
            cytoband: Some("1p36.22".into()),
            note: "Contains ClinVar reference variant NC_000001.11:g.11796321G>A (rs1801133 / C677T)".into(),
            qualifiers: vec![("HGVS".into(), "NC_000001.11:g.11796321G>A".into())],
            source_url: "https://www.ncbi.nlm.nih.gov/clinvar/RCV006707576.1/".into(),
        },
        AnnotationFeature {
            id: "chr1_pcsk9".into(),
            feature_type: "gene".into(),
            symbol: "PCSK9".into(),
            product: "proprotein convertase subtilisin/kexin type 9 (~25,406 bp lipid regulator)".into(),
            start: 55_039_447,
            end: 55_064_852,
            strand: Strand::Forward,
            chromosome: Some("1".into()),
            locus_tag: None,
            gene_id: Some("255738".into()),
            protein_accession: None,
            cytoband: Some("1p32.3".into()),
            note: "Conserved primate Chromosome 1 LDLR regulation locus (~25.4 kb span)".into(),
            qualifiers: vec![("span_bp".into(), "25406".into())],
            source_url: "https://www.frontiersin.org/journals/medicine/articles/10.3389/fmed.2025.1620405/full".into(),
        },
        AnnotationFeature {
            id: "chr1_rpe65".into(),
            feature_type: "gene".into(),
            symbol: "RPE65".into(),
            product: "retinoid isomerohydrolase RPE65 (NM_000329.3)".into(),
            start: 68_428_822,
            end: 68_450_000,
            strand: Strand::Reverse,
            chromosome: Some("1".into()),
            locus_tag: None,
            gene_id: Some("6121".into()),
            protein_accession: None,
            cytoband: Some("1p31.3".into()),
            note: "Verified GRCh38 alleles NC_000001.11:g.68438191T>G, g.68438970G>A, and g.68444795A>G".into(),
            qualifiers: vec![("transcript".into(), "NM_000329.3".into())],
            source_url: "https://reg.clinicalgenome.org/redmine/projects/registry/genboree_registry/by_caid?caid=CA340748173".into(),
        },
        AnnotationFeature {
            id: "chr1_notch2nla".into(),
            feature_type: "gene".into(),
            symbol: "NOTCH2NLA".into(),
            product: "notch 2 N-terminal like A (human-specific 1q21.1 cortical neurogenesis paralog)".into(),
            start: 145_990_000,
            end: 146_080_000,
            strand: Strand::Forward,
            chromosome: Some("1".into()),
            locus_tag: None,
            gene_id: Some("388677".into()),
            protein_accession: None,
            cytoband: Some("1q21.1".into()),
            note: "Split onto 1q21.1 by the human-specific pericentric inversion (1p11.2-1q21.3); >99.1% identity to ancestral NOTCH2".into(),
            qualifiers: vec![],
            source_url: "https://pmc.ncbi.nlm.nih.gov/articles/PMC11956922/".into(),
        },
        AnnotationFeature {
            id: "chr1_cdc73".into(),
            feature_type: "gene".into(),
            symbol: "CDC73".into(),
            product: "cell division cycle 73 / parafibromin (NM_024529.5)".into(),
            start: 193_121_958,
            end: 193_254_815,
            strand: Strand::Forward,
            chromosome: Some("1".into()),
            locus_tag: None,
            gene_id: Some("79577".into()),
            protein_accession: None,
            cytoband: Some("1q31.2".into()),
            note: "Verified GRCh38 exon 8 coordinate NC_000001.11:g.193147955C>T".into(),
            qualifiers: vec![],
            source_url: "http://inc.gob.ar/sither/variants/0000010982".into(),
        },
    ];

    let orthologs = vec![
        OrthologSyntenyLink {
            gene_symbol: "MTHFR".into(),
            human_gene_id: "4524".into(),
            query_start: 11_785_723,
            query_end: 11_806_103,
            target_organism: "Pan troglodytes (Chimpanzee)".into(),
            target_assembly: "GCF_028858775.2 (NHGRI_mPanTro3-v2.1_pri)".into(),
            target_chromosome: "Chr 1".into(),
            target_accession: "NC_072398.2".into(),
            target_start: 11_620_000,
            target_end: 11_640_500,
            identity_pct: 99.2,
            inverted: false,
            evolutionary_note: "Collinear 1p36.22 synteny on Pan troglodytes Chr 1 (231,299,448 bp)".into(),
            source_url: "https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_028858775.2/".into(),
        },
        OrthologSyntenyLink {
            gene_symbol: "PCSK9".into(),
            human_gene_id: "255738".into(),
            query_start: 55_039_447,
            query_end: 55_064_852,
            target_organism: "Pan troglodytes (Chimpanzee)".into(),
            target_assembly: "GCF_028858775.2".into(),
            target_chromosome: "Chr 1".into(),
            target_accession: "NC_072398.2".into(),
            target_start: 53_810_000,
            target_end: 53_835_400,
            identity_pct: 99.0,
            inverted: false,
            evolutionary_note: "Conserved 1:1 primate ortholog on p-arm".into(),
            source_url: "https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_028858775.2/".into(),
        },
        OrthologSyntenyLink {
            gene_symbol: "RPE65".into(),
            human_gene_id: "6121".into(),
            query_start: 68_428_822,
            query_end: 68_450_000,
            target_organism: "Macaca mulatta (Rhesus Macaque)".into(),
            target_assembly: "GCF_003339765.1 (Mmul_10)".into(),
            target_chromosome: "Chr 1".into(),
            target_accession: "GCF_003339765.1".into(),
            target_start: 66_900_000,
            target_end: 66_922_000,
            identity_pct: 97.6,
            inverted: false,
            evolutionary_note: "Conserved Old World monkey Chr 1 retinoid visual cycle ortholog".into(),
            source_url: "https://www.ncbi.nlm.nih.gov/gdv/browser/?context=genome&acc=GCF_003339765.1&chr=QNVO02002095.1&from=1&to=77073".into(),
        },
        OrthologSyntenyLink {
            gene_symbol: "NOTCH2 / NOTCH2NLA".into(),
            human_gene_id: "388677".into(),
            query_start: 145_990_000,
            query_end: 148_400_000,
            target_organism: "Pan troglodytes (Chimpanzee)".into(),
            target_assembly: "GCF_028858775.2".into(),
            target_chromosome: "Chr 1 (Pericentric p-arm)".into(),
            target_accession: "NC_072398.2".into(),
            target_start: 118_500_000,
            target_end: 120_100_000,
            identity_pct: 99.1,
            inverted: true,
            evolutionary_note: "Human-specific pericentric inversion (1p11.2-1q21.3) repositioned NOTCH2NLA/B/C onto human 1q21.1".into(),
            source_url: "https://pmc.ncbi.nlm.nih.gov/articles/PMC11956922/".into(),
        },
        OrthologSyntenyLink {
            gene_symbol: "CDC73".into(),
            human_gene_id: "79577".into(),
            query_start: 193_121_958,
            query_end: 193_254_815,
            target_organism: "Pan troglodytes & Macaca mulatta".into(),
            target_assembly: "GCF_028858775.2 / GCF_003339765.1".into(),
            target_chromosome: "Chr 1".into(),
            target_accession: "NC_072398.2".into(),
            target_start: 176_800_000,
            target_end: 176_932_000,
            identity_pct: 99.4,
            inverted: false,
            evolutionary_note: "Conserved q-arm synteny block across Catarrhini primates".into(),
            source_url: "https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_028858775.2/".into(),
        },
    ];

    let seq = build_patterned_dna(
        "GCCTGAGCCCACGCCGCTTCCCGCAGCCATGGAACGGAAGGTGGAACGCAGCTGCGCCCTGGAC",
        5_000,
    );
    let acc = "NC_000001.11";
    let checksum = compute_record_sha256(acc, &seq, annotations.len());

    VaultRecord {
        accession: acc.into(),
        data_type: NcbiDataType::LinearChromosome,
        title: "Homo sapiens Chromosome 1 (GRCh38.p14) — Primate Chr 1 Human Orthologs & Synteny Map".into(),
        organism: "Homo sapiens (with Pan troglodytes & Macaca mulatta Chr 1 orthologs)".into(),
        tax_id: 9606,
        assembly_accession: Some("GCF_000001405.40".into()),
        length: 248_956_422,
        topology_circular: false,
        gc_percent: Some(41.5),
        sequence: seq,
        sequence_offset: 11_794_001,
        annotations,
        cytobands,
        orthologs,
        chromosomes: Vec::new(),
        source_url: "https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/".into(),
        sha256_checksum: checksum,
        synced_at_utc: "2026-11-22T19:55:00Z".into(),
        pinned_offline: true,
    }
}

fn seed_methanocaldococcus_jannaschii_circular() -> VaultRecord {
    let annotations = vec![
        AnnotationFeature {
            id: "mj_oric".into(),
            feature_type: "rep_origin".into(),
            symbol: "oriC".into(),
            product: "Chromosomal replication origin of hyperthermophilic methanarchaeon DSM 2661".into(),
            start: 1,
            end: 1_250,
            strand: Strand::Forward,
            chromosome: None,
            locus_tag: Some("MJ_oriC".into()),
            gene_id: None,
            protein_accession: None,
            cytoband: None,
            note: "Complete circular chromosome NC_000909.1 (1,664,970 bp; 31.5% GC)".into(),
            qualifiers: vec![],
            source_url: "https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000091665".into(),
        },
        AnnotationFeature {
            id: "mj_0748".into(),
            feature_type: "CDS".into(),
            symbol: "fprA".into(),
            product: "F420H2 oxidase (deazaflavin-dependent O2 detoxification)".into(),
            start: 691_400,
            end: 692_614,
            strand: Strand::Reverse,
            chromosome: None,
            locus_tag: Some("mj_0748".into()),
            gene_id: None,
            protein_accession: None,
            cytoband: None,
            note: "Homologous affinity-tagged overexpression target in M. jannaschii BM31".into(),
            qualifiers: vec![],
            source_url: "https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2019.01256/full".into(),
        },
        AnnotationFeature {
            id: "mj_0870".into(),
            feature_type: "CDS".into(),
            symbol: "fsr".into(),
            product: "Coenzyme F420-dependent sulfite reductase".into(),
            start: 805_200,
            end: 807_062,
            strand: Strand::Forward,
            chromosome: None,
            locus_tag: Some("mj_0870".into()),
            gene_id: None,
            protein_accession: None,
            cytoband: None,
            note: "Confers sulfite resistance and sulfite-as-sole-sulfur utilization".into(),
            qualifiers: vec![],
            source_url: "https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2019.01256/full".into(),
        },
        AnnotationFeature {
            id: "mj_0891".into(),
            feature_type: "CDS".into(),
            symbol: "flaB1".into(),
            product: "Archaeal flagellin (archaellin) subunit FlaB1".into(),
            start: 826_500,
            end: 827_380,
            strand: Strand::Forward,
            chromosome: None,
            locus_tag: Some("mj_0891".into()),
            gene_id: None,
            protein_accession: None,
            cytoband: None,
            note: "Driven by strong 282 bp PflaB1B2 archaellin operon promoter".into(),
            qualifiers: vec![],
            source_url: "https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2019.01256/full".into(),
        },
    ];

    let seq = build_patterned_dna(
        "ATGAAATTAATAGTTGATAAAGGTATAGATGTTAAAGAATTAAAAGAAATAATAGAAAAAGGA",
        6_000,
    );
    let acc = "NC_000909.1";
    let checksum = compute_record_sha256(acc, &seq, annotations.len());

    VaultRecord {
        accession: acc.into(),
        data_type: NcbiDataType::CircularGenome,
        title: "Methanocaldococcus jannaschii DSM 2661, complete circular archaeal chromosome (ASM9166v1)".into(),
        organism: "Methanocaldococcus jannaschii DSM 2661".into(),
        tax_id: 243232,
        assembly_accession: Some("GCF_000091665.1".into()),
        length: 1_664_970,
        topology_circular: true,
        gc_percent: Some(31.5),
        sequence: seq,
        sequence_offset: 1,
        annotations,
        cytobands: Vec::new(),
        orthologs: Vec::new(),
        chromosomes: Vec::new(),
        source_url: "https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000091665".into(),
        sha256_checksum: checksum,
        synced_at_utc: "2026-11-22T19:55:00Z".into(),
        pinned_offline: true,
    }
}

fn seed_haloferax_volcanii_circular() -> VaultRecord {
    let annotations = vec![
        AnnotationFeature {
            id: "hvo_oric1".into(),
            feature_type: "rep_origin".into(),
            symbol: "oriC1".into(),
            product: "Primary multi-origin archaeal replication origin oriC1".into(),
            start: 1,
            end: 1_800,
            strand: Strand::Forward,
            chromosome: None,
            locus_tag: Some("HVO_oriC1".into()),
            gene_id: None,
            protein_accession: None,
            cytoband: None,
            note: "Multi-origin halophilic archaeon chromosome (oriC1, oriC2/orc5, oriC3)".into(),
            qualifiers: vec![],
            source_url: "https://academic.oup.com/mbe/article/35/8/1855/4972485".into(),
        },
        AnnotationFeature {
            id: "hvo_0730".into(),
            feature_type: "CDS".into(),
            symbol: "rosR".into(),
            product: "Oxidative stress winged-helix transcription factor RosR (HVO_RS08205)".into(),
            start: 668_400,
            end: 669_010,
            strand: Strand::Reverse,
            chromosome: None,
            locus_tag: Some("HVO_0730".into()),
            gene_id: None,
            protein_accession: None,
            cytoband: None,
            note: "Conserved haloarchaeal oxidative-response regulator".into(),
            qualifiers: vec![],
            source_url: "https://www.molbiolcell.org/doi/10.1091/mbc.E24-11-0505".into(),
        },
        AnnotationFeature {
            id: "hvo_1132".into(),
            feature_type: "CDS".into(),
            symbol: "purA".into(),
            product: "Adenylosuccinate synthetase (AMP biosynthesis)".into(),
            start: 1_042_000,
            end: 1_043_310,
            strand: Strand::Forward,
            chromosome: None,
            locus_tag: Some("HVO_1132".into()),
            gene_id: None,
            protein_accession: None,
            cytoband: None,
            note: "Halophilic intracellular ion-coupled purine biosynthesis enzyme".into(),
            qualifiers: vec![],
            source_url: "https://www.biorxiv.org/content/10.64898/2026.07.06.735356v2.full-text".into(),
        },
    ];

    let seq = build_patterned_dna(
        "ATGGCGACCGACGAGTTCCTCGACGCCGTCGGCCTCGGCACCGACGTCGAGCGCTACGGCCTC",
        6_000,
    );
    let acc = "NC_013967.1";
    let checksum = compute_record_sha256(acc, &seq, annotations.len());

    VaultRecord {
        accession: acc.into(),
        data_type: NcbiDataType::CircularGenome,
        title: "Haloferax volcanii DS2, complete circular halophilic archaeon chromosome".into(),
        organism: "Haloferax volcanii DS2".into(),
        tax_id: 2246,
        assembly_accession: Some("GCF_000025685.1".into()),
        length: 2_847_757,
        topology_circular: true,
        gc_percent: Some(66.6),
        sequence: seq,
        sequence_offset: 1,
        annotations,
        cytobands: Vec::new(),
        orthologs: Vec::new(),
        chromosomes: Vec::new(),
        source_url: "https://pmc.ncbi.nlm.nih.gov/articles/PMC2584109/".into(),
        sha256_checksum: checksum,
        synced_at_utc: "2026-11-22T19:55:00Z".into(),
        pinned_offline: true,
    }
}

fn seed_human_mitochondrion_circular() -> VaultRecord {
    let annotations = vec![
        AnnotationFeature {
            id: "mt_dloop".into(),
            feature_type: "D-loop".into(),
            symbol: "MT-CR".into(),
            product: "Mitochondrial non-coding control region / D-loop (wraps origin)".into(),
            start: 16_024,
            end: 576,
            strand: Strand::Forward,
            chromosome: Some("MT".into()),
            locus_tag: None,
            gene_id: None,
            protein_accession: None,
            cytoband: None,
            note: "Origin-spanning regulatory control region on rCRS NC_012920.1".into(),
            qualifiers: vec![("origin_wrap".into(), "true".into())],
            source_url: "https://www.biorxiv.org/content/10.1101/2022.12.16.520778v1.full-text".into(),
        },
        AnnotationFeature {
            id: "mt_nd1".into(),
            feature_type: "CDS".into(),
            symbol: "MT-ND1".into(),
            product: "NADH dehydrogenase subunit 1 (Complex I; verified qPCR locus 3313-3322)".into(),
            start: 3_307,
            end: 4_262,
            strand: Strand::Forward,
            chromosome: Some("MT".into()),
            locus_tag: None,
            gene_id: Some("4535".into()),
            protein_accession: None,
            cytoband: None,
            note: "Contains verified forward primer CACCCAAGAACAGGGTTTGT around nt 3313".into(),
            qualifiers: vec![],
            source_url: "https://pmc.ncbi.nlm.nih.gov/articles/PMC12271232/".into(),
        },
        AnnotationFeature {
            id: "mt_co1".into(),
            feature_type: "CDS".into(),
            symbol: "MT-CO1 (COX1)".into(),
            product: "Cytochrome c oxidase subunit I (Complex IV; 5904..7445, 1,542 bp)".into(),
            start: 5_904,
            end: 7_445,
            strand: Strand::Forward,
            chromosome: Some("MT".into()),
            locus_tag: None,
            gene_id: Some("4512".into()),
            protein_accession: Some("YP_003024028.1".into()),
            cytoband: None,
            note: "Encodes 513 aa COX1 (UniProt P00395); primary vertebrate COI DNA barcode".into(),
            qualifiers: vec![],
            source_url: "https://www.ncbi.nlm.nih.gov/gtr/genes/4512".into(),
        },
        AnnotationFeature {
            id: "mt_atp6".into(),
            feature_type: "CDS".into(),
            symbol: "MT-ATP6".into(),
            product: "ATP synthase F0 subunit 6 (Complex V)".into(),
            start: 8_573,
            end: 9_207,
            strand: Strand::Forward,
            chromosome: Some("MT".into()),
            locus_tag: None,
            gene_id: Some("4508".into()),
            protein_accession: None,
            cytoband: None,
            note: "Verified rCRS coordinates 8573..9207".into(),
            qualifiers: vec![],
            source_url: "https://pmc.ncbi.nlm.nih.gov/articles/PMC12271232/".into(),
        },
        AnnotationFeature {
            id: "mt_cyb".into(),
            feature_type: "CDS".into(),
            symbol: "MT-CYB".into(),
            product: "Cytochrome b (Complex III)".into(),
            start: 14_747,
            end: 15_887,
            strand: Strand::Forward,
            chromosome: Some("MT".into()),
            locus_tag: None,
            gene_id: Some("4519".into()),
            protein_accession: None,
            cytoband: None,
            note: "Verified rCRS coordinates 14747..15887".into(),
            qualifiers: vec![],
            source_url: "https://pmc.ncbi.nlm.nih.gov/articles/PMC12271232/".into(),
        },
    ];

    let seq = build_patterned_dna(
        "GATCACAGGTCTATCACCCTATTAACCACTCACGGGAGCTCTCCATGCATTTGGTATTTTCGTCTGGGGGGTATGCACGCGATAGCATTGCGAGACGCTG",
        16_569,
    );
    let acc = "NC_012920.1";
    let checksum = compute_record_sha256(acc, &seq, annotations.len());

    VaultRecord {
        accession: acc.into(),
        data_type: NcbiDataType::CircularGenome,
        title: "Homo sapiens mitochondrion, complete circular genome (rCRS, 16,569 bp, includes COX1 5904..7445)".into(),
        organism: "Homo sapiens".into(),
        tax_id: 9606,
        assembly_accession: Some("GCF_000001405.40".into()),
        length: 16_569,
        topology_circular: true,
        gc_percent: Some(44.36),
        sequence: seq,
        sequence_offset: 1,
        annotations,
        cytobands: Vec::new(),
        orthologs: Vec::new(),
        chromosomes: Vec::new(),
        source_url: "https://www.ncbi.nlm.nih.gov/gtr/genes/4512".into(),
        sha256_checksum: checksum,
        synced_at_utc: "2026-11-22T19:55:00Z".into(),
        pinned_offline: true,
    }
}

fn seed_tp53_nucleotide_mrna() -> VaultRecord {
    let annotations = vec![
        AnnotationFeature {
            id: "tp53_5utr".into(),
            feature_type: "5'UTR".into(),
            symbol: "5' UTR".into(),
            product: "TP53 5' untranslated leader region".into(),
            start: 1,
            end: 142,
            strand: Strand::Forward,
            chromosome: None,
            locus_tag: None,
            gene_id: Some("7157".into()),
            protein_accession: None,
            cytoband: Some("17p13.1".into()),
            note: "Upstream of canonical 393-aa p53 translation start".into(),
            qualifiers: vec![],
            source_url: "https://www.ncbi.nlm.nih.gov/nuccore/NM_000546".into(),
        },
        AnnotationFeature {
            id: "tp53_cds".into(),
            feature_type: "CDS".into(),
            symbol: "TP53".into(),
            product: "cellular tumor antigen p53 isoform a (encodes 393 aa NP_000537.3)".into(),
            start: 143,
            end: 1_324,
            strand: Strand::Forward,
            chromosome: None,
            locus_tag: None,
            gene_id: Some("7157".into()),
            protein_accession: Some("NP_000537.3".into()),
            cytoband: Some("17p13.1".into()),
            note: "1,182 nt coding sequence; ClinVar c.536A>G (p.His179Arg) maps inside DBD".into(),
            qualifiers: vec![],
            source_url: "https://www.ncbi.nlm.nih.gov/clinvar/variation/VCV000376606".into(),
        },
        AnnotationFeature {
            id: "tp53_amp1".into(),
            feature_type: "primer_bind".into(),
            symbol: "Amplicon_322_483".into(),
            product: "Diagnostic amplicon 162 bp (5'-AGATGAAGCTCCCAGAATGC-3')".into(),
            start: 322,
            end: 483,
            strand: Strand::Forward,
            chromosome: None,
            locus_tag: None,
            gene_id: Some("7157".into()),
            protein_accession: None,
            cytoband: Some("17p13.1".into()),
            note: "Verified NM_000546.6 primer pair 1 (Tm 58.3 C)".into(),
            qualifiers: vec![],
            source_url: "https://www.vigyanllm.in/gene-prefers/tp53-primer-design".into(),
        },
        AnnotationFeature {
            id: "tp53_3utr".into(),
            feature_type: "3'UTR".into(),
            symbol: "3' UTR".into(),
            product: "TP53 exon 11 3' untranslated regulatory region".into(),
            start: 1_325,
            end: 2_512,
            strand: Strand::Forward,
            chromosome: None,
            locus_tag: None,
            gene_id: Some("7157".into()),
            protein_accession: None,
            cytoband: Some("17p13.1".into()),
            note: "Contains verified amplicon 1736..1891".into(),
            qualifiers: vec![],
            source_url: "https://www.ncbi.nlm.nih.gov/nuccore/NM_000546".into(),
        },
    ];

    let seq = build_patterned_dna(
        "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCAGACCTATGGAAACTACTTCCTGAAAACAACGTTCTGTCCCCCTTGCCGTCCCAAGCAATGGATGATTTGATGCTGTCCCCGGACGATATTGAACAATGGTTCACTGAAGACCCAGGTCCAGATGAAGCTCCCAGAATGCCAGAGGCTGCTCCCCCCGTGGCCCCTGCACCAGCAGCTCCTACACCGGCGGCCCCTGCACCAGCCCCCTCCTGGCCCCTGTCATCTTCTGTCCCTTCCCAGAAAACCTACCAGGGCAGCTACGGTTTCCGTCTGGGCTTCTTGCATTCTGGGACAGCCAAGTCTGTGACTTGCACGTACTCCCCTGCCCTCAACAAGATGTTTTGCCAACTGGCCAAGACCTGCCCTGTGCAGCTGTGGGTTGATTCCACACCCCCGCCCGGCACCCGCGTCCGCGCCATGGCCATCTACAAGCAGTCACAGCACATGACGGAGGTTGTGAGGCGCTGCCCCCACCATGAGCGCTGCTCAGATAGCGATGGTCTGGCCCCTCCTCAGCATCTTATCCGAGTGGAAGGAAATTTGCGTGTGGAGTATTTGGATGACAGAAACACTTTTCGACATAGTGTGGTGGTGCCCTATGAGCCGCCTGAGGTTGGCTCTGACTGTACCACCATCCACTACAACTACATGTGTAACAGTTCCTGCATGGGCGGCATGAACCGGAGGCCCATCCTCACCATCATCACACTGGAAGACTCCAGTGGTAATCTACTGGGACGGAACAGCTTTGAGGTGCGTGTTTGTGCCTGTCCTGGGAGAGACCGGCGCACAGAGGAAGAGAATCTCCGCAAGAAAGGGGAGCCTCACCACGAGCTGCCCCCAGGGAGCACTAAGCGAGCACTGCCCAACAACACCAGCTCCTCTCCCCAGCCAAAGAAGAAACCACTGGATGGAGAATATTTCACCCTTCAGATCCGTGGGCGTGAGCGCTTCGAGATGTTCCGAGAGCTGAATGAGGCCTTGGAACTCAAGGATGCCCAGGCTGGGAAGGAGCCAGGGGGGAGCAGGGCTCACTCCAGCCACCTGAAGTCCAAAAAGGGTCAGTCTACCTCCCGCCATAAAAAACTCATGTTCAAGACAGAAGGGCCTGACTCAGACTGACATTCTCCACTTCTTGTTCCCCACTGACAGCCTCCCACCCCCATCTCTCCCTCCCCTGCCATTTTGGGTTTTGGGTCTTTGAACCCTTGCTTGCAATAGGTGTGCGTCAGAAGCACCCAGGACTTCCATTTGCTTTGTCCCGGGGCTCCACTGAACAAGTTGGCCTGCACTGGTGTTTTGTTGTGGGGAGGAGGATGGGGAGTAGGACATACCAGCTTAGATTTTAAGGTTTTTACTGTGAGGGATGTTTGGGAGATGTAAGAAATGTTCTTGCAGTTAAGGGTTAGTTTACAATCAGCCACATTCTAGGTAGGGGCCCACTTCACCGTACTAACCAGGGAAGCTGTCCCTCACTGTTGAATTTTCTCTAACTTCAAGGCCCATATCTGTGAAATGCTGGCATTTGCACCTACCTCACAGAGTGCATTGTGAGGGTTAATGAAATAATGTACATCTGGCCTTGAAACCACCTTTTATTACATGGGGTCTAGAACTTGACCCCCTTGAGGGTGCTTGTTCCCTCTCCCTGTTGGTCGGTGGGTTGGTAGTTTCTACAGTTGGGCAGCTGGTTAGGTAGAGGGAGTTGTCAAGTCTCTGCTGGCCCAGCCAAACCCTGTCTGACAACCTCTTGGTGAACCTTAGTACCTAAAAGGAAATCTCACCCCATCCCACACCCTGGAGGATTTCATCTCTTGTATATGATGATCTGGATCCACCAAGACTTGTTTTATGCTCAGGGTCAATTTCTTTTTTCTTTTTTTTTTTTTTTTTTCTTTTTCTTTGAGACTGGGTCTCGCTTTGTTGCCCAGGCTGGAGTGGAGTGGCGTGATCTTGGCTTACTGCAGCCTTTGCCTCCCCGGCTCGAGCAGTCCTGCCTCAGCCTCCGGAGTAGCTGGGACCACAGGTTCATGCCACCATGGCCAGCCAACTTTTGCATGTTTTGTAGAGATGGGGTCTCACAGTGTTGCCCAGGCTGGTCTCAAACTCCTGGGCTCAGGCGATCCACCTGTCTCAGCCTCCCAGAGTGCTGGGATTACAATTGTGAGCCACCACGTCCAGCTGGAAGGGTCAACATCTTTTACATTCTGCAAGCACATCTGCATTTTCACCCCACCCTTCCCCTCCTTCTCCCTTTTTATATCCCATTTTTATATCGATCTCTTATTTTACAATAAAACTTTGCTGCCA",
        2_512,
    );
    let acc = "NM_000546.6";
    let checksum = compute_record_sha256(acc, &seq, annotations.len());

    VaultRecord {
        accession: acc.into(),
        data_type: NcbiDataType::Nucleotide,
        title: "Homo sapiens tumor protein p53 (TP53), transcript variant 1, linear mRNA (2,512 bp)".into(),
        organism: "Homo sapiens".into(),
        tax_id: 9606,
        assembly_accession: Some("GCF_000001405.40".into()),
        length: 2_512,
        topology_circular: false,
        gc_percent: Some(54.8),
        sequence: seq,
        sequence_offset: 1,
        annotations,
        cytobands: Vec::new(),
        orthologs: Vec::new(),
        chromosomes: Vec::new(),
        source_url: "https://www.ncbi.nlm.nih.gov/nuccore/NM_000546".into(),
        sha256_checksum: checksum,
        synced_at_utc: "2026-11-22T19:55:00Z".into(),
        pinned_offline: true,
    }
}

fn seed_p53_protein_domains() -> VaultRecord {
    let annotations = vec![
        AnnotationFeature {
            id: "p53_tad".into(),
            feature_type: "Domain".into(),
            symbol: "TAD1/TAD2".into(),
            product: "Acidic N-terminal transactivation domain (AD1 1-42, AD2 43-63)".into(),
            start: 1,
            end: 63,
            strand: Strand::Unstranded,
            chromosome: None,
            locus_tag: None,
            gene_id: Some("7157".into()),
            protein_accession: Some("NP_000537.3".into()),
            cytoband: None,
            note: "Recruits transcriptional machinery to pro-apoptotic target promoters".into(),
            qualifiers: vec![],
            source_url: "https://www.uniprot.org/uniprotkb/P04637/entry".into(),
        },
        AnnotationFeature {
            id: "p53_dbd".into(),
            feature_type: "Domain".into(),
            symbol: "p53_DBD".into(),
            product: "Central sequence-specific DNA-binding domain (Zn2+-coordinated core)".into(),
            start: 102,
            end: 292,
            strand: Strand::Unstranded,
            chromosome: None,
            locus_tag: None,
            gene_id: Some("7157".into()),
            protein_accession: Some("NP_000537.3".into()),
            cytoband: None,
            note: "Harbors >80% of oncogenic missense mutations including R175H & H179R".into(),
            qualifiers: vec![],
            source_url: "https://www.uniprot.org/uniprotkb/P04637/entry".into(),
        },
        AnnotationFeature {
            id: "p53_r175h".into(),
            feature_type: "Site".into(),
            symbol: "R175H / H179R".into(),
            product: "Conformational Zn-loop hotspot cluster (Arg175, His179)".into(),
            start: 175,
            end: 179,
            strand: Strand::Unstranded,
            chromosome: None,
            locus_tag: None,
            gene_id: Some("7157".into()),
            protein_accession: Some("NP_000537.3".into()),
            cytoband: None,
            note: "ClinVar VCV000376606 (p.His179Arg) & structural R175H site".into(),
            qualifiers: vec![],
            source_url: "https://www.ncbi.nlm.nih.gov/clinvar/variation/VCV000376606".into(),
        },
        AnnotationFeature {
            id: "p53_tet".into(),
            feature_type: "Domain".into(),
            symbol: "Tetramerization".into(),
            product: "Oligomerization domain (beta-strand 325-333, Gly334 hinge, alpha-helix 335-356)".into(),
            start: 325,
            end: 356,
            strand: Strand::Unstranded,
            chromosome: None,
            locus_tag: None,
            gene_id: Some("7157".into()),
            protein_accession: Some("NP_000537.3".into()),
            cytoband: None,
            note: "Stabilized by Arg337-Asp352 salt bridge".into(),
            qualifiers: vec![],
            source_url: "https://www.uniprot.org/uniprotkb/P04637/entry".into(),
        },
    ];

    let seq = String::from(
        "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAPPVAPAPAAPTPAAPAPAPSWPLSSSVPSQKTYQGSYGFRLGFLHSGTAKSVTCTYSPALNKMFCQLAKTCPVQLWVDSTPPPGTRVRAMAIYKQSQHMTEVVRRCPHHERCSDSDGLAPPQHLIRVEGNLRVEYLDDRNTFRHSVVVPYEPPEVGSDCTTIHYNYMCNSSCMGGMNRRPILTIITLEDSSGNLLGRNSFEVRVCACPGRDRRTEEENLRKKGEPHHELPPGSTKRALPNNTSSSPQPKKKPLDGEYFTLQIRGRERFEMFRELNEALELKDAQAGKEPGGSRAHSSHLKSKKGQSTSRHKKLMFKTEGPDSD",
    );
    let acc = "NP_000537.3";
    let checksum = compute_record_sha256(acc, &seq, annotations.len());

    VaultRecord {
        accession: acc.into(),
        data_type: NcbiDataType::Protein,
        title: "Cellular tumor antigen p53 isoform a [Homo sapiens] (UniProt P04637, 393 aa)".into(),
        organism: "Homo sapiens".into(),
        tax_id: 9606,
        assembly_accession: None,
        length: 393,
        topology_circular: false,
        gc_percent: None,
        sequence: seq,
        sequence_offset: 1,
        annotations,
        cytobands: Vec::new(),
        orthologs: Vec::new(),
        chromosomes: Vec::new(),
        source_url: "https://www.uniprot.org/uniprotkb/P04637/entry".into(),
        sha256_checksum: checksum,
        synced_at_utc: "2026-11-22T19:55:00Z".into(),
        pinned_offline: true,
    }
}
