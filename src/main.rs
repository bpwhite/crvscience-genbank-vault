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

use clap::{Parser, Subcommand, ValueEnum};
use ncbi_genome_vault::exporter::{
    export_region, format_set_biophysical_audit_csv, format_set_biophysical_audit_json,
    format_set_codon_audit_csv, format_set_codon_audit_json, format_set_kmer_audit_csv,
    format_set_kmer_audit_json, format_set_primer_audit_csv, format_set_primer_audit_json,
    format_set_summary_csv, format_set_summary_json, MultiFastaAlphabetFilter,
    MultiFastaHeaderStyle, MultiFastaOptions,
};
use ncbi_genome_vault::gui::GenomeVaultApp;
use ncbi_genome_vault::icon::app_egui_icon;
use ncbi_genome_vault::models::{
    ExportFormat, NcbiDataType, OfflineVaultBundle, ParsedAccessionEntry, Strand,
};
use ncbi_genome_vault::ncbi_client::NcbiHarvester;
use ncbi_genome_vault::parsers::{parse_accession_list, GeneticCode};
use ncbi_genome_vault::query_router::route_search_query;
use ncbi_genome_vault::seed_catalog::{build_verified_seed_catalog, build_verified_seed_sets};
use ncbi_genome_vault::vault_sqlite::SqliteGenomeVault;
use std::path::PathBuf;

#[cfg(windows)]
#[allow(unsafe_code)]
fn attach_parent_console_if_cli_args() {
    if std::env::args_os().len() > 1 {
        unsafe {
            let _ = windows_sys::Win32::System::Console::AttachConsole(u32::MAX);
        }
    }
}

fn resolve_default_vault_db_path() -> PathBuf {
    directories::ProjectDirs::from("com", "crvscience", "GenBankVault")
        .map(|d| d.data_local_dir().join("genbank_vault.sqlite3"))
        .unwrap_or_else(|| PathBuf::from("genbank_vault.sqlite3"))
}

#[derive(Debug, Clone, Copy, ValueEnum)]
enum CliGate {
    Nucleotide,
    Protein,
    CircularGenome,
    LinearChromosome,
    LinearGenome,
}

impl From<CliGate> for NcbiDataType {
    fn from(val: CliGate) -> Self {
        match val {
            CliGate::Nucleotide => NcbiDataType::Nucleotide,
            CliGate::Protein => NcbiDataType::Protein,
            CliGate::CircularGenome => NcbiDataType::CircularGenome,
            CliGate::LinearChromosome => NcbiDataType::LinearChromosome,
            CliGate::LinearGenome => NcbiDataType::LinearGenome,
        }
    }
}

#[derive(Parser, Debug)]
#[command(
    name = "ncbi-genome-vault",
    version = "1.1.0",
    about = "Native safe-Rust NCBI 5-type gated downloader, accession-list batch importer, Download-to-Set organizer & genome viewer"
)]
struct Cli {
    /// Path to local SQLite WAL vault database (defaults to user-local application data dir)
    #[arg(long)]
    vault_db: Option<PathBuf>,

    /// Optional NCBI Entrez / Datasets v2 API key (raises rate limit from 3 req/s to 10 req/s)
    #[arg(long)]
    api_key: Option<String>,

    /// Render an offscreen 1600x1000 RGBA PNG screenshot without opening a GUI window
    #[arg(long)]
    headless_screenshot: Option<PathBuf>,

    /// Headless screenshot preset view (1 = Linear Chromosome, 2 = Circular Genome, 3 = Set Multi-FASTA)
    #[arg(long, default_value_t = 1)]
    screenshot_view: u8,

    #[command(subcommand)]
    command: Option<Commands>,
}

#[derive(Subcommand, Debug)]
enum Commands {
    /// Launch the interactive native eframe/egui + wgpu 24.0 workstation (default)
    Gui,
    /// Search NCBI (or local offline SQLite vault) and optionally Download All directly to a named Set
    Search {
        query: String,
        #[arg(long)]
        gate: Option<CliGate>,
        #[arg(long, default_value_t = false)]
        offline: bool,
        /// Select all search hits and batch-download them directly into `--to-set`
        #[arg(long, default_value_t = false)]
        download_all: bool,
        /// Target Set name when `--download-all` is enabled (defaults to the query text, e.g. "homo sapiens COX1")
        #[arg(long)]
        to_set: Option<String>,
    },
    /// Import a `.txt` / `.csv` / `.tsv` list of NCBI accessions and download them into a named Set
    ImportList {
        /// Path to file containing NCBI accessions (one per line, CSV, or whitespace-delimited)
        file: PathBuf,
        #[arg(long)]
        gate: Option<CliGate>,
        #[arg(long)]
        set: Option<String>,
        #[arg(long, default_value_t = false)]
        offline: bool,
    },
    /// List saved Sets, export an entire Set as multi-FASTA, or export Set-wide comparative genomic summary metrics (CSV/JSON)
    Sets {
        #[arg(long)]
        export_fasta: Option<String>,
        #[arg(long)]
        output: Option<PathBuf>,
        /// Compute Set-wide comparative genomic summary metrics (min/median/max, N50, GC%, codon tables) for `--summary <SET_NAME>`
        #[arg(long)]
        summary: Option<String>,
        /// Optional JSON output path for `--summary`
        #[arg(long)]
        summary_json: Option<PathBuf>,
        /// Optional CSV output path for `--summary`
        #[arg(long)]
        summary_csv: Option<PathBuf>,
        /// Compute Set-wide k-mer Jaccard similarity & 6-frame ORF audit for `--kmer-audit <SET_NAME>`
        #[arg(long)]
        kmer_audit: Option<String>,
        /// K-mer length (`3..31`, default `11` for nucleotides) for `--kmer-audit`
        #[arg(long, default_value_t = 11)]
        kmer_k: usize,
        /// Optional JSON output path for `--kmer-audit`
        #[arg(long)]
        kmer_json: Option<PathBuf>,
        /// Optional CSV output path for `--kmer-audit`
        #[arg(long)]
        kmer_csv: Option<PathBuf>,
        /// Compute Set-wide Codon Usage Bias (ENC, RSCU), GC1/GC2/GC3, CpG/TpA O/E & GC-skew ori/ter audit
        #[arg(long)]
        codon_audit: Option<String>,
        /// Genetic code for `--codon-audit`: `standard` (Table 1) or `vert-mito` (Table 2)
        #[arg(long, default_value = "standard")]
        codon_table: String,
        /// Optional JSON output path for `--codon-audit`
        #[arg(long)]
        codon_json: Option<PathBuf>,
        /// Optional CSV output path for `--codon-audit`
        #[arg(long)]
        codon_csv: Option<PathBuf>,
        /// Compute Set-wide Protein Physicochemical (MW, pI, GRAVY, Aliphatic Index, TM) & Restriction Digest Audit
        #[arg(long)]
        biophysical_audit: Option<String>,
        /// Optional JSON output path for `--biophysical-audit`
        #[arg(long)]
        biophysical_json: Option<PathBuf>,
        /// Optional CSV output path for `--biophysical-audit`
        #[arg(long)]
        biophysical_csv: Option<PathBuf>,
        /// Compute Set-wide SantaLucia (1998) Nearest-Neighbor PCR Primer & Amplicon QC Audit
        #[arg(long)]
        primer_audit: Option<String>,
        /// Monovalent `[Na+]` concentration in mM for `--primer-audit` (default 50.0 mM)
        #[arg(long, default_value_t = 50.0)]
        primer_na_mm: f64,
        /// Optional JSON output path for `--primer-audit`
        #[arg(long)]
        primer_json: Option<PathBuf>,
        /// Optional CSV output path for `--primer-audit`
        #[arg(long)]
        primer_csv: Option<PathBuf>,
        /// FASTA sequence line wrap width (`0` outputs single unwrapped sequence lines)
        #[arg(long, default_value_t = 70)]
        wrap: usize,
        /// FASTA header style: `rich`, `compact`, or `accession`
        #[arg(long, default_value = "rich")]
        header_style: String,
        /// Sequence alphabet filter: `all`, `nucleotide`, or `protein`
        #[arg(long, default_value = "all")]
        alphabet: String,
    },
    /// Download a single gated NCBI record by accession and pin it into the local SQLite WAL vault
    Download {
        accession: String,
        #[arg(long)]
        gate: CliGate,
        #[arg(long)]
        to_set: Option<String>,
    },
    /// Export a sequence slice [start..end] from a cached genomic or protein record
    ExportRegion {
        accession: String,
        #[arg(long)]
        start: u64,
        #[arg(long)]
        end: u64,
        #[arg(long, default_value_t = false)]
        reverse_complement: bool,
        #[arg(long, default_value = "fasta")]
        format: String,
        #[arg(long)]
        output: Option<PathBuf>,
    },
    /// Run pending offline sync jobs or import/export portable JSON vault bundles
    Sync {
        #[arg(long)]
        export_bundle: Option<PathBuf>,
        #[arg(long)]
        import_bundle: Option<PathBuf>,
    },
}

fn main() -> anyhow::Result<()> {
    #[cfg(windows)]
    attach_parent_console_if_cli_args();

    let cli = Cli::parse();
    if let Some(out_path) = cli.headless_screenshot {
        ncbi_genome_vault::gui::render_headless_screenshot(&out_path, cli.screenshot_view)
            .map_err(|e| anyhow::anyhow!(e.to_string()))?;
        return Ok(());
    }
    let vault_db = cli.vault_db.unwrap_or_else(resolve_default_vault_db_path);
    if let Some(parent) = vault_db.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let vault = SqliteGenomeVault::open(&vault_db)
        .map_err(|e| anyhow::anyhow!(e))?;
    let baseline = build_verified_seed_catalog();
    let seed_sets = build_verified_seed_sets();
    let _ = vault
        .ensure_baseline_seeded(&baseline, &seed_sets)
        .map_err(|e| anyhow::anyhow!(e))?;

    match cli.command.unwrap_or(Commands::Gui) {
        Commands::Gui => {
            let native_options = eframe::NativeOptions {
                renderer: eframe::Renderer::Wgpu,
                viewport: egui::ViewportBuilder::default()
                    .with_inner_size([1460.0, 900.0])
                    .with_min_inner_size([1024.0, 680.0])
                    .with_title("GenBankVault v1.1.0 — Safe-Rust NCBI 5-Gate Downloader, Sets & Genome Viewer")
                    .with_icon(app_egui_icon()),
                ..Default::default()
            };
            eframe::run_native(
                "GenBankVault",
                native_options,
                Box::new(|_cc| Ok(Box::new(GenomeVaultApp::new(vault, cli.api_key)))),
            )
            .map_err(|e| anyhow::anyhow!("eframe error: {}", e))?;
        }
        Commands::Search {
            query,
            gate,
            offline,
            download_all,
            to_set,
        } => {
            let locked = gate.map(NcbiDataType::from);
            let routed = route_search_query(&query, locked);
            println!(
                "Routed Query => Gate: {} | DB: {} | Term: {}",
                routed.effective_gate.label(),
                routed.esearch_db,
                routed.esearch_term
            );
            let local = vault
                .search_offline(&query, locked)
                .map_err(|e| anyhow::anyhow!(e))?;
            println!("Local SQLite Vault Matches ({}):", local.len());
            let mut batch_entries: Vec<ParsedAccessionEntry> = local
                .iter()
                .map(|r| ParsedAccessionEntry {
                    accession: r.accession.clone(),
                    inferred_gate: r.data_type,
                    label_hint: Some(r.title.clone()),
                })
                .collect();
            for r in &local {
                println!(
                    "  [OFFLINE] {} ({}) — {} [{}]",
                    r.accession,
                    r.data_type.label(),
                    r.title,
                    r.length
                );
            }
            let mut harvester = NcbiHarvester::new(cli.api_key);
            if !offline {
                match harvester.search_gated(&query, Some(routed.effective_gate), 15) {
                    Ok(hits) => {
                        println!("Live NCBI Matches ({}):", hits.len());
                        for h in hits {
                            println!(
                                "  [LIVE] {} — {} ({}) <{}>",
                                h.accession, h.title, h.organism, h.source_url
                            );
                            if !batch_entries.iter().any(|e| e.accession == h.accession) {
                                batch_entries.push(ParsedAccessionEntry {
                                    accession: h.accession,
                                    inferred_gate: h.gated_type,
                                    label_hint: Some(h.title),
                                });
                            }
                        }
                    }
                    Err(e) => eprintln!("Live NCBI query skipped/offline: {}", e),
                }
            }
            if download_all || to_set.is_some() {
                let set_name = to_set.unwrap_or_else(|| query.clone());
                let (saved_set, ok_n, q_n) = vault
                    .download_entries_to_set(
                        &batch_entries,
                        &set_name,
                        &query,
                        offline,
                        &mut harvester,
                    )
                    .map_err(|e| anyhow::anyhow!(e))?;
                println!(
                    "Saved {} accession(s) into Set '{}' ({} cached/downloaded, {} queued offline).",
                    saved_set.member_accessions.len(),
                    saved_set.name,
                    ok_n,
                    q_n
                );
            }
        }
        Commands::ImportList {
            file,
            gate,
            set,
            offline,
        } => {
            let raw = std::fs::read_to_string(&file)?;
            let entries = parse_accession_list(&raw, gate.map(NcbiDataType::from));
            if entries.is_empty() {
                anyhow::bail!("No valid NCBI accessions found in {:?}", file);
            }
            let set_name = set.unwrap_or_else(|| {
                file.file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("Imported Accession Set")
                    .to_string()
            });
            let mut harvester = NcbiHarvester::new(cli.api_key);
            let (saved_set, ok_n, q_n) = vault
                .download_entries_to_set(
                    &entries,
                    &set_name,
                    &format!("file:{:?}", file),
                    offline,
                    &mut harvester,
                )
                .map_err(|e| anyhow::anyhow!(e))?;
            println!(
                "Imported {} accession(s) from {:?} into Set '{}' ({} downloaded/cached, {} queued offline).",
                saved_set.member_accessions.len(),
                file,
                saved_set.name,
                ok_n,
                q_n
            );
        }
        Commands::Sets {
            export_fasta,
            output,
            summary,
            summary_json,
            summary_csv,
            kmer_audit,
            kmer_k,
            kmer_json,
            kmer_csv,
            codon_audit,
            codon_table,
            codon_json,
            codon_csv,
            biophysical_audit,
            biophysical_json,
            biophysical_csv,
            primer_audit,
            primer_na_mm,
            primer_json,
            primer_csv,
            wrap,
            header_style,
            alphabet,
        } => {
            if let Some(set_name) = primer_audit {
                let audit = vault
                    .build_set_primer_audit(&set_name, primer_na_mm, 250.0)
                    .map_err(|e| anyhow::anyhow!(e))?;
                let json_txt =
                    format_set_primer_audit_json(&audit).map_err(|e| anyhow::anyhow!(e))?;
                let csv_txt = format_set_primer_audit_csv(&audit);
                if let Some(ref jp) = primer_json {
                    std::fs::write(jp, &json_txt)?;
                    println!("Saved Set Primer & NN-Tm Audit JSON -> {:?}", jp);
                }
                if let Some(ref cp) = primer_csv {
                    std::fs::write(cp, &csv_txt)?;
                    println!("Saved Set Primer & NN-Tm Audit CSV -> {:?}", cp);
                }
                if primer_json.is_none() && primer_csv.is_none() {
                    println!("{}", json_txt);
                }
            } else if let Some(set_name) = biophysical_audit {
                let code = match codon_table.trim().to_ascii_lowercase().as_str() {
                    "vert-mito" | "vert_mito" | "mito" | "2" | "table2" => {
                        GeneticCode::VertebrateMitochondrial
                    }
                    _ => GeneticCode::Standard,
                };
                let audit = vault
                    .build_set_biophysical_audit(&set_name, code)
                    .map_err(|e| anyhow::anyhow!(e))?;
                let json_txt =
                    format_set_biophysical_audit_json(&audit).map_err(|e| anyhow::anyhow!(e))?;
                let csv_txt = format_set_biophysical_audit_csv(&audit);
                if let Some(ref jp) = biophysical_json {
                    std::fs::write(jp, &json_txt)?;
                    println!("Saved Set Biophysical & Restriction Audit JSON -> {:?}", jp);
                }
                if let Some(ref cp) = biophysical_csv {
                    std::fs::write(cp, &csv_txt)?;
                    println!("Saved Set Biophysical & Restriction Audit CSV -> {:?}", cp);
                }
                if biophysical_json.is_none() && biophysical_csv.is_none() {
                    println!("{}", json_txt);
                }
            } else if let Some(set_name) = codon_audit {
                let code = match codon_table.trim().to_ascii_lowercase().as_str() {
                    "vert-mito" | "vert_mito" | "mito" | "2" | "table2" => {
                        GeneticCode::VertebrateMitochondrial
                    }
                    _ => GeneticCode::Standard,
                };
                let audit = vault
                    .build_set_codon_usage_audit(&set_name, code)
                    .map_err(|e| anyhow::anyhow!(e))?;
                let json_txt =
                    format_set_codon_audit_json(&audit).map_err(|e| anyhow::anyhow!(e))?;
                let csv_txt = format_set_codon_audit_csv(&audit);
                if let Some(ref jp) = codon_json {
                    std::fs::write(jp, &json_txt)?;
                    println!("Saved Set Codon & CpG Audit JSON -> {:?}", jp);
                }
                if let Some(ref cp) = codon_csv {
                    std::fs::write(cp, &csv_txt)?;
                    println!("Saved Set Codon & CpG Audit CSV -> {:?}", cp);
                }
                if codon_json.is_none() && codon_csv.is_none() {
                    println!("{}", json_txt);
                }
            } else if let Some(set_name) = kmer_audit {
                let audit = vault
                    .build_set_kmer_audit(&set_name, kmer_k, 0.90)
                    .map_err(|e| anyhow::anyhow!(e))?;
                let json_txt =
                    format_set_kmer_audit_json(&audit).map_err(|e| anyhow::anyhow!(e))?;
                let csv_txt = format_set_kmer_audit_csv(&audit);
                if let Some(ref jp) = kmer_json {
                    std::fs::write(jp, &json_txt)?;
                    println!("Saved Set K-mer & ORF Audit JSON -> {:?}", jp);
                }
                if let Some(ref cp) = kmer_csv {
                    std::fs::write(cp, &csv_txt)?;
                    println!("Saved Set K-mer & ORF Audit CSV -> {:?}", cp);
                }
                if kmer_json.is_none() && kmer_csv.is_none() {
                    println!("{}", json_txt);
                }
            } else if let Some(set_name) = summary {
                let sum = vault
                    .build_set_genomic_summary(&set_name)
                    .map_err(|e| anyhow::anyhow!(e))?;
                let json_txt =
                    format_set_summary_json(&sum).map_err(|e| anyhow::anyhow!(e))?;
                let csv_txt = format_set_summary_csv(&sum);
                if let Some(ref jp) = summary_json {
                    std::fs::write(jp, &json_txt)?;
                    println!("Saved Set Genomic Summary JSON -> {:?}", jp);
                }
                if let Some(ref cp) = summary_csv {
                    std::fs::write(cp, &csv_txt)?;
                    println!("Saved Set Genomic Summary CSV -> {:?}", cp);
                }
                if summary_json.is_none() && summary_csv.is_none() {
                    println!("{}", json_txt);
                }
            } else if let Some(set_name) = export_fasta {
                let parsed_header = match header_style.trim().to_ascii_lowercase().as_str() {
                    "compact" => MultiFastaHeaderStyle::Compact,
                    "accession" | "accession-only" | "accession_only" => {
                        MultiFastaHeaderStyle::AccessionOnly
                    }
                    _ => MultiFastaHeaderStyle::Rich,
                };
                let parsed_alphabet = match alphabet.trim().to_ascii_lowercase().as_str() {
                    "nucleotide" | "dna" | "rna" => MultiFastaAlphabetFilter::NucleotideOnly,
                    "protein" | "aa" => MultiFastaAlphabetFilter::ProteinOnly,
                    _ => MultiFastaAlphabetFilter::All,
                };
                let opts = MultiFastaOptions {
                    wrap_width: wrap,
                    header_style: parsed_header,
                    alphabet_filter: parsed_alphabet,
                    ..Default::default()
                };
                let report = vault
                    .build_set_multifasta_report(&set_name, &opts)
                    .map_err(|e| anyhow::anyhow!(e))?;
                if let Some(out_path) = output {
                    std::fs::write(&out_path, &report.combined_fasta)?;
                    println!(
                        "Exported Set '{}' multi-FASTA ({} records, {} residues) to {:?}",
                        set_name,
                        report.entries.len(),
                        report.total_cached_residues,
                        out_path
                    );
                } else {
                    print!("{}", report.combined_fasta);
                }
            } else {
                let sets = vault.list_sets().map_err(|e| anyhow::anyhow!(e))?;
                println!("Saved Vault Sets ({}):", sets.len());
                for s in sets {
                    println!(
                        "  - {} ({} records, origin: '{}'): {}",
                        s.name,
                        s.member_accessions.len(),
                        s.query_origin,
                        s.member_accessions.join(", ")
                    );
                }
            }
        }
        Commands::Download {
            accession,
            gate,
            to_set,
        } => {
            let mut harvester = NcbiHarvester::new(cli.api_key);
            let target_gate: NcbiDataType = gate.into();
            let rec = harvester
                .download_gated_record(&accession, target_gate, None)
                .map_err(|e| anyhow::anyhow!(e))?;
            vault.upsert_record(&rec).map_err(|e| anyhow::anyhow!(e))?;
            if let Some(set_name) = to_set {
                vault
                    .upsert_set(&set_name, &accession, &[rec.accession.clone()])
                    .map_err(|e| anyhow::anyhow!(e))?;
            }
            println!(
                "Saved {} ({}, len={}) to SQLite vault {:?} [SHA256: {}]",
                rec.accession,
                rec.data_type.label(),
                rec.length,
                vault_db,
                rec.sha256_checksum
            );
        }
        Commands::ExportRegion {
            accession,
            start,
            end,
            reverse_complement,
            format,
            output,
        } => {
            let rec = vault
                .get_record(&accession)
                .map_err(|e| anyhow::anyhow!(e))?
                .ok_or_else(|| anyhow::anyhow!("Accession {} not found in local vault", accession))?;
            let fmt = match format.to_lowercase().as_str() {
                "gbk" | "genbank" => ExportFormat::GenBankSlice,
                "gff" | "gff3" => ExportFormat::Gff3,
                _ => ExportFormat::Fasta,
            };
            let strand = if reverse_complement {
                Strand::Reverse
            } else {
                Strand::Forward
            };
            let slice = export_region(&rec, None, start, end, strand, fmt)
                .map_err(|e| anyhow::anyhow!(e))?;
            vault
                .save_exported_slice(&slice)
                .map_err(|e| anyhow::anyhow!(e))?;
            if let Some(path) = output {
                std::fs::write(&path, &slice.payload)?;
                println!("Exported region {}..{} to {:?}", start, end, path);
            } else {
                print!("{}", slice.payload);
            }
        }
        Commands::Sync {
            export_bundle,
            import_bundle,
        } => {
            if let Some(in_path) = import_bundle {
                let raw = std::fs::read_to_string(&in_path)?;
                let bundle: OfflineVaultBundle = serde_json::from_str(&raw)?;
                let n = vault.import_bundle(&bundle).map_err(|e| anyhow::anyhow!(e))?;
                println!("Imported {} records from bundle {:?}", n, in_path);
            }
            let mut harvester = NcbiHarvester::new(cli.api_key);
            let (ok_n, err_n) = vault
                .run_pending_sync(&mut harvester)
                .map_err(|e| anyhow::anyhow!(e))?;
            println!("Sync queue processed: {} succeeded, {} deferred.", ok_n, err_n);
            if let Some(out_path) = export_bundle {
                let bundle = vault
                    .export_bundle(NcbiDataType::LinearChromosome, None, None)
                    .map_err(|e| anyhow::anyhow!(e))?;
                std::fs::write(&out_path, serde_json::to_string_pretty(&bundle)?)?;
                println!("Exported portable vault bundle to {:?}", out_path);
            }
        }
    }

    Ok(())
}
