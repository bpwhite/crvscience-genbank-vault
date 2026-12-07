# GenBankVault (`ncbi-genome-vault`)

**Safe-Rust NCBI 5-Gate Genomic Downloader, Batch Accession-List Organizer, SQLite WAL Vault & Interactive Multi-Scale Genome Viewer**

[![License: GPL v3+](https://img.shields.io/badge/License-GPLv3%2B-blue.svg)](LICENSE)
[![Rust Safe Code](https://img.shields.io/badge/unsafe-forbidden%20in%20lib-teal.svg)](src/lib.rs)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24451850-indigo.svg)](https://doi.org/10.5281/zenodo.24451850)

![GenBankVault Workbench](validation/headless_screenshot.png)

GenBankVault (`ncbi-genome-vault v1.1.0`) is a standalone, native Rust (`eframe`/`egui 0.31` + `wgpu 24.0` + `rusqlite 0.33` + `ureq 2.12`) bioinformatics workstation for querying NCBI Entrez & Datasets v2 across **5 mutually gated biological data modalities**, staging multi-select search results or batch accession lists directly into named SQLite Sets, exporting clean Multi-FASTA datasets, and inspecting chromosomes, circular replicons, nucleotide loci, and protein hydropathy architectures interactively.

---

## 5-Gate Biological Architecture

Every query and accession in GenBankVault routes through an explicit modality gate so viral, mitochondrial, plasmid, chromosomal, transcript, and protein records render in the exact scientific coordinate system required:

| Shortcut | Gate (`NcbiDataType`) | Upstream NCBI Endpoint | Interactive Viewer Mode | Canonical Seed Examples |
| :---: | :--- | :--- | :--- | :--- |
| `1` | **Nucleotide** | Entrez `nuccore` (`gbwithparts`) | Linear Nucleotide & 3-Frame Track + Window GC% | `NC_012920.1_COX1`, `NM_000546.6` (`TP53`) |
| `2` | **Protein** | Entrez `protein` (`gp` / GenPept) | Protein Domain, Site Pins & Kyte-Doolittle (`+1.6` TM) | `YP_003024028.1` (`COX1`), `NP_000537.3` (`p53`) |
| `3` | **Circular Genome** | `nuccore` (`circular[Topology]`) / Datasets v2 | Concentric Circular Genome, `0 bp / ori` & GC-Skew Ring | `NC_012920.1` (`rCRS`), `NC_000909.1`, `NC_013967.1` |
| `4` | **Linear Chromosome** | `datasets_genome` + `nuccore` (`slen`-clamped) | Chromosome Ideogram & Dynamic Ortholog Synteny Map | `NC_000001.11` (`GRCh38.p14` Chr 1) |
| `5` | **Linear Genome** | NCBI Datasets v2 (`assembly` + `sequence_reports`) | Multi-Chromosome Karyotype Map (GC% & Centromeres) | `GCF_000001405.40` (Human), `GCF_000146045.2` (Yeast) |

---

## Key Capabilities & Scientific Accuracy

- **Non-Blocking Async NCBI Network Pipeline**: Live `Search & Stage`, `Download Selected to Set`, `Sync Queue Now`, and `Fetch Live Region` (`efetch seq_start/seq_stop`) run on background worker threads over `mpsc::channel` with live progress bars and one-click `Cancel` so the 60 FPS GUI never freezes.
- **Full SQLite WAL Vault & Set CRUD**: Instant `0 ms` seeded offline startup across 10 reference records and 2 Sets (`"Homo sapiens COX1"`, `"Archaea Reference Replicons"`), plus interactive **Rename Set**, **Delete Set**, **Remove Member from Set (`-Set`)**, **Delete Record (`Del`)**, portable `OfflineVaultBundle` JSON **Export/Import**, and runtime `NCBI_API_KEY` switching (`3 req/s` anonymous -> `10 req/s` authenticated).
- **GenBank & GFF3 Parser Integrity**:
  - Multi-line `DEFINITION` continuation parsing and wrapped multi-line `join(...)` / `complement(join(...))` exon interval preservation (`AnnotationFeature::exons`).
  - `source` feature `db_xref="taxon:<id>"` extraction across mid-file, pre-`ORIGIN`, and EOF boundary cases without polluting biological annotations.
  - Automated circular replicon accession detection for RefSeq `NZ_CP*` and INSDC `CP[0-9]*` accessions alongside mitochondrial/archaeal/phage baselines.
- **Genetic Codes (`Table 1` & `Table 2`)**: 3-frame protein translation (`+1`, `+2`, `+3`) via `translate_dna_frame_with_table` supporting both `GeneticCode::Standard` (Table 1) and `GeneticCode::VertebrateMitochondrial` (Table 2: `ATA -> M`, `TGA -> W`, `AGA/AGG -> *`).
- **Circular Origin-Wrap, Reverse-Strand & GFF3 Accuracy**:
  - `ExportFormat::GenBankSlice` accurately remaps both circular origin-wrapping slices (`start > end`, merging features across the `N -> 1` seam) and `Strand::Reverse` slices (`pos' = L - pos + 1`, inverting feature strands and exon order).
  - `ExportFormat::Gff3` aligns `##sequence-region` and `##FASTA` sequence headers identically to GFF3 column 1 (`seqid`).
  - `build_multifasta_report` preserves `ambig_count == 0` and `gc_percent == None` for uncached metadata-only records (`rec.sequence.is_empty()`) without injecting synthetic `NNNNNNNNNN` bases into QA counts.
- **Dynamic Chromosome & Viewer Fidelity**:
  - `LinearChromosome` live fetches clamp `seq_start..seq_stop` against upstream NCBI Entrez `slen` lengths; unknown centromere coordinates from Datasets v2 remain `None` instead of fabricated midpoints (`length / 2`).
  - Nucleotide GC% traces align strictly with the active `[win_s..win_e]` zoom window with `0% / 50% / 100%` grid ticks; circular maps add directional 3' arrowheads, kb rulers, `0 bp / ori` marks, ring legends, and radial label deconfliction; karyotype pins center dynamically on chromosome bars; protein views add pin labels and the `+1.6` Kyte-Doolittle transmembrane (TM) threshold line.

---

## Interactive Controls & Keyboard Shortcuts

Text-editing boxes and modal dialogs guard all global single-key shortcuts via `!ctx.wants_keyboard_input()`.

| Control / Key | Action | Scope |
| :--- | :--- | :--- |
| `Ctrl+F` | Focus the NCBI search bar | Main Window (modals closed) |
| `Ctrl+K` / `Cmd+K` | Open fuzzy **Command Palette** modal (jump across 5 gates, cached records, Sets, and export formats) | Global |
| `1` – `5` | Switch active modality gate (`Nucleotide` -> `Linear Genome`) & jump to matching cached record | Single Record Viewer |
| `M` | Toggle between **Single Record Viewer** and **Set Multi-FASTA View** | Main Workspace |
| `+` / `=` | Zoom in (`1.45x`, up to `250x`) | Record Viewer Canvas |
| `-` | Zoom out (`1 / 1.45x`, down to `1.0x`) | Record Viewer Canvas |
| `0` | Reset zoom (`1.0x`), pan (`0.5`), and circular rotation (`-pi/2`) | Record Viewer Canvas |
| `Mouse Wheel` | Smooth zoom centered on current locus window | Record Viewer Canvas |
| `Left Drag` | Pan linear genome/chromosome/nucleotide/protein window or rotate circular ring | Record Viewer Canvas |
| `Left Click` | Select gene, exon group, cytoband, ortholog ribbon, chromosome bar, or site pin into Inspector | Record Viewer Canvas |
| `Hover` | Live coordinate crosshair & entity telemetry tooltip (bp/aa, GC%, KD score, feature bounds) | Record Viewer Canvas |
| `F1` / `Esc` | Toggle About / Close open modal dialogs | Global |

---

## CLI Usage & Flags

Global options apply before subcommands:

| Global Flag | Default | Description |
| :--- | :--- | :--- |
| `--vault-db <PATH>` | OS local app data `genbank_vault.sqlite3` | Custom path to SQLite WAL database |
| `--api-key <KEY>` | `NCBI_API_KEY` env var (optional) | NCBI Entrez / Datasets v2 API key (`10 req/s` vs `3 req/s`) |
| `--headless-screenshot <PATH>` | *(none)* | Render a `1600x1000` offscreen `wgpu` PNG and exit |
| `--screenshot-view <1\|2\|3>` | `1` | Headless preset: `1` Linear Chr 1, `2` Circular rCRS Mitogenome, `3` Set Multi-FASTA |

### Subcommands

```bash
# Launch native eframe/wgpu workstation
ncbi-genome-vault gui

# Gated natural-language search (offline or live) & Download All into a named Set
ncbi-genome-vault search "homo sapiens COX1" --offline --download-all --to-set "Homo sapiens COX1"

# Batch import an accession list (.txt / .csv / .tsv) into a Set
ncbi-genome-vault import-list sample_cox1_accessions.txt --set "COX1 Panel" --offline

# List Sets or export a wrapped / filtered Set Multi-FASTA, Set Genomic Summary (CSV/JSON), Set K-mer & 6-Frame ORF Audit (CSV/JSON), or Set Codon Usage (ENC/RSCU) & CpG O/E Audit (CSV/JSON)
ncbi-genome-vault sets
ncbi-genome-vault sets --export-fasta "Homo sapiens COX1" --output cox1.fasta --wrap 60 --header-style accession --alphabet nucleotide
ncbi-genome-vault sets --summary "Homo sapiens COX1" --summary-json cox1_summary.json --summary-csv cox1_summary.csv
ncbi-genome-vault sets --kmer-audit "Homo sapiens COX1" --kmer-k 11 --kmer-json cox1_kmer.json --kmer-csv cox1_kmer.csv
ncbi-genome-vault sets --codon-audit "Homo sapiens COX1" --codon-table vert-mito --codon-json cox1_codon.json --codon-csv cox1_codon.csv
ncbi-genome-vault sets --biophysical-audit "Homo sapiens COX1" --codon-table vert-mito --biophysical-json cox1_biophys.json --biophysical-csv cox1_biophys.csv
ncbi-genome-vault sets --primer-audit "Homo sapiens COX1" --primer-na-mm 50 --primer-json cox1_primers.json --primer-csv cox1_primers.csv

# Direct gated accession fetch pinned to SQLite
ncbi-genome-vault download NC_012920.1 --gate circular-genome --to-set "Mitogenomes"

# Extract FASTA, GenBank Slice, or GFF3 region (supports circular origin wrap & reverse complement)
ncbi-genome-vault export-region NC_012920.1 --start 16550 --end 20 --format genbank --reverse-complement

# Process offline sync queue and/or import/export portable OfflineVaultBundle JSON
ncbi-genome-vault sync --export-bundle vault_backup.json
```

---

## Build & Verification

Run Cargo with bounded build parallelism:

```powershell
$env:CARGO_BUILD_JOBS='4'
cargo test --all-targets
```

### Observed Validation Metrics (`v1.1.0`)

- **Test Suite (`cargo test --release`)**: `33 passed; 0 failed` (`tests/integration_tests.rs`: 33 integration tests covering 5-gate routing, accession parsing, multi-line GenBank & GFF3 parsing, `GeneticCode::VertebrateMitochondrial` Table 2 translation `ATGATATGATAA -> MMW*`, `NZ_CP`/`CP` circular gate inference, circular origin-wrap + reverse-strand `GenBankSlice` coordinate flipping, GFF3 `##FASTA` seqid alignment, empty-sequence Multi-FASTA zero `ambig_count`, ESearch `OR` grouping parentheses, chromosome fetch window clamping, full SQLite Set/Record CRUD, Set-wide comparative genomic summary metrics `min/median/max`, `N50`, `GC%`, codon-table distribution CSV/JSON export, 6-frame ORF screening across Table 1/Table 2, Set-wide `k`-mer Jaccard redundancy & GC/AT skew audit CSV/JSON exports, Wright (1990) `ENC` codon usage bias, `RSCU`, `GC1/GC2/GC3`, Karlin `CpG`/`TpA` O/E odds ratios & cumulative GC-skew `ori`/`ter` audit CSV/JSON exports, Protein physicochemical MW/`pI`/charge/GRAVY/Ikai aliphatic index/TM-helix + nucleotide Shannon entropy & 8-enzyme restriction digest audit CSV/JSON exports, SantaLucia (1998) Unified Nearest-Neighbor PCR primer `T_m` / amplicon QC audit CSV/JSON exports, and `Ctrl+K` command palette).
- **Set Comparative Genomic Summary, K-mer / ORF QC, Codon Usage / CpG, Biophysical / Restriction Digest & PCR Primer NN-`T_m` Audits**: `compute_set_genomic_summary` computes sequence count, min/median/max length, `N50`, `GC%` min/mean/max, and codon-table summary; `compute_set_kmer_audit` & `scan_six_frame_orfs` compute pairwise `k`-mer Jaccard similarity, near-duplicate redundancy flags (`>= 90%`), GC/AT skews, and 6-frame ORFs (`+1..+3`, `-1..-3`); `compute_set_codon_usage_audit` computes Wright `ENC`, dominant `RSCU` codons, `GC1/GC2/GC3`, Karlin `CpG O/E` & `TpA O/E`, and circular cumulative GC-skew `ori`/`ter` positions; `compute_set_biophysical_audit` computes protein MW (kDa), theoretical `pI` (Henderson-Hasselbalch bisection), net charge at pH 7.4, GRAVY, aromaticity, Ikai aliphatic index, Kyte-Doolittle TM helices, Shannon entropy, max homopolymer runs, and 8-enzyme 6-cutter restriction site counts; `compute_set_primer_audit` & `compute_oligo_nn_tm_c` compute SantaLucia (1998) unified nearest-neighbor DNA melting temperatures (`[Na+]` salt-corrected), candidate PCR primer pairs, amplicon lengths/GC%, self-dimer/hairpin/homopolymer QC grades, wired into both the GUI Set Multi-FASTA panel / `Ctrl+K` Command Palette and `ncbi-genome-vault sets --summary` / `--kmer-audit` / `--codon-audit` / `--biophysical-audit` / `--primer-audit`.
- **Safety Posture**: `#![forbid(unsafe_code)]` enforced across library (`src/lib.rs`, all 9 library modules) and integration tests (`tests/integration_tests.rs`); `#![deny(unsafe_code)]` in `src/main.rs` with a single scoped `#[allow(unsafe_code)]` for Windows parent-console attachment on CLI invocations.
- **Provenance & Checksums**: Every cached `VaultRecord` tracks canonical NCBI/UniProt URLs and a SHA-256 digest over `(accession, sequence, annotation_count)`.

---

## Citation & License

- **License**: GNU General Public License v3.0 or later (`GPL-3.0-or-later`). See [LICENSE](LICENSE) and [CITATION.cff](CITATION.cff).
- **Preprint ID**: `APP-PREPRINT-24` — *GenBankVault: Safe-Rust NCBI Five-Gate Genomic Downloader, Multi-FASTA Set Organizer, and Offline SQLite Synchronization Workstation* ([DOI: 10.5281/zenodo.24451850](https://doi.org/10.5281/zenodo.24451850)).
- **Further Documentation**: [User Guide](docs/USER_GUIDE.md) | [Scientific Methods](docs/SCIENTIFIC_METHODS.md)
