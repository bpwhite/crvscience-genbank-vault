# GenBankVault (`ncbi-genome-vault` v1.1.0)

Native Rust NCBI 5-type gated search/downloader, **batch accession-list uploader**, **Multi-Select / Download-to-Set organizer**, interactive multi-scale genome & annotation workstation (`eframe`/`egui` `0.31` + `wgpu` `24.0`), genomic region sequence exporter, and offline SQLite WAL synchronization vault.

- **Repository**: <https://github.com/bpwhite/crvscience-genbank-vault>
- **CRV Science Network**: <https://crvscience.com/apps>
- **Default Vault Storage**: User-local application data (`directories::ProjectDirs::from("com", "crvscience", "GenBankVault")`, e.g. `%LOCALAPPDATA%\crvscience\GenBankVault\data\genbank_vault.sqlite3` on Windows), overrideable at any time via `--vault-db <PATH>`.

## New in v1.1.0: Accession List Upload & Download-to-Set (`Search -> Select All -> Download to Set`)

- **Upload NCBI Accession Lists (`import-list` & GUI Modal)**: Upload `.txt`, `.csv`, or `.tsv` accession lists (or paste multi-line/comma-separated accessions); automatically strips `#` comments and header rows, deduplicates accessions, infers each accession's 5-type gate (`NC_`, `NM_`, `NP_`/`YP_`, `GCF_`), and stages them for batch download.
- **Multi-Select, Select All & Download to Named Sets**: Select individual search hits or click **Select All**, name a target **Set** (auto-suggested from your query such as `"Homo sapiens COX1"` or your uploaded filename), and batch-download all selected records directly into SQLite WAL `vault_sets` + `vault_set_members` with one-click **Set Multi-FASTA export**.

## Build, Run & Test Locally

```bash
# Run the automated test suite (5-gate routing, accession-list parser, Download-to-Set, circular wrap)
cargo test

# Launch the native wgpu + egui desktop workstation
cargo run --release

# Search -> Select All -> Download to Set (CLI)
cargo run --release -- search "homo sapiens COX1" --download-all --to-set "Homo sapiens COX1"

# Import a file of NCBI accessions directly into a named Set
cargo run --release -- import-list accessions.txt --set "My Batch Set"

# Use an explicit SQLite WAL database path instead of the user-local default
cargo run --release -- --vault-db /tmp/custom_vault.sqlite3 sets

# List saved Sets or export an entire Set as a multi-record FASTA file
cargo run --release -- sets
cargo run --release -- sets --export-fasta "Homo sapiens COX1" --output homo_sapiens_cox1_set.fasta
```

## 5 Gated NCBI Modalities & Dedicated Viewers

| Gate (`NcbiDataType`) | Primary NCBI Endpoints | Dedicated Interactive Viewer | Example Query |
| :--- | :--- | :--- | :--- |
| **Nucleotide** (`nucleotide`) | [Entrez E-utilities (`db=nuccore`)](https://www.ncbi.nlm.nih.gov/books/NBK25497/) | Linear multi-track UTR/CDS/barcode map, GC% curve & 3-frame codon/AA strip | `"homo sapiens COX1"` ([MT-CO1 GTR 4512](https://www.ncbi.nlm.nih.gov/gtr/genes/4512)) |
| **Protein** (`protein`) | [Entrez E-utilities (`db=protein` / GenPept)](https://www.ncbi.nlm.nih.gov/books/NBK25500/) | Folded domain pills, ClinVar/UniProt site pins & Kyte-Doolittle hydropathy | `"YP_003024028.1"` ([UniProt P00395](https://www.uniprot.org/uniprotkb/P00395/entry)) |
| **Circular Genome** (`circular_genome`) | [NCBI Datasets v2 Genome](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/data-packages/genome/) + `circular[Topology]` | Concentric CGView-style +/- CDS rings, `oriC`/D-loop arcs & inner GC-skew ring | `"archaea genomes"` ([ASM9166v1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000091665)) |
| **Linear Chromosome** (`linear_chromosome`) | [NCBI Datasets v2 Gene Orthologs](https://swastik.codes/marketplace/ncbi-nih/ncbi-datasets-api/) + `nuccore` | Cytogenetic Giemsa ideogram, zoomed locus track & comparative ortholog synteny ribbons | `"primates chromosome 1 human orthologs"` ([mPanTro3](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_028858775.2/)) |
| **Linear Genome** (`linear_genome`) | [NCBI Datasets v2 Assembly Sequence Reports](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/) | Scaled whole-genome karyotype map of chromosomes with centromeres & drill-down | `"human genome map"` ([GRCh38.p14](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/)) |

## Validation, Screenshots & Preprints

- **Automated Test Suite**: `cargo test --all-targets` (`7/7` integration tests passing across strict FASTA/CSV/TSV ingestion, 5-gate routing, circular coordinate slicing, offline SQLite WAL persistence, `Set Multi-FASTA View` structured exports, and deterministic Multi-FASTA composition).
- **Validation Artifacts**: See [validation/genbank_vault_validation_summary.json](validation/genbank_vault_validation_summary.json) and the three `1600×1000` headless `wgpu` captures under `validation/` (including the live **Set Multi-FASTA View** panel).
- **Companion Preprints**: See [`Preprints/`](Preprints/README.md) (`APP-PREPRINT-24`, Zenodo Concept DOI [`10.5281/zenodo.24451850`](https://doi.org/10.5281/zenodo.24451850), and [Figshare Mirror](https://figshare.com/articles/preprint/GenBankVault_Safe-Rust_NCBI_Five-Gate_Genomic_Downloader_Multi-FASTA_Set_Organizer_and_Offline_SQLite_Synchronization_Workstation/35086387)) plus structured citation metadata in [`CITATION.cff`](CITATION.cff).

## License

Copyright (C) 2026 CRV Science Network (<https://crvscience.com>).
Licensed under the **GNU General Public License v3.0 or later (`GPL-3.0-or-later`)** — see [LICENSE](LICENSE) for full terms.

