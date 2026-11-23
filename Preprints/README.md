# Preprints for GenBankVault (`crvscience-genbank-vault`)

**Author:** Bryan P. White (ORCID: [0000-0003-4191-3511](https://orcid.org/0000-0003-4191-3511))  
**Hub:** https://crvscience.com/apps

This directory contains the self-contained LaTeX source (`.tex`) and single-column PDF (`.pdf`) editions for both:

1. **Companion Application Preprint (`APP-PREPRINT-24`)**
   - **Title:** GenBankVault: Safe-Rust NCBI Five-Gate Genomic Downloader, Multi-FASTA Set Organizer, and Offline SQLite Synchronization Workstation
   - **Files:** `genbank-vault-ncbi-5gate-multifasta.tex`, `genbank-vault-ncbi-5gate-multifasta.pdf`
   - **Canonical Zenodo DOI:** https://doi.org/10.5281/zenodo.24451850
   - **Figshare Mirror:** https://figshare.com/articles/preprint/GenBankVault_Safe-Rust_NCBI_Five-Gate_Genomic_Downloader_Multi-FASTA_Set_Organizer_and_Offline_SQLite_Synchronization_Workstation/35086387
   - **Web Preprint:** https://crvscience.com/apps/preprints/genbank-vault-ncbi-5gate-multifasta

2. **CRV Science Public Apps Network Overview (`APP-PREPRINT-01` v1.3.0)**
   - **Title:** The CRV Science App Network: Twenty-Three Open-Source Rust Programs for Science, Data, and Simulation
   - **Files:** `crv-science-public-apps-network.tex`, `crv-science-public-apps-network.pdf`
   - **Canonical Zenodo DOI:** https://doi.org/10.5281/zenodo.24222398
   - **Figshare Mirror:** https://figshare.com/articles/preprint/The_CRV_Science_App_Network_Seventeen_Open-Source_Rust_Programs_for_Science_Data_and_Simulation/35013736
   - **Web Preprint:** https://crvscience.com/apps/preprints/crv-science-public-apps-network

## Compiling Standalone LaTeX

Both `.tex` files inline their bibliography so each compiles standalone with standard `pdflatex`:

```bash
pdflatex genbank-vault-ncbi-5gate-multifasta.tex
pdflatex crv-science-public-apps-network.tex
```
