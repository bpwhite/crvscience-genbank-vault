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

use crate::models::{ChromosomeSummary, NcbiDataType, VaultRecord};
use crate::parsers::{compute_record_sha256, parse_fasta, parse_genbank_flatfile};
use crate::query_router::{route_search_query, url_encode_component, validate_record_against_gate};
use serde::{Deserialize, Serialize};
use std::time::{Duration, Instant};

const EUTILS_BASE: &str = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils";
const DATASETS_V2_BASE: &str = "https://api.ncbi.nlm.nih.gov/datasets/v2";

/// Lightweight search hit returned by NCBI Entrez `esearch` + `esummary` or NCBI Datasets v2.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NcbiSearchHit {
    pub accession: String,
    pub uid: String,
    pub title: String,
    pub organism: String,
    pub length: u64,
    pub topology_circular: bool,
    pub gated_type: NcbiDataType,
    pub source_url: String,
}

/// Token-bucket rate-limited NCBI E-utilities & Datasets v2 harvester.
///
/// Enforces NCBI's official rate limits:
/// - `3 requests / second` (`340 ms` minimum spacing) without an API key
/// - `10 requests / second` (`105 ms` minimum spacing) when `NCBI_API_KEY` is configured
pub struct NcbiHarvester {
    api_key: Option<String>,
    tool_name: String,
    contact_email: String,
    min_interval: Duration,
    last_request_at: Option<Instant>,
    agent: ureq::Agent,
}

impl NcbiHarvester {
    pub fn new(api_key: Option<String>) -> Self {
        let resolved_key = api_key
            .or_else(|| std::env::var("NCBI_API_KEY").ok())
            .filter(|s| !s.trim().is_empty());
        let min_interval = if resolved_key.is_some() {
            Duration::from_millis(105) // <= 10 req/s with NCBI API key
        } else {
            Duration::from_millis(340) // <= 3 req/s without NCBI API key
        };
        let agent = ureq::AgentBuilder::new()
            .timeout_connect(Duration::from_secs(10))
            .timeout_read(Duration::from_secs(30))
            .user_agent("ncbi-genome-vault/1.0.0 (Safe-Rust Bioinformatics Workstation)")
            .build();

        Self {
            api_key: resolved_key,
            tool_name: "ncbi_genome_vault".to_string(),
            contact_email: "bioinformatics@crvscience.org".to_string(),
            min_interval,
            last_request_at: None,
            agent,
        }
    }

    pub fn rate_limit_rps(&self) -> u32 {
        if self.api_key.is_some() { 10 } else { 3 }
    }

    pub fn current_api_key(&self) -> Option<&str> {
        self.api_key.as_deref()
    }

    pub fn has_api_key(&self) -> bool {
        self.api_key.is_some()
    }

    pub fn set_api_key(&mut self, api_key: Option<String>) {
        self.api_key = api_key
            .map(|s| s.trim().to_string())
            .filter(|s| !s.is_empty());
        self.min_interval = if self.api_key.is_some() {
            Duration::from_millis(105)
        } else {
            Duration::from_millis(340)
        };
    }

    fn throttle(&mut self) {
        if let Some(prev) = self.last_request_at {
            let elapsed = prev.elapsed();
            if elapsed < self.min_interval {
                std::thread::sleep(self.min_interval - elapsed);
            }
        }
        self.last_request_at = Some(Instant::now());
    }

    fn append_auth_params(&self, url: &mut String) {
        let sep = if url.contains('?') { '&' } else { '?' };
        url.push_str(&format!(
            "{}tool={}&email={}",
            sep,
            url_encode_component(&self.tool_name),
            url_encode_component(&self.contact_email)
        ));
        if let Some(key) = &self.api_key {
            url.push_str(&format!("&api_key={}", url_encode_component(key)));
        }
    }

    /// Executes a gated search across NCBI E-utilities (`esearch` + `esummary`) or Datasets v2 (`genome/taxon`).
    pub fn search_gated(
        &mut self,
        query: &str,
        locked_gate: Option<NcbiDataType>,
        retmax: usize,
    ) -> Result<Vec<NcbiSearchHit>, String> {
        let routed = route_search_query(query, locked_gate);
        let gate = routed.effective_gate;

        if gate == NcbiDataType::LinearGenome {
            if let Some(endpoint) = &routed.datasets_v2_endpoint {
                if let Ok(hits) = self.search_datasets_v2_genomes(endpoint, retmax) {
                    if !hits.is_empty() {
                        return Ok(hits);
                    }
                }
            }
        }

        // Standard Entrez ESearch -> ESummary pipeline
        self.throttle();
        let mut esearch_url = format!(
            "{}/esearch.fcgi?db={}&term={}&retmax={}&retmode=json",
            EUTILS_BASE,
            routed.esearch_db,
            url_encode_component(&routed.esearch_term),
            retmax.clamp(1, 50)
        );
        self.append_auth_params(&mut esearch_url);

        let search_json: serde_json::Value = self
            .agent
            .get(&esearch_url)
            .call()
            .map_err(|e| format!("NCBI ESearch network error: {}", e))?
            .into_json()
            .map_err(|e| format!("NCBI ESearch JSON parse error: {}", e))?;

        let ids: Vec<String> = search_json["esearchresult"]["idlist"]
            .as_array()
            .map(|arr| {
                arr.iter()
                    .filter_map(|v| v.as_str().map(str::to_string))
                    .collect()
            })
            .unwrap_or_default();

        if ids.is_empty() {
            return Ok(Vec::new());
        }

        self.throttle();
        let id_csv = ids.join(",");
        let mut esum_url = format!(
            "{}/esummary.fcgi?db={}&id={}&retmode=json",
            EUTILS_BASE,
            routed.esearch_db,
            url_encode_component(&id_csv)
        );
        self.append_auth_params(&mut esum_url);

        let sum_json: serde_json::Value = self
            .agent
            .get(&esum_url)
            .call()
            .map_err(|e| format!("NCBI ESummary network error: {}", e))?
            .into_json()
            .map_err(|e| format!("NCBI ESummary JSON parse error: {}", e))?;

        let mut hits = Vec::new();
        for uid in ids {
            let item = &sum_json["result"][&uid];
            if item.is_null() {
                continue;
            }
            let accession = item["accessionversion"]
                .as_str()
                .or_else(|| item["assemblyaccession"].as_str())
                .or_else(|| item["caption"].as_str())
                .unwrap_or(&uid)
                .to_string();
            let title = item["title"]
                .as_str()
                .or_else(|| item["assemblyname"].as_str())
                .unwrap_or("NCBI Record")
                .to_string();
            let organism = item["organism"]
                .as_str()
                .or_else(|| item["speciesname"].as_str())
                .unwrap_or("Unknown")
                .to_string();
            let length = item["slen"].as_u64().unwrap_or(0);
            let topology = item["topology"].as_str().unwrap_or("");
            let is_circular = topology.eq_ignore_ascii_case("circular") || gate.is_circular();

            let page_path = match gate {
                NcbiDataType::Protein => format!("https://www.ncbi.nlm.nih.gov/protein/{}", accession),
                NcbiDataType::LinearGenome => format!("https://www.ncbi.nlm.nih.gov/datasets/genome/{}/", accession),
                _ => format!("https://www.ncbi.nlm.nih.gov/nuccore/{}", accession),
            };

            hits.push(NcbiSearchHit {
                accession,
                uid,
                title,
                organism,
                length,
                topology_circular: is_circular,
                gated_type: gate,
                source_url: page_path,
            });
        }
        Ok(hits)
    }

    fn search_datasets_v2_genomes(
        &mut self,
        endpoint: &str,
        retmax: usize,
    ) -> Result<Vec<NcbiSearchHit>, String> {
        self.throttle();
        let mut url = format!("{}&page_size={}", endpoint, retmax.clamp(1, 25));
        if let Some(key) = &self.api_key {
            url.push_str(&format!("&api_key={}", url_encode_component(key)));
        }
        let body: serde_json::Value = self
            .agent
            .get(&url)
            .call()
            .map_err(|e| format!("Datasets v2 genome search failed: {}", e))?
            .into_json()
            .map_err(|e| format!("Datasets v2 JSON error: {}", e))?;

        let mut out = Vec::new();
        if let Some(reports) = body["reports"].as_array() {
            for rep in reports {
                let acc = rep["accession"].as_str().unwrap_or("").to_string();
                if acc.is_empty() {
                    continue;
                }
                let asm_name = rep["assembly_info"]["assembly_name"]
                    .as_str()
                    .unwrap_or(&acc);
                let org = rep["organism"]["organism_name"]
                    .as_str()
                    .unwrap_or("Unknown");
                let len = rep["assembly_stats"]["total_sequence_length"]
                    .as_str()
                    .and_then(|s| s.parse::<u64>().ok())
                    .or_else(|| rep["assembly_stats"]["total_sequence_length"].as_u64())
                    .unwrap_or(0);
                out.push(NcbiSearchHit {
                    uid: acc.clone(),
                    source_url: format!("https://www.ncbi.nlm.nih.gov/datasets/genome/{}/", acc),
                    title: format!("{} genome assembly {}", org, asm_name),
                    organism: org.to_string(),
                    length: len,
                    topology_circular: false,
                    gated_type: NcbiDataType::LinearGenome,
                    accession: acc,
                });
            }
        }
        Ok(out)
    }

    /// Downloads a full gated `VaultRecord` by accession (and optional window `[seq_start..seq_stop]` for huge linear chromosomes).
    pub fn download_gated_record(
        &mut self,
        accession: &str,
        gate: NcbiDataType,
        window: Option<(u64, u64)>,
    ) -> Result<VaultRecord, String> {
        match gate {
            NcbiDataType::LinearGenome => self.download_linear_genome_assembly(accession),
            NcbiDataType::Protein => self.download_entrez_flatfile(accession, "protein", "gp", gate, None),
            NcbiDataType::Nucleotide | NcbiDataType::CircularGenome => {
                self.download_entrez_flatfile(accession, "nuccore", "gbwithparts", gate, window)
            }
            NcbiDataType::LinearChromosome => {
                // Query chromosome length so shorter chromosomes (e.g. yeast Chr I ~230 kb) are never
                // requested outside [1..=slen] when clamping the default 50 kb window.
                let seq_len = self.fetch_nuccore_sequence_length(accession);
                let win = clamp_chromosome_fetch_window(seq_len, window);
                self.download_entrez_flatfile(accession, "nuccore", "gbwithparts", gate, win)
            }
        }
    }

    fn fetch_nuccore_sequence_length(&mut self, accession: &str) -> Option<u64> {
        self.throttle();
        let mut esum_url = format!(
            "{}/esummary.fcgi?db=nuccore&id={}&retmode=json",
            EUTILS_BASE,
            url_encode_component(accession)
        );
        self.append_auth_params(&mut esum_url);
        let json: serde_json::Value = self.agent.get(&esum_url).call().ok()?.into_json().ok()?;
        let uids = json["result"]["uids"].as_array()?;
        let first_uid = uids.first()?.as_str()?;
        json["result"][first_uid]["slen"].as_u64()
    }

    fn download_entrez_flatfile(
        &mut self,
        accession: &str,
        db: &str,
        rettype: &str,
        gate: NcbiDataType,
        window: Option<(u64, u64)>,
    ) -> Result<VaultRecord, String> {
        self.throttle();
        let mut url = format!(
            "{}/efetch.fcgi?db={}&id={}&rettype={}&retmode=text",
            EUTILS_BASE,
            db,
            url_encode_component(accession),
            rettype
        );
        if let Some((s, e)) = window {
            url.push_str(&format!("&seq_start={}&seq_stop={}", s, e));
        }
        self.append_auth_params(&mut url);

        let raw_text = self
            .agent
            .get(&url)
            .call()
            .map_err(|e| format!("NCBI EFetch error for {}: {}", accession, e))?
            .into_string()
            .map_err(|e| format!("Failed reading EFetch stream: {}", e))?;

        let canonical_url = if db == "protein" {
            format!("https://www.ncbi.nlm.nih.gov/protein/{}", accession)
        } else {
            format!("https://www.ncbi.nlm.nih.gov/nuccore/{}", accession)
        };

        let mut rec = parse_genbank_flatfile(&raw_text, gate, &canonical_url)?;
        if let Some((s, _)) = window {
            rec.sequence_offset = s;
        }
        validate_record_against_gate(&rec, gate)?;
        Ok(rec)
    }

    fn download_linear_genome_assembly(&mut self, assembly_acc: &str) -> Result<VaultRecord, String> {
        self.throttle();
        let mut rep_url = format!(
            "{}/genome/accession/{}/dataset_report",
            DATASETS_V2_BASE,
            url_encode_component(assembly_acc)
        );
        if let Some(key) = &self.api_key {
            rep_url.push_str(&format!("?api_key={}", url_encode_component(key)));
        }

        let rep_json: serde_json::Value = self
            .agent
            .get(&rep_url)
            .call()
            .map_err(|e| format!("Datasets v2 assembly report failed: {}", e))?
            .into_json()
            .map_err(|e| format!("Datasets v2 assembly JSON error: {}", e))?;

        let first = &rep_json["reports"][0];
        if first.is_null() {
            return Err(format!("No genome assembly report found for {}", assembly_acc));
        }
        let organism = first["organism"]["organism_name"]
            .as_str()
            .unwrap_or("Unknown")
            .to_string();
        let tax_id = first["organism"]["tax_id"].as_u64().unwrap_or(0) as u32;
        let asm_name = first["assembly_info"]["assembly_name"]
            .as_str()
            .unwrap_or(assembly_acc);
        let total_len = first["assembly_stats"]["total_sequence_length"]
            .as_str()
            .and_then(|s| s.parse::<u64>().ok())
            .or_else(|| first["assembly_stats"]["total_sequence_length"].as_u64())
            .unwrap_or(0);

        self.throttle();
        let mut seq_url = format!(
            "{}/genome/accession/{}/sequence_reports",
            DATASETS_V2_BASE,
            url_encode_component(assembly_acc)
        );
        if let Some(key) = &self.api_key {
            seq_url.push_str(&format!("?api_key={}", url_encode_component(key)));
        }

        let seq_json: serde_json::Value = self
            .agent
            .get(&seq_url)
            .call()
            .map_err(|e| format!("Datasets v2 sequence_reports failed: {}", e))?
            .into_json()
            .map_err(|e| format!("Datasets v2 sequence_reports JSON error: {}", e))?;

        let mut chromosomes = Vec::new();
        if let Some(reports) = seq_json["reports"].as_array() {
            for sr in reports {
                let role = sr["role"].as_str().unwrap_or("assembled-molecule");
                if role != "assembled-molecule" {
                    continue;
                }
                let chr_name = sr["chr_name"]
                    .as_str()
                    .or_else(|| sr["assigned_molecule_location_type"].as_str())
                    .unwrap_or("Chr")
                    .to_string();
                let refseq = sr["refseq_accession"].as_str().unwrap_or("").to_string();
                let genbank = sr["genbank_accession"].as_str().unwrap_or("").to_string();
                let length_bp = sr["length"].as_u64().unwrap_or(0);
                let gc_percent = sr["gc_percent"].as_f64().unwrap_or(41.0) as f32;
                if length_bp > 0 {
                    chromosomes.push(ChromosomeSummary {
                        is_circular: chr_name.eq_ignore_ascii_case("MT")
                            || chr_name.eq_ignore_ascii_case("Mito"),
                        name: chr_name,
                        refseq_accession: refseq,
                        genbank_accession: genbank,
                        length_bp,
                        centromere_bp: None,
                        gc_percent,
                        gene_count: None,
                    });
                }
            }
        }

        let source_url = format!("https://www.ncbi.nlm.nih.gov/datasets/genome/{}/", assembly_acc);
        let checksum = compute_record_sha256(assembly_acc, "", chromosomes.len());
        let rec = VaultRecord {
            accession: assembly_acc.to_string(),
            data_type: NcbiDataType::LinearGenome,
            title: format!("{} reference genome map ({})", organism, asm_name),
            organism,
            tax_id,
            assembly_accession: Some(assembly_acc.to_string()),
            length: total_len,
            topology_circular: false,
            gc_percent: chromosomes.first().map(|c| c.gc_percent),
            sequence: String::new(),
            sequence_offset: 1,
            annotations: Vec::new(),
            cytobands: Vec::new(),
            orthologs: Vec::new(),
            chromosomes,
            source_url,
            sha256_checksum: checksum,
            synced_at_utc: chrono::Utc::now().to_rfc3339(),
            pinned_offline: true,
        };
        validate_record_against_gate(&rec, NcbiDataType::LinearGenome)?;
        Ok(rec)
    }

    /// Targeted live FASTA region slice download (`seq_start`..`seq_stop`, `strand=1|2`) via Entrez `efetch`.
    pub fn fetch_live_region_fasta(
        &mut self,
        accession: &str,
        is_protein: bool,
        start_1based: u64,
        end_1based: u64,
        reverse_strand: bool,
    ) -> Result<String, String> {
        self.throttle();
        let db = if is_protein { "protein" } else { "nuccore" };
        let strand_num = if reverse_strand { 2 } else { 1 };
        let mut url = format!(
            "{}/efetch.fcgi?db={}&id={}&rettype=fasta&retmode=text&seq_start={}&seq_stop={}&strand={}",
            EUTILS_BASE,
            db,
            url_encode_component(accession),
            start_1based,
            end_1based,
            strand_num
        );
        self.append_auth_params(&mut url);
        let raw = self
            .agent
            .get(&url)
            .call()
            .map_err(|e| format!("EFetch region slice failed: {}", e))?
            .into_string()
            .map_err(|e| format!("EFetch stream decode failed: {}", e))?;
        let (_, _, seq) = parse_fasta(&raw).ok_or_else(|| "Invalid FASTA returned by NCBI EFetch".to_string())?;
        Ok(seq)
    }
}

/// Clamps an optional `(start, end)` 1-based chromosome fetch window against an actual NCBI `slen`
/// chromosome length, selecting a sensible default 50 kb slice when no window was specified.
pub fn clamp_chromosome_fetch_window(
    actual_len_bp: Option<u64>,
    requested: Option<(u64, u64)>,
) -> Option<(u64, u64)> {
    const DEFAULT_CHR1_WIN: (u64, u64) = (11_780_000, 11_830_000);
    const DEFAULT_WINDOW_BP: u64 = 50_000;

    let Some(len) = actual_len_bp.filter(|&n| n > 0) else {
        return requested.or(Some(DEFAULT_CHR1_WIN));
    };

    if let Some((req_s, req_e)) = requested {
        let s = req_s.max(1);
        let e = req_e.max(s);
        if s <= len {
            return Some((s, e.min(len)));
        }
        let span = e.saturating_sub(s).clamp(1, 100_000);
        let clamped_e = len;
        let clamped_s = clamped_e.saturating_sub(span).max(1);
        return Some((clamped_s, clamped_e));
    }

    if len <= 100_000 {
        Some((1, len))
    } else if len >= DEFAULT_CHR1_WIN.1 {
        Some(DEFAULT_CHR1_WIN)
    } else {
        let half = DEFAULT_WINDOW_BP / 2;
        let mid = len / 2;
        let s = mid.saturating_sub(half).max(1);
        let e = (mid + half).min(len);
        Some((s, e))
    }
}
