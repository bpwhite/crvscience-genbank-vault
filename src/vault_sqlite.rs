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

use crate::exporter::{
    build_multifasta_report, compute_set_genomic_summary, compute_set_kmer_audit,
    MultiFastaOptions, MultiFastaReport, SetGenomicSummary, SetKmerAudit,
};
use crate::models::{
    ExportedRegionSlice, NcbiDataType, OfflineVaultBundle, ParsedAccessionEntry, RecordSet,
    SyncQueueJob, VaultRecord,
};
use crate::ncbi_client::NcbiHarvester;
use rusqlite::{params, Connection};
use std::path::Path;

/// Local offline-first SQLite WAL synchronization vault for NCBI records, named RecordSets,
/// exported sequence slices, and deferred batch sync jobs.
pub struct SqliteGenomeVault {
    conn: Connection,
}

impl SqliteGenomeVault {
    pub fn open<P: AsRef<Path>>(db_path: P) -> Result<Self, String> {
        let conn = Connection::open(db_path)
            .map_err(|e| format!("Failed opening SQLite vault: {}", e))?;
        conn.execute_batch(
            "PRAGMA journal_mode = WAL;
             PRAGMA synchronous = NORMAL;
             PRAGMA foreign_keys = ON;

             CREATE TABLE IF NOT EXISTS vault_records (
                 accession TEXT PRIMARY KEY,
                 data_type TEXT NOT NULL,
                 title TEXT NOT NULL,
                 organism TEXT NOT NULL,
                 length INTEGER NOT NULL,
                 pinned_offline INTEGER NOT NULL DEFAULT 1,
                 sha256_checksum TEXT NOT NULL,
                 synced_at_utc TEXT NOT NULL,
                 record_json TEXT NOT NULL
             );

             CREATE INDEX IF NOT EXISTS idx_vault_records_gate ON vault_records(data_type);

             CREATE TABLE IF NOT EXISTS vault_sets (
                 id TEXT PRIMARY KEY,
                 name TEXT NOT NULL UNIQUE,
                 query_origin TEXT NOT NULL,
                 created_at_utc TEXT NOT NULL,
                 updated_at_utc TEXT NOT NULL
             );

             CREATE TABLE IF NOT EXISTS vault_set_members (
                 set_id TEXT NOT NULL,
                 accession TEXT NOT NULL,
                 position INTEGER NOT NULL DEFAULT 0,
                 PRIMARY KEY (set_id, accession),
                 FOREIGN KEY (set_id) REFERENCES vault_sets(id) ON DELETE CASCADE
             );

             CREATE TABLE IF NOT EXISTS sync_queue (
                 id INTEGER PRIMARY KEY AUTOINCREMENT,
                 query_or_accession TEXT NOT NULL,
                 gated_type TEXT NOT NULL,
                 target_set TEXT,
                 status TEXT NOT NULL DEFAULT 'queued',
                 queued_at_utc TEXT NOT NULL,
                 last_error TEXT
             );

             CREATE TABLE IF NOT EXISTS saved_slices (
                 id INTEGER PRIMARY KEY AUTOINCREMENT,
                 parent_accession TEXT NOT NULL,
                 start_pos INTEGER NOT NULL,
                 end_pos INTEGER NOT NULL,
                 format TEXT NOT NULL,
                 created_at_utc TEXT NOT NULL,
                 slice_json TEXT NOT NULL
             );",
        )
        .map_err(|e| format!("Failed initializing SQLite WAL schema: {}", e))?;

        Ok(Self { conn })
    }

    pub fn open_in_memory() -> Result<Self, String> {
        Self::open(":memory:")
    }

    pub fn ensure_baseline_seeded(
        &self,
        baseline: &[VaultRecord],
        initial_sets: &[RecordSet],
    ) -> Result<usize, String> {
        let count: i64 = self
            .conn
            .query_row("SELECT COUNT(*) FROM vault_records", [], |r| r.get(0))
            .map_err(|e| e.to_string())?;
        if count > 0 {
            return Ok(0);
        }
        let mut inserted = 0usize;
        for rec in baseline {
            self.upsert_record(rec)?;
            inserted += 1;
        }
        for set in initial_sets {
            self.upsert_set(&set.name, &set.query_origin, &set.member_accessions)?;
        }
        Ok(inserted)
    }

    pub fn upsert_record(&self, rec: &VaultRecord) -> Result<(), String> {
        let gate_json = serde_json::to_string(&rec.data_type).map_err(|e| e.to_string())?;
        let gate_clean = gate_json.trim_matches('"');
        let rec_json = serde_json::to_string(rec).map_err(|e| e.to_string())?;
        self.conn
            .execute(
                "INSERT INTO vault_records (
                    accession, data_type, title, organism, length, pinned_offline, sha256_checksum, synced_at_utc, record_json
                 ) VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9)
                 ON CONFLICT(accession) DO UPDATE SET
                    data_type = excluded.data_type,
                    title = excluded.title,
                    organism = excluded.organism,
                    length = excluded.length,
                    pinned_offline = excluded.pinned_offline,
                    sha256_checksum = excluded.sha256_checksum,
                    synced_at_utc = excluded.synced_at_utc,
                    record_json = excluded.record_json",
                params![
                    rec.accession,
                    gate_clean,
                    rec.title,
                    rec.organism,
                    rec.length as i64,
                    if rec.pinned_offline { 1i64 } else { 0i64 },
                    rec.sha256_checksum,
                    rec.synced_at_utc,
                    rec_json
                ],
            )
            .map_err(|e| format!("Failed upserting VaultRecord {}: {}", rec.accession, e))?;
        Ok(())
    }

    /// Creates or updates a named `RecordSet` (e.g. `"Homo sapiens COX1"`) and appends `member_accessions` without duplicates.
    pub fn upsert_set(
        &self,
        name: &str,
        query_origin: &str,
        member_accessions: &[String],
    ) -> Result<RecordSet, String> {
        let trimmed = name.trim();
        if trimmed.is_empty() {
            return Err("Set name cannot be empty.".to_string());
        }
        let slug: String = trimmed
            .chars()
            .map(|c| {
                if c.is_ascii_alphanumeric() {
                    c.to_ascii_lowercase()
                } else {
                    '_'
                }
            })
            .collect();
        let set_id = format!("set_{}", slug.trim_matches('_'));
        let now = chrono::Utc::now().to_rfc3339();

        self.conn
            .execute(
                "INSERT INTO vault_sets (id, name, query_origin, created_at_utc, updated_at_utc)
                 VALUES (?1, ?2, ?3, ?4, ?4)
                 ON CONFLICT(name) DO UPDATE SET
                    updated_at_utc = excluded.updated_at_utc,
                    query_origin = CASE WHEN excluded.query_origin != '' THEN excluded.query_origin ELSE vault_sets.query_origin END",
                params![set_id, trimmed, query_origin, now],
            )
            .map_err(|e| format!("Failed upserting Set '{}': {}", trimmed, e))?;

        let resolved_id: String = self
            .conn
            .query_row(
                "SELECT id FROM vault_sets WHERE name = ?1",
                params![trimmed],
                |r| r.get(0),
            )
            .map_err(|e| e.to_string())?;

        let base_pos: i64 = self
            .conn
            .query_row(
                "SELECT COALESCE(MAX(position), -1) + 1 FROM vault_set_members WHERE set_id = ?1",
                params![resolved_id],
                |r| r.get(0),
            )
            .unwrap_or(0);

        for (idx, acc) in member_accessions.iter().enumerate() {
            let _ = self.conn.execute(
                "INSERT OR IGNORE INTO vault_set_members (set_id, accession, position) VALUES (?1, ?2, ?3)",
                params![resolved_id, acc, base_pos + (idx as i64)],
            );
        }

        self.get_set_by_name(trimmed)?
            .ok_or_else(|| format!("Failed loading saved Set '{}'", trimmed))
    }

    pub fn get_set_by_name(&self, name: &str) -> Result<Option<RecordSet>, String> {
        let all = self.list_sets()?;
        Ok(all.into_iter().find(|s| s.name.eq_ignore_ascii_case(name.trim())))
    }

    pub fn list_sets(&self) -> Result<Vec<RecordSet>, String> {
        let mut stmt = self
            .conn
            .prepare("SELECT id, name, query_origin, created_at_utc, updated_at_utc FROM vault_sets ORDER BY updated_at_utc DESC, name ASC")
            .map_err(|e| e.to_string())?;
        let rows = stmt
            .query_map([], |r| {
                Ok((
                    r.get::<_, String>(0)?,
                    r.get::<_, String>(1)?,
                    r.get::<_, String>(2)?,
                    r.get::<_, String>(3)?,
                    r.get::<_, String>(4)?,
                ))
            })
            .map_err(|e| e.to_string())?;

        let mut sets = Vec::new();
        for row in rows {
            let (id, name, query_origin, created_at_utc, updated_at_utc) =
                row.map_err(|e| e.to_string())?;
            let mut m_stmt = self
                .conn
                .prepare("SELECT accession FROM vault_set_members WHERE set_id = ?1 ORDER BY position ASC")
                .map_err(|e| e.to_string())?;
            let m_rows = m_stmt
                .query_map(params![id], |mr| mr.get::<_, String>(0))
                .map_err(|e| e.to_string())?;
            let mut member_accessions = Vec::new();
            for m in m_rows {
                member_accessions.push(m.map_err(|e| e.to_string())?);
            }
            sets.push(RecordSet {
                id,
                name,
                query_origin,
                member_accessions,
                created_at_utc,
                updated_at_utc,
            });
        }
        Ok(sets)
    }

    pub fn get_records_in_set(&self, set_name: &str) -> Result<Vec<VaultRecord>, String> {
        let Some(set) = self.get_set_by_name(set_name)? else {
            return Ok(Vec::new());
        };
        let mut out = Vec::new();
        for acc in &set.member_accessions {
            if let Some(rec) = self.get_record(acc)? {
                out.push(rec);
            }
        }
        Ok(out)
    }

    /// Builds a formatted and filtered `MultiFastaReport` for all locally cached records in a named `RecordSet`.
    pub fn build_set_multifasta_report(
        &self,
        set_name: &str,
        opts: &MultiFastaOptions,
    ) -> Result<MultiFastaReport, String> {
        let records = self.get_records_in_set(set_name)?;
        if records.is_empty() {
            return Err(format!("Set '{}' contains no locally cached records.", set_name));
        }
        Ok(build_multifasta_report(set_name, &records, opts))
    }

    /// Exports all records belonging to a named `RecordSet` as a combined multi-record FASTA file.
    pub fn export_set_multifasta(&self, set_name: &str) -> Result<String, String> {
        let report = self.build_set_multifasta_report(set_name, &MultiFastaOptions::default())?;
        Ok(report.combined_fasta)
    }

    /// Computes Set-wide comparative genomic summary metrics for a named `RecordSet`.
    pub fn build_set_genomic_summary(&self, set_name: &str) -> Result<SetGenomicSummary, String> {
        let records = self.get_records_in_set(set_name)?;
        if records.is_empty() {
            return Err(format!("Set '{}' contains no locally cached records.", set_name));
        }
        Ok(compute_set_genomic_summary(set_name, &records))
    }

    /// Computes Set-wide k-mer Jaccard similarity & 6-frame ORF audit for a named `RecordSet`.
    pub fn build_set_kmer_audit(
        &self,
        set_name: &str,
        k: usize,
        redundancy_threshold: f64,
    ) -> Result<SetKmerAudit, String> {
        let records = self.get_records_in_set(set_name)?;
        if records.is_empty() {
            return Err(format!("Set '{}' contains no locally cached records.", set_name));
        }
        Ok(compute_set_kmer_audit(set_name, &records, k, redundancy_threshold))
    }

    /// Computes Set-wide Codon Usage Bias (`ENC`, `RSCU`), `GC1/GC2/GC3`, `CpG O/E`, `TpA O/E`,
    /// and circular cumulative GC-skew `ori`/`ter` audit for a named `RecordSet`.
    pub fn build_set_codon_usage_audit(
        &self,
        set_name: &str,
        code: crate::parsers::GeneticCode,
    ) -> Result<crate::exporter::SetCodonUsageAudit, String> {
        let records = self.get_records_in_set(set_name)?;
        if records.is_empty() {
            return Err(format!("Set '{}' contains no locally cached records.", set_name));
        }
        Ok(crate::exporter::compute_set_codon_usage_audit(
            set_name, &records, code,
        ))
    }

    /// Computes Set-wide protein physicochemical (MW, pI, charge, GRAVY, aliphatic index, TM helices)
    /// and nucleotide complexity / virtual 8-enzyme restriction digest audit for a named `RecordSet`.
    pub fn build_set_biophysical_audit(
        &self,
        set_name: &str,
        code: crate::parsers::GeneticCode,
    ) -> Result<crate::exporter::SetBiophysicalAudit, String> {
        let records = self.get_records_in_set(set_name)?;
        if records.is_empty() {
            return Err(format!("Set '{}' contains no locally cached records.", set_name));
        }
        Ok(crate::exporter::compute_set_biophysical_audit(
            set_name, &records, code,
        ))
    }

    /// Computes Set-wide SantaLucia (1998) Unified Nearest-Neighbor PCR primer `T_m` &
    /// candidate amplicon QC audit across all nucleotide records in a named `RecordSet`.
    pub fn build_set_primer_audit(
        &self,
        set_name: &str,
        na_mm: f64,
        oligo_nm: f64,
    ) -> Result<crate::exporter::SetPrimerAudit, String> {
        let records = self.get_records_in_set(set_name)?;
        if records.is_empty() {
            return Err(format!("Set '{}' contains no locally cached records.", set_name));
        }
        Ok(crate::exporter::compute_set_primer_audit(
            set_name, &records, na_mm, oligo_nm,
        ))
    }

    /// Batch downloads (or resolves from cache / queues offline) multiple selected accessions directly into a named `RecordSet`.
    pub fn download_entries_to_set(
        &self,
        entries: &[ParsedAccessionEntry],
        set_name: &str,
        query_origin: &str,
        offline_mode: bool,
        harvester: &mut NcbiHarvester,
    ) -> Result<(RecordSet, usize, usize), String> {
        let mut member_ids = Vec::with_capacity(entries.len());
        let mut downloaded_or_cached = 0usize;
        let mut queued_offline = 0usize;

        for entry in entries {
            member_ids.push(entry.accession.clone());
            if self.get_record(&entry.accession)?.is_some() {
                downloaded_or_cached += 1;
                continue;
            }
            if offline_mode {
                self.enqueue_sync_job_for_set(
                    &entry.accession,
                    entry.inferred_gate,
                    Some(set_name),
                )?;
                queued_offline += 1;
                continue;
            }
            match harvester.download_gated_record(&entry.accession, entry.inferred_gate, None) {
                Ok(rec) => {
                    self.upsert_record(&rec)?;
                    downloaded_or_cached += 1;
                }
                Err(_) => {
                    self.enqueue_sync_job_for_set(
                        &entry.accession,
                        entry.inferred_gate,
                        Some(set_name),
                    )?;
                    queued_offline += 1;
                }
            }
        }

        let set = self.upsert_set(set_name, query_origin, &member_ids)?;
        Ok((set, downloaded_or_cached, queued_offline))
    }

    pub fn get_record(&self, accession: &str) -> Result<Option<VaultRecord>, String> {
        let mut stmt = self
            .conn
            .prepare("SELECT record_json FROM vault_records WHERE accession = ?1")
            .map_err(|e| e.to_string())?;
        let mut rows = stmt.query(params![accession]).map_err(|e| e.to_string())?;
        if let Some(row) = rows.next().map_err(|e| e.to_string())? {
            let json_str: String = row.get(0).map_err(|e| e.to_string())?;
            let rec: VaultRecord = serde_json::from_str(&json_str).map_err(|e| e.to_string())?;
            Ok(Some(rec))
        } else {
            Ok(None)
        }
    }

    pub fn list_records(&self, gate_filter: Option<NcbiDataType>) -> Result<Vec<VaultRecord>, String> {
        let mut out = Vec::new();
        if let Some(gate) = gate_filter {
            let gate_key = serde_json::to_string(&gate)
                .map_err(|e| e.to_string())?
                .trim_matches('"')
                .to_string();
            let mut stmt = self
                .conn
                .prepare("SELECT record_json FROM vault_records WHERE data_type = ?1 ORDER BY synced_at_utc DESC, accession ASC")
                .map_err(|e| e.to_string())?;
            let rows = stmt
                .query_map(params![gate_key], |r| r.get::<_, String>(0))
                .map_err(|e| e.to_string())?;
            for r in rows {
                let s = r.map_err(|e| e.to_string())?;
                out.push(serde_json::from_str(&s).map_err(|e| e.to_string())?);
            }
        } else {
            let mut stmt = self
                .conn
                .prepare("SELECT record_json FROM vault_records ORDER BY synced_at_utc DESC, accession ASC")
                .map_err(|e| e.to_string())?;
            let rows = stmt
                .query_map([], |r| r.get::<_, String>(0))
                .map_err(|e| e.to_string())?;
            for r in rows {
                let s = r.map_err(|e| e.to_string())?;
                out.push(serde_json::from_str(&s).map_err(|e| e.to_string())?);
            }
        }
        Ok(out)
    }

    pub fn search_offline(
        &self,
        query: &str,
        gate_filter: Option<NcbiDataType>,
    ) -> Result<Vec<VaultRecord>, String> {
        let all = self.list_records(gate_filter)?;
        let tokens: Vec<String> = query
            .to_lowercase()
            .split(|c: char| !c.is_alphanumeric() && c != '_')
            .filter(|t| t.len() >= 2 && !matches!(*t, "the" | "and" | "for" | "with" | "map"))
            .map(str::to_string)
            .collect();

        if tokens.is_empty() {
            return Ok(all);
        }

        let mut scored: Vec<(usize, VaultRecord)> = Vec::new();
        for rec in all {
            let mut haystack = format!(
                "{} {} {} {}",
                rec.accession.to_lowercase(),
                rec.title.to_lowercase(),
                rec.organism.to_lowercase(),
                rec.data_type.label().to_lowercase()
            );
            for ann in &rec.annotations {
                haystack.push(' ');
                haystack.push_str(&ann.symbol.to_lowercase());
                haystack.push(' ');
                haystack.push_str(&ann.product.to_lowercase());
            }
            for orth in &rec.orthologs {
                haystack.push_str(" primates orthologs human ");
                haystack.push_str(&orth.target_organism.to_lowercase());
                haystack.push(' ');
                haystack.push_str(&orth.gene_symbol.to_lowercase());
            }
            if matches!(rec.tax_id, 2157 | 2190 | 2246 | 243232) {
                haystack.push_str(" archaea archaeal genomes ");
            }
            let hits = tokens.iter().filter(|tok| haystack.contains(tok.as_str())).count();
            if hits > 0 {
                scored.push((hits, rec));
            }
        }
        scored.sort_by(|a, b| b.0.cmp(&a.0));
        let full_matches: Vec<VaultRecord> = scored
            .iter()
            .filter(|(h, _)| *h == tokens.len())
            .map(|(_, r)| r.clone())
            .collect();
        if !full_matches.is_empty() {
            return Ok(full_matches);
        }
        Ok(scored.into_iter().map(|(_, r)| r).collect())
    }

    pub fn enqueue_sync_job(
        &self,
        query_or_accession: &str,
        gate: NcbiDataType,
    ) -> Result<i64, String> {
        self.enqueue_sync_job_for_set(query_or_accession, gate, None)
    }

    pub fn enqueue_sync_job_for_set(
        &self,
        query_or_accession: &str,
        gate: NcbiDataType,
        target_set: Option<&str>,
    ) -> Result<i64, String> {
        let gate_key = serde_json::to_string(&gate)
            .map_err(|e| e.to_string())?
            .trim_matches('"')
            .to_string();
        let now = chrono::Utc::now().to_rfc3339();
        self.conn
            .execute(
                "INSERT INTO sync_queue (query_or_accession, gated_type, target_set, status, queued_at_utc)
                 VALUES (?1, ?2, ?3, 'queued', ?4)",
                params![query_or_accession, gate_key, target_set, now],
            )
            .map_err(|e| e.to_string())?;
        Ok(self.conn.last_insert_rowid())
    }

    pub fn list_sync_jobs(&self) -> Result<Vec<SyncQueueJob>, String> {
        let mut stmt = self
            .conn
            .prepare("SELECT id, query_or_accession, gated_type, target_set, status, queued_at_utc, last_error FROM sync_queue ORDER BY id DESC")
            .map_err(|e| e.to_string())?;
        let rows = stmt
            .query_map([], |r| {
                let gate_s: String = r.get(2)?;
                let gate: NcbiDataType = serde_json::from_str(&format!("\"{}\"", gate_s))
                    .unwrap_or(NcbiDataType::Nucleotide);
                Ok(SyncQueueJob {
                    id: r.get(0)?,
                    query_or_accession: r.get(1)?,
                    gated_type: gate,
                    target_set: r.get(3)?,
                    status: r.get(4)?,
                    queued_at_utc: r.get(5)?,
                    last_error: r.get(6)?,
                })
            })
            .map_err(|e| e.to_string())?;
        let mut jobs = Vec::new();
        for r in rows {
            jobs.push(r.map_err(|e| e.to_string())?);
        }
        Ok(jobs)
    }

    pub fn run_pending_sync(&self, harvester: &mut NcbiHarvester) -> Result<(usize, usize), String> {
        let jobs = self.list_sync_jobs()?;
        let mut ok_count = 0usize;
        let mut err_count = 0usize;

        for job in jobs.into_iter().filter(|j| j.status == "queued" || j.status == "error") {
            let outcome = if job.query_or_accession.contains(' ') {
                harvester
                    .search_gated(&job.query_or_accession, Some(job.gated_type), 5)
                    .and_then(|hits| {
                        let first = hits
                            .first()
                            .ok_or_else(|| "No matching NCBI hits found.".to_string())?;
                        harvester.download_gated_record(&first.accession, job.gated_type, None)
                    })
            } else {
                harvester.download_gated_record(&job.query_or_accession, job.gated_type, None)
            };

            match outcome {
                Ok(rec) => {
                    self.upsert_record(&rec)?;
                    if let Some(set_name) = &job.target_set {
                        let _ = self.upsert_set(set_name, &job.query_or_accession, &[rec.accession.clone()]);
                    }
                    let _ = self.conn.execute(
                        "UPDATE sync_queue SET status = 'synced', last_error = NULL WHERE id = ?1",
                        params![job.id],
                    );
                    ok_count += 1;
                }
                Err(err) => {
                    let _ = self.conn.execute(
                        "UPDATE sync_queue SET status = 'error', last_error = ?2 WHERE id = ?1",
                        params![job.id, err],
                    );
                    err_count += 1;
                }
            }
        }
        Ok((ok_count, err_count))
    }

    pub fn save_exported_slice(&self, slice: &ExportedRegionSlice) -> Result<(), String> {
        let slice_json = serde_json::to_string(slice).map_err(|e| e.to_string())?;
        self.conn
            .execute(
                "INSERT INTO saved_slices (parent_accession, start_pos, end_pos, format, created_at_utc, slice_json)
                 VALUES (?1, ?2, ?3, ?4, ?5, ?6)",
                params![
                    slice.parent_accession,
                    slice.start as i64,
                    slice.end as i64,
                    slice.format.extension(),
                    slice.created_at_utc,
                    slice_json
                ],
            )
            .map_err(|e| e.to_string())?;
        Ok(())
    }

    pub fn list_saved_slices(&self) -> Result<Vec<ExportedRegionSlice>, String> {
        let mut stmt = self
            .conn
            .prepare("SELECT slice_json FROM saved_slices ORDER BY id DESC")
            .map_err(|e| e.to_string())?;
        let rows = stmt
            .query_map([], |r| r.get::<_, String>(0))
            .map_err(|e| e.to_string())?;
        let mut out = Vec::new();
        for r in rows {
            let s = r.map_err(|e| e.to_string())?;
            out.push(serde_json::from_str(&s).map_err(|e| e.to_string())?);
        }
        Ok(out)
    }

    pub fn export_bundle(
        &self,
        active_gate: NcbiDataType,
        active_accession: Option<String>,
        active_set_name: Option<String>,
    ) -> Result<OfflineVaultBundle, String> {
        Ok(OfflineVaultBundle {
            schema_version: "ncbi-genome-vault-v1.1".to_string(),
            exported_at_utc: chrono::Utc::now().to_rfc3339(),
            active_gate,
            active_accession,
            active_set_name,
            records: self.list_records(None)?,
            sets: self.list_sets()?,
            saved_slices: self.list_saved_slices()?,
            pending_sync_jobs: self.list_sync_jobs()?,
        })
    }

    pub fn import_bundle(&self, bundle: &OfflineVaultBundle) -> Result<usize, String> {
        let mut count = 0usize;
        for rec in &bundle.records {
            self.upsert_record(rec)?;
            count += 1;
        }
        for set in &bundle.sets {
            self.upsert_set(&set.name, &set.query_origin, &set.member_accessions)?;
        }
        for slice in &bundle.saved_slices {
            self.save_exported_slice(slice)?;
        }
        Ok(count)
    }

    pub fn delete_set(&self, set_name: &str) -> Result<usize, String> {
        let trimmed = set_name.trim();
        let id_opt: Option<String> = self
            .conn
            .query_row(
                "SELECT id FROM vault_sets WHERE lower(name) = lower(?1)",
                params![trimmed],
                |r| r.get(0),
            )
            .ok();
        let Some(set_id) = id_opt else {
            return Ok(0);
        };
        let _ = self
            .conn
            .execute("DELETE FROM vault_set_members WHERE set_id = ?1", params![set_id]);
        self.conn
            .execute("DELETE FROM vault_sets WHERE id = ?1", params![set_id])
            .map_err(|e| format!("Failed deleting Set '{}': {}", trimmed, e))
    }

    pub fn rename_set(&self, old_name: &str, new_name: &str) -> Result<RecordSet, String> {
        let old_trim = old_name.trim();
        let new_trim = new_name.trim();
        if new_trim.is_empty() {
            return Err("New Set name cannot be empty.".to_string());
        }
        let existing = self
            .get_set_by_name(old_trim)?
            .ok_or_else(|| format!("Set '{}' not found.", old_trim))?;
        if !old_trim.eq_ignore_ascii_case(new_trim) && self.get_set_by_name(new_trim)?.is_some() {
            return Err(format!("A Set named '{}' already exists.", new_trim));
        }
        let now = chrono::Utc::now().to_rfc3339();
        self.conn
            .execute(
                "UPDATE vault_sets SET name = ?1, updated_at_utc = ?2 WHERE id = ?3",
                params![new_trim, now, existing.id],
            )
            .map_err(|e| format!("Failed renaming Set '{}': {}", old_trim, e))?;
        self.get_set_by_name(new_trim)?
            .ok_or_else(|| format!("Renamed Set '{}' could not be reloaded.", new_trim))
    }

    pub fn remove_member_from_set(&self, set_name: &str, accession: &str) -> Result<usize, String> {
        let Some(set) = self.get_set_by_name(set_name)? else {
            return Err(format!("Set '{}' not found.", set_name));
        };
        let deleted = self
            .conn
            .execute(
                "DELETE FROM vault_set_members WHERE set_id = ?1 AND accession = ?2",
                params![set.id, accession.trim()],
            )
            .map_err(|e| format!("Failed removing member '{}': {}", accession, e))?;
        let now = chrono::Utc::now().to_rfc3339();
        let _ = self.conn.execute(
            "UPDATE vault_sets SET updated_at_utc = ?1 WHERE id = ?2",
            params![now, set.id],
        );
        Ok(deleted)
    }

    pub fn delete_record(&self, accession: &str) -> Result<usize, String> {
        let acc = accession.trim();
        let _ = self
            .conn
            .execute("DELETE FROM vault_set_members WHERE accession = ?1", params![acc]);
        self.conn
            .execute("DELETE FROM vault_records WHERE accession = ?1", params![acc])
            .map_err(|e| format!("Failed deleting record '{}': {}", acc, e))
    }

    pub fn mark_sync_job_status(
        &self,
        job_id: i64,
        status: &str,
        last_error: Option<&str>,
    ) -> Result<(), String> {
        self.conn
            .execute(
                "UPDATE sync_queue SET status = ?2, last_error = ?3 WHERE id = ?1",
                params![job_id, status, last_error],
            )
            .map_err(|e| format!("Failed updating sync job {}: {}", job_id, e))?;
        Ok(())
    }
}
