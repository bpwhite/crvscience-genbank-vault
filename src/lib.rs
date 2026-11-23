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

//! # GenBankVault (`ncbi-genome-vault`)
//!
//! Native safe-Rust NCBI 5-type gated search/downloader, interactive multi-scale
//! genome & annotation viewer (`eframe`/`egui` 0.31 + `wgpu` 24.0), genomic region
//! sequence exporter, and offline SQLite WAL synchronization vault.

pub mod exporter;
pub mod gui;
pub mod icon;
pub mod models;
pub mod ncbi_client;
pub mod parsers;
pub mod query_router;
pub mod seed_catalog;
pub mod vault_sqlite;
