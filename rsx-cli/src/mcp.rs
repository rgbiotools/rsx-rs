// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Built-in Model Context Protocol (MCP) server over stdio JSON-RPC 2.0.
//!
//! Invoked via `rsx mcp`. Speaks newline-delimited JSON-RPC 2.0 on stdin/stdout
//! following the MCP specification (2025-11-25, with backwards-compatible
//! protocol version negotiation for 2025-06-18, 2025-03-26, and 2024-11-05).
//! Diagnostics go strictly to stderr so stdout remains a clean JSON-RPC stream.

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Write};
use std::path::Path;

use rsx_core::commands;
use rsx_core::compute_backend::PValueBackend;
use rsx_core::popmap::{GroupConfig, Popmap};
use rsx_core::run_profile::RunProfile;
use rsx_core::stats::DirectionalModel;
use rsx_core::test_method::{CorrectionMethod, TestMethod};
use serde_json::{Value, json};

const SUPPORTED_PROTOCOL_VERSIONS: &[&str] =
    &["2025-11-25", "2025-06-18", "2025-03-26", "2024-11-05"];
const DEFAULT_PROTOCOL_VERSION: &str = "2025-11-25";

const JSONRPC_PARSE_ERROR: i64 = -32700;
const JSONRPC_INVALID_REQUEST: i64 = -32600;
const JSONRPC_METHOD_NOT_FOUND: i64 = -32601;
const JSONRPC_INVALID_PARAMS: i64 = -32602;

/// Run the MCP stdio server until stdin reaches EOF.
pub fn run_stdio() -> Result<(), Box<dyn std::error::Error>> {
    let stdin = io::stdin();
    let stdout = io::stdout();
    let mut reader = stdin.lock();
    let mut writer = stdout.lock();
    serve_stream(&mut reader, &mut writer)
}

/// Serve JSON-RPC 2.0 requests from `reader` and write responses to `writer`.
pub fn serve_stream<R: BufRead, W: Write>(
    reader: &mut R,
    writer: &mut W,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut line = String::new();
    loop {
        line.clear();
        let bytes = reader.read_line(&mut line)?;
        if bytes == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }

        let response = match serde_json::from_str::<Value>(trimmed) {
            Ok(msg) => handle_message(&msg),
            Err(err) => Some(jsonrpc_error(
                Value::Null,
                JSONRPC_PARSE_ERROR,
                format!("parse error: {err}"),
            )),
        };

        if let Some(resp) = response {
            serde_json::to_writer(&mut *writer, &resp)?;
            writer.write_all(b"\n")?;
            writer.flush()?;
        }
    }
    Ok(())
}

fn jsonrpc_ok(id: Value, result: Value) -> Value {
    json!({
        "jsonrpc": "2.0",
        "id": id,
        "result": result,
    })
}

fn jsonrpc_error(id: Value, code: i64, message: impl Into<String>) -> Value {
    json!({
        "jsonrpc": "2.0",
        "id": id,
        "error": {
            "code": code,
            "message": message.into(),
        },
    })
}

fn tool_ok(text: String) -> Value {
    json!({
        "content": [{ "type": "text", "text": text }],
        "isError": false,
    })
}

fn tool_err(message: impl Into<String>) -> Value {
    json!({
        "content": [{ "type": "text", "text": message.into() }],
        "isError": true,
    })
}

fn handle_message(msg: &Value) -> Option<Value> {
    let obj = match msg.as_object() {
        Some(o) => o,
        None => {
            return Some(jsonrpc_error(
                Value::Null,
                JSONRPC_INVALID_REQUEST,
                "request must be a JSON object",
            ));
        }
    };

    let id = obj.get("id").cloned();
    let method = match obj.get("method").and_then(Value::as_str) {
        Some(m) => m,
        None => {
            // Responses or malformed messages without a method.
            return id.map(|req_id| {
                jsonrpc_error(req_id, JSONRPC_INVALID_REQUEST, "missing 'method' field")
            });
        }
    };

    // JSON-RPC notifications have no `id` and MUST NOT receive a response.
    let req_id = id?;

    let params = obj.get("params").cloned().unwrap_or_else(|| json!({}));

    let resp = match method {
        "initialize" => handle_initialize(req_id, &params),
        "ping" => jsonrpc_ok(req_id, json!({})),
        "tools/list" => jsonrpc_ok(req_id, json!({ "tools": tool_definitions() })),
        "tools/call" => handle_tool_call(req_id, &params),
        "resources/list" => jsonrpc_ok(req_id, json!({ "resources": resource_definitions() })),
        "resources/read" => handle_resource_read(req_id, &params),
        "prompts/list" => jsonrpc_ok(req_id, json!({ "prompts": prompt_definitions() })),
        "prompts/get" => handle_prompt_get(req_id, &params),
        other => jsonrpc_error(
            req_id,
            JSONRPC_METHOD_NOT_FOUND,
            format!("method not found: {other}"),
        ),
    };
    Some(resp)
}

fn handle_initialize(id: Value, params: &Value) -> Value {
    let requested = params
        .get("protocolVersion")
        .and_then(Value::as_str)
        .unwrap_or(DEFAULT_PROTOCOL_VERSION);
    let negotiated = if SUPPORTED_PROTOCOL_VERSIONS.contains(&requested) {
        requested
    } else {
        DEFAULT_PROTOCOL_VERSION
    };

    jsonrpc_ok(
        id,
        json!({
            "protocolVersion": negotiated,
            "capabilities": {
                "tools": { "listChanged": false },
                "resources": { "subscribe": false, "listChanged": false },
                "prompts": { "listChanged": false }
            },
            "serverInfo": {
                "name": "rsx",
                "title": "rsx RAD-seq Sex-Determination Toolkit",
                "version": env!("CARGO_PKG_VERSION"),
                "websiteUrl": "https://rsx.rgoswami.me/"
            },
            "instructions": "Use rsx tools to inspect RAD-seq popmaps and marker depth tables, validate TOML run profiles, and run bounded-memory frequency, depth, distribution, significance, Bayesian triage, and streaming PCA analyses. Always specify groups explicitly (e.g. [\"M\", \"F\"]) for byte-compatible RADSex comparisons."
        }),
    )
}

fn tool_definitions() -> Value {
    json!([
        {
            "name": "rsx_version",
            "title": "rsx Version & Build Features",
            "description": "Return rsx CLI version, compiled optional features (map, cuda, parquet-io, mpi), citation DOI, and documentation links.",
            "inputSchema": {
                "type": "object",
                "properties": {},
                "additionalProperties": false
            }
        },
        {
            "name": "rsx_inspect_popmap",
            "title": "Inspect Population Map",
            "description": "Parse and summarize a RAD-seq population map TSV (individual<TAB>group): returns total individuals, per-group counts, and auto-resolved group pair if exactly two groups exist.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "popmap": {
                        "type": "string",
                        "description": "Path to population map TSV file"
                    }
                },
                "required": ["popmap"]
            }
        },
        {
            "name": "rsx_inspect_markers_header",
            "title": "Inspect Marker Depth Table Header",
            "description": "Read only the header of a marker depth table without loading all rows into memory: reports file size, optional #Number of markers header count, individual count, and individual column names.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "markers_table": {
                        "type": "string",
                        "description": "Path to marker depth table TSV from `rsx process`"
                    }
                },
                "required": ["markers_table"]
            }
        },
        {
            "name": "rsx_validate_profile",
            "title": "Validate TOML Run Profile",
            "description": "Parse and validate a schema_version = 1 rsx TOML run profile from raw TOML text or a file path, returning the canonical hydrated TOML and SHA-256 digest.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "toml_text": {
                        "type": "string",
                        "description": "Raw TOML profile content (provide either toml_text or path)"
                    },
                    "path": {
                        "type": "string",
                        "description": "Path to a TOML run profile file"
                    }
                }
            }
        },
        {
            "name": "rsx_run_freq",
            "title": "Run Marker Frequency Histogram",
            "description": "Run `rsx freq` to compute the histogram of how many individuals carry each marker at depth >= min_depth.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "markers_table": { "type": "string", "description": "Input marker depth table TSV" },
                    "output_file": { "type": "string", "description": "Output frequency TSV path" },
                    "min_depth": { "type": "integer", "minimum": 0, "default": 1, "description": "Minimum depth threshold (default: 1)" }
                },
                "required": ["markers_table", "output_file"]
            }
        },
        {
            "name": "rsx_run_depth",
            "title": "Run Per-Individual Depth Summary",
            "description": "Run `rsx depth` (single-pass exact two-tier histogram medians) and return the per-individual summary table.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "markers_table": { "type": "string", "description": "Input marker depth table TSV" },
                    "popmap": { "type": "string", "description": "Population map TSV" },
                    "output_file": { "type": "string", "description": "Output depth summary TSV path" },
                    "min_frequency": { "type": "number", "minimum": 0.0, "maximum": 1.0, "default": 0.75, "description": "Minimum fraction of individuals carrying a marker (default: 0.75)" }
                },
                "required": ["markers_table", "popmap", "output_file"]
            }
        },
        {
            "name": "rsx_run_distrib",
            "title": "Run Group Presence Distribution",
            "description": "Run `rsx distrib` to compute the 2D presence-count contingency table and association tests between two groups.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "markers_table": { "type": "string", "description": "Input marker depth table TSV" },
                    "popmap": { "type": "string", "description": "Population map TSV" },
                    "output_file": { "type": "string", "description": "Output distribution TSV path" },
                    "min_depth": { "type": "integer", "minimum": 0, "default": 1 },
                    "groups": {
                        "type": "array",
                        "items": { "type": "string" },
                        "minItems": 2,
                        "maxItems": 2,
                        "description": "Optional two-element group pair, e.g. [\"M\", \"F\"]"
                    },
                    "signif_threshold": { "type": "number", "default": 0.05 },
                    "correction": { "type": "string", "enum": ["bonferroni", "fdr", "none"], "default": "bonferroni" },
                    "test": { "type": "string", "enum": ["chisq", "fisher", "gtest"], "default": "chisq" },
                    "bayes": { "type": "boolean", "default": false }
                },
                "required": ["markers_table", "popmap", "output_file"]
            }
        },
        {
            "name": "rsx_run_signif",
            "title": "Run Significant Marker Extraction",
            "description": "Run `rsx signif` to extract markers significantly associated with a group under chisq, fisher, or gtest with bonferroni, fdr, or none correction.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "markers_table": { "type": "string", "description": "Input marker depth table TSV" },
                    "popmap": { "type": "string", "description": "Population map TSV" },
                    "output_file": { "type": "string", "description": "Output TSV or FASTA path" },
                    "min_depth": { "type": "integer", "minimum": 0, "default": 1 },
                    "groups": {
                        "type": "array",
                        "items": { "type": "string" },
                        "minItems": 2,
                        "maxItems": 2
                    },
                    "signif_threshold": { "type": "number", "default": 0.05 },
                    "correction": { "type": "string", "enum": ["bonferroni", "fdr", "none"], "default": "bonferroni" },
                    "test": { "type": "string", "enum": ["chisq", "fisher", "gtest"], "default": "chisq" },
                    "output_fasta": { "type": "boolean", "default": false },
                    "bayes": { "type": "boolean", "default": false }
                },
                "required": ["markers_table", "popmap", "output_file"]
            }
        },
        {
            "name": "rsx_run_triage",
            "title": "Run Bayesian Candidate Triage",
            "description": "Run `rsx triage` combining strict Bonferroni calls, directional Bayes factors, and posterior sex-linkage probabilities, returning candidate class counts and top hits.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "markers_table": { "type": "string", "description": "Input marker depth table TSV" },
                    "popmap": { "type": "string", "description": "Population map TSV" },
                    "output_file": { "type": "string", "description": "Output triage TSV path" },
                    "min_depth": { "type": "integer", "minimum": 0, "default": 1 },
                    "groups": {
                        "type": "array",
                        "items": { "type": "string" },
                        "minItems": 2,
                        "maxItems": 2
                    },
                    "signif_threshold": { "type": "number", "default": 0.05 },
                    "posterior_threshold": { "type": "number", "default": 0.9 },
                    "bayes_factor_threshold": { "type": "number", "default": 10.0 }
                },
                "required": ["markers_table", "popmap", "output_file"]
            }
        },
        {
            "name": "rsx_run_pca",
            "title": "Run Streaming Sample-Space PCA",
            "description": "Run `rsx pca` using sparse-adaptive exact Gram accumulation and broken-stick dimensionality diagnostics, returning summary.txt and output paths.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "markers_table": { "type": "string", "description": "Input marker depth table TSV" },
                    "output_dir": { "type": "string", "description": "Output directory for eigenvalues.tsv, loadings.tsv, sample_scores.tsv, summary.txt" },
                    "min_depth": { "type": "integer", "minimum": 0, "default": 1 },
                    "components": { "type": "integer", "minimum": 1, "description": "Optional number of leading PCs to write" }
                },
                "required": ["markers_table", "output_dir"]
            }
        }
    ])
}

fn req_str<'a>(args: &'a Value, key: &str) -> Result<&'a str, String> {
    args.get(key)
        .and_then(Value::as_str)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| format!("missing or empty required string argument '{key}'"))
}

fn opt_u16(args: &Value, key: &str, default: u16) -> Result<u16, String> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(default),
        Some(v) => v
            .as_u64()
            .and_then(|n| u16::try_from(n).ok())
            .ok_or_else(|| format!("'{key}' must be an integer in 0..=65535")),
    }
}

fn opt_f64(args: &Value, key: &str, default: f64) -> Result<f64, String> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(default),
        Some(v) => v
            .as_f64()
            .ok_or_else(|| format!("'{key}' must be a finite number")),
    }
}

fn opt_bool(args: &Value, key: &str, default: bool) -> Result<bool, String> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(default),
        Some(v) => v
            .as_bool()
            .ok_or_else(|| format!("'{key}' must be a boolean")),
    }
}

fn opt_groups(args: &Value) -> Result<(String, String), String> {
    match args.get("groups") {
        None | Some(Value::Null) => Ok((String::new(), String::new())),
        Some(Value::Array(arr)) if arr.len() == 2 => {
            let g1 = arr[0]
                .as_str()
                .filter(|s| !s.is_empty())
                .ok_or_else(|| "groups[0] must be a non-empty string".to_string())?;
            let g2 = arr[1]
                .as_str()
                .filter(|s| !s.is_empty())
                .ok_or_else(|| "groups[1] must be a non-empty string".to_string())?;
            Ok((g1.to_string(), g2.to_string()))
        }
        Some(_) => Err("'groups' must be a two-element array of non-empty group names".to_string()),
    }
}

fn preview_file(path: &str, max_lines: usize) -> Result<(usize, String), String> {
    let file = File::open(path).map_err(|e| format!("cannot read output {path}: {e}"))?;
    let reader = BufReader::new(file);
    let mut total = 0usize;
    let mut preview = Vec::new();
    for line in reader.lines() {
        let line = line.map_err(|e| format!("error reading {path}: {e}"))?;
        if total < max_lines {
            preview.push(line);
        }
        total += 1;
    }
    Ok((total, preview.join("\n")))
}

fn handle_tool_call(id: Value, params: &Value) -> Value {
    let Some(name) = params.get("name").and_then(Value::as_str) else {
        return jsonrpc_error(id, JSONRPC_INVALID_PARAMS, "missing tool 'name'");
    };
    let args = params
        .get("arguments")
        .cloned()
        .unwrap_or_else(|| json!({}));

    let outcome: Result<String, String> = match name {
        "rsx_version" => call_version(),
        "rsx_inspect_popmap" => call_inspect_popmap(&args),
        "rsx_inspect_markers_header" => call_inspect_markers_header(&args),
        "rsx_validate_profile" => call_validate_profile(&args),
        "rsx_run_freq" => call_run_freq(&args),
        "rsx_run_depth" => call_run_depth(&args),
        "rsx_run_distrib" => call_run_distrib(&args),
        "rsx_run_signif" => call_run_signif(&args),
        "rsx_run_triage" => call_run_triage(&args),
        "rsx_run_pca" => call_run_pca(&args),
        unknown => {
            return jsonrpc_error(
                id,
                JSONRPC_INVALID_PARAMS,
                format!("unknown tool: {unknown}"),
            );
        }
    };

    match outcome {
        Ok(text) => jsonrpc_ok(id, tool_ok(text)),
        Err(msg) => jsonrpc_ok(id, tool_err(msg)),
    }
}

fn call_version() -> Result<String, String> {
    let features = json!({
        "map": cfg!(feature = "map"),
        "cuda": cfg!(feature = "cuda"),
        "parquet_io": cfg!(feature = "parquet-io"),
        "mpi": cfg!(feature = "mpi"),
    });
    let payload = json!({
        "name": "rsx",
        "version": env!("CARGO_PKG_VERSION"),
        "features": features,
        "paper_doi": "10.1186/s12859-026-06628-4",
        "docs_url": "https://rsx.rgoswami.me/",
        "repository": "https://github.com/rgbiotools/rsx-rs",
        "eessi_module": "rsx/0.2.10-GCCcore-15.2.0 (EESSI 2026.06)"
    });
    serde_json::to_string_pretty(&payload).map_err(|e| e.to_string())
}

fn call_inspect_popmap(args: &Value) -> Result<String, String> {
    let path = req_str(args, "popmap")?;
    let popmap = Popmap::from_file(Path::new(path)).map_err(|e| e.to_string())?;
    let group_counts: BTreeMap<String, u32> = popmap
        .group_counts
        .iter()
        .map(|(k, &v)| (k.clone(), v))
        .collect();
    let mut cfg = GroupConfig::default();
    let resolved_groups = popmap
        .resolve_groups(&mut cfg)
        .ok()
        .map(|()| vec![cfg.group1, cfg.group2]);
    let payload = json!({
        "popmap": path,
        "n_individuals": popmap.n_individuals,
        "n_groups": group_counts.len(),
        "group_counts": group_counts,
        "auto_resolved_groups": resolved_groups,
    });
    serde_json::to_string_pretty(&payload).map_err(|e| e.to_string())
}

fn call_inspect_markers_header(args: &Value) -> Result<String, String> {
    let path = req_str(args, "markers_table")?;
    let metadata = fs::metadata(path).map_err(|e| format!("cannot stat {path}: {e}"))?;
    let file = File::open(path).map_err(|e| format!("cannot open {path}: {e}"))?;
    let mut reader = BufReader::new(file);

    let mut first = String::new();
    let mut header_line = String::new();
    let mut comment_markers: Option<u64> = None;

    if reader
        .read_line(&mut first)
        .map_err(|e| format!("error reading {path}: {e}"))?
        == 0
    {
        return Err(format!("markers table {path} is empty"));
    }

    if first.starts_with('#') {
        if let Some((_, rhs)) = first.split_once(':') {
            comment_markers = rhs.trim().parse::<u64>().ok();
        }
        reader
            .read_line(&mut header_line)
            .map_err(|e| format!("error reading header of {path}: {e}"))?;
    } else {
        header_line = first;
    }

    let cols: Vec<&str> = header_line
        .trim_end_matches(&['\r', '\n'][..])
        .split('\t')
        .collect();
    if cols.len() < 2 || cols[0] != "id" || cols[1] != "sequence" {
        return Err(format!(
            "invalid marker depth table header in {path}: expected 'id\\tsequence\\t<individuals...>'"
        ));
    }
    let individuals = &cols[2..];
    let payload = json!({
        "markers_table": path,
        "file_bytes": metadata.len(),
        "header_marker_count": comment_markers,
        "n_individuals": individuals.len(),
        "individuals_preview": individuals.iter().take(25).collect::<Vec<_>>(),
        "truncated_individuals": individuals.len() > 25,
    });
    serde_json::to_string_pretty(&payload).map_err(|e| e.to_string())
}

fn call_validate_profile(args: &Value) -> Result<String, String> {
    let raw = match (
        args.get("toml_text").and_then(Value::as_str),
        args.get("path").and_then(Value::as_str),
    ) {
        (Some(text), _) => text.to_string(),
        (None, Some(path)) => {
            fs::read_to_string(path).map_err(|e| format!("cannot read {path}: {e}"))?
        }
        (None, None) => {
            return Err("provide either 'toml_text' or 'path' to rsx_validate_profile".to_string());
        }
    };

    let profile = RunProfile::parse_toml(&raw).map_err(|e| format!("invalid profile: {e}"))?;
    let hydrated = profile.to_toml().map_err(|e| e.to_string())?;
    let payload = json!({
        "valid": true,
        "schema_version": profile.schema_version,
        "profile_name": profile.profile_name,
        "command": profile.command_name(),
        "hydrated_toml": hydrated,
    });
    serde_json::to_string_pretty(&payload).map_err(|e| e.to_string())
}

fn call_run_freq(args: &Value) -> Result<String, String> {
    let markers_table = req_str(args, "markers_table")?.to_string();
    let output_file = req_str(args, "output_file")?.to_string();
    let min_depth = opt_u16(args, "min_depth", 1)?;

    commands::freq::run(&commands::freq::FreqParams {
        markers_table_path: markers_table,
        output_file_path: output_file.clone(),
        min_depth,
    })
    .map_err(|e| e.to_string())?;

    let (lines, preview) = preview_file(&output_file, 30)?;
    let cite = rsx_core::citations::for_methods("freq", None, None, false).format_notice();
    Ok(format!(
        "Wrote frequency histogram to {output_file} ({lines} lines).\n\n{preview}\n\n{cite}"
    ))
}

fn call_run_depth(args: &Value) -> Result<String, String> {
    let markers_table = req_str(args, "markers_table")?.to_string();
    let popmap = req_str(args, "popmap")?.to_string();
    let output_file = req_str(args, "output_file")?.to_string();
    let min_frequency = opt_f64(args, "min_frequency", 0.75)? as f32;

    commands::depth::run(&commands::depth::DepthParams {
        markers_table_path: markers_table,
        popmap_file_path: popmap,
        output_file_path: output_file.clone(),
        min_frequency,
        streaming: false,
    })
    .map_err(|e| e.to_string())?;

    let (lines, preview) = preview_file(&output_file, 30)?;
    let cite = rsx_core::citations::for_methods("depth", None, None, false).format_notice();
    Ok(format!(
        "Wrote depth summary to {output_file} ({lines} lines).\n\n{preview}\n\n{cite}"
    ))
}

fn call_run_distrib(args: &Value) -> Result<String, String> {
    let markers_table = req_str(args, "markers_table")?.to_string();
    let popmap = req_str(args, "popmap")?.to_string();
    let output_file = req_str(args, "output_file")?.to_string();
    let min_depth = opt_u16(args, "min_depth", 1)?;
    let (group1, group2) = opt_groups(args)?;
    let signif_threshold = opt_f64(args, "signif_threshold", 0.05)? as f32;
    let corr_str = args
        .get("correction")
        .and_then(Value::as_str)
        .unwrap_or("bonferroni");
    let test_str = args.get("test").and_then(Value::as_str).unwrap_or("chisq");
    let output_bayes = opt_bool(args, "bayes", false)?;

    let correction = CorrectionMethod::parse_str(corr_str).map_err(|e| e.to_string())?;
    let test_method = TestMethod::parse_str(test_str).map_err(|e| e.to_string())?;

    commands::distrib::run(&commands::distrib::DistribParams {
        markers_table_path: markers_table,
        popmap_file_path: popmap,
        output_file_path: output_file.clone(),
        min_depth,
        signif_threshold,
        correction,
        test_method,
        output_bayes,
        bayes_model: DirectionalModel::directional_screening_v1(),
        group1,
        group2,
    })
    .map_err(|e| e.to_string())?;

    let (lines, preview) = preview_file(&output_file, 25)?;
    let cite = rsx_core::citations::for_methods(
        "distrib",
        Some(test_method),
        Some(correction),
        output_bayes,
    )
    .format_notice();
    Ok(format!(
        "Wrote distribution table to {output_file} ({lines} lines).\n\n{preview}\n\n{cite}"
    ))
}

fn call_run_signif(args: &Value) -> Result<String, String> {
    let markers_table = req_str(args, "markers_table")?.to_string();
    let popmap = req_str(args, "popmap")?.to_string();
    let output_file = req_str(args, "output_file")?.to_string();
    let min_depth = opt_u16(args, "min_depth", 1)?;
    let (group1, group2) = opt_groups(args)?;
    let signif_threshold = opt_f64(args, "signif_threshold", 0.05)? as f32;
    let corr_str = args
        .get("correction")
        .and_then(Value::as_str)
        .unwrap_or("bonferroni");
    let test_str = args.get("test").and_then(Value::as_str).unwrap_or("chisq");
    let output_fasta = opt_bool(args, "output_fasta", false)?;
    let output_bayes = opt_bool(args, "bayes", false)?;

    let correction = CorrectionMethod::parse_str(corr_str).map_err(|e| e.to_string())?;
    let test_method = TestMethod::parse_str(test_str).map_err(|e| e.to_string())?;

    commands::signif::run_with_backend(
        &commands::signif::SignifParams {
            markers_table_path: markers_table,
            popmap_file_path: popmap,
            output_file_path: output_file.clone(),
            min_depth,
            signif_threshold,
            correction,
            test_method,
            output_fasta,
            output_bayes,
            bayes_model: DirectionalModel::directional_screening_v1(),
            group1,
            group2,
        },
        PValueBackend::Cpu,
    )
    .map_err(|e| e.to_string())?;

    let (lines, preview) = preview_file(&output_file, 20)?;
    let cite = rsx_core::citations::for_methods(
        "signif",
        Some(test_method),
        Some(correction),
        output_bayes,
    )
    .format_notice();
    Ok(format!(
        "Wrote significant markers to {output_file} ({lines} lines).\n\n{preview}\n\n{cite}"
    ))
}

fn call_run_triage(args: &Value) -> Result<String, String> {
    let markers_table = req_str(args, "markers_table")?.to_string();
    let popmap = req_str(args, "popmap")?.to_string();
    let output_file = req_str(args, "output_file")?.to_string();
    let min_depth = opt_u16(args, "min_depth", 1)?;
    let (group1, group2) = opt_groups(args)?;
    let signif_threshold = opt_f64(args, "signif_threshold", 0.05)? as f32;
    let posterior_threshold = opt_f64(args, "posterior_threshold", 0.9)?;
    let bayes_factor_threshold = opt_f64(args, "bayes_factor_threshold", 10.0)?;

    commands::triage::run(&commands::triage::TriageParams {
        markers_table_path: markers_table,
        popmap_file_path: popmap,
        output_file_path: output_file.clone(),
        min_depth,
        signif_threshold,
        posterior_threshold,
        bayes_factor_threshold,
        bayes_model: DirectionalModel::directional_screening_v1(),
        group1,
        group2,
        backend: PValueBackend::Cpu,
    })
    .map_err(|e| e.to_string())?;

    let file = File::open(&output_file).map_err(|e| format!("cannot read {output_file}: {e}"))?;
    let mut class_counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut rows = 0usize;
    let mut preview = Vec::new();
    for line in BufReader::new(file).lines() {
        let line = line.map_err(|e| e.to_string())?;
        if preview.len() < 15 {
            preview.push(line.clone());
        }
        if line.starts_with('#') || line.starts_with("id\t") || line.is_empty() {
            continue;
        }
        rows += 1;
        if let Some(cls) = line.rsplit('\t').next() {
            *class_counts.entry(cls.to_string()).or_insert(0) += 1;
        }
    }

    let cite_set = rsx_core::citations::for_methods(
        "triage",
        Some(TestMethod::ChiSquared),
        Some(CorrectionMethod::Bonferroni),
        true,
    );
    let citations: Vec<Value> = cite_set
        .entries
        .iter()
        .map(|entry| {
            json!({
                "key": entry.key,
                "method": entry.method,
                "citation": entry.short,
                "doi": format!("https://doi.org/{}", entry.doi),
            })
        })
        .collect();

    let summary = json!({
        "output_file": output_file,
        "retained_candidates": rows,
        "candidate_classes": class_counts,
        "preview": preview,
        "citations": citations,
    });
    serde_json::to_string_pretty(&summary).map_err(|e| e.to_string())
}

fn call_run_pca(args: &Value) -> Result<String, String> {
    let markers_table = req_str(args, "markers_table")?.to_string();
    let output_dir = req_str(args, "output_dir")?.to_string();
    let min_depth = opt_u16(args, "min_depth", 1)?;
    let n_components = match args.get("components") {
        None | Some(Value::Null) => None,
        Some(v) => Some(
            v.as_u64()
                .filter(|&n| n >= 1)
                .map(|n| n as usize)
                .ok_or_else(|| "'components' must be an integer >= 1".to_string())?,
        ),
    };

    commands::pca::run(&commands::pca::PcaParams {
        markers_table_path: markers_table,
        output_dir: output_dir.clone(),
        min_depth,
        n_components,
        backend: PValueBackend::Cpu,
    })
    .map_err(|e| e.to_string())?;

    let summary_path = Path::new(&output_dir).join("summary.txt");
    let summary_txt = fs::read_to_string(&summary_path)
        .map_err(|e| format!("cannot read {}: {e}", summary_path.display()))?;
    let cite = rsx_core::citations::for_methods("pca", None, None, false).format_notice();
    Ok(format!(
        "Wrote PCA outputs to {output_dir} (eigenvalues.tsv, loadings.tsv, sample_scores.tsv, summary.txt).\n\n{summary_txt}\n\n{cite}"
    ))
}

fn resource_definitions() -> Value {
    json!([
        {
            "uri": "rsx://docs/overview",
            "name": "overview.md",
            "title": "rsx-rs Overview & Architecture",
            "description": "High-level summary of rsx capabilities, streaming memory bounds, bindings, and distribution channels.",
            "mimeType": "text/markdown"
        },
        {
            "uri": "rsx://docs/commands",
            "name": "commands.md",
            "title": "rsx CLI Command Reference",
            "description": "Quick reference for all rsx CLI subcommands, flags, and TSV output formats.",
            "mimeType": "text/markdown"
        },
        {
            "uri": "rsx://docs/citation",
            "name": "citation.md",
            "title": "rsx Citation & Zenodo Archives",
            "description": "BMC Bioinformatics (2026) citation, BibTeX entry, and Zenodo archive DOIs.",
            "mimeType": "text/markdown"
        },
        {
            "uri": "rsx://docs/eessi-hpc",
            "name": "eessi-hpc.md",
            "title": "EESSI & EasyBuild HPC Usage",
            "description": "Zero-compile HPC usage on EESSI 2026.06 and EasyBuild clusters.",
            "mimeType": "text/markdown"
        }
    ])
}

fn handle_resource_read(id: Value, params: &Value) -> Value {
    let Some(uri) = params.get("uri").and_then(Value::as_str) else {
        return jsonrpc_error(id, JSONRPC_INVALID_PARAMS, "missing resource 'uri'");
    };

    let text = match uri {
        "rsx://docs/overview" => format!(
            "# rsx-rs v{}\n\n\
High-performance bounded-memory streaming Rust toolkit for RAD-seq sex determination.\n\n\
- **RADSex-compatible commands**: `process`, `distrib`, `signif`, `freq`, `depth`, `map`, `subset`.\n\
- **Extensions**: Bayesian candidate `triage`, external-sort `merge`, streaming exact-Gram `pca` (with broken-stick dimensionality diagnostics), strict TOML `--profile` reproducibility archives, and stdio `mcp` server.\n\
- **Bindings**: Rust (`rsxcore`), Python (`pyrsx` on PyPI), R (`rsxr` in-process `.Call` over `rsx.h`), and C (`rsx.h`).\n\
- **Docs**: https://rsx.rgoswami.me/\n\
- **Repo**: https://github.com/rgbiotools/rsx-rs\n",
            env!("CARGO_PKG_VERSION")
        ),
        "rsx://docs/commands" => "\
# rsx CLI Quick Reference\n\n\
```bash\n\
rsx process -i reads/ -o markers.tsv -T 8 -d 5\n\
rsx freq    -t markers.tsv -o freq.tsv -d 5\n\
rsx depth   -t markers.tsv -p popmap.tsv -o depth.tsv\n\
rsx distrib -t markers.tsv -p popmap.tsv -o distrib.tsv -G M,F --correction fdr --bayes\n\
rsx signif  -t markers.tsv -p popmap.tsv -o signif.tsv -G M,F --test fisher --correction fdr --bayes\n\
rsx triage  -t markers.tsv -p popmap.tsv -o triage.tsv -G M,F -d 10\n\
rsx subset  -t markers.tsv -p popmap.tsv -o subset.tsv -G M,F -d 5 -m 3 -N 0\n\
rsx map     -t markers.tsv -p popmap.tsv -g genome.fa -o map.tsv -G M,F -d 5\n\
rsx pca     -t markers.tsv -o pca_out/ -d 5 -r 10\n\
rsx merge   shard1.tsv shard2.tsv -o merged.tsv\n\
rsx mcp\n\
```\n\n\
Always specify `-G M,F` explicitly when comparing byte-for-byte against C++ RADSex.\n"
            .to_string(),
        "rsx://docs/citation" => format!(
            "# Citation\n\n\
Goswami R, Goswami R (2026). *rsx: a high-performance streaming toolkit for RAD-seq sex determination*. BMC Bioinformatics. https://doi.org/10.1186/s12859-026-06628-4\n\n\
- Preprint: https://arxiv.org/abs/2606.06434\n\
- Zenodo archive: https://doi.org/10.5281/zenodo.20531538\n\
- Original RADSex: Feron et al., *Molecular Ecology Resources* (2021), https://doi.org/10.1111/1755-0998.13360\n\n\
## Method-specific citations (`rsx cite --all --format bibtex`)\n\n\
```bibtex\n{}\n```\n",
            rsx_core::citations::all_citations_set().format_bibtex()
        ),
        "rsx://docs/eessi-hpc" => "\
# EESSI & EasyBuild HPC Usage\n\n\
`rsx` is included in **EESSI 2026.06** (contributed by Ruhila Goswami in `EESSI/software-layer#1681` and `easybuilders/easybuild-easyconfigs#26973`).\n\n\
```bash\n\
source /cvmfs/software.eessi.io/versions/2026.06/init/bash\n\
module load rsx/0.2.10-GCCcore-15.2.0\n\
rsx --version\n\
```\n"
            .to_string(),
        other => {
            return jsonrpc_error(
                id,
                JSONRPC_INVALID_PARAMS,
                format!("unknown resource URI: {other}"),
            );
        }
    };

    jsonrpc_ok(
        id,
        json!({
            "contents": [{
                "uri": uri,
                "mimeType": "text/markdown",
                "text": text,
            }]
        }),
    )
}

fn prompt_definitions() -> Value {
    json!([
        {
            "name": "radsex-sex-determination-workflow",
            "title": "End-to-End RAD-seq Sex Determination Workflow",
            "description": "Guided checklist to inspect inputs, run QC (depth, freq, pca), and discover sex-linked markers with distrib, signif, and triage.",
            "arguments": [
                {
                    "name": "markers_table",
                    "description": "Path to marker depth table TSV",
                    "required": false
                },
                {
                    "name": "popmap",
                    "description": "Path to population map TSV",
                    "required": false
                },
                {
                    "name": "groups",
                    "description": "Comma-separated group pair, e.g. M,F",
                    "required": false
                }
            ]
        },
        {
            "name": "bayesian-triage-interpretation",
            "title": "Interpret Bayesian Triage Output",
            "description": "Guide for interpreting rsx triage candidate classes (strict+posterior, strict_only, posterior_only, bayes_factor_only, exploratory) and choosing follow-up validation.",
            "arguments": [
                {
                    "name": "triage_file",
                    "description": "Path to triage TSV file",
                    "required": false
                }
            ]
        }
    ])
}

fn handle_prompt_get(id: Value, params: &Value) -> Value {
    let Some(name) = params.get("name").and_then(Value::as_str) else {
        return jsonrpc_error(id, JSONRPC_INVALID_PARAMS, "missing prompt 'name'");
    };
    let args = params
        .get("arguments")
        .and_then(Value::as_object)
        .cloned()
        .unwrap_or_default();

    let text = match name {
        "radsex-sex-determination-workflow" => {
            let markers = args
                .get("markers_table")
                .and_then(Value::as_str)
                .unwrap_or("markers.tsv");
            let popmap = args
                .get("popmap")
                .and_then(Value::as_str)
                .unwrap_or("popmap.tsv");
            let groups = args.get("groups").and_then(Value::as_str).unwrap_or("M,F");
            format!(
                "Guide a RAD-seq sex-determination analysis using rsx on markers table `{markers}`, popmap `{popmap}`, and groups `{groups}`:\n\
1. Call `rsx_inspect_popmap` on `{popmap}` and `rsx_inspect_markers_header` on `{markers}` to verify sample counts and group balance.\n\
2. Run `rsx_run_depth` and `rsx_run_freq` to check library-size outliers and choose a defensible `min_depth` (typically 5 or 10).\n\
3. Run `rsx_run_pca` to inspect whether leading PCs reflect population structure or library size (check broken-stick significant PCs in `summary.txt`).\n\
4. Run `rsx_run_distrib` with `bayes: true` and `rsx_run_triage` to separate strict Bonferroni hits from posterior-supported candidates.\n\
5. Summarize candidate classes, group penetrance, bias direction, and next biological validation steps."
            )
        }
        "bayesian-triage-interpretation" => {
            let triage = args
                .get("triage_file")
                .and_then(Value::as_str)
                .unwrap_or("triage.tsv");
            format!(
                "Interpret the `rsx triage` results in `{triage}`:\n\
- `strict+posterior`: passes both Bonferroni strict threshold and Posterior P(sex-linked) cutoff — highest-confidence sex-linked markers.\n\
- `posterior_only` / `bayes_factor_only`: strong directional Bayesian evidence when cohort size limits Bonferroni power; inspect group penetrance and bias direction.\n\
- `strict_only`: low frequentist p-value but lower directional posterior — check for partial linkage, batch effects, or unbalanced missingness.\n\
- `exploratory`: emitted only when no marker clears thresholds, surfacing the strongest candidate for sanity checking."
            )
        }
        other => {
            return jsonrpc_error(
                id,
                JSONRPC_INVALID_PARAMS,
                format!("unknown prompt: {other}"),
            );
        }
    };

    jsonrpc_ok(
        id,
        json!({
            "description": format!("Prompt '{name}' for rsx RAD-seq analysis"),
            "messages": [{
                "role": "user",
                "content": {
                    "type": "text",
                    "text": text
                }
            }]
        }),
    )
}
