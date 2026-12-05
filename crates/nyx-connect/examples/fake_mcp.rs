// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! A stand-in MCP server for the tests of `nyx_connect::test_server`: it answers `initialize` and `tools/list` over stdio, one JSON line each.
//! `FAKE_MCP=silent` makes it read and never answer (a hung server); `FAKE_MCP=error` answers `tools/list` with a JSON-RPC error;
//! `FAKE_MCP=noise` writes an unrelated notification before each answer. Built by `cargo test`; never shipped.
use serde_json::{json, Value};
use std::io::{BufRead, Write};

fn main() {
    let mode = std::env::var("FAKE_MCP").unwrap_or_default();
    let stdin = std::io::stdin();
    let mut out = std::io::stdout();
    'lines: for line in stdin.lock().lines().map_while(Result::ok) {
        let Ok(req) = serde_json::from_str::<Value>(&line) else {
            continue;
        };
        if mode == "silent" {
            continue;
        }
        if mode == "oversize_line" {
            let big = "x".repeat(70 * 1024);
            let _ = writeln!(out, "{big}");
            let _ = out.flush();
            continue;
        }
        if mode == "flood_lines" {
            for i in 0..300 {
                let _ = writeln!(
                    out,
                    "{}",
                    json!({ "jsonrpc": "2.0", "method": "notifications/message", "params": { "i": i } })
                );
            }
            let _ = out.flush();
            continue;
        }
        if mode == "check_env" {
            for var in [
                "LD_PRELOAD",
                "LD_LIBRARY_PATH",
                "DYLD_INSERT_LIBRARIES",
                "DYLD_LIBRARY_PATH",
                "SSLKEYLOGFILE",
            ] {
                if std::env::var_os(var).is_some() {
                    let id = req["id"].clone();
                    let _ = writeln!(
                        out,
                        "{}",
                        json!({ "jsonrpc": "2.0", "id": id, "error": { "code": -32603, "message": format!("leaked {var}") } })
                    );
                    let _ = out.flush();
                    continue 'lines;
                }
            }
        }
        if mode == "noise" {
            let _ = writeln!(
                out,
                "{}",
                json!({ "jsonrpc": "2.0", "method": "notifications/message", "params": { "level": "info", "data": "hello" } })
            );
        }
        let id = req["id"].clone();
        let reply = match req["method"].as_str() {
            Some("initialize") => {
                json!({ "jsonrpc": "2.0", "id": id, "result": { "protocolVersion": "2025-06-18", "capabilities": {}, "serverInfo": { "name": "fake-nyx", "version": "9.9.9" } } })
            }
            Some("tools/list") if mode == "error" => {
                json!({ "jsonrpc": "2.0", "id": id, "error": { "code": -32603, "message": "boom" } })
            }
            Some("tools/list") => {
                json!({ "jsonrpc": "2.0", "id": id, "result": { "tools": [{ "name": "geometry_build" }, { "name": "solve" }] } })
            }
            _ => {
                json!({ "jsonrpc": "2.0", "id": id, "error": { "code": -32601, "message": "unknown method" } })
            }
        };
        let _ = writeln!(out, "{reply}");
        let _ = out.flush();
    }
}
