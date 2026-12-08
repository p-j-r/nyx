// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Deterministic stdio MCP AX regression suite (Milestone 1B):
//! 1. Schema token budget check (4 tools under 8 KiB)
//! 2. Inline geometry & mesh image round-trip (+ pre-solve `Step::Running` preview)
//! 3. Max-2 inline images per call cap & buffer drainage across calls
//! 4. `--read-only` safety (allows path-free `figure` / `geometry_figure`, blocks `path="..."` without disk writes)
//! 5. Inline signature hint recovery (`did you mean` / choices + `usage: nyx.<cmd>(...)`)

use serde_json::{json, Value};
use std::collections::BTreeSet;
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};
use std::sync::mpsc;

struct Host {
    child: Child,
    tx: ChildStdin,
    rx: BufReader<ChildStdout>,
    next: u64,
    dir: PathBuf,
    root: PathBuf,
}

fn worker_present() {
    let w = PathBuf::from(env!("CARGO_BIN_EXE_nyx-mcp"))
        .with_file_name(format!("nyx-script-worker{}", std::env::consts::EXE_SUFFIX));
    assert!(
        w.is_file(),
        "the script worker is not at {}: build it with `cargo build --profile ci -p nyx-script`",
        w.display()
    );
}

impl Host {
    fn start(read_only: bool) -> Host {
        static N: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
        let idx = N.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
        let dir = std::env::temp_dir().join(format!(
            "nyx_mcp_ax_{}_{}_{idx}",
            if read_only { "ro" } else { "rw" },
            std::process::id(),
        ));
        let root = dir.join("root");
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&root).unwrap();

        let mut cmd = Command::new(env!("CARGO_BIN_EXE_nyx-mcp"));
        cmd.arg("--dir").arg(&dir).arg("--root").arg(&root);
        if read_only {
            cmd.arg("--read-only");
        }
        let mut child = cmd
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .expect("spawn nyx-mcp");
        let tx = child.stdin.take().unwrap();
        let rx = BufReader::new(child.stdout.take().unwrap());
        let mut h = Host {
            child,
            tx,
            rx,
            next: 1,
            dir,
            root,
        };
        let init = h.request(
            "initialize",
            json!({
                "protocolVersion": "2025-06-18",
                "capabilities": {},
                "clientInfo": { "name": "ax-regression", "version": "1" }
            }),
        );
        assert_eq!(init["result"]["serverInfo"]["name"], "nyx-mcp");
        writeln!(
            h.tx,
            "{}",
            json!({ "jsonrpc": "2.0", "method": "notifications/initialized" })
        )
        .unwrap();
        h.tx.flush().unwrap();
        h
    }

    fn request(&mut self, method: &str, params: Value) -> Value {
        let id = self.next;
        self.next += 1;
        writeln!(
            self.tx,
            "{}",
            json!({ "jsonrpc": "2.0", "id": id, "method": method, "params": params })
        )
        .unwrap();
        self.tx.flush().unwrap();
        let mut line = String::new();
        self.rx.read_line(&mut line).unwrap();
        let v: Value =
            serde_json::from_str(&line).unwrap_or_else(|e| panic!("bad reply {line:?}: {e}"));
        assert_eq!(v["id"], json!(id));
        v
    }

    fn tool(&mut self, name: &str, args: Value) -> Value {
        self.request("tools/call", json!({ "name": name, "arguments": args }))
    }
}

impl Drop for Host {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

fn decode_base64(input: &str) -> Result<Vec<u8>, String> {
    fn val(b: u8) -> Option<u8> {
        match b {
            b'A'..=b'Z' => Some(b - b'A'),
            b'a'..=b'z' => Some(b - b'a' + 26),
            b'0'..=b'9' => Some(b - b'0' + 52),
            b'+' => Some(62),
            b'/' => Some(63),
            _ => None,
        }
    }
    let clean: Vec<u8> = input.bytes().filter(|b| !b.is_ascii_whitespace()).collect();
    if !clean.len().is_multiple_of(4) {
        return Err(format!("invalid base64 length {}", clean.len()));
    }
    let (chunks, _) = clean.as_chunks::<4>();
    let mut out = Vec::with_capacity(chunks.len() * 3);
    for (ci, chunk) in chunks.iter().enumerate() {
        let pad = chunk.iter().rev().take_while(|&&b| b == b'=').count();
        if pad > 2 || (pad > 0 && ci + 1 != chunks.len()) {
            return Err("invalid base64 padding".to_string());
        }
        let a = val(chunk[0]).ok_or("invalid base64 byte")?;
        let b = val(chunk[1]).ok_or("invalid base64 byte")?;
        let c = if chunk[2] == b'=' {
            0
        } else {
            val(chunk[2]).ok_or("invalid base64 byte")?
        };
        let d = if chunk[3] == b'=' {
            0
        } else {
            val(chunk[3]).ok_or("invalid base64 byte")?
        };
        let triple = ((a as u32) << 18) | ((b as u32) << 12) | ((c as u32) << 6) | (d as u32);
        out.push(((triple >> 16) & 0xff) as u8);
        if chunk[2] != b'=' {
            out.push(((triple >> 8) & 0xff) as u8);
        }
        if chunk[3] != b'=' {
            out.push((triple & 0xff) as u8);
        }
    }
    Ok(out)
}

fn payload(r: &Value) -> Value {
    let content = r["result"]["content"].as_array().unwrap();
    assert_eq!(content[0]["type"], "text", "{r}");
    serde_json::from_str(content[0]["text"].as_str().unwrap()).unwrap()
}

fn ok(r: &Value) -> Value {
    assert_eq!(r["result"]["isError"], false, "{r}");
    payload(r)
}

fn failure(r: &Value) -> String {
    assert_eq!(r["result"]["isError"], true, "{r}");
    payload(r)["message"].as_str().unwrap().to_string()
}

fn assert_valid_image_block(block: &Value) {
    assert_eq!(block["type"], "image", "{block}");
    assert_eq!(block["mimeType"], "image/png", "{block}");
    let b64 = block["data"].as_str().expect("base64 string");
    let raw = decode_base64(b64).expect("valid base64");
    assert!(
        !raw.is_empty() && raw.len() <= 128 * 1024,
        "PNG byte len {} out of (0, 128 KiB]",
        raw.len()
    );
    let (w, h, rgba) = nyx_engine::analysis::view3d::decode_png(&raw).expect("decodable PNG");
    let pixels = (w as usize).saturating_mul(h as usize);
    assert!(
        pixels > 0 && pixels <= 1_048_576,
        "PNG dimensions {w}x{h} = {pixels} px exceed 1 MP cap"
    );
    assert_eq!(rgba.len(), pixels * 4);
    let (rgba_chunks, _) = rgba.as_chunks::<4>();
    let unique_colors: BTreeSet<[u8; 4]> = rgba_chunks.iter().copied().take(32).collect();
    let first = rgba_chunks.first().copied().unwrap_or_default();
    let any_diff = rgba_chunks.iter().any(|&px| px != first);
    assert!(
        any_diff || unique_colors.len() > 1,
        "decoded PNG must not be blank uniform pixels ({w}x{h})"
    );
}

const SOI_MODEL: &str = r#"
nyx.project_new(dim=2, title='ax-soi', h=2.5e-7)
nyx.add_rect(name='box', min=[-2.0e-6, -1.5e-6], max=[2.0e-6, 0.0])
nyx.add_rect(name='clad', min=[-2.0e-6, 0.0], max=[2.0e-6, 1.5e-6])
nyx.add_rect(name='core', min=[-2.5e-7, 0.0], max=[2.5e-7, 2.2e-7])
nyx.add_overlay(regions=[{'name': 'BOX', 'input': 'box'}, {'name': 'Clad', 'input': 'clad'}, {'name': 'Si', 'input': 'core'}])
nyx.add_physics(physics='ems', study='modes', order=2, study_params={'freq': 299792458.0 / 1.55e-6, 'n_target': 2.9, 'n_modes': 2})
nyx.set_material(physics='ems', region='BOX', material='silica')
nyx.set_material(physics='ems', region='Clad', material='silica')
nyx.set_material(physics='ems', region='Si', material='silicon')
nyx.set_mesh(h=4.0e-7, adapt_scale=0.4)
"#;

#[test]
fn schema_token_budget_stays_under_8_kib_with_four_tools() {
    let mut h = Host::start(false);
    let list = h.request("tools/list", json!({}));
    let tools = list["result"]["tools"].as_array().unwrap();
    let mut names: Vec<&str> = tools.iter().map(|t| t["name"].as_str().unwrap()).collect();
    names.sort();
    assert_eq!(
        names,
        vec!["api", "script_check", "script_run", "script_wait"]
    );
    let raw_bytes = serde_json::to_string(&list["result"]).unwrap().len();
    assert!(
        raw_bytes < 8192,
        "tools/list payload exceeded 8 KiB budget: {raw_bytes} bytes"
    );
}

#[test]
fn inline_geometry_and_mesh_image_round_trip_and_running_preview() {
    worker_present();
    let mut h = Host::start(false);
    let setup = ok(&h.tool(
        "script_run",
        json!({ "source": format!("{SOI_MODEL}\n'ready'"), "allow_destructive": true }),
    ));
    assert_eq!(setup["value"], "ready");

    // 1. Pre-solve geometry quad view
    let r_geo = h.tool(
        "script_run",
        json!({ "source": "nyx.geometry_figure(kind='quad')" }),
    );
    let p_geo = ok(&r_geo);
    assert_eq!(p_geo["status"], "done");
    let geo_val_bytes = serde_json::to_string(&p_geo["value"]).unwrap().len();
    assert!(
        geo_val_bytes < 2048,
        "geometry manifest exceeded 2 KiB: {geo_val_bytes}"
    );
    assert!(p_geo["value"].get("truncated").is_none(), "{p_geo}");
    assert_eq!(p_geo["value"]["source"], "geometry");
    assert_eq!(p_geo["value"]["kind"], "quad");
    assert_eq!(p_geo["value"]["inline_attached"], true);
    let c_geo = r_geo["result"]["content"].as_array().unwrap();
    assert_eq!(c_geo.len(), 2, "expected text + 1 image: {r_geo}");
    assert_valid_image_block(&c_geo[1]);

    // 2. Pre-solve mesh quad view
    let r_mesh = h.tool(
        "script_run",
        json!({ "source": "nyx.mesh_figure(kind='quad')" }),
    );
    let p_mesh = ok(&r_mesh);
    assert_eq!(p_mesh["status"], "done");
    let mesh_val_bytes = serde_json::to_string(&p_mesh["value"]).unwrap().len();
    assert!(
        mesh_val_bytes < 2048,
        "mesh manifest exceeded 2 KiB: {mesh_val_bytes}"
    );
    assert!(p_mesh["value"].get("truncated").is_none(), "{p_mesh}");
    assert_eq!(p_mesh["value"]["source"], "mesh");
    assert_eq!(p_mesh["value"]["kind"], "quad");
    assert_eq!(p_mesh["value"]["inline_attached"], true);
    let c_mesh = r_mesh["result"]["content"].as_array().unwrap();
    assert_eq!(c_mesh.len(), 2, "expected text + 1 image: {r_mesh}");
    assert_valid_image_block(&c_mesh[1]);

    // 3. Pre-solve image before a slow solve arrives immediately on `Step::Running` (`wait_s=0`)
    let r_run = h.tool(
        "script_run",
        json!({
            "source": "nyx.set_mesh(h=4.0e-8, adapt_scale=0.4)\nnyx.geometry_figure(kind='quad')\nnyx.solve_run(physics='ems')",
            "wait_s": 0
        }),
    );
    let p_run = ok(&r_run);
    assert_eq!(p_run["status"], "running", "{p_run}");
    let c_run = r_run["result"]["content"].as_array().unwrap();
    assert_eq!(
        c_run.len(),
        2,
        "pre-solve inline image must attach immediately on Step::Running: {r_run}"
    );
    assert_valid_image_block(&c_run[1]);
    let cancelled = ok(&h.tool("script_wait", json!({ "cancel": true })));
    assert_eq!(cancelled["status"], "cancelled");
}

#[test]
fn max_two_images_per_call_cap_and_subsequent_recovery() {
    worker_present();
    let mut h = Host::start(false);
    let src = format!(
        "{SOI_MODEL}\n[nyx.geometry_figure(kind='quad'), nyx.geometry_figure(kind='quad', overlay='bcs'), nyx.geometry_figure(kind='quad', overlay='regions')]"
    );
    let r = h.tool(
        "script_run",
        json!({ "source": src, "allow_destructive": true }),
    );
    let p = ok(&r);
    assert_eq!(p["status"], "done");
    let content = r["result"]["content"].as_array().unwrap();
    assert_eq!(content.len(), 3, "must cap at 1 text + 2 image blocks: {r}");
    assert_valid_image_block(&content[1]);
    assert_valid_image_block(&content[2]);

    let vals = p["value"].as_array().unwrap();
    assert_eq!(vals.len(), 3);
    assert_eq!(vals[0]["inline_attached"], true);
    assert_eq!(vals[1]["inline_attached"], true);
    assert_eq!(vals[2]["inline_attached"], false);
    assert!(
        vals[2]["inline_omitted"]
            .as_str()
            .is_some_and(|s| !s.is_empty()),
        "3rd image should report inline_omitted: {}",
        vals[2]
    );

    // Next call starts with an empty inline buffer and attaches cleanly
    let r2 = h.tool(
        "script_run",
        json!({ "source": "nyx.mesh_figure(kind='quad')" }),
    );
    let p2 = ok(&r2);
    assert_eq!(p2["value"]["inline_attached"], true);
    assert_eq!(r2["result"]["content"].as_array().unwrap().len(), 2);
}

fn dir_is_empty(dir: &Path) -> bool {
    match std::fs::read_dir(dir) {
        Ok(mut it) => it.next().is_none(),
        Err(_) => true,
    }
}

#[test]
fn read_only_safety_allows_path_free_inline_figures_and_refuses_file_writes() {
    worker_present();

    // Part A: in-process Server populated before switching to `--read-only` returns real inline PNGs
    {
        static INPROC_N: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
        let base = std::env::temp_dir().join(format!(
            "nyx_mcp_ax_ro_srv_{}_{}",
            std::process::id(),
            INPROC_N.fetch_add(1, std::sync::atomic::Ordering::SeqCst)
        ));
        let root = base.join("root");
        let _ = std::fs::remove_dir_all(&base);
        std::fs::create_dir_all(&root).unwrap();
        let (_tx, rx) = mpsc::channel();
        let mut srv = nyx_mcp::Server::new(
            base.clone(),
            root.clone(),
            base.clone(),
            nyx_mcp::MAX_WAIT_S,
            rx,
        );
        let setup = srv
            .handle(&json!({
                "jsonrpc": "2.0",
                "id": 1,
                "method": "tools/call",
                "params": {
                    "name": "script_run",
                    "arguments": { "source": format!("{SOI_MODEL}\n'ok'"), "allow_destructive": true }
                }
            }))
            .unwrap();
        assert_eq!(ok(&setup)["value"], "ok");

        srv.set_read_only(true);
        for (id, good) in [
            (2, "nyx.figure(source='geometry')"),
            (3, "nyx.geometry_figure(kind='quad', path=None)"),
        ] {
            let reply = srv
                .handle(&json!({
                    "jsonrpc": "2.0",
                    "id": id,
                    "method": "tools/call",
                    "params": { "name": "script_run", "arguments": { "source": good } }
                }))
                .unwrap();
            let p = ok(&reply);
            assert_eq!(p["value"]["inline_attached"], true, "{good}: {p}");
            let content = reply["result"]["content"].as_array().unwrap();
            assert_eq!(content.len(), 2, "{good}: {reply}");
            assert_valid_image_block(&content[1]);
        }

        for (id, bad) in [
            (4, "nyx.figure(source='geometry', path='escape.png')"),
            (5, "nyx.geometry_figure(path='out.png')"),
            (6, "kw = {'path': 'splat.png'}\nnyx.geometry_figure(**kw)"),
            (
                7,
                "nyx.call('figure', {'source': 'geometry', 'path': 'dict.png'})",
            ),
        ] {
            let reply = srv
                .handle(&json!({
                    "jsonrpc": "2.0",
                    "id": id,
                    "method": "tools/call",
                    "params": { "name": "script_run", "arguments": { "source": bad } }
                }))
                .unwrap();
            let err = failure(&reply);
            assert!(err.to_lowercase().contains("read-only"), "{bad}: {err}");
        }
        assert!(
            dir_is_empty(&root),
            "read-only refusal must not write files under root"
        );
        let _ = std::fs::remove_dir_all(&base);
    }

    // Part B: real stdio `nyx-mcp --read-only` binary check
    let mut h_ro = Host::start(true);
    for bad in [
        "nyx.figure(source='geometry', path='escape.png')",
        "nyx.geometry_figure(path='out.png')",
    ] {
        let err = failure(&h_ro.tool("script_run", json!({ "source": bad })));
        assert!(err.to_lowercase().contains("read-only"), "{bad}: {err}");
    }
    assert!(
        dir_is_empty(&h_ro.root),
        "stdio --read-only refused calls must leave root untouched"
    );
    // Path-free geometry figure passes the read-only guard (only fails with empty geometry on an unseeded server)
    for good in [
        "nyx.figure(source='geometry')",
        "nyx.geometry_figure(kind='quad', path=None)",
    ] {
        let err = failure(&h_ro.tool("script_run", json!({ "source": good })));
        assert!(
            !err.to_lowercase().contains("read-only"),
            "path-free `{good}` should pass --read-only guard, got: {err}"
        );
    }
}

#[test]
fn inline_signature_hint_recovery_names_did_you_mean_and_usage_line() {
    worker_present();
    let mut h = Host::start(false);

    for (src, want_usage) in [
        (
            "nyx.geometry_figure(bogus=1)",
            "usage: nyx.geometry_figure(",
        ),
        ("nyx.mesh_figure(bogus=1)", "usage: nyx.mesh_figure("),
        ("nyx.figure(kind='bad_kind')", "usage: nyx.figure("),
    ] {
        for tool in ["script_check", "script_run"] {
            let err = failure(&h.tool(tool, json!({ "source": src })));
            assert!(
                err.contains("did you mean"),
                "{tool} `{src}` missing 'did you mean': {err}"
            );
            assert!(
                err.contains(want_usage),
                "{tool} `{src}` missing `{want_usage}`: {err}"
            );
        }
    }

    let valid = ok(&h.tool(
        "script_run",
        json!({ "source": format!("{SOI_MODEL}\nnyx.geometry_figure(kind='quad')"), "allow_destructive": true }),
    ));
    assert_eq!(valid["value"]["inline_attached"], true);
}

#[test]
fn atomic_script_run_rolls_back_on_error_and_disarms_on_mesh() {
    worker_present();
    let mut h = Host::start(false);

    // 1. Seed SOI model and verify atomic property is advertised in tools/list schema
    let tools = h.request("tools/list", json!({}));
    let script_run_tool = tools["result"]["tools"]
        .as_array()
        .unwrap()
        .iter()
        .find(|t| t["name"] == "script_run")
        .unwrap();
    assert_eq!(
        script_run_tool["inputSchema"]["properties"]["atomic"]["type"],
        "boolean"
    );

    let seed_src = [
        SOI_MODEL,
        "nyx.set_param(name='w', value=5.0e-7)",
        "[p['value'] for p in nyx.project_info()['params'] if p['name'] == 'w'][0]",
    ]
    .join("\n");
    let seed = ok(&h.tool(
        "script_run",
        json!({ "source": seed_src, "allow_destructive": true }),
    ));
    let orig_w = seed["value"].as_f64().unwrap();
    let orig_hash = seed["nyx"]["project_hash"].as_str().unwrap().to_string();

    // 2. Failed atomic script rolls back project_hash AND Python VM variable
    let failed = failure(&h.tool(
        "script_run",
        json!({
            "source": "ephemeral_var = 42\nnyx.set_param(name='w', value=9.0e-7)\nraise RuntimeError('abort')",
            "atomic": true
        }),
    ));
    assert!(failed.contains("abort"), "{failed}");

    let check = ok(&h.tool(
        "script_run",
        json!({ "source": "[p['value'] for p in nyx.project_info()['params'] if p['name'] == 'w'][0]" }),
    ));
    assert_eq!(check["nyx"]["project_hash"], orig_hash);
    assert_eq!(check["value"], orig_w);
    let gone = failure(&h.tool("script_run", json!({ "source": "ephemeral_var" })));
    assert!(gone.contains("ephemeral_var"), "{gone}");

    // 3. Disarms on mesh_build so post-mesh Python error preserves mesh + parameter change
    let post_mesh = failure(&h.tool(
        "script_run",
        json!({
            "source": "nyx.set_param(name='w', value=4.5e-7)\nnyx.mesh_build()\nraise RuntimeError('after mesh')",
            "atomic": true
        }),
    ));
    assert!(post_mesh.contains("after mesh"), "{post_mesh}");

    let kept = ok(&h.tool(
        "script_run",
        json!({ "source": "[p['value'] for p in nyx.project_info()['params'] if p['name'] == 'w'][0]" }),
    ));
    assert!((kept["value"].as_f64().unwrap() - 4.5e-7).abs() < 1e-15);
    assert_ne!(kept["nyx"]["project_hash"], orig_hash);
}
