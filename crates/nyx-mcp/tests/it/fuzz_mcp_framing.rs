// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Unified `bolero` fuzz and regression tests for `nyx_mcp` bounded line framing, JSON-RPC request parsing, channel backlog, and session caps.

use bolero::TypeGenerator;
use nyx_mcp::{
    append_bounded_printed, overload_reply, pump_reader, read_bounded_line, session_name,
    BoundedLine, Incoming, Server, CHANNEL_CAP, MAX_BATCH_LEN, MAX_LINE_BYTES, MAX_SESSIONS,
    MAX_WAIT_S, MCP_OUTPUT_BYTES,
};
use serde_json::{json, Value};
use std::io::{BufReader, Cursor};
use std::path::PathBuf;
use std::sync::mpsc;
use std::time::{Duration, Instant};

fn test_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("nyx_mcp_fuzz_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create temp dir");
    dir
}

#[derive(Debug, TypeGenerator)]
struct FramingCase {
    buf_cap: u8,
    max_bytes: u16,
    stream: Vec<u8>,
}

#[derive(Debug, TypeGenerator)]
struct BacklogCase {
    chan_cap: u8,
    max_line: u16,
    stop_on_overload: bool,
    raw_lines: Vec<Vec<u8>>,
}

#[test]
fn fuzz_read_bounded_line_arbitrary_bytes_and_chunking() {
    bolero::check!()
        .with_iterations(512)
        .for_each(|bytes: &[u8]| {
            let cap = bytes.first().copied().unwrap_or(1).max(1) as usize;
            let max_bytes = usize::from(bytes.get(1).copied().unwrap_or(64)).max(1);
            let payload = if bytes.len() > 2 { &bytes[2..] } else { bytes };
            let mut reader = BufReader::with_capacity(cap, Cursor::new(payload));
            let mut count = 0usize;
            loop {
                count += 1;
                assert!(
                    count <= payload.len() + 4,
                    "bounded reader failed to make forward progress"
                );
                match read_bounded_line(&mut reader, max_bytes).expect("in-memory Cursor read") {
                    BoundedLine::Eof => break,
                    BoundedLine::Line(line) => {
                        assert!(line.len() <= max_bytes);
                        assert!(!line.ends_with('\n') && !line.ends_with('\r'));
                    }
                    BoundedLine::Bad(_) => {}
                    BoundedLine::TooLarge(n) => assert!(n > max_bytes),
                }
            }
        });

    bolero::check!()
        .with_type::<FramingCase>()
        .with_iterations(512)
        .for_each(|case: &FramingCase| {
            let cap = usize::from(case.buf_cap % 64).max(1);
            let max_bytes = usize::from(case.max_bytes).max(1);
            let mut reader = BufReader::with_capacity(cap, Cursor::new(&case.stream));
            loop {
                match read_bounded_line(&mut reader, max_bytes).expect("Cursor read") {
                    BoundedLine::Eof => break,
                    BoundedLine::Line(line) => {
                        assert!(line.len() <= max_bytes);
                        assert!(!line.ends_with('\n') && !line.ends_with('\r'));
                    }
                    BoundedLine::Bad(_) => {}
                    BoundedLine::TooLarge(n) => assert!(n > max_bytes),
                }
            }
        });
}

#[test]
fn fuzz_pump_reader_json_rpc_and_overload_invariants() {
    let dir = test_dir("pump");
    bolero::check!()
        .with_type::<BacklogCase>()
        .with_iterations(256)
        .for_each(|case: &BacklogCase| {
            let cap = usize::from(case.chan_cap % 32).max(1);
            let max_line = usize::from(case.max_line % 4096).max(8);
            let mut stream = Vec::new();
            for line in case.raw_lines.iter().take(64) {
                for &b in line.iter().take(512) {
                    stream.push(if b == b'\n' { b' ' } else { b });
                }
                stream.push(b'\n');
            }

            let (tx, rx) = mpsc::sync_channel(cap);
            let mut overloads = Vec::new();
            pump_reader(&mut Cursor::new(&stream), &tx, max_line, |reply| {
                overloads.push(reply.clone());
                !case.stop_on_overload
            });

            for ov in &overloads {
                assert_eq!(ov["jsonrpc"], json!("2.0"));
                assert_eq!(ov["error"]["code"], json!(-32001));
            }
            drop(tx);

            let (_stx, srx) = mpsc::channel();
            let mut server = Server::with_idle_ttl(
                dir.clone(),
                dir.clone(),
                dir.clone(),
                MAX_WAIT_S,
                srx,
                Duration::from_secs(60),
            );
            let mut delivered = 0usize;
            while let Ok(msg) = rx.try_recv() {
                delivered += 1;
                let safe_msg = match msg {
                    Incoming::Msg(mut v) => {
                        // Avoid spawning nyx-script-worker subprocesses while fuzzing framing.
                        if v.get("method").and_then(Value::as_str) == Some("tools/call") {
                            let tool = v
                                .get("params")
                                .and_then(|p| p.get("name"))
                                .and_then(Value::as_str)
                                .unwrap_or("");
                            if matches!(tool, "script_run" | "script_check") {
                                v["params"]["arguments"] = json!({"source": "1", "path": "x"});
                            }
                        }
                        Incoming::Msg(v)
                    }
                    other => other,
                };
                let _ = server.handle_incoming(safe_msg);
            }
            assert!(
                delivered <= cap,
                "sync_channel delivered {delivered} > cap {cap}"
            );
        });
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn fuzz_session_name_backlog_and_session_cap_no_panic() {
    let dir = test_dir("sess");
    bolero::check!()
        .with_iterations(512)
        .for_each(|bytes: &[u8]| {
            let s = String::from_utf8_lossy(bytes);
            let args = json!({ "session": s.as_ref() });
            if let Ok(name) = session_name(&args) {
                assert!(!name.is_empty() && name.len() <= 80);
                assert!(name
                    .chars()
                    .all(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_'));
            }
        });

    // Server push_backlog cap and MAX_SESSIONS / TTL invariants.
    let (_tx, rx) = mpsc::channel();
    let mut server = Server::with_idle_ttl(
        dir.clone(),
        dir.clone(),
        dir.clone(),
        MAX_WAIT_S,
        rx,
        Duration::from_secs(10),
    );
    for i in 0..(CHANNEL_CAP + 32) {
        server.push_backlog(Incoming::Msg(
            json!({"jsonrpc":"2.0","id":i,"method":"ping"}),
        ));
        assert!(server.backlog.len() <= CHANNEL_CAP);
    }

    assert!(overload_reply(&Incoming::Msg(json!({"jsonrpc":"2.0","method":"ping"}))).is_none());
    assert!(overload_reply(&Incoming::Bad("bad".into())).is_some());
    assert!(overload_reply(&Incoming::TooLarge(MAX_LINE_BYTES + 1)).is_some());

    for hostile in [
        "",
        ".",
        "..",
        ".hidden",
        "../x",
        "a/b",
        "a\\b",
        "bad name",
        "con",
        "CON",
        "prn",
        "aux",
        "nul",
        "com1",
        "lpt9",
        &"a".repeat(81),
    ] {
        assert!(
            session_name(&json!({ "session": hostile })).is_err(),
            "must reject {hostile:?}"
        );
    }
    assert_eq!(session_name(&json!({})).unwrap(), "default");

    for i in 1..MAX_SESSIONS {
        server
            .ensure_session(&format!("sess_{i}"))
            .expect("under MAX_SESSIONS");
    }
    assert_eq!(server.sessions.len(), MAX_SESSIONS);
    let Err(err) = server.ensure_session("overflow") else {
        panic!("33rd session must fail");
    };
    assert_eq!(err.0, -32002);
    assert!(err.1.contains("SESSION_LIMIT_EXCEEDED"));

    server.reap_idle_sessions(Instant::now() + Duration::from_secs(20));
    assert_eq!(server.sessions.len(), 1);
    assert!(server.sessions.contains_key("default"));
    server
        .ensure_session("recovered")
        .expect("slot freed after reap");

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn reserved_stems_batch_cap_and_multi_slice_output_truncation() {
    let dir = test_dir("sec30_38");
    let (_tx, rx) = mpsc::channel();
    let mut server = Server::with_idle_ttl(
        dir.clone(),
        dir.clone(),
        dir.clone(),
        MAX_WAIT_S,
        rx,
        Duration::from_secs(60),
    );

    // Reserved Windows names and leading dot rejected for both scripts and sessions.
    for bad in [
        "con", "CON", "con.nys", "prn", "aux", "nul", "com1", "lpt9", ".hidden", ".nys",
    ] {
        let resp = server
            .handle(&json!({
                "jsonrpc": "2.0",
                "id": 1,
                "method": "tools/call",
                "params": { "name": "script_run", "arguments": { "path": bad } }
            }))
            .unwrap();
        assert_eq!(
            resp["result"]["isError"],
            json!(true),
            "script path {bad:?}: {resp}"
        );

        let resp = server
            .handle(&json!({
                "jsonrpc": "2.0",
                "id": 2,
                "method": "tools/call",
                "params": { "name": "script_run", "arguments": { "session": bad, "source": "1" } }
            }))
            .unwrap();
        assert_eq!(
            resp["result"]["isError"],
            json!(true),
            "session {bad:?}: {resp}"
        );
    }

    // Batch requests: empty or > MAX_BATCH_LEN rejected with -32600; exactly MAX_BATCH_LEN accepted.
    let empty_reply = server
        .handle_incoming(Incoming::Msg(Value::Array(vec![])))
        .unwrap();
    assert_eq!(empty_reply["error"]["code"], json!(-32600));
    assert!(empty_reply["error"]["message"]
        .as_str()
        .unwrap()
        .contains("1..=32"));

    let too_many: Vec<Value> = (0..=MAX_BATCH_LEN)
        .map(|i| json!({ "jsonrpc": "2.0", "id": i, "method": "ping" }))
        .collect();
    let too_many_reply = server
        .handle_incoming(Incoming::Msg(Value::Array(too_many)))
        .unwrap();
    assert_eq!(too_many_reply["error"]["code"], json!(-32600));
    assert!(too_many_reply["error"]["message"]
        .as_str()
        .unwrap()
        .contains("1..=32"));

    let exact_max: Vec<Value> = (0..MAX_BATCH_LEN)
        .map(|i| json!({ "jsonrpc": "2.0", "id": i, "method": "ping" }))
        .collect();
    let exact_reply = server
        .handle_incoming(Incoming::Msg(Value::Array(exact_max)))
        .unwrap();
    assert_eq!(exact_reply.as_array().unwrap().len(), MAX_BATCH_LEN);

    // Multi-slice printed output cap: cumulative bytes across slices stop at MCP_OUTPUT_BYTES with a single note.
    let mut dst = Vec::new();
    let mut used = 0usize;
    let mut truncated = false;
    let slice1: Vec<String> = (0..40).map(|_| "A".repeat(1000)).collect();
    let slice2: Vec<String> = (0..40).map(|_| "B".repeat(1000)).collect();
    let slice3: Vec<String> = (0..10).map(|_| "C".repeat(1000)).collect();
    append_bounded_printed(
        &mut dst,
        &mut used,
        &mut truncated,
        slice1,
        MCP_OUTPUT_BYTES,
    );
    assert!(!truncated);
    append_bounded_printed(
        &mut dst,
        &mut used,
        &mut truncated,
        slice2,
        MCP_OUTPUT_BYTES,
    );
    assert!(truncated);
    append_bounded_printed(
        &mut dst,
        &mut used,
        &mut truncated,
        slice3,
        MCP_OUTPUT_BYTES,
    );

    let notes: Vec<&String> = dst.iter().filter(|l| l.contains("truncated")).collect();
    assert_eq!(
        notes.len(),
        1,
        "expected exactly one truncation note: {notes:?}"
    );
    assert!(
        dst.iter().all(|l| !l.contains('C')),
        "slices after truncation must not append"
    );
    let content_bytes: usize = dst
        .iter()
        .filter(|l| !l.contains("truncated"))
        .map(|l| l.len())
        .sum();
    assert!(
        content_bytes <= MCP_OUTPUT_BYTES,
        "content bytes {content_bytes} > {MCP_OUTPUT_BYTES}"
    );

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn read_bounded_line_strips_repeated_trailing_cr() {
    let mut r1 = BufReader::with_capacity(1, Cursor::new(b"\r\r"));
    let BoundedLine::Line(s1) = read_bounded_line(&mut r1, 64).unwrap() else {
        panic!("expected Line for EOF-terminated CR pair");
    };
    assert_eq!(s1, "");
    assert!(!s1.ends_with('\r') && !s1.ends_with('\n'));
    assert!(matches!(
        read_bounded_line(&mut r1, 64).unwrap(),
        BoundedLine::Eof
    ));

    let mut r2 = BufReader::with_capacity(1, Cursor::new(b"abc\r\r\n"));
    let BoundedLine::Line(s2) = read_bounded_line(&mut r2, 64).unwrap() else {
        panic!("expected Line for CRLF with repeated CR");
    };
    assert_eq!(s2, "abc");
    assert!(!s2.ends_with('\r') && !s2.ends_with('\n'));
    assert!(matches!(
        read_bounded_line(&mut r2, 64).unwrap(),
        BoundedLine::Eof
    ));

    let mut r3 = BufReader::with_capacity(1, Cursor::new(b"\r\r\r\nxyz\r\r"));
    let BoundedLine::Line(s3a) = read_bounded_line(&mut r3, 64).unwrap() else {
        panic!("expected first Line for leading CRs before LF");
    };
    assert_eq!(s3a, "");
    assert!(!s3a.ends_with('\r') && !s3a.ends_with('\n'));
    let BoundedLine::Line(s3b) = read_bounded_line(&mut r3, 64).unwrap() else {
        panic!("expected second Line for EOF-terminated trailing CRs");
    };
    assert_eq!(s3b, "xyz");
    assert!(!s3b.ends_with('\r') && !s3b.ends_with('\n'));
    assert!(matches!(
        read_bounded_line(&mut r3, 64).unwrap(),
        BoundedLine::Eof
    ));
}
