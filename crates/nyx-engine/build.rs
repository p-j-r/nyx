// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Compile-time build metadata for `nyx-engine` provenance (`RunRecord`, `results.h5`, and `vvuq_report`).
//!
//! Emits `NYX_BUILD_GIT_COMMIT`, `NYX_BUILD_GIT_DIRTY`, `NYX_BUILD_WOT_REV`, `NYX_BUILD_RUSTC_VERSION`,
//! `NYX_BUILD_TARGET`, `NYX_BUILD_PROFILE`, and `NYX_BUILD_CARGO_LOCK_BLAKE3` with existence-guarded
//! `cargo:rerun-if-changed` directives and zero git subprocesses so missing or restricted VCS tools never cause
//! failures or spurious rebuilds.

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

fn sanitize(s: &str) -> String {
    s.replace('\0', "").replace(['\r', '\n'], " ").trim().to_string()
}

fn watch_if_exists(p: &Path) {
    if p.exists() {
        println!("cargo:rerun-if-changed={}", p.display());
    }
}

fn find_dot_git(start: &Path) -> Option<PathBuf> {
    start.ancestors().map(|dir| dir.join(".git")).find(|cand| cand.exists())
}

fn resolve_git_dir(start: &Path) -> Option<(PathBuf, Option<PathBuf>)> {
    let dot_git = find_dot_git(start)?;
    if dot_git.is_dir() {
        return Some((dot_git, None));
    }
    if dot_git.is_file() {
        let text = fs::read_to_string(&dot_git).ok()?;
        let rel = text.lines().find_map(|l| l.trim().strip_prefix("gitdir:"))?.trim();
        if rel.is_empty() {
            return None;
        }
        let base = dot_git.parent().unwrap_or(start);
        let path = PathBuf::from(rel);
        let git_dir = if path.is_absolute() { path } else { base.join(path) };
        return Some((git_dir, Some(dot_git)));
    }
    None
}

fn resolve_common_dir(git_dir: &Path) -> PathBuf {
    let commondir_file = git_dir.join("commondir");
    if commondir_file.is_file() {
        watch_if_exists(&commondir_file);
        if let Ok(text) = fs::read_to_string(&commondir_file) {
            let rel = text.trim();
            if !rel.is_empty() {
                let p = PathBuf::from(rel);
                return if p.is_absolute() { p } else { git_dir.join(p) };
            }
        }
    }
    git_dir.to_path_buf()
}

fn is_valid_hex_hash(s: &str) -> bool {
    s.len() >= 8 && s.chars().all(|c| c.is_ascii_hexdigit())
}

fn short_hash(s: &str) -> Option<String> {
    let trimmed = s.trim();
    is_valid_hex_hash(trimmed).then(|| trimmed.chars().take(8).collect())
}

fn read_packed_ref(packed_refs: &Path, ref_name: &str) -> Option<String> {
    watch_if_exists(packed_refs);
    let text = fs::read_to_string(packed_refs).ok()?;
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with('^') {
            continue;
        }
        let mut parts = line.split_whitespace();
        let (Some(oid), Some(name)) = (parts.next(), parts.next()) else {
            continue;
        };
        if name == ref_name {
            if let Some(short) = short_hash(oid) {
                return Some(short);
            }
        }
    }
    None
}

fn resolve_ref(git_dir: &Path, common_dir: &Path, ref_rel: &str, depth: u8) -> Option<String> {
    if depth >= 4 {
        return None;
    }
    let rel_path = Path::new(ref_rel);
    if ref_rel.is_empty()
        || rel_path.is_absolute()
        || rel_path.components().any(|c| matches!(c, std::path::Component::ParentDir))
    {
        return None;
    }

    let primary = git_dir.join(rel_path);
    watch_if_exists(&primary);
    let secondary = (common_dir != git_dir).then(|| common_dir.join(rel_path));
    if let Some(sec) = &secondary {
        watch_if_exists(sec);
    }

    for cand in std::iter::once(&primary).chain(secondary.iter()) {
        if cand.is_file() {
            if let Ok(text) = fs::read_to_string(cand) {
                let trimmed = text.trim();
                if let Some(nested) = trimmed.strip_prefix("ref:") {
                    return resolve_ref(git_dir, common_dir, nested.trim(), depth + 1);
                }
                if let Some(short) = short_hash(trimmed) {
                    return Some(short);
                }
            }
        }
    }

    read_packed_ref(&common_dir.join("packed-refs"), ref_rel)
        .or_else(|| (common_dir != git_dir).then(|| read_packed_ref(&git_dir.join("packed-refs"), ref_rel)).flatten())
}

fn parse_json_str(bytes: &[u8], i: &mut usize) -> Option<String> {
    if bytes.get(*i).copied() != Some(b'"') {
        return None;
    }
    *i += 1;
    let mut out = String::new();
    while *i < bytes.len() {
        let b = bytes[*i];
        *i += 1;
        match b {
            b'"' => return Some(out),
            b'\\' => {
                let esc = *bytes.get(*i)?;
                *i += 1;
                match esc {
                    b'"' => out.push('"'),
                    b'\\' => out.push('\\'),
                    b'/' => out.push('/'),
                    b'b' => out.push('\u{0008}'),
                    b'f' => out.push('\u{000C}'),
                    b'n' => out.push('\n'),
                    b'r' => out.push('\r'),
                    b't' => out.push('\t'),
                    b'u' => {
                        let hex_slice = bytes.get(*i..*i + 4)?;
                        *i += 4;
                        let hex_str = std::str::from_utf8(hex_slice).ok()?;
                        let code = u32::from_str_radix(hex_str, 16).ok()?;
                        if let Some(ch) = char::from_u32(code) {
                            out.push(ch);
                        }
                    }
                    other => out.push(other as char),
                }
            }
            _ => {
                // Advance full UTF-8 sequence when non-ASCII bytes appear.
                let start = *i - 1;
                let s = std::str::from_utf8(&bytes[start..]).ok().or_else(|| {
                    let mut end = (start + 1).min(bytes.len());
                    while end <= bytes.len() && end - start <= 4 {
                        if std::str::from_utf8(&bytes[start..end]).is_ok() {
                            return std::str::from_utf8(&bytes[start..end]).ok();
                        }
                        end += 1;
                    }
                    None
                })?;
                let ch = s.chars().next()?;
                out.push(ch);
                *i = start + ch.len_utf8();
            }
        }
    }
    None
}

fn skip_json_ws(bytes: &[u8], i: &mut usize) {
    while *i < bytes.len() && bytes[*i].is_ascii_whitespace() {
        *i += 1;
    }
}

fn skip_json_value(bytes: &[u8], i: &mut usize) -> Option<()> {
    skip_json_ws(bytes, i);
    match *bytes.get(*i)? {
        b'"' => {
            parse_json_str(bytes, i)?;
            Some(())
        }
        b'{' | b'[' => {
            let mut depth = 0usize;
            while *i < bytes.len() {
                match bytes[*i] {
                    b'"' => {
                        parse_json_str(bytes, i)?;
                    }
                    b'{' | b'[' => {
                        depth += 1;
                        *i += 1;
                    }
                    b'}' | b']' => {
                        depth = depth.saturating_sub(1);
                        *i += 1;
                        if depth == 0 {
                            return Some(());
                        }
                    }
                    _ => *i += 1,
                }
            }
            None
        }
        _ => {
            while *i < bytes.len() && !matches!(bytes[*i], b',' | b'}' | b']' | b' ' | b'\t' | b'\r' | b'\n') {
                *i += 1;
            }
            Some(())
        }
    }
}

/// Minimal zero-dependency top-level JSON string field extractor for `.wot-ws/base-rev` and `.wot-ws/shim-state.json`.
fn extract_json_string_field(json: &str, key: &str) -> Option<String> {
    let bytes = json.as_bytes();
    let mut i = 0usize;
    skip_json_ws(bytes, &mut i);
    if bytes.get(i).copied() != Some(b'{') {
        return None;
    }
    i += 1;
    loop {
        skip_json_ws(bytes, &mut i);
        if i >= bytes.len() {
            return None;
        }
        if bytes[i] == b'}' {
            return None;
        }
        let field = parse_json_str(bytes, &mut i)?;
        skip_json_ws(bytes, &mut i);
        if bytes.get(i).copied() != Some(b':') {
            return None;
        }
        i += 1;
        skip_json_ws(bytes, &mut i);
        if bytes.get(i).copied() == Some(b'"') {
            let val = parse_json_str(bytes, &mut i)?;
            if field == key {
                return Some(val);
            }
        } else {
            skip_json_value(bytes, &mut i)?;
        }
        skip_json_ws(bytes, &mut i);
        match bytes.get(i).copied() {
            Some(b',') => i += 1,
            Some(b'}') => return None,
            _ => return None,
        }
    }
}

fn find_dot_wot_ws(start: &Path) -> Option<PathBuf> {
    start.ancestors().map(|dir| dir.join(".wot-ws")).find(|cand| cand.is_dir())
}

fn read_wot_rev_json(path: &Path, short_key: &str, full_key: &str, full_prefix_len: usize) -> Option<String> {
    let text = fs::read_to_string(path).ok()?;
    if let Some(short) = extract_json_string_field(&text, short_key) {
        let s = sanitize(&short);
        if !s.is_empty() {
            return Some(s);
        }
    }
    if let Some(full) = extract_json_string_field(&text, full_key) {
        let s = sanitize(&full);
        if !s.is_empty() {
            let truncated: String = s.chars().take(full_prefix_len).collect();
            return (!truncated.is_empty()).then_some(truncated);
        }
    }
    None
}

fn resolve_wot_rev(start: &Path) -> Option<String> {
    println!("cargo:rerun-if-env-changed=NYX_BUILD_WOT_REV");
    if let Ok(val) = env::var("NYX_BUILD_WOT_REV") {
        let s = sanitize(&val);
        if !s.is_empty() {
            return Some(s);
        }
    }
    println!("cargo:rerun-if-env-changed=WOT_REV");
    if let Ok(val) = env::var("WOT_REV") {
        let s = sanitize(&val);
        if !s.is_empty() {
            return Some(s);
        }
    }
    let dot_wot_ws = find_dot_wot_ws(start)?;
    // CRITICAL: Do NOT emit `cargo:rerun-if-changed` on `.wot-ws/shim-state.json`.
    // `wot` rewrites `shim-state.json` whenever `porcelain` changes on unrelated working-copy edits,
    // which would trigger spurious `nyx-engine` rebuilds on unrelated file changes.
    // Watch `.wot-ws/base-rev` (written atomically only when base revision metadata changes)
    // when present, falling back to the static `.wot-ws/workspace.toml` marker otherwise.
    let base_rev_path = dot_wot_ws.join("base-rev");
    if base_rev_path.is_file() {
        watch_if_exists(&base_rev_path);
        if let Some(rev) = read_wot_rev_json(&base_rev_path, "short_base_rev", "base_rev", 12) {
            return Some(rev);
        }
    } else {
        watch_if_exists(&dot_wot_ws.join("workspace.toml"));
    }
    read_wot_rev_json(&dot_wot_ws.join("shim-state.json"), "short_rev", "rev_id_40", 8)
}

fn resolve_git_commit(start: &Path, wot_rev: Option<&str>) -> String {
    println!("cargo:rerun-if-env-changed=NYX_BUILD_GIT_COMMIT");
    if let Ok(val) = env::var("NYX_BUILD_GIT_COMMIT") {
        let s = sanitize(&val);
        if !s.is_empty() {
            return s;
        }
    }
    if let Some(rev) = wot_rev {
        return rev.to_string();
    }

    let Some((git_dir, dot_git_file)) = resolve_git_dir(start) else {
        return "unknown".to_string();
    };
    if let Some(dot_git) = dot_git_file {
        watch_if_exists(&dot_git);
    }
    let common_dir = resolve_common_dir(&git_dir);

    let head_path = git_dir.join("HEAD");
    watch_if_exists(&head_path);
    let Ok(head_text) = fs::read_to_string(&head_path) else {
        return "unknown".to_string();
    };
    let head_trimmed = head_text.trim();
    if let Some(ref_rel) = head_trimmed.strip_prefix("ref:") {
        resolve_ref(&git_dir, &common_dir, ref_rel.trim(), 0).unwrap_or_else(|| "unknown".to_string())
    } else {
        short_hash(head_trimmed).unwrap_or_else(|| "unknown".to_string())
    }
}

fn resolve_git_dirty() -> String {
    println!("cargo:rerun-if-env-changed=NYX_BUILD_GIT_DIRTY");
    if let Ok(val) = env::var("NYX_BUILD_GIT_DIRTY") {
        let s = sanitize(&val);
        if s == "true" || s == "false" {
            return s;
        }
    }
    "false".to_string()
}

fn run_trimmed(program: &str, args: &[&str], cwd: &Path) -> Option<String> {
    let out = Command::new(program).args(args).current_dir(cwd).output().ok()?;
    if !out.status.success() {
        return None;
    }
    let s = sanitize(&String::from_utf8_lossy(&out.stdout));
    (!s.is_empty()).then_some(s)
}

fn cargo_lock_blake3(ws_root: &Path) -> String {
    let lock = ws_root.join("Cargo.lock");
    if lock.is_file() {
        println!("cargo:rerun-if-changed={}", lock.display());
        if let Ok(bytes) = fs::read(&lock) {
            return format!("b3:{}", blake3::hash(&bytes).to_hex());
        }
    }
    "unknown".to_string()
}

fn main() {
    println!("cargo:rerun-if-changed=build.rs");

    let manifest_dir = env::var("CARGO_MANIFEST_DIR").unwrap_or_else(|_| ".".to_string());
    let manifest_path = Path::new(&manifest_dir).canonicalize().unwrap_or_else(|_| PathBuf::from(&manifest_dir));
    let ws_root = manifest_path.join("../..").canonicalize().unwrap_or_else(|_| manifest_path.clone());

    let cargo_lock_hash = cargo_lock_blake3(&ws_root);
    let wot_rev = resolve_wot_rev(&manifest_path);
    let git_commit = resolve_git_commit(&manifest_path, wot_rev.as_deref());
    let git_dirty = resolve_git_dirty();

    let rustc = env::var("RUSTC").unwrap_or_else(|_| "rustc".to_string());
    let rustc_version = run_trimmed(&rustc, &["--version"], &ws_root).unwrap_or_else(|| "unknown".to_string());
    let target = sanitize(&env::var("TARGET").unwrap_or_else(|_| "unknown".to_string()));
    let profile = sanitize(&env::var("PROFILE").unwrap_or_else(|_| "unknown".to_string()));

    println!("cargo:rustc-env=NYX_BUILD_GIT_COMMIT={git_commit}");
    println!("cargo:rustc-env=NYX_BUILD_GIT_DIRTY={git_dirty}");
    println!("cargo:rustc-env=NYX_BUILD_WOT_REV={}", wot_rev.as_deref().unwrap_or(""));
    println!("cargo:rustc-env=NYX_BUILD_RUSTC_VERSION={rustc_version}");
    println!("cargo:rustc-env=NYX_BUILD_TARGET={target}");
    println!("cargo:rustc-env=NYX_BUILD_PROFILE={profile}");
    println!("cargo:rustc-env=NYX_BUILD_CARGO_LOCK_BLAKE3={cargo_lock_hash}");
}
