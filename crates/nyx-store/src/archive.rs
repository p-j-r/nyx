// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! `.nyx` files: a workflow as one small, deterministic ZIP, and the safe way back in.
//!
//! **Export** writes the files in sorted order with a fixed timestamp, fixed permissions and fixed compression, plus `nyx-archive.json`
//! listing every file with its BLAKE3 hash, so the same workflow always gives the same bytes and a damaged file is detected. The share level
//! decides what goes in (`Recipe`: the set-up, run table, versions, notes and run logs; `Results`: also the heavy result files; `Meshes`: also
//! mesh files). Absolute paths in specs are reduced to file names when asked to. Scripts under `analysis/` travel but are never enabled.
//!
//! **Import** treats the file as hostile: only the layout nyx itself writes is accepted (anything else rejects the whole file), names are
//! checked against zip-slip (`..`, absolute paths, drive letters, backslashes, reserved Windows names, duplicates that differ only in case),
//! symbolic links are refused, sizes are counted while decompressing (the sizes in the headers are not trusted), entry, per-file and total
//! caps and a compression-ratio cap apply, and the content hashes must match. It extracts into a temporary folder and renames it into place
//! only when everything passed, under a fresh id, with scripts switched off.

use crate::flow::WorkflowDir;
use crate::model::*;
use crate::util::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::io::{Read, Seek, Write};
use std::path::{Path, PathBuf};

const MANIFEST: &str = "nyx-archive.json";

#[derive(Clone, Debug)]
pub struct Limits {
    pub max_entries: usize,
    pub max_file: u64,
    pub max_total: u64,
    /// uncompressed / compressed, checked above 64 KiB
    pub max_ratio: u64,
}

impl Default for Limits {
    fn default() -> Self {
        Limits {
            max_entries: 20_000,
            max_file: 2 << 30,
            max_total: 4 << 30,
            max_ratio: 1000,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
struct FileEntry {
    path: String,
    size: u64,
    hash: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct ArchiveManifest {
    format: u32,
    kind: String,
    level: ShareLevel,
    /// version of the nyx that wrote it (no names, paths or times: the file must not depend on who or when)
    nyx_version: String,
    files: Vec<FileEntry>,
}

// ---------------------------------------------------------------------------------------------------------- names

const RESERVED: &[&str] = &[
    "con", "prn", "aux", "nul", "com1", "com2", "com3", "com4", "com5", "com6", "com7", "com8",
    "com9", "lpt1", "lpt2", "lpt3", "lpt4", "lpt5", "lpt6", "lpt7", "lpt8", "lpt9",
];

/// `Ok` when `name` is a plain relative path that cannot leave the folder it is extracted into, on any platform.
pub fn check_name(name: &str) -> Result<(), String> {
    let bad = |why: &str| Err(format!("unsafe file name '{}': {why}", name.escape_debug()));
    if name.is_empty() || name.len() > 240 {
        return bad("empty or too long");
    }
    if name.contains('\\')
        || name.starts_with('/')
        || name.contains(':')
        || name.contains('\0')
        || name.chars().any(|c| c.is_control())
    {
        return bad("not a plain relative path");
    }
    for part in name.split('/') {
        if part.is_empty() || part == "." || part == ".." {
            return bad("empty, '.' or '..' component");
        }
        if part.len() > 120 || part.ends_with('.') || part.ends_with(' ') {
            return bad("component too long or ends with a dot or space");
        }
        let stem = part
            .split('.')
            .next()
            .unwrap_or("")
            .trim_end_matches(' ')
            .to_lowercase();
        if RESERVED.contains(&stem.as_str()) {
            return bad("reserved name");
        }
    }
    Ok(())
}

fn simple(s: &str, first: char) -> bool {
    s.starts_with(first)
        && s.len() <= 40
        && s.chars()
            .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-')
}

fn simple_file(s: &str, exts: &[&str]) -> bool {
    let Some((stem, ext)) = s.rsplit_once('.') else {
        return false;
    };
    !stem.is_empty()
        && stem.len() <= 80
        && stem
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '-' | '.'))
        && exts.contains(&ext)
}

/// The layout nyx writes; nothing else is accepted from a `.nyx` file.
pub fn allowed(name: &str) -> bool {
    let p: Vec<&str> = name.split('/').collect();
    match p.as_slice() {
        [MANIFEST]
        | ["workflow.json"]
        | ["history.jsonl"]
        | ["notes.md"]
        | [".gitignore"]
        | ["runs.jsonl"] => true,
        ["specs", f] => {
            (f.ends_with(".nyx.json") || (f.starts_with("script-") && f.ends_with(".nys")))
                && f.len() < 120
                && f.chars()
                    .all(|c| c.is_ascii_alphanumeric() || matches!(c, '-' | '.' | '_'))
        }
        ["analysis", f] => simple_file(f, &["rhai", "py", "md", "txt", "json", "csv"]),
        ["blobs", f] => {
            let prefix = f.split('.').next().unwrap_or("");
            simple(prefix, 'r')
                && simple_file(
                    f,
                    &[
                        "txt", "h5", "hdf5", "log", "json", "csv", "mesh", "png", "nys", "xdmf",
                    ],
                )
        }
        _ => false,
    }
}

fn is_script(name: &str) -> bool {
    name.starts_with("analysis/")
}

fn is_mesh(name: &str) -> bool {
    name.ends_with(".mesh")
}

/// Heavy per-run outputs under `blobs/` excluded from `ShareLevel::Recipe`.
/// Lightweight provenance (`<rid>.log`, `<rid>.analyses.json`, `specs/script-*.nys`) travels at `Recipe`;
/// `.xdmf` indices travel alongside `<rid>.h5` at `Results` and `Meshes`.
fn is_heavy(name: &str) -> bool {
    name.starts_with("blobs/") && !name.ends_with(".log") && !name.ends_with(".analyses.json")
}

// ---------------------------------------------------------------------------------------------------------- export

/// Files an export of `level` would contain (relative name, path on disk), sorted by name. `only` restricts to some experiments.
fn plan(
    w: &WorkflowDir,
    level: ShareLevel,
    only: Option<&[String]>,
) -> Result<Vec<(String, PathBuf)>, String> {
    let keep = |eid: &str| only.is_none_or(|o| o.iter().any(|x| x == eid));
    let mut files: BTreeMap<String, PathBuf> = BTreeMap::new();
    for f in ["history.jsonl", "notes.md"] {
        if w.root.join(f).is_file() {
            files.insert(f.into(), w.root.join(f));
        }
    }
    let mut hashes: Vec<String> = vec![];
    for e in w.wf.experiments.iter().filter(|e| keep(&e.id)) {
        hashes.push(e.spec_hash.clone());
    }
    let (all_runs, _) = w.runs_all();
    let mut kept_run_ids = std::collections::HashSet::new();
    if w.runs_path().is_file() {
        files.insert("runs.jsonl".into(), w.runs_path());
    }
    for r in all_runs.iter().filter(|r| {
        let eid = if r.exp.is_empty() {
            "e1"
        } else {
            r.exp.as_str()
        };
        keep(eid)
    }) {
        kept_run_ids.insert(r.id.clone());
        hashes.push(r.spec.clone());
        if let Some(ref script_rel) = r.script {
            let p = w.root.join(script_rel);
            if p.is_file() && allowed(script_rel) {
                files.insert(script_rel.clone(), p);
            }
        }
    }
    let blobs_dir = w.blobs_dir();
    if let Ok(rd) = std::fs::read_dir(&blobs_dir) {
        for f in rd.filter_map(|f| f.ok()).filter(|f| f.path().is_file()) {
            let fname = f.file_name().to_string_lossy().to_string();
            let rid = fname.split('.').next().unwrap_or("");
            if !kept_run_ids.contains(rid) {
                continue;
            }
            let name = format!("blobs/{fname}");
            let wanted = match level {
                ShareLevel::Recipe => !is_heavy(&name),
                ShareLevel::Results => !is_mesh(&name),
                ShareLevel::Meshes => true,
            };
            if wanted && allowed(&name) {
                files.insert(name, f.path());
            }
        }
    }
    let ids: Vec<&str> =
        w.wf.experiments
            .iter()
            .filter(|e| keep(&e.id))
            .map(|e| e.id.as_str())
            .collect();
    hashes.extend(
        w.history()
            .into_iter()
            .filter(|v| ids.contains(&v.experiment.as_str()))
            .flat_map(|v| [Some(v.spec_hash), v.prev_hash])
            .flatten(),
    );
    hashes.sort();
    hashes.dedup();
    for h in hashes {
        let p = w.frozen_path(&h);
        if p.is_file() {
            files.insert(
                format!("specs/{}", p.file_name().unwrap().to_string_lossy()),
                p,
            );
        }
    }
    let an = w.root.join("analysis");
    if let Ok(rd) = std::fs::read_dir(&an) {
        for f in rd.filter_map(|f| f.ok()).filter(|f| f.path().is_file()) {
            let name = format!("analysis/{}", f.file_name().to_string_lossy());
            if allowed(&name) {
                files.insert(name, f.path());
            }
        }
    }
    Ok(files.into_iter().collect())
}

/// Sizes in bytes of the files each level would contain (uncompressed; the zip is smaller), for the Share screen.
pub fn sizes(w: &WorkflowDir, only: Option<&[String]>) -> Result<[(ShareLevel, u64); 3], String> {
    let mut out = [
        (ShareLevel::Recipe, 0),
        (ShareLevel::Results, 0),
        (ShareLevel::Meshes, 0),
    ];
    for o in out.iter_mut() {
        o.1 = plan(w, o.0, only)?
            .iter()
            .map(|(_, p)| std::fs::metadata(p).map(|m| m.len()).unwrap_or(0))
            .sum();
    }
    Ok(out)
}

/// Absolute paths in string values of a spec reduced to their file names (`C:\Users\me\out\r.h5` becomes `r.h5`).
pub fn strip_paths(xml: &str) -> Result<(String, usize), String> {
    fn walk(v: &mut serde_json::Value, n: &mut usize) {
        match v {
            serde_json::Value::String(s) => {
                let b = s.as_bytes();
                let abs = s.starts_with('/')
                    || s.starts_with("\\\\")
                    || (b.len() > 2
                        && b[1] == b':'
                        && (b[2] == b'\\' || b[2] == b'/')
                        && b[0].is_ascii_alphabetic());
                if abs {
                    *s = s.rsplit(['/', '\\']).next().unwrap_or("").to_string();
                    *n += 1;
                }
            }
            serde_json::Value::Array(a) => a.iter_mut().for_each(|x| walk(x, n)),
            serde_json::Value::Object(o) => o.values_mut().for_each(|x| walk(x, n)),
            _ => {}
        }
    }
    let mut v: serde_json::Value =
        serde_json::from_str(xml).map_err(|e| format!("not a nyx project: {e}"))?;
    let mut n = 0;
    walk(&mut v, &mut n);
    if n == 0 {
        return Ok((xml.to_string(), 0));
    }
    Ok((
        serde_json::to_string_pretty(&v).map_err(|e| e.to_string())?,
        n,
    ))
}

/// How many personal paths an export would strip (for the "check before sending" panel).
pub fn count_personal_paths(w: &WorkflowDir) -> usize {
    plan(w, ShareLevel::Recipe, None)
        .map(|p| {
            p.iter()
                .filter(|(n, _)| n.ends_with(".nyx.json"))
                .filter_map(|(_, f)| std::fs::read_to_string(f).ok())
                .filter_map(|x| strip_paths(&x).ok())
                .map(|(_, n)| n)
                .sum()
        })
        .unwrap_or(0)
}

pub struct ExportOptions<'a> {
    pub level: ShareLevel,
    pub only: Option<&'a [String]>,
    pub strip_paths: bool,
    /// relative names left out of the file (scripts the sender chose not to share)
    pub exclude: &'a [String],
}

enum ExportSource {
    Bytes(Vec<u8>),
    File(PathBuf),
}

fn hash_stream<R: Read>(mut r: R, buf: &mut [u8]) -> std::io::Result<(u64, String)> {
    let mut hasher = blake3::Hasher::new();
    let mut total = 0u64;
    loop {
        let n = r.read(buf)?;
        if n == 0 {
            break;
        }
        total = total
            .checked_add(n as u64)
            .ok_or_else(|| std::io::Error::other("file size overflowed u64"))?;
        hasher.update(&buf[..n]);
    }
    Ok((total, format!("b3:{}", &hasher.finalize().to_hex()[..32])))
}

/// Writes the `.nyx` of `w` to `out` by streaming file payloads in 64 KiB chunks. The same workflow and options always give the same bytes.
pub fn export<W: Write + Seek>(w: &WorkflowDir, opt: &ExportOptions, out: W) -> Result<(), String> {
    let mut sources: Vec<(String, ExportSource)> = vec![];
    for (name, path) in plan(w, opt.level, opt.only)? {
        if opt.exclude.contains(&name) {
            continue;
        }
        if opt.strip_paths && name.ends_with(".nyx.json") {
            let mut data = std::fs::read(&path).map_err(|e| io_err(&path, e))?;
            let (x, n) = strip_paths(&String::from_utf8_lossy(&data))?;
            if n > 0 {
                data = x.into_bytes();
            }
            sources.push((name, ExportSource::Bytes(data)));
        } else if name == "runs.jsonl" {
            if let Some(only) = opt.only {
                let raw = std::fs::read_to_string(&path).map_err(|e| io_err(&path, e))?;
                let (runs, _) = crate::runs::parse(&raw);
                let mut filtered = String::new();
                for r in runs.into_iter().filter(|r| {
                    let eid = if r.exp.is_empty() {
                        "e1"
                    } else {
                        r.exp.as_str()
                    };
                    only.iter().any(|x| x == eid)
                }) {
                    filtered.push_str(&serde_json::to_string(&r).map_err(|e| e.to_string())?);
                    filtered.push('\n');
                }
                sources.push((name, ExportSource::Bytes(filtered.into_bytes())));
            } else {
                sources.push((name, ExportSource::File(path)));
            }
        } else {
            sources.push((name, ExportSource::File(path)));
        }
    }
    // the manifest of the workflow: only the chosen experiments, scripts off, no pin
    let mut wf = w.wf.clone();
    if let Some(only) = opt.only {
        wf.experiments.retain(|e| only.contains(&e.id));
    }
    wf.pinned = false;
    wf.scripts_approved = false;
    wf.share = opt.level;
    sources.push((
        "workflow.json".into(),
        ExportSource::Bytes(
            serde_json::to_string_pretty(&wf)
                .map_err(|e| e.to_string())?
                .into_bytes(),
        ),
    ));
    sources.sort_by(|a, b| a.0.cmp(&b.0));

    let mut buf = vec![0u8; STREAM_BUF_LEN];
    let mut files = Vec::with_capacity(sources.len());
    for (name, src) in &sources {
        let entry = match src {
            ExportSource::Bytes(d) => FileEntry {
                path: name.clone(),
                size: d.len() as u64,
                hash: hash_bytes(d),
            },
            ExportSource::File(path) => {
                let f = std::fs::File::open(path).map_err(|e| io_err(path, e))?;
                let (size, hash) = hash_stream(f, &mut buf).map_err(|e| io_err(path, e))?;
                FileEntry {
                    path: name.clone(),
                    size,
                    hash,
                }
            }
        };
        files.push(entry);
    }
    let expected: BTreeMap<String, (u64, String)> = files
        .iter()
        .map(|fe| (fe.path.clone(), (fe.size, fe.hash.clone())))
        .collect();
    let am = ArchiveManifest {
        format: FORMAT,
        kind: "nyx-archive".into(),
        level: opt.level,
        nyx_version: env!("CARGO_PKG_VERSION").into(),
        files,
    };
    sources.push((
        MANIFEST.into(),
        ExportSource::Bytes(
            serde_json::to_string_pretty(&am)
                .map_err(|e| e.to_string())?
                .into_bytes(),
        ),
    ));
    sources.sort_by(|a, b| a.0.cmp(&b.0));

    let mut z = zip::ZipWriter::new(out);
    let base_opt = zip::write::SimpleFileOptions::default()
        .compression_method(zip::CompressionMethod::Deflated)
        .compression_level(Some(6))
        .last_modified_time(zip::DateTime::default())
        .unix_permissions(0o644);
    let stored_opt = zip::write::SimpleFileOptions::default()
        .compression_method(zip::CompressionMethod::Stored)
        .last_modified_time(zip::DateTime::default())
        .unix_permissions(0o644);
    for (name, src) in sources {
        match src {
            ExportSource::Bytes(data) => {
                let o = base_opt.large_file(data.len() as u64 >= u32::MAX as u64);
                z.start_file(name, o).map_err(|e| e.to_string())?;
                z.write_all(&data).map_err(|e| e.to_string())?;
            }
            ExportSource::File(path) => {
                let (exp_size, exp_hash) = expected
                    .get(&name)
                    .ok_or_else(|| format!("missing manifest entry for {name}"))?;
                let lower = name.to_ascii_lowercase();
                let file_opt = if lower.ends_with(".h5") || lower.ends_with(".hdf5") {
                    stored_opt
                } else {
                    base_opt
                };
                let o = file_opt.large_file(*exp_size >= u32::MAX as u64);
                z.start_file(name, o).map_err(|e| e.to_string())?;
                let mut f = std::fs::File::open(&path).map_err(|e| io_err(&path, e))?;
                let mut hasher = blake3::Hasher::new();
                let mut written = 0u64;
                loop {
                    let n = f.read(&mut buf).map_err(|e| io_err(&path, e))?;
                    if n == 0 {
                        break;
                    }
                    written = written
                        .checked_add(n as u64)
                        .ok_or_else(|| io_err(&path, "file size overflowed u64"))?;
                    hasher.update(&buf[..n]);
                    z.write_all(&buf[..n]).map_err(|e| e.to_string())?;
                }
                let actual_hash = format!("b3:{}", &hasher.finalize().to_hex()[..32]);
                if written != *exp_size || actual_hash != *exp_hash {
                    return Err(io_err(&path, "file changed while exporting"));
                }
            }
        }
    }
    z.finish().map_err(|e| e.to_string())?;
    Ok(())
}

pub fn export_bytes(w: &WorkflowDir, opt: &ExportOptions) -> Result<Vec<u8>, String> {
    let mut buf = std::io::Cursor::new(Vec::new());
    export(w, opt, &mut buf)?;
    Ok(buf.into_inner())
}

/// Streams the `.nyx` archive directly through `BufWriter<File>` backed by an exclusive `create_new` sibling staging file, then renames into place.
pub fn export_file(w: &WorkflowDir, opt: &ExportOptions, path: &Path) -> Result<u64, String> {
    let (mut guard, file) = open_exclusive_staging(path).map_err(|e| io_err(path, e))?;
    let tmp = guard.path().to_path_buf();
    let len = {
        let mut writer = std::io::BufWriter::new(file);
        export(w, opt, &mut writer)?;
        writer.flush().map_err(|e| io_err(&tmp, e))?;
        let file = writer
            .into_inner()
            .map_err(|e| io_err(&tmp, e.into_error()))?;
        file.metadata().map_err(|e| io_err(&tmp, e))?.len()
    };
    rename_replace(&tmp, path).map_err(|e| io_err(path, e))?;
    guard.disarm();
    Ok(len)
}

// ---------------------------------------------------------------------------------------------------------- inspect and import

const MANIFEST_CAP: u64 = 1 << 20;
const WORKFLOW_CAP: u64 = 4 << 20;
const HISTORY_CAP: u64 = 8 << 20;
const STREAM_BUF_LEN: usize = 64 * 1024;
const RATIO_MIN_BYTES: u64 = 65_536;
const RATIO_MIN_COMPRESSED: u64 = 1024;

/// What a `.nyx` file contains, read without extracting anything.
#[derive(Clone, Debug, Default)]
pub struct Inspection {
    pub title: String,
    pub summary: String,
    pub tags: Vec<String>,
    pub experiments: usize,
    pub runs: usize,
    pub versions: usize,
    pub level: Option<ShareLevel>,
    pub nyx_version: String,
    pub file_bytes: u64,
    pub unpacked_bytes: u64,
    /// scripts inside (they stay off until approved)
    pub scripts: Vec<String>,
    /// the content hashes all match
    pub intact: bool,
    /// why the file cannot be opened; empty when it can
    pub problems: Vec<String>,
}

struct ParsedArchive {
    files: BTreeMap<String, FileEntry>,
}

fn read_options() -> zip::read::ZipReadOptions<'static> {
    zip::read::ZipReadOptions::new().enforce_header_consistency(true)
}

fn is_symlink_entry<R: Read>(f: &zip::read::ZipFile<'_, R>) -> bool {
    f.is_symlink() || f.unix_mode().is_some_and(|m| m & 0o170000 == 0o120000)
}

fn count_non_empty_lines(bytes: &[u8]) -> usize {
    bytes
        .split(|c| *c == b'\n')
        .filter(|l| !l.is_empty())
        .count()
}

#[derive(Default)]
struct LineCounter {
    count: usize,
    cur_non_empty: bool,
}

impl LineCounter {
    fn feed(&mut self, chunk: &[u8]) {
        for &b in chunk {
            if b == b'\n' {
                if self.cur_non_empty {
                    self.count += 1;
                    self.cur_non_empty = false;
                }
            } else {
                self.cur_non_empty = true;
            }
        }
    }

    fn finish(self) -> usize {
        self.count + usize::from(self.cur_non_empty)
    }
}

enum StreamStop {
    Limit(String),
    Io(String),
}

struct StreamedEntry {
    bytes: u64,
    hash: String,
    captured: Option<Vec<u8>>,
    versions: Option<usize>,
}

struct StreamSpec<'a> {
    name: &'a str,
    file_bytes: u64,
    lim: &'a Limits,
    file_cap: u64,
    capture_cap: Option<usize>,
    count_lines: bool,
}

fn stream_entry<R: Read>(
    f: &mut zip::read::ZipFile<'_, R>,
    spec: StreamSpec<'_>,
    total: &mut u64,
    buf: &mut [u8],
) -> Result<StreamedEntry, StreamStop> {
    let StreamSpec {
        name,
        file_bytes,
        lim,
        file_cap,
        capture_cap,
        count_lines,
    } = spec;
    let eff_comp = f
        .compressed_size()
        .clamp(RATIO_MIN_COMPRESSED, file_bytes.max(RATIO_MIN_COMPRESSED));
    let mut hasher = blake3::Hasher::new();
    let mut n_file = 0u64;
    let mut captured = capture_cap.map(|_| Vec::new());
    let mut line_counter = if count_lines {
        Some(LineCounter::default())
    } else {
        None
    };
    let mut capture_overflowed = false;

    loop {
        let n = f.read(buf).map_err(|e| StreamStop::Io(e.to_string()))?;
        if n == 0 {
            break;
        }
        let chunk = &buf[..n];
        n_file = n_file
            .checked_add(n as u64)
            .ok_or_else(|| StreamStop::Limit(format!("'{name}' overflowed size limit")))?;
        *total = total.checked_add(n as u64).ok_or_else(|| {
            StreamStop::Limit(format!("more than {} bytes in all", lim.max_total))
        })?;

        if n_file > lim.max_file {
            return Err(StreamStop::Limit(format!(
                "'{name}' is {n_file} bytes; the limit per file is {}",
                lim.max_file
            )));
        }
        if n_file > file_cap {
            return Err(StreamStop::Limit(format!(
                "'{name}' is larger than the {file_cap} byte limit"
            )));
        }
        if *total > lim.max_total {
            return Err(StreamStop::Limit(format!(
                "more than {} bytes in all",
                lim.max_total
            )));
        }
        if n_file > RATIO_MIN_BYTES && n_file / eff_comp > lim.max_ratio {
            return Err(StreamStop::Limit(format!(
                "'{name}' is compressed more than {}:1",
                lim.max_ratio
            )));
        }

        hasher.update(chunk);
        if let Some(lc) = line_counter.as_mut() {
            lc.feed(chunk);
        }
        if let (Some(cap), Some(out)) = (capture_cap, captured.as_mut()) {
            if !capture_overflowed {
                if out.len().saturating_add(n) <= cap {
                    out.extend_from_slice(chunk);
                } else if count_lines {
                    // For history.jsonl > 8 MiB, drop the buffer and rely on the streaming line counter.
                    *out = Vec::new();
                    capture_overflowed = true;
                } else {
                    return Err(StreamStop::Limit(format!(
                        "'{name}' is larger than the {cap} byte metadata limit"
                    )));
                }
            }
        }
    }

    let versions = if count_lines {
        if !capture_overflowed {
            captured.as_deref().map(count_non_empty_lines)
        } else {
            line_counter.map(LineCounter::finish)
        }
    } else {
        None
    };

    Ok(StreamedEntry {
        bytes: n_file,
        hash: format!("b3:{}", &hasher.finalize().to_hex()[..32]),
        captured,
        versions,
    })
}

fn inspect_zip<R: Read + Seek>(
    z: &mut zip::ZipArchive<R>,
    file_bytes: u64,
    lim: &Limits,
) -> (Inspection, Option<ParsedArchive>) {
    let mut ins = Inspection {
        file_bytes,
        ..Default::default()
    };
    if z.len() > lim.max_entries {
        ins.problems.push(format!(
            "{} entries; the limit is {}",
            z.len(),
            lim.max_entries
        ));
        return (ins, None);
    }

    // Pass 1: vet ZIP entry names, types, uniqueness, and declared header bounds before any decompression.
    let mut zip_seen = std::collections::HashSet::new();
    let mut zip_entries: BTreeMap<String, usize> = BTreeMap::new();
    let mut manifest_idx: Option<usize> = None;
    let mut header_total = 0u64;

    for i in 0..z.len() {
        let f = match z.by_index_raw(i) {
            Ok(f) => f,
            Err(e) => {
                ins.problems.push(e.to_string());
                return (ins, None);
            }
        };
        let name = match f.name() {
            Ok(n) => n.into_owned(),
            Err(e) => {
                ins.problems.push(e.to_string());
                return (ins, None);
            }
        };
        if is_symlink_entry(&f) || f.encrypted() {
            ins.problems
                .push(format!("'{name}' is a link or encrypted"));
            return (ins, None);
        }
        if f.is_dir() {
            continue;
        }
        if let Err(e) = check_name(&name) {
            ins.problems.push(e);
            return (ins, None);
        }
        if !allowed(&name) {
            ins.problems
                .push(format!("'{name}' is not a file a nyx workflow contains"));
            return (ins, None);
        }
        if !zip_seen.insert(name.to_ascii_lowercase()) {
            ins.problems.push(format!("'{name}' appears twice"));
            return (ins, None);
        }
        if f.size() > lim.max_file {
            ins.problems.push(format!(
                "'{name}' is {} bytes; the limit per file is {}",
                f.size(),
                lim.max_file
            ));
            return (ins, None);
        }
        let eff_comp = f
            .compressed_size()
            .clamp(RATIO_MIN_COMPRESSED, file_bytes.max(RATIO_MIN_COMPRESSED));
        if f.size() > RATIO_MIN_BYTES && f.size() / eff_comp > lim.max_ratio {
            ins.problems.push(format!(
                "'{name}' is compressed more than {}:1",
                lim.max_ratio
            ));
            return (ins, None);
        }
        if (file_bytes > 0 && f.compressed_size() > file_bytes)
            || (f.size() > 0 && f.compressed_size() == 0)
        {
            ins.problems
                .push(format!("'{name}' has an invalid compressed size header"));
            return (ins, None);
        }
        header_total = match header_total.checked_add(f.size()) {
            Some(t) if t <= lim.max_total => t,
            _ => {
                ins.problems
                    .push(format!("more than {} bytes in all", lim.max_total));
                return (ins, None);
            }
        };
        if name == MANIFEST {
            manifest_idx = Some(i);
        } else {
            zip_entries.insert(name, i);
        }
    }

    let Some(m_idx) = manifest_idx else {
        ins.problems
            .push(format!("no readable {MANIFEST}: missing from archive"));
        return (ins, None);
    };

    let mut total = 0u64;
    let mut buf = vec![0u8; STREAM_BUF_LEN];
    let manifest_bytes = {
        let mut mf = match z.by_index_with_options(m_idx, read_options()) {
            Ok(f) => f,
            Err(e) => {
                ins.problems.push(format!("no readable {MANIFEST}: {e}"));
                return (ins, None);
            }
        };
        let m_spec = StreamSpec {
            name: MANIFEST,
            file_bytes,
            lim,
            file_cap: MANIFEST_CAP,
            capture_cap: Some(MANIFEST_CAP as usize),
            count_lines: false,
        };
        match stream_entry(&mut mf, m_spec, &mut total, &mut buf) {
            Ok(s) => s.captured.unwrap_or_default(),
            Err(StreamStop::Limit(why)) => {
                ins.problems.push(why);
                return (ins, None);
            }
            Err(StreamStop::Io(e)) => {
                ins.problems.push(format!("no readable {MANIFEST}: {e}"));
                return (ins, None);
            }
        }
    };

    let manifest: ArchiveManifest = match serde_json::from_slice(&manifest_bytes) {
        Ok(m) => m,
        Err(e) => {
            ins.problems.push(format!("no readable {MANIFEST}: {e}"));
            return (ins, None);
        }
    };
    if manifest.kind != "nyx-archive" || manifest.format > FORMAT {
        ins.problems.push(format!(
            "made with a newer nyx (format {}); this one reads format {FORMAT}",
            manifest.format
        ));
        return (ins, None);
    }
    ins.level = Some(manifest.level);
    ins.nyx_version = manifest.nyx_version.clone();

    if manifest.files.len() > lim.max_entries {
        ins.problems.push(format!(
            "{} entries in manifest; the limit is {}",
            manifest.files.len(),
            lim.max_entries
        ));
        return (ins, None);
    }

    // Harden manifest entries: unique path & case-insensitive path, path safety, per-file & total caps.
    let mut seen = std::collections::HashSet::with_capacity(manifest.files.len());
    let mut exact = std::collections::HashSet::with_capacity(manifest.files.len());
    let mut manifest_map = BTreeMap::new();
    let mut manifest_total = 0u64;
    for fe in &manifest.files {
        if fe.path == MANIFEST {
            ins.problems
                .push(format!("'{MANIFEST}' cannot be listed in manifest"));
            return (ins, None);
        }
        if let Err(e) = check_name(&fe.path) {
            ins.problems.push(e);
            return (ins, None);
        }
        if !allowed(&fe.path) {
            ins.problems.push(format!(
                "'{}' is not a file a nyx workflow contains",
                fe.path
            ));
            return (ins, None);
        }
        if !exact.insert(fe.path.clone()) || !seen.insert(fe.path.to_ascii_lowercase()) {
            ins.problems
                .push(format!("'{}' appears twice in manifest", fe.path));
            return (ins, None);
        }
        if fe.size > lim.max_file {
            ins.problems.push(format!(
                "'{}' is {} bytes; the limit per file is {}",
                fe.path, fe.size, lim.max_file
            ));
            return (ins, None);
        }
        manifest_total = match manifest_total.checked_add(fe.size) {
            Some(t) if t <= lim.max_total => t,
            _ => {
                ins.problems
                    .push(format!("more than {} bytes in all", lim.max_total));
                return (ins, None);
            }
        };
        manifest_map.insert(fe.path.clone(), fe.clone());
    }

    // Enforce exact 1-to-1 correspondence between ZIP non-dir entries (excluding MANIFEST) and manifest.files.
    let mut intact = true;
    for name in zip_entries.keys() {
        if !manifest_map.contains_key(name) {
            intact = false;
            ins.problems
                .push(format!("'{name}' is in the file but not in its list"));
        }
    }

    for fe in manifest_map.values() {
        let Some(&idx) = zip_entries.get(&fe.path) else {
            intact = false;
            ins.problems
                .push(format!("'{}' is listed but missing", fe.path));
            continue;
        };
        let mut f = match z.by_index_with_options(idx, read_options()) {
            Ok(f) => f,
            Err(e) => {
                intact = false;
                ins.problems
                    .push(format!("'{}' does not match its checksum: {e}", fe.path));
                continue;
            }
        };
        let (cap_limit, capture_cap, count_lines) = match fe.path.as_str() {
            "workflow.json" => (
                WORKFLOW_CAP.min(lim.max_file),
                Some(WORKFLOW_CAP as usize),
                false,
            ),
            "history.jsonl" => (lim.max_file, Some(HISTORY_CAP as usize), true),
            _ => (lim.max_file, None, false),
        };
        let spec = StreamSpec {
            name: &fe.path,
            file_bytes,
            lim,
            file_cap: cap_limit,
            capture_cap,
            count_lines,
        };
        let streamed = match stream_entry(&mut f, spec, &mut total, &mut buf) {
            Ok(s) => s,
            Err(StreamStop::Limit(why)) => {
                ins.problems.push(why);
                return (ins, None);
            }
            Err(StreamStop::Io(e)) => {
                intact = false;
                ins.problems
                    .push(format!("'{}' does not match its checksum: {e}", fe.path));
                continue;
            }
        };
        if streamed.bytes != fe.size || streamed.hash != fe.hash {
            intact = false;
            ins.problems
                .push(format!("'{}' does not match its checksum", fe.path));
            continue;
        }
        if fe.path == "workflow.json" {
            let b = streamed.captured.as_deref().unwrap_or(&[]);
            if let Ok(wf) = serde_json::from_slice::<Workflow>(b) {
                ins.title = wf.title.clone();
                ins.tags = wf.tags.clone();
                ins.experiments = wf.experiments.len();
                ins.runs = wf.run_count();
                ins.summary = wf.summary();
                if wf.nyx != FORMAT {
                    ins.problems
                        .push(format!("unsupported nyx workflow format {}", wf.nyx));
                }
            } else {
                ins.problems
                    .push("workflow.json is not a nyx workflow".into());
            }
        }
        if fe.path == "history.jsonl" {
            ins.versions = streamed.versions.unwrap_or(0);
        }
        if is_script(&fe.path) {
            ins.scripts.push(fe.path.clone());
        }
    }

    if !manifest_map.contains_key("workflow.json") {
        ins.problems.push("workflow.json is missing".into());
    }
    if ins.versions == 0
        && !ins.title.is_empty()
        && !ins.problems.iter().any(|p| p.contains("workflow.json"))
    {
        ins.versions = 1;
    }
    ins.unpacked_bytes = total;
    ins.intact = intact && ins.problems.is_empty();
    let parsed = if ins.intact {
        Some(ParsedArchive {
            files: manifest_map,
        })
    } else {
        None
    };
    (ins, parsed)
}

pub fn inspect(path: &Path, lim: &Limits) -> Inspection {
    let f = match std::fs::File::open(path) {
        Ok(f) => f,
        Err(e) => {
            let mut ins = Inspection::default();
            ins.problems.push(io_err(path, e));
            return ins;
        }
    };
    let file_bytes = f.metadata().map(|m| m.len()).unwrap_or(0);
    let mut z = match zip::ZipArchive::new(f) {
        Ok(z) => z,
        Err(e) => {
            let mut ins = Inspection {
                file_bytes,
                ..Default::default()
            };
            ins.problems
                .push(io_err(path, format!("not a .nyx file: {e}")));
            return ins;
        }
    };
    inspect_zip(&mut z, file_bytes, lim).0
}

struct TempDirGuard(Option<PathBuf>);

impl TempDirGuard {
    fn disarm(&mut self) {
        self.0 = None;
    }
}

impl Drop for TempDirGuard {
    fn drop(&mut self) {
        if let Some(p) = self.0.take() {
            let _ = std::fs::remove_dir_all(p);
        }
    }
}

/// Unpacks `path` as a new workflow in `workspace` (fresh id, scripts off, not pinned, origin "imported").
pub fn import(path: &Path, workspace: &Path, lim: &Limits) -> Result<WorkflowDir, String> {
    let f = std::fs::File::open(path).map_err(|e| io_err(path, e))?;
    let file_bytes = f.metadata().map(|m| m.len()).unwrap_or(0);
    let mut z =
        zip::ZipArchive::new(f).map_err(|e| io_err(path, format!("not a .nyx file: {e}")))?;
    let (ins, parsed) = inspect_zip(&mut z, file_bytes, lim);
    let Some(mut parsed) = parsed.filter(|_| ins.problems.is_empty() && ins.intact) else {
        let why = if ins.problems.is_empty() {
            "archive failed integrity verification".to_string()
        } else {
            ins.problems.join("; ")
        };
        return Err(format!("this .nyx file was not opened: {why}"));
    };

    create_private_dir_all(workspace).map_err(|e| io_err(workspace, e))?;
    let tmp = (0..8)
        .find_map(|_| {
            let cand = workspace.join(format!(".import-{}", random_token()));
            match create_private_dir_exclusive(&cand) {
                Ok(()) => Some(Ok(cand)),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => None,
                Err(e) => Some(Err(io_err(&cand, e))),
            }
        })
        .transpose()?
        .ok_or_else(|| {
            io_err(
                workspace,
                "could not allocate unique import staging directory",
            )
        })?;
    let mut tmp_guard = TempDirGuard(Some(tmp.clone()));

    let mut total = 0u64;
    let mut seen = std::collections::HashSet::new();
    let mut buf = vec![0u8; STREAM_BUF_LEN];
    for i in 0..z.len() {
        let mut f = z
            .by_index_with_options(i, read_options())
            .map_err(|e| e.to_string())?;
        let symlink = is_symlink_entry(&f);
        let encrypted = f.encrypted();
        let is_dir = f.is_dir();
        let name = f.name().map_err(|e| e.to_string())?.into_owned();
        if symlink || encrypted {
            return Err(format!(
                "'{name}' is a link or encrypted; the file was not opened"
            ));
        }
        if is_dir {
            continue;
        }
        if name == MANIFEST {
            continue;
        }
        check_name(&name)?;
        if !allowed(&name) {
            return Err(format!(
                "'{name}' is not a file a nyx workflow contains; the file was not opened"
            ));
        }
        if !seen.insert(name.to_ascii_lowercase()) {
            return Err(format!("'{name}' appears twice; the file was not opened"));
        }
        let fe = parsed.files.remove(&name).ok_or_else(|| {
            format!("'{name}' is not listed in {MANIFEST}; the file was not opened")
        })?;

        let dest = tmp.join(&name);
        if let Some(d) = dest.parent() {
            create_private_dir_all(d).map_err(|e| io_err(d, e))?;
        }
        // counted while decompressing: the header size is not trusted
        let mut out = open_exclusive_private_file(&dest).map_err(|e| io_err(&dest, e))?;
        let mut hasher = blake3::Hasher::new();
        let mut n_file = 0u64;
        let eff_comp = f
            .compressed_size()
            .clamp(RATIO_MIN_COMPRESSED, file_bytes.max(RATIO_MIN_COMPRESSED));
        loop {
            let n = f.read(&mut buf).map_err(|e| io_err(&dest, e))?;
            if n == 0 {
                break;
            }
            n_file = n_file
                .checked_add(n as u64)
                .ok_or_else(|| format!("'{name}' overflowed size; the file was not opened"))?;
            total = total.checked_add(n as u64).ok_or_else(|| {
                format!(
                    "more than {} bytes in all; the file was not opened",
                    lim.max_total
                )
            })?;
            if n_file > lim.max_file || n_file > fe.size {
                return Err(format!("'{name}' is larger than its header said ({n_file} > limit per file {}); the file was not opened", lim.max_file));
            }
            if total > lim.max_total {
                return Err(format!(
                    "more than {} bytes in all; the file was not opened",
                    lim.max_total
                ));
            }
            if n_file > RATIO_MIN_BYTES && n_file / eff_comp > lim.max_ratio {
                return Err(format!(
                    "'{name}' is compressed more than {}:1; the file was not opened",
                    lim.max_ratio
                ));
            }
            hasher.update(&buf[..n]);
            out.write_all(&buf[..n]).map_err(|e| io_err(&dest, e))?;
        }
        out.flush().map_err(|e| io_err(&dest, e))?;
        let hash = format!("b3:{}", &hasher.finalize().to_hex()[..32]);
        if n_file != fe.size || hash != fe.hash {
            return Err(format!(
                "'{name}' does not match its checksum; the file was not opened"
            ));
        }
    }
    if !parsed.files.is_empty() {
        return Err("missing listed files; the file was not opened".to_string());
    }

    let mut d = WorkflowDir::open(&tmp)?;
    d.wf.id = short_id();
    d.wf.origin = "imported".into();
    d.wf.pinned = false;
    d.wf.scripts_approved = false;
    d.wf.touched = iso(now_secs());
    d.save()?;
    let wf_root = crate::flow::workflows_root(workspace);
    create_private_dir_all(&wf_root).map_err(|e| io_err(&wf_root, e))?;
    crate::flow::ensure_workspace_gitignore(workspace)?;
    let base_slug = slug(&d.wf.title);
    let mut final_dir = wf_root.join(&base_slug);
    let mut n = 2usize;
    while final_dir.exists() {
        final_dir = wf_root.join(format!("{base_slug}-{n}"));
        n += 1;
    }
    std::fs::rename(&tmp, &final_dir).map_err(|e| io_err(&final_dir, e))?;
    tmp_guard.disarm();
    d.root = final_dir;
    Ok(d)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flow::tests::{spec_json, tmp};
    use crate::runs::RunRecord;

    fn workflow(ws: &Path) -> WorkflowDir {
        let mut d =
            WorkflowDir::create(ws, "SOI TE modes sweep", "gui", &spec_json(5e-7, 4)).unwrap();
        d.set_tags(vec!["soi".into(), "te modes".into()]).unwrap();
        d.set_notes("width sweep").unwrap();
        let spec = d.read_spec("e1").unwrap();
        for i in 0..3 {
            let r = d
                .record_run(
                    "e1",
                    RunRecord {
                        sec: 0.1,
                        metrics: [("neff_re".to_string(), 2.4 + 0.01 * i as f64)].into(),
                        ..Default::default()
                    },
                    &spec,
                )
                .unwrap();
            let dir = d.blobs_dir();
            std::fs::create_dir_all(&dir).unwrap();
            std::fs::write(d.blob_log(&r.id), "stage log").unwrap();
            std::fs::write(d.blob_h5(&r.id), vec![7u8; 5000]).unwrap();
        }
        std::fs::create_dir_all(d.root.join("analysis")).unwrap();
        std::fs::write(d.root.join("analysis/dispersion.rhai"), "let x = 1;").unwrap();
        d
    }

    fn names(bytes: &[u8]) -> Vec<String> {
        let mut z = zip::ZipArchive::new(std::io::Cursor::new(bytes)).unwrap();
        (0..z.len())
            .map(|i| z.by_index(i).unwrap().name().unwrap().into_owned())
            .collect()
    }

    fn opt(level: ShareLevel) -> ExportOptions<'static> {
        ExportOptions {
            level,
            only: None,
            strip_paths: true,
            exclude: &[],
        }
    }

    #[test]
    fn export_is_deterministic_and_levels_choose_the_contents() {
        let ws = tmp("exp");
        let d = workflow(&ws);
        let a = export_bytes(&d, &opt(ShareLevel::Recipe)).unwrap();
        // touching file times must not change the bytes
        std::thread::sleep(std::time::Duration::from_millis(30));
        std::fs::write(d.root.join("notes.md"), "width sweep").unwrap();
        let b = export_bytes(&d, &opt(ShareLevel::Recipe)).unwrap();
        assert_eq!(a, b, "same workflow, same bytes");
        let n = names(&a);
        let mut sorted = n.clone();
        sorted.sort();
        assert_eq!(n, sorted, "sorted order");
        assert!(
            n.iter().any(|x| x == "runs.jsonl")
                && n.iter().any(|x| x == "workflow.json")
                && n.iter().any(|x| x == "analysis/dispersion.rhai")
                && n.iter().any(|x| x.ends_with(".log"))
        );
        assert!(
            !n.iter().any(|x| x.ends_with(".h5")),
            "recipe has no heavy files: {n:?}"
        );
        let r = export_bytes(&d, &opt(ShareLevel::Results)).unwrap();
        assert_eq!(names(&r).iter().filter(|x| x.ends_with(".h5")).count(), 3);
        assert!(r.len() > a.len());
        let s = sizes(&d, None).unwrap();
        assert!(s[0].1 < s[1].1 && s[1].1 <= s[2].1);
        // subset: only e1 (the fork e2 is left out)
        let mut d2 = WorkflowDir::open(&d.root).unwrap();
        d2.fork("e1", "second").unwrap();
        let only = vec!["e1".to_string()];
        let sub = export_bytes(
            &d2,
            &ExportOptions {
                level: ShareLevel::Recipe,
                only: Some(&only),
                strip_paths: true,
                exclude: &[],
            },
        )
        .unwrap();
        assert!(!names(&sub).iter().any(|x| x.starts_with("e2/")));
        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn a_workflow_goes_out_and_comes_back_whole_with_scripts_off() {
        let ws = tmp("rt");
        let d = workflow(&ws);
        let file = ws.join("out.nyx");
        let size = export_file(&d, &opt(ShareLevel::Recipe), &file).unwrap();
        assert_eq!(size, std::fs::metadata(&file).unwrap().len());
        let ins = inspect(&file, &Limits::default());
        assert!(ins.problems.is_empty(), "{:?}", ins.problems);
        assert!(ins.intact);
        assert_eq!(
            (ins.title.as_str(), ins.experiments, ins.runs, ins.versions),
            ("SOI TE modes sweep", 1, 3, 1)
        );
        assert_eq!(ins.scripts, ["analysis/dispersion.rhai"]);
        assert_eq!(ins.level, Some(ShareLevel::Recipe));

        let inbox = tmp("inbox");
        let mut got = import(&file, &inbox, &Limits::default()).unwrap();
        assert_ne!(
            got.wf.id, d.wf.id,
            "a new id, so the original is never overwritten"
        );
        assert_eq!(got.wf.origin, "imported");
        assert!(!got.wf.scripts_approved);
        assert_eq!(got.runs("e1").0.len(), 3);
        assert_eq!(got.read_spec("e1").unwrap(), d.read_spec("e1").unwrap());
        assert_eq!(got.history().len(), d.history().len());
        assert!(got.root.join("analysis/dispersion.rhai").exists());
        assert!(!got.digest_is_stale());
        // and it can be shared on: the second export of the import has the same files
        got.touch().unwrap();
        assert_eq!(
            names(&export_bytes(&got, &opt(ShareLevel::Recipe)).unwrap()),
            names(&std::fs::read(&file).unwrap())
        );
        assert_eq!(
            std::fs::read_dir(crate::flow::workflows_root(&inbox))
                .unwrap()
                .count(),
            1,
            "one imported workflow folder and no temporary folder left behind"
        );
        assert!(
            !std::fs::read_dir(&inbox)
                .unwrap()
                .filter_map(|e| e.ok())
                .any(|e| e.file_name().to_string_lossy().contains(".tmp")),
            "no temporary staging folder left behind"
        );
        let _ = std::fs::remove_dir_all(&ws);
        let _ = std::fs::remove_dir_all(&inbox);
    }

    #[test]
    fn provenance_nys_and_xdmf_round_trip_with_blake3_integrity() {
        let ws = tmp("prov_nys_xdmf");
        let mut d = workflow(&ws);
        let spec = d.read_spec("e1").unwrap();
        let nys_text = "nyx.project_new(dim=2, title='prov')\nnyx.solve_run(wait=True)\n";
        let nys_bytes = nys_text.as_bytes().to_vec();
        let nys_hash = hash_bytes(&nys_bytes);
        let (rel_nys, _) = d.ensure_script(nys_text).unwrap();
        let rec = d
            .record_run(
                "e1",
                RunRecord {
                    sec: 0.2,
                    metrics: [("neff_re".to_string(), 2.45)].into(),
                    script: Some(rel_nys.clone()),
                    ..Default::default()
                },
                &spec,
            )
            .unwrap();
        let blobs_dir = d.blobs_dir();
        std::fs::create_dir_all(&blobs_dir).unwrap();
        let xdmf_bytes = b"<?xml version=\"1.0\"?>\n<Xdmf Version=\"3.0\"><Domain><Information Name=\"Note\" Value=\"nyx\"/></Domain></Xdmf>\n".to_vec();
        let h5_bytes = vec![42u8; 256];

        std::fs::write(d.blob_log(&rec.id), b"ok\n").unwrap();
        std::fs::write(d.blob_h5(&rec.id), &h5_bytes).unwrap();
        std::fs::write(blobs_dir.join(format!("{}.xdmf", rec.id)), &xdmf_bytes).unwrap();

        let rel_xdmf = format!("blobs/{}.xdmf", rec.id);
        assert!(allowed(&rel_nys), "{rel_nys} must be allowed");
        assert!(allowed(&rel_xdmf), "{rel_xdmf} must be allowed");

        // Recipe keeps lightweight script provenance (specs/script-*.nys) and <rid>.log, while excluding heavy results (<rid>.h5 + .xdmf)
        let recipe_zip = export_bytes(&d, &opt(ShareLevel::Recipe)).unwrap();
        let recipe_names = names(&recipe_zip);
        assert!(
            recipe_names.contains(&rel_nys),
            "Recipe must preserve .nys provenance: {recipe_names:?}"
        );
        assert!(
            !recipe_names.contains(&rel_xdmf),
            "Recipe must exclude heavy .xdmf index without .h5: {recipe_names:?}"
        );
        assert!(!recipe_names.iter().any(|n| n.ends_with(".h5")));

        // Results keeps .nys, .h5, and .xdmf with exact BLAKE3 manifest hashes and intact round-trip
        let file = ws.join("results.nyx");
        export_file(&d, &opt(ShareLevel::Results), &file).unwrap();
        let ins = inspect(&file, &Limits::default());
        assert!(ins.problems.is_empty(), "{:?}", ins.problems);
        assert!(ins.intact);

        let zip_file = std::fs::File::open(&file).unwrap();
        let mut z = zip::ZipArchive::new(zip_file).unwrap();
        let mut m_bytes = Vec::new();
        z.by_name(MANIFEST)
            .unwrap()
            .read_to_end(&mut m_bytes)
            .unwrap();
        let manifest: ArchiveManifest = serde_json::from_slice(&m_bytes).unwrap();
        let nys_entry = manifest
            .files
            .iter()
            .find(|f| f.path == rel_nys)
            .expect("nys in manifest");
        let xdmf_entry = manifest
            .files
            .iter()
            .find(|f| f.path == rel_xdmf)
            .expect("xdmf in manifest");
        assert_eq!(nys_entry.hash, nys_hash);
        assert_eq!(xdmf_entry.hash, hash_bytes(&xdmf_bytes));

        let inbox = tmp("prov_inbox");
        let imported = import(&file, &inbox, &Limits::default()).unwrap();
        let got_nys = std::fs::read(imported.root.join(&rel_nys)).unwrap();
        let got_xdmf =
            std::fs::read(imported.blobs_dir().join(format!("{}.xdmf", rec.id))).unwrap();
        assert_eq!(hash_bytes(&got_nys), nys_hash);
        assert_eq!(hash_bytes(&got_xdmf), hash_bytes(&xdmf_bytes));
        assert_eq!(got_nys, nys_bytes);
        assert_eq!(got_xdmf, xdmf_bytes);

        let _ = std::fs::remove_dir_all(&ws);
        let _ = std::fs::remove_dir_all(&inbox);
    }

    #[test]
    fn personal_paths_are_reduced_to_file_names() {
        let mut v = serde_json::json!({"output": {"path": "C:\\Users\\dana\\out\\r.h5"}, "other": "relative/x.h5", "unix": "/home/dana/r.h5"});
        let (out, n) = strip_paths(&v.to_string()).unwrap();
        assert_eq!(n, 2);
        v = serde_json::from_str(&out).unwrap();
        assert_eq!(v["output"]["path"], "r.h5");
        assert_eq!(v["unix"], "r.h5");
        assert_eq!(v["other"], "relative/x.h5");
        assert!(!out.contains("dana"));
    }

    // ---- hostile files

    fn build(entries: &[(&str, Vec<u8>)]) -> Vec<u8> {
        let mut z = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        let o = zip::write::SimpleFileOptions::default()
            .compression_method(zip::CompressionMethod::Deflated);
        for (n, d) in entries {
            z.start_file(*n, o).unwrap();
            z.write_all(d).unwrap();
        }
        z.finish().unwrap().into_inner()
    }

    fn try_open(bytes: &[u8], lim: &Limits) -> Result<WorkflowDir, String> {
        let ws = tmp("hostile");
        let f = ws.join("x.nyx");
        std::fs::write(&f, bytes).unwrap();
        let inbox = ws.join("inbox");
        std::fs::create_dir_all(&inbox).unwrap();
        let r = import(&f, &inbox, lim);
        if r.is_err() {
            assert_eq!(
                std::fs::read_dir(&inbox).unwrap().count(),
                0,
                "a refused file leaves nothing behind"
            );
        }
        let _ = std::fs::remove_dir_all(&ws);
        r
    }

    #[test]
    fn zip_slip_and_odd_names_are_refused() {
        for bad in [
            "../evil.txt",
            "e1/../../evil.txt",
            "/etc/passwd",
            "C:/evil.txt",
            "e1\\runs.jsonl",
            "e1/runs/r1_a/con.txt",
            "..",
            "a//b",
            "nul.txt",
            "e1/runs.jsonl ",
        ] {
            assert!(check_name(bad).is_err(), "{bad} must be refused");
            let bytes = build(&[(bad, b"x".to_vec())]);
            let err = try_open(&bytes, &Limits::default())
                .err()
                .unwrap_or_else(|| panic!("{bad} was accepted"));
            assert!(
                err.contains("unsafe") || err.contains("not a file") || err.contains("not opened"),
                "{bad}: {err}"
            );
        }
        assert!(check_name("con .txt").is_err(), "con .txt must be refused");
        assert!(
            check_name("NUL   .json").is_err(),
            "NUL   .json must be refused"
        );
        assert!(check_name("blobs/r0001_abc.log").is_ok());
        // names that are fine as paths but not part of a workflow are refused too
        for odd in [
            "evil.exe",
            "e1/evil.dll",
            "specs/../x.nyx.json",
            "e1/runs/r1_a/x.exe",
            "workflow.json.bak",
            "analysis/run.bat",
        ] {
            assert!(!allowed(odd), "{odd}");
        }
        // case-insensitive duplicates would overwrite each other on Windows
        let bytes = build(&[("notes.md", b"a".to_vec()), ("NOTES.md", b"b".to_vec())]);
        assert!(try_open(&bytes, &Limits::default()).is_err());
    }

    #[test]
    fn size_ratio_and_count_caps_hold_and_corruption_is_detected() {
        let ws = tmp("caps");
        let d = workflow(&ws);
        let good = export_bytes(&d, &opt(ShareLevel::Recipe)).unwrap();
        assert!(try_open(&good, &Limits::default()).is_ok());
        assert!(try_open(
            &good,
            &Limits {
                max_entries: 3,
                ..Default::default()
            }
        )
        .unwrap_err()
        .contains("entries"));
        assert!(try_open(
            &good,
            &Limits {
                max_file: 10,
                ..Default::default()
            }
        )
        .unwrap_err()
        .contains("limit per file"));
        assert!(try_open(
            &good,
            &Limits {
                max_total: 100,
                ..Default::default()
            }
        )
        .unwrap_err()
        .contains("in all"));
        // a zip bomb: 8 MiB of zeros is a tiny file; the ratio cap refuses it
        let bomb = build(&[("notes.md", vec![0u8; 8 << 20])]);
        assert!(bomb.len() < 20_000);
        assert!(try_open(
            &bomb,
            &Limits {
                max_ratio: 100,
                ..Default::default()
            }
        )
        .unwrap_err()
        .contains("compressed more than"));
        // a changed byte inside a stored file is not an intact file
        let mut z = zip::ZipArchive::new(std::io::Cursor::new(good.clone())).unwrap();
        let mut entries: Vec<(String, Vec<u8>)> = (0..z.len())
            .map(|i| {
                let mut f = z.by_index(i).unwrap();
                let mut b = vec![];
                f.read_to_end(&mut b).unwrap();
                (f.name().unwrap().into_owned(), b)
            })
            .collect();
        for e in entries.iter_mut() {
            if e.0 == "notes.md" {
                e.1 = b"tampered".to_vec();
            }
        }
        let refs: Vec<(&str, Vec<u8>)> = entries
            .iter()
            .map(|(n, b)| (n.as_str(), b.clone()))
            .collect();
        let err = try_open(&build(&refs), &Limits::default()).unwrap_err();
        assert!(err.contains("checksum"), "{err}");
        // not a zip at all
        assert!(try_open(b"hello", &Limits::default()).is_err());
        // a file from a newer format
        let mut m: serde_json::Value =
            serde_json::from_slice(&entries.iter().find(|e| e.0 == MANIFEST).unwrap().1).unwrap();
        m["format"] = 99.into();
        let refs2: Vec<(&str, Vec<u8>)> = entries
            .iter()
            .map(|(n, b)| {
                (
                    n.as_str(),
                    if n == MANIFEST {
                        serde_json::to_vec(&m).unwrap()
                    } else {
                        b.clone()
                    },
                )
            })
            .collect();
        assert!(try_open(&build(&refs2), &Limits::default())
            .unwrap_err()
            .contains("newer nyx"));
        let _ = std::fs::remove_dir_all(&ws);
    }

    fn unpack_entries(bytes: &[u8]) -> Vec<(String, Vec<u8>)> {
        let mut z = zip::ZipArchive::new(std::io::Cursor::new(bytes)).unwrap();
        (0..z.len())
            .map(|i| {
                let mut f = z.by_index(i).unwrap();
                let mut b = vec![];
                f.read_to_end(&mut b).unwrap();
                (f.name().unwrap().into_owned(), b)
            })
            .collect()
    }

    fn patch_zip64_sizes(
        zip: &mut [u8],
        entry_name: &str,
        new_uncomp: Option<u64>,
        new_comp: Option<u64>,
        patch_lfh: bool,
        patch_cd: bool,
    ) {
        let name_bytes = entry_name.as_bytes();
        let mut pos = 0usize;
        while pos + 4 <= zip.len() {
            let sig = &zip[pos..pos + 4];
            if patch_lfh && sig == [0x50, 0x4b, 0x03, 0x04] && pos + 30 <= zip.len() {
                let fname_len = u16::from_le_bytes([zip[pos + 26], zip[pos + 27]]) as usize;
                let extra_len = u16::from_le_bytes([zip[pos + 28], zip[pos + 29]]) as usize;
                let name_start = pos + 30;
                let extra_start = name_start + fname_len;
                if extra_start + extra_len <= zip.len()
                    && &zip[name_start..extra_start] == name_bytes
                {
                    let mut cur = extra_start;
                    while cur + 4 <= extra_start + extra_len {
                        let tag = u16::from_le_bytes([zip[cur], zip[cur + 1]]);
                        let sz = u16::from_le_bytes([zip[cur + 2], zip[cur + 3]]) as usize;
                        if tag == 0x0001 && cur + 4 + 16 <= extra_start + extra_len {
                            if let Some(u) = new_uncomp {
                                zip[cur + 4..cur + 12].copy_from_slice(&u.to_le_bytes());
                            }
                            if let Some(c) = new_comp {
                                zip[cur + 12..cur + 20].copy_from_slice(&c.to_le_bytes());
                            }
                        }
                        cur += 4 + sz;
                    }
                }
            } else if patch_cd && sig == [0x50, 0x4b, 0x01, 0x02] && pos + 46 <= zip.len() {
                let fname_len = u16::from_le_bytes([zip[pos + 28], zip[pos + 29]]) as usize;
                let extra_len = u16::from_le_bytes([zip[pos + 30], zip[pos + 31]]) as usize;
                let name_start = pos + 46;
                let extra_start = name_start + fname_len;
                if extra_start + extra_len <= zip.len()
                    && &zip[name_start..extra_start] == name_bytes
                {
                    let mut cur = extra_start;
                    while cur + 4 <= extra_start + extra_len {
                        let tag = u16::from_le_bytes([zip[cur], zip[cur + 1]]);
                        let sz = u16::from_le_bytes([zip[cur + 2], zip[cur + 3]]) as usize;
                        if tag == 0x0001 && cur + 4 + 16 <= extra_start + extra_len {
                            if let Some(u) = new_uncomp {
                                zip[cur + 4..cur + 12].copy_from_slice(&u.to_le_bytes());
                            }
                            if let Some(c) = new_comp {
                                zip[cur + 12..cur + 20].copy_from_slice(&c.to_le_bytes());
                            }
                        }
                        cur += 4 + sz;
                    }
                }
            }
            pos += 1;
        }
    }

    fn patch_zip32_sizes(
        zip: &mut [u8],
        entry_name: &str,
        new_uncomp: Option<u32>,
        new_comp: Option<u32>,
        patch_lfh: bool,
        patch_cd: bool,
    ) {
        let name_bytes = entry_name.as_bytes();
        let mut pos = 0usize;
        while pos + 4 <= zip.len() {
            let sig = &zip[pos..pos + 4];
            if patch_lfh && sig == [0x50, 0x4b, 0x03, 0x04] && pos + 30 <= zip.len() {
                let fname_len = u16::from_le_bytes([zip[pos + 26], zip[pos + 27]]) as usize;
                let name_start = pos + 30;
                if name_start + fname_len <= zip.len()
                    && &zip[name_start..name_start + fname_len] == name_bytes
                {
                    if let Some(c) = new_comp {
                        zip[pos + 18..pos + 22].copy_from_slice(&c.to_le_bytes());
                    }
                    if let Some(u) = new_uncomp {
                        zip[pos + 22..pos + 26].copy_from_slice(&u.to_le_bytes());
                    }
                }
            } else if patch_cd && sig == [0x50, 0x4b, 0x01, 0x02] && pos + 46 <= zip.len() {
                let fname_len = u16::from_le_bytes([zip[pos + 28], zip[pos + 29]]) as usize;
                let name_start = pos + 46;
                if name_start + fname_len <= zip.len()
                    && &zip[name_start..name_start + fname_len] == name_bytes
                {
                    if let Some(c) = new_comp {
                        zip[pos + 20..pos + 24].copy_from_slice(&c.to_le_bytes());
                    }
                    if let Some(u) = new_uncomp {
                        zip[pos + 24..pos + 28].copy_from_slice(&u.to_le_bytes());
                    }
                }
            }
            pos += 1;
        }
    }

    #[test]
    fn duplicate_manifest_entries_and_amplification_are_rejected() {
        let ws = tmp("dup_manifest");
        let d = workflow(&ws);
        let good = export_bytes(&d, &opt(ShareLevel::Recipe)).unwrap();
        let entries = unpack_entries(&good);
        let base_manifest: ArchiveManifest =
            serde_json::from_slice(&entries.iter().find(|e| e.0 == MANIFEST).unwrap().1).unwrap();
        let target_fe = base_manifest
            .files
            .iter()
            .find(|f| f.path == "notes.md")
            .unwrap()
            .clone();

        // Exact duplicate amplification in manifest.files
        let mut exact_dup = base_manifest.clone();
        for _ in 0..16 {
            exact_dup.files.push(target_fe.clone());
        }
        let m_bytes = serde_json::to_vec(&exact_dup).unwrap();
        let refs: Vec<(&str, Vec<u8>)> = entries
            .iter()
            .map(|(n, b)| {
                (
                    n.as_str(),
                    if n == MANIFEST {
                        m_bytes.clone()
                    } else {
                        b.clone()
                    },
                )
            })
            .collect();
        let err = try_open(&build(&refs), &Limits::default()).unwrap_err();
        assert!(err.contains("twice") && err.contains("not opened"), "{err}");

        // Case-only duplicate in manifest.files (use allowed path with mixed case)
        let script_fe = base_manifest
            .files
            .iter()
            .find(|f| f.path == "analysis/dispersion.rhai")
            .unwrap()
            .clone();
        let mut ci_dup = base_manifest.clone();
        ci_dup.files.push(FileEntry {
            path: "analysis/DISPERSION.rhai".into(),
            ..script_fe
        });
        let m_ci_bytes = serde_json::to_vec(&ci_dup).unwrap();
        let refs_ci: Vec<(&str, Vec<u8>)> = entries
            .iter()
            .map(|(n, b)| {
                (
                    n.as_str(),
                    if n == MANIFEST {
                        m_ci_bytes.clone()
                    } else {
                        b.clone()
                    },
                )
            })
            .collect();
        let err_ci = try_open(&build(&refs_ci), &Limits::default()).unwrap_err();
        assert!(
            err_ci.contains("twice") && err_ci.contains("not opened"),
            "{err_ci}"
        );

        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn forged_compressed_size_headers_are_rejected() {
        let ws = tmp("forged_comp");
        let d = workflow(&ws);
        let good = export_bytes(&d, &opt(ShareLevel::Recipe)).unwrap();
        let entries = unpack_entries(&good);

        // 1. Ratio bypass attempt: 8 MiB bomb with ZIP64 compressed_size forged to large non-overflowing value (u64::MAX / 2) and u64::MAX
        let mut zw = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        let big_opt = zip::write::SimpleFileOptions::default()
            .compression_method(zip::CompressionMethod::Deflated)
            .large_file(true);
        zw.start_file("notes.md", big_opt).unwrap();
        zw.write_all(&vec![0u8; 8 << 20]).unwrap();
        let bomb_zip64_raw = zw.finish().unwrap().into_inner();

        let mut bomb_half_max = bomb_zip64_raw.clone();
        patch_zip64_sizes(
            &mut bomb_half_max,
            "notes.md",
            None,
            Some(u64::MAX / 2),
            true,
            true,
        );
        let err_bomb = try_open(
            &bomb_half_max,
            &Limits {
                max_ratio: 100,
                ..Default::default()
            },
        )
        .unwrap_err();
        assert!(err_bomb.contains("compressed more than"), "{err_bomb}");

        let mut bomb_u64_max = bomb_zip64_raw;
        patch_zip64_sizes(
            &mut bomb_u64_max,
            "notes.md",
            None,
            Some(u64::MAX),
            true,
            true,
        );
        assert!(try_open(
            &bomb_u64_max,
            &Limits {
                max_ratio: 100,
                ..Default::default()
            }
        )
        .is_err());

        // 2. Valid archive with ZIP64 compressed_size forged to u64::MAX and (u64::MAX / 2) on notes.md
        let mut zw_norm = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        for (n, b) in &entries {
            let opt = if n == "notes.md" {
                zip::write::SimpleFileOptions::default()
                    .compression_method(zip::CompressionMethod::Deflated)
                    .large_file(true)
            } else {
                zip::write::SimpleFileOptions::default()
                    .compression_method(zip::CompressionMethod::Deflated)
            };
            zw_norm.start_file(n, opt).unwrap();
            zw_norm.write_all(b).unwrap();
        }
        let norm_zip64 = zw_norm.finish().unwrap().into_inner();
        let mut forged_max = norm_zip64.clone();
        patch_zip64_sizes(
            &mut forged_max,
            "notes.md",
            None,
            Some(u64::MAX),
            true,
            true,
        );
        assert!(try_open(&forged_max, &Limits::default()).is_err());

        let mut forged_huge = norm_zip64;
        patch_zip64_sizes(
            &mut forged_huge,
            "notes.md",
            None,
            Some(u64::MAX / 2),
            true,
            true,
        );
        assert!(try_open(&forged_huge, &Limits::default()).is_err());

        // 3. Valid archive with compressed_size forged to 0 on non-empty notes.md
        let mut forged_zero = good.clone();
        patch_zip32_sizes(&mut forged_zero, "notes.md", None, Some(0), true, true);
        assert!(try_open(&forged_zero, &Limits::default()).is_err());

        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn small_header_zip_bomb_exceeding_max_file_is_caught_during_streaming() {
        let ws = tmp("small_hdr_bomb");
        let d = workflow(&ws);
        let good = export_bytes(&d, &opt(ShareLevel::Recipe)).unwrap();
        let mut entries = unpack_entries(&good);

        // Replace notes.md with 256 KiB of zeros, but forge both manifest size and ZIP uncompressed_size to 100 bytes.
        let bomb_payload = vec![0u8; 256 * 1024];
        for (n, b) in entries.iter_mut() {
            if n == "notes.md" {
                *b = bomb_payload.clone();
            }
        }
        let mut m: ArchiveManifest =
            serde_json::from_slice(&entries.iter().find(|e| e.0 == MANIFEST).unwrap().1).unwrap();
        for fe in &mut m.files {
            if fe.path == "notes.md" {
                fe.size = 100;
                fe.hash = hash_bytes(&bomb_payload[..100]);
            }
        }
        let m_bytes = serde_json::to_vec(&m).unwrap();
        for (n, b) in entries.iter_mut() {
            if n == MANIFEST {
                *b = m_bytes.clone();
            }
        }
        let refs: Vec<(&str, Vec<u8>)> = entries
            .iter()
            .map(|(n, b)| (n.as_str(), b.clone()))
            .collect();
        let mut zip_bytes = build(&refs);
        patch_zip32_sizes(&mut zip_bytes, "notes.md", Some(100), None, true, true);

        let tight = Limits {
            max_file: 64 * 1024,
            ..Default::default()
        };
        let nyx_path = ws.join("small_hdr_bomb.nyx");
        std::fs::write(&nyx_path, &zip_bytes).unwrap();
        let ins = inspect(&nyx_path, &tight);
        assert!(!ins.intact && !ins.problems.is_empty());
        assert!(try_open(&zip_bytes, &tight).is_err());

        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn disallowed_and_symlink_entries_inside_zip_are_refused() {
        let ws = tmp("disallowed_symlink");
        let d = workflow(&ws);
        let good = export_bytes(&d, &opt(ShareLevel::Recipe)).unwrap();
        let entries = unpack_entries(&good);
        let base_manifest: ArchiveManifest =
            serde_json::from_slice(&entries.iter().find(|e| e.0 == MANIFEST).unwrap().1).unwrap();

        // 1. Disallowed path even when listed in manifest with matching BLAKE3 hash
        let evil_bytes = b"MZ".to_vec();
        let mut m_evil = base_manifest.clone();
        m_evil.files.push(FileEntry {
            path: "evil.exe".into(),
            size: evil_bytes.len() as u64,
            hash: hash_bytes(&evil_bytes),
        });
        let m_evil_bytes = serde_json::to_vec(&m_evil).unwrap();
        let mut evil_entries: Vec<(String, Vec<u8>)> = entries
            .iter()
            .map(|(n, b)| {
                (
                    n.clone(),
                    if n == MANIFEST {
                        m_evil_bytes.clone()
                    } else {
                        b.clone()
                    },
                )
            })
            .collect();
        evil_entries.push(("evil.exe".into(), evil_bytes));
        let refs_evil: Vec<(&str, Vec<u8>)> = evil_entries
            .iter()
            .map(|(n, b)| (n.as_str(), b.clone()))
            .collect();
        let err_evil = try_open(&build(&refs_evil), &Limits::default()).unwrap_err();
        assert!(
            err_evil.contains("not a file a nyx workflow contains"),
            "{err_evil}"
        );

        // 2. Symlink entry inside ZIP even when listed in manifest with matching BLAKE3 hash
        let link_target = "/etc/passwd";
        let mut m_sym = base_manifest;
        for fe in &mut m_sym.files {
            if fe.path == "notes.md" {
                fe.size = link_target.len() as u64;
                fe.hash = hash_bytes(link_target.as_bytes());
            }
        }
        let m_sym_bytes = serde_json::to_vec(&m_sym).unwrap();
        let mut zw = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        let o = zip::write::SimpleFileOptions::default()
            .compression_method(zip::CompressionMethod::Deflated);
        for (n, b) in &entries {
            if n == "notes.md" {
                zw.add_symlink(
                    "notes.md",
                    link_target,
                    zip::write::SimpleFileOptions::default(),
                )
                .unwrap();
            } else if n == MANIFEST {
                zw.start_file(n, o).unwrap();
                zw.write_all(&m_sym_bytes).unwrap();
            } else {
                zw.start_file(n, o).unwrap();
                zw.write_all(b).unwrap();
            }
        }
        let sym_zip = zw.finish().unwrap().into_inner();
        let err_sym = try_open(&sym_zip, &Limits::default()).unwrap_err();
        assert!(err_sym.contains("link or encrypted"), "{err_sym}");

        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn streamed_export_file_matches_export_bytes_without_leftover_staging_files() {
        let ws = tmp("stream_exp");
        let d = workflow(&ws);
        let out_dir = ws.join("exports");
        let out_file = out_dir.join("out.nyx");
        let bytes = export_bytes(&d, &opt(ShareLevel::Results)).unwrap();
        let written = export_file(&d, &opt(ShareLevel::Results), &out_file).unwrap();
        assert_eq!(written, bytes.len() as u64);
        assert_eq!(std::fs::read(&out_file).unwrap(), bytes);
        let dir_entries: Vec<_> = std::fs::read_dir(&out_dir)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        assert_eq!(dir_entries, ["out.nyx"]);
        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn import_creates_exclusive_staging_dir_and_rejects_preexisting_dir() {
        let ws = tmp("imp_excl");
        let d = workflow(&ws);
        let file = ws.join("out.nyx");
        export_file(&d, &opt(ShareLevel::Recipe), &file).unwrap();

        let existing = ws.join("already_there");
        create_private_dir_exclusive(&existing).unwrap();
        let err = create_private_dir_exclusive(&existing).unwrap_err();
        assert_eq!(err.kind(), std::io::ErrorKind::AlreadyExists);

        #[cfg(unix)]
        {
            let link = ws.join("link_dir");
            std::os::unix::fs::symlink(&existing, &link).unwrap();
            let err_link = create_private_dir_exclusive(&link).unwrap_err();
            assert_eq!(err_link.kind(), std::io::ErrorKind::AlreadyExists);
        }

        let inbox = ws.join("inbox_new");
        let pre_stale = inbox.join(".import-stale");
        create_private_dir_all(&pre_stale).unwrap();
        let imported = import(&file, &inbox, &Limits::default()).unwrap();
        assert!(imported.root.is_dir());
        assert!(
            pre_stale.is_dir(),
            "pre-existing .import-stale must not be touched"
        );
        let import_dirs: Vec<_> = std::fs::read_dir(&inbox)
            .unwrap()
            .filter_map(|e| e.ok())
            .map(|e| e.file_name().to_string_lossy().into_owned())
            .filter(|n| n.starts_with(".import-") && n != ".import-stale")
            .collect();
        assert!(
            import_dirs.is_empty(),
            "leftover .import-<token> dirs: {import_dirs:?}"
        );

        let _ = std::fs::remove_dir_all(&ws);
    }

    #[cfg(unix)]
    #[test]
    fn archive_export_and_import_respect_private_and_setgid_modes() {
        use std::os::unix::fs::PermissionsExt;
        let _lock = crate::util::tests::perm_env_lock();
        let _env = crate::util::tests::EnvVarGuard::set("NYX_SHARED_GROUP", None);

        let base = std::env::temp_dir().join(format!("nyx-store-arch-modes-{}", random_token()));
        create_private_dir_all(&base).unwrap();

        let src_ws = base.join("src");
        let wf = workflow(&src_ws);
        let personal_nyx = base.join("personal_exports/out.nyx");
        export_file(&wf, &opt(ShareLevel::Recipe), &personal_nyx).unwrap();
        assert_eq!(
            std::fs::metadata(personal_nyx.parent().unwrap())
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o700
        );
        assert_eq!(
            std::fs::metadata(&personal_nyx)
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o600
        );

        let personal_inbox = base.join("personal_inbox");
        let imp_p = import(&personal_nyx, &personal_inbox, &Limits::default()).unwrap();
        assert_eq!(
            std::fs::metadata(&imp_p.root).unwrap().permissions().mode() & 0o7777,
            0o700
        );
        assert_eq!(
            std::fs::metadata(imp_p.manifest_path())
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o600
        );
        assert_eq!(
            std::fs::metadata(imp_p.root.join("notes.md"))
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o600
        );

        let shared_root = base.join("shared_root");
        std::fs::create_dir(&shared_root).unwrap();
        std::fs::set_permissions(&shared_root, std::fs::Permissions::from_mode(0o2770)).unwrap();

        let shared_nyx = shared_root.join("exports/out.nyx");
        export_file(&wf, &opt(ShareLevel::Recipe), &shared_nyx).unwrap();
        assert_eq!(
            std::fs::metadata(shared_nyx.parent().unwrap())
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o2770
        );
        assert_eq!(
            std::fs::metadata(&shared_nyx).unwrap().permissions().mode() & 0o7777,
            0o660
        );

        let shared_inbox = shared_root.join("inbox");
        let imp_s = import(&shared_nyx, &shared_inbox, &Limits::default()).unwrap();
        assert_eq!(
            std::fs::metadata(&imp_s.root).unwrap().permissions().mode() & 0o7777,
            0o2770
        );
        assert_eq!(
            std::fs::metadata(imp_s.manifest_path())
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o660
        );
        assert_eq!(
            std::fs::metadata(imp_s.root.join("notes.md"))
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o660
        );

        let _ = std::fs::remove_dir_all(&base);
    }
}

/// The scripts a share would carry (relative names under `analysis/`).
pub fn scripts_of(w: &WorkflowDir) -> Vec<String> {
    plan(w, ShareLevel::Recipe, None)
        .map(|p| {
            p.into_iter()
                .map(|(n, _)| n)
                .filter(|n| is_script(n))
                .collect()
        })
        .unwrap_or_default()
}

#[cfg(test)]
mod exclude_tests {
    use super::*;
    use crate::flow::tests::{spec_json, tmp};

    #[test]
    fn a_script_can_be_left_out() {
        let ws = tmp("excl");
        let d = WorkflowDir::create(&ws, "x", "gui", &spec_json(5e-7, 4)).unwrap();
        std::fs::create_dir_all(d.root.join("analysis")).unwrap();
        std::fs::write(d.root.join("analysis/a.py"), "print(1)").unwrap();
        assert_eq!(scripts_of(&d), ["analysis/a.py"]);
        let ex = vec!["analysis/a.py".to_string()];
        let b = export_bytes(
            &d,
            &ExportOptions {
                level: ShareLevel::Recipe,
                only: None,
                strip_paths: true,
                exclude: &ex,
            },
        )
        .unwrap();
        let mut z = zip::ZipArchive::new(std::io::Cursor::new(b)).unwrap();
        assert!((0..z.len()).all(|i| !z
            .by_index(i)
            .unwrap()
            .name()
            .unwrap()
            .starts_with("analysis/")));
        let _ = std::fs::remove_dir_all(&ws);
    }
}
