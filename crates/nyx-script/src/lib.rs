// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Scripts as a front-end of the nyx engine (productivity plan S4, ADR [89]).
//!
//! A script is a text file in Python syntax (`*.nys`). Monty, a Python interpreter written in Rust, runs it in a *worker process*; each
//! `nyx.<command>(name=value, ...)` the script makes pauses it and is answered here by `Engine::call`, the same JSON the window and the MCP server
//! use. What a script prints or returns is all that goes back to the caller. The host gives the script no file, network, clock or random access
//! outside the engine commands, stops it when it computes too long, allocates too much or sends too many commands, and an engine path guard keeps
//! the file arguments of those commands inside one folder.
//!
//! * `kernel`: one Monty session that outlives a script (ADR 94): `run` a script on it, `wait` for one that is waiting for a job, `check` against
//!   its variables; a command that waits for a job is polled by the host so no call blocks for ever; `nyx.aio` futures; a dump replaces a dead worker
//! * `host`: `run` (execute one script against an engine) and `check` (parse and type-check it against the catalog without running anything),
//!   each on a kernel of its own
//! * `stubs`: the `nyx` module's type stub generated from `Engine::catalog()`: the static check and the file an editor reads
//! * `convert`: JSON to and from script values
//! * `highlight`: semantic `.nys` syntax highlighting and inline diagnostics over `ruff_python_parser` tokens and AST
//! * `trace`: a script function given as a formula is called once with a symbolic point and becomes formula text (N3, ADR 90); the prelude the
//!   worker is fed, its stub, and the static guard against a branch on a value of the point
//!
//! The worker program is `nyx-script-worker` (built from this package); it has to be found next to the running program, or named by the
//! environment variable `NYX_SCRIPT_WORKER`.

use std::path::PathBuf;
use std::sync::Arc;

pub mod convert;
pub mod highlight;
pub mod host;
pub mod kernel;
pub mod lint;
pub(crate) mod local_pool;
pub mod special;
pub mod stubs;
pub mod trace;

pub use kernel::RunError;

/// What the host allows a script to use. The defaults are strict; a run may raise them (S4 decision).
#[derive(Clone, Debug)]
pub struct Limits {
    /// seconds the script itself may compute in all, not counting the time the engine takes to answer its commands (a 40 s solve is not script time)
    pub seconds: f64,
    /// bytes of memory the worker process may use; past it the worker is stopped and the engine goes on
    pub memory_bytes: usize,
    /// nested function calls
    pub depth: usize,
    /// engine commands the script may send
    pub calls: usize,
    /// bytes a script may print
    pub output_bytes: usize,
}

impl Default for Limits {
    fn default() -> Limits {
        Limits {
            seconds: 30.0,
            memory_bytes: 256 << 20,
            depth: 100,
            calls: 20_000,
            output_bytes: 1 << 20,
        }
    }
}

/// Callback invoked synchronously with each print fragment during script execution.
pub type PrintCallback = Arc<dyn Fn(&str) + Send + Sync>;

/// How a script is run.
#[derive(Clone)]
pub struct Options {
    /// the folder the file and folder arguments of the script's commands must lie in (the engine's path guard); relative paths are taken from it
    pub root: PathBuf,
    /// the worker program; `None` looks for `nyx-script-worker` next to the running program
    pub worker: Option<PathBuf>,
    /// optional synchronous callback invoked with each print fragment during script execution
    pub on_print: Option<PrintCallback>,
}

impl std::fmt::Debug for Options {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Options")
            .field("root", &self.root)
            .field("worker", &self.worker)
            .field("on_print", &self.on_print.as_ref().map(|_| ".."))
            .finish()
    }
}

impl Options {
    pub fn new(root: impl Into<PathBuf>) -> Options {
        Options {
            root: root.into(),
            worker: None,
            on_print: None,
        }
    }
}

/// What a finished script gave back.
#[derive(Debug)]
pub struct Outcome {
    /// the script's value (its last expression), as JSON
    pub value: serde_json::Value,
    /// every line the script printed
    pub printed: Vec<String>,
    /// engine commands the script sent
    pub calls: u64,
    /// inline PNG images attached via the engine side-channel during this run
    pub images: Vec<nyx_engine::InlineImage>,
}

/// The script worker program: named by `NYX_SCRIPT_WORKER`, else `nyx-script-worker` next to the running program
/// (following symlinks via `canonicalize()` so installed `~/.local/bin/nyx` finds `Nyx.app/Contents/MacOS/nyx-script-worker`)
/// or in the folder above it (Cargo test binaries sit in `deps/`).
pub fn find_worker() -> Option<PathBuf> {
    if let Some(p) = std::env::var_os("NYX_SCRIPT_WORKER") {
        return Some(PathBuf::from(p));
    }
    let name = format!("nyx-script-worker{}", std::env::consts::EXE_SUFFIX);
    let exe = std::env::current_exe().ok()?;
    let mut dirs: Vec<PathBuf> = vec![];
    for cand in [Some(exe.clone()), exe.canonicalize().ok()] {
        if let Some(dir) = cand.as_deref().and_then(std::path::Path::parent) {
            for d in [Some(dir), dir.parent()].into_iter().flatten() {
                let p = d.to_path_buf();
                if !dirs.contains(&p) {
                    dirs.push(p);
                }
            }
        }
    }
    dirs.into_iter()
        .map(|d| d.join(&name))
        .find(|p| p.is_file())
}

/// The folder the MCP server keeps its workspace in by default: `Documents/nyx_runs/mcp` of the person, else `$XDG_RUNTIME_DIR/nyx_runs/mcp`,
/// or as a last resort a UID-isolated private folder under `temp_dir()`. Its `scripts` folder holds the saved scripts `script_run path=...`
/// runs, and the window's "Export as script" writes there, so an agent finds a script the person exported by its name (ADR 94).
pub fn mcp_dir() -> PathBuf {
    let home = std::env::var_os("USERPROFILE")
        .filter(|v| !v.is_empty())
        .or_else(|| std::env::var_os("HOME").filter(|v| !v.is_empty()))
        .map(PathBuf::from);
    if let Some(h) = home {
        return h.join("Documents").join("nyx_runs").join("mcp");
    }
    if let Some(rt) = std::env::var_os("XDG_RUNTIME_DIR")
        .filter(|v| !v.is_empty())
        .map(PathBuf::from)
    {
        #[cfg(unix)]
        let safe_rt = {
            use std::os::unix::fs::MetadataExt;
            extern "C" {
                fn geteuid() -> u32;
            }
            // SAFETY: geteuid takes no arguments and returns the calling process's effective UID.
            let euid = unsafe { geteuid() };
            match std::fs::symlink_metadata(&rt) {
                Ok(m) => !m.file_type().is_symlink() && m.is_dir() && m.uid() == euid,
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => true,
                Err(_) => false,
            }
        };
        #[cfg(not(unix))]
        let safe_rt = true;
        if safe_rt {
            return rt.join("nyx_runs").join("mcp");
        }
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::{DirBuilderExt, MetadataExt, PermissionsExt};
        extern "C" {
            fn geteuid() -> u32;
        }
        // SAFETY: geteuid takes no arguments and returns the calling process's effective UID.
        let uid = unsafe { geteuid() };
        let tmp = std::env::temp_dir();
        let primary = tmp.join(format!("nyx-u{uid}-runs"));
        let mut builder = std::fs::DirBuilder::new();
        builder.mode(0o700);
        let trusted_base = match builder.create(&primary) {
            Ok(()) => {
                let _ = std::fs::set_permissions(&primary, std::fs::Permissions::from_mode(0o700));
                Some(primary)
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                match std::fs::symlink_metadata(&primary) {
                    Ok(meta)
                        if !meta.file_type().is_symlink() && meta.is_dir() && meta.uid() == uid =>
                    {
                        let _ = std::fs::set_permissions(
                            &primary,
                            std::fs::Permissions::from_mode(0o700),
                        );
                        Some(primary)
                    }
                    _ => None,
                }
            }
            Err(_) => None,
        };
        if let Some(base) = trusted_base {
            return base.join("mcp");
        }
        let pid = std::process::id();
        for seq in 0u64..64 {
            let cand = tmp.join(format!("nyx-u{uid}-runs-{pid}-{seq}"));
            if builder.create(&cand).is_ok() {
                let _ = std::fs::set_permissions(&cand, std::fs::Permissions::from_mode(0o700));
                return cand.join("mcp");
            }
        }
        tmp.join(format!("nyx-u{uid}-runs-{pid}")).join("mcp")
    }
    #[cfg(not(unix))]
    {
        let user = std::env::var("USERNAME")
            .ok()
            .map(|s| {
                s.chars()
                    .filter(|c| c.is_ascii_alphanumeric() || *c == '-' || *c == '_')
                    .take(32)
                    .collect::<String>()
            })
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| format!("p{}", std::process::id()));
        let base = std::env::temp_dir().join(format!("nyx-u{user}-runs"));
        let _ = std::fs::create_dir(&base);
        base.join("mcp")
    }
}
