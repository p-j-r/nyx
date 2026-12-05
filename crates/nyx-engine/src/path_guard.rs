// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The path guard (productivity plan S4, ADR [89]): a front-end that runs text it did not write (a script) asks the engine to keep every file
//! and folder argument of a command inside one or more allowed folders. The guard is in the engine, not in the script host, so no language and
//! no front-end has to get it right: `Engine::set_path_root` / `Engine::set_path_roots` turns it on and `Engine::call` then rewrites each path
//! argument to an absolute path inside an allowed root, or refuses the command. A relative path is taken from the first root, not from the
//! program's working directory.
//!
//! What it stops: `..` out of the root, an absolute path elsewhere, control characters, Windows reserved device stems, trailing dots/spaces,
//! NTFS alternate data streams (`:`), and any symbolic link or reparse point inside the root (including dangling leaf symlinks).

use nyx_physics::Error;
use serde_json::{Map, Value};
use std::ffi::OsString;
use std::path::{Component, Path, PathBuf};

/// The names of the arguments that hold a file or a folder, in every command of the catalog. `tests/path_guard.rs` fails when a command takes
/// a path-like argument that is not named here, so a new command cannot slip past the guard.
pub const PATH_ARGS: &[&str] = &["path", "folder", "workspace", "checkpoint_path"];

const WINDOWS_RESERVED_NAMES: &[&str] = &[
    "con", "prn", "aux", "nul", "com1", "com2", "com3", "com4", "com5", "com6", "com7", "com8", "com9", "lpt1", "lpt2",
    "lpt3", "lpt4", "lpt5", "lpt6", "lpt7", "lpt8", "lpt9",
];

/// Returns `true` when `meta` (from `std::fs::symlink_metadata`) denotes a symlink or Windows reparse point.
pub fn is_reparse_or_symlink(meta: &std::fs::Metadata) -> bool {
    if meta.file_type().is_symlink() {
        return true;
    }
    #[cfg(windows)]
    {
        use std::os::windows::fs::MetadataExt;
        const FILE_ATTRIBUTE_REPARSE_POINT: u32 = 0x0400;
        if (meta.file_attributes() & FILE_ATTRIBUTE_REPARSE_POINT) != 0 {
            return true;
        }
    }
    false
}

/// Validates a single `Normal` filename/directory component against control chars, Windows device names, trailing dots/spaces, and colons.
fn validate_component(component: &std::ffi::OsStr) -> Result<(), String> {
    let s = component.to_str().ok_or_else(|| "path component is not valid UTF-8".to_string())?;
    if s.is_empty() || s == "." || s == ".." {
        return Err(format!("invalid path component '{s}'"));
    }
    if s.bytes().any(|b| b.is_ascii_control()) {
        return Err("path component contains an ASCII control character".into());
    }
    if s.contains(['/', '\\', ':', '\0']) {
        return Err(format!("path component '{s}' contains a forbidden separator, ':', or NUL"));
    }
    if s.ends_with('.') || s.ends_with(' ') {
        return Err(format!("path component '{s}' ends with a trailing '.' or space"));
    }
    let stem = s.split('.').next().unwrap_or("").trim_end_matches(' ');
    if WINDOWS_RESERVED_NAMES.contains(&stem.to_ascii_lowercase().as_str()) {
        return Err(format!("'{s}' uses a reserved Windows device name"));
    }
    Ok(())
}

/// A root made absolute, as the guard keeps it.
pub(crate) fn absolute_root(root: &Path) -> Result<PathBuf, String> {
    let abs = std::path::absolute(root).map_err(|e| format!("{}: {e}", root.display()))?;
    if !abs.is_dir() {
        return Err(format!("{} is not a folder", abs.display()));
    }
    Ok(abs)
}

#[cfg(windows)]
fn prefix_is_unc(prefix: std::path::Prefix<'_>) -> bool {
    matches!(prefix, std::path::Prefix::UNC(..) | std::path::Prefix::VerbatimUNC(..))
}

#[cfg(windows)]
fn check_windows_prefix_and_root(wanted: &Path, real_root: &Path, requested: &str) -> Result<(), String> {
    use std::path::Prefix;
    let mut comps = wanted.components();
    match comps.next() {
        Some(Component::Prefix(p)) => {
            match p.kind() {
                Prefix::Disk(_) | Prefix::VerbatimDisk(_) => {}
                Prefix::UNC(..) | Prefix::VerbatimUNC(..) => {
                    let root_is_unc = matches!(
                        real_root.components().next(),
                        Some(Component::Prefix(rp)) if prefix_is_unc(rp.kind())
                    );
                    if !root_is_unc {
                        return Err(format!("{requested} is outside the folder scripts may use"));
                    }
                }
                Prefix::DeviceNS(_) | Prefix::Verbatim(_) => {
                    return Err(format!("{requested} uses a disallowed Windows device or verbatim prefix"));
                }
            }
            if !matches!(comps.next(), Some(Component::RootDir)) {
                return Err(format!("{requested} is a drive-relative Windows path"));
            }
        }
        Some(Component::RootDir) => {
            return Err(format!("{requested} is a drive-relative root path"));
        }
        _ => {}
    }
    Ok(())
}

/// `requested` as an absolute path inside `root`, or the reason it is not allowed.
pub fn confine(root: &Path, requested: &str) -> Result<PathBuf, String> {
    if requested.is_empty() || requested.contains('\0') {
        return Err("the path is empty or holds a NUL character".into());
    }
    if requested.bytes().any(|b| b.is_ascii_control()) {
        return Err("the path contains an ASCII control character".into());
    }
    let real_root = root.canonicalize().map_err(|e| format!("{}: {e}", root.display()))?;
    let wanted = Path::new(requested);

    #[cfg(windows)]
    check_windows_prefix_and_root(wanted, &real_root, requested)?;

    let rel_parts: Vec<OsString> = if wanted.is_absolute() {
        let mut anchor = PathBuf::new();
        let mut abs_parts: Vec<OsString> = Vec::new();
        for c in wanted.components() {
            match c {
                Component::Prefix(_) | Component::RootDir => anchor.push(c.as_os_str()),
                Component::CurDir => {}
                Component::ParentDir => {
                    if abs_parts.pop().is_none() {
                        return Err(format!("{requested} goes above the root"));
                    }
                }
                Component::Normal(n) => {
                    validate_component(n)?;
                    abs_parts.push(n.to_os_string());
                }
            }
        }
        let mut matched_idx = None;
        let mut anc = anchor;
        if anc.canonicalize().ok().as_ref() == Some(&real_root) {
            matched_idx = Some(0);
        } else {
            for (i, part) in abs_parts.iter().enumerate() {
                anc.push(part);
                match anc.canonicalize() {
                    Ok(canon) if canon == real_root => {
                        matched_idx = Some(i + 1);
                        break;
                    }
                    Ok(_) => {}
                    Err(_) => break,
                }
            }
        }
        let Some(idx) = matched_idx else {
            return Err(format!("{requested} is outside the folder scripts may use ({})", root.display()));
        };
        abs_parts.split_off(idx)
    } else {
        let mut parts: Vec<OsString> = Vec::new();
        for c in wanted.components() {
            match c {
                Component::CurDir => {}
                Component::ParentDir => {
                    if parts.pop().is_none() {
                        return Err(format!("{requested} goes above the root"));
                    }
                }
                Component::Normal(n) => {
                    validate_component(n)?;
                    parts.push(n.to_os_string());
                }
                Component::Prefix(_) | Component::RootDir => {
                    return Err(format!("{requested} is not a clean relative path"));
                }
            }
        }
        parts
    };

    // Walk relative components under `real_root` with `lstat` (`symlink_metadata`) so symlinks/junctions
    // (including dangling leaf symlinks) are rejected before touching targets.
    let mut cur = real_root.clone();
    let mut deepest_existing = real_root.clone();
    let mut not_found_idx = rel_parts.len();
    let mut hit_not_found = false;

    for (idx, part) in rel_parts.iter().enumerate() {
        cur.push(part);
        if hit_not_found {
            continue;
        }
        match std::fs::symlink_metadata(&cur) {
            Ok(meta) => {
                if is_reparse_or_symlink(&meta) {
                    return Err(format!("{requested} traverses a link inside the folder scripts may use"));
                }
                deepest_existing = cur.clone();
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                hit_not_found = true;
                not_found_idx = idx;
            }
            Err(e) => {
                return Err(format!("{}: {e}", cur.display()));
            }
        }
    }

    let real_deepest = deepest_existing.canonicalize().map_err(|e| format!("{}: {e}", deepest_existing.display()))?;
    let inside_existing = real_deepest
        .strip_prefix(&real_root)
        .map_err(|_| format!("{requested} is outside the folder scripts may use ({})", root.display()))?;
    let mut resolved =
        if inside_existing.as_os_str().is_empty() { root.to_path_buf() } else { root.join(inside_existing) };
    for part in &rel_parts[not_found_idx..] {
        resolved.push(part);
    }
    Ok(resolved)
}

/// Confines `requested` inside ANY root in `roots` (requires `!roots.is_empty()`).
pub(crate) fn confine_any(roots: &[PathBuf], requested: &str) -> Result<PathBuf, String> {
    let mut first_err: Option<String> = None;
    for root in roots {
        match confine(root, requested) {
            Ok(p) => return Ok(p),
            Err(e) => {
                if first_err.is_none() {
                    first_err = Some(e);
                }
            }
        }
    }
    Err(first_err.unwrap_or_else(|| "no path_roots configured".into()))
}

/// Checks one path-like argument against `roots` when non-empty, returning the confined path (or `requested` unchanged when empty).
pub(crate) fn check_path(roots: &[PathBuf], command: &str, key: &str, requested: &str) -> Result<PathBuf, Error> {
    if roots.is_empty() {
        Ok(PathBuf::from(requested))
    } else {
        confine_any(roots, requested).map_err(|why| Error::invalid(format!("{command}: `{key}`: {why}")))
    }
}

/// Rewrites the path arguments of one command call against `roots` (including nested `edits`, `post_analyses`, `series`, and `sampling.parameters` objects),
/// or refuses it.
pub(crate) fn confine_args(roots: &[PathBuf], command: &str, args: &mut Map<String, Value>) -> Result<(), Error> {
    if roots.is_empty() {
        return Ok(());
    }
    confine_map_paths(roots, command, args)?;
    for nested_key in ["edits", "post_analyses", "series"] {
        if let Some(v) = args.get_mut(nested_key) {
            confine_nested_paths(roots, command, v)?;
        }
    }
    if let Some(Value::Object(sampling)) = args.get_mut("sampling") {
        if let Some(params) = sampling.get_mut("parameters") {
            confine_nested_paths(roots, command, params)?;
        }
    }
    Ok(())
}

fn confine_map_paths(roots: &[PathBuf], command: &str, map: &mut Map<String, Value>) -> Result<(), Error> {
    for key in PATH_ARGS {
        if let Some(Value::String(s)) = map.get(*key) {
            let p = check_path(roots, command, key, s)?;
            map.insert((*key).to_string(), Value::String(p.to_string_lossy().into_owned()));
        }
    }
    Ok(())
}

fn confine_nested_paths(roots: &[PathBuf], command: &str, val: &mut Value) -> Result<(), Error> {
    match val {
        Value::Array(items) => {
            for item in items {
                confine_nested_paths(roots, command, item)?;
            }
        }
        Value::Object(map) => {
            confine_map_paths(roots, command, map)?;
            for sub in ["args", "edits"] {
                if let Some(v) = map.get_mut(sub) {
                    confine_nested_paths(roots, command, v)?;
                }
            }
        }
        _ => {}
    }
    Ok(())
}

/// Returns the effective user ID of the current process on Unix.
#[cfg(unix)]
pub fn current_euid() -> u32 {
    extern "C" {
        fn geteuid() -> u32;
    }
    // SAFETY: POSIX `geteuid()` takes no arguments and always succeeds.
    unsafe { geteuid() }
}

/// Hardens the Windows DLL search path so DLLs are loaded only from the application directory and System32,
/// never from the current working directory. No-op on non-Windows platforms.
pub fn harden_process_dll_search() {
    #[cfg(windows)]
    {
        #[link(name = "kernel32")]
        extern "system" {
            fn SetDefaultDllDirectories(directory_flags: u32) -> i32;
            fn SetDllDirectoryW(path_name: *const u16) -> i32;
        }
        // LOAD_LIBRARY_SEARCH_APPLICATION_DIR (0x0200) | LOAD_LIBRARY_SEARCH_SYSTEM32 (0x0800)
        const SEARCH_FLAGS: u32 = 0x0000_0800 | 0x0000_0200;
        const EMPTY_WIDE: [u16; 1] = [0];
        // SAFETY: Process-wide Win32 DLL search-order restriction with static flags and empty UTF-16 string.
        unsafe {
            let _ = SetDefaultDllDirectories(SEARCH_FLAGS);
            let _ = SetDllDirectoryW(EMPTY_WIDE.as_ptr());
        }
    }
}

/// Fills `out` with cryptographically strong random bytes from the OS CSPRNG (with a BLAKE3 mixer fallback).
pub fn csprng_bytes(out: &mut [u8]) {
    if out.is_empty() {
        return;
    }
    #[cfg(unix)]
    {
        use std::io::Read;
        if let Ok(mut f) = std::fs::File::open("/dev/urandom") {
            if f.read_exact(out).is_ok() {
                return;
            }
        }
    }
    #[cfg(windows)]
    {
        #[link(name = "bcrypt")]
        extern "system" {
            fn BCryptGenRandom(algorithm: *mut std::ffi::c_void, buffer: *mut u8, buffer_len: u32, flags: u32) -> i32;
        }
        const BCRYPT_USE_SYSTEM_PREFERRED_RNG: u32 = 0x0000_0002;
        if let Ok(len) = u32::try_from(out.len()) {
            // SAFETY: Valid mutable buffer of `len` bytes and null algorithm handle with system preferred RNG flag.
            let status = unsafe {
                BCryptGenRandom(std::ptr::null_mut(), out.as_mut_ptr(), len, BCRYPT_USE_SYSTEM_PREFERRED_RNG)
            };
            if status == 0 {
                return;
            }
        }
    }
    static FALLBACK_SEQ: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    let pid = std::process::id();
    let seq = FALLBACK_SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let nanos = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_nanos()).unwrap_or(0);
    let stack_addr = out.as_ptr() as usize;
    let mut state = format!("{pid}:{seq}:{nanos}:{stack_addr}");
    let mut pos = 0usize;
    while pos < out.len() {
        let digest = nyx_store::util::hash_bytes(state.as_bytes());
        let hex = digest.strip_prefix("b3:").unwrap_or(&digest);
        let (chunks, _) = hex.as_bytes().as_chunks::<2>();
        for chunk in chunks {
            if pos >= out.len() {
                break;
            }
            if let Ok(s) = std::str::from_utf8(chunk) {
                if let Ok(b) = u8::from_str_radix(s, 16) {
                    out[pos] = b;
                    pos += 1;
                }
            }
        }
        state = digest;
    }
}

/// Returns `n_bytes` of OS CSPRNG output formatted as lowercase hexadecimal (`2 * n_bytes` ASCII chars).
pub fn random_hex_token(n_bytes: usize) -> String {
    let mut buf = vec![0u8; n_bytes];
    csprng_bytes(&mut buf);
    let mut out = String::with_capacity(n_bytes * 2);
    for b in buf {
        out.push(char::from(b"0123456789abcdef"[(b >> 4) as usize]));
        out.push(char::from(b"0123456789abcdef"[(b & 0x0f) as usize]));
    }
    out
}

/// Ensures a single directory `path` (whose parent already exists) is a real, non-symlink directory with private permissions (`unix_mode` on Unix).
/// Never uses `create_dir_all`.
pub fn ensure_private_dir(path: &Path, unix_mode: u32) -> std::io::Result<()> {
    let mut builder = std::fs::DirBuilder::new();
    builder.recursive(false);
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(unix_mode);
    }
    #[cfg(not(unix))]
    let _ = unix_mode;

    match builder.create(path) {
        Ok(()) => {
            let meta = std::fs::symlink_metadata(path)?;
            if is_reparse_or_symlink(&meta) || !meta.is_dir() {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidInput,
                    format!("{} is not a regular directory", path.display()),
                ));
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::{MetadataExt, PermissionsExt};
                if meta.uid() != current_euid() {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::PermissionDenied,
                        format!("{} is not owned by the current user", path.display()),
                    ));
                }
                if (meta.mode() & 0o7777) != unix_mode {
                    std::fs::set_permissions(path, std::fs::Permissions::from_mode(unix_mode))?;
                }
            }
            Ok(())
        }
        Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
            let meta = std::fs::symlink_metadata(path)?;
            if is_reparse_or_symlink(&meta) || !meta.is_dir() {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::PermissionDenied,
                    format!("refusing link or non-directory at {}", path.display()),
                ));
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::{MetadataExt, PermissionsExt};
                if meta.uid() != current_euid() {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::PermissionDenied,
                        format!("{} is owned by another user", path.display()),
                    ));
                }
                if (meta.mode() & 0o7777) != unix_mode {
                    std::fs::set_permissions(path, std::fs::Permissions::from_mode(unix_mode))?;
                }
            }
            Ok(())
        }
        Err(e) => Err(e),
    }
}

/// Ensures `anchor/<segments...>` exists step-by-step with private `unix_mode` on newly created segments and the final directory,
/// rejecting any symlink along the suffix without calling `create_dir_all`.
pub fn ensure_private_subpath(anchor: &Path, segments: &[&str], unix_mode: u32) -> std::io::Result<PathBuf> {
    let anchor_meta = std::fs::metadata(anchor)?;
    if !anchor_meta.is_dir() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::NotFound,
            format!("{} is not a directory", anchor.display()),
        ));
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if anchor_meta.uid() != current_euid() {
            return Err(std::io::Error::new(
                std::io::ErrorKind::PermissionDenied,
                format!("{} is not owned by the current user", anchor.display()),
            ));
        }
    }
    let mut cur = anchor.to_path_buf();
    for (idx, seg) in segments.iter().enumerate() {
        cur.push(seg);
        let is_leaf = idx + 1 == segments.len();
        if !is_leaf {
            if let Ok(meta) = std::fs::symlink_metadata(&cur) {
                if is_reparse_or_symlink(&meta) || !meta.is_dir() {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::PermissionDenied,
                        format!("refusing link or non-directory at {}", cur.display()),
                    ));
                }
                #[cfg(unix)]
                {
                    use std::os::unix::fs::MetadataExt;
                    if meta.uid() != current_euid() {
                        return Err(std::io::Error::new(
                            std::io::ErrorKind::PermissionDenied,
                            format!("{} is owned by another user", cur.display()),
                        ));
                    }
                }
                continue;
            }
        }
        ensure_private_dir(&cur, unix_mode)?;
    }
    Ok(cur)
}

fn try_env_runtime_dir(val: Option<&std::ffi::OsStr>, segments: &[&str]) -> Option<PathBuf> {
    let val = val?;
    if val.is_empty() {
        return None;
    }
    let anchor = PathBuf::from(val);
    if !anchor.is_absolute() {
        return None;
    }
    let sym = std::fs::symlink_metadata(&anchor).ok()?;
    if is_reparse_or_symlink(&sym) || !sym.is_dir() {
        return None;
    }
    ensure_private_subpath(&anchor, segments, 0o700).ok()
}

fn private_runtime_base_with(
    xdg: Option<&std::ffi::OsStr>,
    home: Option<&std::ffi::OsStr>,
    local_app_data: Option<&std::ffi::OsStr>,
    user_profile: Option<&std::ffi::OsStr>,
) -> std::io::Result<PathBuf> {
    if let Some(dir) = try_env_runtime_dir(xdg, &["nyx"]) {
        return Ok(dir);
    }
    if let Some(dir) = try_env_runtime_dir(home, &[".cache", "nyx", "run"]) {
        return Ok(dir);
    }
    #[cfg(windows)]
    {
        if let Some(dir) = try_env_runtime_dir(local_app_data, &["nyx", "run"]) {
            return Ok(dir);
        }
        if let Some(dir) = try_env_runtime_dir(user_profile, &[".cache", "nyx", "run"]) {
            return Ok(dir);
        }
        let base = std::env::temp_dir().join("nyx-run");
        ensure_private_dir(&base, 0o700)?;
        Ok(base)
    }
    #[cfg(unix)]
    {
        let _ = (local_app_data, user_profile);
        let uid = current_euid();
        let tmp_root = Path::new("/tmp");
        let primary = tmp_root.join(format!("nyx-u{uid}"));
        if ensure_private_dir(&primary, 0o700).is_ok() {
            return Ok(primary);
        }
        // If `/tmp/nyx-u<uid>` was pre-created by another user or planted as a symlink, fall back to a fresh CSPRNG-named `0o700` dir.
        for _ in 0..16 {
            let cand = tmp_root.join(format!("nyx-u{uid}-{}", random_hex_token(8)));
            if ensure_private_dir(&cand, 0o700).is_ok() {
                return Ok(cand);
            }
        }
        Err(std::io::Error::new(
            std::io::ErrorKind::PermissionDenied,
            "could not create a verified 0o700 runtime directory",
        ))
    }
    #[cfg(all(not(unix), not(windows)))]
    {
        let _ = (local_app_data, user_profile);
        let base = std::env::temp_dir().join("nyx-run");
        ensure_private_dir(&base, 0o700)?;
        Ok(base)
    }
}

/// Returns a private per-user runtime base directory (`0o700` on Unix):
/// prefers `$XDG_RUNTIME_DIR/nyx`, else `$HOME/.cache/nyx/run` (or `%LOCALAPPDATA%\nyx\run` / `%USERPROFILE%\.cache\nyx\run` on Windows),
/// else a UID-verified `0o700` directory `/tmp/nyx-u<uid>` on Unix (or `%TEMP%\nyx-run` on Windows). Never calls `create_dir_all` on `/tmp`.
pub fn private_runtime_base() -> std::io::Result<PathBuf> {
    private_runtime_base_with(
        std::env::var_os("XDG_RUNTIME_DIR").as_deref(),
        std::env::var_os("HOME").as_deref(),
        std::env::var_os("LOCALAPPDATA").as_deref(),
        std::env::var_os("USERPROFILE").as_deref(),
    )
}

fn create_unique_private_dir_in(base: &Path, prefix: &str) -> std::io::Result<PathBuf> {
    let pid = std::process::id();
    for _ in 0..64 {
        let tok = random_hex_token(16);
        let dir = base.join(format!("{prefix}-{pid}-{tok}"));
        let mut builder = std::fs::DirBuilder::new();
        builder.recursive(false);
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        match builder.create(&dir) {
            Ok(()) => {
                let meta = std::fs::symlink_metadata(&dir)?;
                if is_reparse_or_symlink(&meta) || !meta.is_dir() {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::InvalidInput,
                        format!("{} is not a regular directory", dir.display()),
                    ));
                }
                #[cfg(unix)]
                {
                    use std::os::unix::fs::{MetadataExt, PermissionsExt};
                    if meta.uid() != current_euid() {
                        return Err(std::io::Error::new(
                            std::io::ErrorKind::PermissionDenied,
                            format!("{} is owned by another user", dir.display()),
                        ));
                    }
                    if (meta.mode() & 0o7777) != 0o700 {
                        std::fs::set_permissions(&dir, std::fs::Permissions::from_mode(0o700))?;
                    }
                }
                return Ok(dir);
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e),
        }
    }
    Err(std::io::Error::new(std::io::ErrorKind::AlreadyExists, "could not allocate unique private directory"))
}

/// Creates a fresh CSPRNG-suffixed private directory (`0o700` on Unix) under `parent` (for example `<workspace>/.tmp-jobs`),
/// checking that `parent`'s own parent is an existing non-symlink directory before creating `parent` if needed.
pub fn create_private_temp_dir_in(parent: &Path, prefix: &str) -> std::io::Result<PathBuf> {
    if let Some(grandparent) = parent.parent() {
        if !grandparent.as_os_str().is_empty() {
            let meta = std::fs::symlink_metadata(grandparent)?;
            if is_reparse_or_symlink(&meta) || !meta.is_dir() {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::PermissionDenied,
                    format!("refusing link or non-directory at {}", grandparent.display()),
                ));
            }
        }
    }
    ensure_private_dir(parent, 0o700)?;
    create_unique_private_dir_in(parent, prefix)
}

/// Creates a fresh CSPRNG-suffixed private directory (`0o700` on Unix) under [`private_runtime_base`] without `create_dir_all`.
pub fn create_private_temp_dir(prefix: &str) -> std::io::Result<PathBuf> {
    let base = private_runtime_base()?;
    create_unique_private_dir_in(&base, prefix)
}

/// Exclusively creates a new regular file at `path` (`create_new(true)`) with `unix_mode` enforced on Unix.
pub fn create_private_file_with_mode(path: &Path, unix_mode: u32) -> std::io::Result<std::fs::File> {
    let mut opts = std::fs::OpenOptions::new();
    opts.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        opts.mode(unix_mode);
    }
    #[cfg(not(unix))]
    let _ = unix_mode;

    let file = opts.open(path)?;
    #[cfg(unix)]
    {
        use std::os::unix::fs::{MetadataExt, PermissionsExt};
        let meta = file.metadata()?;
        if (meta.mode() & 0o7777) != unix_mode {
            file.set_permissions(std::fs::Permissions::from_mode(unix_mode))?;
        }
    }
    Ok(file)
}

/// Exclusively creates and writes `bytes` to `path` (`create_new(true)`) with `unix_mode` enforced on Unix.
pub fn write_private_file_with_mode(path: &Path, bytes: &[u8], unix_mode: u32) -> std::io::Result<()> {
    use std::io::Write;
    let mut file = create_private_file_with_mode(path, unix_mode)?;
    file.write_all(bytes)?;
    file.flush()?;
    Ok(())
}

/// Exclusively creates and writes `bytes` to `path` (`create_new(true)`) with `0o600` on Unix.
pub fn write_private_file(path: &Path, bytes: &[u8]) -> std::io::Result<()> {
    write_private_file_with_mode(path, bytes, 0o600)
}

/// Reads a regular file after verifying it is not a symlink/reparse point and (on Unix) is owned by `current_euid()`.
pub fn read_verified_private_file(path: &Path, max_bytes: u64) -> std::io::Result<Vec<u8>> {
    use std::io::Read;
    let lmeta = std::fs::symlink_metadata(path)?;
    if is_reparse_or_symlink(&lmeta) || !lmeta.is_file() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::PermissionDenied,
            format!("refusing symlink or non-regular file {}", path.display()),
        ));
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if lmeta.uid() != current_euid() {
            return Err(std::io::Error::new(
                std::io::ErrorKind::PermissionDenied,
                format!("{} is owned by another user", path.display()),
            ));
        }
    }
    if lmeta.len() > max_bytes {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!("{} exceeds maximum allowed size", path.display()),
        ));
    }
    let file = std::fs::File::open(path)?;
    let fmeta = file.metadata()?;
    if !fmeta.is_file() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::PermissionDenied,
            format!("{} changed type on open", path.display()),
        ));
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if fmeta.uid() != current_euid() || fmeta.dev() != lmeta.dev() || fmeta.ino() != lmeta.ino() {
            return Err(std::io::Error::new(
                std::io::ErrorKind::PermissionDenied,
                format!("{} changed identity on open", path.display()),
            ));
        }
    }
    let mut buf = Vec::with_capacity((lmeta.len().min(max_bytes)) as usize);
    file.take(max_bytes.saturating_add(1)).read_to_end(&mut buf)?;
    if buf.len() as u64 > max_bytes {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!("{} exceeds maximum allowed size", path.display()),
        ));
    }
    Ok(buf)
}

/// Removes a temporary file on drop unless disarmed after rename.
pub(crate) struct TempFileGuard(Option<PathBuf>);

impl TempFileGuard {
    pub fn new(path: PathBuf) -> Self {
        Self(Some(path))
    }

    pub fn path(&self) -> &Path {
        self.0.as_deref().unwrap_or_else(|| Path::new(""))
    }

    pub fn disarm(&mut self) {
        self.0 = None;
    }
}

impl Drop for TempFileGuard {
    fn drop(&mut self) {
        if let Some(p) = self.0.take() {
            let _ = std::fs::remove_file(p);
        }
    }
}

/// Creates a randomized exclusive sibling temp file next to `target` using `create_new(true)` and optional Unix permissions.
pub(crate) fn create_exclusive_temp_with_mode(
    target: &Path,
    unix_mode: Option<u32>,
) -> std::io::Result<(PathBuf, std::fs::File)> {
    static TEMP_SEQ: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    if let Ok(meta) = std::fs::symlink_metadata(target) {
        if is_reparse_or_symlink(&meta) {
            return Err(std::io::Error::new(
                std::io::ErrorKind::PermissionDenied,
                format!("refusing to overwrite symbolic link {}", target.display()),
            ));
        }
    }
    let dir = target.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or_else(|| Path::new("."));
    let file_name = target.file_name().and_then(|n| n.to_str()).unwrap_or("tmp");
    let prefix: String = file_name
        .chars()
        .filter(|c| c.is_ascii_alphanumeric() || *c == '.' || *c == '_' || *c == '-')
        .take(48)
        .collect();
    let prefix = if prefix.is_empty() { "file" } else { prefix.as_str() };
    let pid = std::process::id();
    for _ in 0..64 {
        let seq = TEMP_SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let tok = random_hex_token(8);
        let cand = dir.join(format!(".{prefix}.{pid}.{seq}.{tok}.tmp"));
        let mut opts = std::fs::OpenOptions::new();
        opts.write(true).create_new(true);
        #[cfg(unix)]
        if let Some(mode) = unix_mode {
            use std::os::unix::fs::OpenOptionsExt;
            opts.mode(mode);
        }
        #[cfg(not(unix))]
        let _ = unix_mode;
        match opts.open(&cand) {
            Ok(file) => {
                #[cfg(unix)]
                if let Some(mode) = unix_mode {
                    use std::os::unix::fs::{MetadataExt, PermissionsExt};
                    let meta = file.metadata()?;
                    if (meta.mode() & 0o7777) != mode {
                        file.set_permissions(std::fs::Permissions::from_mode(mode))?;
                    }
                }
                return Ok((cand, file));
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e),
        }
    }
    Err(std::io::Error::new(std::io::ErrorKind::AlreadyExists, "could not allocate unique temporary file"))
}

/// Renames `tmp` over `target`, briefly retrying transient Windows sharing/permission locks.
pub(crate) fn rename_replace(tmp: &Path, target: &Path) -> std::io::Result<()> {
    for attempt in 0..=20 {
        match std::fs::rename(tmp, target) {
            Ok(()) => return Ok(()),
            Err(e)
                if attempt < 20
                    && (e.kind() == std::io::ErrorKind::PermissionDenied
                        || matches!(e.raw_os_error(), Some(5 | 32))) =>
            {
                std::thread::sleep(std::time::Duration::from_millis(10));
            }
            Err(e) => return Err(e),
        }
    }
    Err(std::io::Error::other("rename failed"))
}

/// Atomically writes `bytes` into `target` via a randomized `create_new(true)` sibling file + `rename` with optional Unix mode.
pub(crate) fn write_atomic_exclusive_with_mode(
    target: &Path,
    bytes: &[u8],
    unix_mode: Option<u32>,
) -> std::io::Result<()> {
    use std::io::Write;
    let (tmp, mut file) = create_exclusive_temp_with_mode(target, unix_mode)?;
    let mut guard = TempFileGuard::new(tmp);
    file.write_all(bytes)?;
    file.flush()?;
    drop(file);
    rename_replace(guard.path(), target)?;
    guard.disarm();
    Ok(())
}

/// Atomically writes `bytes` into `target` via a randomized `create_new(true)` sibling file + `rename`.
pub(crate) fn write_atomic_exclusive(target: &Path, bytes: &[u8]) -> std::io::Result<()> {
    write_atomic_exclusive_with_mode(target, bytes, None)
}

/// Atomically writes `bytes` into `target` via a randomized `create_new(true)` `0o600` sibling file + `rename`.
pub fn write_private_atomic(target: &Path, bytes: &[u8]) -> std::io::Result<()> {
    write_atomic_exclusive_with_mode(target, bytes, Some(0o600))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_root(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("nyx-path-guard-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(d.join("sub")).unwrap();
        d
    }

    #[test]
    fn a_relative_path_is_taken_from_the_root() {
        let root = temp_root("rel");
        let p = confine(&root, "model.nyx.json").unwrap();
        assert_eq!(p, root.join("model.nyx.json"));
        let p = confine(&root, "sub/../sub/out.h5").unwrap();
        assert_eq!(p, root.join("sub").join("out.h5"));
        let _ = std::fs::remove_dir_all(&root);
    }

    #[test]
    fn dot_dot_out_of_the_root_is_refused() {
        let root = temp_root("up");
        assert!(confine(&root, "../outside.json").is_err());
        assert!(confine(&root, "sub/../../outside.json").is_err());
        let _ = std::fs::remove_dir_all(&root);
    }

    #[test]
    fn an_absolute_path_is_allowed_only_inside_the_root() {
        let root = temp_root("abs");
        assert!(confine(&root, root.join("a.json").to_str().unwrap()).is_ok());
        let elsewhere = std::env::temp_dir().join("nyx-elsewhere.json");
        assert!(confine(&root, elsewhere.to_str().unwrap()).is_err());
        let _ = std::fs::remove_dir_all(&root);
    }

    #[test]
    fn a_sibling_folder_that_starts_with_the_same_name_is_outside() {
        let root = temp_root("sib");
        let sibling = PathBuf::from(format!("{}-evil", root.display()));
        std::fs::create_dir_all(&sibling).unwrap();
        assert!(confine(&root, sibling.join("x.json").to_str().unwrap()).is_err());
        let _ = std::fs::remove_dir_all(&root);
        let _ = std::fs::remove_dir_all(&sibling);
    }

    #[cfg(unix)]
    #[test]
    fn a_link_inside_the_root_that_points_out_is_refused() {
        let root = temp_root("link");
        let out = temp_root("link-target");
        std::os::unix::fs::symlink(&out, root.join("escape")).unwrap();
        assert!(confine(&root, "escape/secret.json").is_err());
        let _ = std::fs::remove_dir_all(&root);
        let _ = std::fs::remove_dir_all(&out);
    }

    #[cfg(windows)]
    #[test]
    fn a_junction_inside_the_root_that_points_out_is_refused() {
        // a directory junction needs no privilege on Windows: `mklink /J`
        let root = temp_root("junction");
        let out = temp_root("junction-target");
        let status = std::process::Command::new("cmd")
            .args(["/C", "mklink", "/J"])
            .arg(root.join("escape"))
            .arg(&out)
            .output()
            .unwrap();
        assert!(status.status.success(), "mklink failed: {}", String::from_utf8_lossy(&status.stdout));
        assert!(confine(&root, "escape/secret.json").is_err());
        let _ = std::fs::remove_dir_all(&root);
        let _ = std::fs::remove_dir_all(&out);
    }

    #[test]
    fn private_runtime_base_prefers_xdg_then_home_and_creates_exclusive_files() {
        let root = temp_root("runtime-base");
        let xdg = root.join("xdg");
        let home = root.join("home");
        std::fs::create_dir_all(&xdg).unwrap();
        std::fs::create_dir_all(&home).unwrap();

        let p_xdg = private_runtime_base_with(Some(xdg.as_os_str()), Some(home.as_os_str()), None, None).unwrap();
        assert_eq!(p_xdg, xdg.join("nyx"));
        assert!(p_xdg.is_dir());

        let p_home = private_runtime_base_with(None, Some(home.as_os_str()), None, None).unwrap();
        assert_eq!(p_home, home.join(".cache").join("nyx").join("run"));
        assert!(p_home.is_dir());

        let priv_dir = create_private_temp_dir("nyx-pg-test").unwrap();
        let priv_file = priv_dir.join("secret.txt");
        write_private_file(&priv_file, b"hello").unwrap();
        assert!(write_private_file(&priv_file, b"again").is_err(), "create_new must prevent overwrite");
        assert_eq!(read_verified_private_file(&priv_file, 1024).unwrap(), b"hello");
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            assert_eq!(std::fs::symlink_metadata(&p_xdg).unwrap().mode() & 0o777, 0o700);
            assert_eq!(std::fs::symlink_metadata(&p_home).unwrap().mode() & 0o777, 0o700);
            assert_eq!(std::fs::symlink_metadata(&priv_dir).unwrap().mode() & 0o777, 0o700);
            assert_eq!(std::fs::symlink_metadata(&priv_file).unwrap().mode() & 0o777, 0o600);
        }

        let _ = std::fs::remove_dir_all(&priv_dir);
        let _ = std::fs::remove_dir_all(&root);
    }
}
