// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Path-safety guardrails, poison-prefix denylist, and BLAKE3-verified non-recursive uninstall removal.
//!
//! `std::fs::remove_dir_all` is deliberately banned on install roots so a corrupted manifest or hostile
//! `--prefix` can never wipe user home folders or `Documents/nyx` workspaces.

use crate::manifest::{file_abs_path, FileRole, InstallManifest, InstallScope, TargetOs};
use anyhow::{bail, Context, Result};
use std::collections::BTreeSet;
use std::fs::{DirBuilder, File, OpenOptions};
use std::io::Write;
use std::path::{Component, Path, PathBuf};

/// Returns `true` when `meta` is a Unix/Windows symlink or a Windows reparse point (e.g. NTFS junction).
pub fn is_symlink_or_reparse(meta: &std::fs::Metadata) -> bool {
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

/// Fills `buf` from the operating system's cryptographic random number generator.
pub fn fill_csprng(buf: &mut [u8]) -> Result<()> {
    if buf.is_empty() {
        return Ok(());
    }
    #[cfg(windows)]
    {
        const BCRYPT_USE_SYSTEM_PREFERRED_RNG: u32 = 0x0000_0002;
        #[link(name = "bcrypt")]
        extern "system" {
            fn BCryptGenRandom(
                h_algorithm: *mut std::ffi::c_void,
                pb_buffer: *mut u8,
                cb_buffer: u32,
                dw_flags: u32,
            ) -> i32;
        }
        let len = u32::try_from(buf.len()).context("CSPRNG buffer length exceeds u32")?;
        // SAFETY: `hAlgorithm` is NULL with `BCRYPT_USE_SYSTEM_PREFERRED_RNG`, and `buf` is a
        // valid writable slice of `len` bytes.
        let status = unsafe {
            BCryptGenRandom(
                std::ptr::null_mut(),
                buf.as_mut_ptr(),
                len,
                BCRYPT_USE_SYSTEM_PREFERRED_RNG,
            )
        };
        if status < 0 {
            bail!(
                "BCryptGenRandom failed with NTSTATUS 0x{:08X}",
                status as u32
            );
        }
        Ok(())
    }
    #[cfg(unix)]
    {
        #[cfg(target_os = "linux")]
        {
            let mut offset = 0usize;
            let mut use_urandom = false;
            while offset < buf.len() {
                // SAFETY: `SYS_getrandom` writes at most `buf.len() - offset` bytes into the valid
                // slice `buf[offset..]`.
                let rc = unsafe {
                    libc::syscall(
                        libc::SYS_getrandom,
                        buf[offset..].as_mut_ptr(),
                        buf.len() - offset,
                        0 as libc::c_uint,
                    )
                };
                if rc >= 0 {
                    offset += rc as usize;
                } else {
                    let err = std::io::Error::last_os_error();
                    match err.raw_os_error() {
                        Some(libc::EINTR) => continue,
                        Some(libc::ENOSYS) => {
                            use_urandom = true;
                            break;
                        }
                        _ => return Err(err.into()),
                    }
                }
            }
            if !use_urandom {
                return Ok(());
            }
        }
        use std::io::Read;
        let mut f = File::open("/dev/urandom").context("opening /dev/urandom for random bytes")?;
        f.read_exact(buf)
            .context("reading random bytes from /dev/urandom")?;
        Ok(())
    }
    #[cfg(not(any(windows, unix)))]
    {
        let _ = buf;
        bail!("CSPRNG is unsupported on this platform");
    }
}

/// Generates `num_bytes` of OS CSPRNG entropy encoded as lowercase hex.
pub fn csprng_hex(num_bytes: usize) -> Result<String> {
    let mut bytes = vec![0u8; num_bytes];
    fill_csprng(&mut bytes)?;
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut out = String::with_capacity(num_bytes * 2);
    for b in bytes {
        out.push(HEX[(b >> 4) as usize] as char);
        out.push(HEX[(b & 0x0f) as usize] as char);
    }
    Ok(out)
}

/// RAII guard that removes a temporary file on drop unless disarmed.
#[derive(Debug)]
pub struct TempFileGuard {
    path: PathBuf,
}

impl TempFileGuard {
    pub fn new(path: PathBuf) -> Self {
        Self { path }
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    pub fn disarm(mut self) -> PathBuf {
        std::mem::take(&mut self.path)
    }
}

impl AsRef<Path> for TempFileGuard {
    fn as_ref(&self) -> &Path {
        &self.path
    }
}

impl std::ops::Deref for TempFileGuard {
    type Target = Path;
    fn deref(&self) -> &Self::Target {
        &self.path
    }
}

impl Drop for TempFileGuard {
    fn drop(&mut self) {
        if !self.path.as_os_str().is_empty() {
            let _ = std::fs::remove_file(&self.path);
        }
    }
}

/// Opens `path` exclusively (`create_new(true)`), applying `unix_mode` on Unix.
pub fn open_exclusive_file(path: &Path, unix_mode: u32) -> Result<File> {
    let mut opts = OpenOptions::new();
    opts.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        opts.mode(unix_mode);
    }
    #[cfg(not(unix))]
    let _ = unix_mode;
    opts.open(path)
        .with_context(|| format!("creating exclusive file '{}'", path.display()))
}

/// Creates a private CSPRNG-named temp file inside `dir` with `create_new(true)` (`0o600` on Unix)
/// and returns both the open `File` handle and an RAII cleanup guard.
pub fn create_private_temp_file(
    dir: &Path,
    prefix: &str,
    suffix: &str,
) -> Result<(File, TempFileGuard)> {
    for _ in 0..16 {
        let token = csprng_hex(16)?;
        let path = dir.join(format!("{prefix}{token}{suffix}"));
        let mut opts = OpenOptions::new();
        opts.write(true).create_new(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            opts.mode(0o600);
        }
        match opts.open(&path) {
            Ok(file) => return Ok((file, TempFileGuard::new(path))),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => {
                return Err(e).with_context(|| format!("creating temp file '{}'", path.display()));
            }
        }
    }
    bail!(
        "exhausted attempts creating private temp file in '{}'",
        dir.display()
    );
}

/// Writes `bytes` to a newly created private CSPRNG temp file in `dir` via its open handle.
pub fn write_private_temp_file(
    dir: &Path,
    prefix: &str,
    suffix: &str,
    bytes: &[u8],
) -> Result<TempFileGuard> {
    let (mut file, guard) = create_private_temp_file(dir, prefix, suffix)?;
    file.write_all(bytes)?;
    file.flush()?;
    Ok(guard)
}

/// Atomically creates a single new directory (`mkdir` / `CreateDirectoryW`) with `unix_mode` on Unix.
pub fn create_dir_exclusive(path: &Path, unix_mode: u32) -> Result<()> {
    #[allow(unused_mut)]
    let mut builder = DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(unix_mode);
    }
    #[cfg(not(unix))]
    let _ = unix_mode;
    builder
        .create(path)
        .with_context(|| format!("creating directory '{}'", path.display()))
}

/// Validates that an existing directory (or its existing ancestors prior to creation) is safe to
/// hold installer journals, locks, and staging directories.
pub fn validate_or_create_secure_dir(dir: &Path) -> Result<()> {
    if dir.as_os_str().is_empty() || dir.as_os_str().to_string_lossy().contains('\0') {
        bail!("directory path is empty or contains NUL");
    }
    let norm = normalize_lexical(dir);
    let _ = walk_and_validate_ancestors(&norm, false)?;
    if !norm.exists() {
        std::fs::create_dir_all(&norm)
            .with_context(|| format!("creating directory '{}'", norm.display()))?;
    }
    let meta = std::fs::symlink_metadata(&norm)
        .with_context(|| format!("inspecting directory '{}'", norm.display()))?;
    if is_symlink_or_reparse(&meta) || !meta.is_dir() {
        bail!(
            "refusing symlink or non-directory path '{}'",
            norm.display()
        );
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::{MetadataExt, PermissionsExt};
        let mode = meta.permissions().mode();
        if (mode & 0o002) != 0 {
            bail!(
                "refusing world-writable directory '{}' (mode {:o})",
                norm.display(),
                mode & 0o7777
            );
        }
        let euid = unsafe { libc::geteuid() };
        let uid = meta.uid();
        if uid != euid && uid != 0 {
            bail!(
                "refusing directory '{}' owned by uid {uid} (expected {euid})",
                norm.display()
            );
        }
    }
    verify_canon_alignment(&norm, true)?;
    Ok(())
}

/// Verifies `target_dir` inside `install_root` contains no symlinks or Windows reparse points
/// and remains canonically aligned after directory creation.
pub fn verify_dir_no_symlinks_and_aligned(install_root: &Path, target_dir: &Path) -> Result<()> {
    let norm_root = normalize_lexical(install_root);
    let norm_target = normalize_lexical(target_dir);
    let meta_root = std::fs::symlink_metadata(&norm_root)
        .with_context(|| format!("inspecting install root '{}'", norm_root.display()))?;
    if is_symlink_or_reparse(&meta_root) || !meta_root.is_dir() {
        bail!(
            "refusing symlink or non-directory install root '{}'",
            norm_root.display()
        );
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        if (meta_root.permissions().mode() & 0o002) != 0 {
            bail!(
                "refusing world-writable install root '{}'",
                norm_root.display()
            );
        }
    }
    verify_canon_alignment(&norm_root, true)?;

    if norm_target != norm_root {
        let rel = norm_target.strip_prefix(&norm_root).with_context(|| {
            format!(
                "target directory '{}' escapes install root '{}'",
                norm_target.display(),
                norm_root.display()
            )
        })?;
        let mut cur = norm_root.clone();
        for comp in rel.components() {
            cur.push(comp.as_os_str());
            let m = std::fs::symlink_metadata(&cur)
                .with_context(|| format!("inspecting target dir '{}'", cur.display()))?;
            if is_symlink_or_reparse(&m) || !m.is_dir() {
                bail!(
                    "refusing symlink, reparse point, or non-directory at '{}'",
                    cur.display()
                );
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                if (m.permissions().mode() & 0o002) != 0 {
                    bail!(
                        "refusing world-writable target directory '{}'",
                        cur.display()
                    );
                }
            }
        }
        let host_os = host_target_os();
        let canon_root = nyx_connect::plain_path(std::fs::canonicalize(&norm_root)?);
        let canon_target = nyx_connect::plain_path(std::fs::canonicalize(&norm_target)?);
        let expected = canon_root.join(rel);
        if path_key(host_os, &canon_target) != path_key(host_os, &expected) {
            bail!(
                "target directory '{}' canonicalized to '{}' instead of '{}'",
                norm_target.display(),
                canon_target.display(),
                expected.display()
            );
        }
    }
    Ok(())
}

fn host_target_os() -> TargetOs {
    TargetOs::current()
}

fn verify_canon_alignment(norm: &Path, exists: bool) -> Result<PathBuf> {
    let canon = nyx_connect::plain_path(
        std::fs::canonicalize(norm)
            .with_context(|| format!("canonicalizing '{}'", norm.display()))?,
    );
    if exists {
        if let (Some(parent), Some(leaf)) = (norm.parent(), norm.file_name()) {
            let canon_parent = nyx_connect::plain_path(
                std::fs::canonicalize(parent)
                    .with_context(|| format!("canonicalizing parent '{}'", parent.display()))?,
            );
            let expected = canon_parent.join(leaf);
            let host_os = host_target_os();
            if path_key(host_os, &canon) != path_key(host_os, &expected) {
                bail!(
                    "path '{}' canonicalized to '{}' instead of '{}'",
                    norm.display(),
                    canon.display(),
                    expected.display()
                );
            }
        }
    }
    Ok(canon)
}

/// Normalizes a path lexically (collapsing `.` and `..` without touching disk/symlinks) and strips Windows `\\?\`.
pub fn normalize_lexical(path: &Path) -> PathBuf {
    let stripped = nyx_connect::plain_path(path.to_path_buf());
    let mut out = PathBuf::new();
    for comp in stripped.components() {
        match comp {
            Component::Prefix(p) => out.push(p.as_os_str()),
            Component::RootDir => out.push(comp.as_os_str()),
            Component::CurDir => {}
            Component::ParentDir => {
                if !matches!(
                    out.components().next_back(),
                    Some(Component::RootDir | Component::Prefix(_)) | None
                ) {
                    out.pop();
                }
            }
            Component::Normal(s) => out.push(s),
        }
    }
    if out.as_os_str().is_empty() {
        PathBuf::from(".")
    } else {
        out
    }
}

fn path_key(os: TargetOs, p: &Path) -> String {
    let norm = normalize_lexical(p);
    let s = norm.to_string_lossy().replace('\\', "/");
    let trimmed = if s.len() > 1 && !(os == TargetOs::Windows && s.len() == 3 && s.ends_with(":/"))
    {
        s.trim_end_matches('/')
    } else {
        s.as_str()
    };
    if os == TargetOs::Windows {
        trimmed.to_ascii_lowercase()
    } else {
        trimmed.to_string()
    }
}

fn push_env_path(out: &mut Vec<PathBuf>, val: Option<PathBuf>) {
    if let Some(p) = val.filter(|p| !p.as_os_str().is_empty()) {
        out.push(p);
    }
}

fn build_forbidden_roots(
    home: Option<&Path>,
    local_appdata: Option<&Path>,
    program_files: Option<&Path>,
) -> Vec<PathBuf> {
    let mut forbidden: Vec<PathBuf> = vec![];
    push_env_path(&mut forbidden, home.map(Path::to_path_buf));
    if let Some(h) = home {
        forbidden.push(h.join("Documents"));
        forbidden.push(h.join("Documents").join("nyx"));
        forbidden.push(h.join("Documents").join("nyx_runs"));
        forbidden.push(h.join("Desktop"));
        forbidden.push(h.join("Downloads"));
        forbidden.push(h.join(".local"));
        forbidden.push(h.join(".local").join("share"));
        forbidden.push(h.join("Applications"));
        forbidden.push(h.join("Library"));
        forbidden.push(h.join("Library").join("Application Support"));
    }
    push_env_path(&mut forbidden, local_appdata.map(Path::to_path_buf));
    if let Some(la) = local_appdata {
        forbidden.push(la.join("Programs"));
    }
    push_env_path(&mut forbidden, program_files.map(Path::to_path_buf));
    for p in [
        "/usr",
        "/usr/local",
        "/usr/local/lib",
        "/bin",
        "/sbin",
        "/lib",
        "/etc",
        "/var",
        "/var/tmp",
        "/opt",
        "/Applications",
        "/Library",
        "/System",
        "/tmp",
        "/private/tmp",
        "/dev/shm",
    ] {
        forbidden.push(PathBuf::from(p));
    }
    for env_k in ["SystemRoot", "ProgramData", "TEMP", "TMP", "TMPDIR"] {
        if let Some(v) = std::env::var_os(env_k).filter(|v| !v.is_empty()) {
            let p = PathBuf::from(&v);
            forbidden.push(p.clone());
            if env_k == "SystemRoot" {
                forbidden.push(p.join("System32"));
            }
        }
    }
    let tmp = std::env::temp_dir();
    push_env_path(&mut forbidden, Some(tmp.clone()));
    if let Ok(canon_tmp) = std::fs::canonicalize(&tmp) {
        push_env_path(&mut forbidden, Some(nyx_connect::plain_path(canon_tmp)));
    }
    forbidden
}

fn check_not_forbidden(candidate: &Path, os: TargetOs, forbidden: &[PathBuf]) -> Result<()> {
    let key = path_key(os, candidate);
    for f in forbidden {
        if path_key(os, f) == key {
            bail!(
                "refusing protected or ambiguous install root '{}'; use a dedicated subdirectory such as '{}'",
                candidate.display(),
                f.join("nyx").display()
            );
        }
    }
    Ok(())
}

fn walk_and_validate_ancestors(
    norm: &Path,
    target_is_install_root: bool,
) -> Result<(bool, PathBuf, PathBuf)> {
    let mut cur = PathBuf::new();
    let mut in_rest = false;
    #[allow(unused_variables, unused_mut)]
    let mut prev_world_writable = false;
    #[allow(unused_variables, unused_mut)]
    let mut prev_sticky = false;
    let mut norm_exists = false;
    let mut deepest_existing = PathBuf::new();
    let mut uncreated_tail = PathBuf::new();

    let comps: Vec<Component<'_>> = norm.components().collect();
    for (idx, comp) in comps.iter().enumerate() {
        match comp {
            Component::Prefix(p) => {
                cur.push(p.as_os_str());
                continue;
            }
            Component::RootDir => {
                cur.push(comp.as_os_str());
            }
            Component::Normal(seg) => {
                if in_rest {
                    uncreated_tail.push(seg);
                    continue;
                }
                cur.push(seg);
            }
            Component::CurDir | Component::ParentDir => {
                bail!("unnormalized path component in '{}'", norm.display());
            }
        }

        let is_target = idx + 1 == comps.len();
        match std::fs::symlink_metadata(&cur) {
            Ok(meta) => {
                let is_link = is_symlink_or_reparse(&meta);
                if is_target && target_is_install_root {
                    if is_link {
                        bail!(
                            "refusing symlink or reparse point at install root '{}'",
                            cur.display()
                        );
                    }
                    if !meta.is_dir() {
                        bail!(
                            "target path exists and is not a directory: {}",
                            cur.display()
                        );
                    }
                    #[cfg(unix)]
                    {
                        use std::os::unix::fs::{MetadataExt, PermissionsExt};
                        let mode = meta.permissions().mode();
                        if (mode & 0o002) != 0 {
                            bail!(
                                "refusing world-writable install root '{}' (mode {:o})",
                                cur.display(),
                                mode & 0o7777
                            );
                        }
                        if prev_world_writable {
                            let euid = unsafe { libc::geteuid() };
                            let uid = meta.uid();
                            if uid != euid && uid != 0 {
                                bail!(
                                    "refusing install root '{}' inside world-writable parent owned by uid {uid} (expected {euid})",
                                    cur.display()
                                );
                            }
                        }
                    }
                    norm_exists = true;
                    deepest_existing = cur.clone();
                } else {
                    if is_link {
                        if prev_world_writable {
                            #[cfg(unix)]
                            let allowed_sticky_tmp_subdir = {
                                use std::os::unix::fs::MetadataExt;
                                let euid = unsafe { libc::geteuid() };
                                let parent_is_tmp = cur.parent().is_some_and(|p| {
                                    p == Path::new("/tmp") || p == Path::new("/private/tmp")
                                });
                                prev_sticky && parent_is_tmp && meta.uid() == euid
                            };
                            #[cfg(not(unix))]
                            let allowed_sticky_tmp_subdir = false;
                            if !allowed_sticky_tmp_subdir {
                                bail!(
                                    "refusing ancestor symlink inside world-writable parent '{}'",
                                    cur.display()
                                );
                            }
                        }
                        let target_meta = std::fs::metadata(&cur).with_context(|| {
                            format!(
                                "dangling or unreadable ancestor symlink '{}'",
                                cur.display()
                            )
                        })?;
                        if !target_meta.is_dir() {
                            bail!("ancestor '{}' is not a directory", cur.display());
                        }
                        #[cfg(unix)]
                        {
                            use std::os::unix::fs::PermissionsExt;
                            let mode = target_meta.permissions().mode();
                            if (mode & 0o1002) == 0o002 {
                                bail!(
                                    "refusing world-writable non-sticky ancestor '{}' (mode {:o})",
                                    cur.display(),
                                    mode & 0o7777
                                );
                            }
                            prev_world_writable = (mode & 0o002) != 0;
                            prev_sticky = (mode & 0o1000) != 0;
                        }
                    } else {
                        if !meta.is_dir() {
                            bail!("ancestor '{}' is not a directory", cur.display());
                        }
                        #[cfg(unix)]
                        {
                            use std::os::unix::fs::{MetadataExt, PermissionsExt};
                            let mode = meta.permissions().mode();
                            if (mode & 0o1002) == 0o002 {
                                bail!(
                                    "refusing world-writable non-sticky parent '{}' (mode {:o})",
                                    cur.display(),
                                    mode & 0o7777
                                );
                            }
                            if prev_world_writable {
                                let euid = unsafe { libc::geteuid() };
                                let uid = meta.uid();
                                if uid != euid && uid != 0 {
                                    bail!(
                                        "refusing directory '{}' inside world-writable parent owned by uid {uid} (expected {euid})",
                                        cur.display()
                                    );
                                }
                            }
                            prev_world_writable = (mode & 0o002) != 0;
                            prev_sticky = (mode & 0o1000) != 0;
                        }
                    }
                    if is_target {
                        norm_exists = true;
                    }
                    deepest_existing = cur.clone();
                }
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                in_rest = true;
                if let Component::Normal(seg) = comp {
                    uncreated_tail.push(seg);
                }
            }
            Err(e) => {
                bail!("failed to inspect path '{}': {e}", cur.display());
            }
        }
    }

    Ok((norm_exists, deepest_existing, uncreated_tail))
}

fn verify_no_symlinks_inside_dir(root: &Path) -> Result<()> {
    let mut stack = vec![root.to_path_buf()];
    while let Some(dir) = stack.pop() {
        let rd = std::fs::read_dir(&dir)
            .with_context(|| format!("reading directory '{}'", dir.display()))?;
        for entry in rd {
            let entry = entry?;
            let p = entry.path();
            let meta = std::fs::symlink_metadata(&p)
                .with_context(|| format!("inspecting '{}'", p.display()))?;
            if is_symlink_or_reparse(&meta) {
                bail!(
                    "refusing symlink or reparse point inside install root: {}",
                    p.display()
                );
            }
            if meta.is_dir() {
                #[cfg(unix)]
                {
                    use std::os::unix::fs::PermissionsExt;
                    if (meta.permissions().mode() & 0o002) != 0 {
                        bail!(
                            "refusing world-writable directory inside install root: {}",
                            p.display()
                        );
                    }
                }
                stack.push(p);
            }
        }
    }
    Ok(())
}

fn resolved_path_key(p: &Path, os: TargetOs) -> String {
    let norm = normalize_lexical(p);
    let mut deepest = norm.clone();
    let mut tail = Vec::new();
    while std::fs::symlink_metadata(&deepest).is_err() {
        let Some(name) = deepest.file_name().map(std::ffi::OsStr::to_os_string) else {
            break;
        };
        tail.push(name);
        match deepest.parent() {
            Some(parent) => deepest = parent.to_path_buf(),
            None => break,
        }
    }
    if let Ok(canon) = std::fs::canonicalize(&deepest) {
        let mut combined = nyx_connect::plain_path(canon);
        for seg in tail.iter().rev() {
            combined.push(seg);
        }
        path_key(os, &combined)
    } else {
        path_key(os, &norm)
    }
}

fn keys_overlap(ka: &str, kb: &str) -> bool {
    if ka == kb {
        return true;
    }
    if ka
        .strip_prefix(kb)
        .is_some_and(|rest| rest.starts_with('/') || kb.ends_with('/'))
    {
        return true;
    }
    if kb
        .strip_prefix(ka)
        .is_some_and(|rest| rest.starts_with('/') || ka.ends_with('/'))
    {
        return true;
    }
    false
}

/// Returns `true` when `a` and `b` denote the same directory or one nests inside the other
/// (comparing both lexical paths and resolved canonical ancestors).
pub fn paths_overlap(a: &Path, b: &Path, os: TargetOs) -> bool {
    let ka = path_key(os, a);
    let kb = path_key(os, b);
    if keys_overlap(&ka, &kb) {
        return true;
    }
    let ra = resolved_path_key(a, os);
    let rb = resolved_path_key(b, os);
    keys_overlap(&ra, &rb)
}

/// Validates that `install_root` is safe to install into or uninstall from.
/// Rejects filesystem roots, home directories, `Documents`, `Documents/nyx`, system directories,
/// bare temp dirs, world-writable non-sticky parents, symlinks/reparse points at or inside
/// `install_root`, and bare OS program roots without a `nyx` / `Nyx.app` subdirectory.
pub fn validate_install_root(
    root: &Path,
    os: TargetOs,
    scope: InstallScope,
    home: Option<&Path>,
    local_appdata: Option<&Path>,
    program_files: Option<&Path>,
    allow_existing_non_nyx: bool,
) -> Result<()> {
    validate_install_root_with_workspace(
        root,
        os,
        scope,
        home,
        local_appdata,
        program_files,
        None,
        allow_existing_non_nyx,
    )
}

/// Like [`validate_install_root`], additionally blocking overlap with an explicit `workspace_dir`.
#[allow(clippy::too_many_arguments)]
pub fn validate_install_root_with_workspace(
    root: &Path,
    os: TargetOs,
    _scope: InstallScope,
    home: Option<&Path>,
    local_appdata: Option<&Path>,
    program_files: Option<&Path>,
    workspace_dir: Option<&Path>,
    allow_existing_non_nyx: bool,
) -> Result<()> {
    if root.as_os_str().is_empty() || root.as_os_str().to_string_lossy().contains('\0') {
        bail!("install path is empty or contains NUL");
    }
    if !root.is_absolute() {
        bail!("install path must be absolute: {}", root.display());
    }
    let norm = normalize_lexical(root);
    let key = path_key(os, &norm);

    if norm.parent().is_none() {
        bail!("refusing to target filesystem root {}", norm.display());
    }
    if os == TargetOs::Windows {
        let b = key.as_bytes();
        if b.len() <= 3 && b.get(1) == Some(&b':') {
            bail!("refusing to target drive root {}", norm.display());
        }
    }

    if let Some(ws) = workspace_dir {
        if paths_overlap(&norm, ws, os) {
            return Err(anyhow::Error::new(crate::tx::ExitError::with_kind(
                1,
                crate::tx::TxFailureKind::WorkspaceOverlap {
                    install_root: norm.clone(),
                    workspace: ws.to_path_buf(),
                },
                format!(
                    "refusing install folder '{}' because it overlaps workspace folder '{}'",
                    norm.display(),
                    ws.display()
                ),
            )));
        }
    }

    let forbidden = build_forbidden_roots(home, local_appdata, program_files);
    check_not_forbidden(&norm, os, &forbidden)?;

    let (norm_exists, deepest_existing, uncreated_tail) = walk_and_validate_ancestors(&norm, true)?;

    if !deepest_existing.as_os_str().is_empty() {
        let canon_deepest = verify_canon_alignment(&deepest_existing, norm_exists)?;
        let canon_norm = if uncreated_tail.as_os_str().is_empty() {
            canon_deepest
        } else {
            canon_deepest.join(&uncreated_tail)
        };
        check_not_forbidden(&canon_norm, os, &forbidden)?;
    }

    // Never install into or delete a live nyx workspace directory containing `workspace.json`.
    let ws_marker = norm.join("workspace.json");
    if std::fs::symlink_metadata(&ws_marker).is_ok() || ws_marker.is_file() {
        return Err(anyhow::Error::new(crate::tx::ExitError::with_kind(
            1,
            crate::tx::TxFailureKind::WorkspaceOverlap {
                install_root: norm.clone(),
                workspace: norm.clone(),
            },
            format!(
                "refusing '{}' because it is a nyx user workspace (contains workspace.json)",
                norm.display()
            ),
        )));
    }

    if norm_exists {
        verify_no_symlinks_inside_dir(&norm)?;
    }

    if !allow_existing_non_nyx && norm_exists {
        let has_manifest = norm.join("install-manifest.json").is_file()
            || home.is_some_and(|h| {
                os == TargetOs::Macos
                    && (norm == h.join("Applications/Nyx.app")
                        || norm == Path::new("/Applications/Nyx.app"))
            })
            || norm
                .parent()
                .is_some_and(|p| p.join(".nyx-install/install-manifest.json").is_file());
        let has_nyx_bin = norm.join("bin/nyx").is_file()
            || norm.join("bin/nyx.exe").is_file()
            || norm.join("Contents/MacOS/nyx").is_file();
        let non_empty = std::fs::read_dir(&norm)
            .map(|mut rd| rd.next().is_some())
            .unwrap_or(false);
        if non_empty && !has_manifest && !has_nyx_bin {
            return Err(anyhow::Error::new(crate::tx::ExitError::with_kind(
                1,
                crate::tx::TxFailureKind::NonEmptyTargetDir(norm.clone()),
                format!(
                    "target directory '{}' already exists and is not an existing nyx installation (pass --force or choose an empty folder)",
                    norm.display()
                ),
            )));
        }
    }

    Ok(())
}

/// Validates a relative path stored in a bundle or manifest against traversal, drive prefixes,
/// alternate data streams, NUL bytes, and reserved DOS device names.
pub fn validate_rel_path(rel: &str) -> Result<PathBuf> {
    if rel.is_empty() || rel.contains('\0') {
        bail!("empty or NUL-containing entry path");
    }
    if rel.starts_with('/') || rel.starts_with('\\') || rel.contains(':') {
        bail!("unsafe entry path '{rel}'");
    }
    let normalized = rel.replace('\\', "/");
    let mut out = PathBuf::new();
    for seg in normalized.split('/') {
        if seg.is_empty() || seg == "." || seg == ".." {
            bail!("invalid path segment in '{rel}'");
        }
        let upper = seg.split('.').next().unwrap_or(seg).to_ascii_uppercase();
        if matches!(
            upper.as_str(),
            "CON"
                | "PRN"
                | "AUX"
                | "NUL"
                | "COM1"
                | "COM2"
                | "COM3"
                | "COM4"
                | "COM5"
                | "COM6"
                | "COM7"
                | "COM8"
                | "COM9"
                | "LPT1"
                | "LPT2"
                | "LPT3"
                | "LPT4"
                | "LPT5"
                | "LPT6"
                | "LPT7"
                | "LPT8"
                | "LPT9"
        ) {
            bail!("reserved device name in entry path '{rel}'");
        }
        out.push(seg);
    }
    Ok(out)
}

pub fn file_blake3_hex(path: &Path) -> std::io::Result<String> {
    use std::io::Read;
    let mut f = std::fs::File::open(path)?;
    let mut hasher = blake3::Hasher::new();
    let mut buf = [0u8; 64 * 1024];
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
    }
    Ok(format!("b3:{}", hasher.finalize().to_hex()))
}

#[derive(Clone, Debug, Default)]
pub struct RemoveSummary {
    pub removed_files: usize,
    pub skipped_modified: Vec<PathBuf>,
    pub deferred_uninstaller: Option<PathBuf>,
}

/// Removes ONLY manifest-recorded files (verifying BLAKE3 digests unless `force`), then removes
/// empty manifest directories bottom-up via `std::fs::remove_dir` (never `remove_dir_all`).
pub fn safe_remove_manifest_files(
    manifest: &InstallManifest,
    force: bool,
    defer_uninstaller: bool,
) -> Result<RemoveSummary> {
    let install_root = PathBuf::from(&manifest.install_root);
    let mut summary = RemoveSummary::default();
    let mut dirs_to_prune: BTreeSet<PathBuf> = BTreeSet::new();
    dirs_to_prune.insert(install_root.clone());
    dirs_to_prune.insert(PathBuf::from(&manifest.bin_dir));
    dirs_to_prune.insert(PathBuf::from(&manifest.resource_dir));

    for entry in &manifest.files {
        validate_rel_path(&entry.rel_path)?;
        let abs = file_abs_path(manifest, entry);
        let mut cur = abs.parent();
        while let Some(d) = cur {
            if d.starts_with(&install_root) {
                dirs_to_prune.insert(d.to_path_buf());
                if d == install_root {
                    break;
                }
            } else {
                break;
            }
            cur = d.parent();
        }
        if defer_uninstaller && entry.role == FileRole::Uninstaller {
            summary.deferred_uninstaller = Some(abs);
            continue;
        }
        let meta = match std::fs::symlink_metadata(&abs) {
            Ok(m) => m,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => continue,
            Err(e) => {
                if !force {
                    summary.skipped_modified.push(abs);
                    continue;
                }
                return Err(e.into());
            }
        };
        if !force {
            if is_symlink_or_reparse(&meta) || !meta.file_type().is_file() {
                summary.skipped_modified.push(abs);
                continue;
            }
            match file_blake3_hex(&abs) {
                Ok(actual) if actual == entry.blake3 => {}
                Ok(_) | Err(_) => {
                    summary.skipped_modified.push(abs);
                    continue;
                }
            }
        }
        std::fs::remove_file(&abs)?;
        summary.removed_files += 1;
    }

    // Remove the manifest itself if inside install_root, or parent receipt dir if outside (macOS).
    let manifest_p = PathBuf::from(&manifest.manifest_path);
    if std::fs::symlink_metadata(&manifest_p)
        .is_ok_and(|m| !is_symlink_or_reparse(&m) && m.file_type().is_file())
    {
        let _ = std::fs::remove_file(&manifest_p);
        if let Some(mp) = manifest_p.parent() {
            if mp != install_root {
                let _ = std::fs::remove_dir(mp);
            }
        }
    }

    // Bottom-up directory cleanup: deepest paths first, ignoring DirectoryNotEmpty.
    let mut sorted_dirs: Vec<PathBuf> = dirs_to_prune.into_iter().collect();
    sorted_dirs.sort_by(|a, b| {
        b.components()
            .count()
            .cmp(&a.components().count())
            .then(b.cmp(a))
    });
    for d in sorted_dirs {
        let _ = std::fs::remove_dir(&d);
    }

    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::manifest::{
        FileBase, InstallLayout, InstallManifest, ManifestFile, MANIFEST_FORMAT, MANIFEST_SCHEMA,
    };

    struct CleanupDir(PathBuf);
    impl Drop for CleanupDir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    fn make_test_dir(tag: &str) -> CleanupDir {
        let dir = std::env::temp_dir().join(format!("nyx-safety-{tag}-{}", csprng_hex(8).unwrap()));
        std::fs::create_dir_all(&dir).unwrap();
        CleanupDir(dir)
    }

    #[test]
    fn private_temp_file_uses_csprng_and_cleans_up_on_drop() {
        let sb = make_test_dir("tmp");
        let created_path = {
            let guard =
                write_private_temp_file(&sb.0, "nyx-notices-", ".txt", b"hello notices").unwrap();
            let p = guard.path().to_path_buf();
            assert!(p.is_file());
            let name = p.file_name().unwrap().to_string_lossy();
            assert!(name.starts_with("nyx-notices-") && name.ends_with(".txt"));
            assert!(!name.contains(&format!("-{}.txt", std::process::id())));
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                let mode = std::fs::symlink_metadata(&p).unwrap().permissions().mode() & 0o777;
                assert_eq!(mode, 0o600);
            }
            p
        };
        assert!(!created_path.exists(), "TempFileGuard must delete on drop");
    }

    #[test]
    fn validate_install_root_rejects_bare_temp_and_unsafe_paths() {
        let sb = make_test_dir("val");
        let tmp = std::env::temp_dir();
        assert!(validate_install_root(
            &tmp,
            TargetOs::current(),
            InstallScope::Custom,
            None,
            None,
            None,
            false
        )
        .is_err());

        let valid_sub = sb.0.join("inst");
        assert!(validate_install_root(
            &valid_sub,
            TargetOs::current(),
            InstallScope::Custom,
            None,
            None,
            None,
            false
        )
        .is_ok());

        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            let ww = sb.0.join("ww_parent");
            std::fs::create_dir_all(&ww).unwrap();
            std::fs::set_permissions(&ww, std::fs::Permissions::from_mode(0o777)).unwrap();
            assert!(validate_install_root(
                &ww.join("nyx"),
                TargetOs::Linux,
                InstallScope::Custom,
                None,
                None,
                None,
                false
            )
            .is_err());

            let real_target = sb.0.join("real_target");
            std::fs::create_dir_all(&real_target).unwrap();
            let sym_root = sb.0.join("sym_root");
            std::os::unix::fs::symlink(&real_target, &sym_root).unwrap();
            assert!(validate_install_root(
                &sym_root,
                TargetOs::Linux,
                InstallScope::Custom,
                None,
                None,
                None,
                true
            )
            .is_err());
        }
    }

    #[test]
    fn safe_remove_manifest_files_skips_unhashable_and_symlink_files_unless_forced() {
        let sb = make_test_dir("remove");
        let root = sb.0.join("inst");
        let bin_dir = root.join("bin");
        let res_dir = root.join("res");
        std::fs::create_dir_all(&bin_dir).unwrap();
        std::fs::create_dir_all(&res_dir).unwrap();

        let good_p = bin_dir.join("good.bin");
        std::fs::write(&good_p, b"good").unwrap();
        let good_hash = file_blake3_hex(&good_p).unwrap();

        // Replace expected file with a directory (unhashable + non-regular file).
        let dir_instead = res_dir.join("dir_instead.txt");
        std::fs::create_dir_all(&dir_instead).unwrap();

        // Locked/unreadable file where file_blake3_hex returns Err.
        let unhashable_p = res_dir.join("unhashable.txt");
        std::fs::write(&unhashable_p, b"cannot hash").unwrap();
        let unhashable_hash = file_blake3_hex(&unhashable_p).unwrap();

        let mut files = vec![
            ManifestFile {
                rel_path: "good.bin".into(),
                base: FileBase::Bin,
                role: FileRole::Binary,
                size: 4,
                blake3: good_hash,
                mode: 0o755,
            },
            ManifestFile {
                rel_path: "dir_instead.txt".into(),
                base: FileBase::Resource,
                role: FileRole::Asset,
                size: 1,
                blake3: "b3:0000".into(),
                mode: 0o644,
            },
            ManifestFile {
                rel_path: "unhashable.txt".into(),
                base: FileBase::Resource,
                role: FileRole::Asset,
                size: 11,
                blake3: unhashable_hash.clone(),
                mode: 0o644,
            },
        ];

        // Also test symlinked manifest entry when OS permits creating symlinks in user context.
        let secret_target = sb.0.join("victim.txt");
        std::fs::write(&secret_target, b"victim").unwrap();
        let sym_entry = res_dir.join("sym.txt");
        let sym_created = {
            #[cfg(unix)]
            {
                std::os::unix::fs::symlink(&secret_target, &sym_entry).is_ok()
            }
            #[cfg(windows)]
            {
                std::os::windows::fs::symlink_file(&secret_target, &sym_entry).is_ok()
            }
            #[cfg(not(any(unix, windows)))]
            {
                false
            }
        };
        if sym_created {
            files.push(ManifestFile {
                rel_path: "sym.txt".into(),
                base: FileBase::Resource,
                role: FileRole::Asset,
                size: 6,
                blake3: file_blake3_hex(&secret_target).unwrap(),
                mode: 0o644,
            });
        }

        let manifest = InstallManifest {
            format: MANIFEST_FORMAT,
            schema: MANIFEST_SCHEMA.into(),
            nyx_version: "0.1.0".into(),
            installer_version: "0.1.0".into(),
            install_id: "test".into(),
            target_triple: "test".into(),
            os: TargetOs::current(),
            scope: InstallScope::Custom,
            layout: InstallLayout::Split,
            install_root: root.display().to_string(),
            bin_dir: bin_dir.display().to_string(),
            resource_dir: res_dir.display().to_string(),
            manifest_path: root.join("install-manifest.json").display().to_string(),
            installed_at: "2026-01-01T00:00:00Z".into(),
            updated_at: "2026-01-01T00:00:00Z".into(),
            previous_version: None,
            files,
            symlinks: vec![],
            path_edits: vec![],
            desktop_entries: vec![],
            file_associations: vec![],
            ai_hosts: vec![],
        };

        // Hold an exclusive lock on Windows (or chmod 000 on Unix) so `file_blake3_hex` returns Err.
        #[cfg(windows)]
        let _lock_guard = {
            use std::os::windows::fs::OpenOptionsExt;
            OpenOptions::new()
                .read(true)
                .write(true)
                .share_mode(0)
                .open(&unhashable_p)
                .unwrap()
        };
        #[cfg(unix)]
        let is_non_root = unsafe { libc::geteuid() != 0 };
        #[cfg(unix)]
        if is_non_root {
            use std::os::unix::fs::PermissionsExt;
            std::fs::set_permissions(&unhashable_p, std::fs::Permissions::from_mode(0o000))
                .unwrap();
        }

        let summary = safe_remove_manifest_files(&manifest, false, false).unwrap();
        assert!(
            !good_p.exists(),
            "unmodified manifest file should be removed"
        );
        assert!(
            dir_instead.exists(),
            "non-regular/unhashable dir entry must be skipped when !force"
        );
        assert!(summary.skipped_modified.contains(&dir_instead));

        #[cfg(windows)]
        {
            assert!(
                unhashable_p.exists(),
                "unhashable locked file must not be deleted when !force"
            );
            assert!(summary.skipped_modified.contains(&unhashable_p));
            drop(_lock_guard);
        }
        #[cfg(unix)]
        if is_non_root {
            use std::os::unix::fs::PermissionsExt;
            assert!(
                unhashable_p.exists(),
                "unhashable 0o000 file must not be deleted when !force"
            );
            assert!(summary.skipped_modified.contains(&unhashable_p));
            let _ = std::fs::set_permissions(&unhashable_p, std::fs::Permissions::from_mode(0o644));
        }

        if sym_created {
            assert!(
                std::fs::symlink_metadata(&sym_entry).is_ok(),
                "symlinked manifest entry must be preserved when !force"
            );
            assert!(summary.skipped_modified.contains(&sym_entry));
            assert_eq!(std::fs::read(&secret_target).unwrap(), b"victim");
        }
    }
}
