// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The workspace: the folder behind the dashboard, its settings (`workspace.json`), the list of workflows (manifests only) and the
//! dashboard retention rules.
//!
//! Nothing here deletes a workflow. "Disappears from the dashboard" means moved to *Earlier*, where search still finds it. The only files
//! housekeeping removes are the heavy artifacts of old failed runs, and of unstarred runs beyond the newest N when the person chose to
//! keep only N (the default is to keep everything, as in the Settings screen).

use crate::flow::WorkflowDir;
use crate::model::*;
use crate::runs::RunStatus;
use crate::util::*;
use serde::{Deserialize, Serialize};
use std::path::{Component, Path, PathBuf};

pub const USER_CONFIG_FORMAT: u32 = 1;
const MAX_USER_CONFIG_BYTES: u64 = 64 * 1024;

fn default_scale_mode() -> String {
    "auto".into()
}

fn default_true() -> bool {
    true
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Settings {
    /// hide a workflow from the dashboard after this many days without an edit, run or note
    pub hide_after_days: u32,
    /// cards on the dashboard at most (pinned and recent)
    pub dashboard_cap: usize,
    /// keep the heavy files of the newest N unstarred runs per experiment; `None` keeps all of them
    pub keep_heavy: Option<usize>,
    /// remove heavy files of failed and cancelled runs after this many days; `None` never
    pub failed_heavy_days: Option<u32>,
    pub share_default: ShareLevel,
    pub strip_paths: bool,
    /// "ask first" or "never": shared scripts are never run silently
    pub run_shared_scripts: String,
    /// Deprecated legacy setting retained for backwards-compatible deserialization of old `workspace.json` files;
    /// concurrency limits are now resolved per host in `UserConfig::compute`.
    pub run_at_once: usize,
    pub length_unit: String,
    pub frequency_unit: String,
    /// "system", "light" or "dark"
    pub theme: String,
    pub assistant: bool,
    /// what the assistant may do when it is switched on
    pub assistant_level: String,
    /// the viewport and plot background: "dark" (the default, also in a light window) or "theme" (follows the look)
    pub canvas: String,
    /// "auto" (the system High Contrast flag where the platform has one, else standard), "standard" or "high"
    pub contrast: String,
    /// no animation: no sliding progress block, no easing
    pub reduce_motion: bool,
    /// what a region's colour follows: "material" (the default) or "region" (its number)
    pub region_colouring: String,
    /// the window zoom set with Ctrl and +/-, 1.0 = 100 %
    pub zoom: f32,
    /// interface size preset: "auto", "100%", "125%", "150%", "175%" or "200%"
    #[serde(default = "default_scale_mode")]
    pub scale_mode: String,
    /// workflow ids open as tabs, in order
    pub open_tabs: Vec<String>,
    /// remembered width of the right-hand inspector pane, when resized by the user
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inspector_width: Option<f32>,
    /// check GitHub Releases once daily for a newer nyx version
    #[serde(default = "default_true")]
    pub check_updates: bool,
    /// unix timestamp (seconds) of the last completed update check
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub last_update_check_secs: Option<u64>,
    /// explicit user preference for secondary icon-only control density (`false` = Standard labels ON)
    #[serde(default)]
    pub compact_labels: bool,
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            hide_after_days: 3,
            dashboard_cap: 12,
            keep_heavy: None,
            failed_heavy_days: None,
            share_default: ShareLevel::Recipe,
            strip_paths: true,
            run_shared_scripts: "ask first".into(),
            run_at_once: 1,
            length_unit: "nm".into(),
            frequency_unit: "auto".into(),
            theme: "system".into(),
            assistant: false,
            assistant_level: "Ask before changing a setup".into(),
            open_tabs: vec![],
            canvas: "dark".into(),
            contrast: "auto".into(),
            reduce_motion: false,
            region_colouring: "material".into(),
            zoom: 1.0,
            scale_mode: default_scale_mode(),
            inspector_width: None,
            check_updates: true,
            last_update_check_secs: None,
            compact_labels: false,
        }
    }
}

/// One workflow on disk as the dashboard sees it.
#[derive(Clone, Debug)]
pub struct Entry {
    pub dir: PathBuf,
    pub wf: Workflow,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Sections {
    /// indices into the entries given to `sections`
    pub running: Vec<usize>,
    pub recent: Vec<usize>,
    pub earlier: Vec<usize>,
}

pub struct Workspace {
    pub root: PathBuf,
    pub settings: Settings,
}

/// `Documents\nyx` of the user (the current folder when there is no home).
pub fn default_root() -> PathBuf {
    std::env::var("USERPROFILE")
        .or_else(|_| std::env::var("HOME"))
        .map(|h| PathBuf::from(h).join("Documents").join("nyx"))
        .unwrap_or_else(|_| PathBuf::from("nyx"))
}

/// Where [`resolve_workspace_root_with`] found the active workspace path.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WorkspaceSource {
    Env,
    Config,
    Default,
}

impl WorkspaceSource {
    pub fn as_str(self) -> &'static str {
        match self {
            WorkspaceSource::Env => "env",
            WorkspaceSource::Config => "config",
            WorkspaceSource::Default => "default",
        }
    }
}

/// Injectable host environment inputs for hermetic user workspace configuration (`config.json`).
#[derive(Clone, Debug, Default)]
pub struct WorkspaceConfigEnv {
    pub is_windows: bool,
    pub is_macos: bool,
    pub home: Option<PathBuf>,
    pub appdata: Option<PathBuf>,
    pub local_appdata: Option<PathBuf>,
    pub program_files: Option<PathBuf>,
    pub program_data: Option<PathBuf>,
    pub system_root: Option<PathBuf>,
    pub xdg_config_home: Option<PathBuf>,
    pub temp_dir: Option<PathBuf>,
    pub nyx_workspace_env: Option<PathBuf>,
    pub no_user_config: bool,
}

impl WorkspaceConfigEnv {
    pub fn detect() -> Self {
        let env_path = |k: &str| {
            std::env::var_os(k)
                .filter(|v| !v.is_empty())
                .map(PathBuf::from)
        };
        let home = if cfg!(target_os = "windows") {
            env_path("USERPROFILE").or_else(|| env_path("HOME"))
        } else {
            env_path("HOME").or_else(|| env_path("USERPROFILE"))
        };
        let no_user_config = std::env::var("NYX_NO_USER_CONFIG")
            .ok()
            .is_some_and(|v| !v.trim().is_empty() && v.trim() != "0");
        Self {
            is_windows: cfg!(target_os = "windows"),
            is_macos: cfg!(target_os = "macos"),
            home,
            appdata: env_path("APPDATA"),
            local_appdata: env_path("LOCALAPPDATA"),
            program_files: env_path("ProgramFiles"),
            program_data: env_path("ProgramData"),
            system_root: env_path("SystemRoot"),
            xdg_config_home: env_path("XDG_CONFIG_HOME"),
            temp_dir: Some(std::env::temp_dir()),
            nyx_workspace_env: env_path("NYX_WORKSPACE"),
            no_user_config,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub(crate) struct UserConfig {
    pub format: u32,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub workspace_dir: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub compute: Option<crate::compute::ComputePreferences>,
}

fn is_symlink_or_reparse(meta: &std::fs::Metadata) -> bool {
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

#[cfg(unix)]
#[cfg_attr(miri, allow(dead_code))]
fn current_euid() -> u32 {
    extern "C" {
        fn geteuid() -> u32;
    }
    // SAFETY: `geteuid` takes no arguments and returns the caller's effective UID.
    unsafe { geteuid() }
}

/// Returns true if a Unix path is owned by a foreign user (skipped under Miri because
/// Miri's `geteuid()` shim always returns hardcoded UID 1000 regardless of `-Zmiri-disable-isolation`,
/// whereas host temp directories carry the runner's actual UID, such as 1001 on GitHub Actions).
#[cfg(unix)]
fn is_foreign_unix_owner(meta: &std::fs::Metadata) -> bool {
    #[cfg(miri)]
    {
        let _ = meta;
        false
    }
    #[cfg(not(miri))]
    {
        use std::os::unix::fs::MetadataExt;
        meta.uid() != current_euid()
    }
}

/// Returns true if a Unix path is world-writable or owned by a foreign user.
#[cfg(unix)]
fn is_untrusted_unix_mode_or_owner(meta: &std::fs::Metadata) -> bool {
    use std::os::unix::fs::PermissionsExt;
    (meta.permissions().mode() & 0o002) != 0 || is_foreign_unix_owner(meta)
}

fn normalize_lexical(path: &Path) -> PathBuf {
    let raw = path.to_string_lossy();
    let stripped = if let Some(rest) = raw.strip_prefix(r"\\?\UNC\") {
        PathBuf::from(format!(r"\\{rest}"))
    } else if let Some(rest) = raw.strip_prefix(r"\\?\") {
        PathBuf::from(rest)
    } else {
        path.to_path_buf()
    };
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

fn path_key(is_windows: bool, p: &Path) -> String {
    let norm = normalize_lexical(p);
    let s = norm.to_string_lossy().replace('\\', "/");
    let trimmed = if s.len() > 1 && !(is_windows && s.len() == 3 && s.ends_with(":/")) {
        s.trim_end_matches('/')
    } else {
        s.as_str()
    };
    if is_windows {
        trimmed.to_ascii_lowercase()
    } else {
        trimmed.to_string()
    }
}

fn build_poison_roots(env: &WorkspaceConfigEnv) -> Vec<PathBuf> {
    let mut out = Vec::new();
    if let Some(h) = &env.home {
        out.push(h.clone());
        for sub in [
            "Documents",
            "Desktop",
            "Downloads",
            ".local",
            "Applications",
            "Library",
            "AppData",
        ] {
            out.push(h.join(sub));
        }
        out.push(h.join(".local").join("share"));
        out.push(h.join("Library").join("Application Support"));
        out.push(h.join("AppData").join("Local"));
        out.push(h.join("AppData").join("Local").join("Programs"));
        out.push(h.join("AppData").join("Roaming"));
    }
    if let Some(p) = &env.appdata {
        out.push(p.clone());
    }
    if let Some(p) = &env.local_appdata {
        out.push(p.clone());
        out.push(p.join("Programs"));
    }
    if let Some(p) = &env.program_files {
        out.push(p.clone());
    }
    if let Some(p) = &env.program_data {
        out.push(p.clone());
    }
    if let Some(p) = &env.system_root {
        out.push(p.clone());
        out.push(p.join("System32"));
    }
    if let Some(p) = &env.xdg_config_home {
        out.push(p.clone());
    }
    if let Some(tmp) = &env.temp_dir {
        out.push(tmp.clone());
        if let Ok(canon) = std::fs::canonicalize(tmp) {
            out.push(canon);
        }
    }
    for fixed in [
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
        out.push(PathBuf::from(fixed));
    }
    out
}

fn is_absolute_for_env(p: &Path, is_windows: bool) -> bool {
    if is_windows {
        if p.is_absolute() {
            return true;
        }
        let s = p.to_string_lossy();
        let b = s.as_bytes();
        (b.len() >= 3
            && b[0].is_ascii_alphabetic()
            && b[1] == b':'
            && (b[2] == b'\\' || b[2] == b'/'))
            || s.starts_with(r"\\")
    } else {
        p.to_string_lossy().starts_with('/')
    }
}

/// Returns the user-level `config.json` path (`%APPDATA%\nyx\config.json` on Windows,
/// `~/Library/Application Support/nyx/config.json` on macOS, `${XDG_CONFIG_HOME:-~/.config}/nyx/config.json` on Linux).
pub fn user_config_path_with(env: &WorkspaceConfigEnv) -> Option<PathBuf> {
    if env.is_windows {
        env.appdata
            .clone()
            .or_else(|| env.home.as_ref().map(|h| h.join("AppData").join("Roaming")))
            .map(|d| d.join("nyx").join("config.json"))
    } else if env.is_macos {
        env.home.as_ref().map(|h| {
            h.join("Library")
                .join("Application Support")
                .join("nyx")
                .join("config.json")
        })
    } else {
        let base = env
            .xdg_config_home
            .as_ref()
            .filter(|p| is_absolute_for_env(p, false))
            .cloned()
            .or_else(|| env.home.as_ref().map(|h| h.join(".config")));
        base.map(|d| d.join("nyx").join("config.json"))
    }
}

/// Convenience wrapper for [`user_config_path_with`] using [`WorkspaceConfigEnv::detect`].
pub fn user_config_path() -> Option<PathBuf> {
    user_config_path_with(&WorkspaceConfigEnv::detect())
}

/// Validates that `dir` is safe as a nyx workspace folder (absolute, non-root, non-poison, not a symlink/reparse point,
/// owned by the current user on Unix, and not an installed nyx binary tree).
pub fn validate_workspace_dir_with(
    dir: &Path,
    env: &WorkspaceConfigEnv,
) -> Result<PathBuf, String> {
    let raw = dir.to_string_lossy();
    if dir.as_os_str().is_empty() || raw.bytes().any(|b| b < 0x20 || b == 0x7f) {
        return Err("workspace path is empty or contains invalid control characters".into());
    }
    if !dir.is_absolute() {
        return Err(format!(
            "workspace path must be absolute: {}",
            dir.display()
        ));
    }
    let norm = normalize_lexical(dir);
    let key = path_key(env.is_windows, &norm);
    if norm.parent().is_none() {
        return Err(format!(
            "refusing filesystem root as workspace: {}",
            norm.display()
        ));
    }
    if env.is_windows {
        let b = key.as_bytes();
        if b.len() <= 3 && b.get(1) == Some(&b':') {
            return Err(format!(
                "refusing drive root as workspace: {}",
                norm.display()
            ));
        }
    }

    let poison = build_poison_roots(env);
    for p in &poison {
        if path_key(env.is_windows, p) == key {
            return Err(format!(
                "refusing protected folder '{}' as workspace; choose a dedicated subfolder such as '{}'",
                norm.display(),
                p.join("nyx").display()
            ));
        }
    }

    match std::fs::symlink_metadata(&norm) {
        Ok(meta) => {
            if is_symlink_or_reparse(&meta) {
                return Err(format!(
                    "refusing symbolic link or reparse point as workspace: {}",
                    norm.display()
                ));
            }
            if !meta.is_dir() {
                return Err(format!(
                    "workspace path exists and is not a folder: {}",
                    norm.display()
                ));
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                let mode = meta.permissions().mode();
                if (mode & 0o002) != 0 {
                    return Err(format!(
                        "refusing world-writable folder as workspace: {}",
                        norm.display()
                    ));
                }
                if is_foreign_unix_owner(&meta) {
                    return Err(format!(
                        "refusing folder owned by another user as workspace: {}",
                        norm.display()
                    ));
                }
            }
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
        Err(e) => return Err(io_err(&norm, e)),
    }

    // Resolve deepest existing ancestor to ensure symlinks don't redirect into a poison directory.
    let mut deepest = norm.clone();
    let mut tail_parts: Vec<std::ffi::OsString> = Vec::new();
    while std::fs::symlink_metadata(&deepest).is_err() {
        let Some(name) = deepest.file_name().map(std::ffi::OsStr::to_os_string) else {
            break;
        };
        tail_parts.push(name);
        match deepest.parent() {
            Some(p) => deepest = p.to_path_buf(),
            None => break,
        }
    }
    if let Ok(canon_base) = std::fs::canonicalize(&deepest) {
        let mut resolved = normalize_lexical(&canon_base);
        for seg in tail_parts.iter().rev() {
            resolved.push(seg);
        }
        let rkey = path_key(env.is_windows, &resolved);
        for p in &poison {
            if path_key(env.is_windows, p) == rkey {
                return Err(format!(
                    "refusing workspace path '{}' resolving to protected folder '{}'",
                    norm.display(),
                    resolved.display()
                ));
            }
        }
    }

    if norm.join("install-manifest.json").is_file()
        || norm.join("bin").join("nyx").is_file()
        || norm.join("bin").join("nyx.exe").is_file()
        || norm.join("Contents").join("MacOS").join("nyx").is_file()
    {
        return Err(format!(
            "refusing nyx program directory '{}' as workspace; pick a separate folder for your projects",
            norm.display()
        ));
    }

    Ok(norm)
}

/// Validates `dir` using [`WorkspaceConfigEnv::detect`].
pub fn validate_workspace_dir(dir: &Path) -> Result<PathBuf, String> {
    validate_workspace_dir_with(dir, &WorkspaceConfigEnv::detect())
}

struct ConfigLockGuard(PathBuf);

impl Drop for ConfigLockGuard {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

fn acquire_user_config_lock(lock_path: &Path) -> Result<ConfigLockGuard, String> {
    use std::io::Write;
    for attempt in 0..=50 {
        match std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(lock_path)
        {
            Ok(mut f) => {
                let _ = writeln!(f, "pid={}", std::process::id());
                return Ok(ConfigLockGuard(lock_path.to_path_buf()));
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                // Reap clearly abandoned lock (> 10 s old).
                if let Ok(meta) = std::fs::symlink_metadata(lock_path) {
                    if is_symlink_or_reparse(&meta) {
                        return Err(format!(
                            "refusing symbolic link at lock path {}",
                            lock_path.display()
                        ));
                    }
                    let stale = meta
                        .modified()
                        .ok()
                        .and_then(|m| std::time::SystemTime::now().duration_since(m).ok())
                        .is_some_and(|age| age > std::time::Duration::from_secs(10));
                    if stale {
                        let _ = std::fs::remove_file(lock_path);
                        continue;
                    }
                }
                if attempt < 50 {
                    std::thread::sleep(std::time::Duration::from_millis(10));
                    continue;
                }
                return Err(format!(
                    "timed out waiting for config lock {}",
                    lock_path.display()
                ));
            }
            Err(e) => return Err(io_err(lock_path, e)),
        }
    }
    Err(format!(
        "timed out waiting for config lock {}",
        lock_path.display()
    ))
}

fn verify_config_location(parent: &Path, cfg_path: &Path) -> Result<(), String> {
    if let Ok(pmeta) = std::fs::symlink_metadata(parent) {
        if is_symlink_or_reparse(&pmeta) || !pmeta.is_dir() {
            return Err(format!(
                "refusing symbolic link or non-directory at config folder {}",
                parent.display()
            ));
        }
        #[cfg(unix)]
        if is_untrusted_unix_mode_or_owner(&pmeta) {
            return Err(format!(
                "refusing untrusted permissions on config folder {}",
                parent.display()
            ));
        }
    }
    if let Ok(meta) = std::fs::symlink_metadata(cfg_path) {
        if is_symlink_or_reparse(&meta) || !meta.is_file() {
            return Err(format!(
                "refusing symbolic link or non-file at {}",
                cfg_path.display()
            ));
        }
    }
    Ok(())
}

/// Reads and validates user `config.json` without trusting symlinks, foreign owners, or stale schema formats.
pub(crate) fn read_user_config_raw(env: &WorkspaceConfigEnv) -> Option<UserConfig> {
    if env.no_user_config {
        return None;
    }
    let cfg_path = user_config_path_with(env)?;
    let parent = cfg_path.parent()?;
    if let Ok(pmeta) = std::fs::symlink_metadata(parent) {
        if is_symlink_or_reparse(&pmeta) || !pmeta.is_dir() {
            return None;
        }
        #[cfg(unix)]
        if is_untrusted_unix_mode_or_owner(&pmeta) {
            return None;
        }
    }
    let meta = std::fs::symlink_metadata(&cfg_path).ok()?;
    if is_symlink_or_reparse(&meta) || !meta.is_file() || meta.len() > MAX_USER_CONFIG_BYTES {
        return None;
    }
    #[cfg(unix)]
    if is_untrusted_unix_mode_or_owner(&meta) {
        return None;
    }
    let text = std::fs::read_to_string(&cfg_path).ok()?;
    let cfg: UserConfig = serde_json::from_str(&text).ok()?;
    if cfg.format != USER_CONFIG_FORMAT {
        return None;
    }
    Some(cfg)
}

/// Performs a locked read-modify-write update on user `config.json`, preserving unrelated sections.
pub(crate) fn update_user_config_with(
    env: &WorkspaceConfigEnv,
    update: impl FnOnce(&mut UserConfig) -> Result<(), String>,
) -> Result<PathBuf, String> {
    let cfg_path = user_config_path_with(env)
        .ok_or_else(|| "could not determine user configuration directory".to_string())?;
    let parent = cfg_path
        .parent()
        .ok_or_else(|| "invalid user configuration path".to_string())?;
    verify_config_location(parent, &cfg_path)?;
    create_private_dir_all(parent).map_err(|e| io_err(parent, e))?;
    let lock_path = parent.join(".config.json.lock");
    let _guard = acquire_user_config_lock(&lock_path)?;
    verify_config_location(parent, &cfg_path)?;

    let mut cfg = if let Ok(meta) = std::fs::symlink_metadata(&cfg_path) {
        if meta.len() <= MAX_USER_CONFIG_BYTES {
            std::fs::read_to_string(&cfg_path)
                .ok()
                .and_then(|s| serde_json::from_str::<UserConfig>(&s).ok())
                .filter(|c| c.format == USER_CONFIG_FORMAT)
                .unwrap_or(UserConfig {
                    format: USER_CONFIG_FORMAT,
                    workspace_dir: None,
                    compute: None,
                })
        } else {
            UserConfig {
                format: USER_CONFIG_FORMAT,
                workspace_dir: None,
                compute: None,
            }
        }
    } else {
        UserConfig {
            format: USER_CONFIG_FORMAT,
            workspace_dir: None,
            compute: None,
        }
    };

    update(&mut cfg)?;

    if cfg.workspace_dir.is_none()
        && cfg
            .compute
            .as_ref()
            .is_none_or(crate::compute::ComputePreferences::is_default)
    {
        if std::fs::symlink_metadata(&cfg_path).is_ok() {
            std::fs::remove_file(&cfg_path).map_err(|e| io_err(&cfg_path, e))?;
        }
        return Ok(cfg_path);
    }

    cfg.format = USER_CONFIG_FORMAT;
    let mut json_text = serde_json::to_string_pretty(&cfg).map_err(|e| e.to_string())?;
    json_text.push('\n');
    write_atomic(&cfg_path, json_text.as_bytes()).map_err(|e| io_err(&cfg_path, e))?;
    Ok(cfg_path)
}

/// Reads and validates the configured workspace folder from user `config.json`, failing closed to `None` on invalid/untrusted input.
pub fn read_configured_workspace_with(env: &WorkspaceConfigEnv) -> Option<PathBuf> {
    let cfg = read_user_config_raw(env)?;
    let raw_dir = cfg
        .workspace_dir
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())?;
    validate_workspace_dir_with(Path::new(raw_dir), env).ok()
}

/// Validates and atomically writes (or clears, when `None`) the user's configured workspace directory in `config.json`,
/// preserving existing unrelated sections such as compute preferences.
pub fn write_configured_workspace_with(
    env: &WorkspaceConfigEnv,
    workspace_dir: Option<&Path>,
) -> Result<PathBuf, String> {
    let validated = match workspace_dir {
        Some(dir) => Some(
            validate_workspace_dir_with(dir, env)?
                .to_string_lossy()
                .into_owned(),
        ),
        None => None,
    };
    update_user_config_with(env, |cfg| {
        cfg.workspace_dir = validated;
        Ok(())
    })
}

/// Convenience wrapper for [`write_configured_workspace_with`] using [`WorkspaceConfigEnv::detect`].
pub fn write_configured_workspace(workspace_dir: Option<&Path>) -> Result<PathBuf, String> {
    write_configured_workspace_with(&WorkspaceConfigEnv::detect(), workspace_dir)
}

/// Resolves the workspace root with strict precedence (`NYX_WORKSPACE` -> `config.json` -> `~/Documents/nyx`)
/// alongside which source won.
pub fn resolve_workspace_root_with(env: &WorkspaceConfigEnv) -> (PathBuf, WorkspaceSource) {
    if let Some(p) = env
        .nyx_workspace_env
        .as_ref()
        .filter(|p| !p.as_os_str().is_empty())
    {
        return (p.clone(), WorkspaceSource::Env);
    }
    if let Some(p) = read_configured_workspace_with(env) {
        return (p, WorkspaceSource::Config);
    }
    let fallback = env
        .home
        .as_ref()
        .map(|h| h.join("Documents").join("nyx"))
        .unwrap_or_else(|| PathBuf::from("nyx"));
    (fallback, WorkspaceSource::Default)
}

/// Resolves the active workspace folder using [`WorkspaceConfigEnv::detect`].
pub fn resolve_workspace_root() -> PathBuf {
    resolve_workspace_root_with(&WorkspaceConfigEnv::detect()).0
}

/// Resolves the active workspace folder and its source using [`WorkspaceConfigEnv::detect`].
pub fn resolve_workspace_root_with_source() -> (PathBuf, WorkspaceSource) {
    resolve_workspace_root_with(&WorkspaceConfigEnv::detect())
}

impl Workspace {
    /// Opens (and creates) the workspace folder; a missing or unreadable `workspace.json` gives the default settings.
    pub fn open(root: &Path) -> Result<Workspace, String> {
        create_private_dir_all(root).map_err(|e| io_err(root, e))?;
        let settings = std::fs::read_to_string(root.join("workspace.json"))
            .ok()
            .and_then(|t| serde_json::from_str(&t).ok())
            .unwrap_or_default();
        Ok(Workspace {
            root: root.to_path_buf(),
            settings,
        })
    }

    pub fn save_settings(&self) -> Result<(), String> {
        let p = self.root.join("workspace.json");
        write_atomic(
            &p,
            serde_json::to_string_pretty(&self.settings)
                .map_err(|e| e.to_string())?
                .as_bytes(),
        )
        .map_err(|e| io_err(&p, e))
    }

    /// Every workflow folder with a readable manifest under `<workspace>/workflows/`, newest id first. Only `workflow.json` is read.
    pub fn list(&self) -> Vec<Entry> {
        let wf_root = crate::flow::workflows_root(&self.root);
        let Ok(rd) = std::fs::read_dir(&wf_root) else {
            return vec![];
        };
        let mut v: Vec<Entry> = rd
            .filter_map(|e| e.ok())
            .filter(|e| e.path().join("workflow.json").is_file())
            .filter_map(|e| {
                let text = std::fs::read_to_string(e.path().join("workflow.json")).ok()?;
                let wf: Workflow = serde_json::from_str(&text).ok()?;
                Some(Entry { dir: e.path(), wf })
            })
            .collect();
        v.sort_by(|a, b| b.wf.id.cmp(&a.wf.id));
        v
    }

    pub fn policy_path(&self) -> PathBuf {
        self.root.join("nyx-workspace.toml")
    }

    pub fn load_policy(&self) -> Result<Option<WorkspacePolicy>, String> {
        let p = self.policy_path();
        if !p.is_file() {
            return Ok(None);
        }
        let text = std::fs::read_to_string(&p).map_err(|e| io_err(&p, e))?;
        WorkspacePolicy::parse_toml(&text).map(Some)
    }

    pub fn save_policy(&self, policy: &WorkspacePolicy) -> Result<(), String> {
        let p = self.policy_path();
        create_private_dir_all(&self.root).map_err(|e| io_err(&self.root, e))?;
        write_atomic(&p, policy.to_toml().as_bytes()).map_err(|e| io_err(&p, e))
    }

    /// Recursively totals bytes under `<workspace>` (skipping symlinks).
    pub fn disk_usage_bytes(&self) -> u64 {
        dir_bytes_recursive(&self.root)
    }

    pub fn find(&self, id: &str) -> Option<Entry> {
        self.list().into_iter().find(|e| e.wf.id == id)
    }

    /// Dashboard sections for `entries` at time `now`:
    /// * *running*: the ids in `running`, always shown first;
    /// * *recent*: pinned (always, up to the cap) then not-done workflows touched within `hide_after_days`, newest first, up to
    ///   `dashboard_cap` in all; the oldest unpinned fall to *earlier*;
    /// * *earlier*: everything else, including workflows marked done. Viewing never counts as touching.
    pub fn sections(&self, entries: &[Entry], running: &[String], now: i64) -> Sections {
        let s = &self.settings;
        let window = s.hide_after_days as i64 * 86_400;
        let mut sec = Sections::default();
        let mut cand: Vec<usize> = vec![];
        for (i, e) in entries.iter().enumerate() {
            if running.contains(&e.wf.id) {
                sec.running.push(i);
            } else if e.wf.pinned
                || (e.wf.status == Status::Active && now - e.wf.touched_secs() <= window)
            {
                cand.push(i);
            } else {
                sec.earlier.push(i);
            }
        }
        // pinned first, then by recency, then wf.id descending for deterministic order on equal timestamps
        cand.sort_by(|&a, &b| {
            (
                !entries[a].wf.pinned,
                std::cmp::Reverse(entries[a].wf.touched_secs()),
                std::cmp::Reverse(entries[a].wf.id.as_str()),
            )
                .cmp(&(
                    !entries[b].wf.pinned,
                    std::cmp::Reverse(entries[b].wf.touched_secs()),
                    std::cmp::Reverse(entries[b].wf.id.as_str()),
                ))
        });
        let room = s.dashboard_cap.saturating_sub(sec.running.len());
        let (keep, fall) = cand.split_at(room.min(cand.len()));
        sec.recent = keep.to_vec();
        sec.earlier.extend_from_slice(fall);
        sec.earlier.sort_by(|&a, &b| {
            (
                std::cmp::Reverse(entries[a].wf.touched_secs()),
                std::cmp::Reverse(entries[a].wf.id.as_str()),
            )
                .cmp(&(
                    std::cmp::Reverse(entries[b].wf.touched_secs()),
                    std::cmp::Reverse(entries[b].wf.id.as_str()),
                ))
        });
        sec
    }

    /// Removes heavy `blobs/<rid>.h5` files (keeping `.log`, `.analyses.json`, `specs/`, and `runs.jsonl`)
    /// according to workspace settings, appending `RunPatch { artifacts: Some(retained) }` under `WorkflowLock`.
    /// Starred runs and every run record are kept. Returns bytes freed.
    pub fn housekeeping(&self, w: &mut WorkflowDir, now: i64) -> Result<u64, String> {
        apply_retention_policy(
            w,
            self.settings.keep_heavy,
            None,
            self.settings.failed_heavy_days,
            now,
        )
    }
}

/// Unified retention enforcer used by `keep_fields_last`, `keep_fields_best_k`, and `Workspace::housekeeping`.
/// Strips only `blobs/<rid>.h5` (preserving `.log`, `.analyses.json`, `specs/`, and `runs.jsonl`),
/// holding `WorkflowLock` and appending `RunPatch { artifacts: Some(retained) }`.
pub fn apply_retention_policy(
    w: &mut WorkflowDir,
    keep_last: Option<usize>,
    keep_best_k: Option<(&str, usize)>,
    failed_older_than_days: Option<u32>,
    now: i64,
) -> Result<u64, String> {
    if keep_last.is_none() && keep_best_k.is_none() && failed_older_than_days.is_none() {
        return Ok(0);
    }
    let mut doomed: Vec<String> = Vec::new();
    let ids: Vec<String> = w.wf.experiments.iter().map(|e| e.id.clone()).collect();
    for eid in ids {
        let (rs, _) = w.runs(&eid);
        let mut protected: std::collections::HashSet<String> = std::collections::HashSet::new();
        for r in &rs {
            if r.star {
                protected.insert(r.id.clone());
            }
        }
        if let Some((metric, k)) = keep_best_k {
            if k > 0 {
                let mut ranked: Vec<(f64, usize, &str)> = rs
                    .iter()
                    .enumerate()
                    .filter(|(_, r)| r.status == RunStatus::Ok)
                    .filter_map(|(idx, r)| {
                        let v = r.metrics.get(metric).copied().filter(|x| x.is_finite())?;
                        Some((v, idx, r.id.as_str()))
                    })
                    .collect();
                ranked.sort_by(|a, b| {
                    b.0.partial_cmp(&a.0)
                        .unwrap_or(std::cmp::Ordering::Equal)
                        .then_with(|| b.1.cmp(&a.1))
                });
                for (_, _, rid) in ranked.into_iter().take(k) {
                    protected.insert(rid.to_string());
                }
            }
        }
        let ok_unstarred: Vec<&crate::runs::RunRecord> = rs
            .iter()
            .filter(|r| {
                r.status == RunStatus::Ok
                    && !r.star
                    && (w.blob_h5(&r.id).is_file()
                        || r.artifacts.iter().any(|a| {
                            a.kind == "result"
                                || a.kind == "fields"
                                || a.path.ends_with(".h5")
                                || a.path.ends_with(".hdf5")
                        }))
            })
            .collect();
        if let Some(n) = keep_last {
            let cut = ok_unstarred.len().saturating_sub(n);
            for r in &ok_unstarred[..cut] {
                if !protected.contains(&r.id) {
                    doomed.push(r.id.clone());
                }
            }
        } else if keep_best_k.is_some() {
            for r in &ok_unstarred {
                if !protected.contains(&r.id) {
                    doomed.push(r.id.clone());
                }
            }
        }
        if let Some(days) = failed_older_than_days {
            for r in &rs {
                if r.status != RunStatus::Ok
                    && !protected.contains(&r.id)
                    && parse_iso(&r.t).is_some_and(|t| now - t > days as i64 * 86_400)
                    && (w.blob_h5(&r.id).is_file()
                        || r.artifacts
                            .iter()
                            .any(|a| a.path.ends_with(".h5") || a.path.ends_with(".hdf5")))
                {
                    doomed.push(r.id.clone());
                }
            }
        }
    }
    doomed.sort();
    doomed.dedup();
    w.strip_runs_h5(&doomed)
}

fn dir_bytes_recursive(path: &Path) -> u64 {
    let Ok(rd) = std::fs::read_dir(path) else {
        return 0;
    };
    let mut sum = 0u64;
    for ent in rd.flatten() {
        let p = ent.path();
        let Ok(meta) = std::fs::symlink_metadata(&p) else {
            continue;
        };
        if meta.file_type().is_symlink() {
            continue;
        }
        if meta.is_file() {
            sum = sum.saturating_add(meta.len());
        } else if meta.is_dir() {
            sum = sum.saturating_add(dir_bytes_recursive(&p));
        }
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flow::tests::{spec_json, tmp};
    use crate::runs::RunRecord;

    fn entry(title: &str, age_days: i64, now: i64) -> Entry {
        let mut wf = Workflow::new(title, "gui");
        wf.touched = iso(now - age_days * 86_400);
        Entry {
            dir: PathBuf::from(title),
            wf,
        }
    }

    #[test]
    fn dashboard_rules_hide_after_three_days_cap_pin_and_never_delete() {
        let now = 1_800_000_000;
        let ws = Workspace {
            root: PathBuf::new(),
            settings: Settings {
                dashboard_cap: 3,
                ..Default::default()
            },
        };
        let mut es = vec![
            entry("fresh", 0, now),
            entry("two days", 2, now),
            entry("old", 10, now),
            entry("done", 0, now),
            entry("pinned old", 40, now),
            entry("third", 1, now),
            entry("running old", 30, now),
        ];
        es[3].wf.status = Status::Done;
        es[4].wf.pinned = true;
        let s = ws.sections(&es, &[es[6].wf.id.clone()], now);
        let names = |v: &[usize]| {
            v.iter()
                .map(|&i| es[i].wf.title.as_str())
                .collect::<Vec<_>>()
        };
        assert_eq!(names(&s.running), ["running old"]);
        // cap 3 with one running leaves room for 2: the pinned one first, then the freshest
        assert_eq!(names(&s.recent), ["pinned old", "fresh"]);
        // everything else is still listed under Earlier
        let mut earlier = names(&s.earlier);
        earlier.sort();
        assert_eq!(earlier, ["done", "old", "third", "two days"]);
        assert_eq!(
            s.running.len() + s.recent.len() + s.earlier.len(),
            es.len(),
            "nothing is dropped"
        );
        // edge: exactly three days is still recent, a second more is not
        let e3 = entry("edge", 3, now);
        assert_eq!(
            ws.sections(std::slice::from_ref(&e3), &[], now)
                .recent
                .len(),
            1
        );
        assert_eq!(ws.sections(&[e3], &[], now + 1).earlier.len(), 1);
    }

    #[test]
    fn the_workspace_lists_manifests_and_keeps_settings() {
        let root = tmp("ws");
        let mut ws = Workspace::open(&root).unwrap();
        assert_eq!(ws.settings.hide_after_days, 3);
        assert_eq!(ws.settings.frequency_unit, "auto");
        let a = WorkflowDir::create(&root, "First", "gui", &spec_json(5e-7, 4)).unwrap();
        std::thread::sleep(std::time::Duration::from_millis(1100));
        let b = WorkflowDir::create(&root, "Second", "gui", &spec_json(6e-7, 4)).unwrap();
        std::fs::create_dir_all(root.join("not-a-workflow")).unwrap();
        let l = ws.list();
        assert_eq!(l.len(), 2);
        assert_eq!(l[0].wf.id, b.wf.id, "newest first");
        assert!(ws.find(&a.wf.id).is_some());
        ws.settings.hide_after_days = 7;
        ws.settings.zoom = 1.5;
        ws.settings.scale_mode = "150%".into();
        ws.settings.open_tabs = vec![a.wf.id.clone()];
        ws.settings.inspector_width = Some(340.0);
        ws.settings.check_updates = false;
        ws.settings.last_update_check_secs = Some(1_760_000_000);
        ws.save_settings().unwrap();
        assert_eq!(Workspace::open(&root).unwrap().settings, ws.settings);
        // an older workspace.json without scale_mode, inspector_width or update fields still loads with defaults
        let legacy = serde_json::json!({ "zoom": 1.25, "theme": "dark" });
        std::fs::write(root.join("workspace.json"), legacy.to_string()).unwrap();
        let reopened = Workspace::open(&root).unwrap();
        assert_eq!(reopened.settings.zoom, 1.25);
        assert_eq!(reopened.settings.scale_mode, "auto");
        assert_eq!(reopened.settings.frequency_unit, "auto");
        assert_eq!(reopened.settings.inspector_width, None);
        assert!(reopened.settings.check_updates);
        assert_eq!(reopened.settings.last_update_check_secs, None);
        assert_eq!(reopened.settings.theme, "dark");
        std::fs::write(root.join("workspace.json"), "{ broken").unwrap();
        assert_eq!(
            Workspace::open(&root).unwrap().settings,
            Settings::default(),
            "a damaged settings file does not stop nyx"
        );
        let _ = std::fs::remove_dir_all(&root);
    }

    #[test]
    fn housekeeping_frees_old_heavy_files_but_keeps_logs_stars_and_records() {
        let root = tmp("hk");
        let mut ws = Workspace::open(&root).unwrap();
        ws.settings.keep_heavy = Some(1);
        let mut d = WorkflowDir::create(&root, "hk", "gui", &spec_json(5e-7, 4)).unwrap();
        let spec = d.read_spec("e1").unwrap();
        for i in 0..3 {
            let r = d
                .record_run(
                    "e1",
                    RunRecord {
                        sec: 0.1,
                        ..Default::default()
                    },
                    &spec,
                )
                .unwrap();
            let dir = d.blobs_dir();
            std::fs::create_dir_all(&dir).unwrap();
            std::fs::write(d.blob_h5(&r.id), vec![0u8; 100]).unwrap();
            std::fs::write(d.blob_log(&r.id), "log").unwrap();
            if i == 0 {
                d.patch_run(
                    "e1",
                    &r.id,
                    crate::runs::RunPatch {
                        star: Some(true),
                        ..Default::default()
                    },
                )
                .unwrap();
            }
        }
        let freed = ws.housekeeping(&mut d, now_secs()).unwrap();
        // 3 runs: run 1 starred (kept), runs 2 and 3 unstarred, newest 1 kept -> run 2's heavy file goes
        assert_eq!(freed, 100);
        let (rs, _) = d.runs("e1");
        assert_eq!(rs.len(), 3);
        assert!(!d.blob_h5(&rs[1].id).exists());
        assert!(d.blob_log(&rs[1].id).exists());
        assert!(d.blob_h5(&rs[0].id).exists());
        assert!(d.blob_h5(&rs[2].id).exists());
        let _ = std::fs::remove_dir_all(&root);
    }

    #[test]
    fn equal_timestamp_sections_sort_deterministically_by_id() {
        let now = 1_800_000_000;
        let ws = Workspace {
            root: PathBuf::new(),
            settings: Settings {
                dashboard_cap: 10,
                ..Default::default()
            },
        };
        let mut a = entry("A", 0, now);
        a.wf.id = "0000001aa".into();
        let mut b = entry("B", 0, now);
        b.wf.id = "0000002bb".into();
        let mut c = entry("C", 10, now);
        c.wf.id = "0000003cc".into();
        let mut d = entry("D", 10, now);
        d.wf.id = "0000004dd".into();
        let s = ws.sections(&[a, b, c, d], &[], now);
        assert_eq!(s.recent, [1, 0]);
        assert_eq!(s.earlier, [3, 2]);
    }

    #[cfg(unix)]
    #[test]
    fn workspace_open_and_save_settings_adapt_private_and_shared_modes() {
        use std::os::unix::fs::PermissionsExt;
        let _lock = crate::util::tests::perm_env_lock();
        let _env = crate::util::tests::EnvVarGuard::set("NYX_SHARED_GROUP", None);

        let base = std::env::temp_dir().join(format!("nyx-store-ws-modes-{}", random_token()));
        create_private_dir_all(&base).unwrap();

        let personal = base.join("personal");
        let ws_p = Workspace::open(&personal).unwrap();
        ws_p.save_settings().unwrap();
        assert_eq!(
            std::fs::metadata(&personal).unwrap().permissions().mode() & 0o7777,
            0o700
        );
        assert_eq!(
            std::fs::metadata(personal.join("workspace.json"))
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o600
        );

        let shared_parent = base.join("shared_parent");
        std::fs::create_dir(&shared_parent).unwrap();
        std::fs::set_permissions(&shared_parent, std::fs::Permissions::from_mode(0o2770)).unwrap();
        let shared = shared_parent.join("ws");
        let ws_s = Workspace::open(&shared).unwrap();
        ws_s.save_settings().unwrap();
        assert_eq!(
            std::fs::metadata(&shared).unwrap().permissions().mode() & 0o7777,
            0o2770
        );
        assert_eq!(
            std::fs::metadata(shared.join("workspace.json"))
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o660
        );

        let _ = std::fs::remove_dir_all(&base);
    }

    fn sandbox_env(root: &Path) -> WorkspaceConfigEnv {
        let home = root.join("home");
        WorkspaceConfigEnv {
            is_windows: cfg!(target_os = "windows"),
            is_macos: cfg!(target_os = "macos"),
            home: Some(home.clone()),
            appdata: Some(home.join("AppData").join("Roaming")),
            local_appdata: Some(home.join("AppData").join("Local")),
            program_files: Some(root.join("ProgramFiles")),
            program_data: Some(root.join("ProgramData")),
            system_root: Some(root.join("Windows")),
            xdg_config_home: Some(home.join(".config")),
            temp_dir: Some(root.join("tmp")),
            nyx_workspace_env: None,
            no_user_config: false,
        }
    }

    #[test]
    fn user_config_path_follows_os_conventions_and_xdg_absoluteness() {
        let slash = |p: Option<PathBuf>| p.map(|x| x.to_string_lossy().replace('\\', "/"));
        let win = WorkspaceConfigEnv {
            is_windows: true,
            appdata: Some(PathBuf::from("C:/Users/alice/AppData/Roaming")),
            home: Some(PathBuf::from("C:/Users/alice")),
            ..Default::default()
        };
        assert_eq!(
            slash(user_config_path_with(&win)),
            Some("C:/Users/alice/AppData/Roaming/nyx/config.json".to_string())
        );

        let mac = WorkspaceConfigEnv {
            is_macos: true,
            home: Some(PathBuf::from("/Users/alice")),
            ..Default::default()
        };
        assert_eq!(
            slash(user_config_path_with(&mac)),
            Some("/Users/alice/Library/Application Support/nyx/config.json".to_string())
        );

        let lin_abs_xdg = WorkspaceConfigEnv {
            home: Some(PathBuf::from("/home/alice")),
            xdg_config_home: Some(PathBuf::from("/custom/xdg")),
            ..Default::default()
        };
        assert_eq!(
            slash(user_config_path_with(&lin_abs_xdg)),
            Some("/custom/xdg/nyx/config.json".to_string())
        );

        let lin_rel_xdg = WorkspaceConfigEnv {
            home: Some(PathBuf::from("/home/alice")),
            xdg_config_home: Some(PathBuf::from("relative/xdg")),
            ..Default::default()
        };
        assert_eq!(
            slash(user_config_path_with(&lin_rel_xdg)),
            Some("/home/alice/.config/nyx/config.json".to_string())
        );
    }

    #[test]
    fn workspace_resolution_precedence_config_roundtrip_and_no_user_config() {
        let root = tmp("cfg_prec");
        let mut env = sandbox_env(&root);
        let default_ws = env.home.as_ref().unwrap().join("Documents").join("nyx");
        assert_eq!(
            resolve_workspace_root_with(&env),
            (default_ws.clone(), WorkspaceSource::Default)
        );

        let custom = root.join("projects").join("photonics");
        let cfg_p = write_configured_workspace_with(&env, Some(&custom)).unwrap();
        assert!(cfg_p.is_file());
        assert_eq!(
            resolve_workspace_root_with(&env),
            (custom.clone(), WorkspaceSource::Config)
        );

        // Forward compatibility: extra fields in config.json are tolerated.
        std::fs::write(
            &cfg_p,
            serde_json::json!({
                "format": 1,
                "workspace_dir": custom.to_string_lossy(),
                "future_setting": 42
            })
            .to_string(),
        )
        .unwrap();
        assert_eq!(
            resolve_workspace_root_with(&env),
            (custom.clone(), WorkspaceSource::Config)
        );

        // NYX_NO_USER_CONFIG disables config.json.
        env.no_user_config = true;
        assert_eq!(
            resolve_workspace_root_with(&env),
            (default_ws.clone(), WorkspaceSource::Default)
        );
        env.no_user_config = false;

        // Empty NYX_WORKSPACE is ignored; non-empty overrides config.json.
        env.nyx_workspace_env = Some(PathBuf::new());
        assert_eq!(
            resolve_workspace_root_with(&env),
            (custom, WorkspaceSource::Config)
        );
        let override_ws = root.join("env_ws");
        env.nyx_workspace_env = Some(override_ws.clone());
        assert_eq!(
            resolve_workspace_root_with(&env),
            (override_ws, WorkspaceSource::Env)
        );
        env.nyx_workspace_env = None;

        // Clearing config reverts to Default.
        write_configured_workspace_with(&env, None).unwrap();
        assert!(!cfg_p.exists());
        assert_eq!(
            resolve_workspace_root_with(&env),
            (default_ws, WorkspaceSource::Default)
        );

        let _ = std::fs::remove_dir_all(&root);
    }

    #[test]
    fn workspace_config_rejects_poison_install_and_symlink_paths_on_write_and_read() {
        let root = tmp("cfg_poison");
        let env = sandbox_env(&root);
        let home = env.home.as_ref().unwrap();
        std::fs::create_dir_all(home.join("Documents")).unwrap();
        std::fs::create_dir_all(env.temp_dir.as_ref().unwrap()).unwrap();

        for bad in [
            PathBuf::from("relative/ws"),
            home.clone(),
            home.join("Documents"),
            env.appdata.clone().unwrap(),
            env.local_appdata.clone().unwrap(),
            env.program_files.clone().unwrap(),
            env.temp_dir.clone().unwrap(),
        ] {
            assert!(
                validate_workspace_dir_with(&bad, &env).is_err(),
                "should reject poison path {}",
                bad.display()
            );
            assert!(write_configured_workspace_with(&env, Some(&bad)).is_err());
        }

        // Reject existing nyx install root.
        let inst = root.join("nyx_inst");
        std::fs::create_dir_all(&inst).unwrap();
        std::fs::write(inst.join("install-manifest.json"), "{}").unwrap();
        assert!(validate_workspace_dir_with(&inst, &env).is_err());

        // Symlinked workspace target must be rejected on both write and read (fail closed).
        let target = root.join("real_target");
        std::fs::create_dir_all(&target).unwrap();
        let link = root.join("sym_ws");
        #[cfg(unix)]
        std::os::unix::fs::symlink(&target, &link).unwrap();
        #[cfg(windows)]
        {
            let st = std::process::Command::new("cmd")
                .args(["/C", "mklink", "/J"])
                .arg(&link)
                .arg(&target)
                .output()
                .unwrap();
            assert!(
                st.status.success(),
                "mklink failed: {}",
                String::from_utf8_lossy(&st.stdout)
            );
        }
        assert!(validate_workspace_dir_with(&link, &env).is_err());

        let cfg_p = user_config_path_with(&env).unwrap();
        std::fs::create_dir_all(cfg_p.parent().unwrap()).unwrap();
        std::fs::write(
            &cfg_p,
            serde_json::json!({ "format": 1, "workspace_dir": link.to_string_lossy() }).to_string(),
        )
        .unwrap();
        assert_eq!(
            read_configured_workspace_with(&env),
            None,
            "tampered config must fail closed"
        );

        // Wrong format version must also fail closed.
        std::fs::write(
            &cfg_p,
            serde_json::json!({ "format": 99, "workspace_dir": target.to_string_lossy() })
                .to_string(),
        )
        .unwrap();
        assert_eq!(read_configured_workspace_with(&env), None);

        let _ = std::fs::remove_dir_all(&root);
    }

    #[test]
    fn compute_and_workspace_config_rmw_preserve_each_other() {
        use crate::compute::{
            read_compute_preferences_with, write_compute_preferences_with, ComputeMode,
            ComputePreferences,
        };

        let root = tmp("cfg_rmw");
        let mut env = sandbox_env(&root);
        let custom = root.join("projects").join("photonics");
        let cfg_p = write_configured_workspace_with(&env, Some(&custom)).unwrap();

        let prefs = ComputePreferences {
            mode: ComputeMode::Interactive,
            max_threads: Some(6),
            max_concurrent_solves: Some(2),
            factor_threads: None,
            calibration: None,
        };
        write_compute_preferences_with(&env, Some(&prefs)).unwrap();
        assert_eq!(read_configured_workspace_with(&env), Some(custom.clone()));
        assert_eq!(read_compute_preferences_with(&env), Some(prefs.clone()));

        // Clearing workspace_dir MUST preserve compute preferences in config.json.
        write_configured_workspace_with(&env, None).unwrap();
        assert!(cfg_p.exists());
        assert_eq!(read_configured_workspace_with(&env), None);
        assert_eq!(read_compute_preferences_with(&env), Some(prefs));

        // NYX_NO_USER_CONFIG suppresses both workspace and compute reads.
        env.no_user_config = true;
        assert_eq!(read_compute_preferences_with(&env), None);
        env.no_user_config = false;

        // Clearing compute when workspace_dir is already None removes config.json cleanly.
        write_compute_preferences_with(&env, None).unwrap();
        assert!(!cfg_p.exists());

        let _ = std::fs::remove_dir_all(&root);
    }
}
