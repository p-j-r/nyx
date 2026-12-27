// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Hermetic multi-scope installation discovery and PATH shadowing analysis.

use crate::bundle::exe_filename;
use crate::manifest::{discover_manifest_from_root, InstallManifest, InstallScope, TargetOs};
use crate::platform::windows::{expand_windows_env_vars, norm_win_path};
use crate::platform::{HostPaths, PlatformBackend};
use crate::safety::normalize_lexical;
use nyx_connect::installs::{scan_path_binaries, BinaryOrigin, DetectedBinary};
use std::collections::BTreeSet;
use std::ffi::OsString;
use std::path::{Path, PathBuf};

#[derive(Clone, Debug)]
pub struct DiscoveredInstall {
    pub scope: InstallScope,
    pub install_root: PathBuf,
    pub bin_dir: PathBuf,
    pub manifest: Option<InstallManifest>,
    pub version: Option<String>,
}

#[derive(Clone, Debug, Default)]
pub struct ShadowReport {
    pub detected: Vec<DetectedBinary>,
    pub shadowing: Vec<DetectedBinary>,
    pub shadowed_by_system_hive: bool,
}

fn path_cmp_key(os: TargetOs, p: &Path) -> String {
    let norm = normalize_lexical(p);
    if os == TargetOs::Windows {
        norm_win_path(&norm.to_string_lossy())
    } else {
        norm.to_string_lossy().trim_end_matches('/').to_string()
    }
}

fn current_exe_install_root(exe: &Path) -> Option<PathBuf> {
    let bin_dir = exe.parent()?;
    let parent = bin_dir.parent()?;
    if parent.file_name().and_then(|n| n.to_str()) == Some("Contents") {
        parent.parent().map(Path::to_path_buf)
    } else {
        Some(parent.to_path_buf())
    }
}

fn looks_like_source_or_cargo_dir(root: &Path, paths: &HostPaths, os: TargetOs) -> bool {
    if root.join(".git").exists()
        || root.join(".wot-ws").exists()
        || root.join("Cargo.toml").is_file()
    {
        return true;
    }
    let key = path_cmp_key(os, root);
    if let Some(ch) = &paths.cargo_home {
        if path_cmp_key(os, ch) == key {
            return true;
        }
    }
    if let Some(h) = &paths.home {
        if path_cmp_key(os, &h.join(".cargo")) == key {
            return true;
        }
    }
    false
}

/// Discovers existing nyx installations across explicit `--prefix`, `current_exe` parent,
/// User and System default roots, and Windows Add/Remove Programs (`InstallLocation`).
pub fn discover_all_installations(
    prefix: Option<&Path>,
    current_exe: Option<&Path>,
    backend: &dyn PlatformBackend,
    paths: &HostPaths,
) -> Vec<DiscoveredInstall> {
    let os = backend.os();
    let mut candidates: Vec<(InstallScope, PathBuf)> = Vec::new();
    if let Some(p) = prefix {
        let root = if os == TargetOs::Macos && p.extension().and_then(|e| e.to_str()) != Some("app")
        {
            p.join("Nyx.app")
        } else {
            p.to_path_buf()
        };
        candidates.push((InstallScope::Custom, root));
    }
    if let Some(exe) = current_exe {
        if let Some(root) = current_exe_install_root(exe) {
            candidates.push((InstallScope::User, root));
        }
    }
    if let Ok(def_user) = backend.default_install_root(InstallScope::User, paths) {
        candidates.push((InstallScope::User, def_user));
    }
    if let Ok(def_sys) = backend.default_install_root(InstallScope::System, paths) {
        candidates.push((InstallScope::System, def_sys));
    }
    candidates.extend(backend.discover_registry_install_roots(paths));

    let mut seen = BTreeSet::new();
    let mut out = Vec::new();

    for (hint_scope, root) in candidates {
        let key = path_cmp_key(os, &root);
        if !seen.insert(key) {
            continue;
        }
        let lp = backend.resolve_layout(&root, hint_scope, paths);
        let manifest_opt = std::fs::read_to_string(&lp.manifest_path)
            .ok()
            .and_then(|t| serde_json::from_str::<InstallManifest>(&t).ok())
            .or_else(|| {
                discover_manifest_from_root(os, hint_scope, &root, paths.home.as_deref())
                    .and_then(|p| std::fs::read_to_string(p).ok())
                    .and_then(|t| serde_json::from_str::<InstallManifest>(&t).ok())
            });

        if let Some(m) = manifest_opt {
            out.push(DiscoveredInstall {
                scope: m.scope,
                install_root: PathBuf::from(&m.install_root),
                bin_dir: PathBuf::from(&m.bin_dir),
                version: Some(m.nyx_version.clone()),
                manifest: Some(m),
            });
            continue;
        }

        // Unmanifested legacy install check strictly at known default/ARP/explicit roots, never cargo/git dirs.
        if !looks_like_source_or_cargo_dir(&root, paths, os) {
            let nyx_bin = lp.bin_dir.join(exe_filename("nyx", os));
            if nyx_bin.is_file() {
                out.push(DiscoveredInstall {
                    scope: hint_scope,
                    install_root: lp.install_root,
                    bin_dir: lp.bin_dir,
                    manifest: None,
                    version: None,
                });
            }
        }
    }

    out
}

fn scope_str(scope: InstallScope) -> &'static str {
    match scope {
        InstallScope::User => "user",
        InstallScope::System => "system",
        InstallScope::Custom => "custom",
    }
}

/// Scans `PATH` (including Windows HKLM-before-HKCU precedence when available) to detect
/// binaries that shadow `target_bin_dir`.
pub fn analyze_path_conflicts(
    target_bin_dir: &Path,
    target_scope: InstallScope,
    installs: &[DiscoveredInstall],
    backend: &dyn PlatformBackend,
    paths: &HostPaths,
) -> ShadowReport {
    let os = backend.os();
    let exe_name = exe_filename("nyx", os);
    let mut managed_bins: Vec<(&'static str, PathBuf)> = installs
        .iter()
        .map(|inst| (scope_str(inst.scope), inst.bin_dir.clone()))
        .collect();
    managed_bins.push((scope_str(target_scope), target_bin_dir.to_path_buf()));

    let mut sys_dirs_keys = BTreeSet::new();
    let effective_path: OsString = if os == TargetOs::Windows {
        if let Some((hklm_raw, hkcu_raw)) = backend.read_split_system_user_paths(paths) {
            let mut dirs = Vec::new();
            for raw_seg in hklm_raw.split(';').map(str::trim).filter(|s| !s.is_empty()) {
                let expanded = PathBuf::from(expand_windows_env_vars(raw_seg, paths));
                sys_dirs_keys.insert(path_cmp_key(os, &expanded));
                dirs.push(expanded);
            }
            for raw_seg in hkcu_raw.split(';').map(str::trim).filter(|s| !s.is_empty()) {
                let expanded = PathBuf::from(expand_windows_env_vars(raw_seg, paths));
                dirs.push(expanded);
            }
            if let Some(p_env) = &paths.path_env {
                for seg in std::env::split_paths(p_env) {
                    if !seg.as_os_str().is_empty() && !dirs.contains(&seg) {
                        dirs.push(seg);
                    }
                }
            }
            std::env::join_paths(dirs).unwrap_or_default()
        } else {
            paths.path_env.clone().unwrap_or_default()
        }
    } else {
        paths.path_env.clone().unwrap_or_default()
    };

    let detected = scan_path_binaries(
        &effective_path,
        &exe_name,
        paths.home.as_deref(),
        paths.cargo_home.as_deref(),
        &managed_bins,
    );

    let target_bin_key = target_bin_dir
        .canonicalize()
        .map(|p| path_cmp_key(os, &p))
        .unwrap_or_else(|_| path_cmp_key(os, target_bin_dir));
    let target_raw_key = path_cmp_key(os, target_bin_dir);

    let target_idx = detected
        .iter()
        .find(|d| {
            let dk = d
                .canonical_path
                .parent()
                .map(|p| path_cmp_key(os, p))
                .unwrap_or_default();
            let rk = d
                .path
                .parent()
                .map(|p| path_cmp_key(os, p))
                .unwrap_or_default();
            dk == target_bin_key || rk == target_raw_key
        })
        .and_then(|d| d.path_index);

    let mut shadowing = Vec::new();
    let mut shadowed_by_system_hive = false;

    for bin in &detected {
        let Some(idx) = bin.path_index else {
            continue;
        };
        let bk = bin
            .canonical_path
            .parent()
            .map(|p| path_cmp_key(os, p))
            .unwrap_or_default();
        let brk = bin
            .path
            .parent()
            .map(|p| path_cmp_key(os, p))
            .unwrap_or_default();
        if bk == target_bin_key || brk == target_raw_key {
            continue;
        }
        // Shadows if it sits ahead of target on PATH, or if target isn't on PATH yet and another entry is.
        let precedes_target = match target_idx {
            Some(ti) => idx < ti,
            None => {
                // On Windows, if installing User and target will be appended to HKCU, any entry already in HKLM or HKCU precedes it.
                // On Unix, ~/.local/bin is prepended to PATH, so only warn about entries already ahead or note cargo install.
                os == TargetOs::Windows
                    || matches!(
                        bin.origin,
                        BinaryOrigin::CargoInstall
                            | BinaryOrigin::CargoBuildTree
                            | BinaryOrigin::Installed { .. }
                    )
            }
        };
        if precedes_target {
            if os == TargetOs::Windows
                && target_scope != InstallScope::System
                && sys_dirs_keys.contains(&brk)
            {
                shadowed_by_system_hive = true;
            }
            shadowing.push(bin.clone());
        }
    }

    ShadowReport {
        detected,
        shadowing,
        shadowed_by_system_hive,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn source_dir_guard_recognizes_wot_ws_without_git() {
        let root = std::env::temp_dir().join(format!("nyx-install-wot-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let wot_root = root.join("wot_only");
        let empty_root = root.join("plain_prefix");
        std::fs::create_dir_all(wot_root.join(".wot-ws")).unwrap();
        std::fs::create_dir_all(&empty_root).unwrap();

        let sandbox = root.join("sandbox");
        let paths = HostPaths::sandboxed(&sandbox, TargetOs::Linux);
        assert!(looks_like_source_or_cargo_dir(
            &wot_root,
            &paths,
            TargetOs::Linux
        ));
        assert!(looks_like_source_or_cargo_dir(
            &wot_root,
            &HostPaths::sandboxed(&sandbox, TargetOs::Windows),
            TargetOs::Windows
        ));
        assert!(!looks_like_source_or_cargo_dir(
            &empty_root,
            &paths,
            TargetOs::Linux
        ));

        let _ = std::fs::remove_dir_all(&root);
    }
}
