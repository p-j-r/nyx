// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Binary discovery and origin classification (`Installed`, `CargoBuildTree`, `CargoInstall`, `Other`)
//! shared by `nyx`, `nyx-connect`, and `nyx-install`.

use crate::{is_cargo_build_tree, plain_path};
use std::collections::BTreeSet;
use std::ffi::OsStr;
use std::path::{Path, PathBuf};

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum BinaryOrigin {
    Installed { scope: String },
    CargoBuildTree,
    CargoInstall,
    Other,
}

impl BinaryOrigin {
    pub fn label(&self) -> String {
        match self {
            Self::Installed { scope } => format!("Installed ({scope})"),
            Self::CargoBuildTree => "Local build".to_string(),
            Self::CargoInstall => "Cargo install".to_string(),
            Self::Other => "Standalone".to_string(),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DetectedBinary {
    pub path: PathBuf,
    pub canonical_path: PathBuf,
    pub origin: BinaryOrigin,
    pub path_index: Option<usize>,
}

fn norm_path_key(p: &Path) -> String {
    let s = plain_path(p.to_path_buf())
        .to_string_lossy()
        .replace('\\', "/");
    let trimmed = if s.len() > 1 && !(cfg!(windows) && s.len() == 3 && s.ends_with(":/")) {
        s.trim_end_matches('/')
    } else {
        s.as_str()
    };
    if cfg!(windows) {
        trimmed.to_ascii_lowercase()
    } else {
        trimmed.to_string()
    }
}

fn cargo_bin_dirs(home: Option<&Path>, cargo_home: Option<&Path>) -> Vec<PathBuf> {
    let mut dirs = Vec::new();
    if let Some(ch) = cargo_home.filter(|p| !p.as_os_str().is_empty()) {
        dirs.push(ch.join("bin"));
    }
    if let Some(h) = home.filter(|p| !p.as_os_str().is_empty()) {
        let def = h.join(".cargo").join("bin");
        if !dirs.iter().any(|d| norm_path_key(d) == norm_path_key(&def)) {
            dirs.push(def);
        }
    }
    dirs
}

/// True when `exe` sits in `$CARGO_HOME/bin` or `~/.cargo/bin`.
pub fn is_cargo_install_bin(exe: &Path, home: Option<&Path>, cargo_home: Option<&Path>) -> bool {
    let Some(parent) = exe.parent() else {
        return false;
    };
    let pk = norm_path_key(parent);
    let canon_pk = parent
        .canonicalize()
        .map(|p| norm_path_key(&p))
        .unwrap_or_else(|_| pk.clone());
    cargo_bin_dirs(home, cargo_home).into_iter().any(|d| {
        let dk = norm_path_key(&d);
        let canon_dk = d
            .canonicalize()
            .map(|p| norm_path_key(&p))
            .unwrap_or_else(|_| dk.clone());
        pk == dk || pk == canon_dk || canon_pk == dk || canon_pk == canon_dk
    })
}

/// Classifies `exe` against known managed install `bin_dir` entries, cargo build trees, and cargo install bins.
pub fn classify_binary(
    exe: &Path,
    home: Option<&Path>,
    cargo_home: Option<&Path>,
    managed_bins: &[(&str, PathBuf)],
) -> BinaryOrigin {
    let canon = exe
        .canonicalize()
        .map(plain_path)
        .unwrap_or_else(|_| plain_path(exe.to_path_buf()));
    let canon_parent = canon.parent().map(norm_path_key);
    let raw_parent = exe.parent().map(norm_path_key);

    for (scope, bin_dir) in managed_bins {
        let bk = norm_path_key(bin_dir);
        let canon_bk = bin_dir
            .canonicalize()
            .map(|p| norm_path_key(&p))
            .unwrap_or_else(|_| bk.clone());
        if canon_parent
            .as_ref()
            .is_some_and(|p| *p == bk || *p == canon_bk)
            || raw_parent
                .as_ref()
                .is_some_and(|p| *p == bk || *p == canon_bk)
        {
            return BinaryOrigin::Installed {
                scope: (*scope).to_string(),
            };
        }
    }

    if is_cargo_build_tree(&canon) || is_cargo_build_tree(exe) {
        return BinaryOrigin::CargoBuildTree;
    }
    if is_cargo_install_bin(&canon, home, cargo_home) || is_cargo_install_bin(exe, home, cargo_home)
    {
        return BinaryOrigin::CargoInstall;
    }
    BinaryOrigin::Other
}

fn manifest_scope_for_root(manifest_path: &Path, expected_root: Option<&Path>) -> Option<String> {
    let text = std::fs::read_to_string(manifest_path).ok()?;
    let val: serde_json::Value = serde_json::from_str(&text).ok()?;
    if let Some(exp) = expected_root {
        let root_str = val.get("install_root")?.as_str()?;
        if norm_path_key(Path::new(root_str)) != norm_path_key(exp) {
            return None;
        }
    }
    Some(
        val.get("scope")
            .and_then(|v| v.as_str())
            .unwrap_or("user")
            .to_string(),
    )
}

/// Classifies a running executable without needing an external list of discovered installs,
/// inspecting sibling/external `install-manifest.json` receipts when present.
pub fn classify_current_exe(
    exe: &Path,
    home: Option<&Path>,
    cargo_home: Option<&Path>,
) -> BinaryOrigin {
    let canon = exe
        .canonicalize()
        .map(plain_path)
        .unwrap_or_else(|_| plain_path(exe.to_path_buf()));

    if let Some(bin_dir) = canon.parent() {
        if let Some(parent) = bin_dir.parent() {
            if parent.file_name().and_then(|n| n.to_str()) == Some("Contents") {
                if let Some(app_root) = parent.parent() {
                    let mut cands = Vec::new();
                    if let Some(p) = app_root.parent() {
                        cands.push(p.join(".nyx-install").join("install-manifest.json"));
                    }
                    if let Some(h) = home {
                        cands.push(
                            h.join("Library")
                                .join("Application Support")
                                .join("nyx")
                                .join("install")
                                .join("install-manifest.json"),
                        );
                    }
                    cands.push(PathBuf::from(
                        "/Library/Application Support/nyx/install/install-manifest.json",
                    ));
                    for c in cands {
                        if let Some(scope) = manifest_scope_for_root(&c, Some(app_root)) {
                            return BinaryOrigin::Installed { scope };
                        }
                    }
                }
            } else {
                let direct = parent.join("install-manifest.json");
                if let Some(scope) = manifest_scope_for_root(&direct, None) {
                    return BinaryOrigin::Installed { scope };
                }
            }
        }
    }

    classify_binary(&canon, home, cargo_home, &[])
}

/// Scans `path_env` in exact precedence order for `exe_name` (deduplicating by canonical path),
/// and appends `$CARGO_HOME/bin/<exe_name>` / `~/.cargo/bin/<exe_name>` if present outside `PATH`.
pub fn scan_path_binaries(
    path_env: &OsStr,
    exe_name: &str,
    home: Option<&Path>,
    cargo_home: Option<&Path>,
    managed_bins: &[(&str, PathBuf)],
) -> Vec<DetectedBinary> {
    let mut out = Vec::new();
    let mut seen = BTreeSet::new();

    for (idx, dir) in std::env::split_paths(path_env).enumerate() {
        if dir.as_os_str().is_empty() {
            continue;
        }
        let cand = dir.join(exe_name);
        if !cand.is_file() {
            continue;
        }
        let canon = cand
            .canonicalize()
            .map(plain_path)
            .unwrap_or_else(|_| plain_path(cand.clone()));
        let key = norm_path_key(&canon);
        if !seen.insert(key) {
            continue;
        }
        let origin = classify_binary(&cand, home, cargo_home, managed_bins);
        out.push(DetectedBinary {
            path: plain_path(cand),
            canonical_path: canon,
            origin,
            path_index: Some(idx),
        });
    }

    for cbin in cargo_bin_dirs(home, cargo_home) {
        let cand = cbin.join(exe_name);
        if !cand.is_file() {
            continue;
        }
        let canon = cand
            .canonicalize()
            .map(plain_path)
            .unwrap_or_else(|_| plain_path(cand.clone()));
        let key = norm_path_key(&canon);
        if !seen.insert(key) {
            continue;
        }
        let origin = classify_binary(&cand, home, cargo_home, managed_bins);
        out.push(DetectedBinary {
            path: plain_path(cand),
            canonical_path: canon,
            origin,
            path_index: None,
        });
    }

    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn tmp_dir(tag: &str) -> PathBuf {
        let n = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0);
        let p = std::env::temp_dir().join(format!(
            "nyx-connect-installs-{tag}-{}-{n}",
            std::process::id()
        ));
        std::fs::create_dir_all(&p).unwrap();
        p
    }

    #[test]
    fn scans_path_in_order_dedups_symlinks_and_classifies_origins() {
        let root = tmp_dir("scan");
        let home = root.join("home");
        let cargo_bin = home.join(".cargo").join("bin");
        let target_release = root.join("repo").join("target").join("release");
        let inst_bin = root.join("Programs").join("nyx").join("bin");
        let symlink_dir = root.join("local_bin");
        let other_dir = root.join("other_bin");

        for d in [
            &cargo_bin,
            &target_release,
            &inst_bin,
            &symlink_dir,
            &other_dir,
        ] {
            std::fs::create_dir_all(d).unwrap();
        }
        std::fs::create_dir_all(target_release.join("deps")).unwrap();
        std::fs::create_dir_all(target_release.join(".fingerprint")).unwrap();

        let exe_name = if cfg!(windows) { "nyx.exe" } else { "nyx" };
        let cargo_exe = cargo_bin.join(exe_name);
        let build_exe = target_release.join(exe_name);
        let inst_exe = inst_bin.join(exe_name);
        let other_exe = other_dir.join(exe_name);
        for f in [&cargo_exe, &build_exe, &inst_exe, &other_exe] {
            std::fs::write(f, b"stub").unwrap();
        }

        // Write install manifest for classify_current_exe check.
        std::fs::write(
            root.join("Programs")
                .join("nyx")
                .join("install-manifest.json"),
            serde_json::json!({
                "scope": "user",
                "install_root": root.join("Programs").join("nyx").to_string_lossy()
            })
            .to_string(),
        )
        .unwrap();
        assert_eq!(
            classify_current_exe(&inst_exe, Some(&home), None),
            BinaryOrigin::Installed {
                scope: "user".to_string()
            }
        );
        assert_eq!(
            classify_current_exe(&build_exe, Some(&home), None),
            BinaryOrigin::CargoBuildTree
        );
        assert_eq!(
            classify_current_exe(&cargo_exe, Some(&home), None),
            BinaryOrigin::CargoInstall
        );
        assert_eq!(
            classify_current_exe(&other_exe, Some(&home), None),
            BinaryOrigin::Other
        );

        #[cfg(unix)]
        {
            std::os::unix::fs::symlink(&inst_exe, symlink_dir.join(exe_name)).unwrap();
        }

        let managed = vec![("user", inst_bin.clone())];
        let path_vec = if cfg!(unix) {
            vec![
                cargo_bin.clone(),
                symlink_dir.clone(),
                inst_bin.clone(),
                target_release.clone(),
            ]
        } else {
            vec![
                cargo_bin.clone(),
                inst_bin.clone(),
                inst_bin.clone(),
                target_release.clone(),
            ]
        };
        let joined = std::env::join_paths(path_vec).unwrap();
        let found = scan_path_binaries(&joined, exe_name, Some(&home), None, &managed);
        assert_eq!(
            found.len(),
            3,
            "duplicate symlink/same-dir entries should deduplicate"
        );
        assert_eq!(found[0].origin, BinaryOrigin::CargoInstall);
        assert_eq!(found[0].path_index, Some(0));
        assert_eq!(
            found[1].origin,
            BinaryOrigin::Installed {
                scope: "user".to_string()
            }
        );
        assert_eq!(found[1].path_index, Some(1));
        assert_eq!(found[2].origin, BinaryOrigin::CargoBuildTree);

        // Cargo install not on PATH is still discovered with path_index = None.
        let path_without_cargo = std::env::join_paths([inst_bin]).unwrap();
        let found2 = scan_path_binaries(&path_without_cargo, exe_name, Some(&home), None, &managed);
        assert_eq!(found2.len(), 2);
        assert_eq!(found2[0].path_index, Some(0));
        assert_eq!(found2[1].origin, BinaryOrigin::CargoInstall);
        assert_eq!(found2[1].path_index, None);

        let _ = std::fs::remove_dir_all(&root);
    }
}
