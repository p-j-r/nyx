// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Reading and rewriting a host's JSON config: the status of the `nyx` entry, adding it, removing it.
//!
//! Rules that hold for every host (pinned by `tests/behaviour.rs`):
//! * only the `nyx` entry is touched; every other key and server stays, in its order (`serde_json` `preserve_order`);
//! * a file that is not plain JSON (comments, a syntax error) is never written;
//! * the first time nyx changes a file, the original is copied next to it as `<name>.nyx-backup`; that copy is never overwritten, so it is
//!   always the file as it was before nyx touched it;
//! * the new file is written to a temporary file in the same folder and renamed over the old one, so a failure leaves no half config.
use crate::env::Env;
use crate::hosts::{hosts, Host};
use crate::ENTRY;
use serde_json::{Map, Value};
use std::collections::hash_map::RandomState;
use std::fs;
use std::hash::{BuildHasher, Hasher};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Status {
    /// The host's config folder does not exist.
    NotInstalled,
    /// The host is there, nyx is not in its config.
    NotConnected,
    /// nyx is in the config and points at this exe.
    Connected,
    /// nyx is in the config but points somewhere else (an older build, another folder).
    Stale { found: String },
    /// The config exists but is not plain JSON (comments, a syntax error), so nyx will not touch it.
    Unreadable { why: String },
}

#[derive(Clone, Debug)]
pub struct HostInfo {
    pub id: &'static str,
    pub name: &'static str,
    pub config: PathBuf,
    pub after_connect: &'static str,
    pub status: Status,
}

/// What a [`connect`] or [`disconnect`] did.
#[derive(Clone, Debug)]
pub struct Done {
    pub host: &'static str,
    pub config: PathBuf,
    /// The copy of the file as it was before nyx first changed it, when the file existed then.
    pub backup: Option<PathBuf>,
    pub changed: bool,
}

pub fn status(host: &Host, exe: &Path) -> Status {
    let cfg = match read_config(&host.config) {
        Ok(c) => c,
        Err(why) => return Status::Unreadable { why },
    };
    let entry = cfg
        .as_ref()
        .and_then(|c| c.get(host.shape.key()))
        .and_then(|s| s.get(ENTRY));
    match entry {
        Some(e) => {
            let found = e
                .get("command")
                .and_then(Value::as_str)
                .unwrap_or("")
                .to_string();
            if same_path(&found, exe) {
                Status::Connected
            } else {
                Status::Stale { found }
            }
        }
        None if cfg.is_some() || host.marker.is_dir() => Status::NotConnected,
        None => Status::NotInstalled,
    }
}

/// Every host with its status, for a settings panel.
pub fn list(env: &Env, exe: &Path) -> Vec<HostInfo> {
    hosts(env)
        .into_iter()
        .map(|h| HostInfo {
            id: h.id,
            name: h.name,
            after_connect: h.after_connect,
            status: status(&h, exe),
            config: h.config.clone(),
        })
        .collect()
}

fn same_path(a: &str, b: &Path) -> bool {
    let b = b.to_string_lossy();
    if cfg!(windows) {
        a.eq_ignore_ascii_case(&b)
    } else {
        a == b
    }
}

/// `Ok(None)`: no file or an empty file. `Err`: present but not plain JSON, not an object, or a symlink.
fn read_config(path: &Path) -> Result<Option<Value>, String> {
    match fs::symlink_metadata(path) {
        Ok(meta) => {
            if is_symlink_or_reparse(&meta) {
                return Err(format!(
                    "{} is a symlink; refusing to read or change it",
                    path.display()
                ));
            }
            if !meta.is_file() {
                return Err(format!(
                    "{} is not a regular file; not changed",
                    path.display()
                ));
            }
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(format!("cannot read {}: {e}", path.display())),
    }
    let text = match fs::read_to_string(path) {
        Ok(t) => t,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(format!("cannot read {}: {e}", path.display())),
    };
    let text = text.trim_start_matches('\u{feff}');
    if text.trim().is_empty() {
        return Ok(None);
    }
    match serde_json::from_str::<Value>(text) {
        Ok(v) if v.is_object() => Ok(Some(v)),
        Ok(_) => Err(format!("{} is JSON but not an object; not changed", path.display())),
        Err(e) => Err(format!("{} is not plain JSON ({e}); it may contain comments. Not changed: add the entry by hand (see the snippet)", path.display())),
    }
}

fn find<'a>(hs: &'a [Host], id: &str) -> Result<&'a Host, String> {
    hs.iter().find(|h| h.id == id).ok_or_else(|| {
        format!(
            "no host '{id}'; valid: {}",
            hs.iter().map(|h| h.id).collect::<Vec<_>>().join(", ")
        )
    })
}

/// Adds or updates the `nyx` entry. Other servers and settings in the file are kept, in their order, and so are keys the user added to the
/// nyx entry itself.
pub fn connect(env: &Env, id: &str, exe: &Path) -> Result<Done, String> {
    let hs = hosts(env);
    let host = find(&hs, id)?;
    if !exe.is_file() {
        return Err(format!(
            "the nyx-mcp program is not at {}; build it first (cargo build --release -p nyx-mcp)",
            exe.display()
        ));
    }
    let mut cfg = read_config(&host.config)?.unwrap_or_else(|| Value::Object(Map::new()));
    let key = host.shape.key();
    let servers = cfg
        .as_object_mut()
        .expect("checked to be an object")
        .entry(key)
        .or_insert_with(|| Value::Object(Map::new()));
    let servers = servers.as_object_mut().ok_or_else(|| {
        format!(
            "'{key}' in {} is not an object; not touching it",
            host.config.display()
        )
    })?;
    let want = host.shape.entry_over(servers.get(ENTRY), exe);
    if servers.get(ENTRY) == Some(&want) {
        return Ok(Done {
            host: host.id,
            config: host.config.clone(),
            backup: existing_backup(&host.config),
            changed: false,
        });
    }
    servers.insert(ENTRY.to_string(), want);
    let backup = write_with_backup(&host.config, &cfg)?;
    Ok(Done {
        host: host.id,
        config: host.config.clone(),
        backup,
        changed: true,
    })
}

/// Removes the `nyx` entry and leaves everything else.
pub fn disconnect(env: &Env, id: &str) -> Result<Done, String> {
    let hs = hosts(env);
    let host = find(&hs, id)?;
    let unchanged = |host: &Host| Done {
        host: host.id,
        config: host.config.clone(),
        backup: existing_backup(&host.config),
        changed: false,
    };
    let Some(mut cfg) = read_config(&host.config)? else {
        return Ok(unchanged(host));
    };
    let removed = cfg
        .get_mut(host.shape.key())
        .and_then(Value::as_object_mut)
        .map(|s| s.shift_remove(ENTRY).is_some())
        .unwrap_or(false);
    if !removed {
        return Ok(unchanged(host));
    }
    let backup = write_with_backup(&host.config, &cfg)?;
    Ok(Done {
        host: host.id,
        config: host.config.clone(),
        backup,
        changed: true,
    })
}

/// Removes the `nyx` entry ONLY when its configured `command` matches `expected_exe` (`Status::Connected`).
/// Entries that point at a different `nyx-mcp` binary (`Status::Stale`, e.g., another install or developer build) are left untouched.
pub fn disconnect_matching(env: &Env, id: &str, expected_exe: &Path) -> Result<Done, String> {
    let hs = hosts(env);
    let host = find(&hs, id)?;
    if status(host, expected_exe) != Status::Connected {
        return Ok(Done {
            host: host.id,
            config: host.config.clone(),
            backup: existing_backup(&host.config),
            changed: false,
        });
    }
    disconnect(env, id)
}

fn backup_path(path: &Path) -> PathBuf {
    let mut name = path.file_name().unwrap_or_default().to_os_string();
    name.push(".nyx-backup");
    path.with_file_name(name)
}

fn is_symlink_or_reparse(meta: &fs::Metadata) -> bool {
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

fn existing_backup(path: &Path) -> Option<PathBuf> {
    let b = backup_path(path);
    match fs::symlink_metadata(&b) {
        Ok(meta) if !is_symlink_or_reparse(&meta) && meta.is_file() => Some(b),
        _ => None,
    }
}

fn open_exclusive_temp(path: &Path) -> Result<(PathBuf, fs::File), String> {
    static TEMP_SEQ: AtomicU64 = AtomicU64::new(0);
    let base = path.file_name().unwrap_or_default().to_string_lossy();
    let pid = std::process::id();
    for _ in 0..64 {
        let seq = TEMP_SEQ.fetch_add(1, Ordering::Relaxed);
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0);
        let mut h = RandomState::new().build_hasher();
        h.write_u32(pid);
        h.write_u64(seq);
        h.write_u128(nanos);
        let tok = h.finish();
        let tmp = path.with_file_name(format!(".{base}.nyx-tmp.{pid}.{seq}.{tok:016x}"));
        let mut opts = fs::OpenOptions::new();
        opts.write(true).create_new(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            opts.mode(0o600);
        }
        match opts.open(&tmp) {
            Ok(file) => return Ok((tmp, file)),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => {
                return Err(format!(
                    "cannot create temporary file {}: {e}",
                    tmp.display()
                ))
            }
        }
    }
    Err(format!(
        "cannot allocate unique temporary file for {}",
        path.display()
    ))
}

fn write_exclusive_backup(
    path: &Path,
    backup: &Path,
    #[cfg(unix)] expected_dev_ino: (u64, u64),
) -> Result<(), String> {
    let mut src =
        fs::File::open(path).map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let smeta = src
            .metadata()
            .map_err(|e| format!("cannot inspect {}: {e}", path.display()))?;
        if (smeta.dev(), smeta.ino()) != expected_dev_ino {
            return Err(format!(
                "{} changed while backing up; refusing",
                path.display()
            ));
        }
    }
    let mut orig_bytes = Vec::new();
    src.read_to_end(&mut orig_bytes)
        .map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    drop(src);

    let mut opts = fs::OpenOptions::new();
    opts.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        opts.mode(0o600);
    }
    let mut dst = opts.open(backup).map_err(|e| {
        format!(
            "cannot back up {} to {}: {e}",
            path.display(),
            backup.display()
        )
    })?;
    let res = (|| -> std::io::Result<()> {
        dst.write_all(&orig_bytes)?;
        dst.flush()?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            dst.set_permissions(fs::Permissions::from_mode(0o600))?;
        }
        Ok(())
    })();
    drop(dst);
    if let Err(e) = res {
        let _ = fs::remove_file(backup);
        return Err(format!("cannot back up {}: {e}", path.display()));
    }
    Ok(())
}

/// Copies the old file to `<name>.nyx-backup` unless that copy exists, then replaces it by writing an exclusive temp file next to it and renaming.
/// Rejects symlinks on `path` and `backup`, and clamps permissions on Unix to at most `0o600`. Returns the backup, if there is one.
fn write_with_backup(path: &Path, cfg: &Value) -> Result<Option<PathBuf>, String> {
    let dir = path.parent().ok_or("config path has no folder")?;
    fs::create_dir_all(dir).map_err(|e| format!("cannot create {}: {e}", dir.display()))?;

    let backup = backup_path(path);
    let backup_exists = match fs::symlink_metadata(&backup) {
        Ok(bmeta) => {
            if is_symlink_or_reparse(&bmeta) {
                return Err(format!("refusing symlink backup {}", backup.display()));
            }
            if !bmeta.is_file() {
                return Err(format!("{} is not a regular file", backup.display()));
            }
            true
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => false,
        Err(e) => return Err(format!("cannot inspect {}: {e}", backup.display())),
    };

    #[cfg(unix)]
    let (path_exists, target_mode, dev_ino) = {
        use std::os::unix::fs::MetadataExt;
        match fs::symlink_metadata(path) {
            Ok(meta) => {
                if is_symlink_or_reparse(&meta) {
                    return Err(format!("refusing symlink {}", path.display()));
                }
                if !meta.is_file() {
                    return Err(format!("{} is not a regular file", path.display()));
                }
                (true, meta.mode() & 0o600, (meta.dev(), meta.ino()))
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (false, 0o600, (0, 0)),
            Err(e) => return Err(format!("cannot inspect {}: {e}", path.display())),
        }
    };
    #[cfg(not(unix))]
    let path_exists = match fs::symlink_metadata(path) {
        Ok(meta) => {
            if is_symlink_or_reparse(&meta) {
                return Err(format!("refusing symlink {}", path.display()));
            }
            if !meta.is_file() {
                return Err(format!("{} is not a regular file", path.display()));
            }
            true
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => false,
        Err(e) => return Err(format!("cannot inspect {}: {e}", path.display())),
    };

    if path_exists && !backup_exists {
        write_exclusive_backup(
            path,
            &backup,
            #[cfg(unix)]
            dev_ino,
        )?;
    }

    let text = serde_json::to_string_pretty(cfg).map_err(|e| e.to_string())? + "\n";
    let (tmp, mut tmp_file) = open_exclusive_temp(path)?;
    let write_res = (|| -> std::io::Result<()> {
        tmp_file.write_all(text.as_bytes())?;
        tmp_file.flush()?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            tmp_file.set_permissions(fs::Permissions::from_mode(target_mode))?;
        }
        Ok(())
    })();
    drop(tmp_file);
    if let Err(e) = write_res {
        let _ = fs::remove_file(&tmp);
        return Err(format!("cannot write {}: {e}", tmp.display()));
    }
    fs::rename(&tmp, path).map_err(|e| {
        let _ = fs::remove_file(&tmp);
        format!("cannot replace {}: {e}", path.display())
    })?;
    Ok(existing_backup(path))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn write_with_backup_creates_no_fixed_nyx_tmp_file() {
        let dir = std::env::temp_dir().join(format!("nyx_connect_cfg_unit_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let cfg = dir.join("mcp.json");
        fs::write(&cfg, r#"{"mcpServers":{}}"#).unwrap();

        let backup =
            write_with_backup(&cfg, &json!({"mcpServers": {"nyx": {"command": "x"}}})).unwrap();
        assert_eq!(backup, Some(dir.join("mcp.json.nyx-backup")));
        assert!(!dir.join("mcp.json.nyx-tmp").exists());
        let _ = fs::remove_dir_all(&dir);
    }

    #[cfg(unix)]
    #[test]
    fn write_with_backup_rejects_symlinks_and_clamps_unix_modes() {
        use std::os::unix::fs::{symlink, PermissionsExt};
        let dir = std::env::temp_dir().join(format!("nyx_connect_cfg_unix_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        // Reject symlinked config path (both live and dangling)
        let target = dir.join("target.json");
        fs::write(&target, r#"{"keep":"orig"}"#).unwrap();
        let link_cfg = dir.join("link_cfg.json");
        symlink(&target, &link_cfg).unwrap();
        assert!(write_with_backup(&link_cfg, &json!({"a": 1})).is_err());
        assert_eq!(fs::read_to_string(&target).unwrap(), r#"{"keep":"orig"}"#);

        // Reject symlinked backup path (including dangling symlink)
        let reg_cfg = dir.join("reg.json");
        fs::write(&reg_cfg, r#"{"a": 1}"#).unwrap();
        let dangling_target = dir.join("must_not_exist.json");
        symlink(&dangling_target, dir.join("reg.json.nyx-backup")).unwrap();
        assert!(write_with_backup(&reg_cfg, &json!({"a": 2})).is_err());
        assert!(!dangling_target.exists());

        // Clamp 0o644 -> 0o600 on config and backup
        let cfg_644 = dir.join("cfg644.json");
        fs::write(&cfg_644, r#"{"v":1}"#).unwrap();
        fs::set_permissions(&cfg_644, fs::Permissions::from_mode(0o644)).unwrap();
        let bak_644 = write_with_backup(&cfg_644, &json!({"v": 2}))
            .unwrap()
            .unwrap();
        assert_eq!(
            fs::metadata(&cfg_644).unwrap().permissions().mode() & 0o777,
            0o600
        );
        assert_eq!(
            fs::metadata(&bak_644).unwrap().permissions().mode() & 0o777,
            0o600
        );

        // Preserve 0o400 on config while setting 0o600 on backup
        let cfg_400 = dir.join("cfg400.json");
        fs::write(&cfg_400, r#"{"v":1}"#).unwrap();
        fs::set_permissions(&cfg_400, fs::Permissions::from_mode(0o400)).unwrap();
        let bak_400 = write_with_backup(&cfg_400, &json!({"v": 2}))
            .unwrap()
            .unwrap();
        assert_eq!(
            fs::metadata(&cfg_400).unwrap().permissions().mode() & 0o777,
            0o400
        );
        assert_eq!(
            fs::metadata(&bak_400).unwrap().permissions().mode() & 0o777,
            0o600
        );

        // New config gets 0o600
        let cfg_new = dir.join("cfg_new.json");
        assert!(write_with_backup(&cfg_new, &json!({"v": 3}))
            .unwrap()
            .is_none());
        assert_eq!(
            fs::metadata(&cfg_new).unwrap().permissions().mode() & 0o777,
            0o600
        );

        let _ = fs::remove_dir_all(&dir);
    }
}
