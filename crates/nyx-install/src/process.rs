// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Detects running `nyx` binaries inside an install root and cooperates with ADR 95 shared workspace queues.

use crate::safety::is_symlink_or_reparse;
use anyhow::Result;
use serde_json::Value;
use std::path::{Path, PathBuf};
use std::time::{Duration, SystemTime};

/// Validates that a raw `u32` process ID is non-zero and fits within signed 32-bit `pid_t`.
pub fn validate_pid_range(pid: u32) -> Result<i32> {
    if pid == 0 || pid > i32::MAX as u32 {
        anyhow::bail!("invalid process id {pid} (must be in 1..={})", i32::MAX);
    }
    Ok(pid as i32)
}

/// Converts `pid` into a positive `libc::pid_t`, rejecting `0` and values `> i32::MAX` (`kill(-1)` guard).
#[cfg(unix)]
pub fn checked_pid_t(pid: u32) -> Result<libc::pid_t> {
    let v = validate_pid_range(pid)?;
    Ok(v as libc::pid_t)
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RunningProc {
    pub pid: u32,
    pub exe_path: PathBuf,
    pub name: String,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct QueueStatus {
    pub active_runner: bool,
    pub open_items: usize,
    pub paused: bool,
}

pub trait ProcessInspector {
    fn running_in_root(&self, root: &Path) -> Vec<RunningProc>;
    fn terminate_pid(&self, pid: u32) -> Result<()>;
    fn shared_queue_status(&self, workspace: &Path) -> QueueStatus;
    fn pause_shared_queue(&self, workspace: &Path) -> Result<bool>;
    fn resume_shared_queue(&self, workspace: &Path) -> Result<()>;
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OsProcessInspector;

impl ProcessInspector for OsProcessInspector {
    fn running_in_root(&self, root: &Path) -> Vec<RunningProc> {
        os_running_in_root(root)
    }

    fn terminate_pid(&self, pid: u32) -> Result<()> {
        os_terminate_pid(pid)
    }

    fn shared_queue_status(&self, workspace: &Path) -> QueueStatus {
        inspect_shared_queue(workspace)
    }

    fn pause_shared_queue(&self, workspace: &Path) -> Result<bool> {
        let q = workspace.join("queue");
        if !q.is_dir() {
            return Ok(false);
        }
        let pause = q.join("pause");
        if pause.exists() {
            return Ok(false);
        }
        std::fs::write(&pause, b"")?;
        Ok(true)
    }

    fn resume_shared_queue(&self, workspace: &Path) -> Result<()> {
        let pause = workspace.join("queue").join("pause");
        if pause.is_file() {
            let _ = std::fs::remove_file(pause);
        }
        Ok(())
    }
}

pub fn inspect_shared_queue(workspace: &Path) -> QueueStatus {
    let q = workspace.join("queue");
    if !q.is_dir() {
        return QueueStatus::default();
    }
    let active_runner = std::fs::metadata(q.join("runner.lock"))
        .ok()
        .and_then(|m| m.modified().ok())
        .and_then(|t| SystemTime::now().duration_since(t).ok())
        .is_some_and(|age| age < Duration::from_secs(15));
    let paused = q.join("pause").is_file();
    let mut open_items = 0usize;
    if let Ok(rd) = std::fs::read_dir(q.join("items")) {
        for e in rd.filter_map(Result::ok) {
            let p = e.path();
            let name = e.file_name();
            if name.to_string_lossy().starts_with('.') || !p.is_dir() {
                continue;
            }
            if !p.join("request.json").is_file() {
                continue;
            }
            let finished = std::fs::read_to_string(p.join("state.json"))
                .ok()
                .and_then(|t| serde_json::from_str::<Value>(&t).ok())
                .and_then(|v| v["state"].as_str().map(str::to_string))
                .is_some_and(|s| matches!(s.as_str(), "done" | "failed" | "cancelled"));
            if !finished {
                open_items += 1;
            }
        }
    }
    QueueStatus {
        active_runner,
        open_items,
        paused,
    }
}

/// Removes `%TEMP%/nyx-*` dirs, `<workspace>/solve_history.jsonl`, and finished idle queue items (`--purge-cache`).
/// Never deletes workflows, specs, or `<workspace>/workspace.json`.
pub fn purge_cache_and_history(workspace: Option<&Path>, temp_dir: &Path) -> usize {
    let mut removed = 0usize;
    if let Ok(rd) = std::fs::read_dir(temp_dir) {
        for e in rd.filter_map(Result::ok) {
            let name = e.file_name().to_string_lossy().into_owned();
            if !name.starts_with("nyx-") {
                continue;
            }
            let p = e.path();
            let Ok(meta) = std::fs::symlink_metadata(&p) else {
                continue;
            };
            if is_symlink_or_reparse(&meta) || !meta.is_dir() {
                continue;
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::MetadataExt;
                if meta.uid() != unsafe { libc::geteuid() } {
                    continue;
                }
            }
            if std::fs::remove_dir_all(&p).is_ok() {
                removed += 1;
            }
        }
    }
    if let Some(ws) = workspace {
        let hist = ws.join("solve_history.jsonl");
        if let Ok(meta) = std::fs::symlink_metadata(&hist) {
            let own_ok = {
                #[cfg(unix)]
                {
                    use std::os::unix::fs::MetadataExt;
                    meta.uid() == unsafe { libc::geteuid() }
                }
                #[cfg(not(unix))]
                {
                    true
                }
            };
            if !is_symlink_or_reparse(&meta)
                && meta.file_type().is_file()
                && own_ok
                && std::fs::remove_file(&hist).is_ok()
            {
                removed += 1;
            }
        }
        let items_dir = ws.join("queue").join("items");
        if let Ok(rd) = std::fs::read_dir(&items_dir) {
            for e in rd.filter_map(Result::ok) {
                let p = e.path();
                let Ok(meta) = std::fs::symlink_metadata(&p) else {
                    continue;
                };
                if is_symlink_or_reparse(&meta) || !meta.is_dir() {
                    continue;
                }
                #[cfg(unix)]
                {
                    use std::os::unix::fs::MetadataExt;
                    if meta.uid() != unsafe { libc::geteuid() } {
                        continue;
                    }
                }
                let finished = std::fs::read_to_string(p.join("state.json"))
                    .ok()
                    .and_then(|t| serde_json::from_str::<Value>(&t).ok())
                    .and_then(|v| v["state"].as_str().map(str::to_string))
                    .is_some_and(|s| matches!(s.as_str(), "done" | "failed" | "cancelled"));
                if finished && std::fs::remove_dir_all(&p).is_ok() {
                    removed += 1;
                }
            }
        }
    }
    removed
}

fn path_inside(root: &Path, cand: &Path) -> bool {
    let r = crate::safety::normalize_lexical(root);
    let c = crate::safety::normalize_lexical(cand);
    #[cfg(windows)]
    {
        let rs = r.to_string_lossy().to_ascii_lowercase();
        let cs = c.to_string_lossy().to_ascii_lowercase();
        cs == rs || cs.starts_with(&format!("{rs}\\"))
    }
    #[cfg(not(windows))]
    {
        c == r || c.starts_with(&r)
    }
}

#[cfg(windows)]
fn os_running_in_root(root: &Path) -> Vec<RunningProc> {
    use std::ffi::c_void;
    const TH32CS_SNAPPROCESS: u32 = 0x0000_0002;
    const PROCESS_QUERY_LIMITED_INFORMATION: u32 = 0x1000;
    const INVALID_HANDLE_VALUE: *mut c_void = (-1isize) as *mut c_void;

    #[repr(C)]
    struct ProcessEntry32W {
        dw_size: u32,
        cnt_usage: u32,
        th32_process_id: u32,
        th32_default_heap_id: usize,
        th32_module_id: u32,
        cnt_threads: u32,
        th32_parent_process_id: u32,
        pc_pri_class_base: i32,
        dw_flags: u32,
        sz_exe_file: [u16; 260],
    }

    #[link(name = "kernel32")]
    extern "system" {
        fn CreateToolhelp32Snapshot(dw_flags: u32, th32_process_id: u32) -> *mut c_void;
        fn Process32FirstW(snapshot: *mut c_void, lppe: *mut ProcessEntry32W) -> i32;
        fn Process32NextW(snapshot: *mut c_void, lppe: *mut ProcessEntry32W) -> i32;
        fn OpenProcess(access: u32, inherit: i32, pid: u32) -> *mut c_void;
        fn QueryFullProcessImageNameW(
            proc_h: *mut c_void,
            flags: u32,
            buf: *mut u16,
            size: *mut u32,
        ) -> i32;
        fn CloseHandle(h: *mut c_void) -> i32;
    }

    let me = std::process::id();
    let mut out = Vec::new();
    // SAFETY: Win32 toolhelp/process APIs receive valid handles/stack buffers (`pe.dw_size` set) and all opened handles are closed.
    unsafe {
        let snap = CreateToolhelp32Snapshot(TH32CS_SNAPPROCESS, 0);
        if snap.is_null() || snap == INVALID_HANDLE_VALUE {
            return out;
        }
        let mut pe: ProcessEntry32W = std::mem::zeroed();
        pe.dw_size = std::mem::size_of::<ProcessEntry32W>() as u32;
        let mut ok = Process32FirstW(snap, &mut pe) != 0;
        while ok {
            let pid = pe.th32_process_id;
            if pid > 0 && pid != me {
                let h = OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, 0, pid);
                if !h.is_null() {
                    let mut buf = vec![0u16; 1024];
                    let mut len = buf.len() as u32;
                    if QueryFullProcessImageNameW(h, 0, buf.as_mut_ptr(), &mut len) != 0 && len > 0
                    {
                        let exe = PathBuf::from(String::from_utf16_lossy(&buf[..len as usize]));
                        if path_inside(root, &exe) {
                            let name = exe
                                .file_name()
                                .and_then(|n| n.to_str())
                                .unwrap_or("nyx")
                                .to_string();
                            out.push(RunningProc {
                                pid,
                                exe_path: exe,
                                name,
                            });
                        }
                    }
                    CloseHandle(h);
                }
            }
            ok = Process32NextW(snap, &mut pe) != 0;
        }
        CloseHandle(snap);
    }
    out
}

#[cfg(windows)]
fn os_terminate_pid(pid: u32) -> Result<()> {
    let _ = validate_pid_range(pid)?;
    if pid == std::process::id() {
        anyhow::bail!("refusing to terminate current installer process");
    }
    use std::ffi::c_void;
    const PROCESS_TERMINATE: u32 = 0x0001;
    const SYNCHRONIZE: u32 = 0x0010_0000;
    #[link(name = "kernel32")]
    extern "system" {
        fn OpenProcess(access: u32, inherit: i32, pid: u32) -> *mut c_void;
        fn TerminateProcess(proc_h: *mut c_void, exit_code: u32) -> i32;
        fn WaitForSingleObject(h: *mut c_void, ms: u32) -> u32;
        fn CloseHandle(h: *mut c_void) -> i32;
    }
    // SAFETY: `OpenProcess`, `TerminateProcess`, `WaitForSingleObject`, and `CloseHandle` are Win32 FFI calls checked for null handles before use.
    unsafe {
        let h = OpenProcess(PROCESS_TERMINATE | SYNCHRONIZE, 0, pid);
        if h.is_null() {
            return Ok(());
        }
        let ok = TerminateProcess(h, 1);
        if ok != 0 {
            WaitForSingleObject(h, 5000);
        }
        CloseHandle(h);
    }
    Ok(())
}

#[cfg(target_os = "linux")]
fn os_running_in_root(root: &Path) -> Vec<RunningProc> {
    use std::os::unix::fs::MetadataExt;
    let me = std::process::id();
    let euid = unsafe { libc::geteuid() };
    let mut out = Vec::new();
    let Ok(rd) = std::fs::read_dir("/proc") else {
        return out;
    };
    for entry in rd.filter_map(Result::ok) {
        let Ok(pid) = entry.file_name().to_string_lossy().parse::<u32>() else {
            continue;
        };
        if pid == me || validate_pid_range(pid).is_err() {
            continue;
        }
        let Ok(meta) = std::fs::symlink_metadata(entry.path()) else {
            continue;
        };
        if meta.uid() != euid {
            continue;
        }
        if let Ok(exe) = std::fs::read_link(entry.path().join("exe")) {
            let cleaned = PathBuf::from(exe.to_string_lossy().trim_end_matches(" (deleted)"));
            if path_inside(root, &cleaned) {
                let name = cleaned
                    .file_name()
                    .and_then(|n| n.to_str())
                    .unwrap_or("nyx")
                    .to_string();
                out.push(RunningProc {
                    pid,
                    exe_path: cleaned,
                    name,
                });
            }
        }
    }
    out
}

#[cfg(target_os = "macos")]
fn os_running_in_root(root: &Path) -> Vec<RunningProc> {
    let me = std::process::id();
    let euid = unsafe { libc::geteuid() };
    let mut out = Vec::new();
    let Ok(ps) = std::process::Command::new("/bin/ps")
        .args(["-Ao", "pid=,uid=,comm="])
        .output()
    else {
        return out;
    };
    let text = String::from_utf8_lossy(&ps.stdout);
    for line in text.lines() {
        let trimmed = line.trim();
        let Some((pid_s, rest)) = trimmed.split_once(char::is_whitespace) else {
            continue;
        };
        let Some((uid_s, comm)) = rest.trim_start().split_once(char::is_whitespace) else {
            continue;
        };
        let Ok(pid) = pid_s.trim().parse::<u32>() else {
            continue;
        };
        let Ok(uid) = uid_s.trim().parse::<u32>() else {
            continue;
        };
        if pid == me || uid != euid || validate_pid_range(pid).is_err() {
            continue;
        }
        let exe = PathBuf::from(comm.trim());
        if path_inside(root, &exe) {
            let name = exe
                .file_name()
                .and_then(|n| n.to_str())
                .unwrap_or("nyx")
                .to_string();
            out.push(RunningProc {
                pid,
                exe_path: exe,
                name,
            });
        }
    }
    out
}

#[cfg(not(any(windows, target_os = "linux", target_os = "macos")))]
fn os_running_in_root(_root: &Path) -> Vec<RunningProc> {
    vec![]
}

/// Rejects sentinel/process-group/overflow PIDs (`0`, `1`, or `> i32::MAX`) so `libc::kill` cannot signal `-1` or caller's process group.
pub(crate) fn is_valid_kill_pid(pid: u32) -> bool {
    pid > 1 && pid <= i32::MAX as u32
}

#[cfg(unix)]
fn os_terminate_pid(pid: u32) -> Result<()> {
    let pid_t = checked_pid_t(pid)?;
    if !is_valid_kill_pid(pid) {
        anyhow::bail!("refusing to terminate protected sentinel pid {pid}");
    }
    if pid == std::process::id() {
        anyhow::bail!("refusing to terminate current installer process");
    }
    #[cfg(target_os = "linux")]
    {
        use std::os::unix::fs::MetadataExt;
        let proc_dir = PathBuf::from(format!("/proc/{pid}"));
        match std::fs::symlink_metadata(&proc_dir) {
            Ok(meta) => {
                // SAFETY: `geteuid()` takes no pointers and always succeeds.
                let euid = unsafe { libc::geteuid() };
                if meta.uid() != euid {
                    anyhow::bail!(
                        "refusing to terminate pid {pid}: process uid {} does not match euid {euid}",
                        meta.uid()
                    );
                }
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(()),
            Err(e) => return Err(e.into()),
        }
    }
    #[cfg(target_os = "macos")]
    {
        // SAFETY: `geteuid()` takes no pointers and always succeeds.
        let euid = unsafe { libc::geteuid() };
        if let Ok(out) = std::process::Command::new("/bin/ps")
            .args(["-p", &pid.to_string(), "-o", "uid="])
            .output()
        {
            if !out.status.success() {
                return Ok(());
            }
            let txt = String::from_utf8_lossy(&out.stdout);
            let parsed = txt.trim().parse::<u32>();
            match parsed {
                Ok(uid) if uid == euid => {}
                Ok(uid) => anyhow::bail!(
                    "refusing to terminate pid {pid}: process uid {uid} does not match euid {euid}"
                ),
                Err(_) => return Ok(()),
            }
        }
    }
    // SAFETY: `pid_t` is validated in `2..=i32::MAX` and confirmed to belong to `euid`.
    unsafe {
        if libc::kill(pid_t, libc::SIGTERM) != 0 {
            return Ok(());
        }
    }
    for _ in 0..20 {
        std::thread::sleep(Duration::from_millis(50));
        // SAFETY: `pid` is validated in `2..=i32::MAX`; signal `0` performs existence/permission probing only.
        unsafe {
            if libc::kill(pid_t, 0) != 0 {
                return Ok(());
            }
        }
    }
    // SAFETY: `pid` is validated in `2..=i32::MAX` and still alive after SIGTERM grace period.
    unsafe {
        let _ = libc::kill(pid_t, libc::SIGKILL);
    }
    Ok(())
}

#[cfg(not(any(windows, unix)))]
fn os_terminate_pid(pid: u32) -> Result<()> {
    let _ = validate_pid_range(pid)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Cleanup(PathBuf);
    impl Drop for Cleanup {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    #[test]
    fn valid_kill_pid_rejects_sentinel_and_overflow_pids() {
        assert!(!is_valid_kill_pid(0));
        assert!(!is_valid_kill_pid(1));
        assert!(!is_valid_kill_pid((i32::MAX as u32) + 1));
        assert!(!is_valid_kill_pid(u32::MAX));
        assert!(is_valid_kill_pid(2));
        assert!(is_valid_kill_pid(i32::MAX as u32));
    }

    #[test]
    fn checked_pid_and_terminate_reject_zero_and_overflow() {
        assert!(validate_pid_range(0).is_err());
        assert!(validate_pid_range(u32::MAX).is_err());
        assert!(validate_pid_range((i32::MAX as u32) + 1).is_err());
        assert!(validate_pid_range(1).is_ok());

        assert!(os_terminate_pid(0).is_err());
        assert!(os_terminate_pid(u32::MAX).is_err());

        #[cfg(unix)]
        {
            assert!(checked_pid_t(0).is_err());
            assert!(checked_pid_t(u32::MAX).is_err());
            assert!(checked_pid_t((i32::MAX as u32) + 1).is_err());
            assert_eq!(checked_pid_t(1).unwrap(), 1);
            assert!(os_terminate_pid(1).is_err());
        }
    }

    #[test]
    fn purge_cache_and_history_skips_symlinks_and_removes_regular_nyx_dirs() {
        let sb = Cleanup(std::env::temp_dir().join(format!(
            "nyx-proc-test-{}",
            crate::safety::csprng_hex(8).unwrap()
        )));
        let tmp = sb.0.join("tmp");
        let target = sb.0.join("victim_dir");
        std::fs::create_dir_all(&tmp).unwrap();
        std::fs::create_dir_all(&target).unwrap();
        std::fs::write(target.join("secret.txt"), b"keep").unwrap();

        let real_cache = tmp.join("nyx-cache-1");
        std::fs::create_dir_all(&real_cache).unwrap();
        std::fs::write(real_cache.join("junk.bin"), b"123").unwrap();

        let sym_cache = tmp.join("nyx-sym-cache");
        let sym_made = {
            #[cfg(unix)]
            {
                std::os::unix::fs::symlink(&target, &sym_cache).is_ok()
            }
            #[cfg(windows)]
            {
                std::os::windows::fs::symlink_dir(&target, &sym_cache).is_ok()
            }
            #[cfg(not(any(unix, windows)))]
            {
                false
            }
        };

        let removed = purge_cache_and_history(None, &tmp);
        assert_eq!(removed, 1);
        assert!(!real_cache.exists());
        assert_eq!(std::fs::read(target.join("secret.txt")).unwrap(), b"keep");
        if sym_made {
            assert!(std::fs::symlink_metadata(&sym_cache).is_ok());
        }
    }
}
