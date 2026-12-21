// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Thin console-subsystem Windows launcher (`nyx.com`).
//!
//! Spawns sibling `nyx.exe` synchronously with inherited standard I/O inside a kill-on-close Win32
//! job object for CLI commands so PowerShell/`cmd.exe` receive live output and exact exit codes;
//! spawns `nyx.exe` detached (`CREATE_DETACHED_PROCESS`) and returns `0` immediately for GUI mode.

use std::path::{Path, PathBuf};

/// Returns `true` when CLI arguments ask for a synchronous command-line mode rather than GUI launch.
fn is_cli_mode(args: &[String]) -> bool {
    let Some(first) = args.first().map(String::as_str) else {
        return false;
    };
    if matches!(
        first,
        "api"
            | "check"
            | "run"
            | "material"
            | "queue"
            | "store"
            | "rpc"
            | "calibrate"
            | "--calibrate"
            | "--batch"
            | "--script"
            | "--version"
            | "-V"
            | "-VV"
            | "--help"
            | "-h"
            | "--job"
    ) || first.starts_with("--worker")
    {
        return true;
    }
    args.iter().any(|a| a == "--script")
}

fn sibling_binary(current: &Path, sibling_name: &str) -> Result<PathBuf, String> {
    let dir = current
        .parent()
        .ok_or_else(|| format!("executable '{}' has no parent directory", current.display()))?;
    Ok(dir.join(sibling_name))
}

#[cfg(windows)]
mod platform {
    use std::ffi::{c_void, OsString};
    use std::mem::{size_of, zeroed};
    use std::os::windows::io::{AsRawHandle, RawHandle};
    use std::os::windows::process::CommandExt;
    use std::path::Path;
    use std::process::{Child, Command, Stdio};

    type Handle = *mut c_void;
    const _: () = assert!(size_of::<Handle>() == size_of::<RawHandle>());

    const JOB_OBJECT_EXTENDED_LIMIT_INFORMATION_CLASS: u32 = 9;
    const JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE: u32 = 0x0000_2000;
    const CREATE_DETACHED_PROCESS: u32 = 0x0000_0008;

    #[repr(C)]
    struct JobObjectBasicLimitInformation {
        per_process_user_time_limit: i64,
        per_job_user_time_limit: i64,
        limit_flags: u32,
        minimum_working_set_size: usize,
        maximum_working_set_size: usize,
        active_process_limit: u32,
        affinity: usize,
        priority_class: u32,
        scheduling_class: u32,
    }

    #[repr(C)]
    struct IoCounters {
        read_operation_count: u64,
        write_operation_count: u64,
        other_operation_count: u64,
        read_transfer_count: u64,
        write_transfer_count: u64,
        other_transfer_count: u64,
    }

    #[repr(C)]
    struct JobObjectExtendedLimitInformation {
        basic_limit_information: JobObjectBasicLimitInformation,
        io_info: IoCounters,
        process_memory_limit: usize,
        job_memory_limit: usize,
        peak_process_memory_used: usize,
        peak_job_memory_used: usize,
    }

    #[link(name = "kernel32")]
    extern "system" {
        fn CreateJobObjectW(job_attributes: *mut c_void, name: *const u16) -> Handle;
        fn SetInformationJobObject(
            job: Handle,
            info_class: u32,
            info: *const c_void,
            info_length: u32,
        ) -> i32;
        fn AssignProcessToJobObject(job: Handle, process: Handle) -> i32;
        fn CloseHandle(object: Handle) -> i32;
    }

    struct KillOnCloseJob(Handle);

    impl KillOnCloseJob {
        fn bind(child: &Child) -> Option<Self> {
            // SAFETY: null security attributes and null name create an anonymous Win32 job object.
            let job = unsafe { CreateJobObjectW(std::ptr::null_mut(), std::ptr::null()) };
            if job.is_null() {
                return None;
            }
            // SAFETY: `JobObjectExtendedLimitInformation` is plain old data; all zero values are valid.
            let mut info: JobObjectExtendedLimitInformation = unsafe { zeroed() };
            info.basic_limit_information.limit_flags = JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE;
            // SAFETY: `info` matches `JOB_OBJECT_EXTENDED_LIMIT_INFORMATION` layout and size.
            let ok = unsafe {
                SetInformationJobObject(
                    job,
                    JOB_OBJECT_EXTENDED_LIMIT_INFORMATION_CLASS,
                    (&info as *const JobObjectExtendedLimitInformation).cast::<c_void>(),
                    size_of::<JobObjectExtendedLimitInformation>() as u32,
                )
            };
            if ok == 0 {
                // SAFETY: `job` was successfully returned by `CreateJobObjectW`.
                unsafe {
                    let _ = CloseHandle(job);
                }
                return None;
            }
            let proc_handle = child.as_raw_handle() as Handle;
            // SAFETY: both `job` and `proc_handle` are valid Win32 handles while `child` is owned here.
            let _ = unsafe { AssignProcessToJobObject(job, proc_handle) };
            Some(Self(job))
        }
    }

    impl Drop for KillOnCloseJob {
        fn drop(&mut self) {
            if !self.0.is_null() {
                // SAFETY: `self.0` is an owned Win32 handle from `CreateJobObjectW`.
                unsafe {
                    let _ = CloseHandle(self.0);
                }
            }
        }
    }

    pub fn launch(target: &Path, args: &[OsString], cli: bool) -> i32 {
        if !cli {
            return match Command::new(target)
                .args(args)
                .stdin(Stdio::null())
                .stdout(Stdio::null())
                .stderr(Stdio::null())
                .creation_flags(CREATE_DETACHED_PROCESS)
                .spawn()
            {
                Ok(_) => 0,
                Err(e) => {
                    eprintln!("nyx.com: failed to launch '{}': {e}", target.display());
                    1
                }
            };
        }

        let mut child = match Command::new(target)
            .args(args)
            .stdin(Stdio::inherit())
            .stdout(Stdio::inherit())
            .stderr(Stdio::inherit())
            .spawn()
        {
            Ok(c) => c,
            Err(e) => {
                eprintln!("nyx.com: failed to launch '{}': {e}", target.display());
                return 1;
            }
        };
        let _job = KillOnCloseJob::bind(&child);
        match child.wait() {
            Ok(status) => status.code().unwrap_or(1),
            Err(e) => {
                eprintln!("nyx.com: failed waiting for '{}': {e}", target.display());
                1
            }
        }
    }

    pub const SIBLING_NAME: &str = "nyx.exe";
}

#[cfg(not(windows))]
mod platform {
    use std::ffi::OsString;
    use std::path::Path;
    use std::process::{Command, Stdio};

    pub fn launch(target: &Path, args: &[OsString], _cli: bool) -> i32 {
        match Command::new(target)
            .args(args)
            .stdin(Stdio::inherit())
            .stdout(Stdio::inherit())
            .stderr(Stdio::inherit())
            .status()
        {
            Ok(status) => status.code().unwrap_or(1),
            Err(e) => {
                eprintln!("nyx_com: failed to launch '{}': {e}", target.display());
                1
            }
        }
    }

    pub const SIBLING_NAME: &str = "nyx";
}

fn main() {
    let raw_args: Vec<std::ffi::OsString> = std::env::args_os().skip(1).collect();
    let lossy_args: Vec<String> = raw_args
        .iter()
        .map(|a| a.to_string_lossy().into_owned())
        .collect();
    let cli = is_cli_mode(&lossy_args);

    let current = match std::env::current_exe() {
        Ok(p) => p,
        Err(e) => {
            eprintln!("nyx.com: failed to locate current executable: {e}");
            std::process::exit(1);
        }
    };
    let target = match sibling_binary(&current, platform::SIBLING_NAME) {
        Ok(p) => p,
        Err(e) => {
            eprintln!("nyx.com: {e}");
            std::process::exit(1);
        }
    };
    if !target.is_file() {
        eprintln!(
            "nyx.com: sibling '{}' not found next to '{}'",
            platform::SIBLING_NAME,
            current.display()
        );
        std::process::exit(1);
    }

    std::process::exit(platform::launch(&target, &raw_args, cli));
}

#[cfg(test)]
mod tests {
    use super::{is_cli_mode, sibling_binary};
    use std::path::Path;

    fn args(items: &[&str]) -> Vec<String> {
        items.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn cli_mode_classification_matches_contract() {
        for cli in [
            &["api", "list"][..],
            &["check", "sim.nys"],
            &["run", "sim.nys"],
            &["material", "paths"],
            &["queue", "status"],
            &["store", "ls"],
            &["rpc"],
            &["calibrate"],
            &["--calibrate"],
            &["--batch", "proj.nyx.json"],
            &["--script", "quit"],
            &["model.nyx.json", "--script", "quit"],
            &["--version"],
            &["-V"],
            &["-VV"],
            &["--help"],
            &["-h"],
            &["--worker", "dir"],
            &["--worker-loop"],
        ] {
            assert!(is_cli_mode(&args(cli)), "expected CLI mode for {cli:?}");
        }

        for gui in [
            &[][..],
            &["model.nyx.json"],
            &["--size", "1280x800"],
            &["--workspace", "/tmp/ws"],
        ] {
            assert!(!is_cli_mode(&args(gui)), "expected GUI mode for {gui:?}");
        }
    }

    #[test]
    fn sibling_binary_resolves_adjacent_executable() {
        let cur = Path::new("/opt/nyx/bin/nyx.com");
        let got = sibling_binary(cur, "nyx.exe").unwrap();
        assert_eq!(got, Path::new("/opt/nyx/bin/nyx.exe"));
    }
}
