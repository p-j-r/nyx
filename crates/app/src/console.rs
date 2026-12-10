// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The console of the command-line modes on Windows (ADR 123). `nyx.exe` is a program of the GUI subsystem, so starting it from Explorer, the Start
//! menu or a shortcut opens no console window. The command-line modes (`api`, `check`, `run`, `material`, `queue`, `store`, `rpc`, `--batch`, `--version`, `--help`)
//! print to the console of the terminal that started it: `attach_parent` joins that console and points the standard handles at it when the caller
//! did not redirect them. When the caller redirected them (`FILE_TYPE_PIPE` or `FILE_TYPE_DISK`) they are never overwritten, and `FlushFileBuffers`
//! keeps disk-redirected files updated live.
//! Other platforms have nothing to do: there the same executable always has a terminal or none, as it is started.

/// Whether the arguments ask for a command-line mode that prints (and so needs the console of the terminal).
pub fn wants_console(args: &[String]) -> bool {
    matches!(
        args.first().map(String::as_str),
        Some(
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
                | "--version"
                | "-V"
                | "-VV"
                | "--help"
                | "-h"
        )
    )
}

#[cfg(any(windows, test))]
#[derive(Debug)]
struct FlushPolicy {
    interval: std::time::Duration,
    flushed_first: bool,
    last_flush: Option<std::time::Instant>,
}

#[cfg(any(windows, test))]
impl FlushPolicy {
    fn new(interval: std::time::Duration) -> Self {
        Self {
            interval,
            flushed_first: false,
            last_flush: None,
        }
    }

    fn should_flush(&mut self, now: std::time::Instant) -> bool {
        if !self.flushed_first {
            self.flushed_first = true;
            self.last_flush = Some(now);
            return true;
        }
        if self
            .last_flush
            .is_none_or(|prev| now.saturating_duration_since(prev) >= self.interval)
        {
            self.last_flush = Some(now);
            return true;
        }
        false
    }

    #[cfg(windows)]
    fn mark_flushed(&mut self, now: std::time::Instant) {
        self.flushed_first = true;
        self.last_flush = Some(now);
    }
}

#[cfg(windows)]
mod win_io {
    use super::FlushPolicy;
    use std::os::windows::io::{IntoRawHandle, RawHandle};
    use std::sync::{Mutex, OnceLock};
    use std::time::{Duration, Instant};

    type Handle = *mut core::ffi::c_void;
    const _: () = assert!(std::mem::size_of::<Handle>() == std::mem::size_of::<RawHandle>());

    const ATTACH_PARENT_PROCESS: u32 = u32::MAX;
    pub(super) const STD_INPUT_HANDLE: u32 = -10i32 as u32;
    pub(super) const STD_OUTPUT_HANDLE: u32 = -11i32 as u32;
    pub(super) const STD_ERROR_HANDLE: u32 = -12i32 as u32;

    const FILE_TYPE_UNKNOWN: u32 = 0x0000;
    const FILE_TYPE_DISK: u32 = 0x0001;
    const FILE_TYPE_PIPE: u32 = 0x0003;
    const FLUSH_INTERVAL: Duration = Duration::from_millis(250);

    #[link(name = "kernel32")]
    extern "system" {
        fn AttachConsole(process_id: u32) -> i32;
        fn GetStdHandle(which: u32) -> Handle;
        fn SetStdHandle(which: u32, handle: Handle) -> i32;
        fn GetFileType(handle: Handle) -> u32;
        fn FlushFileBuffers(handle: Handle) -> i32;
    }

    fn is_missing(h: Handle) -> bool {
        if h.is_null() || h as isize == -1 {
            return true;
        }
        // SAFETY: `h` is a non-null, non-`INVALID_HANDLE_VALUE` standard handle.
        unsafe { GetFileType(h) == FILE_TYPE_UNKNOWN }
    }

    fn is_redirected(h: Handle) -> bool {
        if h.is_null() || h as isize == -1 {
            return false;
        }
        // SAFETY: `h` is non-null and != `INVALID_HANDLE_VALUE`.
        matches!(unsafe { GetFileType(h) }, FILE_TYPE_DISK | FILE_TYPE_PIPE)
    }

    fn disk_flusher(which: u32) -> &'static Mutex<FlushPolicy> {
        static STDOUT_FLUSHER: OnceLock<Mutex<FlushPolicy>> = OnceLock::new();
        static STDERR_FLUSHER: OnceLock<Mutex<FlushPolicy>> = OnceLock::new();
        if which == STD_ERROR_HANDLE {
            STDERR_FLUSHER.get_or_init(|| Mutex::new(FlushPolicy::new(FLUSH_INTERVAL)))
        } else {
            STDOUT_FLUSHER.get_or_init(|| Mutex::new(FlushPolicy::new(FLUSH_INTERVAL)))
        }
    }

    pub(super) fn flush_disk_handle(which: u32, force: bool) {
        // SAFETY: `which` is `STD_OUTPUT_HANDLE` or `STD_ERROR_HANDLE`.
        let h = unsafe { GetStdHandle(which) };
        if h.is_null() || h as isize == -1 {
            return;
        }
        // SAFETY: `h` is a live non-null standard handle.
        if unsafe { GetFileType(h) } != FILE_TYPE_DISK {
            return;
        }
        let Ok(mut policy) = disk_flusher(which).lock() else {
            // SAFETY: fallback direct flush if mutex poisoned.
            unsafe {
                let _ = FlushFileBuffers(h);
            }
            return;
        };
        let now = Instant::now();
        let do_flush = if force {
            policy.mark_flushed(now);
            true
        } else {
            policy.should_flush(now)
        };
        if do_flush {
            // SAFETY: `h` is a verified `FILE_TYPE_DISK` standard handle.
            unsafe {
                let _ = FlushFileBuffers(h);
            }
        }
    }

    pub(super) fn attach_parent() {
        // SAFETY: `GetStdHandle` is called only with valid Win32 `STD_*_HANDLE` constants.
        let out_h = unsafe { GetStdHandle(STD_OUTPUT_HANDLE) };
        let err_h = unsafe { GetStdHandle(STD_ERROR_HANDLE) };
        let out_redirected = is_redirected(out_h);
        let err_redirected = is_redirected(err_h);
        let out_missing = !out_redirected && is_missing(out_h);
        let err_missing = !err_redirected && is_missing(err_h);

        // SAFETY: `AttachConsole(ATTACH_PARENT_PROCESS)` uses the Win32 sentinel `0xFFFF_FFFF` with
        // matching `extern "system"` ABI (`BOOL AttachConsole(DWORD)`), takes no pointers, and returns
        // zero if the parent process has no console.
        if unsafe { AttachConsole(ATTACH_PARENT_PROCESS) } == 0 {
            return;
        }

        if out_missing {
            if let Ok(f) = std::fs::OpenOptions::new().write(true).open("CONOUT$") {
                let h = f.into_raw_handle() as Handle;
                if !h.is_null() && h as isize != -1 {
                    // SAFETY: `h` is a live `CONOUT$` handle leaked for process lifetime.
                    let _ = unsafe { SetStdHandle(STD_OUTPUT_HANDLE, h) };
                    if err_missing {
                        let _ = unsafe { SetStdHandle(STD_ERROR_HANDLE, h) };
                    }
                }
            }
        } else if err_missing {
            if let Ok(f) = std::fs::OpenOptions::new().write(true).open("CONOUT$") {
                let h = f.into_raw_handle() as Handle;
                if !h.is_null() && h as isize != -1 {
                    // SAFETY: `h` is a live `CONOUT$` handle leaked for process lifetime.
                    let _ = unsafe { SetStdHandle(STD_ERROR_HANDLE, h) };
                }
            }
        }

        // SAFETY: `STD_INPUT_HANDLE` is a valid Win32 `GetStdHandle` selector.
        let in_h = unsafe { GetStdHandle(STD_INPUT_HANDLE) };
        if !is_redirected(in_h) && is_missing(in_h) {
            if let Ok(f) = std::fs::OpenOptions::new().read(true).open("CONIN$") {
                let h = f.into_raw_handle() as Handle;
                if !h.is_null() && h as isize != -1 {
                    // SAFETY: `h` is a live `CONIN$` handle leaked for process lifetime.
                    let _ = unsafe { SetStdHandle(STD_INPUT_HANDLE, h) };
                }
            }
        }

        if (out_missing || err_missing) && !out_redirected && !err_redirected {
            use std::io::Write as _;
            let mut err = std::io::stderr().lock();
            let _ = writeln!(
                err,
                "nyx: GUI-subsystem nyx.exe was launched unredirected from a terminal and does not block; invoke nyx (nyx.com) for synchronous CLI output and exit codes."
            );
            let _ = err.flush();
        }
    }
}

/// Joins the console of the parent process, when it has one, for the command-line modes. Never fails: without a console the output goes nowhere,
/// as it does for any program of the GUI subsystem.
#[cfg(windows)]
pub fn attach_parent() {
    win_io::attach_parent();
}

#[cfg(not(windows))]
pub fn attach_parent() {}

/// Flushes Windows NTFS file buffers for `STD_OUTPUT_HANDLE` when redirected to a file (`FILE_TYPE_DISK`).
#[cfg(windows)]
pub fn note_stdout_write() {
    win_io::flush_disk_handle(win_io::STD_OUTPUT_HANDLE, false);
}

#[cfg(not(windows))]
pub fn note_stdout_write() {}

/// Flushes Windows NTFS file buffers for `STD_ERROR_HANDLE` when redirected to a file (`FILE_TYPE_DISK`).
#[cfg(windows)]
pub fn note_stderr_write() {
    win_io::flush_disk_handle(win_io::STD_ERROR_HANDLE, false);
}

#[cfg(not(windows))]
pub fn note_stderr_write() {}

/// Flushes standard streams and forces Win32 `FlushFileBuffers` on disk-backed stdout/stderr before exit.
pub fn flush_std_files() {
    use std::io::Write as _;
    let _ = std::io::stdout().flush();
    let _ = std::io::stderr().flush();
    #[cfg(windows)]
    {
        win_io::flush_disk_handle(win_io::STD_OUTPUT_HANDLE, true);
        win_io::flush_disk_handle(win_io::STD_ERROR_HANDLE, true);
    }
}

#[cfg(test)]
mod tests {
    use super::{wants_console, FlushPolicy};
    use std::time::{Duration, Instant};

    fn args(a: &[&str]) -> Vec<String> {
        a.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn the_command_line_modes_get_the_console_and_the_window_does_not() {
        for a in [
            &["api", "list"][..],
            &["check", "x.nys"],
            &["run", "x.nys"],
            &["material", "list"],
            &["queue", "list"],
            &["store", "ls"],
            &["rpc"],
            &["calibrate"],
            &["--calibrate", "--json"],
            &["--batch", "p.nyx.json"],
            &["--version"],
            &["--help"],
            &["-V"],
            &["-VV"],
            &["-h"],
        ] {
            assert!(wants_console(&args(a)), "{a:?}");
        }
        for a in [
            &[][..],
            &["model.nyx.json"],
            &["--size", "1400x860"],
            &["--script", "quit"],
            &["--job", "dir"],
            &["--worker"],
            &["--worker-loop"],
        ] {
            assert!(!wants_console(&args(a)), "{a:?}");
        }
    }

    #[test]
    fn disk_flush_policy_flushes_first_write_then_throttles_at_250ms() {
        let t0 = Instant::now();
        let mut p = FlushPolicy::new(Duration::from_millis(250));
        assert!(p.should_flush(t0), "first write must flush immediately");
        assert!(
            !p.should_flush(t0 + Duration::from_millis(100)),
            "write before 250ms should be throttled"
        );
        assert!(
            !p.should_flush(t0 + Duration::from_millis(249)),
            "write at 249ms should still be throttled"
        );
        assert!(
            p.should_flush(t0 + Duration::from_millis(250)),
            "write at >= 250ms must flush"
        );
        assert!(
            !p.should_flush(t0 + Duration::from_millis(300)),
            "interval resets after flush"
        );
    }
}
