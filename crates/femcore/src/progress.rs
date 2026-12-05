// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! What a running solve is doing, and a way to stop it.
//!
//! A `Progress` is shared between the thread that solves and whoever watches it (the window, a script, a
//! test). It holds three things:
//!
//! * a **cancel flag**: the watcher calls `cancel()`; long loops in the solvers call `is_cancelled()` or `check()` once per
//!   iteration (assembly stages, each Krylov/LOBPCG/CG iteration, each fixed-point step, each Brillouin
//!   pump/Stokes pair) and return the error `"cancelled"` when the flag is set. A sparse factorisation
//!   cannot be interrupted half way, so a cancel during one takes effect when it finishes;
//! * the **current stage** (`"factorising the complex matrix: 161,625 unknowns"`) with its elapsed time and an
//!   optional fraction done, for the progress text in the window;
//! * the **stage log**: one plain-language line per finished stage with its duration, plus notes such as
//!   `"iteration 30: residual 3.1e-6"`. `solve::solve` appends it to `SolveResult::log`, so the window shows
//!   it and the autosaved run keeps it. With the environment variable `NYX_PROFILE` set every line is also
//!   echoed to stderr as it is written.
//!
//! The solvers do not take a `Progress` argument. `solve::solve_with` installs one for the current thread
//! (`install`) and the free functions below (`stage`, `note`, `is_cancelled`, `check`, `fraction`) use it; without an installed
//! one they do nothing, so library code and tests that call a solver directly are unaffected. Worker threads
//! spawned inside a solver do not see it; only the solving thread logs and checks the flag.

use std::cell::RefCell;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, MutexGuard};
use std::time::Instant;

/// The error text of a cancelled solve.
pub const CANCELLED: &str = "cancelled";

/// Longest stage log kept (further lines are dropped after one "log truncated" line).
const MAX_LOG_LINES: usize = 600;

struct Inner {
    /// stack of the stages currently running (outermost first): text and start time
    stack: Vec<(String, Instant)>,
    fraction: Option<f64>,
    log: Vec<String>,
    truncated: bool,
}

/// Shared state of one job. Create with `Progress::new()`.
pub struct Progress {
    cancel: AtomicBool,
    start: Instant,
    echo: bool,
    inner: Mutex<Inner>,
}

/// A snapshot for display.
#[derive(Clone, Debug, Default)]
pub struct Status {
    /// innermost running stage, empty before the first one
    pub stage: String,
    /// seconds in that stage
    pub stage_seconds: f64,
    /// seconds since the job started
    pub total_seconds: f64,
    pub fraction: Option<f64>,
    pub cancelled: bool,
}

impl Progress {
    pub fn new() -> Arc<Progress> {
        Arc::new(Progress {
            cancel: AtomicBool::new(false),
            start: Instant::now(),
            echo: std::env::var_os("NYX_PROFILE").is_some(),
            inner: Mutex::new(Inner {
                stack: vec![],
                fraction: None,
                log: vec![],
                truncated: false,
            }),
        })
    }

    #[inline]
    fn lock_inner(&self) -> MutexGuard<'_, Inner> {
        self.inner.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// Asks the solver to stop at its next check.
    #[inline]
    pub fn cancel(&self) {
        self.cancel.store(true, Ordering::Release);
    }

    /// Cheap, lock-free check of whether cancellation was requested on this `Progress`.
    #[inline]
    pub fn is_cancelled(&self) -> bool {
        self.cancel.load(Ordering::Acquire)
    }

    pub fn status(&self) -> Status {
        let g = self.lock_inner();
        let (stage, stage_seconds) = g
            .stack
            .last()
            .map(|(s, t)| (s.clone(), t.elapsed().as_secs_f64()))
            .unwrap_or_default();
        Status {
            stage,
            stage_seconds,
            total_seconds: self.start.elapsed().as_secs_f64(),
            fraction: g.fraction,
            cancelled: self.is_cancelled(),
        }
    }

    /// Shows the state of work done in another process (a worker, productivity plan P4): the stage it is in and for how long, the fraction
    /// done and its log so far replace what this `Progress` holds. The parent of a worker calls it for every status line the worker sends,
    /// so a front-end reads one `Progress` whether the solve runs in this process or in a child.
    pub fn mirror(
        &self,
        stage: &str,
        stage_seconds: f64,
        fraction: Option<f64>,
        log: Option<Vec<String>>,
    ) {
        let mut g = self.lock_inner();
        g.stack.clear();
        if !stage.is_empty() {
            let since = Instant::now()
                .checked_sub(std::time::Duration::from_secs_f64(stage_seconds.max(0.0)))
                .unwrap_or_else(Instant::now);
            g.stack.push((stage.to_string(), since));
        }
        g.fraction = fraction;
        if let Some(mut l) = log {
            l.truncate(MAX_LOG_LINES + 1);
            g.log = l;
        }
    }

    /// The finished-stage lines and notes so far.
    pub fn log(&self) -> Vec<String> {
        self.lock_inner().log.clone()
    }

    /// Adds a line to the log; returns its index (None when the log is full).
    fn push(&self, depth: usize, text: String) -> Option<usize> {
        let mut g = self.lock_inner();
        let line = format!("{}{}", "  ".repeat(depth), text);
        if self.echo {
            eprintln!("  [profile] {line}");
        }
        if g.log.len() >= MAX_LOG_LINES {
            if !g.truncated {
                g.truncated = true;
                g.log.push("... (stage log truncated)".into());
            }
            None
        } else {
            g.log.push(line);
            Some(g.log.len() - 1)
        }
    }

    /// Replaces a line written earlier (a stage line gets its duration when the stage ends).
    fn replace(&self, index: usize, depth: usize, text: String) {
        let mut g = self.lock_inner();
        let line = format!("{}{}", "  ".repeat(depth), text);
        if self.echo {
            eprintln!("  [profile] {line}");
        }
        if let Some(l) = g.log.get_mut(index) {
            *l = line;
        }
    }
}

thread_local! {
    static CURRENT: RefCell<Option<Arc<Progress>>> = const { RefCell::new(None) };
}

/// Makes `p` the progress of the current thread until the returned guard is dropped.
pub fn install(p: &Arc<Progress>) -> InstallGuard {
    let prev = CURRENT.with(|c| c.replace(Some(p.clone())));
    InstallGuard { prev }
}

pub struct InstallGuard {
    prev: Option<Arc<Progress>>,
}

impl Drop for InstallGuard {
    fn drop(&mut self) {
        let prev = self.prev.take();
        CURRENT.with(|c| *c.borrow_mut() = prev);
    }
}

/// The progress installed on this thread, if any.
pub fn current() -> Option<Arc<Progress>> {
    CURRENT.with(|c| c.borrow().clone())
}

fn profile_env() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("NYX_PROFILE").is_some())
}

/// A running stage: its line stands in the log from the start ("... running") and gets its duration when the guard is
/// dropped, so the log reads in the order things happened with sub-stages indented below their stage.
pub struct Stage {
    p: Option<Arc<Progress>>,
    line: Option<usize>,
    /// without an installed `Progress` the stage is only echoed to stderr when `NYX_PROFILE` is set
    local: Option<(String, Instant)>,
}

/// Starts a stage with a plain-language description, e.g. `stage(format!("assembling the stiffness matrix: {n} unknowns"))`.
/// Keep the guard alive for the duration of the stage.
pub fn stage(text: impl Into<String>) -> Stage {
    let Some(p) = current() else {
        return Stage {
            p: None,
            line: None,
            local: if profile_env() {
                Some((text.into(), Instant::now()))
            } else {
                None
            },
        };
    };
    let text: String = text.into();
    let depth = {
        let mut g = p.lock_inner();
        let depth = g.stack.len();
        g.stack.push((text.clone(), Instant::now()));
        g.fraction = None;
        depth
    };
    let line = p.push(depth, format!("{text} ..."));
    Stage {
        p: Some(p),
        line,
        local: None,
    }
}

impl Drop for Stage {
    fn drop(&mut self) {
        if let Some((text, t)) = self.local.take() {
            eprintln!("  [profile] {text}: {:.2} s", t.elapsed().as_secs_f64());
        }
        let Some(p) = self.p.take() else { return };
        let (text, secs, depth) = {
            let mut g = p.lock_inner();
            let Some((text, t)) = g.stack.pop() else {
                return;
            };
            g.fraction = None;
            (text, t.elapsed().as_secs_f64(), g.stack.len())
        };
        let suffix = if p.is_cancelled() { " (cancelled)" } else { "" };
        let done = format!("{text}: {secs:.2} s{suffix}");
        match self.line {
            Some(i) => p.replace(i, depth, done),
            None => {
                p.push(depth, done);
            }
        }
    }
}

/// Adds a line to the stage log (and to the display), e.g. `"iteration 30: residual 3.1e-6"`.
pub fn note(text: impl Into<String>) {
    if let Some(p) = current() {
        let depth = p.lock_inner().stack.len();
        p.push(depth, text.into());
    } else if profile_env() {
        eprintln!("  [profile] {}", text.into());
    }
}

/// Timing of a finished piece of work: `what` (the label) took `seconds`. Labels that start with four spaces are
/// fine-grained details (single multigrid set-up steps, mesher phases): they are only echoed to stderr under
/// `NYX_PROFILE` and kept out of the log shown to the user.
pub fn lap(what: &str, seconds: f64) {
    if what.starts_with("    ") {
        if profile_env() {
            eprintln!("  [profile] {what}: {seconds:.3} s");
        }
    } else {
        note(format!("{}: {seconds:.3} s", what.trim()));
    }
}

/// `lap` for the time since `t`, then restarts `t` (the helper the kernels use between their stages).
pub fn lap_since(t: &mut std::time::Instant, what: &str) {
    lap(what, t.elapsed().as_secs_f64());
    *t = std::time::Instant::now();
}

/// Fraction (0..1) of the current stage that is done, for a progress bar.
pub fn fraction(f: f64) {
    if let Some(p) = current() {
        p.lock_inner().fraction = Some(f.clamp(0.0, 1.0));
    }
}

/// Cheap, race-free, allocation-free cooperative cancellation probe on the current thread's installed `Progress`.
#[inline]
pub fn is_cancelled() -> bool {
    CURRENT.with(|c| c.borrow().as_ref().is_some_and(|p| p.is_cancelled()))
}

/// `Err("cancelled")` when the watcher asked to stop; call it once per iteration of a long loop.
#[inline]
pub fn check() -> Result<(), String> {
    if is_cancelled() {
        Err(CANCELLED.to_string())
    } else {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stages_are_logged_with_nesting_and_cancel_is_seen() {
        let p = Progress::new();
        let _g = install(&p);
        {
            let _outer = stage("outer");
            {
                let _inner = stage("inner");
                note("a note");
                assert_eq!(p.status().stage, "inner");
            }
            assert_eq!(p.status().stage, "outer");
        }
        let log = p.log();
        // in the order things happened: the stage, its sub-stage, the note inside it
        assert!(
            log[0].starts_with("outer: ") && log[0].contains(" s"),
            "{log:?}"
        );
        assert!(log[1].starts_with("  inner: "), "{log:?}");
        assert!(log[2].starts_with("    a note"), "{log:?}");
        assert!(!is_cancelled());
        assert!(check().is_ok());
        p.cancel();
        assert!(is_cancelled());
        assert_eq!(check().unwrap_err(), CANCELLED);
    }

    #[test]
    fn without_an_installed_progress_everything_is_a_no_op() {
        let _s = stage("nothing");
        note("nothing");
        assert!(!is_cancelled());
        assert!(check().is_ok());
    }

    #[test]
    fn poisoned_mutex_recovers_cleanly_without_panicking() {
        let p = Progress::new();
        let p_bg = p.clone();
        let _ = std::thread::spawn(move || {
            let _guard = p_bg.inner.lock().unwrap();
            panic!("simulate panic while holding Progress::inner lock");
        })
        .join();
        assert!(p.inner.is_poisoned());

        let _g = install(&p);
        {
            let _s = stage("after-poison");
            fraction(0.5);
            note("recovered note");
            let st = p.status();
            assert_eq!(st.stage, "after-poison");
            assert_eq!(st.fraction, Some(0.5));
        }
        p.mirror("worker-stage", 1.25, Some(0.75), None);
        assert_eq!(p.status().stage, "worker-stage");
        assert!(!p.log().is_empty());
        assert!(!is_cancelled());
        p.cancel();
        assert!(is_cancelled());
        assert_eq!(check().unwrap_err(), CANCELLED);
    }
}
