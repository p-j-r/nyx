// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Pure-Rust synchronous local subprocess pool talking framed `monty_proto` over stdio pipes.
//!
//! Replaces `monty-pool` (and its `tokio`/`tonic`/`rustls` dependency tree) with direct `std::process::Command`
//! management, OS-level containment (`JobObject` on Windows, `PR_SET_PDEATHSIG` on Linux), `.env_clear()` with
//! minimal OS runtime forwarding, and a dedicated stdout reader thread + `mpsc::sync_channel` for wall-clock
//! timeouts.

use std::borrow::Cow;
use std::error;
use std::fmt;
use std::io::{self, BufReader, Write};
use std::mem;
use std::path::PathBuf;
use std::process::{Child, ChildStdin, Command, ExitStatus, Stdio};
use std::sync::{mpsc, Arc, Condvar, Mutex};
use std::thread::{self, JoinHandle};
use std::time::{Duration, Instant};

use monty_proto::{
    encode_framed_into, ext_result_to_proto, future_results_to_proto, import_stubs_from_answer,
    named_values_to_proto, os_call_from_proto, pb, BudgetVec, FrameError, FrameReader,
    OpeningRequest, ProtoConvertError, PROTOCOL_VERSION,
};
use monty_types::{
    AssertMessageAnnotations, CallArgs, ExcType, ExecutionClock, ExtFunctionResult, ModuleFile,
    MontyException, MontyObject, MontyUuid, NameLookupResult, NamedValues, OsFunctionCall,
    OsPolicy, PrintStream, ResourceLimits, SleepMode, SourceRange, TypeCheckingConfig,
    DEFAULT_MAX_SUSPENSIONS, IMPORT_STUBS_CALL_ID, MONTY_VERSION, OOM_EXIT_CODE,
};

/// Default grace period added to sandbox feed/turn deadlines before the host kills the worker.
pub const DEFAULT_DURATION_LIMIT_GRACE: Duration = Duration::from_secs(1);

/// Default checkout limit per worker before recycling.
pub const DEFAULT_MAX_CHECKOUTS_PER_WORKER: u32 = 1000;

/// Grace period given to a worker that announced `FatalError` or exited via OOM to finish exiting
/// cleanly so its exit code is observed before force-killing.
const FATAL_EXIT_GRACE: Duration = Duration::from_millis(150);

/// Grace period given to idle workers during `Pool::close` after sending `Shutdown`.
const SHUTDOWN_EXIT_GRACE: Duration = Duration::from_millis(500);

/// Initial capacity of the reused frame send buffer.
const SEND_BUF_CAPACITY: usize = 1024;

/// Maximum retained capacity of the reused send buffer.
const RETAIN_BUF_MAX: usize = 64 * 1024;

/// Placeholder mount specification kept for call-site compatibility with `monty_pool::Checkout`.
#[derive(Debug, Clone)]
pub struct MountSpec;

/// Configuration for a local subprocess [`Pool`].
#[derive(Debug, Clone)]
pub struct PoolConfig {
    pub min_processes: usize,
    pub max_processes: usize,
    pub binary_path: PathBuf,
    pub checkout_timeout: Option<Duration>,
    pub request_timeout: Option<Duration>,
    pub feed_duration_limit_grace: Option<Duration>,
    pub turn_duration_limit_grace: Option<Duration>,
    pub max_checkouts_per_worker: Option<u32>,
}

impl PoolConfig {
    /// Creates a local subprocess pool configuration for `binary_path`.
    pub fn subprocess(binary_path: impl Into<PathBuf>) -> Self {
        Self {
            min_processes: 1,
            max_processes: thread::available_parallelism().map_or(4, std::num::NonZero::get),
            binary_path: binary_path.into(),
            checkout_timeout: None,
            request_timeout: None,
            feed_duration_limit_grace: Some(DEFAULT_DURATION_LIMIT_GRACE),
            turn_duration_limit_grace: Some(DEFAULT_DURATION_LIMIT_GRACE),
            max_checkouts_per_worker: Some(DEFAULT_MAX_CHECKOUTS_PER_WORKER),
        }
    }
}

/// Configuration for the REPL session created on a [`Checkout`].
#[derive(Debug, Clone)]
pub struct ReplConfig {
    pub script_name: String,
    pub limits: Option<ResourceLimits>,
    pub type_check: bool,
    pub type_check_stubs: Option<String>,
    pub type_check_config: TypeCheckingConfig,
    pub assert_message_annotations: AssertMessageAnnotations,
    pub print_flush_interval: Option<Duration>,
    pub os_policy: OsPolicy,
}

impl Default for ReplConfig {
    fn default() -> Self {
        Self {
            script_name: "main.py".to_owned(),
            limits: None,
            type_check: false,
            type_check_stubs: None,
            type_check_config: TypeCheckingConfig::default(),
            assert_message_annotations: AssertMessageAnnotations::default(),
            print_flush_interval: None,
            os_policy: OsPolicy::default(),
        }
    }
}

/// Why a pool operation failed.
#[derive(Debug)]
pub enum PoolError {
    Crashed {
        status: Option<ExitStatus>,
        cause: CrashCause,
    },
    Timeout {
        timeout: Duration,
    },
    Protocol(Cow<'static, str>),
    Runtime(MontyException),
    Typing(String),
    Exhausted,
    Spawn(String),
    Configuration(String),
    Finished,
}

/// How the pool learned a worker died.
#[derive(Debug)]
pub enum CrashCause {
    Vanished { context: String },
    Announced { reason: String },
}

impl fmt::Display for PoolError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Crashed { status, cause } => {
                match cause {
                    CrashCause::Announced { reason } => {
                        write!(f, "monty worker crashed: {reason}")?
                    }
                    CrashCause::Vanished { context } => {
                        write!(f, "monty worker crashed while {context}")?
                    }
                }
                match status {
                    Some(status) => write!(f, " ({status})"),
                    None => Ok(()),
                }
            }
            Self::Timeout { timeout } => {
                write!(
                    f,
                    "monty worker killed after exceeding request timeout of {timeout:?}"
                )
            }
            Self::Protocol(msg) => write!(f, "monty worker protocol error: {msg}"),
            Self::Runtime(exc) => write!(f, "{exc}"),
            Self::Typing(diagnostics) => write!(f, "type checking failed:\n{diagnostics}"),
            Self::Exhausted => {
                f.write_str("no monty worker became available within the checkout timeout")
            }
            Self::Spawn(msg) => write!(f, "failed to spawn monty worker: {msg}"),
            Self::Configuration(msg) => f.write_str(msg),
            Self::Finished => f.write_str("this checkout has already been finished"),
        }
    }
}

impl error::Error for PoolError {
    fn source(&self) -> Option<&(dyn error::Error + 'static)> {
        match self {
            Self::Runtime(exc) => Some(exc),
            _ => None,
        }
    }
}

/// How a protocol turn ended.
#[derive(Debug)]
#[allow(dead_code)]
pub enum TurnEvent {
    FunctionCall {
        function_name: String,
        args: CallArgs,
        call_id: u32,
        object_id: Option<MontyUuid>,
        allow_eager_await: bool,
        position: SourceRange,
    },
    OsCall {
        function_name: String,
        args: CallArgs,
        call_id: u32,
        allow_eager_await: bool,
        system_sleep: Option<Duration>,
        position: SourceRange,
    },
    NameLookup {
        name: String,
        object_id: Option<MontyUuid>,
        position: SourceRange,
    },
    ResolveFutures {
        pending_call_ids: Vec<u32>,
        position: SourceRange,
    },
    Complete(MontyObject),
}

/// The caller's answer to a [`TurnEvent::FunctionCall`] or [`TurnEvent::OsCall`].
#[derive(Debug)]
#[allow(dead_code)]
pub enum ResumeValue {
    Return(MontyObject),
    Error(MontyException),
    Future,
    NotFound,
    ModuleFile(ModuleFile),
    NotHandled,
}

/// Synchronous print callback invoked as sandbox `print()` fragments arrive.
pub type OnPrint<'a> = &'a mut (dyn FnMut(PrintStream, &str) + Send);

/// Adapts a synchronous print sink to [`OnPrint`].
pub fn on_print_sync<F>(sink: F) -> F
where
    F: FnMut(PrintStream, &str) + Send,
{
    sink
}

// ============================================================================
// Windows Job Object Containment
// ============================================================================

#[cfg(windows)]
mod win_job {
    use std::ffi::c_void;
    use std::io;
    use std::os::windows::io::AsRawHandle;
    use std::process::Child;
    use std::ptr;

    const JOB_OBJECT_BASIC_UI_RESTRICTIONS_CLASS: u32 = 4;
    const JOB_OBJECT_EXTENDED_LIMIT_INFORMATION_CLASS: u32 = 9;

    const JOB_OBJECT_LIMIT_ACTIVE_PROCESS: u32 = 0x0000_0008;
    const JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE: u32 = 0x0000_2000;

    const JOB_OBJECT_UILIMIT_HANDLES: u32 = 0x0000_0001;
    const JOB_OBJECT_UILIMIT_READCLIPBOARD: u32 = 0x0000_0002;
    const JOB_OBJECT_UILIMIT_WRITECLIPBOARD: u32 = 0x0000_0004;
    const JOB_OBJECT_UILIMIT_SYSTEMPARAMETERS: u32 = 0x0000_0008;
    const JOB_OBJECT_UILIMIT_DISPLAYSETTINGS: u32 = 0x0000_0010;
    const JOB_OBJECT_UILIMIT_GLOBALATOMS: u32 = 0x0000_0020;
    const JOB_OBJECT_UILIMIT_DESKTOP: u32 = 0x0000_0040;
    const JOB_OBJECT_UILIMIT_EXITWINDOWS: u32 = 0x0000_0080;

    const JOB_OBJECT_UILIMIT_ALL: u32 = JOB_OBJECT_UILIMIT_HANDLES
        | JOB_OBJECT_UILIMIT_READCLIPBOARD
        | JOB_OBJECT_UILIMIT_WRITECLIPBOARD
        | JOB_OBJECT_UILIMIT_SYSTEMPARAMETERS
        | JOB_OBJECT_UILIMIT_DISPLAYSETTINGS
        | JOB_OBJECT_UILIMIT_GLOBALATOMS
        | JOB_OBJECT_UILIMIT_DESKTOP
        | JOB_OBJECT_UILIMIT_EXITWINDOWS;

    #[repr(C)]
    #[derive(Default)]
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
    #[derive(Default)]
    struct IoCounters {
        read_operation_count: u64,
        write_operation_count: u64,
        other_operation_count: u64,
        read_transfer_count: u64,
        write_transfer_count: u64,
        other_transfer_count: u64,
    }

    #[repr(C)]
    #[derive(Default)]
    struct JobObjectExtendedLimitInformation {
        basic: JobObjectBasicLimitInformation,
        io_info: IoCounters,
        process_memory_limit: usize,
        job_memory_limit: usize,
        peak_process_memory_used: usize,
        peak_job_memory_used: usize,
    }

    #[repr(C)]
    #[derive(Default)]
    struct JobObjectBasicUiRestrictions {
        ui_restrictions_class: u32,
    }

    #[link(name = "kernel32")]
    extern "system" {
        fn CreateJobObjectW(attributes: *const c_void, name: *const u16) -> *mut c_void;
        fn SetInformationJobObject(
            job: *mut c_void,
            info_class: u32,
            info: *const c_void,
            info_len: u32,
        ) -> i32;
        fn AssignProcessToJobObject(job: *mut c_void, process: *mut c_void) -> i32;
        fn TerminateJobObject(job: *mut c_void, exit_code: u32) -> i32;
        fn CloseHandle(handle: *mut c_void) -> i32;
    }

    pub(super) struct ChildJob {
        handle: *mut c_void,
    }

    // SAFETY: Win32 kernel Job Object handles are process-wide kernel handles safe to send/close
    // across threads.
    unsafe impl Send for ChildJob {}
    // SAFETY: Synchronized via `&mut self` / `&self` kernel calls.
    unsafe impl Sync for ChildJob {}

    impl ChildJob {
        pub(super) fn assign_restricted(child: &Child) -> io::Result<Self> {
            // SAFETY: Creates an anonymous Win32 Job Object with valid info structs and assigns the
            // live child process handle owned by `child`.
            unsafe {
                let job = CreateJobObjectW(ptr::null(), ptr::null());
                if job.is_null() {
                    return Err(io::Error::last_os_error());
                }

                let mut ext = JobObjectExtendedLimitInformation::default();
                ext.basic.limit_flags =
                    JOB_OBJECT_LIMIT_ACTIVE_PROCESS | JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE;
                ext.basic.active_process_limit = 1;
                if SetInformationJobObject(
                    job,
                    JOB_OBJECT_EXTENDED_LIMIT_INFORMATION_CLASS,
                    (&raw const ext).cast(),
                    std::mem::size_of::<JobObjectExtendedLimitInformation>() as u32,
                ) == 0
                {
                    let err = io::Error::last_os_error();
                    CloseHandle(job);
                    return Err(err);
                }

                let ui = JobObjectBasicUiRestrictions {
                    ui_restrictions_class: JOB_OBJECT_UILIMIT_ALL,
                };
                if SetInformationJobObject(
                    job,
                    JOB_OBJECT_BASIC_UI_RESTRICTIONS_CLASS,
                    (&raw const ui).cast(),
                    std::mem::size_of::<JobObjectBasicUiRestrictions>() as u32,
                ) == 0
                {
                    let err = io::Error::last_os_error();
                    CloseHandle(job);
                    return Err(err);
                }

                if AssignProcessToJobObject(job, child.as_raw_handle()) == 0 {
                    let err = io::Error::last_os_error();
                    CloseHandle(job);
                    return Err(err);
                }

                Ok(Self { handle: job })
            }
        }

        pub(super) fn terminate(&self, exit_code: u32) {
            if !self.handle.is_null() {
                // SAFETY: `self.handle` is a valid Job Object owned by `self`.
                unsafe {
                    let _ = TerminateJobObject(self.handle, exit_code);
                }
            }
        }
    }

    impl Drop for ChildJob {
        fn drop(&mut self) {
            if !self.handle.is_null() {
                // SAFETY: `self.handle` is owned by `self` and closed once on drop; `KILL_ON_JOB_CLOSE`
                // ensures any surviving process in the job is terminated.
                unsafe {
                    let _ = TerminateJobObject(self.handle, 1);
                    let _ = CloseHandle(self.handle);
                }
                self.handle = ptr::null_mut();
            }
        }
    }
}

// ============================================================================
// Subprocess Worker Transport
// ============================================================================

type EventMsg = Result<Option<pb::WorkerEvent>, FrameError>;

enum RecvError {
    Timeout,
    Frame(FrameError),
}

struct SubprocessWorker {
    child: Child,
    #[cfg(windows)]
    job: Option<win_job::ChildJob>,
    stdin: Option<ChildStdin>,
    rx: Option<mpsc::Receiver<EventMsg>>,
    reader_thread: Option<JoinHandle<()>>,
    send_buf: Vec<u8>,
    checkouts_served: u32,
    reaped: bool,
}

impl SubprocessWorker {
    fn spawn(binary_path: &PathBuf) -> Result<Self, PoolError> {
        let mut command = Command::new(binary_path);
        command
            .arg("subprocess")
            .env_clear()
            .stdin(Stdio::piped())
            .stdout(Stdio::piped());

        // Forward strictly minimal OS runtime variables only if set in the host environment.
        for var in ["SystemRoot", "WINDIR", "PATH", "LD_LIBRARY_PATH"] {
            if let Some(val) = std::env::var_os(var) {
                command.env(var, val);
            }
        }

        #[cfg(windows)]
        {
            use std::os::windows::process::CommandExt;
            const CREATE_NO_WINDOW: u32 = 0x0800_0000;
            command.creation_flags(CREATE_NO_WINDOW);
        }

        #[cfg(all(unix, target_os = "linux"))]
        {
            use std::os::unix::process::CommandExt;
            extern "C" {
                fn getpid() -> core::ffi::c_int;
                fn getppid() -> core::ffi::c_int;
                fn prctl(option: core::ffi::c_int, ...) -> core::ffi::c_int;
                fn _exit(status: core::ffi::c_int) -> !;
            }
            const PR_SET_PDEATHSIG: core::ffi::c_int = 1;
            const SIGKILL: core::ffi::c_ulong = 9;
            // SAFETY: `getpid()` has no preconditions and returns the caller's PID.
            let expected_ppid = unsafe { getpid() };
            // SAFETY: Runs between `fork` and `exec` in the child; uses only async-signal-safe
            // syscalls (`prctl`, `getppid`, `_exit`) and returns `io::Error` on failure.
            unsafe {
                command.pre_exec(move || {
                    if prctl(
                        PR_SET_PDEATHSIG,
                        SIGKILL,
                        0 as core::ffi::c_ulong,
                        0 as core::ffi::c_ulong,
                        0 as core::ffi::c_ulong,
                    ) != 0
                    {
                        return Err(io::Error::last_os_error());
                    }
                    if getppid() != expected_ppid {
                        _exit(1);
                    }
                    Ok(())
                });
            }
        }

        let mut child = command
            .spawn()
            .map_err(|err| PoolError::Spawn(format!("{}: {err}", binary_path.display())))?;

        #[cfg(windows)]
        let job = match win_job::ChildJob::assign_restricted(&child) {
            Ok(job) => Some(job),
            Err(err) => {
                let _ = child.kill();
                let _ = child.wait();
                return Err(PoolError::Spawn(format!(
                    "{}: failed to assign restricted JobObject: {err}",
                    binary_path.display()
                )));
            }
        };

        let stdin = child.stdin.take().expect("piped stdin");
        let stdout = child.stdout.take().expect("piped stdout");
        let (tx, rx) = mpsc::sync_channel::<EventMsg>(64);
        let reader_thread = thread::Builder::new()
            .name("nyx-worker-stdout".to_owned())
            .spawn(move || {
                let mut reader = FrameReader::new(BufReader::new(stdout));
                loop {
                    let msg = reader.read::<pb::WorkerEvent>();
                    let done = !matches!(msg, Ok(Some(_)));
                    if tx.send(msg).is_err() || done {
                        break;
                    }
                }
            })
            .map_err(|err| {
                let _ = child.kill();
                let _ = child.wait();
                PoolError::Spawn(format!("failed to spawn stdout reader thread: {err}"))
            })?;

        Ok(Self {
            child,
            #[cfg(windows)]
            job,
            stdin: Some(stdin),
            rx: Some(rx),
            reader_thread: Some(reader_thread),
            send_buf: Vec::with_capacity(SEND_BUF_CAPACITY),
            checkouts_served: 0,
            reaped: false,
        })
    }

    fn send(
        &mut self,
        request: &pb::ClientRequest,
        opening: Option<&pb::Configure>,
    ) -> Result<(), FrameError> {
        match opening {
            Some(configure) => {
                let frame = OpeningRequest::new(configure, request)
                    .expect("only a `Feed` or `Load` opens a session");
                encode_framed_into(&frame, &mut self.send_buf)?;
            }
            None => {
                encode_framed_into(request, &mut self.send_buf)?;
            }
        }
        let Some(stdin) = self.stdin.as_mut() else {
            return Err(FrameError::Io(io::Error::new(
                io::ErrorKind::BrokenPipe,
                "worker stdin already closed",
            )));
        };
        stdin.write_all(&self.send_buf)?;
        stdin.flush()?;
        if self.send_buf.capacity() > RETAIN_BUF_MAX {
            self.send_buf = Vec::with_capacity(SEND_BUF_CAPACITY);
        }
        Ok(())
    }

    fn recv_until(&mut self, deadline: Option<Instant>) -> Result<pb::WorkerEvent, RecvError> {
        let Some(rx) = self.rx.as_ref() else {
            return Err(RecvError::Frame(FrameError::Truncated));
        };
        let msg = match deadline {
            Some(dl) => {
                let now = Instant::now();
                if now >= dl {
                    return Err(RecvError::Timeout);
                }
                match rx.recv_timeout(dl.saturating_duration_since(now)) {
                    Ok(msg) => msg,
                    Err(mpsc::RecvTimeoutError::Timeout) => return Err(RecvError::Timeout),
                    Err(mpsc::RecvTimeoutError::Disconnected) => {
                        return Err(RecvError::Frame(FrameError::Truncated));
                    }
                }
            }
            None => match rx.recv() {
                Ok(msg) => msg,
                Err(_) => return Err(RecvError::Frame(FrameError::Truncated)),
            },
        };
        match msg {
            Ok(Some(mut event)) => {
                event.traceparent = None;
                Ok(event)
            }
            Ok(None) => Err(RecvError::Frame(FrameError::Truncated)),
            Err(err) => Err(RecvError::Frame(err)),
        }
    }

    fn is_dead(&mut self) -> bool {
        if self.reaped {
            return true;
        }
        match self.child.try_wait() {
            Ok(Some(_)) => {
                self.reaped = true;
                true
            }
            Ok(None) => false,
            Err(_) => true,
        }
    }

    fn reap_or_kill(&mut self, grace: Duration) -> Option<ExitStatus> {
        drop(self.stdin.take());
        let deadline = Instant::now() + grace;
        loop {
            if let Ok(Some(status)) = self.child.try_wait() {
                self.reaped = true;
                drop(self.rx.take());
                if let Some(handle) = self.reader_thread.take() {
                    let _ = handle.join();
                }
                return Some(status);
            }
            if Instant::now() >= deadline {
                break;
            }
            thread::sleep(Duration::from_millis(2));
        }
        self.kill_and_reap()
    }

    fn kill_and_reap(&mut self) -> Option<ExitStatus> {
        if self.reaped {
            drop(self.stdin.take());
            drop(self.rx.take());
            if let Some(handle) = self.reader_thread.take() {
                let _ = handle.join();
            }
            return None;
        }
        drop(self.stdin.take());
        drop(self.rx.take());
        #[cfg(windows)]
        if let Some(job) = &self.job {
            job.terminate(1);
        }
        let _ = self.child.kill();
        let status = self.child.wait().ok();
        self.reaped = true;
        #[cfg(windows)]
        drop(self.job.take());
        if let Some(handle) = self.reader_thread.take() {
            let _ = handle.join();
        }
        status
    }
}

impl Drop for SubprocessWorker {
    fn drop(&mut self) {
        if !self.reaped || self.reader_thread.is_some() {
            let _ = self.kill_and_reap();
        }
    }
}

// ============================================================================
// Elastic Local Pool
// ============================================================================

struct PoolState {
    idle: Vec<SubprocessWorker>,
    total: usize,
    closed: bool,
}

pub(crate) struct PoolInner {
    config: PoolConfig,
    state: Mutex<PoolState>,
    available: Condvar,
}

/// A synchronous pool of local `nyx-script-worker` subprocesses.
pub struct Pool {
    inner: Arc<PoolInner>,
}

impl Pool {
    /// Creates a local subprocess pool, eagerly spawning `config.min_processes` workers.
    pub fn new(config: PoolConfig) -> Result<Self, PoolError> {
        if config.min_processes > config.max_processes || config.max_processes == 0 {
            return Err(PoolError::Configuration(format!(
                "invalid pool size: min_processes={} max_processes={}",
                config.min_processes, config.max_processes
            )));
        }
        let mut idle = Vec::with_capacity(config.min_processes);
        for _ in 0..config.min_processes {
            idle.push(SubprocessWorker::spawn(&config.binary_path)?);
        }
        let total = idle.len();
        Ok(Self {
            inner: Arc::new(PoolInner {
                config,
                state: Mutex::new(PoolState {
                    idle,
                    total,
                    closed: false,
                }),
                available: Condvar::new(),
            }),
        })
    }

    /// Checks out a worker for a REPL session configured from `repl`.
    pub fn checkout(&self, repl: &ReplConfig) -> Result<Checkout, PoolError> {
        let worker = self.inner.acquire_worker()?;
        Ok(Checkout::create(worker, Arc::clone(&self.inner), repl))
    }

    /// Returns the OS process IDs currently sitting idle in this pool.
    pub fn idle_worker_pids(&self) -> Vec<u32> {
        let state = lock_ignore_poison(&self.inner.state);
        state.idle.iter().map(|w| w.child.id()).collect()
    }

    /// Stops accepting checkouts and gracefully shuts down all idle workers.
    pub fn close(&self) {
        let idle = {
            let mut state = lock_ignore_poison(&self.inner.state);
            state.closed = true;
            state.total = state.total.saturating_sub(state.idle.len());
            self.inner.available.notify_all();
            mem::take(&mut state.idle)
        };
        let req = request(pb::client_request::Kind::Shutdown(pb::Shutdown {}));
        for mut worker in idle {
            let _ = worker.send(&req, None);
            let _ = worker.reap_or_kill(SHUTDOWN_EXIT_GRACE);
        }
    }
}

impl Drop for Pool {
    fn drop(&mut self) {
        let mut state = lock_ignore_poison(&self.inner.state);
        state.closed = true;
        self.inner.available.notify_all();
    }
}

impl PoolInner {
    fn acquire_worker(&self) -> Result<SubprocessWorker, PoolError> {
        let deadline = self
            .config
            .checkout_timeout
            .and_then(|t| Instant::now().checked_add(t));
        let mut state = lock_ignore_poison(&self.state);
        loop {
            if state.closed {
                return Err(PoolError::Configuration("pool is closed".to_owned()));
            }
            while let Some(mut worker) = state.idle.pop() {
                if worker.is_dead() {
                    state.total = state.total.saturating_sub(1);
                    drop(worker);
                } else {
                    return Ok(worker);
                }
            }
            if state.total < self.config.max_processes {
                state.total += 1;
                drop(state);
                let guard = CapacityGuard {
                    pool: self,
                    armed: true,
                };
                let worker = SubprocessWorker::spawn(&self.config.binary_path)?;
                guard.disarm();
                return Ok(worker);
            }
            state = match deadline {
                Some(dl) => {
                    let now = Instant::now();
                    if now >= dl {
                        return Err(PoolError::Exhausted);
                    }
                    let (guard, timeout_res) = self
                        .available
                        .wait_timeout(state, dl.saturating_duration_since(now))
                        .unwrap_or_else(|e| e.into_inner());
                    if timeout_res.timed_out() && Instant::now() >= dl {
                        return Err(PoolError::Exhausted);
                    }
                    guard
                }
                None => self
                    .available
                    .wait(state)
                    .unwrap_or_else(|e| e.into_inner()),
            };
        }
    }

    fn release_worker(&self, mut worker: SubprocessWorker) {
        if self
            .config
            .max_checkouts_per_worker
            .is_some_and(|max| worker.checkouts_served >= max)
            || worker.is_dead()
        {
            let _ = worker.kill_and_reap();
            drop(worker);
            self.release_capacity();
            return;
        }
        let maybe_closed = {
            let mut state = lock_ignore_poison(&self.state);
            if state.closed {
                Some(worker)
            } else {
                state.idle.push(worker);
                self.available.notify_one();
                None
            }
        };
        if let Some(mut worker) = maybe_closed {
            let _ = worker.kill_and_reap();
            drop(worker);
            self.release_capacity();
        }
    }

    fn release_capacity(&self) {
        let mut need_spawn = 0usize;
        {
            let mut state = lock_ignore_poison(&self.state);
            state.total = state.total.saturating_sub(1);
            if !state.closed && state.total < self.config.min_processes {
                need_spawn = self.config.min_processes - state.total;
                state.total += need_spawn;
            }
            self.available.notify_one();
        }
        for _ in 0..need_spawn {
            let guard = CapacityGuard {
                pool: self,
                armed: true,
            };
            if let Ok(worker) = SubprocessWorker::spawn(&self.config.binary_path) {
                guard.disarm();
                let mut state = lock_ignore_poison(&self.state);
                if state.closed {
                    state.total = state.total.saturating_sub(1);
                    drop(state);
                    drop(worker);
                } else {
                    state.idle.push(worker);
                    self.available.notify_one();
                }
            }
        }
    }
}

struct CapacityGuard<'a> {
    pool: &'a PoolInner,
    armed: bool,
}

impl CapacityGuard<'_> {
    fn disarm(mut self) {
        self.armed = false;
    }
}

impl Drop for CapacityGuard<'_> {
    fn drop(&mut self) {
        if self.armed {
            let mut state = lock_ignore_poison(&self.pool.state);
            state.total = state.total.saturating_sub(1);
            self.pool.available.notify_one();
        }
    }
}

fn lock_ignore_poison<T>(mutex: &Mutex<T>) -> std::sync::MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(|e| e.into_inner())
}

// ============================================================================
// Checkout & Protocol State Machine
// ============================================================================

#[derive(Clone, Copy)]
struct SessionBudget {
    feed_budget: Option<Duration>,
    turn_budget: Option<Duration>,
    reported_feed_execution: Duration,
    suspension_limit: u64,
    suspensions_seen: u64,
    sleep_limit: Option<Duration>,
    system_sleep_max: Duration,
    sleep_used: Duration,
}

impl SessionBudget {
    fn from_config(repl: &ReplConfig) -> Self {
        let limits = repl.limits.as_ref();
        Self {
            feed_budget: limits.and_then(|l| l.max_feed_duration),
            turn_budget: limits.and_then(|l| l.max_turn_duration),
            reported_feed_execution: Duration::ZERO,
            suspension_limit: limits
                .map_or(DEFAULT_MAX_SUSPENSIONS as u64, |l| l.max_suspensions as u64),
            suspensions_seen: 0,
            sleep_limit: limits.and_then(|l| l.max_total_sleep),
            system_sleep_max: match repl.os_policy.sleep {
                SleepMode::System(max) => max,
                SleepMode::CallHost | SleepMode::Zero => SleepMode::DEFAULT_MAX,
            },
            sleep_used: Duration::ZERO,
        }
    }

    fn forget(&mut self) {
        *self = Self {
            feed_budget: self.feed_budget,
            turn_budget: self.turn_budget,
            reported_feed_execution: Duration::ZERO,
            suspension_limit: self.suspension_limit,
            suspensions_seen: 0,
            sleep_limit: self.sleep_limit,
            system_sleep_max: self.system_sleep_max,
            sleep_used: Duration::ZERO,
        };
    }

    fn begin_feed(&mut self) {
        self.reported_feed_execution = Duration::ZERO;
    }

    fn update_from(&mut self, event: &pb::WorkerEvent) {
        self.reported_feed_execution = self
            .reported_feed_execution
            .max(Duration::from_micros(event.feed_execution_micros));
        self.feed_budget = tighter(self.feed_budget, event.max_feed_duration_micros);
        self.turn_budget = tighter(self.turn_budget, event.max_turn_duration_micros);
        self.sleep_limit = tighter(self.sleep_limit, event.max_total_sleep_micros);
        if let Some(reported) = event.max_suspensions {
            self.suspension_limit = self.suspension_limit.min(reported);
        }
        if is_suspension(event) {
            self.suspensions_seen += 1;
        }
    }

    fn over_suspension_limit(&self, event: &pb::WorkerEvent) -> Option<u64> {
        (is_suspension(event) && self.suspensions_seen > self.suspension_limit)
            .then_some(self.suspension_limit)
    }

    fn charge_sleep(&mut self, event: &pb::WorkerEvent) -> Option<(Duration, Duration)> {
        let seconds = match &event.kind {
            Some(pb::worker_event::Kind::OsCall(call)) => match call.call {
                Some(pb::os_call::Call::SystemSleep(pb::os_call::Sleep { seconds })) => seconds,
                Some(pb::os_call::Call::AsyncSystemSleep(pb::os_call::AsyncSleep { delay })) => {
                    delay
                }
                _ => return None,
            },
            _ => return None,
        };
        let delay =
            self.cap_system_sleep(Duration::try_from_secs_f64(seconds).unwrap_or(Duration::MAX));
        let total = self.sleep_used.saturating_add(delay);
        match self.sleep_limit {
            Some(limit) if total > limit => Some((limit, total)),
            _ => {
                self.sleep_used = total;
                None
            }
        }
    }

    fn cap_system_sleep(&self, delay: Duration) -> Duration {
        delay.min(self.system_sleep_max)
    }

    fn backstop_deadline(
        &self,
        feed_grace: Option<Duration>,
        turn_grace: Option<Duration>,
    ) -> Option<Duration> {
        [
            remaining_deadline(self.feed_budget, self.reported_feed_execution, feed_grace),
            remaining_deadline(self.turn_budget, Duration::ZERO, turn_grace),
        ]
        .into_iter()
        .flatten()
        .min()
    }
}

fn tighter(limit: Option<Duration>, reported_micros: Option<u64>) -> Option<Duration> {
    match (limit, reported_micros.map(Duration::from_micros)) {
        (Some(l), Some(r)) => Some(l.min(r)),
        (l, r) => l.or(r),
    }
}

fn remaining_deadline(
    budget: Option<Duration>,
    consumed: Duration,
    grace: Option<Duration>,
) -> Option<Duration> {
    Some(budget?.saturating_sub(consumed).saturating_add(grace?))
}

enum Pending {
    Call {
        call_id: u32,
        function_name: String,
        os_call: Option<Box<OsFunctionCall>>,
        allow_eager_await: bool,
    },
    NameLookup,
    Futures,
}

#[derive(Debug)]
enum ControlEvent {
    Turn(TurnEvent),
    Ok,
    Dump(Vec<u8>),
}

/// One worker checked out for one REPL session.
pub struct Checkout {
    worker: Option<SubprocessWorker>,
    pool: Arc<PoolInner>,
    pending_configure: Option<Box<pb::Configure>>,
    pending: Option<Pending>,
    abort_in_flight: bool,
    budget: SessionBudget,
    pending_load_budget: Option<SessionBudget>,
    restored_script_name: Option<String>,
    cwd_set: bool,
    request_sent: bool,
}

impl Checkout {
    fn create(worker: SubprocessWorker, pool: Arc<PoolInner>, repl: &ReplConfig) -> Self {
        let configure = configure_request(repl);
        let budget = SessionBudget::from_config(repl);
        Self {
            worker: Some(worker),
            pool,
            pending_configure: Some(Box::new(configure)),
            pending: None,
            abort_in_flight: false,
            budget,
            pending_load_budget: None,
            restored_script_name: None,
            cwd_set: false,
            request_sent: false,
        }
    }

    /// Executes one snippet against the session.
    pub fn feed(
        &mut self,
        code: impl Into<String>,
        inputs: impl Into<NamedValues>,
        _mounts: Vec<MountSpec>,
        skip_type_check: bool,
        on_print: OnPrint<'_>,
    ) -> Result<TurnEvent, PoolError> {
        self.ensure_ready()?;
        if self.pending.is_some() {
            return Err(PoolError::Protocol(
                "feed called while a suspension is awaiting an answer".into(),
            ));
        }
        let cwd = if self.cwd_set {
            String::new()
        } else {
            "/".to_owned()
        };
        let (inputs, values) = named_values_to_proto(inputs.into());
        self.budget.begin_feed();
        let req = request(pb::client_request::Kind::Feed(pb::Feed {
            code: code.into(),
            inputs,
            values: Some(values),
            skip_type_check,
            cwd,
            async_functions: BudgetVec::new(),
            stream_async_calls: false,
        }));
        let outcome = self.expect_turn(&req, on_print);
        if self.request_sent {
            self.cwd_set = true;
        }
        outcome
    }

    /// Answers a [`TurnEvent::FunctionCall`] or [`TurnEvent::OsCall`].
    pub fn resume(
        &mut self,
        value: ResumeValue,
        on_print: OnPrint<'_>,
    ) -> Result<TurnEvent, PoolError> {
        self.ensure_ready()?;
        let Some(Pending::Call {
            call_id,
            function_name,
            os_call,
            ..
        }) = &self.pending
        else {
            return Err(PoolError::Protocol("no suspended call to resume".into()));
        };
        if let Some(OsFunctionCall::ImportStubs(asked)) = os_call.as_deref() {
            match &value {
                ResumeValue::Return(answer) => {
                    import_stubs_from_answer(answer, asked)
                        .map_err(|msg| PoolError::Protocol(msg.into()))?;
                }
                ResumeValue::Future => {
                    return Err(PoolError::Protocol(
                        "import_stubs cannot be answered with a future".into(),
                    ));
                }
                ResumeValue::Error(_)
                | ResumeValue::NotFound
                | ResumeValue::NotHandled
                | ResumeValue::ModuleFile(_) => {}
            }
        }
        let (call_id, function_name, is_os_call) =
            (*call_id, function_name.clone(), os_call.is_some());
        if matches!(value, ResumeValue::NotHandled) && !is_os_call {
            return Err(PoolError::Protocol(
                "NotHandled is only valid answering an OS call".into(),
            ));
        }
        let searches_files = matches!(
            os_call.as_deref(),
            Some(OsFunctionCall::Import(args)) if !args.search_path.is_empty()
        );
        if matches!(value, ResumeValue::ModuleFile(_)) && !searches_files {
            return Err(PoolError::Protocol(
                "ModuleFile is only valid answering an import with a search path".into(),
            ));
        }
        let (result, values) = match value {
            ResumeValue::Return(value) => ext_result_to_proto(ExtFunctionResult::Return(value)),
            ResumeValue::Error(exc) => ext_result_to_proto(ExtFunctionResult::Error(exc)),
            ResumeValue::Future => ext_result_to_proto(ExtFunctionResult::Future(call_id)),
            ResumeValue::NotFound => {
                ext_result_to_proto(ExtFunctionResult::NotFound(function_name))
            }
            ResumeValue::ModuleFile(file) => {
                ext_result_to_proto(ExtFunctionResult::ModuleFile(file))
            }
            ResumeValue::NotHandled => (
                pb::ExtFunctionResult {
                    kind: Some(pb::ext_function_result::Kind::NotHandled(pb::Unit {})),
                },
                None,
            ),
        };
        let req = request(pb::client_request::Kind::ResumeCall(pb::ResumeCall {
            call_id,
            result: Some(result),
            values,
        }));
        self.expect_turn(&req, on_print)
    }

    /// Answers a [`TurnEvent::NameLookup`].
    pub fn resume_name_lookup(
        &mut self,
        result: impl Into<NameLookupResult>,
        on_print: OnPrint<'_>,
    ) -> Result<TurnEvent, PoolError> {
        self.ensure_ready()?;
        if !matches!(self.pending, Some(Pending::NameLookup)) {
            return Err(PoolError::Protocol(
                "no suspended name lookup to resume".into(),
            ));
        }
        let req = request(pb::client_request::Kind::ResumeNameLookup(
            result.into().into(),
        ));
        self.expect_turn(&req, on_print)
    }

    /// Answers a [`TurnEvent::ResolveFutures`] (or an eager-await call).
    pub fn resume_futures(
        &mut self,
        results: Vec<(u32, ResumeValue)>,
        on_print: OnPrint<'_>,
    ) -> Result<TurnEvent, PoolError> {
        self.ensure_ready()?;
        match &self.pending {
            Some(Pending::Call {
                call_id,
                allow_eager_await: true,
                ..
            }) => {
                if results.len() != 1 || results[0].0 != *call_id {
                    return Err(PoolError::Protocol(
                        "eager result must match the suspended call id".into(),
                    ));
                }
            }
            Some(Pending::Futures) => {}
            _ => {
                return Err(PoolError::Protocol("no suspended futures to resume".into()));
            }
        }
        let results = results
            .into_iter()
            .map(|(call_id, value)| {
                let result = match value {
                    ResumeValue::Return(v) => ExtFunctionResult::Return(v),
                    ResumeValue::Error(e) => ExtFunctionResult::Error(e),
                    ResumeValue::Future
                    | ResumeValue::NotFound
                    | ResumeValue::NotHandled
                    | ResumeValue::ModuleFile(_) => {
                        return Err(PoolError::Protocol(
                            format!("future {call_id} must resolve to Return or Error").into(),
                        ));
                    }
                };
                Ok((call_id, result))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let req = request(pb::client_request::Kind::ResumeFutures(
            future_results_to_proto(results),
        ));
        self.expect_turn(&req, on_print)
    }

    /// Serializes the current session state into opaque dump bytes.
    pub fn dump(&mut self) -> Result<Vec<u8>, PoolError> {
        self.open()?;
        let req = request(pb::client_request::Kind::Dump(pb::Dump {}));
        let mut no_print = on_print_sync(|_, _| {});
        let deadline = self.pool.config.request_timeout;
        match self.request_turn(&req, deadline, &mut no_print)? {
            ControlEvent::Dump(state) => Ok(state),
            other => Err(self.protocol_violation(format!("unexpected reply to Dump: {other:?}"))),
        }
    }

    /// Restores a previously dumped session into this checkout's not-yet-fed worker.
    pub fn restore(
        &mut self,
        state: Vec<u8>,
        _mounts: Vec<MountSpec>,
        on_print: OnPrint<'_>,
    ) -> Result<(Option<TurnEvent>, Option<String>), PoolError> {
        self.ensure_ready()?;
        self.pending_load_budget = Some(self.budget);
        self.budget.forget();
        self.pending = None;
        self.restored_script_name = None;

        let req = request(pb::client_request::Kind::Load(pb::Load {
            state: state.into(),
        }));
        let outcome = self.request_turn(&req, self.pool.config.request_timeout, on_print);
        if let Some(saved) = self.pending_load_budget.take() {
            self.budget = saved;
        }
        let event = match outcome? {
            ControlEvent::Ok => None,
            ControlEvent::Turn(ev) => Some(ev),
            other @ ControlEvent::Dump(_) => {
                return Err(self.protocol_violation(format!("unexpected reply to Load: {other:?}")));
            }
        };
        self.cwd_set = true;
        Ok((event, self.restored_script_name.take()))
    }

    /// Immediately kills and reaps the worker, freeing its pool slot.
    pub fn terminate(mut self) -> Option<ExitStatus> {
        if let Some(mut worker) = self.worker.take() {
            let status = worker.kill_and_reap();
            drop(worker);
            self.pool.release_capacity();
            status
        } else {
            None
        }
    }

    /// Resets the session (if configured) and returns the worker to the pool (or retires it per
    /// `max_checkouts_per_worker`).
    pub fn finish(mut self) -> Result<(), PoolError> {
        self.finish_session()
    }

    fn finish_session(&mut self) -> Result<(), PoolError> {
        self.ensure_ready()?;
        if self.pending_configure.take().is_some() {
            if let Some(mut worker) = self.worker.take() {
                worker.checkouts_served += 1;
                self.pool.release_worker(worker);
            }
            return Ok(());
        }
        let req = request(pb::client_request::Kind::Reset(pb::Reset {}));
        let mut no_print = on_print_sync(|_, _| {});
        let deadline = self.pool.config.request_timeout;
        match self.request_turn(&req, deadline, &mut no_print)? {
            ControlEvent::Ok => {
                if let Some(mut worker) = self.worker.take() {
                    worker.checkouts_served += 1;
                    self.pool.release_worker(worker);
                }
                Ok(())
            }
            other => Err(self.protocol_violation(format!("unexpected reply to Reset: {other:?}"))),
        }
    }

    fn open(&mut self) -> Result<(), PoolError> {
        let Some(configure) = self.pending_configure.take() else {
            return Ok(());
        };
        let req = request(pb::client_request::Kind::Configure(*configure));
        let mut no_print = on_print_sync(|_, _| {});
        let deadline = self.pool.config.request_timeout;
        match self.request_turn(&req, deadline, &mut no_print) {
            Ok(ControlEvent::Ok) => Ok(()),
            Ok(other) => {
                Err(self.protocol_violation(format!("unexpected reply to Configure: {other:?}")))
            }
            Err(err) => {
                self.discard_worker();
                Err(err)
            }
        }
    }

    fn ensure_ready(&self) -> Result<(), PoolError> {
        if self.worker.is_none() {
            Err(PoolError::Finished)
        } else {
            Ok(())
        }
    }

    fn expect_turn(
        &mut self,
        request: &pb::ClientRequest,
        on_print: OnPrint<'_>,
    ) -> Result<TurnEvent, PoolError> {
        let backstop = self.budget.backstop_deadline(
            self.pool.config.feed_duration_limit_grace,
            self.pool.config.turn_duration_limit_grace,
        );
        let timeout = min_deadline(self.pool.config.request_timeout, backstop);
        match self.request_turn(request, timeout, on_print)? {
            ControlEvent::Turn(event) => Ok(event),
            other => Err(self.protocol_violation(format!("expected a turn event, got {other:?}"))),
        }
    }

    fn request_turn(
        &mut self,
        req: &pb::ClientRequest,
        timeout: Option<Duration>,
        on_print: OnPrint<'_>,
    ) -> Result<ControlEvent, PoolError> {
        self.ensure_ready()?;
        let mut opening = self.pending_configure.take_if(|_| opens_session(req));
        let deadline = timeout.and_then(|d| Instant::now().checked_add(d));
        let outcome = self.turn_io(req, opening.as_deref(), deadline, timeout, on_print);
        if !self.request_sent && self.worker.is_some() {
            self.pending_configure = opening.take();
        }
        outcome
    }

    fn turn_io(
        &mut self,
        req: &pb::ClientRequest,
        mut opening: Option<&pb::Configure>,
        deadline: Option<Instant>,
        timeout: Option<Duration>,
        on_print: OnPrint<'_>,
    ) -> Result<ControlEvent, PoolError> {
        self.request_sent = false;
        {
            let Some(worker) = self.worker.as_mut() else {
                return Err(PoolError::Finished);
            };
            match worker.send(req, opening) {
                Ok(()) => self.request_sent = true,
                Err(FrameError::FrameTooLarge { len, max }) => {
                    return Err(PoolError::Runtime(MontyException::new(
                        ExcType::RuntimeError,
                        Some(format!(
                            "request frame of {len} bytes exceeds the maximum of {max} bytes"
                        )),
                    )));
                }
                Err(_) => return Err(self.poison("sending a request")),
            }
        }

        loop {
            let mut event = {
                let Some(worker) = self.worker.as_mut() else {
                    return Err(PoolError::Finished);
                };
                match worker.recv_until(deadline) {
                    Ok(ev) => ev,
                    Err(RecvError::Timeout) => {
                        return Err(self.poison_timeout(timeout.unwrap_or(Duration::ZERO)));
                    }
                    Err(RecvError::Frame(FrameError::Decode(err))) => {
                        return Err(
                            self.protocol_violation(format!("invalid payload from worker: {err}"))
                        );
                    }
                    Err(RecvError::Frame(err @ FrameError::FrameTooLarge { .. })) => {
                        return Err(
                            self.protocol_violation(format!("invalid payload from worker: {err}"))
                        );
                    }
                    Err(RecvError::Frame(_)) => {
                        return Err(self.poison("waiting for a reply"));
                    }
                }
            };

            let opened = ends_turn(&event) && opening.take().is_some();
            let lone_configure = matches!(req.kind, Some(pb::client_request::Kind::Configure(_)));
            let configuring = opened || lone_configure;
            if (opened && acknowledges_configure(&event))
                || (lone_configure && matches!(event.kind, Some(pb::worker_event::Kind::Ok(_))))
            {
                self.adopt_execution_clock(&event)?;
            }

            if self.abort_if_over_budget(&mut event)? {
                continue;
            }

            if let Some(name) = &event.restored_script_name {
                self.restored_script_name = Some(name.clone());
            }

            match event.kind {
                Some(pb::worker_event::Kind::Ping(_)) => {}
                Some(pb::worker_event::Kind::Print(print)) => {
                    for segment in &print.segments {
                        let stream = match segment.stream() {
                            pb::PrintStream::Stderr => PrintStream::Stderr,
                            pb::PrintStream::Stdout | pb::PrintStream::Unspecified => {
                                PrintStream::Stdout
                            }
                        };
                        on_print(stream, &segment.text);
                    }
                }
                Some(pb::worker_event::Kind::FunctionCall(mut call)) => {
                    let position = suspension_position(call.position.take());
                    self.pending = Some(Pending::Call {
                        call_id: call.call_id,
                        function_name: call.function_name.clone(),
                        os_call: None,
                        allow_eager_await: call.allow_eager_await,
                    });
                    return self.convert_turn(|| {
                        Ok(TurnEvent::FunctionCall {
                            function_name: call.function_name.clone(),
                            call_id: call.call_id,
                            object_id: call.object_id,
                            allow_eager_await: call.allow_eager_await,
                            args: call.into_call_args()?,
                            position,
                        })
                    });
                }
                Some(pb::worker_event::Kind::OsCall(mut call)) => {
                    let position = suspension_position(call.position.take());
                    let mut allow_eager_await = call.allow_eager_await;
                    let (call_id, function_call) = match os_call_from_proto(call) {
                        Ok(call) => call,
                        Err(err) => {
                            return Err(
                                self.protocol_violation(format!("invalid OS call payload: {err}"))
                            );
                        }
                    };
                    let function_name = function_call.name().to_owned();
                    allow_eager_await =
                        allow_eager_await && OsFunctionCall::accepts_future(function_call.name());
                    let system_sleep = match function_call {
                        OsFunctionCall::SystemSleep(delay)
                        | OsFunctionCall::AsyncSystemSleep(delay) => {
                            Some(self.budget.cap_system_sleep(delay))
                        }
                        _ => None,
                    };
                    let args = function_call.clone().to_args();
                    self.pending = Some(Pending::Call {
                        call_id,
                        function_name: function_name.clone(),
                        os_call: Some(Box::new(function_call)),
                        allow_eager_await,
                    });
                    return Ok(ControlEvent::Turn(TurnEvent::OsCall {
                        function_name,
                        args,
                        call_id,
                        allow_eager_await,
                        system_sleep,
                        position,
                    }));
                }
                Some(pb::worker_event::Kind::NameLookup(lookup)) => {
                    let position = suspension_position(lookup.position);
                    let object_id = match lookup.object_id {
                        None => None,
                        Some(uuid) => match MontyUuid::try_from_slice(&uuid.data) {
                            Some(u) => Some(u),
                            None => {
                                return Err(self.protocol_violation(
                                    "NameLookup.object_id is not a 16-byte uuid",
                                ));
                            }
                        },
                    };
                    self.pending = Some(Pending::NameLookup);
                    return Ok(ControlEvent::Turn(TurnEvent::NameLookup {
                        name: lookup.name,
                        object_id,
                        position,
                    }));
                }
                Some(pb::worker_event::Kind::ResolveFutures(futures)) => {
                    let position = suspension_position(futures.position);
                    let pending_call_ids = futures.pending_call_ids.into_inner();
                    self.pending = Some(Pending::Futures);
                    return Ok(ControlEvent::Turn(TurnEvent::ResolveFutures {
                        pending_call_ids,
                        position,
                    }));
                }
                Some(pb::worker_event::Kind::Complete(complete)) => {
                    self.pending = None;
                    return self.convert_turn(|| {
                        Ok(TurnEvent::Complete(MontyObject::try_from(complete)?))
                    });
                }
                Some(pb::worker_event::Kind::Error(error)) => {
                    if event.feed_suspended != Some(true)
                        && !matches!(req.kind, Some(pb::client_request::Kind::Dump(_)))
                    {
                        self.pending = None;
                    }
                    let Some(exception) = error.exception else {
                        return Err(self.protocol_violation("error event with no exception"));
                    };
                    return match MontyException::try_from(exception) {
                        Ok(exc) => Err(PoolError::Runtime(exc)),
                        Err(err) => {
                            Err(self
                                .protocol_violation(format!("invalid exception payload: {err}")))
                        }
                    };
                }
                Some(pb::worker_event::Kind::TypingError(typing)) => {
                    let type_checked = match &req.kind {
                        Some(pb::client_request::Kind::Feed(feed)) => !feed.skip_type_check,
                        Some(pb::client_request::Kind::ResumeCall(resume)) => {
                            resume.call_id == IMPORT_STUBS_CALL_ID
                        }
                        _ => false,
                    };
                    if !type_checked {
                        return Err(self.protocol_violation(
                            "TypingError reply to a request that is not a type-checked Feed",
                        ));
                    }
                    self.pending = None;
                    return Err(PoolError::Typing(typing.diagnostics));
                }
                Some(pb::worker_event::Kind::Ok(_)) => return Ok(ControlEvent::Ok),
                Some(pb::worker_event::Kind::DumpResult(dump)) => {
                    return Ok(ControlEvent::Dump(dump.state.into_inner()));
                }
                Some(pb::worker_event::Kind::FatalError(fatal)) => {
                    return Err(self.fatal_error(&fatal.message));
                }
                Some(pb::worker_event::Kind::SessionRefused(refused)) => {
                    if !configuring {
                        return Err(self.protocol_violation(
                            "SessionRefused reply to a request that opens no session",
                        ));
                    }
                    self.discard_worker();
                    return Err(PoolError::Configuration(format!(
                        "session refused: {}",
                        refused.message
                    )));
                }
                Some(pb::worker_event::Kind::Shutdown(_)) => {
                    return Err(self.protocol_violation("subprocess worker sent a ShutdownDump"));
                }
                Some(pb::worker_event::Kind::StreamedCalls(_)) => {
                    return Err(
                        self.protocol_violation("worker streamed calls the feed did not ask for")
                    );
                }
                None => return Err(self.protocol_violation("unexpected event")),
            }
        }
    }

    fn abort_if_over_budget(&mut self, event: &mut pb::WorkerEvent) -> Result<bool, PoolError> {
        let is_print = is_mid_turn(event);
        if !is_print && mem::take(&mut self.abort_in_flight) && !is_abort_reply(event) {
            return Err(self.protocol_violation(
                "worker answered AbortFeed with something other than an Error",
            ));
        }
        if !is_print {
            if let Some(saved) = self.pending_load_budget.take() {
                if !matches!(event.kind, Some(pb::worker_event::Kind::Ok(_)))
                    && !is_suspension(event)
                {
                    self.budget = saved;
                }
            }
        }
        self.budget.update_from(event);
        let exceeded = self
            .budget
            .over_suspension_limit(event)
            .map(suspension_limit_exceeded)
            .or_else(|| {
                self.budget
                    .charge_sleep(event)
                    .map(|(limit, total)| sleep_limit_exceeded(limit, total))
            });
        let Some(exception) = exceeded else {
            return Ok(false);
        };
        if let Some(pb::worker_event::Kind::OsCall(call)) = &mut event.kind {
            if let Err(err) = os_call_from_proto(mem::take(call)) {
                return Err(self.protocol_violation(format!("invalid OS call payload: {err}")));
            }
        }
        let abort = request(pb::client_request::Kind::AbortFeed(pb::AbortFeed {
            exception: Some((&exception).into()),
        }));
        let Some(worker) = self.worker.as_mut() else {
            return Err(PoolError::Finished);
        };
        match worker.send(&abort, None) {
            Ok(()) => {
                self.abort_in_flight = true;
                Ok(true)
            }
            Err(_) => Err(self.poison("aborting a feed")),
        }
    }

    fn adopt_execution_clock(&mut self, event: &pb::WorkerEvent) -> Result<(), PoolError> {
        let clock = match pb::ExecutionClock::try_from(event.execution_clock.unwrap_or_default()) {
            Ok(clock) => ExecutionClock::from(clock),
            Err(_) => {
                return Err(self.protocol_violation("worker reported an unknown execution clock"));
            }
        };
        if clock == ExecutionClock::Wall {
            Ok(())
        } else {
            Err(self
                .protocol_violation("worker did not acknowledge the configured execution clock"))
        }
    }

    fn convert_turn(
        &mut self,
        convert: impl FnOnce() -> Result<TurnEvent, ProtoConvertError>,
    ) -> Result<ControlEvent, PoolError> {
        match convert() {
            Ok(event) => Ok(ControlEvent::Turn(event)),
            Err(err) => Err(self.protocol_violation(format!("invalid payload from worker: {err}"))),
        }
    }

    fn protocol_violation(&mut self, context: impl Into<Cow<'static, str>>) -> PoolError {
        self.discard_worker();
        PoolError::Protocol(context.into())
    }

    fn fatal_error(&mut self, message: &str) -> PoolError {
        let status = self
            .worker
            .take()
            .and_then(|mut w| w.reap_or_kill(FATAL_EXIT_GRACE));
        self.pool.release_capacity();
        self.end_feed_state();
        PoolError::Crashed {
            status,
            cause: CrashCause::Announced {
                reason: message.to_owned(),
            },
        }
    }

    fn poison(&mut self, context: &str) -> PoolError {
        let Some(mut worker) = self.worker.take() else {
            return PoolError::Finished;
        };
        self.end_feed_state();
        let status = worker.reap_or_kill(FATAL_EXIT_GRACE);
        drop(worker);
        self.pool.release_capacity();
        if status.and_then(|s| s.code()) == Some(OOM_EXIT_CODE) {
            PoolError::Crashed {
                status,
                cause: CrashCause::Announced {
                    reason: "the worker exceeded its memory limit and was terminated (OOM)"
                        .to_owned(),
                },
            }
        } else {
            PoolError::Crashed {
                status,
                cause: CrashCause::Vanished {
                    context: context.to_owned(),
                },
            }
        }
    }

    fn poison_timeout(&mut self, timeout: Duration) -> PoolError {
        if let Some(mut worker) = self.worker.take() {
            let _ = worker.kill_and_reap();
            drop(worker);
            self.pool.release_capacity();
        }
        self.end_feed_state();
        PoolError::Timeout { timeout }
    }

    fn discard_worker(&mut self) {
        if let Some(mut worker) = self.worker.take() {
            let _ = worker.kill_and_reap();
            drop(worker);
            self.pool.release_capacity();
        }
        self.end_feed_state();
        self.abort_in_flight = false;
    }

    fn end_feed_state(&mut self) {
        self.pending = None;
    }
}

impl Drop for Checkout {
    fn drop(&mut self) {
        if let Some(mut worker) = self.worker.take() {
            let _ = worker.kill_and_reap();
            drop(worker);
            self.pool.release_capacity();
        }
    }
}

fn configure_request(repl: &ReplConfig) -> pb::Configure {
    pb::Configure {
        script_name: repl.script_name.clone(),
        execution_clock: Some(pb::ExecutionClock::from(ExecutionClock::Wall) as i32),
        limits: repl.limits.as_ref().map(Into::into),
        type_check: repl.type_check,
        type_check_stubs: repl.type_check_stubs.clone(),
        type_check_format: pb::TypeCheckFormat::from(repl.type_check_config.format).into(),
        type_check_color: repl.type_check_config.color,
        assert_message_annotations: Some(repl.assert_message_annotations.max_bytes()),
        protocol_version: PROTOCOL_VERSION,
        monty_version: MONTY_VERSION.to_owned(),
        print_flush_interval_ms: repl.print_flush_interval.map(flush_interval_ms),
        os_policy: Some((&repl.os_policy).into()),
        persistence: pb::Persistence::Unspecified as i32,
        profile: None,
        accepts_streamed_calls: false,
        first: None,
    }
}

fn flush_interval_ms(interval: Duration) -> u32 {
    if interval.is_zero() {
        0
    } else {
        u32::try_from(interval.as_millis())
            .unwrap_or(u32::MAX)
            .max(1)
    }
}

fn request(kind: pb::client_request::Kind) -> pb::ClientRequest {
    pb::ClientRequest {
        kind: Some(kind),
        traceparent: None,
    }
}

fn opens_session(req: &pb::ClientRequest) -> bool {
    matches!(
        req.kind,
        Some(pb::client_request::Kind::Feed(_) | pb::client_request::Kind::Load(_))
    )
}

fn is_mid_turn(event: &pb::WorkerEvent) -> bool {
    matches!(
        event.kind,
        Some(pb::worker_event::Kind::Print(_) | pb::worker_event::Kind::StreamedCalls(_))
    )
}

fn ends_turn(event: &pb::WorkerEvent) -> bool {
    !is_mid_turn(event) && !matches!(event.kind, Some(pb::worker_event::Kind::Ping(_)))
}

fn acknowledges_configure(event: &pb::WorkerEvent) -> bool {
    !matches!(
        event.kind,
        Some(
            pb::worker_event::Kind::SessionRefused(_)
                | pb::worker_event::Kind::FatalError(_)
                | pb::worker_event::Kind::Shutdown(_)
        )
    )
}

fn is_suspension(event: &pb::WorkerEvent) -> bool {
    matches!(
        event.kind,
        Some(
            pb::worker_event::Kind::FunctionCall(_)
                | pb::worker_event::Kind::OsCall(_)
                | pb::worker_event::Kind::NameLookup(_)
                | pb::worker_event::Kind::ResolveFutures(_)
        )
    )
}

fn is_abort_reply(event: &pb::WorkerEvent) -> bool {
    matches!(
        event.kind,
        Some(
            pb::worker_event::Kind::Error(_)
                | pb::worker_event::Kind::FatalError(_)
                | pb::worker_event::Kind::Shutdown(_)
        )
    )
}

fn suspension_limit_exceeded(limit: u64) -> MontyException {
    MontyException::new(
        ExcType::RuntimeError,
        Some(format!("suspension limit {limit} exceeded")),
    )
}

fn sleep_limit_exceeded(limit: Duration, total: Duration) -> MontyException {
    MontyException::new(
        ExcType::TimeoutError,
        Some(format!("sleep limit exceeded: {total:?} > {limit:?}")),
    )
}

fn min_deadline(a: Option<Duration>, b: Option<Duration>) -> Option<Duration> {
    match (a, b) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (d, None) | (None, d) => d,
    }
}

fn suspension_position(position: Option<impl Into<SourceRange>>) -> SourceRange {
    position.map_or_else(SourceRange::unknown, Into::into)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pool_config_rejects_invalid_sizes() {
        let mut cfg = PoolConfig::subprocess("nonexistent");
        cfg.min_processes = 3;
        cfg.max_processes = 2;
        assert!(matches!(Pool::new(cfg), Err(PoolError::Configuration(_))));

        let mut zero = PoolConfig::subprocess("nonexistent");
        zero.min_processes = 0;
        zero.max_processes = 0;
        assert!(matches!(Pool::new(zero), Err(PoolError::Configuration(_))));
    }

    #[test]
    fn session_budget_clamps_monotonically_and_tracks_backstop() {
        let repl = ReplConfig {
            limits: Some(
                ResourceLimits::default()
                    .max_feed_duration(Duration::from_secs(5))
                    .max_suspensions(10),
            ),
            ..ReplConfig::default()
        };
        let mut budget = SessionBudget::from_config(&repl);
        assert_eq!(
            budget.backstop_deadline(Some(Duration::from_secs(1)), Some(Duration::from_secs(1))),
            Some(Duration::from_secs(6))
        );

        let ev = pb::WorkerEvent {
            feed_execution_micros: 2_000_000,
            max_feed_duration_micros: Some(10_000_000), // worker trying to loosen budget must be ignored
            max_suspensions: Some(99),
            kind: Some(pb::worker_event::Kind::FunctionCall(
                monty_proto::WireFunctionCall::default(),
            )),
            ..Default::default()
        };
        budget.update_from(&ev);
        assert_eq!(budget.feed_budget, Some(Duration::from_secs(5)));
        assert_eq!(budget.suspension_limit, 10);
        assert_eq!(budget.reported_feed_execution, Duration::from_secs(2));
        assert_eq!(
            budget.backstop_deadline(Some(Duration::from_secs(1)), None),
            Some(Duration::from_secs(4))
        );
    }

    #[test]
    fn flush_interval_encoding_preserves_zero_and_positive_subms() {
        assert_eq!(flush_interval_ms(Duration::ZERO), 0);
        assert_eq!(flush_interval_ms(Duration::from_micros(200)), 1);
        assert_eq!(flush_interval_ms(Duration::from_millis(15)), 15);
    }
}
