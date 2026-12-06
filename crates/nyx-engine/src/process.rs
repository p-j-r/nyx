// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Process-wide settings of the program that hosts the engine. Today one: on Windows, opt the process out of power throttling.
//!
//! Windows 11 puts a process it considers background work (a console program, a window that is hidden or not in front, a program started by
//! another one) into "efficiency mode" and runs its threads on the efficiency cores of a hybrid processor. A solve that starts on the
//! performance cores is then moved to the efficiency cores after its first seconds: on an i5-13500 the shifted factorisation of the 3D box
//! cavity took 2.2 s in the first solve of a process and 6.2 s in every later one (`docs/PRODUCTIVITY_STATUS.md`, finding 1). The call below asks
//! Windows to leave this process alone (`PROCESS_POWER_THROTTLING_EXECUTION_SPEED` switched off). It changes which core runs the work and when,
//! never a number: results do not depend on the core or the thread count (ADR 11). Elsewhere it does nothing.

/// Asks Windows not to throttle this process. True when the request was accepted; false when it was refused (an older Windows) or on another
/// system. Call once at the start of `main` of a program that hosts an `Engine`.
pub fn opt_out_of_power_throttling() -> bool {
    #[cfg(windows)]
    {
        #[repr(C)]
        struct PowerThrottlingState {
            version: u32,
            control_mask: u32,
            state_mask: u32,
        }
        #[link(name = "kernel32")]
        extern "system" {
            fn GetCurrentProcess() -> *mut std::ffi::c_void;
            fn SetProcessInformation(
                process: *mut std::ffi::c_void,
                class: i32,
                info: *const PowerThrottlingState,
                size: u32,
            ) -> i32;
        }
        // ProcessPowerThrottling = 4; version 1; control mask 1 = execution speed; state mask 0 = throttling off
        const PROCESS_POWER_THROTTLING: i32 = 4;
        let state = PowerThrottlingState { version: 1, control_mask: 1, state_mask: 0 };
        // SAFETY: the pseudo handle of the current process and a correctly sized, initialised struct that outlives the call.
        unsafe {
            SetProcessInformation(
                GetCurrentProcess(),
                PROCESS_POWER_THROTTLING,
                &state,
                std::mem::size_of::<PowerThrottlingState>() as u32,
            ) != 0
        }
    }
    #[cfg(not(windows))]
    {
        false
    }
}

/// Temporarily lowers a solver child's OS scheduling priority without enabling power-efficiency throttling,
/// giving interactive priority-1 jobs immediate CPU precedence during borrowable fast-lane execution.
#[allow(dead_code)]
pub(crate) fn demote_child_priority(pid: u32) {
    set_child_priority(pid, true);
}

/// Restores normal OS scheduling priority on a previously demoted solver child.
#[allow(dead_code)]
pub(crate) fn restore_child_priority(pid: u32) {
    set_child_priority(pid, false);
}

fn set_child_priority(pid: u32, below_normal: bool) {
    if pid == 0 {
        return;
    }
    #[cfg(windows)]
    {
        const PROCESS_SET_INFORMATION: u32 = 0x0200;
        const BELOW_NORMAL_PRIORITY_CLASS: u32 = 0x0000_4000;
        const NORMAL_PRIORITY_CLASS: u32 = 0x0000_0020;
        #[link(name = "kernel32")]
        extern "system" {
            fn OpenProcess(access: u32, inherit: i32, pid: u32) -> *mut std::ffi::c_void;
            fn SetPriorityClass(process: *mut std::ffi::c_void, priority_class: u32) -> i32;
            fn CloseHandle(handle: *mut std::ffi::c_void) -> i32;
        }
        // SAFETY: opens `pid` purely to adjust scheduling priority class, and closes the handle immediately.
        unsafe {
            let h = OpenProcess(PROCESS_SET_INFORMATION, 0, pid);
            if !h.is_null() {
                let class = if below_normal { BELOW_NORMAL_PRIORITY_CLASS } else { NORMAL_PRIORITY_CLASS };
                let _ = SetPriorityClass(h, class);
                let _ = CloseHandle(h);
            }
        }
    }
    #[cfg(unix)]
    {
        const PRIO_PROCESS: i32 = 0;
        extern "C" {
            fn setpriority(which: i32, who: u32, prio: i32) -> i32;
        }
        // SAFETY: `PRIO_PROCESS` with target PID adjusts scheduling niceness cleanly (best-effort).
        unsafe {
            let _ = setpriority(PRIO_PROCESS, pid, if below_normal { 5 } else { 0 });
        }
    }
}

/// The most memory this process has used so far, in bytes: `(peak working set, peak commit)`. The working set is what was in RAM, the commit what
/// was promised to the process (RAM plus paging file), and the number that decides whether another program fits next to it. Windows keeps both
/// exactly; on Linux the second is the peak of the virtual size. `None` where the system gives neither. A worker process (`worker.rs`) reports it
/// when its solve ends, which is how a run learns its memory: in the process of a window it would be the peak of everything the window did.
pub fn peak_memory() -> Option<(u64, u64)> {
    #[cfg(windows)]
    {
        #[repr(C)]
        #[derive(Default)]
        struct Counters {
            cb: u32,
            page_fault_count: u32,
            peak_working_set: usize,
            working_set: usize,
            quota_peak_paged_pool: usize,
            quota_paged_pool: usize,
            quota_peak_nonpaged_pool: usize,
            quota_nonpaged_pool: usize,
            pagefile_usage: usize,
            peak_pagefile_usage: usize,
        }
        #[link(name = "kernel32")]
        extern "system" {
            fn GetCurrentProcess() -> *mut std::ffi::c_void;
            fn K32GetProcessMemoryInfo(process: *mut std::ffi::c_void, counters: *mut Counters, cb: u32) -> i32;
        }
        let mut c = Counters { cb: std::mem::size_of::<Counters>() as u32, ..Counters::default() };
        // SAFETY: the pseudo handle of the current process and a correctly sized, initialised out-parameter that outlives the call.
        let ok = unsafe { K32GetProcessMemoryInfo(GetCurrentProcess(), &mut c, c.cb) };
        (ok != 0).then_some((c.peak_working_set as u64, c.peak_pagefile_usage as u64))
    }
    #[cfg(target_os = "macos")]
    {
        #[repr(C)]
        #[derive(Default)]
        struct TimeVal {
            tv_sec: isize,
            tv_usec: i32,
            _pad: i32,
        }
        #[repr(C)]
        #[derive(Default)]
        struct Rusage {
            ru_utime: TimeVal,
            ru_stime: TimeVal,
            ru_maxrss: isize,
            ru_rest: [isize; 13],
        }
        extern "C" {
            fn getrusage(who: i32, usage: *mut Rusage) -> i32;
        }
        const RUSAGE_SELF: i32 = 0;
        let mut ru = Rusage::default();
        // SAFETY: `ru` is a zeroed out-parameter matching Darwin `struct rusage`. Note Darwin `ru_maxrss` is already in BYTES.
        let rc = unsafe { getrusage(RUSAGE_SELF, &mut ru) };
        (rc == 0 && ru.ru_maxrss > 0).then_some((ru.ru_maxrss as u64, ru.ru_maxrss as u64))
    }
    #[cfg(not(any(windows, target_os = "macos")))]
    {
        let text = std::fs::read_to_string("/proc/self/status").ok()?;
        let kb = |key: &str| -> Option<u64> {
            text.lines().find(|l| l.starts_with(key))?.split_whitespace().nth(1)?.parse::<u64>().ok().map(|k| k * 1024)
        };
        Some((kb("VmHWM:")?, kb("VmPeak:")?))
    }
}

/// Instantaneous resident memory (working set / RSS) of the current process in bytes, used for live admission telemetry.
pub fn current_rss_bytes() -> Option<u64> {
    #[cfg(windows)]
    {
        #[repr(C)]
        #[derive(Default)]
        struct Counters {
            cb: u32,
            page_fault_count: u32,
            peak_working_set: usize,
            working_set: usize,
            quota_peak_paged_pool: usize,
            quota_paged_pool: usize,
            quota_peak_nonpaged_pool: usize,
            quota_nonpaged_pool: usize,
            pagefile_usage: usize,
            peak_pagefile_usage: usize,
        }
        #[link(name = "kernel32")]
        extern "system" {
            fn GetCurrentProcess() -> *mut std::ffi::c_void;
            fn K32GetProcessMemoryInfo(process: *mut std::ffi::c_void, counters: *mut Counters, cb: u32) -> i32;
        }
        let mut c = Counters { cb: std::mem::size_of::<Counters>() as u32, ..Counters::default() };
        // SAFETY: pseudo handle + valid initialized `Counters` buffer.
        let ok = unsafe { K32GetProcessMemoryInfo(GetCurrentProcess(), &mut c, c.cb) };
        (ok != 0 && c.working_set > 0).then_some(c.working_set as u64)
    }
    #[cfg(target_os = "linux")]
    {
        let text = std::fs::read_to_string("/proc/self/status").ok()?;
        let kb = |key: &str| -> Option<u64> {
            text.lines().find(|l| l.starts_with(key))?.split_whitespace().nth(1)?.parse::<u64>().ok().map(|k| k * 1024)
        };
        kb("VmRSS:").or_else(|| kb("VmHWM:"))
    }
    #[cfg(all(unix, not(target_os = "linux")))]
    {
        peak_memory().map(|(ws, _)| ws)
    }
}

/// Returns `true` when running inside an HPC batch allocation (`SLURM_JOB_ID`, `PBS_JOBID`, or `LSB_JOBID`).
pub(crate) fn in_hpc_job() -> bool {
    in_hpc_job_from(&|k| std::env::var(k).ok())
}

pub(crate) fn in_hpc_job_from(get_env: &dyn Fn(&str) -> Option<String>) -> bool {
    ["SLURM_JOB_ID", "PBS_JOBID", "LSB_JOBID"].iter().any(|var| get_env(var).is_some_and(|v| !v.trim().is_empty()))
}

fn clamp_memory_cap((host_total, host_avail): (u64, u64), cap_total: u64, cap_used: Option<u64>) -> (u64, u64) {
    let total = host_total.min(cap_total);
    let cap_avail = match cap_used {
        Some(used) => cap_total.saturating_sub(used),
        None => cap_total,
    };
    let avail = host_avail.min(cap_avail).min(total);
    (total, avail)
}

fn parse_positive_u64_prefix(s: &str) -> Option<u64> {
    let trimmed = s.trim();
    if trimmed.is_empty() {
        return None;
    }
    let digits = trimmed.split(|c: char| !c.is_ascii_digit()).next().unwrap_or("");
    digits.parse::<u64>().ok().filter(|&v| v > 0)
}

fn parse_slurm_memory_limit(get_env: &dyn Fn(&str) -> Option<String>) -> Option<u64> {
    const MIB: u64 = 1_048_576;
    let mut best: Option<u64> = None;
    if let Some(node_mib) = get_env("SLURM_MEM_PER_NODE").as_deref().and_then(parse_positive_u64_prefix) {
        let bytes = node_mib.saturating_mul(MIB);
        best = Some(best.map_or(bytes, |b| b.min(bytes)));
    }
    if let Some(cpu_mib) = get_env("SLURM_MEM_PER_CPU").as_deref().and_then(parse_positive_u64_prefix) {
        let cpus = get_env("SLURM_CPUS_PER_TASK")
            .as_deref()
            .and_then(parse_positive_u64_prefix)
            .or_else(|| get_env("SLURM_CPUS_ON_NODE").as_deref().and_then(parse_positive_u64_prefix))
            .unwrap_or(1);
        let bytes = cpu_mib.saturating_mul(cpus).saturating_mul(MIB);
        best = Some(best.map_or(bytes, |b| b.min(bytes)));
    }
    best
}

#[cfg_attr(not(any(target_os = "linux", test)), allow(dead_code))]
fn parse_cgroup_v2_limits(max_text: &str, current_text: Option<&str>) -> Option<(u64, Option<u64>)> {
    let t = max_text.trim();
    if t.is_empty() || t == "max" {
        return None;
    }
    let cap = t.parse::<u64>().ok()?;
    let used = current_text.and_then(|s| s.trim().parse::<u64>().ok());
    Some((cap, used))
}

#[cfg_attr(not(any(target_os = "linux", test)), allow(dead_code))]
fn parse_cgroup_v1_limits(limit_text: &str, usage_text: Option<&str>, host_total: u64) -> Option<(u64, Option<u64>)> {
    let cap = limit_text.trim().parse::<u64>().ok().filter(|&v| v > 0 && v < host_total)?;
    let used = usage_text.and_then(|s| s.trim().parse::<u64>().ok());
    Some((cap, used))
}

#[cfg(target_os = "linux")]
fn apply_linux_cgroup_limits(host_total: u64, mut mem: (u64, u64)) -> (u64, u64) {
    use std::path::{Path, PathBuf};

    let cgroup_proc = std::fs::read_to_string("/proc/self/cgroup").unwrap_or_default();
    let mut v2_dirs: Vec<PathBuf> = vec![PathBuf::from("/sys/fs/cgroup")];
    let mut v1_dirs: Vec<PathBuf> = vec![PathBuf::from("/sys/fs/cgroup/memory")];

    for line in cgroup_proc.lines() {
        if let Some(rel) = line.strip_prefix("0::") {
            let trimmed = rel.trim().trim_start_matches('/');
            let mut cur = PathBuf::from("/sys/fs/cgroup");
            if !trimmed.is_empty() {
                for comp in Path::new(trimmed).components() {
                    if let std::path::Component::Normal(seg) = comp {
                        cur.push(seg);
                        v2_dirs.push(cur.clone());
                    }
                }
            }
        } else if let Some((_id_ctrl, rel)) = line.split_once(':').and_then(|(_, rest)| rest.split_once(':')) {
            let ctrls = line.split(':').nth(1).unwrap_or("");
            if ctrls.split(',').any(|c| c == "memory") {
                let trimmed = rel.trim().trim_start_matches('/');
                let mut cur = PathBuf::from("/sys/fs/cgroup/memory");
                if !trimmed.is_empty() {
                    for comp in Path::new(trimmed).components() {
                        if let std::path::Component::Normal(seg) = comp {
                            cur.push(seg);
                            v1_dirs.push(cur.clone());
                        }
                    }
                }
            }
        }
    }

    for dir in v2_dirs {
        if let Ok(max_text) = std::fs::read_to_string(dir.join("memory.max")) {
            let current_text = std::fs::read_to_string(dir.join("memory.current")).ok();
            if let Some((cap, used)) = parse_cgroup_v2_limits(&max_text, current_text.as_deref()) {
                mem = clamp_memory_cap(mem, cap, used);
            }
        }
    }
    for dir in v1_dirs {
        if let Ok(limit_text) = std::fs::read_to_string(dir.join("memory.limit_in_bytes")) {
            let usage_text = std::fs::read_to_string(dir.join("memory.usage_in_bytes")).ok();
            if let Some((cap, used)) = parse_cgroup_v1_limits(&limit_text, usage_text.as_deref(), host_total) {
                mem = clamp_memory_cap(mem, cap, used);
            }
        }
    }
    mem
}

#[cfg(windows)]
mod win_job {
    use std::ffi::c_void;

    pub(crate) const JOB_OBJECT_EXTENDED_LIMIT_INFORMATION_CLASS: u32 = 9;
    pub(crate) const JOB_OBJECT_LIMIT_PROCESS_MEMORY: u32 = 0x0000_0100;
    pub(crate) const JOB_OBJECT_LIMIT_JOB_MEMORY: u32 = 0x0000_0200;
    pub(crate) const JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE: u32 = 0x0000_2000;

    #[repr(C)]
    #[derive(Default)]
    pub(crate) struct JobObjectBasicLimitInformation {
        pub(crate) per_process_user_time_limit: i64,
        pub(crate) per_job_user_time_limit: i64,
        pub(crate) limit_flags: u32,
        pub(crate) minimum_working_set_size: usize,
        pub(crate) maximum_working_set_size: usize,
        pub(crate) active_process_limit: u32,
        pub(crate) affinity: usize,
        pub(crate) priority_class: u32,
        pub(crate) scheduling_class: u32,
    }

    #[repr(C)]
    #[derive(Default)]
    pub(crate) struct IoCounters {
        pub(crate) read_operation_count: u64,
        pub(crate) write_operation_count: u64,
        pub(crate) other_operation_count: u64,
        pub(crate) read_transfer_count: u64,
        pub(crate) write_transfer_count: u64,
        pub(crate) other_transfer_count: u64,
    }

    #[repr(C)]
    #[derive(Default)]
    pub(crate) struct JobObjectExtendedLimitInformation {
        pub(crate) basic: JobObjectBasicLimitInformation,
        pub(crate) io_info: IoCounters,
        pub(crate) process_memory_limit: usize,
        pub(crate) job_memory_limit: usize,
        pub(crate) peak_process_memory_used: usize,
        pub(crate) peak_job_memory_used: usize,
    }

    #[link(name = "kernel32")]
    extern "system" {
        pub(crate) fn CreateJobObjectW(attributes: *const c_void, name: *const u16) -> *mut c_void;
        pub(crate) fn SetInformationJobObject(
            job: *mut c_void,
            info_class: u32,
            info: *const c_void,
            info_len: u32,
        ) -> i32;
        pub(crate) fn QueryInformationJobObject(
            job: *mut c_void,
            info_class: u32,
            info: *mut c_void,
            info_len: u32,
            return_length: *mut u32,
        ) -> i32;
        pub(crate) fn AssignProcessToJobObject(job: *mut c_void, process: *mut c_void) -> i32;
        pub(crate) fn TerminateJobObject(job: *mut c_void, exit_code: u32) -> i32;
        pub(crate) fn CloseHandle(handle: *mut c_void) -> i32;
    }

    pub(crate) fn query_job_memory_limit(job: *mut c_void) -> Option<u64> {
        let mut info = JobObjectExtendedLimitInformation::default();
        let mut ret_len = 0u32;
        // SAFETY: `info` is correctly sized and aligned for `JobObjectExtendedLimitInformation`; `job` is either null (current job) or valid.
        let ok = unsafe {
            QueryInformationJobObject(
                job,
                JOB_OBJECT_EXTENDED_LIMIT_INFORMATION_CLASS,
                (&raw mut info).cast(),
                std::mem::size_of::<JobObjectExtendedLimitInformation>() as u32,
                &mut ret_len,
            )
        };
        if ok == 0 {
            return None;
        }
        let flags = info.basic.limit_flags;
        let mut best: Option<u64> = None;
        if flags & JOB_OBJECT_LIMIT_JOB_MEMORY != 0 && info.job_memory_limit > 0 {
            let lim = info.job_memory_limit as u64;
            best = Some(best.map_or(lim, |b| b.min(lim)));
        }
        if flags & JOB_OBJECT_LIMIT_PROCESS_MEMORY != 0 && info.process_memory_limit > 0 {
            let lim = info.process_memory_limit as u64;
            best = Some(best.map_or(lim, |b| b.min(lim)));
        }
        best
    }

    pub(crate) struct ChildJob {
        handle: *mut c_void,
    }

    // SAFETY: A Win32 Job Object HANDLE is a kernel handle safe to move across threads
    // and access via `&self` (`TerminateJobObject` is thread-safe; `Drop` takes `&mut self`).
    unsafe impl Send for ChildJob {}
    unsafe impl Sync for ChildJob {}

    impl ChildJob {
        pub(crate) fn kill_on_close_for(child: &std::process::Child) -> Option<Self> {
            use std::os::windows::io::AsRawHandle;
            // SAFETY: creates an anonymous Job Object, configures KILL_ON_JOB_CLOSE, and assigns the live child process handle.
            unsafe {
                let job = CreateJobObjectW(std::ptr::null(), std::ptr::null());
                if job.is_null() {
                    return None;
                }
                let mut info = JobObjectExtendedLimitInformation::default();
                info.basic.limit_flags = JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE;
                if SetInformationJobObject(
                    job,
                    JOB_OBJECT_EXTENDED_LIMIT_INFORMATION_CLASS,
                    (&raw const info).cast(),
                    std::mem::size_of::<JobObjectExtendedLimitInformation>() as u32,
                ) == 0
                {
                    CloseHandle(job);
                    return None;
                }
                if AssignProcessToJobObject(job, child.as_raw_handle()) == 0 {
                    CloseHandle(job);
                    return None;
                }
                Some(Self { handle: job })
            }
        }

        pub(crate) fn terminate(&self, exit_code: u32) {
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
                // SAFETY: `self.handle` is owned by `self` and closed once on drop.
                unsafe {
                    let _ = CloseHandle(self.handle);
                }
                self.handle = std::ptr::null_mut();
            }
        }
    }
}

#[cfg(windows)]
pub(crate) use win_job::ChildJob;

#[cfg_attr(not(any(target_os = "macos", test)), allow(dead_code))]
fn macos_available_bytes_from_counts(
    total: u64,
    page_size: u64,
    free: u32,
    inactive: u32,
    purgeable: u32,
    speculative: u32,
) -> u64 {
    let avail_pages = (free as u64)
        .saturating_add(inactive as u64)
        .saturating_add(purgeable as u64)
        .saturating_sub(speculative as u64);
    avail_pages.saturating_mul(page_size).min(total)
}

/// The memory of the machine and what is available now without paging, in bytes: `(total, available)`,
/// clamped to the tightest active limit across physical RAM, Linux cgroups (v2/v1), Slurm allocations,
/// and Windows Job Object limits. `None` where the system does not say.
pub fn system_memory() -> Option<(u64, u64)> {
    let mut mem = {
        #[cfg(windows)]
        {
            #[repr(C)]
            struct Status {
                length: u32,
                memory_load: u32,
                total_phys: u64,
                avail_phys: u64,
                total_page_file: u64,
                avail_page_file: u64,
                total_virtual: u64,
                avail_virtual: u64,
                avail_extended_virtual: u64,
            }
            #[link(name = "kernel32")]
            extern "system" {
                fn GlobalMemoryStatusEx(status: *mut Status) -> i32;
            }
            let mut s = Status {
                length: std::mem::size_of::<Status>() as u32,
                memory_load: 0,
                total_phys: 0,
                avail_phys: 0,
                total_page_file: 0,
                avail_page_file: 0,
                total_virtual: 0,
                avail_virtual: 0,
                avail_extended_virtual: 0,
            };
            // SAFETY: a correctly sized struct with its length field set, which outlives the call.
            let ok = unsafe { GlobalMemoryStatusEx(&mut s) };
            (ok != 0).then_some((s.total_phys, s.avail_phys))?
        }
        #[cfg(target_os = "macos")]
        {
            use std::ffi::{c_void, CString};

            #[repr(C)]
            #[derive(Default)]
            struct VmStatistics64 {
                free_count: u32,
                active_count: u32,
                inactive_count: u32,
                wire_count: u32,
                zero_fill_count: u64,
                reactivations: u64,
                pageins: u64,
                pageouts: u64,
                faults: u64,
                cow_faults: u64,
                lookups: u64,
                hits: u64,
                purges: u64,
                purgeable_count: u32,
                speculative_count: u32,
                decompressions: u64,
                compressions: u64,
                swapins: u64,
                swapouts: u64,
                compressor_page_count: u32,
                throttled_count: u32,
                external_page_count: u32,
                internal_page_count: u32,
                total_uncompressed_pages_in_compressor: u64,
            }

            extern "C" {
                fn sysctlbyname(
                    name: *const i8,
                    oldp: *mut c_void,
                    oldlenp: *mut usize,
                    newp: *const c_void,
                    newlen: usize,
                ) -> i32;
                fn mach_host_self() -> u32;
                fn host_statistics64(host: u32, flavor: i32, info: *mut u32, count: *mut u32) -> i32;
                fn sysconf(name: i32) -> isize;
            }
            const HOST_VM_INFO64: i32 = 4;
            const _SC_PAGESIZE: i32 = 29;

            let cname = CString::new("hw.memsize").ok()?;
            let mut total: u64 = 0;
            let mut len = std::mem::size_of::<u64>();
            // SAFETY: valid CString pointer and properly sized 64-bit output buffer.
            let rc = unsafe { sysctlbyname(cname.as_ptr(), (&raw mut total).cast(), &mut len, std::ptr::null(), 0) };
            if rc != 0 || total == 0 {
                return None;
            }
            // SAFETY: valid POSIX sysconf selector.
            let ps = unsafe { sysconf(_SC_PAGESIZE) };
            let page_size = if ps > 0 { ps as u64 } else { 16_384 };

            let mut vm = VmStatistics64::default();
            let mut count = (std::mem::size_of::<VmStatistics64>() / std::mem::size_of::<u32>()) as u32;
            // SAFETY: `vm` matches Darwin `HOST_VM_INFO64` (38 integer_t words) and `count` matches its size.
            let hrc = unsafe { host_statistics64(mach_host_self(), HOST_VM_INFO64, (&raw mut vm).cast(), &mut count) };
            let avail = if hrc == 0 {
                macos_available_bytes_from_counts(
                    total,
                    page_size,
                    vm.free_count,
                    vm.inactive_count,
                    vm.purgeable_count,
                    vm.speculative_count,
                )
            } else {
                total / 2
            };
            (total, avail.max(1))
        }
        #[cfg(not(any(windows, target_os = "macos")))]
        {
            let text = std::fs::read_to_string("/proc/meminfo").ok()?;
            let kb = |key: &str| -> Option<u64> {
                text.lines()
                    .find(|l| l.starts_with(key))?
                    .split_whitespace()
                    .nth(1)?
                    .parse::<u64>()
                    .ok()
                    .map(|k| k * 1024)
            };
            (kb("MemTotal:")?, kb("MemAvailable:")?)
        }
    };
    #[cfg(target_os = "linux")]
    {
        mem = apply_linux_cgroup_limits(mem.0, mem);
    }
    #[cfg(windows)]
    if let Some(job_cap) = win_job::query_job_memory_limit(std::ptr::null_mut()) {
        mem = clamp_memory_cap(mem, job_cap, None);
    }
    if let Some(slurm_cap) = parse_slurm_memory_limit(&|k| std::env::var(k).ok()) {
        mem = clamp_memory_cap(mem, slurm_cap, None);
    }
    Some(mem)
}

/// Starts `program args...` as a process that belongs to nobody: it outlives the program that started it, has no console and no standard
/// streams, and **inherits no handle** of the starter's. The last matters as much as the first: a child that inherited the pipe a host reads the
/// starter's output from would keep that pipe open after the starter ended, and the host would wait for ever for its end. On Windows it is made
/// with `CreateProcessW` (inheritance off, which `std::process::Command` cannot say) outside the job object of the starter where the system lets
/// it (a window or terminal that ends kills the processes of its job); elsewhere in a process group of its own with the standard streams null.
pub fn spawn_detached(program: &std::path::Path, args: &[std::ffi::OsString]) -> std::io::Result<()> {
    #[cfg(windows)]
    {
        use std::ffi::c_void;
        use std::os::windows::ffi::OsStrExt;
        #[repr(C)]
        struct StartupInfoW {
            cb: u32,
            reserved: *mut u16,
            desktop: *mut u16,
            title: *mut u16,
            x: u32,
            y: u32,
            x_size: u32,
            y_size: u32,
            x_chars: u32,
            y_chars: u32,
            fill: u32,
            flags: u32,
            show: u16,
            reserved2: u16,
            reserved2_ptr: *mut u8,
            std_in: *mut c_void,
            std_out: *mut c_void,
            std_err: *mut c_void,
        }
        #[repr(C)]
        struct ProcessInformation {
            process: *mut c_void,
            thread: *mut c_void,
            pid: u32,
            tid: u32,
        }
        #[link(name = "kernel32")]
        extern "system" {
            fn CreateProcessW(
                application: *const u16,
                command_line: *mut u16,
                process_attributes: *const c_void,
                thread_attributes: *const c_void,
                inherit_handles: i32,
                flags: u32,
                environment: *const c_void,
                directory: *const u16,
                startup: *const StartupInfoW,
                info: *mut ProcessInformation,
            ) -> i32;
            fn CloseHandle(handle: *mut c_void) -> i32;
        }
        // the command line as the C runtime of the child will split it: every word quoted, quotes escaped, backslashes before a quote doubled
        fn quote(word: &std::ffi::OsStr, out: &mut Vec<u16>) {
            const BACKSLASH: u16 = b'\\' as u16;
            const QUOTE: u16 = b'"' as u16;
            out.push(QUOTE);
            let mut backslashes = 0usize;
            for c in word.encode_wide() {
                if c == BACKSLASH {
                    backslashes += 1;
                    continue;
                }
                if c == QUOTE {
                    out.extend(std::iter::repeat_n(BACKSLASH, backslashes * 2 + 1));
                } else {
                    out.extend(std::iter::repeat_n(BACKSLASH, backslashes));
                }
                backslashes = 0;
                out.push(c);
            }
            out.extend(std::iter::repeat_n(BACKSLASH, backslashes * 2));
            out.push(QUOTE);
        }
        let mut line: Vec<u16> = vec![];
        quote(program.as_os_str(), &mut line);
        for a in args {
            line.push(' ' as u16);
            quote(a, &mut line);
        }
        line.push(0);
        let app: Vec<u16> = program.as_os_str().encode_wide().chain(Some(0)).collect();
        // DETACHED_PROCESS | CREATE_NEW_PROCESS_GROUP | CREATE_NO_WINDOW, and CREATE_BREAKAWAY_FROM_JOB unless inside an HPC scheduler job.
        const BASE: u32 = 0x0000_0008 | 0x0000_0200 | 0x0800_0000;
        const BREAKAWAY: u32 = 0x0100_0000;
        let hpc = in_hpc_job();
        let flag_attempts: &[u32] = if hpc { &[BASE] } else { &[BASE | BREAKAWAY, BASE] };
        for &flags in flag_attempts {
            let si = StartupInfoW {
                cb: std::mem::size_of::<StartupInfoW>() as u32,
                reserved: std::ptr::null_mut(),
                desktop: std::ptr::null_mut(),
                title: std::ptr::null_mut(),
                x: 0,
                y: 0,
                x_size: 0,
                y_size: 0,
                x_chars: 0,
                y_chars: 0,
                fill: 0,
                flags: 0,
                show: 0,
                reserved2: 0,
                reserved2_ptr: std::ptr::null_mut(),
                std_in: std::ptr::null_mut(),
                std_out: std::ptr::null_mut(),
                std_err: std::ptr::null_mut(),
            };
            let mut info =
                ProcessInformation { process: std::ptr::null_mut(), thread: std::ptr::null_mut(), pid: 0, tid: 0 };
            let mut buf = line.clone();
            // SAFETY: every pointer is to a live, correctly laid out value or null; the command line is a writable NUL-terminated buffer, as the
            // function requires; the two handles it returns are closed at once.
            let ok = unsafe {
                CreateProcessW(
                    app.as_ptr(),
                    buf.as_mut_ptr(),
                    std::ptr::null(),
                    std::ptr::null(),
                    0,
                    flags,
                    std::ptr::null(),
                    std::ptr::null(),
                    &si,
                    &mut info,
                )
            };
            if ok != 0 {
                // SAFETY: handles returned by the successful call above.
                unsafe {
                    CloseHandle(info.process);
                    CloseHandle(info.thread);
                }
                return Ok(());
            }
        }
        Err(std::io::Error::last_os_error())
    }
    #[cfg(not(windows))]
    {
        use std::os::unix::process::CommandExt;
        let mut cmd = std::process::Command::new(program);
        cmd.args(args)
            .stdin(std::process::Stdio::null())
            .stdout(std::process::Stdio::null())
            .stderr(std::process::Stdio::null());
        if !in_hpc_job() {
            cmd.process_group(0);
        }
        cmd.spawn().map(|_| ())
    }
}

/// Parsed CLI flags for `nyx-worker` (`--sandbox` / `NYX_WORKER_SANDBOX=1` plus `--job <dir>` or `<dir>`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WorkerCliArgs {
    pub sandbox: bool,
    pub job_dir: Option<std::path::PathBuf>,
    pub forward_args: Vec<String>,
}

/// Returns `true` when `NYX_WORKER_SANDBOX` asks for opt-in worker containment (`1`, `true`, or `yes`).
pub fn is_sandbox_env_enabled(val: Option<&str>) -> bool {
    val.is_some_and(|v| matches!(v.trim().to_ascii_lowercase().as_str(), "1" | "true" | "yes"))
}

/// Parses `nyx-worker` CLI flags, extracting optional `--sandbox` while preserving `--job <dir>`, `--worker <dir>`, and `<dir>`.
pub fn parse_worker_args(args: &[String], sandbox_env: Option<&str>) -> WorkerCliArgs {
    let mut sandbox = is_sandbox_env_enabled(sandbox_env);
    let mut forward_args = Vec::with_capacity(args.len());
    for arg in args {
        if arg == "--sandbox" {
            sandbox = true;
        } else {
            forward_args.push(arg.clone());
        }
    }
    if forward_args.len() == 1 && !forward_args[0].starts_with('-') {
        let dir = forward_args[0].clone();
        forward_args = vec!["--job".to_string(), dir];
    }
    let job_dir = match forward_args.as_slice() {
        [flag, dir] if flag == "--job" || flag == "--worker" => Some(std::path::PathBuf::from(dir)),
        _ => None,
    };
    WorkerCliArgs { sandbox, job_dir, forward_args }
}

/// Filesystem access tier for a path rule in the worker Landlock allowlist.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SandboxAccess {
    ReadOnly,
    ReadWrite,
    DeviceReadWrite,
}

/// One path rule in the opt-in worker sandbox allowlist.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SandboxPathRule {
    pub path: std::path::PathBuf,
    pub access: SandboxAccess,
    pub required: bool,
}

fn push_sandbox_rule(
    rules: &mut Vec<SandboxPathRule>,
    path: std::path::PathBuf,
    access: SandboxAccess,
    required: bool,
) {
    if path.as_os_str().is_empty() {
        return;
    }
    if let Some(existing) = rules.iter_mut().find(|r| r.path == path) {
        existing.required |= required;
        existing.access = match (existing.access, access) {
            (SandboxAccess::ReadWrite, _) | (_, SandboxAccess::ReadWrite) => SandboxAccess::ReadWrite,
            (SandboxAccess::DeviceReadWrite, _) | (_, SandboxAccess::DeviceReadWrite) => SandboxAccess::DeviceReadWrite,
            _ => SandboxAccess::ReadOnly,
        };
        return;
    }
    rules.push(SandboxPathRule { path, access, required });
}

/// Builds the directory/device allowlist for `apply_worker_sandbox` from an explicit environment and path probe.
pub fn build_worker_sandbox_allowlist_with(
    job_dir: &std::path::Path,
    exe_path: Option<&std::path::Path>,
    get_env: &dyn Fn(&str) -> Option<std::ffi::OsString>,
    nvidia_devs: &[std::path::PathBuf],
    path_exists: &dyn Fn(&std::path::Path) -> bool,
) -> Vec<SandboxPathRule> {
    use std::path::{Path, PathBuf};

    let mut rules = Vec::new();
    push_sandbox_rule(&mut rules, job_dir.to_path_buf(), SandboxAccess::ReadWrite, true);
    let job_tmp = job_dir.join("tmp");
    if path_exists(&job_tmp) {
        push_sandbox_rule(&mut rules, job_tmp, SandboxAccess::ReadWrite, false);
    }

    for sys_ro in [
        "/usr",
        "/lib",
        "/lib64",
        "/etc",
        "/opt",
        "/proc/self",
        "/proc/meminfo",
        "/proc/cpuinfo",
        "/sys/fs/cgroup",
        "/sys/devices",
        "/sys/dev",
    ] {
        let p = Path::new(sys_ro);
        if path_exists(p) {
            push_sandbox_rule(&mut rules, p.to_path_buf(), SandboxAccess::ReadOnly, false);
        }
    }

    if let Some(mats) = get_env("NYX_MATERIALS") {
        for dir in std::env::split_paths(&mats) {
            if !dir.as_os_str().is_empty() && path_exists(&dir) {
                push_sandbox_rule(&mut rules, dir, SandboxAccess::ReadOnly, false);
            }
        }
    }

    if let Some(exe_dir) = exe_path.and_then(Path::parent) {
        for rel in [
            exe_dir.join("materials"),
            exe_dir.join("..").join("materials"),
            exe_dir.join("..").join("share").join("nyx").join("materials"),
        ] {
            if path_exists(&rel) {
                push_sandbox_rule(&mut rules, rel, SandboxAccess::ReadOnly, false);
            }
        }
    }

    for dev_path in ["/dev/dri", "/dev/null", "/dev/zero", "/dev/urandom"] {
        let p = Path::new(dev_path);
        if path_exists(p) {
            push_sandbox_rule(&mut rules, p.to_path_buf(), SandboxAccess::DeviceReadWrite, false);
        }
    }
    for dev in nvidia_devs {
        if path_exists(dev) {
            push_sandbox_rule(&mut rules, dev.clone(), SandboxAccess::DeviceReadWrite, false);
        }
    }

    if let Some(slurm_tmp) = get_env("SLURM_TMPDIR").filter(|v| !v.is_empty()) {
        let p = PathBuf::from(&slurm_tmp);
        if path_exists(&p) {
            push_sandbox_rule(&mut rules, p.clone(), SandboxAccess::ReadOnly, false);
        }
        let p_tmp = p.join("tmp");
        if path_exists(&p_tmp) {
            push_sandbox_rule(&mut rules, p_tmp, SandboxAccess::ReadOnly, false);
        }
    }
    if in_hpc_job_from(&|k| get_env(k).and_then(|v| v.into_string().ok())) {
        let tmp = Path::new("/tmp");
        if path_exists(tmp) {
            push_sandbox_rule(&mut rules, tmp.to_path_buf(), SandboxAccess::ReadOnly, false);
        }
    }

    rules
}

/// Builds the host allowlist for `apply_worker_sandbox(job_dir)`.
pub fn build_worker_sandbox_allowlist(job_dir: &std::path::Path) -> Vec<SandboxPathRule> {
    let exe = std::env::current_exe().ok();
    let nvidia_devs = {
        #[cfg(target_os = "linux")]
        {
            let mut devs = Vec::new();
            if let Ok(rd) = std::fs::read_dir("/dev") {
                for entry in rd.flatten() {
                    if let Some(name) = entry.file_name().to_str() {
                        if name.starts_with("nvidia") {
                            devs.push(entry.path());
                        }
                    }
                }
                devs.sort();
            }
            devs
        }
        #[cfg(not(target_os = "linux"))]
        {
            Vec::new()
        }
    };
    build_worker_sandbox_allowlist_with(job_dir, exe.as_deref(), &|k| std::env::var_os(k), &nvidia_devs, &|p| {
        p.exists()
    })
}

/// Applies opt-in OS containment scoped to `job_dir` (`--sandbox` / `NYX_WORKER_SANDBOX=1`).
///
/// On Linux this enforces `PR_SET_NO_NEW_PRIVS` and a directory-scoped Landlock ruleset (degrading gracefully
/// on legacy HPC kernels returning `ENOSYS` or `EOPNOTSUPP`). On Windows it applies child-process creation
/// mitigation where supported without blocking dynamic code needed by GPU ICD drivers.
pub fn apply_worker_sandbox(job_dir: &std::path::Path) -> Result<(), String> {
    #[cfg(target_os = "linux")]
    {
        use std::ffi::{c_char, CString};
        use std::os::unix::ffi::OsStrExt;

        const PR_SET_NO_NEW_PRIVS: i32 = 38;
        const SYS_LANDLOCK_CREATE_RULESET: isize = 444;
        const SYS_LANDLOCK_ADD_RULE: isize = 445;
        const SYS_LANDLOCK_RESTRICT_SELF: isize = 446;
        const LANDLOCK_CREATE_RULESET_VERSION: usize = 1;
        const LANDLOCK_RULE_PATH_BENEATH: usize = 1;

        const LANDLOCK_ACCESS_FS_EXECUTE: u64 = 1 << 0;
        const LANDLOCK_ACCESS_FS_WRITE_FILE: u64 = 1 << 1;
        const LANDLOCK_ACCESS_FS_READ_FILE: u64 = 1 << 2;
        const LANDLOCK_ACCESS_FS_READ_DIR: u64 = 1 << 3;
        const LANDLOCK_ACCESS_FS_ABI1_ALL: u64 = (1u64 << 13) - 1;
        const LANDLOCK_ACCESS_FS_REFER: u64 = 1 << 13;
        const LANDLOCK_ACCESS_FS_TRUNCATE: u64 = 1 << 14;

        const O_PATH: i32 = 0o10000000;
        const O_CLOEXEC: i32 = 0x80000;
        const ENOENT: i32 = 2;
        const EACCES: i32 = 13;
        const ENOTDIR: i32 = 20;
        const ENOSYS: i32 = 38;
        const ELOOP: i32 = 40;
        const EOPNOTSUPP: i32 = 95;

        #[repr(C)]
        struct LandlockRulesetAttr {
            handled_access_fs: u64,
        }

        #[repr(C, packed)]
        struct LandlockPathBeneathAttr {
            allowed_access: u64,
            parent_fd: i32,
        }

        extern "C" {
            fn prctl(option: i32, ...) -> i32;
            fn syscall(number: isize, ...) -> isize;
            fn open(pathname: *const c_char, flags: i32, ...) -> i32;
            fn close(fd: i32) -> i32;
        }

        // SAFETY: `prctl(PR_SET_NO_NEW_PRIVS, 1, 0, 0, 0)` takes scalar arguments only.
        if unsafe { prctl(PR_SET_NO_NEW_PRIVS, 1usize, 0usize, 0usize, 0usize) } != 0 {
            return Err(format!("prctl(PR_SET_NO_NEW_PRIVS) failed: {}", std::io::Error::last_os_error()));
        }

        // SAFETY: `LANDLOCK_CREATE_RULESET_VERSION` takes null attr pointer and size 0.
        let abi = unsafe {
            syscall(
                SYS_LANDLOCK_CREATE_RULESET,
                std::ptr::null::<LandlockRulesetAttr>(),
                0usize,
                LANDLOCK_CREATE_RULESET_VERSION,
            )
        };
        if abi < 0 {
            let err = std::io::Error::last_os_error();
            if matches!(err.raw_os_error(), Some(ENOSYS | EOPNOTSUPP)) {
                return Ok(());
            }
            return Err(format!("landlock ABI probe failed: {err}"));
        }
        if abi < 1 {
            return Ok(());
        }

        let mut handled = LANDLOCK_ACCESS_FS_ABI1_ALL;
        if abi >= 2 {
            handled |= LANDLOCK_ACCESS_FS_REFER;
        }
        if abi >= 3 {
            handled |= LANDLOCK_ACCESS_FS_TRUNCATE;
        }

        let attr = LandlockRulesetAttr { handled_access_fs: handled };
        // SAFETY: `attr` is valid initialized storage matching `LandlockRulesetAttr` size.
        let ruleset_fd = unsafe {
            syscall(
                SYS_LANDLOCK_CREATE_RULESET,
                &attr as *const LandlockRulesetAttr,
                std::mem::size_of::<LandlockRulesetAttr>(),
                0usize,
            )
        };
        if ruleset_fd < 0 {
            let err = std::io::Error::last_os_error();
            if matches!(err.raw_os_error(), Some(ENOSYS | EOPNOTSUPP)) {
                return Ok(());
            }
            return Err(format!("landlock_create_ruleset failed: {err}"));
        }
        let ruleset_i32 = ruleset_fd as i32;

        let apply_rules = || -> Result<(), String> {
            let allowlist = build_worker_sandbox_allowlist(job_dir);
            for rule in allowlist {
                let meta = match std::fs::metadata(&rule.path) {
                    Ok(m) => m,
                    Err(e) if !rule.required => {
                        let _ = e;
                        continue;
                    }
                    Err(e) => {
                        return Err(format!("sandbox path {}: {e}", rule.path.display()));
                    }
                };
                let c_path = match CString::new(rule.path.as_os_str().as_bytes()) {
                    Ok(c) => c,
                    Err(_) if !rule.required => continue,
                    Err(e) => return Err(format!("sandbox path {}: {e}", rule.path.display())),
                };
                // SAFETY: `c_path` is a NUL-terminated path string; `O_PATH | O_CLOEXEC` opens only a path descriptor.
                let path_fd = unsafe { open(c_path.as_ptr(), O_PATH | O_CLOEXEC) };
                if path_fd < 0 {
                    let err = std::io::Error::last_os_error();
                    if !rule.required && matches!(err.raw_os_error(), Some(ENOENT | ENOTDIR | EACCES | ELOOP)) {
                        continue;
                    }
                    return Err(format!("open(O_PATH) {}: {err}", rule.path.display()));
                }
                let is_dir = meta.is_dir();
                let allowed_access = match (rule.access, is_dir) {
                    (SandboxAccess::ReadOnly, true) => {
                        (LANDLOCK_ACCESS_FS_READ_FILE | LANDLOCK_ACCESS_FS_READ_DIR | LANDLOCK_ACCESS_FS_EXECUTE)
                            & handled
                    }
                    (SandboxAccess::ReadOnly, false) => {
                        (LANDLOCK_ACCESS_FS_READ_FILE | LANDLOCK_ACCESS_FS_EXECUTE) & handled
                    }
                    (SandboxAccess::ReadWrite, true) => handled,
                    (SandboxAccess::ReadWrite, false) => {
                        (LANDLOCK_ACCESS_FS_READ_FILE | LANDLOCK_ACCESS_FS_WRITE_FILE | LANDLOCK_ACCESS_FS_TRUNCATE)
                            & handled
                    }
                    (SandboxAccess::DeviceReadWrite, true) => {
                        (LANDLOCK_ACCESS_FS_READ_FILE | LANDLOCK_ACCESS_FS_WRITE_FILE | LANDLOCK_ACCESS_FS_READ_DIR)
                            & handled
                    }
                    (SandboxAccess::DeviceReadWrite, false) => {
                        (LANDLOCK_ACCESS_FS_READ_FILE | LANDLOCK_ACCESS_FS_WRITE_FILE) & handled
                    }
                };
                let path_beneath = LandlockPathBeneathAttr { allowed_access, parent_fd: path_fd };
                // SAFETY: `ruleset_fd` and `path_fd` are live open descriptors and `path_beneath` is `#[repr(C, packed)]`.
                let rc = unsafe {
                    syscall(
                        SYS_LANDLOCK_ADD_RULE,
                        ruleset_fd,
                        LANDLOCK_RULE_PATH_BENEATH,
                        &path_beneath as *const LandlockPathBeneathAttr,
                        0usize,
                    )
                };
                let add_err = if rc < 0 { Some(std::io::Error::last_os_error()) } else { None };
                // SAFETY: `path_fd` is owned by this loop iteration and closed unconditionally.
                unsafe {
                    let _ = close(path_fd);
                }
                if let Some(err) = add_err {
                    if rule.required {
                        return Err(format!("landlock_add_rule {}: {err}", rule.path.display()));
                    }
                }
            }
            // SAFETY: `ruleset_fd` is a valid configured Landlock ruleset descriptor.
            if unsafe { syscall(SYS_LANDLOCK_RESTRICT_SELF, ruleset_fd, 0usize) } < 0 {
                return Err(format!("landlock_restrict_self failed: {}", std::io::Error::last_os_error()));
            }
            Ok(())
        };

        let res = apply_rules();
        // SAFETY: `ruleset_i32` is closed unconditionally before returning.
        unsafe {
            let _ = close(ruleset_i32);
        }
        res
    }
    #[cfg(windows)]
    {
        let _ = job_dir;
        const PROCESS_CHILD_PROCESS_POLICY: i32 = 13;
        const ERROR_NOT_SUPPORTED: i32 = 50;
        const ERROR_INVALID_PARAMETER: i32 = 87;

        #[repr(C)]
        struct PolicyFlags {
            flags: u32,
        }

        #[link(name = "kernel32")]
        extern "system" {
            fn SetProcessMitigationPolicy(mitigation_policy: i32, buffer: *const PolicyFlags, length: usize) -> i32;
        }

        // Only restrict child process creation; do NOT enable ProcessDynamicCodePolicy so GPU ICD drivers keep working.
        let buf = PolicyFlags { flags: 1 };
        // SAFETY: `buf` is a 4-byte `#[repr(C)]` `PROCESS_MITIGATION_CHILD_PROCESS_POLICY` struct that outlives the call.
        let ok = unsafe {
            SetProcessMitigationPolicy(PROCESS_CHILD_PROCESS_POLICY, &buf, std::mem::size_of::<PolicyFlags>())
        };
        if ok != 0 {
            return Ok(());
        }
        let err = std::io::Error::last_os_error();
        if matches!(err.raw_os_error(), Some(ERROR_NOT_SUPPORTED | ERROR_INVALID_PARAMETER)) {
            return Ok(());
        }
        Err(format!("ProcessChildProcessPolicy failed: {err}"))
    }
    #[cfg(not(any(target_os = "linux", windows)))]
    {
        let _ = job_dir;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn the_machine_says_how_much_memory_it_has_and_how_much_is_free() {
        if cfg!(any(windows, target_os = "linux", target_os = "macos")) {
            let (total, free) = super::system_memory().expect("the system gives it");
            assert!(total > 1_000_000_000 && free <= total && free > 0, "{total} {free}");
        }
        assert_eq!(
            super::macos_available_bytes_from_counts(64 * 1024 * 1024 * 1024, 16_384, 50_000, 900_000, 100_000, 50_000),
            1_000_000 * 16_384
        );
    }

    #[test]
    fn this_process_has_a_peak_memory() {
        if cfg!(any(windows, target_os = "linux", target_os = "macos")) {
            let (ws, commit) = super::peak_memory().expect("the system gives it");
            assert!(ws > 1_000_000 && ws < 64 * 1024 * 1024 * 1024 && commit > 0, "{ws} {commit}");
        }
    }

    #[test]
    fn the_request_is_accepted_on_windows_and_ignored_elsewhere() {
        // a refusal on an old Windows is not a failure of the program; the call must simply not crash
        let accepted = super::opt_out_of_power_throttling();
        if !cfg!(windows) {
            assert!(!accepted);
        }
    }

    #[test]
    fn system_memory_clamping_parsers_for_cgroup_and_slurm() {
        let host = (64_u64 * 1024 * 1024 * 1024, 32_u64 * 1024 * 1024 * 1024);

        // cgroup v2: "max" ignored, numeric cap clamps total and available via memory.current
        assert!(super::parse_cgroup_v2_limits("max\n", Some("1000\n")).is_none());
        let (cap, used) = super::parse_cgroup_v2_limits("4294967296\n", Some("1073741824\n")).unwrap();
        assert_eq!(super::clamp_memory_cap(host, cap, used), (4_294_967_296, 3_221_225_472));

        // cgroup v1: sentinel values >= host are ignored
        assert!(super::parse_cgroup_v1_limits("9223372036854771712\n", Some("100\n"), host.0).is_none());
        let (cap1, used1) = super::parse_cgroup_v1_limits("2147483648\n", Some("536870912\n"), host.0).unwrap();
        assert_eq!(super::clamp_memory_cap(host, cap1, used1), (2_147_483_648, 1_610_612_736));

        // SLURM_MEM_PER_NODE and SLURM_MEM_PER_CPU * cpus
        let slurm_node = super::parse_slurm_memory_limit(&|k| match k {
            "SLURM_MEM_PER_NODE" => Some("2048".into()),
            _ => None,
        })
        .unwrap();
        assert_eq!(slurm_node, 2048 * 1_048_576);

        let slurm_cpu = super::parse_slurm_memory_limit(&|k| match k {
            "SLURM_MEM_PER_CPU" => Some("512".into()),
            "SLURM_CPUS_PER_TASK" => Some("4".into()),
            _ => None,
        })
        .unwrap();
        assert_eq!(slurm_cpu, 2048 * 1_048_576);

        let slurm_fallback_node_cpus = super::parse_slurm_memory_limit(&|k| match k {
            "SLURM_MEM_PER_CPU" => Some("256".into()),
            "SLURM_CPUS_ON_NODE" => Some("8(x2)".into()),
            _ => None,
        })
        .unwrap();
        assert_eq!(slurm_fallback_node_cpus, 2048 * 1_048_576);

        // Process-level HPC job detector
        assert!(!super::in_hpc_job_from(&|_| None));
        assert!(super::in_hpc_job_from(&|k| (k == "SLURM_JOB_ID").then(|| "12345".into())));
        assert!(super::in_hpc_job_from(&|k| (k == "PBS_JOBID").then(|| "99.pbs".into())));
        assert!(super::in_hpc_job_from(&|k| (k == "LSB_JOBID").then(|| "77".into())));
    }

    #[test]
    fn system_memory_clamps_slurm_env_in_subprocess() {
        if std::env::var("NYX_TEST_SLURM_MEM_CHILD").as_deref() == Ok("1") {
            let (total, avail) = super::system_memory().expect("system_memory");
            assert!(total <= 128 * 1_048_576, "expected clamped total <= 128 MiB, got {total}");
            assert!(avail <= total && avail > 0, "unexpected avail={avail} total={total}");
            return;
        }
        let exe = std::env::current_exe().unwrap();
        let out = std::process::Command::new(exe)
            .args(["--exact", "process::tests::system_memory_clamps_slurm_env_in_subprocess", "--nocapture"])
            .env("NYX_TEST_SLURM_MEM_CHILD", "1")
            .env("SLURM_MEM_PER_NODE", "128")
            .output()
            .unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    }

    #[cfg(windows)]
    #[test]
    fn windows_job_object_memory_limit_queries_active_limits() {
        use super::win_job::*;
        unsafe {
            let job = CreateJobObjectW(std::ptr::null(), std::ptr::null());
            assert!(!job.is_null());
            let mut info = JobObjectExtendedLimitInformation::default();
            info.basic.limit_flags = JOB_OBJECT_LIMIT_JOB_MEMORY | JOB_OBJECT_LIMIT_PROCESS_MEMORY;
            info.job_memory_limit = 512 * 1024 * 1024;
            info.process_memory_limit = 256 * 1024 * 1024;
            let ok = SetInformationJobObject(
                job,
                JOB_OBJECT_EXTENDED_LIMIT_INFORMATION_CLASS,
                (&raw const info).cast(),
                std::mem::size_of::<JobObjectExtendedLimitInformation>() as u32,
            );
            assert_ne!(ok, 0);
            assert_eq!(query_job_memory_limit(job), Some(256 * 1024 * 1024));
            CloseHandle(job);
        }
    }

    #[test]
    fn worker_cli_sandbox_parsing_handles_flags_shorthand_and_env() {
        let s = |v: &[&str]| v.iter().map(|x| (*x).to_string()).collect::<Vec<_>>();

        // Default `--job <dir>` without `--sandbox` or env
        let p = super::parse_worker_args(&s(&["--job", "/tmp/job1"]), None);
        assert!(!p.sandbox);
        assert_eq!(p.job_dir.as_deref(), Some(std::path::Path::new("/tmp/job1")));
        assert_eq!(p.forward_args, s(&["--job", "/tmp/job1"]));

        // `--sandbox --job <dir>` and `--job <dir> --sandbox`
        let p = super::parse_worker_args(&s(&["--sandbox", "--job", "/tmp/job2"]), None);
        assert!(p.sandbox);
        assert_eq!(p.job_dir.as_deref(), Some(std::path::Path::new("/tmp/job2")));
        assert_eq!(p.forward_args, s(&["--job", "/tmp/job2"]));

        let p = super::parse_worker_args(&s(&["--job", "/tmp/job3", "--sandbox"]), None);
        assert!(p.sandbox);
        assert_eq!(p.job_dir.as_deref(), Some(std::path::Path::new("/tmp/job3")));
        assert_eq!(p.forward_args, s(&["--job", "/tmp/job3"]));

        // Bare `<dir>` shorthand + `--sandbox <dir>`
        let p = super::parse_worker_args(&s(&["/tmp/job4"]), None);
        assert!(!p.sandbox);
        assert_eq!(p.job_dir.as_deref(), Some(std::path::Path::new("/tmp/job4")));
        assert_eq!(p.forward_args, s(&["--job", "/tmp/job4"]));

        let p = super::parse_worker_args(&s(&["--sandbox", "/tmp/job5"]), None);
        assert!(p.sandbox);
        assert_eq!(p.job_dir.as_deref(), Some(std::path::Path::new("/tmp/job5")));
        assert_eq!(p.forward_args, s(&["--job", "/tmp/job5"]));

        // `NYX_WORKER_SANDBOX=1` enables sandbox; `"0"` keeps it disabled
        let p = super::parse_worker_args(&s(&["--job", "/tmp/job6"]), Some("1"));
        assert!(p.sandbox);
        let p = super::parse_worker_args(&s(&["--job", "/tmp/job6"]), Some("0"));
        assert!(!p.sandbox);

        // `--worker-loop` is preserved without a job_dir
        let p = super::parse_worker_args(&s(&["--worker-loop"]), None);
        assert!(!p.sandbox);
        assert!(p.job_dir.is_none());
        assert_eq!(p.forward_args, s(&["--worker-loop"]));
    }

    #[test]
    fn worker_sandbox_allowlist_builder_scopes_job_materials_gpu_and_slurm() {
        use super::{build_worker_sandbox_allowlist_with, SandboxAccess};
        use std::ffi::OsString;
        use std::path::{Path, PathBuf};

        let job_dir = Path::new("/scratch/nyx-job-42");
        let exe = Path::new("/opt/nyx/bin/nyx-worker");
        let mat_a = Path::new("/shared/custom_mats");
        let slurm_tmp = Path::new("/scratch/slurm_99");
        let nvidia0 = PathBuf::from("/dev/nvidia0");

        let joined_mats = std::env::join_paths([mat_a]).unwrap();
        let existing: std::collections::BTreeSet<PathBuf> = [
            job_dir.to_path_buf(),
            job_dir.join("tmp"),
            PathBuf::from("/usr"),
            PathBuf::from("/lib"),
            PathBuf::from("/etc"),
            mat_a.to_path_buf(),
            PathBuf::from("/opt/nyx/bin/materials"),
            PathBuf::from("/dev/dri"),
            nvidia0.clone(),
            slurm_tmp.to_path_buf(),
            slurm_tmp.join("tmp"),
        ]
        .into_iter()
        .collect();

        let rules = build_worker_sandbox_allowlist_with(
            job_dir,
            Some(exe),
            &|k| match k {
                "NYX_MATERIALS" => Some(joined_mats.clone()),
                "SLURM_TMPDIR" => Some(OsString::from(slurm_tmp)),
                "SLURM_JOB_ID" => Some(OsString::from("99")),
                _ => None,
            },
            std::slice::from_ref(&nvidia0),
            &|p| existing.contains(p),
        );

        let find = |p: &Path| rules.iter().find(|r| r.path == p);
        assert_eq!(find(job_dir).map(|r| (r.access, r.required)), Some((SandboxAccess::ReadWrite, true)));
        assert_eq!(find(&job_dir.join("tmp")).map(|r| r.access), Some(SandboxAccess::ReadWrite));
        assert_eq!(find(Path::new("/usr")).map(|r| r.access), Some(SandboxAccess::ReadOnly));
        assert_eq!(find(Path::new("/lib")).map(|r| r.access), Some(SandboxAccess::ReadOnly));
        assert_eq!(find(Path::new("/etc")).map(|r| r.access), Some(SandboxAccess::ReadOnly));
        assert!(find(Path::new("/lib64")).is_none(), "non-existent /lib64 must be omitted");
        assert_eq!(find(mat_a).map(|r| r.access), Some(SandboxAccess::ReadOnly));
        assert_eq!(find(Path::new("/opt/nyx/bin/materials")).map(|r| r.access), Some(SandboxAccess::ReadOnly));
        assert_eq!(find(Path::new("/dev/dri")).map(|r| r.access), Some(SandboxAccess::DeviceReadWrite));
        assert_eq!(find(&nvidia0).map(|r| r.access), Some(SandboxAccess::DeviceReadWrite));
        assert_eq!(find(slurm_tmp).map(|r| r.access), Some(SandboxAccess::ReadOnly));
        assert_eq!(find(&slurm_tmp.join("tmp")).map(|r| r.access), Some(SandboxAccess::ReadOnly));
    }

    #[test]
    fn worker_sandbox_applies_safely_in_subprocess() {
        if std::env::var("NYX_TEST_WORKER_SANDBOX_CHILD").as_deref() == Ok("1") {
            let dir = std::env::temp_dir().join(format!("nyx-sandbox-unit-{}", std::process::id()));
            std::fs::create_dir_all(dir.join("tmp")).unwrap();
            let res = super::apply_worker_sandbox(&dir);
            let _ = std::fs::remove_dir_all(&dir);
            res.expect("apply_worker_sandbox must succeed or degrade gracefully");
            return;
        }
        let exe = std::env::current_exe().unwrap();
        let out = std::process::Command::new(exe)
            .args(["--exact", "process::tests::worker_sandbox_applies_safely_in_subprocess", "--nocapture"])
            .env("NYX_TEST_WORKER_SANDBOX_CHILD", "1")
            .output()
            .unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    }
}
