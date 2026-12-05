// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The script worker program (productivity plan S4, ADR [89]): `nyx-script-worker subprocess`, started by `nyx-script` through monty-pool. It
//! holds the Monty interpreter and nothing of the engine: every `nyx.<command>(...)` a script makes is sent back to the process that started
//! it as a pause of the script, and that process answers with `Engine::call`. A script that allocates without bound or overflows the stack
//! ends this process, not the engine's.
//!
//! This is `monty-runtime`'s own worker mode (`subprocess.rs`, version 1.6.0, MIT, Copyright Pydantic Services Inc.) kept as a program of this
//! workspace so that building nyx builds its worker and nothing has to be installed beside it. It must be updated with the `monty-*` crates,
//! which are pinned to one version in `Cargo.toml`. The only change: the program has no command line besides the word `subprocess`.

use std::{io, panic, process::ExitCode, thread};

use monty_proto::{
    pb,
    worker::{
        fatal_error_event, protocol_violation, EventSink, HandleOutcome, SessionBudget, Worker,
    },
    write_frame, FrameError, FrameReader,
};
use monty_types::memory_limit_with_headroom;

/// Bounds the worker's memory and turns an allocation failure into an exit code the pool reports as `MemoryError`. Only a program may
/// install a global allocator, which is why this is a separate program and not a library.
#[global_allocator]
static ALLOC: monty_alloc::LimitedAllocator = monty_alloc::LimitedAllocator;

/// exit code for a protocol violation (the stream with the engine is out of step)
const EX_PROTOCOL: u8 = 76;

/// The interpreter recurses on deep source; a 16 MiB stack leaves room for the nesting limit of the sandbox.
const WORKER_STACK_SIZE: usize = 16 * 1024 * 1024;

fn main() -> ExitCode {
    if std::env::args().nth(1).as_deref() != Some("subprocess") {
        eprintln!("nyx-script-worker is started by nyx, not by hand: `nyx-script-worker subprocess` serves one engine over its standard input and output");
        return ExitCode::from(2);
    }
    thread::Builder::new()
        .name("nyx-script-worker".to_owned())
        .stack_size(WORKER_STACK_SIZE)
        .spawn(serve)
        .expect("failed to spawn the worker thread")
        .join()
        .unwrap_or(ExitCode::from(101))
}

fn serve() -> ExitCode {
    install_panic_hook();
    let mut reader = FrameReader::new(io::stdin().lock());
    let mut worker = Worker::default();
    let mut sink = StdoutSink;
    // the memory baseline is taken on the pristine worker: a session's first request is decoded before its ceiling is armed
    apply_budget(worker.session_budget());
    if let Err(err) = containment::apply() {
        fatal(
            &worker,
            &mut sink,
            &format!("worker OS containment failed: {err}"),
        );
        return ExitCode::from(5);
    }

    loop {
        match reader.read::<pb::ClientRequest>() {
            Ok(Some(request)) => {
                let outcome = worker.handle(request, &mut sink);
                apply_budget(worker.session_budget());
                match outcome {
                    Ok(HandleOutcome::Continue) => {}
                    Ok(HandleOutcome::Shutdown) => return ExitCode::SUCCESS,
                    // the worker sent a fatal event (version skew) and cannot go on
                    Ok(HandleOutcome::Fatal) => return ExitCode::from(4),
                    // an oversize event was refused before any byte was written, so the stream is in step and the engine gets a last message
                    Err(FrameError::FrameTooLarge { len, max }) => {
                        fatal(
                            &worker,
                            &mut sink,
                            &format!(
                                "response frame of {len} bytes exceeds maximum of {max} bytes"
                            ),
                        );
                        return ExitCode::from(EX_PROTOCOL);
                    }
                    // writing failed: the engine is gone
                    Err(_) => return ExitCode::from(3),
                }
            }
            // the engine closed our input
            Ok(None) => return ExitCode::SUCCESS,
            // the frame arrived whole but its payload did not decode: answer with an error that ends the turn and go on
            Err(FrameError::Decode(err)) => {
                if sink
                    .send(&protocol_violation(&format!("malformed request: {err}")))
                    .is_err()
                {
                    return ExitCode::from(3);
                }
            }
            // the stream is out of step: nothing can be recovered
            Err(err) => {
                fatal(
                    &worker,
                    &mut sink,
                    &format!("malformed request frame: {err}"),
                );
                return ExitCode::from(EX_PROTOCOL);
            }
        }
    }
}

fn apply_budget(budget: SessionBudget) {
    let hard_memory_limit = memory_limit_with_headroom(budget.max_memory, budget.type_check);
    monty_alloc::set_hard_limit(hard_memory_limit)
        .expect("the allocator of this program must be monty-alloc's");
}

struct StdoutSink;

impl EventSink for StdoutSink {
    fn send(&mut self, event: &pb::WorkerEvent) -> Result<(), FrameError> {
        write_frame(&mut io::stdout(), event)
    }

    fn session_opened(&mut self, budget: SessionBudget) {
        apply_budget(budget);
    }
}

fn fatal(worker: &Worker, sink: &mut impl EventSink, message: &str) {
    eprintln!("nyx-script-worker fatal error: {message}");
    let _ = sink.send(&worker.fatal_event(message));
}

/// A panic is reported to the engine as a fatal event first (the engine then knows it was a crash and says so), then handled as usual.
fn install_panic_hook() {
    let default_hook = panic::take_hook();
    panic::set_hook(Box::new(move |info| {
        let _ = write_frame(
            &mut io::stdout(),
            &fatal_error_event(&format!("worker panicked: {info}")),
        );
        default_hook(info);
    }));
}

mod containment {
    #[cfg(windows)]
    pub(super) fn apply() -> Result<(), String> {
        const PROCESS_DYNAMIC_CODE_POLICY: i32 = 2;
        const PROCESS_CHILD_PROCESS_POLICY: i32 = 13;
        const ERROR_NOT_SUPPORTED: i32 = 50;
        const ERROR_INVALID_PARAMETER: i32 = 87;

        #[repr(C)]
        struct PolicyFlags {
            flags: u32,
        }

        #[link(name = "kernel32")]
        extern "system" {
            fn SetProcessMitigationPolicy(
                mitigation_policy: i32,
                buffer: *const PolicyFlags,
                length: usize,
            ) -> i32;
        }

        let set_policy = |policy: i32, flags: u32, label: &str| -> Result<(), String> {
            let buf = PolicyFlags { flags };
            // SAFETY: `buf` is a 4-byte `#[repr(C)]` mitigation policy struct matching Win32 `PROCESS_MITIGATION_*_POLICY` and outlives the call.
            let ok = unsafe {
                SetProcessMitigationPolicy(policy, &buf, std::mem::size_of::<PolicyFlags>())
            };
            if ok != 0 {
                return Ok(());
            }
            let err = std::io::Error::last_os_error();
            if matches!(
                err.raw_os_error(),
                Some(ERROR_NOT_SUPPORTED | ERROR_INVALID_PARAMETER)
            ) {
                return Ok(());
            }
            Err(format!("{label}: {err}"))
        };

        // ProhibitDynamicCode = 1 (bit 0), AllowThreadOptOut = 0 (bit 1), AllowRemoteDowngrade = 0 (bit 2).
        set_policy(PROCESS_DYNAMIC_CODE_POLICY, 1, "ProcessDynamicCodePolicy")?;
        // NoChildProcessCreation = 1 (bit 0).
        set_policy(PROCESS_CHILD_PROCESS_POLICY, 1, "ProcessChildProcessPolicy")?;
        Ok(())
    }

    #[cfg(any(target_os = "linux", test))]
    pub(super) mod linux_bpf {
        #[repr(C)]
        #[derive(Clone, Copy, Debug, PartialEq, Eq)]
        pub(crate) struct SockFilter {
            pub code: u16,
            pub jt: u8,
            pub jf: u8,
            pub k: u32,
        }

        #[cfg(target_os = "linux")]
        #[repr(C)]
        pub(crate) struct SockFprog {
            pub len: u16,
            pub filter: *const SockFilter,
        }

        const BPF_LD: u16 = 0x00;
        const BPF_W: u16 = 0x00;
        const BPF_ABS: u16 = 0x20;
        const BPF_JMP: u16 = 0x05;
        const BPF_JEQ: u16 = 0x10;
        const BPF_JGE: u16 = 0x30;
        const BPF_K: u16 = 0x00;
        const BPF_RET: u16 = 0x06;

        pub(crate) const SECCOMP_RET_KILL_PROCESS: u32 = 0x8000_0000;
        pub(crate) const SECCOMP_RET_ERRNO_EPERM: u32 = 0x0005_0001;
        pub(crate) const SECCOMP_RET_ALLOW: u32 = 0x7fff_0000;

        pub(crate) const AUDIT_ARCH_X86_64: u32 = 0xC000_003E;
        pub(crate) const AUDIT_ARCH_AARCH64: u32 = 0xC000_00B7;

        const X32_SYSCALL_BIT: u32 = 0x4000_0000;
        const F_GETFD: u32 = 1;
        const F_SETFD: u32 = 2;
        const F_GETFL: u32 = 3;

        #[derive(Clone, Copy, Debug, PartialEq, Eq)]
        #[allow(dead_code)] // Only one arch variant is constructed per Linux target; both are tested.
        pub(crate) enum LinuxArch {
            X86_64,
            Aarch64,
        }

        impl LinuxArch {
            #[cfg(target_os = "linux")]
            pub(crate) fn current() -> Option<Self> {
                #[cfg(target_arch = "x86_64")]
                {
                    Some(Self::X86_64)
                }
                #[cfg(target_arch = "aarch64")]
                {
                    Some(Self::Aarch64)
                }
                #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
                {
                    None
                }
            }

            pub(crate) const fn audit_arch(self) -> u32 {
                match self {
                    Self::X86_64 => AUDIT_ARCH_X86_64,
                    Self::Aarch64 => AUDIT_ARCH_AARCH64,
                }
            }

            pub(crate) const fn sys_fcntl(self) -> u32 {
                match self {
                    Self::X86_64 => 72,
                    Self::Aarch64 => 25,
                }
            }

            pub(crate) const fn allow_syscalls(self) -> &'static [u32] {
                match self {
                    Self::X86_64 => &[
                        0,   // read
                        1,   // write
                        3,   // close
                        5,   // fstat
                        8,   // lseek
                        9,   // mmap
                        10,  // mprotect
                        11,  // munmap
                        12,  // brk
                        13,  // rt_sigaction
                        14,  // rt_sigprocmask
                        15,  // rt_sigreturn
                        24,  // sched_yield
                        25,  // mremap
                        39,  // getpid
                        60,  // exit
                        96,  // gettimeofday
                        131, // sigaltstack
                        186, // gettid
                        202, // futex
                        219, // restart_syscall
                        228, // clock_gettime
                        231, // exit_group
                        234, // tgkill
                        262, // newfstatat
                        318, // getrandom
                        324, // membarrier
                        332, // statx
                        334, // rseq
                        449, // futex_waitv
                    ],
                    Self::Aarch64 => &[
                        57,  // close
                        62,  // lseek
                        63,  // read
                        64,  // write
                        79,  // newfstatat
                        80,  // fstat
                        93,  // exit
                        94,  // exit_group
                        98,  // futex
                        113, // clock_gettime
                        124, // sched_yield
                        128, // restart_syscall
                        131, // tgkill
                        132, // sigaltstack
                        134, // rt_sigaction
                        135, // rt_sigprocmask
                        139, // rt_sigreturn
                        169, // gettimeofday
                        172, // getpid
                        178, // gettid
                        214, // brk
                        215, // munmap
                        216, // mremap
                        222, // mmap
                        226, // mprotect
                        278, // getrandom
                        283, // membarrier
                        291, // statx
                        293, // rseq
                        449, // futex_waitv
                    ],
                }
            }

            pub(crate) const fn kill_syscalls(self) -> &'static [u32] {
                match self {
                    Self::X86_64 => &[
                        41,  // socket
                        42,  // connect
                        43,  // accept
                        44,  // sendto
                        45,  // recvfrom
                        49,  // bind
                        50,  // listen
                        53,  // socketpair
                        56,  // clone
                        57,  // fork
                        58,  // vfork
                        59,  // execve
                        101, // ptrace
                        105, // setuid
                        106, // setgid
                        155, // pivot_root
                        161, // chroot
                        165, // mount
                        166, // umount2
                        175, // init_module
                        246, // kexec_load
                        288, // accept4
                        310, // process_vm_readv
                        311, // process_vm_writev
                        313, // finit_module
                        321, // bpf
                        322, // execveat
                        323, // userfaultfd
                        435, // clone3
                    ],
                    Self::Aarch64 => &[
                        39,  // umount2
                        40,  // mount
                        41,  // pivot_root
                        51,  // chroot
                        104, // kexec_load
                        105, // init_module
                        117, // ptrace
                        144, // setgid
                        146, // setuid
                        198, // socket
                        199, // socketpair
                        200, // bind
                        201, // listen
                        202, // accept
                        203, // connect
                        206, // sendto
                        207, // recvfrom
                        220, // clone
                        221, // execve
                        242, // accept4
                        270, // process_vm_readv
                        271, // process_vm_writev
                        273, // finit_module
                        280, // bpf
                        281, // execveat
                        282, // userfaultfd
                        435, // clone3
                    ],
                }
            }
        }

        const fn bpf_stmt(code: u16, k: u32) -> SockFilter {
            SockFilter {
                code,
                jt: 0,
                jf: 0,
                k,
            }
        }

        const fn bpf_jump(code: u16, k: u32, jt: u8, jf: u8) -> SockFilter {
            SockFilter { code, jt, jf, k }
        }

        pub(crate) fn build_filter(arch: LinuxArch) -> Vec<SockFilter> {
            let mut insns = Vec::with_capacity(140);
            // 1. Validate architecture (`seccomp_data.arch` at byte offset 4).
            insns.push(bpf_stmt(BPF_LD | BPF_W | BPF_ABS, 4));
            insns.push(bpf_jump(BPF_JMP | BPF_JEQ | BPF_K, arch.audit_arch(), 1, 0));
            insns.push(bpf_stmt(BPF_RET | BPF_K, SECCOMP_RET_KILL_PROCESS));

            // 2. Load syscall number (`seccomp_data.nr` at byte offset 0) and kill x32 / negative ABI values.
            insns.push(bpf_stmt(BPF_LD | BPF_W | BPF_ABS, 0));
            insns.push(bpf_jump(BPF_JMP | BPF_JGE | BPF_K, X32_SYSCALL_BIT, 0, 1));
            insns.push(bpf_stmt(BPF_RET | BPF_K, SECCOMP_RET_KILL_PROCESS));

            // 3. Immediately kill process on high-risk exec/network/process/tracing/privilege syscalls.
            for &nr in arch.kill_syscalls() {
                insns.push(bpf_jump(BPF_JMP | BPF_JEQ | BPF_K, nr, 0, 1));
                insns.push(bpf_stmt(BPF_RET | BPF_K, SECCOMP_RET_KILL_PROCESS));
            }

            // 4. Allow syscalls needed by Monty and monty-alloc over stdio.
            for &nr in arch.allow_syscalls() {
                insns.push(bpf_jump(BPF_JMP | BPF_JEQ | BPF_K, nr, 0, 1));
                insns.push(bpf_stmt(BPF_RET | BPF_K, SECCOMP_RET_ALLOW));
            }

            // 5. Permit `fcntl` only for safe descriptor/status flag inspection (`F_GETFD`, `F_SETFD`, `F_GETFL`).
            insns.push(bpf_jump(BPF_JMP | BPF_JEQ | BPF_K, arch.sys_fcntl(), 0, 7));
            // `seccomp_data.args[1]` sits at byte offset 24 (little-endian low 32 at 24, high 32 at 28).
            insns.push(bpf_stmt(BPF_LD | BPF_W | BPF_ABS, 28));
            insns.push(bpf_jump(BPF_JMP | BPF_JEQ | BPF_K, 0, 0, 5));
            insns.push(bpf_stmt(BPF_LD | BPF_W | BPF_ABS, 24));
            insns.push(bpf_jump(BPF_JMP | BPF_JEQ | BPF_K, F_GETFD, 2, 0));
            insns.push(bpf_jump(BPF_JMP | BPF_JEQ | BPF_K, F_SETFD, 1, 0));
            insns.push(bpf_jump(BPF_JMP | BPF_JEQ | BPF_K, F_GETFL, 0, 1));
            insns.push(bpf_stmt(BPF_RET | BPF_K, SECCOMP_RET_ALLOW));

            // 6. Default deny with EPERM.
            insns.push(bpf_stmt(BPF_RET | BPF_K, SECCOMP_RET_ERRNO_EPERM));
            insns
        }
    }

    #[cfg(target_os = "linux")]
    pub(super) fn apply() -> Result<(), String> {
        use linux_bpf::{build_filter, LinuxArch, SockFprog};

        const PR_SET_SECCOMP: i32 = 22;
        const PR_SET_NO_NEW_PRIVS: i32 = 38;
        const SECCOMP_MODE_FILTER: usize = 2;

        const RLIMIT_FSIZE: i32 = 1;
        const RLIMIT_CORE: i32 = 4;
        const RLIMIT_NOFILE: i32 = 7;

        const SYS_LANDLOCK_CREATE_RULESET: isize = 444;
        const SYS_LANDLOCK_RESTRICT_SELF: isize = 446;
        const LANDLOCK_CREATE_RULESET_VERSION: usize = 1;
        const LANDLOCK_ACCESS_FS_ABI1_ALL: u64 = (1u64 << 13) - 1;
        const LANDLOCK_ACCESS_FS_REFER: u64 = 1u64 << 13;
        const LANDLOCK_ACCESS_FS_TRUNCATE: u64 = 1u64 << 14;

        const ENOSYS: i32 = 38;
        const EOPNOTSUPP: i32 = 95;

        #[repr(C)]
        struct Rlimit {
            rlim_cur: u64,
            rlim_max: u64,
        }

        #[repr(C)]
        struct LandlockRulesetAttr {
            handled_access_fs: u64,
        }

        extern "C" {
            fn prctl(option: i32, ...) -> i32;
            fn getrlimit(resource: i32, rlim: *mut Rlimit) -> i32;
            fn setrlimit(resource: i32, rlim: *const Rlimit) -> i32;
            fn syscall(number: isize, ...) -> isize;
            fn close(fd: i32) -> i32;
        }

        // 1. Disallow privilege escalation before Landlock and seccomp.
        // SAFETY: `prctl(PR_SET_NO_NEW_PRIVS, 1, 0, 0, 0)` takes scalar arguments only.
        if unsafe { prctl(PR_SET_NO_NEW_PRIVS, 1usize, 0usize, 0usize, 0usize) } != 0 {
            return Err(format!(
                "prctl(PR_SET_NO_NEW_PRIVS) failed: {}",
                std::io::Error::last_os_error()
            ));
        }

        // 2. Clamp file/core/descriptor limits softly without touching RLIMIT_NPROC.
        for (resource, target, label) in [
            (RLIMIT_CORE, 0u64, "RLIMIT_CORE"),
            (RLIMIT_FSIZE, 0u64, "RLIMIT_FSIZE"),
            (RLIMIT_NOFILE, 16u64, "RLIMIT_NOFILE"),
        ] {
            let mut cur = Rlimit {
                rlim_cur: 0,
                rlim_max: 0,
            };
            // SAFETY: `cur` is valid writable storage for `struct rlimit`.
            if unsafe { getrlimit(resource, &mut cur) } != 0 {
                return Err(format!(
                    "getrlimit({label}) failed: {}",
                    std::io::Error::last_os_error()
                ));
            }
            let new_max = cur.rlim_max.min(target);
            let new_cur = cur.rlim_cur.min(new_max);
            let desired = Rlimit {
                rlim_cur: new_cur,
                rlim_max: new_max,
            };
            // SAFETY: `desired` is valid initialized storage for `struct rlimit`.
            if unsafe { setrlimit(resource, &desired) } != 0 {
                return Err(format!(
                    "setrlimit({label}) failed: {}",
                    std::io::Error::last_os_error()
                ));
            }
        }

        // 3. Enforce an empty Landlock ABI v1+ ruleset (no filesystem access).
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
            if !matches!(err.raw_os_error(), Some(ENOSYS | EOPNOTSUPP)) {
                return Err(format!("landlock ABI probe failed: {err}"));
            }
        } else if abi >= 1 {
            let mut handled = LANDLOCK_ACCESS_FS_ABI1_ALL;
            if abi >= 2 {
                handled |= LANDLOCK_ACCESS_FS_REFER;
            }
            if abi >= 3 {
                handled |= LANDLOCK_ACCESS_FS_TRUNCATE;
            }
            let attr = LandlockRulesetAttr {
                handled_access_fs: handled,
            };
            // SAFETY: `attr` is initialized `LandlockRulesetAttr` with exact matching byte size.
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
                if !matches!(err.raw_os_error(), Some(ENOSYS | EOPNOTSUPP)) {
                    return Err(format!("landlock_create_ruleset failed: {err}"));
                }
            } else {
                let fd = ruleset_fd as i32;
                // SAFETY: `fd` is an open Landlock ruleset descriptor owned by this scope.
                let rc = unsafe { syscall(SYS_LANDLOCK_RESTRICT_SELF, ruleset_fd, 0usize) };
                let restrict_err = if rc < 0 {
                    Some(std::io::Error::last_os_error())
                } else {
                    None
                };
                // SAFETY: closes `fd` unconditionally before inspecting error.
                unsafe {
                    let _ = close(fd);
                }
                if let Some(err) = restrict_err {
                    return Err(format!("landlock_restrict_self failed: {err}"));
                }
            }
        }

        // 4. Install strict seccomp-bpf filter on supported Linux architectures.
        if let Some(arch) = LinuxArch::current() {
            let filter = build_filter(arch);
            let prog = SockFprog {
                len: u16::try_from(filter.len())
                    .map_err(|_| "seccomp filter exceeds u16 length".to_string())?,
                filter: filter.as_ptr(),
            };
            // SAFETY: `prog` points to `filter` which stays pinned and immutable across `prctl`.
            let rc = unsafe {
                prctl(
                    PR_SET_SECCOMP,
                    SECCOMP_MODE_FILTER,
                    (&prog as *const SockFprog) as usize,
                    0usize,
                    0usize,
                )
            };
            if rc != 0 {
                return Err(format!(
                    "prctl(PR_SET_SECCOMP) failed: {}",
                    std::io::Error::last_os_error()
                ));
            }
        }
        Ok(())
    }

    #[cfg(not(any(target_os = "linux", windows)))]
    pub(super) fn apply() -> Result<(), String> {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::containment::linux_bpf::{
        build_filter, LinuxArch, SockFilter, AUDIT_ARCH_AARCH64, AUDIT_ARCH_X86_64,
        SECCOMP_RET_ALLOW, SECCOMP_RET_ERRNO_EPERM, SECCOMP_RET_KILL_PROCESS,
    };
    use std::collections::BTreeSet;

    fn eval_bpf(insns: &[SockFilter], arch: u32, nr: u32, arg1: u64) -> u32 {
        let mut acc: u32 = 0;
        let mut pc: usize = 0;
        while pc < insns.len() {
            let f = insns[pc];
            match f.code {
                0x20 => {
                    acc = match f.k {
                        0 => nr,
                        4 => arch,
                        24 => arg1 as u32,
                        28 => (arg1 >> 32) as u32,
                        other => panic!("unexpected seccomp_data offset {other}"),
                    };
                    pc += 1;
                }
                0x15 => {
                    let jump = if acc == f.k { f.jt } else { f.jf } as usize;
                    pc += 1 + jump;
                }
                0x35 => {
                    let jump = if acc >= f.k { f.jt } else { f.jf } as usize;
                    pc += 1 + jump;
                }
                0x06 => return f.k,
                other => panic!("unexpected bpf opcode {other:#x}"),
            }
        }
        panic!("BPF program fell off end without RET");
    }

    #[test]
    fn linux_seccomp_bpf_enforces_allow_kill_and_default_eperm() {
        for (arch, audit, read_nr, execve_nr, socket_nr, openat_nr) in [
            (
                LinuxArch::X86_64,
                AUDIT_ARCH_X86_64,
                0u32,
                59u32,
                41u32,
                257u32,
            ),
            (
                LinuxArch::Aarch64,
                AUDIT_ARCH_AARCH64,
                63u32,
                221u32,
                198u32,
                56u32,
            ),
        ] {
            let allow_set: BTreeSet<u32> = arch.allow_syscalls().iter().copied().collect();
            let kill_set: BTreeSet<u32> = arch.kill_syscalls().iter().copied().collect();
            assert_eq!(
                allow_set.len(),
                arch.allow_syscalls().len(),
                "duplicate allow syscall"
            );
            assert_eq!(
                kill_set.len(),
                arch.kill_syscalls().len(),
                "duplicate kill syscall"
            );
            assert!(
                allow_set.is_disjoint(&kill_set),
                "allow and kill sets overlap"
            );
            assert!(
                !allow_set.contains(&arch.sys_fcntl()) && !kill_set.contains(&arch.sys_fcntl())
            );

            let insns = build_filter(arch);
            assert!(insns.len() < 4096);

            for &nr in arch.allow_syscalls() {
                assert_eq!(
                    eval_bpf(&insns, audit, nr, 0),
                    SECCOMP_RET_ALLOW,
                    "allow nr={nr}"
                );
            }
            for &nr in arch.kill_syscalls() {
                assert_eq!(
                    eval_bpf(&insns, audit, nr, 0),
                    SECCOMP_RET_KILL_PROCESS,
                    "kill nr={nr}"
                );
            }
            assert_eq!(eval_bpf(&insns, audit, read_nr, 0), SECCOMP_RET_ALLOW);
            assert_eq!(
                eval_bpf(&insns, audit, execve_nr, 0),
                SECCOMP_RET_KILL_PROCESS
            );
            assert_eq!(
                eval_bpf(&insns, audit, socket_nr, 0),
                SECCOMP_RET_KILL_PROCESS
            );
            assert_eq!(
                eval_bpf(&insns, audit, openat_nr, 0),
                SECCOMP_RET_ERRNO_EPERM
            );
            assert_eq!(
                eval_bpf(&insns, audit, arch.sys_fcntl(), 1),
                SECCOMP_RET_ALLOW
            );
            assert_eq!(
                eval_bpf(&insns, audit, arch.sys_fcntl(), 2),
                SECCOMP_RET_ALLOW
            );
            assert_eq!(
                eval_bpf(&insns, audit, arch.sys_fcntl(), 3),
                SECCOMP_RET_ALLOW
            );
            assert_eq!(
                eval_bpf(&insns, audit, arch.sys_fcntl(), 0),
                SECCOMP_RET_ERRNO_EPERM
            );
            assert_eq!(
                eval_bpf(&insns, audit, arch.sys_fcntl(), (1u64 << 32) | 1),
                SECCOMP_RET_ERRNO_EPERM
            );
            // Wrong architecture & x32 compat syscall ABI must kill process
            assert_eq!(
                eval_bpf(&insns, audit ^ 1, read_nr, 0),
                SECCOMP_RET_KILL_PROCESS
            );
            assert_eq!(
                eval_bpf(&insns, audit, 0x4000_0000 | execve_nr, 0),
                SECCOMP_RET_KILL_PROCESS
            );
        }
    }

    #[cfg(windows)]
    #[test]
    fn windows_subprocess_initializes_with_default_on_containment() {
        // Test in a dedicated child `nyx-script-worker` process? Actually `apply()` in this unit test binary only affects this test binary.
        // Instead, invoke `apply()` in a subprocess or verify via `nyx-script` integration tests; here verify `apply()` directly on a child test.
        if std::env::var_os("NYX_TEST_SCRIPT_WORKER_CONTAINMENT_CHILD").is_some() {
            super::containment::apply()
                .expect("Windows process mitigation policy must succeed or degrade gracefully");
            return;
        }
        let exe = std::env::current_exe().unwrap();
        let out = std::process::Command::new(exe)
            .args([
                "--exact",
                "tests::windows_subprocess_initializes_with_default_on_containment",
                "--nocapture",
            ])
            .env("NYX_TEST_SCRIPT_WORKER_CONTAINMENT_CHILD", "1")
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
}
