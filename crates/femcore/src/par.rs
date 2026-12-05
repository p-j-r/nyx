// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The one shared pool of worker threads used by every parallel loop of the solvers.
//!
//! Before, each parallel kernel (sparse matrix-vector product, orthogonalisation, assembly, ...) started its own
//! operating-system threads with `std::thread::scope` and let them die again; starting 20 threads costs about
//! 0.5 ms, as much as a whole matrix-vector product of a medium problem, and a multigrid cycle does dozens of them.
//! Now all kernels run on a rayon pool that is created once and kept (fork-join of 20 tasks: ~12 microseconds).
//!
//! The number of threads is the number of logical processors (at most 32) unless the environment variable
//! `NYX_THREADS` says otherwise, for example `NYX_THREADS=4` to leave cores to other programs or
//! `NYX_THREADS=1` for a fully serial run. It is read once, when the first parallel kernel runs.
//!
//! Work is always split into the same pieces for a given thread count and the pieces are combined in a fixed
//! order, so a run gives the same numbers every time (different thread counts can differ in the last bits of sums).

use std::sync::OnceLock;

/// Largest number of threads ever used.
const MAX_THREADS: usize = 32;

/// Parses a cgroup v2 `cpu.max` file (`"<quota> <period>"`), returning `None` when unlimited (`"max"`).
pub(crate) fn parse_cgroup_v2_cpu_max(content: &str) -> Option<usize> {
    let mut parts = content.split_whitespace();
    let quota_str = parts.next()?;
    let period_str = parts.next()?;
    if quota_str == "max" {
        return None;
    }
    let quota = quota_str.parse::<u64>().ok()?;
    let period = period_str.parse::<u64>().ok()?;
    if period == 0 {
        return None;
    }
    let cpus = (quota / period).max(1);
    Some(usize::try_from(cpus).unwrap_or(usize::MAX))
}

/// Parses cgroup v1 `cpu.cfs_quota_us` and `cpu.cfs_period_us`, returning `None` when unlimited (`<= 0`).
pub(crate) fn parse_cgroup_v1_cfs(quota_str: &str, period_str: &str) -> Option<usize> {
    let quota = quota_str.trim().parse::<i64>().ok()?;
    let period = period_str.trim().parse::<i64>().ok()?;
    if quota <= 0 || period <= 0 {
        return None;
    }
    let cpus = ((quota as u64) / (period as u64)).max(1);
    Some(usize::try_from(cpus).unwrap_or(usize::MAX))
}

/// Parses Slurm (`SLURM_CPUS_PER_TASK`) and PBS (`PBS_NCPUS`), taking the minimum valid positive limit.
pub(crate) fn parse_scheduler_cpus(slurm: Option<&str>, pbs: Option<&str>) -> Option<usize> {
    let parse_pos = |s: Option<&str>| {
        s.and_then(|v| v.trim().parse::<usize>().ok())
            .filter(|&n| n >= 1)
    };
    match (parse_pos(slurm), parse_pos(pbs)) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (Some(a), None) | (None, Some(a)) => Some(a),
        (None, None) => None,
    }
}

/// Pure thread-clamping logic shared by [`effective_threads`] and unit tests.
pub(crate) fn resolve_effective_threads(
    nyx_threads: Option<&str>,
    available: usize,
    affinity_count: Option<usize>,
    cgroup_v2: Option<&str>,
    cgroup_v1: Option<(&str, &str)>,
    slurm_cpus: Option<&str>,
    pbs_ncpus: Option<&str>,
) -> usize {
    let env_n = nyx_threads
        .and_then(|v| v.trim().parse::<usize>().ok())
        .filter(|&n| n >= 1);
    let mut cap = env_n
        .unwrap_or_else(|| available.max(1))
        .clamp(1, MAX_THREADS);
    if let Some(n) = affinity_count.filter(|&n| n >= 1) {
        cap = cap.min(n);
    }
    if let Some(n) = cgroup_v2.and_then(parse_cgroup_v2_cpu_max) {
        cap = cap.min(n);
    }
    if let Some((q, p)) = cgroup_v1 {
        if let Some(n) = parse_cgroup_v1_cfs(q, p) {
            cap = cap.min(n);
        }
    }
    if let Some(n) = parse_scheduler_cpus(slurm_cpus, pbs_ncpus) {
        cap = cap.min(n);
    }
    cap.max(1)
}

#[cfg(target_os = "linux")]
fn linux_sched_affinity_count() -> Option<usize> {
    extern "C" {
        fn sched_getaffinity(pid: i32, cpusetsize: usize, mask: *mut usize) -> i32;
    }
    let mut words = vec![0usize; 16];
    loop {
        let bytes = words.len() * std::mem::size_of::<usize>();
        let rc = unsafe { sched_getaffinity(0, bytes, words.as_mut_ptr()) };
        if rc == 0 {
            let count: usize = words.iter().map(|w| w.count_ones() as usize).sum();
            return (count >= 1).then_some(count);
        }
        let err = std::io::Error::last_os_error().raw_os_error();
        if err == Some(22) && words.len() < 4096 {
            words.resize(words.len() * 2, 0);
            continue;
        }
        return None;
    }
}

#[cfg(target_os = "linux")]
fn read_linux_cgroup_limits() -> (Option<usize>, Option<usize>) {
    let mut v2_min: Option<usize> = std::fs::read_to_string("/sys/fs/cgroup/cpu.max")
        .ok()
        .as_deref()
        .and_then(parse_cgroup_v2_cpu_max);
    if let Ok(cg) = std::fs::read_to_string("/proc/self/cgroup") {
        for line in cg.lines() {
            if let Some(rel) = line.strip_prefix("0::") {
                let rel = rel.trim().trim_start_matches('/');
                if !rel.is_empty() {
                    let path = format!("/sys/fs/cgroup/{rel}/cpu.max");
                    if let Some(n) = std::fs::read_to_string(path)
                        .ok()
                        .as_deref()
                        .and_then(parse_cgroup_v2_cpu_max)
                    {
                        v2_min = Some(v2_min.map_or(n, |cur| cur.min(n)));
                    }
                }
            }
        }
    }

    let mut v1_min: Option<usize> = None;
    for dir in ["/sys/fs/cgroup/cpu", "/sys/fs/cgroup/cpu,cpuacct"] {
        if let (Ok(q), Ok(p)) = (
            std::fs::read_to_string(format!("{dir}/cpu.cfs_quota_us")),
            std::fs::read_to_string(format!("{dir}/cpu.cfs_period_us")),
        ) {
            if let Some(n) = parse_cgroup_v1_cfs(&q, &p) {
                v1_min = Some(v1_min.map_or(n, |cur| cur.min(n)));
            }
        }
    }
    (v2_min, v1_min)
}

/// Effective worker thread count clamped to active CPU affinity, Linux cgroups (v2/v1),
/// scheduler allocations (`SLURM_CPUS_PER_TASK` / `PBS_NCPUS`), and [`MAX_THREADS`] (`>= 1`).
pub fn effective_threads() -> usize {
    let nyx = std::env::var("NYX_THREADS").ok();
    let avail = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1);
    let slurm = std::env::var("SLURM_CPUS_PER_TASK").ok();
    let pbs = std::env::var("PBS_NCPUS").ok();

    let cap = resolve_effective_threads(
        nyx.as_deref(),
        avail,
        None,
        None,
        None,
        slurm.as_deref(),
        pbs.as_deref(),
    );

    #[cfg(target_os = "linux")]
    let cap = {
        let mut cap = cap;
        if let Some(aff) = linux_sched_affinity_count() {
            cap = cap.min(aff);
        }
        let (v2, v1) = read_linux_cgroup_limits();
        if let Some(n) = v2 {
            cap = cap.min(n);
        }
        if let Some(n) = v1 {
            cap = cap.min(n);
        }
        cap
    };

    cap.max(1)
}

/// Number of worker threads of the shared pool (and the number of pieces large loops are split into).
pub fn threads() -> usize {
    static N: OnceLock<usize> = OnceLock::new();
    *N.get_or_init(|| {
        let n = effective_threads();
        // the global pool can only be built once; if something else built it first, rayon's own size applies
        let _ = rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .stack_size(16 * 1024 * 1024)
            .thread_name(|i| format!("nyx-pool-{i}"))
            .build_global();
        n
    })
}

/// `threads()` capped at `cap` (some kernels stop scaling earlier).
pub fn threads_up_to(cap: usize) -> usize {
    threads().min(cap).max(1)
}

/// Threads used for sparse factorisations (supernodal Cholesky/LU of faer). They scale only to about 8 threads and
/// get slower again beyond: measured on a 6 P-core + 8 E-core (20 logical) processor, 160,000-unknown complex LU of a
/// 25-point 2D stencil: 1 thread 200 s, 4: 65 s, 6: 46 s, 8: 38 s, 12: 47 s, 20: 54 s; 3D Cholesky of 125,000 unknowns:
/// 9.6 s, 3.4 s, 2.8 s, 3.1 s, 3.7 s, 5.3 s. So factorisations run on their own smaller pool; `NYX_FACTOR_THREADS=N`
/// overrides the default of `min(threads, 8)`.
pub fn factor_threads() -> usize {
    static N: OnceLock<usize> = OnceLock::new();
    *N.get_or_init(|| {
        std::env::var("NYX_FACTOR_THREADS")
            .ok()
            .and_then(|v| v.trim().parse::<usize>().ok())
            .filter(|&n| n >= 1)
            .unwrap_or(8)
            .min(threads())
    })
}

/// Runs `f` (a sparse factorisation) on the factorisation pool: faer takes the number of threads of the pool it is called in.
pub fn on_factor_pool<R: Send>(f: impl FnOnce() -> R + Send) -> R {
    static POOL: OnceLock<Option<rayon::ThreadPool>> = OnceLock::new();
    let n = factor_threads();
    if n >= threads() {
        return f();
    }
    match POOL.get_or_init(|| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .stack_size(16 * 1024 * 1024)
            .thread_name(|i| format!("nyx-factor-{i}"))
            .build()
            .ok()
    }) {
        Some(pool) => pool.install(f),
        None => f(),
    }
}

/// Chunk length used by default.
pub const CHUNK: usize = 512;

///
/// `f` must only touch its own chunk. With `nthreads == 1`, or fewer than two chunks, everything
/// runs on the calling thread with the same chunking.
pub fn fold_chunks_mut<T: Send, F>(data: &mut [T], chunk: usize, nthreads: usize, f: F) -> f64
where
    F: Fn(usize, &mut [T]) -> f64 + Sync,
{
    let chunk = chunk.max(1);
    let n = data.len();
    let nchunks = n.div_ceil(chunk);
    let mut partial = vec![0.0f64; nchunks];
    if nthreads > 1 && nchunks >= 2 && threads() > 1 {
        use rayon::prelude::*;
        let _ = threads();
        let f = &f;
        data.par_chunks_mut(chunk)
            .zip(partial.par_iter_mut())
            .enumerate()
            .for_each(|(ci, (d, p))| *p = f(ci * chunk, d));
    } else {
        for (ci, (d, p)) in data.chunks_mut(chunk).zip(partial.iter_mut()).enumerate() {
            *p = f(ci * chunk, d);
        }
    }
    partial.iter().sum()
}

/// Sum of `f(i)` over `0..n`, evaluated in fixed chunks and combined in chunk order.
pub fn sum_range<F>(n: usize, chunk: usize, nthreads: usize, f: F) -> f64
where
    F: Fn(usize) -> f64 + Sync,
{
    let chunk = chunk.max(1);
    if n == 0 {
        return 0.0;
    }
    let nchunks = n.div_ceil(chunk);
    let eval_chunk = |ci: usize| {
        let start = ci * chunk;
        let end = (start + chunk).min(n);
        let mut s = 0.0;
        for i in start..end {
            s += f(i);
        }
        s
    };
    let partial: Vec<f64> = if nthreads > 1 && nchunks >= 2 && threads() > 1 {
        use rayon::prelude::*;
        let _ = threads();
        (0..nchunks).into_par_iter().map(eval_chunk).collect()
    } else {
        (0..nchunks).map(eval_chunk).collect()
    };
    partial.iter().sum()
}

pub use crate::linalg::par::{chunk_map, for_chunks_mut, for_each_mut, join, worth_parallel};

/// Evaluates `f` on fixed `chunk`-sized slices of `data` on the shared worker pool, returning results in chunk order.
pub fn map_chunks<T: Sync, R: Send, F: Fn(&[T]) -> R + Sync>(
    data: &[T],
    chunk: usize,
    f: F,
) -> Vec<R> {
    let c = chunk.max(1);
    if data.is_empty() {
        return Vec::new();
    }
    let nchunks = data.len().div_ceil(c);
    chunk_map(nchunks, threads() > 1 && nchunks > 1, |ci| {
        let start = ci * c;
        let end = (start + c).min(data.len());
        f(&data[start..end])
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use rayon::prelude::*;

    #[test]
    fn the_pool_has_the_requested_size_and_runs_work() {
        let n = threads();
        assert!((1..=MAX_THREADS).contains(&n));
        let sum: usize = (0..1000usize).into_par_iter().map(|i| i * 2).sum();
        assert_eq!(sum, 999 * 1000);
        assert_eq!(threads_up_to(1), 1);
    }

    #[test]
    fn sums_are_bit_identical_across_thread_counts() {
        let n = 100_003;
        let f = |i: usize| ((i as f64) * 0.618).sin() * 1e-3 + 1.0 / (1.0 + i as f64);
        let r1 = sum_range(n, CHUNK, 1, f);
        for t in [2, 3, 4, 7, 16] {
            assert_eq!(
                r1.to_bits(),
                sum_range(n, CHUNK, t, f).to_bits(),
                "threads {t}"
            );
        }
    }

    #[test]
    fn chunk_start_offsets_are_right() {
        let mut v = vec![0usize; 5000];
        fold_chunks_mut(&mut v, 128, 4, |start, c| {
            for (k, x) in c.iter_mut().enumerate() {
                *x = start + k;
            }
            0.0
        });
        assert!(v.iter().enumerate().all(|(i, &x)| i == x));
    }

    #[test]
    fn sec26_cgroup_and_scheduler_parsers() {
        assert_eq!(parse_cgroup_v2_cpu_max("max 100000\n"), None);
        assert_eq!(parse_cgroup_v2_cpu_max("400000 100000\n"), Some(4));
        assert_eq!(parse_cgroup_v2_cpu_max("50000 100000"), Some(1));
        assert_eq!(parse_cgroup_v2_cpu_max("0 100000"), Some(1));
        assert_eq!(parse_cgroup_v2_cpu_max("200000 0"), None);
        assert_eq!(parse_cgroup_v2_cpu_max("garbage"), None);

        assert_eq!(parse_cgroup_v1_cfs("-1\n", "100000\n"), None);
        assert_eq!(parse_cgroup_v1_cfs("300000\n", "100000\n"), Some(3));
        assert_eq!(parse_cgroup_v1_cfs("25000", "100000"), Some(1));
        assert_eq!(parse_cgroup_v1_cfs("200000", "0"), None);

        assert_eq!(parse_scheduler_cpus(Some("8"), None), Some(8));
        assert_eq!(parse_scheduler_cpus(None, Some("6")), Some(6));
        assert_eq!(parse_scheduler_cpus(Some("12"), Some("4")), Some(4));
        assert_eq!(parse_scheduler_cpus(Some("0"), Some("abc")), None);
    }

    #[test]
    fn sec26_effective_threads_clamps_to_minimum_limit() {
        assert!((1..=MAX_THREADS).contains(&effective_threads()));

        // Affinity wins when smallest
        assert_eq!(
            resolve_effective_threads(
                None,
                64,
                Some(6),
                Some("max 100000"),
                None,
                Some("16"),
                None
            ),
            6
        );
        // cgroup v2 wins over affinity and NYX_THREADS
        assert_eq!(
            resolve_effective_threads(
                Some("16"),
                64,
                Some(8),
                Some("300000 100000"),
                None,
                Some("12"),
                Some("10")
            ),
            3
        );
        // cgroup v1 wins cleanly and sub-core quota floors to >= 1
        assert_eq!(
            resolve_effective_threads(
                None,
                64,
                Some(8),
                None,
                Some(("50000", "100000")),
                Some("4"),
                None
            ),
            1
        );
        // Slurm / PBS win cleanly and NYX_THREADS cannot exceed MAX_THREADS
        assert_eq!(
            resolve_effective_threads(Some("64"), 64, None, None, None, None, None),
            MAX_THREADS
        );
        assert_eq!(
            resolve_effective_threads(Some("64"), 64, None, None, None, Some("5"), Some("9")),
            5
        );
    }
}
