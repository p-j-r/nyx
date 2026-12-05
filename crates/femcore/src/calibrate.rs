// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Lightweight >L3 DRAM-bandwidth saturation calibration (`ADR 157`).
//!
//! Runs a strictly out-of-L3-cache STREAM-triad sweep (`a[i] = b[i] + 3.0 * c[i]`) using isolated
//! temporary `rayon::ThreadPool`s so calling calibration never mutates the global solver pool `OnceLock`.

use std::time::Instant;

const MIB: u64 = 1024 * 1024;
const DEFAULT_BUDGET_MS: u64 = 1500;
const JITTER_NOISY_CV: f64 = 0.20;
const KNEE_FRACTION: f64 = 0.90;

/// Inputs controlling the isolated DRAM-bandwidth calibration sweep.
#[derive(Clone, Copy, Debug)]
pub struct CalibrateOptions {
    pub l3_cache_bytes: Option<u64>,
    pub total_ram_bytes: u64,
    pub max_threads: usize,
    pub budget_ms: u64,
}

impl Default for CalibrateOptions {
    fn default() -> Self {
        Self {
            l3_cache_bytes: None,
            total_ram_bytes: 0,
            max_threads: 4,
            budget_ms: DEFAULT_BUDGET_MS,
        }
    }
}

/// Measured >L3 DRAM-bandwidth scaling curve and detected saturation knee.
#[derive(Clone, Debug, PartialEq)]
pub struct CalibrateReport {
    pub bw_knee_threads: usize,
    pub bw_peak_gbps: f64,
    pub jitter_cv: f64,
    pub curve: Vec<(usize, f64)>,
    pub array_bytes: u64,
    pub elapsed_ms: u64,
    pub noisy_jitter: bool,
}

/// Picks a total 3-vector working set strictly exceeding `3 * L3` cache size, clamped cleanly to `[32 MiB, min(192 MiB, ram/16)]`.
pub fn working_set_bytes(l3_cache_bytes: Option<u64>, total_ram_bytes: u64) -> usize {
    let min_ws = 32 * MIB;
    let ram_cap = if total_ram_bytes > 0 {
        (total_ram_bytes / 16).max(min_ws)
    } else {
        192 * MIB
    };
    let upper = (192 * MIB).min(ram_cap).max(min_ws);
    let target = l3_cache_bytes
        .filter(|&b| b > 0)
        .map(|b| b.saturating_mul(4))
        .unwrap_or(64 * MIB);
    target.clamp(min_ws, upper) as usize
}

/// Chooses 1..=5 representative thread counts for the calibration sweep.
pub fn candidate_thread_counts(max_threads: usize) -> Vec<usize> {
    let max_t = max_threads.clamp(1, 32);
    let mut pts = vec![1usize];
    if max_t >= 2 {
        pts.push(2);
    }
    if max_t >= 5 {
        pts.push((max_t / 2).clamp(3, max_t - 1));
    }
    if max_t >= 8 {
        pts.push(((max_t * 3) / 4).clamp(4, max_t - 1));
    }
    pts.push(max_t);
    pts.sort_unstable();
    pts.dedup();
    pts
}

fn stream_triad_pass(
    a: &mut [f64],
    b: &[f64],
    c: &[f64],
    pool: &rayon::ThreadPool,
    threads: usize,
) {
    let n = a.len();
    if threads <= 1 || n < 4096 {
        for i in 0..n {
            a[i] = b[i] + 3.0 * c[i];
        }
        return;
    }
    let chunk = (n / (threads * 4)).max(4096);
    pool.install(|| {
        use rayon::prelude::*;
        a.par_chunks_mut(chunk)
            .zip(b.par_chunks(chunk))
            .zip(c.par_chunks(chunk))
            .for_each(|((ac, bc), cc)| {
                for i in 0..ac.len() {
                    ac[i] = bc[i] + 3.0 * cc[i];
                }
            });
    });
}

/// Runs the isolated >L3 STREAM-triad calibration sweep within `opts.budget_ms`.
pub fn run(opts: CalibrateOptions) -> CalibrateReport {
    let total_bytes = working_set_bytes(opts.l3_cache_bytes, opts.total_ram_bytes);
    let n = (total_bytes / 24).max(1024);
    let actual_bytes = (n * 24) as u64;
    let bytes_transferred = actual_bytes as f64;
    let budget_ms = opts.budget_ms.max(150);

    let mut a = vec![0.0_f64; n];
    let b: Vec<f64> = (0..n).map(|i| 1.0 + (i & 255) as f64 * 1e-3).collect();
    let c: Vec<f64> = (0..n).map(|i| 2.0 + (i & 127) as f64 * 1e-3).collect();

    let candidates = candidate_thread_counts(opts.max_threads);
    let started = Instant::now();
    let mut curve: Vec<(usize, f64)> = Vec::with_capacity(candidates.len());
    let mut max_cv = 0.0_f64;

    for t in candidates {
        if !curve.is_empty() && started.elapsed().as_millis() as u64 >= budget_ms {
            break;
        }
        let Ok(pool) = rayon::ThreadPoolBuilder::new()
            .num_threads(t)
            .thread_name(|i| format!("nyx-cal-{i}"))
            .build()
        else {
            continue;
        };

        // Warmup pass settles allocator page faults and turbo states before timing.
        stream_triad_pass(&mut a, &b, &c, &pool, t);

        let mut samples = [0.0_f64; 3];
        for slot in &mut samples {
            let t0 = Instant::now();
            stream_triad_pass(&mut a, &b, &c, &pool, t);
            let secs = t0.elapsed().as_secs_f64().max(1e-6);
            *slot = bytes_transferred / secs / 1e9;
        }
        std::hint::black_box(a[n / 2]);

        let mean = samples.iter().sum::<f64>() / 3.0;
        let var = samples.iter().map(|s| (s - mean).powi(2)).sum::<f64>() / 3.0;
        let cv = if mean > 0.0 { var.sqrt() / mean } else { 0.0 };
        max_cv = max_cv.max(cv);

        samples.sort_by(f64::total_cmp);
        curve.push((t, samples[1]));
    }

    if curve.is_empty() {
        curve.push((1, 0.0));
    }

    let bw_peak_gbps = curve.iter().map(|&(_, g)| g).fold(0.0_f64, f64::max);
    let threshold = bw_peak_gbps * KNEE_FRACTION;
    let bw_knee_threads = curve
        .iter()
        .find(|&&(_, g)| g >= threshold)
        .map(|&(t, _)| t)
        .unwrap_or_else(|| opts.max_threads.max(1));

    CalibrateReport {
        bw_knee_threads,
        bw_peak_gbps,
        jitter_cv: max_cv,
        curve,
        array_bytes: actual_bytes,
        elapsed_ms: started.elapsed().as_millis() as u64,
        noisy_jitter: max_cv > JITTER_NOISY_CV,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn working_set_exceeds_l3_and_clamps_to_system_ram() {
        // Unknown L3 -> 64 MiB default
        assert_eq!(working_set_bytes(None, 32 * 1024 * MIB) as u64, 64 * MIB);
        // Huge 96 MiB X3D L3 -> clamped at 192 MiB upper bound
        assert_eq!(
            working_set_bytes(Some(96 * MIB), 64 * 1024 * MIB) as u64,
            192 * MIB
        );
        // Tight 512 MiB container -> 512/16 = 32 MiB floor/cap
        assert_eq!(
            working_set_bytes(Some(24 * MIB), 512 * MIB) as u64,
            32 * MIB
        );
        // 1 GiB container -> 1024/16 = 64 MiB cap (below 4 * 24 MiB = 96 MiB)
        assert_eq!(
            working_set_bytes(Some(24 * MIB), 1024 * MIB) as u64,
            64 * MIB
        );
        // Standard 16 MiB L3 -> 4x = 64 MiB (> 3x L3)
        assert_eq!(
            working_set_bytes(Some(16 * MIB), 32 * 1024 * MIB) as u64,
            64 * MIB
        );
    }

    #[test]
    fn calibration_bounds_wall_time_and_detects_finite_bw_curve() {
        assert_eq!(candidate_thread_counts(1), vec![1]);
        assert_eq!(candidate_thread_counts(6), vec![1, 2, 3, 6]);
        assert_eq!(candidate_thread_counts(16), vec![1, 2, 8, 12, 16]);

        let rep = run(CalibrateOptions {
            l3_cache_bytes: Some(8 * MIB),
            total_ram_bytes: 8 * 1024 * MIB,
            max_threads: 4,
            budget_ms: 1500,
        });
        assert!(!rep.curve.is_empty());
        assert!(rep.bw_knee_threads >= 1 && rep.bw_knee_threads <= 4);
        assert!(rep.bw_peak_gbps.is_finite() && rep.bw_peak_gbps > 0.0);
        assert!(rep.jitter_cv.is_finite() && rep.jitter_cv >= 0.0);
        assert!(rep.elapsed_ms < 5000, "elapsed {} ms", rep.elapsed_ms);
    }
}
