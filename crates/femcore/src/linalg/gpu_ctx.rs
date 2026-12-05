// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Shared `wgpu` GPU adapter discovery, device/queue context, TDR sub-batching, and checked polling (`ADR 146`).
//!
//! Metadata types ([`GpuDeviceInfo`], [`GpuError`], [`gpu_available`], [`probe_gpu_device`]) are
//! always compiled so callers can query GPU availability without `#[cfg]` gates. When compiled
//! with `--features gpu`, [`GpuContext`] provides shared `wgpu::Device` / `wgpu::Queue` management
//! for time-domain solvers (`nyx-ems`) and optional linear algebra (`gpu_linalg` under `--features gpu-linalg`).

use std::fmt;
use std::time::Duration;

#[cfg(feature = "gpu")]
use std::sync::{
    atomic::{AtomicBool, Ordering},
    mpsc, Arc, Mutex, OnceLock,
};
#[cfg(feature = "gpu")]
use std::time::Instant;
#[cfg(feature = "gpu")]
use wgpu::util::DeviceExt;

/// Structured errors returned by GPU adapter discovery, buffer transfers, and compute dispatch.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum GpuError {
    /// `femcore` was built without `--features gpu`.
    FeatureDisabled,
    /// No compatible `wgpu` compute adapter was found on the host (or GPU disabled via env).
    NoAdapter,
    /// Requesting a logical device from the adapter failed.
    RequestDevice(String),
    /// Asynchronous staging-buffer map failed or channel closed.
    BufferMap(String),
    /// Vector or matrix dimensions did not match.
    DimensionMismatch { expected: usize, got: usize },
    /// Invalid input argument (such as non-finite matrix entries or non-32 slice height).
    InvalidArgument(&'static str),
    /// Underlying AMG hierarchy construction error.
    Solver(String),
    /// Logical device was lost mid-compute (driver reset, TDR, or preemption).
    DeviceLost(String),
    /// An uncaptured or scoped `wgpu` validation/OOM/internal error occurred.
    Uncaptured(String),
    /// Polling exceeded `NYX_GPU_TIMEOUT_S`.
    Timeout(u64),
    /// Cancelled cleanly via `crate::progress`.
    Cancelled,
    /// Workgroup dispatch or buffer allocation exceeds adapter hardware limits.
    LimitExceeded(String),
}

impl fmt::Display for GpuError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::FeatureDisabled => {
                write!(f, "GPU backend not compiled; rebuild with `--features gpu`")
            }
            Self::NoAdapter => write!(f, "no usable wgpu compute adapter found"),
            Self::RequestDevice(e) => write!(f, "failed to create wgpu device: {e}"),
            Self::BufferMap(e) => write!(f, "failed to map GPU staging buffer: {e}"),
            Self::DimensionMismatch { expected, got } => {
                write!(f, "GPU dimension mismatch: expected {expected}, got {got}")
            }
            Self::InvalidArgument(m) => write!(f, "invalid GPU argument: {m}"),
            Self::Solver(e) => write!(f, "GPU solver setup error: {e}"),
            Self::DeviceLost(e) => write!(f, "GPU device lost: {e}"),
            Self::Uncaptured(e) => write!(f, "GPU device error: {e}"),
            Self::Timeout(secs) => write!(f, "GPU operation timed out after {secs}s"),
            Self::Cancelled => write!(f, "GPU operation cancelled"),
            Self::LimitExceeded(e) => write!(f, "GPU hardware limit exceeded: {e}"),
        }
    }
}

impl std::error::Error for GpuError {}

/// Default GPU wait timeout (`300` seconds), overridable via `NYX_GPU_TIMEOUT_S`.
pub const DEFAULT_GPU_TIMEOUT_S: u64 = 300;
/// Maximum compute workgroups per dimension under WebGPU/WGSL baseline guarantee (`65_535`).
pub const MAX_COMPUTE_WORKGROUPS_PER_DIM: u32 = 65_535;
/// FDTD early-shutoff / telemetry readback interval (`40` steps).
pub const TDR_BLOCK_STEPS: usize = 40;
/// Valid sub-batch divisors of [`TDR_BLOCK_STEPS`].
pub const TDR_DIVISORS: [usize; 8] = [1, 2, 4, 5, 8, 10, 20, 40];
/// EWMA sub-batch lower duration target (ms).
pub const TDR_TARGET_LOW_MS: f64 = 150.0;
/// EWMA sub-batch upper duration target (ms).
pub const TDR_TARGET_HIGH_MS: f64 = 250.0;
/// Hard single-sub-batch wall ceiling under Windows WDDM 2s TDR (ms).
pub const TDR_CEILING_MS: f64 = 1_500.0;

/// Parses `NYX_GPU_TIMEOUT_S`, falling back to [`DEFAULT_GPU_TIMEOUT_S`] (`300`s) on missing or invalid values.
pub fn parse_gpu_timeout_s(raw: Option<&str>) -> u64 {
    raw.and_then(|s| s.trim().parse::<u64>().ok())
        .filter(|&v| v >= 1)
        .unwrap_or(DEFAULT_GPU_TIMEOUT_S)
}

/// Returns the active GPU polling timeout configured via `NYX_GPU_TIMEOUT_S` (default `300`s).
pub fn gpu_timeout() -> Duration {
    Duration::from_secs(parse_gpu_timeout_s(
        std::env::var("NYX_GPU_TIMEOUT_S").ok().as_deref(),
    ))
}

/// Computes a checked 2D compute workgroup dispatch grid `(gx, gy)` covering `n` total invocations
/// with workgroup size `wg`, strictly enforcing `max_per_dim.min(65_535)` per axis and `u32::try_from`.
pub fn checked_workgroup_grid(n: u64, wg: u32, max_per_dim: u32) -> Result<(u32, u32), GpuError> {
    if wg == 0 {
        return Err(GpuError::InvalidArgument("workgroup size must be positive"));
    }
    let cap = max_per_dim.min(MAX_COMPUTE_WORKGROUPS_PER_DIM);
    if cap == 0 {
        return Err(GpuError::LimitExceeded(
            "max_compute_workgroups_per_dimension must be at least 1".to_string(),
        ));
    }
    if n == 0 {
        return Ok((1, 1));
    }
    let total_wg = n.div_ceil(u64::from(wg));
    let cap_u64 = u64::from(cap);
    if total_wg <= cap_u64 {
        let gx = u32::try_from(total_wg).map_err(|_| {
            GpuError::LimitExceeded(format!("workgroup count {total_wg} overflows u32"))
        })?;
        return Ok((gx, 1));
    }
    let gx = cap;
    let gy_u64 = total_wg.div_ceil(cap_u64);
    if gy_u64 > cap_u64 {
        return Err(GpuError::LimitExceeded(format!(
            "workgroup grid {total_wg} exceeds 2D limit {cap}x{cap} = {}",
            cap_u64 * cap_u64
        )));
    }
    let gy = u32::try_from(gy_u64).map_err(|_| {
        GpuError::LimitExceeded(format!("workgroup Y dimension {gy_u64} overflows u32"))
    })?;
    Ok((gx, gy))
}

/// Computes `count * elem_bytes` as `u64` without overflow.
pub fn checked_elem_bytes(count: usize, elem_bytes: usize) -> Result<u64, GpuError> {
    let bytes = (count as u128)
        .checked_mul(elem_bytes as u128)
        .ok_or_else(|| {
            GpuError::LimitExceeded("GPU buffer byte size overflows u128".to_string())
        })?;
    u64::try_from(bytes)
        .map_err(|_| GpuError::LimitExceeded("GPU buffer byte size exceeds u64".to_string()))
}

/// Validates a GPU allocation size in bytes against `max_buffer_size` and the applicable binding limit
/// (`max_storage_buffer_binding_size` or `max_uniform_buffer_binding_size`).
pub fn validate_gpu_buffer_limits(
    label: &str,
    bytes: u64,
    max_buffer_size: u64,
    max_binding_size: u64,
) -> Result<u64, GpuError> {
    if bytes > max_buffer_size {
        return Err(GpuError::LimitExceeded(format!(
            "buffer '{label}' size {bytes} bytes exceeds adapter max_buffer_size {max_buffer_size}"
        )));
    }
    if max_binding_size > 0 && bytes > max_binding_size {
        return Err(GpuError::LimitExceeded(format!(
            "buffer '{label}' size {bytes} bytes exceeds adapter max binding size {max_binding_size}"
        )));
    }
    Ok(bytes)
}

/// Normalized adapter selection directive derived from scheduler/environment variables.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum AdapterSelector {
    /// No selector environment variables were set; keep desktop `adapter_priority()`.
    Auto,
    /// Explicitly disabled GPU (`""`, `"-1"`, `"NoDevFiles"`, or case-insensitive `"none"`).
    NoneRequested,
    /// 0-based GPU index against deduplicated Vulkan (or primary fallback) adapters.
    Index(usize),
    /// Device UUID string (`GPU-...` / ROCm `unique_id` hex).
    Uuid(String),
    /// PCI bus ID (`0000:01:00.0`) or adapter name substring.
    NameOrPci(String),
}

fn is_no_adapter_token(token: &str) -> bool {
    let t = token.trim();
    t.is_empty() || t == "-1" || t == "NoDevFiles" || t.eq_ignore_ascii_case("none")
}

fn normalize_uuid_hex(raw: &str) -> Option<String> {
    let trimmed = raw.trim();
    let stripped = trimmed
        .strip_prefix("GPU-")
        .or_else(|| trimmed.strip_prefix("gpu-"))
        .or_else(|| trimmed.strip_prefix("UUID:"))
        .or_else(|| trimmed.strip_prefix("uuid:"))
        .or_else(|| trimmed.strip_prefix("0x"))
        .unwrap_or(trimmed);
    let hex: String = stripped
        .chars()
        .filter(|c| *c != '-')
        .map(|c| c.to_ascii_lowercase())
        .collect();
    let has_uuid_syntax = trimmed.starts_with("GPU-")
        || trimmed.starts_with("gpu-")
        || trimmed.starts_with("UUID:")
        || trimmed.starts_with("uuid:")
        || trimmed.starts_with("0x")
        || trimmed.contains('-');
    if (hex.len() == 16 || hex.len() == 32)
        && hex.chars().all(|c| c.is_ascii_hexdigit())
        && (has_uuid_syntax || hex.chars().any(|c| c.is_ascii_alphabetic()))
    {
        Some(hex)
    } else {
        None
    }
}

/// Parses a single GPU adapter selector value (`NYX_GPU_ADAPTER`, `CUDA_VISIBLE_DEVICES`, etc.).
pub fn parse_adapter_env_value(raw: &str) -> AdapterSelector {
    let trimmed = raw.trim();
    if is_no_adapter_token(trimmed) {
        return AdapterSelector::NoneRequested;
    }
    let first = trimmed.split(',').next().unwrap_or("").trim();
    if is_no_adapter_token(first) {
        return AdapterSelector::NoneRequested;
    }
    if let Ok(idx) = first.parse::<usize>() {
        return AdapterSelector::Index(idx);
    }
    if let Some(hex) = normalize_uuid_hex(first) {
        return AdapterSelector::Uuid(hex);
    }
    AdapterSelector::NameOrPci(first.to_string())
}

/// Resolves adapter selection strictly honoring:
/// `NYX_GPU_ADAPTER > CUDA_VISIBLE_DEVICES > ROCR_VISIBLE_DEVICES > HIP_VISIBLE_DEVICES`.
pub fn resolve_adapter_selector_from(
    nyx: Option<&str>,
    cuda: Option<&str>,
    rocr: Option<&str>,
    hip: Option<&str>,
) -> (&'static str, AdapterSelector) {
    for (name, val) in [
        ("NYX_GPU_ADAPTER", nyx),
        ("CUDA_VISIBLE_DEVICES", cuda),
        ("ROCR_VISIBLE_DEVICES", rocr),
        ("HIP_VISIBLE_DEVICES", hip),
    ] {
        if let Some(raw) = val {
            return (name, parse_adapter_env_value(raw));
        }
    }
    ("NONE", AdapterSelector::Auto)
}

/// Reads adapter selector environment variables using strict precedence.
pub fn resolve_adapter_selector() -> (&'static str, AdapterSelector) {
    let nyx = std::env::var("NYX_GPU_ADAPTER").ok();
    let cuda = std::env::var("CUDA_VISIBLE_DEVICES").ok();
    let rocr = std::env::var("ROCR_VISIBLE_DEVICES").ok();
    let hip = std::env::var("HIP_VISIBLE_DEVICES").ok();
    resolve_adapter_selector_from(
        nyx.as_deref(),
        cuda.as_deref(),
        rocr.as_deref(),
        hip.as_deref(),
    )
}

/// Pure metadata describing an enumerated GPU adapter candidate for deterministic selection & tests.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AdapterCandidate {
    pub index_in_slice: usize,
    pub name: String,
    pub vendor: u32,
    pub device: u32,
    pub device_pci_bus_id: String,
    pub uuid: Option<String>,
    pub is_vulkan: bool,
    pub priority: u32,
}

fn canonical_pci_or_name(c: &AdapterCandidate) -> String {
    let pci = c.device_pci_bus_id.trim();
    if !pci.is_empty() {
        pci.to_ascii_lowercase()
    } else {
        c.name.trim().to_ascii_lowercase()
    }
}

/// Selects a candidate index from `candidates` according to `selector`.
/// Keeps `Auto` priority selection 100% identical to `adapter_priority()` when all env vars are unset.
pub fn select_adapter_candidate(
    selector: &AdapterSelector,
    candidates: &[AdapterCandidate],
) -> Result<usize, GpuError> {
    if matches!(selector, AdapterSelector::NoneRequested) {
        return Err(GpuError::NoAdapter);
    }
    if candidates.is_empty() {
        return Err(GpuError::NoAdapter);
    }
    if matches!(selector, AdapterSelector::Auto) {
        return candidates
            .iter()
            .max_by_key(|c| c.priority)
            .map(|c| c.index_in_slice)
            .ok_or(GpuError::NoAdapter);
    }

    // For explicit index/UUID/PCI selection, prefer Vulkan adapters if present and deduplicate physical devices.
    let use_vulkan = candidates.iter().any(|c| c.is_vulkan);
    let mut dedup: Vec<&AdapterCandidate> = Vec::new();
    let mut seen: Vec<(u32, u32, String)> = Vec::new();
    for c in candidates {
        if use_vulkan && !c.is_vulkan {
            continue;
        }
        let key = (c.vendor, c.device, canonical_pci_or_name(c));
        if !seen.contains(&key) {
            seen.push(key);
            dedup.push(c);
        }
    }

    match selector {
        AdapterSelector::Index(i) => dedup
            .get(*i)
            .map(|c| c.index_in_slice)
            .ok_or(GpuError::NoAdapter),
        AdapterSelector::Uuid(target_hex) => {
            let matches: Vec<&AdapterCandidate> = dedup
                .into_iter()
                .filter(|c| {
                    c.uuid
                        .as_deref()
                        .and_then(normalize_uuid_hex)
                        .is_some_and(|u| u == *target_hex)
                })
                .collect();
            if matches.len() == 1 {
                Ok(matches[0].index_in_slice)
            } else {
                Err(GpuError::NoAdapter)
            }
        }
        AdapterSelector::NameOrPci(pat) => {
            let pat_low = pat.trim().to_ascii_lowercase();
            let pci_matches: Vec<&AdapterCandidate> = dedup
                .iter()
                .copied()
                .filter(|c| {
                    !c.device_pci_bus_id.trim().is_empty()
                        && c.device_pci_bus_id.trim().eq_ignore_ascii_case(&pat_low)
                })
                .collect();
            if pci_matches.len() == 1 {
                return Ok(pci_matches[0].index_in_slice);
            } else if pci_matches.len() > 1 {
                return Err(GpuError::NoAdapter);
            }
            dedup
                .into_iter()
                .filter(|c| c.name.to_ascii_lowercase().contains(&pat_low))
                .max_by_key(|c| c.priority)
                .map(|c| c.index_in_slice)
                .ok_or(GpuError::NoAdapter)
        }
        AdapterSelector::Auto | AdapterSelector::NoneRequested => unreachable!(),
    }
}

/// Adaptive TDR-safe sub-batch controller splitting each 40-step FDTD GPU block by divisors in
/// `{1, 2, 4, 5, 8, 10, 20, 40}`, starting at divisor `2` (20 steps) and maintaining an EWMA
/// targeting `150–250 ms` with hard ceiling `< 1,500 ms`.
#[derive(Debug, Clone)]
pub struct TdrSubBatchController {
    div_idx: usize,
    ewma_ms: Option<f64>,
}

impl Default for TdrSubBatchController {
    fn default() -> Self {
        Self::new()
    }
}

impl TdrSubBatchController {
    /// Creates a new controller with cold-start divisor `2` (`20` steps per sub-batch).
    pub fn new() -> Self {
        Self {
            div_idx: 1,
            ewma_ms: None,
        }
    }

    /// Current divisor of the 40-step block (`{1, 2, 4, 5, 8, 10, 20, 40}`).
    #[inline]
    pub fn divisor(&self) -> usize {
        TDR_DIVISORS[self.div_idx]
    }

    /// Current EWMA sub-batch duration estimate in milliseconds, if at least one sample ran.
    #[inline]
    pub fn ewma_ms(&self) -> Option<f64> {
        self.ewma_ms
    }

    /// Maximum steps to execute in the next sub-batch for a block with `remaining_in_block` steps left.
    #[inline]
    pub fn sub_batch_steps(&self, remaining_in_block: usize) -> usize {
        if remaining_in_block == 0 {
            return 0;
        }
        let target = (TDR_BLOCK_STEPS / self.divisor()).max(1);
        target.min(remaining_in_block)
    }

    /// Records observed sub-batch wall duration (`elapsed_ms`) and adapts the divisor across
    /// `{1, 2, 4, 5, 8, 10, 20, 40}` toward `150–250 ms` while guarding `< 1,500 ms`.
    pub fn record_sample_ms(&mut self, elapsed_ms: f64, steps_executed: usize) {
        if !elapsed_ms.is_finite() || elapsed_ms < 0.0 || steps_executed == 0 {
            return;
        }
        // Normalize partial end-of-run blocks so a tiny 1-step tail does not distort divisor state.
        let nominal_steps = (TDR_BLOCK_STEPS / self.divisor()).max(1);
        let scaled_ms = elapsed_ms * (nominal_steps as f64 / steps_executed as f64);

        const ALPHA: f64 = 0.35;
        let ewma = match self.ewma_ms {
            Some(prev) => ALPHA * scaled_ms + (1.0 - ALPHA) * prev,
            None => scaled_ms,
        };
        let old_div = self.divisor() as f64;

        if scaled_ms >= TDR_CEILING_MS {
            // Emergency step-up across divisors so the next sub-batch stays safely < 1,500 ms.
            let mut next_idx = (self.div_idx + 1).min(TDR_DIVISORS.len() - 1);
            while next_idx + 1 < TDR_DIVISORS.len() {
                let proj = scaled_ms * (old_div / TDR_DIVISORS[next_idx] as f64);
                if proj <= TDR_TARGET_HIGH_MS {
                    break;
                }
                next_idx += 1;
            }
            let new_div = TDR_DIVISORS[next_idx] as f64;
            self.div_idx = next_idx;
            self.ewma_ms = Some(scaled_ms * (old_div / new_div));
        } else if ewma > TDR_TARGET_HIGH_MS && self.div_idx + 1 < TDR_DIVISORS.len() {
            self.div_idx += 1;
            let new_div = self.divisor() as f64;
            self.ewma_ms = Some(ewma * (old_div / new_div));
        } else if ewma < TDR_TARGET_LOW_MS && self.div_idx > 0 {
            let cand_div = TDR_DIVISORS[self.div_idx - 1] as f64;
            let projected = ewma * (old_div / cand_div);
            if projected <= TDR_TARGET_HIGH_MS * 1.1 {
                self.div_idx -= 1;
                self.ewma_ms = Some(projected);
            } else {
                self.ewma_ms = Some(ewma);
            }
        } else {
            self.ewma_ms = Some(ewma);
        }
    }
}

#[cfg(all(feature = "gpu", target_os = "linux"))]
fn read_linux_pci_uuid(pci_bus_id: &str) -> Option<String> {
    let bdf = pci_bus_id.trim();
    if bdf.is_empty() {
        return None;
    }
    if let Ok(nv_info) =
        std::fs::read_to_string(format!("/proc/driver/nvidia/gpus/{bdf}/information"))
    {
        for line in nv_info.lines() {
            if let Some(rest) = line.strip_prefix("GPU UUID:") {
                let u = rest.trim();
                if !u.is_empty() {
                    return Some(u.to_string());
                }
            }
        }
    }
    if let Ok(uid) = std::fs::read_to_string(format!("/sys/bus/pci/devices/{bdf}/unique_id")) {
        let u = uid.trim();
        if !u.is_empty() {
            return Some(u.to_string());
        }
    }
    None
}

#[cfg(all(feature = "gpu", not(target_os = "linux")))]
fn read_linux_pci_uuid(_pci_bus_id: &str) -> Option<String> {
    None
}

/// Hardware and backend description of a selected `wgpu` compute adapter.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GpuDeviceInfo {
    pub name: String,
    pub vendor: u32,
    pub device: u32,
    pub device_type: String,
    pub backend: String,
    pub is_discrete: bool,
    pub supports_f64: bool,
}

/// Returns `true` when `femcore` is compiled with `--features gpu` and a usable GPU compute
/// adapter can be initialised on this machine.
pub fn gpu_available() -> bool {
    probe_gpu_device().is_some()
}

/// Probes the highest-priority `wgpu` adapter (preferring discrete GPUs) and returns its
/// [`GpuDeviceInfo`], or `None` when `feature = "gpu"` is disabled or no adapter exists.
#[cfg(not(feature = "gpu"))]
pub fn probe_gpu_device() -> Option<GpuDeviceInfo> {
    None
}

#[cfg(feature = "gpu")]
pub fn probe_gpu_device() -> Option<GpuDeviceInfo> {
    GpuContext::shared().ok().map(|ctx| ctx.info().clone())
}

#[cfg(feature = "gpu")]
#[inline]
pub(super) fn workgroup_grid_256_checked(
    n_items: usize,
    max_per_dim: u32,
) -> Result<(u32, u32, u32), GpuError> {
    let (gx, gy) = checked_workgroup_grid(n_items as u64, 256, max_per_dim)?;
    Ok((gx, gy, gx))
}

/// Pushes `OutOfMemory`, `Validation`, and `Internal` error scopes onto `device`.
#[cfg(feature = "gpu")]
pub fn push_error_scopes(
    device: &wgpu::Device,
) -> (
    wgpu::ErrorScopeGuard,
    wgpu::ErrorScopeGuard,
    wgpu::ErrorScopeGuard,
) {
    (
        device.push_error_scope(wgpu::ErrorFilter::OutOfMemory),
        device.push_error_scope(wgpu::ErrorFilter::Validation),
        device.push_error_scope(wgpu::ErrorFilter::Internal),
    )
}

/// Pops error scopes pushed by [`push_error_scopes`] in reverse LIFO order.
#[cfg(feature = "gpu")]
pub fn pop_error_scopes(
    guards: (
        wgpu::ErrorScopeGuard,
        wgpu::ErrorScopeGuard,
        wgpu::ErrorScopeGuard,
    ),
) -> Result<(), String> {
    let (oom, val, int) = guards;
    let err_int = pollster::block_on(int.pop());
    let err_val = pollster::block_on(val.pop());
    let err_oom = pollster::block_on(oom.pop());
    if let Some(err) = err_oom.or(err_val).or(err_int) {
        return Err(format!("{err}"));
    }
    Ok(())
}

/// Polls `device` in `<= 250 ms` `PollType::Wait` slices until `rx` receives a map result,
/// `progress::is_cancelled()` fires, `is_unhealthy` errors, or `total_timeout` expires.
#[cfg(feature = "gpu")]
pub fn poll_map_with_timeout<T>(
    device: &wgpu::Device,
    total_timeout: Duration,
    rx: &mpsc::Receiver<T>,
    is_unhealthy: impl Fn() -> Result<(), GpuError>,
) -> Result<T, GpuError> {
    let start = Instant::now();
    let slice_max = Duration::from_millis(250);
    loop {
        if crate::progress::is_cancelled() {
            return Err(GpuError::Cancelled);
        }
        is_unhealthy()?;
        match rx.try_recv() {
            Ok(v) => return Ok(v),
            Err(mpsc::TryRecvError::Disconnected) => {
                return Err(GpuError::BufferMap(
                    "GPU map callback channel disconnected".to_string(),
                ));
            }
            Err(mpsc::TryRecvError::Empty) => {}
        }
        let elapsed = start.elapsed();
        if elapsed >= total_timeout {
            return Err(GpuError::Timeout(total_timeout.as_secs()));
        }
        let wait_for = slice_max
            .min(total_timeout.saturating_sub(elapsed))
            .max(Duration::from_millis(1));
        match device.poll(wgpu::PollType::Wait {
            submission_index: None,
            timeout: Some(wait_for),
        }) {
            Ok(_)
            | Err(wgpu::PollError::Timeout)
            | Err(wgpu::PollError::WrongSubmissionIndex(_, _)) => {}
        }
    }
}

/// Polls `device` for a specific `submission_index` (or active queue) in `<= 250 ms` `PollType::Wait` slices,
/// aborting cleanly on `progress::is_cancelled()`, device loss/error, or `total_timeout` (`NYX_GPU_TIMEOUT_S`).
#[cfg(feature = "gpu")]
pub fn poll_submission_with_timeout(
    device: &wgpu::Device,
    submission_index: Option<wgpu::SubmissionIndex>,
    total_timeout: Duration,
    is_unhealthy: impl Fn() -> Result<(), GpuError>,
) -> Result<(), GpuError> {
    let start = Instant::now();
    let slice_max = Duration::from_millis(250);
    loop {
        if crate::progress::is_cancelled() {
            return Err(GpuError::Cancelled);
        }
        is_unhealthy()?;
        let elapsed = start.elapsed();
        if elapsed >= total_timeout {
            return Err(GpuError::Timeout(total_timeout.as_secs()));
        }
        let wait_for = slice_max
            .min(total_timeout.saturating_sub(elapsed))
            .max(Duration::from_millis(1));
        match device.poll(wgpu::PollType::Wait {
            submission_index: submission_index.clone(),
            timeout: Some(wait_for),
        }) {
            Ok(wgpu::PollStatus::QueueEmpty | wgpu::PollStatus::WaitSucceeded) => {
                if crate::progress::is_cancelled() {
                    return Err(GpuError::Cancelled);
                }
                is_unhealthy()?;
                return Ok(());
            }
            Ok(wgpu::PollStatus::Poll) | Err(wgpu::PollError::Timeout) => {}
            Err(wgpu::PollError::WrongSubmissionIndex(_, _)) => return Ok(()),
        }
    }
}

#[cfg(feature = "gpu")]
pub(super) struct GpuContextInner {
    pub(super) device: wgpu::Device,
    pub(super) queue: wgpu::Queue,
    pub(super) info: GpuDeviceInfo,
    pub(super) limits: wgpu::Limits,
    pub(super) timeout: Duration,
    pub(super) device_lost: Arc<AtomicBool>,
    pub(super) fatal_error: Arc<Mutex<Option<String>>>,
    pub(super) fallback_warned: AtomicBool,
    #[cfg(feature = "gpu-linalg")]
    pub(super) linalg: super::gpu_linalg::GpuLinalgInner,
}

/// Shared `wgpu` compute context owning the selected device, command queue, and pre-compiled
/// WGSL linear-algebra pipelines. Cheaply cloneable (`Arc`-backed).
#[cfg(feature = "gpu")]
#[derive(Clone)]
pub struct GpuContext {
    inner: Arc<GpuContextInner>,
}

#[cfg(feature = "gpu")]
fn adapter_priority(info: &wgpu::AdapterInfo) -> u32 {
    let dev_score = match info.device_type {
        wgpu::DeviceType::DiscreteGpu => 400,
        wgpu::DeviceType::IntegratedGpu => 300,
        wgpu::DeviceType::VirtualGpu => 200,
        wgpu::DeviceType::Other => 100,
        wgpu::DeviceType::Cpu => 10,
    };
    let backend_score = match info.backend {
        wgpu::Backend::Vulkan => 40,
        wgpu::Backend::Metal => 35,
        wgpu::Backend::Dx12 => 30,
        wgpu::Backend::Gl => 10,
        wgpu::Backend::BrowserWebGpu => 5,
        wgpu::Backend::Noop => 0,
    };
    dev_score + backend_score
}

#[cfg(feature = "gpu")]
fn format_adapter_info(info: &wgpu::AdapterInfo, supports_f64: bool) -> GpuDeviceInfo {
    GpuDeviceInfo {
        name: info.name.clone(),
        vendor: info.vendor,
        device: info.device,
        device_type: format!("{:?}", info.device_type),
        backend: format!("{:?}", info.backend),
        is_discrete: info.device_type == wgpu::DeviceType::DiscreteGpu,
        supports_f64,
    }
}

#[cfg(feature = "gpu-linalg")]
pub(super) fn bgl_uniform(binding: u32) -> wgpu::BindGroupLayoutEntry {
    wgpu::BindGroupLayoutEntry {
        binding,
        visibility: wgpu::ShaderStages::COMPUTE,
        ty: wgpu::BindingType::Buffer {
            ty: wgpu::BufferBindingType::Uniform,
            has_dynamic_offset: false,
            min_binding_size: None,
        },
        count: None,
    }
}

#[cfg(feature = "gpu-linalg")]
pub(super) fn bgl_storage(binding: u32, read_only: bool) -> wgpu::BindGroupLayoutEntry {
    wgpu::BindGroupLayoutEntry {
        binding,
        visibility: wgpu::ShaderStages::COMPUTE,
        ty: wgpu::BindingType::Buffer {
            ty: wgpu::BufferBindingType::Storage { read_only },
            has_dynamic_offset: false,
            min_binding_size: None,
        },
        count: None,
    }
}

#[cfg(feature = "gpu")]
impl GpuContext {
    /// Initialises a new `GpuContext`, honoring scheduler/adapter environment precedence
    /// (`NYX_GPU_ADAPTER > CUDA_VISIBLE_DEVICES > ROCR_VISIBLE_DEVICES > HIP_VISIBLE_DEVICES`)
    /// and falling back cleanly to desktop `adapter_priority()` when all four env vars are unset.
    pub fn new() -> Result<Self, GpuError> {
        let (_env_src, selector) = resolve_adapter_selector();
        if matches!(selector, AdapterSelector::NoneRequested) {
            return Err(GpuError::NoAdapter);
        }

        let instance = wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle());
        let mut adapters = pollster::block_on(instance.enumerate_adapters(wgpu::Backends::PRIMARY));
        if adapters.is_empty() {
            adapters = pollster::block_on(instance.enumerate_adapters(wgpu::Backends::all()));
        }
        let non_noop: Vec<wgpu::Adapter> = adapters
            .into_iter()
            .filter(|a| a.get_info().backend != wgpu::Backend::Noop)
            .collect();

        let chosen = if matches!(selector, AdapterSelector::Auto) {
            if let Some(best) = non_noop
                .into_iter()
                .max_by_key(|a| adapter_priority(&a.get_info()))
            {
                best
            } else {
                pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
                    power_preference: wgpu::PowerPreference::HighPerformance,
                    compatible_surface: None,
                    force_fallback_adapter: false,
                    ..Default::default()
                }))
                .map_err(|_| GpuError::NoAdapter)?
            }
        } else {
            let candidates: Vec<AdapterCandidate> = non_noop
                .iter()
                .enumerate()
                .map(|(i, a)| {
                    let info = a.get_info();
                    AdapterCandidate {
                        index_in_slice: i,
                        name: info.name.clone(),
                        vendor: info.vendor,
                        device: info.device,
                        device_pci_bus_id: info.device_pci_bus_id.clone(),
                        uuid: read_linux_pci_uuid(&info.device_pci_bus_id),
                        is_vulkan: info.backend == wgpu::Backend::Vulkan,
                        priority: adapter_priority(&info),
                    }
                })
                .collect();
            let chosen_idx = select_adapter_candidate(&selector, &candidates)?;
            non_noop
                .into_iter()
                .nth(chosen_idx)
                .ok_or(GpuError::NoAdapter)?
        };

        let supports_f64 = chosen.features().contains(wgpu::Features::SHADER_F64);
        let info = format_adapter_info(&chosen.get_info(), supports_f64);
        let limits = chosen.limits();
        let required_features = if supports_f64 {
            wgpu::Features::SHADER_F64
        } else {
            wgpu::Features::empty()
        };
        let (device, queue) = pollster::block_on(chosen.request_device(&wgpu::DeviceDescriptor {
            label: Some("nyx-shared-gpu"),
            required_features,
            required_limits: limits,
            ..Default::default()
        }))
        .map_err(|e| GpuError::RequestDevice(e.to_string()))?;

        let ctx = Self::from_wgpu(device, queue, info);
        ctx.check_health()?;
        Ok(ctx)
    }

    /// Returns a process-wide cached [`GpuContext`] so repeated callers share one compiled shader
    /// module and command queue.
    pub fn shared() -> Result<Self, GpuError> {
        static GLOBAL: OnceLock<Result<GpuContext, GpuError>> = OnceLock::new();
        GLOBAL.get_or_init(Self::new).clone()
    }

    /// Wraps an existing `wgpu::Device` and `wgpu::Queue` (e.g. shared across crates) and compiles
    /// the linear-algebra WGSL pipelines on it, installing uncaptured-error and device-lost handlers.
    pub fn from_wgpu(device: wgpu::Device, queue: wgpu::Queue, mut info: GpuDeviceInfo) -> Self {
        let device_lost = Arc::new(AtomicBool::new(false));
        let fatal_error: Arc<Mutex<Option<String>>> = Arc::new(Mutex::new(None));
        {
            let err_slot = Arc::clone(&fatal_error);
            device.on_uncaptured_error(Arc::new(move |err: wgpu::Error| {
                let mut g = err_slot.lock().unwrap_or_else(|e| e.into_inner());
                if g.is_none() {
                    *g = Some(format!("{err}"));
                }
            }));
        }
        {
            let lost_flag = Arc::clone(&device_lost);
            let err_slot = Arc::clone(&fatal_error);
            device.set_device_lost_callback(move |reason, message| {
                lost_flag.store(true, Ordering::SeqCst);
                let mut g = err_slot.lock().unwrap_or_else(|e| e.into_inner());
                if g.is_none() {
                    *g = Some(format!("device lost ({reason:?}): {message}"));
                }
            });
        }
        let limits = device.limits();
        let timeout = gpu_timeout();
        let has_f64 = device.features().contains(wgpu::Features::SHADER_F64);
        info.supports_f64 = has_f64;
        #[cfg(feature = "gpu-linalg")]
        let linalg = super::gpu_linalg::GpuLinalgInner::init(&device, has_f64, &fatal_error);

        Self {
            inner: Arc::new(GpuContextInner {
                device,
                queue,
                info,
                limits,
                timeout,
                device_lost,
                fatal_error,
                fallback_warned: AtomicBool::new(false),
                #[cfg(feature = "gpu-linalg")]
                linalg,
            }),
        }
    }

    #[cfg(feature = "gpu-linalg")]
    #[inline]
    pub(super) fn inner(&self) -> &GpuContextInner {
        &self.inner
    }

    /// Adapter metadata for the active GPU device.
    #[inline]
    pub fn info(&self) -> &GpuDeviceInfo {
        &self.inner.info
    }

    /// Hardware limits reported by the active logical device.
    #[inline]
    pub fn limits(&self) -> &wgpu::Limits {
        &self.inner.limits
    }

    /// Configured GPU polling timeout (`NYX_GPU_TIMEOUT_S`, default `300`s).
    #[inline]
    pub fn timeout(&self) -> Duration {
        self.inner.timeout
    }

    /// True if the `wgpu` device-lost callback has fired.
    #[inline]
    pub fn is_device_lost(&self) -> bool {
        self.inner.device_lost.load(Ordering::SeqCst)
    }

    /// Most recent uncaptured/device-lost error message recorded on this context, if any.
    pub fn last_error(&self) -> Option<String> {
        self.inner
            .fatal_error
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .clone()
    }

    /// Records a non-fatal-to-process GPU error message so subsequent ops cleanly return `Err`.
    pub fn record_error(&self, msg: impl Into<String>) {
        let mut g = self
            .inner
            .fatal_error
            .lock()
            .unwrap_or_else(|e| e.into_inner());
        if g.is_none() {
            *g = Some(msg.into());
        }
    }

    /// Emits a structured fallback warning via `crate::progress::note` and records the GPU failure reason.
    pub fn record_fallback_warning(&self, op: &str, reason: &str) {
        self.record_error(format!("{op}: {reason}"));
        if !self.inner.fallback_warned.swap(true, Ordering::SeqCst) {
            crate::progress::note(format!("gpu_fallback_to_cpu: {op}: {reason}"));
        }
    }

    /// Verifies the device has not been lost or suffered an uncaptured error.
    pub fn check_health(&self) -> Result<(), GpuError> {
        if self.inner.device_lost.load(Ordering::SeqCst) {
            let msg = self
                .last_error()
                .unwrap_or_else(|| "wgpu device lost".to_string());
            return Err(GpuError::DeviceLost(msg));
        }
        if let Some(msg) = self.last_error() {
            return Err(GpuError::Uncaptured(msg));
        }
        Ok(())
    }

    /// Executes `f` inside `OutOfMemory`/`Validation`/`Internal` `wgpu` error scopes.
    pub fn with_error_scope<R>(&self, f: impl FnOnce() -> R) -> Result<R, GpuError> {
        self.check_health()?;
        let guards = push_error_scopes(&self.inner.device);
        let out = f();
        if let Err(err) = pop_error_scopes(guards) {
            self.record_error(err.clone());
            return Err(GpuError::Uncaptured(err));
        }
        self.check_health()?;
        Ok(out)
    }

    /// Computes a checked 256-thread 2D workgroup grid `(gx, gy, wg_stride)` respecting
    /// `limits.max_compute_workgroups_per_dimension.min(65_535)` and `u32` item bounds.
    pub fn grid_256(&self, n_items: usize) -> Result<(u32, u32, u32), GpuError> {
        let _ = u32::try_from(n_items)
            .map_err(|_| GpuError::LimitExceeded(format!("item count {n_items} overflows u32")))?;
        workgroup_grid_256_checked(
            n_items,
            self.inner.limits.max_compute_workgroups_per_dimension,
        )
    }

    /// Allocates a buffer after validating hardware limits and wrapping creation in error scopes.
    pub fn create_buffer_checked(
        &self,
        label: &str,
        size: u64,
        usage: wgpu::BufferUsages,
    ) -> Result<wgpu::Buffer, GpuError> {
        let bind_limit = if usage.contains(wgpu::BufferUsages::STORAGE) {
            self.inner.limits.max_storage_buffer_binding_size
        } else if usage.contains(wgpu::BufferUsages::UNIFORM) {
            self.inner.limits.max_uniform_buffer_binding_size
        } else {
            0
        };
        validate_gpu_buffer_limits(label, size, self.inner.limits.max_buffer_size, bind_limit)?;
        self.with_error_scope(|| {
            self.inner.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some(label),
                size,
                usage,
                mapped_at_creation: false,
            })
        })
    }

    /// Allocates an initialized buffer after validating hardware limits and wrapping creation in error scopes.
    pub fn create_buffer_init_checked(
        &self,
        label: &str,
        contents: &[u8],
        usage: wgpu::BufferUsages,
    ) -> Result<wgpu::Buffer, GpuError> {
        let size = u64::try_from(contents.len()).map_err(|_| {
            GpuError::LimitExceeded(format!("buffer '{label}' byte length overflows u64"))
        })?;
        let bind_limit = if usage.contains(wgpu::BufferUsages::STORAGE) {
            self.inner.limits.max_storage_buffer_binding_size
        } else if usage.contains(wgpu::BufferUsages::UNIFORM) {
            self.inner.limits.max_uniform_buffer_binding_size
        } else {
            0
        };
        validate_gpu_buffer_limits(label, size, self.inner.limits.max_buffer_size, bind_limit)?;
        self.with_error_scope(|| {
            self.inner
                .device
                .create_buffer_init(&wgpu::util::BufferInitDescriptor {
                    label: Some(label),
                    contents,
                    usage,
                })
        })
    }

    #[cfg(feature = "gpu-linalg")]
    pub(super) fn submit_checked(
        &self,
        cmd: wgpu::CommandBuffer,
    ) -> Result<wgpu::SubmissionIndex, GpuError> {
        self.with_error_scope(|| self.inner.queue.submit(Some(cmd)))
    }

    /// Polls a `map_async` receiver using `250 ms` `PollType::Wait` slices until completion,
    /// `progress::is_cancelled()`, device lost/uncaptured error, or `NYX_GPU_TIMEOUT_S`.
    pub fn poll_map<T>(&self, rx: &mpsc::Receiver<T>) -> Result<T, GpuError> {
        poll_map_with_timeout(&self.inner.device, self.inner.timeout, rx, || {
            self.check_health()
        })
    }

    /// True when this logical GPU device supports native IEEE-754 `f64` shaders (`SHADER_F64`).
    #[inline]
    pub fn supports_f64(&self) -> bool {
        self.inner.info.supports_f64
    }

    /// Underlying `wgpu::Device` handle for sharing across physics crates (e.g. `nyx-ems`).
    #[inline]
    pub fn wgpu_device(&self) -> &wgpu::Device {
        &self.inner.device
    }

    /// Underlying `wgpu::Queue` handle for sharing across physics crates (e.g. `nyx-ems`).
    #[inline]
    pub fn wgpu_queue(&self) -> &wgpu::Queue {
        &self.inner.queue
    }
}

#[cfg(test)]
mod sec20_sec21_tests {
    use super::*;

    #[test]
    fn sec20_checked_workgroup_grid_respects_2d_tiling_and_u32_limits() {
        assert_eq!(checked_workgroup_grid(0, 256, 65_535).unwrap(), (1, 1));
        assert_eq!(checked_workgroup_grid(256, 256, 65_535).unwrap(), (1, 1));
        assert_eq!(
            checked_workgroup_grid(65_535 * 256, 256, 65_535).unwrap(),
            (65_535, 1)
        );

        // > 65_535 workgroups triggers 2D tiling (gx = 65_535, gy = 2)
        assert_eq!(
            checked_workgroup_grid(65_535 * 256 + 1, 256, 65_535).unwrap(),
            (65_535, 2)
        );

        // > u32::MAX invocations also tiles cleanly in 2D without u32 truncation
        let n_over_u32 = u64::from(u32::MAX) + 1;
        assert_eq!(
            checked_workgroup_grid(n_over_u32, 256, 65_535).unwrap(),
            (65_535, 257)
        );

        // Restrictive adapter limit < 65_535 is respected per axis
        assert_eq!(
            checked_workgroup_grid(4_096 * 64 + 1, 64, 4_096).unwrap(),
            (4_096, 2)
        );

        // Overflowing 2D tile limit (cap^2 * wg) returns Err(LimitExceeded) cleanly
        let over_2d = 65_535u64 * 65_535u64 * 256u64 + 1;
        assert!(matches!(
            checked_workgroup_grid(over_2d, 256, 65_535),
            Err(GpuError::LimitExceeded(_))
        ));
        assert!(matches!(
            checked_workgroup_grid(100, 0, 65_535),
            Err(GpuError::InvalidArgument(_))
        ));
        assert!(matches!(
            checked_workgroup_grid(100, 64, 0),
            Err(GpuError::LimitExceeded(_))
        ));
    }

    #[test]
    fn sec20_buffer_limits_and_timeout_config() {
        assert_eq!(parse_gpu_timeout_s(None), 300);
        assert_eq!(parse_gpu_timeout_s(Some("")), 300);
        assert_eq!(parse_gpu_timeout_s(Some("0")), 300);
        assert_eq!(parse_gpu_timeout_s(Some("abc")), 300);
        assert_eq!(parse_gpu_timeout_s(Some("45")), 45);

        assert!(validate_gpu_buffer_limits("ok", 1024, 2048, 1024).is_ok());
        assert!(matches!(
            validate_gpu_buffer_limits("too_big_buf", 4096, 2048, 4096),
            Err(GpuError::LimitExceeded(_))
        ));
        assert!(matches!(
            validate_gpu_buffer_limits("too_big_bind", 2048, 4096, 1024),
            Err(GpuError::LimitExceeded(_))
        ));
        assert!(matches!(
            checked_elem_bytes(usize::MAX, 16),
            Err(GpuError::LimitExceeded(_))
        ));
    }

    #[test]
    fn sec21_adapter_env_precedence_and_no_adapter() {
        // Strict precedence: NYX_GPU_ADAPTER > CUDA_VISIBLE_DEVICES > ROCR_VISIBLE_DEVICES > HIP_VISIBLE_DEVICES
        assert_eq!(
            resolve_adapter_selector_from(Some("1"), Some("0"), Some("0"), Some("0")),
            ("NYX_GPU_ADAPTER", AdapterSelector::Index(1))
        );
        assert_eq!(
            resolve_adapter_selector_from(None, Some("2"), Some("0"), Some("0")),
            ("CUDA_VISIBLE_DEVICES", AdapterSelector::Index(2))
        );
        assert_eq!(
            resolve_adapter_selector_from(None, None, Some("1"), Some("0")),
            ("ROCR_VISIBLE_DEVICES", AdapterSelector::Index(1))
        );
        assert_eq!(
            resolve_adapter_selector_from(None, None, None, Some("0")),
            ("HIP_VISIBLE_DEVICES", AdapterSelector::Index(0))
        );
        assert_eq!(
            resolve_adapter_selector_from(None, None, None, None),
            ("NONE", AdapterSelector::Auto)
        );

        // NoAdapter cases: "", "-1", "NoDevFiles", case-insensitive "none"
        for dis in ["", "   ", "-1", "NoDevFiles", "none", "NONE", "None"] {
            let (_src, sel) = resolve_adapter_selector_from(None, Some(dis), Some("0"), None);
            assert_eq!(sel, AdapterSelector::NoneRequested, "failed for '{dis}'");
            assert_eq!(
                select_adapter_candidate(&sel, &[]),
                Err(GpuError::NoAdapter)
            );
        }

        // Higher-precedence empty CUDA_VISIBLE_DEVICES beats lower-precedence ROCR_VISIBLE_DEVICES="0"
        let (_s, sel_empty_cuda) = resolve_adapter_selector_from(None, Some(""), Some("0"), None);
        assert_eq!(sel_empty_cuda, AdapterSelector::NoneRequested);

        let candidates = vec![
            AdapterCandidate {
                index_in_slice: 0,
                name: "iGPU".into(),
                vendor: 0x8086,
                device: 0x1,
                device_pci_bus_id: "0000:00:02.0".into(),
                uuid: None,
                is_vulkan: true,
                priority: 340,
            },
            AdapterCandidate {
                index_in_slice: 1,
                name: "NVIDIA RTX".into(),
                vendor: 0x10de,
                device: 0x2684,
                device_pci_bus_id: "0000:01:00.0".into(),
                uuid: Some("GPU-11111111-2222-3333-4444-555555555555".into()),
                is_vulkan: false,
                priority: 410,
            },
            AdapterCandidate {
                index_in_slice: 2,
                name: "NVIDIA RTX".into(),
                vendor: 0x10de,
                device: 0x2684,
                device_pci_bus_id: "0000:01:00.0".into(),
                uuid: Some("GPU-11111111-2222-3333-4444-555555555555".into()),
                is_vulkan: true,
                priority: 440,
            },
        ];

        assert_eq!(
            select_adapter_candidate(&AdapterSelector::Auto, &candidates).unwrap(),
            2
        );
        assert_eq!(
            select_adapter_candidate(&AdapterSelector::Index(0), &candidates).unwrap(),
            0
        );
        assert_eq!(
            select_adapter_candidate(&AdapterSelector::Index(1), &candidates).unwrap(),
            2
        );
        assert_eq!(
            select_adapter_candidate(&AdapterSelector::Index(2), &candidates),
            Err(GpuError::NoAdapter)
        );

        let (_s, sel_uuid) = resolve_adapter_selector_from(
            None,
            Some("GPU-11111111-2222-3333-4444-555555555555"),
            None,
            None,
        );
        assert_eq!(select_adapter_candidate(&sel_uuid, &candidates).unwrap(), 2);
    }

    #[test]
    fn sec21_ewma_tdr_sub_batch_controller() {
        let mut ctrl = TdrSubBatchController::new();
        assert_eq!(ctrl.divisor(), 2);
        assert_eq!(ctrl.sub_batch_steps(40), 20);
        assert!(TDR_DIVISORS.contains(&ctrl.divisor()));

        ctrl.record_sample_ms(20.0, 20);
        assert_eq!(ctrl.divisor(), 1);
        assert_eq!(ctrl.sub_batch_steps(40), 40);

        for _ in 0..4 {
            ctrl.record_sample_ms(600.0, ctrl.sub_batch_steps(40));
            assert!(TDR_DIVISORS.contains(&ctrl.divisor()));
        }
        assert!(
            ctrl.divisor() >= 4,
            "expected divisor >= 4 under 600ms load, got {}",
            ctrl.divisor()
        );

        let mut spike_ctrl = TdrSubBatchController::new();
        spike_ctrl.record_sample_ms(1_800.0, 20);
        assert!(
            spike_ctrl.divisor() >= 8,
            "expected divisor >= 8 after 1800ms spike, got {}",
            spike_ctrl.divisor()
        );
        assert_eq!(40 % spike_ctrl.divisor(), 0);
    }
}
