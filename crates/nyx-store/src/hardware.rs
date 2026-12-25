// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Lightweight pure-Rust OS hardware topology and memory probing.
//!
//! Runs in `< 2 ms` with zero C `-sys` or GPU dependencies so `nyx-install`, `nyx-engine`,
//! `nyx-mcp`, and `nyx` share a single authoritative host hardware snapshot.

use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;
use std::path::Path;

/// Detected system power source when available from the OS.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum PowerSource {
    Ac,
    Battery,
    #[default]
    Unknown,
}

impl PowerSource {
    pub fn as_str(self) -> &'static str {
        match self {
            PowerSource::Ac => "ac",
            PowerSource::Battery => "battery",
            PowerSource::Unknown => "unknown",
        }
    }
}

/// Instantaneous host hardware topology and memory snapshot.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct HardwareSnapshot {
    pub os: String,
    pub arch: String,
    pub logical_cpus: usize,
    pub physical_cores: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub perf_cores: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub eff_cores: Option<usize>,
    #[serde(default)]
    pub is_hybrid: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub l2_cache_bytes: Option<u64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub l3_cache_bytes: Option<u64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub l3_domain_cores: Option<usize>,
    pub numa_nodes: usize,
    pub total_ram_bytes: u64,
    pub avail_ram_bytes: u64,
    #[serde(default)]
    pub power_source: PowerSource,
    pub fingerprint: String,
}

impl Default for HardwareSnapshot {
    fn default() -> Self {
        let os = std::env::consts::OS.to_string();
        let arch = std::env::consts::ARCH.to_string();
        let logical = std::thread::available_parallelism()
            .map(std::num::NonZeroUsize::get)
            .unwrap_or(1)
            .max(1);
        let fingerprint = compute_hardware_fingerprint(&os, &arch, logical, None, None, logical, 0);
        Self {
            os,
            arch,
            logical_cpus: logical,
            physical_cores: logical,
            perf_cores: None,
            eff_cores: None,
            is_hybrid: false,
            l2_cache_bytes: None,
            l3_cache_bytes: None,
            l3_domain_cores: None,
            numa_nodes: 1,
            total_ram_bytes: 0,
            avail_ram_bytes: 0,
            power_source: PowerSource::Unknown,
            fingerprint,
        }
    }
}

/// Computes a stable BLAKE3 hardware fingerprint for cache invalidation on CPU/RAM changes.
pub(crate) fn compute_hardware_fingerprint(
    os: &str,
    arch: &str,
    physical_cores: usize,
    perf_cores: Option<usize>,
    eff_cores: Option<usize>,
    logical_cpus: usize,
    total_ram_bytes: u64,
) -> String {
    let total_ram_gib = (total_ram_bytes as f64 / (1024.0 * 1024.0 * 1024.0)).round() as u64;
    let payload = format!(
        "v1|{os}|{arch}|phys={physical_cores}|p={}|e={}|log={logical_cpus}|ram_gib={total_ram_gib}",
        perf_cores.unwrap_or(0),
        eff_cores.unwrap_or(0),
    );
    blake3::hash(payload.as_bytes()).to_hex()[..32].to_string()
}

/// Parses a Linux kernel cpulist such as `"0-5,8,10-11"` into sorted distinct CPU indices.
#[cfg_attr(not(any(target_os = "linux", test)), allow(dead_code))]
pub(crate) fn parse_cpulist(spec: &str) -> Vec<usize> {
    let mut out = BTreeSet::new();
    for part in spec.trim().split(',') {
        let p = part.trim();
        if p.is_empty() {
            continue;
        }
        if let Some((a_s, b_s)) = p.split_once('-') {
            if let (Ok(a), Ok(b)) = (a_s.trim().parse::<usize>(), b_s.trim().parse::<usize>()) {
                let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
                // Guard against absurd synthetic spans.
                if hi.saturating_sub(lo) <= 16_384 {
                    for id in lo..=hi {
                        out.insert(id);
                    }
                }
            }
        } else if let Ok(id) = p.parse::<usize>() {
            out.insert(id);
        }
    }
    out.into_iter().collect()
}

/// Parses a Linux sysfs cache size string like `"512K"` or `"24M"` into bytes.
#[cfg_attr(not(any(target_os = "linux", test)), allow(dead_code))]
pub(crate) fn parse_cache_size_bytes(spec: &str) -> Option<u64> {
    let t = spec.trim();
    if t.is_empty() {
        return None;
    }
    let split = t.find(|c: char| !c.is_ascii_digit()).unwrap_or(t.len());
    let num: u64 = t[..split].parse().ok()?;
    let unit = t[split..].trim();
    let mult = match unit {
        "" => 1u64,
        "K" | "k" | "KiB" => 1024,
        "M" | "m" | "MiB" => 1024 * 1024,
        "G" | "g" | "GiB" => 1024 * 1024 * 1024,
        _ => return None,
    };
    num.checked_mul(mult)
}

/// Parses `/proc/meminfo` returning `(total_bytes, available_bytes)`.
#[cfg_attr(not(any(target_os = "linux", test)), allow(dead_code))]
pub(crate) fn parse_linux_meminfo(text: &str) -> Option<(u64, u64)> {
    let kb = |key: &str| -> Option<u64> {
        text.lines()
            .find(|l| l.starts_with(key))?
            .split_whitespace()
            .nth(1)?
            .parse::<u64>()
            .ok()
            .map(|k| k.saturating_mul(1024))
    };
    Some((kb("MemTotal:")?, kb("MemAvailable:")?))
}

/// Given per-physical-core efficiency scores (`EfficiencyClass` on Windows or `cpu_capacity` on ARM),
/// classifies `(is_hybrid, perf_cores, eff_cores)` using the relative maximum rather than a magic constant.
#[cfg_attr(not(any(windows, target_os = "linux", test)), allow(dead_code))]
pub(crate) fn classify_efficiency_classes(classes: &[u32]) -> (bool, Option<usize>, Option<usize>) {
    if classes.is_empty() {
        return (false, None, None);
    }
    let min_c = *classes.iter().min().unwrap_or(&0);
    let max_c = *classes.iter().max().unwrap_or(&0);
    if max_c <= min_c {
        return (false, None, None);
    }
    let perf = classes.iter().filter(|&&c| c == max_c).count().max(1);
    let eff = classes.len().saturating_sub(perf);
    (true, Some(perf), Some(eff))
}

/// Probes host CPU topology, cache hierarchy, NUMA nodes, physical RAM, and power state.
pub fn probe_hardware() -> HardwareSnapshot {
    let fallback_logical = std::thread::available_parallelism()
        .map(std::num::NonZeroUsize::get)
        .unwrap_or(1)
        .max(1);
    let mut snap = HardwareSnapshot {
        os: std::env::consts::OS.to_string(),
        arch: std::env::consts::ARCH.to_string(),
        logical_cpus: fallback_logical,
        physical_cores: fallback_logical,
        perf_cores: None,
        eff_cores: None,
        is_hybrid: false,
        l2_cache_bytes: None,
        l3_cache_bytes: None,
        l3_domain_cores: None,
        numa_nodes: 1,
        total_ram_bytes: 0,
        avail_ram_bytes: 0,
        power_source: PowerSource::Unknown,
        fingerprint: String::new(),
    };

    #[cfg(windows)]
    probe_windows(&mut snap);

    #[cfg(target_os = "linux")]
    probe_linux(&mut snap);

    #[cfg(target_os = "macos")]
    probe_macos(&mut snap);

    snap.logical_cpus = snap.logical_cpus.max(1);
    snap.physical_cores = snap.physical_cores.max(1).min(snap.logical_cpus);
    if snap.is_hybrid {
        if let Some(p) = snap.perf_cores {
            let p = p.max(1).min(snap.physical_cores);
            snap.perf_cores = Some(p);
            snap.eff_cores = Some(snap.physical_cores.saturating_sub(p));
        } else {
            snap.is_hybrid = false;
            snap.eff_cores = None;
        }
    }
    snap.numa_nodes = snap.numa_nodes.max(1);
    snap.fingerprint = compute_hardware_fingerprint(
        &snap.os,
        &snap.arch,
        snap.physical_cores,
        snap.perf_cores,
        snap.eff_cores,
        snap.logical_cpus,
        snap.total_ram_bytes,
    );
    snap
}

/// Formats a concise plain-English hardware summary suitable for GUI labels and CLI output.
pub fn format_hardware_summary(hw: &HardwareSnapshot) -> String {
    let core_part = if hw.is_hybrid {
        match (hw.perf_cores, hw.eff_cores) {
            (Some(p), Some(e)) => format!(
                "{} CPU cores ({p} performance, {e} efficiency)",
                hw.physical_cores
            ),
            _ => format!("{} CPU cores", hw.physical_cores),
        }
    } else if hw.logical_cpus > hw.physical_cores {
        format!(
            "{} CPU cores ({} threads)",
            hw.physical_cores, hw.logical_cpus
        )
    } else {
        format!("{} CPU cores", hw.physical_cores)
    };
    if hw.total_ram_bytes > 0 {
        let gib = (hw.total_ram_bytes as f64) / (1024.0 * 1024.0 * 1024.0);
        if gib >= 10.0 {
            format!("{core_part} · {:.0} GB RAM", gib.round())
        } else {
            format!("{core_part} · {gib:.1} GB RAM")
        }
    } else {
        core_part
    }
}

/// Checks if running inside a generic CI environment (`CI=true|1`).
pub fn is_ci_env() -> bool {
    std::env::var("CI")
        .ok()
        .is_some_and(|v| matches!(v.trim(), "1" | "true" | "TRUE" | "yes" | "YES"))
}

#[allow(dead_code)]
fn normalize_cgroup_rel(rel: &str) -> Vec<&str> {
    Path::new(rel.trim().trim_start_matches('/'))
        .components()
        .filter_map(|c| match c {
            std::path::Component::Normal(s) => s.to_str(),
            _ => None,
        })
        .collect()
}

#[cfg(windows)]
fn probe_windows(snap: &mut HardwareSnapshot) {
    use std::ffi::c_void;

    const RELATION_PROCESSOR_CORE: u32 = 0;
    const RELATION_NUMA_NODE: u32 = 1;
    const RELATION_CACHE: u32 = 2;
    const ERROR_INSUFFICIENT_BUFFER: i32 = 122;

    #[repr(C)]
    #[derive(Clone, Copy)]
    struct GroupAffinity {
        mask: usize,
        group: u16,
        reserved: [u16; 3],
    }

    #[repr(C)]
    struct EntryHeader {
        relationship: u32,
        size: u32,
    }

    #[repr(C)]
    struct ProcessorRelHead {
        flags: u8,
        efficiency_class: u8,
        reserved: [u8; 20],
        group_count: u16,
    }

    #[repr(C)]
    struct CacheRelHead {
        level: u8,
        associativity: u8,
        line_size: u16,
        cache_size: u32,
        cache_type: u32,
        reserved: [u8; 18],
        group_count: u16,
    }

    #[repr(C)]
    struct MemStatus {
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

    #[repr(C)]
    struct PowerStatus {
        ac_line_status: u8,
        battery_flag: u8,
        battery_life_percent: u8,
        system_status_flag: u8,
        battery_life_time: u32,
        battery_full_life_time: u32,
    }

    #[link(name = "kernel32")]
    extern "system" {
        fn GetLogicalProcessorInformationEx(
            relationship_type: u32,
            buffer: *mut c_void,
            returned_length: *mut u32,
        ) -> i32;
        fn GetLastError() -> i32;
        fn GlobalMemoryStatusEx(status: *mut MemStatus) -> i32;
        fn GetSystemPowerStatus(status: *mut PowerStatus) -> i32;
    }

    let query_rel = |rel: u32| -> Option<Vec<u8>> {
        let mut len: u32 = 0;
        // SAFETY: passing null buffer with `len = 0` queries the required buffer size.
        let ok = unsafe { GetLogicalProcessorInformationEx(rel, std::ptr::null_mut(), &mut len) };
        if ok != 0 || len == 0 {
            return None;
        }
        // SAFETY: `GetLastError` takes no args.
        if unsafe { GetLastError() } != ERROR_INSUFFICIENT_BUFFER {
            return None;
        }
        let mut buf = vec![0u8; len as usize];
        // SAFETY: `buf` is uniquely owned and `len` matches `buf.len()`.
        let ok2 =
            unsafe { GetLogicalProcessorInformationEx(rel, buf.as_mut_ptr().cast(), &mut len) };
        if ok2 == 0 {
            return None;
        }
        buf.truncate(len as usize);
        Some(buf)
    };

    // 1. Processor cores + EfficiencyClass across ALL processor groups (>64 CPUs supported).
    let mut core_to_phys_index: std::collections::BTreeMap<(u16, usize), usize> =
        std::collections::BTreeMap::new();
    let mut core_eff_classes: Vec<u32> = Vec::new();
    let mut total_logical_from_cores = 0usize;

    if let Some(buf) = query_rel(RELATION_PROCESSOR_CORE) {
        let mut offset = 0usize;
        while offset + std::mem::size_of::<EntryHeader>() <= buf.len() {
            // SAFETY: `offset + size_of::<EntryHeader> <= buf.len()`, read unaligned safely.
            let hdr =
                unsafe { std::ptr::read_unaligned(buf.as_ptr().add(offset).cast::<EntryHeader>()) };
            let size = hdr.size as usize;
            if size < std::mem::size_of::<EntryHeader>() + std::mem::size_of::<ProcessorRelHead>()
                || offset + size > buf.len()
            {
                break;
            }
            if hdr.relationship == RELATION_PROCESSOR_CORE {
                let rel_ptr = unsafe {
                    buf.as_ptr()
                        .add(offset + std::mem::size_of::<EntryHeader>())
                };
                // SAFETY: bounded above by `size`.
                let pre = unsafe { std::ptr::read_unaligned(rel_ptr.cast::<ProcessorRelHead>()) };
                let groups_off = offset
                    + std::mem::size_of::<EntryHeader>()
                    + std::mem::size_of::<ProcessorRelHead>();
                let ga_size = std::mem::size_of::<GroupAffinity>();
                let gcount = pre.group_count as usize;
                let max_groups = (offset + size).saturating_sub(groups_off) / ga_size;
                let count = gcount.min(max_groups);
                let core_idx = core_eff_classes.len();
                core_eff_classes.push(pre.efficiency_class as u32);
                for g in 0..count {
                    // SAFETY: within `offset + size <= buf.len()`.
                    let ga = unsafe {
                        std::ptr::read_unaligned(
                            buf.as_ptr()
                                .add(groups_off + g * ga_size)
                                .cast::<GroupAffinity>(),
                        )
                    };
                    let bits = ga.mask.count_ones() as usize;
                    total_logical_from_cores += bits;
                    for bit in 0..usize::BITS as usize {
                        if (ga.mask & (1usize << bit)) != 0 {
                            core_to_phys_index.insert((ga.group, bit), core_idx);
                        }
                    }
                }
            }
            offset += size;
        }
    }

    if !core_eff_classes.is_empty() {
        snap.physical_cores = core_eff_classes.len();
        if total_logical_from_cores > 0 {
            snap.logical_cpus = total_logical_from_cores;
        }
        let (is_hybrid, p, e) = classify_efficiency_classes(&core_eff_classes);
        snap.is_hybrid = is_hybrid;
        snap.perf_cores = p;
        snap.eff_cores = e;
    }

    // 2. Cache hierarchy (L2 & shared L3 domain cores).
    if let Some(buf) = query_rel(RELATION_CACHE) {
        let mut l2_best: Option<u64> = None;
        let mut l3_best: Option<u64> = None;
        let mut max_l3_cores: usize = 0;
        let mut offset = 0usize;
        while offset + std::mem::size_of::<EntryHeader>() <= buf.len() {
            // SAFETY: checked bounds.
            let hdr =
                unsafe { std::ptr::read_unaligned(buf.as_ptr().add(offset).cast::<EntryHeader>()) };
            let size = hdr.size as usize;
            if size < std::mem::size_of::<EntryHeader>() + std::mem::size_of::<CacheRelHead>()
                || offset + size > buf.len()
            {
                break;
            }
            if hdr.relationship == RELATION_CACHE {
                let rel_ptr = unsafe {
                    buf.as_ptr()
                        .add(offset + std::mem::size_of::<EntryHeader>())
                };
                // SAFETY: checked bounds.
                let cache = unsafe { std::ptr::read_unaligned(rel_ptr.cast::<CacheRelHead>()) };
                // CacheType: 0 = Unified, 2 = Data
                if matches!(cache.cache_type, 0 | 2) && cache.cache_size > 0 {
                    let bytes = cache.cache_size as u64;
                    if cache.level == 2 {
                        l2_best = Some(l2_best.map_or(bytes, |b| b.max(bytes)));
                    } else if cache.level == 3 {
                        l3_best = Some(l3_best.map_or(bytes, |b| b.max(bytes)));
                        let groups_off = offset
                            + std::mem::size_of::<EntryHeader>()
                            + std::mem::size_of::<CacheRelHead>();
                        let ga_size = std::mem::size_of::<GroupAffinity>();
                        let max_groups = (offset + size).saturating_sub(groups_off) / ga_size;
                        let count = (cache.group_count as usize).max(1).min(max_groups);
                        let mut shared_phys = BTreeSet::new();
                        let mut shared_logical = 0usize;
                        for g in 0..count {
                            // SAFETY: within `offset + size <= buf.len()`.
                            let ga = unsafe {
                                std::ptr::read_unaligned(
                                    buf.as_ptr()
                                        .add(groups_off + g * ga_size)
                                        .cast::<GroupAffinity>(),
                                )
                            };
                            shared_logical += ga.mask.count_ones() as usize;
                            for bit in 0..usize::BITS as usize {
                                if (ga.mask & (1usize << bit)) != 0 {
                                    if let Some(&pidx) = core_to_phys_index.get(&(ga.group, bit)) {
                                        shared_phys.insert(pidx);
                                    }
                                }
                            }
                        }
                        let domain = if !shared_phys.is_empty() {
                            shared_phys.len()
                        } else {
                            shared_logical
                        };
                        max_l3_cores = max_l3_cores.max(domain);
                    }
                }
            }
            offset += size;
        }
        snap.l2_cache_bytes = l2_best;
        snap.l3_cache_bytes = l3_best;
        if max_l3_cores > 0 {
            snap.l3_domain_cores = Some(max_l3_cores);
        }
    }

    // 3. NUMA nodes.
    if let Some(buf) = query_rel(RELATION_NUMA_NODE) {
        let mut nodes = 0usize;
        let mut offset = 0usize;
        while offset + std::mem::size_of::<EntryHeader>() <= buf.len() {
            // SAFETY: checked bounds.
            let hdr =
                unsafe { std::ptr::read_unaligned(buf.as_ptr().add(offset).cast::<EntryHeader>()) };
            let size = hdr.size as usize;
            if size < std::mem::size_of::<EntryHeader>() || offset + size > buf.len() {
                break;
            }
            if hdr.relationship == RELATION_NUMA_NODE {
                nodes += 1;
            }
            offset += size;
        }
        if nodes > 0 {
            snap.numa_nodes = nodes;
        }
    }

    // 4. Memory.
    let mut ms = MemStatus {
        length: std::mem::size_of::<MemStatus>() as u32,
        memory_load: 0,
        total_phys: 0,
        avail_phys: 0,
        total_page_file: 0,
        avail_page_file: 0,
        total_virtual: 0,
        avail_virtual: 0,
        avail_extended_virtual: 0,
    };
    // SAFETY: correctly initialized length field outliving the call.
    if unsafe { GlobalMemoryStatusEx(&mut ms) } != 0 {
        snap.total_ram_bytes = ms.total_phys;
        snap.avail_ram_bytes = ms.avail_phys;
    }

    // 5. Power status.
    let mut ps = PowerStatus {
        ac_line_status: 255,
        battery_flag: 0,
        battery_life_percent: 255,
        system_status_flag: 0,
        battery_life_time: 0,
        battery_full_life_time: 0,
    };
    // SAFETY: `PowerStatus` outlives call.
    if unsafe { GetSystemPowerStatus(&mut ps) } != 0 {
        snap.power_source = match ps.ac_line_status {
            1 => PowerSource::Ac,
            0 => PowerSource::Battery,
            _ => PowerSource::Unknown,
        };
    }
}

#[cfg(target_os = "linux")]
fn probe_linux(snap: &mut HardwareSnapshot) {
    let cpu_root = Path::new("/sys/devices/system/cpu");
    let mut online_cpus: Vec<usize> = std::fs::read_to_string(cpu_root.join("online"))
        .ok()
        .map(|s| parse_cpulist(&s))
        .unwrap_or_default();
    if online_cpus.is_empty() {
        online_cpus = (0..snap.logical_cpus).collect();
    } else {
        snap.logical_cpus = online_cpus.len();
    }

    let mut phys_pairs: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut cpu_to_core: std::collections::BTreeMap<usize, (usize, usize)> =
        std::collections::BTreeMap::new();
    for &cpu in &online_cpus {
        let topo = cpu_root.join(format!("cpu{cpu}/topology"));
        let pkg = std::fs::read_to_string(topo.join("physical_package_id"))
            .ok()
            .and_then(|s| s.trim().parse::<usize>().ok())
            .unwrap_or(0);
        let core = std::fs::read_to_string(topo.join("core_id"))
            .ok()
            .and_then(|s| s.trim().parse::<usize>().ok())
            .unwrap_or(cpu);
        phys_pairs.insert((pkg, core));
        cpu_to_core.insert(cpu, (pkg, core));
    }
    if !phys_pairs.is_empty() {
        snap.physical_cores = phys_pairs.len();
    }

    // x86 Intel hybrid detection via sysfs PMU cpulists.
    let p_cpus_str = std::fs::read_to_string("/sys/devices/cpu_core/cpus").ok();
    let e_cpus_str = std::fs::read_to_string("/sys/devices/cpu_atom/cpus").ok();
    if let (Some(ps), Some(es)) = (p_cpus_str.as_deref(), e_cpus_str.as_deref()) {
        let p_phys: BTreeSet<(usize, usize)> = parse_cpulist(ps)
            .into_iter()
            .filter_map(|c| cpu_to_core.get(&c).copied())
            .collect();
        let e_phys: BTreeSet<(usize, usize)> = parse_cpulist(es)
            .into_iter()
            .filter_map(|c| cpu_to_core.get(&c).copied())
            .collect();
        if !p_phys.is_empty() && !e_phys.is_empty() {
            snap.is_hybrid = true;
            snap.perf_cores = Some(p_phys.len());
            snap.eff_cores = Some(e_phys.len());
        }
    }

    // ARM big.LITTLE fallback via per-core `cpu_capacity`.
    if !snap.is_hybrid && !phys_pairs.is_empty() {
        let mut cap_by_core: std::collections::BTreeMap<(usize, usize), u32> =
            std::collections::BTreeMap::new();
        for (&cpu, &pair) in &cpu_to_core {
            if let Ok(text) =
                std::fs::read_to_string(cpu_root.join(format!("cpu{cpu}/cpu_capacity")))
            {
                if let Ok(cap) = text.trim().parse::<u32>() {
                    cap_by_core
                        .entry(pair)
                        .and_modify(|v| *v = (*v).max(cap))
                        .or_insert(cap);
                }
            }
        }
        if cap_by_core.len() == phys_pairs.len() {
            let classes: Vec<u32> = cap_by_core.values().copied().collect();
            let (hyb, p, e) = classify_efficiency_classes(&classes);
            if hyb {
                snap.is_hybrid = true;
                snap.perf_cores = p;
                snap.eff_cores = e;
            }
        }
    }

    // L2 & L3 cache size and L3 domain physical core count (captures AMD X3D / multi-CCX / NUMA).
    let mut l2_best: Option<u64> = None;
    let mut l3_best: Option<u64> = None;
    let mut l3_domain_max: usize = 0;
    for &cpu in &online_cpus {
        let cache_dir = cpu_root.join(format!("cpu{cpu}/cache"));
        if let Ok(rd) = std::fs::read_dir(&cache_dir) {
            for ent in rd.filter_map(Result::ok) {
                let p = ent.path();
                let level = std::fs::read_to_string(p.join("level"))
                    .ok()
                    .and_then(|s| s.trim().parse::<u8>().ok());
                let ctype = std::fs::read_to_string(p.join("type")).unwrap_or_default();
                if !matches!(ctype.trim(), "Unified" | "Data") {
                    continue;
                }
                let size_b = std::fs::read_to_string(p.join("size"))
                    .ok()
                    .and_then(|s| parse_cache_size_bytes(&s));
                if level == Some(2) {
                    if let Some(b) = size_b {
                        l2_best = Some(l2_best.map_or(b, |x| x.max(b)));
                    }
                } else if level == Some(3) {
                    if let Some(b) = size_b {
                        l3_best = Some(l3_best.map_or(b, |x| x.max(b)));
                    }
                    if let Ok(shared) = std::fs::read_to_string(p.join("shared_cpu_list")) {
                        let shared_phys: BTreeSet<(usize, usize)> = parse_cpulist(&shared)
                            .into_iter()
                            .filter_map(|c| cpu_to_core.get(&c).copied())
                            .collect();
                        if !shared_phys.is_empty() {
                            l3_domain_max = l3_domain_max.max(shared_phys.len());
                        }
                    }
                }
            }
        }
    }
    snap.l2_cache_bytes = l2_best;
    snap.l3_cache_bytes = l3_best;
    if l3_domain_max > 0 {
        snap.l3_domain_cores = Some(l3_domain_max);
    }

    if let Ok(nodes) = std::fs::read_to_string("/sys/devices/system/node/online") {
        let count = parse_cpulist(&nodes).len();
        if count > 0 {
            snap.numa_nodes = count;
        }
    }

    if let Ok(meminfo) = std::fs::read_to_string("/proc/meminfo") {
        if let Some((tot, avail)) = parse_linux_meminfo(&meminfo) {
            snap.total_ram_bytes = tot;
            snap.avail_ram_bytes = avail;
        }
    }

    if let Ok(rd) = std::fs::read_dir("/sys/class/power_supply") {
        let mut saw_ac = false;
        let mut any_online = false;
        for ent in rd.filter_map(Result::ok) {
            let p = ent.path();
            if std::fs::read_to_string(p.join("type"))
                .unwrap_or_default()
                .trim()
                == "Mains"
            {
                saw_ac = true;
                if std::fs::read_to_string(p.join("online"))
                    .unwrap_or_default()
                    .trim()
                    == "1"
                {
                    any_online = true;
                }
            }
        }
        if saw_ac {
            snap.power_source = if any_online {
                PowerSource::Ac
            } else {
                PowerSource::Battery
            };
        }
    }
}

#[cfg(target_os = "macos")]
fn probe_macos(snap: &mut HardwareSnapshot) {
    use std::ffi::{c_void, CString};

    extern "C" {
        fn sysctlbyname(
            name: *const i8,
            oldp: *mut c_void,
            oldlenp: *mut usize,
            newp: *const c_void,
            newlen: usize,
        ) -> i32;
    }

    fn sysctl_u64(name: &str) -> Option<u64> {
        let cname = CString::new(name).ok()?;
        let mut val: u64 = 0;
        let mut len = std::mem::size_of::<u64>();
        // SAFETY: valid CString pointer and properly sized output buffer.
        let rc = unsafe {
            sysctlbyname(
                cname.as_ptr(),
                (&raw mut val).cast(),
                &mut len,
                std::ptr::null(),
                0,
            )
        };
        if rc == 0 && len == std::mem::size_of::<u64>() {
            Some(val)
        } else {
            let mut val32: u32 = 0;
            let mut len32 = std::mem::size_of::<u32>();
            // SAFETY: valid CString pointer and 32-bit fallback output buffer.
            let rc32 = unsafe {
                sysctlbyname(
                    cname.as_ptr(),
                    (&raw mut val32).cast(),
                    &mut len32,
                    std::ptr::null(),
                    0,
                )
            };
            (rc32 == 0 && len32 == std::mem::size_of::<u32>()).then_some(val32 as u64)
        }
    }

    if let Some(n) = sysctl_u64("hw.logicalcpu").or_else(|| sysctl_u64("hw.ncpu")) {
        if n > 0 {
            snap.logical_cpus = n as usize;
        }
    }
    if let Some(n) = sysctl_u64("hw.physicalcpu") {
        if n > 0 {
            snap.physical_cores = n as usize;
        }
    }
    if let (Some(p), Some(e)) = (
        sysctl_u64("hw.perflevel0.physicalcpu"),
        sysctl_u64("hw.perflevel1.physicalcpu"),
    ) {
        if p > 0 && e > 0 {
            snap.is_hybrid = true;
            snap.perf_cores = Some(p as usize);
            snap.eff_cores = Some(e as usize);
        }
    }
    if let Some(b) = sysctl_u64("hw.l2cachesize") {
        if b > 0 {
            snap.l2_cache_bytes = Some(b);
        }
    }
    if let Some(b) = sysctl_u64("hw.l3cachesize") {
        if b > 0 {
            snap.l3_cache_bytes = Some(b);
        }
    }
    if let Some(ram) = sysctl_u64("hw.memsize") {
        snap.total_ram_bytes = ram;
        snap.avail_ram_bytes = ram / 2;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn probe_hardware_returns_sane_host_snapshot() {
        let hw = probe_hardware();
        assert!(hw.logical_cpus >= 1);
        assert!(hw.physical_cores >= 1);
        assert!(hw.physical_cores <= hw.logical_cpus);
        assert!(hw.numa_nodes >= 1);
        assert!(!hw.fingerprint.is_empty());
        let summary = format_hardware_summary(&hw);
        assert!(summary.contains("CPU cores"));
    }

    #[test]
    fn cpulist_and_cache_size_parsers_handle_ranges_and_units() {
        assert_eq!(parse_cpulist("0-3,6,8-9\n"), vec![0, 1, 2, 3, 6, 8, 9]);
        assert_eq!(parse_cpulist(""), Vec::<usize>::new());
        assert_eq!(parse_cache_size_bytes("512K\n"), Some(512 * 1024));
        assert_eq!(parse_cache_size_bytes("32M"), Some(32 * 1024 * 1024));
        assert_eq!(parse_cache_size_bytes("bad"), None);
    }

    #[test]
    fn linux_meminfo_and_efficiency_classification_work() {
        let sample = "MemTotal:       32768000 kB\nMemFree:         2000000 kB\nMemAvailable:   20480000 kB\n";
        assert_eq!(
            parse_linux_meminfo(sample),
            Some((32_768_000 * 1024, 20_480_000 * 1024))
        );

        // Symmetric CPU (all EfficiencyClass == 0) is NOT hybrid.
        assert_eq!(
            classify_efficiency_classes(&[0, 0, 0, 0]),
            (false, None, None)
        );
        // Intel/Apple hybrid (6 P-cores class 1 + 8 E-cores class 0).
        let mut hybrid = vec![1; 6];
        hybrid.extend(vec![0; 8]);
        assert_eq!(
            classify_efficiency_classes(&hybrid),
            (true, Some(6), Some(8))
        );
        // 3-tier heterogeneous ARM/mobile (2 prime + 4 perf + 2 eff -> top tier = 2, rest = 6).
        assert_eq!(
            classify_efficiency_classes(&[2, 2, 1, 1, 1, 1, 0, 0]),
            (true, Some(2), Some(6))
        );
    }
}
