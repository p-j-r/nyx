// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Hardware-aware compute profile preferences and deterministic thread/concurrency plan derivation.
//!
//! Strictly pure data + derivation logic (`nyx-store` stays a zero-workspace-dep leaf crate).
//! Live OS topology comes from [`crate::hardware::probe_hardware`]; user intent lives in `config.json`.

use crate::hardware::{probe_hardware, HardwareSnapshot, PowerSource};
use crate::workspace::{read_user_config_raw, update_user_config_with, WorkspaceConfigEnv};
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

const GIB: f64 = 1024.0 * 1024.0 * 1024.0;
const MAX_THREADS: usize = 32;
const MAX_AUTO_SLOTS: usize = 4;

/// High-level user performance vs desktop-responsiveness mode.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ComputeMode {
    Interactive,
    #[default]
    Balanced,
    Dedicated,
}

impl ComputeMode {
    pub fn as_str(self) -> &'static str {
        match self {
            ComputeMode::Interactive => "interactive",
            ComputeMode::Balanced => "balanced",
            ComputeMode::Dedicated => "dedicated",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            ComputeMode::Interactive => "Keep PC Smooth",
            ComputeMode::Balanced => "Balanced",
            ComputeMode::Dedicated => "Max Performance",
        }
    }

    pub fn description(self) -> &'static str {
        match self {
            ComputeMode::Interactive => {
                "Leaves extra CPU and memory free for browsing, CAD, and meetings while solving."
            }
            ComputeMode::Balanced => {
                "Fast solves and parameter sweeps while keeping your computer responsive."
            }
            ComputeMode::Dedicated => {
                "Uses nearly all CPU and memory for maximum speed. Other apps may feel sluggish."
            }
        }
    }

    pub fn parse_str(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "interactive" | "smooth" => Some(ComputeMode::Interactive),
            "balanced" | "default" => Some(ComputeMode::Balanced),
            "dedicated" | "max" | "performance" => Some(ComputeMode::Dedicated),
            _ => None,
        }
    }
}

/// Reliability classification of an optional memory-bandwidth calibration run.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CalibrationConfidence {
    High,
    Noisy,
    #[default]
    TopologyOnly,
}

/// Optional >L3 DRAM-bandwidth scaling calibration result persisted alongside user preferences.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BandwidthCalibration {
    pub schema_version: u32,
    pub hardware_fingerprint: String,
    pub calibrated_at_unix_s: u64,
    #[serde(default)]
    pub power_source: PowerSource,
    #[serde(default)]
    pub confidence: CalibrationConfidence,
    #[serde(default)]
    pub jitter_cv: f64,
    pub bw_knee_threads: usize,
    pub bw_peak_gbps: f64,
    #[serde(default)]
    pub curve: Vec<(usize, f64)>,
    #[serde(default)]
    pub idle_recal_attempts: u32,
}

/// User-configured compute intent persisted inside per-user `config.json`.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ComputePreferences {
    #[serde(default)]
    pub mode: ComputeMode,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_threads: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_concurrent_solves: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub factor_threads: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub calibration: Option<BandwidthCalibration>,
}

impl ComputePreferences {
    /// Returns `true` when every field equals its implicit default (nothing needs saving).
    pub fn is_default(&self) -> bool {
        self.mode == ComputeMode::Balanced
            && self.max_threads.is_none()
            && self.max_concurrent_solves.is_none()
            && self.factor_threads.is_none()
            && self.calibration.is_none()
    }

    pub fn has_manual_overrides(&self) -> bool {
        self.max_threads.is_some()
            || self.max_concurrent_solves.is_some()
            || self.factor_threads.is_some()
    }
}

/// Runtime environment & container/scheduler overrides applied on top of user preferences.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ComputeEnvOverrides {
    pub nyx_threads: Option<usize>,
    pub nyx_factor_threads: Option<usize>,
    pub nyx_max_concurrent_solves: Option<usize>,
    pub nyx_compute_profile: Option<ComputeMode>,
    pub runtime_cpu_cap: Option<usize>,
    pub runtime_ram_cap_bytes: Option<u64>,
}

impl ComputeEnvOverrides {
    pub fn detect() -> Self {
        let parse_pos = |k: &str| {
            std::env::var(k)
                .ok()
                .and_then(|v| v.trim().parse::<usize>().ok())
                .filter(|&n| n >= 1)
        };
        let profile = std::env::var("NYX_COMPUTE_PROFILE")
            .ok()
            .and_then(|s| ComputeMode::parse_str(&s));
        Self {
            nyx_threads: parse_pos("NYX_THREADS"),
            nyx_factor_threads: parse_pos("NYX_FACTOR_THREADS"),
            nyx_max_concurrent_solves: parse_pos("NYX_MAX_CONCURRENT_SOLVES"),
            nyx_compute_profile: profile,
            runtime_cpu_cap: None,
            runtime_ram_cap_bytes: None,
        }
    }
}

/// Human-readable record explaining an active environment or manual override.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct OverrideNotice {
    pub field: String,
    pub source: String,
    pub value: String,
}

/// Resolved runtime execution plan computed pure-functionally from live hardware + preferences + caps.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ResolvedComputePlan {
    pub mode: ComputeMode,
    pub single_job_threads: usize,
    pub single_job_factor_threads: usize,
    pub max_concurrent_solves: usize,
    pub slot_threads: usize,
    pub slot_factor_threads: usize,
    pub reserved_os_cores: usize,
    pub memory_ceiling_fraction: f64,
    pub memory_budget_bytes: u64,
    pub calibration_used: bool,
    pub needs_recalibration: bool,
    pub active_overrides: Vec<OverrideNotice>,
}

/// Derives a complete, non-oversubscribing compute allocation plan from live hardware topology,
/// persisted user preferences/calibration, and active environment/container caps.
pub fn derive_compute_plan(
    hw: &HardwareSnapshot,
    prefs: Option<&ComputePreferences>,
    env: &ComputeEnvOverrides,
) -> ResolvedComputePlan {
    let mut active_overrides = Vec::new();

    let mode = if let Some(m) = env.nyx_compute_profile {
        active_overrides.push(OverrideNotice {
            field: "profile".into(),
            source: "NYX_COMPUTE_PROFILE".into(),
            value: m.as_str().into(),
        });
        m
    } else {
        prefs.map(|p| p.mode).unwrap_or(ComputeMode::Balanced)
    };

    let base_cores = if hw.is_hybrid {
        hw.perf_cores.unwrap_or(hw.physical_cores)
    } else {
        hw.physical_cores
    }
    .max(1);
    let runtime_cap = env.runtime_cpu_cap.unwrap_or(usize::MAX).max(1);
    let c_eff = base_cores.min(runtime_cap).max(1);

    let reserve_os = match mode {
        ComputeMode::Interactive => {
            if c_eff <= 1 {
                0
            } else {
                ((c_eff as f64) * 0.25).ceil() as usize
            }
        }
        ComputeMode::Balanced => {
            if hw.is_hybrid && hw.eff_cores.unwrap_or(0) >= 2 {
                // Dedicated E-cores already absorb OS/background work, so keep all P-cores.
                0
            } else if c_eff >= 6 {
                ((c_eff as f64) * 0.15).floor().max(1.0) as usize
            } else if c_eff >= 4 {
                1
            } else {
                0
            }
        }
        ComputeMode::Dedicated => {
            if c_eff >= 8 && env.runtime_cpu_cap.is_none() {
                1
            } else {
                0
            }
        }
    }
    .min(c_eff.saturating_sub(1));

    let budget = c_eff.saturating_sub(reserve_os).max(1);

    let valid_cal = prefs.and_then(|p| p.calibration.as_ref()).filter(|cal| {
        cal.schema_version == 1
            && cal.hardware_fingerprint == hw.fingerprint
            && cal.confidence == CalibrationConfidence::High
            && cal.bw_knee_threads >= 1
    });
    let needs_recalibration = prefs
        .and_then(|p| p.calibration.as_ref())
        .is_some_and(|cal| {
            cal.hardware_fingerprint != hw.fingerprint
                || cal.confidence == CalibrationConfidence::Noisy
        });

    let manual_threads = prefs.and_then(|p| p.max_threads).filter(|&n| n >= 1);
    let single_job_threads = if let Some(n) = env.nyx_threads {
        active_overrides.push(OverrideNotice {
            field: "threads".into(),
            source: "NYX_THREADS".into(),
            value: n.to_string(),
        });
        n
    } else if let Some(n) = manual_threads {
        active_overrides.push(OverrideNotice {
            field: "threads".into(),
            source: "Settings override".into(),
            value: n.to_string(),
        });
        n
    } else {
        budget
    }
    .min(runtime_cap)
    .clamp(1, MAX_THREADS);

    let l3_cap = hw.l3_domain_cores.unwrap_or(8).max(1);
    let factor_default = base_cores.min(l3_cap).clamp(1, 8);
    let manual_factor = prefs.and_then(|p| p.factor_threads).filter(|&n| n >= 1);
    let single_job_factor_threads = if let Some(n) = env.nyx_factor_threads {
        active_overrides.push(OverrideNotice {
            field: "factor_threads".into(),
            source: "NYX_FACTOR_THREADS".into(),
            value: n.to_string(),
        });
        n
    } else if let Some(n) = manual_factor {
        active_overrides.push(OverrideNotice {
            field: "factor_threads".into(),
            source: "Settings override".into(),
            value: n.to_string(),
        });
        n
    } else {
        factor_default
    }
    .clamp(1, single_job_threads);

    let memory_ceiling_fraction = match mode {
        ComputeMode::Interactive => 0.80,
        ComputeMode::Balanced => 0.85,
        ComputeMode::Dedicated => 0.90,
    };
    let eff_ram = match (hw.total_ram_bytes, env.runtime_ram_cap_bytes) {
        (0, Some(cap)) => cap,
        (t, Some(cap)) => t.min(cap),
        (t, None) => t,
    };
    let memory_budget_bytes = ((eff_ram as f64) * memory_ceiling_fraction) as u64;

    let bw_ceil = valid_cal
        .map(|c| c.bw_knee_threads.clamp(1, budget))
        .unwrap_or(budget);
    let ram_allows_multi = eff_ram == 0 || eff_ram >= (12.0 * GIB) as u64;
    let total_budget = if env.nyx_threads.is_some() || manual_threads.is_some() {
        single_job_threads
    } else {
        budget
    };
    let auto_c = if total_budget >= 4 && ram_allows_multi && env.nyx_threads != Some(1) {
        let base_width = if total_budget >= 12 {
            4
        } else if total_budget >= 6 {
            3
        } else {
            2
        };
        let target_slot_t = bw_ceil.clamp(2, base_width);
        let c_cpu = (total_budget / target_slot_t).clamp(1, MAX_AUTO_SLOTS);
        let c_ram = if memory_budget_bytes > 0 {
            ((memory_budget_bytes as f64) / (4.0 * GIB))
                .floor()
                .max(1.0) as usize
        } else {
            MAX_AUTO_SLOTS
        };
        c_cpu.min(c_ram).clamp(1, MAX_AUTO_SLOTS)
    } else {
        1
    };

    let manual_slots = prefs
        .and_then(|p| p.max_concurrent_solves)
        .filter(|&n| n >= 1);
    let max_concurrent_solves = if let Some(n) = env.nyx_max_concurrent_solves {
        active_overrides.push(OverrideNotice {
            field: "max_concurrent_solves".into(),
            source: "NYX_MAX_CONCURRENT_SOLVES".into(),
            value: n.to_string(),
        });
        n
    } else if let Some(n) = manual_slots {
        active_overrides.push(OverrideNotice {
            field: "max_concurrent_solves".into(),
            source: "Settings override".into(),
            value: n.to_string(),
        });
        n
    } else {
        auto_c
    }
    .clamp(1, 16);

    let slot_threads =
        (total_budget / max_concurrent_solves).clamp(1, single_job_threads.min(MAX_THREADS));
    let slot_factor_threads = single_job_factor_threads.clamp(1, slot_threads);

    ResolvedComputePlan {
        mode,
        single_job_threads,
        single_job_factor_threads,
        max_concurrent_solves,
        slot_threads,
        slot_factor_threads,
        reserved_os_cores: if hw.is_hybrid {
            reserve_os
        } else {
            hw.physical_cores.saturating_sub(single_job_threads)
        },
        memory_ceiling_fraction,
        memory_budget_bytes,
        calibration_used: valid_cal.is_some(),
        needs_recalibration,
        active_overrides,
    }
}

/// Reads persisted compute preferences from user `config.json`, failing closed to `None` when
/// `NYX_NO_USER_CONFIG` is set or `config.json` is missing/untrusted.
pub fn read_compute_preferences_with(env: &WorkspaceConfigEnv) -> Option<ComputePreferences> {
    read_user_config_raw(env)?.compute
}

/// Atomically updates ONLY the `compute` field inside user `config.json`, preserving `workspace_dir`
/// and deleting `config.json` only if both `workspace_dir` and `compute` become `None`.
pub fn write_compute_preferences_with(
    env: &WorkspaceConfigEnv,
    prefs: Option<&ComputePreferences>,
) -> Result<PathBuf, String> {
    let cleaned = prefs.filter(|p| !p.is_default()).cloned();
    update_user_config_with(env, |cfg| {
        cfg.compute = cleaned;
        Ok(())
    })
}

pub fn read_compute_preferences() -> Option<ComputePreferences> {
    read_compute_preferences_with(&WorkspaceConfigEnv::detect())
}

pub fn write_compute_preferences(prefs: Option<&ComputePreferences>) -> Result<PathBuf, String> {
    write_compute_preferences_with(&WorkspaceConfigEnv::detect(), prefs)
}

/// Probes live hardware, reads persisted user preferences (respecting `NYX_NO_USER_CONFIG`), and
/// returns the active resolved compute plan for the current process.
pub fn resolve_live_compute_plan() -> (HardwareSnapshot, ResolvedComputePlan) {
    let hw = probe_hardware();
    let prefs = read_compute_preferences();
    let env = ComputeEnvOverrides::detect();
    let plan = derive_compute_plan(&hw, prefs.as_ref(), &env);
    (hw, plan)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hardware::compute_hardware_fingerprint;

    fn mock_hw(
        logical: usize,
        physical: usize,
        perf: Option<usize>,
        eff: Option<usize>,
        l3_domain: Option<usize>,
        ram_gib: u64,
    ) -> HardwareSnapshot {
        let ram = ram_gib * 1024 * 1024 * 1024;
        let is_hybrid = perf.is_some() && eff.is_some_and(|e| e > 0);
        HardwareSnapshot {
            os: "linux".into(),
            arch: "x86_64".into(),
            logical_cpus: logical,
            physical_cores: physical,
            perf_cores: perf,
            eff_cores: eff,
            is_hybrid,
            l2_cache_bytes: Some(2 * 1024 * 1024),
            l3_cache_bytes: Some(24 * 1024 * 1024),
            l3_domain_cores: l3_domain,
            numa_nodes: 1,
            total_ram_bytes: ram,
            avail_ram_bytes: ram / 2,
            power_source: PowerSource::Ac,
            fingerprint: compute_hardware_fingerprint(
                "linux", "x86_64", physical, perf, eff, logical, ram,
            ),
        }
    }

    #[test]
    fn derive_compute_plan_covers_laptop_hybrid_workstation_epyc_and_container() {
        let env = ComputeEnvOverrides::default();

        // 1. 4-core / 8 GB laptop in Balanced: keeps 1 core OS headroom, 1 concurrent slot (RAM < 12 GiB).
        let laptop4 = mock_hw(8, 4, None, None, Some(4), 8);
        let p4 = derive_compute_plan(&laptop4, None, &env);
        assert_eq!(p4.single_job_threads, 3);
        assert_eq!(p4.single_job_factor_threads, 3);
        assert_eq!(p4.max_concurrent_solves, 1);

        // 2. 6 P-core + 8 E-core (20T) / 32 GB hybrid laptop in Balanced:
        // uses P-cores (6), E-cores absorb OS headroom (reserve 0) -> 6 threads, factor capped at 6, 2 concurrent slots x 3T.
        let hybrid = mock_hw(20, 14, Some(6), Some(8), Some(14), 32);
        let ph = derive_compute_plan(&hybrid, None, &env);
        assert_eq!(ph.single_job_threads, 6);
        assert_eq!(ph.single_job_factor_threads, 6);
        assert_eq!(ph.reserved_os_cores, 0);
        assert!(ph.max_concurrent_solves >= 2);
        assert!(ph.max_concurrent_solves * ph.slot_threads <= ph.single_job_threads);

        // 2b. Apple M4 (4 P-core + 6 E-core, 10T) / 16 GB in Balanced:
        // E-cores absorb OS headroom so all 4 P-cores are allocated.
        let m4 = mock_hw(10, 10, Some(4), Some(6), Some(4), 16);
        let pm4 = derive_compute_plan(&m4, None, &env);
        assert_eq!(pm4.single_job_threads, 4);
        assert_eq!(pm4.single_job_factor_threads, 4);
        assert_eq!(pm4.reserved_os_cores, 0);

        // 3. 16 P-core / 64 GB dual-CCX workstation (l3_domain = 8):
        // Dedicated reserves 1 -> 15T, factor capped at L3 domain 8T, allows multi-slot.
        let ws16 = mock_hw(32, 16, None, None, Some(8), 64);
        let prefs_ded = ComputePreferences {
            mode: ComputeMode::Dedicated,
            ..Default::default()
        };
        let p16 = derive_compute_plan(&ws16, Some(&prefs_ded), &env);
        assert_eq!(p16.single_job_threads, 15);
        assert_eq!(p16.single_job_factor_threads, 8);
        assert!((2..=4).contains(&p16.max_concurrent_solves));

        // 4. 64-core EPYC / 256 GB clamped at MAX_THREADS=32 and max_auto_slots=4.
        let epyc = mock_hw(128, 64, None, None, Some(8), 256);
        let pe = derive_compute_plan(&epyc, Some(&prefs_ded), &env);
        assert_eq!(pe.single_job_threads, 32);
        assert_eq!(pe.single_job_factor_threads, 8);
        assert_eq!(pe.max_concurrent_solves, 4);

        // 5. Same 16-core host inside a 2-CPU cgroup/Slurm container: clamps down cleanly.
        let env_cg = ComputeEnvOverrides {
            runtime_cpu_cap: Some(2),
            ..Default::default()
        };
        let pcg = derive_compute_plan(&ws16, None, &env_cg);
        assert_eq!(pcg.single_job_threads, 2);
        assert_eq!(pcg.max_concurrent_solves, 1);
    }

    #[test]
    fn calibration_stale_fingerprint_and_env_override_precedence() {
        let hw = mock_hw(20, 14, Some(6), Some(8), Some(14), 32);
        let stale_cal = BandwidthCalibration {
            schema_version: 1,
            hardware_fingerprint: "different_machine".into(),
            calibrated_at_unix_s: 123,
            power_source: PowerSource::Ac,
            confidence: CalibrationConfidence::High,
            jitter_cv: 0.02,
            bw_knee_threads: 4,
            bw_peak_gbps: 60.0,
            curve: vec![(1, 20.0), (4, 60.0)],
            idle_recal_attempts: 0,
        };
        let prefs = ComputePreferences {
            mode: ComputeMode::Dedicated,
            max_threads: Some(6),
            calibration: Some(stale_cal),
            ..Default::default()
        };
        let env = ComputeEnvOverrides {
            nyx_threads: Some(4),
            nyx_compute_profile: Some(ComputeMode::Interactive),
            ..Default::default()
        };
        let plan = derive_compute_plan(&hw, Some(&prefs), &env);
        assert!(!plan.calibration_used);
        assert!(plan.needs_recalibration);
        assert_eq!(plan.mode, ComputeMode::Interactive);
        assert_eq!(plan.single_job_threads, 4);
        assert!(plan
            .active_overrides
            .iter()
            .any(|o| o.source == "NYX_THREADS"));
        assert!(plan
            .active_overrides
            .iter()
            .any(|o| o.source == "NYX_COMPUTE_PROFILE"));
    }
}
