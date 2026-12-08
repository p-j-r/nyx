// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! nyx-engine: the one place that knows how a nyx session works. The window (`app`) and the MCP server (`nyx-mcp`) are thin front-ends
//! over it: every action of either is a command of the engine (restructure phase 7, ADR 23 and 25).
//!
//! * `project`: `Project` (feature list, mesh settings, one problem per physics), saved as JSON
//! * `geometry`: editing a feature list; the operations come from `geomdesc`
//! * `meshing`: `MeshedModel` (mesh and names, the label resolver) and the `Mesher` seam that restructure phase 2 rewrites
//! * `jobs`: the job runner (progress, cancel); `solve`: the coupled chain of physics; `store_link`: persistence through `nyx-store`
//! * `engine`: `Engine`, the state around one project; `commands`: every action by name, JSON in and out, with schemas (`catalog`)
//!
//! Built before phase 4 (the kernels): `solve` goes through `Physics::solve`, which answers `NotYetMoved` for the skeleton physics until
//! phase 4 fills them, and meshing goes through one seam. The rule it enforces: **nothing outside the physics crates names a physics**;
//! code that needs one asks `registry().get(id)`.

/// The analyses of results (restructure phase 5); the window draws the polarization from here until it calls engine commands.
pub use nyx_analysis as analysis;
pub mod amr;
pub mod analyse;
pub mod circuit;
pub mod commands;
pub mod convergence;
pub mod engine;
pub mod estimate;
pub mod export;
mod figure;
pub mod gds;
pub mod geomdesc;
pub mod geometry;
pub mod glb_export;
pub mod guide;
#[cfg(feature = "hdf5")]
pub mod h5io;
pub mod import_plc;
pub mod jobs;
pub mod lint;
pub mod material_fetch;
pub mod material_warnings;
pub mod materials;

pub mod apiref;
pub mod commandlist;
pub mod meshing;
pub mod optimize;
pub mod path_guard;
pub mod pml;
pub mod preview;
pub mod process;
pub mod project;
pub mod provenance;
pub mod qmc;
pub mod queue;
pub mod reduce;
pub mod results_file;
pub mod reuse;
pub mod rpc;
pub mod scriptout;
pub mod shared_queue;
pub mod solve;
pub mod store_link;
pub mod sweep;
pub mod validated;
pub mod vvuq_report;
pub mod worker;

pub use commands::{Access, CommandDesc};
pub use engine::{Engine, EngineSnapshot, InlineImage, ProgressStreamState};
pub use estimate::{Estimate, History};
pub use jobs::{JobId, JobInfo, JobOutput, JobRunner, JobState, Lane, Submit, WorkerRun};
pub use meshing::{FemcoreMesher, MeshedModel, Mesher};
pub use project::{
    BrillouinLoopConfig, CoupledLoopConfig, MeshSettings, PmlModeRequest, Project, SweepAxis, SweepLayer,
};
pub use queue::QueueOpts;
pub use results_file::ResultsPreview;

use nyx_physics::{Error, Registry};
#[allow(unused_imports)]
use std::sync::Arc;

/// The physics compiled into this build: `dfs`, `sms`, `ems`, each behind the cargo feature of the same name.
pub fn registry() -> Registry {
    #[allow(unused_mut)]
    let mut r = Registry::new();
    #[cfg(feature = "dfs")]
    r.register(Arc::new(nyx_dfs::Dfs)).expect("dfs registers once");
    #[cfg(feature = "sms")]
    r.register(Arc::new(nyx_sms::Sms)).expect("sms registers once");
    #[cfg(feature = "ems")]
    r.register(Arc::new(nyx_ems::Ems)).expect("ems registers once");
    r
}

/// Looks up the physics a problem names; the error text lists what this build has.
pub fn physics_for<'a>(registry: &'a Registry, id: &str) -> Result<&'a dyn nyx_physics::Physics, Error> {
    registry.get(id).ok_or_else(|| {
        Error::Unsupported(format!("this build has no physics '{id}' (it has: {})", registry.ids().join(", ")))
    })
}

/// Initializes the global `femcore`/Rayon thread pool from the live hardware/user compute plan
/// (optionally capped for lightweight roles such as the GUI host, queue coordinator, or MCP server).
pub fn init_thread_pool_for_role(max_threads_cap: Option<usize>) -> usize {
    let (_hw, plan) = nyx_store::compute::resolve_live_compute_plan();
    let t = match max_threads_cap {
        Some(cap) => plan.single_job_threads.min(cap.max(1)).max(1),
        None => plan.single_job_threads,
    };
    let f = plan.single_job_factor_threads.min(t).max(1);
    femcore::par::configure_defaults(t, f);
    femcore::par::threads()
}

/// Initializes the global femcore/Rayon thread pool before any parallel work runs.
pub fn init_thread_pool() -> usize {
    init_thread_pool_for_role(None)
}

/// Runs the isolated >L3 DRAM-bandwidth sweep on this machine without mutating the global solver thread pool,
/// returning a [`BandwidthCalibration`] and optionally persisting it in per-user `config.json`.
pub fn run_hardware_calibration(
    budget_ms: Option<u64>,
    save: bool,
) -> Result<nyx_store::compute::BandwidthCalibration, String> {
    use nyx_store::compute::{
        read_compute_preferences, write_compute_preferences, BandwidthCalibration, CalibrationConfidence,
        ComputePreferences,
    };
    use nyx_store::hardware::{probe_hardware, PowerSource};

    let hw = probe_hardware();
    let eff = femcore::par::effective_threads();
    let base_cores = if hw.is_hybrid { hw.perf_cores.unwrap_or(hw.physical_cores) } else { hw.physical_cores };
    let max_threads = base_cores.min(eff).clamp(1, 32);

    let rep = femcore::calibrate::run(femcore::calibrate::CalibrateOptions {
        l3_cache_bytes: hw.l3_cache_bytes,
        total_ram_bytes: hw.total_ram_bytes,
        max_threads,
        budget_ms: budget_ms.unwrap_or(1500),
    });

    let in_ci = std::env::var_os("CI").is_some() || std::env::var_os("GITHUB_ACTIONS").is_some();
    let on_battery = hw.power_source == PowerSource::Battery;
    let container_capped = eff < hw.logical_cpus.min(32);
    let confidence = if rep.noisy_jitter || on_battery || in_ci || container_capped {
        CalibrationConfidence::Noisy
    } else {
        CalibrationConfidence::High
    };

    let now_s = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);

    let cal = BandwidthCalibration {
        schema_version: 1,
        hardware_fingerprint: hw.fingerprint,
        calibrated_at_unix_s: now_s,
        power_source: hw.power_source,
        confidence,
        jitter_cv: rep.jitter_cv,
        bw_knee_threads: rep.bw_knee_threads,
        bw_peak_gbps: rep.bw_peak_gbps,
        curve: rep.curve,
        idle_recal_attempts: 0,
    };

    if save && std::env::var_os("NYX_NO_USER_CONFIG").is_none() {
        let mut prefs: ComputePreferences = read_compute_preferences().unwrap_or_default();
        prefs.calibration = Some(cal.clone());
        let _ = write_compute_preferences(Some(&prefs))?;
    }

    Ok(cal)
}

fn format_calibration_summary(cal: &nyx_store::compute::BandwidthCalibration, saved: bool) -> String {
    use nyx_store::compute::CalibrationConfidence;
    use nyx_store::hardware::PowerSource;

    let conf = match cal.confidence {
        CalibrationConfidence::High => format!("High (jitter {:.1}%)", cal.jitter_cv * 100.0),
        CalibrationConfidence::Noisy => format!("Noisy (jitter {:.1}%)", cal.jitter_cv * 100.0),
        CalibrationConfidence::TopologyOnly => "Topology only".to_string(),
    };
    let power = match cal.power_source {
        PowerSource::Ac => "AC power",
        PowerSource::Battery => "Battery",
        PowerSource::Unknown => "Unknown",
    };
    format!(
        "Memory bandwidth calibration complete\n  Confidence:      {conf}\n  Sweet spot:      {} CPU threads (peak {:.1} GB/s)\n  Power source:    {power}\n  Saved to config: {}",
        cal.bw_knee_threads,
        cal.bw_peak_gbps,
        if saved { "yes" } else { "no" },
    )
}

/// CLI entrypoint for `nyx --calibrate` and `nyx-worker --calibrate`.
/// Returns a process exit code (`0` ok, `1` runtime error, `2` bad CLI usage).
pub fn cli_calibrate(args: &[String]) -> i32 {
    let mut json = false;
    let mut save = false;
    let mut budget_ms: Option<u64> = None;
    let mut i = 0usize;
    while i < args.len() {
        let arg = args[i].as_str();
        match arg {
            "--help" | "-h" => {
                println!(
                    "Usage: nyx --calibrate [--json] [--save] [--budget-ms MS]\n\n\
                     Measures >L3 memory-bandwidth scaling on this machine without starting the UI.\n\
                       --json            Print raw BandwidthCalibration JSON to stdout\n\
                       --save            Persist the calibration in per-user config.json\n\
                       --budget-ms MS    Total wall-clock time budget in milliseconds (default 1500)"
                );
                return 0;
            }
            "--json" => json = true,
            "--save" => save = true,
            "--budget-ms" => {
                let Some(next) = args.get(i + 1) else {
                    eprintln!("nyx calibrate: --budget-ms requires an integer value");
                    return 2;
                };
                match next.parse::<u64>() {
                    Ok(ms) if ms > 0 => budget_ms = Some(ms),
                    _ => {
                        eprintln!("nyx calibrate: invalid --budget-ms value: {next}");
                        return 2;
                    }
                }
                i += 1;
            }
            _ if arg.starts_with("--budget-ms=") => {
                let val = &arg["--budget-ms=".len()..];
                match val.parse::<u64>() {
                    Ok(ms) if ms > 0 => budget_ms = Some(ms),
                    _ => {
                        eprintln!("nyx calibrate: invalid --budget-ms value: {val}");
                        return 2;
                    }
                }
            }
            other => {
                eprintln!("nyx calibrate: unknown argument '{other}' (try --help)");
                return 2;
            }
        }
        i += 1;
    }

    match run_hardware_calibration(budget_ms, save) {
        Ok(cal) => {
            if json {
                match serde_json::to_string_pretty(&cal) {
                    Ok(s) => println!("{s}"),
                    Err(e) => {
                        eprintln!("nyx calibrate: failed to serialize output: {e}");
                        return 1;
                    }
                }
            } else {
                println!("{}", format_calibration_summary(&cal, save));
            }
            0
        }
        Err(e) => {
            eprintln!("nyx calibrate: {e}");
            1
        }
    }
}

#[cfg(test)]
mod calibrate_cli_tests {
    use super::*;

    #[test]
    fn cli_calibrate_rejects_bad_args_and_handles_help() {
        assert_eq!(cli_calibrate(&["--help".into()]), 0);
        assert_eq!(cli_calibrate(&["--bogus".into()]), 2);
        assert_eq!(cli_calibrate(&["--budget-ms".into()]), 2);
        assert_eq!(cli_calibrate(&["--budget-ms=0".into()]), 2);
        assert_eq!(cli_calibrate(&["--budget-ms".into(), "notanumber".into()]), 2);
    }

    #[test]
    fn cli_calibrate_runs_short_budget_without_saving() {
        assert_eq!(cli_calibrate(&["--budget-ms".into(), "150".into(), "--json".into()]), 0);
    }
}

/// What a front-end needs from the layers below without depending on them: it draws on these types and edits the geometry with them, so
/// the window and the MCP server name only `nyx-engine` (restructure phase 7; the layering table has no other edge for them).
pub mod facade {
    /// The mesh as the plots read it (vertices, edges, P2 dofs), the surface that is drawn and the nodal fields drawn on it.
    pub use femcore::fem_mixed::LagrangeSpace;
    pub use femcore::fields::{mixed_lagrange_space_for_stride, node_average, node_average_mixed, Display};
    /// Evaluation of a feature list (what the geometry editor previews).
    pub use femcore::material;
    pub use femcore::mesh::cells::CellType;
    pub use femcore::mesh::view::ViewMesh;
    pub use femcore::mesh::{MixedDiscretisation, SimplexMesh};
    pub use femcore::meshing::geomdrive;
    pub use femcore::meshing::request::PmlModeRequest;
    pub use femcore::progress::Progress;
    /// The geometry kernel: the feature list the geometry editor changes, evaluation, selectors.
    pub use geom;
    /// The problem envelope, descriptors and results every physics speaks.
    pub use nyx_physics as physics;
    /// Workspaces, workflows, experiments, runs, versions, search and `.nyx` files.
    pub use nyx_store as store;
}
