// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! 3D high-order baseline benchmark suite (Section 3 of `docs/architecture/PLAN_HIGH_ORDER_3D.md`).
//!
//! Emits a single structured JSON object to stdout (progress lines, if `NYX_PROFILE=1`, go to stderr):
//!
//!   cargo build --release -p nyx-engine --example bench3d
//!   target/release/examples/bench3d [--case <name>] [--order <1..=8|auto>] [--target-error <f64>] [--h <m>] [--curved|--no-curved] [--phase <rad>] [--pretty]

use nyx_engine::Engine;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::path::PathBuf;
use std::time::Instant;

/// Exact SI speed of light in vacuum (m/s).
const C0: f64 = 299_792_458.0;

/// First positive root of `d/dx [x j_1(x)] = 0` (TM11 mode of a PEC spherical cavity).
const SPHERE_TM11_X: f64 = 2.743_707_269_992_269;

/// Default outer dimensions of the isotropic elastic box (m).
const BOX_LX: f64 = 1.0e-6;
const BOX_LY: f64 = 0.85e-6;
const BOX_LZ: f64 = 0.70e-6;
const BOX_E_PA: f64 = 169.0e9;
const BOX_NU: f64 = 0.28;
const BOX_RHO: f64 = 2329.0;
const BOX_H: f64 = 0.078e-6;
const BOX_1M_H: f64 = 0.0605e-6;

/// Sphere cavity radius (m) and target mesh size for ~10k order-2 DOFs.
const SPHERE_R: f64 = 0.025;
const SPHERE_H: f64 = 0.0085;

/// Dielectric block cavity geometry and mesh sizing.
const BLOCK_OUTER_HALF: f64 = 1.0;
const BLOCK_INNER_HALF: f64 = 0.5;
const BLOCK_EPS_R: f64 = 12.1;
const BLOCK_H: f64 = 0.25;
/// Extrapolated lowest wavenumber `k0` from 3-grid exact-volume refinement (PLAN_HIGH_ORDER_3D.md Section 2.5 cited 1.4896..1.4898).
const BLOCK_K0_REF: f64 = 1.46721;
/// Phase 5 Step 1 converged octant-symmetry reference `k0` (`+/- ~1e-6`) for opt-in `dielectric_block_graded`.
const BLOCK_GRADED_K0_REF: f64 = 1.4672957;

/// Mirror-cell element size in silicon for the Chan et al. (2012) benchmarks.
const CHAN_H_SI: f64 = 55.0e-9;

/// Silicon dielectric sphere cavity with spherical PML (`l = 5 TE` Mie resonance, `Q ~ 4,668.5`).
const DIEL_SPHERE_R_CORE: f64 = 0.025;
const DIEL_SPHERE_R_AIR: f64 = 0.070;
const DIEL_SPHERE_R_PML: f64 = 0.110;
const DIEL_SPHERE_EPS_R: f64 = 12.1019;
const DIEL_SPHERE_PML_STRENGTH: f64 = 5.0;
const DIEL_SPHERE_PML_ORDER: f64 = 2.0;
const DIEL_SPHERE_H: f64 = 0.010;
const DIEL_SPHERE_L: usize = 5;
const DIEL_SPHERE_N_MODES: usize = 8;

/// NGSolve Section 2.3 reference frequencies (Hz) for Chan 2012 mechanics at Gamma: breathing & next mode.
const CHAN_MECH_NGSOLVE_REF: [f64; 2] = [6.07e9, 6.87e9];

const ALL_CASES: [&str; 6] = [
    "elastic_box_shift0",
    "elastic_box_shift3ghz",
    "chan2012_mechanics",
    "chan2012_optics",
    "metal_sphere",
    "dielectric_block",
];

const OPT_IN_CASES: [&str; 3] = ["dielectric_sphere_q", "dielectric_block_graded", "elastic_box_1m"];

#[derive(Debug, Clone, Serialize)]
struct Timings {
    mesh: f64,
    solve: f64,
    solve_reported: f64,
    total: f64,
    stages: BTreeMap<String, f64>,
}

#[derive(Debug, Clone, Serialize)]
struct BenchResult {
    case: String,
    order: u8,
    cells: usize,
    dofs: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    solver_kind: Option<String>,
    computed: Vec<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    computed_k0: Option<Vec<f64>>,
    reference: Vec<f64>,
    reference_kind: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    reference_extra: Option<Value>,
    rel_errors: Vec<f64>,
    max_rel_error: f64,
    estimated_rel_error: Option<f64>,
    estimated_error_method: Option<String>,
    timings_secs: Timings,
    peak_rss_bytes: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    curved_cells: Option<usize>,
    log: Vec<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum OrderArg {
    Fixed(u8),
    Auto,
}

impl OrderArg {
    fn to_json(self) -> Value {
        match self {
            OrderArg::Fixed(p) => json!(p),
            OrderArg::Auto => json!("auto"),
        }
    }
}

fn default_target_error(case_name: &str) -> f64 {
    match case_name {
        "elastic_box_shift0" | "elastic_box_shift3ghz" | "elastic_box_1m" => 2.5e-5,
        "chan2012_mechanics" => 3.0e-5,
        "chan2012_optics" => 2.0e-5,
        "metal_sphere" => 1.0e-6,
        "dielectric_block" | "dielectric_block_graded" => 1.0e-4,
        "dielectric_sphere_q" => 2.0e-3,
        _ => 1.0e-3,
    }
}

fn add_physics_order_args(mut args: Value, order_arg: OrderArg, target_error: Option<f64>, case_name: &str) -> Value {
    args["order"] = order_arg.to_json();
    if order_arg == OrderArg::Auto {
        args["target_error"] = json!(target_error.unwrap_or_else(|| default_target_error(case_name)));
    }
    args
}

#[derive(Debug, Serialize)]
struct BenchSuite {
    schema_version: u32,
    os: &'static str,
    arch: &'static str,
    threads: usize,
    factor_threads: usize,
    order: Value,
    results: Vec<BenchResult>,
}

#[derive(Deserialize)]
struct PhotonicsDataset {
    chan2012_mirror_cell: ChanSection,
}

#[derive(Deserialize)]
struct ValidationTarget {
    reference_value: f64,
}

#[derive(Deserialize)]
struct ChanSection {
    period_m: f64,
    thickness_m: f64,
    width_m: f64,
    hole_along_m: f64,
    hole_across_m: f64,
    n_si: f64,
    c11_pa: f64,
    c12_pa: f64,
    c44_pa: f64,
    rho_kg_m3: f64,
    optical_targets: Vec<ValidationTarget>,
    mechanical_targets: Vec<ValidationTarget>,
}

struct Cli {
    case: String,
    order: OrderArg,
    explicit_order: bool,
    target_error: Option<f64>,
    h_override: Option<f64>,
    curved_override: Option<bool>,
    phase_override: Option<f64>,
    pretty: bool,
}

fn parse_order_cli(raw: &str) -> Result<OrderArg, String> {
    if raw == "auto" {
        return Ok(OrderArg::Auto);
    }
    let p = raw.parse::<u8>().map_err(|_| format!("invalid --order value: {raw} (expected 1..=8 or auto)"))?;
    if !(1..=8).contains(&p) {
        return Err(format!("unsupported --order {p} (expected 1..=8 or auto)"));
    }
    Ok(OrderArg::Fixed(p))
}

fn parse_target_error_cli(raw: &str) -> Result<f64, String> {
    let val = raw.parse::<f64>().map_err(|_| format!("invalid --target-error value: {raw}"))?;
    if !val.is_finite() || val <= 0.0 {
        return Err(format!("invalid --target-error value: {raw} (must be finite and > 0)"));
    }
    Ok(val)
}

fn parse_cli(args: &[String]) -> Result<Cli, String> {
    let mut case = "all".to_string();
    let mut order = OrderArg::Fixed(2);
    let mut explicit_order = false;
    let mut target_error: Option<f64> = None;
    let mut h_override: Option<f64> = None;
    let mut curved_override: Option<bool> = None;
    let mut phase_override: Option<f64> = None;
    let mut pretty = false;
    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "--help" | "-h" => {
                println!(
                    "Usage: bench3d [--case <name>] [--order <1..=8|auto>] [--target-error <f64>] [--h <m>] [--curved|--no-curved] [--phase <rad>] [--pretty]\n\n\
                     Cases: all, {}\n\
                     Opt-in cases: {}\n\
                     Default: --case all --order 2",
                    ALL_CASES.join(", "),
                    OPT_IN_CASES.join(", ")
                );
                std::process::exit(0);
            }
            "--case" => {
                let next = args.get(i + 1).ok_or("--case requires a value")?;
                case = next.clone();
                i += 1;
            }
            s if s.starts_with("--case=") => {
                case = s["--case=".len()..].to_string();
            }
            "--order" => {
                let next = args.get(i + 1).ok_or("--order requires a value")?;
                order = parse_order_cli(next)?;
                explicit_order = true;
                i += 1;
            }
            s if s.starts_with("--order=") => {
                let val = &s["--order=".len()..];
                order = parse_order_cli(val)?;
                explicit_order = true;
            }
            "--target-error" => {
                let next = args.get(i + 1).ok_or("--target-error requires a value")?;
                target_error = Some(parse_target_error_cli(next)?);
                i += 1;
            }
            s if s.starts_with("--target-error=") => {
                target_error = Some(parse_target_error_cli(&s["--target-error=".len()..])?);
            }
            "--h" => {
                let next = args.get(i + 1).ok_or("--h requires a value")?;
                let val = next.parse::<f64>().map_err(|_| format!("invalid --h value: {next}"))?;
                if !val.is_finite() || val <= 0.0 {
                    return Err(format!("invalid --h value: {next} (must be finite and > 0)"));
                }
                h_override = Some(val);
                i += 1;
            }
            s if s.starts_with("--h=") => {
                let raw = &s["--h=".len()..];
                let val = raw.parse::<f64>().map_err(|_| format!("invalid --h value: {raw}"))?;
                if !val.is_finite() || val <= 0.0 {
                    return Err(format!("invalid --h value: {raw} (must be finite and > 0)"));
                }
                h_override = Some(val);
            }
            "--curved" => curved_override = Some(true),
            "--no-curved" => curved_override = Some(false),
            "--phase" => {
                let next = args.get(i + 1).ok_or("--phase requires a value")?;
                let val = next.parse::<f64>().map_err(|_| format!("invalid --phase value: {next}"))?;
                if !val.is_finite() {
                    return Err(format!("invalid --phase value: {next} (must be finite)"));
                }
                phase_override = Some(val);
                i += 1;
            }
            s if s.starts_with("--phase=") => {
                let raw = &s["--phase=".len()..];
                let val = raw.parse::<f64>().map_err(|_| format!("invalid --phase value: {raw}"))?;
                if !val.is_finite() {
                    return Err(format!("invalid --phase value: {raw} (must be finite)"));
                }
                phase_override = Some(val);
            }
            "--pretty" => pretty = true,
            other => return Err(format!("unknown argument: {other}")),
        }
        i += 1;
    }
    if case != "all" && !ALL_CASES.contains(&case.as_str()) && !OPT_IN_CASES.contains(&case.as_str()) {
        return Err(format!(
            "unknown --case '{case}' (expected all or one of: {}, {})",
            ALL_CASES.join(", "),
            OPT_IN_CASES.join(", ")
        ));
    }
    Ok(Cli { case, order, explicit_order, target_error, h_override, curved_override, phase_override, pretty })
}

fn cmd(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command `{name}` failed: {err}"))
}

fn side(z: f64) -> String {
    format!("outer & plane(z = {z:e})")
}

fn load_chan_section() -> Result<ChanSection, String> {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..")
        .join("benchmarks")
        .join("validation")
        .join("photonics_benchmarks.json");
    let text = std::fs::read_to_string(&path).map_err(|e| format!("failed to read {}: {e}", path.display()))?;
    let ds: PhotonicsDataset =
        serde_json::from_str(&text).map_err(|e| format!("failed to parse {}: {e}", path.display()))?;
    Ok(ds.chan2012_mirror_cell)
}

/// Exact sorted eigenfrequencies (Hz) of an isotropic elastic box `[0, Lx] x [0, Ly] x [0, Lz]`
/// with sliding/roller symmetry BCs (`u . n = 0`, zero tangential traction) on all 6 faces.
///
/// For wave numbers `(nx, ny, nz)` with `m = count(n_i > 0) >= 1`:
/// there is always 1 longitudinal mode (`c_L`) and `m - 1` transverse polarizations (`c_T`).
fn exact_elastic_box_modes(lx: f64, ly: f64, lz: f64, e_pa: f64, nu: f64, rho: f64, count: usize) -> Vec<f64> {
    let mu = e_pa / (2.0 * (1.0 + nu));
    let lam = e_pa * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let c_l = ((lam + 2.0 * mu) / rho).sqrt();
    let c_t = (mu / rho).sqrt();

    let mut freqs = Vec::new();
    let n_max = 8usize;
    for nx in 0..=n_max {
        for ny in 0..=n_max {
            for nz in 0..=n_max {
                let active = usize::from(nx > 0) + usize::from(ny > 0) + usize::from(nz > 0);
                if active == 0 {
                    continue;
                }
                let k_over_pi = ((nx as f64 / lx).powi(2) + (ny as f64 / ly).powi(2) + (nz as f64 / lz).powi(2)).sqrt();
                freqs.push(0.5 * c_l * k_over_pi);
                for _ in 0..(active - 1) {
                    freqs.push(0.5 * c_t * k_over_pi);
                }
            }
        }
    }
    freqs.sort_by(f64::total_cmp);
    freqs.truncate(count);
    freqs
}

/// Parses stage durations from progress/solver log lines ending in `": <seconds> s"`.
fn parse_stage_timings(lines: &[String]) -> BTreeMap<String, f64> {
    let mut stages = BTreeMap::new();
    for line in lines {
        let trimmed = line.trim();
        let Some(body) = trimmed.strip_suffix(" s") else {
            continue;
        };
        let Some((label, secs_str)) = body.rsplit_once(": ") else {
            continue;
        };
        if let Ok(secs) = secs_str.trim().parse::<f64>() {
            if secs.is_finite() && secs >= 0.0 {
                let key = label.trim().to_string();
                if !key.is_empty() {
                    stages.insert(key, secs);
                }
            }
        }
    }
    stages
}

fn rel_error_stats(computed: &[f64], reference: &[f64]) -> (Vec<f64>, f64) {
    let errs: Vec<f64> = computed
        .iter()
        .zip(reference.iter())
        .map(|(c, r)| if r.abs() > 0.0 { (c - r).abs() / r.abs() } else { (c - r).abs() })
        .collect();
    let max_err = errs.iter().copied().fold(0.0_f64, f64::max);
    (errs, max_err)
}

struct SolveSummary {
    order: u8,
    cells: usize,
    dofs: usize,
    solver_kind: Option<String>,
    curved_cells: Option<usize>,
    freqs: Vec<f64>,
    estimated_rel_error: Option<f64>,
    estimated_error_method: Option<String>,
    timings: Timings,
    log: Vec<String>,
}

fn mesh_and_solve(e: &mut Engine, physics: &str) -> Result<SolveSummary, String> {
    let t_mesh = Instant::now();
    e.mesh_now().map_err(|err| format!("mesh_now failed: {err}"))?;
    let mesh_secs = t_mesh.elapsed().as_secs_f64();

    let model = e.model().ok_or("no model after mesh_now")?;
    let cells = model.mesh().n_cells();
    let curved_cells = model.report().and_then(|r| r.curved.as_ref()).map(|c| c.cells);

    let t_solve = Instant::now();
    let job_id = e.start_solve(None).map_err(|err| format!("start_solve failed: {err}"))?;
    e.wait(job_id).map_err(|err| format!("wait(solve) failed: {err}"))?;
    let solve_secs = t_solve.elapsed().as_secs_f64();
    let job_log = e.jobs().log(job_id);

    let (res, _stale) = e.result(physics).ok_or_else(|| format!("no result for physics '{physics}'"))?;
    let order = res.order;
    let dofs = res.dofs;
    let solve_reported = res.seconds;
    let solver_kind = res.diagnostics.as_ref().map(|d| d.solver_kind.clone());
    let sp_est = res.error_budget.as_ref().and_then(|b| b.spatial_discretization.as_ref());
    let estimated_rel_error = sp_est.map(|s| s.rel_bound);
    let estimated_error_method = sp_est.map(|s| s.method.clone());

    let mut freqs: Vec<f64> =
        res.solutions.iter().filter_map(|s| s.value.or_else(|| s.eigenvalue.map(|ev| ev[0]))).collect();
    freqs.sort_by(f64::total_cmp);

    let mut combined_log = Vec::new();
    for line in &res.log {
        combined_log.push(line.clone());
    }
    for line in &job_log {
        if !combined_log.contains(line) {
            combined_log.push(line.clone());
        }
    }
    let stages = parse_stage_timings(&combined_log);

    let timings = Timings { mesh: mesh_secs, solve: solve_secs, solve_reported, total: mesh_secs + solve_secs, stages };
    Ok(SolveSummary {
        order,
        cells,
        dofs,
        solver_kind,
        curved_cells,
        freqs,
        estimated_rel_error,
        estimated_error_method,
        timings,
        log: combined_log,
    })
}

fn run_elastic_box(
    case_name: &str,
    order_arg: OrderArg,
    target_error: Option<f64>,
    f_search: f64,
    h_override: Option<f64>,
    curved_override: Option<bool>,
) -> Result<BenchResult, String> {
    let h = h_override.unwrap_or(BOX_H);
    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": case_name, "dim": 3 }));
    cmd(&mut e, "add_box", json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [BOX_LX, BOX_LY, BOX_LZ] }));
    cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "solid", "input": "box" }] }));
    let mesh_args = match curved_override {
        Some(curved) => json!({ "h": h, "curved": curved }),
        None => json!({ "h": h }),
    };
    cmd(&mut e, "set_mesh", mesh_args);
    cmd(
        &mut e,
        "add_physics",
        add_physics_order_args(
            json!({
                "physics": "sms",
                "study": "eigenfrequency",
                "study_params": { "n_modes": 13, "f_search": f_search }
            }),
            order_arg,
            target_error,
            case_name,
        ),
    );
    cmd(
        &mut e,
        "set_material",
        json!({
            "physics": "sms",
            "region": "solid",
            "material": { "E": BOX_E_PA, "nu": BOX_NU, "rho": BOX_RHO }
        }),
    );
    let faces = [
        "outer & plane(x = 0)".to_string(),
        format!("outer & plane(x = {BOX_LX:e})"),
        "outer & plane(y = 0)".to_string(),
        format!("outer & plane(y = {BOX_LY:e})"),
        "outer & plane(z = 0)".to_string(),
        format!("outer & plane(z = {BOX_LZ:e})"),
    ];
    for face in &faces {
        cmd(
            &mut e,
            "add_condition",
            json!({ "physics": "sms", "on": face, "kind": "symmetry", "params": { "parity": "even" } }),
        );
    }

    let SolveSummary {
        order,
        cells,
        dofs,
        solver_kind,
        curved_cells,
        freqs,
        estimated_rel_error,
        estimated_error_method,
        timings,
        log,
    } = mesh_and_solve(&mut e, "sms")?;
    let n_compare = 12usize.min(freqs.len());
    let exact = exact_elastic_box_modes(BOX_LX, BOX_LY, BOX_LZ, BOX_E_PA, BOX_NU, BOX_RHO, n_compare);
    let computed: Vec<f64> = freqs.iter().copied().take(n_compare).collect();
    let (rel_errors, max_rel_error) = rel_error_stats(&computed, &exact);

    Ok(BenchResult {
        case: case_name.to_string(),
        order,
        cells,
        dofs,
        solver_kind,
        computed: freqs,
        computed_k0: None,
        reference: exact,
        reference_kind: "analytical_elastic_box_first_12_modes_hz".to_string(),
        reference_extra: Some(json!({
            "box_m": [BOX_LX, BOX_LY, BOX_LZ],
            "E_pa": BOX_E_PA,
            "nu": BOX_NU,
            "rho_kg_m3": BOX_RHO,
            "h_m": h,
            "f_search_hz": f_search,
            "n_modes_requested": 13,
            "n_modes_compared": n_compare,
        })),
        rel_errors,
        max_rel_error,
        estimated_rel_error,
        estimated_error_method,
        timings_secs: timings,
        peak_rss_bytes: nyx_engine::process::peak_memory().map(|(ws, _)| ws),
        curved_cells,
        log,
    })
}

fn run_elastic_box_1m(
    order_override: Option<OrderArg>,
    target_error: Option<f64>,
    h_override: Option<f64>,
) -> Result<BenchResult, String> {
    let order_arg = order_override.unwrap_or(OrderArg::Fixed(4));
    let h = h_override.unwrap_or(BOX_1M_H);
    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "elastic_box_1m", "dim": 3 }));
    cmd(&mut e, "add_box", json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [BOX_LX, BOX_LY, BOX_LZ] }));
    cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "solid", "input": "box" }] }));
    cmd(&mut e, "set_mesh", json!({ "h": h }));
    cmd(
        &mut e,
        "add_physics",
        add_physics_order_args(
            json!({
                "physics": "sms",
                "study": "eigenfrequency",
                "study_params": { "n_modes": 6, "f_search": 0.0 }
            }),
            order_arg,
            target_error,
            "elastic_box_1m",
        ),
    );
    cmd(
        &mut e,
        "set_material",
        json!({
            "physics": "sms",
            "region": "solid",
            "material": { "E": BOX_E_PA, "nu": BOX_NU, "rho": BOX_RHO }
        }),
    );
    let faces = [
        "outer & plane(x = 0)".to_string(),
        format!("outer & plane(x = {BOX_LX:e})"),
        "outer & plane(y = 0)".to_string(),
        format!("outer & plane(y = {BOX_LY:e})"),
        "outer & plane(z = 0)".to_string(),
        format!("outer & plane(z = {BOX_LZ:e})"),
    ];
    for face in &faces {
        cmd(
            &mut e,
            "add_condition",
            json!({ "physics": "sms", "on": face, "kind": "symmetry", "params": { "parity": "even" } }),
        );
    }

    let SolveSummary {
        order,
        cells,
        dofs,
        solver_kind,
        curved_cells,
        freqs,
        estimated_rel_error,
        estimated_error_method,
        timings,
        log,
    } = mesh_and_solve(&mut e, "sms")?;
    let n_compare = 6usize.min(freqs.len());
    let exact = exact_elastic_box_modes(BOX_LX, BOX_LY, BOX_LZ, BOX_E_PA, BOX_NU, BOX_RHO, n_compare);
    let computed: Vec<f64> = freqs.iter().copied().take(n_compare).collect();
    let (rel_errors, max_rel_error) = rel_error_stats(&computed, &exact);
    let peak_mem = nyx_engine::process::peak_memory();

    Ok(BenchResult {
        case: "elastic_box_1m".to_string(),
        order,
        cells,
        dofs,
        solver_kind,
        computed: freqs,
        computed_k0: None,
        reference: exact,
        reference_kind: "analytical_elastic_box_first_6_modes_hz".to_string(),
        reference_extra: Some(json!({
            "box_m": [BOX_LX, BOX_LY, BOX_LZ],
            "E_pa": BOX_E_PA,
            "nu": BOX_NU,
            "rho_kg_m3": BOX_RHO,
            "h_m": h,
            "f_search_hz": 0.0,
            "n_modes_requested": 6,
            "n_modes_compared": n_compare,
            "dofs_target": 1_000_000,
            "peak_commit_bytes": peak_mem.map(|(_, commit)| commit),
        })),
        rel_errors,
        max_rel_error,
        estimated_rel_error,
        estimated_error_method,
        timings_secs: timings,
        peak_rss_bytes: peak_mem.map(|(ws, _)| ws),
        curved_cells,
        log,
    })
}

/// Exact mirror-cell geometry setup reused from `crates/nyx-engine/tests/it/validation_photonics.rs`.
fn chan_cell(c: &ChanSection, h_si: f64, with_air: bool, curved_override: Option<bool>) -> Engine {
    let (half_a, half_w, half_t, air) = (0.5 * c.period_m, 0.5 * c.width_m, 0.5 * c.thickness_m, 1.0e-6);
    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "Chan 2012 mirror cell", "dim": 2 }));
    cmd(
        &mut e,
        "add_ellipse",
        json!({ "name": "hole", "center": [0.0, 0.0], "radii": [0.5 * c.hole_across_m, 0.5 * c.hole_along_m] }),
    );
    cmd(&mut e, "add_rect", json!({ "name": "strip", "min": [0.0, -half_a], "max": [half_w, half_a] }));
    cmd(&mut e, "add_difference", json!({ "name": "beam", "a": "strip", "b": ["hole"] }));
    let mut regions = vec![json!({ "name": "si", "input": "beam" })];
    let mut layers = vec![json!({ "thickness": half_t, "n": (half_t / h_si).round().max(1.0) as usize })];
    if with_air {
        cmd(&mut e, "add_rect", json!({ "name": "cell", "min": [0.0, -half_a], "max": [air, half_a] }));
        regions.insert(0, json!({ "name": "air", "input": "cell" }));
        layers.push(json!({ "thickness": 0.2e-6, "n": 3, "fill": "air" }));
        layers.push(json!({ "thickness": air - half_t - 0.2e-6, "n": 5, "fill": "air" }));
    }
    cmd(&mut e, "add_overlay", json!({ "regions": regions }));
    if with_air {
        cmd(&mut e, "add_size", json!({ "sel": "region(si)", "h": h_si }));
    }
    cmd(
        &mut e,
        "add_periodic",
        json!({ "sel_a": side(-half_a), "sel_b": side(half_a), "translation": [0.0, 0.0, c.period_m] }),
    );
    let h = if with_air { 2.5 * h_si } else { h_si };
    let curved = curved_override.unwrap_or(with_air);
    cmd(&mut e, "set_mesh", json!({ "h": h, "sweep": layers, "sweep_axis": "Z", "curved": curved }));
    e
}

fn run_chan2012_mechanics(
    order_arg: OrderArg,
    target_error: Option<f64>,
    h_override: Option<f64>,
    curved_override: Option<bool>,
    phase_override: Option<f64>,
) -> Result<BenchResult, String> {
    let c = load_chan_section()?;
    let half_a = 0.5 * c.period_m;
    let h_si = h_override.unwrap_or(CHAN_H_SI);
    let phase = phase_override.unwrap_or(0.0);
    let mut e = chan_cell(&c, h_si, false, curved_override);
    let toml = format!(
        "format = 2\nname = \"beam_si\"\nkind = \"semiconductor\"\npoint_group = \"m-3m\"\ndensity = \"{} kg/m^3\"\nsource = \"Chan 2012\"\n\
         [elastic]\nclass = \"cubic\"\nunit = \"Pa\"\nc11 = {}\nc12 = {}\nc44 = {}\nsource = \"Chan 2012\"\n",
        c.rho_kg_m3, c.c11_pa, c.c12_pa, c.c44_pa
    );
    cmd(&mut e, "add_material", json!({ "name": "beam_si", "toml": toml }));
    cmd(
        &mut e,
        "add_physics",
        add_physics_order_args(
            json!({ "physics": "sms", "study": "eigenfrequency", "study_params": { "n_modes": 3, "f_search": 2.0e9 } }),
            order_arg,
            target_error,
            "chan2012_mechanics",
        ),
    );
    cmd(&mut e, "set_material", json!({ "physics": "sms", "region": "si", "material": "beam_si" }));
    for plane in ["outer & plane(x = 0)", "zmin"] {
        cmd(
            &mut e,
            "add_condition",
            json!({ "physics": "sms", "on": plane, "kind": "symmetry", "params": { "parity": "even" } }),
        );
    }
    cmd(&mut e, "set_param", json!({ "name": "phase", "value": phase }));
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "sms", "on": side(half_a), "kind": "periodic", "params": { "dest": side(-half_a), "phase": "phase" } }),
    );

    let SolveSummary {
        order,
        cells,
        dofs,
        solver_kind,
        curved_cells,
        freqs,
        estimated_rel_error,
        estimated_error_method,
        timings,
        log,
    } = mesh_and_solve(&mut e, "sms")?;
    let compared: Vec<f64> = if freqs.len() >= 3 { vec![freqs[1], freqs[2]] } else { freqs.clone() };
    let reference = CHAN_MECH_NGSOLVE_REF.to_vec();
    let (rel_errors, max_rel_error) = rel_error_stats(&compared, &reference);
    let paper_breathing = c.mechanical_targets.get(2).map(|t| t.reference_value);

    Ok(BenchResult {
        case: "chan2012_mechanics".to_string(),
        order,
        cells,
        dofs,
        solver_kind,
        computed: freqs,
        computed_k0: None,
        reference,
        reference_kind: "ngsolve_sec2_3_gamma_breathing_and_next_hz".to_string(),
        reference_extra: Some(json!({
            "h_si_m": h_si,
            "phase_rad": phase,
            "compared_mode_indices": [1, 2],
            "paper_breathing_target_hz": paper_breathing,
        })),
        rel_errors,
        max_rel_error,
        estimated_rel_error,
        estimated_error_method,
        timings_secs: timings,
        peak_rss_bytes: nyx_engine::process::peak_memory().map(|(ws, _)| ws),
        curved_cells,
        log,
    })
}

fn run_chan2012_optics(
    order_arg: OrderArg,
    target_error: Option<f64>,
    h_override: Option<f64>,
    curved_override: Option<bool>,
    phase_override: Option<f64>,
) -> Result<BenchResult, String> {
    let c = load_chan_section()?;
    let half_a = 0.5 * c.period_m;
    let h_si = h_override.unwrap_or(CHAN_H_SI);
    let phase = phase_override.unwrap_or(PI);
    let mut e = chan_cell(&c, h_si, true, curved_override);
    cmd(
        &mut e,
        "add_physics",
        add_physics_order_args(
            json!({ "physics": "ems", "study": "cavity", "study_params": { "f_search": 1.8e14, "n_modes": 4 } }),
            order_arg,
            target_error,
            "chan2012_optics",
        ),
    );
    for (region, eps) in [("air", 1.0), ("si", c.n_si * c.n_si)] {
        cmd(&mut e, "set_material", json!({ "physics": "ems", "region": region, "material": { "eps_r": eps } }));
    }
    cmd(&mut e, "add_condition", json!({ "physics": "ems", "on": "zmin", "kind": "pmc", "params": {} }));
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": side(half_a), "kind": "periodic", "params": { "dest": side(-half_a), "phase": phase } }),
    );

    let SolveSummary {
        order,
        cells,
        dofs,
        solver_kind,
        curved_cells,
        freqs,
        estimated_rel_error,
        estimated_error_method,
        timings,
        log,
    } = mesh_and_solve(&mut e, "ems")?;
    let compared: Vec<f64> = freqs.iter().copied().take(2).collect();
    let reference: Vec<f64> = c.optical_targets.iter().map(|t| t.reference_value).collect();
    let (rel_errors, max_rel_error) = rel_error_stats(&compared, &reference);

    Ok(BenchResult {
        case: "chan2012_optics".to_string(),
        order,
        cells,
        dofs,
        solver_kind,
        computed: freqs,
        computed_k0: None,
        reference,
        reference_kind: "photonics_benchmarks_json_optical_gap_edges_X_hz".to_string(),
        reference_extra: Some(json!({
            "h_si_m": h_si,
            "phase_rad": phase,
            "compared_mode_indices": [0, 1],
        })),
        rel_errors,
        max_rel_error,
        estimated_rel_error,
        estimated_error_method,
        timings_secs: timings,
        peak_rss_bytes: nyx_engine::process::peak_memory().map(|(ws, _)| ws),
        curved_cells,
        log,
    })
}

fn run_metal_sphere(
    order_arg: OrderArg,
    target_error: Option<f64>,
    h_override: Option<f64>,
    curved_override: Option<bool>,
) -> Result<BenchResult, String> {
    let f_tm11 = C0 * SPHERE_TM11_X / (2.0 * PI * SPHERE_R);
    let f_search = 0.9 * f_tm11;
    let h = h_override.unwrap_or(SPHERE_H);
    let curved = curved_override.unwrap_or(true);

    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "PEC spherical cavity", "dim": 3 }));
    cmd(&mut e, "add_sphere", json!({ "name": "cavity", "center": [0.0, 0.0, 0.0], "r": SPHERE_R }));
    cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "air", "input": "cavity" }] }));
    cmd(&mut e, "set_mesh", json!({ "h": h, "curved": curved }));
    cmd(
        &mut e,
        "add_physics",
        add_physics_order_args(
            json!({
                "physics": "ems",
                "study": "cavity",
                "study_params": { "f_search": f_search, "n_modes": 4 }
            }),
            order_arg,
            target_error,
            "metal_sphere",
        ),
    );
    cmd(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0, "mu_r": 1.0 } }),
    );

    let SolveSummary {
        order,
        cells,
        dofs,
        solver_kind,
        curved_cells,
        freqs,
        estimated_rel_error,
        estimated_error_method,
        timings,
        log,
    } = mesh_and_solve(&mut e, "ems")?;
    let compared: Vec<f64> = freqs.iter().copied().take(3).collect();
    let reference = vec![f_tm11; compared.len()];
    let (rel_errors, max_rel_error) = rel_error_stats(&compared, &reference);

    Ok(BenchResult {
        case: "metal_sphere".to_string(),
        order,
        cells,
        dofs,
        solver_kind,
        computed: freqs,
        computed_k0: None,
        reference,
        reference_kind: "analytical_pec_sphere_tm11_triplet_hz".to_string(),
        reference_extra: Some(json!({
            "radius_m": SPHERE_R,
            "h_m": h,
            "curved_requested": curved,
            "tm11_k0_r": SPHERE_TM11_X,
            "f_search_hz": f_search,
        })),
        rel_errors,
        max_rel_error,
        estimated_rel_error,
        estimated_error_method,
        timings_secs: timings,
        peak_rss_bytes: nyx_engine::process::peak_memory().map(|(ws, _)| ws),
        curved_cells,
        log,
    })
}

fn run_dielectric_block(
    order_arg: OrderArg,
    target_error: Option<f64>,
    h_override: Option<f64>,
    curved_override: Option<bool>,
) -> Result<BenchResult, String> {
    let f_ref = C0 * BLOCK_K0_REF / (2.0 * PI);
    let f_search = 0.9 * f_ref;
    let h = h_override.unwrap_or(BLOCK_H);

    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "Dielectric block in PEC cavity", "dim": 3 }));
    cmd(
        &mut e,
        "add_box",
        json!({
            "name": "outer_box",
            "min": [-BLOCK_OUTER_HALF, -BLOCK_OUTER_HALF, -BLOCK_OUTER_HALF],
            "max": [BLOCK_OUTER_HALF, BLOCK_OUTER_HALF, BLOCK_OUTER_HALF]
        }),
    );
    cmd(
        &mut e,
        "add_box",
        json!({
            "name": "diel_block",
            "min": [-BLOCK_INNER_HALF, -BLOCK_INNER_HALF, -BLOCK_INNER_HALF],
            "max": [BLOCK_INNER_HALF, BLOCK_INNER_HALF, BLOCK_INNER_HALF]
        }),
    );
    cmd(
        &mut e,
        "add_overlay",
        json!({
            "regions": [
                { "name": "air", "input": "outer_box" },
                { "name": "dielectric", "input": "diel_block" }
            ]
        }),
    );
    // Uniform h = 0.25 hits the +/-0.5 block planes exactly on the lattice grid (volumes 7.0 and 1.0, zero warnings).
    let mesh_args = match curved_override {
        Some(curved) => json!({ "h": h, "curved": curved }),
        None => json!({ "h": h }),
    };
    cmd(&mut e, "set_mesh", mesh_args);
    cmd(
        &mut e,
        "add_physics",
        add_physics_order_args(
            json!({
                "physics": "ems",
                "study": "cavity",
                "study_params": { "f_search": f_search, "n_modes": 4 }
            }),
            order_arg,
            target_error,
            "dielectric_block",
        ),
    );
    cmd(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0, "mu_r": 1.0 } }),
    );
    cmd(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "dielectric", "material": { "eps_r": BLOCK_EPS_R, "mu_r": 1.0 } }),
    );

    let SolveSummary {
        order,
        cells,
        dofs,
        solver_kind,
        curved_cells,
        freqs,
        estimated_rel_error,
        estimated_error_method,
        timings,
        log,
    } = mesh_and_solve(&mut e, "ems")?;
    let k0s: Vec<f64> = freqs.iter().map(|f| 2.0 * PI * f / C0).collect();
    let compared: Vec<f64> = freqs.iter().copied().take(1).collect();
    let reference = vec![f_ref];
    let (rel_errors, max_rel_error) = rel_error_stats(&compared, &reference);

    Ok(BenchResult {
        case: "dielectric_block".to_string(),
        order,
        cells,
        dofs,
        solver_kind,
        computed: freqs,
        computed_k0: Some(k0s),
        reference,
        reference_kind: "extrapolated_3grid_exact_volume_k0_1.46721_hz".to_string(),
        reference_extra: Some(json!({
            "outer_half_m": BLOCK_OUTER_HALF,
            "inner_half_m": BLOCK_INNER_HALF,
            "eps_r_block": BLOCK_EPS_R,
            "h_m": h,
            "k0_reference_extrapolated": BLOCK_K0_REF,
            "plan_sec2_5_k0_range": [1.4896, 1.4898],
            "reference_is_extrapolated": true,
            "nyx_note": "Both lattice (tets) and swept (prisms) exact-volume meshes of [-0.5,0.5]^3 in [-1,1]^3 with eps_r=12.1 converge from below to k0~1.467 rather than 1.4897",
            "f_search_hz": f_search,
        })),
        rel_errors,
        max_rel_error,
        estimated_rel_error,
        estimated_error_method,
        timings_secs: timings,
        peak_rss_bytes: nyx_engine::process::peak_memory().map(|(ws, _)| ws),
        curved_cells,
        log,
    })
}

fn run_dielectric_block_graded(
    order_arg: OrderArg,
    target_error: Option<f64>,
    h_override: Option<f64>,
    curved_override: Option<bool>,
) -> Result<BenchResult, String> {
    let f_ref = C0 * BLOCK_GRADED_K0_REF / (2.0 * PI);
    let f_search = 0.9 * f_ref;
    let h = h_override.unwrap_or(0.85);

    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "Dielectric block in PEC cavity (edge-graded swept hp)", "dim": 2 }));
    cmd(
        &mut e,
        "add_rect",
        json!({
            "name": "outer_rect",
            "min": [-BLOCK_OUTER_HALF, -BLOCK_OUTER_HALF],
            "max": [BLOCK_OUTER_HALF, BLOCK_OUTER_HALF]
        }),
    );
    cmd(
        &mut e,
        "add_rect",
        json!({
            "name": "diel_rect",
            "min": [-BLOCK_INNER_HALF, -BLOCK_INNER_HALF],
            "max": [BLOCK_INNER_HALF, BLOCK_INNER_HALF]
        }),
    );
    cmd(
        &mut e,
        "add_overlay",
        json!({
            "regions": [
                { "name": "air", "input": "outer_rect" },
                { "name": "dielectric", "input": "diel_rect" }
            ]
        }),
    );
    let mut mesh_args = json!({
        "h": h,
        "edge_grading": true,
        "sweep_axis": "Z",
        "sweep": [
            { "thickness": 0.5, "n": 2, "fill": "air" },
            { "thickness": 1.0, "n": 3 },
            { "thickness": 0.5, "n": 2, "fill": "air" }
        ]
    });
    if let Some(curved) = curved_override {
        mesh_args["curved"] = json!(curved);
    }
    cmd(&mut e, "set_mesh", mesh_args);
    cmd(
        &mut e,
        "add_physics",
        add_physics_order_args(
            json!({
                "physics": "ems",
                "study": "cavity",
                "study_params": { "f_search": f_search, "n_modes": 4 }
            }),
            order_arg,
            target_error,
            "dielectric_block_graded",
        ),
    );
    cmd(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0, "mu_r": 1.0 } }),
    );
    cmd(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "dielectric", "material": { "eps_r": BLOCK_EPS_R, "mu_r": 1.0 } }),
    );

    let SolveSummary {
        order,
        cells,
        dofs,
        solver_kind,
        curved_cells,
        freqs,
        estimated_rel_error,
        estimated_error_method,
        timings,
        log,
    } = mesh_and_solve(&mut e, "ems")?;
    let k0s: Vec<f64> = freqs.iter().map(|f| 2.0 * PI * f / C0).collect();
    let compared: Vec<f64> = freqs.iter().copied().take(1).collect();
    let reference = vec![f_ref];
    let (rel_errors, max_rel_error) = rel_error_stats(&compared, &reference);

    Ok(BenchResult {
        case: "dielectric_block_graded".to_string(),
        order,
        cells,
        dofs,
        solver_kind,
        computed: freqs,
        computed_k0: Some(k0s),
        reference,
        reference_kind: "octant_hp_converged_k0_1.4672957_hz".to_string(),
        reference_extra: Some(json!({
            "outer_half_m": BLOCK_OUTER_HALF,
            "inner_half_m": BLOCK_INNER_HALF,
            "eps_r_block": BLOCK_EPS_R,
            "h_m": h,
            "edge_grading": true,
            "k0_reference": BLOCK_GRADED_K0_REF,
            "k0_uncertainty_abs": 1e-6,
            "f_search_hz": f_search,
        })),
        rel_errors,
        max_rel_error,
        estimated_rel_error,
        estimated_error_method,
        timings_secs: timings,
        peak_rss_bytes: nyx_engine::process::peak_memory().map(|(ws, _)| ws),
        curved_cells,
        log,
    })
}

#[derive(Clone, Copy, Debug)]
struct C64 {
    re: f64,
    im: f64,
}

impl C64 {
    const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }

    fn add(self, rhs: Self) -> Self {
        Self::new(self.re + rhs.re, self.im + rhs.im)
    }

    fn sub(self, rhs: Self) -> Self {
        Self::new(self.re - rhs.re, self.im - rhs.im)
    }

    fn mul(self, rhs: Self) -> Self {
        Self::new(self.re * rhs.re - self.im * rhs.im, self.re * rhs.im + self.im * rhs.re)
    }

    fn div(self, rhs: Self) -> Self {
        let d = rhs.re * rhs.re + rhs.im * rhs.im;
        Self::new((self.re * rhs.re + self.im * rhs.im) / d, (self.im * rhs.re - self.re * rhs.im) / d)
    }

    fn scale(self, s: f64) -> Self {
        Self::new(self.re * s, self.im * s)
    }

    fn exp(self) -> Self {
        let er = self.re.exp();
        Self::new(er * self.im.cos(), er * self.im.sin())
    }
}

/// Spherical Bessel function `j_l(z)` via convergent power series (accurate for `|z| < 20`).
fn spherical_bessel_j(l: usize, z: C64) -> C64 {
    let mut denom = 1.0_f64;
    for m in 0..l {
        denom *= (2 * m + 3) as f64;
    }
    let mut term = C64::new(1.0 / denom, 0.0);
    for _ in 0..l {
        term = term.mul(z);
    }
    let mut sum = term;
    let z2 = z.mul(z).scale(-0.5);
    for k in 1..150 {
        term = term.mul(z2).scale(1.0 / ((k * (2 * l + 2 * k + 1)) as f64));
        sum = sum.add(term);
        if term.abs() <= 1e-16 * sum.abs() {
            break;
        }
    }
    sum
}

/// Riccati-Bessel function `psi_l(z) = z j_l(z)` and its derivative `psi_l'(z)`.
fn riccati_psi_and_deriv(l: usize, z: C64) -> (C64, C64) {
    let jl = spherical_bessel_j(l, z);
    let jlm1 = if l > 0 {
        spherical_bessel_j(l - 1, z)
    } else {
        // cos(z) / z = (e^{iz} + e^{-iz}) / (2z)
        let iz = C64::new(-z.im, z.re);
        let miz = C64::new(z.im, -z.re);
        iz.exp().add(miz.exp()).scale(0.5).div(z)
    };
    (z.mul(jl), z.mul(jlm1).sub(jl.scale(l as f64)))
}

/// Outgoing Riccati-Hankel function `xi_l^(1)(z) = z h_l^(1)(z)` and its derivative `xi_l^(1)'(z)`.
fn riccati_xi1_and_deriv(l: usize, z: C64) -> (C64, C64) {
    let e_iz = C64::new(-z.im, z.re).exp();
    let inv_z = C64::new(1.0, 0.0).div(z);
    let inv_z2 = inv_z.mul(inv_z);
    let h0 = e_iz.mul(C64::new(0.0, -1.0)).mul(inv_z);
    let mut h_prev = h0;
    let mut h_curr = if l >= 1 { e_iz.mul(inv_z.scale(-1.0).sub(inv_z2.mul(C64::new(0.0, 1.0)))) } else { h0 };
    if l >= 2 {
        for n in 1..l {
            let h_next = inv_z.scale((2 * n + 1) as f64).mul(h_curr).sub(h_prev);
            h_prev = h_curr;
            h_curr = h_next;
        }
    }
    let hl = if l == 0 { h0 } else { h_curr };
    let hlm1 = if l == 0 { e_iz.mul(inv_z) } else { h_prev };
    (z.mul(hl), z.mul(hlm1).sub(hl.scale(l as f64)))
}

/// Analytical complex Mie `TE_{l}` root `x = k0 * r_core` via Newton iteration on
/// `n * psi_l'(n x) * xi_l^(1)(x) - psi_l(n x) * xi_l^(1)'(x) = 0`.
fn exact_mie_te_root(l: usize, eps_r: f64, x_init: f64) -> Result<(f64, f64, f64), String> {
    let n = eps_r.sqrt();
    let f = |z: C64| {
        let (p, dp) = riccati_psi_and_deriv(l, z.scale(n));
        let (h, dh) = riccati_xi1_and_deriv(l, z);
        dp.scale(n).mul(h).sub(p.mul(dh))
    };
    let mut x = C64::new(x_init, -1e-3);
    for _ in 0..50 {
        let fx = f(x);
        let eps = 1e-7 * (1.0 + x.abs());
        let step = C64::new(eps, 0.0);
        let dfx = f(x.add(step)).sub(f(x.sub(step))).scale(0.5 / eps);
        let dx = fx.div(dfx);
        let dx = if dx.abs() > 0.25 { dx.scale(0.25 / dx.abs()) } else { dx };
        x = x.sub(dx);
        if dx.abs() <= 1e-13 * x.abs() {
            if f(x).abs() > 1e-8 || !x.re.is_finite() || !x.im.is_finite() || x.im == 0.0 {
                return Err(format!("Mie TE_{l} root did not converge cleanly: {x:?}"));
            }
            let q = x.re / (2.0 * x.im.abs());
            return Ok((x.re, x.im, q));
        }
    }
    Err(format!("Mie TE_{l} Newton iteration exceeded 50 steps at x={x:?}"))
}

fn median_f64(values: &[f64]) -> f64 {
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let m = sorted.len();
    if m == 0 {
        f64::NAN
    } else if m % 2 == 1 {
        sorted[m / 2]
    } else {
        0.5 * (sorted[m / 2 - 1] + sorted[m / 2])
    }
}

fn exact_scalar_num(res: &nyx_physics::SolveResult, name: &str) -> Option<f64> {
    res.scalars.iter().find(|(n, _)| n == name).and_then(|(_, v)| match v {
        nyx_physics::Scalar::Num(x) => Some(*x),
        nyx_physics::Scalar::Text(_) => None,
    })
}

fn run_dielectric_sphere_q(
    order_arg: OrderArg,
    target_error: Option<f64>,
    h_override: Option<f64>,
    curved_override: Option<bool>,
) -> Result<BenchResult, String> {
    let (x_re, x_im, q_exact) = exact_mie_te_root(DIEL_SPHERE_L, DIEL_SPHERE_EPS_R, 2.33)?;
    let f_exact = C0 * x_re / (2.0 * PI * DIEL_SPHERE_R_CORE);
    let f_im_exact = C0 * x_im / (2.0 * PI * DIEL_SPHERE_R_CORE);
    let h_core = h_override.unwrap_or(DIEL_SPHERE_H);
    let h_outer = (2.0 * h_core).clamp(0.020, 0.032);
    let curved = curved_override.unwrap_or(true);

    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "Silicon dielectric sphere Mie Q (1/8 octant)", "dim": 3 }));
    cmd(&mut e, "add_box", json!({ "name": "oct_box", "min": [0.0, 0.0, 0.0], "max": [0.12, 0.12, 0.12] }));
    cmd(&mut e, "add_sphere", json!({ "name": "core_sph", "center": [0.0, 0.0, 0.0], "r": DIEL_SPHERE_R_CORE }));
    cmd(&mut e, "add_sphere", json!({ "name": "air_sph", "center": [0.0, 0.0, 0.0], "r": DIEL_SPHERE_R_AIR }));
    cmd(&mut e, "add_intersect", json!({ "name": "core_oct", "ids": ["core_sph", "oct_box"] }));
    cmd(&mut e, "add_intersect", json!({ "name": "air_oct", "ids": ["air_sph", "oct_box"] }));
    cmd(
        &mut e,
        "add_overlay",
        json!({
            "regions": [
                { "name": "air", "input": "air_oct" },
                { "name": "core", "input": "core_oct" }
            ]
        }),
    );
    cmd(
        &mut e,
        "add_absorbing_layer",
        json!({
            "name": "pml",
            "coord": "Spherical",
            "mode": "Outward",
            "center": [0.0, 0.0, 0.0],
            "thickness": DIEL_SPHERE_R_PML - DIEL_SPHERE_R_AIR,
            "layers": 4,
            "grading": DIEL_SPHERE_PML_ORDER,
            "layer_grading": 1.0
        }),
    );
    cmd(&mut e, "add_size", json!({ "sel": "region(core)", "h": h_core }));
    cmd(&mut e, "set_mesh", json!({ "h": h_outer, "curved": curved, "adapt_scale": 1.0 }));
    cmd(
        &mut e,
        "add_physics",
        add_physics_order_args(
            json!({
                "physics": "ems",
                "study": "cavity",
                "study_params": { "f_search": f_exact, "n_modes": DIEL_SPHERE_N_MODES }
            }),
            order_arg,
            target_error,
            "dielectric_sphere_q",
        ),
    );
    cmd(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "core", "material": { "eps_r": DIEL_SPHERE_EPS_R, "mu_r": 1.0 } }),
    );
    cmd(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0, "mu_r": 1.0 } }),
    );
    for plane in ["outer & plane(x = 0)", "outer & plane(y = 0)"] {
        cmd(&mut e, "add_condition", json!({ "physics": "ems", "on": plane, "kind": "pec", "params": {} }));
    }
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "outer & plane(z = 0)", "kind": "pmc", "params": {} }),
    );
    cmd(
        &mut e,
        "add_pml_conditions",
        json!({
            "physics": "ems",
            "strength": DIEL_SPHERE_PML_STRENGTH,
            "auto_scale": false
        }),
    );

    let t_mesh = Instant::now();
    e.mesh_now().map_err(|err| format!("mesh_now failed: {err}"))?;
    let mesh_secs = t_mesh.elapsed().as_secs_f64();

    let model = e.model().ok_or("no model after mesh_now")?;
    let cells = model.mesh().n_cells();
    let curved_cells = model.report().and_then(|r| r.curved.as_ref()).map(|c| c.cells);
    let mesh_warnings: Vec<String> = model.report().map(|r| r.warnings.clone()).unwrap_or_default();
    let core_label = model.labels().domains.iter().find(|d| d.name == "core").map(|d| d.id).unwrap_or(3);
    let (core_volume_m3, core_curved_cells, geom_order) = match model.mesh().as_ref() {
        nyx_physics::Mesh::D3(cm) => {
            let md = femcore::mesh::mixed::MixedDiscretisation::from_cell_mesh(cm)
                .map_err(|err| format!("MixedDiscretisation::from_cell_mesh failed: {err}"))?;
            let mut vol = 0.0_f64;
            let mut c_curved = 0usize;
            for ci in 0..md.n_cells() {
                if md.cell_labels[ci] == core_label {
                    if md.cell_is_curved(ci) {
                        c_curved += 1;
                    }
                    vol += femcore::fem_mixed::IsoparametricCell::from_mesh(&md, ci).measure();
                }
            }
            (vol, c_curved, cm.geom_order())
        }
        _ => (f64::NAN, 0, 1),
    };
    let core_volume_exact_m3 = (1.0 / 8.0) * (4.0 / 3.0) * PI * DIEL_SPHERE_R_CORE.powi(3);
    let core_volume_rel_err = (core_volume_m3 - core_volume_exact_m3).abs() / core_volume_exact_m3;

    let t_solve = Instant::now();
    let job_id = e.start_solve(None).map_err(|err| format!("start_solve failed: {err}"))?;
    e.wait(job_id).map_err(|err| format!("wait(solve) failed: {err}"))?;
    let solve_secs = t_solve.elapsed().as_secs_f64();
    let job_log = e.jobs().log(job_id);

    let (res, _stale) = e.result("ems").ok_or("no result for physics 'ems'")?;
    let order = res.order;
    let dofs = res.dofs;
    let solve_reported = res.seconds;
    let solver_kind = res.diagnostics.as_ref().map(|d| d.solver_kind.clone());
    let sp_est = res.error_budget.as_ref().and_then(|b| b.spatial_discretization.as_ref());
    let estimated_rel_error = sp_est.map(|s| s.rel_bound);
    let estimated_error_method = sp_est.map(|s| s.method.clone());

    let mut combined_log = res.log.clone();
    for line in &job_log {
        if !combined_log.contains(line) {
            combined_log.push(line.clone());
        }
    }
    let stages = parse_stage_timings(&combined_log);
    let timings = Timings { mesh: mesh_secs, solve: solve_secs, solve_reported, total: mesh_secs + solve_secs, stages };

    let mut freqs = Vec::with_capacity(res.solutions.len());
    let mut mode_rows = Vec::with_capacity(res.solutions.len());
    let mut te51_f = Vec::new();
    let mut te51_q = Vec::new();
    let mut suspicious_modes = Vec::new();
    for (j, sol) in res.solutions.iter().enumerate() {
        let f_re = sol.value.or_else(|| sol.eigenvalue.map(|ev| ev[0])).unwrap_or(f64::NAN);
        let f_im = sol.eigenvalue.map(|ev| ev[1]).unwrap_or(0.0);
        let q = exact_scalar_num(res, &format!("Q{}", j + 1)).unwrap_or_else(|| {
            if f_im.abs() > 0.0 {
                f_re / (2.0 * f_im.abs())
            } else {
                f64::INFINITY
            }
        });
        let lf = exact_scalar_num(res, &format!("layer fraction {}", j + 1)).unwrap_or(f64::NAN);
        let dom_core = exact_scalar_num(res, &format!("share in core {}", j + 1))
            .or_else(|| exact_scalar_num(res, &format!("share in domain {core_label} {}", j + 1)))
            .unwrap_or(f64::NAN);
        let f_rel = (f_re - f_exact).abs() / f_exact;
        // TE_{5,1} is isolated within ~1.5% above TM_{4,1} (x=2.2914, Q=898) and ~10% below TE_{3,1} (x=2.5611, Q=54).
        let is_te51 = lf < 0.25 && f_rel < 0.008 && q > 2000.0;
        if is_te51 {
            te51_f.push(f_re);
            te51_q.push(q);
        } else if lf < 0.25 && (f_re < 0.7 * f_exact || f_re > 1.3 * f_exact) {
            suspicious_modes.push(json!({ "index": j + 1, "f_re": f_re, "f_im": f_im, "q": q, "layer_fraction": lf }));
        }
        freqs.push(f_re);
        mode_rows.push(json!({
            "index": j + 1,
            "f_re_hz": f_re,
            "f_im_hz": f_im,
            "f_rel_err": f_rel,
            "q": q,
            "q_rel_err": if q.is_finite() { (q - q_exact).abs() / q_exact } else { f64::INFINITY },
            "layer_fraction": lf,
            "share_core": dom_core,
            "is_te51": is_te51,
        }));
    }
    freqs.sort_by(f64::total_cmp);

    let (f_med, q_med, f_rel_err, q_rel_err, q_min, q_max, q_rel_worst, f_rel_worst) = if !te51_q.is_empty() {
        let f_m = median_f64(&te51_f);
        let q_m = median_f64(&te51_q);
        let q_lo = te51_q.iter().copied().fold(f64::INFINITY, f64::min);
        let q_hi = te51_q.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let q_w = te51_q.iter().map(|&q| (q - q_exact).abs() / q_exact).fold(0.0_f64, f64::max);
        let f_w = te51_f.iter().map(|&f| (f - f_exact).abs() / f_exact).fold(0.0_f64, f64::max);
        (f_m, q_m, (f_m - f_exact).abs() / f_exact, (q_m - q_exact).abs() / q_exact, q_lo, q_hi, q_w, f_w)
    } else {
        (f64::NAN, f64::NAN, f64::INFINITY, f64::INFINITY, f64::NAN, f64::NAN, f64::INFINITY, f64::INFINITY)
    };
    let rel_errors = vec![f_rel_err, q_rel_err];
    let max_rel_error = f_rel_err.max(q_rel_err);

    Ok(BenchResult {
        case: "dielectric_sphere_q".to_string(),
        order,
        cells,
        dofs,
        solver_kind,
        computed: freqs,
        computed_k0: None,
        reference: vec![f_exact, q_exact],
        reference_kind: "analytical_mie_te51_complex_root_and_Q".to_string(),
        reference_extra: Some(json!({
            "r_core_m": DIEL_SPHERE_R_CORE,
            "r_air_m": DIEL_SPHERE_R_AIR,
            "r_pml_m": DIEL_SPHERE_R_PML,
            "eps_r": DIEL_SPHERE_EPS_R,
            "pml_strength": DIEL_SPHERE_PML_STRENGTH,
            "pml_order": DIEL_SPHERE_PML_ORDER,
            "h_core_m": h_core,
            "h_outer_m": h_outer,
            "symmetry": "octant_1_8_pec_xy_pmc_z",
            "curved_requested": curved,
            "geom_order": geom_order,
            "core_curved_cells": core_curved_cells,
            "core_volume_m3": core_volume_m3,
            "core_volume_exact_m3": core_volume_exact_m3,
            "core_volume_rel_err": core_volume_rel_err,
            "k0_r_exact_re": x_re,
            "k0_r_exact_im": x_im,
            "f_exact_hz": f_exact,
            "f_im_exact_hz": f_im_exact,
            "q_exact": q_exact,
            "te51_count": te51_q.len(),
            "f_re_median_hz": f_med,
            "q_median": q_med,
            "q_min": q_min,
            "q_max": q_max,
            "f_rel_err_median": f_rel_err,
            "f_rel_err_worst": f_rel_worst,
            "q_rel_err_median": q_rel_err,
            "q_rel_err_worst": q_rel_worst,
            "suspicious_modes": suspicious_modes,
            "mesh_warnings": mesh_warnings,
            "modes": mode_rows,
        })),
        rel_errors,
        max_rel_error,
        estimated_rel_error,
        estimated_error_method,
        timings_secs: timings,
        peak_rss_bytes: nyx_engine::process::peak_memory().map(|(ws, _)| ws),
        curved_cells,
        log: combined_log,
    })
}

fn run_case(name: &str, cli: &Cli) -> Result<BenchResult, String> {
    match name {
        "elastic_box_shift0" => {
            run_elastic_box(name, cli.order, cli.target_error, 0.0, cli.h_override, cli.curved_override)
        }
        "elastic_box_shift3ghz" => {
            run_elastic_box(name, cli.order, cli.target_error, 3.0e9, cli.h_override, cli.curved_override)
        }
        "elastic_box_1m" => {
            run_elastic_box_1m(cli.explicit_order.then_some(cli.order), cli.target_error, cli.h_override)
        }
        "chan2012_mechanics" => {
            run_chan2012_mechanics(cli.order, cli.target_error, cli.h_override, cli.curved_override, cli.phase_override)
        }
        "chan2012_optics" => {
            run_chan2012_optics(cli.order, cli.target_error, cli.h_override, cli.curved_override, cli.phase_override)
        }
        "metal_sphere" => run_metal_sphere(cli.order, cli.target_error, cli.h_override, cli.curved_override),
        "dielectric_block" => run_dielectric_block(cli.order, cli.target_error, cli.h_override, cli.curved_override),
        "dielectric_block_graded" => {
            run_dielectric_block_graded(cli.order, cli.target_error, cli.h_override, cli.curved_override)
        }
        "dielectric_sphere_q" => {
            run_dielectric_sphere_q(cli.order, cli.target_error, cli.h_override, cli.curved_override)
        }
        other => Err(format!("unknown case: {other}")),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let cli = match parse_cli(&args) {
        Ok(c) => c,
        Err(err) => {
            eprintln!("bench3d: {err}");
            std::process::exit(2);
        }
    };

    nyx_engine::init_thread_pool();
    let threads = femcore::par::threads();
    let factor_threads = femcore::par::factor_threads();

    let selected: Vec<&str> = if cli.case == "all" { ALL_CASES.to_vec() } else { vec![cli.case.as_str()] };

    let mut results = Vec::with_capacity(selected.len());
    for name in selected {
        match run_case(name, &cli) {
            Ok(r) => results.push(r),
            Err(err) => {
                eprintln!("bench3d: case '{name}' failed: {err}");
                std::process::exit(1);
            }
        }
    }

    let suite = BenchSuite {
        schema_version: 1,
        os: std::env::consts::OS,
        arch: std::env::consts::ARCH,
        threads,
        factor_threads,
        order: if cli.case == "elastic_box_1m" && !cli.explicit_order { json!(4) } else { cli.order.to_json() },
        results,
    };

    let out = if cli.pretty { serde_json::to_string_pretty(&suite) } else { serde_json::to_string(&suite) };
    match out {
        Ok(s) => println!("{s}"),
        Err(err) => {
            eprintln!("bench3d: failed to serialize JSON: {err}");
            std::process::exit(1);
        }
    }
}
