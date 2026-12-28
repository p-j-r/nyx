// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! What a solve will cost, learned from what solves cost (productivity plan Q2, ADR 86). Every solve that runs in a worker process measures its
//! own peak memory exactly (`process::peak_memory`); the engine keeps one row per such run (the physics of the chain, the dimension, the cells,
//! the unknowns, the peak memory, the seconds) and, before a solve starts, fits the rows of the same chain and dimension with a power law
//! (`value = a * cells^p`, least squares on the logarithms). It never invents a number: **with fewer than two runs of different sizes there is
//! no estimate**, and one beyond the sizes seen says it is extrapolated. The memory estimate gates the start (`Engine` waits for free memory, or
//! refuses what the machine cannot hold unless `force`); the time estimate is only shown. P0 measured memory growing as the 1.5th power of the
//! unknowns and time as the 2nd on the 3D cavity, so a constant per unknown would be wrong, and a fit is only as good as its rows: the answer
//! carries the number of runs and the largest error the fit makes on them, and admission uses the estimate plus that error.

use serde::{Deserialize, Serialize};
use serde_json::json;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

fn is_zero_u8(v: &u8) -> bool {
    *v == 0
}

/// One finished worker run.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Row {
    /// the chain that was solved: its physics codes sorted and joined by commas (`dfs,sms`)
    pub chain: String,
    pub dim: u8,
    pub cells: u64,
    pub dofs: u64,
    /// peak working set (bytes in RAM) and peak commit of the worker
    pub peak_working_set: u64,
    pub peak_commit: u64,
    pub seconds: f64,
    /// highest polynomial order of the solved chain (`0` when absent in legacy history rows)
    #[serde(default, skip_serializing_if = "is_zero_u8")]
    pub order: u8,
}

/// An estimate with its basis.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Estimate {
    /// the memory the solve is expected to need, bytes of RAM
    pub bytes: u64,
    /// `bytes` plus the largest error the fit made on the runs it was made from (at least 10 %): what admission compares with free memory
    pub bytes_with_margin: u64,
    /// expected seconds (display only), when the runs have them
    pub seconds: Option<f64>,
    /// how many runs the fit used
    pub runs: usize,
    /// the cells asked for are outside the sizes of those runs
    pub extrapolated: bool,
    /// the exponent of the fit of memory against cells
    pub exponent: f64,
}

/// A power law `ln y = a + p ln x` fitted to `(x, y)`; `None` for fewer than two meaningfully different x.
fn fit(points: &[(f64, f64)]) -> Option<(f64, f64)> {
    if points.len() < 2 {
        return None;
    }
    let (lo, hi) = points.iter().fold((f64::INFINITY, 0.0_f64), |(lo, hi), (x, _)| (lo.min(*x), hi.max(*x)));
    if !(lo > 0.0 && hi / lo >= 1.4) {
        return None;
    }
    let n = points.len() as f64;
    let (sx, sy) = points.iter().fold((0.0, 0.0), |(a, b), (x, y)| (a + x.ln(), b + y.ln()));
    let (mx, my) = (sx / n, sy / n);
    let sxx: f64 = points.iter().map(|(x, _)| (x.ln() - mx).powi(2)).sum();
    if sxx < 1e-6 {
        return None;
    }
    let sxy: f64 = points.iter().map(|(x, y)| (x.ln() - mx) * (y.ln() - my)).sum();
    let p = sxy / sxx;
    Some((my - p * mx, p))
}

/// Selects history rows for `chain` / `dim`, preferring exact `order == target_order` rows
/// when `target_order >= 3` and at least two distinct sizes exist at that order.
fn select_rows_for_order<'a>(rows: &'a [Row], chain: &str, dim: u8, target_order: u8) -> Vec<&'a Row> {
    let base: Vec<&Row> =
        rows.iter().filter(|r| r.chain == chain && r.dim == dim && r.cells > 0 && r.peak_working_set > 0).collect();
    if target_order >= 3 {
        let exact: Vec<&Row> = base.iter().copied().filter(|r| r.order == target_order).collect();
        if exact.len() >= 2 {
            let (lo, hi) = exact
                .iter()
                .fold((f64::INFINITY, 0.0_f64), |(lo, hi), r| (lo.min(r.cells as f64), hi.max(r.cells as f64)));
            if lo > 0.0 && hi / lo >= 1.4 {
                return exact;
            }
        }
    }
    base
}

/// The estimate for a solve of `chain` in `dim` dimensions on `cells` cells from `rows`, or `None` when the rows do not support one.
pub fn estimate(rows: &[Row], chain: &str, dim: u8, cells: u64) -> Option<Estimate> {
    estimate_for_order(rows, chain, dim, cells, 0)
}

/// Like [`estimate`], preferring history rows matching `target_order` when `target_order >= 3` before falling back to other orders on the same chain.
pub fn estimate_for_order(rows: &[Row], chain: &str, dim: u8, cells: u64, target_order: u8) -> Option<Estimate> {
    if cells == 0 {
        return None;
    }
    let same = select_rows_for_order(rows, chain, dim, target_order);
    let mem: Vec<(f64, f64)> = same.iter().map(|r| (r.cells as f64, r.peak_working_set as f64)).collect();
    let (_, p) = fit(&mem)?;
    // a fit through noise can have a silly exponent; memory of a sparse solver follows physical dimension bounds
    let max_p = if dim >= 3 { 2.2 } else { 1.8 };
    let p = p.clamp(0.5, max_p);
    // with the exponent clamped the intercept is the mean of ln y - p ln x
    let a = mem.iter().map(|(x, y)| y.ln() - p * x.ln()).sum::<f64>() / mem.len() as f64;
    let predict = |x: f64| (a + p * x.ln()).exp();
    // P90 relative residual clamped to [0.10, 1.0] so a single mixed-order outlier cannot inflate the margin 10x
    let mut errs: Vec<f64> = mem.iter().map(|(x, y)| (predict(*x) / y - 1.0).abs()).collect();
    errs.sort_by(f64::total_cmp);
    let p90_idx = ((errs.len().saturating_sub(1)) as f64 * 0.9).round() as usize;
    let margin = errs.get(p90_idx).copied().unwrap_or(0.10).clamp(0.10, 1.0);
    let x = cells as f64;
    let bytes = predict(x);
    let seconds = {
        let t: Vec<(f64, f64)> = same.iter().filter(|r| r.seconds > 0.0).map(|r| (r.cells as f64, r.seconds)).collect();
        fit(&t).map(|(ta, tp)| (ta + tp.clamp(0.5, 4.0) * x.ln()).exp()).filter(|s| s.is_finite())
    };
    let (lo, hi) = same.iter().fold((u64::MAX, 0), |(lo, hi), r| (lo.min(r.cells), hi.max(r.cells)));
    Some(Estimate {
        bytes: bytes as u64,
        bytes_with_margin: (bytes * (1.0 + margin)) as u64,
        seconds,
        runs: same.len(),
        extrapolated: cells < lo || cells > hi,
        exponent: p,
    })
}

/// Tight same-band RAM estimate for constant-mesh sweeps after point #1 finishes (`0.85..=1.25` cell count ratio).
///
/// Uses `max_observed_peak_ws * 1.25` (`extrapolated: false`) so `shared_queue` can unlock multi-slot concurrency
/// immediately after the first scout solve completes, without changing [`estimate`]'s two-size power-law rule.
pub fn estimate_same_band(rows: &[Row], chain: &str, dim: u8, cells: u64) -> Option<Estimate> {
    estimate_same_band_for_order(rows, chain, dim, cells, 0)
}

/// Like [`estimate_same_band`], preferring history rows matching `target_order` when `target_order >= 3`.
pub fn estimate_same_band_for_order(
    rows: &[Row],
    chain: &str,
    dim: u8,
    cells: u64,
    target_order: u8,
) -> Option<Estimate> {
    if cells == 0 {
        return None;
    }
    let base: Vec<&Row> = rows
        .iter()
        .filter(|r| {
            r.chain == chain
                && r.dim == dim
                && r.cells > 0
                && r.peak_working_set > 0
                && (0.85..=1.25).contains(&(r.cells as f64 / cells as f64))
        })
        .collect();
    if base.is_empty() {
        return None;
    }
    let matches: Vec<&Row> = if target_order >= 3 {
        let exact: Vec<&Row> = base.iter().copied().filter(|r| r.order == target_order).collect();
        if !exact.is_empty() {
            exact
        } else {
            base
        }
    } else {
        base
    };
    let max_ws = matches.iter().map(|r| r.peak_working_set).max()?;
    let pos_secs: Vec<f64> = matches.iter().filter(|r| r.seconds > 0.0).map(|r| r.seconds).collect();
    let seconds = if pos_secs.is_empty() { None } else { Some(pos_secs.iter().sum::<f64>() / pos_secs.len() as f64) };
    Some(Estimate {
        bytes: max_ws,
        bytes_with_margin: ((max_ws as f64) * 1.25).ceil() as u64,
        seconds,
        runs: matches.len(),
        extrapolated: false,
        exponent: 1.0,
    })
}

/// Power-law estimate first, falling back to tight same-band lookup for queue admission.
pub fn estimate_for_queue(rows: &[Row], chain: &str, dim: u8, cells: u64) -> Option<Estimate> {
    estimate_for_queue_for_order(rows, chain, dim, cells, 0)
}

/// Like [`estimate_for_queue`], preferring exact `target_order` rows (power-law or same-band) when `target_order >= 3`.
pub fn estimate_for_queue_for_order(
    rows: &[Row],
    chain: &str,
    dim: u8,
    cells: u64,
    target_order: u8,
) -> Option<Estimate> {
    if target_order >= 3 {
        let exact_only: Vec<Row> = rows.iter().filter(|r| r.order == target_order).cloned().collect();
        if !exact_only.is_empty() {
            if let Some(est) = estimate_for_order(&exact_only, chain, dim, cells, target_order)
                .or_else(|| estimate_same_band_for_order(&exact_only, chain, dim, cells, target_order))
            {
                return Some(est);
            }
        }
    }
    estimate_for_order(rows, chain, dim, cells, target_order)
        .or_else(|| estimate_same_band_for_order(rows, chain, dim, cells, target_order))
}

/// What the writer thread of a history is asked to do.
enum Write {
    Line(PathBuf, String),
    Flush(std::sync::mpsc::Sender<()>),
}

/// The thread that appends lines for a `History`, one at a time in the order they were added.
struct Writer {
    tx: std::sync::mpsc::Sender<Write>,
    handle: Option<std::thread::JoinHandle<()>>,
}

impl Writer {
    fn start() -> Writer {
        let (tx, rx) = std::sync::mpsc::channel::<Write>();
        let handle = std::thread::spawn(move || {
            while let Ok(w) = rx.recv() {
                match w {
                    Write::Line(p, line) => {
                        use std::io::Write as _;
                        if let Some(d) = p.parent() {
                            let _ = std::fs::create_dir_all(d);
                        }
                        for attempt in 0..10 {
                            match std::fs::OpenOptions::new().create(true).append(true).open(&p) {
                                Ok(mut f) => {
                                    if f.write_all(line.as_bytes()).is_ok() {
                                        break;
                                    }
                                }
                                Err(_) if attempt < 9 => {}
                                Err(_) => break,
                            }
                            std::thread::sleep(std::time::Duration::from_millis(15));
                        }
                    }
                    Write::Flush(ack) => {
                        let _ = ack.send(());
                    }
                }
            }
        });
        Writer { tx, handle: Some(handle) }
    }
}

/// The rows an engine has learned from, in memory and, when a file is set, appended to it as JSON lines (one `write` per line, like the run
/// table, so two programs can append to one file). The append is made by a thread of the history, not by the caller: a file open and write
/// took 10 ms on the thread that draws (productivity plan P3), and the rows in memory, which the estimates read, are updated at once.
/// `flush` waits until every line added so far is in the file; dropping the history flushes too.
#[derive(Default)]
pub struct History {
    rows: Mutex<Vec<Row>>,
    file: Mutex<Option<PathBuf>>,
    last_meta: Mutex<Option<(PathBuf, u64, Option<std::time::SystemTime>)>>,
    writer: Mutex<Option<Writer>>,
}

impl Drop for History {
    fn drop(&mut self) {
        if let Some(mut w) = self.writer.lock().ok().and_then(|mut g| g.take()) {
            drop(w.tx);
            if let Some(h) = w.handle.take() {
                let _ = h.join();
            }
        }
    }
}

impl History {
    /// Keeps the rows in `path` from now on and reads the ones it holds; a line that cannot be read is skipped.
    pub fn set_file(&self, path: &Path) {
        self.flush();
        let meta_sig = std::fs::metadata(path).ok().map(|m| (path.to_path_buf(), m.len(), m.modified().ok()));
        let mut rows = vec![];
        if let Ok(text) = std::fs::read_to_string(path) {
            rows.extend(text.lines().filter_map(|l| serde_json::from_str::<Row>(l).ok()));
        }
        *self.rows.lock().expect("history") = rows;
        *self.file.lock().expect("history") = Some(path.to_path_buf());
        *self.last_meta.lock().expect("history") = meta_sig;
    }

    /// Reads the file again only when its file length or mtime changed: another program (the queue worker) appends rows to it too.
    pub fn reload(&self) {
        let file = self.file.lock().expect("history").clone();
        if let Some(p) = file {
            if let Ok(m) = std::fs::metadata(&p) {
                let sig = (p.clone(), m.len(), m.modified().ok());
                if self.last_meta.lock().expect("history").as_ref() == Some(&sig) {
                    return;
                }
            }
            self.set_file(&p);
        }
    }

    pub fn rows(&self) -> Vec<Row> {
        self.rows.lock().expect("history").clone()
    }

    /// Waits until every line added so far has been written to the file.
    pub fn flush(&self) {
        let tx = self.writer.lock().expect("history").as_ref().map(|w| w.tx.clone());
        if let Some(tx) = tx {
            let (ack, done) = std::sync::mpsc::channel();
            if tx.send(Write::Flush(ack)).is_ok() {
                let _ = done.recv();
            }
        }
    }

    pub fn add(&self, row: Row) {
        let file = self.file.lock().expect("history").clone();
        if let Some(p) = file {
            let line = format!("{}\n", json!(row));
            let mut w = self.writer.lock().expect("history");
            let _ = w.get_or_insert_with(Writer::start).tx.send(Write::Line(p, line));
        }
        self.rows.lock().expect("history").push(row);
    }

    pub fn estimate(&self, chain: &str, dim: u8, cells: u64) -> Option<Estimate> {
        estimate(&self.rows.lock().expect("history"), chain, dim, cells)
    }

    pub fn estimate_for_order(&self, chain: &str, dim: u8, cells: u64, target_order: u8) -> Option<Estimate> {
        estimate_for_order(&self.rows.lock().expect("history"), chain, dim, cells, target_order)
    }

    pub fn estimate_same_band(&self, chain: &str, dim: u8, cells: u64) -> Option<Estimate> {
        estimate_same_band(&self.rows.lock().expect("history"), chain, dim, cells)
    }

    pub fn estimate_for_queue(&self, chain: &str, dim: u8, cells: u64) -> Option<Estimate> {
        estimate_for_queue(&self.rows.lock().expect("history"), chain, dim, cells)
    }

    pub fn estimate_for_queue_for_order(&self, chain: &str, dim: u8, cells: u64, target_order: u8) -> Option<Estimate> {
        estimate_for_queue_for_order(&self.rows.lock().expect("history"), chain, dim, cells, target_order)
    }
}

/// What the machine says about its memory: `(total, available)` in bytes. Replaceable, so a test can play a machine that is full.
pub type MemoryProbe = std::sync::Arc<dyn Fn() -> Option<(u64, u64)> + Send + Sync>;

/// How much of the machine's memory a solve may be expected to take at most: above this fraction of the physical memory a solve is refused,
/// because it could not run even with nothing else on the machine.
pub const REFUSE_ABOVE: f64 = 0.9;

fn gb(b: u64) -> String {
    format!("{:.1} GB", b as f64 / 1e9)
}

fn fmt_mem(b: u64) -> String {
    if b >= 1_000_000_000 {
        format!("{:.1} GB", b as f64 / 1e9)
    } else {
        format!("{:.0} MB", (b as f64 / 1e6).max(1.0))
    }
}

/// Analytical cold-start memory estimate when calibration history has fewer than two run sizes.
#[derive(Clone, Debug, PartialEq)]
pub struct ColdStartEstimate {
    pub dofs: usize,
    pub solver_path: String,
    pub is_direct_lu: bool,
    pub conservative_bytes: u64,
    pub typical_bytes: u64,
    pub bytes_per_dof_typical: u64,
    /// Accepted alternative solver / formulation choices for this study when direct LU is too large.
    pub suggested_solvers: Vec<&'static str>,
}

fn infer_eme_slice_count(spec: &nyx_physics::ProblemSpec, n_c: usize) -> usize {
    let p = &spec.study.params;
    let from_lengths = p.get("lengths").and_then(|v| v.as_array()).map(Vec::len).filter(|&n| n > 0);
    let from_sections = p
        .get("sections")
        .and_then(|v| v.as_u64().map(|n| n as usize).or_else(|| v.as_array().map(Vec::len)))
        .filter(|&n| n > 0);
    let from_n_cells = p.get("n_cells").and_then(|v| v.as_u64()).map(|n| n as usize).filter(|&n| n > 0);
    if let Some(n) = from_lengths.or(from_sections).or(from_n_cells) {
        return n;
    }
    if let Some(g) = p.get("grid").and_then(|v| v.as_object()) {
        if let Some(n) = g.get("n_cells").and_then(|v| v.as_u64()).map(|n| n as usize).filter(|&n| n > 0) {
            return n;
        }
        if let Some(n) = g.get("lengths").and_then(|v| v.as_array()).map(Vec::len).filter(|&n| n > 0) {
            return n;
        }
    }
    ((n_c as f64).cbrt().round() as usize).clamp(4, 64)
}

fn study_suggested_solvers(physics: &str, study: &str, dim: usize) -> Vec<&'static str> {
    match (physics, study) {
        ("dfs", "electrostatic") if dim >= 3 => vec!["iterative", "planar_bem"],
        ("dfs", "magnetostatic") if dim >= 3 => vec!["iterative", "planar_stream"],
        ("dfs", _) if dim >= 3 => vec!["iterative"],
        ("sms", "eigenfrequency" | "modes" | "axisymmetric_modes" | "axisymmetric_eigenfrequency") => {
            vec!["iterative", "amg_lobpcg", "mixed_fp32"]
        }
        ("sms", "driven") => vec!["blr", "lblt"],
        ("ems", "cavity") if dim >= 3 => vec!["ams_jd", "mixed_fp32"],
        ("ems", "driven") if dim >= 3 => vec!["ams_fgmres", "blr", "mixed"],
        ("ems", "planar_ie") => vec!["gcrodr"],
        _ => Vec::new(),
    }
}

fn target_str_param<'a>(spec: &'a nyx_physics::ProblemSpec, key: &str) -> Option<&'a str> {
    spec.study
        .params
        .get(key)
        .and_then(|v| v.as_str())
        .or_else(|| spec.params.get(key).and_then(|v| v.as_str()))
        .map(str::trim)
        .filter(|s| !s.is_empty())
}

fn target_has_periodic_or_floquet(spec: &nyx_physics::ProblemSpec) -> bool {
    spec.bcs
        .iter()
        .any(|bc| matches!(bc.kind.as_str(), "periodic" | "bloch" | "floquet" | "diffraction_port" | "floquet_port"))
}

fn estimate_target_cold_start(
    spec: &nyx_physics::ProblemSpec,
    dim: usize,
    n_v: usize,
    n_c: usize,
    is_simplex: bool,
) -> ColdStartEstimate {
    let ord = (spec.order.max(1) as usize).clamp(1, 8);
    let scalar_dofs = if ord <= 1 {
        n_v
    } else if ord == 2 {
        if dim <= 2 {
            if is_simplex {
                n_v.saturating_add(n_c.saturating_mul(3) / 2)
            } else {
                n_v.saturating_mul(2).saturating_add(n_c)
            }
        } else if is_simplex {
            n_v.saturating_add(n_c.saturating_mul(7) / 5)
        } else {
            n_v.saturating_add(n_c.saturating_mul(3))
        }
    } else if dim <= 2 {
        let p2 = ord.saturating_mul(ord);
        if is_simplex {
            n_v.saturating_add(n_c.saturating_mul(p2) / 2)
        } else {
            n_v.saturating_add(n_c.saturating_mul(p2))
        }
    } else {
        let p3 = ord.saturating_mul(ord).saturating_mul(ord);
        if is_simplex {
            n_v.saturating_add(n_c.saturating_mul(p3) / 6)
        } else {
            n_v.saturating_add(n_c.saturating_mul(2).saturating_mul(p3) / 3)
        }
    };

    let (dofs, solver_path, is_direct_lu, conservative_per_dof, typical_per_dof): (usize, String, bool, u64, u64) =
        match spec.physics.as_str() {
            "dfs" => {
                let study = spec.study.kind.as_str();
                let solver = target_str_param(spec, "solver").unwrap_or("auto");
                if dim <= 2 {
                    (scalar_dofs, format!("2D scalar FEM ({study})"), true, 2_000, 8_000)
                } else if matches!(study, "modes" | "eigenfrequency") && scalar_dofs >= 80_000 && solver != "direct" {
                    (scalar_dofs, format!("3D scalar {study} (amg_lobpcg iterative)"), false, 10_000, 24_000)
                } else if solver == "direct" || matches!(study, "conduction" | "driven") {
                    (scalar_dofs, format!("3D scalar FEM ({study}, sparse direct)"), true, 24_000, 64_000)
                } else {
                    (scalar_dofs, format!("3D scalar FEM ({study}, AMG-CG / direct)"), false, 10_000, 28_000)
                }
            }
            "sms" => {
                let dofs = dim.saturating_mul(scalar_dofs);
                let study = spec.study.kind.as_str();
                let solver = target_str_param(spec, "solver").unwrap_or("auto");
                let has_shift = spec.study.params.get("f_search").and_then(|v| v.as_f64()).is_some_and(|f| f > 0.0);
                if dim <= 2 {
                    (dofs, format!("2D mechanics ({study})"), true, 2_000, 8_000)
                } else if matches!(study, "modes" | "eigenfrequency")
                    && !has_shift
                    && (matches!(solver, "amg_lobpcg" | "iterative") || (dofs >= 80_000 && solver != "direct"))
                {
                    if ord >= 3 {
                        (dofs, "3D mechanical modes (p-MG + LOBPCG iterative)".into(), false, 7_000, 11_000)
                    } else {
                        (dofs, "3D mechanical modes (amg_lobpcg iterative)".into(), false, 16_000, 40_000)
                    }
                } else if study == "driven" {
                    (dofs, format!("3D driven mechanics ({solver}, complex sparse direct)"), true, 36_000, 80_000)
                } else {
                    (dofs, format!("3D mechanics ({study}, sparse direct)"), true, 28_000, 64_000)
                }
            }
            "ems" => {
                let study = spec.study.kind.as_str();
                let solver = target_str_param(spec, "solver")
                    .or_else(|| target_str_param(spec, "cavity_solver"))
                    .unwrap_or("auto");
                if matches!(study, "fdtd" | "dgtd") {
                    let dofs =
                        if is_simplex { n_c.saturating_mul(6).max(n_v) } else { n_c.saturating_mul(12).max(n_v) };
                    (dofs, format!("{}D EM explicit time-domain ({study})", dim), false, 1_500, 4_000)
                } else if study == "eme" {
                    // EME decomposes the 3D volume into 2D cross-section slices along +y and solves each
                    // slice's 2D eigenmode system sequentially rather than factoring the full 3D mesh.
                    let n_slices = infer_eme_slice_count(spec, n_c);
                    let slice_cells = if dim <= 2 { n_c } else { (n_c / n_slices).max(1) };
                    let slice_verts = if dim <= 2 { n_v } else { (n_v / n_slices).max(1) };
                    let slice_dofs = if ord <= 1 {
                        if is_simplex {
                            (slice_cells.saturating_mul(3) / 2).max(slice_verts)
                        } else {
                            slice_cells.saturating_mul(3).saturating_add(slice_verts)
                        }
                    } else if is_simplex {
                        slice_cells.saturating_mul(4).saturating_add(slice_verts)
                    } else {
                        slice_cells.saturating_mul(10).saturating_add(slice_verts)
                    };
                    (slice_dofs, format!("2D-slice EME (~{n_slices} slices, sparse eigenmodes)"), true, 8_000, 24_000)
                } else {
                    let dofs = if dim <= 2 {
                        if ord <= 1 {
                            if is_simplex {
                                (n_c.saturating_mul(3) / 2).max(n_v)
                            } else {
                                n_c.saturating_mul(3).saturating_add(n_v)
                            }
                        } else if is_simplex {
                            n_c.saturating_mul(4).saturating_add(n_v)
                        } else {
                            n_c.saturating_mul(10).saturating_add(n_v)
                        }
                    } else if ord <= 1 {
                        if is_simplex {
                            (n_c.saturating_mul(3) / 2).max(n_v)
                        } else {
                            n_c.saturating_mul(3).saturating_add(n_v)
                        }
                    } else if ord == 2 {
                        if is_simplex {
                            n_c.saturating_mul(6).saturating_add(n_v)
                        } else {
                            n_c.saturating_mul(14).saturating_add(n_v)
                        }
                    } else if is_simplex {
                        n_v.saturating_add(ord.saturating_pow(3).saturating_mul(n_c) / 2)
                    } else {
                        n_v.saturating_add(2usize.saturating_mul(ord.saturating_pow(3)).saturating_mul(n_c))
                    };

                    match study {
                        "driven" if dim >= 3 => match solver {
                            "ams_fgmres" => (dofs, "3D driven EM (ams_fgmres iterative)".into(), false, 8_000, 24_000),
                            "blr" => (dofs, "3D driven EM (BLR sparse LU)".into(), false, 16_000, 36_000),
                            "lblt" | "mixed" | "mixed_fp32" => {
                                (dofs, format!("3D driven EM ({solver} sparse direct)"), false, 24_000, 48_000)
                            }
                            "direct" => (dofs, "3D driven EM (direct sparse LU)".into(), true, 48_000, 96_000),
                            _ => {
                                if target_has_periodic_or_floquet(spec) {
                                    (dofs, "3D driven EM (periodic direct sparse LU)".into(), true, 36_000, 72_000)
                                } else {
                                    (
                                        dofs,
                                        "3D driven EM (auto; BLR/ams_fgmres/direct sparse LU)".into(),
                                        true,
                                        16_000,
                                        48_000,
                                    )
                                }
                            }
                        },
                        "cavity" if dim >= 3 => {
                            let is_dispersive = spec.params.get("dispersive_qnm").is_some()
                                || spec.study.params.get("dispersive").is_some()
                                || solver == "nleigs";
                            if is_dispersive {
                                (dofs, "3D dispersive QNM (NLEIGS complex LU)".into(), true, 60_000, 120_000)
                            } else if solver == "ams_jd" {
                                (dofs, "3D cavity EM (ams_jd iterative)".into(), false, 10_000, 28_000)
                            } else if solver == "mixed_fp32" {
                                (dofs, "3D cavity EM (mixed_fp32 sparse direct)".into(), false, 24_000, 48_000)
                            } else {
                                (dofs, "3D cavity EM (direct sparse LU)".into(), true, 40_000, 80_000)
                            }
                        }
                        "bloch" | "bloch_bands" if dim >= 3 => {
                            (dofs, format!("3D EM {study} (complex sparse LU)"), true, 45_000, 90_000)
                        }
                        _ if dim <= 2 => (dofs, format!("2D EM ({study}, sparse direct)"), true, 4_000, 14_000),
                        _ => (dofs, format!("3D EM ({study}, sparse direct)"), true, 40_000, 80_000),
                    }
                }
            }
            _ => (scalar_dofs, format!("{dim}D {} ({})", spec.physics, spec.study.kind), true, 8_000, 32_000),
        };

    let (mut conservative_per_dof, mut typical_per_dof) = (conservative_per_dof, typical_per_dof);
    if dim >= 3 && is_direct_lu && ord >= 3 {
        let scale = ord as f64 / 2.0;
        conservative_per_dof = ((conservative_per_dof as f64) * scale).round() as u64;
        typical_per_dof = ((typical_per_dof as f64) * scale).round() as u64;
    }
    let d_u64 = (dofs as u64).max(1);
    ColdStartEstimate {
        dofs,
        solver_path,
        is_direct_lu,
        conservative_bytes: d_u64.saturating_mul(conservative_per_dof),
        typical_bytes: d_u64.saturating_mul(typical_per_dof),
        bytes_per_dof_typical: typical_per_dof,
        suggested_solvers: study_suggested_solvers(spec.physics.as_str(), spec.study.kind.as_str(), dim),
    }
}

/// Computes an analytical cold-start memory estimate across `targets` for an actual built `mesh`.
pub fn analytical_cold_start_estimate(
    project: &crate::project::Project,
    targets: &[String],
    mesh: &nyx_physics::Mesh,
) -> Option<ColdStartEstimate> {
    if targets.is_empty() || mesh.n_cells() == 0 {
        return None;
    }
    let dim = mesh.dim().max(1);
    let n_v = mesh.n_points();
    let n_c = mesh.n_cells();
    let is_simplex = mesh.is_pure_simplex();
    let mut worst: Option<ColdStartEstimate> = None;
    for code in targets {
        let spec = project.spec(code)?;
        let est = estimate_target_cold_start(spec, dim, n_v, n_c, is_simplex);
        let replace = worst.as_ref().is_none_or(|cur| est.typical_bytes > cur.typical_bytes);
        if replace {
            worst = Some(est);
        }
    }
    worst
}

/// Computes an analytical cold-start memory estimate when only dimension and projected cell count are known
/// (e.g. before refining a convergence-check comparison mesh).
pub fn analytical_cold_start_estimate_for_cells(
    project: &crate::project::Project,
    targets: &[String],
    dim: u8,
    cells: u64,
) -> Option<ColdStartEstimate> {
    if targets.is_empty() || cells == 0 {
        return None;
    }
    let dim_u = (dim as usize).max(1);
    let n_c = cells as usize;
    let n_v = if dim_u >= 3 { (n_c / 5).max(1) } else { (n_c / 2).max(1) };
    let mut worst: Option<ColdStartEstimate> = None;
    for code in targets {
        let spec = project.spec(code)?;
        let est = estimate_target_cold_start(spec, dim_u, n_v, n_c, true);
        let replace = worst.as_ref().is_none_or(|cur| est.typical_bytes > cur.typical_bytes);
        if replace {
            worst = Some(est);
        }
    }
    worst
}

/// Validates a memory-wait timeout in seconds (`finite` and `>= 0.0`).
pub fn validate_memory_wait_timeout(timeout_s: f64, source: &str) -> Result<f64, nyx_physics::Error> {
    if !(timeout_s.is_finite() && timeout_s >= 0.0) {
        return Err(nyx_physics::Error::invalid(format!(
            "{source} must be a finite number of seconds >= 0, got {timeout_s}"
        )));
    }
    Ok(timeout_s)
}

/// Reads `NYX_MEMORY_WAIT_TIMEOUT_S` when set to a non-empty value.
pub fn env_memory_wait_timeout_s() -> Result<Option<f64>, nyx_physics::Error> {
    let Ok(raw) = std::env::var("NYX_MEMORY_WAIT_TIMEOUT_S") else {
        return Ok(None);
    };
    let s = raw.trim();
    if s.is_empty() {
        return Ok(None);
    }
    let val: f64 = s.parse().map_err(|_| {
        nyx_physics::Error::invalid(format!(
            "`NYX_MEMORY_WAIT_TIMEOUT_S` must be a finite number of seconds >= 0, got '{s}'"
        ))
    })?;
    validate_memory_wait_timeout(val, "`NYX_MEMORY_WAIT_TIMEOUT_S`").map(Some)
}

/// Resolves the effective memory-wait timeout in priority order:
/// explicit `timeout_s` > `NYX_MEMORY_WAIT_TIMEOUT_S` env var > `caller_default`.
pub fn resolve_memory_wait_timeout(
    explicit: Option<f64>,
    caller_default: Option<f64>,
) -> Result<Option<f64>, nyx_physics::Error> {
    if let Some(t) = explicit {
        return validate_memory_wait_timeout(t, "`memory_wait_timeout_s`").map(Some);
    }
    if let Some(d) = caller_default {
        validate_memory_wait_timeout(d, "default `memory_wait_timeout_s`")?;
    }
    if let Some(env_t) = env_memory_wait_timeout_s()? {
        return Ok(Some(env_t));
    }
    Ok(caller_default)
}

/// Lets a solve start only when its estimate fits. Above `REFUSE_ABOVE` of the physical memory (or above an explicit
/// `memory_ceiling` from `--memory MB`) it fails at once, unless `force`: it cannot be waited for. When it fits the machine but not
/// what is free now (another program, another solve), it waits, shows "waiting for memory: needs about 9.0 GB, 6.0 GB free" as its stage
/// and re-asks every quarter second (clamped to any remaining timeout), until it fits, times out, or is cancelled. Priority of timeout:
/// explicit `timeout_s` > `NYX_MEMORY_WAIT_TIMEOUT_S` > infinite wait (`None`). A machine that does not say how much memory it has admits
/// everything (unless an explicit `memory_ceiling` is exceeded).
pub fn admit(
    est: &Estimate,
    force: bool,
    probe: &MemoryProbe,
    progress: &std::sync::Arc<femcore::progress::Progress>,
    timeout_s: Option<f64>,
) -> Result<(), nyx_physics::Error> {
    admit_with_ceiling(est, force, probe, progress, timeout_s, None)
}

/// Like [`admit`], while also enforcing an explicit caller memory ceiling (`--memory MB`, in bytes) if provided.
pub fn admit_with_ceiling(
    est: &Estimate,
    force: bool,
    probe: &MemoryProbe,
    progress: &std::sync::Arc<femcore::progress::Progress>,
    timeout_s: Option<f64>,
    memory_ceiling: Option<u64>,
) -> Result<(), nyx_physics::Error> {
    let effective_timeout = resolve_memory_wait_timeout(timeout_s, None)?;
    if force {
        return Ok(());
    }
    let need = est.bytes_with_margin;
    if let Some(ceiling) = memory_ceiling {
        if need > ceiling {
            return Err(nyx_physics::Error::invalid(format!(
                "this solve needs about {} (from {} earlier run{}{}), which exceeds the configured memory limit ({}); use a coarser mesh, raise `--memory`, or pass `force: true`",
                gb(need),
                est.runs,
                if est.runs == 1 { "" } else { "s" },
                if est.extrapolated { ", extrapolated" } else { "" },
                fmt_mem(ceiling)
            )));
        }
    }
    let Some((total, _)) = probe() else { return Ok(()) };
    if need as f64 > total as f64 * REFUSE_ABOVE {
        return Err(nyx_physics::Error::invalid(format!(
            "this solve needs about {} (from {} earlier run{}{}), more than this machine can hold ({} of memory in all), so it was not started; use a coarser mesh, or `force: true` to try anyway",
            gb(need),
            est.runs,
            if est.runs == 1 { "" } else { "s" },
            if est.extrapolated { ", extrapolated" } else { "" },
            gb(total)
        )));
    }
    let _installed = femcore::progress::install(progress);
    let started = std::time::Instant::now();
    let deadline = effective_timeout.map(std::time::Duration::from_secs_f64);
    let mut shown = String::new();
    let mut stage = None;
    loop {
        let (total_now, free) = match probe() {
            Some((t, f)) => (t, f),
            None => return Ok(()),
        };
        if need <= free {
            return Ok(());
        }
        if progress.is_cancelled() {
            return Err(nyx_physics::Error::Cancelled);
        }
        if let Some(limit) = deadline {
            if started.elapsed() >= limit {
                let timeout_val = effective_timeout.unwrap_or(0.0);
                return Err(nyx_physics::Error::invalid(format!(
                    "timed out after {timeout_val:.3} s (timeout_s = {timeout_val}) waiting for memory: need {} ({need} B), free {} ({free} B), total {} ({total_now} B); free memory, raise `memory_wait_timeout_s`, use a coarser mesh, or pass `force: true`",
                    gb(need),
                    gb(free),
                    gb(total_now),
                )));
            }
        }
        let text = format!("waiting for memory: needs about {}, {} free", gb(need), gb(free));
        if text != shown {
            drop(stage.take());
            stage = Some(femcore::progress::stage(text.clone()));
            shown = text;
        }
        let poll = std::time::Duration::from_millis(250);
        let sleep_dur = match deadline {
            Some(limit) => poll.min(limit.saturating_sub(started.elapsed())),
            None => poll,
        };
        if !sleep_dur.is_zero() {
            std::thread::sleep(sleep_dur);
        }
    }
}

/// Analytical cold-start admission guard when calibration history has fewer than two sizes (`PCBD-12(1)` / `AX-5`).
///
/// Logs the DOF count, classified solver path, and analytical RAM range via [`femcore::progress::note`], refuses
/// solves whose conservative floor exceeds `REFUSE_ABOVE * total_ram`, and enforces any explicit `memory_ceiling`
/// (`--memory MB`) against `typical_bytes`, unless `force` is true.
pub fn admit_cold_start(
    cold: &ColdStartEstimate,
    force: bool,
    probe: &MemoryProbe,
    progress: &std::sync::Arc<femcore::progress::Progress>,
    memory_ceiling: Option<u64>,
) -> Result<(), nyx_physics::Error> {
    let _installed = femcore::progress::install(progress);
    femcore::progress::note(format!(
        "analytical estimate: ~{} DOFs via {}; expected RAM ~{} (floor ~{})",
        cold.dofs,
        cold.solver_path,
        fmt_mem(cold.typical_bytes),
        fmt_mem(cold.conservative_bytes)
    ));
    if force {
        return Ok(());
    }
    let solver_clause = if cold.suggested_solvers.is_empty() {
        String::new()
    } else {
        format!(", a lower-memory solver ({})", cold.suggested_solvers.join(" / "))
    };
    if let Some(ceiling) = memory_ceiling {
        if cold.typical_bytes > ceiling {
            return Err(nyx_physics::Error::invalid(format!(
                "cold-start estimate: ~{} DOFs via {} typically needs about {} (floor {}), exceeding the configured memory limit ({}); use a coarser mesh, lower element order{solver_clause}, raise `--memory`, or pass `force: true`",
                cold.dofs,
                cold.solver_path,
                fmt_mem(cold.typical_bytes),
                fmt_mem(cold.conservative_bytes),
                fmt_mem(ceiling)
            )));
        }
    }
    if let Some((total, _)) = probe() {
        if cold.conservative_bytes as f64 > total as f64 * REFUSE_ABOVE {
            return Err(nyx_physics::Error::invalid(format!(
                "cold-start estimate: ~{} DOFs via {} is expected to need at least {} (typically {}), more than this machine can hold ({} of physical memory in all), so it was not started; use a coarser mesh, lower element order{solver_clause}, or pass `force: true` to try anyway",
                cold.dofs,
                cold.solver_path,
                fmt_mem(cold.conservative_bytes),
                fmt_mem(cold.typical_bytes),
                gb(total)
            )));
        }
    }
    Ok(())
}

/// Highest polynomial order among `targets` on `project` (`0` when none match).
pub fn chain_order_for_project(project: &crate::project::Project, targets: &[String]) -> u8 {
    targets.iter().filter_map(|t| project.spec(t).map(|s| s.order)).max().unwrap_or(0)
}

/// The chain's key: codes sorted and joined.
pub fn chain_key(targets: &[String]) -> String {
    let mut t: Vec<&str> = targets.iter().map(String::as_str).collect();
    t.sort_unstable();
    t.dedup();
    t.join(",")
}

/// Calibration chain key aware of `ems:driven`, `sms:driven`, and coupled `sms:piezo` `(solver_backend, order)` profiles (`FR-33`),
/// keeping pure-elastic `sms` and non-driven `ems` targets identical to [`chain_key`] so existing calibration history stays intact.
pub fn chain_key_for_project(project: &crate::project::Project, targets: &[String]) -> String {
    let mut tokens: Vec<String> = targets
        .iter()
        .map(|t| {
            if let Some(spec) = project.spec(t) {
                if spec.physics == "ems" {
                    let order = spec.order.clamp(1, 2);
                    match spec.study.kind.as_str() {
                        "driven" => {
                            let solver = spec
                                .study
                                .params
                                .get("solver")
                                .and_then(|v| v.as_str())
                                .map(str::trim)
                                .filter(|s| !s.is_empty())
                                .unwrap_or("auto");
                            return format!("ems:driven:{solver}:p{order}");
                        }
                        "eme" => return format!("ems:eme:p{order}"),
                        "fdtd" => return "ems:fdtd".into(),
                        "dgtd" => return "ems:dgtd".into(),
                        "planar_ie" => return "ems:planar_ie".into(),
                        _ => {}
                    }
                }
                if spec.physics == "sms" {
                    let order = spec.order.clamp(1, 2);
                    if spec.study.kind == "driven" {
                        let solver = spec
                            .study
                            .params
                            .get("solver")
                            .and_then(|v| v.as_str())
                            .map(str::trim)
                            .filter(|s| !s.is_empty())
                            .unwrap_or("auto");
                        return format!("sms:driven:{solver}:p{order}");
                    }
                    let piezo_param = spec.params.get("piezoelectric").and_then(|v| v.as_str()).unwrap_or("auto");
                    let has_elec_bc = spec.bcs.iter().any(|bc| {
                        matches!(
                            bc.kind.as_str(),
                            "ground" | "potential" | "surface_charge" | "floating_potential" | "conductor" | "terminal"
                        )
                    });
                    if piezo_param == "on" || (piezo_param != "off" && has_elec_bc) {
                        return format!("sms:piezo:p{order}");
                    }
                }
            }
            t.clone()
        })
        .collect();
    tokens.sort_unstable();
    tokens.dedup();
    tokens.join(",")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(cells: u64, gb: f64) -> Row {
        Row {
            chain: "ems".into(),
            dim: 3,
            cells,
            dofs: cells * 6,
            peak_working_set: (gb * 1e9) as u64,
            peak_commit: (gb * 1.3e9) as u64,
            seconds: gb * 3.0,
            order: 0,
        }
    }

    #[test]
    fn no_estimate_without_two_sizes() {
        assert!(estimate(&[], "ems", 3, 5000).is_none());
        assert!(estimate(&[row(6672, 2.31)], "ems", 3, 5000).is_none());
        assert!(
            estimate(&[row(6672, 2.31), row(6672, 2.4)], "ems", 3, 5000).is_none(),
            "the same size twice is one size"
        );
        // another chain or dimension is another problem
        let rows = [row(6672, 2.31), row(18120, 10.67)];
        assert!(estimate(&rows, "dfs", 3, 9000).is_none());
        assert!(estimate(&rows, "ems", 2, 9000).is_none());
    }

    #[test]
    fn the_fit_goes_through_the_p0_points_and_says_it_extrapolates() {
        // the two measured points of the 3D cavity (6,672 cells 2.31 GB; 18,120 cells 10.67 GB): exponent about 1.8 in cells
        let rows = [row(6672, 2.31), row(18120, 10.67)];
        let at_a = estimate(&rows, "ems", 3, 6672).unwrap();
        assert!((at_a.bytes as f64 / 2.31e9 - 1.0).abs() < 0.02, "{at_a:?}");
        assert!(!at_a.extrapolated);
        let big = estimate(&rows, "ems", 3, 60000).unwrap();
        assert!(big.extrapolated && big.bytes > 10_670_000_000, "{big:?}");
        assert!(big.bytes_with_margin as f64 >= big.bytes as f64 * 1.099);
        assert_eq!(big.runs, 2);
    }

    #[test]
    fn the_history_is_kept_in_a_file_other_programs_can_append_to() {
        let dir = std::env::temp_dir().join(format!("nyx-history-{}", std::process::id()));
        let file = dir.join("h.jsonl");
        let h = History::default();
        h.set_file(&file);
        h.add(row(1000, 0.1));
        h.add(row(4000, 0.5));
        h.flush(); // the file is written by a thread (the frame that takes a result never waits for it)
        let again = History::default();
        again.set_file(&file);
        assert_eq!(again.rows().len(), 2);
        assert!(again.estimate("ems", 3, 2000).is_some());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn driven_ems_keys_calibration_by_solver_backend_and_order() {
        let mut p = crate::project::Project::new("Driven", 3);
        let mut s = nyx_physics::ProblemSpec::new("ems", 1, "driven");
        s.study.params = json!({ "f_min": 4e9, "f_max": 8e9, "solver": "blr" });
        p.physics.push(s);
        assert_eq!(chain_key_for_project(&p, &["ems".into()]), "ems:driven:blr:p1");

        p.physics[0].order = 2;
        p.physics[0].study.params = json!({ "f_min": 4e9, "f_max": 8e9, "solver": "ams_fgmres" });
        assert_eq!(chain_key_for_project(&p, &["ems".into()]), "ems:driven:ams_fgmres:p2");

        // Non-driven ems keeps plain "ems" key
        p.physics[0] = nyx_physics::ProblemSpec::new("ems", 1, "cavity");
        assert_eq!(chain_key_for_project(&p, &["ems".into()]), "ems");

        // Legacy "ems" or "ems:driven:direct:p2" history rows never block "blr" / "ams_fgmres" / "lblt"
        let rows = [
            row(100_000, 40.0),
            row(200_000, 95.0),
            Row { chain: "ems:driven:direct:p2".into(), ..row(100_000, 45.0) },
            Row { chain: "ems:driven:direct:p2".into(), ..row(200_000, 110.0) },
        ];
        assert!(estimate(&rows, "ems:driven:direct:p2", 3, 150_000).is_some());
        assert!(estimate(&rows, "ems:driven:lblt:p1", 3, 150_000).is_none());
        assert!(estimate(&rows, "ems:driven:blr:p1", 3, 150_000).is_none());
        assert!(estimate(&rows, "ems:driven:ams_fgmres:p1", 3, 150_000).is_none());
    }

    #[test]
    fn noisy_and_narrow_3d_history_never_extrapolates_unrealistically() {
        // Near-identical cell counts must not fit a steep slope
        let narrow = [row(1_000, 0.30), row(1_050, 1.50)];
        assert!(estimate(&narrow, "ems", 3, 8_167).is_none());

        // Mixed-order / noisy historical 3D runs + one large outlier extrapolated to 8,167 cells (L1 regression)
        let noisy = [
            row(500, 0.25),
            row(650, 0.32),
            row(800, 0.44),
            row(950, 0.55),
            row(1_100, 3.50), // mixed-order outlier (~6x larger than neighbors)
            row(1_250, 0.80),
            row(1_500, 1.15),
        ];
        let est = estimate(&noisy, "ems", 3, 8_167).unwrap();
        assert!(est.extrapolated);
        assert!(est.exponent <= 2.2, "3D exponent must be clamped <= 2.2, got {}", est.exponent);
        // Must stay realistic (well below the old 122.3 GB blow-up) and margin capped at <= 2x
        assert!(
            est.bytes_with_margin <= 50_000_000_000,
            "bogus 3D extrapolation: {} GB",
            est.bytes_with_margin as f64 / 1e9
        );
        assert!(est.bytes_with_margin <= est.bytes * 2, "{est:?}");

        // 2D exponent is bounded at 1.8
        let rows_2d = [
            Row { dim: 2, ..row(1_000, 0.1) },
            Row { dim: 2, ..row(2_000, 0.8) }, // raw slope = 3.0
        ];
        let est_2d = estimate(&rows_2d, "ems", 2, 8_000).unwrap();
        assert!((est_2d.exponent - 1.8).abs() < 1e-12, "{est_2d:?}");
    }

    #[test]
    fn same_band_estimate_unlocks_concurrency_after_one_run() {
        let r1 = row(10_000, 2.0);
        // Tight band [0.85..=1.25] hits cleanly
        let est = estimate_same_band(std::slice::from_ref(&r1), "ems", 3, 10_000).expect("exact cells hit");
        assert!(!est.extrapolated);
        assert_eq!(est.runs, 1);
        assert_eq!(est.bytes, 2_000_000_000);
        assert_eq!(est.bytes_with_margin, 2_500_000_000);
        assert!(estimate_same_band(std::slice::from_ref(&r1), "ems", 3, 11_000).is_some());
        // Outside 0.85..=1.25 band rejects single-point estimation
        assert!(estimate_same_band(std::slice::from_ref(&r1), "ems", 3, 20_000).is_none());
        assert!(estimate_same_band(&[r1], "ems", 3, 6_000).is_none());
    }

    #[test]
    fn analytical_cold_start_differentiates_solvers_and_enforces_ceiling() {
        let mut p = crate::project::Project::new("ColdStart", 3);
        let mut direct_spec = nyx_physics::ProblemSpec::new("ems", 2, "driven");
        direct_spec.study.params = json!({ "f_min": 5e9, "f_max": 10e9, "solver": "direct" });
        p.physics.push(direct_spec);
        let c_direct = analytical_cold_start_estimate_for_cells(&p, &["ems".into()], 3, 200_000).unwrap();
        assert!(c_direct.is_direct_lu);

        p.physics[0].study.params = json!({ "f_min": 5e9, "f_max": 10e9, "solver": "ams_fgmres" });
        let c_ams = analytical_cold_start_estimate_for_cells(&p, &["ems".into()], 3, 200_000).unwrap();
        assert!(!c_ams.is_direct_lu);
        assert!(c_ams.typical_bytes < c_direct.typical_bytes);

        p.physics[0] = nyx_physics::ProblemSpec::new("ems", 1, "fdtd");
        let c_fdtd = analytical_cold_start_estimate_for_cells(&p, &["ems".into()], 3, 200_000).unwrap();
        assert!(!c_fdtd.is_direct_lu);
        assert!(c_fdtd.typical_bytes < c_ams.typical_bytes);

        let prog = femcore::progress::Progress::new();
        let probe_big: MemoryProbe = std::sync::Arc::new(|| Some((256_000_000_000, 256_000_000_000)));
        let probe_small: MemoryProbe = std::sync::Arc::new(|| Some((64_000_000_000, 64_000_000_000)));
        assert!(admit_cold_start(&c_direct, false, &probe_big, &prog, None).is_ok());
        assert!(admit_cold_start(&c_direct, false, &probe_small, &prog, None).is_err());
        assert!(admit_cold_start(&c_direct, false, &probe_big, &prog, Some(1_000_000_000)).is_err());
        assert!(admit_cold_start(&c_direct, true, &probe_big, &prog, Some(1_000_000_000)).is_ok());

        let log = prog.log();
        assert!(log.iter().any(|l| l.contains("analytical estimate") && l.contains("DOFs")));
    }

    #[test]
    fn ph6_eme_uses_2d_slice_budget_and_isolated_chain_key() {
        let mut p = crate::project::Project::new("EME Taper", 3);
        let mut eme = nyx_physics::ProblemSpec::new("ems", 1, "eme");
        eme.study.params = json!({ "wavelength": 1.55e-6, "n_cells": 32, "n_modes": 10 });
        p.physics.push(eme);

        assert_eq!(chain_key_for_project(&p, &["ems".into()]), "ems:eme:p1");
        let est = analytical_cold_start_estimate_for_cells(&p, &["ems".into()], 3, 250_000).unwrap();
        assert!(est.solver_path.contains("2D-slice EME"), "{}", est.solver_path);
        assert!(
            est.conservative_bytes < 1_000_000_000 && est.typical_bytes < 2_000_000_000,
            "expected 2D-slice EME budget << 2 GB, got cons={}, typ={}",
            est.conservative_bytes,
            est.typical_bytes
        );
    }

    #[test]
    fn m6_cavity_refusal_recommends_only_accepted_cavity_solvers() {
        let mut p = crate::project::Project::new("Large Cavity", 3);
        p.physics.push(nyx_physics::ProblemSpec::new("ems", 2, "cavity"));
        let est = analytical_cold_start_estimate_for_cells(&p, &["ems".into()], 3, 500_000).unwrap();
        assert_eq!(est.suggested_solvers, vec!["ams_jd", "mixed_fp32"]);

        let prog = femcore::progress::Progress::new();
        let probe_small: MemoryProbe = std::sync::Arc::new(|| Some((32_000_000_000, 32_000_000_000)));
        let err = admit_cold_start(&est, false, &probe_small, &prog, None).unwrap_err().to_string();
        assert!(err.contains("ams_jd") && err.contains("mixed_fp32"), "expected cavity solvers in: {err}");
        assert!(
            !err.contains("ams_fgmres") && !err.contains("blr"),
            "cavity refusal must never recommend rejected solvers: {err}"
        );
    }

    #[test]
    fn phase3_hp_order_dof_ram_scaling_serde_and_history_preference() {
        // 1. Backward-compatible serde: legacy JSON without `order` deserializes to 0, and order=0 omits key.
        let legacy_json = r#"{"chain":"sms","dim":3,"cells":1000,"dofs":9000,"peak_working_set":100000000,"peak_commit":130000000,"seconds":1.5}"#;
        let legacy: Row = serde_json::from_str(legacy_json).unwrap();
        assert_eq!(legacy.order, 0);
        let re_ser = serde_json::to_value(&legacy).unwrap();
        assert!(re_ser.get("order").is_none(), "order=0 must be omitted on serialize: {re_ser}");
        let p4_row = Row { order: 4, ..legacy.clone() };
        assert_eq!(serde_json::to_value(&p4_row).unwrap()["order"], json!(4));

        // 2. Analytical DOF and direct-LU RAM scaling for 3D sms p = 2, 4, 6, 8 (simplex and non-simplex).
        let (n_v, n_c) = (200usize, 1_000usize);
        let est_for = |order: u8, is_simplex: bool, solver: Option<&str>| {
            let mut spec = nyx_physics::ProblemSpec::new("sms", order, "eigenfrequency");
            if let Some(sv) = solver {
                spec.study.params = json!({ "solver": sv });
            }
            estimate_target_cold_start(&spec, 3, n_v, n_c, is_simplex)
        };
        let s2 = est_for(2, true, Some("direct"));
        let s4 = est_for(4, true, Some("direct"));
        let s6 = est_for(6, true, Some("direct"));
        let s8 = est_for(8, true, Some("direct"));
        assert_eq!(s2.dofs, 3 * (n_v + n_c * 7 / 5));
        assert_eq!(s4.dofs, 3 * (n_v + n_c * 64 / 6));
        assert_eq!(s6.dofs, 3 * (n_v + n_c * 216 / 6));
        assert_eq!(s8.dofs, 3 * (n_v + n_c * 512 / 6));
        assert!(s2.is_direct_lu && s4.is_direct_lu && s6.is_direct_lu && s8.is_direct_lu);
        assert_eq!(s2.bytes_per_dof_typical, 64_000);
        assert_eq!(s4.bytes_per_dof_typical, 128_000);
        assert_eq!(s6.bytes_per_dof_typical, 192_000);
        assert_eq!(s8.bytes_per_dof_typical, 256_000);
        let s6_auto = est_for(6, true, None);
        assert!(!s6_auto.is_direct_lu);
        assert_eq!(s6_auto.bytes_per_dof_typical, 11_000);
        assert!(
            s6_auto.solver_path.contains("p-MG + LOBPCG"),
            "expected p-MG + LOBPCG solver path, got {}",
            s6_auto.solver_path
        );
        // ord <= 2 with >= 80k DOFs preserves the legacy amg_lobpcg estimate byte-for-byte.
        let s2_auto_large = estimate_target_cold_start(
            &nyx_physics::ProblemSpec::new("sms", 2, "eigenfrequency"),
            3,
            4_000,
            20_000,
            true,
        );
        assert!(s2_auto_large.dofs >= 80_000);
        assert!(!s2_auto_large.is_direct_lu);
        assert_eq!(s2_auto_large.bytes_per_dof_typical, 40_000);
        assert_eq!(s2_auto_large.solver_path, "3D mechanical modes (amg_lobpcg iterative)");
        // ord = 4 at ~1M DOFs (unshifted) uses p-MG + LOBPCG with <= 8 GB floor / <= 12 GB typical.
        let s4_1m = estimate_target_cold_start(
            &nyx_physics::ProblemSpec::new("sms", 4, "eigenfrequency"),
            3,
            5_500,
            31_000,
            true,
        );
        assert!(s4_1m.dofs >= 1_000_000, "expected >= 1M DOFs, got {}", s4_1m.dofs);
        assert!(!s4_1m.is_direct_lu);
        assert!(
            s4_1m.conservative_bytes <= 8_000_000_000,
            "expected <= 8 GB conservative, got {}",
            s4_1m.conservative_bytes
        );
        assert!(s4_1m.typical_bytes <= 12_000_000_000, "expected <= 12 GB typical, got {}", s4_1m.typical_bytes);
        // Interior shift-invert (f_search > 0) stays on the direct LU path.
        let mut spec_s4_shift = nyx_physics::ProblemSpec::new("sms", 4, "eigenfrequency");
        spec_s4_shift.study.params = json!({ "f_search": 3.0e9 });
        let s4_shift = estimate_target_cold_start(&spec_s4_shift, 3, 5_500, 31_000, true);
        assert!(s4_shift.is_direct_lu);
        let m4 = est_for(4, false, Some("direct"));
        assert_eq!(m4.dofs, 3 * (n_v + n_c * 2 * 64 / 3));
        assert!(m4.dofs > s4.dofs);

        // 3. Matching-order history preference for order >= 3 with clean fallback to other orders.
        let rows = [
            Row { chain: "sms".into(), order: 2, ..row(1_000, 0.2) },
            Row { chain: "sms".into(), order: 2, ..row(4_000, 1.0) },
            Row { chain: "sms".into(), order: 4, ..row(1_000, 2.0) },
            Row { chain: "sms".into(), order: 4, ..row(4_000, 10.0) },
        ];
        let est_p4 = estimate_for_order(&rows, "sms", 3, 2_000, 4).unwrap();
        assert_eq!(est_p4.runs, 2);
        assert!(est_p4.bytes > 3_000_000_000, "p=4 should fit p=4 rows, got {} B", est_p4.bytes);
        // No p=6 rows exist -> falls back to all rows on chain "sms".
        let est_p6_fb = estimate_for_order(&rows, "sms", 3, 2_000, 6).unwrap();
        assert_eq!(est_p6_fb.runs, 4);
        // Legacy caller (target_order=0) uses all rows on chain "sms".
        assert_eq!(estimate(&rows, "sms", 3, 2_000).unwrap().runs, 4);
    }

    #[test]
    fn phase4_ems_cavity_hp_order_dof_and_ram_scaling() {
        let (n_v, n_c) = (200usize, 1_000usize);
        let est_for = |order: u8, is_simplex: bool| {
            let mut spec = nyx_physics::ProblemSpec::new("ems", order, "cavity");
            spec.study.params = json!({ "solver": "direct" });
            estimate_target_cold_start(&spec, 3, n_v, n_c, is_simplex)
        };
        let e2 = est_for(2, true);
        let e3 = est_for(3, true);
        let e4 = est_for(4, true);
        let e6 = est_for(6, true);
        let e8 = est_for(8, true);

        // Order <= 2 preserved exactly.
        assert_eq!(e2.dofs, n_c * 6 + n_v);
        assert_eq!(e2.bytes_per_dof_typical, 80_000);
        // Order >= 3 cubic H(curl) simplex scaling: n_v + p^3 * n_c / 2.
        assert_eq!(e3.dofs, n_v + 27 * n_c / 2);
        assert_eq!(e4.dofs, n_v + 64 * n_c / 2);
        assert_eq!(e6.dofs, n_v + 216 * n_c / 2);
        assert_eq!(e8.dofs, n_v + 512 * n_c / 2);
        assert!(e2.dofs < e3.dofs && e3.dofs < e4.dofs && e4.dofs < e6.dofs && e6.dofs < e8.dofs);
        assert!(
            e2.typical_bytes < e3.typical_bytes
                && e3.typical_bytes < e4.typical_bytes
                && e4.typical_bytes < e6.typical_bytes
                && e6.typical_bytes < e8.typical_bytes
        );
        assert!(e2.is_direct_lu && e3.is_direct_lu && e4.is_direct_lu && e6.is_direct_lu && e8.is_direct_lu);
        assert_eq!(e4.bytes_per_dof_typical, 160_000);
        assert_eq!(e6.bytes_per_dof_typical, 240_000);
        assert_eq!(e8.bytes_per_dof_typical, 320_000);

        // Non-simplex/mixed scaling: n_v + 2 * p^3 * n_c.
        let m2 = est_for(2, false);
        let m4 = est_for(4, false);
        let m6 = est_for(6, false);
        assert_eq!(m2.dofs, n_c * 14 + n_v);
        assert_eq!(m4.dofs, n_v + 2 * 64 * n_c);
        assert_eq!(m6.dofs, n_v + 2 * 216 * n_c);
        assert!(m4.dofs > e4.dofs && m6.dofs > m4.dofs);

        // Chain key convention remains intact at order >= 3.
        let mut p = crate::project::Project::new("HPCavity", 3);
        p.physics.push(nyx_physics::ProblemSpec::new("ems", 4, "cavity"));
        assert_eq!(chain_key_for_project(&p, &["ems".into()]), "ems");
    }
}
