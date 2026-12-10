// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The workflow view (ADR 124): the header, the one bar (experiment, physics, what is shown, Script, Compute), the five tabs of the left panel with the viewport always on the right, and what hangs off them (the slim live-run progress strip,
//! the page of the runs with its table and plot, compare).
//!
//! The editors are the ones of `tabs.rs`; this file only decides where they sit. While a solve of this workflow runs, edit tabs are disabled while Results, Runs, and the viewport stay browsable.
//! Anything the app cannot do yet (sweeps, surrogate models, stored fields) is shown as such, never with made-up numbers.

use crate::app::{App, JobKind};
use crate::fmt::{self, DisplayUnits, FreqUnit, LengthUnit};
use crate::kit;
use crate::shell::{OpenWf, Page, Sheet, Sub};
use crate::state::Tab;
use crate::theme;
use eframe::egui::{self, Color32, RichText, Sense};
use nyx_engine::facade::store::runs::{Filter, RunPatch, RunRecord, RunStatus};
use nyx_engine::facade::store::util::{ago, now_secs, parse_iso};
use nyx_engine::facade::store::versions;
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;

const ALL_MODES_Y: &str = "All modes (n_eff)";

#[allow(clippy::large_enum_variant)]
pub enum Act {
    Tab(Tab),
    Sub(Sub),
    LoadExp(String),
    NewExp,
    Fork,
    RenameExp(String),
    Link(String, String, String),
    Compute,
    Sweep(crate::sweepui::Form),
    Cancel,
    Star(String, bool),
    PatchRunNote(String, String),
    PatchRunTags(String, Vec<String>),
    Title(String),
    Tags(Vec<String>),
    ExportCsv,
    Notes(String),
    Pin,
    Done,
    OpenFolder,
    Close,
    Script,
    Field(String),
    Undo,
    Redo,
    RevertToLastRun,
    SaveNow,
    PreviewRunPoint {
        label: String,
        run_id: Option<String>,
        sweep: Option<(u64, usize)>,
        mode_idx: usize,
    },
    SolveSweepPoint {
        label: String,
        run_id: Option<String>,
        sweep: Option<(u64, usize)>,
        mode_idx: usize,
    },
}

/// Returns index and screen position of the closest plot point within `max_px` logical pixels.
pub(crate) fn pick_screen_point(
    pointer: Option<egui::Pos2>,
    transform: &egui_plot::PlotTransform,
    pts: impl Iterator<Item = [f64; 2]>,
    max_px: f32,
) -> Option<(usize, egui::Pos2)> {
    let pointer = pointer?;
    let max_d2 = max_px * max_px;
    let mut best: Option<(usize, f32, egui::Pos2)> = None;
    for (i, [x, y]) in pts.enumerate() {
        if !x.is_finite() || !y.is_finite() {
            continue;
        }
        let s = transform.position_from_point(&egui_plot::PlotPoint::new(x, y));
        let d2 = pointer.distance_sq(s);
        if d2 <= max_d2 && best.is_none_or(|(_, bd2, _)| d2 < bd2) {
            best = Some((i, d2, s));
        }
    }
    best.map(|(i, _, s)| (i, s))
}

/// Inline CTA shown below scatter plots when clicking a point that lacks saved fields (e.g. 3D sweep points).
pub(crate) fn render_preview_miss_cta(
    ui: &mut egui::Ui,
    w: &mut OpenWf,
    acts: &mut Vec<Act>,
    locked: bool,
) {
    let Some(cta) = w.preview_miss_cta.clone() else {
        return;
    };
    let ctx = ui.ctx().clone();
    let mut clear = false;
    egui::Frame::new()
        .fill(theme::tint(&ctx))
        .stroke(egui::Stroke::new(1.0, theme::line(&ctx)))
        .corner_radius(6)
        .inner_margin(egui::Margin::symmetric(8, 5))
        .show(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.spacing_mut().item_spacing.x = 8.0;
                ui.label(
                    kit::muted(
                        ui,
                        format!("{} has scalars only (no saved fields).", cta.label),
                    )
                    .size(12.0),
                );
                if ui
                    .add_enabled(
                        !locked,
                        egui::Button::new(format!(
                            "Solve this point to inspect mode {}",
                            cta.mode_idx + 1
                        )),
                    )
                    .clicked()
                {
                    acts.push(Act::SolveSweepPoint {
                        label: cta.label.clone(),
                        run_id: cta.run_id.clone(),
                        sweep: cta.sweep,
                        mode_idx: cta.mode_idx,
                    });
                    clear = true;
                }
                if ui.small_button("Dismiss").clicked() {
                    clear = true;
                }
            });
        });
    if clear {
        w.preview_miss_cta = None;
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ColPreset {
    Summary,
    Modes,
    Shares,
    Parameters,
    All,
}

impl ColPreset {
    fn label(self) -> &'static str {
        match self {
            ColPreset::Summary => "Summary",
            ColPreset::Modes => "Modes",
            ColPreset::Shares => "Shares",
            ColPreset::Parameters => "Parameters",
            ColPreset::All => "All",
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct ColsUiState {
    preset: Option<ColPreset>,
    user_edited: bool,
    scoped_sig: (String, String, String, usize),
}

/// A length shown in nm, other numbers with four significant digits.
#[allow(dead_code)]
pub fn fmt_value(key: &str, v: f64) -> String {
    fmt::value(key, v)
}

/// Mirrors `fmt::is_length_param`: identifies geometric length parameters so dimensionless
/// tolerances/angles (e.g. `tol`, `tan_delta`) are never scaled as `nm`.
pub(crate) fn is_length_param(key: &str) -> bool {
    let k = key
        .strip_prefix("parameter_")
        .filter(|s| !s.is_empty())
        .unwrap_or(key);
    if k.starts_with("share_in_")
        || k.contains("_share")
        || k.contains("_fraction")
        || k.starts_with('q')
        || k.starts_with("neff")
        || k.starts_with("n_b")
        || k.starts_with("n_g")
    {
        return false;
    }
    [
        "width",
        "height",
        "thick",
        "diam",
        "wavelength",
        "layer",
        "box",
        "gap",
        "radius",
        "pitch",
        "period",
    ]
    .iter()
    .any(|w| k.contains(w))
        || k.starts_with('l')
        || matches!(k, "w" | "t" | "h" | "r" | "d" | "g")
        || ["w_", "h_", "t_", "r_", "d_", "g_"]
            .iter()
            .any(|p| k.starts_with(p))
}

pub(crate) fn is_freq_param(key: &str) -> bool {
    let k = key
        .strip_prefix("parameter_")
        .filter(|s| !s.is_empty())
        .unwrap_or(key);
    matches!(k, "freq" | "frequency" | "f_search")
        || k.starts_with("freq_")
        || k.starts_with("frequency_")
}

/// Computes plot axis scaling factor and optional display unit suffix from `DisplayUnits`.
/// Non-length / non-frequency parameters (such as `tol` or `tan_delta`) are never scaled.
pub(crate) fn axis_unit_scale(
    key: &str,
    values: &[f64],
    units: DisplayUnits,
) -> (f64, Option<&'static str>) {
    if key == "run" {
        return (1.0, None);
    }
    if is_length_param(key) || fmt::unit_of(key) == Some("m") {
        return match units.length {
            LengthUnit::Nm => (1e9, Some("nm")),
            LengthUnit::Um => (1e6, Some("µm")),
            LengthUnit::Mm => (1e3, Some("mm")),
            LengthUnit::M => (1.0, Some("m")),
            LengthUnit::Auto => {
                let finite: Vec<f64> = values.iter().copied().filter(|v| v.is_finite()).collect();
                if !finite.is_empty() && finite.iter().all(|v| v.abs() < 1e-3) {
                    (1e9, Some("nm"))
                } else {
                    (1.0, Some("m"))
                }
            }
        };
    }
    if is_freq_param(key) || fmt::unit_of(key) == Some("Hz") {
        return match units.frequency {
            FreqUnit::Hz => (1.0, Some("Hz")),
            FreqUnit::KHz => (1e-3, Some("kHz")),
            FreqUnit::MHz => (1e-6, Some("MHz")),
            FreqUnit::GHz => (1e-9, Some("GHz")),
            FreqUnit::THz => (1e-12, Some("THz")),
            FreqUnit::Auto => {
                let max_abs = values
                    .iter()
                    .copied()
                    .filter(|v| v.is_finite())
                    .map(f64::abs)
                    .fold(0.0_f64, f64::max);
                if max_abs >= 1e12 {
                    (1e-12, Some("THz"))
                } else if max_abs >= 1e9 {
                    (1e-9, Some("GHz"))
                } else if max_abs >= 1e6 {
                    (1e-6, Some("MHz"))
                } else if max_abs >= 1e3 {
                    (1e-3, Some("kHz"))
                } else {
                    (1.0, Some("Hz"))
                }
            }
        };
    }
    (1.0, None)
}

/// Formats an axis label using `fmt::key_label` and appending `({unit})` when a display unit applies.
pub(crate) fn axis_label(key: &str, unit_suffix: Option<&str>) -> String {
    if key == "run" {
        return "Run".into();
    }
    let base = fmt::key_label(key);
    match unit_suffix {
        Some(u) if !base.ends_with(&format!("[{u}]")) => format!("{base} ({u})"),
        _ => base,
    }
}

/// Canonicalizes all parameters of a run except `x_key` so unrelated parameter combinations never connect.
pub(crate) fn other_params_key(r: &RunRecord, x_key: &str) -> String {
    let mut parts = Vec::new();
    for (k, v) in &r.params {
        if k == x_key {
            continue;
        }
        parts.push(format!("{k}={v:.6e}"));
    }
    parts.join(", ")
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct SeriesGroupKey {
    pub version: u32,
    pub physics: String,
    pub study: String,
    pub other_params: String,
}

#[derive(Clone, Debug)]
pub(crate) struct PlotPointRec {
    pub run_id: String,
    pub x: f64,
    pub y: f64,
    #[allow(dead_code)]
    pub version: u32,
}

#[derive(Clone, Debug)]
pub(crate) struct GroupedSeries {
    pub key: SeriesGroupKey,
    pub label: String,
    pub points: Vec<PlotPointRec>,
    pub connect_line: bool,
}

/// Partitions matching ok runs by `(version, physics, study, other_params_key)` and sorts each group by `x`.
/// Lines are enabled only when a coherent group has `>= 2` points with varying `x`.
pub(crate) fn partition_plot_series(
    runs: &[RunRecord],
    only_selected: Option<&BTreeSet<String>>,
    filter: &Filter,
    xk: &str,
    yk: &str,
) -> Vec<GroupedSeries> {
    let mut groups: BTreeMap<SeriesGroupKey, Vec<PlotPointRec>> = BTreeMap::new();
    for (i, r) in runs.iter().enumerate() {
        if r.status != RunStatus::Ok || !filter.matches(r) {
            continue;
        }
        if let Some(sel) = only_selected {
            if !sel.contains(&r.id) {
                continue;
            }
        }
        let x = if xk == "run" {
            Some(i as f64 + 1.0)
        } else {
            r.params.get(xk).copied()
        };
        let Some(x) = x.filter(|v| v.is_finite()) else {
            continue;
        };
        let Some(y) = r.metrics.get(yk).copied().filter(|v| v.is_finite()) else {
            continue;
        };
        let key = SeriesGroupKey {
            version: r.version,
            physics: r.physics.clone().unwrap_or_default(),
            study: r.study.clone().unwrap_or_default(),
            other_params: if xk == "run" {
                String::new()
            } else {
                other_params_key(r, xk)
            },
        };
        groups.entry(key).or_default().push(PlotPointRec {
            run_id: r.id.clone(),
            x,
            y,
            version: r.version,
        });
    }
    let multi_phys = groups
        .keys()
        .map(|k| (&k.physics, &k.study))
        .collect::<BTreeSet<_>>()
        .len()
        > 1;
    let multi_other = groups
        .keys()
        .map(|k| &k.other_params)
        .collect::<BTreeSet<_>>()
        .len()
        > 1;
    groups
        .into_iter()
        .map(|(key, mut points)| {
            points.sort_by(|a, b| a.x.partial_cmp(&b.x).unwrap_or(std::cmp::Ordering::Equal));
            let (lo_x, hi_x) = points
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| {
                    (a.min(p.x), b.max(p.x))
                });
            let connect_line =
                points.len() >= 2 && (hi_x - lo_x) > 1e-15 * lo_x.abs().max(hi_x.abs()).max(1e-300);
            let mut label_parts = vec![format!("v{}", key.version)];
            if multi_phys && !key.physics.is_empty() {
                label_parts.push(fmt::human_study_name(&key.physics, &key.study));
            }
            if multi_other && !key.other_params.is_empty() {
                label_parts.push(key.other_params.clone());
            }
            GroupedSeries {
                key,
                label: label_parts.join(" · "),
                points,
                connect_line,
            }
        })
        .collect()
}

/// Returns sorted `(mode_number, metric_key)` pairs (`neff_re_1`, `neff_re_2`, ...) present across runs.
pub(crate) fn mode_neff_keys(runs: &[RunRecord]) -> Vec<(usize, String)> {
    let mut found: BTreeMap<usize, String> = BTreeMap::new();
    for r in runs {
        if r.status != RunStatus::Ok {
            continue;
        }
        for k in r.metrics.keys() {
            if let Some(rest) = k.strip_prefix("neff_re_") {
                if let Ok(idx) = rest.parse::<usize>() {
                    if idx >= 1 {
                        found.entry(idx).or_insert_with(|| k.clone());
                    }
                }
            }
        }
    }
    found.into_iter().collect()
}

/// Least-squares linear fit `y = slope * x + intercept` and coefficient of determination `R²`.
pub(crate) fn linear_fit(pts: &[(f64, f64)]) -> Option<(f64, f64, f64)> {
    if pts.len() < 2 {
        return None;
    }
    let n = pts.len() as f64;
    let mx = pts.iter().map(|p| p.0).sum::<f64>() / n;
    let my = pts.iter().map(|p| p.1).sum::<f64>() / n;
    let sxx: f64 = pts.iter().map(|p| (p.0 - mx).powi(2)).sum();
    if sxx <= 1e-300 {
        return None;
    }
    let sxy: f64 = pts.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum();
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let syy: f64 = pts.iter().map(|p| (p.1 - my).powi(2)).sum();
    let ss_res: f64 = pts
        .iter()
        .map(|p| (p.1 - (slope * p.0 + intercept)).powi(2))
        .sum();
    let r2 = if syy <= 1e-300 {
        1.0
    } else {
        (1.0 - ss_res / syy).clamp(0.0, 1.0)
    };
    Some((slope, intercept, r2))
}

/// Generates clean fork names `"{base} (fork N)"`, stripping any prior `(fork)` / `(fork N)` suffix.
pub(crate) fn next_fork_title(current_title: &str, existing_titles: &[String]) -> String {
    let trimmed = current_title.trim();
    let base = if let Some(b) = trimmed.strip_suffix(" (fork)") {
        b.trim()
    } else if let Some(idx) = trimmed.rfind(" (fork ") {
        let rest = &trimmed[idx + 7..];
        if let Some(num) = rest.strip_suffix(')') {
            if !num.is_empty() && num.chars().all(|c| c.is_ascii_digit()) {
                trimmed[..idx].trim()
            } else {
                trimmed
            }
        } else {
            trimmed
        }
    } else {
        trimmed
    };
    let base = if base.is_empty() { "Experiment" } else { base };
    let mut n = 1usize;
    loop {
        let cand = format!("{base} (fork {n})");
        if !existing_titles.iter().any(|t| t == &cand) {
            return cand;
        }
        n += 1;
    }
}

/// Generates a dynamic filter placeholder from the workflow's actual parameters and metrics.
pub(crate) fn dynamic_filter_hint(runs: &[RunRecord]) -> String {
    let mut params: Vec<String> = runs.iter().flat_map(|r| r.params.keys().cloned()).collect();
    params.sort();
    params.dedup();
    let param = params
        .iter()
        .find(|p| {
            let vals: Vec<f64> = runs
                .iter()
                .filter_map(|r| r.params.get(*p).copied())
                .collect();
            vals.windows(2)
                .any(|w| (w[0] - w[1]).abs() > 1e-15 * w[0].abs().max(1e-300))
        })
        .or_else(|| params.first())
        .cloned();

    let mut metrics: Vec<String> = runs
        .iter()
        .flat_map(|r| r.metrics.keys().cloned())
        .filter(|k| !matches!(k.as_str(), "n_solutions" | "dofs" | "seconds"))
        .collect();
    metrics.sort_by(|a, b| {
        App::metric_priority(a)
            .cmp(&App::metric_priority(b))
            .then_with(|| a.cmp(b))
    });
    metrics.dedup();
    let metric = metrics.first().cloned();

    let p_clause = param.map(|p| {
        if is_length_param(&p) {
            format!("params.{p} between 400 nm and 600 nm")
        } else if is_freq_param(&p) {
            format!("params.{p} > 100 THz")
        } else {
            format!("params.{p} > 0")
        }
    });
    let m_clause = metric.map(|m| {
        let sample = runs
            .iter()
            .filter_map(|r| r.metrics.get(&m).copied())
            .next();
        match sample {
            Some(v) if v.is_finite() => format!("metrics.{m} > {:.3}", v * 0.9),
            _ => format!("metrics.{m} > 0"),
        }
    });
    match (p_clause, m_clause) {
        (Some(p), Some(m)) => format!("{p} and {m}"),
        (Some(p), None) => format!("{p} and status = ok"),
        (None, Some(m)) => format!("{m} and star"),
        (None, None) => "status = ok and star".into(),
    }
}

/// Checks if a metric key represents a mode share / fraction / confinement quantity.
pub(crate) fn is_share_metric(k: &str) -> bool {
    k.starts_with("share_")
        || k.ends_with("_share")
        || k.ends_with("_fraction")
        || matches!(k, "gamma" | "confinement" | "te_fraction" | "tm_fraction")
}

/// Checks if a metric key is a mode / eigenvalue / resonance metric.
pub(crate) fn is_mode_metric(k: &str) -> bool {
    k.starts_with("neff_")
        || k.starts_with("eigenvalue_")
        || k.starts_with("value_")
        || k.starts_with("f1_")
        || k.starts_with("f_re_")
        || k.starts_with("q1")
        || k.starts_with("q_")
        || k.starts_with("loss_")
        || matches!(
            k,
            "n_g" | "n_b" | "v_g_m_s" | "te_fraction" | "tm_fraction" | "gamma" | "confinement"
        )
}

/// Computes which `params.*` and `metrics.*` columns should be hidden for a given `ColPreset` and active physics/study.
pub(crate) fn hidden_cols_for_preset(
    param_keys: &[String],
    metric_keys: &[String],
    varying_params: &BTreeSet<String>,
    active_physics: &str,
    active_study: &str,
    preset: ColPreset,
) -> BTreeSet<String> {
    let mut hidden = BTreeSet::new();
    if preset == ColPreset::All {
        return hidden;
    }
    match preset {
        ColPreset::All => {}
        ColPreset::Parameters => {
            let primary_m = metric_keys.first().cloned();
            for mk in metric_keys {
                if primary_m.as_deref() != Some(mk.as_str()) {
                    hidden.insert(format!("metrics.{mk}"));
                }
            }
        }
        ColPreset::Shares => {
            for pk in param_keys {
                if !varying_params.contains(pk) {
                    hidden.insert(format!("params.{pk}"));
                }
            }
            for mk in metric_keys {
                if !is_share_metric(mk) && !matches!(mk.as_str(), "neff_re" | "dofs" | "seconds") {
                    hidden.insert(format!("metrics.{mk}"));
                }
            }
        }
        ColPreset::Modes => {
            for pk in param_keys {
                if !varying_params.contains(pk) {
                    hidden.insert(format!("params.{pk}"));
                }
            }
            for mk in metric_keys {
                if !is_mode_metric(mk) && !matches!(mk.as_str(), "dofs" | "seconds") {
                    hidden.insert(format!("metrics.{mk}"));
                }
            }
        }
        ColPreset::Summary => {
            for pk in param_keys {
                if !varying_params.contains(pk) && param_keys.len() > 3 {
                    hidden.insert(format!("params.{pk}"));
                }
            }
            for mk in metric_keys {
                let keep = summary_metric_visible(active_physics, active_study, mk);
                if !keep {
                    hidden.insert(format!("metrics.{mk}"));
                }
            }
            // Ensure at least one metric remains visible if any metric exists.
            if !metric_keys.is_empty()
                && metric_keys
                    .iter()
                    .all(|mk| hidden.contains(&format!("metrics.{mk}")))
            {
                if let Some(first) = metric_keys.first() {
                    hidden.remove(&format!("metrics.{first}"));
                }
            }
        }
    }
    hidden
}

fn summary_metric_visible(physics: &str, study: &str, mk: &str) -> bool {
    if matches!(mk, "dofs" | "seconds") {
        return true;
    }
    match (physics, study) {
        ("ems", "modes" | "axisymmetric_modes" | "bloch") => {
            matches!(
                mk,
                "neff_re"
                    | "neff_im"
                    | "neff_re_1"
                    | "neff_re_2"
                    | "loss_db_cm"
                    | "loss_db_per_cm"
                    | "n_g"
                    | "te_fraction"
                    | "tm_fraction"
                    | "gamma"
                    | "confinement"
            )
        }
        ("ems", "cavity") => {
            mk.starts_with("f1_")
                || mk.starts_with("f_re_1")
                || matches!(mk, "q1" | "q_1" | "eigenvalue_re" | "value_1")
        }
        ("ems", _) => {
            mk.starts_with("s11")
                || mk.starts_with("s21")
                || mk.contains("transmission")
                || mk.contains("reflection")
                || mk.starts_with("neff_re")
                || mk.starts_with("max_e")
        }
        ("dfs", "electrostatic") => {
            mk.contains("cap")
                || mk.starts_with("c_")
                || mk.contains("energy")
                || mk.starts_with("max_e")
                || mk.starts_with("charge")
                || mk.starts_with("voltage")
        }
        ("dfs", "heat_stationary" | "heat_transient") => {
            mk.contains("temp")
                || mk.starts_with("max_t")
                || mk.starts_with("min_t")
                || mk.starts_with("mean_t")
                || mk.contains("heat")
                || mk.contains("flux")
        }
        ("sms", "eigenfrequency" | "axisymmetric_eigenfrequency") => {
            mk.starts_with("f1_")
                || mk.starts_with("f_re_1")
                || matches!(
                    mk,
                    "value_1" | "eigenvalue_re" | "eigenvalue_re_1" | "q1" | "q_1"
                )
        }
        ("sms", _) => {
            mk.contains("mises")
                || mk.starts_with("max_u")
                || mk.contains("disp")
                || mk.contains("compliance")
                || mk.contains("freq")
        }
        _ => {
            !mk.starts_with("share_in_")
                && !mk.starts_with("eigenvalue_re_")
                && !mk.starts_with("eigenvalue_im_")
                && !mk.starts_with("value_")
        }
    }
}

/// Splits parameter keys into `(pinned_varying_or_swept, remaining_constant)` preserving sorted order.
pub(crate) fn partition_param_cols(
    pk: &[String],
    runs: &[RunRecord],
    active_sweep_params: &[String],
    plot_x: &str,
) -> (Vec<String>, Vec<String>) {
    let ok: Vec<&RunRecord> = runs.iter().filter(|r| r.status == RunStatus::Ok).collect();
    let varies = |k: &str| {
        let v: Vec<f64> = ok.iter().filter_map(|r| r.params.get(k).copied()).collect();
        v.windows(2)
            .any(|p| (p[0] - p[1]).abs() > 1e-15 * p[0].abs().max(1e-300))
    };
    let mut pinned = Vec::new();
    let mut rest = Vec::new();
    for k in pk {
        if varies(k)
            || active_sweep_params.iter().any(|s| s == k)
            || (!plot_x.is_empty() && plot_x == k)
        {
            pinned.push(k.clone());
        } else {
            rest.push(k.clone());
        }
    }
    (pinned, rest)
}

/// Returns a warning if `cur` has a different mesh hash or cell count from `prev`.
pub(crate) fn mesh_diff_warning(cur: &RunRecord, prev: Option<&RunRecord>) -> Option<String> {
    let prev = prev?;
    let hash_diff = match (&cur.mesh_hash, &prev.mesh_hash) {
        (Some(a), Some(b)) => a != b,
        _ => false,
    };
    let cells_diff = match (cur.mesh_cells, prev.mesh_cells) {
        (Some(a), Some(b)) => a != b,
        _ => false,
    };
    if !hash_diff && !cells_diff {
        return None;
    }
    let prev_short = prev.id.split('_').next().unwrap_or(&prev.id);
    match (prev.mesh_cells, cur.mesh_cells) {
        (Some(pc), Some(cc)) if pc != cc => Some(format!(
            "Mesh changed vs {prev_short}: {pc} → {cc} cells{}",
            if hash_diff {
                " (mesh hash differs)"
            } else {
                ""
            }
        )),
        _ => Some(format!("Mesh hash changed vs {prev_short}")),
    }
}

impl App {
    fn locked(&self, id: &str) -> bool {
        self.shell.run.as_ref().is_some_and(|r| r.wf_id == id) && self.busy.is_some()
    }

    fn sweep_active_for(&self, id: &str) -> bool {
        self.sweep
            .as_ref()
            .is_some_and(|a| a.wf_id == id && !a.complete())
    }

    pub(crate) fn unassigned_material_count(&self) -> usize {
        let Some(active) = self.active() else {
            return 0;
        };
        let Some(spec) = self.engine.project().spec(&active) else {
            return 0;
        };
        let regions = self.material_regions();
        regions
            .iter()
            .filter(|(base, key)| {
                !spec.materials.contains_key(key) && !spec.materials.contains_key(base)
            })
            .count()
    }

    fn active_sweep_params(&self, w: &OpenWf) -> Vec<String> {
        let mut out = Vec::new();
        if let Some(a) = self.sweep.as_ref().filter(|a| a.wf_id == w.id) {
            if !a.param.is_empty() {
                out.push(a.param.clone());
            }
            for (t, _) in &a.axes {
                let n = t.name().to_string();
                if !n.is_empty() && !out.contains(&n) {
                    out.push(n);
                }
            }
        }
        if w.sweep.shown {
            if !w.sweep.param.is_empty() && !out.contains(&w.sweep.param) {
                out.push(w.sweep.param.clone());
            }
            for ax in &w.sweep.axes {
                let n = ax.target.name().to_string();
                if !n.is_empty() && !out.contains(&n) {
                    out.push(n);
                }
            }
        }
        out
    }

    fn wf_display_units(&self) -> DisplayUnits {
        let s = self.shell.settings();
        DisplayUnits::from_settings(&s.length_unit, &s.frequency_unit)
    }

    pub fn workflow_ui(&mut self, ui: &mut egui::Ui, id: &str) {
        let Some(mut w) = self.shell.open.remove(id) else {
            self.shell.page = Page::Dashboard;
            return;
        };
        self.staged_picker = Some((id.to_string(), std::mem::take(&mut w.picker)));
        let mut acts: Vec<Act> = vec![];
        let locked = self.locked(id);
        let sweep_active = self.sweep_active_for(id);
        let ctx = ui.ctx().clone();
        let active_loaded = !locked
            && w.load_error.is_none()
            && self.shell.loaded.as_ref() == Some(&(w.id.clone(), w.exp.clone()));
        let can_undo = active_loaded && w.undo.get(&w.exp).is_some_and(|u| !u.is_empty());
        let can_redo = active_loaded && w.redo.get(&w.exp).is_some_and(|r| !r.is_empty());
        self.wf_header_bar(ui, &mut w, &mut acts, locked, can_undo, can_redo);
        if locked || sweep_active {
            self.wf_progress_strip(ui, &mut w, &mut acts, locked, sweep_active);
        }
        match w.sub {
            Sub::Compare => self.wf_compare(ui, &mut w, &mut acts),
            Sub::Runs => self.wf_runs(ui, &mut w, &mut acts),
            Sub::Main => self.wf_model(ui, &mut w, &mut acts, locked),
        }
        let notes_base_id = egui::Id::unique(("wf_notes_base", &w.id));
        if w.notes_open {
            let baseline = ctx
                .data(|d| d.get_temp::<String>(notes_base_id))
                .unwrap_or_else(|| {
                    ctx.data_mut(|d| d.insert_temp(notes_base_id, w.notes.clone()));
                    w.notes.clone()
                });
            let mut open = true;
            let mut commit = false;
            egui::Window::new("Notes")
                .open(&mut open)
                .default_size([460.0, 320.0])
                .show(&ctx, |ui| {
                    let r = ui.add(
                        egui::TextEdit::multiline(&mut w.notes)
                            .desired_width(f32::INFINITY)
                            .desired_rows(12)
                            .hint_text("Free text. Saved with the workflow."),
                    );
                    if r.lost_focus() && w.notes != baseline {
                        commit = true;
                    }
                });
            if !open {
                w.notes_open = false;
                if w.notes != baseline {
                    commit = true;
                }
                ctx.data_mut(|d| d.remove::<String>(notes_base_id));
            } else if commit {
                ctx.data_mut(|d| d.insert_temp(notes_base_id, w.notes.clone()));
            }
            if commit {
                acts.push(Act::Notes(w.notes.clone()));
            }
        } else {
            ctx.data_mut(|d| d.remove::<String>(notes_base_id));
        }
        if let Some((sid, p)) = self.staged_picker.take() {
            if sid == id {
                w.picker = p;
            }
        }
        self.shell.open.insert(id.to_string(), w);
        for a in acts {
            self.apply_act(id, a);
        }
    }

    /// Makes sure the workflow of the tab has a folder (a draft gets one on its first change). `false` when that failed.
    pub(crate) fn ensure_dir(&mut self, id: &str) -> bool {
        if self
            .shell
            .open
            .get(id)
            .is_some_and(|w| w.load_error.is_some())
        {
            return false;
        }
        if self.shell.open.get(id).is_some_and(|w| w.dir.is_some()) {
            return true;
        }
        let Ok(spec) = self.spec_json() else {
            return false;
        };
        self.persist_draft(id, &spec).is_ok()
    }

    fn apply_act(&mut self, id: &str, a: Act) {
        match a {
            Act::Tab(t) => {
                if let Some(w) = self.shell.open.get_mut(id) {
                    w.tab = t;
                    w.sub = Sub::Main;
                    w.drawer_open = true;
                    w.drawer_tucked = false;
                }
                self.tab = t;
                self.picking = None;
            }
            Act::Sub(s) => {
                if let Some(w) = self.shell.open.get_mut(id) {
                    w.sub = s;
                }
            }
            Act::LoadExp(e) => self.load_experiment(id, &e),
            Act::NewExp => {
                if !self.ensure_dir(id) {
                    return;
                }
                self.flush();
                let spec = crate::examples::blank_json(
                    &self.active().unwrap_or_else(|| "ems".into()),
                    false,
                );
                let n = self
                    .shell
                    .open
                    .get(id)
                    .and_then(|w| w.dir.as_ref())
                    .map(|d| d.wf.experiments.len() + 1)
                    .unwrap_or(2);
                if let Ok(spec) = spec {
                    let res = self
                        .shell
                        .open
                        .get_mut(id)
                        .and_then(|w| w.dir.as_mut())
                        .map(|d| d.add_experiment(&format!("Experiment {n}"), &spec, None));
                    match res {
                        Some(Ok(e)) => {
                            self.refresh_entries();
                            self.load_experiment(id, &e);
                        }
                        Some(Err(e)) => self.set_error(e),
                        None => {}
                    }
                }
            }
            Act::Fork => {
                if !self.ensure_dir(id) {
                    return;
                }
                self.flush();
                let Some(w) = self.shell.open.get_mut(id) else {
                    return;
                };
                let eid = w.exp.clone();
                let existing: Vec<String> = w
                    .dir
                    .as_ref()
                    .map(|d| d.wf.experiments.iter().map(|e| e.title.clone()).collect())
                    .unwrap_or_default();
                let title = w
                    .dir
                    .as_ref()
                    .and_then(|d| d.wf.experiment(&w.exp))
                    .map(|e| e.title.clone())
                    .unwrap_or_default();
                let fork_name = next_fork_title(&title, &existing);
                let res = w.dir.as_mut().map(|d| d.fork(&eid, &fork_name));
                match res {
                    Some(Ok(e)) => {
                        self.refresh_entries();
                        self.load_experiment(id, &e);
                    }
                    Some(Err(e)) => self.set_error(e),
                    None => {}
                }
            }
            Act::RenameExp(new_title) => {
                let trimmed = new_title.trim();
                if trimmed.is_empty() {
                    return;
                }
                if let Some(w) = self.shell.open.get_mut(id) {
                    let eid = w.exp.clone();
                    if let Some(d) = w.dir.as_mut() {
                        if let Err(e) = d.set_experiment_title(&eid, trimmed) {
                            self.set_error(e);
                        }
                    }
                }
                self.refresh_entries();
            }
            Act::Link(from, to, label) => {
                let r = self
                    .shell
                    .open
                    .get_mut(id)
                    .and_then(|w| w.dir.as_mut())
                    .map(|d| d.link(&from, &to, &label));
                if let Some(Err(e)) = r {
                    self.set_error(e);
                }
                self.refresh_entries();
            }
            Act::Compute => self.shell_compute(),
            Act::Sweep(f) => self.start_sweep(id, &f),
            Act::Cancel => self.shell.confirm_cancel = true,
            Act::Star(rid, star) => {
                let r = self.shell.open.get_mut(id).and_then(|w| {
                    let eid = w.exp.clone();
                    w.dir.as_mut().map(|d| {
                        d.patch_run(
                            &eid,
                            &rid,
                            RunPatch {
                                star: Some(star),
                                ..Default::default()
                            },
                        )
                    })
                });
                if let Some(Err(e)) = r {
                    self.set_error(e);
                }
                if let Some(w) = self.shell.open.get_mut(id) {
                    w.reload_runs();
                }
            }
            Act::PatchRunNote(rid, note) => {
                let r = self.shell.open.get_mut(id).and_then(|w| {
                    let eid = w.exp.clone();
                    w.dir.as_mut().map(|d| {
                        d.patch_run(
                            &eid,
                            &rid,
                            RunPatch {
                                note: Some(note),
                                ..Default::default()
                            },
                        )
                    })
                });
                if let Some(Err(e)) = r {
                    self.set_error(e);
                }
                if let Some(w) = self.shell.open.get_mut(id) {
                    w.reload_runs();
                }
            }
            Act::PatchRunTags(rid, tags) => {
                let r = self.shell.open.get_mut(id).and_then(|w| {
                    let eid = w.exp.clone();
                    w.dir.as_mut().map(|d| {
                        d.patch_run(
                            &eid,
                            &rid,
                            RunPatch {
                                tags: Some(tags),
                                ..Default::default()
                            },
                        )
                    })
                });
                if let Some(Err(e)) = r {
                    self.set_error(e);
                }
                if let Some(w) = self.shell.open.get_mut(id) {
                    w.reload_runs();
                }
            }
            Act::Title(t) => {
                if t.trim().is_empty() {
                    return;
                }
                if let Some(w) = self.shell.open.get_mut(id) {
                    w.draft_title = t.trim().to_string();
                }
                if self.ensure_dir(id) {
                    let r = self
                        .shell
                        .open
                        .get_mut(id)
                        .and_then(|w| w.dir.as_mut())
                        .map(|d| d.set_title(&t));
                    if let Some(Err(e)) = r {
                        self.set_error(e);
                    }
                    self.refresh_entries();
                }
            }
            Act::Tags(t) => {
                if let Some(w) = self.shell.open.get_mut(id) {
                    w.tags = t.clone();
                }
                if self.ensure_dir(id) {
                    let r = self
                        .shell
                        .open
                        .get_mut(id)
                        .and_then(|w| w.dir.as_mut())
                        .map(|d| d.set_tags(t));
                    if let Some(Err(e)) = r {
                        self.set_error(e);
                    }
                    self.refresh_entries();
                }
            }
            Act::Notes(text) => {
                if text.trim().is_empty()
                    && self.shell.open.get(id).is_some_and(|w| w.dir.is_none())
                {
                    return;
                }
                if self
                    .shell
                    .open
                    .get(id)
                    .and_then(|w| w.dir.as_ref())
                    .is_some_and(|d| d.notes() == text)
                {
                    return;
                }
                if self.ensure_dir(id) {
                    let r = self
                        .shell
                        .open
                        .get_mut(id)
                        .and_then(|w| w.dir.as_mut())
                        .map(|d| d.set_notes(&text));
                    if let Some(Err(e)) = r {
                        self.set_error(e);
                    }
                }
            }
            Act::Pin | Act::Done => {
                if !self.ensure_dir(id) {
                    return;
                }
                let done = matches!(a, Act::Done);
                let r = self
                    .shell
                    .open
                    .get_mut(id)
                    .and_then(|w| w.dir.as_mut())
                    .map(|d| {
                        if done {
                            d.set_status(
                                if d.wf.status == nyx_engine::facade::store::Status::Done {
                                    nyx_engine::facade::store::Status::Active
                                } else {
                                    nyx_engine::facade::store::Status::Done
                                },
                            )
                        } else {
                            d.set_pinned(!d.wf.pinned)
                        }
                    });
                if let Some(Err(e)) = r {
                    self.set_error(e);
                }
                self.refresh_entries();
            }
            Act::OpenFolder => {
                if let Some(d) = self
                    .shell
                    .open
                    .get(id)
                    .and_then(|w| w.dir.as_ref())
                    .map(|d| d.root.clone())
                {
                    self.reveal(&d);
                } else {
                    self.status =
                        "Nothing is saved yet: the folder appears with the first change.".into();
                }
            }
            Act::Close => self.close_tab(id),
            Act::ExportCsv => self.export_runs_csv(id),
            Act::Script => self.toggle_nys_script(),
            Act::SaveNow => {
                if self.ensure_dir(id) {
                    self.flush();
                    self.status = "Saved workflow.".into();
                }
            }
            Act::Undo => self.undo_edit(),
            Act::Redo => self.redo_edit(),
            Act::RevertToLastRun => self.revert_to_last_run(),
            // a run was clicked for field view (or the polarization asked for): load its result into the viewport with Results beside it
            Act::Field(rid) => {
                let info = self.shell.open.get(id).and_then(|w| {
                    let r = w.runs.iter().find(|r| r.id == rid)?;
                    Some((
                        w.exp.clone(),
                        r.status,
                        w.dir.as_ref().map(|d| {
                            (
                                d.root.clone(),
                                d.root.join(&w.exp),
                                d.blob_h5(&rid),
                                r.artifacts.clone(),
                            )
                        }),
                    ))
                });
                if let Some((exp, status, paths)) = info {
                    if status != RunStatus::Ok {
                        if let Some(w) = self.shell.open.get_mut(id) {
                            w.focus = Some(rid);
                            w.show_failed = true;
                        }
                        return;
                    }
                    let is_live = self
                        .shell
                        .live_run
                        .as_ref()
                        .is_some_and(|lr| lr.wf_id == id && lr.exp == exp && lr.run == rid)
                        && !self.results.is_empty();
                    if is_live {
                        if let Some(w) = self.shell.open.get_mut(id) {
                            w.focus = Some(rid);
                            w.tab = Tab::Results;
                            w.sub = Sub::Main;
                        }
                        self.tab = Tab::Results;
                        self.show_results = self.current.is_some();
                        return;
                    }
                    let has_h5 = paths.is_some_and(|(wf_root, exp_dir, blob_h5, arts)| {
                        blob_h5.exists()
                            || arts.iter().any(|a| {
                                (a.kind == "result" || a.path.ends_with(".h5"))
                                    && (wf_root.join(&a.path).exists()
                                        || exp_dir.join(&a.path).exists())
                            })
                    });
                    if let Some(w) = self.shell.open.get_mut(id) {
                        w.focus = Some(rid.clone());
                    }
                    if has_h5 {
                        self.load_run_results(id, &exp, &rid);
                    } else {
                        if let Some(w) = self.shell.open.get_mut(id) {
                            w.tab = Tab::Results;
                            w.sub = Sub::Main;
                        }
                        self.tab = Tab::Results;
                        self.current = None;
                        self.show_results = false;
                        self.status = format!("Run {rid} has recorded scalars only — no HDF5 fields saved; press Compute to generate fields.");
                    }
                }
            }
            Act::PreviewRunPoint {
                label,
                run_id,
                sweep,
                mode_idx,
            } => {
                if let Some(w) = self.shell.open.get_mut(id) {
                    w.preview_miss_cta = None;
                    if let Some(rid) = &run_id {
                        w.focus = Some(rid.clone());
                    }
                }
                if let Some((sweep_id, pt_idx)) = sweep {
                    if let Some((model, results)) =
                        self.engine.sweep_point_preview(sweep_id, pt_idx)
                    {
                        let mesh = model.mixed_mesh();
                        self.enter_preview_result(
                            label,
                            run_id,
                            mesh,
                            Some(model),
                            results,
                            mode_idx,
                        );
                        return;
                    }
                }
                let h5_path = self.shell.open.get(id).and_then(|w| {
                    let rid = run_id.as_deref()?;
                    let d = w.dir.as_ref()?;
                    let exp_dir = d.root.join(&w.exp);
                    let mut path = d.blob_h5(rid);
                    if let Some(r) = w.runs.iter().find(|r| r.id == rid) {
                        if let Some(art) = r
                            .artifacts
                            .iter()
                            .find(|a| a.kind == "result" || a.path.ends_with(".h5"))
                        {
                            let p_root = d.root.join(&art.path);
                            let p_exp = exp_dir.join(&art.path);
                            if p_root.exists() {
                                path = p_root;
                            } else if p_exp.exists() {
                                path = p_exp;
                            }
                        }
                    }
                    (!path.to_string_lossy().ends_with(".partial") && path.exists()).then_some(path)
                });
                if let Some(path) = h5_path {
                    if let Ok(prev) = self.engine.read_results_preview(&path) {
                        if let Some(mesh) = prev.mesh {
                            let map = prev.results.into_iter().collect();
                            self.enter_preview_result(
                                label,
                                run_id,
                                std::sync::Arc::new(mesh),
                                None,
                                map,
                                mode_idx,
                            );
                            return;
                        }
                    }
                }
                if let Some(w) = self.shell.open.get_mut(id) {
                    w.preview_miss_cta = Some(crate::shell::PreviewMissCta {
                        label: label.clone(),
                        run_id,
                        sweep,
                        mode_idx,
                    });
                }
                self.status = format!("No saved fields for {label}; click 'Solve this point to inspect mode {}' to run it.", mode_idx + 1);
            }
            Act::SolveSweepPoint {
                label,
                run_id,
                sweep,
                mode_idx,
            } => {
                if self.busy.is_some() {
                    return;
                }
                let mut geom_updates: Vec<(String, f64)> = Vec::new();
                let mut study_updates: Vec<(String, String, f64)> = Vec::new();
                if let Some((sweep_id, pt_idx)) = sweep {
                    if let Some(a) = self.sweep.as_ref().filter(|a| a.id == sweep_id) {
                        if let Some(p) = a.points.get(pt_idx) {
                            if a.axes.is_empty() || p.values.is_empty() {
                                geom_updates.push((a.param.clone(), p.value));
                            } else {
                                for ((target, _), &val) in a.axes.iter().zip(&p.values) {
                                    match target {
                                        crate::sweepui::SweepTarget::Geom(n) => {
                                            geom_updates.push((n.clone(), val))
                                        }
                                        crate::sweepui::SweepTarget::Study {
                                            physics,
                                            param,
                                            ..
                                        } => {
                                            study_updates.push((
                                                physics.clone(),
                                                param.clone(),
                                                val,
                                            ));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                if geom_updates.is_empty() && study_updates.is_empty() {
                    if let Some(rid) = &run_id {
                        if let Some(r) = self
                            .shell
                            .open
                            .get(id)
                            .and_then(|w| w.runs.iter().find(|r| &r.id == rid))
                        {
                            let active = self.active();
                            for (k, &val) in &r.params {
                                if self.geom_edit.params.iter().any(|p| &p.name == k) {
                                    geom_updates.push((k.clone(), val));
                                } else if let Some(ref phys) = active {
                                    study_updates.push((phys.clone(), k.clone(), val));
                                }
                            }
                        }
                    }
                }
                for (name, val) in geom_updates {
                    if let Some(p) = self.geom_edit.params.iter_mut().find(|p| p.name == name) {
                        p.value = nyx_engine::facade::geom::expr::Expr::Num(val);
                        self.geometry_dirty = true;
                    }
                    let _ = self.engine.call(
                        "set_param",
                        &serde_json::json!({ "name": name, "value": val }),
                    );
                }
                for (phys, param, val) in study_updates {
                    if let Some(mut spec) = self.engine.project().spec(&phys).cloned() {
                        if spec.study.params.is_null() {
                            spec.study.params = serde_json::json!({});
                        }
                        if let Some(obj) = spec.study.params.as_object_mut() {
                            obj.insert(param, serde_json::json!(val));
                            self.set_problem(&phys, &spec);
                        }
                    }
                }
                self.pending_mode_after_solve = Some(mode_idx);
                self.status = format!("Solving {label} for mode {}…", mode_idx + 1);
                self.shell_compute();
            }
        }
    }

    fn export_runs_csv(&mut self, id: &str) {
        let Some(w) = self.shell.open.get(id) else {
            return;
        };
        let f = Filter::parse(&w.filter_text).unwrap_or_default();
        let rows: Vec<&RunRecord> = w
            .runs
            .iter()
            .filter(|r| f.matches(r) && (w.show_failed || r.status == RunStatus::Ok))
            .collect();
        let csv = nyx_engine::facade::store::runs::to_csv(&rows);
        let name = format!(
            "{}-runs.csv",
            nyx_engine::facade::store::util::slug(&w.title())
        );
        let Some(path) = rfd::FileDialog::new()
            .add_filter("CSV", &["csv"])
            .set_file_name(name)
            .save_file()
        else {
            return;
        };
        match std::fs::write(&path, csv) {
            Ok(()) => {
                self.status = format!(
                    "Exported {} to {}",
                    fmt::plural(rows.len(), "run"),
                    path.display()
                )
            }
            Err(e) => self.set_error(format!("Could not write the file: {e}")),
        }
    }

    // ------------------------------------------------------------------------------------------------------ header & calm bar

    /// Unified calm instrument header bar: title, experiment & physics selectors, save glyph on the left;
    /// Undo/Redo, More ▾, Script dock toggle, and the sole filled Compute CTA on the right.
    fn wf_header_bar(
        &mut self,
        ui: &mut egui::Ui,
        w: &mut OpenWf,
        acts: &mut Vec<Act>,
        locked: bool,
        can_undo: bool,
        can_redo: bool,
    ) {
        let ctx = ui.ctx().clone();
        let load_bad = w.load_error.is_some();
        egui::Panel::top("wf_header_bar")
            .frame(
                egui::Frame::new()
                    .fill(theme::card(&ctx))
                    .inner_margin(egui::Margin::symmetric(12, 6))
                    .stroke(egui::Stroke::new(1.0, theme::line(&ctx))),
            )
            .show(ui, |ui| {
                let mut tags = w.tags.clone();
                let mut tags_changed = false;
                let total_w = ui.available_width();
                let compact_lbl = self.shell.settings().compact_labels;
                let wanted_right: f32 = if locked {
                    210.0
                } else if compact_lbl {
                    305.0
                } else {
                    360.0
                };
                let right_reserve = wanted_right.min((total_w * 0.48).max(200.0));
                let left_w = (total_w - right_reserve).max(150.0);

                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = 8.0;
                    ui.allocate_ui_with_layout(
                        egui::vec2(left_w, 30.0),
                        egui::Layout::left_to_right(egui::Align::Center),
                        |ui| {
                            ui.set_max_width(left_w);
                            ui.set_clip_rect(ui.max_rect());
                            ui.spacing_mut().item_spacing.x = 8.0;

                            let eid = egui::Id::unique(("title_edit", &w.id));
                            let focused = ctx.memory(|m| m.has_focus(eid));
                            let title_cap = (left_w * 0.30).clamp(90.0, 210.0);
                            let font = theme::title(24.0);
                            let mut buf = if focused {
                                w.draft_buf.clone()
                            } else {
                                let painter = ui.painter().clone();
                                let ink = theme::text(&ctx);
                                fmt::ellipsize_to_width(&w.title(), title_cap, |t| {
                                    painter
                                        .layout_no_wrap(t.to_string(), font.clone(), ink)
                                        .size()
                                        .x
                                })
                            };
                            let width =
                                (buf.chars().count().max(6) as f32 * 9.0).clamp(72.0, title_cap);
                            let r = ui.add(
                                egui::TextEdit::singleline(&mut buf)
                                    .id(eid)
                                    .font(font)
                                    .frame(egui::Frame::NONE)
                                    .desired_width(width)
                                    .text_color(theme::text(&ctx)),
                            );
                            if focused || r.has_focus() {
                                w.draft_buf = buf.clone();
                            }
                            if r.gained_focus() {
                                w.draft_buf = w.title();
                                ctx.request_repaint();
                            }
                            if focused && r.lost_focus() && buf.trim() != w.title() {
                                acts.push(Act::Title(buf.clone()));
                            }

                            self.experiment_menu(ui, w, acts, locked);
                            self.physics_menu(ui, locked || load_bad);

                            let failed = w.load_error.is_some();
                            let (save_full, save_state) = if let Some(err) = &w.load_error {
                                (format!("Failed to load · {err}"), kit::State::Failed)
                            } else {
                                match (&w.dir, w.saved_at) {
                                    (None, _) => (
                                        "Draft: nothing is saved until you change something"
                                            .to_string(),
                                        kit::State::Idle,
                                    ),
                                    (Some(_), Some(t)) => (
                                        format!(
                                            "Saved automatically · {}",
                                            ago(
                                                now_secs() - t.elapsed().as_secs() as i64,
                                                now_secs()
                                            )
                                        ),
                                        kit::State::Done,
                                    ),
                                    (Some(d), None) => (
                                        format!("Saved · {}", ago(d.wf.touched_secs(), now_secs())),
                                        kit::State::Done,
                                    ),
                                }
                            };
                            let g_resp = kit::glyph(ui, save_state).on_hover_text(save_full);
                            if failed && ui.available_width() > 90.0 {
                                ui.label(
                                    RichText::new("Load error")
                                        .size(12.0)
                                        .color(theme::danger(&ctx)),
                                );
                            }
                            let _ = g_resp;

                            tags.retain(|t| {
                                if ui.available_width() < 76.0 {
                                    return true;
                                }
                                let mut keep = true;
                                kit::chip(ui, t.as_str())
                                    .on_hover_text("Click to remove")
                                    .clicked()
                                    .then(|| keep = false);
                                tags_changed |= !keep;
                                keep
                            });
                        },
                    );

                    // Visual L->R order matches keyboard Tab order (Rule 4.3).
                    ui.horizontal(|ui| {
                        ui.spacing_mut().item_spacing.x = 6.0;
                        let mut hdr_anchor = None;
                        if !locked {
                            let u = kit::action_button(
                                ui,
                                &crate::commands::CMD_UNDO,
                                kit::ActionOpts {
                                    show_label: false,
                                    disabled_reason: (!can_undo).then_some("Nothing to undo"),
                                    group: "header",
                                    ..Default::default()
                                },
                            );
                            hdr_anchor = Some(u.response.id);
                            if u.activated {
                                acts.push(Act::Undo);
                            }
                            let r = kit::action_button(
                                ui,
                                &crate::commands::CMD_REDO,
                                kit::ActionOpts {
                                    show_label: false,
                                    disabled_reason: (!can_redo).then_some("Nothing to redo"),
                                    group: "header",
                                    ..Default::default()
                                },
                            );
                            if r.activated {
                                acts.push(Act::Redo);
                            }
                        }

                        let confirm_id = egui::Id::unique(("confirm_remove_physics", &w.id));
                        let mut confirm_phys = ctx
                            .data(|d| d.get_temp::<Option<String>>(confirm_id))
                            .flatten();
                        let active_phys = self.active();
                        let active_pname = active_phys.as_deref().map(|p| self.physics_name(p));

                        let more_resp = ui
                            .menu_button("More ▾", |ui| {
                                if ui
                                    .add_enabled(
                                        !locked && !load_bad,
                                        egui::Button::new("Save now"),
                                    )
                                    .clicked()
                                {
                                    acts.push(Act::SaveNow);
                                    ui.close();
                                }
                                let v = w.dir.as_ref().map(|d| d.wf.version).unwrap_or(0);
                                if ui
                                    .add_enabled(
                                        w.dir.is_some(),
                                        egui::Button::new(format!("Versions  v{v}")),
                                    )
                                    .on_disabled_hover_text("Versions start with the first change")
                                    .clicked()
                                {
                                    self.shell.sheet = Sheet::Versions;
                                    self.shell.version_sel = None;
                                    ui.close();
                                }
                                if ui
                                    .add_enabled(!load_bad, egui::Button::new("Share / export"))
                                    .on_disabled_hover_text(
                                        "Fix or restore this workflow before sharing",
                                    )
                                    .clicked()
                                {
                                    self.shell.sheet = Sheet::Share;
                                    ui.close();
                                }
                                let last_run_ver = w.runs.last().map(|r| r.version);
                                let can_revert =
                                    !locked && w.dir.is_some() && last_run_ver.is_some();
                                let revert_lbl = match last_run_ver {
                                    Some(rv) => format!("Revert to last run (v{rv})"),
                                    None => "Revert to last run".into(),
                                };
                                if ui
                                    .add_enabled(can_revert, egui::Button::new(revert_lbl))
                                    .on_disabled_hover_text(
                                        "No run recorded yet in this experiment",
                                    )
                                    .clicked()
                                {
                                    acts.push(Act::RevertToLastRun);
                                    ui.close();
                                }
                                ui.separator();
                                let (pinned, done) = w
                                    .dir
                                    .as_ref()
                                    .map(|d| {
                                        (
                                            d.wf.pinned,
                                            d.wf.status == nyx_engine::facade::store::Status::Done,
                                        )
                                    })
                                    .unwrap_or((false, false));
                                if ui
                                    .button(if pinned {
                                        "Unpin from the dashboard"
                                    } else {
                                        "Pin to the dashboard"
                                    })
                                    .clicked()
                                {
                                    acts.push(Act::Pin);
                                    ui.close();
                                }
                                if ui
                                    .button(if done {
                                        "Mark active again"
                                    } else {
                                        "Mark done (moves to Earlier)"
                                    })
                                    .clicked()
                                {
                                    acts.push(Act::Done);
                                    ui.close();
                                }
                                if ui.button("Notes").clicked() {
                                    w.notes_open = true;
                                    ui.close();
                                }
                                if ui.button("Open folder").clicked() {
                                    acts.push(Act::OpenFolder);
                                    ui.close();
                                }
                                ui.separator();
                                ui.label(kit::muted(ui, "Add a tag").size(12.5));
                                let t = ui.add(
                                    egui::TextEdit::singleline(&mut w.tag_input)
                                        .hint_text("name, then Enter")
                                        .desired_width(150.0),
                                );
                                if t.lost_focus()
                                    && ctx.input(|i| i.key_pressed(egui::Key::Enter))
                                    && !w.tag_input.trim().is_empty()
                                {
                                    tags.push(w.tag_input.trim().to_lowercase());
                                    w.tag_input.clear();
                                    tags_changed = true;
                                }
                                if let (Some(active), Some(pname)) =
                                    (active_phys.as_ref(), active_pname.as_ref())
                                {
                                    if !locked && !load_bad {
                                        ui.separator();
                                        if confirm_phys.as_deref() == Some(active.as_str()) {
                                            ui.label(
                                                RichText::new(format!(
                                                    "Remove {pname} and its conditions?"
                                                ))
                                                .color(theme::danger(&ctx))
                                                .size(12.5),
                                            );
                                            ui.horizontal(|ui| {
                                                if kit::danger(ui, "Confirm remove").clicked() {
                                                    self.cmd(
                                                        "remove_physics",
                                                        serde_json::json!({ "physics": active }),
                                                    );
                                                    self.picking = None;
                                                    self.rules_dirty = true;
                                                    let next_active = self.active();
                                                    self.current =
                                                        next_active.as_ref().and_then(|a| {
                                                            self.results.iter().position(|r| {
                                                                r.physics.as_deref()
                                                                    == Some(a.as_str())
                                                            })
                                                        });
                                                    confirm_phys = None;
                                                    ui.close();
                                                }
                                                if ui.button("Keep").clicked() {
                                                    confirm_phys = None;
                                                }
                                            });
                                        } else if ui.button(format!("Remove {pname}…")).clicked()
                                        {
                                            confirm_phys = Some(active.clone());
                                        }
                                    }
                                }
                            })
                            .response
                            .on_hover_text("More workflow actions");
                        if more_resp.has_focus() {
                            kit::paint_dual_focus_ring(ui, more_resp.rect, 6.0);
                        }
                        if hdr_anchor.is_none() {
                            hdr_anchor = Some(more_resp.id);
                        }
                        ctx.data_mut(|d| d.insert_temp(confirm_id, confirm_phys));

                        let f1_btn = kit::action_button(
                            ui,
                            &crate::commands::CMD_VERNIER,
                            kit::ActionOpts {
                                show_label: true,
                                selected: crate::commands::is_vernier_open(&ctx),
                                group: "header",
                                ..Default::default()
                            },
                        );
                        if f1_btn.activated {
                            crate::commands::toggle_vernier(&ctx);
                        }

                        let script_btn = kit::action_button(
                            ui,
                            &crate::commands::CMD_SCRIPT,
                            kit::ActionOpts {
                                show_label: !compact_lbl,
                                selected: self.nys.open,
                                group: "header",
                                ..Default::default()
                            },
                        );
                        if script_btn.activated {
                            acts.push(Act::Script);
                        }

                        if locked {
                            if self.cancel_requested() {
                                ui.add_enabled(
                                    false,
                                    egui::Button::new("Cancelling…")
                                        .min_size(egui::vec2(0.0, 28.0)),
                                )
                                .on_disabled_hover_text(
                                    "Stop already requested; waiting for the solver",
                                );
                            } else {
                                let cancel_btn = kit::action_button(
                                    ui,
                                    &crate::commands::CMD_CANCEL,
                                    kit::ActionOpts {
                                        show_label: true,
                                        danger: true,
                                        group: "header",
                                        ..Default::default()
                                    },
                                );
                                if cancel_btn.activated {
                                    acts.push(Act::Cancel);
                                }
                            }
                        } else {
                            let check = self.can_compute();
                            let why = check.err();
                            let compute_btn = kit::action_button(
                                ui,
                                &crate::commands::CMD_COMPUTE,
                                kit::ActionOpts {
                                    show_label: true,
                                    primary: why.is_none(),
                                    disabled_reason: why.as_deref(),
                                    group: "header",
                                    ..Default::default()
                                },
                            );
                            if compute_btn.activated {
                                acts.push(Act::Compute);
                            }
                        }
                        if let Some(id) = hdr_anchor {
                            crate::commands::record_landmark_focus(
                                &ctx,
                                crate::commands::Landmark::Header,
                                id,
                            );
                        }
                    });
                });
                if tags_changed {
                    acts.push(Act::Tags(tags));
                }
            });
    }

    // ------------------------------------------------------------------------------------------------------ the bar

    /// The experiments of the workflow as one menu of the bar (ADR 124): choose, rename, start blank, fork, diff vs parent, link two.
    fn experiment_menu(
        &mut self,
        ui: &mut egui::Ui,
        w: &mut OpenWf,
        acts: &mut Vec<Act>,
        locked: bool,
    ) {
        let ctx = ui.ctx().clone();
        let exps: Vec<(String, String, Option<String>, usize)> = match &w.dir {
            Some(d) => {
                d.wf.experiments
                    .iter()
                    .map(|e| {
                        (
                            e.id.clone(),
                            e.title.clone(),
                            e.parent.clone(),
                            e.runs.count,
                        )
                    })
                    .collect()
            }
            None => vec![("e1".into(), "Experiment 1".into(), None, 0)],
        };
        let cur_exp = exps.iter().find(|e| e.0 == w.exp).cloned();
        let current = cur_exp
            .as_ref()
            .map(|e| e.1.clone())
            .unwrap_or_else(|| "Experiment 1".into());
        let rename_key = egui::Id::unique(("wf_exp_rename", &w.id));
        ui.add_enabled_ui(!locked, |ui| {
            ui.menu_button(format!("{current} ▾"), |ui| {
                for (eid, title, parent, runs) in &exps {
                    let label = format!("{}{}  ·  {}", if parent.is_some() { "↳ " } else { "" }, title, fmt::plural(*runs, "run"));
                    if ui.selectable_label(*eid == w.exp, label).clicked() && *eid != w.exp {
                        ctx.data_mut(|d| d.remove::<String>(rename_key));
                        acts.push(Act::LoadExp(eid.clone()));
                        ui.close();
                    }
                }
                ui.separator();
                if w.dir.is_some() {
                    let mut rename_buf = ctx.data(|d| d.get_temp::<String>(rename_key));
                    if let Some(ref mut buf) = rename_buf {
                        ui.horizontal(|ui| {
                            let r = ui.add(egui::TextEdit::singleline(buf).desired_width(160.0).hint_text("Experiment title"));
                            let enter = r.lost_focus() && ctx.input(|i| i.key_pressed(egui::Key::Enter));
                            if (ui.small_button("Save").clicked() || enter) && !buf.trim().is_empty() {
                                acts.push(Act::RenameExp(buf.clone()));
                                ctx.data_mut(|d| d.remove::<String>(rename_key));
                                ui.close();
                                return;
                            }
                            if ui.small_button("Cancel").clicked() {
                                ctx.data_mut(|d| d.remove::<String>(rename_key));
                                return;
                            }
                            ctx.data_mut(|d| d.insert_temp(rename_key, buf.clone()));
                        });
                    } else if ui.button("Rename experiment…").clicked() {
                        ctx.data_mut(|d| d.insert_temp(rename_key, current.clone()));
                    }
                }
                if ui.button("New blank experiment").clicked() {
                    acts.push(Act::NewExp);
                    ui.close();
                }
                if ui.button("Fork this experiment").on_hover_text("Copies the set-up and remembers its parent").clicked() {
                    acts.push(Act::Fork);
                    ui.close();
                }
                if let (Some(d), Some((_, _, Some(parent_id), _))) = (&w.dir, &cur_exp) {
                    let parent_title = exps.iter().find(|e| e.0 == *parent_id).map(|e| e.1.as_str()).unwrap_or(parent_id.as_str());
                    ui.menu_button("Diff vs parent…", |ui| {
                        ui.set_min_width(360.0);
                        ui.label(RichText::new(format!("Compared to {parent_title}")).strong().size(12.5));
                        ui.separator();
                        let diff_text = (|| -> Result<String, String> {
                            let p_raw = d.read_spec(parent_id)?;
                            let c_raw = if self.shell.loaded.as_ref() == Some(&(w.id.clone(), w.exp.clone())) {
                                self.spec_json().unwrap_or_else(|_| d.read_spec(&w.exp).unwrap_or_default())
                            } else {
                                d.read_spec(&w.exp)?
                            };
                            let pv: serde_json::Value = serde_json::from_str(&p_raw).map_err(|e| e.to_string())?;
                            let cv: serde_json::Value = serde_json::from_str(&c_raw).map_err(|e| e.to_string())?;
                            let ch = versions::diff(&pv, &cv);
                            if ch.is_empty() {
                                Ok("No differences vs parent.".into())
                            } else {
                                Ok(versions::render(&ch))
                            }
                        })();
                        egui::ScrollArea::vertical().max_height(240.0).show(ui, |ui| match diff_text {
                            Ok(t) => {
                                ui.label(kit::mono(t).size(12.0));
                            }
                            Err(e) => {
                                ui.label(RichText::new(e).color(theme::danger(&ctx)).size(12.0));
                            }
                        });
                    });
                }
                let others: Vec<(String, String)> = exps.iter().filter(|e| e.0 != w.exp).map(|e| (e.0.clone(), e.1.clone())).collect();
                if w.dir.is_some() && !others.is_empty() {
                    let link_menu = ui.menu_button("Link this to…", |ui| {
                        for (eid, title) in others {
                            for label in ["same geometry", "validates", "compares"] {
                                if ui.button(format!("{label}: {title}")).clicked() {
                                    acts.push(Act::Link(w.exp.clone(), eid.clone(), label.into()));
                                    ui.close();
                                }
                            }
                        }
                    });
                    link_menu.response.on_hover_text("Record a named relationship (same geometry, validates, compares) between this experiment and another in the workflow.");
                }
            });
        });
    }

    /// Segmented control strip for project physics (`fmt::physics_sub_label`) + `+` add-physics button (`A2`, `B3`).
    /// Switching active physics updates what is shown without writing a workflow version (`shell::spec_key`).
    fn physics_menu(&mut self, ui: &mut egui::Ui, disabled: bool) {
        let ctx = ui.ctx().clone();
        let in_project: Vec<(String, String)> = self
            .engine
            .project()
            .physics
            .iter()
            .map(|s| {
                (
                    s.physics.clone(),
                    fmt::physics_sub_label(&s.physics, &s.study.kind).to_string(),
                )
            })
            .collect();
        let in_ids: Vec<&str> = in_project.iter().map(|(id, _)| id.as_str()).collect();
        let free: Vec<String> = self
            .engine
            .registry()
            .ids()
            .iter()
            .map(|s| s.to_string())
            .filter(|i| !in_ids.contains(&i.as_str()))
            .collect();
        let active = self.active().unwrap_or_default();
        ui.add_enabled_ui(!disabled, |ui| {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 4.0;
                if in_project.is_empty() {
                    ui.label(kit::muted(ui, "No physics"));
                } else {
                    egui::Frame::new()
                        .fill(theme::raised(&ctx))
                        .stroke(egui::Stroke::new(1.0, theme::edge(&ctx)))
                        .corner_radius(egui::CornerRadius::same(8))
                        .inner_margin(egui::Margin::symmetric(3, 2))
                        .show(ui, |ui| {
                            ui.horizontal(|ui| {
                                ui.spacing_mut().item_spacing.x = 2.0;
                                for (p, sub_label) in &in_project {
                                    let on = active == *p;
                                    let resp = ui
                                        .add(egui::Button::selectable(
                                            on,
                                            RichText::new(sub_label).size(13.0),
                                        ))
                                        .on_hover_text(format!(
                                            "{} (click to switch active physics)",
                                            self.physics_name(p)
                                        ));
                                    if resp.clicked() && !on {
                                        self.cmd("set_active", serde_json::json!({ "physics": p }));
                                        self.picking = None;
                                        self.rules_dirty = true;
                                        self.current = self
                                            .results
                                            .iter()
                                            .position(|r| r.physics.as_deref() == Some(p.as_str()));
                                    }
                                }
                            });
                        });
                }
                if !free.is_empty() && in_project.len() < 3 {
                    let add_btn = ui.menu_button("+", |ui| {
                        ui.label(kit::muted(ui, "Add physics").size(12.0));
                        for id in &free {
                            if ui.button(self.physics_name(id)).clicked() {
                                self.cmd("add_physics", serde_json::json!({ "physics": id }));
                                self.cmd("set_active", serde_json::json!({ "physics": id }));
                                self.picking = None;
                                self.rules_dirty = true;
                                self.current = self
                                    .results
                                    .iter()
                                    .position(|r| r.physics.as_deref() == Some(id.as_str()));
                                ui.close();
                            }
                        }
                    });
                    add_btn
                        .response
                        .on_hover_text("Add another physics to this workflow (remove via More ▾)");
                }
            });
        });
    }

    // ------------------------------------------------------------------------------------------------------ slim progress strip

    /// Slim top progress strip unified across single Compute (`self.shell.run`) and active Sweep (`self.sweep`) (`I1`, `K3`, `Y3`, `Y4`).
    fn wf_progress_strip(
        &mut self,
        ui: &mut egui::Ui,
        w: &mut OpenWf,
        acts: &mut Vec<Act>,
        locked: bool,
        sweep_active: bool,
    ) {
        let ctx = ui.ctx().clone();
        let log_drawer_id = egui::Id::unique(("wf_show_log_drawer", &w.id));
        let runs_drawer_id = egui::Id::unique(("wf_show_runs_drawer", &w.id));
        let mut show_log = ctx.data(|d| d.get_temp::<bool>(log_drawer_id).unwrap_or(false));
        let mut show_runs = ctx.data(|d| d.get_temp::<bool>(runs_drawer_id).unwrap_or(false));

        let (status, log) = match &self.job {
            Some(j) => (j.1.status(), j.1.log()),
            None => (Default::default(), vec![]),
        };
        let sweep_snap = self
            .sweep
            .as_ref()
            .filter(|a| a.wf_id == w.id && !a.complete())
            .map(|a| {
                let done = a.finished();
                let total = a.points.len().max(1);
                let active_stage = a
                    .points
                    .iter()
                    .find(|p| p.state == "running")
                    .map(|p| p.stage.clone())
                    .unwrap_or_default();
                (a.param.clone(), done, total, active_stage, a.points.clone())
            });

        egui::Panel::top("wf_progress_strip")
            .frame(
                egui::Frame::new()
                    .fill(theme::warm(&ctx))
                    .inner_margin(egui::Margin::symmetric(16, 6))
                    .stroke(egui::Stroke::new(1.0, theme::activity(&ctx))),
            )
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = 10.0;
                    kit::glyph(
                        ui,
                        if status.cancelled {
                            kit::State::Waiting
                        } else {
                            kit::State::Running
                        },
                    );
                    if let Some((ref param, done, total, ref stage, _)) = sweep_snap {
                        let frac = done as f32 / total as f32;
                        let msg = if stage.is_empty() {
                            format!("Sweep {param} · {done}/{total}")
                        } else {
                            format!("Sweep {param} · {done}/{total} · {stage}")
                        };
                        ui.label(RichText::new(msg).strong());
                        kit::bar(ui, Some(frac), 160.0);
                        ui.label(kit::mono(format!("{:.0} %", frac * 100.0)).size(12.5));
                    } else if locked {
                        let stage = if status.cancelled {
                            "Cancelling…".to_string()
                        } else if status.stage.is_empty() {
                            "Starting…".to_string()
                        } else {
                            status.stage.clone()
                        };
                        ui.label(RichText::new(stage).strong());
                        kit::bar(ui, status.fraction.map(|f| f as f32), 160.0);
                        let t = status.total_seconds;
                        let pct = status
                            .fraction
                            .map(|f| format!("{:.0} %", f * 100.0))
                            .unwrap_or_else(|| "…".into());
                        ui.label(
                            kit::mono(format!(
                                "{pct} · {:02.0}:{:02.0} ({:.1} s)",
                                (t / 60.0).floor(),
                                t % 60.0,
                                status.stage_seconds
                            ))
                            .size(12.5),
                        );
                    }
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if sweep_active && kit::danger(ui, "Cancel sweep").clicked() {
                            self.cancel_sweep();
                        }
                        if ui
                            .selectable_label(
                                show_runs,
                                if show_runs {
                                    "Runs so far ▾"
                                } else {
                                    "Runs so far ▸"
                                },
                            )
                            .clicked()
                        {
                            show_runs = !show_runs;
                        }
                        if ui
                            .selectable_label(
                                show_log,
                                if show_log {
                                    "Solver log ▾"
                                } else {
                                    "Solver log ▸"
                                },
                            )
                            .clicked()
                        {
                            show_log = !show_log;
                        }
                    });
                });

                if show_log {
                    ui.add_space(4.0);
                    ui.separator();
                    egui::ScrollArea::vertical()
                        .id_salt(("wf_strip_log", &w.id))
                        .max_height(150.0)
                        .stick_to_bottom(true)
                        .show(ui, |ui| {
                            if !log.is_empty() {
                                for l in log.iter().rev().take(80).rev() {
                                    ui.label(kit::mono(l.as_str()).size(12.0));
                                }
                            } else if let Some((_, _, _, _, pts)) = &sweep_snap {
                                for (i, p) in pts.iter().enumerate() {
                                    ui.horizontal(|ui| {
                                        kit::status(ui, p.glyph(), p.word());
                                        ui.label(
                                            kit::mono(format!(
                                                "#{}  {}  {}",
                                                i + 1,
                                                fmt::si(p.value, "m"),
                                                p.stage
                                            ))
                                            .size(12.0),
                                        );
                                    });
                                }
                            } else {
                                ui.label(
                                    kit::muted(
                                        ui,
                                        "The first log line appears when a stage completes.",
                                    )
                                    .size(12.5),
                                );
                            }
                        });
                }

                if show_runs {
                    ui.add_space(4.0);
                    ui.separator();
                    let ok_runs: Vec<RunRecord> = w
                        .runs
                        .iter()
                        .filter(|r| r.status == RunStatus::Ok)
                        .cloned()
                        .collect();
                    if ok_runs.is_empty() {
                        ui.label(
                            kit::muted(
                                ui,
                                "No completed runs yet. Results appear as each run finishes.",
                            )
                            .size(12.5),
                        );
                    } else if ok_runs.len() == 1 {
                        let r = &ok_runs[0];
                        let units = self.wf_display_units();
                        kit::plain_card(ui, |ui| {
                            ui.horizontal_wrapped(|ui| {
                                ui.label(
                                    RichText::new(format!(
                                        "Run {}",
                                        r.id.split('_').next().unwrap_or(&r.id)
                                    ))
                                    .strong(),
                                );
                                ui.label(kit::muted(
                                    ui,
                                    format!("v{} · {}", r.version, fmt::seconds(r.sec)),
                                ));
                                for (k, v) in r.params.iter().take(4) {
                                    ui.label(
                                        kit::mono(format!(
                                            "{}={}",
                                            fmt::key_label(k),
                                            fmt::param_value_with(k, *v, units)
                                        ))
                                        .size(12.0),
                                    );
                                }
                                for (k, v) in r
                                    .metrics
                                    .iter()
                                    .filter(|(k, _)| {
                                        !matches!(k.as_str(), "dofs" | "n_solutions" | "seconds")
                                    })
                                    .take(4)
                                {
                                    ui.label(
                                        kit::mono(format!(
                                            "{}={}",
                                            fmt::key_label(k),
                                            fmt::metric_value_with(k, *v, units)
                                        ))
                                        .size(12.0),
                                    );
                                }
                            });
                        });
                    } else {
                        let mut keys_y: Vec<String> = vec![];
                        let mode_keys = mode_neff_keys(&ok_runs);
                        if mode_keys.len() >= 2 {
                            keys_y.push(ALL_MODES_Y.into());
                        }
                        let mut mk: Vec<String> = ok_runs
                            .iter()
                            .flat_map(|r| r.metrics.keys().cloned())
                            .collect();
                        mk.sort();
                        mk.dedup();
                        keys_y.extend(mk);
                        let (_, yk) = Self::axes(w);
                        ui.horizontal(|ui| {
                            ui.label(RichText::new("Runs so far").strong());
                            combo(ui, "Metric", &mut w.plot_y, &yk, &keys_y);
                        });
                        self.runs_plot(ui, w, 170.0, acts, locked);
                    }
                }
            });

        ctx.data_mut(|d| {
            d.insert_temp(log_drawer_id, show_log);
            d.insert_temp(runs_drawer_id, show_runs);
        });
        ctx.request_repaint_after(std::time::Duration::from_millis(250));
    }

    // ------------------------------------------------------------------------------------------------------ the model

    /// The model page (ADR 124): the tabs of what is edited and read on the left (Geometry, Materials, Conditions, Study, Results), the viewport always on the right.
    fn wf_model(&mut self, ui: &mut egui::Ui, w: &mut OpenWf, acts: &mut Vec<Act>, locked: bool) {
        if let Some(err) = w.load_error.clone() {
            let ctx = ui.ctx().clone();
            let path = w
                .dir
                .as_ref()
                .map(|d| d.spec_path(&w.exp).display().to_string());
            let has_dir = w.dir.is_some();
            egui::CentralPanel::default()
                .frame(
                    egui::Frame::new()
                        .fill(theme::page(&ctx))
                        .inner_margin(egui::Margin::same(24)),
                )
                .show(ui, |ui| {
                    kit::card(ui, theme::card(&ctx), theme::danger(&ctx), 18, |ui| {
                        ui.set_max_width(680.0);
                        ui.label(
                            RichText::new("Could not open this workflow")
                                .strong()
                                .size(18.0)
                                .color(theme::danger(&ctx)),
                        );
                        ui.add_space(6.0);
                        ui.label(err);
                        if let Some(p) = path {
                            ui.add_space(4.0);
                            ui.label(kit::mono(p).color(theme::muted(&ctx)).size(12.5));
                        }
                        ui.add_space(12.0);
                        ui.horizontal_wrapped(|ui| {
                            if kit::primary(ui, "Retry load").clicked() {
                                acts.push(Act::LoadExp(w.exp.clone()));
                            }
                            if ui
                                .add_enabled(has_dir, egui::Button::new("Versions…"))
                                .clicked()
                            {
                                self.shell.sheet = Sheet::Versions;
                                self.shell.version_sel = None;
                            }
                            if ui
                                .add_enabled(has_dir, egui::Button::new("Open folder"))
                                .clicked()
                            {
                                acts.push(Act::OpenFolder);
                            }
                            if kit::ghost(ui, "Close tab").clicked() {
                                acts.push(Act::Close);
                            }
                        });
                    });
                });
            return;
        }
        let readiness = crate::calm::evaluate_readiness(self, w);
        let guardrails = crate::calm::detect_guardrails(self, w);
        self.wf_rail(ui, w, acts, &readiness, &guardrails);
        let anchor = self.wf_inspector(ui, w, acts, locked, &readiness, &guardrails);
        let post_drawer_avail = ui.available_width();
        let wid = w.id.clone();
        let bay_kind = self.active_picker().open.clone();
        let can_show_bay = !locked
            || matches!(
                bay_kind,
                Some(
                    crate::picker::PickerKind::Overview
                        | crate::picker::PickerKind::Guardrails
                        | crate::picker::PickerKind::RunCompare
                )
            );
        if can_show_bay {
            crate::picker::render_docked_panel_with_ctx(
                self,
                ui,
                Some(&wid),
                w.sub == Sub::Main,
                post_drawer_avail,
                Some(crate::picker::BayWfCtx {
                    w,
                    acts,
                    locked,
                    readiness: &readiness,
                    guardrails: &guardrails,
                }),
            );
        }
        // Render ScriptDock after Rail, Inspector, and StageBay so visual and keyboard Tab order align.
        if self.nys.open {
            self.script_dock(ui);
        }
        let strip = if self.job_kind == Some(JobKind::Mesh) {
            "Meshing…".to_string()
        } else if let Some(err) = self.doc.mesh_error.as_deref().or_else(|| {
            (self.tab == Tab::Geometry
                && (self.geometry_dirty || self.geom_edit != self.engine.project().geometry))
                .then(|| self.geom_ui.error())
                .flatten()
        }) {
            format!("Mesh · error: {err}")
        } else {
            match &self.doc.mesh {
                Some(m) => {
                    format!(
                        "Mesh · {}D · {} points · {} cells · {} boundary facets",
                        m.dim,
                        m.n_points(),
                        m.n_cells(),
                        m.n_facets()
                    )
                }
                None => "Mesh · not built yet".into(),
            }
        };
        self.wf_viewport(
            ui,
            w,
            acts,
            &strip,
            &readiness,
            &guardrails,
            anchor,
            locked,
            post_drawer_avail,
        );
    }

    /// 64 px 5-stage navigation rail (`Overview · Geom · Physics · Study · Results`) + Guardrails & Light/Dark Editorial toggle.
    fn wf_rail(
        &mut self,
        ui: &mut egui::Ui,
        w: &mut OpenWf,
        acts: &mut Vec<Act>,
        readiness: &crate::calm::ModelReadiness,
        guardrails: &[crate::calm::Guardrail],
    ) {
        use crate::calm::GuardrailSeverity;
        use crate::commands::*;
        use crate::icons::{paint_icon, Icon};
        use crate::picker::PickerKind;

        #[derive(Clone, Copy)]
        enum RailBadge {
            ReadyCheck,
            Warn,
            Block,
        }

        let ctx = ui.ctx().clone();
        let open_bay = self.active_picker().open.clone();
        let is_dark = theme::is_dark(&ctx);
        let rule_err_count = self.rule_errors.len();
        egui::Panel::left(("wf_rail", &w.id))
            .default_size(64.0)
            .size_range(64.0..=64.0)
            .resizable(false)
            .frame(
                egui::Frame::new()
                    .fill(theme::page(&ctx))
                    .inner_margin(egui::Margin::symmetric(5, 10))
                    .stroke(egui::Stroke::new(1.0, theme::line(&ctx))),
            )
            .show(ui, |ui| {
                let rail_btn = |ui: &mut egui::Ui,
                                cmd: &'static CommandSpec,
                                icon_override: Option<Icon>,
                                label_override: Option<&str>,
                                active: bool,
                                badge: Option<RailBadge>,
                                status_note: Option<&str>|
                 -> egui::Response {
                    let (rect, resp) =
                        ui.allocate_exact_size(egui::vec2(54.0, 44.0), Sense::click());
                    let bg = if active {
                        theme::rail_active_bg(&ctx)
                    } else if resp.hovered() {
                        theme::raised(&ctx)
                    } else {
                        Color32::TRANSPARENT
                    };
                    let fg = if active {
                        theme::accent(&ctx)
                    } else {
                        theme::muted(&ctx)
                    };
                    ui.painter().rect_filled(rect, 10.0, bg);
                    if active {
                        ui.painter().rect_filled(
                            egui::Rect::from_min_max(
                                egui::pos2(rect.left(), rect.top() + 8.0),
                                egui::pos2(rect.left() + 3.0, rect.bottom() - 8.0),
                            ),
                            2.0,
                            theme::accent(&ctx),
                        );
                    }
                    paint_icon(
                        ui,
                        rect.center_top() + egui::vec2(0.0, 14.0),
                        16.0,
                        icon_override.unwrap_or(cmd.icon),
                        fg,
                    );
                    let lbl = label_override.unwrap_or(cmd.label);
                    ui.painter().text(
                        rect.center_bottom() - egui::vec2(0.0, 4.0),
                        egui::Align2::CENTER_BOTTOM,
                        lbl,
                        egui::FontId::proportional(11.5),
                        if active { theme::text(&ctx) } else { fg },
                    );
                    if let Some(b) = badge {
                        let bc = rect.right_top() + egui::vec2(-8.0, 8.0);
                        match b {
                            RailBadge::ReadyCheck => {
                                let col = theme::success(&ctx);
                                ui.painter().circle_filled(bc, 5.0, col);
                                paint_icon(ui, bc, 6.5, Icon::Check, theme::on_accent(&ctx));
                            }
                            RailBadge::Warn => {
                                let col = theme::activity_text(&ctx);
                                let tri = vec![
                                    bc + egui::vec2(0.0, -4.5),
                                    bc + egui::vec2(4.5, 3.5),
                                    bc + egui::vec2(-4.5, 3.5),
                                ];
                                ui.painter().add(egui::Shape::convex_polygon(
                                    tri,
                                    col,
                                    egui::Stroke::NONE,
                                ));
                            }
                            RailBadge::Block => {
                                let col = theme::danger(&ctx);
                                let tri = vec![
                                    bc + egui::vec2(0.0, -4.5),
                                    bc + egui::vec2(4.5, 3.5),
                                    bc + egui::vec2(-4.5, 3.5),
                                ];
                                ui.painter().add(egui::Shape::convex_polygon(
                                    tri,
                                    col,
                                    egui::Stroke::NONE,
                                ));
                            }
                        }
                    }
                    if resp.has_focus() {
                        crate::kit::paint_dual_focus_ring(ui, rect, 10.0);
                    }
                    resp.widget_info(|| {
                        egui::WidgetInfo::selected(
                            egui::Role::Tab,
                            true,
                            active,
                            format!("{} ({})", cmd.accessible_name, cmd.shortcut),
                        )
                    });
                    record_rect(&ctx, cmd.id, "rail", rect, status_note);
                    register_callout(ui, cmd, &resp, None);
                    resp.on_hover_cursor(egui::CursorIcon::PointingHand)
                };

                let ov_note = format!("{}% ready", readiness.percent);
                let ready_badge = if readiness.percent >= 85 {
                    RailBadge::ReadyCheck
                } else {
                    RailBadge::Warn
                };
                let ov_resp = rail_btn(
                    ui,
                    &CMD_RAIL_OVERVIEW,
                    None,
                    None,
                    open_bay == Some(PickerKind::Overview),
                    Some(ready_badge),
                    Some(&ov_note),
                );
                record_landmark_focus(&ctx, Landmark::Rail, ov_resp.id);
                if ov_resp.clicked() {
                    self.open_picker(&ctx, PickerKind::Overview);
                    w.overview_open = self.active_picker().open == Some(PickerKind::Overview);
                }
                ui.add_space(4.0);

                let on_geom = w.sub == Sub::Main && matches!(w.tab, Tab::Geometry | Tab::Materials);
                if rail_btn(ui, &CMD_RAIL_GEOM, None, None, on_geom, None, None).clicked() {
                    if on_geom && w.drawer_open && !w.drawer_tucked {
                        w.drawer_tucked = true;
                    } else {
                        w.drawer_open = true;
                        w.drawer_tucked = false;
                        w.sub = Sub::Main;
                        if !matches!(w.tab, Tab::Geometry | Tab::Materials) {
                            acts.push(Act::Tab(Tab::Geometry));
                        }
                    }
                }
                ui.add_space(4.0);

                let on_phys = w.sub == Sub::Main && w.tab == Tab::Physics;
                let phys_badge = (rule_err_count > 0).then_some(RailBadge::Block);
                let phys_note = (rule_err_count > 0).then(|| format!("{rule_err_count} err"));
                if rail_btn(
                    ui,
                    &CMD_RAIL_PHYSICS,
                    None,
                    None,
                    on_phys,
                    phys_badge,
                    phys_note.as_deref(),
                )
                .clicked()
                {
                    if on_phys && w.drawer_open && !w.drawer_tucked {
                        w.drawer_tucked = true;
                    } else {
                        acts.push(Act::Tab(Tab::Physics));
                    }
                }
                ui.add_space(4.0);

                let on_study = w.sub == Sub::Main && w.tab == Tab::Study;
                if rail_btn(ui, &CMD_RAIL_STUDY, None, None, on_study, None, None).clicked() {
                    if on_study && w.drawer_open && !w.drawer_tucked {
                        w.drawer_tucked = true;
                    } else {
                        acts.push(Act::Tab(Tab::Study));
                    }
                }
                ui.add_space(4.0);

                let on_res = w.tab == Tab::Results || w.sub != Sub::Main;
                if rail_btn(ui, &CMD_RAIL_RESULTS, None, None, on_res, None, None).clicked() {
                    if on_res && w.drawer_open && !w.drawer_tucked {
                        w.drawer_tucked = true;
                    } else {
                        acts.push(Act::Tab(Tab::Results));
                    }
                }

                ui.with_layout(egui::Layout::bottom_up(egui::Align::Center), |ui| {
                    let t_lbl = if is_dark { "Light" } else { "Dark" };
                    let t_icon = if is_dark {
                        Icon::ThemeLight
                    } else {
                        Icon::ThemeDark
                    };
                    if rail_btn(
                        ui,
                        &CMD_RAIL_THEME,
                        Some(t_icon),
                        Some(t_lbl),
                        false,
                        None,
                        Some(t_lbl),
                    )
                    .clicked()
                    {
                        self.toggle_theme_mode(&ctx);
                    }
                    ui.add_space(4.0);
                    let has_block = guardrails
                        .iter()
                        .any(|g| g.severity == GuardrailSeverity::Blocking);
                    let g_badge = if has_block {
                        Some(RailBadge::Block)
                    } else if !guardrails.is_empty() {
                        Some(RailBadge::Warn)
                    } else {
                        None
                    };
                    let g_on = open_bay == Some(PickerKind::Guardrails);
                    let g_lbl = if guardrails.is_empty() {
                        "Guards".into()
                    } else {
                        format!("{} warn", guardrails.len())
                    };
                    let g_note = (!guardrails.is_empty()).then_some(g_lbl.as_str());
                    if rail_btn(
                        ui,
                        &CMD_RAIL_GUARDS,
                        None,
                        Some(&g_lbl),
                        g_on,
                        g_badge,
                        g_note,
                    )
                    .clicked()
                    {
                        self.open_picker(&ctx, PickerKind::Guardrails);
                    }
                });
            });
    }

    /// 2B Hideable Primary Drawer: either tucked to a 34 px vertical edge tab (leaving Stage Bay visible),
    /// or open as a resizable drawer with a context header and domain-shaded sections (or slide-over cartridge below 1100 px).
    fn wf_inspector(
        &mut self,
        ui: &mut egui::Ui,
        w: &mut OpenWf,
        acts: &mut Vec<Act>,
        locked: bool,
        readiness: &crate::calm::ModelReadiness,
        guardrails: &[crate::calm::Guardrail],
    ) -> (f32, f32) {
        let ctx = ui.ctx().clone();
        if w.drawer_tucked || !w.drawer_open {
            let tuck_resp = egui::Panel::left(("wf_inspector_tuck", &w.id))
                .default_size(34.0)
                .size_range(34.0..=34.0)
                .resizable(false)
                .frame(
                    egui::Frame::new()
                        .fill(theme::card(&ctx))
                        .inner_margin(egui::Margin::symmetric(3, 10))
                        .stroke(egui::Stroke::new(1.0, theme::line(&ctx))),
                )
                .show(ui, |ui| {
                    ui.vertical_centered(|ui| {
                        let exp = kit::action_button(
                            ui,
                            &crate::commands::CMD_EXPAND,
                            kit::ActionOpts {
                                show_label: false,
                                group: "inspector",
                                ..Default::default()
                            },
                        );
                        crate::commands::record_landmark_focus(
                            &ctx,
                            crate::commands::Landmark::Inspector,
                            exp.response.id,
                        );
                        if exp.activated {
                            w.drawer_open = true;
                            w.drawer_tucked = false;
                        }
                        ui.add_space(12.0);
                        let stage_lbl = match w.tab {
                            Tab::Geometry => "Geometry",
                            Tab::Materials => "Materials",
                            Tab::Physics => "Conditions",
                            Tab::Study => "Study",
                            Tab::Results | Tab::Analysis => "Results",
                        };
                        let avail_h = ui.available_height().max(90.0);
                        let (vrect, vresp) = ui.allocate_exact_size(
                            egui::vec2(28.0, avail_h.min(180.0)),
                            Sense::click(),
                        );
                        let galley = ui.painter().layout_no_wrap(
                            stage_lbl.into(),
                            egui::FontId::proportional(12.5),
                            theme::muted(&ctx),
                        );
                        let ts = egui::epaint::TextShape::new(
                            vrect.center() - galley.size() * 0.5,
                            galley,
                            theme::muted(&ctx),
                        )
                        .with_angle_and_anchor(
                            -std::f32::consts::FRAC_PI_2,
                            egui::Align2::CENTER_CENTER,
                        );
                        ui.painter().add(ts);
                        if vresp
                            .on_hover_cursor(egui::CursorIcon::PointingHand)
                            .on_hover_text(format!("Expand {stage_lbl} drawer"))
                            .clicked()
                        {
                            w.drawer_open = true;
                            w.drawer_tucked = false;
                        }
                    });
                });
            let r = tuck_resp.response.rect;
            return (r.right(), r.top());
        }

        let zoom = ctx.zoom_factor();
        let avail = ui.available_width();
        let max_panel = (avail * 0.62).max(460.0);
        let default_w = (400.0 * zoom.clamp(1.0, 1.35)).min(max_panel);
        let initial_w = self
            .inspector_width_saved()
            .map(|v| v.clamp(340.0, max_panel))
            .unwrap_or(default_w);
        let gen_id = ctx.data(|d| {
            d.get_temp::<u64>(egui::Id::unique("wf_inspector_gen"))
                .unwrap_or(0)
        });
        let panel_id = egui::Id::unique(("wf_inspector", gen_id));
        let unassigned_mats = self.unassigned_material_count();
        let wid = w.id.clone();
        let active_bay = self.active_picker().open.clone();
        let slide_over = w.sub == Sub::Main
            && crate::picker::should_slide_over(ctx.content_rect().width())
            && active_bay.is_some()
            && (!locked
                || matches!(
                    active_bay,
                    Some(
                        crate::picker::PickerKind::Overview
                            | crate::picker::PickerKind::Guardrails
                            | crate::picker::PickerKind::RunCompare
                    )
                ));
        let stage_lbl = match w.tab {
            Tab::Geometry => "Geometry",
            Tab::Materials => "Materials",
            Tab::Physics => "Conditions",
            Tab::Study => "Study",
            Tab::Results | Tab::Analysis => "Results",
        };

        let resp = egui::Panel::left(panel_id)
            .default_size(initial_w)
            .size_range(340.0..=max_panel)
            .resizable(true)
            .frame(
                egui::Frame::new()
                    .fill(theme::card(&ctx))
                    .inner_margin(egui::Margin::same(12))
                    .stroke(egui::Stroke::new(1.0, theme::line(&ctx))),
            )
            .show(ui, |ui| {
                if slide_over {
                    crate::picker::render_slide_over_in_inspector(
                        self,
                        ui,
                        &wid,
                        stage_lbl,
                        Some(crate::picker::BayWfCtx {
                            w,
                            acts,
                            locked,
                            readiness,
                            guardrails,
                        }),
                    );
                    return;
                }

                // Contextual drawer header + Stage Bay triggers + vector tuck button (visual L->R order)
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = 6.0;
                    if matches!(w.tab, Tab::Geometry | Tab::Materials) {
                        if kit::sub_toggle(ui, w.tab == Tab::Geometry, "Geometry").clicked() {
                            acts.push(Act::Tab(Tab::Geometry));
                        }
                        if kit::sub_toggle(ui, w.tab == Tab::Materials, "Materials").clicked() {
                            acts.push(Act::Tab(Tab::Materials));
                        }
                        if unassigned_mats > 0 {
                            kit::badge(
                                ui,
                                theme::warm(&ctx),
                                theme::activity_text(&ctx),
                                format!("{unassigned_mats} unset"),
                            );
                        }
                    } else if w.tab == Tab::Physics {
                        ui.label(RichText::new("Conditions & Coupling").strong().size(14.5));
                    } else if w.tab == Tab::Study {
                        ui.label(RichText::new("Study").strong().size(14.5));
                        let sw_on = active_bay == Some(crate::picker::PickerKind::Sweep);
                        if kit::action_button(
                            ui,
                            &crate::commands::CMD_STAGE_SWEEP,
                            kit::ActionOpts {
                                show_label: true,
                                selected: sw_on,
                                disabled_reason: locked.then_some("Solver busy"),
                                group: "inspector",
                                ..Default::default()
                            },
                        )
                        .activated
                        {
                            self.open_picker(&ctx, crate::picker::PickerKind::Sweep);
                        }
                        let gci_on = active_bay == Some(crate::picker::PickerKind::Convergence);
                        if kit::action_button(
                            ui,
                            &crate::commands::CMD_STAGE_GCI,
                            kit::ActionOpts {
                                show_label: true,
                                selected: gci_on,
                                disabled_reason: locked.then_some("Solver busy"),
                                group: "inspector",
                                ..Default::default()
                            },
                        )
                        .activated
                        {
                            self.open_picker(&ctx, crate::picker::PickerKind::Convergence);
                        }
                    } else {
                        ui.label(RichText::new("Results").strong().size(14.5));
                        let cmp_on = active_bay == Some(crate::picker::PickerKind::RunCompare);
                        if kit::action_button(
                            ui,
                            &crate::commands::CMD_STAGE_COMPARE,
                            kit::ActionOpts {
                                show_label: true,
                                selected: cmp_on,
                                group: "inspector",
                                ..Default::default()
                            },
                        )
                        .activated
                        {
                            self.open_picker(&ctx, crate::picker::PickerKind::RunCompare);
                        }
                    }

                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        let tuck = kit::action_button(
                            ui,
                            &crate::commands::CMD_TUCK,
                            kit::ActionOpts {
                                show_label: false,
                                group: "inspector",
                                ..Default::default()
                            },
                        );
                        crate::commands::record_landmark_focus(
                            &ctx,
                            crate::commands::Landmark::Inspector,
                            tuck.response.id,
                        );
                        if tuck.activated {
                            w.drawer_tucked = true;
                        }
                        if !guardrails.is_empty() {
                            let g_on = active_bay == Some(crate::picker::PickerKind::Guardrails);
                            if kit::sub_toggle(ui, g_on, format!("{}!", guardrails.len()))
                                .on_hover_text("Inspect physics & mesh guardrails in Stage Bay")
                                .clicked()
                            {
                                self.open_picker(&ctx, crate::picker::PickerKind::Guardrails);
                            }
                        }
                    });
                });
                ui.add_space(6.0);
                ui.separator();
                egui::ScrollArea::vertical()
                    .id_salt(("wf_inspector_scroll", &w.id, w.tab.name()))
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        self.tab = w.tab;
                        match w.tab {
                            Tab::Study => {
                                ui.add_enabled_ui(!locked, |ui| {
                                    self.inspector_tab(ui, Tab::Study);
                                    ui.add_space(8.0);
                                    let head = if w.sweep.shown {
                                        "Hide inline Sweep"
                                    } else {
                                        "Inline Sweep"
                                    };
                                    if kit::sub_toggle(ui, w.sweep.shown, head)
                                        .on_hover_text("Expand inline Sweep form (Alt+6)")
                                        .clicked()
                                    {
                                        w.sweep.shown = !w.sweep.shown;
                                    }
                                    if w.sweep.shown {
                                        self.sweep_section(ui, w, acts);
                                    }
                                });
                            }
                            Tab::Results => {
                                crate::spans::span("inspector_tab", || {
                                    self.inspector_tab(ui, Tab::Results)
                                });
                                if self.has_analysis() {
                                    ui.separator();
                                    self.inspector_tab(ui, Tab::Analysis);
                                }
                                if self.current.is_some() {
                                    ui.add_space(6.0);
                                    if kit::ghost(ui, "Export the field as CSV").clicked() {
                                        self.export_csv();
                                    }
                                }
                            }
                            t => {
                                ui.add_enabled_ui(!locked, |ui| {
                                    self.inspector_tab(ui, t);
                                });
                            }
                        }
                    });
            });
        let rect = resp.response.rect;
        let grip = egui::Rect::from_min_max(
            egui::pos2(rect.right() - 8.0, rect.top()),
            rect.right_bottom(),
        );
        let grip_resp = ui.interact(
            grip,
            egui::Id::unique("wf_inspector_grip"),
            egui::Sense::click(),
        );
        let pill_color = if grip_resp.hovered() {
            theme::accent(&ctx)
        } else {
            theme::edge(&ctx)
        };
        let pill = egui::Rect::from_center_size(
            egui::pos2(rect.right() - 2.0, rect.center().y),
            egui::vec2(3.0, 32.0),
        );
        ui.painter().rect_filled(pill, 2.0, pill_color);
        let pointer_down = ctx.input(|i| i.pointer.any_down());
        let resizing_key = egui::Id::unique("wf_inspector_resizing");
        if pointer_down && grip_resp.hovered() {
            ctx.data_mut(|d| d.insert_temp(resizing_key, true));
        } else if !pointer_down && ctx.data(|d| d.get_temp::<bool>(resizing_key).unwrap_or(false)) {
            ctx.data_mut(|d| d.insert_temp(resizing_key, false));
            self.save_inspector_width(Some(rect.width()));
        }
        if grip_resp
            .on_hover_text("Drag edge to resize · double-click to reset width")
            .double_clicked()
        {
            self.save_inspector_width(None);
            ctx.data_mut(|d| {
                d.insert_temp(egui::Id::unique("wf_inspector_gen"), gen_id + 1);
                d.insert_temp(resizing_key, false);
            });
        }
        (rect.right(), rect.top())
    }

    /// Full-bleed instrument stage with Split Dispersion/Results card, floating Display Layers HUD, Overview & SubCard.
    #[allow(clippy::too_many_arguments)]
    fn wf_viewport(
        &mut self,
        ui: &mut egui::Ui,
        w: &mut OpenWf,
        acts: &mut Vec<Act>,
        strip: &str,
        readiness: &crate::calm::ModelReadiness,
        guardrails: &[crate::calm::Guardrail],
        anchor: (f32, f32),
        locked: bool,
        post_drawer_avail: f32,
    ) {
        let ctx = ui.ctx().clone();
        let status = match self.current.filter(|_| self.show_results) {
            Some(i) => format!("{strip}  ·  result: {}", self.results[i].name),
            None => strip.to_string(),
        };
        let scrub = self.active_picker().live_scrub.clone();
        egui::Panel::bottom("wf_strip")
            .frame(egui::Frame::new().fill(theme::page(&ctx)).inner_margin(egui::Margin::symmetric(14, 4)).stroke(egui::Stroke::new(1.0, theme::line(&ctx))))
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    if let Some(ref s) = scrub {
                        ui.label(
                            RichText::new(s)
                                .size(12.0)
                                .color(theme::accent(&ctx))
                                .strong(),
                        );
                        ui.label(kit::muted(ui, "·").size(12.0));
                    }
                    ui.add(egui::Label::new(kit::muted(ui, status).size(12.0)).truncate())
                        .on_hover_text("Compute solves on exactly this mesh; it is rebuilt from the recipe, never stored.");
                });
            });
        let room = ui.available_height();
        if self.bottom_open
            && self.show_results
            && !w.split_results
            && room > 380.0
            && self.has_bottom_results_plot()
        {
            egui::Panel::bottom("wf_modes")
                .default_size(170.0)
                .size_range(90.0..=(room * 0.38))
                .resizable(true)
                .frame(
                    egui::Frame::new()
                        .fill(theme::page(&ctx))
                        .inner_margin(egui::Margin::symmetric(14, 8))
                        .stroke(egui::Stroke::new(1.0, theme::line(&ctx))),
                )
                .show(ui, |ui| self.results_panel(ui));
        }

        egui::CentralPanel::default()
            .frame(
                egui::Frame::new()
                    .fill(theme::page(&ctx))
                    .inner_margin(egui::Margin::same(8)),
            )
            .show(ui, |ui| {
                let stage_rect = ui.available_rect_before_wrap();
                let show_split = w.split_results
                    && (!w.runs.is_empty() || self.show_results)
                    && stage_rect.width() >= 580.0;
                let canvas_rect = if show_split {
                    let left_w = (stage_rect.width() * 0.56).max(300.0);
                    let right_w = (stage_rect.width() - left_w - 8.0).max(240.0);
                    let avail_h = stage_rect.height().max(220.0);
                    let mut left_canvas_rect = stage_rect;
                    ui.horizontal_top(|ui| {
                        ui.spacing_mut().item_spacing.x = 8.0;
                        ui.allocate_ui_with_layout(
                            egui::vec2(left_w, avail_h),
                            egui::Layout::top_down(egui::Align::Min),
                            |ui| {
                                let canvas = egui::Frame::new()
                                    .corner_radius(12)
                                    .stroke(egui::Stroke::new(1.0, theme::line(&ctx)))
                                    .show(ui, |ui| {
                                        crate::spans::span("viewport_ui", || self.viewport_ui(ui));
                                    });
                                left_canvas_rect = canvas.response.rect;
                            },
                        );
                        ui.allocate_ui_with_layout(
                            egui::vec2(right_w, avail_h),
                            egui::Layout::top_down(egui::Align::Min),
                            |ui| {
                                self.wf_split_results_card(ui, w, acts, avail_h);
                            },
                        );
                    });
                    left_canvas_rect
                } else {
                    let canvas = egui::Frame::new()
                        .corner_radius(12)
                        .stroke(egui::Stroke::new(1.0, theme::line(&ctx)))
                        .show(ui, |ui| {
                            crate::spans::span("viewport_ui", || self.viewport_ui(ui));
                        });
                    canvas.response.rect
                };
                if let Some(tab) = self.vp_jump_tab.take() {
                    w.tab = tab;
                    w.sub = Sub::Main;
                    w.drawer_open = true;
                    w.drawer_tucked = false;
                    self.tab = tab;
                }

                crate::calm::render_viewport_hud(self, ui, canvas_rect, w, acts);
                let bay_kind = self.active_picker().open.clone();
                if !locked
                    || matches!(
                        bay_kind,
                        Some(
                            crate::picker::PickerKind::Overview
                                | crate::picker::PickerKind::Guardrails
                                | crate::picker::PickerKind::RunCompare
                        )
                    )
                {
                    let wid = w.id.clone();
                    crate::picker::render_floating_area_with_ctx(
                        self,
                        &ctx,
                        Some(&wid),
                        egui::pos2(anchor.0, anchor.1),
                        w.sub == Sub::Main,
                        post_drawer_avail,
                        Some(crate::picker::BayWfCtx {
                            w,
                            acts,
                            locked,
                            readiness,
                            guardrails,
                        }),
                    );
                }
            });
    }

    fn wf_split_results_card(
        &mut self,
        ui: &mut egui::Ui,
        w: &mut OpenWf,
        acts: &mut Vec<Act>,
        avail_h: f32,
    ) {
        let units = self.wf_display_units();
        kit::shaded_section(
            ui,
            theme::SectionTone::Materials,
            "Results & Dispersion",
            None,
            |ui| {
                self.preview_banner(ui);
                let (xk, yk, pts) = Self::series(w, false, &Filter::default());
                let mode_keys = mode_neff_keys(&w.runs);
                ui.horizontal_wrapped(|ui| {
                    if pts.len() >= 2 {
                        let mut keys_x: Vec<String> = vec!["run".into()];
                        let mut keys_y: Vec<String> = vec![];
                        if mode_keys.len() >= 2 {
                            keys_y.push(ALL_MODES_Y.into());
                        }
                        let mut raw_y: Vec<String> = vec![];
                        for r in &w.runs {
                            keys_x.extend(r.params.keys().cloned());
                            raw_y.extend(r.metrics.keys().cloned());
                        }
                        keys_x.sort();
                        keys_x.dedup();
                        raw_y.sort();
                        raw_y.dedup();
                        keys_y.extend(raw_y);
                        combo(ui, "X", &mut w.plot_x, &xk, &keys_x);
                        combo(ui, "Y", &mut w.plot_y, &yk, &keys_y);
                    }
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui
                            .small_button("×")
                            .on_hover_text("Close split view")
                            .clicked()
                        {
                            w.split_results = false;
                        }
                        if !w.runs.is_empty() && ui.small_button("Runs ↗").clicked() {
                            acts.push(Act::Sub(Sub::Runs));
                        }
                    });
                });
                ui.add_space(6.0);
                let flat = pts
                    .windows(2)
                    .all(|p| (p[0].2 - p[1].2).abs() <= 1e-12 * p[0].2.abs().max(1e-300))
                    && xk == "run"
                    && yk != ALL_MODES_Y;
                if pts.len() >= 2 && !flat {
                    let plot_h = (avail_h - 190.0).clamp(180.0, 340.0);
                    let locked = self.busy.is_some();
                    self.runs_plot(ui, w, plot_h, acts, locked);
                } else if let Some(cur) = self.current {
                    let scalars: Vec<(String, String)> = self.results[cur]
                        .result
                        .scalars
                        .iter()
                        .take(8)
                        .filter_map(|(k, v)| match v {
                            nyx_engine::facade::physics::Scalar::Num(x) => {
                                Some((k.clone(), fmt::si(*x, "")))
                            }
                            nyx_engine::facade::physics::Scalar::Text(_) => None,
                        })
                        .collect();
                    for (k, val) in scalars {
                        kit::kv_row(ui, &k, &val);
                    }
                    ui.add_space(6.0);
                    ui.label(kit::muted(ui, "Sweep a parameter or run a second Compute point to plot dispersion trends here.").size(12.0));
                } else if let Some(last) = w.runs.iter().rev().find(|r| r.status == RunStatus::Ok) {
                    for (k, v) in last.metrics.iter().take(6) {
                        kit::kv_row(
                            ui,
                            &fmt::key_label(k),
                            &fmt::metric_value_with(k, *v, units),
                        );
                    }
                } else {
                    ui.label(kit::muted(ui, "No solve results yet.").size(12.5));
                }
                if self.current.is_some() {
                    ui.add_space(6.0);
                    self.validated_line(ui);
                }
            },
        );
    }

    // ------------------------------------------------------------------------------------------------------ analysis

    fn axes(w: &OpenWf) -> (String, String) {
        let ok: Vec<&RunRecord> = w
            .runs
            .iter()
            .filter(|r| r.status == RunStatus::Ok)
            .collect();
        let varies = |k: &str| {
            let v: Vec<f64> = ok.iter().filter_map(|r| r.params.get(k).copied()).collect();
            v.windows(2)
                .any(|p| (p[0] - p[1]).abs() > 1e-15 * p[0].abs().max(1e-300))
        };
        let mut pk: Vec<&String> = ok.iter().flat_map(|r| r.params.keys()).collect();
        pk.sort();
        pk.dedup();
        let x = if !w.plot_x.is_empty() {
            w.plot_x.clone()
        } else {
            pk.iter()
                .find(|k| varies(k))
                .map(|k| k.to_string())
                .unwrap_or_else(|| "run".into())
        };
        let mut mk: Vec<&String> = ok
            .iter()
            .flat_map(|r| r.metrics.keys())
            .filter(|k| !matches!(k.as_str(), "dofs" | "n_solutions"))
            .collect();
        mk.sort();
        mk.dedup();
        let mvaries = |k: &str| {
            let v: Vec<f64> = ok
                .iter()
                .filter_map(|r| r.metrics.get(k).copied())
                .collect();
            v.windows(2)
                .any(|p| (p[0] - p[1]).abs() > 1e-9 * p[0].abs().max(p[1].abs()).max(1e-300))
        };
        let y = if !w.plot_y.is_empty() {
            w.plot_y.clone()
        } else if mk.iter().any(|k| *k == "neff_re") {
            "neff_re".into()
        } else {
            mk.iter()
                .find(|k| k.as_str() != "seconds" && mvaries(k))
                .or(mk.first())
                .map(|k| k.to_string())
                .unwrap_or_default()
        };
        (x, y)
    }

    fn series(
        w: &OpenWf,
        only_selected: bool,
        filter: &Filter,
    ) -> (String, String, Vec<(String, f64, f64)>) {
        let (xk, yk) = Self::axes(w);
        let y_lookup = if yk == ALL_MODES_Y {
            "neff_re_1"
        } else {
            yk.as_str()
        };
        let mut pts: Vec<(String, f64, f64)> = vec![];
        for (i, r) in w.runs.iter().enumerate() {
            if r.status != RunStatus::Ok
                || !filter.matches(r)
                || (only_selected && !w.selected.contains(&r.id))
            {
                continue;
            }
            let x = if xk == "run" {
                Some(i as f64 + 1.0)
            } else {
                r.params.get(&xk).copied()
            };
            if let (Some(x), Some(y)) = (x, r.metrics.get(y_lookup).copied()) {
                pts.push((r.id.clone(), x, y));
            }
        }
        pts.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));
        (xk, yk, pts)
    }

    /// The runs plot: partitions points by `(version, physics, study, other_params_key)` so unrelated runs never connect,
    /// supports `"All modes (n_eff)"` multi-series plots, draws Sensitivity linear fit + `R²`, uses unit-safe axis scaling,
    /// places the legend cleanly outside/collapsible, and supports clicking any point (`<= 14 px`) to preview its field mode.
    fn runs_plot(
        &mut self,
        ui: &mut egui::Ui,
        w: &mut OpenWf,
        h: f32,
        acts: &mut Vec<Act>,
        locked: bool,
    ) {
        use egui_plot::MarkerShape as M;
        const SHAPES: [M; 5] = [M::Circle, M::Square, M::Diamond, M::Up, M::Cross];
        let ctx = ui.ctx().clone();
        let palette = [
            theme::accent(&ctx),
            theme::series(0),
            theme::series(1),
            theme::series(2),
            theme::series(3),
        ];
        let ring = theme::text(&ctx);
        let units = self.wf_display_units();
        let active_filter = Filter::parse(&w.filter_text).unwrap_or_default();
        let (xk, yk) = Self::axes(w);
        let is_all_modes = yk == ALL_MODES_Y;

        let mode_keys = if is_all_modes {
            mode_neff_keys(&w.runs)
        } else {
            vec![]
        };

        // Collect all x values for unit scaling
        let all_x: Vec<f64> = w
            .runs
            .iter()
            .enumerate()
            .filter(|(_, r)| r.status == RunStatus::Ok && active_filter.matches(r))
            .filter_map(|(i, r)| {
                if xk == "run" {
                    Some(i as f64 + 1.0)
                } else {
                    r.params.get(&xk).copied()
                }
            })
            .collect();
        let (x_scale, x_unit) = axis_unit_scale(&xk, &all_x, units);
        let x_lbl = axis_label(&xk, x_unit);
        let y_lbl = if is_all_modes {
            "n_eff (real)".to_string()
        } else {
            fmt::key_label(&yk)
        };

        let mut render_series: Vec<(String, Color32, M, bool, usize, Vec<PlotPointRec>)> = vec![];
        if is_all_modes && !mode_keys.is_empty() {
            let mut versions_seen: Vec<u32> = vec![];
            for (m_idx, m_key) in &mode_keys {
                let grouped = partition_plot_series(&w.runs, None, &active_filter, &xk, m_key);
                for g in grouped {
                    if !versions_seen.contains(&g.key.version) {
                        versions_seen.push(g.key.version);
                    }
                    let v_ord = versions_seen
                        .iter()
                        .position(|v| *v == g.key.version)
                        .unwrap_or(0);
                    let col = palette[(m_idx - 1) % palette.len()];
                    let lbl = if versions_seen.len() > 1 || !g.key.other_params.is_empty() {
                        format!("Mode {m_idx} · {}", g.label)
                    } else {
                        format!("Mode {m_idx}")
                    };
                    render_series.push((
                        lbl,
                        col,
                        SHAPES[v_ord % SHAPES.len()],
                        g.connect_line,
                        m_idx.saturating_sub(1),
                        g.points,
                    ));
                }
            }
        } else {
            let default_mode_idx = yk
                .strip_prefix("neff_re_")
                .and_then(|s| s.parse::<usize>().ok())
                .map_or(0, |k| k.saturating_sub(1));
            let grouped = partition_plot_series(&w.runs, None, &active_filter, &xk, &yk);
            let mut versions_seen: Vec<u32> = grouped.iter().map(|g| g.key.version).collect();
            versions_seen.sort_unstable();
            versions_seen.dedup();
            for (si, g) in grouped.into_iter().enumerate() {
                let v_ord = versions_seen
                    .iter()
                    .position(|v| *v == g.key.version)
                    .unwrap_or(0);
                let col = palette[si % palette.len()];
                render_series.push((
                    g.label,
                    col,
                    SHAPES[v_ord % SHAPES.len()],
                    g.connect_line,
                    default_mode_idx,
                    g.points,
                ));
            }
        }

        struct RunPlotCand {
            coords: [f64; 2],
            run_id: String,
            label: String,
            mode_idx: usize,
            raw_x: f64,
        }
        let mut candidates: Vec<RunPlotCand> = vec![];
        let mut all_scaled_pts: Vec<(f64, f64)> = vec![];
        let mut selected_pts: Vec<[f64; 2]> = vec![];
        let mut last_pt: Option<(egui_plot::PlotPoint, String)> = None;
        for (_, _, _, _, mode_idx, pts) in &render_series {
            for p in pts {
                let sx = p.x * x_scale;
                all_scaled_pts.push((sx, p.y));
                let short_id = p.run_id.split('_').next().unwrap_or(&p.run_id);
                let lbl = if xk == "run" {
                    format!("{short_id} (mode {})", mode_idx + 1)
                } else {
                    format!(
                        "{short_id} · {}={} (mode {})",
                        fmt::key_label(&xk),
                        fmt::param_value_with(&xk, p.x, units),
                        mode_idx + 1
                    )
                };
                candidates.push(RunPlotCand {
                    coords: [sx, p.y],
                    run_id: p.run_id.clone(),
                    label: lbl,
                    mode_idx: *mode_idx,
                    raw_x: p.x,
                });
                if w.selected.contains(&p.run_id) {
                    selected_pts.push([sx, p.y]);
                }
            }
        }
        if !is_all_modes {
            if let Some(last) = render_series
                .iter()
                .flat_map(|s| s.5.iter())
                .max_by(|a, b| a.x.partial_cmp(&b.x).unwrap_or(std::cmp::Ordering::Equal))
            {
                let short_id = last.run_id.split('_').next().unwrap_or(&last.run_id);
                last_pt = Some((
                    egui_plot::PlotPoint::new(last.x * x_scale, last.y),
                    format!("{short_id}  {}", fmt::metric_value_with(&yk, last.y, units)),
                ));
            }
        }

        let (lo_y, hi_y) = all_scaled_pts
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| {
                (a.min(p.1), b.max(p.1))
            });
        let fit = if !is_all_modes && w.function == "Sensitivity" {
            linear_fit(&all_scaled_pts)
        } else {
            None
        };

        let mut plot = egui_plot::Plot::new(("runs_plot", &w.id))
            .height(h)
            .x_axis_label(x_lbl)
            .y_axis_label(y_lbl)
            .allow_scroll(false);
        if hi_y.is_finite() && lo_y.is_finite() {
            plot = plot.include_y(hi_y + 0.18 * (hi_y - lo_y).max(hi_y.abs() * 1e-3));
        }

        let out = plot.show(ui, |p| {
            for (lbl, col, shape, connect, _, pts) in &render_series {
                let coords: Vec<[f64; 2]> = pts.iter().map(|q| [q.x * x_scale, q.y]).collect();
                if *connect && coords.len() >= 2 {
                    p.line(
                        egui_plot::Line::new(
                            lbl.clone(),
                            egui_plot::PlotPoints::from(coords.clone()),
                        )
                        .color(*col),
                    );
                }
                p.points(
                    egui_plot::Points::new(lbl.clone(), egui_plot::PlotPoints::from(coords))
                        .radius(4.5)
                        .color(*col)
                        .shape(*shape),
                );
            }
            if let Some((slope_val, intercept, r2)) = fit {
                let (min_x, max_x) = all_scaled_pts
                    .iter()
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), q| {
                        (a.min(q.0), b.max(q.0))
                    });
                if min_x.is_finite() && max_x.is_finite() && max_x > min_x {
                    let fit_line = vec![
                        [min_x, slope_val * min_x + intercept],
                        [max_x, slope_val * max_x + intercept],
                    ];
                    p.line(
                        egui_plot::Line::new(
                            format!("OLS fit (R² = {r2:.4})"),
                            egui_plot::PlotPoints::from(fit_line),
                        )
                        .color(theme::activity_text(&ctx))
                        .style(egui_plot::LineStyle::dashed_dense()),
                    );
                }
            }
            if !selected_pts.is_empty() {
                p.points(
                    egui_plot::Points::new("ticked", egui_plot::PlotPoints::from(selected_pts))
                        .radius(9.0)
                        .color(ring)
                        .filled(false)
                        .shape(M::Circle),
                );
            }
            if let Some((at, text)) = last_pt {
                p.text(
                    egui_plot::Text::new("last run", at, text)
                        .anchor(egui::Align2::RIGHT_BOTTOM)
                        .color(ring),
                );
            }
        });

        let dragged = out.response.dragged();
        let clicked_pos = (!dragged && out.response.clicked() && !locked && self.busy.is_none())
            .then(|| out.response.interact_pointer_pos())
            .flatten();
        let hovered = if dragged {
            None
        } else {
            pick_screen_point(
                out.response.hover_pos(),
                &out.transform,
                candidates.iter().map(|c| c.coords),
                14.0,
            )
        };
        if let Some((hi, screen_pos)) = hovered {
            ui.painter()
                .with_clip_rect(out.response.rect)
                .circle_stroke(screen_pos, 9.0, egui::Stroke::new(2.0, theme::accent(&ctx)));
            let c = &candidates[hi];
            let x_str = if xk == "run" {
                format!("#{}", c.raw_x as usize)
            } else {
                fmt::param_value_with(&xk, c.raw_x, units)
            };
            let tip = format!(
                "{}\nmode {} · {} · {}\nClick to preview fields",
                c.run_id.split('_').next().unwrap_or(&c.run_id),
                c.mode_idx + 1,
                x_str,
                fmt::metric_value_with(&yk, c.coords[1], units)
            );
            out.response.on_hover_text(tip);
        }
        if let Some((ci, _)) = pick_screen_point(
            clicked_pos,
            &out.transform,
            candidates.iter().map(|c| c.coords),
            14.0,
        ) {
            let c = &candidates[ci];
            acts.push(Act::PreviewRunPoint {
                label: c.label.clone(),
                run_id: Some(c.run_id.clone()),
                sweep: w.run_sweep_map.get(&c.run_id).copied(),
                mode_idx: c.mode_idx,
            });
        }
        render_preview_miss_cta(ui, w, acts, locked);

        // External collapsible legend outside the plot canvas so series names never overlap curves
        if render_series.len() > 1 || fit.is_some() {
            let leg_id = egui::Id::unique(("runs_plot_legend", &w.id));
            let mut open = ctx.data(|d| {
                d.get_temp::<bool>(leg_id)
                    .unwrap_or(render_series.len() <= 6)
            });
            ui.horizontal(|ui| {
                if ui
                    .small_button(if open {
                        format!("Legend ({}) ▾", render_series.len())
                    } else {
                        format!("Legend ({}) ▸", render_series.len())
                    })
                    .clicked()
                {
                    open = !open;
                }
                if let Some((_, _, r2)) = fit {
                    ui.label(
                        kit::mono(format!("OLS R² = {r2:.4}"))
                            .color(theme::activity_text(&ctx))
                            .size(12.0),
                    );
                }
            });
            if open {
                ui.horizontal_wrapped(|ui| {
                    ui.spacing_mut().item_spacing.x = 12.0;
                    for (lbl, col, _, _, _, _) in &render_series {
                        ui.horizontal(|ui| {
                            ui.spacing_mut().item_spacing.x = 4.0;
                            let (rect, _) =
                                ui.allocate_exact_size(egui::vec2(10.0, 10.0), Sense::hover());
                            ui.painter().circle_filled(rect.center(), 4.5, *col);
                            ui.label(kit::muted(ui, lbl.as_str()).size(12.0));
                        });
                    }
                });
            }
            ctx.data_mut(|d| d.insert_temp(leg_id, open));
        }
    }

    /// The runs of the experiment (ADR 124): promoted function chips, plot from two runs on, dynamic filter bar with `?` help & chips,
    /// physics-scoped columns & presets, and the details drawer for any focused run.
    fn wf_runs(&mut self, ui: &mut egui::Ui, w: &mut OpenWf, acts: &mut Vec<Act>) {
        let ctx = ui.ctx().clone();
        let units = self.wf_display_units();
        let filter = Filter::parse(&w.filter_text);
        let active_filter = filter.clone().unwrap_or_default();
        if self.nys.open {
            self.script_dock(ui);
        }
        egui::CentralPanel::default().frame(egui::Frame::new().fill(theme::page(&ctx)).inner_margin(egui::Margin::same(14))).show(ui, |ui| {
            ui.horizontal(|ui| {
                if kit::ghost(ui, "← Model").on_hover_text("Back to the model and its viewport").clicked() {
                    acts.push(Act::Sub(Sub::Main));
                }
                ui.label(RichText::new(format!("Runs of {}", w.exp)).strong().size(15.0));
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if w.selected.len() >= 2 && kit::ghost(ui, format!("Compare {} selected", w.selected.len())).clicked() {
                        acts.push(Act::Sub(Sub::Compare));
                    }
                });
            });
            ui.add_space(6.0);

            let (xk, yk, pts) = Self::series(w, false, &active_filter);
            let mode_keys = mode_neff_keys(&w.runs);
            let has_pol = self.has_analysis();
            let can_best = !pts.is_empty();
            let can_diff = w.selected.len() == 2;
            let scaled_x: Vec<f64> = pts.iter().map(|p| p.1).collect();
            let (x_scale, x_unit) = axis_unit_scale(&xk, &scaled_x, units);
            let scaled_pairs: Vec<(f64, f64)> = pts.iter().map(|p| (p.1 * x_scale, p.2)).collect();
            let fit = linear_fit(&scaled_pairs);

            // Promoted "Functions on these runs" chips directly above the plot (`K5`)
            ui.horizontal_wrapped(|ui| {
                ui.spacing_mut().item_spacing.x = 6.0;
                ui.label(kit::muted(ui, "Functions:").size(12.5));
                if kit::pill(ui, w.function == "Metric vs parameter", "Metric vs parameter").clicked() {
                    w.function = "Metric vs parameter".into();
                }
                let best_btn = ui
                    .add_enabled(can_best, egui::Button::selectable(w.function == "Best run", "Best run"))
                    .on_disabled_hover_text("Needs at least one ok run matching the current filter");
                if best_btn.clicked() {
                    w.function = "Best run".into();
                }
                let diff_btn = ui
                    .add_enabled(can_diff, egui::Button::selectable(w.function == "Difference of two runs", "Difference of two runs"))
                    .on_disabled_hover_text("Tick exactly two runs in the table below to compare them");
                if diff_btn.clicked() {
                    w.function = "Difference of two runs".into();
                }
                let sens_btn = ui
                    .add_enabled(fit.is_some(), egui::Button::selectable(w.function == "Sensitivity", "Sensitivity"))
                    .on_disabled_hover_text("Needs at least two ok runs with different values of the X-axis parameter");
                if sens_btn.clicked() {
                    w.function = "Sensitivity".into();
                }
                let pol_btn = ui
                    .add_enabled(has_pol, egui::Button::new("Polarisation"))
                    .on_hover_text("View mode Stokes parameters on the Poincaré sphere")
                    .on_disabled_hover_text("Needs a mode study result with polarization analysis in this session: compute a mode study first");
                if pol_btn.clicked() {
                    w.sub = Sub::Main;
                    w.tab = Tab::Results;
                    self.tab = Tab::Results;
                    self.show_results = self.current.is_some();
                }
                if ui
                    .add(egui::Button::new("Your script…"))
                    .on_hover_text("Write, check or run a .nys script on this project and result")
                    .clicked()
                {
                    acts.push(Act::Script);
                }
            });
            let fn_summary = match w.function.as_str() {
                "Best run" => pts
                    .iter()
                    .max_by(|a, b| a.2.partial_cmp(&b.2).unwrap_or(std::cmp::Ordering::Equal))
                    .map(|p| {
                        format!(
                            "Highest {}: {} at {} = {} ({})",
                            fmt::key_label(&yk),
                            p.0.split('_').next().unwrap_or(&p.0),
                            fmt::key_label(&xk),
                            fmt::param_value_with(&xk, p.1, units),
                            fmt::metric_value_with(&yk, p.2, units)
                        )
                    })
                    .unwrap_or_else(|| "No runs to rank.".into()),
                "Sensitivity" => match fit {
                    Some((slope_val, _, r2)) => {
                        let unit_str = x_unit.unwrap_or("unit");
                        format!(
                            "d({}) / d({}) ≈ {:.4e} per {}  ·  R² = {:.4} (least squares over {})",
                            fmt::key_label(&yk),
                            fmt::key_label(&xk),
                            slope_val,
                            unit_str,
                            r2,
                            fmt::plural(pts.len(), "run")
                        )
                    }
                    None => "Needs at least two ok runs with different values of the X-axis parameter.".into(),
                },
                "Difference of two runs" => {
                    if w.selected.len() == 2 {
                        "Two runs selected — click Compare 2 selected to open the difference table.".into()
                    } else {
                        "Tick two runs in the table, then open Compare selected.".into()
                    }
                }
                _ => format!("{} plotted.", fmt::plural(pts.len(), "run")),
            };
            ui.label(kit::muted(ui, fn_summary).size(12.5));
            ui.add_space(4.0);

            let flat = pts.windows(2).all(|p| (p[0].2 - p[1].2).abs() <= 1e-12 * p[0].2.abs().max(1e-300)) && xk == "run" && yk != ALL_MODES_Y;
            if pts.len() >= 2 && !flat {
                let mut keys_x: Vec<String> = vec!["run".into()];
                let mut keys_y: Vec<String> = vec![];
                if mode_keys.len() >= 2 {
                    keys_y.push(ALL_MODES_Y.into());
                }
                let mut raw_y: Vec<String> = vec![];
                for r in &w.runs {
                    keys_x.extend(r.params.keys().cloned());
                    raw_y.extend(r.metrics.keys().cloned());
                }
                keys_x.sort();
                keys_x.dedup();
                raw_y.sort();
                raw_y.dedup();
                keys_y.extend(raw_y);
                ui.horizontal(|ui| {
                    ui.label(RichText::new(format!("{} against {}", if yk.is_empty() { "metric".into() } else { fmt::key_label(&yk) }, fmt::key_label(&xk))).strong());
                    combo(ui, "x", &mut w.plot_x, &xk, &keys_x);
                    combo(ui, "y", &mut w.plot_y, &yk, &keys_y);
                });
                self.runs_plot(ui, w, 200.0, acts, self.busy.is_some());
            } else if pts.len() >= 2 {
                ui.label(kit::muted(ui, "The runs are the same so far, so there is nothing to plot: change a parameter, or sweep one (Study tab)."));
            } else if !w.runs.is_empty() {
                ui.label(kit::muted(ui, "A plot needs two runs. Each Compute adds one."));
            }
            ui.add_space(6.0);

            // Dynamic filter query bar + `?` syntax help + quick-insert chips (`I7`, `F8`, `M1`)
            let hint = dynamic_filter_hint(&w.runs);
            let bad = filter.is_err();
            ui.horizontal(|ui| {
                ui.add_sized(
                    [(ui.available_width() - 48.0).max(200.0), 28.0],
                    egui::TextEdit::singleline(&mut w.filter_text)
                        .hint_text(hint)
                        .font(egui::TextStyle::Monospace)
                        .text_color(if bad { theme::danger(&ctx) } else { theme::text(&ctx) }),
                );
                let help = ui.menu_button("?", |ui| {
                    ui.set_min_width(340.0);
                    ui.label(RichText::new("Filter syntax").strong());
                    ui.label(kit::muted(ui, "Combine clauses with `and`:").size(12.5));
                    ui.label(kit::mono("params.<name>  > | >= | < | <= | = | !=  <value [unit]>").size(12.0));
                    ui.label(kit::mono("metrics.<name> between <A> and <B>").size(12.0));
                    ui.label(kit::mono("status = ok | failed | cancelled").size(12.0));
                    ui.label(kit::mono("tag = <name>   note = <text>   star").size(12.0));
                    ui.label(kit::mono("version = N    sec < 5").size(12.0));
                    ui.add_space(4.0);
                    ui.label(kit::muted(ui, "Units: nm, µm, mm, GHz, THz, MPa, GPa, ms, s").size(12.0));
                });
                help.response.on_hover_text("Filter query syntax help");
            });

            // Quick-insert filter chips
            let mut sample_params: Vec<String> = w.runs.iter().flat_map(|r| r.params.keys().cloned()).collect();
            sample_params.sort();
            sample_params.dedup();
            let mut sample_metrics: Vec<String> = w
                .runs
                .iter()
                .flat_map(|r| r.metrics.keys().cloned())
                .filter(|k| !matches!(k.as_str(), "n_solutions" | "dofs" | "seconds"))
                .collect();
            sample_metrics.sort_by(|a, b| Self::metric_priority(a).cmp(&Self::metric_priority(b)).then_with(|| a.cmp(b)));
            sample_metrics.dedup();

            ui.horizontal_wrapped(|ui| {
                ui.spacing_mut().item_spacing.x = 6.0;
                let append_clause = |text: &mut String, clause: &str| {
                    let t = text.trim();
                    if t.is_empty() {
                        *text = clause.to_string();
                    } else if !t.contains(clause) {
                        *text = format!("{t} and {clause}");
                    }
                };
                if ui.small_button("star").on_hover_text("Filter starred runs").clicked() {
                    append_clause(&mut w.filter_text, "star");
                }
                if ui.small_button("status = ok").on_hover_text("Filter successful runs").clicked() {
                    append_clause(&mut w.filter_text, "status = ok");
                }
                for p in sample_params.iter().take(2) {
                    let c = format!("params.{p} > 0");
                    if ui.small_button(format!("params.{p}")).on_hover_text(format!("Insert {c}")).clicked() {
                        append_clause(&mut w.filter_text, &c);
                    }
                }
                for m in sample_metrics.iter().take(2) {
                    let c = format!("metrics.{m} > 0");
                    if ui.small_button(format!("metrics.{m}")).on_hover_text(format!("Insert {c}")).clicked() {
                        append_clause(&mut w.filter_text, &c);
                    }
                }
                if !w.filter_text.trim().is_empty() && ui.small_button("Clear").clicked() {
                    w.filter_text.clear();
                }
            });

            if let Err(e) = &filter {
                ui.colored_label(theme::danger(&ctx), e);
            }
            ui.add_space(4.0);

            // Table controls row: Columns ▾ (with presets & search), Group by version, Export CSV, and separated Show failed (`M1`, `P4`)
            self.runs_table_toolbar(ui, w, acts);
            ui.add_space(6.0);
            self.runs_table(ui, w, &active_filter, acts);
        });
    }

    fn runs_table_toolbar(&mut self, ui: &mut egui::Ui, w: &mut OpenWf, acts: &mut Vec<Act>) {
        let ctx = ui.ctx().clone();
        let active_phys = self.active().unwrap_or_default();
        let active_study = self
            .engine
            .project()
            .spec(&active_phys)
            .map(|s| s.study.kind.clone())
            .unwrap_or_default();

        let mut pk: Vec<String> = w
            .runs
            .iter()
            .flat_map(|r| r.params.keys().cloned())
            .collect();
        pk.sort();
        pk.dedup();
        let mut mk: Vec<String> = w
            .runs
            .iter()
            .flat_map(|r| r.metrics.keys().cloned())
            .filter(|k| !matches!(k.as_str(), "n_solutions"))
            .collect();
        mk.sort_by(|a, b| {
            Self::metric_priority(a)
                .cmp(&Self::metric_priority(b))
                .then_with(|| a.cmp(b))
        });
        mk.dedup();

        let active_sweep_params = self.active_sweep_params(w);
        let (pinned_pk, _) = partition_param_cols(&pk, &w.runs, &active_sweep_params, &w.plot_x);
        let varying_set: BTreeSet<String> = pinned_pk.into_iter().collect();

        // Scope default visible columns by active physics when runs change and user hasn't manually customized
        let cols_state_id = egui::Id::unique(("wf_cols_state", &w.id));
        let mut cols_state = ctx
            .data(|d| d.get_temp::<ColsUiState>(cols_state_id))
            .unwrap_or_default();
        let sig = (
            w.exp.clone(),
            active_phys.clone(),
            active_study.clone(),
            mk.len(),
        );
        if !cols_state.user_edited && cols_state.scoped_sig != sig && !mk.is_empty() {
            if w.hidden_cols.is_empty()
                || cols_state.preset == Some(ColPreset::Summary)
                || cols_state.preset.is_none()
            {
                w.hidden_cols = hidden_cols_for_preset(
                    &pk,
                    &mk,
                    &varying_set,
                    &active_phys,
                    &active_study,
                    ColPreset::Summary,
                );
                cols_state.preset = Some(ColPreset::Summary);
            }
            cols_state.scoped_sig = sig;
            ctx.data_mut(|d| d.insert_temp(cols_state_id, cols_state.clone()));
        }

        let search_id = egui::Id::unique(("wf_cols_search", &w.id));
        let mut cols_search = ctx
            .data(|d| d.get_temp::<String>(search_id))
            .unwrap_or_default();

        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 8.0;
            ui.menu_button("Columns ▾", |ui| {
                ui.set_min_width(300.0);
                ui.label(kit::muted(ui, "Presets").size(12.0));
                ui.horizontal_wrapped(|ui| {
                    ui.spacing_mut().item_spacing.x = 4.0;
                    for preset in [
                        ColPreset::Summary,
                        ColPreset::Modes,
                        ColPreset::Shares,
                        ColPreset::Parameters,
                        ColPreset::All,
                    ] {
                        let on = cols_state.preset == Some(preset);
                        if ui.selectable_label(on, preset.label()).clicked() {
                            w.hidden_cols = hidden_cols_for_preset(
                                &pk,
                                &mk,
                                &varying_set,
                                &active_phys,
                                &active_study,
                                preset,
                            );
                            cols_state.preset = Some(preset);
                            cols_state.user_edited = true;
                        }
                    }
                });
                ui.add_space(4.0);
                ui.add(
                    egui::TextEdit::singleline(&mut cols_search)
                        .hint_text("Search columns…")
                        .desired_width(f32::INFINITY),
                );
                ui.separator();
                let q = cols_search.trim().to_ascii_lowercase();
                let matches_q = |raw: &str| {
                    if q.is_empty() {
                        return true;
                    }
                    raw.to_ascii_lowercase().contains(&q)
                        || fmt::key_label(raw).to_ascii_lowercase().contains(&q)
                };
                egui::ScrollArea::vertical()
                    .max_height(320.0)
                    .show(ui, |ui| {
                        let param_items: Vec<&String> =
                            pk.iter().filter(|k| matches_q(k)).collect();
                        let mode_items: Vec<&String> = mk
                            .iter()
                            .filter(|k| is_mode_metric(k) && matches_q(k))
                            .collect();
                        let share_items: Vec<&String> = mk
                            .iter()
                            .filter(|k| is_share_metric(k) && !is_mode_metric(k) && matches_q(k))
                            .collect();
                        let other_items: Vec<&String> = mk
                            .iter()
                            .filter(|k| !is_mode_metric(k) && !is_share_metric(k) && matches_q(k))
                            .collect();

                        let mut draw_group = |title: &str, prefix: &str, items: &[&String]| {
                            if items.is_empty() {
                                return;
                            }
                            ui.label(
                                RichText::new(title)
                                    .strong()
                                    .size(12.0)
                                    .color(theme::muted(&ctx)),
                            );
                            for k in items {
                                let full = format!("{prefix}.{k}");
                                let mut on = !w.hidden_cols.contains(&full);
                                let lbl = format!("{}  ({})", fmt::key_label(k), k);
                                if ui.checkbox(&mut on, lbl).changed() {
                                    if on {
                                        w.hidden_cols.remove(&full);
                                    } else {
                                        w.hidden_cols.insert(full);
                                    }
                                    cols_state.user_edited = true;
                                    cols_state.preset = None;
                                }
                            }
                            ui.add_space(4.0);
                        };

                        draw_group("Parameters", "params", &param_items);
                        draw_group("Modes & Eigenvalues", "metrics", &mode_items);
                        draw_group("Shares & Fractions", "metrics", &share_items);
                        draw_group("Scalars & Other Metrics", "metrics", &other_items);
                        if param_items.is_empty()
                            && mode_items.is_empty()
                            && share_items.is_empty()
                            && other_items.is_empty()
                        {
                            ui.label(kit::muted(ui, "No matching columns."));
                        }
                    });
            });
            ctx.data_mut(|d| {
                d.insert_temp(search_id, cols_search);
                d.insert_temp(cols_state_id, cols_state);
            });

            ui.toggle_value(&mut w.by_version, "Group by version");
            if kit::ghost(ui, "Export CSV").clicked() {
                acts.push(Act::ExportCsv);
            }
            ui.separator();
            let n_failed = w.runs.iter().filter(|r| r.status != RunStatus::Ok).count();
            let failed_lbl = if n_failed > 0 {
                format!("Show failed ({n_failed})")
            } else {
                "Show failed".to_string()
            };
            ui.toggle_value(&mut w.show_failed, failed_lbl)
                .on_hover_text("Toggle failed and cancelled runs in the table");
        });
    }

    pub(crate) fn metric_priority(k: &str) -> u8 {
        match k {
            "neff_re" => 0,
            "neff_im" => 1,
            "loss_db_per_cm" | "loss_db_cm" => 2,
            "f1_hz" | "f_re_1_hz" | "eigenvalue_re" => 3,
            "q1" | "q_1" => 4,
            "value_1" => 5,
            "gamma" | "confinement" => 6,
            "te_fraction" | "tm_fraction" | "dofs" | "solve_seconds" | "seconds" => 50,
            _ => 20,
        }
    }

    fn runs_table(
        &mut self,
        ui: &mut egui::Ui,
        w: &mut OpenWf,
        filter: &Filter,
        acts: &mut Vec<Act>,
    ) {
        let ctx = ui.ctx().clone();
        let units = self.wf_display_units();
        let mut pk: Vec<String> = w
            .runs
            .iter()
            .flat_map(|r| r.params.keys().cloned())
            .collect();
        pk.sort();
        pk.dedup();
        pk.retain(|k| !w.hidden_cols.contains(&format!("params.{k}")));
        let active_sweep_params = self.active_sweep_params(w);
        let (pinned_pk, other_pk) =
            partition_param_cols(&pk, &w.runs, &active_sweep_params, &w.plot_x);

        let mut mk: Vec<String> = w
            .runs
            .iter()
            .flat_map(|r| r.metrics.keys().cloned())
            .filter(|k| !matches!(k.as_str(), "n_solutions"))
            .collect();
        mk.sort_by(|a, b| {
            Self::metric_priority(a)
                .cmp(&Self::metric_priority(b))
                .then_with(|| a.cmp(b))
        });
        mk.dedup();
        mk.retain(|k| !w.hidden_cols.contains(&format!("metrics.{k}")));

        let ok_count = w.runs.iter().filter(|r| r.status == RunStatus::Ok).count();
        let failed_count = w.runs.len().saturating_sub(ok_count);
        if ok_count == 0 && failed_count > 0 && !w.show_failed {
            kit::plain_card(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.label(kit::muted(
                        ui,
                        format!(
                            "{} hidden by default.",
                            fmt::plural(failed_count, "failed or cancelled run")
                        ),
                    ));
                    if kit::ghost(ui, "Show failed").clicked() {
                        w.show_failed = true;
                    }
                });
            });
            ui.add_space(4.0);
        }
        let mut rows: Vec<(usize, &RunRecord)> = w
            .runs
            .iter()
            .enumerate()
            .filter(|(_, r)| filter.matches(r) && (w.show_failed || r.status == RunStatus::Ok))
            .collect();
        let matched_total = w.runs.iter().filter(|r| filter.matches(r)).count();
        let hidden_by_query = w.runs.len().saturating_sub(matched_total);
        let hidden_failed = matched_total.saturating_sub(rows.len());
        let sort = w.sort.clone();
        rows.sort_by(|(_, a), (_, b)| {
            let key = |r: &RunRecord| -> f64 {
                if let Some(k) = sort.strip_prefix("params.") {
                    r.params.get(k).copied().unwrap_or(f64::NAN)
                } else if let Some(k) = sort.strip_prefix("metrics.") {
                    r.metrics.get(k).copied().unwrap_or(f64::NAN)
                } else if sort == "version" {
                    r.version as f64
                } else if sort == "time" {
                    r.sec
                } else {
                    parse_iso(&r.t).unwrap_or(0) as f64
                }
            };
            let o = if w.by_version {
                b.version.cmp(&a.version)
            } else {
                std::cmp::Ordering::Equal
            };
            let o = o.then(
                key(a)
                    .partial_cmp(&key(b))
                    .unwrap_or(std::cmp::Ordering::Equal)
                    .then(a.id.cmp(&b.id)),
            );
            if w.desc {
                o.reverse()
            } else {
                o
            }
        });
        if w.by_version {
            rows.sort_by_key(|r| std::cmp::Reverse(r.1.version));
        }
        let order: Vec<usize> = rows.iter().map(|r| r.0).collect();
        let n_rows = order.len();
        if w.runs.is_empty() {
            kit::plain_card(ui, |ui| {
                ui.set_width(ui.available_width());
                ui.label(RichText::new("No runs yet").strong().size(16.0));
                ui.label(kit::muted(ui, "Press Compute (F5). Every Compute is recorded here with its parameters, results and the version of the set-up it used."));
                if w.runs_bad > 0 {
                    ui.colored_label(
                        theme::danger(&ctx),
                        format!(
                            "{} lines of runs.jsonl could not be read and were skipped.",
                            w.runs_bad
                        ),
                    );
                }
            });
            return;
        }
        let widths = |_k: &str| 124.0;
        let head = |ui: &mut egui::Ui, w: &mut OpenWf, label: &str, key: &str, width: f32| {
            let on = w.sort == key;
            let t = format!(
                "{}{}",
                fmt::key_label(label),
                if on {
                    if w.desc {
                        " ▾"
                    } else {
                        " ▴"
                    }
                } else {
                    ""
                }
            );
            if ui
                .add_sized(
                    [width, 22.0],
                    egui::Label::new(
                        RichText::new(t)
                            .size(12.0)
                            .strong()
                            .color(theme::muted(&ctx)),
                    )
                    .truncate()
                    .sense(Sense::click()),
                )
                .on_hover_text(label)
                .clicked()
            {
                if on {
                    w.desc = !w.desc;
                } else {
                    w.sort = key.into();
                    w.desc = true;
                }
            }
        };
        let focused_run = w.focus.as_ref().and_then(|fid| {
            let idx = w.runs.iter().position(|r| &r.id == fid)?;
            let prev = idx.checked_sub(1).and_then(|pi| w.runs.get(pi)).cloned();
            Some((w.runs[idx].clone(), prev))
        });
        let reserve_h = if focused_run.is_some() { 240.0 } else { 40.0 };
        egui::ScrollArea::horizontal().show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 4.0;
                ui.add_space(52.0);
                head(ui, w, "run", "run", 132.0);
                for k in &pinned_pk {
                    head(ui, w, k, &format!("params.{k}"), widths(k));
                }
                head(ui, w, "version", "version", 64.0);
                ui.add_sized([58.0, 22.0], egui::Label::new(RichText::new("Conv").size(12.0).strong().color(theme::muted(&ctx))));
                for k in &mk {
                    head(ui, w, k, &format!("metrics.{k}"), widths(k));
                }
                for k in &other_pk {
                    head(ui, w, k, &format!("params.{k}"), widths(k));
                }
                head(ui, w, "time", "time", 70.0);
            });
            ui.separator();
            let h = 26.0;
            egui::ScrollArea::vertical().auto_shrink([false, false]).max_height((ui.available_height() - reserve_h).max(120.0)).show_rows(ui, h, n_rows, |ui, range| {
                for &ri in &order[range] {
                    let r = w.runs[ri].clone();
                    let sel = w.selected.contains(&r.id);
                    let focused = w.focus.as_deref() == Some(r.id.as_str());
                    let fill = if sel || focused { theme::tint(&ctx) } else { Color32::TRANSPARENT };
                    let row_resp = egui::Frame::new().fill(fill).corner_radius(6).show(ui, |ui| {
                        ui.horizontal(|ui| {
                            ui.spacing_mut().item_spacing.x = 4.0;
                            let mut s = sel;
                            if ui.checkbox(&mut s, "").changed() {
                                if s { w.selected.insert(r.id.clone()); } else { w.selected.remove(&r.id); }
                            }
                            if ui
                                .add(
                                    egui::Label::new(RichText::new(if r.star { "*" } else { "·" }).strong().size(16.0).color(if r.star {
                                        theme::activity_text(&ctx)
                                    } else {
                                        theme::muted(&ctx)
                                    }))
                                    .sense(Sense::click()),
                                )
                                .on_hover_text("Star: kept forever, never cleaned up")
                                .clicked()
                            {
                                acts.push(Act::Star(r.id.clone(), !r.star));
                            }
                            let short_id = r.id.split('_').next().unwrap_or(&r.id);
                            let id_text = if r.status == RunStatus::Ok {
                                kit::mono(short_id)
                            } else {
                                kit::mono(format!("{short_id} ({:?})", r.status).to_lowercase()).color(theme::danger(&ctx))
                            };
                            ui.allocate_ui_with_layout(egui::vec2(132.0, h - 4.0), egui::Layout::left_to_right(egui::Align::Center), |ui| {
                                let open = ui
                                    .add(egui::Label::new(id_text).sense(Sense::click()))
                                    .on_hover_text("Click to inspect run details; double-click to view fields");
                                if open.double_clicked() && r.status == RunStatus::Ok {
                                    acts.push(Act::Field(r.id.clone()));
                                } else if open.clicked() {
                                    w.focus = if focused { None } else { Some(r.id.clone()) };
                                }
                                if r.status == RunStatus::Ok && ui.small_button("View").on_hover_text("Load fields into viewport").clicked() {
                                    acts.push(Act::Field(r.id.clone()));
                                }
                            });
                            for k in &pinned_pk {
                                ui.add_sized([widths(k), h - 4.0], egui::Label::new(kit::mono(r.params.get(k).map(|v| fmt::param_value_with(k, *v, units)).unwrap_or_default())));
                            }
                            ui.add_sized([64.0, h - 4.0], egui::Label::new(kit::mono(format!("v{}", r.version))));
                            match &r.convergence {
                                Some(c) => {
                                    let (txt, col) = if c.passed { ("Pass", theme::success(&ctx)) } else { ("Fail", theme::danger(&ctx)) };
                                    ui.add_sized([58.0, h - 4.0], egui::Label::new(RichText::new(txt).color(col).strong()))
                                        .on_hover_text(format!("{} (worst relative {:.2e})", c.observable, c.worst_relative));
                                }
                                None => {
                                    ui.add_sized([58.0, h - 4.0], egui::Label::new(kit::muted(ui, "—")));
                                }
                            }
                            for k in &mk {
                                ui.add_sized([widths(k), h - 4.0], egui::Label::new(kit::mono(r.metrics.get(k).map(|v| fmt::metric_value_with(k, *v, units)).unwrap_or_default())));
                            }
                            for k in &other_pk {
                                ui.add_sized([widths(k), h - 4.0], egui::Label::new(kit::mono(r.params.get(k).map(|v| fmt::param_value_with(k, *v, units)).unwrap_or_default())));
                            }
                            ui.add_sized([70.0, h - 4.0], egui::Label::new(kit::mono(format!("{:.2} s", r.sec))));
                        });
                    }).response;
                    row_resp.container_context_menu(|ui| {
                        if r.status == RunStatus::Ok && ui.button("View fields in viewport").clicked() {
                            acts.push(Act::Field(r.id.clone()));
                            ui.close();
                        }
                        if ui.button("Inspect run details").clicked() {
                            w.focus = Some(r.id.clone());
                            ui.close();
                        }
                        if ui.button(if r.star { "Unstar run" } else { "Star run" }).clicked() {
                            acts.push(Act::Star(r.id.clone(), !r.star));
                            ui.close();
                        }
                        if ui.button(if sel { "Deselect for compare" } else { "Select for compare" }).clicked() {
                            if sel {
                                w.selected.remove(&r.id);
                            } else {
                                w.selected.insert(r.id.clone());
                            }
                            ui.close();
                        }
                        if ui.button("Copy run summary").clicked() {
                            let short = r.id.split('_').next().unwrap_or(&r.id);
                            let ps: Vec<String> = r
                                .params
                                .iter()
                                .map(|(k, v)| format!("{}={}", fmt::key_label(k), fmt::param_value_with(k, *v, units)))
                                .collect();
                            let ms: Vec<String> = r
                                .metrics
                                .iter()
                                .map(|(k, v)| format!("{}={}", fmt::key_label(k), fmt::metric_value_with(k, *v, units)))
                                .collect();
                            let summary = format!("{short} (v{}, {:.2} s)\nParams: {}\nMetrics: {}", r.version, r.sec, ps.join(", "), ms.join(", "));
                            ctx.copy_text(summary);
                            ui.close();
                        }
                    });
                }
            });
        });

        if let Some((ref fr, ref prev_run)) = focused_run {
            ui.add_space(6.0);
            self.run_details_drawer(ui, w, fr, prev_run.as_ref(), acts);
        }
        ui.label(
            kit::muted(
                ui,
                format!(
                    "{} of {} match · {} filtered out · {} failed/cancelled hidden",
                    n_rows,
                    fmt::plural(w.runs.len(), "run"),
                    hidden_by_query,
                    hidden_failed
                ),
            )
            .size(12.5),
        );
    }

    /// Details drawer for ANY focused run (`Q3`, `Y1`, `F7`): star, editable note & tags, provenance,
    /// mesh diff warning vs previous run, warm-start/cached badge, Versions link, and full `log.txt` viewer.
    fn run_details_drawer(
        &mut self,
        ui: &mut egui::Ui,
        w: &mut OpenWf,
        fr: &RunRecord,
        prev_run: Option<&RunRecord>,
        acts: &mut Vec<Act>,
    ) {
        let ctx = ui.ctx().clone();
        let log_text = w.dir.as_ref().and_then(|d| {
            let exp_dir = d.root.join(&w.exp);
            let p = d.blob_log(&fr.id);
            if p.exists() {
                std::fs::read_to_string(p).ok()
            } else {
                fr.artifacts
                    .iter()
                    .find(|a| {
                        a.kind == "log" || a.path.ends_with(".log") || a.path.ends_with("log.txt")
                    })
                    .and_then(|a| {
                        std::fs::read_to_string(d.root.join(&a.path))
                            .ok()
                            .or_else(|| std::fs::read_to_string(exp_dir.join(&a.path)).ok())
                    })
            }
        });

        let edit_id = egui::Id::unique(("run_detail_edit", &w.id, &fr.id));
        let (mut note_buf, mut tag_buf) = ctx
            .data(|d| d.get_temp::<(String, String, String)>(edit_id))
            .filter(|(loaded_note, _, _)| *loaded_note == fr.note)
            .map(|(_, nb, tb)| (nb, tb))
            .unwrap_or_else(|| (fr.note.clone(), String::new()));

        kit::plain_card(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.horizontal_wrapped(|ui| {
                let status_col = if fr.status == RunStatus::Ok {
                    theme::success(&ctx)
                } else {
                    theme::danger(&ctx)
                };
                ui.label(
                    RichText::new(format!("Run {}", fr.id))
                        .strong()
                        .color(status_col),
                );
                ui.label(
                    kit::muted(
                        ui,
                        format!("{:?} · {} · {}", fr.status, fmt::seconds(fr.sec), fr.t),
                    )
                    .size(12.5),
                );
                if let Some(reuse) = &fr.reuse {
                    let is_cached = reuse.get("cached").and_then(|v| v.as_bool()) == Some(true);
                    let badge_txt = if is_cached { "Cached" } else { "Warm-start" };
                    kit::badge(ui, theme::warm(&ctx), theme::activity_text(&ctx), badge_txt);
                    ui.label(kit::muted(ui, reuse.to_string()).size(11.5));
                }
                if ui
                    .small_button(if fr.star { "★ Starred" } else { "☆ Star" })
                    .clicked()
                {
                    acts.push(Act::Star(fr.id.clone(), !fr.star));
                }
                if w.dir.is_some()
                    && ui
                        .small_button(format!("Version v{}", fr.version))
                        .on_hover_text("Inspect this version in Versions")
                        .clicked()
                {
                    self.shell.version_sel = Some(fr.version);
                    self.shell.sheet = Sheet::Versions;
                }
                if fr.status == RunStatus::Ok && ui.small_button("Open field").clicked() {
                    acts.push(Act::Field(fr.id.clone()));
                }
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui.small_button("Close details").clicked() {
                        w.focus = None;
                    }
                });
            });

            // Provenance & mesh diff warning
            ui.horizontal_wrapped(|ui| {
                ui.spacing_mut().item_spacing.x = 12.0;
                if !fr.femcore.is_empty() {
                    ui.label(kit::mono(format!("femcore {}", fr.femcore)).size(12.0));
                }
                if !fr.spec.is_empty() {
                    let short_spec: String = fr.spec.chars().take(16).collect();
                    ui.label(kit::mono(format!("spec {short_spec}")).size(12.0))
                        .on_hover_text(&fr.spec);
                }
                if let Some(cells) = fr.mesh_cells {
                    ui.label(kit::mono(format!("mesh {cells} cells")).size(12.0));
                }
                if let Some(ref mh) = fr.mesh_hash {
                    let short_mh: String = mh.chars().take(16).collect();
                    ui.label(kit::mono(format!("mesh_hash {short_mh}")).size(12.0))
                        .on_hover_text(mh);
                }
            });
            if let Some(warn) = mesh_diff_warning(fr, prev_run) {
                ui.label(
                    RichText::new(format!("⚠ {warn}"))
                        .color(theme::activity_text(&ctx))
                        .size(12.5),
                );
            }

            // Editable note & tags (`d.patch_run`)
            if w.dir.is_some() {
                ui.horizontal(|ui| {
                    ui.label(kit::muted(ui, "Note:").size(12.5));
                    let r = ui.add(
                        egui::TextEdit::singleline(&mut note_buf)
                            .desired_width(280.0)
                            .hint_text("Add run note…"),
                    );
                    let enter = r.lost_focus() && ctx.input(|i| i.key_pressed(egui::Key::Enter));
                    if (ui.small_button("Save note").clicked() || enter) && note_buf != fr.note {
                        acts.push(Act::PatchRunNote(fr.id.clone(), note_buf.clone()));
                    }
                    ui.label(kit::muted(ui, "Tags:").size(12.5));
                    for tag in &fr.tags {
                        if kit::chip(ui, tag.as_str())
                            .on_hover_text("Click to remove tag")
                            .clicked()
                        {
                            let mut next = fr.tags.clone();
                            next.retain(|t| t != tag);
                            acts.push(Act::PatchRunTags(fr.id.clone(), next));
                        }
                    }
                    let tr = ui.add(
                        egui::TextEdit::singleline(&mut tag_buf)
                            .desired_width(110.0)
                            .hint_text("+ tag, Enter"),
                    );
                    if tr.lost_focus()
                        && ctx.input(|i| i.key_pressed(egui::Key::Enter))
                        && !tag_buf.trim().is_empty()
                    {
                        let mut next = fr.tags.clone();
                        let t = tag_buf.trim().to_lowercase();
                        if !next.contains(&t) {
                            next.push(t);
                            acts.push(Act::PatchRunTags(fr.id.clone(), next));
                        }
                        tag_buf.clear();
                    }
                });
            }

            if let Some(ref err) = fr.error {
                let mut err_buf = err.clone();
                ui.add(
                    egui::TextEdit::multiline(&mut err_buf)
                        .desired_rows(2)
                        .desired_width(f32::INFINITY)
                        .font(egui::TextStyle::Monospace),
                );
            }
            if let Some(mut text) = log_text {
                ui.horizontal(|ui| {
                    ui.label(RichText::new("Solver log").strong().size(12.5));
                    if ui.small_button("Copy log").clicked() {
                        ctx.copy_text(text.clone());
                    }
                });
                egui::ScrollArea::vertical()
                    .id_salt(("run_log_view", &fr.id))
                    .max_height(110.0)
                    .show(ui, |ui| {
                        ui.add(
                            egui::TextEdit::multiline(&mut text)
                                .desired_rows(4)
                                .desired_width(f32::INFINITY)
                                .font(egui::TextStyle::Monospace),
                        );
                    });
            }
        });
        ctx.data_mut(|d| d.insert_temp(edit_id, (fr.note.clone(), note_buf, tag_buf)));
    }

    // ------------------------------------------------------------------------------------------------------ compare, fields, model

    fn wf_compare(&mut self, ui: &mut egui::Ui, w: &mut OpenWf, acts: &mut Vec<Act>) {
        let ctx = ui.ctx().clone();
        let units = self.wf_display_units();
        let runs: Vec<RunRecord> = w
            .runs
            .iter()
            .filter(|r| w.selected.contains(&r.id))
            .cloned()
            .collect();
        let colors = [
            theme::accent(&ctx),
            theme::activity(&ctx),
            theme::series(0),
            theme::series(2),
            theme::series(3),
        ];
        if self.nys.open {
            self.script_dock(ui);
        }
        egui::CentralPanel::default().frame(egui::Frame::new().fill(theme::page(&ctx)).inner_margin(egui::Margin::same(18))).show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.label(kit::title("Compare runs", 30.0));
                ui.label(kit::muted(ui, format!("{} › {}", w.title(), w.exp)));
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if kit::primary(ui, "Back to runs").clicked() {
                        acts.push(Act::Sub(Sub::Runs));
                    }
                });
            });
            ui.add_space(8.0);
            if runs.len() < 2 {
                ui.label(kit::muted(ui, "Tick two or more runs in the table first."));
                return;
            }
            let (_, yk) = Self::axes(w);
            if w.compare_metric.is_empty() {
                w.compare_metric = if yk == ALL_MODES_Y { "neff_re".into() } else { yk.clone() };
            }
            ui.columns(2, |cols| {
                let ui = &mut cols[0];
                ui.horizontal_wrapped(|ui| {
                    for (i, r) in runs.iter().enumerate() {
                        kit::card(ui, theme::card(&ctx), colors[i % colors.len()], 10, |ui| {
                            ui.label(RichText::new(r.id.split('_').next().unwrap_or(&r.id)).color(colors[i % colors.len()]).monospace());
                            ui.label(RichText::new(r.metrics.get(&w.compare_metric).map(|v| fmt::metric_value_with(&w.compare_metric, *v, units)).unwrap_or_default()).monospace().size(20.0).strong());
                        });
                    }
                });
                kit::plain_card(ui, |ui| {
                    ui.set_width(ui.available_width());
                    ui.label(RichText::new("WHAT DIFFERS").size(12.5).strong());
                    let mut keys: Vec<(String, String)> = vec![];
                    for r in &runs {
                        keys.extend(r.params.keys().map(|k| ("params".to_string(), k.clone())));
                        keys.extend(r.metrics.keys().map(|k| ("metrics".to_string(), k.clone())));
                    }
                    keys.sort();
                    keys.dedup();
                    egui::Grid::new("diff").num_columns(runs.len() + 2).spacing([14.0, 4.0]).show(ui, |ui| {
                        ui.label("");
                        for r in &runs {
                            ui.label(kit::mono(r.id.split('_').next().unwrap_or(&r.id)));
                        }
                        ui.label("");
                        ui.end_row();
                        let row = |ui: &mut egui::Ui, name: &str, vals: Vec<String>| {
                            let same = vals.windows(2).all(|p| p[0] == p[1]);
                            ui.label(kit::mono(name));
                            for v in &vals {
                                ui.label(if same { kit::mono(v.as_str()).color(theme::muted(&ctx)) } else { kit::mono(v.as_str()).strong() });
                            }
                            ui.label(if same { kit::muted(ui, "same") } else { RichText::new("") });
                            ui.end_row();
                        };
                        row(ui, "version", runs.iter().map(|r| format!("v{}", r.version)).collect());
                        for (kind, k) in keys {
                            let vals = runs
                                .iter()
                                .map(|r| {
                                    if kind == "params" {
                                        r.params.get(&k).map(|v| fmt::param_value_with(&k, *v, units)).unwrap_or_default()
                                    } else {
                                        r.metrics.get(&k).map(|v| fmt::metric_value_with(&k, *v, units)).unwrap_or_default()
                                    }
                                })
                                .collect();
                            row(ui, &k, vals);
                        }
                        row(ui, "time", runs.iter().map(|r| format!("{:.2} s", r.sec)).collect());
                    });
                    ui.label(kit::muted(ui, "Values that are the same in every run are greyed.").size(12.5));
                });
                let ui = &mut cols[1];
                kit::plain_card(ui, |ui| {
                    ui.set_width(ui.available_width());
                    ui.horizontal(|ui| {
                        ui.label(RichText::new("Same quantity from each run").strong().size(16.0));
                        let mut keys: Vec<String> = runs.iter().flat_map(|r| r.metrics.keys().cloned()).collect();
                        keys.sort();
                        keys.dedup();
                        let cur = w.compare_metric.clone();
                        combo(ui, "metric", &mut w.compare_metric, &cur, &keys);
                    });
                    let m = w.compare_metric.clone();
                    egui_plot::Plot::new("compare_plot").height(320.0).allow_scroll(false).y_axis_label(fmt::key_label(&m)).show(ui, |p| {
                        for (i, r) in runs.iter().enumerate() {
                            if let Some(v) = r.metrics.get(&m) {
                                p.points(
                                    egui_plot::Points::new(r.id.split('_').next().unwrap_or(&r.id).to_string(), egui_plot::PlotPoints::from(vec![[i as f64, *v]]))
                                        .radius(7.0)
                                        .color(colors[i % colors.len()]),
                                );
                            }
                        }
                    });
                    ui.label(kit::muted(ui, "Only the recorded numbers of each run are compared; field profiles of past runs are not stored.").size(12.5));
                });
            });
        });
    }
}

fn combo(ui: &mut egui::Ui, label: &str, value: &mut String, shown: &str, options: &[String]) {
    let shown_lbl = if shown == ALL_MODES_Y || shown == "run" {
        shown.to_string()
    } else if shown.is_empty() {
        "none".to_string()
    } else {
        fmt::key_label(shown)
    };
    egui::ComboBox::from_id_salt(("combo", label))
        .selected_text(format!("{label}: {shown_lbl}"))
        .show_ui(ui, |ui| {
            for o in options {
                let opt_lbl = if o == ALL_MODES_Y || o == "run" {
                    o.clone()
                } else {
                    format!("{} ({o})", fmt::key_label(o))
                };
                if ui.selectable_label(o == shown, opt_lbl).clicked() {
                    *value = o.clone();
                }
            }
        });
}

#[allow(dead_code)]
fn _t(_: Instant) {}

#[cfg(test)]
mod tests {
    use super::*;

    fn mk_run(
        id: &str,
        version: u32,
        phys: &str,
        study: &str,
        params: &[(&str, f64)],
        metrics: &[(&str, f64)],
    ) -> RunRecord {
        RunRecord {
            id: id.into(),
            t: "2026-11-28T00:00:00Z".into(),
            sec: 0.25,
            status: RunStatus::Ok,
            version,
            physics: Some(phys.into()),
            study: Some(study.into()),
            params: params.iter().map(|(k, v)| (k.to_string(), *v)).collect(),
            metrics: metrics.iter().map(|(k, v)| (k.to_string(), *v)).collect(),
            ..Default::default()
        }
    }

    #[test]
    fn length_scaling_never_scales_dimensionless_params_like_tol_or_tan_delta() {
        let units = DisplayUnits::from_settings("nm", "THz");
        assert_eq!(axis_unit_scale("tol", &[1e-6, 1e-5], units), (1.0, None));
        assert_eq!(
            axis_unit_scale("tan_delta", &[1e-4, 2e-4], units),
            (1.0, None)
        );
        assert_eq!(axis_unit_scale("n_target", &[2.85], units), (1.0, None));
        assert_eq!(axis_unit_scale("run", &[1.0, 2.0], units), (1.0, None));

        assert_eq!(
            axis_unit_scale("w", &[4.5e-7, 5e-7], units),
            (1e9, Some("nm"))
        );
        assert_eq!(
            axis_unit_scale("parameter_w", &[4.5e-7, 5e-7], units),
            (1e9, Some("nm"))
        );
        assert_eq!(
            axis_unit_scale("h_si", &[2.2e-7], DisplayUnits::from_settings("um", "GHz")),
            (1e6, Some("µm"))
        );
        assert_eq!(
            axis_unit_scale("freq", &[193.4e12], units),
            (1e-12, Some("THz"))
        );
    }

    #[test]
    fn series_partitioning_separates_unrelated_runs_and_connects_coherent_sweeps() {
        let runs = vec![
            mk_run(
                "r1",
                1,
                "ems",
                "modes",
                &[("w", 4e-7), ("h_si", 2e-7)],
                &[("neff_re", 2.1)],
            ),
            mk_run(
                "r2",
                1,
                "ems",
                "modes",
                &[("w", 5e-7), ("h_si", 2e-7)],
                &[("neff_re", 2.4)],
            ),
            mk_run(
                "r3",
                1,
                "ems",
                "modes",
                &[("w", 4.5e-7), ("h_si", 3e-7)],
                &[("neff_re", 2.5)],
            ),
            mk_run(
                "r4",
                2,
                "ems",
                "modes",
                &[("w", 4.5e-7), ("h_si", 2e-7)],
                &[("neff_re", 2.3)],
            ),
        ];
        let groups = partition_plot_series(&runs, None, &Filter::default(), "w", "neff_re");
        assert_eq!(
            groups.len(),
            3,
            "v1 h=200, v1 h=300, v2 h=200 must stay separate"
        );
        assert!(groups[0].connect_line && groups[0].points.len() == 2);
        assert!(!groups[1].connect_line && groups[1].points.len() == 1);
        assert!(!groups[2].connect_line && groups[2].points.len() == 1);
    }

    #[test]
    fn mode_neff_keys_sorts_numerically_and_linear_fit_computes_slope_and_r2() {
        let r = mk_run(
            "r1",
            1,
            "ems",
            "modes",
            &[("w", 5e-7)],
            &[("neff_re_10", 1.1), ("neff_re_2", 2.3), ("neff_re_1", 2.6)],
        );
        let keys = mode_neff_keys(&[r]);
        assert_eq!(
            keys,
            vec![
                (1, "neff_re_1".into()),
                (2, "neff_re_2".into()),
                (10, "neff_re_10".into())
            ]
        );

        let (m, b, r2) = linear_fit(&[(1.0, 3.0), (2.0, 5.0), (3.0, 7.0)]).unwrap();
        assert!((m - 2.0).abs() < 1e-12);
        assert!((b - 1.0).abs() < 1e-12);
        assert!((r2 - 1.0).abs() < 1e-12);
        assert!(linear_fit(&[(2.0, 1.0), (2.0, 2.0)]).is_none());
    }

    #[test]
    fn physics_scoped_presets_and_swept_param_pinning() {
        let pks = vec!["h_si".into(), "w".into()];
        let mks = vec![
            "neff_re".into(),
            "share_in_si".into(),
            "eigenvalue_re_1".into(),
            "dofs".into(),
            "seconds".into(),
        ];
        let varying: BTreeSet<String> = ["w".to_string()].into_iter().collect();

        let hidden_summary =
            hidden_cols_for_preset(&pks, &mks, &varying, "ems", "modes", ColPreset::Summary);
        assert!(!hidden_summary.contains("metrics.neff_re"));
        assert!(hidden_summary.contains("metrics.share_in_si"));
        assert!(hidden_summary.contains("metrics.eigenvalue_re_1"));

        let hidden_shares =
            hidden_cols_for_preset(&pks, &mks, &varying, "ems", "modes", ColPreset::Shares);
        assert!(!hidden_shares.contains("metrics.share_in_si"));
        assert!(hidden_shares.contains("params.h_si"));

        assert!(
            hidden_cols_for_preset(&pks, &mks, &varying, "ems", "modes", ColPreset::All).is_empty()
        );

        let runs = vec![
            mk_run(
                "r1",
                1,
                "ems",
                "modes",
                &[("h_si", 2.2e-7), ("w", 4e-7)],
                &[("neff_re", 2.2)],
            ),
            mk_run(
                "r2",
                1,
                "ems",
                "modes",
                &[("h_si", 2.2e-7), ("w", 5e-7)],
                &[("neff_re", 2.4)],
            ),
        ];
        let (pinned, rest) = partition_param_cols(&pks, &runs, &[], "");
        assert_eq!(pinned, vec!["w"]);
        assert_eq!(rest, vec!["h_si"]);
    }

    #[test]
    fn fork_naming_filter_hint_and_mesh_diff_warning() {
        let existing = vec!["Baseline".into(), "Baseline (fork 1)".into()];
        assert_eq!(next_fork_title("Baseline", &existing), "Baseline (fork 2)");
        assert_eq!(
            next_fork_title("Baseline (fork 1)", &existing),
            "Baseline (fork 2)"
        );
        assert_eq!(next_fork_title("Baseline (fork)", &[]), "Baseline (fork 1)");

        let mut r1 = mk_run(
            "r0001_a",
            1,
            "ems",
            "modes",
            &[("w", 5e-7)],
            &[("neff_re", 2.4)],
        );
        r1.mesh_cells = Some(1000);
        r1.mesh_hash = Some("b3:aaa".into());
        let mut r2 = mk_run(
            "r0002_b",
            1,
            "ems",
            "modes",
            &[("w", 5.5e-7)],
            &[("neff_re", 2.45)],
        );
        r2.mesh_cells = Some(1400);
        r2.mesh_hash = Some("b3:bbb".into());

        let hint = dynamic_filter_hint(&[r1.clone(), r2.clone()]);
        assert!(
            hint.contains("params.w") && hint.contains("metrics.neff_re"),
            "hint={hint}"
        );

        let warn = mesh_diff_warning(&r2, Some(&r1)).unwrap();
        assert!(
            warn.contains("1000") && warn.contains("1400"),
            "warn={warn}"
        );
        assert!(mesh_diff_warning(&r1, Some(&r1)).is_none());
    }

    #[test]
    fn pick_screen_point_respects_14px_threshold() {
        let ctx = egui::Context::default();
        let mut transform_opt = None;
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            let out = egui_plot::Plot::new("pick_test_plot")
                .height(200.0)
                .width(200.0)
                .show(ui, |p| {
                    p.points(egui_plot::Points::new(
                        "pts",
                        egui_plot::PlotPoints::from(vec![[1.0, 2.0], [5.0, 6.0]]),
                    ));
                });
            transform_opt = Some(out.transform);
        });
        out.textures_delta.clear();
        let tf = transform_opt.expect("plot transform");
        let p0 = tf.position_from_point(&egui_plot::PlotPoint::new(1.0, 2.0));
        assert_eq!(
            pick_screen_point(
                Some(p0 + egui::vec2(10.0, 0.0)),
                &tf,
                [[1.0, 2.0], [5.0, 6.0]].into_iter(),
                14.0
            )
            .map(|x| x.0),
            Some(0)
        );
        assert!(pick_screen_point(
            Some(p0 + egui::vec2(20.0, 0.0)),
            &tf,
            [[1.0, 2.0], [5.0, 6.0]].into_iter(),
            14.0
        )
        .is_none());
    }
}
