// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The run-time state of the window around the engine's project: the mesh on show (`Doc`) and a result on show with its plot settings
//! (`ResultView`). The project itself, with its geometry, mesh settings and one problem per physics, is `nyx_engine::Project` and lives in the
//! engine; the window edits it through engine commands.

use nyx_engine::analysis::ModeAnalysis;
use nyx_engine::facade::physics::SolveResult;
use nyx_engine::facade::{Display, MixedDiscretisation, ViewMesh};
use nyx_engine::MeshedModel;
use std::sync::Arc;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tab {
    Geometry,
    Materials,
    Physics,
    Study,
    Results,
    /// polarization of the optical modes (Stokes parameters, Poincare sphere)
    Analysis,
}

impl Tab {
    pub const ALL: [Tab; 6] = [
        Tab::Geometry,
        Tab::Materials,
        Tab::Physics,
        Tab::Study,
        Tab::Results,
        Tab::Analysis,
    ];
    pub fn name(self) -> &'static str {
        match self {
            Tab::Geometry => "Geometry",
            Tab::Materials => "Materials",
            Tab::Physics => "Conditions",
            Tab::Study => "Study",
            Tab::Results => "Results",
            Tab::Analysis => "Analysis",
        }
    }
}

/// The mesh on show and what we know about its origin.
#[derive(Default)]
pub struct Doc {
    /// the engine's meshed model: the exchange mesh, the names of regions and boundaries
    pub model: Option<Arc<MeshedModel>>,
    /// the mesh in the numbering the plots read
    pub mesh: Option<Arc<MixedDiscretisation>>,
    pub view: Option<Arc<ViewMesh>>,
    pub source: String,
    pub mesh_error: Option<String>,
}

impl Doc {
    pub fn dim(&self) -> usize {
        self.mesh
            .as_ref()
            .map(|m| m.dim)
            .or_else(|| self.view.as_ref().map(|v| v.dim))
            .unwrap_or(2)
    }

    pub fn set_model(&mut self, model: Arc<MeshedModel>, source: &str) {
        let mesh = model.mixed_mesh();
        self.view = Some(Arc::new(ViewMesh::from_mixed(&mesh)));
        self.mesh = Some(mesh);
        self.model = Some(model);
        self.source = source.into();
        self.mesh_error = None;
    }

    /// Clears any stale mesh and records a mesh error message.
    pub fn set_mesh_error(&mut self, err: impl Into<String>) {
        self.model = None;
        self.mesh = None;
        self.view = None;
        self.mesh_error = Some(err.into());
    }

    /// Clears any loaded model, mesh, view, and mesh error.
    pub fn clear_mesh(&mut self) {
        self.model = None;
        self.mesh = None;
        self.view = None;
        self.mesh_error = None;
    }
}

/// Hover and selection state shared between the viewport canvas and inspector panels.
#[derive(Default, Clone, Debug, PartialEq, Eq)]
pub struct CanvasHover {
    pub hovered_feature: Option<u64>,
    pub selected_feature: Option<u64>,
    pub hovered_domain: Option<i32>,
    pub hovered_boundary: Option<i32>,
    pub clicked_domain: Option<i32>,
    pub clicked_boundary: Option<i32>,
}

/// A field in the flat form the window reads: scalars keep their name, a vector `E` is `|E|`, `Ex`, `Ez`.
/// One field array of one solution in the form the window reads.
#[derive(Clone, Debug)]
pub struct ViewField {
    pub name: String,
    pub unit: String,
    result: Arc<SolveResult>,
    sol_idx: usize,
    raw_field_idx: usize,
    /// `None` for scalar fields (`f.values`) or vector norms (`|f|`); `Some(j)` for component `j`.
    component_idx: Option<usize>,
    values: std::sync::OnceLock<Vec<f64>>,
}

impl ViewField {
    /// Field values on the solution DOFs. Scalar fields borrow directly from `SolveResult`;
    /// vector norms and individual components are materialized lazily once on first read.
    pub fn values(&self) -> &[f64] {
        let f = &self.result.solutions[self.sol_idx].fields[self.raw_field_idx];
        if f.components.is_empty() && self.component_idx.is_none() {
            return &f.values;
        }
        self.values.get_or_init(|| {
            if f.components.is_empty() {
                f.values.clone()
            } else if let Some(j) = self.component_idx {
                f.component(j)
            } else {
                let m = f.components.len();
                let n = f.values.len() / m;
                (0..n)
                    .map(|i| {
                        let base = i * m;
                        (0..m)
                            .map(|j| {
                                let v = f.values[base + j];
                                v * v
                            })
                            .sum::<f64>()
                            .sqrt()
                    })
                    .collect()
            }
        })
    }
}

/// One solution of a result in the form the window reads.
#[derive(Clone, Debug)]
pub struct ViewSolution {
    pub label: String,
    pub fields: Vec<ViewField>,
    /// whether this solution carries a displacement field (checked without copying `u`)
    pub has_disp: bool,
    /// time (s), frequency (Hz) or mode number of this solution
    pub value: Option<f64>,
    /// the effective index (re, im) of a mode study
    pub neff: Option<(f64, f64)>,
    result: Arc<SolveResult>,
    sol_idx: usize,
    dim: usize,
    /// displacement per dof, `dim` values each (solid mechanics): materialized lazily for complex modes
    disp: std::sync::OnceLock<Option<Vec<f64>>>,
}

impl ViewSolution {
    /// Displacement per dof (`dim` values each) when available, borrowing `u` directly or
    /// lazily packing `(Re ux, ...)` on first access.
    pub fn disp(&self) -> Option<&[f64]> {
        let s = &self.result.solutions[self.sol_idx];
        if let Some(u) = s.field("u") {
            return Some(&u.values);
        }
        self.disp
            .get_or_init(|| {
                let axes: &[&str] = if self.dim == 3 {
                    &["x", "y", "z"]
                } else {
                    &["x", "z"]
                };
                let comps: Option<Vec<&Vec<f64>>> = axes
                    .iter()
                    .map(|ax| s.field(&format!("Re u{ax}")).map(|f| &f.values))
                    .collect();
                comps.and_then(|comps| {
                    let n = comps.first()?.len();
                    let mut d = vec![0.0; n * self.dim];
                    for (k, c) in comps.iter().enumerate() {
                        for i in 0..n {
                            d[i * self.dim + k] = c[i];
                        }
                    }
                    Some(d)
                })
            })
            .as_deref()
    }
}

fn has_disp_in_solution(s: &nyx_engine::facade::physics::Solution, dim: usize) -> bool {
    if s.field("u").is_some() {
        return true;
    }
    let axes: &[&str] = if dim == 3 {
        &["x", "y", "z"]
    } else {
        &["x", "z"]
    };
    axes.iter()
        .all(|ax| s.field(&format!("Re u{ax}")).is_some())
}

fn max_disp_abs_in_solution(s: &nyx_engine::facade::physics::Solution, dim: usize) -> Option<f64> {
    if let Some(u) = s.field("u") {
        return Some(u.values.iter().fold(0.0f64, |m, x| m.max(x.abs())));
    }
    let axes: &[&str] = if dim == 3 {
        &["x", "y", "z"]
    } else {
        &["x", "z"]
    };
    let mut maxd = 0.0f64;
    for ax in axes {
        let f = s.field(&format!("Re u{ax}"))?;
        maxd = f.values.iter().fold(maxd, |m, x| m.max(x.abs()));
    }
    Some(maxd)
}

fn view_solution(
    result: &Arc<SolveResult>,
    sol_idx: usize,
    study: &str,
    dim: usize,
) -> ViewSolution {
    let s = &result.solutions[sol_idx];
    let mut fields = Vec::new();
    for (raw_field_idx, f) in s.fields.iter().enumerate() {
        if f.components.is_empty() {
            fields.push(ViewField {
                name: f.name.clone(),
                unit: f.unit.clone(),
                result: Arc::clone(result),
                sol_idx,
                raw_field_idx,
                component_idx: None,
                values: std::sync::OnceLock::new(),
            });
        } else {
            fields.push(ViewField {
                name: format!("|{}|", f.name),
                unit: f.unit.clone(),
                result: Arc::clone(result),
                sol_idx,
                raw_field_idx,
                component_idx: None,
                values: std::sync::OnceLock::new(),
            });
            for (j, comp_name) in f.components.iter().enumerate() {
                fields.push(ViewField {
                    name: format!("{}{}", f.name, comp_name),
                    unit: f.unit.clone(),
                    result: Arc::clone(result),
                    sol_idx,
                    raw_field_idx,
                    component_idx: Some(j),
                    values: std::sync::OnceLock::new(),
                });
            }
        }
    }
    ViewSolution {
        label: s.label.clone(),
        fields,
        has_disp: has_disp_in_solution(s, dim),
        value: s.value,
        neff: if study == "modes" {
            s.eigenvalue.map(|e| (e[0], e[1]))
        } else {
            None
        },
        result: Arc::clone(result),
        sol_idx,
        dim,
        disp: std::sync::OnceLock::new(),
    }
}

/// One result on display, with the plot settings.
pub struct ResultView {
    pub name: String,
    /// the code of the physics that made it (`ems`), absent for a file that was opened
    pub physics: Option<String>,
    pub result: Arc<SolveResult>,
    pub sols: Vec<ViewSolution>,
    pub has_disp: bool,
    pub display: Display,
    pub sol: usize,
    pub field: usize,
    pub manual_range: Option<(f32, f32)>,
    pub warp: f32,
    pub auto_warp: f32,
    pub values_cache: Option<(usize, usize, Arc<Vec<f32>>)>,
    pub disp_cache: Option<(usize, Arc<Vec<f32>>)>,
    heat_undershoot: std::sync::OnceLock<Option<(f64, f64)>>,
    /// polarization of the modes (Stokes parameters, Poincare sphere); an analysis is computed from a result, it is not part of it
    pub analysis: Option<ModeAnalysis>,
    /// time/mode animation playback state
    pub playing: bool,
    pub last_step: Option<std::time::Instant>,
    /// 3D clip plane axis (`0=X, 1=Y, 2=Z`)
    pub clip_axis: Option<u8>,
    /// normalized bounding-box clip fraction (`0.0..=1.0`)
    pub clip_offset: f32,
    pub clip_invert: bool,
    /// surface opacity (`0.0..=1.0`, default `1.0`)
    pub surface_alpha: f32,
    /// draw undeformed wireframe outline beneath deformed field
    pub show_undeformed: bool,
}

impl ResultView {
    pub fn new(
        name: String,
        physics: Option<String>,
        result: Arc<SolveResult>,
        mesh: &MixedDiscretisation,
    ) -> Self {
        let dim = result.dim as usize;
        let display = Display::from_mixed(mesh, result.field_sample_order());
        let sols: Vec<ViewSolution> = (0..result.solutions.len())
            .map(|sol_idx| view_solution(&result, sol_idx, &result.study, dim))
            .collect();
        // deformation scale such that the largest displacement is 10 % of the model size
        let mut auto_warp = 0.0;
        if let Some(maxd) = result
            .solutions
            .iter()
            .filter_map(|s| max_disp_abs_in_solution(s, dim))
            .next()
        {
            let (lo, hi) = bbox_of(&display);
            let size = (0..dim).map(|k| (hi[k] - lo[k]) as f64).fold(0.0, f64::max);
            if maxd > 0.0 && size > 0.0 {
                auto_warp = ((if sols.len() > 1 { 0.2 } else { 0.1 }) * size / maxd) as f32;
            }
        }
        let field = sols
            .first()
            .and_then(|s| {
                s.fields.iter().position(|f| {
                    f.name == "|u|" || f.name == "T" || f.name == "V" || f.name == "|E|"
                })
            })
            .unwrap_or(0);
        let has_disp = sols.iter().any(|s| s.has_disp);
        ResultView {
            name,
            physics,
            result,
            sols,
            has_disp,
            display,
            sol: 0,
            field,
            manual_range: None,
            warp: if has_disp { auto_warp } else { 0.0 },
            auto_warp,
            values_cache: None,
            disp_cache: None,
            heat_undershoot: std::sync::OnceLock::new(),
            analysis: None,
            playing: false,
            last_step: None,
            clip_axis: None,
            clip_offset: 1.0,
            clip_invert: false,
            surface_alpha: 1.0,
            show_undeformed: false,
        }
    }

    pub fn solution(&self) -> &ViewSolution {
        &self.sols[self.sol.min(self.sols.len() - 1)]
    }

    /// Cached `(later_min, t0_min)` when a `heat_transient` solve undershoots `t0_min - 0.5`.
    pub fn heat_undershoot(&self) -> Option<(f64, f64)> {
        *self.heat_undershoot.get_or_init(|| {
            if self.result.study != "heat_transient" || self.sols.len() <= 1 {
                return None;
            }
            let min_t = |s: &ViewSolution| -> Option<f64> {
                s.fields.iter().find(|f| f.name == "T").and_then(|f| {
                    f.values()
                        .iter()
                        .copied()
                        .filter(|x| x.is_finite())
                        .reduce(f64::min)
                })
            };
            let t0_min = min_t(&self.sols[0])?;
            let later_min = self.sols[1..].iter().filter_map(min_t).reduce(f64::min)?;
            (later_min < t0_min - 0.5).then_some((later_min, t0_min))
        })
    }

    pub fn field_values(&mut self) -> Arc<Vec<f32>> {
        let sol = self.sol.min(self.sols.len() - 1);
        let nf = self.sols[sol].fields.len();
        let field = self.field.min(nf.saturating_sub(1));
        if let Some((s, f, v)) = &self.values_cache {
            if *s == sol && *f == field {
                return v.clone();
            }
        }
        let v = Arc::new(self.display.pick(self.sols[sol].fields[field].values()));
        self.values_cache = Some((sol, field, v.clone()));
        v
    }

    /// Displacement of each display point (3 values each) of the current solution.
    pub fn displacement(&mut self) -> Option<Arc<Vec<f32>>> {
        let sol = self.sol.min(self.sols.len() - 1);
        if let Some((s, v)) = &self.disp_cache {
            if *s == sol {
                return Some(v.clone());
            }
        }
        let d = self.sols[sol].disp()?;
        let dim = self.result.dim as usize;
        let mut out = vec![0f32; self.display.dofs.len() * 3];
        for (i, &dof) in self.display.dofs.iter().enumerate() {
            for k in 0..dim {
                out[3 * i + k] = d[dof * dim + k] as f32;
            }
        }
        let v = Arc::new(out);
        self.disp_cache = Some((sol, v.clone()));
        Some(v)
    }

    pub fn range(&mut self) -> (f32, f32) {
        if let Some(r) = self.manual_range {
            return r;
        }
        let v = self.field_values();
        let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
        for &x in v.iter() {
            lo = lo.min(x);
            hi = hi.max(x);
        }
        if !lo.is_finite() || !hi.is_finite() {
            return (0.0, 1.0);
        }
        if hi - lo < 1e-30 * lo.abs().max(hi.abs()).max(1e-300) || hi == lo {
            let d = lo.abs().max(1e-6) * 0.05;
            return (lo - d, hi + d);
        }
        (lo, hi)
    }
}

fn bbox_of(d: &Display) -> ([f32; 3], [f32; 3]) {
    let mut lo = [f32::INFINITY; 3];
    let mut hi = [f32::NEG_INFINITY; 3];
    for p in &d.points {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    (lo, hi)
}

/// What the Reduce form of the Results tab remembers: the field, the quantity (the value, its modulus or its squared modulus), the region
/// (0 is the whole mesh) and the answers so far, newest first.
#[derive(Default)]
pub struct ReduceForm {
    pub field: usize,
    pub quantity: usize,
    pub region: usize,
    /// a formula (ADR 90, N2); when it is not empty, the integral and the extremes read it instead of the field and quantity above
    pub formula: String,
    pub lines: Vec<String>,
}

/// Result sent back from a background material download or live search thread.
pub enum MaterialBgMsg {
    Fetched {
        result: Result<(String, String, Option<std::path::PathBuf>), String>,
    },
    Searched {
        result: Result<serde_json::Value, String>,
    },
}

/// What the collapsed "Download or import material" panel and live (T, f, d) evaluator of the Materials tab remember.
pub struct MaterialFetchForm {
    pub preset: usize,
    pub source: String,
    pub target: String,
    pub format: usize,
    pub raw: String,
    pub name: String,
    pub extends: String,
    pub description: String,
    pub mp_api_key: String,
    pub search_query: String,
    pub live_search: bool,
    pub search_results: Vec<serde_json::Value>,
    pub save_to_library: bool,
    pub message: Option<String>,
    pub is_error: bool,
    pub eval_temp_k: f64,
    pub eval_freq_ghz: f64,
    pub eval_thickness_nm: f64,
    pub pending: Option<std::sync::mpsc::Receiver<MaterialBgMsg>>,
    pub busy_label: Option<String>,
}

impl Default for MaterialFetchForm {
    fn default() -> Self {
        Self {
            preset: 0,
            source: String::new(),
            target: String::new(),
            format: 0,
            raw: String::new(),
            name: String::new(),
            extends: String::new(),
            description: String::new(),
            mp_api_key: String::new(),
            search_query: String::new(),
            live_search: false,
            search_results: Vec::new(),
            save_to_library: false,
            message: None,
            is_error: false,
            eval_temp_k: 4.0,
            eval_freq_ghz: 5.0,
            eval_thickness_nm: 100.0,
            pending: None,
            busy_label: None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tab_physics_is_named_conditions() {
        assert_eq!(Tab::Physics.name(), "Conditions");
    }

    #[test]
    fn doc_clear_mesh_resets_fields() {
        let mut doc = Doc {
            mesh_error: Some("err".into()),
            source: "test".into(),
            ..Default::default()
        };
        doc.clear_mesh();
        assert!(doc.model.is_none());
        assert!(doc.mesh.is_none());
        assert!(doc.view.is_none());
        assert!(doc.mesh_error.is_none());
    }

    #[test]
    fn canvas_hover_defaults_to_none() {
        let h = CanvasHover::default();
        assert_eq!(
            h,
            CanvasHover {
                hovered_feature: None,
                selected_feature: None,
                hovered_domain: None,
                hovered_boundary: None,
                clicked_domain: None,
                clicked_boundary: None
            }
        );
    }
}
