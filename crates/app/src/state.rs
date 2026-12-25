// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The run-time state of the window around the engine's project: the mesh on show (`Doc`) and a result on show with its plot settings
//! (`ResultView`). The project itself, with its geometry, mesh settings and one problem per physics, is `nyx_engine::Project` and lives in the
//! engine; the window edits it through engine commands.

use nyx_engine::analysis::ModeAnalysis;
use nyx_engine::facade::physics::SolveResult;
use nyx_engine::facade::{
    mixed_lagrange_space_for_stride, node_average_mixed, node_average_mixed_split, Display,
    LagrangeSpace, MixedDiscretisation, SplitDisplay, ViewMesh,
};
use nyx_engine::MeshedModel;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

static NEXT_GEN: AtomicU64 = AtomicU64::new(1);

/// Returns a globally unique non-zero monotonic generation ID for viewport & cache keys.
pub fn next_gen() -> u64 {
    NEXT_GEN.fetch_add(1, Ordering::Relaxed)
}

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
#[derive(Clone, Default)]
pub struct Doc {
    /// the engine's meshed model: the exchange mesh, the names of regions and boundaries
    pub model: Option<Arc<MeshedModel>>,
    /// the native mixed mesh in the numbering the plots read
    pub mesh: Option<Arc<MixedDiscretisation>>,
    pub view: Option<Arc<ViewMesh>>,
    pub mesh_gen: u64,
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
        self.mesh_gen = next_gen();
        self.source = source.into();
        self.mesh_error = None;
    }

    /// Replaces the displayed mesh with a sweep/run preview mesh while preserving edit buffers in `App`.
    pub fn set_preview_mesh(
        &mut self,
        mesh: Arc<MixedDiscretisation>,
        model: Option<Arc<MeshedModel>>,
    ) {
        self.view = Some(Arc::new(ViewMesh::from_mixed(&mesh)));
        self.mesh = Some(mesh);
        self.model = model;
        self.mesh_gen = next_gen();
        self.source = "preview".into();
        self.mesh_error = None;
    }

    /// Clears any stale mesh and records a mesh error message.
    pub fn set_mesh_error(&mut self, err: impl Into<String>) {
        self.model = None;
        self.mesh = None;
        self.view = None;
        self.mesh_gen = next_gen();
        self.mesh_error = Some(err.into());
    }

    /// Clears any loaded model, mesh, view, and mesh error.
    pub fn clear_mesh(&mut self) {
        self.model = None;
        self.mesh = None;
        self.view = None;
        self.mesh_gen = next_gen();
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

/// Which complex/scalar component a flattened field entry represents.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FieldPart {
    Mag,
    Re,
    Im,
}

/// How discontinuous derived fields (e.g. normal `E` across a dielectric wall) are shown at material interfaces.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum BoundaryDisplayMode {
    #[default]
    None,
    PerMaterial,
    Smoothed,
}

fn is_discontinuous_field(family: &str, name: &str) -> bool {
    let bare = name
        .strip_prefix("Re ")
        .or_else(|| name.strip_prefix("Im "))
        .unwrap_or(name);
    matches!(family, "E" | "D" | "H" | "B" | "J" | "q" | "S")
        || matches!(
            bare,
            "|E|"
                | "|Exz|"
                | "|Ey|"
                | "|D|"
                | "|H|"
                | "|B|"
                | "|J|"
                | "|q|"
                | "|S|"
                | "von Mises"
                | "Q_opt"
                | "Q_joule"
                | "Sxx"
                | "Syy"
                | "Szz"
                | "Sxy"
                | "Syz"
                | "Sxz"
                | "Srr"
                | "Srz"
                | "Stt"
        )
        || bare.contains("stress")
        || bare.contains("flux")
}

/// Where a `ResultView` came from: either the engine's live solution or a non-mutating sweep/run preview.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub enum ResultOrigin {
    #[default]
    Live,
    Preview {
        label: String,
        run_id: Option<String>,
    },
}

#[derive(Clone, Debug)]
enum ViewFieldSource {
    Result {
        result: Arc<SolveResult>,
        sol_idx: usize,
        raw_field_idx: usize,
        /// `None` for scalar fields (`f.values`) or vector norms (`|f|`); `Some(j)` for component `j`.
        component_idx: Option<usize>,
    },
    Projected,
}

/// A field in the flat form the window reads: scalars keep their name, a vector `E` is `|E|`, `Ex`, `Ez`.
#[derive(Clone, Debug)]
pub struct ViewField {
    pub name: String,
    pub unit: String,
    pub family: String,
    pub component: String,
    pub part: FieldPart,
    pub imag_pair: Option<usize>,
    source: ViewFieldSource,
    values: std::sync::OnceLock<Vec<f64>>,
    /// Per-material values indexed directly by display vertex (`display.dofs` / `point_label`), preserving jumps.
    split_values: Option<Vec<f64>>,
    /// True when this field has un-averaged per-cell source backing.
    pub has_cell_source: bool,
}

impl ViewField {
    fn from_result(
        name: String,
        unit: String,
        result: Arc<SolveResult>,
        sol_idx: usize,
        raw_field_idx: usize,
        component_idx: Option<usize>,
    ) -> Self {
        let (family, component, part) = classify_field_name(&name);
        Self {
            name,
            unit,
            family,
            component,
            part,
            imag_pair: None,
            source: ViewFieldSource::Result {
                result,
                sol_idx,
                raw_field_idx,
                component_idx,
            },
            values: std::sync::OnceLock::new(),
            split_values: None,
            has_cell_source: false,
        }
    }

    fn projected(name: String, unit: String, vals: Vec<f64>) -> Self {
        let (family, component, part) = classify_field_name(&name);
        let lock = std::sync::OnceLock::new();
        let _ = lock.set(vals);
        Self {
            name,
            unit,
            family,
            component,
            part,
            imag_pair: None,
            source: ViewFieldSource::Projected,
            values: lock,
            split_values: None,
            has_cell_source: false,
        }
    }

    /// DOF count without forcing eager vector norm/component materialization on unviewed fields.
    pub(crate) fn len_hint(&self) -> usize {
        match &self.source {
            ViewFieldSource::Projected => self.values.get().map_or(0, Vec::len),
            ViewFieldSource::Result {
                result,
                sol_idx,
                raw_field_idx,
                ..
            } => {
                let f = &result.solutions[*sol_idx].fields[*raw_field_idx];
                if f.components.is_empty() {
                    f.values.len()
                } else {
                    f.values.len() / f.components.len()
                }
            }
        }
    }

    /// Field values on the solution DOFs. Scalar fields borrow directly from `SolveResult`;
    /// vector norms and individual components are materialized lazily once on first read.
    pub fn values(&self) -> &[f64] {
        match &self.source {
            ViewFieldSource::Projected => self.values.get().map(Vec::as_slice).unwrap_or(&[]),
            ViewFieldSource::Result {
                result,
                sol_idx,
                raw_field_idx,
                component_idx,
            } => {
                let f = &result.solutions[*sol_idx].fields[*raw_field_idx];
                if f.components.is_empty() && component_idx.is_none() {
                    return &f.values;
                }
                self.values.get_or_init(|| {
                    if f.components.is_empty() {
                        f.values.clone()
                    } else if let Some(j) = *component_idx {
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
    /// imaginary displacement per dof (`dim` values each) materialized lazily for complex modes
    disp_im: std::sync::OnceLock<Option<Vec<f64>>>,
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

    /// Imaginary part of displacement per dof (`dim` values each) for complex-valued modes/driven solves.
    pub fn disp_im(&self) -> Option<&[f64]> {
        self.disp_im
            .get_or_init(|| {
                let axes: &[&str] = if self.dim == 3 {
                    &["x", "y", "z"]
                } else {
                    &["x", "z"]
                };
                let comps: Vec<&[f64]> = axes
                    .iter()
                    .filter_map(|ax| {
                        self.fields
                            .iter()
                            .find(|f| {
                                f.family == "u" && f.component == *ax && f.part == FieldPart::Im
                            })
                            .map(ViewField::values)
                    })
                    .collect();
                if comps.len() != axes.len() {
                    return None;
                }
                let n = comps.first()?.len();
                let mut d = vec![0.0; n * self.dim];
                for (k, c) in comps.iter().enumerate() {
                    if c.len() != n {
                        return None;
                    }
                    for i in 0..n {
                        d[i * self.dim + k] = c[i];
                    }
                }
                Some(d)
            })
            .as_deref()
    }

    /// True if this solution carries any imaginary displacement component (`Im ux`, `Im uy`, `Im uz`).
    pub fn has_complex_disp(&self) -> bool {
        self.fields
            .iter()
            .any(|f| f.family == "u" && f.part == FieldPart::Im)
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
    if !has_disp_in_solution(s, dim) {
        return None;
    }
    let mut maxd = 0.0f64;
    let mut found = false;
    if let Some(u) = s.field("u") {
        found = true;
        maxd = u.values.iter().fold(maxd, |m, x| m.max(x.abs()));
    }
    if let Some(mag) = s.field("|u|") {
        found = true;
        maxd = mag.values.iter().fold(maxd, |m, x| m.max(x.abs()));
    }
    // Include out-of-plane `uy` as well as `ux`/`uz` in 2D so pure twisting modes set a unit scale
    // instead of dividing by in-plane rounding noise (`V2`).
    for name in ["Re ux", "Re uy", "Re uz", "Im ux", "Im uy", "Im uz"] {
        if let Some(f) = s.field(name) {
            found = true;
            maxd = f.values.iter().fold(maxd, |m, x| m.max(x.abs()));
        }
    }
    found.then_some(maxd)
}

fn classify_field_name(name: &str) -> (String, String, FieldPart) {
    let (part, rest) = if let Some(s) = name.strip_prefix("Re ") {
        (FieldPart::Re, s)
    } else if let Some(s) = name.strip_prefix("Im ") {
        (FieldPart::Im, s)
    } else {
        (FieldPart::Mag, name)
    };
    if let Some(inner) = rest.strip_prefix('|').and_then(|s| s.strip_suffix('|')) {
        return (inner.to_string(), "|·|".to_string(), part);
    }
    if let Some(comp) = rest.strip_suffix(['x', 'y', 'z']).and_then(|fam| {
        let valid_fam =
            fam.len() == 1 || (fam.len() == 2 && fam.chars().all(|c| c.is_ascii_uppercase()));
        if valid_fam {
            let c = &rest[fam.len()..];
            Some((fam.to_string(), c.to_string()))
        } else {
            None
        }
    }) {
        return (comp.0, comp.1, part);
    }
    (rest.to_string(), rest.to_string(), part)
}

fn prolong_p1_to_p2(mesh: &MixedDiscretisation, mut p1: Vec<f64>) -> Vec<f64> {
    let nv = mesh.n_points();
    if p1.len() < nv {
        return p1;
    }
    p1.resize(nv + mesh.edges.len(), 0.0);
    for (edge_idx, &(a, b)) in mesh.edges.iter().enumerate() {
        p1[nv + edge_idx] = 0.5 * (p1[a as usize] + p1[b as usize]);
    }
    p1
}

fn project_cell_component(
    mesh: &MixedDiscretisation,
    vals: &[f64],
    cf_order: usize,
    cf_space: LagrangeSpace,
    disp_order: usize,
) -> Vec<f64> {
    let nodal = node_average_mixed(mesh, vals, 1, cf_space);
    if cf_order == 1 && disp_order == 2 {
        prolong_p1_to_p2(mesh, nodal)
    } else {
        nodal
    }
}

fn link_imag_pairs(fields: &mut [ViewField]) {
    for i in 0..fields.len() {
        if fields[i].part != FieldPart::Re {
            continue;
        }
        let pair = (0..fields.len()).find(|&j| {
            fields[j].part == FieldPart::Im
                && fields[j].family == fields[i].family
                && fields[j].component == fields[i].component
                && fields[j].len_hint() == fields[i].len_hint()
        });
        fields[i].imag_pair = pair;
    }
}

fn synthesize_projected_norms(fields: &mut Vec<ViewField>, min_dofs: usize) {
    let mut families: Vec<(String, String, usize)> = Vec::new();
    for (idx, f) in fields.iter().enumerate() {
        if matches!(f.component.as_str(), "x" | "y" | "z")
            && !families.iter().any(|(fam, _, _)| fam == &f.family)
        {
            families.push((f.family.clone(), f.unit.clone(), idx));
        }
    }
    let mut offset = 0usize;
    for (fam, unit, first_idx) in families {
        let mag_name = format!("|{fam}|");
        if fields.iter().any(|f| f.name == mag_name) {
            continue;
        }
        let mut comp_sq: Option<Vec<f64>> = None;
        let mut comp_count = 0usize;
        for axis in ["x", "y", "z"] {
            let Some(base_f) = fields
                .iter()
                .find(|f| f.family == fam && f.component == axis && f.part != FieldPart::Im)
            else {
                continue;
            };
            let n = base_f.len_hint();
            if n < min_dofs {
                continue;
            }
            let base_vals = base_f.values();
            let im_f = fields.iter().find(|f| {
                f.family == fam
                    && f.component == axis
                    && f.part == FieldPart::Im
                    && f.len_hint() == n
            });
            let im_vals = im_f.map(ViewField::values);
            let acc = comp_sq.get_or_insert_with(|| vec![0.0; n]);
            if acc.len() != n {
                continue;
            }
            comp_count += 1;
            for (k, slot) in acc.iter_mut().enumerate() {
                let re = base_vals[k];
                let im = im_vals.map_or(0.0, |imv| imv[k]);
                *slot += re * re + im * im;
            }
        }
        if comp_count >= 2 {
            if let Some(mut sq) = comp_sq {
                for v in &mut sq {
                    *v = v.sqrt();
                }
                fields.insert(
                    first_idx + offset,
                    ViewField::projected(mag_name, unit.clone(), sq),
                );
                offset += 1;
            }
        }
        if fam == "E" && !fields.iter().any(|f| f.name == "|Exz|") {
            let get_pair = |axis: &str| {
                let re_f = fields
                    .iter()
                    .find(|f| f.family == "E" && f.component == axis && f.part != FieldPart::Im)?;
                let n = re_f.len_hint();
                if n < min_dofs {
                    return None;
                }
                let im_f = fields.iter().find(|f| {
                    f.family == "E"
                        && f.component == axis
                        && f.part == FieldPart::Im
                        && f.len_hint() == n
                });
                Some((re_f.values().to_vec(), im_f.map(|f| f.values().to_vec())))
            };
            if let (Some((rx, ix)), Some((rz, iz))) = (get_pair("x"), get_pair("z")) {
                if rx.len() == rz.len() {
                    let xz: Vec<f64> = (0..rx.len())
                        .map(|k| {
                            let vx = rx[k] * rx[k] + ix.as_ref().map_or(0.0, |v| v[k] * v[k]);
                            let vz = rz[k] * rz[k] + iz.as_ref().map_or(0.0, |v| v[k] * v[k]);
                            (vx + vz).sqrt()
                        })
                        .collect();
                    fields.insert(
                        first_idx + offset,
                        ViewField::projected("|Exz|".into(), unit.clone(), xz),
                    );
                    offset += 1;
                }
            }
        }
    }
    for (target_mag, fam, comp) in [("|Ey|", "E", "y"), ("|uy|", "u", "y"), ("|phi|", "phi", "")] {
        if fields.iter().any(|f| f.name == target_mag) {
            continue;
        }
        let Some(re_idx) = fields
            .iter()
            .position(|f| f.family == fam && f.component == comp && f.part != FieldPart::Im)
        else {
            continue;
        };
        let n = fields[re_idx].len_hint();
        if n < min_dofs {
            continue;
        }
        let Some(im_idx) = fields.iter().position(|f| {
            f.family == fam && f.component == comp && f.part == FieldPart::Im && f.len_hint() == n
        }) else {
            continue;
        };
        let unit = fields[re_idx].unit.clone();
        let mag: Vec<f64> = fields[re_idx]
            .values()
            .iter()
            .zip(fields[im_idx].values())
            .map(|(&r, &i)| r.hypot(i))
            .collect();
        fields.insert(re_idx, ViewField::projected(target_mag.into(), unit, mag));
    }
}

fn attach_split_norms(fields: &mut [ViewField], n_split: usize) {
    let mut updates: Vec<(usize, Vec<f64>)> = Vec::new();
    for (idx, f) in fields.iter().enumerate() {
        if f.split_values.is_some() || !is_discontinuous_field(&f.family, &f.name) {
            continue;
        }
        if f.component == "|·|" {
            let mut acc = vec![0.0; n_split];
            let mut comp_count = 0usize;
            let mut all_split = true;
            for axis in ["x", "y", "z"] {
                let Some(base_f) = fields.iter().find(|g| {
                    g.family == f.family && g.component == axis && g.part != FieldPart::Im
                }) else {
                    continue;
                };
                let Some(sv_re) = base_f
                    .split_values
                    .as_deref()
                    .filter(|v| v.len() == n_split)
                else {
                    all_split = false;
                    break;
                };
                let sv_im = base_f
                    .imag_pair
                    .and_then(|j| fields.get(j))
                    .and_then(|g| g.split_values.as_deref())
                    .filter(|v| v.len() == n_split);
                comp_count += 1;
                for (k, slot) in acc.iter_mut().enumerate() {
                    let re = sv_re[k];
                    let im = sv_im.map_or(0.0, |v| v[k]);
                    *slot += re * re + im * im;
                }
            }
            if all_split && comp_count >= 2 {
                for v in &mut acc {
                    *v = v.sqrt();
                }
                updates.push((idx, acc));
            }
        } else if f.name == "|Exz|" {
            let pair_of = |axis: &str| {
                let re_f = fields
                    .iter()
                    .find(|g| g.family == "E" && g.component == axis && g.part != FieldPart::Im)?;
                let re_sv = re_f
                    .split_values
                    .as_deref()
                    .filter(|v| v.len() == n_split)?;
                let im_sv = re_f
                    .imag_pair
                    .and_then(|j| fields.get(j))
                    .and_then(|g| g.split_values.as_deref())
                    .filter(|v| v.len() == n_split);
                Some((re_sv, im_sv))
            };
            if let (Some((rx, ix)), Some((rz, iz))) = (pair_of("x"), pair_of("z")) {
                let xz = (0..n_split)
                    .map(|k| {
                        let vx = rx[k] * rx[k] + ix.map_or(0.0, |v| v[k] * v[k]);
                        let vz = rz[k] * rz[k] + iz.map_or(0.0, |v| v[k] * v[k]);
                        (vx + vz).sqrt()
                    })
                    .collect();
                updates.push((idx, xz));
            }
        } else if matches!(f.name.as_str(), "|Ey|") {
            if let Some(re_f) = fields
                .iter()
                .find(|g| g.family == "E" && g.component == "y" && g.part != FieldPart::Im)
            {
                if let Some(re_sv) = re_f.split_values.as_deref().filter(|v| v.len() == n_split) {
                    let im_sv = re_f
                        .imag_pair
                        .and_then(|j| fields.get(j))
                        .and_then(|g| g.split_values.as_deref())
                        .filter(|v| v.len() == n_split);
                    let mag = (0..n_split)
                        .map(|k| re_sv[k].hypot(im_sv.map_or(0.0, |v| v[k])))
                        .collect();
                    updates.push((idx, mag));
                }
            }
        }
    }
    for (idx, sv) in updates {
        fields[idx].split_values = Some(sv);
        fields[idx].has_cell_source = true;
    }
}

fn view_solution(
    mesh: &MixedDiscretisation,
    result: &Arc<SolveResult>,
    sol_idx: usize,
    disp_order: usize,
    split: &SplitDisplay,
) -> ViewSolution {
    let study = result.study.as_str();
    let dim = result.dim as usize;
    let result_order = result.order.clamp(1, 2);
    let split_dofs = &split.display.dofs;
    let split_labels = &split.point_label;
    let split_boundaries = split.has_material_boundaries;
    let s = &result.solutions[sol_idx];
    let mut fields: Vec<ViewField> = Vec::new();
    for (raw_field_idx, f) in s.fields.iter().enumerate() {
        if f.components.is_empty() {
            fields.push(ViewField::from_result(
                f.name.clone(),
                f.unit.clone(),
                Arc::clone(result),
                sol_idx,
                raw_field_idx,
                None,
            ));
        } else {
            fields.push(ViewField::from_result(
                format!("|{}|", f.name),
                f.unit.clone(),
                Arc::clone(result),
                sol_idx,
                raw_field_idx,
                None,
            ));
            for (j, comp_name) in f.components.iter().enumerate() {
                fields.push(ViewField::from_result(
                    format!("{}{}", f.name, comp_name),
                    f.unit.clone(),
                    Arc::clone(result),
                    sol_idx,
                    raw_field_idx,
                    Some(j),
                ));
            }
        }
    }

    let min_dofs = mesh.n_dofs_lagrange(disp_order);
    let nc = mesh.n_cells();
    for cf in &s.cell_fields {
        let cf_order = cf.effective_order(result_order);
        let cf_space = mixed_lagrange_space_for_stride(mesh, cf_order, cf.nloc);
        if nc == 0
            || cf.nloc == 0
            || cf.nloc != mesh.max_lagrange_nloc(cf_space)
            || cf.re.len() != nc * cf.nloc
        {
            continue;
        }
        let has_im = !cf.im.is_empty() && cf.im.len() == nc * cf.nloc;
        let push_if_absent = |fields: &mut Vec<ViewField>, name: String, raw: &[f64]| {
            if fields.iter().any(|f| f.name == name) {
                return;
            }
            let values = project_cell_component(mesh, raw, cf_order, cf_space, disp_order);
            if values.len() < min_dofs {
                return;
            }
            fields.push(ViewField::projected(name, cf.unit.clone(), values));
        };

        if cf.name.starts_with("Re ") || cf.name.starts_with("Im ") {
            push_if_absent(&mut fields, cf.name.clone(), &cf.re);
        } else if has_im {
            let re_name = format!("Re {}", cf.name);
            let im_name = format!("Im {}", cf.name);
            if !fields
                .iter()
                .any(|f| f.name == re_name || f.name == cf.name)
            {
                push_if_absent(&mut fields, re_name, &cf.re);
            }
            push_if_absent(&mut fields, im_name, &cf.im);
        } else if !fields
            .iter()
            .any(|f| f.name == cf.name || f.name == format!("Re {}", cf.name))
        {
            push_if_absent(&mut fields, cf.name.clone(), &cf.re);
        }

        if split_boundaries {
            let (cf_fam, _, _) = classify_field_name(&cf.name);
            if is_discontinuous_field(&cf_fam, &cf.name) {
                let attach_split = |fields: &mut [ViewField], idx: usize, raw: &[f64]| {
                    let sv = node_average_mixed_split(
                        mesh,
                        raw,
                        cf_order,
                        cf_space,
                        disp_order,
                        split_dofs,
                        split_labels,
                    );
                    fields[idx].split_values = Some(sv);
                    fields[idx].has_cell_source = true;
                };
                if cf.name.starts_with("Re ") || cf.name.starts_with("Im ") {
                    if let Some(idx) = fields.iter().position(|f| f.name == cf.name) {
                        attach_split(&mut fields, idx, &cf.re);
                    }
                } else if has_im {
                    let re_name = format!("Re {}", cf.name);
                    let im_name = format!("Im {}", cf.name);
                    if let Some(idx) = fields
                        .iter()
                        .position(|f| f.name == re_name || f.name == cf.name)
                    {
                        attach_split(&mut fields, idx, &cf.re);
                    }
                    if let Some(idx) = fields.iter().position(|f| f.name == im_name) {
                        attach_split(&mut fields, idx, &cf.im);
                    }
                } else if let Some(idx) = fields
                    .iter()
                    .position(|f| f.name == cf.name || f.name == format!("Re {}", cf.name))
                {
                    attach_split(&mut fields, idx, &cf.re);
                }
            }
        }
    }

    synthesize_projected_norms(&mut fields, min_dofs);
    link_imag_pairs(&mut fields);
    if split_boundaries {
        attach_split_norms(&mut fields, split_dofs.len());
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
        disp_im: std::sync::OnceLock::new(),
    }
}

/// Cached evaluated field values `(sol_idx, field_idx, phase_bits, smooth_boundaries, values)`.
pub type ValuesCache = Option<(usize, usize, u32, bool, Arc<Vec<f32>>)>;

/// One result on display, with the plot settings.
pub struct ResultView {
    pub name: String,
    /// the code of the physics that made it (`ems`), absent for a file that was opened
    pub physics: Option<String>,
    pub result: Arc<SolveResult>,
    pub sols: Vec<ViewSolution>,
    pub has_disp: bool,
    pub display: Display,
    /// True when surface DOFs split across material boundaries (`V7`).
    pub has_material_boundaries: bool,
    /// False (default): plot per-material cell projections keeping interface jumps; true: global nodal smooth.
    pub smooth_boundaries: bool,
    pub sol: usize,
    pub field: usize,
    pub phase_rad: f32,
    pub origin: ResultOrigin,
    pub manual_range: Option<(f32, f32)>,
    pub warp: f32,
    pub auto_warp: f32,
    /// Per-solution auto deformation scales computed independently per mode (`V2`).
    pub sol_auto_warps: Vec<f32>,
    /// Tracks whether the active `warp` follows `auto_warp` automatically when switching modes.
    pub warp_is_auto: bool,
    last_warp_sol: usize,
    pub result_gen: u64,
    pub values_gen: u64,
    pub disp_gen: u64,
    pub values_cache: ValuesCache,
    pub disp_cache: Option<(usize, u32, Arc<Vec<f32>>)>,
    heat_undershoot: std::sync::OnceLock<Option<(f64, f64)>>,
    /// polarization of the modes (Stokes parameters, Poincare sphere); an analysis is computed from a result, it is not part of it
    pub analysis: Option<ModeAnalysis>,
    /// time/mode stepping playback state
    pub playing: bool,
    pub last_step: Option<std::time::Instant>,
    /// smooth harmonic phase `φ` animation playback state (`V11`)
    pub phase_playing: bool,
    pub last_phase_step: Option<std::time::Instant>,
    /// 3D clip plane axis (`0=X, 1=Y, 2=Z`)
    pub clip_axis: Option<u8>,
    /// normalized bounding-box clip fraction (`0.0..=1.0`)
    pub clip_offset: f32,
    pub clip_invert: bool,
    /// surface opacity (`0.0..=1.0`, default `1.0`)
    pub surface_alpha: f32,
    /// draw undeformed wireframe outline beneath deformed field
    pub show_undeformed: bool,
    /// `Study::Driven` S-parameter plot mode (`false` = `|S_ij|` dB, `true` = phase deg) and optional `(i, j)` filter
    pub sparam_phase: bool,
    pub sparam_pair: Option<(usize, usize)>,
}

impl ResultView {
    pub fn new(
        name: String,
        physics: Option<String>,
        result: Arc<SolveResult>,
        mesh: &MixedDiscretisation,
    ) -> Self {
        let dim = result.dim as usize;
        let disp_order = result.field_sample_order();
        let split = Display::from_mixed_split(mesh, disp_order);
        let has_material_boundaries = split.has_material_boundaries;
        let sols: Vec<ViewSolution> = (0..result.solutions.len())
            .map(|sol_idx| view_solution(mesh, &result, sol_idx, disp_order, &split))
            .collect();
        let display = split.display;
        // Per-mode auto deformation scale so the largest displacement (including `uy`) is 10–20 % of the model size (`V2`).
        let (lo, hi) = bbox_of(&display);
        let size = (0..dim).map(|k| (hi[k] - lo[k]) as f64).fold(0.0, f64::max);
        let factor = if sols.len() > 1 { 0.2 } else { 0.1 };
        let sol_auto_warps: Vec<f32> = result
            .solutions
            .iter()
            .map(|s| {
                max_disp_abs_in_solution(s, dim)
                    .filter(|&maxd| maxd > 0.0 && size > 0.0)
                    .map_or(0.0, |maxd| (factor * size / maxd) as f32)
            })
            .collect();
        let auto_warp = sol_auto_warps.first().copied().unwrap_or(0.0);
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
            has_material_boundaries,
            smooth_boundaries: false,
            sol: 0,
            field,
            phase_rad: 0.0,
            origin: ResultOrigin::Live,
            manual_range: None,
            warp: if has_disp { auto_warp } else { 0.0 },
            auto_warp,
            sol_auto_warps,
            warp_is_auto: true,
            last_warp_sol: 0,
            result_gen: next_gen(),
            values_gen: next_gen(),
            disp_gen: next_gen(),
            values_cache: None,
            disp_cache: None,
            heat_undershoot: std::sync::OnceLock::new(),
            analysis: None,
            playing: false,
            last_step: None,
            phase_playing: false,
            last_phase_step: None,
            clip_axis: None,
            clip_offset: 1.0,
            clip_invert: false,
            surface_alpha: 1.0,
            show_undeformed: false,
            sparam_phase: false,
            sparam_pair: None,
        }
    }

    /// Selects a solution index and updates caches and per-mode deformation scale (`V2`).
    pub fn set_sol(&mut self, sol: usize) {
        if self.sols.is_empty() {
            return;
        }
        let target = sol.min(self.sols.len() - 1);
        if self.sol != target {
            self.sol = target;
            self.values_cache = None;
            self.disp_cache = None;
        }
        self.sync_sol_warp();
    }

    /// Keeps `auto_warp` (and `warp` when `warp_is_auto`) aligned with `self.sol`.
    pub fn sync_sol_warp(&mut self) {
        if self.sols.is_empty() {
            return;
        }
        let sol = self.sol.min(self.sols.len() - 1);
        if self.last_warp_sol != sol {
            self.last_warp_sol = sol;
            self.auto_warp = self.sol_auto_warps.get(sol).copied().unwrap_or(0.0);
            if self.warp_is_auto {
                self.warp = if self.sols[sol].has_disp {
                    self.auto_warp
                } else {
                    0.0
                };
            }
            self.disp_cache = None;
        }
    }

    /// True when eigenvectors/modes are unit-normalized (`a.u.`) rather than physical metres (`V10`).
    pub fn is_unscaled_eigenmode(&self) -> bool {
        if matches!(
            self.result.study.as_str(),
            "eigenfrequency"
                | "axisymmetric_eigenfrequency"
                | "modes"
                | "axisymmetric_modes"
                | "bloch"
                | "modal"
                | "eigenmode"
        ) {
            return true;
        }
        self.sols
            .get(self.sol.min(self.sols.len().saturating_sub(1)))
            .and_then(|s| {
                s.fields
                    .iter()
                    .find(|f| matches!(f.name.as_str(), "u" | "|u|" | "Re ux"))
            })
            .is_some_and(|f| f.unit == "a.u." || f.unit.is_empty())
    }

    /// True when harmonic phase `φ` animates either the active complex field or the active displacement mode (`V11`).
    pub fn supports_harmonic_phase(&self) -> bool {
        let Some(s) = self
            .sols
            .get(self.sol.min(self.sols.len().saturating_sub(1)))
        else {
            return false;
        };
        let cur_paired = s
            .fields
            .get(self.field.min(s.fields.len().saturating_sub(1)))
            .is_some_and(|f| f.imag_pair.is_some());
        cur_paired
            || (s.has_disp
                && (self.is_unscaled_eigenmode()
                    || s.has_complex_disp()
                    || matches!(
                        self.result.study.as_str(),
                        "driven" | "frequency_response" | "harmonic"
                    )))
    }

    /// True when the active solution carries per-material split discontinuous fields (`V7`).
    pub fn current_solution_has_split_fields(&self) -> bool {
        if !self.has_material_boundaries {
            return false;
        }
        self.sols
            .get(self.sol.min(self.sols.len().saturating_sub(1)))
            .is_some_and(|s| s.fields.iter().any(|f| f.split_values.is_some()))
    }

    /// Boundary indicator badge shown below the viewport colorbar (`V7`).
    pub fn boundary_display_mode(&self) -> BoundaryDisplayMode {
        if !self.has_material_boundaries {
            return BoundaryDisplayMode::None;
        }
        let Some(s) = self
            .sols
            .get(self.sol.min(self.sols.len().saturating_sub(1)))
        else {
            return BoundaryDisplayMode::None;
        };
        let Some(f) = s
            .fields
            .get(self.field.min(s.fields.len().saturating_sub(1)))
        else {
            return BoundaryDisplayMode::None;
        };
        if f.split_values.is_some() {
            if self.smooth_boundaries {
                BoundaryDisplayMode::Smoothed
            } else {
                BoundaryDisplayMode::PerMaterial
            }
        } else if is_discontinuous_field(&f.family, &f.name) {
            BoundaryDisplayMode::Smoothed
        } else {
            BoundaryDisplayMode::None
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

    pub fn is_preview(&self) -> bool {
        matches!(self.origin, ResultOrigin::Preview { .. })
    }

    pub fn preview_label(&self) -> Option<&str> {
        match &self.origin {
            ResultOrigin::Preview { label, .. } => Some(label.as_str()),
            ResultOrigin::Live => None,
        }
    }

    /// Evaluates the currently selected field at display nodes, applying harmonic phase `cos(φ)*Re - sin(φ)*Im` when paired
    /// (and instantaneous `|Re(u·e^{iφ})|` for `|u|`), while keeping per-material jumps when `smooth_boundaries` is false (`V7`, `V11`).
    pub fn field_values(&mut self) -> Arc<Vec<f32>> {
        if self.sols.is_empty() {
            return Arc::new(Vec::new());
        }
        let sol = self.sol.min(self.sols.len() - 1);
        let nf = self.sols[sol].fields.len();
        if nf == 0 {
            return Arc::new(Vec::new());
        }
        let field = self.field.min(nf - 1);
        let phase_bits = self.phase_rad.to_bits();
        let smooth_flag = self.smooth_boundaries;
        if let Some((s, f, pb, sm, v)) = &self.values_cache {
            if *s == sol && *f == field && *pb == phase_bits && *sm == smooth_flag {
                return v.clone();
            }
        }
        let use_split = self.has_material_boundaries && !smooth_flag;
        let phased_u_mag = {
            let s = &self.sols[sol];
            s.fields[field].name == "|u|"
                && self.phase_rad.abs() > 1e-6
                && self.supports_harmonic_phase()
        };
        let s = &self.sols[sol];
        let re_f = &s.fields[field];
        let v = if phased_u_mag {
            let (sin_p, cos_p) = (self.phase_rad.sin() as f64, self.phase_rad.cos() as f64);
            let comp_pairs: Vec<(&[f64], Option<&[f64]>)> = ["x", "y", "z"]
                .iter()
                .filter_map(|ax| {
                    let cf = s.fields.iter().find(|f| {
                        f.family == "u" && f.component == *ax && f.part != FieldPart::Im
                    })?;
                    let im = cf
                        .imag_pair
                        .and_then(|j| s.fields.get(j))
                        .map(ViewField::values);
                    Some((cf.values(), im))
                })
                .collect();
            if !comp_pairs.is_empty() {
                let picked: Vec<f32> = self
                    .display
                    .dofs
                    .iter()
                    .map(|&d| {
                        let sq: f64 = comp_pairs
                            .iter()
                            .map(|(rv, iv)| {
                                let r = rv.get(d).copied().unwrap_or(0.0);
                                let im = iv.and_then(|v| v.get(d).copied()).unwrap_or(0.0);
                                let inst = cos_p * r - sin_p * im;
                                inst * inst
                            })
                            .sum();
                        sq.sqrt() as f32
                    })
                    .collect();
                Arc::new(picked)
            } else {
                let vals = re_f.values();
                let picked: Vec<f32> = self
                    .display
                    .dofs
                    .iter()
                    .map(|&d| (cos_p.abs() * vals.get(d).copied().unwrap_or(0.0)) as f32)
                    .collect();
                Arc::new(picked)
            }
        } else if use_split
            && re_f
                .split_values
                .as_ref()
                .is_some_and(|sv| sv.len() == self.display.dofs.len())
        {
            let re_sv = re_f.split_values.as_deref().unwrap();
            if self.phase_rad.abs() > 1e-6 {
                if let Some(im_f) = re_f.imag_pair.and_then(|j| s.fields.get(j)) {
                    let (sin_p, cos_p) = (self.phase_rad.sin() as f64, self.phase_rad.cos() as f64);
                    let im_sv = im_f
                        .split_values
                        .as_deref()
                        .filter(|v| v.len() == self.display.dofs.len());
                    let im_global = im_f.values();
                    let picked: Vec<f32> = (0..self.display.dofs.len())
                        .map(|pt| {
                            let r = re_sv[pt];
                            let im = im_sv.map(|v| v[pt]).unwrap_or_else(|| {
                                im_global.get(self.display.dofs[pt]).copied().unwrap_or(0.0)
                            });
                            (cos_p * r - sin_p * im) as f32
                        })
                        .collect();
                    Arc::new(picked)
                } else {
                    Arc::new(re_sv.iter().map(|&x| x as f32).collect())
                }
            } else {
                Arc::new(re_sv.iter().map(|&x| x as f32).collect())
            }
        } else {
            let re_vals = re_f.values();
            if self.phase_rad.abs() > 1e-6 {
                if let Some(im_f) = re_f.imag_pair.and_then(|j| s.fields.get(j)) {
                    let im_vals = im_f.values();
                    let (sin_p, cos_p) = (self.phase_rad.sin() as f64, self.phase_rad.cos() as f64);
                    let picked: Vec<f32> = self
                        .display
                        .dofs
                        .iter()
                        .map(|&d| {
                            let r = re_vals.get(d).copied().unwrap_or(0.0);
                            let im = im_vals.get(d).copied().unwrap_or(0.0);
                            (cos_p * r - sin_p * im) as f32
                        })
                        .collect();
                    Arc::new(picked)
                } else {
                    Arc::new(self.display.pick(re_vals))
                }
            } else {
                Arc::new(self.display.pick(re_vals))
            }
        };
        self.values_gen = next_gen();
        self.values_cache = Some((sol, field, phase_bits, smooth_flag, v.clone()));
        v
    }

    /// Evaluates P1 vertex values for 3D interior cutting/slicing with the same harmonic phase evaluation as `field_values`.
    pub fn vertex_slice_values(&self, mesh_n_points: usize) -> Option<Arc<Vec<f32>>> {
        if mesh_n_points == 0 {
            return None;
        }
        let sol = self.sol.min(self.sols.len().saturating_sub(1));
        let s = self.sols.get(sol)?;
        let re_f = s.fields.get(self.field)?;
        let re_vals = re_f.values();
        if re_vals.len() < mesh_n_points {
            return None;
        }
        if self.phase_rad.abs() > 1e-6 {
            if let Some(im_f) = re_f
                .imag_pair
                .and_then(|j| s.fields.get(j))
                .filter(|im| im.len_hint() >= mesh_n_points)
            {
                let im_vals = im_f.values();
                let (sin_p, cos_p) = (self.phase_rad.sin() as f64, self.phase_rad.cos() as f64);
                return Some(Arc::new(
                    (0..mesh_n_points)
                        .map(|k| (cos_p * re_vals[k] - sin_p * im_vals[k]) as f32)
                        .collect(),
                ));
            }
        }
        Some(Arc::new(
            re_vals[..mesh_n_points].iter().map(|&x| x as f32).collect(),
        ))
    }

    /// Displacement of each display point (3 values each) of the current solution at `self.phase_rad` (`cos(φ)*Re - sin(φ)*Im`, `V11`).
    pub fn displacement(&mut self) -> Option<Arc<Vec<f32>>> {
        if self.sols.is_empty() {
            return None;
        }
        self.sync_sol_warp();
        let sol = self.sol.min(self.sols.len() - 1);
        let apply_phase = self.phase_rad.abs() > 1e-6 && self.supports_harmonic_phase();
        let phase_bits = if apply_phase {
            self.phase_rad.to_bits()
        } else {
            0
        };
        if let Some((s, pb, v)) = &self.disp_cache {
            if *s == sol && *pb == phase_bits {
                return Some(v.clone());
            }
        }
        let d_re = self.sols[sol].disp()?;
        let d_im = apply_phase.then(|| self.sols[sol].disp_im()).flatten();
        let dim = self.result.dim as usize;
        let mut out = vec![0f32; self.display.dofs.len() * 3];
        if apply_phase {
            let (sin_p, cos_p) = (self.phase_rad.sin() as f64, self.phase_rad.cos() as f64);
            for (i, &dof) in self.display.dofs.iter().enumerate() {
                for k in 0..dim {
                    let re = d_re[dof * dim + k];
                    let im = d_im.map_or(0.0, |v| v[dof * dim + k]);
                    out[3 * i + k] = (cos_p * re - sin_p * im) as f32;
                }
            }
        } else {
            for (i, &dof) in self.display.dofs.iter().enumerate() {
                for k in 0..dim {
                    out[3 * i + k] = d_re[dof * dim + k] as f32;
                }
            }
        }
        let v = Arc::new(out);
        self.disp_gen = next_gen();
        self.disp_cache = Some((sol, phase_bits, v.clone()));
        Some(v)
    }

    pub fn range(&mut self) -> (f32, f32) {
        if let Some(r) = self.manual_range {
            return r;
        }
        if !self.sols.is_empty() && self.phase_rad.abs() > 1e-6 {
            let sol = self.sol.min(self.sols.len() - 1);
            let supports_phase = self.supports_harmonic_phase();
            let s = &self.sols[sol];
            let fidx = self.field.min(s.fields.len().saturating_sub(1));
            if let Some(re_f) = s.fields.get(fidx) {
                if re_f.name == "|u|" && supports_phase {
                    let vals = re_f.values();
                    let max_mag = self
                        .display
                        .dofs
                        .iter()
                        .map(|&d| vals.get(d).copied().unwrap_or(0.0).abs())
                        .fold(0.0f64, f64::max);
                    if max_mag.is_finite() && max_mag > 0.0 {
                        return (0.0, max_mag as f32);
                    }
                }
                if let Some(im_f) = re_f.imag_pair.and_then(|j| s.fields.get(j)) {
                    let use_split = self.has_material_boundaries && !self.smooth_boundaries;
                    let max_mag = if use_split
                        && re_f
                            .split_values
                            .as_ref()
                            .is_some_and(|v| v.len() == self.display.dofs.len())
                    {
                        let re_sv = re_f.split_values.as_deref().unwrap();
                        let im_sv = im_f
                            .split_values
                            .as_deref()
                            .filter(|v| v.len() == self.display.dofs.len());
                        let im_global = im_f.values();
                        (0..self.display.dofs.len())
                            .map(|pt| {
                                let r = re_sv[pt];
                                let im = im_sv.map(|v| v[pt]).unwrap_or_else(|| {
                                    im_global.get(self.display.dofs[pt]).copied().unwrap_or(0.0)
                                });
                                r.hypot(im)
                            })
                            .fold(0.0f64, f64::max)
                    } else {
                        let re_vals = re_f.values();
                        let im_vals = im_f.values();
                        self.display
                            .dofs
                            .iter()
                            .map(|&d| {
                                let r = re_vals.get(d).copied().unwrap_or(0.0);
                                let im = im_vals.get(d).copied().unwrap_or(0.0);
                                r.hypot(im)
                            })
                            .fold(0.0f64, f64::max)
                    };
                    if max_mag.is_finite() && max_mag > 0.0 {
                        let m = max_mag as f32;
                        return (-m, m);
                    }
                }
            }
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

    #[test]
    fn cell_fields_project_with_p1_to_p2_prolongation_and_phase_eval() {
        use nyx_engine::facade::physics::{CellField, Field, Solution};
        use nyx_engine::facade::SimplexMesh;
        let sm = SimplexMesh::new(
            2,
            vec![0.0, 0.0, 1.0, 0.0, 0.0, 1.0],
            vec![0, 1, 2],
            vec![1],
            vec![0, 1, 1, 2, 2, 0],
            vec![1, 1, 1],
        );
        let mesh = MixedDiscretisation::from_simplex_mesh(&sm).unwrap();

        // P2 scalar field `|E|` sets `field_sample_order() == 2` while cell fields remain P1 (`nloc == 3`, `sample_order: Some(1)`).
        let n_p2 = mesh.n_dofs_lagrange(2);
        let e_field = Field::scalar("|E|", "V/m", vec![1.0; n_p2]).with_sample_order(2);
        let cf_hx = CellField {
            name: "Hx".into(),
            unit: "A/m".into(),
            nloc: 3,
            re: vec![2.0, 4.0, 6.0],
            im: vec![8.0, 10.0, 12.0],
            sample_order: Some(1),
        };
        let cf_hy = CellField {
            name: "Hy".into(),
            unit: "A/m".into(),
            nloc: 3,
            re: vec![0.0, 0.0, 0.0],
            im: vec![0.0, 0.0, 0.0],
            sample_order: Some(1),
        };
        let mut result = SolveResult {
            physics: "ems".into(),
            study: "modes".into(),
            order: 2,
            dim: 2,
            dofs: n_p2,
            seconds: 0.01,
            solutions: vec![Solution {
                label: "mode 1".into(),
                fields: vec![e_field],
                value: Some(1.0),
                eigenvalue: Some([2.4, 0.0]),
                cell_fields: vec![cf_hx, cf_hy],
            }],
            ..Default::default()
        };
        result.order = 2;

        let mut rv = ResultView::new("Modes".into(), Some("ems".into()), Arc::new(result), &mesh);
        assert_eq!(rv.display.dofs.len(), n_p2);
        let fields = &rv.sols[0].fields;
        let idx_mag_h = fields
            .iter()
            .position(|f| f.name == "|H|")
            .expect("synthesized |H|");
        let idx_re_hx = fields
            .iter()
            .position(|f| f.name == "Re Hx")
            .expect("projected Re Hx");
        let idx_im_hx = fields
            .iter()
            .position(|f| f.name == "Im Hx")
            .expect("projected Im Hx");
        assert_eq!(fields[idx_re_hx].imag_pair, Some(idx_im_hx));
        assert_eq!(fields[idx_re_hx].values().len(), n_p2);
        // P1->P2 edge midpoint between v0=2.0 and v1=4.0 is 3.0.
        let e01 = mesh
            .edges
            .iter()
            .position(|&e| e == (0, 1) || e == (1, 0))
            .unwrap();
        assert!((fields[idx_re_hx].values()[mesh.n_points() + e01] - 3.0).abs() < 1e-12);
        assert!(fields[idx_mag_h].values()[0] > 0.0);

        // Phase scrubbing at 90 degrees evaluates `cos(90°)*Re - sin(90°)*Im = -Im`.
        rv.field = idx_re_hx;
        rv.phase_rad = std::f32::consts::FRAC_PI_2;
        let vals = rv.field_values();
        let pos_v0 = rv.display.dofs.iter().position(|&d| d == 0).unwrap();
        assert!((vals[pos_v0] - (-8.0)).abs() < 1e-4, "got {}", vals[pos_v0]);
        let (rlo, rhi) = rv.range();
        assert!((rlo + rhi).abs() < 1e-4 && rhi > 12.0);
    }

    #[test]
    fn v2_per_mode_auto_warp_includes_uy_and_updates_on_mode_switch() {
        use nyx_engine::facade::physics::{Field, Solution};
        use nyx_engine::facade::SimplexMesh;
        let mesh = MixedDiscretisation::from_simplex_mesh(&SimplexMesh::new(
            2,
            vec![0.0, 0.0, 1.0, 0.0, 0.0, 1.0],
            vec![0, 1, 2],
            vec![1],
            vec![0, 1, 1, 2, 2, 0],
            vec![1, 1, 1],
        ))
        .unwrap();

        let result = Arc::new(SolveResult {
            physics: "sms".into(),
            study: "axisymmetric_eigenfrequency".into(),
            order: 1,
            dim: 2,
            dofs: 9,
            seconds: 0.01,
            solutions: vec![
                Solution {
                    label: "mode 1".into(),
                    fields: vec![
                        Field::scalar("|u|", "a.u.", vec![1.0, 1.0, 1.0]),
                        Field::scalar("Re ux", "a.u.", vec![2.5e-9, 0.0, -1.0e-9]),
                        Field::scalar("Re uz", "a.u.", vec![1.0e-9, 0.0, 0.0]),
                        Field::scalar("Re uy", "a.u.", vec![0.0, 1.0, 0.5]),
                    ],
                    ..Default::default()
                },
                Solution {
                    label: "mode 2".into(),
                    fields: vec![
                        Field::scalar("|u|", "a.u.", vec![0.5, 0.5, 0.5]),
                        Field::scalar("Re ux", "a.u.", vec![0.5, 0.0, 0.0]),
                        Field::scalar("Re uz", "a.u.", vec![0.0, 0.5, 0.0]),
                        Field::scalar("Re uy", "a.u.", vec![1.0e-12, 0.0, 0.0]),
                    ],
                    ..Default::default()
                },
            ],
            ..Default::default()
        });

        let mut rv = ResultView::new("Modes".into(), Some("sms".into()), result, &mesh);
        assert!(rv.is_unscaled_eigenmode());
        // Mode 1 is pure uy twist: maxd = 1.0 (not 2.5e-9 noise), so auto_warp = 0.2 * 1.0 / 1.0 = 0.2.
        assert!((rv.auto_warp - 0.2).abs() < 1e-6, "got {}", rv.auto_warp);
        assert!((rv.warp - 0.2).abs() < 1e-6);

        // Switching to mode 2 (maxd = 0.5) updates auto_warp to 0.4.
        rv.set_sol(1);
        assert!((rv.auto_warp - 0.4).abs() < 1e-6, "got {}", rv.auto_warp);
        assert!((rv.warp - 0.4).abs() < 1e-6);

        // Manual warp override is preserved across mode switches.
        rv.warp = 0.0;
        rv.warp_is_auto = false;
        rv.set_sol(0);
        assert_eq!(rv.warp, 0.0);
        assert!((rv.auto_warp - 0.2).abs() < 1e-6);
    }

    #[test]
    fn v11_harmonic_phase_moves_displacement_for_complex_and_real_modes() {
        use nyx_engine::facade::physics::{CellField, Field, Solution};
        use nyx_engine::facade::SimplexMesh;
        let mesh = MixedDiscretisation::from_simplex_mesh(&SimplexMesh::new(
            2,
            vec![0.0, 0.0, 1.0, 0.0, 0.0, 1.0],
            vec![0, 1, 2],
            vec![1],
            vec![0, 1, 1, 2, 2, 0],
            vec![1, 1, 1],
        ))
        .unwrap();

        // Mode 1: complex displacement (`Re` + `Im` via cell_fields). Mode 2: real displacement `u`.
        let result = Arc::new(SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            order: 1,
            dim: 2,
            dofs: 6,
            seconds: 0.01,
            solutions: vec![
                Solution {
                    label: "complex mode".into(),
                    fields: vec![
                        Field::scalar("|u|", "a.u.", vec![2.0, 2.0, 2.0]),
                        Field::scalar("Re ux", "a.u.", vec![1.0, 0.0, 0.0]),
                        Field::scalar("Re uz", "a.u.", vec![0.0, 1.0, 0.0]),
                    ],
                    cell_fields: vec![
                        CellField {
                            name: "ux".into(),
                            unit: "a.u.".into(),
                            nloc: 3,
                            re: vec![1.0, 0.0, 0.0],
                            im: vec![2.0, 0.0, 0.0],
                            sample_order: Some(1),
                        },
                        CellField {
                            name: "uz".into(),
                            unit: "a.u.".into(),
                            nloc: 3,
                            re: vec![0.0, 1.0, 0.0],
                            im: vec![0.0, -3.0, 0.0],
                            sample_order: Some(1),
                        },
                    ],
                    ..Default::default()
                },
                Solution {
                    label: "real mode".into(),
                    fields: vec![Field::vector(
                        "u",
                        "a.u.",
                        &["x", "z"],
                        &[vec![1.0, 0.0, 0.0], vec![0.0, 0.5, 0.0]],
                    )],
                    ..Default::default()
                },
            ],
            ..Default::default()
        });

        let mut rv = ResultView::new("Modes".into(), Some("sms".into()), result, &mesh);
        assert!(rv.supports_harmonic_phase());
        let p0 = rv.display.dofs.iter().position(|&d| d == 0).unwrap();

        // Complex mode at φ = 90°: cos(90)*Re - sin(90)*Im = -Im(ux) = -2.0.
        rv.phase_rad = std::f32::consts::FRAC_PI_2;
        let d_90 = rv.displacement().unwrap();
        assert!((d_90[3 * p0] - (-2.0)).abs() < 1e-4, "got {}", d_90[3 * p0]);
        // Colorbar range for `|u|` stays locked at full envelope (0.0, 2.0) across φ.
        assert_eq!(rv.range(), (0.0, 2.0));

        // Real mode at φ = 180°: cos(180)*u = -u = -1.0.
        rv.set_sol(1);
        rv.phase_rad = std::f32::consts::PI;
        let d_180 = rv.displacement().unwrap();
        assert!(
            (d_180[3 * p0] - (-1.0)).abs() < 1e-4,
            "got {}",
            d_180[3 * p0]
        );
    }

    #[test]
    fn v7_split_material_boundaries_default_and_smoothed_toggle() {
        use nyx_engine::facade::physics::{CellField, Field, Solution};
        use nyx_engine::facade::SimplexMesh;
        // Two triangles sharing diagonal (1)-(2): domain 1 has Ex=1.0, domain 2 has Ex=5.8.
        let mesh = MixedDiscretisation::from_simplex_mesh(&SimplexMesh::new(
            2,
            vec![0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0, 1, 2, 1, 3, 2],
            vec![1, 2],
            vec![0, 1, 1, 3, 3, 2, 2, 0],
            vec![1, 1, 1, 1],
        ))
        .unwrap();

        let result = Arc::new(SolveResult {
            physics: "ems".into(),
            study: "modes".into(),
            order: 1,
            dim: 2,
            dofs: 4,
            seconds: 0.01,
            solutions: vec![Solution {
                label: "mode 1".into(),
                fields: vec![
                    Field::scalar("|E|", "a.u.", vec![1.0, 3.4, 3.4, 5.8]),
                    Field::scalar("Ex", "a.u.", vec![1.0, 3.4, 3.4, 5.8]),
                    Field::scalar("Ez", "a.u.", vec![0.0, 0.0, 0.0, 0.0]),
                ],
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "a.u.".into(),
                        nloc: 3,
                        re: vec![1.0, 1.0, 1.0, 5.8, 5.8, 5.8],
                        im: vec![],
                        sample_order: Some(1),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "a.u.".into(),
                        nloc: 3,
                        re: vec![0.0; 6],
                        im: vec![],
                        sample_order: Some(1),
                    },
                ],
                ..Default::default()
            }],
            ..Default::default()
        });

        let mut rv = ResultView::new("Modes".into(), Some("ems".into()), result, &mesh);
        assert!(rv.has_material_boundaries);
        assert!(!rv.smooth_boundaries);
        assert!(rv.current_solution_has_split_fields());
        assert_eq!(rv.boundary_display_mode(), BoundaryDisplayMode::PerMaterial);

        // Default `|E|` and `Ex` preserve exact 1.0 / 5.8 interface jump (never blended to 3.4).
        let vals_mag = rv.field_values();
        assert!(
            !vals_mag.iter().any(|&v| (v - 3.4).abs() < 1e-3),
            "{vals_mag:?}"
        );
        rv.field = 1; // Ex
        let vals_split = rv.field_values();
        assert!(vals_split.iter().any(|&v| (v - 1.0).abs() < 1e-4));
        assert!(vals_split.iter().any(|&v| (v - 5.8).abs() < 1e-4));
        assert!(!vals_split.iter().any(|&v| (v - 3.4).abs() < 1e-3));

        // Toggling `smooth_boundaries = true` exposes the blended 3.4 nodal mean and `Smoothed` mode.
        rv.smooth_boundaries = true;
        assert_eq!(rv.boundary_display_mode(), BoundaryDisplayMode::Smoothed);
        let vals_smooth = rv.field_values();
        assert!(
            vals_smooth.iter().any(|&v| (v - 3.4).abs() < 1e-4),
            "{vals_smooth:?}"
        );
    }
}
