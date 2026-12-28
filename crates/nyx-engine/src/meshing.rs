// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Meshing seam. `MeshedModel` is a mesh together with the names of the model (regions, boundaries) and the label resolver the physics
//! use; `Mesher` builds one from a feature list. `FemcoreMesher` is the **only** code of the engine that calls femcore's mesher
//! (`meshing::mesh_model`, `mesher::extrude_y`): restructure phase 2 replaces the mesh types and moves those modules, and rewrites this
//! one function. Names and labels come from `geom` (`LabelMap`), which numbers domains from 1 in overlay order.

use crate::project::{MeshSettings, PmlModeRequest};
use geom::eval::Evaluated;
use geom::labels::LabelMap;
use geom::model::{FeatureList, PmlGrowMode};
use geom::select::{EntityKind, Selector};
use nyx_physics::{Error, LabelResolver, Mesh, ProblemSpec, Sizing};
use serde_json::{json, Value};
use std::sync::Arc;

pub(crate) fn sweep_end_names(axis: geom::model::Axis) -> (&'static str, &'static str) {
    match axis {
        geom::model::Axis::X => ("xmin", "xmax"),
        geom::model::Axis::Y => ("ymin", "ymax"),
        geom::model::Axis::Z => ("zmin", "zmax"),
    }
}

pub(crate) fn is_sweep_cap_name(s: &str) -> bool {
    matches!(s, "xmin" | "xmax" | "ymin" | "ymax" | "zmin" | "zmax")
}

pub struct MeshedModel {
    mesh: Arc<Mesh>,
    prepared: Arc<nyx_physics::PreparedMesh>,
    eval: Arc<Evaluated>,
    labels: LabelMap,
    /// the axis along which a swept 2D or 3D model was extruded (`None` when not swept)
    sweep_axis: Option<geom::model::Axis>,
    /// the boundary labels of the two end faces of a swept 2D model (`xmin`/`xmax`, `ymin`/`ymax`, or `zmin`/`zmax`)
    ends: Option<(i32, i32)>,
    /// the boundary label sets of the two end planes of a swept 3D model (`xmin`/`xmax`, `ymin`/`ymax`, or `zmin`/`zmax`)
    ends_3d: Option<(Vec<i32>, Vec<i32>)>,
    /// what the mesher reports (domains, cells per domain, the element size the waves asked for, the adaptation); absent for a swept mesh
    report: Option<femcore::meshing::request::MeshReport>,
    /// true when produced by multi-pass a posteriori AMR (`AF-1`) rather than the initial `Mesher::mesh` call
    amr_adapted: bool,
    /// the solver view of the mesh (edges, P2 numbering), made on first use: what the plots read
    solver: std::sync::OnceLock<Arc<femcore::mesh::SimplexMesh>>,
    /// cached native mixed-cell discretisation (no simplex splitting for Quad/Prism/Hex)
    mixed: std::sync::OnceLock<Arc<femcore::mesh::MixedDiscretisation>>,
    /// cached canonical BLAKE3 digest (`blake3:...`) of the solver mesh
    canonical_blake3: std::sync::OnceLock<String>,
}

impl MeshedModel {
    /// From an uncut mixed-cell exchange [`Mesh`] (`Quad`, `Prism`, `Hex` preserved) without eager simplex splitting.
    /// The native [`MeshedModel::mixed_mesh`] and optional simplex [`MeshedModel::try_solver_mesh`] views are built lazily on demand.
    pub fn from_exchange(
        mesh: Mesh,
        eval: Arc<Evaluated>,
        labels: LabelMap,
        swept: bool,
    ) -> Result<MeshedModel, Error> {
        Self::from_exchange_swept(mesh, eval, labels, swept.then_some(geom::model::Axis::Y))
    }

    /// Like [`MeshedModel::from_exchange`], tagging swept end caps along `sweep_axis` when `Some`.
    pub fn from_exchange_swept(
        mesh: Mesh,
        eval: Arc<Evaluated>,
        labels: LabelMap,
        sweep_axis: Option<geom::model::Axis>,
    ) -> Result<MeshedModel, Error> {
        let top = match &mesh {
            Mesh::D2(cm) => cm.facet_label.iter().copied().max().unwrap_or(0),
            Mesh::D3(cm) => cm.facet_label.iter().copied().max().unwrap_or(0),
        };
        let (ends, ends_3d) = if let Some(ax) = sweep_axis {
            if eval.list.dim == 2 {
                (Some((top - 1, top)), None)
            } else if eval.list.dim == 3 {
                if let Mesh::D3(cm) = &mesh {
                    if !cm.points.is_empty() {
                        let axis_idx = ax.index();
                        let mut lo_t = f64::INFINITY;
                        let mut hi_t = f64::NEG_INFINITY;
                        for p in &cm.points {
                            lo_t = lo_t.min(p[axis_idx]);
                            hi_t = hi_t.max(p[axis_idx]);
                        }
                        let tol = 1e-8 * (hi_t - lo_t).abs().max(1e-30);
                        let mut lo_l = Vec::new();
                        let mut hi_l = Vec::new();
                        for f in 0..cm.n_facets() {
                            let fv = cm.facet(f);
                            if fv.iter().all(|&v| (cm.points[v as usize][axis_idx] - lo_t).abs() <= tol) {
                                lo_l.push(cm.facet_label[f]);
                            } else if fv.iter().all(|&v| (cm.points[v as usize][axis_idx] - hi_t).abs() <= tol) {
                                hi_l.push(cm.facet_label[f]);
                            }
                        }
                        lo_l.sort_unstable();
                        lo_l.dedup();
                        hi_l.sort_unstable();
                        hi_l.dedup();
                        (None, Some((lo_l, hi_l)))
                    } else {
                        (None, None)
                    }
                } else {
                    (None, None)
                }
            } else {
                (None, None)
            }
        } else {
            (None, None)
        };
        let mesh = Arc::new(mesh);
        let prepared = Arc::new(nyx_physics::PreparedMesh::new(mesh.clone()));
        Ok(MeshedModel {
            mesh,
            prepared,
            eval,
            labels,
            sweep_axis,
            ends,
            ends_3d,
            report: None,
            amr_adapted: false,
            solver: std::sync::OnceLock::new(),
            mixed: std::sync::OnceLock::new(),
            canonical_blake3: std::sync::OnceLock::new(),
        })
    }

    /// Constructs a zero-cell placeholder [`MeshedModel`] holding `eval` and `labels` for mesh-free planar studies.
    pub fn from_planar_placeholder(eval: Arc<Evaluated>, labels: LabelMap) -> Result<MeshedModel, Error> {
        let mesh = match eval.list.dim {
            2 => Mesh::D2(femcore::mesh::cells::CellMesh::<2>::new()),
            3 => Mesh::D3(femcore::mesh::cells::CellMesh::<3>::new()),
            dim => return Err(Error::invalid(format!("unsupported geometry dimension {dim} for planar placeholder"))),
        };
        let mesh = Arc::new(mesh);
        let prepared = Arc::new(nyx_physics::PreparedMesh::new(mesh.clone()));
        Ok(MeshedModel {
            mesh,
            prepared,
            eval,
            labels,
            sweep_axis: None,
            ends: None,
            ends_3d: None,
            report: None,
            amr_adapted: false,
            solver: std::sync::OnceLock::new(),
            mixed: std::sync::OnceLock::new(),
            canonical_blake3: std::sync::OnceLock::new(),
        })
    }

    /// From the mesh the mesher made (the solver mesh of femcore) to the exchange mesh the physics are given.
    pub fn new(
        mesh: femcore::mesh::SimplexMesh,
        eval: Arc<Evaluated>,
        labels: LabelMap,
        swept: bool,
    ) -> Result<MeshedModel, Error> {
        Self::new_swept(mesh, eval, labels, swept.then_some(geom::model::Axis::Y))
    }

    /// Like [`MeshedModel::new`], tagging swept end caps along `sweep_axis` when `Some`.
    pub fn new_swept(
        mesh: femcore::mesh::SimplexMesh,
        eval: Arc<Evaluated>,
        labels: LabelMap,
        sweep_axis: Option<geom::model::Axis>,
    ) -> Result<MeshedModel, Error> {
        let exchange = Mesh::from_solver_mesh(&mesh).map_err(Error::Invalid)?;
        let model = Self::from_exchange_swept(exchange, eval, labels, sweep_axis)?;
        let _ = model.solver.set(Arc::new(mesh));
        Ok(model)
    }

    /// The same, with the report the mesher made of it.
    pub(crate) fn with_report(mut self, report: femcore::meshing::request::MeshReport) -> MeshedModel {
        self.report = Some(report);
        self
    }

    /// Marks this model as produced by multi-pass AMR (`AF-1`).
    pub(crate) fn with_amr_adapted(mut self) -> MeshedModel {
        self.amr_adapted = true;
        self
    }

    /// True when this model was adapted during multi-pass AMR rather than built solely from `MeshSettings`.
    pub fn is_amr_adapted(&self) -> bool {
        self.amr_adapted
    }

    pub fn mesh(&self) -> &Arc<Mesh> {
        &self.mesh
    }

    /// Immutable prepared mesh handle caching one-time validation and `Weak<MixedDiscretisation>`.
    pub fn prepared(&self) -> &Arc<nyx_physics::PreparedMesh> {
        &self.prepared
    }

    /// Pure-simplex solver view (`Tri` in 2D, `Tet` in 3D), returning [`Error::Unsupported`]
    /// when the mesh contains non-simplex cells (`Quad`, `Prism`, or `Hex`).
    pub fn try_solver_mesh(&self) -> Result<Arc<femcore::mesh::SimplexMesh>, Error> {
        if let Some(sm) = self.solver.get() {
            return Ok(sm.clone());
        }
        if !self.mesh.is_pure_simplex() {
            return Err(Error::unsupported(
                "a pure-simplex mesh is required; this mesh contains non-simplex cells (Quad, Prism, or Hex)",
            ));
        }
        let sm = Arc::new(self.mesh.discretise().map_err(Error::Invalid)?);
        let _ = self.solver.set(sm.clone());
        Ok(sm)
    }

    /// Pure-simplex solver view (`Tri` in 2D, `Tet` in 3D); panics on mixed meshes containing
    /// `Quad`, `Prism`, or `Hex` cells (use [`MeshedModel::mixed_mesh`] or [`MeshedModel::try_solver_mesh`] instead).
    pub fn solver_mesh(&self) -> Arc<femcore::mesh::SimplexMesh> {
        self.try_solver_mesh().expect("solver_mesh requires a pure-simplex mesh")
    }

    /// Wraps an already-built [`femcore::mesh::MixedDiscretisation`] as a [`MeshedModel`], tagging swept end caps along `sweep_axis` when `Some`.
    pub fn from_mixed_swept(
        mixed: femcore::mesh::MixedDiscretisation,
        eval: Arc<Evaluated>,
        labels: LabelMap,
        sweep_axis: Option<geom::model::Axis>,
    ) -> Result<MeshedModel, Error> {
        let exchange = mixed.to_mesh().map_err(Error::Invalid)?;
        let model = Self::from_exchange_swept(exchange, eval, labels, sweep_axis)?;
        let _ = model.mixed.set(Arc::new(mixed));
        Ok(model)
    }

    /// Cached native mixed-cell discretisation (`MixedDiscretisation`) preserving `Quad`, `Prism`, and `Hex` cells.
    pub fn try_mixed_mesh(&self) -> Result<Arc<femcore::mesh::MixedDiscretisation>, Error> {
        if let Some(m) = self.mixed.get() {
            return Ok(m.clone());
        }
        let built = self.prepared.discretise_mixed()?;
        let _ = self.mixed.set(built.clone());
        Ok(built)
    }

    /// Cached native mixed-cell discretisation (`MixedDiscretisation`) preserving `Quad`, `Prism`, and `Hex` cells.
    pub fn mixed_mesh(&self) -> Arc<femcore::mesh::MixedDiscretisation> {
        self.try_mixed_mesh().expect("a mesh the mesher made can be discretised")
    }

    /// Returns the mixed discretisation matching `result`.
    pub fn result_mixed_mesh(&self, _result: &nyx_physics::SolveResult) -> Arc<femcore::mesh::MixedDiscretisation> {
        self.mixed_mesh()
    }

    /// Canonical BLAKE3 digest (`blake3:...`) of the discretised mesh, cached on first demand.
    pub fn canonical_blake3(&self) -> &str {
        self.canonical_blake3.get_or_init(|| {
            let mesh = self.mixed_mesh();
            crate::vvuq_report::canonical_mixed_mesh_blake3(&mesh)
        })
    }

    /// The geometry the mesh was made from, evaluated: what a front-end needs to name an entity it points at (selector suggestions).
    pub fn evaluated(&self) -> &Arc<Evaluated> {
        &self.eval
    }

    /// The names of the model: region and boundary numbers.
    pub fn labels(&self) -> &LabelMap {
        &self.labels
    }

    /// The boundary labels of the two end faces of a model swept along y.
    pub fn swept_ends(&self) -> Option<(i32, i32)> {
        self.ends
    }

    pub fn report(&self) -> Option<&femcore::meshing::request::MeshReport> {
        self.report.as_ref()
    }

    /// Deduplicated geometry, mesh, and absorbing-layer warnings emitted during evaluation and mesh construction.
    pub fn warnings(&self) -> Vec<String> {
        let mut out = Vec::new();
        for w in &self.eval.warnings {
            if !out.contains(w) {
                out.push(w.clone());
            }
        }
        if let Some(rep) = &self.report {
            for w in rep.warnings.iter().chain(rep.pml_warnings.iter()) {
                if !out.contains(w) {
                    out.push(w.clone());
                }
            }
        }
        out
    }

    /// Region labels with their names.
    pub fn regions(&self) -> Vec<(i32, String)> {
        self.labels.domains.iter().map(|d| (d.id, d.name.clone())).collect()
    }

    /// What a person or a host needs to choose names: the regions, the boundary names and the size of the mesh.
    pub fn info(&self) -> Value {
        let mut boundaries: Vec<&str> = self.labels.boundaries.iter().map(|b| b.name.as_str()).collect();
        boundaries.sort_unstable();
        boundaries.dedup();
        json!({
            "cells": self.mesh.n_cells(),
            "dim": self.mesh.dim(),
            "regions": self.labels.domains.iter().map(|d| json!({ "label": d.id, "name": d.name })).collect::<Vec<_>>(),
            "boundaries": boundaries,
            "groups": self.labels.groups.iter().map(|g| json!({ "name": g.name, "rule": g.rule })).collect::<Vec<_>>(),
            "swept_ends": (self.ends.is_some() || self.ends_3d.is_some())
                .then(|| sweep_end_names(self.sweep_axis.unwrap_or(geom::model::Axis::Y)))
                .map(|(lo, hi)| json!([lo, hi])),
            "report": self.report,
        })
    }
}

pub(crate) fn resolve_domains(labels: &LabelMap, pattern: &str) -> Result<Vec<i32>, Error> {
    let items: Vec<&str> = pattern.split(',').map(str::trim).filter(|s| !s.is_empty()).collect();
    if items.is_empty() {
        return Err(Error::invalid("region selector cannot be empty"));
    }
    let mut v: Vec<i32> = vec![];
    for item in items {
        let before = v.len();
        match item.strip_suffix('*') {
            // `sapphire*` is `sapphire` and its absorbing pieces `sapphire.pml_*`
            Some(base) => v.extend(
                labels
                    .domains
                    .iter()
                    .filter(|d| d.name == base || d.name.strip_prefix(base).is_some_and(|r| r.starts_with('.')))
                    .map(|d| d.id),
            ),
            None => v.extend(labels.domain(item)),
        }
        if v.len() == before {
            return Err(Error::invalid(format!(
                "no region '{item}' (the regions are: {})",
                labels.domains.iter().map(|d| d.name.as_str()).collect::<Vec<_>>().join(", ")
            )));
        }
    }
    v.sort_unstable();
    v.dedup();
    Ok(v)
}

/// Resolves an optional `active_domains` pattern slice into exact `LabelMap` domain IDs, returning any
/// invalid pattern or empty list error immediately.
pub(crate) fn resolve_active_domain_ids(
    labels: &LabelMap,
    active: Option<&[String]>,
) -> Result<Option<std::collections::BTreeSet<i32>>, Error> {
    let Some(pats) = active else {
        return Ok(None);
    };
    if pats.is_empty() {
        return Err(Error::invalid("`active_domains` must contain at least one region or pattern"));
    }
    let mut ids = std::collections::BTreeSet::new();
    for pat in pats {
        ids.extend(resolve_domains(labels, pat)?);
    }
    Ok(Some(ids))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ActiveDomainIssueKind {
    MaterialOnInactive,
    UnintentionalHole,
}

#[derive(Clone, Debug)]
pub(crate) struct ActiveDomainIssue {
    pub kind: ActiveDomainIssueKind,
    pub entities: Vec<String>,
    pub xyz: [f64; 3],
    pub message: String,
    pub suggested_fix: String,
}

/// Validates `active_domains` against `spec.materials`, explicit `exclude_domains`, and the `ev.complex()` B-rep graph,
/// flagging assignments on inactive domains (`material_on_inactive_domain`) and topological holes / glob-prefix traps
/// (`unintentional_inactive_hole`, e.g. `SapphireP` under `"Sapphire*"` or enclosed domains sharing interior boundaries).
pub(crate) fn audit_active_domains(
    ev: &geom::eval::Evaluated,
    labels: &LabelMap,
    mesh: &MeshSettings,
    spec: &ProblemSpec,
) -> Result<Vec<ActiveDomainIssue>, Error> {
    use std::collections::{BTreeMap, BTreeSet, VecDeque};

    let Some(active_pats) = &mesh.active_domains else {
        return Ok(Vec::new());
    };
    let Some(active_dom_ids) = resolve_active_domain_ids(labels, Some(active_pats))? else {
        return Ok(Vec::new());
    };

    let mut exclude_dom_ids = BTreeSet::new();
    for pat in mesh.exclude_domains.iter().chain(spec.exclude_domains.iter()) {
        exclude_dom_ids.extend(resolve_domains(labels, pat)?);
    }

    let mut issues = Vec::new();
    let allow_inactive_materials = mesh.allow_inactive_materials || spec.allow_inactive_materials;
    let allow_inactive_holes = mesh.allow_inactive_holes || spec.allow_inactive_holes;

    if !allow_inactive_materials {
        let mut bad_mats: Vec<(String, String)> = Vec::new();
        for pat in spec.materials.keys() {
            if let Ok(ids) = resolve_domains(labels, pat) {
                for id in ids {
                    if !active_dom_ids.contains(&id) {
                        if let Some(d) = labels.domains.iter().find(|dl| dl.id == id) {
                            bad_mats.push((d.name.clone(), pat.to_string()));
                        }
                    }
                }
            }
        }
        if !bad_mats.is_empty() {
            bad_mats.sort();
            bad_mats.dedup();
            let names: Vec<String> = bad_mats.iter().map(|(n, _)| n.clone()).collect();
            let xyz = bad_mats
                .first()
                .and_then(|(n, _)| labels.domains.iter().find(|d| d.name == *n))
                .and_then(|d| ev.regions().get(d.region as usize))
                .map_or_else(|| ev.bounds().center(), |r| r.bbox.center());
            issues.push(ActiveDomainIssue {
                kind: ActiveDomainIssueKind::MaterialOnInactive,
                entities: names.clone(),
                xyz,
                message: format!(
                    "material_on_inactive_domain: '{}' assigns a material to inactive domain(s) {} outside active_domains {:?}; remove unused assignment(s) or set allow_inactive_materials=true",
                    spec.physics,
                    names.join(", "),
                    active_pats
                ),
                suggested_fix: "Remove material assignments on excluded regions or set allow_inactive_materials = true"
                    .to_string(),
            });
        }
    }

    if !allow_inactive_holes && ev.complex.is_some() {
        let cx = ev.complex();
        let mut active_regs = BTreeSet::new();
        for d in &labels.domains {
            if active_dom_ids.contains(&d.id) {
                active_regs.insert(d.region as usize);
            }
        }

        let nr = cx.regions.len();
        let mut touches_void = vec![false; nr];
        let mut adj: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
        let is_void_or_none = |r: Option<u32>| {
            r.is_none_or(|ri| cx.regions.get(ri as usize).is_some_and(|rg| rg.kind == geom::model::RegionKind::Void))
        };
        let is_mat = |r: u32| cx.regions.get(r as usize).is_some_and(|rg| rg.kind == geom::model::RegionKind::Material);

        if cx.dim == 2 {
            for e in &cx.edges {
                if let Some(l) = e.left {
                    if is_void_or_none(e.right) {
                        touches_void[l as usize] = true;
                    }
                }
                if let Some(r) = e.right {
                    if is_void_or_none(e.left) {
                        touches_void[r as usize] = true;
                    }
                }
                if let (Some(l), Some(r)) = (e.left, e.right) {
                    if l != r && is_mat(l) && is_mat(r) {
                        adj.entry(l as usize).or_default().insert(r as usize);
                        adj.entry(r as usize).or_default().insert(l as usize);
                    }
                }
            }
        } else {
            for f in &cx.faces {
                if f.is_conductor_cavity() {
                    continue;
                }
                if let Some(a) = f.first {
                    if is_void_or_none(f.second) {
                        touches_void[a as usize] = true;
                    }
                }
                if let Some(b) = f.second {
                    if is_void_or_none(f.first) {
                        touches_void[b as usize] = true;
                    }
                }
                if let (Some(a), Some(b)) = (f.first, f.second) {
                    if a != b && is_mat(a) && is_mat(b) {
                        adj.entry(a as usize).or_default().insert(b as usize);
                        adj.entry(b as usize).or_default().insert(a as usize);
                    }
                }
            }
        }

        // Connected components of `active_regs` through active-active interior boundaries.
        let mut comp_of: BTreeMap<usize, usize> = BTreeMap::new();
        let mut next_comp = 0usize;
        for &r in &active_regs {
            if comp_of.contains_key(&r) {
                continue;
            }
            let cid = next_comp;
            next_comp += 1;
            let mut q = VecDeque::new();
            q.push_back(r);
            comp_of.insert(r, cid);
            while let Some(cur) = q.pop_front() {
                if let Some(nbrs) = adj.get(&cur) {
                    for &n in nbrs {
                        if active_regs.contains(&n) && !comp_of.contains_key(&n) {
                            comp_of.insert(n, cid);
                            q.push_back(n);
                        }
                    }
                }
            }
        }

        let mut glob_patterns: Vec<(&str, &str)> = Vec::new();
        for pat in active_pats {
            for item in pat.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                if let Some(base) = item.strip_suffix('*') {
                    if !base.is_empty() {
                        glob_patterns.push((item, base));
                    }
                }
            }
        }

        for d in &labels.domains {
            if d.kind != geom::model::RegionKind::Material
                || active_dom_ids.contains(&d.id)
                || exclude_dom_ids.contains(&d.id)
            {
                continue;
            }
            let ri = d.region as usize;
            let Some(reg) = cx.regions.get(ri) else {
                continue;
            };
            if reg.measure <= 0.0 {
                continue;
            }

            let matched_prefix: Vec<&str> = glob_patterns
                .iter()
                .filter(|&&(_, base)| d.name.starts_with(base) && !d.name[base.len()..].starts_with('.'))
                .map(|&(item, _)| item)
                .collect();

            let active_nbr_comps: BTreeSet<usize> = adj
                .get(&ri)
                .map(|nbrs| nbrs.iter().filter_map(|n| comp_of.get(n).copied()).collect())
                .unwrap_or_default();
            let shares_active_interior = !active_nbr_comps.is_empty();
            let enclosed_hole = !touches_void[ri] && shares_active_interior;
            let bridging_hole = active_nbr_comps.len() >= 2;

            if !matched_prefix.is_empty() || enclosed_hole || bridging_hole {
                let reason = if !matched_prefix.is_empty() {
                    format!(
                        "excluded by glob pattern(s) {:?} (prefix matches only 'base' and 'base.*' without '.')",
                        matched_prefix
                    )
                } else if enclosed_hole {
                    "completely enclosed interior domain sharing boundaries with active domains".to_string()
                } else {
                    "bridges disconnected active domains across an unintended vacuum gap".to_string()
                };
                issues.push(ActiveDomainIssue {
                    kind: ActiveDomainIssueKind::UnintentionalHole,
                    entities: vec![d.name.clone()],
                    xyz: reg.bbox.center(),
                    message: format!(
                        "unintentional_inactive_hole: '{}' active_domains {:?} excludes '{}' ({reason}); include '{}' in active_domains or add '{}' to exclude_domains",
                        spec.physics, active_pats, d.name, d.name, d.name
                    ),
                    suggested_fix: format!(
                        "Include '{}' in active_domains or explicitly add '{}' to exclude_domains",
                        d.name, d.name
                    ),
                });
            }
        }
    }

    Ok(issues)
}

/// Resolves a bare boundary name, `a|b` interface name (either side order), or tag group,
/// falling back in 3D to `.zmin`/`.zmax` when `.bottom`/`.top` matches no native boundary name
/// (preserving native `.bottom`/`.top` faces on 3D cylinders, cones, prisms, and extrudes).
pub(crate) fn resolve_named_boundary_labels(labels: &LabelMap, dim: u8, s: &str) -> Vec<i32> {
    let named = labels.boundary(s);
    if !named.is_empty() {
        return named;
    }
    if let Some((lhs, rhs)) = s.split_once('|') {
        if !lhs.contains('(') && !rhs.contains('(') && !lhs.contains('|') && !rhs.contains('|') {
            let swapped = format!("{}|{}", rhs.trim(), lhs.trim());
            let named_swapped = labels.boundary(&swapped);
            if !named_swapped.is_empty() {
                return named_swapped;
            }
        }
    }
    if dim == 3 && !s.chars().any(|c| c.is_whitespace() || matches!(c, '(' | ')' | '|' | '&' | '-')) {
        if let Some(prefix) = s.strip_suffix(".bottom") {
            let z = labels.boundary(&format!("{prefix}.zmin"));
            if !z.is_empty() {
                return z;
            }
        } else if let Some(prefix) = s.strip_suffix(".top") {
            let z = labels.boundary(&format!("{prefix}.zmax"));
            if !z.is_empty() {
                return z;
            }
        }
    }
    Vec::new()
}

/// Validates a boundary selector against `eval`, `labels`, and `mesh` before meshing, returning the count of matched boundary/region entities.
/// Explicitly whitelists `sweep_end_names(mesh.resolved_sweep_axis())` when `mesh.sweep.is_some()`.
pub(crate) fn check_boundary_selector(
    selector: &str,
    eval: &Evaluated,
    labels: &LabelMap,
    mesh: &MeshSettings,
) -> Result<usize, Error> {
    let s = selector.trim();
    if s.is_empty() {
        return Err(Error::invalid("condition selector `on` cannot be empty"));
    }
    if mesh.sweep.is_some() {
        let (min_name, max_name) = sweep_end_names(mesh.resolved_sweep_axis());
        if s == min_name || s == max_name {
            return Ok(1);
        }
    }
    let named = resolve_named_boundary_labels(labels, eval.complex().dim, s);
    if !named.is_empty() {
        return Ok(named.len());
    }
    if is_sweep_cap_name(s) {
        return if mesh.sweep.is_some() {
            let ax = mesh.resolved_sweep_axis();
            let (lo, hi) = sweep_end_names(ax);
            Err(Error::invalid(format!(
                "'{s}' is not a swept end cap along {} (expected '{lo}' or '{hi}') and matches no named boundary",
                ax.name()
            )))
        } else {
            Err(Error::invalid(format!(
                "'{s}' names a swept end cap, which requires `sweep` layers in mesh settings (this model is not swept)"
            )))
        };
    }
    let sel = Selector::parse(s).map_err(|e| {
        if labels.domain(s).is_some() {
            Error::invalid(format!(
                "selector '{s}': {e} ('{s}' is a region name; use `boundary(region({s}))` to select its boundary)"
            ))
        } else if eval.list.dim == 3
            && s.split_once('.').is_some_and(|(_, side)| matches!(side, "bottom" | "top" | "left" | "right"))
        {
            Error::invalid(format!(
                "selector '{s}': {e} (in 3D, box faces use `.xmin`, `.xmax`, `.ymin`, `.ymax`, `.zmin`, `.zmax`)"
            ))
        } else {
            Error::invalid(format!("selector '{s}': {e}"))
        }
    })?;
    let r = eval.resolve(&sel).map_err(|e| Error::invalid(format!("selector '{s}': {e}")))?;
    match r.set.kind {
        EntityKind::Regions => {
            if r.set.ids.is_empty() {
                return Err(Error::invalid(format!("'{s}' selects no region of this model")));
            }
            Ok(r.set.ids.len())
        }
        EntityKind::Vertices => Err(Error::invalid(format!("'{s}' selects vertices, which carry no condition"))),
        EntityKind::Edges if eval.complex().dim == 3 => {
            Err(Error::invalid(format!("'{s}' selects 3D edges, which carry no boundary face condition")))
        }
        _ => {
            let mut v: Vec<i32> = r.set.ids.iter().filter_map(|&e| labels.label_of_edge(e)).collect();
            v.sort_unstable();
            v.dedup();
            if v.is_empty() {
                let hint = if eval.complex().dim == 2 {
                    " (2D models lie in the (x, z) plane; use x or z coordinates, and 3-component vectors for in_box)"
                } else {
                    ""
                };
                return Err(Error::invalid(format!("'{s}' selects no boundary of this model{hint}")));
            }
            Ok(v.len())
        }
    }
}

impl MeshedModel {
    fn retain_active_facets(&self, labels: Vec<i32>) -> Vec<i32> {
        let active: std::collections::BTreeSet<i32> = match self.mesh.as_ref() {
            Mesh::D2(cm) => cm.facet_label.iter().copied().collect(),
            Mesh::D3(cm) => cm.facet_label.iter().copied().collect(),
        };
        let kept: Vec<i32> = labels.iter().copied().filter(|l| active.contains(l)).collect();
        if kept.is_empty() {
            labels
        } else {
            kept
        }
    }

    /// Boundary labels selected by `selector` in the full geometry `LabelMap` before `retain_active_facets` filters
    /// out facets absent from this (possibly `active_domains`-reduced) mesh.
    pub(crate) fn raw_boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
        self.resolve_boundaries_inner(selector, false)
    }

    fn resolve_boundaries_inner(&self, selector: &str, filter_active: bool) -> Result<Vec<i32>, Error> {
        let maybe_retain = |v: Vec<i32>| if filter_active { self.retain_active_facets(v) } else { v };
        let s = selector.trim();
        if let Some(ax) = self.sweep_axis {
            let (min_name, max_name) = sweep_end_names(ax);
            if s == min_name {
                if let Some((a, _)) = self.ends {
                    return Ok(vec![a]);
                }
                if let Some((a, _)) = &self.ends_3d {
                    return Ok(maybe_retain(a.clone()));
                }
            }
            if s == max_name {
                if let Some((_, b)) = self.ends {
                    return Ok(vec![b]);
                }
                if let Some((_, b)) = &self.ends_3d {
                    return Ok(maybe_retain(b.clone()));
                }
            }
        } else if s == "ymin" || s == "ymax" {
            return Err(Error::invalid("ymin and ymax are the ends of a model swept along y; this model is not swept"));
        }
        // a boundary name (`rib.top`, `air|rib`, or 3D box `.bottom`/`.top` alias) or a tag first
        let named = resolve_named_boundary_labels(&self.labels, self.eval.complex().dim, s);
        if !named.is_empty() {
            return Ok(maybe_retain(named));
        }
        if let Some((lhs, rhs)) = s.split_once('|') {
            if !lhs.contains('(') && !rhs.contains('(') && !lhs.contains('|') && !rhs.contains('|') {
                let swapped = format!("{}|{}", rhs.trim(), lhs.trim());
                let named_swapped = self.labels.boundary(&swapped);
                if !named_swapped.is_empty() {
                    return Ok(maybe_retain(named_swapped));
                }
            }
        }
        let sel = Selector::parse(s).map_err(|e| Error::invalid(format!("selector '{s}': {e}")))?;
        let r = self.eval.resolve(&sel).map_err(|e| Error::invalid(format!("selector '{s}': {e}")))?;
        match r.set.kind {
            EntityKind::Regions => Ok(r.set.ids.iter().map(|&i| self.labels.domains[i as usize].id).collect()),
            EntityKind::Vertices => Err(Error::invalid(format!("'{s}' selects vertices, which carry no condition"))),
            EntityKind::Edges if self.eval.complex().dim == 3 => {
                Err(Error::invalid(format!("'{s}' selects 3D edges, which carry no boundary face condition")))
            }
            _ => {
                let mut v: Vec<i32> = r.set.ids.iter().filter_map(|&e| self.labels.label_of_edge(e)).collect();
                v.sort_unstable();
                v.dedup();
                if v.is_empty() {
                    let hint = if self.eval.complex().dim == 2 {
                        " (2D models lie in the (x, z) plane; use x or z coordinates, and 3-component vectors for in_box)"
                    } else {
                        ""
                    };
                    return Err(Error::invalid(format!("'{s}' selects no boundary of this model{hint}")));
                }
                Ok(maybe_retain(v))
            }
        }
    }
}

impl LabelResolver for MeshedModel {
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
        resolve_domains(&self.labels, region)
    }

    fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
        self.resolve_boundaries_inner(selector, true)
    }

    fn sheet_thickness_m(&self) -> std::collections::BTreeMap<i32, f64> {
        self.labels.sheet_thickness_m.clone()
    }

    fn sheet_etch_depth_m(&self) -> std::collections::BTreeMap<i32, f64> {
        self.labels.sheet_etch_depth_m.clone()
    }
}

/// Builds the mesh of a model. `sizing` is what the physics of the project want resolved (`MeshSettings::physics_sizing`); the engine
/// passes it only when that flag is on.
pub trait Mesher: Send + Sync {
    fn mesh(
        &self,
        geometry: &FeatureList,
        settings: &MeshSettings,
        sizing: Option<&Sizing>,
    ) -> Result<MeshedModel, Error>;

    fn mesh_with_assets(
        &self,
        geometry: &FeatureList,
        _plc_assets: &std::collections::BTreeMap<String, geom::surface3::TaggedPlc>,
        settings: &MeshSettings,
        sizing: Option<&Sizing>,
    ) -> Result<MeshedModel, Error> {
        self.mesh(geometry, settings, sizing)
    }
}

/// Synthesizes effective `Op::Periodic` features on a cloned [`FeatureList`] for any congruent
/// physics `"periodic"` boundary conditions (`bc.on` -> `bc.params["dest"]`) not already declared
/// as CAD `Op::Periodic` features, so 2D and 3D meshers synchronize periodic boundary vertices and
/// surface triangulations automatically without requiring a redundant `add_periodic` call.
pub(crate) fn effective_geometry_for_mesh<'a>(
    project: &'a crate::project::Project,
    settings: &MeshSettings,
) -> std::borrow::Cow<'a, FeatureList> {
    use std::borrow::Cow;

    let mut pairs: Vec<(String, String)> = Vec::new();
    for spec in &project.physics {
        for bc in &spec.bcs {
            if bc.kind != "periodic" {
                continue;
            }
            let src = bc.on.trim();
            let Some(dst) = bc.params.get("dest").and_then(Value::as_str).map(str::trim) else {
                continue;
            };
            if src.is_empty() || dst.is_empty() || src == dst {
                continue;
            }
            if settings.sweep.is_some() && (is_sweep_cap_name(src) || is_sweep_cap_name(dst)) {
                continue;
            }
            if settings.sweep.is_none() && (src == "ymin" || src == "ymax" || dst == "ymin" || dst == "ymax") {
                continue;
            }
            let key = (src.to_string(), dst.to_string());
            if !pairs.contains(&key) {
                pairs.push(key);
            }
        }
    }
    if pairs.is_empty() {
        return Cow::Borrowed(&project.geometry);
    }

    let Ok(ev) = femcore::meshing::geomdrive::evaluate_with_assets(&project.geometry, &project.plc_assets) else {
        return Cow::Borrowed(&project.geometry);
    };
    let Ok(labels) = ev.label_map() else {
        return Cow::Borrowed(&project.geometry);
    };
    let cx = ev.complex();
    let expected_kind = if cx.dim == 3 { EntityKind::Faces } else { EntityKind::Edges };
    let diag = ev.bounds().diagonal().max(1e-30);

    let resolve_side = |s: &str| -> Option<(Selector, geom::select::EntitySet)> {
        let named = resolve_named_boundary_labels(&labels, cx.dim, s);
        if !named.is_empty() {
            let sel = named.into_iter().map(Selector::Id).reduce(|a, b| Selector::Union(Box::new(a), Box::new(b)))?;
            let r = ev.resolve(&sel).ok()?;
            if r.set.kind == expected_kind && !r.set.ids.is_empty() {
                return Some((sel, r.set));
            }
        }
        let sel = Selector::parse(s).ok()?;
        let r = ev.resolve(&sel).ok()?;
        (r.set.kind == expected_kind && !r.set.ids.is_empty()).then_some((sel, r.set))
    };

    let sets_congruent = |a: &geom::select::EntitySet, b: &geom::select::EntitySet, t: [f64; 3]| -> bool {
        let tol = 8.0 * cx.tol;
        if (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]) <= tol * tol {
            return false;
        }
        let measure = |s: &geom::select::EntitySet| s.ids.iter().map(|&e| cx.facet_measure(e)).sum::<f64>();
        let (la, lb) = (measure(a), measure(b));
        if !(la > 0.0 && lb > 0.0) || (la - lb).abs() > 1e-9 * la.max(lb) {
            return false;
        }
        let on = |set: &geom::select::EntitySet, p: [f64; 3]| {
            set.ids.iter().any(|&e| {
                let q = cx.facet_project(e, p);
                ((q[0] - p[0]).powi(2) + (q[1] - p[1]).powi(2) + (q[2] - p[2]).powi(2)).sqrt() <= tol
            })
        };
        for (src, dst, sign) in [(a, b, 1.0_f64), (b, a, -1.0_f64)] {
            for &e in &src.ids {
                for p in cx.facet_samples(e) {
                    let shifted = [p[0] + sign * t[0], p[1] + sign * t[1], p[2] + sign * t[2]];
                    if !on(dst, shifted) {
                        return false;
                    }
                }
            }
        }
        true
    };

    let infer_translation = |a: &geom::select::EntitySet, b: &geom::select::EntitySet| -> Option<[f64; 3]> {
        let snap = |mut t: [f64; 3]| -> [f64; 3] {
            if ev.list.dim == 2 {
                t[1] = 0.0;
            }
            for x in &mut t {
                if x.abs() <= 1e-13 * diag {
                    *x = 0.0;
                }
            }
            t
        };
        let bbox_of = |s: &geom::select::EntitySet| -> Option<([f64; 3], [f64; 3])> {
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for &e in &s.ids {
                let bb = cx.facet_bbox(e);
                if bb.is_empty() {
                    continue;
                }
                for k in 0..3 {
                    lo[k] = lo[k].min(bb.lo[k]);
                    hi[k] = hi[k].max(bb.hi[k]);
                }
            }
            (lo[0] <= hi[0]).then_some((lo, hi))
        };
        if let (Some((loa, hia)), Some((lob, hib))) = (bbox_of(a), bbox_of(b)) {
            let t_bb = snap([
                0.5 * ((lob[0] - loa[0]) + (hib[0] - hia[0])),
                0.5 * ((lob[1] - loa[1]) + (hib[1] - hia[1])),
                0.5 * ((lob[2] - loa[2]) + (hib[2] - hia[2])),
            ]);
            if t_bb.iter().all(|x| x.is_finite()) && sets_congruent(a, b, t_bb) {
                return Some(t_bb);
            }
        }
        let sample_centroid = |s: &geom::select::EntitySet| -> Option<[f64; 3]> {
            let mut sum = [0.0_f64; 3];
            let mut w_tot = 0.0_f64;
            for &e in &s.ids {
                let samples = cx.facet_samples(e);
                if samples.is_empty() {
                    continue;
                }
                let w = cx.facet_measure(e).max(1e-30) / (samples.len() as f64);
                for p in samples {
                    sum[0] += w * p[0];
                    sum[1] += w * p[1];
                    sum[2] += w * p[2];
                    w_tot += w;
                }
            }
            (w_tot > 0.0).then_some([sum[0] / w_tot, sum[1] / w_tot, sum[2] / w_tot])
        };
        if let (Some(ca), Some(cb)) = (sample_centroid(a), sample_centroid(b)) {
            let t_cen = snap([cb[0] - ca[0], cb[1] - ca[1], cb[2] - ca[2]]);
            if t_cen.iter().all(|x| x.is_finite()) && sets_congruent(a, b, t_cen) {
                return Some(t_cen);
            }
        }
        None
    };

    let mut covered: Vec<(Vec<u32>, Vec<u32>)> =
        ev.periodic_pairs().iter().map(|pp| (pp.a.ids.clone(), pp.b.ids.clone())).collect();
    let is_subset = |sub: &[u32], sup: &[u32]| sub.iter().all(|id| sup.binary_search(id).is_ok());

    let mut model = geom::model::Model::from_list(project.geometry.clone());
    let mut added = 0usize;
    let mut seq = 0usize;
    for (src_str, dst_str) in pairs {
        let (Some((sel_a, set_a)), Some((sel_b, set_b))) = (resolve_side(&src_str), resolve_side(&dst_str)) else {
            continue;
        };
        if set_a.ids == set_b.ids
            || set_a.ids.iter().any(|id| set_b.ids.binary_search(id).is_ok())
            || covered.iter().any(|(ca, cb)| {
                (is_subset(&set_a.ids, ca) && is_subset(&set_b.ids, cb))
                    || (is_subset(&set_a.ids, cb) && is_subset(&set_b.ids, ca))
            })
        {
            continue;
        }
        let Some(t) = infer_translation(&set_a, &set_b) else {
            continue;
        };
        let name = loop {
            let cand = format!("_auto_periodic_{seq}");
            seq += 1;
            if model.list.feature_by_name(&cand).is_none() {
                break cand;
            }
        };
        model.periodic(&name, sel_a, sel_b, (t[0], t[1], t[2]));
        covered.push((set_a.ids, set_b.ids));
        added += 1;
    }

    if added == 0 {
        return Cow::Borrowed(&project.geometry);
    }
    if femcore::meshing::geomdrive::evaluate_with_assets(&model.list, &project.plc_assets).is_err() {
        return Cow::Borrowed(&project.geometry);
    }
    Cow::Owned(model.list)
}

/// Resolves the effective geometric order for meshing `project` under `settings`.
///
/// - Explicit `settings.geom_order = Some(g)` returns `Some(g)`.
/// - Otherwise, when `settings.curved` is true and the highest physics order on `project`
///   is `>= 3`, returns `Some(max_order)` (clamped to `MAX_HP_ORDER`).
/// - Otherwise returns `None` so `order <= 2` and non-curved paths remain untouched.
pub(crate) fn effective_geom_order(project: &crate::project::Project, settings: &MeshSettings) -> Option<u8> {
    if let Some(g) = settings.geom_order {
        return Some(g);
    }
    if settings.curved {
        let max_order = project.physics.iter().map(|s| s.order).max().unwrap_or(1);
        if max_order >= 3 {
            return Some(max_order.min(femcore::hp::MAX_HP_ORDER as u8));
        }
    }
    None
}

/// Returns `settings` with `geom_order` populated via [`effective_geom_order`] when it differs,
/// borrowing without cloning for all `order <= 2` and non-curved projects.
pub(crate) fn effective_mesh_settings<'a>(
    project: &crate::project::Project,
    settings: &'a MeshSettings,
) -> std::borrow::Cow<'a, MeshSettings> {
    let eff_go = effective_geom_order(project, settings);
    if eff_go == settings.geom_order {
        std::borrow::Cow::Borrowed(settings)
    } else {
        let mut s = settings.clone();
        s.geom_order = eff_go;
        std::borrow::Cow::Owned(s)
    }
}

/// Meshes `project` using its content-addressed `plc_assets` when populated.
pub(crate) fn mesh_project(
    mesher: &dyn Mesher,
    project: &crate::project::Project,
    settings: &MeshSettings,
    sizing: Option<&Sizing>,
) -> Result<MeshedModel, Error> {
    let geom = effective_geometry_for_mesh(project, settings);
    let eff_settings = effective_mesh_settings(project, settings);
    if project.plc_assets.is_empty() {
        mesher.mesh(geom.as_ref(), eff_settings.as_ref(), sizing)
    } else {
        mesher.mesh_with_assets(geom.as_ref(), &project.plc_assets, eff_settings.as_ref(), sizing)
    }
}

/// A message of the mesher as an error: the text of a cancelled job is `Cancelled`, anything else an invalid model.
fn mesh_error(message: String) -> Error {
    if message == femcore::progress::CANCELLED {
        Error::Cancelled
    } else {
        Error::Invalid(message)
    }
}

/// The mesher of `femcore`, driven by a `MeshRequest` (ADR 54): 2D and 3D models, simple or adaptive, inline or structured absorbing
/// layers, element sizes from the waves of the study. A 2D model with `sweep` layers is extruded along y into a 3D mesh afterwards.
pub struct FemcoreMesher;

fn resolve_sweep_layers(
    layers: &[crate::project::SweepLayer],
    labels: &LabelMap,
) -> Result<Vec<femcore::meshing::mesher::RemappedLayer>, Error> {
    let all_names = || labels.domains.iter().map(|d| d.name.as_str()).collect::<Vec<_>>().join(", ");
    let mut out = Vec::with_capacity(layers.len());
    for l in layers {
        let fill = match &l.fill {
            Some(name) => Some(labels.domain(name).ok_or_else(|| {
                Error::invalid(format!("sweep layer fill: no region '{name}' (the regions are: {})", all_names()))
            })?),
            None => None,
        };
        let mut remap = std::collections::BTreeMap::new();
        if let Some(map) = &l.regions {
            for (src, dst) in map {
                let sid = labels.domain(src).ok_or_else(|| {
                    Error::invalid(format!("sweep layer regions: no region '{src}' (the regions are: {})", all_names()))
                })?;
                let did = labels.domain(dst).ok_or_else(|| {
                    Error::invalid(format!("sweep layer regions: no region '{dst}' (the regions are: {})", all_names()))
                })?;
                remap.insert(sid, did);
            }
        }
        out.push((
            femcore::meshing::mesher::Layer { thickness: l.thickness, n: l.n, domain_offset: l.domain_offset, fill },
            remap,
        ));
    }
    Ok(out)
}

/// Validates `MeshSettings` and builds the corresponding [`femcore::meshing::request::MeshRequest`].
pub(crate) fn build_mesh_request(
    s: &MeshSettings,
    sizing: Option<&Sizing>,
) -> Result<femcore::meshing::request::MeshRequest, Error> {
    use femcore::meshing::request::{MeshRequest, MesherRequest, WavesRequest};
    if !(s.h > 0.0 && s.h.is_finite()) {
        return Err(Error::invalid("the element size must be a positive finite number"));
    }
    if let Some(gc) = s.gap_cells {
        if !(gc > 0.0 && gc.is_finite()) {
            return Err(Error::invalid("`gap_cells` must be a positive finite number"));
        }
    }
    if let Some(mc) = s.max_cells {
        if mc < 1 {
            return Err(Error::invalid("`max_cells` must be an integer >= 1"));
        }
    }
    if let Some(dz) = s.dz_min {
        if !(dz > 0.0 && dz.is_finite()) {
            return Err(Error::invalid("`dz_min` must be a positive finite number"));
        }
    }
    if let Some(ms) = s.max_z_slabs {
        if ms < 1 {
            return Err(Error::invalid("`max_z_slabs` must be an integer >= 1"));
        }
    }
    if let Some(zr) = s.z_growth_ratio {
        if !(zr > 1.0 && zr.is_finite()) {
            return Err(Error::invalid("`z_growth_ratio` must be a finite number strictly greater than 1.0"));
        }
    }
    if let Some(gr) = s.adapt_grade {
        if !(gr > 0.0 && gr.is_finite()) {
            return Err(Error::invalid("`adapt_grade` must be a positive finite number"));
        }
    }
    if let Some(mc) = s.adapt_max_cells {
        if mc == 0 {
            return Err(Error::invalid("`adapt_max_cells` must be at least 1"));
        }
    }
    if let Some(se) = &s.singular_edges {
        if !matches!(se.as_str(), "none" | "quarter_point") {
            return Err(Error::invalid(format!(
                "`singular_edges` must be \"none\" or \"quarter_point\", got \"{se}\""
            )));
        }
    }
    if let Some(xi) = s.quarter_point_xi {
        if !(xi.is_finite() && (0.25..=0.50).contains(&xi)) {
            return Err(Error::invalid("`quarter_point_xi` must be in [0.25, 0.50]"));
        }
    }
    if let Some(g) = s.geom_order {
        if !(1..=8).contains(&g) {
            return Err(Error::invalid("`geom_order` must be an integer in 1..=8"));
        }
    }
    let pml_mode = s.resolved_pml_mode();
    let pml_relax = if pml_mode == PmlModeRequest::Inline { 1.5 } else { 1.0 };
    let waves = match (s.physics_sizing, sizing) {
        (true, Some(sz)) => Some(WavesRequest {
            sizing: sz.clone(),
            points_per_wavelength: s.points_per_wavelength,
            pml_relax,
            eigen_headroom: sz.headroom.max(1.0),
        }),
        _ => None,
    };
    let grade = s.adapt_grade.unwrap_or(0.4);
    let max_cells = match (s.max_cells, s.adapt_max_cells) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (Some(a), None) => Some(a),
        (None, Some(b)) => Some(b),
        (None, None) => Some(2_000_000),
    };
    // wave sizing adapts the mesh to the waves; an explicit `adapt_scale` sets the factor on every size
    let mesher = match (s.adapt_scale, waves.is_some()) {
        (Some(scale), _) => MesherRequest::Adaptive { scale, grade, max_cells },
        (None, true) => MesherRequest::Adaptive { scale: 1.0, grade, max_cells },
        (None, false) => MesherRequest::Simple,
    };
    Ok(MeshRequest {
        h: s.h,
        max_dev: s.max_dev,
        mesher,
        pml_mode,
        structured_pml: s.structured_pml,
        waves,
        curved: s.curved,
        geom_order: s.geom_order,
        gap_cells: s.gap_cells,
        z_coarsen: s.z_coarsen,
        max_cells: s.max_cells,
        dz_min: s.dz_min,
        max_z_slabs: s.max_z_slabs,
        z_growth_ratio: s.z_growth_ratio,
        max_steiner_multiplier: s.max_steiner_multiplier,
        strict_mesh: s.strict_mesh,
        singular_edges: s.singular_edges.clone(),
        quarter_point_xi: s.quarter_point_xi,
        corner_grading: s.corner_grading,
        boundary_layers: s.boundary_layers,
        first_layer: s.first_layer,
        growth_ratio: s.growth_ratio,
    })
}

impl Mesher for FemcoreMesher {
    fn mesh(&self, geometry: &FeatureList, s: &MeshSettings, sizing: Option<&Sizing>) -> Result<MeshedModel, Error> {
        let empty = std::collections::BTreeMap::new();
        self.mesh_with_assets(geometry, &empty, s, sizing)
    }

    fn mesh_with_assets(
        &self,
        geometry: &FeatureList,
        plc_assets: &std::collections::BTreeMap<String, geom::surface3::TaggedPlc>,
        s: &MeshSettings,
        sizing: Option<&Sizing>,
    ) -> Result<MeshedModel, Error> {
        let model = self.mesh_all_with_assets(geometry, plc_assets, s, sizing)?;
        match &s.active_domains {
            Some(active) => model.restrict_to_active(active),
            None => Ok(model),
        }
    }
}

impl FemcoreMesher {
    /// Every region of the model meshed (`active_domains` is applied by `mesh`).
    fn mesh_all_with_assets(
        &self,
        geometry: &FeatureList,
        plc_assets: &std::collections::BTreeMap<String, geom::surface3::TaggedPlc>,
        s: &MeshSettings,
        sizing: Option<&Sizing>,
    ) -> Result<MeshedModel, Error> {
        let req = build_mesh_request(s, sizing)?;
        let max_field_order = sizing.map_or(1, |sz| sz.order as usize);
        if max_field_order >= 3 || s.geom_order.is_some_and(|g| g >= 3) {
            let go_label = match (s.curved, s.geom_order) {
                (true, Some(g)) if g >= 3 => format!("p={g} (curved, >=1 cell/45 deg)"),
                (true, Some(g)) => format!("p={g} (curved)"),
                (true, None) => "p=2 (curved)".to_string(),
                (false, _) => "straight (curved=false)".to_string(),
            };
            if sizing.is_some() {
                let ppw_val = femcore::meshing::physics_size::PhysicsSizing {
                    points_per_wavelength: s.points_per_wavelength,
                    ..Default::default()
                }
                .ppw(max_field_order);
                femcore::progress::note(format!(
                    "high-order meshing: field order={max_field_order}, ppw={ppw_val:.3}, geom_order={go_label}"
                ));
            } else {
                femcore::progress::note(format!("high-order meshing: fixed h, geom_order={go_label}"));
            }
        }
        if let Some(layers) = &s.sweep {
            let sweep_axis = s.resolved_sweep_axis();
            if geometry.dim == 3 {
                let _stage = femcore::progress::stage(format!(
                    "sweeping 3D geometry along {} (element size {} m)",
                    sweep_axis.name(),
                    s.h
                ));
                let scale_factor = s.adapt_scale.unwrap_or(1.0);
                if !(scale_factor > 0.0 && scale_factor.is_finite()) {
                    return Err(Error::invalid("the adaptation scale must be positive"));
                }
                let ev = femcore::meshing::geomdrive::evaluate_with_assets(geometry, plc_assets).map_err(mesh_error)?;
                let pml_mode = s.resolved_pml_mode();
                if pml_mode == PmlModeRequest::Inline && ev.pml_regions().iter().any(|p| p.mode == PmlGrowMode::Outward)
                {
                    return Err(Error::invalid(
                        "outward absorbing layers have no inline CAD cells; use PmlMode::Auto or PmlMode::Structured",
                    ));
                }
                let mut use_structured_pml = pml_mode != PmlModeRequest::Inline && !ev.pml_regions().is_empty();
                let pml_relax = if pml_mode == PmlModeRequest::Inline { 1.5 } else { 1.0 };
                let labels = ev.label_map().map_err(|e| Error::invalid(e.to_string()))?;
                let ls = resolve_sweep_layers(layers, &labels)?;
                let nr = ev.regions().len();
                let region_h = match (s.physics_sizing, sizing) {
                    (true, Some(sz)) => {
                        let ps = femcore::meshing::physics_size::PhysicsSizing {
                            points_per_wavelength: s.points_per_wavelength,
                            pml_relax,
                            eigen_headroom: sz.headroom.max(1.0),
                        };
                        let names: Vec<&str> = labels.domains.iter().map(|d| d.name.as_str()).collect();
                        femcore::meshing::wave_sizes_by_region(&ev, &labels, &sz.expand_wildcards(&names), &ps)
                            .map_err(mesh_error)?
                            .into_iter()
                            .map(|w| w * scale_factor)
                            .collect()
                    }
                    _ => vec![f64::INFINITY; nr],
                };
                let mut skip = vec![false; nr];
                if let Some(active) = &s.active_domains {
                    if active.is_empty() {
                        return Err(Error::invalid("`active_domains` must contain at least one region or pattern"));
                    }
                    let mut keep_ids = Vec::new();
                    for pattern in active {
                        keep_ids.extend(resolve_domains(&labels, pattern)?);
                    }
                    let mut keep_regions = vec![false; nr];
                    for d in &labels.domains {
                        if keep_ids.contains(&d.id) {
                            keep_regions[d.region as usize] = true;
                        }
                    }
                    if use_structured_pml && !ev.pml_regions().iter().any(|p| keep_regions[p.region as usize]) {
                        use_structured_pml = false;
                    }
                    // Physical domain filtering skips excluded regions whenever structured PML does not require the full physical box.
                    if !use_structured_pml || ev.pml_regions().is_empty() {
                        for (r, slot) in skip.iter_mut().enumerate().take(nr) {
                            if !keep_regions[r] {
                                *slot = true;
                            }
                        }
                    }
                }
                // Structured PML piece filtering skips all CAD PML pieces from simplex meshing regardless of active_domains.
                if use_structured_pml {
                    for p in ev.pml_regions() {
                        skip[p.region as usize] = true;
                    }
                }
                let sizes = femcore::meshing::geomdrive3::Sizes3 { region_h, skip };
                let use_ho_sweep3d = s.curved && s.geom_order.is_some_and(|g| g >= 3);
                let mut sweep3d_ho_rep: Option<femcore::meshing::curve_ho::HighOrderCurveReport> = None;
                let (ev_arc, model, pml_rep) = if use_ho_sweep3d && !use_structured_pml {
                    let eff_go = s.geom_order.expect("checked >= 3");
                    let (cm3, ho_rep) = femcore::meshing::curve_ho::sweep_model_3d_cells_ho(
                        &ev,
                        &labels,
                        s.h * scale_factor,
                        s.max_dev,
                        25.0,
                        &sizes,
                        &ls,
                        sweep_axis,
                        s.curved,
                        eff_go,
                    )
                    .map_err(mesh_error)?;
                    sweep3d_ho_rep = Some(ho_rep);
                    let ev_arc = Arc::new(ev);
                    let model = MeshedModel::from_exchange_swept(
                        Mesh::D3(cm3),
                        ev_arc.clone(),
                        labels.clone(),
                        Some(sweep_axis),
                    )?;
                    (ev_arc, model, None)
                } else {
                    let mesh = femcore::meshing::mesher::sweep_model_3d_axis_with_curved(
                        &ev,
                        &labels,
                        s.h * scale_factor,
                        s.max_dev,
                        25.0,
                        &sizes,
                        &ls,
                        sweep_axis,
                        s.curved,
                    )
                    .map_err(mesh_error)?;
                    let ev_arc = Arc::new(ev);
                    let (model, pml_rep) = if use_structured_pml {
                        let g = femcore::meshing::geomdrive::MeshedGeom {
                            mesh,
                            cells: None,
                            labels: labels.clone(),
                            eval: ev_arc.clone(),
                            warnings: vec![],
                        };
                        match femcore::meshing::pml_geom3::structured_pml_3d_native_with_curved(g, s.curved)
                            .map_err(mesh_error)?
                        {
                            femcore::meshing::pml_geom3::Native3::Unchanged(g, rep) => {
                                (MeshedModel::new_swept(g.mesh, g.eval, g.labels, Some(sweep_axis))?, Some(rep))
                            }
                            femcore::meshing::pml_geom3::Native3::Cells(mut cells, rep) => {
                                if use_ho_sweep3d {
                                    let eff_go = s.geom_order.expect("checked >= 3");
                                    let dom = femcore::meshing::geomdrive3::GeomDomain3::new_with(
                                        ev_arc.as_ref(),
                                        &labels,
                                        s.h * scale_factor,
                                        &sizes,
                                    )
                                    .map_err(mesh_error)?
                                    .with_max_dev_and_curved_ho(s.max_dev, true);
                                    sweep3d_ho_rep = Some(femcore::meshing::curve_ho::curve_high_order_3d(
                                        &mut cells,
                                        &dom,
                                        ev_arc.complex3(),
                                        Some(&labels),
                                        eff_go,
                                        false,
                                    ));
                                }
                                (
                                    MeshedModel::from_exchange_swept(
                                        Mesh::D3(cells),
                                        ev_arc.clone(),
                                        labels.clone(),
                                        Some(sweep_axis),
                                    )?,
                                    Some(rep),
                                )
                            }
                        }
                    } else {
                        (MeshedModel::new_swept(mesh, ev_arc.clone(), labels.clone(), Some(sweep_axis))?, None)
                    };
                    (ev_arc, model, pml_rep)
                };
                let mut rep =
                    build_swept_3d_report(&model, &ev_arc, &labels, &sizes, layers, sweep_axis, pml_rep.as_ref());
                if let Some(hr) = sweep3d_ho_rep.as_ref() {
                    apply_ho_curve_report(&mut rep, hr);
                }
                return Ok(model.with_report(rep));
            }
        }
        // Validate active_domains patterns eagerly before invoking femcore meshing.
        if let Some(active) = &s.active_domains {
            if active.is_empty() {
                return Err(Error::invalid("`active_domains` must contain at least one region or pattern"));
            }
            let ev = femcore::meshing::geomdrive::evaluate_with_assets(geometry, plc_assets).map_err(mesh_error)?;
            let labels = ev.label_map().map_err(|e| Error::invalid(e.to_string()))?;
            for pattern in active {
                resolve_domains(&labels, pattern)?;
            }
        }
        // the stage a job reports while it meshes (its log gets the mesher's laps below it)
        let _stage = femcore::progress::stage(format!("meshing the geometry (element size {} m)", s.h));
        let (mesh, labels, eval, _adapt, report, _warnings) =
            femcore::meshing::request::mesh_request_native_active_with_assets(
                geometry,
                &req,
                s.active_domains.as_deref(),
                plc_assets,
            )
            .map_err(mesh_error)?;
        if let Some(layers) = &s.sweep {
            let sweep_axis = s.resolved_sweep_axis();
            let ls = resolve_sweep_layers(layers, &labels)?;
            if s.edge_grading {
                let Mesh::D2(cm2) = &mesh else {
                    return Err(Error::Invalid("2D sweep requires a 2D mesh".into()));
                };
                let graded_2d = femcore::meshing::edge_grade::build_graded_rectilinear_quad_mesh_2d(
                    &eval,
                    &labels,
                    s.h,
                    femcore::meshing::edge_grade::DEFAULT_EDGE_GRADE_SIGMA,
                );
                let cm2_graded = match graded_2d {
                    Some(q) => q,
                    None => femcore::meshing::edge_grade::grade_tri_mesh_2d_corners(
                        cm2,
                        std::sync::Arc::clone(&eval),
                        &labels,
                        s.h,
                        femcore::meshing::edge_grade::DEFAULT_EDGE_GRADE_SIGMA,
                        s.curved,
                        s.geom_order.unwrap_or(if s.curved { 2 } else { 1 }),
                    )
                    .map_err(mesh_error)?,
                };
                let (cm3, ho_rep) = femcore::meshing::curve_ho::extrude_cell_mesh_3d_ho_with_grading(
                    &cm2_graded,
                    &ls,
                    0.0,
                    sweep_axis,
                    Some((&eval, &labels)),
                    true,
                )
                .map_err(mesh_error)?;
                let swept_model = MeshedModel::from_exchange_swept(Mesh::D3(cm3), eval, labels, Some(sweep_axis))?;
                let swept_report = update_report_for_2d_sweep(
                    report,
                    swept_model.mesh().as_ref(),
                    &swept_model.labels,
                    &swept_model.eval,
                    Some(&ho_rep),
                );
                return Ok(swept_model.with_report(swept_report));
            }
            if s.curved && s.geom_order.is_some_and(|g| g >= 3) {
                let Mesh::D2(cm2) = &mesh else {
                    return Err(Error::Invalid("2D sweep requires a 2D mesh".into()));
                };
                let (cm3, ho_rep) = femcore::meshing::curve_ho::extrude_cell_mesh_3d_ho(
                    cm2,
                    &ls,
                    0.0,
                    sweep_axis,
                    Some((&eval, &labels)),
                )
                .map_err(mesh_error)?;
                let swept_model = MeshedModel::from_exchange_swept(Mesh::D3(cm3), eval, labels, Some(sweep_axis))?;
                let swept_report = update_report_for_2d_sweep(
                    report,
                    swept_model.mesh().as_ref(),
                    &swept_model.labels,
                    &swept_model.eval,
                    Some(&ho_rep),
                );
                return Ok(swept_model.with_report(swept_report));
            }
            let mut sm = triangulate_2d_for_sweep(&mesh)?;
            // numbered in the order of their coordinates, so that opposite side walls of a periodic cell are cut the same way
            // and a Floquet condition can pair them (`sort_nodes`)
            sm = femcore::meshing::geomdrive::sort_nodes(&sm);
            sm = femcore::meshing::mesher::extrude_axis_with_remap_periodic(
                &sm,
                &ls,
                0.0,
                sweep_axis,
                Some((&eval, &labels)),
            )
            .map_err(mesh_error)?;
            let swept_model = MeshedModel::new_swept(sm, eval, labels, Some(sweep_axis))?;
            let swept_report = update_report_for_2d_sweep(
                report,
                swept_model.mesh().as_ref(),
                &swept_model.labels,
                &swept_model.eval,
                None,
            );
            return Ok(swept_model.with_report(swept_report));
        }
        Ok(MeshedModel::from_exchange_swept(mesh, eval, labels, None)?.with_report(report))
    }
}

fn triangulate_2d_for_sweep(mesh: &Mesh) -> Result<femcore::mesh::SimplexMesh, Error> {
    use femcore::mesh::cells::CellType;
    let Mesh::D2(cm) = mesh else {
        return Err(Error::Invalid("2D sweep requires a 2D mesh".into()));
    };
    if mesh.is_pure_simplex() {
        return mesh.discretise().map_err(Error::Invalid);
    }
    let n_pts = cm.n_points();
    let area2 = |a: u32, b: u32, c: u32| -> f64 {
        let (pa, pb, pc) = (cm.points[a as usize], cm.points[b as usize], cm.points[c as usize]);
        (pb[0] - pa[0]) * (pc[1] - pa[1]) - (pb[1] - pa[1]) * (pc[0] - pa[0])
    };
    let orient_ccw = |mut tri: [u32; 3]| -> [u32; 3] {
        if area2(tri[0], tri[1], tri[2]) < 0.0 {
            tri.swap(1, 2);
        }
        tri
    };
    let mut cells = Vec::with_capacity(cm.n_cells() * 3);
    let mut cell_labels = Vec::with_capacity(cm.n_cells() * 2);
    for c in 0..cm.n_cells() {
        let vs = cm.cell(c);
        let lab = cm.label[c];
        if let Some(&bad) = vs.iter().find(|&&v| (v as usize) >= n_pts) {
            return Err(Error::Invalid(format!("cell {c}: vertex {bad} out of range (n_points = {n_pts})")));
        }
        match cm.types[c] {
            CellType::Tri => {
                if vs.len() != 3 {
                    return Err(Error::Invalid(format!("cell {c}: wrong node count {}", vs.len())));
                }
                cells.extend_from_slice(vs);
                cell_labels.push(lab);
            }
            CellType::Quad => {
                if vs.len() != 4 {
                    return Err(Error::Invalid(format!("cell {c}: wrong node count {}", vs.len())));
                }
                let (v0, v1, v2, v3) = (vs[0], vs[1], vs[2], vs[3]);
                let a02_a = area2(v0, v1, v2);
                let a02_b = area2(v0, v2, v3);
                let tris = if a02_a != 0.0 && a02_b != 0.0 && a02_a.signum() == a02_b.signum() {
                    [orient_ccw([v0, v1, v2]), orient_ccw([v0, v2, v3])]
                } else {
                    let a13_a = area2(v1, v2, v3);
                    let a13_b = area2(v1, v3, v0);
                    if a13_a != 0.0 && a13_b != 0.0 && a13_a.signum() == a13_b.signum() {
                        [orient_ccw([v1, v2, v3]), orient_ccw([v1, v3, v0])]
                    } else {
                        [orient_ccw([v0, v1, v2]), orient_ccw([v0, v2, v3])]
                    }
                };
                for t in tris {
                    cells.extend_from_slice(&t);
                    cell_labels.push(lab);
                }
            }
            other => {
                return Err(Error::Invalid(format!("2D sweep does not support {other:?} cell at index {c}")));
            }
        }
    }
    let mut facets = Vec::with_capacity(cm.n_facets() * 2);
    let mut facet_labels = Vec::with_capacity(cm.n_facets());
    for f in 0..cm.n_facets() {
        let fv = cm.facet(f);
        if fv.len() != 2 {
            return Err(Error::Invalid(format!("2D sweep requires 2-node edge facets; facet {f} has {}", fv.len())));
        }
        if let Some(&bad) = fv.iter().find(|&&v| (v as usize) >= n_pts) {
            return Err(Error::Invalid(format!("facet {f}: vertex {bad} out of range (n_points = {n_pts})")));
        }
        facets.extend_from_slice(fv);
        facet_labels.push(cm.facet_label[f]);
    }
    if cells.is_empty() || facets.is_empty() {
        return Err(Error::Invalid("the mesh has no cells or no boundary elements".into()));
    }
    let points: Vec<f64> = cm.points.iter().flat_map(|p| p.iter().copied()).collect();
    let mut sm = femcore::mesh::SimplexMesh::new(2, points, cells, cell_labels, facets, facet_labels);
    if !cm.edge_nodes.is_empty() {
        let nodes: Vec<([u32; 2], [f64; 3])> = cm.edge_nodes.iter().map(|&(pr, p)| (pr, [p[0], p[1], 0.0])).collect();
        sm.set_edge_nodes(&nodes);
        if !cm.qp_edges.is_empty() {
            sm.set_qp_edges(&cm.qp_edges);
        }
    }
    Ok(sm)
}

fn cell_type_key(t: femcore::mesh::cells::CellType) -> &'static str {
    use femcore::mesh::cells::CellType;
    match t {
        CellType::Tri => "tri",
        CellType::Quad => "quad",
        CellType::Tet => "tet",
        CellType::Prism => "prism",
        CellType::Hex => "hex",
    }
}

fn apply_ho_curve_report(
    report: &mut femcore::meshing::request::MeshReport,
    hr: &femcore::meshing::curve_ho::HighOrderCurveReport,
) {
    if let Some(cs) = report.curved.as_mut() {
        if hr.geom_order >= 3 {
            cs.geom_order = Some(hr.geom_order);
        }
        cs.downgraded_cells = cs.downgraded_cells.max(hr.downgraded_cells);
        cs.refined_cells = cs.refined_cells.max(hr.refined_cells);
        cs.inverted_cells = cs.inverted_cells.max(hr.inverted_cells);
    }
    report.warnings.extend(hr.warnings.iter().cloned());
}

fn update_report_for_2d_sweep(
    mut report: femcore::meshing::request::MeshReport,
    mesh: &Mesh,
    labels: &LabelMap,
    eval: &Evaluated,
    ho_report: Option<&femcore::meshing::curve_ho::HighOrderCurveReport>,
) -> femcore::meshing::request::MeshReport {
    use femcore::meshing::request::{mesh_dihedral_stats, mesh_max_surface_deviation, CurvedSummary, DomainReport};
    use std::collections::BTreeMap;

    let Mesh::D3(cm) = mesh else {
        unreachable!("2D swept mesh always converts to Mesh::D3");
    };
    let mut wave_by_id = BTreeMap::new();
    for d in &report.domains {
        if let Some(w) = d.wave_size {
            wave_by_id.insert(d.id, w);
        }
    }
    let mut element_counts = BTreeMap::new();
    for (ct, cnt) in cm.counts() {
        if cnt > 0 {
            element_counts.insert(cell_type_key(ct).to_string(), cnt);
        }
    }
    report.dim = 3;
    report.vertices = cm.n_points();
    report.cells = cm.n_cells();
    report.facets = cm.n_facets();
    report.element_counts = element_counts;
    report.domains = labels
        .domains
        .iter()
        .map(|d| DomainReport {
            id: d.id,
            name: d.name.clone(),
            cells: cm.label.iter().filter(|&&l| l == d.id).count(),
            wave_size: wave_by_id.get(&d.id).copied(),
        })
        .filter(|d| d.cells > 0 || d.wave_size.is_some())
        .collect();
    report.curved = CurvedSummary::from_exchange_mesh(mesh, false);
    report.dihedrals = mesh_dihedral_stats(cm);
    report.metric_dihedrals = femcore::mesh::quality::mesh_metric_dihedral_stats(cm, None);
    report.bl_clamped_fraction = None;
    report.angles_2d = None;
    report.mesher_requested = Some("sweep2d".to_string());
    report.mesher_used = Some("sweep2d".to_string());
    report.fallback_reason = None;
    report.max_surface_deviation = mesh_max_surface_deviation(mesh, labels, eval);
    if let Some(hr) = ho_report {
        apply_ho_curve_report(&mut report, hr);
    }
    report
}

fn update_report_for_restricted_mesh(
    mut report: femcore::meshing::request::MeshReport,
    mesh: &Mesh,
    labels: &LabelMap,
    eval: &Evaluated,
) -> femcore::meshing::request::MeshReport {
    use femcore::meshing::request::{
        mesh_angle_stats_2d, mesh_dihedral_stats, mesh_max_surface_deviation, CurvedSummary,
    };
    use std::collections::BTreeMap;

    let (vertices, cells, facets, cell_labels, element_counts, dihedrals, angles_2d) = match mesh {
        Mesh::D2(cm) => {
            let mut counts = BTreeMap::new();
            for (ct, cnt) in cm.counts() {
                if cnt > 0 {
                    counts.insert(cell_type_key(ct).to_string(), cnt);
                }
            }
            (cm.n_points(), cm.n_cells(), cm.n_facets(), &cm.label, counts, None, mesh_angle_stats_2d(cm))
        }
        Mesh::D3(cm) => {
            let mut counts = BTreeMap::new();
            for (ct, cnt) in cm.counts() {
                if cnt > 0 {
                    counts.insert(cell_type_key(ct).to_string(), cnt);
                }
            }
            (cm.n_points(), cm.n_cells(), cm.n_facets(), &cm.label, counts, mesh_dihedral_stats(cm), None)
        }
    };
    report.vertices = vertices;
    report.cells = cells;
    report.facets = facets;
    report.element_counts = element_counts;
    for d in &mut report.domains {
        d.cells = cell_labels.iter().filter(|&&l| l == d.id).count();
    }
    report.domains.retain(|d| d.cells > 0 || d.wave_size.is_some());
    if report.curved.is_some() {
        report.curved = CurvedSummary::from_exchange_mesh(mesh, false);
    }
    report.dihedrals = dihedrals;
    report.metric_dihedrals = match mesh {
        Mesh::D3(cm) => femcore::mesh::quality::mesh_metric_dihedral_stats(cm, None),
        Mesh::D2(_) => None,
    };
    if report.metric_dihedrals.is_none() {
        report.bl_clamped_fraction = None;
    }
    report.angles_2d = angles_2d;
    report.max_surface_deviation = mesh_max_surface_deviation(mesh, labels, eval);
    report
}

fn build_swept_3d_report(
    model: &MeshedModel,
    eval: &Evaluated,
    labels: &LabelMap,
    sizes: &femcore::meshing::geomdrive3::Sizes3,
    layers: &[crate::project::SweepLayer],
    sweep_axis: geom::model::Axis,
    pml_rep: Option<&femcore::meshing::pml_geom::PmlReport>,
) -> femcore::meshing::request::MeshReport {
    use femcore::meshing::request::{CurvedSummary, DomainReport, MeshReport};
    use geom::model::RegionKind;
    use std::collections::{BTreeMap, HashMap, HashSet};

    let Mesh::D3(cm) = model.mesh().as_ref() else {
        unreachable!("3D swept model always holds Mesh::D3");
    };
    let mut element_counts = BTreeMap::new();
    for (ct, cnt) in cm.counts() {
        if cnt > 0 {
            element_counts.insert(cell_type_key(ct).to_string(), cnt);
        }
    }
    let domains = labels
        .domains
        .iter()
        .map(|d| DomainReport {
            id: d.id,
            name: d.name.clone(),
            cells: cm.label.iter().filter(|&&l| l == d.id).count(),
            wave_size: sizes.region_h.get(d.region as usize).copied().filter(|w| w.is_finite()),
        })
        .filter(|d| d.cells > 0 || d.wave_size.is_some())
        .collect();

    let mut pml_warnings = Vec::new();
    let mut min_pml_layers: Option<usize> = None;
    for p in eval.pml_regions() {
        let n = (p.layers.round() as usize).max(1);
        if n < 5 {
            min_pml_layers = Some(min_pml_layers.map_or(n, |cur| cur.min(n)));
        }
    }
    if let Some(n) = min_pml_layers {
        pml_warnings.push(format!(
            "absorbing layer uses {n} (< 5) layer(s); at least 5-6 layers are recommended to suppress discretization reflection"
        ));
    }

    let mut warnings = Vec::new();
    for rule in eval.size_rules() {
        let name = eval.list.features.iter().find(|f| f.id == rule.feature).map_or(String::new(), |f| f.name.clone());
        if rule.min_layers.is_some() {
            warnings
                .push(format!("size rule '{name}': min_layers has no effect in the 3D swept mesher and is ignored"));
        } else if matches!(rule.entities.kind, EntityKind::Regions | EntityKind::Vertices) && rule.max_dev.is_some() {
            warnings.push(format!(
                "size rule '{name}': max_deviation applies to curved faces or edges, not to regions or vertices, and is ignored here"
            ));
        }
    }

    let plain_layers = layers
        .iter()
        .all(|l| l.fill.is_none() && l.regions.as_ref().is_none_or(|m| m.is_empty()) && l.domain_offset == 0);
    let ax_idx = sweep_axis.index();
    let mut lo_cad = f64::INFINITY;
    let mut hi_cad = f64::NEG_INFINITY;
    let nr = eval.regions().len().min(labels.domains.len());
    for r in 0..nr {
        if sizes.skip.get(r).copied().unwrap_or(false) {
            continue;
        }
        let reg = &eval.regions()[r];
        if matches!(reg.kind, RegionKind::Hole | RegionKind::Void) || reg.bbox.is_empty() {
            continue;
        }
        lo_cad = lo_cad.min(reg.bbox.lo[ax_idx]);
        hi_cad = hi_cad.max(reg.bbox.hi[ax_idx]);
    }
    let sweep_total: f64 = layers.iter().map(|l| l.thickness).sum();
    let cad_span = hi_cad - lo_cad;
    let full_unremapped_sweep =
        plain_layers && cad_span.is_finite() && cad_span > 0.0 && (sweep_total - cad_span).abs() <= 1e-3 * cad_span;

    if full_unremapped_sweep {
        let mut vol_by_dom: HashMap<i32, f64> = HashMap::new();
        let mut cnt_by_dom: HashMap<i32, usize> = HashMap::new();
        for c in 0..cm.n_cells() {
            let lab = cm.label[c];
            *cnt_by_dom.entry(lab).or_insert(0) += 1;
            *vol_by_dom.entry(lab).or_insert(0.0) += cm.measure(c);
        }
        let cx = eval.complex();
        let mut min_curv_radius = vec![f64::INFINITY; eval.regions().len()];
        if cm.edge_nodes.is_empty() {
            for (fi, f) in cx.faces.iter().enumerate() {
                if let Some(rad) = cx.facet_radius(fi as u32).filter(|&x| x > 0.0 && x.is_finite()) {
                    for r in [f.first, f.second].into_iter().flatten() {
                        if (r as usize) < min_curv_radius.len() {
                            min_curv_radius[r as usize] = min_curv_radius[r as usize].min(rad);
                        }
                    }
                }
            }
        }
        for (r, &r_curv) in min_curv_radius.iter().enumerate().take(nr) {
            if sizes.skip.get(r).copied().unwrap_or(false) {
                continue;
            }
            let reg = &eval.regions()[r];
            if matches!(reg.kind, RegionKind::Hole | RegionKind::Void) {
                continue;
            }
            let v_cad = reg.measure;
            if !v_cad.is_finite() || v_cad <= 0.0 {
                continue;
            }
            let dom_id = labels.domains[r].id;
            let v_mesh = vol_by_dom.get(&dom_id).copied().unwrap_or(0.0);
            let rel_diff = (v_mesh - v_cad).abs() / v_cad;
            let mut tol_rel = 0.01_f64;
            let n_dom = cnt_by_dom.get(&dom_id).copied().unwrap_or(0);
            if r_curv.is_finite() && n_dom > 0 && v_mesh > 0.0 {
                let h_char = (12.0 * v_mesh / (n_dom as f64)).cbrt();
                let chord_sag = 0.8 * (h_char / r_curv).powi(2);
                tol_rel = tol_rel.max(chord_sag.min(0.08));
            }
            if rel_diff > tol_rel {
                warnings.push(format!(
                    "region '{}' meshed volume ({v_mesh:.4e} m^3) differs from CAD volume ({v_cad:.4e} m^3) by {:.2}%",
                    reg.name,
                    100.0 * rel_diff
                ));
            }
        }

        let cx = eval.complex();
        let emitted_facets: HashSet<i32> = cm.facet_label.iter().copied().collect();
        let meshed_doms: HashSet<i32> = cm.label.iter().copied().collect();
        let is_skip = |r: u32| sizes.skip.get(r as usize).copied().unwrap_or(false);
        let is_hole = |r: u32| {
            (r as usize) < eval.regions().len()
                && matches!(eval.regions()[r as usize].kind, RegionKind::Hole | RegionKind::Void)
        };
        let is_pml = |r: u32| (r as usize) < eval.regions().len() && eval.regions()[r as usize].kind == RegionKind::Pml;
        let is_meshed = |r: u32| {
            (r as usize) < labels.domains.len() && !is_skip(r) && meshed_doms.contains(&labels.domains[r as usize].id)
        };
        for b in &labels.boundaries {
            if emitted_facets.contains(&b.id) {
                continue;
            }
            let expected_in_mesh = b.entities.iter().any(|&fi| {
                let Some(f) = cx.faces.get(fi as usize) else {
                    return false;
                };
                if !f.area.is_finite() || f.area <= 0.0 {
                    return false;
                }
                let adj: Vec<u32> = [f.first, f.second].into_iter().flatten().filter(|&r| !is_hole(r)).collect();
                !adj.is_empty() && adj.iter().any(|&r| !is_pml(r)) && adj.iter().all(|&r| is_meshed(r))
            });
            if expected_in_mesh {
                warnings.push(format!(
                    "boundary '{}' (label {}) adjacent to meshed region(s) has 0 facets in the 3D mesh",
                    b.name, b.id
                ));
            }
        }
    }

    let curved = if !cm.edge_nodes.is_empty() || !cm.quad_face_nodes.is_empty() || cm.has_high_order_geom() {
        CurvedSummary::from_mixed_mesh(&model.mixed_mesh())
    } else {
        None
    };

    MeshReport {
        dim: 3,
        vertices: cm.n_points(),
        cells: cm.n_cells(),
        facets: cm.n_facets(),
        element_counts,
        domains,
        adaptation: None,
        structured_layers: pml_rep.map(|pr| pr.layers3.to_vec()),
        min_pml_scaled_jacobian: pml_rep.and_then(|pr| pr.min_pml_scaled_jacobian),
        pml_warnings,
        curved,
        dihedrals: femcore::meshing::request::mesh_dihedral_stats(cm),
        metric_dihedrals: femcore::mesh::quality::mesh_metric_dihedral_stats(cm, None),
        bl_clamped_fraction: None,
        angles_2d: None,
        mesher_requested: Some("sweep3d".to_string()),
        mesher_used: Some("sweep3d".to_string()),
        fallback_reason: None,
        max_surface_deviation: femcore::meshing::request::mesh_max_surface_deviation(
            model.mesh().as_ref(),
            labels,
            eval,
        ),
        warnings,
    }
}

impl MeshedModel {
    /// A second handle on the same mesh, geometry and names (the arrays are shared, not copied): what a chain given a borrowed model
    /// keeps in its table of the meshes each physics was solved on.
    pub(crate) fn shallow_clone(&self) -> MeshedModel {
        let solver = std::sync::OnceLock::new();
        if let Some(s) = self.solver.get() {
            let _ = solver.set(s.clone());
        }
        let mixed = std::sync::OnceLock::new();
        if let Some(mx) = self.mixed.get() {
            let _ = mixed.set(mx.clone());
        }
        let canonical_blake3 = std::sync::OnceLock::new();
        if let Some(h) = self.canonical_blake3.get() {
            let _ = canonical_blake3.set(h.clone());
        }
        MeshedModel {
            mesh: self.mesh.clone(),
            prepared: self.prepared.clone(),
            eval: self.eval.clone(),
            labels: self.labels.clone(),
            sweep_axis: self.sweep_axis,
            ends: self.ends,
            ends_3d: self.ends_3d.clone(),
            report: self.report.clone(),
            amr_adapted: self.amr_adapted,
            solver,
            mixed,
            canonical_blake3,
        }
    }

    /// The model with only the cells of the regions `active` names (region names or `name*` patterns, ADR 135): the other cells are dropped,
    /// the labels and names of the model are kept (so a field transfer still pairs regions by name). The model itself when every cell is
    /// already active.
    pub fn restrict_to_active(self, active: &[String]) -> Result<MeshedModel, Error> {
        let mut keep: Vec<i32> = vec![];
        for pattern in active {
            keep.extend(resolve_domains(&self.labels, pattern)?);
        }
        keep.sort_unstable();
        keep.dedup();
        let all_active = match self.mesh.as_ref() {
            Mesh::D2(cm) => cm.label.iter().all(|l| keep.binary_search(l).is_ok()),
            Mesh::D3(cm) => cm.label.iter().all(|l| keep.binary_search(l).is_ok()),
        };
        if all_active {
            return Ok(self);
        }
        let mut mesh = femcore::transfer::restrict_to_domains(&self.mesh, &keep)
            .map_err(|e| Error::invalid(format!("active_domains {active:?}: {e}")))?;
        match &mut mesh {
            Mesh::D2(cm) => {
                let existing: std::collections::HashSet<[u32; 2]> = (0..cm.n_facets())
                    .map(|f| {
                        let fv = cm.facet(f);
                        [fv[0].min(fv[1]), fv[0].max(fv[1])]
                    })
                    .collect();
                let missing: Vec<[u32; 2]> = cm
                    .boundary_faces_ordered()
                    .into_iter()
                    .filter_map(|fv| {
                        if fv.len() == 2 {
                            let k = [fv[0].min(fv[1]), fv[0].max(fv[1])];
                            (!existing.contains(&k)).then_some([fv[0], fv[1]])
                        } else {
                            None
                        }
                    })
                    .collect();
                if !missing.is_empty() {
                    let b = self.eval.bounds();
                    let scale = (b.hi[0] - b.lo[0]).max(b.hi[2] - b.lo[2]).max(1e-30);
                    let max_dev = 1e-4 * scale;
                    let tol = 1e-6 * scale;
                    let mut chains: Vec<(usize, i32, Vec<[f64; 2]>)> = Vec::new();
                    for (i, ed) in self.eval.edges().iter().enumerate() {
                        let Some(label) = self.labels.label_of_edge(i as u32) else {
                            continue;
                        };
                        let mut pts: Vec<[f64; 2]> = self
                            .eval
                            .discretize_edge(i as u32, geom::query::DiscretizeOpts { max_dev, max_len: scale })
                            .into_iter()
                            .map(|(_, p)| [p[0], p[2]])
                            .collect();
                        if let Some(first) = pts.first_mut() {
                            let p0 = self.eval.vertices()[ed.v0 as usize].p;
                            *first = [p0[0], p0[2]];
                        }
                        if let Some(last) = pts.last_mut() {
                            let p1 = self.eval.vertices()[ed.v1 as usize].p;
                            *last = [p1[0], p1[2]];
                        }
                        chains.push((i, label, pts));
                    }
                    let dist_seg = |p: [f64; 2], a: [f64; 2], b: [f64; 2]| -> f64 {
                        let (ab, ap) = ([b[0] - a[0], b[1] - a[1]], [p[0] - a[0], p[1] - a[1]]);
                        let l2 = ab[0] * ab[0] + ab[1] * ab[1];
                        let t = if l2 > 0.0 { ((ap[0] * ab[0] + ap[1] * ab[1]) / l2).clamp(0.0, 1.0) } else { 0.0 };
                        ((a[0] + t * ab[0] - p[0]).powi(2) + (a[1] + t * ab[1] - p[1]).powi(2)).sqrt()
                    };
                    for [a, b_v] in missing {
                        let pa = cm.points[a as usize];
                        let pb = cm.points[b_v as usize];
                        let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
                        let mut best: Option<(f64, usize, i32)> = None;
                        for &(part, label, ref pts) in &chains {
                            for seg in pts.windows(2) {
                                let d = dist_seg(mid, seg[0], seg[1]);
                                if best.is_none_or(|(bd, bp, _)| d < bd - tol || (d <= bd + tol && part >= bp)) {
                                    best = Some((d, part, label));
                                }
                            }
                        }
                        if let Some((_, _, lab)) = best {
                            cm.push_facet(&[a, b_v], lab);
                        }
                    }
                }
            }
            Mesh::D3(cm) => {
                let fkey = |vs: &[u32]| -> [u32; 4] {
                    let mut k = [u32::MAX; 4];
                    k[..vs.len().min(4)].copy_from_slice(&vs[..vs.len().min(4)]);
                    k[..vs.len().min(4)].sort_unstable();
                    k
                };
                let existing: std::collections::HashSet<[u32; 4]> =
                    (0..cm.n_facets()).map(|f| fkey(cm.facet(f))).collect();
                let missing: Vec<Vec<u32>> =
                    cm.boundary_faces_ordered().into_iter().filter(|fv| !existing.contains(&fkey(fv))).collect();
                if !missing.is_empty() && self.eval.list.dim == 3 {
                    let cx = self.eval.complex();
                    let nf = cx.facet_count();
                    for fv in missing {
                        let mut mid = [0.0_f64; 3];
                        for &v in &fv {
                            let p = cm.points[v as usize];
                            mid[0] += p[0] / (fv.len() as f64);
                            mid[1] += p[1] / (fv.len() as f64);
                            mid[2] += p[2] / (fv.len() as f64);
                        }
                        let mut best: Option<(f64, i32)> = None;
                        for fi in 0..nf as u32 {
                            let Some(lab) = self.labels.label_of_edge(fi) else {
                                continue;
                            };
                            let q = cx.facet_project(fi, mid);
                            let d =
                                ((q[0] - mid[0]).powi(2) + (q[1] - mid[1]).powi(2) + (q[2] - mid[2]).powi(2)).sqrt();
                            if best.is_none_or(|(bd, _)| d < bd) {
                                best = Some((d, lab));
                            }
                        }
                        if let Some((_, lab)) = best {
                            cm.push_facet(&fv, lab);
                        }
                    }
                }
            }
        }
        let report = self.report.map(|r| update_report_for_restricted_mesh(r, &mesh, &self.labels, &self.eval));
        let mesh = Arc::new(mesh);
        let prepared = Arc::new(nyx_physics::PreparedMesh::new(mesh.clone()));
        Ok(MeshedModel {
            mesh,
            prepared,
            eval: self.eval,
            labels: self.labels,
            sweep_axis: self.sweep_axis,
            ends: self.ends,
            ends_3d: self.ends_3d,
            report,
            amr_adapted: self.amr_adapted,
            solver: std::sync::OnceLock::new(),
            mixed: std::sync::OnceLock::new(),
            canonical_blake3: std::sync::OnceLock::new(),
        })
    }

    /// The canonical names of the regions by label (what a cross-mesh transfer pairs cells by).
    pub fn domain_name_map(&self) -> std::collections::BTreeMap<i32, String> {
        self.regions().into_iter().collect()
    }

    /// The canonical names of the boundaries by label.
    pub fn boundary_name_map(&self) -> std::collections::BTreeMap<i32, String> {
        self.boundary_names().into_iter().collect()
    }

    /// Selectors, simplest first, that pick exactly the boundaries with these numbers; empty when no selector does. What the window offers
    /// after a click on the mesh.
    pub fn suggest(&self, labels: &[i32]) -> Vec<String> {
        if let Some((a, b)) = self.ends {
            let (min_name, max_name) = sweep_end_names(self.sweep_axis.unwrap_or(geom::model::Axis::Y));
            if labels == [a] {
                return vec![min_name.into()];
            }
            if labels == [b] {
                return vec![max_name.into()];
            }
        }
        let ids: Vec<u32> = self
            .labels
            .boundaries
            .iter()
            .filter(|b| labels.contains(&b.id))
            .flat_map(|b| b.entities.iter().copied())
            .collect();
        if ids.is_empty() {
            return vec![];
        }
        let kind = if self.eval.complex().dim == 3 { EntityKind::Faces } else { EntityKind::Edges };
        let set = geom::select::EntitySet::new(kind, ids);
        let mut out: Vec<String> = self.eval.suggest(&set).iter().map(|s| s.to_string()).collect();
        out.dedup();
        out.truncate(6);
        out
    }

    /// The names of the boundaries with their numbers (a boundary name may stand for several numbers).
    pub fn boundary_names(&self) -> Vec<(i32, String)> {
        self.labels.boundaries.iter().map(|b| (b.id, b.name.clone())).collect()
    }
}

/// Resolves the snapshot's primary mixed discretisation and any per-physics own discretisations.
pub(crate) fn snapshot_mixed_mesh(
    model: &Arc<MeshedModel>,
    results: &[(String, &nyx_physics::SolveResult)],
    own_models: &std::collections::BTreeMap<String, Arc<MeshedModel>>,
) -> (
    Arc<femcore::mesh::MixedDiscretisation>,
    std::collections::BTreeMap<String, Arc<femcore::mesh::MixedDiscretisation>>,
) {
    let mut own_mixed = std::collections::BTreeMap::new();
    let mut primary = model.mixed_mesh();
    for (code, res) in results {
        if let Some(om) = own_models.get(code) {
            own_mixed.insert(code.clone(), om.result_mixed_mesh(res));
        } else {
            let rm = model.result_mixed_mesh(res);
            if !Arc::ptr_eq(&rm, &primary) {
                primary = rm;
            }
        }
    }
    (primary, own_mixed)
}
