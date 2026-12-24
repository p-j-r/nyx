// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Mesh-free planar conductor & layered-stack model extraction (`PlanarModel`) directly from an
//! evaluated CAD complex (`Evaluated` + `LabelMap`) and 2D conformal overlay mesh (`SimplexMesh`),
//! with **zero 3D tetrahedra**.

use crate::mesh::SimplexMesh;
use crate::meshing::physics_size::PhysicsSizing;
use crate::meshing::sheet3d::build_sized_overlay_mesh_2d;
use crate::meshing::{MeshPlan, Sizing};
use crate::planar::stack::{DielectricLayer, LayeredStack};
use geom::complex::FaceGeom;
use geom::eval::Evaluated;
use geom::labels::LabelMap;
use geom::math::Aabb;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::fmt;

/// Error returned while auditing or extracting a mesh-free [`PlanarModel`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PlanarBuildError {
    /// Geometry or stack features are outside the planar zero-thickness sheet model
    /// (maps to `nyx_physics::Error::Unsupported`).
    Unsupported(String),
    /// Invalid geometry, missing labels, or malformed parameters
    /// (maps to `nyx_physics::Error::Invalid`).
    Invalid(String),
}

impl fmt::Display for PlanarBuildError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unsupported(msg) => write!(f, "unsupported: {msg}"),
            Self::Invalid(msg) => f.write_str(msg),
        }
    }
}

impl std::error::Error for PlanarBuildError {}

impl From<PlanarBuildError> for String {
    fn from(err: PlanarBuildError) -> Self {
        err.to_string()
    }
}

/// Dielectric and magnetic material properties resolved per 3D layer domain.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct LayerPropInput {
    pub eps_r: f64,
    pub mu_r: f64,
    pub tan_delta: f64,
    #[serde(default)]
    pub sigma: f64,
    #[serde(default)]
    pub eps_tensor: Option<[[f64; 3]; 3]>,
}

impl Default for LayerPropInput {
    fn default() -> Self {
        Self {
            eps_r: 1.0,
            mu_r: 1.0,
            tan_delta: 0.0,
            sigma: 0.0,
            eps_tensor: None,
        }
    }
}

/// Options controlling [`PlanarModel`] construction.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PlanarModelOptions {
    /// Whether to generate coarse lateral PEC side-wall triangles when `side_walls_pec` is `true`.
    pub generate_box_walls: bool,
    /// Target triangle count across all four vertical enclosure walls (default `256`).
    pub target_wall_panels: usize,
}

impl Default for PlanarModelOptions {
    fn default() -> Self {
        Self {
            generate_box_walls: true,
            target_wall_panels: 256,
        }
    }
}

/// One oriented triangle on the planar conductor sheet at $z = z_{\text{sheet}}$.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TriPanel {
    pub verts: [usize; 3],
    pub centroid: [f64; 3],
    pub area: f64,
    pub sheet_label: Option<i32>,
    pub conductor_id: usize,
}

/// One interior Rao-Wilton-Glisson (RWG) edge basis shared by two coplanar conductor [`TriPanel`]s.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RwgEdge {
    pub v0: usize,
    pub v1: usize,
    pub t_plus: usize,
    pub t_minus: usize,
    pub opp_plus: usize,
    pub opp_minus: usize,
    pub length: f64,
    pub centroid: [f64; 3],
    pub sheet_label: i32,
}

/// One coarse triangle on the four vertical PEC lateral walls of an enclosed cavity box.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BoxWallPanel {
    pub verts: [usize; 3],
    pub centroid: [f64; 3],
    pub area: f64,
    pub normal: [f64; 3],
}

/// Mesh-free planar electromagnetic model containing conformal 2D sheet triangles, RWG edges,
/// BFS conductor islands, generalized $M$-layer stack, and optional coarse PEC enclosure walls.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PlanarModel {
    /// 3D vertex coordinates `[x, y, z]`. Indices `0..n_sheet_vertices` belong to the sheet mesh;
    /// indices `n_sheet_vertices..` (if any) belong to lateral PEC [`Self::wall_panels`].
    pub vertices: Vec<[f64; 3]>,
    pub n_sheet_vertices: usize,
    pub panels: Vec<TriPanel>,
    pub edges: Vec<RwgEdge>,
    /// Connected conductor components via BFS over shared RWG edges (`F` charge-neutrality index).
    pub component_tris: Vec<Vec<usize>>,
    pub wall_panels: Vec<BoxWallPanel>,
    pub stack: LayeredStack,
    pub sheet_names: BTreeMap<i32, String>,
    pub domain_names: BTreeMap<i32, String>,
}

impl PlanarModel {
    /// Extracts a deterministic, mesh-free [`PlanarModel`] directly from an evaluated 3D model
    /// using [`build_sized_overlay_mesh_2d`] with **zero 3D tetrahedra**.
    #[allow(clippy::too_many_arguments)]
    pub fn from_evaluated(
        ev: &Evaluated,
        labels: &LabelMap,
        plan: &MeshPlan,
        waves: Option<(&Sizing, &PhysicsSizing)>,
        layer_props: &BTreeMap<i32, LayerPropInput>,
        sheet_labels: &BTreeSet<i32>,
        bottom_pec: bool,
        top_pec: bool,
        side_walls_pec: bool,
        opts: &PlanarModelOptions,
    ) -> Result<Self, PlanarBuildError> {
        if ev.list.dim != 3 {
            return Err(PlanarBuildError::Unsupported(format!(
                "planar model extraction from Evaluated requires a 3D model, got dim={}",
                ev.list.dim
            )));
        }
        if ev.complex.is_none() {
            return Err(PlanarBuildError::Invalid(
                "Evaluated model did not reach Tier::Complex".into(),
            ));
        }
        let cx = ev.complex();
        let st = cx.stack.as_ref().ok_or_else(|| {
            PlanarBuildError::Unsupported(
                "planar formulation requires a prismatic layer-stack geometry (non-prismatic / slanted 3D faces are unsupported)"
                    .into(),
            )
        })?;
        if cx.axis != 2 {
            return Err(PlanarBuildError::Unsupported(format!(
                "planar formulation requires Z-axis prismatic layering (got sweep axis {})",
                cx.axis
            )));
        }
        if st.overlay.regions.is_empty() {
            return Err(PlanarBuildError::Unsupported(
                "planar formulation requires an evaluated 2D overlay complex (slab fast-path without overlay is unsupported)"
                    .into(),
            ));
        }
        if cx
            .faces
            .iter()
            .any(|f| matches!(f.geom, FaceGeom::Quadric(_) | FaceGeom::Planar { .. }))
        {
            return Err(PlanarBuildError::Unsupported(
                "planar formulation does not support curved quadrics or non-horizontal planar faces"
                    .into(),
            ));
        }

        // Reject finite metal thickness or substrate over-etch trenches everywhere.
        for (name, &t) in &st.sheet_thickness_m {
            if t > 1.0e-15 {
                return Err(PlanarBuildError::Unsupported(format!(
                    "planar formulation requires zero-thickness sheets; sheet '{name}' has thickness {t:.3e} m > 0"
                )));
            }
        }
        for (name, &e) in &st.sheet_etch_depth_m {
            if e > 1.0e-15 {
                return Err(PlanarBuildError::Unsupported(format!(
                    "planar formulation does not support substrate over-etch; sheet '{name}' has etch_depth {e:.3e} m > 0"
                )));
            }
        }
        for (&lab, &t) in &labels.sheet_thickness_m {
            if t > 1.0e-15 {
                return Err(PlanarBuildError::Unsupported(format!(
                    "planar formulation requires zero-thickness sheets; boundary label {lab} has thickness {t:.3e} m > 0"
                )));
            }
        }
        for (&lab, &e) in &labels.sheet_etch_depth_m {
            if e > 1.0e-15 {
                return Err(PlanarBuildError::Unsupported(format!(
                    "planar formulation requires zero-thickness sheets; boundary label {lab} has etch_depth {e:.3e} m > 0"
                )));
            }
        }
        for sh in &ev.scene().sheets {
            if sh.thickness > 1.0e-15 || sh.etch_depth > 1.0e-15 {
                return Err(PlanarBuildError::Unsupported(format!(
                    "planar formulation requires zero-thickness sheets; scene sheet '{}' has thickness={:.3e} m, etch_depth={:.3e} m",
                    sh.name, sh.thickness, sh.etch_depth
                )));
            }
        }

        let mut face_to_label = vec![0_i32; cx.faces.len()];
        for b in &labels.boundaries {
            for &eid in &b.entities {
                if let Some(slot) = face_to_label.get_mut(eid as usize) {
                    *slot = b.id;
                }
            }
        }
        for (fi, &lab) in face_to_label.iter().enumerate() {
            if lab <= 0 {
                return Err(PlanarBuildError::Invalid(format!(
                    "face {fi} ('{}') has no boundary label in LabelMap",
                    cx.faces[fi].name
                )));
            }
        }

        // Audit active sheet facets directly using `ev` and `cx.faces`.
        let mut active_sheet_faces: Vec<(usize, u32, f64, i32)> = Vec::new();
        for (fi, f) in cx.faces.iter().enumerate() {
            let lab = face_to_label[fi];
            let is_selected = if sheet_labels.is_empty() {
                f.is_sheet()
            } else {
                sheet_labels.contains(&lab)
            };
            if !is_selected {
                if f.is_sheet() && f.is_conductor_cavity() {
                    return Err(PlanarBuildError::Unsupported(format!(
                        "planar formulation does not support finite-thickness conductor cavity sheet '{}'",
                        f.name
                    )));
                }
                continue;
            }
            if !f.is_sheet() || f.is_conductor_cavity() {
                return Err(PlanarBuildError::Unsupported(format!(
                    "active planar boundary '{}' (label {lab}) is not a zero-thickness sheet facet",
                    f.name
                )));
            }
            match f.geom {
                FaceGeom::Cap { cell, z } => {
                    active_sheet_faces.push((fi, cell, z, lab));
                }
                _ => {
                    return Err(PlanarBuildError::Unsupported(format!(
                        "active sheet face '{}' (label {lab}) is non-planar or vertical",
                        f.name
                    )));
                }
            }
        }

        if active_sheet_faces.is_empty() {
            return Err(PlanarBuildError::Invalid(
                "no active zero-thickness planar sheet facets found in evaluated geometry".into(),
            ));
        }

        let z_sheet = active_sheet_faces[0].2;
        let model_diag = ev.bounds().diagonal().max(1.0e-30);
        let z_tol = 1.0e-7 * model_diag;
        for &(fi, _, z, lab) in &active_sheet_faces {
            if (z - z_sheet).abs() > z_tol {
                return Err(PlanarBuildError::Unsupported(format!(
                    "active sheet facets are not coplanar: face '{}' (label {lab}) at z={z:.6e} m vs z_sheet={z_sheet:.6e} m",
                    cx.faces[fi].name
                )));
            }
        }

        // Build 2D conformal overlay mesh (ZERO 3D tetrahedra).
        let m2 = build_sized_overlay_mesh_2d(ev, plan, waves).map_err(|msg| {
            if msg.starts_with("unsupported") {
                PlanarBuildError::Unsupported(msg)
            } else {
                PlanarBuildError::Invalid(msg)
            }
        })?;
        if m2.dim != 2 {
            return Err(PlanarBuildError::Invalid(format!(
                "expected 2D overlay mesh from build_sized_overlay_mesh_2d, got dim={}",
                m2.dim
            )));
        }

        // Map overlay cell -> active sheet label & collect sheet names.
        let mut cell_to_sheet_label: BTreeMap<usize, i32> = BTreeMap::new();
        let mut sheet_names: BTreeMap<i32, String> = BTreeMap::new();
        for &(fi, cell, _, lab) in &active_sheet_faces {
            if let Some(prev) = cell_to_sheet_label.insert(cell as usize, lab) {
                if prev != lab {
                    return Err(PlanarBuildError::Invalid(format!(
                        "overlay cell {cell} has conflicting active sheet labels {prev} and {lab}"
                    )));
                }
            }
            let name = labels
                .name_of_boundary(lab)
                .map(str::to_string)
                .unwrap_or_else(|| cx.faces[fi].name.clone());
            sheet_names.entry(lab).or_insert(name);
        }

        // Extract raw 2D sheet triangles from `m2` matching active overlay cells.
        let mut raw_tris: Vec<([u32; 3], i32)> = Vec::new();
        for ti in 0..m2.n_cells() {
            let ov_c = (m2.cell_labels[ti] - 1) as usize;
            if let Some(&lab) = cell_to_sheet_label.get(&ov_c) {
                let cv = m2.cell(ti);
                raw_tris.push(([cv[0], cv[1], cv[2]], lab));
            }
        }
        if raw_tris.is_empty() {
            return Err(PlanarBuildError::Invalid(
                "2D conformal overlay mesh contains zero active sheet triangles".into(),
            ));
        }

        let (vertices, panels, edges, component_tris) =
            build_sheet_topology_from_2d(&m2.points, &raw_tris, z_sheet)?;

        // Domain mapping: region_idx -> LabelMap domain ID + name.
        let mut reg_to_dom: Vec<i32> = vec![0; cx.regions.len()];
        let mut domain_names: BTreeMap<i32, String> = BTreeMap::new();
        for d in &labels.domains {
            if (d.region as usize) < reg_to_dom.len() {
                reg_to_dom[d.region as usize] = d.id;
            }
            domain_names.insert(d.id, d.name.clone());
        }

        // Sheet lateral bounding box for selecting dominant material directly beneath/above sheet footprint.
        let mut sheet_aabb = Aabb::EMPTY;
        for p in &vertices {
            sheet_aabb.grow(*p);
        }

        // Extract arbitrary M-layer DielectricLayer list ordered ascending bottom-to-top in z.
        let mut layers: Vec<DielectricLayer> = Vec::new();
        for l in &st.layers {
            let dz = l.z1 - l.z0;
            if dz <= z_tol {
                continue;
            }
            let (dom_opt, name) =
                resolve_layer_domain(l, &st.overlay, &reg_to_dom, &domain_names, &sheet_aabb);
            let prop = dom_opt
                .and_then(|id| layer_props.get(&id).copied())
                .unwrap_or_default();
            if !(prop.eps_r.is_finite() && prop.eps_r > 0.0) {
                return Err(PlanarBuildError::Invalid(format!(
                    "layer '{name}' (z=[{:.3e}, {:.3e}]) has invalid eps_r={}",
                    l.z0, l.z1, prop.eps_r
                )));
            }
            if !(prop.mu_r.is_finite() && prop.mu_r > 0.0) {
                return Err(PlanarBuildError::Invalid(format!(
                    "layer '{name}' (z=[{:.3e}, {:.3e}]) has invalid mu_r={}",
                    l.z0, l.z1, prop.mu_r
                )));
            }
            if !(prop.tan_delta.is_finite() && prop.tan_delta >= 0.0) {
                return Err(PlanarBuildError::Invalid(format!(
                    "layer '{name}' (z=[{:.3e}, {:.3e}]) has invalid tan_delta={}",
                    l.z0, l.z1, prop.tan_delta
                )));
            }
            if !(prop.sigma.is_finite() && prop.sigma >= 0.0) {
                return Err(PlanarBuildError::Invalid(format!(
                    "layer '{name}' (z=[{:.3e}, {:.3e}]) has invalid sigma={}",
                    l.z0, l.z1, prop.sigma
                )));
            }
            layers.push(DielectricLayer {
                z0: l.z0,
                z1: l.z1,
                eps_r: prop.eps_r,
                mu_r: prop.mu_r,
                tan_delta: prop.tan_delta,
                sigma: prop.sigma,
                eps_tensor: prop.eps_tensor,
                label: dom_opt,
                name,
            });
        }
        if layers.is_empty() {
            return Err(PlanarBuildError::Invalid(
                "layer stack has zero layers of positive thickness".into(),
            ));
        }

        // Outer half-spaces when !bottom_pec / !top_pec: ambient vacuum unless layer is tagged halfspace/inf.
        let (bot_eps_r, bot_tan_delta, bot_sigma, bot_eps_tensor) = if bottom_pec {
            (1.0, 0.0, 0.0, None)
        } else if is_halfspace_name(&layers[0].name) {
            (
                layers[0].eps_r,
                layers[0].tan_delta,
                layers[0].sigma,
                layers[0].eps_tensor,
            )
        } else {
            (1.0, 0.0, 0.0, None)
        };
        let last_l = layers.last().expect("layers non-empty");
        let (top_eps_r, top_tan_delta, top_sigma, top_eps_tensor) = if top_pec {
            (1.0, 0.0, 0.0, None)
        } else if is_halfspace_name(&last_l.name) {
            (
                last_l.eps_r,
                last_l.tan_delta,
                last_l.sigma,
                last_l.eps_tensor,
            )
        } else {
            (1.0, 0.0, 0.0, None)
        };

        // Lateral enclosure box bounds from overlay region AABBs.
        let mut ov_bb = Aabb::EMPTY;
        for r in &st.overlay.regions {
            ov_bb = ov_bb.union(&r.bbox);
        }
        let box_bounds = if side_walls_pec && !ov_bb.is_empty() {
            Some(([ov_bb.lo[0], ov_bb.hi[0]], [ov_bb.lo[1], ov_bb.hi[1]]))
        } else {
            None
        };

        let stack = LayeredStack {
            layers,
            z_sheet,
            bottom_pec,
            top_pec,
            bot_eps_r,
            bot_tan_delta,
            bot_sigma,
            top_eps_r,
            top_tan_delta,
            top_sigma,
            top_eps_tensor,
            bot_eps_tensor,
            box_bounds,
        };

        let n_sheet_vertices = vertices.len();
        let mut all_vertices = vertices;
        let wall_panels = if side_walls_pec && opts.generate_box_walls {
            generate_box_wall_panels(&stack, &mut all_vertices, opts.target_wall_panels)?
        } else {
            Vec::new()
        };

        Ok(Self {
            vertices: all_vertices,
            n_sheet_vertices,
            panels,
            edges,
            component_tris,
            wall_panels,
            stack,
            sheet_names,
            domain_names,
        })
    }

    /// Builds a [`PlanarModel`] directly from a 2D [`SimplexMesh`] and an explicit [`LayeredStack`].
    ///
    /// Triangles whose `cell_labels[c]` is in `sheet_labels` (or all triangles when
    /// `sheet_labels` is empty) are extracted onto `z = stack.z_sheet`.
    pub fn from_mesh_2d(
        mesh: &SimplexMesh,
        sheet_labels: &BTreeSet<i32>,
        stack: LayeredStack,
        side_walls_pec: bool,
        opts: &PlanarModelOptions,
    ) -> Result<Self, PlanarBuildError> {
        if mesh.dim != 2 {
            return Err(PlanarBuildError::Unsupported(format!(
                "PlanarModel::from_mesh_2d requires a 2D SimplexMesh, got dim={}",
                mesh.dim
            )));
        }
        let mut raw_tris = Vec::new();
        for c in 0..mesh.n_cells() {
            let lab = mesh.cell_labels[c];
            if sheet_labels.is_empty() || sheet_labels.contains(&lab) {
                let cv = mesh.cell(c);
                raw_tris.push(([cv[0], cv[1], cv[2]], lab));
            }
        }
        if raw_tris.is_empty() {
            return Err(PlanarBuildError::Invalid(
                "2D mesh contains no triangles matching sheet_labels".into(),
            ));
        }

        let (mut all_vertices, panels, edges, component_tris) =
            build_sheet_topology_from_2d(&mesh.points, &raw_tris, stack.z_sheet)?;
        let n_sheet_vertices = all_vertices.len();

        let mut sheet_names = BTreeMap::new();
        for p in &panels {
            if let Some(lab) = p.sheet_label {
                sheet_names
                    .entry(lab)
                    .or_insert_with(|| format!("sheet_{lab}"));
            }
        }
        let mut domain_names = BTreeMap::new();
        for l in &stack.layers {
            if let Some(lab) = l.label {
                domain_names.entry(lab).or_insert_with(|| l.name.clone());
            }
        }

        let wall_panels = if side_walls_pec && opts.generate_box_walls {
            generate_box_wall_panels(&stack, &mut all_vertices, opts.target_wall_panels)?
        } else {
            Vec::new()
        };

        Ok(Self {
            vertices: all_vertices,
            n_sheet_vertices,
            panels,
            edges,
            component_tris,
            wall_panels,
            stack,
            sheet_names,
            domain_names,
        })
    }

    /// Builds a [`PlanarModel`] from coplanar sheet facets inside an existing 3D [`SimplexMesh`]
    /// and an explicit [`LayeredStack`].
    pub fn from_sheet_facets_3d(
        mesh: &SimplexMesh,
        sheet_labels: &BTreeSet<i32>,
        stack: LayeredStack,
        side_walls_pec: bool,
        opts: &PlanarModelOptions,
    ) -> Result<Self, PlanarBuildError> {
        if mesh.dim != 3 {
            return Err(PlanarBuildError::Unsupported(format!(
                "PlanarModel::from_sheet_facets_3d requires a 3D SimplexMesh, got dim={}",
                mesh.dim
            )));
        }
        let (lo, hi) = mesh.bbox();
        let diag = ((hi[0] - lo[0]).powi(2) + (hi[1] - lo[1]).powi(2) + (hi[2] - lo[2]).powi(2))
            .sqrt()
            .max(1.0e-30);
        let z_tol = 1.0e-5 * diag;

        let mut pts2 = Vec::with_capacity(mesh.n_points() * 2);
        for i in 0..mesh.n_points() {
            let p = mesh.point(i);
            pts2.push(p[0]);
            pts2.push(p[1]);
        }

        let exterior = mesh.exterior_facets();
        let mut raw_tris = Vec::new();
        for f in 0..mesh.n_facets() {
            let lab = mesh.facet_labels[f];
            let selected = if sheet_labels.is_empty() {
                !exterior[f]
            } else {
                sheet_labels.contains(&lab)
            };
            if !selected {
                continue;
            }
            let fv = mesh.facet(f);
            for &v in fv {
                let z = mesh.point(v as usize)[2];
                if (z - stack.z_sheet).abs() > z_tol {
                    return Err(PlanarBuildError::Unsupported(format!(
                        "3D facet {f} (label {lab}) at z={z:.6e} m is not coplanar with z_sheet={:.6e} m",
                        stack.z_sheet
                    )));
                }
            }
            raw_tris.push(([fv[0], fv[1], fv[2]], lab));
        }
        if raw_tris.is_empty() {
            return Err(PlanarBuildError::Invalid(
                "3D mesh contains no coplanar sheet facets matching sheet_labels".into(),
            ));
        }

        let (mut all_vertices, panels, edges, component_tris) =
            build_sheet_topology_from_2d(&pts2, &raw_tris, stack.z_sheet)?;
        let n_sheet_vertices = all_vertices.len();

        let mut sheet_names = BTreeMap::new();
        for p in &panels {
            if let Some(lab) = p.sheet_label {
                sheet_names
                    .entry(lab)
                    .or_insert_with(|| format!("sheet_{lab}"));
            }
        }
        let mut domain_names = BTreeMap::new();
        for l in &stack.layers {
            if let Some(lab) = l.label {
                domain_names.entry(lab).or_insert_with(|| l.name.clone());
            }
        }

        let wall_panels = if side_walls_pec && opts.generate_box_walls {
            generate_box_wall_panels(&stack, &mut all_vertices, opts.target_wall_panels)?
        } else {
            Vec::new()
        };

        Ok(Self {
            vertices: all_vertices,
            n_sheet_vertices,
            panels,
            edges,
            component_tris,
            wall_panels,
            stack,
            sheet_names,
            domain_names,
        })
    }

    #[inline]
    pub fn z_sheet(&self) -> f64 {
        self.stack.z_sheet
    }

    #[inline]
    pub fn n_panels(&self) -> usize {
        self.panels.len()
    }

    #[inline]
    pub fn n_rwg(&self) -> usize {
        self.edges.len()
    }

    #[inline]
    pub fn n_components(&self) -> usize {
        self.component_tris.len()
    }

    #[inline]
    pub fn panel_vertices_2d(&self, panel_idx: usize) -> [[f64; 2]; 3] {
        let [a, b, c] = self.panels[panel_idx].verts;
        let pa = self.vertices[a];
        let pb = self.vertices[b];
        let pc = self.vertices[c];
        [[pa[0], pa[1]], [pb[0], pb[1]], [pc[0], pc[1]]]
    }

    #[inline]
    pub fn panel_vertices_3d(&self, panel_idx: usize) -> [[f64; 3]; 3] {
        let [a, b, c] = self.panels[panel_idx].verts;
        [self.vertices[a], self.vertices[b], self.vertices[c]]
    }

    pub fn total_sheet_area(&self) -> f64 {
        self.panels.iter().map(|p| p.area).sum()
    }

    pub fn total_wall_area(&self) -> f64 {
        self.wall_panels.iter().map(|w| w.area).sum()
    }

    /// Verifies topological and geometric consistency of vertices, panels, RWG edges, BFS
    /// connected components, and optional side-wall panels.
    pub fn verify_topology(&self) -> Result<(), PlanarBuildError> {
        let nv = self.vertices.len();
        if self.n_sheet_vertices > nv {
            return Err(PlanarBuildError::Invalid(
                "n_sheet_vertices exceeds vertices.len()".into(),
            ));
        }
        let np = self.panels.len();
        if np == 0 {
            return Err(PlanarBuildError::Invalid("PlanarModel has 0 panels".into()));
        }
        let mut seen_tris = vec![false; np];
        for (cid, comp) in self.component_tris.iter().enumerate() {
            if comp.is_empty() {
                return Err(PlanarBuildError::Invalid(format!(
                    "component_tris[{cid}] is empty"
                )));
            }
            for &ti in comp {
                if ti >= np {
                    return Err(PlanarBuildError::Invalid(format!(
                        "component_tris[{cid}] references panel {ti} >= {np}"
                    )));
                }
                if seen_tris[ti] {
                    return Err(PlanarBuildError::Invalid(format!(
                        "panel {ti} appears in multiple components"
                    )));
                }
                if self.panels[ti].conductor_id != cid {
                    return Err(PlanarBuildError::Invalid(format!(
                        "panel {ti} conductor_id {} != component index {cid}",
                        self.panels[ti].conductor_id
                    )));
                }
                seen_tris[ti] = true;
            }
        }
        if seen_tris.iter().any(|&s| !s) {
            return Err(PlanarBuildError::Invalid(
                "some panels are missing from component_tris".into(),
            ));
        }
        for (pi, p) in self.panels.iter().enumerate() {
            for &v in &p.verts {
                if v >= self.n_sheet_vertices {
                    return Err(PlanarBuildError::Invalid(format!(
                        "panel {pi} vertex {v} >= n_sheet_vertices {}",
                        self.n_sheet_vertices
                    )));
                }
            }
            if !(p.area.is_finite() && p.area > 0.0) {
                return Err(PlanarBuildError::Invalid(format!(
                    "panel {pi} has non-positive area {}",
                    p.area
                )));
            }
        }
        for (ei, e) in self.edges.iter().enumerate() {
            if e.v0 >= e.v1 || e.v1 >= self.n_sheet_vertices {
                return Err(PlanarBuildError::Invalid(format!(
                    "RWG edge {ei} invalid vertices ({}, {})",
                    e.v0, e.v1
                )));
            }
            if e.t_plus >= np || e.t_minus >= np || e.t_plus == e.t_minus {
                return Err(PlanarBuildError::Invalid(format!(
                    "RWG edge {ei} invalid triangle pair ({}, {})",
                    e.t_plus, e.t_minus
                )));
            }
            if self.panels[e.t_plus].conductor_id != self.panels[e.t_minus].conductor_id {
                return Err(PlanarBuildError::Invalid(format!(
                    "RWG edge {ei} connects distinct conductor components"
                )));
            }
            if e.opp_plus == e.v0
                || e.opp_plus == e.v1
                || e.opp_minus == e.v0
                || e.opp_minus == e.v1
            {
                return Err(PlanarBuildError::Invalid(format!(
                    "RWG edge {ei} has invalid opposite vertices"
                )));
            }
            if !(e.length.is_finite() && e.length > 0.0) {
                return Err(PlanarBuildError::Invalid(format!(
                    "RWG edge {ei} has non-positive length {}",
                    e.length
                )));
            }
        }
        for (wi, w) in self.wall_panels.iter().enumerate() {
            for &v in &w.verts {
                if v >= nv {
                    return Err(PlanarBuildError::Invalid(format!(
                        "wall panel {wi} vertex {v} >= vertices.len() {nv}"
                    )));
                }
            }
            if !(w.area.is_finite() && w.area > 0.0) {
                return Err(PlanarBuildError::Invalid(format!(
                    "wall panel {wi} has non-positive area {}",
                    w.area
                )));
            }
        }
        Ok(())
    }
}

#[allow(clippy::type_complexity)]
fn build_sheet_topology_from_2d(
    points2: &[f64],
    raw_tris: &[([u32; 3], i32)],
    z_sheet: f64,
) -> Result<(Vec<[f64; 3]>, Vec<TriPanel>, Vec<RwgEdge>, Vec<Vec<usize>>), PlanarBuildError> {
    let mut used_v: BTreeSet<u32> = BTreeSet::new();
    for &(vs, _) in raw_tris {
        for &v in &vs {
            used_v.insert(v);
        }
    }
    let mut sorted_v: Vec<u32> = used_v.into_iter().collect();
    sorted_v.sort_by(|&a, &b| {
        let ax = points2[2 * a as usize];
        let ay = points2[2 * a as usize + 1];
        let bx = points2[2 * b as usize];
        let by = points2[2 * b as usize + 1];
        ax.total_cmp(&bx)
            .then_with(|| ay.total_cmp(&by))
            .then_with(|| a.cmp(&b))
    });

    let mut v_remap: BTreeMap<u32, usize> = BTreeMap::new();
    let mut vertices: Vec<[f64; 3]> = Vec::with_capacity(sorted_v.len());
    for (new_idx, &old_v) in sorted_v.iter().enumerate() {
        v_remap.insert(old_v, new_idx);
        let x = points2[2 * old_v as usize];
        let y = points2[2 * old_v as usize + 1];
        vertices.push([x, y, z_sheet]);
    }

    let mut panels: Vec<TriPanel> = Vec::with_capacity(raw_tris.len());
    for &(vs, lab) in raw_tris {
        let mut a = v_remap[&vs[0]];
        let mut b = v_remap[&vs[1]];
        let mut c = v_remap[&vs[2]];
        if a == b || b == c || c == a {
            continue;
        }
        let pa = vertices[a];
        let pb = vertices[b];
        let pc = vertices[c];
        let det = (pb[0] - pa[0]) * (pc[1] - pa[1]) - (pb[1] - pa[1]) * (pc[0] - pa[0]);
        let area = 0.5 * det.abs();
        if !(area.is_finite() && area > 1.0e-30) {
            continue;
        }
        if det < 0.0 {
            std::mem::swap(&mut b, &mut c);
        }
        // Canonical cyclic rotation starting with smallest vertex index while preserving CCW orientation.
        let mut verts = [a, b, c];
        let min_pos = if verts[1] < verts[0] && verts[1] <= verts[2] {
            1
        } else if verts[2] < verts[0] && verts[2] < verts[1] {
            2
        } else {
            0
        };
        verts.rotate_left(min_pos);
        a = verts[0];
        b = verts[1];
        c = verts[2];
        let centroid = [
            (vertices[a][0] + vertices[b][0] + vertices[c][0]) / 3.0,
            (vertices[a][1] + vertices[b][1] + vertices[c][1]) / 3.0,
            z_sheet,
        ];
        panels.push(TriPanel {
            verts,
            centroid,
            area,
            sheet_label: Some(lab),
            conductor_id: 0,
        });
    }
    if panels.is_empty() {
        return Err(PlanarBuildError::Invalid(
            "no non-degenerate sheet triangles found".into(),
        ));
    }

    panels.sort_by(|a, b| {
        a.sheet_label
            .cmp(&b.sheet_label)
            .then_with(|| a.verts.cmp(&b.verts))
    });

    // Build deterministic edge incidence map: (v_lo, v_hi) -> Vec<(tri_idx, opp_vert, fwd)>
    let mut edge_map: BTreeMap<(usize, usize), Vec<(usize, usize, bool)>> = BTreeMap::new();
    for (ti, pan) in panels.iter().enumerate() {
        let [v0, v1, v2] = pan.verts;
        for (a, b, opp) in [(v0, v1, v2), (v1, v2, v0), (v2, v0, v1)] {
            let key = (a.min(b), a.max(b));
            edge_map.entry(key).or_default().push((ti, opp, a < b));
        }
    }

    let n_tri = panels.len();
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n_tri];
    let mut edges: Vec<RwgEdge> = Vec::new();

    for (&(v0, v1), inc) in &edge_map {
        if inc.len() != 2 {
            continue;
        }
        let (t0, opp0, fwd0) = inc[0];
        let (t1, opp1, fwd1) = inc[1];
        adj[t0].push(t1);
        adj[t1].push(t0);

        let ((t_plus, opp_plus), (t_minus, opp_minus)) = if fwd0 && !fwd1 {
            ((t0, opp0), (t1, opp1))
        } else if fwd1 && !fwd0 {
            ((t1, opp1), (t0, opp0))
        } else if t0 < t1 {
            ((t0, opp0), (t1, opp1))
        } else {
            ((t1, opp1), (t0, opp0))
        };

        let p0 = vertices[v0];
        let p1 = vertices[v1];
        let length = (p1[0] - p0[0]).hypot(p1[1] - p0[1]);
        let centroid = [0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1]), z_sheet];
        let sheet_label = panels[t_plus].sheet_label.unwrap_or(0);
        edges.push(RwgEdge {
            v0,
            v1,
            t_plus,
            t_minus,
            opp_plus,
            opp_minus,
            length,
            centroid,
            sheet_label,
        });
    }

    for nbrs in &mut adj {
        nbrs.sort_unstable();
        nbrs.dedup();
    }

    // BFS connected conductor components (`F` mapping).
    let mut visited = vec![false; n_tri];
    let mut component_tris: Vec<Vec<usize>> = Vec::new();
    for root in 0..n_tri {
        if visited[root] {
            continue;
        }
        visited[root] = true;
        let mut comp = vec![root];
        let mut q = VecDeque::from([root]);
        while let Some(cur) = q.pop_front() {
            for &nb in &adj[cur] {
                if !visited[nb] {
                    visited[nb] = true;
                    comp.push(nb);
                    q.push_back(nb);
                }
            }
        }
        comp.sort_unstable();
        let comp_id = component_tris.len();
        for &ti in &comp {
            panels[ti].conductor_id = comp_id;
        }
        component_tris.push(comp);
    }

    Ok((vertices, panels, edges, component_tris))
}

fn is_halfspace_name(name: &str) -> bool {
    let low = name.to_ascii_lowercase();
    low.contains("halfspace") || low.contains("inf")
}

/// Resolves the dominant 3D region domain ID for a stack layer, prioritizing overlay cells
/// overlapping the sheet lateral bounding box so outer airbox padding does not shadow a die substrate.
fn resolve_layer_domain(
    layer: &geom::stack::Layer,
    overlay: &geom::complex::Complex,
    reg_to_dom: &[i32],
    domain_names: &BTreeMap<i32, String>,
    sheet_aabb: &Aabb,
) -> (Option<i32>, String) {
    let mut area_under_sheet: BTreeMap<i32, f64> = BTreeMap::new();
    let mut area_global: BTreeMap<i32, f64> = BTreeMap::new();

    for (c, &reg_opt) in layer.region_of.iter().enumerate() {
        let Some(r) = reg_opt else { continue };
        let dom_id = reg_to_dom.get(r as usize).copied().unwrap_or(0);
        if dom_id <= 0 {
            continue;
        }
        let cell = &overlay.regions[c];
        let cell_area = cell.measure.max(0.0);
        if cell_area <= 0.0 {
            continue;
        }
        *area_global.entry(dom_id).or_insert(0.0) += cell_area;

        let dx = (cell.bbox.hi[0].min(sheet_aabb.hi[0]) - cell.bbox.lo[0].max(sheet_aabb.lo[0]))
            .max(0.0);
        let dy = (cell.bbox.hi[1].min(sheet_aabb.hi[1]) - cell.bbox.lo[1].max(sheet_aabb.lo[1]))
            .max(0.0);
        let box_ov = dx * dy;
        if box_ov > 0.0 {
            let cell_box_area = ((cell.bbox.hi[0] - cell.bbox.lo[0])
                * (cell.bbox.hi[1] - cell.bbox.lo[1]))
                .max(1.0e-30);
            let frac = (box_ov / cell_box_area).min(1.0);
            *area_under_sheet.entry(dom_id).or_insert(0.0) += cell_area * frac;
        }
    }

    let weights = if !area_under_sheet.is_empty() {
        &area_under_sheet
    } else {
        &area_global
    };

    let best = weights
        .iter()
        .max_by(|(id_a, area_a), (id_b, area_b)| {
            area_a.total_cmp(area_b).then_with(|| id_b.cmp(id_a))
        })
        .map(|(&id, _)| id);

    match best {
        Some(id) => {
            let name = domain_names
                .get(&id)
                .cloned()
                .unwrap_or_else(|| format!("domain_{id}"));
            (Some(id), name)
        }
        None => (None, "void".to_string()),
    }
}

/// Generates ~200–400 coarse watertight lateral PEC box-wall triangles across the 4 vertical faces
/// of `[x0, x1] x [y0, y1] x [z_min, z_max]`, sharing corner vertices and respecting `z_sheet`
/// and layer interfaces so no wall panel straddles a dielectric jump.
fn generate_box_wall_panels(
    stack: &LayeredStack,
    vertices: &mut Vec<[f64; 3]>,
    target_wall_panels: usize,
) -> Result<Vec<BoxWallPanel>, PlanarBuildError> {
    if target_wall_panels == 0 {
        return Ok(Vec::new());
    }
    let Some(([x0, x1], [y0, y1])) = stack.box_bounds else {
        return Err(PlanarBuildError::Invalid(
            "generate_box_wall_panels requires LayeredStack::box_bounds".into(),
        ));
    };
    let lx = x1 - x0;
    let ly = y1 - y0;
    let (z_min, z_max) = stack.z_bounds();
    let lz = z_max - z_min;
    if !(lx > 0.0 && ly > 0.0 && lz > 0.0) {
        return Err(PlanarBuildError::Invalid(format!(
            "box bounds must have positive dimensions, got Lx={lx:.3e}, Ly={ly:.3e}, Lz={lz:.3e}"
        )));
    }

    // Collect vertical interface z levels (either all layers if <= 8, or [z_min, z_sheet, z_max]).
    let z_tol = 1.0e-10 * lz;
    let mut z_ifs = vec![z_min, z_max];
    if stack.z_sheet > z_min + z_tol && stack.z_sheet < z_max - z_tol {
        z_ifs.push(stack.z_sheet);
    }
    if stack.layers.len() <= 8 {
        for l in &stack.layers {
            z_ifs.push(l.z0);
            z_ifs.push(l.z1);
        }
    }
    z_ifs.sort_by(f64::total_cmp);
    z_ifs.dedup_by(|a, b| (*a - *b).abs() <= z_tol);

    // Choose vertical subdivisions per interval and lateral nx, ny so 4 * (nx + ny) * total_nz ~ target_wall_panels.
    let area_lat = 2.0 * (lx + ly) * lz;
    let q_target = (target_wall_panels / 2).max(8) as f64;
    let h_est = (area_lat / q_target).sqrt();
    let base_nz_total = ((lz / h_est).round() as usize).clamp(2, 16);

    let n_z_intervals = z_ifs.len().saturating_sub(1).max(1);
    let mut nz_per: Vec<usize> = Vec::with_capacity(n_z_intervals);
    for w in z_ifs.windows(2) {
        let span = w[1] - w[0];
        let segs = ((base_nz_total as f64 * (span / lz)).round() as usize).max(1);
        nz_per.push(segs);
    }
    let total_nz: usize = nz_per.iter().sum();

    let perim_target = (target_wall_panels as f64 / (4.0 * total_nz as f64)).max(4.0);
    let nx = ((perim_target * lx / (lx + ly)).round() as usize).max(2);
    let ny = ((perim_target * ly / (lx + ly)).round() as usize).max(2);

    let mut z_grid = Vec::with_capacity(total_nz + 1);
    z_grid.push(z_ifs[0]);
    for (idx, w) in z_ifs.windows(2).enumerate() {
        let m = nz_per[idx];
        for k in 1..=m {
            if k == m {
                z_grid.push(w[1]);
            } else {
                z_grid.push(w[0] + (w[1] - w[0]) * (k as f64 / m as f64));
            }
        }
    }

    // Build CCW perimeter loop in XY (each edge carries its inward unit normal).
    let mut perim_xy: Vec<[f64; 2]> = Vec::with_capacity(2 * (nx + ny));
    let mut seg_normals: Vec<[f64; 3]> = Vec::with_capacity(2 * (nx + ny));
    // South: y = y0, x: x0 -> x1, inward +y
    for i in 0..nx {
        perim_xy.push([x0 + lx * (i as f64 / nx as f64), y0]);
        seg_normals.push([0.0, 1.0, 0.0]);
    }
    // East: x = x1, y: y0 -> y1, inward -x
    for j in 0..ny {
        perim_xy.push([x1, y0 + ly * (j as f64 / ny as f64)]);
        seg_normals.push([-1.0, 0.0, 0.0]);
    }
    // North: y = y1, x: x1 -> x0, inward -y
    for i in 0..nx {
        perim_xy.push([x1 - lx * (i as f64 / nx as f64), y1]);
        seg_normals.push([0.0, -1.0, 0.0]);
    }
    // West: x = x0, y: y1 -> y0, inward +x
    for j in 0..ny {
        perim_xy.push([x0, y1 - ly * (j as f64 / ny as f64)]);
        seg_normals.push([1.0, 0.0, 0.0]);
    }

    let p_len = perim_xy.len();
    let nz_pts = z_grid.len();
    let base_v = vertices.len();
    vertices.reserve(nz_pts * p_len);
    for &z in &z_grid {
        for &[x, y] in &perim_xy {
            vertices.push([x, y, z]);
        }
    }

    let mut wall_panels = Vec::with_capacity(2 * p_len * (nz_pts - 1));
    let push_tri =
        |v: [usize; 3], n_in: [f64; 3], verts: &[[f64; 3]], out: &mut Vec<BoxWallPanel>| {
            let p0 = verts[v[0]];
            let p1 = verts[v[1]];
            let p2 = verts[v[2]];
            let u = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
            let w = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
            let cr = [
                u[1] * w[2] - u[2] * w[1],
                u[2] * w[0] - u[0] * w[2],
                u[0] * w[1] - u[1] * w[0],
            ];
            let area = 0.5 * (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt();
            let dot = cr[0] * n_in[0] + cr[1] * n_in[1] + cr[2] * n_in[2];
            let ordered = if dot >= 0.0 { v } else { [v[0], v[2], v[1]] };
            let centroid = [
                (p0[0] + p1[0] + p2[0]) / 3.0,
                (p0[1] + p1[1] + p2[1]) / 3.0,
                (p0[2] + p1[2] + p2[2]) / 3.0,
            ];
            out.push(BoxWallPanel {
                verts: ordered,
                centroid,
                area,
                normal: n_in,
            });
        };

    for iz in 0..(nz_pts - 1) {
        for ip in 0..p_len {
            let ip_next = (ip + 1) % p_len;
            let v00 = base_v + iz * p_len + ip;
            let v10 = base_v + iz * p_len + ip_next;
            let v01 = base_v + (iz + 1) * p_len + ip;
            let v11 = base_v + (iz + 1) * p_len + ip_next;
            let n_in = seg_normals[ip];
            push_tri([v00, v01, v11], n_in, vertices, &mut wall_panels);
            push_tri([v00, v11, v10], n_in, vertices, &mut wall_panels);
        }
    }

    Ok(wall_panels)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::meshing::geomdrive::evaluate;
    use geom::expr::Expr;
    use geom::model::Model;

    fn pt2(x: f64, y: f64) -> [Expr; 2] {
        [Expr::Num(x), Expr::Num(y)]
    }

    fn build_two_pad_three_layer_ev() -> Evaluated {
        let mut m = Model::new_3d();
        let half = 600.0e-6;
        let saph = m.box_(
            "sapphire_box",
            (-half, -half, -900.0e-6),
            (half, half, -400.0e-6),
        );
        let si = m.box_("si_box", (-half, -half, -400.0e-6), (half, half, 0.0));
        let vac = m.box_("vac_box", (-half, -half, 0.0), (half, half, 800.0e-6));

        let pad_a = m.rect("pad_a_r", (-150.0e-6, -60.0e-6), (-30.0e-6, 60.0e-6));
        let pad_b = m.rect("pad_b_r", (30.0e-6, -60.0e-6), (150.0e-6, 60.0e-6));
        m.sheet("pad_a", pad_a, 0.0);
        m.sheet("pad_b", pad_b, 0.0);
        m.overlay(&[("sapphire", saph), ("substrate", si), ("vacuum", vac)]);
        evaluate(&m.list).unwrap()
    }

    #[test]
    fn planar_model_from_evaluated_builds_zero_tet_m_layer_rwg_and_box_walls() {
        let ev = build_two_pad_three_layer_ev();
        let labels = ev.label_map().unwrap();
        let plan = MeshPlan::simple(120.0e-6);

        let mut layer_props = BTreeMap::new();
        layer_props.insert(
            labels.domain("sapphire").unwrap(),
            LayerPropInput {
                eps_r: 9.8,
                mu_r: 1.0,
                tan_delta: 1.0e-4,
                sigma: 0.0,
                eps_tensor: None,
            },
        );
        layer_props.insert(
            labels.domain("substrate").unwrap(),
            LayerPropInput {
                eps_r: 11.45,
                mu_r: 1.0,
                tan_delta: 2.0e-5,
                sigma: 0.0,
                eps_tensor: None,
            },
        );
        layer_props.insert(
            labels.domain("vacuum").unwrap(),
            LayerPropInput {
                eps_r: 1.0,
                mu_r: 1.0,
                tan_delta: 0.0,
                sigma: 0.0,
                eps_tensor: None,
            },
        );

        let mut sheet_labels = BTreeSet::new();
        sheet_labels.extend(labels.boundary("pad_a"));
        sheet_labels.extend(labels.boundary("pad_b"));

        let model = PlanarModel::from_evaluated(
            &ev,
            &labels,
            &plan,
            None,
            &layer_props,
            &sheet_labels,
            true,
            true,
            true,
            &PlanarModelOptions::default(),
        )
        .unwrap();

        model.verify_topology().unwrap();
        // Two disconnected pads -> 2 BFS components
        assert_eq!(model.n_components(), 2);
        assert!(model.n_panels() >= 4);
        assert!(model.n_rwg() >= 2);
        assert_eq!(model.stack.layers.len(), 3);
        assert!((model.stack.layers[0].eps_r - 9.8).abs() < 1e-12);
        assert!((model.stack.layers[1].eps_r - 11.45).abs() < 1e-12);
        assert!((model.stack.layers[2].eps_r - 1.0).abs() < 1e-12);
        assert!((model.z_sheet() - 0.0).abs() < 1e-12);
        assert!(model.stack.bottom_pec && model.stack.top_pec);
        assert!(model.stack.box_bounds.is_some());

        // Expected sheet area = 2 * (120 um * 120 um) = 2.88e-8 m^2
        let expected_area = 2.0 * (120.0e-6 * 120.0e-6);
        assert!((model.total_sheet_area() - expected_area).abs() < 1.0e-14);

        // Coarse box walls: ~200..400 triangles, exact total lateral wall area = 4 * 1200e-6 * 1700e-6
        assert!(
            (200..=400).contains(&model.wall_panels.len()),
            "wall panel count = {} outside 200..=400",
            model.wall_panels.len()
        );
        let expected_wall_area = 4.0 * 1200.0e-6 * 1700.0e-6;
        assert!(
            (model.total_wall_area() - expected_wall_area).abs() < 1.0e-12 * expected_wall_area,
            "wall area {} vs {expected_wall_area}",
            model.total_wall_area()
        );
        // No wall panel straddles z_sheet = 0.0
        for wp in &model.wall_panels {
            let zs = wp.verts.map(|v| model.vertices[v][2]);
            let all_below = zs.iter().all(|&z| z <= 1.0e-12);
            let all_above = zs.iter().all(|&z| z >= -1.0e-12);
            assert!(
                all_below || all_above,
                "wall panel straddles z_sheet: {zs:?}"
            );
        }
    }

    #[test]
    fn planar_model_rejects_thick_sheet_etch_and_non_coplanar_sheets_as_unsupported() {
        // 1. Finite metal thickness > 0 -> Unsupported
        {
            let mut m = Model::new_3d();
            let sub = m.box_("sub", (-200e-6, -200e-6, -200e-6), (200e-6, 200e-6, 0.0));
            let air = m.box_("air", (-200e-6, -200e-6, 0.0), (200e-6, 200e-6, 200e-6));
            let pad = m.rect("pad_r", (-50e-6, -50e-6), (50e-6, 50e-6));
            m.sheet_thick("pad", pad, 0.0, 200.0e-9, 0.0);
            m.overlay(&[("sub", sub), ("air", air)]);
            let ev = evaluate(&m.list).unwrap();
            let labels = ev.label_map().unwrap();
            let err = PlanarModel::from_evaluated(
                &ev,
                &labels,
                &MeshPlan::simple(50e-6),
                None,
                &BTreeMap::new(),
                &BTreeSet::new(),
                false,
                false,
                false,
                &PlanarModelOptions::default(),
            )
            .unwrap_err();
            assert!(
                matches!(err, PlanarBuildError::Unsupported(_)),
                "expected Unsupported for thick sheet, got {err:?}"
            );
        }

        // 2. Non-zero etch_depth > 0 -> Unsupported
        {
            let mut m = Model::new_3d();
            let sub = m.box_("sub", (-200e-6, -200e-6, -200e-6), (200e-6, 200e-6, 0.0));
            let air = m.box_("air", (-200e-6, -200e-6, 0.0), (200e-6, 200e-6, 200e-6));
            let pad = m.rect("pad_r", (-50e-6, -50e-6), (50e-6, 50e-6));
            m.sheet_thick("pad", pad, 0.0, 0.0, 100.0e-9);
            m.overlay(&[("sub", sub), ("air", air)]);
            let ev = evaluate(&m.list).unwrap();
            let labels = ev.label_map().unwrap();
            let err = PlanarModel::from_evaluated(
                &ev,
                &labels,
                &MeshPlan::simple(50e-6),
                None,
                &BTreeMap::new(),
                &BTreeSet::new(),
                false,
                false,
                false,
                &PlanarModelOptions::default(),
            )
            .unwrap_err();
            assert!(
                matches!(err, PlanarBuildError::Unsupported(_)),
                "expected Unsupported for etched sheet, got {err:?}"
            );
        }

        // 3. Non-coplanar active sheets -> Unsupported
        {
            let mut m = Model::new_3d();
            let sub = m.box_("sub", (-200e-6, -200e-6, -200e-6), (200e-6, 200e-6, 0.0));
            let air = m.box_("air", (-200e-6, -200e-6, 0.0), (200e-6, 200e-6, 200e-6));
            let p0 = m.rect("p0_r", (-80e-6, -40e-6), (-10e-6, 40e-6));
            let p1 = m.rect("p1_r", (10e-6, -40e-6), (80e-6, 40e-6));
            m.sheet("p0", p0, 0.0);
            m.sheet("p1", p1, 40.0e-6);
            m.overlay(&[("sub", sub), ("air", air)]);
            let ev = evaluate(&m.list).unwrap();
            let labels = ev.label_map().unwrap();
            let err = PlanarModel::from_evaluated(
                &ev,
                &labels,
                &MeshPlan::simple(50e-6),
                None,
                &BTreeMap::new(),
                &BTreeSet::new(),
                false,
                false,
                false,
                &PlanarModelOptions::default(),
            )
            .unwrap_err();
            assert!(
                matches!(err, PlanarBuildError::Unsupported(_)),
                "expected Unsupported for non-coplanar sheets, got {err:?}"
            );
        }

        // 4. Non-prismatic / curved boolean geometry (cx.stack.is_none()) -> Unsupported
        {
            let mut m = Model::new_3d();
            let s = m.sphere("ball", (0.0, 0.0, 0.0), 100.0e-6);
            let b = m.box_("cut", (0.0, -50e-6, -50e-6), (150e-6, 50e-6, 50e-6));
            let diff = m.difference("slotted", s, &[b]);
            m.overlay(&[("part", diff)]);
            let ev = evaluate(&m.list).unwrap();
            let labels = ev.label_map().unwrap();
            let err = PlanarModel::from_evaluated(
                &ev,
                &labels,
                &MeshPlan::simple(50e-6),
                None,
                &BTreeMap::new(),
                &BTreeSet::new(),
                false,
                false,
                false,
                &PlanarModelOptions::default(),
            )
            .unwrap_err();
            assert!(
                matches!(err, PlanarBuildError::Unsupported(_)),
                "expected Unsupported for non-stack plc3 geometry, got {err:?}"
            );
        }
    }

    #[test]
    fn planar_model_determinism_and_from_mesh_2d_cross_island_and_connected_l_shape() {
        let mut m = Model::new_3d();
        let sub = m.box_("sub", (-400e-6, -400e-6, -500e-6), (400e-6, 400e-6, 0.0));
        let air = m.box_("air", (-400e-6, -400e-6, 0.0), (400e-6, 400e-6, 500e-6));
        let lshape = m.polygons(
            "l_poly",
            vec![vec![
                pt2(-150e-6, -150e-6),
                pt2(150e-6, -150e-6),
                pt2(150e-6, -50e-6),
                pt2(-50e-6, -50e-6),
                pt2(-50e-6, 150e-6),
                pt2(-150e-6, 150e-6),
            ]],
            vec![],
        );
        m.sheet("l_pad", lshape, 0.0);
        m.overlay(&[("sub", sub), ("air", air)]);
        let ev = evaluate(&m.list).unwrap();
        let labels = ev.label_map().unwrap();
        let plan = MeshPlan::simple(60.0e-6);
        let sheet_labels: BTreeSet<i32> = labels.boundary("l_pad").into_iter().collect();

        let m1 = PlanarModel::from_evaluated(
            &ev,
            &labels,
            &plan,
            None,
            &BTreeMap::new(),
            &sheet_labels,
            false,
            false,
            false,
            &PlanarModelOptions::default(),
        )
        .unwrap();
        let m2 = PlanarModel::from_evaluated(
            &ev,
            &labels,
            &plan,
            None,
            &BTreeMap::new(),
            &sheet_labels,
            false,
            false,
            false,
            &PlanarModelOptions::default(),
        )
        .unwrap();
        assert_eq!(m1, m2);
        assert_eq!(m1.n_components(), 1);
        assert!(m1.wall_panels.is_empty());
        m1.verify_topology().unwrap();

        // Also test from_mesh_2d helper
        let rect = crate::testkit::rect(100.0e-6, 50.0e-6, 4, 2);
        let m2d = PlanarModel::from_mesh_2d(
            &rect,
            &BTreeSet::new(),
            LayeredStack::three_layer(1.0, 11.45, 1.0, 500.0e-6, true),
            false,
            &PlanarModelOptions::default(),
        )
        .unwrap();
        m2d.verify_topology().unwrap();
        assert_eq!(m2d.n_panels(), rect.n_cells());
        assert_eq!(m2d.n_components(), 1);
        assert!(m2d.n_rwg() > 0);
    }
}
