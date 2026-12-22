// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Unified 2D structured absorbing-layer dispatcher (`PmlMode::{Auto, Structured, Inline}`) and
//! shared mixed-cell PML scaled-Jacobian quality evaluator across Cartesian, Cylindrical, and
//! Axisymmetric Spherical topologies (both `Outward` and legacy `Inward` modes).

use crate::adapt::work::simplex_to_adapt;
use crate::fem_mixed::{quad_rule_mixed, IsoparametricCell, LagrangeSpace};
use crate::mesh::cells::{CellMesh, CellType};
use crate::mesh::mixed::MixedDiscretisation;
use crate::mesh::{Mesh, SimplexMesh};
use crate::meshing::geomdrive::MeshedGeom;
use crate::meshing::pml_box::{build_pml, PmlSpec};
use crate::meshing::pml_common::{facet_key, validate_pml_ray_invariance};
use crate::meshing::pml_cyl::{build_pml_annulus_2d, CylPmlSpec2d};
use crate::meshing::pml_sphere::{build_pml_semicircle_2d, SpherePmlSpec2d};
use geom::labels::LabelMap;
use geom::model::{PmlCoordKind, PmlGrowMode, PmlRole, RegionKind};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

/// How the absorbing layers of a model are meshed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PmlMode {
    /// Physics-controlled default: builds structured native `Quad`/`Prism`/`Hex` layers whenever the model
    /// defines absorbing layers (`!ev.pml_regions().is_empty()`), and does nothing otherwise.
    #[default]
    Auto,
    /// Structured mapped/swept absorbing layers (`Quad` in 2D; `Prism` + `Hex` in 3D, zero pyramids).
    Structured,
    /// Legacy unstructured inline simplices inside CAD-sliced absorbing domains.
    Inline,
}

impl PmlMode {
    /// True when structured absorbing-layer generation is active for a model with `has_pml_regions`.
    #[inline]
    pub fn is_structured(self, has_pml_regions: bool) -> bool {
        match self {
            PmlMode::Auto => has_pml_regions,
            PmlMode::Structured => has_pml_regions,
            PmlMode::Inline => false,
        }
    }
}

/// Summary of structured absorbing-layer generation.
#[derive(Clone, Debug, PartialEq)]
pub struct PmlReport {
    /// Number of physical interior cells (`0..physical_cells`).
    pub physical_cells: usize,
    /// Number of structured absorbing-layer cells (`Quad` in 2D; `Prism` + `Hex` in 3D).
    pub layer_quads: usize,
    /// Inline absorbing-layer cells dropped from the input mesh (`0` when skipped upfront or `Outward`).
    pub dropped_cells: usize,
    /// Layers per side `[axis][side]` for 2D axes `(x, z)` (`0` = inactive).
    pub layers: [[usize; 2]; 2],
    /// Layers per side `[axis][side]` for 3D axes `(x, y, z)` (all zero in 2D).
    pub layers3: [[usize; 2]; 3],
    /// Minimum normalized scaled Jacobian across all generated PML cells (curved and straight).
    pub min_pml_scaled_jacobian: Option<f64>,
}

impl PmlReport {
    pub fn empty(physical_cells: usize) -> Self {
        Self {
            physical_cells,
            layer_quads: 0,
            dropped_cells: 0,
            layers: [[0; 2]; 2],
            layers3: [[0; 2]; 3],
            min_pml_scaled_jacobian: None,
        }
    }
}

/// Evaluates the minimum normalized scaled Jacobian in `[-1, 1]` of cell `ci` in `md` (accounting for
/// curved isoparametric `edge_nodes` and `quad_face_nodes` at all Lagrange nodes and degree-4 Gauss points).
pub fn mixed_cell_scaled_jacobian_min<const D: usize>(
    cm: &CellMesh<D>,
    md: &MixedDiscretisation,
    ci: usize,
) -> f64 {
    if !md.cell_is_curved(ci) {
        return crate::mesh::quality::cell_scaled_jacobian_min(cm, ci);
    }
    let iso = IsoparametricCell::from_mesh(md, ci);
    let ct = iso.cell_type;
    let mut pts = crate::fem_mixed::lagrange_ref_nodes(ct, LagrangeSpace::Order2Tensor);
    let qrule = quad_rule_mixed(ct, 4);
    pts.extend_from_slice(&qrule.pts);

    let mut scratch_n = Vec::with_capacity(27);
    let mut scratch_dn = Vec::with_capacity(27);
    let inv_sqrt3 = 1.0 / 3.0_f64.sqrt();
    let mut min_q = f64::INFINITY;

    for xi in &pts {
        let je = iso.eval_into(xi, &mut scratch_n, &mut scratch_dn);
        if !je.det.is_finite() {
            return -1.0;
        }
        let q = match ct {
            CellType::Quad => {
                let n0 = je.j[0][0].hypot(je.j[1][0]);
                let n1 = je.j[0][1].hypot(je.j[1][1]);
                let denom = n0 * n1;
                if denom > 1e-300 {
                    je.det / denom
                } else {
                    0.0
                }
            }
            CellType::Hex => {
                let col_norm = |k: usize| {
                    (je.j[0][k] * je.j[0][k] + je.j[1][k] * je.j[1][k] + je.j[2][k] * je.j[2][k])
                        .sqrt()
                };
                let denom = col_norm(0) * col_norm(1) * col_norm(2);
                if denom > 1e-300 {
                    je.det / denom
                } else {
                    0.0
                }
            }
            CellType::Prism => {
                // Map reference right-triangle columns `(j_0, j_1)` to equilateral orthonormal basis `(t_0, t_1)`:
                // `t_0 = j_0`, `t_1 = (2 * j_1 - j_0) / sqrt(3)`.
                let j0 = [je.j[0][0], je.j[1][0], je.j[2][0]];
                let j1 = [je.j[0][1], je.j[1][1], je.j[2][1]];
                let j2 = [je.j[0][2], je.j[1][2], je.j[2][2]];
                let t1 = [
                    (2.0 * j1[0] - j0[0]) * inv_sqrt3,
                    (2.0 * j1[1] - j0[1]) * inv_sqrt3,
                    (2.0 * j1[2] - j0[2]) * inv_sqrt3,
                ];
                let sum_t2 = (j0[0] * j0[0] + j0[1] * j0[1] + j0[2] * j0[2])
                    + (t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]);
                let n2 = (j2[0] * j2[0] + j2[1] * j2[1] + j2[2] * j2[2]).sqrt();
                let denom = sum_t2 * n2;
                if denom > 1e-300 {
                    2.0 * je.det / denom
                } else {
                    0.0
                }
            }
            CellType::Tri | CellType::Tet => {
                let base_q = crate::mesh::quality::cell_scaled_jacobian_min(cm, ci).max(0.0);
                let straight_meas = cm.measure(ci);
                let ref_meas = match ct {
                    CellType::Tri => 0.5,
                    CellType::Tet => 1.0 / 6.0,
                    _ => 1.0,
                };
                let det_s = straight_meas / ref_meas;
                if det_s.abs() > 1e-300 {
                    (je.det / det_s) * base_q
                } else {
                    0.0
                }
            }
        };
        min_q = min_q.min(q);
    }
    if min_q.is_finite() {
        min_q
    } else {
        0.0
    }
}

/// Computes the minimum normalized scaled Jacobian across all PML cells `pml_start_cell..cm.n_cells()`.
pub fn compute_min_pml_scaled_jacobian<const D: usize>(
    cm: &CellMesh<D>,
    pml_start_cell: usize,
) -> Option<f64> {
    if pml_start_cell >= cm.n_cells() {
        return None;
    }
    let md = MixedDiscretisation::from_cell_mesh(cm).ok()?;
    let min_sj = (pml_start_cell..cm.n_cells())
        .map(|ci| mixed_cell_scaled_jacobian_min(cm, &md, ci))
        .fold(f64::INFINITY, f64::min);
    min_sj.is_finite().then_some(min_sj)
}

/// Replaces or extrudes the absorbing layers of a meshed model (`2D` or `3D`), keeping the uncut
/// `CellMesh` in `MeshedGeom::cells` and the physical simplex core in `MeshedGeom::mesh`.
pub fn structured_pml(g: MeshedGeom) -> Result<(MeshedGeom, PmlReport), String> {
    structured_pml_with_curved(g, false)
}

/// Like [`structured_pml`], with explicit `curved` control for concentric curvilinear shells.
pub fn structured_pml_with_curved(
    g: MeshedGeom,
    curved: bool,
) -> Result<(MeshedGeom, PmlReport), String> {
    if g.mesh.dim == 3 {
        return crate::meshing::pml_geom3::structured_pml_3d_with_curved(g, curved);
    }
    let ev = g.eval.clone();
    let labels = g.labels.clone();
    let warnings = g.warnings.clone();
    match structured_pml_native_with_curved_inner(g, curved)? {
        (Native::Unchanged(g, report), _) => Ok((g, report)),
        (Native::Cells(cells, report), Some(phys_mesh)) => {
            phys_mesh.check()?;
            MixedDiscretisation::from_cell_mesh(&cells)?.check()?;
            Ok((
                MeshedGeom {
                    mesh: phys_mesh,
                    cells: Some(Mesh::D2(cells)),
                    labels,
                    eval: ev,
                    warnings,
                },
                report,
            ))
        }
        (Native::Cells(_, _), None) => unreachable!(),
    }
}

/// What [`structured_pml_native`] returns.
#[derive(Clone)]
#[allow(clippy::large_enum_variant)]
pub enum Native {
    /// The model has no absorbing layer: the meshed model as it was.
    Unchanged(MeshedGeom, PmlReport),
    /// The physical triangles followed by structured `Quad` absorbing-layer cells, uncut.
    Cells(CellMesh<2>, PmlReport),
}

/// Builds uncut 2D mixed `Tri` + `Quad` structured absorbing layers (`curved = false`).
pub fn structured_pml_native(g: MeshedGeom) -> Result<Native, String> {
    structured_pml_native_with_curved(g, false)
}

/// Builds uncut 2D mixed `Tri` + `Quad` structured absorbing layers across Cartesian, Cylindrical
/// Annulus, and Axisymmetric Spherical Semicircle topologies (both `Outward` and `Inward`).
pub fn structured_pml_native_with_curved(g: MeshedGeom, curved: bool) -> Result<Native, String> {
    structured_pml_native_with_curved_inner(g, curved).map(|(native, _)| native)
}

fn structured_pml_native_with_curved_inner(
    g: MeshedGeom,
    curved: bool,
) -> Result<(Native, Option<SimplexMesh>), String> {
    let ev = g.eval.clone();
    validate_pml_ray_invariance(&ev)?;
    let pieces = ev.pml_regions();
    if pieces.is_empty() {
        let n = g.mesh.n_cells();
        return Ok((Native::Unchanged(g, PmlReport::empty(n)), None));
    }
    if g.mesh.dim != 2 {
        return Err("2D structured absorbing layers require a 2D mesh".into());
    }

    let domain_of_region: Vec<i32> = {
        let mut v = vec![i32::MIN; ev.regions().len()];
        for d in &g.labels.domains {
            v[d.region as usize] = d.id;
        }
        v
    };
    let pml_domains: BTreeSet<i32> = pieces
        .iter()
        .map(|p| domain_of_region[p.region as usize])
        .collect();
    let (phys, facet_label, phys_edge_nodes) = physical_part(&g.mesh, &pml_domains);
    if phys.n_cells() == 0 {
        return Err("nothing is left of the model outside its absorbing layers".into());
    }
    let mut dropped_cells = g.mesh.n_cells() - phys.n_cells();
    let work = simplex_to_adapt::<2>(&phys)?;

    let outer_edges = collect_outer_geom_edges(&ev, &g.labels, &domain_of_region);
    let mut parent_of_pml: BTreeMap<i32, i32> = BTreeMap::new();
    for p in pieces {
        if let Some(par) = p.parent {
            parent_of_pml.insert(
                domain_of_region[p.region as usize],
                domain_of_region[par as usize],
            );
        }
    }

    let merge_phys_edges_2d = |cm: &mut CellMesh<2>, phys_nodes: &[([u32; 2], [f64; 2])]| {
        if phys_nodes.is_empty() {
            return;
        }
        let mut phys_map: std::collections::BTreeMap<[u32; 2], [f64; 2]> = phys_nodes
            .iter()
            .map(|&([a, b], p)| ([a.min(b), a.max(b)], p))
            .collect();
        let pml_map: std::collections::BTreeMap<[u32; 2], [f64; 2]> = cm
            .edge_nodes
            .iter()
            .map(|&(pr, p)| ([pr[0].min(pr[1]), pr[1].max(pr[0])], p))
            .collect();
        let mut shared_raw: std::collections::BTreeMap<[u32; 2], [f64; 2]> =
            std::collections::BTreeMap::new();
        for (pr, p_pml) in &pml_map {
            let key = *pr;
            if let Some(&p_phys) = phys_map.get(&key) {
                let pa = cm.points[key[0] as usize];
                let pb = cm.points[key[1] as usize];
                let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
                let d_phys = (p_phys[0] - mid[0]).hypot(p_phys[1] - mid[1]);
                let d_pml = (p_pml[0] - mid[0]).hypot(p_pml[1] - mid[1]);
                let chosen = if d_phys <= d_pml { p_phys } else { *p_pml };
                phys_map.insert(key, chosen);
                shared_raw.insert(key, chosen);
            } else {
                phys_map.insert(key, *p_pml);
            }
        }
        cm.set_edge_nodes(phys_map.clone());
        if shared_raw.is_empty() {
            return;
        }
        // Jointly certify shared physical/PML interface cells so curved interface arcs never pinch
        // either adjacent physical `Tri` cells or structured PML `Quad` cells.
        let shared_keys: Vec<[u32; 2]> = shared_raw.keys().copied().collect();
        let mut levels: BTreeMap<[u32; 2], u8> = shared_keys.iter().map(|&k| (k, 0u8)).collect();
        let mut cell_shared: Vec<(usize, Vec<[u32; 2]>)> = Vec::new();
        for c in 0..cm.n_cells() {
            let vs = cm.cell(c);
            let pairs: Vec<[u32; 2]> = match cm.types[c] {
                CellType::Tri => [(0, 1), (1, 2), (2, 0)]
                    .iter()
                    .map(|&(i, j)| [vs[i].min(vs[j]), vs[i].max(vs[j])])
                    .filter(|k| shared_raw.contains_key(k))
                    .collect(),
                CellType::Quad => [(0, 1), (1, 2), (2, 3), (3, 0)]
                    .iter()
                    .map(|&(i, j)| [vs[i].min(vs[j]), vs[i].max(vs[j])])
                    .filter(|k| shared_raw.contains_key(k))
                    .collect(),
                _ => Vec::new(),
            };
            if !pairs.is_empty() {
                cell_shared.push((c, pairs));
            }
        }
        for _ in 0..=4 {
            let Ok(md) = MixedDiscretisation::from_cell_mesh(cm) else {
                break;
            };
            let mut bump = BTreeSet::new();
            for (c, edges) in &cell_shared {
                if mixed_cell_scaled_jacobian_min(cm, &md, *c)
                    < crate::meshing::curve3::MIN_SCALED_JACOBIAN
                {
                    for &e in edges {
                        if levels[&e] <= 4 {
                            bump.insert(e);
                        }
                    }
                }
            }
            if bump.is_empty() {
                break;
            }
            for e in bump {
                if let Some(lv) = levels.get_mut(&e) {
                    *lv += 1;
                }
            }
            for &k in &shared_keys {
                let lv = levels[&k];
                if lv > 4 {
                    phys_map.remove(&k);
                } else {
                    let s = 0.5f64.powi(lv as i32);
                    let pa = cm.points[k[0] as usize];
                    let pb = cm.points[k[1] as usize];
                    let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
                    let q = shared_raw[&k];
                    phys_map.insert(
                        k,
                        [mid[0] + s * (q[0] - mid[0]), mid[1] + s * (q[1] - mid[1])],
                    );
                }
            }
            cm.set_edge_nodes(phys_map.clone());
        }
    };

    let is_spherical_2d = pieces.iter().any(|p| p.coord == PmlCoordKind::Spherical);
    let is_cyl_annulus_2d = !is_spherical_2d
        && pieces.iter().any(|p| {
            p.coord == PmlCoordKind::Cylindrical
                && p.role == PmlRole::RadialShell
                && p.axis[1].abs() > 0.9
                && p.r_in > 0.0
        });

    // ------------------------------------------------------------------ 1. 2D Axisymmetric Spherical Semicircle
    if is_spherical_2d {
        let p0 = &pieces[0];
        let n_layers = (p0.layers.round() as usize).max(1);
        let stride = g.labels.domains.iter().map(|d| d.id).max().unwrap_or(0) + 1;
        let mut piece_of_mat: BTreeMap<i32, i32> = BTreeMap::new();
        for p in pieces {
            if let Some(par) = p.parent {
                piece_of_mat.insert(
                    domain_of_region[par as usize],
                    domain_of_region[p.region as usize],
                );
            }
        }
        let mut sp = SpherePmlSpec2d::new(p0.center[2], p0.r_in, p0.thickness, n_layers);
        sp.grading = p0.layer_grading.max(1e-6);
        sp.curved = curved;
        sp.label_base = stride;
        sp.label_stride = stride;
        sp.tol = 5e-3;

        let mut built = build_pml_semicircle_2d(&work, &sp)
            .map_err(|e| format!("structured spherical absorbing layers: {e}"))?;
        merge_phys_edges_2d(&mut built.mesh, &phys_edge_nodes);
        let (n_phys_cells, n_phys_points) = (built.n_physical_cells, built.n_physical_points);
        let mut layer_quads = 0usize;
        for c in n_phys_cells..built.mesh.n_cells() {
            let mat = built.spec.decode(built.mesh.label[c]).ok_or_else(|| {
                format!(
                    "layer cell {c} carries physical label {}",
                    built.mesh.label[c]
                )
            })?;
            let id = piece_of_mat.get(&mat).copied().ok_or_else(|| {
                format!(
                    "geom has no spherical absorbing piece for region '{}'",
                    g.labels.name_of_domain(mat).unwrap_or("?")
                )
            })?;
            built.mesh.label[c] = id;
            layer_quads += 1;
        }

        // In Inward mode, remap outer semicircle (`R = R_out`) facets to the outer geom edge of `pml_dom`,
        // while keeping all `r = 0` axial facets on the symmetry axis label (never outer PEC!).
        if p0.mode == PmlGrowMode::Inward {
            let tol_axis = (1e-6 * p0.r_in).max(1e-12);
            // Determine physical `r = 0` symmetry labels near north/south poles first.
            let mut north_sym: Option<i32> = None;
            let mut south_sym: Option<i32> = None;
            for (&(a, b), &lab) in &facet_label {
                let pa = built.mesh.points[a as usize];
                let pb = built.mesh.points[b as usize];
                if pa[0].abs() <= tol_axis && pb[0].abs() <= tol_axis {
                    let zm = 0.5 * (pa[1] + pb[1]);
                    if zm >= p0.center[2] {
                        north_sym = Some(lab);
                    } else {
                        south_sym = Some(lab);
                    }
                }
            }
            built.mesh.facet_offsets = vec![0];
            built.mesh.facet_conn.clear();
            built.mesh.facet_label.clear();
            let owners = single_cell_owners(&built.mesh);
            for f in built.mesh.boundary_faces_ordered() {
                let key = facet_key(&f);
                let owner = owners[&key] as usize;
                let pa = built.mesh.points[f[0] as usize];
                let pb = built.mesh.points[f[1] as usize];
                let on_axis = pa[0].abs() <= tol_axis && pb[0].abs() <= tol_axis;
                let physical = f.iter().all(|&v| (v as usize) < n_phys_points);
                let lab = if physical {
                    if let Some(&l) = facet_label.get(&sorted_pair(f[0], f[1])) {
                        l
                    } else {
                        nearest_outer_label(
                            &ev,
                            &g.labels,
                            &outer_edges,
                            built.mesh.label[owner],
                            [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])],
                            None,
                        )?
                    }
                } else if on_axis {
                    let zm = 0.5 * (pa[1] + pb[1]);
                    if zm >= p0.center[2] {
                        north_sym.or(south_sym).unwrap_or(1)
                    } else {
                        south_sym.or(north_sym).unwrap_or(1)
                    }
                } else {
                    nearest_outer_label(
                        &ev,
                        &g.labels,
                        &outer_edges,
                        built.mesh.label[owner],
                        [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])],
                        Some(outward_edge_normal_2d(&built.mesh, owner, [f[0], f[1]])),
                    )?
                };
                built.mesh.push_facet(&f, lab);
            }
            append_interior_2d_facets(&mut built.mesh, &facet_label, n_phys_points);
        }

        let min_pml_scaled_jacobian = compute_min_pml_scaled_jacobian(&built.mesh, n_phys_cells);
        let report = PmlReport {
            physical_cells: n_phys_cells,
            layer_quads,
            dropped_cells,
            layers: [[0, n_layers], [n_layers, n_layers]],
            layers3: [[0; 2]; 3],
            min_pml_scaled_jacobian,
        };
        return Ok((Native::Cells(built.mesh, report), Some(phys)));
    }

    // ------------------------------------------------------------------ 2. 2D Planar Cylindrical Annulus
    if is_cyl_annulus_2d {
        let p0 = &pieces[0];
        let n_layers = (p0.layers.round() as usize).max(1);
        let stride = g.labels.domains.iter().map(|d| d.id).max().unwrap_or(0) + 1;
        let mut piece_of_mat: BTreeMap<i32, i32> = BTreeMap::new();
        for p in pieces {
            if let Some(par) = p.parent {
                piece_of_mat.insert(
                    domain_of_region[par as usize],
                    domain_of_region[p.region as usize],
                );
            }
        }
        let mut cs = CylPmlSpec2d::new(
            [p0.center[0], p0.center[2]],
            p0.r_in,
            p0.thickness,
            n_layers,
        );
        cs.grading = p0.layer_grading.max(1e-6);
        cs.curved = curved;
        cs.label_base = stride;
        cs.label_stride = stride;
        cs.tol = 5e-3;

        let mut built = build_pml_annulus_2d(&work, &cs)
            .map_err(|e| format!("structured cylindrical absorbing layers: {e}"))?;
        merge_phys_edges_2d(&mut built.mesh, &phys_edge_nodes);
        let (n_phys_cells, n_phys_points) = (built.n_physical_cells, built.n_physical_points);
        let mut layer_quads = 0usize;
        for c in n_phys_cells..built.mesh.n_cells() {
            let mat = built.spec.decode(built.mesh.label[c]).ok_or_else(|| {
                format!(
                    "layer cell {c} carries physical label {}",
                    built.mesh.label[c]
                )
            })?;
            let id = piece_of_mat.get(&mat).copied().ok_or_else(|| {
                format!(
                    "geom has no cylindrical absorbing piece for region '{}'",
                    g.labels.name_of_domain(mat).unwrap_or("?")
                )
            })?;
            built.mesh.label[c] = id;
            layer_quads += 1;
        }

        if p0.mode == PmlGrowMode::Inward {
            built.mesh.facet_offsets = vec![0];
            built.mesh.facet_conn.clear();
            built.mesh.facet_label.clear();
            let owners = single_cell_owners(&built.mesh);
            for f in built.mesh.boundary_faces_ordered() {
                let key = facet_key(&f);
                let owner = owners[&key] as usize;
                let pa = built.mesh.points[f[0] as usize];
                let pb = built.mesh.points[f[1] as usize];
                let physical = f.iter().all(|&v| (v as usize) < n_phys_points);
                let lab = match physical
                    .then(|| facet_label.get(&sorted_pair(f[0], f[1])))
                    .flatten()
                {
                    Some(&l) => l,
                    None => nearest_outer_label(
                        &ev,
                        &g.labels,
                        &outer_edges,
                        built.mesh.label[owner],
                        [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])],
                        Some(outward_edge_normal_2d(&built.mesh, owner, [f[0], f[1]])),
                    )?,
                };
                built.mesh.push_facet(&f, lab);
            }
            append_interior_2d_facets(&mut built.mesh, &facet_label, n_phys_points);
        }

        let min_pml_scaled_jacobian = compute_min_pml_scaled_jacobian(&built.mesh, n_phys_cells);
        let report = PmlReport {
            physical_cells: n_phys_cells,
            layer_quads,
            dropped_cells,
            layers: [[n_layers, n_layers], [n_layers, n_layers]],
            layers3: [[0; 2]; 3],
            min_pml_scaled_jacobian,
        };
        return Ok((Native::Cells(built.mesh, report), Some(phys)));
    }

    // ------------------------------------------------------------------ 3. 2D Cartesian & 2D Axisymmetric Cylindrical
    const GEOM_AXIS: [usize; 2] = [0, 2];
    let mut spec = PmlSpec::<2>::uniform(0.0, 0);
    spec.layers = [[0; 2]; 2];
    spec.thickness = [[0.0; 2]; 2];
    spec.grading = pieces[0].layer_grading.max(1e-6);

    for p in pieces {
        let nz: Vec<usize> = (0..3).filter(|&a| p.sides[a] != 0).collect();
        if nz.len() != 1 {
            continue;
        }
        let Some(a) = GEOM_AXIS.iter().position(|&ga| ga == nz[0]) else {
            return Err("an absorbing layer along y cannot be built in a 2D section".into());
        };
        let s = if p.sides[nz[0]] < 0 { 0 } else { 1 };
        if p.mode == PmlGrowMode::Inward {
            let bb = ev.regions()[p.region as usize].bbox;
            let extent = bb.hi[nz[0]] - bb.lo[nz[0]];
            if (extent - p.thickness).abs() > 1e-6 * p.thickness {
                return Err(format!(
                    "an absorbing piece is {extent:.4e} thick where the Pml asks for {:.4e}: the model ends inside the layer, so the structured layers cannot match it",
                    p.thickness
                ));
            }
        }
        let n = (p.layers.round() as usize).max(1);
        if spec.layers[a][s] != 0
            && (spec.layers[a][s] != n
                || (spec.thickness[a][s] - p.thickness).abs() > 1e-9 * p.thickness)
        {
            return Err(format!(
                "the absorbing pieces on side {s} of axis {a} disagree in thickness or number of layers; the structured layers need one"
            ));
        }
        spec.layers[a][s] = n;
        spec.thickness[a][s] = p.thickness;
    }

    let phys_bb = work.bbox();
    let win = pieces[0].window;
    spec.interface_box = Some(std::array::from_fn(|a| {
        let ga = GEOM_AXIS[a];
        [
            if spec.layers[a][0] > 0 {
                win.lo[ga]
            } else {
                phys_bb[a][0]
            },
            if spec.layers[a][1] > 0 {
                win.hi[ga]
            } else {
                phys_bb[a][1]
            },
        ]
    }));

    let stride = g.labels.domains.iter().map(|d| d.id).max().unwrap_or(0) + 1;
    spec.label_base = stride;
    spec.label_stride = stride;
    spec.outer_label = None;

    let mut built =
        build_pml(&work, &spec).map_err(|e| format!("structured absorbing layers: {e}"))?;
    merge_phys_edges_2d(&mut built.mesh, &phys_edge_nodes);
    let (n_phys_cells, n_phys_points) = (built.n_physical_cells, built.n_physical_points);

    let (layer_quads, extra_dropped) = assign_or_prune_cartesian_pml_cells(
        &mut built.mesh,
        n_phys_cells,
        &spec,
        pieces,
        &ev,
        &g.labels,
        &domain_of_region,
    )?;
    dropped_cells += extra_dropped;

    built.mesh.facet_offsets = vec![0];
    built.mesh.facet_conn.clear();
    built.mesh.facet_label.clear();
    let owners = single_cell_owners(&built.mesh);
    let faces = built.mesh.boundary_faces_ordered();
    for f in faces {
        let key = facet_key(&f);
        let owner = owners[&key] as usize;
        let physical = f.iter().all(|&v| (v as usize) < n_phys_points);
        let label = match physical
            .then(|| facet_label.get(&sorted_pair(f[0], f[1])))
            .flatten()
        {
            Some(&l) => l,
            None => {
                let mid = [
                    0.5 * (built.mesh.points[f[0] as usize][0]
                        + built.mesh.points[f[1] as usize][0]),
                    0.5 * (built.mesh.points[f[0] as usize][1]
                        + built.mesh.points[f[1] as usize][1]),
                ];
                let owner_dom = built.mesh.label[owner];
                let lookup_dom = if outer_edges.contains_key(&owner_dom) {
                    owner_dom
                } else {
                    parent_of_pml.get(&owner_dom).copied().unwrap_or(owner_dom)
                };
                let n_out = outward_edge_normal_2d(&built.mesh, owner, [f[0], f[1]]);
                nearest_outer_label(&ev, &g.labels, &outer_edges, lookup_dom, mid, Some(n_out))?
            }
        };
        built.mesh.push_facet(&f, label);
    }
    append_interior_2d_facets(&mut built.mesh, &facet_label, n_phys_points);

    let min_pml_scaled_jacobian = compute_min_pml_scaled_jacobian(&built.mesh, n_phys_cells);
    let report = PmlReport {
        physical_cells: n_phys_cells,
        layer_quads,
        dropped_cells,
        layers: spec.layers,
        layers3: [[0; 2]; 3],
        min_pml_scaled_jacobian,
    };
    Ok((Native::Cells(built.mesh, report), Some(phys)))
}

/// Maps structured Cartesian PML cells (`n_phys_cells..mesh.n_cells()`) onto CAD `PmlRegion` domain labels,
/// resolving cross-domain corner/edge intersections by geometric proximity to matching-stretch CAD pieces and
/// dropping extruded cells in multi-region partial-side layouts where no CAD absorbing piece exists.
pub(crate) fn assign_or_prune_cartesian_pml_cells<const D: usize>(
    mesh: &mut CellMesh<D>,
    n_phys_cells: usize,
    spec: &PmlSpec<D>,
    pieces: &[geom::sim::PmlRegion],
    ev: &geom::eval::Evaluated,
    labels: &LabelMap,
    domain_of_region: &[i32],
) -> Result<(usize, usize), String> {
    let to_code3 = |code: [i8; D]| -> [i8; 3] {
        if D == 2 {
            [code[0], 0, code[1]]
        } else {
            [code[0], code[1], code[2]]
        }
    };
    let mut piece_of: BTreeMap<([i8; 3], i32), i32> = BTreeMap::new();
    let mut pieces_by_code: BTreeMap<[i8; 3], Vec<&geom::sim::PmlRegion>> = BTreeMap::new();
    for p in pieces {
        pieces_by_code.entry(p.sides).or_default().push(p);
        if let Some(parent) = p.parent {
            piece_of.insert(
                (p.sides, domain_of_region[parent as usize]),
                domain_of_region[p.region as usize],
            );
        }
    }

    let n_total = mesh.n_cells();
    let mut keep = vec![true; n_total];
    let mut kept_layers = 0usize;
    let mut dropped = 0usize;

    for c in n_phys_cells..n_total {
        let (code, material) = spec.decode(mesh.label[c]).ok_or_else(|| {
            format!(
                "layer cell {c} carries the physical label {}",
                mesh.label[c]
            )
        })?;
        let code3 = to_code3(code);
        if let Some(&id) = piece_of.get(&(code3, material)) {
            mesh.label[c] = id;
            kept_layers += 1;
            continue;
        }

        let vs = mesh.cell(c);
        let mut cen = [0.0f64; 3];
        let inv = 1.0 / (vs.len().max(1) as f64);
        for &v in vs {
            let p = mesh.points[v as usize];
            if D == 2 {
                cen[0] += p[0] * inv;
                cen[2] += p[1] * inv;
            } else {
                cen[0] += p[0] * inv;
                cen[1] += p[1] * inv;
                cen[2] += p[2] * inv;
            }
        }

        let mut best: Option<(f64, i32)> = None;
        if let Some(cands) = pieces_by_code.get(&code3) {
            for p in cands {
                let bb = ev.regions()[p.region as usize].bbox;
                let mut d2 = 0.0f64;
                let axes: &[usize] = if D == 2 { &[0, 2] } else { &[0, 1, 2] };
                for &a in axes {
                    if cen[a] < bb.lo[a] {
                        let d = bb.lo[a] - cen[a];
                        d2 += d * d;
                    } else if cen[a] > bb.hi[a] {
                        let d = cen[a] - bb.hi[a];
                        d2 += d * d;
                    }
                }
                let dist = d2.sqrt();
                let tol = (1e-2 * p.thickness).max(1e-5 * bb.diagonal()).max(1e-12);
                if dist <= tol && best.is_none_or(|(bd, _)| dist < bd) {
                    best = Some((dist, domain_of_region[p.region as usize]));
                }
            }
        }

        if let Some((_, id)) = best {
            mesh.label[c] = id;
            kept_layers += 1;
        } else {
            // Confirm `pieces_by_code` didn't silently lose a single-parent domain error when no region differs:
            // if a partial-side / corner junction genuinely has no CAD absorbing piece at `cen`, prune the cell cleanly.
            let _ = labels;
            keep[c] = false;
            dropped += 1;
        }
    }

    if dropped > 0 {
        let old_types = std::mem::take(&mut mesh.types);
        let old_offsets = std::mem::take(&mut mesh.offsets);
        let old_conn = std::mem::take(&mut mesh.conn);
        let old_label = std::mem::take(&mut mesh.label);
        mesh.offsets.push(0);
        for c in 0..n_total {
            if !keep[c] {
                continue;
            }
            let s = old_offsets[c] as usize;
            let e = old_offsets[c + 1] as usize;
            mesh.push_cell(old_types[c], &old_conn[s..e], old_label[c]);
        }
    }

    Ok((kept_layers, dropped))
}

fn single_cell_owners(cm: &CellMesh<2>) -> BTreeMap<[u32; 4], u32> {
    let fc = cm.face_cells();
    let mut v: BTreeMap<[u32; 4], u32> = BTreeMap::new();
    for (k, cs) in fc {
        if cs.len() == 1 {
            v.insert(k, cs[0]);
        }
    }
    v
}

fn outward_edge_normal_2d(cm: &CellMesh<2>, cell_idx: usize, edge: [u32; 2]) -> [f64; 2] {
    let pa = cm.points[edge[0] as usize];
    let pb = cm.points[edge[1] as usize];
    let vs = cm.cell(cell_idx);
    let mut cen = [0.0; 2];
    for &v in vs {
        cen[0] += cm.points[v as usize][0] / vs.len() as f64;
        cen[1] += cm.points[v as usize][1] / vs.len() as f64;
    }
    let dx = pb[0] - pa[0];
    let dz = pb[1] - pa[1];
    let len = dx.hypot(dz).max(1e-300);
    let mut n = [dz / len, -dx / len];
    let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
    if n[0] * (mid[0] - cen[0]) + n[1] * (mid[1] - cen[1]) < 0.0 {
        n = [-n[0], -n[1]];
    }
    n
}

fn collect_outer_geom_edges(
    ev: &geom::eval::Evaluated,
    labels: &LabelMap,
    domain_of_region: &[i32],
) -> BTreeMap<i32, Vec<u32>> {
    let mut nothing = vec![true; ev.regions().len()];
    for d in &labels.domains {
        nothing[d.region as usize] = matches!(d.kind, RegionKind::Hole | RegionKind::Void);
    }
    let mut m: BTreeMap<i32, Vec<u32>> = BTreeMap::new();
    for (i, e) in ev.edges().iter().enumerate() {
        let outside = |r: Option<u32>| r.is_none_or(|r| nothing[r as usize]);
        for (r, other) in [(e.left, e.right), (e.right, e.left)] {
            if let Some(r) = r {
                if outside(other) && domain_of_region[r as usize] != i32::MIN {
                    m.entry(domain_of_region[r as usize])
                        .or_default()
                        .push(i as u32);
                }
            }
        }
    }
    m
}

fn sorted_pair(a: u32, b: u32) -> (u32, u32) {
    if a < b {
        (a, b)
    } else {
        (b, a)
    }
}

/// The label of the geom edge, among the outer edges of `domain`, closest to `p` (preferring straight edges whose
/// outward normal aligns with `want_normal` when resolving `Outward` corner facets).
fn nearest_outer_label(
    ev: &geom::eval::Evaluated,
    labels: &LabelMap,
    outer_edges: &BTreeMap<i32, Vec<u32>>,
    domain: i32,
    p: [f64; 2],
    want_normal: Option<[f64; 2]>,
) -> Result<i32, String> {
    let cands = outer_edges.get(&domain).ok_or_else(|| {
        format!(
            "region '{}' has no edge on the outside of the model, but the mesh has a boundary facet on it",
            labels.name_of_domain(domain).unwrap_or("?")
        )
    })?;
    let cx = ev.complex();
    let mut best = (f64::INFINITY, None);
    for pass in 0..2 {
        for &e in cands {
            let is_curved = ev.min_radius_of_curvature(e).is_finite();
            if pass == 0 && !is_curved {
                if let Some(wn) = want_normal {
                    let aligned = cx
                        .facet_normals(e)
                        .into_iter()
                        .any(|n| n[0] * wn[0] + n[2] * wn[1] > 0.35);
                    if !aligned {
                        continue;
                    }
                }
            }
            let (q, _) = ev.edge_closest(e, [p[0], 0.0, p[1]]);
            let d = (q[0] - p[0]).hypot(q[2] - p[1]);
            if d < best.0 {
                best = (d, Some(e));
            }
        }
        if best.1.is_some() {
            break;
        }
    }
    let e = best.1.ok_or("no candidate edge")?;
    labels
        .label_of_edge(e)
        .ok_or_else(|| format!("edge {e} has no boundary label"))
}

type PhysPart2d = (
    SimplexMesh,
    BTreeMap<(u32, u32), i32>,
    Vec<([u32; 2], [f64; 2])>,
);

#[allow(clippy::too_many_arguments)]
fn finish_extract_physical_2d(
    mut phys: SimplexMesh,
    by_pair: BTreeMap<(u32, u32), i32>,
    remapped_en: Vec<([u32; 2], [f64; 2])>,
    eval: Arc<geom::eval::Evaluated>,
    labels: LabelMap,
    warnings: Vec<String>,
    domain_of_region: &[i32],
    phys_to_full: Vec<usize>,
) -> Result<(MeshedGeom, Vec<usize>), String> {
    let outer_edges = collect_outer_geom_edges(&eval, &labels, domain_of_region);
    let mut edge_use: BTreeMap<(u32, u32), (usize, usize, u32, u32)> = BTreeMap::new();
    for ci in 0..phys.n_cells() {
        let v = phys.cell(ci);
        for k in 0..3 {
            let (a, b) = (v[k], v[(k + 1) % 3]);
            let key = sorted_pair(a, b);
            edge_use
                .entry(key)
                .and_modify(|e| e.0 += 1)
                .or_insert((1, ci, a, b));
        }
    }
    let mut facets = phys.facets.clone();
    let mut facet_labels = phys.facet_labels.clone();
    for (pair, (count, owner, a, b)) in edge_use {
        if count != 1 || by_pair.contains_key(&pair) {
            continue;
        }
        let pa = phys.point(a as usize);
        let pb = phys.point(b as usize);
        let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
        let v = phys.cell(owner);
        let mut cen = [0.0; 2];
        for &vi in v {
            let p = phys.point(vi as usize);
            cen[0] += p[0] / 3.0;
            cen[1] += p[1] / 3.0;
        }
        let dx = pb[0] - pa[0];
        let dz = pb[1] - pa[1];
        let len = dx.hypot(dz).max(1e-300);
        let mut n_out = [dz / len, -dx / len];
        if n_out[0] * (mid[0] - cen[0]) + n_out[1] * (mid[1] - cen[1]) < 0.0 {
            n_out = [-n_out[0], -n_out[1]];
        }
        let lab = nearest_outer_label(
            &eval,
            &labels,
            &outer_edges,
            phys.cell_labels[owner],
            mid,
            Some(n_out),
        )?;
        facets.extend_from_slice(&[a, b]);
        facet_labels.push(lab);
    }
    phys = SimplexMesh::new(
        2,
        phys.points,
        phys.cells,
        phys.cell_labels,
        facets,
        facet_labels,
    );
    if !remapped_en.is_empty() {
        let en3: Vec<([u32; 2], [f64; 3])> = remapped_en
            .iter()
            .map(|&(pr, p)| (pr, [p[0], p[1], 0.0]))
            .collect();
        phys.set_edge_nodes(&en3);
    }
    Ok((
        MeshedGeom {
            mesh: phys,
            cells: None,
            labels,
            eval,
            warnings,
        },
        phys_to_full,
    ))
}

fn domain_of_region_and_pml(
    eval: &geom::eval::Evaluated,
    labels: &LabelMap,
) -> (Vec<i32>, BTreeSet<i32>) {
    let mut domain_of_region = vec![i32::MIN; eval.regions().len()];
    for d in &labels.domains {
        domain_of_region[d.region as usize] = d.id;
    }
    let pml_domains = eval
        .pml_regions()
        .iter()
        .map(|p| domain_of_region[p.region as usize])
        .collect();
    (domain_of_region, pml_domains)
}

/// Extracts the physical 2D simplex interior (`!pml_domains`) from a `MeshedGeom`, preserving
/// surviving interior facets and restoring boundary labels on newly exposed physical-PML interfaces,
/// and returns `(physical_geom, phys_to_full_vertex_map)`.
pub fn extract_physical_simplex_2d(g: &MeshedGeom) -> Result<(MeshedGeom, Vec<usize>), String> {
    if g.mesh.dim != 2 {
        return Err("extract_physical_simplex_2d requires a 2D mesh".into());
    }
    let pieces = g.eval.pml_regions();
    let n_pts = g.mesh.n_points();
    if pieces.is_empty() {
        return Ok((
            MeshedGeom {
                mesh: g.mesh.clone(),
                cells: None,
                labels: g.labels.clone(),
                eval: g.eval.clone(),
                warnings: g.warnings.clone(),
            },
            (0..n_pts).collect(),
        ));
    }
    let (domain_of_region, pml_domains) = domain_of_region_and_pml(&g.eval, &g.labels);
    let ((phys, by_pair, remapped_en), phys_to_full) =
        physical_part_with_map(&g.mesh, &pml_domains);
    if phys.n_cells() == 0 {
        return Err("nothing is left of the model outside its absorbing layers".into());
    }
    if phys.n_cells() == g.mesh.n_cells() {
        return Ok((
            MeshedGeom {
                mesh: phys,
                cells: None,
                labels: g.labels.clone(),
                eval: g.eval.clone(),
                warnings: g.warnings.clone(),
            },
            phys_to_full,
        ));
    }

    finish_extract_physical_2d(
        phys,
        by_pair,
        remapped_en,
        g.eval.clone(),
        g.labels.clone(),
        g.warnings.clone(),
        &domain_of_region,
        phys_to_full,
    )
}

/// Extracts the physical 2D simplex interior (`!pml_domains`) from a native [`MixedDiscretisation`]
/// (`Tri` physical core + `Quad` structured PML), restoring boundary labels on physical-PML interfaces,
/// and returns `(physical_geom, phys_to_full_vertex_map)`.
pub fn extract_physical_simplex_2d_from_mixed(
    md: &MixedDiscretisation,
    eval: Arc<geom::eval::Evaluated>,
    labels: LabelMap,
) -> Result<(MeshedGeom, Vec<usize>), String> {
    if md.dim != 2 {
        return Err("extract_physical_simplex_2d_from_mixed requires a 2D mesh".into());
    }
    let (domain_of_region, pml_domains) = domain_of_region_and_pml(&eval, &labels);
    let keep: Vec<usize> = (0..md.n_cells())
        .filter(|&c| !pml_domains.contains(&md.cell_labels[c]))
        .collect();
    if keep.is_empty() {
        return Err("nothing is left of the model outside its absorbing layers".into());
    }
    for &c in &keep {
        if md.cell_type(c) != CellType::Tri {
            return Err(format!(
                "extract_physical_simplex_2d_from_mixed: physical cell {c} is {:?}, expected Tri",
                md.cell_type(c)
            ));
        }
    }

    let n_pts = md.n_points();
    let (new_id, points, phys_to_full) = if keep.len() == md.n_cells() {
        (
            (0..n_pts as u32).collect::<Vec<_>>(),
            md.points.clone(),
            (0..n_pts).collect::<Vec<_>>(),
        )
    } else {
        let mut used = vec![false; n_pts];
        for &c in &keep {
            for &v in md.cell(c) {
                used[v as usize] = true;
            }
        }
        let mut new_id = vec![u32::MAX; n_pts];
        let mut n = 0u32;
        let mut points = Vec::new();
        let mut phys_to_full = Vec::new();
        for v in 0..n_pts {
            if used[v] {
                new_id[v] = n;
                n += 1;
                points.extend_from_slice(md.point(v));
                phys_to_full.push(v);
            }
        }
        (new_id, points, phys_to_full)
    };

    let mut cells = Vec::with_capacity(keep.len() * 3);
    let mut cell_labels = Vec::with_capacity(keep.len());
    let mut edges: BTreeSet<(u32, u32)> = BTreeSet::new();
    for &c in &keep {
        let vs = md.cell(c);
        let mapped = [
            new_id[vs[0] as usize],
            new_id[vs[1] as usize],
            new_id[vs[2] as usize],
        ];
        for k in 0..3 {
            edges.insert(sorted_pair(mapped[k], mapped[(k + 1) % 3]));
        }
        cells.extend_from_slice(&mapped);
        cell_labels.push(md.cell_labels[c]);
    }

    let mut facets = Vec::new();
    let mut facet_labels = Vec::new();
    let mut by_pair = BTreeMap::new();
    for f in 0..md.n_facets() {
        let v = md.facet(f);
        if v.len() != 2 {
            continue;
        }
        let (a, b) = (new_id[v[0] as usize], new_id[v[1] as usize]);
        if a == u32::MAX || b == u32::MAX || !edges.contains(&sorted_pair(a, b)) {
            continue;
        }
        facets.extend_from_slice(&[a, b]);
        facet_labels.push(md.facet_labels[f]);
        by_pair.insert(sorted_pair(a, b), md.facet_labels[f]);
    }

    let mut remapped_en = Vec::new();
    for &(eid, pos) in &md.edge_nodes {
        let (u, v) = md.edges[eid as usize];
        let (nu, nv) = (new_id[u as usize], new_id[v as usize]);
        if nu != u32::MAX && nv != u32::MAX && edges.contains(&sorted_pair(nu, nv)) {
            remapped_en.push(([nu.min(nv), nu.max(nv)], [pos[0], pos[1]]));
        }
    }

    let mut remapped_qp = Vec::new();
    for &eid in &md.qp_edges {
        let (u, v) = md.edges[eid as usize];
        let (nu, nv) = (new_id[u as usize], new_id[v as usize]);
        if nu != u32::MAX && nv != u32::MAX && edges.contains(&sorted_pair(nu, nv)) {
            remapped_qp.push([nu.min(nv), nu.max(nv)]);
        }
    }
    let mut phys = SimplexMesh::new(2, points, cells, cell_labels, facets, facet_labels);
    if !remapped_en.is_empty() {
        let en3: Vec<([u32; 2], [f64; 3])> = remapped_en
            .iter()
            .map(|&(pr, p)| (pr, [p[0], p[1], 0.0]))
            .collect();
        phys.set_edge_nodes(&en3);
    }
    if !remapped_qp.is_empty() {
        phys.set_qp_edges(&remapped_qp);
    }

    if keep.len() == md.n_cells() {
        return Ok((
            MeshedGeom {
                mesh: phys,
                cells: None,
                labels,
                eval,
                warnings: vec![],
            },
            phys_to_full,
        ));
    }

    finish_extract_physical_2d(
        phys,
        by_pair,
        remapped_en,
        eval,
        labels,
        vec![],
        &domain_of_region,
        phys_to_full,
    )
}

fn append_interior_2d_facets(
    cm: &mut CellMesh<2>,
    facet_label: &BTreeMap<(u32, u32), i32>,
    n_phys_points: usize,
) {
    let mut emitted: BTreeSet<(u32, u32)> = BTreeSet::new();
    for f in 0..cm.n_facets() {
        let fv = cm.facet(f);
        if fv.len() == 2 {
            emitted.insert(sorted_pair(fv[0], fv[1]));
        }
    }
    type EdgeCells = BTreeMap<(u32, u32), Vec<(usize, u32, u32)>>;
    let mut edge_cells: EdgeCells = BTreeMap::new();
    for ci in 0..cm.n_cells() {
        let vs = cm.cell(ci);
        for k in 0..vs.len() {
            let (a, b) = (vs[k], vs[(k + 1) % vs.len()]);
            edge_cells
                .entry(sorted_pair(a, b))
                .or_default()
                .push((ci, a, b));
        }
    }
    for (&(a, b), &lab) in facet_label {
        if (a as usize) >= n_phys_points || (b as usize) >= n_phys_points {
            continue;
        }
        let key = sorted_pair(a, b);
        if emitted.contains(&key) {
            continue;
        }
        if let Some(owners) = edge_cells.get(&key) {
            if owners.len() == 2 {
                let (c0, oa0, ob0) = owners[0];
                let (c1, oa1, ob1) = owners[1];
                let (oa, ob) = if cm.label[c0] <= cm.label[c1] {
                    (oa0, ob0)
                } else {
                    (oa1, ob1)
                };
                cm.push_facet(&[oa, ob], lab);
                emitted.insert(key);
            }
        }
    }
}

fn physical_part(m: &SimplexMesh, drop: &BTreeSet<i32>) -> PhysPart2d {
    physical_part_with_map(m, drop).0
}

/// The mesh without the cells of `drop`, vertices renumbered in order (`unchanged` when `drop` removes 0 cells),
/// surviving facet labels by sorted vertex pair, surviving curved 2D `edge_nodes`, and `phys_to_full` map.
fn physical_part_with_map(m: &SimplexMesh, drop: &BTreeSet<i32>) -> (PhysPart2d, Vec<usize>) {
    let keep: Vec<usize> = (0..m.n_cells())
        .filter(|&c| !drop.contains(&m.cell_labels[c]))
        .collect();
    if keep.len() == m.n_cells() {
        let mut by_pair = BTreeMap::new();
        for f in 0..m.n_facets() {
            let v = m.facet(f);
            by_pair.insert(sorted_pair(v[0], v[1]), m.facet_labels[f]);
        }
        let en: Vec<([u32; 2], [f64; 2])> = m
            .edge_node_list()
            .into_iter()
            .map(|(pr, p)| (pr, [p[0], p[1]]))
            .collect();
        let phys_to_full: Vec<usize> = (0..m.n_points()).collect();
        return ((m.clone(), by_pair, en), phys_to_full);
    }
    let mut used = vec![false; m.n_points()];
    for &c in &keep {
        for &v in m.cell(c) {
            used[v as usize] = true;
        }
    }
    let mut new_id = vec![u32::MAX; m.n_points()];
    let mut n = 0u32;
    let mut points = vec![];
    let mut phys_to_full = vec![];
    for v in 0..m.n_points() {
        if used[v] {
            new_id[v] = n;
            n += 1;
            points.extend_from_slice(m.point(v));
            phys_to_full.push(v);
        }
    }
    let mut cells = vec![];
    let mut cell_labels = vec![];
    let mut edges: BTreeSet<(u32, u32)> = BTreeSet::new();
    for &c in &keep {
        let v: Vec<u32> = m.cell(c).iter().map(|&x| new_id[x as usize]).collect();
        for k in 0..3 {
            edges.insert(sorted_pair(v[k], v[(k + 1) % 3]));
        }
        cells.extend_from_slice(&v);
        cell_labels.push(m.cell_labels[c]);
    }
    let mut facets = vec![];
    let mut facet_labels = vec![];
    let mut by_pair = BTreeMap::new();
    for f in 0..m.n_facets() {
        let v = m.facet(f);
        let (a, b) = (new_id[v[0] as usize], new_id[v[1] as usize]);
        if a == u32::MAX || b == u32::MAX || !edges.contains(&sorted_pair(a, b)) {
            continue;
        }
        facets.extend_from_slice(&[a, b]);
        facet_labels.push(m.facet_labels[f]);
        by_pair.insert(sorted_pair(a, b), m.facet_labels[f]);
    }
    let mut remapped_en = Vec::new();
    for ([u, v], p) in m.edge_node_list() {
        let (nu, nv) = (new_id[u as usize], new_id[v as usize]);
        if nu != u32::MAX && nv != u32::MAX && edges.contains(&sorted_pair(nu, nv)) {
            remapped_en.push(([nu.min(nv), nu.max(nv)], [p[0], p[1]]));
        }
    }
    let mut remapped_qp = Vec::new();
    for [u, v] in m.qp_edge_list() {
        let (nu, nv) = (new_id[u as usize], new_id[v as usize]);
        if nu != u32::MAX && nv != u32::MAX && edges.contains(&sorted_pair(nu, nv)) {
            remapped_qp.push([nu.min(nv), nu.max(nv)]);
        }
    }
    let mut phys = SimplexMesh::new(2, points, cells, cell_labels, facets, facet_labels);
    if !remapped_en.is_empty() {
        let en3: Vec<([u32; 2], [f64; 3])> = remapped_en
            .iter()
            .map(|&(pr, p)| (pr, [p[0], p[1], 0.0]))
            .collect();
        phys.set_edge_nodes(&en3);
    }
    if !remapped_qp.is_empty() {
        phys.set_qp_edges(&remapped_qp);
    }
    ((phys, by_pair, remapped_en), phys_to_full)
}

#[cfg(test)]
mod tests {
    use crate::meshing::{mesh_model, MeshPlan, PmlMode};
    use geom::model::{Model, PmlCoordKind, RegionKind, Side};

    #[test]
    fn cross_domain_si_air_sapphire_partial_sides_meshes_without_missing_piece_error() {
        let mut m = Model::new_2d();
        let air = m.rect("air", (-2.0, 0.3), (2.0, 1.5));
        let si = m.rect("si", (-2.0, 0.0), (2.0, 0.3));
        let sap = m.rect("sap", (-2.0, -1.2), (2.0, 0.0));
        m.overlay_full(
            &[
                ("Sapphire", sap, RegionKind::Material, None),
                ("Si", si, RegionKind::Material, None),
                ("Air", air, RegionKind::Material, None),
            ],
            &[],
        );
        m.pml_outward(
            "pml",
            PmlCoordKind::Cartesian,
            &[Side::XMin, Side::XMax, Side::ZMax],
            0.4,
            3.0,
            2.0,
        );

        let plan = MeshPlan {
            pml: PmlMode::Structured,
            ..MeshPlan::simple(0.25)
        };
        let built = mesh_model(&m.list, &plan)
            .expect("stacked Air+Si+Sapphire partial-side PML must mesh without bailing on missing adjacent pieces");
        assert!(built.mesh.n_cells() > 0);
        assert!(
            !built.eval.pml_regions().is_empty(),
            "expected PML regions on partial sides"
        );
    }
}
