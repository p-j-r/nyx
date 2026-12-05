// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Absorbing layers across the two halves of a project: the geometry cuts or extrudes a region into the physical part and one piece per
//! side or shell (`Pml` feature), and the physics stretches the coordinates in each piece (`pml` or `infinite_element` condition).
//! `add_pml_conditions` writes one condition per piece from the geometry, with joint multi-material wavelength auto-calibration so
//! adjacent regions sharing a PML slab/shell use identical coordinate stretching.

use crate::engine::Engine;
use femcore::material::{isotropic_stiffness, rotate_m6_global, M6};
use femcore::mesh::cells::CellType;
use femcore::meshing::physics_size::backward_wave_mpml_ratio;
use femcore::pml::auto_scale_params;
use geom::model::{PmlCoordKind, PmlGrowMode, PmlRole};
use geom::sim::PmlRegion;
use nyx_physics::{BcSpec, Error, MaterialAssign, Mesh};
use serde_json::{json, Map, Value};
use std::collections::{BTreeMap, BTreeSet};

fn dir_name(s: i8) -> &'static str {
    match s {
        0 => "off",
        s if s < 0 => "minus",
        _ => "plus",
    }
}

fn coord_name(c: PmlCoordKind) -> &'static str {
    match c {
        PmlCoordKind::Auto | PmlCoordKind::Cartesian => "cartesian",
        PmlCoordKind::Cylindrical => "cylindrical",
        PmlCoordKind::Spherical => "spherical",
    }
}

fn mode_name(m: PmlGrowMode) -> &'static str {
    match m {
        PmlGrowMode::Inward => "inward",
        PmlGrowMode::Outward => "outward",
    }
}

fn cartesian_piece_bounds(r: &PmlRegion, d_actual: f64, dim2: bool) -> ([f64; 3], [f64; 3]) {
    let mut lo = r.window.lo;
    let mut hi = r.window.hi;
    for a in 0..3 {
        if dim2 && a == 1 {
            lo[1] = 0.0;
            hi[1] = 0.0;
            continue;
        }
        match (r.mode, r.sides[a]) {
            (PmlGrowMode::Outward, s) if s > 0 => {
                lo[a] = r.window.hi[a];
                hi[a] = r.window.hi[a] + d_actual;
            }
            (PmlGrowMode::Outward, s) if s < 0 => {
                lo[a] = r.window.lo[a] - d_actual;
                hi[a] = r.window.lo[a];
            }
            (PmlGrowMode::Inward, s) if s > 0 => {
                lo[a] = r.window.hi[a];
                hi[a] = r.window.hi[a] + d_actual;
            }
            (PmlGrowMode::Inward, s) if s < 0 => {
                lo[a] = r.window.lo[a] - d_actual;
                hi[a] = r.window.lo[a];
            }
            _ => {}
        }
    }
    (lo, hi)
}

fn piece_outward_normals(r: &PmlRegion, dim2: bool) -> Vec<[f64; 3]> {
    let mut out = Vec::new();
    match r.coord {
        PmlCoordKind::Auto | PmlCoordKind::Cartesian => {
            if r.sides[0] != 0 {
                out.push([r.sides[0] as f64, 0.0, 0.0]);
            }
            if !dim2 && r.sides[1] != 0 {
                out.push([0.0, r.sides[1] as f64, 0.0]);
            }
            if r.sides[2] != 0 {
                out.push([0.0, 0.0, r.sides[2] as f64]);
            }
        }
        PmlCoordKind::Cylindrical => {
            let ax = r.axis;
            let an = (ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]).sqrt();
            let a_hat = if an > 1e-30 {
                [ax[0] / an, ax[1] / an, ax[2] / an]
            } else if dim2 {
                [0.0, 1.0, 0.0]
            } else {
                [0.0, 0.0, 1.0]
            };
            if matches!(r.role, PmlRole::EndCap | PmlRole::CornerAnnulus) || r.sides[2] != 0 {
                let s = if r.sides[2] < 0 { -1.0 } else { 1.0 };
                out.push([s * a_hat[0], s * a_hat[1], s * a_hat[2]]);
            }
            if matches!(r.role, PmlRole::RadialShell | PmlRole::CornerAnnulus) || r.sides[0] != 0 {
                for k in 0..8 {
                    let th = 2.0 * std::f64::consts::PI * (k as f64) / 8.0;
                    let (s, c) = th.sin_cos();
                    if dim2 {
                        out.push([c, 0.0, s]);
                    } else {
                        out.push([c, s, 0.0]);
                    }
                }
            }
        }
        PmlCoordKind::Spherical => {
            out.extend_from_slice(&[
                [1.0, 0.0, 0.0],
                [-1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, -1.0, 0.0],
                [0.0, 0.0, 1.0],
                [0.0, 0.0, -1.0],
            ]);
        }
    }
    if out.is_empty() {
        out.push([1.0, 0.0, 0.0]);
    }
    out
}

#[inline]
fn snap_s_dist_endpoint(s: f64) -> f64 {
    if s.abs() <= 1e-12 {
        0.0
    } else if (1.0 - s).abs() <= 1e-12 {
        1.0
    } else {
        s
    }
}

fn pml_spec_for_region(
    p: &PmlRegion,
    cad_bbox: ([f64; 3], [f64; 3]),
    mesh_bbox: ([f64; 3], [f64; 3]),
    dim2: bool,
) -> femcore::props::Pml {
    use femcore::props::{Pml, PmlCoord, PmlDir};
    let dir = |s: i8| match s {
        0 => PmlDir::Off,
        s if s < 0 => PmlDir::Minus,
        _ => PmlDir::Plus,
    };
    let (x, y, z) = if dim2 {
        (dir(p.sides[0]), PmlDir::Off, dir(p.sides[2]))
    } else {
        (dir(p.sides[0]), dir(p.sides[1]), dir(p.sides[2]))
    };
    let (coord, bounds) = match p.coord {
        PmlCoordKind::Spherical => {
            (PmlCoord::Spherical { center: p.center, r_in: p.r_in, thickness: p.thickness }, None)
        }
        PmlCoordKind::Cylindrical if p.r_in > 0.0 => {
            let ax_len = (p.axis[0] * p.axis[0] + p.axis[1] * p.axis[1] + p.axis[2] * p.axis[2]).sqrt();
            let a_hat = if ax_len > 1e-30 {
                [p.axis[0] / ax_len, p.axis[1] / ax_len, p.axis[2] / ax_len]
            } else if dim2 {
                [0.0, 1.0, 0.0]
            } else {
                [0.0, 0.0, 1.0]
            };
            let c_dot_a = p.center[0] * a_hat[0] + p.center[1] * a_hat[1] + p.center[2] * a_hat[2];
            let s_dot = p.sides[0] as f64 * a_hat[0] + p.sides[1] as f64 * a_hat[1] + p.sides[2] as f64 * a_hat[2];
            let radial_on = matches!(p.role, PmlRole::RadialShell | PmlRole::CornerAnnulus);
            let axial = if matches!(p.role, PmlRole::EndCap | PmlRole::CornerAnnulus) {
                if s_dot < -0.5 {
                    PmlDir::Minus
                } else if s_dot > 0.5 {
                    PmlDir::Plus
                } else {
                    PmlDir::Off
                }
            } else {
                PmlDir::Off
            };
            let z_in = match axial {
                PmlDir::Plus => p.z_range[1] - c_dot_a,
                PmlDir::Minus => p.z_range[0] - c_dot_a,
                PmlDir::Off => 0.0,
            };
            let r_thickness = if radial_on { p.thickness } else { 0.0 };
            let z_thickness = if axial != PmlDir::Off { p.thickness } else { 0.0 };
            (
                PmlCoord::Cylindrical {
                    center: p.center,
                    axis: a_hat,
                    r_in: p.r_in,
                    r_thickness,
                    radial_on,
                    axial,
                    z_in,
                    z_thickness,
                },
                None,
            )
        }
        _ => {
            let (mut lo, mut hi) = if cad_bbox.0[0] <= cad_bbox.1[0] && cad_bbox.0[2] <= cad_bbox.1[2] {
                let mut clo = cad_bbox.0;
                let mut chi = cad_bbox.1;
                if dim2 && clo[1] > chi[1] {
                    clo[1] = 0.0;
                    chi[1] = 0.0;
                }
                (clo, chi)
            } else {
                mesh_bbox
            };
            if p.thickness > 0.0 && p.thickness.is_finite() {
                for a in 0..3 {
                    if dim2 && a == 1 {
                        lo[1] = 0.0;
                        hi[1] = 0.0;
                        continue;
                    }
                    if p.sides[a] < 0 && p.window.lo[a].is_finite() {
                        lo[a] = p.window.lo[a] - p.thickness;
                        hi[a] = p.window.lo[a];
                    } else if p.sides[a] > 0 && p.window.hi[a].is_finite() {
                        lo[a] = p.window.hi[a];
                        hi[a] = p.window.hi[a] + p.thickness;
                    }
                }
            }
            (PmlCoord::Cartesian, Some((lo, hi)))
        }
    };
    Pml { x, y, z, strength: 1.0, order: p.grading, re: 1.0, coord, bounds, ..Default::default() }
}

fn cell_mesh_domain_s_dist_bounds<const D: usize>(
    cm: &femcore::mesh::cells::CellMesh<D>,
    dom_id: i32,
    make_spec: impl FnOnce(([f64; 3], [f64; 3])) -> femcore::props::Pml,
) -> Option<[f64; 2]> {
    let mut seen_verts: BTreeSet<u32> = BTreeSet::new();
    let mut seen_edges: BTreeSet<[u32; 2]> = BTreeSet::new();
    let mut seen_quads: BTreeSet<[u32; 4]> = BTreeSet::new();
    let mut curved_pts: Vec<[f64; 3]> = Vec::new();

    for c in 0..cm.n_cells() {
        if cm.label[c] != dom_id {
            continue;
        }
        let vs = cm.cell(c);
        for &v in vs {
            seen_verts.insert(v);
        }
        if !cm.edge_nodes.is_empty() {
            let pairs: &[(usize, usize)] = match cm.types[c] {
                CellType::Tri => &[(0, 1), (0, 2), (1, 2)],
                CellType::Quad => &[(0, 1), (1, 2), (2, 3), (3, 0)],
                CellType::Tet => &[(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
                CellType::Prism => &[(0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5), (0, 3), (1, 4), (2, 5)],
                CellType::Hex => {
                    &[(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)]
                }
            };
            for &(i, j) in pairs {
                let key = [vs[i].min(vs[j]), vs[i].max(vs[j])];
                if seen_edges.insert(key) {
                    if let Some(ep) = cm.edge_node(key[0], key[1]) {
                        curved_pts.push(femcore::section::wafer_point(&ep, D));
                    }
                }
            }
        }
        if !cm.quad_face_nodes.is_empty() {
            if cm.types[c] == CellType::Quad {
                let q = [vs[0], vs[1], vs[2], vs[3]];
                let key = femcore::mesh::cells::canonical_quad_face(q);
                if seen_quads.insert(key) {
                    if let Some(qp) = cm.quad_face_node(q) {
                        curved_pts.push(femcore::section::wafer_point(&qp, D));
                    }
                }
            } else {
                for f in cm.types[c].faces() {
                    if f.len() == 4 {
                        let q = [vs[f[0] as usize], vs[f[1] as usize], vs[f[2] as usize], vs[f[3] as usize]];
                        let key = femcore::mesh::cells::canonical_quad_face(q);
                        if seen_quads.insert(key) {
                            if let Some(qp) = cm.quad_face_node(q) {
                                curved_pts.push(femcore::section::wafer_point(&qp, D));
                            }
                        }
                    }
                }
            }
        }
    }

    if seen_verts.is_empty() {
        return None;
    }

    let mut mesh_lo = [f64::INFINITY; 3];
    let mut mesh_hi = [f64::NEG_INFINITY; 3];
    for &v in &seen_verts {
        let wp = femcore::section::wafer_point(&cm.points[v as usize], D);
        for a in 0..3 {
            mesh_lo[a] = mesh_lo[a].min(wp[a]);
            mesh_hi[a] = mesh_hi[a].max(wp[a]);
        }
    }
    for wp in &curved_pts {
        for a in 0..3 {
            mesh_lo[a] = mesh_lo[a].min(wp[a]);
            mesh_hi[a] = mesh_hi[a].max(wp[a]);
        }
    }

    let spec = make_spec((mesh_lo, mesh_hi));
    let mut s_min = f64::INFINITY;
    let mut s_max = f64::NEG_INFINITY;
    for &v in &seen_verts {
        let wp = femcore::section::wafer_point(&cm.points[v as usize], D);
        let s = femcore::pml::pml_jacobian(&spec, Some((mesh_lo, mesh_hi)), wp, D, false).s_dist;
        s_min = s_min.min(s);
        s_max = s_max.max(s);
    }
    for &wp in &curved_pts {
        let s = femcore::pml::pml_jacobian(&spec, Some((mesh_lo, mesh_hi)), wp, D, false).s_dist;
        s_min = s_min.min(s);
        s_max = s_max.max(s);
    }

    if !s_min.is_finite() || !s_max.is_finite() {
        return None;
    }
    Some([snap_s_dist_endpoint(s_min), snap_s_dist_endpoint(s_max)])
}

impl Engine {
    /// Adds a `pml` (or `infinite_element` for static studies) condition for every absorbing piece of the geometry to `physics`
    /// (replacing existing absorbing conditions on those pieces). When `strength <= 0.0`, parameters are jointly auto-calibrated
    /// across adjacent materials sharing each PML slab/shell from the study's wavelengths.
    pub fn add_pml_conditions(&mut self, physics: &str, strength: f64) -> Result<Value, Error> {
        let s_opt = (strength > 0.0).then_some(strength);
        self.add_pml_conditions_with(physics, s_opt, None, None, None)
    }

    /// Full absorbing-condition generator supporting explicit or auto-calibrated `strength`, `profile` (`"auto"`, `"kappa_polynomial"`,
    /// `"rational"`, `"exponential"`), `auto_scale`, and `target_reflection`.
    pub fn add_pml_conditions_with(
        &mut self,
        physics: &str,
        strength: Option<f64>,
        profile: Option<&str>,
        auto_scale: Option<bool>,
        target_reflection: Option<f64>,
    ) -> Result<Value, Error> {
        let p = crate::physics_for(&self.registry, physics)?;
        let spec_before = self.project.spec(physics).cloned();
        let study_kind = spec_before.as_ref().map(|s| s.study.kind.as_str()).unwrap_or("");
        let use_infinite_element = physics == "dfs"
            || (physics == "sms" && study_kind == "static")
            || (!p.bc_kinds().iter().any(|k| k.kind == "pml")
                && p.bc_kinds().iter().any(|k| k.kind == "infinite_element"));
        let bc_kind = if use_infinite_element { "infinite_element" } else { "pml" };
        let Some(bc_desc) = p.bc_kinds().into_iter().find(|k| k.kind == bc_kind) else {
            return Err(Error::invalid(format!("{} has no absorbing layers (no `{bc_kind}` condition)", p.name())));
        };
        let allowed_keys: BTreeSet<String> = bc_desc.params.into_iter().map(|pd| pd.name).collect();

        let ev = femcore::meshing::geomdrive::evaluate(&self.project.geometry).map_err(Error::Invalid)?;
        let labels = ev.label_map().map_err(|e| Error::invalid(e.to_string()))?;
        if ev.pml_regions().is_empty() {
            return Err(Error::invalid("the geometry has no absorbing layers; add them with add_pml first"));
        }

        let dim2 = self.project.geometry.dim == 2;
        let want_auto = auto_scale.unwrap_or_else(|| strength.is_none_or(|s| s <= 0.0));
        let r0 = target_reflection.unwrap_or(1e-6).clamp(1e-15, 0.5);
        let is_eigen = !matches!(
            study_kind,
            "driven"
                | "nonlinear_driven"
                | "dgtd"
                | "fdtd"
                | "static"
                | "electrostatic"
                | "heat_stationary"
                | "magnetostatic"
        );
        let resolved_profile = match profile.map(str::trim).filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("auto"))
        {
            Some(pr) => pr.to_ascii_lowercase(),
            None if use_infinite_element => "rational".to_string(),
            None if !is_eigen => "rational".to_string(),
            None => "kappa_polynomial".to_string(),
        };
        let is_rational = resolved_profile == "rational";

        // Collect per-domain wavelengths when a problem spec exists for this physics.
        let lib = self.library().ok();
        let domain_names: Vec<&str> = labels.domains.iter().map(|d| d.name.as_str()).collect();
        let expanded_wavelengths: BTreeMap<String, f64> = spec_before
            .as_ref()
            .map(|s| p.sizing(s, lib.as_ref()).expand_wildcards(&domain_names).wavelengths)
            .unwrap_or_default();

        let region_wavelength = |r: &PmlRegion| -> Option<f64> {
            let dom_name = &labels.domains[r.region as usize].name;
            if let Some(&w) = expanded_wavelengths.get(dom_name) {
                if w.is_finite() && w > 0.0 {
                    return Some(w);
                }
            }
            if let Some(parent_idx) = r.parent {
                if let Some(parent_dom) = labels.domains.get(parent_idx as usize) {
                    if let Some(&w) = expanded_wavelengths.get(&parent_dom.name) {
                        if w.is_finite() && w > 0.0 {
                            return Some(w);
                        }
                    }
                }
            }
            None
        };

        // Group adjacent materials sharing the same PML slab/shell `(coord, sides, role)` so their
        // coordinate stretching parameters `(strength, order, profile, kappa_max/curvature, bounds)` are identical.
        type GroupKey = (u8, [i8; 3], u8);
        let group_key = |r: &PmlRegion| -> GroupKey {
            let c_code = match r.coord {
                PmlCoordKind::Auto | PmlCoordKind::Cartesian => 0,
                PmlCoordKind::Cylindrical => 1,
                PmlCoordKind::Spherical => 2,
            };
            let r_code = r.role as u8;
            (c_code, r.sides, r_code)
        };

        let mut group_lambdas: BTreeMap<GroupKey, (f64, f64)> = BTreeMap::new();
        for r in ev.pml_regions() {
            let key = group_key(r);
            let entry = group_lambdas.entry(key).or_insert((f64::INFINITY, 0.0));
            if let Some(w) = region_wavelength(r) {
                entry.0 = entry.0.min(w);
                entry.1 = entry.1.max(w);
            }
        }
        let all_min =
            expanded_wavelengths.values().copied().filter(|&w| w.is_finite() && w > 0.0).fold(f64::INFINITY, f64::min);
        let all_max =
            expanded_wavelengths.values().copied().filter(|&w| w.is_finite() && w > 0.0).fold(0.0_f64, f64::max);

        let mut pieces: Vec<(String, Value)> = Vec::with_capacity(ev.pml_regions().len());
        for r in ev.pml_regions() {
            let name = labels.domains[r.region as usize].name.clone();
            let y_dir = if dim2 { "off" } else { dir_name(r.sides[1]) };
            let key = group_key(r);
            let (mut lmin, mut lmax) = group_lambdas.get(&key).copied().unwrap_or((f64::INFINITY, 0.0));
            if !lmin.is_finite() || lmax <= 0.0 {
                if all_min.is_finite() && all_max > 0.0 {
                    lmin = all_min;
                    lmax = all_max;
                } else {
                    let fallback = 2.0 * r.thickness.abs().max(1e-6);
                    lmin = fallback;
                    lmax = fallback;
                }
            }
            let d_opt = (r.thickness > 0.0 && r.thickness.is_finite()).then_some(r.thickness);
            let cal = auto_scale_params(lmin, lmax, d_opt, r.grading, r0, is_eigen, is_rational);
            let d_actual = d_opt.unwrap_or(cal.d_auto);
            let strength_val = match strength {
                Some(s) if s > 0.0 && !want_auto => s,
                _ => cal.psi_max,
            };

            let is_legacy_cartesian_inward = !use_infinite_element
                && !want_auto
                && profile.is_none()
                && target_reflection.is_none()
                && matches!(r.coord, PmlCoordKind::Auto | PmlCoordKind::Cartesian)
                && r.mode == PmlGrowMode::Inward;

            if is_legacy_cartesian_inward {
                pieces.push((
                    name,
                    json!({
                        "x": dir_name(r.sides[0]),
                        "y": y_dir,
                        "z": dir_name(r.sides[2]),
                        "strength": strength_val,
                        "order": r.grading,
                        "re": 1.0
                    }),
                ));
                continue;
            }

            let mut m = Map::new();
            let mut insert_if_allowed = |k: &str, v: Value| {
                if allowed_keys.contains(k) {
                    m.insert(k.to_string(), v);
                }
            };

            insert_if_allowed("coord", json!(coord_name(r.coord)));
            insert_if_allowed("x", json!(dir_name(r.sides[0])));
            insert_if_allowed("y", json!(y_dir));
            insert_if_allowed("z", json!(dir_name(r.sides[2])));

            match r.coord {
                PmlCoordKind::Auto | PmlCoordKind::Cartesian => {
                    if r.mode == PmlGrowMode::Outward || want_auto {
                        let (blo, bhi) = cartesian_piece_bounds(r, d_actual, dim2);
                        insert_if_allowed("bounds_lo", json!(blo));
                        insert_if_allowed("bounds_hi", json!(bhi));
                    }
                }
                PmlCoordKind::Cylindrical => {
                    let radial_on = matches!(r.role, PmlRole::RadialShell | PmlRole::CornerAnnulus)
                        || r.sides[0] != 0
                        || (!dim2 && r.sides[1] != 0);
                    let axial_side = if matches!(r.role, PmlRole::EndCap | PmlRole::CornerAnnulus) || r.sides[2] != 0 {
                        r.sides[2]
                    } else {
                        0
                    };
                    let z_in = if axial_side >= 0 { r.z_range[1] } else { r.z_range[0] };
                    insert_if_allowed("center", json!(r.center));
                    insert_if_allowed("axis", json!(r.axis));
                    insert_if_allowed("r_in", json!(r.r_in));
                    insert_if_allowed("r_thickness", json!(d_actual));
                    insert_if_allowed("thickness", json!(d_actual));
                    insert_if_allowed("radial_on", json!(radial_on));
                    insert_if_allowed("axial", json!(dir_name(axial_side)));
                    insert_if_allowed("z_in", json!(z_in));
                    insert_if_allowed("z_thickness", json!(d_actual));
                }
                PmlCoordKind::Spherical => {
                    insert_if_allowed("center", json!(r.center));
                    insert_if_allowed("r_in", json!(r.r_in));
                    insert_if_allowed("thickness", json!(d_actual));
                }
            }

            if use_infinite_element {
                insert_if_allowed("profile", json!(resolved_profile));
            } else {
                insert_if_allowed("strength", json!(strength_val));
                insert_if_allowed("order", json!(r.grading));
                insert_if_allowed("re", json!(1.0));
                insert_if_allowed("profile", json!(resolved_profile));
                if is_rational {
                    insert_if_allowed("curvature", json!(cal.rational_curvature()));
                } else {
                    insert_if_allowed("kappa_max", json!(cal.kappa_max));
                }
                if want_auto {
                    insert_if_allowed("auto_scale", json!(true));
                    insert_if_allowed("target_reflection", json!(r0));
                }
            }

            pieces.push((name, Value::Object(m)));
        }

        let spec = self.project.need_spec(physics)?;
        spec.bcs.retain(|b| {
            !(matches!(b.kind.as_str(), "pml" | "infinite_element") && pieces.iter().any(|(n, _)| *n == b.on))
        });
        for (name, params) in &pieces {
            spec.bcs.push(BcSpec { on: name.clone(), kind: bc_kind.into(), params: params.clone() });
        }
        Ok(json!({
            "kind": bc_kind,
            "profile": resolved_profile,
            "auto_scale": want_auto,
            "added": pieces.iter().map(|(n, _)| n.clone()).collect::<Vec<_>>()
        }))
    }

    /// Pre-solve and post-mesh absorbing-layer diagnostics: uncut element counts, minimum PML scaled Jacobian,
    /// layer count warnings, normalized penetration depth `sDist` bounds `[0.0, 1.0]`, and Christoffel
    /// backward-wave check (`has_backward_wave`, `min_projection`, `recommended_mpml_ratio`).
    pub fn pml_diagnostics(&mut self) -> Result<Value, Error> {
        let ev = femcore::meshing::geomdrive::evaluate(&self.project.geometry).map_err(Error::Invalid)?;
        let labels = ev.label_map().map_err(|e| Error::invalid(e.to_string()))?;
        let dim2 = self.project.geometry.dim == 2;

        if self.model().is_none() && !self.project.geometry.features.is_empty() {
            let _ = self.mesh_now();
        }

        let mut element_counts: BTreeMap<String, usize> = BTreeMap::new();
        let mut min_pml_scaled_jacobian: Option<f64> = None;
        let mut pml_warnings: Vec<String> = Vec::new();

        if let Some(m) = self.model() {
            if let Some(rep) = m.report() {
                element_counts = rep.element_counts.clone();
                min_pml_scaled_jacobian = rep.min_pml_scaled_jacobian;
                pml_warnings = rep.pml_warnings.clone();
            }
            if element_counts.is_empty() {
                let counts = match m.mesh().as_ref() {
                    Mesh::D2(cm) => cm.counts(),
                    Mesh::D3(cm) => cm.counts(),
                };
                for (ct, cnt) in counts {
                    if cnt > 0 {
                        let key = match ct {
                            CellType::Tri => "tri",
                            CellType::Quad => "quad",
                            CellType::Tet => "tet",
                            CellType::Prism => "prism",
                            CellType::Hex => "hex",
                        };
                        element_counts.insert(key.into(), cnt);
                    }
                }
            }
        }
        if pml_warnings.is_empty() {
            for r in ev.pml_regions() {
                let n = (r.layers.round() as usize).max(1);
                if r.layers > 0.0 && n < 5 {
                    pml_warnings.push(format!(
                        "absorbing layer uses {n} (< 5) layer(s); at least 5-6 layers are recommended to suppress discretization reflection"
                    ));
                    break;
                }
            }
        }

        // Resolve elastic materials (if `sms` is loaded) for Christoffel backward-wave stability diagnostics.
        let lib = self.library().ok();
        let sms_spec = self.project.spec("sms").cloned();

        let find_elastic = |r: &PmlRegion| -> Option<(M6, f64)> {
            let spec = sms_spec.as_ref()?;
            let try_dom = |reg_idx: u32| -> Option<(M6, f64)> {
                let d_name = &labels.domains.get(reg_idx as usize)?.name;
                let (_, assign) = spec.materials.iter().find(|(region, _)| {
                    *region == d_name
                        || region
                            .strip_suffix('*')
                            .is_some_and(|base| d_name == base || d_name.starts_with(&format!("{base}.")))
                })?;
                match assign {
                    MaterialAssign::Named(mat_name) => {
                        let ms = lib.as_ref()?.get(mat_name)?;
                        let rho = ms.density?;
                        let el = ms.elastic.as_ref()?;
                        Some((rotate_m6_global(&el.c, [0.0, 0.0, 0.0]), rho))
                    }
                    MaterialAssign::Oriented { material, euler_deg } => {
                        let ms = lib.as_ref()?.get(material)?;
                        let rho = ms.density?;
                        let el = ms.elastic.as_ref()?;
                        Some((rotate_m6_global(&el.c, *euler_deg), rho))
                    }
                    MaterialAssign::Props(map) => {
                        let rho = *map.get("rho")?;
                        let e = *map.get("E")?;
                        let nu = *map.get("nu")?;
                        Some((isotropic_stiffness(e, nu), rho))
                    }
                    MaterialAssign::PropsTensor(_) => None,
                }
            };
            try_dom(r.region).or_else(|| r.parent.and_then(try_dom))
        };

        let mut global_has_backward = false;
        let mut global_min_proj = 1.0_f64;
        let mut global_mpml_ratio = 0.0_f64;
        let mut global_s_min = f64::INFINITY;
        let mut global_s_max = f64::NEG_INFINITY;
        let mut any_pml_cells_meshed = false;
        let mut domain_reports = Vec::with_capacity(ev.pml_regions().len());

        for r in ev.pml_regions() {
            let dom_id = labels.domains[r.region as usize].id;
            let name = labels.domains[r.region as usize].name.clone();
            let cad_bb = ev.regions()[r.region as usize].bbox;
            let dom_s_bounds = self.model().and_then(|m| match m.mesh().as_ref() {
                Mesh::D2(cm) => cell_mesh_domain_s_dist_bounds(cm, dom_id, |mesh_bb| {
                    pml_spec_for_region(r, (cad_bb.lo, cad_bb.hi), mesh_bb, dim2)
                }),
                Mesh::D3(cm) => cell_mesh_domain_s_dist_bounds(cm, dom_id, |mesh_bb| {
                    pml_spec_for_region(r, (cad_bb.lo, cad_bb.hi), mesh_bb, dim2)
                }),
            });
            if let Some([s0, s1]) = dom_s_bounds {
                global_s_min = global_s_min.min(s0);
                global_s_max = global_s_max.max(s1);
                any_pml_cells_meshed = true;
            }
            let dom_s_json = match dom_s_bounds {
                Some([s0, s1]) => json!([s0, s1]),
                None => json!(null),
            };

            let mut dom_backward = false;
            let mut dom_min_proj = 1.0_f64;
            let mut dom_mpml = 0.0_f64;
            if let Some((c, rho)) = find_elastic(r) {
                for n in piece_outward_normals(r, dim2) {
                    let chk = backward_wave_mpml_ratio(&c, rho, n);
                    dom_backward |= chk.has_backward_wave;
                    dom_min_proj = dom_min_proj.min(chk.min_projection);
                    dom_mpml = dom_mpml.max(chk.recommended_mpml_ratio);
                }
            }
            global_has_backward |= dom_backward;
            global_min_proj = global_min_proj.min(dom_min_proj);
            global_mpml_ratio = global_mpml_ratio.max(dom_mpml);

            domain_reports.push(json!({
                "name": name,
                "coord": coord_name(r.coord),
                "mode": mode_name(r.mode),
                "thickness": r.thickness,
                "layers": r.layers,
                "layer_grading": r.layer_grading,
                "s_dist_bounds": dom_s_json,
                "has_backward_wave": dom_backward,
                "min_projection": dom_min_proj,
                "recommended_mpml_ratio": dom_mpml,
            }));
        }

        let s_dist_bounds = if any_pml_cells_meshed { json!([global_s_min, global_s_max]) } else { json!(null) };

        Ok(json!({
            "element_counts": element_counts,
            "min_pml_scaled_jacobian": min_pml_scaled_jacobian,
            "pml_warnings": pml_warnings,
            "s_dist_bounds": s_dist_bounds,
            "sDist_bounds": s_dist_bounds,
            "has_backward_wave": global_has_backward,
            "min_projection": global_min_proj,
            "recommended_mpml_ratio": global_mpml_ratio,
            "domains": domain_reports,
        }))
    }

    /// The physics solved when none is named: the active one and, before it, those of the project that export what it imports (a heat
    /// result feeding thermal expansion).
    pub fn default_targets(&self) -> Vec<String> {
        let Some(active) =
            self.project.active.clone().or_else(|| self.project.physics.first().map(|s| s.physics.clone()))
        else {
            return vec![];
        };
        let mut out = vec![active.clone()];
        if let Some(p) = self.registry.get(&active) {
            let imps = self
                .project
                .spec(&active)
                .map_or_else(|| p.imports(), |sp| p.study_imports(&sp.study.kind));
            for imp in imps {
                for s in &self.project.physics {
                    if s.physics != active
                        && !out.contains(&s.physics)
                        && self
                            .registry
                            .get(&s.physics)
                            .is_some_and(|q| q.study_exports(&s.study.kind).iter().any(|e| e.role == imp.role))
                    {
                        out.push(s.physics.clone());
                    }
                }
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::meshing::MeshedModel;
    use femcore::mesh::cells::CellMesh;
    use std::sync::Arc;

    #[test]
    fn pml_diagnostics_evaluates_actual_mesh_s_dist_bounds_and_handles_unmeshed_pml() {
        let mut e = Engine::new();
        e.call("project_new", &json!({ "title": "pml_s_dist", "dim": 2, "h": 0.5 })).unwrap();
        e.call("add_rect", &json!({ "name": "core", "min": [0.0, 0.0], "max": [1.0, 1.0] })).unwrap();
        e.call("add_overlay", &json!({ "name": "regions", "regions": [{ "name": "diel", "input": "core" }] })).unwrap();

        // 1. Without any PML regions, s_dist_bounds is null.
        let d0 = e.pml_diagnostics().unwrap();
        assert_eq!(d0["s_dist_bounds"], json!(null));

        // 2. Full structured outward PML on +X (window x in [0, 1], PML x in [1.0, 1.5]).
        e.call("add_absorbing_layer", &json!({ "name": "pml", "sides": ["XMax"], "thickness": 0.5, "layers": 5.0 }))
            .unwrap();
        let d_full = e.pml_diagnostics().unwrap();
        assert_eq!(d_full["s_dist_bounds"], json!([0.0, 1.0]), "{d_full}");
        assert_eq!(d_full["domains"][0]["s_dist_bounds"], json!([0.0, 1.0]), "{d_full}");

        // 3. Inject a mesh whose PML quad only spans the inner half [1.0, 1.25] -> s_dist in [0.0, 0.5].
        let ev = Arc::new(femcore::meshing::geomdrive::evaluate(&e.project.geometry).unwrap());
        let labels = ev.label_map().unwrap();
        let phys_id = labels.domains.iter().find(|d| d.name == "diel").unwrap().id;
        let pml_id = labels.domains[ev.pml_regions()[0].region as usize].id;

        let mut half_cm = CellMesh::<2>::new();
        half_cm.points = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [1.25, 0.0], [1.25, 1.0]];
        half_cm.push_cell(CellType::Quad, &[0, 1, 2, 3], phys_id);
        half_cm.push_cell(CellType::Quad, &[1, 4, 5, 2], pml_id);
        let half_model = MeshedModel::from_exchange(Mesh::D2(half_cm), ev.clone(), labels.clone(), false).unwrap();
        e.model = Some((e.mesh_key(), Arc::new(half_model)));

        let d_half = e.pml_diagnostics().unwrap();
        let bounds = d_half["s_dist_bounds"].as_array().unwrap();
        assert!((bounds[0].as_f64().unwrap() - 0.0).abs() < 1e-12, "{d_half}");
        assert!((bounds[1].as_f64().unwrap() - 0.5).abs() < 1e-12, "{d_half}");

        // 4. Inject a mesh with zero PML cells -> graceful null fallback.
        let mut unmeshed_cm = CellMesh::<2>::new();
        unmeshed_cm.points = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        unmeshed_cm.push_cell(CellType::Quad, &[0, 1, 2, 3], phys_id);
        let unmeshed_model = MeshedModel::from_exchange(Mesh::D2(unmeshed_cm), ev, labels, false).unwrap();
        e.model = Some((e.mesh_key(), Arc::new(unmeshed_model)));

        let d_none = e.pml_diagnostics().unwrap();
        assert_eq!(d_none["s_dist_bounds"], json!(null), "{d_none}");
        assert_eq!(d_none["sDist_bounds"], json!(null), "{d_none}");
        assert_eq!(d_none["domains"][0]["s_dist_bounds"], json!(null), "{d_none}");
    }
}
