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
use femcore::pml::{auto_scale_params, rational_moment_integral};
use geom::labels::LabelMap;
use geom::model::{PmlCoordKind, PmlGrowMode, PmlRole};
use geom::sim::PmlRegion;
use nyx_physics::{
    BcSpec, Ctx, DiagnosticSeverity, DiagnosticWarning, Error, LabelResolver, MaterialAssign, Mesh, Physics,
    ProblemSpec,
};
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

fn is_absorbing_eigen_study(study_kind: &str) -> bool {
    !matches!(
        study_kind,
        "driven"
            | "nonlinear_driven"
            | "dgtd"
            | "fdtd"
            | "static"
            | "electrostatic"
            | "heat_stationary"
            | "magnetostatic"
    )
}

fn resolved_absorbing_profile(profile: Option<&str>, use_infinite_element: bool, is_eigen: bool) -> String {
    match profile.map(str::trim).filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("auto")) {
        Some(pr) => pr.to_ascii_lowercase(),
        None if use_infinite_element || !is_eigen => "rational".to_string(),
        None => "kappa_polynomial".to_string(),
    }
}

fn region_wavelength(
    r: &PmlRegion,
    labels: &geom::labels::LabelMap,
    expanded_wavelengths: &BTreeMap<String, f64>,
) -> Option<f64> {
    if let Some(dom) = labels.domains.get(r.region as usize) {
        if let Some(&w) = expanded_wavelengths.get(&dom.name) {
            if w.is_finite() && w > 0.0 {
                return Some(w);
            }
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
}

fn cylindrical_piece_fields(r: &PmlRegion, d_actual: f64, dim2: bool) -> [(&'static str, Value); 9] {
    let radial_on = matches!(r.role, PmlRole::RadialShell | PmlRole::CornerAnnulus)
        || r.sides[0] != 0
        || (!dim2 && r.sides[1] != 0);
    let axial_side =
        if matches!(r.role, PmlRole::EndCap | PmlRole::CornerAnnulus) || r.sides[2] != 0 { r.sides[2] } else { 0 };
    let z_in = if axial_side >= 0 { r.z_range[1] } else { r.z_range[0] };
    [
        ("center", json!(r.center)),
        ("axis", json!(r.axis)),
        ("r_in", json!(r.r_in)),
        ("r_thickness", json!(d_actual)),
        ("thickness", json!(d_actual)),
        ("radial_on", json!(radial_on)),
        ("axial", json!(dir_name(axial_side))),
        ("z_in", json!(z_in)),
        ("z_thickness", json!(d_actual)),
    ]
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum SyncPmlMode {
    FillOmitted,
    SyncAll,
}

fn sync_piece_params_from_region(
    map: &mut Map<String, Value>,
    allowed_keys: &BTreeSet<String>,
    r: &PmlRegion,
    d_actual: f64,
    dim2: bool,
    mode: SyncPmlMode,
) {
    let y_dir = if dim2 { "off" } else { dir_name(r.sides[1]) };
    let is_missing = |m: &Map<String, Value>, k: &str| m.get(k).is_none_or(Value::is_null);

    if matches!(mode, SyncPmlMode::FillOmitted) && is_missing(map, "coord") && allowed_keys.contains("coord") {
        map.insert("coord".into(), json!(coord_name(r.coord)));
    }

    match r.coord {
        PmlCoordKind::Auto | PmlCoordKind::Cartesian => {
            if allowed_keys.contains("bounds_lo") && allowed_keys.contains("bounds_hi") {
                let (blo, bhi) = cartesian_piece_bounds(r, d_actual, dim2);
                match mode {
                    SyncPmlMode::FillOmitted => {
                        if is_missing(map, "bounds_lo") {
                            map.insert("bounds_lo".into(), json!(blo));
                        }
                        if is_missing(map, "bounds_hi") {
                            map.insert("bounds_hi".into(), json!(bhi));
                        }
                        if is_missing(map, "x") && is_missing(map, "y") && is_missing(map, "z") {
                            if allowed_keys.contains("x") {
                                map.insert("x".into(), json!(dir_name(r.sides[0])));
                            }
                            if allowed_keys.contains("y") {
                                map.insert("y".into(), json!(y_dir));
                            }
                            if allowed_keys.contains("z") {
                                map.insert("z".into(), json!(dir_name(r.sides[2])));
                            }
                        }
                    }
                    SyncPmlMode::SyncAll => {
                        if map.contains_key("bounds_lo")
                            || map.contains_key("bounds_hi")
                            || r.mode == PmlGrowMode::Outward
                        {
                            map.insert("bounds_lo".into(), json!(blo));
                            map.insert("bounds_hi".into(), json!(bhi));
                        }
                        for (k, v) in [("x", dir_name(r.sides[0])), ("y", y_dir), ("z", dir_name(r.sides[2]))] {
                            if allowed_keys.contains(k) && map.contains_key(k) {
                                map.insert(k.into(), json!(v));
                            }
                        }
                    }
                }
            }
        }
        PmlCoordKind::Cylindrical => {
            for (k, val) in cylindrical_piece_fields(r, d_actual, dim2) {
                if !allowed_keys.contains(k) {
                    continue;
                }
                let should_write = match mode {
                    SyncPmlMode::FillOmitted => is_missing(map, k),
                    SyncPmlMode::SyncAll => map.contains_key(k),
                };
                if should_write {
                    map.insert(k.into(), val);
                }
            }
        }
        PmlCoordKind::Spherical => {
            for (k, val) in [("center", json!(r.center)), ("r_in", json!(r.r_in)), ("thickness", json!(d_actual))] {
                if !allowed_keys.contains(k) {
                    continue;
                }
                let should_write = match mode {
                    SyncPmlMode::FillOmitted => is_missing(map, k),
                    SyncPmlMode::SyncAll => map.contains_key(k),
                };
                if should_write {
                    map.insert(k.into(), val);
                }
            }
        }
    }
}

fn glob_match(pattern: &str, text: &str) -> bool {
    let p: Vec<char> = pattern.chars().collect();
    let t: Vec<char> = text.chars().collect();
    let (mut pi, mut ti) = (0usize, 0usize);
    let (mut star_p, mut star_t) = (None::<usize>, 0usize);
    while ti < t.len() {
        if pi < p.len() && p[pi] == t[ti] {
            pi += 1;
            ti += 1;
        } else if pi < p.len() && p[pi] == '*' {
            star_p = Some(pi);
            star_t = ti;
            pi += 1;
        } else if let Some(sp) = star_p {
            pi = sp + 1;
            star_t += 1;
            ti = star_t;
        } else {
            return false;
        }
    }
    while pi < p.len() && p[pi] == '*' {
        pi += 1;
    }
    pi == p.len()
}

pub(crate) fn matching_pml_regions<'a>(
    ev: &'a geom::eval::Evaluated,
    labels: &geom::labels::LabelMap,
    on: &str,
) -> Vec<&'a PmlRegion> {
    let on_trim = on.trim();
    let exact: Vec<&'a PmlRegion> = ev
        .pml_regions()
        .iter()
        .filter(|r| labels.domains.get(r.region as usize).is_some_and(|d| d.name == on_trim))
        .collect();
    if !exact.is_empty() {
        return exact;
    }
    if let Ok(dom_ids) = crate::meshing::resolve_domains(labels, on_trim) {
        return ev
            .pml_regions()
            .iter()
            .filter(|r| labels.domains.get(r.region as usize).is_some_and(|d| dom_ids.contains(&d.id)))
            .collect();
    }
    if on_trim.contains('*') {
        let mut matched_ids = BTreeSet::new();
        for item in on_trim.split(',').map(str::trim).filter(|s| !s.is_empty()) {
            if item.contains('*') {
                for d in &labels.domains {
                    if glob_match(item, &d.name) {
                        matched_ids.insert(d.id);
                    }
                }
            } else if let Ok(ids) = crate::meshing::resolve_domains(labels, item) {
                matched_ids.extend(ids);
            }
        }
        return ev
            .pml_regions()
            .iter()
            .filter(|r| labels.domains.get(r.region as usize).is_some_and(|d| matched_ids.contains(&d.id)))
            .collect();
    }
    Vec::new()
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

type GroupKey = (u8, [i8; 3], u8);

fn pml_group_key(r: &PmlRegion) -> GroupKey {
    let c_code = match r.coord {
        PmlCoordKind::Auto | PmlCoordKind::Cartesian => 0,
        PmlCoordKind::Cylindrical => 1,
        PmlCoordKind::Spherical => 2,
    };
    (c_code, r.sides, r.role as u8)
}

struct PmlLambdaTable {
    by_group: BTreeMap<GroupKey, (f64, f64)>,
    all_min: f64,
    all_max: f64,
}

impl PmlLambdaTable {
    fn build(
        p: &dyn nyx_physics::Physics,
        spec: Option<&nyx_physics::ProblemSpec>,
        lib: Option<&std::sync::Arc<femcore::material::Library>>,
        ev: &geom::eval::Evaluated,
        labels: &geom::labels::LabelMap,
    ) -> Self {
        let domain_names: Vec<&str> = labels.domains.iter().map(|d| d.name.as_str()).collect();
        let expanded_wavelengths: BTreeMap<String, f64> =
            spec.map(|s| p.sizing(s, lib).expand_wildcards(&domain_names).wavelengths).unwrap_or_default();

        let mut by_group: BTreeMap<GroupKey, (f64, f64)> = BTreeMap::new();
        for r in ev.pml_regions() {
            let entry = by_group.entry(pml_group_key(r)).or_insert((f64::INFINITY, 0.0));
            if let Some(w) = region_wavelength(r, labels, &expanded_wavelengths) {
                entry.0 = entry.0.min(w);
                entry.1 = entry.1.max(w);
            }
        }
        let all_min =
            expanded_wavelengths.values().copied().filter(|&w| w.is_finite() && w > 0.0).fold(f64::INFINITY, f64::min);
        let all_max =
            expanded_wavelengths.values().copied().filter(|&w| w.is_finite() && w > 0.0).fold(0.0_f64, f64::max);
        Self { by_group, all_min, all_max }
    }

    fn real_bounds_for(&self, r: &PmlRegion) -> Option<(f64, f64)> {
        let (mut lmin, mut lmax) = self.by_group.get(&pml_group_key(r)).copied().unwrap_or((f64::INFINITY, 0.0));
        if !lmin.is_finite() || lmax <= 0.0 {
            if self.all_min.is_finite() && self.all_max > 0.0 {
                lmin = self.all_min;
                lmax = self.all_max;
            } else {
                return None;
            }
        }
        Some((lmin, lmax))
    }

    fn bounds_for(&self, r: &PmlRegion) -> (f64, f64) {
        self.real_bounds_for(r).unwrap_or_else(|| {
            let fallback = 2.0 * r.thickness.abs().max(1e-6);
            (fallback, fallback)
        })
    }
}

fn pml_piece_d_actual(
    r: &PmlRegion,
    lambdas: &PmlLambdaTable,
    r0: f64,
    is_eigen: bool,
    is_rational: bool,
) -> (f64, f64, f64, f64) {
    let (lmin, lmax) = lambdas.bounds_for(r);
    let d_opt = (r.thickness > 0.0 && r.thickness.is_finite()).then_some(r.thickness);
    let cal = auto_scale_params(lmin, lmax, d_opt, r.grading, r0, is_eigen, is_rational);
    let d_actual = d_opt.unwrap_or(cal.d_auto);
    (d_actual, cal.psi_max, cal.kappa_max, cal.rational_curvature())
}

fn bc_allowed_keys(p: &dyn nyx_physics::Physics, kind: &str) -> Option<BTreeSet<String>> {
    p.bc_kinds().into_iter().find(|k| k.kind == kind).map(|d| d.params.into_iter().map(|pd| pd.name).collect())
}

fn same_pml_geometry(a: &PmlRegion, b: &PmlRegion) -> bool {
    let close = |x: f64, y: f64| (x - y).abs() <= 1e-12;
    let close3 = |u: [f64; 3], v: [f64; 3]| (0..3).all(|i| close(u[i], v[i]));
    a.coord == b.coord
        && a.sides == b.sides
        && a.role == b.role
        && close3(a.window.lo, b.window.lo)
        && close3(a.window.hi, b.window.hi)
        && close(a.thickness, b.thickness)
        && close3(a.center, b.center)
        && close3(a.axis, b.axis)
        && close(a.r_in, b.r_in)
        && close(a.z_range[0], b.z_range[0])
        && close(a.z_range[1], b.z_range[1])
}

fn has_active_overlay(geometry: &geom::model::FeatureList) -> bool {
    geometry.features.iter().any(|f| !f.suppressed && matches!(f.op, geom::model::Op::Overlay { .. }))
}

fn has_any_pml_op(geometry: &geom::model::FeatureList) -> bool {
    geometry.features.iter().any(|f| !f.suppressed && matches!(f.op, geom::model::Op::Pml { .. }))
}

fn aabb_distance(a: geom::math::Aabb, b: geom::math::Aabb, axes: &[usize]) -> f64 {
    let mut sep_sq = 0.0_f64;
    for &ax in axes {
        if b.hi[ax] < a.lo[ax] {
            let d = a.lo[ax] - b.hi[ax];
            sep_sq += d * d;
        } else if a.hi[ax] < b.lo[ax] {
            let d = b.lo[ax] - a.hi[ax];
            sep_sq += d * d;
        }
    }
    sep_sq.sqrt()
}

fn ems_study_wavelength(p: &dyn Physics, spec: &ProblemSpec) -> Option<f64> {
    spec.study
        .params
        .get("wavelength")
        .and_then(Value::as_f64)
        .filter(|&w| w > 0.0 && w.is_finite())
        .or_else(|| crate::materials::study_wavelength(p, spec))
}

fn resolve_piece_thickness(
    r: &PmlRegion,
    bc_params: Option<&Map<String, Value>>,
    cad_bb: geom::math::Aabb,
    dim2: bool,
    d_auto: Option<f64>,
) -> Option<f64> {
    if r.thickness > 0.0 && r.thickness.is_finite() {
        return Some(r.thickness);
    }
    if let Some(m) = bc_params {
        match r.coord {
            PmlCoordKind::Auto | PmlCoordKind::Cartesian => {
                if let (Some(lo), Some(hi)) =
                    (m.get("bounds_lo").and_then(Value::as_array), m.get("bounds_hi").and_then(Value::as_array))
                {
                    if lo.len() == 3 && hi.len() == 3 {
                        let mut d = f64::INFINITY;
                        for a in 0..3 {
                            if dim2 && a == 1 {
                                continue;
                            }
                            if r.sides[a] != 0 {
                                if let (Some(lv), Some(hv)) = (lo[a].as_f64(), hi[a].as_f64()) {
                                    let span = (hv - lv).abs();
                                    if span > 0.0 && span.is_finite() {
                                        d = d.min(span);
                                    }
                                }
                            }
                        }
                        if d.is_finite() {
                            return Some(d);
                        }
                    }
                }
            }
            PmlCoordKind::Cylindrical => {
                let mut d = f64::INFINITY;
                for k in ["r_thickness", "z_thickness", "thickness"] {
                    if let Some(v) = m.get(k).and_then(Value::as_f64).filter(|v| *v > 0.0 && v.is_finite()) {
                        d = d.min(v);
                    }
                }
                if d.is_finite() {
                    return Some(d);
                }
            }
            PmlCoordKind::Spherical => {
                if let Some(v) = m.get("thickness").and_then(Value::as_f64).filter(|v| *v > 0.0 && v.is_finite()) {
                    return Some(v);
                }
            }
        }
    }
    if matches!(r.coord, PmlCoordKind::Auto | PmlCoordKind::Cartesian) && !cad_bb.is_empty() {
        let mut d = f64::INFINITY;
        for a in 0..3 {
            if dim2 && a == 1 {
                continue;
            }
            if r.sides[a] != 0 {
                let span = (cad_bb.hi[a] - cad_bb.lo[a]).abs();
                if span > 0.0 && span.is_finite() {
                    d = d.min(span);
                }
            }
        }
        if d.is_finite() {
            return Some(d);
        }
    }
    d_auto.filter(|v| *v > 0.0 && v.is_finite())
}

struct LabelsOnly<'a>(&'a geom::labels::LabelMap);

impl LabelResolver for LabelsOnly<'_> {
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
        if let Ok(ids) = crate::meshing::resolve_domains(self.0, region) {
            return Ok(ids);
        }
        if region.contains('*') {
            let mut ids = Vec::new();
            for item in region.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                if item.contains('*') {
                    for d in &self.0.domains {
                        if glob_match(item, &d.name) {
                            ids.push(d.id);
                        }
                    }
                } else if let Ok(sub) = crate::meshing::resolve_domains(self.0, item) {
                    ids.extend(sub);
                }
            }
            ids.sort_unstable();
            ids.dedup();
            if !ids.is_empty() {
                return Ok(ids);
            }
        }
        crate::meshing::resolve_domains(self.0, region)
    }

    fn boundaries(&self, s: &str) -> Result<Vec<i32>, Error> {
        Ok(self.0.boundary(s))
    }
}

/// Expands wildcard or multi-region absorbing conditions (`pml` / `infinite_element`) in `spec.bcs`
/// (e.g. `on = "air.pml_*"` or `on = "air*"`) into one per-piece [`BcSpec`] per matched `PmlRegion`,
/// populating omitted per-piece `bounds_lo`, `bounds_hi`, stretching directions (`x`, `y`, `z`), and
/// cylindrical/spherical geometry fields (`PCBC-2`).
pub(crate) fn resolve_wildcard_pml_bcs(
    p: &dyn Physics,
    geometry: &geom::model::FeatureList,
    lib: Option<&std::sync::Arc<femcore::material::Library>>,
    ev_opt: Option<&geom::eval::Evaluated>,
    spec: &mut ProblemSpec,
) -> Result<Vec<DiagnosticWarning>, Error> {
    if !spec.bcs.iter().any(|b| matches!(b.kind.as_str(), "pml" | "infinite_element")) {
        return Ok(Vec::new());
    }
    let owned_ev: geom::eval::Evaluated;
    let ev = match ev_opt {
        Some(e) => e,
        None => {
            if !has_active_overlay(geometry) && !has_any_pml_op(geometry) {
                return Ok(Vec::new());
            }
            owned_ev = femcore::meshing::geomdrive::evaluate(geometry).map_err(Error::Invalid)?;
            &owned_ev
        }
    };
    if ev.pml_regions().is_empty() {
        return Ok(Vec::new());
    }
    let labels = ev.label_map().map_err(|e| Error::invalid(e.to_string()))?;
    let lambdas = PmlLambdaTable::build(p, Some(spec), lib, ev, &labels);
    let study_kind = spec.study.kind.clone();
    let is_eigen = is_absorbing_eigen_study(&study_kind);
    let dim2 = geometry.dim == 2;

    let mut warnings = Vec::new();
    let mut new_bcs = Vec::with_capacity(spec.bcs.len());
    for mut bc in std::mem::take(&mut spec.bcs) {
        if !matches!(bc.kind.as_str(), "pml" | "infinite_element") {
            new_bcs.push(bc);
            continue;
        }
        let Some(allowed_keys) = bc_allowed_keys(p, &bc.kind) else {
            new_bcs.push(bc);
            continue;
        };
        let matched = matching_pml_regions(ev, &labels, &bc.on);
        if matched.is_empty() {
            if bc.on.contains('*') {
                warnings.push(DiagnosticWarning {
                    code: "pml_wildcard_unmatched".into(),
                    severity: DiagnosticSeverity::Warning,
                    message: format!(
                        "absorbing condition '{}' on '{}' for '{}' matched 0 PML regions",
                        bc.kind, bc.on, spec.physics
                    ),
                });
            }
            new_bcs.push(bc);
            continue;
        }

        let is_ie = bc.kind == "infinite_element";
        let had_wildcard = bc.on.contains('*');
        let fill_for_region = |params: &mut Value, r: &PmlRegion, reset_all_off_dirs: bool| {
            if params.is_null() {
                *params = Value::Object(Map::new());
            }
            let Some(map) = params.as_object_mut() else {
                return;
            };
            if reset_all_off_dirs
                && ["x", "y", "z"].iter().all(|k| map.get(*k).is_none_or(|v| v.is_null() || v.as_str() == Some("off")))
            {
                map.remove("x");
                map.remove("y");
                map.remove("z");
            }
            let profile = map.get("profile").and_then(Value::as_str);
            let resolved_profile = resolved_absorbing_profile(profile, is_ie, is_eigen);
            let r0 = map.get("target_reflection").and_then(Value::as_f64).unwrap_or(1e-6).clamp(1e-15, 0.5);
            let (d_actual, _, _, _) = pml_piece_d_actual(r, &lambdas, r0, is_eigen, resolved_profile == "rational");
            sync_piece_params_from_region(map, &allowed_keys, r, d_actual, dim2, SyncPmlMode::FillOmitted);
        };

        if matched.len() == 1 {
            let r = matched[0];
            let piece_name = labels.domains[r.region as usize].name.clone();
            if bc.on.trim() != piece_name && had_wildcard {
                bc.on = piece_name;
            }
            fill_for_region(&mut bc.params, r, had_wildcard);
            new_bcs.push(bc);
            continue;
        }

        let mut piece_names = Vec::with_capacity(matched.len());
        let matched_dom_ids: BTreeSet<i32> = matched.iter().map(|r| labels.domains[r.region as usize].id).collect();
        if !bc.on.contains('*') {
            if let Ok(all_ids) = crate::meshing::resolve_domains(&labels, &bc.on) {
                for dom_id in all_ids {
                    if !matched_dom_ids.contains(&dom_id) {
                        if let Some(d) = labels.domains.iter().find(|dl| dl.id == dom_id) {
                            new_bcs.push(BcSpec {
                                on: d.name.clone(),
                                kind: bc.kind.clone(),
                                params: bc.params.clone(),
                            });
                        }
                    }
                }
            }
        }
        for &r in &matched {
            let piece_name = labels.domains[r.region as usize].name.clone();
            piece_names.push(piece_name.clone());
            let mut piece_params = bc.params.clone();
            fill_for_region(&mut piece_params, r, true);
            new_bcs.push(BcSpec { on: piece_name, kind: bc.kind.clone(), params: piece_params });
        }
        warnings.push(DiagnosticWarning {
            code: "pml_wildcard_expanded".into(),
            severity: DiagnosticSeverity::Info,
            message: format!(
                "expanded '{}' condition on '{}' for '{}' into {} per-piece PML conditions ({})",
                bc.kind,
                bc.on,
                spec.physics,
                piece_names.len(),
                piece_names.join(", ")
            ),
        });
    }
    spec.bcs = new_bcs;
    Ok(warnings)
}

pub(crate) fn is_active_wave_pml_physics(physics: &str, study_kind: &str) -> bool {
    matches!(physics, "ems" | "sms")
        && !matches!(
            study_kind,
            "static" | "electrostatic" | "heat_stationary" | "magnetostatic" | "fdtd" | "bloch_bands"
        )
}

/// Filters `ev.pml_regions()` to regions permitted by `active_domains`.
pub(crate) fn active_pml_regions<'a>(
    ev: &'a geom::eval::Evaluated,
    labels: &LabelMap,
    active_domains: Option<&[String]>,
) -> Result<Vec<&'a PmlRegion>, Error> {
    let active_ids = crate::meshing::resolve_active_domain_ids(labels, active_domains)?;
    Ok(ev
        .pml_regions()
        .iter()
        .filter(|r| {
            active_ids
                .as_ref()
                .is_none_or(|ids| labels.domains.get(r.region as usize).is_some_and(|d| ids.contains(&d.id)))
        })
        .collect())
}

#[cfg(test)]
pub(crate) fn audit_orphan_pml_regions(
    ev: &geom::eval::Evaluated,
    spec: &ProblemSpec,
    physics: &str,
) -> Vec<DiagnosticWarning> {
    audit_orphan_pml_regions_for_mesh(ev, spec, physics, None)
}

/// Emits warning or error diagnostics whenever active `ev.pml_regions()` is non-empty (restricting to regions
/// selected by `active_domains`) and elevates zero-BC wave-physics cases (`ems`/`sms` excluding static/fdtd/bloch_bands)
/// to `Error` unless `spec.allow_orphan_pml` is explicitly set (`PCBC-2`).
pub(crate) fn audit_orphan_pml_regions_for_mesh(
    ev: &geom::eval::Evaluated,
    spec: &ProblemSpec,
    physics: &str,
    active_domains: Option<&[String]>,
) -> Vec<DiagnosticWarning> {
    if ev.pml_regions().is_empty() {
        return Vec::new();
    }
    if physics == "ems" && matches!(spec.study.kind.as_str(), "fdtd" | "bloch_bands") {
        return Vec::new();
    }
    let Ok(labels) = ev.label_map() else {
        return Vec::new();
    };
    let Ok(filtered_pmls) = active_pml_regions(ev, &labels, active_domains) else {
        return Vec::new();
    };
    if filtered_pmls.is_empty() {
        return Vec::new();
    }
    let absorbing_bcs: Vec<&BcSpec> =
        spec.bcs.iter().filter(|b| matches!(b.kind.as_str(), "pml" | "infinite_element")).collect();

    let mut covered: BTreeSet<u32> = BTreeSet::new();
    for bc in &absorbing_bcs {
        for r in matching_pml_regions(ev, &labels, &bc.on) {
            covered.insert(r.region);
        }
    }

    let any_active_covered = filtered_pmls.iter().any(|r| covered.contains(&r.region));
    let uncovered: Vec<String> = filtered_pmls
        .iter()
        .filter(|r| !covered.contains(&r.region))
        .filter_map(|r| labels.domains.get(r.region as usize).map(|d| d.name.clone()))
        .collect();
    if uncovered.is_empty() {
        return Vec::new();
    }

    let preview = if uncovered.len() <= 6 {
        uncovered.join(", ")
    } else {
        format!("{}, (+{} more)", uncovered[..6].join(", "), uncovered.len() - 6)
    };
    let no_active_bc = absorbing_bcs.is_empty() || !any_active_covered;
    let is_fatal_wave = no_active_bc && !spec.allow_orphan_pml && is_active_wave_pml_physics(physics, &spec.study.kind);
    let severity = if is_fatal_wave { DiagnosticSeverity::Error } else { DiagnosticSeverity::Warning };
    let (code, msg) = if no_active_bc {
        (
            "orphan_pml_regions",
            format!(
                "geometry defines {} absorbing layer region(s) ({preview}) for '{}' ({}), but no 'pml' or 'infinite_element' condition is attached; outer boundaries will reflect as PEC/rigid unless you call add_pml_conditions(physics=\"{}\", auto_scale=True)",
                uncovered.len(),
                physics,
                spec.study.kind,
                physics
            ),
        )
    } else {
        (
            "partial_pml_coverage",
            format!(
                "{} absorbing layer region(s) ({preview}) for '{}' ({}) have no matching 'pml' or 'infinite_element' condition; call add_pml_conditions(physics=\"{}\", auto_scale=True) or add conditions for the missing regions",
                uncovered.len(),
                physics,
                spec.study.kind,
                physics
            ),
        )
    };
    vec![DiagnosticWarning { code: code.into(), severity, message: msg }]
}

/// Outcome of expanding absorbing boundary conditions onto a [`ProblemSpec`].
pub(crate) struct AppliedPmlConditions {
    pub bc_kind: String,
    pub profile: String,
    pub auto_scale: bool,
    pub added: Vec<String>,
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn apply_absorbing_conditions_to_spec(
    p: &dyn Physics,
    dim2: bool,
    ev: &geom::eval::Evaluated,
    labels: &LabelMap,
    lib: Option<&std::sync::Arc<femcore::material::Library>>,
    spec: &mut ProblemSpec,
    active_domains: Option<&[String]>,
    strength: Option<f64>,
    profile: Option<&str>,
    auto_scale: Option<bool>,
    target_reflection: Option<f64>,
    only_missing: bool,
) -> Result<Option<AppliedPmlConditions>, Error> {
    let study_kind = spec.study.kind.as_str();
    let use_infinite_element = spec.physics == "dfs"
        || (spec.physics == "sms" && study_kind == "static")
        || (!p.bc_kinds().iter().any(|k| k.kind == "pml") && p.bc_kinds().iter().any(|k| k.kind == "infinite_element"));
    let bc_kind = if use_infinite_element { "infinite_element" } else { "pml" };
    let Some(bc_desc) = p.bc_kinds().into_iter().find(|k| k.kind == bc_kind) else {
        return Err(Error::invalid(format!("{} has no absorbing layers (no `{bc_kind}` condition)", p.name())));
    };
    let allowed_keys: BTreeSet<String> = bc_desc.params.into_iter().map(|pd| pd.name).collect();
    let filtered_pmls = active_pml_regions(ev, labels, active_domains)?;
    if filtered_pmls.is_empty() {
        return Ok(None);
    }

    let mut covered: BTreeSet<u32> = BTreeSet::new();
    if only_missing {
        for bc in spec.bcs.iter().filter(|b| matches!(b.kind.as_str(), "pml" | "infinite_element")) {
            for r in matching_pml_regions(ev, labels, &bc.on) {
                covered.insert(r.region);
            }
        }
    }

    let want_auto = auto_scale.unwrap_or_else(|| strength.is_none_or(|s| s <= 0.0));
    let r0 = target_reflection.unwrap_or(1e-6).clamp(1e-15, 0.5);
    let is_eigen = is_absorbing_eigen_study(study_kind);
    let resolved_profile = resolved_absorbing_profile(profile, use_infinite_element, is_eigen);
    let is_rational = resolved_profile == "rational";
    let lambdas = PmlLambdaTable::build(p, Some(spec), lib, ev, labels);

    let mut pieces: Vec<(String, Value)> = Vec::with_capacity(filtered_pmls.len());
    for r in filtered_pmls {
        if only_missing && covered.contains(&r.region) {
            continue;
        }
        let name = labels.domains[r.region as usize].name.clone();
        let y_dir = if dim2 { "off" } else { dir_name(r.sides[1]) };
        let (d_actual, psi_max, kappa_max, rational_curv) = pml_piece_d_actual(r, &lambdas, r0, is_eigen, is_rational);
        let strength_val = match strength {
            Some(s) if s > 0.0 && !want_auto => s,
            _ => psi_max,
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
                for (k, val) in cylindrical_piece_fields(r, d_actual, dim2) {
                    insert_if_allowed(k, val);
                }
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
                insert_if_allowed("curvature", json!(rational_curv));
            } else {
                insert_if_allowed("kappa_max", json!(kappa_max));
            }
            if want_auto {
                insert_if_allowed("auto_scale", json!(true));
                insert_if_allowed("target_reflection", json!(r0));
            }
        }

        pieces.push((name, Value::Object(m)));
    }

    if pieces.is_empty() {
        return Ok(Some(AppliedPmlConditions {
            bc_kind: bc_kind.to_string(),
            profile: resolved_profile,
            auto_scale: want_auto,
            added: Vec::new(),
        }));
    }
    if !only_missing {
        spec.bcs.retain(|b| {
            !(matches!(b.kind.as_str(), "pml" | "infinite_element") && pieces.iter().any(|(n, _)| *n == b.on))
        });
    }
    for (name, params) in &pieces {
        spec.bcs.push(BcSpec { on: name.clone(), kind: bc_kind.into(), params: params.clone() });
    }
    Ok(Some(AppliedPmlConditions {
        bc_kind: bc_kind.to_string(),
        profile: resolved_profile,
        auto_scale: want_auto,
        added: pieces.into_iter().map(|(n, _)| n).collect(),
    }))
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
    /// `"rational"`, `"exponential"`), `auto_scale`, and `target_reflection`, filtered by `project.mesh_for(physics).active_domains`.
    pub fn add_pml_conditions_with(
        &mut self,
        physics: &str,
        strength: Option<f64>,
        profile: Option<&str>,
        auto_scale: Option<bool>,
        target_reflection: Option<f64>,
    ) -> Result<Value, Error> {
        let p = crate::physics_for(&self.registry, physics)?;
        let mut spec_work = self.project.need_spec(physics)?.clone();
        let active_domains = self.project.mesh_for(physics).active_domains.clone();
        let ev = femcore::meshing::geomdrive::evaluate_with_assets(&self.project.geometry, &self.project.plc_assets)
            .map_err(Error::Invalid)?;
        let labels = ev.label_map().map_err(|e| Error::invalid(e.to_string()))?;
        if ev.pml_regions().is_empty() {
            return Err(Error::invalid("the geometry has no absorbing layers; add them with add_pml first"));
        }
        let lib = self.library().ok();
        let dim2 = self.project.geometry.dim == 2;
        let Some(applied) = apply_absorbing_conditions_to_spec(
            p,
            dim2,
            &ev,
            &labels,
            lib.as_ref(),
            &mut spec_work,
            active_domains.as_deref(),
            strength,
            profile,
            auto_scale,
            target_reflection,
            false,
        )?
        else {
            return Err(Error::invalid(format!(
                "all geometry absorbing layers are excluded by active_domains for '{physics}'"
            )));
        };
        *self.project.need_spec(physics)? = spec_work;
        Ok(json!({
            "kind": applied.bc_kind,
            "profile": applied.profile,
            "auto_scale": applied.auto_scale,
            "added": applied.added
        }))
    }

    /// Auto-fills omitted geometric absorbing-layer bounds (`bounds_lo`, `bounds_hi`, etc.) when adding or
    /// setting a `pml` or `infinite_element` BC that targets an evaluated `<region>.pml_<piece>`.
    pub(crate) fn fill_omitted_absorbing_bc_bounds(
        &self,
        physics: &str,
        on: &str,
        kind: &str,
        params: &mut Value,
    ) -> Result<(), Error> {
        if !matches!(kind, "pml" | "infinite_element") || !has_active_overlay(&self.project.geometry) {
            return Ok(());
        }
        let p = crate::physics_for(&self.registry, physics)?;
        let Some(allowed_keys) = bc_allowed_keys(p, kind) else {
            return Ok(());
        };
        let ev = femcore::meshing::geomdrive::evaluate_with_assets(&self.project.geometry, &self.project.plc_assets)
            .map_err(Error::Invalid)?;
        if ev.pml_regions().is_empty() {
            return Ok(());
        }
        let labels = ev.label_map().map_err(|e| Error::invalid(e.to_string()))?;
        let matched = matching_pml_regions(&ev, &labels, on);
        let Some(&first) = matched.first() else {
            return Ok(());
        };
        if !matched[1..].iter().all(|r| same_pml_geometry(first, r)) {
            return Ok(());
        }

        if params.is_null() {
            *params = Value::Object(Map::new());
        }
        let Some(map) = params.as_object_mut() else {
            return Ok(());
        };
        let spec = self.project.spec(physics);
        let study_kind = spec.map(|s| s.study.kind.as_str()).unwrap_or("");
        let is_eigen = is_absorbing_eigen_study(study_kind);
        let profile = map.get("profile").and_then(Value::as_str);
        let resolved_profile = resolved_absorbing_profile(profile, kind == "infinite_element", is_eigen);
        let r0 = map.get("target_reflection").and_then(Value::as_f64).unwrap_or(1e-6).clamp(1e-15, 0.5);
        let lib = self.library().ok();
        let lambdas = PmlLambdaTable::build(p, spec, lib.as_ref(), &ev, &labels);
        let (d_actual, _, _, _) = pml_piece_d_actual(first, &lambdas, r0, is_eigen, resolved_profile == "rational");
        let dim2 = self.project.geometry.dim == 2;
        sync_piece_params_from_region(map, &allowed_keys, first, d_actual, dim2, SyncPmlMode::FillOmitted);
        Ok(())
    }

    /// Re-evaluates `PmlRegion` pieces after `update_feature` and syncs `bounds_lo`, `bounds_hi`, and
    /// (`center`/`axis` when present) on every matching `pml` or `infinite_element` condition.
    pub(crate) fn sync_absorbing_bcs_after_geometry_update(&mut self) -> Result<(), Error> {
        let any_absorbing = self
            .project
            .physics
            .iter()
            .any(|s| s.bcs.iter().any(|b| matches!(b.kind.as_str(), "pml" | "infinite_element")));
        if !any_absorbing || !has_active_overlay(&self.project.geometry) {
            return Ok(());
        }
        let Ok(ev) =
            femcore::meshing::geomdrive::evaluate_with_assets(&self.project.geometry, &self.project.plc_assets)
        else {
            return Ok(());
        };
        if ev.pml_regions().is_empty() {
            return Ok(());
        }
        let Ok(labels) = ev.label_map() else {
            return Ok(());
        };
        let lib = self.library().ok();
        let dim2 = self.project.geometry.dim == 2;

        for idx in 0..self.project.physics.len() {
            let physics_id = self.project.physics[idx].physics.clone();
            let Some(p) = self.registry.get(&physics_id) else {
                continue;
            };
            let study_kind = self.project.physics[idx].study.kind.clone();
            let is_eigen = is_absorbing_eigen_study(&study_kind);
            let lambdas = PmlLambdaTable::build(p, Some(&self.project.physics[idx]), lib.as_ref(), &ev, &labels);
            for bc in &mut self.project.physics[idx].bcs {
                if !matches!(bc.kind.as_str(), "pml" | "infinite_element") {
                    continue;
                }
                let Some(allowed_keys) = bc_allowed_keys(p, &bc.kind) else {
                    continue;
                };
                let matched = matching_pml_regions(&ev, &labels, &bc.on);
                let Some(&first) = matched.first() else {
                    continue;
                };
                if !matched[1..].iter().all(|r| same_pml_geometry(first, r)) {
                    continue;
                }
                if bc.params.is_null() {
                    bc.params = Value::Object(Map::new());
                }
                let Some(map) = bc.params.as_object_mut() else {
                    continue;
                };
                let profile = map.get("profile").and_then(Value::as_str);
                let resolved_profile = resolved_absorbing_profile(profile, bc.kind == "infinite_element", is_eigen);
                let r0 = map.get("target_reflection").and_then(Value::as_f64).unwrap_or(1e-6).clamp(1e-15, 0.5);
                let (d_actual, _, _, _) =
                    pml_piece_d_actual(first, &lambdas, r0, is_eigen, resolved_profile == "rational");
                sync_piece_params_from_region(map, &allowed_keys, first, d_actual, dim2, SyncPmlMode::SyncAll);
            }
        }
        Ok(())
    }

    /// Pre-solve and post-mesh absorbing-layer diagnostics: uncut element counts, minimum PML scaled Jacobian,
    /// layer count warnings, normalized penetration depth `sDist` bounds `[0.0, 1.0]`, analytical theoretical
    /// reflection `R_0` and electrical thickness `d / lambda`, conductor/port/dielectric-to-PML clearance audit,
    /// actionable suggestions, and Christoffel backward-wave check (`has_backward_wave`, `min_projection`,
    /// `recommended_mpml_ratio`).
    pub fn pml_diagnostics(&mut self) -> Result<Value, Error> {
        let ev = femcore::meshing::geomdrive::evaluate_with_assets(&self.project.geometry, &self.project.plc_assets)
            .map_err(Error::Invalid)?;
        let labels = ev.label_map().map_err(|e| Error::invalid(e.to_string()))?;
        let dim2 = self.project.geometry.dim == 2;
        let axes: &[usize] = if dim2 { &[0, 2] } else { &[0, 1, 2] };

        if self.model().is_none() && !self.project.geometry.features.is_empty() {
            let _ = self.mesh_now();
        }

        let mut element_counts: BTreeMap<String, usize> = BTreeMap::new();
        let mut min_pml_scaled_jacobian: Option<f64> = None;
        let mut pml_warnings: Vec<String> = Vec::new();
        let mut suggestions: Vec<String> = Vec::new();
        let push_warning = |ws: &mut Vec<String>, msg: String| {
            if !ws.contains(&msg) {
                ws.push(msg);
            }
        };
        let push_suggestion = |ss: &mut Vec<String>, msg: String| {
            if !ss.contains(&msg) {
                ss.push(msg);
            }
        };

        if let Some(m) = self.model() {
            if let Some(rep) = m.report() {
                element_counts = rep.element_counts.clone();
                min_pml_scaled_jacobian = rep.min_pml_scaled_jacobian;
                for w in &rep.pml_warnings {
                    push_warning(&mut pml_warnings, w.clone());
                }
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
        for r in ev.pml_regions() {
            let n = (r.layers.round() as usize).max(1);
            if r.layers > 0.0 && n < 5 {
                push_warning(
                    &mut pml_warnings,
                    format!(
                        "absorbing layer uses {n} (< 5) layer(s); at least 5-6 layers are recommended to suppress discretization reflection"
                    ),
                );
                push_suggestion(
                    &mut suggestions,
                    "Increase PML layer count to at least 5-6 layers (or use `layers=\"auto\"` in `add_absorbing_layer`)."
                        .into(),
                );
                break;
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
                let scalar_prop =
                    |map: &std::collections::BTreeMap<String, nyx_physics::PropValue>, key: &str| -> Option<f64> {
                        match map.get(key) {
                            Some(nyx_physics::PropValue::Scalar(x)) => Some(*x),
                            _ => None,
                        }
                    };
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
                    MaterialAssign::Override { material, euler_deg, overrides } => {
                        if let (Some(rho), Some(e), Some(nu)) =
                            (scalar_prop(overrides, "rho"), scalar_prop(overrides, "E"), scalar_prop(overrides, "nu"))
                        {
                            Some((isotropic_stiffness(e, nu), rho))
                        } else {
                            let ms = lib.as_ref()?.get(material)?;
                            let rho = scalar_prop(overrides, "rho").or(ms.density)?;
                            let c = match (scalar_prop(overrides, "E"), scalar_prop(overrides, "nu")) {
                                (Some(e), Some(nu)) => isotropic_stiffness(e, nu),
                                _ => rotate_m6_global(&ms.elastic.as_ref()?.c, euler_deg.unwrap_or([0.0; 3])),
                            };
                            Some((c, rho))
                        }
                    }
                    MaterialAssign::Props(map) => {
                        let rho = *map.get("rho")?;
                        let e = *map.get("E")?;
                        let nu = *map.get("nu")?;
                        Some((isotropic_stiffness(e, nu), rho))
                    }
                    MaterialAssign::PropsTensor(map) => {
                        let rho = scalar_prop(map, "rho")?;
                        let e = scalar_prop(map, "E")?;
                        let nu = scalar_prop(map, "nu")?;
                        Some((isotropic_stiffness(e, nu), rho))
                    }
                }
            };
            try_dom(r.region).or_else(|| r.parent.and_then(try_dom))
        };

        // Resolve `ems` and `sms` specs (including wildcard PML expansion) for theoretical reflection R_0 and clearance audits.
        struct PhysicsPmlAudit {
            physics: String,
            spec: ProblemSpec,
            lambdas: PmlLambdaTable,
            study_lambda0: Option<f64>,
            is_eigen: bool,
        }
        let mut physics_audits: Vec<PhysicsPmlAudit> = Vec::new();
        for phys_id in ["ems", "sms"] {
            let (Some(raw_spec), Some(p)) = (self.project.spec(phys_id), self.registry.get(phys_id)) else {
                continue;
            };
            let mut resolved_spec = crate::project::resolve_spec_param_exprs(&self.project.geometry, raw_spec)
                .unwrap_or_else(|_| raw_spec.clone());
            if let Ok(wc_warns) =
                resolve_wildcard_pml_bcs(p, &self.project.geometry, lib.as_ref(), Some(&ev), &mut resolved_spec)
            {
                for w in wc_warns {
                    if w.severity == DiagnosticSeverity::Warning {
                        push_warning(&mut pml_warnings, w.message);
                    }
                }
            }
            for w in audit_orphan_pml_regions_for_mesh(
                &ev,
                &resolved_spec,
                phys_id,
                self.project.mesh_for(phys_id).active_domains.as_deref(),
            ) {
                push_warning(&mut pml_warnings, w.message);
                push_suggestion(
                    &mut suggestions,
                    format!("Call `add_pml_conditions(physics=\"{phys_id}\", auto_scale=True)` to attach calibrated PML conditions."),
                );
            }
            let lambdas = PmlLambdaTable::build(p, Some(&resolved_spec), lib.as_ref(), &ev, &labels);
            let study_lambda0 = if phys_id == "ems" {
                ems_study_wavelength(p, &resolved_spec)
            } else {
                (lambdas.all_max.is_finite() && lambdas.all_max > 0.0).then_some(lambdas.all_max)
            };
            let is_eigen = is_absorbing_eigen_study(&resolved_spec.study.kind);
            physics_audits.push(PhysicsPmlAudit {
                physics: phys_id.into(),
                spec: resolved_spec,
                lambdas,
                study_lambda0,
                is_eigen,
            });
        }

        let mut global_has_backward = false;
        let mut global_min_proj = 1.0_f64;
        let mut global_mpml_ratio = 0.0_f64;
        let mut global_s_min = f64::INFINITY;
        let mut global_s_max = f64::NEG_INFINITY;
        let mut any_pml_cells_meshed = false;
        let mut min_electrical_thickness: Option<f64> = None;
        let mut max_theoretical_r0: Option<f64> = None;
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

            // Analytical PML reflection R_0 and electrical thickness d / lambda for active `pml` BCs.
            let mut dom_bc_attached = false;
            let mut dom_wavelength_m: Option<f64> = None;
            let mut dom_elec_thickness: Option<f64> = None;
            let mut dom_r0: Option<f64> = None;
            let mut dom_r0_db: Option<f64> = None;
            let mut dom_strength: Option<f64> = None;
            let mut dom_order: Option<f64> = None;
            let mut dom_profile: Option<String> = None;

            for aud in &physics_audits {
                let matching_bc = aud.spec.bcs.iter().rev().find(|b| {
                    b.kind == "pml" && matching_pml_regions(&ev, &labels, &b.on).iter().any(|mr| mr.region == r.region)
                });
                let Some(bc) = matching_bc else {
                    continue;
                };
                dom_bc_attached = true;
                let map = bc.params.as_object();
                let prof_opt = map.and_then(|m| m.get("profile")).and_then(Value::as_str);
                let resolved_prof = resolved_absorbing_profile(prof_opt, false, aud.is_eigen);
                let is_rational = resolved_prof == "rational";
                let order = map
                    .and_then(|m| m.get("order"))
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite() && *v >= 0.0)
                    .unwrap_or(2.0);
                let auto_scale = map.and_then(|m| m.get("auto_scale")).and_then(Value::as_bool).unwrap_or(false);
                let target_r0 = map
                    .and_then(|m| m.get("target_reflection"))
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite() && *v > 0.0 && *v < 1.0)
                    .unwrap_or(1e-6);

                let real_lam_bounds = aud
                    .lambdas
                    .real_bounds_for(r)
                    .or_else(|| aud.study_lambda0.filter(|v| v.is_finite() && *v > 0.0).map(|l| (l, l)));
                let d_auto_opt = real_lam_bounds.map(|(_, lmax)| 0.5 * lmax);
                let d_actual = resolve_piece_thickness(r, map, cad_bb, dim2, d_auto_opt);

                let (psi_eff, curv_eff) = if let (true, Some((lmin, lmax))) = (auto_scale, real_lam_bounds) {
                    let cal = auto_scale_params(lmin, lmax, d_actual, order, target_r0, aud.is_eigen, is_rational);
                    (cal.psi_max, cal.rational_curvature())
                } else {
                    let psi = map
                        .and_then(|m| m.get("strength"))
                        .and_then(Value::as_f64)
                        .filter(|v| v.is_finite() && *v >= 0.0)
                        .unwrap_or(3.0);
                    let curv = map
                        .and_then(|m| m.get("curvature"))
                        .and_then(Value::as_f64)
                        .filter(|v| v.is_finite() && (0.0..1.0).contains(v))
                        .unwrap_or(0.9);
                    (psi, curv)
                };

                let all_cart_off = matches!(r.coord, PmlCoordKind::Auto | PmlCoordKind::Cartesian)
                    && map.is_some_and(|m| {
                        ["x", "y", "z"].iter().all(|k| m.get(*k).and_then(Value::as_str).is_none_or(|s| s == "off"))
                    });
                let psi_active = if all_cart_off { 0.0 } else { psi_eff };

                dom_strength = Some(psi_active);
                dom_order = Some(order);
                dom_profile = Some(resolved_prof.clone());

                if all_cart_off {
                    push_warning(
                        &mut pml_warnings,
                        format!(
                            "PML domain '{name}' ({}) has all Cartesian stretching directions set to 'off'; call add_pml_conditions(physics=\"{}\", auto_scale=True)",
                            aud.physics, aud.physics
                        ),
                    );
                    push_suggestion(
                        &mut suggestions,
                        format!("Call `add_pml_conditions(physics=\"{}\", auto_scale=True)` to set per-piece stretching directions and bounds.", aud.physics),
                    );
                }

                if let (Some(d_val), Some((_, lam_pml))) = (d_actual, real_lam_bounds) {
                    let d_over_lam = d_val / lam_pml;
                    let r0_val = if psi_active <= 0.0 {
                        1.0
                    } else if is_rational {
                        (-4.0
                            * std::f64::consts::PI
                            * d_over_lam
                            * psi_active
                            * rational_moment_integral(order, curv_eff))
                        .exp()
                    } else {
                        (-4.0 * std::f64::consts::PI * d_over_lam * psi_active / (order + 1.0)).exp()
                    };
                    let r0_db = 20.0 * r0_val.max(1e-300).log10();

                    dom_wavelength_m = Some(lam_pml);
                    dom_elec_thickness = Some(d_over_lam);
                    dom_r0 = Some(r0_val);
                    dom_r0_db = Some(r0_db);
                    min_electrical_thickness = Some(min_electrical_thickness.map_or(d_over_lam, |v| v.min(d_over_lam)));
                    max_theoretical_r0 = Some(max_theoretical_r0.map_or(r0_val, |v| v.max(r0_val)));

                    if d_over_lam < 0.15 {
                        push_warning(
                            &mut pml_warnings,
                            format!(
                                "PML domain '{name}' ({}) electrical thickness d/lambda = {d_over_lam:.4} (< 0.15 wavelengths; d = {d_val:.3e} m, lambda = {lam_pml:.3e} m, R_0 = {r0_val:.2e} / {r0_db:.1} dB); increase PML thickness (>= 0.25-0.5 wavelengths) or layers, or call add_pml_conditions(physics=\"{}\", auto_scale=True)",
                                aud.physics, aud.physics
                            ),
                        );
                        push_suggestion(
                            &mut suggestions,
                            format!(
                                "Increase PML thickness to >= 0.25-0.5 wavelengths (>= 5-6 layers) and run `add_pml_conditions(physics=\"{}\", auto_scale=True)`.",
                                aud.physics
                            ),
                        );
                    }
                    if r0_val > 1e-2 {
                        push_warning(
                            &mut pml_warnings,
                            format!(
                                "PML domain '{name}' ({}) has high analytical reflection R_0 = {r0_val:.3e} ({r0_db:.1} dB; d/lambda = {d_over_lam:.3}, strength = {psi_active:.3}, order = {order:.1}); call add_pml_conditions(physics=\"{}\", auto_scale=True) or increase PML thickness/layers",
                                aud.physics, aud.physics
                            ),
                        );
                        push_suggestion(
                            &mut suggestions,
                            format!(
                                "Call `add_pml_conditions(physics=\"{}\", auto_scale=True)` or increase PML thickness/layers to drive R_0 <= 1e-6.",
                                aud.physics
                            ),
                        );
                    }
                }
            }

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
                "bc_attached": dom_bc_attached,
                "wavelength_m": dom_wavelength_m,
                "electrical_thickness": dom_elec_thickness,
                "theoretical_r0": dom_r0,
                "theoretical_r0_db": dom_r0_db,
                "strength": dom_strength,
                "order": dom_order,
                "profile": dom_profile,
            }));
        }

        // Clearance audit from conductors, ports, and high-index dielectrics to the inner PML interface.
        let mut min_conductor_clearance_m: Option<f64> = None;
        let mut min_conductor_clearance_lambda: Option<f64> = None;
        let mut min_port_clearance_m: Option<f64> = None;
        let mut min_port_clearance_lambda: Option<f64> = None;

        if !ev.pml_regions().is_empty() && !physics_audits.is_empty() {
            let mut pml_reg_indices: BTreeSet<u32> = ev.pml_regions().iter().map(|r| r.region).collect();
            for aud in &physics_audits {
                for bc in aud.spec.bcs.iter().filter(|b| b.kind == "pml") {
                    for r in matching_pml_regions(&ev, &labels, &bc.on) {
                        pml_reg_indices.insert(r.region);
                    }
                }
            }

            let mut inner_pml_interfaces: Vec<geom::math::Aabb> = Vec::new();
            let mut outer_pml_wall_entities: BTreeSet<u32> = BTreeSet::new();
            if dim2 {
                for (ei, ed) in ev.edges().iter().enumerate() {
                    let l_pml = ed.left.is_some_and(|id| pml_reg_indices.contains(&id));
                    let r_pml = ed.right.is_some_and(|id| pml_reg_indices.contains(&id));
                    match (l_pml, r_pml) {
                        (true, false) if ed.right.is_some() => inner_pml_interfaces.push(ed.bbox),
                        (false, true) if ed.left.is_some() => inner_pml_interfaces.push(ed.bbox),
                        (true, _) | (_, true) => {
                            outer_pml_wall_entities.insert(ei as u32);
                        }
                        _ => {}
                    }
                }
            } else {
                for (fi, fc) in ev.faces().iter().enumerate() {
                    let a_pml = fc.first.is_some_and(|id| pml_reg_indices.contains(&id));
                    let b_pml = fc.second.is_some_and(|id| pml_reg_indices.contains(&id));
                    match (a_pml, b_pml) {
                        (true, false) if fc.second.is_some() => inner_pml_interfaces.push(fc.bbox),
                        (false, true) if fc.first.is_some() => inner_pml_interfaces.push(fc.bbox),
                        (true, _) | (_, true) => {
                            outer_pml_wall_entities.insert(fi as u32);
                        }
                        _ => {}
                    }
                }
            }
            if inner_pml_interfaces.is_empty() {
                for &idx in &pml_reg_indices {
                    if let Some(reg) = ev.regions().get(idx as usize) {
                        inner_pml_interfaces.push(reg.bbox);
                    }
                }
            }

            let min_dist_to_pml = |cbox: geom::math::Aabb| -> Option<f64> {
                if cbox.is_empty() || inner_pml_interfaces.is_empty() {
                    return None;
                }
                inner_pml_interfaces.iter().map(|&iface| aabb_distance(cbox, iface, axes)).reduce(f64::min)
            };

            let model_ref = self.model();
            let resolve_boundary_bbox = |on: &str| -> Option<geom::math::Aabb> {
                use geom::select::EntityKind;
                let mut entities: Vec<u32> = Vec::new();
                let named_ids = labels.boundary(on.trim());
                if !named_ids.is_empty() {
                    for bl in &labels.boundaries {
                        if named_ids.contains(&bl.id) {
                            entities.extend_from_slice(&bl.entities);
                        }
                    }
                } else if let Ok(sel) = geom::select::Selector::parse(on.trim()) {
                    if let Ok(res) = ev.resolve(&sel) {
                        let wanted_kind = if dim2 { EntityKind::Edges } else { EntityKind::Faces };
                        if res.set.kind == wanted_kind {
                            entities = res.set.ids;
                        }
                    }
                }
                if !entities.is_empty() {
                    if entities.iter().all(|id| outer_pml_wall_entities.contains(id)) {
                        return None;
                    }
                    let mut bb = geom::math::Aabb::EMPTY;
                    for &eid in &entities {
                        if outer_pml_wall_entities.contains(&eid) {
                            continue;
                        }
                        let ebb = if dim2 {
                            ev.edges().get(eid as usize).map(|e| e.bbox)
                        } else {
                            ev.faces().get(eid as usize).map(|f| f.bbox)
                        };
                        if let Some(b) = ebb {
                            bb = bb.union(&b);
                        }
                    }
                    return (!bb.is_empty()).then_some(bb);
                }
                let m = model_ref?;
                let b_ids = m.boundaries(on.trim()).ok()?;
                if b_ids.is_empty() {
                    return None;
                }
                let mut bb = geom::math::Aabb::EMPTY;
                match m.mesh().as_ref() {
                    Mesh::D2(cm) => {
                        for f in 0..cm.n_facets() {
                            if b_ids.contains(&cm.facet_label[f]) {
                                for &v in cm.facet(f) {
                                    bb.grow(femcore::section::wafer_point(&cm.points[v as usize], 2));
                                }
                            }
                        }
                    }
                    Mesh::D3(cm) => {
                        for f in 0..cm.n_facets() {
                            if b_ids.contains(&cm.facet_label[f]) {
                                for &v in cm.facet(f) {
                                    bb.grow(femcore::section::wafer_point(&cm.points[v as usize], 3));
                                }
                            }
                        }
                    }
                }
                (!bb.is_empty()).then_some(bb)
            };

            let resolver = LabelsOnly(&labels);
            for aud in &physics_audits {
                let Some(lam_ref) = aud.study_lambda0 else {
                    continue;
                };
                let port_bcs_present =
                    aud.spec.bcs.iter().any(|b| {
                        matches!(b.kind.as_str(), "waveport" | "lumped_port" | "diffraction_port" | "terminal")
                    });

                // 1. Boundary-level conductors and ports.
                for bc in &aud.spec.bcs {
                    let is_port =
                        matches!(bc.kind.as_str(), "lumped_port" | "waveport" | "diffraction_port" | "terminal");
                    let is_cond_bc = matches!(
                        bc.kind.as_str(),
                        "pec"
                            | "surface_impedance"
                            | "sheet_2d"
                            | "lumped_jj"
                            | "ground"
                            | "potential"
                            | "floating_potential"
                    );
                    if !is_port && !is_cond_bc {
                        continue;
                    }
                    let Some(cbox) = resolve_boundary_bbox(&bc.on) else {
                        continue;
                    };
                    let Some(dist) = min_dist_to_pml(cbox) else {
                        continue;
                    };
                    let allow_abutting =
                        matches!(bc.kind.as_str(), "waveport" | "diffraction_port") || (is_cond_bc && port_bcs_present);
                    if allow_abutting && dist <= 1e-12 {
                        continue;
                    }
                    let dist_lam = dist / lam_ref;
                    if is_port {
                        min_port_clearance_m = Some(min_port_clearance_m.map_or(dist, |v| v.min(dist)));
                        min_port_clearance_lambda =
                            Some(min_port_clearance_lambda.map_or(dist_lam, |v| v.min(dist_lam)));
                        if dist_lam < 0.25 {
                            push_warning(
                                &mut pml_warnings,
                                format!(
                                    "PML proximity warning: port '{}' ({}) on '{}' sits {dist:.3e} m ({dist_lam:.3} wavelengths < 0.25) from the PML interface; increase airbox padding around the port",
                                    bc.kind, aud.physics, bc.on
                                ),
                            );
                            push_suggestion(
                                &mut suggestions,
                                "Increase padding/clearance between ports/conductors and the PML interface to at least 0.25 wavelengths.".into(),
                            );
                        }
                    } else {
                        min_conductor_clearance_m = Some(min_conductor_clearance_m.map_or(dist, |v| v.min(dist)));
                        min_conductor_clearance_lambda =
                            Some(min_conductor_clearance_lambda.map_or(dist_lam, |v| v.min(dist_lam)));
                        if dist_lam < 0.25 {
                            push_warning(
                                &mut pml_warnings,
                                format!(
                                    "PML proximity warning: conductor '{}' ({}) on '{}' sits {dist:.3e} m ({dist_lam:.3} wavelengths < 0.25) from the PML interface; reactive near-fields may reflect unless buffer clearance is widened",
                                    bc.kind, aud.physics, bc.on
                                ),
                            );
                            push_suggestion(
                                &mut suggestions,
                                "Increase padding/clearance between PEC conductors/sheets and the PML interface to at least 0.25 wavelengths.".into(),
                            );
                        }
                    }
                }

                // 2. Domain-level conductors (`sms` `conductor`, conductive `ems` domains) and high-index dielectrics (`ems`).
                let mut ctx = Ctx::new(&resolver);
                ctx.library = lib.clone();
                ctx.wavelength = (aud.physics == "ems").then_some(lam_ref);
                let props = self.registry.get(&aud.physics).map(|p| p.properties()).unwrap_or_default();
                let mats = nyx_physics::decode::materials_by_label(&aud.spec, &ctx, &props).ok();

                let sms_cond_doms: BTreeSet<i32> = if aud.physics == "sms" {
                    aud.spec
                        .bcs
                        .iter()
                        .filter(|b| b.kind == "conductor")
                        .filter_map(|b| resolver.domains(&b.on).ok())
                        .flatten()
                        .collect()
                } else {
                    BTreeSet::new()
                };

                for (reg_idx, reg) in ev.regions().iter().enumerate() {
                    if pml_reg_indices.contains(&(reg_idx as u32)) {
                        continue;
                    }
                    let Some(dom_id) = labels.domains.get(reg_idx).map(|d| d.id) else {
                        continue;
                    };
                    let is_cond_dom = sms_cond_doms.contains(&dom_id)
                        || (aud.physics == "ems"
                            && mats.as_ref().is_some_and(|m| {
                                m.get(dom_id, "sigma").is_some_and(|s| s > 0.0)
                                    || m.get(dom_id, "eps_r").is_some_and(|er| er <= 0.0)
                                    || m.aniso.get(&dom_id).and_then(|a| a.electrical_conductivity.as_ref()).is_some()
                            }));
                    let is_high_idx = aud.physics == "ems"
                        && mats.as_ref().is_some_and(|m| {
                            m.get(dom_id, "eps_r").is_some_and(|er| er > 1.5)
                                || m.get(dom_id, "n").is_some_and(|n| n * n > 1.5)
                                || m.aniso.get(&dom_id).and_then(|a| a.permittivity.as_ref()).is_some()
                        });
                    if !is_cond_dom && !is_high_idx {
                        continue;
                    }
                    let Some(dist) = min_dist_to_pml(reg.bbox) else {
                        continue;
                    };
                    if dist <= 1e-12 && port_bcs_present {
                        continue;
                    }
                    let dist_lam = dist / lam_ref;
                    if is_cond_dom {
                        min_conductor_clearance_m = Some(min_conductor_clearance_m.map_or(dist, |v| v.min(dist)));
                        min_conductor_clearance_lambda =
                            Some(min_conductor_clearance_lambda.map_or(dist_lam, |v| v.min(dist_lam)));
                        if dist_lam < 0.25 {
                            push_warning(
                                &mut pml_warnings,
                                format!(
                                    "PML proximity warning: conductive domain '{}' ({}) sits {dist:.3e} m ({dist_lam:.3} wavelengths < 0.25) from the PML interface; widen air/buffer padding",
                                    reg.name, aud.physics
                                ),
                            );
                            push_suggestion(
                                &mut suggestions,
                                "Increase padding/clearance between conductive bodies and the PML interface to at least 0.25 wavelengths.".into(),
                            );
                        }
                    } else if is_high_idx && dist_lam < 0.8 {
                        push_warning(
                            &mut pml_warnings,
                            format!(
                                "PML proximity warning: high-index region '{}' ({}) sits {dist:.3e} m ({dist_lam:.3} wavelengths < 0.8) from the absorbing layer; evanescent tails may reflect prematurely unless widened",
                                reg.name, aud.physics
                            ),
                        );
                    }
                }
            }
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
            "electrical_thickness_min": min_electrical_thickness,
            "theoretical_r0_max": max_theoretical_r0,
            "min_conductor_clearance_m": min_conductor_clearance_m,
            "min_conductor_clearance_lambda": min_conductor_clearance_lambda,
            "min_port_clearance_m": min_port_clearance_m,
            "min_port_clearance_lambda": min_port_clearance_lambda,
            "suggestions": suggestions,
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
        let lib = self.library().ok();
        if let Some(p) = self.registry.get(&active) {
            let imps = self.project.spec(&active).map_or_else(|| p.imports(), |sp| p.study_imports(&sp.study.kind));
            for imp in imps {
                for s in &self.project.physics {
                    if s.physics != active
                        && !out.contains(&s.physics)
                        && self
                            .registry
                            .get(&s.physics)
                            .is_some_and(|q| q.spec_exports(s, lib.as_ref()).iter().any(|e| e.role == imp.role))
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

    #[cfg(feature = "ems")]
    #[test]
    fn wildcard_pml_bcs_expand_multi_and_single_pieces_and_audit_orphans() {
        let mut e = Engine::new();
        e.call("project_new", &json!({ "title": "pml_wildcard", "dim": 2, "h": 0.5 })).unwrap();
        e.call("add_rect", &json!({ "name": "core", "min": [0.0, 0.0], "max": [1.0, 1.0] })).unwrap();
        e.call("add_overlay", &json!({ "name": "regions", "regions": [{ "name": "diel", "input": "core" }] })).unwrap();
        e.call(
            "add_absorbing_layer",
            &json!({ "name": "pml", "sides": ["XMin", "XMax"], "thickness": 0.5, "layers": 5.0 }),
        )
        .unwrap();
        e.call("add_physics", &json!({ "physics": "ems" })).unwrap();
        e.call(
            "set_study",
            &json!({ "physics": "ems", "kind": "driven", "params": { "f_min": 3.0e8, "f_max": 3.0e8, "n_points": 1 } }),
        )
        .unwrap();
        e.call("set_material", &json!({ "physics": "ems", "region": "diel", "material": { "eps_r": 1.0 } })).unwrap();

        let ev = femcore::meshing::geomdrive::evaluate(&e.project.geometry).unwrap();
        let p = e.registry.get("ems").unwrap();
        let lib = e.library().ok();
        let base_spec = e.project.spec("ems").unwrap().clone();

        // 1. Orphan audit catches missing PML conditions when ev.pml_regions() is non-empty.
        let orphans = audit_orphan_pml_regions(&ev, &base_spec, "ems");
        assert_eq!(orphans.len(), 1, "{orphans:?}");
        assert_eq!(orphans[0].code, "orphan_pml_regions");

        // 2. Partial coverage audit catches when only one piece is covered.
        let mut partial_spec = base_spec.clone();
        partial_spec.bcs.push(BcSpec { on: "diel.pml_xmin".into(), kind: "pml".into(), params: json!({}) });
        let partial = audit_orphan_pml_regions(&ev, &partial_spec, "ems");
        assert_eq!(partial.len(), 1, "{partial:?}");
        assert_eq!(partial[0].code, "partial_pml_coverage");

        // 3. Multi-piece wildcard ("diel.pml_*") expands into per-piece BCs with distinct bounds & directions.
        let mut multi_spec = base_spec.clone();
        multi_spec.bcs.push(BcSpec {
            on: "diel.pml_*".into(),
            kind: "pml".into(),
            params: json!({ "auto_scale": true }),
        });
        let warns = resolve_wildcard_pml_bcs(p, &e.project.geometry, lib.as_ref(), Some(&ev), &mut multi_spec).unwrap();
        assert!(warns.iter().any(|w| w.code == "pml_wildcard_expanded" && w.severity == DiagnosticSeverity::Info));
        assert_eq!(multi_spec.bcs.len(), 2, "{:?}", multi_spec.bcs);
        let xmin = multi_spec.bcs.iter().find(|b| b.on == "diel.pml_xmin").unwrap();
        let xmax = multi_spec.bcs.iter().find(|b| b.on == "diel.pml_xmax").unwrap();
        assert_eq!(xmin.params["x"], json!("minus"), "{}", xmin.params);
        assert_eq!(xmax.params["x"], json!("plus"), "{}", xmax.params);
        assert!(xmin.params["bounds_lo"].is_array() && xmin.params["bounds_hi"].is_array());
        assert_ne!(xmin.params["bounds_lo"], xmax.params["bounds_lo"]);
        assert!(audit_orphan_pml_regions(&ev, &multi_spec, "ems").is_empty());

        // 4. Single-piece wildcard ("diel.pml_xm*") also works cleanly via a separate single-side model.
        let mut e_single = Engine::new();
        e_single.call("project_new", &json!({ "title": "pml_single_wc", "dim": 2, "h": 0.5 })).unwrap();
        e_single.call("add_rect", &json!({ "name": "core", "min": [0.0, 0.0], "max": [1.0, 1.0] })).unwrap();
        e_single
            .call("add_overlay", &json!({ "name": "regions", "regions": [{ "name": "diel", "input": "core" }] }))
            .unwrap();
        e_single
            .call("add_absorbing_layer", &json!({ "name": "pml", "sides": ["XMax"], "thickness": 0.5, "layers": 5.0 }))
            .unwrap();
        e_single.call("add_physics", &json!({ "physics": "ems" })).unwrap();
        e_single
            .call(
                "set_study",
                &json!({ "physics": "ems", "kind": "driven", "params": { "f_min": 3.0e8, "f_max": 3.0e8, "n_points": 1 } }),
            )
            .unwrap();
        e_single
            .call("set_material", &json!({ "physics": "ems", "region": "diel", "material": { "eps_r": 1.0 } }))
            .unwrap();
        let ev1 = femcore::meshing::geomdrive::evaluate(&e_single.project.geometry).unwrap();
        let p1 = e_single.registry.get("ems").unwrap();
        let lib1 = e_single.library().ok();
        let mut single_spec = e_single.project.spec("ems").unwrap().clone();
        single_spec.bcs.push(BcSpec { on: "diel*".into(), kind: "pml".into(), params: json!({}) });
        resolve_wildcard_pml_bcs(p1, &e_single.project.geometry, lib1.as_ref(), Some(&ev1), &mut single_spec).unwrap();
        assert_eq!(single_spec.bcs.len(), 1);
        assert_eq!(single_spec.bcs[0].on, "diel.pml_xmax");
        assert_eq!(single_spec.bcs[0].params["x"], json!("plus"));
    }

    #[cfg(feature = "ems")]
    #[test]
    fn pml_diagnostics_reports_electrical_thickness_r0_and_conductor_clearance() {
        let mut e = Engine::new();
        e.call("project_new", &json!({ "title": "pml_diag_adv", "dim": 2, "h": 0.25 })).unwrap();
        e.call("add_rect", &json!({ "name": "air_box", "min": [0.0, 0.0], "max": [1.0, 1.0] })).unwrap();
        e.call("add_rect", &json!({ "name": "cond_box", "min": [0.85, 0.2], "max": [0.95, 0.8] })).unwrap();
        e.call(
            "add_overlay",
            &json!({
                "name": "regions",
                "regions": [
                    { "name": "air", "input": "air_box" },
                    { "name": "metal", "input": "cond_box" }
                ]
            }),
        )
        .unwrap();
        e.call("add_absorbing_layer", &json!({ "name": "pml", "sides": ["XMax"], "thickness": 0.5, "layers": 5.0 }))
            .unwrap();
        e.call("add_physics", &json!({ "physics": "ems" })).unwrap();
        // Low frequency (~30 MHz -> lambda ~ 10 m) makes thickness 0.5 m only ~0.05 wavelengths (< 0.15)
        // and places `metal` (dist = 0.05 m to inner PML boundary x=1.0) at ~0.005 wavelengths (< 0.25).
        e.call(
            "set_study",
            &json!({ "physics": "ems", "kind": "driven", "params": { "f_min": 3.0e7, "f_max": 3.0e7, "n_points": 1 } }),
        )
        .unwrap();
        e.call("set_material", &json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } })).unwrap();
        e.call("set_material", &json!({ "physics": "ems", "region": "metal", "material": { "eps_r": 1.0 } })).unwrap();
        // PEC conductor at x in [0.85, 0.95] sits 0.05 m from inner PML boundary x=1.0 (< 0.25 lambda).
        e.call(
            "add_condition",
            &json!({
                "physics": "ems",
                "on": "boundary(region(metal))",
                "kind": "pec",
                "params": {}
            }),
        )
        .unwrap();
        // PEC on outer PML termination wall (`x = 1.5`) must NOT trigger a false 0 m proximity warning.
        e.call(
            "add_condition",
            &json!({
                "physics": "ems",
                "on": "boundary(region(air.pml_xmax)) & extreme(+x)",
                "kind": "pec",
                "params": {}
            }),
        )
        .unwrap();
        // Attach a wildcard PML condition; pml_diagnostics expands it before evaluating R_0 and d/lambda.
        e.project.need_spec("ems").unwrap().bcs.push(BcSpec {
            on: "air.pml_*".into(),
            kind: "pml".into(),
            params: json!({ "strength": 0.5, "order": 2.0 }),
        });

        let diag = e.pml_diagnostics().unwrap();
        let d_min = diag["electrical_thickness_min"].as_f64().unwrap();
        let r0_max = diag["theoretical_r0_max"].as_f64().unwrap();
        let cond_m = diag["min_conductor_clearance_m"].as_f64().unwrap();
        let cond_lam = diag["min_conductor_clearance_lambda"].as_f64().unwrap();
        assert!(d_min > 0.04 && d_min < 0.06, "unexpected d/lambda: {diag}");
        assert!(r0_max > 1e-2 && r0_max <= 1.0, "unexpected R_0: {diag}");
        assert!((cond_m - 0.05).abs() < 1e-6, "expected 0.05 m clearance (not outer wall 0.0): {diag}");
        assert!(cond_lam < 0.25, "expected < 0.25 lambda clearance: {diag}");

        let warnings = diag["pml_warnings"].as_array().unwrap();
        let has_thin = warnings.iter().any(|w| w.as_str().is_some_and(|s| s.contains("< 0.15 wavelengths")));
        let has_high_r0 = warnings.iter().any(|w| w.as_str().is_some_and(|s| s.contains("high analytical reflection")));
        let has_prox = warnings.iter().any(|w| w.as_str().is_some_and(|s| s.contains("conductor 'pec'")));
        assert!(has_thin, "missing thin PML warning: {diag}");
        assert!(has_high_r0, "missing high R_0 warning: {diag}");
        assert!(has_prox, "missing conductor proximity warning: {diag}");
        assert!(!diag["suggestions"].as_array().unwrap().is_empty(), "expected actionable suggestions: {diag}");
    }
}
