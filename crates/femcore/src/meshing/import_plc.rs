// SPDX-License-Identifier: (AGPL-3.0-only OR LicenseRef-nyx-Commercial) AND BSD-2-Clause
// Copyright (C) 2026 p-j-r
//! Clean-room pure-Rust surface PLC importers (`F3.2` / `M7A`) producing [`PlcInput3`] and
//! [`geom::surface3::TaggedPlc`] for [`crate::meshing::cdt3d`] and `geom`:
//!
//! * **Gmsh `.msh` v4.1 ASCII & Binary** ([`parse_msh_v4_ascii`], [`parse_msh_v4_binary`], [`parse_msh_v4_bytes`])
//! * **Wavefront `.obj`** ([`parse_obj`]: `v`, `f`, `g`, `o`, `usemtl`, polygon fan triangulation)
//! * **Multi-solid ASCII & Binary `.stl`** ([`parse_stl_ascii`], [`parse_stl_binary`], [`parse_stl_bytes`])
//!
//! All importers apply unit scaling, deterministic coordinate axis rotation to Nyx Z-up metres,
//! scale-invariant bounding-box-centered vertex welding, zero-area facet removal, watertight
//! manifold verification, consistent outward-normal winding repair, and dihedral face segmentation.
//!
//! All parsers enforce strict malformed-input and OOM guards via [`ImportPlcOptions`] and maintain
//! `0 ULP` deterministic output ordering (never depending on `HashMap` iteration order).

use crate::meshing::cdt3d::{PlcCorner3, PlcCrease3, PlcInput3, PlcTri3};
use geom::surface3::{
    CornerId, CreaseId, FaceId, PlcCorner, PlcCreaseEdge, PlcTri, SurfaceId, TaggedPlc,
};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

/// Input coordinate frame up-axis normalized deterministically into Nyx Z-up metres.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum UpAxis {
    #[default]
    Z,
    Y,
    X,
}

/// Safety limits, coordinate normalization, and geometric tolerances for PLC surface mesh import.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ImportPlcOptions {
    /// Maximum allowed input size in bytes (default 256 MiB).
    pub max_input_bytes: usize,
    /// Maximum allowed vertex count (default 2,000,000).
    pub max_vertices: usize,
    /// Maximum allowed triangle count (default 4,000,000).
    pub max_triangles: usize,
    /// Optional explicit absolute vertex welding tolerance in post-normalization metres.
    /// When `None` (default), uses `relative_weld_tol * bbox_diag`.
    pub weld_tol: Option<f64>,
    /// Scale-relative vertex welding tolerance as a fraction of the bounding-box diagonal (default `1e-7`).
    pub relative_weld_tol: f64,
    /// Optional uniform coordinate scale factor applied before `up_axis` rotation (`None` => `1.0`).
    pub unit_scale: Option<f64>,
    /// Source coordinate frame up-axis rotated into Nyx Z-up right-handed metres (default `UpAxis::Z`).
    pub up_axis: UpAxis,
    /// Dihedral angle threshold in degrees for automatic face segmentation & crease extraction (default `30.0`).
    pub crease_angle_deg: f64,
    /// Enforce closed manifold watertightness and orient closed shells to positive signed volume (default `true`).
    pub require_watertight: bool,
}

impl Default for ImportPlcOptions {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 * 1024 * 1024,
            max_vertices: 2_000_000,
            max_triangles: 4_000_000,
            weld_tol: None,
            relative_weld_tol: 1e-7,
            unit_scale: None,
            up_axis: UpAxis::Z,
            crease_angle_deg: 30.0,
            require_watertight: true,
        }
    }
}

/// Converts a femcore [`PlcInput3`] into a serialized `geom::surface3::TaggedPlc`.
pub fn plc_input_to_tagged_plc(plc: &PlcInput3) -> TaggedPlc {
    TaggedPlc {
        verts: plc.verts.clone(),
        tris: plc
            .tris
            .iter()
            .map(|t| PlcTri {
                v: t.v,
                face_id: FaceId(t.face_id),
                surface_id: SurfaceId(t.surface_id),
                region_pos: t.region_pos,
                region_neg: t.region_neg,
                is_sheet: t.is_sheet,
            })
            .collect(),
        creases: plc
            .creases
            .iter()
            .map(|c| PlcCreaseEdge {
                v: c.v,
                crease_id: CreaseId(c.crease_id),
                is_periodic_twin: c.is_periodic_twin,
            })
            .collect(),
        corners: plc
            .corners
            .iter()
            .map(|c| PlcCorner {
                v: c.v,
                corner_id: CornerId(c.corner_id),
                p_exact: c.p_exact,
            })
            .collect(),
    }
}

/// Converts a `geom::surface3::TaggedPlc` back into a femcore [`PlcInput3`].
pub fn tagged_plc_to_plc_input(plc: &TaggedPlc) -> PlcInput3 {
    PlcInput3::from(plc)
}

fn validate_opts_bytes(len: usize, opts: &ImportPlcOptions) -> Result<f64, String> {
    if len > opts.max_input_bytes {
        return Err(format!(
            "import_plc: input size {len} bytes exceeds limit {}",
            opts.max_input_bytes
        ));
    }
    if let Some(w) = opts.weld_tol {
        if !(w >= 0.0 && w.is_finite()) {
            return Err("import_plc: weld_tol must be finite and >= 0".into());
        }
    }
    if !(opts.relative_weld_tol >= 0.0 && opts.relative_weld_tol.is_finite()) {
        return Err("import_plc: relative_weld_tol must be finite and >= 0".into());
    }
    let scale = opts.unit_scale.unwrap_or(1.0);
    if !(scale > 0.0 && scale.is_finite()) {
        return Err("import_plc: unit_scale must be finite and > 0".into());
    }
    if !(opts.crease_angle_deg > 0.0
        && opts.crease_angle_deg < 180.0
        && opts.crease_angle_deg.is_finite())
    {
        return Err("import_plc: crease_angle_deg must lie in (0, 180)".into());
    }
    Ok(scale)
}

#[inline]
fn validate_opts(src: &str, opts: &ImportPlcOptions) -> Result<f64, String> {
    validate_opts_bytes(src.len(), opts)
}

#[inline]
fn parse_finite_f64(tok: &str, ctx: &str) -> Result<f64, String> {
    let v: f64 = tok
        .parse()
        .map_err(|_| format!("import_plc: invalid float '{tok}' in {ctx}"))?;
    if !v.is_finite() {
        return Err(format!("import_plc: non-finite float '{tok}' in {ctx}"));
    }
    Ok(v)
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn normalize_point(p: [f64; 3], unit_scale: f64, up_axis: UpAxis) -> Result<[f64; 3], String> {
    let sx = p[0] * unit_scale;
    let sy = p[1] * unit_scale;
    let sz = p[2] * unit_scale;
    let q = match up_axis {
        UpAxis::Z => [sx, sy, sz],
        // Right-handed orthonormal +Y -> +Z: (x, -z, y), det = +1.
        UpAxis::Y => [sx, -sz, sy],
        // Right-handed orthonormal +X -> +Z: (y, z, x), det = +1.
        UpAxis::X => [sy, sz, sx],
    };
    if !q[0].is_finite() || !q[1].is_finite() || !q[2].is_finite() {
        return Err("import_plc: coordinate overflows finite f64 after unit_scale".into());
    }
    Ok(q)
}

fn compute_bbox_bounds(points: impl IntoIterator<Item = [f64; 3]>) -> ([f64; 3], [f64; 3], f64) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut any = false;
    for p in points {
        any = true;
        for k in 0..3 {
            if p[k] < lo[k] {
                lo[k] = p[k];
            }
            if p[k] > hi[k] {
                hi[k] = p[k];
            }
        }
    }
    if !any {
        return ([0.0; 3], [0.0; 3], 0.0);
    }
    let dx = hi[0] - lo[0];
    let dy = hi[1] - lo[1];
    let dz = hi[2] - lo[2];
    let diag = (dx * dx + dy * dy + dz * dz).sqrt();
    (lo, hi, diag)
}

fn tri_unit_normal(verts: &[[f64; 3]], v: [u32; 3]) -> Option<[f64; 3]> {
    let a = verts[v[0] as usize];
    let b = verts[v[1] as usize];
    let c = verts[v[2] as usize];
    let n = cross3(sub3(b, a), sub3(c, a));
    let l = dot3(n, n).sqrt();
    (l > 0.0 && l.is_finite()).then_some([n[0] / l, n[1] / l, n[2] / l])
}

#[inline]
fn is_degenerate_tri(verts: &[[f64; 3]], v: [u32; 3]) -> bool {
    if v[0] == v[1] || v[1] == v[2] || v[2] == v[0] {
        return true;
    }
    let a = verts[v[0] as usize];
    let b = verts[v[1] as usize];
    let c = verts[v[2] as usize];
    let ab = sub3(b, a);
    let ac = sub3(c, a);
    let bc = sub3(c, b);
    let cross_sq = dot3(cross3(ab, ac), cross3(ab, ac));
    let max_edge_sq = dot3(ab, ab).max(dot3(ac, ac)).max(dot3(bc, bc));
    if !cross_sq.is_finite() || !max_edge_sq.is_finite() || max_edge_sq <= 0.0 {
        return true;
    }
    // Scale-invariant area check: |cross| / max_edge^2 <= 1e-13.
    cross_sq <= 1e-26 * max_edge_sq * max_edge_sq
}

#[inline]
fn directed_edge_sign(v: [u32; 3], u: u32, w: u32) -> i8 {
    if (v[0] == u && v[1] == w) || (v[1] == u && v[2] == w) || (v[2] == u && v[0] == w) {
        1
    } else if (v[0] == w && v[1] == u) || (v[1] == w && v[2] == u) || (v[2] == w && v[0] == u) {
        -1
    } else {
        0
    }
}

fn ray_triangle_hit_count(
    orig: [f64; 3],
    dir: [f64; 3],
    a: [f64; 3],
    b: [f64; 3],
    c: [f64; 3],
) -> bool {
    let e1 = sub3(b, a);
    let e2 = sub3(c, a);
    let pvec = cross3(dir, e2);
    let det = dot3(e1, pvec);
    if det.abs() <= 1e-30 {
        return false;
    }
    let inv_det = 1.0 / det;
    let tvec = sub3(orig, a);
    let u = dot3(tvec, pvec) * inv_det;
    if !(0.0..=1.0).contains(&u) {
        return false;
    }
    let qvec = cross3(tvec, e1);
    let v = dot3(dir, qvec) * inv_det;
    if v < 0.0 || u + v > 1.0 {
        return false;
    }
    let t = dot3(e2, qvec) * inv_det;
    t > 0.0 && t.is_finite()
}

fn signed_volume6_shifted(verts: &[[f64; 3]], tris: &[PlcTri3], origin: [f64; 3]) -> f64 {
    tris.iter()
        .map(|t| {
            let p0 = sub3(verts[t.v[0] as usize], origin);
            let p1 = sub3(verts[t.v[1] as usize], origin);
            let p2 = sub3(verts[t.v[2] as usize], origin);
            dot3(p0, cross3(p1, p2))
        })
        .sum()
}

/// Checks watertightness of a single closed solid's triangle set (`tris`), repairs consistent
/// manifold winding per shell, and ensures positive signed volume (`vol > 0`, outward normals).
fn check_watertight_and_orient_solid(
    verts: &[[f64; 3]],
    tris: &mut Vec<PlcTri3>,
    diag: f64,
    require_watertight: bool,
) -> Result<(), String> {
    if tris.is_empty() {
        return Err("import_plc: solid contains 0 non-degenerate triangles".into());
    }

    // Deduplicate identical undirected vertex triples within the same solid.
    let mut seen_tri_keys: BTreeSet<[u32; 3]> = BTreeSet::new();
    tris.retain(|t| {
        if is_degenerate_tri(verts, t.v) {
            return false;
        }
        let mut k = t.v;
        k.sort_unstable();
        seen_tri_keys.insert(k)
    });
    if tris.is_empty() {
        return Err("import_plc: solid contains only degenerate zero-area triangles".into());
    }

    let mut edge_tris: BTreeMap<[u32; 2], Vec<usize>> = BTreeMap::new();
    for (ti, t) in tris.iter().enumerate() {
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            let ek = [t.v[i].min(t.v[j]), t.v[i].max(t.v[j])];
            edge_tris.entry(ek).or_default().push(ti);
        }
    }

    let mut boundary_edges = 0usize;
    let mut nonmanifold_edges = 0usize;
    let mut example_bad: Option<([u32; 2], usize)> = None;
    for (&ek, ts) in &edge_tris {
        if ts.len() == 1 {
            boundary_edges += 1;
            example_bad.get_or_insert((ek, ts.len()));
        } else if ts.len() != 2 {
            nonmanifold_edges += 1;
            example_bad.get_or_insert((ek, ts.len()));
        }
    }

    if (boundary_edges > 0 || nonmanifold_edges > 0) && require_watertight {
        let (ek, deg) = example_bad.unwrap();
        return Err(format!(
            "import_plc: surface mesh is not watertight (boundary_edges={boundary_edges}, nonmanifold_edges={nonmanifold_edges}, example edge ({}, {}) has {deg} incident triangles)",
            ek[0], ek[1]
        ));
    }

    // Group triangles into edge-connected closed shells (only across 2-manifold edges).
    let n = tris.len();
    let mut shell_of = vec![usize::MAX; n];
    let mut shells: Vec<Vec<usize>> = Vec::new();
    let mut tri_neighbors: Vec<Vec<(usize, [u32; 2])>> = vec![Vec::new(); n];
    for (&ek, ts) in &edge_tris {
        if ts.len() == 2 {
            let a = ts[0];
            let b = ts[1];
            tri_neighbors[a].push((b, ek));
            tri_neighbors[b].push((a, ek));
        }
    }

    for start in 0..n {
        if shell_of[start] != usize::MAX {
            continue;
        }
        let sid = shells.len();
        let mut comp = Vec::new();
        let mut q = VecDeque::new();
        shell_of[start] = sid;
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            comp.push(u);
            for &(v, _) in &tri_neighbors[u] {
                if shell_of[v] == usize::MAX {
                    shell_of[v] = sid;
                    q.push_back(v);
                }
            }
        }
        shells.push(comp);
    }

    // Orient each shell consistently via edge-BFS, then ensure positive signed volume.
    let mut shell_centroids: Vec<[f64; 3]> = Vec::with_capacity(shells.len());
    let vol_eps = 1e-18 * diag.powi(3);
    for comp in &shells {
        // BFS consistent orientation within the shell.
        let mut visited: BTreeMap<usize, bool> = BTreeMap::new();
        let mut q = VecDeque::new();
        let root = comp[0];
        visited.insert(root, true);
        q.push_back(root);
        while let Some(cur) = q.pop_front() {
            let tv_cur = tris[cur].v;
            for &(nbr, ek) in &tri_neighbors[cur] {
                let d_cur = directed_edge_sign(tv_cur, ek[0], ek[1]);
                let d_nbr = directed_edge_sign(tris[nbr].v, ek[0], ek[1]);
                let must_flip = d_cur != 0 && d_cur == d_nbr;
                if let Some(&already) = visited.get(&nbr) {
                    if must_flip && require_watertight {
                        return Err(format!(
                            "import_plc: surface shell is non-orientable across edge ({}, {})",
                            ek[0], ek[1]
                        ));
                    }
                    let _ = already;
                } else {
                    if must_flip {
                        tris[nbr].v.swap(1, 2);
                    }
                    visited.insert(nbr, true);
                    q.push_back(nbr);
                }
            }
        }

        // Shift by shell centroid so signed volume stays accurate even far from origin.
        let mut c = [0.0; 3];
        for &ti in comp {
            let v = tris[ti].v;
            for k in 0..3 {
                c[k] +=
                    (verts[v[0] as usize][k] + verts[v[1] as usize][k] + verts[v[2] as usize][k])
                        / 3.0;
            }
        }
        let inv_n = 1.0 / (comp.len() as f64);
        c = [c[0] * inv_n, c[1] * inv_n, c[2] * inv_n];
        shell_centroids.push(c);

        if require_watertight {
            let vol6: f64 = comp
                .iter()
                .map(|&ti| {
                    let v = tris[ti].v;
                    let p0 = sub3(verts[v[0] as usize], c);
                    let p1 = sub3(verts[v[1] as usize], c);
                    let p2 = sub3(verts[v[2] as usize], c);
                    dot3(p0, cross3(p1, p2))
                })
                .sum();
            if vol6.abs() <= vol_eps {
                return Err("import_plc: closed surface shell has zero signed volume".into());
            }
            if vol6 < 0.0 {
                for &ti in comp {
                    tris[ti].v.swap(1, 2);
                }
            }
        }
    }

    // For multi-shell solids, orient nested internal cavity shells inward so net solid volume > 0.
    if require_watertight && shells.len() > 1 {
        let ray_dir = [0.618_033_988_7, 0.531_736_155_2, 0.579_114_721_9];
        let mut is_cavity = vec![false; shells.len()];
        for (si, comp) in shells.iter().enumerate() {
            let first_tri = tris[comp[0]].v;
            let test_pt = [
                (verts[first_tri[0] as usize][0]
                    + verts[first_tri[1] as usize][0]
                    + verts[first_tri[2] as usize][0])
                    / 3.0,
                (verts[first_tri[0] as usize][1]
                    + verts[first_tri[1] as usize][1]
                    + verts[first_tri[2] as usize][1])
                    / 3.0,
                (verts[first_tri[0] as usize][2]
                    + verts[first_tri[1] as usize][2]
                    + verts[first_tri[2] as usize][2])
                    / 3.0,
            ];
            let mut depth = 0usize;
            for (sj, other) in shells.iter().enumerate() {
                if sj == si {
                    continue;
                }
                let mut hits = 0usize;
                for &ti in other {
                    let v = tris[ti].v;
                    if ray_triangle_hit_count(
                        test_pt,
                        ray_dir,
                        verts[v[0] as usize],
                        verts[v[1] as usize],
                        verts[v[2] as usize],
                    ) {
                        hits += 1;
                    }
                }
                if hits % 2 == 1 {
                    depth += 1;
                }
            }
            if depth % 2 == 1 {
                is_cavity[si] = true;
            }
        }
        for (si, &cavity) in is_cavity.iter().enumerate() {
            if cavity {
                for &ti in &shells[si] {
                    tris[ti].v.swap(1, 2);
                }
            }
        }
        let ref_pt = shell_centroids[0];
        let net_vol6 = signed_volume6_shifted(verts, tris, ref_pt);
        if net_vol6 <= vol_eps {
            return Err(
                "import_plc: net solid signed volume is non-positive after shell orientation"
                    .into(),
            );
        }
    }

    Ok(())
}

/// Automatically segments unlabeled STL surface triangles into deterministic `FaceId`s by
/// connected components across 2-manifold edges whose oriented dihedral angle < `crease_angle_deg`.
fn segment_faces_by_dihedral(plc: &mut PlcInput3, crease_angle_deg: f64) {
    let cos_thresh = crease_angle_deg.to_radians().cos();
    let n = plc.tris.len();
    if n == 0 {
        return;
    }

    let normals: Vec<Option<[f64; 3]>> = plc
        .tris
        .iter()
        .map(|t| tri_unit_normal(&plc.verts, t.v))
        .collect();

    let mut edge_tris: BTreeMap<[u32; 2], Vec<usize>> = BTreeMap::new();
    for (ti, t) in plc.tris.iter().enumerate() {
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            let ek = [t.v[i].min(t.v[j]), t.v[i].max(t.v[j])];
            edge_tris.entry(ek).or_default().push(ti);
        }
    }

    let mut smooth_adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for ts in edge_tris.values() {
        if ts.len() != 2 {
            continue;
        }
        let a = ts[0];
        let b = ts[1];
        let ta = plc.tris[a];
        let tb = plc.tris[b];
        if ta.is_sheet != tb.is_sheet
            || (ta.region_neg, ta.region_pos) != (tb.region_neg, tb.region_pos)
        {
            continue;
        }
        if let (Some(na), Some(nb)) = (normals[a], normals[b]) {
            if dot3(na, nb) >= cos_thresh {
                smooth_adj[a].push(b);
                smooth_adj[b].push(a);
            }
        }
    }
    for adj in &mut smooth_adj {
        adj.sort_unstable();
        adj.dedup();
    }

    let mut visited = vec![false; n];
    let mut next_fid = 0u32;
    for start in 0..n {
        if visited[start] {
            continue;
        }
        let fid = next_fid;
        next_fid += 1;
        let mut q = VecDeque::new();
        visited[start] = true;
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            plc.tris[u].face_id = fid;
            plc.tris[u].surface_id = fid;
            for &v in &smooth_adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    q.push_back(v);
                }
            }
        }
    }
}

/// Populates crease edges (edges separating different `face_id`s or exceeding `crease_angle_deg`)
/// and corner vertices (vertices incident to >= 3 crease edges) deterministically.
fn populate_creases_and_corners(plc: &mut PlcInput3, crease_angle_deg: f64) {
    let cos_thresh = crease_angle_deg.to_radians().cos();
    let mut edge_tris: BTreeMap<[u32; 2], Vec<usize>> = BTreeMap::new();
    for (ti, t) in plc.tris.iter().enumerate() {
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            let ek = [t.v[i].min(t.v[j]), t.v[i].max(t.v[j])];
            edge_tris.entry(ek).or_default().push(ti);
        }
    }
    let mut crease_deg: BTreeMap<u32, usize> = BTreeMap::new();
    let mut next_cid = 0u32;
    for (ek, ts) in edge_tris {
        let is_crease = if ts.len() != 2 {
            true
        } else {
            let t0 = plc.tris[ts[0]];
            let t1 = plc.tris[ts[1]];
            if t0.face_id != t1.face_id {
                true
            } else if let (Some(n0), Some(n1)) = (
                tri_unit_normal(&plc.verts, t0.v),
                tri_unit_normal(&plc.verts, t1.v),
            ) {
                let d = if (t0.region_neg, t0.region_pos) == (t1.region_pos, t1.region_neg)
                    && t0.region_pos != t0.region_neg
                {
                    -dot3(n0, n1)
                } else {
                    dot3(n0, n1)
                };
                d < cos_thresh
            } else {
                false
            }
        };
        if is_crease {
            plc.creases.push(PlcCrease3 {
                v: ek,
                crease_id: next_cid,
                is_periodic_twin: None,
            });
            next_cid += 1;
            *crease_deg.entry(ek[0]).or_insert(0) += 1;
            *crease_deg.entry(ek[1]).or_insert(0) += 1;
        }
    }
    let mut next_corner = 0u32;
    for (v, deg) in crease_deg {
        if deg >= 3 {
            plc.corners.push(PlcCorner3 {
                v,
                corner_id: next_corner,
                p_exact: plc.verts[v as usize],
            });
            next_corner += 1;
        }
    }
}

/// Drops unused vertices (e.g. interior tet nodes from a combined volume+surface mesh) and remaps
/// triangle, crease, and corner indices deterministically.
fn compact_unused_vertices(plc: &mut PlcInput3) {
    let mut used = vec![false; plc.verts.len()];
    for t in &plc.tris {
        for &vi in &t.v {
            if let Some(slot) = used.get_mut(vi as usize) {
                *slot = true;
            }
        }
    }
    if used.iter().all(|&u| u) {
        return;
    }
    let mut remap = vec![u32::MAX; plc.verts.len()];
    let mut new_verts = Vec::with_capacity(plc.verts.len());
    for (old_idx, &keep) in used.iter().enumerate() {
        if keep {
            remap[old_idx] = new_verts.len() as u32;
            new_verts.push(plc.verts[old_idx]);
        }
    }
    plc.verts = new_verts;
    for t in &mut plc.tris {
        t.v = [
            remap[t.v[0] as usize],
            remap[t.v[1] as usize],
            remap[t.v[2] as usize],
        ];
    }
    plc.creases.retain_mut(|c| {
        let a = remap.get(c.v[0] as usize).copied().unwrap_or(u32::MAX);
        let b = remap.get(c.v[1] as usize).copied().unwrap_or(u32::MAX);
        if a != u32::MAX && b != u32::MAX && a != b {
            c.v = [a, b];
            true
        } else {
            false
        }
    });
    plc.corners.retain_mut(|c| {
        let a = remap.get(c.v as usize).copied().unwrap_or(u32::MAX);
        if a != u32::MAX {
            c.v = a;
            c.p_exact = plc.verts[a as usize];
            true
        } else {
            false
        }
    });
}

/// Consistently splits a 4-vertex quad `[a, b, c, d]` along a canonical vertex-index diagonal
/// (`min_pair(a, c) < min_pair(b, d)`) so adjacent surfaces match deterministically.
#[inline]
fn split_quad_consistent(q: [u32; 4]) -> [[u32; 3]; 2] {
    let diag_ac = (q[0].min(q[2]), q[0].max(q[2]));
    let diag_bd = (q[1].min(q[3]), q[1].max(q[3]));
    if diag_ac <= diag_bd {
        [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]
    } else {
        [[q[1], q[2], q[3]], [q[1], q[3], q[0]]]
    }
}

/// Extracts outward-oriented boundary and multi-region interface triangles from tetrahedra when a
/// `.msh` file provides volume tetrahedra without explicit surface facets.
fn extract_boundary_from_tets(
    verts: &[[f64; 3]],
    tets: &[([u32; 4], u32)],
    max_triangles: usize,
) -> Result<Vec<PlcTri3>, String> {
    if tets.is_empty() {
        return Err(
            "import_plc(.msh): mesh has neither surface triangles nor volume tetrahedra".into(),
        );
    }
    // Map arbitrary non-negative volume tags cleanly to compact 0-based region indices.
    let mut reg_map: BTreeMap<u32, u32> = BTreeMap::new();
    for &(_, raw_reg) in tets {
        let next = reg_map.len() as u32;
        reg_map.entry(raw_reg).or_insert(next);
    }

    type FaceRec = (u32, [u32; 3], u32);
    let mut face_map: BTreeMap<[u32; 3], Vec<FaceRec>> = BTreeMap::new();
    for &(mut tet, raw_reg) in tets {
        let reg = reg_map[&raw_reg];
        let a = verts[tet[0] as usize];
        let b = verts[tet[1] as usize];
        let c = verts[tet[2] as usize];
        let d = verts[tet[3] as usize];
        let det = dot3(sub3(b, a), cross3(sub3(c, a), sub3(d, a)));
        if det < 0.0 {
            tet.swap(1, 2);
        }
        // Outward-facing triangles for positive tet [0, 1, 2, 3].
        let faces = [
            [tet[0], tet[2], tet[1]],
            [tet[0], tet[1], tet[3]],
            [tet[1], tet[2], tet[3]],
            [tet[2], tet[0], tet[3]],
        ];
        for f in faces {
            if is_degenerate_tri(verts, f) {
                continue;
            }
            let mut key = f;
            key.sort_unstable();
            face_map.entry(key).or_default().push((reg, f, raw_reg));
        }
    }

    let mut tris = Vec::new();
    for (_key, owners) in face_map {
        match owners.as_slice() {
            [(reg, f, fid)] => {
                if tris.len() >= max_triangles {
                    return Err(format!(
                        "import_plc(.msh): boundary triangle count exceeds max_triangles {max_triangles}"
                    ));
                }
                tris.push(PlcTri3 {
                    v: *f,
                    face_id: *fid,
                    surface_id: *fid,
                    region_pos: None,
                    region_neg: Some(*reg),
                    is_sheet: false,
                });
            }
            [(r0, f0, fid0), (r1, _f1, _fid1)] => {
                if r0 != r1 {
                    if tris.len() >= max_triangles {
                        return Err(format!(
                            "import_plc(.msh): boundary triangle count exceeds max_triangles {max_triangles}"
                        ));
                    }
                    tris.push(PlcTri3 {
                        v: *f0,
                        face_id: *fid0,
                        surface_id: *fid0,
                        region_pos: Some(*r1),
                        region_neg: Some(*r0),
                        is_sheet: false,
                    });
                }
            }
            _ => {
                return Err("import_plc(.msh): non-manifold tetrahedron face encountered during boundary extraction".into());
            }
        }
    }
    Ok(tris)
}

#[inline]
fn msh_element_node_count(etype: u32) -> Result<usize, String> {
    match etype {
        15 => Ok(1),
        1 => Ok(2),
        2 => Ok(3),
        3 | 4 => Ok(4),
        5 => Ok(8),
        6 => Ok(6),
        7 => Ok(5),
        8 => Ok(3),
        9 => Ok(6),
        10 => Ok(9),
        11 => Ok(10),
        12 => Ok(27),
        13 => Ok(18),
        14 => Ok(14),
        16 => Ok(8),
        17 => Ok(20),
        18 => Ok(15),
        19 => Ok(13),
        other => Err(format!(
            "import_plc(.msh): unsupported Gmsh element type {other}"
        )),
    }
}

/// Applies unit scaling, axis rotation, unused-vertex compaction, watertight verification,
/// consistent shell outward orientation, and automatic crease fallback to MSH/OBJ meshes.
fn finalize_indexed_plc(
    mut plc: PlcInput3,
    unit_scale: f64,
    opts: &ImportPlcOptions,
) -> Result<PlcInput3, String> {
    for p in &mut plc.verts {
        *p = normalize_point(*p, unit_scale, opts.up_axis)?;
    }
    compact_unused_vertices(&mut plc);
    let (_, _, diag) = compute_bbox_bounds(plc.verts.iter().copied());
    if !diag.is_finite() || diag <= 0.0 {
        return Err("import_plc: bounding box has zero extent or non-finite coordinates".into());
    }
    for c in &mut plc.corners {
        c.p_exact = plc.verts[c.v as usize];
    }

    // Group triangles by region_neg when watertightness / shell orientation is enforced.
    let mut regions: BTreeMap<Option<u32>, Vec<PlcTri3>> = BTreeMap::new();
    for t in plc.tris.drain(..) {
        if t.region_pos.is_some() && t.region_neg.is_some() {
            // Multi-region interface (e.g., from tet-only boundary extraction): already exact.
            regions.entry(Some(u32::MAX)).or_default().push(t);
        } else {
            regions.entry(t.region_neg).or_default().push(t);
        }
    }

    if regions.contains_key(&Some(u32::MAX)) {
        // Tet-extracted multi-region boundary: verify per-region closure if requested.
        let mut all_tris = Vec::new();
        for group in regions.into_values() {
            all_tris.extend(group);
        }
        if opts.require_watertight {
            let mut per_reg: BTreeMap<u32, Vec<PlcTri3>> = BTreeMap::new();
            for &t in &all_tris {
                if let Some(r) = t.region_neg {
                    per_reg.entry(r).or_default().push(t);
                }
                if let Some(r) = t.region_pos {
                    let mut flipped = t;
                    flipped.v.swap(1, 2);
                    per_reg.entry(r).or_default().push(flipped);
                }
            }
            for (_r, mut rtris) in per_reg {
                check_watertight_and_orient_solid(&plc.verts, &mut rtris, diag, true)?;
            }
        }
        plc.tris = all_tris;
    } else {
        for (_reg, mut group) in regions {
            check_watertight_and_orient_solid(
                &plc.verts,
                &mut group,
                diag,
                opts.require_watertight,
            )?;
            plc.tris.extend(group);
        }
    }

    if plc.verts.len() < 4 || plc.tris.is_empty() {
        return Err("import_plc: imported mesh has fewer than 4 vertices or 0 triangles".into());
    }
    if plc.creases.is_empty() {
        populate_creases_and_corners(&mut plc, opts.crease_angle_deg);
    }
    Ok(plc)
}

// ============================================================================
// 1. Gmsh `.msh` v4.1 ASCII & Binary Importers
// ============================================================================

fn next_nonempty<'a>(
    it: &mut std::iter::Enumerate<std::str::Lines<'a>>,
) -> Option<(usize, &'a str)> {
    for (ln, raw) in it.by_ref() {
        let s = raw.trim();
        if !s.is_empty() {
            return Some((ln + 1, s));
        }
    }
    None
}

/// Auto-detects ASCII vs binary Gmsh `.msh` v4.1 from raw bytes and parses into [`PlcInput3`].
pub fn parse_msh_v4_bytes(bytes: &[u8], opts: &ImportPlcOptions) -> Result<PlcInput3, String> {
    let _ = validate_opts_bytes(bytes.len(), opts)?;
    // Inspect initial ASCII header up to first 4 KiB to determine `file_type`.
    let probe_len = bytes.len().min(4096);
    let probe = &bytes[..probe_len];
    let mut off = 0usize;
    while off < probe.len() && probe[off].is_ascii_whitespace() {
        off += 1;
    }
    let read_hdr_line = |start: &mut usize| -> Result<String, String> {
        if *start >= probe.len() {
            return Err("import_plc(.msh): truncated $MeshFormat header".into());
        }
        let end = probe[*start..]
            .iter()
            .position(|&b| b == b'\n')
            .map(|rel| *start + rel)
            .ok_or_else(|| "import_plc(.msh): unterminated header line".to_string())?;
        let line_bytes = &probe[*start..end];
        *start = end + 1;
        let line = std::str::from_utf8(line_bytes)
            .map_err(|_| "import_plc(.msh): non-UTF8 text in $MeshFormat header")?;
        Ok(line.trim().to_string())
    };
    let s1 = read_hdr_line(&mut off)?;
    if s1 != "$MeshFormat" {
        return Err(format!(
            "import_plc(.msh): expected $MeshFormat at start of file, got '{s1}'"
        ));
    }
    let fmt_line = read_hdr_line(&mut off)?;
    let parts: Vec<&str> = fmt_line.split_whitespace().collect();
    if parts.len() < 3 {
        return Err("import_plc(.msh): malformed $MeshFormat line".into());
    }
    let file_type: i32 = parts[1]
        .parse()
        .map_err(|_| "import_plc(.msh): invalid file_type in $MeshFormat".to_string())?;
    match file_type {
        0 => {
            let text = std::str::from_utf8(bytes)
                .map_err(|_| "import_plc(.msh): ASCII MSH file contains invalid UTF-8")?;
            parse_msh_v4_ascii(text, opts)
        }
        1 => parse_msh_v4_binary(bytes, opts),
        other => Err(format!(
            "import_plc(.msh): unsupported MSH file_type {other} (expected 0 or 1)"
        )),
    }
}

/// Parses a Gmsh `.msh` v4.1 ASCII surface/volume mesh into [`PlcInput3`].
///
/// Supports `$MeshFormat`, `$PhysicalNames`, `$Entities`, `$Nodes`, and `$Elements` (type `15`
/// corners, type `1` crease segments, type `2` triangles, type `3` consistently split quads, and
/// type `4` tetrahedra ignored when surface facets are present or boundary-extracted otherwise).
pub fn parse_msh_v4_ascii(src: &str, opts: &ImportPlcOptions) -> Result<PlcInput3, String> {
    let unit_scale = validate_opts(src, opts)?;
    let mut lines = src.lines().enumerate();

    let mut seen_format = false;
    let mut seen_nodes = false;
    let mut seen_elements = false;

    let mut entity_phys: BTreeMap<(u32, i64), u32> = BTreeMap::new();
    let mut node_map: BTreeMap<u64, u32> = BTreeMap::new();
    let mut verts: Vec<[f64; 3]> = Vec::new();
    let mut tris: Vec<PlcTri3> = Vec::new();
    let mut tets: Vec<([u32; 4], u32)> = Vec::new();
    let mut creases: Vec<PlcCrease3> = Vec::new();
    let mut corners: Vec<PlcCorner3> = Vec::new();
    let elem_cap = opts.max_triangles.saturating_add(opts.max_vertices);

    while let Some((ln, header)) = next_nonempty(&mut lines) {
        match header {
            "$MeshFormat" => {
                let (fln, fmt_line) = next_nonempty(&mut lines)
                    .ok_or("import_plc(.msh): truncated $MeshFormat section")?;
                let parts: Vec<&str> = fmt_line.split_whitespace().collect();
                if parts.len() < 3 {
                    return Err(format!(
                        "import_plc(.msh): malformed $MeshFormat at line {fln}"
                    ));
                }
                let ver: f64 = parse_finite_f64(parts[0], "$MeshFormat version")?;
                let file_type: i32 = parts[1]
                    .parse()
                    .map_err(|_| format!("import_plc(.msh): invalid file_type at line {fln}"))?;
                let data_size: usize = parts[2]
                    .parse()
                    .map_err(|_| format!("import_plc(.msh): invalid data_size at line {fln}"))?;
                if (ver - 4.1).abs() > 1e-3 {
                    return Err(format!(
                        "import_plc(.msh): unsupported MSH version {ver} (expected 4.1)"
                    ));
                }
                if file_type != 0 {
                    return Err(
                        "import_plc(.msh): only ASCII MSH v4.1 (file_type == 0) is supported by parse_msh_v4_ascii (use parse_msh_v4_bytes for binary)"
                            .into(),
                    );
                }
                if data_size != 8 && data_size != 4 {
                    return Err(format!(
                        "import_plc(.msh): unsupported data_size {data_size}"
                    ));
                }
                let (_, end) =
                    next_nonempty(&mut lines).ok_or("import_plc(.msh): missing $EndMeshFormat")?;
                if end != "$EndMeshFormat" {
                    return Err(format!(
                        "import_plc(.msh): expected $EndMeshFormat, got '{end}'"
                    ));
                }
                seen_format = true;
            }
            "$Entities" => {
                let (eln, counts_line) = next_nonempty(&mut lines)
                    .ok_or("import_plc(.msh): truncated $Entities header")?;
                let cparts: Vec<usize> = counts_line
                    .split_whitespace()
                    .map(|s| {
                        s.parse::<usize>().map_err(|_| {
                            format!("import_plc(.msh): bad $Entities count at line {eln}")
                        })
                    })
                    .collect::<Result<_, _>>()?;
                if cparts.len() < 4 {
                    return Err(format!(
                        "import_plc(.msh): expected 4 entity counts at line {eln}"
                    ));
                }
                let total_ent = cparts[0]
                    .saturating_add(cparts[1])
                    .saturating_add(cparts[2])
                    .saturating_add(cparts[3]);
                if total_ent > elem_cap {
                    return Err(format!(
                        "import_plc(.msh): excessive $Entities count {total_ent}"
                    ));
                }
                for (dim, &cnt) in cparts[..4].iter().enumerate() {
                    let phys_col = if dim == 0 { 4 } else { 7 };
                    for _ in 0..cnt {
                        let (lno, line) = next_nonempty(&mut lines)
                            .ok_or("import_plc(.msh): truncated $Entities body")?;
                        let toks: Vec<&str> = line.split_whitespace().collect();
                        if toks.len() <= phys_col {
                            return Err(format!("import_plc(.msh): malformed entity line {lno}"));
                        }
                        let etag: i64 = toks[0].parse().map_err(|_| {
                            format!("import_plc(.msh): bad entity tag at line {lno}")
                        })?;
                        let nphys: usize = toks[phys_col].parse().map_err(|_| {
                            format!("import_plc(.msh): bad physical tag count at line {lno}")
                        })?;
                        if nphys > 0 && toks.len() > phys_col + 1 {
                            let ptag: i64 = toks[phys_col + 1].parse().map_err(|_| {
                                format!("import_plc(.msh): bad physical tag at line {lno}")
                            })?;
                            if ptag >= 0 {
                                entity_phys.insert((dim as u32, etag), ptag as u32);
                            }
                        }
                    }
                }
                let (_, end) =
                    next_nonempty(&mut lines).ok_or("import_plc(.msh): missing $EndEntities")?;
                if end != "$EndEntities" {
                    return Err(format!(
                        "import_plc(.msh): expected $EndEntities, got '{end}'"
                    ));
                }
            }
            "$Nodes" => {
                let (nln, hdr) =
                    next_nonempty(&mut lines).ok_or("import_plc(.msh): truncated $Nodes header")?;
                let hparts: Vec<u64> = hdr
                    .split_whitespace()
                    .map(|s| {
                        s.parse::<u64>().map_err(|_| {
                            format!("import_plc(.msh): bad $Nodes header at line {nln}")
                        })
                    })
                    .collect::<Result<_, _>>()?;
                if hparts.len() < 4 {
                    return Err(format!(
                        "import_plc(.msh): expected 4 integers in $Nodes header at line {nln}"
                    ));
                }
                let num_blocks = usize::try_from(hparts[0])
                    .map_err(|_| format!("import_plc(.msh): block count overflow at line {nln}"))?;
                let num_nodes = usize::try_from(hparts[1])
                    .map_err(|_| format!("import_plc(.msh): node count overflow at line {nln}"))?;
                if num_nodes > opts.max_vertices {
                    return Err(format!(
                        "import_plc(.msh): node count {num_nodes} exceeds max_vertices {}",
                        opts.max_vertices
                    ));
                }
                if num_blocks > num_nodes.saturating_add(1024) && num_blocks > opts.max_vertices {
                    return Err(format!(
                        "import_plc(.msh): excessive $Nodes block count {num_blocks}"
                    ));
                }
                verts.reserve(num_nodes.min(65_536));
                for _ in 0..num_blocks {
                    let (bln, bhdr) = next_nonempty(&mut lines)
                        .ok_or("import_plc(.msh): truncated $Nodes block header")?;
                    let btoks: Vec<&str> = bhdr.split_whitespace().collect();
                    if btoks.len() < 4 {
                        return Err(format!(
                            "import_plc(.msh): malformed $Nodes block header at line {bln}"
                        ));
                    }
                    let _parametric: i32 = btoks[2].parse().map_err(|_| {
                        format!("import_plc(.msh): bad parametric flag at line {bln}")
                    })?;
                    let count: usize = btoks[3].parse().map_err(|_| {
                        format!("import_plc(.msh): bad node block count at line {bln}")
                    })?;
                    if verts.len().saturating_add(count) > opts.max_vertices {
                        return Err(format!(
                            "import_plc(.msh): cumulative nodes exceed max_vertices {}",
                            opts.max_vertices
                        ));
                    }
                    let mut tags = Vec::with_capacity(count);
                    for _ in 0..count {
                        let (tln, tline) = next_nonempty(&mut lines)
                            .ok_or("import_plc(.msh): truncated node tags")?;
                        let tag: u64 = tline.parse().map_err(|_| {
                            format!("import_plc(.msh): bad node tag '{tline}' at line {tln}")
                        })?;
                        tags.push(tag);
                    }
                    for tag in tags {
                        let (cln, cline) = next_nonempty(&mut lines)
                            .ok_or("import_plc(.msh): truncated node coordinates")?;
                        let ctoks: Vec<&str> = cline.split_whitespace().collect();
                        if ctoks.len() < 3 {
                            return Err(format!("import_plc(.msh): expected x y z at line {cln}"));
                        }
                        let x = parse_finite_f64(ctoks[0], "$Nodes x")?;
                        let y = parse_finite_f64(ctoks[1], "$Nodes y")?;
                        let z = parse_finite_f64(ctoks[2], "$Nodes z")?;
                        let vid = verts.len() as u32;
                        if node_map.insert(tag, vid).is_some() {
                            return Err(format!(
                                "import_plc(.msh): duplicate node tag {tag} at line {cln}"
                            ));
                        }
                        verts.push([x, y, z]);
                    }
                }
                let (_, end) =
                    next_nonempty(&mut lines).ok_or("import_plc(.msh): missing $EndNodes")?;
                if end != "$EndNodes" {
                    return Err(format!("import_plc(.msh): expected $EndNodes, got '{end}'"));
                }
                seen_nodes = true;
            }
            "$Elements" => {
                let (eln, hdr) = next_nonempty(&mut lines)
                    .ok_or("import_plc(.msh): truncated $Elements header")?;
                let hparts: Vec<u64> = hdr
                    .split_whitespace()
                    .map(|s| {
                        s.parse::<u64>().map_err(|_| {
                            format!("import_plc(.msh): bad $Elements header at line {eln}")
                        })
                    })
                    .collect::<Result<_, _>>()?;
                if hparts.len() < 4 {
                    return Err(format!(
                        "import_plc(.msh): expected 4 integers in $Elements header at line {eln}"
                    ));
                }
                let num_blocks = usize::try_from(hparts[0])
                    .map_err(|_| format!("import_plc(.msh): block count overflow at line {eln}"))?;
                let num_elems = usize::try_from(hparts[1])
                    .map_err(|_| format!("import_plc(.msh): elem count overflow at line {eln}"))?;
                if num_elems > elem_cap {
                    return Err(format!(
                        "import_plc(.msh): element count {num_elems} exceeds safety cap {elem_cap}"
                    ));
                }
                let mut seen_elem = 0usize;
                for _ in 0..num_blocks {
                    let (bln, bhdr) = next_nonempty(&mut lines)
                        .ok_or("import_plc(.msh): truncated $Elements block header")?;
                    let btoks: Vec<&str> = bhdr.split_whitespace().collect();
                    if btoks.len() < 4 {
                        return Err(format!(
                            "import_plc(.msh): malformed $Elements block header at line {bln}"
                        ));
                    }
                    let edim: u32 = btoks[0]
                        .parse()
                        .map_err(|_| format!("import_plc(.msh): bad entityDim at line {bln}"))?;
                    let etag: i64 = btoks[1]
                        .parse()
                        .map_err(|_| format!("import_plc(.msh): bad entityTag at line {bln}"))?;
                    let etype: u32 = btoks[2]
                        .parse()
                        .map_err(|_| format!("import_plc(.msh): bad elementType at line {bln}"))?;
                    let count: usize = btoks[3].parse().map_err(|_| {
                        format!("import_plc(.msh): bad element count at line {bln}")
                    })?;
                    seen_elem = seen_elem.saturating_add(count);
                    if seen_elem > elem_cap {
                        return Err(format!(
                            "import_plc(.msh): element count exceeds cap {elem_cap}"
                        ));
                    }
                    let tag_id = entity_phys
                        .get(&(edim, etag))
                        .copied()
                        .unwrap_or_else(|| etag.max(0) as u32);
                    for _ in 0..count {
                        let (rln, rline) = next_nonempty(&mut lines)
                            .ok_or("import_plc(.msh): truncated element line")?;
                        let rtoks: Vec<&str> = rline.split_whitespace().collect();
                        let lookup = |idx: usize| -> Result<u32, String> {
                            let ntag: u64 = rtoks[idx].parse().map_err(|_| {
                                format!("import_plc(.msh): bad node tag at line {rln}")
                            })?;
                            node_map.get(&ntag).copied().ok_or_else(|| {
                                format!("import_plc(.msh): unknown node tag {ntag} at line {rln}")
                            })
                        };
                        match etype {
                            15 => {
                                if rtoks.len() < 2 {
                                    return Err(format!(
                                        "import_plc(.msh): malformed point element at line {rln}"
                                    ));
                                }
                                let v = lookup(1)?;
                                corners.push(PlcCorner3 {
                                    v,
                                    corner_id: tag_id,
                                    p_exact: verts[v as usize],
                                });
                            }
                            1 => {
                                if rtoks.len() < 3 {
                                    return Err(format!(
                                        "import_plc(.msh): malformed line element at line {rln}"
                                    ));
                                }
                                let v0 = lookup(1)?;
                                let v1 = lookup(2)?;
                                if v0 != v1 {
                                    creases.push(PlcCrease3 {
                                        v: [v0, v1],
                                        crease_id: tag_id,
                                        is_periodic_twin: None,
                                    });
                                }
                            }
                            2 => {
                                if rtoks.len() < 4 {
                                    return Err(format!(
                                        "import_plc(.msh): malformed triangle element at line {rln}"
                                    ));
                                }
                                if tris.len() >= opts.max_triangles {
                                    return Err(format!(
                                        "import_plc(.msh): triangle count exceeds max_triangles {}",
                                        opts.max_triangles
                                    ));
                                }
                                let vs = [lookup(1)?, lookup(2)?, lookup(3)?];
                                if vs[0] == vs[1] || vs[1] == vs[2] || vs[2] == vs[0] {
                                    return Err(format!(
                                        "import_plc(.msh): degenerate triangle at line {rln}"
                                    ));
                                }
                                tris.push(PlcTri3 {
                                    v: vs,
                                    face_id: tag_id,
                                    surface_id: tag_id,
                                    region_pos: None,
                                    region_neg: Some(0),
                                    is_sheet: false,
                                });
                            }
                            3 => {
                                if rtoks.len() < 5 {
                                    return Err(format!(
                                        "import_plc(.msh): malformed quad element at line {rln}"
                                    ));
                                }
                                if tris.len().saturating_add(2) > opts.max_triangles {
                                    return Err(format!(
                                        "import_plc(.msh): triangle count exceeds max_triangles {}",
                                        opts.max_triangles
                                    ));
                                }
                                let qs = [lookup(1)?, lookup(2)?, lookup(3)?, lookup(4)?];
                                for tri_v in split_quad_consistent(qs) {
                                    if tri_v[0] == tri_v[1]
                                        || tri_v[1] == tri_v[2]
                                        || tri_v[2] == tri_v[0]
                                    {
                                        continue;
                                    }
                                    tris.push(PlcTri3 {
                                        v: tri_v,
                                        face_id: tag_id,
                                        surface_id: tag_id,
                                        region_pos: None,
                                        region_neg: Some(0),
                                        is_sheet: false,
                                    });
                                }
                            }
                            4 => {
                                if rtoks.len() < 5 {
                                    return Err(format!(
                                        "import_plc(.msh): malformed tet element at line {rln}"
                                    ));
                                }
                                if tets.len() < elem_cap {
                                    let ts = [lookup(1)?, lookup(2)?, lookup(3)?, lookup(4)?];
                                    tets.push((ts, tag_id));
                                }
                            }
                            _ => {}
                        }
                    }
                }
                let (_, end) =
                    next_nonempty(&mut lines).ok_or("import_plc(.msh): missing $EndElements")?;
                if end != "$EndElements" {
                    return Err(format!(
                        "import_plc(.msh): expected $EndElements, got '{end}'"
                    ));
                }
                seen_elements = true;
            }
            s if s.starts_with('$') => {
                let end_marker = format!("$End{}", &s[1..]);
                let mut closed = false;
                for (_, line) in &mut lines {
                    if line.trim() == end_marker {
                        closed = true;
                        break;
                    }
                }
                if !closed {
                    return Err(format!(
                        "import_plc(.msh): unclosed section '{s}' started at line {ln}"
                    ));
                }
            }
            other => {
                return Err(format!(
                    "import_plc(.msh): unexpected token '{other}' at line {ln}"
                ));
            }
        }
    }

    if !seen_format || !seen_nodes || !seen_elements {
        return Err(
            "import_plc(.msh): missing required $MeshFormat, $Nodes, or $Elements section".into(),
        );
    }
    if tris.is_empty() && !tets.is_empty() {
        tris = extract_boundary_from_tets(&verts, &tets, opts.max_triangles)?;
    }

    finalize_indexed_plc(
        PlcInput3 {
            verts,
            tris,
            creases,
            corners,
            ..Default::default()
        },
        unit_scale,
        opts,
    )
}

struct BinMshReader<'a> {
    bytes: &'a [u8],
    pos: usize,
    little_endian: bool,
}

impl<'a> BinMshReader<'a> {
    fn new(bytes: &'a [u8]) -> Self {
        Self {
            bytes,
            pos: 0,
            little_endian: true,
        }
    }

    #[inline]
    fn remaining(&self) -> usize {
        self.bytes.len().saturating_sub(self.pos)
    }

    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }

    fn read_line_exact_eol(&mut self) -> Result<&'a str, String> {
        if self.pos >= self.bytes.len() {
            return Err("import_plc(.msh): unexpected EOF while reading text line".into());
        }
        let start = self.pos;
        let rel_nl = self.bytes[start..]
            .iter()
            .position(|&b| b == b'\n')
            .ok_or_else(|| "import_plc(.msh): unterminated text line".to_string())?;
        let end = start + rel_nl;
        self.pos = end + 1;
        let s = std::str::from_utf8(&self.bytes[start..end])
            .map_err(|_| "import_plc(.msh): invalid UTF-8 in MSH text header".to_string())?;
        Ok(s.trim_end_matches('\r').trim())
    }

    #[inline]
    fn read_bytes(&mut self, n: usize) -> Result<&'a [u8], String> {
        let end = self
            .pos
            .checked_add(n)
            .ok_or_else(|| "import_plc(.msh): binary offset overflow".to_string())?;
        if end > self.bytes.len() {
            return Err(format!(
                "import_plc(.msh): truncated binary payload (needed {n} bytes, {} remaining)",
                self.remaining()
            ));
        }
        let slice = &self.bytes[self.pos..end];
        self.pos = end;
        Ok(slice)
    }

    #[inline]
    fn skip_bytes(&mut self, n: usize) -> Result<(), String> {
        let _ = self.read_bytes(n)?;
        Ok(())
    }

    #[inline]
    fn read_u32_raw(&mut self) -> Result<[u8; 4], String> {
        let s = self.read_bytes(4)?;
        Ok([s[0], s[1], s[2], s[3]])
    }

    #[inline]
    fn read_i32(&mut self) -> Result<i32, String> {
        let s = self.read_bytes(4)?;
        let arr = [s[0], s[1], s[2], s[3]];
        Ok(if self.little_endian {
            i32::from_le_bytes(arr)
        } else {
            i32::from_be_bytes(arr)
        })
    }

    #[inline]
    fn read_u64(&mut self) -> Result<u64, String> {
        let s = self.read_bytes(8)?;
        let arr = [s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]];
        Ok(if self.little_endian {
            u64::from_le_bytes(arr)
        } else {
            u64::from_be_bytes(arr)
        })
    }

    #[inline]
    fn read_finite_f64(&mut self, ctx: &str) -> Result<f64, String> {
        let s = self.read_bytes(8)?;
        let arr = [s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]];
        let v = if self.little_endian {
            f64::from_le_bytes(arr)
        } else {
            f64::from_be_bytes(arr)
        };
        if !v.is_finite() {
            return Err(format!("import_plc(.msh): non-finite f64 in {ctx}"));
        }
        Ok(v)
    }
}

/// Parses a Gmsh `.msh` v4.1 **binary** (`file_type == 1`, `data_size == 8`) surface/volume mesh
/// into [`PlcInput3`], validating all counts against remaining payload bytes and [`ImportPlcOptions`]
/// before allocation.
pub fn parse_msh_v4_binary(bytes: &[u8], opts: &ImportPlcOptions) -> Result<PlcInput3, String> {
    let unit_scale = validate_opts_bytes(bytes.len(), opts)?;
    let mut r = BinMshReader::new(bytes);

    let mut seen_format = false;
    let mut seen_nodes = false;
    let mut seen_elements = false;

    let mut entity_phys: BTreeMap<(u32, i64), u32> = BTreeMap::new();
    let mut node_map: BTreeMap<u64, u32> = BTreeMap::new();
    let mut verts: Vec<[f64; 3]> = Vec::new();
    let mut tris: Vec<PlcTri3> = Vec::new();
    let mut tets: Vec<([u32; 4], u32)> = Vec::new();
    let mut creases: Vec<PlcCrease3> = Vec::new();
    let mut corners: Vec<PlcCorner3> = Vec::new();
    let elem_cap = opts.max_triangles.saturating_add(opts.max_vertices);

    loop {
        r.skip_ws();
        if r.remaining() == 0 {
            break;
        }
        let header = r.read_line_exact_eol()?;
        match header {
            "$MeshFormat" => {
                let fmt_line = r.read_line_exact_eol()?;
                let parts: Vec<&str> = fmt_line.split_whitespace().collect();
                if parts.len() < 3 {
                    return Err("import_plc(.msh): malformed binary $MeshFormat".into());
                }
                let ver: f64 = parse_finite_f64(parts[0], "$MeshFormat version")?;
                let file_type: i32 = parts[1].parse().map_err(|_| {
                    "import_plc(.msh): invalid file_type in $MeshFormat".to_string()
                })?;
                let data_size: usize = parts[2].parse().map_err(|_| {
                    "import_plc(.msh): invalid data_size in $MeshFormat".to_string()
                })?;
                if (ver - 4.1).abs() > 1e-3 {
                    return Err(format!(
                        "import_plc(.msh): unsupported MSH version {ver} (expected 4.1)"
                    ));
                }
                if file_type != 1 {
                    return Err(format!(
                        "import_plc(.msh): expected binary file_type == 1, got {file_type}"
                    ));
                }
                if data_size != 8 {
                    return Err(format!(
                        "import_plc(.msh): binary MSH v4.1 requires data_size == 8, got {data_size}"
                    ));
                }
                let raw_one = r.read_u32_raw()?;
                if u32::from_le_bytes(raw_one) == 1 {
                    r.little_endian = true;
                } else if u32::from_be_bytes(raw_one) == 1 {
                    r.little_endian = false;
                } else {
                    return Err("import_plc(.msh): invalid binary $MeshFormat endianness check int (expected 1)".into());
                }
                r.skip_ws();
                let end = r.read_line_exact_eol()?;
                if end != "$EndMeshFormat" {
                    return Err(format!(
                        "import_plc(.msh): expected $EndMeshFormat, got '{end}'"
                    ));
                }
                seen_format = true;
            }
            "$PhysicalNames" => {
                let cnt_line = r.read_line_exact_eol()?;
                let count: usize = cnt_line
                    .parse()
                    .map_err(|_| "import_plc(.msh): invalid $PhysicalNames count".to_string())?;
                if count > elem_cap.min(1_000_000) {
                    return Err(format!(
                        "import_plc(.msh): excessive $PhysicalNames count {count}"
                    ));
                }
                for _ in 0..count {
                    let _ = r.read_line_exact_eol()?;
                }
                r.skip_ws();
                let end = r.read_line_exact_eol()?;
                if end != "$EndPhysicalNames" {
                    return Err(format!(
                        "import_plc(.msh): expected $EndPhysicalNames, got '{end}'"
                    ));
                }
            }
            "$Entities" => {
                let n_pts = usize::try_from(r.read_u64()?)
                    .map_err(|_| "import_plc(.msh): $Entities point count overflow".to_string())?;
                let n_crv = usize::try_from(r.read_u64()?)
                    .map_err(|_| "import_plc(.msh): $Entities curve count overflow".to_string())?;
                let n_srf = usize::try_from(r.read_u64()?).map_err(|_| {
                    "import_plc(.msh): $Entities surface count overflow".to_string()
                })?;
                let n_vol = usize::try_from(r.read_u64()?)
                    .map_err(|_| "import_plc(.msh): $Entities volume count overflow".to_string())?;
                let min_bytes_needed = n_pts
                    .checked_mul(36)
                    .and_then(|b| {
                        n_crv
                            .saturating_add(n_srf)
                            .saturating_add(n_vol)
                            .checked_mul(68)
                            .and_then(|c| b.checked_add(c))
                    })
                    .ok_or_else(|| "import_plc(.msh): $Entities count overflow".to_string())?;
                if min_bytes_needed > r.remaining() {
                    return Err("import_plc(.msh): truncated or oversized binary $Entities".into());
                }
                let total_ent = n_pts + n_crv + n_srf + n_vol;
                if total_ent > elem_cap {
                    return Err(format!(
                        "import_plc(.msh): excessive $Entities count {total_ent}"
                    ));
                }

                for _ in 0..n_pts {
                    let etag = r.read_i32()? as i64;
                    let _x = r.read_finite_f64("$Entities point x")?;
                    let _y = r.read_finite_f64("$Entities point y")?;
                    let _z = r.read_finite_f64("$Entities point z")?;
                    let nphys = usize::try_from(r.read_u64()?)
                        .map_err(|_| "import_plc(.msh): physical tag count overflow".to_string())?;
                    let pbytes = nphys.checked_mul(4).ok_or_else(|| {
                        "import_plc(.msh): physical tag byte overflow".to_string()
                    })?;
                    if pbytes > r.remaining() {
                        return Err(
                            "import_plc(.msh): truncated binary $Entities physical tags".into()
                        );
                    }
                    for i in 0..nphys {
                        let ptag = r.read_i32()?;
                        if i == 0 && ptag >= 0 {
                            entity_phys.insert((0, etag), ptag as u32);
                        }
                    }
                }

                for (dim, cnt) in [(1u32, n_crv), (2u32, n_srf), (3u32, n_vol)] {
                    for _ in 0..cnt {
                        let etag = r.read_i32()? as i64;
                        // 6 bbox f64s = 48 bytes.
                        r.skip_bytes(48)?;
                        let nphys = usize::try_from(r.read_u64()?).map_err(|_| {
                            "import_plc(.msh): physical tag count overflow".to_string()
                        })?;
                        let pbytes = nphys.checked_mul(4).ok_or_else(|| {
                            "import_plc(.msh): physical tag byte overflow".to_string()
                        })?;
                        if pbytes > r.remaining() {
                            return Err(
                                "import_plc(.msh): truncated binary $Entities physical tags".into(),
                            );
                        }
                        for i in 0..nphys {
                            let ptag = r.read_i32()?;
                            if i == 0 && ptag >= 0 {
                                entity_phys.insert((dim, etag), ptag as u32);
                            }
                        }
                        let nbound = usize::try_from(r.read_u64()?).map_err(|_| {
                            "import_plc(.msh): bounding entity count overflow".to_string()
                        })?;
                        let bbytes = nbound.checked_mul(4).ok_or_else(|| {
                            "import_plc(.msh): bounding entity byte overflow".to_string()
                        })?;
                        if bbytes > r.remaining() {
                            return Err(
                                "import_plc(.msh): truncated binary $Entities bounding tags".into(),
                            );
                        }
                        r.skip_bytes(bbytes)?;
                    }
                }

                r.skip_ws();
                let end = r.read_line_exact_eol()?;
                if end != "$EndEntities" {
                    return Err(format!(
                        "import_plc(.msh): expected $EndEntities, got '{end}'"
                    ));
                }
            }
            "$Nodes" => {
                let num_blocks = usize::try_from(r.read_u64()?)
                    .map_err(|_| "import_plc(.msh): $Nodes block count overflow".to_string())?;
                let num_nodes = usize::try_from(r.read_u64()?)
                    .map_err(|_| "import_plc(.msh): $Nodes node count overflow".to_string())?;
                let _min_tag = r.read_u64()?;
                let _max_tag = r.read_u64()?;

                if num_nodes > opts.max_vertices {
                    return Err(format!(
                        "import_plc(.msh): node count {num_nodes} exceeds max_vertices {}",
                        opts.max_vertices
                    ));
                }
                let min_block_bytes = num_blocks
                    .checked_mul(20)
                    .ok_or_else(|| "import_plc(.msh): $Nodes block header overflow".to_string())?;
                if min_block_bytes > r.remaining() {
                    return Err(
                        "import_plc(.msh): truncated or oversized binary $Nodes blocks".into(),
                    );
                }
                let cap_bytes = num_nodes
                    .checked_mul(32)
                    .ok_or_else(|| "import_plc(.msh): $Nodes byte size overflow".to_string())?;
                if cap_bytes > r.remaining() {
                    return Err(
                        "import_plc(.msh): truncated binary $Nodes coordinate payload".into(),
                    );
                }
                verts.reserve(num_nodes.min(65_536));

                for _ in 0..num_blocks {
                    let edim = r.read_i32()?;
                    let _etag = r.read_i32()?;
                    let parametric = r.read_i32()?;
                    let count = usize::try_from(r.read_u64()?)
                        .map_err(|_| "import_plc(.msh): node block count overflow".to_string())?;

                    let extra_param = if parametric == 0 {
                        0usize
                    } else if parametric == 1 {
                        match edim {
                            0 => 0,
                            1 => 1,
                            2 => 2,
                            3 => 3,
                            _ => {
                                return Err(format!(
                                    "import_plc(.msh): invalid entityDim {edim} with parametric=1"
                                ));
                            }
                        }
                    } else {
                        return Err(format!(
                            "import_plc(.msh): invalid parametric flag {parametric} in $Nodes"
                        ));
                    };

                    if verts
                        .len()
                        .checked_add(count)
                        .is_none_or(|n| n > opts.max_vertices)
                    {
                        return Err(format!(
                            "import_plc(.msh): cumulative nodes exceed max_vertices {}",
                            opts.max_vertices
                        ));
                    }
                    let stride_per_node = 8usize + (3 + extra_param) * 8;
                    let block_bytes = count.checked_mul(stride_per_node).ok_or_else(|| {
                        "import_plc(.msh): $Nodes block size overflow".to_string()
                    })?;
                    if block_bytes > r.remaining() {
                        return Err(
                            "import_plc(.msh): truncated binary $Nodes block payload".into()
                        );
                    }

                    let mut tags = Vec::with_capacity(count);
                    for _ in 0..count {
                        tags.push(r.read_u64()?);
                    }
                    for tag in tags {
                        let x = r.read_finite_f64("binary $Nodes x")?;
                        let y = r.read_finite_f64("binary $Nodes y")?;
                        let z = r.read_finite_f64("binary $Nodes z")?;
                        if extra_param > 0 {
                            r.skip_bytes(extra_param * 8)?;
                        }
                        let vid = verts.len() as u32;
                        if node_map.insert(tag, vid).is_some() {
                            return Err(format!(
                                "import_plc(.msh): duplicate binary node tag {tag}"
                            ));
                        }
                        verts.push([x, y, z]);
                    }
                }

                r.skip_ws();
                let end = r.read_line_exact_eol()?;
                if end != "$EndNodes" {
                    return Err(format!("import_plc(.msh): expected $EndNodes, got '{end}'"));
                }
                seen_nodes = true;
            }
            "$Elements" => {
                let num_blocks = usize::try_from(r.read_u64()?)
                    .map_err(|_| "import_plc(.msh): $Elements block count overflow".to_string())?;
                let num_elems = usize::try_from(r.read_u64()?).map_err(|_| {
                    "import_plc(.msh): $Elements element count overflow".to_string()
                })?;
                let _min_tag = r.read_u64()?;
                let _max_tag = r.read_u64()?;

                if num_elems > elem_cap {
                    return Err(format!(
                        "import_plc(.msh): element count {num_elems} exceeds safety cap {elem_cap}"
                    ));
                }
                let min_block_bytes = num_blocks.checked_mul(20).ok_or_else(|| {
                    "import_plc(.msh): $Elements block header overflow".to_string()
                })?;
                if min_block_bytes > r.remaining() {
                    return Err(
                        "import_plc(.msh): truncated or oversized binary $Elements blocks".into(),
                    );
                }

                let mut seen_elem = 0usize;
                for _ in 0..num_blocks {
                    let edim_i = r.read_i32()?;
                    let etag = r.read_i32()? as i64;
                    let etype_i = r.read_i32()?;
                    let count = usize::try_from(r.read_u64()?).map_err(|_| {
                        "import_plc(.msh): element block count overflow".to_string()
                    })?;
                    if edim_i < 0 || etype_i < 0 {
                        return Err("import_plc(.msh): negative entityDim or elementType".into());
                    }
                    let edim = edim_i as u32;
                    let etype = etype_i as u32;

                    seen_elem = seen_elem
                        .checked_add(count)
                        .ok_or_else(|| "import_plc(.msh): element count overflow".to_string())?;
                    if seen_elem > elem_cap {
                        return Err(format!(
                            "import_plc(.msh): element count exceeds cap {elem_cap}"
                        ));
                    }

                    let npe = msh_element_node_count(etype)?;
                    let stride = (1usize + npe)
                        .checked_mul(8)
                        .ok_or_else(|| "import_plc(.msh): element stride overflow".to_string())?;
                    let block_bytes = count.checked_mul(stride).ok_or_else(|| {
                        "import_plc(.msh): element block byte overflow".to_string()
                    })?;
                    if block_bytes > r.remaining() {
                        return Err(
                            "import_plc(.msh): truncated binary $Elements block payload".into()
                        );
                    }

                    let tag_id = entity_phys
                        .get(&(edim, etag))
                        .copied()
                        .unwrap_or_else(|| etag.max(0) as u32);

                    let read_node_idx = |reader: &mut BinMshReader<'_>| -> Result<u32, String> {
                        let ntag = reader.read_u64()?;
                        node_map.get(&ntag).copied().ok_or_else(|| {
                            format!("import_plc(.msh): unknown binary node tag {ntag}")
                        })
                    };

                    match etype {
                        15 => {
                            for _ in 0..count {
                                let _etag = r.read_u64()?;
                                let v = read_node_idx(&mut r)?;
                                if corners.len() < opts.max_vertices {
                                    corners.push(PlcCorner3 {
                                        v,
                                        corner_id: tag_id,
                                        p_exact: verts[v as usize],
                                    });
                                }
                            }
                        }
                        1 => {
                            for _ in 0..count {
                                let _etag = r.read_u64()?;
                                let v0 = read_node_idx(&mut r)?;
                                let v1 = read_node_idx(&mut r)?;
                                if v0 != v1 {
                                    creases.push(PlcCrease3 {
                                        v: [v0, v1],
                                        crease_id: tag_id,
                                        is_periodic_twin: None,
                                    });
                                }
                            }
                        }
                        2 => {
                            for _ in 0..count {
                                if tris.len() >= opts.max_triangles {
                                    return Err(format!(
                                        "import_plc(.msh): triangle count exceeds max_triangles {}",
                                        opts.max_triangles
                                    ));
                                }
                                let _etag = r.read_u64()?;
                                let vs = [
                                    read_node_idx(&mut r)?,
                                    read_node_idx(&mut r)?,
                                    read_node_idx(&mut r)?,
                                ];
                                if vs[0] == vs[1] || vs[1] == vs[2] || vs[2] == vs[0] {
                                    return Err(
                                        "import_plc(.msh): degenerate binary triangle".into()
                                    );
                                }
                                tris.push(PlcTri3 {
                                    v: vs,
                                    face_id: tag_id,
                                    surface_id: tag_id,
                                    region_pos: None,
                                    region_neg: Some(0),
                                    is_sheet: false,
                                });
                            }
                        }
                        3 => {
                            for _ in 0..count {
                                if tris.len().saturating_add(2) > opts.max_triangles {
                                    return Err(format!(
                                        "import_plc(.msh): triangle count exceeds max_triangles {}",
                                        opts.max_triangles
                                    ));
                                }
                                let _etag = r.read_u64()?;
                                let qs = [
                                    read_node_idx(&mut r)?,
                                    read_node_idx(&mut r)?,
                                    read_node_idx(&mut r)?,
                                    read_node_idx(&mut r)?,
                                ];
                                for tri_v in split_quad_consistent(qs) {
                                    if tri_v[0] == tri_v[1]
                                        || tri_v[1] == tri_v[2]
                                        || tri_v[2] == tri_v[0]
                                    {
                                        continue;
                                    }
                                    tris.push(PlcTri3 {
                                        v: tri_v,
                                        face_id: tag_id,
                                        surface_id: tag_id,
                                        region_pos: None,
                                        region_neg: Some(0),
                                        is_sheet: false,
                                    });
                                }
                            }
                        }
                        4 => {
                            for _ in 0..count {
                                let _etag = r.read_u64()?;
                                let ts = [
                                    read_node_idx(&mut r)?,
                                    read_node_idx(&mut r)?,
                                    read_node_idx(&mut r)?,
                                    read_node_idx(&mut r)?,
                                ];
                                if tets.len() < elem_cap {
                                    tets.push((ts, tag_id));
                                }
                            }
                        }
                        _ => {
                            r.skip_bytes(block_bytes)?;
                        }
                    }
                }

                r.skip_ws();
                let end = r.read_line_exact_eol()?;
                if end != "$EndElements" {
                    return Err(format!(
                        "import_plc(.msh): expected $EndElements, got '{end}'"
                    ));
                }
                seen_elements = true;
            }
            s if s.starts_with('$') => {
                let end_marker = format!("$End{}", &s[1..]);
                let needle = end_marker.as_bytes();
                let rem = &r.bytes[r.pos..];
                let found = rem
                    .windows(needle.len())
                    .position(|w| w == needle)
                    .ok_or_else(|| {
                        format!("import_plc(.msh): unclosed binary/optional section '{s}'")
                    })?;
                r.pos += found + needle.len();
            }
            other => {
                return Err(format!(
                    "import_plc(.msh): unexpected section token '{other}'"
                ));
            }
        }
    }

    if !seen_format || !seen_nodes || !seen_elements {
        return Err(
            "import_plc(.msh): missing required $MeshFormat, $Nodes, or $Elements section".into(),
        );
    }
    if tris.is_empty() && !tets.is_empty() {
        tris = extract_boundary_from_tets(&verts, &tets, opts.max_triangles)?;
    }

    finalize_indexed_plc(
        PlcInput3 {
            verts,
            tris,
            creases,
            corners,
            ..Default::default()
        },
        unit_scale,
        opts,
    )
}

// ============================================================================
// 2. Wavefront `.obj` Importer
// ============================================================================

/// Parses a Wavefront `.obj` surface mesh (`v`, `f`, `g`, `o`, `usemtl`) with convex polygon fan
/// triangulation into [`PlcInput3`].
pub fn parse_obj(src: &str, opts: &ImportPlcOptions) -> Result<PlcInput3, String> {
    let unit_scale = validate_opts(src, opts)?;
    let mut verts: Vec<[f64; 3]> = Vec::new();
    let mut tris: Vec<PlcTri3> = Vec::new();
    let mut group_ids: BTreeMap<String, u32> = BTreeMap::new();
    let mut cur_face_id: u32 = 0;

    let mut resolve_group = |name: &str| -> u32 {
        let key = name.trim();
        let key = if key.is_empty() { "default" } else { key };
        let next_id = group_ids.len() as u32;
        *group_ids.entry(key.to_string()).or_insert(next_id)
    };
    resolve_group("default");

    for (ln0, raw) in src.lines().enumerate() {
        let ln = ln0 + 1;
        let line = raw.split('#').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        let mut parts = line.split_whitespace();
        let Some(cmd) = parts.next() else { continue };
        match cmd {
            "v" => {
                if verts.len() >= opts.max_vertices {
                    return Err(format!(
                        "import_plc(.obj): vertex count exceeds max_vertices {}",
                        opts.max_vertices
                    ));
                }
                let coords: Vec<&str> = parts.collect();
                if coords.len() < 3 {
                    return Err(format!(
                        "import_plc(.obj): vertex at line {ln} needs 3 coordinates"
                    ));
                }
                let x = parse_finite_f64(coords[0], ".obj vertex x")?;
                let y = parse_finite_f64(coords[1], ".obj vertex y")?;
                let z = parse_finite_f64(coords[2], ".obj vertex z")?;
                verts.push([x, y, z]);
            }
            "g" | "o" | "usemtl" => {
                let name = parts.collect::<Vec<_>>().join(" ");
                cur_face_id = resolve_group(&name);
            }
            "f" => {
                let mut poly: Vec<u32> = Vec::new();
                for tok in parts {
                    let vtok = tok.split('/').next().unwrap_or("");
                    if vtok.is_empty() {
                        return Err(format!(
                            "import_plc(.obj): malformed face token '{tok}' at line {ln}"
                        ));
                    }
                    let idx: i64 = vtok.parse().map_err(|_| {
                        format!("import_plc(.obj): invalid vertex index '{vtok}' at line {ln}")
                    })?;
                    let resolved = if idx > 0 {
                        (idx - 1) as usize
                    } else if idx < 0 {
                        let back = (-idx) as usize;
                        if back > verts.len() {
                            return Err(format!(
                                "import_plc(.obj): negative index {idx} out of bounds at line {ln}"
                            ));
                        }
                        verts.len() - back
                    } else {
                        return Err(format!(
                            "import_plc(.obj): zero vertex index is invalid at line {ln}"
                        ));
                    };
                    if resolved >= verts.len() {
                        return Err(format!(
                            "import_plc(.obj): vertex index {idx} out of bounds ({}) at line {ln}",
                            verts.len()
                        ));
                    }
                    poly.push(resolved as u32);
                }
                if poly.len() < 3 {
                    return Err(format!(
                        "import_plc(.obj): face at line {ln} has fewer than 3 vertices"
                    ));
                }
                for k in 1..(poly.len() - 1) {
                    if tris.len() >= opts.max_triangles {
                        return Err(format!(
                            "import_plc(.obj): triangle count exceeds max_triangles {}",
                            opts.max_triangles
                        ));
                    }
                    let (a, b, c) = (poly[0], poly[k], poly[k + 1]);
                    if a == b || b == c || c == a {
                        continue;
                    }
                    tris.push(PlcTri3 {
                        v: [a, b, c],
                        face_id: cur_face_id,
                        surface_id: cur_face_id,
                        region_pos: None,
                        region_neg: Some(0),
                        is_sheet: false,
                    });
                }
            }
            _ => {}
        }
    }

    finalize_indexed_plc(
        PlcInput3 {
            verts,
            tris,
            ..Default::default()
        },
        unit_scale,
        opts,
    )
}

// ============================================================================
// 3. Multi-Solid ASCII & Binary `.stl` Importers
// ============================================================================

fn finalize_stl_solids(
    mut raw_solids: Vec<Vec<[[f64; 3]; 3]>>,
    unit_scale: f64,
    opts: &ImportPlcOptions,
) -> Result<PlcInput3, String> {
    if raw_solids.is_empty() {
        return Err("import_plc(.stl): no solids or triangles found".into());
    }

    for solid in &mut raw_solids {
        for tri in solid {
            for p in tri {
                *p = normalize_point(*p, unit_scale, opts.up_axis)?;
            }
        }
    }

    let (_, _, diag) = compute_bbox_bounds(
        raw_solids
            .iter()
            .flat_map(|s| s.iter().flat_map(|tri| tri.iter().copied())),
    );
    if !diag.is_finite() || diag <= 0.0 {
        return Err("import_plc(.stl): zero-extent or non-finite bounding box".into());
    }

    let tol = opts.weld_tol.unwrap_or(opts.relative_weld_tol * diag);
    let use_grid = tol > 0.0 && (diag / tol).is_finite() && (diag / tol) <= 1e14;
    let center = {
        let (lo, hi, _) = compute_bbox_bounds(
            raw_solids
                .iter()
                .flat_map(|s| s.iter().flat_map(|tri| tri.iter().copied())),
        );
        [
            0.5 * (lo[0] + hi[0]),
            0.5 * (lo[1] + hi[1]),
            0.5 * (lo[2] + hi[2]),
        ]
    };

    let mut verts: Vec<[f64; 3]> = Vec::new();
    let mut exact_map: BTreeMap<[u64; 3], u32> = BTreeMap::new();
    let mut grid: BTreeMap<[i64; 3], Vec<u32>> = BTreeMap::new();
    let tol2 = tol * tol;

    let mut weld_point = |p: [f64; 3]| -> Result<u32, String> {
        if !use_grid {
            let key = [
                if p[0] == 0.0 { 0 } else { p[0].to_bits() },
                if p[1] == 0.0 { 0 } else { p[1].to_bits() },
                if p[2] == 0.0 { 0 } else { p[2].to_bits() },
            ];
            if let Some(&vid) = exact_map.get(&key) {
                return Ok(vid);
            }
            if verts.len() >= opts.max_vertices {
                return Err(format!(
                    "import_plc(.stl): welded vertex count exceeds max_vertices {}",
                    opts.max_vertices
                ));
            }
            let vid = verts.len() as u32;
            verts.push(p);
            exact_map.insert(key, vid);
            return Ok(vid);
        }

        let gk = [
            ((p[0] - center[0]) / tol).floor() as i64,
            ((p[1] - center[1]) / tol).floor() as i64,
            ((p[2] - center[2]) / tol).floor() as i64,
        ];
        let mut best: Option<(f64, u32)> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(bucket) = grid.get(&[gk[0] + dx, gk[1] + dy, gk[2] + dz]) {
                        for &vid in bucket {
                            let q = verts[vid as usize];
                            let d2 = (p[0] - q[0]).powi(2)
                                + (p[1] - q[1]).powi(2)
                                + (p[2] - q[2]).powi(2);
                            if d2 <= tol2
                                && best.is_none_or(|(bd2, bvid)| {
                                    d2.total_cmp(&bd2).then_with(|| vid.cmp(&bvid))
                                        == std::cmp::Ordering::Less
                                })
                            {
                                best = Some((d2, vid));
                            }
                        }
                    }
                }
            }
        }
        if let Some((_, vid)) = best {
            return Ok(vid);
        }
        if verts.len() >= opts.max_vertices {
            return Err(format!(
                "import_plc(.stl): welded vertex count exceeds max_vertices {}",
                opts.max_vertices
            ));
        }
        let vid = verts.len() as u32;
        verts.push(p);
        grid.entry(gk).or_default().push(vid);
        Ok(vid)
    };

    // First weld all raw vertices deterministically into `verts` before immutable `&verts` checks.
    let mut raw_indexed: Vec<(u32, Vec<PlcTri3>)> = Vec::with_capacity(raw_solids.len());
    for (solid_idx, solid_tris) in raw_solids.into_iter().enumerate() {
        let reg = solid_idx as u32;
        let mut st: Vec<PlcTri3> = Vec::with_capacity(solid_tris.len());
        for pts in solid_tris {
            let v0 = weld_point(pts[0])?;
            let v1 = weld_point(pts[1])?;
            let v2 = weld_point(pts[2])?;
            if v0 == v1 || v1 == v2 || v2 == v0 {
                continue;
            }
            st.push(PlcTri3 {
                v: [v0, v1, v2],
                face_id: reg,
                surface_id: reg,
                region_pos: None,
                region_neg: Some(reg),
                is_sheet: false,
            });
        }
        if !st.is_empty() {
            raw_indexed.push((reg, st));
        }
    }
    drop(weld_point);

    // Repair and orient each STL solid independently before merging inter-solid interfaces.
    let mut oriented_solids: Vec<(u32, Vec<PlcTri3>)> = Vec::with_capacity(raw_indexed.len());
    for (reg, mut st) in raw_indexed {
        check_watertight_and_orient_solid(&verts, &mut st, diag, opts.require_watertight)?;
        oriented_solids.push((reg, st));
    }

    // Merge shared opposite-winding interface triangles between distinct solids into a two-sided PLC triangle.
    let mut tri_map: BTreeMap<[u32; 3], PlcTri3> = BTreeMap::new();
    for (reg, st) in oriented_solids {
        for t in st {
            let mut key = t.v;
            key.sort_unstable();
            if let Some(existing) = tri_map.get_mut(&key) {
                if existing.region_neg != Some(reg) && existing.region_pos.is_none() {
                    existing.region_pos = Some(reg);
                }
            } else {
                tri_map.insert(key, t);
            }
        }
    }

    let tris: Vec<PlcTri3> = tri_map.into_values().collect();
    if verts.len() < 4 || tris.is_empty() {
        return Err(
            "import_plc(.stl): welded STL has fewer than 4 vertices or 0 non-degenerate triangles"
                .into(),
        );
    }

    let mut plc = PlcInput3 {
        verts,
        tris,
        ..Default::default()
    };
    segment_faces_by_dihedral(&mut plc, opts.crease_angle_deg);
    populate_creases_and_corners(&mut plc, opts.crease_angle_deg);
    Ok(plc)
}

#[inline]
fn trimmed_starts_with_solid_ci(bytes: &[u8]) -> bool {
    let mut i = 0usize;
    while i < bytes.len() && bytes[i].is_ascii_whitespace() {
        i += 1;
    }
    let rest = &bytes[i..];
    rest.len() >= 5 && rest[..5].eq_ignore_ascii_case(b"solid")
}

/// Auto-detects binary vs ASCII `.stl` safely (including binary `.stl` files whose 80-byte header
/// starts with `"solid "`) and parses into [`PlcInput3`].
pub fn parse_stl_bytes(bytes: &[u8], opts: &ImportPlcOptions) -> Result<PlcInput3, String> {
    let _ = validate_opts_bytes(bytes.len(), opts)?;
    if bytes.len() >= 84 {
        let tri_count = u32::from_le_bytes([bytes[80], bytes[81], bytes[82], bytes[83]]) as usize;
        if tri_count > 0 && tri_count <= opts.max_triangles {
            if let Some(expected) = tri_count
                .checked_mul(50)
                .and_then(|n| 84usize.checked_add(n))
            {
                if bytes.len() == expected {
                    let could_be_ascii = !bytes.contains(&0)
                        && trimmed_starts_with_solid_ci(bytes)
                        && std::str::from_utf8(bytes).is_ok();
                    if !could_be_ascii {
                        return parse_stl_binary(bytes, opts);
                    }
                }
            }
        }
    }
    if !bytes.contains(&0) && trimmed_starts_with_solid_ci(bytes) {
        if let Ok(text) = std::str::from_utf8(bytes) {
            return parse_stl_ascii(text, opts);
        }
    }
    parse_stl_binary(bytes, opts)
}

/// Parses a little-endian binary `.stl` file (80-byte header + `u32` triangle count + 50-byte
/// triangle records) with overflow/OOM-safe length checking before allocation.
pub fn parse_stl_binary(bytes: &[u8], opts: &ImportPlcOptions) -> Result<PlcInput3, String> {
    let unit_scale = validate_opts_bytes(bytes.len(), opts)?;
    if bytes.len() < 84 {
        return Err(format!(
            "import_plc(.stl): binary STL truncated ({} bytes < 84-byte header)",
            bytes.len()
        ));
    }
    let tri_count = u32::from_le_bytes([bytes[80], bytes[81], bytes[82], bytes[83]]) as usize;
    if tri_count == 0 {
        return Err("import_plc(.stl): binary STL reports 0 triangles".into());
    }
    if tri_count > opts.max_triangles {
        return Err(format!(
            "import_plc(.stl): binary triangle count {tri_count} exceeds max_triangles {}",
            opts.max_triangles
        ));
    }
    let expected = tri_count
        .checked_mul(50)
        .and_then(|n| 84usize.checked_add(n))
        .ok_or_else(|| "import_plc(.stl): binary triangle byte count overflow".to_string())?;
    if bytes.len() != expected {
        return Err(format!(
            "import_plc(.stl): binary STL length {} does not match header count {tri_count} (expected {expected} bytes)",
            bytes.len()
        ));
    }

    let read_f32 = |off: usize, ctx: &str| -> Result<f64, String> {
        let v = f32::from_le_bytes([bytes[off], bytes[off + 1], bytes[off + 2], bytes[off + 3]]);
        if !v.is_finite() {
            return Err(format!(
                "import_plc(.stl): non-finite f32 in binary STL {ctx}"
            ));
        }
        Ok(v as f64)
    };

    let mut solid_tris: Vec<[[f64; 3]; 3]> = Vec::with_capacity(tri_count);
    for ti in 0..tri_count {
        let base = 84 + ti * 50;
        let _nx = read_f32(base, "normal x")?;
        let _ny = read_f32(base + 4, "normal y")?;
        let _nz = read_f32(base + 8, "normal z")?;
        let p0 = [
            read_f32(base + 12, "v0 x")?,
            read_f32(base + 16, "v0 y")?,
            read_f32(base + 20, "v0 z")?,
        ];
        let p1 = [
            read_f32(base + 24, "v1 x")?,
            read_f32(base + 28, "v1 y")?,
            read_f32(base + 32, "v1 z")?,
        ];
        let p2 = [
            read_f32(base + 36, "v2 x")?,
            read_f32(base + 40, "v2 y")?,
            read_f32(base + 44, "v2 z")?,
        ];
        solid_tris.push([p0, p1, p2]);
    }

    finalize_stl_solids(vec![solid_tris], unit_scale, opts)
}

/// Parses a single- or multi-solid ASCII `.stl` file into [`PlcInput3`], welding coincident
/// vertices across facets and merging shared opposite-winding interface triangles between solids.
pub fn parse_stl_ascii(src: &str, opts: &ImportPlcOptions) -> Result<PlcInput3, String> {
    let unit_scale = validate_opts(src, opts)?;
    let mut raw_solids: Vec<Vec<[[f64; 3]; 3]>> = Vec::new();
    let mut total_tris = 0usize;

    let mut in_solid = false;
    let mut in_facet = false;
    let mut in_loop = false;
    let mut cur_tri: Vec<[f64; 3]> = Vec::with_capacity(3);
    let mut cur_solid_tris: Vec<[[f64; 3]; 3]> = Vec::new();

    for (ln0, raw) in src.lines().enumerate() {
        let ln = ln0 + 1;
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        let mut parts = line.split_whitespace();
        let Some(first) = parts.next() else { continue };
        let kw = first.to_ascii_lowercase();
        match kw.as_str() {
            "solid" => {
                if in_solid {
                    return Err(format!("import_plc(.stl): nested 'solid' at line {ln}"));
                }
                in_solid = true;
                cur_solid_tris.clear();
            }
            "endsolid" => {
                if !in_solid || in_facet || in_loop {
                    return Err(format!(
                        "import_plc(.stl): unexpected 'endsolid' at line {ln}"
                    ));
                }
                in_solid = false;
                if !cur_solid_tris.is_empty() {
                    raw_solids.push(std::mem::take(&mut cur_solid_tris));
                }
            }
            "facet" => {
                if !in_solid || in_facet {
                    return Err(format!("import_plc(.stl): unexpected 'facet' at line {ln}"));
                }
                in_facet = true;
                cur_tri.clear();
            }
            "endfacet" => {
                if !in_facet || in_loop {
                    return Err(format!(
                        "import_plc(.stl): unexpected 'endfacet' at line {ln}"
                    ));
                }
                if cur_tri.len() != 3 {
                    return Err(format!(
                        "import_plc(.stl): facet ending at line {ln} had {} vertices (expected 3)",
                        cur_tri.len()
                    ));
                }
                total_tris += 1;
                if total_tris > opts.max_triangles {
                    return Err(format!(
                        "import_plc(.stl): triangle count exceeds max_triangles {}",
                        opts.max_triangles
                    ));
                }
                cur_solid_tris.push([cur_tri[0], cur_tri[1], cur_tri[2]]);
                cur_tri.clear();
                in_facet = false;
            }
            "outer" => {
                let second = parts.next().map(|s| s.to_ascii_lowercase());
                if !in_facet || in_loop || second.as_deref() != Some("loop") {
                    return Err(format!(
                        "import_plc(.stl): malformed 'outer loop' at line {ln}"
                    ));
                }
                in_loop = true;
            }
            "endloop" => {
                if !in_loop {
                    return Err(format!(
                        "import_plc(.stl): unexpected 'endloop' at line {ln}"
                    ));
                }
                in_loop = false;
            }
            "vertex" => {
                if !in_loop {
                    return Err(format!(
                        "import_plc(.stl): 'vertex' outside outer loop at line {ln}"
                    ));
                }
                let coords: Vec<&str> = parts.collect();
                if coords.len() < 3 {
                    return Err(format!(
                        "import_plc(.stl): vertex at line {ln} needs 3 coordinates"
                    ));
                }
                let p = [
                    parse_finite_f64(coords[0], ".stl vertex x")?,
                    parse_finite_f64(coords[1], ".stl vertex y")?,
                    parse_finite_f64(coords[2], ".stl vertex z")?,
                ];
                cur_tri.push(p);
            }
            _ => {
                return Err(format!(
                    "import_plc(.stl): unexpected keyword '{first}' at line {ln}"
                ));
            }
        }
    }

    if in_solid || in_facet || in_loop {
        return Err("import_plc(.stl): truncated STL file (unclosed solid/facet/loop)".into());
    }
    if raw_solids.is_empty() || total_tris == 0 {
        return Err("import_plc(.stl): no triangles found in ASCII STL".into());
    }

    finalize_stl_solids(raw_solids, unit_scale, opts)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::meshing::cdt3d::{tetrahedralize_plc, Cdt3dOptions};

    fn total_volume(out: &crate::meshing::cdt3d::Cdt3dOutput) -> f64 {
        out.tets
            .iter()
            .map(|&t| {
                let a = sub3(out.verts[t[1] as usize], out.verts[t[0] as usize]);
                let b = sub3(out.verts[t[2] as usize], out.verts[t[0] as usize]);
                let c = sub3(out.verts[t[3] as usize], out.verts[t[0] as usize]);
                dot3(a, cross3(b, c)) / 6.0
            })
            .sum()
    }

    fn stl_box_tris(lo: [f64; 3], hi: [f64; 3]) -> Vec<[[f64; 3]; 3]> {
        let pts = [
            [lo[0], lo[1], lo[2]],
            [hi[0], lo[1], lo[2]],
            [hi[0], hi[1], lo[2]],
            [lo[0], hi[1], lo[2]],
            [lo[0], lo[1], hi[2]],
            [hi[0], lo[1], hi[2]],
            [hi[0], hi[1], hi[2]],
            [lo[0], hi[1], hi[2]],
        ];
        let tris = [
            [0, 3, 2],
            [0, 2, 1],
            [4, 5, 6],
            [4, 6, 7],
            [0, 1, 5],
            [0, 5, 4],
            [3, 7, 6],
            [3, 6, 2],
            [0, 4, 7],
            [0, 7, 3],
            [1, 2, 6],
            [1, 6, 5],
        ];
        tris.iter()
            .map(|&[a, b, c]| [pts[a], pts[b], pts[c]])
            .collect()
    }

    fn encode_stl_binary(header_prefix: &[u8], tris: &[([f32; 3], [[f32; 3]; 3])]) -> Vec<u8> {
        let mut out = Vec::with_capacity(84 + tris.len() * 50);
        let mut hdr = [0u8; 80];
        let copy_n = header_prefix.len().min(80);
        hdr[..copy_n].copy_from_slice(&header_prefix[..copy_n]);
        out.extend_from_slice(&hdr);
        out.extend_from_slice(&(tris.len() as u32).to_le_bytes());
        for &(n, [p0, p1, p2]) in tris {
            for c in n.iter().chain(&p0).chain(&p1).chain(&p2) {
                out.extend_from_slice(&c.to_le_bytes());
            }
            out.extend_from_slice(&0u16.to_le_bytes());
        }
        out
    }

    #[test]
    fn round_trip_msh_v4_ascii_cube_through_cdt3d() {
        let msh = "\
$MeshFormat
4.1 0 8
$EndMeshFormat
$Nodes
1 8 1 8
2 1 0 8
1
2
3
4
5
6
7
8
0 0 0
1 0 0
1 1 0
0 1 0
0 0 1
1 0 1
1 1 1
0 1 1
$EndNodes
$Elements
6 12 1 12
2 1 2 2
1 1 4 3
2 1 3 2
2 2 2 2
3 5 6 7
4 5 7 8
2 3 2 2
5 1 2 6
6 1 6 5
2 4 2 2
7 4 8 7
8 4 7 3
2 5 2 2
9 1 5 8
10 1 8 4
2 6 2 2
11 2 3 7
12 2 7 6
$EndElements
";
        let plc = parse_msh_v4_ascii(msh, &ImportPlcOptions::default()).expect("parse .msh v4.1");
        assert_eq!(plc.verts.len(), 8);
        assert_eq!(plc.tris.len(), 12);
        let out = tetrahedralize_plc(&plc, &Cdt3dOptions::default()).expect("CDT on .msh cube");
        out.to_simplex_mesh().expect("SimplexMesh check");
        assert!((total_volume(&out) - 1.0).abs() < 1e-10);
    }

    #[test]
    fn round_trip_obj_quad_cube_with_groups_through_cdt3d() {
        let obj = "\
# Synthetic unit cube with quad faces and face groups
v 0 0 0
v 1 0 0
v 1 1 0
v 0 1 0
v 0 0 1
v 1 0 1
v 1 1 1
v 0 1 1
g bottom
f 1 4 3 2
g top
f 5/1/1 6/2/1 7/3/1 8/4/1
g front
f 1//2 2//2 6//2 5//2
g back
f 4 8 7 3
g left
f 1 5 8 4
g right
f -7 -6 -2 -3
";
        let plc = parse_obj(obj, &ImportPlcOptions::default()).expect("parse .obj cube");
        assert_eq!(plc.verts.len(), 8);
        assert_eq!(plc.tris.len(), 12);
        assert_eq!(plc.corners.len(), 8);
        assert_eq!(plc.creases.len(), 12);
        let out = tetrahedralize_plc(&plc, &Cdt3dOptions::default()).expect("CDT on .obj cube");
        out.to_simplex_mesh().expect("SimplexMesh check");
        assert!((total_volume(&out) - 1.0).abs() < 1e-10);
    }

    fn stl_box_text(name: &str, lo: [f64; 3], hi: [f64; 3]) -> String {
        let mut s = format!("solid {name}\n");
        for [p0, p1, p2] in stl_box_tris(lo, hi) {
            s.push_str("  facet normal 0 0 0\n    outer loop\n");
            s.push_str(&format!("      vertex {} {} {}\n", p0[0], p0[1], p0[2]));
            s.push_str(&format!("      vertex {} {} {}\n", p1[0], p1[1], p1[2]));
            s.push_str(&format!("      vertex {} {} {}\n", p2[0], p2[1], p2[2]));
            s.push_str("    endloop\n  endfacet\n");
        }
        s.push_str(&format!("endsolid {name}\n"));
        s
    }

    #[test]
    fn round_trip_multi_solid_ascii_stl_welds_vertices_and_meshes_two_regions() {
        let mut stl = stl_box_text("left_box", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
        stl.push_str(&stl_box_text("right_box", [1.0, 0.0, 0.0], [2.0, 1.0, 1.0]));

        let plc =
            parse_stl_ascii(&stl, &ImportPlcOptions::default()).expect("parse multi-solid .stl");
        assert_eq!(plc.verts.len(), 12);
        assert_eq!(plc.tris.len(), 22);
        // Dihedral segmentation yields 11 faces (5 outer left + 5 outer right + 1 shared interface).
        let unique_faces: BTreeSet<u32> = plc.tris.iter().map(|t| t.face_id).collect();
        assert_eq!(unique_faces.len(), 11);

        let out =
            tetrahedralize_plc(&plc, &Cdt3dOptions::default()).expect("CDT on multi-solid .stl");
        out.to_simplex_mesh().expect("SimplexMesh check");
        assert_eq!(
            out.report.regions, 2,
            "two welded solids must yield 2 volumetric regions"
        );
        assert!((total_volume(&out) - 2.0).abs() < 1e-9);
    }

    #[test]
    fn binary_stl_including_solid_header_and_nanoscale_welding_and_repair() {
        let raw_tris: Vec<_> = stl_box_tris([0.0, 0.0, 0.0], [1e-8, 2e-8, 3e-8])
            .into_iter()
            .enumerate()
            .map(|(i, [a, b, c])| {
                // Deliberately invert winding of odd facets to test BFS winding + outward repair!
                let tri = if i % 2 == 1 { [a, c, b] } else { [a, b, c] };
                (
                    [0.0f32, 0.0, 0.0],
                    [
                        [tri[0][0] as f32, tri[0][1] as f32, tri[0][2] as f32],
                        [tri[1][0] as f32, tri[1][1] as f32, tri[1][2] as f32],
                        [tri[2][0] as f32, tri[2][1] as f32, tri[2][2] as f32],
                    ],
                )
            })
            .collect();
        // Header deliberately starts with `"solid "` to verify auto-detection handles the binary quirk!
        let bin = encode_stl_binary(b"solid binary_nanoscale_part", &raw_tris);
        let plc = parse_stl_bytes(&bin, &ImportPlcOptions::default())
            .expect("binary STL starting with 'solid ' must parse at 1e-8 m nanoscale");
        assert_eq!(
            plc.verts.len(),
            8,
            "nanoscale box must weld cleanly to 8 vertices"
        );
        assert_eq!(plc.tris.len(), 12);
        let tagged = plc_input_to_tagged_plc(&plc);
        tagged
            .watertight_check()
            .expect("repaired nanoscale PLC must pass watertight_check");
        assert_eq!(tagged_plc_to_plc_input(&tagged), plc);

        // Verify dihedral segmentation created 6 distinct face_ids on the cube.
        let face_ids: BTreeSet<u32> = plc.tris.iter().map(|t| t.face_id).collect();
        assert_eq!(face_ids.len(), 6);

        // Verify unit_scale + UpAxis::Y rotation preserves volume and places Y_in -> Z_out.
        let rot_opts = ImportPlcOptions {
            unit_scale: Some(1e9), // -> 10 x 20 x 30 m
            up_axis: UpAxis::Y,
            ..Default::default()
        };
        let plc_rot = parse_stl_bytes(&bin, &rot_opts).expect("scale + Y-up normalization");
        let (_, hi, _) = compute_bbox_bounds(plc_rot.verts.iter().copied());
        // Input Y max was 2e-8 * 1e9 = 20 -> becomes Z max = 20.
        assert!((hi[2] - 20.0).abs() < 1e-5, "got hi = {hi:?}");
        let tagged_rot = plc_input_to_tagged_plc(&plc_rot);
        tagged_rot
            .watertight_check()
            .expect("rotated PLC watertight");
    }

    #[test]
    fn binary_msh_v4_entities_quads_and_boundary_tets() {
        let mut buf: Vec<u8> = Vec::new();
        buf.extend_from_slice(b"$MeshFormat\n4.1 1 8\n");
        buf.extend_from_slice(&1u32.to_le_bytes());
        buf.extend_from_slice(b"\n$EndMeshFormat\n");

        buf.extend_from_slice(b"$PhysicalNames\n1\n2 42 \"outer\"\n$EndPhysicalNames\n");

        // $Entities: 0 pts, 0 curves, 6 surfaces (tags 1..=6 mapped to phys 10..=15), 0 vols
        buf.extend_from_slice(b"$Entities\n");
        for cnt in [0u64, 0, 6, 0] {
            buf.extend_from_slice(&cnt.to_le_bytes());
        }
        for s in 1..=6i32 {
            buf.extend_from_slice(&s.to_le_bytes());
            for v in [0.0f64, 0.0, 0.0, 1.0, 1.0, 1.0] {
                buf.extend_from_slice(&v.to_le_bytes());
            }
            buf.extend_from_slice(&1u64.to_le_bytes());
            buf.extend_from_slice(&(9 + s).to_le_bytes());
            buf.extend_from_slice(&0u64.to_le_bytes());
        }
        buf.extend_from_slice(b"\n$EndEntities\n");

        // $Nodes: 1 block, 8 parametric=0 nodes
        buf.extend_from_slice(b"$Nodes\n");
        for v in [1u64, 8, 1, 8] {
            buf.extend_from_slice(&v.to_le_bytes());
        }
        buf.extend_from_slice(&2i32.to_le_bytes());
        buf.extend_from_slice(&1i32.to_le_bytes());
        buf.extend_from_slice(&0i32.to_le_bytes());
        buf.extend_from_slice(&8u64.to_le_bytes());
        for tag in 1..=8u64 {
            buf.extend_from_slice(&tag.to_le_bytes());
        }
        let coords: [[f64; 3]; 8] = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ];
        for p in coords {
            for c in p {
                buf.extend_from_slice(&c.to_le_bytes());
            }
        }
        buf.extend_from_slice(b"\n$EndNodes\n");

        // $Elements: 6 quad blocks (etype=3, 1 quad per face)
        buf.extend_from_slice(b"$Elements\n");
        for v in [6u64, 6, 1, 6] {
            buf.extend_from_slice(&v.to_le_bytes());
        }
        let quads: [[u64; 4]; 6] = [
            [1, 4, 3, 2],
            [5, 6, 7, 8],
            [1, 2, 6, 5],
            [4, 8, 7, 3],
            [1, 5, 8, 4],
            [2, 3, 7, 6],
        ];
        for (i, q) in quads.iter().enumerate() {
            buf.extend_from_slice(&2i32.to_le_bytes());
            buf.extend_from_slice(&((i + 1) as i32).to_le_bytes());
            buf.extend_from_slice(&3i32.to_le_bytes());
            buf.extend_from_slice(&1u64.to_le_bytes());
            buf.extend_from_slice(&((i + 1) as u64).to_le_bytes());
            for &nid in q {
                buf.extend_from_slice(&nid.to_le_bytes());
            }
        }
        buf.extend_from_slice(b"\n$EndElements\n");

        let plc = parse_msh_v4_bytes(&buf, &ImportPlcOptions::default())
            .expect("parse binary MSH v4.1 with quad faces");
        assert_eq!(plc.verts.len(), 8);
        assert_eq!(plc.tris.len(), 12);
        let faces: BTreeSet<u32> = plc.tris.iter().map(|t| t.face_id).collect();
        assert_eq!(faces, BTreeSet::from([10, 11, 12, 13, 14, 15]));
        let out =
            tetrahedralize_plc(&plc, &Cdt3dOptions::default()).expect("CDT on binary .msh cube");
        assert!((total_volume(&out) - 1.0).abs() < 1e-10);
    }

    #[test]
    fn non_watertight_surface_yields_clear_diagnostic() {
        let mut tris = stl_box_text("open_box", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
        // Drop the final facet to leave an open boundary hole.
        let pos = tris.rfind("  facet").unwrap();
        let tail = tris[pos..].find("endsolid").unwrap() + pos;
        tris.replace_range(pos..tail, "");
        let err = parse_stl_ascii(&tris, &ImportPlcOptions::default()).unwrap_err();
        assert!(
            err.contains("not watertight") && err.contains("boundary_edges="),
            "unexpected diagnostic: {err}"
        );
    }

    #[test]
    fn malformed_and_oom_inputs_are_rejected_cleanly() {
        // 1. Wrong MSH version
        let bad_ver = "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
        assert!(parse_msh_v4_ascii(bad_ver, &ImportPlcOptions::default()).is_err());

        // 2. OOM node count guard in MSH
        let oom_msh =
            "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n$Nodes\n1 999999999 1 999999999\n$EndNodes\n";
        assert!(parse_msh_v4_ascii(oom_msh, &ImportPlcOptions::default()).is_err());

        // 3. OOM u32::MAX triangle count in binary STL
        let mut oom_stl = vec![0u8; 84];
        oom_stl[80..84].copy_from_slice(&u32::MAX.to_le_bytes());
        assert!(parse_stl_bytes(&oom_stl, &ImportPlcOptions::default()).is_err());

        // 4. NaN in binary STL
        let mut nan_stl = encode_stl_binary(b"nan", &[([0.0; 3], [[0.0; 3]; 3])]);
        nan_stl[96..100].copy_from_slice(&f32::NAN.to_le_bytes());
        assert!(parse_stl_bytes(&nan_stl, &ImportPlcOptions::default()).is_err());

        // 5. Non-finite coordinate & out-of-bounds index in OBJ
        let nan_obj = "v 0 0 NaN\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\n";
        assert!(parse_obj(nan_obj, &ImportPlcOptions::default()).is_err());
        let oob_obj = "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 99\n";
        assert!(parse_obj(oob_obj, &ImportPlcOptions::default()).is_err());

        // 6. Truncated STL
        let trunc_stl = "solid s\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\n";
        assert!(parse_stl_ascii(trunc_stl, &ImportPlcOptions::default()).is_err());

        // 7. Input byte limit guard
        let tiny_opts = ImportPlcOptions {
            max_input_bytes: 16,
            ..Default::default()
        };
        assert!(parse_obj("v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\n", &tiny_opts).is_err());
    }
}
