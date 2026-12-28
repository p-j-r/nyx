// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Geometric edge- and material-interface grading for swept 2D-to-3D meshes (`set_mesh.edge_grading`).
//!
//! For axis-aligned rectilinear multi-region 2D cross-sections, [`build_graded_rectilinear_quad_mesh_2d`]
//! constructs a conformal `CellMesh<2>` of `Quad` cells inserting geometric boundary slabs of width
//! `sigma * min_adj_span` on both sides of every interior material interface; extruding it through
//! [`graded_sweep_layer_coords`] yields conformal `Hex` meshes matching the Phase 5 Step 1 winning
//! `[2, 3, 2]` grading schedule. Non-rectilinear or curved 2D outlines fall back to isotropic
//! corner-graded triangular adaptation via [`grade_tri_mesh_2d_corners`] extruded into graded `Prism`s.

use crate::adapt::metric::{isotropic, Sym};
use crate::mesh::cells::{CellMesh, CellType};
use crate::mesh::{Mesh, SimplexMesh};
use crate::meshing::curve_ho::curve_high_order_2d;
use crate::meshing::geomdrive::MeshedGeom;
use crate::meshing::mesher::RemappedLayer;
use crate::meshing::{adapt_to_metrics, Adaptive};
use geom::curve::Curve;
use geom::eval::Evaluated;
use geom::labels::LabelMap;
use geom::math::to3;
use geom::model::RegionKind;
use std::sync::Arc;

/// Default geometric edge-slab fraction (`sigma = 0.15`) validated in Phase 5 Step 1.
pub const DEFAULT_EDGE_GRADE_SIGMA: f64 = 0.15;

/// Cap on the structured rectilinear quad grid cell count before falling back to triangles.
const MAX_RECTILINEAR_QUAD_CELLS: usize = 250_000;

/// Returns `true` when adjacent sweep layers produce different 3D domain mappings.
fn layers_differ(a: &RemappedLayer, b: &RemappedLayer) -> bool {
    a.0.fill != b.0.fill || a.0.domain_offset != b.0.domain_offset || a.1 != b.1
}

/// Sanitizes `sigma` into `(0.0, 0.45]`, falling back to [`DEFAULT_EDGE_GRADE_SIGMA`].
fn sanitize_sigma(sigma: f64) -> f64 {
    if sigma.is_finite() && sigma > 0.0 {
        sigma.min(0.45)
    } else {
        DEFAULT_EDGE_GRADE_SIGMA
    }
}

/// Computes graded sweep-axis plane coordinates across `layers` starting at `sweep_start`.
///
/// Whenever layer `i` borders a materially distinct layer (`fill`, `domain_offset`, or region
/// remap differs), an edge slab of width `sigma * min(T_this, T_adj)` is inserted next to that
/// interface (capped proportionally so `d_bot + d_top <= 0.9 * T_this`). Remaining interior spans
/// are filled uniformly across the remaining slabs:
/// - `n = 2`, one active interface -> `[0, d, T]` (bottom) or `[0, T - d, T]` (top).
/// - `n = 3`, two active interfaces -> `[0, d_bot, T - d_top, T]`.
/// - `n = 2`, two active interfaces -> `[0, 0.5 * T, T]`.
pub fn graded_sweep_layer_coords(
    layers: &[RemappedLayer],
    sweep_start: f64,
    sigma: f64,
) -> Vec<f64> {
    let s = sanitize_sigma(sigma);
    let total_slabs: usize = layers.iter().map(|(l, _)| l.n).sum();
    let mut planes = Vec::with_capacity(total_slabs + 1);
    planes.push(sweep_start);
    let mut z_cur = sweep_start;

    for (i, (layer, _)) in layers.iter().enumerate() {
        let t = layer.thickness;
        let n = layer.n;
        if n == 0 {
            continue;
        }
        let has_bot = i > 0 && layers_differ(&layers[i - 1], &layers[i]);
        let has_top = i + 1 < layers.len() && layers_differ(&layers[i], &layers[i + 1]);
        let z_end = z_cur + t;

        if n == 1 || (!has_bot && !has_top) {
            for k in 1..n {
                planes.push(z_cur + t * (k as f64 / n as f64));
            }
            planes.push(z_end);
            z_cur = z_end;
            continue;
        }

        if n == 2 && has_bot && has_top {
            planes.push(z_cur + 0.5 * t);
            planes.push(z_end);
            z_cur = z_end;
            continue;
        }

        let mut d_bot = if has_bot {
            s * t.min(layers[i - 1].0.thickness)
        } else {
            0.0
        };
        let mut d_top = if has_top {
            s * t.min(layers[i + 1].0.thickness)
        } else {
            0.0
        };
        let max_sum = 0.9 * t;
        let d_sum = d_bot + d_top;
        if d_sum > max_sum && d_sum > 0.0 {
            let scale = max_sum / d_sum;
            d_bot *= scale;
            d_top *= scale;
        }

        let inner_start = z_cur + d_bot;
        let inner_end = z_end - d_top;
        let n_inner = n - usize::from(has_bot) - usize::from(has_top);

        if has_bot {
            planes.push(inner_start);
        }
        if n_inner > 1 {
            let span = inner_end - inner_start;
            for k in 1..n_inner {
                planes.push(inner_start + span * (k as f64 / n_inner as f64));
            }
        }
        if has_top {
            planes.push(inner_end);
        }
        planes.push(z_end);
        z_cur = z_end;
    }

    planes
}

/// Deduplicates sorted coordinates within `tol`, keeping the mean of close clusters.
fn dedup_sorted_coords(mut vals: Vec<f64>, tol: f64) -> Vec<f64> {
    if vals.is_empty() {
        return vals;
    }
    vals.sort_by(f64::total_cmp);
    let mut out = Vec::with_capacity(vals.len());
    let mut start = 0usize;
    while start < vals.len() {
        let mut end = start + 1;
        let mut sum = vals[start];
        while end < vals.len() && (vals[end] - vals[start]).abs() <= tol {
            sum += vals[end];
            end += 1;
        }
        out.push(sum / (end - start) as f64);
        start = end;
    }
    out
}

/// Inserts `±sigma * min_adj_span` slabs around interior interface coordinates in `base`,
/// subdividing any remaining bulk sub-span exceeding `1.01 * h` uniformly.
fn grade_axis_coords(base: &[f64], is_iface: &[bool], h: f64, sigma: f64) -> Vec<f64> {
    let m = base.len();
    let mut out = Vec::with_capacity(m * 3);
    out.push(base[0]);
    for i in 0..m - 1 {
        let a = base[i];
        let b = base[i + 1];
        let span = b - a;
        let left_iface = i > 0 && is_iface[i];
        let right_iface = i + 1 < m - 1 && is_iface[i + 1];

        let mut d_l = if left_iface {
            sigma * span.min(base[i] - base[i - 1])
        } else {
            0.0
        };
        let mut d_r = if right_iface {
            sigma * span.min(base[i + 2] - base[i + 1])
        } else {
            0.0
        };
        let max_sum = 0.9 * span;
        let d_sum = d_l + d_r;
        if d_sum > max_sum && d_sum > 0.0 {
            let scale = max_sum / d_sum;
            d_l *= scale;
            d_r *= scale;
        }

        let mut breaks = Vec::with_capacity(4);
        breaks.push(a);
        if left_iface {
            breaks.push(a + d_l);
        }
        if right_iface {
            breaks.push(b - d_r);
        }
        breaks.push(b);

        for w in breaks.windows(2) {
            let (s0, s1) = (w[0], w[1]);
            let ds = s1 - s0;
            // Leave interface boundary slabs untouched; only subdivide bulk intervals larger than `h`.
            let is_edge_slab =
                (left_iface && (s0 - a).abs() < 1e-15) || (right_iface && (s1 - b).abs() < 1e-15);
            if !is_edge_slab && h.is_finite() && h > 0.0 && ds > h * 1.01 {
                let nsub = (ds / h).ceil() as usize;
                for k in 1..nsub {
                    out.push(s0 + ds * (k as f64 / nsub as f64));
                }
            }
            out.push(s1);
        }
    }
    out
}

#[derive(Clone, Copy)]
struct RectEdge {
    is_vert: bool,
    coord: f64,
    lo: f64,
    hi: f64,
    label: i32,
}

/// Builds a geometrically graded conformal `Quad` [`CellMesh<2>`] for clean axis-aligned
/// rectilinear multi-region 2D cross-sections (`>= 2` regions, straight horizontal/vertical edges,
/// no periodic pairs, no PML, no sheets/imprints, and no explicit `Size` rules).
///
/// Returns `None` when the geometry is not eligible so callers can fall back cleanly to
/// [`grade_tri_mesh_2d_corners`].
pub fn build_graded_rectilinear_quad_mesh_2d(
    ev: &Evaluated,
    labels: &LabelMap,
    h: f64,
    sigma: f64,
) -> Option<CellMesh<2>> {
    let cx = ev.complex();
    if cx.dim != 2
        || !ev.periodic_pairs().is_empty()
        || !ev.pml_regions().is_empty()
        || !ev.size_rules().is_empty()
        || ev.edges().iter().any(|e| e.is_sheet() || e.is_imprint())
    {
        return None;
    }

    let mut dom_of_reg: Vec<Option<i32>> = vec![None; ev.regions().len()];
    let mut n_meshable = 0usize;
    for d in &labels.domains {
        if !matches!(d.kind, RegionKind::Hole | RegionKind::Void) {
            if let Some(slot) = dom_of_reg.get_mut(d.region as usize) {
                *slot = Some(d.id);
                n_meshable += 1;
            }
        }
    }
    if n_meshable < 2 {
        return None;
    }

    let to2_world = |p: [f64; 3]| -> [f64; 2] {
        let w = cx.wv(p);
        [w[0], w[2]]
    };
    let from2_local = |q: [f64; 2]| -> [f64; 2] {
        let iv = cx.iv([q[0], 0.0, q[1]]);
        [iv[0], iv[1]]
    };

    let b = ev.bounds();
    let diag = (b.hi[0] - b.lo[0])
        .hypot(b.hi[2] - b.lo[2])
        .max(f64::MIN_POSITIVE);
    let tol = 1e-9 * diag;

    let mut xs_raw = Vec::new();
    let mut ys_raw = Vec::new();
    let mut iface_xs = Vec::new();
    let mut iface_ys = Vec::new();
    let mut rect_edges = Vec::with_capacity(ev.edges().len());

    for (ei, ed) in ev.edges().iter().enumerate() {
        let (curve, t0, t1) = cx.curve_of(ei as u32);
        if !matches!(curve, Curve::Line { .. }) {
            return None;
        }
        let p0 = to2_world(to3(curve.eval(t0)));
        let p1 = to2_world(to3(curve.eval(t1)));
        let dx = (p1[0] - p0[0]).abs();
        let dy = (p1[1] - p0[1]).abs();
        let is_vert = dx <= tol && dy > tol;
        let is_horiz = dy <= tol && dx > tol;
        if !is_vert && !is_horiz {
            return None;
        }
        let label = labels.label_of_edge(ei as u32)?;
        let dl = ed
            .left
            .and_then(|r| dom_of_reg.get(r as usize).copied().flatten());
        let dr = ed
            .right
            .and_then(|r| dom_of_reg.get(r as usize).copied().flatten());
        let is_iface = matches!((dl, dr), (Some(a), Some(b)) if a != b);

        if is_vert {
            let x = 0.5 * (p0[0] + p1[0]);
            xs_raw.push(x);
            if is_iface {
                iface_xs.push(x);
            }
            rect_edges.push(RectEdge {
                is_vert: true,
                coord: x,
                lo: p0[1].min(p1[1]),
                hi: p0[1].max(p1[1]),
                label,
            });
        } else {
            let y = 0.5 * (p0[1] + p1[1]);
            ys_raw.push(y);
            if is_iface {
                iface_ys.push(y);
            }
            rect_edges.push(RectEdge {
                is_vert: false,
                coord: y,
                lo: p0[0].min(p1[0]),
                hi: p0[0].max(p1[0]),
                label,
            });
        }
    }

    let xs_base = dedup_sorted_coords(xs_raw, tol);
    let ys_base = dedup_sorted_coords(ys_raw, tol);
    if xs_base.len() < 2 || ys_base.len() < 2 {
        return None;
    }

    let x_is_iface: Vec<bool> = xs_base
        .iter()
        .map(|&x| iface_xs.iter().any(|&ix| (x - ix).abs() <= tol))
        .collect();
    let y_is_iface: Vec<bool> = ys_base
        .iter()
        .map(|&y| iface_ys.iter().any(|&iy| (y - iy).abs() <= tol))
        .collect();

    let s = sanitize_sigma(sigma);
    let xs = grade_axis_coords(&xs_base, &x_is_iface, h, s);
    let ys = grade_axis_coords(&ys_base, &y_is_iface, h, s);
    let nx_cells = xs.len().checked_sub(1)?;
    let ny_cells = ys.len().checked_sub(1)?;
    if nx_cells == 0
        || ny_cells == 0
        || nx_cells.checked_mul(ny_cells)? > MAX_RECTILINEAR_QUAD_CELLS
    {
        return None;
    }

    let mut cell_dom: Vec<Option<i32>> = vec![None; nx_cells * ny_cells];
    let mut area_sum = 0.0_f64;
    for j in 0..ny_cells {
        let ym = 0.5 * (ys[j] + ys[j + 1]);
        let dy = ys[j + 1] - ys[j];
        for i in 0..nx_cells {
            let xm = 0.5 * (xs[i] + xs[i + 1]);
            let dx = xs[i + 1] - xs[i];
            if let Some(reg) = cx.locate(from2_local([xm, ym])) {
                if let Some(dom) = dom_of_reg.get(reg as usize).copied().flatten() {
                    cell_dom[j * nx_cells + i] = Some(dom);
                    area_sum += dx * dy;
                }
            }
        }
    }

    let expected_area: f64 = ev
        .regions()
        .iter()
        .enumerate()
        .filter(|(r, _)| dom_of_reg[*r].is_some())
        .map(|(_, reg)| reg.measure)
        .sum();
    if (area_sum - expected_area).abs() > 1e-6 * expected_area.max(diag * diag) {
        return None;
    }

    let nx = xs.len();
    let ny = ys.len();
    let mut vert_map = vec![u32::MAX; nx * ny];
    let mut cm = CellMesh::<2>::new();
    let mut get_vid = |i: usize, j: usize, cm: &mut CellMesh<2>| -> u32 {
        let idx = j * nx + i;
        if vert_map[idx] == u32::MAX {
            vert_map[idx] = cm.points.len() as u32;
            cm.points.push([xs[i], ys[j]]);
        }
        vert_map[idx]
    };

    for j in 0..ny_cells {
        for i in 0..nx_cells {
            let Some(dom) = cell_dom[j * nx_cells + i] else {
                continue;
            };
            let v0 = get_vid(i, j, &mut cm);
            let v1 = get_vid(i + 1, j, &mut cm);
            let v2 = get_vid(i + 1, j + 1, &mut cm);
            let v3 = get_vid(i, j + 1, &mut cm);
            cm.push_cell(CellType::Quad, &[v0, v1, v2, v3], dom);
        }
    }
    if cm.n_cells() == 0 {
        return None;
    }

    let find_edge_label = |is_vert: bool, coord: f64, mid_along: f64| -> Option<i32> {
        rect_edges
            .iter()
            .find(|e| {
                e.is_vert == is_vert
                    && (e.coord - coord).abs() <= tol
                    && mid_along >= e.lo - tol
                    && mid_along <= e.hi + tol
            })
            .map(|e| e.label)
    };

    // Horizontal boundary & interface facets.
    for j in 0..ny {
        for i in 0..nx_cells {
            let below = (j > 0).then(|| cell_dom[(j - 1) * nx_cells + i]).flatten();
            let above = (j < ny_cells).then(|| cell_dom[j * nx_cells + i]).flatten();
            if below == above {
                continue;
            }
            let mid_x = 0.5 * (xs[i] + xs[i + 1]);
            let flab = find_edge_label(false, ys[j], mid_x)?;
            let va = vert_map[j * nx + i];
            let vb = vert_map[j * nx + (i + 1)];
            if va == u32::MAX || vb == u32::MAX {
                return None;
            }
            cm.push_facet(&[va, vb], flab);
        }
    }

    // Vertical boundary & interface facets.
    for j in 0..ny_cells {
        let mid_y = 0.5 * (ys[j] + ys[j + 1]);
        for i in 0..nx {
            let left = (i > 0).then(|| cell_dom[j * nx_cells + (i - 1)]).flatten();
            let right = (i < nx_cells).then(|| cell_dom[j * nx_cells + i]).flatten();
            if left == right {
                continue;
            }
            let flab = find_edge_label(true, xs[i], mid_y)?;
            let va = vert_map[j * nx + i];
            let vb = vert_map[(j + 1) * nx + i];
            if va == u32::MAX || vb == u32::MAX {
                return None;
            }
            cm.push_facet(&[va, vb], flab);
        }
    }

    cm.check().ok()?;
    Some(cm)
}

/// Identifies sharp material-interface corner vertices (in world 2D `(x, z)` coordinates) where
/// `>= 3` edges meet or adjacent edges turn by more than 15 degrees (or change curve type).
fn interface_corner_points_2d(ev: &Evaluated, labels: &LabelMap) -> Vec<[f64; 2]> {
    let cx = ev.complex();
    let mut dom_of_reg: Vec<Option<i32>> = vec![None; ev.regions().len()];
    for d in &labels.domains {
        if !matches!(d.kind, RegionKind::Hole | RegionKind::Void) {
            if let Some(slot) = dom_of_reg.get_mut(d.region as usize) {
                *slot = Some(d.id);
            }
        }
    }
    let to2_world = |p: [f64; 3]| -> [f64; 2] {
        let w = cx.wv(p);
        [w[0], w[2]]
    };

    let nv = cx.vertices.len();
    let mut incident: Vec<Vec<(usize, [f64; 2], bool)>> = vec![Vec::new(); nv];
    let mut touches_iface = vec![false; nv];

    for (ei, ed) in ev.edges().iter().enumerate() {
        let (curve, t0, t1) = cx.curve_of(ei as u32);
        let dl = ed
            .left
            .and_then(|r| dom_of_reg.get(r as usize).copied().flatten());
        let dr = ed
            .right
            .and_then(|r| dom_of_reg.get(r as usize).copied().flatten());
        let is_iface = dl != dr && (dl.is_some() && dr.is_some());
        let is_hole_bnd = matches!((dl, dr), (Some(_), None) | (None, Some(_)));
        let is_line = matches!(curve, Curve::Line { .. });

        let tg0_2 = curve.tangent(t0);
        let tg1_2 = curve.tangent(t1);
        let d0 = to2_world([tg0_2[0], tg0_2[1], 0.0]);
        let d1 = to2_world([-tg1_2[0], -tg1_2[1], 0.0]);
        let n0 = d0[0].hypot(d0[1]).max(1e-30);
        let n1 = d1[0].hypot(d1[1]).max(1e-30);
        let v0_dir = [d0[0] / n0, d0[1] / n0];
        let v1_dir = [d1[0] / n1, d1[1] / n1];

        let a = ed.v0 as usize;
        let b = ed.v1 as usize;
        if a < nv && b < nv {
            if is_iface {
                touches_iface[a] = true;
                touches_iface[b] = true;
            }
            if is_iface || is_hole_bnd {
                incident[a].push((ei, v0_dir, is_line));
                incident[b].push((ei, v1_dir, is_line));
            }
        }
    }

    let cos_15_deg = (15.0_f64.to_radians()).cos();
    let mut corners = Vec::new();
    for v in 0..nv {
        if !touches_iface[v] {
            continue;
        }
        let inc = &incident[v];
        let is_corner = if inc.len() >= 3 {
            true
        } else if inc.len() == 2 {
            let d0 = inc[0].1;
            let d1 = inc[1].1;
            // Smooth continuation has outgoing tangents nearly anti-parallel (dot ~ -1).
            let dot = d0[0] * d1[0] + d0[1] * d1[1];
            let straight_cont = dot < -cos_15_deg;
            !straight_cont || inc[0].2 != inc[1].2
        } else {
            false
        };
        if is_corner {
            corners.push(to2_world(cx.vertices[v].p));
        }
    }
    corners
}

/// General 2D fallback for non-rectilinear or curved multi-region outlines: adapts a triangular
/// `CellMesh<2>` isotropically toward sharp material-interface corners (`sigma * h` near corners,
/// graded linearly back to `h` with slope `0.4`), and restores curved geometry when
/// `curved && geom_order >= 2`.
///
/// Non-simplex 2D meshes (e.g. meshes carrying structured quad PML layers) or geometries without
/// sharp material-interface corners are returned unchanged.
pub fn grade_tri_mesh_2d_corners(
    cm2: &CellMesh<2>,
    ev: Arc<Evaluated>,
    labels: &LabelMap,
    h: f64,
    sigma: f64,
    curved: bool,
    geom_order: u8,
) -> Result<CellMesh<2>, String> {
    if cm2.n_cells() == 0 || !cm2.is_pure_simplex() || !(h > 0.0 && h.is_finite()) {
        return Ok(cm2.clone());
    }
    let corners = interface_corner_points_2d(&ev, labels);
    if corners.is_empty() {
        return Ok(cm2.clone());
    }
    let Some(sm_work) = cm2.as_simplex() else {
        return Ok(cm2.clone());
    };
    let sm = SimplexMesh::new(
        2,
        sm_work.points.iter().flatten().copied().collect(),
        sm_work.cells,
        sm_work.cell_label,
        sm_work.facets,
        sm_work.facet_label,
    );
    let mg = MeshedGeom {
        mesh: sm,
        cells: None,
        labels: labels.clone(),
        eval: Arc::clone(&ev),
        warnings: Vec::new(),
    };

    let s = sanitize_sigma(sigma);
    let h_corner = (s * h).max(0.05 * h);
    let grade = 0.4;
    let np = mg.mesh.n_points();
    let mut metrics: Vec<Sym<2>> = Vec::with_capacity(np);
    for vi in 0..np {
        let px = mg.mesh.points[2 * vi];
        let py = mg.mesh.points[2 * vi + 1];
        let d_min = corners
            .iter()
            .map(|c| (px - c[0]).hypot(py - c[1]))
            .fold(f64::INFINITY, f64::min);
        let hv = h.min(h_corner + grade * d_min).max(h_corner);
        metrics.push(isotropic::<2>(hv));
    }

    let (adapted, _rep) = adapt_to_metrics(
        mg,
        &metrics,
        &Adaptive {
            scale: 1.0,
            grade,
            max_cells: Some(500_000),
        },
    )?;
    let Mesh::D2(mut out) = adapted.into_exchange_mesh()? else {
        return Err("2D corner grading unexpectedly produced a 3D mesh".into());
    };
    if curved && geom_order >= 2 {
        let crep = curve_high_order_2d(&mut out, &ev, labels, geom_order);
        if crep.inverted_cells > 0 {
            return Err(format!(
                "corner-graded 2D curving left {} inverted cells",
                crep.inverted_cells
            ));
        }
    }
    out.check()?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::meshing::curve_ho::extrude_cell_mesh_3d_ho_with_grading;
    use crate::meshing::geomdrive::{evaluate, mesh_geom_2d, GeomMeshOpts};
    use crate::meshing::mesher::Layer;
    use geom::model::{Axis, Model};
    use std::collections::BTreeMap;

    #[test]
    fn graded_sweep_coords_match_step1_breakpoints() {
        let layers: Vec<RemappedLayer> = vec![
            (
                Layer {
                    thickness: 0.5,
                    n: 2,
                    domain_offset: 0,
                    fill: Some(1),
                },
                BTreeMap::new(),
            ),
            (
                Layer {
                    thickness: 1.0,
                    n: 3,
                    domain_offset: 0,
                    fill: None,
                },
                BTreeMap::new(),
            ),
            (
                Layer {
                    thickness: 0.5,
                    n: 2,
                    domain_offset: 0,
                    fill: Some(1),
                },
                BTreeMap::new(),
            ),
        ];
        let z = graded_sweep_layer_coords(&layers, -1.0, 0.15);
        let expected = [-1.0, -0.575, -0.5, -0.425, 0.425, 0.5, 0.575, 1.0];
        assert_eq!(z.len(), expected.len());
        for (a, b) in z.iter().zip(expected.iter()) {
            assert!((a - b).abs() < 1e-14, "got {a}, expected {b} in {z:?}");
        }
    }

    #[test]
    fn rectilinear_quad_mesh_2d_dielectric_block_7x7_and_extrudes_to_343_hex() {
        let mut m = Model::new_2d();
        let outer = m.rect("outer", (-1.0, -1.0), (1.0, 1.0));
        let inner = m.rect("inner", (-0.5, -0.5), (0.5, 0.5));
        m.overlay_full(
            &[
                ("air", outer, RegionKind::Material, None),
                ("dielectric", inner, RegionKind::Material, None),
            ],
            &[],
        );
        let ev = evaluate(&m.list).expect("eval 2d block");
        let labels = ev.label_map().expect("labels");
        let cm2 = build_graded_rectilinear_quad_mesh_2d(&ev, &labels, 0.85, 0.15)
            .expect("eligible rectilinear geometry");
        assert_eq!(cm2.n_cells(), 49);
        assert!(cm2.types.iter().all(|&t| t == CellType::Quad));
        let d_air = labels.domain("air").unwrap();
        let d_diel = labels.domain("dielectric").unwrap();
        let n_diel = cm2.label.iter().filter(|&&l| l == d_diel).count();
        let n_air = cm2.label.iter().filter(|&&l| l == d_air).count();
        assert_eq!(n_diel, 9);
        assert_eq!(n_air, 40);
        // 4 * 7 outer boundary edges + 4 * 3 material interface edges = 40 facets.
        assert_eq!(cm2.n_facets(), 40);

        let layers: Vec<RemappedLayer> = vec![
            (
                Layer {
                    thickness: 0.5,
                    n: 2,
                    domain_offset: 0,
                    fill: Some(d_air),
                },
                BTreeMap::new(),
            ),
            (
                Layer {
                    thickness: 1.0,
                    n: 3,
                    domain_offset: 0,
                    fill: None,
                },
                BTreeMap::new(),
            ),
            (
                Layer {
                    thickness: 0.5,
                    n: 2,
                    domain_offset: 0,
                    fill: Some(d_air),
                },
                BTreeMap::new(),
            ),
        ];
        let (cm3, rep) = extrude_cell_mesh_3d_ho_with_grading(
            &cm2,
            &layers,
            -1.0,
            Axis::Z,
            Some((&ev, &labels)),
            true,
        )
        .expect("graded extrusion");
        assert_eq!(cm3.n_cells(), 343);
        assert!(cm3.types.iter().all(|&t| t == CellType::Hex));
        assert_eq!(rep.inverted_cells, 0);
        let n_diel_3 = cm3.label.iter().filter(|&&l| l == d_diel).count();
        assert_eq!(n_diel_3, 27);
    }

    #[test]
    fn non_rectilinear_fallback_grades_tri_mesh_and_preserves_curved_ho() {
        let mut m = Model::new_2d();
        let outer = m.circle("outer", (0.0, 0.0), 1.0);
        let inner = m.rect("inner", (-0.4, -0.4), (0.4, 0.4));
        m.overlay_full(
            &[
                ("air", outer, RegionKind::Material, None),
                ("core", inner, RegionKind::Material, None),
            ],
            &[],
        );
        let ev = evaluate(&m.list).expect("eval circle+rect");
        let labels = ev.label_map().expect("labels");
        assert!(
            build_graded_rectilinear_quad_mesh_2d(&ev, &labels, 0.35, 0.15).is_none(),
            "curved outer boundary must fall back"
        );
        let g = mesh_geom_2d(ev, &GeomMeshOpts::new(0.35)).expect("mesh circle+rect");
        let Mesh::D2(cm2) = g.into_exchange_mesh().unwrap() else {
            panic!("expected 2D mesh");
        };
        let n_before = cm2.n_cells();
        let graded = grade_tri_mesh_2d_corners(&cm2, g.eval, &labels, 0.35, 0.15, true, 3)
            .expect("corner grading fallback");
        assert!(graded.n_cells() > n_before);
        assert!(graded.geom_order() >= 2);
        graded.check().expect("graded curved 2d check");
    }
}
