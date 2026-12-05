// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Shared deterministic key helpers and Teixeira-Chew / Collino-Monk ray-invariance validation
//! across structured PML mesh builders (`pml_box`, `pml_cyl`, `pml_sphere`, `pml_geom`, `pml_geom3`).

pub use crate::adapt::work::{facet_key, FacetKey};
pub use crate::mesh::cells::canonical_quad_face;
use geom::complex::FaceGeom;
use geom::eval::Evaluated;
use geom::math::{dist2, dot2, dot3, norm3, sub2, sub3, unit3};
use geom::model::{PmlCoordKind, RegionKind};
use geom::prim::Body;

/// Converts `D` coordinates into canonical IEEE bit patterns (`-0.0 == +0.0`) for `BTreeMap` vertex lookup.
#[inline]
pub fn key_bits<const D: usize>(p: &[f64; D]) -> [u64; D] {
    std::array::from_fn(|a| (p[a] + 0.0).to_bits())
}

/// Validates Teixeira-Chew / Collino-Monk analytic-continuation ray invariance (`d_u eps == 0`)
/// across all curvilinear absorbing-layer boundaries (`Spherical` and `Cylindrical`).
pub fn validate_pml_ray_invariance(ev: &Evaluated) -> Result<(), String> {
    let pml = ev.pml_regions();
    if pml.is_empty() {
        return Ok(());
    }
    let cx = ev.complex();
    let scene = ev.scene();
    let dim = ev.list.dim as usize;
    let tol = (1e-5 * ev.bounds().diagonal()).max(1e-12);

    // 1. Validate Spherical PMLs
    let spherical: Vec<_> = pml
        .iter()
        .filter(|p| p.coord == PmlCoordKind::Spherical)
        .collect();
    if !spherical.is_empty() {
        let p0 = spherical[0];
        let center = p0.center;
        let r_in = p0.r_in;
        let mut parents: Vec<u32> = spherical.iter().filter_map(|p| p.parent).collect();
        parents.sort_unstable();
        parents.dedup();

        let sheet_violates = dim == 3
            && scene.sheets.iter().any(|s| {
                let sb = s.expr.bbox(&scene.prims);
                if sb.is_empty() {
                    return false;
                }
                let dz = s.z - center[2];
                if dz.abs() > r_in + tol {
                    return false;
                }
                let r_slice = (r_in * r_in - dz * dz).max(0.0).sqrt();
                let d_max = [sb.lo[0], sb.hi[0]]
                    .into_iter()
                    .flat_map(|x| {
                        [sb.lo[1], sb.hi[1]]
                            .into_iter()
                            .map(move |y| (x - center[0]).hypot(y - center[1]))
                    })
                    .fold(0.0_f64, f64::max);
                d_max >= r_slice - tol
            });

        let mut non_radial_2d = false;
        if dim == 2 && parents.len() > 1 {
            for (ei, e) in cx.edges.iter().enumerate() {
                let (Some(l), Some(r)) = (e.left, e.right) else {
                    continue;
                };
                if cx.regions[l as usize].kind == RegionKind::Pml
                    || cx.regions[r as usize].kind == RegionKind::Pml
                {
                    continue;
                }
                let (c_curve, t0, t1) = cx.curve_of(ei as u32);
                let p_start = cx.wv([c_curve.eval(t0)[0], c_curve.eval(t0)[1], 0.0]);
                let p_end = cx.wv([c_curve.eval(t1)[0], c_curve.eval(t1)[1], 0.0]);
                let d_start = ((p_start[0] - center[0]).hypot(p_start[2] - center[2]) - r_in).abs();
                let d_end = ((p_end[0] - center[0]).hypot(p_end[2] - center[2]) - r_in).abs();
                if d_start <= tol || d_end <= tol {
                    let p_hit = if d_start <= tol { p_start } else { p_end };
                    let r_hat = unit3([p_hit[0] - center[0], 0.0, p_hit[2] - center[2]]);
                    for n in cx.facet_normals(ei as u32) {
                        if dot3(n, r_hat).abs() > 1e-3 {
                            non_radial_2d = true;
                        }
                    }
                }
            }
        }

        let multi_mat_3d = dim == 3
            && (parents.len() > 1
                || cx.faces.iter().any(|f| {
                    let (Some(a), Some(b)) = (f.first, f.second) else { return false };
                    if cx.regions[a as usize].kind == RegionKind::Pml
                        || cx.regions[b as usize].kind == RegionKind::Pml
                    {
                        return false;
                    }
                    let fb = f.bbox;
                    let d_max = [fb.lo[0], fb.hi[0]]
                        .into_iter()
                        .flat_map(|x| {
                            [fb.lo[1], fb.hi[1]].into_iter().flat_map(move |y| {
                                [fb.lo[2], fb.hi[2]].into_iter().map(move |z| norm3(sub3([x, y, z], center)))
                            })
                        })
                        .fold(0.0_f64, f64::max);
                    d_max >= r_in - tol
                        && !matches!(f.geom, FaceGeom::Quadric(Body::Sphere { c, .. }) if norm3(sub3(cx.wv(c), center)) <= tol)
                }));

        if sheet_violates || non_radial_2d || multi_mat_3d {
            return Err(format!(
                "Spherical PML violates analytic-continuation ray invariance (d_R eps != 0): multiple material layers or off-center interfaces/sheets intersect the spherical boundary R = {:.3e} m around center ({:.3e}, {:.3e}, {:.3e}). Use Cylindrical PML (coord = Cylindrical) for horizontally layered wafers/disks, or Cartesian PML (coord = Cartesian) when waveguides/conductors pierce the boundary.",
                r_in, center[0], center[1], center[2]
            ));
        }
    }

    // 2. Validate Cylindrical PMLs
    let cylindrical: Vec<_> = pml
        .iter()
        .filter(|p| p.coord == PmlCoordKind::Cylindrical && p.r_in > 0.0)
        .collect();
    if !cylindrical.is_empty() {
        let p0 = cylindrical[0];
        let center = p0.center;
        let r_in = p0.r_in;

        if dim == 2 {
            if p0.axis[1].abs() > 0.9 {
                let mut non_radial_2d = false;
                for (ei, e) in cx.edges.iter().enumerate() {
                    let (Some(l), Some(r)) = (e.left, e.right) else {
                        continue;
                    };
                    if cx.regions[l as usize].kind == RegionKind::Pml
                        || cx.regions[r as usize].kind == RegionKind::Pml
                    {
                        continue;
                    }
                    let (c_curve, t0, t1) = cx.curve_of(ei as u32);
                    let p_start = cx.wv([c_curve.eval(t0)[0], c_curve.eval(t0)[1], 0.0]);
                    let p_end = cx.wv([c_curve.eval(t1)[0], c_curve.eval(t1)[1], 0.0]);
                    let d_start =
                        ((p_start[0] - center[0]).hypot(p_start[2] - center[2]) - r_in).abs();
                    let d_end = ((p_end[0] - center[0]).hypot(p_end[2] - center[2]) - r_in).abs();
                    if d_start <= tol || d_end <= tol {
                        let p_hit = if d_start <= tol { p_start } else { p_end };
                        let r_hat = unit3([p_hit[0] - center[0], 0.0, p_hit[2] - center[2]]);
                        for n in cx.facet_normals(ei as u32) {
                            if dot3(n, r_hat).abs() > 1e-3 {
                                non_radial_2d = true;
                            }
                        }
                    }
                }
                if non_radial_2d {
                    return Err(format!(
                        "Cylindrical PML violates analytic-continuation ray invariance (d_r eps != 0): a non-radial material interface or layered substrate plane intersects the 2D circular boundary r = {:.3e} m. Use Cartesian PML (coord = Cartesian) for 2D layered-wafer cross-sections or piercing waveguides.",
                        r_in
                    ));
                }
            }
        } else if let Some(st) = &cx.stack {
            let c_iv = cx.iv(center);
            let c2 = [c_iv[0], c_iv[1]];
            let barrel_edges: Vec<(usize, bool)> = st
                .overlay
                .edges
                .iter()
                .enumerate()
                .filter_map(|(ei, oe)| {
                    let curve = &st.overlay.curves[oe.curve as usize];
                    let mid = curve.eval(0.5 * (oe.t0 + oe.t1));
                    let p0 = curve.eval(oe.t0);
                    let p1 = curve.eval(oe.t1);
                    if (dist2(mid, c2) - r_in).abs() <= tol
                        && (dist2(p0, c2) - r_in).abs() <= tol
                        && (dist2(p1, c2) - r_in).abs() <= tol
                    {
                        let n2 = st.overlay.edge_normal(ei as u32, 0.5 * (oe.t0 + oe.t1));
                        let r_dir = sub2(mid, c2);
                        Some((ei, dot2(n2, r_dir) >= 0.0))
                    } else {
                        None
                    }
                })
                .collect();

            if !barrel_edges.is_empty() {
                let z_min = cylindrical
                    .iter()
                    .map(|p| p.z_range[0])
                    .fold(f64::INFINITY, f64::min);
                let z_max = cylindrical
                    .iter()
                    .map(|p| p.z_range[1])
                    .fold(f64::NEG_INFINITY, f64::max);
                for l in &st.layers {
                    if l.z1 <= z_min + tol || l.z0 >= z_max - tol {
                        continue;
                    }
                    let mut layer_barrel_regs: Vec<Option<u32>> = vec![];
                    for &(ei, left_is_inner) in &barrel_edges {
                        let oe = &st.overlay.edges[ei];
                        let inner_cell = if left_is_inner { oe.left } else { oe.right };
                        let reg = inner_cell.and_then(|c| l.region_of[c as usize]);
                        if !layer_barrel_regs.contains(&reg) {
                            layer_barrel_regs.push(reg);
                        }
                    }
                    if layer_barrel_regs.len() > 1 {
                        return Err(format!(
                            "Cylindrical PML violates analytic-continuation ray invariance (d_r eps != 0): a waveguide or non-axisymmetric region pierces the cylindrical barrel wall r = {:.3e} m in layer z = [{:.3e}, {:.3e}] m. Use Cartesian PML (coord = Cartesian) when waveguides or strips pierce the boundary.",
                            r_in, l.z0, l.z1
                        ));
                    }
                }
            }

            for s in &scene.sheets {
                let mut n_in = 0usize;
                let mut n_out = 0usize;
                for &(ei, _) in &barrel_edges {
                    let oe = &st.overlay.edges[ei];
                    let curve = &st.overlay.curves[oe.curve as usize];
                    let mid = curve.eval(0.5 * (oe.t0 + oe.t1));
                    let r_dir = sub2(mid, c2);
                    let d = r_dir[0].hypot(r_dir[1]).max(1e-30);
                    let p2 = [
                        mid[0] - 4.0 * tol * r_dir[0] / d,
                        mid[1] - 4.0 * tol * r_dir[1] / d,
                    ];
                    let hit = s.expr.eval(&|pi| scene.prims[pi].sdf_near(p2, 0.0) < 0.0);
                    if hit {
                        n_in += 1;
                    } else {
                        n_out += 1;
                    }
                }
                for k in 0..72 {
                    let th = std::f64::consts::TAU * (k as f64 + 0.5) / 72.0;
                    let p2 = [
                        c2[0] + (r_in - 4.0 * tol) * th.cos(),
                        c2[1] + (r_in - 4.0 * tol) * th.sin(),
                    ];
                    let hit = s.expr.eval(&|pi| scene.prims[pi].sdf_near(p2, 0.0) < 0.0);
                    if hit {
                        n_in += 1;
                    } else {
                        n_out += 1;
                    }
                }
                if n_in > 0 && n_out > 0 {
                    return Err(format!(
                        "Cylindrical PML violates analytic-continuation ray invariance (d_r eps != 0): conductive Sheet '{}' at z = {:.3e} m pierces the cylindrical barrel wall r = {:.3e} m over a partial azimuth arc. Use Cartesian PML (coord = Cartesian) when CPW lines or conductive traces pierce the boundary.",
                        s.name, s.z, r_in
                    ));
                }
            }
        }
    }
    Ok(())
}
