// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Conformal 3D sheet-stack mesher for layer-stack models containing 2D zero-thickness sheets (`Op::Sheet`).
//!
//! When a 3D model contains embedded 2D conductive sheets (superconducting transmon pads, CPW resonators,
//! Josephson junction straps, ground planes with flux-trap holes), an unstructured BCC lattice mesher cannot
//! conform to 100 nm planar features inside a 10 mm die without billions of cells. Instead, this mesher
//! exploits the exact prismatic layer-stack structure produced by `geom::stack::build`:
//!
//! 1. **Conformal 2D PSLG Triangulation & Coplanar Gap Proximity Sizing**: `stack.overlay` is the common 2D planar
//!    arrangement of all 3D layers and all 2D sheets (with shared contact corners pinned by `geom::poly_batch`).
//!    Optional `gap_cells` auto-detects narrow coplanar gaps between facing sheet perimeters via an AABB-pruned
//!    segment-distance pass and refines both rims symmetrically. Every 1D edge of `stack.overlay` is discretized
//!    once with graded chord spacing, then triangulated via `spade` CDT + Ruppert refinement (`mesher::mesh_chains`).
//!    Adjacent sheets and gaps share exact boundary vertices with 0 T-junctions.
//! 2. **Graded Z-Slab Subdivision**: Each 3D layer `[z0, z1]` is subdivided into horizontal z-slabs that match
//!    the local sheet size `dz` at sheet planes `z_s` and grow smoothly by `1.35x` per step away from `z_s` up to
//!    the layer's target element size `h_layer`.
//! 3. **Conformal Dompierre Prism Splitting & Vertical Coarsening (`z_coarsen`)**: Active 2D triangles in each z-slab
//!    are extruded into triangular prisms and split into 3 tetrahedra using deterministic Dompierre diagonals. When
//!    `z_coarsen` is enabled, slabs within `|z - z_sheet| <= 4 * h_sheet` (at least 2 slabs per side) keep the fine
//!    2D triangulation `M_0`, while outer slabs apply maximal independent-set 2D half-edge collapses bridged by 100%
//!    conforming pure-tetrahedral 3-tet / 2-tet transition slabs.
//! 4. **Single-Facet Emission**: Every outer boundary, material interface (`"rb|ra"` on uncovered cells), and
//!    2D sheet cap triangle (`"<sheet>"` on covered cells) is emitted **exactly once** into `SimplexMesh::facets`
//!    with its 1-based `LabelMap` boundary id.

use crate::adapt::drive::AdaptReport;
use crate::mesh::SimplexMesh;
use crate::meshing::geomdrive::MeshedGeom;
use crate::meshing::physics_size::PhysicsSizing;
use crate::meshing::{MeshPlan, Sizing};
use geom::complex::{EdgeGeom, FaceGeom};
use geom::eval::Evaluated;
use geom::math::{cross3, dist2, dot3, sub3, V2, V3};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};

mod bvh;
mod post_enrich;
mod sizing;
mod z_grading;

pub use post_enrich::apply_sheet_post_enrichment;
pub use sizing::build_sized_overlay_mesh_2d;
pub use z_grading::subdivide_z_interval;

use bvh::{cross2_pts, det3, Bvh2, BvhItem2};
use post_enrich::apply_quarter_point_on_meshed_geom;
use sizing::{build_overlay_mesh_2d_with_sizing, compute_sheet3d_sizing, Sheet3dSizing};
use z_grading::{coarsen_2d_once, subdivide_z_interval_far, Level2D};
#[allow(clippy::too_many_arguments)]
fn extrude_overlay_2d_inner(
    ev: Evaluated,
    mut labels: geom::labels::LabelMap,
    m2: &SimplexMesh,
    plan: &MeshPlan,
    sz: &Sheet3dSizing,
    waves: Option<(&Sizing, &PhysicsSizing)>,
    sheet_dz_override: Option<f64>,
    infer_dz_from_m2: bool,
    mut warnings: Vec<String>,
) -> Result<MeshedGeom, String> {
    if ev.list.dim != 3 || m2.dim != 2 {
        return Err(
            "extrude_overlay_2d requires a 3D Evaluated model and a 2D overlay mesh".into(),
        );
    }
    let cx = ev.complex();
    let st = cx
        .stack
        .as_ref()
        .ok_or("3D sheet mesher requires a prismatic layer stack")?;
    let ov = &st.overlay;
    let tol = cx.tol;
    let h_global = sz.h_global;
    let eff_max_cells = sz.eff_max_cells;
    let meshable = &sz.meshable;
    let region_h = &sz.region_h;
    let face_h = &sz.face_h;
    let edge3_h = &sz.edge3_h;
    let cell_h = &sz.cell_h;
    let ov_edge_h = &sz.ov_edge_h;
    let nf = cx.faces.len();

    // Map every 2D mesh edge separating distinct overlay cells (or the outer boundary) to its overlay edge id
    let ntri2 = m2.n_cells();
    let tri_ov_cell: Vec<usize> = m2.cell_labels.iter().map(|&l| (l - 1) as usize).collect();
    let mut edge2_sides: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    for (ti, &c) in tri_ov_cell.iter().enumerate() {
        let v = m2.cell(ti);
        for (a, b) in [(v[0], v[1]), (v[1], v[2]), (v[2], v[0])] {
            edge2_sides.entry((a.min(b), a.max(b))).or_default().push(c);
        }
    }
    let pt2 = |v: u32| -> V2 { [m2.points[2 * v as usize], m2.points[2 * v as usize + 1]] };
    let canon_sides = |a: Option<u32>, b: Option<u32>| -> (Option<u32>, Option<u32>) {
        if a <= b {
            (a, b)
        } else {
            (b, a)
        }
    };
    let mut ov_edges_by_pair: HashMap<(Option<u32>, Option<u32>), Vec<usize>> = HashMap::new();
    for (ei, ed) in ov.edges.iter().enumerate() {
        ov_edges_by_pair
            .entry(canon_sides(ed.left, ed.right))
            .or_default()
            .push(ei);
    }
    let mut ov_pair_bvh: HashMap<(Option<u32>, Option<u32>), Bvh2> = HashMap::new();
    for (&pair_k, list) in &ov_edges_by_pair {
        if list.len() > 16 {
            let bvh = Bvh2::build(
                list.iter()
                    .map(|&ei| BvhItem2 {
                        id: ei,
                        bbox: ov.edges[ei].bbox,
                        min_h: 0.0,
                    })
                    .collect(),
            );
            ov_pair_bvh.insert(pair_k, bvh);
        }
    }
    let all_ov_edge_bvh = Bvh2::build(
        ov.edges
            .iter()
            .enumerate()
            .map(|(ei, ed)| BvhItem2 {
                id: ei,
                bbox: ed.bbox,
                min_h: 0.0,
            })
            .collect(),
    );

    let mut bnd_edges2: Vec<(u32, u32, u32)> = Vec::new();
    let mut edge_list: Vec<((u32, u32), Vec<usize>)> = edge2_sides.into_iter().collect();
    edge_list.sort_by_key(|x| x.0);
    for &((a, b), ref sides) in &edge_list {
        let (c0, c1) = match sides.as_slice() {
            [c0] => (Some(*c0 as u32), None),
            [c0, c1] if c0 != c1 => (Some(*c0 as u32), Some(*c1 as u32)),
            _ => continue,
        };
        let (pa, pb) = (pt2(a), pt2(b));
        let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
        let pair_k = canon_sides(c0, c1);
        let best = if let Some(bvh) = ov_pair_bvh.get(&pair_k) {
            bvh.nearest_id(mid, |ei| Some(dist2(ov.project_edge(ei as u32, mid), mid)))
        } else if let Some(list) = ov_edges_by_pair.get(&pair_k) {
            let mut b0: Option<(f64, u32)> = None;
            for &ei in list {
                let d = dist2(ov.project_edge(ei as u32, mid), mid);
                if b0.is_none_or(|(bd, _)| d < bd) {
                    b0 = Some((d, ei as u32));
                }
            }
            b0
        } else {
            None
        }
        .or_else(|| {
            all_ov_edge_bvh.nearest_id(mid, |ei| Some(dist2(ov.project_edge(ei as u32, mid), mid)))
        });
        if let Some((_, oe)) = best {
            bnd_edges2.push((a, b, oe));
        }
    }

    let scene_sheets = &ev.scene().sheets;
    let has_thick_or_etch = scene_sheets
        .iter()
        .any(|s| s.thickness > 0.0 || s.etch_depth > 0.0);

    // Build graded z-slabs across every 3D layer
    let sheet_dz_at_raw = |z_query: f64, default_h: f64| -> Option<f64> {
        let mut has_sheet = false;
        let mut dz = default_h;
        let mut sheet_cells = if infer_dz_from_m2 {
            vec![false; ov.regions.len()]
        } else {
            Vec::new()
        };
        for (fi, f) in cx.faces.iter().enumerate() {
            if let FaceGeom::Cap { cell, z: fz } = f.geom {
                if (fz - z_query).abs() <= tol && f.is_sheet() {
                    has_sheet = true;
                    dz = dz.min(face_h[fi]).min(cell_h[cell as usize]);
                    if infer_dz_from_m2 && (cell as usize) < sheet_cells.len() {
                        sheet_cells[cell as usize] = true;
                    }
                }
            }
        }
        for (ei, e3) in cx.edges3.iter().enumerate() {
            if let EdgeGeom::Horizontal { edge, z: ez } = e3.geom {
                if (ez - z_query).abs() <= tol
                    && e3.faces.iter().any(|&fi| cx.faces[fi as usize].is_sheet())
                {
                    has_sheet = true;
                    dz = dz.min(edge3_h[ei]).min(ov_edge_h[edge as usize]);
                }
            }
        }
        if infer_dz_from_m2 && has_sheet {
            let mut min_m2_edge = default_h;
            for (ti, &ov_c) in tri_ov_cell.iter().enumerate() {
                let in_sheet = ov_c < sheet_cells.len() && sheet_cells[ov_c];
                let in_gap = sz.dielectric_gap_cells.contains(&(ov_c as i32));
                if in_sheet || in_gap {
                    let v = m2.cell(ti);
                    for (a, b) in [(v[0], v[1]), (v[1], v[2]), (v[2], v[0])] {
                        min_m2_edge = min_m2_edge.min(dist2(pt2(a), pt2(b)));
                    }
                }
            }
            dz = dz.min(min_m2_edge.max(default_h * 1e-3));
        }
        if plan.opts.corner_grading && has_sheet {
            for &(zs, ref cs) in &sz.sharp_corners_by_z {
                if (zs - z_query).abs() <= tol {
                    dz = crate::meshing::singularity::coupled_corner_dz(dz, cs);
                }
            }
        }
        if let Some(dz_min) = plan.opts.dz_min {
            if has_sheet {
                dz = dz.max(dz_min).min(default_h);
            }
        }
        if let Some(ovr) = sheet_dz_override {
            if has_sheet {
                dz = ovr.min(default_h);
            }
        }
        has_sheet.then_some(dz)
    };

    let sheet_dz_at = |z: f64, default_h: f64| -> Option<f64> {
        if let Some(dz) = sheet_dz_at_raw(z, default_h) {
            return Some(dz);
        }
        if has_thick_or_etch {
            // Also match trench floor `z_s - t_e` to the parent sheet plane `z_s` so substrate slabs grade smoothly up to trenches.
            for sh in scene_sheets {
                if sh.etch_depth > 0.0 && (z - (sh.z - sh.etch_depth)).abs() <= tol {
                    if let Some(dz) = sheet_dz_at_raw(sh.z, default_h) {
                        return Some(dz);
                    }
                }
            }
        }
        None
    };

    let z_ratio = plan.opts.z_growth_ratio.unwrap_or(1.35);
    let auto_stack_z_coarsen = !cx.has_sheets()
        && region_h
            .iter()
            .enumerate()
            .any(|(r, &rh)| meshable[r] && rh < 0.5 * h_global)
        && st.layers.iter().any(|l| {
            l.region_of.iter().flatten().any(|&r| meshable[r as usize])
                && l.region_of
                    .iter()
                    .flatten()
                    .all(|&r| !meshable[r as usize] || region_h[r as usize] >= 0.5 * h_global)
        });
    let use_z_coarsen = plan.opts.z_coarsen || auto_stack_z_coarsen;
    // (layer_idx, z0, z1, dz0, dz1, has_sheet_z0, has_sheet_z1, h_layer, is_thin_sheet_slab, min_subslabs)
    type ActiveLayerSpec = (usize, f64, f64, f64, f64, bool, bool, f64, bool, usize);
    let mut active_layers: Vec<ActiveLayerSpec> = Vec::new();
    for (k, l) in st.layers.iter().enumerate() {
        let active_in_layer = l.region_of.iter().flatten().any(|&r| meshable[r as usize]);
        if !active_in_layer {
            continue;
        }
        let span = (l.z1 - l.z0).max(0.0);
        let h_layer_xy = l
            .region_of
            .iter()
            .flatten()
            .filter(|&&r| meshable[r as usize])
            .map(|&r| region_h[r as usize])
            .fold(h_global, f64::min);
        let max_min_layers = l
            .region_of
            .iter()
            .flatten()
            .filter(|&&r| meshable[r as usize])
            .map(|&r| sz.region_min_layers.get(r as usize).copied().unwrap_or(0.0))
            .fold(0.0_f64, f64::max);
        let min_subslabs = if max_min_layers > 0.0 {
            max_min_layers.ceil().max(1.0) as usize
        } else {
            0
        };
        let h_layer = if min_subslabs > 0 && span > 0.0 {
            h_layer_xy.min(span / (min_subslabs as f64))
        } else {
            h_layer_xy
        };
        let sdz0 = sheet_dz_at(l.z0, h_layer);
        let sdz1 = sheet_dz_at(l.z1, h_layer);
        let dz0 = sdz0.unwrap_or(h_layer);
        let dz1 = sdz1.unwrap_or(h_layer);
        let is_thin_sheet_slab = has_thick_or_etch
            && span <= 1.5 * dz0.min(dz1).min(h_layer)
            && (l.is_conductor_cavity.iter().any(|&b| b)
                || scene_sheets.iter().any(|sh| {
                    (sh.thickness > 0.0 && l.z0 >= sh.z - tol && l.z1 <= sh.z + sh.thickness + tol)
                        || (sh.etch_depth > 0.0
                            && l.z0 >= sh.z - sh.etch_depth - tol
                            && l.z1 <= sh.z + tol)
                }));
        active_layers.push((
            k,
            l.z0,
            l.z1,
            dz0,
            dz1,
            sdz0.is_some(),
            sdz1.is_some(),
            h_layer,
            is_thin_sheet_slab,
            min_subslabs,
        ));
    }
    if !cx.has_sheets() && active_layers.len() >= 2 {
        let dz_floor = (1e-3 * h_global).max(plan.opts.dz_min.unwrap_or(0.0));
        for i in 0..active_layers.len() - 1 {
            let z_hi = active_layers[i].2;
            let z_lo = active_layers[i + 1].1;
            if (z_hi - z_lo).abs() <= tol {
                let span_a = (active_layers[i].2 - active_layers[i].1).max(0.0);
                let span_b = (active_layers[i + 1].2 - active_layers[i + 1].1).max(0.0);
                let dz_a = active_layers[i].7.min(span_a).max(dz_floor);
                let dz_b = active_layers[i + 1].7.min(span_b).max(dz_floor);
                let shared = dz_a.min(dz_b);
                if shared < active_layers[i].4 {
                    active_layers[i].4 = shared;
                    active_layers[i].6 = true;
                }
                if shared < active_layers[i + 1].3 {
                    active_layers[i + 1].3 = shared;
                    active_layers[i + 1].5 = true;
                }
            }
        }
    }
    if active_layers.is_empty() {
        return Err("the 3D model has no active layers to mesh".into());
    }
    if let Some(max_slabs) = plan.opts.max_z_slabs {
        if max_slabs < active_layers.len() {
            return Err(format!(
                "max_z_slabs ({max_slabs}) is less than the number of active stack layers ({}) required to preserve layer interfaces",
                active_layers.len()
            ));
        }
    }
    // Phase 1 (`preserve_sheet_dz = true`): keep near-sheet `dz` anchored at `dz_min` while accelerating
    // bulk `h_layer` and geometric growth `z_ratio` so narrow-gap sheets do not suffer vertical stretching.
    // Phase 2 (`preserve_sheet_dz = false`): fallback only if even steep geometric grading still exceeds `max_z_slabs`.
    let build_layer_zs = |alpha: f64, preserve_sheet_dz: bool| -> Vec<(usize, Vec<f64>)> {
        active_layers
            .iter()
            .map(
                |&(
                    k,
                    z0,
                    z1,
                    dz0,
                    dz1,
                    has_s0,
                    has_s1,
                    h_layer,
                    is_thin_sheet_slab,
                    min_subslabs,
                )| {
                    if is_thin_sheet_slab && min_subslabs <= 1 {
                        return (k, vec![z0, z1]);
                    }
                    let span = (z1 - z0).max(0.0);
                    let (d0, d1, hl, rt) = if alpha <= 1.0 {
                        (dz0, dz1, h_layer, z_ratio)
                    } else if preserve_sheet_dz {
                        let bulk_alpha = if !has_s0 && !has_s1 {
                            alpha * alpha
                        } else {
                            alpha
                        };
                        let d0_eff = if has_s0 {
                            dz0.min(span)
                        } else {
                            (dz0 * bulk_alpha).min(span)
                        };
                        let d1_eff = if has_s1 {
                            dz1.min(span)
                        } else {
                            (dz1 * bulk_alpha).min(span)
                        };
                        let hl_eff = (h_layer * bulk_alpha).min(span);
                        let rt_eff = (z_ratio * alpha.powf(0.45)).min(8.0);
                        (d0_eff, d1_eff, hl_eff, rt_eff)
                    } else {
                        (
                            (dz0 * alpha).min(span),
                            (dz1 * alpha).min(span),
                            (h_layer * alpha).min(span),
                            (z_ratio + 0.15 * (alpha - 1.0)).min(8.0),
                        )
                    };
                    let mut zs = if use_z_coarsen {
                        subdivide_z_interval_far(z0, z1, d0, d1, hl, rt)
                    } else {
                        subdivide_z_interval(z0, z1, d0, d1, hl, rt)
                    };
                    if min_subslabs > 1 && zs.len().saturating_sub(1) < min_subslabs && span > 0.0 {
                        zs = (0..=min_subslabs)
                            .map(|i| {
                                if i == 0 {
                                    z0
                                } else if i == min_subslabs {
                                    z1
                                } else {
                                    z0 + span * (i as f64) / (min_subslabs as f64)
                                }
                            })
                            .collect();
                    }
                    (k, zs)
                },
            )
            .collect()
    };
    let mut per_layer_zs = build_layer_zs(1.0, true);
    if let Some(max_slabs) = plan.opts.max_z_slabs {
        let count_slabs = |v: &[(usize, Vec<f64>)]| -> usize {
            v.iter().map(|(_, zs)| zs.len().saturating_sub(1)).sum()
        };
        if count_slabs(&per_layer_zs) > max_slabs {
            // Try preserving exact near-sheet `dz` first by increasing far-field `h_layer` & geometric growth `z_ratio`
            let mut preserve_ok = false;
            let mut hi_p = 1.0_f64;
            while hi_p < 64.0 {
                hi_p *= 2.0;
                if count_slabs(&build_layer_zs(hi_p, true)) <= max_slabs {
                    preserve_ok = true;
                    break;
                }
            }
            if preserve_ok {
                let mut lo_a = 1.0_f64;
                let mut hi_a = hi_p;
                let mut best_zs = build_layer_zs(hi_a, true);
                for _ in 0..40 {
                    let mid_a = 0.5 * (lo_a + hi_a);
                    let cand = build_layer_zs(mid_a, true);
                    if count_slabs(&cand) <= max_slabs {
                        hi_a = mid_a;
                        best_zs = cand;
                    } else {
                        lo_a = mid_a;
                    }
                }
                per_layer_zs = best_zs;
            } else {
                let mut lo_a = 1.0_f64;
                let mut hi_a = 2.0_f64;
                while count_slabs(&build_layer_zs(hi_a, false)) > max_slabs && hi_a < 1e12 {
                    lo_a = hi_a;
                    hi_a *= 2.0;
                }
                let mut best_zs = build_layer_zs(hi_a, false);
                for _ in 0..48 {
                    let mid_a = 0.5 * (lo_a + hi_a);
                    let cand = build_layer_zs(mid_a, false);
                    if count_slabs(&cand) <= max_slabs {
                        hi_a = mid_a;
                        best_zs = cand;
                    } else {
                        lo_a = mid_a;
                    }
                }
                per_layer_zs = best_zs;
            }
            while count_slabs(&per_layer_zs) > max_slabs {
                let mut best_drop: Option<(f64, usize, usize)> = None;
                for (li, (_, zs)) in per_layer_zs.iter().enumerate() {
                    if zs.len() <= 2 {
                        continue;
                    }
                    let (_, _, _, _, _, has_s0, has_s1, _, _, _) = active_layers[li];
                    for zi in 1..(zs.len() - 1) {
                        // Prefer dropping bulk planes over the first near-sheet plane
                        let near_sheet = (has_s0 && zi == 1) || (has_s1 && zi + 2 == zs.len());
                        let merged_step =
                            (zs[zi + 1] - zs[zi - 1]) * if near_sheet { 1e6 } else { 1.0 };
                        if best_drop.is_none_or(|b| merged_step < b.0) {
                            best_drop = Some((merged_step, li, zi));
                        }
                    }
                }
                let Some((_, li, zi)) = best_drop else { break };
                per_layer_zs[li].1.remove(zi);
            }
        }
    }

    let mut z_planes: Vec<f64> = Vec::new();
    // For each slab interval [z_planes[s], z_planes[s+1]], the 3D layer index `Some(k)` (or `None` across a void gap)
    let mut slab_layer: Vec<Option<usize>> = Vec::new();
    for (k, zs) in per_layer_zs {
        let z0 = st.layers[k].z0;
        if let Some(&last_z) = z_planes.last() {
            if (z0 - last_z).abs() > tol {
                z_planes.push(z0);
                slab_layer.push(None);
            }
        } else {
            z_planes.push(zs[0]);
        }
        for &zk in &zs[1..] {
            z_planes.push(zk);
            slab_layer.push(Some(k));
        }
    }
    if z_planes.len() < 2 {
        return Err("the 3D model has no active layers to mesh".into());
    }
    let nz = z_planes.len();
    let nslab = nz - 1;
    let n_active_slabs = slab_layer.iter().filter(|x| x.is_some()).count();
    if let Some(d_gap) = sz.min_coplanar_gap {
        let mut sheet_zs_all: Vec<f64> = Vec::new();
        for f in &cx.faces {
            if f.is_sheet() {
                if let FaceGeom::Cap { z, .. } = f.geom {
                    if !sheet_zs_all.iter().any(|&zs| (zs - z).abs() <= tol) {
                        sheet_zs_all.push(z);
                    }
                }
            }
        }
        let mut min_adj_dz: Option<f64> = None;
        for s in 0..nslab {
            if slab_layer[s].is_none() {
                continue;
            }
            let (za, zb) = (z_planes[s], z_planes[s + 1]);
            if sheet_zs_all
                .iter()
                .any(|&zs| (za - zs).abs() <= tol || (zb - zs).abs() <= tol)
            {
                let step = (zb - za).abs();
                min_adj_dz = Some(min_adj_dz.map_or(step, |prev| prev.min(step)));
            }
        }
        if let Some(dz_actual) = min_adj_dz {
            if dz_actual > 0.5 * d_gap * (1.0 + 1e-6) {
                warnings.push(format!(
                    "near-sheet z-slab thickness ({dz_actual:.3e} m) exceeds 0.5 * minimum coplanar sheet gap ({d_gap:.3e} m); narrow-gap volumetric capacitance may be overestimated — reduce dz_min (<= {:.3e} m) with max_z_slabs >= 24 and order=2 + singular_edges='quarter_point', or use study_params={{'formulation': 'planar_bem', 'richardson': True}}",
                    0.25 * d_gap
                ));
            }
        }
    }
    let n2 = m2.n_points();

    // Build lookup tables for horizontal cap faces (including 2D sheets) and vertical lateral faces
    let mut face_label: Vec<i32> = (0..nf as u32)
        .map(|fi| {
            labels
                .label_of_edge(fi)
                .ok_or_else(|| format!("face '{}' has no boundary label", cx.facet_name(fi)))
        })
        .collect::<Result<Vec<i32>, String>>()?;
    let face_normal: Vec<V3> = (0..nf as u32)
        .map(|fi| {
            cx.facet_normals(fi)
                .into_iter()
                .next()
                .unwrap_or([0.0, 0.0, 1.0])
        })
        .collect();

    let mut cap_at: HashMap<(u32, usize), usize> = HashMap::new();
    let mut lat_at: HashMap<(u32, usize), usize> = HashMap::new();
    for (fi, f) in cx.faces.iter().enumerate() {
        let eff = |r: Option<u32>| r.filter(|&r| meshable[r as usize]);
        if eff(f.first).is_none() && eff(f.second).is_none() {
            continue;
        }
        match f.geom {
            FaceGeom::Cap { cell, z } => {
                if let Some(zp) = z_planes.iter().position(|&zp| (zp - z).abs() <= tol) {
                    cap_at.insert((cell, zp), fi);
                }
            }
            FaceGeom::Lateral { edge, z0, z1 } => {
                for (k, l) in st.layers.iter().enumerate() {
                    if l.z0 >= z0 - tol && l.z1 <= z1 + tol {
                        lat_at.insert((edge, k), fi);
                    }
                }
            }
            FaceGeom::Quadric(_) | FaceGeom::Planar { .. } => {}
        }
    }

    let active_tris_per_layer: Vec<usize> = (0..st.layers.len())
        .map(|k| {
            tri_ov_cell
                .iter()
                .filter(|&&ov_c| st.layers[k].region_of[ov_c].is_some_and(|r| meshable[r as usize]))
                .count()
        })
        .collect();

    // Canonical Dompierre vertex ordering synchronized across 2D horizontal periodic boundary twins
    // (transitive orbit BFS across all 1D/2D/oblique pairs) and ordered monotonically by quantized
    // 2D coordinates `(qx, qy)` so vertical side-wall quad diagonals agree vertex-for-vertex across
    // all paired source/dest boundaries, corner orbits, and opposite axis-aligned walls.
    let (dompierre_rank, periodic_wall_oes): (Vec<usize>, BTreeSet<u32>) = {
        let mut rank: Vec<usize> = (0..n2).collect();
        let mut per_oes: BTreeSet<u32> = BTreeSet::new();
        if n2 > 0 {
            let (mut blo, mut bhi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
            for v in 0..n2 as u32 {
                let p = pt2(v);
                blo[0] = blo[0].min(p[0]);
                blo[1] = blo[1].min(p[1]);
                bhi[0] = bhi[0].max(p[0]);
                bhi[1] = bhi[1].max(p[1]);
            }
            let xy_ext = (bhi[0] - blo[0]).max(bhi[1] - blo[1]).max(1e-300);
            let qcell = (1e-9 * xy_ext).max(f64::MIN_POSITIVE);
            let qcoord = |val: f64, lo: f64| -> i64 {
                let q = ((val - lo) / qcell).round();
                if q.is_finite() {
                    q.clamp(-1e15, 1e15) as i64
                } else {
                    0
                }
            };
            let coord_key = |v: u32| -> (i64, i64) {
                let p = pt2(v);
                (qcoord(p[0], blo[0]), qcoord(p[1], blo[1]))
            };
            let mut orbit_root: Vec<u32> = (0..n2 as u32).collect();
            let pairs = ev.periodic_pairs();
            if !pairs.is_empty() {
                let mut face_to_oes: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
                for (&(oe, _), &fi) in &lat_at {
                    face_to_oes.entry(fi as u32).or_default().push(oe);
                }
                for (fi, f) in cx.faces.iter().enumerate() {
                    if let FaceGeom::Lateral { edge, .. } = f.geom {
                        face_to_oes.entry(fi as u32).or_default().push(edge);
                    }
                }
                let mut oe_verts: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
                for &(a, b, oe) in &bnd_edges2 {
                    oe_verts.entry(oe).or_default().extend([a, b]);
                }
                let tol2 = 1e-6 * xy_ext;
                let cell2 = (4.0 * tol2).max(f64::MIN_POSITIVE);
                let clamp_coord = |v: f64| -> i64 {
                    let q = (v / cell2).floor();
                    if q.is_finite() {
                        q.clamp(-1e12, 1e12) as i64
                    } else {
                        0
                    }
                };
                let gkey = |p: V2| -> (i64, i64) { (clamp_coord(p[0]), clamp_coord(p[1])) };
                let mut adj: BTreeMap<u32, Vec<(u32, [f64; 2])>> = BTreeMap::new();
                for pp in pairs {
                    if pp.a.kind != geom::select::EntityKind::Faces
                        || pp.b.kind != geom::select::EntityKind::Faces
                        || (pp.translation[0].abs() <= tol2 && pp.translation[1].abs() <= tol2)
                    {
                        continue;
                    }
                    let mut src_v = BTreeSet::new();
                    for &fi in &pp.a.ids {
                        if let Some(oes) = face_to_oes.get(&fi) {
                            for &oe in oes {
                                per_oes.insert(oe);
                                if let Some(vs) = oe_verts.get(&oe) {
                                    src_v.extend(vs.iter().copied());
                                }
                            }
                        }
                    }
                    let mut dst_v = BTreeSet::new();
                    for &fi in &pp.b.ids {
                        if let Some(oes) = face_to_oes.get(&fi) {
                            for &oe in oes {
                                per_oes.insert(oe);
                                if let Some(vs) = oe_verts.get(&oe) {
                                    dst_v.extend(vs.iter().copied());
                                }
                            }
                        }
                    }
                    if src_v.is_empty() || dst_v.is_empty() {
                        continue;
                    }
                    let mut grid: BTreeMap<(i64, i64), Vec<u32>> = BTreeMap::new();
                    for &sv in &src_v {
                        grid.entry(gkey(pt2(sv))).or_default().push(sv);
                    }
                    let sh = [pp.translation[0], pp.translation[1]];
                    for &dv in &dst_v {
                        let pd = pt2(dv);
                        let target = [pd[0] - sh[0], pd[1] - sh[1]];
                        let kt = gkey(target);
                        let mut best: Option<(f64, u32)> = None;
                        for dx in -1..=1 {
                            for dy in -1..=1 {
                                if let Some(bucket) = grid.get(&(kt.0 + dx, kt.1 + dy)) {
                                    for &sv in bucket {
                                        let ps = pt2(sv);
                                        if (ps[0] - target[0]).abs() <= tol2
                                            && (ps[1] - target[1]).abs() <= tol2
                                        {
                                            let d = dist2(ps, target);
                                            if best.is_none_or(|(bd, bv)| {
                                                d < bd || (d == bd && sv < bv)
                                            }) {
                                                best = Some((d, sv));
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        if let Some((_, sv)) = best {
                            if sv != dv {
                                adj.entry(sv).or_default().push((dv, sh));
                                adj.entry(dv).or_default().push((sv, [-sh[0], -sh[1]]));
                            }
                        }
                    }
                }
                for list in adj.values_mut() {
                    list.sort_by_key(|&(nb, _)| nb);
                    list.dedup_by_key(|x| x.0);
                }
                let mut visited = vec![false; n2];
                for root in 0..n2 {
                    let r = root as u32;
                    if visited[root] || !adj.contains_key(&r) {
                        continue;
                    }
                    visited[root] = true;
                    let mut comp = vec![r];
                    let mut q = VecDeque::from([(r, [0.0f64; 2])]);
                    while let Some((cur, sh_cur)) = q.pop_front() {
                        if let Some(nbs) = adj.get(&cur) {
                            for &(nb, step) in nbs {
                                if !visited[nb as usize] {
                                    let sh_nb = [sh_cur[0] + step[0], sh_cur[1] + step[1]];
                                    let pr = pt2(r);
                                    let exp = [pr[0] + sh_nb[0], pr[1] + sh_nb[1]];
                                    if dist2(exp, pt2(nb)) <= 1e-4 * xy_ext {
                                        visited[nb as usize] = true;
                                        comp.push(nb);
                                        q.push_back((nb, sh_nb));
                                    }
                                }
                            }
                        }
                    }
                    if comp.len() >= 2 {
                        comp.sort_by_key(|&v| (coord_key(v), v));
                        let can = comp[0];
                        for v in comp {
                            orbit_root[v as usize] = can;
                        }
                    }
                }
            }
            let mut order: Vec<u32> = (0..n2 as u32).collect();
            order.sort_by_key(|&v| {
                let r = orbit_root[v as usize];
                (coord_key(r), r, coord_key(v), v)
            });
            for (r, &v) in order.iter().enumerate() {
                rank[v as usize] = r;
            }
        }
        (rank, per_oes)
    };

    if !use_z_coarsen {
        let max_cells =
            eff_max_cells.unwrap_or_else(crate::meshing::mesher::effective_max_extrusion_tets);
        let mut projected_tets: u128 = 0;
        for &layer_opt in &slab_layer {
            if let Some(k) = layer_opt {
                projected_tets = projected_tets
                    .saturating_add(3u128.saturating_mul(active_tris_per_layer[k] as u128));
            }
        }
        if projected_tets > max_cells as u128 {
            return Err(format!(
                "3D sheet mesh exceeds max_cells limit: n_tri2={ntri2}, n_slabs={n_active_slabs}, projected_tets={projected_tets} > max_cells={max_cells}; increase h / dz_min / z_growth_ratio, lower max_z_slabs, enable z_coarsen, or raise max_cells"
            ));
        }
        if plan.opts.gap_cells.is_some()
            && (projected_tets > 150_000
                || (eff_max_cells.is_some() && projected_tets * 5 > max_cells as u128))
        {
            warnings.push(format!(
                "3D sheet mesh with gap_cells={:.2} and {n_active_slabs} z-slabs projects {projected_tets} tets (cell count scales ~ n_tri2 * n_slabs); consider enabling z_coarsen=True, capping max_z_slabs, or increasing dz_min",
                plan.opts.gap_cells.unwrap_or(0.0)
            ));
        }
        // Default exact prismatic Dompierre path (bit-identical to baseline when AF-2/5/6 flags are off)
        let mut used_v = vec![u32::MAX; nz * n2];
        for (s, &layer_opt) in slab_layer.iter().enumerate() {
            let Some(k) = layer_opt else { continue };
            let l = &st.layers[k];
            for (ti, &ov_c) in tri_ov_cell.iter().enumerate().take(ntri2) {
                let Some(r) = l.region_of[ov_c] else { continue };
                if !meshable[r as usize] {
                    continue;
                }
                for &v in m2.cell(ti) {
                    used_v[s * n2 + v as usize] = 0;
                    used_v[(s + 1) * n2 + v as usize] = 0;
                }
            }
        }

        let mut points: Vec<f64> = Vec::new();
        let mut n_pts3 = 0u32;
        for zp in 0..nz {
            let z = z_planes[zp];
            for v2 in 0..n2 {
                let slot = &mut used_v[zp * n2 + v2];
                if *slot == 0 {
                    *slot = n_pts3;
                    n_pts3 += 1;
                    let p2 = pt2(v2 as u32);
                    let pw = cx.wv([p2[0], p2[1], z]);
                    points.extend_from_slice(&pw);
                }
            }
        }
        let vid = |v2: u32, zp: usize| -> u32 { used_v[zp * n2 + v2 as usize] };
        let pt3 = |v3: u32| -> V3 {
            let i = 3 * v3 as usize;
            [points[i], points[i + 1], points[i + 2]]
        };

        let mut cells: Vec<u32> = Vec::new();
        let mut cell_labels: Vec<i32> = Vec::new();
        for (s, &layer_opt) in slab_layer.iter().enumerate() {
            let Some(k) = layer_opt else { continue };
            let l = &st.layers[k];
            for (ti, &ov_c) in tri_ov_cell.iter().enumerate().take(ntri2) {
                let Some(r) = l.region_of[ov_c] else { continue };
                if !meshable[r as usize] {
                    continue;
                }
                let dom_id = labels.domains[r as usize].id;
                let mut v = [m2.cell(ti)[0], m2.cell(ti)[1], m2.cell(ti)[2]];
                v.sort_by_key(|&w| dompierre_rank[w as usize]);
                let (b0, b1, b2) = (vid(v[0], s), vid(v[1], s), vid(v[2], s));
                let (t0, t1, t2) = (vid(v[0], s + 1), vid(v[1], s + 1), vid(v[2], s + 1));
                for mut tet in [[b0, b1, b2, t2], [b0, b1, t1, t2], [b0, t0, t1, t2]] {
                    let (p0, p1, p2, p3) = (pt3(tet[0]), pt3(tet[1]), pt3(tet[2]), pt3(tet[3]));
                    if det3(sub3(p1, p0), sub3(p2, p0), sub3(p3, p0)) < 0.0 {
                        tet.swap(1, 2);
                    }
                    cells.extend_from_slice(&tet);
                    cell_labels.push(dom_id);
                }
            }
        }

        let mut facets: Vec<u32> = Vec::new();
        let mut facet_labels: Vec<i32> = Vec::new();
        let mut push_oriented_tri = |mut tri: [u32; 3], fi: usize| {
            let (p0, p1, p2) = (pt3(tri[0]), pt3(tri[1]), pt3(tri[2]));
            let n = cross3(sub3(p1, p0), sub3(p2, p0));
            if dot3(n, face_normal[fi]) < 0.0 {
                tri.swap(1, 2);
            }
            facets.extend_from_slice(&tri);
            facet_labels.push(face_label[fi]);
        };

        for zp in 0..nz {
            for (ti, &ov_c) in tri_ov_cell.iter().enumerate().take(ntri2) {
                if let Some(&fi) = cap_at.get(&(ov_c as u32, zp)) {
                    let v = m2.cell(ti);
                    let tri = [vid(v[0], zp), vid(v[1], zp), vid(v[2], zp)];
                    if tri.iter().all(|&w| w != u32::MAX) {
                        push_oriented_tri(tri, fi);
                    }
                }
            }
        }

        for &(a, b, oe) in &bnd_edges2 {
            let (a, b) = if dompierre_rank[a as usize] <= dompierre_rank[b as usize] {
                (a, b)
            } else {
                (b, a)
            };
            for (s, &layer_opt) in slab_layer.iter().enumerate().take(nslab) {
                let Some(k) = layer_opt else { continue };
                if let Some(&fi) = lat_at.get(&(oe, k)) {
                    let (ba, bb, ta, tb) = (vid(a, s), vid(b, s), vid(a, s + 1), vid(b, s + 1));
                    if [ba, bb, ta, tb].iter().all(|&w| w != u32::MAX) {
                        push_oriented_tri([ba, bb, tb], fi);
                        push_oriented_tri([ba, tb, ta], fi);
                    }
                }
            }
        }

        let emitted_labels: HashSet<i32> = facet_labels.iter().copied().collect();
        let registered_labels: HashSet<i32> = labels.boundaries.iter().map(|b| b.id).collect();
        let mut missing_active: Vec<i32> = cap_at
            .values()
            .chain(lat_at.values())
            .map(|&fi| face_label[fi])
            .filter(|lab| !emitted_labels.contains(lab))
            .collect();
        missing_active.sort_unstable();
        missing_active.dedup();
        if !missing_active.is_empty() {
            return Err(format!(
                "sheet3d facet-label bijection failed (z_coarsen=false): active boundary label(s) {missing_active:?} have 0 emitted facets"
            ));
        }
        let mut orphan_emitted: Vec<i32> = emitted_labels
            .iter()
            .copied()
            .filter(|l| !registered_labels.contains(l))
            .collect();
        orphan_emitted.sort_unstable();
        if !orphan_emitted.is_empty() {
            return Err(format!(
                "sheet3d facet-label bijection failed (z_coarsen=false): emitted orphan boundary label(s) {orphan_emitted:?} absent from LabelMap"
            ));
        }

        let mesh = SimplexMesh::new(3, points, cells, cell_labels, facets, facet_labels);
        let mut g = MeshedGeom {
            mesh,
            cells: None,
            labels,
            eval: std::sync::Arc::new(ev),
            warnings,
        };
        // Cross-Feature Compatibility Rule 4: curve & quarter-point enrich the physical interior FIRST,
        // then extrude structured PML layers in lockstep so PML `edge_nodes` are never overwritten!
        if plan.opts.curved {
            let level_zero = vec![0usize; nz];
            let periodic_twins =
                crate::meshing::curve3::periodic_pairs_from_eval(&g.eval, &g.labels);
            crate::meshing::sheet3d_curve::project_sheet3d_curved_edges_periodic(
                g.eval.complex(),
                m2,
                &bnd_edges2,
                &z_planes,
                &used_v,
                &slab_layer,
                &level_zero,
                &[],
                &periodic_twins,
                &mut g.mesh,
            );
        }
        apply_quarter_point_on_meshed_geom(&mut g, plan, waves);
        g.mesh.check()?;
        g.cells = Some(crate::mesh::Mesh::from_solver_mesh(&g.mesh)?);
        return Ok(g);
    }

    // `z_coarsen = true`: Conforming pure-tetrahedral vertical coarsening away from sheet / fine-region planes
    let mut sheet_plane_info: Vec<(usize, f64, f64, f64)> = Vec::new();
    for (zp, &z) in z_planes.iter().enumerate() {
        if let Some(hs) = sheet_dz_at(z, h_global) {
            let h_local_gap = sz
                .sheet_local_gap_by_z
                .iter()
                .find(|&&(zs, _)| (zs - z).abs() <= tol)
                .map_or(0.0, |&(_, g)| g);
            sheet_plane_info.push((zp, z, hs, h_local_gap));
        }
    }
    if sheet_plane_info.is_empty() {
        let mut fine_plane = vec![None::<f64>; nz];
        for (s, &layer_opt) in slab_layer.iter().enumerate() {
            let Some(k) = layer_opt else { continue };
            let l = &st.layers[k];
            let min_rh = l
                .region_of
                .iter()
                .flatten()
                .filter(|&&r| meshable[r as usize])
                .map(|&r| region_h[r as usize])
                .fold(h_global, f64::min);
            if min_rh < 0.5 * h_global {
                fine_plane[s] = Some(fine_plane[s].map_or(min_rh, |prev| prev.min(min_rh)));
                fine_plane[s + 1] = Some(fine_plane[s + 1].map_or(min_rh, |prev| prev.min(min_rh)));
            }
        }
        for (zp, hs_opt) in fine_plane.into_iter().enumerate() {
            if let Some(hs) = hs_opt {
                sheet_plane_info.push((zp, z_planes[zp], hs, 0.0));
            }
        }
    }

    // Build canonical cap equivalence signature per face:
    // (face name, region pair, pinned boundary id if pinned, sorted group indices)
    let pinned_by_id: HashMap<i32, bool> =
        labels.boundaries.iter().map(|b| (b.id, b.pinned)).collect();
    let mut groups_by_id: HashMap<i32, Vec<usize>> = HashMap::new();
    for (gi, g) in labels.groups.iter().enumerate() {
        for &lab in &g.labels {
            groups_by_id.entry(lab).or_default().push(gi);
        }
    }
    for v in groups_by_id.values_mut() {
        v.sort_unstable();
        v.dedup();
    }
    let face_pinned: Vec<Option<i32>> = face_label
        .iter()
        .map(|&lab| {
            if pinned_by_id.get(&lab).copied().unwrap_or(false) {
                Some(lab)
            } else {
                None
            }
        })
        .collect();
    let face_groups: Vec<Vec<usize>> = face_label
        .iter()
        .map(|lab| groups_by_id.get(lab).cloned().unwrap_or_default())
        .collect();
    let cap_sig_eq = |i0: usize, i1: usize| -> bool {
        cx.faces[i0].name == cx.faces[i1].name
            && cx.faces[i0].first == cx.faces[i1].first
            && cx.faces[i0].second == cx.faces[i1].second
            && face_pinned[i0] == face_pinned[i1]
            && face_groups[i0] == face_groups[i1]
    };

    let ncell = ov.regions.len();
    let mut dsu_parent: Vec<usize> = (0..ncell).collect();
    let dsu_find = |parent: &mut [usize], mut x: usize| -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    };

    let pts2: Vec<V2> = (0..n2 as u32).map(pt2).collect();
    let mut frozen_v = vec![false; n2];
    for &((a, b), ref sides) in &edge_list {
        if sides.len() != 2 {
            frozen_v[a as usize] = true;
            frozen_v[b as usize] = true;
            continue;
        }
        let (c0, c1) = (sides[0], sides[1]);
        if c0 != c1 {
            let diff_layer = st.layers.iter().any(|l| l.region_of[c0] != l.region_of[c1]);
            let diff_non_sheet_cap = (0..nz).any(|zp| {
                if sheet_plane_info.iter().any(|x| x.0 == zp) {
                    return false;
                }
                let f0 = cap_at
                    .get(&(c0 as u32, zp))
                    .filter(|&&fi| !cx.faces[fi].is_sheet());
                let f1 = cap_at
                    .get(&(c1 as u32, zp))
                    .filter(|&&fi| !cx.faces[fi].is_sheet());
                match (f0, f1) {
                    (None, None) => false,
                    (Some(&i0), Some(&i1)) => !cap_sig_eq(i0, i1),
                    _ => true,
                }
            });
            if diff_layer || diff_non_sheet_cap {
                frozen_v[a as usize] = true;
                frozen_v[b as usize] = true;
            } else {
                let r0 = dsu_find(&mut dsu_parent, c0);
                let r1 = dsu_find(&mut dsu_parent, c1);
                if r0 != r1 {
                    if r0 < r1 {
                        dsu_parent[r1] = r0;
                    } else {
                        dsu_parent[r0] = r1;
                    }
                }
            }
        }
    }
    let mut forbid_keep = vec![false; n2];
    for &(a, b, oe) in &bnd_edges2 {
        let in_lat = (0..st.layers.len()).any(|k| lat_at.contains_key(&(oe, k)));
        let is_periodic_oe = periodic_wall_oes.contains(&oe);
        if in_lat || is_periodic_oe {
            frozen_v[a as usize] = true;
            frozen_v[b as usize] = true;
        }
        if is_periodic_oe {
            if dompierre_rank[a as usize] < dompierre_rank[b as usize] {
                forbid_keep[b as usize] = true;
            } else if dompierre_rank[b as usize] < dompierre_rank[a as usize] {
                forbid_keep[a as usize] = true;
            }
        }
    }
    let comp_of_cell: Vec<usize> = (0..ncell).map(|c| dsu_find(&mut dsu_parent, c)).collect();

    // Determine coarsening level `level_of_zp[zp]` (`0` inside `slab_dist < 2 || d_min < max(4 * h_s, 1.5 * min(h_local_gap, 2.5 * h_s))`)
    let mut level_of_zp = if sheet_plane_info.is_empty() {
        vec![0usize; nz]
    } else {
        let mut lvl = vec![usize::MAX / 2; nz];
        for &(zp_s, z_s, h_s, h_local_gap) in &sheet_plane_info {
            lvl[zp_s] = 0;
            let protect_dist = (2.2 * h_s).max(1.2 * h_local_gap.min(2.0 * h_s));
            for s in 0..nslab {
                if slab_layer[s].is_none() {
                    continue;
                }
                let d_min = (z_planes[s] - z_s).abs().min((z_planes[s + 1] - z_s).abs());
                let slab_dist = if s >= zp_s { s - zp_s } else { zp_s - 1 - s };
                if slab_dist < 2 || d_min < protect_dist - tol {
                    lvl[s] = 0;
                    lvl[s + 1] = 0;
                }
            }
        }
        for s in 0..nslab {
            if slab_layer[s].is_some() {
                lvl[s + 1] = lvl[s + 1].min(lvl[s].saturating_add(1));
            }
        }
        for s in (0..nslab).rev() {
            if slab_layer[s].is_some() {
                lvl[s] = lvl[s].min(lvl[s + 1].saturating_add(1));
            }
        }
        for v in &mut lvl {
            if *v >= usize::MAX / 4 {
                *v = 0;
            }
        }
        lvl
    };

    {
        let max_cells =
            eff_max_cells.unwrap_or_else(crate::meshing::mesher::effective_max_extrusion_tets);
        let mut min_uncoarsened_tets: u128 = 0;
        for (s, &layer_opt) in slab_layer.iter().enumerate() {
            if let Some(k) = layer_opt {
                if level_of_zp[s] == 0 && level_of_zp[s + 1] == 0 {
                    min_uncoarsened_tets = min_uncoarsened_tets
                        .saturating_add(3u128.saturating_mul(active_tris_per_layer[k] as u128));
                }
            }
        }
        if min_uncoarsened_tets > max_cells as u128 {
            return Err(format!(
                "3D sheet mesh exceeds max_cells limit: n_tri2={ntri2}, n_slabs={n_active_slabs}, projected_tets={min_uncoarsened_tets} > max_cells={max_cells}; increase h / dz_min / z_growth_ratio, lower max_z_slabs, or raise max_cells"
            ));
        }
        if plan.opts.gap_cells.is_some()
            && (min_uncoarsened_tets > 150_000
                || (eff_max_cells.is_some() && min_uncoarsened_tets * 5 > max_cells as u128))
        {
            warnings.push(format!(
                "3D sheet mesh with gap_cells={:.2} and {n_active_slabs} z-slabs projects {min_uncoarsened_tets} near-sheet tets (cell count scales ~ n_tri2 * n_slabs); consider capping max_z_slabs or increasing dz_min",
                plan.opts.gap_cells.unwrap_or(0.0)
            ));
        }
    }

    let max_lvl = *level_of_zp.iter().max().unwrap_or(&0);

    // Level 0: fine 2D triangulation `M_0` oriented strictly CCW
    let mut tris0 = Vec::with_capacity(ntri2);
    for (ti, &ov_c) in tri_ov_cell.iter().enumerate().take(ntri2) {
        let mut v = [m2.cell(ti)[0], m2.cell(ti)[1], m2.cell(ti)[2]];
        if cross2_pts(
            pts2[v[0] as usize],
            pts2[v[1] as usize],
            pts2[v[2] as usize],
        ) < 0.0
        {
            v.swap(1, 2);
        }
        tris0.push((v, ov_c));
    }
    let mut levels_2d = Vec::with_capacity(max_lvl + 1);
    levels_2d.push(Level2D { tris: tris0 });
    let mut transitions = Vec::with_capacity(max_lvl);

    for m in 0..max_lvl {
        let mut h_layer_max = 0.0f64;
        for &layer_opt in &slab_layer {
            let Some(k) = layer_opt else { continue };
            let hl = st.layers[k]
                .region_of
                .iter()
                .flatten()
                .filter(|&&r| meshable[r as usize])
                .map(|&r| region_h[r as usize])
                .fold(h_global, f64::min);
            h_layer_max = h_layer_max.max(hl);
        }
        if h_layer_max <= 0.0 {
            h_layer_max = h_global;
        }
        let mut z_dist_min = f64::INFINITY;
        for (zp, &lv) in level_of_zp.iter().enumerate() {
            if lv == m + 1 {
                for &(_, z_s, _, _) in &sheet_plane_info {
                    z_dist_min = z_dist_min.min((z_planes[zp] - z_s).abs());
                }
            }
        }
        let h_target = if z_dist_min.is_finite() {
            (1.65 * z_dist_min).min(h_layer_max)
        } else {
            h_layer_max
        };
        let mut dz_slab_min = f64::INFINITY;
        for (s, &layer_opt) in slab_layer.iter().enumerate().take(nslab) {
            if layer_opt.is_none() {
                continue;
            }
            let (ls, lt) = (level_of_zp[s], level_of_zp[s + 1]);
            if (ls == m && lt == m + 1) || (ls == m + 1 && lt == m) {
                dz_slab_min = dz_slab_min.min((z_planes[s + 1] - z_planes[s]).abs());
            }
        }
        let dz_slab = if dz_slab_min.is_finite() && dz_slab_min > 0.0 {
            dz_slab_min
        } else {
            h_target
        };
        let (next_lvl, tr) = coarsen_2d_once(
            &levels_2d[m],
            &pts2,
            &frozen_v,
            &forbid_keep,
            &dompierre_rank,
            h_target,
            h_layer_max,
            dz_slab,
            &comp_of_cell,
            m >= 1,
        );
        levels_2d.push(next_lvl);
        transitions.push(tr);
    }

    // Clamp `level_of_zp` if coarsening plateaued early (identical triangle count)
    let mut effective_max = max_lvl;
    while effective_max > 0
        && levels_2d[effective_max].tris.len() == levels_2d[effective_max - 1].tris.len()
    {
        effective_max -= 1;
    }
    for v in &mut level_of_zp {
        if *v > effective_max {
            *v = effective_max;
        }
    }

    // Coalesce coplanar non-sheet cap patches on coarsened z-planes (`level_of_zp[zp] > 0`) that belong to
    // the same unfrozen cell component and carry identical BC/region semantics onto one canonical `face_label`,
    // remapping and pruning `labels` consistently so no active boundary ID can ever lose all its facets.
    let level0_ids: std::collections::BTreeSet<i32> = cap_at
        .iter()
        .filter(|&(&(_, czp), _)| level_of_zp[czp] == 0)
        .map(|(_, &fi)| face_label[fi])
        .collect();
    let mut label_remap: std::collections::BTreeMap<i32, i32> = std::collections::BTreeMap::new();
    for zp in 0..nz {
        let m = level_of_zp[zp];
        if m == 0 {
            continue;
        }
        let mut cell_has_tri = vec![false; ncell];
        for &(_, ov_c) in &levels_2d[m].tris {
            if ov_c < ncell {
                cell_has_tri[ov_c] = true;
            }
        }
        type CapSigKey = (
            usize,
            String,
            Option<u32>,
            Option<u32>,
            Option<i32>,
            Vec<usize>,
        );
        let mut by_comp_sig: std::collections::BTreeMap<CapSigKey, Vec<(u32, usize)>> =
            std::collections::BTreeMap::new();
        for (&(cell, czp), &fi) in &cap_at {
            if czp != zp || cx.faces[fi].is_sheet() {
                continue;
            }
            let comp = comp_of_cell
                .get(cell as usize)
                .copied()
                .unwrap_or(cell as usize);
            let key = (
                comp,
                cx.faces[fi].name.clone(),
                cx.faces[fi].first,
                cx.faces[fi].second,
                face_pinned[fi],
                face_groups[fi].clone(),
            );
            by_comp_sig.entry(key).or_default().push((cell, fi));
        }
        for mut members in by_comp_sig.into_values() {
            if members.len() <= 1 {
                continue;
            }
            members.sort_by_key(|&(c, fi)| (face_label[fi], c));
            let canon_id = members
                .iter()
                .filter(|&&(c, _)| cell_has_tri.get(c as usize).copied().unwrap_or(false))
                .map(|&(_, fi)| face_label[fi])
                .min_by_key(|id| (!level0_ids.contains(id), *id))
                .unwrap_or_else(|| face_label[members[0].1]);
            for &(_, fi) in &members {
                let old_id = face_label[fi];
                if old_id != canon_id && !level0_ids.contains(&old_id) {
                    label_remap.insert(old_id, canon_id);
                    face_label[fi] = canon_id;
                }
            }
        }
    }
    if !label_remap.is_empty() {
        let mut absorbed_entities: std::collections::BTreeMap<i32, Vec<u32>> =
            std::collections::BTreeMap::new();
        labels.boundaries.retain(|b| {
            if level0_ids.contains(&b.id) {
                return true;
            }
            if let Some(&target) = label_remap.get(&b.id) {
                absorbed_entities
                    .entry(target)
                    .or_default()
                    .extend(b.entities.iter().copied());
                false
            } else {
                true
            }
        });
        for b in &mut labels.boundaries {
            if let Some(extra) = absorbed_entities.remove(&b.id) {
                b.entities.extend(extra);
                b.entities.sort_unstable();
                b.entities.dedup();
            }
        }
        for g in &mut labels.groups {
            for lab in &mut g.labels {
                if let Some(&target) = label_remap.get(lab) {
                    *lab = target;
                }
            }
            g.labels.sort_unstable();
            g.labels.dedup();
        }
        for (&old_id, &target) in &label_remap {
            if let Some(tm) = labels.sheet_thickness_m.remove(&old_id) {
                labels.sheet_thickness_m.entry(target).or_insert(tm);
            }
            if let Some(te) = labels.sheet_etch_depth_m.remove(&old_id) {
                labels.sheet_etch_depth_m.entry(target).or_insert(te);
            }
        }
    }

    {
        let max_cells =
            eff_max_cells.unwrap_or_else(crate::meshing::mesher::effective_max_extrusion_tets);
        let mut projected_tets: u128 = 0;
        for (s, &layer_opt) in slab_layer.iter().enumerate() {
            let Some(k) = layer_opt else { continue };
            let l = &st.layers[k];
            let (ls, lt) = (level_of_zp[s], level_of_zp[s + 1]);
            if ls == lt {
                for &(_, ov_c) in &levels_2d[ls].tris {
                    if l.region_of[ov_c].is_some_and(|r| meshable[r as usize]) {
                        projected_tets = projected_tets.saturating_add(3);
                    }
                }
            } else {
                let m = ls.min(lt);
                let tr = &transitions[m];
                for (ti, &(_, ov_c)) in levels_2d[m].tris.iter().enumerate() {
                    if l.region_of[ov_c].is_some_and(|r| meshable[r as usize]) {
                        projected_tets = projected_tets
                            .saturating_add(if tr.tri_collapse[ti].is_some() { 2 } else { 3 });
                    }
                }
            }
        }
        if projected_tets > max_cells as u128 {
            return Err(format!(
                "3D sheet mesh exceeds max_cells limit: n_tri2={ntri2}, n_slabs={n_active_slabs}, projected_tets={projected_tets} > max_cells={max_cells}; increase h / dz_min / z_growth_ratio, lower max_z_slabs, or raise max_cells"
            ));
        }
    }

    // Mark active 3D vertices `(v2, zp)` used across constant or coarsening slabs
    let mut used_v = vec![u32::MAX; nz * n2];
    for (s, &layer_opt) in slab_layer.iter().enumerate() {
        let Some(k) = layer_opt else { continue };
        let l = &st.layers[k];
        let (ls, lt) = (level_of_zp[s], level_of_zp[s + 1]);
        if ls == lt {
            for &(v, ov_c) in &levels_2d[ls].tris {
                let Some(r) = l.region_of[ov_c] else { continue };
                if !meshable[r as usize] {
                    continue;
                }
                for &w in &v {
                    used_v[s * n2 + w as usize] = 0;
                    used_v[(s + 1) * n2 + w as usize] = 0;
                }
            }
        } else {
            let (m, f_plane, c_plane) = if ls < lt {
                (ls, s, s + 1)
            } else {
                (lt, s + 1, s)
            };
            let tr = &transitions[m];
            for &(v, ov_c) in &levels_2d[m].tris {
                let Some(r) = l.region_of[ov_c] else { continue };
                if !meshable[r as usize] {
                    continue;
                }
                for &w in &v {
                    used_v[f_plane * n2 + w as usize] = 0;
                    used_v[c_plane * n2 + tr.map_v[w as usize] as usize] = 0;
                }
            }
        }
    }

    let mut points: Vec<f64> = Vec::new();
    let mut n_pts3 = 0u32;
    for zp in 0..nz {
        let z = z_planes[zp];
        for v2 in 0..n2 {
            let slot = &mut used_v[zp * n2 + v2];
            if *slot == 0 {
                *slot = n_pts3;
                n_pts3 += 1;
                let p2 = pts2[v2];
                let pw = cx.wv([p2[0], p2[1], z]);
                points.extend_from_slice(&pw);
            }
        }
    }
    let vid = |v2: u32, zp: usize| -> u32 { used_v[zp * n2 + v2 as usize] };
    let pt3 = |v3: u32| -> V3 {
        let i = 3 * v3 as usize;
        [points[i], points[i + 1], points[i + 2]]
    };

    let mut cells: Vec<u32> = Vec::new();
    let mut cell_labels: Vec<i32> = Vec::new();
    let mut push_oriented_tet = |mut tet: [u32; 4], dom_id: i32| {
        let (p0, p1, p2, p3) = (pt3(tet[0]), pt3(tet[1]), pt3(tet[2]), pt3(tet[3]));
        if det3(sub3(p1, p0), sub3(p2, p0), sub3(p3, p0)) < 0.0 {
            tet.swap(1, 2);
        }
        cells.extend_from_slice(&tet);
        cell_labels.push(dom_id);
    };

    for (s, &layer_opt) in slab_layer.iter().enumerate() {
        let Some(k) = layer_opt else { continue };
        let l = &st.layers[k];
        let (ls, lt) = (level_of_zp[s], level_of_zp[s + 1]);
        if ls == lt {
            for &(mut v, ov_c) in &levels_2d[ls].tris {
                let Some(r) = l.region_of[ov_c] else { continue };
                if !meshable[r as usize] {
                    continue;
                }
                let dom_id = labels.domains[r as usize].id;
                v.sort_by_key(|&w| dompierre_rank[w as usize]);
                let (b0, b1, b2) = (vid(v[0], s), vid(v[1], s), vid(v[2], s));
                let (t0, t1, t2) = (vid(v[0], s + 1), vid(v[1], s + 1), vid(v[2], s + 1));
                for tet in [[b0, b1, b2, t2], [b0, b1, t1, t2], [b0, t0, t1, t2]] {
                    push_oriented_tet(tet, dom_id);
                }
            }
        } else {
            let (m, f_plane, c_plane) = if ls < lt {
                (ls, s, s + 1)
            } else {
                (lt, s + 1, s)
            };
            let tr = &transitions[m];
            for (ti, &(v, ov_c)) in levels_2d[m].tris.iter().enumerate() {
                let Some(r) = l.region_of[ov_c] else { continue };
                if !meshable[r as usize] {
                    continue;
                }
                let dom_id = labels.domains[r as usize].id;
                if let Some((u, v_rem, c)) = tr.tri_collapse[ti] {
                    let c_top = tr.map_v[c as usize];
                    let (uf, vf, cf) = (vid(u, f_plane), vid(v_rem, f_plane), vid(c, f_plane));
                    let (uc, cc) = (vid(u, c_plane), vid(c_top, c_plane));
                    push_oriented_tet([uf, vf, cf, cc], dom_id);
                    push_oriented_tet([uf, vf, cc, uc], dom_id);
                } else {
                    let mut x = v;
                    x.sort_by_key(|&w| tr.rank[w as usize]);
                    let (b0, b1, b2) = (vid(x[0], f_plane), vid(x[1], f_plane), vid(x[2], f_plane));
                    let (t0, t1, t2) = (
                        vid(tr.map_v[x[0] as usize], c_plane),
                        vid(tr.map_v[x[1] as usize], c_plane),
                        vid(tr.map_v[x[2] as usize], c_plane),
                    );
                    for tet in [[b0, b1, b2, t2], [b0, b1, t1, t2], [b0, t0, t1, t2]] {
                        push_oriented_tet(tet, dom_id);
                    }
                }
            }
        }
    }

    let mut facets: Vec<u32> = Vec::new();
    let mut facet_labels: Vec<i32> = Vec::new();
    let mut push_oriented_tri = |mut tri: [u32; 3], fi: usize| {
        let (p0, p1, p2) = (pt3(tri[0]), pt3(tri[1]), pt3(tri[2]));
        let n = cross3(sub3(p1, p0), sub3(p2, p0));
        if dot3(n, face_normal[fi]) < 0.0 {
            tri.swap(1, 2);
        }
        facets.extend_from_slice(&tri);
        facet_labels.push(face_label[fi]);
    };

    // 1. Horizontal cap facets on each `zp` using `levels_2d[level_of_zp[zp]]`
    for zp in 0..nz {
        let m = level_of_zp[zp];
        for &(v, ov_c) in &levels_2d[m].tris {
            if let Some(&fi) = cap_at.get(&(ov_c as u32, zp)) {
                let tri = [vid(v[0], zp), vid(v[1], zp), vid(v[2], zp)];
                if tri.iter().all(|&w| w != u32::MAX) {
                    push_oriented_tri(tri, fi);
                }
            }
        }
    }

    // 2. Vertical lateral facets matching exact slab `(p, q, f_plane, c_plane)` diagonal
    for &(a, b, oe) in &bnd_edges2 {
        for (s, &layer_opt) in slab_layer.iter().enumerate().take(nslab) {
            let Some(k) = layer_opt else { continue };
            if let Some(&fi) = lat_at.get(&(oe, k)) {
                let (ls, lt) = (level_of_zp[s], level_of_zp[s + 1]);
                let (p, q, f_plane, c_plane) = if ls == lt {
                    let (p0, p1) = if dompierre_rank[a as usize] <= dompierre_rank[b as usize] {
                        (a, b)
                    } else {
                        (b, a)
                    };
                    (p0, p1, s, s + 1)
                } else {
                    let (m, fp, cp) = if ls < lt {
                        (ls, s, s + 1)
                    } else {
                        (lt, s + 1, s)
                    };
                    let tr = &transitions[m];
                    let (p, q) = if tr.rank[a as usize] <= tr.rank[b as usize] {
                        (a, b)
                    } else {
                        (b, a)
                    };
                    (p, q, fp, cp)
                };
                let (bp, bq, tp, tq) = (
                    vid(p, f_plane),
                    vid(q, f_plane),
                    vid(p, c_plane),
                    vid(q, c_plane),
                );
                if [bp, bq, tp, tq].iter().all(|&w| w != u32::MAX) {
                    push_oriented_tri([bp, bq, tq], fi);
                    push_oriented_tri([bp, tq, tp], fi);
                }
            }
        }
    }

    let emitted_labels: HashSet<i32> = facet_labels.iter().copied().collect();
    let registered_labels: HashSet<i32> = labels.boundaries.iter().map(|b| b.id).collect();
    let mut missing_active: Vec<i32> = cap_at
        .values()
        .chain(lat_at.values())
        .map(|&fi| face_label[fi])
        .filter(|lab| !emitted_labels.contains(lab))
        .collect();
    missing_active.sort_unstable();
    missing_active.dedup();
    if !missing_active.is_empty() {
        return Err(format!(
            "sheet3d facet-label bijection failed (z_coarsen=true): active boundary label(s) {missing_active:?} have 0 emitted facets"
        ));
    }
    let mut orphan_emitted: Vec<i32> = emitted_labels
        .iter()
        .copied()
        .filter(|l| !registered_labels.contains(l))
        .collect();
    orphan_emitted.sort_unstable();
    if !orphan_emitted.is_empty() {
        return Err(format!(
            "sheet3d facet-label bijection failed (z_coarsen=true): emitted orphan boundary label(s) {orphan_emitted:?} absent from LabelMap"
        ));
    }

    let mesh = SimplexMesh::new(3, points, cells, cell_labels, facets, facet_labels);
    let mut g = MeshedGeom {
        mesh,
        cells: None,
        labels,
        eval: std::sync::Arc::new(ev),
        warnings,
    };
    // Cross-Feature Compatibility Rule 4: curve & quarter-point enrich the physical interior FIRST,
    // then extrude structured PML layers in lockstep so PML `edge_nodes` are never overwritten!
    if plan.opts.curved {
        let transition_refs: Vec<crate::meshing::sheet3d_curve::Sheet3dTransitionRef<'_>> =
            transitions
                .iter()
                .map(|tr| crate::meshing::sheet3d_curve::Sheet3dTransitionRef {
                    map_v: &tr.map_v,
                    rank: &tr.rank,
                })
                .collect();
        let periodic_twins = crate::meshing::curve3::periodic_pairs_from_eval(&g.eval, &g.labels);
        crate::meshing::sheet3d_curve::project_sheet3d_curved_edges_periodic(
            g.eval.complex(),
            m2,
            &bnd_edges2,
            &z_planes,
            &used_v,
            &slab_layer,
            &level_of_zp,
            &transition_refs,
            &periodic_twins,
            &mut g.mesh,
        );
    }
    apply_quarter_point_on_meshed_geom(&mut g, plan, waves);
    g.mesh.check()?;
    g.cells = Some(crate::mesh::Mesh::from_solver_mesh(&g.mesh)?);
    Ok(g)
}

/// Extrudes a conformal 2D overlay triangulation `m2` across the 3D layers of `ev` using the full
/// [`MeshPlan`] (`z_coarsen`, `AF-6` thin-slab single-layer extrusion, `PmlMode`,
/// `AF-5` `curved` projection, and `AF-2` `quarter_point` enrichment).
pub fn extrude_overlay_2d_with_plan(
    ev: Evaluated,
    m2: &SimplexMesh,
    plan: &MeshPlan,
    waves: Option<(&Sizing, &PhysicsSizing)>,
    sheet_dz_override: Option<f64>,
) -> Result<MeshedGeom, String> {
    let labels = ev.label_map().map_err(|e| e.to_string())?;
    let sz = compute_sheet3d_sizing(&ev, &labels, plan, waves)?;
    let mut g = extrude_overlay_2d_inner(
        ev,
        labels,
        m2,
        plan,
        &sz,
        waves,
        sheet_dz_override,
        true,
        sz.sizing_warnings.clone(),
    )?;
    if plan.pml.is_structured(!g.eval.pml_regions().is_empty()) {
        g = crate::meshing::pml_geom3::structured_pml_3d_with_curved(g, plan.opts.curved)?.0;
    }
    Ok(g)
}

/// Extrudes a conformal 2D overlay triangulation `m2` across the 3D layers of `ev` at global
/// element size `h_global` (shared between initial `sheet3d` meshing and `AF-1` `sheet_2d_z` AMR).
pub fn extrude_overlay_2d(
    ev: Evaluated,
    m2: &SimplexMesh,
    h_global: f64,
    sheet_dz_override: Option<f64>,
) -> Result<MeshedGeom, String> {
    extrude_overlay_2d_with_plan(ev, m2, &MeshPlan::simple(h_global), None, sheet_dz_override)
}

/// Meshes a 3D layer-stack model containing 2D sheets (`Op::Sheet`) into a [`MeshedGeom`], with
/// optional [`PmlReport`].
pub fn mesh_sheet_stack_3d_with_pml(
    ev: Evaluated,
    plan: &MeshPlan,
    waves: Option<(&Sizing, &PhysicsSizing)>,
) -> Result<
    (
        MeshedGeom,
        Option<AdaptReport>,
        Option<crate::meshing::PmlReport>,
    ),
    String,
> {
    let labels = ev.label_map().map_err(|e| e.to_string())?;
    let sz = compute_sheet3d_sizing(&ev, &labels, plan, waves)?;
    let (m2, warnings) = build_overlay_mesh_2d_with_sizing(&ev, plan, &sz)?;
    let mut g = extrude_overlay_2d_inner(ev, labels, &m2, plan, &sz, waves, None, false, warnings)?;
    let pml_rep = if plan.pml.is_structured(!g.eval.pml_regions().is_empty()) {
        let (g2, rep) =
            crate::meshing::pml_geom3::structured_pml_3d_with_curved(g, plan.opts.curved)?;
        g = g2;
        Some(rep)
    } else {
        None
    };
    Ok((g, None, pml_rep))
}

/// Meshes a 3D layer-stack model containing 2D sheets (`Op::Sheet`) directly into an uncut
/// [`crate::mesh::Mesh`] (`Tet` + `Prism` + `Hex`) with zero eager simplex splitting of PML layers.
pub fn mesh_sheet_stack_3d_native(
    ev: Evaluated,
    plan: &MeshPlan,
    waves: Option<(&Sizing, &PhysicsSizing)>,
) -> Result<crate::meshing::NativeRawTuple, String> {
    let labels = ev.label_map().map_err(|e| e.to_string())?;
    let sz = compute_sheet3d_sizing(&ev, &labels, plan, waves)?;
    let (m2, warnings) = build_overlay_mesh_2d_with_sizing(&ev, plan, &sz)?;
    let g = extrude_overlay_2d_inner(ev, labels, &m2, plan, &sz, waves, None, false, warnings)?;
    if plan.pml.is_structured(!g.eval.pml_regions().is_empty()) {
        let (labels_out, eval_out, warnings_out) =
            (g.labels.clone(), g.eval.clone(), g.warnings.clone());
        match crate::meshing::pml_geom3::structured_pml_3d_native_with_curved(g, plan.opts.curved)?
        {
            crate::meshing::pml_geom3::Native3::Unchanged(g_unch, rep) => {
                let m = g_unch.into_exchange_mesh()?;
                Ok((
                    m,
                    g_unch.labels,
                    g_unch.eval,
                    None,
                    Some(rep),
                    g_unch.warnings,
                ))
            }
            crate::meshing::pml_geom3::Native3::Cells(cells, rep) => Ok((
                crate::mesh::Mesh::D3(cells),
                labels_out,
                eval_out,
                None,
                Some(rep),
                warnings_out,
            )),
        }
    } else {
        let m = g.into_exchange_mesh()?;
        Ok((m, g.labels, g.eval, None, None, g.warnings))
    }
}

/// Meshes a 3D layer-stack model containing 2D sheets (`Op::Sheet`) into a conformal tetrahedral `MeshedGeom`.
pub fn mesh_sheet_stack_3d(
    ev: Evaluated,
    plan: &MeshPlan,
    waves: Option<(&Sizing, &PhysicsSizing)>,
) -> Result<(MeshedGeom, Option<AdaptReport>), String> {
    let (g, adapt, _) = mesh_sheet_stack_3d_with_pml(ev, plan, waves)?;
    Ok((g, adapt))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::meshing::geomdrive::evaluate;
    use geom::expr::Expr;
    use geom::model::Model;
    use geom::select::Selector;

    fn pt2(x: f64, y: f64) -> [Expr; 2] {
        [Expr::Num(x), Expr::Num(y)]
    }

    #[test]
    fn fr27_z_coarsen_preserves_all_active_cap_labels_and_positive_tet_volumes() {
        let (half, pad, h_sub, h_air, h_bot) = (500e-6, 1200e-6, 750e-6, 890e-6, 900e-6);
        let build_ev = || {
            let mut m = Model::new_3d();
            let vac = m.box_(
                "vac_box",
                (-half - pad, -half - pad, -h_sub - h_bot - pad),
                (half + pad, half + pad, h_air + pad),
            );
            let sub = m.box_("sub_box", (-half, -half, -h_sub), (half, half, 0.0));
            let cross = m.polygons(
                "cross_poly",
                vec![vec![
                    pt2(-15e-6, -120e-6),
                    pt2(15e-6, -120e-6),
                    pt2(15e-6, -15e-6),
                    pt2(120e-6, -15e-6),
                    pt2(120e-6, 15e-6),
                    pt2(15e-6, 15e-6),
                    pt2(15e-6, 120e-6),
                    pt2(-15e-6, 120e-6),
                    pt2(-15e-6, 15e-6),
                    pt2(-120e-6, 15e-6),
                    pt2(-120e-6, -15e-6),
                    pt2(-15e-6, -15e-6),
                ]],
                vec![],
            );
            let claw = m.polygons(
                "claw_poly",
                vec![vec![
                    pt2(-45e-6, 132e-6),
                    pt2(45e-6, 132e-6),
                    pt2(45e-6, 190e-6),
                    pt2(30e-6, 190e-6),
                    pt2(30e-6, 147e-6),
                    pt2(-30e-6, 147e-6),
                    pt2(-30e-6, 190e-6),
                    pt2(-45e-6, 190e-6),
                ]],
                vec![],
            );
            let gnd = m.polygons(
                "gnd_poly",
                vec![vec![
                    pt2(-half, -half),
                    pt2(half, -half),
                    pt2(half, half),
                    pt2(-half, half),
                ]],
                vec![vec![
                    pt2(-140e-6, -140e-6),
                    pt2(140e-6, -140e-6),
                    pt2(140e-6, 210e-6),
                    pt2(-140e-6, 210e-6),
                ]],
            );
            m.sheet("cross", cross, 0.0);
            m.sheet("claw", claw, 0.0);
            m.sheet("ground_plane", gnd, 0.0);
            m.overlay(&[("vacuum", vac), ("substrate", sub)]);
            m.size(
                "sz_cross",
                Selector::parse("cross:edge").unwrap(),
                Some(Expr::Num(10e-6)),
                None,
                None,
            );
            m.size(
                "sz_claw",
                Selector::parse("claw:edge").unwrap(),
                Some(Expr::Num(8e-6)),
                None,
                None,
            );
            evaluate(&m.list).unwrap()
        };

        let mut p_off = MeshPlan::simple(340e-6);
        p_off.opts.z_coarsen = false;
        p_off.opts.dz_min = Some(5e-6);
        p_off.opts.z_growth_ratio = Some(1.6);
        p_off.opts.max_z_slabs = Some(22);
        let (g_off, _) = mesh_sheet_stack_3d(build_ev(), &p_off, None).unwrap();

        let mut p_on = p_off.clone();
        p_on.opts.z_coarsen = true;
        let (g_on, _) = mesh_sheet_stack_3d(build_ev(), &p_on, None).unwrap();

        // Every boundary ID in `outer`, `cross`, `claw`, `ground_plane` must exist in `mesh.facet_labels`
        let emitted: HashSet<i32> = g_on.mesh.facet_labels.iter().copied().collect();
        for sel in ["outer", "name(cross)", "name(claw)", "name(ground_plane)"] {
            let labs = g_on.select(sel).unwrap();
            assert!(!labs.is_empty(), "selector '{sel}' resolved empty");
            for lab in labs {
                assert!(
                    emitted.contains(&lab),
                    "selector '{sel}' label {lab} missing from facet_labels"
                );
            }
        }
        // Strictly positive tet volumes across 100% of cells
        for c in 0..g_on.mesh.n_cells() {
            let v = g_on.mesh.cell(c);
            let p = |id: u32| {
                let s = g_on.mesh.point(id as usize);
                [s[0], s[1], s[2]]
            };
            let d = det3(
                sub3(p(v[1]), p(v[0])),
                sub3(p(v[2]), p(v[0])),
                sub3(p(v[3]), p(v[0])),
            );
            assert!(
                d > 0.0 && d.is_finite(),
                "non-positive tet volume at cell {c}: {d:e}"
            );
        }
        // Deep-stack 3D tet reduction
        assert!(
            g_on.mesh.n_cells() < g_off.mesh.n_cells(),
            "expected z_coarsen=true ({}) < z_coarsen=false ({})",
            g_on.mesh.n_cells(),
            g_off.mesh.n_cells()
        );
    }

    #[test]
    fn fr28_narrow_gap_centerline_seeding_eliminates_cross_terminal_bridging() {
        let mut m = Model::new_3d();
        let half = 120e-6;
        let sub = m.box_("sub", (-half, -half, -100e-6), (half, half, 0.0));
        let vac = m.box_("vac", (-half, -half, 0.0), (half, half, 100e-6));
        let w = 4e-6;
        let g = 2e-6;
        let r = w / 2.0;
        let n_arc = 16usize;
        let mut pa = vec![pt2(-50e-6, -6e-6), pt2(-40e-6, -6e-6), pt2(-40e-6, -3e-6)];
        for i in 0..=n_arc {
            let th =
                -std::f64::consts::FRAC_PI_2 + std::f64::consts::PI * (i as f64) / (n_arc as f64);
            pa.push(pt2(36e-6 + r * th.cos(), -1e-6 + r * th.sin()));
        }
        pa.push(pt2(-40e-6, 1e-6));
        pa.push(pt2(-40e-6, 6e-6));
        pa.push(pt2(-50e-6, 6e-6));

        let mut pb = vec![
            pt2(50e-6, 10e-6),
            pt2(40e-6, 10e-6),
            pt2(40e-6, 1e-6 + g + w),
        ];
        for i in 0..=n_arc {
            let th =
                std::f64::consts::FRAC_PI_2 + std::f64::consts::PI * (i as f64) / (n_arc as f64);
            pb.push(pt2(-36e-6 + r * th.cos(), 1e-6 + g + r + r * th.sin()));
        }
        pb.push(pt2(40e-6, 1e-6 + g));
        pb.push(pt2(40e-6, -2e-6));
        pb.push(pt2(50e-6, -2e-6));

        let poly_a = m.polygons("pa", vec![pa], vec![]);
        let poly_b = m.polygons("pb", vec![pb], vec![]);
        m.sheet("cap_a", poly_a, 0.0);
        m.sheet("cap_b", poly_b, 0.0);
        m.overlay(&[("sub", sub), ("vac", vac)]);

        let ev = evaluate(&m.list).unwrap();
        let mut plan = MeshPlan::simple(80e-6);
        plan.opts.gap_cells = None; // must auto-detect 2 um gap!
        plan.opts.max_steiner_multiplier = Some(8);
        plan.opts.corner_grading = true;
        plan.opts.singular_edges = Some("quarter_point".into());
        let labels = ev.label_map().unwrap();
        let sz = compute_sheet3d_sizing(&ev, &labels, &plan, None).unwrap();
        assert!(
            !sz.gap_seeds.is_empty(),
            "expected deterministic centerline gap seeds for 2 um gap"
        );
        let (m2, _) = build_overlay_mesh_2d_with_sizing(&ev, &plan, &sz).unwrap();

        // Audit m2 directly: zero dielectric triangles may have vertices touching both cap_a and cap_b rims with 0 interior vertices
        let st = ev.complex().stack.as_ref().unwrap();
        let mut cell_sheet_id: Vec<u32> = vec![0; st.overlay.regions.len()];
        for f in &ev.complex().faces {
            if f.is_sheet() {
                if let FaceGeom::Cap { cell, .. } = f.geom {
                    cell_sheet_id[cell as usize] = if f.name == "cap_a" { 1 } else { 2 };
                }
            }
        }
        let nv = m2.n_points();
        let mut v_touch = vec![0u8; nv];
        for ti in 0..m2.n_cells() {
            let ov_c = (m2.cell_labels[ti] - 1) as usize;
            let sid = cell_sheet_id[ov_c];
            if sid > 0 {
                for &vi in m2.cell(ti) {
                    v_touch[vi as usize] |= 1u8 << (sid - 1);
                }
            }
        }
        let mut n_bridging = 0usize;
        for ti in 0..m2.n_cells() {
            let ov_c = (m2.cell_labels[ti] - 1) as usize;
            if cell_sheet_id[ov_c] != 0 {
                continue;
            }
            let v = m2.cell(ti);
            let m0 = v_touch[v[0] as usize];
            let m1 = v_touch[v[1] as usize];
            let m2_v = v_touch[v[2] as usize];
            if m0 != 0 && m1 != 0 && m2_v != 0 && ((m0 | m1 | m2_v) == 3) {
                n_bridging += 1;
            }
        }
        assert_eq!(
            n_bridging, 0,
            "found {n_bridging} cross-terminal bridging triangles across 2 um gap"
        );

        // Also verify the exact 6-finger filleted IDC geometry from bug4_sheet3d_narrow_gap_steiner_locking
        let mut m6 = Model::new_3d();
        let h6 = 260e-6;
        let vb = m6.box_("vac_bot", (-h6, -h6, -500e-6), (h6, h6, -250e-6));
        let sb = m6.box_("sub_box", (-h6, -h6, -250e-6), (h6, h6, 0.0));
        let vt = m6.box_("vac_top", (-h6, -h6, 0.0), (h6, h6, 250e-6));
        let mut bus_a = vec![pt2(-75e-6, -22e-6), pt2(-60e-6, -22e-6)];
        let mut bus_b = vec![pt2(75e-6, 22e-6), pt2(60e-6, 22e-6)];
        let pitch = 2.0 * (w + g);
        let n_arc6 = 20usize;
        for k in 0..3 {
            let yc = -15e-6 + (k as f64) * pitch;
            bus_a.push(pt2(-60e-6, yc - r));
            for i in 0..=n_arc6 {
                let th = -std::f64::consts::FRAC_PI_2
                    + std::f64::consts::PI * (i as f64) / (n_arc6 as f64);
                bus_a.push(pt2(48e-6 + r * th.cos(), yc + r * th.sin()));
            }
            bus_a.push(pt2(-60e-6, yc + r));
        }
        bus_a.push(pt2(-60e-6, 22e-6));
        bus_a.push(pt2(-75e-6, 22e-6));
        for k in (0..3).rev() {
            let yc = -15e-6 + (w + g) + (k as f64) * pitch;
            bus_b.push(pt2(60e-6, yc + r));
            for i in 0..=n_arc6 {
                let th = std::f64::consts::FRAC_PI_2
                    + std::f64::consts::PI * (i as f64) / (n_arc6 as f64);
                bus_b.push(pt2(-48e-6 + r * th.cos(), yc + r * th.sin()));
            }
            bus_b.push(pt2(60e-6, yc - r));
        }
        bus_b.push(pt2(60e-6, -22e-6));
        bus_b.push(pt2(75e-6, -22e-6));
        let mut hole = Vec::new();
        let (hx, hy, hr) = (85e-6, 30e-6, 4e-6);
        for &(cx0, cy0, th0) in &[
            (hx - hr, -hy + hr, -std::f64::consts::FRAC_PI_2),
            (hx - hr, hy - hr, 0.0),
            (-hx + hr, hy - hr, std::f64::consts::FRAC_PI_2),
            (-hx + hr, -hy + hr, std::f64::consts::PI),
        ] {
            for i in 0..=n_arc6 {
                let th = th0 + std::f64::consts::FRAC_PI_2 * (i as f64) / (n_arc6 as f64);
                hole.push(pt2(cx0 + hr * th.cos(), cy0 + hr * th.sin()));
            }
        }
        let pa6 = m6.polygons_with("p_a", vec![bus_a], vec![], 1e-9, 0.0);
        let pb6 = m6.polygons_with("p_b", vec![bus_b], vec![], 1e-9, 0.0);
        let pg6 = m6.polygons_with(
            "p_gnd",
            vec![vec![pt2(-h6, -h6), pt2(h6, -h6), pt2(h6, h6), pt2(-h6, h6)]],
            vec![hole],
            1e-9,
            0.0,
        );
        m6.sheet("cap_a", pa6, 0.0);
        m6.sheet("cap_b", pb6, 0.0);
        m6.sheet("gnd", pg6, 0.0);
        m6.overlay(&[("vacuum_bot", vb), ("substrate", sb), ("vacuum_top", vt)]);
        let ev6 = evaluate(&m6.list).unwrap();
        let mut plan6 = MeshPlan::simple(95e-6);
        plan6.opts.dz_min = Some(2e-6);
        plan6.opts.z_growth_ratio = Some(2.4);
        plan6.opts.max_z_slabs = Some(12);
        plan6.opts.max_steiner_multiplier = Some(8);
        plan6.opts.singular_edges = Some("quarter_point".into());
        plan6.opts.quarter_point_xi = Some(0.25);
        plan6.opts.corner_grading = true;
        let labels6 = ev6.label_map().unwrap();
        let sz6 = compute_sheet3d_sizing(&ev6, &labels6, &plan6, None).unwrap();
        let (m2_6, warns6) = build_overlay_mesh_2d_with_sizing(&ev6, &plan6, &sz6).unwrap();
        let (g6, _) = mesh_sheet_stack_3d(ev6, &plan6, None).unwrap();
        // Inspect z planes and bridging on bug4 geometry
        let mut zs: Vec<i64> = (0..g6.mesh.n_points())
            .map(|i| (g6.mesh.point(i)[2] * 1e9).round() as i64)
            .collect();
        zs.sort_unstable();
        zs.dedup();
        let st6 = g6.eval.complex().stack.as_ref().unwrap();
        let mut csid6 = vec![0u8; st6.overlay.regions.len()];
        for f in &g6.eval.complex().faces {
            if f.is_sheet() {
                if let FaceGeom::Cap { cell, .. } = f.geom {
                    csid6[cell as usize] = match f.name.as_str() {
                        "cap_a" => 1,
                        "cap_b" => 2,
                        "gnd" => 4,
                        _ => 0,
                    };
                }
            }
        }
        let mut vt6 = vec![0u8; m2_6.n_points()];
        for ti in 0..m2_6.n_cells() {
            let sid = csid6[(m2_6.cell_labels[ti] - 1) as usize];
            if sid != 0 {
                for &vi in m2_6.cell(ti) {
                    vt6[vi as usize] |= sid;
                }
            }
        }
        let mut n_bridge6 = 0usize;
        let mut n_ab_edges6 = 0usize;
        for ti in 0..m2_6.n_cells() {
            if csid6[(m2_6.cell_labels[ti] - 1) as usize] != 0 {
                continue;
            }
            let v = m2_6.cell(ti);
            let m0 = vt6[v[0] as usize];
            let m1 = vt6[v[1] as usize];
            let m2v = vt6[v[2] as usize];
            if m0 != 0 && m1 != 0 && m2v != 0 && (m0 | m1 | m2v).count_ones() >= 2 {
                n_bridge6 += 1;
            }
            for (a, b) in [(v[0], v[1]), (v[1], v[2]), (v[2], v[0])] {
                let ma = vt6[a as usize];
                let mb = vt6[b as usize];
                if ma != 0 && mb != 0 && (ma & mb) == 0 {
                    n_ab_edges6 += 1;
                }
            }
        }
        assert_eq!(
            n_bridge6, 0,
            "6-finger filleted IDC had {n_bridge6} cross-terminal bridging triangles"
        );
        assert_eq!(
            n_ab_edges6, 0,
            "6-finger filleted IDC had {n_ab_edges6} direct cross-terminal edges"
        );
        assert!(
            warns6.is_empty(),
            "unexpected 2D refinement warnings on 6-finger IDC: {warns6:?}"
        );
        // Verify near-sheet dz = 2 um is preserved under max_z_slabs = 12 (no vertical stretching to 50 um)
        assert!(
            zs.contains(&2000) && zs.contains(&-2000),
            "near-sheet +/-2 um z-planes must be preserved under max_z_slabs=12, got {zs:?}"
        );
        // Verify 100% strictly positive tet volumes on the 3D mesh
        for c in 0..g6.mesh.n_cells() {
            let v = g6.mesh.cell(c);
            let p = |id: u32| {
                let s = g6.mesh.point(id as usize);
                [s[0], s[1], s[2]]
            };
            let d = det3(
                sub3(p(v[1]), p(v[0])),
                sub3(p(v[2]), p(v[0])),
                sub3(p(v[3]), p(v[0])),
            );
            assert!(
                d > 0.0 && d.is_finite(),
                "non-positive tet volume at cell {c}: {d:e}"
            );
        }
    }

    #[test]
    fn fr31_interior_mesh_inside_inner_vac_box_is_invariant_to_outer_box_extent() {
        let build_2d = |r_outer: f64| -> SimplexMesh {
            let mut m = Model::new_3d();
            let vac_out = m.box_(
                "vac_out",
                (-r_outer, -r_outer, -300e-6),
                (r_outer, r_outer, 300e-6),
            );
            let vac_in = m.box_(
                "inner_vac_box",
                (-250e-6, -250e-6, -200e-6),
                (250e-6, 250e-6, 200e-6),
            );
            let sub = m.box_(
                "sub_box",
                (-150e-6, -150e-6, -150e-6),
                (150e-6, 150e-6, 0.0),
            );
            let p1 = m.polygons(
                "p1",
                vec![vec![
                    pt2(-80e-6, -40e-6),
                    pt2(-10e-6, -40e-6),
                    pt2(-10e-6, 40e-6),
                    pt2(-80e-6, 40e-6),
                ]],
                vec![],
            );
            let p2 = m.polygons(
                "p2",
                vec![vec![
                    pt2(10e-6, -40e-6),
                    pt2(80e-6, -40e-6),
                    pt2(80e-6, 40e-6),
                    pt2(10e-6, 40e-6),
                ]],
                vec![],
            );
            m.sheet("pad1", p1, 0.0);
            m.sheet("pad2", p2, 0.0);
            m.overlay(&[
                ("vac_out", vac_out),
                ("inner_vac_box", vac_in),
                ("sub", sub),
            ]);
            m.size(
                "sz_p1",
                Selector::parse("pad1:edge").unwrap(),
                Some(Expr::Num(15e-6)),
                None,
                None,
            );
            m.size(
                "sz_p2",
                Selector::parse("pad2:edge").unwrap(),
                Some(Expr::Num(15e-6)),
                None,
                None,
            );
            m.size(
                "sz_in",
                Selector::parse("region(inner_vac_box)").unwrap(),
                Some(Expr::Num(60e-6)),
                None,
                None,
            );

            let ev = evaluate(&m.list).unwrap();
            let plan = MeshPlan::simple(120e-6);
            build_sized_overlay_mesh_2d(&ev, &plan, None).unwrap()
        };

        let m_r1 = build_2d(380e-6);
        let m_r2 = build_2d(760e-6);

        let interior_pts = |m: &SimplexMesh| -> Vec<(i64, i64)> {
            let mut out: Vec<(i64, i64)> = (0..m.n_points())
                .filter_map(|i| {
                    let x = m.points[2 * i];
                    let y = m.points[2 * i + 1];
                    if x.abs() < 245e-6 && y.abs() < 245e-6 {
                        Some(((x * 1e12).round() as i64, (y * 1e12).round() as i64))
                    } else {
                        None
                    }
                })
                .collect();
            out.sort_unstable();
            out
        };
        let p_r1 = interior_pts(&m_r1);
        let p_r2 = interior_pts(&m_r2);
        assert!(!p_r1.is_empty());
        assert_eq!(
            p_r1, p_r2,
            "interior 2D vertices inside inner_vac_box must be invariant to outer box expansion R1 -> R2 ({} vs {})",
            p_r1.len(),
            p_r2.len()
        );
    }
}
