// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Option 1.5 exact-predicate tagged-PLC 3D arrangement, reverse-painter cell classification,
//! analytic surface/crease/corner snapping, and `Complex`/`Complex3` builder.

use crate::bvh::{AabbBvh3, Bbox3};
use crate::complex::{Complex, Edge3, EdgeGeom, Face, FaceGeom, Prov, Region, Vertex};
use crate::curve3::{project_transverse_pair, snap_three_surface_corner, Circle3, CreaseGeom, Curve3, Line3};
use crate::error::{GeomError, GeomResult};
use crate::expr::Env;
use crate::math::*;
use crate::model::{FeatureId, Keep, NameScheme, PmlCoordKind, RegionKind};
use crate::predicates::{estimate, expansion_sum_slice, incircle, orient2d, orient3d, two_diff, two_prod};
use crate::prim::{Body, DGeom, DSeg, LShape, Poly3, Prim3, Revolved, RevolvedSolid, SolidGeom, Style};
use crate::scene::{Cache, ImprintSpec3, Node, OutwardPmlSpec, RegionX, Scene};
use crate::ssi_tier1::{self, SsiResult};
use crate::surface3::{
    Cone3, CornerId, CreaseId, Cylinder3, Extrude3, ExtrudeWall2d, FaceId, Plane3, PlcCorner, PlcCreaseEdge, PlcTri,
    RevolvedCurve3, Sphere3, Surface3, SurfaceId, TaggedPlc, Torus3,
};
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::f64::consts::PI;
use std::sync::Arc;

// ============================================================================
// Public Entry Points & Types
// ============================================================================

/// Specification of a 2D conductive sheet (zero-thickness or finite-thickness) placed in an arbitrary [`Pose3`].
#[derive(Clone, Debug)]
pub struct SheetSpec {
    pub name: String,
    pub feature: FeatureId,
    pub pose: Pose3,
    pub z_local: f64,
    pub thickness: f64,
    pub etch_depth: f64,
    pub shape_prims: Vec<usize>,
    pub prims: Vec<Prim3>,
    pub expr: Node,
}

/// Builds a 3D [`Complex`] with populated [`crate::complex::Complex3`] and
/// [`crate::surface3::TaggedPlc`] for general 3D CSG scenes.
pub fn build(scene: &Scene, cache: &mut Cache) -> GeomResult<Complex> {
    build_with_delta(scene, cache, None)
}

/// Same as [`build`], using an explicit surface chord bound `delta` when supplied.
pub fn build_with_delta(scene: &Scene, cache: &mut Cache, delta: Option<f64>) -> GeomResult<Complex> {
    if scene.dim != 3 {
        return Err(GeomError("plc3::build requires a 3D Scene".into()));
    }
    let prims3: Vec<Prim3> = scene.prims.iter().map(|p| Prim3::from_prim(p.as_ref(), scene.axis)).collect();

    let pm = crate::scene::axis_perm(scene.axis);
    let mut axes = [[0.0; 3]; 3];
    for i in 0..3 {
        axes[i][pm[i]] = 1.0;
    }
    let scene_pose = Pose3 { origin: [0.0; 3], axes, scale: 1.0 };

    let mut sheets = Vec::with_capacity(scene.sheets.len());
    for sh in &scene.sheets {
        let mut leaves = Vec::new();
        sh.expr.leaves(&mut leaves);
        leaves.sort_unstable();
        leaves.dedup();
        sheets.push(SheetSpec {
            name: sh.name.clone(),
            feature: sh.feature,
            pose: scene_pose,
            z_local: sh.z,
            thickness: sh.thickness,
            etch_depth: sh.etch_depth,
            shape_prims: leaves,
            prims: Vec::new(),
            expr: sh.expr.clone(),
        });
    }

    let mut world_bounds = Aabb::EMPTY;
    for p in &prims3 {
        if !p.aux && !p.bbox.is_empty() {
            world_bounds = world_bounds.union(&p.bbox);
        }
    }
    if world_bounds.is_empty() {
        world_bounds = scene.bounds;
    }

    build_prims3(
        &prims3,
        &scene.regions,
        &sheets,
        &[],
        &scene.outward_pmls,
        scene.naming,
        world_bounds,
        scene.axis,
        &scene.env,
        delta,
        cache,
    )
}

/// World-frame posed 3D exact-predicate tagged-PLC builder over arbitrary-pose [`Prim3`] solids,
/// reverse-painter [`RegionX`] layers, embedded [`SheetSpec`] sheets, and arbitrary oblique half-space cuts.
#[allow(clippy::too_many_arguments)]
pub fn build_prims3(
    prims: &[Prim3],
    regions: &[RegionX],
    sheets: &[SheetSpec],
    cuts: &[([f64; 3], f64, Keep, FeatureId, String)],
    outward_pmls: &[OutwardPmlSpec],
    naming: NameScheme,
    bounds: Aabb,
    axis: usize,
    env: &Env,
    delta: Option<f64>,
    cache: &mut Cache,
) -> GeomResult<Complex> {
    build_prims3_with_taper(prims, &[], regions, sheets, cuts, outward_pmls, naming, bounds, axis, env, delta, cache)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn build_prims3_with_taper(
    prims: &[Prim3],
    prim_taper_rad: &[f64],
    regions: &[RegionX],
    sheets: &[SheetSpec],
    cuts: &[([f64; 3], f64, Keep, FeatureId, String)],
    outward_pmls: &[OutwardPmlSpec],
    naming: NameScheme,
    bounds: Aabb,
    axis: usize,
    env: &Env,
    delta: Option<f64>,
    cache: &mut Cache,
) -> GeomResult<Complex> {
    let empty_gen = BTreeSet::new();
    build_prims3_with_extras(
        prims,
        prim_taper_rad,
        regions,
        sheets,
        &[],
        &empty_gen,
        cuts,
        outward_pmls,
        naming,
        bounds,
        axis,
        env,
        delta,
        cache,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn build_prims3_with_extras(
    prims: &[Prim3],
    prim_taper_rad: &[f64],
    regions: &[RegionX],
    sheets: &[SheetSpec],
    imprints: &[ImprintSpec3],
    _generated_regions: &BTreeSet<usize>,
    cuts: &[([f64; 3], f64, Keep, FeatureId, String)],
    outward_pmls: &[OutwardPmlSpec],
    naming: NameScheme,
    bounds: Aabb,
    axis: usize,
    _env: &Env,
    delta: Option<f64>,
    _cache: &mut Cache,
) -> GeomResult<Complex> {
    if let Some(d) = delta {
        if !d.is_finite() || d <= 0.0 {
            return Err(GeomError(format!("plc3 delta must be positive and finite, got {d}")));
        }
    }

    // Compute world bounds from non-aux prims if caller passed empty bounds.
    let mut world_bb = bounds;
    if world_bb.is_empty() {
        for p in prims {
            if !p.aux && !p.bbox.is_empty() {
                world_bb = world_bb.union(&p.bbox);
            }
        }
    }
    let diag = world_bb.diagonal().max(1e-30);
    let delta_eff = delta.unwrap_or_else(|| (5e-4 * diag).max(1e-30));
    let tol = (1e-10 * diag).max(1e-30);
    let ssi_tol = (1e-9 * diag).max(1e-30);
    let weld_tol = (1e-9 * diag).max(1e-30);
    let plane_eps = (1e-11 * diag).max(1e-30);
    let coplanar_tol = (1e-10 * diag).max(1e-30);

    // 1. Fold finite-thickness conductor cavity sheets (`thickness > 0`) and oblique cuts into `all_prims` + `eff_regions`.
    let mut all_prims: Vec<Prim3> = prims.to_vec();
    let mut all_tapers: Vec<f64> = (0..prims.len()).map(|i| prim_taper_rad.get(i).copied().unwrap_or(0.0)).collect();
    let mut all_role_override: Vec<Option<String>> = vec![None; prims.len()];
    let mut eff_regions: Vec<RegionX> = regions.to_vec();
    let mut zero_sheets: Vec<SheetSpec> = Vec::new();
    let mut sheet_thickness_m: BTreeMap<String, f64> = BTreeMap::new();
    let mut sheet_etch_depth_m: BTreeMap<String, f64> = BTreeMap::new();

    for sh in sheets {
        if sh.thickness < 0.0 || sh.etch_depth < 0.0 {
            return Err(GeomError(format!(
                "Sheet '{}' thickness ({}) and etch_depth ({}) must be non-negative",
                sh.name, sh.thickness, sh.etch_depth
            )));
        }
        if sh.thickness > 0.0 {
            sheet_thickness_m.insert(sh.name.clone(), sh.thickness);
            if sh.etch_depth > 0.0 {
                sheet_etch_depth_m.insert(sh.name.clone(), sh.etch_depth);
            }
            let src_prims: &[Prim3] = if sh.prims.is_empty() { prims } else { &sh.prims };
            let mut leaf_remap: BTreeMap<usize, usize> = BTreeMap::new();
            let mut leaves = Vec::new();
            sh.expr.leaves(&mut leaves);
            leaves.sort_unstable();
            leaves.dedup();
            for lidx in leaves {
                if let Some(lp) = src_prims.get(lidx) {
                    if let SolidGeom::Prism { shape, xf, axis: ax, .. } = &lp.solid {
                        let solid = SolidGeom::Prism {
                            shape: shape.clone(),
                            xf: *xf,
                            z: (sh.z_local, sh.z_local + sh.thickness),
                            axis: *ax,
                            style: Style::Plain,
                        };
                        let idx = all_prims.len();
                        all_prims.push(Prim3::new(sh.feature, sh.name.clone(), sh.pose, solid, true));
                        all_tapers.push(0.0);
                        all_role_override.push(Some("sheet".to_string()));
                        leaf_remap.insert(lidx, idx);
                    }
                }
            }
            fn remap_node(n: &Node, m: &BTreeMap<usize, usize>) -> Node {
                match n {
                    Node::Empty => Node::Empty,
                    Node::Prim(i) => m.get(i).copied().map_or(Node::Empty, Node::Prim),
                    Node::Union(v) => Node::Union(v.iter().map(|x| remap_node(x, m)).collect()),
                    Node::Inter(v) => Node::Inter(v.iter().map(|x| remap_node(x, m)).collect()),
                    Node::Diff(a, b) => {
                        Node::Diff(Box::new(remap_node(a, m)), b.iter().map(|x| remap_node(x, m)).collect())
                    }
                }
            }
            let cav_expr = remap_node(&sh.expr, &leaf_remap);
            if cav_expr != Node::Empty {
                eff_regions.push(RegionX {
                    name: sh.name.clone(),
                    kind: RegionKind::Hole,
                    feature: sh.feature,
                    pinned_id: None,
                    expr: cav_expr,
                    parent: None,
                    pml: None,
                });
            }
        } else {
            if sh.etch_depth > 0.0 {
                sheet_etch_depth_m.insert(sh.name.clone(), sh.etch_depth);
            }
            zero_sheets.push(sh.clone());
        }
    }

    for &(normal_raw, offset_raw, keep, feat_id, ref cut_name) in cuts {
        let nl = norm3(normal_raw);
        if !nl.is_finite() || nl < 1e-12 {
            return Err(GeomError(format!("Cut '{cut_name}' needs a nonzero normal")));
        }
        let n = mul3(normal_raw, 1.0 / nl);
        let off = offset_raw / nl;
        let cut_prim = build_cut_prim(n, off, keep, feat_id, cut_name, world_bb, diag);
        let cut_idx = all_prims.len();
        all_prims.push(cut_prim);
        all_tapers.push(0.0);
        all_role_override.push(None);
        let h = Node::Prim(cut_idx);
        for r in &mut eff_regions {
            if r.expr != Node::Empty {
                r.expr = Node::Inter(vec![std::mem::replace(&mut r.expr, Node::Empty), h.clone()]);
            }
        }
    }

    // Identify which volumetric prims are actually referenced by active regions.
    let mut referenced_prims: BTreeSet<usize> = BTreeSet::new();
    for r in &eff_regions {
        let mut leaves = Vec::new();
        r.expr.leaves(&mut leaves);
        for l in leaves {
            if l < all_prims.len() {
                referenced_prims.insert(l);
            }
        }
    }

    if eff_regions.is_empty() || referenced_prims.is_empty() {
        let mut cx = Complex { dim: 3, tol, axis: 2, ..Default::default() };
        cx.sync_complex3();
        if let Some(cx3) = cx.complex3.as_mut() {
            cx3.tagged_plc = Some(TaggedPlc::default());
        }
        return Ok(cx);
    }

    // 2. Decompose every referenced Prim3 and every zero-thickness SheetSpec into Surface3 patches + watertight meshes.
    let mut surfaces: Vec<Arc<dyn Surface3>> = Vec::new();
    let mut surf_solid: Vec<usize> = Vec::new();
    let mut surf_bbox: Vec<Bbox3> = Vec::new();
    let mut weld = VertexWelder::new(world_bb.center(), weld_tol);
    let mut init_tris: Vec<InitTri> = Vec::new();

    // Per-solid watertight mesh data for exact point-in-mesh classification.
    let mut solid_meshes: BTreeMap<usize, SolidMesh> = BTreeMap::new();
    let mut solid_deltas: BTreeMap<usize, f64> = BTreeMap::new();

    for &pidx in &referenced_prims {
        let p = &all_prims[pidx];
        let taper_rad = all_tapers[pidx];
        let solid_delta = effective_solid_delta(p, delta_eff, delta.is_some());
        let use_mesh_delta = taper_rad != 0.0 || matches!(p.solid, SolidGeom::Swept(_) | SolidGeom::Lofted(_));
        solid_deltas.insert(pidx, if use_mesh_delta { 2.0 * diag } else { solid_delta });
        let start_tri = init_tris.len();
        decompose_prim3(
            p,
            pidx,
            taper_rad,
            all_role_override[pidx].as_deref(),
            solid_delta,
            &mut surfaces,
            &mut surf_solid,
            &mut surf_bbox,
            &mut weld,
            &mut init_tris,
        )?;
        let tri_indices: Vec<usize> = (start_tri..init_tris.len()).collect();
        let mesh = SolidMesh::from_init_tris(&weld.verts, &init_tris, &tri_indices);
        solid_meshes.insert(pidx, mesh);
    }

    // Decompose zero-thickness sheets.
    let mut sheet_solid_base = all_prims.len();
    let mut sheet_eval_data: Vec<SheetEvalData> = Vec::with_capacity(zero_sheets.len());
    for (si, sh) in zero_sheets.iter().enumerate() {
        let sh_prims: &[Prim3] = if sh.prims.is_empty() { &all_prims } else { &sh.prims };
        let mut leaves = Vec::new();
        sh.expr.leaves(&mut leaves);
        leaves.sort_unstable();
        leaves.dedup();
        if leaves.is_empty() && !sh.shape_prims.is_empty() {
            leaves = sh.shape_prims.clone();
        }
        let mut leaf_solid_ids = Vec::new();
        for &lidx in &leaves {
            if lidx >= sh_prims.len() {
                continue;
            }
            let sid = sheet_solid_base;
            sheet_solid_base += 1;
            leaf_solid_ids.push((lidx, sid));
            decompose_sheet_leaf(
                sh,
                si,
                &sh_prims[lidx],
                sid,
                delta_eff,
                &mut surfaces,
                &mut surf_solid,
                &mut surf_bbox,
                &mut weld,
                &mut init_tris,
            )?;
        }
        sheet_eval_data.push(SheetEvalData { use_main_prims: sh.prims.is_empty(), leaf_solid_ids });
    }

    // Decompose non-destructive Imprint tools (`ImprintSpec3`), tagging their triangles with `imprint_idx`.
    let mut imprint_solid_base = sheet_solid_base;
    let mut imprint_eval_data: Vec<ImprintEvalData> = Vec::with_capacity(imprints.len());
    let mut imprint_solid_meshes: BTreeMap<usize, SolidMesh> = BTreeMap::new();
    for (imp_idx, imp) in imprints.iter().enumerate() {
        let mut leaves = Vec::new();
        imp.tool.leaves(&mut leaves);
        leaves.sort_unstable();
        leaves.dedup();
        if leaves.is_empty() && !imp.tool_prims.is_empty() {
            leaves = imp.tool_prims.clone();
        }
        let mut leaf_solid_ids = Vec::new();
        for &lidx in &leaves {
            let Some(lp) = all_prims.get(lidx) else {
                continue;
            };
            let syn_sid = imprint_solid_base;
            imprint_solid_base += 1;
            leaf_solid_ids.push((lidx, syn_sid));
            let start_tri = init_tris.len();
            if imp.tool_is_lamina {
                decompose_imprint_lamina(
                    imp,
                    imp_idx,
                    lp,
                    syn_sid,
                    delta_eff,
                    &mut surfaces,
                    &mut surf_solid,
                    &mut surf_bbox,
                    &mut weld,
                    &mut init_tris,
                )?;
            } else {
                let s_delta = effective_solid_delta(lp, delta_eff, delta.is_some());
                let taper_rad = all_tapers.get(lidx).copied().unwrap_or(0.0);
                decompose_prim3(
                    lp,
                    syn_sid,
                    taper_rad,
                    Some("imprint"),
                    s_delta,
                    &mut surfaces,
                    &mut surf_solid,
                    &mut surf_bbox,
                    &mut weld,
                    &mut init_tris,
                )?;
                let tri_indices: Vec<usize> = (start_tri..init_tris.len()).collect();
                imprint_solid_meshes.insert(lidx, SolidMesh::from_init_tris(&weld.verts, &init_tris, &tri_indices));
            }
            for it in &mut init_tris[start_tri..] {
                it.is_sheet = false;
                it.sheet_idx = None;
                it.imprint_idx = Some(imp_idx);
                it.prov = Prov { feature: imp.feature, instance: imp.name.clone(), role: "imprint".into() };
            }
        }
        imprint_eval_data.push(ImprintEvalData { leaf_solid_ids });
    }

    // Recompute tighter minimum initial edge length to ensure weld_tol never collapses distinct initial vertices.
    let mut min_init_edge = f64::INFINITY;
    for t in &init_tris {
        for e in [(t.v[0], t.v[1]), (t.v[1], t.v[2]), (t.v[2], t.v[0])] {
            let l = norm3(sub3(weld.verts[e.1 as usize], weld.verts[e.0 as usize]));
            if l > 0.0 && l < min_init_edge {
                min_init_edge = l;
            }
        }
    }
    if min_init_edge.is_finite() {
        weld.tol = weld.tol.min(0.05 * min_init_edge).max(1e-14 * diag);
    }

    // 3. Tier-1 analytic seam & algebraic tangency oracle over overlapping distinct-solid surface patches.
    let mut ssi_curves: BTreeMap<(SurfaceId, SurfaceId), Vec<CreaseGeom>> = BTreeMap::new();
    let patch_bvh = AabbBvh3::build(surf_bbox.clone());
    for sa in 0..surfaces.len() {
        let bb_a = surf_bbox[sa];
        if bb_a.is_empty() {
            continue;
        }
        let mut cands = Vec::new();
        patch_bvh.query_box(&bb_a, ssi_tol, |sb_u32| {
            let sb = sb_u32 as usize;
            if sb > sa && surf_solid[sb] != surf_solid[sa] {
                cands.push(sb);
            }
        });
        cands.sort_unstable();
        for sb in cands {
            let bb_b = surf_bbox[sb];
            let ov_lo = [
                bb_a.lo[0].max(bb_b.lo[0]) - ssi_tol,
                bb_a.lo[1].max(bb_b.lo[1]) - ssi_tol,
                bb_a.lo[2].max(bb_b.lo[2]) - ssi_tol,
            ];
            let ov_hi = [
                bb_a.hi[0].min(bb_b.hi[0]) + ssi_tol,
                bb_a.hi[1].min(bb_b.hi[1]) + ssi_tol,
                bb_a.hi[2].min(bb_b.hi[2]) + ssi_tol,
            ];
            if ov_lo[0] > ov_hi[0] || ov_lo[1] > ov_hi[1] || ov_lo[2] > ov_hi[2] {
                continue;
            }
            let overlap_bb = Aabb::new(ov_lo, ov_hi);
            // Propagate algebraic grazing/tangency errors cleanly!
            if let Some(SsiResult::Curves(cs)) =
                ssi_tier1::intersect_surface_pair(&surfaces[sa], &surfaces[sb], overlap_bb, ssi_tol)?
            {
                if !cs.is_empty() {
                    ssi_curves.insert((SurfaceId(sa as u32), SurfaceId(sb as u32)), cs);
                }
            }
        }
    }

    // 4. Exact-predicate 3D triangle-triangle arrangement (coplanar groups + transverse splits + global edge sync).
    let arranged_tris = arrange_triangles_exact(&init_tris, &mut weld, plane_eps, coplanar_tol, diag)?;

    // 5. Reverse-painter cell classification with combinatorial owner flips + exact mesh point-in-solid.
    let mut kept_tris = classify_arranged_triangles(
        &arranged_tris,
        &weld.verts,
        &all_prims,
        &all_tapers,
        &eff_regions,
        &zero_sheets,
        &sheet_eval_data,
        imprints,
        &imprint_eval_data,
        &imprint_solid_meshes,
        &solid_meshes,
        &solid_deltas,
        diag,
    );

    // 6. Pre-snap sliver cleanup (flips collinear seam slivers on planar faces before snapping).
    let empty_corners = BTreeMap::new();
    cleanup_slivers(&mut weld.verts, &mut kept_tris, &surfaces, &empty_corners, diag);

    // 7. Analytic vertex snapping (1-surface Surface3, 2-surface Tier-1 Curve3 / Newton, 3-surface corner Newton).
    let corner_map = snap_vertices_analytic(&mut weld.verts, &kept_tris, &surfaces, &ssi_curves, delta_eff, tol, diag);

    // 7b. Snap outer OutwardPml / boundary window vertices onto exact analytic Plane3 / Cylinder3 / Sphere3 (< 1e-12).
    if !outward_pmls.is_empty() {
        snap_outward_pml_outer_vertices(&mut weld.verts, &kept_tris, outward_pmls, axis, delta_eff, diag);
    }

    // 8. Post-snap combinatorial sliver cleanup (non-crease obtuse flips).
    cleanup_slivers(&mut weld.verts, &mut kept_tris, &surfaces, &corner_map, diag);

    // 9. Compute region volumes, drop empty regions, remap region IDs, and build TaggedPlc + Complex + Complex3.
    build_complex_from_plc(
        &weld.verts,
        kept_tris,
        &surfaces,
        &ssi_curves,
        &corner_map,
        &eff_regions,
        &zero_sheets,
        &sheet_thickness_m,
        &sheet_etch_depth_m,
        naming,
        delta_eff,
        tol,
        diag,
    )
}

// ============================================================================
// Core Data Structures
// ============================================================================

#[derive(Clone, Debug)]
struct InitTri {
    v: [u32; 3],
    solid_idx: usize,
    surface_id: SurfaceId,
    is_sheet: bool,
    sheet_idx: Option<usize>,
    imprint_idx: Option<usize>,
    prov: Prov,
}

#[derive(Clone, Debug)]
struct TriOwner {
    solid_idx: usize,
    surface_id: SurfaceId,
    is_sheet: bool,
    sheet_idx: Option<usize>,
    imprint_idx: Option<usize>,
    /// +1 if the arranged triangle's right-hand normal aligns with this owner's outward normal, -1 if opposite.
    orient: i8,
    prov: Prov,
}

#[derive(Clone, Debug)]
struct ArrangedTri {
    v: [u32; 3],
    owners: Vec<TriOwner>,
}

#[derive(Clone, Debug)]
struct KeptTri {
    v: [u32; 3],
    surface_id: SurfaceId,
    region_neg: Option<usize>, // scene region index on -n side (Complex Face.first)
    region_pos: Option<usize>, // scene region index on +n side (Complex Face.second)
    is_sheet: bool,
    sheet_idx: Option<usize>,
    imprint_idx: Option<usize>,
    prov: Prov,
}

struct SheetEvalData {
    use_main_prims: bool,
    leaf_solid_ids: Vec<(usize, usize)>, // (prim_idx_in_sheet_prims, synthetic_solid_id)
}

struct ImprintEvalData {
    leaf_solid_ids: Vec<(usize, usize)>, // (prim_idx_in_all_prims, synthetic_solid_id)
}

/// Deterministic spatial vertex welder backed by `BTreeMap` over quantized grid cells.
struct VertexWelder {
    verts: Vec<V3>,
    origin: V3,
    tol: f64,
    cell_size: f64,
    grid: BTreeMap<(i64, i64, i64), Vec<u32>>,
}

impl VertexWelder {
    fn new(origin: V3, tol: f64) -> Self {
        let cell_size = (8.0 * tol).max(1e-30);
        Self { verts: Vec::new(), origin, tol, cell_size, grid: BTreeMap::new() }
    }

    fn cell_key(&self, p: V3) -> (i64, i64, i64) {
        let rel = sub3(p, self.origin);
        (
            (rel[0] / self.cell_size).floor() as i64,
            (rel[1] / self.cell_size).floor() as i64,
            (rel[2] / self.cell_size).floor() as i64,
        )
    }

    fn insert(&mut self, p: V3) -> u32 {
        let tol2 = self.tol * self.tol;
        let rel = sub3(p, self.origin);
        let kx0 = ((rel[0] - self.tol) / self.cell_size).floor() as i64;
        let kx1 = ((rel[0] + self.tol) / self.cell_size).floor() as i64;
        let ky0 = ((rel[1] - self.tol) / self.cell_size).floor() as i64;
        let ky1 = ((rel[1] + self.tol) / self.cell_size).floor() as i64;
        let kz0 = ((rel[2] - self.tol) / self.cell_size).floor() as i64;
        let kz1 = ((rel[2] + self.tol) / self.cell_size).floor() as i64;
        let mut best: Option<(f64, u32)> = None;
        for kx in kx0..=kx1 {
            for ky in ky0..=ky1 {
                for kz in kz0..=kz1 {
                    if let Some(bucket) = self.grid.get(&(kx, ky, kz)) {
                        for &vid in bucket {
                            let d = sub3(self.verts[vid as usize], p);
                            let d2 = dot3(d, d);
                            if d2 <= tol2 {
                                best = match best {
                                    None => Some((d2, vid)),
                                    Some((bd2, bvid)) => {
                                        let eps2 = (1e-12 * tol2).max(f64::MIN_POSITIVE);
                                        if d2 < bd2 - eps2 || ((d2 - bd2).abs() <= eps2 && vid < bvid) {
                                            Some((d2, vid))
                                        } else {
                                            Some((bd2, bvid))
                                        }
                                    }
                                };
                            }
                        }
                    }
                }
            }
        }
        if let Some((_, vid)) = best {
            return vid;
        }
        let vid = self.verts.len() as u32;
        self.verts.push(p);
        let key = self.cell_key(p);
        self.grid.entry(key).or_default().push(vid);
        vid
    }
}

/// BVH-accelerated closed watertight mesh for exact point-in-solid parity/winding classification.
struct SolidMesh {
    tris: Vec<[V3; 3]>,
    bvh: AabbBvh3,
    bbox: Bbox3,
}

impl SolidMesh {
    fn from_init_tris(verts: &[V3], init_tris: &[InitTri], indices: &[usize]) -> Self {
        let mut tris = Vec::with_capacity(indices.len());
        let mut boxes = Vec::with_capacity(indices.len());
        let mut bbox = Bbox3::EMPTY;
        for &ti in indices {
            let t = &init_tris[ti];
            let a = verts[t.v[0] as usize];
            let b = verts[t.v[1] as usize];
            let c = verts[t.v[2] as usize];
            let mut tb = Bbox3::EMPTY;
            tb.grow(a);
            tb.grow(b);
            tb.grow(c);
            bbox = bbox.union(&tb);
            tris.push([a, b, c]);
            boxes.push(tb);
        }
        let bvh = AabbBvh3::build(boxes);
        Self { tris, bvh, bbox }
    }

    /// Exact point-in-closed-mesh test using BVH-accelerated non-grazing ray casting with
    /// Van Oosterom-Strackee solid-angle winding fallback.
    fn contains_point(&self, p: V3, diag: f64) -> bool {
        if self.tris.is_empty() || !self.bbox.contains_point(p, 1e-9 * diag) {
            return false;
        }
        const RAYS: [V3; 7] = [
            [0.9238795325112867, 0.3430854672227922, 0.1695713167608222],
            [0.2419218955996677, 0.9335804264972017, 0.2643850908012302],
            [0.2957080464617908, 0.2145966026289347, 0.930_862_483_157_253],
            [-0.871_575_537_124_549, 0.4121320343559643, 0.2655245965661467],
            [0.4472135954999579, -0.8366600265340756, 0.3162277660168379],
            [0.196_116_135_138_184, 0.4902903378454601, -0.8492077937221492],
            [-0.5773502691896258, -0.5144957554275266, 0.6340347009430956],
        ];
        const BARY_EPS: f64 = 1e-10;
        let t_max = 2.0 * self.bbox.diagonal().max(diag);
        let t_eps = 1e-12 * diag;
        let pad = 1e-9 * diag;

        let mut cand_ids = Vec::new();
        for &raw_dir in &RAYS {
            let dir = unit3(raw_dir);
            cand_ids.clear();
            self.bvh.query_ray(p, dir, t_max, pad, |id| cand_ids.push(id as usize));
            let mut crossings = 0usize;
            let mut ambiguous = false;
            for &idx in &cand_ids {
                let [a, b, c] = self.tris[idx];
                let e1 = sub3(b, a);
                let e2 = sub3(c, a);
                let tri_n = cross3(e1, e2);
                let tri_scale = norm3(tri_n);
                if tri_scale <= 0.0 {
                    continue;
                }
                let h = cross3(dir, e2);
                let det = dot3(e1, h);
                if det.abs() < 1e-11 * tri_scale {
                    let n_unit = mul3(tri_n, 1.0 / tri_scale);
                    if dot3(sub3(p, a), n_unit).abs() < 1e-9 * diag {
                        ambiguous = true;
                        break;
                    }
                    continue;
                }
                let inv_det = 1.0 / det;
                let s = sub3(p, a);
                let u = inv_det * dot3(s, h);
                let q = cross3(s, e1);
                let v = inv_det * dot3(dir, q);
                let w = 1.0 - u - v;
                let t = inv_det * dot3(e2, q);
                if t > -t_eps && u >= -BARY_EPS && v >= -BARY_EPS && w >= -BARY_EPS {
                    if u <= BARY_EPS || v <= BARY_EPS || w <= BARY_EPS || t <= t_eps {
                        ambiguous = true;
                        break;
                    }
                    crossings += 1;
                }
            }
            if !ambiguous {
                return crossings % 2 == 1;
            }
        }

        // Solid-angle winding fallback (exact for closed manifold meshes).
        let omega: f64 = self
            .tris
            .iter()
            .map(|&[a, b, c]| {
                let ra = sub3(a, p);
                let rb = sub3(b, p);
                let rc = sub3(c, p);
                let la = norm3(ra);
                let lb = norm3(rb);
                let lc = norm3(rc);
                let num = dot3(ra, cross3(rb, rc));
                let den = la * lb * lc + dot3(ra, rb) * lc + dot3(rb, rc) * la + dot3(rc, ra) * lb;
                2.0 * num.atan2(den)
            })
            .sum();
        omega.abs() > 2.0 * PI
    }
}

// ============================================================================
// Solid Decomposition into Surface3 Patches & Watertight Meshes
// ============================================================================

fn effective_solid_delta(p: &Prim3, delta_global: f64, explicit_delta: bool) -> f64 {
    if explicit_delta {
        return delta_global;
    }
    let min_r = match &p.solid {
        SolidGeom::Body(Body::Sphere { r, .. }) => Some(p.pose.scale * r.abs()),
        SolidGeom::Body(Body::Torus { small, .. }) => Some(p.pose.scale * small.abs()),
        SolidGeom::Body(Body::Cone { r0, r1, .. } | Body::ConeSide { r0, r1, .. }) => {
            Some(p.pose.scale * r0.max(*r1).abs())
        }
        SolidGeom::Body(Body::CylSide { r, .. } | Body::Disk { r, .. }) => Some(p.pose.scale * r.abs()),
        SolidGeom::Body(Body::Annulus { r_out, .. }) => Some(p.pose.scale * r_out.abs()),
        SolidGeom::Revolved(rev) => Some(p.pose.scale * rev.pts.iter().map(|q| q[0]).fold(0.0_f64, f64::max)),
        SolidGeom::RevolvedSolid(rev) => {
            let bb = rev.bbox();
            let rmax = bb.hi[0].max(bb.hi[1]).max(-bb.lo[0]).max(-bb.lo[1]);
            let min_arc = rev
                .segs
                .iter()
                .filter_map(|s| match s.geom {
                    DGeom::Arc { r, .. } => Some(r.abs()),
                    DGeom::Ell { a, b, .. } | DGeom::EllArc { a, b, .. } => {
                        let big = a.max(b).max(1e-30);
                        let sm = a.min(b);
                        Some(sm * sm / big)
                    }
                    _ => None,
                })
                .fold(f64::INFINITY, f64::min);
            let rc = if min_arc.is_finite() { min_arc.min(rmax) } else { rmax };
            Some(p.pose.scale * rc)
        }
        SolidGeom::Prism { shape, xf, .. } => match shape {
            LShape::Circle { r, .. } => Some(p.pose.scale * xf.scale() * r.abs()),
            LShape::Ellipse { a, b, .. } => {
                let big = a.max(*b).max(1e-30);
                let sm = a.min(*b);
                Some(p.pose.scale * xf.scale() * (sm * sm / big))
            }
            LShape::Rounded { r, .. } => Some(p.pose.scale * xf.scale() * r.abs()),
            _ => None,
        },
        SolidGeom::Poly(_) => None,
        SolidGeom::Swept(s) => {
            if !matches!(s.shape, LShape::Rect { .. } | LShape::Poly { .. })
                || s.spine
                    .to_segs()
                    .is_ok_and(|segs| segs.iter().any(|seg| !matches!(seg, crate::sweep_loft::SpineSeg3::Line { .. })))
            {
                s.min_curvature_radius().map(|r| p.pose.scale * r)
            } else {
                None
            }
        }
        SolidGeom::Lofted(l) => {
            if l.sections.iter().any(|s| !matches!(s.shape, LShape::Rect { .. } | LShape::Poly { .. })) {
                l.min_curvature_radius().map(|r| p.pose.scale * r)
            } else {
                None
            }
        }
        SolidGeom::Brep(b) => b.min_curvature_radius.map(|r| p.pose.scale * r),
    };
    match min_r {
        Some(r) if r > 0.0 => delta_global.min(2e-3 * r).max(1e-30),
        _ => delta_global,
    }
}

fn pose_is_mirrored(pose: &Pose3) -> bool {
    dot3(cross3(pose.axes[0], pose.axes[1]), pose.axes[2]) < 0.0
}

fn right_handed_axis_pose(pose: &Pose3, origin_world: V3) -> Pose3 {
    let e2 = unit3(pose.axes[2]);
    let e0 = unit3(pose.axes[0]);
    let e1 = cross3(e2, e0);
    Pose3 { origin: origin_world, axes: [e0, e1, e2], scale: pose.scale }
}

fn register_surface(
    surf: Arc<dyn Surface3>,
    solid_idx: usize,
    surfaces: &mut Vec<Arc<dyn Surface3>>,
    surf_solid: &mut Vec<usize>,
    surf_bbox: &mut Vec<Bbox3>,
) -> SurfaceId {
    let id = SurfaceId(surfaces.len() as u32);
    surfaces.push(surf);
    surf_solid.push(solid_idx);
    surf_bbox.push(Bbox3::EMPTY);
    id
}

type TriEmitSink<'a> = (&'a VertexWelder, &'a mut [Bbox3], &'a mut Vec<InitTri>);

fn emit_tri(
    v: [u32; 3],
    flip: bool,
    solid_idx: usize,
    surface_id: SurfaceId,
    sheet_idx: Option<usize>,
    prov: &Prov,
    (weld, surf_bbox, init_tris): TriEmitSink<'_>,
) {
    if v[0] == v[1] || v[1] == v[2] || v[2] == v[0] {
        return;
    }
    let tri_v = if flip { [v[0], v[2], v[1]] } else { v };
    let p0 = weld.verts[tri_v[0] as usize];
    let p1 = weld.verts[tri_v[1] as usize];
    let p2 = weld.verts[tri_v[2] as usize];
    let area_eps = (1e-4 * weld.tol) * (1e-4 * weld.tol);
    if norm3(cross3(sub3(p1, p0), sub3(p2, p0))) <= area_eps {
        return;
    }
    let bb = &mut surf_bbox[surface_id.0 as usize];
    bb.grow(p0);
    bb.grow(p1);
    bb.grow(p2);
    init_tris.push(InitTri {
        v: tri_v,
        solid_idx,
        surface_id,
        is_sheet: sheet_idx.is_some(),
        sheet_idx,
        imprint_idx: None,
        prov: prov.clone(),
    });
}

fn angular_steps_for_chord(r_world: f64, sweep: f64, delta: f64, min_steps: usize, max_steps: usize) -> usize {
    if r_world <= 0.0 || delta <= 0.0 {
        return min_steps;
    }
    let ratio = (1.0 - delta / r_world).clamp(-1.0, 1.0);
    let dtheta = 2.0 * ratio.acos();
    if !dtheta.is_finite() || dtheta <= 1e-6 {
        return max_steps;
    }
    ((sweep.abs() / dtheta).ceil() as usize).clamp(min_steps, max_steps)
}

fn build_cut_prim(n: V3, off: f64, keep: Keep, feature: FeatureId, name: &str, mb: Aabb, diag: f64) -> Prim3 {
    let sgn = if keep == Keep::Above { 1.0 } else { -1.0 };
    let a = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let u = unit3(cross3(n, a));
    let v = cross3(n, u);
    let mc = if mb.is_empty() { [0.0; 3] } else { mb.center() };
    let dist_mc = (dot3(n, mc) - off).abs();
    let big = if mb.is_empty() { 10.0 * off.abs().max(1.0) } else { (10.0 * (diag + dist_mc)).max(1e-30) };
    let q = sub3(mc, mul3(n, dot3(n, mc) - off));
    let corner =
        |x: f64, y: f64, z: f64| add3(add3(q, add3(mul3(u, x * big), mul3(v, y * big))), mul3(n, sgn * z * big));
    let c = |i: usize, j: usize, k: usize| corner([-1.0, 1.0][i], [-1.0, 1.0][j], k as f64);
    let rings = vec![
        (vec![c(0, 0, 0), c(1, 0, 0), c(1, 1, 0), c(0, 1, 0)], "cut".to_string()),
        (vec![c(0, 0, 1), c(1, 0, 1), c(1, 1, 1), c(0, 1, 1)], "far0".to_string()),
        (vec![c(0, 0, 0), c(1, 0, 0), c(1, 0, 1), c(0, 0, 1)], "far1".to_string()),
        (vec![c(0, 1, 0), c(1, 1, 0), c(1, 1, 1), c(0, 1, 1)], "far2".to_string()),
        (vec![c(0, 0, 0), c(0, 1, 0), c(0, 1, 1), c(0, 0, 1)], "far3".to_string()),
        (vec![c(1, 0, 0), c(1, 1, 0), c(1, 1, 1), c(1, 0, 1)], "far4".to_string()),
    ];
    Prim3::new(feature, name.to_string(), Pose3::ID, SolidGeom::Poly(Poly3::new(rings)), true)
}

fn shape_world_segs_2d(shape: &LShape, xf: &Xf2, style: Style, axis: usize) -> Vec<DSeg> {
    let raw: Vec<(DGeom, String)> = match shape {
        LShape::Rect { lo, hi } => vec![
            (DGeom::Line { p0: [lo[0], lo[1]], p1: [hi[0], lo[1]] }, "bottom".into()),
            (DGeom::Line { p0: [hi[0], lo[1]], p1: [hi[0], hi[1]] }, "right".into()),
            (DGeom::Line { p0: [hi[0], hi[1]], p1: [lo[0], hi[1]] }, "top".into()),
            (DGeom::Line { p0: [lo[0], hi[1]], p1: [lo[0], lo[1]] }, "left".into()),
        ],
        LShape::Rounded { lo, hi, r } => {
            let r = *r;
            let (x0, y0, x1, y1) = (lo[0], lo[1], hi[0], hi[1]);
            let h = std::f64::consts::FRAC_PI_2;
            let mut v = Vec::new();
            let push_l = |v: &mut Vec<(DGeom, String)>, p0: V2, p1: V2, role: &str| {
                if dist2(p0, p1) > 0.0 {
                    v.push((DGeom::Line { p0, p1 }, role.to_string()));
                }
            };
            push_l(&mut v, [x0 + r, y0], [x1 - r, y0], "bottom");
            v.push((DGeom::Arc { c: [x1 - r, y0 + r], r, a0: -h, sweep: h }, "c_br".into()));
            push_l(&mut v, [x1, y0 + r], [x1, y1 - r], "right");
            v.push((DGeom::Arc { c: [x1 - r, y1 - r], r, a0: 0.0, sweep: h }, "c_tr".into()));
            push_l(&mut v, [x1 - r, y1], [x0 + r, y1], "top");
            v.push((DGeom::Arc { c: [x0 + r, y1 - r], r, a0: h, sweep: h }, "c_tl".into()));
            push_l(&mut v, [x0, y1 - r], [x0, y0 + r], "left");
            v.push((DGeom::Arc { c: [x0 + r, y0 + r], r, a0: 2.0 * h, sweep: h }, "c_bl".into()));
            v
        }
        LShape::Circle { c, r } => vec![(DGeom::Arc { c: *c, r: *r, a0: 0.0, sweep: TAU }, "edge".into())],
        LShape::Ellipse { c, a, b } => vec![(DGeom::Ell { c: *c, a: *a, b: *b, phi: 0.0 }, "edge".into())],
        LShape::Poly { pts, names } => (0..pts.len())
            .map(|i| {
                let role = names.get(i).cloned().unwrap_or_else(|| format!("e{i}"));
                (DGeom::Line { p0: pts[i], p1: pts[(i + 1) % pts.len()] }, role)
            })
            .collect(),
        LShape::Polyline { pts, names } => (0..pts.len().saturating_sub(1))
            .map(|i| {
                let role = names.get(i).cloned().unwrap_or_else(|| format!("s{i}"));
                (DGeom::Line { p0: pts[i], p1: pts[i + 1] }, role)
            })
            .collect(),
        LShape::Contour { segs } => segs.iter().map(|s| (s.geom.clone(), s.role.clone())).collect(),
    };

    let mut segs: Vec<DSeg> = raw.into_iter().map(|(g, role)| DSeg { geom: g.map(xf), role }).collect();
    if xf.mirrored() {
        for s in &mut segs {
            match &mut s.geom {
                DGeom::Line { p0, p1 } => std::mem::swap(p0, p1),
                DGeom::QuadBezier { p0, p2, .. } => std::mem::swap(p0, p2),
                DGeom::CubicBezier { p0, p1, p2, p3 } => {
                    std::mem::swap(p0, p3);
                    std::mem::swap(p1, p2);
                }
                DGeom::Arc { .. } | DGeom::Ell { .. } | DGeom::EllArc { .. } => {}
            }
        }
        segs.reverse();
    }
    let names = ["x", "y", "z"];
    for s in &mut segs {
        s.role = match style {
            Style::Plain => continue,
            Style::Extrude => format!("side:{}", s.role),
            Style::Cylinder => "side".to_string(),
            Style::Box => {
                let pm = crate::scene::axis_perm(axis);
                let (nx, ny) = (names[pm[0]], names[pm[1]]);
                match s.role.as_str() {
                    "left" => format!("{nx}min"),
                    "right" => format!("{nx}max"),
                    "bottom" => format!("{ny}min"),
                    _ => format!("{ny}max"),
                }
            }
        };
    }
    segs
}

/// Samples a 2D `DGeom` into ordered polyline points `[p_0, ..., p_m]` with chord error `<= delta_loc`.
fn discretize_dgeom_2d(geom: &DGeom, delta_loc: f64) -> Vec<V2> {
    match *geom {
        DGeom::Line { p0, p1 } => vec![p0, p1],
        DGeom::Arc { c, r, a0, sweep } => {
            let min_s = if sweep.abs() >= TAU - 1e-9 { 24 } else { 6 };
            let n = angular_steps_for_chord(r, sweep, delta_loc, min_s, 192);
            let mut pts = Vec::with_capacity(n + 1);
            for k in 0..=n {
                let ang = a0 + sweep * (k as f64) / (n as f64);
                pts.push([c[0] + r * ang.cos(), c[1] + r * ang.sin()]);
            }
            if sweep.abs() >= TAU - 1e-12 {
                *pts.last_mut().unwrap() = pts[0];
            }
            pts
        }
        DGeom::Ell { c, a, b, phi } => {
            let r_min = (a.min(b).powi(2) / a.max(b).max(1e-30)).max(1e-30);
            let n = angular_steps_for_chord(r_min, TAU, delta_loc, 32, 256);
            let (sp, cp) = phi.sin_cos();
            let mut pts = Vec::with_capacity(n + 1);
            for k in 0..=n {
                let th = if k == n { 0.0 } else { TAU * (k as f64) / (n as f64) };
                let lx = a * th.cos();
                let ly = b * th.sin();
                pts.push([c[0] + cp * lx - sp * ly, c[1] + sp * lx + cp * ly]);
            }
            pts
        }
        DGeom::EllArc { c, a, b, phi, a0, sweep } => {
            let r_min = (a.min(b).powi(2) / a.max(b).max(1e-30)).max(1e-30);
            let min_s = if sweep.abs() >= TAU - 1e-9 { 32 } else { 8 };
            let n = angular_steps_for_chord(r_min, sweep, delta_loc, min_s, 256);
            let (sp, cp) = phi.sin_cos();
            let mut pts = Vec::with_capacity(n + 1);
            for k in 0..=n {
                let th = a0 + sweep * (k as f64) / (n as f64);
                let lx = a * th.cos();
                let ly = b * th.sin();
                pts.push([c[0] + cp * lx - sp * ly, c[1] + sp * lx + cp * ly]);
            }
            if sweep.abs() >= TAU - 1e-12 {
                *pts.last_mut().unwrap() = pts[0];
            }
            pts
        }
        DGeom::QuadBezier { p0, p1, p2 } => {
            let mut out = vec![p0];
            fn sub_q(p0: V2, p1: V2, p2: V2, tol: f64, depth: usize, out: &mut Vec<V2>) {
                let mid_chord = mul2(add2(p0, p2), 0.5);
                let mid_curve = add2(mul2(mid_chord, 0.5), mul2(p1, 0.5));
                if depth >= 10 || dist2(mid_curve, mid_chord) <= tol {
                    out.push(p2);
                    return;
                }
                let m01 = mul2(add2(p0, p1), 0.5);
                let m12 = mul2(add2(p1, p2), 0.5);
                let m = mul2(add2(m01, m12), 0.5);
                sub_q(p0, m01, m, tol, depth + 1, out);
                sub_q(m, m12, p2, tol, depth + 1, out);
            }
            sub_q(p0, p1, p2, delta_loc.max(1e-30), 0, &mut out);
            out
        }
        DGeom::CubicBezier { p0, p1, p2, p3 } => {
            let mut out = vec![p0];
            fn sub_c(p0: V2, p1: V2, p2: V2, p3: V2, tol: f64, depth: usize, out: &mut Vec<V2>) {
                let d = sub2(p3, p0);
                let l = norm2(d).max(1e-30);
                let h1 = cross2(d, sub2(p1, p0)).abs() / l;
                let h2 = cross2(d, sub2(p2, p0)).abs() / l;
                if depth >= 10 || h1.max(h2) <= tol {
                    out.push(p3);
                    return;
                }
                let m01 = mul2(add2(p0, p1), 0.5);
                let m12 = mul2(add2(p1, p2), 0.5);
                let m23 = mul2(add2(p2, p3), 0.5);
                let a = mul2(add2(m01, m12), 0.5);
                let b = mul2(add2(m12, m23), 0.5);
                let m = mul2(add2(a, b), 0.5);
                sub_c(p0, m01, a, m, tol, depth + 1, out);
                sub_c(m, b, m23, p3, tol, depth + 1, out);
            }
            sub_c(p0, p1, p2, p3, delta_loc.max(1e-30), 0, &mut out);
            out
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn decompose_prim3(
    p: &Prim3,
    solid_idx: usize,
    taper_rad: f64,
    role_override: Option<&str>,
    delta: f64,
    surfaces: &mut Vec<Arc<dyn Surface3>>,
    surf_solid: &mut Vec<usize>,
    surf_bbox: &mut Vec<Bbox3>,
    weld: &mut VertexWelder,
    init_tris: &mut Vec<InitTri>,
) -> GeomResult<()> {
    let flip_pose = pose_is_mirrored(&p.pose);
    match &p.solid {
        SolidGeom::Prism { shape, xf, z, axis, style } => {
            let (zlo, zhi) = (z.0.min(z.1), z.0.max(z.1));
            if (zhi - zlo).abs() <= 0.0 {
                return Ok(());
            }
            let segs = shape_world_segs_2d(shape, xf, *style, *axis);
            let delta_loc = (delta / p.pose.scale.max(1e-30)).max(1e-30);

            // Discretize 2D perimeter first.
            let mut perim_2d: Vec<V2> = Vec::new();
            let mut seg_spans: Vec<(usize, usize, &DSeg)> = Vec::new();

            for seg in &segs {
                let pts = discretize_dgeom_2d(&seg.geom, delta_loc);
                if pts.len() < 2 {
                    continue;
                }
                let start_idx = perim_2d.len();
                for (k, &pt) in pts.iter().enumerate() {
                    if k == 0 && !perim_2d.is_empty() && dist2(*perim_2d.last().unwrap(), pt) <= 1e-8 * delta_loc {
                        continue;
                    }
                    if k + 1 == pts.len() && !perim_2d.is_empty() && dist2(perim_2d[0], pt) <= 1e-8 * delta_loc {
                        continue;
                    }
                    perim_2d.push(pt);
                }
                let seg_start = if start_idx > 0 && dist2(perim_2d[start_idx - 1], pts[0]) <= 1e-8 * delta_loc {
                    start_idx - 1
                } else {
                    start_idx
                };
                seg_spans.push((seg_start, pts.len() - 1, seg));
            }

            let n_ring = perim_2d.len();
            if n_ring < 3 {
                return Ok(());
            }

            let off = if taper_rad != 0.0 { (zhi - zlo) * taper_rad.tan() } else { 0.0 };
            let top_2d: Vec<V2> = if off == 0.0 {
                perim_2d.clone()
            } else {
                let signed_area2: f64 = (0..n_ring).map(|i| cross2(perim_2d[i], perim_2d[(i + 1) % n_ring])).sum();
                let orient_sgn = if signed_area2 >= 0.0 { 1.0 } else { -1.0 };
                let mut out = Vec::with_capacity(n_ring);
                for i in 0..n_ring {
                    let prev = perim_2d[(i + n_ring - 1) % n_ring];
                    let cur = perim_2d[i];
                    let next = perim_2d[(i + 1) % n_ring];
                    let e_prev = sub2(cur, prev);
                    let e_next = sub2(next, cur);
                    let lp = norm2(e_prev).max(1e-30);
                    let ln = norm2(e_next).max(1e-30);
                    let tp = [e_prev[0] / lp, e_prev[1] / lp];
                    let tn = [e_next[0] / ln, e_next[1] / ln];
                    let inp = [-orient_sgn * tp[1], orient_sgn * tp[0]];
                    let inn = [-orient_sgn * tn[1], orient_sgn * tn[0]];
                    let den = cross2(tn, tp);
                    if den.abs() <= 1e-5 {
                        let avg = add2(inp, inn);
                        let la = norm2(avg);
                        let in_dir = if la > 1e-12 { [avg[0] / la, avg[1] / la] } else { inn };
                        out.push(add2(cur, mul2(in_dir, off)));
                    } else {
                        let qp = add2(cur, mul2(inp, off));
                        let qn = add2(cur, mul2(inn, off));
                        out.push(add2(qn, mul2(tn, cross2(sub2(qp, qn), tp) / den)));
                    }
                }
                let top_area2: f64 = (0..n_ring).map(|i| cross2(out[i], out[(i + 1) % n_ring])).sum();
                let flipped = (0..n_ring).any(|i| {
                    dot2(sub2(out[(i + 1) % n_ring], out[i]), sub2(perim_2d[(i + 1) % n_ring], perim_2d[i])) <= 0.0
                });
                if top_area2 * orient_sgn <= 1e-9 * signed_area2.abs() || flipped {
                    return Err(GeomError(format!(
                        "Extrude '{}': the taper closes the profile before reaching the top; use a smaller angle or height",
                        p.name
                    )));
                }
                out
            };

            let bot_vids: Vec<u32> =
                perim_2d.iter().map(|&pt| weld.insert(p.pose.apply([pt[0], pt[1], zlo]))).collect();
            let top_vids: Vec<u32> = top_2d.iter().map(|&pt| weld.insert(p.pose.apply([pt[0], pt[1], zhi]))).collect();

            // Emit lateral faces with exact Surface3 carriers.
            for (seg_start, count, seg) in seg_spans {
                let surf: Arc<dyn Surface3> = match seg.geom {
                    DGeom::Line { p0, p1 } => {
                        if off == 0.0 {
                            let d = sub2(p1, p0);
                            let n2 = [d[1], -d[0]];
                            let n_w = unit3(p.pose.apply_dir([n2[0], n2[1], 0.0]));
                            let o_w = p.pose.apply([p0[0], p0[1], zlo]);
                            Arc::new(Plane3::new(o_w, n_w))
                        } else {
                            let i_end = (seg_start + count) % n_ring;
                            let w0 = p.pose.apply([perim_2d[seg_start][0], perim_2d[seg_start][1], zlo]);
                            let w1 = p.pose.apply([perim_2d[i_end][0], perim_2d[i_end][1], zlo]);
                            let wt0 = p.pose.apply([top_2d[seg_start][0], top_2d[seg_start][1], zhi]);
                            let mut n_w = unit3(cross3(sub3(w1, w0), sub3(wt0, w0)));
                            if flip_pose {
                                n_w = mul3(n_w, -1.0);
                            }
                            Arc::new(Plane3::new(w0, n_w))
                        }
                    }
                    DGeom::Arc { c, r, sweep, .. } => {
                        if off == 0.0 {
                            let cyl_pose = right_handed_axis_pose(&p.pose, p.pose.apply([c[0], c[1], 0.0]));
                            Arc::new(Cylinder3::circular(cyl_pose, r, zlo, zhi, sweep < 0.0))
                        } else {
                            let sgn = if sweep >= 0.0 { 1.0 } else { -1.0 };
                            let r1 = r - sgn * off;
                            if r1 < 0.0 {
                                return Err(GeomError(format!(
                                    "Extrude '{}': taper closes corner arc before reaching the top",
                                    p.name
                                )));
                            }
                            let cpose = right_handed_axis_pose(&p.pose, p.pose.apply([c[0], c[1], zlo]));
                            Arc::new(Cone3::new(cpose, r, r1, zhi - zlo, sweep < 0.0))
                        }
                    }
                    DGeom::Ell { c, a, b, phi } | DGeom::EllArc { c, a, b, phi, .. } => {
                        let cw = matches!(seg.geom, DGeom::EllArc { sweep, .. } if sweep < 0.0);
                        if off == 0.0 {
                            let (sp, cp) = phi.sin_cos();
                            let e0 = unit3(p.pose.apply_dir([cp, sp, 0.0]));
                            let e1 = unit3(p.pose.apply_dir([-sp, cp, 0.0]));
                            let e2 = cross3(e0, e1);
                            let z_sign = if dot3(e2, p.pose.apply_dir([0.0, 0.0, 1.0])) >= 0.0 { 1.0 } else { -1.0 };
                            let ell_pose = Pose3 {
                                origin: p.pose.apply([c[0], c[1], 0.0]),
                                axes: [e0, e1, e2],
                                scale: p.pose.scale,
                            };
                            Arc::new(Cylinder3::elliptic(
                                ell_pose,
                                a,
                                b,
                                (z_sign * zlo).min(z_sign * zhi),
                                (z_sign * zlo).max(z_sign * zhi),
                                cw,
                            ))
                        } else {
                            let e0 = unit3(p.pose.axes[0]);
                            let e2 = unit3(p.pose.axes[2]);
                            let e1 = cross3(e2, e0);
                            let flip_y = dot3(e1, p.pose.axes[1]) < 0.0;
                            let map_pt = |q: V2| if flip_y { [q[0], -q[1]] } else { q };
                            let wall = match seg.geom {
                                DGeom::EllArc { a0, sweep, .. } => ExtrudeWall2d::EllArc2 {
                                    c: map_pt(c),
                                    a,
                                    b,
                                    phi: if flip_y { -phi } else { phi },
                                    a0: if flip_y { -a0 } else { a0 },
                                    sweep: if flip_y { -sweep } else { sweep },
                                },
                                _ => ExtrudeWall2d::Ell2 { c: map_pt(c), a, b, phi: if flip_y { -phi } else { phi } },
                            };
                            let ext_pose = Pose3 { origin: p.pose.origin, axes: [e0, e1, e2], scale: p.pose.scale };
                            Arc::new(Extrude3::new(ext_pose, wall, zlo, zhi, taper_rad, flip_y))
                        }
                    }
                    DGeom::QuadBezier { p0, p1, p2 } => {
                        let e0 = unit3(p.pose.axes[0]);
                        let e2 = unit3(p.pose.axes[2]);
                        let e1 = cross3(e2, e0);
                        let flip_y = dot3(e1, p.pose.axes[1]) < 0.0;
                        let map_pt = |q: V2| if flip_y { [q[0], -q[1]] } else { q };
                        let wall = ExtrudeWall2d::Quad2 { p: [map_pt(p0), map_pt(p1), map_pt(p2)] };
                        let ext_pose = Pose3 { origin: p.pose.origin, axes: [e0, e1, e2], scale: p.pose.scale };
                        Arc::new(Extrude3::new(ext_pose, wall, zlo, zhi, taper_rad, flip_y))
                    }
                    DGeom::CubicBezier { p0, p1, p2, p3 } => {
                        let e0 = unit3(p.pose.axes[0]);
                        let e2 = unit3(p.pose.axes[2]);
                        let e1 = cross3(e2, e0);
                        let flip_y = dot3(e1, p.pose.axes[1]) < 0.0;
                        let map_pt = |q: V2| if flip_y { [q[0], -q[1]] } else { q };
                        let wall = ExtrudeWall2d::Cubic2 { p: [map_pt(p0), map_pt(p1), map_pt(p2), map_pt(p3)] };
                        let ext_pose = Pose3 { origin: p.pose.origin, axes: [e0, e1, e2], scale: p.pose.scale };
                        Arc::new(Extrude3::new(ext_pose, wall, zlo, zhi, taper_rad, flip_y))
                    }
                };
                let sid = register_surface(surf, solid_idx, surfaces, surf_solid, surf_bbox);
                let role_str = role_override.map_or_else(|| seg.role.clone(), str::to_string);
                let prov = Prov { feature: p.feature, instance: p.name.clone(), role: role_str };
                for k in 0..count {
                    let i0 = (seg_start + k) % n_ring;
                    let i1 = (i0 + 1) % n_ring;
                    let (b0, b1, t0, t1) = (bot_vids[i0], bot_vids[i1], top_vids[i0], top_vids[i1]);
                    emit_tri([b0, b1, t1], flip_pose, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
                    emit_tri([b0, t1, t0], flip_pose, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
                }
            }

            // Bottom & Top caps triangulated via exact orient2d ear clipping.
            let bot_cap_tris = ear_clip_2d_exact(&perim_2d);
            let top_cap_tris = if off == 0.0 { bot_cap_tris.clone() } else { ear_clip_2d_exact(&top_2d) };
            let names = ["x", "y", "z"];
            let (bot_role, top_role) = if let Some(ro) = role_override {
                (ro.to_string(), ro.to_string())
            } else if *style == Style::Box {
                (format!("{}min", names[*axis]), format!("{}max", names[*axis]))
            } else {
                (crate::scene::cap_role(*axis, false), crate::scene::cap_role(*axis, true))
            };
            let n_bot = unit3(p.pose.apply_dir([0.0, 0.0, -1.0]));
            let n_top = unit3(p.pose.apply_dir([0.0, 0.0, 1.0]));
            let sid_bot = register_surface(
                Arc::new(Plane3::new(p.pose.apply([0.0, 0.0, zlo]), n_bot)),
                solid_idx,
                surfaces,
                surf_solid,
                surf_bbox,
            );
            let sid_top = register_surface(
                Arc::new(Plane3::new(p.pose.apply([0.0, 0.0, zhi]), n_top)),
                solid_idx,
                surfaces,
                surf_solid,
                surf_bbox,
            );
            let prov_bot = Prov { feature: p.feature, instance: p.name.clone(), role: bot_role };
            let prov_top = Prov { feature: p.feature, instance: p.name.clone(), role: top_role };
            for [i0, i1, i2] in bot_cap_tris {
                emit_tri(
                    [bot_vids[i0], bot_vids[i2], bot_vids[i1]],
                    flip_pose,
                    solid_idx,
                    sid_bot,
                    None,
                    &prov_bot,
                    (weld, surf_bbox, init_tris),
                );
            }
            for [i0, i1, i2] in top_cap_tris {
                emit_tri(
                    [top_vids[i0], top_vids[i1], top_vids[i2]],
                    flip_pose,
                    solid_idx,
                    sid_top,
                    None,
                    &prov_top,
                    (weld, surf_bbox, init_tris),
                );
            }
        }
        SolidGeom::Body(body) => {
            decompose_body(p, *body, solid_idx, delta, surfaces, surf_solid, surf_bbox, weld, init_tris);
        }
        SolidGeom::Revolved(rev) => {
            decompose_revolved(p, rev, solid_idx, delta, surfaces, surf_solid, surf_bbox, weld, init_tris);
        }
        SolidGeom::RevolvedSolid(rev) => {
            decompose_revolved_solid(
                p,
                rev,
                solid_idx,
                role_override,
                delta,
                surfaces,
                surf_solid,
                surf_bbox,
                weld,
                init_tris,
            );
        }
        SolidGeom::Poly(poly) => {
            decompose_poly(p, poly, solid_idx, flip_pose, surfaces, surf_solid, surf_bbox, weld, init_tris);
        }
        SolidGeom::Swept(sweep) => {
            let ds = sweep.discretize(&p.pose, delta)?;
            emit_discretized_solid(p, ds, solid_idx, surfaces, surf_solid, surf_bbox, weld, init_tris);
        }
        SolidGeom::Lofted(loft) => {
            let ds = loft.discretize(&p.pose, delta)?;
            emit_discretized_solid(p, ds, solid_idx, surfaces, surf_solid, surf_bbox, weld, init_tris);
        }
        SolidGeom::Brep(brep) => {
            let ds = brep.discretize(&p.pose, delta)?;
            emit_discretized_solid(p, ds, solid_idx, surfaces, surf_solid, surf_bbox, weld, init_tris);
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn emit_discretized_solid(
    p: &Prim3,
    ds: crate::sweep_loft::DiscretizedSolid,
    solid_idx: usize,
    surfaces: &mut Vec<Arc<dyn Surface3>>,
    surf_solid: &mut Vec<usize>,
    surf_bbox: &mut Vec<Bbox3>,
    weld: &mut VertexWelder,
    init_tris: &mut Vec<InitTri>,
) {
    let vids: Vec<u32> = ds.verts.iter().map(|&q| weld.insert(q)).collect();
    for patch in ds.patches {
        let sid = register_surface(patch.surface, solid_idx, surfaces, surf_solid, surf_bbox);
        let prov = Prov { feature: p.feature, instance: p.name.clone(), role: patch.role };
        for [i0, i1, i2] in patch.tris {
            emit_tri(
                [vids[i0 as usize], vids[i1 as usize], vids[i2 as usize]],
                false,
                solid_idx,
                sid,
                None,
                &prov,
                (weld, surf_bbox, init_tris),
            );
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn decompose_body(
    p: &Prim3,
    body: Body,
    solid_idx: usize,
    delta: f64,
    surfaces: &mut Vec<Arc<dyn Surface3>>,
    surf_solid: &mut Vec<usize>,
    surf_bbox: &mut Vec<Bbox3>,
    weld: &mut VertexWelder,
    init_tris: &mut Vec<InitTri>,
) {
    match body {
        Body::Sphere { c, r } => {
            let cw = p.pose.apply(c);
            let rw = p.pose.scale * r;
            let sid =
                register_surface(Arc::new(Sphere3::new(cw, rw, false)), solid_idx, surfaces, surf_solid, surf_bbox);
            let prov = Prov { feature: p.feature, instance: p.name.clone(), role: "surface".into() };
            // Choose icosphere subdivision level so edge chord sagitta <= delta (clamped 2..=4 for speed).
            let mut level = 2usize;
            while level < 4 {
                let edge_ang = 1.1071487177940904 / (1u32 << level) as f64;
                let sag = rw * (1.0 - (0.5 * edge_ang).cos());
                if sag <= delta {
                    break;
                }
                level += 1;
            }
            let (ico_pts, ico_tris) = build_icosphere(cw, rw, level);
            let vids: Vec<u32> = ico_pts.into_iter().map(|q| weld.insert(q)).collect();
            for [a, b, c_i] in ico_tris {
                emit_tri(
                    [vids[a], vids[b], vids[c_i]],
                    false,
                    solid_idx,
                    sid,
                    None,
                    &prov,
                    (weld, surf_bbox, init_tris),
                );
            }
        }
        Body::Cone { c, r0, r1, h } => {
            let cpose = right_handed_axis_pose(&p.pose, p.pose.apply(c));
            let sid_side = register_surface(
                Arc::new(Cone3::new(cpose, r0, r1, h, false)),
                solid_idx,
                surfaces,
                surf_solid,
                surf_bbox,
            );
            let r_max = p.pose.scale * r0.max(r1);
            let n = angular_steps_for_chord(r_max, TAU, delta, 24, 192);
            let prov_side = Prov { feature: p.feature, instance: p.name.clone(), role: "side".into() };

            let bot_ring: Vec<u32> = if r0 > 0.0 {
                (0..n)
                    .map(|k| {
                        let a = TAU * (k as f64) / (n as f64);
                        weld.insert(cpose.apply([r0 * a.cos(), r0 * a.sin(), 0.0]))
                    })
                    .collect()
            } else {
                vec![weld.insert(cpose.apply([0.0, 0.0, 0.0]))]
            };
            let top_ring: Vec<u32> = if r1 > 0.0 {
                (0..n)
                    .map(|k| {
                        let a = TAU * (k as f64) / (n as f64);
                        weld.insert(cpose.apply([r1 * a.cos(), r1 * a.sin(), h]))
                    })
                    .collect()
            } else {
                vec![weld.insert(cpose.apply([0.0, 0.0, h]))]
            };

            for k in 0..n {
                let kn = (k + 1) % n;
                if r0 > 0.0 && r1 > 0.0 {
                    emit_tri(
                        [bot_ring[k], bot_ring[kn], top_ring[kn]],
                        false,
                        solid_idx,
                        sid_side,
                        None,
                        &prov_side,
                        (weld, surf_bbox, init_tris),
                    );
                    emit_tri(
                        [bot_ring[k], top_ring[kn], top_ring[k]],
                        false,
                        solid_idx,
                        sid_side,
                        None,
                        &prov_side,
                        (weld, surf_bbox, init_tris),
                    );
                } else if r0 > 0.0 {
                    emit_tri(
                        [bot_ring[k], bot_ring[kn], top_ring[0]],
                        false,
                        solid_idx,
                        sid_side,
                        None,
                        &prov_side,
                        (weld, surf_bbox, init_tris),
                    );
                } else if r1 > 0.0 {
                    emit_tri(
                        [bot_ring[0], top_ring[kn], top_ring[k]],
                        false,
                        solid_idx,
                        sid_side,
                        None,
                        &prov_side,
                        (weld, surf_bbox, init_tris),
                    );
                }
            }

            if r0 > 0.0 {
                let sid_bot = register_surface(
                    Arc::new(Plane3::new(cpose.apply([0.0, 0.0, 0.0]), mul3(cpose.axes[2], -1.0))),
                    solid_idx,
                    surfaces,
                    surf_solid,
                    surf_bbox,
                );
                let prov_bot = Prov { feature: p.feature, instance: p.name.clone(), role: "bottom".into() };
                let vc = weld.insert(cpose.apply([0.0, 0.0, 0.0]));
                for k in 0..n {
                    let kn = (k + 1) % n;
                    emit_tri(
                        [vc, bot_ring[kn], bot_ring[k]],
                        false,
                        solid_idx,
                        sid_bot,
                        None,
                        &prov_bot,
                        (weld, surf_bbox, init_tris),
                    );
                }
            }
            if r1 > 0.0 {
                let sid_top = register_surface(
                    Arc::new(Plane3::new(cpose.apply([0.0, 0.0, h]), cpose.axes[2])),
                    solid_idx,
                    surfaces,
                    surf_solid,
                    surf_bbox,
                );
                let prov_top = Prov { feature: p.feature, instance: p.name.clone(), role: "top".into() };
                let vc = weld.insert(cpose.apply([0.0, 0.0, h]));
                for k in 0..n {
                    let kn = (k + 1) % n;
                    emit_tri(
                        [vc, top_ring[k], top_ring[kn]],
                        false,
                        solid_idx,
                        sid_top,
                        None,
                        &prov_top,
                        (weld, surf_bbox, init_tris),
                    );
                }
            }
        }
        Body::Torus { c, big, small } => {
            let tpose = right_handed_axis_pose(&p.pose, p.pose.apply(c));
            let sid = register_surface(
                Arc::new(Torus3::new(tpose, big, small, false)),
                solid_idx,
                surfaces,
                surf_solid,
                surf_bbox,
            );
            let prov = Prov { feature: p.feature, instance: p.name.clone(), role: "surface".into() };
            let nu = angular_steps_for_chord(p.pose.scale * (big + small), TAU, delta, 24, 96);
            let nv = angular_steps_for_chord(p.pose.scale * small, TAU, delta, 16, 64);
            let mut grid = vec![vec![0u32; nv]; nu];
            for (iu, row) in grid.iter_mut().enumerate() {
                let u = TAU * (iu as f64) / (nu as f64);
                let (su, cu) = u.sin_cos();
                for (iv, slot) in row.iter_mut().enumerate() {
                    let v = TAU * (iv as f64) / (nv as f64);
                    let (sv, cv) = v.sin_cos();
                    let rho = big + small * cv;
                    *slot = weld.insert(tpose.apply([rho * cu, rho * su, small * sv]));
                }
            }
            for iu in 0..nu {
                let iun = (iu + 1) % nu;
                for iv in 0..nv {
                    let ivn = (iv + 1) % nv;
                    let (v00, v10, v11, v01) = (grid[iu][iv], grid[iun][iv], grid[iun][ivn], grid[iu][ivn]);
                    emit_tri([v00, v10, v11], false, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
                    emit_tri([v00, v11, v01], false, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
                }
            }
        }
        Body::CylSide { c, r, h, inward } => {
            let cpose = right_handed_axis_pose(&p.pose, p.pose.apply(c));
            let sid = register_surface(
                Arc::new(Cylinder3::circular(cpose, r, 0.0, h, inward)),
                solid_idx,
                surfaces,
                surf_solid,
                surf_bbox,
            );
            let prov = Prov { feature: p.feature, instance: p.name.clone(), role: "side".into() };
            let n = angular_steps_for_chord(p.pose.scale * r, TAU, delta, 24, 192);
            let bot: Vec<u32> = (0..n)
                .map(|k| {
                    let a = TAU * (k as f64) / (n as f64);
                    weld.insert(cpose.apply([r * a.cos(), r * a.sin(), 0.0]))
                })
                .collect();
            let top: Vec<u32> = (0..n)
                .map(|k| {
                    let a = TAU * (k as f64) / (n as f64);
                    weld.insert(cpose.apply([r * a.cos(), r * a.sin(), h]))
                })
                .collect();
            for k in 0..n {
                let kn = (k + 1) % n;
                emit_tri([bot[k], bot[kn], top[kn]], inward, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
                emit_tri([bot[k], top[kn], top[k]], inward, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
            }
        }
        Body::ConeSide { c, r0, r1, h, flip } => {
            let cpose = right_handed_axis_pose(&p.pose, p.pose.apply(c));
            let sid = register_surface(
                Arc::new(Cone3::new(cpose, r0, r1, h, flip)),
                solid_idx,
                surfaces,
                surf_solid,
                surf_bbox,
            );
            let prov = Prov { feature: p.feature, instance: p.name.clone(), role: "side".into() };
            let n = angular_steps_for_chord(p.pose.scale * r0.max(r1), TAU, delta, 24, 192);
            let bot: Vec<u32> = (0..n)
                .map(|k| {
                    let a = TAU * (k as f64) / (n as f64);
                    weld.insert(cpose.apply([r0 * a.cos(), r0 * a.sin(), 0.0]))
                })
                .collect();
            let top: Vec<u32> = (0..n)
                .map(|k| {
                    let a = TAU * (k as f64) / (n as f64);
                    weld.insert(cpose.apply([r1 * a.cos(), r1 * a.sin(), h]))
                })
                .collect();
            for k in 0..n {
                let kn = (k + 1) % n;
                emit_tri([bot[k], bot[kn], top[kn]], flip, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
                emit_tri([bot[k], top[kn], top[k]], flip, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
            }
        }
        Body::Disk { c, r, up } => {
            let cpose = right_handed_axis_pose(&p.pose, p.pose.apply(c));
            let n_w = mul3(cpose.axes[2], if up { 1.0 } else { -1.0 });
            let sid =
                register_surface(Arc::new(Plane3::new(cpose.origin, n_w)), solid_idx, surfaces, surf_solid, surf_bbox);
            let prov =
                Prov { feature: p.feature, instance: p.name.clone(), role: if up { "top" } else { "bottom" }.into() };
            let n = angular_steps_for_chord(p.pose.scale * r, TAU, delta, 24, 192);
            let vc = weld.insert(cpose.origin);
            let ring: Vec<u32> = (0..n)
                .map(|k| {
                    let a = TAU * (k as f64) / (n as f64);
                    weld.insert(cpose.apply([r * a.cos(), r * a.sin(), 0.0]))
                })
                .collect();
            for k in 0..n {
                let kn = (k + 1) % n;
                emit_tri([vc, ring[k], ring[kn]], !up, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
            }
        }
        Body::Annulus { c, r_in, r_out, up } => {
            let cpose = right_handed_axis_pose(&p.pose, p.pose.apply(c));
            let n_w = mul3(cpose.axes[2], if up { 1.0 } else { -1.0 });
            let sid =
                register_surface(Arc::new(Plane3::new(cpose.origin, n_w)), solid_idx, surfaces, surf_solid, surf_bbox);
            let prov = Prov { feature: p.feature, instance: p.name.clone(), role: "annulus".into() };
            let n = angular_steps_for_chord(p.pose.scale * r_out, TAU, delta, 24, 192);
            let rin: Vec<u32> = (0..n)
                .map(|k| {
                    let a = TAU * (k as f64) / (n as f64);
                    weld.insert(cpose.apply([r_in * a.cos(), r_in * a.sin(), 0.0]))
                })
                .collect();
            let rout: Vec<u32> = (0..n)
                .map(|k| {
                    let a = TAU * (k as f64) / (n as f64);
                    weld.insert(cpose.apply([r_out * a.cos(), r_out * a.sin(), 0.0]))
                })
                .collect();
            for k in 0..n {
                let kn = (k + 1) % n;
                emit_tri([rin[k], rout[k], rout[kn]], !up, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
                emit_tri([rin[k], rout[kn], rin[kn]], !up, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn decompose_revolved(
    p: &Prim3,
    rev: &Revolved,
    solid_idx: usize,
    delta: f64,
    surfaces: &mut Vec<Arc<dyn Surface3>>,
    surf_solid: &mut Vec<usize>,
    surf_bbox: &mut Vec<Bbox3>,
    weld: &mut VertexWelder,
    init_tris: &mut Vec<InitTri>,
) {
    let n_pts = rev.pts.len();
    if n_pts < 3 {
        return;
    }
    let rpose = right_handed_axis_pose(&p.pose, p.pose.apply(rev.c));
    let r_max = rev.pts.iter().map(|q| q[0]).fold(0.0_f64, f64::max);
    let r_scale = r_max.max(rev.pts.iter().map(|q| q[1].abs()).fold(0.0_f64, f64::max)).max(1e-30);
    let n_phi = angular_steps_for_chord(p.pose.scale * r_max, TAU, delta, 24, 160);

    // Pre-allocate shared rings for every profile vertex so adjacent revolved segments are 100% conforming.
    let mut rings: Vec<Vec<u32>> = Vec::with_capacity(n_pts);
    for &pt in &rev.pts {
        if pt[0] <= 1e-15 * r_scale {
            rings.push(vec![weld.insert(rpose.apply([0.0, 0.0, pt[1]]))]);
        } else {
            let r: Vec<u32> = (0..n_phi)
                .map(|k| {
                    let phi = TAU * (k as f64) / (n_phi as f64);
                    weld.insert(rpose.apply([pt[0] * phi.cos(), pt[0] * phi.sin(), pt[1]]))
                })
                .collect();
            rings.push(r);
        }
    }

    for i in 0..n_pts {
        let j = (i + 1) % n_pts;
        let (a, b) = (rev.pts[i], rev.pts[j]);
        if a[0] <= 1e-15 * r_scale && b[0] <= 1e-15 * r_scale {
            continue;
        }
        let seg_len = dist2(a, b);
        if seg_len <= 1e-15 * r_scale {
            continue;
        }
        let dr = b[0] - a[0];
        let dz = b[1] - a[1];
        let role = rev.roles.get(i).map_or_else(|| format!("swept:e{i}"), |r| format!("swept:{r}"));
        let prov = Prov { feature: p.feature, instance: p.name.clone(), role };

        let surf: Arc<dyn Surface3> = if dz.abs() <= 1e-13 * seg_len {
            let n_w = mul3(rpose.axes[2], if dr < 0.0 { 1.0 } else { -1.0 });
            Arc::new(Plane3::new(rpose.apply([0.0, 0.0, a[1]]), n_w))
        } else if dr.abs() <= 1e-13 * seg_len {
            Arc::new(Cylinder3::circular(rpose, a[0], a[1].min(b[1]), a[1].max(b[1]), dz < 0.0))
        } else {
            let (lo, hi) = if a[1] < b[1] { (a, b) } else { (b, a) };
            let cpose = Pose3 { origin: rpose.apply([0.0, 0.0, lo[1]]), ..rpose };
            Arc::new(Cone3::new(cpose, lo[0], hi[0], hi[1] - lo[1], dz < 0.0))
        };
        let sid = register_surface(surf, solid_idx, surfaces, surf_solid, surf_bbox);

        let ra = &rings[i];
        let rb = &rings[j];
        for k in 0..n_phi {
            let kn = (k + 1) % n_phi;
            match (ra.len() > 1, rb.len() > 1) {
                (true, true) => {
                    emit_tri([ra[k], ra[kn], rb[kn]], false, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
                    emit_tri([ra[k], rb[kn], rb[k]], false, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
                }
                (false, true) => {
                    emit_tri([ra[0], rb[kn], rb[k]], false, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
                }
                (true, false) => {
                    emit_tri([ra[k], ra[kn], rb[0]], false, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
                }
                (false, false) => {}
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn decompose_revolved_solid(
    p: &Prim3,
    rev: &RevolvedSolid,
    solid_idx: usize,
    role_override: Option<&str>,
    delta: f64,
    surfaces: &mut Vec<Arc<dyn Surface3>>,
    surf_solid: &mut Vec<usize>,
    surf_bbox: &mut Vec<Bbox3>,
    weld: &mut VertexWelder,
    init_tris: &mut Vec<InitTri>,
) {
    if rev.segs.is_empty() {
        return;
    }
    let flip_pose = pose_is_mirrored(&p.pose);
    let e0 = unit3(p.pose.axes[0]);
    let e1 = unit3(p.pose.axes[1]);
    let e2_rh = cross3(e0, e1);
    let rh_pose = Pose3 { origin: p.pose.origin, axes: [e0, e1, e2_rh], scale: p.pose.scale };
    let z_sgn = if flip_pose { -1.0 } else { 1.0 };
    let mz = |z: f64| z_sgn * z;

    let mb = crate::prim::dsegs_bbox(&rev.segs);
    let r_max = mb.hi[0].max(0.0);
    let diag_loc = mb.diagonal().max(1e-30);
    let axis_tol = 1e-12 * diag_loc;
    let delta_loc = (delta / p.pose.scale.max(1e-30)).max(1e-30);

    let mut mer_pts: Vec<V2> = Vec::new();
    let mut seg_spans: Vec<(usize, usize, &DSeg)> = Vec::new();
    let n_segs = rev.segs.len();
    for (si, seg) in rev.segs.iter().enumerate() {
        let pts = discretize_dgeom_2d(&seg.geom, delta_loc);
        if pts.len() < 2 {
            continue;
        }
        let seg_start = if !mer_pts.is_empty() && dist2(*mer_pts.last().unwrap(), pts[0]) <= 1e-8 * delta_loc {
            mer_pts.len() - 1
        } else {
            mer_pts.push(pts[0]);
            mer_pts.len() - 1
        };
        let mut count = 0usize;
        for k in 1..pts.len() {
            let pt = pts[k];
            if si + 1 == n_segs
                && k + 1 == pts.len()
                && !mer_pts.is_empty()
                && dist2(mer_pts[0], pt) <= 1e-8 * delta_loc
            {
                count += 1;
            } else {
                mer_pts.push(pt);
                count += 1;
            }
        }
        if count > 0 {
            seg_spans.push((seg_start, count, seg));
        }
    }

    let n_mer = mer_pts.len();
    if n_mer < 3 {
        return;
    }
    for pt in &mut mer_pts {
        if pt[0] <= axis_tol {
            pt[0] = 0.0;
        }
    }

    let is_full = rev.is_full();
    let (a_lo, a_hi) = rev.angle_range();
    let span_phi = if is_full { TAU } else { a_hi - a_lo };
    if span_phi <= 0.0 {
        return;
    }
    let n_phi = angular_steps_for_chord(p.pose.scale * r_max, span_phi, delta, if is_full { 24 } else { 8 }, 160);
    let n_az = if is_full { n_phi } else { n_phi + 1 };
    let phis: Vec<f64> = (0..n_az)
        .map(|k| {
            if is_full {
                a_lo + TAU * (k as f64) / (n_phi as f64)
            } else {
                a_lo + span_phi * (k as f64) / (n_phi as f64)
            }
        })
        .collect();

    let mut rings: Vec<Vec<u32>> = Vec::with_capacity(n_mer);
    for &pt in &mer_pts {
        if pt[0] == 0.0 {
            rings.push(vec![weld.insert(p.pose.apply([0.0, 0.0, pt[1]]))]);
        } else {
            let r: Vec<u32> = phis
                .iter()
                .map(|&phi| weld.insert(p.pose.apply([pt[0] * phi.cos(), pt[0] * phi.sin(), pt[1]])))
                .collect();
            rings.push(r);
        }
    }
    let ring_vid = |ring: &[u32], k: usize| if ring.len() == 1 { ring[0] } else { ring[k] };

    for (seg_start, count, seg) in seg_spans {
        let on_axis = (0..count).all(|k| {
            let i0 = (seg_start + k) % n_mer;
            let i1 = (i0 + 1) % n_mer;
            mer_pts[i0][0] == 0.0 && mer_pts[i1][0] == 0.0
        });
        if on_axis {
            continue;
        }
        let surf: Arc<dyn Surface3> = match seg.geom {
            DGeom::Line { p0, p1 } => {
                let len = dist2(p0, p1).max(1e-30);
                let dr = p1[0] - p0[0];
                let dz = p1[1] - p0[1];
                if dz.abs() <= 1e-13 * len {
                    let n_w = unit3(p.pose.apply_dir([0.0, 0.0, if dr < 0.0 { 1.0 } else { -1.0 }]));
                    Arc::new(Plane3::new(p.pose.apply([0.0, 0.0, p0[1]]), n_w))
                } else if dr.abs() <= 1e-13 * len {
                    let za = mz(p0[1]);
                    let zb = mz(p1[1]);
                    Arc::new(Cylinder3::circular(rh_pose, p0[0].max(0.0), za.min(zb), za.max(zb), dz < 0.0))
                } else {
                    let za = mz(p0[1]);
                    let zb = mz(p1[1]);
                    let ((zlo, r0), (zhi, r1)) = if za < zb {
                        ((za, p0[0].max(0.0)), (zb, p1[0].max(0.0)))
                    } else {
                        ((zb, p1[0].max(0.0)), (za, p0[0].max(0.0)))
                    };
                    let cpose = Pose3 { origin: rh_pose.apply([0.0, 0.0, zlo]), ..rh_pose };
                    Arc::new(Cone3::new(cpose, r0, r1, zhi - zlo, dz < 0.0))
                }
            }
            DGeom::Arc { c, r, a0, sweep } => {
                if c[0].abs() <= 1e-11 * diag_loc {
                    let cw = p.pose.apply([0.0, 0.0, c[1]]);
                    Arc::new(Sphere3::new(cw, p.pose.scale * r, sweep < 0.0))
                } else if c[0] > 1e-11 * diag_loc {
                    let tpose = Pose3 { origin: p.pose.apply([0.0, 0.0, c[1]]), ..rh_pose };
                    Arc::new(Torus3::new(tpose, c[0], r, sweep < 0.0))
                } else {
                    let wall = ExtrudeWall2d::Arc2 {
                        c: [c[0], mz(c[1])],
                        r,
                        a0: if flip_pose { -a0 } else { a0 },
                        sweep: if flip_pose { -sweep } else { sweep },
                    };
                    Arc::new(RevolvedCurve3::new(rh_pose, wall, [0.0, 1.0], (sweep < 0.0) ^ flip_pose))
                }
            }
            DGeom::Ell { c, a, b, phi } => {
                let wall = ExtrudeWall2d::Ell2 { c: [c[0], mz(c[1])], a, b, phi: if flip_pose { -phi } else { phi } };
                Arc::new(RevolvedCurve3::new(rh_pose, wall, [0.0, TAU], false))
            }
            DGeom::EllArc { c, a, b, phi, a0, sweep } => {
                let wall = ExtrudeWall2d::EllArc2 {
                    c: [c[0], mz(c[1])],
                    a,
                    b,
                    phi: if flip_pose { -phi } else { phi },
                    a0: if flip_pose { -a0 } else { a0 },
                    sweep: if flip_pose { -sweep } else { sweep },
                };
                Arc::new(RevolvedCurve3::new(rh_pose, wall, [0.0, 1.0], flip_pose))
            }
            DGeom::QuadBezier { p0, p1, p2 } => {
                let wall = ExtrudeWall2d::Quad2 { p: [[p0[0], mz(p0[1])], [p1[0], mz(p1[1])], [p2[0], mz(p2[1])]] };
                Arc::new(RevolvedCurve3::new(rh_pose, wall, [0.0, 1.0], flip_pose))
            }
            DGeom::CubicBezier { p0, p1, p2, p3 } => {
                let wall = ExtrudeWall2d::Cubic2 {
                    p: [[p0[0], mz(p0[1])], [p1[0], mz(p1[1])], [p2[0], mz(p2[1])], [p3[0], mz(p3[1])]],
                };
                Arc::new(RevolvedCurve3::new(rh_pose, wall, [0.0, 1.0], flip_pose))
            }
        };
        let sid = register_surface(surf, solid_idx, surfaces, surf_solid, surf_bbox);
        let role = role_override.map_or_else(|| format!("swept:{}", seg.role), str::to_string);
        let prov = Prov { feature: p.feature, instance: p.name.clone(), role };
        for s_off in 0..count {
            let i0 = (seg_start + s_off) % n_mer;
            let i1 = (i0 + 1) % n_mer;
            let ra = &rings[i0];
            let rb = &rings[i1];
            if ra.len() == 1 && rb.len() == 1 {
                continue;
            }
            for k in 0..n_phi {
                let kn = if is_full { (k + 1) % n_phi } else { k + 1 };
                match (ra.len() > 1, rb.len() > 1) {
                    (true, true) => {
                        emit_tri(
                            [ra[k], ra[kn], rb[kn]],
                            flip_pose,
                            solid_idx,
                            sid,
                            None,
                            &prov,
                            (weld, surf_bbox, init_tris),
                        );
                        emit_tri(
                            [ra[k], rb[kn], rb[k]],
                            flip_pose,
                            solid_idx,
                            sid,
                            None,
                            &prov,
                            (weld, surf_bbox, init_tris),
                        );
                    }
                    (false, true) => {
                        emit_tri(
                            [ra[0], rb[kn], rb[k]],
                            flip_pose,
                            solid_idx,
                            sid,
                            None,
                            &prov,
                            (weld, surf_bbox, init_tris),
                        );
                    }
                    (true, false) => {
                        emit_tri(
                            [ra[k], ra[kn], rb[0]],
                            flip_pose,
                            solid_idx,
                            sid,
                            None,
                            &prov,
                            (weld, surf_bbox, init_tris),
                        );
                    }
                    (false, false) => {}
                }
            }
        }
    }

    if !is_full {
        let cap_tris = ear_clip_2d_exact(&mer_pts);
        let mc = mb.center();
        let last_k = n_az - 1;
        let n_start = unit3(p.pose.apply_dir([a_lo.sin(), -a_lo.cos(), 0.0]));
        let o_start = p.pose.apply([mc[0] * a_lo.cos(), mc[0] * a_lo.sin(), mc[1]]);
        let sid_start =
            register_surface(Arc::new(Plane3::new(o_start, n_start)), solid_idx, surfaces, surf_solid, surf_bbox);
        let prov_start = Prov {
            feature: p.feature,
            instance: p.name.clone(),
            role: role_override.map_or_else(|| "start".to_string(), str::to_string),
        };
        let n_end = unit3(p.pose.apply_dir([-a_hi.sin(), a_hi.cos(), 0.0]));
        let o_end = p.pose.apply([mc[0] * a_hi.cos(), mc[0] * a_hi.sin(), mc[1]]);
        let sid_end = register_surface(Arc::new(Plane3::new(o_end, n_end)), solid_idx, surfaces, surf_solid, surf_bbox);
        let prov_end = Prov {
            feature: p.feature,
            instance: p.name.clone(),
            role: role_override.map_or_else(|| "end".to_string(), str::to_string),
        };
        for [i0, i1, i2] in cap_tris {
            emit_tri(
                [ring_vid(&rings[i0], 0), ring_vid(&rings[i1], 0), ring_vid(&rings[i2], 0)],
                flip_pose,
                solid_idx,
                sid_start,
                None,
                &prov_start,
                (weld, surf_bbox, init_tris),
            );
            emit_tri(
                [ring_vid(&rings[i0], last_k), ring_vid(&rings[i2], last_k), ring_vid(&rings[i1], last_k)],
                flip_pose,
                solid_idx,
                sid_end,
                None,
                &prov_end,
                (weld, surf_bbox, init_tris),
            );
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn decompose_poly(
    p: &Prim3,
    poly: &Poly3,
    solid_idx: usize,
    flip_pose: bool,
    surfaces: &mut Vec<Arc<dyn Surface3>>,
    surf_solid: &mut Vec<usize>,
    surf_bbox: &mut Vec<Bbox3>,
    weld: &mut VertexWelder,
    init_tris: &mut Vec<InitTri>,
) {
    for face in &poly.faces {
        if face.ring.len() < 3 {
            continue;
        }
        let ring_w: Vec<V3> = face.ring.iter().map(|&q| p.pose.apply(q)).collect();
        let n_w = unit3(p.pose.apply_dir(face.n));
        let plane = Plane3::new(ring_w[0], n_w);
        let sid = register_surface(Arc::new(plane), solid_idx, surfaces, surf_solid, surf_bbox);
        let prov = Prov { feature: p.feature, instance: p.name.clone(), role: face.role.clone() };

        let poly2: Vec<V2> = ring_w
            .iter()
            .map(|&q| {
                let d = sub3(q, plane.origin);
                [dot3(d, plane.u), dot3(d, plane.v)]
            })
            .collect();
        let vids: Vec<u32> = ring_w.iter().map(|&q| weld.insert(q)).collect();
        // Ear-clipping returns CCW in `(u, v)` matching `+plane.n == n_w`.
        for [i0, i1, i2] in ear_clip_2d_exact(&poly2) {
            emit_tri([vids[i0], vids[i1], vids[i2]], false, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
        }
        let _ = flip_pose;
    }
}

#[allow(clippy::too_many_arguments)]
fn decompose_sheet_leaf(
    sh: &SheetSpec,
    sheet_idx: usize,
    leaf: &Prim3,
    solid_idx: usize,
    delta: f64,
    surfaces: &mut Vec<Arc<dyn Surface3>>,
    surf_solid: &mut Vec<usize>,
    surf_bbox: &mut Vec<Bbox3>,
    weld: &mut VertexWelder,
    init_tris: &mut Vec<InitTri>,
) -> GeomResult<()> {
    let flip_pose = pose_is_mirrored(&sh.pose);
    let n_w = unit3(sh.pose.apply_dir([0.0, 0.0, 1.0]));
    let plane = Plane3::new(sh.pose.apply([0.0, 0.0, sh.z_local]), n_w);
    let sid = register_surface(Arc::new(plane), solid_idx, surfaces, surf_solid, surf_bbox);
    let prov = Prov { feature: sh.feature, instance: sh.name.clone(), role: "sheet".into() };

    if let SolidGeom::Prism { shape, xf, axis, style, .. } = &leaf.solid {
        let segs = shape_world_segs_2d(shape, xf, *style, *axis);
        let delta_loc = (delta / leaf.pose.scale.max(1e-30)).max(1e-30);
        let mut ring_2d: Vec<V2> = Vec::new();
        for seg in &segs {
            let pts = discretize_dgeom_2d(&seg.geom, delta_loc);
            for (k, &pt) in pts.iter().enumerate() {
                if k == 0 && !ring_2d.is_empty() && dist2(*ring_2d.last().unwrap(), pt) <= 1e-8 * delta_loc {
                    continue;
                }
                if k + 1 == pts.len() && !ring_2d.is_empty() && dist2(ring_2d[0], pt) <= 1e-8 * delta_loc {
                    continue;
                }
                ring_2d.push(pt);
            }
        }
        if ring_2d.len() >= 3 {
            let vids: Vec<u32> = ring_2d
                .iter()
                .map(|&pt| {
                    // Lift through leaf.pose at z_local, projected onto sheet plane for exact coplanarity.
                    let w = leaf.pose.apply([pt[0], pt[1], sh.z_local]);
                    let proj = plane.project(w).p;
                    weld.insert(proj)
                })
                .collect();
            let poly2: Vec<V2> = vids
                .iter()
                .map(|&vi| {
                    let d = sub3(weld.verts[vi as usize], plane.origin);
                    [dot3(d, plane.u), dot3(d, plane.v)]
                })
                .collect();
            for [i0, i1, i2] in ear_clip_2d_exact(&poly2) {
                emit_tri(
                    [vids[i0], vids[i1], vids[i2]],
                    false,
                    solid_idx,
                    sid,
                    Some(sheet_idx),
                    &prov,
                    (weld, surf_bbox, init_tris),
                );
            }
        }
    }
    let _ = flip_pose;
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn decompose_imprint_lamina(
    imp: &ImprintSpec3,
    imp_idx: usize,
    leaf: &Prim3,
    solid_idx: usize,
    delta: f64,
    surfaces: &mut Vec<Arc<dyn Surface3>>,
    surf_solid: &mut Vec<usize>,
    surf_bbox: &mut Vec<Bbox3>,
    weld: &mut VertexWelder,
    init_tris: &mut Vec<InitTri>,
) -> GeomResult<()> {
    let SolidGeom::Prism { shape, xf, z: (z_local, _), axis, style } = &leaf.solid else {
        return Ok(());
    };
    let n_w = unit3(leaf.pose.apply_dir([0.0, 0.0, 1.0]));
    let plane = Plane3::new(leaf.pose.apply([0.0, 0.0, *z_local]), n_w);
    let sid = register_surface(Arc::new(plane), solid_idx, surfaces, surf_solid, surf_bbox);
    let prov = Prov { feature: imp.feature, instance: imp.name.clone(), role: "imprint".into() };
    let segs = shape_world_segs_2d(shape, xf, *style, *axis);
    let delta_loc = (delta / leaf.pose.scale.max(1e-30)).max(1e-30);
    let mut ring_2d: Vec<V2> = Vec::new();
    for seg in &segs {
        let pts = discretize_dgeom_2d(&seg.geom, delta_loc);
        for (k, &pt) in pts.iter().enumerate() {
            if k == 0 && !ring_2d.is_empty() && dist2(*ring_2d.last().unwrap(), pt) <= 1e-8 * delta_loc {
                continue;
            }
            if k + 1 == pts.len() && !ring_2d.is_empty() && dist2(ring_2d[0], pt) <= 1e-8 * delta_loc {
                continue;
            }
            ring_2d.push(pt);
        }
    }
    if ring_2d.len() >= 3 {
        let vids: Vec<u32> = ring_2d
            .iter()
            .map(|&pt| {
                let w = leaf.pose.apply([pt[0], pt[1], *z_local]);
                let proj = plane.project(w).p;
                weld.insert(proj)
            })
            .collect();
        let poly2: Vec<V2> = vids
            .iter()
            .map(|&vi| {
                let d = sub3(weld.verts[vi as usize], plane.origin);
                [dot3(d, plane.u), dot3(d, plane.v)]
            })
            .collect();
        let start_tri = init_tris.len();
        for [i0, i1, i2] in ear_clip_2d_exact(&poly2) {
            emit_tri([vids[i0], vids[i1], vids[i2]], false, solid_idx, sid, None, &prov, (weld, surf_bbox, init_tris));
        }
        for it in &mut init_tris[start_tri..] {
            it.imprint_idx = Some(imp_idx);
        }
    }
    Ok(())
}

/// Builds a watertight unit-sphere subdivided icosahedron scaled/translated to `(center, r)`.
fn build_icosphere(center: V3, r: f64, subdivisions: usize) -> (Vec<V3>, Vec<[usize; 3]>) {
    let phi = 0.5 * (1.0 + 5.0_f64.sqrt());
    let mut dirs: Vec<V3> = vec![
        [-1.0, phi, 0.0],
        [1.0, phi, 0.0],
        [-1.0, -phi, 0.0],
        [1.0, -phi, 0.0],
        [0.0, -1.0, phi],
        [0.0, 1.0, phi],
        [0.0, -1.0, -phi],
        [0.0, 1.0, -phi],
        [phi, 0.0, -1.0],
        [phi, 0.0, 1.0],
        [-phi, 0.0, -1.0],
        [-phi, 0.0, 1.0],
    ]
    .into_iter()
    .map(unit3)
    .collect();

    let mut tris: Vec<[usize; 3]> = vec![
        [0, 11, 5],
        [0, 5, 1],
        [0, 1, 7],
        [0, 7, 10],
        [0, 10, 11],
        [1, 5, 9],
        [5, 11, 4],
        [11, 10, 2],
        [10, 7, 6],
        [7, 1, 8],
        [3, 9, 4],
        [3, 4, 2],
        [3, 2, 6],
        [3, 6, 8],
        [3, 8, 9],
        [4, 9, 5],
        [2, 4, 11],
        [6, 2, 10],
        [8, 6, 7],
        [9, 8, 1],
    ];

    for _ in 0..subdivisions {
        let mut mid_cache: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        let mut next_tris = Vec::with_capacity(tris.len() * 4);
        let mut get_mid = |a: usize, b: usize, dirs: &mut Vec<V3>| -> usize {
            let key = if a < b { (a, b) } else { (b, a) };
            *mid_cache.entry(key).or_insert_with(|| {
                let m = unit3(add3(dirs[a], dirs[b]));
                let id = dirs.len();
                dirs.push(m);
                id
            })
        };
        for [a, b, c] in tris {
            let ab = get_mid(a, b, &mut dirs);
            let bc = get_mid(b, c, &mut dirs);
            let ca = get_mid(c, a, &mut dirs);
            next_tris.push([a, ab, ca]);
            next_tris.push([b, bc, ab]);
            next_tris.push([c, ca, bc]);
            next_tris.push([ab, bc, ca]);
        }
        tris = next_tris;
    }

    let pts: Vec<V3> = dirs.into_iter().map(|d| add3(center, mul3(d, r))).collect();
    (pts, tris)
}

// ============================================================================
// Exact-Predicate 2D Geometry: Ear Clipping & Constrained Delaunay (CDT)
// ============================================================================

/// Exact `orient2d`-based ear-clipping of a simple 2D polygon into CCW triangles.
fn ear_clip_2d_exact(poly: &[V2]) -> Vec<[usize; 3]> {
    let m = poly.len();
    if m < 3 {
        return Vec::new();
    }
    if m == 3 {
        let o = orient2d(poly[0], poly[1], poly[2]);
        return if o > 0.0 {
            vec![[0, 1, 2]]
        } else if o < 0.0 {
            vec![[0, 2, 1]]
        } else {
            Vec::new()
        };
    }

    let area2: f64 = (0..m).map(|i| cross2(poly[i], poly[(i + 1) % m])).sum();
    let mut idx: Vec<usize> = if area2 >= 0.0 { (0..m).collect() } else { (0..m).rev().collect() };

    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for &p in poly {
        lo[0] = lo[0].min(p[0]);
        lo[1] = lo[1].min(p[1]);
        hi[0] = hi[0].max(p[0]);
        hi[1] = hi[1].max(p[1]);
    }
    let span = (hi[0] - lo[0]).hypot(hi[1] - lo[1]).max(1e-30);
    let dup_eps = 1e-14 * span;

    let mut cleaned: Vec<usize> = Vec::with_capacity(idx.len());
    for &i in &idx {
        if cleaned.last().is_none_or(|&prev| dist2(poly[prev], poly[i]) > dup_eps) {
            cleaned.push(i);
        }
    }
    while cleaned.len() > 2 && dist2(poly[*cleaned.first().unwrap()], poly[*cleaned.last().unwrap()]) <= dup_eps {
        cleaned.pop();
    }
    idx = cleaned;
    if idx.len() < 3 {
        return Vec::new();
    }

    let mut tris = Vec::with_capacity(idx.len() - 2);
    while idx.len() > 3 {
        let n = idx.len();
        let mut clipped = false;
        for strict in [true, false] {
            for k in 0..n {
                let ip = idx[(k + n - 1) % n];
                let ic = idx[k];
                let inx = idx[(k + 1) % n];
                let (a, b, c) = (poly[ip], poly[ic], poly[inx]);
                let o = orient2d(a, b, c);
                if (strict && o <= 0.0) || (!strict && o < 0.0) {
                    continue;
                }
                let mut blocked = false;
                for (j, &io) in idx.iter().enumerate() {
                    if j == k || j == (k + n - 1) % n || j == (k + 1) % n {
                        continue;
                    }
                    let q = poly[io];
                    if dist2(q, a) <= dup_eps || dist2(q, b) <= dup_eps || dist2(q, c) <= dup_eps {
                        continue;
                    }
                    let o0 = orient2d(a, b, q);
                    let o1 = orient2d(b, c, q);
                    let o2 = orient2d(c, a, q);
                    if strict {
                        if o0 >= 0.0 && o1 >= 0.0 && o2 >= 0.0 {
                            blocked = true;
                            break;
                        }
                    } else if o0 > 0.0 && o1 > 0.0 && o2 > 0.0 {
                        blocked = true;
                        break;
                    }
                }
                if !blocked {
                    if o > 0.0 {
                        tris.push([ip, ic, inx]);
                    }
                    idx.remove(k);
                    clipped = true;
                    break;
                }
            }
            if clipped {
                break;
            }
        }
        if !clipped {
            let mut best_k = 0usize;
            let mut best_o = f64::NEG_INFINITY;
            for k in 0..n {
                let o = orient2d(poly[idx[(k + n - 1) % n]], poly[idx[k]], poly[idx[(k + 1) % n]]);
                if o > best_o {
                    best_o = o;
                    best_k = k;
                }
            }
            let ip = idx[(best_k + n - 1) % n];
            let ic = idx[best_k];
            let inx = idx[(best_k + 1) % n];
            if best_o > 0.0 {
                tris.push([ip, ic, inx]);
            }
            idx.remove(best_k);
        }
    }
    if idx.len() == 3 && orient2d(poly[idx[0]], poly[idx[1]], poly[idx[2]]) > 0.0 {
        tris.push([idx[0], idx[1], idx[2]]);
    }
    tris
}

/// Exact point-in-triangle test in 2D (`orient2d >= 0` for all 3 edges).
#[inline]
fn point_in_tri_2d_exact(p: V2, a: V2, b: V2, c: V2) -> bool {
    orient2d(a, b, p) >= 0.0 && orient2d(b, c, p) >= 0.0 && orient2d(c, a, p) >= 0.0
}

#[inline]
fn point_strictly_in_tri_2d(p: V2, a: V2, b: V2, c: V2) -> bool {
    orient2d(a, b, p) > 0.0 && orient2d(b, c, p) > 0.0 && orient2d(c, a, p) > 0.0
}

/// Exact 2D Constrained Delaunay Triangulation (incremental point insertion + cavity retriangulation
/// edge recovery + unconstrained Lawson Delaunay flips) inside a CCW super-triangle or bounding box.
///
/// `pts`: local 2D coordinates indexed `0..pts.len()`, with global IDs `global_ids[i]`.
/// `outer_tris`: initial valid CCW triangulation covering all points (e.g. single triangle `[0,1,2]` or 2 super-tris).
/// `interior_verts`: local indices to insert (not yet in `outer_tris`).
/// `constrained_edges`: non-crossing undirected local edge pairs `(u, v)` to recover exactly.
fn cdt_2d(
    pts: &[V2],
    outer_tris: Vec<[usize; 3]>,
    boundary_chains: &[Vec<usize>],
    interior_verts: &[usize],
    constrained_edges: &[(usize, usize)],
    span: f64,
) -> Vec<[usize; 3]> {
    let mut tris = outer_tris;
    let edge_tol = 1e-12 * span;

    // Helper: split directed edge `(a, b)` in all triangles sharing `(a, b)` or `(b, a)` by inserting `v`.
    let split_edge_in_tris = |tris: &mut Vec<[usize; 3]>, a: usize, b: usize, v: usize| -> bool {
        let mut found = false;
        let mut new_tris = Vec::new();
        let mut i = 0;
        while i < tris.len() {
            let t = tris[i];
            let pos = if t[0] == a && t[1] == b {
                Some((t[0], t[1], t[2]))
            } else if t[1] == a && t[2] == b {
                Some((t[1], t[2], t[0]))
            } else if t[2] == a && t[0] == b {
                Some((t[2], t[0], t[1]))
            } else if t[0] == b && t[1] == a {
                Some((t[0], t[1], t[2]))
            } else if t[1] == b && t[2] == a {
                Some((t[1], t[2], t[0]))
            } else if t[2] == b && t[0] == a {
                Some((t[2], t[0], t[1]))
            } else {
                None
            };
            if let Some((e0, e1, opp)) = pos {
                tris.swap_remove(i);
                if opp != v {
                    new_tris.push([e0, v, opp]);
                    new_tris.push([v, e1, opp]);
                }
                found = true;
            } else {
                i += 1;
            }
        }
        tris.extend(new_tris);
        found
    };

    // 1a. Insert boundary chain vertices directly along their known boundary edges (exact, never misses).
    for chain in boundary_chains {
        if chain.len() < 3 {
            continue;
        }
        let end_v = *chain.last().unwrap();
        let mut cur_start = chain[0];
        for &v in &chain[1..chain.len() - 1] {
            if split_edge_in_tris(&mut tris, cur_start, end_v, v) {
                cur_start = v;
            }
        }
    }

    // 1b. Insert remaining interior vertices one by one.
    let mut inserted: BTreeSet<usize> = BTreeSet::new();
    for t in &tris {
        inserted.insert(t[0]);
        inserted.insert(t[1]);
        inserted.insert(t[2]);
    }

    for &v in interior_verts {
        if inserted.contains(&v) {
            continue;
        }
        let pv = pts[v];
        // First check if `v` lies on any existing triangle edge within `edge_tol` (or exact orient2d == 0).
        let mut on_edge: Option<(usize, usize, f64)> = None;
        let mut containing_tri: Option<(usize, f64)> = None;

        for (ti, &[a, b, c]) in tris.iter().enumerate() {
            let (pa, pb, pc) = (pts[a], pts[b], pts[c]);
            let o0 = orient2d(pa, pb, pv);
            let o1 = orient2d(pb, pc, pv);
            let o2 = orient2d(pc, pa, pv);
            let l0 = dist2(pa, pb).max(1e-30);
            let l1 = dist2(pb, pc).max(1e-30);
            let l2 = dist2(pc, pa).max(1e-30);
            let d0 = o0 / l0;
            let d1 = o1 / l1;
            let d2 = o2 / l2;
            let min_d = d0.min(d1).min(d2);
            if min_d >= -edge_tol {
                // Check edges for exact collinearity / proximity.
                for (ea, eb, signed_h, len) in [(a, b, d0, l0), (b, c, d1, l1), (c, a, d2, l2)] {
                    if signed_h.abs() <= edge_tol {
                        let ab = sub2(pts[eb], pts[ea]);
                        let t_proj = dot2(sub2(pv, pts[ea]), ab) / (len * len);
                        if t_proj > 1e-12 && t_proj < 1.0 - 1e-12 {
                            let h_abs = signed_h.abs();
                            if on_edge.is_none_or(|(_, _, bh)| h_abs < bh) {
                                on_edge = Some((ea, eb, h_abs));
                            }
                        }
                    }
                }
                if containing_tri.is_none_or(|(_, bm)| min_d > bm) {
                    containing_tri = Some((ti, min_d));
                }
            }
        }

        if let Some((ea, eb, _)) = on_edge {
            if split_edge_in_tris(&mut tris, ea, eb, v) {
                inserted.insert(v);
                continue;
            }
        }
        if let Some((ti, _)) = containing_tri {
            let [a, b, c] = tris.swap_remove(ti);
            if orient2d(pts[a], pts[b], pv) > 0.0 {
                tris.push([a, b, v]);
            }
            if orient2d(pts[b], pts[c], pv) > 0.0 {
                tris.push([b, c, v]);
            }
            if orient2d(pts[c], pts[a], pv) > 0.0 {
                tris.push([c, a, v]);
            }
            inserted.insert(v);
        }
    }

    // 2. Constraint edge recovery via Sloan's exact edge-flip algorithm (never removes or duplicates vertices).
    let mut locked_edges: BTreeSet<(usize, usize)> = BTreeSet::new();
    let canon_e = |a: usize, b: usize| if a < b { (a, b) } else { (b, a) };

    let has_edge = |tris: &[[usize; 3]], u: usize, w: usize| -> bool {
        tris.iter().any(|t| {
            (t[0] == u && t[1] == w)
                || (t[1] == u && t[2] == w)
                || (t[2] == u && t[0] == w)
                || (t[0] == w && t[1] == u)
                || (t[1] == w && t[2] == u)
                || (t[2] == w && t[0] == u)
        })
    };

    let find_dir_in_tri = |t: [usize; 3], ea: usize, eb: usize| -> Option<(usize, usize, usize)> {
        for k in 0..3 {
            let x = t[k];
            let y = t[(k + 1) % 3];
            let z = t[(k + 2) % 3];
            if canon_e(x, y) == (ea, eb) {
                return Some((x, y, z));
            }
        }
        None
    };

    let mut queue: VecDeque<(usize, usize)> = constrained_edges.iter().copied().collect();
    let mut guard = 0usize;
    let max_guard = constrained_edges.len() * 16 + 256;

    while let Some((u, w)) = queue.pop_front() {
        guard += 1;
        if guard > max_guard || u == w || !inserted.contains(&u) || !inserted.contains(&w) {
            continue;
        }
        if has_edge(&tris, u, w) {
            locked_edges.insert(canon_e(u, w));
            continue;
        }
        let (pu, pw) = (pts[u], pts[w]);
        let seg_len = dist2(pu, pw);
        if seg_len <= 1e-30 {
            continue;
        }

        // Check if any already-inserted vertex lies strictly on segment (u, w).
        let mut split_mid: Option<(f64, usize)> = None;
        let uw = sub2(pw, pu);
        let uw2 = dot2(uw, uw);
        for &x in &inserted {
            if x == u || x == w {
                continue;
            }
            let o = orient2d(pu, pw, pts[x]);
            if o == 0.0 || (o / seg_len).abs() <= edge_tol {
                let t = dot2(sub2(pts[x], pu), uw) / uw2;
                if t > 1e-12 && t < 1.0 - 1e-12 && split_mid.is_none_or(|(bt, _)| t < bt) {
                    split_mid = Some((t, x));
                }
            }
        }
        if let Some((_, x)) = split_mid {
            queue.push_front((x, w));
            queue.push_front((u, x));
            continue;
        }

        let seg_crosses_edge = |a: usize, b: usize| -> bool {
            if a == u || a == w || b == u || b == w {
                return false;
            }
            let (pa, pb) = (pts[a], pts[b]);
            let o1 = orient2d(pu, pw, pa);
            let o2 = orient2d(pu, pw, pb);
            if !((o1 > 0.0 && o2 < 0.0) || (o1 < 0.0 && o2 > 0.0)) {
                return false;
            }
            let o3 = orient2d(pa, pb, pu);
            let o4 = orient2d(pa, pb, pw);
            (o3 > 0.0 && o4 < 0.0) || (o3 < 0.0 && o4 > 0.0)
        };

        // Collect all undirected triangulation edges that strictly cross (u, w).
        let mut cross_set: BTreeSet<(usize, usize)> = BTreeSet::new();
        for &[a, b, c] in &tris {
            for (p, q) in [(a, b), (b, c), (c, a)] {
                if seg_crosses_edge(p, q) {
                    cross_set.insert(canon_e(p, q));
                }
            }
        }
        let mut cross: VecDeque<(usize, usize)> = cross_set.into_iter().collect();
        let mut flip_guard = 0usize;
        let max_flips = (cross.len() * cross.len() + 64) * 4;
        let mut deferred_since_progress = 0usize;

        while let Some((ea, eb)) = cross.pop_front() {
            flip_guard += 1;
            if flip_guard > max_flips {
                break;
            }
            if locked_edges.contains(&(ea, eb)) {
                continue;
            }
            // Locate the two triangles sharing (ea, eb).
            let mut inc = [usize::MAX; 2];
            let mut n_inc = 0usize;
            for (ti, &t) in tris.iter().enumerate() {
                if find_dir_in_tri(t, ea, eb).is_some() {
                    if n_inc < 2 {
                        inc[n_inc] = ti;
                    }
                    n_inc += 1;
                }
            }
            if n_inc != 2 {
                continue;
            }
            let (t0_i, t1_i) = (inc[0], inc[1]);
            let (Some((u0, v0, c)), Some((u1, v1, d))) =
                (find_dir_in_tri(tris[t0_i], ea, eb), find_dir_in_tri(tris[t1_i], ea, eb))
            else {
                continue;
            };
            if !(u1 == v0 && v1 == u0) || c == d {
                continue;
            }
            // Strict convexity check: both new triangles [c, u0, d] and [d, v0, c] must be strictly CCW.
            if orient2d(pts[c], pts[u0], pts[d]) <= 0.0 || orient2d(pts[d], pts[v0], pts[c]) <= 0.0 {
                cross.push_back((ea, eb));
                continue;
            }
            let still_crosses = seg_crosses_edge(c, d);
            // Prefer Case-1 flips (strictly reducing crossing count) over Case-2 flips until a full scan finds none.
            if still_crosses && deferred_since_progress <= cross.len() {
                cross.push_back((ea, eb));
                deferred_since_progress += 1;
                continue;
            }
            tris[t0_i] = [c, u0, d];
            tris[t1_i] = [d, v0, c];
            deferred_since_progress = 0;
            if still_crosses {
                cross.push_back(canon_e(c, d));
            }
        }
        if has_edge(&tris, u, w) {
            locked_edges.insert(canon_e(u, w));
        }
    }

    // 3. Unconstrained Lawson Delaunay edge flips for well-shaped triangles.
    let max_passes = 8;
    for _ in 0..max_passes {
        let mut edge_to_tris: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
        for (ti, t) in tris.iter().enumerate() {
            for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                edge_to_tris.entry(canon_e(a, b)).or_default().push(ti);
            }
        }
        let mut flipped = false;
        let mut dirty = vec![false; tris.len()];
        for (&(ea, eb), inc) in &edge_to_tris {
            if inc.len() != 2 || locked_edges.contains(&(ea, eb)) {
                continue;
            }
            let (t0_i, t1_i) = (inc[0], inc[1]);
            if dirty[t0_i] || dirty[t1_i] {
                continue;
            }
            let t0 = tris[t0_i];
            let t1 = tris[t1_i];
            // Find directed (u -> v) in t0 with opposite c, and (v -> u) in t1 with opposite d.
            let (Some((u, v, c)), Some((u2, v2, d))) = (find_dir_in_tri(t0, ea, eb), find_dir_in_tri(t1, ea, eb))
            else {
                continue;
            };
            if !(u2 == v && v2 == u) || c == d {
                continue;
            }
            // Convex quad check via exact orient2d: [c, u, d] and [d, v, c] must both be strictly CCW.
            if orient2d(pts[c], pts[u], pts[d]) <= 0.0 || orient2d(pts[d], pts[v], pts[c]) <= 0.0 {
                continue;
            }
            // Delaunay incircle test.
            if incircle(pts[u], pts[v], pts[c], pts[d]) > 0.0 {
                tris[t0_i] = [c, u, d];
                tris[t1_i] = [d, v, c];
                dirty[t0_i] = true;
                dirty[t1_i] = true;
                flipped = true;
            }
        }
        if !flipped {
            break;
        }
    }

    tris
}

// ============================================================================
// Exact 3D Triangle-Triangle Intersection & Arrangement
// ============================================================================

/// Exact plane-edge intersection point using Shewchuk expansion arithmetic on `orient3d` residuals.
fn exact_edge_plane_point(p: V3, q: V3, op: f64, oq: f64) -> V3 {
    let (den_hi, den_lo) = two_diff(op, oq);
    let den = den_hi + den_lo;
    if den == 0.0 {
        return mul3(add3(p, q), 0.5);
    }
    let from_p = op.abs() <= oq.abs();
    let t = if from_p { op / den } else { oq / (-den) };
    let mut out = [0.0; 3];
    for k in 0..3 {
        let (base, other) = if from_p { (p[k], q[k]) } else { (q[k], p[k]) };
        let (d_hi, d_lo) = two_diff(other, base);
        let (p1_hi, p1_lo) = two_prod(t, d_hi);
        let (p2_hi, p2_lo) = two_prod(t, d_lo);
        let mut s1 = [0.0; 4];
        let n1 = expansion_sum_slice(&[p1_lo, p1_hi], &[p2_lo, p2_hi], &mut s1);
        let mut s2 = [0.0; 6];
        let n2 = expansion_sum_slice(&[base], &s1[..n1], &mut s2);
        out[k] = estimate(&s2[..n2]);
    }
    out
}

/// Computes signed distance classification of point `x` against triangle `(a, b, c)` with unit normal `n`:
/// returns `(sign in {-1, 0, +1}, exact_orient3d)`.
#[inline]
fn classify_pt_vs_tri_plane(a: V3, b: V3, c: V3, n: V3, x: V3, plane_eps: f64) -> (i8, f64) {
    let sd = dot3(n, sub3(x, a));
    if sd.abs() <= plane_eps {
        return (0, 0.0);
    }
    let o = orient3d(a, b, c, x);
    if o > 0.0 {
        (1, o)
    } else if o < 0.0 {
        (-1, o)
    } else {
        (0, 0.0)
    }
}

type PlaneHit = (f64, V3, Option<u32>);

/// Computes the 1D interval `(lo_hit, hi_hit)` where triangle `T` intersects plane `P`,
/// projected onto unit direction `line_dir` from `line_orig`.
fn tri_plane_interval(
    tri_v: [u32; 3],
    verts: &[V3],
    signs: [i8; 3],
    orients: [f64; 3],
    line_orig: V3,
    line_dir: V3,
) -> Option<(PlaneHit, PlaneHit)> {
    let mut hits: Vec<PlaneHit> = Vec::with_capacity(4);
    for k in 0..3 {
        if signs[k] == 0 {
            let p = verts[tri_v[k] as usize];
            hits.push((dot3(sub3(p, line_orig), line_dir), p, Some(tri_v[k])));
        }
    }
    for k in 0..3 {
        let kn = (k + 1) % 3;
        if (signs[k] > 0 && signs[kn] < 0) || (signs[k] < 0 && signs[kn] > 0) {
            let p = verts[tri_v[k] as usize];
            let q = verts[tri_v[kn] as usize];
            let x = exact_edge_plane_point(p, q, orients[k], orients[kn]);
            hits.push((dot3(sub3(x, line_orig), line_dir), x, None));
        }
    }
    if hits.is_empty() {
        return None;
    }
    hits.sort_by(|a, b| a.0.total_cmp(&b.0));
    let first = hits[0];
    let last = *hits.last().unwrap();
    Some((first, last))
}

#[derive(Clone, Copy, Debug)]
struct TriPlane2d {
    o: V3,
    u: V3,
    v: V3,
    n: V3,
}

impl TriPlane2d {
    fn from_tri(a: V3, b: V3, c: V3) -> Option<Self> {
        let cr = cross3(sub3(b, a), sub3(c, a));
        let len = norm3(cr);
        if !(len > 1e-300 && len.is_finite()) {
            return None;
        }
        let n = mul3(cr, 1.0 / len);
        let u = unit3(sub3(b, a));
        let v = cross3(n, u);
        Some(Self { o: a, u, v, n })
    }

    fn from_normal(origin: V3, n: V3) -> Self {
        let nu = unit3(n);
        let ax = if nu[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let u = unit3(cross3(nu, ax));
        let v = cross3(nu, u);
        Self { o: origin, u, v, n: nu }
    }

    #[inline]
    fn proj(&self, p: V3) -> V2 {
        let d = sub3(p, self.o);
        [dot3(d, self.u), dot3(d, self.v)]
    }
}

/// Canonical plane normal (first non-zero component > 0) for grouping coplanar overlapping triangles.
fn canonical_plane(a: V3, n: V3) -> (V3, f64) {
    let mut nu = unit3(n);
    let flip = if nu[0].abs() > 1e-9 {
        nu[0] < 0.0
    } else if nu[1].abs() > 1e-9 {
        nu[1] < 0.0
    } else {
        nu[2] < 0.0
    };
    if flip {
        nu = mul3(nu, -1.0);
    }
    (nu, dot3(nu, a))
}

#[derive(Default)]
struct TriConstraints {
    verts: BTreeSet<u32>,
    segs: BTreeSet<(u32, u32)>,
}

/// Resolves all pairwise 2D segment-segment crossings and collinear vertex-on-segment splits inside
/// a set of vertices and segments projected onto `plane`, welding any new crossing vertices into `weld`.
fn resolve_planar_graph(
    plane: &TriPlane2d,
    vert_set: &mut BTreeSet<u32>,
    seg_set: &mut BTreeSet<(u32, u32)>,
    weld: &mut VertexWelder,
) {
    let canon = |a: u32, b: u32| if a < b { (a, b) } else { (b, a) };

    // 1. Pairwise strict crossings -> weld new 3D intersection points.
    let segs_vec: Vec<(u32, u32)> = seg_set.iter().copied().collect();
    let mut new_verts = Vec::new();
    for (i, &(a, b)) in segs_vec.iter().enumerate() {
        let (pa2, pb2) = (plane.proj(weld.verts[a as usize]), plane.proj(weld.verts[b as usize]));
        for &(c, d) in &segs_vec[(i + 1)..] {
            if a == c || a == d || b == c || b == d {
                continue;
            }
            let (pc2, pd2) = (plane.proj(weld.verts[c as usize]), plane.proj(weld.verts[d as usize]));
            let o1 = orient2d(pa2, pb2, pc2);
            let o2 = orient2d(pa2, pb2, pd2);
            if !((o1 > 0.0 && o2 < 0.0) || (o1 < 0.0 && o2 > 0.0)) {
                continue;
            }
            let o3 = orient2d(pc2, pd2, pa2);
            let o4 = orient2d(pc2, pd2, pb2);
            if !((o3 > 0.0 && o4 < 0.0) || (o3 < 0.0 && o4 > 0.0)) {
                continue;
            }
            let len_ab = dist2(pa2, pb2);
            let len_cd = dist2(pc2, pd2);
            let col_tol = 2.0 * weld.tol;
            if (o1.abs() <= col_tol * len_ab && o2.abs() <= col_tol * len_ab)
                || (o3.abs() <= col_tol * len_cd && o4.abs() <= col_tol * len_cd)
            {
                // Coincident/collinear within weld tolerance; step 2 handles collinear splitting cleanly.
                continue;
            }
            let t = o3 / (o3 - o4);
            let pa3 = weld.verts[a as usize];
            let pb3 = weld.verts[b as usize];
            let p_int = add3(pa3, mul3(sub3(pb3, pa3), t));
            let vid = weld.insert(p_int);
            new_verts.push(vid);
        }
    }
    for v in new_verts {
        vert_set.insert(v);
    }

    // 2. Split every segment at any vertex in `vert_set` lying collinearly inside it.
    let all_verts: Vec<u32> = vert_set.iter().copied().collect();
    let v2: BTreeMap<u32, V2> = all_verts.iter().map(|&vi| (vi, plane.proj(weld.verts[vi as usize]))).collect();
    let split_tol = 2.0 * weld.tol;
    let mut clean_segs: BTreeSet<(u32, u32)> = BTreeSet::new();

    for &(u, w) in &segs_vec {
        if u == w {
            continue;
        }
        let pu = v2[&u];
        let pw = v2[&w];
        let d = sub2(pw, pu);
        let len = norm2(d);
        if len <= weld.tol {
            continue;
        }
        let mut mids: Vec<(f64, u32)> = Vec::new();
        for &x in &all_verts {
            if x == u || x == w {
                continue;
            }
            let px = v2[&x];
            let rel = sub2(px, pu);
            let t = dot2(rel, d) / (len * len);
            if t <= 0.0 || t >= 1.0 {
                continue;
            }
            let foot = add2(pu, mul2(d, t));
            if dist2(px, foot) <= split_tol && dist2(px, pu) > weld.tol && dist2(px, pw) > weld.tol {
                mids.push((t, x));
            }
        }
        if mids.is_empty() {
            clean_segs.insert(canon(u, w));
        } else {
            mids.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            let mut prev = u;
            for (_, x) in mids {
                if prev != x {
                    clean_segs.insert(canon(prev, x));
                    prev = x;
                }
            }
            if prev != w {
                clean_segs.insert(canon(prev, w));
            }
        }
    }
    *seg_set = clean_segs;
}

/// Exact-predicate 3D triangle-triangle arrangement producing a conforming, T-junction-free
/// list of sub-triangles with full owner provenance.
fn arrange_triangles_exact(
    init_tris: &[InitTri],
    weld: &mut VertexWelder,
    plane_eps: f64,
    coplanar_tol: f64,
    diag: f64,
) -> GeomResult<Vec<ArrangedTri>> {
    let nt = init_tris.len();
    let canon = |a: u32, b: u32| if a < b { (a, b) } else { (b, a) };

    // Precompute per-triangle planes and AABBs.
    let mut tri_planes: Vec<Option<TriPlane2d>> = Vec::with_capacity(nt);
    let mut tri_boxes: Vec<Bbox3> = Vec::with_capacity(nt);
    for t in init_tris {
        let (a, b, c) = (weld.verts[t.v[0] as usize], weld.verts[t.v[1] as usize], weld.verts[t.v[2] as usize]);
        tri_planes.push(TriPlane2d::from_tri(a, b, c));
        let mut bb = Bbox3::EMPTY;
        bb.grow(a);
        bb.grow(b);
        bb.grow(c);
        tri_boxes.push(bb);
    }
    let tri_bvh = AabbBvh3::build(tri_boxes.clone());

    let mut constraints: Vec<TriConstraints> = (0..nt)
        .map(|i| {
            let mut c = TriConstraints::default();
            for &v in &init_tris[i].v {
                c.verts.insert(v);
            }
            c
        })
        .collect();

    // Track coplanar overlapping triangle pairs so they get merged into shared 2D plane arrangements.
    let mut coplanar_partners: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); nt];

    // Step 1: BVH pairwise intersection over distinct solids.
    let bvh_pad = 4.0 * weld.tol + coplanar_tol;
    let mut cands = Vec::new();
    for ti in 0..nt {
        let Some(pl1) = tri_planes[ti] else { continue };
        cands.clear();
        tri_bvh.query_box(&tri_boxes[ti], bvh_pad, |tj_u32| {
            let tj = tj_u32 as usize;
            if tj > ti && init_tris[tj].solid_idx != init_tris[ti].solid_idx {
                cands.push(tj);
            }
        });
        cands.sort_unstable();
        let t1 = &init_tris[ti];
        let (a, b, c) = (weld.verts[t1.v[0] as usize], weld.verts[t1.v[1] as usize], weld.verts[t1.v[2] as usize]);

        for &tj in &cands {
            let Some(pl2) = tri_planes[tj] else { continue };
            let t2 = &init_tris[tj];
            let (p, q, r) = (weld.verts[t2.v[0] as usize], weld.verts[t2.v[1] as usize], weld.verts[t2.v[2] as usize]);

            // Check coplanarity first (handles exact & rotated near-coplanar pairs).
            let cross_n = cross3(pl1.n, pl2.n);
            let sin_ang = norm3(cross_n);
            if sin_ang <= 1e-8 {
                let d_p = dot3(pl1.n, sub3(p, a)).abs();
                let d_q = dot3(pl1.n, sub3(q, a)).abs();
                let d_r = dot3(pl1.n, sub3(r, a)).abs();
                if d_p.max(d_q).max(d_r) <= coplanar_tol {
                    // Check if 2D projections actually overlap (not just distant coplanar faces).
                    let (a2, b2, c2) = (pl1.proj(a), pl1.proj(b), pl1.proj(c));
                    let (p2, q2, r2) = (pl1.proj(p), pl1.proj(q), pl1.proj(r));
                    if tris_overlap_2d(a2, b2, c2, p2, q2, r2, weld.tol) {
                        coplanar_partners[ti].insert(tj);
                        coplanar_partners[tj].insert(ti);
                    }
                }
                continue;
            }

            // Transverse test: classify T2 vs T1's plane and T1 vs T2's plane.
            let (sp, op) = classify_pt_vs_tri_plane(a, b, c, pl1.n, p, plane_eps);
            let (sq, oq) = classify_pt_vs_tri_plane(a, b, c, pl1.n, q, plane_eps);
            let (sr, or_) = classify_pt_vs_tri_plane(a, b, c, pl1.n, r, plane_eps);
            if (sp > 0 && sq > 0 && sr > 0) || (sp < 0 && sq < 0 && sr < 0) {
                continue;
            }
            if sp == 0 && sq == 0 && sr == 0 {
                coplanar_partners[ti].insert(tj);
                coplanar_partners[tj].insert(ti);
                continue;
            }

            let (sa, oa) = classify_pt_vs_tri_plane(p, q, r, pl2.n, a, plane_eps);
            let (sb, ob) = classify_pt_vs_tri_plane(p, q, r, pl2.n, b, plane_eps);
            let (sc, oc) = classify_pt_vs_tri_plane(p, q, r, pl2.n, c, plane_eps);
            if (sa > 0 && sb > 0 && sc > 0) || (sa < 0 && sb < 0 && sc < 0) {
                continue;
            }
            if sa == 0 && sb == 0 && sc == 0 {
                coplanar_partners[ti].insert(tj);
                coplanar_partners[tj].insert(ti);
                continue;
            }

            let line_dir = mul3(cross_n, 1.0 / sin_ang);
            let line_orig = a;

            let Some(((t1_lo, p1_lo, v1_lo), (t1_hi, p1_hi, v1_hi))) =
                tri_plane_interval(t2.v, &weld.verts, [sp, sq, sr], [op, oq, or_], line_orig, line_dir)
            else {
                continue;
            };
            let Some(((t2_lo, p2_lo, v2_lo), (t2_hi, p2_hi, v2_hi))) =
                tri_plane_interval(t1.v, &weld.verts, [sa, sb, sc], [oa, ob, oc], line_orig, line_dir)
            else {
                continue;
            };

            let ov_lo_t = t1_lo.max(t2_lo);
            let ov_hi_t = t1_hi.min(t2_hi);
            if ov_hi_t < ov_lo_t - weld.tol {
                continue;
            }

            let (p_start, v_start_opt) = if t1_lo >= t2_lo { (p1_lo, v1_lo) } else { (p2_lo, v2_lo) };
            let (p_end, v_end_opt) = if t1_hi <= t2_hi { (p1_hi, v1_hi) } else { (p2_hi, v2_hi) };

            let vs = v_start_opt.unwrap_or_else(|| weld.insert(p_start));
            let ve = v_end_opt.unwrap_or_else(|| weld.insert(p_end));

            constraints[ti].verts.insert(vs);
            constraints[ti].verts.insert(ve);
            constraints[tj].verts.insert(vs);
            constraints[tj].verts.insert(ve);
            if vs != ve {
                let seg = canon(vs, ve);
                constraints[ti].segs.insert(seg);
                constraints[tj].segs.insert(seg);
            }
        }
    }

    // Step 2: Group coplanar overlapping triangles into canonical plane groups (union-find by coplanarity).
    let mut in_coplanar_group = vec![false; nt];
    let mut coplanar_groups: Vec<(TriPlane2d, Vec<usize>)> = Vec::new();
    for ti in 0..nt {
        if coplanar_partners[ti].is_empty() || in_coplanar_group[ti] {
            continue;
        }
        let Some(pl0) = tri_planes[ti] else { continue };
        let (cn, cd) = canonical_plane(weld.verts[init_tris[ti].v[0] as usize], pl0.n);
        let plane = TriPlane2d::from_normal(mul3(cn, cd), cn);
        let mut group = Vec::new();
        let mut q = VecDeque::new();
        in_coplanar_group[ti] = true;
        q.push_back(ti);
        while let Some(u) = q.pop_front() {
            group.push(u);
            for &v in &coplanar_partners[u] {
                if !in_coplanar_group[v] {
                    in_coplanar_group[v] = true;
                    q.push_back(v);
                }
            }
        }
        group.sort_unstable();
        coplanar_groups.push((plane, group));
    }

    // Step 3: Resolve 2D segment crossings inside every touched triangle & coplanar group, then synchronize
    // ALL boundary edge splits globally across shared edges (eliminating T-junctions mathematically!).
    let mut tri_active_segs: Vec<BTreeSet<(u32, u32)>> = vec![BTreeSet::new(); nt];
    for ti in 0..nt {
        if in_coplanar_group[ti] {
            continue;
        }
        if constraints[ti].verts.len() == 3 && constraints[ti].segs.is_empty() {
            continue;
        }
        let Some(pl) = tri_planes[ti] else { continue };
        let t = &init_tris[ti];
        let mut segs = constraints[ti].segs.clone();
        segs.insert(canon(t.v[0], t.v[1]));
        segs.insert(canon(t.v[1], t.v[2]));
        segs.insert(canon(t.v[2], t.v[0]));
        resolve_planar_graph(&pl, &mut constraints[ti].verts, &mut segs, weld);
        tri_active_segs[ti] = segs;
    }

    // Resolve coplanar groups too before global edge-split sync so crossings inside coplanar groups propagate to walls!
    type PlanarGraph = (BTreeSet<u32>, BTreeSet<(u32, u32)>);
    let mut group_graphs: Vec<PlanarGraph> = Vec::with_capacity(coplanar_groups.len());
    for (plane, group) in &coplanar_groups {
        let mut g_verts = BTreeSet::new();
        let mut g_segs = BTreeSet::new();
        for &ti in group {
            let t = &init_tris[ti];
            for &v in &constraints[ti].verts {
                g_verts.insert(v);
            }
            for &s in &constraints[ti].segs {
                g_segs.insert(s);
            }
            g_segs.insert(canon(t.v[0], t.v[1]));
            g_segs.insert(canon(t.v[1], t.v[2]));
            g_segs.insert(canon(t.v[2], t.v[0]));
        }
        resolve_planar_graph(plane, &mut g_verts, &mut g_segs, weld);
        group_graphs.push((g_verts, g_segs));
    }

    // Global edge-split synchronization: collect every vertex that lies strictly on any initial triangle edge.
    let mut edge_to_tris: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
    for (ti, t) in init_tris.iter().enumerate() {
        for (a, b) in [(t.v[0], t.v[1]), (t.v[1], t.v[2]), (t.v[2], t.v[0])] {
            edge_to_tris.entry(canon(a, b)).or_default().push(ti);
        }
    }

    let mut edge_splits: BTreeMap<(u32, u32), BTreeSet<u32>> = BTreeMap::new();
    let split_tol = 2.0 * weld.tol;
    let register_splits_from = |ti: usize,
                                verts_src: &BTreeSet<u32>,
                                verts_pos: &[V3],
                                edge_splits: &mut BTreeMap<(u32, u32), BTreeSet<u32>>| {
        let t = &init_tris[ti];
        for (a, b) in [(t.v[0], t.v[1]), (t.v[1], t.v[2]), (t.v[2], t.v[0])] {
            let key = canon(a, b);
            let pa = verts_pos[key.0 as usize];
            let pb = verts_pos[key.1 as usize];
            let d = sub3(pb, pa);
            let len = norm3(d);
            if len <= weld.tol {
                continue;
            }
            for &x in verts_src {
                if x == key.0 || x == key.1 {
                    continue;
                }
                let px = verts_pos[x as usize];
                let rel = sub3(px, pa);
                let u = dot3(rel, d) / (len * len);
                if u <= 0.0 || u >= 1.0 {
                    continue;
                }
                let foot = add3(pa, mul3(d, u));
                if norm3(sub3(px, foot)) <= split_tol
                    && norm3(sub3(px, pa)) > weld.tol
                    && norm3(sub3(px, pb)) > weld.tol
                {
                    edge_splits.entry(key).or_default().insert(x);
                }
            }
        }
    };

    for ti in 0..nt {
        if !in_coplanar_group[ti] && constraints[ti].verts.len() > 3 {
            register_splits_from(ti, &constraints[ti].verts, &weld.verts, &mut edge_splits);
        }
    }
    for (gi, (_, group)) in coplanar_groups.iter().enumerate() {
        for &ti in group {
            register_splits_from(ti, &group_graphs[gi].0, &weld.verts, &mut edge_splits);
        }
    }

    // Propagate all edge splits back to every incident triangle and coplanar group!
    let mut tri_to_group: Vec<Option<usize>> = vec![None; nt];
    for (gi, (_, group)) in coplanar_groups.iter().enumerate() {
        for &ti in group {
            tri_to_group[ti] = Some(gi);
        }
    }
    for (&edge_key, mids) in &edge_splits {
        if let Some(inc) = edge_to_tris.get(&edge_key) {
            for &ti in inc {
                if let Some(gi) = tri_to_group[ti] {
                    for &v in mids {
                        group_graphs[gi].0.insert(v);
                    }
                } else {
                    for &v in mids {
                        constraints[ti].verts.insert(v);
                    }
                }
            }
        }
    }

    // Re-run collinear splitting on any non-coplanar triangle or coplanar group that gained boundary vertices.
    for ti in 0..nt {
        if in_coplanar_group[ti] {
            continue;
        }
        if constraints[ti].verts.len() == 3 && constraints[ti].segs.is_empty() {
            continue;
        }
        let Some(pl) = tri_planes[ti] else { continue };
        let t = &init_tris[ti];
        let mut segs = if tri_active_segs[ti].is_empty() {
            let mut s = constraints[ti].segs.clone();
            s.insert(canon(t.v[0], t.v[1]));
            s.insert(canon(t.v[1], t.v[2]));
            s.insert(canon(t.v[2], t.v[0]));
            s
        } else {
            tri_active_segs[ti].clone()
        };
        resolve_planar_graph(&pl, &mut constraints[ti].verts, &mut segs, weld);
        tri_active_segs[ti] = segs;
    }
    for (gi, (plane, _)) in coplanar_groups.iter().enumerate() {
        let (ref mut gv, ref mut gs) = group_graphs[gi];
        resolve_planar_graph(plane, gv, gs, weld);
    }

    // Step 4: Triangulate every non-coplanar triangle via exact CDT, and every coplanar group via one shared CDT!
    let mut out_tris: Vec<ArrangedTri> = Vec::with_capacity(nt * 2);

    for ti in 0..nt {
        if in_coplanar_group[ti] {
            continue;
        }
        let t = &init_tris[ti];
        let owner = TriOwner {
            solid_idx: t.solid_idx,
            surface_id: t.surface_id,
            is_sheet: t.is_sheet,
            sheet_idx: t.sheet_idx,
            imprint_idx: t.imprint_idx,
            orient: 1,
            prov: t.prov.clone(),
        };

        // Fast path: untouched triangle!
        if constraints[ti].verts.len() == 3 && constraints[ti].segs.is_empty() {
            out_tris.push(ArrangedTri { v: t.v, owners: vec![owner] });
            continue;
        }

        let Some(pl) = tri_planes[ti] else { continue };
        // Build ordered boundary chains along the 3 edges of triangle `t`.
        let mut local_ids: Vec<u32> = vec![t.v[0], t.v[1], t.v[2]];
        let mut g2l: BTreeMap<u32, usize> = BTreeMap::new();
        g2l.insert(t.v[0], 0);
        g2l.insert(t.v[1], 1);
        g2l.insert(t.v[2], 2);

        let mut pts2: Vec<V2> = vec![
            pl.proj(weld.verts[t.v[0] as usize]),
            pl.proj(weld.verts[t.v[1] as usize]),
            pl.proj(weld.verts[t.v[2] as usize]),
        ];

        let mut boundary_chains: Vec<Vec<usize>> = Vec::with_capacity(3);
        let mut boundary_verts: BTreeSet<u32> = [t.v[0], t.v[1], t.v[2]].into_iter().collect();

        for k in 0..3 {
            let va = t.v[k];
            let vb = t.v[(k + 1) % 3];
            let la = k;
            let lb = (k + 1) % 3;
            let pa2 = pts2[la];
            let pb2 = pts2[lb];
            let d2 = sub2(pb2, pa2);
            let l2 = dot2(d2, d2).max(1e-30);

            let mut chain_mids: Vec<(f64, u32)> = Vec::new();
            if let Some(mids) = edge_splits.get(&canon(va, vb)) {
                for &m in mids {
                    let pm2 = pl.proj(weld.verts[m as usize]);
                    let u = (dot2(sub2(pm2, pa2), d2) / l2).clamp(1e-12, 1.0 - 1e-12);
                    chain_mids.push((u, m));
                }
            }
            chain_mids.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            let mut chain = Vec::with_capacity(chain_mids.len() + 2);
            chain.push(la);
            for (u, m) in chain_mids {
                let lid = *g2l.entry(m).or_insert_with(|| {
                    let id = local_ids.len();
                    local_ids.push(m);
                    // Snap 2D CDT coordinate strictly onto the boundary line segment for exact orient2d!
                    pts2.push(add2(pa2, mul2(d2, u)));
                    id
                });
                boundary_verts.insert(m);
                chain.push(lid);
            }
            chain.push(lb);
            boundary_chains.push(chain);
        }

        let mut interior_verts = Vec::new();
        for &v in &constraints[ti].verts {
            if boundary_verts.contains(&v) {
                continue;
            }
            let p2 = pl.proj(weld.verts[v as usize]);
            if !point_in_tri_2d_exact(p2, pts2[0], pts2[1], pts2[2]) {
                // Only include vertices lying inside (or within weld.tol of) the triangle.
                let l0 = dist2(pts2[0], pts2[1]).max(1e-30);
                let l1 = dist2(pts2[1], pts2[2]).max(1e-30);
                let l2 = dist2(pts2[2], pts2[0]).max(1e-30);
                if orient2d(pts2[0], pts2[1], p2) / l0 < -2.0 * weld.tol
                    || orient2d(pts2[1], pts2[2], p2) / l1 < -2.0 * weld.tol
                    || orient2d(pts2[2], pts2[0], p2) / l2 < -2.0 * weld.tol
                {
                    continue;
                }
            }
            let lid = *g2l.entry(v).or_insert_with(|| {
                let id = local_ids.len();
                local_ids.push(v);
                pts2.push(p2);
                id
            });
            interior_verts.push(lid);
        }

        let mut c_edges = Vec::new();
        for &(ga, gb) in &tri_active_segs[ti] {
            if let (Some(&la), Some(&lb)) = (g2l.get(&ga), g2l.get(&gb)) {
                if la != lb {
                    c_edges.push((la, lb));
                }
            }
        }

        let span = dist2(pts2[0], pts2[1]).max(dist2(pts2[1], pts2[2])).max(dist2(pts2[2], pts2[0])).max(1e-30);
        let sub = cdt_2d(&pts2, vec![[0, 1, 2]], &boundary_chains, &interior_verts, &c_edges, span);
        for [a, b, c] in sub {
            out_tris.push(ArrangedTri { v: [local_ids[a], local_ids[b], local_ids[c]], owners: vec![owner.clone()] });
        }
    }

    // Step 5: Single shared 2D CDT per coplanar overlapping plane group!
    for (gi, (plane, group)) in coplanar_groups.iter().enumerate() {
        let (ref g_verts, ref g_segs) = group_graphs[gi];
        if g_verts.len() < 3 {
            continue;
        }
        let mut lo = [f64::INFINITY; 2];
        let mut hi = [f64::NEG_INFINITY; 2];
        let mut local_ids: Vec<u32> = Vec::with_capacity(g_verts.len() + 3);
        let mut pts2: Vec<V2> = Vec::with_capacity(g_verts.len() + 3);
        let mut g2l: BTreeMap<u32, usize> = BTreeMap::new();

        // Reserve indices 0, 1, 2 for a super-triangle strictly enclosing all points in the plane group.
        local_ids.extend([u32::MAX, u32::MAX, u32::MAX]);
        pts2.extend([[0.0, 0.0], [0.0, 0.0], [0.0, 0.0]]);

        let mut interior_verts = Vec::with_capacity(g_verts.len());
        for &gv in g_verts {
            let p2 = plane.proj(weld.verts[gv as usize]);
            lo[0] = lo[0].min(p2[0]);
            lo[1] = lo[1].min(p2[1]);
            hi[0] = hi[0].max(p2[0]);
            hi[1] = hi[1].max(p2[1]);
            let lid = local_ids.len();
            g2l.insert(gv, lid);
            local_ids.push(gv);
            pts2.push(p2);
            interior_verts.push(lid);
        }
        let span = (hi[0] - lo[0]).hypot(hi[1] - lo[1]).max(diag).max(1e-30);
        let cx = 0.5 * (lo[0] + hi[0]);
        let cy = 0.5 * (lo[1] + hi[1]);
        let r = 8.0 * span;
        pts2[0] = [cx - r, cy - r];
        pts2[1] = [cx + 2.0 * r, cy - r];
        pts2[2] = [cx, cy + 2.0 * r];

        let mut c_edges = Vec::with_capacity(g_segs.len());
        for &(ga, gb) in g_segs {
            if let (Some(&la), Some(&lb)) = (g2l.get(&ga), g2l.get(&gb)) {
                if la != lb {
                    c_edges.push((la, lb));
                }
            }
        }

        let sub = cdt_2d(&pts2, vec![[0, 1, 2]], &[], &interior_verts, &c_edges, span);

        // Precompute 2D triangles & relative orientation for every parent `InitTri` in this plane group.
        struct Parent2d<'a> {
            t: &'a InitTri,
            a: V2,
            b: V2,
            c: V2,
            orient: i8,
        }
        let mut parents: Vec<Parent2d> = Vec::with_capacity(group.len());
        for &ti in group {
            let t = &init_tris[ti];
            let pa = plane.proj(weld.verts[t.v[0] as usize]);
            let pb = plane.proj(weld.verts[t.v[1] as usize]);
            let pc = plane.proj(weld.verts[t.v[2] as usize]);
            let o = orient2d(pa, pb, pc);
            if o > 0.0 {
                parents.push(Parent2d { t, a: pa, b: pb, c: pc, orient: 1 });
            } else if o < 0.0 {
                parents.push(Parent2d { t, a: pa, b: pc, c: pb, orient: -1 });
            }
        }

        for [la, lb, lc] in sub {
            if la < 3 || lb < 3 || lc < 3 {
                continue; // super-triangle exterior
            }
            let c2 = [(pts2[la][0] + pts2[lb][0] + pts2[lc][0]) / 3.0, (pts2[la][1] + pts2[lb][1] + pts2[lc][1]) / 3.0];
            let mut owners: Vec<TriOwner> = Vec::new();
            for p2d in &parents {
                if point_strictly_in_tri_2d(c2, p2d.a, p2d.b, p2d.c) {
                    owners.push(TriOwner {
                        solid_idx: p2d.t.solid_idx,
                        surface_id: p2d.t.surface_id,
                        is_sheet: p2d.t.is_sheet,
                        sheet_idx: p2d.t.sheet_idx,
                        imprint_idx: p2d.t.imprint_idx,
                        orient: p2d.orient,
                        prov: p2d.t.prov.clone(),
                    });
                }
            }
            if !owners.is_empty() {
                out_tris.push(ArrangedTri { v: [local_ids[la], local_ids[lb], local_ids[lc]], owners });
            }
        }
    }

    Ok(out_tris)
}

/// Fast exact 2D triangle-triangle overlap check (used to decide whether two coplanar triangles interact).
fn tris_overlap_2d(a0: V2, a1: V2, a2: V2, b0: V2, b1: V2, b2: V2, tol: f64) -> bool {
    let mut alo = [a0[0].min(a1[0]).min(a2[0]), a0[1].min(a1[1]).min(a2[1])];
    let mut ahi = [a0[0].max(a1[0]).max(a2[0]), a0[1].max(a1[1]).max(a2[1])];
    let blo = [b0[0].min(b1[0]).min(b2[0]), b0[1].min(b1[1]).min(b2[1])];
    let bhi = [b0[0].max(b1[0]).max(b2[0]), b0[1].max(b1[1]).max(b2[1])];
    alo[0] -= tol;
    alo[1] -= tol;
    ahi[0] += tol;
    ahi[1] += tol;
    if ahi[0] < blo[0] || bhi[0] < alo[0] || ahi[1] < blo[1] || bhi[1] < alo[1] {
        return false;
    }
    let (ta0, ta1, ta2) = if orient2d(a0, a1, a2) >= 0.0 { (a0, a1, a2) } else { (a0, a2, a1) };
    let (tb0, tb1, tb2) = if orient2d(b0, b1, b2) >= 0.0 { (b0, b1, b2) } else { (b0, b2, b1) };
    for p in [tb0, tb1, tb2] {
        if point_in_tri_2d_exact(p, ta0, ta1, ta2) {
            return true;
        }
    }
    for p in [ta0, ta1, ta2] {
        if point_in_tri_2d_exact(p, tb0, tb1, tb2) {
            return true;
        }
    }
    let ea = [(ta0, ta1), (ta1, ta2), (ta2, ta0)];
    let eb = [(tb0, tb1), (tb1, tb2), (tb2, tb0)];
    for (p, q) in ea {
        for (r, s) in eb {
            let o1 = orient2d(p, q, r);
            let o2 = orient2d(p, q, s);
            let o3 = orient2d(r, s, p);
            let o4 = orient2d(r, s, q);
            if ((o1 > 0.0 && o2 < 0.0) || (o1 < 0.0 && o2 > 0.0)) && ((o3 > 0.0 && o4 < 0.0) || (o3 < 0.0 && o4 > 0.0))
            {
                return true;
            }
        }
    }
    false
}

// ============================================================================
// Exact Reverse-Painter Cell Classification
// ============================================================================

fn eval_sheet_prim_2d(sp: &Prim3, p: V3) -> bool {
    let ql = sp.pose.inv_apply(p);
    match &sp.solid {
        SolidGeom::Prism { shape, xf, .. } => {
            let q2 = xf.inverse().apply([ql[0], ql[1]]);
            // Local shape SDF is negative strictly inside.
            // Use Prim3::sdf logic on XY directly.
            let tmp = Prim3::new(
                sp.feature,
                String::new(),
                Pose3::ID,
                SolidGeom::Prism { shape: shape.clone(), xf: *xf, z: (0.0, 0.0), axis: 2, style: Style::Plain },
                false,
            );
            let _ = q2;
            tmp.sdf([ql[0], ql[1], 0.0]) < 0.0
        }
        _ => sp.sdf(p) < 0.0,
    }
}

fn eval_region_painter(regions: &[RegionX], bit: &dyn Fn(usize) -> bool) -> Option<usize> {
    for (ri, r) in regions.iter().enumerate().rev() {
        if r.expr.eval(bit) {
            return if matches!(r.kind, RegionKind::Hole | RegionKind::Void) { None } else { Some(ri) };
        }
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn classify_arranged_triangles(
    arranged: &[ArrangedTri],
    verts: &[V3],
    all_prims: &[Prim3],
    all_tapers: &[f64],
    regions: &[RegionX],
    sheets: &[SheetSpec],
    sheet_eval: &[SheetEvalData],
    imprints: &[ImprintSpec3],
    imprint_eval: &[ImprintEvalData],
    imprint_solid_meshes: &BTreeMap<usize, SolidMesh>,
    solid_meshes: &BTreeMap<usize, SolidMesh>,
    solid_deltas: &BTreeMap<usize, f64>,
    diag: f64,
) -> Vec<KeptTri> {
    let n_vol_prims = all_prims.len();
    let area_min = 1e-24 * diag * diag;

    // Build a BVH over volumetric solid bounding boxes for O(log P) membership queries.
    let solid_boxes: Vec<Bbox3> = all_prims
        .iter()
        .enumerate()
        .map(|(i, p)| {
            if all_tapers.get(i).copied().unwrap_or(0.0) != 0.0 {
                solid_meshes.get(&i).map_or_else(|| Bbox3::from_aabb(&p.bbox), |sm| sm.bbox)
            } else {
                Bbox3::from_aabb(&p.bbox)
            }
        })
        .collect();
    let solid_bvh = AabbBvh3::build(solid_boxes);
    let pad = (4.0e-6 * diag).max(1e-30);

    let mut kept: Vec<KeptTri> = Vec::with_capacity(arranged.len());

    // Precompute which volumetric solids are purely planar (exact SDF == mesh membership everywhere).
    let is_flat_solid: Vec<bool> = all_prims
        .iter()
        .enumerate()
        .map(|(i, p)| {
            if all_tapers.get(i).copied().unwrap_or(0.0) != 0.0 {
                return false;
            }
            match &p.solid {
                SolidGeom::Poly(_) => true,
                SolidGeom::Prism { shape, .. } => matches!(shape, LShape::Rect { .. } | LShape::Poly { .. }),
                _ => false,
            }
        })
        .collect();

    let mut cand_solids = Vec::new();
    let mut base_bits = vec![false; n_vol_prims];
    let mut neg_bits = vec![false; n_vol_prims];
    let mut pos_bits = vec![false; n_vol_prims];
    let mut touched_solids = Vec::new();

    for tri in arranged {
        let p0 = verts[tri.v[0] as usize];
        let p1 = verts[tri.v[1] as usize];
        let p2 = verts[tri.v[2] as usize];
        let cr = cross3(sub3(p1, p0), sub3(p2, p0));
        let area = 0.5 * norm3(cr);
        if area <= area_min {
            continue;
        }
        let c = mul3(add3(add3(p0, p1), p2), 1.0 / 3.0);

        // Identify volumetric owners, sheet owners, and imprint owners of this triangle.
        let mut vol_owners: Vec<&TriOwner> = Vec::new();
        let mut sheet_owners: Vec<&TriOwner> = Vec::new();
        let mut imprint_owners: Vec<&TriOwner> = Vec::new();
        for o in &tri.owners {
            if o.is_sheet {
                sheet_owners.push(o);
            } else if o.imprint_idx.is_some() {
                imprint_owners.push(o);
            } else if o.solid_idx < n_vol_prims {
                vol_owners.push(o);
            }
        }

        // Evaluate base membership bits for all non-owner volumetric solids containing `c`.
        cand_solids.clear();
        solid_bvh.query_point(c, pad, |id| cand_solids.push(id as usize));
        touched_solids.clear();

        for &sid in &cand_solids {
            if vol_owners.iter().any(|o| o.solid_idx == sid) {
                continue;
            }
            let d_margin = solid_deltas.get(&sid).copied().unwrap_or(1e-6 * diag);
            let inside = if is_flat_solid[sid] {
                all_prims[sid].sdf(c) < 0.0
            } else {
                let sd = all_prims[sid].sdf(c);
                if sd.abs() > 4.0 * d_margin {
                    sd < 0.0
                } else if let Some(sm) = solid_meshes.get(&sid) {
                    sm.contains_point(c, diag)
                } else {
                    sd < 0.0
                }
            };
            if inside {
                base_bits[sid] = true;
                neg_bits[sid] = true;
                pos_bits[sid] = true;
                touched_solids.push(sid);
            }
        }

        // Apply exact combinatorial owner flips for volumetric owners:
        // If owner's outward normal aligns with tri normal (`orient > 0`), then `-n` is INSIDE (`true`) and `+n` is OUTSIDE (`false`).
        // If opposite (`orient < 0`), then `-n` is OUTSIDE (`false`) and `+n` is INSIDE (`true`).
        for o in &vol_owners {
            let sid = o.solid_idx;
            neg_bits[sid] = o.orient > 0;
            pos_bits[sid] = o.orient < 0;
            touched_solids.push(sid);
        }

        let reg_neg = eval_region_painter(regions, &|i| i < n_vol_prims && neg_bits[i]);
        let reg_pos = eval_region_painter(regions, &|i| i < n_vol_prims && pos_bits[i]);

        // Evaluate active imprint owners BEFORE clearing `neg_bits` / `pos_bits`.
        let mut active_imprints: Vec<(usize, &TriOwner)> = Vec::new();
        if !imprint_owners.is_empty() && (reg_neg.is_some() || reg_pos.is_some()) {
            let mut by_imp: BTreeMap<usize, Vec<&TriOwner>> = BTreeMap::new();
            for &o in &imprint_owners {
                if let Some(ii) = o.imprint_idx {
                    by_imp.entry(ii).or_default().push(o);
                }
            }
            for (imp_idx, imp_os) in by_imp {
                let imp = &imprints[imp_idx];
                let in_target = imp.target.eval(&|sid| sid < n_vol_prims && (neg_bits[sid] || pos_bits[sid]));
                if !in_target {
                    continue;
                }
                let ev = &imprint_eval[imp_idx];
                let active_tool = if imp.tool_is_lamina {
                    imp.tool.eval(&|lidx| {
                        if lidx >= n_vol_prims {
                            return false;
                        }
                        if let Some(&(_, syn_id)) = ev.leaf_solid_ids.iter().find(|&&(lp, _)| lp == lidx) {
                            if imp_os.iter().any(|o| o.solid_idx == syn_id) {
                                return true;
                            }
                        }
                        eval_sheet_prim_2d(&all_prims[lidx], c)
                    })
                } else {
                    let tool_bit = |lidx: usize, want_pos: bool| -> bool {
                        if lidx >= n_vol_prims {
                            return false;
                        }
                        if let Some(&(_, syn_id)) = ev.leaf_solid_ids.iter().find(|&&(lp, _)| lp == lidx) {
                            if let Some(o) = imp_os.iter().find(|o| o.solid_idx == syn_id) {
                                return if want_pos { o.orient < 0 } else { o.orient > 0 };
                            }
                        }
                        if let Some(sm) = imprint_solid_meshes.get(&lidx) {
                            let sd = all_prims[lidx].sdf(c);
                            let d_margin = solid_deltas.get(&lidx).copied().unwrap_or(1e-6 * diag);
                            if sd.abs() > 4.0 * d_margin {
                                sd < 0.0
                            } else {
                                sm.contains_point(c, diag)
                            }
                        } else {
                            all_prims[lidx].sdf(c) < 0.0
                        }
                    };
                    imp.tool.eval(&|lidx| tool_bit(lidx, false)) != imp.tool.eval(&|lidx| tool_bit(lidx, true))
                };
                if active_tool {
                    active_imprints.push((imp_idx, imp_os[0]));
                }
            }
        }

        // Reset bit arrays cleanly for next triangle (O(|touched|)).
        for &sid in &touched_solids {
            base_bits[sid] = false;
            neg_bits[sid] = false;
            pos_bits[sid] = false;
        }

        // Evaluate embedded sheet owners first so an interface sheet replaces the plain volumetric interface face.
        let mut emitted_interface_sheet = false;
        if !sheet_owners.is_empty() && (reg_neg.is_some() || reg_pos.is_some()) {
            // Group sheet owners by sheet_idx (in case multiple leaf shapes of one sheet overlap).
            let mut active_sheets: BTreeMap<usize, &TriOwner> = BTreeMap::new();
            for o in &sheet_owners {
                if let Some(si) = o.sheet_idx {
                    active_sheets.entry(si).or_insert(*o);
                }
            }
            let mut active_list: Vec<(usize, &TriOwner)> = Vec::new();
            for (si, owner) in active_sheets {
                let sh = &sheets[si];
                let ev = &sheet_eval[si];
                let sh_prims: &[Prim3] = if ev.use_main_prims { all_prims } else { &sh.prims };
                let active = sh.expr.eval(&|pidx| {
                    if pidx >= sh_prims.len() {
                        return false;
                    }
                    // If this triangle is owned by this exact sheet leaf, it's strictly inside it!
                    if let Some(&(_, syn_id)) = ev.leaf_solid_ids.iter().find(|&&(lp, _)| lp == pidx) {
                        if sheet_owners.iter().any(|o| o.solid_idx == syn_id) {
                            return true;
                        }
                    }
                    eval_sheet_prim_2d(&sh_prims[pidx], c)
                });
                if active {
                    active_list.push((si, owner));
                }
            }
            if reg_neg != reg_pos {
                // Coplanar on a volumetric interface: emit the highest-precedence sheet replacing the plain interface face.
                if let Some((si, owner)) = active_list.into_iter().next_back() {
                    kept.push(KeptTri {
                        v: tri.v,
                        surface_id: owner.surface_id,
                        region_neg: reg_neg,
                        region_pos: reg_pos,
                        is_sheet: true,
                        sheet_idx: Some(si),
                        imprint_idx: None,
                        prov: owner.prov.clone(),
                    });
                    emitted_interface_sheet = true;
                }
            } else {
                for (si, owner) in active_list {
                    kept.push(KeptTri {
                        v: tri.v,
                        surface_id: owner.surface_id,
                        region_neg: reg_neg,
                        region_pos: reg_pos,
                        is_sheet: true,
                        sheet_idx: Some(si),
                        imprint_idx: None,
                        prov: owner.prov.clone(),
                    });
                }
            }
        }

        // Emit active non-destructive imprints (either replacing an outer boundary patch or adding an internal baffle).
        let mut emitted_interface_imprint = false;
        if !active_imprints.is_empty() {
            if reg_neg != reg_pos {
                if !emitted_interface_sheet {
                    if let Some((imp_idx, owner)) = active_imprints.into_iter().next_back() {
                        kept.push(KeptTri {
                            v: tri.v,
                            surface_id: owner.surface_id,
                            region_neg: reg_neg,
                            region_pos: reg_pos,
                            is_sheet: false,
                            sheet_idx: None,
                            imprint_idx: Some(imp_idx),
                            prov: owner.prov.clone(),
                        });
                        emitted_interface_imprint = true;
                    }
                }
            } else {
                for (imp_idx, owner) in active_imprints {
                    kept.push(KeptTri {
                        v: tri.v,
                        surface_id: owner.surface_id,
                        region_neg: reg_neg,
                        region_pos: reg_pos,
                        is_sheet: false,
                        sheet_idx: None,
                        imprint_idx: Some(imp_idx),
                        prov: owner.prov.clone(),
                    });
                }
            }
        }

        // Emit plain volumetric boundary triangle if sides differ, at least one side is material,
        // and no coplanar interface sheet/imprint already replaced it.
        if !emitted_interface_sheet
            && !emitted_interface_imprint
            && !vol_owners.is_empty()
            && reg_neg != reg_pos
            && (reg_neg.is_some() || reg_pos.is_some())
        {
            // Choose deterministic canonical primary volumetric owner.
            let primary = vol_owners.iter().min_by_key(|o| (o.solid_idx, o.surface_id)).copied().unwrap();
            // Triangle normal already points from `reg_neg` (`first`) toward `reg_pos` (`second`)!
            kept.push(KeptTri {
                v: tri.v,
                surface_id: primary.surface_id,
                region_neg: reg_neg,
                region_pos: reg_pos,
                is_sheet: false,
                sheet_idx: None,
                imprint_idx: None,
                prov: primary.prov.clone(),
            });
        }
    }

    kept
}

// ============================================================================
// Analytic Vertex Snapping (Surface3, Tier-1 Curve3, 3-Surface Corners)
// ============================================================================

fn snap_vertices_analytic(
    verts: &mut [V3],
    kept_tris: &[KeptTri],
    surfaces: &[Arc<dyn Surface3>],
    ssi_curves: &BTreeMap<(SurfaceId, SurfaceId), Vec<CreaseGeom>>,
    delta: f64,
    tol: f64,
    diag: f64,
) -> BTreeMap<u32, V3> {
    let nv = verts.len();
    let mut vert_surfs: Vec<BTreeSet<SurfaceId>> = vec![BTreeSet::new(); nv];
    let mut vert_tris: Vec<Vec<usize>> = vec![Vec::new(); nv];

    for (ti, t) in kept_tris.iter().enumerate() {
        for &v in &t.v {
            vert_surfs[v as usize].insert(t.surface_id);
            vert_tris[v as usize].push(ti);
        }
    }

    // Build edge adjacency among crease vertices for 2-surface Newton polyline seeding.
    let mut crease_adj: BTreeMap<(SurfaceId, SurfaceId, u32), Vec<u32>> = BTreeMap::new();
    let mut edge_surfs: BTreeMap<(u32, u32), BTreeSet<SurfaceId>> = BTreeMap::new();
    for t in kept_tris {
        for (a, b) in [(t.v[0], t.v[1]), (t.v[1], t.v[2]), (t.v[2], t.v[0])] {
            let key = if a < b { (a, b) } else { (b, a) };
            edge_surfs.entry(key).or_default().insert(t.surface_id);
        }
    }
    for (&(a, b), ss) in &edge_surfs {
        if ss.len() == 2 {
            let mut it = ss.iter().copied();
            let s0 = it.next().unwrap();
            let s1 = it.next().unwrap();
            crease_adj.entry((s0, s1, a)).or_default().push(b);
            crease_adj.entry((s0, s1, b)).or_default().push(a);
        }
    }

    let max_move = (8.0 * delta).max(1e-6 * diag);
    let mut corners: BTreeMap<u32, V3> = BTreeMap::new();
    let mut proposed: Vec<V3> = verts.to_vec();
    let mut moved = vec![false; nv];
    let mut is_corner_flag = vec![false; nv];

    for vi in 0..nv {
        if vert_tris[vi].is_empty() {
            continue;
        }
        let sids: Vec<SurfaceId> = vert_surfs[vi].iter().copied().collect();
        let p_old = verts[vi];

        // Deduplicate geometrically coincident planes at `p_old`.
        let mut distinct: Vec<SurfaceId> = Vec::with_capacity(sids.len());
        for sid in sids {
            let surf = &surfaces[sid.0 as usize];
            let dup = distinct.iter().any(|&osid| {
                let osurf = &surfaces[osid.0 as usize];
                if surf.kind_name() == "plane" && osurf.kind_name() == "plane" {
                    let n1 = surf.normal(p_old);
                    let n2 = osurf.normal(p_old);
                    norm3(cross3(n1, n2)) < 1e-8
                        && (surf.signed_distance(p_old).abs() < 1e-6 * diag)
                        && (osurf.signed_distance(p_old).abs() < 1e-6 * diag)
                } else {
                    false
                }
            });
            if !dup {
                distinct.push(sid);
            }
        }

        let candidate: Option<(V3, bool)> = match distinct.len() {
            0 => None,
            1 => {
                let hit = surfaces[distinct[0].0 as usize].project(p_old);
                Some((hit.p, false))
            }
            2 => {
                let (s0, s1) =
                    if distinct[0] < distinct[1] { (distinct[0], distinct[1]) } else { (distinct[1], distinct[0]) };
                if let Some(curves) = ssi_curves.get(&(s0, s1)) {
                    let best = curves.iter().map(|c| c.project(p_old)).min_by(|a, b| a.dist.total_cmp(&b.dist));
                    best.map(|h| (h.p, false))
                } else {
                    let sa = surfaces[s0.0 as usize].as_ref();
                    let sb = surfaces[s1.0 as usize].as_ref();
                    let poly = if let Some(nbs) = crease_adj.get(&(s0, s1, vi as u32)) {
                        if nbs.len() >= 2 {
                            vec![verts[nbs[0] as usize], p_old, verts[nbs[1] as usize]]
                        } else if nbs.len() == 1 {
                            vec![verts[nbs[0] as usize], p_old]
                        } else {
                            vec![p_old]
                        }
                    } else {
                        vec![p_old]
                    };
                    if poly.len() >= 2 {
                        let hit = project_transverse_pair(sa, sb, &poly, p_old);
                        Some((hit.p, false))
                    } else {
                        None
                    }
                }
            }
            _ => {
                // Pick the 3 most transverse surfaces (largest |det([n_a, n_b, n_c])|).
                let mut best_triple: Option<(f64, SurfaceId, SurfaceId, SurfaceId)> = None;
                for i in 0..distinct.len() {
                    let na = surfaces[distinct[i].0 as usize].normal(p_old);
                    for j in (i + 1)..distinct.len() {
                        let nb = surfaces[distinct[j].0 as usize].normal(p_old);
                        let cab = cross3(na, nb);
                        for k in (j + 1)..distinct.len() {
                            let nc = surfaces[distinct[k].0 as usize].normal(p_old);
                            let det = dot3(cab, nc).abs();
                            if best_triple.is_none_or(|b| det > b.0) {
                                best_triple = Some((det, distinct[i], distinct[j], distinct[k]));
                            }
                        }
                    }
                }
                if let Some((det, sa, sb, sc)) = best_triple {
                    if det > 1e-6 {
                        snap_three_surface_corner(
                            surfaces[sa.0 as usize].as_ref(),
                            surfaces[sb.0 as usize].as_ref(),
                            surfaces[sc.0 as usize].as_ref(),
                            p_old,
                            tol.max(delta),
                        )
                        .map(|q| (q, true))
                    } else {
                        None
                    }
                } else {
                    None
                }
            }
        };

        if let Some((p_new, is_corner)) = candidate {
            if p_new.iter().all(|x| x.is_finite()) && norm3(sub3(p_new, p_old)) <= max_move {
                let on_all_planes = vert_tris[vi].iter().all(|&ti| {
                    let surf = &surfaces[kept_tris[ti].surface_id.0 as usize];
                    surf.kind_name() != "plane" || surf.signed_distance(p_new).abs() <= 1e-9 * diag
                });
                if on_all_planes {
                    proposed[vi] = p_new;
                    moved[vi] = true;
                    is_corner_flag[vi] = is_corner;
                }
            }
        }
    }

    // Batch validate all triangles under `proposed`; only roll back vertices of any triangle
    // that actually becomes degenerate or flips orientation on its analytic surface.
    let area_min = 1e-24 * diag * diag;
    for _ in 0..8 {
        let mut rolled_back = false;
        for t in kept_tris {
            if !moved[t.v[0] as usize] && !moved[t.v[1] as usize] && !moved[t.v[2] as usize] {
                continue;
            }
            let o0 = verts[t.v[0] as usize];
            let o1 = verts[t.v[1] as usize];
            let o2 = verts[t.v[2] as usize];
            let p0 = proposed[t.v[0] as usize];
            let p1 = proposed[t.v[1] as usize];
            let p2 = proposed[t.v[2] as usize];
            let n_old = cross3(sub3(o1, o0), sub3(o2, o0));
            let n_new = cross3(sub3(p1, p0), sub3(p2, p0));
            let a_new = norm3(n_new);
            let surf = &surfaces[t.surface_id.0 as usize];
            let bad = if a_new <= area_min {
                true
            } else if surf.kind_name() == "plane" {
                dot3(n_old, n_new) <= 0.0
            } else {
                // On curved surfaces, compare against the true analytic surface normal at the triangle's centroid
                // (un-snapped chord slivers near a cut plane can tilt heavily before snapping onto the true surface).
                let c_new = mul3(add3(add3(p0, p1), p2), 1.0 / 3.0);
                let sn = surf.normal(c_new);
                let expected_sign = if dot3(n_old, sn) >= 0.0 { 1.0 } else { -1.0 };
                dot3(n_new, sn) * expected_sign <= 0.0 && dot3(n_old, n_new) <= 0.0
            };
            if bad {
                for &vi in &t.v {
                    if moved[vi as usize] {
                        proposed[vi as usize] = verts[vi as usize];
                        moved[vi as usize] = false;
                        is_corner_flag[vi as usize] = false;
                        rolled_back = true;
                    }
                }
            }
        }
        if !rolled_back {
            break;
        }
    }

    for vi in 0..nv {
        if moved[vi] {
            verts[vi] = proposed[vi];
            if is_corner_flag[vi] {
                corners.insert(vi as u32, proposed[vi]);
            }
        }
    }

    corners
}

// ============================================================================
// Combinatorial Sliver Cleanup (Non-Crease Obtuse Flips)
// ============================================================================

fn cleanup_slivers(
    verts: &mut [V3],
    kept_tris: &mut [KeptTri],
    surfaces: &[Arc<dyn Surface3>],
    _corners: &BTreeMap<u32, V3>,
    diag: f64,
) {
    // Flip non-crease interior edges opposite near-180° obtuse angles to prevent needle triangles.
    let area_min = 1e-24 * diag * diag;
    let canon = |a: u32, b: u32| if a < b { (a, b) } else { (b, a) };

    for _pass in 0..4 {
        let mut edge_inc: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
        for (ti, t) in kept_tris.iter().enumerate() {
            for (a, b) in [(t.v[0], t.v[1]), (t.v[1], t.v[2]), (t.v[2], t.v[0])] {
                edge_inc.entry(canon(a, b)).or_default().push(ti);
            }
        }
        let mut flipped_any = false;
        let mut dirty = vec![false; kept_tris.len()];

        for (&(ea, eb), inc) in &edge_inc {
            if inc.len() != 2 {
                continue;
            }
            let (i0, i1) = (inc[0], inc[1]);
            if dirty[i0] || dirty[i1] {
                continue;
            }
            let t0 = &kept_tris[i0];
            let t1 = &kept_tris[i1];
            if t0.surface_id != t1.surface_id
                || t0.region_neg != t1.region_neg
                || t0.region_pos != t1.region_pos
                || t0.is_sheet != t1.is_sheet
                || t0.imprint_idx != t1.imprint_idx
            {
                continue;
            }
            let find_dir = |t: &KeptTri| -> Option<(u32, u32, u32)> {
                for k in 0..3 {
                    let x = t.v[k];
                    let y = t.v[(k + 1) % 3];
                    let z = t.v[(k + 2) % 3];
                    if canon(x, y) == (ea, eb) {
                        return Some((x, y, z));
                    }
                }
                None
            };
            let (Some((u, v, c)), Some((u2, v2, d))) = (find_dir(t0), find_dir(t1)) else {
                continue;
            };
            if !(u2 == v && v2 == u) || c == d {
                continue;
            }
            // Only flip if one of the two triangles has an extreme obtuse angle (> 178°) opposite (u, v).
            let cos_angle = |apex: u32, p: u32, q: u32| -> f64 {
                let d1 = sub3(verts[p as usize], verts[apex as usize]);
                let d2 = sub3(verts[q as usize], verts[apex as usize]);
                let den = norm3(d1) * norm3(d2);
                if den > 0.0 {
                    dot3(d1, d2) / den
                } else {
                    1.0
                }
            };
            let is_plane = surfaces[t0.surface_id.0 as usize].kind_name() == "plane";
            let min_cos_before = cos_angle(c, u, v).min(cos_angle(d, u, v));
            let cos_thresh = if is_plane { -0.99 } else { -0.9994 };
            if min_cos_before > cos_thresh {
                continue;
            }
            let cr0_old =
                cross3(sub3(verts[v as usize], verts[u as usize]), sub3(verts[c as usize], verts[u as usize]));
            let cr1_old =
                cross3(sub3(verts[u as usize], verts[v as usize]), sub3(verts[d as usize], verts[v as usize]));
            let a0_old = norm3(cr0_old);
            let a1_old = norm3(cr1_old);
            let n_ref = if a0_old >= a1_old { unit3(cr0_old) } else { unit3(cr1_old) };
            if !is_plane && (a0_old <= area_min || a1_old <= area_min || dot3(unit3(cr0_old), unit3(cr1_old)) < 0.999) {
                continue;
            }
            let cr_a = cross3(sub3(verts[u as usize], verts[c as usize]), sub3(verts[d as usize], verts[c as usize]));
            let cr_b = cross3(sub3(verts[v as usize], verts[d as usize]), sub3(verts[c as usize], verts[d as usize]));
            let a_a = 0.5 * norm3(cr_a);
            let a_b = 0.5 * norm3(cr_b);
            if a_a <= area_min || a_b <= area_min {
                continue;
            }
            if dot3(unit3(cr_a), n_ref) < 0.99 || dot3(unit3(cr_b), n_ref) < 0.99 {
                continue;
            }
            let min_cos_after = cos_angle(u, c, d).min(cos_angle(v, c, d));
            if min_cos_after <= min_cos_before + 1e-4 {
                continue;
            }
            // Also check new edge (c, d) isn't already present in the mesh.
            if edge_inc.contains_key(&canon(c, d)) {
                continue;
            }
            kept_tris[i0].v = [c, u, d];
            kept_tris[i1].v = [d, v, c];
            dirty[i0] = true;
            dirty[i1] = true;
            flipped_any = true;
        }
        if !flipped_any {
            break;
        }
    }
}

// ============================================================================
// OutwardPml Boundary Snapping & Logical Face / Crease / Complex3 Assembly
// ============================================================================

/// Snaps outer boundary vertices onto exact analytic `Plane3` / `Cylinder3` / `Sphere3` surfaces (`< 1e-12`)
/// when `outward_pmls` are present on the scene.
fn snap_outward_pml_outer_vertices(
    verts: &mut [V3],
    kept_tris: &[KeptTri],
    outward_pmls: &[OutwardPmlSpec],
    axis: usize,
    delta: f64,
    diag: f64,
) {
    let mut is_outer_vert = vec![false; verts.len()];
    let mut vert_tris: Vec<Vec<usize>> = vec![Vec::new(); verts.len()];
    for (ti, t) in kept_tris.iter().enumerate() {
        let is_outer = !t.is_sheet && (t.region_neg.is_none() != t.region_pos.is_none());
        for &vi in &t.v {
            if is_outer {
                is_outer_vert[vi as usize] = true;
            }
            vert_tris[vi as usize].push(ti);
        }
    }

    let perm = crate::scene::axis_perm(axis);
    let to_world_vec = |v: V3| -> V3 {
        let mut o = [0.0; 3];
        for i in 0..3 {
            o[perm[i]] = v[i];
        }
        o
    };
    let to_world_box = |b: Aabb| -> Aabb {
        if b.is_empty() {
            return b;
        }
        let (lo, hi) = (to_world_vec(b.lo), to_world_vec(b.hi));
        Aabb::new(
            [lo[0].min(hi[0]), lo[1].min(hi[1]), lo[2].min(hi[2])],
            [lo[0].max(hi[0]), lo[1].max(hi[1]), lo[2].max(hi[2])],
        )
    };

    let curved_eps = (4.0 * delta).max(1e-6 * diag);
    let plane_eps = (1e-6 * diag).max(1e-30);
    let area_min = 1e-24 * diag * diag;

    let mut proposed = verts.to_vec();
    let mut moved = vec![false; verts.len()];

    for (vi, &outer) in is_outer_vert.iter().enumerate() {
        if !outer {
            continue;
        }
        let mut p = verts[vi];
        let mut changed = false;
        for spec in outward_pmls {
            let world_center = to_world_vec(spec.center);
            let world_win = to_world_box(spec.window);
            if spec.coord == PmlCoordKind::Spherical && spec.curved_outer && spec.r_in > 0.0 {
                let d = sub3(p, world_center);
                let rho = norm3(d);
                if rho > 1e-30 && (rho - spec.r_in).abs() <= curved_eps {
                    p = add3(world_center, mul3(d, spec.r_in / rho));
                    changed = true;
                }
            } else if spec.coord == PmlCoordKind::Cylindrical && spec.curved_outer && spec.r_in > 0.0 {
                let ax_w = unit3(to_world_vec(spec.axis));
                let ax_dir = if norm3(ax_w) > 0.5 {
                    ax_w
                } else {
                    let mut fallback = [0.0; 3];
                    fallback[axis.min(2)] = 1.0;
                    fallback
                };
                let rel = sub3(p, world_center);
                let z_proj = dot3(rel, ax_dir);
                let radial = sub3(rel, mul3(ax_dir, z_proj));
                let rho = norm3(radial);
                if rho > 1e-30 && (rho - spec.r_in).abs() <= curved_eps {
                    p = add3(add3(world_center, mul3(ax_dir, z_proj)), mul3(radial, spec.r_in / rho));
                    changed = true;
                }
                let ax_idx = axis.min(2);
                for &z_cap in &spec.z_range {
                    if z_cap.is_finite() && (p[ax_idx] - z_cap).abs() <= plane_eps {
                        p[ax_idx] = z_cap;
                        changed = true;
                    }
                }
            } else if !world_win.is_empty() {
                for ((coord, &lo_a), &hi_a) in p.iter_mut().zip(&world_win.lo).zip(&world_win.hi) {
                    if (*coord - lo_a).abs() <= plane_eps {
                        *coord = lo_a;
                        changed = true;
                    } else if (*coord - hi_a).abs() <= plane_eps {
                        *coord = hi_a;
                        changed = true;
                    }
                }
            }
        }
        if changed && p.iter().all(|x| x.is_finite()) {
            proposed[vi] = p;
            moved[vi] = true;
        }
    }

    // Validate no incident triangle degenerates or flips.
    for t in kept_tris {
        if !moved[t.v[0] as usize] && !moved[t.v[1] as usize] && !moved[t.v[2] as usize] {
            continue;
        }
        let n_old = cross3(
            sub3(verts[t.v[1] as usize], verts[t.v[0] as usize]),
            sub3(verts[t.v[2] as usize], verts[t.v[0] as usize]),
        );
        let n_new = cross3(
            sub3(proposed[t.v[1] as usize], proposed[t.v[0] as usize]),
            sub3(proposed[t.v[2] as usize], proposed[t.v[0] as usize]),
        );
        if norm3(n_new) <= area_min || dot3(n_old, n_new) <= 0.0 {
            for &vi in &t.v {
                proposed[vi as usize] = verts[vi as usize];
                moved[vi as usize] = false;
            }
        }
    }
    for vi in 0..verts.len() {
        if moved[vi] {
            verts[vi] = proposed[vi];
        }
    }
    let _ = vert_tris;
}

/// Reconstructs an exact `Circle3` `CreaseGeom::Analytic` for coaxial/orthogonal rim pairs or sphere/cylinder seams.
fn fit_exact_circular_crease(
    sa: &Arc<dyn Surface3>,
    sb: &Arc<dyn Surface3>,
    pts_init: &[V3],
    chain_verts: &mut Vec<u32>,
    plc_verts: &[V3],
    end_guard: f64,
    diag: f64,
) -> Option<CreaseGeom> {
    if pts_init.len() < 3 {
        return None;
    }
    let p_mid = pts_init[pts_init.len() / 2];
    let circle: Option<Circle3> = (|| {
        let a_any = sa.as_any();
        let b_any = sb.as_any();
        let pair_pl = match (a_any.downcast_ref::<Plane3>(), b_any) {
            (Some(pl), other) => Some((pl, other)),
            (None, _) => b_any.downcast_ref::<Plane3>().map(|pl| (pl, a_any)),
        };
        if let Some((pl, other)) = pair_pl {
            if let Some(cyl) = other.downcast_ref::<Cylinder3>() {
                if cyl.is_circular() {
                    let ax = unit3(cyl.pose.axes[2]);
                    let d = dot3(ax, pl.n);
                    if d.abs() >= 1.0 - 1e-6 {
                        let t = (pl.d - dot3(pl.n, cyl.pose.origin)) / d;
                        let center = add3(cyl.pose.origin, mul3(ax, t));
                        let r = cyl.pose.scale * cyl.rx;
                        return Some(Circle3::new(center, pl.u, pl.v, r));
                    }
                }
            }
            if let Some(cone) = other.downcast_ref::<Cone3>() {
                let ax = unit3(cone.pose.axes[2]);
                let d = dot3(ax, pl.n);
                if d.abs() >= 1.0 - 1e-6 {
                    let t = (pl.d - dot3(pl.n, cone.pose.origin)) / d;
                    let center = add3(cone.pose.origin, mul3(ax, t));
                    let r = norm3(sub3(p_mid, center));
                    if r > 1e-12 * diag {
                        return Some(Circle3::new(center, pl.u, pl.v, r));
                    }
                }
            }
            if let Some(tor) = other.downcast_ref::<Torus3>() {
                let ax = unit3(tor.pose.axes[2]);
                let d = dot3(ax, pl.n);
                if d.abs() >= 1.0 - 1e-6 {
                    let t = (pl.d - dot3(pl.n, tor.pose.origin)) / d;
                    let center = add3(tor.pose.origin, mul3(ax, t));
                    let r = norm3(sub3(p_mid, center));
                    if r > 1e-12 * diag {
                        return Some(Circle3::new(center, pl.u, pl.v, r));
                    }
                }
            }
            if let Some(sph) = other.downcast_ref::<Sphere3>() {
                let h = pl.d - dot3(pl.n, sph.center);
                let r2 = sph.r * sph.r - h * h;
                if r2 > 1e-24 * diag * diag {
                    let center = add3(sph.center, mul3(pl.n, h));
                    return Some(Circle3::new(center, pl.u, pl.v, r2.sqrt()));
                }
            }
        }
        let pair_cyl_tor = match (a_any.downcast_ref::<Cylinder3>(), b_any.downcast_ref::<Torus3>()) {
            (Some(c), Some(t)) => Some((c, t)),
            _ => match (b_any.downcast_ref::<Cylinder3>(), a_any.downcast_ref::<Torus3>()) {
                (Some(c), Some(t)) => Some((c, t)),
                _ => None,
            },
        };
        if let Some((cyl, tor)) = pair_cyl_tor {
            let ac = unit3(cyl.pose.axes[2]);
            let at = unit3(tor.pose.axes[2]);
            if cyl.is_circular() && dot3(ac, at).abs() >= 1.0 - 1e-6 {
                let rel = sub3(tor.pose.origin, cyl.pose.origin);
                if norm3(sub3(rel, mul3(ac, dot3(rel, ac)))) <= 1e-6 * diag {
                    let z = dot3(sub3(p_mid, cyl.pose.origin), ac);
                    let center = add3(cyl.pose.origin, mul3(ac, z));
                    let r = cyl.pose.scale * cyl.rx;
                    return Some(Circle3::new(center, cyl.pose.axes[0], cyl.pose.axes[1], r));
                }
            }
        }
        let pair_cyl_sph = match (a_any.downcast_ref::<Cylinder3>(), b_any.downcast_ref::<Sphere3>()) {
            (Some(c), Some(s)) => Some((c, s)),
            _ => match (b_any.downcast_ref::<Cylinder3>(), a_any.downcast_ref::<Sphere3>()) {
                (Some(c), Some(s)) => Some((c, s)),
                _ => None,
            },
        };
        if let Some((cyl, sph)) = pair_cyl_sph {
            let ac = unit3(cyl.pose.axes[2]);
            let rel = sub3(sph.center, cyl.pose.origin);
            let axis_pt = add3(cyl.pose.origin, mul3(ac, dot3(rel, ac)));
            if cyl.is_circular() && norm3(sub3(sph.center, axis_pt)) <= 1e-6 * diag {
                let rc = cyl.pose.scale * cyl.rx;
                let rs = sph.r;
                if rs >= rc - 1e-6 * diag {
                    let dz = (rs * rs - rc * rc).max(0.0).sqrt();
                    let sgn = if dot3(sub3(p_mid, sph.center), ac) >= 0.0 { 1.0 } else { -1.0 };
                    let center = add3(sph.center, mul3(ac, sgn * dz));
                    return Some(Circle3::new(center, cyl.pose.axes[0], cyl.pose.axes[1], rc));
                }
            }
        }
        None
    })();
    let circle = circle?;

    let tau = std::f64::consts::TAU;
    let curve: Arc<dyn crate::curve3::Curve3> = Arc::new(circle);
    let fit_tol = 1e-5 * diag;
    if pts_init.iter().any(|&pt| curve.project(pt, (0.0, tau)).dist > fit_tol) {
        return None;
    }
    let mut th = curve.project(pts_init[0], (0.0, tau)).t.rem_euclid(tau);
    let th_start = th;
    for &pt in &pts_init[1..] {
        let tk = curve.project(pt, (0.0, tau)).t.rem_euclid(tau);
        let mut d = (tk - th).rem_euclid(tau);
        if d > PI {
            d -= tau;
        }
        th += d;
    }
    let endpoints_ok = |cr: &CreaseGeom, cverts: &[u32]| -> bool {
        let a = plc_verts[cverts[0] as usize];
        let b = plc_verts[*cverts.last().unwrap() as usize];
        let (ea, eb) = cr.endpoints();
        norm3(sub3(ea, a)) <= end_guard && norm3(sub3(eb, b)) <= end_guard
    };
    if th >= th_start {
        let cr = CreaseGeom::Analytic { curve: curve.clone(), t0: th_start, t1: th };
        if endpoints_ok(&cr, chain_verts) {
            return Some(cr);
        }
    } else {
        let mut rev = chain_verts.clone();
        rev.reverse();
        let cr = CreaseGeom::Analytic { curve, t0: th, t1: th_start };
        if endpoints_ok(&cr, &rev) {
            *chain_verts = rev;
            return Some(cr);
        }
    }
    None
}

/// Builds an oriented `CreaseGeom` for an open 1-manifold crease vertex chain `chain_verts` (`len >= 2`),
/// flipping `chain_verts` in-place when needed so `CreaseGeom::Analytic` always has `t0 <= t1`
/// with `eval(0.0) == verts[chain_verts[0]]` and `eval(1.0) == verts[*chain_verts.last()]`.
fn build_crease_geom_for_chain(
    chain_verts: &mut Vec<u32>,
    plc_verts: &[V3],
    fset: &[FaceId],
    face_surface: &[Option<SurfaceId>],
    surfaces: &[Arc<dyn Surface3>],
    ssi_curves: &BTreeMap<(SurfaceId, SurfaceId), Vec<CreaseGeom>>,
    (delta, diag): (f64, f64),
) -> CreaseGeom {
    let pts_init: Vec<V3> = chain_verts.iter().map(|&vi| plc_verts[vi as usize]).collect();
    let p_mid = pts_init[pts_init.len() / 2];

    // Collect distinct non-coincident SurfaceIds incident to `fset`.
    let mut raw_sids: BTreeSet<SurfaceId> = BTreeSet::new();
    for &fid in fset {
        if let Some(Some(sid)) = face_surface.get(fid.0 as usize) {
            raw_sids.insert(*sid);
        }
    }
    let mut distinct: Vec<SurfaceId> = Vec::with_capacity(raw_sids.len());
    for sid in raw_sids {
        let surf = &surfaces[sid.0 as usize];
        let dup = distinct.iter().any(|&osid| {
            let osurf = &surfaces[osid.0 as usize];
            if surf.kind_name() == "plane" && osurf.kind_name() == "plane" {
                let n1 = surf.normal(p_mid);
                let n2 = osurf.normal(p_mid);
                norm3(cross3(n1, n2)) < 1e-8
                    && surf.signed_distance(p_mid).abs() < 1e-6 * diag
                    && osurf.signed_distance(p_mid).abs() < 1e-6 * diag
            } else {
                false
            }
        });
        if !dup {
            distinct.push(sid);
        }
    }

    let end_guard = (1.14e-7 * diag).max(1e-30);
    let endpoints_match = |cr: &CreaseGeom, cverts: &[u32]| -> bool {
        let a = plc_verts[cverts[0] as usize];
        let b = plc_verts[*cverts.last().unwrap() as usize];
        let (ea, eb) = cr.endpoints();
        norm3(sub3(ea, a)) <= end_guard && norm3(sub3(eb, b)) <= end_guard
    };

    let match_tol = (8.0 * delta).max(1e-5 * diag);
    if distinct.len() == 2 {
        let (s0, s1) = if distinct[0] < distinct[1] { (distinct[0], distinct[1]) } else { (distinct[1], distinct[0]) };
        if let Some(cands) = ssi_curves.get(&(s0, s1)) {
            let mut best_cand: Option<(f64, &CreaseGeom)> = None;
            for cand in cands {
                let worst = pts_init.iter().map(|&pt| cand.project(pt).dist).fold(0.0_f64, f64::max);
                if worst <= match_tol && best_cand.is_none_or(|b| worst < b.0) {
                    best_cand = Some((worst, cand));
                }
            }
            if let Some((_, CreaseGeom::Analytic { curve, t0: c_t0, t1: c_t1 })) = best_cand {
                let kind = curve.kind_name();
                if kind == "circle" || kind == "ellipse" {
                    let mut th = curve.project(pts_init[0], (0.0, TAU)).t.rem_euclid(TAU);
                    let th_start = th;
                    for &pt in &pts_init[1..] {
                        let tk = curve.project(pt, (0.0, TAU)).t.rem_euclid(TAU);
                        let mut d = (tk - th).rem_euclid(TAU);
                        if d > PI {
                            d -= TAU;
                        }
                        th += d;
                    }
                    if th >= th_start {
                        let cr = CreaseGeom::Analytic { curve: curve.clone(), t0: th_start, t1: th };
                        if endpoints_match(&cr, chain_verts) {
                            return cr;
                        }
                    } else {
                        let mut rev = chain_verts.clone();
                        rev.reverse();
                        let cr = CreaseGeom::Analytic { curve: curve.clone(), t0: th, t1: th_start };
                        if endpoints_match(&cr, &rev) {
                            *chain_verts = rev;
                            return cr;
                        }
                    }
                } else {
                    let tr =
                        if kind == "line" { (-1e12 * diag.max(1.0), 1e12 * diag.max(1.0)) } else { (*c_t0, *c_t1) };
                    let ta = curve.project(pts_init[0], tr).t;
                    let tb = curve.project(*pts_init.last().unwrap(), tr).t;
                    if ta <= tb {
                        let cr = CreaseGeom::Analytic { curve: curve.clone(), t0: ta, t1: tb };
                        if endpoints_match(&cr, chain_verts) {
                            return cr;
                        }
                    } else {
                        let mut rev = chain_verts.clone();
                        rev.reverse();
                        let cr = CreaseGeom::Analytic { curve: curve.clone(), t0: tb, t1: ta };
                        if endpoints_match(&cr, &rev) {
                            *chain_verts = rev;
                            return cr;
                        }
                    }
                }
            }
        }
        // Check if both distinct surfaces are planes: their intersection is an exact Line3!
        if surfaces[s0.0 as usize].kind_name() == "plane" && surfaces[s1.0 as usize].kind_name() == "plane" {
            let p_a = pts_init[0];
            let p_b = *pts_init.last().unwrap();
            let d = sub3(p_b, p_a);
            let len = norm3(d);
            if len > 0.0 {
                return CreaseGeom::Analytic { curve: Arc::new(Line3::new(p_a, d)), t0: 0.0, t1: len };
            }
        }
        if let Some(cr) = fit_exact_circular_crease(
            &surfaces[s0.0 as usize],
            &surfaces[s1.0 as usize],
            &pts_init,
            chain_verts,
            plc_verts,
            end_guard,
            diag,
        ) {
            return cr;
        }
        let tp = CreaseGeom::TransversePair {
            surf_a: surfaces[s0.0 as usize].clone(),
            surf_b: surfaces[s1.0 as usize].clone(),
            polyline: pts_init.clone(),
        };
        if endpoints_match(&tp, chain_verts) {
            return tp;
        }
    }

    // Collinear segment check (e.g., straight rim of a planar sheet or multi-plane edge).
    let p_a = pts_init[0];
    let p_b = *pts_init.last().unwrap();
    let chord = sub3(p_b, p_a);
    let chord_len = norm3(chord);
    if chord_len > 1e-14 * diag {
        let dir = mul3(chord, 1.0 / chord_len);
        let collinear = pts_init[1..pts_init.len() - 1].iter().all(|&pt| {
            let rel = sub3(pt, p_a);
            norm3(sub3(rel, mul3(dir, dot3(rel, dir)))) <= 1e-9 * diag
        });
        if collinear {
            return CreaseGeom::Analytic { curve: Arc::new(Line3::new(p_a, chord)), t0: 0.0, t1: chord_len };
        }
    }

    // Planar circular arc check (e.g., free circular rim of an Op::Sheet).
    if distinct.len() == 1 && surfaces[distinct[0].0 as usize].kind_name() == "plane" && pts_init.len() >= 4 {
        let p_m = pts_init[pts_init.len() / 2];
        let v1 = sub3(p_m, p_a);
        let v2 = sub3(p_b, p_a);
        let cr = cross3(v1, v2);
        let cr2 = dot3(cr, cr);
        if cr2 > 1e-20 * diag * diag * diag * diag {
            let n_plane = mul3(cr, 1.0 / cr2.sqrt());
            let rhs1 = 0.5 * dot3(v1, v1);
            let rhs2 = 0.5 * dot3(v2, v2);
            let a11 = dot3(v1, v1);
            let a12 = dot3(v1, v2);
            let a22 = dot3(v2, v2);
            let det = a11 * a22 - a12 * a12;
            if det.abs() > 1e-12 * a11 * a22 {
                let alpha = (rhs1 * a22 - rhs2 * a12) / det;
                let beta = (a11 * rhs2 - a12 * rhs1) / det;
                let center = add3(p_a, add3(mul3(v1, alpha), mul3(v2, beta)));
                let r = norm3(sub3(p_a, center));
                if r > 1e-12 * diag && r < 1e6 * diag {
                    let all_on_circle = pts_init.iter().all(|&pt| {
                        (norm3(sub3(pt, center)) - r).abs() <= 1e-7 * diag
                            && dot3(sub3(pt, center), n_plane).abs() <= 1e-8 * diag
                    });
                    if all_on_circle {
                        let u_ax = unit3(sub3(p_a, center));
                        let mut v_ax = unit3(cross3(n_plane, u_ax));
                        if dot3(sub3(pts_init[1], p_a), v_ax) < 0.0 {
                            v_ax = mul3(v_ax, -1.0);
                        }
                        let circ = Arc::new(Circle3::new(center, u_ax, v_ax, r));
                        let mut th = 0.0_f64;
                        for &pt in &pts_init[1..] {
                            let tk = circ.project(pt, (0.0, TAU)).t.rem_euclid(TAU);
                            let mut d = (tk - th).rem_euclid(TAU);
                            if d > PI {
                                d -= TAU;
                            }
                            th += d;
                        }
                        if th > 0.0 {
                            let cr = CreaseGeom::Analytic { curve: circ, t0: 0.0, t1: th };
                            if endpoints_match(&cr, chain_verts) {
                                return cr;
                            }
                        }
                    }
                }
            }
        }
    }

    CreaseGeom::Polyline(pts_init)
}

#[allow(clippy::too_many_arguments)]
fn build_complex_from_plc(
    all_verts: &[V3],
    kept_tris: Vec<KeptTri>,
    surfaces: &[Arc<dyn Surface3>],
    ssi_curves: &BTreeMap<(SurfaceId, SurfaceId), Vec<CreaseGeom>>,
    corner_map: &BTreeMap<u32, V3>,
    eff_regions: &[RegionX],
    sheets: &[SheetSpec],
    sheet_thickness_m: &BTreeMap<String, f64>,
    sheet_etch_depth_m: &BTreeMap<String, f64>,
    naming: NameScheme,
    delta_eff: f64,
    tol: f64,
    diag: f64,
) -> GeomResult<Complex> {
    let n_scene_reg = eff_regions.len();

    // 1. Compute divergence-theorem volume and bbox per scene region.
    let mut reg_bb = vec![Aabb::EMPTY; n_scene_reg];
    for t in &kept_tris {
        if (t.is_sheet || t.imprint_idx.is_some()) && t.region_pos == t.region_neg {
            continue;
        }
        for r in [t.region_neg, t.region_pos].into_iter().flatten() {
            for &vi in &t.v {
                reg_bb[r].grow(all_verts[vi as usize]);
            }
        }
    }
    let mut reg_vol6 = vec![0.0_f64; n_scene_reg];
    for t in &kept_tris {
        if (t.is_sheet || t.imprint_idx.is_some()) && t.region_pos == t.region_neg {
            continue;
        }
        let p0 = all_verts[t.v[0] as usize];
        let p1 = all_verts[t.v[1] as usize];
        let p2 = all_verts[t.v[2] as usize];
        if let Some(r) = t.region_neg {
            let o = reg_bb[r].center();
            reg_vol6[r] += dot3(sub3(p0, o), cross3(sub3(p1, o), sub3(p2, o)));
        }
        if let Some(r) = t.region_pos {
            let o = reg_bb[r].center();
            reg_vol6[r] -= dot3(sub3(p0, o), cross3(sub3(p1, o), sub3(p2, o)));
        }
    }

    // Compact non-empty volumetric regions into final Region IDs.
    let mut scene_to_region: Vec<Option<u32>> = vec![None; n_scene_reg];
    let mut regions: Vec<Region> = Vec::new();
    let vol_eps = 1e-24 * diag * diag * diag;
    for (si, sr) in eff_regions.iter().enumerate() {
        if matches!(sr.kind, RegionKind::Hole | RegionKind::Void) {
            continue;
        }
        let vol = reg_vol6[si] / 6.0;
        if vol <= vol_eps {
            continue;
        }
        let rid = regions.len() as u32;
        scene_to_region[si] = Some(rid);
        regions.push(Region {
            name: sr.name.clone(),
            kind: sr.kind,
            feature: sr.feature,
            pinned_id: sr.pinned_id,
            scene_index: si,
            measure: vol,
            bbox: reg_bb[si],
            loops: vec![],
            parent: None,
        });
    }

    // 2. Compact vertex indices used by kept triangles (deterministic ascending order).
    let mut used_verts: BTreeSet<u32> = BTreeSet::new();
    for t in &kept_tris {
        for &vi in &t.v {
            used_verts.insert(vi);
        }
    }
    let mut old_to_new: BTreeMap<u32, u32> = BTreeMap::new();
    let mut plc_verts: Vec<V3> = Vec::with_capacity(used_verts.len());
    for old_v in used_verts {
        let nv = plc_verts.len() as u32;
        old_to_new.insert(old_v, nv);
        plc_verts.push(all_verts[old_v as usize]);
    }

    // Build remapped triangle list.
    struct FinalTri {
        v: [u32; 3],
        surface_id: SurfaceId,
        region_neg: Option<u32>,
        region_pos: Option<u32>,
        is_sheet: bool,
        sheet_idx: Option<usize>,
        imprint_idx: Option<usize>,
        prov: Prov,
    }
    let mut final_tris: Vec<FinalTri> = Vec::with_capacity(kept_tris.len());
    for t in kept_tris {
        let rneg = t.region_neg.and_then(|s| scene_to_region[s]);
        let rpos = t.region_pos.and_then(|s| scene_to_region[s]);
        if !t.is_sheet && t.imprint_idx.is_none() && rneg == rpos {
            continue;
        }
        if rneg.is_none() && rpos.is_none() {
            continue;
        }
        final_tris.push(FinalTri {
            v: [old_to_new[&t.v[0]], old_to_new[&t.v[1]], old_to_new[&t.v[2]]],
            surface_id: t.surface_id,
            region_neg: rneg,
            region_pos: rpos,
            is_sheet: t.is_sheet,
            sheet_idx: t.sheet_idx,
            imprint_idx: t.imprint_idx,
            prov: t.prov,
        });
    }

    // 3. Maximal logical FaceId grouping via BFS across smooth degree-2 interior edges.
    let canon = |a: u32, b: u32| if a < b { (a, b) } else { (b, a) };
    let mut edge_to_ft: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
    for (ti, t) in final_tris.iter().enumerate() {
        for (a, b) in [(t.v[0], t.v[1]), (t.v[1], t.v[2]), (t.v[2], t.v[0])] {
            edge_to_ft.entry(canon(a, b)).or_default().push(ti);
        }
    }

    let same_face_group = |a: &FinalTri, b: &FinalTri| -> bool {
        a.surface_id == b.surface_id
            && a.region_neg == b.region_neg
            && a.region_pos == b.region_pos
            && a.is_sheet == b.is_sheet
            && a.sheet_idx == b.sheet_idx
            && a.imprint_idx == b.imprint_idx
    };

    let mut tri_logical_face: Vec<Option<FaceId>> = vec![None; final_tris.len()];
    let mut n_logical_faces = 0u32;
    let mut q = VecDeque::new();
    for start in 0..final_tris.len() {
        if tri_logical_face[start].is_some() {
            continue;
        }
        let fid = FaceId(n_logical_faces);
        n_logical_faces += 1;
        tri_logical_face[start] = Some(fid);
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            let tu = &final_tris[u];
            for (a, b) in [(tu.v[0], tu.v[1]), (tu.v[1], tu.v[2]), (tu.v[2], tu.v[0])] {
                let inc = &edge_to_ft[&canon(a, b)];
                if inc.len() == 2 {
                    let v = if inc[0] == u { inc[1] } else { inc[0] };
                    if tri_logical_face[v].is_none() && same_face_group(tu, &final_tris[v]) {
                        tri_logical_face[v] = Some(fid);
                        q.push_back(v);
                    }
                }
            }
        }
    }

    // 4. Build Complex.faces 1-to-1 with FaceId(0..n_logical_faces).
    let nf = n_logical_faces as usize;
    let mut face_rep_tri: Vec<Option<usize>> = vec![None; nf];
    let mut face_areas: Vec<f64> = vec![0.0; nf];
    let mut face_bboxes: Vec<Aabb> = vec![Aabb::EMPTY; nf];
    for (ti, t) in final_tris.iter().enumerate() {
        let fi = tri_logical_face[ti].unwrap().0 as usize;
        if face_rep_tri[fi].is_none() {
            face_rep_tri[fi] = Some(ti);
        }
        let p0 = plc_verts[t.v[0] as usize];
        let p1 = plc_verts[t.v[1] as usize];
        let p2 = plc_verts[t.v[2] as usize];
        face_areas[fi] += 0.5 * norm3(cross3(sub3(p1, p0), sub3(p2, p0)));
        face_bboxes[fi].grow(p0);
        face_bboxes[fi].grow(p1);
        face_bboxes[fi].grow(p2);
    }

    let mut cx_faces: Vec<Face> = Vec::with_capacity(nf);
    let mut cx_face_surface: Vec<Option<SurfaceId>> = Vec::with_capacity(nf);
    let mut numbered_counts = vec![0usize; regions.len()];
    for fi in 0..nf {
        let ti = face_rep_tri[fi].unwrap();
        let t = &final_tris[ti];
        let (fname, fprov) = if t.is_sheet {
            let sname = t.sheet_idx.map_or_else(|| t.prov.instance.clone(), |si| sheets[si].name.clone());
            (sname, vec![t.prov.clone()])
        } else if t.imprint_idx.is_some() || t.prov.role == "sheet" {
            (t.prov.instance.clone(), vec![t.prov.clone()])
        } else {
            match (t.region_neg, t.region_pos) {
                (Some(a), Some(b)) if a != b => {
                    let (mut na, mut nb) = (regions[a as usize].name.clone(), regions[b as usize].name.clone());
                    if na > nb {
                        std::mem::swap(&mut na, &mut nb);
                    }
                    (format!("{na}|{nb}"), vec![])
                }
                (Some(r), None) | (None, Some(r)) => {
                    let rname = &regions[r as usize].name;
                    let nm = match naming {
                        NameScheme::Feature => format!("{}.{}", t.prov.instance, t.prov.role),
                        NameScheme::Region => format!("{rname}.{}", t.prov.role),
                        NameScheme::Numbered => {
                            numbered_counts[r as usize] += 1;
                            format!("{rname}.{}", numbered_counts[r as usize])
                        }
                    };
                    (nm, vec![t.prov.clone()])
                }
                _ => (format!("{}.{}", t.prov.instance, t.prov.role), vec![t.prov.clone()]),
            }
        };

        let surf_kind = surfaces[t.surface_id.0 as usize].kind_name();
        let fgeom = match surf_kind {
            "plane" => FaceGeom::Planar { plane: 0, cell: 0 },
            "sphere" => FaceGeom::Quadric(Body::Sphere { c: [0.0; 3], r: 1.0 }),
            "torus" => FaceGeom::Quadric(Body::Torus { c: [0.0; 3], big: 2.0, small: 0.5 }),
            "cone" => FaceGeom::Quadric(Body::ConeSide { c: [0.0; 3], r0: 1.0, r1: 0.5, h: 1.0, flip: false }),
            _ => FaceGeom::Quadric(Body::CylSide { c: [0.0; 3], r: 1.0, h: 1.0, inward: false }),
        };

        cx_faces.push(Face {
            name: fname,
            geom: fgeom,
            first: t.region_neg,
            second: t.region_pos,
            prov: fprov,
            area: face_areas[fi],
            bbox: face_bboxes[fi],
        });
        cx_face_surface.push(Some(t.surface_id));
    }

    // 5. Extract Z2 face-boundary raw crease segments (`fset` = faces with odd incidence around `(a, b)`),
    // and chain them into connected 1-manifold `CreaseId` curves aligned 1-to-1 with `Complex.edges3`.
    let plc_tris: Vec<PlcTri> = final_tris
        .iter()
        .enumerate()
        .map(|(ti, t)| PlcTri {
            v: t.v,
            face_id: tri_logical_face[ti].unwrap(),
            surface_id: t.surface_id,
            region_pos: t.region_pos,
            region_neg: t.region_neg,
            is_sheet: t.is_sheet || (t.imprint_idx.is_some() && t.region_pos == t.region_neg),
        })
        .collect();

    let mut raw_creases: Vec<((u32, u32), Vec<FaceId>)> = Vec::new();
    for (&edge_key, inc) in &edge_to_ft {
        let mut counts: BTreeMap<FaceId, usize> = BTreeMap::new();
        for &ti in inc {
            *counts.entry(tri_logical_face[ti].unwrap()).or_insert(0) += 1;
        }
        let fset: Vec<FaceId> = counts.into_iter().filter_map(|(f, c)| (c % 2 == 1).then_some(f)).collect();
        if !fset.is_empty() {
            raw_creases.push((edge_key, fset));
        }
    }

    let mut vert_raw_inc: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (ri, &((a, b), _)) in raw_creases.iter().enumerate() {
        vert_raw_inc.entry(a).or_default().push(ri);
        vert_raw_inc.entry(b).or_default().push(ri);
    }

    let mut corner_verts: BTreeSet<u32> = BTreeSet::new();
    for &old_v in corner_map.keys() {
        if let Some(&new_v) = old_to_new.get(&old_v) {
            if vert_raw_inc.contains_key(&new_v) {
                corner_verts.insert(new_v);
            }
        }
    }
    for (&v, rlist) in &vert_raw_inc {
        if rlist.len() != 2 {
            corner_verts.insert(v);
            continue;
        }
        let (r0, r1) = (rlist[0], rlist[1]);
        if raw_creases[r0].1 != raw_creases[r1].1 {
            corner_verts.insert(v);
            continue;
        }
        let u0 = if raw_creases[r0].0 .0 == v { raw_creases[r0].0 .1 } else { raw_creases[r0].0 .0 };
        let u1 = if raw_creases[r1].0 .0 == v { raw_creases[r1].0 .1 } else { raw_creases[r1].0 .0 };
        let d0 = unit3(sub3(plc_verts[v as usize], plc_verts[u0 as usize]));
        let d1 = unit3(sub3(plc_verts[u1 as usize], plc_verts[v as usize]));
        if dot3(d0, d1) < 0.75 {
            corner_verts.insert(v);
        }
    }

    // Walk maximal open chains between `corner_verts`, then split any smooth closed loop into two half-loops.
    let mut visited_raw = vec![false; raw_creases.len()];
    let mut chains: Vec<(Vec<u32>, Vec<FaceId>)> = Vec::new();

    for &start_v in &corner_verts {
        let Some(rlist) = vert_raw_inc.get(&start_v) else {
            continue;
        };
        for &start_ri in rlist {
            if visited_raw[start_ri] {
                continue;
            }
            visited_raw[start_ri] = true;
            let fset = raw_creases[start_ri].1.clone();
            let next_v = if raw_creases[start_ri].0 .0 == start_v {
                raw_creases[start_ri].0 .1
            } else {
                raw_creases[start_ri].0 .0
            };
            let mut chain_verts = vec![start_v, next_v];
            let mut cur = next_v;
            while !corner_verts.contains(&cur) {
                let r_cands = &vert_raw_inc[&cur];
                let Some(&nx_ri) = r_cands.iter().find(|&&ri| !visited_raw[ri]) else {
                    break;
                };
                visited_raw[nx_ri] = true;
                let nx_v =
                    if raw_creases[nx_ri].0 .0 == cur { raw_creases[nx_ri].0 .1 } else { raw_creases[nx_ri].0 .0 };
                chain_verts.push(nx_v);
                cur = nx_v;
            }
            chains.push((chain_verts, fset));
        }
    }

    // Remaining unvisited raw creases form smooth closed loops (every vertex has degree 2, identical `fset`).
    for start_ri in 0..raw_creases.len() {
        if visited_raw[start_ri] {
            continue;
        }
        visited_raw[start_ri] = true;
        let fset = raw_creases[start_ri].1.clone();
        let (v_start, mut cur) = raw_creases[start_ri].0;
        let mut loop_verts = vec![v_start, cur];
        while cur != v_start {
            let r_cands = &vert_raw_inc[&cur];
            let Some(&nx_ri) = r_cands.iter().find(|&&ri| !visited_raw[ri]) else {
                break;
            };
            visited_raw[nx_ri] = true;
            let nx_v = if raw_creases[nx_ri].0 .0 == cur { raw_creases[nx_ri].0 .1 } else { raw_creases[nx_ri].0 .0 };
            loop_verts.push(nx_v);
            cur = nx_v;
        }
        let m = loop_verts.len().saturating_sub(1);
        if m >= 3 && loop_verts.first() == loop_verts.last() {
            let mid = m / 2;
            chains.push((loop_verts[0..=mid].to_vec(), fset.clone()));
            chains.push((loop_verts[mid..=m].to_vec(), fset));
        } else if loop_verts.len() >= 2 {
            chains.push((loop_verts, fset));
        }
    }

    let plc_corners: Vec<PlcCorner> = corner_verts
        .into_iter()
        .enumerate()
        .map(|(ci, v)| PlcCorner { v, corner_id: CornerId(ci as u32), p_exact: plc_verts[v as usize] })
        .collect();

    // Build B-rep vertex table (`cx.vertices`), `cx.edges3`, `plc_creases`, and `cx3.creases` 1-to-1!
    let mut plc_to_brep_v: BTreeMap<u32, u32> = BTreeMap::new();
    let mut cx_vertices: Vec<Vertex> = Vec::new();
    let mut get_brep_v = |pv: u32, cx_vertices: &mut Vec<Vertex>| -> u32 {
        *plc_to_brep_v.entry(pv).or_insert_with(|| {
            let id = cx_vertices.len() as u32;
            cx_vertices.push(Vertex { p: plc_verts[pv as usize], name: String::new(), edges: vec![] });
            id
        })
    };

    let mut plc_creases: Vec<PlcCreaseEdge> = Vec::with_capacity(raw_creases.len());
    let mut cx_edges3: Vec<Edge3> = Vec::with_capacity(chains.len());
    let mut cx3_creases: Vec<CreaseGeom> = Vec::with_capacity(chains.len());

    for (mut chain_verts, fset) in chains {
        if chain_verts.len() < 2 {
            continue;
        }
        let cr = build_crease_geom_for_chain(
            &mut chain_verts,
            &plc_verts,
            &fset,
            &cx_face_surface,
            surfaces,
            ssi_curves,
            (delta_eff, diag),
        );
        let len = cr.length();
        if !len.is_finite() || len <= 0.0 {
            continue;
        }
        let cid_u32 = cx_edges3.len() as u32;
        let cid = CreaseId(cid_u32);
        for w in chain_verts.windows(2) {
            plc_creases.push(PlcCreaseEdge { v: [w[0], w[1]], crease_id: cid, is_periodic_twin: None });
        }

        let pv0 = chain_verts[0];
        let pv1 = *chain_verts.last().unwrap();
        let v0 = get_brep_v(pv0, &mut cx_vertices);
        let v1 = get_brep_v(pv1, &mut cx_vertices);
        let a = plc_verts[pv0 as usize];
        let b = plc_verts[pv1 as usize];

        let mut bb = Aabb::EMPTY;
        for &vi in &chain_verts {
            bb.grow(plc_verts[vi as usize]);
        }
        if cr.min_radius_of_curvature().is_finite() {
            for k in 1..16 {
                bb.grow(cr.eval((k as f64) / 16.0));
            }
        }

        let fs: Vec<u32> = fset.iter().map(|f| f.0).collect();
        for &fi in &fs {
            if !matches!(cx_faces[fi as usize].geom, FaceGeom::Planar { .. }) {
                cx_faces[fi as usize].bbox = cx_faces[fi as usize].bbox.union(&bb);
            }
        }

        let mut names: Vec<&str> = fs.iter().map(|&f| cx_faces[f as usize].name.as_str()).collect();
        names.sort_unstable();
        names.dedup();

        cx_edges3.push(Edge3 {
            name: names.join("/"),
            geom: EdgeGeom::Segment { a, b },
            v0,
            v1,
            faces: fs,
            length: len,
            bbox: bb,
        });
        cx3_creases.push(cr);
        cx_vertices[v0 as usize].edges.push(cid_u32);
        if v1 != v0 {
            cx_vertices[v1 as usize].edges.push(cid_u32);
        }
    }

    for v in &mut cx_vertices {
        let mut names: Vec<&str> = v
            .edges
            .iter()
            .flat_map(|&e| cx_edges3[e as usize].faces.iter().map(|&f| cx_faces[f as usize].name.as_str()))
            .collect();
        names.sort_unstable();
        names.dedup();
        v.name = names.join("/");
    }

    let tagged_plc = TaggedPlc { verts: plc_verts, tris: plc_tris, creases: plc_creases, corners: plc_corners };
    tagged_plc.watertight_check()?;

    let c0 = regions.first().map_or([0.0, 0.0], |r| [r.bbox.center()[0], r.bbox.center()[1]]);
    let mut cx = Complex {
        dim: 3,
        tol,
        origin: c0,
        curves: vec![],
        regions,
        edges: vec![],
        vertices: cx_vertices,
        loops: vec![],
        scene_to_region,
        faces: cx_faces,
        edges3: cx_edges3,
        planar: vec![],
        axis: 2,
        stack: None,
        bvh: Default::default(),
        complex3: None,
    };

    cx.sync_complex3();
    if let Some(cx3) = cx.complex3.as_mut() {
        cx3.surfaces = surfaces.to_vec();
        cx3.face_surface = cx_face_surface;
        cx3.creases = cx3_creases;
        cx3.tagged_plc = Some(tagged_plc);
        cx3.sheet_thickness_m = sheet_thickness_m.clone();
        cx3.sheet_etch_depth_m = sheet_etch_depth_m.clone();
        cx3.rebuild_bvh();
    }

    Ok(cx)
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{FRAC_PI_4, PI};

    fn make_box_prim(feature: u32, name: &str, lo: V3, hi: V3, pose: Pose3) -> Prim3 {
        let solid = SolidGeom::Prism {
            shape: LShape::Rect { lo: [lo[0], lo[1]], hi: [hi[0], hi[1]] },
            xf: Xf2::ID,
            z: (lo[2], hi[2]),
            axis: 2,
            style: Style::Box,
        };
        Prim3::new(feature, name.to_string(), pose, solid, false)
    }

    fn make_cyl_prim(feature: u32, name: &str, c: V2, r: f64, z: (f64, f64), pose: Pose3) -> Prim3 {
        let solid =
            SolidGeom::Prism { shape: LShape::Circle { c, r }, xf: Xf2::ID, z, axis: 2, style: Style::Cylinder };
        Prim3::new(feature, name.to_string(), pose, solid, false)
    }

    fn rotated_pose(origin: V3, axis: V3, angle: f64) -> Pose3 {
        let rot = Aff3::rotation(unit3(axis), angle, [0.0; 3]);
        Pose3 {
            origin,
            axes: [rot.apply_dir([1.0, 0.0, 0.0]), rot.apply_dir([0.0, 1.0, 0.0]), rot.apply_dir([0.0, 0.0, 1.0])],
            scale: 1.0,
        }
    }

    fn reg_x(name: &str, feature: u32, expr: Node) -> RegionX {
        RegionX {
            name: name.to_string(),
            kind: RegionKind::Material,
            feature,
            pinned_id: None,
            expr,
            parent: None,
            pml: None,
        }
    }

    fn assert_plc_surface_projection(cx: &Complex, max_dist: f64) {
        let cx3 = cx.complex3().expect("Complex3 populated");
        let plc = cx3.tagged_plc.as_ref().expect("TaggedPlc populated");
        assert!(!plc.tris.is_empty(), "TaggedPlc must have triangles");
        for t in &plc.tris {
            let surf = &cx3.surfaces[t.surface_id.0 as usize];
            for &vi in &t.v {
                let p = plc.verts[vi as usize];
                let hit = surf.project(p);
                assert!(
                    hit.dist < max_dist,
                    "vertex {vi} at {p:?} off {} surface by {:.3e} (limit {max_dist:.3e})",
                    surf.kind_name(),
                    hit.dist
                );
            }
        }
    }

    #[test]
    fn sphere_minus_box_watertight_volume_and_projection() {
        // Sphere R = 1.0 centered at origin minus box [0.3, 2.0] x [-2, 2] x [-2, 2] (spherical cap cut at x = 0.3).
        // Exact removed cap height h = R - 0.3 = 0.7 -> V_cap = pi * h^2 * (3R - h) / 3.
        let r = 1.0;
        let x_cut = 0.3;
        let h = r - x_cut;
        let v_exact = (4.0 / 3.0) * PI * r * r * r - PI * h * h * (3.0 * r - h) / 3.0;

        let sph = Prim3::new(1, "sph".into(), Pose3::ID, SolidGeom::Body(Body::Sphere { c: [0.0; 3], r }), false);
        let bx = make_box_prim(2, "bx", [x_cut, -2.0, -2.0], [2.0, 2.0, 2.0], Pose3::ID);
        let regions = vec![reg_x("body", 3, Node::Diff(Box::new(Node::Prim(0)), vec![Node::Prim(1)]))];

        let mut cache = Cache::new();
        let cx = build_prims3(
            &[sph, bx],
            &regions,
            &[],
            &[],
            &[],
            NameScheme::Feature,
            Aabb::EMPTY,
            2,
            &Env::default(),
            None,
            &mut cache,
        )
        .expect("sphere - box builds cleanly");

        cx.check_topo().expect("check_topo passes");
        cx.check_geom().expect("check_geom passes");
        cx.complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().expect("watertight");
        assert_plc_surface_projection(&cx, 1e-12);

        let v_got = cx.regions[0].measure;
        let rel_err = (v_got - v_exact).abs() / v_exact;
        assert!(rel_err < 1e-2, "sphere - box volume got {v_got:.6}, exact {v_exact:.6} (rel_err={rel_err:.3e})");
    }

    #[test]
    fn cone_minus_box_watertight_volume_and_projection() {
        // Cone frustum r0 = 1.0, r1 = 0.4, h = 2.0 minus half-space box x in [0, 3], y in [-3, 3], z in [-1, 3]
        // Exact remaining volume = half of the frustum volume!
        let (r0, r1, h) = (1.0, 0.4, 2.0);
        let v_exact = 0.5 * (PI * h * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0);

        let cone =
            Prim3::new(1, "cone".into(), Pose3::ID, SolidGeom::Body(Body::Cone { c: [0.0; 3], r0, r1, h }), false);
        let bx = make_box_prim(2, "bx", [0.0, -3.0, -1.0], [3.0, 3.0, 3.0], Pose3::ID);
        let regions = vec![reg_x("half_cone", 3, Node::Diff(Box::new(Node::Prim(0)), vec![Node::Prim(1)]))];

        let mut cache = Cache::new();
        let cx = build_prims3(
            &[cone, bx],
            &regions,
            &[],
            &[],
            &[],
            NameScheme::Feature,
            Aabb::EMPTY,
            2,
            &Env::default(),
            None,
            &mut cache,
        )
        .expect("cone - box builds cleanly");

        cx.check_topo().expect("check_topo passes");
        cx.check_geom().expect("check_geom passes");
        cx.complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().expect("watertight");
        assert_plc_surface_projection(&cx, 1e-12);

        let v_got = cx.regions[0].measure;
        let rel_err = (v_got - v_exact).abs() / v_exact;
        assert!(rel_err < 1e-2, "cone - box volume got {v_got:.6}, exact {v_exact:.6} (rel_err={rel_err:.3e})");
    }

    #[test]
    fn torus_minus_box_watertight_volume_and_projection() {
        // Torus R = 2.0, r = 0.5 minus box x >= 0 -> exact half-torus volume = pi^2 * R * r^2.
        let (big, small) = (2.0, 0.5);
        let v_exact = PI * PI * big * small * small;

        let tor =
            Prim3::new(1, "torus".into(), Pose3::ID, SolidGeom::Body(Body::Torus { c: [0.0; 3], big, small }), false);
        let bx = make_box_prim(2, "bx", [0.0, -4.0, -2.0], [4.0, 4.0, 2.0], Pose3::ID);
        let regions = vec![reg_x("half_torus", 3, Node::Diff(Box::new(Node::Prim(0)), vec![Node::Prim(1)]))];

        let mut cache = Cache::new();
        let cx = build_prims3(
            &[tor, bx],
            &regions,
            &[],
            &[],
            &[],
            NameScheme::Feature,
            Aabb::EMPTY,
            2,
            &Env::default(),
            Some(5e-3),
            &mut cache,
        )
        .expect("torus - box builds cleanly");

        cx.check_topo().expect("check_topo passes");
        cx.check_geom().expect("check_geom passes");
        cx.complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().expect("watertight");
        assert_plc_surface_projection(&cx, 1e-12);

        let v_got = cx.regions[0].measure;
        let rel_err = (v_got - v_exact).abs() / v_exact;
        assert!(rel_err < 2e-2, "torus - box volume got {v_got:.6}, exact {v_exact:.6} (rel_err={rel_err:.3e})");
    }

    #[test]
    fn revolve_minus_cylinder_watertight_volume_and_projection() {
        // Revolved thick washer: rho in [0.5, 1.5], z in [0.0, 2.0], minus coaxial cylinder r = 0.8, z in [-0.5, 2.5].
        // Exact remaining volume = pi * (1.5^2 - 0.8^2) * 2.0.
        let rev = Revolved {
            c: [0.0, 0.0, 0.0],
            pts: vec![[0.5, 0.0], [1.5, 0.0], [1.5, 2.0], [0.5, 2.0]],
            roles: vec!["bot".into(), "outer".into(), "top".into(), "inner".into()],
        };
        let p_rev = Prim3::new(1, "ring".into(), Pose3::ID, SolidGeom::Revolved(rev), false);
        let p_cyl = make_cyl_prim(2, "bore", [0.0, 0.0], 0.8, (-0.5, 2.5), Pose3::ID);
        let regions = vec![reg_x("washer", 3, Node::Diff(Box::new(Node::Prim(0)), vec![Node::Prim(1)]))];
        let v_exact = PI * (1.5_f64.powi(2) - 0.8_f64.powi(2)) * 2.0;

        let mut cache = Cache::new();
        let cx = build_prims3(
            &[p_rev, p_cyl],
            &regions,
            &[],
            &[],
            &[],
            NameScheme::Feature,
            Aabb::EMPTY,
            2,
            &Env::default(),
            None,
            &mut cache,
        )
        .expect("revolve - cylinder builds cleanly");

        cx.check_topo().expect("check_topo passes");
        cx.check_geom().expect("check_geom passes");
        cx.complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().expect("watertight");
        assert_plc_surface_projection(&cx, 1e-12);

        let v_got = cx.regions[0].measure;
        let rel_err = (v_got - v_exact).abs() / v_exact;
        assert!(rel_err < 1e-2, "revolve - cylinder volume got {v_got:.6}, exact {v_exact:.6} (rel_err={rel_err:.3e})");
    }

    #[test]
    fn tilted_45deg_cylinder_box_boolean_and_oblique_cut() {
        // Box [-1, 1]^3 minus a 45°-tilted cylinder of radius 0.35 running through the center,
        // then sliced in half by an oblique cut plane (x + z = 0, Keep::Above).
        // By symmetry through the origin, the oblique cut keeps exact half of (box - cylinder)!
        // Let's also verify tilted box cut by oblique plane has exact volume = 4.0.
        let bx = make_box_prim(1, "cube", [-1.0, -1.0, -1.0], [1.0, 1.0, 1.0], Pose3::ID);
        let cyl_pose = rotated_pose([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], FRAC_PI_4);
        let cyl = make_cyl_prim(2, "tilt_cyl", [0.0, 0.0], 0.35, (-3.0, 3.0), cyl_pose);
        let regions = vec![reg_x("block", 3, Node::Diff(Box::new(Node::Prim(0)), vec![Node::Prim(1)]))];
        let cuts = vec![([1.0, 0.0, 1.0], 0.0, Keep::Above, 4u32, "oblique".to_string())];

        let mut cache = Cache::new();
        let cx_full = build_prims3(
            &[bx.clone(), cyl.clone()],
            &regions,
            &[],
            &[],
            &[],
            NameScheme::Feature,
            Aabb::EMPTY,
            2,
            &Env::default(),
            Some(2e-3),
            &mut cache,
        )
        .expect("full tilted cyl-box builds");
        cx_full.check_topo().expect("full check_topo");
        cx_full.check_geom().expect("full check_geom");
        cx_full.complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().expect("full watertight");

        let cx_cut = build_prims3(
            &[bx, cyl],
            &regions,
            &[],
            &cuts,
            &[],
            NameScheme::Feature,
            Aabb::EMPTY,
            2,
            &Env::default(),
            Some(2e-3),
            &mut cache,
        )
        .expect("oblique cut builds");
        cx_cut.check_topo().expect("cut check_topo");
        cx_cut.check_geom().expect("cut check_geom");
        cx_cut.complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().expect("cut watertight");
        assert_plc_surface_projection(&cx_cut, 1e-12);

        // Exact symmetry check: cut plane passes through origin -> exact half volume!
        let v_full = cx_full.regions[0].measure;
        let v_cut = cx_cut.regions[0].measure;
        assert!(
            (v_cut - 0.5 * v_full).abs() < 1e-4 * v_full,
            "oblique symmetry cut expected {:.6}, got {:.6}",
            0.5 * v_full,
            v_cut
        );
        // Exact closed-form volume of [-1, 1]^3 \ cyl(r = 0.35, 45° about Y):
        // At cross-section offset u in [-r, r], fiber length is L(u) = 2*(sqrt(2) - |u|), so
        // V(cyl ∩ cube) = 2*sqrt(2)*pi*r^2 - (8/3)*r^3.
        let r = 0.35_f64;
        let v_exact = 8.0 - (2.0 * 2.0_f64.sqrt() * PI * r * r - (8.0 / 3.0) * r.powi(3));
        let rel_err = (v_full - v_exact).abs() / v_exact;
        assert!(rel_err < 1e-2, "v_full={v_full:.6} vs exact {v_exact:.6} (rel_err={rel_err:.3e})");
    }

    #[test]
    fn tilted_45deg_box_boolean_and_scene_build_and_grazing_rejection() {
        // 1. Exact polyhedral volume check: cube [-1, 1]^3 rotated 45° about Z, cut by oblique plane x + y + z = 0.
        // Plane passes through origin -> exact half-cube volume = 4.0 to machine precision!
        let b_pose = rotated_pose([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], FRAC_PI_4);
        let bx = make_box_prim(1, "rot_cube", [-1.0, -1.0, -1.0], [1.0, 1.0, 1.0], b_pose);
        let regions = vec![reg_x("half_cube", 2, Node::Prim(0))];
        let cuts = vec![([1.0, 1.0, 1.0], 0.0, Keep::Above, 3u32, "diag".to_string())];
        let mut cache = Cache::new();
        let cx = build_prims3(
            &[bx],
            &regions,
            &[],
            &cuts,
            &[],
            NameScheme::Feature,
            Aabb::EMPTY,
            2,
            &Env::default(),
            None,
            &mut cache,
        )
        .expect("rotated box + oblique cut builds cleanly");
        cx.check_topo().expect("check_topo");
        cx.check_geom().expect("check_geom");
        cx.complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().expect("watertight");
        assert!((cx.regions[0].measure - 4.0).abs() < 1e-11, "exact volume got {}", cx.regions[0].measure);

        // 2. Scene entry point `plc3::build(&scene, &mut cache)` roundtrip.
        let mut m = crate::model::Model::new_3d();
        let a = m.box_("a", (0.0, 0.0, 0.0), (2.0, 2.0, 2.0));
        let b = m.sphere("b", (1.0, 1.0, 1.0), 0.5);
        let d = m.difference("d", a, &[b]);
        m.overlay(&[("host", d), ("core", b)]);
        let scene = crate::scene::build_scene(&m.list, &mut cache).unwrap();
        let cx_s = build(&scene, &mut cache).expect("plc3::build succeeds on 3D Scene");
        cx_s.check_topo().expect("scene check_topo");
        cx_s.check_geom().expect("scene check_geom");
        cx_s.complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().expect("scene watertight");
        assert_eq!(cx_s.regions.len(), 2);
        let v_tot: f64 = cx_s.regions.iter().map(|r| r.measure).sum();
        assert!((v_tot - 8.0).abs() < 1e-10, "total volume of host + core must equal 8.0, got {v_tot}");

        // 3. Algebraic grazing tangency rejection via Tier-1 SSI oracle:
        // Sphere R = 1.0 centered at origin tangent to box face x = 1.0!
        let sph_t = Prim3::new(10, "s".into(), Pose3::ID, SolidGeom::Body(Body::Sphere { c: [0.0; 3], r: 1.0 }), false);
        let bx_t = make_box_prim(11, "b", [1.0, -2.0, -2.0], [3.0, 2.0, 2.0], Pose3::ID);
        let reg_t = vec![reg_x("u", 12, Node::Union(vec![Node::Prim(0), Node::Prim(1)]))];
        let err = build_prims3(
            &[sph_t, bx_t],
            &reg_t,
            &[],
            &[],
            &[],
            NameScheme::Feature,
            Aabb::EMPTY,
            2,
            &Env::default(),
            None,
            &mut cache,
        )
        .expect_err("tangent sphere-plane must be refused by Tier-1 SSI oracle");
        assert_eq!(err.kind(), crate::error::GeomErrorKind::ToleranceOrGraze, "unexpected error: {err}");
    }

    #[test]
    fn conforming_sheet_inside_dielectric_with_hole() {
        // Dielectric box [0, 4] x [0, 4] x [0, 2] with a circular through-hole at (2, 2) of radius 0.6,
        // plus an embedded 2D conductive sheet [0.5, 3.5] x [0.5, 3.5] at z = 1.0 intersected by the hole!
        let diel = make_box_prim(1, "diel", [0.0, 0.0, 0.0], [4.0, 4.0, 2.0], Pose3::ID);
        let hole = make_cyl_prim(2, "hole", [2.0, 2.0], 0.6, (-0.5, 2.5), Pose3::ID);
        let regions = vec![reg_x("sub", 3, Node::Diff(Box::new(Node::Prim(0)), vec![Node::Prim(1)]))];

        let sheet_prim = Prim3::new(
            4,
            "metal_rect".into(),
            Pose3::ID,
            SolidGeom::Prism {
                shape: LShape::Rect { lo: [0.5, 0.5], hi: [3.5, 3.5] },
                xf: Xf2::ID,
                z: (1.0, 1.0),
                axis: 2,
                style: Style::Plain,
            },
            false,
        );
        let sheet = SheetSpec {
            name: "metal".into(),
            feature: 5,
            pose: Pose3::ID,
            z_local: 1.0,
            thickness: 0.0,
            etch_depth: 0.0,
            shape_prims: vec![0],
            prims: vec![sheet_prim],
            expr: Node::Prim(0),
        };

        let mut cache = Cache::new();
        let cx = build_prims3(
            &[diel, hole],
            &regions,
            &[sheet],
            &[],
            &[],
            NameScheme::Feature,
            Aabb::EMPTY,
            2,
            &Env::default(),
            Some(2e-3),
            &mut cache,
        )
        .expect("dielectric + sheet + hole builds cleanly");

        cx.check_topo().expect("check_topo green");
        cx.check_geom().expect("check_geom green");
        let plc = cx.complex3().unwrap().tagged_plc.as_ref().unwrap();
        plc.watertight_check().expect("non-sheet watertight_check green");

        let sheet_tris: Vec<&PlcTri> = plc.tris.iter().filter(|t| t.is_sheet).collect();
        assert!(!sheet_tris.is_empty(), "expected is_sheet triangles in TaggedPlc");
        // Check exact sheet area = 3*3 - pi*0.6^2 = 9 - 0.36*pi
        let sheet_area: f64 = sheet_tris
            .iter()
            .map(|t| {
                let a = plc.verts[t.v[0] as usize];
                let b = plc.verts[t.v[1] as usize];
                let c = plc.verts[t.v[2] as usize];
                0.5 * norm3(cross3(sub3(b, a), sub3(c, a)))
            })
            .sum();
        let want_area = 9.0 - PI * 0.6_f64.powi(2);
        assert!((sheet_area - want_area).abs() < 2e-2, "sheet area got {sheet_area:.6}, expected {want_area:.6}");
        assert!(cx.has_sheets(), "Complex::has_sheets() must be true");
    }

    #[test]
    fn determinism_identical_tagged_plc_across_runs() {
        let sph = Prim3::new(1, "s".into(), Pose3::ID, SolidGeom::Body(Body::Sphere { c: [0.0; 3], r: 1.0 }), false);
        let bx = make_box_prim(2, "b", [0.2, -2.0, -2.0], [2.0, 2.0, 2.0], Pose3::ID);
        let regions = vec![reg_x("body", 3, Node::Diff(Box::new(Node::Prim(0)), vec![Node::Prim(1)]))];

        let mut c1 = Cache::new();
        let mut c2 = Cache::new();
        let cx1 = build_prims3(
            &[sph.clone(), bx.clone()],
            &regions,
            &[],
            &[],
            &[],
            NameScheme::Feature,
            Aabb::EMPTY,
            2,
            &Env::default(),
            Some(3e-3),
            &mut c1,
        )
        .unwrap();
        let cx2 = build_prims3(
            &[sph, bx],
            &regions,
            &[],
            &[],
            &[],
            NameScheme::Feature,
            Aabb::EMPTY,
            2,
            &Env::default(),
            Some(3e-3),
            &mut c2,
        )
        .unwrap();

        let p1 = cx1.complex3().unwrap().tagged_plc.as_ref().unwrap();
        let p2 = cx2.complex3().unwrap().tagged_plc.as_ref().unwrap();
        assert_eq!(p1, p2, "TaggedPlc must be bit-identical across runs");
        let b1: Vec<u64> = p1.verts.iter().flat_map(|v| v.iter().map(|x| x.to_bits())).collect();
        let b2: Vec<u64> = p2.verts.iter().flat_map(|v| v.iter().map(|x| x.to_bits())).collect();
        assert_eq!(b1, b2, "vertex IEEE-754 bit patterns must be identical");
    }

    #[test]
    fn cone_and_revolve_base_coplanar_with_host_floor_are_watertight() {
        // 1. Cone whose base sits flush on host floor z = 0
        let mut m = crate::model::Model::new_3d();
        let air = m.box_("air", (-3.0, -3.0, 0.0), (3.0, 3.0, 4.0));
        let c = m.cone("base_on_floor", (0.0, 0.0, 0.0), 1.0, 0.5, 1.0);
        m.overlay(&[("air", air), ("c", c)]);
        let ev = m.eval(crate::eval::Tier::Complex).unwrap();
        ev.complex().check().unwrap();
        let plc = ev.complex().complex3().unwrap().tagged_plc.as_ref().unwrap();
        plc.watertight_check().unwrap();
        let v_cone_exact = PI / 3.0 * (1.0 + 0.5 + 0.25);
        assert!((ev.volume(1) - v_cone_exact).abs() / v_cone_exact < 5e-3);
        assert!((ev.volume(0) + ev.volume(1) - 144.0).abs() < 1e-6);

        // 2. Revolved ring whose base sits flush on host floor z = -2
        let mut m2 = crate::model::Model::new_3d();
        let air2 = m2.box_("air", (-4.0, -4.0, -2.0), (4.0, 4.0, 6.0));
        let prof = m2.rect("touching", (1.0, -2.0), (2.0, 1.0));
        let r = m2.revolve("ring", prof, (0.0, 0.0, 0.0));
        m2.overlay(&[("air", air2), ("r", r)]);
        let ev2 = m2.eval(crate::eval::Tier::Complex).unwrap();
        ev2.complex().check().unwrap();
        ev2.complex().complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().unwrap();
        let v_ring_exact = PI * (4.0 - 1.0) * 3.0;
        assert!((ev2.volume(1) - v_ring_exact).abs() / v_ring_exact < 5e-3);
        assert!((ev2.volume(0) + ev2.volume(1) - 512.0).abs() < 1e-6);
    }

    #[test]
    fn wave_2a2_creases_tess_query_select_oracle_and_outward_pml_snap() {
        use crate::model::*;
        use crate::select::{EntityKind, Selector};
        use crate::sim::EntityRef;

        // 1. sphere(r=1) - box(x in [0.5, 2], y,z in [-2, 2]) => circular crease at x=0.5, r=sqrt(0.75)
        let mut m = Model::new_3d();
        let s = m.sphere("ball", (0.0, 0.0, 0.0), 1.0);
        let b = m.box_("cutbox", (0.5, -2.0, -2.0), (2.0, 2.0, 2.0));
        let d = m.difference("dome", s, &[b]);
        m.overlay(&[("dome", d)]);
        let ev = m.eval(crate::eval::Tier::Complex).unwrap();
        let cx = ev.complex();
        cx.check().unwrap();
        let cx3 = cx.complex3().expect("plc3 must populate Complex3");
        let plc = cx3.tagged_plc.as_ref().expect("plc3 must populate TaggedPlc");
        plc.watertight_check().unwrap();
        assert_eq!(cx3.creases.len(), cx.edges3.len(), "Complex3.creases must be 1-to-1 with cx.edges3");
        assert!(!cx3.creases.is_empty());

        // Exact < 1e-12 edge3_eval, edge3_closest, and Oracle::project on circular crease (x=0.5, y^2+z^2=0.75).
        let r_circ = 0.75_f64.sqrt();
        let mut checked_circ = false;
        for (ei, cr) in cx3.creases.iter().enumerate() {
            if matches!(cr, CreaseGeom::Analytic { .. }) {
                let p_mid = ev.edge3_eval(ei as u32, 0.5);
                assert!((p_mid[0] - 0.5).abs() < 1e-12, "p_mid={p_mid:?}");
                assert!((p_mid[1].hypot(p_mid[2]) - r_circ).abs() < 1e-12, "p_mid={p_mid:?}");
                let probe = [0.52, p_mid[1] * 1.03, p_mid[2] * 1.03];
                let (proj_e, u01) = ev.edge3_closest(ei as u32, probe);
                assert!((0.0..=1.0).contains(&u01));
                assert!((proj_e[0] - 0.5).abs() < 1e-12 && (proj_e[1].hypot(proj_e[2]) - r_circ).abs() < 1e-12);
                let proj_o = ev.oracle().project(probe, EntityRef::Edge(ei as u32)).unwrap();
                assert!(norm3(sub3(proj_e, proj_o)) < 1e-12);
                checked_circ = true;
            }
        }
        assert!(checked_circ, "expected Analytic circular crease on sphere - box");

        // DisplayMesh tessellation emits exact conforming TaggedPlc triangles with zero unused vertices.
        let mesh = ev.tessellate(0.05);
        assert_eq!(mesh.tris.len(), plc.tris.len());
        assert_eq!(mesh.tri_face.len(), plc.tris.len());
        let mut used = vec![false; mesh.points.len()];
        for t in &mesh.tris {
            for &vi in t {
                used[vi as usize] = true;
            }
        }
        for s_seg in &mesh.segs {
            used[s_seg[0] as usize] = true;
            used[s_seg[1] as usize] = true;
        }
        assert!(used.iter().all(|&u| u), "tessellate must emit zero unused vertices");

        // Selectors on plc3 complex: kind(sphere), kind(plane), radius(1.0), creases, outer, in_box.
        let r_sph = ev.resolve(&Selector::parse("kind(sphere)").unwrap()).unwrap();
        assert_eq!(r_sph.set.kind, EntityKind::Faces);
        assert!(!r_sph.set.ids.is_empty());
        let r_pl = ev.resolve(&Selector::parse("kind(plane)").unwrap()).unwrap();
        assert!(!r_pl.set.ids.is_empty());
        let r_rad = ev.resolve(&Selector::parse("radius(1.0)").unwrap()).unwrap();
        assert_eq!(r_rad.set.ids, r_sph.set.ids);
        let r_cr = ev.resolve(&Selector::parse("creases(outer)").unwrap()).unwrap();
        assert_eq!(r_cr.set.kind, EntityKind::Edges);
        assert_eq!(r_cr.set.ids.len(), cx.edges3.len());
        let r_ib = ev
            .resolve(&Selector::parse("in_box([0.4, -1.0, -1.0], [0.6, 1.0, 1.0]) & creases(outer)").unwrap())
            .unwrap();
        assert_eq!(r_ib.set.ids.len(), cx.edges3.len());

        // 2. OutwardPml on a plc3 model preserves Complex3.tagged_plc & snaps outer box vertices to < 1e-12.
        let mut mp = Model::new_3d();
        let host = mp.box_("host", (-2.0, -2.0, -2.0), (2.0, 2.0, 2.0));
        let cyl = mp.cylinder("cyl", (0.0, 0.0, -0.5), 0.3, 1.0);
        let tilted = mp.transform(
            "tilted_cyl",
            cyl,
            vec![TStep::Rotate { axis: Axis::X, deg: 35.0.into(), about: core::array::from_fn(|_| 0.0.into()) }],
        );
        mp.overlay(&[("host", host), ("cyl", tilted)]);
        mp.absorbing_layer("pml", PmlCoordKind::Cartesian, 0.5, 6.0);
        let evp = mp.eval(crate::eval::Tier::Complex).unwrap();
        let cxp = evp.complex();
        assert!(cxp.complex3().and_then(|c| c.tagged_plc.as_ref()).is_some(), "OutwardPml must not clobber Complex3");
        assert!(!cxp.complex3().unwrap().creases.is_empty());
        assert!(!evp.pml_regions().is_empty());
        let plcp = cxp.complex3().unwrap().tagged_plc.as_ref().unwrap();
        for t in &plcp.tris {
            if t.region_neg.is_none() || t.region_pos.is_none() {
                for &vi in &t.v {
                    let q = plcp.verts[vi as usize];
                    let min_dist = (q[0].abs() - 2.0).abs().min((q[1].abs() - 2.0).abs()).min((q[2].abs() - 2.0).abs());
                    assert!(min_dist < 1e-12, "outer boundary vertex {q:?} not snapped to exact plane");
                }
            }
        }
    }
}
