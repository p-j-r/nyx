//! The one way to mesh a `geom` model: a `MeshPlan` says how fine and with which mesher, `mesh_model` returns a `MeshedGeom` with the
//! names, labels and exact geometry of the model, whichever mesher made the cells.
//!
//! * `Mesher::Simple`: chords of every geom edge, constrained Delaunay triangulation, Ruppert refinement, lattice points in finer regions
//!   (`geomdrive::mesh_geom_2d`). Fast, predictable, what the app has always used. Right for most 2D cross-sections.
//! * `Mesher::Adaptive`: the same start, then the metric adaptation of `adapt` towards a size field built from the model alone
//!   (region sizes, `Size` rules, absorbing layers, curvature of the edges), graded. Vertices that move or are created on a boundary or an
//!   interface land on the *exact* geom edge (`GeomOracle2`), not on the chord polygon, and the vertices of the geometry never move. Labels
//!   of cells and facets are carried through unchanged, so names, selectors and boundary conditions mean the same on either mesh.
//!
//! `adapt_to_metrics` is the hook for an error estimator: give it a metric per vertex of an existing meshed model (from a recovered
//! Hessian, say) and it adapts the same way. Nothing else of the interface changes.

pub mod adapt3d;
pub mod bl3d;
pub mod bvh3;
pub mod cdt3d;
pub mod curve2;
pub mod curve3;
pub mod curve_ho;
pub mod edge_grade;
pub mod geomdrive;
pub mod geomdrive3;
pub mod import_plc;
pub mod mesher;
pub mod mesher3d;
pub mod mis;
pub mod physics_size;
pub mod pml_box;
pub mod pml_common;
pub mod pml_cyl;
pub mod pml_geom;
pub mod pml_geom3;
pub mod pml_sphere;
pub mod refine3d;
pub mod request;
pub mod sheet3d;
pub mod sheet3d_amr;
pub mod sheet3d_curve;
pub mod singularity;
pub mod sizing;
pub mod validate;

use crate::adapt::drive::{adapt2_with, AdaptOptions, AdaptReport};
use crate::adapt::field::{BackgroundMetric2, MetricField};
use crate::adapt::geom::Geometry2;
use crate::adapt::metric::{intersect, isotropic, Sym};
use crate::adapt::topo::{Sig, Work2};
use crate::adapt::work::{simplex_from_adapt, simplex_to_adapt};
use crate::mesh::cells::{CellMesh, CellType};
use crate::mesh::{Mesh, SimplexMesh};
pub use crate::meshing::curve2::{
    apply_quarter_point_2d, apply_quarter_point_2d_periodic, apply_quarter_point_d2,
    apply_quarter_point_nodes_2d, apply_quarter_point_nodes_2d_periodic, sheet_rim_vertices_2d,
    sheet_rim_vertices_d2,
};
use crate::meshing::geomdrive::{
    evaluate, evaluate_with_assets, mesh_geom_2d_with_skip, size_map_with_skip, GeomMeshOpts,
    MeshedGeom,
};
pub use crate::meshing::pml_geom::{
    structured_pml, structured_pml_native_with_curved, structured_pml_with_curved, PmlMode,
    PmlReport,
};
use geom::diff::{diff, ChangeKind};
use geom::eval::{Evaluated, Evaluator, Tier};
use geom::labels::LabelMap;
use geom::model::{FeatureList, PmlGrowMode};
use geom::select::EntityKind;
use geom::surface3::TaggedPlc;
use geomdrive3::Sizes3;
use physics_size::PhysicsSizing;
pub use sizing::Sizing;
use std::collections::{BTreeMap, HashMap};

/// Settings of the adaptive mesher.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Adaptive {
    /// Factor on every size the model asks for: 1 keeps them, 0.5 makes the mesh about four times as fine. The start mesh is made at the
    /// model's own sizes, so a factor below one is what adaptation adds.
    pub scale: f64,
    /// Largest growth of the element size per unit distance (see `metric::grade`). Adapting to an ungraded field is unreliable; keep it.
    pub grade: f64,
    /// Stop refining beyond this many cells (the mesh stays valid, `AdaptReport::capped` says so).
    pub max_cells: Option<usize>,
}

impl Default for Adaptive {
    fn default() -> Self {
        Adaptive {
            scale: 1.0,
            grade: 0.4,
            max_cells: Some(2_000_000),
        }
    }
}

/// Which mesher makes the cells.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Mesher {
    Simple,
    Adaptive(Adaptive),
}

/// How a model is meshed: the sizes (as for `mesh_geom_2d`) and the mesher.
#[derive(Clone, Debug, PartialEq)]
pub struct MeshPlan {
    pub opts: GeomMeshOpts,
    pub mesher: Mesher,
    /// how the absorbing layers of the model are meshed
    pub pml: PmlMode,
}

/// Default structural cell cap when using [`Mesher::Simple`] without an explicit `opts.max_cells`.
pub use geomdrive3::{effective_simple_max_cells, DEFAULT_SIMPLE_MAX_CELLS};

impl MeshPlan {
    /// The simple mesher at element size `h` (physics-controlled `PmlMode::Auto` default).
    pub fn simple(h: f64) -> Self {
        let mut opts = GeomMeshOpts::new(h);
        opts.max_cells = Some(DEFAULT_SIMPLE_MAX_CELLS);
        MeshPlan {
            opts,
            mesher: Mesher::Simple,
            pml: PmlMode::Auto,
        }
    }

    /// The adaptive mesher: start at element size `h`, adapt to `scale * h` (and to the curvature of the edges at that scale).
    pub fn adaptive(h: f64, scale: f64) -> Self {
        MeshPlan {
            opts: GeomMeshOpts::new(h),
            mesher: Mesher::Adaptive(Adaptive {
                scale,
                ..Adaptive::default()
            }),
            pml: PmlMode::Auto,
        }
    }
}

impl From<GeomMeshOpts> for MeshPlan {
    fn from(opts: GeomMeshOpts) -> Self {
        MeshPlan {
            opts,
            mesher: Mesher::Simple,
            pml: PmlMode::Auto,
        }
    }
}

/// Return tuple for zero-eager-split native mixed-cell meshing entry points.
pub type NativeMeshTuple = (
    Mesh,
    LabelMap,
    std::sync::Arc<Evaluated>,
    Option<AdaptReport>,
    crate::meshing::request::MeshReport,
    Vec<String>,
);

/// Internal raw tuple before `MeshReport` summarization.
pub type NativeRawTuple = (
    Mesh,
    LabelMap,
    std::sync::Arc<Evaluated>,
    Option<AdaptReport>,
    Option<PmlReport>,
    Vec<String>,
);

type NativeSizingRawTuple = (
    Mesh,
    LabelMap,
    std::sync::Arc<Evaluated>,
    Option<AdaptReport>,
    Option<PmlReport>,
    Vec<String>,
    PhysicsSizing,
);

type MeshedBlTuple = (
    MeshedGeom,
    Option<AdaptReport>,
    Option<PmlReport>,
    Option<bl3d::BlReport>,
);

type NativeBlRawTuple = (
    Mesh,
    LabelMap,
    std::sync::Arc<Evaluated>,
    Option<AdaptReport>,
    Option<PmlReport>,
    Option<bl3d::BlReport>,
    Vec<String>,
);

type NativeSizingBlRawTuple = (
    Mesh,
    LabelMap,
    std::sync::Arc<Evaluated>,
    Option<AdaptReport>,
    Option<PmlReport>,
    Option<bl3d::BlReport>,
    Vec<String>,
    PhysicsSizing,
);

fn check_outward_inline_guard(ev: &Evaluated, pml: PmlMode) -> Result<(), String> {
    if pml == PmlMode::Inline
        && ev
            .pml_regions()
            .iter()
            .any(|p| p.mode == PmlGrowMode::Outward)
    {
        return Err(
            "outward absorbing layers have no inline CAD cells; use PmlMode::Auto or PmlMode::Structured"
                .into(),
        );
    }
    Ok(())
}

fn pml_skip_mask(ev: &Evaluated, use_structured: bool) -> Vec<bool> {
    if !use_structured {
        return Vec::new();
    }
    let mut s = vec![false; ev.regions().len()];
    for p in ev.pml_regions() {
        s[p.region as usize] = true;
    }
    s
}

fn resolve_active_region_indices(labels: &LabelMap, active: &[String]) -> Option<Vec<usize>> {
    let mut keep = Vec::new();
    for pattern in active {
        let before = keep.len();
        for item in pattern.split(',').map(str::trim).filter(|s| !s.is_empty()) {
            match item.strip_suffix('*') {
                Some(base) => {
                    for d in &labels.domains {
                        if d.name == base
                            || d.name
                                .strip_prefix(base)
                                .is_some_and(|r| r.starts_with('.'))
                        {
                            keep.push(d.region as usize);
                        }
                    }
                }
                None => {
                    for d in &labels.domains {
                        if d.name == item {
                            keep.push(d.region as usize);
                        }
                    }
                }
            }
        }
        if keep.len() == before {
            return None;
        }
    }
    keep.sort_unstable();
    keep.dedup();
    (!keep.is_empty()).then_some(keep)
}

fn apply_active_domains_skip(
    ev: &Evaluated,
    labels: &LabelMap,
    active_domains: Option<&[String]>,
    use_structured: &mut bool,
    skip: &mut Vec<bool>,
) {
    let Some(active) = active_domains else {
        return;
    };
    let nr = ev.regions().len();
    let Some(keep) = resolve_active_region_indices(labels, active) else {
        return;
    };
    if keep.len() >= nr {
        return;
    }
    if *use_structured && !ev.pml_regions().is_empty() {
        let any_pml_active = ev
            .pml_regions()
            .iter()
            .any(|p| keep.binary_search(&(p.region as usize)).is_ok());
        if any_pml_active {
            // Structured PML layers require the full physical interface boundary; defer
            // narrowing to `MeshedModel::restrict_to_active`.
            return;
        }
        // No PML region is active, so skip building unused structured PML shells as well.
        *use_structured = false;
    }
    if skip.len() < nr {
        skip.resize(nr, false);
    }
    for (r, slot) in skip.iter_mut().enumerate().take(nr) {
        if keep.binary_search(&r).is_err() {
            *slot = true;
        }
    }
}

/// Meshes a model.
pub fn mesh_model(list: &FeatureList, plan: &MeshPlan) -> Result<MeshedGeom, String> {
    mesh_evaluated(evaluate(list)?, plan)
}

/// Meshes an evaluated model.
pub fn mesh_evaluated(ev: Evaluated, plan: &MeshPlan) -> Result<MeshedGeom, String> {
    Ok(mesh_evaluated_report(ev, plan)?.0)
}

/// Like `mesh_evaluated`, with the report of the adaptation when there was one.
pub fn mesh_evaluated_report(
    ev: Evaluated,
    plan: &MeshPlan,
) -> Result<(MeshedGeom, Option<AdaptReport>), String> {
    let (g, adapt, _) = mesh_evaluated_with_pml_report(ev, plan)?;
    Ok((g, adapt))
}

pub(crate) fn mesh_evaluated_with_pml_report(
    ev: Evaluated,
    plan: &MeshPlan,
) -> Result<(MeshedGeom, Option<AdaptReport>, Option<PmlReport>), String> {
    let (g, adapt, pml, _) = mesh_evaluated_with_reports(ev, plan)?;
    Ok((g, adapt, pml))
}

fn curve_meshed_2d(g: &mut MeshedGeom, opts: &GeomMeshOpts) -> Result<(), String> {
    if !opts.curved {
        return Ok(());
    }
    if let Some(p) = opts.geom_order.filter(|&p| p >= 3) {
        let mut cm = match g.cells.take() {
            Some(Mesh::D2(c)) => c,
            _ => match Mesh::from_solver_mesh(&g.mesh)? {
                Mesh::D2(c) => c,
                Mesh::D3(_) => return Err("expected 2D cell mesh".into()),
            },
        };
        let rep = crate::meshing::curve_ho::curve_high_order_2d(&mut cm, &g.eval, &g.labels, p);
        g.warnings.extend(rep.warnings);
        g.cells = Some(Mesh::D2(cm));
    } else {
        crate::meshing::curve2::curve_boundary_edges_2d(g);
    }
    Ok(())
}

fn curve_meshed_3d(g: &mut MeshedGeom, opts: &GeomMeshOpts, skip: Vec<bool>) -> Result<(), String> {
    let dom = geomdrive3::GeomDomain3::new_with(
        &g.eval,
        &g.labels,
        opts.h,
        &Sizes3 {
            region_h: vec![],
            skip,
        },
    )?;
    if let Some(p) = opts.geom_order.filter(|&p| p >= 3) {
        let mut cm = match g.cells.take() {
            Some(Mesh::D3(c)) => c,
            _ => match Mesh::from_solver_mesh(&g.mesh)? {
                Mesh::D3(c) => c,
                Mesh::D2(_) => return Err("expected 3D cell mesh".into()),
            },
        };
        let rep = crate::meshing::curve_ho::curve_high_order_3d(
            &mut cm,
            &dom,
            g.eval.complex3(),
            Some(&g.labels),
            p,
            true,
        );
        g.warnings.extend(rep.warnings);
        if cm.types.iter().all(|&t| t == CellType::Tet) {
            g.mesh = SimplexMesh::from_cells(&cm)?;
        }
        g.cells = Some(Mesh::D3(cm));
    } else {
        curve3::curve_solver_mesh_with_complex3(
            &mut g.mesh,
            &dom,
            g.eval.complex3(),
            Some(&g.labels),
        );
        if let Some(Mesh::D3(ref mut cm)) = g.cells {
            for vi in 0..cm.points.len().min(g.mesh.n_points()) {
                let p = g.mesh.point(vi);
                cm.points[vi] = [p[0], p[1], p[2]];
            }
            cm.set_edge_nodes(g.mesh.edge_node_list());
        }
    }
    Ok(())
}

pub(crate) fn mesh_evaluated_with_reports(
    ev: Evaluated,
    plan: &MeshPlan,
) -> Result<MeshedBlTuple, String> {
    check_outward_inline_guard(&ev, plan.pml)?;
    if ev.list.dim == 3 {
        return mesh_3d_plan_with_bl(ev, plan, None);
    }
    let use_structured = plan.pml.is_structured(!ev.pml_regions().is_empty());
    let skip = pml_skip_mask(&ev, use_structured);
    let mut simple_opts = plan.opts.clone();
    if matches!(plan.mesher, Mesher::Simple) && simple_opts.max_cells.is_none() {
        simple_opts.max_cells = Some(effective_simple_max_cells(None));
    }
    let start = mesh_geom_2d_with_skip(ev, &simple_opts, &skip)?;
    let (mut g, report) = match plan.mesher {
        Mesher::Simple => (start, None),
        Mesher::Adaptive(a) => {
            let metrics = a_priori_metrics(&start, &plan.opts, &a)?;
            let (g, r) = adapt_to_metrics(start, &metrics, &a)?;
            (g, Some(r))
        }
    };
    curve_meshed_2d(&mut g, &plan.opts)?;
    if use_structured {
        let (g, pml_rep) = structured_pml_with_curved(g, plan.opts.curved)?;
        Ok((g, report, Some(pml_rep), None))
    } else {
        Ok((g, report, None, None))
    }
}

/// Meshes an evaluated model directly into an uncut [`Mesh`] (`Quad`/`Prism`/`Hex` preserved without
/// eager simplex splitting), returning `(Mesh, LabelMap, Arc<Evaluated>, Option<AdaptReport>, MeshReport, Vec<String>)`.
pub fn mesh_evaluated_native_report(
    ev: Evaluated,
    plan: &MeshPlan,
) -> Result<NativeMeshTuple, String> {
    mesh_evaluated_native_report_with_active(ev, plan, None)
}

/// Like [`mesh_evaluated_native_report`], pre-filtering 3D meshing to `active_domains` when `Some`.
pub fn mesh_evaluated_native_report_with_active(
    ev: Evaluated,
    plan: &MeshPlan,
    active_domains: Option<&[String]>,
) -> Result<NativeMeshTuple, String> {
    let (mesh, labels, eval, adapt, pml_rep, bl_rep, warnings) =
        mesh_evaluated_native_inner_with_active_bl(ev, plan, active_domains)?;
    let report = crate::meshing::request::summarise_native_mesh_with_bl(
        &mesh,
        &labels,
        &eval,
        plan,
        adapt.as_ref(),
        pml_rep.as_ref(),
        bl_rep.as_ref(),
        &[],
        &warnings,
        active_domains,
    );
    let warnings = report.warnings.clone();
    Ok((mesh, labels, eval, adapt, report, warnings))
}

pub(crate) fn mesh_evaluated_native_inner_with_active_bl(
    ev: Evaluated,
    plan: &MeshPlan,
    active_domains: Option<&[String]>,
) -> Result<NativeBlRawTuple, String> {
    check_outward_inline_guard(&ev, plan.pml)?;
    if ev.list.dim == 3 {
        return mesh_3d_plan_native_with_bl(ev, plan, None, active_domains);
    }
    let use_structured = plan.pml.is_structured(!ev.pml_regions().is_empty());
    let skip = pml_skip_mask(&ev, use_structured);
    let mut simple_opts = plan.opts.clone();
    if matches!(plan.mesher, Mesher::Simple) && simple_opts.max_cells.is_none() {
        simple_opts.max_cells = Some(effective_simple_max_cells(None));
    }
    let start = mesh_geom_2d_with_skip(ev, &simple_opts, &skip)?;
    let (mut g, adapt) = match plan.mesher {
        Mesher::Simple => (start, None),
        Mesher::Adaptive(a) => {
            let metrics = a_priori_metrics(&start, &plan.opts, &a)?;
            let (g, r) = adapt_to_metrics(start, &metrics, &a)?;
            (g, Some(r))
        }
    };
    curve_meshed_2d(&mut g, &plan.opts)?;
    if use_structured {
        let (labels, eval, warnings) = (g.labels.clone(), g.eval.clone(), g.warnings.clone());
        match structured_pml_native_with_curved(g, plan.opts.curved)? {
            pml_geom::Native::Unchanged(g_unch, rep) => {
                let m = g_unch.into_exchange_mesh()?;
                Ok((
                    m,
                    g_unch.labels,
                    g_unch.eval,
                    adapt,
                    Some(rep),
                    None,
                    g_unch.warnings,
                ))
            }
            pml_geom::Native::Cells(cells, rep) => Ok((
                Mesh::D2(cells),
                labels,
                eval,
                adapt,
                Some(rep),
                None,
                warnings,
            )),
        }
    } else {
        let m = g.into_exchange_mesh()?;
        Ok((m, g.labels, g.eval, adapt, None, None, g.warnings))
    }
}

/// Meshes a model of either dimension for the neutral `Sizing` a physics reports (ADR 50): the sizes the model asks for, and in
/// addition the sizes the waves need. Region names of the sizing are resolved with the model's labels; inside structured PMLs
/// `pml_relax` coarsening is disabled (`1.0`).
pub fn mesh_for_sizing(
    list: &FeatureList,
    plan: &MeshPlan,
    sizing: &Sizing,
    sz: &PhysicsSizing,
) -> Result<(MeshedGeom, Option<AdaptReport>), String> {
    let (g, adapt, _) = mesh_for_sizing_with_pml_report(list, plan, sizing, sz)?;
    Ok((g, adapt))
}

pub(crate) fn mesh_for_sizing_with_pml_report(
    list: &FeatureList,
    plan: &MeshPlan,
    sizing: &Sizing,
    sz: &PhysicsSizing,
) -> Result<(MeshedGeom, Option<AdaptReport>, Option<PmlReport>), String> {
    let empty = BTreeMap::new();
    mesh_for_sizing_with_pml_report_and_assets(list, plan, sizing, sz, &empty)
}

pub(crate) fn mesh_for_sizing_with_pml_report_and_assets(
    list: &FeatureList,
    plan: &MeshPlan,
    sizing: &Sizing,
    sz: &PhysicsSizing,
    plc_assets: &BTreeMap<String, TaggedPlc>,
) -> Result<(MeshedGeom, Option<AdaptReport>, Option<PmlReport>), String> {
    let (g, adapt, pml, _) =
        mesh_for_sizing_with_reports_and_assets(list, plan, sizing, sz, plc_assets)?;
    Ok((g, adapt, pml))
}

pub(crate) fn mesh_for_sizing_with_reports_and_assets(
    list: &FeatureList,
    plan: &MeshPlan,
    sizing: &Sizing,
    sz: &PhysicsSizing,
    plc_assets: &BTreeMap<String, TaggedPlc>,
) -> Result<MeshedBlTuple, String> {
    let ev = evaluate_with_assets(list, plc_assets)?;
    check_outward_inline_guard(&ev, plan.pml)?;
    let use_structured = plan.pml.is_structured(!ev.pml_regions().is_empty());
    let mut eff_sz = *sz;
    if use_structured {
        eff_sz.pml_relax = 1.0;
    }
    let labels = ev.label_map().map_err(|e| e.to_string())?;
    let expanded = {
        let names: Vec<&str> = labels.domains.iter().map(|d| d.name.as_str()).collect();
        sizing.expand_wildcards(&names)
    };
    let sizing = &expanded;
    if ev.list.dim == 3 {
        return mesh_3d_plan_with_bl(ev, plan, Some((sizing, &eff_sz)));
    }
    let (g, adapt, pml) = mesh_waves_2d(ev, &labels, plan, sizing, &eff_sz)?;
    Ok((g, adapt, pml, None))
}

/// Meshes a model for study `Sizing` directly into an uncut [`Mesh`] (`Quad`/`Prism`/`Hex` preserved
/// with zero eager simplex splitting), returning `(Mesh, LabelMap, Arc<Evaluated>, Option<AdaptReport>, MeshReport, Vec<String>)`.
pub fn mesh_for_sizing_native(
    list: &FeatureList,
    plan: &MeshPlan,
    sizing: &Sizing,
    sz: &PhysicsSizing,
) -> Result<NativeMeshTuple, String> {
    mesh_for_sizing_native_with_active(list, plan, sizing, sz, None)
}

/// Like [`mesh_for_sizing_native`], pre-filtering 3D meshing to `active_domains` when `Some`.
pub fn mesh_for_sizing_native_with_active(
    list: &FeatureList,
    plan: &MeshPlan,
    sizing: &Sizing,
    sz: &PhysicsSizing,
    active_domains: Option<&[String]>,
) -> Result<NativeMeshTuple, String> {
    let empty = BTreeMap::new();
    mesh_for_sizing_native_with_assets_and_active(list, plan, sizing, sz, active_domains, &empty)
}

/// Like [`mesh_for_sizing_native_with_active`], resolving `Op::ImportPlc` assets from `plc_assets`.
pub fn mesh_for_sizing_native_with_assets_and_active(
    list: &FeatureList,
    plan: &MeshPlan,
    sizing: &Sizing,
    sz: &PhysicsSizing,
    active_domains: Option<&[String]>,
    plc_assets: &BTreeMap<String, TaggedPlc>,
) -> Result<NativeMeshTuple, String> {
    let (mesh, labels, eval, adapt, pml_rep, bl_rep, warnings, eff_sz) =
        mesh_for_sizing_native_inner_with_assets_and_active_bl(
            list,
            plan,
            sizing,
            sz,
            active_domains,
            plc_assets,
        )?;
    let wave_sizes: Vec<Option<f64>> = wave_sizes_by_region(&eval, &labels, sizing, &eff_sz)?
        .into_iter()
        .map(|h| h.is_finite().then_some(h))
        .collect();
    let report = crate::meshing::request::summarise_native_mesh_with_bl(
        &mesh,
        &labels,
        &eval,
        plan,
        adapt.as_ref(),
        pml_rep.as_ref(),
        bl_rep.as_ref(),
        &wave_sizes,
        &warnings,
        active_domains,
    );
    let warnings = report.warnings.clone();
    Ok((mesh, labels, eval, adapt, report, warnings))
}

#[allow(dead_code)]
pub(crate) fn mesh_for_sizing_native_inner_with_active(
    list: &FeatureList,
    plan: &MeshPlan,
    sizing: &Sizing,
    sz: &PhysicsSizing,
    active_domains: Option<&[String]>,
) -> Result<NativeSizingRawTuple, String> {
    let empty = BTreeMap::new();
    mesh_for_sizing_native_inner_with_assets_and_active(
        list,
        plan,
        sizing,
        sz,
        active_domains,
        &empty,
    )
}

pub(crate) fn mesh_for_sizing_native_inner_with_assets_and_active(
    list: &FeatureList,
    plan: &MeshPlan,
    sizing: &Sizing,
    sz: &PhysicsSizing,
    active_domains: Option<&[String]>,
    plc_assets: &BTreeMap<String, TaggedPlc>,
) -> Result<NativeSizingRawTuple, String> {
    let (m, labels, eval, adapt, pml_rep, _bl_rep, warnings, eff_sz) =
        mesh_for_sizing_native_inner_with_assets_and_active_bl(
            list,
            plan,
            sizing,
            sz,
            active_domains,
            plc_assets,
        )?;
    Ok((m, labels, eval, adapt, pml_rep, warnings, eff_sz))
}

pub(crate) fn mesh_for_sizing_native_inner_with_assets_and_active_bl(
    list: &FeatureList,
    plan: &MeshPlan,
    sizing: &Sizing,
    sz: &PhysicsSizing,
    active_domains: Option<&[String]>,
    plc_assets: &BTreeMap<String, TaggedPlc>,
) -> Result<NativeSizingBlRawTuple, String> {
    let ev = evaluate_with_assets(list, plc_assets)?;
    check_outward_inline_guard(&ev, plan.pml)?;
    let use_structured = plan.pml.is_structured(!ev.pml_regions().is_empty());
    let mut eff_sz = *sz;
    if use_structured {
        eff_sz.pml_relax = 1.0;
    }
    let labels = ev.label_map().map_err(|e| e.to_string())?;
    let expanded = {
        let names: Vec<&str> = labels.domains.iter().map(|d| d.name.as_str()).collect();
        sizing.expand_wildcards(&names)
    };
    if ev.list.dim == 3 {
        let (m, labels, eval, adapt, pml_rep, bl_rep, warnings) =
            mesh_3d_plan_native_with_bl(ev, plan, Some((&expanded, &eff_sz)), active_domains)?;
        return Ok((m, labels, eval, adapt, pml_rep, bl_rep, warnings, eff_sz));
    }
    let (m, labels_out, eval_out, adapt, pml_rep, warnings) =
        mesh_waves_2d_native(ev, &labels, plan, &expanded, &eff_sz)?;
    Ok((
        m, labels_out, eval_out, adapt, pml_rep, None, warnings, eff_sz,
    ))
}

fn mesh_waves_2d_phys(
    ev0: Evaluated,
    labels: &LabelMap,
    plan: &MeshPlan,
    sizing: &Sizing,
    eff_sz: &PhysicsSizing,
) -> Result<(MeshedGeom, Option<AdaptReport>, bool), String> {
    let mut opts = plan.opts.clone();
    let use_structured = plan.pml.is_structured(!ev0.pml_regions().is_empty());
    let skip = pml_skip_mask(&ev0, use_structured);
    let (g, report) = match plan.mesher {
        Mesher::Simple => {
            if opts.max_cells.is_none() {
                opts.max_cells = Some(effective_simple_max_cells(None));
            }
            let want = wave_sizes_by_region(&ev0, labels, sizing, eff_sz)?;
            let hmin = want
                .iter()
                .enumerate()
                .filter(|&(r, _)| !skip.get(r).copied().unwrap_or(false))
                .map(|(_, &h)| h)
                .fold(f64::INFINITY, f64::min);
            if hmin < opts.h {
                opts.h = hmin;
            }
            (mesh_geom_2d_with_skip(ev0, &opts, &skip)?, None)
        }
        Mesher::Adaptive(a) => {
            let resolve = |n: &str| labels.domain(n);
            let pml: std::collections::HashSet<i32> = ev0
                .pml_regions()
                .iter()
                .map(|p| labels.domains[p.region as usize].id)
                .collect();
            let is_pml = |d: i32| pml.contains(&d);
            let start = mesh_geom_2d_with_skip(ev0, &opts, &skip)?;
            let geo = a_priori_metrics(&start, &opts, &a)?;
            let phys = physics_size::metrics_for::<2>(
                sizing,
                &resolve,
                &start.mesh,
                &is_pml,
                eff_sz,
                opts.h,
            )?;
            let metrics: Vec<Sym<2>> = geo
                .iter()
                .zip(&phys)
                .map(|(g, p)| {
                    // the physics size is scaled like the geometry sizes, so `Adaptive::scale` stays one knob for the whole mesh
                    let p = [
                        [p[0][0] / (a.scale * a.scale), p[0][1] / (a.scale * a.scale)],
                        [p[1][0] / (a.scale * a.scale), p[1][1] / (a.scale * a.scale)],
                    ];
                    intersect(g, &p)
                })
                .collect();
            let (g, r) = adapt_to_metrics(start, &metrics, &a)?;
            (g, Some(r))
        }
    };
    let mut g = g;
    curve_meshed_2d(&mut g, &plan.opts)?;
    Ok((g, report, use_structured))
}

fn mesh_waves_2d(
    ev0: Evaluated,
    labels: &LabelMap,
    plan: &MeshPlan,
    sizing: &Sizing,
    eff_sz: &PhysicsSizing,
) -> Result<(MeshedGeom, Option<AdaptReport>, Option<PmlReport>), String> {
    let (g, report, use_structured) = mesh_waves_2d_phys(ev0, labels, plan, sizing, eff_sz)?;
    if use_structured {
        let (g, pml_rep) = structured_pml_with_curved(g, plan.opts.curved)?;
        Ok((g, report, Some(pml_rep)))
    } else {
        Ok((g, report, None))
    }
}

fn mesh_waves_2d_native(
    ev0: Evaluated,
    labels: &LabelMap,
    plan: &MeshPlan,
    sizing: &Sizing,
    eff_sz: &PhysicsSizing,
) -> Result<NativeRawTuple, String> {
    let (g, report, use_structured) = mesh_waves_2d_phys(ev0, labels, plan, sizing, eff_sz)?;
    if use_structured {
        let (labels, eval, warnings) = (g.labels.clone(), g.eval.clone(), g.warnings.clone());
        match structured_pml_native_with_curved(g, plan.opts.curved)? {
            pml_geom::Native::Unchanged(g_unch, rep) => {
                let m = g_unch.into_exchange_mesh()?;
                Ok((
                    m,
                    g_unch.labels,
                    g_unch.eval,
                    report,
                    Some(rep),
                    g_unch.warnings,
                ))
            }
            pml_geom::Native::Cells(cells, rep) => {
                Ok((Mesh::D2(cells), labels, eval, report, Some(rep), warnings))
            }
        }
    } else {
        let m = g.into_exchange_mesh()?;
        Ok((m, g.labels, g.eval, report, None, g.warnings))
    }
}

/// The element size the waves of `sizing` need in every region of a 3D model, by region index; `f64::INFINITY` where a region carries no
/// wave. Absorbing pieces are relaxed by `sz.pml_relax`.
pub fn wave_sizes_by_region(
    ev: &Evaluated,
    labels: &LabelMap,
    sizing: &Sizing,
    sz: &PhysicsSizing,
) -> Result<Vec<f64>, String> {
    let pml: std::collections::HashSet<i32> = ev
        .pml_regions()
        .iter()
        .map(|p| labels.domains[p.region as usize].id)
        .collect();
    let ids: Vec<i32> = labels.domains.iter().map(|d| d.id).collect();
    let names: Vec<&str> = labels.domains.iter().map(|d| d.name.as_str()).collect();
    physics_size::cell_sizes_for(
        &sizing.expand_wildcards(&names),
        &|n| labels.domain(n),
        &ids,
        &|d| pml.contains(&d),
        sz,
    )
}

#[allow(clippy::too_many_arguments)]
fn try_mesh_3d_via_cdt_raw(
    ev: &Evaluated,
    labels: &LabelMap,
    plc: &geom::surface3::TaggedPlc,
    plan: &MeshPlan,
    waves: Option<(&Sizing, &PhysicsSizing)>,
    want: &[f64],
    skip: &[bool],
    use_structured: bool,
) -> Result<
    (
        SimplexMesh,
        Option<crate::adapt::topo3::TaggedTopo3>,
        Vec<String>,
    ),
    String,
> {
    let nr = ev.regions().len();
    let mut region_h = vec![plan.opts.h; nr];
    if !use_structured {
        for p in ev.pml_regions() {
            let r = p.region as usize;
            if r < nr && p.layers > 0.0 && p.thickness > 0.0 {
                region_h[r] = region_h[r].min(p.thickness / p.layers);
            }
        }
    }
    if waves.is_some() && matches!(plan.mesher, Mesher::Simple) {
        for (r, &w) in want.iter().enumerate().take(nr) {
            if w.is_finite() && w > 0.0 {
                region_h[r] = region_h[r].min(w);
            }
        }
    }
    let mut face_h: std::collections::BTreeMap<u32, f64> = std::collections::BTreeMap::new();
    let cx = ev.complex();
    let curved_45deg = geomdrive::is_curved_ho(&plan.opts);
    if plan.opts.max_dev.is_some() || curved_45deg {
        for fi in 0..cx.faces.len() as u32 {
            if let Some(rad) = cx.facet_radius(fi) {
                let mut hc = f64::INFINITY;
                if let Some(md) = plan.opts.max_dev {
                    hc = hc.min(2.0 * (2.0 * rad * md).sqrt());
                }
                if curved_45deg {
                    hc = hc.min(geomdrive::curved_ho_chord_cap(rad));
                }
                if hc.is_finite() && hc > 0.0 {
                    face_h
                        .entry(fi)
                        .and_modify(|h| *h = h.min(hc))
                        .or_insert(hc);
                }
            }
        }
        for (ei, e3) in cx.edges3.iter().enumerate() {
            if let Some(rad) = geomdrive3::edge3_radius(cx, ei) {
                let mut hc = f64::INFINITY;
                if let Some(md) = plan.opts.max_dev {
                    hc = hc.min(2.0 * (2.0 * rad * md).sqrt());
                }
                if curved_45deg {
                    hc = hc.min(geomdrive::curved_ho_chord_cap(rad));
                }
                if hc.is_finite() && hc > 0.0 {
                    for &fi in &e3.faces {
                        face_h
                            .entry(fi)
                            .and_modify(|h| *h = h.min(hc))
                            .or_insert(hc);
                    }
                }
            }
        }
    }
    let mut box_sizes: Vec<cdt3d::BoxSizeRule3> = Vec::new();
    for rule in ev.size_rules() {
        if let Some([b_lo, b_hi]) = rule.region_box {
            if let Some(rh) = rule.h {
                let lo = [
                    b_lo[0].min(b_hi[0]),
                    b_lo[1].min(b_hi[1]),
                    b_lo[2].min(b_hi[2]),
                ];
                let hi = [
                    b_lo[0].max(b_hi[0]),
                    b_lo[1].max(b_hi[1]),
                    b_lo[2].max(b_hi[2]),
                ];
                let rf =
                    (rule.entities.kind == EntityKind::Regions).then(|| rule.entities.ids.clone());
                box_sizes.push((lo, hi, rf, rh));
            }
            continue;
        }
        match rule.entities.kind {
            EntityKind::Regions => {
                if let Some(rh) = rule.h {
                    for &r in &rule.entities.ids {
                        if let Some(slot) = region_h.get_mut(r as usize) {
                            *slot = slot.min(rh);
                        }
                    }
                }
            }
            EntityKind::Faces => {
                for &fi in &rule.entities.ids {
                    let mut hf = face_h.get(&fi).copied().unwrap_or(f64::INFINITY);
                    if let Some(rh) = rule.h {
                        hf = hf.min(rh);
                    }
                    if let (Some(md), Some(rad)) = (rule.max_dev, cx.facet_radius(fi)) {
                        hf = hf.min(2.0 * (2.0 * rad * md).sqrt());
                    }
                    if let Some(md) = rule.max_dev {
                        for (ei, e3) in cx.edges3.iter().enumerate() {
                            if e3.faces.contains(&fi) {
                                if let Some(rad) = geomdrive3::edge3_radius(cx, ei) {
                                    hf = hf.min(2.0 * (2.0 * rad * md).sqrt());
                                }
                            }
                        }
                    }
                    if hf.is_finite() && hf > 0.0 {
                        face_h.insert(fi, hf);
                    }
                }
            }
            EntityKind::Edges => {
                for &ei in &rule.entities.ids {
                    let mut he = rule.h.unwrap_or(f64::INFINITY);
                    if let (Some(md), Some(rad)) =
                        (rule.max_dev, geomdrive3::edge3_radius(cx, ei as usize))
                    {
                        he = he.min(2.0 * (2.0 * rad * md).sqrt());
                    }
                    if he.is_finite() && he > 0.0 {
                        if let Some(e3) = cx.edges3.get(ei as usize) {
                            for &fi in &e3.faces {
                                face_h
                                    .entry(fi)
                                    .and_modify(|h| *h = h.min(he))
                                    .or_insert(he);
                            }
                        }
                    }
                }
            }
            EntityKind::Vertices => {}
        }
    }

    let mut plc_in =
        cdt3d::plc_input_from_tagged_filtered(plc, ev, labels, &region_h, &face_h, skip);
    plc_in.box_sizes = box_sizes;
    if plc_in.verts.len() < 4 || plc_in.tris.is_empty() {
        return Err("filtered TaggedPlc has fewer than 4 vertices or 0 triangles".into());
    }
    let eff_max_cells = plan
        .opts
        .max_cells
        .unwrap_or_else(|| effective_simple_max_cells(None));
    let (max_refine_points, max_steiner_points) = if let Some(mc) = plan.opts.max_cells {
        ((mc / 3).max(5_000), mc.max(10_000))
    } else {
        (
            (eff_max_cells / 4).max(250_000),
            (eff_max_cells / 2).max(500_000),
        )
    };
    let cdt_opts = cdt3d::Cdt3dOptions {
        max_edge_len: Some(plan.opts.h),
        max_refine_points,
        max_steiner_points,
        ..cdt3d::Cdt3dOptions::default()
    };
    let cdt_out = cdt3d::tetrahedralize_plc(&plc_in, &cdt_opts)?;
    let mut warnings = Vec::new();
    if cdt_out.report.refine_capped {
        let total_steiner = cdt_out.report.steiner_segment_points
            + cdt_out.report.steiner_facet_points
            + cdt_out.report.steiner_interior_points;
        warnings.push(format!(
            "3D Delaunay refinement hit Steiner point cap (interior={}, total={total_steiner}, max_refine_points={max_refine_points}, max_steiner_points={max_steiner_points}); increase h or raise max_cells",
            cdt_out.report.steiner_interior_points,
        ));
    }
    let tags = if matches!(plan.mesher, Mesher::Adaptive(_)) {
        let (_work_mesh, tags) = cdt_out.to_tagged_adapt_mesh(labels)?;
        Some(tags)
    } else {
        None
    };
    let solver_mesh = cdt_out.to_solver_mesh_with_labels(labels)?;
    for &fi in face_h.keys() {
        if let Some(lab) = labels.label_of_edge(fi) {
            let count = solver_mesh
                .facet_labels
                .iter()
                .filter(|&&l| l == lab)
                .count();
            if count > 0 && count < 4 {
                warnings.push(format!(
                    "refined face '{}' (label {lab}) produced only {count} boundary triangle(s); reduce the face Size h or max_dev for port/interface accuracy",
                    cx.facet_name(fi)
                ));
            }
        }
    }
    pml_geom3::verify_tagged_plc_pml_shell_tolerance(ev, labels, &solver_mesh)?;
    Ok((solver_mesh, tags, warnings))
}

fn mesh_3d_physical_interior(
    ev: Evaluated,
    plan: &MeshPlan,
    waves: Option<(&Sizing, &PhysicsSizing)>,
    active_domains: Option<&[String]>,
) -> Result<(MeshedGeom, Option<AdaptReport>, bool), String> {
    let labels = ev.label_map().map_err(|e| e.to_string())?;
    let nr = ev.regions().len();
    let mut use_structured = plan.pml.is_structured(!ev.pml_regions().is_empty());
    let mut skip = pml_skip_mask(&ev, use_structured);
    apply_active_domains_skip(&ev, &labels, active_domains, &mut use_structured, &mut skip);
    let has_bl = !bl3d::collect_boundary_layer_specs(&ev, &labels, &plan.opts, &skip).is_empty();
    let defer_curving = (has_bl && !use_structured)
        || (use_structured && plan.opts.geom_order.is_some_and(|p| p >= 3));
    let mut eff_sz_opt: Option<PhysicsSizing> = None;
    let want = match waves {
        Some((sizing, sz)) => {
            let mut s = *sz;
            if use_structured {
                s.pml_relax = 1.0;
            }
            let v = wave_sizes_by_region(&ev, &labels, sizing, &s)?;
            eff_sz_opt = Some(s);
            v
        }
        None => vec![f64::INFINITY; nr],
    };
    let _ = eff_sz_opt;

    // F2.2 / M5: Dispatch watertight `TaggedPlc` solids (including periodic-orbit models) through
    // pure-Rust `cdt3d` -> `Work3::from_tagged_mesh` -> `Complex3Oracle` -> `curve3` (with diagnostic fallback on error).
    let mut cdt_fallback_warning: Option<String> = None;
    let cdt_outcome = ev
        .tagged_plc()
        .filter(|plc| !plc.tris.is_empty() && plc.watertight_check().is_ok())
        .map(|plc| {
            try_mesh_3d_via_cdt_raw(&ev, &labels, plc, plan, waves, &want, &skip, use_structured)
        });
    if let Some(res) = cdt_outcome {
        match res {
            Ok((solver_mesh, tags, cdt_warnings)) => {
                let cells = Mesh::from_solver_mesh(&solver_mesh)?;
                let g0 = MeshedGeom {
                    mesh: solver_mesh,
                    cells: Some(cells),
                    labels,
                    eval: std::sync::Arc::new(ev),
                    warnings: cdt_warnings,
                };
                let (mut g, report) = match plan.mesher {
                    Mesher::Simple => (g0, None),
                    Mesher::Adaptive(a) => {
                        let tags = tags.expect("Adaptive builds TaggedTopo3");
                        let mut size = adapt3d::vertex_sizes3(&g0, &plan.opts, &a, false)?;
                        if waves.is_some() {
                            let region_of: HashMap<i32, usize> = g0
                                .labels
                                .domains
                                .iter()
                                .map(|d| (d.id, d.region as usize))
                                .collect();
                            let mut vw = vec![f64::INFINITY; g0.mesh.n_points()];
                            for c in 0..g0.mesh.n_cells() {
                                let h = region_of
                                    .get(&g0.mesh.cell_labels[c])
                                    .map_or(f64::INFINITY, |&r| want[r]);
                                for &v in g0.mesh.cell(c) {
                                    vw[v as usize] = vw[v as usize].min(h);
                                }
                            }
                            for (s, w) in size.iter_mut().zip(&vw) {
                                *s = s.min(w * a.scale);
                            }
                        }
                        let metrics: Vec<Sym<3>> = size
                            .iter()
                            .map(|&h| isotropic::<3>(h.max(1e-300)))
                            .collect();
                        let (g_ad, _out_tags, rep) =
                            adapt3d::adapt_tagged_to_metrics3(g0, &tags, &metrics, &a)?;
                        (g_ad, Some(rep))
                    }
                };
                if plan.opts.curved && !defer_curving {
                    curve_meshed_3d(&mut g, &plan.opts, skip)?;
                }
                return Ok((g, report, use_structured));
            }
            Err(err) => {
                cdt_fallback_warning = Some(format!("cdt3d fallback to lattice mesher: {err}"));
            }
        }
    }

    let start_sizes = match plan.mesher {
        Mesher::Simple => Sizes3 {
            region_h: want.clone(),
            skip: skip.clone(),
        },
        Mesher::Adaptive(_) => Sizes3 {
            region_h: vec![],
            skip: skip.clone(),
        },
    };
    // When adaptive meshing or boundary-layer inflation runs, defer curving until after adaptation
    // / BL prism inflation so all Tet and Prism elements are curved and untangled together.
    let curve_after_adapt = plan.opts.curved && matches!(plan.mesher, Mesher::Adaptive(_));
    let mut start_opts = plan.opts.clone();
    if curve_after_adapt || defer_curving {
        start_opts.curved = false;
    }
    if matches!(plan.mesher, Mesher::Simple) && start_opts.max_cells.is_none() {
        start_opts.max_cells = Some(effective_simple_max_cells(None));
    }
    let (mut g, _) = geomdrive3::mesh_geom_3d_with(ev, &start_opts, &start_sizes)?;
    let (mut g, report) = match plan.mesher {
        Mesher::Simple => (g, None),
        Mesher::Adaptive(a) => {
            // Discard pre-adaptation seed-mesh volume/facet audit warnings; the final adapted mesh
            // is audited in `summarise_native_mesh` after metric adaptation and surface projection.
            g.warnings.clear();
            let geo = adapt3d::vertex_sizes3(&g, &plan.opts, &a, false)?;
            let mut size = geo;
            if waves.is_some() {
                let region_of: HashMap<i32, usize> = g
                    .labels
                    .domains
                    .iter()
                    .map(|d| (d.id, d.region as usize))
                    .collect();
                let mut vw = vec![f64::INFINITY; g.mesh.n_points()];
                for c in 0..g.mesh.n_cells() {
                    let h = region_of
                        .get(&g.mesh.cell_labels[c])
                        .map_or(f64::INFINITY, |&r| want[r]);
                    for &v in g.mesh.cell(c) {
                        vw[v as usize] = vw[v as usize].min(h);
                    }
                }
                for (s, w) in size.iter_mut().zip(&vw) {
                    *s = s.min(w * a.scale);
                }
            }
            let metrics: Vec<Sym<3>> = size
                .iter()
                .map(|&h| isotropic::<3>(h.max(1e-300)))
                .collect();
            let (g, r) = adapt3d::adapt_to_metrics3(g, &metrics, &a)?;
            (g, Some(r))
        }
    };
    if let Some(w) = cdt_fallback_warning {
        g.warnings.push(w);
    }
    if curve_after_adapt && !defer_curving {
        curve_meshed_3d(&mut g, &plan.opts, skip)?;
    }
    Ok((g, report, use_structured))
}

/// Whether the BCC lattice mesher (`mesher3d`) reproduces a prismatic stack cleanly: every layer that holds meshed cells fills the same
/// rectangular footprint without empty gaps or holes. Anything with a step, notch, cavity, or non-rectangular outer footprint has a
/// concave crease or a feature edge off the lattice lines, which isosurface stuffing chamfers: wall facets tilt off their plane and the
/// drawn area is lost (C3). Such stacks are meshed by the conformal prism mesher instead, which keeps every drawn face exact.
fn stack_fits_lattice_exactly(
    st: &geom::stack::LayerStack,
    is_meshable: &dyn Fn(u32) -> bool,
) -> bool {
    let n_cell = st.overlay.regions.len();
    let active: Vec<usize> = (0..n_cell)
        .filter(|&c| {
            st.layers.iter().any(|l| {
                l.region_of
                    .get(c)
                    .copied()
                    .flatten()
                    .is_some_and(is_meshable)
            })
        })
        .collect();
    if active.is_empty() {
        return true;
    }
    for l in &st.layers {
        let regs: Vec<Option<u32>> = active
            .iter()
            .map(|&c| {
                l.region_of
                    .get(c)
                    .copied()
                    .flatten()
                    .filter(|&r| is_meshable(r))
            })
            .collect();
        if regs.iter().all(|r| r.is_none()) {
            continue;
        }
        if regs.iter().any(|r| r.is_none()) {
            return false;
        }
    }
    let mut bb = geom::math::Aabb::EMPTY;
    let mut area = 0.0;
    for &c in &active {
        bb = bb.union(&st.overlay.regions[c].bbox);
        area += st.overlay.regions[c].measure.abs();
    }
    let rect = (bb.hi[0] - bb.lo[0]) * (bb.hi[1] - bb.lo[1]);
    rect > 0.0 && (area - rect).abs() <= 1e-9 * rect
}

/// Whether the plan of a stack has a round or elliptical wall, whose rim the lattice mesher chamfers where it meets a cap.
fn stack_has_curved_wall(st: &geom::stack::LayerStack) -> bool {
    use geom::curve::Curve;
    st.overlay.edges.iter().any(|e| {
        matches!(
            st.overlay.curves.get(e.curve as usize),
            Some(Curve::Circle { .. } | Curve::Ellipse { .. })
        )
    })
}

fn layer_has_union_hole(st: &geom::stack::LayerStack) -> bool {
    use std::collections::{BTreeMap, VecDeque};

    let n_reg = st.overlay.regions.len();
    if n_reg == 0 {
        return false;
    }

    for l in &st.layers {
        let active: Vec<bool> = (0..n_reg)
            .map(|c| l.region_of.get(c).copied().flatten().is_some())
            .collect();
        if !active.iter().any(|&a| a) {
            continue;
        }

        let mut cell_adj = vec![Vec::new(); n_reg];
        let mut ext_edges = Vec::new();
        for (ei, e) in st.overlay.edges.iter().enumerate() {
            let la = e
                .left
                .is_some_and(|c| active.get(c as usize).copied().unwrap_or(false));
            let ra = e
                .right
                .is_some_and(|c| active.get(c as usize).copied().unwrap_or(false));
            if la && ra {
                let (lc, rc) = (e.left.unwrap() as usize, e.right.unwrap() as usize);
                if lc != rc {
                    cell_adj[lc].push(rc);
                    cell_adj[rc].push(lc);
                }
            } else if la ^ ra {
                ext_edges.push(ei);
            }
        }

        let mut cell_vis = vec![false; n_reg];
        let mut n_cell_comps = 0usize;
        let mut cq = VecDeque::new();
        for start in 0..n_reg {
            if !active[start] || cell_vis[start] {
                continue;
            }
            n_cell_comps += 1;
            cell_vis[start] = true;
            cq.push_back(start);
            while let Some(c) = cq.pop_front() {
                for &nc in &cell_adj[c] {
                    if !cell_vis[nc] {
                        cell_vis[nc] = true;
                        cq.push_back(nc);
                    }
                }
            }
        }

        let mut vert_to_ext: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for (idx, &ei) in ext_edges.iter().enumerate() {
            let e = &st.overlay.edges[ei];
            vert_to_ext.entry(e.v0).or_default().push(idx);
            if e.v1 != e.v0 {
                vert_to_ext.entry(e.v1).or_default().push(idx);
            }
        }
        let mut edge_vis = vec![false; ext_edges.len()];
        let mut n_bnd_comps = 0usize;
        let mut eq = VecDeque::new();
        for start in 0..ext_edges.len() {
            if edge_vis[start] {
                continue;
            }
            n_bnd_comps += 1;
            edge_vis[start] = true;
            eq.push_back(start);
            while let Some(idx) = eq.pop_front() {
                let e = &st.overlay.edges[ext_edges[idx]];
                for v in [e.v0, e.v1] {
                    if let Some(nbrs) = vert_to_ext.get(&v) {
                        for &n_idx in nbrs {
                            if !edge_vis[n_idx] {
                                edge_vis[n_idx] = true;
                                eq.push_back(n_idx);
                            }
                        }
                    }
                }
            }
        }

        if n_bnd_comps > n_cell_comps {
            return true;
        }
    }

    false
}

pub(crate) fn uses_prismatic_stack_mesher(
    ev: &Evaluated,
    plan: &MeshPlan,
    use_structured: bool,
) -> bool {
    uses_prismatic_stack_mesher_with_active(ev, plan, use_structured, None)
}

pub(crate) fn uses_prismatic_stack_mesher_with_active(
    ev: &Evaluated,
    plan: &MeshPlan,
    use_structured: bool,
    active_domains: Option<&[String]>,
) -> bool {
    let cx = ev.complex();
    if cx.has_sheets() {
        return cx.stack.is_some();
    }
    let Some(st) = cx.stack.as_ref() else {
        return false;
    };
    let all_stack_faces = cx.faces.iter().all(|f| {
        matches!(
            f.geom,
            geom::complex::FaceGeom::Cap { .. } | geom::complex::FaceGeom::Lateral { .. }
        )
    });
    if !all_stack_faces {
        return false;
    }
    if use_structured
        && ev
            .pml_regions()
            .iter()
            .any(|p| p.coord == geom::model::PmlCoordKind::Cylindrical && p.r_in > 0.0)
    {
        return true;
    }
    if st.overlay.regions.is_empty() {
        return false;
    }
    let nr = ev.regions().len();
    let mut skip_reg = vec![false; nr];
    if use_structured {
        for p in ev.pml_regions() {
            if (p.region as usize) < nr {
                skip_reg[p.region as usize] = true;
            }
        }
    }
    let is_meshable = |r: u32| -> bool {
        let idx = r as usize;
        idx < nr
            && !skip_reg[idx]
            && !matches!(
                ev.regions()[idx].kind,
                geom::model::RegionKind::Hole | geom::model::RegionKind::Void
            )
    };
    let wants_bl = plan.opts.boundary_layers.is_some_and(|n| n > 0)
        || ev.size_rules().iter().any(|r| {
            r.boundary_layers.is_some() || r.first_layer.is_some() || r.growth_ratio.is_some()
        });
    let has_box_or_vert_size = ev
        .size_rules()
        .iter()
        .any(|r| r.region_box.is_some() || r.entities.kind == geom::select::EntityKind::Vertices);
    // The prism mesher pairs the side walls of a cell that repeats in the plane of a Z stack; it does not pair other faces.
    let in_plane_periodic = st.axis == geom::model::Axis::Z
        && ev
            .periodic_pairs()
            .iter()
            .all(|pp| pp.translation[2].abs() <= cx.tol);
    if active_domains.is_none() && (ev.periodic_pairs().is_empty() || in_plane_periodic) {
        // A free (unswept) prismatic stack that the lattice cannot fit exactly goes to the conformal prism mesher, so
        // planar walls keep exact facets in their plane (C3: `symmetry` on `outer & plane(..)` of a notched film).
        let all_planar = (0..cx.faces.len() as u32).all(|fi| cx.facet_kind(fi) == "plane");
        if (matches!(plan.mesher, Mesher::Simple) || all_planar)
            && !wants_bl
            && !has_box_or_vert_size
            && !stack_fits_lattice_exactly(st, &is_meshable)
        {
            return true;
        }
        // Route pure-prismatic stacks with holed/annular faces or z-sandwiched cavities
        // (such as coaxial lines, through-vias, or hollow bores) through the conformal 2.5D prism-split
        // mesher so sharp hole rims are never chamfered by the BCC lattice fallback.
        let has_holed_cap = layer_has_union_hole(st);
        let has_z_cavity = (0..st.overlay.regions.len()).any(|c| {
            let mut saw_solid_below = false;
            let mut saw_void_after_solid = false;
            for l in &st.layers {
                if l.region_of.get(c).copied().flatten().is_some() {
                    if saw_void_after_solid {
                        return true;
                    }
                    saw_solid_below = true;
                } else if saw_solid_below {
                    saw_void_after_solid = true;
                }
            }
            false
        });
        if has_holed_cap || has_z_cavity {
            return true;
        }
    }
    // Route Z-axis planar layered stacks (`Cap | Lateral` only, full overlay present, no lateral periodic
    // walls unless a curved wall needs them, no `active_domains` filtering) to the graded prismatic slab
    // mesher when either an active Z-slab is thin (`< 0.5 * opts.h`) or a region `SizeRule` sets `min_layers > 0` or `h < 0.5 * opts.h`.
    if active_domains.is_some() || st.axis != geom::model::Axis::Z {
        return false;
    }
    let has_lateral_periodic = ev
        .periodic_pairs()
        .iter()
        .any(|pp| pp.translation[0].abs() > cx.tol || pp.translation[1].abs() > cx.tol);
    if has_lateral_periodic && !(in_plane_periodic && stack_has_curved_wall(st)) {
        return false;
    }
    let h_half = 0.5 * plan.opts.h;
    let has_thin_slab = st.layers.iter().any(|l| {
        let span = l.z1 - l.z0;
        span > 0.0 && span < h_half && l.region_of.iter().flatten().any(|&r| is_meshable(r))
    });
    let has_region_rule = ev.size_rules().iter().any(|rule| {
        rule.region_box.is_none()
            && rule.entities.kind == geom::select::EntityKind::Regions
            && rule.entities.ids.iter().any(|&r| is_meshable(r))
            && (rule.min_layers.is_some_and(|ml| ml > 0.0)
                || rule.h.is_some_and(|rh| rh > 0.0 && rh < h_half))
    });
    has_thin_slab || has_region_rule
}

fn apply_3d_bl_and_curve(
    cm: &mut CellMesh<3>,
    eval: &Evaluated,
    labels: &LabelMap,
    plan: &MeshPlan,
    active_domains: Option<&[String]>,
    use_structured: bool,
) -> Result<Option<bl3d::BlReport>, String> {
    let mut eff_structured = use_structured;
    let mut skip = pml_skip_mask(eval, eff_structured);
    apply_active_domains_skip(eval, labels, active_domains, &mut eff_structured, &mut skip);
    let specs = bl3d::collect_boundary_layer_specs(eval, labels, &plan.opts, &skip);
    if specs.is_empty() {
        return Ok(None);
    }
    let bl_rep = bl3d::inflate_boundary_layers(cm, &specs)?;
    if plan.opts.curved {
        let dom = geomdrive3::GeomDomain3::new_with(
            eval,
            labels,
            plan.opts.h,
            &Sizes3 {
                region_h: vec![],
                skip,
            },
        )?;
        if let Some(p) = plan.opts.geom_order.filter(|&p| p >= 3) {
            let _ = crate::meshing::curve_ho::curve_high_order_3d(
                cm,
                &dom,
                eval.complex3(),
                Some(labels),
                p,
                false,
            );
        } else {
            curve3::curve_cell_mesh_3d(cm, &dom, eval.complex3(), Some(labels));
        }
    }
    Ok(Some(bl_rep))
}

fn apply_3d_bl_to_meshed(
    g: &mut MeshedGeom,
    plan: &MeshPlan,
    active_domains: Option<&[String]>,
    use_structured: bool,
) -> Result<Option<bl3d::BlReport>, String> {
    let mut eff_structured = use_structured;
    let mut skip = pml_skip_mask(&g.eval, eff_structured);
    apply_active_domains_skip(
        &g.eval,
        &g.labels,
        active_domains,
        &mut eff_structured,
        &mut skip,
    );
    if bl3d::collect_boundary_layer_specs(&g.eval, &g.labels, &plan.opts, &skip).is_empty() {
        return Ok(None);
    }
    let mut cm = match g.cells.take() {
        Some(Mesh::D3(c)) => c,
        Some(Mesh::D2(_)) => return Err("expected 3D cell mesh".into()),
        None => match Mesh::from_solver_mesh(&g.mesh)? {
            Mesh::D3(c) => c,
            Mesh::D2(_) => return Err("expected 3D cell mesh".into()),
        },
    };
    let bl_rep = apply_3d_bl_and_curve(
        &mut cm,
        &g.eval,
        &g.labels,
        plan,
        active_domains,
        use_structured,
    )?;
    if cm.n_points() == g.mesh.n_points() && cm.types.iter().all(|&t| t == CellType::Tet) {
        g.mesh.set_edge_nodes(&cm.edge_nodes);
    }
    g.cells = Some(Mesh::D3(cm));
    Ok(bl_rep)
}

/// Meshes a 3D model (ADR 40, 50, 51, 52), returning `(MeshedGeom, adapt, pml, bl)`.
fn mesh_3d_plan_with_bl(
    ev: Evaluated,
    plan: &MeshPlan,
    waves: Option<(&Sizing, &PhysicsSizing)>,
) -> Result<MeshedBlTuple, String> {
    let use_structured = plan.pml.is_structured(!ev.pml_regions().is_empty());
    if uses_prismatic_stack_mesher(&ev, plan, use_structured) {
        let (g, report, pml_rep) = sheet3d::mesh_sheet_stack_3d_with_pml(ev, plan, waves)?;
        return Ok((g, report, pml_rep, None));
    }
    let (mut g, report, use_structured) = mesh_3d_physical_interior(ev, plan, waves, None)?;
    if use_structured {
        let (mut g, pml_rep) = pml_geom3::structured_pml_3d_with_curved(g, plan.opts.curved)?;
        let bl_rep = apply_3d_bl_to_meshed(&mut g, plan, None, true)?;
        Ok((g, report, Some(pml_rep), bl_rep))
    } else {
        let bl_rep = apply_3d_bl_to_meshed(&mut g, plan, None, false)?;
        Ok((g, report, None, bl_rep))
    }
}

fn mesh_3d_plan_native_with_bl(
    ev: Evaluated,
    plan: &MeshPlan,
    waves: Option<(&Sizing, &PhysicsSizing)>,
    active_domains: Option<&[String]>,
) -> Result<NativeBlRawTuple, String> {
    let use_structured = plan.pml.is_structured(!ev.pml_regions().is_empty());
    if uses_prismatic_stack_mesher_with_active(&ev, plan, use_structured, active_domains) {
        let (m, labels, eval, report, pml_rep, warnings) =
            sheet3d::mesh_sheet_stack_3d_native(ev, plan, waves)?;
        return Ok((m, labels, eval, report, pml_rep, None, warnings));
    }
    let (mut g, report, use_structured) =
        mesh_3d_physical_interior(ev, plan, waves, active_domains)?;
    if use_structured {
        let (labels, eval, mut warnings) = (g.labels.clone(), g.eval.clone(), g.warnings.clone());
        match pml_geom3::structured_pml_3d_native_with_curved(g, plan.opts.curved)? {
            pml_geom3::Native3::Unchanged(mut g_unch, rep) => {
                let bl_rep = apply_3d_bl_to_meshed(&mut g_unch, plan, active_domains, true)?;
                if bl_rep.is_none()
                    && plan.opts.curved
                    && plan.opts.geom_order.is_some_and(|p| p >= 3)
                    && g_unch.cells.as_ref().is_none_or(|c| match c {
                        Mesh::D3(cm) => cm.geom_order() < 3,
                        _ => false,
                    })
                {
                    let skip = pml_skip_mask(&g_unch.eval, true);
                    curve_meshed_3d(&mut g_unch, &plan.opts, skip)?;
                }
                let m = g_unch.into_exchange_mesh()?;
                Ok((
                    m,
                    g_unch.labels,
                    g_unch.eval,
                    report,
                    Some(rep),
                    bl_rep,
                    g_unch.warnings,
                ))
            }
            pml_geom3::Native3::Cells(mut cells, rep) => {
                let bl_rep =
                    apply_3d_bl_and_curve(&mut cells, &eval, &labels, plan, active_domains, true)?;
                if bl_rep.is_none() && plan.opts.curved {
                    if let Some(p) = plan.opts.geom_order.filter(|&p| p >= 3) {
                        let mut eff_structured = true;
                        let mut skip = pml_skip_mask(&eval, eff_structured);
                        apply_active_domains_skip(
                            &eval,
                            &labels,
                            active_domains,
                            &mut eff_structured,
                            &mut skip,
                        );
                        let dom = geomdrive3::GeomDomain3::new_with(
                            &eval,
                            &labels,
                            plan.opts.h,
                            &Sizes3 {
                                region_h: vec![],
                                skip,
                            },
                        )?
                        .with_max_dev_and_curved_ho(plan.opts.max_dev, true);
                        let ho_rep = crate::meshing::curve_ho::curve_high_order_3d(
                            &mut cells,
                            &dom,
                            eval.complex3(),
                            Some(&labels),
                            p,
                            false,
                        );
                        warnings.extend(ho_rep.warnings);
                    }
                }
                Ok((
                    Mesh::D3(cells),
                    labels,
                    eval,
                    report,
                    Some(rep),
                    bl_rep,
                    warnings,
                ))
            }
        }
    } else {
        let bl_rep = apply_3d_bl_to_meshed(&mut g, plan, active_domains, false)?;
        let m = g.into_exchange_mesh()?;
        Ok((m, g.labels, g.eval, report, None, bl_rep, g.warnings))
    }
}

/// The isotropic metric at every vertex of a meshed model that the model itself asks for: the size of the region(s) the vertex belongs
/// to, the `Size` rules of the edges it lies on, and on a curved edge the size at which a chord stays within `max_dev` of the curve. All
/// times `a.scale`.
pub fn a_priori_metrics(
    g: &MeshedGeom,
    opts: &GeomMeshOpts,
    a: &Adaptive,
) -> Result<Vec<Sym<2>>, String> {
    Ok(vertex_sizes(g, opts, a, false)?
        .iter()
        .map(|&h| isotropic::<2>(h.max(1e-300)))
        .collect())
}

/// The sizes the geometry insists on whatever the solution does: `Size` rules on regions and edges, the layers of an absorbing region, and
/// the curvature limit of the edges. Everywhere else the size is the global `opts.h` (a ceiling). Used as the floor of an estimator metric.
pub fn geometry_floor(
    g: &MeshedGeom,
    opts: &GeomMeshOpts,
    a: &Adaptive,
) -> Result<Vec<Sym<2>>, String> {
    Ok(vertex_sizes(g, opts, a, true)?
        .iter()
        .map(|&h| isotropic::<2>(h.max(1e-300)))
        .collect())
}

fn vertex_sizes(
    g: &MeshedGeom,
    opts: &GeomMeshOpts,
    a: &Adaptive,
    geometry_only: bool,
) -> Result<Vec<f64>, String> {
    if !(a.scale > 0.0 && a.scale.is_finite()) {
        return Err("the adaptation scale must be positive".into());
    }
    let ev = &g.eval;
    let m = &g.mesh;
    let pml_doms: std::collections::HashSet<i32> = ev
        .pml_regions()
        .iter()
        .map(|p| g.labels.domains[p.region as usize].id)
        .collect();
    let has_pml_cells = !pml_doms.is_empty() && m.cell_labels.iter().any(|l| pml_doms.contains(l));
    let skip = pml_skip_mask(ev, !pml_doms.is_empty() && !has_pml_cells);
    let sizes = size_map_with_skip(ev, opts.h, &skip);
    let max_dev = opts.max_dev.unwrap_or(opts.h / 50.0);
    // region index of a domain label
    let region_of: HashMap<i32, usize> = g
        .labels
        .domains
        .iter()
        .map(|d| (d.id, d.region as usize))
        .collect();
    let mut vh = vec![f64::INFINITY; m.n_points()];
    for c in 0..m.n_cells() {
        let mut h = region_of
            .get(&m.cell_labels[c])
            .map_or(opts.h, |&r| sizes.region_h[r]);
        if geometry_only && h >= opts.h * 0.999 {
            h = opts.h;
        }
        for &v in m.cell(c) {
            vh[v as usize] = vh[v as usize].min(h);
        }
    }
    // vertices on a boundary or an interface: the only ones an edge rule or a curvature limit can concern
    let constrained = constrained_vertices(m);
    let (lo, hi) = m.bbox();
    let tol = 1e-6 * (hi[0] - lo[0]).max(hi[1] - lo[1]).max(opts.h * 1e-3);
    let curved_45deg = geomdrive::is_curved_ho(opts);
    for (i, ed) in ev.edges().iter().enumerate() {
        let curved = ev.min_radius_of_curvature(i as u32).is_finite();
        let mut h_edge = sizes.edge_rule[i].unwrap_or(f64::INFINITY);
        if curved {
            let r = ev.min_radius_of_curvature(i as u32);
            h_edge = h_edge.min(2.0 * (2.0 * r * max_dev).sqrt());
            if curved_45deg {
                h_edge = h_edge.min(geomdrive::curved_ho_chord_cap(r));
            }
        }
        if !h_edge.is_finite() {
            continue;
        }
        let (blo, bhi) = (ed.bbox.lo, ed.bbox.hi);
        for &v in &constrained {
            let p = [m.points[2 * v as usize], m.points[2 * v as usize + 1]];
            if p[0] < blo[0] - tol
                || p[0] > bhi[0] + tol
                || p[1] < blo[2] - tol
                || p[1] > bhi[2] + tol
            {
                continue;
            }
            let (q, _) = ev.edge_closest(i as u32, [p[0], 0.0, p[1]]);
            if (q[0] - p[0]).hypot(q[2] - p[1]) <= tol {
                vh[v as usize] = vh[v as usize].min(h_edge);
            }
        }
    }
    Ok(vh.iter().map(|&h| h * a.scale).collect())
}

/// Vertices of the mesh that lie on a boundary facet or between cells of different domains.
fn constrained_vertices(m: &SimplexMesh) -> Vec<u32> {
    let mut seen: HashMap<(u32, u32), (u32, i32)> = HashMap::new();
    let mut out = vec![false; m.n_points()];
    for c in 0..m.n_cells() {
        let v = m.cell(c);
        for k in 0..3 {
            let (a, b) = (v[k].min(v[(k + 1) % 3]), v[k].max(v[(k + 1) % 3]));
            match seen.get_mut(&(a, b)) {
                None => {
                    seen.insert((a, b), (1, m.cell_labels[c]));
                }
                Some(e) => {
                    if e.1 != m.cell_labels[c] {
                        e.0 = 1;
                        e.1 = i32::MIN;
                    } else {
                        e.0 += 1;
                    }
                }
            }
        }
    }
    for ((a, b), (n, l)) in seen {
        if n == 1 || l == i32::MIN {
            out[a as usize] = true;
            out[b as usize] = true;
        }
    }
    (0..m.n_points() as u32)
        .filter(|&v| out[v as usize])
        .collect()
}

/// Adapts a meshed model to a metric given at every vertex of its mesh. The metrics are graded and interpolated on the old mesh; the
/// vertices of the geometry stay, boundary and interface vertices are kept on the exact edges, and the labels of cells and facets are
/// carried through.
pub fn adapt_to_metrics(
    g: MeshedGeom,
    metrics: &[Sym<2>],
    a: &Adaptive,
) -> Result<(MeshedGeom, AdaptReport), String> {
    if g.mesh.dim != 2 {
        return Err("adaptation works on 2D meshes".into());
    }
    if metrics.len() != g.mesh.n_points() {
        return Err(format!(
            "{} metrics for {} vertices",
            metrics.len(),
            g.mesh.n_points()
        ));
    }
    let old = simplex_to_adapt::<2>(&g.mesh)?;
    let field = BackgroundMetric2::new_graded(&old, metrics, a.grade);
    adapt_to_field(g, &field, a)
}

/// Adapts a meshed model to a metric field defined anywhere in the plane, for example the final metric of an earlier, slightly different
/// model (`BackgroundMetric2` on that model's mesh). Same guarantees as `adapt_to_metrics`.
pub fn adapt_to_field(
    g: MeshedGeom,
    field: &dyn MetricField<2>,
    a: &Adaptive,
) -> Result<(MeshedGeom, AdaptReport), String> {
    if g.mesh.dim != 2 {
        return Err("adaptation works on 2D meshes".into());
    }
    let old = simplex_to_adapt::<2>(&g.mesh)?;
    let mut opts = AdaptOptions {
        max_cells: a.max_cells,
        ..AdaptOptions::default()
    };
    opts.topo.fixed_vertices = geometry_vertices(&g);
    opts.topo.frozen_labels = periodic_labels(&g);
    let mut interior_sheets: Vec<i32> = g
        .eval
        .edges()
        .iter()
        .enumerate()
        .filter(|(_, ed)| {
            ed.is_sheet() || (ed.is_imprint() && ed.left == ed.right && ed.left.is_some())
        })
        .filter_map(|(i, _)| g.labels.label_of_edge(i as u32))
        .collect();
    interior_sheets.sort_unstable();
    interior_sheets.dedup();
    opts.topo.interior_sheet_labels = interior_sheets;
    let result = {
        let ev = &g.eval;
        let labels = &g.labels;
        adapt2_with(&old, field, &opts, |w| {
            GeomOracle2::from_work(ev, labels, w)
        })?
    };
    let mesh = simplex_from_adapt(&result.mesh);
    let cells = Mesh::from_solver_mesh(&mesh)?;
    Ok((
        MeshedGeom {
            mesh,
            cells: Some(cells),
            labels: g.labels,
            eval: g.eval,
            warnings: g.warnings,
        },
        result.report,
    ))
}

/// Boundary labels of the edges (2D) or faces (3D) that take part in a periodic pair of the model. Their chains or patches stay
/// exactly as the start mesh has them, so the two sides of a pair keep matching vertex for vertex.
pub(crate) fn periodic_labels(g: &MeshedGeom) -> Vec<i32> {
    let mut v: Vec<i32> = vec![];
    for p in g.eval.periodic_pairs() {
        for set in [&p.a, &p.b] {
            if matches!(set.kind, EntityKind::Edges | EntityKind::Faces) {
                v.extend(set.ids.iter().filter_map(|&e| g.labels.label_of_edge(e)));
            }
        }
    }
    v.sort_unstable();
    v.dedup();
    v
}

/// Indices of the mesh vertices that sit on a vertex of the geometry.
fn geometry_vertices(g: &MeshedGeom) -> Vec<u32> {
    let m = &g.mesh;
    let (lo, hi) = m.bbox();
    let scale = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(1e-300);
    let tol = 1e-7 * scale;
    let mut out = vec![];
    for gv in g.eval.vertices() {
        let q = [gv.p[0], gv.p[2]];
        let best = (0..m.n_points())
            .map(|i| {
                (
                    i,
                    (m.points[2 * i] - q[0]).hypot(m.points[2 * i + 1] - q[1]),
                )
            })
            .min_by(|a, b| a.1.total_cmp(&b.1));
        if let Some((i, d)) = best {
            if d <= tol {
                out.push(i as u32);
            }
        }
    }
    out
}

/// The exact geometry as the oracle of the adaptation: where a vertex of a boundary or interface chain may go is the closest point on
/// the geom edge(s) of that chain, so refinement converges to the true circle or ellipse instead of the chord polygon it started from.
pub struct GeomOracle2<'a> {
    ev: &'a Evaluated,
    /// geom edges of every chain of the working mesh
    cands: Vec<Vec<u32>>,
}

impl<'a> GeomOracle2<'a> {
    pub fn from_work(ev: &'a Evaluated, labels: &LabelMap, w: &Work2) -> Self {
        let domain_of: Vec<i32> = {
            let mut v = vec![i32::MIN; ev.regions().len()];
            for d in &labels.domains {
                v[d.region as usize] = d.id;
            }
            v
        };
        let side = |r: Option<u32>| r.map_or(i32::MIN, |r| domain_of[r as usize]);
        let cands = w
            .chains
            .iter()
            .map(|c| match c.sig {
                Sig::Bnd(l) | Sig::Sheet(l) => labels.edges_of_label(l),
                Sig::Iface(a, b) => ev
                    .edges()
                    .iter()
                    .enumerate()
                    .filter(|(_, e)| {
                        let (l, r) = (side(e.left), side(e.right));
                        (l == a && r == b) || (l == b && r == a)
                    })
                    .map(|(i, _)| i as u32)
                    .collect(),
            })
            .collect();
        GeomOracle2 { ev, cands }
    }
}

impl Geometry2 for GeomOracle2<'_> {
    fn project(&self, p: [f64; 2], chain: u32) -> [f64; 2] {
        let mut best = (f64::INFINITY, p);
        for &e in &self.cands[chain as usize] {
            let bb = &self.ev.edges()[e as usize].bbox;
            // distance from the point to the box of the edge is a lower bound of the distance to the edge
            let dx = (bb.lo[0] - p[0]).max(p[0] - bb.hi[0]).max(0.0);
            let dz = (bb.lo[2] - p[1]).max(p[1] - bb.hi[2]).max(0.0);
            if dx.hypot(dz) >= best.0 {
                continue;
            }
            let (q, _) = self.ev.edge_closest(e, [p[0], 0.0, p[1]]);
            let d = (q[0] - p[0]).hypot(q[2] - p[1]);
            if d < best.0 {
                best = (d, [q[0], q[2]]);
            }
        }
        best.1
    }
}

// ------------------------------------------------------------------ caching

/// How a cached request was answered.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Reuse {
    /// the same model and plan as an earlier request: nothing was recomputed
    Hit,
    /// meshed afresh; `change` says how the model differs from the one meshed just before (`None` for the first request), which is what
    /// a mesh morph could use to skip the remeshing
    Meshed { change: Option<ChangeKind> },
}

/// Counters of a `MeshCache`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CacheStats {
    pub requests: usize,
    pub hits: usize,
    pub eval_seconds: f64,
    pub mesh_seconds: f64,
}

/// Meshes a series of related models (a parameter sweep, a refinement study, the same model for several physics) without repeating work.
///
/// * One geom `Evaluator` lives as long as the cache, so the primitives and pair intersections of features that did not change are reused
///   between evaluations.
/// * The 2D meshed model of every recent request is kept under the model and plan that made it; asking again, or extruding the same section
///   through different layers (`mesh_extruded`), costs a copy of the arrays.
///
/// The cache is keyed by content (the serialised feature list and the plan), never by identity, so equal models made separately hit.
pub struct MeshCache {
    evaluator: Evaluator,
    entries: Vec<(String, MeshedGeom)>,
    capacity: usize,
    last_eval: Option<std::sync::Arc<Evaluated>>,
    last_mesh: Option<MeshedGeom>,
    last_plan: Option<MeshPlan>,
    z_reuses: usize,
    morph_reuses: usize,
    pub stats: CacheStats,
}

impl Default for MeshCache {
    fn default() -> Self {
        MeshCache::new(8)
    }
}

/// Piecewise-linearly remaps coordinate `z` from strictly ascending `old_levels` to `new_levels`.
fn remap_z_piecewise(z: f64, old_levels: &[f64], new_levels: &[f64]) -> f64 {
    let n = old_levels.len();
    debug_assert!(n >= 2 && n == new_levels.len());
    if z <= old_levels[0] {
        let dz = old_levels[1] - old_levels[0];
        let t = (z - old_levels[0]) / dz;
        return new_levels[0] + t * (new_levels[1] - new_levels[0]);
    }
    if z >= old_levels[n - 1] {
        let dz = old_levels[n - 1] - old_levels[n - 2];
        let t = (z - old_levels[n - 2]) / dz;
        return new_levels[n - 2] + t * (new_levels[n - 1] - new_levels[n - 2]);
    }
    for i in 0..(n - 1) {
        if z <= old_levels[i + 1] {
            let dz = old_levels[i + 1] - old_levels[i];
            let t = ((z - old_levels[i]) / dz).clamp(0.0, 1.0);
            return new_levels[i] + t * (new_levels[i + 1] - new_levels[i]);
        }
    }
    new_levels[n - 1]
}

fn tet_scaled_jacobian_3d(p0: [f64; 3], p1: [f64; 3], p2: [f64; 3], p3: [f64; 3]) -> (f64, f64) {
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let norm = |a: [f64; 3]| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    let e01 = sub(p1, p0);
    let e02 = sub(p2, p0);
    let e03 = sub(p3, p0);
    let vol6 = e01[0] * (e02[1] * e03[2] - e02[2] * e03[1])
        - e01[1] * (e02[0] * e03[2] - e02[2] * e03[0])
        + e01[2] * (e02[0] * e03[1] - e02[1] * e03[0]);
    if !(vol6 > 0.0 && vol6.is_finite()) {
        return (vol6, 0.0);
    }
    let num = std::f64::consts::SQRT_2 * vol6;
    let l01 = norm(e01);
    let l02 = norm(e02);
    let l03 = norm(e03);
    let l12 = norm(sub(p2, p1));
    let l13 = norm(sub(p3, p1));
    let l23 = norm(sub(p3, p2));
    let mut min_j = f64::INFINITY;
    for prod in [
        l01 * l02 * l03,
        l01 * l12 * l13,
        l02 * l12 * l23,
        l03 * l13 * l23,
    ] {
        if !(prod > 0.0) {
            return (vol6, 0.0);
        }
        min_j = min_j.min(num / prod);
    }
    (vol6, min_j)
}

fn tri_quality_2d(p0: [f64; 2], p1: [f64; 2], p2: [f64; 2]) -> (f64, f64) {
    let area2 = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0]);
    if !(area2 > 0.0 && area2.is_finite()) {
        return (area2, 0.0);
    }
    let l2 = (p1[0] - p0[0]).powi(2)
        + (p1[1] - p0[1]).powi(2)
        + (p2[0] - p1[0]).powi(2)
        + (p2[1] - p1[1]).powi(2)
        + (p0[0] - p2[0]).powi(2)
        + (p0[1] - p2[1]).powi(2);
    if !(l2 > 0.0 && l2.is_finite()) {
        return (area2, 0.0);
    }
    (area2, 3.0_f64.sqrt() * area2 / l2)
}

fn mesh_min_cell_quality(mesh: &SimplexMesh) -> Option<f64> {
    if mesh.n_cells() == 0 {
        return None;
    }
    let mut min_q = f64::INFINITY;
    if mesh.dim == 2 {
        for c in 0..mesh.n_cells() {
            let v = mesh.cell(c);
            let p = |id: u32| {
                [
                    mesh.points[2 * id as usize],
                    mesh.points[2 * id as usize + 1],
                ]
            };
            let (area2, q) = tri_quality_2d(p(v[0]), p(v[1]), p(v[2]));
            if !(area2 > 0.0 && q > 0.0) {
                return None;
            }
            min_q = min_q.min(q);
        }
    } else if mesh.dim == 3 {
        for c in 0..mesh.n_cells() {
            let v = mesh.cell(c);
            let p = |id: u32| {
                let s = mesh.point(id as usize);
                [s[0], s[1], s[2]]
            };
            let (vol6, q) = tet_scaled_jacobian_3d(p(v[0]), p(v[1]), p(v[2]), p(v[3]));
            if !(vol6 > 0.0 && q > 0.0) {
                return None;
            }
            min_q = min_q.min(q);
        }
    } else {
        return None;
    }
    min_q.is_finite().then_some(min_q)
}

/// Fast path for [`ChangeKind::ZOnly`] taking ownership of `ev` on success (returning `Err(ev)` on fallback).
#[allow(clippy::result_large_err)]
fn try_z_remap_mesh_owned(
    prev_ev: &Evaluated,
    prev_mesh: &MeshedGeom,
    ev: Evaluated,
) -> Result<MeshedGeom, Evaluated> {
    if ev.list.dim != 3 || prev_mesh.mesh.dim != 3 {
        return Err(ev);
    }
    let (Some(old_st), Some(new_st)) = (prev_ev.layer_stack(), ev.layer_stack()) else {
        return Err(ev);
    };
    if old_st.axis != new_st.axis || prev_ev.regions().len() != ev.regions().len() {
        return Err(ev);
    }
    if !prev_mesh.cells.as_ref().is_none_or(|c| c.is_pure_simplex()) {
        return Err(ev);
    }
    let old_levels = old_st.levels();
    let new_levels = new_st.levels();
    if old_levels.len() < 2
        || old_levels.len() != new_levels.len()
        || !old_levels.windows(2).all(|w| w[1] > w[0] + 1e-15)
        || !new_levels.windows(2).all(|w| w[1] > w[0] + 1e-15)
    {
        return Err(ev);
    }
    let Ok(new_labels) = ev.label_map() else {
        return Err(ev);
    };
    if prev_mesh.labels.domains.len() != new_labels.domains.len()
        || prev_mesh.labels.boundaries.len() != new_labels.boundaries.len()
    {
        return Err(ev);
    }
    let ax = match new_st.axis {
        geom::model::Axis::X => 0usize,
        geom::model::Axis::Y => 1usize,
        geom::model::Axis::Z => 2usize,
    };

    let mut mesh = prev_mesh.mesh.clone();
    let np = mesh.n_points();
    for v in 0..np {
        let z_old = mesh.points[3 * v + ax];
        let z_new = remap_z_piecewise(z_old, &old_levels, &new_levels);
        if !z_new.is_finite() {
            return Err(ev);
        }
        mesh.points[3 * v + ax] = z_new;
    }
    let mut edge_nodes = mesh.edge_node_list();
    if !edge_nodes.is_empty() {
        let qp_backup = mesh.qp_edge_list();
        for (_, p) in &mut edge_nodes {
            let z_new = remap_z_piecewise(p[ax], &old_levels, &new_levels);
            if !z_new.is_finite() {
                return Err(ev);
            }
            p[ax] = z_new;
        }
        mesh.set_edge_nodes(&edge_nodes);
        if !qp_backup.is_empty() {
            mesh.set_qp_edges(&qp_backup);
        }
    }

    let Some(min_q) = mesh_min_cell_quality(&mesh) else {
        return Err(ev);
    };
    if !(min_q >= 1e-4) || mesh.check().is_err() {
        return Err(ev);
    }
    let Ok(cells) = Mesh::from_solver_mesh(&mesh) else {
        return Err(ev);
    };
    Ok(MeshedGeom {
        mesh,
        cells: Some(cells),
        labels: new_labels,
        eval: std::sync::Arc::new(ev),
        warnings: prev_mesh.warnings.clone(),
    })
}

/// Fast path for [`ChangeKind::Morph`] (`F3.1`): projects boundary vertices onto the new surfaces /
/// creases (preferring `Complex3` when present, else `Complex::facet_project` / `edge_closest`),
/// propagates interior displacements via 16 sweeps of damped Laplacian smoothing (`omega = 0.7`),
/// and validates positive volumes and `min_q >= max(0.2 * prev_min_q, 1e-4)` before reusing.
#[allow(clippy::result_large_err)]
fn try_morph_mesh_owned(
    prev_ev: &Evaluated,
    prev_mesh: &MeshedGeom,
    ev: Evaluated,
    plan: &MeshPlan,
) -> Result<MeshedGeom, Evaluated> {
    let dim = ev.list.dim as usize;
    if prev_ev.list.dim != ev.list.dim || prev_mesh.mesh.dim != dim || (dim != 2 && dim != 3) {
        return Err(ev);
    }
    if prev_ev.regions().len() != ev.regions().len()
        || prev_ev.complex().facet_count() != ev.complex().facet_count()
        || !prev_ev.periodic_pairs().is_empty()
        || !ev.periodic_pairs().is_empty()
        || !prev_mesh.cells.as_ref().is_none_or(|c| c.is_pure_simplex())
        || !prev_mesh.mesh.qp_edge_list().is_empty()
    {
        return Err(ev);
    }
    if dim == 2 && prev_mesh.mesh.has_curved() {
        return Err(ev);
    }
    let Ok(new_labels) = ev.label_map() else {
        return Err(ev);
    };
    if prev_mesh.labels.domains.len() != new_labels.domains.len()
        || prev_mesh.labels.boundaries.len() != new_labels.boundaries.len()
    {
        return Err(ev);
    }
    let Some(prev_min_q) = mesh_min_cell_quality(&prev_mesh.mesh) else {
        return Err(ev);
    };

    let np = prev_mesh.mesh.n_points();
    if np == 0 {
        return Err(ev);
    }
    let mut on_bnd = vec![false; np];
    let mut v_labs: Vec<Vec<i32>> = vec![Vec::new(); np];
    for f in 0..prev_mesh.mesh.n_facets() {
        let lab = prev_mesh.mesh.facet_labels[f];
        for &v in prev_mesh.mesh.facet(f) {
            let vi = v as usize;
            on_bnd[vi] = true;
            if !v_labs[vi].contains(&lab) {
                v_labs[vi].push(lab);
            }
        }
    }
    for labs in &mut v_labs {
        labs.sort_unstable();
    }

    let (blo, bhi) = prev_mesh.mesh.bbox();
    let diag = (0..dim)
        .map(|k| (bhi[k] - blo[k]).powi(2))
        .sum::<f64>()
        .sqrt()
        .max(1e-12);
    let corner_tol = 1e-6 * diag;

    let old_verts = prev_ev.vertices();
    let new_verts = ev.vertices();
    let verts_aligned = old_verts.len() == new_verts.len() && !old_verts.is_empty();

    let mut disp: Vec<[f64; 3]> = vec![[0.0; 3]; np];
    let old_cx = prev_ev.complex();
    let new_cx = ev.complex();
    let new_c3 = ev.complex3();

    if dim == 2 {
        for v in 0..np {
            if !on_bnd[v] {
                continue;
            }
            let p = [
                prev_mesh.mesh.points[2 * v],
                prev_mesh.mesh.points[2 * v + 1],
            ];
            let mut target: Option<[f64; 2]> = None;
            if verts_aligned {
                let mut best_c: Option<(f64, usize)> = None;
                for (ci, gv) in old_verts.iter().enumerate() {
                    let d = (gv.p[0] - p[0]).hypot(gv.p[2] - p[1]);
                    if d <= corner_tol && best_c.is_none_or(|(bd, _)| d < bd) {
                        best_c = Some((d, ci));
                    }
                }
                if let Some((_, ci)) = best_c {
                    target = Some([new_verts[ci].p[0], new_verts[ci].p[2]]);
                }
            }
            if target.is_none() {
                let mut best_e: Option<(f64, u32)> = None;
                for &lab in &v_labs[v] {
                    for ei in prev_mesh.labels.edges_of_label(lab) {
                        let q = prev_ev.edge_closest(ei, [p[0], 0.0, p[1]]).0;
                        let d = (q[0] - p[0]).hypot(q[2] - p[1]);
                        if best_e.is_none_or(|(bd, _)| d < bd) {
                            best_e = Some((d, ei));
                        }
                    }
                }
                if let Some((_, ei)) = best_e {
                    let q_new = ev.edge_closest(ei, [p[0], 0.0, p[1]]).0;
                    target = Some([q_new[0], q_new[2]]);
                }
            }
            if let Some(q) = target {
                if !q[0].is_finite() || !q[1].is_finite() {
                    return Err(ev);
                }
                disp[v] = [q[0] - p[0], q[1] - p[1], 0.0];
            }
        }
    } else {
        let edges3_aligned =
            old_cx.edges3.len() == new_cx.edges3.len() && !old_cx.edges3.is_empty();
        let dist3 = |a: [f64; 3], b: [f64; 3]| -> f64 {
            ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
        };
        for v in 0..np {
            if !on_bnd[v] {
                continue;
            }
            let ps = prev_mesh.mesh.point(v);
            let p = [ps[0], ps[1], ps[2]];
            let mut target: Option<[f64; 3]> = None;
            if verts_aligned {
                let mut best_c: Option<(f64, usize)> = None;
                for (ci, gv) in old_verts.iter().enumerate() {
                    let d = dist3(gv.p, p);
                    if d <= corner_tol && best_c.is_none_or(|(bd, _)| d < bd) {
                        best_c = Some((d, ci));
                    }
                }
                if let Some((_, ci)) = best_c {
                    target = Some(new_verts[ci].p);
                }
            }
            if target.is_none() && v_labs[v].len() >= 2 && edges3_aligned {
                let mut best_cr: Option<(f64, u32)> = None;
                for ei in 0..old_cx.edges3.len() as u32 {
                    let q_old = old_cx.edge3_closest(ei, p).0;
                    let d = dist3(q_old, p);
                    if d <= 1e-4 * diag && best_cr.is_none_or(|(bd, _)| d < bd) {
                        best_cr = Some((d, ei));
                    }
                }
                if let Some((_, ei)) = best_cr {
                    let q_new = new_c3
                        .and_then(|c3| c3.crease(ei))
                        .map(|cr| cr.project(p).p)
                        .unwrap_or_else(|| new_cx.edge3_closest(ei, p).0);
                    target = Some(q_new);
                }
            }
            if target.is_none() {
                // Match the old face index on `prev_ev` and project onto the corresponding face index on `ev`.
                let mut best_f: Option<(f64, u32)> = None;
                for &lab in &v_labs[v] {
                    for fi in prev_mesh.labels.edges_of_label(lab) {
                        let q_old = old_cx.facet_project(fi, p);
                        let d = dist3(q_old, p);
                        if best_f.is_none_or(|(bd, _)| d < bd) {
                            best_f = Some((d, fi));
                        }
                    }
                }
                if let Some((_, fi)) = best_f {
                    let q_new = new_c3
                        .and_then(|c3| c3.surface_of(fi))
                        .map(|s| s.project(p).p)
                        .unwrap_or_else(|| new_cx.facet_project(fi, p));
                    target = Some(q_new);
                }
            }
            if let Some(q) = target {
                if !q.iter().all(|x| x.is_finite()) {
                    return Err(ev);
                }
                disp[v] = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
            }
        }
    }

    // Build deterministic vertex adjacency list for interior Laplacian smoothing (`omega = 0.7`, 16 sweeps).
    let mut adj: Vec<Vec<u32>> = vec![Vec::new(); np];
    for c in 0..prev_mesh.mesh.n_cells() {
        let cv = prev_mesh.mesh.cell(c);
        for i in 0..cv.len() {
            for j in (i + 1)..cv.len() {
                adj[cv[i] as usize].push(cv[j]);
                adj[cv[j] as usize].push(cv[i]);
            }
        }
    }
    for nbs in &mut adj {
        nbs.sort_unstable();
        nbs.dedup();
    }

    const OMEGA: f64 = 0.7;
    const SWEEPS: usize = 16;
    let mut next_disp = disp.clone();
    for _ in 0..SWEEPS {
        for v in 0..np {
            if on_bnd[v] || adj[v].is_empty() {
                continue;
            }
            let mut avg = [0.0; 3];
            for &u in &adj[v] {
                for k in 0..dim {
                    avg[k] += disp[u as usize][k];
                }
            }
            let inv = 1.0 / adj[v].len() as f64;
            for k in 0..dim {
                next_disp[v][k] = (1.0 - OMEGA) * disp[v][k] + OMEGA * (avg[k] * inv);
            }
        }
        disp.copy_from_slice(&next_disp);
    }

    let mut mesh = prev_mesh.mesh.clone();
    for v in 0..np {
        for k in 0..dim {
            let coord = mesh.points[dim * v + k] + disp[v][k];
            if !coord.is_finite() {
                return Err(ev);
            }
            mesh.points[dim * v + k] = coord;
        }
    }

    let Some(new_min_q) = mesh_min_cell_quality(&mesh) else {
        return Err(ev);
    };
    let q_floor = (0.2 * prev_min_q).max(1e-4);
    if !(new_min_q >= q_floor) || mesh.check().is_err() {
        return Err(ev);
    }

    let want_curve = (dim == 2 || dim == 3) && (prev_mesh.mesh.has_curved() || plan.opts.curved);
    if want_curve {
        if dim == 2 {
            crate::meshing::curve2::project_curved_edges_2d(&ev, &new_labels, &mut mesh);
        } else {
            let use_structured = plan.pml.is_structured(!ev.pml_regions().is_empty());
            let skip = pml_skip_mask(&ev, use_structured);
            let Ok(dom) = geomdrive3::GeomDomain3::new_with(
                &ev,
                &new_labels,
                plan.opts.h,
                &Sizes3 {
                    region_h: vec![],
                    skip,
                },
            ) else {
                return Err(ev);
            };
            curve3::curve_solver_mesh_with_complex3(
                &mut mesh,
                &dom,
                ev.complex3(),
                Some(&new_labels),
            );
        }
    }

    let Ok(cells) = Mesh::from_solver_mesh(&mesh) else {
        return Err(ev);
    };
    Ok(MeshedGeom {
        mesh,
        cells: Some(cells),
        labels: new_labels,
        eval: std::sync::Arc::new(ev),
        warnings: prev_mesh.warnings.clone(),
    })
}

impl MeshCache {
    /// A cache that keeps the `capacity` most recent distinct requests.
    pub fn new(capacity: usize) -> Self {
        MeshCache {
            evaluator: Evaluator::new(),
            entries: vec![],
            capacity: capacity.max(1),
            last_eval: None,
            last_mesh: None,
            last_plan: None,
            z_reuses: 0,
            morph_reuses: 0,
            stats: CacheStats::default(),
        }
    }

    /// Number of cache misses satisfied via the [`ChangeKind::ZOnly`] coordinate-remapping fast path.
    pub fn z_reuse_count(&self) -> usize {
        self.z_reuses
    }

    /// Number of cache misses satisfied via the [`ChangeKind::Morph`] boundary-projection + smoothing fast path.
    pub fn morph_reuse_count(&self) -> usize {
        self.morph_reuses
    }

    fn key(list: &FeatureList, plan: &MeshPlan) -> Result<String, String> {
        let l = serde_json::to_string(list).map_err(|e| e.to_string())?;
        Ok(format!("{l}\u{1}{plan:?}"))
    }

    /// The meshed model for `list` and `plan`, from the cache when it is there.
    pub fn mesh(
        &mut self,
        list: &FeatureList,
        plan: &MeshPlan,
    ) -> Result<(MeshedGeom, Reuse), String> {
        self.stats.requests += 1;
        let key = Self::key(list, plan)?;
        if let Some(i) = self.entries.iter().position(|e| e.0 == key) {
            // most recently used last
            let e = self.entries.remove(i);
            let g = e.1.clone();
            self.entries.push(e);
            self.stats.hits += 1;
            self.last_eval = Some(g.eval.clone());
            self.last_mesh = Some(g.clone());
            self.last_plan = Some(plan.clone());
            return Ok((g, Reuse::Hit));
        }
        let t = std::time::Instant::now();
        let ev = self
            .evaluator
            .eval(list, Tier::Complex)
            .map_err(|e| e.to_string())?;
        self.stats.eval_seconds += t.elapsed().as_secs_f64();
        let change = self.last_eval.as_ref().map(|prev| diff(prev, &ev).kind);
        let t = std::time::Instant::now();
        let g = if self.last_plan.as_ref() == Some(plan) {
            match (change, self.last_eval.as_deref(), self.last_mesh.as_ref()) {
                (Some(ChangeKind::ZOnly), Some(prev_ev), Some(prev_mesh)) => {
                    match try_z_remap_mesh_owned(prev_ev, prev_mesh, ev) {
                        Ok(reused) => {
                            self.z_reuses += 1;
                            reused
                        }
                        Err(ev_back) => mesh_evaluated(ev_back, plan)?,
                    }
                }
                (Some(ChangeKind::Morph), Some(prev_ev), Some(prev_mesh)) => {
                    match try_morph_mesh_owned(prev_ev, prev_mesh, ev, plan) {
                        Ok(reused) => {
                            self.morph_reuses += 1;
                            reused
                        }
                        Err(ev_back) => mesh_evaluated(ev_back, plan)?,
                    }
                }
                _ => mesh_evaluated(ev, plan)?,
            }
        } else {
            mesh_evaluated(ev, plan)?
        };
        self.stats.mesh_seconds += t.elapsed().as_secs_f64();
        self.last_eval = Some(g.eval.clone());
        self.last_mesh = Some(g.clone());
        self.last_plan = Some(plan.clone());
        self.entries.push((key, g.clone()));
        if self.entries.len() > self.capacity {
            self.entries.remove(0);
        }
        Ok((g, Reuse::Meshed { change }))
    }

    /// The section of `list` swept along y through `layers`. The section is the cached part: changing only the layers re-extrudes it.
    pub fn mesh_extruded(
        &mut self,
        list: &FeatureList,
        plan: &MeshPlan,
        layers: &[crate::meshing::mesher::Layer],
    ) -> Result<(MeshedGeom, Reuse), String> {
        let (mut g, reuse) = self.mesh(list, plan)?;
        g.mesh = crate::meshing::mesher::extrude_y(&g.mesh, layers, 0.0)?;
        g.cells = Some(Mesh::from_solver_mesh(&g.mesh)?);
        Ok((g, reuse))
    }
}

#[cfg(test)]
mod seam_tests {
    use super::*;
    use geom::expr::Expr;
    use geom::model::{Axis, Model};

    fn mesh_total_volume_3d(m: &SimplexMesh) -> f64 {
        let mut vol = 0.0;
        for c in 0..m.n_cells() {
            let v = m.cell(c);
            let p = |id: u32| {
                let s = m.point(id as usize);
                [s[0], s[1], s[2]]
            };
            let (vol6, _) = tet_scaled_jacobian_3d(p(v[0]), p(v[1]), p(v[2]), p(v[3]));
            vol += vol6 / 6.0;
        }
        vol
    }

    #[test]
    fn seam_a2_tagged_plc_end_to_end_cdt3d_and_complex3_oracle_adaptive() {
        // Mixed-axis cylinders evaluate via `Tier::Complex` with `ev.tagged_plc().is_some()` and
        // `ev.complex3().is_some()`, exercising the full CDT3D -> Work3::from_tagged_mesh ->
        // Complex3Oracle adaptive meshing pipeline.
        let mut m = Model::new_3d();
        let cx = m.cylinder_along("cx", Axis::X, (-1.0, 0.0, 0.0), 0.4, 2.0);
        let cz = m.cylinder_along("cz", Axis::Z, (0.0, 2.0, -1.0), 0.4, 2.0);
        m.overlay(&[("cx", cx), ("cz", cz)]);

        let plan = MeshPlan::adaptive(0.6, 0.85);
        let g = mesh_model(&m.list, &plan).expect("adaptive CDT3D + Complex3Oracle mesh");
        assert!(g.eval.tagged_plc().is_some(), "model must carry TaggedPlc");
        assert!(g.eval.complex3().is_some(), "model must carry Complex3");
        assert!(
            g.warnings.is_empty(),
            "CDT3D path should succeed without lattice fallback: {:?}",
            g.warnings
        );
        g.mesh.check().unwrap();
        assert!(g.mesh.n_cells() > 0);
        assert!(g.mesh.n_facets() > 0);

        let expected_vol = 2.0 * std::f64::consts::PI * 0.4_f64.powi(2) * 2.0;
        let got_vol = mesh_total_volume_3d(&g.mesh);
        assert!(
            (got_vol - expected_vol).abs() / expected_vol < 0.08,
            "adapted volume {got_vol} deviated too far from analytic {expected_vol}"
        );
    }

    #[test]
    fn seam_a3_mesh_cache_z_only_fast_path_reuses_mesh() {
        let mut m = Model::new_3d();
        m.param("h1", 1.0);
        m.param("h2", 2.0);
        let bot = m.box_("bot", (0.0, 0.0, 0.0), (2.0, 2.0, "h1"));
        let top = m.box_("top", (0.0, 0.0, "h1"), (2.0, 2.0, "h2"));
        m.overlay(&[("bot", bot), ("top", top)]);

        let plan = MeshPlan::simple(0.5);
        let mut cache = MeshCache::new(4);
        let (g0, r0) = cache.mesh(&m.list, &plan).unwrap();
        assert!(matches!(r0, Reuse::Meshed { change: None }));
        assert_eq!(cache.z_reuse_count(), 0);

        // Stretch z heights only -> ChangeKind::ZOnly -> piecewise-linear z remap without remeshing.
        m.list.params[0].value = Expr::Num(1.5);
        m.list.params[1].value = Expr::Num(3.0);
        let (g1, r1) = cache.mesh(&m.list, &plan).unwrap();
        assert!(matches!(
            r1,
            Reuse::Meshed {
                change: Some(ChangeKind::ZOnly)
            }
        ));
        assert_eq!(
            cache.z_reuse_count(),
            1,
            "ZOnly fast path should reuse the mesh"
        );
        assert_eq!(g1.mesh.n_cells(), g0.mesh.n_cells());
        assert_eq!(g1.mesh.n_points(), g0.mesh.n_points());
        g1.mesh.check().unwrap();
        let vol = mesh_total_volume_3d(&g1.mesh);
        assert!(
            (vol - 12.0).abs() < 1e-10,
            "expected remapped volume 12.0, got {vol}"
        );
    }

    #[test]
    fn seam_a3_mesh_cache_morph_fast_path_and_inversion_fallback() {
        let mut m = Model::new_3d();
        m.param("x_in", 0.5);
        let outer = m.box_("outer", (0.0, 0.0, 0.0), (3.0, 2.0, 2.0));
        let inner = m.box_("inner", ("x_in", 0.5, 0.5), ("x_in + 0.6", 1.5, 1.5));
        m.overlay(&[("outer", outer), ("inner", inner)]);

        let plan = MeshPlan::simple(0.45);
        let mut cache = MeshCache::new(4);
        let (g0, _) = cache.mesh(&m.list, &plan).unwrap();
        assert_eq!(cache.morph_reuse_count(), 0);

        // Small lateral shift of inner box -> ChangeKind::Morph -> fast-path boundary projection + Laplacian smoothing.
        m.list.params[0].value = Expr::Num(0.55);
        let (g1, r1) = cache.mesh(&m.list, &plan).unwrap();
        assert!(matches!(
            r1,
            Reuse::Meshed {
                change: Some(ChangeKind::Morph)
            }
        ));
        assert_eq!(
            cache.morph_reuse_count(),
            1,
            "small Morph should reuse morphed mesh"
        );
        assert_eq!(g1.mesh.n_cells(), g0.mesh.n_cells());
        assert_eq!(g1.mesh.n_points(), g0.mesh.n_points());
        g1.mesh.check().unwrap();

        // Huge jump of inner box across the domain -> morphed cells would invert -> must fall back cleanly to remesh!
        m.list.params[0].value = Expr::Num(2.2);
        let (g2, r2) = cache.mesh(&m.list, &plan).unwrap();
        assert!(matches!(
            r2,
            Reuse::Meshed {
                change: Some(ChangeKind::Morph)
            }
        ));
        assert_eq!(
            cache.morph_reuse_count(),
            1,
            "large inverting Morph must fall back to full remesh"
        );
        g2.mesh.check().unwrap();
        let vol = mesh_total_volume_3d(&g2.mesh);
        assert!(
            (vol - 12.0).abs() < 1e-8,
            "fallback remesh must preserve total volume 12.0, got {vol}"
        );
    }

    #[test]
    fn active_domains_prefilters_3d_airbox_cells() {
        let mut m = Model::new_3d();
        let air = m.box_("air", (-2.0, -2.0, -2.0), (2.0, 2.0, 2.0));
        let core = m.box_("core", (-0.5, -0.5, -0.5), (0.5, 0.5, 0.5));
        m.overlay(&[("air", air), ("core", core)]);

        let req = crate::meshing::request::MeshRequest {
            h: 0.45,
            ..Default::default()
        };
        let (full_mesh, full_labels, _, _, _, _) =
            crate::meshing::request::mesh_request_native_active(&m.list, &req, None).unwrap();
        let active = vec!["core".to_string()];
        let (only_core, core_labels, _, _, _, _) =
            crate::meshing::request::mesh_request_native_active(&m.list, &req, Some(&active))
                .unwrap();

        let core_id = core_labels.domain("core").expect("core domain id");
        let air_id = full_labels.domain("air").expect("air domain id");
        let (Mesh::D3(cm_full), Mesh::D3(cm_core)) = (&full_mesh, &only_core) else {
            panic!("expected 3D native CellMesh");
        };
        assert!(cm_full.label.contains(&air_id));
        assert!(cm_core.n_cells() > 0 && cm_core.n_cells() < cm_full.n_cells());
        assert!(cm_core.label.iter().all(|&l| l == core_id));
    }
}
