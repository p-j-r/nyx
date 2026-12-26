// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Solving a project: the physics in an order that satisfies the one-way couplings (or an explicit
//! opt-in Anderson-accelerated two-way coupled loop via [`solve_coupled`], ADR 139), each checked
//! against its descriptors and the mesh, then solved with the fields it imports from the physics
//! before it. Everything goes through `Physics`, so nothing here names a physics crate directly.
//!
//! Per-physics meshing (ADR 135): a physics with its own entry in `Project::mesh_by_physics` is meshed with those settings (cached by the
//! hash of geometry, settings and sizing, in the chain and process-wide while a model is alive) and solved on that mesh. A field it imports
//! from a physics solved on another mesh is transferred by canonical region name (`femcore::transfer`): `Ctx::inputs` gets the field sampled
//! at the dofs of the importing mesh and `Ctx::transferred_inputs` the field on its own mesh. Both one-way chains and Anderson coupled loops
//! (`solve_coupled`) operate seamlessly across independent per-physics meshes, while keeping the zero-cost path when a single mesh is shared.

use crate::meshing::{FemcoreMesher, MeshedModel, Mesher};
use crate::physics_for;
use crate::project::{CoupledLoopConfig, MeshSettings, Project};
use femcore::fem_mixed::LagrangeSpace;
use femcore::linalg::snes::{anderson, FixedPointOptions};
use femcore::planar::{LayerPropInput, PlanarBuildError, PlanarModel, PlanarModelOptions};
use femcore::progress::Progress;
use femcore::transfer::{
    project_scalar_conservative_weighted, same_mixed_mesh, MassKind, SourceField, SourceMesh, TransferIndex,
    TransferOptions,
};
use geom::complex::FaceGeom;
use nyx_analysis::{
    compute_brillouin_phonon_heating, track_mode_index, BrillouinHeatingField, BrillouinHeatingParams,
    OptomechanicsOptions, ScatteringDirection,
};
use nyx_physics::{
    validate_spec, Ctx, DiagnosticSeverity, DiagnosticWarning, Error, Field, ProblemSpec, Registry, Scalar, Sizing,
    SolveResult, SolverDiagnostics, TransferredField,
};
use serde_json::Value;
use std::borrow::Cow;
use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex, OnceLock, Weak};

/// Output of [`solve_coupled`]: the converged electromagnetic/conduction source result, the stationary
/// thermal result, the number of outer coupled evaluations performed, and the relative $L_\infty$
/// temperature residual history.
#[derive(Clone, Debug)]
pub struct CoupledSolveOutput {
    pub source_result: SolveResult,
    pub heat_result: SolveResult,
    pub iterations: usize,
    pub residual_history: Vec<f64>,
    pub rel_residual: f64,
}

fn select_solution(result: &SolveResult, slot: nyx_physics::DefaultSolution) -> Option<&nyx_physics::Solution> {
    match slot {
        nyx_physics::DefaultSolution::First => result.solutions.first(),
        nyx_physics::DefaultSolution::Last => result.solutions.last(),
    }
}

/// Whether an import of a physics is actually fed by `exporter_physics` running `exporter_study` (N5).
///
/// The registry links roles by name only, but a modal `sms` study (`eigenfrequency`, `modes`, `axisymmetric_eigenfrequency`) exports the
/// shape of a vibration mode (`strain`, `displacement`, and for a piezoelectric solid `electric_field`), of arbitrary amplitude: it is not the
/// static strain or bias field a downstream optical solve takes. The solve skips such a link, so the problem key (staleness) and the upstream
/// seeding must skip it too. A static or driven `sms` study still feeds them (photoelastic index change, electro-optic bias).
pub(crate) fn is_active_import_edge(exporter_physics: &str, exporter_study: &str) -> bool {
    !(exporter_physics == "sms" && matches!(exporter_study, "eigenfrequency" | "modes" | "axisymmetric_eigenfrequency"))
}

fn exported_entry<'r>(
    registry: &Registry,
    physics: &str,
    spec: Option<&ProblemSpec>,
    library: Option<&Arc<femcore::material::Library>>,
    result: &'r SolveResult,
    role: &str,
) -> Option<(nyx_physics::FieldLink, &'r nyx_physics::Solution, &'r Field)> {
    let p = registry.get(physics)?;
    let links = if let Some(sp) = spec {
        p.spec_exports(sp, library)
    } else if result.study.is_empty() {
        p.exports()
    } else {
        p.study_exports(&result.study)
    };
    let link = links.into_iter().find(|l| l.role == role)?;
    let sol = select_solution(result, link.default_solution)?;
    let name = link.field.split_once('.').map(|(_, n)| n).unwrap_or(&link.field);
    let field = sol.field(name)?;
    Some((link, sol, field))
}

/// The field a physics exports under `role`, taken from its study's default solution slot (`First` or `Last`).
fn exported<'r>(
    registry: &Registry,
    physics: &str,
    spec: Option<&ProblemSpec>,
    library: Option<&Arc<femcore::material::Library>>,
    result: &'r SolveResult,
    role: &str,
) -> Option<&'r Field> {
    exported_entry(registry, physics, spec, library, result, role).map(|(_, _, f)| f)
}

/// A kernel knows the regions by number and names a scalar of one region `... domain <number> ...` (`share in domain 3 1`); the model knows
/// the names, so the scalar becomes `share in disk 1` (ADR 80). A number that is not a region of the model is left as it is.
/// Returns sorted `(active_regions, pml_regions)` present in `model` (`Mesh` cells if meshed, else `labels`).
pub(crate) fn model_region_summary(model: &MeshedModel) -> (Vec<String>, Vec<String>) {
    let cell_ids: std::collections::BTreeSet<i32> = match model.mesh().as_ref() {
        nyx_physics::Mesh::D2(cm) => cm.label.iter().copied().collect(),
        nyx_physics::Mesh::D3(cm) => cm.label.iter().copied().collect(),
    };
    let use_cells = !cell_ids.is_empty();
    let mut active_regions = Vec::new();
    let mut pml_regions = Vec::new();
    for d in &model.labels().domains {
        if use_cells && !cell_ids.contains(&d.id) {
            continue;
        }
        match d.kind {
            geom::model::RegionKind::Material => active_regions.push(d.name.clone()),
            geom::model::RegionKind::Pml => pml_regions.push(d.name.clone()),
            geom::model::RegionKind::Hole | geom::model::RegionKind::Void => {}
        }
    }
    active_regions.sort();
    active_regions.dedup();
    pml_regions.sort();
    pml_regions.dedup();
    (active_regions, pml_regions)
}

pub(crate) fn name_domains(result: &mut SolveResult, model: &MeshedModel) {
    let regions = model.regions();
    for (name, _) in result.scalars.iter_mut() {
        let words: Vec<&str> = name.split(' ').collect();
        let Some(k) = words.iter().position(|w| *w == "domain") else { continue };
        let Some(region) =
            words.get(k + 1).and_then(|w| w.parse::<i32>().ok()).and_then(|id| regions.iter().find(|(i, _)| *i == id))
        else {
            continue;
        };
        let mut out: Vec<&str> = words[..k].to_vec();
        out.push(&region.1);
        out.extend_from_slice(&words[k + 2..]);
        *name = out.join(" ");
    }
}

// ------------------------------------------------------------------------------------------------------------ per-physics meshes

/// Meshes made for physics of their own, by key, while some result or chain still holds them.
fn mesh_cache() -> &'static Mutex<BTreeMap<String, Weak<MeshedModel>>> {
    static CACHE: OnceLock<Mutex<BTreeMap<String, Weak<MeshedModel>>>> = OnceLock::new();
    CACHE.get_or_init(|| Mutex::new(BTreeMap::new()))
}

/// The key of a per-physics mesh: the hash of the canonical geometry, mesh settings and sizing (what a mesh depends on).
pub(crate) fn physics_mesh_key(project: &Project, physics: &str, sizing: Option<&Sizing>) -> String {
    let settings = project.mesh_for(physics);
    let geom = crate::meshing::effective_geometry_for_mesh(project, settings);
    let v = if project.plc_assets.is_empty() {
        serde_json::json!({ "geometry": geom.as_ref(), "mesh": settings, "sizing": sizing })
    } else {
        serde_json::json!({
            "geometry": geom.as_ref(),
            "plc_assets": project.plc_assets,
            "mesh": settings,
            "sizing": sizing
        })
    };
    nyx_store::util::hash_bytes(nyx_physics::canonical_json(&v).to_string().as_bytes())
}

/// The sizing a physics with its own mesh asks for (only its own waves), when its settings size from the physics.
fn own_sizing(
    registry: &Registry,
    project: &Project,
    physics: &str,
    library: &Arc<femcore::material::Library>,
) -> Option<Sizing> {
    if !project.mesh_for(physics).physics_sizing {
        return None;
    }
    let p = registry.get(physics)?;
    let s = p.sizing(project.spec(physics)?, Some(library));
    (!s.wavelengths.is_empty()).then_some(s)
}

/// The mesh `physics` is solved on: `base` unless it has settings of its own, else its own mesh (from the chain's cache, the process cache,
/// (internal) resolves or reuses the per-physics mesh model.
pub(crate) fn model_for_physics(
    registry: &Registry,
    project: &Project,
    physics: &str,
    base: &Arc<MeshedModel>,
    library: &Arc<femcore::material::Library>,
    mesher: &dyn Mesher,
    local: &mut BTreeMap<String, Arc<MeshedModel>>,
) -> Result<Arc<MeshedModel>, Error> {
    if !project.has_own_mesh(physics) {
        return Ok(base.clone());
    }
    let settings = project.mesh_for(physics);
    let sizing = own_sizing(registry, project, physics, library);
    if project.geometry.dim == 3
        && settings.sweep.is_none()
        && project.spec(physics).is_some_and(is_mesh_free_planar_study)
    {
        return build_planar_placeholder(project).map(Arc::new);
    }
    let key = physics_mesh_key(project, physics, sizing.as_ref());
    if let Some(m) = local.get(&key) {
        return Ok(m.clone());
    }
    let cached = mesh_cache().lock().unwrap_or_else(|e| e.into_inner()).get(&key).and_then(Weak::upgrade);
    if let Some(m) = cached {
        let _s =
            femcore::progress::stage(format!("mesh of '{physics}': the same mesh was built by an earlier request"));
        local.insert(key, m.clone());
        return Ok(m);
    }
    let _stage = femcore::progress::stage(format!(
        "meshing the geometry for '{physics}' (its own element size {} m)",
        settings.h
    ));
    let mut model = crate::meshing::mesh_project(mesher, project, settings, sizing.as_ref())?;
    if let Some(active) = &settings.active_domains {
        model = model.restrict_to_active(active)?;
    }
    let m = Arc::new(model);
    {
        let mut cache = mesh_cache().lock().unwrap_or_else(|e| e.into_inner());
        cache.retain(|_, w| w.strong_count() > 0);
        cache.insert(key.clone(), Arc::downgrade(&m));
    }
    local.insert(key, m.clone());
    Ok(m)
}

/// The project as `physics` sees it: its own mesh settings in place of the project's (so the checks and the AMR loops read them).
fn project_view<'p>(project: &'p Project, physics: &str) -> Cow<'p, Project> {
    if project.has_own_mesh(physics) {
        let mut p = project.clone();
        p.mesh = project.mesh_for(physics).clone();
        Cow::Owned(p)
    } else {
        Cow::Borrowed(project)
    }
}

// ------------------------------------------------------------------------------------------------------------ chains

/// What a chain hands back: the project mesh after the chain (adapted when AMR ran on it), the results in solve order, the mesh each
/// physics was solved on, and the error that stopped the chain.
pub struct ChainOutcome {
    pub model: Arc<MeshedModel>,
    pub results: Vec<SolveResult>,
    /// by physics code; a physics without settings of its own maps to the project mesh it was solved on
    pub models: BTreeMap<String, Arc<MeshedModel>>,
    pub failed: Option<Error>,
}

struct ExtraCoupledInput<'a> {
    role: &'a str,
    owner: &'a str,
    field: Field,
    cell_fields: Vec<nyx_physics::CellField>,
    src_model: &'a Arc<MeshedModel>,
    order: usize,
}

#[cfg(feature = "ems")]
fn cell_index_weights_for_hp(mixed: &femcore::mesh::MixedDiscretisation, mats: &femcore::props::Materials) -> Vec<f64> {
    let mut cache = BTreeMap::<i32, f64>::new();
    (0..mixed.n_cells())
        .map(|c| {
            let d = mixed.cell_labels[c];
            *cache.entry(d).or_insert_with(|| {
                let eps_diag = match mats.aniso.get(&d).and_then(|a| a.permittivity.as_ref()) {
                    Some(t) => {
                        let m = femcore::material::tensor_global(t, mats.aniso[&d].euler_deg);
                        m[0][0].abs().max(m[1][1].abs()).max(m[2][2].abs())
                    }
                    None => mats.get(d, "eps_r").unwrap_or(1.0).abs(),
                };
                let mu_r = mats.get(d, "mu_r").unwrap_or(1.0).abs();
                (eps_diag * mu_r).sqrt()
            })
        })
        .collect()
}

fn solve_prepared_maybe_hp_graded(
    p: &dyn nyx_physics::Physics,
    project: &Project,
    model: &MeshedModel,
    spec: &ProblemSpec,
    ctx: &mut Ctx,
) -> Result<SolveResult, Error> {
    #[cfg(feature = "ems")]
    if spec.physics == "ems"
        && spec.study.kind == "cavity"
        && spec.order >= 3
        && project.mesh_for(&spec.physics).edge_grading
    {
        p.validate_prepared(spec, model.prepared())?;
        let mut problem = nyx_ems::decode(spec, ctx)?;
        problem.apply_transferred_inputs(model.mesh(), ctx)?;
        let mixed = model.prepared().check_and_mixed()?;
        let weights = cell_index_weights_for_hp(&mixed, &problem.materials);
        problem.cell_orders = femcore::hp::compute_hp_edge_graded_orders(&mixed, spec.order, &weights);
        return nyx_ems::run_prepared(model.prepared(), &problem, &ctx.progress);
    }
    let _ = project;
    p.solve_prepared(model.prepared(), spec, ctx)
}

#[allow(clippy::too_many_arguments)]
fn solve_spec_with_inputs_opts(
    registry: &Registry,
    project: &Project,
    model: &MeshedModel,
    spec: &ProblemSpec,
    library: &Arc<femcore::material::Library>,
    progress: &Arc<Progress>,
    done: &[(String, SolveResult)],
    chain_models: &BTreeMap<String, Arc<MeshedModel>>,
    extra_inputs: &[ExtraCoupledInput<'_>],
    compute_cell_fields: bool,
) -> Result<SolveResult, Error> {
    if progress.is_cancelled() {
        return Err(Error::Cancelled);
    }
    let mut resolved_spec = crate::project::resolve_spec_param_exprs(&project.geometry, spec)?;
    let p = physics_for(registry, &resolved_spec.physics)?;
    let mesh_settings = project.mesh_for(&resolved_spec.physics);
    let mut pml_warnings: Vec<DiagnosticWarning> = Vec::new();
    let has_pml_feat =
        project.geometry.features.iter().any(|f| !f.suppressed && matches!(f.op, geom::model::Op::Pml { .. }));
    let has_wildcard_pml =
        resolved_spec.bcs.iter().any(|b| matches!(b.kind.as_str(), "pml" | "infinite_element") && b.on.contains('*'));
    let needs_active_audit = mesh_settings.active_domains.is_some();
    if has_pml_feat || has_wildcard_pml || needs_active_audit {
        if let Ok(ev) = femcore::meshing::geomdrive::evaluate_with_assets(&project.geometry, &project.plc_assets) {
            if needs_active_audit {
                let labels = ev.label_map().map_err(|e| Error::invalid(e.to_string()))?;
                let issues = crate::meshing::audit_active_domains(&ev, &labels, mesh_settings, &resolved_spec)?;
                if let Some(first) = issues.into_iter().next() {
                    return Err(Error::invalid(first.message));
                }
            }
            if has_pml_feat || has_wildcard_pml {
                pml_warnings.extend(crate::pml::resolve_wildcard_pml_bcs(
                    p,
                    &project.geometry,
                    Some(library),
                    Some(&ev),
                    &mut resolved_spec,
                )?);
                if resolved_spec.auto_pml && !ev.pml_regions().is_empty() {
                    let labels = ev.label_map().map_err(|e| Error::invalid(e.to_string()))?;
                    let dim2 = project.geometry.dim == 2;
                    let _ = crate::pml::apply_absorbing_conditions_to_spec(
                        p,
                        dim2,
                        &ev,
                        &labels,
                        Some(library),
                        &mut resolved_spec,
                        mesh_settings.active_domains.as_deref(),
                        None,
                        None,
                        Some(true),
                        None,
                        true,
                    )?;
                }
                for w in crate::pml::audit_orphan_pml_regions_for_mesh(
                    &ev,
                    &resolved_spec,
                    &resolved_spec.physics,
                    mesh_settings.active_domains.as_deref(),
                ) {
                    if w.severity == DiagnosticSeverity::Error {
                        return Err(Error::invalid(w.message));
                    }
                    pml_warnings.push(w);
                }
            }
        }
    }
    let spec = &resolved_spec;
    validate_spec(p, spec)?;
    let _pin_mixed = if !matches!(spec.study.kind.as_str(), "fdtd" | "dgtd" | "eme")
        && !is_mesh_free_planar_study(spec)
        && model.mesh().n_cells() > 0
    {
        Some(model.prepared().check_and_mixed()?)
    } else {
        None
    };
    p.validate_prepared(spec, model.prepared())?;
    let mut ctx =
        build_solve_ctx_with_project(registry, model, p, spec, library, progress, done, chain_models, Some(project))?;
    let lost_face_warnings = partial_condition_face_warnings(p, spec, model);
    ctx.prepared_mesh = Some(model.prepared().clone());
    ctx.compute_cell_fields = compute_cell_fields;
    for ex in extra_inputs {
        if ex.role == "temperature" {
            let (mut sum, mut count) = (0.0_f64, 0usize);
            for &v in &ex.field.values {
                if v.is_finite() && v > 0.0 {
                    sum += v;
                    count += 1;
                }
            }
            if count > 0 {
                ctx.temperature = Some(sum / count as f64);
            }
        }
        let tgt_mixed = model.mixed_mesh();
        let src_mixed = ex.src_model.mixed_mesh();
        let same = std::ptr::eq(Arc::as_ptr(ex.src_model), model as *const MeshedModel)
            || femcore::transfer::same_mixed_mesh(&src_mixed, &tgt_mixed);
        if same {
            if ex.role == "heat_source" {
                let has_cell_q =
                    ex.field.name == "Q_sbs" && ex.cell_fields.iter().any(|c| c.name == "Q_sbs" && !c.re.is_empty());
                if has_cell_q {
                    let tf = TransferredField {
                        physics: ex.owner.to_string(),
                        field: ex.field.name.clone(),
                        mesh: ex.src_model.mesh().clone(),
                        discretisation: None,
                        mixed_discretisation: Some(src_mixed.clone()),
                        domain_names: ex.src_model.domain_name_map(),
                        boundary_names: ex.src_model.boundary_name_map(),
                        order: ex.order.clamp(1, 2),
                        components: ex.field.components.len().max(1),
                        values: ex.field.values.clone(),
                        cell_fields: ex.cell_fields.clone(),
                    };
                    ctx.transferred_input_lists.entry(ex.role.to_string()).or_default().push((tf.clone(), 1.0));
                    ctx.transferred_inputs.insert(ex.role.to_string(), tf);
                } else {
                    ctx.input_lists.entry(ex.role.to_string()).or_default().push((ex.field.values.clone(), 1.0));
                }
            }
            ctx.inputs.insert(ex.role.to_string(), ex.field.values.clone());
        } else {
            let tf = TransferredField {
                physics: ex.owner.to_string(),
                field: ex.field.name.clone(),
                mesh: ex.src_model.mesh().clone(),
                discretisation: None,
                mixed_discretisation: Some(src_mixed),
                domain_names: ex.src_model.domain_name_map(),
                boundary_names: ex.src_model.boundary_name_map(),
                order: ex.order.clamp(1, 2),
                components: ex.field.components.len().max(1),
                values: ex.field.values.clone(),
                cell_fields: ex.cell_fields.clone(),
            };
            let target_order = (spec.order as usize).clamp(1, 2);
            let target_space = if target_order <= 1 {
                femcore::fem_mixed::LagrangeSpace::Order1
            } else {
                femcore::fem_mixed::LagrangeSpace::Order2Serendipity
            };
            let sampled = tf.sample_dofs_mixed(&tgt_mixed, &model.domain_name_map(), target_space)?;
            if sampled.missing > 0 && sampled.found.iter().all(|&ok| !ok) {
                return Err(Error::invalid(format!(
                    "the {} imported from '{}' ({}) cannot be transferred to the mesh of '{}': none of its nodes lie in regions '{}' was solved on (check `active_domains` of the two meshes)",
                    ex.role,
                    ex.owner,
                    ex.field.name,
                    p.id(),
                    ex.owner
                )));
            }
            if ex.role == "heat_source" {
                ctx.transferred_input_lists.entry(ex.role.to_string()).or_default().push((tf.clone(), 1.0));
            }
            ctx.inputs.insert(ex.role.to_string(), sampled.values);
            ctx.transferred_inputs.insert(ex.role.to_string(), tf);
        }
    }
    let pre_audit = crate::material_warnings::preflight(p, spec, &ctx, project.strict_material_range)?;
    let mut result = solve_prepared_maybe_hp_graded(p, project, model, spec, &mut ctx).map_err(|e| {
        let msg = e.to_string();
        if (msg.contains("do not exist in this mesh") || msg.contains("needs a fixed boundary"))
            && (project.has_own_mesh(&spec.physics) || project.mesh_for(&spec.physics).active_domains.is_some())
        {
            Error::invalid(format!(
                "{e} (hint: physics '{}' uses per-physics mesh/active_domains settings; restrict boundary selectors with boundary(region(...)) so they exist on this reduced mesh)",
                spec.physics
            ))
        } else {
            e
        }
    })?;
    if result.physics.is_empty() {
        result.physics = spec.physics.clone();
    }
    if result.study.is_empty() {
        result.study = spec.study.kind.clone();
    }
    name_domains(&mut result, model);
    crate::material_warnings::finalize(&mut result, p, spec, &ctx, project.strict_material_range, pre_audit)?;
    append_mesh_warnings(&mut result, model);
    pml_warnings.extend(lost_face_warnings);
    let (active_regions, pml_regions) = model_region_summary(model);
    if !pml_warnings.is_empty() || !active_regions.is_empty() || !pml_regions.is_empty() {
        let diag = result.diagnostics.get_or_insert_with(|| SolverDiagnostics {
            solver_kind: "direct".into(),
            converged: true,
            ..Default::default()
        });
        for w in pml_warnings {
            if !diag.warnings.iter().any(|e| e.code == w.code && e.message == w.message) {
                diag.warnings.push(w);
            }
        }
        if diag.active_regions.is_empty() {
            diag.active_regions = active_regions;
        }
        if diag.pml_regions.is_empty() {
            diag.pml_regions = pml_regions;
        }
    }
    if result.error_budget.as_ref().and_then(|b| b.spatial_discretization.as_ref()).is_none() {
        let diag_m = crate::auto_order::model_bbox_diag_m(model);
        crate::auto_order::attach_estimated_error(&mut result, model.mesh(), diag_m);
    }
    Ok(result)
}

fn mesh_warning_code(msg: &str) -> &'static str {
    if msg.contains("meshed volume") && msg.contains("CAD volume") {
        "mesh_volume_mismatch"
    } else if msg.contains("is empty: nothing of it is left") {
        "geom_empty_region"
    } else if msg.contains("has 0 facets in the 3D mesh") {
        "mesh_missing_boundary"
    } else if msg.contains("narrow coplanar sheet gap") {
        "mesh_sheet_gap_underresolved"
    } else if msg.contains("near-sheet z-slab thickness") {
        "mesh_sheet_z_underresolved"
    } else if msg.contains("singular_edges='quarter_point' skipped") {
        "quarter_point_requires_order_2"
    } else if msg.starts_with("size rule ") {
        "mesh_size_rule_ignored"
    } else if msg.starts_with("absorbing layer uses ") {
        "mesh_pml_layers"
    } else {
        "mesh_warning"
    }
}

/// Forwards deduplicated `MeshReport` warnings from `model` into `result.diagnostics.warnings` at `Warning` severity.
/// Boundary conditions whose selector resolves to some boundary labels that are not facets of the mesh the physics is
/// solved on (M4: e.g. faces of regions left out by `active_domains`). The physics applies such a condition to the faces
/// that remain, so the lost ones are named here instead of being dropped silently. A condition none of whose faces
/// exist is refused by the physics itself.
pub(crate) fn partial_condition_face_warnings(
    p: &dyn nyx_physics::Physics,
    spec: &ProblemSpec,
    model: &MeshedModel,
) -> Vec<DiagnosticWarning> {
    let Ok(mixed) = model.try_mixed_mesh() else {
        return Vec::new();
    };
    let known: std::collections::BTreeSet<i32> = mixed.facet_labels.iter().copied().collect();
    if known.is_empty() {
        return Vec::new();
    }
    let kinds = p.bc_kinds();
    let names = model.boundary_name_map();
    let mut out = Vec::new();
    for bc in &spec.bcs {
        let Some(d) = kinds.iter().find(|k| k.kind == bc.kind) else {
            continue;
        };
        if d.applies != nyx_physics::Applies::Boundary {
            continue;
        }
        let Ok(labels) = model.raw_boundaries(&bc.on) else {
            continue;
        };
        let lost: Vec<i32> = labels.iter().copied().filter(|l| !known.contains(l)).collect();
        if lost.is_empty() || lost.len() == labels.len() {
            continue;
        }
        let lost_names: Vec<String> =
            lost.iter().map(|l| names.get(l).map_or_else(|| format!("#{l}"), |n| format!("'{n}' (#{l})"))).collect();
        let message = format!(
            "condition '{}' on '{}' selects {} of its {} boundary face group(s) that are not in the mesh of '{}' and are ignored: {}",
            bc.kind,
            bc.on,
            lost.len(),
            labels.len(),
            spec.physics,
            lost_names.join(", ")
        );
        femcore::progress::note(format!("warning: {message}"));
        out.push(DiagnosticWarning {
            code: "condition_faces_not_in_mesh".into(),
            severity: DiagnosticSeverity::Warning,
            message,
        });
    }
    out
}

pub(crate) fn append_mesh_warnings(result: &mut SolveResult, model: &MeshedModel) {
    let mesh_warnings = model.warnings();
    if mesh_warnings.is_empty() {
        return;
    }
    let diag = result.diagnostics.get_or_insert_with(|| SolverDiagnostics {
        solver_kind: "direct".into(),
        converged: true,
        ..Default::default()
    });
    for msg in mesh_warnings {
        let code = mesh_warning_code(&msg);
        if !diag.warnings.iter().any(|w| w.code == code && w.message == msg) {
            diag.warnings.push(DiagnosticWarning {
                code: code.to_string(),
                severity: DiagnosticSeverity::Warning,
                message: msg,
            });
        }
    }
}

/// Runs a self-consistent two-way Anderson-accelerated coupled loop (`femcore::linalg::snes::anderson`,
/// default depth `m = 5`) between `source_spec` (exporting `"heat_source"`, importing `"temperature"`)
/// and `heat_spec` (stationary thermal problem exporting `"temperature"`, importing `"heat_source"`),
/// terminating when `||T^{k+1} - T^k||_inf / max(1.0, ||T^k||_inf) <= cfg.rtol`.
#[allow(clippy::too_many_arguments)]
pub fn solve_coupled(
    registry: &Registry,
    project: &Project,
    model: &MeshedModel,
    source_spec: &ProblemSpec,
    heat_spec: &ProblemSpec,
    cfg: &CoupledLoopConfig,
    library: &Arc<femcore::material::Library>,
    progress: &Arc<Progress>,
    done_before: &[(String, SolveResult)],
) -> Result<CoupledSolveOutput, Error> {
    let shared = Arc::new(model.shallow_clone());
    let empty_models = BTreeMap::new();
    solve_coupled_models(
        registry,
        project,
        &shared,
        &shared,
        source_spec,
        heat_spec,
        cfg,
        library,
        progress,
        done_before,
        &empty_models,
    )
}

/// Like [`solve_coupled`], allowing `source_spec` and `heat_spec` to execute on distinct per-physics
/// [`MeshedModel`] instances (`ADR 135` + `ADR 139`).
#[allow(clippy::too_many_arguments)]
struct MultiCoupledSolveOutput {
    aux_result: Option<SolveResult>,
    ems_result: Option<SolveResult>,
    sms_result: Option<SolveResult>,
    heat_result: SolveResult,
    iterations: usize,
    residual_history: Vec<f64>,
    rel_residual: f64,
}

#[derive(Default)]
struct ModeTrackState {
    opt_ref: Option<(SolveResult, usize)>,
    stokes_ref: Option<(SolveResult, usize)>,
    mech_ref: Option<(SolveResult, usize)>,
}

struct ConvergedMultiState {
    aux_res: Option<SolveResult>,
    ems_res: Option<SolveResult>,
    sms_res: Option<SolveResult>,
    heat_res: SolveResult,
    brillouin: Option<BrillouinHeatingField>,
    step_num: usize,
    rel_inf: f64,
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_coupled_models(
    registry: &Registry,
    project: &Project,
    src_model: &Arc<MeshedModel>,
    heat_model: &Arc<MeshedModel>,
    source_spec: &ProblemSpec,
    heat_spec: &ProblemSpec,
    cfg: &CoupledLoopConfig,
    library: &Arc<femcore::material::Library>,
    progress: &Arc<Progress>,
    done_before: &[(String, SolveResult)],
    chain_models: &BTreeMap<String, Arc<MeshedModel>>,
) -> Result<CoupledSolveOutput, Error> {
    let (aux_pair, ems_pair) = if source_spec.physics == heat_spec.physics {
        (Some((src_model, source_spec)), None)
    } else if source_spec.physics == "ems" {
        (None, Some((src_model, source_spec)))
    } else {
        (Some((src_model, source_spec)), None)
    };
    let out = solve_coupled_multi_models_opts(
        registry,
        project,
        aux_pair,
        ems_pair,
        None,
        heat_model,
        heat_spec,
        cfg,
        library,
        progress,
        done_before,
        chain_models,
        true,
    )?;
    let source_result = out
        .aux_result
        .or(out.ems_result)
        .ok_or_else(|| Error::Solver("coupled loop did not produce a source SolveResult".into()))?;
    Ok(CoupledSolveOutput {
        source_result,
        heat_result: out.heat_result,
        iterations: out.iterations,
        residual_history: out.residual_history,
        rel_residual: out.rel_residual,
    })
}

fn attach_brillouin_scalars(res: &mut SolveResult, bf: &BrillouinHeatingField) {
    res.scalars.push(("coupled_brillouin_p_sbs_w".into(), Scalar::Num(bf.p_sbs_w)));
    res.scalars.push(("coupled_brillouin_p_heat_w".into(), Scalar::Num(bf.p_heat_w)));
    if let Some(p_per_m) = bf.p_sbs_w_per_m {
        res.scalars.push(("coupled_brillouin_p_sbs_w_per_m".into(), Scalar::Num(p_per_m)));
    }
    if let Some(ph_per_m) = bf.p_heat_w_per_m {
        res.scalars.push(("coupled_brillouin_p_heat_w_per_m".into(), Scalar::Num(ph_per_m)));
    }
    res.scalars.push(("coupled_brillouin_f_visc".into(), Scalar::Num(bf.f_visc)));
    res.scalars.push(("coupled_brillouin_gamma_b_hz".into(), Scalar::Num(bf.gamma_b_hz)));
    if let Some(teff) = bf.t_eff_k {
        res.scalars.push(("coupled_brillouin_t_eff_k".into(), Scalar::Num(teff)));
    }
    if let Some(nth) = bf.n_th_phonons {
        res.scalars.push(("coupled_brillouin_n_th_phonons".into(), Scalar::Num(nth)));
    }
    res.scalars.push(("coupled_brillouin_peak_q_w_per_m3".into(), Scalar::Num(bf.peak_q_sbs_w_per_m3)));
    res.scalars.push(("coupled_brillouin_optical_mode".into(), Scalar::Num(bf.report.optical_mode as f64)));
    res.scalars.push(("coupled_brillouin_mechanical_mode".into(), Scalar::Num(bf.report.mechanical_mode as f64)));
}

fn infer_opt_freq_for_loop(spec: &ProblemSpec, res: &SolveResult, idx: usize) -> Option<f64> {
    let solved = matches!(res.study.as_str(), "cavity" | "axisymmetric_modes" | "driven")
        .then(|| {
            res.solutions.get(idx).and_then(|sol| {
                sol.value
                    .filter(|f| *f > 0.0 && f.is_finite())
                    .or_else(|| sol.eigenvalue.map(|e| e[0]).filter(|f| *f > 0.0 && f.is_finite()))
            })
        })
        .flatten();
    solved.or_else(|| {
        spec.study
            .params
            .get("freq")
            .or_else(|| spec.study.params.get("f_search"))
            .or_else(|| spec.params.get("freq"))
            .or_else(|| spec.params.get("f_search"))
            .and_then(serde_json::Value::as_f64)
            .filter(|f| *f > 0.0 && f.is_finite())
    })
}

#[allow(clippy::too_many_arguments)]
fn solve_coupled_multi_models_opts(
    registry: &Registry,
    project: &Project,
    aux_src: Option<(&Arc<MeshedModel>, &ProblemSpec)>,
    ems_src: Option<(&Arc<MeshedModel>, &ProblemSpec)>,
    sms_src: Option<(&Arc<MeshedModel>, &ProblemSpec)>,
    heat_model: &Arc<MeshedModel>,
    heat_spec: &ProblemSpec,
    cfg: &CoupledLoopConfig,
    library: &Arc<femcore::material::Library>,
    progress: &Arc<Progress>,
    done_before: &[(String, SolveResult)],
    chain_models: &BTreeMap<String, Arc<MeshedModel>>,
    compute_cell_fields: bool,
) -> Result<MultiCoupledSolveOutput, Error> {
    if cfg.max_iters < 1 {
        return Err(Error::invalid("coupled_loop.max_iters must be >= 1"));
    }
    if !(cfg.rtol > 0.0 && cfg.rtol.is_finite()) {
        return Err(Error::invalid("coupled_loop.rtol must be a positive finite number"));
    }
    if !(cfg.source_scale >= 0.0 && cfg.source_scale.is_finite()) {
        return Err(Error::invalid("coupled_loop.source_scale must be a non-negative finite number"));
    }
    if let Some(b) = &cfg.brillouin {
        if ems_src.is_none() || sms_src.is_none() {
            return Err(Error::invalid("coupled_loop.brillouin requires both 'ems' and 'sms' alongside 'dfs'"));
        }
        crate::project::validate_brillouin_loop_config(b)?;
    }

    let mut loop_models = chain_models.clone();
    if let Some((am, aspec)) = aux_src {
        loop_models.insert(aspec.physics.clone(), am.clone());
    }
    if let Some((em, espec)) = ems_src {
        loop_models.insert(espec.physics.clone(), em.clone());
    }
    if let Some((sm, sspec)) = sms_src {
        loop_models.insert(sspec.physics.clone(), sm.clone());
    }
    loop_models.insert(heat_spec.physics.clone(), heat_model.clone());

    let aux_view = aux_src.map(|(_, s)| project_view(project, &s.physics));
    let ems_view = ems_src.map(|(_, s)| project_view(project, &s.physics));
    let sms_view = sms_src.map(|(_, s)| project_view(project, &s.physics));
    let heat_view = project_view(project, &heat_spec.physics);

    // 1. Baseline thermal solve (zero imported heat source) to establish physical initial state T^(0).
    let heat_init = solve_spec_with_inputs_opts(
        registry,
        &heat_view,
        heat_model,
        heat_spec,
        library,
        progress,
        done_before,
        &loop_models,
        &[],
        compute_cell_fields || ems_src.is_some() || sms_src.is_some(),
    )?;
    let (_, init_sol, t0_field) =
        exported_entry(registry, &heat_spec.physics, Some(heat_spec), Some(library), &heat_init, "temperature")
            .ok_or_else(|| {
                Error::invalid(format!(
                    "coupled thermal problem '{}' ('{}') did not export a 'temperature' field",
                    heat_spec.physics, heat_spec.study.kind
                ))
            })?;
    let init_t_cell_fields = init_sol.cell_fields.clone();
    let t0 = &t0_field.values;
    if t0.is_empty() || t0.iter().any(|v| !v.is_finite()) {
        return Err(Error::NonFinite("initial thermal field T^(0) is empty or non-finite".into()));
    }
    let t_name = t0_field.name.clone();
    let t_unit = t0_field.unit.clone();
    let heat_order = heat_init.field_sample_order();
    let heat_target_order = (heat_spec.order as usize).clamp(1, 2);

    // Smooth C^1 positive-Kelvin diffeomorphism `psi: R -> (0, inf)` that is the exact identity `psi(u) == u`
    // for all `u >= t_floor` (preserving exact linear/multisecant Anderson convergence in Kelvin `T`) while
    // smoothly mapping `u < t_floor` to `t_floor * exp((u - t_floor) / t_floor) > 0` without flat-clamp kinks.
    let t0_min = t0.iter().copied().fold(f64::INFINITY, f64::min).max(1e-3);
    let t_floor = (0.5 * t0_min).clamp(1e-3, 50.0);
    let psi_to_kelvin = |u: f64| -> f64 {
        if u >= t_floor {
            u
        } else {
            t_floor * ((u - t_floor) / t_floor).max(-40.0).exp()
        }
    };
    let psi_from_kelvin = |tk: f64| -> f64 {
        let tc = tk.max(1e-12);
        if tc >= t_floor {
            tc
        } else {
            t_floor * (1.0 + (tc / t_floor).ln())
        }
    };
    let u0: Vec<f64> = t0.iter().map(|&tk| psi_from_kelvin(tk)).collect();

    type MultiPassResult = Result<(ConvergedMultiState, Vec<f64>), (Option<Error>, Option<f64>, usize)>;
    let run_pass = |depth: usize, beta: f64| -> MultiPassResult {
        let captured_err: RefCell<Option<Error>> = RefCell::new(None);
        let converged_state: RefCell<Option<ConvergedMultiState>> = RefCell::new(None);
        let last_rel: RefCell<Option<f64>> = RefCell::new(None);
        let residual_history: RefCell<Vec<f64>> = RefCell::new(Vec::new());
        let eval_counter: RefCell<usize> = RefCell::new(0);
        let track_state: RefCell<ModeTrackState> = RefCell::new(ModeTrackState::default());

        let mut g_map = |u: &[f64], gu: &mut [f64]| {
            if captured_err.borrow().is_some() {
                gu.fill(f64::NAN);
                return;
            }
            if u.iter().any(|v| !v.is_finite()) {
                *captured_err.borrow_mut() =
                    Some(Error::NonFinite("non-finite temperature vector encountered in coupled step".into()));
                gu.fill(f64::NAN);
                return;
            }
            let step_num = {
                let mut c = eval_counter.borrow_mut();
                *c += 1;
                *c
            };
            let t_cur: Vec<f64> = u.iter().map(|&ui| psi_to_kelvin(ui)).collect();

            let temp_extra = ExtraCoupledInput {
                role: "temperature",
                owner: &heat_spec.physics,
                field: Field::scalar(&t_name, &t_unit, t_cur.clone()),
                cell_fields: init_t_cell_fields.clone(),
                src_model: heat_model,
                order: heat_order,
            };

            let aux_res = match (aux_src, aux_view.as_ref()) {
                (Some((am, aspec)), Some(av)) => match solve_spec_with_inputs_opts(
                    registry,
                    av,
                    am,
                    aspec,
                    library,
                    progress,
                    done_before,
                    &loop_models,
                    std::slice::from_ref(&temp_extra),
                    true,
                ) {
                    Ok(r) => Some(r),
                    Err(e) => {
                        *captured_err.borrow_mut() = Some(e);
                        gu.fill(f64::NAN);
                        return;
                    }
                },
                _ => None,
            };

            let ems_res = match (ems_src, ems_view.as_ref()) {
                (Some((em, espec)), Some(ev)) => match solve_spec_with_inputs_opts(
                    registry,
                    ev,
                    em,
                    espec,
                    library,
                    progress,
                    done_before,
                    &loop_models,
                    std::slice::from_ref(&temp_extra),
                    true,
                ) {
                    Ok(r) => Some(r),
                    Err(e) => {
                        *captured_err.borrow_mut() = Some(e);
                        gu.fill(f64::NAN);
                        return;
                    }
                },
                _ => None,
            };

            let stokes_spec_opt = cfg.brillouin.as_ref().and_then(|b| b.stokes_problem.as_deref());
            let stokes_res = match (ems_src, ems_view.as_ref(), stokes_spec_opt) {
                (Some((em, _)), Some(ev), Some(stokes_spec)) => match solve_spec_with_inputs_opts(
                    registry,
                    ev,
                    em,
                    stokes_spec,
                    library,
                    progress,
                    done_before,
                    &loop_models,
                    std::slice::from_ref(&temp_extra),
                    true,
                ) {
                    Ok(r) => Some(r),
                    Err(e) => {
                        *captured_err.borrow_mut() = Some(e);
                        gu.fill(f64::NAN);
                        return;
                    }
                },
                _ => None,
            };

            let brillouin_pre = if let Some(b_cfg) = &cfg.brillouin {
                let (em, espec) = ems_src.expect("validated above");
                let er = ems_res.as_ref().expect("solved above");
                let req_opt = b_cfg.optical_mode.saturating_sub(1);
                if req_opt >= er.solutions.len() {
                    *captured_err.borrow_mut() = Some(Error::invalid(format!(
                        "coupled_loop.brillouin.optical_mode {} out of bounds (ems has {} solution(s))",
                        b_cfg.optical_mode,
                        er.solutions.len()
                    )));
                    gu.fill(f64::NAN);
                    return;
                }
                let stokes_target = stokes_res.as_ref().unwrap_or(er);
                let stokes_spec_ref = stokes_spec_opt.unwrap_or(espec);
                let req_stokes =
                    b_cfg.stokes_mode.map(|m| m.saturating_sub(1)).or_else(|| stokes_res.as_ref().map(|_| 0));
                if let Some(si) = req_stokes {
                    if si >= stokes_target.solutions.len() {
                        *captured_err.borrow_mut() = Some(Error::invalid(format!(
                            "coupled_loop.brillouin.stokes_mode {} out of bounds (stokes has {} solution(s))",
                            si + 1,
                            stokes_target.solutions.len()
                        )));
                        gu.fill(f64::NAN);
                        return;
                    }
                }
                let mut ts = track_state.borrow_mut();
                let opt_idx = if b_cfg.track_mode {
                    if let Some((ref r_res, r_idx)) = ts.opt_ref {
                        match track_mode_index(em.mesh(), r_res, r_idx, er) {
                            Ok((idx, _)) => idx,
                            Err(e) => {
                                *captured_err.borrow_mut() = Some(e);
                                gu.fill(f64::NAN);
                                return;
                            }
                        }
                    } else {
                        ts.opt_ref = Some((er.clone(), req_opt));
                        req_opt
                    }
                } else {
                    req_opt
                };
                let stokes_idx = match req_stokes {
                    Some(si) if b_cfg.track_mode => {
                        if let Some((ref r_res, r_idx)) = ts.stokes_ref {
                            match track_mode_index(em.mesh(), r_res, r_idx, stokes_target) {
                                Ok((idx, _)) => Some(idx),
                                Err(e) => {
                                    *captured_err.borrow_mut() = Some(e);
                                    gu.fill(f64::NAN);
                                    return;
                                }
                            }
                        } else {
                            ts.stokes_ref = Some((stokes_target.clone(), si));
                            Some(si)
                        }
                    }
                    other => other,
                };
                drop(ts);

                let dynamic_q_ac = if b_cfg.update_wavevector && sms_src.is_some_and(|(_, ss)| ss.study.kind == "modes")
                {
                    let f_p = infer_opt_freq_for_loop(espec, er, opt_idx);
                    let neff_p = er.solutions.get(opt_idx).and_then(|s| s.eigenvalue.map(|e| e[0]));
                    let s_idx = stokes_idx.unwrap_or(opt_idx);
                    let f_s = infer_opt_freq_for_loop(stokes_spec_ref, stokes_target, s_idx).or(f_p);
                    let neff_s = stokes_target.solutions.get(s_idx).and_then(|s| s.eigenvalue.map(|e| e[0])).or(neff_p);
                    if let (Some(fp), Some(np), Some(fs), Some(ns)) = (f_p, neff_p, f_s, neff_s) {
                        let beta_p = (2.0 * std::f64::consts::PI * fp * np) / femcore::optical::C0;
                        let q_ac = if stokes_res.is_some() && stokes_target.study == "modes" {
                            let beta_s = (2.0 * std::f64::consts::PI * fs * ns) / femcore::optical::C0;
                            (beta_p - beta_s).abs()
                        } else {
                            let beta_s_mag = (2.0 * std::f64::consts::PI * fs * ns.abs()) / femcore::optical::C0;
                            let is_fwd = matches!(
                                b_cfg.scattering.trim().to_ascii_lowercase().as_str(),
                                "forward" | "fwd" | "fsbs"
                            );
                            if is_fwd {
                                (beta_p.abs() - beta_s_mag).abs()
                            } else {
                                beta_p.abs() + beta_s_mag
                            }
                        };
                        q_ac.is_finite().then_some(q_ac)
                    } else {
                        None
                    }
                } else {
                    None
                };
                Some((opt_idx, stokes_idx, dynamic_q_ac))
            } else {
                None
            };

            let mut sspec_eff_storage: Option<ProblemSpec> = None;
            let sms_res = match (sms_src, sms_view.as_ref()) {
                (Some((sm, sspec)), Some(sv)) => {
                    let sspec_eff: &ProblemSpec = if let Some((_, _, Some(q_ac))) = brillouin_pre {
                        if sspec.study.kind == "modes" {
                            let mut s = sspec.clone();
                            if let Some(obj) = s.study.params.as_object_mut() {
                                obj.insert("wavevector".into(), serde_json::json!(q_ac));
                            }
                            sspec_eff_storage = Some(s);
                            sspec_eff_storage.as_ref().unwrap()
                        } else {
                            sspec
                        }
                    } else {
                        sspec
                    };
                    let mut sms_done = done_before.to_vec();
                    if let Some(ref er) = ems_res {
                        sms_done.push(("ems".into(), er.clone()));
                    }
                    match solve_spec_with_inputs_opts(
                        registry,
                        sv,
                        sm,
                        sspec_eff,
                        library,
                        progress,
                        &sms_done,
                        &loop_models,
                        std::slice::from_ref(&temp_extra),
                        compute_cell_fields || cfg.brillouin.is_some(),
                    ) {
                        Ok(r) => Some(r),
                        Err(e) => {
                            *captured_err.borrow_mut() = Some(e);
                            gu.fill(f64::NAN);
                            return;
                        }
                    }
                }
                _ => None,
            };

            // Collect optical / auxiliary heat sources (always backwards-compatible when brillouin is None)
            struct OwnedHeatSource<'a> {
                name: String,
                owner: &'a str,
                values: Vec<f64>,
                cell_fields: Vec<nyx_physics::CellField>,
                src_model: &'a Arc<MeshedModel>,
                order: usize,
            }
            fn push_exported_heat<'a>(
                registry: &Registry,
                cfg: &CoupledLoopConfig,
                spec: &'a ProblemSpec,
                library: &Arc<femcore::material::Library>,
                res: &SolveResult,
                src_model: &'a Arc<MeshedModel>,
                out: &mut Vec<OwnedHeatSource<'a>>,
            ) {
                if let Some((_, s_sol, qf)) =
                    exported_entry(registry, &spec.physics, Some(spec), Some(library), res, "heat_source")
                {
                    let mut q_imp = qf.values.clone();
                    if (cfg.source_scale - 1.0).abs() > 0.0 {
                        for qv in &mut q_imp {
                            *qv *= cfg.source_scale;
                        }
                    }
                    out.push(OwnedHeatSource {
                        name: qf.name.clone(),
                        owner: &spec.physics,
                        values: q_imp,
                        cell_fields: s_sol.cell_fields.clone(),
                        src_model,
                        order: res.field_sample_order(),
                    });
                } else if cfg.brillouin.is_none() {
                    let q_len = src_model.mixed_mesh().n_points();
                    out.push(OwnedHeatSource {
                        name: "Q_opt".into(),
                        owner: &spec.physics,
                        values: vec![0.0; q_len],
                        cell_fields: Vec::new(),
                        src_model,
                        order: 1,
                    });
                }
            }
            let mut owned_sources: Vec<OwnedHeatSource<'_>> = Vec::new();
            if let (Some((am, aspec)), Some(ref ar)) = (aux_src, &aux_res) {
                push_exported_heat(registry, cfg, aspec, library, ar, am, &mut owned_sources);
            }
            if let (Some((em, espec)), Some(ref er)) = (ems_src, &ems_res) {
                push_exported_heat(registry, cfg, espec, library, er, em, &mut owned_sources);
            }

            let mut brillouin_step: Option<BrillouinHeatingField> = None;
            if let Some(b_cfg) = &cfg.brillouin {
                let (em, espec) = ems_src.expect("validated above");
                let (sm, sspec) = sms_src.expect("validated above");
                let sspec_for_opts = sspec_eff_storage.as_ref().unwrap_or(sspec);
                let er = ems_res.as_ref().expect("solved above");
                let sr = sms_res.as_ref().expect("solved above");
                let (opt_idx, stokes_idx, _) = brillouin_pre.expect("validated above");

                let req_mech = b_cfg.mechanical_mode.saturating_sub(1);
                if req_mech >= sr.solutions.len() {
                    *captured_err.borrow_mut() = Some(Error::invalid(format!(
                        "coupled_loop.brillouin.mechanical_mode {} out of bounds (sms has {} solution(s))",
                        b_cfg.mechanical_mode,
                        sr.solutions.len()
                    )));
                    gu.fill(f64::NAN);
                    return;
                }

                let mut ts = track_state.borrow_mut();
                let mech_idx = if b_cfg.track_mode {
                    if let Some((ref r_res, r_idx)) = ts.mech_ref {
                        match track_mode_index(sm.mesh(), r_res, r_idx, sr) {
                            Ok((idx, _)) => idx,
                            Err(e) => {
                                *captured_err.borrow_mut() = Some(e);
                                gu.fill(f64::NAN);
                                return;
                            }
                        }
                    } else {
                        ts.mech_ref = Some((sr.clone(), req_mech));
                        req_mech
                    }
                } else {
                    req_mech
                };
                drop(ts);

                let scattering =
                    if matches!(b_cfg.scattering.trim().to_ascii_lowercase().as_str(), "forward" | "fwd" | "fsbs") {
                        ScatteringDirection::Forward
                    } else {
                        ScatteringDirection::Backward
                    };
                let dflt = OptomechanicsOptions::default();
                let mut opts = OptomechanicsOptions {
                    optical_mode_index: opt_idx,
                    stokes_mode_index: stokes_idx,
                    mechanical_mode_index: mech_idx,
                    length_m: b_cfg.length_m.unwrap_or(dflt.length_m),
                    scattering,
                    kappa_opt_hz: b_cfg.kappa_opt_hz,
                    ..dflt
                };
                if let (Some(ref sr_stokes), Some(s_spec)) = (&stokes_res, stokes_spec_opt) {
                    let s_idx = stokes_idx.unwrap_or(0);
                    opts.stokes_domain_names = em.domain_name_map();
                    opts.stokes_boundary_names = em.boundary_name_map();
                    if let Some(f) = infer_opt_freq_for_loop(s_spec, sr_stokes, s_idx) {
                        opts.stokes_freq_hz = Some(f);
                    }
                    if let Some(m) = sr_stokes
                        .scalar("azimuthal_order")
                        .map(|x| x.round() as i64)
                        .or_else(|| s_spec.study.params.get("azimuthal_order").and_then(serde_json::Value::as_i64))
                    {
                        opts.stokes_azimuthal_order = Some(m);
                    }
                }

                let mut temp_res = heat_init.clone();
                if let Some(sol0) = temp_res.solutions.first_mut() {
                    if let Some(f) = sol0.fields.iter_mut().find(|f| f.name == t_name) {
                        f.values = t_cur.clone();
                    }
                }
                let empty_keys = BTreeSet::new();
                if let Err(e) = crate::analyse::populate_optomechanics_options_from_specs(
                    registry,
                    Some(library),
                    em.as_ref(),
                    Some(espec),
                    er,
                    sm.as_ref(),
                    Some(sspec_for_opts),
                    sr,
                    Some((heat_model.as_ref(), &temp_res)),
                    &empty_keys,
                    &mut opts,
                ) {
                    *captured_err.borrow_mut() = Some(e);
                    gu.fill(f64::NAN);
                    return;
                }
                let b_params = BrillouinHeatingParams {
                    pump_power_w: b_cfg.pump_power_w,
                    stokes_power_w: b_cfg.stokes_power_w,
                    length_m: b_cfg.length_m,
                    q_mech_override: b_cfg.q_mech_override,
                    f_visc_override: b_cfg.f_visc_override,
                    kappa_opt_hz: b_cfg.kappa_opt_hz,
                    anti_stokes: b_cfg.anti_stokes,
                    ..Default::default()
                };
                let b_field = match compute_brillouin_phonon_heating(
                    em.mesh(),
                    er,
                    stokes_res.as_ref().map(|r| (em.mesh().as_ref(), r)),
                    sm.mesh(),
                    sr,
                    &opts,
                    &b_params,
                ) {
                    Ok(bf) => bf,
                    Err(e) => {
                        *captured_err.borrow_mut() = Some(e);
                        gu.fill(f64::NAN);
                        return;
                    }
                };
                let same_sms_heat = std::ptr::eq(Arc::as_ptr(sm), Arc::as_ptr(heat_model))
                    || same_mixed_mesh(&sm.mixed_mesh(), &heat_model.mixed_mesh());
                let (q_sbs_for_input, q_sbs_order) = if same_sms_heat && heat_target_order > 1 {
                    match b_field.prolongate_to_order(sm.mesh(), heat_target_order) {
                        Ok(v) => (v, heat_target_order),
                        Err(e) => {
                            *captured_err.borrow_mut() = Some(e);
                            gu.fill(f64::NAN);
                            return;
                        }
                    }
                } else {
                    (b_field.q_sbs_p1.clone(), 1usize)
                };
                let q_sbs_cell = b_field.q_sbs_cell_p1.clone();
                let q_sbs_nloc = sm.mixed_mesh().max_lagrange_nloc(LagrangeSpace::Order1);
                brillouin_step = Some(b_field);
                owned_sources.push(OwnedHeatSource {
                    name: "Q_sbs".into(),
                    owner: &sspec.physics,
                    values: q_sbs_for_input,
                    cell_fields: vec![nyx_physics::CellField {
                        name: "Q_sbs".into(),
                        unit: "W/m^3".into(),
                        nloc: q_sbs_nloc,
                        re: q_sbs_cell,
                        im: Vec::new(),
                        sample_order: Some(1),
                    }],
                    src_model: sm,
                    order: q_sbs_order,
                });
            }

            let heat_extras: Vec<ExtraCoupledInput<'_>> = owned_sources
                .iter()
                .map(|s| ExtraCoupledInput {
                    role: "heat_source",
                    owner: s.owner,
                    field: Field::scalar(&s.name, "W/m^3", s.values.clone()),
                    cell_fields: s.cell_fields.clone(),
                    src_model: s.src_model,
                    order: s.order,
                })
                .collect();

            let heat_res = match solve_spec_with_inputs_opts(
                registry,
                &heat_view,
                heat_model,
                heat_spec,
                library,
                progress,
                done_before,
                &loop_models,
                &heat_extras,
                compute_cell_fields,
            ) {
                Ok(r) => r,
                Err(e) => {
                    *captured_err.borrow_mut() = Some(e);
                    gu.fill(f64::NAN);
                    return;
                }
            };

            let Some(t_next_field) =
                exported(registry, &heat_spec.physics, Some(heat_spec), Some(library), &heat_res, "temperature")
            else {
                *captured_err.borrow_mut() =
                    Some(Error::Solver("thermal step inside coupled loop produced no 'temperature' field".into()));
                gu.fill(f64::NAN);
                return;
            };
            let t_next = &t_next_field.values;
            if t_next.len() != u.len() || t_next.iter().any(|v| !v.is_finite()) {
                *captured_err.borrow_mut() =
                    Some(Error::NonFinite("thermal step inside coupled loop produced non-finite temperature".into()));
                gu.fill(f64::NAN);
                return;
            }

            let diff_inf = t_next.iter().zip(&t_cur).map(|(&tn, &tk)| (tn - tk).abs()).fold(0.0_f64, f64::max);
            let norm_t_inf = t_cur.iter().map(|&tk| tk.abs()).fold(1.0_f64, f64::max);
            let rel_inf = diff_inf / norm_t_inf;
            residual_history.borrow_mut().push(rel_inf);

            if rel_inf <= cfg.rtol {
                *converged_state.borrow_mut() = Some(ConvergedMultiState {
                    aux_res,
                    ems_res,
                    sms_res,
                    heat_res,
                    brillouin: brillouin_step,
                    step_num,
                    rel_inf,
                });
                // Zero fixed-point residual `fk = gu - u = 0` so `snes::anderson` exits cleanly without an extra solve.
                gu.copy_from_slice(u);
            } else {
                for (gui, &tn) in gu.iter_mut().zip(t_next) {
                    *gui = psi_from_kelvin(tn);
                }
                *last_rel.borrow_mut() = Some(rel_inf);
            }
        };

        let fp_opts = FixedPointOptions { rtol: 0.0, atol: 0.0, max_it: cfg.max_iters.saturating_sub(1), beta, depth };
        let _anderson_out = anderson(&mut g_map, &u0, &fp_opts);

        let steps = *eval_counter.borrow();
        let err = captured_err.into_inner();
        let conv = converged_state.into_inner();
        let lr = last_rel.into_inner();
        let hist = residual_history.into_inner();

        if let Some(e) = err {
            return Err((Some(e), lr, steps));
        }
        if let Some(st) = conv {
            Ok((st, hist))
        } else {
            Err((None, lr, steps))
        }
    };

    let init_beta = if cfg.anderson_m == 0 { cfg.picard_damping.unwrap_or(1.0) } else { 1.0 };
    let mut used_picard_fallback = false;
    let (mut state, hist) = match run_pass(cfg.anderson_m, init_beta) {
        Ok(res) => res,
        Err((err_opt, last_rel, steps)) => {
            let can_fallback = cfg.anderson_m > 0
                && cfg.max_iters >= 2
                && match &err_opt {
                    None => true,
                    Some(Error::NonFinite(_)) => steps > 1,
                    _ => false,
                };
            if can_fallback {
                let beta_fb = cfg.picard_damping.unwrap_or(0.5);
                match run_pass(0, beta_fb) {
                    Ok(res) => {
                        used_picard_fallback = true;
                        res
                    }
                    Err((Some(e), _, _)) => return Err(e),
                    Err((None, lr2, _)) => {
                        let final_rel = lr2.or(last_rel).unwrap_or(f64::NAN);
                        return Err(Error::Solver(format!(
                            "coupled loop did not converge within {} Anderson + Picard fallback (beta = {beta_fb}) iterations (relative L_inf temperature residual {:.3e} > rtol {:.3e})",
                            cfg.max_iters, final_rel, cfg.rtol
                        )));
                    }
                }
            } else if let Some(e) = err_opt {
                return Err(e);
            } else {
                let final_rel = last_rel.unwrap_or(f64::NAN);
                return Err(Error::Solver(format!(
                    "coupled Anderson loop did not converge within {} iterations (relative L_inf temperature residual {:.3e} > rtol {:.3e})",
                    cfg.max_iters, final_rel, cfg.rtol
                )));
            }
        }
    };

    let iterations = state.step_num;
    let rel_residual = state.rel_inf;
    let summary_line = if used_picard_fallback {
        let beta_fb = cfg.picard_damping.unwrap_or(0.5);
        format!(
            "coupled damped Picard fallback (beta = {beta_fb}): converged in {iterations} iteration(s), ||dT||_inf / max(1, ||T||_inf) = {rel_residual:.3e} <= {:.3e}",
            cfg.rtol
        )
    } else {
        format!(
            "coupled Anderson loop (m = {}): converged in {iterations} iteration(s), ||dT||_inf / max(1, ||T||_inf) = {rel_residual:.3e} <= {:.3e}",
            cfg.anderson_m, cfg.rtol
        )
    };

    let stamp = |r: &mut SolveResult| {
        r.scalars.push(("coupled_iterations".into(), Scalar::Num(iterations as f64)));
        r.scalars.push(("coupled_rel_residual".into(), Scalar::Num(rel_residual)));
        if used_picard_fallback {
            r.scalars.push(("coupled_picard_fallback".into(), Scalar::Num(1.0)));
        }
        r.log.push(summary_line.clone());
    };
    if let Some(ref mut ar) = state.aux_res {
        stamp(ar);
    }
    if let Some(ref mut er) = state.ems_res {
        stamp(er);
    }
    if let Some(ref mut sr) = state.sms_res {
        stamp(sr);
    }
    stamp(&mut state.heat_res);

    // Expose Brillouin phonon heating telemetry and cell-scoped `"Q_sbs"` on `heat_res` and `sms_res` when active.
    if let Some(ref bf) = state.brillouin {
        attach_brillouin_scalars(&mut state.heat_res, bf);
        if let Some(ref mut sr) = state.sms_res {
            attach_brillouin_scalars(sr, bf);
        }
        if let (Some((sm, _)), Some(heat_sol)) = (sms_src, state.heat_res.solutions.last_mut()) {
            let n_expect = heat_sol.field("T").map_or(0, |f| f.values.len());
            if n_expect > 0 && !heat_sol.cell_fields.iter().any(|c| c.name == "Q_sbs") {
                let sm_mixed = sm.mixed_mesh();
                let heat_mixed = heat_model.mixed_mesh();
                let same_sms_heat =
                    std::ptr::eq(Arc::as_ptr(sm), Arc::as_ptr(heat_model)) || same_mixed_mesh(&sm_mixed, &heat_mixed);
                let heat_space =
                    if heat_target_order <= 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
                let heat_nloc = heat_mixed.max_lagrange_nloc(heat_space);
                if same_sms_heat {
                    if let Ok(q_cell) = bf.prolongate_cell_to_order(sm.mesh(), heat_target_order) {
                        if q_cell.len() == heat_mixed.n_cells() * heat_nloc {
                            heat_sol.cell_fields.push(nyx_physics::CellField {
                                name: "Q_sbs".into(),
                                unit: "W/m^3".into(),
                                nloc: heat_nloc,
                                re: q_cell,
                                im: vec![],
                                sample_order: None,
                            });
                        }
                    }
                } else if let (Ok(src_idx), Ok(tgt_idx)) = (
                    TransferIndex::new(SourceMesh::Mixed(&sm_mixed), &sm.domain_name_map(), TransferOptions::default()),
                    TransferIndex::new(
                        SourceMesh::Mixed(&heat_mixed),
                        &heat_model.domain_name_map(),
                        TransferOptions::default(),
                    ),
                ) {
                    let sm_nloc = sm_mixed.max_lagrange_nloc(LagrangeSpace::Order1);
                    let src_field = SourceField::MixedCell {
                        space: LagrangeSpace::Order1,
                        nloc: sm_nloc,
                        values: &bf.q_sbs_cell_p1,
                    };
                    if let Ok(proj) = project_scalar_conservative_weighted(
                        &src_idx,
                        &src_field,
                        &tgt_idx,
                        heat_target_order,
                        MassKind::Consistent,
                        bf.report.axisymmetric,
                    ) {
                        if proj.cell_values.len() == heat_mixed.n_cells() * heat_nloc {
                            heat_sol.cell_fields.push(nyx_physics::CellField {
                                name: "Q_sbs".into(),
                                unit: "W/m^3".into(),
                                nloc: heat_nloc,
                                re: proj.cell_values,
                                im: vec![],
                                sample_order: None,
                            });
                        }
                    }
                }
            }
        }
    }

    // When running intra-physics electrothermal (`dfs::{conduction,magnetodynamic} <-> dfs::heat_stationary`),
    // expose `P_joule (W)`, impedance/inductance scalars, and matching-order fields directly on `heat_res`
    // so single-physics `Project` callers can inspect both electrical and thermal quantities on `"dfs"`.
    if let (Some((_, aspec)), Some(ref ar)) = (aux_src, &state.aux_res) {
        if aspec.physics == heat_spec.physics {
            if let Some((_, Scalar::Num(pj))) = ar.scalars.iter().find(|(k, _)| k == "P_joule (W)") {
                state.heat_res.scalars.push(("P_joule (W)".into(), Scalar::Num(*pj * cfg.source_scale)));
            }
            for (k, v) in &ar.scalars {
                if (k == "inductance matrix"
                    || k == "impedance_matrix_data"
                    || k == "R_ac_over_R_dc"
                    || k.starts_with("R_ac")
                    || k.starts_with("R_dc"))
                    && !state.heat_res.scalars.iter().any(|(ek, _)| ek == k)
                {
                    state.heat_res.scalars.push((k.clone(), v.clone()));
                }
            }
            if let (Some(src_sol), Some(heat_sol)) = (ar.solutions.last(), state.heat_res.solutions.last_mut()) {
                let n_expect = heat_sol.field("T").map_or(0, |f| f.values.len());
                for fname in ["V", "|A|", "|B|", "Q_joule"] {
                    if heat_sol.field(fname).is_none() {
                        if let Some(f) = src_sol.field(fname).filter(|f| f.values.len() == n_expect) {
                            let vals = if fname == "Q_joule" && (cfg.source_scale - 1.0).abs() > 0.0 {
                                f.values.iter().map(|&v| v * cfg.source_scale).collect()
                            } else {
                                f.values.clone()
                            };
                            heat_sol.fields.push(Field::scalar(fname, &f.unit, vals));
                        }
                    }
                }
            }
        }
    }

    Ok(MultiCoupledSolveOutput {
        aux_result: state.aux_res,
        ems_result: state.ems_res,
        sms_result: state.sms_res,
        heat_result: state.heat_res,
        iterations,
        residual_history: hist,
        rel_residual,
    })
}

pub(crate) fn project_solve_order(
    registry: &Registry,
    project: &Project,
    library: Option<&Arc<femcore::material::Library>>,
    ids: &[&str],
) -> Result<Vec<String>, Error> {
    let items: Vec<(&str, Option<&ProblemSpec>)> = ids.iter().map(|&id| (id, project.spec(id))).collect();
    registry.solve_order_for_specs(&items, library)
}

struct CoupledLoopPlan<'a> {
    cfg: &'a CoupledLoopConfig,
    aux_spec: Option<&'a ProblemSpec>,
    ems_spec: Option<&'a ProblemSpec>,
    sms_spec: Option<&'a ProblemSpec>,
    heat_spec: &'a ProblemSpec,
}

fn coupled_plan<'a>(project: &'a Project, targets: &[String]) -> Result<Option<CoupledLoopPlan<'a>>, Error> {
    let Some(cfg) = project.coupled_loop.as_ref() else {
        return Ok(None);
    };
    let has_dfs = targets.iter().any(|t| t == "dfs");
    if !has_dfs {
        if cfg.brillouin.is_some() && targets.iter().any(|t| t == "ems" || t == "sms") && project.spec("dfs").is_none()
        {
            return Ok(None);
        }
        return Ok(None);
    }
    let Some(heat_spec) = project.spec("dfs") else {
        return Ok(None);
    };
    if !matches!(heat_spec.study.kind.as_str(), "heat_stationary" | "axisymmetric_heat_stationary") {
        return Ok(None);
    }
    let aux_spec = cfg.auxiliary.as_ref();
    let ems_spec = targets.iter().any(|t| t == "ems").then(|| project.spec("ems")).flatten();
    let sms_in_targets = targets.iter().any(|t| t == "sms");
    let sms_spec = if cfg.brillouin.is_some() {
        if ems_spec.is_none() || !sms_in_targets || project.spec("sms").is_none() {
            return Err(Error::invalid(
                "coupled_loop.brillouin requires both 'ems' and 'sms' in the solve targets alongside 'dfs'",
            ));
        }
        project.spec("sms")
    } else {
        None
    };

    if aux_spec.is_some() || ems_spec.is_some() || sms_spec.is_some() {
        Ok(Some(CoupledLoopPlan { cfg, aux_spec, ems_spec, sms_spec, heat_spec }))
    } else {
        Ok(None)
    }
}
/// Solves `targets` (and nothing else) in coupling order. The result of each is returned in the order it was solved.
pub fn run_chain(
    registry: &Registry,
    project: &Project,
    model: &MeshedModel,
    targets: &[String],
    library: &Arc<femcore::material::Library>,
    progress: Arc<Progress>,
) -> Result<Vec<SolveResult>, Error> {
    match run_chain_partial(registry, project, model, targets, library, progress) {
        (results, None) => Ok(results),
        (_, Some(e)) => Err(e),
    }
}

/// Like `run_chain`, but when a physics fails the physics solved before it are returned with the error: a failed `sms` keeps the `ems` result
/// it took its field from (a failure fails the physics after it in the chain, not the ones before).
pub fn run_chain_partial(
    registry: &Registry,
    project: &Project,
    model: &MeshedModel,
    targets: &[String],
    library: &Arc<femcore::material::Library>,
    progress: Arc<Progress>,
) -> (Vec<SolveResult>, Option<Error>) {
    run_chain_partial_with(registry, project, model, targets, library, progress, project.mesh.retain_amr_data)
}

pub(crate) fn run_chain_partial_with(
    registry: &Registry,
    project: &Project,
    model: &MeshedModel,
    targets: &[String],
    library: &Arc<femcore::material::Library>,
    progress: Arc<Progress>,
    retain_amr_data: bool,
) -> (Vec<SolveResult>, Option<Error>) {
    run_chain_partial_opts(registry, project, model, targets, library, progress, retain_amr_data, true, true)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn run_chain_partial_opts(
    registry: &Registry,
    project: &Project,
    model: &MeshedModel,
    targets: &[String],
    library: &Arc<femcore::material::Library>,
    progress: Arc<Progress>,
    retain_amr_data: bool,
    save_fields: bool,
    need_cell_fields_for_post: bool,
) -> (Vec<SolveResult>, Option<Error>) {
    let base = Arc::new(model.shallow_clone());
    let out = run_chain_core_opts(
        registry,
        project,
        base,
        targets,
        library,
        progress,
        retain_amr_data,
        false,
        save_fields,
        need_cell_fields_for_post,
        &FemcoreMesher,
        Vec::new(),
        BTreeMap::new(),
    );
    (out.results, out.failed)
}

/// Like [`run_chain_partial`], and runs multi-pass AMR (`dfs`, `ems::cavity`, or `sms`) when configured,
/// returning the final adapted [`MeshedModel`] alongside the solved results.
pub fn run_chain_partial_amr(
    registry: &Registry,
    project: &Project,
    model: Arc<MeshedModel>,
    targets: &[String],
    library: &Arc<femcore::material::Library>,
    progress: Arc<Progress>,
) -> (Arc<MeshedModel>, Vec<SolveResult>, Option<Error>) {
    run_chain_partial_amr_with(registry, project, model, targets, library, progress, project.mesh.retain_amr_data)
}

pub(crate) fn run_chain_partial_amr_with(
    registry: &Registry,
    project: &Project,
    model: Arc<MeshedModel>,
    targets: &[String],
    library: &Arc<femcore::material::Library>,
    progress: Arc<Progress>,
    retain_amr_data: bool,
) -> (Arc<MeshedModel>, Vec<SolveResult>, Option<Error>) {
    run_chain_partial_amr_opts(registry, project, model, targets, library, progress, retain_amr_data, true, true)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn run_chain_partial_amr_opts(
    registry: &Registry,
    project: &Project,
    model: Arc<MeshedModel>,
    targets: &[String],
    library: &Arc<femcore::material::Library>,
    progress: Arc<Progress>,
    retain_amr_data: bool,
    save_fields: bool,
    need_cell_fields_for_post: bool,
) -> (Arc<MeshedModel>, Vec<SolveResult>, Option<Error>) {
    let out = run_chain_core_opts(
        registry,
        project,
        model,
        targets,
        library,
        progress,
        retain_amr_data,
        true,
        save_fields,
        need_cell_fields_for_post,
        &FemcoreMesher,
        Vec::new(),
        BTreeMap::new(),
    );
    (out.model, out.results, out.failed)
}

/// The chain with AMR where configured, per-physics meshes made with `mesher`, and the mesh of every result.
#[allow(clippy::too_many_arguments)]
pub fn run_chain_models(
    registry: &Registry,
    project: &Project,
    model: Arc<MeshedModel>,
    targets: &[String],
    library: &Arc<femcore::material::Library>,
    progress: Arc<Progress>,
    retain_amr_data: bool,
    mesher: &dyn Mesher,
) -> ChainOutcome {
    run_chain_models_opts(registry, project, model, targets, library, progress, retain_amr_data, true, true, mesher)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn run_chain_models_opts(
    registry: &Registry,
    project: &Project,
    model: Arc<MeshedModel>,
    targets: &[String],
    library: &Arc<femcore::material::Library>,
    progress: Arc<Progress>,
    retain_amr_data: bool,
    save_fields: bool,
    need_cell_fields_for_post: bool,
    mesher: &dyn Mesher,
) -> ChainOutcome {
    run_chain_models_seeded_opts(
        registry,
        project,
        model,
        targets,
        library,
        progress,
        retain_amr_data,
        save_fields,
        need_cell_fields_for_post,
        mesher,
        Vec::new(),
        BTreeMap::new(),
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn run_chain_models_seeded_opts(
    registry: &Registry,
    project: &Project,
    model: Arc<MeshedModel>,
    targets: &[String],
    library: &Arc<femcore::material::Library>,
    progress: Arc<Progress>,
    retain_amr_data: bool,
    save_fields: bool,
    need_cell_fields_for_post: bool,
    mesher: &dyn Mesher,
    seed_done: Vec<(String, SolveResult)>,
    seed_models: BTreeMap<String, Arc<MeshedModel>>,
) -> ChainOutcome {
    run_chain_core_opts(
        registry,
        project,
        model,
        targets,
        library,
        progress,
        retain_amr_data,
        true,
        save_fields,
        need_cell_fields_for_post,
        mesher,
        seed_done,
        seed_models,
    )
}

#[allow(clippy::too_many_arguments)]
fn run_chain_core_opts(
    registry: &Registry,
    project: &Project,
    mut model: Arc<MeshedModel>,
    targets: &[String],
    library: &Arc<femcore::material::Library>,
    progress: Arc<Progress>,
    retain_amr_data: bool,
    amr: bool,
    save_fields: bool,
    need_cell_fields_for_post: bool,
    mesher: &dyn Mesher,
    seed_done: Vec<(String, SolveResult)>,
    seed_models: BTreeMap<String, Arc<MeshedModel>>,
) -> ChainOutcome {
    let target_set: std::collections::HashSet<&str> = targets.iter().map(String::as_str).collect();
    let seed_ids: std::collections::HashSet<String> = seed_done.iter().map(|(id, _)| id.clone()).collect();
    let mut models: BTreeMap<String, Arc<MeshedModel>> = seed_models;
    let mut local_meshes: BTreeMap<String, Arc<MeshedModel>> = BTreeMap::new();
    let mut done: Vec<(String, SolveResult)> = seed_done;

    let plan_opt = match coupled_plan(project, targets) {
        Ok(p) => p,
        Err(e) => return ChainOutcome { model, results: vec![], models, failed: Some(e) },
    };
    let order = if let Some(plan) = plan_opt {
        let coupled_compute_cf = {
            let coupled_ids = [
                plan.aux_spec.map(|s| s.physics.as_str()),
                plan.ems_spec.map(|s| s.physics.as_str()),
                plan.sms_spec.map(|s| s.physics.as_str()),
                Some(plan.heat_spec.physics.as_str()),
            ];
            let done_ids = [
                plan.ems_spec.map(|s| s.physics.as_str()),
                plan.sms_spec.map(|s| s.physics.as_str()),
                Some(plan.heat_spec.physics.as_str()),
            ];
            let rem: Vec<&str> = targets
                .iter()
                .map(String::as_str)
                .filter(|&id| !done_ids.iter().flatten().any(|&did| did == id))
                .collect();
            let coupled_exported_to_rem = coupled_ids.iter().flatten().any(|&cid| {
                registry.get(cid).is_some_and(|cp| {
                    let exports =
                        project.spec(cid).map_or_else(|| cp.exports(), |sp| cp.spec_exports(sp, Some(library)));
                    rem.iter().any(|&rid| {
                        registry.get(rid).is_some_and(|rp| {
                            let imps =
                                project.spec(rid).map_or_else(|| rp.imports(), |sp| rp.study_imports(&sp.study.kind));
                            imps.iter().any(|imp| exports.iter().any(|exp| exp.role == imp.role))
                        })
                    })
                })
            });
            save_fields || need_cell_fields_for_post || coupled_exported_to_rem
        };
        let mut resolve_model = |phys: &str| -> Result<Arc<MeshedModel>, Error> {
            if project.has_own_mesh(phys) {
                let _installed = femcore::progress::install(&progress);
                model_for_physics(registry, project, phys, &model, library, mesher, &mut local_meshes)
            } else {
                Ok(model.clone())
            }
        };
        let heat_model = match resolve_model(&plan.heat_spec.physics) {
            Ok(m) => m,
            Err(e) => return ChainOutcome { model, results: vec![], models, failed: Some(e) },
        };
        let aux_model = if let Some(aux_spec) = plan.aux_spec {
            let am = if aux_spec.physics == plan.heat_spec.physics {
                Ok(heat_model.clone())
            } else {
                resolve_model(&aux_spec.physics)
            };
            match am {
                Ok(m) => Some((m, aux_spec)),
                Err(e) => return ChainOutcome { model, results: vec![], models, failed: Some(e) },
            }
        } else {
            None
        };
        let ems_model = if let Some(ems_spec) = plan.ems_spec {
            match resolve_model(&ems_spec.physics) {
                Ok(m) => Some((m, ems_spec)),
                Err(e) => return ChainOutcome { model, results: vec![], models, failed: Some(e) },
            }
        } else {
            None
        };
        let sms_model = if let Some(sms_spec) = plan.sms_spec {
            match resolve_model(&sms_spec.physics) {
                Ok(m) => Some((m, sms_spec)),
                Err(e) => return ChainOutcome { model, results: vec![], models, failed: Some(e) },
            }
        } else {
            None
        };

        let coupled_res = solve_coupled_multi_models_opts(
            registry,
            project,
            aux_model.as_ref().map(|(m, s)| (m, *s)),
            ems_model.as_ref().map(|(m, s)| (m, *s)),
            sms_model.as_ref().map(|(m, s)| (m, *s)),
            &heat_model,
            plan.heat_spec,
            plan.cfg,
            library,
            &progress,
            &done,
            &models,
            coupled_compute_cf,
        );
        match coupled_res {
            Ok(mut out) => {
                let strip_res = |r: &mut SolveResult| {
                    if !retain_amr_data {
                        nyx_physics::ElectroAmrData::strip_from(r);
                        nyx_physics::CellErrorIndicator::strip_from(r);
                    }
                };
                if let (Some((em, espec)), Some(mut er)) = (ems_model, out.ems_result.take()) {
                    strip_res(&mut er);
                    models.insert(espec.physics.clone(), em);
                    done.push((espec.physics.clone(), er));
                }
                if let (Some((sm, sspec)), Some(mut sr)) = (sms_model, out.sms_result.take()) {
                    strip_res(&mut sr);
                    models.insert(sspec.physics.clone(), sm);
                    done.push((sspec.physics.clone(), sr));
                }
                strip_res(&mut out.heat_result);
                models.insert(plan.heat_spec.physics.clone(), heat_model);
                done.push((plan.heat_spec.physics.clone(), out.heat_result));
            }
            Err(e) => return ChainOutcome { model, results: vec![], models, failed: Some(e) },
        }

        let rem: Vec<&str> =
            targets.iter().map(String::as_str).filter(|&id| !done.iter().any(|(d, _)| d == id)).collect();
        if rem.is_empty() {
            Vec::new()
        } else {
            match project_solve_order(registry, project, Some(library), &rem) {
                Ok(o) => o,
                Err(e) => {
                    return ChainOutcome {
                        model,
                        results: done.into_iter().map(|(_, r)| r).collect(),
                        models,
                        failed: Some(e),
                    };
                }
            }
        }
    } else {
        let ids: Vec<&str> = targets.iter().map(String::as_str).collect();
        match project_solve_order(registry, project, Some(library), &ids) {
            Ok(o) => o,
            Err(e) => return ChainOutcome { model, results: vec![], models, failed: Some(e) },
        }
    };

    let mut failed = None;
    for (idx, id) in order.iter().enumerate() {
        if progress.is_cancelled() {
            failed = Some(Error::Cancelled);
            break;
        }
        let own = project.has_own_mesh(id);
        let target = if own {
            let _installed = femcore::progress::install(&progress);
            match model_for_physics(registry, project, id, &model, library, mesher, &mut local_meshes) {
                Ok(m) => m,
                Err(e) => {
                    failed = Some(e);
                    break;
                }
            }
        } else {
            model.clone()
        };
        let exported_to_downstream = registry.get(id).is_some_and(|p| {
            let exports = project.spec(id).map_or_else(|| p.exports(), |sp| p.spec_exports(sp, Some(library)));
            order[idx + 1..].iter().any(|later| {
                registry.get(later).is_some_and(|lp| {
                    let imps = project.spec(later).map_or_else(|| lp.imports(), |sp| lp.study_imports(&sp.study.kind));
                    imps.iter().any(|imp| exports.iter().any(|exp| exp.role == imp.role))
                })
            })
        });
        let compute_cf = save_fields || need_cell_fields_for_post || exported_to_downstream;
        let view = project_view(project, id);
        let view: &Project = &view;
        let step = {
            let use_electro_amr = amr && crate::amr::project_uses_electro_amr(view, targets);
            let use_ems_amr = amr && crate::amr::project_uses_ems_cavity_amr(view, targets);
            let use_ems_driven_amr = amr && crate::amr::project_uses_ems_driven_amr(view, targets);
            let use_sms_amr = amr && crate::amr::project_uses_sms_amr(view, targets);
            let spec_auto = view.spec(id).is_some_and(|s| s.auto_order);
            if spec_auto {
                let spec = view.spec(id).expect("checked is_some");
                crate::auto_order::solve_auto_order(
                    registry, view, &target, spec, library, &progress, &done, &models, compute_cf,
                )
                .map(|(m, mut r)| {
                    if !retain_amr_data {
                        nyx_physics::ElectroAmrData::strip_from(&mut r);
                        nyx_physics::CellErrorIndicator::strip_from(&mut r);
                    }
                    (m, r)
                })
            } else if id == "dfs" && use_electro_amr {
                crate::amr::solve_dfs_with_amr_opts(
                    registry,
                    view,
                    target.clone(),
                    library,
                    &progress,
                    &done,
                    &models,
                    retain_amr_data,
                )
            } else if id == "ems" && use_ems_amr {
                crate::amr::solve_ems_cavity_with_amr(
                    registry,
                    view,
                    target.clone(),
                    library,
                    &progress,
                    &done,
                    &models,
                    retain_amr_data,
                )
            } else if id == "ems" && use_ems_driven_amr {
                crate::amr::solve_ems_driven_with_amr_opts(
                    registry,
                    view,
                    target.clone(),
                    library,
                    &progress,
                    &done,
                    &models,
                    retain_amr_data,
                )
            } else if id == "sms" && use_sms_amr {
                crate::amr::solve_sms_with_amr(
                    registry,
                    view,
                    target.clone(),
                    library,
                    &progress,
                    &done,
                    &models,
                    retain_amr_data,
                )
            } else {
                solve_one_single_opts(registry, view, &target, id, library, &progress, &done, &models, compute_cf).map(
                    |mut r| {
                        if !retain_amr_data {
                            nyx_physics::ElectroAmrData::strip_from(&mut r);
                            nyx_physics::CellErrorIndicator::strip_from(&mut r);
                        }
                        (target.clone(), r)
                    },
                )
            }
        };
        match step {
            Ok((next_model, result)) => {
                if own {
                    models.insert(id.clone(), next_model);
                } else {
                    model = next_model;
                    models.insert(id.clone(), model.clone());
                }
                done.push((id.clone(), result));
            }
            Err(e) => {
                failed = Some(e);
                break;
            }
        }
    }
    let results = done
        .into_iter()
        .filter(|(id, _)| target_set.contains(id.as_str()) || !seed_ids.contains(id))
        .map(|(_, r)| r)
        .collect();
    ChainOutcome { model, results, models, failed }
}

/// Builds a [`Ctx`] with imported fields from previously solved physics in `done`. An import solved on another mesh than `model` (per-physics
/// meshing) is transferred by canonical region name: `inputs` gets it sampled at the dofs of `model`, `transferred_inputs` the field itself.
#[allow(clippy::too_many_arguments)]
pub(crate) fn build_solve_ctx<'a>(
    registry: &Registry,
    model: &'a MeshedModel,
    p: &dyn nyx_physics::Physics,
    spec: &nyx_physics::ProblemSpec,
    library: &Arc<femcore::material::Library>,
    progress: &Arc<Progress>,
    done: &[(String, SolveResult)],
    chain_models: &BTreeMap<String, Arc<MeshedModel>>,
) -> Result<Ctx<'a>, Error> {
    build_solve_ctx_with_project(registry, model, p, spec, library, progress, done, chain_models, None)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn build_solve_ctx_with_project<'a>(
    registry: &Registry,
    model: &'a MeshedModel,
    p: &dyn nyx_physics::Physics,
    spec: &nyx_physics::ProblemSpec,
    library: &Arc<femcore::material::Library>,
    progress: &Arc<Progress>,
    done: &[(String, SolveResult)],
    chain_models: &BTreeMap<String, Arc<MeshedModel>>,
    project: Option<&Project>,
) -> Result<Ctx<'a>, Error> {
    let mut ctx = Ctx::new(model);
    ctx.progress = progress.clone();
    ctx.library = Some(library.clone());
    ctx.wavelength = crate::materials::study_wavelength(p, spec);
    ctx.frequency = crate::materials::study_frequency(p, spec);
    if let Some(proj) = project {
        if proj.mesh_for(&spec.physics).sweep.is_none() {
            ctx.geom_feature_list = Some(proj.geometry.clone());
        }
    }
    if is_mesh_free_planar_study(spec) && model.evaluated().list.dim == 3 {
        if let Some(pm) = try_build_planar_model_for_ctx(model, p, spec, &ctx, library, project)? {
            ctx.planar_model = Some(Arc::new(pm));
        }
    }
    for imp in p.study_imports(&spec.study.kind) {
        let matches: Vec<_> = done
            .iter()
            .filter_map(|(o, r)| {
                if !is_active_import_edge(o, &r.study) {
                    return None;
                }
                exported_entry(registry, o, project.and_then(|pr| pr.spec(o)), Some(library), r, &imp.role)
                    .map(|(link, sol, f)| (o, r, link, sol, f))
            })
            .collect();
        if matches.is_empty() {
            continue;
        }
        let use_sum = imp.combine == nyx_physics::CombineOp::Sum
            || matches.iter().any(|(_, _, link, _, _)| link.combine == nyx_physics::CombineOp::Sum);
        let target_order = (spec.order as usize).clamp(1, 2);
        let tgt_mixed = model.mixed_mesh();
        let target_space = if target_order <= 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };

        if use_sum {
            ctx.input_lists.entry(imp.role.clone()).or_default();
            for (owner, result, _link, sol, field) in matches {
                let values = field.values.clone();
                let other = chain_models.get(owner).filter(|sm| {
                    !std::ptr::eq(Arc::as_ptr(sm), model as *const MeshedModel)
                        && !same_mixed_mesh(&sm.result_mixed_mesh(result), &tgt_mixed)
                });
                let Some(sm) = other else {
                    ctx.input_lists.entry(imp.role.clone()).or_default().push((values.clone(), 1.0));
                    ctx.inputs.entry(imp.role.clone()).or_insert(values);
                    continue;
                };
                let src_mixed = sm.result_mixed_mesh(result);
                let tf = TransferredField {
                    physics: owner.clone(),
                    field: field.name.clone(),
                    mesh: sm.mesh().clone(),
                    discretisation: None,
                    mixed_discretisation: Some(src_mixed),
                    domain_names: sm.domain_name_map(),
                    boundary_names: sm.boundary_name_map(),
                    order: result.field_sample_order(),
                    components: field.components.len().max(1),
                    values,
                    cell_fields: sol.cell_fields.clone(),
                };
                let sampled = tf.sample_dofs_mixed(&tgt_mixed, &model.domain_name_map(), target_space)?;
                let allow_partial = imp.role == "heat_source" || p.id() == "ems" || p.id() == "dfs";
                if sampled.missing > 0 && (!allow_partial || sampled.found.iter().all(|&ok| !ok)) {
                    return Err(Error::invalid(format!(
                        "the {} imported from '{owner}' ({}) cannot be transferred to the mesh of '{}': {} of its nodes lie in regions '{owner}' was not solved on (check `active_domains` of the two meshes)",
                        imp.role,
                        field.name,
                        p.id(),
                        sampled.missing
                    )));
                }
                {
                    let _installed = femcore::progress::install(progress);
                    femcore::progress::note(format!(
                        "{}: '{}' of '{owner}' transferred from its own mesh by region name ({} nodes snapped to their region)",
                        imp.role, field.name, sampled.snapped
                    ));
                }
                ctx.transferred_input_lists.entry(imp.role.clone()).or_default().push((tf.clone(), 1.0));
                ctx.inputs.entry(imp.role.clone()).or_insert(sampled.values);
                ctx.transferred_inputs.entry(imp.role.clone()).or_insert(tf);
            }
            continue;
        }

        let Some(&(owner, result, ref _link, sol, field)) = matches.last() else {
            continue;
        };
        let values = field.values.clone();
        if imp.role == "temperature" && ctx.temperature.is_none() {
            let (mut sum, mut count) = (0.0_f64, 0usize);
            for &v in &values {
                if v.is_finite() && v > 0.0 {
                    sum += v;
                    count += 1;
                }
            }
            if count > 0 {
                ctx.temperature = Some(sum / count as f64);
            }
        }
        // the zero-cost path: the exporter was solved on this very mesh (or the chain does not say otherwise)
        let other = chain_models.get(owner).filter(|sm| {
            !std::ptr::eq(Arc::as_ptr(sm), model as *const MeshedModel)
                && !same_mixed_mesh(&sm.result_mixed_mesh(result), &tgt_mixed)
        });
        let Some(sm) = other else {
            ctx.inputs.insert(imp.role.clone(), values);
            continue;
        };
        let src_mixed = sm.result_mixed_mesh(result);
        let tf = TransferredField {
            physics: owner.clone(),
            field: field.name.clone(),
            mesh: sm.mesh().clone(),
            discretisation: None,
            mixed_discretisation: Some(src_mixed),
            domain_names: sm.domain_name_map(),
            boundary_names: sm.boundary_name_map(),
            order: result.field_sample_order(),
            components: field.components.len().max(1),
            values,
            cell_fields: sol.cell_fields.clone(),
        };
        let sampled = tf.sample_dofs_mixed(&tgt_mixed, &model.domain_name_map(), target_space)?;
        let allow_partial = imp.role == "heat_source" || p.id() == "ems" || p.id() == "dfs";
        if sampled.missing > 0 && (!allow_partial || sampled.found.iter().all(|&ok| !ok)) {
            return Err(Error::invalid(format!(
                "the {} imported from '{owner}' ({}) cannot be transferred to the mesh of '{}': {} of its nodes lie in regions '{owner}' was not solved on (check `active_domains` of the two meshes)",
                imp.role,
                field.name,
                p.id(),
                sampled.missing
            )));
        }
        {
            let _installed = femcore::progress::install(progress);
            femcore::progress::note(format!(
                "{}: '{}' of '{owner}' transferred from its own mesh by region name ({} nodes snapped to their region)",
                imp.role, field.name, sampled.snapped
            ));
        }
        ctx.inputs.insert(imp.role.clone(), sampled.values);
        ctx.transferred_inputs.insert(imp.role.clone(), tf);
    }
    Ok(ctx)
}

/// One physics of a chain, with the fields of the physics solved before it.
#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_one_single(
    registry: &Registry,
    project: &Project,
    model: &MeshedModel,
    id: &str,
    library: &Arc<femcore::material::Library>,
    progress: &Arc<Progress>,
    done: &[(String, SolveResult)],
    chain_models: &BTreeMap<String, Arc<MeshedModel>>,
) -> Result<SolveResult, Error> {
    solve_one_single_opts(registry, project, model, id, library, progress, done, chain_models, true)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_spec_fixed_opts(
    registry: &Registry,
    project: &Project,
    model: &MeshedModel,
    spec: &ProblemSpec,
    library: &Arc<femcore::material::Library>,
    progress: &Arc<Progress>,
    done: &[(String, SolveResult)],
    chain_models: &BTreeMap<String, Arc<MeshedModel>>,
    compute_cell_fields: bool,
) -> Result<SolveResult, Error> {
    solve_spec_with_inputs_opts(
        registry,
        project,
        model,
        spec,
        library,
        progress,
        done,
        chain_models,
        &[],
        compute_cell_fields,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_one_single_opts(
    registry: &Registry,
    project: &Project,
    model: &MeshedModel,
    id: &str,
    library: &Arc<femcore::material::Library>,
    progress: &Arc<Progress>,
    done: &[(String, SolveResult)],
    chain_models: &BTreeMap<String, Arc<MeshedModel>>,
    compute_cell_fields: bool,
) -> Result<SolveResult, Error> {
    if progress.is_cancelled() {
        return Err(Error::Cancelled);
    }
    let _ = physics_for(registry, id)?;
    let spec = project
        .spec(id)
        .ok_or_else(|| Error::invalid(format!("the project has no problem for '{id}'; add the physics first")))?;
    let mesh_settings = project.mesh_for(id);
    if id == "dfs"
        && spec.study.kind == "electrostatic"
        && mesh_settings.singular_edges.as_deref() == Some("quarter_point")
    {
        let fb = spec.study.params.get("flux_bounds").and_then(|v| v.as_str()).unwrap_or("none");
        let ps_amr = spec.study.params.get("adapt_passes").and_then(|v| v.as_i64()).unwrap_or(1) > 1
            && spec.study.params.get("adapt_estimator").and_then(|v| v.as_str()) == Some("prager_synge");
        if fb != "none" || ps_amr {
            return Err(Error::invalid(
                "flux_bounds / prager_synge cannot be combined with singular_edges='quarter_point': contravariant Piola-mapped Raviart-Thomas fluxes have divergent L^2 energy on singular quarter-point (det J -> 0) CurvedTets",
            ));
        }
    }
    if spec.auto_order {
        return crate::auto_order::solve_auto_order(
            registry,
            project,
            &Arc::new(model.shallow_clone()),
            spec,
            library,
            progress,
            done,
            chain_models,
            compute_cell_fields,
        )
        .map(|(_, r)| r);
    }
    solve_spec_with_inputs_opts(
        registry,
        project,
        model,
        spec,
        library,
        progress,
        done,
        chain_models,
        &[],
        compute_cell_fields,
    )
}

/// True when `spec` uses a 2D/planar formulation that constructs its discretisation from evaluated CAD
/// geometry and conformal 2D overlays without requiring a 3D tetrahedral mesh.
pub(crate) fn is_mesh_free_planar_study(spec: &ProblemSpec) -> bool {
    let formulation = spec.study.params.get("formulation").and_then(Value::as_str);
    match (spec.physics.as_str(), spec.study.kind.as_str()) {
        ("dfs", "electrostatic") => formulation == Some("planar_bem"),
        ("dfs", "magnetostatic") => formulation == Some("planar_stream"),
        ("ems", "planar_ie") => true,
        _ => false,
    }
}

/// True when `targets` on the project's shared 3D geometry can be served by a zero-tet planar placeholder.
pub(crate) fn targets_all_mesh_free_planar(project: &Project, targets: &[String]) -> bool {
    !targets.is_empty()
        && project.geometry.dim == 3
        && project.mesh.sweep.is_none()
        && targets
            .iter()
            .filter(|id| !project.has_own_mesh(id))
            .all(|id| project.spec(id).is_some_and(is_mesh_free_planar_study))
        && targets.iter().any(|id| !project.has_own_mesh(id) || project.spec(id).is_some_and(is_mesh_free_planar_study))
}

/// Evaluates `project.geometry` to `Tier::Complex` and builds a zero-cell placeholder [`MeshedModel`].
pub(crate) fn build_planar_placeholder(project: &Project) -> Result<MeshedModel, Error> {
    let ev =
        femcore::meshing::geomdrive::evaluate_with_assets(&project.geometry, &project.plc_assets).map_err(|msg| {
            if msg == femcore::progress::CANCELLED {
                Error::Cancelled
            } else {
                Error::Invalid(format!("geometry: {msg}"))
            }
        })?;
    let labels = ev.label_map().map_err(|e| Error::Invalid(format!("geometry: {e}")))?;
    MeshedModel::from_planar_placeholder(Arc::new(ev), labels)
}

fn extract_planar_layer_props(
    spec: &ProblemSpec,
    ctx: &Ctx,
    p: &dyn nyx_physics::Physics,
    labels: &geom::labels::LabelMap,
) -> Result<BTreeMap<i32, LayerPropInput>, Error> {
    let props = p.properties();
    let mats = nyx_physics::decode::materials_by_label_checked(spec, ctx, &props)?.0;
    let mut layer_props = BTreeMap::new();
    for dom in &labels.domains {
        let d = dom.id;
        let mut eps_tensor = None;
        let eps_r = if let Some(t) = mats.aniso.get(&d).and_then(|a| a.permittivity.as_ref()) {
            let m = femcore::material::tensor_global(t, mats.aniso[&d].euler_deg);
            if femcore::planar::stack::tensor_is_anisotropic(m) {
                eps_tensor = Some(m);
                femcore::planar::stack::aniso_equiv_eps(m)
            } else {
                (m[0][0] + m[1][1] + m[2][2]) / 3.0
            }
        } else {
            mats.get(d, "eps_r").unwrap_or(1.0)
        };
        let mu_r = mats.get(d, "mu_r").unwrap_or(1.0);
        let tan_delta = if let Some(t_im) = mats.aniso.get(&d).and_then(|a| a.permittivity_im.as_ref()) {
            let m_im = femcore::material::tensor_global(t_im, mats.aniso[&d].euler_deg);
            let eps_im = (m_im[0][0] + m_im[1][1] + m_im[2][2]) / 3.0;
            if eps_r.abs() > 0.0 {
                eps_im / eps_r
            } else {
                0.0
            }
        } else if let Some(eim) = mats.get(d, "eps_r_im") {
            if eps_r.abs() > 0.0 {
                eim / eps_r
            } else {
                0.0
            }
        } else {
            mats.get(d, "tan_delta").or_else(|| mats.get(d, "loss_tangent")).unwrap_or(0.0)
        };
        let sigma = if let Some(t_sig) = mats.aniso.get(&d).and_then(|a| a.electrical_conductivity.as_ref()) {
            let m_sig = femcore::material::tensor_global(t_sig, mats.aniso[&d].euler_deg);
            (m_sig[0][0] + m_sig[1][1] + m_sig[2][2]) / 3.0
        } else {
            mats.get(d, "sigma").unwrap_or(0.0)
        };
        layer_props.insert(d, LayerPropInput { eps_r, mu_r, tan_delta, sigma, eps_tensor });
    }
    Ok(layer_props)
}

fn has_explicit_branch_coords(params: &Value) -> bool {
    let vec3 = |k: &str| -> Option<[f64; 3]> {
        let arr = params.get(k)?.as_array()?;
        if arr.len() != 3 {
            return None;
        }
        Some([arr[0].as_f64()?, arr[1].as_f64()?, arr[2].as_f64()?])
    };
    match (vec3("start"), vec3("end")) {
        (Some(s), Some(e)) => !(s == [0.0; 3] && e == [0.0; 3]),
        _ => false,
    }
}

fn classify_planar_bcs(
    spec: &ProblemSpec,
    ctx: &Ctx,
    ev: &geom::eval::Evaluated,
    labels: &geom::labels::LabelMap,
) -> Result<(BTreeSet<i32>, bool, bool, bool), Error> {
    let cx = ev.complex();
    let bb = ev.bounds();
    let z_min = bb.lo[2];
    let z_max = bb.hi[2];
    let z_tol = 1.0e-7 * bb.diagonal().max(1.0e-30);

    let mut label_to_faces: BTreeMap<i32, Vec<usize>> = BTreeMap::new();
    for b in &labels.boundaries {
        label_to_faces.entry(b.id).or_default().extend(b.entities.iter().map(|&e| e as usize));
    }

    let is_planar_ie = spec.physics == "ems" && spec.study.kind == "planar_ie";
    let mut sheet_labels = BTreeSet::new();
    let mut bottom_pec = is_planar_ie;
    let mut top_pec = is_planar_ie;
    let mut side_walls_pec = is_planar_ie;

    for bc in &spec.bcs {
        let resolved = ctx.resolver.boundaries(&bc.on)?;
        if is_planar_ie {
            let wants_sheet = match bc.kind.as_str() {
                "pec" | "surface_impedance" => true,
                "lumped_port" | "lumped_jj" | "lumped_element" | "lumped_branch" => {
                    !has_explicit_branch_coords(&bc.params)
                }
                _ => false,
            };
            if !wants_sheet {
                continue;
            }
            for lab in resolved {
                let Some(face_ids) = label_to_faces.get(&lab) else { continue };
                if face_ids.iter().any(|&fi| cx.faces.get(fi).is_some_and(|f| f.is_sheet())) {
                    sheet_labels.insert(lab);
                }
            }
            continue;
        }

        let always_sheet = matches!(bc.kind.as_str(), "terminal" | "current_terminal" | "london_sheet" | "flux_loop");
        let zero_pot = bc.kind == "ground"
            || (matches!(bc.kind.as_str(), "potential" | "voltage")
                && bc.params.get("value").and_then(Value::as_f64) == Some(0.0));

        for lab in resolved {
            if always_sheet {
                sheet_labels.insert(lab);
                continue;
            }
            let Some(face_ids) = label_to_faces.get(&lab) else { continue };
            let mut has_sheet_face = false;
            for &fi in face_ids {
                let Some(face) = cx.faces.get(fi) else { continue };
                if face.is_sheet() {
                    has_sheet_face = true;
                } else if zero_pot {
                    match face.geom {
                        FaceGeom::Cap { z, .. } if (z - z_min).abs() <= z_tol => bottom_pec = true,
                        FaceGeom::Cap { z, .. } if (z - z_max).abs() <= z_tol => top_pec = true,
                        FaceGeom::Lateral { .. } => side_walls_pec = true,
                        _ => {}
                    }
                }
            }
            if has_sheet_face {
                sheet_labels.insert(lab);
            }
        }
    }

    Ok((sheet_labels, bottom_pec, top_pec, side_walls_pec))
}

fn try_build_planar_model_for_ctx(
    model: &MeshedModel,
    p: &dyn nyx_physics::Physics,
    spec: &ProblemSpec,
    ctx: &Ctx,
    library: &Arc<femcore::material::Library>,
    project: Option<&Project>,
) -> Result<Option<PlanarModel>, Error> {
    let is_planar_ie = spec.physics == "ems" && spec.study.kind == "planar_ie";
    if is_planar_ie {
        if spec.order != 1 {
            return Ok(None);
        }
        if spec.bcs.iter().any(|bc| {
            matches!(
                bc.kind.as_str(),
                "radiation"
                    | "pml"
                    | "open"
                    | "infinite_element"
                    | "far_field"
                    | "waveport"
                    | "diffraction_port"
                    | "floquet_port"
                    | "periodic"
                    | "pmc"
                    | "sheet_2d"
                    | "symmetry"
                    | "plane_wave"
                    | "gaussian_beam"
                    | "astigmatic_gaussian_beam"
                    | "thin_lens_beam"
                    | "dipole"
            )
        }) {
            return Ok(None);
        }
    } else if spec.bcs.iter().any(|bc| matches!(bc.kind.as_str(), "far_field" | "infinite_element" | "open")) {
        return Ok(None);
    }
    if spec.study.params.get("adapt_passes").and_then(Value::as_u64).is_some_and(|n| n > 1) {
        return Ok(None);
    }
    if spec.study.params.get("flux_bounds").and_then(Value::as_str).is_some_and(|s| s != "none") {
        return Ok(None);
    }

    let ev = model.evaluated();
    let labels = model.labels();
    let layer_props = extract_planar_layer_props(spec, ctx, p, labels)?;
    let (sheet_labels, bottom_pec, top_pec, side_walls_pec) = classify_planar_bcs(spec, ctx, ev, labels)?;

    let default_settings = MeshSettings::default();
    let settings = project.map(|pr| pr.mesh_for(&spec.physics)).unwrap_or(&default_settings);
    let sizing_opt = settings.physics_sizing.then(|| p.sizing(spec, Some(library)));
    let req = crate::meshing::build_mesh_request(settings, sizing_opt.as_ref())?;
    let plan = req.plan();
    let expanded_waves = req.waves.as_ref().map(|wr| {
        let names: Vec<&str> = labels.domains.iter().map(|d| d.name.as_str()).collect();
        let ps = femcore::meshing::physics_size::PhysicsSizing {
            points_per_wavelength: wr.points_per_wavelength,
            pml_relax: wr.pml_relax,
            eigen_headroom: wr.eigen_headroom,
        };
        (wr.sizing.expand_wildcards(&names), ps)
    });
    let waves = expanded_waves.as_ref().map(|(sz, ps)| (sz, ps));
    let pm_opts = if is_planar_ie {
        PlanarModelOptions { generate_box_walls: false, target_wall_panels: 0 }
    } else {
        PlanarModelOptions::default()
    };

    let pm = PlanarModel::from_evaluated(
        ev.as_ref(),
        labels,
        &plan,
        waves,
        &layer_props,
        &sheet_labels,
        bottom_pec,
        top_pec,
        side_walls_pec,
        &pm_opts,
    )
    .map_err(|e| match e {
        PlanarBuildError::Unsupported(msg) => Error::Unsupported(msg),
        PlanarBuildError::Invalid(msg) => Error::Invalid(msg),
    })?;
    Ok(Some(pm))
}

#[cfg(test)]
mod planar_v3_tests {
    use super::*;
    use crate::Engine;
    use nyx_physics::LabelResolver;
    use serde_json::json;

    #[test]
    fn placeholder_and_planar_ctx_4_layer_pec_box_and_unsupported_audit() {
        let mut e = Engine::new();
        e.call("project_new", &json!({ "title": "Unit Planar Ctx", "dim": 3 })).unwrap();
        for (name, z0, z1) in
            [("b1", -120.0e-6, -60.0e-6), ("b2", -60.0e-6, 0.0), ("b3", 0.0, 60.0e-6), ("b4", 60.0e-6, 120.0e-6)]
        {
            e.call(
                "add_box",
                &json!({ "name": name, "min": [-150.0e-6, -150.0e-6, z0], "max": [150.0e-6, 150.0e-6, z1] }),
            )
            .unwrap();
        }
        e.call("add_rect", &json!({ "name": "pad_2d", "min": [-35.0e-6, -35.0e-6], "max": [35.0e-6, 35.0e-6] }))
            .unwrap();
        e.call("add_sheet", &json!({ "name": "pad", "input": "pad_2d", "z": 0.0 })).unwrap();
        e.call(
            "add_overlay",
            &json!({
                "regions": [
                    { "name": "VacBot", "input": "b1" },
                    { "name": "Si", "input": "b2" },
                    { "name": "SiO2", "input": "b3" },
                    { "name": "Sapphire", "input": "b4" }
                ]
            }),
        )
        .unwrap();
        e.call("set_mesh", &json!({ "h": 15.0e-6 })).unwrap();
        e.call(
            "add_physics",
            &json!({
                "physics": "dfs",
                "study": "electrostatic",
                "order": 1,
                "study_params": { "formulation": "planar_bem" }
            }),
        )
        .unwrap();
        e.call("set_material", &json!({ "physics": "dfs", "region": "VacBot", "material": { "eps_r": 1.0 } })).unwrap();
        e.call(
            "set_material",
            &json!({ "physics": "dfs", "region": "Si", "material": { "eps_r": 11.45, "tan_delta": 1.0e-4 } }),
        )
        .unwrap();
        e.call("set_material", &json!({ "physics": "dfs", "region": "SiO2", "material": { "eps_r": 3.9 } })).unwrap();
        e.call("set_material", &json!({ "physics": "dfs", "region": "Sapphire", "material": { "eps_r": 9.8 } }))
            .unwrap();
        e.call("add_condition", &json!({ "physics": "dfs", "on": "outer", "kind": "ground" })).unwrap();
        e.call(
            "add_condition",
            &json!({ "physics": "dfs", "on": "pad", "kind": "terminal", "params": { "name": "p" } }),
        )
        .unwrap();

        let proj = e.project().clone();
        assert!(targets_all_mesh_free_planar(&proj, &["dfs".to_string()]));
        let placeholder = build_planar_placeholder(&proj).expect("zero-cell planar placeholder");
        assert_eq!(placeholder.mesh().n_cells(), 0);
        assert_eq!(placeholder.mesh().dim(), 3);
        assert!(placeholder.domains("Si").is_ok());
        assert!(placeholder.boundaries("pad").is_ok());
        assert!(crate::estimate::estimate(&[], "dfs:electrostatic", 3, 0).is_none());
        assert!(
            crate::estimate::analytical_cold_start_estimate(&proj, &["dfs".to_string()], placeholder.mesh()).is_none()
        );

        let reg = crate::registry();
        let p = physics_for(&reg, "dfs").unwrap();
        let spec = proj.spec("dfs").unwrap();
        let lib = e.library().unwrap();
        let progress = Arc::new(Progress::new());
        let empty_models = BTreeMap::new();
        let ctx =
            build_solve_ctx_with_project(&reg, &placeholder, p, spec, &lib, &progress, &[], &empty_models, Some(&proj))
                .expect("build_solve_ctx_with_project should construct PlanarModel");
        let pm = ctx.planar_model.expect("Ctx::planar_model attached");
        assert!(pm.stack.bottom_pec && pm.stack.top_pec);
        assert_eq!(pm.stack.layers.len(), 4);
        assert!((pm.stack.layers[1].eps_r - 11.45).abs() < 1e-12);
        assert!((pm.stack.layers[1].tan_delta - 1.0e-4).abs() < 1e-12);
        assert!(!pm.wall_panels.is_empty());

        // `flux_bounds != "none"` skips PlanarModel so Dfs handles rejection cleanly
        let mut fb_spec = spec.clone();
        fb_spec.study.params = json!({ "formulation": "planar_bem", "flux_bounds": "report" });
        let fb_ctx = build_solve_ctx_with_project(
            &reg,
            &placeholder,
            p,
            &fb_spec,
            &lib,
            &progress,
            &[],
            &empty_models,
            Some(&proj),
        )
        .expect("flux_bounds bypasses PlanarModel cleanly");
        assert!(fb_ctx.planar_model.is_none());

        // `thickness > 0` rejects with `Error::Unsupported`
        let mut e_thick = Engine::new();
        e_thick.call("project_new", &json!({ "title": "Thick Audit", "dim": 3 })).unwrap();
        e_thick
            .call("add_rect", &json!({ "name": "pad_2d", "min": [-20.0e-6, -20.0e-6], "max": [20.0e-6, 20.0e-6] }))
            .unwrap();
        e_thick
            .call("add_sheet", &json!({ "name": "pad", "input": "pad_2d", "z": 0.0, "thickness": 200.0e-9 }))
            .unwrap();
        e_thick
            .call(
                "add_chip_stack",
                &json!({ "lateral_pad": 40.0e-6, "t_sub": 50.0e-6, "h_vac_top": 50.0e-6, "h_vac_bot": 0.0 }),
            )
            .unwrap();
        e_thick
            .call(
                "add_physics",
                &json!({
                    "physics": "dfs",
                    "study": "electrostatic",
                    "order": 1,
                    "study_params": { "formulation": "planar_bem" }
                }),
            )
            .unwrap();
        e_thick
            .call("set_material", &json!({ "physics": "dfs", "region": "Si", "material": { "eps_r": 11.45 } }))
            .unwrap();
        e_thick
            .call("set_material", &json!({ "physics": "dfs", "region": "VacTop", "material": { "eps_r": 1.0 } }))
            .unwrap();
        e_thick.call("add_condition", &json!({ "physics": "dfs", "on": "outer", "kind": "ground" })).unwrap();
        e_thick
            .call(
                "add_condition",
                &json!({ "physics": "dfs", "on": "pad", "kind": "terminal", "params": { "name": "p" } }),
            )
            .unwrap();
        let tp = e_thick.project().clone();
        let th_placeholder = build_planar_placeholder(&tp).unwrap();
        let err = build_solve_ctx_with_project(
            &reg,
            &th_placeholder,
            p,
            tp.spec("dfs").unwrap(),
            &e_thick.library().unwrap(),
            &progress,
            &[],
            &empty_models,
            Some(&tp),
        )
        .err()
        .expect("thickness > 0 must reject with Error::Unsupported");
        assert_eq!(err.code(), "unsupported", "expected Error::Unsupported, got {err:?}");

        // `planar_stream` on 3D superconducting strip attaches `Ctx::planar_model` cleanly
        let mut e_ps = Engine::new();
        e_ps.call("project_new", &json!({ "title": "Unit Planar Stream", "dim": 3 })).unwrap();
        e_ps.call(
            "add_box",
            &json!({ "name": "sub_box", "min": [-120.0e-6, -80.0e-6, -80.0e-6], "max": [120.0e-6, 80.0e-6, 0.0] }),
        )
        .unwrap();
        e_ps.call(
            "add_box",
            &json!({ "name": "vac_box", "min": [-120.0e-6, -80.0e-6, 0.0], "max": [120.0e-6, 80.0e-6, 80.0e-6] }),
        )
        .unwrap();
        e_ps.call("add_rect", &json!({ "name": "strip_poly", "min": [-60.0e-6, -15.0e-6], "max": [60.0e-6, 15.0e-6] }))
            .unwrap();
        e_ps.call("add_sheet", &json!({ "name": "strip", "input": "strip_poly", "z": 0.0 })).unwrap();
        e_ps.call(
            "add_overlay",
            &json!({ "regions": [{ "name": "sub", "input": "sub_box" }, { "name": "vac", "input": "vac_box" }] }),
        )
        .unwrap();
        e_ps.call("set_mesh", &json!({ "h": 15.0e-6 })).unwrap();
        e_ps.call(
            "add_physics",
            &json!({
                "physics": "dfs",
                "study": "magnetostatic",
                "order": 1,
                "study_params": { "formulation": "planar_stream" }
            }),
        )
        .unwrap();
        e_ps.call("set_material", &json!({ "physics": "dfs", "region": "sub", "material": { "mu_r": 1.0 } })).unwrap();
        e_ps.call("set_material", &json!({ "physics": "dfs", "region": "vac", "material": { "mu_r": 1.0 } })).unwrap();
        e_ps.call(
            "add_condition",
            &json!({ "physics": "dfs", "on": "strip", "kind": "london_sheet", "params": { "L_k_sq": 2.0e-12 } }),
        )
        .unwrap();
        e_ps.call(
            "add_condition",
            &json!({
                "physics": "dfs",
                "on": "strip",
                "kind": "current_terminal",
                "params": { "name": "strip_port", "current": 1.0, "direction": [1.0, 0.0, 0.0] }
            }),
        )
        .unwrap();
        let ps_proj = e_ps.project().clone();
        assert!(targets_all_mesh_free_planar(&ps_proj, &["dfs".to_string()]));
        let ps_ph = build_planar_placeholder(&ps_proj).unwrap();
        let ps_ctx = build_solve_ctx_with_project(
            &reg,
            &ps_ph,
            p,
            ps_proj.spec("dfs").unwrap(),
            &e_ps.library().unwrap(),
            &progress,
            &[],
            &empty_models,
            Some(&ps_proj),
        )
        .expect("planar_stream Ctx::planar_model");
        let ps_pm = ps_ctx.planar_model.expect("planar_stream PlanarModel attached");
        assert!(!ps_pm.panels.is_empty() && !ps_pm.edges.is_empty());
    }

    #[test]
    fn planar_ie_ctx_enclosure_zero_wall_panels_gap_exclusion_and_bypass_audit() {
        let mut e = Engine::new();
        e.call("project_new", &json!({ "title": "Unit PlanarIe Ctx", "dim": 3 })).unwrap();
        e.call(
            "add_box",
            &json!({ "name": "si_box", "min": [-200.0e-6, -600.0e-6, -200.0e-6], "max": [200.0e-6, 600.0e-6, 0.0] }),
        )
        .unwrap();
        e.call(
            "add_box",
            &json!({ "name": "air_box", "min": [-200.0e-6, -600.0e-6, 0.0], "max": [200.0e-6, 600.0e-6, 200.0e-6] }),
        )
        .unwrap();
        e.call("add_rect", &json!({ "name": "pad1_2d", "min": [-40.0e-6, -450.0e-6], "max": [40.0e-6, -30.0e-6] }))
            .unwrap();
        e.call("add_sheet", &json!({ "name": "pad1", "input": "pad1_2d", "z": 0.0 })).unwrap();
        e.call("add_rect", &json!({ "name": "pad2_2d", "min": [-40.0e-6, 30.0e-6], "max": [40.0e-6, 450.0e-6] }))
            .unwrap();
        e.call("add_sheet", &json!({ "name": "pad2", "input": "pad2_2d", "z": 0.0 })).unwrap();
        e.call("add_rect", &json!({ "name": "gap_2d", "min": [-40.0e-6, -30.0e-6], "max": [40.0e-6, 30.0e-6] }))
            .unwrap();
        e.call("add_sheet", &json!({ "name": "gap_sheet", "input": "gap_2d", "z": 0.0 })).unwrap();
        e.call(
            "add_overlay",
            &json!({ "regions": [{ "name": "si", "input": "si_box" }, { "name": "air", "input": "air_box" }] }),
        )
        .unwrap();
        e.call("set_mesh", &json!({ "h": 40.0e-6 })).unwrap();
        e.call(
            "add_physics",
            &json!({
                "physics": "ems",
                "study": "planar_ie",
                "order": 1,
                "study_params": { "f_min": 3.0e9, "f_max": 9.0e9, "n_points": 5 }
            }),
        )
        .unwrap();
        e.call(
            "set_material",
            &json!({ "physics": "ems", "region": "si", "material": { "eps_r": 11.45, "loss_tangent": 2.0e-4 } }),
        )
        .unwrap();
        e.call("set_material", &json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } })).unwrap();
        e.call("add_condition", &json!({ "physics": "ems", "on": "pad1", "kind": "pec", "params": {} })).unwrap();
        e.call("add_condition", &json!({ "physics": "ems", "on": "pad2", "kind": "pec", "params": {} })).unwrap();
        e.call(
            "add_condition",
            &json!({
                "physics": "ems",
                "on": "gap_sheet",
                "kind": "lumped_branch",
                "params": {
                    "name": "p1",
                    "model": "thevenin_port",
                    "Z_0": 50.0,
                    "start": [0.0, -40.0e-6, 0.0],
                    "end": [0.0, 40.0e-6, 0.0],
                    "width_m": 80.0e-6
                }
            }),
        )
        .unwrap();

        let proj = e.project().clone();
        assert!(targets_all_mesh_free_planar(&proj, &["ems".to_string()]));
        let placeholder = build_planar_placeholder(&proj).expect("zero-cell planar_ie placeholder");
        assert_eq!(placeholder.mesh().n_cells(), 0);
        assert_eq!(placeholder.mesh().dim(), 3);

        let reg = crate::registry();
        let p = physics_for(&reg, "ems").unwrap();
        let spec = proj.spec("ems").unwrap();
        let lib = e.library().unwrap();
        let progress = Arc::new(Progress::new());
        let empty_models = BTreeMap::new();
        let ctx =
            build_solve_ctx_with_project(&reg, &placeholder, p, spec, &lib, &progress, &[], &empty_models, Some(&proj))
                .expect("build_solve_ctx_with_project constructs PlanarModel for ems::planar_ie");
        let pm = ctx.planar_model.expect("Ctx::planar_model attached");
        assert!(pm.stack.bottom_pec && pm.stack.top_pec, "ems::planar_ie sets bottom/top enclosure PEC");
        assert!(pm.stack.box_bounds.is_some(), "ems::planar_ie populates box_bounds");
        assert!(pm.wall_panels.is_empty(), "ems::planar_ie skips 3D box wall panels cleanly");
        assert!((pm.stack.layers[0].eps_r - 11.45).abs() < 1e-12);
        assert!((pm.stack.layers[0].tan_delta - 2.0e-4).abs() < 1e-12);
        // Critical: `gap_sheet` has explicit start/end on lumped_branch, so it MUST NOT be in `sheet_labels`!
        let sheet_names: BTreeSet<&str> = pm.sheet_names.values().map(String::as_str).collect();
        assert!(sheet_names.contains("pad1") && sheet_names.contains("pad2"));
        assert!(!sheet_names.contains("gap_sheet"), "gap_sheet must not be shorted into PEC sheet_labels");
        assert_eq!(pm.component_tris.len(), 2, "pad1 and pad2 must remain two disjoint islands across gap_sheet");

        // `order != 1`, `adapt_passes > 1`, and unsupported BCs skip PlanarModel (`Ok(None)`) cleanly.
        let mut bad_order = spec.clone();
        bad_order.order = 2;
        assert!(build_solve_ctx_with_project(
            &reg,
            &placeholder,
            p,
            &bad_order,
            &lib,
            &progress,
            &[],
            &empty_models,
            Some(&proj)
        )
        .unwrap()
        .planar_model
        .is_none());

        let mut bad_adapt = spec.clone();
        bad_adapt.study.params["adapt_passes"] = json!(2);
        assert!(build_solve_ctx_with_project(
            &reg,
            &placeholder,
            p,
            &bad_adapt,
            &lib,
            &progress,
            &[],
            &empty_models,
            Some(&proj)
        )
        .unwrap()
        .planar_model
        .is_none());

        for kind in ["radiation", "pml", "open", "waveport", "diffraction_port", "periodic", "pmc", "sheet_2d"] {
            let mut bad_bc = spec.clone();
            bad_bc.bcs.push(nyx_physics::BcSpec {
                on: if kind == "pml" { "air".into() } else { "pad1".into() },
                kind: kind.into(),
                params: json!({}),
            });
            assert!(
                build_solve_ctx_with_project(
                    &reg,
                    &placeholder,
                    p,
                    &bad_bc,
                    &lib,
                    &progress,
                    &[],
                    &empty_models,
                    Some(&proj),
                )
                .unwrap()
                .planar_model
                .is_none(),
                "expected None PlanarModel for unsupported bc '{kind}'"
            );
        }
    }
}
