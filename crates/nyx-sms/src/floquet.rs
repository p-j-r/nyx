// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Eigenfrequencies of a solid with Floquet-periodic boundaries (phononic crystals, periodic
//! waveguide cells): the stiffness and mass matrices are reduced by the periodic constraints and the
//! complex Hermitian eigenproblem is solved with the complex shift-and-invert Arnoldi solver.

use crate::problem::*;
use crate::solid::Setup;
use femcore::fem_mixed::{LagrangeSpace, MixedLagrangeDofMap};
use femcore::linalg::csr::RCsr as Csr;
use femcore::linalg::csr::{c, CCsr, C};
use femcore::linalg::driver::{eigs_complex, eigs_complex_hermitian, eigs_sym, eigs_sym_indefinite, EigOpts};
use femcore::mesh::mixed::{FacetType, MixedDiscretisation, QUAD_EDGES, TRI_EDGES};
use femcore::periodic::{congruence, match_vertices, nodal_relations, phase_factor, Reduction};
use femcore::props::Periodic;
use nyx_physics::{
    cell_fields_of, CellField, DiagnosticSeverity, DiagnosticWarning, Discretisation, Field, Mesh, Scalar, Solution,
    SolveResult, SolverDiagnostics,
};
use std::collections::{BTreeSet, HashMap};
use std::time::Instant;

fn to_complex(a: &Csr) -> CCsr {
    a.to_complex()
}

fn can_use_real_floquet(spec: &Problem, cell_labels: &[i32]) -> Result<bool, String> {
    if spec.periodic.is_empty() || !spec.periodic.iter().all(|p| p.phase.sin().abs() < 1e-12) {
        return Ok(false);
    }
    let has_pml = spec.materials.has_pml();
    let has_lrb = spec.bcs.iter().any(|b| matches!(b.kind, BcKind::LowReflecting));
    let eta_s = crate::solid::problem_cell_loss_factors(spec, cell_labels);
    let has_loss = crate::solid::has_any_loss(&eta_s);
    let eta6 = crate::solid::problem_cell_viscosity(spec, cell_labels)?;
    let has_viscosity = crate::solid::has_any_viscosity(&eta6);
    let is_non_symmetric = spec.materials.is_non_symmetric();
    Ok(!has_pml && !has_lrb && !has_viscosity && !has_loss && !is_non_symmetric)
}

fn is_unconstrained_zero_phase(spec: &Problem, fixed: &[usize]) -> bool {
    !spec.periodic.is_empty()
        && fixed.is_empty()
        && spec.periodic.iter().all(|p| (phase_factor(p.phase) - c(1.0, 0.0)).norm() < 1e-12)
}

fn attach_floquet_warnings(
    result: &mut SolveResult,
    unconstrained_zero_phase: bool,
    requested_modes: usize,
    kc: &CCsr,
    mc: &CCsr,
) {
    let f_char = (crate::diag::estimate_omega2_scale(kc, mc).sqrt() / (2.0 * std::f64::consts::PI)).max(1.0);
    if unconstrained_zero_phase {
        let n_rigid = result.solutions.iter().filter(|s| s.value.is_some_and(|f| f.abs() <= 1e-5 * f_char)).count();
        if n_rigid > 0 {
            let msg = format!(
                "Floquet periodic solve at phase = 0 with no fixed boundaries includes {n_rigid} rigid-body zero-frequency mode(s); increase n_modes or set f_search > 0 to capture additional elastic modes"
            );
            let diag = result.diagnostics.get_or_insert_with(SolverDiagnostics::default);
            if !diag.warnings.iter().any(|w| w.code == "floquet_rigid_body_modes") {
                diag.warnings.push(DiagnosticWarning {
                    code: "floquet_rigid_body_modes".into(),
                    severity: DiagnosticSeverity::Warning,
                    message: msg.clone(),
                });
                result.log.push(msg);
            }
        }
    }
    if result.solutions.len() < requested_modes {
        let msg =
            format!("Floquet eigensolver returned {} of {} requested mode(s)", result.solutions.len(), requested_modes);
        let diag = result.diagnostics.get_or_insert_with(SolverDiagnostics::default);
        if !diag.warnings.iter().any(|w| w.code == "incomplete_eigenmodes") {
            diag.warnings.push(DiagnosticWarning {
                code: "incomplete_eigenmodes".into(),
                severity: DiagnosticSeverity::Warning,
                message: msg.clone(),
            });
            result.log.push(msg);
        }
    }
}

/// Matches source and destination boundary vertices for a periodic pair on a
/// [`MixedDiscretisation`], returning `(src_facets, vertex_map)` where `vertex_map` maps each
/// source vertex ID to its translated destination vertex ID.
pub(crate) fn match_mixed_periodic_vertices(
    mixed: &MixedDiscretisation,
    p: &Periodic,
) -> Result<(Vec<usize>, HashMap<u32, u32>), String> {
    let d = mixed.dim;
    let group_vertices = |labels: &[i32]| -> (Vec<usize>, Vec<u32>) {
        let mut facets = Vec::new();
        let mut verts = BTreeSet::new();
        for f in 0..mixed.n_facets() {
            if labels.contains(&mixed.facet_labels[f]) {
                facets.push(f);
                for &v in mixed.facet(f) {
                    verts.insert(v);
                }
            }
        }
        (facets, verts.into_iter().collect())
    };

    let (src_facets, sv) = group_vertices(&p.source);
    let (dst_facets, dv) = group_vertices(&p.dest);
    if sv.is_empty() || dv.is_empty() {
        return Err("a periodic condition needs boundary numbers on both sides that exist in the mesh".into());
    }
    if sv.len() != dv.len() {
        return Err(format!(
            "the periodic boundaries have different numbers of vertices ({} and {}): their meshes must match",
            sv.len(),
            dv.len()
        ));
    }

    let centroid = |vs: &[u32]| -> Vec<f64> {
        let mut c0 = vec![0.0; d];
        for &v in vs {
            let pt = mixed.point(v as usize);
            for k in 0..d {
                c0[k] += pt[k] / vs.len() as f64;
            }
        }
        c0
    };
    let (cs, cd) = (centroid(&sv), centroid(&dv));
    let shift: Vec<f64> = (0..d).map(|k| cd[k] - cs[k]).collect();

    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for i in 0..mixed.n_points() {
        let pt = mixed.point(i);
        for k in 0..d {
            lo[k] = lo[k].min(pt[k]);
            hi[k] = hi[k].max(pt[k]);
        }
    }
    let extent = (0..d).map(|k| hi[k] - lo[k]).fold(0.0, f64::max).max(1e-300);
    let mut min_boundary_edge_len = f64::INFINITY;
    for &fc in src_facets.iter().chain(dst_facets.iter()) {
        let fv = mixed.facet(fc);
        let local_edges: &[(usize, usize)] = match mixed.facet_type(fc) {
            FacetType::Edge2 => &[(0, 1)],
            FacetType::Tri3 => &TRI_EDGES,
            FacetType::Quad4 => &QUAD_EDGES,
        };
        for &(i, j) in local_edges {
            let pa = mixed.point(fv[i] as usize);
            let pb = mixed.point(fv[j] as usize);
            let len = (0..d).map(|k| (pa[k] - pb[k]).powi(2)).sum::<f64>().sqrt();
            if len.is_finite() && len > 0.0 {
                min_boundary_edge_len = min_boundary_edge_len.min(len);
            }
        }
    }
    let default_tol = 1e-6 * extent;
    let tol = if min_boundary_edge_len.is_finite() && min_boundary_edge_len > 0.0 {
        default_tol.min(0.25 * min_boundary_edge_len).max(1e-12 * extent)
    } else {
        default_tol
    };
    let cell = (4.0 * tol).max(1e-300);
    let key = |pt: &[f64]| -> Vec<i64> { pt.iter().map(|x| (x / cell).floor() as i64).collect() };
    let mut grid: HashMap<Vec<i64>, Vec<u32>> = HashMap::new();
    for &v in &dv {
        grid.entry(key(mixed.point(v as usize))).or_default().push(v);
    }

    let mut offsets: Vec<Vec<i64>> = vec![vec![]];
    for _ in 0..d {
        offsets = offsets
            .into_iter()
            .flat_map(|o| {
                (-1..=1).map(move |dk| {
                    let mut n = o.clone();
                    n.push(dk);
                    n
                })
            })
            .collect();
    }

    let mut map: HashMap<u32, u32> = HashMap::new();
    let mut claimed_dst: BTreeSet<u32> = BTreeSet::new();
    for &s in &sv {
        let ps = mixed.point(s as usize);
        let target: Vec<f64> = (0..d).map(|k| ps[k] + shift[k]).collect();
        let kt = key(&target);
        let mut best: Option<(u32, f64)> = None;
        for off in &offsets {
            let kk: Vec<i64> = kt.iter().zip(off).map(|(a, b)| a + b).collect();
            if let Some(list) = grid.get(&kk) {
                for &t in list {
                    let pt = mixed.point(t as usize);
                    if (0..d).all(|k| (pt[k] - target[k]).abs() <= tol) {
                        let d2: f64 = (0..d).map(|k| (pt[k] - target[k]).powi(2)).sum();
                        if best.is_none_or(|(_, bd)| d2 < bd) {
                            best = Some((t, d2));
                        }
                    }
                }
            }
        }
        match best {
            Some((t, _)) if claimed_dst.insert(t) => {
                map.insert(s, t);
            }
            _ => {
                return Err(format!(
                    "no vertex on the destination boundary matches source vertex {s} shifted by the translation: the meshes of the periodic boundaries must be identical"
                ))
            }
        }
    }

    Ok((src_facets, map))
}

/// Builds Floquet-periodic DOF relations `(dest_dof, src_dof, exp(-i phase))` directly on a
/// [`MixedDiscretisation`] (`Edge2`, `Tri3`, and `Quad4` periodic boundary facets).
pub(crate) fn mixed_nodal_relations(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    ncomp: usize,
    p: &Periodic,
) -> Result<Vec<(usize, usize, C)>, String> {
    let (src_facets, map) = match_mixed_periodic_vertices(mixed, p)?;

    let f = phase_factor(p.phase);
    let n1 = dof_map.n_dofs;
    let nv = dof_map.n_vertices;
    let mut out = Vec::new();
    for (&s, &t) in &map {
        for k in 0..ncomp {
            out.push((t as usize + k * n1, s as usize + k * n1, f));
        }
    }
    if dof_map.space != LagrangeSpace::Order1 {
        let mut done = BTreeSet::new();
        for &fc in &src_facets {
            let fv = mixed.facet(fc);
            let local_edges: &[(usize, usize)] = match mixed.facet_type(fc) {
                FacetType::Edge2 => &[(0, 1)],
                FacetType::Tri3 => &TRI_EDGES,
                FacetType::Quad4 => &QUAD_EDGES,
            };
            for &(i, j) in local_edges {
                let (a, b) = (fv[i], fv[j]);
                let ekey = (a.min(b), a.max(b));
                if !done.insert(ekey) {
                    continue;
                }
                let es = mixed.edge_index(a, b).ok_or("source boundary facet edge missing from MixedDiscretisation")?;
                let et = mixed.edge_index(map[&a], map[&b]).ok_or_else(|| {
                    format!(
                        "periodic face triangles differ between source and destination boundary: vertices matched, edge ({}, {}) has no mapped counterpart; surface triangulations are not congruent",
                        ekey.0, ekey.1
                    )
                })?;
                for k in 0..ncomp {
                    out.push((nv + et + k * n1, nv + es + k * n1, f));
                }
            }
        }
    }
    Ok(out)
}

#[allow(clippy::too_many_arguments)]
fn solve_floquet_damped_reduced<F>(
    kc: &CCsr,
    mc: &CCsr,
    pm: &CCsr,
    red: &Reduction,
    cfull: Option<&Csr>,
    n_periodic: usize,
    order: usize,
    d: usize,
    n: usize,
    nred: usize,
    n_modes: usize,
    f_search: f64,
    unconstrained_zero_phase: bool,
    prestress_vm: Option<f64>,
    m1_l2: Option<&Csr>,
    prestress_mats: Option<(&Csr, &Csr)>,
    t0: Instant,
    fields_fn: F,
) -> Result<SolveResult, String>
where
    F: Fn(&[C]) -> (Vec<Field>, Vec<CellField>),
{
    let prefix = format!(
        "{n_periodic} Floquet-periodic pair(s): {n} dofs, {nred} after constraints; damped complex eigenproblem"
    );
    let mut out = if let Some(c_mat) = cfull {
        let cc = congruence(pm, &to_complex(c_mat));
        let q = crate::solid::solve_qep_normalized(kc, &cc, mc, f_search, n_modes, 1e-10)?;
        let freqs: Vec<C> = q.omegas.iter().map(|w| *w / (2.0 * std::f64::consts::PI)).collect();
        let vecs: Vec<Vec<C>> = q.vectors.iter().map(|v| red.expand(v)).collect();
        let converged = crate::solid::effective_converged(q.converged, &q.residuals, n_modes);
        crate::solid::build_damped_eigen_result(
            order,
            d,
            n,
            &[],
            &freqs,
            &vecs,
            &q.residuals,
            "shift_invert_qep",
            converged,
            q.dim,
            q.restarts,
            Some(&prefix),
            prestress_vm,
            m1_l2,
            prestress_mats,
            t0,
            fields_fn,
        )
    } else {
        let sigma = if f_search > 0.0 {
            (2.0 * std::f64::consts::PI * f_search).powi(2)
        } else {
            crate::diag::zero_search_shift(kc, mc)
        };
        let use_dense = crate::diag::use_small_dense_gep(nred, n_modes);
        let pairs = if use_dense {
            crate::diag::dense_gep_complex(kc, mc, c(sigma, 0.0), n_modes, f_search <= 0.0)?
        } else {
            eigs_complex(kc, mc, c(sigma, 0.0), n_modes, 1e-9, 500)?
        };
        let rg_res = crate::diag::rigal_gaches_complex_residuals(kc, mc, &pairs.values, &pairs.vectors);
        let mut items = Vec::new();
        for (i, &l) in pairs.values.iter().enumerate() {
            let r = rg_res.get(i).copied().unwrap_or(0.0);
            if r >= 1e-6 {
                continue;
            }
            let mut f = l.sqrt() / (2.0 * std::f64::consts::PI);
            if f.re < 0.0 {
                f = -f;
            }
            items.push((f, red.expand(&pairs.vectors[i]), r));
        }
        crate::solid::sort_and_truncate_by_shift(&mut items, n_modes, f_search, |x| x.0.re);
        if items.is_empty() {
            return Err("no eigenfrequencies converged near the shift".into());
        }
        let mut freqs = Vec::with_capacity(items.len());
        let mut vecs = Vec::with_capacity(items.len());
        let mut res = Vec::with_capacity(items.len());
        for (f, u, r) in items {
            freqs.push(f);
            vecs.push(u);
            res.push(r);
        }
        let converged = crate::solid::effective_converged(pairs.converged, &res, n_modes);
        crate::solid::build_damped_eigen_result(
            order,
            d,
            n,
            &[],
            &freqs,
            &vecs,
            &res,
            if use_dense { "dense_gevd_complex" } else { "shift_invert_complex" },
            converged,
            pairs.dim,
            pairs.restarts,
            Some(&prefix),
            prestress_vm,
            m1_l2,
            prestress_mats,
            t0,
            fields_fn,
        )
    };
    attach_floquet_warnings(&mut out, unconstrained_zero_phase, n_modes, kc, mc);
    Ok(out)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_floquet_with_loss(
    mesh: &Discretisation,
    spec: &Problem,
    st: &Setup,
    k: &Csr,
    m: &Csr,
    rho_cells: &[f64],
    lrb_labels: &[i32],
    n_modes: usize,
    f_search: f64,
    prestress_vm: Option<f64>,
    m1_l2: Option<&Csr>,
    prestress_mats: Option<(&Csr, &Csr)>,
    t0: Instant,
) -> Result<SolveResult, String> {
    let eta_s = crate::solid::problem_cell_loss_factors(spec, &mesh.cell_labels);
    let eta6_raw = crate::solid::problem_cell_viscosity(spec, &mesh.cell_labels)?;
    let has_visc = crate::solid::has_any_viscosity(&eta6_raw);
    let has_sloss = crate::solid::has_any_loss(&eta_s);
    if !has_visc && !has_sloss && lrb_labels.is_empty() {
        let asm = assemble_floquet(mesh, spec, st, k, m, n_modes, f_search)?;
        let solved = solve_floquet_modes(&asm)?;
        let mut r = floquet_fields_ex(mesh, &asm, &solved, m1_l2, prestress_mats)?;
        r.seconds = t0.elapsed().as_secs_f64();
        if let Some(vm) = prestress_vm {
            r.scalars.push(("max prestress von Mises (Pa)".into(), Scalar::Num(vm)));
        }
        return Ok(r);
    }
    if !lrb_labels.is_empty() && f_search <= 0.0 {
        return Err(
            "low-reflecting boundaries need a search frequency (the problem is quadratic in the frequency)".into()
        );
    }
    check_simplex_straight(mesh)?;
    let (d, n1) = (st.d, st.n1);
    let n = d * n1;
    let order = spec.order;
    let mut relations = vec![];
    for p in &spec.periodic {
        let mt = match_vertices(mesh, p)?;
        relations.extend(nodal_relations(mesh, order, d, &mt, p.phase)?);
    }
    let red = Reduction::build(n, &relations, &st.fixed);
    let pm = red.prolong();
    let nred = red.n_reduced();
    crate::diag::check_mode_count_for_dofs(n_modes, nred, "free dofs")?;
    let unconstrained_zero_phase = is_unconstrained_zero_phase(spec, &st.fixed);
    let k_complex =
        crate::solid::structural_loss_k_complex_simplex(mesh, &st.c6, &eta_s, order, spec.plane, spec.thickness, k);
    let kc = congruence(&pm, &k_complex);
    let mc = congruence(&pm, &to_complex(m));
    let mut cfull = if lrb_labels.is_empty() {
        None
    } else {
        Some(crate::lrb::damping_matrix(mesh, &st.c6, rho_cells, lrb_labels, order, d))
    };
    if has_visc {
        let eta6: Vec<_> = eta6_raw.iter().map(|e| femcore::section::plane_stiffness(e, d)).collect();
        let c_visc = crate::solid::assemble_solid(mesh, &eta6, order, spec.plane, spec.thickness);
        cfull = Some(match cfull {
            Some(c) if c.nnz() > 0 => c.add_scaled(&c_visc, 1.0),
            _ => c_visc,
        });
    }
    solve_floquet_damped_reduced(
        &kc,
        &mc,
        &pm,
        &red,
        cfull.as_ref(),
        spec.periodic.len(),
        order,
        d,
        n,
        nred,
        n_modes,
        f_search,
        unconstrained_zero_phase,
        prestress_vm,
        m1_l2,
        prestress_mats,
        t0,
        |u| {
            let (flds, cells) = crate::solid::complex_mode_fields(mesh, order, u);
            (flds, cell_fields_of(&cells))
        },
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_floquet_mixed_with_loss(
    raw_mesh: &Mesh,
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
    st: &Setup,
    k: &Csr,
    m: &Csr,
    rho_cells: &[f64],
    lrb_labels: &[i32],
    n_modes: usize,
    f_search: f64,
    prestress_vm: Option<f64>,
    m1_l2: Option<&Csr>,
    prestress_mats: Option<(&Csr, &Csr)>,
    t0: Instant,
) -> Result<SolveResult, String> {
    let eta_s = crate::solid::problem_cell_loss_factors(spec, &mixed.cell_labels);
    let eta6_raw = crate::solid::problem_cell_viscosity(spec, &mixed.cell_labels)?;
    let has_visc = crate::solid::has_any_viscosity(&eta6_raw);
    let has_sloss = crate::solid::has_any_loss(&eta_s);
    if !has_visc && !has_sloss && lrb_labels.is_empty() {
        let mut r = solve_floquet_mixed_ex(
            raw_mesh,
            mixed,
            dof_map,
            spec,
            &st.fixed,
            k,
            m,
            n_modes,
            f_search,
            m1_l2,
            prestress_mats,
            t0,
        )?;
        if let Some(vm) = prestress_vm {
            r.scalars.push(("max prestress von Mises (Pa)".into(), Scalar::Num(vm)));
        }
        return Ok(r);
    }
    if !lrb_labels.is_empty() && f_search <= 0.0 {
        return Err(
            "low-reflecting boundaries need a search frequency (the problem is quadratic in the frequency)".into()
        );
    }
    let d = mixed.dim;
    let n1 = dof_map.n_dofs;
    let n = d * n1;
    let mut relations = Vec::new();
    for p in &spec.periodic {
        relations.extend(mixed_nodal_relations(mixed, dof_map, d, p)?);
    }
    let red = Reduction::build(n, &relations, &st.fixed);
    let pm = red.prolong();
    let nred = red.n_reduced();
    crate::diag::check_mode_count_for_dofs(n_modes, nred, "free dofs")?;
    let unconstrained_zero_phase = is_unconstrained_zero_phase(spec, &st.fixed);
    let k_complex = crate::solid::structural_loss_k_complex_mixed(
        mixed,
        dof_map,
        &st.c6,
        &eta_s,
        spec.plane,
        spec.thickness,
        &spec.inactive,
        k,
    );
    let kc = congruence(&pm, &k_complex);
    let mc = congruence(&pm, &to_complex(m));
    let mut cfull = if lrb_labels.is_empty() {
        None
    } else {
        Some(crate::lrb::damping_matrix_mixed(mixed, dof_map, &st.c6, rho_cells, lrb_labels, d, spec.thickness))
    };
    if has_visc {
        let eta6: Vec<_> = eta6_raw.iter().map(|e| femcore::section::plane_stiffness(e, d)).collect();
        let c_visc = crate::solid::assemble_solid_mixed_inactive(
            mixed,
            dof_map,
            &eta6,
            spec.plane,
            spec.thickness,
            &spec.inactive,
        );
        cfull = Some(match cfull {
            Some(c) if c.nnz() > 0 => c.add_scaled(&c_visc, 1.0),
            _ => c_visc,
        });
    }
    solve_floquet_damped_reduced(
        &kc,
        &mc,
        &pm,
        &red,
        cfull.as_ref(),
        spec.periodic.len(),
        spec.order,
        d,
        n,
        nred,
        n_modes,
        f_search,
        unconstrained_zero_phase,
        prestress_vm,
        m1_l2,
        prestress_mats,
        t0,
        |u| crate::solid::complex_mode_fields_mixed(mixed, dof_map, spec.order, u),
    )
}

#[allow(clippy::too_many_arguments)]
#[allow(dead_code)]
pub(crate) fn solve_floquet_mixed(
    raw_mesh: &Mesh,
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
    fixed: &[usize],
    k: &Csr,
    m: &Csr,
    n_modes: usize,
    f_search: f64,
    t0: Instant,
) -> Result<SolveResult, String> {
    let m1_l2 = crate::solid::assemble_unit_l2_mass_mixed(mixed, dof_map, &spec.inactive, None);
    solve_floquet_mixed_ex(raw_mesh, mixed, dof_map, spec, fixed, k, m, n_modes, f_search, Some(&m1_l2), None, t0)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_floquet_mixed_ex(
    _raw_mesh: &Mesh,
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
    fixed: &[usize],
    k: &Csr,
    m: &Csr,
    n_modes: usize,
    f_search: f64,
    m1_l2: Option<&Csr>,
    prestress_mats: Option<(&Csr, &Csr)>,
    t0: Instant,
) -> Result<SolveResult, String> {
    let d = mixed.dim;
    let n1 = dof_map.n_dofs;
    let n = d * n1;
    let use_real = can_use_real_floquet(spec, &mixed.cell_labels)?;
    let unconstrained_zero_phase = is_unconstrained_zero_phase(spec, fixed);
    let mut relations = Vec::new();
    for p in &spec.periodic {
        relations.extend(mixed_nodal_relations(mixed, dof_map, d, p)?);
    }
    if use_real {
        for rel in &mut relations {
            if rel.2.im.abs() < 1e-12 {
                rel.2.im = 0.0;
            }
        }
    }
    let red = Reduction::build(n, &relations, fixed);
    let nred = red.n_reduced();
    crate::diag::check_mode_count_for_dofs(n_modes, nred, "free dofs")?;
    let (kc, mc, real_km) = if use_real {
        let kr = red.congruence_real(k)?;
        let mr = red.congruence_real(m)?;
        let kc = to_complex(&kr);
        let mc = to_complex(&mr);
        (kc, mc, Some((kr, mr)))
    } else {
        let pm = red.prolong();
        (congruence(&pm, &to_complex(k)), congruence(&pm, &to_complex(m)), None)
    };
    let asm = FloquetAssembly {
        order: spec.order,
        n,
        nred,
        n_pairs: spec.periodic.len(),
        red,
        kc,
        mc,
        n_modes,
        f_search,
        real_km,
        prestress: spec.prestress,
        unconstrained_zero_phase,
    };
    let solved = solve_floquet_modes(&asm)?;
    let mut solutions = Vec::new();
    let mut scalars = Vec::new();
    let mut mode_scalars = Vec::new();
    for (j, &(freq, i)) in solved.modes.iter().enumerate() {
        let u: Vec<C> = asm.red.expand(&solved.vectors[i]);
        let (fields, cell_fields) = crate::solid::complex_mode_fields_mixed(mixed, dof_map, spec.order, &u);
        solutions.push(Solution {
            label: format!("mode {}: {:.6} Hz", j + 1, freq),
            fields,
            cell_fields,
            value: Some(freq),
            eigenvalue: Some([freq, 0.0]),
        });
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "f",
            "Hz",
            format!("f{} (Hz)", j + 1),
            Scalar::Num(freq),
        );
        if let Some(m1) = m1_l2 {
            crate::solid::push_directional_shares(m1, d, n1, &u, &mut scalars, &mut mode_scalars, j);
        }
        if let Some((k_el, k_sigma)) = prestress_mats {
            let e_el = crate::solid::quad_energy_csr_complex(k_el, &u);
            let e_geom = crate::solid::quad_energy_csr_complex(k_sigma, &u);
            crate::solid::push_prestress_energy_scalars(&mut scalars, &mut mode_scalars, j, e_el, e_geom);
        }
    }
    let kind_desc =
        if asm.real_km.is_some() { "real symmetric eigenproblem" } else { "complex Hermitian eigenproblem" };
    let log = vec![format!(
        "{} Floquet-periodic pair(s): {n} dofs, {nred} after constraints; {kind_desc}, Krylov dimension {}{}",
        asm.n_pairs,
        solved.dim,
        if solved.converged { "" } else { " (not every pair converged; those are omitted)" }
    )];
    scalars.push(crate::pml::sms_field_frame(d, Vec::new()).scalar());
    let mut diag = crate::diag::SmsDiag::new(solved.solver_kind);
    diag.record_mode_residuals(solved.solver_kind, solved.residuals.clone(), solved.converged, Some(solved.restarts));
    let (diagnostics, error_budget) = diag.finish();
    let mut result = SolveResult {
        physics: "sms".into(),
        study: "eigenfrequency".into(),
        order: spec.order as u8,
        dim: d as u8,
        solutions,
        scalars,
        mode_scalars,
        log,
        seconds: t0.elapsed().as_secs_f64(),
        dofs: n,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    };
    attach_floquet_warnings(&mut result, asm.unconstrained_zero_phase, asm.n_modes, &asm.kc, &asm.mc);
    Ok(result)
}

/// Stage 1 of the Floquet-periodic solid kernel: the stiffness and mass reduced to the independent dofs of the
/// periodic pairs (complex, with the Bloch phase) and the reduction that expands a mode back to all dofs.
pub struct FloquetAssembly {
    pub order: usize,
    pub n: usize,
    pub nred: usize,
    pub n_pairs: usize,
    pub red: Reduction,
    pub kc: CCsr,
    pub mc: CCsr,
    pub n_modes: usize,
    pub f_search: f64,
    pub(crate) real_km: Option<(Csr, Csr)>,
    pub(crate) prestress: bool,
    pub(crate) unconstrained_zero_phase: bool,
}

/// Stage 2 output: frequency and index of each converged mode (by frequency), the reduced vectors.
pub struct FloquetSolve {
    pub modes: Vec<(f64, usize)>,
    pub vectors: Vec<Vec<C>>,
    pub residuals: Vec<f64>,
    pub restarts: usize,
    pub dim: usize,
    pub converged: bool,
    pub(crate) solver_kind: &'static str,
}

pub fn assemble_floquet(
    mesh: &Discretisation,
    spec: &Problem,
    st: &Setup,
    k: &Csr,
    m: &Csr,
    n_modes: usize,
    f_search: f64,
) -> Result<FloquetAssembly, String> {
    check_simplex_straight(mesh)?;
    let (d, n1) = (st.d, st.n1);
    let n = d * n1;
    let order = spec.order;
    let use_real = can_use_real_floquet(spec, &mesh.cell_labels)?;
    let unconstrained_zero_phase = is_unconstrained_zero_phase(spec, &st.fixed);
    let mut relations = vec![];
    for p in &spec.periodic {
        let mt = match_vertices(mesh, p)?;
        relations.extend(nodal_relations(mesh, order, d, &mt, p.phase)?);
    }
    if use_real {
        for rel in &mut relations {
            if rel.2.im.abs() < 1e-12 {
                rel.2.im = 0.0;
            }
        }
    }
    let red = Reduction::build(n, &relations, &st.fixed);
    let nred = red.n_reduced();
    crate::diag::check_mode_count_for_dofs(n_modes, nred, "free dofs")?;
    let (kc, mc, real_km) = if use_real {
        let kr = red.congruence_real(k)?;
        let mr = red.congruence_real(m)?;
        let kc = to_complex(&kr);
        let mc = to_complex(&mr);
        (kc, mc, Some((kr, mr)))
    } else {
        let pm = red.prolong();
        (congruence(&pm, &to_complex(k)), congruence(&pm, &to_complex(m)), None)
    };
    Ok(FloquetAssembly {
        order,
        n,
        nred,
        n_pairs: spec.periodic.len(),
        red,
        kc,
        mc,
        n_modes,
        f_search,
        real_km,
        prestress: spec.prestress,
        unconstrained_zero_phase,
    })
}

/// Stage 2: the eigenpairs of the reduced problem nearest the search frequency (real symmetric when
/// all Bloch phases lie in `{0, pi}` mod `pi` without loss/PML/non-symmetry, complex Hermitian otherwise).
pub fn solve_floquet_modes(asm: &FloquetAssembly) -> Result<FloquetSolve, String> {
    let use_dense = crate::diag::use_small_dense_gep(asm.nred, asm.n_modes);
    if let Some((kr, mr)) = &asm.real_km {
        let sigma = if asm.f_search > 0.0 {
            (2.0 * std::f64::consts::PI * asm.f_search).powi(2)
        } else {
            crate::diag::zero_search_shift(kr, mr)
        };
        if asm.prestress && use_dense {
            let pairs =
                crate::diag::dense_gep_complex(&asm.kc, &asm.mc, c(sigma, 0.0), asm.n_modes, asm.f_search <= 0.0)?;
            let rg_res = crate::diag::rigal_gaches_complex_residuals(&asm.kc, &asm.mc, &pairs.values, &pairs.vectors);
            let mut modes: Vec<(f64, usize)> = pairs
                .values
                .iter()
                .enumerate()
                .filter(|(i, _)| rg_res.get(*i).is_none_or(|r| *r < 1e-6))
                .map(|(i, l)| (l.re.max(0.0).sqrt() / (2.0 * std::f64::consts::PI), i))
                .collect();
            crate::solid::sort_and_truncate_by_shift(&mut modes, asm.n_modes, asm.f_search, |x| x.0);
            if modes.is_empty() {
                return Err("no eigenfrequencies converged near the shift".into());
            }
            let residuals: Vec<f64> = modes.iter().map(|&(_, i)| rg_res.get(i).copied().unwrap_or(0.0)).collect();
            return Ok(FloquetSolve {
                modes,
                vectors: pairs.vectors,
                residuals,
                restarts: pairs.restarts,
                dim: pairs.dim,
                converged: pairs.converged,
                solver_kind: "dense_gevd_complex",
            });
        }
        let (pairs, solver_kind) = if use_dense {
            (crate::diag::dense_gep_real_spd(kr, mr, sigma, asm.n_modes)?, "dense_gen_eigh")
        } else if asm.prestress {
            (eigs_sym_indefinite(kr, mr, sigma, asm.n_modes, &EigOpts::default(), None)?, "shift_invert_lanczos")
        } else {
            (eigs_sym(kr, mr, sigma, asm.n_modes, &EigOpts::default(), None)?, "shift_invert_lanczos")
        };
        let rg_res = crate::diag::rigal_gaches_real_residuals(kr, mr, &pairs.values, &pairs.vectors);
        let mut modes: Vec<(f64, usize)> = pairs
            .values
            .iter()
            .enumerate()
            .filter(|(i, _)| rg_res.get(*i).is_none_or(|r| *r < 1e-6))
            .map(|(i, &l)| (l.max(0.0).sqrt() / (2.0 * std::f64::consts::PI), i))
            .collect();
        crate::solid::sort_and_truncate_by_shift(&mut modes, asm.n_modes, asm.f_search, |x| x.0);
        if modes.is_empty() {
            return Err("no eigenfrequencies converged near the shift".into());
        }
        let residuals: Vec<f64> = modes.iter().map(|&(_, i)| rg_res.get(i).copied().unwrap_or(0.0)).collect();
        let converged = crate::solid::effective_converged(pairs.converged, &residuals, asm.n_modes);
        let vectors: Vec<Vec<C>> = pairs.vectors.iter().map(|v| v.iter().map(|&x| c(x, 0.0)).collect()).collect();
        return Ok(FloquetSolve {
            modes,
            vectors,
            residuals,
            restarts: pairs.restarts,
            dim: pairs.dim,
            converged,
            solver_kind,
        });
    }

    let sigma = if asm.f_search > 0.0 {
        (2.0 * std::f64::consts::PI * asm.f_search).powi(2)
    } else {
        crate::diag::zero_search_shift(&asm.kc, &asm.mc)
    };
    let (pairs, solver_kind) = if use_dense {
        (
            crate::diag::dense_gep_complex(&asm.kc, &asm.mc, c(sigma, 0.0), asm.n_modes, asm.f_search <= 0.0)?,
            "dense_gevd_complex",
        )
    } else {
        (eigs_complex_hermitian(&asm.kc, &asm.mc, sigma, asm.n_modes, 1e-10, 500)?, "shift_invert_hermitian")
    };
    let rg_res = crate::diag::rigal_gaches_complex_residuals(&asm.kc, &asm.mc, &pairs.values, &pairs.vectors);
    let mut modes: Vec<(f64, usize)> = pairs
        .values
        .iter()
        .enumerate()
        .filter(|(i, _)| rg_res.get(*i).is_none_or(|r| *r < 1e-6))
        .map(|(i, l)| (l.re.max(0.0).sqrt() / (2.0 * std::f64::consts::PI), i))
        .collect();
    crate::solid::sort_and_truncate_by_shift(&mut modes, asm.n_modes, asm.f_search, |x| x.0);
    if modes.is_empty() {
        return Err("no eigenfrequencies converged near the shift".into());
    }
    let residuals: Vec<f64> = modes.iter().map(|&(_, i)| rg_res.get(i).copied().unwrap_or(0.0)).collect();
    let converged = crate::solid::effective_converged(pairs.converged, &residuals, asm.n_modes);
    Ok(FloquetSolve {
        modes,
        vectors: pairs.vectors.clone(),
        residuals,
        restarts: pairs.restarts,
        dim: pairs.dim,
        converged,
        solver_kind,
    })
}

/// Stage 3: plot fields and per-cell complex displacement of every mode.
pub fn floquet_fields(
    mesh: &Discretisation,
    asm: &FloquetAssembly,
    solved: &FloquetSolve,
) -> Result<SolveResult, String> {
    let m1_l2 = crate::solid::assemble_unit_l2_mass_simplex(mesh, asm.order, &[], None);
    floquet_fields_ex(mesh, asm, solved, Some(&m1_l2), None)
}

fn floquet_fields_ex(
    mesh: &Discretisation,
    asm: &FloquetAssembly,
    solved: &FloquetSolve,
    m1_l2: Option<&Csr>,
    prestress_mats: Option<(&Csr, &Csr)>,
) -> Result<SolveResult, String> {
    let (order, n, nred) = (asm.order, asm.n, asm.nred);
    let d = mesh.dim;
    let n1 = n / d;
    let mut solutions = vec![];
    let mut scalars = vec![];
    let mut mode_scalars = vec![];
    for (j, &(freq, i)) in solved.modes.iter().enumerate() {
        let u: Vec<C> = asm.red.expand(&solved.vectors[i]);
        let (fields, cells) = crate::solid::complex_mode_fields(mesh, order, &u);
        solutions.push(Solution {
            label: format!("mode {}: {:.6} Hz", j + 1, freq),
            fields,
            cell_fields: cell_fields_of(&cells),
            value: Some(freq),
            eigenvalue: Some([freq, 0.0]),
        });
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "f",
            "Hz",
            format!("f{} (Hz)", j + 1),
            Scalar::Num(freq),
        );
        if let Some(m1) = m1_l2 {
            crate::solid::push_directional_shares(m1, d, n1, &u, &mut scalars, &mut mode_scalars, j);
        }
        if let Some((k_el, k_sigma)) = prestress_mats {
            let e_el = crate::solid::quad_energy_csr_complex(k_el, &u);
            let e_geom = crate::solid::quad_energy_csr_complex(k_sigma, &u);
            crate::solid::push_prestress_energy_scalars(&mut scalars, &mut mode_scalars, j, e_el, e_geom);
        }
    }
    let kind_desc =
        if asm.real_km.is_some() { "real symmetric eigenproblem" } else { "complex Hermitian eigenproblem" };
    let log = vec![format!(
        "{} Floquet-periodic pair(s): {n} dofs, {nred} after constraints; {kind_desc}, Krylov dimension {}{}",
        asm.n_pairs,
        solved.dim,
        if solved.converged { "" } else { " (not every pair converged; those are omitted)" }
    )];
    scalars.push(crate::pml::sms_field_frame(d, Vec::new()).scalar());
    let mut diag = crate::diag::SmsDiag::new(solved.solver_kind);
    diag.record_mode_residuals(solved.solver_kind, solved.residuals.clone(), solved.converged, Some(solved.restarts));
    let (diagnostics, error_budget) = diag.finish();
    let mut result = SolveResult {
        physics: "sms".into(),
        study: "eigenfrequency".into(),
        order: order as u8,
        dim: d as u8,
        solutions,
        scalars,
        mode_scalars,
        log,
        dofs: n,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        ..Default::default()
    };
    attach_floquet_warnings(&mut result, asm.unconstrained_zero_phase, asm.n_modes, &asm.kc, &asm.mc);
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::mesh::cells::{CellMesh, CellType};

    #[test]
    fn mixed_nodal_relations_thin_film_never_collapses_close_boundary_vertices() {
        // Pitch Lx = 1.0, ultra-thin layer h = 2e-7 (< 1e-6 * Lx) with two z-sublayers [0, 1e-7, 2e-7]
        let mut cm = CellMesh::<2>::new();
        cm.points = vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1e-7], [1.0, 1e-7], [0.0, 2e-7], [1.0, 2e-7]];
        cm.push_cell(CellType::Quad, &[0, 1, 3, 2], 1);
        cm.push_cell(CellType::Quad, &[2, 3, 5, 4], 1);
        cm.push_facet(&[0, 2], 1);
        cm.push_facet(&[2, 4], 1);
        cm.push_facet(&[1, 3], 4);
        cm.push_facet(&[3, 5], 4);

        let mixed = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let dof_map = MixedLagrangeDofMap::new(&mixed, LagrangeSpace::Order1);
        let p = Periodic { phase: 0.25, source: vec![1], dest: vec![4] };
        let rels = mixed_nodal_relations(&mixed, &dof_map, 1, &p).unwrap();
        let mut pairs: Vec<(usize, usize)> = rels.into_iter().map(|(d, s, _)| (s, d)).collect();
        pairs.sort_unstable();
        assert_eq!(pairs, vec![(0, 1), (2, 3), (4, 5)]);
    }

    #[test]
    fn mixed_nodal_relations_reports_non_congruent_face_triangulation_when_vertices_match() {
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
        ];
        for t in [[0u32, 1, 3, 5], [0, 2, 3, 6], [0, 4, 5, 6], [3, 5, 6, 7], [0, 3, 5, 6]] {
            cm.push_cell(CellType::Tet, &t, 1);
        }
        cm.push_facet(&[0, 3, 1], 10);
        cm.push_facet(&[0, 2, 3], 10);
        cm.push_facet(&[4, 5, 6], 20);
        cm.push_facet(&[5, 7, 6], 20);

        let mixed = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let dof_map = MixedLagrangeDofMap::new(&mixed, LagrangeSpace::Order2Serendipity);
        let p = Periodic { phase: 0.3, source: vec![10], dest: vec![20] };
        let err = mixed_nodal_relations(&mixed, &dof_map, 3, &p).unwrap_err();
        assert!(
            err.contains("periodic face triangles differ between source and destination boundary: vertices matched, edge (0, 3) has no mapped counterpart; surface triangulations are not congruent"),
            "unexpected mixed_nodal_relations error: {err}"
        );
    }
}
