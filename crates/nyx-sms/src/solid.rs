// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Linear elastic solid mechanics on P1/P2 triangles/quadrilaterals (plane stress or plane strain) and
//! tetrahedra/prisms/hexahedra: static solve with boundary loads, prescribed displacements, thermal
//! expansion, and locking-free Static Infinite Elements (`Rational` and `Exponential`), plus real/complex
//! eigenfrequencies, stress, and von Mises.
//! Materials may be anisotropic (a 6x6 stiffness per domain, see `femcore::material`).
//!
//! Everything is in the wafer axes (`femcore::section`): a 2D mesh is the x-z cross-section, y the axis out of it. Dof layout: all displacements
//! along the first mesh axis, then along the second (then the third): (x, z) on a cross-section, (x, y, z) in 3D. Voigt order of stresses
//! and strains with engineering shear strains: (xx, yy, zz, xy, yz, xz) in 3D; on a cross-section the Voigt order of the axes (x, z, y),
//! (xx, zz, yy, xz, zy, xy), that `section::plane_stiffness` gives the stiffness in.
//!
//! 2D: plane strain uses the (xx, zz, xz) block of the stiffness with eps_yy = 0; plane stress
//! condenses eps_yy out (sigma_yy = 0). Out-of-plane shear strains are taken as zero. The
//! thermal strain is `alpha (T - Tref)` (a tensor for anisotropic expansion); in plane strain
//! its out-of-plane part loads the in-plane stress through the stiffness, which for an isotropic
//! material is the (1 + nu) alpha dT in-plane free expansion that plane strain gives.

use crate::problem::*;
use femcore::fem::*;
use femcore::fem_mixed::{
    assemble_mass_mixed, eval_facet_jacobian, facet_lagrange_shape, facet_rule_mixed, lagrange_ref_nodes,
    lagrange_shape_into, quad_rule_mixed, IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap,
};
use femcore::fields::{gradients_at_nodes, node_average, node_average_mixed, CellFields};
use femcore::linalg::csr::{
    c, scatter_symmetric_batch, static_batch_cells, CCoo, CCsr, Coo, Csr as GenericCsr, CsrPattern, CsrRowBands,
    RCsr as Csr, StaticScatterScratch, C,
};
use femcore::linalg::driver::{
    dense_eigh, eigs_complex, eigs_complex_projected_mixed, eigs_quadratic_complex, eigs_sym, eigs_sym_indefinite,
    eigs_sym_indefinite_mixed, lobpcg_guarded, DirectSolver, EigOpts, EigPairs, STALLED,
};
use femcore::linalg::scalar::Scalar as AlgScalar;
use femcore::material::{self, M3, M6};
use femcore::mesh::cells::{canonical_quad_face, CellType};
use femcore::mesh::mixed::{
    cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, sorted_tri_face, FacetType, MixedDiscretisation,
    QUAD_EDGES, TRI_EDGES,
};
use femcore::pml::{infer_ie_curvilinear_extents, IeJacobian, StaticIeDomain, StaticIeProfile};
use femcore::props::{CellRef, DomainTable, LinearSolver, Materials, TensorKind};
use femcore::vvuq::{SourceField, UniformSource};
use nyx_physics::{
    cell_fields_of, CellField, Discretisation, Field, Mesh, ModeScalarMeta, Scalar, Solution, SolveResult,
};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::time::Instant;

/// Refuses conditions none of whose boundary numbers are in the mesh, naming them. A condition that keeps some of its
/// faces (e.g. the others belong to regions left out by `active_domains`) is applied to those, and the lost numbers are
/// reported in the progress log instead of being dropped silently (M4).
pub(crate) fn check_active_boundary_labels_groups(known_vec: &[i32], bcs: &[Bc]) -> Result<(), String> {
    let mut known: Vec<i32> = known_vec.to_vec();
    known.sort_unstable();
    known.dedup();
    let (mut bad, mut partial) = (Vec::new(), Vec::new());
    for b in bcs.iter().filter(|b| !b.kind.is_domain_condition()) {
        let missing: Vec<i32> = b.labels.iter().copied().filter(|l| known.binary_search(l).is_err()).collect();
        if missing.is_empty() {
            continue;
        }
        if missing.len() == b.labels.len() {
            bad.extend(missing);
        } else {
            partial.extend(missing);
        }
    }
    bad.sort_unstable();
    bad.dedup();
    partial.sort_unstable();
    partial.dedup();
    if !partial.is_empty() {
        femcore::progress::note(format!(
            "warning: boundary number(s) {partial:?} of a condition are not in this mesh and are ignored; the condition is applied to its remaining faces"
        ));
    }
    if !bad.is_empty() {
        return Err(format!("boundary number(s) {bad:?} do not exist in this mesh (it has {known:?})"));
    }
    Ok(())
}

fn check_labels(mesh: &Discretisation, bcs: &[Bc]) -> Result<(), String> {
    check_active_boundary_labels_groups(&mesh.boundary_labels(), bcs)?;
    let doms = mesh.domain_labels();
    let bad_dom: Vec<i32> = bcs
        .iter()
        .filter(|b| b.kind.is_domain_condition())
        .flat_map(|b| b.labels.iter().copied())
        .filter(|l| !doms.contains(l))
        .collect();
    if !bad_dom.is_empty() {
        return Err(format!("domain number(s) {bad_dom:?} do not exist in this mesh (it has {doms:?})"));
    }
    Ok(())
}

pub(crate) fn check_labels_pub(mesh: &Discretisation, bcs: &[Bc]) -> Result<(), String> {
    check_labels(mesh, bcs)
}

fn axis_from_normal(n: [f64; 3], dim: usize) -> Result<usize, String> {
    if dim == 2 {
        let len = n[0].hypot(n[2]);
        if len <= 1e-30 {
            return Err("symmetry boundary has degenerate facet geometry".into());
        }
        let nx = (n[0] / len).abs();
        let nz = (n[2] / len).abs();
        if nx >= 1.0 - 1e-3 && nz <= 1e-3 {
            Ok(0)
        } else if nz >= 1.0 - 1e-3 && nx <= 1e-3 {
            Ok(2)
        } else {
            Err("symmetry boundary must be axis-aligned (x, y, or z normal)".into())
        }
    } else {
        let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        if len <= 1e-30 {
            return Err("symmetry boundary has degenerate facet geometry".into());
        }
        let mut best_ax = 0usize;
        let mut best_val = 0.0_f64;
        for k in 0..3 {
            let v = (n[k] / len).abs();
            if v > best_val {
                best_val = v;
                best_ax = k;
            }
        }
        if best_val >= 1.0 - 1e-3 {
            Ok(best_ax)
        } else {
            Err("symmetry boundary must be axis-aligned (x, y, or z normal)".into())
        }
    }
}

/// What a symmetry check reports about the facet it rejects: boundary label, facet index, unit normal and centroid (`[x, 0, z]` on a 2D
/// cross-section), so a wrong facet in a selection can be found in the mesh.
fn facet_diag(lbl: i32, f: usize, n: [f64; 3], cen: [f64; 3]) -> String {
    let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
    let u = if len > 0.0 { [n[0] / len, n[1] / len, n[2] / len] } else { n };
    format!(
        "boundary label {lbl}, facet {f}: normal ({:.6}, {:.6}, {:.6}), centroid ({:.6e}, {:.6e}, {:.6e})",
        u[0], u[1], u[2], cen[0], cen[1], cen[2]
    )
}

fn resolve_symmetry_bcs_with(
    dim: usize,
    bcs: &[Bc],
    n_facets: usize,
    facet_label: impl Fn(usize) -> i32,
    mut facet_geom: impl FnMut(usize) -> ([f64; 3], [f64; 3]),
) -> Result<Vec<Bc>, String> {
    let axis_names = ["x", "y", "z"];
    let mut out = Vec::with_capacity(bcs.len());
    for bc in bcs {
        match bc.kind {
            BcKind::Symmetry { parity } => {
                for &lbl in &bc.labels {
                    // (axis, first facet with that axis, its normal and centroid)
                    let mut axis: Option<(usize, usize, [f64; 3], [f64; 3])> = None;
                    for f in 0..n_facets {
                        if facet_label(f) != lbl {
                            continue;
                        }
                        let (n, cen) = facet_geom(f);
                        let ax =
                            axis_from_normal(n, dim).map_err(|e| format!("{e}: {}", facet_diag(lbl, f, n, cen)))?;
                        match axis {
                            Some((prev, f0, n0, c0)) if prev != ax => {
                                return Err(format!(
                                    "symmetry boundary must have a single axis-aligned normal (x, y, or z): {} is {}-normal, but {} is {}-normal",
                                    facet_diag(lbl, f0, n0, c0),
                                    axis_names[prev],
                                    facet_diag(lbl, f, n, cen),
                                    axis_names[ax]
                                ));
                            }
                            None => axis = Some((ax, f, n, cen)),
                            _ => {}
                        }
                    }
                    let ax = axis.ok_or_else(|| format!("symmetry boundary label {lbl} selects no facets"))?.0;
                    let fixed = match parity {
                        SymmetryParity::Even => [ax == 0, ax == 1, ax == 2],
                        SymmetryParity::Odd => [ax != 0, ax != 1, ax != 2],
                    };
                    out.push(Bc { labels: vec![lbl], kind: BcKind::Fixed { fixed, values: [0.0; 3] } });
                }
            }
            BcKind::Roller => {
                for &lbl in &bc.labels {
                    let mut axis: Option<usize> = None;
                    let mut aligned = true;
                    let mut found = false;
                    for f in 0..n_facets {
                        if facet_label(f) != lbl {
                            continue;
                        }
                        found = true;
                        match axis_from_normal(facet_geom(f).0, dim) {
                            Ok(ax) => match axis {
                                Some(prev) if prev != ax => aligned = false,
                                None => axis = Some(ax),
                                _ => {}
                            },
                            Err(_) => aligned = false,
                        }
                    }
                    if !found {
                        return Err(format!("roller boundary label {lbl} selects no facets"));
                    }
                    if aligned {
                        let ax = axis.unwrap();
                        out.push(Bc {
                            labels: vec![lbl],
                            kind: BcKind::Fixed { fixed: [ax == 0, ax == 1, ax == 2], values: [0.0; 3] },
                        });
                    } else {
                        out.push(Bc { labels: vec![lbl], kind: BcKind::Roller });
                    }
                }
            }
            _ => out.push(bc.clone()),
        }
    }
    Ok(out)
}

/// Expands `BcKind::Symmetry` (and axis-aligned `BcKind::Roller`) into axis-aligned `BcKind::Fixed` constraints on [`Discretisation`].
pub(crate) fn maybe_resolve_symmetry_simplex<'a>(
    mesh: &Discretisation,
    spec: &'a Problem,
    slot: &'a mut Option<Problem>,
) -> Result<&'a Problem, String> {
    if !spec.bcs.iter().any(|b| matches!(b.kind, BcKind::Symmetry { .. } | BcKind::Roller)) {
        return Ok(spec);
    }
    let resolved_bcs = resolve_symmetry_bcs_with(
        mesh.dim,
        &spec.bcs,
        mesh.n_facets(),
        |f| mesh.facet_labels[f],
        |f| {
            let fv = mesh.facet(f);
            if mesh.dim == 2 {
                let p0 = mesh.point(fv[0] as usize);
                let p1 = mesh.point(fv[1] as usize);
                ([-(p1[1] - p0[1]), 0.0, p1[0] - p0[0]], [0.5 * (p0[0] + p1[0]), 0.0, 0.5 * (p0[1] + p1[1])])
            } else {
                let p0 = mesh.point(fv[0] as usize);
                let p1 = mesh.point(fv[1] as usize);
                let p2 = mesh.point(fv[2] as usize);
                let a = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
                let b = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
                (
                    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]],
                    [0, 1, 2].map(|k| (p0[k] + p1[k] + p2[k]) / 3.0),
                )
            }
        },
    )?;
    let mut cloned = spec.clone();
    cloned.bcs = resolved_bcs;
    *slot = Some(cloned);
    Ok(slot.as_ref().expect("slot populated"))
}

/// Expands `BcKind::Symmetry` (and axis-aligned `BcKind::Roller`) into axis-aligned `BcKind::Fixed` constraints on [`MixedDiscretisation`].
pub(crate) fn maybe_resolve_symmetry_mixed<'a>(
    mixed: &MixedDiscretisation,
    spec: &'a Problem,
    slot: &'a mut Option<Problem>,
) -> Result<&'a Problem, String> {
    if !spec.bcs.iter().any(|b| matches!(b.kind, BcKind::Symmetry { .. } | BcKind::Roller)) {
        return Ok(spec);
    }
    let resolved_bcs = resolve_symmetry_bcs_with(
        mixed.dim,
        &spec.bcs,
        mixed.n_facets(),
        |f| mixed.facet_labels[f],
        |f| {
            let fv = mixed.facet(f);
            if mixed.dim == 2 {
                let p0 = mixed.point(fv[0] as usize);
                let p1 = mixed.point(fv[1] as usize);
                ([-(p1[1] - p0[1]), 0.0, p1[0] - p0[0]], [0.5 * (p0[0] + p1[0]), 0.0, 0.5 * (p0[1] + p1[1])])
            } else {
                let p0 = mixed.point3(fv[0] as usize);
                let p1 = mixed.point3(fv[1] as usize);
                let p2 = mixed.point3(fv[2] as usize);
                let a = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
                let b = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
                let mut cen = [0.0; 3];
                for &v in fv.iter() {
                    let p = mixed.point3(v as usize);
                    for k in 0..3 {
                        cen[k] += p[k] / fv.len() as f64;
                    }
                }
                ([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], cen)
            }
        },
    )?;
    let mut cloned = spec.clone();
    cloned.bcs = resolved_bcs;
    *slot = Some(cloned);
    Ok(slot.as_ref().expect("slot populated"))
}

pub(crate) fn mixed_check_boundary_labels(mixed: &MixedDiscretisation, bcs: &[Bc]) -> Result<(), String> {
    check_active_boundary_labels_groups(&mixed.facet_labels, bcs)?;
    let doms = mixed_domain_labels(mixed);
    let mut bad_dom: Vec<i32> = bcs
        .iter()
        .filter(|b| b.kind.is_domain_condition())
        .flat_map(|b| b.labels.iter().copied())
        .filter(|l| doms.binary_search(l).is_err())
        .collect();
    bad_dom.sort_unstable();
    bad_dom.dedup();
    if !bad_dom.is_empty() {
        return Err(format!("domain number(s) {bad_dom:?} do not exist in this mesh (it has {doms:?})"));
    }
    Ok(())
}

fn mixed_domain_labels(mixed: &MixedDiscretisation) -> Vec<i32> {
    let mut labels = mixed.cell_labels.clone();
    labels.sort_unstable();
    labels.dedup();
    labels
}

#[inline]
pub(crate) fn scale_m6(m: &M6, s: f64) -> M6 {
    let mut out = *m;
    for row in &mut out {
        for v in row.iter_mut() {
            *v *= s;
        }
    }
    out
}

/// Evaluates global stiffness (solver Voigt order) for every cell, resolving `[elastic].c_T` curves
/// against `spec.temperature_cells` without double-scaling.
pub(crate) fn problem_cell_stiffness(spec: &Problem, cell_labels: &[i32]) -> Result<Vec<M6>, String> {
    let base = spec.materials.domain_stiffness(cell_labels, &spec.inactive)?;
    let Some(t_cells) = spec.temperature_cells.as_ref() else {
        return Ok(base.to_cell_vec(cell_labels));
    };
    let mut out = Vec::with_capacity(cell_labels.len());
    for (ci, &d) in cell_labels.iter().enumerate() {
        if spec.inactive.contains(&d) {
            out.push([[0.0; 6]; 6]);
            continue;
        }
        let t_c = t_cells.get(ci).copied().unwrap_or(293.15);
        if let Some((el, euler)) = spec.stiffness_curves.get(&d) {
            let s_c = el.stiffness_scale_at(Some(t_c));
            let c0 = material::stiffness_global(&material::Stiffness::General(el.c), *euler);
            let c_scaled = scale_m6(&c0, s_c);
            if !material::is_positive_definite(&c_scaled) {
                return Err(format!("the stiffness of domain {d} at T={t_c:.2} K is not positive definite"));
            }
            out.push(c_scaled);
        } else if let Some(an) = spec.materials.aniso.get(&d) {
            let b = base.get(d);
            if an.stiffness_t.is_some() {
                let s_c = an.stiffness_scale_at(t_c);
                let c_scaled = scale_m6(b, s_c);
                if !material::is_positive_definite(&c_scaled) {
                    return Err(format!("the stiffness of domain {d} at T={t_c:.2} K is not positive definite"));
                }
                out.push(c_scaled);
            } else {
                out.push(*b);
            }
        } else {
            out.push(*base.get(d));
        }
    }
    Ok(out)
}

/// Evaluates global viscosity tensor (solver Voigt order, `Pa*s`) for every cell, resolving `[viscoelastic].viscosity_T`
/// against `spec.temperature_cells` when present.
pub(crate) fn problem_cell_viscosity(spec: &Problem, cell_labels: &[i32]) -> Result<Vec<M6>, String> {
    if spec.damping == DampingMode::Off {
        return Ok(vec![[[0.0; 6]; 6]; cell_labels.len()]);
    }
    let mut by_dom_const: BTreeMap<i32, M6> = BTreeMap::new();
    let mut unique: Vec<i32> = cell_labels.to_vec();
    unique.sort_unstable();
    unique.dedup();
    for d in unique {
        if spec.inactive.contains(&d) {
            by_dom_const.insert(d, [[0.0; 6]; 6]);
            continue;
        }
        let eta = if let Some(v) = spec.materials.aniso.get(&d).and_then(|a| a.viscosity.as_ref()) {
            material::rotate_m6_global(v, spec.materials.aniso[&d].euler_deg)
        } else if let Some(eta_s) = spec.materials.get(d, "eta") {
            if eta_s < 0.0 {
                return Err(format!("viscosity 'eta' of domain {d} must be non-negative (found {eta_s})"));
            }
            if eta_s > 0.0 {
                material::isotropic_stiffness(eta_s, 0.0)
            } else {
                [[0.0; 6]; 6]
            }
        } else {
            [[0.0; 6]; 6]
        };
        by_dom_const.insert(d, eta);
    }
    let Some(t_cells) = spec.temperature_cells.as_ref() else {
        return Ok(cell_labels.iter().map(|d| by_dom_const[d]).collect());
    };
    let mut out = Vec::with_capacity(cell_labels.len());
    for (ci, &d) in cell_labels.iter().enumerate() {
        if spec.inactive.contains(&d) {
            out.push([[0.0; 6]; 6]);
            continue;
        }
        let t_c = t_cells.get(ci).copied().unwrap_or(293.15);
        if let Some((ve, euler)) = spec.viscosity_curves.get(&d) {
            let (v_cryst, _) = ve.viscosity_at_checked(Some(t_c));
            out.push(material::rotate_m6_global(&v_cryst, *euler));
        } else if let Some(an) = spec.materials.aniso.get(&d) {
            if an.viscosity_t.is_some() {
                let v_cryst = an.viscosity_at(t_c).unwrap_or([[0.0; 6]; 6]);
                out.push(material::rotate_m6_global(&v_cryst, an.euler_deg));
            } else {
                out.push(by_dom_const[&d]);
            }
        } else {
            out.push(by_dom_const[&d]);
        }
    }
    Ok(out)
}

/// Evaluates combined structural + cryogenic floor loss factor $\eta_{s,\text{eff}}(c) = \eta_s + 1/Q_m$ per cell.
pub(crate) fn problem_cell_loss_factors(spec: &Problem, cell_labels: &[i32]) -> Vec<f64> {
    if spec.damping == DampingMode::Off {
        return vec![0.0; cell_labels.len()];
    }
    cell_labels
        .iter()
        .map(|&d| {
            if spec.inactive.contains(&d) {
                0.0
            } else {
                let an_loss = spec.materials.aniso.get(&d).map_or(0.0, material::Anisotropy::effective_loss_factor);
                let has_an_eta = spec.materials.aniso.get(&d).is_some_and(|a| a.loss_factor.is_some());
                let scalar_eta = if has_an_eta {
                    0.0
                } else {
                    spec.materials
                        .get(d, "eta_s")
                        .or_else(|| spec.materials.get(d, "loss_factor"))
                        .unwrap_or(0.0)
                        .max(0.0)
                };
                an_loss + scalar_eta
            }
        })
        .collect()
}

#[inline]
pub(crate) fn has_any_viscosity(eta6: &[M6]) -> bool {
    eta6.iter().any(|m| m.iter().flatten().any(|&v| v != 0.0))
}

#[inline]
pub(crate) fn has_any_loss(eta_s: &[f64]) -> bool {
    eta_s.iter().any(|&v| v > 0.0)
}

/// Normalized complex QEP eigenpair output in SI angular frequency `omega` (rad/s).
pub(crate) struct QepModes {
    pub omegas: Vec<C>,
    pub vectors: Vec<Vec<C>>,
    pub residuals: Vec<f64>,
    pub restarts: usize,
    pub converged: bool,
    pub dim: usize,
}

/// Solves `(K^* + i omega C_visc - omega^2 M) u = 0` via `eigs_quadratic_complex` in dimensionless
/// `s = omega / omega_0` (`omega_0 = 2 pi f_search > 0`), recovering damped eigenpairs with `Re(omega) > 0`
/// and `Im(omega) > 0` under the passive `e^{+i omega t}` convention.
pub(crate) fn solve_qep_normalized(
    k_star: &CCsr,
    c_visc: &CCsr,
    m: &CCsr,
    f_search: f64,
    nev: usize,
    tol: f64,
) -> Result<QepModes, String> {
    if !(f_search > 0.0 && f_search.is_finite()) {
        return Err(
            "viscous damping and low-reflecting boundaries need a positive search frequency (the problem is quadratic in the frequency)".into(),
        );
    }
    let omega0 = 2.0 * std::f64::consts::PI * f_search;
    let a1 = CCsr::axpby(c(0.0, omega0), c_visc, c(0.0, 0.0), c_visc);
    let a2 = CCsr::axpby(c(-omega0 * omega0, 0.0), m, c(0.0, 0.0), m);
    let n = k_star.nrows();
    let used_dense = crate::diag::use_small_dense_gep(n, nev);
    let pairs = if used_dense {
        crate::diag::dense_qep_companion(k_star, &a1, &a2, c(1.0, 0.0))?
    } else {
        eigs_quadratic_complex(k_star, &a1, &a2, c(1.0, 0.0), nev, tol)?
    };
    let vec_norm2 = |v: &[C]| -> f64 { v.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt() };
    let mut items: Vec<(C, Vec<C>, f64)> = Vec::with_capacity(pairs.values.len());
    for (i, &s_val) in pairs.values.iter().enumerate() {
        let omega = s_val * omega0;
        if omega.re <= 1e-6 * omega.im.abs() || !omega.re.is_finite() || !omega.im.is_finite() {
            continue;
        }
        let u = &pairs.vectors[i];
        let ku = k_star.matvec(u);
        let cu = c_visc.matvec(u);
        let mu = m.matvec(u);
        let iw = c(0.0, 1.0) * omega;
        let w2 = omega * omega;
        let num = (0..n).map(|idx| (ku[idx] + iw * cu[idx] - w2 * mu[idx]).norm_sqr()).sum::<f64>().sqrt();
        let den = vec_norm2(&ku) + omega.norm() * vec_norm2(&cu) + w2.norm() * vec_norm2(&mu) + 1e-30;
        let res = num / den;
        if !res.is_finite() || res > 0.5 {
            continue;
        }
        items.push((omega, u.clone(), res));
    }
    if items.is_empty() {
        return Err("no eigenfrequencies converged near the shift".into());
    }
    if used_dense && items.len() > nev {
        items.sort_by(|a, b| (a.0.re - omega0).abs().total_cmp(&(b.0.re - omega0).abs()));
        items.truncate(nev);
    }
    items.sort_by(|a, b| a.0.re.total_cmp(&b.0.re));
    let mut omegas = Vec::with_capacity(items.len());
    let mut vectors = Vec::with_capacity(items.len());
    let mut residuals = Vec::with_capacity(items.len());
    for (w, u, r) in items {
        omegas.push(w);
        vectors.push(u);
        residuals.push(r);
    }
    Ok(QepModes { omegas, vectors, residuals, restarts: pairs.restarts, converged: pairs.converged, dim: pairs.dim })
}

/// Complex stiffness `K^* = K_re + i K_im` for structural + cryogenic loss factor `eta_s`.
pub(crate) fn structural_loss_k_complex_simplex(
    mesh: &Discretisation,
    c6: &[M6],
    eta_s: &[f64],
    order: usize,
    plane: Plane,
    thickness: f64,
    k_re_total: &Csr,
) -> CCsr {
    if !has_any_loss(eta_s) {
        return k_re_total.to_complex();
    }
    let c6_im: Vec<M6> = c6.iter().zip(eta_s).map(|(c, &e)| scale_m6(c, e)).collect();
    let k_im = assemble_solid(mesh, &c6_im, order, plane, thickness);
    CCsr::axpby(c(1.0, 0.0), &k_re_total.to_complex(), c(0.0, 1.0), &k_im.to_complex())
}

/// Mixed-mesh complex stiffness `K^* = K_re + i K_im` for structural + cryogenic loss factor `eta_s`.
pub(crate) fn structural_loss_k_complex_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    c6: &[M6],
    eta_s: &[f64],
    plane: Plane,
    thickness: f64,
    inactive: &[i32],
    k_re_total: &Csr,
) -> CCsr {
    if !has_any_loss(eta_s) {
        return k_re_total.to_complex();
    }
    let c6_im: Vec<M6> = c6.iter().zip(eta_s).map(|(c, &e)| scale_m6(c, e)).collect();
    let k_im = assemble_solid_mixed_inactive(mixed, dof_map, &c6_im, plane, thickness, inactive);
    CCsr::axpby(c(1.0, 0.0), &k_re_total.to_complex(), c(0.0, 1.0), &k_im.to_complex())
}

/// Unit-density consistent scalar mass matrix `M_1 = int N_a N_b dV` over physical interior cells (`!inactive && !pml`,
/// falling back to all `!inactive` cells if all active cells are PML) for directional modal shares (`H2-4`).
pub(crate) fn assemble_unit_l2_mass_simplex(
    mesh: &Discretisation,
    order: usize,
    inactive: &[i32],
    pml_cells: Option<&[bool]>,
) -> Csr {
    let mut w: Vec<f64> = (0..mesh.n_cells())
        .map(|ci| {
            let act = !inactive.contains(&mesh.cell_labels[ci]);
            let pml = pml_cells.and_then(|p| p.get(ci).copied()).unwrap_or(false);
            if act && !pml {
                1.0
            } else {
                0.0
            }
        })
        .collect();
    if w.iter().all(|&v| v == 0.0) {
        for (ci, wi) in w.iter_mut().enumerate() {
            if !inactive.contains(&mesh.cell_labels[ci]) {
                *wi = 1.0;
            }
        }
    }
    assemble_mass(mesh, order, &w)
}

/// Mixed-mesh unit-density consistent scalar mass matrix `M_1` over physical interior cells (`H2-4`).
pub(crate) fn assemble_unit_l2_mass_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    inactive: &[i32],
    pml_cells: Option<&[bool]>,
) -> Csr {
    let mut w: Vec<f64> = (0..mixed.n_cells())
        .map(|ci| {
            let act = !inactive.contains(&mixed.cell_labels[ci]);
            let pml = pml_cells.and_then(|p| p.get(ci).copied()).unwrap_or(false);
            if act && !pml {
                1.0
            } else {
                0.0
            }
        })
        .collect();
    if w.iter().all(|&v| v == 0.0) {
        for (ci, wi) in w.iter_mut().enumerate() {
            if !inactive.contains(&mixed.cell_labels[ci]) {
                *wi = 1.0;
            }
        }
    }
    assemble_mass_mixed(mixed, dof_map, &w)
}

#[inline]
pub(crate) fn quad_energy_real(k: &Csr, u: &[f64]) -> f64 {
    let ku = k.matvec(u);
    0.5 * u.iter().zip(&ku).map(|(&a, &b)| a * b).sum::<f64>()
}

#[inline]
pub(crate) fn quad_energy_csr_complex(k: &Csr, u: &[C]) -> f64 {
    let n = k.nrows();
    let (mut ur, mut ui) = (vec![0.0; n], vec![0.0; n]);
    for (i, z) in u.iter().enumerate() {
        ur[i] = z.re;
        ui[i] = z.im;
    }
    let kur = k.matvec(&ur);
    let kui = k.matvec(&ui);
    0.5 * (0..n).map(|i| ur[i] * kur[i] + ui[i] * kui[i]).sum::<f64>()
}

#[inline]
pub(crate) fn quad_energy_ccsr_complex(k: &CCsr, u: &[C]) -> f64 {
    let ku = k.matvec(u);
    0.5 * u.iter().zip(&ku).map(|(ui, kui)| (ui.conj() * kui).re).sum::<f64>()
}

pub(crate) fn emit_directional_shares(
    scalars: &mut Vec<(String, Scalar)>,
    mode_scalars: &mut Vec<ModeScalarMeta>,
    mode_index: usize,
    raw: [f64; 3],
) {
    let tot: f64 = raw.iter().sum();
    let shares = if tot > 0.0 { [raw[0] / tot, raw[1] / tot, raw[2] / tot] } else { [0.0; 3] };
    for (name, val) in [("x share", shares[0]), ("y share", shares[1]), ("z share", shares[2])] {
        nyx_physics::push_mode_scalar(
            scalars,
            mode_scalars,
            mode_index,
            name,
            "",
            format!("{name} {}", mode_index + 1),
            Scalar::Num(val),
        );
    }
}

/// Emits `x share i`, `y share i`, and `z share i` (`int |u_k|^2 / int |u|^2`) for complex `eigenfrequency` vectors (`H2-4`).
pub(crate) fn push_directional_shares(
    m1_l2: &Csr,
    d: usize,
    n1: usize,
    u: &[C],
    scalars: &mut Vec<(String, Scalar)>,
    mode_scalars: &mut Vec<ModeScalarMeta>,
    mode_index: usize,
) {
    let mut raw = [0.0; 3];
    for (comp, &w) in femcore::section::wafer_axes(d).iter().enumerate() {
        let slice = &u[comp * n1..(comp + 1) * n1];
        raw[w] = (2.0 * quad_energy_csr_complex(m1_l2, slice)).max(0.0);
    }
    emit_directional_shares(scalars, mode_scalars, mode_index, raw);
}

/// Emits `x share i`, `y share i`, and `z share i` (`int |u_k|^2 / int |u|^2`) for real `eigenfrequency` vectors (`H2-4`).
pub(crate) fn push_directional_shares_real(
    m1_l2: &Csr,
    d: usize,
    n1: usize,
    u: &[f64],
    scalars: &mut Vec<(String, Scalar)>,
    mode_scalars: &mut Vec<ModeScalarMeta>,
    mode_index: usize,
) {
    let mut raw = [0.0; 3];
    for (comp, &w) in femcore::section::wafer_axes(d).iter().enumerate() {
        let slice = &u[comp * n1..(comp + 1) * n1];
        raw[w] = (2.0 * quad_energy_real(m1_l2, slice)).max(0.0);
    }
    emit_directional_shares(scalars, mode_scalars, mode_index, raw);
}

/// Emits `elastic energy share i`, `geometric energy share i`, and `dilution factor i` (`E_el / (E_el + E_geom)`)
/// on prestressed `eigenfrequency`, `modes`, and `axisymmetric_eigenfrequency` solves (`O4-3`).
pub(crate) fn push_prestress_energy_scalars(
    scalars: &mut Vec<(String, Scalar)>,
    mode_scalars: &mut Vec<ModeScalarMeta>,
    mode_index: usize,
    e_el: f64,
    e_geom: f64,
) {
    let denom = e_el + e_geom;
    let scale = (e_el.abs() + e_geom.abs()).max(1e-300);
    let (el_share, geom_share, dilution) =
        if denom.abs() > 1e-30 * scale { (e_el / denom, e_geom / denom, e_el / denom) } else { (0.0, 0.0, 0.0) };
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        mode_index,
        "elastic energy share",
        "",
        format!("elastic energy share {}", mode_index + 1),
        Scalar::Num(el_share),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        mode_index,
        "geometric energy share",
        "",
        format!("geometric energy share {}", mode_index + 1),
        Scalar::Num(geom_share),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        mode_index,
        "dilution factor",
        "",
        format!("dilution factor {}", mode_index + 1),
        Scalar::Num(dilution),
    );
}

/// Emits `stretching energy share i` and `bending energy share i` normalized by total modal strain energy
/// `E_el + E_geom` so they partition `elastic energy share i` into membrane vs flexural energy (`O4-3`).
pub(crate) fn push_prestress_bending_stretching_scalars(
    scalars: &mut Vec<(String, Scalar)>,
    mode_scalars: &mut Vec<ModeScalarMeta>,
    mode_index: usize,
    e_el: f64,
    e_geom: f64,
    e_stretch: f64,
    e_bend: f64,
) {
    let denom = e_el + e_geom;
    let scale = (e_el.abs() + e_geom.abs()).max(1e-300);
    let (stretch_share, bend_share) = if denom.abs() > 1e-30 * scale {
        let sum_sb = e_stretch + e_bend;
        if sum_sb > 1e-30 * e_el.abs().max(1e-300) {
            let s = e_el / sum_sb;
            ((e_stretch * s) / denom, (e_bend * s) / denom)
        } else {
            (e_el / denom, 0.0)
        }
    } else {
        (0.0, 0.0)
    };
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        mode_index,
        "stretching energy share",
        "",
        format!("stretching energy share {}", mode_index + 1),
        Scalar::Num(stretch_share),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        mode_index,
        "bending energy share",
        "",
        format!("bending energy share {}", mode_index + 1),
        Scalar::Num(bend_share),
    );
}

fn invert_small_sym(mat: &[f64], n: usize) -> Vec<f64> {
    let mut a = vec![0.0; n * 2 * n];
    let mut max_diag = 0.0_f64;
    for i in 0..n {
        max_diag = max_diag.max(mat[i * n + i].abs());
    }
    let reg = 1e-30 * max_diag.max(1.0);
    for i in 0..n {
        for j in 0..n {
            a[i * 2 * n + j] = mat[i * n + j] + if i == j { reg } else { 0.0 };
        }
        a[i * 2 * n + n + i] = 1.0;
    }
    for col in 0..n {
        let mut piv = col;
        let mut best = a[col * 2 * n + col].abs();
        for r in (col + 1)..n {
            let v = a[r * 2 * n + col].abs();
            if v > best {
                best = v;
                piv = r;
            }
        }
        if piv != col {
            for c in 0..(2 * n) {
                a.swap(col * 2 * n + c, piv * 2 * n + c);
            }
        }
        let d = a[col * 2 * n + col];
        if d.abs() <= 1e-300 {
            continue;
        }
        let inv_d = 1.0 / d;
        for c in col..(2 * n) {
            a[col * 2 * n + c] *= inv_d;
        }
        for r in 0..n {
            if r == col {
                continue;
            }
            let f = a[r * 2 * n + col];
            if f == 0.0 {
                continue;
            }
            for c in col..(2 * n) {
                let v = a[col * 2 * n + c];
                a[r * 2 * n + c] -= f * v;
            }
        }
    }
    let mut inv = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            inv[i * n + j] = a[i * 2 * n + n + j];
        }
    }
    inv
}

struct BendingSplitColPlan {
    ns: usize,
    cell_col: Vec<Option<usize>>,
    n_cols: usize,
}

fn build_bending_split_col_plan(
    dim: usize,
    n_cells: usize,
    is_active: impl Fn(usize) -> bool,
    cell_bbox_and_centroid: impl Fn(usize) -> ([f64; 3], [f64; 3], [f64; 3]),
) -> BendingSplitColPlan {
    let ns = if dim == 2 { 3 } else { 6 };
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut spans: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut centroids = vec![[0.0; 3]; n_cells];
    let mut active = vec![false; n_cells];
    for ci in 0..n_cells {
        if !is_active(ci) {
            continue;
        }
        active[ci] = true;
        let (c_lo, c_hi, cent) = cell_bbox_and_centroid(ci);
        centroids[ci] = cent;
        for k in 0..dim {
            lo[k] = lo[k].min(c_lo[k]);
            hi[k] = hi[k].max(c_hi[k]);
            spans[k].push((c_hi[k] - c_lo[k]).max(0.0));
        }
    }
    if !active.iter().any(|&a| a) {
        return BendingSplitColPlan { ns, cell_col: vec![None; n_cells], n_cols: 0 };
    }
    let mut thin_axis = 0usize;
    let mut thin_ext = f64::INFINITY;
    let mut ext = [0.0; 3];
    for k in 0..dim {
        ext[k] = (hi[k] - lo[k]).max(0.0);
        if ext[k] < thin_ext {
            thin_ext = ext[k];
            thin_axis = k;
        }
    }
    let inplane: Vec<usize> = (0..dim).filter(|&k| k != thin_axis).collect();
    let mut nbins = vec![1usize; inplane.len()];
    let mut bin_w = vec![1.0_f64; inplane.len()];
    for (idx, &ax) in inplane.iter().enumerate() {
        let s = &mut spans[ax];
        s.sort_by(|a, b| a.total_cmp(b));
        let med = s.get(s.len() / 2).copied().unwrap_or(ext[ax]).max(1e-12);
        let target_w = (2.0 * med).max(1e-12 * ext[ax].max(1.0));
        let nb = (ext[ax] / target_w).floor().clamp(1.0, 64.0) as usize;
        nbins[idx] = nb.max(1);
        bin_w[idx] = if ext[ax] > 0.0 { ext[ax] / (nbins[idx] as f64) } else { 1.0 };
    }
    let mut raw_map: BTreeMap<usize, usize> = BTreeMap::new();
    let mut cell_col = vec![None; n_cells];
    for ci in 0..n_cells {
        if !active[ci] {
            continue;
        }
        let mut flat = 0usize;
        let mut stride = 1usize;
        for (idx, &ax) in inplane.iter().enumerate() {
            let b = (((centroids[ci][ax] - lo[ax]) / bin_w[idx]).floor() as isize).clamp(0, (nbins[idx] - 1) as isize)
                as usize;
            flat += b * stride;
            stride *= nbins[idx];
        }
        let next_id = raw_map.len();
        let cid = *raw_map.entry(flat).or_insert(next_id);
        cell_col[ci] = Some(cid);
    }
    BendingSplitColPlan { ns, cell_col, n_cols: raw_map.len() }
}

struct BendingSplitCache {
    ns: usize,
    cell_col: Vec<Option<usize>>,
    n_cols: usize,
    m_col_inv: Vec<Vec<f64>>,
}

impl BendingSplitCache {
    fn from_simplex(mesh: &Discretisation, c6: &[M6], plane: Plane, thickness: f64, inactive: &[i32]) -> Self {
        let d = mesh.dim;
        let inact: BTreeSet<i32> = inactive.iter().copied().collect();
        let plan = build_bending_split_col_plan(
            d,
            mesh.n_cells(),
            |ci| !inact.contains(&mesh.cell_labels[ci]),
            |ci| {
                let cv = mesh.cell(ci);
                let mut clo = [f64::INFINITY; 3];
                let mut chi = [f64::NEG_INFINITY; 3];
                let mut cent = [0.0; 3];
                for &v in cv {
                    let p = mesh.point(v as usize);
                    for k in 0..d {
                        clo[k] = clo[k].min(p[k]);
                        chi[k] = chi[k].max(p[k]);
                        cent[k] += p[k];
                    }
                }
                let inv = 1.0 / (cv.len() as f64);
                for k in 0..d {
                    cent[k] *= inv;
                }
                (clo, chi, cent)
            },
        );
        let ns = plan.ns;
        let n_cols = plan.n_cols;
        let mut m_cols = vec![vec![0.0; ns * ns]; n_cols];
        let thk = if d == 2 { thickness } else { 1.0 };
        let rule = RefElement::new(d, 1, 4);
        let geo = geometry(mesh);
        let w_sum: f64 = rule.w.iter().sum();
        for ci in 0..mesh.n_cells() {
            let Some(col) = plan.cell_col[ci] else { continue };
            let dm = d_matrix(&c6[ci], d, plane);
            let cell_v = w_sum * geo.vol[ci].abs() * thk;
            for (dst, &v) in m_cols[col].iter_mut().zip(&dm) {
                *dst += cell_v * v;
            }
        }
        let m_col_inv = m_cols.iter().map(|m| invert_small_sym(m, ns)).collect();
        Self { ns, cell_col: plan.cell_col, n_cols, m_col_inv }
    }

    fn from_mixed(mixed: &MixedDiscretisation, c6: &[M6], plane: Plane, thickness: f64, inactive: &[i32]) -> Self {
        let d = mixed.dim;
        let inact: BTreeSet<i32> = inactive.iter().copied().collect();
        let plan = build_bending_split_col_plan(
            d,
            mixed.n_cells(),
            |ci| !inact.contains(&mixed.cell_labels[ci]),
            |ci| {
                let cv = mixed.cell(ci);
                let mut clo = [f64::INFINITY; 3];
                let mut chi = [f64::NEG_INFINITY; 3];
                let mut cent = [0.0; 3];
                for &v in cv {
                    let p3 = if d == 3 {
                        mixed.point3(v as usize)
                    } else {
                        let p = mixed.point(v as usize);
                        [p[0], p[1], 0.0]
                    };
                    for k in 0..d {
                        clo[k] = clo[k].min(p3[k]);
                        chi[k] = chi[k].max(p3[k]);
                        cent[k] += p3[k];
                    }
                }
                let inv = 1.0 / (cv.len() as f64);
                for k in 0..d {
                    cent[k] *= inv;
                }
                (clo, chi, cent)
            },
        );
        let ns = plan.ns;
        let n_cols = plan.n_cols;
        let mut m_cols = vec![vec![0.0; ns * ns]; n_cols];
        let thk = if d == 2 { thickness } else { 1.0 };
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        for ci in 0..mixed.n_cells() {
            let Some(col) = plan.cell_col[ci] else { continue };
            let ct = mixed.cell_type(ci);
            let iso = IsoparametricCell::from_mesh(mixed, ci);
            let rule = quad_rule_mixed(ct, if iso.curved { 6 } else { 4 });
            let mut cell_v = 0.0;
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);
                cell_v += wq * jg.det.abs() * thk;
            }
            let dm = d_matrix(&c6[ci], d, plane);
            for (dst, &v) in m_cols[col].iter_mut().zip(&dm) {
                *dst += cell_v * v;
            }
        }
        let m_col_inv = m_cols.iter().map(|m| invert_small_sym(m, ns)).collect();
        Self { ns, cell_col: plan.cell_col, n_cols, m_col_inv }
    }

    fn accum_qp(
        ns: usize,
        w_eff: f64,
        dm: &[f64],
        grad: &[f64],
        d: usize,
        cdofs: &[usize],
        nloc: usize,
        n1: usize,
        u_re: &[f64],
        u_im: Option<&[f64]>,
        b: &mut [f64],
        eps_r: &mut [f64],
        eps_i: &mut [f64],
        r_col_re: &mut [f64],
        r_col_im: &mut [f64],
        e_el: &mut f64,
    ) {
        let nd = d * nloc;
        b_matrix(grad, nloc, d, b);
        for s in 0..ns {
            let mut sr = 0.0;
            let mut si = 0.0;
            for comp in 0..d {
                let base = comp * n1;
                for a in 0..nloc {
                    let bval = b[s * nd + comp * nloc + a];
                    if bval != 0.0 {
                        let g = cdofs[a] + base;
                        sr += bval * u_re[g];
                        if let Some(ui) = u_im {
                            si += bval * ui[g];
                        }
                    }
                }
            }
            eps_r[s] = sr;
            eps_i[s] = si;
        }
        for r in 0..ns {
            let mut dr = 0.0;
            let mut di = 0.0;
            for c_idx in 0..ns {
                let d_rc = dm[r * ns + c_idx];
                dr += d_rc * eps_r[c_idx];
                di += d_rc * eps_i[c_idx];
            }
            *e_el += 0.5 * w_eff * (eps_r[r] * dr + eps_i[r] * di);
            r_col_re[r] += w_eff * dr;
            r_col_im[r] += w_eff * di;
        }
    }

    fn finish_split(&self, e_el: f64, r_re: &[Vec<f64>], r_im: &[Vec<f64>]) -> (f64, f64) {
        let ns = self.ns;
        let mut e_stretch = 0.0_f64;
        for col in 0..self.n_cols {
            let inv = &self.m_col_inv[col];
            let rr = &r_re[col];
            let ri = &r_im[col];
            for i in 0..ns {
                let mut wr = 0.0;
                let mut wi = 0.0;
                for j in 0..ns {
                    wr += inv[i * ns + j] * rr[j];
                    wi += inv[i * ns + j] * ri[j];
                }
                e_stretch += 0.5 * (rr[i] * wr + ri[i] * wi);
            }
        }
        let e_stretch = e_stretch.clamp(0.0, e_el.max(0.0));
        let e_bend = (e_el - e_stretch).max(0.0);
        (e_stretch, e_bend)
    }

    fn eval_simplex(
        &self,
        mesh: &Discretisation,
        order: usize,
        c6: &[M6],
        plane: Plane,
        thickness: f64,
        u_re: &[f64],
        u_im: Option<&[f64]>,
    ) -> (f64, f64) {
        if self.n_cols == 0 {
            return (0.0, 0.0);
        }
        let d = mesh.dim;
        let n1 = mesh.n_dofs(order);
        let thk = if d == 2 { thickness } else { 1.0 };
        let re = RefElement::new(d, order, if order > 1 { 2 * (order - 1) } else { 1 }.max(2));
        let geo = geometry(mesh);
        let ns = self.ns;
        let mut cdofs = Vec::new();
        let mut r_re = vec![vec![0.0; ns]; self.n_cols];
        let mut r_im = vec![vec![0.0; ns]; self.n_cols];
        let mut e_el = 0.0;
        let (mut grad, mut b, mut eps_r, mut eps_i) = (Vec::new(), Vec::new(), vec![0.0; ns], vec![0.0; ns]);
        for ci in 0..mesh.n_cells() {
            let Some(col) = self.cell_col[ci] else { continue };
            mesh.cell_dofs(ci, order, &mut cdofs);
            let nloc = cdofs.len();
            grad.resize(nloc * d, 0.0);
            b.resize(ns * d * nloc, 0.0);
            let dm = d_matrix(&c6[ci], d, plane);
            for (q, &wq) in re.w.iter().enumerate() {
                let w_eff = wq * geo.vol[ci].abs() * thk;
                shape_gradients(&re, &geo, ci, q, &mut grad);
                Self::accum_qp(
                    ns,
                    w_eff,
                    &dm,
                    &grad,
                    d,
                    &cdofs,
                    nloc,
                    n1,
                    u_re,
                    u_im,
                    &mut b,
                    &mut eps_r,
                    &mut eps_i,
                    &mut r_re[col],
                    &mut r_im[col],
                    &mut e_el,
                );
            }
        }
        self.finish_split(e_el, &r_re, &r_im)
    }

    fn eval_mixed(
        &self,
        mixed: &MixedDiscretisation,
        dof_map: &MixedLagrangeDofMap,
        c6: &[M6],
        plane: Plane,
        thickness: f64,
        u_re: &[f64],
        u_im: Option<&[f64]>,
    ) -> (f64, f64) {
        if self.n_cols == 0 {
            return (0.0, 0.0);
        }
        let d = mixed.dim;
        let n1 = dof_map.n_dofs;
        let order = dof_map.space.order();
        let thk = if d == 2 { thickness } else { 1.0 };
        let ns = self.ns;
        let mut r_re = vec![vec![0.0; ns]; self.n_cols];
        let mut r_im = vec![vec![0.0; ns]; self.n_cols];
        let mut e_el = 0.0;
        let (mut sn, mut sdn, mut vals, mut dxi) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let (mut grad, mut b, mut eps_r, mut eps_i) = (Vec::new(), Vec::new(), vec![0.0; ns], vec![0.0; ns]);
        for ci in 0..mixed.n_cells() {
            let Some(col) = self.cell_col[ci] else { continue };
            let ct = mixed.cell_type(ci);
            let iso = IsoparametricCell::from_mesh(mixed, ci);
            let deg = if iso.curved { 2 * order + 4 } else { 2 * order + 2 };
            let rule = quad_rule_mixed(ct, deg);
            let cdofs = dof_map.cell_dofs(ci);
            let nloc = cdofs.len();
            grad.resize(nloc * d, 0.0);
            b.resize(ns * d * nloc, 0.0);
            let dm = d_matrix(&c6[ci], d, plane);
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);
                lagrange_shape_into(ct, dof_map.space, xi, &mut vals, &mut dxi);
                for a in 0..nloc {
                    let gp = jg.map_grad(dxi[a]);
                    grad[a * d..a * d + d].copy_from_slice(&gp[..d]);
                }
                let w_eff = wq * jg.det.abs() * thk;
                Self::accum_qp(
                    ns,
                    w_eff,
                    &dm,
                    &grad,
                    d,
                    cdofs,
                    nloc,
                    n1,
                    u_re,
                    u_im,
                    &mut b,
                    &mut eps_r,
                    &mut eps_i,
                    &mut r_re[col],
                    &mut r_im[col],
                    &mut e_el,
                );
            }
        }
        self.finish_split(e_el, &r_re, &r_im)
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn build_damped_eigen_result<F>(
    order: usize,
    d: usize,
    n: usize,
    free: &[usize],
    freqs_hz: &[C],
    vecs_free: &[Vec<C>],
    residuals: &[f64],
    solver_kind: &str,
    converged: bool,
    kdim: usize,
    restarts: usize,
    note_prefix: Option<&str>,
    prestress_vm: Option<f64>,
    m1_l2: Option<&Csr>,
    prestress_mats: Option<(&Csr, &Csr)>,
    t0: Instant,
    make_fields: F,
) -> SolveResult
where
    F: FnMut(&[C]) -> (Vec<Field>, Vec<CellField>),
{
    build_damped_eigen_result_ex(
        order,
        d,
        n,
        free,
        freqs_hz,
        vecs_free,
        residuals,
        solver_kind,
        converged,
        kdim,
        restarts,
        note_prefix,
        prestress_vm,
        m1_l2,
        prestress_mats,
        &[],
        None,
        t0,
        make_fields,
    )
}

#[allow(clippy::too_many_arguments)]
fn build_damped_eigen_result_ex<F>(
    order: usize,
    d: usize,
    n: usize,
    free: &[usize],
    freqs_hz: &[C],
    vecs_free: &[Vec<C>],
    residuals: &[f64],
    solver_kind: &str,
    converged: bool,
    kdim: usize,
    restarts: usize,
    note_prefix: Option<&str>,
    prestress_vm: Option<f64>,
    m1_l2: Option<&Csr>,
    prestress_mats: Option<(&Csr, &Csr)>,
    rotations: &[(usize, [[f64; 3]; 3])],
    split_fn: Option<&dyn Fn(&[C]) -> (f64, f64)>,
    t0: Instant,
    mut make_fields: F,
) -> SolveResult
where
    F: FnMut(&[C]) -> (Vec<Field>, Vec<CellField>),
{
    let n1 = n / d;
    let mut order_idx: Vec<usize> = (0..freqs_hz.len()).collect();
    order_idx.sort_by(|&a, &b| freqs_hz[a].re.total_cmp(&freqs_hz[b].re));
    let mut solutions = Vec::with_capacity(order_idx.len());
    let mut scalars = Vec::new();
    let mut mode_scalars: Vec<ModeScalarMeta> = Vec::new();
    let mut unstable_count = 0usize;
    let mut sorted_res = Vec::with_capacity(order_idx.len());
    for (j, &i) in order_idx.iter().enumerate() {
        let f = freqs_hz[i];
        sorted_res.push(residuals.get(i).copied().unwrap_or(0.0));
        let is_amplifying = f.im < -crate::lrb::AMPLIFYING_IM_TOL * f.re.abs().max(1e-30);
        if is_amplifying {
            unstable_count += 1;
        }
        let mut u = vec![c(0.0, 0.0); n];
        if free.is_empty() {
            u.copy_from_slice(&vecs_free[i]);
        } else {
            for (a, &dof) in free.iter().enumerate() {
                u[dof] = vecs_free[i][a];
            }
        }
        if !rotations.is_empty() {
            unrotate_complex_in_place(&mut u, n1, d, rotations);
        }
        let (fields, cell_fields) = make_fields(&u);
        let q = if f.im.abs() > 0.0 { f.re / (2.0 * f.im) } else { f64::INFINITY };
        let label = if f.im.abs() == 0.0 {
            format!("mode {}: {:.6} Hz", j + 1, f.re)
        } else if is_amplifying {
            format!("mode {}: {:.6e} {:+.3e}i Hz (Q = {:.3e}) [AMPLIFYING backward-wave mode]", j + 1, f.re, f.im, q)
        } else {
            format!("mode {}: {:.6e} {:+.3e}i Hz (Q = {:.3e})", j + 1, f.re, f.im, q)
        };
        solutions.push(Solution { label, fields, cell_fields, value: Some(f.re), eigenvalue: Some([f.re, f.im]) });
        if f.im.abs() > 0.0 {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "f",
                "Hz",
                format!("f{} (Hz)", j + 1),
                Scalar::Text(format!("{:.8e} {:+.4e}i", f.re, f.im)),
            );
        } else {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "f",
                "Hz",
                format!("f{} (Hz)", j + 1),
                Scalar::Num(f.re),
            );
        }
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "f re",
            "Hz",
            format!("f re {} (Hz)", j + 1),
            Scalar::Num(f.re),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "f im",
            "Hz",
            format!("f im {} (Hz)", j + 1),
            Scalar::Num(f.im),
        );
        if q.is_finite() {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "Q",
                "",
                format!("Q{}", j + 1),
                Scalar::Num(q),
            );
        }
        if let Some(m1) = m1_l2 {
            push_directional_shares(m1, d, n1, &u, &mut scalars, &mut mode_scalars, j);
        }
        if let Some((k_el, k_sigma)) = prestress_mats {
            let e_el = quad_energy_csr_complex(k_el, &u);
            let e_geom = quad_energy_csr_complex(k_sigma, &u);
            push_prestress_energy_scalars(&mut scalars, &mut mode_scalars, j, e_el, e_geom);
            if let Some(sf) = split_fn {
                let (e_stretch, e_bend) = sf(&u);
                push_prestress_bending_stretching_scalars(
                    &mut scalars,
                    &mut mode_scalars,
                    j,
                    e_el,
                    e_geom,
                    e_stretch,
                    e_bend,
                );
            }
        }
    }
    let mut log = Vec::new();
    if let Some(prefix) = note_prefix {
        if kdim > 0 {
            log.push(format!(
                "{prefix}, Krylov dimension {kdim}{}",
                if converged { "" } else { " (not fully converged)" }
            ));
        } else {
            log.push(format!("{prefix}{}", if converged { "" } else { " (not fully converged)" }));
        }
    } else if kdim > 0 {
        log.push(format!("Krylov dimension {kdim}{}", if converged { "" } else { " (not fully converged)" }));
    }
    if unstable_count > 0 {
        scalars.push(("unstable_modes".into(), Scalar::Num(unstable_count as f64)));
        log.push(format!("WARNING: {unstable_count} amplifying mode(s) detected (Im f < -1e-9 Re f)"));
    }
    let mut diag = crate::diag::SmsDiag::new(solver_kind);
    diag.record_mode_residuals(solver_kind, sorted_res, converged, Some(restarts));
    if let Some(vm_max) = prestress_vm {
        scalars.push(("max prestress von Mises (Pa)".into(), Scalar::Num(vm_max)));
        let max_re = freqs_hz.iter().map(|f| f.re.abs()).fold(0.0_f64, f64::max).max(1.0);
        let buckled = freqs_hz.iter().filter(|f| f.re <= 1e-6 * max_re).count();
        if buckled > 0 {
            let msg = format!(
                "prestressed buckling detected: {buckled} mode(s) with non-positive frequency (reported at f <= 0 Hz)"
            );
            scalars.push(("buckled_modes".into(), Scalar::Num(buckled as f64)));
            diag.push_warning("prestressed_buckling", nyx_physics::DiagnosticSeverity::Warning, &msg);
            log.push(msg);
        }
    }
    scalars.push(crate::pml::sms_field_frame(d, Vec::new()).scalar());
    let (diagnostics, error_budget) = diag.finish();
    SolveResult {
        physics: "sms".into(),
        study: "eigenfrequency".into(),
        order: order as u8,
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
    }
}

#[allow(clippy::too_many_arguments)]
fn solve_damped_eigenfrequency_simplex(
    mesh: &Discretisation,
    spec: &Problem,
    st: &Setup,
    k_re: &Csr,
    m: &Csr,
    rho_cells: &[f64],
    lrb_labels: &[i32],
    eta_s: &[f64],
    eta6_raw: &[M6],
    n_modes: usize,
    f_search: f64,
    prestress_vm: Option<f64>,
    m1_l2: Option<&Csr>,
    prestress_mats: Option<(&Csr, &Csr)>,
    t0: Instant,
) -> Result<SolveResult, String> {
    let (d, n1) = (st.d, st.n1);
    let n = d * n1;
    let free = free_dofs(n, &st.fixed);
    if n_modes < 1 || n_modes + 1 >= free.len() {
        return Err("number of modes must be between 1 and the number of free dofs".into());
    }
    let n_ask =
        if spec.min_freq_hz > 0.0 { (n_modes + 6).min(free.len().saturating_sub(1)).max(n_modes) } else { n_modes };
    let k_complex_raw =
        structural_loss_k_complex_simplex(mesh, &st.c6, eta_s, spec.order, spec.plane, spec.thickness, k_re);
    let k_complex = rotate_ccsr_blocks(&k_complex_raw, n1, d, &st.rotations);
    let m_rot = if st.rotations.is_empty() {
        std::borrow::Cow::Borrowed(m)
    } else {
        std::borrow::Cow::Owned(rotate_csr_blocks(m, n1, d, &st.rotations))
    };
    let kf = k_complex.submatrix(&free, &free);
    let mf = m_rot.submatrix(&free, &free).to_complex();
    let split_cache = prestress_mats
        .is_some()
        .then(|| BendingSplitCache::from_simplex(mesh, &st.c6, spec.plane, spec.thickness, &spec.inactive));
    let split_cb = |u: &[C]| -> (f64, f64) {
        let u_re: Vec<f64> = u.iter().map(|z| z.re).collect();
        let u_im: Vec<f64> = u.iter().map(|z| z.im).collect();
        split_cache.as_ref().map_or((0.0, 0.0), |sc| {
            sc.eval_simplex(mesh, spec.order, &st.c6, spec.plane, spec.thickness, &u_re, Some(&u_im))
        })
    };
    let split_ref: Option<&dyn Fn(&[C]) -> (f64, f64)> =
        split_cache.as_ref().map(|_| &split_cb as &dyn Fn(&[C]) -> (f64, f64));
    let has_visc = has_any_viscosity(eta6_raw);
    let intrinsic_note = if lrb_labels.is_empty() && (has_any_loss(eta_s) || has_visc) {
        Some(" (intrinsic material loss_factor/cryo_qm_floor or viscosity active; set damping='off' to omit)")
    } else {
        None
    };
    if !lrb_labels.is_empty() || has_visc {
        let mut cfull = if lrb_labels.is_empty() {
            Csr::zeros(n, n)
        } else {
            crate::lrb::damping_matrix(mesh, &st.c6, rho_cells, lrb_labels, spec.order, d)
        };
        if has_visc {
            let eta6: Vec<M6> = eta6_raw.iter().map(|e| femcore::section::plane_stiffness(e, d)).collect();
            let c_visc = assemble_solid(mesh, &eta6, spec.order, spec.plane, spec.thickness);
            cfull = if cfull.nnz() == 0 { c_visc } else { cfull.add_scaled(&c_visc, 1.0) };
        }
        let cfull_rot = rotate_csr_blocks(&cfull, n1, d, &st.rotations);
        let cf = cfull_rot.submatrix(&free, &free).to_complex();
        let q = solve_qep_normalized(&kf, &cf, &mf, f_search, n_ask, 1e-10)?;
        let mut items: Vec<(C, usize)> = q
            .omegas
            .iter()
            .enumerate()
            .map(|(i, w)| (*w / (2.0 * std::f64::consts::PI), i))
            .filter(|(f, _)| spec.min_freq_hz <= 0.0 || f.re >= spec.min_freq_hz)
            .collect();
        sort_and_truncate_by_shift(&mut items, n_modes, f_search, |x| x.0.re);
        if items.is_empty() {
            return Err(format!(
                "no eigenfrequencies >= min_freq_hz = {} Hz converged near the shift",
                spec.min_freq_hz
            ));
        }
        let (mut freqs, mut vecs, mut residuals) =
            (Vec::with_capacity(items.len()), Vec::with_capacity(items.len()), Vec::with_capacity(items.len()));
        for (f, i) in items {
            freqs.push(f);
            vecs.push(q.vectors[i].clone());
            residuals.push(q.residuals[i]);
        }
        let q_converged = effective_converged(q.converged, &residuals, n_modes);
        let note = format!("quadratic damped eigenproblem of size {}{}", 2 * free.len(), intrinsic_note.unwrap_or(""));
        return Ok(build_damped_eigen_result_ex(
            spec.order,
            d,
            n,
            &free,
            &freqs,
            &vecs,
            &residuals,
            "shift_invert_qep",
            q_converged,
            q.dim,
            q.restarts,
            Some(&note),
            prestress_vm,
            m1_l2,
            prestress_mats,
            &st.rotations,
            split_ref,
            t0,
            |u| {
                let (flds, cells) = complex_mode_fields(mesh, spec.order, u);
                (flds, cell_fields_of(&cells))
            },
        ));
    }
    let sigma = if f_search > 0.0 {
        (2.0 * std::f64::consts::PI * f_search).powi(2)
    } else {
        crate::diag::zero_search_shift(&kf, &mf)
    };
    let use_mixed_fp32 = spec.eigen_solver == "mixed_fp32";
    let pairs = if use_mixed_fp32 {
        eigs_complex_projected_mixed(&kf, &mf, c(sigma, 0.0), n_ask, 1e-9, None)?
    } else {
        eigs_complex(&kf, &mf, c(sigma, 0.0), n_ask, 1e-9, 400)?
    };
    let rg_res = crate::diag::rigal_gaches_complex_residuals(&kf, &mf, &pairs.values, &pairs.vectors);
    let mut items = Vec::with_capacity(pairs.values.len());
    for (i, &l) in pairs.values.iter().enumerate() {
        let r = rg_res.get(i).copied().unwrap_or(0.0);
        if r >= 1e-6 {
            continue;
        }
        let mut f = l.sqrt() / (2.0 * std::f64::consts::PI);
        if f.re < 0.0 {
            f = -f;
        }
        if spec.min_freq_hz > 0.0 && f.re < spec.min_freq_hz {
            continue;
        }
        items.push((f, pairs.vectors[i].clone(), r));
    }
    sort_and_truncate_by_shift(&mut items, n_modes, f_search, |x| x.0.re);
    if items.is_empty() {
        return Err("no eigenfrequencies converged near the shift".into());
    }
    let (mut freqs, mut vecs, mut res) =
        (Vec::with_capacity(items.len()), Vec::with_capacity(items.len()), Vec::with_capacity(items.len()));
    for (f, v, r) in items {
        freqs.push(f);
        vecs.push(v);
        res.push(r);
    }
    let converged = effective_converged(pairs.converged, &res, n_modes);
    Ok(build_damped_eigen_result_ex(
        spec.order,
        d,
        n,
        &free,
        &freqs,
        &vecs,
        &res,
        if use_mixed_fp32 { "mixed_fp32_complex" } else { "shift_invert_complex" },
        converged,
        pairs.dim,
        pairs.restarts,
        intrinsic_note.map(|s| s.trim()),
        prestress_vm,
        m1_l2,
        prestress_mats,
        &st.rotations,
        split_ref,
        t0,
        |u| {
            let (flds, cells) = complex_mode_fields(mesh, spec.order, u);
            (flds, cell_fields_of(&cells))
        },
    ))
}

#[allow(clippy::too_many_arguments)]
fn solve_damped_eigenfrequency_mixed(
    raw_mesh: &Mesh,
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
    st: &Setup,
    k_re: &Csr,
    m: &Csr,
    rho_cells: &[f64],
    lrb_labels: &[i32],
    eta_s: &[f64],
    eta6_raw: &[M6],
    n_modes: usize,
    f_search: f64,
    prestress_vm: Option<f64>,
    m1_l2: Option<&Csr>,
    prestress_mats: Option<(&Csr, &Csr)>,
    t0: Instant,
) -> Result<SolveResult, String> {
    let d = mixed.dim;
    let n1 = dof_map.n_dofs;
    let n = d * n1;
    let free = free_dofs(n, &st.fixed);
    if n_modes < 1 || n_modes + 1 >= free.len() {
        return Err("number of modes must be between 1 and the number of free dofs".into());
    }
    let n_ask =
        if spec.min_freq_hz > 0.0 { (n_modes + 6).min(free.len().saturating_sub(1)).max(n_modes) } else { n_modes };
    let k_complex_raw = structural_loss_k_complex_mixed(
        mixed,
        dof_map,
        &st.c6,
        eta_s,
        spec.plane,
        spec.thickness,
        &spec.inactive,
        k_re,
    );
    let k_complex = rotate_ccsr_blocks(&k_complex_raw, n1, d, &st.rotations);
    let m_rot = if st.rotations.is_empty() {
        std::borrow::Cow::Borrowed(m)
    } else {
        std::borrow::Cow::Owned(rotate_csr_blocks(m, n1, d, &st.rotations))
    };
    let kf = k_complex.submatrix(&free, &free);
    let mf = m_rot.submatrix(&free, &free).to_complex();
    let split_cache = prestress_mats
        .is_some()
        .then(|| BendingSplitCache::from_mixed(mixed, &st.c6, spec.plane, spec.thickness, &spec.inactive));
    let split_cb = |u: &[C]| -> (f64, f64) {
        let u_re: Vec<f64> = u.iter().map(|z| z.re).collect();
        let u_im: Vec<f64> = u.iter().map(|z| z.im).collect();
        split_cache.as_ref().map_or((0.0, 0.0), |sc| {
            sc.eval_mixed(mixed, dof_map, &st.c6, spec.plane, spec.thickness, &u_re, Some(&u_im))
        })
    };
    let split_ref: Option<&dyn Fn(&[C]) -> (f64, f64)> =
        split_cache.as_ref().map(|_| &split_cb as &dyn Fn(&[C]) -> (f64, f64));
    let has_visc = has_any_viscosity(eta6_raw);
    let intrinsic_note = if lrb_labels.is_empty() && (has_any_loss(eta_s) || has_visc) {
        Some(" (intrinsic material loss_factor/cryo_qm_floor or viscosity active; set damping='off' to omit)")
    } else {
        None
    };
    let thk = if d == 2 { spec.thickness } else { 1.0 };
    if !lrb_labels.is_empty() || has_visc {
        let mut cfull = if lrb_labels.is_empty() {
            Csr::zeros(n, n)
        } else {
            crate::lrb::damping_matrix_mixed(mixed, dof_map, &st.c6, rho_cells, lrb_labels, d, thk)
        };
        if has_visc {
            let eta6: Vec<M6> = eta6_raw.iter().map(|e| femcore::section::plane_stiffness(e, d)).collect();
            let c_visc =
                assemble_solid_mixed_inactive(mixed, dof_map, &eta6, spec.plane, spec.thickness, &spec.inactive);
            cfull = if cfull.nnz() == 0 { c_visc } else { cfull.add_scaled(&c_visc, 1.0) };
        }
        let cfull_rot = rotate_csr_blocks(&cfull, n1, d, &st.rotations);
        let cf = cfull_rot.submatrix(&free, &free).to_complex();
        let q = solve_qep_normalized(&kf, &cf, &mf, f_search, n_ask, 1e-10)?;
        let mut items: Vec<(C, usize)> = q
            .omegas
            .iter()
            .enumerate()
            .map(|(i, w)| (*w / (2.0 * std::f64::consts::PI), i))
            .filter(|(f, _)| spec.min_freq_hz <= 0.0 || f.re >= spec.min_freq_hz)
            .collect();
        sort_and_truncate_by_shift(&mut items, n_modes, f_search, |x| x.0.re);
        if items.is_empty() {
            return Err(format!(
                "no eigenfrequencies >= min_freq_hz = {} Hz converged near the shift",
                spec.min_freq_hz
            ));
        }
        let (mut freqs, mut vecs, mut residuals) =
            (Vec::with_capacity(items.len()), Vec::with_capacity(items.len()), Vec::with_capacity(items.len()));
        for (f, i) in items {
            freqs.push(f);
            vecs.push(q.vectors[i].clone());
            residuals.push(q.residuals[i]);
        }
        let q_converged = effective_converged(q.converged, &residuals, n_modes);
        let note = format!("quadratic damped eigenproblem of size {}{}", 2 * free.len(), intrinsic_note.unwrap_or(""));
        return Ok(build_damped_eigen_result_ex(
            spec.order,
            d,
            n,
            &free,
            &freqs,
            &vecs,
            &residuals,
            "shift_invert_qep",
            q_converged,
            q.dim,
            q.restarts,
            Some(&note),
            prestress_vm,
            m1_l2,
            prestress_mats,
            &st.rotations,
            split_ref,
            t0,
            |u| complex_mode_fields_mixed(mixed, dof_map, spec.order, u),
        ));
    }
    let sigma = if f_search > 0.0 {
        (2.0 * std::f64::consts::PI * f_search).powi(2)
    } else {
        crate::diag::zero_search_shift(&kf, &mf)
    };
    let use_mixed_fp32 = spec.eigen_solver == "mixed_fp32";
    let pairs = if use_mixed_fp32 {
        eigs_complex_projected_mixed(&kf, &mf, c(sigma, 0.0), n_ask, 1e-9, None)?
    } else {
        eigs_complex(&kf, &mf, c(sigma, 0.0), n_ask, 1e-9, 400)?
    };
    let rg_res = crate::diag::rigal_gaches_complex_residuals(&kf, &mf, &pairs.values, &pairs.vectors);
    let mut items = Vec::with_capacity(pairs.values.len());
    for (i, &l) in pairs.values.iter().enumerate() {
        let r = rg_res.get(i).copied().unwrap_or(0.0);
        if r >= 1e-6 {
            continue;
        }
        let mut f = l.sqrt() / (2.0 * std::f64::consts::PI);
        if f.re < 0.0 {
            f = -f;
        }
        if spec.min_freq_hz > 0.0 && f.re < spec.min_freq_hz {
            continue;
        }
        items.push((f, pairs.vectors[i].clone(), r));
    }
    sort_and_truncate_by_shift(&mut items, n_modes, f_search, |x| x.0.re);
    if items.is_empty() {
        return Err("no eigenfrequencies converged near the shift".into());
    }
    let (mut freqs, mut vecs, mut res) =
        (Vec::with_capacity(items.len()), Vec::with_capacity(items.len()), Vec::with_capacity(items.len()));
    for (f, v, r) in items {
        freqs.push(f);
        vecs.push(v);
        res.push(r);
    }
    let _ = raw_mesh;
    let converged = effective_converged(pairs.converged, &res, n_modes);
    Ok(build_damped_eigen_result_ex(
        spec.order,
        d,
        n,
        &free,
        &freqs,
        &vecs,
        &res,
        if use_mixed_fp32 { "mixed_fp32_complex" } else { "shift_invert_complex" },
        converged,
        pairs.dim,
        pairs.restarts,
        intrinsic_note.map(|s| s.trim()),
        prestress_vm,
        m1_l2,
        prestress_mats,
        &st.rotations,
        split_ref,
        t0,
        |u| complex_mode_fields_mixed(mixed, dof_map, spec.order, u),
    ))
}

#[inline]
fn accum_waveguide_geo_stiff_qp(
    nv: &[f64],
    grad_shape: &[f64],
    nloc: usize,
    q_wv: f64,
    sig_3d_xzy: &M3,
    w_eff: f64,
    k1_e: &mut [C],
) {
    let iq = c(0.0, q_wv);
    for a in 0..nloc {
        let ga_x = c(grad_shape[a * 2], 0.0);
        let ga_z = c(grad_shape[a * 2 + 1], 0.0);
        let ga_yh = iq * nv[a];
        let row0 = ga_x * sig_3d_xzy[0][0] + ga_z * sig_3d_xzy[1][0] + ga_yh * sig_3d_xzy[2][0];
        let row1 = ga_x * sig_3d_xzy[0][1] + ga_z * sig_3d_xzy[1][1] + ga_yh * sig_3d_xzy[2][1];
        let row2 = ga_x * sig_3d_xzy[0][2] + ga_z * sig_3d_xzy[1][2] + ga_yh * sig_3d_xzy[2][2];
        for b in 0..nloc {
            let gb_x = c(grad_shape[b * 2], 0.0);
            let gb_z = c(grad_shape[b * 2 + 1], 0.0);
            let gb_y = -iq * nv[b];
            k1_e[a * nloc + b] += (row0 * gb_x + row1 * gb_z + row2 * gb_y) * w_eff;
        }
    }
}

/// Collects all domain boundary labels configured with a `low_reflecting` BC.
pub(crate) fn collect_lrb_labels(spec: &Problem) -> Vec<i32> {
    spec.bcs.iter().filter(|b| matches!(b.kind, BcKind::LowReflecting)).flat_map(|b| b.labels.iter().copied()).collect()
}

/// Treats eigenmodes as converged when at least `wanted` kept modes satisfy Rigal-Gaches `<= 1e-10`.
pub(crate) fn effective_converged(raw_converged: bool, residuals: &[f64], wanted: usize) -> bool {
    raw_converged
        || (residuals.len() >= wanted
            && !residuals.is_empty()
            && residuals.iter().all(|&r| r.is_finite() && r <= 1e-10))
}

/// Clones `spec` into an unstressed static problem with PML materials and BCs stripped for prestress equilibrium.
pub(crate) fn prestress_static_spec(spec: &Problem, study: Study) -> Problem {
    let mut s = spec.clone();
    s.study = study;
    s.prestress = false;
    s.materials.pml.clear();
    s.bcs.retain(|b| !matches!(b.kind, BcKind::LowReflecting));
    s
}

/// Inserts zero Dirichlet constraints across `0..comps` components for `extra_nodes`, keeping `(fixed, vals)` sorted.
pub(crate) fn merge_zero_fixed_nodes(
    fixed: &mut Vec<usize>,
    vals: &mut Vec<f64>,
    extra_nodes: &[usize],
    comps: usize,
    n1: usize,
) {
    if extra_nodes.is_empty() {
        return;
    }
    let mut map: BTreeMap<usize, f64> = fixed.iter().copied().zip(vals.iter().copied()).collect();
    for &node in extra_nodes {
        for comp in 0..comps {
            map.entry(comp * n1 + node).or_insert(0.0);
        }
    }
    fixed.clear();
    vals.clear();
    for (dof, v) in map {
        fixed.push(dof);
        vals.push(v);
    }
}

/// Computes the 2D static prestress state and assembles the 3-component Hermitian waveguide
/// geometric stiffness matrix `K_sigma` (`3*n1 x 3*n1`) for displacement `u(x, z) exp(-i q y)`.
pub(crate) fn assemble_waveguide_prestress_simplex(
    mesh: &Discretisation,
    spec: &Problem,
    q_wv: f64,
    pml_cells: &[bool],
    pml_clamped: &[usize],
) -> Result<(CCsr, f64), String> {
    if mesh.dim != 2 {
        return Err("waveguide prestress requires a 2D mesh".into());
    }
    let order = spec.order;
    let static_spec = prestress_static_spec(spec, Study::Static);
    let mut st = setup_with_source::<2, UniformSource>(mesh, &static_spec, &UniformSource)?;
    let n1 = st.n1;
    let inactive_untouched: BTreeSet<usize> =
        untouched_dofs(mesh, order, 2, &static_spec.inactive).into_iter().collect();
    merge_zero_fixed_nodes(&mut st.fixed, &mut st.vals, pml_clamped, 2, n1);
    let has_active_fixed = st.fixed.iter().any(|d| !inactive_untouched.contains(d));
    let thk = spec.thickness;
    let k_stat = assemble_solid(mesh, &st.c6, order, spec.plane, thk);
    let sigma_res: Vec<M3> = spec
        .materials
        .cell_tensor_skipping(mesh, TensorKind::ResidualStress, Some(0.0), &static_spec.inactive)?
        .iter()
        .map(|s| femcore::section::plane_tensor(s, 2))
        .collect();
    let has_load = static_spec.bcs.iter().any(|b| b.kind.is_load());
    let has_thermal = spec.thermal.is_some();
    let has_nonzero_dirichlet = st.vals.iter().any(|&v| v != 0.0);
    let has_res = sigma_res.iter().any(|m| m.iter().flatten().any(|&v| v != 0.0));
    let (u0, thermal0) = if has_load || has_thermal || has_nonzero_dirichlet || (has_res && has_active_fixed) {
        let mut asm0 =
            assemble_static_with_source::<2, UniformSource>(mesh, &static_spec, &st, k_stat, &UniformSource)?;
        if has_res {
            let f_res = residual_stress_load(mesh, &sigma_res, order, thk, &spec.inactive);
            asm0.f.iter_mut().zip(&f_res).for_each(|(a, b)| *a += b);
        }
        let mut direct_spec = static_spec.clone();
        direct_spec.solver = LinearSolver::Direct;
        let (u0, _, _) = solve_static_checked(mesh, &direct_spec, &st, &asm0)?;
        (u0, asm0.thermal)
    } else {
        (vec![0.0; 2 * n1], None)
    };

    let deg = if order == 1 { 2 } else { 2 * order + 2 };
    let re = RefElement::new(2, order, deg);
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let mut coo = CCoo::new(3 * n1, 3 * n1);
    let mut dofs = Vec::new();
    let mut comp_dofs = Vec::with_capacity(nloc);
    let mut grad = vec![0.0; nloc * 2];
    let mut grad_u = vec![0.0; 4];
    let mut k1_e = vec![c(0.0, 0.0); nloc * nloc];
    let mut max_vm = 0.0_f64;

    for ci in 0..mesh.n_cells() {
        if spec.inactive.contains(&mesh.cell_labels[ci]) || pml_cells.get(ci).copied().unwrap_or(false) {
            continue;
        }
        k1_e.fill(c(0.0, 0.0));
        mesh.cell_dofs(ci, order, &mut dofs);
        let dm = (spec.plane == Plane::Stress).then(|| d_matrix(&st.c6[ci], 2, Plane::Stress));
        for q in 0..re.w.len() {
            shape_gradients(&re, &geo, ci, q, &mut grad);
            eval_grad_u_qp(&u0, n1, &dofs, &grad, 2, &mut grad_u);
            let eth = match &thermal0 {
                Some(th) => {
                    let tq: f64 = (0..nloc).map(|a| re.n[q][a] * th.t[dofs[a]]).sum();
                    thermal_strain(&th.alpha[ci], tq - th.tref)
                }
                None => [0.0; 6],
            };
            let (s, _, vm) = cauchy_stress_at_qp(&grad_u, 2, &st.c6[ci], dm.as_deref(), &eth, &sigma_res[ci]);
            max_vm = max_vm.max(vm);
            let sig_xzy = [[s[0], s[3], s[5]], [s[3], s[1], s[4]], [s[5], s[4], s[2]]];
            accum_waveguide_geo_stiff_qp(&re.n[q], &grad, nloc, q_wv, &sig_xzy, re.w[q] * geo.vol[ci], &mut k1_e);
        }
        for comp in 0..3 {
            comp_dofs.clear();
            comp_dofs.extend(dofs.iter().map(|&d| d + comp * n1));
            coo.push_block(&comp_dofs, &comp_dofs, &k1_e);
        }
    }
    Ok((coo.to_csr(), max_vm))
}

/// Mixed-mesh 2D static prestress solve and 3-component Hermitian waveguide geometric stiffness `K_sigma`.
pub(crate) fn assemble_waveguide_prestress_mixed(
    raw_mesh: &Mesh,
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
    q_wv: f64,
    pml_cells: &[bool],
    pml_clamped: &[usize],
) -> Result<(CCsr, f64), String> {
    if mixed.dim != 2 {
        return Err("waveguide prestress requires a 2D mesh".into());
    }
    let order = spec.order;
    let static_spec = prestress_static_spec(spec, Study::Static);
    let ie_domains = ResolvedIeDomains::default();
    let mut st =
        setup_mixed_with_source::<2, UniformSource>(mixed, dof_map, &static_spec, &ie_domains, &UniformSource)?;
    let n1 = st.n1;
    let inactive_untouched: BTreeSet<usize> =
        mixed_untouched_dofs(mixed, dof_map, 2, &static_spec.inactive).into_iter().collect();
    merge_zero_fixed_nodes(&mut st.fixed, &mut st.vals, pml_clamped, 2, n1);
    let has_active_fixed = st.fixed.iter().any(|d| !inactive_untouched.contains(d));
    let thk = spec.thickness;
    let k_stat =
        assemble_solid_mixed_with_ie(mixed, dof_map, &st.c6, spec.plane, thk, &ie_domains, &static_spec.inactive);
    let sigma_res: Vec<M3> = spec
        .materials
        .cell_tensor_skipping_labels(&mixed.cell_labels, TensorKind::ResidualStress, Some(0.0), &static_spec.inactive)?
        .iter()
        .map(|s| femcore::section::plane_tensor(s, 2))
        .collect();
    let has_load = static_spec.bcs.iter().any(|b| b.kind.is_load());
    let has_thermal = spec.thermal.is_some();
    let has_nonzero_dirichlet = st.vals.iter().any(|&v| v != 0.0);
    let has_res = sigma_res.iter().any(|m| m.iter().flatten().any(|&v| v != 0.0));
    let (u0, thermal0) = if has_load || has_thermal || has_nonzero_dirichlet || (has_res && has_active_fixed) {
        let _ = raw_mesh;
        let mut asm0 = assemble_static_mixed_with_source::<2, UniformSource>(
            mixed,
            dof_map,
            &static_spec,
            &st,
            &ie_domains,
            k_stat,
            &UniformSource,
        )?;
        if has_res {
            let f_res = residual_stress_load_mixed(mixed, dof_map, &sigma_res, thk, &spec.inactive);
            asm0.f.iter_mut().zip(&f_res).for_each(|(a, b)| *a += b);
        }
        let mut direct_spec = static_spec.clone();
        direct_spec.solver = LinearSolver::Direct;
        let (u0, _, _) = solve_static_mixed(mixed, dof_map, &direct_spec, &st, &ie_domains, &asm0)?;
        (u0, asm0.thermal)
    } else {
        (vec![0.0; 2 * n1], None)
    };

    let space = dof_map.space;
    let mut coo = CCoo::new(3 * n1, 3 * n1);
    let (mut vals, mut dxi, mut sn, mut sdn) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut grad = Vec::new();
    let mut grad_u = vec![0.0; 4];
    let mut k1_e = Vec::new();
    let mut comp_dofs = Vec::new();
    let mut max_vm = 0.0_f64;

    for ci in 0..mixed.n_cells() {
        if spec.inactive.contains(&mixed.cell_labels[ci]) || pml_cells.get(ci).copied().unwrap_or(false) {
            continue;
        }
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let deg = if iso.curved { 2 * order + 4 } else { 2 * order + 2 };
        let rule = quad_rule_mixed(ct, deg);
        let cdofs = dof_map.cell_dofs(ci);
        let nloc = cdofs.len();
        let dm = (spec.plane == Plane::Stress).then(|| d_matrix(&st.c6[ci], 2, Plane::Stress));
        grad.resize(nloc * 2, 0.0);
        k1_e.clear();
        k1_e.resize(nloc * nloc, c(0.0, 0.0));
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            for a in 0..nloc {
                let gp = jg.map_grad(dxi[a]);
                grad[a * 2] = gp[0];
                grad[a * 2 + 1] = gp[1];
            }
            eval_grad_u_qp(&u0, n1, cdofs, &grad, 2, &mut grad_u);
            let eth = match &thermal0 {
                Some(th) => {
                    let tq: f64 = (0..nloc).map(|a| vals[a] * th.t[cdofs[a]]).sum();
                    thermal_strain(&th.alpha[ci], tq - th.tref)
                }
                None => [0.0; 6],
            };
            let (s, _, vm) = cauchy_stress_at_qp(&grad_u, 2, &st.c6[ci], dm.as_deref(), &eth, &sigma_res[ci]);
            max_vm = max_vm.max(vm);
            let sig_xzy = [[s[0], s[3], s[5]], [s[3], s[1], s[4]], [s[5], s[4], s[2]]];
            accum_waveguide_geo_stiff_qp(&vals, &grad, nloc, q_wv, &sig_xzy, wq * jg.det.abs(), &mut k1_e);
        }
        for comp in 0..3 {
            comp_dofs.clear();
            comp_dofs.extend(cdofs.iter().map(|&d| d + comp * n1));
            coo.push_block(&comp_dofs, &comp_dofs, &k1_e);
        }
    }
    Ok((coo.to_csr(), max_vm))
}

pub(crate) fn mixed_cell_rho(
    materials: &Materials,
    mixed: &MixedDiscretisation,
    inactive: &[i32],
) -> Result<Vec<f64>, String> {
    let mut by_domain = BTreeMap::new();
    for d in mixed_domain_labels(mixed) {
        let v = if inactive.contains(&d) {
            0.0
        } else {
            materials.get(d, "rho").ok_or_else(|| format!("domain {d} has no value for 'rho'"))?
        };
        by_domain.insert(d, v);
    }
    Ok(mixed.cell_labels.iter().map(|l| by_domain[l]).collect())
}

pub(crate) fn mixed_cell_tensor(
    materials: &Materials,
    mixed: &MixedDiscretisation,
    kind: TensorKind,
    fallback: Option<f64>,
) -> Result<Vec<M3>, String> {
    let (scalar_name, pick): (&str, fn(&material::Anisotropy) -> Option<&material::Tensor>) = match kind {
        TensorKind::Conductivity => ("k", |a| a.conductivity.as_ref()),
        TensorKind::Permittivity => ("eps_r", |a| a.permittivity.as_ref()),
        TensorKind::PermittivityIm => ("eps_r_im", |a| a.permittivity_im.as_ref()),
        TensorKind::Permeability => ("mu_r", |a| a.permeability.as_ref()),
        TensorKind::PermeabilityIm => ("mu_r_im", |a| a.permeability_im.as_ref()),
        TensorKind::Expansion => ("alpha", |a| a.expansion.as_ref()),
        TensorKind::ResidualStress => ("residual_stress", |a| a.residual_stress.as_ref()),
    };
    let mut by_domain: BTreeMap<i32, M3> = BTreeMap::new();
    for d in mixed_domain_labels(mixed) {
        let t = match materials.aniso.get(&d).and_then(pick) {
            Some(t) => material::tensor_global(t, materials.aniso[&d].euler_deg),
            None => {
                let v = materials
                    .get(d, scalar_name)
                    .or(fallback)
                    .ok_or_else(|| format!("domain {d} has no value for '{scalar_name}'"))?;
                material::iso_tensor(v)
            }
        };
        by_domain.insert(d, t);
    }
    Ok(mixed.cell_labels.iter().map(|l| by_domain[l]).collect())
}

pub(crate) fn mixed_untouched_dofs(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    ncomp: usize,
    inactive: &[i32],
) -> Vec<usize> {
    if inactive.is_empty() {
        return Vec::new();
    }
    let n1 = dof_map.n_dofs;
    let mut used = vec![false; n1];
    for c in 0..mixed.n_cells() {
        if !inactive.contains(&mixed.cell_labels[c]) {
            for &d in dof_map.cell_dofs(c) {
                used[d] = true;
            }
        }
    }
    let mut out = Vec::new();
    for k in 0..ncomp {
        out.extend((0..n1).filter(|&d| !used[d]).map(|d| d + k * n1));
    }
    out
}

/// Indices of the in-plane components (xx, zz, xz) in the solver's Voigt order on a cross-section.
const INPLANE: [usize; 3] = [0, 1, 3];

/// Constitutive matrix, row-major `ns x ns` (ns = 3 in 2D, 6 in 3D).
pub(crate) fn d_matrix(c: &M6, dim: usize, plane: Plane) -> Vec<f64> {
    if dim == 3 {
        return c.iter().flat_map(|r| r.iter().copied()).collect();
    }
    let mut d = vec![0.0; 9];
    for (a, &i) in INPLANE.iter().enumerate() {
        for (b, &j) in INPLANE.iter().enumerate() {
            d[a * 3 + b] = match plane {
                Plane::Strain | Plane::Generalized => c[i][j],
                Plane::Stress => {
                    if c[2][2].abs() <= 1e-30 {
                        0.0
                    } else {
                        c[i][j] - c[i][2] * c[2][j] / c[2][2]
                    }
                }
            };
        }
    }
    d
}

/// Thermal strain vector (solver Voigt order, engineering shear) for expansion tensor `a` and
/// temperature rise `dt`.
pub(crate) fn thermal_strain(a: &M3, dt: f64) -> [f64; 6] {
    [a[0][0] * dt, a[1][1] * dt, a[2][2] * dt, 2.0 * a[0][1] * dt, 2.0 * a[1][2] * dt, 2.0 * a[0][2] * dt]
}

/// The stress (in the components that load the model: all six in 3D, xx, yy, xy in 2D) that the
/// thermal strain `eth` would produce if the body were fully constrained.
fn thermal_stress(c: &M6, dim: usize, plane: Plane, eth: &[f64; 6]) -> Vec<f64> {
    if dim == 3 {
        return (0..6).map(|i| (0..6).map(|j| c[i][j] * eth[j]).sum()).collect();
    }
    match plane {
        Plane::Strain | Plane::Generalized => INPLANE.iter().map(|&i| (0..6).map(|j| c[i][j] * eth[j]).sum()).collect(),
        Plane::Stress => {
            let d = d_matrix(c, 2, Plane::Stress);
            (0..3).map(|a| (0..3).map(|b| d[a * 3 + b] * eth[INPLANE[b]]).sum()).collect()
        }
    }
}

/// Strain-displacement matrix `B[s * (d*nloc) + comp*nloc + a]` from shape gradients `grad[a*d + k]`.
pub(crate) fn b_matrix(grad: &[f64], nloc: usize, d: usize, b: &mut [f64]) {
    let ns = if d == 2 { 3 } else { 6 };
    b[..ns * d * nloc].iter_mut().for_each(|x| *x = 0.0);
    let nd = d * nloc;
    for k in 0..d {
        for a in 0..nloc {
            b[k * nd + k * nloc + a] = grad[a * d + k];
        }
    }
    let shear: &[(usize, usize)] = if d == 2 { &[(0, 1)] } else { &[(0, 1), (1, 2), (0, 2)] };
    for (r, &(p, q)) in shear.iter().enumerate() {
        let row = (d + r) * nd;
        for a in 0..nloc {
            b[row + p * nloc + a] = grad[a * d + q];
            b[row + q * nloc + a] = grad[a * d + p];
        }
    }
}

pub(crate) fn dof_layout(
    mesh: &Discretisation,
    order: usize,
    c: usize,
    scratch: &mut Vec<usize>,
    full: &mut Vec<usize>,
) {
    let n1 = mesh.n_dofs(order);
    mesh.cell_dofs(c, order, scratch);
    full.clear();
    for k in 0..mesh.dim {
        full.extend(scratch.iter().map(|&d| d + k * n1));
    }
}

/// Resolves a compact per-domain plane-stiffness table (`M6`) without per-cell expansion.
pub(crate) fn domain_plane_stiffness_table(
    materials: &Materials,
    cell_labels: &[i32],
    dim: usize,
    skip: &[i32],
) -> Result<DomainTable<M6>, String> {
    Ok(materials.domain_stiffness(cell_labels, skip)?.map(|c| femcore::section::plane_stiffness(c, dim)))
}

/// Resolves a compact per-domain density table (`rho`) without per-cell expansion.
pub(crate) fn domain_rho_table(
    materials: &Materials,
    cell_labels: &[i32],
    inactive: &[i32],
) -> Result<DomainTable<f64>, String> {
    DomainTable::try_from_cell_labels(cell_labels, 0.0, |d| {
        if inactive.contains(&d) {
            Ok(0.0)
        } else {
            materials.get(d, "rho").ok_or_else(|| format!("domain {d} has no value for 'rho'"))
        }
    })
}

/// Fills stack buffer `out[..ns*ns]` with the reduced constitutive matrix (`ns = 3` in 2D, `6` in 3D).
#[inline]
pub(crate) fn d_matrix_into(c: &M6, dim: usize, plane: Plane, out: &mut [f64; 36]) -> usize {
    if dim == 3 {
        for i in 0..6 {
            out[i * 6..i * 6 + 6].copy_from_slice(&c[i]);
        }
        return 6;
    }
    for (a, &i) in INPLANE.iter().enumerate() {
        for (b, &j) in INPLANE.iter().enumerate() {
            out[a * 3 + b] = match plane {
                Plane::Strain | Plane::Generalized => c[i][j],
                Plane::Stress => {
                    if c[2][2].abs() <= 1e-30 {
                        0.0
                    } else {
                        c[i][j] - c[i][2] * c[2][j] / c[2][2]
                    }
                }
            };
        }
    }
    3
}

/// Flattens `nc` per-item DOF lists into `(ptrs, flat_u32, max_nb)` storage for static-pattern assembly.
pub(crate) fn flatten_u32_dofs<F>(nc: usize, mut fill: F) -> (Vec<usize>, Vec<u32>, usize)
where
    F: FnMut(usize, &mut Vec<u32>),
{
    let mut ptrs = Vec::with_capacity(nc + 1);
    ptrs.push(0);
    let mut flat = Vec::new();
    let mut scratch = Vec::new();
    let mut max_nb = 0usize;
    for ci in 0..nc {
        scratch.clear();
        fill(ci, &mut scratch);
        max_nb = max_nb.max(scratch.len());
        flat.extend_from_slice(&scratch);
        ptrs.push(flat.len());
    }
    (ptrs, flat, max_nb)
}

/// Evaluates `eval_cell` over `batch` in up to 16 parallel contiguous sub-slices of `bufs[0..M]`.
pub(crate) fn eval_batch_parallel<T: AlgScalar, const M: usize, S, FInit, FEval>(
    batch: &[usize],
    buf_ptrs: [&[usize]; M],
    bufs: &mut [Vec<T>; M],
    init_scratch: &FInit,
    eval_cell: &FEval,
) where
    S: Send,
    FInit: Fn() -> S + Sync,
    FEval: Fn(usize, &mut [&mut [T]; M], &mut S) + Sync,
{
    let n_items = batch.len();
    if n_items == 0 || M == 0 {
        return;
    }
    for m in 0..M {
        let total = buf_ptrs[m][n_items];
        bufs[m].clear();
        bufs[m].resize(total, T::ZERO);
    }
    let n_eval_chunks = if n_items >= 16 && femcore::par::threads() > 1 { 16.min(n_items) } else { 1 };
    let chunk_items = n_items.div_ceil(n_eval_chunks);
    let mut rest: [&mut [T]; M] = bufs.each_mut().map(Vec::as_mut_slice);
    let mut tasks: Vec<(usize, usize, [&mut [T]; M])> = Vec::with_capacity(n_eval_chunks);
    for c0_rel in (0..n_items).step_by(chunk_items) {
        let c1_rel = (c0_rel + chunk_items).min(n_items);
        let slices: [&mut [T]; M] = std::array::from_fn(|m| {
            let elem_len = buf_ptrs[m][c1_rel] - buf_ptrs[m][c0_rel];
            let whole = std::mem::take(&mut rest[m]);
            let (head, tail) = whole.split_at_mut(elem_len);
            rest[m] = tail;
            head
        });
        tasks.push((c0_rel, c1_rel, slices));
    }
    femcore::par::for_each_mut(&mut tasks[..], n_eval_chunks > 1, |(c0_rel, c1_rel, slices)| {
        let mut s = init_scratch();
        let mut cursor: [&mut [T]; M] = slices.each_mut().map(std::mem::take);
        for rel in *c0_rel..*c1_rel {
            let mut cell_mats: [&mut [T]; M] = std::array::from_fn(|m| {
                let len = buf_ptrs[m][rel + 1] - buf_ptrs[m][rel];
                let whole = std::mem::take(&mut cursor[m]);
                let (head, tail) = whole.split_at_mut(len);
                cursor[m] = tail;
                head
            });
            eval_cell(batch[rel], &mut cell_mats, &mut s);
        }
    });
}

/// Builds `M` same-pattern symmetric CSR matrices via bounded static-pattern parallel scatter
/// (`< 2x` final CSR peak memory, 0-ULP invariant across all `NYX_THREADS`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_static_sym<'a, T: AlgScalar, const M: usize, S, FDofs, FInclude, FInit, FEval>(
    n: usize,
    nc: usize,
    max_nb: usize,
    cell_dofs: FDofs,
    include_cell: FInclude,
    init_scratch: FInit,
    eval_cell: FEval,
) -> [GenericCsr<T>; M]
where
    S: Send,
    FDofs: Fn(usize) -> &'a [u32] + Sync,
    FInclude: Fn(usize) -> bool,
    FInit: Fn() -> S + Sync,
    FEval: Fn(usize, &mut [&mut [T]; M], &mut S) + Sync,
{
    let active: Vec<usize> = (0..nc).filter(|&ci| include_cell(ci)).collect();
    if active.is_empty() || n == 0 || M == 0 {
        return std::array::from_fn(|_| GenericCsr::zeros(n, n));
    }
    let pat = CsrPattern::from_symmetric_indexed(n, n, active.len(), |ai| cell_dofs(active[ai]));
    let bands = CsrRowBands::new(&pat);
    let mut vals: [Vec<T>; M] = std::array::from_fn(|_| vec![T::ZERO; pat.nnz()]);
    let batch_cells = static_batch_cells::<T>(max_nb.max(1), M);
    let mut bufs: [Vec<T>; M] = std::array::from_fn(|_| Vec::new());
    let mut mat_ptrs = Vec::new();
    let mut items = Vec::new();
    let mut scatter_scratch = StaticScatterScratch::default();

    for a0 in (0..active.len()).step_by(batch_cells) {
        let a1 = (a0 + batch_cells).min(active.len());
        let batch = &active[a0..a1];
        mat_ptrs.clear();
        mat_ptrs.reserve(batch.len() + 1);
        mat_ptrs.push(0);
        items.clear();
        items.reserve(batch.len());
        for (rel, &ci) in batch.iter().enumerate() {
            let nb = cell_dofs(ci).len();
            mat_ptrs.push(mat_ptrs.last().unwrap() + nb * nb);
            items.push((ci, rel));
        }
        let ptr_refs: [&[usize]; M] = [&mat_ptrs; M];
        eval_batch_parallel(batch, ptr_refs, &mut bufs, &init_scratch, &eval_cell);
        let mut target_slices: Vec<&mut [T]> = vals.iter_mut().map(Vec::as_mut_slice).collect();
        let mat_refs: Vec<&[T]> = bufs.iter().map(Vec::as_slice).collect();
        scatter_symmetric_batch(
            &pat,
            &bands,
            &mut target_slices,
            &items,
            &cell_dofs,
            &mat_refs,
            &mat_ptrs,
            &mut scatter_scratch,
        );
    }
    drop(bufs);
    drop(scatter_scratch);

    let mut iter = vals.into_iter();
    let mut out_vec = Vec::with_capacity(M);
    for idx in 0..M {
        let v = iter.next().unwrap();
        if idx + 1 < M {
            out_vec.push(GenericCsr::from_shared_pattern(&pat, v, true));
        } else {
            out_vec.push(GenericCsr::from_pattern(pat, v, true));
            break;
        }
    }
    let mut out_iter = out_vec.into_iter();
    std::array::from_fn(|_| out_iter.next().unwrap())
}

/// Stiffness matrix with a (possibly anisotropic) stiffness per cell, accepting [`CellRef<'_, M6>`].
pub(crate) fn assemble_solid_ref(
    mesh: &Discretisation,
    c6: CellRef<'_, M6>,
    order: usize,
    plane: Plane,
    thickness: f64,
) -> Csr {
    let d = mesh.dim;
    let re = RefElement::new(d, order, if order > 1 { 2 * (order - 1) } else { 1 });
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let nd = d * nloc;
    let n1 = mesh.n_dofs(order);
    let n = d * n1;
    let nc = mesh.n_cells();
    let (ptrs, flat, max_nb) = flatten_u32_dofs(nc, |c, out| {
        let mut cdofs = Vec::new();
        mesh.cell_dofs(c, order, &mut cdofs);
        out.reserve(d * cdofs.len());
        for k in 0..d {
            out.extend(cdofs.iter().map(|&gd| u32::try_from(gd + k * n1).expect("solid DOF overflows u32")));
        }
    });
    struct Scratch {
        grad: Vec<f64>,
        b: Vec<f64>,
        db: Vec<f64>,
    }
    let [k] = assemble_static_sym::<f64, 1, _, _, _, _, _>(
        n,
        nc,
        max_nb,
        |c| &flat[ptrs[c]..ptrs[c + 1]],
        |_| true,
        || Scratch { grad: vec![0.0; nloc * d], b: vec![0.0; 6 * nd], db: vec![0.0; 6 * nd] },
        |c, [ke], s| {
            let mut dm = [0.0_f64; 36];
            let ns = d_matrix_into(c6.get_cell(&mesh.cell_labels, c), d, plane, &mut dm);
            for q in 0..re.w.len() {
                shape_gradients(&re, &geo, c, q, &mut s.grad);
                b_matrix(&s.grad, nloc, d, &mut s.b);
                for r in 0..ns {
                    for j in 0..nd {
                        let mut acc = 0.0;
                        for t in 0..ns {
                            acc += dm[r * ns + t] * s.b[t * nd + j];
                        }
                        s.db[r * nd + j] = acc;
                    }
                }
                for i in 0..nd {
                    for j in i..nd {
                        let mut acc = 0.0;
                        for r in 0..ns {
                            acc += s.b[r * nd + i] * s.db[r * nd + j];
                        }
                        ke[i * nd + j] += re.w[q] * acc;
                    }
                }
            }
            let sc = geo.vol[c] * if d == 2 { thickness } else { 1.0 };
            for i in 0..nd {
                ke[i * nd + i] *= sc;
                for j in (i + 1)..nd {
                    let v = ke[i * nd + j] * sc;
                    ke[i * nd + j] = v;
                    ke[j * nd + i] = v;
                }
            }
        },
    );
    k
}

/// Stiffness matrix with a (possibly anisotropic) stiffness per cell.
pub fn assemble_solid(mesh: &Discretisation, c6: &[M6], order: usize, plane: Plane, thickness: f64) -> Csr {
    assemble_solid_ref(mesh, CellRef::Slice(c6), order, plane, thickness)
}

// ------------------------------------------------------------------ Static Infinite Elements (`ResolvedIeDomains`)

#[derive(Clone, Debug)]
pub(crate) struct ResolvedIeDomain {
    pub ie: InfiniteElement,
    pub inner: StaticIeDomain,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct ResolvedIeDomains {
    pub domains: BTreeMap<i32, ResolvedIeDomain>,
    pub diagnostics: Vec<String>,
}

impl ResolvedIeDomains {
    pub(crate) fn from_mixed(mixed: &MixedDiscretisation, spec: &Problem) -> Self {
        if spec.infinite_elements.is_empty() {
            return Self::default();
        }
        let d = mixed.dim;
        let mut dom_verts: BTreeMap<i32, BTreeSet<u32>> = BTreeMap::new();
        for ci in 0..mixed.n_cells() {
            let dom = mixed.cell_labels[ci];
            if spec.infinite_elements.contains_key(&dom) && !spec.inactive.contains(&dom) {
                dom_verts.entry(dom).or_default().extend(mixed.cell(ci).iter().copied());
            }
        }
        let mut domains = BTreeMap::new();
        let mut diagnostics = Vec::new();
        for (&dom, ie) in &spec.infinite_elements {
            if spec.inactive.contains(&dom) || !ie.is_active() {
                continue;
            }
            let Some(vs) = dom_verts.get(&dom) else { continue };
            let pts: Vec<[f64; 3]> =
                vs.iter().map(|&v| femcore::section::wafer_point(mixed.point(v as usize), d)).collect();
            let mut pml = ie.pml.clone();
            infer_ie_curvilinear_extents(&mut pml, &pts, d);
            if !pml.is_active() {
                continue;
            }
            let bounds = if let Some(b) = pml.bounds {
                b
            } else {
                let mut lo = [f64::INFINITY; 3];
                let mut hi = [f64::NEG_INFINITY; 3];
                for p in &pts {
                    for k in 0..3 {
                        lo[k] = lo[k].min(p[k]);
                        hi[k] = hi[k].max(p[k]);
                    }
                }
                (lo, hi)
            };
            let prof_name = match ie.profile {
                IeProfile::Rational => "rational [R_in, R_out) -> [R_in, inf)",
                IeProfile::Exponential => "exponential + outer 1st-order spring Robin",
            };
            diagnostics.push(format!("static infinite element on domain {dom}: {prof_name}"));
            let profile = match ie.profile {
                IeProfile::Rational => StaticIeProfile::Rational,
                IeProfile::Exponential => StaticIeProfile::Exponential,
            };
            let inner = StaticIeDomain {
                profile,
                pml,
                d_pole: ie.pole_dist.unwrap_or(1.0).max(1e-30),
                pole_dist: ie.pole_dist,
                decay: ie.decay,
                center: [0.0; 3],
                bounds,
                clamp_outer: ie.clamp_outer,
            };
            domains.insert(dom, ResolvedIeDomain { ie: ie.clone(), inner });
        }
        Self { domains, diagnostics }
    }

    #[inline]
    pub(crate) fn contains(&self, dom: i32) -> bool {
        self.domains.contains_key(&dom)
    }

    pub(crate) fn has_rational(&self) -> bool {
        self.domains.values().any(|rd| rd.ie.profile == IeProfile::Rational)
    }

    pub(crate) fn has_exponential_robin(&self) -> bool {
        self.domains.values().any(|rd| rd.ie.profile == IeProfile::Exponential && !rd.ie.clamp_outer)
    }

    /// Evaluates the Infinite Element Jacobian inside cell `iso`, using nodal-radius isoparametric
    /// interpolation on uncurved (`!iso.curved`) Spherical/Cylindrical shells so flat polyhedral
    /// outer facets map conformingly to `t = 1` (`R_tilde -> infinity`) without secant gap error.
    pub(crate) fn eval_cell_jacobian(
        &self,
        dom: i32,
        iso: &IsoparametricCell,
        jg: &femcore::fem_mixed::JacobianEval,
        sn: &[f64],
        sdn: &[[f64; 3]],
        dim: usize,
    ) -> IeJacobian {
        let Some(rd) = self.domains.get(&dom) else {
            return IeJacobian::identity();
        };
        rd.inner.eval_cell_jacobian_real(iso, jg, sn, sdn, dim)
    }

    pub(crate) fn eval_jacobian(&self, dom: i32, x_w: [f64; 3], dim: usize) -> IeJacobian {
        let Some(rd) = self.domains.get(&dom) else {
            return IeJacobian::identity();
        };
        rd.inner.eval_jacobian_real(x_w, dim)
    }

    pub(crate) fn outer_clamped_dofs(
        &self,
        mixed: &MixedDiscretisation,
        dof_map: &MixedLagrangeDofMap,
        spec: &Problem,
    ) -> Vec<usize> {
        if self.domains.values().all(|rd| !rd.ie.clamp_outer) {
            return Vec::new();
        }
        let mut protected = BTreeSet::new();
        for bc in &spec.bcs {
            if matches!(bc.kind, BcKind::Fixed { .. } | BcKind::Symmetry { .. } | BcKind::Roller | BcKind::Pinned) {
                protected.extend(bc.labels.iter().copied());
            }
        }
        let d = mixed.dim;
        crate::pml::outer_faces_mixed_where(mixed, dof_map, &spec.inactive, &protected, |dom, pts_w| {
            self.domains.get(&dom).is_some_and(|rd| {
                rd.ie.clamp_outer
                    && crate::pml::is_outer_termination_face(&rd.inner.pml, rd.inner.bounds, pts_w, d, false)
            })
        })
    }
}

/// Evaluates `(x, ds, n_hat)` on an arbitrary face defined by corner vertex indices `fv` (`Edge2`, `Tri3`, `Quad4`)
/// regardless of whether the face appears in `mixed.facets`.
pub(crate) fn eval_raw_face_jacobian(
    mixed: &MixedDiscretisation,
    ft: FacetType,
    fv: &[u32],
    xi: &[f64; 2],
) -> ([f64; 3], f64, [f64; 3]) {
    let corners: Vec<[f64; 3]> = fv.iter().map(|&v| mixed.point3(v as usize)).collect();
    match ft {
        FacetType::Edge2 => {
            let eid = mixed.edge_index(fv[0], fv[1]).expect("face edge");
            let (space, nodes) = if let Some(mid) = mixed.edge_node(eid) {
                (LagrangeSpace::Order2Serendipity, vec![corners[0], corners[1], mid])
            } else {
                (LagrangeSpace::Order1, corners)
            };
            let (n, dn) = facet_lagrange_shape(ft, space, xi);
            let mut x = [0.0; 3];
            let mut t = [0.0; 2];
            for (a, p) in nodes.iter().enumerate() {
                x[0] += n[a] * p[0];
                x[1] += n[a] * p[1];
                t[0] += dn[a][0] * p[0];
                t[1] += dn[a][0] * p[1];
            }
            let ds = t[0].hypot(t[1]);
            let n_hat = if ds > 0.0 { [t[1] / ds, -t[0] / ds, 0.0] } else { [0.0; 3] };
            (x, ds, n_hat)
        }
        FacetType::Tri3 => {
            let e01 = mixed.edge_index(fv[0], fv[1]).unwrap();
            let e02 = mixed.edge_index(fv[0], fv[2]).unwrap();
            let e12 = mixed.edge_index(fv[1], fv[2]).unwrap();
            let any_curved =
                mixed.edge_node(e01).is_some() || mixed.edge_node(e02).is_some() || mixed.edge_node(e12).is_some();
            let (space, nodes) = if any_curved {
                let mid = |eid: usize, i: usize, j: usize| {
                    mixed.edge_node(eid).unwrap_or([
                        0.5 * (corners[i][0] + corners[j][0]),
                        0.5 * (corners[i][1] + corners[j][1]),
                        0.5 * (corners[i][2] + corners[j][2]),
                    ])
                };
                (
                    LagrangeSpace::Order2Serendipity,
                    vec![corners[0], corners[1], corners[2], mid(e01, 0, 1), mid(e02, 0, 2), mid(e12, 1, 2)],
                )
            } else {
                (LagrangeSpace::Order1, corners)
            };
            let (n, dn) = facet_lagrange_shape(ft, space, xi);
            let (mut x, mut t0, mut t1) = ([0.0; 3], [0.0; 3], [0.0; 3]);
            for (a, p) in nodes.iter().enumerate() {
                for k in 0..3 {
                    x[k] += n[a] * p[k];
                    t0[k] += dn[a][0] * p[k];
                    t1[k] += dn[a][1] * p[k];
                }
            }
            let cx = [t0[1] * t1[2] - t0[2] * t1[1], t0[2] * t1[0] - t0[0] * t1[2], t0[0] * t1[1] - t0[1] * t1[0]];
            let ds = (cx[0] * cx[0] + cx[1] * cx[1] + cx[2] * cx[2]).sqrt();
            let n_hat = if ds > 0.0 { [cx[0] / ds, cx[1] / ds, cx[2] / ds] } else { [0.0; 3] };
            (x, ds, n_hat)
        }
        FacetType::Quad4 => {
            let qf_id = mixed.quad_face_index([fv[0], fv[1], fv[2], fv[3]]).unwrap();
            let eids = [
                mixed.edge_index(fv[0], fv[1]).unwrap(),
                mixed.edge_index(fv[1], fv[2]).unwrap(),
                mixed.edge_index(fv[2], fv[3]).unwrap(),
                mixed.edge_index(fv[3], fv[0]).unwrap(),
            ];
            let has_qfn = mixed.quad_face_node(qf_id).is_some();
            let any_curved = has_qfn || eids.iter().any(|&e| mixed.edge_node(e).is_some());
            let (space, nodes) = if any_curved {
                let mut ns = corners.clone();
                for (k, &(i, j)) in QUAD_EDGES.iter().enumerate() {
                    ns.push(mixed.edge_node(eids[k]).unwrap_or([
                        0.5 * (corners[i][0] + corners[j][0]),
                        0.5 * (corners[i][1] + corners[j][1]),
                        0.5 * (corners[i][2] + corners[j][2]),
                    ]));
                }
                if has_qfn {
                    ns.push(mixed.quad_face_node(qf_id).unwrap());
                    (LagrangeSpace::Order2Tensor, ns)
                } else {
                    (LagrangeSpace::Order2Serendipity, ns)
                }
            } else {
                (LagrangeSpace::Order1, corners)
            };
            let (n, dn) = facet_lagrange_shape(ft, space, xi);
            let (mut x, mut t0, mut t1) = ([0.0; 3], [0.0; 3], [0.0; 3]);
            for (a, p) in nodes.iter().enumerate() {
                for k in 0..3 {
                    x[k] += n[a] * p[k];
                    t0[k] += dn[a][0] * p[k];
                    t1[k] += dn[a][1] * p[k];
                }
            }
            let cx = [t0[1] * t1[2] - t0[2] * t1[1], t0[2] * t1[0] - t0[0] * t1[2], t0[0] * t1[1] - t0[1] * t1[0]];
            let ds = (cx[0] * cx[0] + cx[1] * cx[1] + cx[2] * cx[2]).sqrt();
            let n_hat = if ds > 0.0 { [cx[0] / ds, cx[1] / ds, cx[2] / ds] } else { [0.0; 3] };
            (x, ds, n_hat)
        }
    }
}

pub(crate) fn raw_face_dofs(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    ft: FacetType,
    fv: &[u32],
    out: &mut Vec<usize>,
) {
    out.clear();
    for &v in fv {
        out.push(v as usize);
    }
    if dof_map.space == LagrangeSpace::Order1 {
        return;
    }
    let nv = dof_map.n_vertices;
    match ft {
        FacetType::Edge2 => out.push(nv + mixed.edge_index(fv[0], fv[1]).unwrap()),
        FacetType::Tri3 => {
            for &(i, j) in &TRI_EDGES {
                out.push(nv + mixed.edge_index(fv[i], fv[j]).unwrap());
            }
        }
        FacetType::Quad4 => {
            for &(i, j) in &QUAD_EDGES {
                out.push(nv + mixed.edge_index(fv[i], fv[j]).unwrap());
            }
            if dof_map.space == LagrangeSpace::Order2Tensor {
                let qf = mixed.quad_face_index([fv[0], fv[1], fv[2], fv[3]]).unwrap();
                out.push(nv + dof_map.n_edges + qf);
            }
        }
    }
}

/// Collects exterior termination faces of active exponential Infinite Element domains (when `clamp_outer == false`).
pub(crate) fn collect_exponential_ie_faces(
    mixed: &MixedDiscretisation,
    ie_domains: &ResolvedIeDomains,
    inactive: &[i32],
    skip_domains: &[i32],
) -> Vec<(usize, FacetType, Vec<u32>)> {
    let d = mixed.dim;
    let mut faces: Vec<(usize, FacetType, Vec<u32>)> = Vec::new();
    let skip_cell = |ci: usize| {
        let dom = mixed.cell_labels[ci];
        inactive.contains(&dom) || skip_domains.contains(&dom)
    };
    if d == 2 {
        let mut adj: BTreeMap<(u32, u32), (u32, usize, [u32; 2])> = BTreeMap::new();
        for ci in 0..mixed.n_cells() {
            if skip_cell(ci) {
                continue;
            }
            let vs = mixed.cell(ci);
            for &(i, j) in cell_local_edges(mixed.cell_type(ci)) {
                let (a, b) = (vs[i], vs[j]);
                let e = adj.entry((a.min(b), a.max(b))).or_insert((0, ci, [a, b]));
                e.0 += 1;
            }
        }
        for (_, (cnt, ci, fv)) in adj {
            if cnt != 1 {
                continue;
            }
            let dom = mixed.cell_labels[ci];
            let Some(rd) = ie_domains.domains.get(&dom) else { continue };
            if rd.ie.profile != IeProfile::Exponential || rd.ie.clamp_outer {
                continue;
            }
            let pts_w = fv.map(|v| femcore::section::wafer_point(mixed.point(v as usize), 2));
            if crate::pml::is_outer_termination_face(&rd.inner.pml, rd.inner.bounds, &pts_w, 2, false) {
                faces.push((ci, FacetType::Edge2, fv.to_vec()));
            }
        }
    } else {
        let mut tri_adj: BTreeMap<[u32; 3], (u32, usize, [u32; 3])> = BTreeMap::new();
        let mut quad_adj: BTreeMap<[u32; 4], (u32, usize, [u32; 4])> = BTreeMap::new();
        for ci in 0..mixed.n_cells() {
            if skip_cell(ci) {
                continue;
            }
            let vs = mixed.cell(ci);
            let ct = mixed.cell_type(ci);
            for lf in cell_local_tri_faces(ct) {
                let raw = [vs[lf[0]], vs[lf[1]], vs[lf[2]]];
                let e = tri_adj.entry(sorted_tri_face(raw)).or_insert((0, ci, raw));
                e.0 += 1;
            }
            for lq in cell_local_quad_faces(ct) {
                let raw = [vs[lq[0]], vs[lq[1]], vs[lq[2]], vs[lq[3]]];
                let e = quad_adj.entry(canonical_quad_face(raw)).or_insert((0, ci, raw));
                e.0 += 1;
            }
        }
        for (_, (cnt, ci, fv)) in tri_adj {
            if cnt != 1 {
                continue;
            }
            let dom = mixed.cell_labels[ci];
            let Some(rd) = ie_domains.domains.get(&dom) else { continue };
            if rd.ie.profile != IeProfile::Exponential || rd.ie.clamp_outer {
                continue;
            }
            let pts_w = fv.map(|v| femcore::section::wafer_point(mixed.point(v as usize), 3));
            if crate::pml::is_outer_termination_face(&rd.inner.pml, rd.inner.bounds, &pts_w, 3, false) {
                faces.push((ci, FacetType::Tri3, fv.to_vec()));
            }
        }
        for (_, (cnt, ci, fv)) in quad_adj {
            if cnt != 1 {
                continue;
            }
            let dom = mixed.cell_labels[ci];
            let Some(rd) = ie_domains.domains.get(&dom) else { continue };
            if rd.ie.profile != IeProfile::Exponential || rd.ie.clamp_outer {
                continue;
            }
            let pts_w = fv.map(|v| femcore::section::wafer_point(mixed.point(v as usize), 3));
            if crate::pml::is_outer_termination_face(&rd.inner.pml, rd.inner.bounds, &pts_w, 3, false) {
                faces.push((ci, FacetType::Quad4, fv.to_vec()));
            }
        }
    }
    faces
}

/// Assembles the outer 1st-order asymptotic elastic spring Robin matrix on exterior termination
/// facets of `IeProfile::Exponential` domains (`t_tilde = -(1 / R_tilde) [G I + (M_p - G) n_tilde n_tilde^T] u`).
pub(crate) fn assemble_exponential_ie_robin_ref(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    c6: CellRef<'_, M6>,
    ie_domains: &ResolvedIeDomains,
    inactive: &[i32],
    thickness_2d: f64,
) -> Csr {
    let d = mixed.dim;
    let n1 = dof_map.n_dofs;
    let n = d * n1;
    if !ie_domains.has_exponential_robin() {
        return Csr::zeros(n, n);
    }
    let faces = collect_exponential_ie_faces(mixed, ie_domains, inactive, &[]);
    if faces.is_empty() {
        return Csr::zeros(n, n);
    }

    let deg = 2 * dof_map.space.order() + 4;
    let thk = if d == 2 { thickness_2d } else { 1.0 };
    let (ptrs, flat, max_nb) = flatten_u32_dofs(faces.len(), |fi, out| {
        let (_, ft, ref fv) = faces[fi];
        let mut fdofs = Vec::new();
        raw_face_dofs(mixed, dof_map, ft, fv, &mut fdofs);
        out.reserve(d * fdofs.len());
        for k in 0..d {
            out.extend(fdofs.iter().map(|&gd| u32::try_from(gd + k * n1).expect("IE face DOF overflows u32")));
        }
    });

    let [k_rob] = assemble_static_sym::<f64, 1, _, _, _, _, _>(
        n,
        faces.len(),
        max_nb,
        |fi| &flat[ptrs[fi]..ptrs[fi + 1]],
        |_| true,
        || (),
        |fi, [ke], _| {
            let (ci, ft, ref fv) = faces[fi];
            let dom = mixed.cell_labels[ci];
            let (bulk, shear) = crate::lrb::voigt_moduli(c6.get_cell(&mixed.cell_labels, ci));
            let p_mod = bulk + 4.0 * shear / 3.0;
            let nd = ptrs[fi + 1] - ptrs[fi];
            let nloc = nd / d;
            let rule = facet_rule_mixed(ft, deg);

            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let (x_m, ds, n_hat) = eval_raw_face_jacobian(mixed, ft, fv, xi);
                if ds <= 0.0 {
                    continue;
                }
                let x_w = femcore::section::wafer_point(&x_m[..d], d);
                let ie_j = ie_domains.eval_jacobian(dom, x_w, d);
                let mut n_tilde = [0.0; 3];
                for i in 0..d {
                    let mut s = 0.0;
                    for k in 0..d {
                        s += ie_j.j_inv[k][i] * n_hat[k];
                    }
                    n_tilde[i] = ie_j.det.abs() * s;
                }
                let area_scale = (0..d).map(|i| n_tilde[i] * n_tilde[i]).sum::<f64>().sqrt();
                if area_scale <= 0.0 {
                    continue;
                }
                let nn: [f64; 3] = std::array::from_fn(|i| if i < d { n_tilde[i] / area_scale } else { 0.0 });
                let (nv, _) = facet_lagrange_shape(ft, dof_map.space, xi);
                let w_ds = wq * ds * area_scale * thk / ie_j.r_tilde.max(1e-30);
                for i in 0..d {
                    for j in i..d {
                        let dij = (if i == j { shear } else { 0.0 }) + (p_mod - shear) * nn[i] * nn[j];
                        if dij == 0.0 {
                            continue;
                        }
                        for a in 0..nloc {
                            let wa = w_ds * dij * nv[a];
                            let b_start = if i == j { a } else { 0 };
                            for b in b_start..nloc {
                                let row = i * nloc + a;
                                let col = j * nloc + b;
                                ke[row * nd + col] += wa * nv[b];
                            }
                        }
                    }
                }
            }
            for r in 0..nd {
                for c_idx in (r + 1)..nd {
                    ke[c_idx * nd + r] = ke[r * nd + c_idx];
                }
            }
        },
    );
    k_rob
}

/// Native mixed-cell elastic stiffness matrix accepting [`CellRef<'_, M6>`].
pub(crate) fn assemble_solid_mixed_ref(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    c6: CellRef<'_, M6>,
    plane: Plane,
    thickness: f64,
) -> Csr {
    assemble_solid_mixed_with_ie_ref(mixed, dof_map, c6, plane, thickness, &ResolvedIeDomains::default(), &[])
}

/// Native mixed-cell elastic or damping matrix skipping inactive domain labels.
pub(crate) fn assemble_solid_mixed_inactive(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    c6: &[M6],
    plane: Plane,
    thickness: f64,
    inactive: &[i32],
) -> Csr {
    assemble_solid_mixed_with_ie_ref(
        mixed,
        dof_map,
        CellRef::Slice(c6),
        plane,
        thickness,
        &ResolvedIeDomains::default(),
        inactive,
    )
}

fn assemble_solid_mixed_with_ie(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    c6: &[M6],
    plane: Plane,
    thickness: f64,
    ie_domains: &ResolvedIeDomains,
    inactive: &[i32],
) -> Csr {
    assemble_solid_mixed_with_ie_ref(mixed, dof_map, CellRef::Slice(c6), plane, thickness, ie_domains, inactive)
}

fn assemble_solid_mixed_with_ie_ref(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    c6: CellRef<'_, M6>,
    plane: Plane,
    thickness: f64,
    ie_domains: &ResolvedIeDomains,
    inactive: &[i32],
) -> Csr {
    let d = mixed.dim;
    let space = dof_map.space;
    let order = space.order();
    let n1 = dof_map.n_dofs;
    let n = d * n1;
    let thk = if d == 2 { thickness } else { 1.0 };
    let nc = mixed.n_cells();

    let (ptrs, flat, max_nb) = flatten_u32_dofs(nc, |ci, out| {
        let cdofs = dof_map.cell_dofs(ci);
        out.reserve(d * cdofs.len());
        for k in 0..d {
            out.extend(cdofs.iter().map(|&gd| u32::try_from(gd + k * n1).expect("mixed solid DOF overflows u32")));
        }
    });

    struct Scratch {
        vals: Vec<f64>,
        dxi: Vec<[f64; 3]>,
        sn: Vec<f64>,
        sdn: Vec<[f64; 3]>,
        grad: Vec<f64>,
        b: Vec<f64>,
        db: Vec<f64>,
    }

    let [k_vol] = assemble_static_sym::<f64, 1, _, _, _, _, _>(
        n,
        nc,
        max_nb,
        |ci| &flat[ptrs[ci]..ptrs[ci + 1]],
        |ci| !inactive.contains(&mixed.cell_labels[ci]),
        || Scratch {
            vals: Vec::new(),
            dxi: Vec::new(),
            sn: Vec::new(),
            sdn: Vec::new(),
            grad: Vec::new(),
            b: Vec::new(),
            db: Vec::new(),
        },
        |ci, [ke], s| {
            let dom = mixed.cell_labels[ci];
            let ct = mixed.cell_type(ci);
            let iso = IsoparametricCell::from_mesh(mixed, ci);
            let in_ie = ie_domains.contains(dom);
            let deg = if in_ie {
                10
            } else if iso.curved {
                2 * order + 4
            } else {
                2 * order + 2
            };
            let rule = quad_rule_mixed(ct, deg);
            let cdofs = dof_map.cell_dofs(ci);
            let nloc = cdofs.len();
            let nd = d * nloc;
            let mut dm = [0.0_f64; 36];
            let ns = d_matrix_into(c6.get_cell(&mixed.cell_labels, ci), d, plane, &mut dm);

            s.grad.resize(nloc * d, 0.0);
            s.b.resize(ns * nd, 0.0);
            s.db.resize(ns * nd, 0.0);

            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jg = iso.eval_into(xi, &mut s.sn, &mut s.sdn);
                lagrange_shape_into(ct, space, xi, &mut s.vals, &mut s.dxi);

                let w_eff = if in_ie {
                    let ie_j = ie_domains.eval_cell_jacobian(dom, &iso, &jg, &s.sn, &s.sdn, d);
                    for a in 0..nloc {
                        let gp = jg.map_grad(s.dxi[a]);
                        for i in 0..d {
                            let mut acc = 0.0;
                            for k in 0..d {
                                acc += ie_j.j_inv[k][i] * gp[k];
                            }
                            s.grad[a * d + i] = acc;
                        }
                    }
                    wq * jg.det.abs() * ie_j.det * thk
                } else {
                    for a in 0..nloc {
                        let gp = jg.map_grad(s.dxi[a]);
                        s.grad[a * d..a * d + d].copy_from_slice(&gp[..d]);
                    }
                    wq * jg.det.abs() * thk
                };

                b_matrix(&s.grad, nloc, d, &mut s.b);
                for r in 0..ns {
                    for j in 0..nd {
                        let mut acc = 0.0;
                        for t in 0..ns {
                            acc += dm[r * ns + t] * s.b[t * nd + j];
                        }
                        s.db[r * nd + j] = acc;
                    }
                }
                for i in 0..nd {
                    for j in i..nd {
                        let mut acc = 0.0;
                        for r in 0..ns {
                            acc += s.b[r * nd + i] * s.db[r * nd + j];
                        }
                        ke[i * nd + j] += w_eff * acc;
                    }
                }
            }
            for i in 0..nd {
                for j in (i + 1)..nd {
                    ke[j * nd + i] = ke[i * nd + j];
                }
            }
        },
    );

    if ie_domains.has_exponential_robin() {
        let k_rob = assemble_exponential_ie_robin_ref(mixed, dof_map, c6, ie_domains, inactive, thickness);
        if k_rob.nnz() > 0 {
            return k_vol.add_scaled(&k_rob, 1.0);
        }
    }
    k_vol
}

/// Evaluates local total Cauchy stress `(voigt6, spatial_mat3, von_mises)` at one quadrature point from
/// displacement gradient `grad_u[i*d + k] = d u_i / d x_k`, thermal strain `eth`, and solver-frame `sigma_res`.
#[inline]
fn cauchy_stress_at_qp(
    grad_u: &[f64],
    d: usize,
    c6_cell: &M6,
    dm_stress: Option<&[f64]>,
    eth: &[f64; 6],
    sigma_res: &M3,
) -> ([f64; 6], M3, f64) {
    let mut e = [0.0; 6];
    for i in 0..d {
        e[i] = grad_u[i * d + i];
    }
    e[3] = grad_u[1] + grad_u[d];
    if d == 3 {
        e[4] = grad_u[3 + 2] + grad_u[3 * 2 + 1];
        e[5] = grad_u[2] + grad_u[3 * 2];
    }
    let mut m = [0.0; 6];
    for i in 0..6 {
        m[i] = e[i] - eth[i];
    }
    let mut s = [0.0; 6];
    match dm_stress {
        None => {
            for i in 0..6 {
                s[i] = (0..6).map(|j| c6_cell[i][j] * m[j]).sum();
            }
        }
        Some(dm) => {
            for (ai, &i) in INPLANE.iter().enumerate() {
                s[i] = (0..3).map(|bj| dm[ai * 3 + bj] * m[INPLANE[bj]]).sum();
            }
        }
    }
    s[0] += sigma_res[0][0];
    s[1] += sigma_res[1][1];
    s[2] += sigma_res[2][2];
    s[3] += sigma_res[0][1];
    s[4] += sigma_res[1][2];
    s[5] += sigma_res[0][2];

    let sig_mat = if d == 2 {
        [[s[0], s[3], 0.0], [s[3], s[1], 0.0], [0.0, 0.0, 0.0]]
    } else {
        [[s[0], s[3], s[5]], [s[3], s[1], s[4]], [s[5], s[4], s[2]]]
    };
    let vm = von_mises(&s);
    (s, sig_mat, vm)
}

#[inline]
fn accum_geo_stiff_qp(grad_shape: &[f64], nloc: usize, d: usize, sig_mat: &M3, w_eff: f64, k1_e: &mut [f64]) {
    for a in 0..nloc {
        let mut sg = [0.0; 3];
        for k in 0..d {
            let mut acc = 0.0;
            for l in 0..d {
                acc += sig_mat[k][l] * grad_shape[a * d + l];
            }
            sg[k] = acc;
        }
        for b in 0..nloc {
            let dot: f64 = (0..d).map(|k| grad_shape[b * d + k] * sg[k]).sum();
            k1_e[a * nloc + b] += w_eff * dot;
        }
    }
}

/// Evaluates `grad_u[i * d + k] = sum_a u[i * n1 + cell_dofs[a]] * grad_shape[a * d + k]`.
#[inline]
fn eval_grad_u_qp(u: &[f64], n1: usize, cell_dofs: &[usize], grad_shape: &[f64], d: usize, out: &mut [f64]) {
    out[..d * d].fill(0.0);
    for (a, &gd) in cell_dofs.iter().enumerate() {
        let gp = &grad_shape[a * d..a * d + d];
        for i in 0..d {
            let ui = u[i * n1 + gd];
            for k in 0..d {
                out[i * d + k] += ui * gp[k];
            }
        }
    }
}

#[inline]
fn res_stress_voigt(sr: &M3, d: usize) -> [f64; 6] {
    if d == 2 {
        [sr[0][0], sr[1][1], sr[0][1], 0.0, 0.0, 0.0]
    } else {
        [sr[0][0], sr[1][1], sr[2][2], sr[0][1], sr[1][2], sr[0][2]]
    }
}

/// Assembles the geometric stiffness matrix `K_sigma` (`(d*n1) x (d*n1)`) on a simplex mesh for a
/// per-cell symmetric stress tensor `sigma0` (expressed in solver axes: `(x, z)` in 2D, `(x, y, z)` in 3D).
pub fn assemble_geometric_stiffness(mesh: &Discretisation, order: usize, sigma0: &[M3], thickness: f64) -> Csr {
    let d = mesh.dim;
    let re = RefElement::new(d, order, if order > 1 { 2 * (order - 1) } else { 1 });
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let n1 = mesh.n_dofs(order);
    let thk = if d == 2 { thickness } else { 1.0 };
    let nc = mesh.n_cells();
    let (ptrs, flat, max_nb) = flatten_u32_dofs(nc, |c, out| {
        let mut cdofs = Vec::new();
        mesh.cell_dofs(c, order, &mut cdofs);
        out.extend(cdofs.iter().map(|&gd| u32::try_from(gd).expect("geo stiff DOF overflows u32")));
    });
    let [k1] = assemble_static_sym::<f64, 1, _, _, _, _, _>(
        n1,
        nc,
        max_nb,
        |c| &flat[ptrs[c]..ptrs[c + 1]],
        |_| true,
        || vec![0.0; nloc * d],
        |c, [ke], grad| {
            let s = &sigma0[c];
            for q in 0..re.w.len() {
                shape_gradients(&re, &geo, c, q, grad);
                accum_geo_stiff_qp(grad, nloc, d, s, re.w[q], ke);
            }
            let sc = geo.vol[c] * thk;
            ke.iter_mut().for_each(|x| *x *= sc);
        },
    );
    let blocks: Vec<&Csr> = (0..d).map(|_| &k1).collect();
    Csr::block_diag(&blocks)
}

#[allow(clippy::too_many_arguments)]
fn assemble_geometric_stiffness_from_state(
    mesh: &Discretisation,
    order: usize,
    st: &Setup,
    thermal: Option<&Thermal>,
    sigma_res: &[M3],
    u0: &[f64],
    plane: Plane,
    thickness: f64,
    inactive: &[i32],
    pml_cells: Option<&[bool]>,
) -> (Csr, f64) {
    let d = mesh.dim;
    let deg = if order == 1 { 1 } else { 3 * order - 2 };
    let re = RefElement::new(d, order, deg);
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let n1 = st.n1;
    let thk = if d == 2 { thickness } else { 1.0 };
    let nc = mesh.n_cells();

    let mut cell_vm = vec![0.0_f64; nc];
    const GS_CHUNK: usize = 256;
    let nchunks = nc.div_ceil(GS_CHUNK).max(1);
    let par = nc >= 1000 && femcore::par::threads() > 1;
    let (ptrs, flat, max_nb) = flatten_u32_dofs(nc, |c, out| {
        let mut cdofs = Vec::new();
        mesh.cell_dofs(c, order, &mut cdofs);
        out.extend(cdofs.iter().map(|&gd| u32::try_from(gd).expect("geo stiff DOF overflows u32")));
    });
    struct Scratch {
        dofs: Vec<usize>,
        grad: Vec<f64>,
        grad_u: Vec<f64>,
    }
    let [k1] = assemble_static_sym::<f64, 1, _, _, _, _, _>(
        n1,
        nc,
        max_nb,
        |c| &flat[ptrs[c]..ptrs[c + 1]],
        |c| !inactive.contains(&mesh.cell_labels[c]) && !pml_cells.is_some_and(|p| p[c]),
        || Scratch { dofs: Vec::new(), grad: vec![0.0; nloc * d], grad_u: vec![0.0; d * d] },
        |c, [ke], s| {
            mesh.cell_dofs(c, order, &mut s.dofs);
            let dm = (d == 2 && plane == Plane::Stress).then(|| d_matrix(&st.c6[c], 2, Plane::Stress));
            for q in 0..re.w.len() {
                shape_gradients(&re, &geo, c, q, &mut s.grad);
                eval_grad_u_qp(u0, n1, &s.dofs, &s.grad, d, &mut s.grad_u);
                let eth = match thermal {
                    Some(th) => {
                        let tq: f64 = (0..nloc).map(|a| re.n[q][a] * th.t[s.dofs[a]]).sum();
                        thermal_strain(&th.alpha[c], tq - th.tref)
                    }
                    None => [0.0; 6],
                };
                let (_, sig_mat, _) = cauchy_stress_at_qp(&s.grad_u, d, &st.c6[c], dm.as_deref(), &eth, &sigma_res[c]);
                accum_geo_stiff_qp(&s.grad, nloc, d, &sig_mat, re.w[q], ke);
            }
            let sc = geo.vol[c] * thk;
            ke.iter_mut().for_each(|x| *x *= sc);
        },
    );

    // Deterministic max von Mises across cell quadrature points.
    let vms: Vec<(usize, Vec<f64>)> = femcore::par::chunk_map(nchunks, par, |cid| {
        let c0 = cid * GS_CHUNK;
        let c1 = (c0 + GS_CHUNK).min(nc);
        let mut out = Vec::with_capacity(c1 - c0);
        let mut dofs = Vec::new();
        let mut grad = vec![0.0; nloc * d];
        let mut grad_u = vec![0.0; d * d];
        for c in c0..c1 {
            if inactive.contains(&mesh.cell_labels[c]) || pml_cells.is_some_and(|p| p[c]) {
                out.push(0.0);
                continue;
            }
            mesh.cell_dofs(c, order, &mut dofs);
            let dm = (d == 2 && plane == Plane::Stress).then(|| d_matrix(&st.c6[c], 2, Plane::Stress));
            let mut mx = 0.0_f64;
            for q in 0..re.w.len() {
                shape_gradients(&re, &geo, c, q, &mut grad);
                eval_grad_u_qp(u0, n1, &dofs, &grad, d, &mut grad_u);
                let eth = match thermal {
                    Some(th) => {
                        let tq: f64 = (0..nloc).map(|a| re.n[q][a] * th.t[dofs[a]]).sum();
                        thermal_strain(&th.alpha[c], tq - th.tref)
                    }
                    None => [0.0; 6],
                };
                let (_, _, vm) = cauchy_stress_at_qp(&grad_u, d, &st.c6[c], dm.as_deref(), &eth, &sigma_res[c]);
                mx = mx.max(vm);
            }
            out.push(mx);
        }
        (c0, out)
    });
    for (c0, slice) in vms {
        cell_vm[c0..c0 + slice.len()].copy_from_slice(&slice);
    }
    let max_vm = cell_vm.into_iter().fold(0.0_f64, f64::max);
    let blocks: Vec<&Csr> = (0..d).map(|_| &k1).collect();
    (Csr::block_diag(&blocks), max_vm)
}

#[allow(clippy::too_many_arguments)]
fn assemble_geometric_stiffness_mixed_from_state(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    c6: CellRef<'_, M6>,
    thermal: Option<&Thermal>,
    sigma_res: &[M3],
    u0: &[f64],
    plane: Plane,
    thickness: f64,
    inactive: &[i32],
    pml_cells: Option<&[bool]>,
) -> (Csr, f64) {
    let d = mixed.dim;
    let space = dof_map.space;
    let order = space.order();
    let n1 = dof_map.n_dofs;
    let thk = if d == 2 { thickness } else { 1.0 };
    let nc = mixed.n_cells();

    let (ptrs, flat, max_nb) = flatten_u32_dofs(nc, |ci, out| {
        out.extend(dof_map.cell_dofs(ci).iter().map(|&gd| u32::try_from(gd).expect("mixed DOF overflows u32")));
    });

    struct Scratch {
        vals: Vec<f64>,
        dxi: Vec<[f64; 3]>,
        sn: Vec<f64>,
        sdn: Vec<[f64; 3]>,
        grad: Vec<f64>,
        grad_u: Vec<f64>,
    }

    let [k1] = assemble_static_sym::<f64, 1, _, _, _, _, _>(
        n1,
        nc,
        max_nb,
        |ci| &flat[ptrs[ci]..ptrs[ci + 1]],
        |ci| !inactive.contains(&mixed.cell_labels[ci]) && !pml_cells.is_some_and(|p| p[ci]),
        || Scratch {
            vals: Vec::new(),
            dxi: Vec::new(),
            sn: Vec::new(),
            sdn: Vec::new(),
            grad: Vec::new(),
            grad_u: vec![0.0; d * d],
        },
        |ci, [ke], s| {
            let ct = mixed.cell_type(ci);
            let iso = IsoparametricCell::from_mesh(mixed, ci);
            let deg = if iso.curved { 2 * order + 4 } else { 2 * order + 2 };
            let rule = quad_rule_mixed(ct, deg);
            let cdofs = dof_map.cell_dofs(ci);
            let nloc = cdofs.len();
            let c6_cell = c6.get_cell(&mixed.cell_labels, ci);
            let dm = (d == 2 && plane == Plane::Stress).then(|| d_matrix(c6_cell, 2, Plane::Stress));
            s.grad.resize(nloc * d, 0.0);
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jg = iso.eval_into(xi, &mut s.sn, &mut s.sdn);
                lagrange_shape_into(ct, space, xi, &mut s.vals, &mut s.dxi);
                for a in 0..nloc {
                    let gp = jg.map_grad(s.dxi[a]);
                    s.grad[a * d..a * d + d].copy_from_slice(&gp[..d]);
                }
                eval_grad_u_qp(u0, n1, cdofs, &s.grad, d, &mut s.grad_u);
                let eth = match thermal {
                    Some(th) => {
                        let tq: f64 = (0..nloc).map(|a| s.vals[a] * th.t[cdofs[a]]).sum();
                        thermal_strain(&th.alpha[ci], tq - th.tref)
                    }
                    None => [0.0; 6],
                };
                let (_, sig_mat, _) = cauchy_stress_at_qp(&s.grad_u, d, c6_cell, dm.as_deref(), &eth, &sigma_res[ci]);
                accum_geo_stiff_qp(&s.grad, nloc, d, &sig_mat, wq * jg.det.abs() * thk, ke);
            }
        },
    );

    const GS_MIXED_CHUNK: usize = 256;
    let nchunks = nc.div_ceil(GS_MIXED_CHUNK).max(1);
    let par = nc >= 1000 && femcore::par::threads() > 1;
    let mut cell_vm = vec![0.0_f64; nc];
    let vms: Vec<(usize, Vec<f64>)> = femcore::par::chunk_map(nchunks, par, |cid| {
        let c0 = cid * GS_MIXED_CHUNK;
        let c1 = (c0 + GS_MIXED_CHUNK).min(nc);
        let mut out = Vec::with_capacity(c1 - c0);
        let (mut vals, mut dxi, mut sn, mut sdn) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut grad = Vec::new();
        let mut grad_u = vec![0.0; d * d];
        for ci in c0..c1 {
            if inactive.contains(&mixed.cell_labels[ci]) || pml_cells.is_some_and(|p| p[ci]) {
                out.push(0.0);
                continue;
            }
            let ct = mixed.cell_type(ci);
            let iso = IsoparametricCell::from_mesh(mixed, ci);
            let deg = if iso.curved { 2 * order + 4 } else { 2 * order + 2 };
            let rule = quad_rule_mixed(ct, deg);
            let cdofs = dof_map.cell_dofs(ci);
            let nloc = cdofs.len();
            let c6_cell = c6.get_cell(&mixed.cell_labels, ci);
            let dm = (d == 2 && plane == Plane::Stress).then(|| d_matrix(c6_cell, 2, Plane::Stress));
            grad.resize(nloc * d, 0.0);
            let mut mx = 0.0_f64;
            for (xi, _) in rule.pts.iter().zip(&rule.w) {
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);
                lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
                for a in 0..nloc {
                    let gp = jg.map_grad(dxi[a]);
                    grad[a * d..a * d + d].copy_from_slice(&gp[..d]);
                }
                eval_grad_u_qp(u0, n1, cdofs, &grad, d, &mut grad_u);
                let eth = match thermal {
                    Some(th) => {
                        let tq: f64 = (0..nloc).map(|a| vals[a] * th.t[cdofs[a]]).sum();
                        thermal_strain(&th.alpha[ci], tq - th.tref)
                    }
                    None => [0.0; 6],
                };
                let (_, _, vm) = cauchy_stress_at_qp(&grad_u, d, c6_cell, dm.as_deref(), &eth, &sigma_res[ci]);
                mx = mx.max(vm);
            }
            out.push(mx);
        }
        (c0, out)
    });
    for (c0, slice) in vms {
        cell_vm[c0..c0 + slice.len()].copy_from_slice(&slice);
    }
    let max_vm = cell_vm.into_iter().fold(0.0_f64, f64::max);
    let blocks: Vec<&Csr> = (0..d).map(|_| &k1).collect();
    (Csr::block_diag(&blocks), max_vm)
}

fn assemble_eigen_prestress_simplex_dim<const D: usize>(
    mesh: &Discretisation,
    spec: &Problem,
    pml_cells: &[bool],
    pml_clamped: &[usize],
) -> Result<(Csr, f64), String> {
    let static_spec = prestress_static_spec(spec, Study::Static);
    let mut st = setup_with_source::<D, UniformSource>(mesh, &static_spec, &UniformSource)?;
    let n1 = st.n1;
    let d = st.d;
    let n = d * n1;
    merge_zero_fixed_nodes(&mut st.fixed, &mut st.vals, pml_clamped, d, n1);
    let order = static_spec.order;
    let thk = static_spec.thickness;
    let sigma_res: Vec<M3> = static_spec
        .materials
        .cell_tensor_skipping(mesh, TensorKind::ResidualStress, Some(0.0), &static_spec.inactive)?
        .iter()
        .map(|s| femcore::section::plane_tensor(s, d))
        .collect();
    let has_load = static_spec.bcs.iter().any(|b| b.kind.is_load());
    let has_thermal = static_spec.thermal.is_some();
    let has_nonzero_dirichlet = st.vals.iter().any(|&v| v != 0.0);
    let has_res = sigma_res.iter().any(|m| m.iter().flatten().any(|&v| v != 0.0));
    let (u0, thermal0) = if has_load || has_thermal || has_nonzero_dirichlet || (has_res && !st.fixed.is_empty()) {
        let k_stat = assemble_solid(mesh, &st.c6, order, static_spec.plane, thk);
        let mut asm0 =
            assemble_static_with_source::<D, UniformSource>(mesh, &static_spec, &st, k_stat, &UniformSource)?;
        if has_res {
            let f_res = residual_stress_load(mesh, &sigma_res, order, thk, &static_spec.inactive);
            asm0.f.iter_mut().zip(&f_res).for_each(|(a, b)| *a += b);
        }
        let mut direct_spec = static_spec.clone();
        direct_spec.solver = LinearSolver::Direct;
        let (u0, _, _) = solve_static_checked(mesh, &direct_spec, &st, &asm0)?;
        (u0, asm0.thermal)
    } else {
        (vec![0.0; n], None)
    };
    Ok(assemble_geometric_stiffness_from_state(
        mesh,
        order,
        &st,
        thermal0.as_ref(),
        &sigma_res,
        &u0,
        static_spec.plane,
        thk,
        &static_spec.inactive,
        Some(pml_cells),
    ))
}

pub(crate) fn assemble_eigen_prestress_simplex(
    mesh: &Discretisation,
    spec: &Problem,
    pml_cells: &[bool],
    pml_clamped: &[usize],
) -> Result<(Csr, f64), String> {
    match mesh.dim {
        2 => assemble_eigen_prestress_simplex_dim::<2>(mesh, spec, pml_cells, pml_clamped),
        3 => assemble_eigen_prestress_simplex_dim::<3>(mesh, spec, pml_cells, pml_clamped),
        d => Err(format!("unsupported dimension {d} for prestressed eigenfrequency PML solve")),
    }
}

fn assemble_eigen_prestress_mixed_dim<const D: usize>(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
    pml_cells: &[bool],
    pml_clamped: &[usize],
) -> Result<(Csr, f64), String> {
    let static_spec = prestress_static_spec(spec, Study::Static);
    let ie_domains = ResolvedIeDomains::default();
    let mut st =
        setup_mixed_with_source::<D, UniformSource>(mixed, dof_map, &static_spec, &ie_domains, &UniformSource)?;
    let n1 = st.n1;
    let d = st.d;
    let n = d * n1;
    merge_zero_fixed_nodes(&mut st.fixed, &mut st.vals, pml_clamped, d, n1);
    let thk = static_spec.thickness;
    let c6_table = domain_plane_stiffness_table(&static_spec.materials, &mixed.cell_labels, d, &static_spec.inactive)?;
    let sigma_res: Vec<M3> = mixed_cell_tensor(&static_spec.materials, mixed, TensorKind::ResidualStress, Some(0.0))?
        .iter()
        .map(|s| femcore::section::plane_tensor(s, d))
        .collect();
    let has_load = static_spec.bcs.iter().any(|b| b.kind.is_load());
    let has_thermal = static_spec.thermal.is_some();
    let has_nonzero_dirichlet = st.vals.iter().any(|&v| v != 0.0);
    let has_res = sigma_res.iter().any(|m| m.iter().flatten().any(|&v| v != 0.0));
    let (u0, thermal0) = if has_load || has_thermal || has_nonzero_dirichlet || (has_res && !st.fixed.is_empty()) {
        let k_stat = assemble_solid_mixed_with_ie_ref(
            mixed,
            dof_map,
            CellRef::Domain(&c6_table),
            static_spec.plane,
            thk,
            &ie_domains,
            &static_spec.inactive,
        );
        let mut asm0 = assemble_static_mixed_with_source::<D, UniformSource>(
            mixed,
            dof_map,
            &static_spec,
            &st,
            &ie_domains,
            k_stat,
            &UniformSource,
        )?;
        if has_res {
            let f_res = residual_stress_load_mixed(mixed, dof_map, &sigma_res, thk, &static_spec.inactive);
            asm0.f.iter_mut().zip(&f_res).for_each(|(a, b)| *a += b);
        }
        let mut direct_spec = static_spec.clone();
        direct_spec.solver = LinearSolver::Direct;
        let (u0, _, _) = solve_static_mixed(mixed, dof_map, &direct_spec, &st, &ie_domains, &asm0)?;
        (u0, asm0.thermal)
    } else {
        (vec![0.0; n], None)
    };
    Ok(assemble_geometric_stiffness_mixed_from_state(
        mixed,
        dof_map,
        CellRef::Domain(&c6_table),
        thermal0.as_ref(),
        &sigma_res,
        &u0,
        static_spec.plane,
        thk,
        &static_spec.inactive,
        Some(pml_cells),
    ))
}

pub(crate) fn assemble_eigen_prestress_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
    pml_cells: &[bool],
    pml_clamped: &[usize],
) -> Result<(Csr, f64), String> {
    match mixed.dim {
        2 => assemble_eigen_prestress_mixed_dim::<2>(mixed, dof_map, spec, pml_cells, pml_clamped),
        3 => assemble_eigen_prestress_mixed_dim::<3>(mixed, dof_map, spec, pml_cells, pml_clamped),
        d => Err(format!("unsupported dimension {d} for prestressed eigenfrequency PML solve")),
    }
}

/// Residual-stress load contribution `-int B^T sigma_res h dOmega` (negated for static equilibrium RHS).
fn residual_stress_load(
    mesh: &Discretisation,
    sigma_res: &[M3],
    order: usize,
    thickness: f64,
    inactive: &[i32],
) -> Vec<f64> {
    let d = mesh.dim;
    let re = RefElement::new(d, order, if order > 1 { 2 * (order - 1) } else { 1 });
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let nd = d * nloc;
    let ns = if d == 2 { 3 } else { 6 };
    let n1 = mesh.n_dofs(order);
    let nc = mesh.n_cells();
    const CHUNK: usize = 512;
    let nchunks = nc.div_ceil(CHUNK).max(1);
    let par = nc >= 4000 && femcore::par::threads() > 1;
    let (re, geo) = (&re, &geo);
    let parts: Vec<(Vec<usize>, Vec<f64>)> = femcore::par::chunk_map(nchunks, par, |cid| {
        let c0 = cid * CHUNK;
        let c1 = (c0 + CHUNK).min(nc);
        let mut dofs_out = Vec::new();
        let mut vals_out = Vec::new();
        let (mut scratch, mut full) = (Vec::new(), Vec::new());
        let mut grad = vec![0.0; nloc * d];
        let mut b = vec![0.0; ns * nd];
        let mut fe = vec![0.0; nd];
        for c in c0..c1 {
            if inactive.contains(&mesh.cell_labels[c]) {
                continue;
            }
            let sig = res_stress_voigt(&sigma_res[c], d);
            if sig[..ns].iter().all(|&v| v == 0.0) {
                continue;
            }
            fe.fill(0.0);
            for q in 0..re.w.len() {
                shape_gradients(re, geo, c, q, &mut grad);
                b_matrix(&grad, nloc, d, &mut b);
                for i in 0..nd {
                    let acc: f64 = (0..ns).map(|s| b[s * nd + i] * sig[s]).sum();
                    fe[i] -= re.w[q] * acc;
                }
            }
            let sc = geo.vol[c] * if d == 2 { thickness } else { 1.0 };
            dof_layout(mesh, order, c, &mut scratch, &mut full);
            for (i, &dof) in full.iter().enumerate() {
                dofs_out.push(dof);
                vals_out.push(fe[i] * sc);
            }
        }
        (dofs_out, vals_out)
    });
    let mut f = vec![0.0; d * n1];
    for (dc, vc) in parts {
        for (&dof, &val) in dc.iter().zip(&vc) {
            f[dof] += val;
        }
    }
    f
}

fn residual_stress_load_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    sigma_res: &[M3],
    thickness: f64,
    inactive: &[i32],
) -> Vec<f64> {
    let d = mixed.dim;
    let space = dof_map.space;
    let order = space.order();
    let n1 = dof_map.n_dofs;
    let nc = mixed.n_cells();
    let ns = if d == 2 { 3 } else { 6 };
    let thk = if d == 2 { thickness } else { 1.0 };
    const CHUNK: usize = 256;
    let nchunks = nc.div_ceil(CHUNK).max(1);
    let par = nc >= 2000 && femcore::par::threads() > 1;
    let parts: Vec<(Vec<usize>, Vec<f64>)> = femcore::par::chunk_map(nchunks, par, |cid| {
        let c0 = cid * CHUNK;
        let c1 = (c0 + CHUNK).min(nc);
        let mut dofs_out = Vec::new();
        let mut vals_out = Vec::new();
        let (mut vals, mut dxi, mut sn, mut sdn) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut grad = Vec::new();
        let mut b = Vec::new();
        for ci in c0..c1 {
            if inactive.contains(&mixed.cell_labels[ci]) {
                continue;
            }
            let sig = res_stress_voigt(&sigma_res[ci], d);
            if sig[..ns].iter().all(|&v| v == 0.0) {
                continue;
            }
            let ct = mixed.cell_type(ci);
            let iso = IsoparametricCell::from_mesh(mixed, ci);
            let deg = if iso.curved { 2 * order + 4 } else { 2 * order + 2 };
            let rule = quad_rule_mixed(ct, deg);
            let cdofs = dof_map.cell_dofs(ci);
            let nloc = cdofs.len();
            let nd = d * nloc;
            grad.resize(nloc * d, 0.0);
            b.resize(ns * nd, 0.0);
            let mut fe = vec![0.0; nd];
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);
                lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
                for a in 0..nloc {
                    let gp = jg.map_grad(dxi[a]);
                    grad[a * d..a * d + d].copy_from_slice(&gp[..d]);
                }
                b_matrix(&grad, nloc, d, &mut b);
                let w_eff = wq * jg.det.abs() * thk;
                for i in 0..nd {
                    let acc: f64 = (0..ns).map(|s| b[s * nd + i] * sig[s]).sum();
                    fe[i] -= w_eff * acc;
                }
            }
            for k in 0..d {
                for (a, &gd) in cdofs.iter().enumerate() {
                    dofs_out.push(k * n1 + gd);
                    vals_out.push(fe[k * nloc + a]);
                }
            }
        }
        (dofs_out, vals_out)
    });
    let mut f = vec![0.0; d * n1];
    for (dc, vc) in parts {
        for (&dof, &val) in dc.iter().zip(&vc) {
            f[dof] += val;
        }
    }
    f
}

/// Load vector of the thermal strain `alpha (T - Tref)`; `t` is the temperature at the scalar
/// dofs of the mesh and `alpha` the expansion tensor of every cell.
#[allow(clippy::too_many_arguments)]
pub fn thermal_load(
    mesh: &Discretisation,
    c6: &[M6],
    alpha: &[M3],
    t_field: &[f64],
    tref: f64,
    order: usize,
    plane: Plane,
    thickness: f64,
) -> Vec<f64> {
    let d = mesh.dim;
    let re = RefElement::new(d, order, 2 * order);
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let nd = d * nloc;
    let ns = if d == 2 { 3 } else { 6 };
    let n1 = mesh.n_dofs(order);
    let nc = mesh.n_cells();
    // Fixed-size cell chunks summed in exact ascending chunk/cell order so `NYX_THREADS` cannot alter bits.
    const THERMAL_CHUNK: usize = 512;
    let nchunks = nc.div_ceil(THERMAL_CHUNK).max(1);
    let par = nc >= 4000 && femcore::par::threads() > 1;
    let (re, geo) = (&re, &geo);
    let parts: Vec<(Vec<usize>, Vec<f64>)> = femcore::par::chunk_map(nchunks, par, |cid| {
        let c0 = cid * THERMAL_CHUNK;
        let c1 = (c0 + THERMAL_CHUNK).min(nc);
        let mut dofs_out = Vec::with_capacity((c1 - c0) * nd);
        let mut vals_out = Vec::with_capacity((c1 - c0) * nd);
        let (mut scratch, mut full) = (Vec::new(), Vec::new());
        let mut grad = vec![0.0; nloc * d];
        let mut b = vec![0.0; ns * nd];
        let mut fe = vec![0.0; nd];
        for c in c0..c1 {
            mesh.cell_dofs(c, order, &mut scratch);
            fe.fill(0.0);
            for q in 0..re.w.len() {
                let tq: f64 = (0..nloc).map(|a| re.n[q][a] * t_field[scratch[a]]).sum();
                let sig = thermal_stress(&c6[c], d, plane, &thermal_strain(&alpha[c], tq - tref));
                shape_gradients(re, geo, c, q, &mut grad);
                b_matrix(&grad, nloc, d, &mut b);
                for i in 0..nd {
                    let mut acc = 0.0;
                    for s in 0..ns {
                        acc += b[s * nd + i] * sig[s];
                    }
                    fe[i] += re.w[q] * acc;
                }
            }
            let sc = geo.vol[c] * if d == 2 { thickness } else { 1.0 };
            dof_layout(mesh, order, c, &mut scratch, &mut full);
            for (i, &dof) in full.iter().enumerate() {
                dofs_out.push(dof);
                vals_out.push(fe[i] * sc);
            }
        }
        (dofs_out, vals_out)
    });
    let mut f = vec![0.0; d * n1];
    for (dofs_c, vals_c) in parts {
        for (&dof, &val) in dofs_c.iter().zip(&vals_c) {
            f[dof] += val;
        }
    }
    f
}

#[allow(clippy::too_many_arguments)]
fn thermal_load_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    c6: &[M6],
    alpha: &[M3],
    t_field: &[f64],
    tref: f64,
    plane: Plane,
    thickness: f64,
    ie_domains: &ResolvedIeDomains,
    inactive: &[i32],
) -> Vec<f64> {
    let d = mixed.dim;
    let space = dof_map.space;
    let order = space.order();
    let n1 = dof_map.n_dofs;
    let nc = mixed.n_cells();
    let ns = if d == 2 { 3 } else { 6 };
    let thk = if d == 2 { thickness } else { 1.0 };
    const THERMAL_MIXED_CHUNK: usize = 256;
    let nchunks = nc.div_ceil(THERMAL_MIXED_CHUNK).max(1);
    let par = nc >= 2000 && femcore::par::threads() > 1;

    let parts: Vec<(Vec<usize>, Vec<f64>)> = femcore::par::chunk_map(nchunks, par, |cid| {
        let c0 = cid * THERMAL_MIXED_CHUNK;
        let c1 = (c0 + THERMAL_MIXED_CHUNK).min(nc);
        let mut dofs_out = Vec::new();
        let mut vals_out = Vec::new();
        let mut vals = Vec::new();
        let mut dxi = Vec::new();
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        let mut grad = Vec::new();
        let mut b = Vec::new();
        for ci in c0..c1 {
            let dom = mixed.cell_labels[ci];
            if inactive.contains(&dom) {
                continue;
            }
            let ct = mixed.cell_type(ci);
            let iso = IsoparametricCell::from_mesh(mixed, ci);
            let in_ie = ie_domains.contains(dom);
            let deg = if in_ie {
                8
            } else if iso.curved {
                2 * order + 4
            } else {
                2 * order + 2
            };
            let rule = quad_rule_mixed(ct, deg);
            let cdofs = dof_map.cell_dofs(ci);
            let nloc = cdofs.len();
            let nd = d * nloc;
            grad.resize(nloc * d, 0.0);
            b.resize(ns * nd, 0.0);
            let mut fe = vec![0.0; nd];

            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);
                lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
                let tq: f64 = (0..nloc).map(|a| vals[a] * t_field[cdofs[a]]).sum();
                if (tq - tref).abs() == 0.0 {
                    continue;
                }
                let sig = thermal_stress(&c6[ci], d, plane, &thermal_strain(&alpha[ci], tq - tref));
                let w_eff = if in_ie {
                    let ie_j = ie_domains.eval_cell_jacobian(dom, &iso, &jg, &sn, &sdn, d);
                    for a in 0..nloc {
                        let gp = jg.map_grad(dxi[a]);
                        for i in 0..d {
                            let mut acc = 0.0;
                            for k in 0..d {
                                acc += ie_j.j_inv[k][i] * gp[k];
                            }
                            grad[a * d + i] = acc;
                        }
                    }
                    wq * jg.det.abs() * ie_j.det * thk
                } else {
                    for a in 0..nloc {
                        let gp = jg.map_grad(dxi[a]);
                        grad[a * d..a * d + d].copy_from_slice(&gp[..d]);
                    }
                    wq * jg.det.abs() * thk
                };
                b_matrix(&grad, nloc, d, &mut b);
                for i in 0..nd {
                    let mut acc = 0.0;
                    for s in 0..ns {
                        acc += b[s * nd + i] * sig[s];
                    }
                    fe[i] += w_eff * acc;
                }
            }
            for k in 0..d {
                for (a, &gd) in cdofs.iter().enumerate() {
                    dofs_out.push(k * n1 + gd);
                    vals_out.push(fe[k * nloc + a]);
                }
            }
        }
        (dofs_out, vals_out)
    });

    let mut f = vec![0.0; d * n1];
    for (dofs_c, vals_c) in parts {
        for (&dof, &val) in dofs_c.iter().zip(&vals_c) {
            f[dof] += val;
        }
    }
    f
}

/// Elastic strain (3D wafer solver Voigt order `[xx, yy, zz, xy, yz, xz]`, six components, also in 2D)
/// at every local node of every cell from the displacement gradients `grad[p*d*d + i*d + k] = d u_i / d x_k`.
pub fn strain_at_nodes(
    grad: &[f64],
    nc: usize,
    nloc: usize,
    d: usize,
    c6: &[M6],
    plane: Plane,
    eth: &[[f64; 6]],
) -> Vec<[f64; 6]> {
    strain_at_nodes_with_eps_z(grad, nc, nloc, d, c6, plane, eth, 0.0)
}

fn strain_at_nodes_with_eps_z(
    grad: &[f64],
    nc: usize,
    nloc: usize,
    d: usize,
    c6: &[M6],
    plane: Plane,
    eth: &[[f64; 6]],
    eps_z: f64,
) -> Vec<[f64; 6]> {
    let mut out = vec![[0.0; 6]; nc * nloc];
    for c in 0..nc {
        for a in 0..nloc {
            let p = c * nloc + a;
            let g = &grad[p * d * d..(p + 1) * d * d];
            let mut e = [0.0; 6];
            for i in 0..d {
                e[i] = g[i * d + i];
            }
            if d == 2 && plane == Plane::Generalized {
                e[2] = eps_z;
            }
            e[3] = g[1] + g[d];
            if d == 3 {
                e[4] = g[3 + 2] + g[3 * 2 + 1];
                e[5] = g[2] + g[3 * 2];
            }
            let th = if eth.is_empty() { [0.0; 6] } else { eth[p] };
            let mut m = [0.0; 6];
            for i in 0..6 {
                m[i] = e[i] - th[i];
            }
            if d == 2 && plane == Plane::Stress && c6[c][2][2].abs() > 1e-30 {
                m[2] = -(c6[c][2][0] * m[0] + c6[c][2][1] * m[1] + c6[c][2][3] * m[3]) / c6[c][2][2];
            }
            if d == 3 {
                out[p] = m;
            } else {
                let mut w = [0.0; 6];
                for i in 0..6 {
                    w[femcore::section::PLANE_VOIGT[i]] = m[i];
                }
                out[p] = w;
            }
        }
    }
    out
}

/// Cauchy stress (solver Voigt order, six components, also in 2D) at every local node of every
/// cell from the displacement gradients `grad[p*d*d + i*d + k] = d u_i / d x_k`. `eth` holds the
/// thermal strain vector per cell node, or is empty.
pub fn stress_at_nodes(
    grad: &[f64],
    nc: usize,
    nloc: usize,
    d: usize,
    c6: &[M6],
    plane: Plane,
    eth: &[[f64; 6]],
) -> Vec<[f64; 6]> {
    stress_at_nodes_with_eps_z(grad, nc, nloc, d, c6, plane, eth, 0.0)
}

fn stress_at_nodes_with_eps_z(
    grad: &[f64],
    nc: usize,
    nloc: usize,
    d: usize,
    c6: &[M6],
    plane: Plane,
    eth: &[[f64; 6]],
    eps_z: f64,
) -> Vec<[f64; 6]> {
    let mut out = vec![[0.0; 6]; nc * nloc];
    for c in 0..nc {
        let dm = if d == 2 && plane == Plane::Stress { Some(d_matrix(&c6[c], 2, Plane::Stress)) } else { None };
        for a in 0..nloc {
            let p = c * nloc + a;
            let g = &grad[p * d * d..(p + 1) * d * d];
            let mut e = [0.0; 6];
            for i in 0..d {
                e[i] = g[i * d + i];
            }
            if d == 2 && plane == Plane::Generalized {
                e[2] = eps_z;
            }
            e[3] = g[1] + g[d]; // gamma_xy = du/dy + dv/dx
            if d == 3 {
                e[4] = g[3 + 2] + g[3 * 2 + 1]; // gamma_yz
                e[5] = g[2] + g[3 * 2]; // gamma_xz
            }
            let th = if eth.is_empty() { [0.0; 6] } else { eth[p] };
            let mut m = [0.0; 6];
            for i in 0..6 {
                m[i] = e[i] - th[i];
            }
            match &dm {
                None => {
                    for i in 0..6 {
                        out[p][i] = (0..6).map(|j| c6[c][i][j] * m[j]).sum();
                    }
                }
                Some(dm) => {
                    // plane stress: only the in-plane components carry stress
                    for (ai, &i) in INPLANE.iter().enumerate() {
                        out[p][i] = (0..3).map(|bj| dm[ai * 3 + bj] * m[INPLANE[bj]]).sum();
                    }
                }
            }
        }
    }
    out
}

/// von Mises stress of a six-component stress.
pub fn von_mises(s: &[f64; 6]) -> f64 {
    let (sx, sy, sz, sxy, syz, sxz) = (s[0], s[1], s[2], s[3], s[4], s[5]);
    (0.5 * ((sx - sy).powi(2) + (sy - sz).powi(2) + (sz - sx).powi(2)) + 3.0 * (sxy * sxy + syz * syz + sxz * sxz))
        .sqrt()
}

pub struct Setup {
    pub d: usize,
    pub n1: usize,
    pub c6: Vec<M6>,
    pub fixed: Vec<usize>,
    pub vals: Vec<f64>,
    /// Optional per-node orthonormal local-frame transforms `(node_dof, Q)` used by oblique
    /// `roller` / `pinned` boundaries (`u_global = Q u_local`, local comp 0 = normal `u . n`).
    pub(crate) rotations: Vec<(usize, [[f64; 3]; 3])>,
}

/// Builds an orthonormal `d x d` rotation matrix `Q` (stored in top-left of `[[f64; 3]; 3]`) whose
/// column 0 equals the unit normal `n_hat`, preserving any orthogonal Cartesian coordinate axis.
fn build_local_normal_frame(n_raw: [f64; 3], dim: usize) -> [[f64; 3]; 3] {
    if dim == 2 {
        let len = n_raw[0].hypot(n_raw[2]).max(1e-30);
        let nx = n_raw[0] / len;
        let nz = n_raw[2] / len;
        return [[nx, -nz, 0.0], [nz, nx, 0.0], [0.0, 0.0, 1.0]];
    }
    let len = (n_raw[0] * n_raw[0] + n_raw[1] * n_raw[1] + n_raw[2] * n_raw[2]).sqrt().max(1e-30);
    let n = [n_raw[0] / len, n_raw[1] / len, n_raw[2] / len];
    // Choose a reference axis least aligned with n (preferring y or z when orthogonal so symmetry planes stay exact).
    let mut ref_k = 0usize;
    let mut min_abs = f64::INFINITY;
    for k in [1usize, 2, 0] {
        if n[k].abs() < min_abs {
            min_abs = n[k].abs();
            ref_k = k;
        }
    }
    let mut e = [0.0; 3];
    e[ref_k] = 1.0;
    let dot = e[0] * n[0] + e[1] * n[1] + e[2] * n[2];
    let mut t1 = [e[0] - dot * n[0], e[1] - dot * n[1], e[2] - dot * n[2]];
    let t1_len = (t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]).sqrt().max(1e-30);
    t1 = [t1[0] / t1_len, t1[1] / t1_len, t1[2] / t1_len];
    let t2 = [n[1] * t1[2] - n[2] * t1[1], n[2] * t1[0] - n[0] * t1[2], n[0] * t1[1] - n[1] * t1[0]];
    [[n[0], t1[0], t2[0]], [n[1], t1[1], t2[1]], [n[2], t1[2], t2[2]]]
}

fn coord_wafer_xyz(coords: &[f64], dim: usize, dof: usize) -> [f64; 3] {
    if dim == 2 {
        [coords[dof * 2], 0.0, coords[dof * 2 + 1]]
    } else {
        [coords[dof * 3], coords[dof * 3 + 1], coords[dof * 3 + 2]]
    }
}

/// Collects essential DOF constraints and optional oblique nodal rotations for `BcKind::Roller` and
/// `BcKind::Pinned` across simplex, mixed, axisymmetric, cross-section, PML, and piezo assemblies (`H3-1`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn collect_pinned_and_oblique_constraints_with(
    dim: usize,
    n1: usize,
    bcs: &[Bc],
    n_facets: usize,
    facet_label: impl Fn(usize) -> i32,
    mut facet_geom: impl FnMut(usize) -> ([f64; 3], [f64; 3], f64),
    mut boundary_dofs_fn: impl FnMut(&[i32]) -> Vec<usize>,
    coords: &[f64],
    seen: &mut BTreeMap<usize, f64>,
    rotations: &mut Vec<(usize, [[f64; 3]; 3])>,
    allow_oblique: bool,
) -> Result<(), String> {
    let mut rots_map: BTreeMap<usize, [[f64; 3]; 3]> = rotations.iter().copied().collect();
    let axes = femcore::section::wafer_axes(dim);
    for bc in bcs {
        let is_pinned = match bc.kind {
            BcKind::Pinned => true,
            BcKind::Roller => false,
            _ => continue,
        };
        for &lbl in &bc.labels {
            let mut facets_info: Vec<([f64; 3], [f64; 3], f64)> = Vec::new();
            let mut axis: Option<usize> = None;
            let mut aligned = true;
            for f in 0..n_facets {
                if facet_label(f) != lbl {
                    continue;
                }
                let (normal, cent, area) = facet_geom(f);
                facets_info.push((normal, cent, area));
                match axis_from_normal(normal, dim) {
                    Ok(ax) => match axis {
                        Some(prev) if prev != ax => aligned = false,
                        None => axis = Some(ax),
                        _ => {}
                    },
                    Err(_) => aligned = false,
                }
            }
            if facets_info.is_empty() {
                return Err(format!("{} boundary label {lbl} selects no facets", bc.kind.name()));
            }
            let bd = boundary_dofs_fn(&[lbl]);
            if bd.is_empty() {
                continue;
            }

            let centroid = {
                let mut sum_c = [0.0; 3];
                let mut sum_a = 0.0;
                for (_, cent, area) in &facets_info {
                    let w = area.abs();
                    for k in 0..3 {
                        sum_c[k] += w * cent[k];
                    }
                    sum_a += w;
                }
                if sum_a > 1e-30 {
                    [sum_c[0] / sum_a, sum_c[1] / sum_a, sum_c[2] / sum_a]
                } else {
                    let mut mean = [0.0; 3];
                    for (_, cent, _) in &facets_info {
                        for k in 0..3 {
                            mean[k] += cent[k];
                        }
                    }
                    let inv = 1.0 / (facets_info.len() as f64);
                    [mean[0] * inv, mean[1] * inv, mean[2] * inv]
                }
            };
            let pin_dof = *bd
                .iter()
                .min_by(|&&da, &&db| {
                    let pa = coord_wafer_xyz(coords, dim, da);
                    let pb = coord_wafer_xyz(coords, dim, db);
                    let d2a =
                        (pa[0] - centroid[0]).powi(2) + (pa[1] - centroid[1]).powi(2) + (pa[2] - centroid[2]).powi(2);
                    let d2b =
                        (pb[0] - centroid[0]).powi(2) + (pb[1] - centroid[1]).powi(2) + (pb[2] - centroid[2]).powi(2);
                    d2a.total_cmp(&d2b).then_with(|| da.cmp(&db))
                })
                .unwrap();

            if aligned {
                let ax = axis.unwrap();
                let n_comp = axes
                    .iter()
                    .position(|&w| w == ax)
                    .ok_or_else(|| format!("invalid boundary normal axis {ax} for {dim}D"))?;
                if is_pinned {
                    for comp in 0..dim {
                        if comp != n_comp {
                            for &dof in &bd {
                                seen.entry(dof + comp * n1).or_insert(0.0);
                            }
                        }
                    }
                    seen.entry(pin_dof + n_comp * n1).or_insert(0.0);
                } else {
                    for &dof in &bd {
                        seen.entry(dof + n_comp * n1).or_insert(0.0);
                    }
                }
                continue;
            }

            if !allow_oblique {
                return Err(format!(
                    "oblique {} boundary (label {lbl}) is only supported in 2D/3D solid static and eigenfrequency studies",
                    bc.kind.name()
                ));
            }
            for &dof in &bd {
                let p = coord_wafer_xyz(coords, dim, dof);
                let mut best_d2 = f64::INFINITY;
                for (_, cent, _) in &facets_info {
                    let d2 = (p[0] - cent[0]).powi(2) + (p[1] - cent[1]).powi(2) + (p[2] - cent[2]).powi(2);
                    best_d2 = best_d2.min(d2);
                }
                let tol_d2 = best_d2 * 2.5 + 1e-24;
                let mut n_avg = [0.0; 3];
                for (normal, cent, area) in &facets_info {
                    let d2 = (p[0] - cent[0]).powi(2) + (p[1] - cent[1]).powi(2) + (p[2] - cent[2]).powi(2);
                    if d2 <= tol_d2 {
                        let nlen =
                            (normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]).sqrt().max(1e-30);
                        // Facets sharing a straight/smooth boundary can have opposite winding; keep coherent orientation.
                        let dot_cur = n_avg[0] * normal[0] + n_avg[1] * normal[1] + n_avg[2] * normal[2];
                        let sgn = if dot_cur < 0.0 { -1.0 } else { 1.0 };
                        let w = sgn * area.abs().max(1e-30) / nlen;
                        for k in 0..3 {
                            n_avg[k] += w * normal[k];
                        }
                    }
                }
                let q = build_local_normal_frame(n_avg, dim);
                // Convert any pre-existing zero Cartesian constraints on `dof` into rotated basis constraints,
                // or constrain additional components if two intersecting oblique boundaries share `dof`.
                let mut q_active = q;
                match rots_map.entry(dof) {
                    std::collections::btree_map::Entry::Vacant(e) => {
                        e.insert(q);
                        let mut pre_fixed_cart = [false; 3];
                        for comp in 0..dim {
                            if seen.contains_key(&(dof + comp * n1)) {
                                let val = seen.remove(&(dof + comp * n1)).unwrap_or(0.0);
                                if val == 0.0 {
                                    pre_fixed_cart[comp] = true;
                                }
                            }
                        }
                        for (comp, &is_f) in pre_fixed_cart.iter().take(dim).enumerate() {
                            if is_f {
                                for b in 0..dim {
                                    if q[comp][b].abs() > 1e-9 {
                                        seen.entry(dof + b * n1).or_insert(0.0);
                                    }
                                }
                            }
                        }
                    }
                    std::collections::btree_map::Entry::Occupied(e) => {
                        q_active = *e.get();
                    }
                }
                if is_pinned {
                    for comp in 1..dim {
                        // In existing frame `q_active`, express new tangential constraints or all-fixed at intersection.
                        if q_active == q {
                            seen.entry(dof + comp * n1).or_insert(0.0);
                        } else {
                            for b in 0..dim {
                                let mut dot = 0.0;
                                for r_i in 0..dim {
                                    dot += q[r_i][comp] * q_active[r_i][b];
                                }
                                if dot.abs() > 1e-6 {
                                    seen.entry(dof + b * n1).or_insert(0.0);
                                }
                            }
                        }
                    }
                    if dof == pin_dof {
                        if q_active == q {
                            seen.entry(dof).or_insert(0.0);
                        } else {
                            for b in 0..dim {
                                let mut dot = 0.0;
                                for r_i in 0..dim {
                                    dot += q[r_i][0] * q_active[r_i][b];
                                }
                                if dot.abs() > 1e-6 {
                                    seen.entry(dof + b * n1).or_insert(0.0);
                                }
                            }
                        }
                    }
                } else if q_active == q {
                    seen.entry(dof).or_insert(0.0);
                } else {
                    for b in 0..dim {
                        let mut dot = 0.0;
                        for r_i in 0..dim {
                            dot += q[r_i][0] * q_active[r_i][b];
                        }
                        if dot.abs() > 1e-6 {
                            seen.entry(dof + b * n1).or_insert(0.0);
                        }
                    }
                }
            }
        }
    }
    *rotations = rots_map.into_iter().collect();
    Ok(())
}

/// Convenience helper for axis-aligned `Pinned`/`Roller` constraints across secondary physics
/// modules (`axisym`, `cross_section`, `pml`, `piezo_asm`) where `n_comp_axes` maps wafer axis indices.
pub(crate) fn collect_axis_aligned_pinned_simplex(
    mesh: &Discretisation,
    order: usize,
    bcs: &[Bc],
    seen: &mut BTreeMap<usize, f64>,
) -> Result<(), String> {
    if !bcs.iter().any(|b| matches!(b.kind, BcKind::Pinned | BcKind::Roller)) {
        return Ok(());
    }
    let d = mesh.dim;
    let n1 = mesh.n_dofs(order);
    let coords = mesh.dof_coordinates(order);
    let mut rots = Vec::new();
    collect_pinned_and_oblique_constraints_with(
        d,
        n1,
        bcs,
        mesh.n_facets(),
        |f| mesh.facet_labels[f],
        |f| {
            let fv = mesh.facet(f);
            if d == 2 {
                let p0 = mesh.point(fv[0] as usize);
                let p1 = mesh.point(fv[1] as usize);
                let n = [-(p1[1] - p0[1]), 0.0, p1[0] - p0[0]];
                let c = [0.5 * (p0[0] + p1[0]), 0.0, 0.5 * (p0[1] + p1[1])];
                (n, c, n[0].hypot(n[2]))
            } else {
                let p0 = mesh.point(fv[0] as usize);
                let p1 = mesh.point(fv[1] as usize);
                let p2 = mesh.point(fv[2] as usize);
                let va = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
                let vb = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
                let n = [va[1] * vb[2] - va[2] * vb[1], va[2] * vb[0] - va[0] * vb[2], va[0] * vb[1] - va[1] * vb[0]];
                let c = [(p0[0] + p1[0] + p2[0]) / 3.0, (p0[1] + p1[1] + p2[1]) / 3.0, (p0[2] + p1[2] + p2[2]) / 3.0];
                (n, c, 0.5 * (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt())
            }
        },
        |lbls| boundary_dofs(mesh, lbls, order),
        &coords,
        seen,
        &mut rots,
        false,
    )
}

pub(crate) fn collect_axis_aligned_pinned_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    bcs: &[Bc],
    seen: &mut BTreeMap<usize, f64>,
) -> Result<(), String> {
    if !bcs.iter().any(|b| matches!(b.kind, BcKind::Pinned | BcKind::Roller)) {
        return Ok(());
    }
    let d = mixed.dim;
    let n1 = dof_map.n_dofs;
    let coords = dof_map.dof_coordinates(mixed);
    let mut rots = Vec::new();
    collect_pinned_and_oblique_constraints_with(
        d,
        n1,
        bcs,
        mixed.n_facets(),
        |f| mixed.facet_labels[f],
        |f| {
            let fv = mixed.facet(f);
            if d == 2 {
                let p0 = mixed.point(fv[0] as usize);
                let p1 = mixed.point(fv[1] as usize);
                let n = [-(p1[1] - p0[1]), 0.0, p1[0] - p0[0]];
                let c = [0.5 * (p0[0] + p1[0]), 0.0, 0.5 * (p0[1] + p1[1])];
                (n, c, n[0].hypot(n[2]))
            } else {
                let p0 = mixed.point3(fv[0] as usize);
                let p1 = mixed.point3(fv[1] as usize);
                let p2 = mixed.point3(fv[2] as usize);
                let va = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
                let vb = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
                let n = [va[1] * vb[2] - va[2] * vb[1], va[2] * vb[0] - va[0] * vb[2], va[0] * vb[1] - va[1] * vb[0]];
                let mut c = [0.0; 3];
                for &vi in fv {
                    let pv = mixed.point3(vi as usize);
                    for k in 0..3 {
                        c[k] += pv[k];
                    }
                }
                let inv = 1.0 / (fv.len() as f64);
                for k in 0..3 {
                    c[k] *= inv;
                }
                (n, c, 0.5 * (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt())
            }
        },
        |lbls| dof_map.boundary_dofs(mixed, lbls),
        &coords,
        seen,
        &mut rots,
        false,
    )
}

fn rotate_vec(v: &[f64], n1: usize, d: usize, rots: &[(usize, [[f64; 3]; 3])]) -> Vec<f64> {
    let mut out = v.to_vec();
    if rots.is_empty() {
        return out;
    }
    for &(node, ref q) in rots {
        let mut r = [0.0; 3];
        for c in 0..d {
            let mut acc = 0.0;
            for r_i in 0..d {
                acc += q[r_i][c] * v[r_i * n1 + node];
            }
            r[c] = acc;
        }
        for c in 0..d {
            out[c * n1 + node] = r[c];
        }
    }
    out
}

fn unrotate_vec_in_place(v: &mut [f64], n1: usize, d: usize, rots: &[(usize, [[f64; 3]; 3])]) {
    if rots.is_empty() {
        return;
    }
    for &(node, ref q) in rots {
        let mut g = [0.0; 3];
        for r_i in 0..d {
            let mut acc = 0.0;
            for c in 0..d {
                acc += q[r_i][c] * v[c * n1 + node];
            }
            g[r_i] = acc;
        }
        for r_i in 0..d {
            v[r_i * n1 + node] = g[r_i];
        }
    }
}

fn unrotate_complex_in_place(v: &mut [C], n1: usize, d: usize, rots: &[(usize, [[f64; 3]; 3])]) {
    if rots.is_empty() {
        return;
    }
    for &(node, ref q) in rots {
        let mut g = [c(0.0, 0.0); 3];
        for r_i in 0..d {
            let mut acc = c(0.0, 0.0);
            for c_i in 0..d {
                acc += v[c_i * n1 + node] * q[r_i][c_i];
            }
            g[r_i] = acc;
        }
        for r_i in 0..d {
            v[r_i * n1 + node] = g[r_i];
        }
    }
}

fn rotate_csr_blocks(a: &Csr, n1: usize, d: usize, rots: &[(usize, [[f64; 3]; 3])]) -> Csr {
    if rots.is_empty() || a.nnz() == 0 {
        return a.clone();
    }
    let n = d * n1;
    let mut node_rot = vec![-1isize; n1];
    for (idx, &(node, _)) in rots.iter().enumerate() {
        node_rot[node] = idx as isize;
    }
    let mut triplets: Vec<(usize, usize, f64)> = Vec::with_capacity(a.nnz());
    for row in 0..n {
        let i = row % n1;
        let cr = row / n1;
        let ri = node_rot[i];
        for p in a.indptr()[row]..a.indptr()[row + 1] {
            let col = a.indices()[p] as usize;
            let val = a.values()[p];
            if val == 0.0 {
                continue;
            }
            let j = col % n1;
            let cc = col / n1;
            let rj = node_rot[j];
            if ri < 0 && rj < 0 {
                triplets.push((row, col, val));
            } else {
                for a_comp in 0..d {
                    let ql = if ri < 0 {
                        if cr == a_comp {
                            1.0
                        } else {
                            0.0
                        }
                    } else {
                        rots[ri as usize].1[cr][a_comp]
                    };
                    if ql == 0.0 {
                        continue;
                    }
                    for b_comp in 0..d {
                        let qr = if rj < 0 {
                            if cc == b_comp {
                                1.0
                            } else {
                                0.0
                            }
                        } else {
                            rots[rj as usize].1[cc][b_comp]
                        };
                        if qr != 0.0 {
                            triplets.push((a_comp * n1 + i, b_comp * n1 + j, ql * val * qr));
                        }
                    }
                }
            }
        }
    }
    Csr::from_triplets(n, n, &triplets).unwrap()
}

fn rotate_ccsr_blocks(a: &CCsr, n1: usize, d: usize, rots: &[(usize, [[f64; 3]; 3])]) -> CCsr {
    if rots.is_empty() || a.nnz() == 0 {
        return a.clone();
    }
    let n = d * n1;
    let mut node_rot = vec![-1isize; n1];
    for (idx, &(node, _)) in rots.iter().enumerate() {
        node_rot[node] = idx as isize;
    }
    let mut triplets: Vec<(usize, usize, C)> = Vec::with_capacity(a.nnz());
    for row in 0..n {
        let i = row % n1;
        let cr = row / n1;
        let ri = node_rot[i];
        for p in a.indptr()[row]..a.indptr()[row + 1] {
            let col = a.indices()[p] as usize;
            let val = a.values()[p];
            if val.re == 0.0 && val.im == 0.0 {
                continue;
            }
            let j = col % n1;
            let cc = col / n1;
            let rj = node_rot[j];
            if ri < 0 && rj < 0 {
                triplets.push((row, col, val));
            } else {
                for a_comp in 0..d {
                    let ql = if ri < 0 {
                        if cr == a_comp {
                            1.0
                        } else {
                            0.0
                        }
                    } else {
                        rots[ri as usize].1[cr][a_comp]
                    };
                    if ql == 0.0 {
                        continue;
                    }
                    for b_comp in 0..d {
                        let qr = if rj < 0 {
                            if cc == b_comp {
                                1.0
                            } else {
                                0.0
                            }
                        } else {
                            rots[rj as usize].1[cc][b_comp]
                        };
                        if qr != 0.0 {
                            triplets.push((a_comp * n1 + i, b_comp * n1 + j, val * (ql * qr)));
                        }
                    }
                }
            }
        }
    }
    CCsr::from_triplets(n, n, &triplets).unwrap()
}

/// Setup stage (materials and essential Dirichlet constraints), supporting monomorphized [`SourceField`].
pub fn setup_with_source<const D: usize, S: SourceField<D>>(
    mesh: &Discretisation,
    spec: &Problem,
    source: &S,
) -> Result<Setup, String> {
    crate::problem::check_simplex_straight(mesh)?;
    let d = mesh.dim;
    if d != D {
        return Err(format!("SourceField<{D}> dimension does not match {d}D mesh"));
    }
    let order = spec.order;
    check_labels(mesh, &spec.bcs)?;
    let c6: Vec<M6> = problem_cell_stiffness(spec, &mesh.cell_labels)?
        .iter()
        .map(|c| femcore::section::plane_stiffness(c, d))
        .collect();
    let n1 = mesh.n_dofs(order);
    let mut seen = BTreeMap::new();
    for dof in untouched_dofs(mesh, order, d, &spec.inactive) {
        seen.insert(dof, 0.0);
    }
    let need_pin_or_oblique = spec.bcs.iter().any(|b| matches!(b.kind, BcKind::Pinned | BcKind::Roller));
    let mut rotations = Vec::new();
    let coords = if source.is_uniform() && !need_pin_or_oblique { Vec::new() } else { mesh.dof_coordinates(order) };
    for bc in &spec.bcs {
        if let BcKind::Fixed { fixed, values } = &bc.kind {
            if source.is_uniform() {
                let bd = boundary_dofs(mesh, &bc.labels, order);
                for (k, &w) in femcore::section::wafer_axes(d).iter().enumerate() {
                    if fixed[w] {
                        for &dof in &bd {
                            seen.entry(dof + k * n1).or_insert(values[w]);
                        }
                    }
                }
            } else {
                for &lbl in &bc.labels {
                    let bd = boundary_dofs(mesh, &[lbl], order);
                    for &dof in &bd {
                        let mut x = [0.0; D];
                        x.copy_from_slice(&coords[dof * D..dof * D + D]);
                        let u_bc = source.dirichlet_re(x, 0.0, lbl as u32);
                        for (k, &w) in femcore::section::wafer_axes(d).iter().enumerate() {
                            if fixed[w] {
                                seen.entry(dof + k * n1).or_insert(u_bc[k]);
                            }
                        }
                    }
                }
            }
        }
    }
    if need_pin_or_oblique {
        collect_pinned_and_oblique_constraints_with(
            d,
            n1,
            &spec.bcs,
            mesh.n_facets(),
            |f| mesh.facet_labels[f],
            |f| {
                let fv = mesh.facet(f);
                if d == 2 {
                    let p0 = mesh.point(fv[0] as usize);
                    let p1 = mesh.point(fv[1] as usize);
                    let n = [-(p1[1] - p0[1]), 0.0, p1[0] - p0[0]];
                    let c = [0.5 * (p0[0] + p1[0]), 0.0, 0.5 * (p0[1] + p1[1])];
                    let a = n[0].hypot(n[2]);
                    (n, c, a)
                } else {
                    let p0 = mesh.point(fv[0] as usize);
                    let p1 = mesh.point(fv[1] as usize);
                    let p2 = mesh.point(fv[2] as usize);
                    let va = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
                    let vb = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
                    let n =
                        [va[1] * vb[2] - va[2] * vb[1], va[2] * vb[0] - va[0] * vb[2], va[0] * vb[1] - va[1] * vb[0]];
                    let c =
                        [(p0[0] + p1[0] + p2[0]) / 3.0, (p0[1] + p1[1] + p2[1]) / 3.0, (p0[2] + p1[2] + p2[2]) / 3.0];
                    let a = 0.5 * (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
                    (n, c, a)
                }
            },
            |lbls| boundary_dofs(mesh, lbls, order),
            &coords,
            &mut seen,
            &mut rotations,
            true,
        )?;
    }
    let fixed: Vec<usize> = seen.keys().copied().collect();
    let vals: Vec<f64> = seen.values().copied().collect();
    Ok(Setup { d, n1, c6, fixed, vals, rotations })
}

pub fn setup(mesh: &Discretisation, spec: &Problem) -> Result<Setup, String> {
    match mesh.dim {
        2 => setup_with_source::<2, UniformSource>(mesh, spec, &UniformSource),
        3 => setup_with_source::<3, UniformSource>(mesh, spec, &UniformSource),
        d => Err(format!("unsupported mesh dimension {d}")),
    }
}

fn setup_mixed_with_source<const D: usize, S: SourceField<D>>(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
    ie_domains: &ResolvedIeDomains,
    source: &S,
) -> Result<Setup, String> {
    let d = mixed.dim;
    if d != D {
        return Err(format!("SourceField<{D}> dimension does not match {d}D mesh"));
    }
    mixed_check_boundary_labels(mixed, &spec.bcs)?;
    let c6: Vec<M6> = problem_cell_stiffness(spec, &mixed.cell_labels)?
        .iter()
        .map(|c| femcore::section::plane_stiffness(c, d))
        .collect();
    let n1 = dof_map.n_dofs;
    let mut seen = BTreeMap::new();
    for dof in mixed_untouched_dofs(mixed, dof_map, d, &spec.inactive) {
        seen.insert(dof, 0.0);
    }
    let need_pin_or_oblique = spec.bcs.iter().any(|b| matches!(b.kind, BcKind::Pinned | BcKind::Roller));
    let mut rotations = Vec::new();
    let coords = if source.is_uniform() && !need_pin_or_oblique { Vec::new() } else { dof_map.dof_coordinates(mixed) };
    for bc in &spec.bcs {
        if let BcKind::Fixed { fixed, values } = &bc.kind {
            if source.is_uniform() {
                let bd = dof_map.boundary_dofs(mixed, &bc.labels);
                for (k, &w) in femcore::section::wafer_axes(d).iter().enumerate() {
                    if fixed[w] {
                        for &dof in &bd {
                            seen.entry(dof + k * n1).or_insert(values[w]);
                        }
                    }
                }
            } else {
                for &lbl in &bc.labels {
                    let bd = dof_map.boundary_dofs(mixed, &[lbl]);
                    for &dof in &bd {
                        let mut x = [0.0; D];
                        x.copy_from_slice(&coords[dof * D..dof * D + D]);
                        let u_bc = source.dirichlet_re(x, 0.0, lbl as u32);
                        for (k, &w) in femcore::section::wafer_axes(d).iter().enumerate() {
                            if fixed[w] {
                                seen.entry(dof + k * n1).or_insert(u_bc[k]);
                            }
                        }
                    }
                }
            }
        }
    }
    if need_pin_or_oblique {
        collect_pinned_and_oblique_constraints_with(
            d,
            n1,
            &spec.bcs,
            mixed.n_facets(),
            |f| mixed.facet_labels[f],
            |f| {
                let fv = mixed.facet(f);
                if d == 2 {
                    let p0 = mixed.point(fv[0] as usize);
                    let p1 = mixed.point(fv[1] as usize);
                    let n = [-(p1[1] - p0[1]), 0.0, p1[0] - p0[0]];
                    let c = [0.5 * (p0[0] + p1[0]), 0.0, 0.5 * (p0[1] + p1[1])];
                    let a = n[0].hypot(n[2]);
                    (n, c, a)
                } else {
                    let p0 = mixed.point3(fv[0] as usize);
                    let p1 = mixed.point3(fv[1] as usize);
                    let p2 = mixed.point3(fv[2] as usize);
                    let va = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
                    let vb = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
                    let n =
                        [va[1] * vb[2] - va[2] * vb[1], va[2] * vb[0] - va[0] * vb[2], va[0] * vb[1] - va[1] * vb[0]];
                    let mut c = [0.0; 3];
                    for &vi in fv {
                        let pv = mixed.point3(vi as usize);
                        for k in 0..3 {
                            c[k] += pv[k];
                        }
                    }
                    let inv = 1.0 / (fv.len() as f64);
                    for k in 0..3 {
                        c[k] *= inv;
                    }
                    let a = 0.5 * (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
                    (n, c, a)
                }
            },
            |lbls| dof_map.boundary_dofs(mixed, lbls),
            &coords,
            &mut seen,
            &mut rotations,
            true,
        )?;
    }
    for dof in ie_domains.outer_clamped_dofs(mixed, dof_map, spec) {
        for k in 0..d {
            seen.entry(dof + k * n1).or_insert(0.0);
        }
    }
    let fixed: Vec<usize> = seen.keys().copied().collect();
    let vals: Vec<f64> = seen.values().copied().collect();
    Ok(Setup { d, n1, c6, fixed, vals, rotations })
}

pub struct Thermal {
    pub alpha: Vec<M3>,
    pub t: Vec<f64>,
    pub tref: f64,
}

/// Stage 3 of the real solid kernels: the displacement as one vector field `u` (flat names `|u|`, `ux`, `uz`; its values are the
/// displacement per dof), `von Mises` and the stresses under wafer names, and the same components per cell without averaging.
fn fields_of(
    mesh: &Discretisation,
    u: &[f64],
    order: usize,
    st: &Setup,
    plane: Plane,
    thermal: Option<&Thermal>,
    with_stress: bool,
    with_cell_fields: bool,
) -> (Vec<Field>, Vec<CellField>) {
    fields_of_with_eps_z(mesh, u, order, st, plane, 0.0, thermal, with_stress, with_cell_fields)
}

#[allow(clippy::too_many_arguments)]
fn fields_of_with_eps_z(
    mesh: &Discretisation,
    u: &[f64],
    order: usize,
    st: &Setup,
    plane: Plane,
    eps_z: f64,
    thermal: Option<&Thermal>,
    with_stress: bool,
    with_cell_fields: bool,
) -> (Vec<Field>, Vec<CellField>) {
    let d = st.d;
    let n1 = st.n1;
    let nloc = mesh.nloc(order);
    let nc = mesh.n_cells();
    let names = femcore::section::component_names(d);
    let comps: Vec<Vec<f64>> = (0..d).map(|k| u[k * n1..(k + 1) * n1].to_vec()).collect();
    let mut fields = vec![Field::vector("u", "m", names, &comps)];
    let mut cells = with_cell_fields.then(|| CellFields::new(mesh, order));
    if with_stress {
        let mut tl = Instant::now();
        let grad = gradients_at_nodes(mesh, u, d, order);
        lap(&mut tl, "  gradients");
        let mut eth = vec![];
        if let Some(th) = thermal {
            let mut dofs = Vec::new();
            for c in 0..nc {
                mesh.cell_dofs(c, order, &mut dofs);
                for a in 0..nloc {
                    eth.push(thermal_strain(&th.alpha[c], th.t[dofs[a]] - th.tref));
                }
            }
        }
        let s = stress_at_nodes_with_eps_z(&grad, nc, nloc, d, &st.c6, plane, &eth, eps_z);
        lap(&mut tl, "  stress at nodes");
        let vm: Vec<f64> = s.iter().map(von_mises).collect();
        fields.push(Field::scalar("von Mises", "Pa", node_average(mesh, &vm, 1, order)));
        if let Some(cf) = cells.as_mut() {
            cf.push_real("von Mises", "Pa", vm);
            for (k, ax) in names.iter().enumerate() {
                cf.push_real(
                    format!("u{ax}"),
                    "m",
                    femcore::fem::cell_values_at_nodes(mesh, &u[k * n1..(k + 1) * n1], order),
                );
            }
        }
        let idxs: &[usize] = if d == 2 { &[0, 1, 3, 2] } else { &[0, 1, 2, 3, 4, 5] };
        for &idx in idxs {
            let v: Vec<f64> = s.iter().map(|x| x[idx]).collect();
            fields.push(Field::scalar(femcore::section::stress_name(d, idx), "Pa", node_average(mesh, &v, 1, order)));
            if let Some(cf) = cells.as_mut() {
                cf.push_real(femcore::section::stress_name(d, idx), "Pa", v);
            }
        }
        let st_all = strain_at_nodes_with_eps_z(&grad, nc, nloc, d, &st.c6, plane, &eth, eps_z);
        let strain_nodal: Vec<Vec<f64>> = (0..6)
            .map(|k| {
                let v: Vec<f64> = st_all.iter().map(|x| x[k]).collect();
                node_average(mesh, &v, 1, order)
            })
            .collect();
        fields.push(Field::vector("S", "m/m", &["xx", "yy", "zz", "xy", "yz", "xz"], &strain_nodal));
    } else {
        if let Some(cf) = cells.as_mut() {
            for (k, ax) in names.iter().enumerate() {
                cf.push_real(
                    format!("u{ax}"),
                    "m",
                    femcore::fem::cell_values_at_nodes(mesh, &u[k * n1..(k + 1) * n1], order),
                );
            }
        }
        let grad = gradients_at_nodes(mesh, u, d, order);
        let st_all = strain_at_nodes_with_eps_z(&grad, nc, nloc, d, &st.c6, plane, &[], eps_z);
        let strain_nodal: Vec<Vec<f64>> = (0..6)
            .map(|k| {
                let v: Vec<f64> = st_all.iter().map(|x| x[k]).collect();
                node_average(mesh, &v, 1, order)
            })
            .collect();
        fields.push(Field::vector("S", "m/m", &["xx", "yy", "zz", "xy", "yz", "xz"], &strain_nodal));
    }
    (fields, cells.map_or_else(Vec::new, |cf| cell_fields_of(&cf)))
}

/// Gathers global nodal scalar slice `vals[0..dof_map.n_dofs]` into a cell-local array padded to
/// `stride = mixed.max_lagrange_nloc(dof_map.space)` with `f64::NAN` in inactive trailing slots `nloc..stride`.
pub(crate) fn cell_values_mixed(dof_map: &MixedLagrangeDofMap, stride: usize, vals: &[f64]) -> Vec<f64> {
    let nc = dof_map.cell_dof_offsets.len() - 1;
    let mut out = vec![f64::NAN; nc * stride];
    for mc in 0..nc {
        for (a, &gd) in dof_map.cell_dofs(mc).iter().enumerate() {
            out[mc * stride + a] = vals[gd];
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn fields_of_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    u: &[f64],
    u_unit: &str,
    order: usize,
    st: &Setup,
    plane: Plane,
    thermal: Option<&Thermal>,
    ie_domains: &ResolvedIeDomains,
    inactive: &[i32],
    with_stress: bool,
    with_cell_fields: bool,
) -> (Vec<Field>, Vec<CellField>) {
    fields_of_mixed_with_eps_z(
        mixed,
        dof_map,
        u,
        u_unit,
        order,
        st,
        plane,
        0.0,
        thermal,
        ie_domains,
        inactive,
        with_stress,
        with_cell_fields,
    )
}

#[allow(clippy::too_many_arguments)]
fn fields_of_mixed_with_eps_z(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    u: &[f64],
    u_unit: &str,
    order: usize,
    st: &Setup,
    plane: Plane,
    eps_z: f64,
    thermal: Option<&Thermal>,
    ie_domains: &ResolvedIeDomains,
    inactive: &[i32],
    with_stress: bool,
    with_cell_fields: bool,
) -> (Vec<Field>, Vec<CellField>) {
    let d = st.d;
    let n1 = st.n1;
    let nc = mixed.n_cells();
    let space = dof_map.space;
    let names = femcore::section::component_names(d);
    let stride = mixed.max_lagrange_nloc(space);

    let u_comps: Vec<Vec<f64>> = (0..d).map(|k| u[k * n1..(k + 1) * n1].to_vec()).collect();
    let mut fields = vec![Field::vector("u", u_unit, names, &u_comps)];
    let mut cells = with_cell_fields.then(|| CellFields::new_mixed(mixed, order));

    let extract_voigt_component = |all: &[[f64; 6]], idx: usize| -> Vec<f64> {
        let mut out = vec![f64::NAN; nc * stride];
        for mc in 0..nc {
            let nloc = dof_map.cell_dofs(mc).len();
            for a in 0..nloc {
                out[mc * stride + a] = all[mc * stride + a][idx];
            }
        }
        out
    };

    if with_stress {
        let mut s_all = vec![[f64::NAN; 6]; nc * stride];
        let mut st_all = vec![[f64::NAN; 6]; nc * stride];
        let mut vals = Vec::new();
        let mut dxi = Vec::new();
        let mut sn = Vec::new();
        let mut sdn = Vec::new();

        for mc in 0..nc {
            let dom = mixed.cell_labels[mc];
            let cdofs = dof_map.cell_dofs(mc);
            let nloc = cdofs.len();
            let base = mc * stride;
            if inactive.contains(&dom) {
                for a in 0..nloc {
                    s_all[base + a] = [0.0; 6];
                    st_all[base + a] = [0.0; 6];
                }
                continue;
            }
            let ct = mixed.cell_type(mc);
            let iso = IsoparametricCell::from_mesh(mixed, mc);
            let in_ie = ie_domains.contains(dom);
            let ref_nodes = lagrange_ref_nodes(ct, space);
            let mut grad_cell = vec![0.0; nloc * d * d];
            let mut eth_cell = if thermal.is_some() { Vec::with_capacity(nloc) } else { Vec::new() };

            for (a, xi) in ref_nodes.iter().enumerate() {
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);
                lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
                let mut g_phys = [[0.0; 3]; 3];
                for (b_idx, &gd) in cdofs.iter().enumerate() {
                    let gp = jg.map_grad(dxi[b_idx]);
                    for i in 0..d {
                        let ui = u[i * n1 + gd];
                        for k in 0..d {
                            g_phys[i][k] += ui * gp[k];
                        }
                    }
                }
                if in_ie {
                    let ie_j = ie_domains.eval_cell_jacobian(dom, &iso, &jg, &sn, &sdn, d);
                    for i in 0..d {
                        for m in 0..d {
                            let mut acc = 0.0;
                            for k in 0..d {
                                acc += g_phys[i][k] * ie_j.j_inv[k][m];
                            }
                            grad_cell[a * d * d + i * d + m] = acc;
                        }
                    }
                } else {
                    for i in 0..d {
                        for m in 0..d {
                            grad_cell[a * d * d + i * d + m] = g_phys[i][m];
                        }
                    }
                }
                if let Some(th) = thermal {
                    eth_cell.push(thermal_strain(&th.alpha[mc], th.t[cdofs[a]] - th.tref));
                }
            }
            let cell_stress =
                stress_at_nodes_with_eps_z(&grad_cell, 1, nloc, d, &st.c6[mc..mc + 1], plane, &eth_cell, eps_z);
            let cell_strain =
                strain_at_nodes_with_eps_z(&grad_cell, 1, nloc, d, &st.c6[mc..mc + 1], plane, &eth_cell, eps_z);
            s_all[base..base + nloc].copy_from_slice(&cell_stress[..nloc]);
            st_all[base..base + nloc].copy_from_slice(&cell_strain[..nloc]);
        }

        let mut vm_padded = vec![f64::NAN; nc * stride];
        for mc in 0..nc {
            let nloc = dof_map.cell_dofs(mc).len();
            for a in 0..nloc {
                vm_padded[mc * stride + a] = von_mises(&s_all[mc * stride + a]);
            }
        }
        fields.push(Field::scalar("von Mises", "Pa", node_average_mixed(mixed, &vm_padded, 1, space)));
        if let Some(cf) = cells.as_mut() {
            cf.push_real("von Mises", "Pa", vm_padded);
            for (k, ax) in names.iter().enumerate() {
                cf.push_real(format!("u{ax}"), u_unit, cell_values_mixed(dof_map, stride, &u[k * n1..(k + 1) * n1]));
            }
        }

        let idxs: &[usize] = if d == 2 { &[0, 1, 3, 2] } else { &[0, 1, 2, 3, 4, 5] };
        for &idx in idxs {
            let sname = femcore::section::stress_name(d, idx);
            let comp_padded = extract_voigt_component(&s_all, idx);
            fields.push(Field::scalar(sname, "Pa", node_average_mixed(mixed, &comp_padded, 1, space)));
            if let Some(cf) = cells.as_mut() {
                cf.push_real(sname, "Pa", comp_padded);
            }
        }
        let strain_nodal: Vec<Vec<f64>> = (0..6)
            .map(|k| {
                let comp_padded = extract_voigt_component(&st_all, k);
                node_average_mixed(mixed, &comp_padded, 1, space)
            })
            .collect();
        fields.push(Field::vector("S", "m/m", &["xx", "yy", "zz", "xy", "yz", "xz"], &strain_nodal));
    } else {
        if let Some(cf) = cells.as_mut() {
            for (k, ax) in names.iter().enumerate() {
                cf.push_real(format!("u{ax}"), u_unit, cell_values_mixed(dof_map, stride, &u[k * n1..(k + 1) * n1]));
            }
        }
        let mut st_all = vec![[f64::NAN; 6]; nc * stride];
        let (mut vals, mut dxi, mut sn, mut sdn) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for mc in 0..nc {
            let dom = mixed.cell_labels[mc];
            let cdofs = dof_map.cell_dofs(mc);
            let nloc = cdofs.len();
            let base = mc * stride;
            if inactive.contains(&dom) {
                for a in 0..nloc {
                    st_all[base + a] = [0.0; 6];
                }
                continue;
            }
            let ct = mixed.cell_type(mc);
            let iso = IsoparametricCell::from_mesh(mixed, mc);
            let ref_nodes = lagrange_ref_nodes(ct, space);
            let mut grad_cell = vec![0.0; nloc * d * d];
            for (a, xi) in ref_nodes.iter().enumerate() {
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);
                lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
                let mut g_phys = [[0.0; 3]; 3];
                for (b_idx, &gd) in cdofs.iter().enumerate() {
                    let gp = jg.map_grad(dxi[b_idx]);
                    for i in 0..d {
                        let ui = u[i * n1 + gd];
                        for k in 0..d {
                            g_phys[i][k] += ui * gp[k];
                        }
                    }
                }
                for i in 0..d {
                    for m in 0..d {
                        grad_cell[a * d * d + i * d + m] = g_phys[i][m];
                    }
                }
            }
            let cell_strain = strain_at_nodes_with_eps_z(&grad_cell, 1, nloc, d, &st.c6[mc..mc + 1], plane, &[], eps_z);
            st_all[base..base + nloc].copy_from_slice(&cell_strain[..nloc]);
        }
        let strain_nodal: Vec<Vec<f64>> = (0..6)
            .map(|k| {
                let comp_padded = extract_voigt_component(&st_all, k);
                node_average_mixed(mixed, &comp_padded, 1, space)
            })
            .collect();
        fields.push(Field::vector("S", "m/m", &["xx", "yy", "zz", "xy", "yz", "xz"], &strain_nodal));
    }
    (fields, cells.map(|cf| cell_fields_of(&cf)).unwrap_or_default())
}

/// Stage 3 of the complex-frequency solid kernels (PML, Floquet, low-reflecting): the mode shape `u` over all dofs
/// (component blocks) with its largest component made real and of unit modulus, as the plot fields `|u|` and `Re u{x,z}` (scalars: the
/// vector `Re u` would add a norm `|Re u|` that the pre-restructure results do not have), and the complex components per cell.
pub(crate) fn complex_mode_fields(mesh: &Discretisation, order: usize, u: &[C]) -> (Vec<Field>, CellFields) {
    let (d, n1) = (mesh.dim, mesh.n_dofs(order));
    let big = u.iter().cloned().fold(c(0.0, 0.0), |m, z| if z.norm() > m.norm() { z } else { m });
    let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
    let scale = 1.0 / big.norm().max(1e-300);
    let mag: Vec<f64> = (0..n1).map(|a| (0..d).map(|k| u[k * n1 + a].norm_sqr()).sum::<f64>().sqrt() * scale).collect();
    let mut fields = vec![Field::scalar("|u|", "a.u.", mag)];
    let mut cells = CellFields::new(mesh, order);
    let nloc = mesh.nloc(order);
    for (comp, ax) in femcore::section::component_names(d).iter().enumerate() {
        let v: Vec<f64> = (0..n1).map(|a| (u[comp * n1 + a] * rot * scale).re).collect();
        fields.push(Field::scalar(format!("Re u{ax}"), "a.u.", v));
        let (mut re_c, mut im_c) =
            (Vec::with_capacity(mesh.n_cells() * nloc), Vec::with_capacity(mesh.n_cells() * nloc));
        let mut dofs = Vec::new();
        for cell in 0..mesh.n_cells() {
            mesh.cell_dofs(cell, order, &mut dofs);
            for &dof in dofs.iter().take(nloc) {
                let z = u[comp * n1 + dof] * rot * scale;
                re_c.push(z.re);
                im_c.push(z.im);
            }
        }
        cells.push_complex(format!("u{ax}"), "a.u.", re_c, im_c);
    }
    (fields, cells)
}

/// Stage-3 complex-frequency mode fields emitted directly on [`MixedDiscretisation`].
pub(crate) fn complex_mode_fields_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    order: usize,
    u: &[C],
) -> (Vec<Field>, Vec<CellField>) {
    let d = mixed.dim;
    let n1 = dof_map.n_dofs;
    let big = u.iter().cloned().fold(c(0.0, 0.0), |m, z| if z.norm() > m.norm() { z } else { m });
    let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
    let scale = 1.0 / big.norm().max(1e-300);

    let mag: Vec<f64> = (0..n1).map(|a| (0..d).map(|k| u[k * n1 + a].norm_sqr()).sum::<f64>().sqrt() * scale).collect();
    let mut fields = vec![Field::scalar("|u|", "a.u.", mag)];
    let mut cells = CellFields::new_mixed(mixed, order);
    let stride = mixed.max_lagrange_nloc(dof_map.space);

    for (comp, ax) in femcore::section::component_names(d).iter().enumerate() {
        let mut re_block = Vec::with_capacity(n1);
        let mut im_block = Vec::with_capacity(n1);
        for a in 0..n1 {
            let z = u[comp * n1 + a] * rot * scale;
            re_block.push(z.re);
            im_block.push(z.im);
        }
        fields.push(Field::scalar(format!("Re u{ax}"), "a.u.", re_block.clone()));
        let re_c = cell_values_mixed(dof_map, stride, &re_block);
        let im_c = cell_values_mixed(dof_map, stride, &im_block);
        cells.push_complex(format!("u{ax}"), "a.u.", re_c, im_c);
    }
    (fields, cell_fields_of(&cells))
}

/// Stage 2 of the real solid eigenfrequency kernel: the `nm` eigenpairs of `K u = w^2 M u` on the free dofs nearest the
/// search frequency (shift-invert Lanczos; for the lowest modes of a large problem LOBPCG with a multigrid
/// preconditioner, with a factorisation as the fallback), and a note on which route was taken.
/// Stage 2 of real eigenfrequencies on `SimplexMesh` (`solve_real_modes`): backward-compatible 2-tuple wrapper.
#[allow(clippy::too_many_arguments)]
pub fn solve_real_modes(
    mesh: &Discretisation,
    spec: &Problem,
    st: &Setup,
    k: &Csr,
    m: &Csr,
    free: &[usize],
    nm: usize,
    f_search: f64,
) -> Result<(EigPairs, Option<String>), String> {
    let (pairs, note, _) = solve_real_modes_ex(mesh, spec, st, k, m, free, nm, f_search)?;
    Ok((pairs, note))
}

#[allow(clippy::too_many_arguments)]
fn solve_real_modes_ex(
    mesh: &Discretisation,
    spec: &Problem,
    st: &Setup,
    k: &Csr,
    m: &Csr,
    free: &[usize],
    nm: usize,
    f_search: f64,
) -> Result<(EigPairs, Option<String>, &'static str), String> {
    let dim = st.d;
    let order = spec.order;
    solve_real_modes_with_amg(mesh.dim, free, st, k, m, nm, f_search, spec, |shifted_full| {
        femcore::fem::AmgSystem::new(mesh, order, dim, shifted_full, &st.fixed)
    })
}

#[allow(clippy::too_many_arguments)]
fn solve_real_modes_mixed_ex(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
    st: &Setup,
    k: &Csr,
    m: &Csr,
    free: &[usize],
    nm: usize,
    f_search: f64,
) -> Result<(EigPairs, Option<String>, &'static str), String> {
    let dim = st.d;
    solve_real_modes_with_amg(mixed.dim, free, st, k, m, nm, f_search, spec, |shifted_full| {
        let coords = dof_map.dof_coordinates(mixed);
        let opts = femcore::linalg::amg_elastic::AmgOptions { line_smooth: true, ..Default::default() };
        femcore::fem::AmgSystem::new_from_coords(mixed.dim, &coords, mixed.dim, dim, shifted_full, &st.fixed, opts)
    })
}

pub(crate) fn zero_search_negative_shift_with<T: femcore::linalg::Scalar>(
    k: &femcore::linalg::csr::Csr<T>,
    m: &femcore::linalg::csr::Csr<T>,
    abs: fn(&T) -> f64,
) -> f64 {
    let diag_sum = |a: &femcore::linalg::csr::Csr<T>| -> f64 {
        let mut s = 0.0_f64;
        for r in 0..a.nrows() {
            for idx in a.indptr()[r]..a.indptr()[r + 1] {
                if a.indices()[idx] as usize == r {
                    s += abs(&a.values()[idx]);
                }
            }
        }
        s
    };
    let (k_sum, m_sum) = (diag_sum(k), diag_sum(m));
    if m_sum > 0.0 && k_sum > 0.0 {
        -(1e-10 * (k_sum / m_sum)).max(1.0)
    } else {
        -1.0
    }
}

#[allow(clippy::too_many_arguments)]
fn solve_real_modes_with_amg(
    mesh_dim: usize,
    free: &[usize],
    st: &Setup,
    k: &Csr,
    m: &Csr,
    nm: usize,
    f_search: f64,
    spec: &Problem,
    build_amg: impl FnOnce(&Csr) -> Result<femcore::fem::AmgSystem, String>,
) -> Result<(EigPairs, Option<String>, &'static str), String> {
    let k_rot = if st.rotations.is_empty() {
        std::borrow::Cow::Borrowed(k)
    } else {
        std::borrow::Cow::Owned(rotate_csr_blocks(k, st.n1, st.d, &st.rotations))
    };
    let m_rot = if st.rotations.is_empty() {
        std::borrow::Cow::Borrowed(m)
    } else {
        std::borrow::Cow::Owned(rotate_csr_blocks(m, st.n1, st.d, &st.rotations))
    };
    let kff = k_rot.submatrix(free, free);
    let mff = m_rot.submatrix(free, free);
    let mut eig_note: Option<String> = None;
    let sigma = if f_search > 0.0 {
        (2.0 * std::f64::consts::PI * f_search).powi(2)
    } else if !(0..st.d).all(|comp| st.fixed.iter().filter(|&&dof| dof / st.n1.max(1) == comp).take(2).count() >= 2)
        || crate::diag::estimate_omega2_scale(&kff, &mff) < 1e4
    {
        crate::diag::zero_search_shift(&kff, &mff)
    } else {
        -1.0
    };
    // for the lowest modes (shift below the spectrum) K - sigma M is positive definite and large
    // 3D problems are solved with multigrid-preconditioned CG instead of a sparse factorisation
    let big = if mesh_dim == 3 {
        free.len() > femcore::fem::LOBPCG_MIN_FREE
    } else {
        free.len() > femcore::fem::AMG_THRESHOLD
    };
    let es = spec.eigen_solver.as_str();
    let use_mixed_fp32 = es == "mixed_fp32";
    let prestress_pos_diag = !spec.prestress || kff.diagonal().iter().all(|&d| d > 0.0);
    let can_amg = st.rotations.is_empty() && prestress_pos_diag;
    let want_amg = if use_mixed_fp32 || es == "direct" || !st.rotations.is_empty() {
        false
    } else if matches!(es, "amg_lobpcg" | "iterative") {
        if sigma > 0.0 {
            eig_note = Some(format!(
                "solver '{es}' requires f_search = 0 (SPD lowest modes); using shift-invert factorisation near {f_search:.3e} Hz"
            ));
        } else if spec.prestress && !prestress_pos_diag {
            eig_note = Some(format!(
                "solver '{es}' encountered non-positive prestressed stiffness diagonal; using indefinite shift-invert factorisation"
            ));
        }
        f_search <= 0.0 && can_amg
    } else {
        match spec.solver {
            LinearSolver::Direct => false,
            LinearSolver::Iterative => f_search <= 0.0 && can_amg,
            LinearSolver::Auto => f_search <= 0.0 && can_amg && big,
        }
    };
    let eig_solve = |kff: &Csr, mff: &Csr| -> Result<(EigPairs, &'static str), String> {
        if use_mixed_fp32 {
            Ok((eigs_sym_indefinite_mixed(kff, mff, sigma, nm, &EigOpts::default(), None)?, "mixed_fp32_real"))
        } else if spec.prestress {
            Ok((eigs_sym_indefinite(kff, mff, sigma, nm, &EigOpts::default(), None)?, "shift_invert_lanczos"))
        } else {
            Ok((eigs_sym(kff, mff, sigma, nm, &EigOpts::default(), None)?, "shift_invert_lanczos"))
        }
    };
    let (pairs, solver_kind) = if want_amg {
        // no factorisation: block preconditioned CG (LOBPCG) with one multigrid cycle as preconditioner
        let shifted_full = k_rot.add_scaled(&m_rot, -sigma);
        match build_amg(&shifted_full) {
            Ok(sys) => {
                let factor = sys.convergence_factor();
                let force_amg = !spec.prestress
                    && (matches!(es, "amg_lobpcg" | "iterative") || spec.solver == LinearSolver::Iterative);
                let use_amg = force_amg
                    || factor <= femcore::fem::LOBPCG_MAX_FACTOR
                    || free.len() > femcore::fem::FACTORISE_MAX_FREE;
                if use_amg {
                    let guard = !force_amg;
                    let res = lobpcg_guarded(
                        &kff,
                        &mff,
                        nm,
                        nm.clamp(4, 8),
                        &|r: &[f64]| sys.precondition_free(r),
                        1e-8,
                        400,
                        guard,
                    );
                    match res {
                        Ok(r)
                            if (r.converged || force_amg)
                                && (!spec.prestress || r.values.iter().all(|&v| v.is_finite() && v > 0.0)) =>
                        {
                            eig_note = Some(format!(
                                "LOBPCG with AMG preconditioner: {} levels {:?}, convergence factor {:.2}, setup {:.1} s{}",
                                sys.n_levels(),
                                sys.sizes(),
                                factor,
                                sys.setup_seconds,
                                if r.converged { "" } else { " (not fully converged)" }
                            ));
                            (r, "lobpcg_amg")
                        }
                        Err(e) if e.starts_with(STALLED) => {
                            eig_note = Some(format!("{e}; used a sparse factorisation instead"));
                            eig_solve(&kff, &mff)?
                        }
                        _ => eig_solve(&kff, &mff)?,
                    }
                } else {
                    eig_note = Some(format!(
                        "multigrid converges slowly here (factor {factor:.2}), used a sparse factorisation"
                    ));
                    eig_solve(&kff, &mff)?
                }
            }
            Err(_) if spec.prestress => {
                eig_note = Some(
                    "AMG setup failed on prestressed system; used an indefinite shift-invert factorisation".into(),
                );
                eig_solve(&kff, &mff)?
            }
            Err(e) => return Err(e),
        }
    } else {
        eig_solve(&kff, &mff)?
    };
    Ok((pairs, eig_note, solver_kind))
}

/// Selects the `n_modes` eigenvalues closest to `f_search` when `f_search > 0`, then sorts kept modes ascending by frequency.
pub(crate) fn sort_and_truncate_by_shift<T>(
    items: &mut Vec<T>,
    n_modes: usize,
    f_search: f64,
    freq_of: impl Fn(&T) -> f64,
) {
    if f_search > 0.0 && items.len() > n_modes {
        items.sort_by(|a, b| (freq_of(a) - f_search).abs().total_cmp(&(freq_of(b) - f_search).abs()));
        items.truncate(n_modes);
    }
    items.sort_by(|a, b| freq_of(a).total_cmp(&freq_of(b)));
    items.truncate(n_modes);
}

pub(crate) fn filter_real_modes_by_min_freq(
    values: &[f64],
    nm: usize,
    min_freq_hz: f64,
    f_search: f64,
) -> Result<Vec<usize>, String> {
    let mut order_idx: Vec<usize> = (0..values.len()).collect();
    if min_freq_hz > 0.0 {
        order_idx.retain(|&i| {
            let freq = values[i].max(0.0).sqrt() / (2.0 * std::f64::consts::PI);
            freq >= min_freq_hz
        });
        if order_idx.is_empty() {
            return Err(format!("no eigenfrequencies >= min_freq_hz = {min_freq_hz:.3e} Hz converged near the shift"));
        }
    }
    sort_and_truncate_by_shift(&mut order_idx, nm, f_search, |&i| {
        values[i].max(0.0).sqrt() / (2.0 * std::f64::consts::PI)
    });
    Ok(order_idx)
}

#[allow(clippy::too_many_arguments)]
fn solve_pert_rayleigh_from_real_modes<F>(
    spec: &Problem,
    d: usize,
    n: usize,
    free: &[usize],
    k: &Csr,
    m: &Csr,
    k_im: Option<&Csr>,
    c_visc: Option<&Csr>,
    pairs: &EigPairs,
    kept_idx: &[usize],
    solver_kind: &str,
    eig_note: Option<&str>,
    prestress_vm: Option<f64>,
    m1_l2: Option<&Csr>,
    prestress_mats: Option<(&Csr, &Csr)>,
    rotations: &[(usize, [[f64; 3]; 3])],
    split_fn: Option<&dyn Fn(&[C]) -> (f64, f64)>,
    t0: Instant,
    make_fields: F,
) -> Result<Option<SolveResult>, String>
where
    F: FnMut(&[C]) -> (Vec<Field>, Vec<CellField>),
{
    let n1 = n / d;
    let dot = |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).map(|(&x, &y)| x * y).sum() };
    let k_rot = if rotations.is_empty() {
        std::borrow::Cow::Borrowed(k)
    } else {
        std::borrow::Cow::Owned(rotate_csr_blocks(k, n1, d, rotations))
    };
    let m_rot = if rotations.is_empty() {
        std::borrow::Cow::Borrowed(m)
    } else {
        std::borrow::Cow::Owned(rotate_csr_blocks(m, n1, d, rotations))
    };
    let ki_rot = k_im.map(|a| {
        if rotations.is_empty() {
            std::borrow::Cow::Borrowed(a)
        } else {
            std::borrow::Cow::Owned(rotate_csr_blocks(a, n1, d, rotations))
        }
    });
    let cv_rot = c_visc.map(|a| {
        if rotations.is_empty() {
            std::borrow::Cow::Borrowed(a)
        } else {
            std::borrow::Cow::Owned(rotate_csr_blocks(a, n1, d, rotations))
        }
    });
    let k_ff = k_rot.submatrix(free, free);
    let m_ff = m_rot.submatrix(free, free);
    let ki_ff = ki_rot.as_ref().map(|a| a.submatrix(free, free));
    let cv_ff = cv_rot.as_ref().map(|a| a.submatrix(free, free));

    let omegas: Vec<f64> = kept_idx.iter().map(|&i| pairs.values[i].max(0.0).sqrt()).collect();
    let mut freqs = Vec::with_capacity(kept_idx.len());
    let mut vecs_c = Vec::with_capacity(kept_idx.len());
    let mut res = Vec::with_capacity(kept_idx.len());

    let mut pos = 0usize;
    while pos < kept_idx.len() {
        let w0 = omegas[pos];
        let mut end = pos + 1;
        while end < kept_idx.len() {
            let wi = omegas[end];
            if (wi - w0).abs() / w0.max(wi).max(1.0) >= 1e-3 {
                break;
            }
            end += 1;
        }
        let r = end - pos;
        let mut q_basis: Vec<Vec<f64>> = Vec::with_capacity(r);
        let mut mq_basis: Vec<Vec<f64>> = Vec::with_capacity(r);
        for &k_idx in &kept_idx[pos..end] {
            let mut v = pairs.vectors[k_idx].clone();
            for _pass in 0..2 {
                for (qb, mqb) in q_basis.iter().zip(&mq_basis) {
                    let coeff = dot(&v, mqb);
                    for (x, &qv) in v.iter_mut().zip(qb) {
                        *x -= coeff * qv;
                    }
                }
            }
            let mut mv = m_ff.matvec(&v);
            let norm = dot(&v, &mv).max(0.0).sqrt();
            if norm > 1e-30 {
                let inv = 1.0 / norm;
                v.iter_mut().for_each(|x| *x *= inv);
                mv.iter_mut().for_each(|x| *x *= inv);
                q_basis.push(v);
                mq_basis.push(mv);
            }
        }
        let rc = q_basis.len();
        if rc == 0 {
            pos = end;
            continue;
        }
        let kq: Vec<Vec<f64>> = q_basis.iter().map(|q| k_ff.matvec(q)).collect();
        let k_diag: Vec<f64> = q_basis.iter().zip(&kq).map(|(q, kqv)| dot(q, kqv)).collect();
        let omega_bar = omegas[pos..end].iter().sum::<f64>() / r as f64;
        let ki_q: Option<Vec<Vec<f64>>> = ki_ff.as_ref().map(|a| q_basis.iter().map(|q| a.matvec(q)).collect());
        let cv_q: Option<Vec<Vec<f64>>> = cv_ff.as_ref().map(|a| q_basis.iter().map(|q| a.matvec(q)).collect());

        let mut d_mat = vec![0.0; rc * rc];
        for a in 0..rc {
            for b in 0..=a {
                let mut val = 0.0;
                if let Some(ref kqv) = ki_q {
                    val += dot(&q_basis[a], &kqv[b]);
                }
                if let Some(ref cqv) = cv_q {
                    val += omega_bar * dot(&q_basis[a], &cqv[b]);
                }
                d_mat[a * rc + b] = val;
                d_mat[b * rc + a] = val;
            }
        }

        let k_mean = k_diag.iter().sum::<f64>() / rc as f64;
        let k_spread = k_diag.iter().copied().fold(f64::NEG_INFINITY, f64::max)
            - k_diag.iter().copied().fold(f64::INFINITY, f64::min);
        let use_subspace_diag = rc > 1 && k_spread <= 1e-5 * k_mean.abs().max(1.0);
        if use_subspace_diag {
            let (deltas, evecs) = dense_eigh(&d_mat, rc)?;
            let nf = free.len();
            for a in 0..rc {
                let mut rot = vec![0.0; nf];
                for b in 0..rc {
                    let w = evecs[a][b];
                    if w != 0.0 {
                        for i in 0..nf {
                            rot[i] += w * q_basis[b][i];
                        }
                    }
                }
                let mut k_eff = 0.0;
                for b in 0..rc {
                    k_eff += evecs[a][b] * dot(&rot, &kq[b]);
                }
                let mut f = c(k_eff.max(0.0), deltas[a]).sqrt() / (2.0 * std::f64::consts::PI);
                if f.re < 0.0 {
                    f = -f;
                }
                freqs.push(f);
                vecs_c.push(rot.into_iter().map(|x| c(x, 0.0)).collect());
                res.push(pairs.residuals.get(kept_idx[pos + a]).copied().unwrap_or(0.0));
            }
        } else {
            for a in 0..rc {
                let delta = d_mat[a * rc + a];
                let mut f = c(k_diag[a].max(0.0), delta).sqrt() / (2.0 * std::f64::consts::PI);
                if f.re < 0.0 {
                    f = -f;
                }
                freqs.push(f);
                vecs_c.push(q_basis[a].iter().map(|&x| c(x, 0.0)).collect());
                res.push(pairs.residuals.get(kept_idx[pos + a]).copied().unwrap_or(0.0));
            }
        }
        pos = end;
    }

    let min_q = freqs
        .iter()
        .filter(|f| f.re > 0.0 && f.im.abs() > 0.0)
        .map(|f| f.re / (2.0 * f.im.abs()))
        .fold(f64::INFINITY, f64::min);
    if spec.damping == DampingMode::Auto && min_q < 100.0 {
        return Ok(None);
    }

    let note = if let Some(en) = eig_note {
        format!(
            "perturbative Rayleigh damping (intrinsic material loss/viscosity, Q_min = {min_q:.2e}; {en}; set damping='off' to treat materials as lossless)"
        )
    } else {
        format!(
            "perturbative Rayleigh damping (intrinsic material loss/viscosity, Q_min = {min_q:.2e}; set damping='off' to treat materials as lossless)"
        )
    };
    Ok(Some(build_damped_eigen_result_ex(
        spec.order,
        d,
        n,
        free,
        &freqs,
        &vecs_c,
        &res,
        solver_kind,
        pairs.converged,
        pairs.dim,
        pairs.restarts,
        Some(&note),
        prestress_vm,
        m1_l2,
        prestress_mats,
        rotations,
        split_fn,
        t0,
        make_fields,
    )))
}

/// Stage 1 of the static solid kernel: the load vector (boundary tractions in wafer axes, thermal expansion) next to the
/// stiffness matrix. A static problem needs a fixed boundary.
pub struct StaticAssembly {
    pub k: Csr,
    pub f: Vec<f64>,
    pub thermal: Option<Thermal>,
}

fn simplex_outward_normal<const D: usize>(mesh: &Discretisation, fv: &[u32], ci: usize) -> [f64; D] {
    let pt = |v: u32| -> [f64; 3] {
        let p = mesh.point(v as usize);
        [p[0], p[1], if D == 3 { p[2] } else { 0.0 }]
    };
    let n3 = if D == 2 {
        let (a, b) = (pt(fv[0]), pt(fv[1]));
        [b[1] - a[1], -(b[0] - a[0]), 0.0]
    } else {
        let (a, b, c) = (pt(fv[0]), pt(fv[1]), pt(fv[2]));
        let (u, v) = ([b[0] - a[0], b[1] - a[1], b[2] - a[2]], [c[0] - a[0], c[1] - a[1], c[2] - a[2]]);
        [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    };
    let len = (n3[0] * n3[0] + n3[1] * n3[1] + n3[2] * n3[2]).sqrt().max(1e-300);
    let mut n_out = [0.0; D];
    for k in 0..D {
        n_out[k] = n3[k] / len;
    }
    let cv = mesh.cell(ci);
    if let Some(&v_opp) = cv.iter().find(|v| !fv.contains(v)) {
        let opp = pt(v_opp);
        let mut fc = [0.0; D];
        for &v in fv {
            let pv = mesh.point(v as usize);
            for k in 0..D {
                fc[k] += pv[k] / fv.len() as f64;
            }
        }
        let dot: f64 = (0..D).map(|k| (fc[k] - opp[k]) * n_out[k]).sum();
        if dot < 0.0 {
            for nk in &mut n_out {
                *nk = -*nk;
            }
        }
    }
    n_out
}

#[inline]
fn eval_traction_wafer(comps: &[CompiledTraction; 3], p: &[f64], d: usize) -> Result<[f64; 3], String> {
    let (x, y, z) = if d == 2 { (p[0], 0.0, p[1]) } else { (p[0], p[1], p[2]) };
    let r = x.hypot(y);
    let mut out = [0.0; 3];
    for (comp, &w) in femcore::section::wafer_axes(d).iter().enumerate() {
        if !comps[w].is_zero() {
            out[comp] = comps[w].eval(x, y, z, r)?;
        }
    }
    Ok(out)
}

/// Integrates all constant (`BcKind::Load`) and formula (`BcKind::LoadExpr`) boundary tractions
/// onto `f` (`>= d * n1` block layout, components `0..d`) on `SimplexMesh` (`O4-2`).
pub(crate) fn add_load_bcs_simplex(
    mesh: &Discretisation,
    bcs: &[Bc],
    thk_scale: f64,
    order: usize,
    f: &mut [f64],
) -> Result<(), String> {
    let d = mesh.dim;
    let n1 = mesh.n_dofs(order);
    let f_mech = &mut f[..d * n1];
    let deg = (2 * order + 4).max(6);
    let (ft, ref_fac_inv) = if d == 2 { (FacetType::Edge2, 0.5) } else { (FacetType::Tri3, 2.0) };
    let frule = facet_rule_mixed(ft, deg);
    let mut dofs = Vec::new();
    for bc in bcs {
        let Some(comps) = bc.kind.compile_load()? else { continue };
        let has_expr = comps.iter().any(CompiledTraction::is_expr);
        if !has_expr {
            for (comp, &w) in femcore::section::wafer_axes(d).iter().enumerate() {
                let tc = comps[w].eval(0.0, 0.0, 0.0, 0.0)? * thk_scale;
                if tc != 0.0 {
                    add_boundary_load(mesh, &bc.labels, &|_| tc, order, f_mech, d, comp);
                }
            }
            continue;
        }
        for fc in facets_with(mesh, &bc.labels) {
            let fv = mesh.facet(fc);
            let area = facet_measure(mesh, fc);
            if area <= 0.0 {
                continue;
            }
            mesh.facet_dofs(fc, order, &mut dofs);
            for (xi, &wq) in frule.pts.iter().zip(&frule.w) {
                let lam = if d == 2 {
                    vec![0.5 * (1.0 - xi[0]), 0.5 * (1.0 + xi[0])]
                } else {
                    vec![1.0 - xi[0] - xi[1], xi[0], xi[1]]
                };
                let mut x_q = [0.0; 3];
                for (i, &v) in fv.iter().enumerate() {
                    let pv = mesh.point(v as usize);
                    for k in 0..d {
                        x_q[k] += lam[i] * pv[k];
                    }
                }
                let tr = eval_traction_wafer(&comps, &x_q[..d], d)?;
                let (nv, _) = shape(&lam, order);
                let w_fac = wq * ref_fac_inv * area * thk_scale;
                for (a, &gd) in dofs.iter().enumerate() {
                    let wa = w_fac * nv[a];
                    for comp in 0..d {
                        f_mech[comp * n1 + gd] += wa * tr[comp];
                    }
                }
            }
        }
    }
    Ok(())
}

/// Integrates all constant (`BcKind::Load`) and formula (`BcKind::LoadExpr`) boundary tractions
/// onto `f` (`>= d * n1` block layout, components `0..d`) on [`MixedDiscretisation`] (`O4-2`).
pub(crate) fn add_load_bcs_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    bcs: &[Bc],
    thk_scale: f64,
    f: &mut [f64],
) -> Result<(), String> {
    let d = mixed.dim;
    let n1 = dof_map.n_dofs;
    let f_mech = &mut f[..d * n1];
    let order = dof_map.space.order();
    let mut dofs = Vec::new();
    for bc in bcs {
        let Some(comps) = bc.kind.compile_load()? else { continue };
        let has_expr = comps.iter().any(CompiledTraction::is_expr);
        if !has_expr {
            for (comp, &w) in femcore::section::wafer_axes(d).iter().enumerate() {
                let tc = comps[w].eval(0.0, 0.0, 0.0, 0.0)? * thk_scale;
                if tc != 0.0 {
                    add_boundary_load_mixed(mixed, dof_map, &bc.labels, tc, f_mech, comp);
                }
            }
            continue;
        }
        let deg = (2 * order + 4).max(6);
        for fc in 0..mixed.n_facets() {
            if !bc.labels.contains(&mixed.facet_labels[fc]) {
                continue;
            }
            let ft = mixed.facet_type(fc);
            dof_map.facet_dofs(mixed, fc, &mut dofs);
            let rule = facet_rule_mixed(ft, deg);
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let (x3, ds, _n) = eval_facet_jacobian(mixed, fc, xi);
                if ds <= 0.0 {
                    continue;
                }
                let tr = eval_traction_wafer(&comps, &x3[..d], d)?;
                let (nv, _) = facet_lagrange_shape(ft, dof_map.space, xi);
                let w_fac = wq * ds * thk_scale;
                for (a, &gd) in dofs.iter().enumerate() {
                    let wa = w_fac * nv[a];
                    for comp in 0..d {
                        f_mech[comp * n1 + gd] += wa * tr[comp];
                    }
                }
            }
        }
    }
    Ok(())
}

fn add_simplex_mms_loads<const D: usize, S: SourceField<D>>(
    mesh: &Discretisation,
    spec: &Problem,
    thk_scale: f64,
    source: &S,
    f: &mut [f64],
) -> Result<(), String> {
    let order = spec.order;
    let n1 = mesh.n_dofs(order);
    let geo = geometry(mesh);

    // Volumetric MMS body force: degree-6 simplex quadrature handles high-order smooth MMS fields.
    let (ct, ref_vol_inv) = if D == 2 { (CellType::Tri, 2.0) } else { (CellType::Tet, 6.0) };
    let vrule = quad_rule_mixed(ct, 6);
    let mut dofs = Vec::new();
    for ci in 0..mesh.n_cells() {
        let dom = mesh.cell_labels[ci];
        if spec.inactive.contains(&dom) {
            continue;
        }
        let cv = mesh.cell(ci);
        mesh.cell_dofs(ci, order, &mut dofs);
        let base_w = geo.vol[ci] * ref_vol_inv * thk_scale;
        for (xi, &wq) in vrule.pts.iter().zip(&vrule.w) {
            let lam = if D == 2 {
                vec![1.0 - xi[0] - xi[1], xi[0], xi[1]]
            } else {
                vec![1.0 - xi[0] - xi[1] - xi[2], xi[0], xi[1], xi[2]]
            };
            let mut x_q = [0.0; D];
            for (i, &v) in cv.iter().enumerate() {
                let pv = mesh.point(v as usize);
                for k in 0..D {
                    x_q[k] += lam[i] * pv[k];
                }
            }
            let (nv, _) = shape(&lam, order);
            let rhs = source.volume_rhs_re(x_q, 0.0, dom as u32);
            let w_phys = wq * base_w;
            for (a, &gd) in dofs.iter().enumerate() {
                let wa = w_phys * nv[a];
                for comp in 0..D {
                    f[comp * n1 + gd] += wa * rhs[comp];
                }
            }
        }
    }

    // Spatially varying Neumann traction on `BcKind::Load` / `BcKind::LoadExpr` boundaries.
    let has_load = spec.bcs.iter().any(|b| b.kind.is_load());
    if !has_load {
        return Ok(());
    }
    let fkey = |v: &[u32]| -> [u32; 3] {
        let mut k = [u32::MAX; 3];
        k[..v.len()].copy_from_slice(v);
        k[..v.len()].sort_unstable();
        k
    };
    let mut cell_of: HashMap<[u32; 3], usize> = HashMap::new();
    for ci in 0..mesh.n_cells() {
        let v = mesh.cell(ci);
        for skip in 0..=D {
            let fv_buf: Vec<u32> = (0..=D).filter(|&i| i != skip).map(|i| v[i]).collect();
            cell_of.entry(fkey(&fv_buf)).or_insert(ci);
        }
    }
    let (ft, ref_fac_inv) = if D == 2 { (FacetType::Edge2, 0.5) } else { (FacetType::Tri3, 2.0) };
    let frule = facet_rule_mixed(ft, (2 * order + 4).max(6));
    for bc in &spec.bcs {
        let Some(comps) = bc.kind.compile_load()? else { continue };
        for fc in facets_with(mesh, &bc.labels) {
            let fv = mesh.facet(fc);
            let lbl = mesh.facet_labels[fc] as u32;
            let ci = cell_of[&fkey(fv)];
            let n_out = simplex_outward_normal::<D>(mesh, fv, ci);
            let area = facet_measure(mesh, fc);
            mesh.facet_dofs(fc, order, &mut dofs);
            for (xi, &wq) in frule.pts.iter().zip(&frule.w) {
                let lam = if D == 2 {
                    vec![0.5 * (1.0 - xi[0]), 0.5 * (1.0 + xi[0])]
                } else {
                    vec![1.0 - xi[0] - xi[1], xi[0], xi[1]]
                };
                let mut x_q = [0.0; D];
                for (i, &v) in fv.iter().enumerate() {
                    let pv = mesh.point(v as usize);
                    for k in 0..D {
                        x_q[k] += lam[i] * pv[k];
                    }
                }
                let (nv, _) = shape(&lam, order);
                let tr = source.neumann_robin_re(x_q, n_out, 0.0, lbl);
                let tc = eval_traction_wafer(&comps, &x_q, D)?;
                let w_fac = wq * ref_fac_inv * area * thk_scale;
                for (a, &gd) in dofs.iter().enumerate() {
                    let wa = w_fac * nv[a];
                    for comp in 0..D {
                        f[comp * n1 + gd] += wa * (tc[comp] + tr[comp]);
                    }
                }
            }
        }
    }
    Ok(())
}

/// Static assembly supporting monomorphized [`SourceField`].
pub fn assemble_static_with_source<const D: usize, S: SourceField<D>>(
    mesh: &Discretisation,
    spec: &Problem,
    st: &Setup,
    k: Csr,
    source: &S,
) -> Result<StaticAssembly, String> {
    crate::problem::check_simplex_straight(mesh)?;
    if st.d != D || mesh.dim != D {
        return Err(format!("SourceField<{D}> dimension mismatch (mesh is {}D)", mesh.dim));
    }
    if st.fixed.is_empty() && !spec.rigid_body_removal {
        return Err("a static solid problem needs a fixed boundary (otherwise it floats freely)".into());
    }
    let (d, n1, order, thk) = (st.d, st.n1, spec.order, spec.thickness);
    let n = d * n1;
    let mut f = vec![0.0; n];
    if source.is_uniform() {
        let thk_scale = if d == 2 { thk } else { 1.0 };
        add_load_bcs_simplex(mesh, &spec.bcs, thk_scale, order, &mut f)?;
    } else {
        let thk_scale = if d == 2 { thk } else { 1.0 };
        add_simplex_mms_loads::<D, S>(mesh, spec, thk_scale, source, &mut f)?;
    }
    let mut thermal: Option<Thermal> = None;
    if let Some(th) = &spec.thermal {
        let alpha: Vec<M3> = spec
            .materials
            .cell_tensor_skipping(mesh, TensorKind::Expansion, Some(0.0), &spec.inactive)?
            .iter()
            .map(|a| femcore::section::plane_tensor(a, d))
            .collect();
        let t = match &th.source {
            ThermalSource::Uniform(tv) => vec![*tv; n1],
            ThermalSource::Imported(t) if t.len() == n1 => t.clone(),
            ThermalSource::Imported(_) => {
                return Err("no heat-transfer result on this mesh and element order; solve Heat transfer first".into())
            }
        };
        let fth = thermal_load(mesh, &st.c6, &alpha, &t, th.t_ref, order, spec.plane, thk);
        f.iter_mut().zip(&fth).for_each(|(a, b)| *a += b);
        thermal = Some(Thermal { alpha, t, tref: th.t_ref });
    }
    Ok(StaticAssembly { k, f, thermal })
}

pub fn assemble_static(mesh: &Discretisation, spec: &Problem, st: &Setup, k: Csr) -> Result<StaticAssembly, String> {
    match mesh.dim {
        2 => assemble_static_with_source::<2, UniformSource>(mesh, spec, st, k, &UniformSource),
        3 => assemble_static_with_source::<3, UniformSource>(mesh, spec, st, k, &UniformSource),
        d => Err(format!("unsupported mesh dimension {d}")),
    }
}

pub(crate) fn add_boundary_load_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    labels: &[i32],
    tc: f64,
    out: &mut [f64],
    comp: usize,
) {
    let n1 = dof_map.n_dofs;
    let deg = 2 * dof_map.space.order() + 2;
    let mut dofs = Vec::new();
    for f in 0..mixed.n_facets() {
        if !labels.contains(&mixed.facet_labels[f]) {
            continue;
        }
        let ft = mixed.facet_type(f);
        dof_map.facet_dofs(mixed, f, &mut dofs);
        let rule = facet_rule_mixed(ft, deg);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let (_x, ds, _n) = eval_facet_jacobian(mixed, f, xi);
            if ds <= 0.0 {
                continue;
            }
            let (nv, _) = facet_lagrange_shape(ft, dof_map.space, xi);
            let w_ds = tc * wq * ds;
            for (a, &gd) in dofs.iter().enumerate() {
                out[comp * n1 + gd] += w_ds * nv[a];
            }
        }
    }
}

fn add_mixed_mms_loads<const D: usize, S: SourceField<D>>(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
    ie_domains: &ResolvedIeDomains,
    thk_scale: f64,
    source: &S,
    f: &mut [f64],
) -> Result<(), String> {
    let n1 = dof_map.n_dofs;
    let space = dof_map.space;
    let (mut vals, mut dxi, mut sn, mut sdn) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());

    for ci in 0..mixed.n_cells() {
        let dom = mixed.cell_labels[ci];
        if spec.inactive.contains(&dom) {
            continue;
        }
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let in_ie = ie_domains.contains(dom);
        let rule = quad_rule_mixed(ct, if in_ie { 10 } else { 6 });
        let cdofs = dof_map.cell_dofs(ci);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            let ie_det = if in_ie { ie_domains.eval_cell_jacobian(dom, &iso, &jg, &sn, &sdn, D).det } else { 1.0 };
            let mut x_q = [0.0; D];
            x_q.copy_from_slice(&jg.x[..D]);
            let rhs = source.volume_rhs_re(x_q, 0.0, dom as u32);
            let w_eff = wq * jg.det.abs() * ie_det * thk_scale;
            for (a, &gd) in cdofs.iter().enumerate() {
                let wa = w_eff * vals[a];
                for comp in 0..D {
                    f[comp * n1 + gd] += wa * rhs[comp];
                }
            }
        }
    }

    let has_load = spec.bcs.iter().any(|b| b.kind.is_load());
    if !has_load {
        return Ok(());
    }
    let mut edge_cell: HashMap<(u32, u32), usize> = HashMap::new();
    let mut tri_cell: HashMap<[u32; 3], usize> = HashMap::new();
    let mut quad_cell: HashMap<[u32; 4], usize> = HashMap::new();
    for ci in 0..mixed.n_cells() {
        if spec.inactive.contains(&mixed.cell_labels[ci]) {
            continue;
        }
        let vs = mixed.cell(ci);
        let ct = mixed.cell_type(ci);
        if D == 2 {
            for &(i, j) in cell_local_edges(ct) {
                let (a, b) = (vs[i], vs[j]);
                edge_cell.entry((a.min(b), a.max(b))).or_insert(ci);
            }
        } else {
            for lf in cell_local_tri_faces(ct) {
                tri_cell.entry(sorted_tri_face([vs[lf[0]], vs[lf[1]], vs[lf[2]]])).or_insert(ci);
            }
            for lq in cell_local_quad_faces(ct) {
                quad_cell.entry(canonical_quad_face([vs[lq[0]], vs[lq[1]], vs[lq[2]], vs[lq[3]]])).or_insert(ci);
            }
        }
    }
    let cell_centroid = |ci: usize| -> [f64; D] {
        let vs = mixed.cell(ci);
        let mut c0 = [0.0; D];
        for &v in vs {
            let pt = mixed.point(v as usize);
            for k in 0..D {
                c0[k] += pt[k] / vs.len() as f64;
            }
        }
        c0
    };
    let mut dofs = Vec::new();
    for bc in &spec.bcs {
        let Some(comps) = bc.kind.compile_load()? else { continue };
        for fc in 0..mixed.n_facets() {
            if !bc.labels.contains(&mixed.facet_labels[fc]) {
                continue;
            }
            let lbl = mixed.facet_labels[fc] as u32;
            let ft = mixed.facet_type(fc);
            let fv = mixed.facet(fc);
            let ci_opt = match ft {
                FacetType::Edge2 => edge_cell.get(&(fv[0].min(fv[1]), fv[0].max(fv[1]))).copied(),
                FacetType::Tri3 => tri_cell.get(&sorted_tri_face([fv[0], fv[1], fv[2]])).copied(),
                FacetType::Quad4 => quad_cell.get(&canonical_quad_face([fv[0], fv[1], fv[2], fv[3]])).copied(),
            };
            let xc = ci_opt.map(cell_centroid);
            dof_map.facet_dofs(mixed, fc, &mut dofs);
            let rule = facet_rule_mixed(ft, (2 * space.order() + 4).max(6));
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let (x3, ds, n3) = eval_facet_jacobian(mixed, fc, xi);
                if ds <= 0.0 {
                    continue;
                }
                let mut x_q = [0.0; D];
                x_q.copy_from_slice(&x3[..D]);
                let mut n_out = [0.0; D];
                n_out.copy_from_slice(&n3[..D]);
                if let Some(c0) = xc {
                    let dot: f64 = (0..D).map(|k| (x_q[k] - c0[k]) * n_out[k]).sum();
                    if dot < 0.0 {
                        for nk in &mut n_out {
                            *nk = -*nk;
                        }
                    }
                }
                let (nv, _) = facet_lagrange_shape(ft, space, xi);
                let tr = source.neumann_robin_re(x_q, n_out, 0.0, lbl);
                let tc = eval_traction_wafer(&comps, &x_q, D)?;
                let w_fac = wq * ds * thk_scale;
                for (a, &gd) in dofs.iter().enumerate() {
                    let wa = w_fac * nv[a];
                    for comp in 0..D {
                        f[comp * n1 + gd] += wa * (tc[comp] + tr[comp]);
                    }
                }
            }
        }
    }
    Ok(())
}

fn assemble_static_mixed_with_source<const D: usize, S: SourceField<D>>(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
    st: &Setup,
    ie_domains: &ResolvedIeDomains,
    k: Csr,
    source: &S,
) -> Result<StaticAssembly, String> {
    if st.d != D || mixed.dim != D {
        return Err(format!("SourceField<{D}> dimension mismatch (mesh is {}D)", mixed.dim));
    }
    if st.fixed.is_empty() && !ie_domains.has_exponential_robin() && !spec.rigid_body_removal {
        return Err("a static solid problem needs a fixed boundary (otherwise it floats freely)".into());
    }
    let (d, n1, thk) = (st.d, st.n1, spec.thickness);
    let n = d * n1;
    let mut f = vec![0.0; n];
    if source.is_uniform() {
        let thk_scale = if d == 2 { thk } else { 1.0 };
        add_load_bcs_mixed(mixed, dof_map, &spec.bcs, thk_scale, &mut f)?;
    } else {
        let thk_scale = if d == 2 { thk } else { 1.0 };
        add_mixed_mms_loads::<D, S>(mixed, dof_map, spec, ie_domains, thk_scale, source, &mut f)?;
    }
    let mut thermal: Option<Thermal> = None;
    if let Some(th) = &spec.thermal {
        let alpha: Vec<M3> = spec
            .materials
            .cell_tensor_skipping_labels(&mixed.cell_labels, TensorKind::Expansion, Some(0.0), &spec.inactive)?
            .iter()
            .map(|a| femcore::section::plane_tensor(a, d))
            .collect();
        let t = match &th.source {
            ThermalSource::Uniform(tv) => vec![*tv; n1],
            ThermalSource::Imported(t) if t.len() == n1 => t.clone(),
            ThermalSource::Imported(_) => {
                return Err("no heat-transfer result on this mesh and element order; solve Heat transfer first".into())
            }
        };
        let fth = thermal_load_mixed(
            mixed,
            dof_map,
            &st.c6,
            &alpha,
            &t,
            th.t_ref,
            spec.plane,
            thk,
            ie_domains,
            &spec.inactive,
        );
        f.iter_mut().zip(&fth).for_each(|(a, b)| *a += b);
        thermal = Some(Thermal { alpha, t, tref: th.t_ref });
    }
    Ok(StaticAssembly { k, f, thermal })
}

/// Stage 2: the displacement (component blocks) by the linear solver `spec.solver` names, and its note.
pub fn solve_static(
    mesh: &Discretisation,
    spec: &Problem,
    st: &Setup,
    asm: &StaticAssembly,
) -> Result<(Vec<f64>, Option<String>), String> {
    let (u, note, _) = solve_static_checked(mesh, spec, st, asm)?;
    Ok((u, note))
}

pub(crate) fn solve_static_checked(
    mesh: &Discretisation,
    spec: &Problem,
    st: &Setup,
    asm: &StaticAssembly,
) -> Result<(Vec<f64>, Option<String>, crate::diag::SmsDiag), String> {
    use femcore::linalg::driver::{backward_residual_many, DirectSolver};
    let n = asm.k.nrows();
    let free = free_dofs(n, &st.fixed);
    let n_free = free.len();
    let has_rot = !st.rotations.is_empty();
    let k_rot_owned;
    let f_rot_owned;
    let (k_use, f_use): (&Csr, &[f64]) = if has_rot {
        k_rot_owned = rotate_csr_blocks(&asm.k, st.n1, st.d, &st.rotations);
        f_rot_owned = rotate_vec(&asm.f, st.n1, st.d, &st.rotations);
        (&k_rot_owned, &f_rot_owned)
    } else {
        (&asm.k, &asm.f)
    };
    let iterative = !has_rot
        && match spec.solver {
            LinearSolver::Direct => false,
            LinearSolver::Iterative => true,
            LinearSolver::Auto => femcore::fem::amg_wanted(mesh.dim, n_free),
        }
        && !st.fixed.is_empty();

    let solve_direct = |note_msg: Option<String>,
                        warn_fallback: bool|
     -> Result<(Vec<f64>, Option<String>, crate::diag::SmsDiag), String> {
        let mut u = vec![0.0; n];
        for (&d, &v) in st.fixed.iter().zip(&st.vals) {
            u[d] = v;
        }
        let mut diag = crate::diag::SmsDiag::new("direct_chol");
        if n_free > 0 {
            let kff = k_use.submatrix(&free, &free);
            let rhs: Vec<f64> = if st.fixed.is_empty() || st.vals.iter().all(|&v| v == 0.0) {
                free.iter().map(|&i| f_use[i]).collect()
            } else {
                let kfx = k_use.submatrix(&free, &st.fixed);
                let kx = kfx.matvec(&st.vals);
                free.iter().enumerate().map(|(a, &i)| f_use[i] - kx[a]).collect()
            };
            let solver = DirectSolver::new(&kff, true)?;
            let (uf, chk) = solver.try_solve_checked(&kff, &rhs)?;
            diag.absorb_direct(&chk);
            for (a, &i) in free.iter().enumerate() {
                u[i] = uf[a];
            }
        }
        if has_rot {
            unrotate_vec_in_place(&mut u, st.n1, st.d, &st.rotations);
        }
        if warn_fallback {
            diag.push_warning(
                "amg_fallback_to_direct",
                nyx_physics::DiagnosticSeverity::Warning,
                note_msg.as_deref().unwrap_or("AMG-CG fell back to direct Cholesky"),
            );
        }
        Ok((u, note_msg, diag))
    };

    if !iterative {
        return solve_direct(None, false);
    }

    let mut uvec = vec![0.0; n];
    for (&i, &v) in st.fixed.iter().zip(&st.vals) {
        uvec[i] = v;
    }
    let ku = asm.k.matvec(&uvec);
    let rhs: Vec<f64> = (0..n).map(|i| asm.f[i] - ku[i]).collect();
    let opts = femcore::linalg::amg_elastic::AmgOptions { line_smooth: true, ..Default::default() };
    let sys = AmgSystem::new_with(mesh, spec.order, st.d, &asm.k, &st.fixed, opts)?;
    let fv: Vec<(usize, f64)> = st.fixed.iter().copied().zip(st.vals.iter().copied()).collect();
    let tol = 1e-10;
    let t_solve = Instant::now();
    let (mut u, its, rel) = sys.solve_with(None, &rhs, &fv, tol, 600);
    let solve_s = t_solve.elapsed().as_secs_f64();
    femcore::progress::check()?;
    for (&i, &v) in st.fixed.iter().zip(&st.vals) {
        u[i] = v;
    }
    let kff = asm.k.submatrix(&free, &free);
    let rhs_free: Vec<f64> = free.iter().map(|&i| rhs[i]).collect();
    let u_free: Vec<f64> = free.iter().map(|&i| u[i]).collect();
    let bw_rel = if n_free > 0 { backward_residual_many(&kff, &[rhs_free], &[u_free]) } else { 0.0 };
    let worst_rel = rel.max(bw_rel);
    if !rel.is_finite() || rel > (tol * 1e3).max(1e-7) {
        if spec.solver == LinearSolver::Auto {
            return solve_direct(
                Some(format!(
                    "multigrid did not converge ({its} iterations, residual {rel:.1e}); used the direct solver"
                )),
                true,
            );
        }
        return Err(format!(
            "the iterative solver did not converge ({its} iterations, residual {rel:.2e}); choose the direct solver"
        ));
    }
    let mut diag = crate::diag::SmsDiag::new("amg_pcg");
    diag.iterations = Some(its);
    diag.max_algebraic_residual = worst_rel;
    let note = format!(
        "AMG-CG: {} levels {:?}, {} iterations, residual {:.1e} (setup {:.1} s, solve {:.1} s)",
        sys.n_levels(),
        sys.sizes(),
        its,
        rel,
        sys.setup_seconds,
        solve_s
    );
    Ok((u, Some(note), diag))
}

fn near_nullspace_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    ncomp: usize,
    is_fixed: &[bool],
    perm: &[usize],
) -> Vec<Vec<f64>> {
    let dim = mixed.dim;
    let n = is_fixed.len();
    let n1 = dof_map.n_dofs;
    let coords = dof_map.dof_coordinates(mixed);
    let mut centre = vec![0.0; dim];
    for p in coords.chunks(dim) {
        for a in 0..dim {
            centre[a] += p[a] / n1 as f64;
        }
    }
    let mut ns: Vec<Vec<f64>> = Vec::new();
    for t in 0..dim {
        let mut v = vec![0.0; n];
        for node in 0..n1 {
            v[node * ncomp + t] = 1.0;
        }
        ns.push(v);
    }
    let nrot = if dim == 2 { 1 } else { 3 };
    for r in 0..nrot {
        let mut v = vec![0.0; n];
        for node in 0..n1 {
            let p: Vec<f64> = (0..dim).map(|a| coords[node * dim + a] - centre[a]).collect();
            let (x, y, z) = (p[0], p[1], if dim == 3 { p[2] } else { 0.0 });
            let rot: [f64; 3] = if dim == 2 {
                [-y, x, 0.0]
            } else {
                match r {
                    0 => [0.0, -z, y],
                    1 => [z, 0.0, -x],
                    _ => [-y, x, 0.0],
                }
            };
            for c in 0..dim {
                v[node * ncomp + c] = rot[c];
            }
        }
        ns.push(v);
    }
    for v in ns.iter_mut() {
        for (r, x) in v.iter_mut().enumerate() {
            if is_fixed[perm[r]] {
                *x = 0.0;
            }
        }
    }
    ns
}

fn solve_static_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
    st: &Setup,
    ie_domains: &ResolvedIeDomains,
    asm: &StaticAssembly,
) -> Result<(Vec<f64>, Option<String>, crate::diag::SmsDiag), String> {
    use femcore::linalg::driver::{backward_residual_many, DirectSolver};
    let n = asm.k.nrows();
    let free = free_dofs(n, &st.fixed);
    let n_free = free.len();
    let has_rot = !st.rotations.is_empty();
    let k_rot_owned;
    let f_rot_owned;
    let (k_use, f_use): (&Csr, &[f64]) = if has_rot {
        k_rot_owned = rotate_csr_blocks(&asm.k, st.n1, st.d, &st.rotations);
        f_rot_owned = rotate_vec(&asm.f, st.n1, st.d, &st.rotations);
        (&k_rot_owned, &f_rot_owned)
    } else {
        (&asm.k, &asm.f)
    };
    let iterative = !has_rot
        && match spec.solver {
            LinearSolver::Direct => false,
            LinearSolver::Iterative => true,
            LinearSolver::Auto => femcore::fem::amg_wanted(mixed.dim, n_free) && !ie_domains.has_rational(),
        };
    let solve_direct = |note_msg: Option<String>,
                        warn_fallback: bool|
     -> Result<(Vec<f64>, Option<String>, crate::diag::SmsDiag), String> {
        let mut u = vec![0.0; n];
        for (&d, &v) in st.fixed.iter().zip(&st.vals) {
            u[d] = v;
        }
        let mut diag = crate::diag::SmsDiag::new("direct_chol");
        if n_free > 0 {
            let kff = k_use.submatrix(&free, &free);
            let rhs: Vec<f64> = if st.fixed.is_empty() || st.vals.iter().all(|&v| v == 0.0) {
                free.iter().map(|&i| f_use[i]).collect()
            } else {
                let kfx = k_use.submatrix(&free, &st.fixed);
                let kx = kfx.matvec(&st.vals);
                free.iter().enumerate().map(|(a, &i)| f_use[i] - kx[a]).collect()
            };
            let solver = DirectSolver::new(&kff, true)?;
            let (uf, chk) = solver.try_solve_checked(&kff, &rhs)?;
            diag.absorb_direct(&chk);
            for (a, &i) in free.iter().enumerate() {
                u[i] = uf[a];
            }
        }
        if has_rot {
            unrotate_vec_in_place(&mut u, st.n1, st.d, &st.rotations);
        }
        if warn_fallback {
            diag.push_warning(
                "amg_fallback_to_direct",
                nyx_physics::DiagnosticSeverity::Warning,
                note_msg.as_deref().unwrap_or("AMG-CG fell back to direct Cholesky"),
            );
        }
        Ok((u, note_msg, diag))
    };
    if !iterative || dof_map.space == LagrangeSpace::Order2Tensor {
        return solve_direct(None, false);
    }

    let t_setup = Instant::now();
    let n1 = dof_map.n_dofs;
    let ncomp = st.d;
    let mut is_fixed = vec![false; n];
    for &i in &st.fixed {
        is_fixed[i] = true;
    }
    let diag = asm.k.diagonal();
    let dscale = {
        let (mut s, mut cnt) = (0.0, 0usize);
        for i in 0..n {
            if !is_fixed[i] {
                s += diag[i].abs();
                cnt += 1;
            }
        }
        if cnt > 0 && s > 0.0 {
            s / cnt as f64
        } else {
            1.0
        }
    };

    let mut uvec = vec![0.0; n];
    for (&i, &v) in st.fixed.iter().zip(&st.vals) {
        uvec[i] = v;
    }
    let ku = asm.k.matvec(&uvec);
    let mut rhs: Vec<f64> = (0..n).map(|i| if is_fixed[i] { 0.0 } else { asm.f[i] - ku[i] }).collect();
    for (&i, &v) in st.fixed.iter().zip(&st.vals) {
        rhs[i] = dscale * v;
    }

    let perm: Vec<usize> = (0..n).map(|r| (r % ncomp) * n1 + r / ncomp).collect();
    let mp = {
        let (mut indptr, mut indices, mut data) = (vec![0usize], Vec::<usize>::new(), Vec::<f64>::new());
        for r in 0..n {
            if is_fixed[r] {
                indices.push(r);
                data.push(dscale);
            } else {
                for p in asm.k.indptr()[r]..asm.k.indptr()[r + 1] {
                    let col = asm.k.indices()[p] as usize;
                    if !is_fixed[col] {
                        indices.push(col);
                        data.push(asm.k.values()[p]);
                    }
                }
            }
            indptr.push(indices.len());
        }
        Csr::from_raw(n, n, indptr, indices, data).submatrix(&perm, &perm)
    };

    let ns = near_nullspace_mixed(mixed, dof_map, ncomp, &is_fixed, &perm);
    let opts = femcore::linalg::amg_elastic::AmgOptions::default();
    let amg_res = if dof_map.space == LagrangeSpace::Order2Serendipity {
        let nv = dof_map.n_vertices;
        let mut indptr = vec![0usize];
        let (mut indices, mut data) = (Vec::new(), Vec::new());
        for node in 0..n1 {
            if node < nv {
                indices.push(node);
                data.push(1.0);
            } else {
                let (p, q) = mixed.edges[node - nv];
                indices.extend_from_slice(&[p as usize, q as usize]);
                data.extend_from_slice(&[0.5, 0.5]);
            }
            indptr.push(indices.len());
        }
        let lin = Csr::from_raw(n1, nv, indptr, indices, data);
        femcore::linalg::amg_elastic::Amg::new_p2(&mp, ns, ncomp, &opts, &lin)
    } else {
        femcore::linalg::amg_elastic::Amg::new(&mp, ns, ncomp, &opts)
    };
    let amg = match amg_res {
        Ok(a) => a,
        Err(_) if spec.solver == LinearSolver::Auto => {
            return solve_direct(None, false);
        }
        Err(e) => return Err(e),
    };
    let setup_s = t_setup.elapsed().as_secs_f64();

    let rp: Vec<f64> = perm.iter().map(|&i| rhs[i]).collect();
    let t_solve = Instant::now();
    let res = femcore::linalg::amg_elastic::pcg(&mp, &rp, &amg, 1e-10, 800);
    let solve_s = t_solve.elapsed().as_secs_f64();
    femcore::progress::check()?;

    if !res.relative_residual.is_finite() || res.relative_residual > 1e-7 {
        if spec.solver == LinearSolver::Auto {
            return solve_direct(
                Some(format!(
                    "multigrid did not converge ({} iterations, residual {:.1e}); used the direct solver",
                    res.iterations, res.relative_residual
                )),
                true,
            );
        }
        return Err(format!(
            "the iterative solver did not converge ({} iterations, residual {:.2e}); choose the direct solver",
            res.iterations, res.relative_residual
        ));
    }

    let mut u = vec![0.0; n];
    for r in 0..n {
        u[perm[r]] = res.x[r];
    }
    for (&i, &v) in st.fixed.iter().zip(&st.vals) {
        u[i] = v;
    }
    let kff = asm.k.submatrix(&free, &free);
    let rhs_free: Vec<f64> = free.iter().map(|&i| rhs[i]).collect();
    let u_free: Vec<f64> = free.iter().map(|&i| u[i]).collect();
    let bw_rel = if n_free > 0 { backward_residual_many(&kff, &[rhs_free], &[u_free]) } else { 0.0 };
    let mut diag = crate::diag::SmsDiag::new("amg_pcg");
    diag.iterations = Some(res.iterations);
    diag.max_algebraic_residual = res.relative_residual.max(bw_rel);
    let note = format!(
        "AMG-CG: {} levels {:?}, {} iterations, residual {:.1e} (setup {:.1} s, solve {:.1} s)",
        amg.n_levels(),
        amg.sizes(),
        res.iterations,
        res.relative_residual,
        setup_s,
        solve_s
    );
    Ok((u, Some(note), diag))
}

/// Global scalar out-of-plane DOF system `(k_uz, k_zz, f_z)` for 2D `Plane::Generalized` (`G5-1`),
/// enforcing zero net axial force `int sigma_yy dA = 0`.
pub(crate) struct GenPlaneStrain {
    pub k_uz: Vec<f64>,
    pub k_zz: f64,
    pub f_z: f64,
}

fn accum_gen_plane_strain_qp(
    grad: &[f64],
    nv: &[f64],
    dofs: &[usize],
    n1: usize,
    c6_cell: &M6,
    alpha_cell: Option<&M3>,
    t_field: &[f64],
    tref: f64,
    w_eff: f64,
    b: &mut [f64],
    gen: &mut GenPlaneStrain,
) {
    let nloc = dofs.len();
    let nd = 2 * nloc;
    b_matrix(grad, nloc, 2, b);
    for comp in 0..2 {
        for a in 0..nloc {
            let i = comp * nloc + a;
            let val = b[i] * c6_cell[0][2] + b[nd + i] * c6_cell[1][2] + b[2 * nd + i] * c6_cell[3][2];
            gen.k_uz[comp * n1 + dofs[a]] += w_eff * val;
        }
    }
    gen.k_zz += w_eff * c6_cell[2][2];
    if let Some(a_m3) = alpha_cell {
        let tq: f64 = (0..nloc).map(|a| nv[a] * t_field[dofs[a]]).sum();
        let eth = thermal_strain(a_m3, tq - tref);
        let sig_th_zz: f64 = (0..6).map(|j| c6_cell[2][j] * eth[j]).sum();
        gen.f_z += w_eff * sig_th_zz;
    }
}

fn assemble_gen_plane_strain_simplex(
    mesh: &Discretisation,
    spec: &Problem,
    st: &Setup,
    thermal: Option<&Thermal>,
) -> Result<GenPlaneStrain, String> {
    let order = spec.order;
    let n1 = st.n1;
    let thk = spec.thickness;
    let re = RefElement::new(2, order, 2 * order + 2);
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let mut grad = vec![0.0; nloc * 2];
    let mut b = vec![0.0; 3 * 2 * nloc];
    let mut dofs = Vec::new();
    let mut gen = GenPlaneStrain { k_uz: vec![0.0; 2 * n1], k_zz: 0.0, f_z: 0.0 };

    for ci in 0..mesh.n_cells() {
        if spec.inactive.contains(&mesh.cell_labels[ci]) {
            continue;
        }
        mesh.cell_dofs(ci, order, &mut dofs);
        let alpha_c = thermal.map(|th| &th.alpha[ci]);
        let (t_field, tref) = thermal.map_or((&[][..], 0.0), |th| (th.t.as_slice(), th.tref));
        for q in 0..re.w.len() {
            shape_gradients(&re, &geo, ci, q, &mut grad);
            accum_gen_plane_strain_qp(
                &grad,
                &re.n[q],
                &dofs,
                n1,
                &st.c6[ci],
                alpha_c,
                t_field,
                tref,
                re.w[q] * geo.vol[ci] * thk,
                &mut b,
                &mut gen,
            );
        }
    }
    if gen.k_zz <= 0.0 {
        return Err("plane = 'generalized' requires positive active domain axial stiffness".into());
    }
    Ok(gen)
}

fn assemble_gen_plane_strain_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
    st: &Setup,
    thermal: Option<&Thermal>,
) -> Result<GenPlaneStrain, String> {
    let space = dof_map.space;
    let order = space.order();
    let n1 = st.n1;
    let thk = spec.thickness;
    let (mut vals, mut dxi, mut sn, mut sdn) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut grad = Vec::new();
    let mut b = Vec::new();
    let mut gen = GenPlaneStrain { k_uz: vec![0.0; 2 * n1], k_zz: 0.0, f_z: 0.0 };

    for ci in 0..mixed.n_cells() {
        if spec.inactive.contains(&mixed.cell_labels[ci]) {
            continue;
        }
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let cdofs = dof_map.cell_dofs(ci);
        let nloc = cdofs.len();
        let rule = quad_rule_mixed(ct, if iso.curved { 2 * order + 4 } else { 2 * order + 2 });
        grad.resize(nloc * 2, 0.0);
        b.resize(3 * 2 * nloc, 0.0);
        let alpha_c = thermal.map(|th| &th.alpha[ci]);
        let (t_field, tref) = thermal.map_or((&[][..], 0.0), |th| (th.t.as_slice(), th.tref));
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            for a in 0..nloc {
                let gp = jg.map_grad(dxi[a]);
                grad[a * 2] = gp[0];
                grad[a * 2 + 1] = gp[1];
            }
            accum_gen_plane_strain_qp(
                &grad,
                &vals,
                cdofs,
                n1,
                &st.c6[ci],
                alpha_c,
                t_field,
                tref,
                wq * jg.det.abs() * thk,
                &mut b,
                &mut gen,
            );
        }
    }
    if gen.k_zz <= 0.0 {
        return Err("plane = 'generalized' requires positive active domain axial stiffness".into());
    }
    Ok(gen)
}

/// Consistent integrated zero-mean translation & rotation constraints (`G4-1`).
pub(crate) struct RbrData {
    rows_full: Vec<Vec<f64>>,
    z_modes: Vec<Vec<f64>>,
}

#[inline]
fn rigid_body_vec(dim: usize, p: &[f64], xc: &[f64; 3], mode: usize, comp: usize) -> f64 {
    if mode < dim {
        return if comp == mode { 1.0 } else { 0.0 };
    }
    if dim == 2 {
        return if comp == 0 { -(p[1] - xc[1]) } else { p[0] - xc[0] };
    }
    let (dx, dy, dz) = (p[0] - xc[0], p[1] - xc[1], p[2] - xc[2]);
    match (mode, comp) {
        (3, 1) => -dz,
        (3, 2) => dy,
        (4, 0) => dz,
        (4, 2) => -dx,
        (5, 0) => -dy,
        (5, 1) => dx,
        _ => 0.0,
    }
}

fn build_rbr_z_modes(dim: usize, n1: usize, coords: &[f64], xc: &[f64; 3]) -> Vec<Vec<f64>> {
    let m_rb = if dim == 2 { 3 } else { 6 };
    let n = dim * n1;
    let mut z_modes = vec![vec![0.0; n]; m_rb];
    for gd in 0..n1 {
        let p = &coords[gd * dim..gd * dim + dim];
        for mode in 0..m_rb {
            for comp in 0..dim {
                z_modes[mode][comp * n1 + gd] = rigid_body_vec(dim, p, xc, mode, comp);
            }
        }
    }
    z_modes
}

fn assemble_rbr_simplex(mesh: &Discretisation, spec: &Problem) -> Result<RbrData, String> {
    let d = mesh.dim;
    let order = spec.order;
    let n1 = mesh.n_dofs(order);
    let n = d * n1;
    let thk = if d == 2 { spec.thickness } else { 1.0 };
    let re = RefElement::new(d, order, 2 * order + 2);
    let geo = geometry(mesh);
    let mut vol = 0.0_f64;
    let mut mom = [0.0_f64; 3];
    for ci in 0..mesh.n_cells() {
        if spec.inactive.contains(&mesh.cell_labels[ci]) {
            continue;
        }
        let v = mesh.cell(ci);
        let cv = geo.vol[ci] * thk;
        vol += cv;
        for &vid in v {
            let pt = mesh.point(vid as usize);
            let w = cv / (v.len() as f64);
            for k in 0..d {
                mom[k] += w * pt[k];
            }
        }
    }
    if vol <= 0.0 {
        return Err("rigid_body_removal requires positive active domain volume".into());
    }
    let xc = [mom[0] / vol, mom[1] / vol, mom[2] / vol];
    let coords = mesh.dof_coordinates(order);
    let m_rb = if d == 2 { 3 } else { 6 };
    let mut rows_full = vec![vec![0.0; n]; m_rb];
    let mut dofs = Vec::new();
    for ci in 0..mesh.n_cells() {
        if spec.inactive.contains(&mesh.cell_labels[ci]) {
            continue;
        }
        mesh.cell_dofs(ci, order, &mut dofs);
        for q in 0..re.w.len() {
            let mut x_q = [0.0; 3];
            for (a, &gd) in dofs.iter().enumerate() {
                let w_shape = re.n[q][a];
                for k in 0..d {
                    x_q[k] += w_shape * coords[d * gd + k];
                }
            }
            let w_eff = re.w[q] * geo.vol[ci] * thk;
            for mode in 0..m_rb {
                for comp in 0..d {
                    let wm = w_eff * rigid_body_vec(d, &x_q[..d], &xc, mode, comp);
                    if wm != 0.0 {
                        for (a, &gd) in dofs.iter().enumerate() {
                            rows_full[mode][comp * n1 + gd] += wm * re.n[q][a];
                        }
                    }
                }
            }
        }
    }
    let z_modes = build_rbr_z_modes(d, n1, &coords, &xc);
    Ok(RbrData { rows_full, z_modes })
}

fn assemble_rbr_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &Problem,
) -> Result<RbrData, String> {
    let d = mixed.dim;
    let space = dof_map.space;
    let order = space.order();
    let n1 = dof_map.n_dofs;
    let n = d * n1;
    let thk = if d == 2 { spec.thickness } else { 1.0 };
    let (mut vals, mut dxi, mut sn, mut sdn) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());

    let mut vol = 0.0_f64;
    let mut mom = [0.0_f64; 3];
    for ci in 0..mixed.n_cells() {
        if spec.inactive.contains(&mixed.cell_labels[ci]) {
            continue;
        }
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let rule = quad_rule_mixed(ct, if iso.curved { 2 * order + 4 } else { 2 * order + 2 });
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            let w_eff = wq * jg.det.abs() * thk;
            vol += w_eff;
            for k in 0..d {
                mom[k] += w_eff * jg.x[k];
            }
        }
    }
    if vol <= 0.0 {
        return Err("rigid_body_removal requires positive active domain volume".into());
    }
    let xc = [mom[0] / vol, mom[1] / vol, mom[2] / vol];
    let m_rb = if d == 2 { 3 } else { 6 };
    let mut rows_full = vec![vec![0.0; n]; m_rb];
    for ci in 0..mixed.n_cells() {
        if spec.inactive.contains(&mixed.cell_labels[ci]) {
            continue;
        }
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let cdofs = dof_map.cell_dofs(ci);
        let rule = quad_rule_mixed(ct, if iso.curved { 2 * order + 4 } else { 2 * order + 2 });
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            let w_eff = wq * jg.det.abs() * thk;
            for mode in 0..m_rb {
                for comp in 0..d {
                    let wm = w_eff * rigid_body_vec(d, &jg.x[..d], &xc, mode, comp);
                    if wm != 0.0 {
                        for (a, &gd) in cdofs.iter().enumerate() {
                            rows_full[mode][comp * n1 + gd] += wm * vals[a];
                        }
                    }
                }
            }
        }
    }
    let coords = dof_map.dof_coordinates(mixed);
    let z_modes = build_rbr_z_modes(d, n1, &coords, &xc);
    Ok(RbrData { rows_full, z_modes })
}

fn active_rbr_rows(
    kff: &Csr,
    free: &[usize],
    st: &Setup,
    untouched_set: &BTreeSet<usize>,
    rbr: &RbrData,
) -> Result<Vec<Vec<f64>>, String> {
    let nf = free.len();
    if nf == 0 {
        return Ok(Vec::new());
    }
    let dot = |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).map(|(&x, &y)| x * y).sum() };
    let c_free: Vec<Vec<f64>> = rbr.rows_full.iter().map(|row| free.iter().map(|&i| row[i]).collect()).collect();
    let has_active_essential = st.fixed.iter().any(|dof| !untouched_set.contains(dof));
    if !has_active_essential {
        return Ok(c_free.into_iter().filter(|r| dot(r, r) > 0.0).collect());
    }

    // Partial BCs coexist with rigid_body_removal: orthonormalize candidate RB vectors restricted to free
    // and extract ker(K_ff) so already-constrained rigid modes are never overconstrained.
    let mut z_ortho: Vec<Vec<f64>> = Vec::with_capacity(c_free.len());
    let mut c_ortho: Vec<Vec<f64>> = Vec::with_capacity(c_free.len());
    for (k, raw_z) in rbr.z_modes.iter().enumerate() {
        let mut zf: Vec<f64> = free.iter().map(|&i| raw_z[i]).collect();
        let mut cf = c_free[k].clone();
        let norm0 = dot(&zf, &zf).sqrt();
        if norm0 <= 1e-30 {
            continue;
        }
        for _pass in 0..2 {
            for (zb, cb) in z_ortho.iter().zip(&c_ortho) {
                let coeff = dot(&zf, zb);
                for i in 0..nf {
                    zf[i] -= coeff * zb[i];
                    cf[i] -= coeff * cb[i];
                }
            }
        }
        let norm1 = dot(&zf, &zf).sqrt();
        if norm1 > 1e-10 * norm0 {
            let inv = 1.0 / norm1;
            zf.iter_mut().for_each(|x| *x *= inv);
            cf.iter_mut().for_each(|x| *x *= inv);
            z_ortho.push(zf);
            c_ortho.push(cf);
        }
    }
    let m = z_ortho.len();
    if m == 0 {
        return Ok(Vec::new());
    }
    let kz: Vec<Vec<f64>> = z_ortho.iter().map(|z| kff.matvec(z)).collect();
    let mut g = vec![0.0; m * m];
    for a in 0..m {
        for b in 0..=a {
            let val = dot(&z_ortho[a], &kz[b]);
            g[a * m + b] = val;
            g[b * m + a] = val;
        }
    }
    let (eigvals, evecs) = dense_eigh(&g, m)?;
    let k_diag_mean = (kff.diagonal().iter().map(|v| v.abs()).sum::<f64>() / nf as f64).max(1e-30);
    let tol = 1e-8 * k_diag_mean;
    let mut out = Vec::new();
    for (idx, &lam) in eigvals.iter().enumerate() {
        if lam <= tol {
            let mut row = vec![0.0; nf];
            for a in 0..m {
                let w = evecs[idx][a];
                if w != 0.0 {
                    for i in 0..nf {
                        row[i] += w * c_ortho[a][i];
                    }
                }
            }
            if dot(&row, &row) > 0.0 {
                out.push(row);
            }
        }
    }
    Ok(out)
}

#[allow(clippy::too_many_arguments)]
fn solve_static_augmented(
    spec: &Problem,
    st: &Setup,
    asm: &StaticAssembly,
    gen: Option<&GenPlaneStrain>,
    rbr: Option<(&RbrData, &BTreeSet<usize>)>,
) -> Result<(Vec<f64>, f64, Option<String>, crate::diag::SmsDiag), String> {
    let n = asm.k.nrows();
    let free = free_dofs(n, &st.fixed);
    let nf = free.len();
    let mut u = vec![0.0; n];
    for (&d, &v) in st.fixed.iter().zip(&st.vals) {
        u[d] = v;
    }

    let kff = if nf > 0 { asm.k.submatrix(&free, &free) } else { Csr::zeros(0, 0) };
    let rbr_rows = if let Some((rbr_data, untouched_set)) = rbr {
        active_rbr_rows(&kff, &free, st, untouched_set, rbr_data)?
    } else {
        Vec::new()
    };

    if spec.solver == LinearSolver::Iterative && !rbr_rows.is_empty() {
        return Err(
            "the iterative solver cannot solve saddle-point rigid_body_removal KKT systems; choose 'direct' or 'auto'"
                .into(),
        );
    }

    let mut f_z_red = gen.map_or(0.0, |g| g.f_z);
    if let Some(g) = gen {
        for (&d, &v) in st.fixed.iter().zip(&st.vals) {
            f_z_red -= g.k_uz[d] * v;
        }
    }
    if nf == 0 {
        let eps_z = gen.map_or(0.0, |g| f_z_red / g.k_zz);
        return Ok((u, eps_z, None, crate::diag::SmsDiag::new("direct_chol")));
    }

    let rhs_f: Vec<f64> = if st.fixed.is_empty() || st.vals.iter().all(|&v| v == 0.0) {
        free.iter().map(|&i| asm.f[i]).collect()
    } else {
        let kfx = asm.k.submatrix(&free, &st.fixed);
        let kx = kfx.matvec(&st.vals);
        free.iter().enumerate().map(|(a, &i)| asm.f[i] - kx[a]).collect()
    };

    let nc = rbr_rows.len();
    let is_spd = nc == 0;
    let k_scale = (kff.diagonal().iter().map(|v| v.abs()).sum::<f64>() / nf as f64).max(1e-30);
    let k_aug = if is_spd {
        kff
    } else {
        let n_aug = nf + nc;
        let mut coo = Coo::new(n_aug, n_aug);
        for row in 0..nf {
            let (cols, vals) = kff.row(row);
            for (&col, &val) in cols.iter().zip(vals) {
                coo.push(row, col as usize, val);
            }
        }
        for (j, r) in rbr_rows.iter().enumerate() {
            let r_norm = r.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-30);
            let scale = k_scale / r_norm;
            let lag_dof = nf + j;
            for (col, &val) in r.iter().enumerate() {
                if val != 0.0 {
                    let s = val * scale;
                    coo.push(col, lag_dof, s);
                    coo.push(lag_dof, col, s);
                }
            }
        }
        coo.to_csr()
    };

    let mut b1 = vec![0.0; nf + nc];
    b1[..nf].copy_from_slice(&rhs_f);
    let mut diag = crate::diag::SmsDiag::new(if is_spd { "direct_chol" } else { "direct_kkt_rbr" });

    let (uf, eps_z) = if let Some(g) = gen {
        let mut b2 = vec![0.0; nf + nc];
        for (a, &i) in free.iter().enumerate() {
            b2[a] = g.k_uz[i];
        }
        let solver = DirectSolver::new(&k_aug, is_spd)?;
        let (sols, chk) = solver.try_solve_many_checked(&k_aug, &[b1, b2])?;
        diag.absorb_direct(&chk);
        let mut num = f_z_red;
        let mut den = g.k_zz;
        for (a, &i) in free.iter().enumerate() {
            let ku = g.k_uz[i];
            num -= ku * sols[0][a];
            den -= ku * sols[1][a];
        }
        if den.abs() <= 1e-30 * g.k_zz.abs().max(1e-300) {
            return Err("generalized plane strain Schur complement is singular".into());
        }
        let ez = num / den;
        let uf: Vec<f64> = (0..nf).map(|a| sols[0][a] - ez * sols[1][a]).collect();
        (uf, ez)
    } else {
        let solver = DirectSolver::new(&k_aug, is_spd)?;
        let (sol, chk) = solver.try_solve_checked(&k_aug, &b1)?;
        diag.absorb_direct(&chk);
        (sol[..nf].to_vec(), 0.0)
    };

    for (a, &i) in free.iter().enumerate() {
        u[i] = uf[a];
    }
    let note = (!is_spd).then(|| format!("rigid_body_removal: {nc} zero-mean Lagrange multiplier constraint(s)"));
    Ok((u, eps_z, note, diag))
}

pub(crate) use femcore::progress::lap_since as lap;

/// Density per cell; domains in `inactive` get `0.0` without requiring `"rho"`, while active domains without `"rho"` return an error.
pub(crate) fn cell_rho(
    materials: &femcore::props::Materials,
    mesh: &Discretisation,
    inactive: &[i32],
) -> Result<Vec<f64>, String> {
    let mut by_domain = BTreeMap::new();
    for d in mesh.domain_labels() {
        let v = if inactive.contains(&d) {
            0.0
        } else {
            materials.get(d, "rho").ok_or_else(|| format!("domain {d} has no value for 'rho'"))?
        };
        by_domain.insert(d, v);
    }
    Ok(mesh.cell_labels.iter().map(|l| by_domain[l]).collect())
}

/// Solves the solid mechanics problem with a monomorphized [`SourceField<D>`] (VVUQ Pillar b MMS).
pub fn solve_solid_with_source<const D: usize, S: SourceField<D>>(
    mesh: &Discretisation,
    spec: &Problem,
    source: &S,
) -> Result<SolveResult, String> {
    crate::problem::check_simplex_straight(mesh)?;
    if mesh.dim != D {
        return Err(format!("SourceField<{D}> dimension mismatch (mesh is {}D)", mesh.dim));
    }
    spec.check_study_open_domains().map_err(|e| e.to_string())?;
    if matches!(spec.study, Study::AxisymmetricStatic) {
        spec.check_axisymmetric().map_err(|e| e.to_string())?;
        let mut result = crate::axisym::solve_axisymmetric_static(mesh, spec)?;
        result.physics = "sms".into();
        result.study = spec.study.kind().into();
        crate::diag::finalize_sms_result(spec, &mut result);
        return Ok(result);
    }
    if matches!(spec.study, Study::AxisymmetricEigenfrequency { .. }) {
        return crate::cross_section::solve_axisymmetric(mesh, spec);
    }
    if matches!(spec.study, Study::Modes { .. }) {
        return crate::cross_section::solve_waveguide_modes(mesh, spec);
    }
    if spec.has_infinite_elements() {
        let raw = Mesh::from_solver_mesh(mesh)?;
        let mixed = nyx_physics::discretise_mixed(&raw).map_err(|e| e.to_string())?;
        return solve_solid_mixed_with_source::<D, S>(&raw, &mixed, spec, source);
    }
    let t0 = Instant::now();
    let mut tl = Instant::now();
    let mut result = solve_variant_with_source::<D, S>(mesh, spec, t0, &mut tl, source)?;
    result.physics = "sms".into();
    result.study = spec.study.kind().into();
    crate::diag::finalize_sms_result(spec, &mut result);
    Ok(result)
}

/// Solves the problem: the three stages in order, with the variants for perfectly matched layers, Floquet pairs and low-reflecting
/// boundaries in their own modules. The result carries `physics`, `study`, `order`, `dim`, the solutions, scalars, log, time and dofs.
pub fn solve_solid(mesh: &Discretisation, spec: &Problem) -> Result<SolveResult, String> {
    match mesh.dim {
        2 => solve_solid_with_source::<2, UniformSource>(mesh, spec, &UniformSource),
        3 => solve_solid_with_source::<3, UniformSource>(mesh, spec, &UniformSource),
        d => Err(format!("unsupported mesh dimension {d}")),
    }
}

/// Native mixed-cell (`Tri`/`Quad` and `Tet`/`Prism`/`Hex`) solid solver with monomorphized [`SourceField<D>`].
pub fn solve_solid_mixed_with_source<const D: usize, S: SourceField<D>>(
    raw_mesh: &Mesh,
    mixed: &MixedDiscretisation,
    spec: &Problem,
    source: &S,
) -> Result<SolveResult, String> {
    if mixed.dim != D {
        return Err(format!("SourceField<{D}> dimension mismatch (mesh is {}D)", mixed.dim));
    }
    spec.check_study_open_domains().map_err(|e| e.to_string())?;
    if matches!(spec.study, Study::AxisymmetricStatic) {
        spec.check_axisymmetric().map_err(|e| e.to_string())?;
        let mut result = crate::axisym::solve_axisymmetric_static_mixed(raw_mesh, mixed, spec)?;
        result.physics = "sms".into();
        result.study = spec.study.kind().into();
        crate::diag::finalize_sms_result(spec, &mut result);
        return Ok(result);
    }
    if matches!(spec.study, Study::AxisymmetricEigenfrequency { .. }) {
        return crate::cross_section::solve_axisymmetric_mixed(raw_mesh, mixed, spec);
    }
    if matches!(spec.study, Study::Modes { .. }) {
        return crate::cross_section::solve_waveguide_modes_mixed(raw_mesh, mixed, spec);
    }
    let t0 = Instant::now();
    let mut tl = Instant::now();
    let mut result = solve_variant_mixed_with_source::<D, S>(raw_mesh, mixed, spec, t0, &mut tl, source)?;
    result.physics = "sms".into();
    result.study = spec.study.kind().into();
    crate::diag::finalize_sms_result(spec, &mut result);
    Ok(result)
}

/// Native mixed-cell (`Tri`/`Quad` and `Tet`/`Prism`/`Hex`) and Static Infinite Element solid solver.
pub fn solve_solid_mixed(raw_mesh: &Mesh, mixed: &MixedDiscretisation, spec: &Problem) -> Result<SolveResult, String> {
    match mixed.dim {
        2 => solve_solid_mixed_with_source::<2, UniformSource>(raw_mesh, mixed, spec, &UniformSource),
        3 => solve_solid_mixed_with_source::<3, UniformSource>(raw_mesh, mixed, spec, &UniformSource),
        d => Err(format!("unsupported mesh dimension {d}")),
    }
}

fn solve_variant_mixed_with_source<const D: usize, S: SourceField<D>>(
    raw_mesh: &Mesh,
    mixed: &MixedDiscretisation,
    spec: &Problem,
    t0: Instant,
    tl: &mut Instant,
    source: &S,
) -> Result<SolveResult, String> {
    if D == 2 && spec.plane == Plane::Generalized && matches!(spec.study, Study::Eigenfrequency { .. }) {
        return crate::cross_section::solve_generalized_eigen_mixed(raw_mesh, mixed, spec);
    }
    mixed_check_boundary_labels(mixed, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = maybe_resolve_symmetry_mixed(mixed, spec, &mut spec_owned)?;
    let order = spec.order;
    if spec.materials.has_pml() {
        return match spec.study {
            Study::Eigenfrequency { .. } => crate::pml::solve_solid_pml_mixed(raw_mesh, mixed, spec),
            Study::AxisymmetricEigenfrequency { .. } => {
                crate::cross_section::solve_axisymmetric_mixed(raw_mesh, mixed, spec)
            }
            Study::Modes { .. } => crate::cross_section::solve_waveguide_modes_mixed(raw_mesh, mixed, spec),
            _ => Err(
                "perfectly matched layers are used with the Eigenfrequency study (they give complex frequencies and Q)"
                    .into(),
            ),
        };
    }

    let space = if order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
    let dof_map = MixedLagrangeDofMap::new(mixed, space);
    let ie_domains = if matches!(spec.study, Study::Static) {
        ResolvedIeDomains::from_mixed(mixed, spec)
    } else {
        ResolvedIeDomains::default()
    };
    let st = setup_mixed_with_source::<D, S>(mixed, &dof_map, spec, &ie_domains, source)?;
    let c6_table = domain_plane_stiffness_table(&spec.materials, &mixed.cell_labels, st.d, &spec.inactive)?;
    lap(tl, "setup (materials, constraints)");
    let (d, n1) = (st.d, st.n1);
    let n = d * n1;
    let thk = spec.thickness;
    let k = assemble_solid_mixed_with_ie_ref(
        mixed,
        &dof_map,
        CellRef::Domain(&c6_table),
        spec.plane,
        thk,
        &ie_domains,
        &spec.inactive,
    );
    lap(tl, "stiffness assembly");

    match &spec.study {
        Study::AxisymmetricStatic => {
            Err("the axisymmetric_static study is solved by axisym::solve_axisymmetric_static_mixed".into())
        }
        Study::AxisymmetricEigenfrequency { .. } => {
            Err("the axisymmetric study is solved by cross_section::solve_axisymmetric_mixed".into())
        }
        Study::Modes { .. } => {
            Err("the waveguide modes study is solved by cross_section::solve_waveguide_modes_mixed".into())
        }
        Study::Static => {
            if spec.plane == Plane::Generalized && D != 2 {
                return Err("unsupported: plane = 'generalized' is only supported on 2D meshes".into());
            }
            if spec.rigid_body_removal && spec.has_infinite_elements() {
                return Err("rigid_body_removal cannot be used with infinite_element domains".into());
            }
            let asm = assemble_static_mixed_with_source::<D, S>(mixed, &dof_map, spec, &st, &ie_domains, k, source)?;
            lap(tl, "loads");
            let gen = if spec.plane == Plane::Generalized {
                Some(assemble_gen_plane_strain_mixed(mixed, &dof_map, spec, &st, asm.thermal.as_ref())?)
            } else {
                None
            };
            let rbr = if spec.rigid_body_removal { Some(assemble_rbr_mixed(mixed, &dof_map, spec)?) } else { None };
            let untouched_set: BTreeSet<usize> = if rbr.is_some() {
                mixed_untouched_dofs(mixed, &dof_map, d, &spec.inactive).into_iter().collect()
            } else {
                BTreeSet::new()
            };
            let (u, eps_z, note, diag) = if gen.is_some() || rbr.is_some() {
                solve_static_augmented(spec, &st, &asm, gen.as_ref(), rbr.as_ref().map(|r| (r, &untouched_set)))?
            } else {
                let (u, note, diag) = solve_static_mixed(mixed, &dof_map, spec, &st, &ie_domains, &asm)?;
                (u, 0.0, note, diag)
            };
            lap(tl, "linear solve");
            let (fields, cell_fields) = fields_of_mixed_with_eps_z(
                mixed,
                &dof_map,
                &u,
                "m",
                order,
                &st,
                spec.plane,
                eps_z,
                asm.thermal.as_ref(),
                &ie_domains,
                &spec.inactive,
                true,
                spec.compute_cell_fields,
            );
            lap(tl, "fields (gradients, stress)");
            let unorm = |i: usize| (0..d).map(|k| u[k * n1 + i] * u[k * n1 + i]).sum::<f64>().sqrt();
            let umax = (0..n1).map(unorm).fold(0.0, f64::max);
            let vmax =
                fields.iter().find(|f| f.name == "von Mises").unwrap().values.iter().cloned().fold(0.0, f64::max);
            let mut log = ie_domains.diagnostics;
            log.extend(note);
            let mut scalars =
                vec![("max |u| (m)".into(), Scalar::Num(umax)), ("max von Mises (Pa)".into(), Scalar::Num(vmax))];
            let mut dofs_total = n;
            if gen.is_some() {
                scalars.push(("eps_z".into(), Scalar::Num(eps_z)));
                dofs_total += 1;
            }
            let (diagnostics, error_budget) = diag.finish();
            Ok(SolveResult {
                order: order as u8,
                dim: d as u8,
                solutions: vec![Solution { label: "static".into(), fields, cell_fields, ..Default::default() }],
                scalars,
                log,
                seconds: t0.elapsed().as_secs_f64(),
                dofs: dofs_total,
                diagnostics: Some(diagnostics),
                error_budget: Some(error_budget),
                ..Default::default()
            })
        }
        Study::Eigenfrequency { n_modes, f_search } => {
            if spec.plane == Plane::Generalized && D != 2 {
                return Err("unsupported: plane = 'generalized' is only supported on 2D meshes".into());
            }
            let mut k = k;
            let mut prestress_vm: Option<f64> = None;
            let mut prestress_mats: Option<(Csr, Csr)> = None;
            if spec.prestress {
                let sigma_res: Vec<M3> =
                    mixed_cell_tensor(&spec.materials, mixed, TensorKind::ResidualStress, Some(0.0))?
                        .iter()
                        .map(|s| femcore::section::plane_tensor(s, d))
                        .collect();
                let has_load = spec.bcs.iter().any(|b| b.kind.is_load());
                let has_thermal = spec.thermal.is_some();
                let has_nonzero_dirichlet = st.vals.iter().any(|&v| v != 0.0);
                let has_res = sigma_res.iter().any(|m| m.iter().flatten().any(|&v| v != 0.0));
                let (u0, thermal0) =
                    if has_load || has_thermal || has_nonzero_dirichlet || (has_res && !st.fixed.is_empty()) {
                        let mut asm0 = assemble_static_mixed_with_source::<D, S>(
                            mixed,
                            &dof_map,
                            spec,
                            &st,
                            &ie_domains,
                            k.clone(),
                            source,
                        )?;
                        if has_res {
                            let f_res = residual_stress_load_mixed(mixed, &dof_map, &sigma_res, thk, &spec.inactive);
                            asm0.f.iter_mut().zip(&f_res).for_each(|(a, b)| *a += b);
                        }
                        let mut direct_spec = spec.clone();
                        direct_spec.solver = LinearSolver::Direct;
                        let (u0, _, _) = solve_static_mixed(mixed, &dof_map, &direct_spec, &st, &ie_domains, &asm0)?;
                        (u0, asm0.thermal)
                    } else {
                        (vec![0.0; n], None)
                    };
                let (k_sigma, vm_max) = assemble_geometric_stiffness_mixed_from_state(
                    mixed,
                    &dof_map,
                    CellRef::Domain(&c6_table),
                    thermal0.as_ref(),
                    &sigma_res,
                    &u0,
                    spec.plane,
                    thk,
                    &spec.inactive,
                    None,
                );
                let k_el = k.clone();
                k = k.add_scaled(&k_sigma, 1.0);
                prestress_mats = Some((k_el, k_sigma));
                prestress_vm = Some(vm_max);
                lap(tl, "geometric stiffness K_sigma");
            }
            let pm_ref = prestress_mats.as_ref().map(|(ke, ks)| (ke, ks));
            let m1_l2 = assemble_unit_l2_mass_mixed(mixed, &dof_map, &spec.inactive, None);
            let rho = mixed_cell_rho(&spec.materials, mixed, &spec.inactive)?;
            let rho_t: Vec<f64> = rho.iter().map(|r| r * if d == 2 { thk } else { 1.0 }).collect();
            let m1 = assemble_mass_mixed(mixed, &dof_map, &rho_t);
            let blocks: Vec<&Csr> = (0..d).map(|_| &m1).collect();
            let m = Csr::block_diag(&blocks);
            let lrb_labels = collect_lrb_labels(spec);
            if !spec.periodic.is_empty() {
                return crate::floquet::solve_floquet_mixed_with_loss(
                    raw_mesh,
                    mixed,
                    &dof_map,
                    spec,
                    &st,
                    &k,
                    &m,
                    &rho,
                    &lrb_labels,
                    *n_modes,
                    *f_search,
                    prestress_vm,
                    Some(&m1_l2),
                    pm_ref,
                    t0,
                );
            }
            let eta_s = problem_cell_loss_factors(spec, &mixed.cell_labels);
            let eta6_raw = problem_cell_viscosity(spec, &mixed.cell_labels)?;
            let has_sloss = has_any_loss(&eta_s);
            let has_visc = has_any_viscosity(&eta6_raw);
            let max_eta_s = eta_s.iter().copied().fold(0.0_f64, f64::max);
            let want_pert = lrb_labels.is_empty()
                && (has_sloss || has_visc)
                && (spec.damping == DampingMode::Perturbative
                    || (spec.damping == DampingMode::Auto && max_eta_s < 1e-2 && (!has_visc || *f_search > 0.0)));
            if !lrb_labels.is_empty() || ((has_sloss || has_visc) && !want_pert) {
                return solve_damped_eigenfrequency_mixed(
                    raw_mesh,
                    mixed,
                    &dof_map,
                    spec,
                    &st,
                    &k,
                    &m,
                    &rho,
                    &lrb_labels,
                    &eta_s,
                    &eta6_raw,
                    *n_modes,
                    *f_search,
                    prestress_vm,
                    Some(&m1_l2),
                    pm_ref,
                    t0,
                );
            }
            let free = free_dofs(n, &st.fixed);
            let nm = *n_modes;
            if nm < 1 || nm + 1 >= free.len() {
                return Err("number of modes must be between 1 and the number of free dofs".into());
            }
            let nm_ask = if spec.min_freq_hz > 0.0 { (nm + 6).min(free.len().saturating_sub(1)).max(nm) } else { nm };
            let (pairs, eig_note, solver_kind) =
                solve_real_modes_mixed_ex(mixed, &dof_map, spec, &st, &k, &m, &free, nm_ask, *f_search)?;
            let order_idx = filter_real_modes_by_min_freq(&pairs.values, nm, spec.min_freq_hz, *f_search)?;
            let split_cache =
                pm_ref.is_some().then(|| BendingSplitCache::from_mixed(mixed, &st.c6, spec.plane, thk, &spec.inactive));
            if want_pert {
                let k_im = if has_sloss {
                    let c6_im: Vec<M6> = st.c6.iter().zip(&eta_s).map(|(c, &e)| scale_m6(c, e)).collect();
                    Some(assemble_solid_mixed_inactive(
                        mixed,
                        &dof_map,
                        &c6_im,
                        spec.plane,
                        spec.thickness,
                        &spec.inactive,
                    ))
                } else {
                    None
                };
                let c_visc = if has_visc {
                    let eta6: Vec<M6> = eta6_raw.iter().map(|e| femcore::section::plane_stiffness(e, d)).collect();
                    Some(assemble_solid_mixed_inactive(
                        mixed,
                        &dof_map,
                        &eta6,
                        spec.plane,
                        spec.thickness,
                        &spec.inactive,
                    ))
                } else {
                    None
                };
                let split_cb = |u: &[C]| -> (f64, f64) {
                    let u_re: Vec<f64> = u.iter().map(|z| z.re).collect();
                    let u_im: Vec<f64> = u.iter().map(|z| z.im).collect();
                    split_cache.as_ref().map_or((0.0, 0.0), |sc| {
                        sc.eval_mixed(mixed, &dof_map, &st.c6, spec.plane, thk, &u_re, Some(&u_im))
                    })
                };
                let split_ref: Option<&dyn Fn(&[C]) -> (f64, f64)> =
                    split_cache.as_ref().map(|_| &split_cb as &dyn Fn(&[C]) -> (f64, f64));
                if let Some(res_pert) = solve_pert_rayleigh_from_real_modes(
                    spec,
                    d,
                    n,
                    &free,
                    &k,
                    &m,
                    k_im.as_ref(),
                    c_visc.as_ref(),
                    &pairs,
                    &order_idx,
                    solver_kind,
                    eig_note.as_deref(),
                    prestress_vm,
                    Some(&m1_l2),
                    pm_ref,
                    &st.rotations,
                    split_ref,
                    t0,
                    |u| complex_mode_fields_mixed(mixed, &dof_map, order, u),
                )? {
                    return Ok(res_pert);
                }
                return solve_damped_eigenfrequency_mixed(
                    raw_mesh,
                    mixed,
                    &dof_map,
                    spec,
                    &st,
                    &k,
                    &m,
                    &rho,
                    &lrb_labels,
                    &eta_s,
                    &eta6_raw,
                    *n_modes,
                    *f_search,
                    prestress_vm,
                    Some(&m1_l2),
                    pm_ref,
                    t0,
                );
            }
            let mut solutions = Vec::new();
            let mut scalars = Vec::new();
            let mut mode_scalars = Vec::new();
            for (j, &i) in order_idx.iter().enumerate() {
                let freq = pairs.values[i].max(0.0).sqrt() / (2.0 * std::f64::consts::PI);
                let mut u = vec![0.0; n];
                for (a, &dof) in free.iter().enumerate() {
                    u[dof] = pairs.vectors[i][a];
                }
                if !st.rotations.is_empty() {
                    unrotate_vec_in_place(&mut u, n1, d, &st.rotations);
                }
                let mx = u.iter().fold(0.0f64, |acc, x| acc.max(x.abs()));
                if mx > 0.0 {
                    u.iter_mut().for_each(|x| *x /= mx);
                }
                let (fields, cell_fields) = fields_of_mixed(
                    mixed,
                    &dof_map,
                    &u,
                    "a.u.",
                    order,
                    &st,
                    spec.plane,
                    None,
                    &ie_domains,
                    &spec.inactive,
                    false,
                    spec.compute_cell_fields,
                );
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
                if prestress_vm.is_some() {
                    nyx_physics::push_mode_scalar(
                        &mut scalars,
                        &mut mode_scalars,
                        j,
                        "omega_sq",
                        "(rad/s)^2",
                        format!("omega_sq{} ((rad/s)^2)", j + 1),
                        Scalar::Num(pairs.values[i]),
                    );
                }
                push_directional_shares_real(&m1_l2, d, n1, &u, &mut scalars, &mut mode_scalars, j);
                if let Some((k_el, k_sigma)) = pm_ref {
                    let e_el = quad_energy_real(k_el, &u);
                    let e_geom = quad_energy_real(k_sigma, &u);
                    push_prestress_energy_scalars(&mut scalars, &mut mode_scalars, j, e_el, e_geom);
                    if let Some(ref sc) = split_cache {
                        let (e_stretch, e_bend) = sc.eval_mixed(mixed, &dof_map, &st.c6, spec.plane, thk, &u, None);
                        push_prestress_bending_stretching_scalars(
                            &mut scalars,
                            &mut mode_scalars,
                            j,
                            e_el,
                            e_geom,
                            e_stretch,
                            e_bend,
                        );
                    }
                }
            }
            let mut log = Vec::new();
            if solver_kind != "lobpcg_amg" && pairs.dim > 0 {
                log.push(format!(
                    "Krylov dimension {}{}",
                    pairs.dim,
                    if pairs.converged { "" } else { " (not fully converged)" }
                ));
            }
            log.extend(eig_note);
            if st.fixed.is_empty() {
                log.push(
                    "no fixed boundary: the first six (3D) or three (2D) modes are rigid-body motions at ~0 Hz".into(),
                );
            }
            let mut diag = crate::diag::SmsDiag::from_eig_pairs(solver_kind, &pairs);
            if let Some(vm_max) = prestress_vm {
                scalars.push(("max prestress von Mises (Pa)".into(), Scalar::Num(vm_max)));
                if let Some(min_w2) = order_idx.iter().map(|&i| pairs.values[i]).min_by(|a, b| a.total_cmp(b)) {
                    scalars.push(("lowest_omega_sq ((rad/s)^2)".into(), Scalar::Num(min_w2)));
                }
                let max_abs = pairs.values.iter().map(|v| v.abs()).fold(0.0_f64, f64::max).max(1.0);
                let tol = if st.fixed.is_empty() { -1e-6 * max_abs } else { 0.0 };
                let buckled = order_idx.iter().filter(|&&i| pairs.values[i] <= tol).count();
                if buckled > 0 {
                    let msg = format!(
                        "prestressed buckling detected: {buckled} mode(s) with non-positive eigenvalue lambda <= 0 (reported at f = 0 Hz)"
                    );
                    scalars.push(("buckled_modes".into(), Scalar::Num(buckled as f64)));
                    diag.push_warning("prestressed_buckling", nyx_physics::DiagnosticSeverity::Warning, &msg);
                    log.push(msg);
                }
            }
            scalars.push(crate::pml::sms_field_frame(d, Vec::new()).scalar());
            let (diagnostics, error_budget) = diag.finish();
            Ok(SolveResult {
                order: order as u8,
                dim: d as u8,
                solutions,
                scalars,
                mode_scalars,
                log,
                seconds: t0.elapsed().as_secs_f64(),
                dofs: n,
                diagnostics: Some(diagnostics),
                error_budget: Some(error_budget),
                ..Default::default()
            })
        }
        Study::Driven { .. } => Err("driven study requires piezoelectric coupling".into()),
    }
}

fn solve_variant_with_source<const D: usize, S: SourceField<D>>(
    mesh: &Discretisation,
    spec: &Problem,
    t0: Instant,
    tl: &mut Instant,
    source: &S,
) -> Result<SolveResult, String> {
    if D == 2 && spec.plane == Plane::Generalized && matches!(spec.study, Study::Eigenfrequency { .. }) {
        return crate::cross_section::solve_generalized_eigen(mesh, spec);
    }
    check_labels(mesh, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = maybe_resolve_symmetry_simplex(mesh, spec, &mut spec_owned)?;
    let order = spec.order;
    if spec.materials.has_pml() {
        return match spec.study {
            Study::Eigenfrequency { .. } => crate::pml::solve_solid_pml(mesh, spec),
            Study::AxisymmetricEigenfrequency { .. } => crate::cross_section::solve_axisymmetric(mesh, spec),
            Study::Modes { .. } => crate::cross_section::solve_waveguide_modes(mesh, spec),
            _ => Err(
                "perfectly matched layers are used with the Eigenfrequency study (they give complex frequencies and Q)"
                    .into(),
            ),
        };
    }
    let st = setup_with_source::<D, S>(mesh, spec, source)?;
    lap(tl, "setup (materials, constraints)");
    let (d, n1) = (st.d, st.n1);
    let n = d * n1;
    let thk = spec.thickness;
    let k = assemble_solid(mesh, &st.c6, order, spec.plane, thk);
    lap(tl, "stiffness assembly");
    match &spec.study {
        Study::AxisymmetricStatic => {
            Err("the axisymmetric_static study is solved by axisym::solve_axisymmetric_static".into())
        }
        Study::AxisymmetricEigenfrequency { .. } => {
            Err("the axisymmetric study is solved by cross_section::solve_axisymmetric".into())
        }
        Study::Modes { .. } => {
            Err("the waveguide modes study is solved by cross_section::solve_waveguide_modes".into())
        }
        Study::Static => {
            if spec.plane == Plane::Generalized && D != 2 {
                return Err("unsupported: plane = 'generalized' is only supported on 2D meshes".into());
            }
            if spec.rigid_body_removal && spec.has_infinite_elements() {
                return Err("rigid_body_removal cannot be used with infinite_element domains".into());
            }
            let asm = assemble_static_with_source::<D, S>(mesh, spec, &st, k, source)?;
            lap(tl, "loads");
            let gen = if spec.plane == Plane::Generalized {
                Some(assemble_gen_plane_strain_simplex(mesh, spec, &st, asm.thermal.as_ref())?)
            } else {
                None
            };
            let rbr = if spec.rigid_body_removal { Some(assemble_rbr_simplex(mesh, spec)?) } else { None };
            let untouched_set: BTreeSet<usize> = if rbr.is_some() {
                untouched_dofs(mesh, order, d, &spec.inactive).into_iter().collect()
            } else {
                BTreeSet::new()
            };
            let (u, eps_z, note, diag) = if gen.is_some() || rbr.is_some() {
                solve_static_augmented(spec, &st, &asm, gen.as_ref(), rbr.as_ref().map(|r| (r, &untouched_set)))?
            } else {
                let (u, note, diag) = solve_static_checked(mesh, spec, &st, &asm)?;
                (u, 0.0, note, diag)
            };
            lap(tl, "linear solve");
            let (fields, cell_fields) = fields_of_with_eps_z(
                mesh,
                &u,
                order,
                &st,
                spec.plane,
                eps_z,
                asm.thermal.as_ref(),
                true,
                spec.compute_cell_fields,
            );
            lap(tl, "fields (gradients, stress, averaging)");
            let unorm = |i: usize| (0..d).map(|k| u[k * n1 + i] * u[k * n1 + i]).sum::<f64>().sqrt();
            let umax = (0..n1).map(unorm).fold(0.0, f64::max);
            let vmax =
                fields.iter().find(|f| f.name == "von Mises").unwrap().values.iter().cloned().fold(0.0, f64::max);
            let mut scalars =
                vec![("max |u| (m)".into(), Scalar::Num(umax)), ("max von Mises (Pa)".into(), Scalar::Num(vmax))];
            let mut dofs_total = n;
            if gen.is_some() {
                scalars.push(("eps_z".into(), Scalar::Num(eps_z)));
                dofs_total += 1;
            }
            let (diagnostics, error_budget) = diag.finish();
            Ok(SolveResult {
                order: order as u8,
                dim: d as u8,
                solutions: vec![Solution { label: "static".into(), fields, cell_fields, ..Default::default() }],
                scalars,
                log: note.into_iter().collect(),
                seconds: t0.elapsed().as_secs_f64(),
                dofs: dofs_total,
                diagnostics: Some(diagnostics),
                error_budget: Some(error_budget),
                ..Default::default()
            })
        }
        Study::Eigenfrequency { n_modes, f_search } => {
            if spec.plane == Plane::Generalized && D != 2 {
                return Err("unsupported: plane = 'generalized' is only supported on 2D meshes".into());
            }
            let mut k = k;
            let mut prestress_vm: Option<f64> = None;
            let mut prestress_mats: Option<(Csr, Csr)> = None;
            if spec.prestress {
                let sigma_res: Vec<M3> = spec
                    .materials
                    .cell_tensor_skipping(mesh, TensorKind::ResidualStress, Some(0.0), &spec.inactive)?
                    .iter()
                    .map(|s| femcore::section::plane_tensor(s, d))
                    .collect();
                let has_load = spec.bcs.iter().any(|b| b.kind.is_load());
                let has_thermal = spec.thermal.is_some();
                let has_nonzero_dirichlet = st.vals.iter().any(|&v| v != 0.0);
                let has_res = sigma_res.iter().any(|m| m.iter().flatten().any(|&v| v != 0.0));
                let (u0, thermal0) =
                    if has_load || has_thermal || has_nonzero_dirichlet || (has_res && !st.fixed.is_empty()) {
                        let mut asm0 = assemble_static_with_source::<D, S>(mesh, spec, &st, k.clone(), source)?;
                        if has_res {
                            let f_res = residual_stress_load(mesh, &sigma_res, order, thk, &spec.inactive);
                            asm0.f.iter_mut().zip(&f_res).for_each(|(a, b)| *a += b);
                        }
                        let mut direct_spec = spec.clone();
                        direct_spec.solver = LinearSolver::Direct;
                        let (u0, _, _) = solve_static_checked(mesh, &direct_spec, &st, &asm0)?;
                        (u0, asm0.thermal)
                    } else {
                        (vec![0.0; n], None)
                    };
                let (k_sigma, vm_max) = assemble_geometric_stiffness_from_state(
                    mesh,
                    order,
                    &st,
                    thermal0.as_ref(),
                    &sigma_res,
                    &u0,
                    spec.plane,
                    thk,
                    &spec.inactive,
                    None,
                );
                let k_el = k.clone();
                k = k.add_scaled(&k_sigma, 1.0);
                prestress_mats = Some((k_el, k_sigma));
                prestress_vm = Some(vm_max);
                lap(tl, "geometric stiffness K_sigma");
            }
            let pm_ref = prestress_mats.as_ref().map(|(ke, ks)| (ke, ks));
            let m1_l2 = assemble_unit_l2_mass_simplex(mesh, order, &spec.inactive, None);
            let rho = cell_rho(&spec.materials, mesh, &spec.inactive)?;
            let rho_t: Vec<f64> = rho.iter().map(|r| r * if d == 2 { thk } else { 1.0 }).collect();
            let m1 = assemble_mass(mesh, order, &rho_t);
            let blocks: Vec<&Csr> = (0..d).map(|_| &m1).collect();
            let m = Csr::block_diag(&blocks);
            let lrb_labels = collect_lrb_labels(spec);
            if !spec.periodic.is_empty() {
                return crate::floquet::solve_floquet_with_loss(
                    mesh,
                    spec,
                    &st,
                    &k,
                    &m,
                    &rho,
                    &lrb_labels,
                    *n_modes,
                    *f_search,
                    prestress_vm,
                    Some(&m1_l2),
                    pm_ref,
                    t0,
                );
            }
            let eta_s = problem_cell_loss_factors(spec, &mesh.cell_labels);
            let eta6_raw = problem_cell_viscosity(spec, &mesh.cell_labels)?;
            let has_sloss = has_any_loss(&eta_s);
            let has_visc = has_any_viscosity(&eta6_raw);
            let max_eta_s = eta_s.iter().copied().fold(0.0_f64, f64::max);
            let want_pert = lrb_labels.is_empty()
                && (has_sloss || has_visc)
                && (spec.damping == DampingMode::Perturbative
                    || (spec.damping == DampingMode::Auto && max_eta_s < 1e-2 && (!has_visc || *f_search > 0.0)));
            if !lrb_labels.is_empty() || ((has_sloss || has_visc) && !want_pert) {
                return solve_damped_eigenfrequency_simplex(
                    mesh,
                    spec,
                    &st,
                    &k,
                    &m,
                    &rho,
                    &lrb_labels,
                    &eta_s,
                    &eta6_raw,
                    *n_modes,
                    *f_search,
                    prestress_vm,
                    Some(&m1_l2),
                    pm_ref,
                    t0,
                );
            }
            let free = free_dofs(n, &st.fixed);
            let nm = *n_modes;
            if nm < 1 || nm + 1 >= free.len() {
                return Err("number of modes must be between 1 and the number of free dofs".into());
            }
            let nm_ask = if spec.min_freq_hz > 0.0 { (nm + 6).min(free.len().saturating_sub(1)).max(nm) } else { nm };
            let (pairs, eig_note, solver_kind) =
                solve_real_modes_ex(mesh, spec, &st, &k, &m, &free, nm_ask, *f_search)?;
            let order_idx = filter_real_modes_by_min_freq(&pairs.values, nm, spec.min_freq_hz, *f_search)?;
            let split_cache = pm_ref
                .is_some()
                .then(|| BendingSplitCache::from_simplex(mesh, &st.c6, spec.plane, thk, &spec.inactive));
            if want_pert {
                let k_im = if has_sloss {
                    let c6_im: Vec<M6> = st.c6.iter().zip(&eta_s).map(|(c, &e)| scale_m6(c, e)).collect();
                    Some(assemble_solid(mesh, &c6_im, order, spec.plane, thk))
                } else {
                    None
                };
                let c_visc = if has_visc {
                    let eta6: Vec<M6> = eta6_raw.iter().map(|e| femcore::section::plane_stiffness(e, d)).collect();
                    Some(assemble_solid(mesh, &eta6, order, spec.plane, thk))
                } else {
                    None
                };
                let split_cb = |u: &[C]| -> (f64, f64) {
                    let u_re: Vec<f64> = u.iter().map(|z| z.re).collect();
                    let u_im: Vec<f64> = u.iter().map(|z| z.im).collect();
                    split_cache.as_ref().map_or((0.0, 0.0), |sc| {
                        sc.eval_simplex(mesh, order, &st.c6, spec.plane, thk, &u_re, Some(&u_im))
                    })
                };
                let split_ref: Option<&dyn Fn(&[C]) -> (f64, f64)> =
                    split_cache.as_ref().map(|_| &split_cb as &dyn Fn(&[C]) -> (f64, f64));
                if let Some(res_pert) = solve_pert_rayleigh_from_real_modes(
                    spec,
                    d,
                    n,
                    &free,
                    &k,
                    &m,
                    k_im.as_ref(),
                    c_visc.as_ref(),
                    &pairs,
                    &order_idx,
                    solver_kind,
                    eig_note.as_deref(),
                    prestress_vm,
                    Some(&m1_l2),
                    pm_ref,
                    &st.rotations,
                    split_ref,
                    t0,
                    |u| {
                        let (flds, cells) = complex_mode_fields(mesh, order, u);
                        (flds, cell_fields_of(&cells))
                    },
                )? {
                    return Ok(res_pert);
                }
                return solve_damped_eigenfrequency_simplex(
                    mesh,
                    spec,
                    &st,
                    &k,
                    &m,
                    &rho,
                    &lrb_labels,
                    &eta_s,
                    &eta6_raw,
                    *n_modes,
                    *f_search,
                    prestress_vm,
                    Some(&m1_l2),
                    pm_ref,
                    t0,
                );
            }
            let mut solutions = vec![];
            let mut scalars = vec![];
            let mut mode_scalars = vec![];
            for (j, &i) in order_idx.iter().enumerate() {
                let freq = pairs.values[i].max(0.0).sqrt() / (2.0 * std::f64::consts::PI);
                let mut u = vec![0.0; n];
                for (a, &dof) in free.iter().enumerate() {
                    u[dof] = pairs.vectors[i][a];
                }
                if !st.rotations.is_empty() {
                    unrotate_vec_in_place(&mut u, n1, d, &st.rotations);
                }
                let mx = u.iter().fold(0.0f64, |m, x| m.max(x.abs()));
                if mx > 0.0 {
                    u.iter_mut().for_each(|x| *x /= mx);
                }
                let (fields, cell_fields) =
                    fields_of(mesh, &u, order, &st, spec.plane, None, false, spec.compute_cell_fields);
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
                if prestress_vm.is_some() {
                    nyx_physics::push_mode_scalar(
                        &mut scalars,
                        &mut mode_scalars,
                        j,
                        "omega_sq",
                        "(rad/s)^2",
                        format!("omega_sq{} ((rad/s)^2)", j + 1),
                        Scalar::Num(pairs.values[i]),
                    );
                }
                push_directional_shares_real(&m1_l2, d, n1, &u, &mut scalars, &mut mode_scalars, j);
                if let Some((k_el, k_sigma)) = pm_ref {
                    let e_el = quad_energy_real(k_el, &u);
                    let e_geom = quad_energy_real(k_sigma, &u);
                    push_prestress_energy_scalars(&mut scalars, &mut mode_scalars, j, e_el, e_geom);
                    if let Some(ref sc) = split_cache {
                        let (e_stretch, e_bend) = sc.eval_simplex(mesh, order, &st.c6, spec.plane, thk, &u, None);
                        push_prestress_bending_stretching_scalars(
                            &mut scalars,
                            &mut mode_scalars,
                            j,
                            e_el,
                            e_geom,
                            e_stretch,
                            e_bend,
                        );
                    }
                }
            }
            let mut log = Vec::new();
            if solver_kind != "lobpcg_amg" && pairs.dim > 0 {
                log.push(format!(
                    "Krylov dimension {}{}",
                    pairs.dim,
                    if pairs.converged { "" } else { " (not fully converged)" }
                ));
            }
            log.extend(eig_note);
            if st.fixed.is_empty() {
                log.push(
                    "no fixed boundary: the first six (3D) or three (2D) modes are rigid-body motions at ~0 Hz".into(),
                );
            }
            let mut diag = crate::diag::SmsDiag::from_eig_pairs(solver_kind, &pairs);
            if let Some(vm_max) = prestress_vm {
                scalars.push(("max prestress von Mises (Pa)".into(), Scalar::Num(vm_max)));
                if let Some(min_w2) = order_idx.iter().map(|&i| pairs.values[i]).min_by(|a, b| a.total_cmp(b)) {
                    scalars.push(("lowest_omega_sq ((rad/s)^2)".into(), Scalar::Num(min_w2)));
                }
                let max_abs = pairs.values.iter().map(|v| v.abs()).fold(0.0_f64, f64::max).max(1.0);
                let tol = if st.fixed.is_empty() { -1e-6 * max_abs } else { 0.0 };
                let buckled = order_idx.iter().filter(|&&i| pairs.values[i] <= tol).count();
                if buckled > 0 {
                    let msg = format!(
                        "prestressed buckling detected: {buckled} mode(s) with non-positive eigenvalue lambda <= 0 (reported at f = 0 Hz)"
                    );
                    scalars.push(("buckled_modes".into(), Scalar::Num(buckled as f64)));
                    diag.push_warning("prestressed_buckling", nyx_physics::DiagnosticSeverity::Warning, &msg);
                    log.push(msg);
                }
            }
            scalars.push(crate::pml::sms_field_frame(d, Vec::new()).scalar());
            let (diagnostics, error_budget) = diag.finish();
            Ok(SolveResult {
                order: order as u8,
                dim: d as u8,
                solutions,
                scalars,
                mode_scalars,
                log,
                seconds: t0.elapsed().as_secs_f64(),
                dofs: n,
                diagnostics: Some(diagnostics),
                error_budget: Some(error_budget),
                ..Default::default()
            })
        }
        Study::Driven { .. } => Err("driven study requires piezoelectric coupling".into()),
    }
}

/// Element-wise stress at the centroid of every cell, one row per cell:
/// `[sxx, sxz, szx, szz, syy, von Mises]` in 2D (the in-plane axes are x and z), `[s (3x3 row-major), von Mises]` in 3D.
pub fn centroid_stress(mesh: &Discretisation, u: &[f64], c6: &[M6], plane: Plane, order: usize) -> Vec<Vec<f64>> {
    let d = mesh.dim;
    let n1 = mesh.n_dofs(order);
    let geo = geometry(mesh);
    let lam: Vec<f64> = vec![1.0 / (d as f64 + 1.0); d + 1];
    let (_, dn) = shape(&lam, order);
    let nloc = mesh.nloc(order);
    let mut out = vec![];
    let mut dofs = Vec::new();
    for c in 0..mesh.n_cells() {
        mesh.cell_dofs(c, order, &mut dofs);
        let base = c * (d + 1) * d;
        let mut grad = vec![0.0; d * d];
        for i in 0..d {
            for k in 0..d {
                let mut s = 0.0;
                for a in 0..nloc {
                    let mut ga = 0.0;
                    for b in 0..=d {
                        ga += dn[a * (d + 1) + b] * geo.g[base + b * d + k];
                    }
                    s += u[i * n1 + dofs[a]] * ga;
                }
                grad[i * d + k] = s;
            }
        }
        let s = stress_at_nodes(&grad, 1, 1, d, &c6[c..c + 1], plane, &[])[0];
        let vm = von_mises(&s);
        out.push(if d == 2 {
            vec![s[0], s[3], s[3], s[1], s[2], vm]
        } else {
            vec![s[0], s[3], s[5], s[3], s[1], s[4], s[5], s[4], s[2], vm]
        });
    }
    out
}

#[cfg(test)]
mod symmetry_diag_tests {
    use super::*;

    /// Two facets on one label: an x-normal wall facet and a horizontal facet (C3/C5: a wall label that leaked onto a floor).
    #[test]
    fn symmetry_rejection_names_label_facet_normal_and_centroid() {
        let geom = |f: usize| -> ([f64; 3], [f64; 3]) {
            match f {
                0 => ([2.0, 0.0, 0.0], [0.0, 1e-7, 5e-8]),
                1 => ([0.0, 0.0, -3.0], [2e-8, 0.0, 0.0]),
                _ => ([0.0, 1.0, 0.0], [0.0; 3]),
            }
        };
        let bcs = [Bc { labels: vec![7], kind: BcKind::Symmetry { parity: SymmetryParity::Even } }];
        let label = |f: usize| if f < 2 { 7 } else { 3 };
        let err = resolve_symmetry_bcs_with(3, &bcs, 3, label, geom).unwrap_err();
        assert!(err.contains("single axis-aligned normal"), "{err}");
        assert!(err.contains("boundary label 7, facet 0") && err.contains("boundary label 7, facet 1"), "{err}");
        assert!(err.contains("normal (0.000000, 0.000000, -1.000000)"), "{err}");
        assert!(err.contains("centroid (2.000000e-8"), "{err}");

        // a tilted facet: rejected on its own, with its numbers
        let tilted = |_f: usize| ([1.0, 0.1, 0.0], [5e-7, 1e-7, 2e-7]);
        let err = resolve_symmetry_bcs_with(3, &bcs, 1, |_| 7, tilted).unwrap_err();
        assert!(err.contains("must be axis-aligned") && err.contains("boundary label 7, facet 0"), "{err}");
        assert!(err.contains("centroid (5.000000e-7, 1.000000e-7, 2.000000e-7)"), "{err}");

        // a clean x wall resolves to a fixed u_x
        let ok = resolve_symmetry_bcs_with(3, &bcs, 2, |_| 7, |_| ([-1.0, 0.0, 0.0], [0.0; 3])).unwrap();
        assert!(matches!(ok[0].kind, BcKind::Fixed { fixed: [true, false, false], .. }));
    }
}
