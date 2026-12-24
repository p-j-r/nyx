// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Shared kernel of the 2D elastic cross-section models (`axisymmetric_eigenfrequency` and `modes`):
//! stiffness, mass, low-reflecting damping, curvilinear PML stretching (Cartesian, Cylindrical, and
//! Spherical touching `r = 0`), pre-solve Christoffel backward-wave stabilization, outer PML clamping,
//! signed quality factors `Q = Re f / (2 Im f)`, radiated power `P_pml`, and native `Tri` + `Quad`
//! mixed-cell assembly.

use crate::floquet::mixed_nodal_relations;
use crate::lrb::AMPLIFYING_IM_TOL;
use crate::pml::{outer_clamped_dofs_mixed, outer_clamped_dofs_simplex, ResolvedPmlDomains};
use crate::problem::*;
use femcore::fem::*;
use femcore::fem_mixed::{
    assemble_mass_mixed, lagrange_shape, lagrange_shape_into, quad_rule_mixed, IsoparametricCell, LagrangeSpace,
    MixedLagrangeDofMap,
};
use femcore::linalg::contour::{contour_eigs, ContourOptions, Ellipse};
use femcore::linalg::csr::RCsr as Csr;
use femcore::linalg::csr::{c, CCoo, CCsr, C};
use femcore::linalg::direct::{sturm_count_hermitian, sturm_negative_inertia, Definiteness, ShiftedFactorization};
use femcore::linalg::driver::{dense_eigh, eigs_complex, eigs_complex_projected_mixed};
use femcore::linalg::equilibrate::{ruiz_symmetric_weighted, scale_symmetric, DEFAULT_RUIZ_PASSES};
use femcore::material::M6;
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::transfer::{SourceMesh, TransferIndex, TransferOptions};
use nyx_physics::{cell_fields_of, Discretisation, Field, FieldFrame, Mesh, Scalar, Solution, SolveResult};
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::time::Instant;

fn check_labels(mesh: &Discretisation, bcs: &[Bc]) -> Result<(), String> {
    crate::solid::check_active_boundary_labels_groups(&mesh.boundary_labels(), bcs)
}

fn to_complex(a: &Csr) -> CCsr {
    a.to_complex()
}

/// The wafer axis (0 = x, 1 = y, 2 = z) of each displacement block: x, z, y (for a ring r, z, theta).
const PLANE_AXES: [usize; 3] = [0, 2, 1];

/// The complex eigenvectors behind a cross-section solid result: displacement over all `3 * n_dofs` dofs (component blocks), the complex
/// frequencies in Hz, in the order of the solutions.
pub struct CrossModes {
    pub m_az: f64,
    pub freqs: Vec<C>,
    pub omega_sq: Vec<f64>,
    pub vectors: Vec<Vec<C>>,
    pub c6: Vec<M6>,
    pub rho: Vec<f64>,
    pub converged: bool,
}

#[derive(Clone, Copy, Debug)]
pub enum CrossSection {
    Axisymmetric(f64),
    Waveguide(f64),
}

pub fn solve_solid_axisym(mesh: &Discretisation, spec: &Problem, m: f64) -> Result<(SolveResult, CrossModes), String> {
    solve_cross_section(mesh, spec, CrossSection::Axisymmetric(m))
}

pub fn solve_solid_waveguide(
    mesh: &Discretisation,
    spec: &Problem,
    q: f64,
) -> Result<(SolveResult, CrossModes), String> {
    solve_cross_section(mesh, spec, CrossSection::Waveguide(q))
}

pub fn solve_axisymmetric(mesh: &Discretisation, problem: &Problem) -> Result<SolveResult, String> {
    crate::problem::check_simplex_straight(mesh)?;
    let Study::AxisymmetricEigenfrequency { azimuthal_order, .. } = problem.study else {
        return Err("solve_axisymmetric needs the axisymmetric_eigenfrequency study".into());
    };
    problem.check_axisymmetric().map_err(|e| e.to_string())?;
    check_half_plane(mesh)?;
    let mut result = if problem.uses_piezoelectric() {
        solve_axisymmetric_piezo(mesh, problem, azimuthal_order as f64)?
    } else {
        solve_cross_section(mesh, problem, CrossSection::Axisymmetric(azimuthal_order as f64))?.0
    };
    result.physics = "sms".into();
    result.study = problem.study.kind().into();
    if problem.plane != Plane::Strain || problem.thickness != 1.0 {
        result.log.push("axisymmetric study: the 2D parameters plane and thickness are not used".into());
    }
    crate::diag::finalize_sms_result(problem, &mut result);
    Ok(result)
}

pub fn solve_axisymmetric_mixed(
    raw_mesh: &Mesh,
    mixed: &MixedDiscretisation,
    problem: &Problem,
) -> Result<SolveResult, String> {
    let Study::AxisymmetricEigenfrequency { azimuthal_order, .. } = problem.study else {
        return Err("solve_axisymmetric needs the axisymmetric_eigenfrequency study".into());
    };
    problem.check_axisymmetric().map_err(|e| e.to_string())?;
    check_half_plane_mixed(mixed)?;
    let mut result = if problem.uses_piezoelectric() {
        solve_axisymmetric_piezo_mixed(raw_mesh, mixed, problem, azimuthal_order as f64)?
    } else {
        solve_cross_section_mixed(raw_mesh, mixed, problem, CrossSection::Axisymmetric(azimuthal_order as f64))?.0
    };
    result.physics = "sms".into();
    result.study = problem.study.kind().into();
    if problem.plane != Plane::Strain || problem.thickness != 1.0 {
        result.log.push("axisymmetric study: the 2D parameters plane and thickness are not used".into());
    }
    crate::diag::finalize_sms_result(problem, &mut result);
    Ok(result)
}

pub fn solve_waveguide_modes(mesh: &Discretisation, problem: &Problem) -> Result<SolveResult, String> {
    crate::problem::check_simplex_straight(mesh)?;
    let Study::Modes { wavevector, .. } = problem.study else {
        return Err("solve_waveguide_modes needs the modes study".into());
    };
    problem.check_modes().map_err(|e| e.to_string())?;
    let mut result = if problem.uses_piezoelectric() {
        solve_waveguide_piezo(mesh, problem, wavevector)?
    } else {
        solve_cross_section(mesh, problem, CrossSection::Waveguide(wavevector))?.0
    };
    result.physics = "sms".into();
    result.study = problem.study.kind().into();
    if !matches!(problem.plane, Plane::Strain | Plane::Generalized) || problem.thickness != 1.0 {
        result.log.push("waveguide modes study: the 2D parameters plane and thickness are not used".into());
    }
    crate::diag::finalize_sms_result(problem, &mut result);
    Ok(result)
}

pub fn solve_waveguide_modes_mixed(
    raw_mesh: &Mesh,
    mixed: &MixedDiscretisation,
    problem: &Problem,
) -> Result<SolveResult, String> {
    let Study::Modes { wavevector, .. } = problem.study else {
        return Err("solve_waveguide_modes needs the modes study".into());
    };
    problem.check_modes().map_err(|e| e.to_string())?;
    let mut result = if problem.uses_piezoelectric() {
        solve_waveguide_piezo_mixed(raw_mesh, mixed, problem, wavevector)?
    } else {
        solve_cross_section_mixed(raw_mesh, mixed, problem, CrossSection::Waveguide(wavevector))?.0
    };
    result.physics = "sms".into();
    result.study = problem.study.kind().into();
    if !matches!(problem.plane, Plane::Strain | Plane::Generalized) || problem.thickness != 1.0 {
        result.log.push("waveguide modes study: the 2D parameters plane and thickness are not used".into());
    }
    crate::diag::finalize_sms_result(problem, &mut result);
    Ok(result)
}

/// Solves a 2D `Study::Eigenfrequency` problem under 3-displacement generalized plane strain
/// `(u_x(x, z), u_z(x, z), u_y(x, z))` (`d/dy = 0`) with optional piezoelectric coupling `phi(x, z)`
/// (`F1-2`, `F2-1`), enabling exact rotated-crystal and non-mirror-plane SAW Bloch unit cells on `SimplexMesh`.
pub fn solve_generalized_eigen(mesh: &Discretisation, problem: &Problem) -> Result<SolveResult, String> {
    crate::problem::check_simplex_straight(mesh)?;
    if mesh.dim != 2 {
        return Err("2D generalized plane strain eigenfrequency requires a 2D (x, z) mesh".into());
    }
    if problem.plane != Plane::Generalized {
        return Err("solve_generalized_eigen requires plane = 'generalized'".into());
    }
    if !matches!(problem.study, Study::Eigenfrequency { .. }) {
        return Err("solve_generalized_eigen requires Study::Eigenfrequency".into());
    }
    let mut result = if problem.uses_piezoelectric() {
        solve_waveguide_piezo(mesh, problem, 0.0)?
    } else {
        solve_cross_section(mesh, problem, CrossSection::Waveguide(0.0))?.0
    };
    result.physics = "sms".into();
    result.study = problem.study.kind().into();
    result.log.push("2D generalized plane strain: 3 displacements (u_x, u_z, u_y) active with d/dy = 0".into());
    crate::diag::finalize_sms_result(problem, &mut result);
    Ok(result)
}

/// Native mixed-cell (`Tri` + `Quad`, straight and curved) counterpart of [`solve_generalized_eigen`].
pub fn solve_generalized_eigen_mixed(
    raw_mesh: &Mesh,
    mixed: &MixedDiscretisation,
    problem: &Problem,
) -> Result<SolveResult, String> {
    if mixed.dim != 2 {
        return Err("2D generalized plane strain eigenfrequency requires a 2D (x, z) mesh".into());
    }
    if problem.plane != Plane::Generalized {
        return Err("solve_generalized_eigen_mixed requires plane = 'generalized'".into());
    }
    if !matches!(problem.study, Study::Eigenfrequency { .. }) {
        return Err("solve_generalized_eigen_mixed requires Study::Eigenfrequency".into());
    }
    let mut result = if problem.uses_piezoelectric() {
        solve_waveguide_piezo_mixed(raw_mesh, mixed, problem, 0.0)?
    } else {
        solve_cross_section_mixed(raw_mesh, mixed, problem, CrossSection::Waveguide(0.0))?.0
    };
    result.physics = "sms".into();
    result.study = problem.study.kind().into();
    result.log.push("2D generalized plane strain: 3 displacements (u_x, u_z, u_y) active with d/dy = 0".into());
    crate::diag::finalize_sms_result(problem, &mut result);
    Ok(result)
}

fn check_half_plane(mesh: &Discretisation) -> Result<(), String> {
    let xs = (0..mesh.n_points()).map(|i| mesh.point(i)[0]);
    let (lo, hi) = xs.fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| (l.min(x), h.max(x)));
    if lo < -1e-9 * (hi - lo).abs() {
        return Err(format!("the (r, z) half plane must lie in x >= 0 (x = r): the mesh reaches x = {lo:.6e}"));
    }
    Ok(())
}

fn check_half_plane_mixed(mixed: &MixedDiscretisation) -> Result<(), String> {
    let xs = (0..mixed.n_points()).map(|i| mixed.point(i)[0]);
    let (lo, hi) = xs.fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| (l.min(x), h.max(x)));
    if lo < -1e-9 * (hi - lo).abs() {
        return Err(format!("the (r, z) half plane must lie in x >= 0 (x = r): the mesh reaches x = {lo:.6e}"));
    }
    Ok(())
}

pub fn solve_cross_section(
    mesh: &Discretisation,
    spec: &Problem,
    kind: CrossSection,
) -> Result<(SolveResult, CrossModes), String> {
    let t0 = Instant::now();
    let asm = assemble_cross_section(mesh, spec, kind)?;
    let solved = solve_cross_section_modes(&asm)?;
    let result = cross_section_fields(mesh, &asm, &solved)?;
    let result = SolveResult { seconds: t0.elapsed().as_secs_f64(), ..result };
    Ok((result, solved.modes))
}

pub fn solve_cross_section_mixed(
    raw_mesh: &Mesh,
    mixed: &MixedDiscretisation,
    spec: &Problem,
    kind: CrossSection,
) -> Result<(SolveResult, CrossModes), String> {
    if mixed.dim != 2 {
        return Err("a cross-section model needs a 2D mesh".into());
    }
    let t0 = Instant::now();
    crate::solid::mixed_check_boundary_labels(mixed, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_mixed(mixed, spec, &mut spec_owned)?;
    let (Study::Eigenfrequency { n_modes, f_search }
    | Study::AxisymmetricEigenfrequency { n_modes, f_search, .. }
    | Study::Modes { n_modes, f_search, .. }) = spec.study.clone()
    else {
        return Err("the cross-section solid models need an eigenfrequency study".into());
    };
    let order = spec.order;

    let space = if order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
    let dof_map = MixedLagrangeDofMap::new(mixed, space);
    let n1 = dof_map.n_dofs;
    let n = 3 * n1;

    let mut c6 = crate::solid::problem_cell_stiffness(spec, &mixed.cell_labels)?;
    c6 = c6.iter().map(|c| femcore::section::plane_stiffness(c, 2)).collect();
    let is_axisym = matches!(kind, CrossSection::Axisymmetric(_));
    if is_axisym {
        for m in c6.iter_mut() {
            *m = crate::axisym::average_about_axis(m, 1, 16);
        }
    }
    let eta_s = crate::solid::problem_cell_loss_factors(spec, &mixed.cell_labels);
    let has_sloss = crate::solid::has_any_loss(&eta_s);
    let mut eta6 = crate::solid::problem_cell_viscosity(spec, &mixed.cell_labels)?;
    eta6 = eta6.iter().map(|e| femcore::section::plane_stiffness(e, 2)).collect();
    if is_axisym {
        for m in eta6.iter_mut() {
            *m = crate::axisym::average_about_axis(m, 1, 16);
        }
    }
    let has_visc = crate::solid::has_any_viscosity(&eta6);
    let rho = crate::solid::mixed_cell_rho(&spec.materials, mixed, &spec.inactive)?;

    let resolved = if spec.materials.has_pml() {
        Some(ResolvedPmlDomains::from_mixed(mixed, spec, is_axisym, f_search)?)
    } else {
        None
    };
    let pml_cells: Vec<bool> =
        (0..mixed.n_cells()).map(|ci| resolved.as_ref().is_some_and(|r| r.contains(mixed.cell_labels[ci]))).collect();
    let mut pml_domains: Vec<i32> =
        (0..mixed.n_cells()).filter(|&ci| pml_cells[ci]).map(|ci| mixed.cell_labels[ci]).collect();
    pml_domains.sort_unstable();
    pml_domains.dedup();

    let mut fixed_set: BTreeSet<usize> =
        crate::solid::mixed_untouched_dofs(mixed, &dof_map, 3, &spec.inactive).into_iter().collect();
    for bc in &spec.bcs {
        if let BcKind::Fixed { fixed, .. } = &bc.kind {
            let bd = dof_map.boundary_dofs(mixed, &bc.labels);
            for k in 0..3 {
                if fixed[PLANE_AXES[k]] {
                    for &dof in &bd {
                        fixed_set.insert(dof + k * n1);
                    }
                }
            }
        }
    }
    if spec.bcs.iter().any(|b| matches!(b.kind, BcKind::Pinned)) {
        let mut pin_map = BTreeMap::new();
        crate::solid::collect_axis_aligned_pinned_mixed(mixed, &dof_map, &spec.bcs, &mut pin_map)?;
        fixed_set.extend(pin_map.keys().copied());
        for bc in spec.bcs.iter().filter(|b| matches!(b.kind, BcKind::Pinned)) {
            for &dof in &dof_map.boundary_dofs(mixed, &bc.labels) {
                fixed_set.insert(dof + 2 * n1);
            }
        }
    }
    let axis_tol = if is_axisym { crate::axisym::axis_tolerance_mixed(mixed) } else { 0.0 };
    let (axis_rels, axis_dofs) = match kind {
        CrossSection::Axisymmetric(m_az) => {
            let (axis_pairs, axis_rels, axis_dofs) =
                crate::axisym::axis_constraints_mixed_with_mpc(mixed, &dof_map, m_az)?;
            fixed_set.extend(axis_pairs.into_iter().map(|(k, dof)| dof + k * n1));
            (axis_rels, axis_dofs)
        }
        CrossSection::Waveguide(_) => (Vec::new(), 0),
    };
    let fixed_non_pml_user = fixed_set.clone();
    let pml_clamped = resolved
        .as_ref()
        .map_or_else(Vec::new, |r| outer_clamped_dofs_mixed(mixed, &dof_map, spec, r, is_axisym, axis_tol));
    for &dof in &pml_clamped {
        for k in 0..3 {
            fixed_set.insert(dof + k * n1);
        }
    }
    let fixed: Vec<usize> = fixed_set.into_iter().collect();

    let (mut k, mc, c_visc) = match kind {
        CrossSection::Axisymmetric(m) => crate::axisym::assemble_axisym_damped_mixed(
            mixed,
            &dof_map,
            &c6,
            &eta_s,
            &eta6,
            &rho,
            m,
            resolved.as_ref(),
            &spec.inactive,
        )?,
        CrossSection::Waveguide(q) => crate::waveguide::assemble_waveguide_damped_mixed(
            mixed,
            &dof_map,
            &c6,
            &eta_s,
            &eta6,
            &rho,
            q,
            resolved.as_ref(),
            &spec.inactive,
        )?,
    };
    let (mut prestress_vm, mut prestress_mats, mut prestress_warnings) = (None, None, Vec::new());
    if spec.prestress {
        let (k_sigma, vm_max) = match kind {
            CrossSection::Waveguide(q) => crate::solid::assemble_waveguide_prestress_mixed(
                raw_mesh,
                mixed,
                &dof_map,
                spec,
                q,
                &pml_cells,
                &pml_clamped,
            )?,
            CrossSection::Axisymmetric(m_az) => {
                let ps = crate::axisym::assemble_axisym_prestress_mixed(
                    mixed,
                    &dof_map,
                    spec,
                    m_az,
                    &pml_cells,
                    &pml_clamped,
                )?;
                prestress_warnings = ps.warnings;
                (ps.k_sigma, ps.max_vm)
            }
        };
        let k_el = k.clone();
        k = CCsr::axpby(c(1.0, 0.0), &k, c(1.0, 0.0), &k_sigma);
        prestress_vm = Some(vm_max);
        prestress_mats = Some((k_el, k_sigma));
    }

    let lrb_labels: Vec<i32> = spec
        .bcs
        .iter()
        .filter(|b| matches!(b.kind, BcKind::LowReflecting))
        .flat_map(|b| b.labels.iter().copied())
        .collect();
    if !lrb_labels.is_empty() && f_search <= 0.0 {
        return Err(
            "low-reflecting boundaries need a search frequency (the problem is quadratic in the frequency)".into()
        );
    }

    let mut relations = axis_rels;
    if matches!(kind, CrossSection::Waveguide(_)) && !spec.periodic.is_empty() {
        if !lrb_labels.is_empty() {
            return Err("low-reflecting boundaries cannot be combined with periodic conditions yet".into());
        }
        for p in &spec.periodic {
            relations.extend(mixed_nodal_relations(mixed, &dof_map, 3, p)?);
        }
    }
    let c_lrb_real = if lrb_labels.is_empty() {
        None
    } else {
        Some(crate::lrb::damping_matrix_mixed_weighted(mixed, &dof_map, &c6, &rho, &lrb_labels, 3, 1.0, is_axisym))
    };
    let c_lrb = c_lrb_real.as_ref().map(to_complex);
    let has_visc_c = c_visc.is_some();
    let c_full = match (c_visc, c_lrb) {
        (Some(cv), Some(cl)) => Some(CCsr::axpby(c(1.0, 0.0), &cv, c(1.0, 0.0), &cl)),
        (Some(cv), None) => Some(cv),
        (None, Some(cl)) => Some(cl),
        (None, None) => None,
    };

    let (free, kf_raw, mf, cf, cf_complex_raw, red) = if !relations.is_empty() {
        let red = femcore::periodic::Reduction::try_build(n, &relations, &fixed)?;
        if n_modes < 1 || n_modes + 1 >= red.n_reduced() {
            return Err("number of modes must be between 1 and the number of free dofs".into());
        }
        let pm = red.prolong();
        let kf = femcore::periodic::congruence(&pm, &k);
        let mf = femcore::periodic::congruence(&pm, &mc);
        let cf = if !has_visc_c { c_lrb_real.as_ref().and_then(|cl| red.congruence_real(cl).ok()) } else { None };
        let cf_complex = c_full.as_ref().map(|cf| femcore::periodic::congruence(&pm, cf));
        (vec![], kf, mf, cf, cf_complex, Some(red))
    } else {
        let free = free_dofs(n, &fixed);
        if n_modes < 1 || n_modes + 1 >= free.len() {
            return Err("number of modes must be between 1 and the number of free dofs".into());
        }
        let kf = k.submatrix(&free, &free);
        let mf = mc.submatrix(&free, &free);
        let cf = if !has_visc_c { c_lrb_real.as_ref().map(|cl| cl.submatrix(&free, &free)) } else { None };
        let cf_complex = c_full.as_ref().map(|cf| cf.submatrix(&free, &free));
        (free, kf, mf, cf, cf_complex, None)
    };

    let has_intrinsic_loss = lrb_labels.is_empty() && resolved.is_none() && (has_sloss || has_visc);
    let max_eta_s = eta_s.iter().copied().fold(0.0_f64, f64::max);
    let want_pert = matches!(spec.damping, DampingMode::Auto | DampingMode::Perturbative)
        && resolved.is_none()
        && lrb_labels.is_empty()
        && spec.periodic.is_empty()
        && (has_sloss || has_visc)
        && (spec.damping == DampingMode::Perturbative || (max_eta_s < 1e-2 && (!has_visc || f_search > 0.0)));
    if has_visc && !want_pert && f_search <= 0.0 {
        return Err(
            "viscous damping needs a positive search frequency (the problem is quadratic in the frequency)".into()
        );
    }
    let (kf, cf_complex, pert) = if want_pert {
        let (kf_re, kf_im) = if has_sloss {
            let (re, im) = split_hermitian_loss(&kf_raw);
            (re, Some(im))
        } else {
            (kf_raw, None)
        };
        (kf_re, None, Some(CrossPertInfo { k_im_f: kf_im, c_visc_f: cf_complex_raw, damping: spec.damping }))
    } else {
        (kf_raw, cf_complex_raw, None)
    };

    let has_loss = pml_cells.iter().any(|&p| p) || !lrb_labels.is_empty() || has_sloss || has_visc;
    let phys_skel = if let CrossSection::Waveguide(q_wv) = kind {
        if has_loss && spec.count_modes_in_window && spec.max_freq_hz.is_some() {
            let mut phys_inactive = spec.inactive.clone();
            phys_inactive.extend(pml_domains.iter().copied());
            phys_inactive.sort_unstable();
            phys_inactive.dedup();
            let eta_z = vec![0.0; mixed.n_cells()];
            let eta6_z = vec![[[0.0; 6]; 6]; mixed.n_cells()];
            let (mut k0_raw, m0_raw, _) = crate::waveguide::assemble_waveguide_damped_mixed(
                mixed,
                &dof_map,
                &c6,
                &eta_z,
                &eta6_z,
                &rho,
                q_wv,
                None,
                &phys_inactive,
            )?;
            if let Some((_, ref ks)) = prestress_mats {
                k0_raw = CCsr::axpby(c(1.0, 0.0), &k0_raw, c(1.0, 0.0), ks);
            }
            let mut skel_fixed_set = fixed_non_pml_user;
            skel_fixed_set.extend(crate::solid::mixed_untouched_dofs(mixed, &dof_map, 3, &phys_inactive));
            let skel_fixed: Vec<usize> = skel_fixed_set.into_iter().collect();
            reduce_physical_skeleton(n, &k0_raw, &m0_raw, &relations, &skel_fixed)?
        } else {
            None
        }
    } else {
        None
    };
    let has_interior = pml_cells.iter().zip(&rho).any(|(&p, &r)| !p && r > 0.0);
    let (k_pml_undamped, m_pml_full, m_all_full) = if has_interior && !pml_domains.is_empty() {
        let pml_only_inactive = non_pml_inactive_labels(&mixed.cell_labels, &pml_domains, &spec.inactive);
        let eta_z = vec![0.0; mixed.n_cells()];
        let eta6_z = vec![[[0.0; 6]; 6]; mixed.n_cells()];
        let (kp, mp, _) = match kind {
            CrossSection::Axisymmetric(m) => crate::axisym::assemble_axisym_damped_mixed(
                mixed,
                &dof_map,
                &c6,
                &eta_z,
                &eta6_z,
                &rho,
                m,
                resolved.as_ref(),
                &pml_only_inactive,
            )?,
            CrossSection::Waveguide(q) => crate::waveguide::assemble_waveguide_damped_mixed(
                mixed,
                &dof_map,
                &c6,
                &eta_z,
                &eta6_z,
                &rho,
                q,
                resolved.as_ref(),
                &pml_only_inactive,
            )?,
        };
        (Some(kp), Some(mp), Some(mc))
    } else {
        (None, None, None)
    };
    let diagnostics = resolved.map_or_else(Vec::new, |r| r.diagnostics);

    let asm = CrossAssembly {
        kind,
        order,
        n,
        n1,
        kf,
        mf,
        cf,
        cf_complex,
        free,
        fixed,
        c6,
        rho,
        n_modes,
        f_search,
        has_loss,
        axis_dofs,
        pml_cells,
        red,
        diagnostics,
        is_piezo: false,
        pml_domains,
        min_freq_hz: spec.min_freq_hz,
        max_freq_hz: spec.max_freq_hz,
        count_modes_in_window: spec.count_modes_in_window,
        phys_skel,
        eigen_solver: spec.eigen_solver.clone(),
        has_intrinsic_loss,
        pert,
        prestress_vm,
        prestress_warnings,
        prestress_mats,
        k_pml_undamped,
        m_pml_full,
        m_all_full,
    };
    let solved = solve_cross_section_modes(&asm)?;
    let result = cross_section_fields_mixed(mixed, &dof_map, &asm, &solved)?;
    let result = SolveResult { seconds: t0.elapsed().as_secs_f64(), ..result };
    Ok((result, solved.modes))
}

pub(crate) struct CrossPertInfo {
    pub k_im_f: Option<CCsr>,
    pub c_visc_f: Option<CCsr>,
    pub damping: DampingMode,
}

fn split_hermitian_loss(a: &CCsr) -> (CCsr, CCsr) {
    let n = a.nrows();
    let mut re_coo = CCoo::new(n, n);
    let mut im_coo = CCoo::new(n, n);
    for r in 0..n {
        for idx in a.indptr()[r]..a.indptr()[r + 1] {
            let col = a.indices()[idx] as usize;
            let v = a.values()[idx];
            re_coo.push(r, col, c(0.5 * v.re, 0.5 * v.im));
            re_coo.push(col, r, c(0.5 * v.re, -0.5 * v.im));
            im_coo.push(r, col, c(0.5 * v.im, -0.5 * v.re));
            im_coo.push(col, r, c(0.5 * v.im, 0.5 * v.re));
        }
    }
    (re_coo.to_csr(), im_coo.to_csr())
}

fn reduce_physical_skeleton(
    n: usize,
    k0_raw: &CCsr,
    m0_raw: &CCsr,
    relations: &[(usize, usize, C)],
    skel_fixed: &[usize],
) -> Result<Option<(CCsr, CCsr)>, String> {
    if !relations.is_empty() {
        let red_skel = femcore::periodic::Reduction::try_build(n, relations, skel_fixed)?;
        if red_skel.n_reduced() == 0 {
            return Ok(None);
        }
        let pm = red_skel.prolong();
        Ok(Some((femcore::periodic::congruence(&pm, k0_raw), femcore::periodic::congruence(&pm, m0_raw))))
    } else {
        let free_skel = free_dofs(n, skel_fixed);
        if free_skel.is_empty() {
            return Ok(None);
        }
        Ok(Some((k0_raw.submatrix(&free_skel, &free_skel), m0_raw.submatrix(&free_skel, &free_skel))))
    }
}

/// Stage 1 of the cross-section solid kernels: stiffness, mass and (low-reflecting) damping on the free dofs, the
/// constraints, and the material data the coupling integrals need.
pub struct CrossAssembly {
    pub kind: CrossSection,
    pub order: usize,
    pub n: usize,
    pub n1: usize,
    pub kf: CCsr,
    pub mf: CCsr,
    pub cf: Option<Csr>,
    pub(crate) cf_complex: Option<CCsr>,
    pub free: Vec<usize>,
    pub fixed: Vec<usize>,
    pub c6: Vec<M6>,
    pub rho: Vec<f64>,
    pub n_modes: usize,
    pub f_search: f64,
    pub has_loss: bool,
    pub axis_dofs: usize,
    pub pml_cells: Vec<bool>,
    pub red: Option<femcore::periodic::Reduction>,
    pub(crate) diagnostics: Vec<String>,
    pub is_piezo: bool,
    pub(crate) pml_domains: Vec<i32>,
    pub(crate) min_freq_hz: f64,
    pub(crate) max_freq_hz: Option<f64>,
    pub(crate) count_modes_in_window: bool,
    pub(crate) phys_skel: Option<(CCsr, CCsr)>,
    pub(crate) eigen_solver: String,
    pub(crate) has_intrinsic_loss: bool,
    pub(crate) pert: Option<CrossPertInfo>,
    pub(crate) prestress_vm: Option<f64>,
    pub(crate) prestress_warnings: Vec<(&'static str, String)>,
    pub(crate) prestress_mats: Option<(CCsr, CCsr)>,
    pub(crate) k_pml_undamped: Option<CCsr>,
    pub(crate) m_pml_full: Option<CCsr>,
    pub(crate) m_all_full: Option<CCsr>,
}

pub fn assemble_cross_section(
    mesh: &Discretisation,
    spec: &Problem,
    kind: CrossSection,
) -> Result<CrossAssembly, String> {
    crate::problem::check_simplex_straight(mesh)?;
    if mesh.dim != 2 {
        return Err("a cross-section model needs a 2D mesh".into());
    }
    check_labels(mesh, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_simplex(mesh, spec, &mut spec_owned)?;
    let (Study::Eigenfrequency { n_modes, f_search }
    | Study::AxisymmetricEigenfrequency { n_modes, f_search, .. }
    | Study::Modes { n_modes, f_search, .. }) = spec.study.clone()
    else {
        return Err("the cross-section solid models need an eigenfrequency study".into());
    };
    let order = spec.order;
    let mut c6 = crate::solid::problem_cell_stiffness(spec, &mesh.cell_labels)?;
    c6 = c6.iter().map(|c| femcore::section::plane_stiffness(c, 2)).collect();
    let is_axisym = matches!(kind, CrossSection::Axisymmetric(_));
    if is_axisym {
        for m in c6.iter_mut() {
            *m = crate::axisym::average_about_axis(m, 1, 16);
        }
    }
    let eta_s = crate::solid::problem_cell_loss_factors(spec, &mesh.cell_labels);
    let mut eta6 = crate::solid::problem_cell_viscosity(spec, &mesh.cell_labels)?;
    eta6 = eta6.iter().map(|e| femcore::section::plane_stiffness(e, 2)).collect();
    if is_axisym {
        for m in eta6.iter_mut() {
            *m = crate::axisym::average_about_axis(m, 1, 16);
        }
    }
    let rho = crate::solid::cell_rho(&spec.materials, mesh, &spec.inactive)?;

    let resolved = if spec.materials.has_pml() {
        Some(ResolvedPmlDomains::from_simplex(mesh, spec, is_axisym, f_search)?)
    } else {
        None
    };
    let pml_cells: Vec<bool> =
        (0..mesh.n_cells()).map(|ci| resolved.as_ref().is_some_and(|r| r.contains(mesh.cell_labels[ci]))).collect();

    let n1 = mesh.n_dofs(order);
    let n = 3 * n1;
    let mut fixed_set: BTreeSet<usize> = untouched_dofs(mesh, order, 3, &spec.inactive).into_iter().collect();
    for bc in &spec.bcs {
        if let BcKind::Fixed { fixed, .. } = &bc.kind {
            let bd = boundary_dofs(mesh, &bc.labels, order);
            for k in 0..3 {
                if fixed[PLANE_AXES[k]] {
                    for &dof in &bd {
                        fixed_set.insert(dof + k * n1);
                    }
                }
            }
        }
    }
    if spec.bcs.iter().any(|b| matches!(b.kind, BcKind::Pinned)) {
        let mut pin_map = BTreeMap::new();
        crate::solid::collect_axis_aligned_pinned_simplex(mesh, order, &spec.bcs, &mut pin_map)?;
        fixed_set.extend(pin_map.keys().copied());
        for bc in spec.bcs.iter().filter(|b| matches!(b.kind, BcKind::Pinned)) {
            for &dof in &boundary_dofs(mesh, &bc.labels, order) {
                fixed_set.insert(dof + 2 * n1);
            }
        }
    }
    let axis_tol = if is_axisym { crate::axisym::axis_tolerance(mesh) } else { 0.0 };
    let (axis_rels, axis_dofs) = match kind {
        CrossSection::Axisymmetric(m_az) => {
            let (axis_pairs, axis_rels, axis_dofs) = crate::axisym::axis_constraints_with_mpc(mesh, order, m_az)?;
            fixed_set.extend(axis_pairs.into_iter().map(|(k, dof)| dof + k * n1));
            (axis_rels, axis_dofs)
        }
        CrossSection::Waveguide(_) => (Vec::new(), 0),
    };
    let fixed_non_pml_user = fixed_set.clone();
    let pml_clamped = resolved
        .as_ref()
        .map_or_else(Vec::new, |r| outer_clamped_dofs_simplex(mesh, order, spec, r, is_axisym, axis_tol));
    for &dof in &pml_clamped {
        for k in 0..3 {
            fixed_set.insert(dof + k * n1);
        }
    }
    let fixed: Vec<usize> = fixed_set.into_iter().collect();

    let (mut k, mc, c_visc) = match kind {
        CrossSection::Axisymmetric(m) => crate::axisym::assemble_axisym_damped_simplex(
            mesh,
            &c6,
            &eta_s,
            &eta6,
            &rho,
            order,
            m,
            resolved.as_ref(),
            &spec.inactive,
        )?,
        CrossSection::Waveguide(q) => crate::waveguide::assemble_waveguide_damped_simplex(
            mesh,
            &c6,
            &eta_s,
            &eta6,
            &rho,
            order,
            q,
            resolved.as_ref(),
            &spec.inactive,
        )?,
    };
    let (mut prestress_vm, mut prestress_mats, mut prestress_warnings) = (None, None, Vec::new());
    if spec.prestress {
        let (k_sigma, vm_max) = match kind {
            CrossSection::Waveguide(q) => {
                crate::solid::assemble_waveguide_prestress_simplex(mesh, spec, q, &pml_cells, &pml_clamped)?
            }
            CrossSection::Axisymmetric(m_az) => {
                let ps = crate::axisym::assemble_axisym_prestress_simplex(mesh, spec, m_az, &pml_cells, &pml_clamped)?;
                prestress_warnings = ps.warnings;
                (ps.k_sigma, ps.max_vm)
            }
        };
        let k_el = k.clone();
        k = CCsr::axpby(c(1.0, 0.0), &k, c(1.0, 0.0), &k_sigma);
        prestress_vm = Some(vm_max);
        prestress_mats = Some((k_el, k_sigma));
    }

    let lrb_labels: Vec<i32> = spec
        .bcs
        .iter()
        .filter(|b| matches!(b.kind, BcKind::LowReflecting))
        .flat_map(|b| b.labels.iter().copied())
        .collect();
    if !lrb_labels.is_empty() && f_search <= 0.0 {
        return Err(
            "low-reflecting boundaries need a search frequency (the problem is quadratic in the frequency)".into()
        );
    }
    let mut relations = axis_rels;
    if matches!(kind, CrossSection::Waveguide(_)) && !spec.periodic.is_empty() {
        if !lrb_labels.is_empty() {
            return Err("low-reflecting boundaries cannot be combined with periodic conditions yet".into());
        }
        for p in &spec.periodic {
            let mt = femcore::periodic::match_vertices(mesh, p)?;
            relations.extend(femcore::periodic::nodal_relations(mesh, order, 3, &mt, p.phase)?);
        }
    }
    let c_lrb_real = if lrb_labels.is_empty() {
        None
    } else if is_axisym {
        Some(crate::lrb::damping_matrix_axisym(mesh, &c6, &rho, &lrb_labels, order, 3))
    } else {
        Some(crate::lrb::damping_matrix(mesh, &c6, &rho, &lrb_labels, order, 3))
    };
    let c_lrb = c_lrb_real.as_ref().map(to_complex);
    let has_visc_c = c_visc.is_some();
    let c_full = match (c_visc, c_lrb) {
        (Some(cv), Some(cl)) => Some(CCsr::axpby(c(1.0, 0.0), &cv, c(1.0, 0.0), &cl)),
        (Some(cv), None) => Some(cv),
        (None, Some(cl)) => Some(cl),
        (None, None) => None,
    };
    let (free, kf_raw, mf, cf, cf_complex_raw, red) = if !relations.is_empty() {
        let red = femcore::periodic::Reduction::try_build(n, &relations, &fixed)?;
        if n_modes < 1 || n_modes + 1 >= red.n_reduced() {
            return Err("number of modes must be between 1 and the number of free dofs".into());
        }
        let pm = red.prolong();
        let kf = femcore::periodic::congruence(&pm, &k);
        let mf = femcore::periodic::congruence(&pm, &mc);
        let cf = if !has_visc_c { c_lrb_real.as_ref().and_then(|cl| red.congruence_real(cl).ok()) } else { None };
        let cf_complex = c_full.as_ref().map(|cf| femcore::periodic::congruence(&pm, cf));
        (vec![], kf, mf, cf, cf_complex, Some(red))
    } else {
        let free = free_dofs(n, &fixed);
        if n_modes < 1 || n_modes + 1 >= free.len() {
            return Err("number of modes must be between 1 and the number of free dofs".into());
        }
        let kf = k.submatrix(&free, &free);
        let mf = mc.submatrix(&free, &free);
        let cf = if !has_visc_c { c_lrb_real.as_ref().map(|cl| cl.submatrix(&free, &free)) } else { None };
        let cf_complex = c_full.as_ref().map(|cf| cf.submatrix(&free, &free));
        (free, kf, mf, cf, cf_complex, None)
    };
    let mut pml_domains: Vec<i32> =
        (0..mesh.n_cells()).filter(|&ci| pml_cells[ci]).map(|ci| mesh.cell_labels[ci]).collect();
    pml_domains.sort_unstable();
    pml_domains.dedup();
    let has_sloss = crate::solid::has_any_loss(&eta_s);
    let has_visc = crate::solid::has_any_viscosity(&eta6);
    let has_intrinsic_loss = lrb_labels.is_empty() && resolved.is_none() && (has_sloss || has_visc);
    let max_eta_s = eta_s.iter().copied().fold(0.0_f64, f64::max);
    let want_pert = matches!(spec.damping, DampingMode::Auto | DampingMode::Perturbative)
        && resolved.is_none()
        && lrb_labels.is_empty()
        && spec.periodic.is_empty()
        && (has_sloss || has_visc)
        && (spec.damping == DampingMode::Perturbative || (max_eta_s < 1e-2 && (!has_visc || f_search > 0.0)));
    if has_visc && !want_pert && f_search <= 0.0 {
        return Err(
            "viscous damping needs a positive search frequency (the problem is quadratic in the frequency)".into()
        );
    }
    let (kf, cf_complex, pert) = if want_pert {
        let (kf_re, kf_im) = if has_sloss {
            let (re, im) = split_hermitian_loss(&kf_raw);
            (re, Some(im))
        } else {
            (kf_raw, None)
        };
        (kf_re, None, Some(CrossPertInfo { k_im_f: kf_im, c_visc_f: cf_complex_raw, damping: spec.damping }))
    } else {
        (kf_raw, cf_complex_raw, None)
    };
    let has_loss = pml_cells.iter().any(|&p| p) || !lrb_labels.is_empty() || has_sloss || has_visc;
    let phys_skel = if let CrossSection::Waveguide(q_wv) = kind {
        if has_loss && spec.count_modes_in_window && spec.max_freq_hz.is_some() {
            let mut phys_inactive = spec.inactive.clone();
            phys_inactive.extend(pml_domains.iter().copied());
            phys_inactive.sort_unstable();
            phys_inactive.dedup();
            let eta_z = vec![0.0; mesh.n_cells()];
            let eta6_z = vec![[[0.0; 6]; 6]; mesh.n_cells()];
            let (mut k0_raw, m0_raw, _) = crate::waveguide::assemble_waveguide_damped_simplex(
                mesh,
                &c6,
                &eta_z,
                &eta6_z,
                &rho,
                order,
                q_wv,
                None,
                &phys_inactive,
            )?;
            if let Some((_, ref ks)) = prestress_mats {
                k0_raw = CCsr::axpby(c(1.0, 0.0), &k0_raw, c(1.0, 0.0), ks);
            }
            let mut skel_fixed_set = fixed_non_pml_user;
            skel_fixed_set.extend(untouched_dofs(mesh, order, 3, &phys_inactive));
            let skel_fixed: Vec<usize> = skel_fixed_set.into_iter().collect();
            reduce_physical_skeleton(n, &k0_raw, &m0_raw, &relations, &skel_fixed)?
        } else {
            None
        }
    } else {
        None
    };
    let has_interior = pml_cells.iter().zip(&rho).any(|(&p, &r)| !p && r > 0.0);
    let (k_pml_undamped, m_pml_full, m_all_full) = if has_interior && !pml_domains.is_empty() {
        let pml_only_inactive = non_pml_inactive_labels(&mesh.cell_labels, &pml_domains, &spec.inactive);
        let eta_z = vec![0.0; mesh.n_cells()];
        let eta6_z = vec![[[0.0; 6]; 6]; mesh.n_cells()];
        let (kp, mp, _) = match kind {
            CrossSection::Axisymmetric(m) => crate::axisym::assemble_axisym_damped_simplex(
                mesh,
                &c6,
                &eta_z,
                &eta6_z,
                &rho,
                order,
                m,
                resolved.as_ref(),
                &pml_only_inactive,
            )?,
            CrossSection::Waveguide(q) => crate::waveguide::assemble_waveguide_damped_simplex(
                mesh,
                &c6,
                &eta_z,
                &eta6_z,
                &rho,
                order,
                q,
                resolved.as_ref(),
                &pml_only_inactive,
            )?,
        };
        (Some(kp), Some(mp), Some(mc))
    } else {
        (None, None, None)
    };
    let diagnostics = resolved.map_or_else(Vec::new, |r| r.diagnostics);

    Ok(CrossAssembly {
        kind,
        order,
        n,
        n1,
        kf,
        mf,
        cf,
        cf_complex,
        free,
        fixed,
        c6,
        rho,
        n_modes,
        f_search,
        has_loss,
        axis_dofs,
        pml_cells,
        red,
        diagnostics,
        is_piezo: false,
        pml_domains,
        min_freq_hz: spec.min_freq_hz,
        max_freq_hz: spec.max_freq_hz,
        count_modes_in_window: spec.count_modes_in_window,
        phys_skel,
        eigen_solver: spec.eigen_solver.clone(),
        has_intrinsic_loss,
        pert,
        prestress_vm,
        prestress_warnings,
        prestress_mats,
        k_pml_undamped,
        m_pml_full,
        m_all_full,
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CrossWindowCountMethod {
    SylvesterInertia,
    PhysicalSkeletonInertia,
    ContourEstimate,
}

#[derive(Clone, Debug)]
pub struct CrossWindowCount {
    pub method: CrossWindowCountMethod,
    pub count: usize,
    pub padded_count: Option<usize>,
    pub est_count: Option<f64>,
    pub f_lo: f64,
    pub f_hi: f64,
}

pub struct CrossSolve {
    pub modes: CrossModes,
    pub dim: usize,
    pub solver_kind: &'static str,
    pub residuals: Vec<f64>,
    pub restarts: usize,
    pub window_count: Option<CrossWindowCount>,
    pub neg_inertia_count: Option<usize>,
    pub piezo_energies: Option<Vec<(f64, f64)>>,
}

fn compute_neg_inertia_hermitian(k: &CCsr, m: &CCsr) -> Result<usize, String> {
    let n = k.nrows();
    if n == 0 {
        return Ok(0);
    }
    let scale_ref = crate::diag::zero_search_shift(k, m).abs().max(1.0);
    let d = ruiz_symmetric_weighted(&[(k, 1.0), (m, scale_ref)], n, DEFAULT_RUIZ_PASSES);
    let k_hat = scale_symmetric(k, &d);
    let m_hat = scale_symmetric(m, &d);
    let mut fac = ShiftedFactorization::new(&k_hat, Some(&m_hat), Definiteness::General).map_err(|e| e.to_string())?;
    let (neg, _) = sturm_negative_inertia(&mut fac, 0.0, -1.0, scale_ref).map_err(|e| e.to_string())?;
    Ok(neg)
}

fn truncate_cross_modes(items: &mut Vec<(C, f64, usize)>, n_modes: usize, f_shift: f64) {
    if f_shift <= 0.0 {
        items.sort_by(|a, b| a.1.total_cmp(&b.1));
        items.truncate(n_modes);
    } else {
        crate::solid::sort_and_truncate_by_shift(items, n_modes, f_shift, |x| x.0.re);
    }
}

fn finish_cross_prestress_diag(
    asm: &CrossAssembly,
    solved: &CrossSolve,
    scalars: &mut Vec<(String, Scalar)>,
    log: &mut Vec<String>,
    diag: &mut crate::diag::SmsDiag,
) {
    for &(code, ref msg) in &asm.prestress_warnings {
        diag.push_warning(code, nyx_physics::DiagnosticSeverity::Warning, msg);
        log.push(msg.clone());
    }
    if asm.prestress_vm.is_some() {
        if let Some(&min_w2) = solved.modes.omega_sq.iter().min_by(|a, b| a.total_cmp(b)) {
            scalars.push(("lowest_omega_sq ((rad/s)^2)".into(), Scalar::Num(min_w2)));
        }
        if let Some(ni) = solved.neg_inertia_count {
            scalars.push(("negative_eigenvalues_inertia".into(), Scalar::Num(ni as f64)));
        }
        let neg_modes = solved.modes.omega_sq.iter().filter(|&&w2| w2 <= 0.0).count();
        let buckled = solved.neg_inertia_count.unwrap_or(0).max(neg_modes);
        if buckled > 0 {
            scalars.push(("buckled_modes".into(), Scalar::Num(buckled as f64)));
            let msg = format!(
                "prestressed buckling detected: {buckled} unstable/non-positive mode(s) (lowest omega^2 <= 0; reported at f <= 0 Hz)"
            );
            diag.push_warning("prestressed_buckling", nyx_physics::DiagnosticSeverity::Warning, &msg);
            log.push(msg);
        }
    }
}

fn compute_sturm_count_hermitian(
    k: &CCsr,
    m: &CCsr,
    f_lo: f64,
    f_hi: f64,
    include_padded: bool,
) -> Result<(usize, Option<usize>), String> {
    let two_pi = 2.0 * std::f64::consts::PI;
    let sigma_lo = (two_pi * f_lo).powi(2);
    let sigma_hi = (two_pi * f_hi).powi(2);
    if !include_padded {
        let res = sturm_count_hermitian(k, Some(m), sigma_lo, sigma_hi).map_err(|e| e.to_string())?;
        return Ok((res.count, None));
    }
    let n = k.nrows();
    if n == 0 {
        return Ok((0, Some(0)));
    }
    let sigma_pad_lo = (two_pi * (0.95 * f_lo)).powi(2);
    let sigma_pad_hi = (two_pi * (1.05 * f_hi)).powi(2);
    let b_weight = 0.5 * (sigma_pad_lo.abs() + sigma_pad_hi.abs()).max(1e-12);
    let d = ruiz_symmetric_weighted(&[(k, 1.0), (m, b_weight)], n, DEFAULT_RUIZ_PASSES);
    let k_hat = scale_symmetric(k, &d);
    let m_hat = scale_symmetric(m, &d);
    let mut fac = ShiftedFactorization::new(&k_hat, Some(&m_hat), Definiteness::General).map_err(|e| e.to_string())?;
    let scale_ref = (sigma_pad_hi - sigma_pad_lo).abs().max(sigma_pad_hi.abs()).max(1e-12);
    let (neg_lo, _) = sturm_negative_inertia(&mut fac, sigma_lo, -1.0, scale_ref).map_err(|e| e.to_string())?;
    let (neg_hi, _) = sturm_negative_inertia(&mut fac, sigma_hi, 1.0, scale_ref).map_err(|e| e.to_string())?;
    let (neg_plo, _) = sturm_negative_inertia(&mut fac, sigma_pad_lo, -1.0, scale_ref).map_err(|e| e.to_string())?;
    let (neg_phi, _) = sturm_negative_inertia(&mut fac, sigma_pad_hi, 1.0, scale_ref).map_err(|e| e.to_string())?;
    Ok((neg_hi.saturating_sub(neg_lo), Some(neg_phi.saturating_sub(neg_plo))))
}

fn solve_cross_section_contour(
    asm: &CrossAssembly,
    k_use: &CCsr,
    c_use: Option<&CCsr>,
    f_lo: f64,
    f_hi_in: f64,
) -> Result<(Vec<(C, f64, usize)>, Vec<Vec<C>>, &'static str, Vec<f64>, usize, bool, usize, f64), String> {
    let mf = &asm.mf;
    let n_sys = k_use.nrows();
    if n_sys == 0 {
        return Ok((Vec::new(), Vec::new(), "contour", Vec::new(), 0, true, 0, 0.0));
    }
    let f_hi = if f_hi_in > f_lo { f_hi_in } else { f_lo * 1.02 + 1.0 };
    let two_pi = 2.0 * std::f64::consts::PI;
    let f_mid = 0.5 * (f_lo + f_hi).max(1.0);
    let f_pad_lo = (f_lo * 0.995).max(0.0);
    let f_pad_hi = f_hi * 1.005;

    if let Some(cf_c) = c_use {
        let omega_ref = two_pi * f_mid;
        let inv_w = 1.0 / omega_ref;
        let inv_w2 = inv_w * inv_w;
        let d = ruiz_symmetric_weighted(&[(k_use, inv_w2), (cf_c, inv_w), (mf, 1.0)], n_sys, DEFAULT_RUIZ_PASSES);
        let k_hat = scale_symmetric(k_use, &d);
        let c_hat = scale_symmetric(cf_c, &d);
        let m_hat = scale_symmetric(mf, &d);

        let n2 = 2 * n_sys;
        let mut a_coo = CCoo::new(n2, n2);
        let mut b_coo = CCoo::new(n2, n2);
        for i in 0..n_sys {
            a_coo.push(i, n_sys + i, c(1.0, 0.0));
            b_coo.push(i, i, c(1.0, 0.0));
        }
        for r in 0..n_sys {
            let (cols, vals) = k_hat.row(r);
            for (&col, &val) in cols.iter().zip(vals) {
                a_coo.push(n_sys + r, col as usize, val * inv_w2);
            }
            let (cols, vals) = c_hat.row(r);
            for (&col, &val) in cols.iter().zip(vals) {
                a_coo.push(n_sys + r, n_sys + col as usize, c(0.0, 1.0) * val * inv_w);
            }
            let (cols, vals) = m_hat.row(r);
            for (&col, &val) in cols.iter().zip(vals) {
                b_coo.push(n_sys + r, n_sys + col as usize, val);
            }
        }
        let a_lin = a_coo.to_csr();
        let b_lin = b_coo.to_csr();

        let mu_lo = f_pad_lo / f_mid;
        let mu_hi = f_pad_hi / f_mid;
        let moments = 4usize.min(n2).max(1);
        let max_blk = (n2 / moments).max(1);
        let block = (asm.n_modes.max(8) + 4).min(max_blk).max(1);
        let region = Ellipse::real_interval(mu_lo, mu_hi, 0.45);
        let mut opts = ContourOptions::new(region);
        opts.nodes = 32;
        opts.block = block;
        opts.moments = moments;
        opts.residual_tol = 1e-6;
        let cres = contour_eigs(&a_lin, Some(&b_lin), &opts).map_err(|e| e.to_string())?;

        let mut vecs = Vec::with_capacity(cres.values.len());
        let mut freqs = Vec::with_capacity(cres.values.len());
        for (i, &mu) in cres.values.iter().enumerate() {
            let col = cres.vectors.col(i);
            let mut u: Vec<C> = (0..n_sys).map(|r| col[r] * d[r]).collect();
            let nrm = u.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
            if nrm > 0.0 {
                u.iter_mut().for_each(|z| *z /= nrm);
            }
            let mut f = mu * f_mid;
            if f.re < 0.0 {
                f = -f;
            }
            freqs.push(f);
            vecs.push(u);
        }
        let mut items: Vec<(C, f64, usize)> = freqs
            .iter()
            .enumerate()
            .filter(|(i, f)| {
                cres.residuals.get(*i).is_none_or(|&r| r < 1e-5)
                    && f.re >= f_lo * (1.0 - 1e-6)
                    && f.re <= f_hi * (1.0 + 1e-6)
            })
            .map(|(i, f)| {
                let w = c(two_pi, 0.0) * *f;
                (*f, (w * w).re, i)
            })
            .collect();
        items.sort_by(|a, b| a.0.re.total_cmp(&b.0.re).then_with(|| a.1.total_cmp(&b.1)));
        if items.len() > asm.n_modes {
            items.truncate(asm.n_modes);
        }
        let dim = block * moments;
        return Ok((items, vecs, "contour_qep", cres.residuals, opts.nodes, true, dim, cres.estimated_count));
    }

    let sigma_ref = (two_pi * f_mid).powi(2);
    let mu_lo = (two_pi * f_pad_lo).powi(2) / sigma_ref;
    let mu_hi = (two_pi * f_pad_hi).powi(2) / sigma_ref;
    let d = ruiz_symmetric_weighted(&[(k_use, 1.0), (mf, sigma_ref)], n_sys, DEFAULT_RUIZ_PASSES);
    let k_hat = scale_symmetric(k_use, &d);
    let mut m_hat = scale_symmetric(mf, &d);
    m_hat.values_mut().iter_mut().for_each(|v| *v *= sigma_ref);

    let moments = 4usize.min(n_sys).max(1);
    let max_blk = (n_sys / moments).max(1);
    let block = (asm.n_modes.max(8) + 4).min(max_blk).max(1);
    let region = Ellipse::real_interval(mu_lo, mu_hi, 0.45);
    let mut opts = ContourOptions::new(region);
    opts.nodes = 32;
    opts.block = block;
    opts.moments = moments;
    opts.residual_tol = 1e-6;
    let cres = contour_eigs(&k_hat, Some(&m_hat), &opts).map_err(|e| e.to_string())?;

    let mut lambdas = Vec::with_capacity(cres.values.len());
    let mut vecs = Vec::with_capacity(cres.values.len());
    for (i, &mu) in cres.values.iter().enumerate() {
        let col = cres.vectors.col(i);
        let mut u: Vec<C> = (0..n_sys).map(|r| col[r] * d[r]).collect();
        let nrm = u.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        if nrm > 0.0 {
            u.iter_mut().for_each(|z| *z /= nrm);
        }
        lambdas.push(mu * sigma_ref);
        vecs.push(u);
    }
    let rg_res = crate::diag::rigal_gaches_complex_residuals(k_use, mf, &lambdas, &vecs);
    let mut items: Vec<(C, f64, usize)> = lambdas
        .iter()
        .enumerate()
        .filter(|(i, _)| rg_res.get(*i).is_none_or(|&r| r < 1e-5))
        .filter_map(|(i, l)| {
            let mut f = l.sqrt() / two_pi;
            if f.re < 0.0 {
                f = -f;
            }
            if f.re >= f_lo * (1.0 - 1e-6) && f.re <= f_hi * (1.0 + 1e-6) {
                Some((f, l.re, i))
            } else {
                None
            }
        })
        .collect();
    items.sort_by(|a, b| a.0.re.total_cmp(&b.0.re).then_with(|| a.1.total_cmp(&b.1)));
    if items.len() > asm.n_modes {
        items.truncate(asm.n_modes);
    }
    let dim = block * moments;
    Ok((items, vecs, "contour", rg_res, opts.nodes, true, dim, cres.estimated_count))
}

pub fn solve_cross_section_modes(asm: &CrossAssembly) -> Result<CrossSolve, String> {
    let (CrossSection::Axisymmetric(m_az) | CrossSection::Waveguide(m_az)) = asm.kind;
    let (n_modes, f_search, free, n) = (asm.n_modes, asm.f_search, &asm.free, asm.n);
    let (kf, mf) = (&asm.kf, &asm.mf);
    let n_sys = kf.nrows();
    let n_ask = if asm.min_freq_hz > 0.0 || asm.max_freq_hz.is_some() {
        (n_modes + 8).min(n_sys.saturating_sub(1)).max(n_modes)
    } else {
        n_modes
    };
    let use_mixed_fp32 = asm.eigen_solver == "mixed_fp32";
    let use_contour = asm.eigen_solver == "contour";

    let mut window_count = if matches!(asm.kind, CrossSection::Waveguide(_)) && asm.count_modes_in_window {
        if let Some(f_hi) = asm.max_freq_hz {
            let f_lo = asm.min_freq_hz;
            if !asm.has_loss {
                let (cnt, _) = compute_sturm_count_hermitian(kf, mf, f_lo, f_hi, false)?;
                Some(CrossWindowCount {
                    method: CrossWindowCountMethod::SylvesterInertia,
                    count: cnt,
                    padded_count: None,
                    est_count: None,
                    f_lo,
                    f_hi,
                })
            } else if let Some((ref k0, ref m0)) = asm.phys_skel {
                let (cnt, pad_cnt) = compute_sturm_count_hermitian(k0, m0, f_lo, f_hi, true)?;
                Some(CrossWindowCount {
                    method: CrossWindowCountMethod::PhysicalSkeletonInertia,
                    count: cnt,
                    padded_count: pad_cnt,
                    est_count: None,
                    f_lo,
                    f_hi,
                })
            } else {
                None
            }
        } else {
            None
        }
    } else {
        None
    };

    let f_shift_eff = if f_search > 0.0 {
        f_search
    } else if let Some(f_max) = asm.max_freq_hz {
        0.5 * (asm.min_freq_hz + f_max)
    } else {
        f_search
    };
    let mut contour_est: Option<f64> = None;

    let run_full_solve = |k_use: &CCsr,
                          c_use: Option<&CCsr>,
                          f_shift: f64|
     -> Result<
        (Vec<(C, f64, usize)>, Vec<Vec<C>>, &'static str, Vec<f64>, usize, bool, usize, Option<f64>),
        String,
    > {
        if use_contour {
            let (f_lo, f_hi) = if let Some(f_max) = asm.max_freq_hz {
                (asm.min_freq_hz, f_max)
            } else {
                (asm.min_freq_hz.max(0.5 * f_shift), 1.5 * f_shift)
            };
            let (items, vecs, skind, res, nodes, conv, dim, est) =
                solve_cross_section_contour(asm, k_use, c_use, f_lo, f_hi)?;
            return Ok((items, vecs, skind, res, nodes, conv, dim, Some(est)));
        }
        let sigma = if f_shift > 0.0 {
            (2.0 * std::f64::consts::PI * f_shift).powi(2)
        } else {
            crate::solid::zero_search_negative_shift_with(k_use, mf, |v| v.norm())
        };
        let max_f = if matches!(asm.kind, CrossSection::Waveguide(_)) { asm.max_freq_hz } else { None };
        if let Some(cf_c) = c_use {
            let q = crate::solid::solve_qep_normalized(k_use, cf_c, mf, f_shift, n_ask, 1e-10)?;
            let mut items: Vec<(C, f64, usize)> = q
                .omegas
                .iter()
                .enumerate()
                .map(|(i, &w)| (w / (2.0 * std::f64::consts::PI), (w * w).re, i))
                .filter(|(f, _, _)| {
                    (asm.min_freq_hz <= 0.0 || f.re >= asm.min_freq_hz)
                        && max_f.is_none_or(|mx| f.re <= mx * (1.0 + 1e-6))
                })
                .collect();
            truncate_cross_modes(&mut items, n_modes, f_shift);
            let kept_res: Vec<f64> =
                items.iter().map(|&(_, _, i)| q.residuals.get(i).copied().unwrap_or(0.0)).collect();
            let conv = crate::solid::effective_converged(q.converged, &kept_res, n_modes);
            Ok((items, q.vectors, "shift_invert_qep", q.residuals, q.restarts, conv, q.dim, None))
        } else {
            let pairs = if use_mixed_fp32 {
                eigs_complex_projected_mixed(k_use, mf, c(sigma, 0.0), n_ask, 1e-9, None)?
            } else {
                eigs_complex(k_use, mf, c(sigma, 0.0), n_ask, 1e-9, 400)?
            };
            let rg_res = crate::diag::rigal_gaches_complex_residuals(k_use, mf, &pairs.values, &pairs.vectors);
            let mut items: Vec<(C, f64, usize)> = pairs
                .values
                .iter()
                .enumerate()
                .filter(|(i, _)| rg_res.get(*i).is_none_or(|r| *r < 1e-6))
                .filter_map(|(i, l)| {
                    let mut f = l.sqrt() / (2.0 * std::f64::consts::PI);
                    if f.re < 0.0 {
                        f = -f;
                    }
                    if !asm.has_loss && l.re <= 0.0 {
                        f = c(0.0, (-l.re).sqrt() / (2.0 * std::f64::consts::PI));
                    }
                    if (asm.min_freq_hz > 0.0 && f.re < asm.min_freq_hz)
                        || max_f.is_some_and(|mx| f.re > mx * (1.0 + 1e-6))
                    {
                        None
                    } else {
                        Some((f, l.re, i))
                    }
                })
                .collect();
            truncate_cross_modes(&mut items, n_modes, f_shift);
            let kept_res: Vec<f64> = items.iter().map(|&(_, _, i)| rg_res.get(i).copied().unwrap_or(0.0)).collect();
            let conv = crate::solid::effective_converged(pairs.converged, &kept_res, n_modes);
            Ok((
                items,
                pairs.vectors.clone(),
                if use_mixed_fp32 { "mixed_fp32_complex" } else { "shift_invert_complex" },
                rg_res,
                pairs.restarts,
                conv,
                pairs.dim,
                None,
            ))
        }
    };

    type Found = (Vec<(C, f64, usize)>, Vec<Vec<C>>, &'static str, Vec<f64>, usize, bool, usize, Option<f64>);
    let mut solved_tuple: Found = if use_contour {
        if let Some(ref pert) = asm.pert {
            let kf_full = if let Some(ref kim) = pert.k_im_f {
                CCsr::axpby(c(1.0, 0.0), kf, c(0.0, 1.0), kim)
            } else {
                kf.clone()
            };
            run_full_solve(&kf_full, pert.c_visc_f.as_ref(), f_shift_eff)?
        } else if let Some(cf_c) = asm.cf_complex.as_ref() {
            run_full_solve(kf, Some(cf_c), f_shift_eff)?
        } else if let Some(cf) = asm.cf.as_ref() {
            let cf_c = to_complex(cf);
            run_full_solve(kf, Some(&cf_c), f_shift_eff)?
        } else {
            run_full_solve(kf, None, f_shift_eff)?
        }
    } else if let Some(cf_c) = asm.cf_complex.as_ref() {
        run_full_solve(kf, Some(cf_c), f_shift_eff)?
    } else if let Some(cf) = asm.cf.as_ref() {
        let cf_c = to_complex(cf);
        run_full_solve(kf, Some(&cf_c), f_shift_eff)?
    } else {
        run_full_solve(kf, None, f_shift_eff)?
    };

    if !use_contour {
        if let Some(ref pert) = asm.pert {
            if !solved_tuple.0.is_empty() {
                let dot_c = |a: &[C], b: &[C]| -> C { a.iter().zip(b).map(|(x, y)| x.conj() * *y).sum() };
                let kept = &solved_tuple.0;
                let raw_vecs = &solved_tuple.1;
                let raw_res = &solved_tuple.3;
                let omegas: Vec<f64> =
                    kept.iter().map(|(f, _, _)| 2.0 * std::f64::consts::PI * f.re.max(0.0)).collect();

                let mut pert_freqs: Vec<C> = Vec::with_capacity(kept.len());
                let mut pert_vecs: Vec<Vec<C>> = Vec::with_capacity(kept.len());
                let mut pert_res: Vec<f64> = Vec::with_capacity(kept.len());
                let mut pos = 0usize;
                while pos < kept.len() {
                    let w0 = omegas[pos];
                    let mut end = pos + 1;
                    while end < kept.len() {
                        let wi = omegas[end];
                        if (wi - w0).abs() / w0.max(wi).max(1.0) >= 1e-3 {
                            break;
                        }
                        end += 1;
                    }
                    let r = end - pos;
                    let mut q_basis: Vec<Vec<C>> = Vec::with_capacity(r);
                    let mut mq_basis: Vec<Vec<C>> = Vec::with_capacity(r);
                    for &(_, _, vec_idx) in &kept[pos..end] {
                        let mut v = raw_vecs[vec_idx].clone();
                        for _pass in 0..2 {
                            for (qb, mqb) in q_basis.iter().zip(&mq_basis) {
                                let ov = mqb.iter().zip(&v).map(|(mqi, vi)| mqi.conj() * *vi).sum::<C>();
                                for (x, qv) in v.iter_mut().zip(qb) {
                                    *x -= ov * *qv;
                                }
                            }
                        }
                        let mut mv = mf.matvec(&v);
                        let norm = dot_c(&v, &mv).re.max(0.0).sqrt();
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
                    let kq: Vec<Vec<C>> = q_basis.iter().map(|q| kf.matvec(q)).collect();
                    let k_diag: Vec<f64> = q_basis.iter().zip(&kq).map(|(q, kqv)| dot_c(q, kqv).re).collect();
                    let omega_bar = omegas[pos..end].iter().sum::<f64>() / r as f64;
                    let ki_q: Option<Vec<Vec<C>>> =
                        pert.k_im_f.as_ref().map(|a| q_basis.iter().map(|q| a.matvec(q)).collect());
                    let cv_q: Option<Vec<Vec<C>>> =
                        pert.c_visc_f.as_ref().map(|a| q_basis.iter().map(|q| a.matvec(q)).collect());

                    let mut d_mat = vec![c(0.0, 0.0); rc * rc];
                    for a in 0..rc {
                        for b in 0..rc {
                            let mut val = c(0.0, 0.0);
                            if let Some(ref kqv) = ki_q {
                                val += dot_c(&q_basis[a], &kqv[b]);
                            }
                            if let Some(ref cqv) = cv_q {
                                val += dot_c(&q_basis[a], &cqv[b]) * omega_bar;
                            }
                            d_mat[a * rc + b] = val;
                        }
                    }
                    for a in 0..rc {
                        for b in 0..=a {
                            let avg = (d_mat[a * rc + b] + d_mat[b * rc + a].conj()) * 0.5;
                            d_mat[a * rc + b] = avg;
                            d_mat[b * rc + a] = avg.conj();
                        }
                    }
                    let k_mean = k_diag.iter().sum::<f64>() / rc as f64;
                    let k_spread = k_diag.iter().copied().fold(f64::NEG_INFINITY, f64::max)
                        - k_diag.iter().copied().fold(f64::INFINITY, f64::min);
                    let use_subspace_diag = rc > 1 && k_spread <= 1e-5 * k_mean.abs().max(1.0);
                    if use_subspace_diag {
                        let mut lift = vec![0.0; 4 * rc * rc];
                        for a in 0..rc {
                            for b in 0..rc {
                                let e = d_mat[a * rc + b];
                                lift[a * (2 * rc) + b] = e.re;
                                lift[a * (2 * rc) + (rc + b)] = -e.im;
                                lift[(rc + a) * (2 * rc) + b] = e.im;
                                lift[(rc + a) * (2 * rc) + (rc + b)] = e.re;
                            }
                        }
                        let (evals_2, evecs_2) = dense_eigh(&lift, 2 * rc)?;
                        let mut z_basis: Vec<Vec<C>> = Vec::with_capacity(rc);
                        let mut z_deltas: Vec<f64> = Vec::with_capacity(rc);
                        for (ev_i, &delta_val) in evals_2.iter().enumerate() {
                            let v2 = &evecs_2[ev_i];
                            let mut z: Vec<C> = (0..rc).map(|b| c(v2[b], v2[rc + b])).collect();
                            for prev in &z_basis {
                                let overlap = dot_c(prev, &z);
                                for (za, pb) in z.iter_mut().zip(prev) {
                                    *za -= overlap * *pb;
                                }
                            }
                            let znorm = z.iter().map(|a| a.norm_sqr()).sum::<f64>().sqrt();
                            if znorm > 0.2 {
                                let inv = 1.0 / znorm;
                                z.iter_mut().for_each(|a| *a *= inv);
                                z_basis.push(z);
                                z_deltas.push(delta_val);
                                if z_basis.len() == rc {
                                    break;
                                }
                            }
                        }
                        for a in 0..z_basis.len() {
                            let mut rot = vec![c(0.0, 0.0); n_sys];
                            for (b, qb) in q_basis.iter().enumerate() {
                                let w = z_basis[a][b];
                                if w != c(0.0, 0.0) {
                                    for i in 0..n_sys {
                                        rot[i] += w * qb[i];
                                    }
                                }
                            }
                            let k_eff = dot_c(&rot, &kf.matvec(&rot)).re;
                            let mut f = c(k_eff.max(0.0), z_deltas[a]).sqrt() / (2.0 * std::f64::consts::PI);
                            if f.re < 0.0 {
                                f = -f;
                            }
                            pert_freqs.push(f);
                            pert_vecs.push(rot);
                            pert_res.push(raw_res.get(kept[pos + a].2).copied().unwrap_or(0.0));
                        }
                    } else {
                        for a in 0..rc {
                            let delta = d_mat[a * rc + a].re;
                            let mut f = c(k_diag[a].max(0.0), delta).sqrt() / (2.0 * std::f64::consts::PI);
                            if f.re < 0.0 {
                                f = -f;
                            }
                            pert_freqs.push(f);
                            pert_vecs.push(q_basis[a].clone());
                            pert_res.push(raw_res.get(kept[pos + a].2).copied().unwrap_or(0.0));
                        }
                    }
                    pos = end;
                }

                let min_q = pert_freqs
                    .iter()
                    .filter(|f| f.re > 0.0 && f.im.abs() > 0.0)
                    .map(|f| f.re / (2.0 * f.im.abs()))
                    .fold(f64::INFINITY, f64::min);
                if pert.damping == DampingMode::Auto && min_q < 100.0 {
                    let kf_full = if let Some(ref kim) = pert.k_im_f {
                        CCsr::axpby(c(1.0, 0.0), kf, c(0.0, 1.0), kim)
                    } else {
                        kf.clone()
                    };
                    let f_eff = if f_search > 0.0 {
                        f_search
                    } else {
                        pert_freqs.iter().map(|f| f.re).filter(|&x| x > 0.0).fold(f64::INFINITY, f64::min).max(1.0)
                    };
                    solved_tuple = run_full_solve(&kf_full, pert.c_visc_f.as_ref(), f_eff)?;
                } else {
                    let mut pairs_idx: Vec<(C, f64, usize)> = pert_freqs
                        .into_iter()
                        .enumerate()
                        .map(|(i, f)| {
                            let w = c(2.0 * std::f64::consts::PI, 0.0) * f;
                            (f, (w * w).re, i)
                        })
                        .collect();
                    pairs_idx.sort_by(|a, b| a.0.re.total_cmp(&b.0.re).then_with(|| a.1.total_cmp(&b.1)));
                    solved_tuple = (
                        pairs_idx,
                        pert_vecs,
                        if use_mixed_fp32 { "mixed_fp32_pert_rayleigh" } else { "pert_rayleigh" },
                        pert_res,
                        solved_tuple.4,
                        solved_tuple.5,
                        solved_tuple.6,
                        None,
                    );
                }
            }
        }
    }

    let (mut modes, vectors, solver_kind, raw_res, restarts, converged, kdim, tuple_est) = solved_tuple;
    if let Some(est) = tuple_est {
        contour_est = Some(est);
    }
    if let Some(est) = contour_est {
        match window_count.as_mut() {
            Some(wc) => wc.est_count = Some(est),
            None => {
                let (f_lo, f_hi) = if let Some(f_max) = asm.max_freq_hz {
                    (asm.min_freq_hz, f_max)
                } else {
                    (asm.min_freq_hz.max(0.5 * f_shift_eff), 1.5 * f_shift_eff)
                };
                window_count = Some(CrossWindowCount {
                    method: CrossWindowCountMethod::ContourEstimate,
                    count: est.round().max(0.0) as usize,
                    padded_count: None,
                    est_count: Some(est),
                    f_lo,
                    f_hi,
                });
            }
        }
    }
    let neg_inertia_count =
        if asm.prestress_vm.is_some() && !asm.has_loss { Some(compute_neg_inertia_hermitian(kf, mf)?) } else { None };
    if !asm.has_loss {
        modes.sort_by(|a, b| a.1.total_cmp(&b.1));
    } else {
        modes.sort_by(|a, b| a.0.re.total_cmp(&b.0.re).then_with(|| a.1.total_cmp(&b.1)));
    }
    let mut out_freqs: Vec<C> = vec![];
    let mut out_omega_sq: Vec<f64> = vec![];
    let mut out_vectors: Vec<Vec<C>> = vec![];
    let mut out_residuals: Vec<f64> = vec![];
    for &(fz, w2, i) in modes.iter() {
        let u = if let Some(red) = &asm.red {
            red.expand(&vectors[i])
        } else {
            let mut u = vec![C::new(0.0, 0.0); n];
            for (a, &dof) in free.iter().enumerate() {
                u[dof] = vectors[i][a];
            }
            u
        };
        out_freqs.push(if !asm.has_loss { c(fz.re, 0.0) } else { fz });
        out_omega_sq.push(w2);
        out_vectors.push(u);
        out_residuals.push(raw_res.get(i).copied().unwrap_or(0.0));
    }
    Ok(CrossSolve {
        modes: CrossModes {
            m_az,
            freqs: out_freqs,
            omega_sq: out_omega_sq,
            vectors: out_vectors,
            c6: asm.c6.clone(),
            rho: asm.rho.clone(),
            converged,
        },
        dim: kdim,
        solver_kind,
        residuals: out_residuals,
        restarts,
        window_count,
        neg_inertia_count,
        piezo_energies: None,
    })
}

fn mass_norm(m: &CCsr, u: &[C]) -> f64 {
    let mut acc = 0.0;
    for r in 0..m.nrows() {
        let mut row = c(0.0, 0.0);
        for k in m.indptr()[r]..m.indptr()[r + 1] {
            row += m.values()[k] * u[m.indices()[k] as usize];
        }
        acc += (u[r].conj() * row).re;
    }
    acc
}

#[inline]
fn simplex_bary_coords(re: &RefElement, q: usize, order: usize) -> [f64; 3] {
    let nv = &re.n[q];
    if order == 1 {
        [nv[0], nv[1], nv[2]]
    } else {
        [nv[0] + 0.5 * (nv[3] + nv[4]), nv[1] + 0.5 * (nv[3] + nv[5]), nv[2] + 0.5 * (nv[4] + nv[5])]
    }
}

fn physical_cell_mask(nc: usize, pml_cells: &[bool], rho: &[f64]) -> Vec<bool> {
    let mut phys: Vec<bool> = (0..nc).map(|ci| !pml_cells[ci] && rho[ci] != 0.0).collect();
    if phys.iter().all(|&b| !b) {
        phys = (0..nc).map(|ci| rho[ci] != 0.0).collect();
    }
    phys
}

struct WaveguideModeMetrics {
    x_var: Vec<f64>,
    parities: Vec<&'static str>,
    surface_loc: Vec<f64>,
    surface_depth: Vec<f64>,
}

fn finish_x_var_and_parity(
    q_wv: f64,
    z_max: f64,
    z_min: f64,
    dx2: &[f64],
    dz2: &[f64],
    u2: &[f64],
    sym_norm: &[f64],
    anti_norm: &[f64],
    ke_tot: &[f64],
    ke_top: &[f64],
    ke_z: &[f64],
) -> WaveguideModeMetrics {
    let nm = dx2.len();
    let mut x_var = Vec::with_capacity(nm);
    let mut parities = Vec::with_capacity(nm);
    let mut surface_loc = Vec::with_capacity(nm);
    let mut surface_depth = Vec::with_capacity(nm);
    let h_z = (z_max - z_min).max(1e-30);
    let q2 = q_wv * q_wv;
    for j in 0..nm {
        let denom = dx2[j] + dz2[j] + q2 * u2[j];
        x_var.push(if denom > 0.0 { (dx2[j] / denom).clamp(0.0, 1.0) } else { 0.0 });
        let tot = sym_norm[j] + anti_norm[j];
        let s_sym = if tot > 0.0 { sym_norm[j] / tot } else { 0.5 };
        parities.push(if s_sym >= 0.95 {
            "symmetric"
        } else if s_sym <= 0.05 {
            "antisymmetric"
        } else {
            "mixed"
        });
        let kt = ke_tot[j];
        if kt > 0.0 && kt.is_finite() {
            surface_loc.push((ke_top[j] / kt).clamp(0.0, 1.0));
            let z_bar = ke_z[j] / kt;
            surface_depth.push(((z_max - z_bar) / h_z).clamp(0.0, 1.0));
        } else {
            surface_loc.push(0.0);
            surface_depth.push(0.5);
        }
    }
    WaveguideModeMetrics { x_var, parities, surface_loc, surface_depth }
}

fn push_waveguide_var_and_parity(
    scalars: &mut Vec<(String, Scalar)>,
    mode_scalars: &mut Vec<nyx_physics::ModeScalarMeta>,
    j: usize,
    x_var: f64,
    parity: &str,
    surf_loc: f64,
    surf_depth: f64,
) {
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        j,
        "x variation share",
        "",
        format!("x variation share {}", j + 1),
        Scalar::Num(x_var),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        j,
        "parity",
        "",
        format!("parity {}", j + 1),
        Scalar::Text(parity.to_owned()),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        j,
        "surface localization",
        "",
        format!("surface localization {}", j + 1),
        Scalar::Num(surf_loc),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        j,
        "surface depth fraction",
        "",
        format!("surface depth fraction {}", j + 1),
        Scalar::Num(surf_depth),
    );
}

fn waveguide_x_var_and_parity_simplex(
    mesh: &Discretisation,
    asm: &CrossAssembly,
    q_wv: f64,
    modes_vecs: &[Vec<C>],
) -> Result<WaveguideModeMetrics, String> {
    let nc = mesh.n_cells();
    let order = asm.order;
    let n1 = asm.n1;
    let nm = modes_vecs.len();
    let phys = physical_cell_mask(nc, &asm.pml_cells, &asm.rho);
    let (mut z_min, mut z_max) = (f64::INFINITY, f64::NEG_INFINITY);
    for ci in 0..nc {
        if !phys[ci] {
            continue;
        }
        for &vid in mesh.cell(ci) {
            let z = mesh.point(vid as usize)[1];
            z_min = z_min.min(z);
            z_max = z_max.max(z);
        }
    }
    let z_mid = if z_min.is_finite() { 0.5 * (z_min + z_max) } else { 0.0 };
    let z_surf = if z_min.is_finite() { z_max - 0.25 * (z_max - z_min) } else { f64::INFINITY };
    let empty_names = BTreeMap::new();
    let opts = TransferOptions { snap_rel: 0.0, ..Default::default() };
    let t_idx = TransferIndex::new(SourceMesh::Simplex(mesh), &empty_names, opts).map_err(|e| e.to_string())?;

    let re = RefElement::new(2, order, 2 * order + 2);
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let mut grad = vec![0.0; nloc * 2];
    let mut dofs = Vec::new();
    let mut ref_dofs = Vec::new();
    let mut dx2 = vec![0.0; nm];
    let mut dz2 = vec![0.0; nm];
    let mut u2 = vec![0.0; nm];
    let mut sym_norm = vec![0.0; nm];
    let mut anti_norm = vec![0.0; nm];
    let mut ke_tot = vec![0.0; nm];
    let mut ke_top = vec![0.0; nm];
    let mut ke_z = vec![0.0; nm];
    let parity_signs = [1.0_f64, -1.0, 1.0]; // [ux, uz, uy] across z = z_mid reflection

    for ci in 0..nc {
        if !phys[ci] {
            continue;
        }
        let rho_c = asm.rho[ci].abs();
        let v = mesh.cell(ci);
        let pts = [mesh.point(v[0] as usize), mesh.point(v[1] as usize), mesh.point(v[2] as usize)];
        mesh.cell_dofs(ci, order, &mut dofs);
        for q in 0..re.w.len() {
            shape_gradients(&re, &geo, ci, q, &mut grad);
            let lam = simplex_bary_coords(&re, q, order);
            let x_q = lam[0] * pts[0][0] + lam[1] * pts[1][0] + lam[2] * pts[2][0];
            let z_q = lam[0] * pts[0][1] + lam[1] * pts[1][1] + lam[2] * pts[2][1];
            let z_ref = 2.0 * z_mid - z_q;
            let ref_hit = t_idx.locate(&[x_q, z_ref], None).filter(|loc| phys[loc.cell]);
            let nv_ref = if let Some(loc) = ref_hit {
                mesh.cell_dofs(loc.cell, order, &mut ref_dofs);
                Some(femcore::fem::shape(&loc.coords[..3], order).0)
            } else {
                None
            };
            let w = re.w[q] * geo.vol[ci];
            for (j, u) in modes_vecs.iter().enumerate() {
                let mut u2_q = 0.0;
                for k in 0..3 {
                    let mut u_val = c(0.0, 0.0);
                    let mut dux = c(0.0, 0.0);
                    let mut duz = c(0.0, 0.0);
                    for a in 0..nloc {
                        let ua = u[k * n1 + dofs[a]];
                        u_val += ua * re.n[q][a];
                        dux += ua * grad[a * 2];
                        duz += ua * grad[a * 2 + 1];
                    }
                    dx2[j] += w * dux.norm_sqr();
                    dz2[j] += w * duz.norm_sqr();
                    let nv2 = u_val.norm_sqr();
                    u2[j] += w * nv2;
                    u2_q += nv2;

                    let u_ref = if let Some(ref nr) = nv_ref {
                        let mut acc = c(0.0, 0.0);
                        for b in 0..nr.len() {
                            acc += u[k * n1 + ref_dofs[b]] * nr[b];
                        }
                        acc * parity_signs[k]
                    } else {
                        c(0.0, 0.0)
                    };
                    sym_norm[j] += w * (u_val + u_ref).norm_sqr();
                    anti_norm[j] += w * (u_val - u_ref).norm_sqr();
                }
                let kw = w * rho_c * u2_q;
                ke_tot[j] += kw;
                ke_z[j] += kw * z_q;
                if z_q >= z_surf {
                    ke_top[j] += kw;
                }
            }
        }
    }
    Ok(finish_x_var_and_parity(
        q_wv,
        if z_max.is_finite() { z_max } else { 0.0 },
        if z_min.is_finite() { z_min } else { 0.0 },
        &dx2,
        &dz2,
        &u2,
        &sym_norm,
        &anti_norm,
        &ke_tot,
        &ke_top,
        &ke_z,
    ))
}

fn waveguide_x_var_and_parity_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    asm: &CrossAssembly,
    q_wv: f64,
    modes_vecs: &[Vec<C>],
) -> Result<WaveguideModeMetrics, String> {
    let nc = mixed.n_cells();
    let space = dof_map.space;
    let order = space.order();
    let n1 = asm.n1;
    let nm = modes_vecs.len();
    let phys = physical_cell_mask(nc, &asm.pml_cells, &asm.rho);
    let (mut z_min, mut z_max) = (f64::INFINITY, f64::NEG_INFINITY);
    for ci in 0..nc {
        if !phys[ci] {
            continue;
        }
        for &vid in mixed.cell(ci) {
            let z = mixed.point(vid as usize)[1];
            z_min = z_min.min(z);
            z_max = z_max.max(z);
        }
    }
    let z_mid = if z_min.is_finite() { 0.5 * (z_min + z_max) } else { 0.0 };
    let z_surf = if z_min.is_finite() { z_max - 0.25 * (z_max - z_min) } else { f64::INFINITY };
    let empty_names = BTreeMap::new();
    let opts = TransferOptions { snap_rel: 0.0, ..Default::default() };
    let t_idx = TransferIndex::new(SourceMesh::Mixed(mixed), &empty_names, opts).map_err(|e| e.to_string())?;

    let (mut vals, mut dxi, mut sn, mut sdn) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut dx2 = vec![0.0; nm];
    let mut dz2 = vec![0.0; nm];
    let mut u2 = vec![0.0; nm];
    let mut sym_norm = vec![0.0; nm];
    let mut anti_norm = vec![0.0; nm];
    let mut ke_tot = vec![0.0; nm];
    let mut ke_top = vec![0.0; nm];
    let mut ke_z = vec![0.0; nm];
    let parity_signs = [1.0_f64, -1.0, 1.0];

    for ci in 0..nc {
        if !phys[ci] {
            continue;
        }
        let rho_c = asm.rho[ci].abs();
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let rule = quad_rule_mixed(ct, if iso.curved { (2 * order + 4).max(6) } else { 2 * order + 2 });
        let cdofs = dof_map.cell_dofs(ci);
        let nloc = cdofs.len();
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            let x_q = jg.x[0];
            let z_q = jg.x[1];
            let z_ref = 2.0 * z_mid - z_q;
            let ref_hit = t_idx.locate(&[x_q, z_ref], None).filter(|loc| phys[loc.cell]);
            let ref_data = ref_hit.map(|loc| {
                let rct = mixed.cell_type(loc.cell);
                let rdofs = dof_map.cell_dofs(loc.cell);
                let (nr, _) = lagrange_shape(rct, space, &loc.coords[..3]);
                (rdofs, nr)
            });
            let w = wq * jg.det.abs();
            for (j, u) in modes_vecs.iter().enumerate() {
                let mut u2_q = 0.0;
                for k in 0..3 {
                    let mut u_val = c(0.0, 0.0);
                    let mut dux = c(0.0, 0.0);
                    let mut duz = c(0.0, 0.0);
                    for a in 0..nloc {
                        let gp = jg.map_grad(dxi[a]);
                        let ua = u[k * n1 + cdofs[a]];
                        u_val += ua * vals[a];
                        dux += ua * gp[0];
                        duz += ua * gp[1];
                    }
                    dx2[j] += w * dux.norm_sqr();
                    dz2[j] += w * duz.norm_sqr();
                    let nv2 = u_val.norm_sqr();
                    u2[j] += w * nv2;
                    u2_q += nv2;

                    let u_ref = if let Some((rdofs, ref nr)) = ref_data {
                        let mut acc = c(0.0, 0.0);
                        for b in 0..nr.len() {
                            acc += u[k * n1 + rdofs[b]] * nr[b];
                        }
                        acc * parity_signs[k]
                    } else {
                        c(0.0, 0.0)
                    };
                    sym_norm[j] += w * (u_val + u_ref).norm_sqr();
                    anti_norm[j] += w * (u_val - u_ref).norm_sqr();
                }
                let kw = w * rho_c * u2_q;
                ke_tot[j] += kw;
                ke_z[j] += kw * z_q;
                if z_q >= z_surf {
                    ke_top[j] += kw;
                }
            }
        }
    }
    Ok(finish_x_var_and_parity(
        q_wv,
        if z_max.is_finite() { z_max } else { 0.0 },
        if z_min.is_finite() { z_min } else { 0.0 },
        &dx2,
        &dz2,
        &u2,
        &sym_norm,
        &anti_norm,
        &ke_tot,
        &ke_top,
        &ke_z,
    ))
}

const N_AX_RBINS: usize = 24;

#[derive(Clone, Debug)]
struct AxisymClassMetrics {
    longitudinal_share: f64,
    toroidal_share: f64,
    sph_radial_share: f64,
    radial_nodes: usize,
    angular_order: usize,
    axial_parity: &'static str,
    mode_class: &'static str,
}

struct AxisymClassAcc {
    m_az: f64,
    r_min: f64,
    r_max: f64,
    z_c: f64,
    h_z: f64,
    div2_int: Vec<f64>,
    curl2_int: Vec<f64>,
    curl_sph_r2_int: Vec<f64>,
    ke_tot: Vec<f64>,
    ke_sph_r: Vec<f64>,
    ke_theta: Vec<f64>,
    ang_sph_num: Vec<f64>,
    ang_sph_den: Vec<f64>,
    ang_tor_num: Vec<f64>,
    sym_norm: Vec<f64>,
    anti_norm: Vec<f64>,
    half_bins: Vec<[[C; N_AX_RBINS]; 3]>,
    half_bin_e: Vec<[f64; 3]>,
    all_bins: Vec<[[C; N_AX_RBINS]; 3]>,
    all_bin_e: Vec<[f64; 3]>,
}

impl AxisymClassAcc {
    fn new(nm: usize, m_az: f64, r_min: f64, r_max: f64, z_c: f64, h_z: f64) -> Self {
        Self {
            m_az,
            r_min,
            r_max,
            z_c,
            h_z,
            div2_int: vec![0.0; nm],
            curl2_int: vec![0.0; nm],
            curl_sph_r2_int: vec![0.0; nm],
            ke_tot: vec![0.0; nm],
            ke_sph_r: vec![0.0; nm],
            ke_theta: vec![0.0; nm],
            ang_sph_num: vec![0.0; nm],
            ang_sph_den: vec![0.0; nm],
            ang_tor_num: vec![0.0; nm],
            sym_norm: vec![0.0; nm],
            anti_norm: vec![0.0; nm],
            half_bins: vec![[[c(0.0, 0.0); N_AX_RBINS]; 3]; nm],
            half_bin_e: vec![[0.0; 3]; nm],
            all_bins: vec![[[c(0.0, 0.0); N_AX_RBINS]; 3]; nm],
            all_bin_e: vec![[0.0; 3]; nm],
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn push_qp(
        &mut self,
        j: usize,
        r: f64,
        z: f64,
        w_area: f64,
        rho_c: f64,
        r_tol: f64,
        u_loc: [C; 3],
        du_dr: [C; 3],
        du_dz: [C; 3],
        u_ref: [C; 3],
    ) {
        let w_r = w_area * 2.0 * std::f64::consts::PI * r.max(0.0);
        let w_m = w_r * rho_c.abs();
        let dz = z - self.z_c;
        let big_r = (r * r + dz * dz).sqrt().max(1e-30);
        let (rr_hat, rz_hat) = (r / big_r, dz / big_r);
        let u_sph_r = u_loc[0].scale(rr_hat) + u_loc[1].scale(rz_hat);

        let m = self.m_az;
        let jm = c(0.0, -m);
        let (div, curl_r, curl_z, curl_t) = if r > r_tol {
            let inv_r = 1.0 / r;
            let s_tt = (u_loc[0] + jm * u_loc[2]).scale(inv_r);
            let div = du_dr[0] + du_dz[1] + s_tt;
            let curl_r = (jm * u_loc[1]).scale(inv_r) - du_dz[2];
            let curl_z = du_dr[2] + (u_loc[2] - jm * u_loc[0]).scale(inv_r);
            let curl_t = du_dz[0] - du_dr[1];
            (div, curl_r, curl_z, curl_t)
        } else {
            let m0 = m.abs() < 0.5;
            let div = if m0 { du_dr[0].scale(2.0) + du_dz[1] } else { du_dz[1] };
            let curl_z = if m0 { du_dr[2].scale(2.0) } else { du_dr[2] };
            let curl_t = du_dz[0] - du_dr[1];
            (div, c(0.0, 0.0), curl_z, curl_t)
        };
        let curl_sph_r = curl_r.scale(rr_hat) + curl_z.scale(rz_hat);

        let u2 = u_loc[0].norm_sqr() + u_loc[1].norm_sqr() + u_loc[2].norm_sqr();
        self.ke_tot[j] += w_m * u2;
        self.ke_sph_r[j] += w_m * u_sph_r.norm_sqr();
        self.ke_theta[j] += w_m * u_loc[2].norm_sqr();
        self.div2_int[j] += w_r * div.norm_sqr();
        self.curl2_int[j] += w_r * (curl_r.norm_sqr() + curl_z.norm_sqr() + curl_t.norm_sqr());
        self.curl_sph_r2_int[j] += w_r * curl_sph_r.norm_sqr();

        let dtheta = |d_r: C, d_z: C| -> C { d_r.scale(dz) - d_z.scale(r) };
        let du_sph_dth = (u_loc[0].scale(rz_hat) - u_loc[1].scale(rr_hat))
            + dtheta(du_dr[0], du_dz[0]).scale(rr_hat)
            + dtheta(du_dr[1], du_dz[1]).scale(rz_hat);
        let sph_phi_term = if r > r_tol { (m * big_r / r).powi(2) * u_sph_r.norm_sqr() } else { 0.0 };
        self.ang_sph_num[j] += w_m * (du_sph_dth.norm_sqr() + sph_phi_term);
        self.ang_sph_den[j] += w_m * u_sph_r.norm_sqr();

        let mut du_dth_sq = 0.0;
        for (&dr_k, &dz_k) in du_dr.iter().zip(&du_dz) {
            du_dth_sq += dtheta(dr_k, dz_k).norm_sqr();
        }
        let cart_phi_sq = if r > r_tol {
            let rr_r = (big_r / r).powi(2);
            let dux_dphi = jm * u_loc[0] - u_loc[2];
            let duy_dphi = u_loc[0] + jm * u_loc[2];
            let duz_dphi = jm * u_loc[1];
            rr_r * (dux_dphi.norm_sqr() + duy_dphi.norm_sqr() + duz_dphi.norm_sqr())
        } else {
            0.0
        };
        self.ang_tor_num[j] += w_m * (du_dth_sq + cart_phi_sq);

        for (uk, ur) in u_loc.iter().zip(&u_ref) {
            self.sym_norm[j] += w_m * (*uk + *ur).norm_sqr();
            self.anti_norm[j] += w_m * (*uk - *ur).norm_sqr();
        }

        let dr_span = (self.r_max - self.r_min).max(1e-30);
        let b =
            (((r - self.r_min) / dr_span) * (N_AX_RBINS as f64)).floor().clamp(0.0, (N_AX_RBINS - 1) as f64) as usize;
        let in_half = dz >= -1e-12 * self.h_z && dz <= 0.55 * self.h_z.max(1e-30);
        for (k, &uk) in u_loc.iter().enumerate() {
            let v = uk.scale(w_m.sqrt());
            let v2 = w_m * uk.norm_sqr();
            self.all_bins[j][k][b] += v;
            self.all_bin_e[j][k] += v2;
            if in_half {
                self.half_bins[j][k][b] += v;
                self.half_bin_e[j][k] += v2;
            }
        }
    }

    fn finish(self) -> Vec<AxisymClassMetrics> {
        let nm = self.ke_tot.len();
        let m_abs = self.m_az.abs().round() as usize;
        let mut out = Vec::with_capacity(nm);
        for j in 0..nm {
            let helm_tot = self.div2_int[j] + self.curl2_int[j];
            let longitudinal_share = if helm_tot > 0.0 { (self.div2_int[j] / helm_tot).clamp(0.0, 1.0) } else { 0.0 };
            let toroidal_share =
                if helm_tot > 0.0 { (self.curl_sph_r2_int[j] / helm_tot).clamp(0.0, 1.0) } else { 0.0 };
            let sph_radial_share =
                if self.ke_tot[j] > 0.0 { (self.ke_sph_r[j] / self.ke_tot[j]).clamp(0.0, 1.0) } else { 0.0 };
            let az_share = if self.ke_tot[j] > 0.0 { (self.ke_theta[j] / self.ke_tot[j]).clamp(0.0, 1.0) } else { 0.0 };

            let is_toroidal =
                az_share > 0.99 || (toroidal_share > 0.60 && longitudinal_share < 0.08 && sph_radial_share < 0.15);
            let mode_class = if is_toroidal {
                "toroidal"
            } else if longitudinal_share >= 0.50 {
                "quasi-longitudinal"
            } else if toroidal_share < 0.20 {
                "spheroidal"
            } else {
                "quasi-shear"
            };

            let lambda_om = if is_toroidal {
                if self.ke_tot[j] > 0.0 {
                    (self.ang_tor_num[j] / self.ke_tot[j]).max(0.0)
                } else {
                    0.0
                }
            } else if self.ang_sph_den[j] > 0.0 {
                (self.ang_sph_num[j] / self.ang_sph_den[j]).max(0.0)
            } else if self.ke_tot[j] > 0.0 {
                (self.ang_tor_num[j] / self.ke_tot[j]).max(0.0)
            } else {
                0.0
            };
            let l_est = ((-1.0 + (1.0 + 4.0 * lambda_om).sqrt()) * 0.5).round().max(m_abs as f64) as usize;
            let angular_order = if is_toroidal { l_est.max(1) } else { l_est };

            let par_tot = self.sym_norm[j] + self.anti_norm[j];
            let s_sym = if par_tot > 0.0 { self.sym_norm[j] / par_tot } else { 0.5 };
            let axial_parity = if s_sym >= 0.95 {
                "symmetric"
            } else if s_sym <= 0.05 {
                "antisymmetric"
            } else {
                "mixed"
            };

            let (bins_use, e_use) = if self.half_bin_e[j].iter().sum::<f64>() > 1e-12 * self.ke_tot[j] {
                (&self.half_bins[j], &self.half_bin_e[j])
            } else {
                (&self.all_bins[j], &self.all_bin_e[j])
            };
            let k_dom = (0..3).max_by(|&a, &b| e_use[a].total_cmp(&e_use[b])).unwrap_or(0);
            let prof = &bins_use[k_dom];
            let peak_c = prof.iter().copied().fold(c(0.0, 0.0), |m, v| if v.norm() > m.norm() { v } else { m });
            let radial_nodes = if peak_c.norm() > 0.0 {
                let phase = peak_c.conj() / peak_c.norm();
                let thresh = 0.08 * peak_c.norm();
                let mut prev_sign = 0i8;
                let mut flips = 0usize;
                for &v in prof {
                    let s_val = (v * phase).re;
                    if s_val.abs() >= thresh {
                        let sgn = if s_val > 0.0 { 1i8 } else { -1i8 };
                        if prev_sign != 0 && sgn != prev_sign {
                            flips += 1;
                        }
                        prev_sign = sgn;
                    }
                }
                flips
            } else {
                0
            };

            out.push(AxisymClassMetrics {
                longitudinal_share,
                toroidal_share,
                sph_radial_share,
                radial_nodes,
                angular_order,
                axial_parity,
                mode_class,
            });
        }
        out
    }
}

fn push_axisym_class_metrics(
    scalars: &mut Vec<(String, Scalar)>,
    mode_scalars: &mut Vec<nyx_physics::ModeScalarMeta>,
    j: usize,
    m: &AxisymClassMetrics,
) {
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        j,
        "longitudinal share",
        "",
        format!("longitudinal share {}", j + 1),
        Scalar::Num(m.longitudinal_share),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        j,
        "toroidal share",
        "",
        format!("toroidal share {}", j + 1),
        Scalar::Num(m.toroidal_share),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        j,
        "spheroidal radial share",
        "",
        format!("spheroidal radial share {}", j + 1),
        Scalar::Num(m.sph_radial_share),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        j,
        "radial nodes",
        "",
        format!("radial nodes {}", j + 1),
        Scalar::Num(m.radial_nodes as f64),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        j,
        "angular order",
        "",
        format!("angular order {}", j + 1),
        Scalar::Num(m.angular_order as f64),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        j,
        "axial parity",
        "",
        format!("axial parity {}", j + 1),
        Scalar::Text(m.axial_parity.to_owned()),
    );
    nyx_physics::push_mode_scalar(
        scalars,
        mode_scalars,
        j,
        "mode class",
        "",
        format!("mode class {}", j + 1),
        Scalar::Text(m.mode_class.to_owned()),
    );
}

fn axisym_mode_classification_simplex(
    mesh: &Discretisation,
    asm: &CrossAssembly,
    m_az: f64,
    modes_vecs: &[Vec<C>],
) -> Result<Vec<AxisymClassMetrics>, String> {
    let nc = mesh.n_cells();
    let order = asm.order;
    let n1 = asm.n1;
    let nm = modes_vecs.len();
    let phys = physical_cell_mask(nc, &asm.pml_cells, &asm.rho);
    let re = RefElement::new(2, order, 2 * order + 2);
    let geo = geometry(mesh);
    let nloc = re.nloc;

    let (mut r_min, mut r_max, mut z_min, mut z_max) =
        (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
    let (mut m_tot, mut mz_tot) = (0.0_f64, 0.0_f64);
    for ci in 0..nc {
        if !phys[ci] {
            continue;
        }
        let v = mesh.cell(ci);
        let pts = [mesh.point(v[0] as usize), mesh.point(v[1] as usize), mesh.point(v[2] as usize)];
        for pt in pts {
            r_min = r_min.min(pt[0]);
            r_max = r_max.max(pt[0]);
            z_min = z_min.min(pt[1]);
            z_max = z_max.max(pt[1]);
        }
        for q in 0..re.w.len() {
            let lam = simplex_bary_coords(&re, q, order);
            let r_q = (lam[0] * pts[0][0] + lam[1] * pts[1][0] + lam[2] * pts[2][0]).max(0.0);
            let z_q = lam[0] * pts[0][1] + lam[1] * pts[1][1] + lam[2] * pts[2][1];
            let wm = re.w[q] * geo.vol[ci] * r_q * asm.rho[ci].abs();
            m_tot += wm;
            mz_tot += wm * z_q;
        }
    }
    let z_c = if m_tot > 0.0 {
        mz_tot / m_tot
    } else if z_min.is_finite() {
        0.5 * (z_min + z_max)
    } else {
        0.0
    };
    let h_z = if z_min.is_finite() { z_max - z_min } else { 0.0 };
    let r_tol = 1e-11 * (r_max - r_min).max(h_z).max(1e-30);
    let mut acc = AxisymClassAcc::new(
        nm,
        m_az,
        if r_min.is_finite() { r_min } else { 0.0 },
        if r_max.is_finite() { r_max } else { 1.0 },
        z_c,
        h_z,
    );

    let empty_names = BTreeMap::new();
    let opts = TransferOptions { snap_rel: 0.0, ..Default::default() };
    let t_idx = TransferIndex::new(SourceMesh::Simplex(mesh), &empty_names, opts).map_err(|e| e.to_string())?;
    let mut grad = vec![0.0; nloc * 2];
    let mut dofs = Vec::new();
    let mut ref_dofs = Vec::new();
    let parity_signs = [1.0_f64, -1.0, 1.0];

    for ci in 0..nc {
        if !phys[ci] {
            continue;
        }
        let v = mesh.cell(ci);
        let pts = [mesh.point(v[0] as usize), mesh.point(v[1] as usize), mesh.point(v[2] as usize)];
        mesh.cell_dofs(ci, order, &mut dofs);
        for q in 0..re.w.len() {
            shape_gradients(&re, &geo, ci, q, &mut grad);
            let lam = simplex_bary_coords(&re, q, order);
            let r_q = lam[0] * pts[0][0] + lam[1] * pts[1][0] + lam[2] * pts[2][0];
            let z_q = lam[0] * pts[0][1] + lam[1] * pts[1][1] + lam[2] * pts[2][1];
            let z_ref = 2.0 * z_c - z_q;
            let ref_hit = t_idx.locate(&[r_q, z_ref], None).filter(|loc| phys[loc.cell]);
            let nv_ref = if let Some(loc) = ref_hit {
                mesh.cell_dofs(loc.cell, order, &mut ref_dofs);
                Some(femcore::fem::shape(&loc.coords[..3], order).0)
            } else {
                None
            };
            let w_area = re.w[q] * geo.vol[ci];
            for (j, u) in modes_vecs.iter().enumerate() {
                let mut u_loc = [c(0.0, 0.0); 3];
                let mut du_dr = [c(0.0, 0.0); 3];
                let mut du_dz = [c(0.0, 0.0); 3];
                let mut u_ref = [c(0.0, 0.0); 3];
                for k in 0..3 {
                    for a in 0..nloc {
                        let ua = u[k * n1 + dofs[a]];
                        u_loc[k] += ua * re.n[q][a];
                        du_dr[k] += ua * grad[a * 2];
                        du_dz[k] += ua * grad[a * 2 + 1];
                    }
                    if let Some(ref nr) = nv_ref {
                        let mut ar = c(0.0, 0.0);
                        for b in 0..nr.len() {
                            ar += u[k * n1 + ref_dofs[b]] * nr[b];
                        }
                        u_ref[k] = ar.scale(parity_signs[k]);
                    }
                }
                acc.push_qp(j, r_q, z_q, w_area, asm.rho[ci], r_tol, u_loc, du_dr, du_dz, u_ref);
            }
        }
    }
    Ok(acc.finish())
}

fn axisym_mode_classification_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    asm: &CrossAssembly,
    m_az: f64,
    modes_vecs: &[Vec<C>],
) -> Result<Vec<AxisymClassMetrics>, String> {
    let nc = mixed.n_cells();
    let space = dof_map.space;
    let order = space.order();
    let n1 = asm.n1;
    let nm = modes_vecs.len();
    let phys = physical_cell_mask(nc, &asm.pml_cells, &asm.rho);
    let (mut vals, mut dxi, mut sn, mut sdn) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());

    let (mut r_min, mut r_max, mut z_min, mut z_max) =
        (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
    let (mut m_tot, mut mz_tot) = (0.0_f64, 0.0_f64);
    for ci in 0..nc {
        if !phys[ci] {
            continue;
        }
        for &vid in mixed.cell(ci) {
            let pt = mixed.point(vid as usize);
            r_min = r_min.min(pt[0]);
            r_max = r_max.max(pt[0]);
            z_min = z_min.min(pt[1]);
            z_max = z_max.max(pt[1]);
        }
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let rule = quad_rule_mixed(ct, if iso.curved { (2 * order + 4).max(6) } else { 2 * order + 2 });
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            let wm = wq * jg.det.abs() * jg.x[0].max(0.0) * asm.rho[ci].abs();
            m_tot += wm;
            mz_tot += wm * jg.x[1];
        }
    }
    let z_c = if m_tot > 0.0 {
        mz_tot / m_tot
    } else if z_min.is_finite() {
        0.5 * (z_min + z_max)
    } else {
        0.0
    };
    let h_z = if z_min.is_finite() { z_max - z_min } else { 0.0 };
    let r_tol = 1e-11 * (r_max - r_min).max(h_z).max(1e-30);
    let mut acc = AxisymClassAcc::new(
        nm,
        m_az,
        if r_min.is_finite() { r_min } else { 0.0 },
        if r_max.is_finite() { r_max } else { 1.0 },
        z_c,
        h_z,
    );

    let empty_names = BTreeMap::new();
    let opts = TransferOptions { snap_rel: 0.0, ..Default::default() };
    let t_idx = TransferIndex::new(SourceMesh::Mixed(mixed), &empty_names, opts).map_err(|e| e.to_string())?;
    let parity_signs = [1.0_f64, -1.0, 1.0];

    for ci in 0..nc {
        if !phys[ci] {
            continue;
        }
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let rule = quad_rule_mixed(ct, if iso.curved { (2 * order + 4).max(6) } else { 2 * order + 2 });
        let cdofs = dof_map.cell_dofs(ci);
        let nloc = cdofs.len();
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            let (r_q, z_q) = (jg.x[0], jg.x[1]);
            let z_ref = 2.0 * z_c - z_q;
            let ref_hit = t_idx.locate(&[r_q, z_ref], None).filter(|loc| phys[loc.cell]);
            let ref_data = ref_hit.map(|loc| {
                let rct = mixed.cell_type(loc.cell);
                let rdofs = dof_map.cell_dofs(loc.cell);
                let (nr, _) = lagrange_shape(rct, space, &loc.coords[..3]);
                (rdofs, nr)
            });
            let w_area = wq * jg.det.abs();
            for (j, u) in modes_vecs.iter().enumerate() {
                let mut u_loc = [c(0.0, 0.0); 3];
                let mut du_dr = [c(0.0, 0.0); 3];
                let mut du_dz = [c(0.0, 0.0); 3];
                let mut u_ref = [c(0.0, 0.0); 3];
                for k in 0..3 {
                    for a in 0..nloc {
                        let gp = jg.map_grad(dxi[a]);
                        let ua = u[k * n1 + cdofs[a]];
                        u_loc[k] += ua * vals[a];
                        du_dr[k] += ua * gp[0];
                        du_dz[k] += ua * gp[1];
                    }
                    if let Some((rdofs, ref nr)) = ref_data {
                        let mut ar = c(0.0, 0.0);
                        for b in 0..nr.len() {
                            ar += u[k * n1 + rdofs[b]] * nr[b];
                        }
                        u_ref[k] = ar.scale(parity_signs[k]);
                    }
                }
                acc.push_qp(j, r_q, z_q, w_area, asm.rho[ci], r_tol, u_loc, du_dr, du_dz, u_ref);
            }
        }
    }
    Ok(acc.finish())
}

pub fn cross_section_fields(
    mesh: &Discretisation,
    asm: &CrossAssembly,
    solved: &CrossSolve,
) -> Result<SolveResult, String> {
    let (n1, order, has_loss) = (asm.n1, asm.order, asm.has_loss);
    let modes = &solved.modes;
    let mut solutions = vec![];
    let mut scalars = vec![];
    let mut mode_scalars = vec![];
    let mut unstable_count = 0usize;

    let any_pml = asm.pml_cells.iter().any(|&p| p);
    let has_interior = asm.pml_cells.iter().zip(&asm.rho).any(|(&p, &r)| !p && r > 0.0);
    let (m_all, m_pml) = if any_pml {
        let rho_pml: Vec<f64> = asm.rho.iter().zip(&asm.pml_cells).map(|(r, &p)| if p { *r } else { 0.0 }).collect();
        match asm.kind {
            CrossSection::Axisymmetric(_) => (
                Some(crate::axisym::assemble_mass_axisym(mesh, &asm.rho, order, None)),
                Some(crate::axisym::assemble_mass_axisym(mesh, &rho_pml, order, None)),
            ),
            CrossSection::Waveguide(_) => {
                let m1_all = assemble_mass(mesh, order, &asm.rho);
                let m1_pml = assemble_mass(mesh, order, &rho_pml);
                (
                    Some(to_complex(&Csr::block_diag(&[&m1_all, &m1_all, &m1_all]))),
                    Some(to_complex(&Csr::block_diag(&[&m1_pml, &m1_pml, &m1_pml]))),
                )
            }
        }
    } else {
        (None, None)
    };

    let mut domains: Vec<i32> = (0..mesh.n_cells())
        .filter(|&ci| !asm.pml_cells[ci] && asm.rho[ci] != 0.0)
        .map(|ci| mesh.cell_labels[ci])
        .collect();
    domains.sort_unstable();
    domains.dedup();
    let class: Vec<usize> = (0..mesh.n_cells())
        .map(|ci| {
            if asm.pml_cells[ci] {
                usize::MAX
            } else {
                domains.binary_search(&mesh.cell_labels[ci]).unwrap_or(usize::MAX)
            }
        })
        .collect();
    let energy = match asm.kind {
        CrossSection::Axisymmetric(_) => {
            crate::axisym::mode_energy_axisym(mesh, &asm.rho, order, &class, domains.len(), &modes.vectors)
        }
        CrossSection::Waveguide(_) => {
            crate::waveguide::mode_energy_waveguide(mesh, &asm.rho, order, &class, domains.len(), &modes.vectors)
        }
    };
    let share_names = match asm.kind {
        CrossSection::Axisymmetric(_) => ["radial", "axial", "azimuthal"],
        CrossSection::Waveguide(_) => ["lateral", "vertical", "longitudinal"],
    };
    let vol_factor = match asm.kind {
        CrossSection::Axisymmetric(_) => 2.0 * std::f64::consts::PI,
        CrossSection::Waveguide(_) => 1.0,
    };
    let (wg_metrics, ax_metrics) = match asm.kind {
        CrossSection::Waveguide(q_wv) => {
            (Some(waveguide_x_var_and_parity_simplex(mesh, asm, q_wv, &modes.vectors)?), None)
        }
        CrossSection::Axisymmetric(m_az) => {
            (None, Some(axisym_mode_classification_simplex(mesh, asm, m_az, &modes.vectors)?))
        }
    };

    for (j, &fz_raw) in modes.freqs.iter().enumerate() {
        let fz = if !has_loss { c(fz_raw.re, 0.0) } else { fz_raw };
        let freq = fz.re;
        let is_amplifying = fz.im < -AMPLIFYING_IM_TOL * fz.re.abs().max(1e-30);
        if is_amplifying {
            unstable_count += 1;
        }

        let u = &modes.vectors[j];
        let u_mech = &u[..3 * n1];
        let big = u_mech.iter().cloned().fold(c(0.0, 0.0), |m, z| if z.norm() > m.norm() { z } else { m });
        let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
        let scale = 1.0 / big.norm().max(1e-300);
        let comp = |k: usize| -> Vec<C> { (0..n1).map(|a| u[k * n1 + a] * rot * scale).collect() };
        let (ux, uy, uz) = (comp(0), comp(1), comp(2));
        let mag: Vec<f64> = (0..n1).map(|a| (ux[a].norm_sqr() + uy[a].norm_sqr() + uz[a].norm_sqr()).sqrt()).collect();
        let re = |v: &[C]| -> Vec<f64> { v.iter().map(|z| z.re).collect() };
        let names = ["ux", "uz", "uy"];
        let mut fields = vec![
            Field::scalar("|u|", "a.u.", mag),
            Field::scalar(format!("Re {}", names[0]), "a.u.", re(&ux)),
            Field::scalar(format!("Re {}", names[1]), "a.u.", re(&uy)),
            Field::scalar(format!("Re {}", names[2]), "a.u.", re(&uz)),
            Field::scalar(format!("|{}|", names[2]), "a.u.", uz.iter().map(|z| z.norm()).collect()),
        ];
        if asm.is_piezo {
            let phi = comp(3);
            fields.push(Field::scalar("|phi|", "a.u.", phi.iter().map(|z| z.norm()).collect()));
            fields.push(Field::scalar("Re phi", "a.u.", re(&phi)));
        }
        let (layer_fraction, phys_mass_norm) = match (&m_all, &m_pml) {
            (Some(ma), Some(mp)) => {
                let (tot, in_layer) = (mass_norm(ma, u_mech), mass_norm(mp, u_mech));
                let lf = if tot > 0.0 { (in_layer / tot).clamp(0.0, 1.0) } else { 0.0 };
                (lf, (tot - in_layer).max(0.0) * scale * scale * vol_factor)
            }
            _ => (0.0, 0.0),
        };
        let nloc = mesh.nloc(order);
        let mut cells = femcore::fields::CellFields::new(mesh, order);
        for (k, name) in names.iter().enumerate() {
            let (mut re_c, mut im_c) =
                (Vec::with_capacity(mesh.n_cells() * nloc), Vec::with_capacity(mesh.n_cells() * nloc));
            let mut dofs = Vec::new();
            for cell in 0..mesh.n_cells() {
                mesh.cell_dofs(cell, order, &mut dofs);
                for &d in dofs.iter().take(nloc) {
                    let z = u[k * n1 + d] * rot * scale;
                    re_c.push(z.re);
                    im_c.push(z.im);
                }
            }
            cells.push_complex(*name, "a.u.", re_c, im_c);
        }
        if asm.is_piezo {
            let (mut re_p, mut im_p) =
                (Vec::with_capacity(mesh.n_cells() * nloc), Vec::with_capacity(mesh.n_cells() * nloc));
            let mut dofs = Vec::new();
            for cell in 0..mesh.n_cells() {
                mesh.cell_dofs(cell, order, &mut dofs);
                for &d in dofs.iter().take(nloc) {
                    let z = u[3 * n1 + d] * rot * scale;
                    re_p.push(z.re);
                    im_p.push(z.im);
                }
            }
            cells.push_complex("phi", "a.u.", re_p, im_p);
        }
        if has_loss && fz.im.abs() > 0.0 {
            let q = fz.re / (2.0 * fz.im);
            let label = if is_amplifying {
                format!(
                    "mode {}: {:.6e} {:+.3e}i Hz (Q = {:.3e}) [AMPLIFYING backward-wave mode]",
                    j + 1,
                    fz.re,
                    fz.im,
                    q
                )
            } else {
                format!("mode {}: {:.6e} {:+.3e}i Hz (Q = {:.3e})", j + 1, fz.re, fz.im, q)
            };
            solutions.push(Solution {
                label,
                fields,
                cell_fields: cell_fields_of(&cells),
                value: Some(freq),
                eigenvalue: Some([fz.re, fz.im]),
            });
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "f",
                "Hz",
                format!("f{} (Hz)", j + 1),
                Scalar::Text(format!("{:.8e} {:+.4e}i", fz.re, fz.im)),
            );
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "Q",
                "",
                format!("Q{}", j + 1),
                Scalar::Num(q),
            );
        } else {
            solutions.push(Solution {
                label: format!("mode {}: {:.6} Hz", j + 1, freq),
                fields,
                cell_fields: cell_fields_of(&cells),
                value: Some(freq),
                eigenvalue: Some([fz.re, fz.im]),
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
        }
        if asm.prestress_vm.is_some() {
            if let Some(&w2) = modes.omega_sq.get(j) {
                nyx_physics::push_mode_scalar(
                    &mut scalars,
                    &mut mode_scalars,
                    j,
                    "omega_sq",
                    "(rad/s)^2",
                    format!("omega_sq{} ((rad/s)^2)", j + 1),
                    Scalar::Num(w2),
                );
            }
        }
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "layer fraction",
            "",
            format!("layer fraction {}", j + 1),
            Scalar::Num(layer_fraction),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "f re",
            "Hz",
            format!("f re {} (Hz)", j + 1),
            Scalar::Num(fz.re),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "f im",
            "Hz",
            format!("f im {} (Hz)", j + 1),
            Scalar::Num(fz.im),
        );
        if has_interior && any_pml {
            let two_pi = 2.0 * std::f64::consts::PI;
            let p_pml = (two_pi * fz.re) * (two_pi * fz.im) * phys_mass_norm;
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "P_pml",
                "W",
                format!("P_pml {} (W)", j + 1),
                Scalar::Num(p_pml),
            );
            if let Some(ratio) = crate::pml::compute_pml_dissipation_ratio(
                fz,
                asm.k_pml_undamped.as_ref(),
                asm.m_pml_full.as_ref(),
                asm.m_all_full.as_ref(),
                u_mech,
                u,
            ) {
                nyx_physics::push_mode_scalar(
                    &mut scalars,
                    &mut mode_scalars,
                    j,
                    "pml dissipation ratio",
                    "",
                    format!("pml dissipation ratio {}", j + 1),
                    Scalar::Num(ratio),
                );
            }
        }
        let total: f64 = energy[j].iter().map(|e| e[0] + e[1] + e[2]).sum();
        let share = |x: f64| if total > 0.0 { x / total } else { 0.0 };
        for (k, name) in share_names.iter().enumerate() {
            let part: f64 = energy[j].iter().map(|e| e[k]).sum();
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                &format!("{name} share"),
                "",
                format!("{name} share {}", j + 1),
                Scalar::Num(share(part)),
            );
        }
        for (d, label) in domains.iter().enumerate() {
            let e = energy[j][d];
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "share in domain",
                "",
                format!("share in domain {label} {}", j + 1),
                Scalar::Num(share(e[0] + e[1] + e[2])),
            );
        }
        if let Some(ref pe) = solved.piezo_energies {
            let (ue, ud) = pe[j];
            let etot = ue + ud;
            if etot > 0.0 {
                nyx_physics::push_mode_scalar(
                    &mut scalars,
                    &mut mode_scalars,
                    j,
                    "mechanical energy share",
                    "",
                    format!("mechanical energy share {}", j + 1),
                    Scalar::Num(ue / etot),
                );
                nyx_physics::push_mode_scalar(
                    &mut scalars,
                    &mut mode_scalars,
                    j,
                    "electrical energy share",
                    "",
                    format!("electrical energy share {}", j + 1),
                    Scalar::Num(ud / etot),
                );
            }
        }
        if let Some(ref wm) = wg_metrics {
            push_waveguide_var_and_parity(
                &mut scalars,
                &mut mode_scalars,
                j,
                wm.x_var[j],
                wm.parities[j],
                wm.surface_loc[j],
                wm.surface_depth[j],
            );
        }
        if let Some(ref am) = ax_metrics {
            push_axisym_class_metrics(&mut scalars, &mut mode_scalars, j, &am[j]);
        }
        if let Some((ref k_el, ref k_sigma)) = asm.prestress_mats {
            let e_el = crate::solid::quad_energy_ccsr_complex(k_el, u_mech);
            let e_geom = crate::solid::quad_energy_ccsr_complex(k_sigma, u_mech);
            crate::solid::push_prestress_energy_scalars(&mut scalars, &mut mode_scalars, j, e_el, e_geom);
        }
    }
    if solutions.is_empty()
        && !(asm.max_freq_hz.is_some() && solved.window_count.as_ref().is_some_and(|w| w.count == 0))
    {
        return Err("no eigenfrequencies converged near the shift".into());
    }
    let mut log = finish_cross_section_log(asm, solved, unstable_count, any_pml, has_interior, &mut scalars);
    let mut diag = crate::diag::SmsDiag::new(solved.solver_kind);
    push_window_count_scalars_and_diag(&solutions, asm, solved, &mut scalars, &mut log, &mut diag);
    finish_cross_prestress_diag(asm, solved, &mut scalars, &mut log, &mut diag);
    diag.record_mode_residuals(
        solved.solver_kind,
        solved.residuals.clone(),
        solved.modes.converged,
        Some(solved.restarts),
    );
    let (diagnostics, error_budget) = diag.finish();
    Ok(SolveResult {
        order: order as u8,
        dim: 2,
        solutions,
        scalars,
        mode_scalars,
        log,
        dofs: asm.n,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        ..Default::default()
    })
}

fn cross_section_fields_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    asm: &CrossAssembly,
    solved: &CrossSolve,
) -> Result<SolveResult, String> {
    let (n1, order, has_loss) = (asm.n1, asm.order, asm.has_loss);
    let modes = &solved.modes;
    let mut solutions = Vec::new();
    let mut scalars = Vec::new();
    let mut mode_scalars = Vec::new();
    let mut unstable_count = 0usize;

    let any_pml = asm.pml_cells.iter().any(|&p| p);
    let has_interior = asm.pml_cells.iter().zip(&asm.rho).any(|(&p, &r)| !p && r > 0.0);
    let (m_all, m_pml) = if any_pml {
        let rho_pml: Vec<f64> = asm.rho.iter().zip(&asm.pml_cells).map(|(r, &p)| if p { *r } else { 0.0 }).collect();
        match asm.kind {
            CrossSection::Axisymmetric(_) => (
                Some(crate::axisym::assemble_mass_axisym_mixed(mixed, dof_map, &asm.rho)),
                Some(crate::axisym::assemble_mass_axisym_mixed(mixed, dof_map, &rho_pml)),
            ),
            CrossSection::Waveguide(_) => {
                let m1_all = assemble_mass_mixed(mixed, dof_map, &asm.rho);
                let m1_pml = assemble_mass_mixed(mixed, dof_map, &rho_pml);
                (
                    Some(to_complex(&Csr::block_diag(&[&m1_all, &m1_all, &m1_all]))),
                    Some(to_complex(&Csr::block_diag(&[&m1_pml, &m1_pml, &m1_pml]))),
                )
            }
        }
    } else {
        (None, None)
    };

    let mut domains: Vec<i32> = (0..mixed.n_cells())
        .filter(|&ci| !asm.pml_cells[ci] && asm.rho[ci] != 0.0)
        .map(|ci| mixed.cell_labels[ci])
        .collect();
    domains.sort_unstable();
    domains.dedup();
    let class: Vec<usize> = (0..mixed.n_cells())
        .map(|ci| {
            if asm.pml_cells[ci] {
                usize::MAX
            } else {
                domains.binary_search(&mixed.cell_labels[ci]).unwrap_or(usize::MAX)
            }
        })
        .collect();
    let energy = match asm.kind {
        CrossSection::Axisymmetric(_) => {
            crate::axisym::mode_energy_axisym_mixed(mixed, dof_map, &asm.rho, &class, domains.len(), &modes.vectors)
        }
        CrossSection::Waveguide(_) => crate::waveguide::mode_energy_waveguide_mixed(
            mixed,
            dof_map,
            &asm.rho,
            &class,
            domains.len(),
            &modes.vectors,
        ),
    };
    let share_names = match asm.kind {
        CrossSection::Axisymmetric(_) => ["radial", "axial", "azimuthal"],
        CrossSection::Waveguide(_) => ["lateral", "vertical", "longitudinal"],
    };
    let vol_factor = match asm.kind {
        CrossSection::Axisymmetric(_) => 2.0 * std::f64::consts::PI,
        CrossSection::Waveguide(_) => 1.0,
    };
    let (wg_metrics, ax_metrics) = match asm.kind {
        CrossSection::Waveguide(q_wv) => {
            (Some(waveguide_x_var_and_parity_mixed(mixed, dof_map, asm, q_wv, &modes.vectors)?), None)
        }
        CrossSection::Axisymmetric(m_az) => {
            (None, Some(axisym_mode_classification_mixed(mixed, dof_map, asm, m_az, &modes.vectors)?))
        }
    };

    let stride = mixed.max_lagrange_nloc(dof_map.space);

    for (j, &fz_raw) in modes.freqs.iter().enumerate() {
        let fz = if !has_loss { c(fz_raw.re, 0.0) } else { fz_raw };
        let freq = fz.re;
        let is_amplifying = fz.im < -AMPLIFYING_IM_TOL * fz.re.abs().max(1e-30);
        if is_amplifying {
            unstable_count += 1;
        }

        let u = &modes.vectors[j];
        let u_mech = &u[..3 * n1];
        let big = u_mech.iter().cloned().fold(c(0.0, 0.0), |m, z| if z.norm() > m.norm() { z } else { m });
        let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
        let scale = 1.0 / big.norm().max(1e-300);

        let n_comp = if asm.is_piezo { 4 } else { 3 };
        let mut re_blocks = Vec::with_capacity(n_comp * n1);
        let mut im_blocks = Vec::with_capacity(n_comp * n1);
        for k in 0..n_comp {
            for a in 0..n1 {
                let z = u[k * n1 + a] * rot * scale;
                re_blocks.push(z.re);
                im_blocks.push(z.im);
            }
        }
        let mag: Vec<f64> = (0..n1)
            .map(|a| {
                (0..3)
                    .map(|k| {
                        let r0 = re_blocks[k * n1 + a];
                        let i0 = im_blocks[k * n1 + a];
                        r0 * r0 + i0 * i0
                    })
                    .sum::<f64>()
                    .sqrt()
            })
            .collect();
        let uy_abs: Vec<f64> = (0..n1).map(|a| re_blocks[2 * n1 + a].hypot(im_blocks[2 * n1 + a])).collect();

        let names = ["ux", "uz", "uy"];
        let mut fields = vec![
            Field::scalar("|u|", "a.u.", mag),
            Field::scalar("Re ux", "a.u.", re_blocks[0..n1].to_vec()),
            Field::scalar("Re uz", "a.u.", re_blocks[n1..2 * n1].to_vec()),
            Field::scalar("Re uy", "a.u.", re_blocks[2 * n1..3 * n1].to_vec()),
            Field::scalar("|uy|", "a.u.", uy_abs),
        ];
        if asm.is_piezo {
            let phi_abs: Vec<f64> = (0..n1).map(|a| re_blocks[3 * n1 + a].hypot(im_blocks[3 * n1 + a])).collect();
            fields.push(Field::scalar("|phi|", "a.u.", phi_abs));
            fields.push(Field::scalar("Re phi", "a.u.", re_blocks[3 * n1..4 * n1].to_vec()));
        }

        let mut cells = femcore::fields::CellFields::new_mixed(mixed, order);
        for (k, name) in names.iter().enumerate() {
            let re_c = crate::solid::cell_values_mixed(dof_map, stride, &re_blocks[k * n1..(k + 1) * n1]);
            let im_c = crate::solid::cell_values_mixed(dof_map, stride, &im_blocks[k * n1..(k + 1) * n1]);
            cells.push_complex(*name, "a.u.", re_c, im_c);
        }
        if asm.is_piezo {
            let re_pc = crate::solid::cell_values_mixed(dof_map, stride, &re_blocks[3 * n1..4 * n1]);
            let im_pc = crate::solid::cell_values_mixed(dof_map, stride, &im_blocks[3 * n1..4 * n1]);
            cells.push_complex("phi", "a.u.", re_pc, im_pc);
        }
        let cell_fields = cell_fields_of(&cells);

        let (layer_fraction, phys_mass_norm) = match (&m_all, &m_pml) {
            (Some(ma), Some(mp)) => {
                let (tot, in_layer) = (mass_norm(ma, u_mech), mass_norm(mp, u_mech));
                let lf = if tot > 0.0 { (in_layer / tot).clamp(0.0, 1.0) } else { 0.0 };
                (lf, (tot - in_layer).max(0.0) * scale * scale * vol_factor)
            }
            _ => (0.0, 0.0),
        };

        if has_loss && fz.im.abs() > 0.0 {
            let q = fz.re / (2.0 * fz.im);
            let label = if is_amplifying {
                format!(
                    "mode {}: {:.6e} {:+.3e}i Hz (Q = {:.3e}) [AMPLIFYING backward-wave mode]",
                    j + 1,
                    fz.re,
                    fz.im,
                    q
                )
            } else {
                format!("mode {}: {:.6e} {:+.3e}i Hz (Q = {:.3e})", j + 1, fz.re, fz.im, q)
            };
            solutions.push(Solution {
                label,
                fields,
                cell_fields,
                value: Some(freq),
                eigenvalue: Some([fz.re, fz.im]),
            });
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "f",
                "Hz",
                format!("f{} (Hz)", j + 1),
                Scalar::Text(format!("{:.8e} {:+.4e}i", fz.re, fz.im)),
            );
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "Q",
                "",
                format!("Q{}", j + 1),
                Scalar::Num(q),
            );
        } else {
            solutions.push(Solution {
                label: format!("mode {}: {:.6} Hz", j + 1, freq),
                fields,
                cell_fields,
                value: Some(freq),
                eigenvalue: Some([fz.re, fz.im]),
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
        }
        if asm.prestress_vm.is_some() {
            if let Some(&w2) = modes.omega_sq.get(j) {
                nyx_physics::push_mode_scalar(
                    &mut scalars,
                    &mut mode_scalars,
                    j,
                    "omega_sq",
                    "(rad/s)^2",
                    format!("omega_sq{} ((rad/s)^2)", j + 1),
                    Scalar::Num(w2),
                );
            }
        }
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "layer fraction",
            "",
            format!("layer fraction {}", j + 1),
            Scalar::Num(layer_fraction),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "f re",
            "Hz",
            format!("f re {} (Hz)", j + 1),
            Scalar::Num(fz.re),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "f im",
            "Hz",
            format!("f im {} (Hz)", j + 1),
            Scalar::Num(fz.im),
        );
        if has_interior && any_pml {
            let two_pi = 2.0 * std::f64::consts::PI;
            let p_pml = (two_pi * fz.re) * (two_pi * fz.im) * phys_mass_norm;
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "P_pml",
                "W",
                format!("P_pml {} (W)", j + 1),
                Scalar::Num(p_pml),
            );
            if let Some(ratio) = crate::pml::compute_pml_dissipation_ratio(
                fz,
                asm.k_pml_undamped.as_ref(),
                asm.m_pml_full.as_ref(),
                asm.m_all_full.as_ref(),
                u_mech,
                u,
            ) {
                nyx_physics::push_mode_scalar(
                    &mut scalars,
                    &mut mode_scalars,
                    j,
                    "pml dissipation ratio",
                    "",
                    format!("pml dissipation ratio {}", j + 1),
                    Scalar::Num(ratio),
                );
            }
        }
        let total: f64 = energy[j].iter().map(|e| e[0] + e[1] + e[2]).sum();
        let share = |x: f64| if total > 0.0 { x / total } else { 0.0 };
        for (k, name) in share_names.iter().enumerate() {
            let part: f64 = energy[j].iter().map(|e| e[k]).sum();
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                &format!("{name} share"),
                "",
                format!("{name} share {}", j + 1),
                Scalar::Num(share(part)),
            );
        }
        for (d, label) in domains.iter().enumerate() {
            let e = energy[j][d];
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "share in domain",
                "",
                format!("share in domain {label} {}", j + 1),
                Scalar::Num(share(e[0] + e[1] + e[2])),
            );
        }
        if let Some(ref pe) = solved.piezo_energies {
            let (ue, ud) = pe[j];
            let etot = ue + ud;
            if etot > 0.0 {
                nyx_physics::push_mode_scalar(
                    &mut scalars,
                    &mut mode_scalars,
                    j,
                    "mechanical energy share",
                    "",
                    format!("mechanical energy share {}", j + 1),
                    Scalar::Num(ue / etot),
                );
                nyx_physics::push_mode_scalar(
                    &mut scalars,
                    &mut mode_scalars,
                    j,
                    "electrical energy share",
                    "",
                    format!("electrical energy share {}", j + 1),
                    Scalar::Num(ud / etot),
                );
            }
        }
        if let Some(ref wm) = wg_metrics {
            push_waveguide_var_and_parity(
                &mut scalars,
                &mut mode_scalars,
                j,
                wm.x_var[j],
                wm.parities[j],
                wm.surface_loc[j],
                wm.surface_depth[j],
            );
        }
        if let Some(ref am) = ax_metrics {
            push_axisym_class_metrics(&mut scalars, &mut mode_scalars, j, &am[j]);
        }
        if let Some((ref k_el, ref k_sigma)) = asm.prestress_mats {
            let e_el = crate::solid::quad_energy_ccsr_complex(k_el, u_mech);
            let e_geom = crate::solid::quad_energy_ccsr_complex(k_sigma, u_mech);
            crate::solid::push_prestress_energy_scalars(&mut scalars, &mut mode_scalars, j, e_el, e_geom);
        }
    }
    if solutions.is_empty()
        && !(asm.max_freq_hz.is_some() && solved.window_count.as_ref().is_some_and(|w| w.count == 0))
    {
        return Err("no eigenfrequencies converged near the shift".into());
    }
    let mut log = finish_cross_section_log(asm, solved, unstable_count, any_pml, has_interior, &mut scalars);
    let mut diag = crate::diag::SmsDiag::new(solved.solver_kind);
    push_window_count_scalars_and_diag(&solutions, asm, solved, &mut scalars, &mut log, &mut diag);
    finish_cross_prestress_diag(asm, solved, &mut scalars, &mut log, &mut diag);
    diag.record_mode_residuals(
        solved.solver_kind,
        solved.residuals.clone(),
        solved.modes.converged,
        Some(solved.restarts),
    );
    let (diagnostics, error_budget) = diag.finish();
    Ok(SolveResult {
        order: order as u8,
        dim: 2,
        solutions,
        scalars,
        mode_scalars,
        log,
        dofs: asm.n,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        ..Default::default()
    })
}

fn push_window_count_scalars_and_diag(
    solutions: &[Solution],
    asm: &CrossAssembly,
    solved: &CrossSolve,
    scalars: &mut Vec<(String, Scalar)>,
    log: &mut Vec<String>,
    diag: &mut crate::diag::SmsDiag,
) {
    let Some(ref wc) = solved.window_count else {
        return;
    };
    let confined_in_window = (0..solutions.len())
        .filter(|&j| {
            let f_re = solutions[j].eigenvalue.map_or(0.0, |ev| ev[0]);
            let lf_key = format!("layer fraction {}", j + 1);
            let lf = scalars
                .iter()
                .find_map(|(k, v)| match (k == &lf_key, v) {
                    (true, Scalar::Num(x)) => Some(*x),
                    _ => None,
                })
                .unwrap_or(0.0);
            lf < 0.25 && f_re >= wc.f_lo * 0.95 && f_re <= wc.f_hi * 1.05
        })
        .count();

    match wc.method {
        CrossWindowCountMethod::SylvesterInertia => {
            scalars.push(("window_mode_count".into(), Scalar::Num(wc.count as f64)));
            scalars.push(("window_count_method".into(), Scalar::Text("sylvester_inertia".into())));
            log.push(format!(
                "window mode count in [{:.6e}, {:.6e}] Hz: {} (sylvester_inertia)",
                wc.f_lo, wc.f_hi, wc.count
            ));
        }
        CrossWindowCountMethod::PhysicalSkeletonInertia => {
            scalars.push(("physical_reference_window_count".into(), Scalar::Num(wc.count as f64)));
            if let Some(pc) = wc.padded_count {
                scalars.push(("physical_reference_padded_window_count".into(), Scalar::Num(pc as f64)));
            }
            scalars.push(("window_count_method".into(), Scalar::Text("physical_skeleton_inertia".into())));
            log.push(format!(
                "physical-skeleton reference mode count in [{:.6e}, {:.6e}] Hz: {} (padded [0.95 f_min, 1.05 f_max]: {}, solved confined modes: {})",
                wc.f_lo,
                wc.f_hi,
                wc.count,
                wc.padded_count.unwrap_or(wc.count),
                confined_in_window
            ));
            if confined_in_window < wc.count {
                let msg = format!(
                    "window_modes_truncated: physical skeleton has {} mode(s) in [{:.6e}, {:.6e}] Hz, but only {} confined mode(s) were solved (requested n_modes = {}); increase n_modes or use solver='contour'",
                    wc.count, wc.f_lo, wc.f_hi, confined_in_window, asm.n_modes
                );
                log.push(format!("warning [{msg}]"));
                diag.push_warning("window_modes_truncated", nyx_physics::DiagnosticSeverity::Warning, &msg);
            }
        }
        CrossWindowCountMethod::ContourEstimate => {
            scalars.push(("window_count_method".into(), Scalar::Text("contour_hutchinson".into())));
        }
    }
    if let Some(est) = wc.est_count {
        scalars.push(("window_mode_count_est".into(), Scalar::Num(est)));
        log.push(format!(
            "contour Hutchinson window count estimate in [{:.6e}, {:.6e}] Hz: {:.3}",
            wc.f_lo, wc.f_hi, est
        ));
    }
}

fn finish_cross_section_log(
    asm: &CrossAssembly,
    solved: &CrossSolve,
    unstable_count: usize,
    any_pml: bool,
    has_interior: bool,
    scalars: &mut Vec<(String, Scalar)>,
) -> Vec<String> {
    let m_az = solved.modes.m_az;
    let what = match asm.kind {
        CrossSection::Axisymmetric(_) => {
            scalars.push(("azimuthal_order".into(), Scalar::Num(m_az)));
            format!("axisymmetric, azimuthal order m = {m_az}")
        }
        CrossSection::Waveguide(q) => {
            scalars.push(("wavevector".into(), Scalar::Num(q)));
            format!("waveguide modes, longitudinal wavevector q = {q} rad/m")
        }
    };
    let mut log = asm.diagnostics.clone();
    log.push(format!(
        "{what}; {}complex {} eigenproblem, Krylov dimension {}{}",
        if asm.is_piezo { "coupled piezoelectric " } else { "" },
        if asm.has_loss { "symmetric" } else { "Hermitian" },
        solved.dim,
        if solved.modes.converged { "" } else { " (not every pair converged; those are omitted)" }
    ));
    if asm.axis_dofs > 0 {
        let rule_str = match m_az.round().abs() as u64 {
            0 => "u_r and u_theta held at zero",
            1 => "u_z held at zero and u_r = i m u_theta",
            _ => "u_r, u_z and u_theta held at zero",
        };
        log.push(format!("axis r = 0: {} dofs, {rule_str} (regularity for m = {m_az})", asm.axis_dofs));
    }
    if asm.fixed.is_empty() {
        log.push("no fixed boundary: the lowest modes may be rigid-body-like".into());
    }
    if matches!(asm.kind, CrossSection::Waveguide(_)) && solved.modes.freqs.iter().any(|f| f.re < 1.0) {
        log.push(
            "modes: rigid-body mode(s) with f < 1 Hz detected; set min_freq_hz > 0 or add fixed/symmetry constraints"
                .into(),
        );
    }
    if asm.has_intrinsic_loss {
        log.push(
            "intrinsic material loss_factor/cryo_qm_floor or viscosity active (set damping='off' to treat materials as lossless)"
                .into(),
        );
    }
    scalars.push(
        FieldFrame { lateral: 0, normal: 2, propagation: 1, left_handed: true, outside: asm.pml_domains.clone() }
            .scalar(),
    );
    if let Some(vm_max) = asm.prestress_vm {
        scalars.push(("max prestress von Mises (Pa)".into(), Scalar::Num(vm_max)));
        let max_re = solved.modes.freqs.iter().map(|f| f.re.abs()).fold(0.0_f64, f64::max).max(1.0);
        let buckled = solved.modes.freqs.iter().filter(|f| f.re <= 1e-6 * max_re).count();
        if buckled > 0 {
            scalars.push(("buckled_modes".into(), Scalar::Num(buckled as f64)));
            log.push(format!("prestressed buckling detected: {buckled} mode(s) with non-positive frequency"));
        }
    }
    if unstable_count > 0 || (has_interior && any_pml) {
        scalars.push(("unstable_modes".into(), Scalar::Num(unstable_count as f64)));
    }
    if unstable_count > 0 {
        log.push(format!(
            "WARNING: {unstable_count} amplifying backward-wave mode(s) detected (Im f < -1e-9 Re f); enable stabilization = \"auto\", \"mpml\", or \"adiabatic\""
        ));
    }
    log
}

fn non_pml_inactive_labels(cell_labels: &[i32], pml_domains: &[i32], base_inactive: &[i32]) -> Vec<i32> {
    let mut out: Vec<i32> = cell_labels.iter().copied().filter(|d| !pml_domains.contains(d)).collect();
    out.extend_from_slice(base_inactive);
    out.sort_unstable();
    out.dedup();
    out
}

fn pml_undamped_piezo_mats(
    mats: &[crate::piezo_mat::PiezoCellMat],
    pml_cells: &[bool],
) -> Vec<crate::piezo_mat::PiezoCellMat> {
    mats.iter()
        .zip(pml_cells)
        .map(|(m, &in_pml)| {
            let mut out = *m;
            out.eta_s_eff = 0.0;
            out.eta = [[0.0; 6]; 6];
            out.eps_im = [[0.0; 3]; 3];
            if !in_pml {
                out.mech_active = false;
                out.elec_active = false;
                out.rho = 0.0;
            }
            out
        })
        .collect()
}

struct CrossPiezoSolveInput<'a> {
    kind: CrossSection,
    spec: &'a Problem,
    n1: usize,
    n_cells: usize,
    cell_labels: &'a [i32],
    mats: &'a [crate::piezo_mat::PiezoCellMat],
    mech_untouched: Vec<usize>,
    elec_untouched: Vec<usize>,
    pml_clamped: Vec<usize>,
    axis_mech_pairs: Vec<(usize, usize)>,
    axis_phi_fixed: Vec<usize>,
    axis_dofs: usize,
    rel_u: Vec<(usize, usize, C)>,
    rel_p_local: Vec<(usize, usize, C)>,
    lrb_labels: &'a [i32],
    pml_cells: Vec<bool>,
    diagnostics: Vec<String>,
    has_pml: bool,
    k_full: CCsr,
    m_uu: CCsr,
    c_uu_full: Option<CCsr>,
    k_pml_undamped: Option<CCsr>,
    m_pml_full: Option<CCsr>,
    n_modes: usize,
    f_search: f64,
    prestress_vm: Option<f64>,
    prestress_mats: Option<(CCsr, CCsr)>,
    get_cell_dofs: &'a dyn Fn(usize, &mut Vec<usize>),
    get_bd: &'a dyn Fn(&[i32]) -> Vec<usize>,
}

fn solve_cross_section_piezo_common(inp: CrossPiezoSolveInput<'_>) -> Result<(CrossAssembly, CrossSolve), String> {
    let n1 = inp.n1;
    let n_mech = 3 * n1;
    let n_tot = 4 * n1;
    let spec = inp.spec;
    if matches!(inp.kind, CrossSection::Axisymmetric(m) if m.abs() > 0.0)
        && spec.bcs.iter().any(|b| {
            matches!(b.kind, BcKind::FloatingPotential { .. } | BcKind::Conductor { role: ConductorRole::Floating, .. })
        })
    {
        return Err("floating equipotential electrodes are only defined for axisymmetric azimuthal order m = 0".into());
    }

    let mut fixed_u_set: BTreeSet<usize> = inp.mech_untouched.into_iter().collect();
    for bc in &spec.bcs {
        if let BcKind::Fixed { fixed, .. } = &bc.kind {
            let bd = (inp.get_bd)(&bc.labels);
            for k in 0..3 {
                if fixed[PLANE_AXES[k]] {
                    for &dof in &bd {
                        fixed_u_set.insert(dof + k * n1);
                    }
                }
            }
        }
    }
    for (k, dof) in inp.axis_mech_pairs {
        fixed_u_set.insert(dof + k * n1);
    }
    for &dof in &inp.pml_clamped {
        for k in 0..3 {
            fixed_u_set.insert(dof + k * n1);
        }
    }
    let fixed_u: Vec<usize> = fixed_u_set.into_iter().collect();

    // Electrical constraints on local phi DOFs `0..n1`
    let mut elec_active_dofs = vec![false; n1];
    let mut cell_buf = Vec::new();
    for ci in 0..inp.n_cells {
        if inp.mats[ci].elec_active {
            (inp.get_cell_dofs)(ci, &mut cell_buf);
            for &d in &cell_buf {
                elec_active_dofs[d] = true;
            }
        }
    }
    let cond_interface_dofs = |labels: &[i32]| -> Vec<usize> {
        let mut in_cond = vec![false; n1];
        let mut buf = Vec::new();
        for ci in 0..inp.n_cells {
            if labels.contains(&inp.cell_labels[ci]) {
                (inp.get_cell_dofs)(ci, &mut buf);
                for &d in &buf {
                    in_cond[d] = true;
                }
            }
        }
        (0..n1).filter(|&d| in_cond[d] && elec_active_dofs[d]).collect()
    };

    let elec_untouched_set: BTreeSet<usize> = inp.elec_untouched.iter().copied().collect();
    let mut fixed_p_set: BTreeSet<usize> = inp.elec_untouched.into_iter().collect();
    for &dof in &inp.pml_clamped {
        fixed_p_set.insert(dof);
    }
    for &dof in &inp.axis_phi_fixed {
        fixed_p_set.insert(dof);
    }

    let mut floating_groups: Vec<(String, Vec<usize>)> = Vec::new();
    for bc in &spec.bcs {
        match &bc.kind {
            BcKind::Terminal { .. } | BcKind::Conductor { role: ConductorRole::Terminal, .. } => {
                return Err("terminal boundaries are only valid in the driven study".into());
            }
            BcKind::Ground | BcKind::Potential(_) => {
                fixed_p_set.extend((inp.get_bd)(&bc.labels));
            }
            BcKind::FloatingPotential { .. } => {
                let label = format!("floating_potential {:?}", bc.labels);
                let bd = (inp.get_bd)(&bc.labels);
                if bd.is_empty() {
                    return Err(format!("floating potential '{label}' has no boundary degrees of freedom"));
                }
                floating_groups.push((label, bd));
            }
            BcKind::Conductor { role, name, .. } => {
                let iface = cond_interface_dofs(&bc.labels);
                match role {
                    ConductorRole::Ground | ConductorRole::Fixed => {
                        fixed_p_set.extend(iface);
                    }
                    ConductorRole::Floating => {
                        let label = if name.is_empty() { format!("conductor {:?}", bc.labels) } else { name.clone() };
                        if iface.is_empty() {
                            return Err(format!("floating conductor '{label}' has no active dielectric interface"));
                        }
                        floating_groups.push((label, iface));
                    }
                    ConductorRole::Terminal => unreachable!(),
                }
            }
            BcKind::Fixed { .. }
            | BcKind::Symmetry { .. }
            | BcKind::Roller
            | BcKind::Pinned
            | BcKind::Load(_)
            | BcKind::LoadExpr(_)
            | BcKind::LowReflecting
            | BcKind::SurfaceCharge(_) => {}
        }
    }

    let mut rel_all: Vec<(usize, usize, C)> = inp.rel_u.clone();
    let mut adj_p: Vec<(usize, usize)> = Vec::new();
    for &(dst, src, w) in &inp.rel_p_local {
        rel_all.push((n_mech + dst, n_mech + src, w));
        adj_p.push((dst, src));
    }
    for (name, group) in &floating_groups {
        let root = group[0];
        if group.iter().any(|d| fixed_p_set.contains(d)) {
            return Err(format!("floating electrode '{name}' is shorted to a fixed or grounded potential"));
        }
        for &d in &group[1..] {
            rel_all.push((n_mech + d, n_mech + root, c(1.0, 0.0)));
            adj_p.push((d, root));
        }
    }

    let has_nonzero_bloch = spec.periodic.iter().any(|p| femcore::periodic::phase_factor(p.phase) != c(1.0, 0.0));
    let skip_gauge = match inp.kind {
        CrossSection::Waveguide(q) => q.abs() > 1e-30 || has_nonzero_bloch,
        CrossSection::Axisymmetric(m) => m.abs() > 0.0,
    };
    if !skip_gauge {
        let mut graph: Vec<Vec<usize>> = vec![Vec::new(); n1];
        for ci in 0..inp.n_cells {
            if !inp.mats[ci].elec_active {
                continue;
            }
            (inp.get_cell_dofs)(ci, &mut cell_buf);
            if let Some(&first) = cell_buf.first() {
                for &other in &cell_buf[1..] {
                    graph[first].push(other);
                    graph[other].push(first);
                }
            }
        }
        for &(a, b) in &adj_p {
            graph[a].push(b);
            graph[b].push(a);
        }
        let mut visited = vec![false; n1];
        let mut queue = VecDeque::new();
        for &seed in &fixed_p_set {
            if !visited[seed] {
                visited[seed] = true;
                queue.push_back(seed);
            }
        }
        let run_bfs = |visited: &mut [bool], queue: &mut VecDeque<usize>| {
            while let Some(u) = queue.pop_front() {
                for &v in &graph[u] {
                    if !visited[v] {
                        visited[v] = true;
                        queue.push_back(v);
                    }
                }
            }
        };
        run_bfs(&mut visited, &mut queue);
        for d in 0..n1 {
            if elec_active_dofs[d] && !elec_untouched_set.contains(&d) && !visited[d] {
                fixed_p_set.insert(d);
                visited[d] = true;
                queue.push_back(d);
                run_bfs(&mut visited, &mut queue);
            }
        }
    }

    let mut fixed_all_vec: Vec<usize> = fixed_u.clone();
    fixed_all_vec.extend(fixed_p_set.iter().map(|&d| n_mech + d));
    fixed_all_vec.sort_unstable();
    fixed_all_vec.dedup();

    let mut c6_out: Vec<M6> = Vec::with_capacity(inp.mats.len());
    let mut rho_out: Vec<f64> = Vec::with_capacity(inp.mats.len());
    for m in inp.mats {
        c6_out.push(m.c6);
        rho_out.push(m.rho);
    }
    let has_dielectric_loss = inp.mats.iter().any(|m| m.eps_im.iter().flatten().any(|&v| v != 0.0));
    let has_structural_loss = inp.mats.iter().any(|m| m.mech_active && m.eta_s_eff > 0.0);
    let has_damping = inp.c_uu_full.is_some();
    let has_loss =
        inp.has_pml || !inp.lrb_labels.is_empty() || has_dielectric_loss || has_damping || has_structural_loss;
    let is_hermitian = !inp.has_pml && !has_dielectric_loss && !has_damping && !has_structural_loss;

    let (free_out, red_out, n_u_red, n_tot_red, k_red, m_uu_red, c_uu_red) = if rel_all.is_empty() {
        let free_all = free_dofs(n_tot, &fixed_all_vec);
        let free_u: Vec<usize> = free_all.iter().copied().filter(|&d| d < n_mech).collect();
        let n_u_r = free_u.len();
        let n_tot_r = free_all.len();
        let k_r = inp.k_full.submatrix(&free_all, &free_all);
        let m_r = inp.m_uu.submatrix(&free_u, &free_u);
        let c_r = inp.c_uu_full.as_ref().map(|cm| cm.submatrix(&free_u, &free_u));
        (free_all, None, n_u_r, n_tot_r, k_r, m_r, c_r)
    } else {
        let red_u = femcore::periodic::Reduction::try_build(n_mech, &inp.rel_u, &fixed_u).map_err(|e| e.to_string())?;
        let red_all =
            femcore::periodic::Reduction::try_build(n_tot, &rel_all, &fixed_all_vec).map_err(|e| e.to_string())?;
        let n_u_r = red_u.n_reduced();
        let n_tot_r = red_all.n_reduced();
        if red_all.roots[..n_u_r] != red_u.roots[..] {
            return Err("internal error: periodic/floating reduction broke (u, phi) partition".into());
        }
        let pm_u = red_u.prolong();
        let pm_all = red_all.prolong();
        let k_r = femcore::periodic::congruence(&pm_all, &inp.k_full);
        let m_r = femcore::periodic::congruence(&pm_u, &inp.m_uu);
        let c_r = inp.c_uu_full.as_ref().map(|cm| femcore::periodic::congruence(&pm_u, cm));
        (Vec::new(), Some(red_all), n_u_r, n_tot_r, k_r, m_r, c_r)
    };

    let k_pp_red = crate::piezo_asm::sub_csr(&k_red, n_u_red, n_tot_red, n_u_red, n_tot_red);
    let k_pu_red = crate::piezo_asm::sub_csr(&k_red, n_u_red, n_tot_red, 0, n_u_red);

    let solved = crate::piezo::solve_piezo_complex_schur(&crate::piezo::PiezoComplexEigenInput {
        n_u: n_u_red,
        n_tot: n_tot_red,
        n_modes: inp.n_modes,
        f_search: inp.f_search,
        is_hermitian,
        has_pml: inp.has_pml,
        has_dielectric_loss,
        n_pairs: spec.periodic.len(),
        k_red: &k_red,
        m_uu_red: &m_uu_red,
        c_uu_red: c_uu_red.as_ref(),
        k_pp_red: &k_pp_red,
        k_pu_red: &k_pu_red,
    })?;

    let full_vectors: Vec<Vec<C>> = solved
        .reduced_vecs
        .iter()
        .map(|xr| {
            if let Some(red) = &red_out {
                red.expand(xr)
            } else {
                let mut full = vec![c(0.0, 0.0); n_tot];
                for (a, &dof) in free_out.iter().enumerate() {
                    full[dof] = xr[a];
                }
                full
            }
        })
        .collect();

    let mut pml_domains: Vec<i32> =
        (0..inp.n_cells).filter(|&ci| inp.pml_cells[ci]).map(|ci| inp.cell_labels[ci]).collect();
    pml_domains.sort_unstable();
    pml_domains.dedup();
    let has_interior = inp.pml_cells.iter().zip(inp.mats).any(|(&p, m)| !p && m.rho > 0.0);
    let m_all_full = if inp.has_pml && has_interior { Some(inp.m_uu) } else { None };

    let (CrossSection::Axisymmetric(m_az) | CrossSection::Waveguide(m_az)) = inp.kind;
    let asm = CrossAssembly {
        kind: inp.kind,
        order: spec.order,
        n: n_tot,
        n1,
        kf: k_red,
        mf: m_uu_red,
        cf: None,
        cf_complex: None,
        free: free_out,
        fixed: fixed_all_vec,
        c6: c6_out.clone(),
        rho: rho_out.clone(),
        n_modes: inp.n_modes,
        f_search: inp.f_search,
        has_loss,
        axis_dofs: inp.axis_dofs,
        pml_cells: inp.pml_cells,
        red: red_out,
        diagnostics: inp.diagnostics,
        is_piezo: true,
        pml_domains,
        min_freq_hz: spec.min_freq_hz,
        max_freq_hz: spec.max_freq_hz,
        count_modes_in_window: spec.count_modes_in_window,
        phys_skel: None,
        eigen_solver: spec.eigen_solver.clone(),
        has_intrinsic_loss: false,
        pert: None,
        prestress_vm: inp.prestress_vm,
        prestress_warnings: Vec::new(),
        prestress_mats: inp.prestress_mats,
        k_pml_undamped: inp.k_pml_undamped,
        m_pml_full: inp.m_pml_full,
        m_all_full,
    };
    let piezo_omega_sq: Vec<f64> = solved
        .freqs
        .iter()
        .map(|&f| {
            let w = c(2.0 * std::f64::consts::PI, 0.0) * f;
            (w * w).re
        })
        .collect();
    let csolve = CrossSolve {
        modes: CrossModes {
            m_az,
            freqs: solved.freqs,
            omega_sq: piezo_omega_sq,
            vectors: full_vectors,
            c6: c6_out,
            rho: rho_out,
            converged: solved.converged,
        },
        dim: solved.dim,
        solver_kind: solved.solver_kind,
        residuals: solved.residuals,
        restarts: solved.restarts,
        window_count: None,
        neg_inertia_count: None,
        piezo_energies: None,
    };
    Ok((asm, csolve))
}

fn pad_complex_top_left(k: &CCsr, size: usize) -> CCsr {
    let mut pad = femcore::linalg::csr::CCoo::new(size, size);
    for r in 0..k.nrows() {
        let (cols, vals) = k.row(r);
        for (&col, &val) in cols.iter().zip(vals) {
            pad.push(r, col as usize, val);
        }
    }
    pad.to_csr()
}

fn piezo_mech_inactive(spec: &Problem, by_dom: &BTreeMap<i32, crate::piezo_mat::PiezoCellMat>) -> Vec<i32> {
    let mut inactive = spec.inactive.clone();
    inactive.extend(by_dom.iter().filter(|(_, m)| !m.mech_active).map(|(&dom, _)| dom));
    inactive.sort_unstable();
    inactive.dedup();
    inactive
}

fn solve_waveguide_piezo(mesh: &Discretisation, spec: &Problem, q: f64) -> Result<SolveResult, String> {
    if mesh.dim != 2 {
        return Err("a waveguide cross-section model needs a 2D mesh".into());
    }
    let t0 = Instant::now();
    let (Study::Modes { n_modes, f_search, .. } | Study::Eigenfrequency { n_modes, f_search }) = spec.study else {
        return Err("solve_waveguide_piezo needs the modes or generalized eigenfrequency study".into());
    };
    let order = spec.order;
    check_labels(mesh, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_simplex(mesh, spec, &mut spec_owned)?;
    let (by_dom, mats) = crate::piezo_mat::resolve_piezo_mats_simplex(mesh, spec, true)?;
    let mech_inactive = piezo_mech_inactive(spec, &by_dom);
    let resolved = if spec.materials.has_pml() {
        Some(ResolvedPmlDomains::from_simplex(mesh, spec, false, f_search)?)
    } else {
        None
    };

    let n1 = mesh.n_dofs(order);
    let cond_domains = spec.conductor_domains();
    let mech_untouched = untouched_dofs(mesh, order, 3, &mech_inactive);
    let elec_untouched = untouched_dofs(mesh, order, 1, &cond_domains);
    let pml_clamped =
        resolved.as_ref().map_or_else(Vec::new, |r| outer_clamped_dofs_simplex(mesh, order, spec, r, false, 0.0));

    let lrb_labels: Vec<i32> = spec
        .bcs
        .iter()
        .filter(|b| matches!(b.kind, BcKind::LowReflecting))
        .flat_map(|b| b.labels.iter().copied())
        .collect();
    if !lrb_labels.is_empty() && f_search <= 0.0 {
        return Err(
            "low-reflecting boundaries need a search frequency (the problem is quadratic in the frequency)".into()
        );
    }
    if !lrb_labels.is_empty() && !spec.periodic.is_empty() {
        return Err("low-reflecting boundaries cannot be combined with periodic conditions yet".into());
    }

    let mut rel_u = Vec::new();
    let mut rel_p_local = Vec::new();
    for p in &spec.periodic {
        let mt = femcore::periodic::match_vertices(mesh, p)?;
        rel_u.extend(femcore::periodic::nodal_relations(mesh, order, 3, &mt, p.phase)?);
        rel_p_local.extend(femcore::periodic::nodal_relations(mesh, order, 1, &mt, p.phase)?);
    }

    let pml_cells: Vec<bool> =
        (0..mesh.n_cells()).map(|ci| resolved.as_ref().is_some_and(|r| r.contains(mesh.cell_labels[ci]))).collect();
    let (mut k_full, m_uu, c_eta) =
        crate::waveguide::assemble_waveguide_piezo_simplex(mesh, &mats, order, q, resolved.as_ref())?;
    let (mut prestress_vm, mut prestress_mats) = (None, None);
    if spec.prestress {
        let mut prestress_spec = spec.clone();
        prestress_spec.inactive = mech_inactive;
        let k_el_uu = crate::piezo_asm::sub_csr(&k_full, 0, 3 * n1, 0, 3 * n1);
        let (k_sigma, vm_max) =
            crate::solid::assemble_waveguide_prestress_simplex(mesh, &prestress_spec, q, &pml_cells, &pml_clamped)?;
        let ks_pad = pad_complex_top_left(&k_sigma, 4 * n1);
        k_full = CCsr::axpby(c(1.0, 0.0), &k_full, c(1.0, 0.0), &ks_pad);
        prestress_vm = Some(vm_max);
        prestress_mats = Some((k_el_uu, k_sigma));
    }
    let c_lrb = if lrb_labels.is_empty() {
        None
    } else {
        let c6_raw: Vec<M6> = mats.iter().map(|m| m.c6).collect();
        let rho_raw: Vec<f64> = mats.iter().map(|m| m.rho).collect();
        Some(to_complex(&crate::lrb::damping_matrix(mesh, &c6_raw, &rho_raw, &lrb_labels, order, 3)))
    };
    let c_uu_full = match (c_eta, c_lrb) {
        (Some(ce), Some(cl)) => Some(femcore::linalg::csr::Csr::axpby(c(1.0, 0.0), &ce, c(1.0, 0.0), &cl)),
        (Some(ce), None) => Some(ce),
        (None, Some(cl)) => Some(cl),
        (None, None) => None,
    };

    let has_pml = pml_cells.iter().any(|&p| p);
    let has_interior = pml_cells.iter().zip(&mats).any(|(&p, m)| !p && m.rho > 0.0);
    let (k_pml_undamped, m_pml_full) = if has_pml && has_interior {
        let pml_mats = pml_undamped_piezo_mats(&mats, &pml_cells);
        let (kp, mp, _) =
            crate::waveguide::assemble_waveguide_piezo_simplex(mesh, &pml_mats, order, q, resolved.as_ref())?;
        (Some(kp), Some(mp))
    } else {
        (None, None)
    };
    let diagnostics = resolved.map_or_else(Vec::new, |r| r.diagnostics);

    let get_cell_dofs = |ci: usize, out: &mut Vec<usize>| mesh.cell_dofs(ci, order, out);
    let get_bd = |labels: &[i32]| boundary_dofs(mesh, labels, order);
    let (asm, mut solved) = solve_cross_section_piezo_common(CrossPiezoSolveInput {
        kind: CrossSection::Waveguide(q),
        spec,
        n1,
        n_cells: mesh.n_cells(),
        cell_labels: &mesh.cell_labels,
        mats: &mats,
        mech_untouched,
        elec_untouched,
        pml_clamped,
        axis_mech_pairs: Vec::new(),
        axis_phi_fixed: Vec::new(),
        axis_dofs: 0,
        rel_u,
        rel_p_local,
        lrb_labels: &lrb_labels,
        pml_cells,
        diagnostics,
        has_pml,
        k_full,
        m_uu,
        c_uu_full,
        k_pml_undamped,
        m_pml_full,
        n_modes,
        f_search,
        prestress_vm,
        prestress_mats,
        get_cell_dofs: &get_cell_dofs,
        get_bd: &get_bd,
    })?;
    solved.piezo_energies = Some(crate::waveguide::piezo_mode_energies_simplex(
        mesh,
        &mats,
        &asm.pml_cells,
        order,
        q,
        &solved.modes.vectors,
    ));
    let mut result = cross_section_fields(mesh, &asm, &solved)?;
    result.seconds = t0.elapsed().as_secs_f64();
    Ok(result)
}

fn solve_waveguide_piezo_mixed(
    raw_mesh: &Mesh,
    mixed: &MixedDiscretisation,
    spec: &Problem,
    q: f64,
) -> Result<SolveResult, String> {
    if mixed.dim != 2 {
        return Err("a waveguide cross-section model needs a 2D mesh".into());
    }
    let t0 = Instant::now();
    let (Study::Modes { n_modes, f_search, .. } | Study::Eigenfrequency { n_modes, f_search }) = spec.study else {
        return Err("solve_waveguide_piezo_mixed needs the modes or generalized eigenfrequency study".into());
    };
    let order = spec.order;
    crate::solid::mixed_check_boundary_labels(mixed, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_mixed(mixed, spec, &mut spec_owned)?;

    let space = if order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
    let dof_map = MixedLagrangeDofMap::new(mixed, space);
    let n1 = dof_map.n_dofs;
    let (by_dom, mats) = crate::piezo_mat::resolve_piezo_mats_mixed(mixed, spec, true)?;
    let mech_inactive = piezo_mech_inactive(spec, &by_dom);
    let resolved = if spec.materials.has_pml() {
        Some(ResolvedPmlDomains::from_mixed(mixed, spec, false, f_search)?)
    } else {
        None
    };

    let cond_domains = spec.conductor_domains();
    let mech_untouched = crate::solid::mixed_untouched_dofs(mixed, &dof_map, 3, &mech_inactive);
    let elec_untouched = crate::solid::mixed_untouched_dofs(mixed, &dof_map, 1, &cond_domains);
    let pml_clamped =
        resolved.as_ref().map_or_else(Vec::new, |r| outer_clamped_dofs_mixed(mixed, &dof_map, spec, r, false, 0.0));

    let lrb_labels: Vec<i32> = spec
        .bcs
        .iter()
        .filter(|b| matches!(b.kind, BcKind::LowReflecting))
        .flat_map(|b| b.labels.iter().copied())
        .collect();
    if !lrb_labels.is_empty() && f_search <= 0.0 {
        return Err(
            "low-reflecting boundaries need a search frequency (the problem is quadratic in the frequency)".into()
        );
    }
    if !lrb_labels.is_empty() && !spec.periodic.is_empty() {
        return Err("low-reflecting boundaries cannot be combined with periodic conditions yet".into());
    }

    let mut rel_u = Vec::new();
    let mut rel_p_local = Vec::new();
    for p in &spec.periodic {
        rel_u.extend(mixed_nodal_relations(mixed, &dof_map, 3, p)?);
        rel_p_local.extend(mixed_nodal_relations(mixed, &dof_map, 1, p)?);
    }

    let pml_cells: Vec<bool> =
        (0..mixed.n_cells()).map(|ci| resolved.as_ref().is_some_and(|r| r.contains(mixed.cell_labels[ci]))).collect();
    let (mut k_full, m_uu, c_eta) =
        crate::waveguide::assemble_waveguide_piezo_mixed(mixed, &dof_map, &mats, q, resolved.as_ref())?;
    let (mut prestress_vm, mut prestress_mats) = (None, None);
    if spec.prestress {
        let mut prestress_spec = spec.clone();
        prestress_spec.inactive = mech_inactive;
        let k_el_uu = crate::piezo_asm::sub_csr(&k_full, 0, 3 * n1, 0, 3 * n1);
        let (k_sigma, vm_max) = crate::solid::assemble_waveguide_prestress_mixed(
            raw_mesh,
            mixed,
            &dof_map,
            &prestress_spec,
            q,
            &pml_cells,
            &pml_clamped,
        )?;
        let ks_pad = pad_complex_top_left(&k_sigma, 4 * n1);
        k_full = CCsr::axpby(c(1.0, 0.0), &k_full, c(1.0, 0.0), &ks_pad);
        prestress_vm = Some(vm_max);
        prestress_mats = Some((k_el_uu, k_sigma));
    }
    let c_lrb = if lrb_labels.is_empty() {
        None
    } else {
        let c6_raw: Vec<M6> = mats.iter().map(|m| m.c6).collect();
        let rho_raw: Vec<f64> = mats.iter().map(|m| m.rho).collect();
        Some(to_complex(&crate::lrb::damping_matrix_mixed(mixed, &dof_map, &c6_raw, &rho_raw, &lrb_labels, 3, 1.0)))
    };
    let c_uu_full = match (c_eta, c_lrb) {
        (Some(ce), Some(cl)) => Some(femcore::linalg::csr::Csr::axpby(c(1.0, 0.0), &ce, c(1.0, 0.0), &cl)),
        (Some(ce), None) => Some(ce),
        (None, Some(cl)) => Some(cl),
        (None, None) => None,
    };

    let has_pml = pml_cells.iter().any(|&p| p);
    let has_interior = pml_cells.iter().zip(&mats).any(|(&p, m)| !p && m.rho > 0.0);
    let (k_pml_undamped, m_pml_full) = if has_pml && has_interior {
        let pml_mats = pml_undamped_piezo_mats(&mats, &pml_cells);
        let (kp, mp, _) =
            crate::waveguide::assemble_waveguide_piezo_mixed(mixed, &dof_map, &pml_mats, q, resolved.as_ref())?;
        (Some(kp), Some(mp))
    } else {
        (None, None)
    };
    let diagnostics = resolved.map_or_else(Vec::new, |r| r.diagnostics);

    let get_cell_dofs = |ci: usize, out: &mut Vec<usize>| {
        out.clear();
        out.extend_from_slice(dof_map.cell_dofs(ci));
    };
    let get_bd = |labels: &[i32]| dof_map.boundary_dofs(mixed, labels);
    let (asm, mut solved) = solve_cross_section_piezo_common(CrossPiezoSolveInput {
        kind: CrossSection::Waveguide(q),
        spec,
        n1,
        n_cells: mixed.n_cells(),
        cell_labels: &mixed.cell_labels,
        mats: &mats,
        mech_untouched,
        elec_untouched,
        pml_clamped,
        axis_mech_pairs: Vec::new(),
        axis_phi_fixed: Vec::new(),
        axis_dofs: 0,
        rel_u,
        rel_p_local,
        lrb_labels: &lrb_labels,
        pml_cells,
        diagnostics,
        has_pml,
        k_full,
        m_uu,
        c_uu_full,
        k_pml_undamped,
        m_pml_full,
        n_modes,
        f_search,
        prestress_vm,
        prestress_mats,
        get_cell_dofs: &get_cell_dofs,
        get_bd: &get_bd,
    })?;
    solved.piezo_energies = Some(crate::waveguide::piezo_mode_energies_mixed(
        mixed,
        &dof_map,
        &mats,
        &asm.pml_cells,
        q,
        &solved.modes.vectors,
    ));
    let mut result = cross_section_fields_mixed(mixed, &dof_map, &asm, &solved)?;
    result.seconds = t0.elapsed().as_secs_f64();
    Ok(result)
}

fn solve_axisymmetric_piezo(mesh: &Discretisation, spec: &Problem, m: f64) -> Result<SolveResult, String> {
    if spec.prestress {
        return Err(
            "unsupported: prestressed axisymmetric_eigenfrequency with piezoelectric coupling is not supported".into(),
        );
    }
    if mesh.dim != 2 {
        return Err("an axisymmetric model needs a 2D mesh".into());
    }
    let t0 = Instant::now();
    let Study::AxisymmetricEigenfrequency { n_modes, f_search, .. } = spec.study else {
        return Err("solve_axisymmetric_piezo needs the axisymmetric_eigenfrequency study".into());
    };
    let order = spec.order;
    check_labels(mesh, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_simplex(mesh, spec, &mut spec_owned)?;
    let (by_dom, mut mats) = crate::piezo_mat::resolve_piezo_mats_simplex(mesh, spec, true)?;
    let mech_inactive = piezo_mech_inactive(spec, &by_dom);
    let mut diagnostics = crate::axisym::average_axisym_piezo_mats(&mut mats, &mesh.cell_labels)?;
    let resolved = if spec.materials.has_pml() {
        Some(ResolvedPmlDomains::from_simplex(mesh, spec, true, f_search)?)
    } else {
        None
    };

    let n1 = mesh.n_dofs(order);
    let cond_domains = spec.conductor_domains();
    let mech_untouched = untouched_dofs(mesh, order, 3, &mech_inactive);
    let elec_untouched = untouched_dofs(mesh, order, 1, &cond_domains);
    let axis_tol = crate::axisym::axis_tolerance(mesh);
    let pml_clamped =
        resolved.as_ref().map_or_else(Vec::new, |r| outer_clamped_dofs_simplex(mesh, order, spec, r, true, axis_tol));
    let (axis_mech_pairs, axis_rel_u, axis_phi_fixed, axis_dofs) =
        crate::axisym::axis_constraints_piezo(mesh, order, m)?;

    let lrb_labels: Vec<i32> = spec
        .bcs
        .iter()
        .filter(|b| matches!(b.kind, BcKind::LowReflecting))
        .flat_map(|b| b.labels.iter().copied())
        .collect();
    if !lrb_labels.is_empty() && f_search <= 0.0 {
        return Err(
            "low-reflecting boundaries need a search frequency (the problem is quadratic in the frequency)".into()
        );
    }

    let (k_full, m_uu, c_eta) = crate::axisym::assemble_axisym_piezo_simplex(mesh, &mats, order, m, resolved.as_ref())?;
    let c_lrb = if lrb_labels.is_empty() {
        None
    } else {
        let c6_raw: Vec<M6> = mats.iter().map(|mat| mat.c6).collect();
        let rho_raw: Vec<f64> = mats.iter().map(|mat| mat.rho).collect();
        Some(to_complex(&crate::lrb::damping_matrix_axisym(mesh, &c6_raw, &rho_raw, &lrb_labels, order, 3)))
    };
    let c_uu_full = match (c_eta, c_lrb) {
        (Some(ce), Some(cl)) => Some(femcore::linalg::csr::Csr::axpby(c(1.0, 0.0), &ce, c(1.0, 0.0), &cl)),
        (Some(ce), None) => Some(ce),
        (None, Some(cl)) => Some(cl),
        (None, None) => None,
    };
    let pml_cells: Vec<bool> =
        (0..mesh.n_cells()).map(|ci| resolved.as_ref().is_some_and(|r| r.contains(mesh.cell_labels[ci]))).collect();
    let has_pml = pml_cells.iter().any(|&p| p);
    let has_interior = pml_cells.iter().zip(&mats).any(|(&p, mat)| !p && mat.rho > 0.0);
    let (k_pml_undamped, m_pml_full) = if has_pml && has_interior {
        let pml_mats = pml_undamped_piezo_mats(&mats, &pml_cells);
        let (kp, mp, _) = crate::axisym::assemble_axisym_piezo_simplex(mesh, &pml_mats, order, m, resolved.as_ref())?;
        (Some(kp), Some(mp))
    } else {
        (None, None)
    };
    if let Some(res) = resolved {
        diagnostics.extend(res.diagnostics);
    }

    let get_cell_dofs = |ci: usize, out: &mut Vec<usize>| mesh.cell_dofs(ci, order, out);
    let get_bd = |labels: &[i32]| boundary_dofs(mesh, labels, order);
    let (asm, mut solved) = solve_cross_section_piezo_common(CrossPiezoSolveInput {
        kind: CrossSection::Axisymmetric(m),
        spec,
        n1,
        n_cells: mesh.n_cells(),
        cell_labels: &mesh.cell_labels,
        mats: &mats,
        mech_untouched,
        elec_untouched,
        pml_clamped,
        axis_mech_pairs,
        axis_phi_fixed,
        axis_dofs,
        rel_u: axis_rel_u,
        rel_p_local: Vec::new(),
        lrb_labels: &lrb_labels,
        pml_cells,
        diagnostics,
        has_pml,
        k_full,
        m_uu,
        c_uu_full,
        k_pml_undamped,
        m_pml_full,
        n_modes,
        f_search,
        prestress_vm: None,
        prestress_mats: None,
        get_cell_dofs: &get_cell_dofs,
        get_bd: &get_bd,
    })?;
    solved.piezo_energies =
        Some(crate::axisym::piezo_mode_energies_simplex(mesh, &mats, &asm.pml_cells, order, m, &solved.modes.vectors));
    let mut result = cross_section_fields(mesh, &asm, &solved)?;
    result.seconds = t0.elapsed().as_secs_f64();
    Ok(result)
}

fn solve_axisymmetric_piezo_mixed(
    _raw_mesh: &Mesh,
    mixed: &MixedDiscretisation,
    spec: &Problem,
    m: f64,
) -> Result<SolveResult, String> {
    if spec.prestress {
        return Err(
            "unsupported: prestressed axisymmetric_eigenfrequency with piezoelectric coupling is not supported".into(),
        );
    }
    if mixed.dim != 2 {
        return Err("an axisymmetric model needs a 2D mesh".into());
    }
    let t0 = Instant::now();
    let Study::AxisymmetricEigenfrequency { n_modes, f_search, .. } = spec.study else {
        return Err("solve_axisymmetric_piezo_mixed needs the axisymmetric_eigenfrequency study".into());
    };
    let order = spec.order;
    crate::solid::mixed_check_boundary_labels(mixed, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_mixed(mixed, spec, &mut spec_owned)?;

    let space = if order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
    let dof_map = MixedLagrangeDofMap::new(mixed, space);
    let n1 = dof_map.n_dofs;
    let (by_dom, mut mats) = crate::piezo_mat::resolve_piezo_mats_mixed(mixed, spec, true)?;
    let mech_inactive = piezo_mech_inactive(spec, &by_dom);
    let mut diagnostics = crate::axisym::average_axisym_piezo_mats(&mut mats, &mixed.cell_labels)?;
    let resolved = if spec.materials.has_pml() {
        Some(ResolvedPmlDomains::from_mixed(mixed, spec, true, f_search)?)
    } else {
        None
    };

    let cond_domains = spec.conductor_domains();
    let mech_untouched = crate::solid::mixed_untouched_dofs(mixed, &dof_map, 3, &mech_inactive);
    let elec_untouched = crate::solid::mixed_untouched_dofs(mixed, &dof_map, 1, &cond_domains);
    let axis_tol = crate::axisym::axis_tolerance_mixed(mixed);
    let pml_clamped =
        resolved.as_ref().map_or_else(Vec::new, |r| outer_clamped_dofs_mixed(mixed, &dof_map, spec, r, true, axis_tol));
    let (axis_mech_pairs, axis_rel_u, axis_phi_fixed, axis_dofs) =
        crate::axisym::axis_constraints_piezo_mixed(mixed, &dof_map, m)?;

    let lrb_labels: Vec<i32> = spec
        .bcs
        .iter()
        .filter(|b| matches!(b.kind, BcKind::LowReflecting))
        .flat_map(|b| b.labels.iter().copied())
        .collect();
    if !lrb_labels.is_empty() && f_search <= 0.0 {
        return Err(
            "low-reflecting boundaries need a search frequency (the problem is quadratic in the frequency)".into()
        );
    }

    let (k_full, m_uu, c_eta) =
        crate::axisym::assemble_axisym_piezo_mixed(mixed, &dof_map, &mats, m, resolved.as_ref())?;
    let c_lrb = if lrb_labels.is_empty() {
        None
    } else {
        let c6_raw: Vec<M6> = mats.iter().map(|mat| mat.c6).collect();
        let rho_raw: Vec<f64> = mats.iter().map(|mat| mat.rho).collect();
        Some(to_complex(&crate::lrb::damping_matrix_mixed_weighted(
            mixed,
            &dof_map,
            &c6_raw,
            &rho_raw,
            &lrb_labels,
            3,
            1.0,
            true,
        )))
    };
    let c_uu_full = match (c_eta, c_lrb) {
        (Some(ce), Some(cl)) => Some(femcore::linalg::csr::Csr::axpby(c(1.0, 0.0), &ce, c(1.0, 0.0), &cl)),
        (Some(ce), None) => Some(ce),
        (None, Some(cl)) => Some(cl),
        (None, None) => None,
    };
    let pml_cells: Vec<bool> =
        (0..mixed.n_cells()).map(|ci| resolved.as_ref().is_some_and(|r| r.contains(mixed.cell_labels[ci]))).collect();
    let has_pml = pml_cells.iter().any(|&p| p);
    let has_interior = pml_cells.iter().zip(&mats).any(|(&p, mat)| !p && mat.rho > 0.0);
    let (k_pml_undamped, m_pml_full) = if has_pml && has_interior {
        let pml_mats = pml_undamped_piezo_mats(&mats, &pml_cells);
        let (kp, mp, _) = crate::axisym::assemble_axisym_piezo_mixed(mixed, &dof_map, &pml_mats, m, resolved.as_ref())?;
        (Some(kp), Some(mp))
    } else {
        (None, None)
    };
    if let Some(res) = resolved {
        diagnostics.extend(res.diagnostics);
    }

    let get_cell_dofs = |ci: usize, out: &mut Vec<usize>| {
        out.clear();
        out.extend_from_slice(dof_map.cell_dofs(ci));
    };
    let get_bd = |labels: &[i32]| dof_map.boundary_dofs(mixed, labels);
    let (asm, mut solved) = solve_cross_section_piezo_common(CrossPiezoSolveInput {
        kind: CrossSection::Axisymmetric(m),
        spec,
        n1,
        n_cells: mixed.n_cells(),
        cell_labels: &mixed.cell_labels,
        mats: &mats,
        mech_untouched,
        elec_untouched,
        pml_clamped,
        axis_mech_pairs,
        axis_phi_fixed,
        axis_dofs,
        rel_u: axis_rel_u,
        rel_p_local: Vec::new(),
        lrb_labels: &lrb_labels,
        pml_cells,
        diagnostics,
        has_pml,
        k_full,
        m_uu,
        c_uu_full,
        k_pml_undamped,
        m_pml_full,
        n_modes,
        f_search,
        prestress_vm: None,
        prestress_mats: None,
        get_cell_dofs: &get_cell_dofs,
        get_bd: &get_bd,
    })?;
    solved.piezo_energies = Some(crate::axisym::piezo_mode_energies_mixed(
        mixed,
        &dof_map,
        &mats,
        &asm.pml_cells,
        m,
        &solved.modes.vectors,
    ));
    let mut result = cross_section_fields_mixed(mixed, &dof_map, &asm, &solved)?;
    result.seconds = t0.elapsed().as_secs_f64();
    Ok(result)
}

#[cfg(test)]
mod ws3_2_tests {
    use super::*;
    use femcore::linalg::dense::{hermitian_eig, Dense};
    use femcore::meshing::pml_box::{build_pml, PmlSpec};
    use femcore::props::{Pml, PmlCoord, PmlDir, PmlProfile};
    use nyx_physics::discretise_mixed;

    fn csr_to_dense(a: &CCsr) -> Dense<C> {
        let n = a.nrows();
        let mut d = Dense::zeros(n, n);
        for r in 0..n {
            let (cols, vals) = a.row(r);
            for (&col, &val) in cols.iter().zip(vals) {
                d[(r, col as usize)] = val;
            }
        }
        d
    }

    fn exact_hermitian_freqs_hz(k: &CCsr, m: &CCsr) -> Vec<f64> {
        let n = k.nrows();
        let kd = csr_to_dense(k);
        let md = csr_to_dense(m);
        let (m_vals, m_vecs) = hermitian_eig(&md).expect("M dense eigh");
        let mut m_inv_sqrt = Dense::<C>::zeros(n, n);
        for k_i in 0..n {
            let inv_s = 1.0 / m_vals[k_i].max(1e-30).sqrt();
            for i in 0..n {
                for j in 0..n {
                    m_inv_sqrt[(i, j)] += m_vecs[(i, k_i)] * m_vecs[(j, k_i)].conj() * inv_s;
                }
            }
        }
        let a_whiten = m_inv_sqrt.matmul(&kd).matmul(&m_inv_sqrt);
        let (lams, _) = hermitian_eig(&a_whiten).expect("whitened dense eigh");
        let two_pi = 2.0 * std::f64::consts::PI;
        let mut fs: Vec<f64> = lams.into_iter().map(|l| l.max(0.0).sqrt() / two_pi).collect();
        fs.sort_by(|a, b| a.total_cmp(b));
        fs
    }

    #[test]
    fn ws3_2_lossless_window_mode_count_matches_dense_eigh_across_windows() {
        let rect = femcore::testkit::rect(2.0e-6, 1.0e-6, 4, 2);
        let mut base = Problem::new(Study::Modes { n_modes: 12, f_search: 0.0, wavevector: 2.0e6 }, 1);
        base.materials.default.insert("E".into(), 169.0e9);
        base.materials.default.insert("nu".into(), 0.22);
        base.materials.default.insert("rho".into(), 2329.0);
        base.bcs.push(Bc { labels: vec![3], kind: BcKind::Fixed { fixed: [true, true, true], values: [0.0; 3] } });

        let asm_ref = assemble_cross_section(&rect, &base, CrossSection::Waveguide(2.0e6)).unwrap();
        let exact_fs = exact_hermitian_freqs_hz(&asm_ref.kf, &asm_ref.mf);
        assert!(exact_fs.len() >= 10, "expected >= 10 DOFs on coarse waveguide mesh");

        let windows = [
            (0.0, exact_fs[0] * 0.5),
            (exact_fs[0] * 0.9, 0.5 * (exact_fs[2] + exact_fs[3])),
            (0.5 * (exact_fs[1] + exact_fs[2]), 0.5 * (exact_fs[5] + exact_fs[6])),
            (0.5 * (exact_fs[2] + exact_fs[3]), 0.5 * (exact_fs[7] + exact_fs[8])),
        ];

        for (f_lo, f_hi) in windows {
            let expected_cnt = exact_fs.iter().filter(|&&f| f >= f_lo && f <= f_hi).count();
            let mut prob = base.clone();
            prob.min_freq_hz = f_lo;
            prob.max_freq_hz = Some(f_hi);
            prob.count_modes_in_window = true;
            prob.eigen_solver = "krylov".into();

            let res = solve_waveguide_modes(&rect, &prob).unwrap();
            assert_eq!(
                res.scalar("window_mode_count"),
                Some(expected_cnt as f64),
                "Sylvester window_mode_count mismatch on [{f_lo:.3e}, {f_hi:.3e}]"
            );
            let method = res.scalars.iter().find_map(|(k, v)| match (k == "window_count_method", v) {
                (true, Scalar::Text(s)) => Some(s.as_str()),
                _ => None,
            });
            assert_eq!(method, Some("sylvester_inertia"));
            assert_eq!(res.solutions.len(), expected_cnt);
        }
    }

    /// N6: order-2 waveguide assembly produces mathematically-zero couplings (`int N_v N_m dA = 0`
    /// between a P2 vertex and an adjacent mid-edge node) that must not break the Hermitian structure
    /// required by `hermitian_inertia`; checked at `q = 0` and `q != 0` on Ruiz-equilibrated `(K, M)`.
    #[test]
    fn ws3_2_order2_lossless_window_mode_count_matches_dense_eigh_across_windows() {
        let rect = femcore::testkit::rect(2.0e-6, 1.0e-6, 4, 2);
        for q in [0.0, 2.0e6] {
            let mut base = Problem::new(Study::Modes { n_modes: 12, f_search: 0.0, wavevector: q }, 2);
            base.materials.default.insert("E".into(), 169.0e9);
            base.materials.default.insert("nu".into(), 0.22);
            base.materials.default.insert("rho".into(), 2329.0);
            base.bcs.push(Bc { labels: vec![3], kind: BcKind::Fixed { fixed: [true, true, true], values: [0.0; 3] } });

            let asm_ref = assemble_cross_section(&rect, &base, CrossSection::Waveguide(q)).unwrap();
            // Exact structural symmetry (an exact `0.0` dropped on one side only is the N6 failure)
            // and Hermitian values up to the summation order of duplicate COO entries.
            for (name, a) in [("K", &asm_ref.kf), ("M", &asm_ref.mf)] {
                let tol = 1e-13 * a.values().iter().map(|v| v.norm()).fold(0.0, f64::max);
                for r in 0..a.nrows() {
                    let (cols, vals) = a.row(r);
                    for (&col, &v) in cols.iter().zip(vals) {
                        let (tc, tv) = a.row(col as usize);
                        let vt = tc.iter().position(|&x| x as usize == r).map(|p| tv[p]);
                        assert!(
                            vt.is_some_and(|vt| (vt - v.conj()).norm() <= tol),
                            "order-2 {name}(q = {q}) not Hermitian at ({r}, {col}): {v} vs {vt:?}"
                        );
                    }
                }
            }
            let exact_fs = exact_hermitian_freqs_hz(&asm_ref.kf, &asm_ref.mf);
            assert!(exact_fs.len() >= 10, "expected >= 10 DOFs on coarse order-2 waveguide mesh");

            let windows = [
                (0.0, exact_fs[0] * 0.5),
                (exact_fs[0] * 0.9, 0.5 * (exact_fs[2] + exact_fs[3])),
                (0.5 * (exact_fs[1] + exact_fs[2]), 0.5 * (exact_fs[5] + exact_fs[6])),
                (0.5 * (exact_fs[2] + exact_fs[3]), 0.5 * (exact_fs[7] + exact_fs[8])),
            ];
            for (f_lo, f_hi) in windows {
                let expected_cnt = exact_fs.iter().filter(|&&f| f >= f_lo && f <= f_hi).count();
                let mut prob = base.clone();
                prob.min_freq_hz = f_lo;
                prob.max_freq_hz = Some(f_hi);
                prob.count_modes_in_window = true;
                prob.eigen_solver = "krylov".into();

                let res = solve_waveguide_modes(&rect, &prob).unwrap();
                assert_eq!(
                    res.scalar("window_mode_count"),
                    Some(expected_cnt as f64),
                    "order-2 (q = {q}) Sylvester window_mode_count mismatch on [{f_lo:.3e}, {f_hi:.3e}]"
                );
                let method = res.scalars.iter().find_map(|(k, v)| match (k == "window_count_method", v) {
                    (true, Scalar::Text(s)) => Some(s.as_str()),
                    _ => None,
                });
                assert_eq!(method, Some("sylvester_inertia"));
                assert_eq!(res.solutions.len(), expected_cnt);
            }
        }
    }

    /// N6: order-2 PML waveguide counts the window through the lossless physical skeleton
    /// (`physical_skeleton_inertia`) instead of failing in `hermitian_inertia`.
    #[test]
    fn ws3_2_order2_pml_physical_skeleton_count_matches_core_only_count() {
        let mut rect = femcore::testkit::rect(4.0e-6, 2.0e-6, 4, 2);
        for k in 0..rect.n_points() {
            rect.points[k * 2] -= 2.0e-6;
        }
        let rect_work = femcore::adapt::work::SimplexMesh::<2> {
            points: (0..rect.n_points())
                .map(|i| {
                    let p = rect.point(i);
                    [p[0], p[1]]
                })
                .collect(),
            cells: rect.cells.clone(),
            cell_label: vec![1; rect.n_cells()],
            facets: rect.facets.clone(),
            facet_label: rect.facet_labels.clone(),
        };
        let mut pml_spec = PmlSpec::<2>::uniform(0.0, 0);
        pml_spec.thickness = [[1.0e-6, 1.0e-6], [0.0, 0.0]];
        pml_spec.layers = [[1, 1], [0, 0]];
        pml_spec.outer_label = Some(20);
        let built = build_pml(&rect_work, &pml_spec).unwrap();
        let mesh = Mesh::D2(built.mesh);
        let md = discretise_mixed(&mesh).unwrap();

        let q = 1.5e6;
        let material = |p: &mut Problem| {
            p.materials.default.insert("E".into(), 169.0e9);
            p.materials.default.insert("nu".into(), 0.22);
            p.materials.default.insert("rho".into(), 2329.0);
        };
        let mut p_phys = Problem::new(Study::Modes { n_modes: 8, f_search: 0.0, wavevector: q }, 2);
        material(&mut p_phys);
        let r_phys = solve_waveguide_modes(&rect, &p_phys).unwrap();
        let f_lo = r_phys.solutions[0].eigenvalue.unwrap()[0] * 0.85;
        let f_hi = r_phys.solutions[5].eigenvalue.unwrap()[0] * 1.10;

        let mut p_core = p_phys.clone();
        p_core.min_freq_hz = f_lo;
        p_core.max_freq_hz = Some(f_hi);
        p_core.count_modes_in_window = true;
        let core_cnt = solve_waveguide_modes(&rect, &p_core).unwrap().scalar("window_mode_count").unwrap();

        let mut p = Problem::new(Study::Modes { n_modes: 2, f_search: 0.5 * (f_lo + f_hi), wavevector: q }, 2);
        material(&mut p);
        p.min_freq_hz = f_lo;
        p.max_freq_hz = Some(f_hi);
        p.count_modes_in_window = true;
        for dom in md.domain_labels() {
            if let Some((code, _)) = pml_spec.decode(dom) {
                p.materials.pml.insert(
                    dom,
                    Pml {
                        x: if code[0] < 0 {
                            PmlDir::Minus
                        } else if code[0] > 0 {
                            PmlDir::Plus
                        } else {
                            PmlDir::Off
                        },
                        y: PmlDir::Off,
                        z: PmlDir::Off,
                        coord: PmlCoord::Cartesian,
                        profile: PmlProfile::Rational { curvature: 0.85 },
                        order: 2.0,
                        strength: 2.5,
                        ..Default::default()
                    },
                );
            }
        }
        let res = solve_waveguide_modes_mixed(&mesh, &md, &p).unwrap();
        let method = res.scalars.iter().find_map(|(k, v)| match (k == "window_count_method", v) {
            (true, Scalar::Text(s)) => Some(s.as_str()),
            _ => None,
        });
        assert_eq!(method, Some("physical_skeleton_inertia"));
        let ref_cnt = res.scalar("physical_reference_window_count").unwrap();
        assert!(ref_cnt >= 5.0, "expected order-2 physical skeleton count >= 5, got {ref_cnt}");
        assert_eq!(ref_cnt, core_cnt, "order-2 physical skeleton count must match the core-only Sylvester count");
    }

    #[test]
    fn ws3_2_pml_under_requested_warns_via_physical_skeleton_count() {
        let mut rect = femcore::testkit::rect(4.0e-6, 2.0e-6, 8, 4);
        for k in 0..rect.n_points() {
            rect.points[k * 2] -= 2.0e-6;
        }
        let rect_work = femcore::adapt::work::SimplexMesh::<2> {
            points: (0..rect.n_points())
                .map(|i| {
                    let p = rect.point(i);
                    [p[0], p[1]]
                })
                .collect(),
            cells: rect.cells.clone(),
            cell_label: vec![1; rect.n_cells()],
            facets: rect.facets.clone(),
            facet_label: rect.facet_labels.clone(),
        };
        let mut pml_spec = PmlSpec::<2>::uniform(0.0, 0);
        pml_spec.thickness = [[1.0e-6, 1.0e-6], [0.0, 0.0]];
        pml_spec.layers = [[2, 2], [0, 0]];
        pml_spec.outer_label = Some(20);
        let built = build_pml(&rect_work, &pml_spec).unwrap();
        let mesh = Mesh::D2(built.mesh);
        let md = discretise_mixed(&mesh).unwrap();

        let make_prob = |n_modes: usize, min_f: f64, max_f: f64| -> Problem {
            let mut p = Problem::new(Study::Modes { n_modes, f_search: 0.5 * (min_f + max_f), wavevector: 1.5e6 }, 1);
            p.materials.default.insert("E".into(), 169.0e9);
            p.materials.default.insert("nu".into(), 0.22);
            p.materials.default.insert("rho".into(), 2329.0);
            p.min_freq_hz = min_f;
            p.max_freq_hz = Some(max_f);
            p.count_modes_in_window = true;
            for dom in md.domain_labels() {
                if let Some((code, _)) = pml_spec.decode(dom) {
                    p.materials.pml.insert(
                        dom,
                        Pml {
                            x: if code[0] < 0 {
                                PmlDir::Minus
                            } else if code[0] > 0 {
                                PmlDir::Plus
                            } else {
                                PmlDir::Off
                            },
                            y: PmlDir::Off,
                            z: PmlDir::Off,
                            coord: PmlCoord::Cartesian,
                            profile: PmlProfile::Rational { curvature: 0.85 },
                            order: 2.0,
                            strength: 2.5,
                            ..Default::default()
                        },
                    );
                }
            }
            p
        };

        // First probe physical-skeleton reference frequencies via physical core rect
        let mut p_phys = Problem::new(Study::Modes { n_modes: 8, f_search: 0.0, wavevector: 1.5e6 }, 1);
        p_phys.materials.default.insert("E".into(), 169.0e9);
        p_phys.materials.default.insert("nu".into(), 0.22);
        p_phys.materials.default.insert("rho".into(), 2329.0);
        let r_phys = solve_waveguide_modes(&rect, &p_phys).unwrap();
        let f_lo = r_phys.solutions[0].eigenvalue.unwrap()[0] * 0.85;
        let f_hi = r_phys.solutions[5].eigenvalue.unwrap()[0] * 1.10;

        // Deliberately under-request n_modes = 2 while physical skeleton holds >= 5 modes in [f_lo, f_hi]
        let prob_under = make_prob(2, f_lo, f_hi);
        let res = solve_waveguide_modes_mixed(&mesh, &md, &prob_under).unwrap();
        assert!(res.solutions.len() <= 2);
        let ref_cnt = res.scalar("physical_reference_window_count").unwrap();
        let pad_cnt = res.scalar("physical_reference_padded_window_count").unwrap();
        assert!(ref_cnt >= 5.0, "expected physical skeleton count >= 5, got {ref_cnt}");
        assert!(pad_cnt >= ref_cnt);
        let method = res.scalars.iter().find_map(|(k, v)| match (k == "window_count_method", v) {
            (true, Scalar::Text(s)) => Some(s.as_str()),
            _ => None,
        });
        assert_eq!(method, Some("physical_skeleton_inertia"));
        assert!(
            res.diagnostics.as_ref().is_some_and(|d| d.warnings.iter().any(|w| w.code == "window_modes_truncated")),
            "expected window_modes_truncated warning when n_modes < physical_reference_window_count"
        );
        assert!(res.log.iter().any(|l| l.contains("window_modes_truncated")));
    }

    #[test]
    fn ws3_2_opt_in_contour_solver_returns_modes_and_estimate() {
        let rect = femcore::testkit::rect(2.0e-6, 1.0e-6, 4, 2);
        let mut p_ref = Problem::new(Study::Modes { n_modes: 6, f_search: 0.0, wavevector: 2.0e6 }, 1);
        p_ref.materials.default.insert("E".into(), 169.0e9);
        p_ref.materials.default.insert("nu".into(), 0.22);
        p_ref.materials.default.insert("rho".into(), 2329.0);
        p_ref.bcs.push(Bc { labels: vec![3], kind: BcKind::Fixed { fixed: [true, true, true], values: [0.0; 3] } });
        let r_ref = solve_waveguide_modes(&rect, &p_ref).unwrap();
        let f_lo = r_ref.solutions[0].eigenvalue.unwrap()[0] * 0.85;
        let f_hi = r_ref.solutions[3].eigenvalue.unwrap()[0] * 1.08;

        let mut p_c = p_ref.clone();
        p_c.min_freq_hz = f_lo;
        p_c.max_freq_hz = Some(f_hi);
        p_c.count_modes_in_window = true;
        p_c.eigen_solver = "contour".into();
        p_c.study = Study::Modes { n_modes: 8, f_search: 0.5 * (f_lo + f_hi), wavevector: 2.0e6 };
        let res = solve_waveguide_modes(&rect, &p_c).unwrap();
        assert_eq!(res.solutions.len(), 4, "contour solver should recover all 4 modes inside [f_lo, f_hi]");
        for i in 0..4 {
            let f_c = res.solutions[i].eigenvalue.unwrap()[0];
            let f_k = r_ref.solutions[i].eigenvalue.unwrap()[0];
            assert!((f_c - f_k).abs() / f_k < 1e-6, "contour f={f_c} vs krylov f={f_k}");
        }
        assert_eq!(res.scalar("window_mode_count"), Some(4.0));
        let est = res.scalar("window_mode_count_est").unwrap();
        assert!(est > 2.5 && est < 6.0, "unexpected Hutchinson estimate {est}");

        // Also exercise complex contour with material loss_factor (`damping = Full`)
        let mut p_loss = p_c.clone();
        p_loss.materials.default.insert("loss_factor".into(), 0.01);
        p_loss.damping = DampingMode::Full;
        let res_loss = solve_waveguide_modes(&rect, &p_loss).unwrap();
        assert_eq!(res_loss.solutions.len(), 4);
        assert!(res_loss.solutions[0].eigenvalue.unwrap()[1] > 0.0, "damped contour mode must have Im(f) > 0");
        assert!(res_loss.scalar("window_mode_count_est").is_some());
    }
}
