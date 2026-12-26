// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Arbitrary-order (`p = 3..=8`) 3D electromagnetic Floquet-Bloch (`Study::Bloch`) kernel backed by
//! `femcore::hp` oriented hierarchical `H(curl)` elements.
//!
//! All `order <= 2` code paths in [`crate::bloch`] remain untouched. The quadratic eigenproblem
//! `(A0 + nu A1 + nu^2 A2) u = 0` in `nu = k_y / k_0 = n_B` reuses [`crate::bloch::solve_bloch_eigen`],
//! [`crate::bloch::push_bloch_extra_scalars`], and the shared `P2HCurlSampler` / `QuadHCurlTable`
//! evaluators from [`crate::hp_cavity`].

use crate::bloch::{
    push_bloch_extra_scalars, solve_bloch_eigen, BlochAssembly, BlochSolve, ALPHA_DB_PER_CM_FROM_NEG_IM_KY,
};
use crate::cavity::{Mode3dMetrics, Ned3};
use crate::hp_cavity::{build_quad_hcurl_tables, check_ems_hp_problem, lap, P2HCurlSampler, QuadHCurlTable};
use crate::ibc::{EPS0, MU0};
use crate::mixed_ops::{
    match_vertices_mixed, symmetry_facet_flags_mixed, vertex_keys_mixed, EmPmlTable, MixedCellMaterials, C3,
};
use crate::modes::C0;
use crate::problem::{Problem, Study};
use femcore::fem_mixed::{lagrange_nloc, IsoparametricCell};
use femcore::fields::{node_average_mixed, CellFields};
use femcore::hp::assemble::assemble_hcurl_3d_bloch;
use femcore::hp::dofmap::{hp_periodic_relations, HpDofMap};
use femcore::hp::{HpOrderSpec, HpSpace};
use femcore::linalg::csr::{c, C};
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::periodic::{congruence_fast, Reduction};
use femcore::props::{CellRef, PmlCoord, PmlDir};
use nyx_physics::{
    cell_fields_of_with_order, Field, FieldFrame, HpFieldSpace, HpModalData, HpModalSolution, Mesh, Scalar, Solution,
    SolveExtensions, SolveResult,
};
use std::collections::BTreeSet;
use std::f64::consts::PI;
use std::time::Instant;

#[allow(clippy::too_many_arguments)]
fn compute_bloch_mode_metrics_hp(
    mixed: &MixedDiscretisation,
    hc_dm: &HpDofMap,
    cell_slots: &[usize],
    tables: &[QuadHCurlTable],
    domains: &[i32],
    any_pml: bool,
    x: &[C],
    ky_envelope: C,
    omega: f64,
    pml_cells: &[bool],
    eps_phys_re: CellRef<'_, [[f64; 3]; 3]>,
    d_omega_eps: CellRef<'_, [[f64; 3]; 3]>,
    mur_phys: CellRef<'_, f64>,
) -> Mode3dMetrics {
    let compute_vg = (omega * MU0) >= 1e-100;
    let j_ky = c(0.0, 1.0) * ky_envelope;

    let mut p_y = 0.0_f64;
    let mut u_em = 0.0_f64;
    let mut comp_e = [0.0_f64; 3];
    let mut dom_e = vec![0.0_f64; domains.len()];
    let mut u_e_phys = 0.0_f64;
    let mut u_e_pml = 0.0_f64;

    let mut sn = Vec::new();
    let mut sdn = Vec::new();

    for ci in 0..mixed.n_cells() {
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let qt = &tables[cell_slots[ci]];
        let cdofs = hc_dm.cell_dofs(ci);
        let is_pml = pml_cells[ci];
        let d_idx =
            if is_pml { usize::MAX } else { domains.binary_search(&mixed.cell_labels[ci]).unwrap_or(usize::MAX) };
        let er = eps_phys_re.get_cell(&mixed.cell_labels, ci);
        let de = d_omega_eps.get_cell(&mixed.cell_labels, ci);
        let mur = *mur_phys.get_cell(&mixed.cell_labels, ci);
        let inv_om_mu = if compute_vg { c(0.0, 1.0 / (omega * MU0 * mur)) } else { c(0.0, 0.0) };

        for (q, (xi, &w_ref)) in qt.pts.iter().zip(&qt.w).enumerate() {
            let jac = iso.eval_into(xi, &mut sn, &mut sdn);
            let jit = &jac.j_inv_t;
            let jj = &jac.j;
            let inv_det = 1.0 / jac.det;
            let wq = w_ref * jac.det.abs();
            let row = q * qt.ref_tab.nloc;

            let mut e_ref = [c(0.0, 0.0); 3];
            let mut c_ref = [c(0.0, 0.0); 3];
            for (a, &gd) in cdofs.iter().enumerate() {
                let cf = x[gd];
                let wr = qt.ref_tab.vals[row + a];
                for k in 0..3 {
                    e_ref[k] += cf * wr[k];
                }
                if !is_pml && compute_vg {
                    let cr = qt.ref_tab.curls[row + a];
                    for k in 0..3 {
                        c_ref[k] += cf * cr[k];
                    }
                }
            }
            let eq = [
                e_ref[0] * jit[0][0] + e_ref[1] * jit[0][1] + e_ref[2] * jit[0][2],
                e_ref[0] * jit[1][0] + e_ref[1] * jit[1][1] + e_ref[2] * jit[1][2],
                e_ref[0] * jit[2][0] + e_ref[1] * jit[2][1] + e_ref[2] * jit[2][2],
            ];
            let mut e_eps_e = 0.0_f64;
            for a in 0..3 {
                for b in 0..3 {
                    e_eps_e += er[a][b] * (eq[a].conj() * eq[b]).re;
                }
            }
            if is_pml {
                u_e_pml += e_eps_e * wq;
            } else {
                u_e_phys += e_eps_e * wq;
                for k in 0..3 {
                    comp_e[k] += er[k][k].abs() * eq[k].norm_sqr() * wq;
                }
                if d_idx != usize::MAX {
                    dom_e[d_idx] += e_eps_e * wq;
                }
                if compute_vg {
                    let cq = [
                        (c_ref[0] * jj[0][0] + c_ref[1] * jj[0][1] + c_ref[2] * jj[0][2]) * inv_det,
                        (c_ref[0] * jj[1][0] + c_ref[1] * jj[1][1] + c_ref[2] * jj[1][2]) * inv_det,
                        (c_ref[0] * jj[2][0] + c_ref[1] * jj[2][1] + c_ref[2] * jj[2][2]) * inv_det,
                    ];
                    let curl_k = [cq[0] - j_ky * eq[2], cq[1], cq[2] + j_ky * eq[0]];
                    let hq = [curl_k[0] * inv_om_mu, curl_k[1] * inv_om_mu, curl_k[2] * inv_om_mu];
                    p_y += 0.5 * (eq[2].conj() * hq[0] - eq[0].conj() * hq[2]).re * wq;
                    let mut e_de_e = 0.0_f64;
                    for a in 0..3 {
                        for b in 0..3 {
                            e_de_e += de[a][b] * (eq[a].conj() * eq[b]).re;
                        }
                    }
                    let h_mu_h = mur * (hq[0].norm_sqr() + hq[1].norm_sqr() + hq[2].norm_sqr());
                    u_em += 0.25 * (EPS0 * e_de_e + MU0 * h_mu_h) * wq;
                }
            }
        }
    }

    let vg_raw = if compute_vg && u_em > 0.0 { p_y / u_em } else { 0.0 };
    let vg = if vg_raw.abs() <= 1e-9 * C0 { 0.0 } else { vg_raw };
    let comp_tot = comp_e[0] + comp_e[1] + comp_e[2];
    let comp_shares =
        if comp_tot > 0.0 { [comp_e[0] / comp_tot, comp_e[1] / comp_tot, comp_e[2] / comp_tot] } else { [0.0; 3] };
    let dom_tot: f64 = dom_e.iter().sum();
    let domain_shares = domains
        .iter()
        .enumerate()
        .map(|(d, &label)| (label, if dom_tot > 0.0 { dom_e[d] / dom_tot } else { 0.0 }))
        .collect();
    let u_all = u_e_phys + u_e_pml;
    let layer_fraction = if any_pml && u_all > 0.0 { (u_e_pml / u_all).clamp(0.0, 1.0) } else { 0.0 };
    Mode3dMetrics { vg, comp_shares, domain_shares, layer_fraction }
}

/// Solves a 3D `Study::Bloch` problem at polynomial order `p = 3..=8` using `femcore::hp`
/// oriented hierarchical `H(curl)` elements, attaching complex envelope modal coefficients in
/// [`HpModalData`] and P2-sampled physical plot/cell fields on [`SolveResult::solutions`].
pub fn solve_bloch_hp(_mesh: &Mesh, mixed: &MixedDiscretisation, problem: &Problem) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let mut tl = t0;
    check_ems_hp_problem(mixed.dim, problem).map_err(|e| e.to_string())?;
    if mixed.dim != 3 {
        return Err("the bloch study of EM waves needs a 3D mesh".into());
    }
    let Study::Bloch { freq, n_target, n_modes, brillouin_zone } = problem.study.clone() else {
        return Err("solve_bloch_hp requires a Bloch study".into());
    };
    if !(freq > 0.0 && freq.is_finite()) {
        return Err("bloch frequency must be positive and finite".into());
    }
    if n_modes < 1 {
        return Err("at least one mode is needed".into());
    }
    if let Some((dom, _)) = problem.materials.pml.iter().find(|(_, p)| {
        p.y != PmlDir::Off || matches!(p.coord, PmlCoord::Spherical { thickness, .. } if thickness > 0.0)
    }) {
        return Err(format!(
            "the bloch study is periodic along y and cannot use a y-absorbing PML (domain {dom}); use x or z (or a cylindrical radial shell around y) for transverse radiation"
        ));
    }

    let mut matches = Vec::with_capacity(problem.periodic.len());
    let mut is_y_pair = Vec::with_capacity(problem.periodic.len());
    let mut period_y: Option<f64> = None;
    for p in &problem.periodic {
        let mt = match_vertices_mixed(mixed, p)?;
        let sn = (mt.shift[0] * mt.shift[0] + mt.shift[1] * mt.shift[1] + mt.shift[2] * mt.shift[2]).sqrt();
        if sn <= 0.0 {
            return Err("periodic pair has zero translation vector".into());
        }
        if mt.shift[1].abs() > 0.99 * sn {
            let ly = mt.shift[1].abs();
            if let Some(prev) = period_y {
                if (ly - prev).abs() > 1e-6 * prev.max(1e-30) {
                    return Err(format!("conflicting y-periodic pitches in bloch study ({prev:.6e} m vs {ly:.6e} m)"));
                }
            } else {
                period_y = Some(ly);
            }
            is_y_pair.push(true);
        } else {
            if mt.shift[1].abs() > 1e-6 * sn {
                return Err(
                    "transverse periodic pairs in the bloch study must have zero translation along the y propagation axis"
                        .into(),
                );
            }
            is_y_pair.push(false);
        }
        matches.push(mt);
    }
    let period_y = period_y.ok_or_else(|| {
        "the bloch study requires a periodic boundary condition along the y propagation axis".to_string()
    })?;

    let order = problem.order as u8;
    let prob_eff;
    let problem = if problem.materials.has_conductive_loss() {
        prob_eff = problem.with_conductive_loss_at(freq);
        &prob_eff
    } else {
        problem
    };
    let mats = MixedCellMaterials::from_problem(mixed, problem)?;
    let pml_table = EmPmlTable::from_mixed(mixed, &problem.materials, freq, true, false);
    if !pml_table.inactive_domains.is_empty() {
        return Err(format!(
            "pml domain(s) {:?} have no active absorbing directions (set x/y/z or coord='spherical'/'cylindrical')",
            pml_table.inactive_domains
        ));
    }
    let pml_cells = pml_table.pml_cells_mask();
    let has_pml = pml_table.has_any();

    let vkey = vertex_keys_mixed(mixed, &matches);
    let hc_dm = HpDofMap::with_vkey(mixed, HpSpace::HCurl, HpOrderSpec::uniform(mixed, order), vkey.clone());
    let n = hc_dm.n_dofs;
    let nc = mixed.n_cells();
    let k0 = 2.0 * PI * freq / C0;
    let lambda0 = C0 / freq;

    let eps0_cells: Vec<C3> = (0..nc).map(|ci| *mats.eps_0.get_cell(&mixed.cell_labels, ci)).collect();
    let mu_inv0_cells: Vec<C3> = (0..nc).map(|ci| *mats.mu_inv_0.get_cell(&mixed.cell_labels, ci)).collect();
    let (a0_full, a1_full, a2_full) = if has_pml {
        assemble_hcurl_3d_bloch(mixed, &hc_dm, k0, &pml_cells, 4, |ci, x| {
            let (e_t, m_t) = pml_table.eval_3d(ci, eps0_cells[ci], mu_inv0_cells[ci], x);
            (m_t, e_t)
        })
    } else {
        assemble_hcurl_3d_bloch(mixed, &hc_dm, k0, &pml_cells, 0, |ci, _x| (mu_inv0_cells[ci], eps0_cells[ci]))
    };
    lap(&mut tl, "bloch3d(hp): numbering and assembly");

    let periodic_labels: Vec<i32> =
        problem.periodic.iter().flat_map(|p| p.source.iter().chain(p.dest.iter()).copied()).collect();
    let (sym_pec_facets, sym_pmc_facets) = symmetry_facet_flags_mixed(mixed, problem.symmetry)?;

    let mut fixed_set = BTreeSet::new();
    for f in 0..mixed.n_facets() {
        let label = mixed.facet_labels[f];
        let is_ext_pec = mixed.exterior_facets[f]
            && !periodic_labels.contains(&label)
            && (sym_pec_facets[f] || (!problem.pmc.contains(&label) && !sym_pmc_facets[f]));
        let is_int_pec = problem.pec.contains(&label);
        if is_ext_pec || is_int_pec {
            fixed_set.extend(hc_dm.facet_dofs(mixed, f));
        }
    }
    let fixed: Vec<usize> = fixed_set.into_iter().collect();

    let mut relations = Vec::new();
    for ((p, mt), &y_axis) in problem.periodic.iter().zip(&matches).zip(&is_y_pair) {
        let phase_eff = if y_axis { 0.0 } else { p.phase };
        relations.extend(hp_periodic_relations(mixed, &hc_dm, &mt.src_facets, &mt.map, phase_eff)?);
    }
    let red = Reduction::build(n, &relations, &fixed);
    let nred = red.n_reduced();
    if nred == 0 || n_modes >= 2 * nred {
        return Err("number of modes exceeds the reduced Bloch degree-of-freedom count".into());
    }

    let a0_red = congruence_fast(&red, &a0_full);
    let a1_red = congruence_fast(&red, &a1_full);
    let a2_red = congruence_fast(&red, &a2_full);
    drop((a0_full, a1_full, a2_full));
    lap(&mut tl, "bloch3d(hp): periodic congruence reduction");

    let (lo, _) = mixed.bbox();
    let y_min = lo[1];
    let sigma = n_target + (brillouin_zone - 1) as f64 * (lambda0 / period_y);
    let asm = BlochAssembly {
        order: order as usize,
        n,
        nred,
        ned: Ned3::empty(order as usize),
        red,
        a0_red,
        a1_red,
        a2_red,
        freq,
        k0,
        lambda0,
        period_y,
        y_min,
        n_target,
        brillouin_zone,
        sigma,
        n_modes,
        mu_inv: mats.mu_inv_0,
        pml_cells,
        eps_phys_re: mats.eps_phys_re,
        d_omega_eps: mats.d_omega_eps,
        mur_phys: mats.mur_phys,
        is_non_symmetric: mats.is_non_symmetric,
    };

    let solved: BlochSolve = solve_bloch_eigen(&asm)?;
    if solved.modes.is_empty() {
        return Err("no Bloch modes converged near the target index".into());
    }

    let sampler = P2HCurlSampler::new(mixed, &hc_dm);
    let (quad_slots, quad_tables) = build_quad_hcurl_tables(mixed, &hc_dm);
    let mut domains: Vec<i32> = (0..nc).filter(|&ci| !asm.pml_cells[ci]).map(|ci| mixed.cell_labels[ci]).collect();
    domains.sort_unstable();
    domains.dedup();
    let any_pml = asm.pml_cells.iter().any(|&p| p);

    let space = sampler.space;
    let stride = sampler.stride;
    let mut y_nodes = vec![f64::NAN; nc * stride];
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    for ci in 0..nc {
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let refs = &sampler.ref_nodes[ct.code() as usize];
        let base = ci * stride;
        for (q, xi) in refs.iter().enumerate() {
            y_nodes[base + q] = iso.eval_into(xi, &mut sn, &mut sdn).x[1];
        }
    }

    let xs: Vec<Vec<C>> = solved.modes.iter().map(|&(_, vec_idx)| asm.red.expand(&solved.vectors[vec_idx])).collect();
    let sampled_all = sampler.sample_all_modes(mixed, &hc_dm, &xs);
    let omega = (2.0 * PI * asm.freq).max(1e-300);

    let mut solutions = Vec::with_capacity(solved.modes.len());
    let mut hp_solutions = Vec::with_capacity(solved.modes.len());
    let mut scalars = Vec::new();
    let mut mode_scalars = Vec::new();

    for (j, ((&(n_b, _vec_idx), x), (e_env, curl_env))) in solved.modes.iter().zip(xs).zip(sampled_all).enumerate() {
        let k_y = n_b * asm.k0;
        let j_ky = c(0.0, 1.0) * k_y;

        let mut e_phys = vec![[c(f64::NAN, f64::NAN); 3]; nc * stride];
        let mut curl_k_phys = vec![[c(f64::NAN, f64::NAN); 3]; nc * stride];
        for ci in 0..nc {
            let cell_nloc = lagrange_nloc(mixed.cell_type(ci), space);
            let base = ci * stride;
            for a in 0..cell_nloc {
                let idx = base + a;
                let val = e_env[idx];
                let cval = curl_env[idx];
                let dy = y_nodes[idx] - asm.y_min;
                let phase_y = (-j_ky * dy).exp();
                e_phys[idx] = [val[0] * phase_y, val[1] * phase_y, val[2] * phase_y];
                curl_k_phys[idx] =
                    [(cval[0] - j_ky * val[2]) * phase_y, cval[1] * phase_y, (cval[2] + j_ky * val[0]) * phase_y];
            }
        }

        // Require a clear margin (> 1e-7 rel) before replacing `big` so symmetric twin maxima in
        // periodic unit cells deterministically select the first node across architectures.
        let big = e_phys.iter().flat_map(|v| v.iter()).copied().filter(|z| z.is_finite()).fold(c(0.0, 0.0), |m, z| {
            if z.norm() > m.norm() * (1.0 + 1e-7) {
                z
            } else {
                m
            }
        });
        let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
        let mag: Vec<f64> =
            e_phys
                .iter()
                .map(|v| {
                    if v[0].is_finite() {
                        (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()
                    } else {
                        f64::NAN
                    }
                })
                .collect();
        let mag_xz: Vec<f64> = e_phys
            .iter()
            .map(|v| if v[0].is_finite() { (v[0].norm_sqr() + v[2].norm_sqr()).sqrt() } else { f64::NAN })
            .collect();
        let mag_y: Vec<f64> = e_phys.iter().map(|v| if v[1].is_finite() { v[1].norm() } else { f64::NAN }).collect();
        let s = 1.0 / mag.iter().copied().filter(|v| v.is_finite()).fold(0.0, f64::max).max(1e-300);
        let avg = |vals: Vec<f64>| {
            let scaled: Vec<f64> = vals.iter().map(|&v| if v.is_finite() { v * s } else { f64::NAN }).collect();
            node_average_mixed(mixed, &scaled, 1, space)
        };
        let rot_re = |k: usize| -> Vec<f64> {
            e_phys.iter().map(|v| if v[k].is_finite() { (v[k] * rot).re } else { f64::NAN }).collect()
        };

        let mut fields = vec![
            Field::scalar("|E|", "a.u.", avg(mag)),
            Field::scalar("|Exz|", "a.u.", avg(mag_xz)),
            Field::scalar("|Ey|", "a.u.", avg(mag_y)),
            Field::scalar("Re Ex", "a.u.", avg(rot_re(0))),
            Field::scalar("Re Ey", "a.u.", avg(rot_re(1))),
            Field::scalar("Re Ez", "a.u.", avg(rot_re(2))),
        ];
        for f in &mut fields {
            f.sample_order = Some(2);
        }

        let e_scale = rot * s;
        let mut cells = CellFields::new_mixed(mixed, 2);
        for (k, name) in ["Ex", "Ey", "Ez"].iter().enumerate() {
            let z: Vec<C> =
                e_phys.iter().map(|v| if v[k].is_finite() { v[k] * e_scale } else { c(f64::NAN, f64::NAN) }).collect();
            cells.push_complex(*name, "a.u.", z.iter().map(|v| v.re).collect(), z.iter().map(|v| v.im).collect());
        }

        let h_prefactor = c(0.0, 1.0 / (omega * MU0)) * e_scale;
        let mut h_phys = vec![[c(f64::NAN, f64::NAN); 3]; nc * stride];
        for mc in 0..nc {
            let cell_nloc = lagrange_nloc(mixed.cell_type(mc), space);
            let mui = c(1.0 / *asm.mur_phys.get_cell(&mixed.cell_labels, mc), 0.0);
            for a in 0..cell_nloc {
                let idx = mc * stride + a;
                let ck = curl_k_phys[idx];
                h_phys[idx] = if asm.is_non_symmetric {
                    let mck = crate::mixed_ops::c3_mul_vec(asm.mu_inv.get_cell(&mixed.cell_labels, mc), ck);
                    [mck[0] * h_prefactor, mck[1] * h_prefactor, mck[2] * h_prefactor]
                } else {
                    [ck[0] * mui * h_prefactor, ck[1] * mui * h_prefactor, ck[2] * mui * h_prefactor]
                };
            }
        }
        for (k, name) in ["Hx", "Hy", "Hz"].iter().enumerate() {
            let z: Vec<C> = h_phys.iter().map(|v| v[k]).collect();
            cells.push_complex(*name, "A/m", z.iter().map(|v| v.re).collect(), z.iter().map(|v| v.im).collect());
        }
        let h_mag: Vec<f64> =
            h_phys
                .iter()
                .map(|v| {
                    if v[0].is_finite() {
                        (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()
                    } else {
                        f64::NAN
                    }
                })
                .collect();
        let h_avg = |vals: Vec<f64>| node_average_mixed(mixed, &vals, 1, space);
        let h_re = |k: usize| -> Vec<f64> {
            h_phys.iter().map(|v| if v[k].is_finite() { v[k].re } else { f64::NAN }).collect()
        };
        let mut h_fields = vec![
            Field::scalar("|H|", "A/m", h_avg(h_mag)),
            Field::scalar("Re Hx", "A/m", h_avg(h_re(0))),
            Field::scalar("Re Hy", "A/m", h_avg(h_re(1))),
            Field::scalar("Re Hz", "A/m", h_avg(h_re(2))),
        ];
        for f in &mut h_fields {
            f.sample_order = Some(2);
        }
        fields.extend(h_fields);

        let m_metrics = compute_bloch_mode_metrics_hp(
            mixed,
            &hc_dm,
            &quad_slots,
            &quad_tables,
            &domains,
            any_pml,
            &x,
            k_y,
            omega,
            &asm.pml_cells,
            asm.eps_phys_re.as_ref(),
            asm.d_omega_eps.as_ref(),
            asm.mur_phys.as_ref(),
        );

        let x_scaled: Vec<C> = x.iter().map(|&z| z * e_scale).collect();
        hp_solutions.push(HpModalSolution {
            names: vec!["E".into()],
            unit: "a.u.".into(),
            re: x_scaled.iter().map(|z| z.re).collect(),
            im: x_scaled.iter().map(|z| z.im).collect(),
        });

        let mode_num = j + 1;
        let lossy = n_b.im.abs() > 1e-12 * n_b.re.abs().max(1.0);
        let label = if lossy {
            format!("mode {mode_num}: n_B = {:.6} {:+.3e}i", n_b.re, n_b.im)
        } else {
            format!("mode {mode_num}: n_B = {:.6}", n_b.re)
        };
        solutions.push(Solution {
            label,
            fields,
            cell_fields: cell_fields_of_with_order(&cells, Some(2)),
            value: Some(n_b.re),
            eigenvalue: Some([n_b.re, n_b.im]),
        });

        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "n_B re",
            "",
            format!("n_B re {mode_num}"),
            Scalar::Num(n_b.re),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "n_B im",
            "",
            format!("n_B im {mode_num}"),
            Scalar::Num(n_b.im),
        );
        if lossy {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "n_B",
                "",
                format!("n_B {mode_num}"),
                Scalar::Text(format!("{:.8} {:+.4e}i", n_b.re, n_b.im)),
            );
        } else {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "n_B",
                "",
                format!("n_B {mode_num}"),
                Scalar::Num(n_b.re),
            );
        }
        let alpha_db_cm = ALPHA_DB_PER_CM_FROM_NEG_IM_KY * (-k_y.im);
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "alpha",
            "dB/cm",
            format!("alpha {mode_num} (dB/cm)"),
            Scalar::Num(alpha_db_cm),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "k_y re",
            "rad/m",
            format!("k_y re {mode_num} (rad/m)"),
            Scalar::Num(k_y.re),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "k_y im",
            "rad/m",
            format!("k_y im {mode_num} (rad/m)"),
            Scalar::Num(k_y.im),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "phase",
            "rad",
            format!("phase {mode_num} (rad)"),
            Scalar::Num(k_y.re * asm.period_y),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "v_g",
            "m/s",
            format!("v_g {mode_num} (m/s)"),
            Scalar::Num(m_metrics.vg),
        );
        if m_metrics.vg.abs() > 1e-9 * C0 {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "n_g",
                "",
                format!("n_g {mode_num}"),
                Scalar::Num(C0 / m_metrics.vg),
            );
        }
        push_bloch_extra_scalars(
            &mut scalars,
            &mut mode_scalars,
            j,
            mode_num,
            asm.freq,
            asm.period_y,
            n_b,
            k_y,
            alpha_db_cm,
            m_metrics.vg,
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "Ex share",
            "",
            format!("Ex share {mode_num}"),
            Scalar::Num(m_metrics.comp_shares[0]),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "Ey share",
            "",
            format!("Ey share {mode_num}"),
            Scalar::Num(m_metrics.comp_shares[1]),
        );
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "Ez share",
            "",
            format!("Ez share {mode_num}"),
            Scalar::Num(m_metrics.comp_shares[2]),
        );
        for &(dom_label, share) in &m_metrics.domain_shares {
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "share in domain",
                "",
                format!("share in domain {dom_label} {mode_num}"),
                Scalar::Num(share),
            );
        }
        nyx_physics::push_mode_scalar(
            &mut scalars,
            &mut mode_scalars,
            j,
            "layer fraction",
            "",
            format!("layer fraction {mode_num}"),
            Scalar::Num(m_metrics.layer_fraction),
        );
    }

    scalars.push(
        FieldFrame {
            lateral: 0,
            normal: 2,
            propagation: 1,
            left_handed: true,
            outside: crate::optical::absorbing_domains(problem),
        }
        .scalar(),
    );

    let log = vec![
        format!(
            "3D Bloch hierarchical H(curl) order {}, {} dofs ({} after constraints), f = {:.4e} Hz, pitch = {:.4e} m, shift n_B = {:.6} (BZ {}), Krylov dim {}{}",
            asm.order,
            asm.n,
            asm.nred,
            asm.freq,
            asm.period_y,
            asm.sigma,
            asm.brillouin_zone,
            solved.dim,
            if solved.converged { "" } else { " (not every pair converged; those are omitted)" }
        ),
        "polarization axes: lateral x, normal z, propagation y".into(),
    ];

    let mode_residuals: Vec<f64> =
        solved.modes.iter().map(|&(_, idx)| solved.residuals.get(idx).copied().unwrap_or(0.0)).collect();
    let mut diag = crate::diag::EmsDiag::new("shift_invert_qep");
    diag.record_mode_residuals("shift_invert_qep", mode_residuals, solved.converged, Some(solved.restarts));
    let (diagnostics, error_budget) = diag.finish();
    let hp_modes = HpModalData {
        space: HpFieldSpace::HCurl,
        order,
        n_comp: 1,
        cell_orders: Vec::new(),
        vkey,
        solutions: hp_solutions,
    };
    lap(&mut tl, "bloch3d(hp): postprocess");

    Ok(SolveResult {
        physics: "ems".into(),
        study: "bloch".into(),
        order,
        dim: 3,
        solutions,
        scalars,
        mode_scalars,
        log,
        dofs: asm.n,
        seconds: t0.elapsed().as_secs_f64(),
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: Some(SolveExtensions { hp_modes: Some(hp_modes), ..Default::default() }),
    })
}

pub(crate) struct BlochHpAssembly {
    pub hc_dm: HpDofMap,
    pub asm: BlochAssembly,
}

pub(crate) fn assemble_bloch_hp_for_sens(
    mixed: &MixedDiscretisation,
    problem: &Problem,
    eps_overrides: &[(usize, C)],
) -> Result<BlochHpAssembly, String> {
    check_ems_hp_problem(mixed.dim, problem).map_err(|e| e.to_string())?;
    if mixed.dim != 3 {
        return Err("the bloch study of EM waves needs a 3D mesh".into());
    }
    let Study::Bloch { freq, n_target, n_modes, brillouin_zone } = problem.study.clone() else {
        return Err("assemble_bloch_hp_for_sens requires a Bloch study".into());
    };
    if !(freq > 0.0 && freq.is_finite()) {
        return Err("bloch frequency must be positive and finite".into());
    }
    if n_modes < 1 {
        return Err("at least one mode is needed".into());
    }
    if let Some((dom, _)) = problem.materials.pml.iter().find(|(_, p)| {
        p.y != PmlDir::Off || matches!(p.coord, PmlCoord::Spherical { thickness, .. } if thickness > 0.0)
    }) {
        return Err(format!(
            "the bloch study is periodic along y and cannot use a y-absorbing PML (domain {dom}); use x or z (or a cylindrical radial shell around y) for transverse radiation"
        ));
    }

    let mut matches = Vec::with_capacity(problem.periodic.len());
    let mut is_y_pair = Vec::with_capacity(problem.periodic.len());
    let mut period_y: Option<f64> = None;
    for p in &problem.periodic {
        let mt = match_vertices_mixed(mixed, p)?;
        let sn = (mt.shift[0] * mt.shift[0] + mt.shift[1] * mt.shift[1] + mt.shift[2] * mt.shift[2]).sqrt();
        if sn <= 0.0 {
            return Err("periodic pair has zero translation vector".into());
        }
        if mt.shift[1].abs() > 0.99 * sn {
            let ly = mt.shift[1].abs();
            if let Some(prev) = period_y {
                if (ly - prev).abs() > 1e-6 * prev.max(1e-30) {
                    return Err(format!("conflicting y-periodic pitches in bloch study ({prev:.6e} m vs {ly:.6e} m)"));
                }
            } else {
                period_y = Some(ly);
            }
            is_y_pair.push(true);
        } else {
            if mt.shift[1].abs() > 1e-6 * sn {
                return Err(
                    "transverse periodic pairs in the bloch study must have zero translation along the y propagation axis"
                        .into(),
                );
            }
            is_y_pair.push(false);
        }
        matches.push(mt);
    }
    let period_y = period_y.ok_or_else(|| {
        "the bloch study requires a periodic boundary condition along the y propagation axis".to_string()
    })?;

    let order = problem.order as u8;
    let prob_eff;
    let problem = if problem.materials.has_conductive_loss() {
        prob_eff = problem.with_conductive_loss_at(freq);
        &prob_eff
    } else {
        problem
    };
    let mats = MixedCellMaterials::from_problem(mixed, problem)?;
    let pml_table = EmPmlTable::from_mixed(mixed, &problem.materials, freq, true, false);
    if !pml_table.inactive_domains.is_empty() {
        return Err(format!(
            "pml domain(s) {:?} have no active absorbing directions (set x/y/z or coord='spherical'/'cylindrical')",
            pml_table.inactive_domains
        ));
    }
    let pml_cells = pml_table.pml_cells_mask();
    let has_pml = pml_table.has_any();

    let vkey = vertex_keys_mixed(mixed, &matches);
    let hc_dm = HpDofMap::with_vkey(mixed, HpSpace::HCurl, HpOrderSpec::uniform(mixed, order), vkey);
    let n = hc_dm.n_dofs;
    let nc = mixed.n_cells();
    let k0 = 2.0 * PI * freq / C0;
    let lambda0 = C0 / freq;

    let mut eps0_cells: Vec<C3> = (0..nc).map(|ci| *mats.eps_0.get_cell(&mixed.cell_labels, ci)).collect();
    for &(ci, z) in eps_overrides {
        eps0_cells[ci] = [[z, c(0.0, 0.0), c(0.0, 0.0)], [c(0.0, 0.0), z, c(0.0, 0.0)], [c(0.0, 0.0), c(0.0, 0.0), z]];
    }
    let mu_inv0_cells: Vec<C3> = (0..nc).map(|ci| *mats.mu_inv_0.get_cell(&mixed.cell_labels, ci)).collect();
    let (a0_full, a1_full, a2_full) = if has_pml {
        assemble_hcurl_3d_bloch(mixed, &hc_dm, k0, &pml_cells, 4, |ci, x| {
            let (e_t, m_t) = pml_table.eval_3d(ci, eps0_cells[ci], mu_inv0_cells[ci], x);
            (m_t, e_t)
        })
    } else {
        assemble_hcurl_3d_bloch(mixed, &hc_dm, k0, &pml_cells, 0, |ci, _x| (mu_inv0_cells[ci], eps0_cells[ci]))
    };

    let periodic_labels: Vec<i32> =
        problem.periodic.iter().flat_map(|p| p.source.iter().chain(p.dest.iter()).copied()).collect();
    let (sym_pec_facets, sym_pmc_facets) = symmetry_facet_flags_mixed(mixed, problem.symmetry)?;

    let mut fixed_set = BTreeSet::new();
    for f in 0..mixed.n_facets() {
        let label = mixed.facet_labels[f];
        let is_ext_pec = mixed.exterior_facets[f]
            && !periodic_labels.contains(&label)
            && (sym_pec_facets[f] || (!problem.pmc.contains(&label) && !sym_pmc_facets[f]));
        let is_int_pec = problem.pec.contains(&label);
        if is_ext_pec || is_int_pec {
            fixed_set.extend(hc_dm.facet_dofs(mixed, f));
        }
    }
    let fixed: Vec<usize> = fixed_set.into_iter().collect();

    let mut relations = Vec::new();
    for ((p, mt), &y_axis) in problem.periodic.iter().zip(&matches).zip(&is_y_pair) {
        let phase_eff = if y_axis { 0.0 } else { p.phase };
        relations.extend(hp_periodic_relations(mixed, &hc_dm, &mt.src_facets, &mt.map, phase_eff)?);
    }
    let red = Reduction::build(n, &relations, &fixed);
    let nred = red.n_reduced();
    if nred == 0 || n_modes >= 2 * nred {
        return Err("number of modes exceeds the reduced Bloch degree-of-freedom count".into());
    }

    let a0_red = congruence_fast(&red, &a0_full);
    let a1_red = congruence_fast(&red, &a1_full);
    let a2_red = congruence_fast(&red, &a2_full);
    drop((a0_full, a1_full, a2_full));

    let (lo, _) = mixed.bbox();
    let y_min = lo[1];
    let sigma = n_target + (brillouin_zone - 1) as f64 * (lambda0 / period_y);
    let asm = BlochAssembly {
        order: order as usize,
        n,
        nred,
        ned: Ned3::empty(order as usize),
        red,
        a0_red,
        a1_red,
        a2_red,
        freq,
        k0,
        lambda0,
        period_y,
        y_min,
        n_target,
        brillouin_zone,
        sigma,
        n_modes,
        mu_inv: mats.mu_inv_0,
        pml_cells,
        eps_phys_re: mats.eps_phys_re,
        d_omega_eps: mats.d_omega_eps,
        mur_phys: mats.mur_phys,
        is_non_symmetric: mats.is_non_symmetric,
    };
    Ok(BlochHpAssembly { hc_dm, asm })
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::mesh::cells::{CellMesh, CellType};
    use femcore::props::Periodic;

    fn rect_waveguide_mesh(ct: CellType, nx: usize, ny: usize, nz: usize, lx: f64, ly: f64, lz: f64) -> Mesh {
        let mut cm = CellMesh::<3>::new();
        let idx = |i: usize, j: usize, k: usize| -> u32 { ((k * (ny + 1) + j) * (nx + 1) + i) as u32 };
        for k in 0..=nz {
            for j in 0..=ny {
                for i in 0..=nx {
                    cm.points.push([
                        lx * (i as f64 / nx as f64),
                        ly * (j as f64 / ny as f64),
                        lz * (k as f64 / nz as f64),
                    ]);
                }
            }
        }
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let v = [
                        idx(i, j, k),
                        idx(i + 1, j, k),
                        idx(i + 1, j + 1, k),
                        idx(i, j + 1, k),
                        idx(i, j, k + 1),
                        idx(i + 1, j, k + 1),
                        idx(i + 1, j + 1, k + 1),
                        idx(i, j + 1, k + 1),
                    ];
                    match ct {
                        CellType::Hex => {
                            cm.push_cell(CellType::Hex, &v, 1);
                        }
                        CellType::Prism => {
                            cm.push_cell(CellType::Prism, &[v[0], v[1], v[2], v[4], v[5], v[6]], 1);
                            cm.push_cell(CellType::Prism, &[v[0], v[2], v[3], v[4], v[6], v[7]], 1);
                        }
                        CellType::Tet => {
                            cm.push_cell(CellType::Tet, &[v[0], v[1], v[2], v[6]], 1);
                            cm.push_cell(CellType::Tet, &[v[0], v[1], v[6], v[5]], 1);
                            cm.push_cell(CellType::Tet, &[v[0], v[5], v[6], v[4]], 1);
                            cm.push_cell(CellType::Tet, &[v[0], v[2], v[3], v[6]], 1);
                            cm.push_cell(CellType::Tet, &[v[0], v[3], v[7], v[6]], 1);
                            cm.push_cell(CellType::Tet, &[v[0], v[7], v[4], v[6]], 1);
                        }
                        _ => unreachable!("3D cell type required"),
                    }
                }
            }
        }
        let push_quad = |cm: &mut CellMesh<3>, a: u32, b: u32, c_: u32, d: u32, lbl: i32| {
            if ct == CellType::Tet || (ct == CellType::Prism && (lbl == 5 || lbl == 6)) {
                cm.push_facet(&[a, b, c_], lbl);
                cm.push_facet(&[a, c_, d], lbl);
            } else {
                cm.push_facet(&[a, b, c_, d], lbl);
            }
        };
        for k in 0..nz {
            for j in 0..ny {
                push_quad(&mut cm, idx(0, j, k), idx(0, j, k + 1), idx(0, j + 1, k + 1), idx(0, j + 1, k), 1);
                push_quad(&mut cm, idx(nx, j, k), idx(nx, j + 1, k), idx(nx, j + 1, k + 1), idx(nx, j, k + 1), 2);
            }
        }
        for k in 0..nz {
            for i in 0..nx {
                push_quad(&mut cm, idx(i, 0, k), idx(i + 1, 0, k), idx(i + 1, 0, k + 1), idx(i, 0, k + 1), 3);
                push_quad(&mut cm, idx(i, ny, k), idx(i, ny, k + 1), idx(i + 1, ny, k + 1), idx(i + 1, ny, k), 4);
            }
        }
        for j in 0..ny {
            for i in 0..nx {
                push_quad(&mut cm, idx(i, j, 0), idx(i, j + 1, 0), idx(i + 1, j + 1, 0), idx(i + 1, j, 0), 5);
                push_quad(&mut cm, idx(i, j, nz), idx(i + 1, j, nz), idx(i + 1, j + 1, nz), idx(i, j + 1, nz), 6);
            }
        }
        Mesh::D3(cm)
    }

    fn scalar_num(res: &SolveResult, name: &str) -> Option<f64> {
        res.scalars.iter().find(|(n, _)| n == name).and_then(|(_, v)| match v {
            Scalar::Num(x) => Some(*x),
            Scalar::Text(_) => None,
        })
    }

    #[test]
    fn pec_waveguide_te10_hex_prism_tet_and_p_convergence() {
        let a = 0.02286_f64;
        let b = 0.01016_f64;
        let ly = 0.010_f64;
        let freq = 10.0e9_f64;
        let eps_r = 2.25_f64;
        let nb_exact = (eps_r - (C0 / (2.0 * a * freq)).powi(2)).sqrt();
        let ng_exact = eps_r / nb_exact;

        for ct in [CellType::Hex, CellType::Prism, CellType::Tet] {
            let mesh = rect_waveguide_mesh(ct, 2, 1, 1, a, ly, b);
            let mixed = mesh.discretise_mixed().expect("discretise waveguide");
            for order in [3u8, 4u8] {
                let mut p = Problem::new(
                    Study::Bloch { freq, n_target: nb_exact * 0.99, n_modes: 1, brillouin_zone: 1 },
                    order as usize,
                );
                p.materials.domains.entry(1).or_default().insert("eps_r".into(), eps_r);
                p.periodic.push(Periodic { source: vec![3], dest: vec![4], phase: 0.0 });
                let res = solve_bloch_hp(&mesh, &mixed, &p).expect("solve_bloch_hp TE10");
                let hp = HpModalData::of(&res).expect("hp_modes attached");
                assert_eq!(hp.space, HpFieldSpace::HCurl);
                assert_eq!(hp.order, order);
                assert_eq!(hp.n_comp, 1);
                assert!(!hp.vkey.is_empty());
                assert_eq!(res.solutions.len(), 1);
                for f in &res.solutions[0].fields {
                    assert_eq!(f.sample_order, Some(2));
                }
                let nb_re = scalar_num(&res, "n_B re 1").unwrap();
                let nb_im = scalar_num(&res, "n_B im 1").unwrap();
                let ng = scalar_num(&res, "n_g 1").unwrap();
                let nb_err = (nb_re - nb_exact).abs() / nb_exact;
                let ng_err = (ng - ng_exact).abs() / ng_exact;
                eprintln!(
                    "{ct:?} nx=2 p={order}: n_B={nb_re:.12} (err={nb_err:.3e}), im={nb_im:.3e}, n_g={ng:.12} (err={ng_err:.3e})"
                );
                assert!(
                    nb_err < 5e-5 && nb_im.abs() < 1e-8 && ng_err < 5e-5,
                    "{ct:?} p={order}: n_B={nb_re:.12} (err={nb_err:.3e}), im={nb_im:.3e}, n_g={ng:.12} (err={ng_err:.3e})"
                );
            }
        }

        // Exponential p-convergence on a single-element Hex waveguide (nx=ny=nz=1, even modes p=3,4,6;
        // note sin(pi x / a) is even around x=a/2 so odd degree p=5 matches p=4).
        let mesh1 = rect_waveguide_mesh(CellType::Hex, 1, 1, 1, a, ly, b);
        let mixed1 = mesh1.discretise_mixed().expect("discretise single-hex waveguide");
        let mut errs = Vec::new();
        for order in [3u8, 4u8, 6u8] {
            let mut p = Problem::new(
                Study::Bloch { freq, n_target: nb_exact * 0.99, n_modes: 1, brillouin_zone: 1 },
                order as usize,
            );
            p.materials.domains.entry(1).or_default().insert("eps_r".into(), eps_r);
            p.periodic.push(Periodic { source: vec![3], dest: vec![4], phase: 0.0 });
            let res = solve_bloch_hp(&mesh1, &mixed1, &p).expect("solve_bloch_hp p-conv");
            let nb_re = scalar_num(&res, "n_B re 1").unwrap();
            let err = (nb_re - nb_exact).abs() / nb_exact;
            eprintln!("Hex nx=1 p={order}: n_B={nb_re:.12} (err={err:.3e})");
            errs.push(err);
        }
        assert!(
            errs[1] < errs[0] * 0.01 && errs[2] < errs[1] * 0.01 && errs[2] < 1e-8,
            "expected exponential TE10 p-convergence on single Hex (p=3,4,6), got errs={errs:?}"
        );
    }
}
