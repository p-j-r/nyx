// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Native 2D photonic-crystal Bloch band-structure solver (`Study::BlochBands`, `bloch_bands`,
//! P3-1 & P5-3) on `MixedDiscretisation` (`Tri` + `Quad`, straight and curved P1/P2 Lagrange).
//!
//! Solves the 2D `(x, z)` scalar Helmholtz eigenvalue problem with Floquet-Bloch periodicity
//! `(kx, kz)` and optional out-of-plane wavevector `ky` (eliminating thin-slab spurious modes):
//! * **TM** (`E_y` out-of-plane): `\nabla_\perp \cdot (\mu_r^{-1} \nabla_\perp E_y) - \mu_r^{-1} k_y^2 E_y + k_0^2 \varepsilon_{yy} E_y = 0`
//! * **TE** (`H_y` out-of-plane): `\nabla_\perp \cdot (\mathbf{\eta}_{2\times 2} \nabla_\perp H_y) - \eta_\perp k_y^2 H_y + k_0^2 \mu_r H_y = 0`
//!
//! Computes exact Hellmann-Feynman group velocity vectors `(vg_x, vg_z)` and detects complete
//! photonic band gaps across multi-point `k_path` sweeps.

use crate::mixed_ops::{mixed_output_space, sample_mixed_cell_nodes, MixedCellMaterials};
use crate::modes::C0;
use crate::problem::{symmetry_facet_flags_mixed, BlochKPoint, Problem, Study};
use femcore::fem_mixed::{
    assemble_laplace_tensor_and_mass_mixed, assemble_mass_mixed, lagrange_shape_into, quad_rule_mixed,
    IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap,
};
use femcore::fields::{node_average_mixed, CellFields};
use femcore::linalg::csr::{c, CCsr, RCsr, C};
use femcore::linalg::direct::Definiteness;
use femcore::linalg::driver::{eigs_near, EigenOptions};
use femcore::linalg::problem::Symmetry as EigSymmetry;
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::periodic::{congruence, phase_factor, Reduction};
use femcore::props::Periodic;
use nyx_physics::{cell_fields_of_with_order, Field, FieldFrame, Mesh, Scalar, Solution, SolveResult};
use std::collections::{BTreeSet, HashMap};
use std::f64::consts::PI;
use std::time::Instant;

struct PeriodicPair2d {
    shift: [f64; 2],
    base_phase: f64,
    src_verts: Vec<u32>,
    map: HashMap<u32, u32>,
    edge_pairs: Vec<(usize, usize)>,
}

fn match_periodic_2d_mixed(mixed: &MixedDiscretisation, p: &Periodic) -> Result<PeriodicPair2d, String> {
    let group = |labels: &[i32]| -> (Vec<usize>, Vec<u32>) {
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
    let (src_facets, sv) = group(&p.source);
    let (_, dv) = group(&p.dest);
    if sv.is_empty() || dv.is_empty() {
        return Err("bloch_bands: a periodic pair needs valid boundary labels on both source and dest".into());
    }
    if sv.len() != dv.len() {
        return Err(format!(
            "bloch_bands: periodic boundaries have different numbers of vertices ({} vs {})",
            sv.len(),
            dv.len()
        ));
    }
    let centroid = |vs: &[u32]| -> [f64; 2] {
        let mut c0 = [0.0; 2];
        for &v in vs {
            let pt = mixed.point(v as usize);
            c0[0] += pt[0] / vs.len() as f64;
            c0[1] += pt[1] / vs.len() as f64;
        }
        c0
    };
    let (cs, cd) = (centroid(&sv), centroid(&dv));
    let shift = [cd[0] - cs[0], cd[1] - cs[1]];

    let (lo, hi) = mixed.bbox();
    let extent = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(1e-300);
    let mut min_edge = f64::INFINITY;
    for &fc in &src_facets {
        let fv = mixed.facet(fc);
        if fv.len() >= 2 {
            let pa = mixed.point(fv[0] as usize);
            let pb = mixed.point(fv[1] as usize);
            let len = (pa[0] - pb[0]).hypot(pa[1] - pb[1]);
            if len > 0.0 && len.is_finite() {
                min_edge = min_edge.min(len);
            }
        }
    }
    let tol =
        if min_edge.is_finite() { (1e-6 * extent).min(0.25 * min_edge).max(1e-12 * extent) } else { 1e-6 * extent };

    let mut map = HashMap::with_capacity(sv.len());
    let mut used = BTreeSet::new();
    for &s in &sv {
        let ps = mixed.point(s as usize);
        let target = [ps[0] + shift[0], ps[1] + shift[1]];
        let mut best: Option<(u32, f64)> = None;
        for &d in &dv {
            let pd = mixed.point(d as usize);
            let dist = (pd[0] - target[0]).hypot(pd[1] - target[1]);
            if dist <= tol && best.is_none_or(|(_, bd)| dist < bd) {
                best = Some((d, dist));
            }
        }
        match best {
            Some((t, _)) if used.insert(t) => {
                map.insert(s, t);
            }
            _ => {
                return Err(format!(
                    "bloch_bands: periodic vertex {s} has no matching destination partner within tolerance"
                ));
            }
        }
    }

    let mut edge_pairs = Vec::new();
    let mut done_edges = BTreeSet::new();
    for &fc in &src_facets {
        let fv = mixed.facet(fc);
        if fv.len() < 2 {
            continue;
        }
        let (a, b) = (fv[0], fv[1]);
        let key = (a.min(b), a.max(b));
        if !done_edges.insert(key) {
            continue;
        }
        let es = mixed
            .edge_index(a, b)
            .ok_or_else(|| "bloch_bands: periodic source edge missing from MixedDiscretisation".to_string())?;
        let et = mixed
            .edge_index(map[&a], map[&b])
            .ok_or_else(|| "bloch_bands: periodic destination edge missing from MixedDiscretisation".to_string())?;
        edge_pairs.push((es, et));
    }

    Ok(PeriodicPair2d { shift, base_phase: p.phase, src_verts: sv, map, edge_pairs })
}

fn build_bloch_relations_2d(
    pairs: &[PeriodicPair2d],
    dof_map: &MixedLagrangeDofMap,
    kx: f64,
    kz: f64,
    add_base_phase: bool,
) -> Vec<(usize, usize, C)> {
    let mut out = Vec::new();
    let nv = dof_map.n_vertices;
    for pair in pairs {
        let phase = kx * pair.shift[0] + kz * pair.shift[1] + if add_base_phase { pair.base_phase } else { 0.0 };
        let f = phase_factor(phase);
        for &s in &pair.src_verts {
            let t = pair.map[&s];
            out.push((t as usize, s as usize, f));
        }
        if dof_map.space != LagrangeSpace::Order1 {
            for &(es, et) in &pair.edge_pairs {
                out.push((nv + et, nv + es, f));
            }
        }
    }
    out
}

fn hellmann_feynman_vg(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    k_tensor: &[[[f64; 3]; 3]],
    m_coeff: &[f64],
    u_full: &[C],
    omega: f64,
) -> [f64; 2] {
    if omega <= 1e-30 {
        return [0.0, 0.0];
    }
    let deg = 2 * dof_map.space.order() + 2;
    let mut vals = Vec::new();
    let mut dxi = Vec::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut num = [0.0_f64; 2];
    let mut den = 0.0_f64;
    for ci in 0..mixed.n_cells() {
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let qdeg = if iso.curved { deg.max(6) } else { deg };
        let rule = quad_rule_mixed(ct, qdeg);
        let cdofs = dof_map.cell_dofs(ci);
        let kt = &k_tensor[ci];
        let mc = m_coeff[ci];
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jac = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, dof_map.space, xi, &mut vals, &mut dxi);
            let mut u = c(0.0, 0.0);
            let mut gx = c(0.0, 0.0);
            let mut gz = c(0.0, 0.0);
            for (a, &gd) in cdofs.iter().enumerate() {
                let coef = u_full[gd];
                let grad = jac.map_grad(dxi[a]);
                u += coef * vals[a];
                gx += coef * grad[0];
                gz += coef * grad[1];
            }
            let kx_u = c(kt[0][0], 0.0) * gx + c(kt[0][1], 0.0) * gz;
            let kz_u = c(kt[1][0], 0.0) * gx + c(kt[1][1], 0.0) * gz;
            let dw = wq * jac.det.abs();
            num[0] -= dw * (u.conj() * kx_u).im;
            num[1] -= dw * (u.conj() * kz_u).im;
            den += dw * mc * u.norm_sqr();
        }
    }
    if den <= 1e-300 {
        return [0.0, 0.0];
    }
    let scale = (C0 * C0) / (omega * den);
    [scale * num[0], scale * num[1]]
}

#[allow(clippy::too_many_arguments)]
fn build_bloch_band_solution(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    mats: &MixedCellMaterials,
    is_te: bool,
    order: usize,
    u_full: &[C],
    freq_hz: f64,
    label: String,
) -> Solution {
    let out_space = mixed_output_space(order);
    let mut vals = Vec::new();
    let mut dxi = Vec::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let omega = 2.0 * PI * freq_hz.abs();

    let (_, sampled) = sample_mixed_cell_nodes(mixed, out_space, [c(f64::NAN, f64::NAN); 3], |mc, iso, refs, dst| {
        let cdofs = dof_map.cell_dofs(mc);
        let er = mats.eps_phys_re.get_cell(&mixed.cell_labels, mc);
        for (loc_i, xi) in refs.iter().enumerate() {
            let jac = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(iso.cell_type, dof_map.space, xi, &mut vals, &mut dxi);
            let mut u = c(0.0, 0.0);
            let mut gx = c(0.0, 0.0);
            let mut gz = c(0.0, 0.0);
            for (a, &gd) in cdofs.iter().enumerate() {
                let cf = u_full[gd];
                u += cf * vals[a];
                if is_te {
                    let grad = jac.map_grad(dxi[a]);
                    gx += cf * grad[0];
                    gz += cf * grad[1];
                }
            }
            dst[loc_i] = if !is_te {
                [c(0.0, 0.0), u, c(0.0, 0.0)]
            } else if omega > 1e-12 {
                let det_xz = (er[0][0] * er[2][2] - er[0][2] * er[2][0]).max(1e-30);
                let ex_d = -gz;
                let ez_d = gx;
                let ex = (c(er[2][2], 0.0) * ex_d - c(er[0][2], 0.0) * ez_d) * c(0.0, 1.0 / (omega * det_xz));
                let ez = (-c(er[2][0], 0.0) * ex_d + c(er[0][0], 0.0) * ez_d) * c(0.0, 1.0 / (omega * det_xz));
                [ex, u, ez]
            } else {
                [c(0.0, 0.0), u, c(0.0, 0.0)]
            };
        }
    });

    let big = sampled.iter().flat_map(|v| v.iter()).copied().filter(|z| z.is_finite()).fold(c(0.0, 0.0), |m, z| {
        if z.norm() > m.norm() {
            z
        } else {
            m
        }
    });
    let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
    let mag: Vec<f64> = sampled
        .iter()
        .map(|v| if v[1].is_finite() { (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt() } else { f64::NAN })
        .collect();
    let max_m = mag.iter().copied().filter(|x| x.is_finite()).fold(0.0_f64, f64::max).max(1e-300);
    let s = 1.0 / max_m;
    let avg = |raw: Vec<f64>| {
        let sc: Vec<f64> = raw.iter().map(|&x| if x.is_finite() { x * s } else { f64::NAN }).collect();
        node_average_mixed(mixed, &sc, 1, out_space)
    };
    let re_comp = |k: usize| -> Vec<f64> {
        sampled.iter().map(|v| if v[k].is_finite() { (v[k] * rot).re } else { f64::NAN }).collect()
    };
    let fields = vec![
        Field::scalar("|E|", "a.u.", avg(mag)),
        Field::scalar("Re Ex", "a.u.", avg(re_comp(0))),
        Field::scalar("Re Ey", "a.u.", avg(re_comp(1))),
        Field::scalar("Re Ez", "a.u.", avg(re_comp(2))),
    ];
    let mut cells = CellFields::new_mixed(mixed, order);
    for (k, name) in ["Ex", "Ey", "Ez"].iter().enumerate() {
        let comp: Vec<C> =
            sampled.iter().map(|v| if v[k].is_finite() { v[k] * rot * s } else { c(f64::NAN, f64::NAN) }).collect();
        cells.push_complex(*name, "a.u.", comp.iter().map(|z| z.re).collect(), comp.iter().map(|z| z.im).collect());
    }
    let so = (order != 2).then_some(2);
    Solution {
        label,
        fields,
        cell_fields: cell_fields_of_with_order(&cells, so),
        value: Some(freq_hz),
        eigenvalue: Some([freq_hz, 0.0]),
    }
}

/// Parses a `k_path` parameter string (JSON array of `[kx, kz]`, `[kx, kz, label]`, or objects
/// `{"kx": ..., "kz": ..., "label": ...}`) into [`BlochKPoint`] entries.
pub fn parse_bloch_k_path(raw: &str) -> Result<Vec<BlochKPoint>, String> {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return Ok(Vec::new());
    }
    let v: serde_json::Value =
        serde_json::from_str(trimmed).map_err(|e| format!("bloch_bands: invalid k_path JSON: {e}"))?;
    let arr =
        v.as_array().ok_or_else(|| "bloch_bands: 'k_path' must be a JSON array of [kx, kz] points".to_string())?;
    let mut out = Vec::with_capacity(arr.len());
    for (idx, item) in arr.iter().enumerate() {
        if let Some(a) = item.as_array() {
            if a.len() < 2 || a.len() > 3 {
                return Err(format!(
                    "bloch_bands: k_path[{idx}] must have 2 or 3 entries ([kx, kz] or [kx, kz, label])"
                ));
            }
            let kx = a[0].as_f64().ok_or_else(|| format!("bloch_bands: k_path[{idx}][0] must be a finite number"))?;
            let kz = a[1].as_f64().ok_or_else(|| format!("bloch_bands: k_path[{idx}][1] must be a finite number"))?;
            let label = if a.len() == 3 {
                Some(a[2].as_str().ok_or_else(|| format!("bloch_bands: k_path[{idx}][2] must be a string"))?.into())
            } else {
                None
            };
            if !kx.is_finite() || !kz.is_finite() {
                return Err(format!("bloch_bands: k_path[{idx}] coordinates must be finite"));
            }
            out.push(BlochKPoint { kx, kz, label });
        } else if let Some(obj) = item.as_object() {
            let kx = obj
                .get("kx")
                .and_then(|x| x.as_f64())
                .ok_or_else(|| format!("bloch_bands: k_path[{idx}] object requires finite 'kx'"))?;
            let kz = obj
                .get("kz")
                .and_then(|x| x.as_f64())
                .ok_or_else(|| format!("bloch_bands: k_path[{idx}] object requires finite 'kz'"))?;
            let label = obj.get("label").and_then(|x| x.as_str()).map(str::to_string);
            if !kx.is_finite() || !kz.is_finite() {
                return Err(format!("bloch_bands: k_path[{idx}] coordinates must be finite"));
            }
            out.push(BlochKPoint { kx, kz, label });
        } else {
            return Err(format!("bloch_bands: k_path[{idx}] must be [kx, kz] or {{\"kx\", \"kz\"}}"));
        }
    }
    Ok(out)
}

/// Solves a 2D `Study::BlochBands` photonic-crystal band structure problem natively on `MixedDiscretisation`.
pub fn solve_bloch_bands_mixed(
    _mesh: &Mesh,
    mixed: &MixedDiscretisation,
    problem: &Problem,
) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    if mixed.dim != 2 {
        return Err("the bloch_bands study requires a 2D cross-section mesh".into());
    }
    if problem.order != 1 && problem.order != 2 {
        return Err("element order must be 1 or 2".into());
    }
    let Study::BlochBands(ref spec) = problem.study else {
        return Err("solve_bloch_bands_mixed requires Study::BlochBands".into());
    };
    if spec.n_modes < 1 {
        return Err("bloch_bands: at least one mode is required".into());
    }
    let is_te = match spec.polarization.as_str() {
        "tm" => false,
        "te" => true,
        other => return Err(format!("bloch_bands: unknown polarization '{other}' (expected 'tm' or 'te')")),
    };

    let space = if problem.order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Tensor };
    let dof_map = MixedLagrangeDofMap::new(mixed, space);
    let mats = MixedCellMaterials::from_problem(mixed, problem)?;
    let nc = mixed.n_cells();
    let mut k_tensor = Vec::with_capacity(nc);
    let mut k_ky_coeff = Vec::with_capacity(nc);
    let mut m_coeff = Vec::with_capacity(nc);
    for mc in 0..nc {
        let er = mats.eps_phys_re.get_cell(&mixed.cell_labels, mc);
        let mur = *mats.mur_phys.get_cell(&mixed.cell_labels, mc);
        if is_te {
            let det_xz = er[0][0] * er[2][2] - er[0][2] * er[2][0];
            if det_xz.abs() <= 1e-30 {
                return Err("bloch_bands TE: singular in-plane permittivity tensor".into());
            }
            let inv_det = 1.0 / det_xz;
            let kxx = er[0][0] * inv_det;
            let kzz = er[2][2] * inv_det;
            let kxz = er[0][2] * inv_det;
            k_tensor.push([[kxx, kxz, 0.0], [kxz, kzz, 0.0], [0.0, 0.0, 0.0]]);
            k_ky_coeff.push(0.5 * (kxx + kzz));
            m_coeff.push(mur);
        } else {
            let inv_mu = 1.0 / mur;
            k_tensor.push([[inv_mu, 0.0, 0.0], [0.0, inv_mu, 0.0], [0.0, 0.0, 0.0]]);
            k_ky_coeff.push(inv_mu);
            m_coeff.push(er[1][1]);
        }
    }

    let (k_grad, mut m_real) = assemble_laplace_tensor_and_mass_mixed(mixed, &dof_map, &k_tensor, &m_coeff);
    let mut k_real: RCsr = k_grad;
    if spec.ky.abs() > 0.0 {
        let m_ky = assemble_mass_mixed(mixed, &dof_map, &k_ky_coeff);
        k_real = k_real.add_scaled(&m_ky, spec.ky * spec.ky);
    }
    let k_c = k_real.to_complex();
    let m_c = m_real.to_complex();
    // Free real mass copy promptly.
    m_real = RCsr::zeros(0, 0);
    let _ = m_real;

    let mut periodic_labels = BTreeSet::new();
    let mut p_pairs = Vec::with_capacity(problem.periodic.len());
    for p in &problem.periodic {
        for &l in p.source.iter().chain(&p.dest) {
            periodic_labels.insert(l);
        }
        p_pairs.push(match_periodic_2d_mixed(mixed, p)?);
    }

    let (sym_pec, sym_pmc) = symmetry_facet_flags_mixed(mixed, problem.symmetry)?;
    let mut fixed = Vec::new();
    let nv = dof_map.n_vertices;
    for f in 0..mixed.n_facets() {
        let lbl = mixed.facet_labels[f];
        if periodic_labels.contains(&lbl) {
            continue;
        }
        let is_fixed = if is_te {
            problem.pmc.contains(&lbl) || sym_pmc[f]
        } else {
            problem.pec.contains(&lbl)
                || sym_pec[f]
                || (mixed.exterior_facets[f] && !problem.pmc.contains(&lbl) && !sym_pmc[f])
        };
        if is_fixed {
            let fv = mixed.facet(f);
            for &v in fv {
                fixed.push(v as usize);
            }
            if dof_map.space != LagrangeSpace::Order1 && fv.len() >= 2 {
                if let Some(eid) = mixed.edge_index(fv[0], fv[1]) {
                    fixed.push(nv + eid);
                }
            }
        }
    }
    fixed.sort_unstable();
    fixed.dedup();

    let (lo, hi) = mixed.bbox();
    let extent = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(1e-12);
    let has_path = !spec.k_path.is_empty();
    let sweep_points: Vec<BlochKPoint> =
        if has_path { spec.k_path.clone() } else { vec![BlochKPoint { kx: spec.kx, kz: spec.kz, label: None }] };

    let sigma_val = if spec.f_search > 0.0 {
        let k0 = 2.0 * PI * spec.f_search / C0;
        k0 * k0
    } else {
        -0.01 * (2.0 * PI / extent).powi(2)
    };
    let eig_opts = EigenOptions { tol: 1e-10, ..EigenOptions::default() };

    let mut all_freqs: Vec<Vec<f64>> = Vec::with_capacity(sweep_points.len());
    let mut all_vgs: Vec<Vec<[f64; 2]>> = Vec::with_capacity(sweep_points.len());
    let mut last_solutions = Vec::new();
    let mut last_nred = 0usize;
    let mut all_converged = true;
    let mut max_residual = 0.0_f64;
    let mut last_restarts = 0usize;
    let mut last_residuals = Vec::new();

    for (kp_idx, kp) in sweep_points.iter().enumerate() {
        let rels = build_bloch_relations_2d(&p_pairs, &dof_map, kp.kx, kp.kz, !has_path);
        let red = Reduction::build(dof_map.n_dofs, &rels, &fixed);
        let nred = red.n_reduced();
        last_nred = nred;
        if spec.n_modes >= nred {
            return Err(format!("bloch_bands: requested {} modes but only {nred} free DOFs exist", spec.n_modes));
        }
        let pmat = red.prolong();
        let k_red: CCsr = congruence(&pmat, &k_c);
        let m_red: CCsr = congruence(&pmat, &m_c);
        let pairs = eigs_near(
            &k_red,
            &m_red,
            c(sigma_val, 0.0),
            spec.n_modes,
            EigSymmetry::Hermitian,
            Definiteness::General,
            &eig_opts,
            None,
        )?;
        all_converged &= pairs.converged;
        last_restarts = last_restarts.max(pairs.restarts);

        let mut bands: Vec<(f64, usize, f64)> = pairs
            .values
            .iter()
            .enumerate()
            .map(|(idx, lam)| {
                let f_hz = lam.re.max(0.0).sqrt() * (C0 / (2.0 * PI));
                let res_i = pairs.residuals.get(idx).copied().unwrap_or(0.0);
                (f_hz, idx, res_i)
            })
            .collect();
        bands.sort_by(|a, b| a.0.total_cmp(&b.0));

        let mut k_freqs = Vec::with_capacity(bands.len());
        let mut k_vgs = Vec::with_capacity(bands.len());
        let is_last = kp_idx + 1 == sweep_points.len();
        if is_last {
            last_solutions.clear();
            last_residuals.clear();
        }
        for (band_i, &(f_hz, vec_i, res_i)) in bands.iter().enumerate() {
            max_residual = max_residual.max(res_i);
            let u_full = red.expand(&pairs.vectors[vec_i]);
            let vg = hellmann_feynman_vg(mixed, &dof_map, &k_tensor, &m_coeff, &u_full, 2.0 * PI * f_hz);
            k_freqs.push(f_hz);
            k_vgs.push(vg);
            if is_last {
                let lbl = format!("band {}: {:.6} THz", band_i + 1, f_hz / 1e12);
                last_solutions.push(build_bloch_band_solution(
                    mixed,
                    &dof_map,
                    &mats,
                    is_te,
                    problem.order,
                    &u_full,
                    f_hz,
                    lbl,
                ));
                last_residuals.push(res_i);
            }
        }
        all_freqs.push(k_freqs);
        all_vgs.push(k_vgs);
    }

    let mut band_gaps = Vec::new();
    let n_bands_out = all_freqs.iter().map(Vec::len).min().unwrap_or(0);
    if has_path && sweep_points.len() >= 2 && n_bands_out >= 2 {
        for b in 0..(n_bands_out - 1) {
            let f_bot = all_freqs.iter().map(|fk| fk[b]).fold(0.0_f64, f64::max);
            let f_top = all_freqs.iter().map(|fk| fk[b + 1]).fold(f64::INFINITY, f64::min);
            if f_top > f_bot && f_bot.is_finite() && f_top.is_finite() {
                let mid = 0.5 * (f_bot + f_top);
                band_gaps.push(serde_json::json!({
                    "lower_band": b + 1,
                    "upper_band": b + 2,
                    "f_min_hz": f_bot,
                    "f_max_hz": f_top,
                    "mid_hz": mid,
                    "gap_ratio": (f_top - f_bot) / mid.max(1e-30),
                }));
            }
        }
    }

    let mut scalars = Vec::new();
    let mut mode_scalars = Vec::new();
    if let (Some(f_last), Some(vg_last)) = (all_freqs.last(), all_vgs.last()) {
        for (j, (&f_hz, &vg)) in f_last.iter().zip(vg_last).enumerate() {
            let bn = j + 1;
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "f",
                "Hz",
                format!("f{bn} (Hz)"),
                Scalar::Num(f_hz),
            );
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "vg_x",
                "m/s",
                format!("vg_x {bn} (m/s)"),
                Scalar::Num(vg[0]),
            );
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "vg_z",
                "m/s",
                format!("vg_z {bn} (m/s)"),
                Scalar::Num(vg[1]),
            );
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "|vg|",
                "m/s",
                format!("|vg| {bn} (m/s)"),
                Scalar::Num(vg[0].hypot(vg[1])),
            );
        }
    }

    let kp_json: Vec<serde_json::Value> =
        sweep_points.iter().map(|kp| serde_json::json!({ "kx": kp.kx, "kz": kp.kz, "label": kp.label })).collect();
    let band_json = serde_json::json!({
        "polarization": spec.polarization,
        "ky": spec.ky,
        "k_points": kp_json,
        "freqs_hz": all_freqs,
        "v_g_m_s": all_vgs,
        "band_gaps": band_gaps,
    });
    scalars.push(("band_structure".into(), Scalar::Text(band_json.to_string())));
    scalars.push(("band_gaps_count".into(), Scalar::Num(band_gaps.len() as f64)));
    scalars.push(("kx".into(), Scalar::Num(sweep_points.last().map_or(spec.kx, |k| k.kx))));
    scalars.push(("kz".into(), Scalar::Num(sweep_points.last().map_or(spec.kz, |k| k.kz))));
    scalars.push(("ky".into(), Scalar::Num(spec.ky)));
    scalars.push(FieldFrame { lateral: 0, normal: 2, propagation: 1, left_handed: true, outside: Vec::new() }.scalar());

    let mut diag = crate::diag::EmsDiag::new("hermitian_shift_invert");
    diag.record_mode_residuals("hermitian_shift_invert", last_residuals, all_converged, Some(last_restarts));
    if n_bands_out < spec.n_modes {
        let msg = format!("requested {} bloch_bands mode(s) per k-point, found at least {n_bands_out}", spec.n_modes);
        diag.push_warning("fewer_modes_found", nyx_physics::DiagnosticSeverity::Warning, &msg);
    }
    let (diagnostics, error_budget) = diag.finish();

    let log = vec![format!(
        "2D Bloch bands ({}, order {}, {} dofs -> {last_nred} reduced, {} k-point(s), ky = {:.3e}, max residual {max_residual:.2e})",
        spec.polarization.to_uppercase(),
        problem.order,
        dof_map.n_dofs,
        sweep_points.len(),
        spec.ky,
    )];

    Ok(SolveResult {
        physics: "ems".into(),
        study: "bloch_bands".into(),
        order: problem.order as u8,
        dim: 2,
        solutions: last_solutions,
        scalars,
        mode_scalars,
        log,
        seconds: t0.elapsed().as_secs_f64(),
        dofs: dof_map.n_dofs,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::BlochBandsSpec;
    use femcore::testkit::rect;

    #[test]
    fn bloch_bands_2d_empty_lattice_tm_and_te_match_exact_dispersion() {
        let a = 1.0e-6;
        let sm = rect(a, a, 6, 6);
        let mesh = Mesh::from_solver_mesh(&sm).unwrap();
        let mixed = MixedDiscretisation::from_simplex_mesh(&sm).unwrap();
        // rect labels: 1 x=0, 2 z=0, 3 z=a, 4 x=a
        let make_prob = |pol: &str, kx: f64, kz: f64, ky: f64| -> Problem {
            let mut p = Problem::new(
                Study::BlochBands(BlochBandsSpec {
                    polarization: pol.into(),
                    kx,
                    kz,
                    ky,
                    n_modes: 3,
                    f_search: 0.0,
                    k_path: Vec::new(),
                }),
                2,
            );
            p.materials.set(1, "eps_r", 1.0);
            p.periodic = vec![
                Periodic { source: vec![1], dest: vec![4], phase: 0.0 },
                Periodic { source: vec![2], dest: vec![3], phase: 0.0 },
            ];
            p
        };

        // Oblique point (kx, kz) = (0.3 * 2pi/a, 0.1 * 2pi/a) in vacuum:
        // Lowest exact eigenvalue: f = (c0 / (2 pi)) * sqrt(kx^2 + kz^2 + ky^2), vg = c0^2 k / omega.
        let (kx, kz, ky) = (0.3 * 2.0 * PI / a, 0.1 * 2.0 * PI / a, 0.2 * 2.0 * PI / a);
        let k_tot = (kx * kx + kz * kz + ky * ky).sqrt();
        let f_exact = C0 * k_tot / (2.0 * PI);
        let vg_exact = [C0 * kx / k_tot, C0 * kz / k_tot];

        for pol in ["tm", "te"] {
            let res = solve_bloch_bands_mixed(&mesh, &mixed, &make_prob(pol, kx, kz, ky)).unwrap();
            let f0 = res.solutions[0].value.unwrap();
            let rel = (f0 - f_exact).abs() / f_exact;
            assert!(rel < 1e-4, "{pol}: got f0={f0:.6e} vs exact {f_exact:.6e} (rel={rel:.2e})");
            let vgx = res.scalar("vg_x 1 (m/s)").unwrap();
            let vgz = res.scalar("vg_z 1 (m/s)").unwrap();
            assert!((vgx - vg_exact[0]).abs() / C0 < 1e-3, "{pol}: vgx={vgx:.4e} vs {:.4e}", vg_exact[0]);
            assert!((vgz - vg_exact[1]).abs() / C0 < 1e-3, "{pol}: vgz={vgz:.4e} vs {:.4e}", vg_exact[1]);
        }
    }
}
