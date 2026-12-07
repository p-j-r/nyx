// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Integration and closed-form verification tests for PR 2 `nyx-sms` capabilities:
//! - `G5-1`: Generalized plane strain (`plane = "generalized"`) on Cu-in-Si TSV thermoelastic closed form
//! - `G4-1`: `rigid_body_removal` on free 2D/3D Stoney wafers & mixed Quad meshes (and partial BCs)
//! - `O4-1`: `axisymmetric_static` on Lamé thick-walled cylinder, on-axis solid disk, & thermal expansion (simplex & mixed)
//! - `O4-2`: Spatially varying expression `"load"` tractions in `(x, y, z, r)` (Boussinesq Gaussian half-space, 2D beam, 3D block, & invalid rejection)
//! - `H3-5`: `prestress` on `axisymmetric_eigenfrequency` + `ignored_residual_stress` warning suppression
//! - `O4-3`: Elastic vs geometric energy shares & Gonzalez-Saulson dilution factor on prestressed modal solves (`eigenfrequency`, `modes`, `axisymmetric_eigenfrequency`)
//! - `H2-4` / `H1-1` / `H1-2`: Modal directional polarization shares, waveguide `x variation share`, and vertical mid-plane `parity`

use femcore::fem::{geometry, RefElement};
use femcore::material::{Anisotropy, Tensor};
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::mesh::SimplexMesh;
use femcore::meshing::geomdrive::{evaluate, mesh_geom_2d, GeomMeshOpts};
use geom::model::Model;
use geom::select::Selector;
use nyx_physics::{
    BcSpec, Ctx, DiagnosticSeverity, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec, PropValue, Scalar,
    SolveResult,
};
use nyx_sms::{run, Bc, BcKind, Plane, Problem, Sms, Study, SymmetryParity};
use serde_json::json;
use std::collections::BTreeMap;
use std::f64::consts::PI;

struct MapResolver {
    domains: BTreeMap<String, Vec<i32>>,
    boundaries: BTreeMap<String, Vec<i32>>,
}

impl MapResolver {
    fn new(doms: &[(&str, &[i32])], bnds: &[(&str, &[i32])]) -> Self {
        Self {
            domains: doms.iter().map(|&(k, v)| (k.to_string(), v.to_vec())).collect(),
            boundaries: bnds.iter().map(|&(k, v)| (k.to_string(), v.to_vec())).collect(),
        }
    }
}

impl LabelResolver for MapResolver {
    fn domains(&self, name: &str) -> Result<Vec<i32>, nyx_physics::Error> {
        self.domains.get(name).cloned().ok_or_else(|| nyx_physics::Error::invalid(format!("unknown domain '{name}'")))
    }

    fn boundaries(&self, name: &str) -> Result<Vec<i32>, nyx_physics::Error> {
        self.boundaries
            .get(name)
            .cloned()
            .ok_or_else(|| nyx_physics::Error::invalid(format!("unknown boundary '{name}'")))
    }
}

fn scalar_num(res: &SolveResult, key: &str) -> f64 {
    match res.scalars.iter().find(|(k, _)| k == key).map(|(_, v)| v) {
        Some(Scalar::Num(v)) => *v,
        other => panic!("expected numeric scalar '{key}', got {other:?}"),
    }
}

fn scalar_text<'a>(res: &'a SolveResult, key: &str) -> &'a str {
    match res.scalars.iter().find(|(k, _)| k == key).map(|(_, v)| v) {
        Some(Scalar::Text(s)) => s.as_str(),
        other => panic!("expected text scalar '{key}', got {other:?}"),
    }
}

fn assert_mode_scalar_meta(res: &SolveResult, base: &str, mode_idx: usize, unit: &str) {
    assert!(
        res.mode_scalars.iter().any(|m| {
            m.base == base
                && m.mode_index == Some(mode_idx)
                && m.unit == unit
                && m.name == format!("{base} {}", mode_idx + 1)
        }),
        "missing ModeScalarMeta for '{base} {}' (unit='{unit}')",
        mode_idx + 1
    );
}

fn has_warning(res: &SolveResult, code: &str) -> bool {
    res.diagnostics
        .as_ref()
        .is_some_and(|d| d.warnings.iter().any(|w| w.code == code && w.severity == DiagnosticSeverity::Warning))
}

fn rect_shift(x0: f64, z0: f64, lx: f64, lz: f64, nx: usize, nz: usize) -> SimplexMesh {
    let mut m = femcore::testkit::rect(lx, lz, nx, nz);
    for p in m.points.as_chunks_mut::<2>().0 {
        p[0] += x0;
        p[1] += z0;
    }
    m
}

fn quad_bilayer(lx: f64, h_s: f64, h_f: f64, nx: usize, nzs: usize, nzf: usize) -> Mesh {
    let nz = nzs + nzf;
    let mut cm = CellMesh::<2>::new();
    let vid = |i: usize, j: usize| (j * (nx + 1) + i) as u32;
    for j in 0..=nz {
        let z = if j <= nzs { h_s * (j as f64) / (nzs as f64) } else { h_s + h_f * ((j - nzs) as f64) / (nzf as f64) };
        for i in 0..=nx {
            cm.points.push([lx * (i as f64) / (nx as f64), z]);
        }
    }
    for j in 0..nz {
        let dom = if j < nzs { 1 } else { 2 };
        for i in 0..nx {
            cm.push_cell(CellType::Quad, &[vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)], dom);
        }
    }
    for j in 0..nz {
        cm.push_facet(&[vid(0, j), vid(0, j + 1)], 1);
        cm.push_facet(&[vid(nx, j), vid(nx, j + 1)], 4);
    }
    for i in 0..nx {
        cm.push_facet(&[vid(i, 0), vid(i + 1, 0)], 2);
        cm.push_facet(&[vid(i, nz), vid(i + 1, nz)], 3);
    }
    Mesh::D2(cm)
}

fn iso_props(e: f64, nu: f64, rho: Option<f64>, alpha: Option<f64>) -> MaterialAssign {
    let mut map: BTreeMap<String, PropValue> =
        [("E".to_string(), PropValue::Scalar(e)), ("nu".to_string(), PropValue::Scalar(nu))].into();
    if let Some(r) = rho {
        map.insert("rho".to_string(), PropValue::Scalar(r));
    }
    if let Some(a) = alpha {
        map.insert("alpha".to_string(), PropValue::Scalar(a));
    }
    MaterialAssign::PropsTensor(map)
}

/// Evaluates L2 area/volume integrals of `u` and `(x - x_c) x u` over a 2D/3D `SimplexMesh`
/// using the P2 nodal solution fields (`ux`, `[uy,] uz`). Returns `(centroid, max_u, |int u dV|, |int (x-xc) x u dV|)`.
fn rigid_body_moment_check_simplex(mesh: &SimplexMesh, order: usize, sol: &nyx_physics::Solution) -> (f64, f64, f64) {
    let d = mesh.dim;
    let n1 = mesh.n_dofs(order);
    let deg = (order + 2).max(4);
    let re = RefElement::new(d, order, deg);
    let geo = geometry(mesh);
    let mut u_comp: Vec<Vec<f64>> = Vec::with_capacity(d);
    u_comp.push(sol.flat("ux").unwrap());
    if d == 3 {
        u_comp.push(sol.flat("uy").unwrap());
    }
    u_comp.push(sol.flat("uz").unwrap());

    let mut vol = 0.0;
    let mut xc = [0.0; 3];
    let mut dofs = Vec::new();
    for (ci, &dv) in geo.vol.iter().enumerate().take(mesh.n_cells()) {
        let mut cell_xc = [0.0; 3];
        let v = mesh.cell(ci);
        for &vid in v {
            let p = mesh.point(vid as usize);
            for k in 0..d {
                cell_xc[k] += p[k] / ((d + 1) as f64);
            }
        }
        vol += dv;
        for k in 0..d {
            xc[k] += dv * cell_xc[k];
        }
    }
    for x in xc.iter_mut().take(d) {
        *x /= vol;
    }

    let mut int_u = [0.0; 3];
    let mut int_rxu = [0.0; 3];
    let mut u_l2 = 0.0;
    for (ci, &cvol) in geo.vol.iter().enumerate().take(mesh.n_cells()) {
        mesh.cell_dofs(ci, order, &mut dofs);
        let verts = mesh.cell(ci);
        for (nv, &wq) in re.n.iter().zip(&re.w) {
            let dv = wq * cvol;
            let mut xq = [0.0; 3];
            if order == 1 {
                for (a, &vid) in verts.iter().enumerate() {
                    let p = mesh.point(vid as usize);
                    for k in 0..d {
                        xq[k] += nv[a] * p[k];
                    }
                }
            } else if d == 2 {
                let lam = [nv[0] + 0.5 * (nv[3] + nv[4]), nv[1] + 0.5 * (nv[3] + nv[5]), nv[2] + 0.5 * (nv[4] + nv[5])];
                for (a, &vid) in verts.iter().enumerate() {
                    let p = mesh.point(vid as usize);
                    for k in 0..2 {
                        xq[k] += lam[a] * p[k];
                    }
                }
            } else {
                let lam = [
                    nv[0] + 0.5 * (nv[4] + nv[5] + nv[6]),
                    nv[1] + 0.5 * (nv[4] + nv[7] + nv[8]),
                    nv[2] + 0.5 * (nv[5] + nv[7] + nv[9]),
                    nv[3] + 0.5 * (nv[6] + nv[8] + nv[9]),
                ];
                for (a, &vid) in verts.iter().enumerate() {
                    let p = mesh.point(vid as usize);
                    for k in 0..3 {
                        xq[k] += lam[a] * p[k];
                    }
                }
            }
            let mut uq = [0.0; 3];
            for k in 0..d {
                let mut s = 0.0;
                for (a, &gd) in dofs.iter().enumerate() {
                    s += nv[a] * u_comp[k][gd];
                }
                uq[k] = s;
                u_l2 += dv * s * s;
                int_u[k] += dv * s;
            }
            if d == 2 {
                int_rxu[2] += dv * ((xq[0] - xc[0]) * uq[1] - (xq[1] - xc[1]) * uq[0]);
            } else {
                let dx = [xq[0] - xc[0], xq[1] - xc[1], xq[2] - xc[2]];
                int_rxu[0] += dv * (dx[1] * uq[2] - dx[2] * uq[1]);
                int_rxu[1] += dv * (dx[2] * uq[0] - dx[0] * uq[2]);
                int_rxu[2] += dv * (dx[0] * uq[1] - dx[1] * uq[0]);
            }
        }
    }
    let _ = n1;
    let u_rms = (u_l2 / vol).sqrt();
    let trans_err = int_u.iter().map(|v| v * v).sum::<f64>().sqrt() / (vol * u_rms);
    let len_scale = vol.powf(1.0 / (d as f64));
    let rot_err = int_rxu.iter().map(|v| v * v).sum::<f64>().sqrt() / (vol * len_scale * u_rms);
    (u_rms, trans_err, rot_err)
}

#[test]
fn g5_1_generalized_plane_strain_cu_tsv_closed_form() {
    // Concentric Cu core (r <= a) inside Si matrix (a <= r <= b) under uniform cooling dT = -250 K.
    // Analytical closed-form Lamé + generalized plane strain (zero net axial force):
    //   2x2 linear system for (interface pressure p = -sigma_rr(Cu), axial strain eps_z).
    let (a, b) = (4.0e-6_f64, 12.0e-6_f64);
    let (e1, nu1, alpha1) = (120.0e9_f64, 0.34_f64, 16.5e-6_f64);
    let (e2, nu2, alpha2) = (165.0e9_f64, 0.22_f64, 2.6e-6_f64);
    let t_ref = 293.15_f64;
    let temp = t_ref - 250.0_f64;
    let dt = temp - t_ref;
    let gamma = (a / b).powi(2);

    let a11 = (1.0 + nu1) * (1.0 - 2.0 * nu1) / e1
        + (1.0 + gamma + nu2 * (1.0 - gamma) - 2.0 * nu2 * nu2 * gamma) / (e2 * (1.0 - gamma));
    let a12 = nu1 - nu2;
    let rhs1 = ((1.0 + nu1) * alpha1 - (1.0 + nu2) * alpha2) * dt;
    let a21 = 2.0 * gamma * (nu2 - nu1);
    let a22 = gamma * e1 + (1.0 - gamma) * e2;
    let rhs2 = (gamma * e1 * alpha1 + (1.0 - gamma) * e2 * alpha2) * dt;
    let det = a11 * a22 - a12 * a21;
    let p_exact = (rhs1 * a22 - rhs2 * a12) / det;
    let eps_z_exact = (a11 * rhs2 - a21 * rhs1) / det;
    let szz_cu_exact = e1 * (eps_z_exact - alpha1 * dt) - 2.0 * nu1 * p_exact;
    let szz_si_exact = e2 * (eps_z_exact - alpha2 * dt) + 2.0 * nu2 * p_exact * (gamma / (1.0 - gamma));

    let mut m = Model::new_2d();
    let si = m.circle("si", (0.0, 0.0), b);
    let cu = m.circle("cu", (0.0, 0.0), a);
    m.overlay(&[("si", si), ("cu", cu)]);
    m.size("core", Selector::parse("region(cu)").unwrap(), Some(0.45e-6.into()), None, None);
    let g = mesh_geom_2d(evaluate(&m.list).unwrap(), &GeomMeshOpts::new(1.1e-6)).unwrap();
    let si_dom = g.domain("si").unwrap();
    let cu_dom = g.domain("cu").unwrap();
    let raw = g.into_exchange_mesh().unwrap();

    let resolver = MapResolver::new(&[("cu", &[cu_dom]), ("si", &[si_dom])], &[]);
    let make_spec = |plane_name: &str| {
        let mut spec = ProblemSpec::new("sms", 2, "static");
        spec.study.params = json!({ "rigid_body_removal": true });
        spec.params = json!({
            "plane": plane_name,
            "thermal": "uniform",
            "temperature": temp,
            "t_ref": t_ref,
        });
        spec.materials.insert("cu".into(), iso_props(e1, nu1, None, Some(alpha1)));
        spec.materials.insert("si".into(), iso_props(e2, nu2, None, Some(alpha2)));
        spec
    };

    let res_gen = Sms.solve(&raw, &make_spec("generalized"), &mut Ctx::new(&resolver)).unwrap();
    let eps_z = scalar_num(&res_gen, "eps_z");
    let err_ez = (eps_z - eps_z_exact).abs() / eps_z_exact.abs();
    assert!(
        err_ez < 3e-3,
        "generalized plane strain eps_z={eps_z:.6e} vs Lamé closed form {eps_z_exact:.6e} (rel err {err_ez:.3e})"
    );

    let mesh = &g.mesh;
    let geo = geometry(mesh);
    let sol_gen = &res_gen.solutions[0];
    let sxx = sol_gen.flat("sxx").unwrap();
    let szz = sol_gen.flat("szz").unwrap();
    let syy = sol_gen.flat("syy").unwrap();
    let syy_cells = sol_gen.cell_fields.iter().find(|cf| cf.name == "syy").expect("cell_fields syy");
    let nloc_c = syy_cells.nloc;
    let (mut area_cu_in, mut sum_p_cu, mut sum_szz_cu) = (0.0, 0.0, 0.0);
    let (mut area_si_out, mut sum_szz_si) = (0.0, 0.0);
    let (mut net_fz, mut abs_fz) = (0.0, 0.0);
    for ci in 0..mesh.n_cells() {
        let mut dofs = Vec::new();
        mesh.cell_dofs(ci, 2, &mut dofs);
        let dv = geo.vol[ci];
        let sxx_c = dofs.iter().map(|&d| sxx[d]).sum::<f64>() / (dofs.len() as f64);
        let szz_c = dofs.iter().map(|&d| szz[d]).sum::<f64>() / (dofs.len() as f64);
        // Un-averaged per-cell P2 quadrature `(m0 + m1 + m2) / 3` avoids interface node-averaging smearing.
        let base = ci * nloc_c;
        let syy_c = (syy_cells.re[base + 3] + syy_cells.re[base + 4] + syy_cells.re[base + 5]) / 3.0;
        let _ = &syy;
        let r_c = (0..3)
            .map(|k| {
                let p = mesh.point(mesh.cell(ci)[k] as usize);
                p[0].hypot(p[1])
            })
            .sum::<f64>()
            / 3.0;
        net_fz += dv * syy_c;
        abs_fz += dv * syy_c.abs();
        if mesh.cell_labels[ci] == cu_dom && r_c < 0.85 * a {
            area_cu_in += dv;
            sum_p_cu += dv * (-0.5 * (sxx_c + szz_c));
            sum_szz_cu += dv * syy_c;
        } else if mesh.cell_labels[ci] == si_dom && r_c > 1.15 * a {
            area_si_out += dv;
            sum_szz_si += dv * syy_c;
        }
    }
    let p_cu = sum_p_cu / area_cu_in;
    let szz_cu = sum_szz_cu / area_cu_in;
    let szz_si = sum_szz_si / area_si_out;
    assert!((p_cu - p_exact).abs() / p_exact.abs() < 1e-2, "Cu pressure {p_cu:.4e} vs {p_exact:.4e}");
    assert!(
        (szz_cu - szz_cu_exact).abs() / szz_cu_exact.abs() < 1e-2,
        "Cu sigma_zz {szz_cu:.4e} vs {szz_cu_exact:.4e}"
    );
    assert!(
        (szz_si - szz_si_exact).abs() / szz_si_exact.abs() < 1.5e-2,
        "Si sigma_zz {szz_si:.4e} vs {szz_si_exact:.4e}"
    );
    assert!(
        net_fz.abs() / abs_fz < 1e-10,
        "net axial force must vanish under generalized plane strain (ratio {:.3e})",
        net_fz.abs() / abs_fz
    );

    // Contrast against ordinary Plane::Strain where eps_z = 0 leaves a large net axial force.
    let res_ps = Sms.solve(&raw, &make_spec("strain"), &mut Ctx::new(&resolver)).unwrap();
    let syy_ps_cells = res_ps.solutions[0].cell_fields.iter().find(|cf| cf.name == "syy").expect("cell_fields syy ps");
    let (mut net_ps, mut abs_ps) = (0.0, 0.0);
    for (ci, &dv) in geo.vol.iter().enumerate().take(mesh.n_cells()) {
        let base = ci * syy_ps_cells.nloc;
        let syy_c = (syy_ps_cells.re[base + 3] + syy_ps_cells.re[base + 4] + syy_ps_cells.re[base + 5]) / 3.0;
        net_ps += dv * syy_c;
        abs_ps += dv * syy_c.abs();
    }
    assert!(
        net_ps.abs() / abs_ps > 0.5,
        "ordinary Plane::Strain should retain net axial force (got {:.3})",
        net_ps.abs() / abs_ps
    );

    // Also verify Plane::Generalized on mixed Quad bilayer strip (free thermal expansion with RBR).
    let mixed = quad_bilayer(40e-6, 4e-6, 1e-6, 8, 2, 1);
    let res_r = MapResolver::new(&[("sub", &[1]), ("film", &[2])], &[]);
    let mut spec_mix = make_spec("generalized");
    spec_mix.materials.clear();
    spec_mix.materials.insert("sub".into(), iso_props(e2, nu2, None, Some(alpha2)));
    spec_mix.materials.insert("film".into(), iso_props(e1, nu1, None, Some(alpha1)));
    let res_mix = Sms.solve(&mixed, &spec_mix, &mut Ctx::new(&res_r)).unwrap();
    let eps_z_mix = scalar_num(&res_mix, "eps_z");
    assert!(
        eps_z_mix.is_finite() && eps_z_mix < 0.0,
        "expected finite contractive eps_z on cooled mixed bilayer, got {eps_z_mix}"
    );
}

#[test]
fn g4_1_rigid_body_removal_free_stoney_wafer_2d_3d_and_mixed() {
    // 1. Floating 2D bilayer Stoney strip with NO fixed constraints under thermal mismatch dT = +200 K.
    let (lx, hs, hf) = (120e-6_f64, 10e-6_f64, 1.0e-6_f64);
    let (es, nus, alphas) = (130e9_f64, 0.28_f64, 2.6e-6_f64);
    let (ef, nuf, alphaf) = (110e9_f64, 0.30_f64, 16.0e-6_f64);
    let dt = 200.0_f64;

    let mesh = femcore::meshing::geomdrive::evaluate(&{
        let mut m = Model::new_2d();
        let sub = m.rect("sub", (0.0, 0.0), (lx, hs));
        let film = m.rect("film", (0.0, hs), (lx, hs + hf));
        m.overlay(&[("sub", sub), ("film", film)]);
        m.list
    })
    .and_then(|ev| mesh_geom_2d(ev, &GeomMeshOpts::new(2.0e-6)))
    .unwrap();
    let sub_dom = mesh.domain("sub").unwrap();
    let film_dom = mesh.domain("film").unwrap();
    let raw2 = Mesh::from_solver_mesh(&mesh.mesh).unwrap();
    let resolver = MapResolver::new(&[("sub", &[sub_dom]), ("film", &[film_dom])], &[]);

    let make_spec = |rbr: bool| {
        let mut spec = ProblemSpec::new("sms", 2, "static");
        spec.study.params = json!({ "rigid_body_removal": rbr });
        spec.params = json!({
            "plane": "stress",
            "thermal": "uniform",
            "temperature": 293.15 + dt,
            "t_ref": 293.15,
        });
        spec.materials.insert("sub".into(), iso_props(es, nus, None, Some(alphas)));
        spec.materials.insert("film".into(), iso_props(ef, nuf, None, Some(alphaf)));
        spec
    };

    // Without rigid_body_removal, unconstrained floating static solve must error cleanly.
    assert!(Sms.solve(&raw2, &make_spec(false), &mut Ctx::new(&resolver)).is_err());

    let res = Sms.solve(&raw2, &make_spec(true), &mut Ctx::new(&resolver)).unwrap();
    let sol = &res.solutions[0];
    let (_urms, trans_err, rot_err) = rigid_body_moment_check_simplex(&mesh.mesh, 2, sol);
    assert!(trans_err < 1e-10, "2D RBR zero-mean translation residual {trans_err:.3e}");
    assert!(rot_err < 1e-10, "2D RBR zero-mean rotation residual {rot_err:.3e}");

    // Timoshenko bimetallic strip exact curvature (film warmer/higher alpha on top curves downward -> kappa < 0).
    let m_rat = hf / hs;
    let n_rat = ef / es;
    let h_tot = hs + hf;
    let kappa_exact = -6.0 * (alphaf - alphas) * dt * (1.0 + m_rat).powi(2)
        / (h_tot * (3.0 * (1.0 + m_rat).powi(2) + (1.0 + m_rat * n_rat) * (m_rat * m_rat + 1.0 / (m_rat * n_rat))));
    // Fit parabolic midline z = hs/2 deflection at x = 0, L/2, L via uz:
    let coords = mesh.mesh.dof_coordinates(2);
    let uz = sol.flat("uz").unwrap();
    let sample_uz = |xt: f64| -> f64 {
        let mut best = (f64::INFINITY, 0.0);
        for (a, xy) in coords.as_chunks::<2>().0.iter().enumerate() {
            let d2 = (xy[0] - xt).powi(2) + (xy[1] - 0.5 * hs).powi(2);
            if d2 < best.0 {
                best = (d2, uz[a]);
            }
        }
        best.1
    };
    let (w0, wmid, w1) = (sample_uz(0.0), sample_uz(0.5 * lx), sample_uz(lx));
    let kappa_fem = 4.0 * (w0 + w1 - 2.0 * wmid) / (lx * lx);
    let err_k = (kappa_fem - kappa_exact).abs() / kappa_exact.abs();
    assert!(
        err_k < 0.03,
        "free 2D Stoney curvature {kappa_fem:.4e} vs exact Timoshenko {kappa_exact:.4e} (err {err_k:.3e})"
    );

    // 2. Partial BC (`ux = 0` on left edge) + `rigid_body_removal: true` removes only remaining free rigid modes (`uy, rz`).
    let mut partial = make_spec(true);
    let res_partial_map = MapResolver::new(
        &[("sub", &[sub_dom]), ("film", &[film_dom])],
        &[("left", &mesh.select("plane(x = 0)").unwrap())],
    );
    partial.bcs = vec![BcSpec { on: "left".into(), kind: "fixed".into(), params: json!({ "ux": 0.0 }) }];
    let r_part = Sms.solve(&raw2, &partial, &mut Ctx::new(&res_partial_map)).unwrap();
    assert!(r_part.solutions[0].flat("uz").unwrap().iter().all(|v| v.is_finite()));

    // 3. Mixed Quad floating bilayer with `rigid_body_removal: true`.
    let mixed2 = quad_bilayer(lx, hs, hf, 24, 4, 1);
    let mixed_res = MapResolver::new(&[("sub", &[1]), ("film", &[2])], &[]);
    let r_mix = Sms.solve(&mixed2, &make_spec(true), &mut Ctx::new(&mixed_res)).unwrap();
    let uz_mix = r_mix.solutions[0].flat("uz").unwrap();
    let bow_mix =
        uz_mix.iter().cloned().fold(f64::NEG_INFINITY, f64::max) - uz_mix.iter().cloned().fold(f64::INFINITY, f64::min);
    assert!(bow_mix > 0.0 && bow_mix.is_finite());

    // 4. 3D floating bilayer plate (`block_split_z`, NO fixed face): all 6 rigid-body moments vanish!
    let m3 = femcore::testkit::block_split_z(60e-6, 60e-6, 9e-6, 8e-6, 15.0e-6, 4);
    let raw3 = Mesh::from_solver_mesh(&m3).unwrap();
    let resolver3 = MapResolver::new(&[("sub", &[1]), ("film", &[2])], &[]);
    let mut spec3 = make_spec(true);
    spec3.params = json!({ "thermal": "uniform", "temperature": 293.15 + dt, "t_ref": 293.15 });
    let r3 = Sms.solve(&raw3, &spec3, &mut Ctx::new(&resolver3)).unwrap();
    let (_urms3, trans3, rot3) = rigid_body_moment_check_simplex(&m3, 2, &r3.solutions[0]);
    assert!(trans3 < 1e-9, "3D RBR zero-mean translation residual {trans3:.3e}");
    assert!(rot3 < 1e-9, "3D RBR zero-mean rotation residual {rot3:.3e}");
}

#[test]
fn o4_1_axisymmetric_static_lame_cylinder_and_thermal() {
    // 1. Thick-walled cylinder r in [a, b] = [0.5, 1.0], z in [0, 0.2], internal pressure p_i = 10 MPa.
    let (a, b, h, pi) = (0.5_f64, 1.0_f64, 0.2_f64, 10.0e6_f64);
    let (e, nu) = (200e9_f64, 0.30_f64);
    let mesh = rect_shift(a, 0.0, b - a, h, 14, 4);
    let raw = Mesh::from_solver_mesh(&mesh).unwrap();
    let resolver = MapResolver::new(&[("cyl", &[1])], &[("inner", &[1]), ("bot", &[2]), ("top", &[3])]);

    let mut spec = ProblemSpec::new("sms", 2, "axisymmetric_static");
    spec.materials.insert("cyl".into(), iso_props(e, nu, None, None));
    spec.bcs = vec![
        BcSpec { on: "bot".into(), kind: "symmetry".into(), params: json!({ "parity": "even" }) },
        BcSpec { on: "top".into(), kind: "symmetry".into(), params: json!({ "parity": "even" }) },
        BcSpec { on: "inner".into(), kind: "load".into(), params: json!({ "traction": [pi, 0.0, 0.0] }) },
    ];

    let check_lame = |res: &SolveResult, coords: &[f64]| {
        assert_eq!(res.study, "axisymmetric_static");
        let ur = res.solutions[0].flat("ux").unwrap();
        let srr = res.solutions[0].flat("sxx").unwrap();
        let stt = res.solutions[0].flat("syy").unwrap();
        let szz = res.solutions[0].flat("szz").unwrap();
        let fac = pi * a * a / (b * b - a * a);
        let (mut max_u_err, mut max_s_err) = (0.0_f64, 0.0_f64);
        for (i, rz) in coords.as_chunks::<2>().0.iter().enumerate() {
            let r = rz[0];
            let ur_ex = (1.0 + nu) / e * fac * ((1.0 - 2.0 * nu) * r + b * b / r);
            let srr_ex = fac * (1.0 - (b / r).powi(2));
            let stt_ex = fac * (1.0 + (b / r).powi(2));
            let szz_ex = 2.0 * nu * fac;
            max_u_err = max_u_err.max((ur[i] - ur_ex).abs() / ur_ex.abs());
            let s_ref = stt_ex.abs();
            max_s_err = max_s_err
                .max((srr[i] - srr_ex).abs() / s_ref)
                .max((stt[i] - stt_ex).abs() / s_ref)
                .max((szz[i] - szz_ex).abs() / s_ref);
        }
        assert!(max_u_err < 2e-3, "Lamé axisymmetric u_r rel err {max_u_err:.3e}");
        assert!(max_s_err < 1.5e-2, "Lamé axisymmetric stress rel err {max_s_err:.3e}");
    };

    let r_simp = Sms.solve(&raw, &spec, &mut Ctx::new(&resolver)).unwrap();
    check_lame(&r_simp, &mesh.dof_coordinates(2));

    // Also test native MixedDiscretisation Quad mesh on the same Lamé cylinder!
    let mut cm = CellMesh::<2>::new();
    let (nx, nz) = (12usize, 4usize);
    let vid = |i: usize, j: usize| (j * (nx + 1) + i) as u32;
    for j in 0..=nz {
        for i in 0..=nx {
            cm.points.push([a + (b - a) * (i as f64) / (nx as f64), h * (j as f64) / (nz as f64)]);
        }
    }
    for j in 0..nz {
        for i in 0..nx {
            cm.push_cell(CellType::Quad, &[vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)], 1);
        }
    }
    for j in 0..nz {
        cm.push_facet(&[vid(0, j), vid(0, j + 1)], 1);
        cm.push_facet(&[vid(nx, j), vid(nx, j + 1)], 4);
    }
    for i in 0..nx {
        cm.push_facet(&[vid(i, 0), vid(i + 1, 0)], 2);
        cm.push_facet(&[vid(i, nz), vid(i + 1, nz)], 3);
    }
    let raw_mix = Mesh::D2(cm);
    let mixed = raw_mix.discretise_mixed().unwrap();
    let dof_map =
        femcore::fem_mixed::MixedLagrangeDofMap::new(&mixed, femcore::fem_mixed::LagrangeSpace::Order2Serendipity);
    let r_mix = Sms.solve(&raw_mix, &spec, &mut Ctx::new(&resolver)).unwrap();
    check_lame(&r_mix, &dof_map.dof_coordinates(&mixed));

    // 2. Solid cylinder touching r = 0 under external radial pressure p_o (tests L'Hôpital u_r/r at r = 0).
    let po = 8.0e6_f64;
    let m_solid = femcore::testkit::rect(1.0, 0.2, 10, 2);
    let mut p_solid = Problem::new(Study::AxisymmetricStatic, 2);
    p_solid.materials.set(1, "E", e);
    p_solid.materials.set(1, "nu", nu);
    p_solid.bcs = vec![
        Bc { labels: vec![2, 3], kind: BcKind::Symmetry { parity: SymmetryParity::Even } },
        Bc { labels: vec![4], kind: BcKind::Load([-po, 0.0, 0.0]) },
    ];
    let rs = run(&Mesh::from_solver_mesh(&m_solid).unwrap(), &p_solid, &femcore::progress::Progress::new()).unwrap();
    let srr0 = rs.solutions[0].flat("sxx").unwrap()[0];
    let stt0 = rs.solutions[0].flat("syy").unwrap()[0];
    assert!((srr0 + po).abs() / po < 1e-2, "on-axis sigma_rr {srr0:.4e} vs -{po:.4e}");
    assert!((stt0 + po).abs() / po < 1e-2, "on-axis sigma_tt {stt0:.4e} vs -{po:.4e}");

    // 3. Free axisymmetric thermal expansion + missing z-constraint validation check.
    let alpha_th = 12e-6_f64;
    let dt_th = 100.0_f64;
    let mut spec_th = ProblemSpec::new("sms", 2, "axisymmetric_static");
    spec_th.params = json!({ "thermal": "uniform", "temperature": 293.15 + dt_th, "t_ref": 293.15 });
    spec_th.materials.insert("cyl".into(), iso_props(e, nu, None, Some(alpha_th)));
    spec_th.bcs = vec![BcSpec { on: "bot".into(), kind: "symmetry".into(), params: json!({ "parity": "even" }) }];
    let r_th = Sms.solve(&Mesh::from_solver_mesh(&m_solid).unwrap(), &spec_th, &mut Ctx::new(&resolver)).unwrap();
    let c_sol = m_solid.dof_coordinates(2);
    let ur_th = r_th.solutions[0].flat("ux").unwrap();
    let uz_th = r_th.solutions[0].flat("uz").unwrap();
    let vm_th = r_th.solutions[0].flat("von Mises").unwrap().iter().cloned().fold(0.0_f64, f64::max);
    for (i, rz) in c_sol.as_chunks::<2>().0.iter().enumerate() {
        assert!((ur_th[i] - alpha_th * dt_th * rz[0]).abs() < 1e-9);
        assert!((uz_th[i] - alpha_th * dt_th * rz[1]).abs() < 1e-9);
    }
    assert!(vm_th < 1e-3 * e * alpha_th * dt_th, "free thermal expansion must be stress-free (max vm {vm_th:.3e})");

    spec_th.bcs.clear();
    assert!(Sms.solve(&Mesh::from_solver_mesh(&m_solid).unwrap(), &spec_th, &mut Ctx::new(&resolver)).is_err());
}

#[test]
fn o4_2_spatially_varying_load_expressions_gaussian_halfspace_2d_and_3d() {
    // 1. Axisymmetric Boussinesq Gaussian pressure p(r) = p0 * exp(-(r/a)^2) on large half-space.
    // Analytical half-space center deflection: uz(0, 0) = -sqrt(pi) * (1 - nu^2) / E * p0 * a.
    let (e, nu, p0, a) = (10.0e9_f64, 0.30_f64, 1.0e6_f64, 1.0_f64);
    let (r_max, h_depth) = (28.0 * a, 28.0 * a);
    let mut m = Model::new_2d();
    let dom = m.rect("halfspace", (0.0, -h_depth), (r_max, 0.0));
    m.overlay(&[("halfspace", dom)]);
    m.size(
        "fine_core",
        Selector::parse(&format!("in_box([0, 0, {}], [{}, 0, 0])", -3.0 * a, 3.0 * a)).unwrap(),
        Some((0.18 * a).into()),
        None,
        None,
    );
    m.size(
        "med_zone",
        Selector::parse(&format!("in_box([0, 0, {}], [{}, 0, 0])", -8.0 * a, 8.0 * a)).unwrap(),
        Some((0.7 * a).into()),
        None,
        None,
    );
    let _ = dom;
    let g = mesh_geom_2d(evaluate(&m.list).unwrap(), &GeomMeshOpts::new(2.5 * a)).unwrap();
    let dom_id = g.domain("halfspace").unwrap();
    let bot = g.select(&format!("plane(z = {})", -h_depth)).unwrap();
    let top = g.select("plane(z = 0)").unwrap();
    let outer = g.select(&format!("plane(x = {r_max})")).unwrap();
    let resolver = MapResolver::new(&[("halfspace", &[dom_id])], &[("bot", &bot), ("top", &top), ("outer", &outer)]);

    let mut spec = ProblemSpec::new("sms", 2, "axisymmetric_static");
    spec.materials.insert("halfspace".into(), iso_props(e, nu, None, None));
    spec.bcs = vec![
        BcSpec { on: "bot".into(), kind: "fixed".into(), params: json!({ "ux": 0.0, "uz": 0.0 }) },
        BcSpec { on: "outer".into(), kind: "fixed".into(), params: json!({ "ux": 0.0, "uz": 0.0 }) },
        BcSpec {
            on: "top".into(),
            kind: "load".into(),
            params: json!({ "traction": [0.0, 0.0, format!("-{p0} * exp(-(r / {a})^2)")] }),
        },
    ];
    let res = Sms.solve(&g.into_exchange_mesh().unwrap(), &spec, &mut Ctx::new(&resolver)).unwrap();
    let coords = g.mesh.dof_coordinates(2);
    let uz = res.solutions[0].flat("uz").unwrap();
    let (_, uz_origin) = coords
        .as_chunks::<2>()
        .0
        .iter()
        .enumerate()
        .min_by(|(_, p), (_, q)| (p[0] * p[0] + p[1] * p[1]).total_cmp(&(q[0] * q[0] + q[1] * q[1])))
        .map(|(i, p)| ((p[0] * p[0] + p[1] * p[1]), uz[i]))
        .unwrap();
    let uz_boussinesq = -PI.sqrt() * (1.0 - nu * nu) / e * p0 * a;
    let rel = (uz_origin - uz_boussinesq).abs() / uz_boussinesq.abs();
    assert!(
        rel < 0.05,
        "Gaussian half-space uz(0,0)={uz_origin:.5e} vs Boussinesq {uz_boussinesq:.5e} (rel err {rel:.3})"
    );

    // 2. 2D cantilever under linearly varying distributed load q(x) = -q0 * (x / L) on top edge:
    // Exact tip deflection: 11 q0 L^4 / (120 E' I) + q0 L^2 / (3 * (5/6) G H).
    let (l, h_b, e2, nu2, q0) = (2.0_f64, 0.1_f64, 200e9_f64, 0.25_f64, 1.0e4_f64);
    let mesh2 = femcore::testkit::rect(l, h_b, 32, 4);
    let res2 = MapResolver::new(&[("beam", &[1])], &[("left", &[1]), ("top", &[3])]);
    let mut s2 = ProblemSpec::new("sms", 2, "static");
    s2.params = json!({ "plane": "stress", "thickness": 1.0 });
    s2.materials.insert("beam".into(), iso_props(e2, nu2, None, None));
    s2.bcs = vec![
        BcSpec { on: "left".into(), kind: "fixed".into(), params: json!({ "ux": 0.0, "uz": 0.0 }) },
        BcSpec {
            on: "top".into(),
            kind: "load".into(),
            params: json!({ "traction": [0.0, 0.0, format!("-{q0} * (x / {l})")] }),
        },
    ];
    let r2 = Sms.solve(&Mesh::from_solver_mesh(&mesh2).unwrap(), &s2, &mut Ctx::new(&res2)).unwrap();
    let tip = r2.solutions[0].flat("uz").unwrap().iter().cloned().fold(0.0_f64, |m, v| m.max(v.abs()));
    let i_beam = h_b.powi(3) / 12.0;
    let g_mod = e2 / (2.0 * (1.0 + nu2));
    let exact2 = 11.0 * q0 * l.powi(4) / (120.0 * e2 * i_beam) + q0 * l * l / (3.0 * (5.0 / 6.0) * g_mod * h_b);
    assert!((tip / exact2 - 1.0).abs() < 0.03, "2D linear traction tip={tip:.4e} vs exact={exact2:.4e}");

    // 3. 3D block with formula in `(x, y, z, r)` succeeds cleanly.
    let mesh3 = femcore::testkit::block(1.0, 0.4, 0.2, 4, 2, 2);
    let res3 = MapResolver::new(&[("blk", &[1])], &[("xmin", &[1]), ("zmax", &[4])]);
    let mut s3 = ProblemSpec::new("sms", 2, "static");
    s3.materials.insert("blk".into(), iso_props(e2, nu2, None, None));
    s3.bcs = vec![
        BcSpec { on: "xmin".into(), kind: "fixed".into(), params: json!({ "ux": 0.0, "uy": 0.0, "uz": 0.0 }) },
        BcSpec {
            on: "zmax".into(),
            kind: "load".into(),
            params: json!({ "traction": ["1e4 * (x + y)", "0.0", "-1e4 * exp(-r^2)"] }),
        },
    ];
    let r3 = Sms.solve(&Mesh::from_solver_mesh(&mesh3).unwrap(), &s3, &mut Ctx::new(&res3)).unwrap();
    assert!(r3.solutions[0].flat("uz").unwrap().iter().any(|v| v.abs() > 0.0));

    // 4. Invalid formula expressions rejected at validate/solve.
    let mesh2_raw = Mesh::from_solver_mesh(&mesh2).unwrap();
    let mut bad = s2.clone();
    bad.bcs[1].params = json!({ "traction": ["unknown_coord * 2", 0.0, 0.0] });
    assert!(Sms.validate(&bad, &mesh2_raw).is_err());
    bad.bcs[1].params = json!({ "traction": ["1 + * 2", 0.0, 0.0] });
    assert!(Sms.validate(&bad, &mesh2_raw).is_err());
    bad.bcs[1].params = json!({ "traction": ["sqrt(-1.0)", 0.0, 0.0] });
    assert!(Sms.validate(&bad, &mesh2_raw).is_err());
}

#[test]
fn h3_5_axisymmetric_eigenfrequency_prestress_and_diag_warning() {
    // Clamped circular disk / membrane under high isotropic radial/hoop tension:
    // omega^2 = omega_plate^2 + omega_membrane^2, f_mem(m=0) = alpha_01 / (2 pi R) * sqrt(sigma / rho).
    let (r_disk, h_disk) = (1.0e-3_f64, 8.0e-6_f64);
    let (e, nu, rho, sigma0) = (200e9_f64, 0.28_f64, 2330.0_f64, 400.0e6_f64);
    let alpha01 = 2.404_825_557_695_773_f64;

    let mesh = femcore::testkit::rect(r_disk, h_disk, 24, 2);
    let raw = Mesh::from_solver_mesh(&mesh).unwrap();
    let resolver = MapResolver::new(&[("disk", &[1])], &[("rim", &[4])]);

    let make_spec = |prestress: bool, m_az: i64| {
        let mut spec = ProblemSpec::new("sms", 2, "axisymmetric_eigenfrequency");
        spec.study.params = json!({
            "n_modes": 1,
            "f_search": 0.0,
            "azimuthal_order": m_az,
            "prestress": prestress,
        });
        spec.materials.insert(
            "disk".into(),
            MaterialAssign::PropsTensor(
                [
                    ("E".into(), PropValue::Scalar(e)),
                    ("nu".into(), PropValue::Scalar(nu)),
                    ("rho".into(), PropValue::Scalar(rho)),
                    ("residual_stress".into(), PropValue::Diag([sigma0, sigma0, 0.0])),
                ]
                .into(),
            ),
        );
        spec.bcs =
            vec![BcSpec { on: "rim".into(), kind: "fixed".into(), params: json!({ "ux": 0.0, "uy": 0.0, "uz": 0.0 }) }];
        spec
    };

    let r0 = Sms.solve(&raw, &make_spec(false, 0), &mut Ctx::new(&resolver)).unwrap();
    let rt = Sms.solve(&raw, &make_spec(true, 0), &mut Ctx::new(&resolver)).unwrap();
    let f0 = r0.solutions[0].value.unwrap();
    let ft = rt.solutions[0].value.unwrap();

    // Exact circular clamped Kirchhoff plate fundamental frequency f_plate = lambda_01^2 / (2 pi R^2) * sqrt(D / (rho h)), lambda_01^2 = 10.2158.
    let f_mem = (alpha01 / (2.0 * PI * r_disk)) * (sigma0 / rho).sqrt();
    let f_comb_est = (f0 * f0 + f_mem * f_mem).sqrt();
    assert!(ft > f0 * 1.4, "axisym radial tension must stiffen disk (f0={f0:.1}, ft={ft:.1})");
    assert!((ft - f_comb_est).abs() / f_comb_est < 0.06, "ft={ft:.2} vs Rayleigh estimate {f_comb_est:.2}");

    // `diag.rs`: ignored_residual_stress warning fires ONLY when prestress == false!
    assert!(has_warning(&r0, "ignored_residual_stress"));
    assert!(!has_warning(&rt, "ignored_residual_stress"));

    // Verify prestressed m = 1 mode and radial load prestress also work.
    let rt_m1 = Sms.solve(&raw, &make_spec(true, 1), &mut Ctx::new(&resolver)).unwrap();
    let r0_m1 = Sms.solve(&raw, &make_spec(false, 1), &mut Ctx::new(&resolver)).unwrap();
    assert!(rt_m1.solutions[0].value.unwrap() > r0_m1.solutions[0].value.unwrap() * 1.2);
}

#[test]
fn o4_3_elastic_geometric_energy_share_and_dilution_factor() {
    // 1. Symmetric hinged-hinged half-beam [0, L/2] (Even symmetry at x=0, Odd symmetry + axial tensile load at x=L/2):
    // Both bending and string eigenfunctions are exact cos(pi x / L), so D = (f0 / ft)^2 holds cleanly!
    let (l_half, h, e, nu, rho, sigma_t) = (40e-6_f64, 1.5e-6_f64, 160e9_f64, 0.25_f64, 2330.0_f64, 300.0e6_f64);
    let mesh_half = femcore::testkit::rect(l_half, h, 24, 2);
    let raw_half = Mesh::from_solver_mesh(&mesh_half).unwrap();
    let res_half = MapResolver::new(&[("beam", &[1])], &[("center", &[1]), ("hinge", &[4])]);

    let make_hinged = |prestress: bool, sig: f64| {
        let mut spec = ProblemSpec::new("sms", 2, "eigenfrequency");
        spec.study.params = json!({ "n_modes": 1, "f_search": 0.0, "prestress": prestress });
        spec.params = json!({ "plane": "stress", "thickness": 5e-6 });
        spec.materials.insert("beam".into(), iso_props(e, nu, Some(rho), None));
        spec.bcs = if prestress {
            vec![
                BcSpec { on: "center".into(), kind: "symmetry".into(), params: json!({ "parity": "even" }) },
                BcSpec { on: "hinge".into(), kind: "symmetry".into(), params: json!({ "parity": "odd" }) },
                BcSpec { on: "hinge".into(), kind: "load".into(), params: json!({ "traction": [sig, 0.0, 0.0] }) },
            ]
        } else {
            vec![
                BcSpec { on: "center".into(), kind: "symmetry".into(), params: json!({ "parity": "even" }) },
                BcSpec { on: "hinge".into(), kind: "symmetry".into(), params: json!({ "parity": "odd" }) },
            ]
        };
        spec
    };
    let r0_h = Sms.solve(&raw_half, &make_hinged(false, 0.0), &mut Ctx::new(&res_half)).unwrap();
    let rt_h = Sms.solve(&raw_half, &make_hinged(true, sigma_t), &mut Ctx::new(&res_half)).unwrap();
    let dil_h = scalar_num(&rt_h, "dilution factor 1");
    let gs_h = (r0_h.solutions[0].value.unwrap() / rt_h.solutions[0].value.unwrap()).powi(2);
    assert!(
        (dil_h - gs_h).abs() / gs_h < 5e-3,
        "hinged-hinged dilution {dil_h:.5} vs Gonzalez-Saulson (f0/ft)^2={gs_h:.5}"
    );

    // 2. Clamped-clamped tensioned beam (mode scalars across multiple modes + exact Q dilution Q_t / Q_0 == 1 / D_1).
    let (l, sigma_c) = (80e-6_f64, 600.0e6_f64);
    let mesh = femcore::testkit::rect(l, h, 30, 2);
    let raw = Mesh::from_solver_mesh(&mesh).unwrap();
    let resolver = MapResolver::new(&[("beam", &[1])], &[("left", &[1]), ("right", &[4])]);

    let make_2d = |prestress: bool| {
        let mut spec = ProblemSpec::new("sms", 2, "eigenfrequency");
        spec.study.params = json!({ "n_modes": 2, "f_search": 0.0, "prestress": prestress });
        spec.params = json!({ "plane": "stress", "thickness": 5e-6 });
        let mat: BTreeMap<String, PropValue> = [
            ("E".into(), PropValue::Scalar(e)),
            ("nu".into(), PropValue::Scalar(nu)),
            ("rho".into(), PropValue::Scalar(rho)),
            ("residual_stress".into(), PropValue::Diag([sigma_c, 0.0, 0.0])),
        ]
        .into();
        spec.materials.insert("beam".into(), MaterialAssign::PropsTensor(mat));
        spec.bcs = vec![
            BcSpec { on: "left".into(), kind: "fixed".into(), params: json!({ "ux": 0.0, "uz": 0.0 }) },
            BcSpec { on: "right".into(), kind: "fixed".into(), params: json!({ "ux": 0.0, "uz": 0.0 }) },
        ];
        spec
    };

    let rt = Sms.solve(&raw, &make_2d(true), &mut Ctx::new(&resolver)).unwrap();

    for m in 0..2 {
        let e_el = scalar_num(&rt, &format!("elastic energy share {}", m + 1));
        let e_geom = scalar_num(&rt, &format!("geometric energy share {}", m + 1));
        let dil = scalar_num(&rt, &format!("dilution factor {}", m + 1));
        assert!((e_el + e_geom - 1.0).abs() < 1e-11, "mode {} shares must sum to 1", m + 1);
        assert!((dil - e_el).abs() < 1e-12, "dilution must equal E_el/(E_el+E_geom)");
        assert!(dil > 0.0 && dil < 1.0);
        assert_mode_scalar_meta(&rt, "elastic energy share", m, "");
        assert_mode_scalar_meta(&rt, "geometric energy share", m, "");
        assert_mode_scalar_meta(&rt, "dilution factor", m, "");
    }
    let dil1 = scalar_num(&rt, "dilution factor 1");

    // Check quality-factor dilution: Q_prestressed / Q_unprestressed == 1 / D_1 under structural loss factor eta_s.
    let make_loss = |prestress: bool| {
        let mut p = Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: 0.0 }, 2).with_prestress(prestress);
        p.plane = Plane::Stress;
        p.thickness = 5e-6;
        p.materials.set(1, "E", e);
        p.materials.set(1, "nu", nu);
        p.materials.set(1, "rho", rho);
        p.materials.aniso.insert(
            1,
            Anisotropy {
                loss_factor: Some(1e-3),
                residual_stress: Some(Tensor::Diagonal { x: sigma_c, y: 0.0, z: 0.0 }),
                ..Default::default()
            },
        );
        p.bcs = vec![Bc { labels: vec![1, 4], kind: BcKind::Fixed { fixed: [true, false, true], values: [0.0; 3] } }];
        p
    };
    let r0_l = run(&raw, &make_loss(false), &femcore::progress::Progress::new()).unwrap();
    let rt_l = run(&raw, &make_loss(true), &femcore::progress::Progress::new()).unwrap();
    let q0 = r0_l.solutions[0].eigenvalue.map(|ev| ev[0] / (2.0 * ev[1])).unwrap();
    let qt = rt_l.solutions[0].eigenvalue.map(|ev| ev[0] / (2.0 * ev[1])).unwrap();
    let q_ratio = qt / q0;
    let inv_dil = 1.0 / dil1;
    assert!((q_ratio - inv_dil).abs() / inv_dil < 1e-2, "Q dilution {q_ratio:.4} vs 1/D={inv_dil:.4}");

    // Also verify O4-3 energy shares & dilution factor on prestressed `modes` and `axisymmetric_eigenfrequency`!
    let cross_m = femcore::testkit::rect(10e-6, 1.5e-6, 8, 2);
    let cross_res = MapResolver::new(&[("wg", &[1])], &[]);
    let mut s_modes = ProblemSpec::new("sms", 2, "modes");
    s_modes.study.params = json!({ "n_modes": 1, "f_search": 0.0, "wavevector": PI / 20e-6, "prestress": true });
    s_modes.materials.insert(
        "wg".into(),
        MaterialAssign::PropsTensor(
            [
                ("E".into(), PropValue::Scalar(e)),
                ("nu".into(), PropValue::Scalar(nu)),
                ("rho".into(), PropValue::Scalar(rho)),
                ("residual_stress".into(), PropValue::Diag([0.0, 200e6, 0.0])),
            ]
            .into(),
        ),
    );
    let r_modes = Sms.solve(&Mesh::from_solver_mesh(&cross_m).unwrap(), &s_modes, &mut Ctx::new(&cross_res)).unwrap();
    let dm = scalar_num(&r_modes, "dilution factor 1");
    assert!(
        (scalar_num(&r_modes, "elastic energy share 1") + scalar_num(&r_modes, "geometric energy share 1") - 1.0).abs()
            < 1e-11
    );
    assert!(dm > 0.0 && dm < 1.0);

    let disk_m = femcore::testkit::rect(1e-3, 8e-6, 16, 2);
    let disk_res = MapResolver::new(&[("disk", &[1])], &[("rim", &[4])]);
    let mut s_ax = ProblemSpec::new("sms", 2, "axisymmetric_eigenfrequency");
    s_ax.study.params = json!({ "n_modes": 1, "f_search": 0.0, "azimuthal_order": 0, "prestress": true });
    s_ax.materials.insert(
        "disk".into(),
        MaterialAssign::PropsTensor(
            [
                ("E".into(), PropValue::Scalar(e)),
                ("nu".into(), PropValue::Scalar(nu)),
                ("rho".into(), PropValue::Scalar(rho)),
                ("residual_stress".into(), PropValue::Diag([400e6, 400e6, 0.0])),
            ]
            .into(),
        ),
    );
    s_ax.bcs =
        vec![BcSpec { on: "rim".into(), kind: "fixed".into(), params: json!({ "ux": 0.0, "uy": 0.0, "uz": 0.0 }) }];
    let r_ax = Sms.solve(&Mesh::from_solver_mesh(&disk_m).unwrap(), &s_ax, &mut Ctx::new(&disk_res)).unwrap();
    assert!(
        (scalar_num(&r_ax, "elastic energy share 1") + scalar_num(&r_ax, "geometric energy share 1") - 1.0).abs()
            < 1e-11
    );
    assert!(scalar_num(&r_ax, "dilution factor 1") < 0.7);
}

#[test]
fn h2_4_h1_1_h1_2_polarization_x_variation_and_parity() {
    // 1. H2-4: 2D and 3D eigenfrequency directional energy shares (`x share i`, `y share i`, `z share i`).
    let (e, nu, rho) = (200e9_f64, 0.28_f64, 2330.0_f64);
    let m2 = femcore::testkit::rect(100e-6, 6e-6, 16, 2);
    let mut p2 = Problem::new(Study::Eigenfrequency { n_modes: 6, f_search: 0.0 }, 2);
    p2.plane = Plane::Stress;
    p2.materials.set(1, "E", e);
    p2.materials.set(1, "nu", nu);
    p2.materials.set(1, "rho", rho);
    p2.bcs = vec![Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } }];
    let r2 = run(&Mesh::from_solver_mesh(&m2).unwrap(), &p2, &femcore::progress::Progress::new()).unwrap();
    let mut max_x_share = 0.0_f64;
    for i in 0..r2.solutions.len() {
        let sx = scalar_num(&r2, &format!("x share {}", i + 1));
        let sy = scalar_num(&r2, &format!("y share {}", i + 1));
        let sz = scalar_num(&r2, &format!("z share {}", i + 1));
        assert!((sx + sy + sz - 1.0).abs() < 1e-12, "2D mode {} shares sum {:.15}", i + 1, sx + sy + sz);
        assert_eq!(sy, 0.0);
        assert_mode_scalar_meta(&r2, "x share", i, "");
        assert_mode_scalar_meta(&r2, "y share", i, "");
        assert_mode_scalar_meta(&r2, "z share", i, "");
        max_x_share = max_x_share.max(sx);
    }
    assert!(scalar_num(&r2, "z share 1") > 0.90, "fundamental bending mode must be z-polarized");
    assert!(max_x_share > 0.90, "axial bar mode among lowest 6 must have x share > 0.9 (got {max_x_share:.3})");

    // 3D cantilever with Ly = 2e-6 < Lz = 6e-6: mode 1 bends in y (y share > 0.9), next distinct mode in z.
    let m3 = femcore::testkit::block(60e-6, 2.0e-6, 6.0e-6, 10, 2, 2);
    let mut p3 = Problem::new(Study::Eigenfrequency { n_modes: 5, f_search: 0.0 }, 2);
    p3.materials.set(1, "E", e);
    p3.materials.set(1, "nu", nu);
    p3.materials.set(1, "rho", rho);
    p3.bcs = vec![Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } }];
    let r3 = run(&Mesh::from_solver_mesh(&m3).unwrap(), &p3, &femcore::progress::Progress::new()).unwrap();
    let mut max_z_3d = 0.0_f64;
    for i in 0..r3.solutions.len() {
        let sx = scalar_num(&r3, &format!("x share {}", i + 1));
        let sy = scalar_num(&r3, &format!("y share {}", i + 1));
        let sz = scalar_num(&r3, &format!("z share {}", i + 1));
        assert!((sx + sy + sz - 1.0).abs() < 1e-12, "3D mode {} shares sum", i + 1);
        max_z_3d = max_z_3d.max(sz);
    }
    assert!(scalar_num(&r3, "y share 1") > 0.90, "3D thin-in-y cantilever mode 1 must bend in y");
    assert!(max_z_3d > 0.90, "3D cantilever must exhibit z-bending mode (max z share {max_z_3d:.3})");

    // 2. H1-1 & H1-2: `modes` waveguide cross-section (`x variation share i` and `parity i` about z_mid).
    // Vertically symmetric slab cross-section centered about z = 0: [-15e-6, 15e-6] x [-5e-6, 5e-6].
    let m_sym = rect_shift(-15e-6, -5e-6, 30e-6, 10e-6, 12, 6);
    let mut p_sym = Problem::new(Study::Modes { n_modes: 8, f_search: 0.0, wavevector: 2.0 * PI / 40e-6 }, 2);
    p_sym.materials.set(1, "E", 170e9);
    p_sym.materials.set(1, "nu", 0.28);
    p_sym.materials.set(1, "rho", 2330.0);
    let r_sym = run(&Mesh::from_solver_mesh(&m_sym).unwrap(), &p_sym, &femcore::progress::Progress::new()).unwrap();
    let (mut saw_sym, mut saw_anti, mut min_xv, mut max_xv) = (false, false, f64::INFINITY, 0.0_f64);
    for i in 0..r_sym.solutions.len() {
        let xv = scalar_num(&r_sym, &format!("x variation share {}", i + 1));
        let par = scalar_text(&r_sym, &format!("parity {}", i + 1));
        assert!((0.0..=1.0).contains(&xv), "x variation share out of [0,1]: {xv}");
        min_xv = min_xv.min(xv);
        max_xv = max_xv.max(xv);
        assert_mode_scalar_meta(&r_sym, "x variation share", i, "");
        assert_mode_scalar_meta(&r_sym, "parity", i, "");
        match par {
            "symmetric" => saw_sym = true,
            "antisymmetric" => saw_anti = true,
            "mixed" => {}
            other => panic!("unexpected parity value '{other}'"),
        }
    }
    assert!(saw_sym, "symmetric waveguide must contain symmetric vertical parity modes");
    assert!(saw_anti, "symmetric waveguide must contain antisymmetric flexural vertical parity modes");
    assert!(min_xv < 0.06, "fundamental modes have small x variation share (got min {min_xv:.3})");
    assert!(max_xv > 0.15, "higher lateral modes have significant x variation share (got max {max_xv:.3})");

    // Vertically asymmetric ridge-on-slab cross-section -> modes lack z-reflection symmetry -> `parity = "mixed"`.
    let m_asym = femcore::testkit::parts_mesh(
        &[
            femcore::testkit::part(-15e-6, 0.0, 15e-6, 4e-6, 1, None),
            femcore::testkit::part(-4e-6, 4e-6, 4e-6, 10e-6, 1, None),
        ],
        1.5e-6,
    );
    let mut p_asym = p_sym;
    p_asym.study = Study::Modes { n_modes: 3, f_search: 0.0, wavevector: 2.0 * PI / 30e-6 };
    let r_asym = run(&Mesh::from_solver_mesh(&m_asym).unwrap(), &p_asym, &femcore::progress::Progress::new()).unwrap();
    let has_mixed = (0..r_asym.solutions.len()).any(|i| scalar_text(&r_asym, &format!("parity {}", i + 1)) == "mixed");
    assert!(has_mixed, "asymmetric ridge-on-slab must yield 'mixed' vertical parity");
}

#[test]
fn repro_c2_1_arc_sweep_sms_static() {
    use femcore::meshing::request::{mesh_request_native, MeshRequest};
    use geom::model::SpineSeg;

    for (angle_deg, end_pt) in [
        (90.0_f64, (0.0, 1.0, 0.0)),
        (45.0_f64, (std::f64::consts::FRAC_1_SQRT_2, std::f64::consts::FRAC_1_SQRT_2, 0.0)),
    ] {
        let mut m = Model::new_3d();
        let prof = m.circle("prof", (0.0, 0.0), 0.05);
        let ring =
            m.sweep("ring", prof, vec![SpineSeg::arc((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0), angle_deg)]);
        m.overlay(&[("ring", ring)]);
        let req = MeshRequest { h: 0.03, ..MeshRequest::default() };
        let (ex_mesh, labels, ..) = mesh_request_native(&m.list, &req).expect("C2-1 arc sweep mesh");

        let start_id = labels
            .boundaries
            .iter()
            .find(|b| b.name == "ring.start")
            .unwrap_or_else(|| panic!("missing ring.start in {:?}", labels.boundaries))
            .id;
        let end_id = labels
            .boundaries
            .iter()
            .find(|b| b.name == "ring.end")
            .unwrap_or_else(|| panic!("missing ring.end in {:?}", labels.boundaries))
            .id;
        let _ = end_pt;

        for order in [1usize, 2usize] {
            let mut p = Problem::new(Study::Static, order);
            p.materials.set(1, "E", 100e9);
            p.materials.set(1, "nu", 0.3);
            p.bcs = vec![
                Bc { labels: vec![start_id], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } },
                Bc { labels: vec![end_id], kind: BcKind::Load([0.0, 0.0, -1.0e5]) },
            ];
            let res = run(&ex_mesh, &p, &femcore::progress::Progress::new())
                .unwrap_or_else(|e| panic!("C2-1 P{order} static sms on angle={angle_deg} Arc sweep: {e}"));
            let sol = &res.solutions[0];
            let umax = sol.field("u").unwrap().values.iter().fold(0.0_f64, |a, &x| a.max(x.abs()));
            assert!(
                umax.is_finite() && umax > 1e-6,
                "C2-1 angle={angle_deg} P{order} Arc sweep gave degenerate umax={umax:e}"
            );
            if order == 2 && (angle_deg - 90.0).abs() < 1e-6 {
                // Cross-check against identical CubicBezier quarter circle within 2%
                let mut m_bez = Model::new_3d();
                let p_bez = m_bez.circle("prof", (0.0, 0.0), 0.05);
                let kappa = 4.0 * (2.0_f64.sqrt() - 1.0) / 3.0;
                let r_bez = m_bez.sweep(
                    "ring",
                    p_bez,
                    vec![SpineSeg::cubic((1.0, 0.0, 0.0), (1.0, kappa, 0.0), (kappa, 1.0, 0.0), (0.0, 1.0, 0.0))],
                );
                m_bez.overlay(&[("ring", r_bez)]);
                let (bez_mesh, bez_labels, ..) = mesh_request_native(&m_bez.list, &req).expect("C2-1 CubicBezier mesh");
                let b_start = bez_labels.boundaries.iter().find(|b| b.name == "ring.start").unwrap().id;
                let b_end = bez_labels.boundaries.iter().find(|b| b.name == "ring.end").unwrap().id;
                let mut p_bez_prob = p.clone();
                p_bez_prob.bcs = vec![
                    Bc { labels: vec![b_start], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } },
                    Bc { labels: vec![b_end], kind: BcKind::Load([0.0, 0.0, -1.0e5]) },
                ];
                let res_bez = run(&bez_mesh, &p_bez_prob, &femcore::progress::Progress::new())
                    .expect("C2-1 CubicBezier reference");
                let umax_bez =
                    res_bez.solutions[0].field("u").unwrap().values.iter().fold(0.0_f64, |a, &x| a.max(x.abs()));
                assert!(
                    (umax - umax_bez).abs() / umax_bez < 0.02,
                    "C2-1 90-deg Arc deflection {umax:e} disagrees with CubicBezier {umax_bez:e}"
                );
            }
        }
    }
}

#[test]
fn f1_2_pure_solid_rotated_crystal_eigenfrequency_plane_generalized() {
    use femcore::material::Stiffness;
    use femcore::testkit::rect;

    // 2D rotated anisotropic Si slab under Study::Eigenfrequency + Plane::Generalized (3-DOF u_x, u_z, u_y):
    // Euler [30, 55, 20] activates off-diagonal C_{I4}, C_{I5}, coupling u_y to (u_x, u_z).
    let mesh = Mesh::from_solver_mesh(&rect(4.0e-3, 1.0e-3, 8, 4)).unwrap();
    let mut p = Problem::new(Study::Eigenfrequency { n_modes: 3, f_search: 0.0 }, 2);
    p.plane = Plane::Generalized;
    p.materials.default.insert("rho".into(), 2329.0);
    p.materials.aniso.insert(
        1,
        Anisotropy {
            stiffness: Some(Stiffness::Cubic { c11: 165.7e9, c12: 63.9e9, c44: 79.6e9 }),
            euler_deg: [30.0, 55.0, 20.0],
            ..Default::default()
        },
    );
    p.bcs.push(Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true, true, true], values: [0.0; 3] } });

    let mut p0 = p.clone();
    p0.materials.aniso.insert(
        1,
        Anisotropy {
            stiffness: Some(Stiffness::Cubic { c11: 165.7e9, c12: 63.9e9, c44: 79.6e9 }),
            euler_deg: [0.0, 0.0, 0.0],
            ..Default::default()
        },
    );
    let res0 = run(&mesh, &p0, &femcore::progress::Progress::new()).unwrap();
    let uy_share0 = res0
        .scalars
        .iter()
        .find_map(|(k, v)| match (k == "longitudinal share 1", v) {
            (true, Scalar::Num(x)) => Some(*x),
            _ => None,
        })
        .unwrap();
    assert!(uy_share0 < 1e-12 || uy_share0 > 1.0 - 1e-12, "unrotated Si must decouple u_y: {uy_share0}");

    let res = run(&mesh, &p, &femcore::progress::Progress::new()).unwrap();
    assert_eq!(res.study, "eigenfrequency");
    assert_eq!(res.solutions.len(), 3);
    assert!(res.solutions[0].fields.iter().any(|f| f.name == "Re uy"), "must include out-of-plane u_y");
    let uy_shares: Vec<f64> = (1..=3)
        .map(|j| {
            let key = format!("longitudinal share {j}");
            res.scalars
                .iter()
                .find_map(|(k, v)| match (k == &key, v) {
                    (true, Scalar::Num(x)) => Some(*x),
                    _ => None,
                })
                .expect("longitudinal (out-of-plane u_y) share")
        })
        .collect();
    assert!(
        uy_shares[0] > 1e-5 && uy_shares[0] < 0.9999,
        "rotated cubic cut must couple u_y on mode 1 (vs unrotated {uy_share0:e}): share={}",
        uy_shares[0]
    );
    assert!(
        uy_shares.iter().any(|&s| s > 1e-3 && s < 0.999),
        "rotated cubic cut must exhibit strong hybrid (ux, uz, uy) coupling across lowest 3 modes: {uy_shares:?}"
    );
}

#[test]
fn h3_1_pinned_roller_oblique_o4_3_bending_stretching_and_h3_7_prestress_solvers() {
    // 1. H3-1: Pinned (simply-supported) Euler-Bernoulli beam vs closed form f1 = (pi/(2 L^2)) * h * sqrt(E / (12 rho))
    let (l, h) = (100e-6_f64, 2.0e-6_f64);
    let (e, nu, rho) = (70e9_f64, 0.30_f64, 2700.0_f64);
    let beam = femcore::testkit::rect(l, h, 40, 2);
    let raw_beam = Mesh::from_solver_mesh(&beam).unwrap();

    let mut p_pin = Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: 0.0 }, 2);
    p_pin.plane = Plane::Stress;
    p_pin.thickness = 5e-6;
    p_pin.materials.set(1, "E", e);
    p_pin.materials.set(1, "nu", nu);
    p_pin.materials.set(1, "rho", rho);
    p_pin.bcs = vec![Bc { labels: vec![1, 4], kind: BcKind::Pinned }];
    let r_pin = run(&raw_beam, &p_pin, &femcore::progress::Progress::new()).unwrap();
    let f_pin = r_pin.solutions[0].value.unwrap();
    let f_eb_pinned = (PI / (2.0 * l * l)) * h * (e / (12.0 * rho)).sqrt();
    let rel_eb = (f_pin - f_eb_pinned).abs() / f_eb_pinned;
    assert!(
        rel_eb < 2e-3,
        "H3-1 pinned beam f1 = {f_pin:.2} Hz vs Euler-Bernoulli pinned {f_eb_pinned:.2} Hz (rel {rel_eb:.2e})"
    );

    // 2. H3-1 + O4-3 + H3-7: Prestressed pinned strip, bending vs stretching shares, and amg_lobpcg + mixed_fp32
    let sigma_x = 400e6_f64;
    let (l_strip, h_strip) = (250e-6_f64, 0.5e-6_f64);
    let strip = femcore::testkit::rect(l_strip, h_strip, 50, 1);
    let raw_strip = Mesh::from_solver_mesh(&strip).unwrap();
    let make_prestressed = |solver: &str| {
        let mut p = Problem::new(Study::Eigenfrequency { n_modes: 2, f_search: 0.0 }, 2).with_prestress(true);
        p.plane = Plane::Stress;
        p.thickness = 5e-6;
        p.eigen_solver = solver.into();
        p.materials.set(1, "E", e);
        p.materials.set(1, "nu", nu);
        p.materials.set(1, "rho", rho);
        p.materials.aniso.insert(
            1,
            Anisotropy { residual_stress: Some(Tensor::Diagonal { x: sigma_x, y: 0.0, z: 0.0 }), ..Default::default() },
        );
        p.bcs = vec![Bc { labels: vec![1, 4], kind: BcKind::Pinned }];
        p
    };
    let r_dir = run(&raw_strip, &make_prestressed("direct"), &femcore::progress::Progress::new()).unwrap();
    let r_amg = run(&raw_strip, &make_prestressed("amg_lobpcg"), &femcore::progress::Progress::new()).unwrap();
    let r_fp32 = run(&raw_strip, &make_prestressed("mixed_fp32"), &femcore::progress::Progress::new()).unwrap();

    let f_ps_dir = r_dir.solutions[0].value.unwrap();
    let f_ps_amg = r_amg.solutions[0].value.unwrap();
    let f_ps_fp32 = r_fp32.solutions[0].value.unwrap();
    let f_ps_ref = (1.0 / (2.0 * l_strip))
        * (sigma_x / rho + (PI * PI * e * h_strip * h_strip) / (12.0 * rho * l_strip * l_strip)).sqrt();
    assert!(
        (f_ps_dir - f_ps_ref).abs() / f_ps_ref < 5e-3,
        "prestressed pinned strip {f_ps_dir:.2} vs analytical {f_ps_ref:.2}"
    );
    assert!(
        (f_ps_amg - f_ps_dir).abs() / f_ps_dir < 1e-4,
        "H3-7 prestressed amg_lobpcg {f_ps_amg:.2} vs direct {f_ps_dir:.2}"
    );
    assert!(
        (f_ps_fp32 - f_ps_dir).abs() / f_ps_dir < 1e-4,
        "H3-7 prestressed mixed_fp32 {f_ps_fp32:.2} vs direct {f_ps_dir:.2}"
    );

    // O4-3: Flexural mode 1 must be overwhelmingly bending (not stretching), and bend + stretch == elastic share.
    let e_el = scalar_num(&r_dir, "elastic energy share 1");
    let e_bend = scalar_num(&r_dir, "bending energy share 1");
    let e_stretch = scalar_num(&r_dir, "stretching energy share 1");
    assert!(
        (e_bend + e_stretch - e_el).abs() < 1e-11,
        "bending ({e_bend}) + stretching ({e_stretch}) must equal elastic ({e_el})"
    );
    assert!(
        e_bend > 0.90 * e_el && e_stretch < 0.10 * e_el,
        "flexural mode must be bending-dominated: bend={e_bend:.5}, stretch={e_stretch:.5}, el={e_el:.5}"
    );
    assert_mode_scalar_meta(&r_dir, "bending energy share", 0, "");
    assert_mode_scalar_meta(&r_dir, "stretching energy share", 0, "");

    // Verify pure stretching (short wide bar under axial compression/tension fixed on rollers so fundamental is longitudinal)
    let rod = femcore::testkit::rect(100e-6, 10e-6, 16, 4);
    let raw_rod = Mesh::from_solver_mesh(&rod).unwrap();
    let mut p_rod = Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: 0.0 }, 2).with_prestress(true);
    p_rod.plane = Plane::Stress;
    p_rod.materials.set(1, "E", e);
    p_rod.materials.set(1, "nu", nu);
    p_rod.materials.set(1, "rho", rho);
    p_rod.materials.aniso.insert(
        1,
        Anisotropy { residual_stress: Some(Tensor::Diagonal { x: 10e6, y: 0.0, z: 0.0 }), ..Default::default() },
    );
    // Clamp u_z on top/bottom via rollers so lowest mode is pure axial stretching!
    p_rod.bcs = vec![Bc { labels: vec![1], kind: BcKind::Roller }, Bc { labels: vec![2, 3], kind: BcKind::Roller }];
    let r_rod = run(&raw_rod, &p_rod, &femcore::progress::Progress::new()).unwrap();
    let rod_el = scalar_num(&r_rod, "elastic energy share 1");
    let rod_stretch = scalar_num(&r_rod, "stretching energy share 1");
    let rod_bend = scalar_num(&r_rod, "bending energy share 1");
    assert!(
        (rod_stretch + rod_bend - rod_el).abs() < 1e-11 && rod_stretch > 0.95 * rod_el,
        "axial rod mode must be stretching-dominated: stretch={rod_stretch:.5}, bend={rod_bend:.5}, el={rod_el:.5}"
    );

    // 3. H3-1: Oblique 45-degree roller support: tangential sliding allowed while normal displacement u . n == 0!
    let mut m_rot = Model::new_2d();
    // Square [0, 1] x [0, 1] rotated 45 deg around origin: vertices (0,0), (s, s), (0, 2s), (-s, s) where s = 1/sqrt(2)
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let body =
        m_rot.polygon_named("bar", &[(0.0, 0.0), (s, s), (0.0, 2.0 * s), (-s, s)], &["base", "right", "top", "left"]);
    m_rot.overlay(&[("bar", body)]);
    let g_rot = mesh_geom_2d(evaluate(&m_rot.list).unwrap(), &GeomMeshOpts::new(0.2)).unwrap();
    let mut bnd_ids = BTreeMap::new();
    for b in &g_rot.labels.boundaries {
        bnd_ids.insert(b.name.clone(), b.id);
    }
    let l_base = bnd_ids["bar.base"];
    let l_right = bnd_ids["bar.right"];
    let l_top = bnd_ids["bar.top"];
    let l_left = bnd_ids["bar.left"];
    let raw_rot = Mesh::from_solver_mesh(&g_rot.mesh).unwrap();
    let mut p_obl = Problem::new(Study::Static, 2);
    p_obl.materials.set(1, "E", e);
    p_obl.materials.set(1, "nu", nu);
    p_obl.bcs = vec![
        Bc { labels: vec![l_left], kind: BcKind::Roller },
        Bc { labels: vec![l_base, l_top], kind: BcKind::Roller },
        Bc { labels: vec![l_right], kind: BcKind::Load([1.0e6 * s, 0.0, 1.0e6 * s]) }, // pure tangential push along +t=(s,s)
    ];
    let r_obl = run(&raw_rot, &p_obl, &femcore::progress::Progress::new()).unwrap();
    let uf = r_obl.solutions[0].field("u").unwrap();
    // On l_base (tangential to +t = (s, s), normal n = (s, -s)): u . n must vanish while u . t > 0!
    // Field::vector("u") stores interleaved [u_x[dof], u_z[dof]].
    let base_dofs = femcore::fem::boundary_dofs(&g_rot.mesh, &[l_base], 2);
    let mut max_un = 0.0_f64;
    let mut max_ut = 0.0_f64;
    for &dof in &base_dofs {
        let ux = uf.values[2 * dof];
        let uz = uf.values[2 * dof + 1];
        let un = (s * ux - s * uz).abs();
        let ut = (s * ux + s * uz).abs();
        max_un = max_un.max(un);
        max_ut = max_ut.max(ut);
    }
    assert!(
        max_ut > 1e-6 && max_un < 1e-12 * max_ut,
        "45-deg oblique roller failed: max |u.n|={max_un:.3e}, max |u.t|={max_ut:.3e}"
    );
}
