// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Quantitative PR 2 capability verification for `nyx-ems`:
//! 1. `O3-1`: Faraday-consistent magnetic fields (`|H|`, `Re Hx..Hz`, complex `Hx..Hz` `"A/m"`)
//!    across `modes` (real & complex, simplex & mixed), `axisymmetric_modes` (simplex & mixed),
//!    `cavity` / `driven`, and `Ems::fields()` metadata.
//! 2. `FR-S2-1` / `O1-4`: Normal-metal `surface_impedance` from bulk `sigma` & `mu_r`
//!    (`Z_s = (1 + i) sqrt(omega mu_0 mu_r / (2 sigma))`), library & inline material lookup,
//!    `spec_exports`, validation guards, 1-step fixed-point `Z_s(f_mode)` update from detuned
//!    `f_search` in both `cavity` and `axisymmetric_modes`, and the `S2_TE101_copper` reactive
//!    shift `-f/(2Q)` + Pozar `Q_0` benchmark.
//! 3. `G7-3`: Lossy homogeneous isotropic adjacent medium on `diffraction_port` (`eps_r` complex,
//!    outgoing/attenuating branch `Im beta <= 0`, `Re Y_h` power-wave normalization, PROM sweep)
//!    against closed-form complex Fresnel / transfer-matrix reflection and transmission.

use crate::common;
use femcore::linalg::csr::{c, C};
use femcore::material::Library;
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::mesh::SimplexMesh;
use femcore::props::Periodic;
use nyx_ems::{solve_waveguide_mixed, DiffractionPortBc, Ems, Problem, Study, SurfaceImpedanceBc, C0};
use nyx_physics::testkit::{cell_fields_reproduce_the_plot_fields, cell_fields_reproduce_the_plot_fields_mixed};
use nyx_physics::{
    discretise_mixed, validate_spec, BcSpec, Ctx, DrivenPortData, Error, LabelResolver, MaterialAssign, Mesh, Physics,
    PreparedMesh, ProblemSpec,
};
use serde_json::json;
use std::collections::BTreeSet;
use std::f64::consts::PI;
use std::sync::Arc;

const MU0: f64 = 4.0e-7 * PI;

struct BoxResolver;

impl LabelResolver for BoxResolver {
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
        match region {
            "air" | "cavity" | "interior" | "vacuum" => Ok(vec![1]),
            "copper_wall" => Ok(vec![2]),
            _ => Err(Error::invalid(format!("unknown region '{region}'"))),
        }
    }
    fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
        match selector {
            "all" | "walls" => Ok(vec![1, 2, 3, 4, 5, 6]),
            _ => Err(Error::invalid(format!("unknown boundary '{selector}'"))),
        }
    }
}

fn field_names(r: &nyx_physics::SolveResult, sol: usize) -> BTreeSet<String> {
    r.solutions[sol].fields.iter().map(|f| f.name.clone()).collect()
}

fn cell_field_names(r: &nyx_physics::SolveResult, sol: usize) -> BTreeSet<String> {
    r.solutions[sol].cell_fields.iter().map(|f| f.name.clone()).collect()
}

fn build_mixed_tri_quad_rect(a: f64, b: f64, nx_tri: usize, nx_quad: usize, ny: usize) -> Mesh {
    let nx = nx_tri + nx_quad;
    let mut cm = CellMesh::<2>::new();
    let idx = |ix: usize, iy: usize| -> u32 { (iy * (nx + 1) + ix) as u32 };
    for iy in 0..=ny {
        let z = (iy as f64 / ny as f64) * b;
        for ix in 0..=nx {
            let x = (ix as f64 / nx as f64) * a;
            cm.points.push([x, z]);
        }
    }
    for iy in 0..ny {
        for ix in 0..nx_tri {
            let (v00, v10, v11, v01) = (idx(ix, iy), idx(ix + 1, iy), idx(ix + 1, iy + 1), idx(ix, iy + 1));
            cm.push_cell(CellType::Tri, &[v00, v10, v11], 1);
            cm.push_cell(CellType::Tri, &[v00, v11, v01], 1);
        }
        for ix in nx_tri..nx {
            cm.push_cell(CellType::Quad, &[idx(ix, iy), idx(ix + 1, iy), idx(ix + 1, iy + 1), idx(ix, iy + 1)], 1);
        }
    }
    for ix in 0..nx {
        cm.push_facet(&[idx(ix, 0), idx(ix + 1, 0)], 2);
        cm.push_facet(&[idx(ix, ny), idx(ix + 1, ny)], 3);
    }
    for iy in 0..ny {
        cm.push_facet(&[idx(0, iy), idx(0, iy + 1)], 1);
        cm.push_facet(&[idx(nx, iy), idx(nx, iy + 1)], 4);
    }
    Mesh::D2(cm)
}

/// Kuhn 6-tet periodic brick mesh `[0, a] x [0, a] x [0, z1 + z2]` with labels:
/// `1` (`z in [0, z1]`), `2` (`z in [z1, z1 + z2]`); periodic faces `1 <-> 2` (`x`), `3 <-> 4` (`y`),
/// bottom `5` (`z = 0`), top `6` (`z = z1 + z2`).
fn two_layer_periodic_cell(a: f64, z1: f64, z2: f64, nxy: usize, nz1: usize, nz2: usize) -> SimplexMesh {
    let nz = nz1 + nz2;
    let mut z_coords = Vec::with_capacity(nz + 1);
    for iz in 0..=nz1 {
        z_coords.push((iz as f64 / nz1 as f64) * z1);
    }
    for iz in 1..=nz2 {
        z_coords.push(z1 + (iz as f64 / nz2 as f64) * z2);
    }
    let mut pts = Vec::with_capacity((nxy + 1) * (nxy + 1) * (nz + 1) * 3);
    let vid = |ix: usize, iy: usize, iz: usize| -> u32 { ((iz * (nxy + 1) + iy) * (nxy + 1) + ix) as u32 };
    for &z in &z_coords {
        for iy in 0..=nxy {
            let y = (iy as f64 / nxy as f64) * a;
            for ix in 0..=nxy {
                let x = (ix as f64 / nxy as f64) * a;
                pts.extend_from_slice(&[x, y, z]);
            }
        }
    }
    let pt3 = |pts: &[f64], v: u32| -> [f64; 3] {
        let i = v as usize * 3;
        [pts[i], pts[i + 1], pts[i + 2]]
    };
    let orient_tet = |pts: &[f64], mut t: [u32; 4]| -> [u32; 4] {
        let p = [pt3(pts, t[0]), pt3(pts, t[1]), pt3(pts, t[2]), pt3(pts, t[3])];
        let sub = |u: [f64; 3], v: [f64; 3]| [u[0] - v[0], u[1] - v[1], u[2] - v[2]];
        let (a, b, c_v) = (sub(p[1], p[0]), sub(p[2], p[0]), sub(p[3], p[0]));
        let det = a[0] * (b[1] * c_v[2] - b[2] * c_v[1]) - a[1] * (b[0] * c_v[2] - b[2] * c_v[0])
            + a[2] * (b[0] * c_v[1] - b[1] * c_v[0]);
        if det < 0.0 {
            t.swap(2, 3);
        }
        t
    };
    // 6 permutations of axes (0, 1, 2) -> Kuhn simplex decomposition of unit cube
    const PERMS: [[usize; 3]; 6] = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
    let mut cells = Vec::new();
    let mut cell_label = Vec::new();
    let mut facets = Vec::new();
    let mut facet_label = Vec::new();
    for iz in 0..nz {
        let dom = if iz < nz1 { 1 } else { 2 };
        for iy in 0..nxy {
            for ix in 0..nxy {
                for &perm in &PERMS {
                    let mut cur = [ix, iy, iz];
                    let mut verts = [vid(cur[0], cur[1], cur[2]); 4];
                    for (k, &axis) in perm.iter().enumerate() {
                        cur[axis] += 1;
                        verts[k + 1] = vid(cur[0], cur[1], cur[2]);
                    }
                    let tet = orient_tet(&pts, verts);
                    cells.extend_from_slice(&tet);
                    cell_label.push(dom);
                }
            }
        }
    }
    // Periodic boundary triangles matching Kuhn face diagonals (diagonal (u0,v0)-(u1,v1))
    for iz in 0..nz {
        for iy in 0..nxy {
            for (ix, lbl) in [(0, 1), (nxy, 2)] {
                let (v00, v10, v11, v01) =
                    (vid(ix, iy, iz), vid(ix, iy + 1, iz), vid(ix, iy + 1, iz + 1), vid(ix, iy, iz + 1));
                facets.extend_from_slice(&[v00, v10, v11]);
                facet_label.push(lbl);
                facets.extend_from_slice(&[v00, v11, v01]);
                facet_label.push(lbl);
            }
        }
        for ix in 0..nxy {
            for (iy, lbl) in [(0, 3), (nxy, 4)] {
                let (v00, v10, v11, v01) =
                    (vid(ix, iy, iz), vid(ix + 1, iy, iz), vid(ix + 1, iy, iz + 1), vid(ix, iy, iz + 1));
                facets.extend_from_slice(&[v00, v10, v11]);
                facet_label.push(lbl);
                facets.extend_from_slice(&[v00, v11, v01]);
                facet_label.push(lbl);
            }
        }
    }
    for iy in 0..nxy {
        for ix in 0..nxy {
            for (iz, lbl) in [(0, 5), (nz, 6)] {
                let (v00, v10, v11, v01) =
                    (vid(ix, iy, iz), vid(ix + 1, iy, iz), vid(ix + 1, iy + 1, iz), vid(ix, iy + 1, iz));
                facets.extend_from_slice(&[v00, v10, v11]);
                facet_label.push(lbl);
                facets.extend_from_slice(&[v00, v11, v01]);
                facet_label.push(lbl);
            }
        }
    }
    SimplexMesh::new(3, pts, cells, cell_label, facets, facet_label)
}

fn cell_field_vec(r: &nyx_physics::SolveResult, sol: usize, name: &str) -> Vec<C> {
    let cf = r.solutions[sol]
        .cell_fields
        .iter()
        .find(|f| f.name == name)
        .unwrap_or_else(|| panic!("missing cell_field '{name}'"));
    if cf.im.is_empty() {
        cf.re.iter().map(|&x| c(x, 0.0)).collect()
    } else {
        cf.re.iter().zip(&cf.im).map(|(&re, &im)| c(re, im)).collect()
    }
}

/// Exact analytical 2-layer normal/oblique Fresnel `(r, t)` for TE/TM waves across interface
/// between half-spaces `1` (`eps1`) and `2` (`eps2`) at transverse wavevector `kt`.
fn complex_interface_rt(eps1: C, eps2: C, omega: f64, kt: f64, te: bool) -> (C, C, C, C, C, C) {
    let branch = |z: C| -> C {
        let mut s = z.sqrt();
        if s.im > 0.0 || (s.im == 0.0 && s.re < 0.0) {
            s = -s;
        }
        s
    };
    let k0 = omega / C0;
    let b1 = branch(eps1 * (k0 * k0) - c(kt * kt, 0.0));
    let b2 = branch(eps2 * (k0 * k0) - c(kt * kt, 0.0));
    let y1 = if te { b1 / c(omega * MU0, 0.0) } else { eps1 * c(omega / (MU0 * C0 * C0), 0.0) / b1 };
    let y2 = if te { b2 / c(omega * MU0, 0.0) } else { eps2 * c(omega / (MU0 * C0 * C0), 0.0) / b2 };
    let r = (y1 - y2) / (y1 + y2);
    let t = (y1 * 2.0) / (y1 + y2);
    (r, t, b1, b2, y1, y2)
}

#[test]
fn o3_1_field_descriptors_include_h_across_modal_and_driven_studies() {
    for (study, comps) in [
        ("modes", ["|H|", "Hx", "Hy", "Hz"]),
        ("axisymmetric_modes", ["|H|", "Re Hx", "Re Hy", "Re Hz"]),
        ("cavity", ["|H|", "Re Hx", "Re Hy", "Re Hz"]),
        ("driven", ["|H|", "Re Hx", "Re Hy", "Re Hz"]),
    ] {
        let descs = Ems.fields(study);
        for want in comps {
            let d = descs
                .iter()
                .find(|fd| fd.name == want)
                .unwrap_or_else(|| panic!("Ems::fields({study:?}) missing '{want}'"));
            assert_eq!(d.unit, "A/m", "{study}:{want} unit mismatch");
        }
    }
}

#[test]
fn o3_1_modes_emits_faraday_consistent_magnetic_fields_simplex_and_mixed() {
    // WR/air rectangular waveguide: 30 x 15 mm, f = 12 GHz, TE10 (fc = 5 GHz)
    let (a, b, freq) = (0.03, 0.015, 12.0e9);
    let fc = C0 / (2.0 * a);
    let neff_exact = (1.0 - (fc / freq).powi(2)).sqrt();
    let eta0 = MU0 * C0;
    let hx_peak_exact = neff_exact / eta0;
    let hy_peak_exact = (fc / freq) / eta0;

    // 1. Real modes on simplex mesh
    let mesh = common::rect(a, b, 20, 10);
    let mut p = common::emw();
    p.materials.default.insert("eps_r".into(), 1.0);
    p.study = Study::Modes { freq, n_target: neff_exact + 0.02, evanescent: false, n_modes: 1 };
    let r_real = common::solve(&mesh, &p).unwrap();
    cell_fields_reproduce_the_plot_fields(&mesh, &r_real);
    assert_eq!(
        field_names(&r_real, 0),
        ["|E|", "|Exz|", "|Ey|", "Ex", "Ey", "Ez", "|H|", "Hx", "Hy", "Hz"].into_iter().map(String::from).collect()
    );
    assert_eq!(
        cell_field_names(&r_real, 0),
        ["Ex", "Ey", "Ez", "Hx", "Hy", "Hz"].into_iter().map(String::from).collect()
    );
    for cf in &r_real.solutions[0].cell_fields {
        assert!(cf.im.is_empty(), "real propagating mode cell_field '{}' must keep im empty", cf.name);
    }
    for name in ["Hx", "Hy", "Hz"] {
        assert_eq!(r_real.solutions[0].cell_fields.iter().find(|f| f.name == name).unwrap().unit, "A/m");
    }
    let ez = cell_field_vec(&r_real, 0, "Ez");
    let hx = cell_field_vec(&r_real, 0, "Hx");
    let hy = cell_field_vec(&r_real, 0, "Hy");
    let hz = cell_field_vec(&r_real, 0, "Hz");
    let max_norm = |v: &[C]| v.iter().map(|z| z.norm()).fold(0.0_f64, f64::max);
    let hx_peak = max_norm(&hx);
    let hy_peak = max_norm(&hy);
    let hz_peak = max_norm(&hz);
    assert!(
        ((hx_peak - hx_peak_exact) / hx_peak_exact).abs() < 2e-3,
        "TE10 max |Hx| = {hx_peak:.6e} vs exact {hx_peak_exact:.6e}"
    );
    assert!(
        ((hy_peak - hy_peak_exact) / hy_peak_exact).abs() < 5e-3,
        "TE10 max |Hy| = {hy_peak:.6e} vs exact {hy_peak_exact:.6e}"
    );
    assert!(hz_peak < 5e-3 * hx_peak, "TE10 spurious Hz = {hz_peak:.3e} vs Hx = {hx_peak:.3e}");
    // Verify forward Poynting flux S_y = 0.5 Re(Ez Hx^* - Ex Hz^*) > 0 everywhere nonzero
    let sy_sum: f64 = ez.iter().zip(&hx).map(|(&e, &h)| 0.5 * (e * h.conj()).re).sum();
    assert!(sy_sum > 0.0, "expected positive +y TE10 Poynting flux, got {sy_sum:.3e}");
    // Real propagating mode keeps Hy in quadrature real-signed convention (im empty)
    assert!(r_real.solutions[0].cell_fields.iter().find(|f| f.name == "Hy").unwrap().im.is_empty());

    // 2. Complex waveguide solver with loss + non-unit permeability mu_r = 2.5
    let mut p_c = p.clone();
    p_c.materials.default.insert("eps_r".into(), 2.0);
    p_c.materials.default.insert("eps_r_im".into(), 0.02);
    p_c.materials.default.insert("mu_r".into(), 2.5);
    p_c.study = Study::Modes { freq, n_target: (5.0_f64).sqrt(), evanescent: false, n_modes: 1 };
    let r_cplx = common::solve(&mesh, &p_c).unwrap();
    cell_fields_reproduce_the_plot_fields(&mesh, &r_cplx);
    assert_eq!(
        field_names(&r_cplx, 0),
        ["|E|", "|Exz|", "|Ey|", "Re Ex", "Re Ey", "Re Ez", "|H|", "Re Hx", "Re Hy", "Re Hz", "Q_opt"]
            .into_iter()
            .map(String::from)
            .collect()
    );
    let ne_c = c(r_cplx.solutions[0].eigenvalue.unwrap()[0], r_cplx.solutions[0].eigenvalue.unwrap()[1]);
    let hx_c_exact = ((c(2.0 * 2.5, -0.02 * 2.5) - c((fc / freq).powi(2), 0.0)).sqrt() / (2.5 * eta0)).norm();
    assert!((ne_c.norm() / (2.5 * eta0) - hx_c_exact).abs() < 1e-3);
    let hx_c_peak = max_norm(&cell_field_vec(&r_cplx, 0, "Hx"));
    assert!(
        ((hx_c_peak - hx_c_exact) / hx_c_exact).abs() < 5e-3,
        "lossy mu_r=2.5 max |Hx| = {hx_c_peak:.6e} vs {hx_c_exact:.6e}"
    );

    // 3. Mixed Tri+Quad 2D waveguide (real & complex)
    let mixed_mesh = build_mixed_tri_quad_rect(a, b, 6, 6, 6);
    let mixed = discretise_mixed(&mixed_mesh).unwrap();
    let r_mix = solve_waveguide_mixed(&mixed_mesh, &mixed, &p).unwrap();
    cell_fields_reproduce_the_plot_fields_mixed(&mixed, &r_mix);
    let r_mix_c = solve_waveguide_mixed(&mixed_mesh, &mixed, &p_c).unwrap();
    cell_fields_reproduce_the_plot_fields_mixed(&mixed, &r_mix_c);
    let hx_mix_peak =
        cell_field_vec(&r_mix, 0, "Hx").into_iter().filter(|z| z.is_finite()).map(|z| z.norm()).fold(0.0_f64, f64::max);
    assert!(
        ((hx_mix_peak - hx_peak_exact) / hx_peak_exact).abs() < 5e-3,
        "mixed TE10 max |Hx| = {hx_mix_peak:.6e} vs {hx_peak_exact:.6e}"
    );
}

#[test]
fn o3_1_axisymmetric_tm010_and_m1_magnetic_fields_simplex_and_mixed() {
    // Cylindrical pillbox cavity R = 30 mm, L = 40 mm: TM010 (m = 0) has exact
    // f_010 = c * chi_01 / (2 pi R) and H_theta(r) = i / eta0 * J_1(chi_01 * r / R), max |E_z| = 1 =>
    // max |H_y| = J_1(1.84118378) / eta0 = 0.58186522 / eta0.
    let (r_max, l_cav) = (0.03, 0.04);
    let chi_01 = 2.404_825_557_695_773;
    let f_010 = C0 * chi_01 / (2.0 * PI * r_max);
    let eta0 = MU0 * C0;
    let htheta_peak_exact = 0.581_865_224_6 / eta0;

    let mesh = common::rect(r_max, l_cav, 10, 8);
    let mut p = Problem::new(Study::AxisymmetricModes { f_search: 0.99 * f_010, azimuthal_order: 0, n_modes: 1 }, 2);
    p.materials.default.insert("eps_r".into(), 1.0);
    // Keep axis r = 0 (label 1 in rect) open via PMC; PEC on end plates & outer cylindrical wall (2, 3, 4)
    p.pec = vec![2, 3, 4];
    p.pmc = vec![1];
    let r_axi = common::solve(&mesh, &p).unwrap();
    cell_fields_reproduce_the_plot_fields(&mesh, &r_axi);
    assert_eq!(
        field_names(&r_axi, 0),
        ["|E|", "Re Ex", "Re Ey", "Re Ez", "|H|", "Re Hx", "Re Hy", "Re Hz"].into_iter().map(String::from).collect()
    );
    assert_eq!(
        cell_field_names(&r_axi, 0),
        ["Ex", "Ey", "Ez", "Hx", "Hy", "Hz"].into_iter().map(String::from).collect()
    );
    let f_num = r_axi.solutions[0].value.unwrap();
    assert!(((f_num - f_010) / f_010).abs() < 2e-3, "TM010 freq {f_num:.6e} vs {f_010:.6e}");
    let hy = cell_field_vec(&r_axi, 0, "Hy");
    let hx = cell_field_vec(&r_axi, 0, "Hx");
    let hz = cell_field_vec(&r_axi, 0, "Hz");
    let hy_peak = hy.iter().map(|z| z.norm()).fold(0.0_f64, f64::max);
    let hx_peak = hx.iter().map(|z| z.norm()).fold(0.0_f64, f64::max);
    let hz_peak = hz.iter().map(|z| z.norm()).fold(0.0_f64, f64::max);
    assert!(
        ((hy_peak - htheta_peak_exact) / htheta_peak_exact).abs() < 3e-3,
        "axisym TM010 max |Hy| = {hy_peak:.6e} vs exact {htheta_peak_exact:.6e}"
    );
    assert!(hx_peak < 1e-4 * hy_peak && hz_peak < 1e-4 * hy_peak, "TM010 H_r/H_z should vanish");
    // Verify H_theta / E_z is 90 deg out of phase (|Re Hy| << |Im Hy|)
    let hy_re = hy.iter().map(|z| z.re.abs()).fold(0.0_f64, f64::max);
    assert!(hy_re < 1e-4 * hy_peak, "TM010 Re(Hy) should vanish relative to Im(Hy)");

    // Mixed Tri+Quad axisymmetric verification on the same geometry
    let mixed_mesh = build_mixed_tri_quad_rect(r_max, l_cav, 5, 5, 8);
    let mixed = discretise_mixed(&mixed_mesh).unwrap();
    let r_mix = nyx_ems::solve_axisymmetric_mixed(&mixed_mesh, &mixed, &p).unwrap();
    cell_fields_reproduce_the_plot_fields_mixed(&mixed, &r_mix);
    let hy_mix_peak =
        cell_field_vec(&r_mix, 0, "Hy").into_iter().filter(|z| z.is_finite()).map(|z| z.norm()).fold(0.0_f64, f64::max);
    assert!(
        ((hy_mix_peak - htheta_peak_exact) / htheta_peak_exact).abs() < 5e-3,
        "mixed axisym TM010 max |Hy| = {hy_mix_peak:.6e} vs exact {htheta_peak_exact:.6e}"
    );

    // Non-zero azimuthal order m = 1 mode emits finite Hx, Hy, Hz consistently
    let mut p_m1 = p.clone();
    p_m1.study = Study::AxisymmetricModes { f_search: 4.5e9, azimuthal_order: 1, n_modes: 1 };
    let r_m1 = common::solve(&mesh, &p_m1).unwrap();
    cell_fields_reproduce_the_plot_fields(&mesh, &r_m1);
    let h_tot_m1 = cell_field_vec(&r_m1, 0, "Hx")
        .iter()
        .zip(&cell_field_vec(&r_m1, 0, "Hz"))
        .map(|(x, z)| x.norm().max(z.norm()))
        .fold(0.0_f64, f64::max);
    assert!(h_tot_m1 > 1e-4, "m=1 cylindrical mode must emit non-zero H_r/H_z");
}

#[test]
fn ax_mech_7_axisymmetric_mixed_domain_energy_shares() {
    let (r0, r_out, h) = (0.01, 0.09, 0.04);
    let (nx_tri, nx_quad, ny) = (4usize, 4usize, 4usize);
    let nx = nx_tri + nx_quad;
    let mut cm = CellMesh::<2>::new();
    let idx = |ix: usize, iy: usize| -> u32 { (iy * (nx + 1) + ix) as u32 };
    for iy in 0..=ny {
        let z = (iy as f64 / ny as f64) * h;
        for ix in 0..=nx {
            let r = r0 + (ix as f64 / nx as f64) * (r_out - r0);
            cm.points.push([r, z]);
        }
    }
    for iy in 0..ny {
        for ix in 0..nx_tri {
            let (v00, v10, v11, v01) = (idx(ix, iy), idx(ix + 1, iy), idx(ix + 1, iy + 1), idx(ix, iy + 1));
            cm.push_cell(CellType::Tri, &[v00, v10, v11], 1);
            cm.push_cell(CellType::Tri, &[v00, v11, v01], 1);
        }
        for ix in nx_tri..nx {
            cm.push_cell(CellType::Quad, &[idx(ix, iy), idx(ix + 1, iy), idx(ix + 1, iy + 1), idx(ix, iy + 1)], 2);
        }
    }
    for ix in 0..nx {
        cm.push_facet(&[idx(ix, 0), idx(ix + 1, 0)], 2);
        cm.push_facet(&[idx(ix, ny), idx(ix + 1, ny)], 3);
    }
    for iy in 0..ny {
        cm.push_facet(&[idx(0, iy), idx(0, iy + 1)], 1);
        cm.push_facet(&[idx(nx, iy), idx(nx, iy + 1)], 4);
    }
    let mixed_mesh = Mesh::D2(cm);
    let mixed = discretise_mixed(&mixed_mesh).unwrap();
    let mut p = Problem::new(Study::AxisymmetricModes { f_search: 1.2e9, azimuthal_order: 2, n_modes: 1 }, 2);
    p.materials.set(1, "eps_r", 12.0);
    p.materials.set(2, "eps_r", 1.0);
    p.pec = vec![1, 2, 3, 4];
    let res = nyx_ems::solve_axisymmetric_mixed(&mixed_mesh, &mixed, &p).unwrap();
    let s1 = res.scalar("share in domain 1 1").expect("mixed share in domain 1 1");
    let s2 = res.scalar("share in domain 2 1").expect("mixed share in domain 2 1");
    assert!((0.0..=1.0).contains(&s1) && (0.0..=1.0).contains(&s2), "mixed shares out of [0,1]: {s1}, {s2}");
    assert!(((s1 + s2) - 1.0).abs() < 1e-6, "mixed shares must sum to 1.0: {s1} + {s2}");
    assert!(s1 > 0.5, "expected core domain 1 dominant mode in mixed solver: s1={s1}, s2={s2}");
}

#[test]
fn fr_s2_1_copper_te101_cavity_shift_q_material_and_fixed_point() {
    // S2_TE101_copper: 40 x 20 x 50 mm box (y = 50 mm, x = 40 mm, z = 20 mm -> TE101 at ~4.7996 GHz), sigma = 5.8e7 S/m
    let (a, b, d): (f64, f64, f64) = (0.04, 0.02, 0.05);
    let sigma = 5.8e7;
    let eta0 = MU0 * C0;
    let k_te101 = PI * ((1.0 / a).powi(2) + (1.0 / d).powi(2)).sqrt();
    let f_pec = C0 * k_te101 / (2.0 * PI);
    let omega_pec = 2.0 * PI * f_pec;
    let rs_exact = (omega_pec * MU0 / (2.0 * sigma)).sqrt();
    // Pozar Eq. 6.51 for TE101 on (a, b, d) where n=0 along b
    let q0_exact = (k_te101 * a * d).powi(3) * b * eta0
        / (2.0 * PI * PI * rs_exact * (2.0 * a.powi(3) * b + 2.0 * b * d.powi(3) + a.powi(3) * d + a * d.powi(3)));
    let df_shift_exact = -f_pec / (2.0 * q0_exact);

    let mesh_raw = common::block(a, d, b, 6, 7, 3);
    let exchange = Arc::new(Mesh::from_solver_mesh(&mesh_raw).unwrap());
    let pm = Arc::new(PreparedMesh::new(exchange.clone()));

    // First solve exact PEC baseline on same mesh to isolate reactive wall-inductance shift cleanly
    let mut spec_pec = ProblemSpec::new("ems", 2, "cavity");
    spec_pec.study.params = json!({ "n_modes": 1, "f_search": f_pec });
    spec_pec.materials.insert("cavity".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
    let r_pec = Ems.solve_prepared(&pm, &spec_pec, &mut Ctx::new(&BoxResolver)).unwrap();
    let f_pec_fem = r_pec.solutions[0].value.unwrap();

    // Direct sigma=5.8e7 via JSON ProblemSpec + validate_spec + spec_exports check
    let mut spec_cu = spec_pec.clone();
    spec_cu.bcs.push(BcSpec {
        on: "walls".into(),
        kind: "surface_impedance".into(),
        params: json!({ "sigma": sigma }),
    });
    validate_spec(&Ems, &spec_cu).unwrap();
    let exports = Ems.spec_exports(&spec_cu, None);
    assert!(exports.iter().any(|l| l.field == "ems.Q_opt"), "sigma > 0 must export Q_opt heat source");

    let r_cu = Ems.solve_prepared(&pm, &spec_cu, &mut Ctx::new(&BoxResolver)).unwrap();
    let ev = r_cu.solutions[0].eigenvalue.unwrap();
    let f_cu = ev[0];
    let q_cu = r_cu.scalar("Q1").expect("copper cavity Q1");
    let df_fem = f_cu - f_pec_fem;
    assert!((f_cu - 4.799e9).abs() < 2e6, "S2_TE101_copper f = {f_cu:.6e} Hz");
    assert!(
        ((q_cu - q0_exact) / q0_exact).abs() < 0.015,
        "S2_TE101_copper Q1 = {q_cu:.2} vs Pozar exact {q0_exact:.2}"
    );
    assert!(
        df_fem < 0.0 && ((df_fem - df_shift_exact) / df_shift_exact).abs() < 0.05,
        "reactive shift df = {df_fem:.1} Hz vs -f/(2Q) = {df_shift_exact:.1} Hz"
    );
    // Verify mu_r scaling: mu_r = 4 => R_s doubles => Q halves (Q(mu_r=4) == Q(mu_r=1)/2)
    let mut spec_mu4 = spec_pec.clone();
    spec_mu4.bcs.push(BcSpec {
        on: "walls".into(),
        kind: "surface_impedance".into(),
        params: json!({ "sigma": sigma, "mu_r": 4.0 }),
    });
    let r_mu4 = Ems.solve_prepared(&pm, &spec_mu4, &mut Ctx::new(&BoxResolver)).unwrap();
    let q_mu4 = r_mu4.scalar("Q1").unwrap();
    assert!(((q_mu4 * 2.0 - q_cu) / q_cu).abs() < 2e-3, "mu_r=4 Q={q_mu4:.1} vs Q(mu_r=1)/2={:.1}", 0.5 * q_cu);

    // Verify 1-step fixed-point re-evaluation of Z_s(2 pi f_mode) from strongly detuned f_search = 3.2 GHz
    // Without fixed point, R_s evaluated at 3.2 GHz would inflate Q by sqrt(4.8/3.2) = 1.225 (22.5% error!).
    let mut spec_detuned = spec_cu.clone();
    spec_detuned.study.params = json!({ "n_modes": 1, "f_search": 3.2e9 });
    let r_detuned = Ems.solve_prepared(&pm, &spec_detuned, &mut Ctx::new(&BoxResolver)).unwrap();
    let q_detuned = r_detuned.scalar("Q1").unwrap();
    assert!(
        ((q_detuned - q_cu) / q_cu).abs() < 5e-4,
        "fixed-point Q from f_search=3.2 GHz got {q_detuned:.2} vs {q_cu:.2}"
    );

    // Library normal conductor (`"copper"` & `"copper_4k"`) + inline `spec.materials` normal conductor
    let lib =
        Arc::new(Library::load_dir(&std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../materials")).unwrap());
    let mut spec_lib = spec_pec.clone();
    spec_lib.bcs.push(BcSpec {
        on: "walls".into(),
        kind: "surface_impedance".into(),
        params: json!({ "material": "copper" }),
    });
    let mut ctx_lib = Ctx::new(&BoxResolver);
    ctx_lib.library = Some(lib);
    let r_lib = Ems.solve_prepared(&pm, &spec_lib, &mut ctx_lib).unwrap();
    let sigma_lib = 5.96e7;
    let q_lib_expected = q0_exact * (sigma_lib / sigma).sqrt();
    assert!(((r_lib.scalar("Q1").unwrap() - q_lib_expected) / q_lib_expected).abs() < 0.015);

    let mut spec_inline_mat = ProblemSpec::new("ems", 2, "cavity");
    spec_inline_mat.study.params = json!({ "n_modes": 1, "f_search": f_pec });
    spec_inline_mat.materials.insert("cavity".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
    spec_inline_mat
        .materials
        .insert("copper_wall".into(), MaterialAssign::Props([("eps_r".into(), 1.0), ("sigma".into(), sigma)].into()));
    spec_inline_mat.bcs.push(BcSpec {
        on: "walls".into(),
        kind: "surface_impedance".into(),
        params: json!({ "material": "copper_wall" }),
    });
    let r_inline_mat = Ems.solve_prepared(&pm, &spec_inline_mat, &mut Ctx::new(&BoxResolver)).unwrap();
    assert!(((r_inline_mat.scalar("Q1").unwrap() - q_cu) / q_cu).abs() < 1e-6);

    // Also verify Axisymmetric 1-step fixed-point update from detuned f_search with bulk sigma
    let (r_cav, l_cav): (f64, f64) = (0.03, 0.04);
    let k_tm010 = 2.404_825_557_695_773 / r_cav;
    let f_tm010 = C0 * k_tm010 / (2.0 * PI);
    let r_s_axi = (2.0 * PI * f_tm010 * MU0 / (2.0 * sigma)).sqrt();
    let q_tm010_exact = k_tm010 * (MU0 * C0) * r_cav * l_cav / (2.0 * r_s_axi * (r_cav + l_cav));
    let mesh_axi = common::rect(r_cav, l_cav, 8, 8);
    let mut p_axi =
        Problem::new(Study::AxisymmetricModes { f_search: 0.72 * f_tm010, azimuthal_order: 0, n_modes: 1 }, 2);
    p_axi.materials.default.insert("eps_r".into(), 1.0);
    p_axi.pmc = vec![1];
    p_axi.surface_impedance.push(SurfaceImpedanceBc {
        labels: vec![2, 3, 4],
        sigma: Some(sigma),
        mu_r: 1.0,
        ..Default::default()
    });
    let r_axi = common::solve(&mesh_axi, &p_axi).unwrap();
    let q_axi = r_axi.scalar("Q1").unwrap();
    assert!(
        ((q_axi - q_tm010_exact) / q_tm010_exact).abs() < 0.015,
        "axisym fixed-point copper TM010 Q1 = {q_axi:.1} vs exact {q_tm010_exact:.1}"
    );

    // Negative validation checks: conflicting (sigma + R_s) or (superconductor + sigma) must error cleanly
    let mut spec_mix = spec_cu.clone();
    spec_mix.bcs[0].params = json!({ "sigma": sigma, "R_s": 0.05 });
    assert!(Ems.solve_prepared(&pm, &spec_mix, &mut Ctx::new(&BoxResolver)).is_err());
    let mut spec_neg = spec_cu.clone();
    spec_neg.bcs[0].params = json!({ "sigma": -100.0 });
    assert!(
        Ems.validate(&spec_neg, &exchange).is_err()
            || Ems.solve_prepared(&pm, &spec_neg, &mut Ctx::new(&BoxResolver)).is_err()
    );
}

#[test]
fn g7_3_diffraction_port_lossy_adjacent_medium_matches_complex_fresnel_oracle() {
    let lam0 = 1.0e-6;
    let f0 = C0 / lam0;
    let a = 0.28 * lam0;
    let z1 = 0.35 * lam0;
    let z2 = 0.35 * lam0;
    let eps1 = c(2.25, -0.55);
    let eps2 = c(4.0, -0.30);

    // 1. Homogeneous lossy medium bounded by diffraction_ports on both faces at oblique angle:
    //    exact S_11 = 0, S_21 = exp(-i beta H) with Im(beta) < 0 (attenuated passive transmission).
    let mesh_hom = two_layer_periodic_cell(a, z1, z2, 3, 4, 4);
    let kx = 0.25 * (2.0 * PI * f0 / C0);
    let phase_x = kx * a;
    let mut p_hom = Problem::new(
        Study::Driven {
            f_min: 0.9 * f0,
            f_max: 1.1 * f0,
            n_points: 5,
            freqs_hz: None,
            prom_tol: Some(1e-4),
            max_hdm_solves: 5,
            strict_prom_tol: true,
            seed_freqs_hz: vec![],
            store_fields_at: vec![],
            solver: "auto".into(),
            blr_tol: 1e-6,
            sweep_mode: "auto".into(),
            aaa_tol: 1e-3,
        },
        2,
    );
    for dom in [1, 2] {
        p_hom.materials.set(dom, "eps_r", eps1.re);
        p_hom.materials.set(dom, "eps_r_im", -eps1.im);
    }
    p_hom.periodic.push(Periodic { source: vec![1], dest: vec![2], phase: phase_x });
    p_hom.periodic.push(Periodic { source: vec![3], dest: vec![4], phase: 0.0 });
    p_hom.diffraction_ports.push(DiffractionPortBc {
        labels: vec![5],
        name: "bot".into(),
        m_max: Some(1),
        n_max: Some(1),
    });
    p_hom.diffraction_ports.push(DiffractionPortBc {
        labels: vec![6],
        name: "top".into(),
        m_max: Some(1),
        n_max: Some(1),
    });

    let r_hom = nyx_ems::solve_driven(&mesh_hom, &p_hom).expect("lossy homogeneous diffraction_port sweep");
    let d_hom = DrivenPortData::of(&r_hom).unwrap();
    for pol in ["TE", "TM"] {
        let i_bot = d_hom.ports.iter().position(|n| n == &format!("bot:(0,0){pol}")).unwrap();
        let i_top = d_hom.ports.iter().position(|n| n == &format!("top:(0,0){pol}")).unwrap();
        for (k, &f) in d_hom.freqs_hz.iter().enumerate() {
            let omega = 2.0 * PI * f;
            let (_, _, beta, _, _, _) = complex_interface_rt(eps1, eps1, omega, kx, pol == "TE");
            let t_exact = (c(0.0, -1.0) * beta * (z1 + z2)).exp();
            let s11 = c(d_hom.s_matrix[k][i_bot][i_bot][0], d_hom.s_matrix[k][i_bot][i_bot][1]);
            let s21 = c(d_hom.s_matrix[k][i_top][i_bot][0], d_hom.s_matrix[k][i_top][i_bot][1]);
            assert!(s11.norm() < 3e-3, "hom lossy {pol} |S11| = {:.3e} at {f:.3e}", s11.norm());
            assert!(
                s21.norm_sqr() < 0.7,
                "expected strong attenuation in lossy cell, got |S21|^2={:.3}",
                s21.norm_sqr()
            );
            assert!((s21 - t_exact).norm() < 3e-3, "hom lossy {pol} S21={s21:.5} vs exact exp(-i*beta*H)={t_exact:.5}");
        }
    }

    // 2. Two-medium complex Fresnel interface between two DIFFERENT lossy media (eps1, eps2)
    //    comparing PROM sweep directly against analytical complex Fresnel r_12 and power-normalized t_12.
    let mut p_int = p_hom.clone();
    p_int.materials.set(2, "eps_r", eps2.re);
    p_int.materials.set(2, "eps_r_im", -eps2.im);
    let r_int = nyx_ems::solve_driven(&mesh_hom, &p_int).expect("lossy interface diffraction_port PROM sweep");
    let d_int = DrivenPortData::of(&r_int).unwrap();
    for pol in ["TE", "TM"] {
        let i_bot = d_int.ports.iter().position(|n| n == &format!("bot:(0,0){pol}")).unwrap();
        let i_top = d_int.ports.iter().position(|n| n == &format!("top:(0,0){pol}")).unwrap();
        for (k, &f) in d_int.freqs_hz.iter().enumerate() {
            let omega = 2.0 * PI * f;
            let (r12, t12, b1, b2, y1, y2) = complex_interface_rt(eps1, eps2, omega, kx, pol == "TE");
            let s11_exact = r12 * (c(0.0, -2.0) * b1 * z1).exp();
            let s21_exact = t12 * (y2.re / y1.re).sqrt() * (c(0.0, -1.0) * (b1 * z1 + b2 * z2)).exp();
            let s11 = c(d_int.s_matrix[k][i_bot][i_bot][0], d_int.s_matrix[k][i_bot][i_bot][1]);
            let s21 = c(d_int.s_matrix[k][i_top][i_bot][0], d_int.s_matrix[k][i_top][i_bot][1]);
            assert!((s11 - s11_exact).norm() < 5e-3, "lossy interface {pol} S11={s11:.5} vs Fresnel {s11_exact:.5}");
            assert!((s21 - s21_exact).norm() < 5e-3, "lossy interface {pol} S21={s21:.5} vs Fresnel {s21_exact:.5}");
        }
    }
}
