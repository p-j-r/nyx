// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Integration tests for FR-1 (`Study::Bloch` fixed-frequency 3D Floquet-Bloch waveguide & grating solver):
//! 1. Uniform 3D silicon wire `bloch` vs 2D `modes` (`< 5e-5` relative error on `n_B` vs `n_eff`, plus `brillouin_zone = 2`).
//! 2. 3D subwavelength grating (SWG) waveguide `bloch` vs 3D `cavity` (`< 1e-4` relative consistency).
//! 3. Subwavelength bound vs radiative leaky grating transition with transverse `z` PML + transverse `x` periodicity.
//! 4. `nyx_analysis::polarization` on 3D `bloch` (unscaled `n_B` + PML `outside` exclusion) and 3D `cavity` (10-node P2 quadrature).

#[allow(unused_imports)]
use crate::common;

use femcore::mesh::SimplexMesh;
use femcore::meshing::geomdrive::{evaluate, mesh_geom_2d, sort_nodes, GeomMeshOpts};
use femcore::meshing::mesher::{extrude_y, Layer};
use femcore::props::{Periodic, Pml, PmlDir};
use geom::model::Model;
use geom::select::Selector;
use nyx_ems::{assemble_bloch, bloch_fields_cells, solve_bloch_eigen, Ems, Problem, Study, C0};
use nyx_physics::{BcSpec, Ctx, Error, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec, Scalar, SolveResult};
use serde_json::json;

fn scalar_num(r: &SolveResult, name: &str) -> Option<f64> {
    r.scalars.iter().find_map(|(k, v)| match (k == name, v) {
        (true, Scalar::Num(x)) => Some(*x),
        _ => None,
    })
}

/// Builds a 2D silicon-on-insulator wire cross-section `[-0.85, 0.85] x [-0.65, 0.65] um` with `450 x 220 nm` Si core.
/// Domain 1 = SiO2 cladding, Domain 2 = Si core.
fn soi_wire_2d(h_clad: f64, h_core: f64) -> SimplexMesh {
    let mut m = Model::new_2d();
    let clad = m.rect("clad", (-0.85e-6, -0.65e-6), (0.85e-6, 0.65e-6));
    let core = m.rect("core", (-0.225e-6, -0.11e-6), (0.225e-6, 0.11e-6));
    m.overlay(&[("clad", clad), ("core", core)]);
    m.size("sz_core", Selector::parse("region(core)").unwrap(), Some(h_core.into()), None, None);
    let g = mesh_geom_2d(evaluate(&m.list).unwrap(), &GeomMeshOpts::new(h_clad)).unwrap();
    assert_eq!((g.domain("clad"), g.domain("core")), (Some(1), Some(2)));
    sort_nodes(&g.mesh)
}

#[test]
fn uniform_3d_silicon_wire_bloch_matches_2d_modes_and_brillouin_zone_shift() {
    let lambda0 = 1.55e-6;
    let freq = C0 / lambda0;
    let (n_si, n_sio2) = (3.476_f64, 1.444_f64);
    let pitch = 0.08e-6;

    let mesh2 = soi_wire_2d(0.14e-6, 0.036e-6);
    let mut p2 = Problem::new(Study::Modes { freq, n_target: 2.5, evanescent: false, n_modes: 3 }, 2);
    p2.materials.set(1, "eps_r", n_sio2 * n_sio2);
    p2.materials.set(2, "eps_r", n_si * n_si);
    let res2 = common::solve(&mesh2, &p2).unwrap();
    let neff_te0 = res2.solutions[0].eigenvalue.unwrap()[0];
    let neff_tm0 = res2.solutions[1].eigenvalue.unwrap()[0];
    let ng_2d_te0 = scalar_num(&res2, "n_g 1").expect("2D modes n_g 1");

    // Extrude along +y for one uniform period Lambda = 80 nm (n = 1 layer, balanced aspect ratio)
    let nb = mesh2.facet_labels.iter().copied().max().unwrap_or(0);
    let mesh3 = extrude_y(&mesh2, &[Layer { thickness: pitch, n: 1, domain_offset: 0, fill: None }], 0.0).unwrap();
    let (y0_label, y1_label) = (nb + 1, nb + 2);

    let mut p3 = Problem::new(Study::Bloch { freq, n_target: 2.5, n_modes: 3, brillouin_zone: 1 }, 2);
    p3.materials.set(1, "eps_r", n_sio2 * n_sio2);
    p3.materials.set(2, "eps_r", n_si * n_si);
    p3.periodic = vec![Periodic { source: vec![y0_label], dest: vec![y1_label], phase: 0.0 }];

    // Exercise public 3-stage API directly
    let asm = assemble_bloch(&mesh3, &p3).unwrap();
    let solved = solve_bloch_eigen(&asm).unwrap();
    let res3 = bloch_fields_cells(&mesh3, &p3, &asm, &solved).unwrap();

    let nb_te0 = res3.solutions[0].eigenvalue.unwrap()[0];
    let nb_tm0 = res3.solutions[1].eigenvalue.unwrap()[0];
    let ng_3d_te0 = scalar_num(&res3, "n_g 1").expect("3D bloch n_g 1");

    // O3-1: Verify Bloch modes expose both |H| / Re Hx..Hz nodal fields and Hx..Hz cell fields in A/m.
    for fname in ["|H|", "Re Hx", "Re Hy", "Re Hz"] {
        let f = res3.solutions[0]
            .fields
            .iter()
            .find(|f| f.name == fname)
            .unwrap_or_else(|| panic!("missing Bloch nodal field {fname}"));
        assert_eq!(f.unit, "A/m");
        assert!(f.values.iter().any(|v| v.abs() > 0.0 && v.is_finite()), "empty {fname}");
    }
    for cname in ["Hx", "Hy", "Hz"] {
        assert!(
            res3.solutions[0].cell_fields.iter().any(|c| c.name == cname && c.unit == "A/m"),
            "missing Bloch cell field {cname}"
        );
    }

    let rel_te0 = ((nb_te0 - neff_te0) / neff_te0).abs();
    let rel_tm0 = ((nb_tm0 - neff_tm0) / neff_tm0).abs();
    let rel_ng = ((ng_3d_te0 - ng_2d_te0) / ng_2d_te0).abs();
    assert!(rel_te0 < 5e-5, "TE0 3D Bloch {nb_te0:.8} vs 2D {neff_te0:.8} (rel {rel_te0:.2e})");
    assert!(rel_tm0 < 5e-5, "TM0 3D Bloch {nb_tm0:.8} vs 2D {neff_tm0:.8} (rel {rel_tm0:.2e})");
    assert!(rel_ng < 5e-4, "TE0 n_g 3D Bloch {ng_3d_te0:.8} vs 2D {ng_2d_te0:.8} (rel {rel_ng:.2e})");

    // Check Brillouin zone m = 2 on a 3D periodic plane-wave cell with ny = 24 P2 layers along y
    // (periodic in x and z with phase = 0, resolving exp(+j 2*pi*y/Lambda) in BZ=2 to < 1e-5!)
    let bz_pitch = 0.40e-6;
    let bz_mesh = common::block(0.12e-6, bz_pitch, 0.12e-6, 1, 24, 1);
    let mut bz1_p = Problem::new(Study::Bloch { freq, n_target: n_si + 0.02, n_modes: 2, brillouin_zone: 1 }, 2);
    bz1_p.materials.set(1, "eps_r", n_si * n_si);
    bz1_p.periodic = vec![
        Periodic { source: vec![1], dest: vec![6], phase: 0.0 },
        Periodic { source: vec![3], dest: vec![4], phase: 0.0 },
        Periodic { source: vec![2], dest: vec![5], phase: 0.0 },
    ];
    let r_bz1 = common::solve(&bz_mesh, &bz1_p).unwrap();
    let nb_1 = r_bz1.solutions[0].eigenvalue.unwrap()[0];
    let ng_1 = scalar_num(&r_bz1, "n_g 1").unwrap();
    assert!(((nb_1 - n_si) / n_si).abs() < 1e-6);

    let mut bz2_p = bz1_p.clone();
    bz2_p.study = Study::Bloch { freq, n_target: n_si + 0.02, n_modes: 2, brillouin_zone: 2 };
    let r_bz2 = common::solve(&bz_mesh, &bz2_p).unwrap();
    let nb_2 = r_bz2.solutions[0].eigenvalue.unwrap()[0];
    let want_bz2 = nb_1 + lambda0 / bz_pitch;
    assert!(((nb_2 - want_bz2) / want_bz2).abs() < 5e-5, "BZ=2 n_B {nb_2:.8} vs expected {want_bz2:.8}");
    let ng_2 = scalar_num(&r_bz2, "n_g 1").unwrap();
    assert!(((ng_2 - ng_1) / ng_1).abs() < 1e-4, "n_g is Brillouin-zone invariant: {ng_2} vs {ng_1}");

    // Verify curved midpoint edge nodes reproduce straight Bloch result
    let small3 = common::block(0.6e-6, 0.2e-6, 0.4e-6, 2, 1, 2);
    let mut small_p = Problem::new(Study::Bloch { freq, n_target: 2.8, n_modes: 2, brillouin_zone: 1 }, 2);
    small_p.materials.set(1, "eps_r", n_si * n_si);
    small_p.periodic = vec![Periodic { source: vec![2], dest: vec![5], phase: 0.0 }];
    let r_straight = common::solve(&small3, &small_p).unwrap();
    let mut curved_mesh = SimplexMesh::new(
        3,
        small3.points.clone(),
        small3.cells.clone(),
        small3.cell_labels.clone(),
        small3.facets.clone(),
        small3.facet_labels.clone(),
    );
    let edge_nodes: Vec<([u32; 2], [f64; 3])> = small3
        .edges()
        .iter()
        .map(|&(a, b)| {
            let (pa, pb) = (small3.point(a as usize), small3.point(b as usize));
            ([a, b], [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1]), 0.5 * (pa[2] + pb[2])])
        })
        .collect();
    curved_mesh.set_edge_nodes(&edge_nodes);
    let r_curved = common::solve(&curved_mesh, &small_p).unwrap();
    assert!(
        ((r_curved.solutions[0].eigenvalue.unwrap()[0] - r_straight.solutions[0].eigenvalue.unwrap()[0])
            / r_straight.solutions[0].eigenvalue.unwrap()[0])
            .abs()
            < 1e-10
    );
}

#[test]
fn swg_3d_waveguide_bloch_agrees_with_3d_cavity_and_envelope_decode() {
    let lambda0 = 1.55e-6;
    let freq = C0 / lambda0;
    let (n_si, n_sio2) = (3.476_f64, 1.444_f64);
    let pitch = 0.24e-6;

    let mesh2 = soi_wire_2d(0.22e-6, 0.07e-6);
    let nb = mesh2.facet_labels.iter().copied().max().unwrap_or(0);
    // 50% duty cycle SWG with n = 2 layers per half-pitch (4 layers along y so cavity P2 resolves exp(-j k_y y) < 3e-5)
    let mesh3 = extrude_y(
        &mesh2,
        &[
            Layer { thickness: 0.5 * pitch, n: 2, domain_offset: 0, fill: None },
            Layer { thickness: 0.5 * pitch, n: 2, domain_offset: 2, fill: None },
        ],
        0.0,
    )
    .unwrap();
    let (y0_label, y1_label) = (nb + 1, nb + 2);
    let ex_mesh = Mesh::from_solver_mesh(&mesh3).unwrap();

    struct SwgTable {
        y0: i32,
        y1: i32,
    }
    impl LabelResolver for SwgTable {
        fn domains(&self, r: &str) -> Result<Vec<i32>, Error> {
            match r {
                "si_tooth" => Ok(vec![2]),
                "sio2" => Ok(vec![1, 3, 4]),
                _ => Err(Error::invalid(format!("unknown domain {r}"))),
            }
        }
        fn boundaries(&self, s: &str) -> Result<Vec<i32>, Error> {
            match s {
                "ymin" => Ok(vec![self.y0]),
                "ymax" => Ok(vec![self.y1]),
                _ => Err(Error::invalid(format!("unknown boundary {s}"))),
            }
        }
    }
    let table = SwgTable { y0: y0_label, y1: y1_label };

    // 1. Solve via ProblemSpec envelope (`study = "bloch"`)
    let mut spec_bloch = ProblemSpec::new("ems", 2, "bloch");
    spec_bloch.study.params = json!({ "freq": freq, "n_target": 1.95, "n_modes": 3, "brillouin_zone": 1 });
    spec_bloch.materials.insert("si_tooth".into(), MaterialAssign::Props([("eps_r".into(), n_si * n_si)].into()));
    spec_bloch.materials.insert("sio2".into(), MaterialAssign::Props([("eps_r".into(), n_sio2 * n_sio2)].into()));
    spec_bloch.bcs.push(BcSpec {
        on: "ymin".into(),
        kind: "periodic".into(),
        params: json!({ "dest": "ymax", "phase": 0.0 }),
    });
    let res_bloch = Ems.solve(&ex_mesh, &spec_bloch, &mut Ctx::new(&table)).unwrap();
    assert_eq!(res_bloch.study, "bloch");

    let nb_swg = res_bloch.solutions[0].eigenvalue.unwrap()[0];
    let phase_swg = scalar_num(&res_bloch, "phase 1 (rad)").expect("phase 1 (rad)");
    let ng_bloch = scalar_num(&res_bloch, "n_g 1").expect("bloch n_g 1");

    // 2. Solve `cavity` at `phase = phase_swg` and `f_search = freq`
    let mut spec_cav = ProblemSpec::new("ems", 2, "cavity");
    spec_cav.study.params = json!({ "f_search": freq, "n_modes": 3 });
    spec_cav.materials = spec_bloch.materials.clone();
    spec_cav.bcs.push(BcSpec {
        on: "ymin".into(),
        kind: "periodic".into(),
        params: json!({ "dest": "ymax", "phase": phase_swg }),
    });
    let res_cav = Ems.solve(&ex_mesh, &spec_cav, &mut Ctx::new(&table)).unwrap();
    let (idx_cav, f_cav) = res_cav
        .solutions
        .iter()
        .enumerate()
        .map(|(i, s)| (i, s.value.unwrap()))
        .min_by(|a, b| (a.1 - freq).abs().total_cmp(&(b.1 - freq).abs()))
        .unwrap();

    let rel_f = ((f_cav - freq) / freq).abs();
    assert!(rel_f < 1e-4, "3D SWG cavity frequency {f_cav:.6e} vs Bloch {freq:.6e} (rel {rel_f:.2e})");

    let nb_cav = scalar_num(&res_cav, &format!("n_B {}", idx_cav + 1)).expect("cavity n_B");
    let ng_cav = scalar_num(&res_cav, &format!("n_g {}", idx_cav + 1)).expect("cavity n_g");
    assert!(((nb_cav - nb_swg) / nb_swg).abs() < 1e-4, "cavity n_B {nb_cav} vs bloch {nb_swg}");
    assert!(((ng_cav - ng_bloch) / ng_bloch).abs() < 5e-4, "cavity n_g {ng_cav} vs bloch {ng_bloch}");

    // Also verify nyx_analysis::polarization on 3D cavity uses 10-node P2 quadrature and labels f (THz)
    let pol_cav = nyx_analysis::polarization(&ex_mesh, &res_cav).unwrap();
    assert_eq!(pol_cav.value_label, "f (THz)");
    assert!((pol_cav.rows[idx_cav].neff.0 - f_cav / 1e12).abs() < 1e-9);
}

#[test]
fn leaky_vs_lossless_transverse_pml_grating_transition_and_polarization() {
    let lambda0 = 1.55e-6;
    let freq = C0 / lambda0;
    let (n_si, n_sio2) = (3.476_f64, 1.444_f64);

    // 2D (x, z) slab section of width wx = 0.10 um (periodic along x with phase = 0):
    // domains: 1 bottom z-PML, 2 bottom SiO2, 3 Si base (150 nm), 4 Si grating tooth (70 nm), 5 top SiO2, 6 top z-PML
    let wx = 0.10e-6;
    let mut m = Model::new_2d();
    let d1 = m.rect("pml_bot", (0.0, -1.4e-6), (wx, -1.0e-6));
    let d2 = m.rect("clad_bot", (0.0, -1.0e-6), (wx, -0.11e-6));
    let d3 = m.rect("si_base", (0.0, -0.11e-6), (wx, 0.04e-6));
    let d4 = m.rect("tooth", (0.0, 0.04e-6), (wx, 0.11e-6));
    let d5 = m.rect("clad_top", (0.0, 0.11e-6), (wx, 1.0e-6));
    let d6 = m.rect("pml_top", (0.0, 1.0e-6), (wx, 1.4e-6));
    m.overlay(&[("pml_bot", d1), ("clad_bot", d2), ("si_base", d3), ("tooth", d4), ("clad_top", d5), ("pml_top", d6)]);
    m.size("sz_si", Selector::parse("region(si_base)").unwrap(), Some(0.05e-6.into()), None, None);
    m.size("sz_tooth", Selector::parse("region(tooth)").unwrap(), Some(0.05e-6.into()), None, None);
    let g2 = mesh_geom_2d(evaluate(&m.list).unwrap(), &GeomMeshOpts::new(0.11e-6)).unwrap();
    let xmin_b = g2.select("plane(x = 0)").unwrap();
    let xmax_b = g2.select(&format!("plane(x = {wx:e})")).unwrap();
    let sorted2 = sort_nodes(&g2.mesh);
    let nb = sorted2.facet_labels.iter().copied().max().unwrap_or(0);

    let solve_grating = |pitch: f64, ny_half: usize| -> (SimplexMesh, SolveResult) {
        let mesh3 = extrude_y(
            &sorted2,
            &[
                Layer { thickness: 0.5 * pitch, n: ny_half, domain_offset: 0, fill: None },
                Layer { thickness: 0.5 * pitch, n: ny_half, domain_offset: 10, fill: None },
            ],
            0.0,
        )
        .unwrap();
        let mut p = Problem::new(Study::Bloch { freq, n_target: 2.65, n_modes: 6, brillouin_zone: 1 }, 2);
        for off in [0, 10] {
            for &dom in &[1 + off, 2 + off, 5 + off, 6 + off] {
                p.materials.set(dom, "eps_r", n_sio2 * n_sio2);
            }
            p.materials.set(3 + off, "eps_r", n_si * n_si);
            let tooth_n = if off == 0 { n_si } else { n_sio2 };
            p.materials.set(4 + off, "eps_r", tooth_n * tooth_n);
            p.materials.pml.insert(
                1 + off,
                Pml {
                    x: PmlDir::Off,
                    y: PmlDir::Off,
                    z: PmlDir::Minus,
                    strength: 3.0,
                    order: 2.0,
                    re: 1.0,
                    ..Default::default()
                },
            );
            p.materials.pml.insert(
                6 + off,
                Pml {
                    x: PmlDir::Off,
                    y: PmlDir::Off,
                    z: PmlDir::Plus,
                    strength: 3.0,
                    order: 2.0,
                    re: 1.0,
                    ..Default::default()
                },
            );
        }
        p.periodic = vec![
            Periodic { source: xmin_b.clone(), dest: xmax_b.clone(), phase: 0.0 },
            Periodic { source: vec![nb + 1], dest: vec![nb + 2], phase: 0.0 },
        ];
        let res = common::solve(&mesh3, &p).unwrap();
        (mesh3, res)
    };

    // 1. Subwavelength pitch Lambda = 240 nm (below radiation threshold: all diffraction orders evanescent in SiO2)
    let (_m_sub, r_sub) = solve_grating(0.24e-6, 1);
    let te_sub = (0..r_sub.solutions.len())
        .find(|&i| {
            scalar_num(&r_sub, &format!("Ex share {}", i + 1)).unwrap_or(0.0) > 0.8
                && scalar_num(&r_sub, &format!("layer fraction {}", i + 1)).unwrap_or(1.0) < 0.2
        })
        .expect("guided TE Bloch mode in subwavelength regime");
    let alpha_sub = scalar_num(&r_sub, &format!("alpha {} (dB/cm)", te_sub + 1)).unwrap();
    assert!(alpha_sub.abs() < 0.5, "subwavelength grating should be bound (alpha = {alpha_sub} dB/cm)");

    // 2. Radiative pitch Lambda = 620 nm (m = -1 diffraction order radiates into SiO2 cladding -> absorbed by z-PML)
    let (m_rad, r_rad) = solve_grating(0.62e-6, 2);
    let te_rad = (0..r_rad.solutions.len())
        .find(|&i| {
            scalar_num(&r_rad, &format!("Ex share {}", i + 1)).unwrap_or(0.0) > 0.8
                && scalar_num(&r_rad, &format!("layer fraction {}", i + 1)).unwrap_or(1.0) < 0.4
        })
        .expect("leaky core-guided TE Bloch mode in radiative regime");
    let alpha_rad = scalar_num(&r_rad, &format!("alpha {} (dB/cm)", te_rad + 1)).unwrap();
    let alpha_um = scalar_num(&r_rad, &format!("alpha_db_per_um {} (dB/um)", te_rad + 1))
        .expect("bloch must emit alpha_db_per_um");
    assert!((alpha_um - alpha_rad * 1e-4).abs() < 1e-12);
    let q_rad = scalar_num(&r_rad, &format!("Q_rad {}", te_rad + 1)).expect("radiative bloch mode must emit Q_rad");
    assert!(q_rad > 0.0 && q_rad.is_finite(), "Q_rad = {q_rad}");
    let angle = scalar_num(&r_rad, &format!("coupling_angle_deg {} (deg)", te_rad + 1))
        .expect("radiative grating must emit coupling_angle_deg");
    assert!(angle.abs() <= 90.0 && angle.is_finite(), "coupling_angle_deg = {angle}");
    let nb_im_rad = scalar_num(&r_rad, &format!("n_B im {}", te_rad + 1)).unwrap();
    assert!(nb_im_rad < -1e-5, "radiative leaky grating must have passive decay Im(n_B) < 0, got {nb_im_rad:e}");
    assert!(
        alpha_rad > 2.0 && alpha_rad > 20.0 * alpha_sub.abs().max(1e-6),
        "radiative alpha {alpha_rad:.3} dB/cm must far exceed subwavelength {alpha_sub:.3e} dB/cm"
    );

    // Check FieldFrame::outside lists all 4 PML domains and nyx_analysis::polarization displays unscaled n_B!
    let frame = nyx_physics::FieldFrame::of(&r_rad).expect("bloch field frame");
    assert_eq!(frame.outside, vec![1, 6, 11, 16]);

    let ex_rad = Mesh::from_solver_mesh(&m_rad).unwrap();
    let pol = nyx_analysis::polarization(&ex_rad, &r_rad).unwrap();
    assert_eq!(pol.value_label, "neff");
    let nb_re_rad = r_rad.solutions[te_rad].eigenvalue.unwrap()[0];
    assert!(
        (pol.rows[te_rad].neff.0 - nb_re_rad).abs() < 1e-12 && nb_re_rad > 2.0,
        "3D bloch polarization must display unscaled n_B ({nb_re_rad}), got {:?}",
        pol.rows[te_rad].neff
    );
    let rep = pol.rows[te_rad].report.as_ref().unwrap();
    assert_eq!(rep.class.label(), "quasi-TE (x)");
    assert!(rep.te_fraction > 0.95, "TE slab grating TE fraction {}", rep.te_fraction);

    // Reject y-absorbing PML on Bloch study
    let mut bad_pml = Problem::new(Study::Bloch { freq, n_target: 2.5, n_modes: 2, brillouin_zone: 1 }, 2);
    bad_pml.periodic = vec![Periodic { source: vec![nb + 1], dest: vec![nb + 2], phase: 0.0 }];
    bad_pml.materials.pml.insert(1, Pml { y: PmlDir::Plus, ..Pml::default() });
    assert!(common::solve(&m_rad, &bad_pml).is_err(), "y-PML must be refused in bloch study");

    // Reject missing y-periodic BC on Bloch study
    let no_per = Problem::new(Study::Bloch { freq, n_target: 2.5, n_modes: 2, brillouin_zone: 1 }, 2);
    assert!(common::solve(&m_rad, &no_per).is_err(), "missing y-periodic pair must be refused in bloch study");
}

#[test]
fn bloch_bands_2d_photonic_crystal_k_path_detects_band_gap_and_ky_dispersion() {
    use femcore::testkit::rect;
    use std::f64::consts::PI;

    let a = 1.0e-6;
    let mut cell = rect(a, a, 12, 12);
    for ci in 0..cell.n_cells() {
        let cv = cell.cell(ci);
        let mut cx = 0.0;
        let mut cz = 0.0;
        for &v in cv {
            let p = cell.point(v as usize);
            cx += p[0] / cv.len() as f64;
            cz += p[1] / cv.len() as f64;
        }
        cell.cell_labels[ci] = if (cx - 0.5 * a).hypot(cz - 0.5 * a) < 0.22 * a { 2 } else { 1 };
    }
    let ex_cell = Mesh::from_solver_mesh(&cell).unwrap();

    struct PhcRes;
    impl LabelResolver for PhcRes {
        fn domains(&self, r: &str) -> Result<Vec<i32>, Error> {
            match r {
                "air" => Ok(vec![1]),
                "rod" => Ok(vec![2]),
                _ => Ok(vec![]),
            }
        }
        fn boundaries(&self, b: &str) -> Result<Vec<i32>, Error> {
            match b {
                "xmin" => Ok(vec![1]),
                "zmin" => Ok(vec![2]),
                "zmax" => Ok(vec![3]),
                "xmax" => Ok(vec![4]),
                _ => Ok(vec![]),
            }
        }
    }

    let pi_a = PI / a;
    let mut spec_tm = ProblemSpec::new("ems", 2, "bloch_bands");
    spec_tm.study.params = json!({
        "polarization": "tm",
        "n_modes": 3,
        "ky": 0.0,
        "f_search": 0.0,
        "k_path": serde_json::to_string(&vec![
            json!([0.0, 0.0, "G"]),
            json!([0.5 * pi_a, 0.0, "G-X"]),
            json!([pi_a, 0.0, "X"]),
            json!([pi_a, 0.5 * pi_a, "X-M"]),
            json!([pi_a, pi_a, "M"]),
            json!([0.5 * pi_a, 0.5 * pi_a, "M-G"]),
        ]).unwrap(),
    });
    spec_tm.materials.insert("air".into(), MaterialAssign::Props([("eps_r".into(), 1.0), ("mu_r".into(), 1.0)].into()));
    spec_tm
        .materials
        .insert("rod".into(), MaterialAssign::Props([("eps_r".into(), 12.0), ("mu_r".into(), 1.0)].into()));
    spec_tm.bcs.push(BcSpec {
        kind: "periodic".into(),
        on: "xmin".into(),
        params: json!({ "dest": "xmax", "phase": 0.0 }),
    });
    spec_tm.bcs.push(BcSpec {
        kind: "periodic".into(),
        on: "zmin".into(),
        params: json!({ "dest": "zmax", "phase": 0.0 }),
    });

    let res_tm = Ems.solve(&ex_cell, &spec_tm, &mut Ctx::new(&PhcRes)).unwrap();
    let gaps_cnt = scalar_num(&res_tm, "band_gaps_count").expect("band_gaps_count scalar");
    assert!(gaps_cnt >= 1.0, "square array of eps=12 rods must open a complete TM photonic band gap");
    let bs_txt = res_tm
        .scalars
        .iter()
        .find_map(|(k, v)| match (k.as_str(), v) {
            ("band_structure", Scalar::Text(s)) => Some(s.as_str()),
            _ => None,
        })
        .expect("band_structure JSON scalar");
    let bs: serde_json::Value = serde_json::from_str(bs_txt).unwrap();
    assert_eq!(bs["k_points"].as_array().unwrap().len(), 6);
    assert!(!bs["band_gaps"].as_array().unwrap().is_empty());

    // Out-of-plane wavevector ky > 0 raises frequencies without introducing 3D slab modes
    let mut spec_ky0 = ProblemSpec::new("ems", 2, "bloch_bands");
    spec_ky0.study.params = json!({ "polarization": "tm", "kx": 0.4 * pi_a, "kz": 0.0, "ky": 0.0, "n_modes": 2 });
    spec_ky0.materials = spec_tm.materials.clone();
    spec_ky0.bcs = spec_tm.bcs.clone();
    let res_ky0 = Ems.solve(&ex_cell, &spec_ky0, &mut Ctx::new(&PhcRes)).unwrap();

    let mut spec_ky1 = spec_ky0.clone();
    spec_ky1.study.params =
        json!({ "polarization": "tm", "kx": 0.4 * pi_a, "kz": 0.0, "ky": 0.8 * pi_a, "n_modes": 2 });
    let res_ky1 = Ems.solve(&ex_cell, &spec_ky1, &mut Ctx::new(&PhcRes)).unwrap();
    assert!(
        res_ky1.solutions[0].value.unwrap() > res_ky0.solutions[0].value.unwrap(),
        "nonzero ky must raise band frequency: {} vs {}",
        res_ky1.solutions[0].value.unwrap(),
        res_ky0.solutions[0].value.unwrap()
    );

    // P4-1: lossless Ems modes omits heat_source in spec_exports, while lossy driven includes it
    let modes_lossless = ProblemSpec::new("ems", 2, "modes");
    assert!(!Ems.spec_exports(&modes_lossless, None).iter().any(|l| l.role == "heat_source"));
    let mut driven_lossy = ProblemSpec::new("ems", 2, "driven");
    driven_lossy
        .materials
        .insert("core".into(), MaterialAssign::Props([("eps_r".into(), 12.0), ("eps_r_im".into(), 0.01)].into()));
    assert!(Ems.spec_exports(&driven_lossy, None).iter().any(|l| l.role == "heat_source"));
}

#[test]
fn cdt3d_periodic_box_bloch_and_cavity_dispersion_within_1e4() {
    use femcore::meshing::request::{mesh_request, MeshRequest, MesherRequest};
    use nyx_ems::{Problem as EmsProblem, Study as EmsStudy};

    // Build a uniform dielectric (`n = 1.5`, `eps_r = 2.25`) periodic box routed through `plc3` -> `cdt3d`
    // via an `Imprint`/`Split` interior plane across `z = 0.5 * Lz`.
    let lx = 0.16e-6;
    let ly = 0.36e-6;
    let lz = 0.16e-6;
    let n_diel = 1.5_f64;
    let lambda0 = 1.55e-6;
    let freq = C0 / lambda0;

    let mut m = Model::new_3d();
    let box_id = m.box_("box", (0.0, 0.0, 0.0), (lx, ly, lz));
    let splitter = m.box_("sp", (-0.1e-6, -0.1e-6, 0.5 * lz), (lx + 0.1e-6, ly + 0.1e-6, lz + 0.1e-6));
    let split = m.split("diel_split", box_id, splitter);
    m.overlay(&[("Diel", split)]);
    m.periodic(
        "px",
        Selector::parse("outer & plane(x = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(x = {lx:e})")).unwrap(),
        (lx, 0.0, 0.0),
    );
    m.periodic(
        "py",
        Selector::parse("outer & plane(y = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(y = {ly:e})")).unwrap(),
        (0.0, ly, 0.0),
    );
    m.periodic(
        "pz",
        Selector::parse("outer & plane(z = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(z = {lz:e})")).unwrap(),
        (0.0, 0.0, lz),
    );

    let (g, rep) =
        mesh_request(&m.list, &MeshRequest { h: 0.042e-6, mesher: MesherRequest::Simple, ..MeshRequest::default() })
            .unwrap();
    assert_eq!(rep.mesher_used.as_deref(), Some("cdt3d"));
    assert_eq!(rep.fallback_reason, None, "cdt3d periodic box must not fall back");
    assert!(!g.labels.domains.is_empty());

    let per_x = Periodic {
        source: g.select("outer & plane(x = 0)").unwrap(),
        dest: g.select(&format!("outer & plane(x = {lx:e})")).unwrap(),
        phase: 0.0,
    };
    let per_y = Periodic {
        source: g.select("outer & plane(y = 0)").unwrap(),
        dest: g.select(&format!("outer & plane(y = {ly:e})")).unwrap(),
        phase: 0.0,
    };
    let per_z = Periodic {
        source: g.select("outer & plane(z = 0)").unwrap(),
        dest: g.select(&format!("outer & plane(z = {lz:e})")).unwrap(),
        phase: 0.0,
    };

    // 1. Check `Study::Bloch` (BZ=1 & BZ=2) analytical index `n_B == 1.5` and `1.5 + lambda0 / L_y` to < 1e-4!
    let mut pb1 = EmsProblem::new(EmsStudy::Bloch { freq, n_target: n_diel + 0.02, n_modes: 2, brillouin_zone: 1 }, 2);
    for d in &g.labels.domains {
        pb1.materials.set(d.id, "eps_r", n_diel * n_diel);
    }
    pb1.periodic = vec![per_x.clone(), per_y.clone(), per_z.clone()];
    let rb1 = common::solve(&g.mesh, &pb1).unwrap();
    let nb1 = rb1.solutions[0].eigenvalue.unwrap()[0];
    let err_b1 = ((nb1 - n_diel) / n_diel).abs();
    assert!(err_b1 < 1e-4, "cdt3d Bloch BZ=1 n_B={nb1:.8} vs {n_diel} (rel {err_b1:.2e})");

    let mut pb2 = pb1.clone();
    pb2.study = EmsStudy::Bloch { freq, n_target: n_diel + 0.02, n_modes: 2, brillouin_zone: 2 };
    let rb2 = common::solve(&g.mesh, &pb2).unwrap();
    let nb2 = rb2.solutions[0].eigenvalue.unwrap()[0];
    let want_nb2 = n_diel + lambda0 / ly;
    let err_b2 = ((nb2 - want_nb2) / want_nb2).abs();
    assert!(err_b2 < 1e-4, "cdt3d Bloch BZ=2 n_B={nb2:.8} vs {want_nb2:.8} (rel {err_b2:.2e})");

    // 2. Check `Study::Cavity` Floquet-Bloch empty/dielectric box fundamental dispersion `f = c * k_x / (2 * pi * n)`:
    let theta_x = 0.30 * std::f64::consts::PI;
    let f_exact = C0 * (theta_x / lx) / (2.0 * std::f64::consts::PI * n_diel);
    let mut pc = EmsProblem::new(EmsStudy::Cavity { f_search: 0.9 * f_exact, n_modes: 4 }, 2);
    for d in &g.labels.domains {
        pc.materials.set(d.id, "eps_r", n_diel * n_diel);
    }
    pc.periodic = vec![Periodic { phase: theta_x, ..per_x }, per_y, per_z];
    let rc = common::solve(&g.mesh, &pc).unwrap();
    let f_fem = rc
        .solutions
        .iter()
        .filter_map(|s| s.eigenvalue.map(|ev| ev[0]))
        .filter(|f| *f > 0.5 * f_exact)
        .min_by(|a, b| (a - f_exact).abs().total_cmp(&(b - f_exact).abs()))
        .expect("cdt3d Floquet cavity eigenvalue");
    let err_c = ((f_fem - f_exact) / f_exact).abs();
    assert!(err_c < 1e-4, "cdt3d Floquet cavity f_fem={f_fem:.6e} vs exact {f_exact:.6e} (rel {err_c:.2e})");
}
