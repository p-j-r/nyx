// SPDX-License-Identifier: (AGPL-3.0-only OR LicenseRef-nyx-Commercial) AND BSD-2-Clause
// Copyright (C) 2026 p-j-r
//! Joint vertical-slice acceptance benchmarks (`FEMCORE_3D_MESHING_SPEC.md` §5):
//! 1. 3D cQED cylindrical cavity + orthogonal X-axis coax port + center pin (`curved = true`)
//! 2. Non-Manhattan 45-degree arched CPW airbridge + `Op::Sheet` strips
//! 3. 500 x 220 nm SOI tapered waveguide + 15-degree angled OMC nanobeam with circular holes
//! 4. WGM microtoroid (`Torus`) on conical pedestal (`Cone`) + cylindrical PML
//! 5. KOH slanted-wall MEMS cavity + circular release holes + `top_elec` `Op::Sheet`

use femcore::mesh::mixed::MixedDiscretisation;
use femcore::mesh::{Mesh, SimplexMesh};
use femcore::meshing::curve3::{scaled_jacobian_min, MIN_SCALED_JACOBIAN};
use femcore::meshing::geomdrive::{GeomMeshOpts, MeshedGeom};
use femcore::meshing::request::{mesh_request, MeshRequest};
use femcore::meshing::{mesh_model, MeshPlan};
use geom::expr::Expr;
use geom::model::{Axis, Model, PmlCoordKind, TStep};
use std::collections::BTreeSet;

fn bench_mesh(tag: &str, m: &Model, plan: &MeshPlan) -> MeshedGeom {
    mesh_model(&m.list, plan).unwrap_or_else(|e| panic!("{tag}: mesh_model failed: {e}"))
}

fn rot(axis: Axis, deg: f64, about: [f64; 3]) -> TStep {
    TStep::Rotate {
        axis,
        deg: Expr::Num(deg),
        about: [
            Expr::Num(about[0]),
            Expr::Num(about[1]),
            Expr::Num(about[2]),
        ],
    }
}

fn assert_no_cdt_fallback(warnings: &[String]) {
    assert!(
        !warnings
            .iter()
            .any(|w| w.contains("cdt3d fallback to lattice mesher")),
        "expected direct cdt3d without lattice fallback, got warnings: {warnings:?}"
    );
}

fn assert_curved_cells_certified(mesh: &SimplexMesh) {
    assert!(
        mesh.has_curved(),
        "expected curved edge nodes on curved 3D geometry"
    );
    let mut curved_count = 0usize;
    let mut min_sj = f64::INFINITY;
    for c in 0..mesh.n_cells() {
        if mesh.cell_is_curved(c) {
            let sj = scaled_jacobian_min(mesh, c);
            assert!(
                sj > MIN_SCALED_JACOBIAN,
                "curved cell {c} failed Bernstein Jacobian threshold: {sj} <= {MIN_SCALED_JACOBIAN}"
            );
            min_sj = min_sj.min(sj);
            curved_count += 1;
        }
    }
    assert!(curved_count > 0, "expected >= 1 curved cell");
    assert!(min_sj > MIN_SCALED_JACOBIAN);
}

fn mesh_digest(g: &MeshedGeom) -> (usize, usize, u64) {
    let m = &g.mesh;
    let mut h = 0xcbf2_9ce4_8422_2325_u64;
    let mut mix = |v: u64| {
        h ^= v;
        h = h.wrapping_mul(0x0100_0000_01b3);
    };
    for &x in &m.points {
        mix(x.to_bits());
    }
    for &v in &m.cells {
        mix(v as u64);
    }
    for &l in &m.cell_labels {
        mix(l as u64);
    }
    for &v in &m.facets {
        mix(v as u64);
    }
    for &l in &m.facet_labels {
        mix(l as u64);
    }
    for (e, p) in m.edge_node_list() {
        mix(e[0] as u64);
        mix(e[1] as u64);
        for &c in &p {
            mix(c.to_bits());
        }
    }
    (m.n_points(), m.n_cells(), h)
}

fn build_b1_model() -> Model {
    let mut m = Model::new_3d();
    let r_cav = 0.015;
    let r_coax_out = 0.015;
    let r_pin = 0.004;
    let cavity = m.cylinder("cavity", (0.0, 0.0, -0.016), r_cav, 0.032);
    let coax_port = m.cylinder_along("coax_port", Axis::X, (0.0, 0.0, 0.0), r_coax_out, 0.021);
    let vacuum_space = m.union("cavity_vac", &[cavity, coax_port]);
    let center_pin = m.cylinder_along("center_pin", Axis::X, (0.004, 0.0, 0.0), r_pin, 0.017);
    let vac_with_hole = m.difference("vac_diff", vacuum_space, &[center_pin]);
    m.overlay(&[("vacuum", vac_with_hole), ("pin", center_pin)]);
    m
}

fn build_b2_model() -> Model {
    let mut m = Model::new_3d();
    let sub = m.box_("sub", (-200e-6, -200e-6, -150e-6), (200e-6, 200e-6, 0.0));
    let air = m.box_("air", (-200e-6, -200e-6, 0.0), (200e-6, 200e-6, 150e-6));

    let gnd_l = m.rect("gnd_l", (-120e-6, -120e-6), (-20e-6, 120e-6));
    let sig = m.rect("sig", (-10e-6, -120e-6), (10e-6, 120e-6));
    let gnd_r = m.rect("gnd_r", (20e-6, -120e-6), (120e-6, 120e-6));
    m.sheet("sh_gnd_l", gnd_l, 0.0);
    m.sheet("sh_sig", sig, 0.0);
    m.sheet("sh_gnd_r", gnd_r, 0.0);

    let leg_l = m.box_("leg_l", (-40e-6, -12e-6, 0.0), (-25e-6, 12e-6, 18e-6));
    let leg_r = m.box_("leg_r", (25e-6, -12e-6, 0.0), (40e-6, 12e-6, 18e-6));
    let span_raw = m.box_("span", (-32e-6, -12e-6, 16e-6), (32e-6, 12e-6, 26e-6));
    let span_tilted = m.transform(
        "span_tilted",
        span_raw,
        vec![rot(Axis::Y, 12.0, [0.0, 0.0, 21e-6])],
    );
    let bridge_raw = m.union("bridge_raw", &[leg_l, leg_r, span_tilted]);
    let bridge_45 = m.transform(
        "bridge_45",
        bridge_raw,
        vec![rot(Axis::Z, 45.0, [0.0, 0.0, 0.0])],
    );

    m.overlay(&[("sub", sub), ("air", air), ("bridge", bridge_45)]);
    m
}

fn build_b3_model() -> Model {
    let mut m = Model::new_3d();
    let clad = m.box_("clad", (-4e-6, -2e-6, -1e-6), (4e-6, 2e-6, 1.2e-6));
    let wg_base = m.rounded_rect("wg_base", (-3.5e-6, -250e-9), (-0.8e-6, 250e-9), 50e-9);
    let wg_taper = m.extrude_tapered("wg_taper", wg_base, 0.0, 220e-9, 8.0);

    let beam = m.box_("beam", (-1.0e-6, -300e-9, 0.0), (3.2e-6, 300e-9, 220e-9));
    let h1 = m.cylinder("h1", (0.2e-6, 0.0, -50e-9), 110e-9, 320e-9);
    let h2 = m.cylinder("h2", (1.2e-6, 0.0, -50e-9), 120e-9, 320e-9);
    let pierced = m.difference("pierced", beam, &[h1, h2]);
    let omc = m.transform("omc", pierced, vec![rot(Axis::Z, 15.0, [0.0, 0.0, 110e-9])]);

    let si_core = m.union("si_core", &[wg_taper, omc]);
    m.overlay(&[("clad", clad), ("Si", si_core)]);
    m
}

fn build_b4_model() -> Model {
    let mut m = Model::new_3d();
    let air = m.cylinder("air", (0.0, 0.0, -10e-6), 40e-6, 40e-6);
    let pedestal = m.cone("pedestal", (0.0, 0.0, 0.0), 16e-6, 23e-6, 13.5e-6);
    let toroid = m.torus("toroid", (0.0, 0.0, 13.0e-6), 24e-6, 4.0e-6);
    let fused = m.union("device", &[pedestal, toroid]);

    m.overlay(&[("air", air), ("device", fused)]);
    m.absorbing_layer("pml", PmlCoordKind::Cylindrical, 10e-6, 5.0);
    m
}

fn build_b5_model() -> Model {
    let mut m = Model::new_3d();
    let wafer = m.box_("wafer", (-5.0, -5.0, -2.0), (5.0, 5.0, 1.0));
    let pit_prof = m.rect("pit_prof", (-3.0, -3.0), (3.0, 3.0));
    let pit = m.extrude_tapered("pit", pit_prof, -0.5, 1.05, 35.0);
    let h1 = m.cylinder("rel1", (-1.5, 0.0, -1.0), 0.45, 2.2);
    let h2 = m.cylinder("rel2", (1.5, 0.0, -1.0), 0.45, 2.2);
    let mems = m.difference("mems", wafer, &[pit, h1, h2]);

    let el = m.rect("elec", (-3.5, -1.2), (3.5, 1.2));
    m.sheet("top_elec", el, 0.4);
    let air = m.box_("air", (-5.0, -5.0, -2.0), (5.0, 5.0, 2.0));
    m.overlay(&[("air", air), ("mems", mems)]);
    m
}

#[test]
fn b1_cqed_cylindrical_cavity_x_coax_pin_curved() {
    let m = build_b1_model();
    let plan = MeshPlan {
        opts: GeomMeshOpts {
            curved: true,
            ..GeomMeshOpts::new(0.0045)
        },
        ..MeshPlan::simple(0.0045)
    };
    let g = bench_mesh("B1", &m, &plan);
    assert_no_cdt_fallback(&g.warnings);
    g.mesh.check().expect("B1 mesh check");

    let vac = g.domain("vacuum").expect("vacuum domain");
    let pin = g.domain("pin").expect("pin domain");
    let doms: BTreeSet<i32> = g.mesh.cell_labels.iter().copied().collect();
    assert!(
        doms.contains(&vac) && doms.contains(&pin),
        "missing domain in {doms:?}"
    );
    assert_curved_cells_certified(&g.mesh);
}

#[test]
fn b2_cpw_airbridge_45deg_with_sheets() {
    let m = build_b2_model();
    let plan = MeshPlan::simple(35e-6);
    let g = bench_mesh("B2", &m, &plan);
    assert_no_cdt_fallback(&g.warnings);
    g.mesh.check().expect("B2 mesh check");

    let doms: BTreeSet<i32> = g.mesh.cell_labels.iter().copied().collect();
    for name in ["sub", "air", "bridge"] {
        let id = g
            .domain(name)
            .unwrap_or_else(|| panic!("missing domain {name}"));
        assert!(doms.contains(&id), "domain {name} ({id}) has zero cells");
    }
    let facet_labs: BTreeSet<i32> = g.mesh.facet_labels.iter().copied().collect();
    for sh in ["sh_gnd_l", "sh_sig", "sh_gnd_r"] {
        let labs = g.boundary(sh);
        assert!(!labs.is_empty(), "expected boundary labels for sheet {sh}");
        assert!(
            labs.iter().any(|l| facet_labs.contains(l)),
            "sheet {sh} facets missing from mesh"
        );
    }
}

#[test]
fn b3_soi_500x220nm_taper_and_angled_omc_nanobeam() {
    let m = build_b3_model();
    let plan = MeshPlan {
        opts: GeomMeshOpts {
            curved: true,
            ..GeomMeshOpts::new(0.45e-6)
        },
        ..MeshPlan::simple(0.45e-6)
    };
    let g = bench_mesh("B3", &m, &plan);
    assert_no_cdt_fallback(&g.warnings);
    g.mesh.check().expect("B3 mesh check");

    let doms: BTreeSet<i32> = g.mesh.cell_labels.iter().copied().collect();
    for name in ["clad", "Si"] {
        let id = g
            .domain(name)
            .unwrap_or_else(|| panic!("missing domain {name}"));
        assert!(doms.contains(&id), "domain {name} ({id}) has zero cells");
    }
    assert_curved_cells_certified(&g.mesh);
}

#[test]
fn b4_wgm_toroid_on_pedestal_with_cylindrical_pml() {
    let m = build_b4_model();
    let req = MeshRequest {
        h: 8.0e-6,
        max_dev: Some(1.5e-6),
        curved: true,
        ..MeshRequest::default()
    };
    let (g, rep) = mesh_request(&m.list, &req).expect("B4 must mesh with cylindrical PML");
    assert_no_cdt_fallback(&g.warnings);
    assert!(
        rep.pml_warnings.is_empty(),
        "unexpected pml_warnings: {:?}",
        rep.pml_warnings
    );
    g.mesh.check().expect("B4 simplex mesh check");

    let Mesh::D3(cm) = g.cells.as_ref().expect("B4 uncut CellMesh<3>") else {
        panic!("expected 3D CellMesh");
    };
    for c in 0..cm.n_cells() {
        assert!(
            cm.measure(c) > 0.0,
            "B4 CellMesh cell {c} non-positive measure"
        );
    }
    MixedDiscretisation::from_cell_mesh(cm)
        .expect("B4 MixedDiscretisation")
        .validate_conforming()
        .expect("B4 CellMesh must be conforming");
    assert!(
        rep.element_counts.get("prism").copied().unwrap_or(0) > 0,
        "expected structured prism PML cells, got {:?}",
        rep.element_counts
    );
    assert!(
        rep.element_counts.get("hex").copied().unwrap_or(0) > 0,
        "expected structured hex PML cells, got {:?}",
        rep.element_counts
    );
    let min_sj = rep
        .min_pml_scaled_jacobian
        .expect("min_pml_scaled_jacobian");
    // `geom` tessellates circular cylinder endcaps as a 116-wedge radial pie fan at the axis,
    // which analytically bounds extruded axial prism scaled Jacobian at sin(2*pi/116) ~= 0.054
    // (and ~0.027 at corner wedges).
    assert!(
        min_sj > 0.01 && min_sj.is_finite(),
        "cylindrical PML scaled Jacobian invalid: {min_sj}"
    );

    let doms: BTreeSet<i32> = cm.label.iter().copied().collect();
    for name in ["air", "device", "air.pml_radial"] {
        let id = g
            .domain(name)
            .unwrap_or_else(|| panic!("missing domain {name}"));
        assert!(
            doms.contains(&id),
            "domain {name} ({id}) missing in CellMesh labels"
        );
    }
}

#[test]
fn b5_koh_mems_cavity_release_holes_and_sheet_electrode() {
    let m = build_b5_model();
    let plan = MeshPlan::simple(1.2);
    let g = bench_mesh("B5", &m, &plan);
    assert_no_cdt_fallback(&g.warnings);
    g.mesh.check().expect("B5 mesh check");

    let doms: BTreeSet<i32> = g.mesh.cell_labels.iter().copied().collect();
    for name in ["air", "mems"] {
        let id = g
            .domain(name)
            .unwrap_or_else(|| panic!("missing domain {name}"));
        assert!(doms.contains(&id), "domain {name} ({id}) has zero cells");
    }
    let facet_labs: BTreeSet<i32> = g.mesh.facet_labels.iter().copied().collect();
    let top_elec = g.boundary("top_elec");
    assert!(
        !top_elec.is_empty(),
        "expected boundary labels for top_elec"
    );
    assert!(
        top_elec.iter().any(|l| facet_labs.contains(l)),
        "top_elec sheet facets missing from mesh"
    );
}

#[test]
fn b1_b5_determinism_digest() {
    let g1_a = mesh_model(
        &build_b1_model().list,
        &MeshPlan {
            opts: GeomMeshOpts {
                curved: true,
                ..GeomMeshOpts::new(0.0045)
            },
            ..MeshPlan::simple(0.0045)
        },
    )
    .unwrap();
    let g1_b = mesh_model(
        &build_b1_model().list,
        &MeshPlan {
            opts: GeomMeshOpts {
                curved: true,
                ..GeomMeshOpts::new(0.0045)
            },
            ..MeshPlan::simple(0.0045)
        },
    )
    .unwrap();
    let d1_a = mesh_digest(&g1_a);
    let d1_b = mesh_digest(&g1_b);
    assert_eq!(d1_a, d1_b, "B1 must be bit-identical across runs");

    let g2 = mesh_model(&build_b2_model().list, &MeshPlan::simple(35e-6)).unwrap();
    let g3 = mesh_model(
        &build_b3_model().list,
        &MeshPlan {
            opts: GeomMeshOpts {
                curved: true,
                ..GeomMeshOpts::new(0.45e-6)
            },
            ..MeshPlan::simple(0.45e-6)
        },
    )
    .unwrap();
    let (g4, _) = mesh_request(
        &build_b4_model().list,
        &MeshRequest {
            h: 8.0e-6,
            max_dev: Some(1.5e-6),
            curved: true,
            ..MeshRequest::default()
        },
    )
    .unwrap();
    let g5 = mesh_model(&build_b5_model().list, &MeshPlan::simple(1.2)).unwrap();
    println!(
        "DETERMINISM_DIGEST b1={d1_a:?} b2={:?} b3={:?} b4={:?} b5={:?}",
        mesh_digest(&g2),
        mesh_digest(&g3),
        mesh_digest(&g4),
        mesh_digest(&g5),
    );
}
