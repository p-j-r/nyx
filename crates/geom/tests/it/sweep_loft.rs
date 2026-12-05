// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 3 Track 3A acceptance tests (`Sweep3`, `Loft3`, `Op::Sweep`, `Op::Loft`, Option 1.5 PLC):
//! 1. Curved arched CPW airbridge (`Op::Sweep` cubic Bézier over `Box` substrate + `Op::Sheet` CPW traces)
//! 2. Vertical-launch 3D wirebond (`Op::Sweep` 3D spline) & `Line -> Arc -> Line` Euler/arc waveguide bend
//! 3. Rib-to-strip smooth SOI photonic taper (`Op::Loft` with C1/C2 axial splines + Boolean union/diff)
//! 4. Arbitrary `Pose3` (translate/rotate/mirror), closed-loop hollow sweep, and 0-ULP 1-vs-8 thread determinism
//! 5. `FeatureList` JSON serde round-trip and `rustc` compilation verification of `to_rust()`

use geom::curve3::CreaseGeom;
use geom::eval::{Evaluated, Tier};
use geom::model::*;

fn rot(axis: Axis, deg: f64, about: [f64; 3]) -> TStep {
    TStep::Rotate { axis, deg: deg.into(), about: [about[0].into(), about[1].into(), about[2].into()] }
}

fn verify_plc_and_projection(ev: &Evaluated, min_tris: usize, expected_kind: &str) {
    let cx = ev.complex();
    cx.check_topo().expect("check_topo failed");
    cx.check_geom().expect("check_geom failed");

    let cx3 = ev.complex3().expect("Sweep/Loft model must evaluate via Option 1.5 Complex3");
    assert!(
        cx3.surfaces.iter().any(|s| s.kind_name() == expected_kind),
        "expected at least one '{expected_kind}' surface in Complex3"
    );

    let plc = ev.tagged_plc().expect("Sweep/Loft model must produce TaggedPlc");
    plc.watertight_check().expect("TaggedPlc::watertight_check failed");
    assert!(plc.tris.len() >= min_tris, "expected >= {min_tris} PLC triangles, got {}", plc.tris.len());

    let diag = ev.bounds().diagonal().max(1e-9);
    let mut worst_proj = 0.0_f64;
    for t in &plc.tris {
        let surf = cx3.surfaces.get(t.surface_id.0 as usize).expect("valid SurfaceId");
        let mid = [
            (plc.verts[t.v[0] as usize][0] + plc.verts[t.v[1] as usize][0] + plc.verts[t.v[2] as usize][0]) / 3.0,
            (plc.verts[t.v[0] as usize][1] + plc.verts[t.v[1] as usize][1] + plc.verts[t.v[2] as usize][1]) / 3.0,
            (plc.verts[t.v[0] as usize][2] + plc.verts[t.v[1] as usize][2] + plc.verts[t.v[2] as usize][2]) / 3.0,
        ];
        let h1 = surf.project(mid);
        let h2 = surf.project(h1.p);
        let resid = ((h2.p[0] - h1.p[0]).powi(2) + (h2.p[1] - h1.p[1]).powi(2) + (h2.p[2] - h1.p[2]).powi(2)).sqrt();
        worst_proj = worst_proj.max(resid);
    }
    assert!(
        worst_proj <= 1e-12 * diag,
        "Surface3::project residual {worst_proj:.3e} exceeds 1e-12 * diag ({diag:.3e})"
    );

    let dm = ev.tessellate((1e-3 * diag).max(1e-12));
    assert!(!dm.tris.is_empty());
    assert!(dm.points.iter().all(|p| p.iter().all(|c| c.is_finite())));
}

fn build_cpw_airbridge_model_with_transform(rotated_xform: bool) -> Model {
    let mut m = Model::new_3d();
    let sub = m.box_("sub", (-120e-6, -120e-6, -60e-6), (120e-6, 120e-6, 0.0));
    let air_box = m.box_("air_box", (-120e-6, -120e-6, 0.0), (120e-6, 120e-6, 80e-6));

    let gnd_l = m.rect("gnd_l", (-95e-6, -90e-6), (-22e-6, 90e-6));
    let sig = m.rect("sig", (-10e-6, -90e-6), (10e-6, 90e-6));
    let gnd_r = m.rect("gnd_r", (22e-6, -90e-6), (95e-6, 90e-6));
    m.sheet("sh_gnd_l", gnd_l, 0.0);
    m.sheet("sh_sig", sig, 0.0);
    m.sheet("sh_gnd_r", gnd_r, 0.0);

    // 2D bridge cross-section: 16 um wide along Bishop u (+Y), 3 um thick along Bishop v.
    let xs = m.rect("bridge_xs", (-8e-6, -1.5e-6), (8e-6, 1.5e-6));
    let arch = m.sweep_with_up(
        "bridge_raw",
        xs,
        vec![SpineSeg::cubic((-36e-6, 0.0, -3e-6), (-36e-6, 0.0, 28e-6), (36e-6, 0.0, 28e-6), (36e-6, 0.0, -3e-6))],
        (0.0, 1.0, 0.0),
    );
    let bridge = if rotated_xform {
        m.transform("bridge", arch, vec![rot(Axis::Z, 25.0, [0.0, 0.0, 0.0])])
    } else {
        m.translate("bridge", arch, (0.0, 0.0, 0.0))
    };

    let si = m.difference("si", sub, &[bridge]);
    let air = m.difference("air", air_box, &[bridge]);
    m.overlay(&[("Si", si), ("Air", air), ("Bridge", bridge)]);
    m
}

fn build_cpw_airbridge_model() -> Model {
    build_cpw_airbridge_model_with_transform(true)
}

fn build_wirebond_model() -> Model {
    let mut m = Model::new_3d();
    let sub = m.box_("sub", (-40e-6, -40e-6, -40e-6), (180e-6, 90e-6, 0.0));
    let air_box = m.box_("air_box", (-40e-6, -40e-6, 0.0), (180e-6, 90e-6, 120e-6));

    // Non-planar 3D vertical-launch / vertical-landing wirebond spline.
    let wire_xs = m.circle("wire_xs", (0.0, 0.0), 10e-6);
    let wire = m.sweep(
        "wirebond",
        wire_xs,
        vec![SpineSeg::cubic((0.0, 0.0, -5e-6), (0.0, 0.0, 65e-6), (130e-6, 45e-6, 80e-6), (130e-6, 45e-6, -5e-6))],
    );

    let si = m.difference("si", sub, &[wire]);
    let air = m.difference("air", air_box, &[wire]);
    m.overlay(&[("Si", si), ("Air", air), ("Wire", wire)]);
    m
}

fn build_arc_waveguide_model() -> Model {
    let mut m = Model::new_3d();
    let clad_box = m.box_("clad_box", (-3.5e-6, -2.0e-6, -1.5e-6), (5.5e-6, 6.0e-6, 1.5e-6));
    let xs = m.rounded_rect("wg_xs", (-0.11e-6, -0.25e-6), (0.11e-6, 0.25e-6), 0.03e-6);
    let wg = m.sweep_with_up(
        "wg_bend",
        xs,
        vec![
            SpineSeg::line((-2.5e-6, 0.0, 0.0), (0.0, 0.0, 0.0)),
            SpineSeg::arc((0.0, 2.5e-6, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), 90.0),
            SpineSeg::line((2.5e-6, 2.5e-6, 0.0), (2.5e-6, 5.0e-6, 0.0)),
        ],
        (0.0, 0.0, 1.0),
    );
    let clad = m.difference("clad", clad_box, &[wg]);
    m.overlay(&[("Clad", clad), ("Core", wg)]);
    m
}

fn build_rib_to_strip_taper_model(interp: LoftInterp) -> Model {
    let mut m = Model::new_3d();
    let clad_box = m.box_("clad_box", (-3.0e-6, -2.0e-6, -1.5e-6), (3.0e-6, 14.0e-6, 1.5e-6));

    let s0 = m.rect("rib_start", (-1.4e-6, 0.0), (1.4e-6, 0.22e-6));
    let s1 = m.rect("rib_mid1", (-0.95e-6, 0.0), (0.95e-6, 0.22e-6));
    let s2 = m.rounded_rect("rib_mid2", (-0.55e-6, 0.0), (0.55e-6, 0.22e-6), 0.03e-6);
    let s3 = m.rounded_rect("rib_mid3", (-0.32e-6, 0.0), (0.32e-6, 0.22e-6), 0.025e-6);
    let s4 = m.rect("strip_end", (-0.25e-6, 0.0), (0.25e-6, 0.22e-6));

    let taper =
        m.loft_along("taper", Axis::Y, &[(s0, 0.0), (s1, 3.0e-6), (s2, 6.0e-6), (s3, 9.0e-6), (s4, 12.0e-6)], interp);
    let in_rib = m.extrude_along("in_rib", Axis::Y, s0, -1.5e-6, 0.0);
    let out_strip = m.extrude_along("out_strip", Axis::Y, s4, 12.0e-6, 13.5e-6);
    let core = m.union("core", &[in_rib, taper, out_strip]);
    let clad = m.difference("clad", clad_box, &[core]);
    m.overlay(&[("Clad", clad), ("Core", core)]);
    m
}

#[test]
fn cpw_airbridge_curved_sweep_over_substrate_and_sheets() {
    let m = build_cpw_airbridge_model();
    let ev = m.eval(Tier::Complex).expect("curved CPW airbridge eval failed");
    verify_plc_and_projection(&ev, 80, "sweep");

    let cx3 = ev.complex3().expect("Complex3 expected");
    assert!(
        cx3.creases.iter().any(|cr| matches!(cr, CreaseGeom::TransversePair { .. })),
        "expected TransversePair creases where Sweep intersects flat substrate/sheet planes"
    );
}

#[test]
fn wirebond_and_curved_waveguide_sweeps() {
    let wb = build_wirebond_model();
    let ev_wb = wb.eval(Tier::Complex).expect("3D wirebond sweep eval failed");
    verify_plc_and_projection(&ev_wb, 80, "sweep");

    let wg = build_arc_waveguide_model();
    let ev_wg = wg.eval(Tier::Complex).expect("Line->Arc->Line waveguide sweep eval failed");
    verify_plc_and_projection(&ev_wg, 60, "sweep");
}

#[test]
fn rib_to_strip_photonic_taper_loft_and_booleans() {
    for interp in [LoftInterp::CatmullRom, LoftInterp::CubicSplineC2, LoftInterp::SmoothStepC2] {
        let m = build_rib_to_strip_taper_model(interp);
        let ev = m.eval(Tier::Complex).unwrap_or_else(|e| panic!("Loft ({interp:?}) eval failed: {e}"));
        verify_plc_and_projection(&ev, 40, "loft");
    }
}

#[test]
fn mirrored_pose3_closed_hollow_sweep_and_zero_ulp_determinism() {
    let mut m = Model::new_3d();
    let box_dom = m.box_("dom", (-3.0, -3.0, -2.0), (3.0, 3.0, 2.0));

    let r_out = m.circle("outer_c", (0.0, 0.0), 0.25);
    let r_in = m.circle("inner_c", (0.0, 0.0), 0.12);
    let ring_xs = m.difference("ring_xs", r_out, &[r_in]);
    let torus_tube = m.sweep_closed(
        "hollow_ring",
        ring_xs,
        vec![
            SpineSeg::arc((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0), 180.0),
            SpineSeg::arc((0.0, 0.0, 0.0), (-1.0, 0.0, 0.0), (0.0, 0.0, 1.0), 180.0),
        ],
        None::<(f64, f64, f64)>,
    );
    let posed = m.transform(
        "posed_ring",
        torus_tube,
        vec![
            rot(Axis::X, 30.0, [0.0, 0.0, 0.0]),
            TStep::Mirror { axis: Axis::Z, at: 0.2.into() },
            TStep::Translate([0.2.into(), (-0.1).into(), 0.1.into()]),
        ],
    );
    let dom = m.difference("dom_cut", box_dom, &[posed]);
    m.overlay(&[("Clad", dom), ("Tube", posed)]);

    let a = m.eval(Tier::Complex).expect("closed mirrored sweep failed");
    verify_plc_and_projection(&a, 80, "sweep");
    assert!(a.volume(0) > 0.0 && a.volume(1) > 0.0);

    #[cfg(feature = "parallel")]
    {
        let p1 = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let p8 = rayon::ThreadPoolBuilder::new().num_threads(8).build().unwrap();
        let a1 = p1.install(|| m.eval(Tier::Complex).unwrap());
        let b8 = p8.install(|| m.eval(Tier::Complex).unwrap());
        assert_eq!(a1.topology_signature(), b8.topology_signature());
        assert_eq!(a1.volume(0).to_bits(), b8.volume(0).to_bits());
        let pa = a1.tagged_plc().unwrap();
        let pb = b8.tagged_plc().unwrap();
        assert_eq!(pa.verts.len(), pb.verts.len());
        assert_eq!(pa.tris, pb.tris);
        assert_eq!(pa.creases, pb.creases);
        for (va, vb) in pa.verts.iter().zip(&pb.verts) {
            assert_eq!(va[0].to_bits(), vb[0].to_bits());
            assert_eq!(va[1].to_bits(), vb[1].to_bits());
            assert_eq!(va[2].to_bits(), vb[2].to_bits());
        }
    }
}

#[test]
fn feature_list_serde_roundtrip_and_to_rust_compiles() {
    // Also verify serde roundtrip with Transform(Rotate).
    let rotated_airbridge = build_cpw_airbridge_model();
    let json_rot = serde_json::to_string_pretty(&rotated_airbridge.list).expect("serialize rotated airbridge");
    let dec_rot: FeatureList = serde_json::from_str(&json_rot).expect("deserialize rotated airbridge");
    assert_eq!(dec_rot, rotated_airbridge.list);

    let models = [
        ("airbridge", build_cpw_airbridge_model_with_transform(false)),
        ("wirebond", build_wirebond_model()),
        ("arc_wg", build_arc_waveguide_model()),
        ("taper", build_rib_to_strip_taper_model(LoftInterp::CubicSplineC2)),
    ];

    let mut rust_src = String::from(
        "#[allow(unused_imports, unused_variables)]\nuse geom::{expr::Expr, expr::Expr::*, model::*, select::*};\n",
    );
    for (tag, model) in &models {
        let json = serde_json::to_string_pretty(&model.list).expect("serialize FeatureList");
        let decoded: FeatureList = serde_json::from_str(&json).expect("deserialize FeatureList");
        assert_eq!(decoded, model.list, "serde roundtrip mismatch for {tag}");

        let code = model.list.to_rust();
        assert!(
            !code.contains("Op::Sweep") && !code.contains("Op::Loft"),
            "to_rust fell back to raw Debug syntax for Sweep/Loft in {tag}:\n{code}"
        );

        rust_src.push_str(&format!("pub fn build_{tag}() -> FeatureList {{\n"));
        for line in code.lines() {
            rust_src.push_str("    ");
            rust_src.push_str(line);
            rust_src.push('\n');
        }
        rust_src.push_str("    m.list\n}\n");
    }

    // Verify `to_rust()` output compiles cleanly with `rustc` against the built `geom` rlib.
    let exe = std::env::current_exe().expect("current test exe");
    let deps_dir = exe.parent().expect("deps dir");
    let target_profile_dir = deps_dir.parent().expect("target profile dir");
    let rlib_direct = target_profile_dir.join("libgeom.rlib");
    let rlib = if rlib_direct.exists() {
        rlib_direct
    } else {
        std::fs::read_dir(deps_dir)
            .expect("read deps dir")
            .filter_map(|e| e.ok())
            .map(|e| e.path())
            .find(|p| {
                p.extension().is_some_and(|ext| ext == "rlib")
                    && p.file_name().is_some_and(|n| n.to_string_lossy().starts_with("libgeom"))
            })
            .expect("locate compiled libgeom.rlib in target dir")
    };

    let tmp_dir = std::env::temp_dir().join(format!("nyx_sweep_loft_torust_{}", std::process::id()));
    std::fs::create_dir_all(&tmp_dir).expect("create temp compile dir");
    let src_path = tmp_dir.join("printed.rs");
    let out_path = tmp_dir.join("libprinted.rlib");
    std::fs::write(&src_path, &rust_src).expect("write generated rust snippet");

    let output = std::process::Command::new("rustc")
        .arg("--edition")
        .arg("2021")
        .arg("--crate-type")
        .arg("lib")
        .arg("--crate-name")
        .arg("printed_check")
        .arg("--extern")
        .arg(format!("geom={}", rlib.display()))
        .arg("-L")
        .arg(format!("dependency={}", deps_dir.display()))
        .arg(&src_path)
        .arg("-o")
        .arg(&out_path)
        .output()
        .expect("invoke rustc on FeatureList::to_rust output");

    let _ = std::fs::remove_dir_all(&tmp_dir);
    assert!(
        output.status.success(),
        "rustc failed to compile to_rust() output:\n{}\nsource:\n{}",
        String::from_utf8_lossy(&output.stderr),
        rust_src
    );
}
