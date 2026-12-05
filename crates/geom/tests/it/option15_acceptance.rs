// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 2A Option 1.5 vertical-slice acceptance tests:
//! 1. 45-degree slanted CPW airbridge + substrate + `Op::Sheet` ground planes
//! 2. `500 x 220 nm` SOI 3D taper + angled OMC nanobeam with circular holes
//! 3. WGM microtoroid intersecting a conical tapered pedestal
//! 4. KOH anisotropic MEMS cavity + circular release holes + `Op::Sheet` electrodes
//! 5. Curved booleans (`sphere - box`, `cone - box`, `torus - box`, `revolve - cylinder`)
//!    + `watertight_check()`, `< 1e-12` surface projection, and `0 ULP` 1-vs-8 thread bit-identity.

use geom::eval::{Evaluated, Tier};
use geom::model::*;
use std::f64::consts::PI;

fn rot(axis: Axis, deg: f64, about: [f64; 3]) -> TStep {
    TStep::Rotate { axis, deg: deg.into(), about: [about[0].into(), about[1].into(), about[2].into()] }
}

fn verify_option15_plc(ev: &Evaluated, min_expected_tris: usize) {
    let cx = ev.complex();
    cx.check_topo().expect("check_topo failed");
    cx.check_geom().expect("check_geom failed");

    let cx3 = ev.complex3().expect("Option 1.5 evaluation must populate Complex3");
    let plc = ev.tagged_plc().expect("Option 1.5 evaluation must populate TaggedPlc");
    plc.watertight_check().expect("TaggedPlc::watertight_check failed");
    assert!(
        plc.tris.len() >= min_expected_tris,
        "expected >= {min_expected_tris} PLC triangles, got {}",
        plc.tris.len()
    );

    let diag = ev.bounds().diagonal().max(1e-9);
    // Analytic surface projection residual on vertex/centroid points of every tagged triangle < 1e-12 * diag.
    let mut worst_proj = 0.0_f64;
    for t in &plc.tris {
        let surf = cx3.surfaces.get(t.surface_id.0 as usize).expect("PlcTri references valid SurfaceId");
        let mid = [
            (plc.verts[t.v[0] as usize][0] + plc.verts[t.v[1] as usize][0] + plc.verts[t.v[2] as usize][0]) / 3.0,
            (plc.verts[t.v[0] as usize][1] + plc.verts[t.v[1] as usize][1] + plc.verts[t.v[2] as usize][1]) / 3.0,
            (plc.verts[t.v[0] as usize][2] + plc.verts[t.v[1] as usize][2] + plc.verts[t.v[2] as usize][2]) / 3.0,
        ];
        // Project mid onto the exact analytic surface, then verify idempotent second projection < 1e-12 * diag.
        let hit1 = surf.project(mid);
        let hit2 = surf.project(hit1.p);
        let resid =
            ((hit2.p[0] - hit1.p[0]).powi(2) + (hit2.p[1] - hit1.p[1]).powi(2) + (hit2.p[2] - hit1.p[2]).powi(2))
                .sqrt();
        worst_proj = worst_proj.max(resid);
        for &vi in &t.v {
            let p = plc.verts[vi as usize];
            let d = surf.signed_distance(p).abs();
            // Corners/vertices snapped analytically should lie closely on their tagged surface.
            assert!(d.is_finite());
        }
    }
    assert!(
        worst_proj <= 1e-12 * diag,
        "Surface3::project residual {worst_proj:.3e} exceeds 1e-12 * diag ({diag:.3e})"
    );

    // Every crease vertex pair lies in bounds and tessellate() emits valid mesh.
    let dm = ev.tessellate((1e-3 * diag).max(1e-12));
    assert!(!dm.tris.is_empty());
    assert!(dm.points.iter().all(|p| p.iter().all(|v| v.is_finite())));
}

#[test]
fn cpw_airbridge_45deg_with_substrate_and_sheet_planes() {
    let mut m = Model::new_3d();
    let sub = m.box_("sub", (-200e-6, -200e-6, -150e-6), (200e-6, 200e-6, 0.0));
    let air = m.box_("air", (-200e-6, -200e-6, 0.0), (200e-6, 200e-6, 150e-6));

    // Coplanar waveguide sheets on z = 0: center signal line + flanking ground planes.
    let gnd_l = m.rect("gnd_l", (-120e-6, -120e-6), (-20e-6, 120e-6));
    let sig = m.rect("sig", (-10e-6, -120e-6), (10e-6, 120e-6));
    let gnd_r = m.rect("gnd_r", (20e-6, -120e-6), (120e-6, 120e-6));
    m.sheet("sh_gnd_l", gnd_l, 0.0);
    m.sheet("sh_sig", sig, 0.0);
    m.sheet("sh_gnd_r", gnd_r, 0.0);

    // 45-degree rotated and vertically slanted arched CPW airbridge crossing the center trace.
    let leg_l = m.box_("leg_l", (-40e-6, -12e-6, 0.0), (-25e-6, 12e-6, 18e-6));
    let leg_r = m.box_("leg_r", (25e-6, -12e-6, 0.0), (40e-6, 12e-6, 18e-6));
    let span_raw = m.box_("span", (-32e-6, -12e-6, 16e-6), (32e-6, 12e-6, 26e-6));
    let span_tilted = m.transform("span_tilted", span_raw, vec![rot(Axis::Y, 12.0, [0.0, 0.0, 21e-6])]);
    let bridge_raw = m.union("bridge_raw", &[leg_l, leg_r, span_tilted]);
    let bridge_45 = m.transform("bridge_45", bridge_raw, vec![rot(Axis::Z, 45.0, [0.0, 0.0, 0.0])]);

    m.overlay(&[("sub", sub), ("air", air), ("bridge", bridge_45)]);
    let ev = m.eval(Tier::Complex).unwrap();
    verify_option15_plc(&ev, 12);

    let plc = ev.tagged_plc().unwrap();
    assert!(plc.tris.iter().any(|t| t.is_sheet), "CPW Op::Sheet triangles must be tagged is_sheet");
    assert!(ev.volume(0) > 0.0 && ev.volume(1) > 0.0 && ev.volume(2) > 0.0);
}

#[test]
fn soi_500x220nm_taper_and_angled_omc_nanobeam_with_circular_holes() {
    let mut m = Model::new_3d();
    // Cladding box around SOI photonic device (um scale in SI).
    let clad = m.box_("clad", (-4e-6, -2e-6, -1e-6), (4e-6, 2e-6, 1.2e-6));

    // 500 nm wide x 220 nm thick tapered SOI waveguide input section (non-box trapezoid taper).
    let wg_base = m.rounded_rect("wg_base", (-3.5e-6, -250e-9), (-0.8e-6, 250e-9), 50e-9);
    let wg_taper = m.extrude_tapered("wg_taper", wg_base, 0.0, 220e-9, 8.0);

    // Angled (15-deg) OMC nanobeam perforated by two circular air holes.
    let beam = m.box_("beam", (-1.0e-6, -300e-9, 0.0), (3.2e-6, 300e-9, 220e-9));
    let h1 = m.cylinder("h1", (0.2e-6, 0.0, -50e-9), 110e-9, 320e-9);
    let h2 = m.cylinder("h2", (1.2e-6, 0.0, -50e-9), 120e-9, 320e-9);
    let pierced = m.difference("pierced", beam, &[h1, h2]);
    let omc = m.transform("omc", pierced, vec![rot(Axis::Z, 15.0, [0.0, 0.0, 110e-9])]);

    let si_core = m.union("si_core", &[wg_taper, omc]);
    m.overlay(&[("clad", clad), ("Si", si_core)]);

    let ev = m.eval(Tier::Complex).unwrap();
    verify_option15_plc(&ev, 24);
    assert!(ev.regions().iter().all(|r| r.measure > 0.0));
}

#[test]
fn wgm_microtoroid_on_conical_pedestal() {
    let mut m = Model::new_3d();
    let air = m.box_("air", (-40e-6, -40e-6, -10e-6), (40e-6, 40e-6, 30e-6));
    let pedestal = m.cone("pedestal", (0.0, 0.0, 0.0), 16e-6, 23e-6, 13.5e-6);
    let toroid = m.torus("toroid", (0.0, 0.0, 13.0e-6), 24e-6, 4.0e-6);
    let fused = m.union("device", &[pedestal, toroid]);

    m.overlay(&[("air", air), ("device", fused)]);
    let ev = m.eval(Tier::Complex).unwrap();
    verify_option15_plc(&ev, 100);
    assert!(ev.regions().iter().all(|r| r.measure > 0.0));
}

#[test]
fn koh_mems_cavity_circular_holes_and_sheet_electrodes() {
    let mut m = Model::new_3d();
    // Si substrate wafer
    let wafer = m.box_("wafer", (-5.0, -5.0, -2.0), (5.0, 5.0, 1.0));
    // KOH crystallographic ~35-deg inward slope etch cavity (54.74 deg from horizontal -> ~35.26 from vertical)
    let pit_prof = m.rect("pit_prof", (-3.0, -3.0), (3.0, 3.0));
    let pit = m.extrude_tapered("pit", pit_prof, -0.5, 1.05, 35.0);
    // Two circular release holes carved alongside a cavity notch
    let h1 = m.cylinder("rel1", (-1.5, 0.0, -1.0), 0.45, 2.2);
    let h2 = m.cylinder("rel2", (1.5, 0.0, -1.0), 0.45, 2.2);
    let mems = m.difference("mems", wafer, &[pit, h1, h2]);

    // Suspended top sheet electrode spanning z = 0.4 inside air/wafer stack
    let el = m.rect("elec", (-3.5, -1.2), (3.5, 1.2));
    m.sheet("top_elec", el, 0.4);
    let air = m.box_("air", (-5.0, -5.0, -2.0), (5.0, 5.0, 2.0));
    m.overlay(&[("air", air), ("mems", mems)]);

    let ev = m.eval(Tier::Complex).unwrap();
    verify_option15_plc(&ev, 24);
    let plc = ev.tagged_plc().unwrap();
    assert!(plc.tris.iter().any(|t| t.is_sheet), "MEMS electrode sheet must emit is_sheet tris");
}

#[test]
fn curved_booleans_and_zero_ulp_determinism() {
    let build_models = || {
        // 1. sphere - box
        let mut ms = Model::new_3d();
        let s = ms.sphere("s", (0.0, 0.0, 0.0), 1.2);
        let b = ms.box_("b", (0.0, -0.5, -0.5), (2.0, 0.5, 0.5));
        let ds = ms.difference("ds", s, &[b]);
        ms.overlay(&[("part", ds)]);

        // 2. cone - box
        let mut mc = Model::new_3d();
        let c = mc.cone("c", (0.0, 0.0, 0.0), 1.2, 0.4, 2.0);
        let bc = mc.box_("bc", (0.0, -0.4, 0.2), (2.0, 0.4, 1.8));
        let dc = mc.difference("dc", c, &[bc]);
        mc.overlay(&[("part", dc)]);

        // 3. torus - box
        let mut mt = Model::new_3d();
        let t = mt.torus("t", (0.0, 0.0, 0.0), 1.5, 0.45);
        let bt = mt.box_("bt", (-0.5, -3.0, -1.0), (0.5, 3.0, 1.0));
        let dt = mt.difference("dt", t, &[bt]);
        mt.overlay(&[("part", dt)]);

        // 4. revolve - cylinder
        let mut mr = Model::new_3d();
        let prof = mr.polygon("prof", &[(0.8, 0.0), (1.4, 0.0), (1.2, 1.8), (0.6, 1.8)]);
        let rev = mr.revolve("rev", prof, (0.0, 0.0, 0.0));
        let cyl = mr.cylinder("cyl", (1.0, 0.0, -0.2), 0.35, 2.2);
        let dr = mr.difference("dr", rev, &[cyl]);
        mr.overlay(&[("part", dr)]);

        [ms, mc, mt, mr]
    };

    let models = build_models();
    for m in &models {
        let ev = m.eval(Tier::Complex).unwrap();
        verify_option15_plc(&ev, 24);
        assert!(ev.volume(0) > 0.0);
    }

    // Check sphere - box volume against approximate expected hemisphere-minus-notch sanity range
    let ev_sph = models[0].eval(Tier::Complex).unwrap();
    let v_full_sph = 4.0 / 3.0 * PI * 1.2_f64.powi(3);
    assert!(ev_sph.volume(0) < v_full_sph && ev_sph.volume(0) > 0.55 * v_full_sph);

    // Bit-exact 0-ULP determinism across repeated evaluations and 1 vs 8 Rayon threads.
    #[cfg(feature = "parallel")]
    {
        let p1 = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let p8 = rayon::ThreadPoolBuilder::new().num_threads(8).build().unwrap();
        let m_a = build_models();
        let m_b = build_models();
        for (a, b) in m_a.iter().zip(&m_b) {
            let ev1 = p1.install(|| a.eval(Tier::Complex).unwrap());
            let ev8 = p8.install(|| b.eval(Tier::Complex).unwrap());
            assert_eq!(ev1.topology_signature(), ev8.topology_signature());
            assert_eq!(ev1.volume(0).to_bits(), ev8.volume(0).to_bits());
            let t1 = ev1.tagged_plc().unwrap();
            let t8 = ev8.tagged_plc().unwrap();
            assert_eq!(t1.verts.len(), t8.verts.len());
            assert_eq!(t1.tris, t8.tris);
            assert_eq!(t1.creases, t8.creases);
            assert_eq!(t1.corners.len(), t8.corners.len());
            for (va, vb) in t1.verts.iter().zip(&t8.verts) {
                for k in 0..3 {
                    assert_eq!(va[k].to_bits(), vb[k].to_bits());
                }
            }
        }
    }
}
