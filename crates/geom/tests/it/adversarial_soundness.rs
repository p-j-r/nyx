// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Adversarial robustness, scale-invariance, and 3D soundness regression suite for `geom`:
//! 1. Pinch contacts (point-contact & edge-contact solids inside a host domain)
//! 2. `2^k`-skewed BVH centroids (tiny dense cluster vs distant large feature)
//! 3. Balanced `±45°` thin crossed fins across a multi-domain substrate/air interface
//! 4. 6-decade uniform scale invariance matrix (`1e-9 m` .. `1e-1 m`)
//! 5. Mixed-scale `100 nm` features embedded inside a `10 mm` die (`1e5` dynamic range)

use geom::complex::Complex;
use geom::eval::{Evaluated, Evaluator, Tier};
use geom::model::{Axis, Model, TStep};
use geom::plc3::build_prims3;
use geom::scene::{build_plc3_scene, Cache};
use std::f64::consts::PI;

fn rot(axis: Axis, deg: f64, about: [f64; 3]) -> TStep {
    TStep::Rotate { axis, deg: deg.into(), about: [about[0].into(), about[1].into(), about[2].into()] }
}

fn tri_area(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let cx = u[1] * v[2] - u[2] * v[1];
    let cy = u[2] * v[0] - u[0] * v[2];
    let cz = u[0] * v[1] - u[1] * v[0];
    0.5 * (cx * cx + cy * cy + cz * cz).sqrt()
}

fn build_direct_plc3(tag: &str, m: &Model) -> Complex {
    let mut cache = Cache::default();
    let ps = build_plc3_scene(&m.list, &mut cache).unwrap_or_else(|e| panic!("{tag}: build_plc3_scene failed: {e}"));
    build_prims3(
        &ps.prims3,
        &ps.regions,
        &ps.sheets,
        &[],
        &ps.outward_pmls,
        ps.naming,
        ps.bounds,
        ps.axis,
        &ps.env,
        None,
        &mut cache,
    )
    .unwrap_or_else(|e| panic!("{tag}: build_prims3 failed: {e}"))
}

fn verify_complex_plc3(tag: &str, cx: &Complex, diag: f64) {
    cx.check_topo().unwrap_or_else(|e| panic!("{tag}: check_topo failed: {e}"));
    cx.check_geom().unwrap_or_else(|e| panic!("{tag}: check_geom failed: {e}"));
    let cx3 = cx.complex3().unwrap_or_else(|| panic!("{tag}: expected Complex3"));
    let plc = cx3.tagged_plc.as_ref().unwrap_or_else(|| panic!("{tag}: expected TaggedPlc"));
    plc.watertight_check().unwrap_or_else(|e| panic!("{tag}: watertight_check failed: {e}"));

    let mut worst_proj = 0.0_f64;
    for t in &plc.tris {
        let surf = cx3.surfaces.get(t.surface_id.0 as usize).expect("valid SurfaceId");
        let mid = [
            (plc.verts[t.v[0] as usize][0] + plc.verts[t.v[1] as usize][0] + plc.verts[t.v[2] as usize][0]) / 3.0,
            (plc.verts[t.v[0] as usize][1] + plc.verts[t.v[1] as usize][1] + plc.verts[t.v[2] as usize][1]) / 3.0,
            (plc.verts[t.v[0] as usize][2] + plc.verts[t.v[1] as usize][2] + plc.verts[t.v[2] as usize][2]) / 3.0,
        ];
        let hit1 = surf.project(mid);
        let hit2 = surf.project(hit1.p);
        let resid =
            ((hit2.p[0] - hit1.p[0]).powi(2) + (hit2.p[1] - hit1.p[1]).powi(2) + (hit2.p[2] - hit1.p[2]).powi(2))
                .sqrt();
        worst_proj = worst_proj.max(resid);
    }
    assert!(
        worst_proj <= 1e-12 * diag,
        "{tag}: Surface3::project residual {worst_proj:.3e} > 1e-12 * diag ({diag:.3e})"
    );
}

fn verify_sound_plc(tag: &str, m: &Model, ev: &Evaluated, require_native_plc3: bool) {
    let diag = ev.bounds().diagonal().max(f64::MIN_POSITIVE);
    if ev.tagged_plc().is_some() {
        verify_complex_plc3(tag, ev.complex(), diag);
    } else {
        assert!(!require_native_plc3, "{tag}: expected native eval TaggedPlc");
        ev.complex().check_topo().unwrap_or_else(|e| panic!("{tag}: eval check_topo failed: {e}"));
        ev.complex().check_geom().unwrap_or_else(|e| panic!("{tag}: eval check_geom failed: {e}"));
        let plc_cx = build_direct_plc3(tag, m);
        verify_complex_plc3(&format!("{tag}::plc3"), &plc_cx, diag);
        assert_eq!(plc_cx.regions.len(), ev.regions().len(), "{tag}: plc3 vs eval region count mismatch");
        for (i, (rp, re)) in plc_cx.regions.iter().zip(ev.regions()).enumerate() {
            let rel = (rp.measure - re.measure).abs() / re.measure.max(f64::MIN_POSITIVE);
            assert!(rel < 1e-12, "{tag}: region {i} plc3 vs eval measure drift {rel:.3e}");
        }
    }

    let dm = ev.tessellate((1e-3 * diag).max(f64::MIN_POSITIVE));
    assert!(!dm.tris.is_empty());
    assert!(dm.points.iter().all(|p| p.iter().all(|v| v.is_finite())));
}

#[test]
fn pinch_vertex_and_edge_contacts_stay_watertight() {
    // 1. Point-contact pinch at (0, 0, 0) between two octant cubes inside host enclosure
    let s = 1e-4;
    let mut m_pt = Model::new_3d();
    let host = m_pt.box_("host", (-2.0 * s, -2.0 * s, -2.0 * s), (2.0 * s, 2.0 * s, 2.0 * s));
    let q_neg = m_pt.box_("q_neg", (-s, -s, -s), (0.0, 0.0, 0.0));
    let q_pos = m_pt.box_("q_pos", (0.0, 0.0, 0.0), (s, s, s));
    m_pt.overlay(&[("host", host), ("q_neg", q_neg), ("q_pos", q_pos)]);
    let ev_pt = m_pt.eval(Tier::Complex).unwrap();
    verify_sound_plc("pinch_point", &m_pt, &ev_pt, false);

    let v_cube = s * s * s;
    let v_host_exact = (4.0 * s).powi(3) - 2.0 * v_cube;
    assert!((ev_pt.volume(0) - v_host_exact).abs() / v_host_exact < 1e-12);
    assert!((ev_pt.volume(1) - v_cube).abs() / v_cube < 1e-12);
    assert!((ev_pt.volume(2) - v_cube).abs() / v_cube < 1e-12);

    // 2. 4-way edge-contact pinch along segment (0, 0, -s..s) between diagonally opposite quadrants
    let mut m_edge = Model::new_3d();
    let hl = m_edge.box_("host_l", (-2.0 * s, -2.0 * s, -s), (0.0, 2.0 * s, s));
    let hr = m_edge.box_("host_r", (0.0, -2.0 * s, -s), (2.0 * s, 2.0 * s, s));
    let e_a = m_edge.box_("e_a", (-s, -s, -s), (0.0, 0.0, s));
    let e_b = m_edge.box_("e_b", (0.0, 0.0, -s), (s, s, s));
    m_edge.overlay(&[("host_l", hl), ("host_r", hr), ("e_a", e_a), ("e_b", e_b)]);
    let ev_edge = m_edge.eval(Tier::Complex).unwrap();
    verify_sound_plc("pinch_edge", &m_edge, &ev_edge, false);
    let v_col = 2.0 * s * s * s;
    let v_half_exact = (2.0 * s) * (4.0 * s) * (2.0 * s) - v_col;
    assert!((ev_edge.volume(0) - v_half_exact).abs() / v_half_exact < 1e-12);
    assert!((ev_edge.volume(1) - v_half_exact).abs() / v_half_exact < 1e-12);
    assert!((ev_edge.volume(2) - v_col).abs() / v_col < 1e-12);
    assert!((ev_edge.volume(3) - v_col).abs() / v_col < 1e-12);

    // 3. Native plc3 non-stack point-contact pinch between a slanted fin corner and a sphere/box corner at (0,0,0)
    let mut m_nat = Model::new_3d();
    let host_n = m_nat.box_("host", (-3.0 * s, -3.0 * s, -3.0 * s), (3.0 * s, 3.0 * s, 3.0 * s));
    let tip_a = m_nat.box_("tip_a", (-s, -s, -s), (0.0, 0.0, 0.0));
    let tip_b_raw = m_nat.box_("tip_b_raw", (0.0, 0.0, 0.0), (s, s, s));
    let tip_b = m_nat.transform("tip_b", tip_b_raw, vec![rot(Axis::Y, 15.0, [0.0, 0.0, 0.0])]);
    m_nat.overlay(&[("host", host_n), ("tip_a", tip_a), ("tip_b", tip_b)]);
    let ev_nat = m_nat.eval(Tier::Complex).unwrap();
    verify_sound_plc("pinch_point_tilted", &m_nat, &ev_nat, false);
    assert!((ev_nat.volume(1) - v_cube).abs() / v_cube < 1e-12);
    assert!((ev_nat.volume(2) - v_cube).abs() / v_cube < 1e-12);
}

#[test]
fn skewed_2k_bvh_centroids_classify_and_conserve_volume() {
    let big = 1.0_f64;
    let mut m = Model::new_3d();
    let host = m.box_("host", (-big, -big, -big), (big, big, big));

    let mut tiny_ids = Vec::new();
    let mut tiny_vol_sum = 0.0_f64;
    for k in 0..12u32 {
        let w = 0.5_f64.powi(k as i32 + 4);
        let x0 = -0.92 + (k as f64) * 0.015;
        let dx = w.min(0.01);
        let b = m.box_(&format!("c_{k}"), (x0, -0.92, -0.92), (x0 + dx, -0.92 + w, -0.92 + w));
        tiny_vol_sum += dx * w * w;
        tiny_ids.push(b);
    }
    let far = m.box_("far", (0.55, 0.55, 0.55), (0.85, 0.85, 0.85));
    let far_vol = 0.3_f64.powi(3);
    let cluster = m.union("cluster", &tiny_ids);
    m.overlay(&[("host", host), ("cluster", cluster), ("far", far)]);

    let ev = m.eval(Tier::Complex).unwrap();
    verify_sound_plc("skewed_bvh", &m, &ev, false);

    let host_vol_exact = 8.0 - tiny_vol_sum - far_vol;
    assert!((ev.volume(0) - host_vol_exact).abs() / host_vol_exact < 1e-12);
    assert!((ev.volume(1) - tiny_vol_sum).abs() / tiny_vol_sum < 1e-12);
    assert!((ev.volume(2) - far_vol).abs() / far_vol < 1e-12);
}

#[test]
fn balanced_pm45_thin_fins_and_multidomain_interfaces_are_sound() {
    let mut m = Model::new_3d();
    let sub = m.box_("sub", (-2e-3, -2e-3, -1e-3), (2e-3, 2e-3, 0.0));
    let air = m.box_("air", (-2e-3, -2e-3, 0.0), (2e-3, 2e-3, 1e-3));

    // Thin +/-45 degree crossed fins tilted in 3D (one around Y, one around X so no single stack axis exists!)
    let len = 1.6e-3;
    let thk = 80e-6;
    let w = 0.8e-3;
    let fin_a_raw = m.box_("fin_a_raw", (-0.5 * len, -0.5 * w, -0.5 * thk), (0.5 * len, 0.5 * w, 0.5 * thk));
    let fin_b_raw = m.box_("fin_b_raw", (-0.5 * w, -0.5 * len, -0.5 * thk), (0.5 * w, 0.5 * len, 0.5 * thk));
    let fin_p45 = m.transform("fin_p45", fin_a_raw, vec![rot(Axis::Y, 45.0, [0.0, 0.0, 0.0])]);
    let fin_m45 = m.transform("fin_m45", fin_b_raw, vec![rot(Axis::X, -45.0, [0.0, 0.0, 0.0])]);

    m.overlay(&[("sub", sub), ("air", air), ("fin_p45", fin_p45), ("fin_m45", fin_m45)]);

    let ev = m.eval(Tier::Complex).unwrap();
    verify_sound_plc("pm45_thin_fins", &m, &ev, false);

    assert_eq!(ev.regions().len(), 4);
    for r in 0..4u32 {
        assert!(ev.volume(r) > 0.0 && ev.volume(r).is_finite());
    }
    let tot_vol: f64 = (0..ev.regions().len()).map(|i| ev.volume(i as u32)).sum();
    let box_vol = 4e-3 * 4e-3 * 2e-3;
    assert!((tot_vol - box_vol).abs() / box_vol < 1e-12);
}

#[test]
fn six_decade_uniform_scale_invariance_1e_9_to_1e_1() {
    let scales = [1e-9_f64, 1e-7, 1e-5, 1e-3, 1e-1];
    let mut ref_topo: Option<(usize, usize, usize, usize, f64)> = None;

    for &s in &scales {
        let mut m = Model::new_3d();
        let host = m.box_("host", (-2.0 * s, -2.0 * s, -s), (2.0 * s, 2.0 * s, s));
        let fin_raw = m.box_("fin_raw", (-0.7 * s, -0.25 * s, -0.15 * s), (0.7 * s, 0.25 * s, 0.15 * s));
        let fin = m.transform("fin", fin_raw, vec![rot(Axis::Y, 45.0, [0.0, 0.0, 0.0])]);
        let cyl = m.cylinder("cyl", (1.05 * s, 0.0, -0.6 * s), 0.35 * s, 1.2 * s);
        m.overlay(&[("host", host), ("fin", fin), ("cyl", cyl)]);

        let ev =
            Evaluator::new().eval(&m.list, Tier::Complex).unwrap_or_else(|e| panic!("scale {s:.0e} eval failed: {e}"));
        let tag = format!("scale_{s:.0e}");
        verify_sound_plc(&tag, &m, &ev, true);

        let plc = ev.tagged_plc().unwrap();
        let norm_vols: Vec<f64> = (0..ev.regions().len()).map(|i| ev.volume(i as u32) / s.powi(3)).collect();
        let v_fin_exact = 1.4 * 0.5 * 0.3;
        let v_cyl_exact = PI * 0.35_f64.powi(2) * 1.2;
        let v_host_exact = 4.0 * 4.0 * 2.0 - v_fin_exact - norm_vols[2];

        assert!(
            (norm_vols[0] - v_host_exact).abs() / v_host_exact < 1e-12,
            "{tag}: host normalized vol {} vs {v_host_exact}",
            norm_vols[0]
        );
        assert!(
            (norm_vols[1] - v_fin_exact).abs() / v_fin_exact < 1e-12,
            "{tag}: fin normalized vol {} vs {v_fin_exact}",
            norm_vols[1]
        );
        assert!(
            (norm_vols[2] - v_cyl_exact).abs() / v_cyl_exact < 5e-3,
            "{tag}: cyl normalized vol {} vs {v_cyl_exact}",
            norm_vols[2]
        );

        let norm_area: f64 = plc
            .tris
            .iter()
            .map(|t| tri_area(plc.verts[t.v[0] as usize], plc.verts[t.v[1] as usize], plc.verts[t.v[2] as usize]))
            .sum::<f64>()
            / (s * s);

        let cx = ev.complex();
        let sig = (ev.regions().len(), cx.faces.len(), cx.edges.len(), plc.tris.len(), norm_vols[2]);
        if let Some(r0) = ref_topo {
            assert_eq!(sig.0, r0.0, "{tag}: region count drifted");
            assert_eq!(sig.1, r0.1, "{tag}: face count drifted");
            assert_eq!(sig.2, r0.2, "{tag}: edge count drifted");
            assert_eq!(sig.3, r0.3, "{tag}: PLC tri count drifted across scales");
            assert!(
                (sig.4 - r0.4).abs() / r0.4 < 1e-12,
                "{tag}: curved cylinder normalized volume drifted across scales ({} vs {})",
                sig.4,
                r0.4
            );
        } else {
            ref_topo = Some(sig);
        }
        assert!(norm_area > 0.0 && norm_area.is_finite());
    }
}

#[test]
fn mixed_scale_100nm_features_inside_10mm_die() {
    let mut m = Model::new_3d();
    // 10 mm die with 100 nm feature gaps (1e5 ratio)
    let die = m.box_("die", (-5e-3, -5e-3, -2e-3), (5e-3, 5e-3, 2e-3));
    let pad_a = m.box_("pad_a", (-200e-9, -100e-9, 0.0), (-50e-9, 100e-9, 100e-9));
    let pad_b = m.box_("pad_b", (50e-9, -100e-9, 0.0), (200e-9, 100e-9, 100e-9));
    let bridge = m.box_("bridge", (-120e-9, -50e-9, 100e-9), (120e-9, 50e-9, 180e-9));
    let pads = m.union("pads", &[pad_a, pad_b]);
    m.overlay(&[("die", die), ("pads", pads), ("bridge", bridge)]);

    let ev = m.eval(Tier::Complex).unwrap();
    verify_sound_plc("mixed_100nm_in_10mm", &m, &ev, false);

    let v_pads_exact = 2.0 * (150e-9 * 200e-9 * 100e-9);
    let v_bridge_exact = 240e-9 * 100e-9 * 80e-9;
    let v_die_exact = 10e-3 * 10e-3 * 4e-3 - v_pads_exact - v_bridge_exact;

    assert!(
        (ev.volume(1) - v_pads_exact).abs() / v_pads_exact < 1e-12,
        "100nm pads collapsed/corrupted: got {}, exact {v_pads_exact}",
        ev.volume(1)
    );
    assert!(
        (ev.volume(2) - v_bridge_exact).abs() / v_bridge_exact < 1e-12,
        "100nm bridge collapsed/corrupted: got {}, exact {v_bridge_exact}",
        ev.volume(2)
    );
    assert!((ev.volume(0) - v_die_exact).abs() / v_die_exact < 1e-12);
}
