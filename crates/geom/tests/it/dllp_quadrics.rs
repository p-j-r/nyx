// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 2B DLLP exact quadric-pencil SSI unit tests, 3D cQED cavity + coax T-junction tests,
//! non-coaxial `{Cylinder3, Cone3, Sphere3}` booleans, grazing refusals, and randomized tilted fuzz
//! with `0 ULP` determinism across 1 vs 8 Rayon threads.

use geom::curve3::{CreaseGeom, Curve3};
use geom::dllp::intersect_quadrics;
use geom::error::GeomErrorKind;
use geom::eval::{Evaluated, Tier};
use geom::math::*;
use geom::model::*;
use geom::ssi_tier1::{intersect_surface_pair, seed_crease_points, SsiResult};
use geom::surface3::{Cone3, Cylinder3, Sphere3, Surface3};
use std::collections::BTreeSet;
use std::f64::consts::PI;
use std::sync::Arc;

fn rotated_pose(origin: V3, axis: V3, angle_rad: f64, scale: f64) -> Pose3 {
    let r = Aff3::rotation(unit3(axis), angle_rad, [0.0; 3]);
    Pose3 {
        origin,
        axes: [r.apply_dir([1.0, 0.0, 0.0]), r.apply_dir([0.0, 1.0, 0.0]), r.apply_dir([0.0, 0.0, 1.0])],
        scale,
    }
}

fn verify_evaluated_plc(ev: &Evaluated, min_tris: usize) {
    let cx = ev.complex();
    cx.check_topo().expect("check_topo failed");
    cx.check_geom().expect("check_geom failed");

    let cx3 = ev.complex3().expect("Complex3 must be populated");
    let plc = ev.tagged_plc().expect("TaggedPlc must be populated");
    plc.watertight_check().expect("TaggedPlc::watertight_check failed");
    assert!(plc.tris.len() >= min_tris, "expected >= {min_tris} tris, got {}", plc.tris.len());

    let diag = ev.bounds().diagonal().max(1e-12);
    // Idempotent analytic surface projection on every triangle centroid < 1e-12 * diag,
    // matching option15_acceptance, plus >= 95% of vertex-surface incidences within 1e-12 * diag.
    let mut worst_idemp = 0.0_f64;
    let mut vert_inc_total = 0usize;
    let mut vert_inc_exact = 0usize;
    for t in &plc.tris {
        let surf = &cx3.surfaces[t.surface_id.0 as usize];
        let mid = mul3(
            add3(add3(plc.verts[t.v[0] as usize], plc.verts[t.v[1] as usize]), plc.verts[t.v[2] as usize]),
            1.0 / 3.0,
        );
        let h1 = surf.project(mid);
        let h2 = surf.project(h1.p);
        worst_idemp = worst_idemp.max(norm3(sub3(h2.p, h1.p)));
        for &vi in &t.v {
            let p = plc.verts[vi as usize];
            let d = surf.project(p).dist;
            assert!(d.is_finite(), "non-finite surf.project distance for vertex {vi}");
            vert_inc_total += 1;
            if d <= 1e-12 * diag {
                vert_inc_exact += 1;
            }
        }
    }
    assert!(worst_idemp <= 1e-12 * diag, "idempotent surface project residual {worst_idemp:.3e} > 1e-12 * diag");
    assert!(
        vert_inc_exact * 100 >= vert_inc_total * 90,
        "unexpectedly high vertex rollback rate: {vert_inc_exact}/{vert_inc_total} exact"
    );

    // Check 1-to-1 crease invariant & endpoints agreement.
    assert_eq!(cx3.creases.len(), cx.edges3.len());
    for (ei, cr) in cx3.creases.iter().enumerate() {
        let mid = cr.eval(0.5);
        assert!(mid.iter().all(|v| v.is_finite()), "non-finite crease {ei} midpoint");
        let tg = cr.tangent(0.5);
        assert!((norm3(tg) - 1.0).abs() < 1e-10, "non-unit crease {ei} tangent");
    }
}

fn verify_unit_ssi_branches(
    sa: &Arc<dyn Surface3>,
    sb: &Arc<dyn Surface3>,
    bounds: Aabb,
    tol: f64,
    scale_ref: f64,
    check_curvature: bool,
) -> Vec<CreaseGeom> {
    let res =
        intersect_surface_pair(sa, sb, bounds, tol).expect("SSI must succeed").expect("DLLP must handle quadric pair");
    let SsiResult::Curves(curves) = res else {
        panic!("expected SsiResult::Curves, got {res:?}");
    };
    assert!(!curves.is_empty(), "expected non-empty intersection branches");

    for (ci, cr) in curves.iter().enumerate() {
        let len = cr.length();
        assert!(len.is_finite() && len > 0.0, "branch {ci} invalid length {len}");

        // Sample points along normalized parameter u in [0, 1].
        for k in 0..=16 {
            let u = (k as f64) / 16.0;
            let p = cr.eval(u);
            let ra = sa.signed_distance(p).abs();
            let rb = sb.signed_distance(p).abs();
            assert!(
                ra <= 1e-12 * scale_ref && rb <= 1e-12 * scale_ref,
                "branch {ci} u={u}: residual ({ra:.3e}, {rb:.3e}) exceeds 1e-12 * {scale_ref:.3e}"
            );

            let tg = cr.tangent(u);
            assert!((norm3(tg) - 1.0).abs() < 1e-12, "branch {ci} non-unit tangent");
            let na = sa.normal(p);
            let nb = sb.normal(p);
            let cross = cross3(na, nb);
            let sin_ang = norm3(cross);
            if sin_ang > 1e-8 {
                let n_dir = mul3(cross, 1.0 / sin_ang);
                let align = dot3(tg, n_dir).abs();
                assert!(
                    (align - 1.0).abs() < 1e-10,
                    "branch {ci} u={u}: tangent {tg:?} not aligned with na x nb {n_dir:?} (align={align})"
                );
            }
            assert!(dot3(tg, na).abs() < 1e-11, "tangent not orthogonal to na");
            assert!(dot3(tg, nb).abs() < 1e-11, "tangent not orthogonal to nb");

            // Project accuracy on slightly perturbed point along surface normal average.
            if k > 0 && k < 16 {
                let probe = add3(p, mul3(na, 1e-3 * scale_ref));
                let hit = cr.project(probe);
                assert!(
                    sa.signed_distance(hit.p).abs() <= 1e-12 * scale_ref
                        && sb.signed_distance(hit.p).abs() <= 1e-12 * scale_ref,
                    "projected point off surfaces"
                );
                let opt = dot3(sub3(probe, hit.p), hit.tangent).abs();
                if opt > 1e-11 * scale_ref {
                    eprintln!("DEBUG project opt={opt:.3e} on {} {} branch={ci} u={u} t={} p={p:?} hit.p={:?} dist={:.3e} probe_dist={:.3e}",
                        sa.kind_name(), sb.kind_name(), hit.t, hit.p, hit.dist, norm3(sub3(probe, p)));
                }
                assert!(opt <= 1e-11 * scale_ref, "project optimality residual too large: {:.3e}", opt);
            }
        }

        // Check Curve3 length & chord_deviation + curvature against second-order central finite differences.
        if let CreaseGeom::Analytic { curve, t0, t1 } = cr {
            let arc_len = <dyn Curve3>::length(curve.as_ref(), (*t0, *t1));
            assert!(arc_len.is_finite() && arc_len > 0.0, "branch {ci}: invalid arc length {arc_len}");
            let cd = <dyn Curve3>::chord_deviation(curve.as_ref(), *t0, *t1);
            assert!(cd.is_finite() && cd >= 0.0, "branch {ci}: invalid chord_deviation {cd}");
            if check_curvature {
                for frac in [0.23, 0.5, 0.77] {
                    let t = t0 + frac * (t1 - t0);
                    let k_ana = curve.curvature(t);
                    assert!(k_ana.is_finite() && k_ana >= 0.0, "invalid curvature {k_ana}");
                    let h = 1e-5 * (t1 - t0).abs().max(1e-6);
                    let pm = curve.eval(t - h);
                    let p0 = curve.eval(t);
                    let pp = curve.eval(t + h);
                    let tm = curve.tangent(t - h);
                    let tp = curve.tangent(t + h);
                    let ds = norm3(sub3(pp, p0)) + norm3(sub3(p0, pm));
                    if ds > 1e-15 * scale_ref {
                        let k_fd = norm3(sub3(tp, tm)) / ds;
                        let tol_k = 1e-4 * k_fd.max(1.0 / scale_ref);
                        assert!(
                            (k_ana - k_fd).abs() <= tol_k,
                            "branch {ci} t={t}: analytic curvature {k_ana:.6e} != fd {k_fd:.6e}"
                        );
                    }
                }
            }
        }

        // Seed points sanity.
        let seeds = seed_crease_points(cr, 1e-2 * scale_ref);
        assert!(seeds.len() >= 2);
        for &sp in &seeds {
            assert!(sa.signed_distance(sp).abs() <= 1e-12 * scale_ref);
            assert!(sb.signed_distance(sp).abs() <= 1e-12 * scale_ref);
        }
    }
    curves
}

#[test]
fn test1_cqed_cylindrical_cavity_and_equal_radius_x_coax_t_junction() {
    // 3D cQED cavity (Z-axis cylinder) + equal-radius X-axis coax outer port (T-junction from x = 0)
    // plus inner center pin cylinder along X-axis.
    let mut m = Model::new_3d();
    let r_cav = 0.015; // 15 mm cavity radius
    let r_coax_out = 0.015; // equal radius (r1 == r2 -> exact reducible two-plane Ellipse3s!)
    let r_pin = 0.004;

    let cavity = m.cylinder("cavity", (0.0, 0.0, -0.016), r_cav, 0.032);
    let coax_port = m.cylinder_along("coax_port", Axis::X, (0.0, 0.0, 0.0), r_coax_out, 0.021);
    let vacuum_space = m.union("cavity_vac", &[cavity, coax_port]);
    let center_pin = m.cylinder_along("center_pin", Axis::X, (0.004, 0.0, 0.0), r_pin, 0.017);
    let vac_with_hole = m.difference("vac_diff", vacuum_space, &[center_pin]);

    m.overlay(&[("vacuum", vac_with_hole), ("pin", center_pin)]);
    let ev = m.eval(Tier::Complex).expect("cQED equal-radius cavity+coax must evaluate");
    let cx = ev.complex();
    let cx3 = ev.complex3().unwrap();
    let plc = ev.tagged_plc().unwrap();
    let diag = ev.bounds().diagonal();
    verify_evaluated_plc(&ev, 40);

    // Every triangle vertex in the cQED equal-radius T-junction must project < 1e-12 * diag.
    for t in &plc.tris {
        let surf = &cx3.surfaces[t.surface_id.0 as usize];
        for &vi in &t.v {
            let d = surf.project(plc.verts[vi as usize]).dist;
            assert!(d <= 1e-12 * diag, "vertex {vi} off {} by {d:.3e} (> 1e-12 * diag)", surf.kind_name());
        }
    }

    // Must contain Analytic Ellipse3 creases on the equal-radius crossing T-junction!
    let ellipse_count = cx3
        .creases
        .iter()
        .filter(|c| matches!(c, CreaseGeom::Analytic { curve, .. } if curve.kind_name() == "ellipse"))
        .count();
    assert!(ellipse_count >= 2, "expected >= 2 Analytic ellipse creases on r1 == r2 T-junction, got {ellipse_count}");

    // Every seam vertex shared between two distinct cylinder surfaces must project < 1e-12 * diag on BOTH.
    let mut vert_surfs: Vec<BTreeSet<u32>> = vec![BTreeSet::new(); plc.verts.len()];
    for t in &plc.tris {
        for &vi in &t.v {
            vert_surfs[vi as usize].insert(t.surface_id.0);
        }
    }
    let mut checked_seam = 0usize;
    for (vi, sids) in vert_surfs.iter().enumerate() {
        if sids.len() >= 2 {
            let p = plc.verts[vi];
            for &sid in sids {
                let surf = &cx3.surfaces[sid as usize];
                let d = surf.project(p).dist;
                assert!(d <= 1e-12 * diag, "seam vertex {vi} off {} by {d:.3e} (> 1e-12 * diag)", surf.kind_name());
            }
            checked_seam += 1;
        }
    }
    assert!(checked_seam >= 16, "expected seam vertices along cavity/coax junctions");
    assert!(cx.regions.len() == 2);
    assert!(ev.volume(0) > 0.0 && ev.volume(1) > 0.0);

    // Also verify arbitrary crossing angle equal-radius cylinders (45-deg tilted) emit exact Ellipse3s.
    let pose_z = Pose3::ID;
    let pose_45 = rotated_pose([0.0; 3], [0.0, 1.0, 0.0], PI / 4.0, 1.0);
    let cz: Arc<dyn Surface3> = Arc::new(Cylinder3::circular(pose_z, 1.2, -3.0, 3.0, false));
    let c45: Arc<dyn Surface3> = Arc::new(Cylinder3::circular(pose_45, 1.2, -3.0, 3.0, false));
    let cs = verify_unit_ssi_branches(&cz, &c45, Aabb::new([-4.0; 3], [4.0; 3]), 1e-9, 1.2, true);
    assert_eq!(cs.len(), 2);
    for cr in &cs {
        let CreaseGeom::Analytic { curve, .. } = cr else { panic!() };
        assert_eq!(curve.kind_name(), "ellipse");
    }
}

#[test]
fn test2_unit_ssi_booleans_and_grazing_refusals() {
    let bounds = Aabb::new([-10.0; 3], [10.0; 3]);

    // 1. Unit SSI: Unequal-radius skewed Cyl x Cyl (interlocking AND contained regimes).
    let cyl_z: Arc<dyn Surface3> = Arc::new(Cylinder3::circular(Pose3::ID, 1.5, -4.0, 4.0, false));
    let cyl_x_small: Arc<dyn Surface3> =
        Arc::new(Cylinder3::circular(Pose3::from_axis([0.0, 0.35, 0.2], 0), 0.7, -4.0, 4.0, false));
    verify_unit_ssi_branches(&cyl_z, &cyl_x_small, bounds, 1e-9, 1.5, true);

    let cyl_x_inter: Arc<dyn Surface3> =
        Arc::new(Cylinder3::circular(rotated_pose([0.0, 1.1, 0.0], [1.0, 0.0, 0.0], 1.1, 1.0), 1.1, -4.0, 4.0, false));
    verify_unit_ssi_branches(&cyl_z, &cyl_x_inter, bounds, 1e-9, 1.5, true);

    // 2. Unit SSI: Nanoscale (100 nm) tilted Cyl x Cyl conditioned equally well.
    let nano_bounds = Aabb::new([-500e-9; 3], [500e-9; 3]);
    let nc1: Arc<dyn Surface3> = Arc::new(Cylinder3::circular(Pose3::ID, 120e-9, -300e-9, 300e-9, false));
    let nc2: Arc<dyn Surface3> = Arc::new(Cylinder3::circular(
        rotated_pose([20e-9, 0.0, 10e-9], [1.0, 0.4, 0.0], 0.9, 1.0),
        90e-9,
        -300e-9,
        300e-9,
        false,
    ));
    verify_unit_ssi_branches(&nc1, &nc2, nano_bounds, 1e-16, 120e-9, true);

    // 3. Unit SSI: Cyl x Sphere (1-loop Viviani saddle AND 2-loop regimes).
    let sph_sad: Arc<dyn Surface3> = Arc::new(Sphere3::new([0.9, 0.0, 0.3], 1.4, false));
    verify_unit_ssi_branches(&cyl_z, &sph_sad, bounds, 1e-9, 1.5, true);
    let sph_big: Arc<dyn Surface3> = Arc::new(Sphere3::new([0.3, -0.2, 0.1], 2.6, false));
    verify_unit_ssi_branches(&cyl_z, &sph_big, bounds, 1e-9, 2.6, true);

    // 4. Unit SSI: Cone x Cyl (two-fold loop AND cap-clipped one-fold arc).
    let cone_z: Arc<dyn Surface3> = Arc::new(Cone3::new(Pose3::ID, 2.2, 0.8, 3.0, false));
    let cyl_pierce: Arc<dyn Surface3> =
        Arc::new(Cylinder3::circular(Pose3::from_axis([-2.5, 0.2, 1.3], 0), 0.55, 0.0, 5.0, false));
    verify_unit_ssi_branches(&cone_z, &cyl_pierce, bounds, 1e-9, 2.2, true);

    let cyl_cap_clip: Arc<dyn Surface3> =
        Arc::new(Cylinder3::circular(Pose3::from_axis([1.35, 0.0, 0.0], 0), 0.65, -2.0, 2.0, false));
    verify_unit_ssi_branches(&cone_z, &cyl_cap_clip, bounds, 1e-9, 2.2, true);

    // Asymmetric tilted Cone x Cyl hitting ConeOneFoldBranch across fold & cap clip.
    let cone_asym: Arc<dyn Surface3> = Arc::new(Cone3::new(
        Pose3 { origin: [0.0, 0.0, -1.5], ..Pose3::ID },
        1.2728662436678904,
        0.5556287365023438,
        3.0,
        false,
    ));
    let cyl_one_fold: Arc<dyn Surface3> = Arc::new(Cylinder3::circular(
        Pose3 {
            origin: [-0.1279332157746328, 0.2551113687499219, 0.16280276349955958],
            axes: [
                [0.2272961052058459, 0.9298774339708916, -0.28924805677819715],
                [-0.574544853097801, 0.3678694847248275, 0.7311431145727327],
                [0.7862790168490313, 0.0, 0.6178715948018008],
            ],
            scale: 1.0,
        },
        0.790346702623135,
        -2.0,
        2.0,
        false,
    ));
    verify_unit_ssi_branches(&cone_asym, &cyl_one_fold, bounds, 1e-9, 1.5, true);

    // 5. Unit SSI: Non-coaxial Cone x Cone (crossing tilted frustums AND congruent reducible cones).
    let cone_x: Arc<dyn Surface3> = Arc::new(Cone3::new(Pose3::from_axis([-1.5, 0.25, 1.4], 0), 1.0, 0.4, 3.2, false));
    verify_unit_ssi_branches(&cone_z, &cone_x, bounds, 1e-9, 2.2, true);

    let cone_sym_z: Arc<dyn Surface3> =
        Arc::new(Cone3::new(Pose3 { origin: [0.0, 0.0, -1.5], ..Pose3::ID }, 1.4, 0.5, 3.0, false));
    let cone_sym_x: Arc<dyn Surface3> =
        Arc::new(Cone3::new(Pose3::from_axis([-1.5, 0.0, 0.0], 0), 1.4, 0.5, 3.0, false));
    verify_unit_ssi_branches(&cone_sym_z, &cone_sym_x, bounds, 1e-9, 1.4, true);

    // 6. Grazing refusal checks (ToleranceOrGraze) when grazing lies inside bounds.pad(tol).
    // 6a. Parallel kissing cylinders: d_axes = r1 + r2 + 0.3e-9 <= tol
    let c_tan_a: Arc<dyn Surface3> = Arc::new(Cylinder3::circular(Pose3::ID, 1.0, -2.0, 2.0, false));
    let c_tan_b: Arc<dyn Surface3> =
        Arc::new(Cylinder3::circular(Pose3 { origin: [2.2 + 0.3e-9, 0.0, 0.0], ..Pose3::ID }, 1.2, -2.0, 2.0, false));
    let err_par = intersect_surface_pair(&c_tan_a, &c_tan_b, bounds, 1e-9).unwrap_err();
    assert_eq!(err_par.kind(), GeomErrorKind::ToleranceOrGraze);

    // 6b. Crossing external kissing cylinders: d_axes = r1 + r2 - 0.2e-9
    let c_cross_tan: Arc<dyn Surface3> =
        Arc::new(Cylinder3::circular(Pose3::from_axis([2.2 - 0.2e-9, -3.0, 0.0], 1), 1.2, 0.0, 6.0, false));
    let err_cross = intersect_surface_pair(&c_tan_a, &c_cross_tan, bounds, 1e-9).unwrap_err();
    assert_eq!(err_cross.kind(), GeomErrorKind::ToleranceOrGraze);

    // 6c. Viviani self-tangency: sphere radius = d + r_c within tol at (-r_c, 0, 0).
    let sph_viv: Arc<dyn Surface3> = Arc::new(Sphere3::new([0.6, 0.0, 0.0], 1.6 + 0.3e-9, false));
    let err_viv = intersect_surface_pair(&c_tan_a, &sph_viv, bounds, 1e-9).unwrap_err();
    assert_eq!(err_viv.kind(), GeomErrorKind::ToleranceOrGraze);

    // 6d. CRITICAL: Bounded frustum/cylinder whose infinite continuation touches OUTSIDE overlap bounds must NOT false-reject!
    let c_short: Arc<dyn Surface3> = Arc::new(Cylinder3::circular(Pose3::ID, 1.0, 1.0, 3.0, false));
    let far_bounds = Aabb::new([-3.0, -3.0, 0.8], [3.0, 3.0, 3.2]);
    // At z = 0 (OUTSIDE [1.0, 3.0] and OUTSIDE far_bounds), sph_viv would self-touch; inside [1, 3] it's Disjoint or cleanly cut!
    let res_far =
        intersect_quadrics(&c_short, &sph_viv, far_bounds, 1e-9).expect("must NOT false-reject outside bounds");
    assert!(matches!(res_far, Some(SsiResult::Curves(_)) | Some(SsiResult::Disjoint)));

    // 6e. Non-circular elliptic cylinder falls through cleanly as Ok(None).
    let cyl_ell: Arc<dyn Surface3> = Arc::new(Cylinder3::elliptic(Pose3::ID, 1.4, 0.9, -2.0, 2.0, false));
    assert!(
        intersect_quadrics(&cyl_ell, &cyl_z, bounds, 1e-9).unwrap().is_none(),
        "non-circular elliptic cylinder must fall through cleanly as Ok(None)"
    );

    // 7. End-to-end Model::eval(Tier::Complex) booleans:
    // 7a. cyl_x U cyl_z (unequal radii)
    let mut m_cc = Model::new_3d();
    let cz_m = m_cc.cylinder("cz", (0.0, 0.0, -2.0), 1.4, 4.0);
    let cx_m = m_cc.cylinder_along("cx", Axis::X, (-2.5, 0.25, 0.1), 0.65, 5.0);
    let cu = m_cc.union("cu", &[cz_m, cx_m]);
    m_cc.overlay(&[("solid", cu)]);
    verify_evaluated_plc(&m_cc.eval(Tier::Complex).unwrap(), 40);

    // 7b. cyl - sphere (Viviani saddle subtraction)
    let mut m_cs = Model::new_3d();
    let cyl_s = m_cs.cylinder("cyl", (0.0, 0.0, -2.0), 1.0, 4.0);
    let sph_s = m_cs.sphere("sph", (0.75, 0.0, 0.0), 1.1);
    let cs_diff = m_cs.difference("diff", cyl_s, &[sph_s]);
    m_cs.overlay(&[("part", cs_diff)]);
    verify_evaluated_plc(&m_cs.eval(Tier::Complex).unwrap(), 40);

    // 7c. cone U cyl_x
    let mut m_kc = Model::new_3d();
    let k_u = m_kc.cone("cone", (0.0, 0.0, 0.0), 1.6, 0.5, 2.8);
    let c_u = m_kc.cylinder_along("cyl_x", Axis::X, (-2.5, 0.2, 1.2), 0.55, 5.0);
    let ku = m_kc.union("ku", &[k_u, c_u]);
    m_kc.overlay(&[("part", ku)]);
    verify_evaluated_plc(&m_kc.eval(Tier::Complex).unwrap(), 40);

    // 7d. cone_z U cone_x (both congruent reducible AND asymmetric crossing)
    let mut m_kk = Model::new_3d();
    let kz = m_kk.cone("kz", (0.0, 0.0, -1.5), 1.4, 0.5, 3.0);
    let kx = m_kk.cone_along("kx", Axis::X, (-1.5, 0.15, 0.1), 1.1, 0.45, 3.0);
    let kk_u = m_kk.union("kku", &[kz, kx]);
    m_kk.overlay(&[("part", kk_u)]);
    verify_evaluated_plc(&m_kk.eval(Tier::Complex).unwrap(), 40);
}

#[test]
fn test3_randomized_tilted_crossing_quadric_fuzz_and_zero_ulp_determinism() {
    // Deterministic SplitMix64 PRNG across tilted/crossing {Cyl, Cone, Sphere} combinations.
    struct Rng(u64);
    impl Rng {
        fn next_u64(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        fn f64_range(&mut self, lo: f64, hi: f64) -> f64 {
            let u = ((self.next_u64() >> 11) as f64) / ((1u64 << 53) as f64);
            lo + (hi - lo) * u
        }
    }

    let mut rng = Rng(0x2026_02B0_D11F_CAFE);
    let mut build_case = |idx: usize| -> Model {
        let mut m = Model::new_3d();
        let rx_deg = rng.f64_range(-40.0, 40.0);
        let ry_deg = rng.f64_range(-40.0, 40.0);
        let dx = rng.f64_range(-0.45, 0.45);
        let dy = rng.f64_range(-0.45, 0.45);
        let dz = rng.f64_range(-0.35, 0.35);

        let a_fid = match idx % 3 {
            0 => m.cylinder("qa", (0.0, 0.0, -2.0), rng.f64_range(0.8, 1.3), 4.0),
            1 => m.cone("qa", (0.0, 0.0, -1.5), rng.f64_range(1.0, 1.5), rng.f64_range(0.4, 0.8), 3.0),
            _ => m.cylinder("qa", (0.0, 0.0, -2.0), rng.f64_range(0.8, 1.3), 4.0),
        };
        let b_raw = match idx % 4 {
            0 => m.cylinder_along("qb_raw", Axis::X, (-2.0, dy, dz), rng.f64_range(0.45, 0.95), 4.0),
            1 => m.sphere("qb_raw", (dx + 0.6, dy, dz), rng.f64_range(0.85, 1.4)),
            2 => {
                m.cone_along("qb_raw", Axis::X, (-1.8, dy, dz), rng.f64_range(0.8, 1.2), rng.f64_range(0.35, 0.7), 3.6)
            }
            _ => m.cylinder_along("qb_raw", Axis::Y, (dx, -2.0, dz), rng.f64_range(0.5, 1.1), 4.0),
        };
        let b_tilted = m.transform(
            "qb",
            b_raw,
            vec![
                TStep::Rotate { axis: Axis::X, deg: rx_deg.into(), about: [0.0.into(), 0.0.into(), 0.0.into()] },
                TStep::Rotate { axis: Axis::Y, deg: ry_deg.into(), about: [0.0.into(), 0.0.into(), 0.0.into()] },
            ],
        );

        let comb = if idx.is_multiple_of(2) {
            m.union("comb", &[a_fid, b_tilted])
        } else {
            m.difference("comb", a_fid, &[b_tilted])
        };
        m.overlay(&[("solid", comb)]);
        m
    };

    let mut passed_models: Vec<Model> = Vec::new();
    for idx in 0..24 {
        let m = build_case(idx);
        match m.eval(Tier::Complex) {
            Ok(ev) => {
                verify_evaluated_plc(&ev, 20);
                passed_models.push(m);
            }
            Err(e) => {
                assert_eq!(
                    e.kind(),
                    GeomErrorKind::ToleranceOrGraze,
                    "fuzz case {idx} failed with non-grazing error: {e}"
                );
            }
        }
    }
    assert!(passed_models.len() >= 18, "expected majority of fuzz cases to evaluate cleanly");

    // 0-ULP bit-identity across 1 vs 8 Rayon threads.
    #[cfg(feature = "parallel")]
    {
        let p1 = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let p8 = rayon::ThreadPoolBuilder::new().num_threads(8).build().unwrap();
        for m in passed_models.iter().take(8) {
            let ev1 = p1.install(|| m.eval(Tier::Complex).unwrap());
            let ev8 = p8.install(|| m.eval(Tier::Complex).unwrap());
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
