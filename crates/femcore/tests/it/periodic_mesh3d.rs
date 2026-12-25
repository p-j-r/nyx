// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Periodic parent->child 3D lattice and Rivara refinement conformance tests (FR-2):
//! verifies vertex-for-vertex (< 1e-13 * extent), edge-for-edge, and triangle-for-triangle
//! congruence on 3D corrugated waveguide gratings with local region sizing across 20 pitches
//! and thread-count determinism (`NYX_THREADS=1` vs `4`).

use femcore::mesh::SimplexMesh;
use femcore::meshing::geomdrive::{evaluate, GeomMeshOpts, MeshedGeom};
use femcore::meshing::geomdrive3::mesh_geom_3d;
use femcore::meshing::{mesh_model, MeshPlan};
use femcore::periodic::match_vertices;
use femcore::props::Periodic;
use geom::model::Model;
use geom::select::Selector;
use std::collections::BTreeSet;

fn pt(m: &SimplexMesh, v: u32) -> [f64; 3] {
    [
        m.points[3 * v as usize],
        m.points[3 * v as usize + 1],
        m.points[3 * v as usize + 2],
    ]
}

fn sorted3(mut t: [u32; 3]) -> [u32; 3] {
    t.sort_unstable();
    t
}

/// Builds a 3D corrugated strip/rib grating unit cell of pitch `lambda`:
/// - `SiO2` cladding box over `[-1.0 um, 1.0 um] x [0, lambda] x [-0.8 um, 0.8 um]`
/// - Continuous `Si_Core` over `[-0.225 um, 0.225 um] x [0, lambda] x [-0.11 um, 0.11 um]`
/// - Asymmetric grating tooth `Si_Teeth` over `[0.225 um, 0.325 um] x [0.18 * lambda, 0.68 * lambda] x [-0.11 um, 0.11 um]`
/// - Local `Size` rule `h_si` on `region(Si_Core) | region(Si_Teeth)` (`Si*`)
/// - Periodic pair on `plane(y = 0)` -> `plane(y = lambda)` with translation `[0, lambda, 0]`.
fn corrugated_grating(lambda: f64, h_si: f64) -> geom::model::FeatureList {
    let mut m = Model::new_3d();
    let clad = m.box_("clad", (-1.0e-6, 0.0, -0.8e-6), (1.0e-6, lambda, 0.8e-6));
    let core = m.box_(
        "core",
        (-0.225e-6, 0.0, -0.11e-6),
        (0.225e-6, lambda, 0.11e-6),
    );
    let teeth = m.box_(
        "teeth",
        (0.225e-6, 0.18 * lambda, -0.11e-6),
        (0.325e-6, 0.68 * lambda, 0.11e-6),
    );
    m.overlay(&[("SiO2", clad), ("Si_Core", core), ("Si_Teeth", teeth)]);
    m.size(
        "si_size",
        Selector::parse("region(Si_Core) | region(Si_Teeth)").unwrap(),
        Some(h_si.into()),
        None,
        None,
    );
    let src = Selector::parse("outer & plane(y = 0)").unwrap();
    let dst = Selector::parse(&format!("outer & plane(y = {lambda:e})")).unwrap();
    m.periodic("py", src, dst, (0.0, lambda, 0.0));
    m.list
}

/// Verifies vertex-for-vertex (< 1e-13 * extent), edge-for-edge, and triangle-for-triangle congruence
/// between the `source` and `dest` boundaries of a periodic pair, including the exact `face_id[&sorted3(vt)]`
/// lookup required by `nyx-ems::cavity::ned_relations` (order 2).
fn assert_periodic_congruence(
    g: &MeshedGeom,
    src_sel: &str,
    dst_sel: &str,
    expected_shift: [f64; 3],
) {
    let m = &g.mesh;
    let source = g.select(src_sel).unwrap();
    let dest = g.select(dst_sel).unwrap();
    assert!(!source.is_empty() && !dest.is_empty());

    let (lo, hi) = m.bbox();
    let extent = (0..3)
        .map(|k| hi[k] - lo[k])
        .fold(0.0f64, f64::max)
        .max(1e-300);

    let per = Periodic {
        source: source.clone(),
        dest: dest.clone(),
        phase: 0.0,
    };
    let matched = match_vertices(m, &per).expect("match_vertices must succeed on periodic 3D mesh");

    for k in 0..3 {
        assert!(
            (matched.shift[k] - expected_shift[k]).abs() <= 1e-13 * extent,
            "shift mismatch on axis {k}: got {:?}, expected {:?}",
            matched.shift,
            expected_shift
        );
    }

    // 1. Vertex-for-vertex drift < 1e-13 * extent
    let mut max_drift = 0.0f64;
    for (&sv, &dv) in &matched.map {
        let ps = pt(m, sv);
        let pd = pt(m, dv);
        let drift = ((pd[0] - (ps[0] + expected_shift[0])).powi(2)
            + (pd[1] - (ps[1] + expected_shift[1])).powi(2)
            + (pd[2] - (ps[2] + expected_shift[2])).powi(2))
        .sqrt();
        max_drift = max_drift.max(drift);
    }
    assert!(
        max_drift < 1e-13 * extent,
        "periodic vertex drift {max_drift:.3e} exceeds 1e-13 * extent ({:.3e})",
        1e-13 * extent
    );

    // 2. Collect all cell faces (as `Ned3::new` does in `nyx-ems::cavity`) and destination boundary facets
    let mut all_cell_faces: BTreeSet<[u32; 3]> = BTreeSet::new();
    for ci in 0..m.n_cells() {
        let v = m.cell(ci);
        for f in [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]] {
            all_cell_faces.insert(sorted3([v[f[0]], v[f[1]], v[f[2]]]));
        }
    }
    let dst_facets: BTreeSet<[u32; 3]> = (0..m.n_facets())
        .filter(|&f| dest.contains(&m.facet_labels[f]))
        .map(|f| {
            let v = m.facet(f);
            sorted3([v[0], v[1], v[2]])
        })
        .collect();
    assert_eq!(
        matched.src_facets.len(),
        dst_facets.len(),
        "source and destination periodic boundaries must have the same number of triangle facets"
    );

    // 3. Edge-for-edge and triangle-for-triangle congruence
    for &fc in &matched.src_facets {
        let v = m.facet(fc);
        let vs = [v[0], v[1], v[2]];
        let vt = [
            matched.map[&vs[0]],
            matched.map[&vs[1]],
            matched.map[&vs[2]],
        ];
        for (i, j) in [(0, 1), (1, 2), (0, 2)] {
            let edge_key = (vt[i].min(vt[j]), vt[i].max(vt[j]));
            assert!(
                m.edges().binary_search(&edge_key).is_ok(),
                "source edge ({}, {}) mapped to ({}, {}) is missing on destination boundary (diagonal mismatch)",
                vs[i],
                vs[j],
                vt[i],
                vt[j]
            );
        }
        let tri_key = sorted3(vt);
        assert!(
            dst_facets.contains(&tri_key),
            "source facet {vs:?} mapped to {vt:?} is missing from destination facets"
        );
        assert!(
            all_cell_faces.contains(&tri_key),
            "source facet {vs:?} mapped to {vt:?} is missing from cell face table (Ned3::face_dofs would panic)"
        );
    }
}

#[test]
fn corrugated_grating_periodic_faces_match_across_20_pitches() {
    let h_glob = 0.30e-6;
    let h_si = 0.09e-6;
    for idx in 0..20 {
        let lambda = 200e-9 + (idx as f64) * (750e-9 / 19.0);
        let list = corrugated_grating(lambda, h_si);
        let g = mesh_model(&list, &MeshPlan::simple(h_glob)).unwrap();
        assert_periodic_congruence(
            &g,
            "outer & plane(y = 0)",
            &format!("outer & plane(y = {lambda:e})"),
            [0.0, lambda, 0.0],
        );
    }
}

#[test]
fn periodic_boundary_rivara_bisection_and_adaptive_3d_keep_congruence() {
    // 1. Fine local sizing (h_si = 45 nm < lattice h_axis = 75 nm) forces Rivara bisections directly on the periodic faces
    let lambda = 370e-9;
    let coarse = mesh_model(
        &corrugated_grating(lambda, 0.25e-6),
        &MeshPlan::simple(0.30e-6),
    )
    .unwrap();
    let fine = mesh_model(
        &corrugated_grating(lambda, 0.045e-6),
        &MeshPlan::simple(0.30e-6),
    )
    .unwrap();
    let si_core = fine.domain("Si_Core").unwrap();
    let count_core = |g: &MeshedGeom| g.mesh.cell_labels.iter().filter(|&&l| l == si_core).count();
    assert!(
        count_core(&fine) > 4 * count_core(&coarse) && fine.mesh.n_cells() > coarse.mesh.n_cells(),
        "core cells {} -> {}, total cells {} -> {}",
        count_core(&coarse),
        count_core(&fine),
        coarse.mesh.n_cells(),
        fine.mesh.n_cells()
    );
    assert_periodic_congruence(
        &fine,
        "outer & plane(y = 0)",
        &format!("outer & plane(y = {lambda:e})"),
        [0.0, lambda, 0.0],
    );

    // 2. Adaptive 3D meshing freezes periodic boundary faces (`periodic_labels` includes `EntityKind::Faces`)
    let adapted = mesh_model(
        &corrugated_grating(lambda, 0.12e-6),
        &MeshPlan::adaptive(0.35e-6, 0.7),
    )
    .unwrap();
    assert_periodic_congruence(
        &adapted,
        "outer & plane(y = 0)",
        &format!("outer & plane(y = {lambda:e})"),
        [0.0, lambda, 0.0],
    );
}

fn push_mesh_bits(buf: &mut Vec<u8>, m: &SimplexMesh) {
    let push_usize = |b: &mut Vec<u8>, v: usize| b.extend_from_slice(&(v as u64).to_le_bytes());
    push_usize(buf, m.points.len());
    for &p in &m.points {
        buf.extend_from_slice(&p.to_bits().to_le_bytes());
    }
    push_usize(buf, m.cells.len());
    for &c in &m.cells {
        buf.extend_from_slice(&c.to_le_bytes());
    }
    push_usize(buf, m.cell_labels.len());
    for &l in &m.cell_labels {
        buf.extend_from_slice(&l.to_le_bytes());
    }
    push_usize(buf, m.facets.len());
    for &f in &m.facets {
        buf.extend_from_slice(&f.to_le_bytes());
    }
    push_usize(buf, m.facet_labels.len());
    for &l in &m.facet_labels {
        buf.extend_from_slice(&l.to_le_bytes());
    }
    let edge_nodes = m.edge_node_list();
    push_usize(buf, edge_nodes.len());
    for (pair, pos) in &edge_nodes {
        buf.extend_from_slice(&pair[0].to_le_bytes());
        buf.extend_from_slice(&pair[1].to_le_bytes());
        for &x in pos {
            buf.extend_from_slice(&x.to_bits().to_le_bytes());
        }
    }
}

fn push_periodic_match_bits(buf: &mut Vec<u8>, g: &MeshedGeom, src_sel: &str, dst_sel: &str) {
    let m = &g.mesh;
    let per = Periodic {
        source: g.select(src_sel).unwrap(),
        dest: g.select(dst_sel).unwrap(),
        phase: 0.0,
    };
    let matched = match_vertices(m, &per).unwrap();
    for s in matched.shift {
        buf.extend_from_slice(&s.to_bits().to_le_bytes());
    }
    buf.extend_from_slice(&(matched.map.len() as u64).to_le_bytes());
    let mut pairs: Vec<(u32, u32)> = matched.map.iter().map(|(&sv, &dv)| (sv, dv)).collect();
    pairs.sort_unstable();
    for (sv, dv) in pairs {
        buf.extend_from_slice(&sv.to_le_bytes());
        buf.extend_from_slice(&dv.to_le_bytes());
    }
}

fn curved_periodic_cell(lambda: f64) -> geom::model::FeatureList {
    let mut m = Model::new_3d();
    let clad_2d = m.rect("clad_2d", (-0.8e-6, -0.6e-6), (0.8e-6, 0.6e-6));
    let clad = m.extrude("clad", clad_2d, 0.0, lambda);
    let cyl_2d = m.circle("cyl_2d", (0.0, 0.0), 0.22e-6);
    let cyl = m.extrude("cyl", cyl_2d, 0.0, lambda);
    m.overlay(&[("SiO2", clad), ("Si_Cyl", cyl)]);
    let src = Selector::parse("outer & plane(y = 0)").unwrap();
    let dst = Selector::parse(&format!("outer & plane(y = {lambda:e})")).unwrap();
    m.periodic("py", src, dst, (0.0, lambda, 0.0));
    m.list
}

#[test]
fn periodic_3d_meshing_is_deterministic_across_thread_counts() {
    let lambda = 437e-9;
    if let Ok(out_path) = std::env::var("NYX_PERIODIC3D_OUT") {
        let mut buf = Vec::new();

        // 1. Direct `mesh_geom_3d` lattice periodic corrugated grating
        let list_lat = corrugated_grating(lambda, 0.085e-6);
        let ev_lat = evaluate(&list_lat).unwrap();
        let g_lat = mesh_geom_3d(ev_lat, &GeomMeshOpts::new(0.28e-6)).unwrap();
        push_mesh_bits(&mut buf, &g_lat.mesh);
        push_periodic_match_bits(
            &mut buf,
            &g_lat,
            "outer & plane(y = 0)",
            &format!("outer & plane(y = {lambda:e})"),
        );

        // 2. Rivara bisection on periodic boundaries via `mesh_model(..., Simple)`
        let g_riv = mesh_model(
            &corrugated_grating(lambda, 0.065e-6),
            &MeshPlan::simple(0.30e-6),
        )
        .unwrap();
        push_mesh_bits(&mut buf, &g_riv.mesh);
        push_periodic_match_bits(
            &mut buf,
            &g_riv,
            "outer & plane(y = 0)",
            &format!("outer & plane(y = {lambda:e})"),
        );

        // 3. Adaptive 3D periodic meshing
        let g_adp = mesh_model(
            &corrugated_grating(lambda, 0.12e-6),
            &MeshPlan::adaptive(0.35e-6, 0.7),
        )
        .unwrap();
        push_mesh_bits(&mut buf, &g_adp.mesh);

        // 4. Curved periodic cylinder cell exercising `curve3` parallel edge projection + periodic twin sync
        let ev_curv = evaluate(&curved_periodic_cell(lambda)).unwrap();
        let mut copts = GeomMeshOpts::new(0.24e-6);
        copts.curved = true;
        let g_curv = mesh_geom_3d(ev_curv, &copts).unwrap();
        assert!(
            g_curv.mesh.has_curved(),
            "expected curved edges on periodic cylinder cell"
        );
        push_mesh_bits(&mut buf, &g_curv.mesh);
        push_periodic_match_bits(
            &mut buf,
            &g_curv,
            "outer & plane(y = 0)",
            &format!("outer & plane(y = {lambda:e})"),
        );

        std::fs::write(out_path, buf).unwrap();
        return;
    }

    let exe = std::env::current_exe().unwrap();
    let run_with_threads = |nt: &str| -> Vec<u8> {
        let out_file = std::env::temp_dir().join(format!(
            "nyx-periodic3d-det-{}-t{nt}.bin",
            std::process::id()
        ));
        let status = std::process::Command::new(&exe)
            .args([
                "--exact",
                "periodic_mesh3d::periodic_3d_meshing_is_deterministic_across_thread_counts",
                "--nocapture",
            ])
            .env("NYX_THREADS", nt)
            .env("NYX_PERIODIC3D_OUT", &out_file)
            .status()
            .unwrap();
        assert!(status.success(), "child process NYX_THREADS={nt} failed");
        let bytes = std::fs::read(&out_file).unwrap();
        let _ = std::fs::remove_file(&out_file);
        bytes
    };

    let b1 = run_with_threads("1");
    let b4 = run_with_threads("4");
    assert!(!b1.is_empty());
    assert_eq!(
        b1, b4,
        "periodic 3D mesh must be 0-ULP bit-identical for NYX_THREADS=1 and 4"
    );
}

#[test]
fn g7_1_scale_invariant_3d_periodic_and_cad_translation_matching() {
    use femcore::periodic::{cad_periodic_translation, match_vertices_for_eval};

    // 1. Scale invariance across 9 orders of magnitude (`1e-9` nm to `1.0` m) on a 2-axis `(x, y)`
    //    periodic unit cell with an internal grating pillar touching one periodic face (`y = 0`).
    let build_xy_periodic = |scale: f64| -> geom::model::FeatureList {
        let px = 0.50 * scale;
        let py = 0.40 * scale;
        let hz = 0.30 * scale;
        let mut m = Model::new_3d();
        let host = m.box_("host", (0.0, 0.0, -hz), (px, py, hz));
        let core = m.box_(
            "core",
            (0.10 * scale, 0.0, -0.08 * scale),
            (0.35 * scale, py, 0.08 * scale),
        );
        let stub = m.box_(
            "stub",
            (0.35 * scale, 0.05 * py, -0.08 * scale),
            (0.44 * scale, 0.55 * py, 0.08 * scale),
        );
        m.overlay(&[("Clad", host), ("Core", core), ("Stub", stub)]);
        m.size(
            "sz_core",
            Selector::parse("region(Core) | region(Stub)").unwrap(),
            Some((0.06 * scale).into()),
            None,
            None,
        );
        m.periodic(
            "px",
            Selector::parse("outer & plane(x = 0)").unwrap(),
            Selector::parse(&format!("outer & plane(x = {px:e})")).unwrap(),
            (px, 0.0, 0.0),
        );
        m.periodic(
            "py",
            Selector::parse("outer & plane(y = 0)").unwrap(),
            Selector::parse(&format!("outer & plane(y = {py:e})")).unwrap(),
            (0.0, py, 0.0),
        );
        m.list
    };

    // Decimal scales from 1 m down to 1 nm all satisfy full vertex/edge/triangle congruence
    for scale in [1.0, 1e-3, 1e-6, 1e-9] {
        let px = 0.50 * scale;
        let py = 0.40 * scale;
        let list = build_xy_periodic(scale);
        let g = mesh_model(&list, &MeshPlan::simple(0.16 * scale)).unwrap();
        assert_periodic_congruence(
            &g,
            "outer & plane(x = 0)",
            &format!("outer & plane(x = {px:e})"),
            [px, 0.0, 0.0],
        );
        assert_periodic_congruence(
            &g,
            "outer & plane(y = 0)",
            &format!("outer & plane(y = {py:e})"),
            [0.0, py, 0.0],
        );

        // Verify `cad_periodic_translation` & `match_vertices_for_eval` use exact declared CAD shift
        let per_x = Periodic {
            source: g.select("outer & plane(x = 0)").unwrap(),
            dest: g.select(&format!("outer & plane(x = {px:e})")).unwrap(),
            phase: 0.0,
        };
        let cad_tx =
            cad_periodic_translation(&g.eval, &g.labels, &per_x).expect("declared CAD translation");
        assert_eq!(cad_tx, vec![px, 0.0, 0.0]);
        let matched_x = match_vertices_for_eval(&g.mesh, &per_x, &g.eval, &g.labels).unwrap();
        assert_eq!(matched_x.shift, vec![px, 0.0, 0.0]);
    }

    // Dyadic scales (`2^0` down to `2^-30`, ~1 nm) preserve identical IEEE mantissas and exact cell/facet counts
    let mut ref_counts: Option<(usize, usize)> = None;
    for exp in [0i32, -10, -20, -30] {
        let scale = 2.0_f64.powi(exp);
        let list = build_xy_periodic(scale);
        let g = mesh_model(&list, &MeshPlan::simple(0.16 * scale)).unwrap();
        let counts = (g.mesh.n_cells(), g.mesh.n_facets());
        if let Some(rc) = ref_counts {
            assert_eq!(
                counts, rc,
                "dyadic scale 2^{exp} ({scale:e}) cell/facet counts drifted from 1.0 m reference"
            );
        } else {
            ref_counts = Some(counts);
        }
    }
}

#[test]
fn g7_2_2d_and_swept_3d_periodic_mirror_asymmetric_ruppert_splits() {
    use femcore::meshing::geomdrive::mesh_geom_2d;
    use femcore::meshing::mesher::sweep_model_3d_axis;
    use femcore::periodic::match_vertices_for_eval;
    use geom::expr::Expr;
    use geom::model::Axis;

    // 1. 2D periodic cell (`h = 0.50 um` -> 3 coarse segments without rule) with an asymmetric
    //    fine `SizeRule` (`50 nm`) applied ONLY to `outer & plane(x = 0)`, verifying symmetric
    //    propagation and post-Ruppert mirror bijection (`21` vertices on both `x = 0` and `x = pitch`).
    let pitch = 1.0e-6;
    let mut m2 = Model::new_2d();
    let host2 = m2.rect("host", (0.0, -0.5e-6), (pitch, 0.5e-6));
    let speck2 = m2.rect("speck", (0.02e-6, -0.10e-6), (0.12e-6, 0.10e-6));
    m2.overlay(&[("Host", host2), ("Speck", speck2)]);
    m2.size(
        "sz_left",
        Selector::parse("outer & plane(x = 0)").unwrap(),
        Some(Expr::Num(0.05e-6)),
        None,
        None,
    );
    m2.periodic(
        "px",
        Selector::parse("outer & plane(x = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(x = {pitch:e})")).unwrap(),
        (pitch, 0.0, 0.0),
    );
    let ev2 = evaluate(&m2.list).unwrap();
    let g2 = mesh_geom_2d(ev2, &GeomMeshOpts::new(0.50e-6)).unwrap();
    let per2 = Periodic {
        source: g2.select("outer & plane(x = 0)").unwrap(),
        dest: g2.select(&format!("outer & plane(x = {pitch:e})")).unwrap(),
        phase: 0.0,
    };
    let matched2 = match_vertices_for_eval(&g2.mesh, &per2, &g2.eval, &g2.labels)
        .expect("2D periodic mirror loop must keep x=0 and x=pitch vertices bijective");
    assert!(
        matched2.map.len() >= 20,
        "expected fine periodic splits mirrored across x=0 and x=pitch, got {} vertices",
        matched2.map.len()
    );

    // 2. 3D swept periodic cell (`sweep_model_3d_axis` along Z) with asymmetric fine inclusion near `x = 0`:
    //    verifies 2D periodic mirror convergence + Dompierre wall diagonal congruence in 3D!
    let mut m3 = Model::new_3d();
    let host3 = m3.box_("host", (0.0, -0.5e-6, 0.0), (pitch, 0.5e-6, 0.4e-6));
    let speck3 = m3.box_(
        "speck",
        (0.015e-6, -0.04e-6, 0.0),
        (0.075e-6, 0.04e-6, 0.4e-6),
    );
    m3.overlay(&[("Host", host3), ("Speck", speck3)]);
    m3.size(
        "sz_speck",
        Selector::Region("Speck".into()),
        Some(Expr::Num(0.018e-6)),
        None,
        None,
    );
    m3.periodic(
        "px",
        Selector::parse("outer & plane(x = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(x = {pitch:e})")).unwrap(),
        (pitch, 0.0, 0.0),
    );
    let ev3 = evaluate(&m3.list).unwrap();
    let labels3 = ev3.label_map().unwrap();
    let sizes3 = femcore::meshing::geomdrive3::Sizes3::default();
    let layers3 = vec![(
        femcore::meshing::mesher::Layer {
            thickness: 0.4e-6,
            n: 2,
            domain_offset: 0,
            fill: None,
        },
        std::collections::BTreeMap::new(),
    )];
    let m3_swept = sweep_model_3d_axis(
        &ev3,
        &labels3,
        0.30e-6,
        None,
        25.0,
        &sizes3,
        &layers3,
        Axis::Z,
    )
    .unwrap();
    let g3 = MeshedGeom {
        mesh: m3_swept,
        cells: None,
        labels: labels3,
        eval: std::sync::Arc::new(ev3),
        warnings: Vec::new(),
    };
    assert_periodic_congruence(
        &g3,
        "outer & plane(x = 0)",
        &format!("outer & plane(x = {pitch:e})"),
        [pitch, 0.0, 0.0],
    );
}

fn assert_periodic_congruence_full(
    g: &MeshedGeom,
    src_sel: &str,
    dst_sel: &str,
    expected_shift: [f64; 3],
    check_curved_edges: bool,
) {
    use femcore::periodic::match_vertices_for_eval;

    let m = &g.mesh;
    let source = g.select(src_sel).unwrap();
    let dest = g.select(dst_sel).unwrap();
    assert!(
        !source.is_empty() && !dest.is_empty(),
        "empty periodic selector: src='{src_sel}' ({}) dst='{dst_sel}' ({})",
        source.len(),
        dest.len()
    );

    let (lo, hi) = m.bbox();
    let extent = (0..3)
        .map(|k| hi[k] - lo[k])
        .fold(0.0f64, f64::max)
        .max(1e-300);

    let per = Periodic {
        source: source.clone(),
        dest: dest.clone(),
        phase: 0.0,
    };
    let matched = match_vertices_for_eval(m, &per, &g.eval, &g.labels)
        .expect("match_vertices_for_eval must succeed");
    for k in 0..3 {
        assert!(
            (matched.shift[k] - expected_shift[k]).abs() <= 1e-12 * extent,
            "shift mismatch on axis {k}: got {:?}, expected {:?}",
            matched.shift,
            expected_shift
        );
    }

    let mut max_drift = 0.0f64;
    for (&sv, &dv) in &matched.map {
        let ps = pt(m, sv);
        let pd = pt(m, dv);
        let drift = ((pd[0] - (ps[0] + expected_shift[0])).powi(2)
            + (pd[1] - (ps[1] + expected_shift[1])).powi(2)
            + (pd[2] - (ps[2] + expected_shift[2])).powi(2))
        .sqrt();
        max_drift = max_drift.max(drift);
    }
    assert!(
        max_drift < 1e-12 * extent,
        "periodic vertex drift {max_drift:.3e} >= 1e-12 * extent ({:.3e})",
        1e-12 * extent
    );

    let mut all_cell_faces: BTreeSet<[u32; 3]> = BTreeSet::new();
    for ci in 0..m.n_cells() {
        let v = m.cell(ci);
        assert!(
            geom::predicates::orient3d(pt(m, v[0]), pt(m, v[1]), pt(m, v[2]), pt(m, v[3])) != 0.0,
            "degenerate tet {ci}"
        );
        for f in [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]] {
            all_cell_faces.insert(sorted3([v[f[0]], v[f[1]], v[f[2]]]));
        }
    }

    let dst_facets: BTreeSet<[u32; 3]> = (0..m.n_facets())
        .filter(|&f| dest.contains(&m.facet_labels[f]))
        .map(|f| {
            let v = m.facet(f);
            sorted3([v[0], v[1], v[2]])
        })
        .collect();
    assert_eq!(
        matched.src_facets.len(),
        dst_facets.len(),
        "source/dest periodic triangle counts differ: {} vs {}",
        matched.src_facets.len(),
        dst_facets.len()
    );

    let en_map: std::collections::BTreeMap<[u32; 2], [f64; 3]> =
        m.edge_node_list().into_iter().collect();
    for &fc in &matched.src_facets {
        let v = m.facet(fc);
        let vs = [v[0], v[1], v[2]];
        let vt = [
            matched.map[&vs[0]],
            matched.map[&vs[1]],
            matched.map[&vs[2]],
        ];
        for (i, j) in [(0, 1), (1, 2), (0, 2)] {
            let src_ek = [vs[i].min(vs[j]), vs[i].max(vs[j])];
            let dst_ek = [vt[i].min(vt[j]), vt[i].max(vt[j])];
            assert!(
                m.edges().binary_search(&(dst_ek[0], dst_ek[1])).is_ok(),
                "mapped edge {dst_ek:?} missing on destination"
            );
            if check_curved_edges {
                match (en_map.get(&src_ek), en_map.get(&dst_ek)) {
                    (Some(qs), Some(qd)) => {
                        let d = ((qd[0] - (qs[0] + expected_shift[0])).powi(2)
                            + (qd[1] - (qs[1] + expected_shift[1])).powi(2)
                            + (qd[2] - (qs[2] + expected_shift[2])).powi(2))
                        .sqrt();
                        assert!(
                            d < 1e-11 * extent,
                            "curved edge node drift {d:.3e} on {src_ek:?}->{dst_ek:?}"
                        );
                    }
                    (None, None) => {}
                    (s, d) => panic!(
                        "curved edge parity mismatch between {src_ek:?} ({s:?}) and {dst_ek:?} ({d:?})"
                    ),
                }
            }
        }
        let tri_key = sorted3(vt);
        assert!(dst_facets.contains(&tri_key));
        assert!(all_cell_faces.contains(&tri_key));
    }
}

fn verify_cell_mesh_parity(g: &MeshedGeom) {
    let cm = match g.cells.as_ref().expect("MeshedGeom::cells populated") {
        femcore::mesh::Mesh::D3(c) => c,
        _ => panic!("expected 3D CellMesh"),
    };
    assert_eq!(cm.n_cells(), g.mesh.n_cells());
    assert_eq!(cm.label, g.mesh.cell_labels);
    assert_eq!(cm.facet_label, g.mesh.facet_labels);
    for c in 0..cm.n_cells() {
        let cv = cm.cell(c);
        assert!(
            geom::predicates::orient3d(
                cm.points[cv[0] as usize],
                cm.points[cv[1] as usize],
                cm.points[cv[2] as usize],
                cm.points[cv[3] as usize],
            ) < 0.0,
            "negative or zero tet volume at cell {c}"
        );
    }
}

fn cdt3d_periodic_1d_model(pitch: f64) -> geom::model::FeatureList {
    let mut m = Model::new_3d();
    let host = m.box_("host", (-0.5, 0.0, -0.5), (0.5, pitch, 0.5));
    let plane = m.box_(
        "splitter",
        (-0.6, 0.45 * pitch, -0.6),
        (0.6, 0.55 * pitch, 0.6),
    );
    let split = m.split("cell_split", host, plane);
    m.overlay(&[("Cell", split)]);
    m.periodic(
        "py",
        Selector::parse("outer & plane(y = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(y = {pitch:e})")).unwrap(),
        (0.0, pitch, 0.0),
    );
    m.list
}

fn cdt3d_periodic_2d_rect_curved_model(px: f64, py: f64) -> geom::model::FeatureList {
    let mut m = Model::new_3d();
    let host = m.box_("host", (0.0, 0.0, -0.45), (px, py, 0.45));
    let hole_cyl = m.cylinder_along(
        "cyl",
        geom::model::Axis::Z,
        (0.5 * px, 0.5 * py, -0.45),
        0.22 * px.min(py),
        0.90,
    );
    let mid_bar = m.box_("bar", (-0.1, 0.0, -0.45), (px + 0.1, py, 0.0));
    let spl = m.split("split_cell", host, mid_bar);
    m.overlay(&[("Host", spl), ("Core", hole_cyl)]);
    m.periodic(
        "px",
        Selector::parse("outer & plane(x = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(x = {px:e})")).unwrap(),
        (px, 0.0, 0.0),
    );
    m.periodic(
        "py",
        Selector::parse("outer & plane(y = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(y = {py:e})")).unwrap(),
        (0.0, py, 0.0),
    );
    m.list
}

fn cdt3d_periodic_2d_oblique_model() -> (geom::model::FeatureList, [f64; 3], [f64; 3]) {
    let ax = 1.0;
    let bx = 0.35;
    let bz = 0.85;
    let ly = 0.8;
    let mut m = Model::new_3d();
    let prof = m.polygon(
        "obl_prof",
        &[(0.0, 0.0), (ax, 0.0), (ax + bx, bz), (bx, bz)],
    );
    let body = m.extrude("cell", prof, 0.0, ly);
    let sp = m.box_("sp", (-0.5, 0.70, -0.5), (2.0, ly + 0.2, bz + 0.5));
    let spl = m.split("obl_split", body, sp);
    let core = m.sphere("core", (0.5 * (ax + bx), 0.32, 0.5 * bz), 0.20);
    m.overlay(&[("Matrix", spl), ("Core", core)]);
    m.periodic(
        "p_left_right",
        Selector::parse(&format!("outer & plane([-{bz:e}, 0, {bx:e}], 0)")).unwrap(),
        Selector::parse(&format!(
            "outer & plane([-{bz:e}, 0, {bx:e}], {:e})",
            -bz * ax
        ))
        .unwrap(),
        (ax, 0.0, 0.0),
    );
    m.periodic(
        "p_bot_top",
        Selector::parse("outer & plane(z = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(z = {bz:e})")).unwrap(),
        (bx, 0.0, bz),
    );
    (m.list, [ax, 0.0, 0.0], [bx, 0.0, bz])
}

fn cdt3d_periodic_hex_model() -> (geom::model::FeatureList, Vec<(String, String, [f64; 3])>) {
    let r = 1.0;
    let pts: Vec<(f64, f64)> = (0..6)
        .map(|k| {
            let th = (k as f64) * std::f64::consts::PI / 3.0;
            (r * th.cos(), r * th.sin())
        })
        .collect();
    let mut m = Model::new_3d();
    let prof = m.polygon("hex_prof", &pts);
    let body = m.extrude("hex", prof, 0.0, 0.7);
    let sp = m.box_("split", (-1.5, 0.35, -1.5), (1.5, 0.75, 1.5));
    let spl = m.split("hex_split", body, sp);
    m.overlay(&[("Hex", spl)]);

    let apothem = r * 3.0_f64.sqrt() * 0.5;
    let pitch = 2.0 * apothem;
    let mut pairs = Vec::new();
    for k in 0..3usize {
        let th = ((k as f64) + 0.5) * std::f64::consts::PI / 3.0;
        let nx = th.cos();
        let nz = th.sin();
        let shift = [pitch * nx, 0.0, pitch * nz];
        let src = format!("outer & plane([{nx:e}, 0, {nz:e}], {:e})", -apothem);
        let dst = format!("outer & plane([{nx:e}, 0, {nz:e}], {:e})", apothem);
        m.periodic(
            &format!("phex_{k}"),
            Selector::parse(&src).unwrap(),
            Selector::parse(&dst).unwrap(),
            (shift[0], shift[1], shift[2]),
        );
        pairs.push((src, dst, shift));
    }
    (m.list, pairs)
}

fn cdt3d_periodic_3d_bravais_model() -> geom::model::FeatureList {
    let mut m = Model::new_3d();
    let host = m.box_("host", (0.0, 0.0, 0.0), (1.0, 1.1, 0.9));
    let sp = m.box_("sp", (-0.1, -0.1, 0.78), (1.1, 1.2, 1.0));
    let spl = m.split("bravais_split", host, sp);
    let core = m.sphere("core", (0.5, 0.55, 0.40), 0.22);
    m.overlay(&[("Host", spl), ("Core", core)]);
    m.periodic(
        "px",
        Selector::parse("outer & plane(x = 0)").unwrap(),
        Selector::parse("outer & plane(x = 1)").unwrap(),
        (1.0, 0.0, 0.0),
    );
    m.periodic(
        "py",
        Selector::parse("outer & plane(y = 0)").unwrap(),
        Selector::parse("outer & plane(y = 1.1)").unwrap(),
        (0.0, 1.1, 0.0),
    );
    m.periodic(
        "pz",
        Selector::parse("outer & plane(z = 0)").unwrap(),
        Selector::parse("outer & plane(z = 0.9)").unwrap(),
        (0.0, 0.0, 0.9),
    );
    m.list
}

#[test]
fn m5_cdt3d_1d_2d_oblique_hex_and_3d_bravais_congruence() {
    use femcore::meshing::request::{mesh_request, MeshRequest, MesherRequest};

    let req_simple = |h: f64, curved: bool| MeshRequest {
        h,
        curved,
        mesher: MesherRequest::Simple,
        ..MeshRequest::default()
    };
    let req_adaptive = |h: f64, curved: bool| MeshRequest {
        h,
        curved,
        mesher: MesherRequest::Adaptive {
            scale: 0.7,
            grade: 0.4,
            max_cells: None,
        },
        ..MeshRequest::default()
    };

    let l1 = cdt3d_periodic_1d_model(0.9);
    for req in [req_simple(0.32, false), req_adaptive(0.35, false)] {
        let (g, rep) = mesh_request(&l1, &req).unwrap();
        assert_eq!(rep.mesher_used.as_deref(), Some("cdt3d"));
        assert_eq!(rep.fallback_reason, None, "unexpected cdt3d fallback");
        assert_periodic_congruence_full(
            &g,
            "outer & plane(y = 0)",
            "outer & plane(y = 0.9)",
            [0.0, 0.9, 0.0],
            false,
        );
        verify_cell_mesh_parity(&g);
    }

    let l2 = cdt3d_periodic_2d_rect_curved_model(1.0, 1.2);
    for req in [req_simple(0.28, true), req_adaptive(0.30, true)] {
        let (g, rep) = mesh_request(&l2, &req).unwrap();
        assert_eq!(rep.mesher_used.as_deref(), Some("cdt3d"));
        assert_eq!(rep.fallback_reason, None);
        assert!(
            g.mesh.has_curved(),
            "expected curved edges on periodic cylinder"
        );
        assert_periodic_congruence_full(
            &g,
            "outer & plane(x = 0)",
            "outer & plane(x = 1)",
            [1.0, 0.0, 0.0],
            true,
        );
        assert_periodic_congruence_full(
            &g,
            "outer & plane(y = 0)",
            "outer & plane(y = 1.2)",
            [0.0, 1.2, 0.0],
            true,
        );
        verify_cell_mesh_parity(&g);
    }

    let (l_obl, sh_a, sh_b) = cdt3d_periodic_2d_oblique_model();
    let (g_obl, rep_obl) = mesh_request(&l_obl, &req_simple(0.25, true)).unwrap();
    assert_eq!(rep_obl.mesher_used.as_deref(), Some("cdt3d"));
    assert_eq!(rep_obl.fallback_reason, None);
    let bz = sh_b[2];
    let bx = sh_b[0];
    let ax = sh_a[0];
    assert_periodic_congruence_full(
        &g_obl,
        &format!("outer & plane([-{bz:e}, 0, {bx:e}], 0)"),
        &format!("outer & plane([-{bz:e}, 0, {bx:e}], {:e})", -bz * ax),
        sh_a,
        true,
    );
    assert_periodic_congruence_full(
        &g_obl,
        "outer & plane(z = 0)",
        &format!("outer & plane(z = {bz:e})"),
        sh_b,
        true,
    );
    verify_cell_mesh_parity(&g_obl);

    let (l_hex, hex_pairs) = cdt3d_periodic_hex_model();
    let (g_hex, rep_hex) = mesh_request(&l_hex, &req_simple(0.40, false)).unwrap();
    assert_eq!(rep_hex.mesher_used.as_deref(), Some("cdt3d"));
    assert_eq!(rep_hex.fallback_reason, None);
    for (src, dst, sh) in &hex_pairs {
        assert_periodic_congruence_full(&g_hex, src, dst, *sh, false);
    }
    verify_cell_mesh_parity(&g_hex);

    let l3 = cdt3d_periodic_3d_bravais_model();
    for req in [req_simple(0.24, true), req_adaptive(0.26, true)] {
        let (g3, rep3) = mesh_request(&l3, &req).unwrap();
        assert_eq!(rep3.mesher_used.as_deref(), Some("cdt3d"));
        assert_eq!(rep3.fallback_reason, None);
        assert!(g3.mesh.has_curved(), "expected curved internal sphere");
        assert_periodic_congruence_full(
            &g3,
            "outer & plane(x = 0)",
            "outer & plane(x = 1)",
            [1.0, 0.0, 0.0],
            true,
        );
        assert_periodic_congruence_full(
            &g3,
            "outer & plane(y = 0)",
            "outer & plane(y = 1.1)",
            [0.0, 1.1, 0.0],
            true,
        );
        assert_periodic_congruence_full(
            &g3,
            "outer & plane(z = 0)",
            "outer & plane(z = 0.9)",
            [0.0, 0.0, 0.9],
            true,
        );
        verify_cell_mesh_parity(&g3);
    }
}

#[test]
fn m5_cdt3d_periodic_zero_ulp_1_vs_4_threads() {
    use femcore::meshing::request::{mesh_request, MeshRequest, MesherRequest};

    let append_mesh_bits = |buf: &mut Vec<u8>, m: &SimplexMesh| {
        buf.extend_from_slice(&(m.n_points() as u64).to_le_bytes());
        buf.extend_from_slice(&(m.n_cells() as u64).to_le_bytes());
        buf.extend_from_slice(&(m.n_facets() as u64).to_le_bytes());
        for &p in &m.points {
            buf.extend_from_slice(&p.to_bits().to_le_bytes());
        }
        for &c in &m.cells {
            buf.extend_from_slice(&c.to_le_bytes());
        }
        for &l in &m.cell_labels {
            buf.extend_from_slice(&l.to_le_bytes());
        }
        for &f in &m.facets {
            buf.extend_from_slice(&f.to_le_bytes());
        }
        for &fl in &m.facet_labels {
            buf.extend_from_slice(&fl.to_le_bytes());
        }
        for (ek, q) in m.edge_node_list() {
            buf.extend_from_slice(&ek[0].to_le_bytes());
            buf.extend_from_slice(&ek[1].to_le_bytes());
            for x in q {
                buf.extend_from_slice(&x.to_bits().to_le_bytes());
            }
        }
    };

    if let Ok(out_path) = std::env::var("NYX_M5_CDT3D_OUT") {
        let mut buf = Vec::new();
        let (l_obl, _, _) = cdt3d_periodic_2d_oblique_model();
        let (g_obl, rep_obl) = mesh_request(
            &l_obl,
            &MeshRequest {
                h: 0.25,
                curved: true,
                mesher: MesherRequest::Simple,
                ..MeshRequest::default()
            },
        )
        .unwrap();
        assert_eq!(rep_obl.mesher_used.as_deref(), Some("cdt3d"));
        append_mesh_bits(&mut buf, &g_obl.mesh);

        let l3 = cdt3d_periodic_3d_bravais_model();
        let (g3, rep3) = mesh_request(
            &l3,
            &MeshRequest {
                h: 0.26,
                curved: true,
                mesher: MesherRequest::Adaptive {
                    scale: 0.7,
                    grade: 0.4,
                    max_cells: None,
                },
                ..MeshRequest::default()
            },
        )
        .unwrap();
        assert_eq!(rep3.mesher_used.as_deref(), Some("cdt3d"));
        append_mesh_bits(&mut buf, &g3.mesh);
        std::fs::write(out_path, buf).unwrap();
        return;
    }

    let exe = std::env::current_exe().unwrap();
    let run_with_threads = |nt: &str| -> Vec<u8> {
        let out_file =
            std::env::temp_dir().join(format!("nyx-m5-cdt3d-det-{}-t{nt}.bin", std::process::id()));
        let status = std::process::Command::new(&exe)
            .args([
                "--exact",
                "periodic_mesh3d::m5_cdt3d_periodic_zero_ulp_1_vs_4_threads",
                "--nocapture",
            ])
            .env("NYX_THREADS", nt)
            .env("NYX_M5_CDT3D_OUT", &out_file)
            .status()
            .unwrap();
        assert!(status.success(), "child process NYX_THREADS={nt} failed");
        let bytes = std::fs::read(&out_file).unwrap();
        let _ = std::fs::remove_file(&out_file);
        bytes
    };

    let b1 = run_with_threads("1");
    let b4 = run_with_threads("4");
    assert!(!b1.is_empty());
    assert_eq!(
        b1, b4,
        "periodic cdt3d must be 0-ULP identical across NYX_THREADS=1 and 4"
    );
}

#[test]
fn m5_periodic_sheet3d_metasurface_z_coarsen_and_nanoscale() {
    use femcore::meshing::request::{mesh_request, MeshRequest, MesherRequest};

    let px = 4.0e-6;
    let py = 4.0e-6;
    let mut m = Model::new_3d();
    let sub = m.box_("sub", (0.0, 0.0, -3.5e-6), (px, py, 0.0));
    let vac = m.box_("vac", (0.0, 0.0, 0.0), (px, py, 3.5e-6));
    let disk = m.circle("patch_disk", (0.42 * px, 0.55 * py), 0.75e-6);
    m.sheet("meta_patch", disk, 0.0);
    m.overlay(&[("substrate", sub), ("vacuum", vac)]);
    m.size(
        "fine_left",
        Selector::parse("outer & plane(x = 0)").unwrap(),
        Some(0.25e-6.into()),
        None,
        None,
    );
    m.periodic(
        "px",
        Selector::parse("outer & plane(x = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(x = {px:e})")).unwrap(),
        (px, 0.0, 0.0),
    );
    m.periodic(
        "py",
        Selector::parse("outer & plane(y = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(y = {py:e})")).unwrap(),
        (0.0, py, 0.0),
    );
    let req = MeshRequest {
        h: 0.9e-6,
        mesher: MesherRequest::Simple,
        z_coarsen: true,
        curved: true,
        ..MeshRequest::default()
    };
    let (g, rep) = mesh_request(&m.list, &req).unwrap();
    assert_eq!(rep.mesher_used.as_deref(), Some("sheet3d"));
    assert_eq!(rep.fallback_reason, None);
    assert!(
        g.mesh.has_curved(),
        "expected curved edges on periodic sheet3d disk"
    );
    assert_periodic_congruence_full(
        &g,
        "outer & plane(x = 0)",
        &format!("outer & plane(x = {px:e})"),
        [px, 0.0, 0.0],
        true,
    );
    assert_periodic_congruence_full(
        &g,
        "outer & plane(y = 0)",
        &format!("outer & plane(y = {py:e})"),
        [0.0, py, 0.0],
        true,
    );
    verify_cell_mesh_parity(&g);

    let n_p = 80e-9;
    let mut mn = Model::new_3d();
    let sn = mn.box_("sub", (0.0, 0.0, -100e-9), (n_p, n_p, 0.0));
    let vn = mn.box_("vac", (0.0, 0.0, 0.0), (n_p, n_p, 100e-9));
    let rn = mn.rect("nano_strip", (20e-9, 25e-9), (60e-9, 55e-9));
    mn.sheet("nano_sheet", rn, 0.0);
    mn.overlay(&[("substrate", sn), ("vacuum", vn)]);
    mn.periodic(
        "px",
        Selector::parse("outer & plane(x = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(x = {n_p:e})")).unwrap(),
        (n_p, 0.0, 0.0),
    );
    mn.periodic(
        "py",
        Selector::parse("outer & plane(y = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(y = {n_p:e})")).unwrap(),
        (0.0, n_p, 0.0),
    );
    let req_n = MeshRequest {
        h: 22e-9,
        mesher: MesherRequest::Simple,
        z_coarsen: true,
        ..MeshRequest::default()
    };
    let (gn, rep_n) = mesh_request(&mn.list, &req_n).unwrap();
    assert_eq!(rep_n.mesher_used.as_deref(), Some("sheet3d"));
    assert_eq!(rep_n.fallback_reason, None);
    assert_periodic_congruence_full(
        &gn,
        "outer & plane(x = 0)",
        &format!("outer & plane(x = {n_p:e})"),
        [n_p, 0.0, 0.0],
        false,
    );
    assert_periodic_congruence_full(
        &gn,
        "outer & plane(y = 0)",
        &format!("outer & plane(y = {n_p:e})"),
        [0.0, n_p, 0.0],
        false,
    );
    verify_cell_mesh_parity(&gn);
}

#[test]
fn sheet3d_periodic_boundaries_stay_congruent_with_and_without_z_coarsen() {
    let p = 100e-6;
    let mut m = Model::new_3d();
    let sub = m.box_("sub", (0.0, 0.0, -30e-6), (p, p, 0.0));
    let air = m.box_("air", (0.0, 0.0, 0.0), (p, p, 50e-6));
    let pad = m.rect("pad", (25e-6, 20e-6), (75e-6, 80e-6));
    m.sheet("resonator", pad, 0.0);
    m.overlay(&[("sub", sub), ("air", air)]);
    m.periodic(
        "px",
        Selector::parse("plane(x = 0)").unwrap(),
        Selector::parse(&format!("plane(x = {p:e})")).unwrap(),
        (p, 0.0, 0.0),
    );
    m.periodic(
        "py",
        Selector::parse("plane(y = 0)").unwrap(),
        Selector::parse(&format!("plane(y = {p:e})")).unwrap(),
        (0.0, p, 0.0),
    );
    m.size(
        "pad_fine",
        Selector::parse("name(resonator)").unwrap(),
        Some(12e-6.into()),
        None,
        None,
    );

    for z_coarsen in [false, true] {
        let mut plan = MeshPlan::simple(35e-6);
        plan.opts.z_coarsen = z_coarsen;
        plan.opts.dz_min = Some(5e-6);
        let g = mesh_model(&m.list, &plan).unwrap();
        assert_periodic_congruence(
            &g,
            "plane(x = 0)",
            &format!("plane(x = {p:e})"),
            [p, 0.0, 0.0],
        );
        assert_periodic_congruence(
            &g,
            "plane(y = 0)",
            &format!("plane(y = {p:e})"),
            [0.0, p, 0.0],
        );
    }
}

#[test]
fn periodic_mesh_caps_h_above_half_period_with_warning() {
    // 1. 2D periodic cell with h = 0.8 > period / 2 (= 0.5)
    let mut m2 = Model::new_2d();
    let r = m2.rect("cell", (0.0, 0.0), (1.0, 2.0));
    m2.overlay(&[("cell", r)]);
    m2.periodic(
        "px",
        Selector::parse("name(cell.left)").unwrap(),
        Selector::parse("name(cell.right)").unwrap(),
        (1.0, 0.0, 0.0),
    );
    let ev2 = evaluate(&m2.list).unwrap();
    let g2 = femcore::meshing::geomdrive::mesh_geom_2d(ev2, &GeomMeshOpts::new(0.8)).unwrap();
    assert!(g2.mesh.n_cells() > 0);
    assert!(
        g2.warnings
            .iter()
            .any(|w| w.contains("period") && w.contains("capping")),
        "expected 2D periodic h-cap warning, got {:?}",
        g2.warnings
    );

    // 2. 3D sheet stack with h = 0.8 > period / 2 (= 0.5)
    let mut m3 = Model::new_3d();
    let bx = m3.box_("cell", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
    let s = m3.rect("pad", (0.25, 0.25), (0.75, 0.75));
    m3.sheet("pad_s", s, 0.5);
    m3.overlay(&[("cell", bx)]);
    m3.periodic(
        "px",
        Selector::parse("plane(x = 0)").unwrap(),
        Selector::parse("plane(x = 1)").unwrap(),
        (1.0, 0.0, 0.0),
    );
    let g3 = mesh_model(&m3.list, &MeshPlan::simple(0.8)).unwrap();
    assert_periodic_congruence(&g3, "plane(x = 0)", "plane(x = 1)", [1.0, 0.0, 0.0]);
    assert!(
        g3.warnings
            .iter()
            .any(|w| w.contains("period") && w.contains("capping")),
        "expected 3D sheet3d periodic h-cap warning, got {:?}",
        g3.warnings
    );
}

/// Meshed volume of the region over its exact volume, minus one.
fn volume_error(g: &MeshedGeom, region: &str) -> f64 {
    let r = g
        .eval
        .regions()
        .iter()
        .position(|r| r.name == region)
        .unwrap();
    let id = g.labels.domains[r].id;
    let v: f64 = (0..g.mesh.n_cells())
        .filter(|&c| g.mesh.cell_labels[c] == id)
        .map(|c| {
            let v = g.mesh.cell(c);
            let p = [0, 1, 2, 3].map(|i| pt(&g.mesh, v[i]));
            geom::predicates::orient3d(p[0], p[1], p[2], p[3]).abs() / 6.0
        })
        .sum();
    v / g.eval.regions()[r].measure - 1.0
}

/// The mirror cell of the silicon nanobeam of Chan et al. (Appl. Phys. Lett. 101, 081115, 2012), cut at the symmetry planes `x = 0` and
/// `z = 0`: half width 264.5 nm, half thickness 110 nm, period 436 nm, an elliptical hole of 165 nm x 366 nm.
fn nanobeam_cell(air: bool) -> Model {
    let (w, t, a) = (264.5e-9, 110e-9, 436e-9);
    let mut m = Model::new_3d();
    let slab = m.box_("slab", (0.0, -a / 2.0, 0.0), (w, a / 2.0, t));
    let hole = m.ellipse("hole", (0.0, 0.0), (183e-9, 82.5e-9), 0.0);
    let post = m.extrude_along("post", geom::model::Axis::Z, hole, 0.0, t);
    let beam = m.difference("beam", slab, &[post]);
    if air {
        let all = m.box_("all", (0.0, -a / 2.0, 0.0), (1e-6, a / 2.0, 1e-6));
        m.overlay(&[("air", all), ("si", beam)]);
    } else {
        m.overlay(&[("si", beam)]);
    }
    m.periodic(
        "cell",
        Selector::parse(&format!("outer & plane(y = {:e})", -a / 2.0)).unwrap(),
        Selector::parse(&format!("outer & plane(y = {:e})", a / 2.0)).unwrap(),
        (0.0, a, 0.0),
    );
    m
}

#[test]
fn a_periodic_slab_with_a_hole_keeps_its_volume_and_its_walls() {
    use femcore::meshing::request::{mesh_request, MeshRequest, MesherRequest};
    for (air, h) in [(false, 60e-9), (true, 150e-9)] {
        let mut m = nanobeam_cell(air);
        if air {
            m.size(
                "fine",
                Selector::parse("region(si)").unwrap(),
                Some(60e-9.into()),
                None,
                None,
            );
        }
        let req = MeshRequest {
            h,
            mesher: MesherRequest::Simple,
            ..MeshRequest::default()
        };
        let (g, rep) = mesh_request(&m.list, &req).unwrap();
        assert_eq!(rep.mesher_used.as_deref(), Some("sheet3d"), "air: {air}");
        let err = volume_error(&g, "si");
        assert!(
            err.abs() < 0.015,
            "air: {air}, silicon volume off by {err:.4}"
        );
        assert_periodic_congruence_full(
            &g,
            "outer & plane(y = -218e-9)",
            "outer & plane(y = 218e-9)",
            [0.0, 436e-9, 0.0],
            false,
        );
        // every facet of the symmetry plane x = 0 lies in it
        let sel = g.select("outer & plane(x = 0)").unwrap();
        for f in (0..g.mesh.n_facets()).filter(|&f| sel.contains(&g.mesh.facet_labels[f])) {
            for &v in g.mesh.facet(f) {
                assert!(pt(&g.mesh, v)[0].abs() < 1e-15);
            }
        }
    }
}

#[test]
fn a_straight_mesh_that_loses_a_rim_says_so() {
    use femcore::meshing::request::{mesh_request, MeshRequest, MesherRequest};
    // The nanobeam cell lying on its side: the prism mesher pairs the walls of a Z stack only, so the lattice mesher takes it and chamfers
    // the rim of the hole.
    let (w, t, a) = (264.5e-9, 110e-9, 436e-9);
    let mut m = Model::new_3d();
    let slab = m.box_("slab", (0.0, 0.0, -a / 2.0), (w, t, a / 2.0));
    let hole = m.ellipse("hole", (0.0, 0.0), (183e-9, 82.5e-9), 0.0);
    let post = m.extrude("post", hole, 0.0, t);
    let beam = m.difference("beam", slab, &[post]);
    let all = m.box_("all", (0.0, 0.0, -a / 2.0), (1e-6, 1e-6, a / 2.0));
    m.overlay(&[("air", all), ("si", beam)]);
    m.size(
        "fine",
        Selector::parse("region(si)").unwrap(),
        Some(40e-9.into()),
        None,
        None,
    );
    m.periodic(
        "cell",
        Selector::parse("outer & plane(z = -218e-9)").unwrap(),
        Selector::parse("outer & plane(z = 218e-9)").unwrap(),
        (0.0, 0.0, a),
    );
    let req = MeshRequest {
        h: 100e-9,
        mesher: MesherRequest::Simple,
        ..MeshRequest::default()
    };
    let (g, rep) = mesh_request(&m.list, &req).unwrap();
    assert_eq!(rep.mesher_used.as_deref(), Some("lattice"));
    let err = volume_error(&g, "si");
    assert!(err < -0.05, "silicon volume off by {err:.4}");
    assert!(
        rep.warnings
            .iter()
            .any(|w| w.contains("region 'si' meshed volume")),
        "{:?}",
        rep.warnings
    );
}
