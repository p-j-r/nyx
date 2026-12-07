// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Adversarial 3D meshing regression suite for `femcore` / `cdt3d`:
//! 1. Pinch contacts (point/edge touching cubes)
//! 2. Balanced `±45°` thin crossed fins across multi-domain interfaces & `2^k`-skewed centroids
//! 3. Mixed-scale `100 nm` features inside `10 mm` unit cell + `periodic::match_vertices_for_eval`
//! 4. 6-decade uniform scale invariance (`1e-9 m` .. `1e-1 m`) with periodic matching
//! 5. `0 ULP` bit-identical determinism across `NYX_THREADS=1` vs `8`
//! 6. Medium PLC meshing benchmark timing sanity check

use femcore::mesh::SimplexMesh;
use femcore::meshing::cdt3d::{
    plc_input_from_tagged_filtered, tetrahedralize_plc, Cdt3dOptions, Cdt3dOutput, PlcInput3,
};
use femcore::meshing::geomdrive::GeomMeshOpts;
use femcore::meshing::request::{mesh_request, MeshRequest};
use femcore::meshing::{mesh_model, MeshPlan};
use femcore::periodic::match_vertices_for_eval;
use femcore::props::Periodic;
use geom::eval::{Evaluated, Tier};
use geom::model::{Axis, Model, TStep};
use geom::select::Selector;
use std::collections::BTreeMap;
use std::time::Instant;

fn rot(axis: Axis, deg: f64, about: [f64; 3]) -> TStep {
    TStep::Rotate {
        axis,
        deg: deg.into(),
        about: [about[0].into(), about[1].into(), about[2].into()],
    }
}

fn signed_tet_vol(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let ad = [d[0] - a[0], d[1] - a[1], d[2] - a[2]];
    let cx = ac[1] * ad[2] - ac[2] * ad[1];
    let cy = ac[2] * ad[0] - ac[0] * ad[2];
    let cz = ac[0] * ad[1] - ac[1] * ad[0];
    (ab[0] * cx + ab[1] * cy + ab[2] * cz) / 6.0
}

fn tri_area(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let cx = ab[1] * ac[2] - ab[2] * ac[1];
    let cy = ab[2] * ac[0] - ab[0] * ac[2];
    let cz = ab[0] * ac[1] - ab[1] * ac[0];
    0.5 * (cx * cx + cy * cy + cz * cz).sqrt()
}

fn signed_tet_to_ref(a: [f64; 3], b: [f64; 3], c: [f64; 3], ref_pt: [f64; 3]) -> f64 {
    let ra = [a[0] - ref_pt[0], a[1] - ref_pt[1], a[2] - ref_pt[2]];
    let rb = [b[0] - ref_pt[0], b[1] - ref_pt[1], b[2] - ref_pt[2]];
    let rc = [c[0] - ref_pt[0], c[1] - ref_pt[1], c[2] - ref_pt[2]];
    let cx = rb[1] * rc[2] - rb[2] * rc[1];
    let cy = rb[2] * rc[0] - rb[0] * rc[2];
    let cz = rb[0] * rc[1] - rb[1] * rc[0];
    (ra[0] * cx + ra[1] * cy + ra[2] * cz) / 6.0
}

fn verify_cdt3d_output(tag: &str, plc_in: &PlcInput3, opts: &Cdt3dOptions) -> Cdt3dOutput {
    let out = tetrahedralize_plc(plc_in, opts)
        .unwrap_or_else(|e| panic!("{tag}: tetrahedralize_plc failed: {e}"));
    assert!(
        !out.tets.is_empty(),
        "{tag}: expected non-empty tetrahedral output"
    );

    // 1. Zero inverted tetrahedra
    let mut mesh_dom_vols: BTreeMap<i32, f64> = BTreeMap::new();
    let mut inverted = 0usize;
    let mut min_vol = f64::INFINITY;
    for (ti, t) in out.tets.iter().enumerate() {
        let vol = signed_tet_vol(
            out.verts[t[0] as usize],
            out.verts[t[1] as usize],
            out.verts[t[2] as usize],
            out.verts[t[3] as usize],
        );
        if !vol.is_finite() || vol <= 0.0 {
            inverted += 1;
        }
        min_vol = min_vol.min(vol);
        *mesh_dom_vols.entry(out.domain_ids[ti]).or_insert(0.0) += vol;
    }
    assert_eq!(
        inverted, 0,
        "{tag}: found {inverted} inverted/degenerate tets (min_vol={min_vol:.3e})"
    );

    // 2. Zero lost PLC facets (every face_id in input preserved with < 1e-12 relative area drift)
    let mut in_face_area: BTreeMap<u32, f64> = BTreeMap::new();
    let mut dom_acc: BTreeMap<i32, ([f64; 3], f64)> = BTreeMap::new();
    for t in &plc_in.tris {
        let p0 = plc_in.verts[t.v[0] as usize];
        let p1 = plc_in.verts[t.v[1] as usize];
        let p2 = plc_in.verts[t.v[2] as usize];
        let a = tri_area(p0, p1, p2);
        *in_face_area.entry(t.face_id).or_insert(0.0) += a;
        if !t.is_sheet {
            let mid = [
                (p0[0] + p1[0] + p2[0]) / 3.0,
                (p0[1] + p1[1] + p2[1]) / 3.0,
                (p0[2] + p1[2] + p2[2]) / 3.0,
            ];
            for dom in t.region_pos.into_iter().chain(t.region_neg) {
                let ent = dom_acc.entry(dom as i32 + 1).or_insert(([0.0; 3], 0.0));
                ent.0[0] += mid[0] * a;
                ent.0[1] += mid[1] * a;
                ent.0[2] += mid[2] * a;
                ent.1 += a;
            }
        }
    }
    let dom_refs: BTreeMap<i32, [f64; 3]> = dom_acc
        .into_iter()
        .map(|(d, (s, w))| {
            let inv = if w > 0.0 { 1.0 / w } else { 0.0 };
            (d, [s[0] * inv, s[1] * inv, s[2] * inv])
        })
        .collect();
    let mut plc_dom_vols: BTreeMap<i32, f64> = BTreeMap::new();
    for t in &plc_in.tris {
        if !t.is_sheet {
            let p0 = plc_in.verts[t.v[0] as usize];
            let p1 = plc_in.verts[t.v[1] as usize];
            let p2 = plc_in.verts[t.v[2] as usize];
            if let Some(rp) = t.region_pos {
                let id = rp as i32 + 1;
                *plc_dom_vols.entry(id).or_insert(0.0) +=
                    signed_tet_to_ref(p0, p1, p2, dom_refs[&id]);
            }
            if let Some(rn) = t.region_neg {
                let id = rn as i32 + 1;
                *plc_dom_vols.entry(id).or_insert(0.0) -=
                    signed_tet_to_ref(p0, p1, p2, dom_refs[&id]);
            }
        }
    }
    let mut out_face_area: BTreeMap<u32, f64> = BTreeMap::new();
    for f in &out.facets {
        let a = tri_area(
            out.verts[f.v[0] as usize],
            out.verts[f.v[1] as usize],
            out.verts[f.v[2] as usize],
        );
        *out_face_area.entry(f.face_id).or_insert(0.0) += a;
    }
    for (&fid, &area_in) in &in_face_area {
        let area_out = out_face_area
            .get(&fid)
            .copied()
            .unwrap_or_else(|| panic!("{tag}: PLC facet {fid} completely lost in CDT output"));
        let rel = (area_out - area_in).abs() / area_in.max(f64::MIN_POSITIVE);
        assert!(
            rel < 1e-12,
            "{tag}: PLC facet {fid} area drift {rel:.3e} >= 1e-12 (in={area_in:.6e}, out={area_out:.6e})"
        );
    }

    // 3. Domain volume conservation < 1e-12 relative drift
    for (&dom_id, &v_plc) in &plc_dom_vols {
        let v_plc_abs = v_plc.abs();
        let v_mesh = mesh_dom_vols
            .get(&dom_id)
            .copied()
            .unwrap_or_else(|| panic!("{tag}: domain {dom_id} missing from tet output"));
        let rel = (v_mesh - v_plc_abs).abs() / v_plc_abs.max(f64::MIN_POSITIVE);
        assert!(
            rel < 1e-12,
            "{tag}: domain {dom_id} volume drift {rel:.3e} >= 1e-12 (mesh={v_mesh:.6e}, plc={v_plc_abs:.6e})"
        );
    }

    let sm = out
        .to_simplex_mesh()
        .unwrap_or_else(|e| panic!("{tag}: to_simplex_mesh failed: {e}"));
    sm.check()
        .unwrap_or_else(|e| panic!("{tag}: SimplexMesh::check failed: {e}"));
    out
}

fn eval_plc_input(tag: &str, m: &Model) -> (Evaluated, PlcInput3) {
    let ev = m
        .eval(Tier::Complex)
        .unwrap_or_else(|e| panic!("{tag}: eval failed: {e}"));
    if let Some(plc) = ev.tagged_plc() {
        plc.watertight_check()
            .unwrap_or_else(|e| panic!("{tag}: watertight_check failed: {e}"));
        let labels = ev.label_map().expect("label_map");
        let skip = vec![false; ev.regions().len()];
        let plc_in =
            plc_input_from_tagged_filtered(plc, &ev, &labels, &[], &BTreeMap::new(), &skip);
        let plc_raw = PlcInput3::from(plc);
        assert_eq!(plc_in.tris.len(), plc_raw.tris.len());
        return (ev, plc_raw);
    }
    // Pure box stack used stack fast-path in `eval`; build explicit `plc3` directly for `cdt3d`.
    let mut cache = geom::scene::Cache::default();
    let ps = geom::scene::build_plc3_scene(&m.list, &mut cache)
        .unwrap_or_else(|e| panic!("{tag}: build_plc3_scene failed: {e}"));
    let cx = geom::plc3::build_prims3(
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
    .unwrap_or_else(|e| panic!("{tag}: build_prims3 failed: {e}"));
    let plc = cx
        .complex3()
        .and_then(|c3| c3.tagged_plc.as_ref())
        .unwrap_or_else(|| panic!("{tag}: missing build_prims3 TaggedPlc"));
    plc.watertight_check()
        .unwrap_or_else(|e| panic!("{tag}: plc3 watertight_check failed: {e}"));
    (ev, PlcInput3::from(plc))
}

#[test]
fn pinch_vertex_and_edge_plcs_mesh_with_zero_inverted_tets_and_facets_preserved() {
    let s = 1e-4;
    let mut m_pt = Model::new_3d();
    let host = m_pt.box_(
        "host",
        (-2.0 * s, -2.0 * s, -2.0 * s),
        (2.0 * s, 2.0 * s, 2.0 * s),
    );
    let q_neg = m_pt.box_("q_neg", (-s, -s, -s), (0.0, 0.0, 0.0));
    let q_pos = m_pt.box_("q_pos", (0.0, 0.0, 0.0), (s, s, s));
    m_pt.overlay(&[("host", host), ("q_neg", q_neg), ("q_pos", q_pos)]);
    let (_, plc_pt) = eval_plc_input("pinch_point", &m_pt);
    verify_cdt3d_output(
        "pinch_point_cdt3d",
        &plc_pt,
        &Cdt3dOptions {
            max_edge_len: Some(0.8 * s),
            ..Cdt3dOptions::default()
        },
    );

    // Non-stack rotated pinch wedges + sheet touching cleanly also exercise `mesh_request` -> `cdt3d` natively
    let mut m_rot_pinch = Model::new_3d();
    let h_rp = m_rot_pinch.box_(
        "host",
        (-2.0 * s, -2.0 * s, -2.0 * s),
        (2.0 * s, 2.0 * s, 2.0 * s),
    );
    let raw_a = m_rot_pinch.box_("raw_a", (-s, -s, -s), (0.0, 0.0, s));
    let raw_b = m_rot_pinch.box_("raw_b", (0.0, 0.0, -s), (s, s, s));
    let p_a = m_rot_pinch.transform("p_a", raw_a, vec![rot(Axis::Y, 15.0, [0.0, 0.0, 0.0])]);
    let p_b = m_rot_pinch.transform("p_b", raw_b, vec![rot(Axis::Y, 15.0, [0.0, 0.0, 0.0])]);
    let pad = m_rot_pinch.rect("pad", (-1.5 * s, -1.5 * s), (-1.1 * s, 1.5 * s));
    m_rot_pinch.sheet("sh_pad", pad, 0.0);
    m_rot_pinch.overlay(&[("host", h_rp), ("p_a", p_a), ("p_b", p_b)]);
    let (g_pt, rep_pt) = mesh_request(
        &m_rot_pinch.list,
        &MeshRequest {
            h: 0.8 * s,
            ..MeshRequest::default()
        },
    )
    .unwrap();
    assert!(
        !rep_pt
            .warnings
            .iter()
            .any(|w| w.contains("cdt3d fallback to lattice mesher")),
        "pinch edge fell back to lattice: {:?}",
        rep_pt.warnings
    );
    assert_eq!(rep_pt.mesher_used.as_deref(), Some("cdt3d"));
    assert!(rep_pt.fallback_reason.is_none());
    assert!(rep_pt.dihedrals.is_some() && rep_pt.angles_2d.is_none());
    g_pt.mesh.check().unwrap();

    let mut m_edge = Model::new_3d();
    let hl = m_edge.box_("host_l", (-2.0 * s, -2.0 * s, -s), (0.0, 2.0 * s, s));
    let hr = m_edge.box_("host_r", (0.0, -2.0 * s, -s), (2.0 * s, 2.0 * s, s));
    let e_a = m_edge.box_("e_a", (-s, -s, -s), (0.0, 0.0, s));
    let e_b = m_edge.box_("e_b", (0.0, 0.0, -s), (s, s, s));
    m_edge.overlay(&[("host_l", hl), ("host_r", hr), ("e_a", e_a), ("e_b", e_b)]);
    let (_, plc_edge) = eval_plc_input("pinch_edge", &m_edge);
    verify_cdt3d_output(
        "pinch_edge_cdt3d",
        &plc_edge,
        &Cdt3dOptions {
            max_edge_len: Some(0.8 * s),
            ..Cdt3dOptions::default()
        },
    );
}

#[test]
fn balanced_pm45_thin_fins_and_skewed_centroids_mesh_via_cdt3d() {
    let mut m_fins = Model::new_3d();
    let sub = m_fins.box_("sub", (-2e-3, -2e-3, -1e-3), (2e-3, 2e-3, 0.0));
    let air = m_fins.box_("air", (-2e-3, -2e-3, 0.0), (2e-3, 2e-3, 1e-3));
    let fin_a_raw = m_fins.box_("fin_a", (-0.8e-3, -0.4e-3, -40e-6), (0.8e-3, 0.4e-3, 40e-6));
    let fin_b_raw = m_fins.box_("fin_b", (-0.4e-3, -0.8e-3, -40e-6), (0.4e-3, 0.8e-3, 40e-6));
    let fin_p = m_fins.transform(
        "fin_p",
        fin_a_raw,
        vec![rot(Axis::Y, 45.0, [0.0, 0.0, 0.0])],
    );
    let fin_m = m_fins.transform(
        "fin_m",
        fin_b_raw,
        vec![rot(Axis::X, -45.0, [0.0, 0.0, 0.0])],
    );
    m_fins.overlay(&[
        ("sub", sub),
        ("air", air),
        ("fin_p", fin_p),
        ("fin_m", fin_m),
    ]);
    let (_, plc_fins) = eval_plc_input("pm45_fins", &m_fins);
    verify_cdt3d_output(
        "pm45_fins_cdt3d",
        &plc_fins,
        &Cdt3dOptions {
            max_edge_len: Some(0.6e-3),
            ..Cdt3dOptions::default()
        },
    );

    // 2^k skewed centroids cluster inside host
    let mut m_sk = Model::new_3d();
    let host = m_sk.box_("host", (-1.0, -1.0, -1.0), (1.0, 1.0, 1.0));
    let mut cluster = Vec::new();
    for k in 0..8u32 {
        let w = 0.5_f64.powi(k as i32 + 4);
        let x0 = -0.92 + (k as f64) * 0.015;
        cluster.push(m_sk.box_(
            &format!("c_{k}"),
            (x0, -0.92, -0.92),
            (x0 + w.min(0.01), -0.92 + w, -0.92 + w),
        ));
    }
    let cl = m_sk.union("cluster", &cluster);
    let far = m_sk.box_("far", (0.55, 0.55, 0.55), (0.85, 0.85, 0.85));
    m_sk.overlay(&[("host", host), ("cluster", cl), ("far", far)]);
    let (_, plc_sk) = eval_plc_input("skewed_bvh", &m_sk);
    verify_cdt3d_output(
        "skewed_bvh_cdt3d",
        &plc_sk,
        &Cdt3dOptions {
            max_edge_len: None,
            ..Cdt3dOptions::default()
        },
    );
}

#[test]
fn mixed_scale_100nm_in_10mm_cdt3d_and_periodic_match() {
    // Part 1: 100 nm gap & bridge inside 10 mm die meshed directly by cdt3d
    let mut m_die = Model::new_3d();
    let die = m_die.box_("die", (-5e-3, -5e-3, -2e-3), (5e-3, 5e-3, 2e-3));
    let pad_a = m_die.box_("pad_a", (-200e-9, -100e-9, 0.0), (-50e-9, 100e-9, 100e-9));
    let pad_b = m_die.box_("pad_b", (50e-9, -100e-9, 0.0), (200e-9, 100e-9, 100e-9));
    let bridge = m_die.box_("bridge", (-120e-9, -50e-9, 100e-9), (120e-9, 50e-9, 180e-9));
    let pads = m_die.union("pads", &[pad_a, pad_b]);
    m_die.overlay(&[("die", die), ("pads", pads), ("bridge", bridge)]);
    let (_, plc_die) = eval_plc_input("mixed_100nm_10mm_die", &m_die);
    verify_cdt3d_output(
        "mixed_100nm_10mm_die_cdt3d",
        &plc_die,
        &Cdt3dOptions {
            max_edge_len: None,
            ..Cdt3dOptions::default()
        },
    );

    // Part 2: 100 nm periodic rib inside a 10 mm unit cell with periodic::match_vertices_for_eval
    let mut m_per = Model::new_3d();
    let host = m_per.box_("host", (0.0, -5e-3, -1e-3), (10e-3, 5e-3, 1e-3));
    let rib = m_per.box_("rib", (0.0, 0.0, 0.0), (10e-3, 100e-9, 100e-9));
    m_per.overlay(&[("host", host), ("rib", rib)]);
    let src = Selector::parse("outer & plane(x = 0)").unwrap();
    let dst = Selector::parse("outer & plane(x = 1.0e-2)").unwrap();
    m_per.periodic("px", src, dst, (10e-3, 0.0, 0.0));

    let g = mesh_model(&m_per.list, &MeshPlan::simple(5e-3)).unwrap();
    assert!(
        !g.warnings
            .iter()
            .any(|w| w.contains("cdt3d fallback to lattice mesher")),
        "mixed-scale periodic cell fell back: {:?}",
        g.warnings
    );
    g.mesh.check().unwrap();
    let per = Periodic {
        source: g.select("outer & plane(x = 0)").unwrap(),
        dest: g.select("outer & plane(x = 1.0e-2)").unwrap(),
        phase: 0.0,
    };
    let matches = match_vertices_for_eval(&g.mesh, &per, &g.eval, &g.labels)
        .expect("100 nm periodic feature in 10 mm cell must match bijectively");
    assert!(matches.map.len() >= 8);
}

#[test]
fn six_decade_uniform_scale_matrix_1e_9_to_1e_1_with_periodic() {
    let run_scale = |s: f64| -> (usize, usize, usize) {
        let mut m = Model::new_3d();
        let host = m.box_("host", (0.0, -s, -0.5 * s), (2.0 * s, 1.0 * s, 0.5 * s));
        let fin_raw = m.box_(
            "fin",
            (0.4 * s, -0.15 * s, -0.25 * s),
            (1.6 * s, 0.15 * s, 0.25 * s),
        );
        let fin = m.transform(
            "fin_r",
            fin_raw,
            vec![rot(Axis::X, 45.0, [1.0 * s, 0.0, 0.0])],
        );
        let core = m.box_(
            "core",
            (0.0, -0.2 * s, -0.2 * s),
            (2.0 * s, 0.2 * s, 0.2 * s),
        );
        let feat = m.union("feat", &[fin, core]);
        m.overlay(&[("host", host), ("feat", feat)]);
        let src = Selector::parse("outer & plane(x = 0)").unwrap();
        let dst = Selector::parse(&format!("outer & plane(x = {:e})", 2.0 * s)).unwrap();
        m.periodic("px", src, dst, (2.0 * s, 0.0, 0.0));

        let tag = format!("scale_cdt3d_{s:.2e}");
        let (_, plc_in) = eval_plc_input(&tag, &m);
        let out = verify_cdt3d_output(
            &tag,
            &plc_in,
            &Cdt3dOptions {
                max_edge_len: Some(1.0 * s),
                ..Cdt3dOptions::default()
            },
        );

        let g = mesh_model(&m.list, &MeshPlan::simple(1.0 * s))
            .unwrap_or_else(|e| panic!("{tag}: mesh_model failed: {e}"));
        assert!(
            !g.warnings
                .iter()
                .any(|w| w.contains("cdt3d fallback to lattice mesher")),
            "{tag}: unexpected lattice fallback: {:?}",
            g.warnings
        );
        g.mesh.check().unwrap();
        let dst_sel = format!("outer & plane(x = {:e})", 2.0 * s);
        let per = Periodic {
            source: g.select("outer & plane(x = 0)").unwrap(),
            dest: g.select(&dst_sel).unwrap(),
            phase: 0.0,
        };
        let pmatch = match_vertices_for_eval(&g.mesh, &per, &g.eval, &g.labels)
            .unwrap_or_else(|e| panic!("{tag}: periodic match failed: {e}"));
        assert!(pmatch.map.len() >= 8);
        (out.verts.len(), out.tets.len(), pmatch.map.len())
    };

    // Decimal decade matrix `1e-9 .. 1e-1` (CDT + periodic matching valid across all 8 decades)
    for &s in &[1e-9_f64, 1e-7, 1e-5, 1e-3, 1e-1] {
        let (nv, nt, nm) = run_scale(s);
        assert!(nv > 0 && nt > 0 && nm >= 8);
    }

    // Power-of-two exact significand scaling across 8 decades (`1e-9` to `0.134 m`): exact count identity!
    let mut ref_pow2: Option<(usize, usize, usize)> = None;
    for k in [0u32, 7, 14, 21, 27] {
        let s = 1e-9_f64 * f64::from(1u32 << k);
        let sig = run_scale(s);
        if let Some(r0) = ref_pow2 {
            assert_eq!(
                sig, r0,
                "power-of-2 scaled mesh counts drifted at 2^{k}: {sig:?} vs {r0:?}"
            );
        } else {
            ref_pow2 = Some(sig);
        }
    }
}

fn cdt3d_determinism_digest() -> u64 {
    let mut m = Model::new_3d();
    let host = m.box_("host", (-2e-4, -2e-4, -1e-4), (2e-4, 2e-4, 1e-4));
    let fin_a = m.box_("fin_a", (-0.8e-4, -12e-6, -0.5e-4), (0.8e-4, 12e-6, 0.5e-4));
    let fin_b = m.transform("fin_b", fin_a, vec![rot(Axis::Y, 45.0, [0.0, 0.0, 0.0])]);
    let cyl = m.cylinder("cyl", (0.7e-4, 0.0, -0.6e-4), 25e-6, 1.2e-4);
    m.overlay(&[("host", host), ("fin", fin_b), ("cyl", cyl)]);

    let g = mesh_model(
        &m.list,
        &MeshPlan {
            opts: GeomMeshOpts {
                curved: true,
                ..GeomMeshOpts::new(35e-6)
            },
            ..MeshPlan::simple(35e-6)
        },
    )
    .unwrap();

    let mut h = 0xcbf2_9ce4_8422_2325_u64;
    let mut mix = |v: u64| {
        h ^= v;
        h = h.wrapping_mul(0x0100_0000_01b3);
    };
    let mesh: &SimplexMesh = &g.mesh;
    mix(mesh.n_points() as u64);
    mix(mesh.n_cells() as u64);
    for &x in &mesh.points {
        mix(x.to_bits());
    }
    for &c in &mesh.cells {
        mix(c as u64);
    }
    for &l in &mesh.cell_labels {
        mix(l as u64);
    }
    for &f in &mesh.facets {
        mix(f as u64);
    }
    for &l in &mesh.facet_labels {
        mix(l as u64);
    }
    for (e, p) in mesh.edge_node_list() {
        mix(e[0] as u64);
        mix(e[1] as u64);
        for &v in &p {
            mix(v.to_bits());
        }
    }
    h
}

#[test]
fn zero_ulp_1_vs_8_threads_cdt3d_determinism() {
    if std::env::var_os("NYX_ADV_MESH3D_DET_CHILD").is_some() {
        let d = cdt3d_determinism_digest();
        println!("ADV_MESH3D_DIGEST={d:016x}");
        return;
    }

    let exe = std::env::current_exe().unwrap();
    let run_with = |nt: &str| -> String {
        let out = std::process::Command::new(&exe)
            .args([
                "--exact",
                "adversarial_mesh3d::zero_ulp_1_vs_8_threads_cdt3d_determinism",
                "--nocapture",
            ])
            .env("NYX_ADV_MESH3D_DET_CHILD", "1")
            .env("NYX_THREADS", nt)
            .output()
            .expect("spawn child test");
        assert!(
            out.status.success(),
            "child NYX_THREADS={nt} failed:\n{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let stdout = String::from_utf8(out.stdout).unwrap();
        stdout
            .lines()
            .find_map(|l| l.strip_prefix("ADV_MESH3D_DIGEST="))
            .unwrap_or_else(|| panic!("missing ADV_MESH3D_DIGEST in:\n{stdout}"))
            .to_string()
    };

    let d1 = run_with("1");
    let d8 = run_with("8");
    assert_eq!(
        d1, d8,
        "0 ULP determinism violated between NYX_THREADS=1 ({d1}) and NYX_THREADS=8 ({d8})"
    );
}

#[test]
fn medium_plc_benchmark_timing_sanity() {
    let mut m = Model::new_3d();
    let host = m.box_("host", (-1.0, -1.0, -0.5), (1.0, 1.0, 0.5));
    let mut fins = Vec::new();
    for i in -1..=1 {
        let r = m.box_(
            &format!("f_{i}"),
            (-0.75, (i as f64) * 0.35 - 0.04, -0.3),
            (0.75, (i as f64) * 0.35 + 0.04, 0.3),
        );
        fins.push(m.transform(
            &format!("fr_{i}"),
            r,
            vec![rot(
                Axis::Y,
                22.5 * (i as f64),
                [0.0, (i as f64) * 0.35, 0.0],
            )],
        ));
    }
    let u = m.union("fins", &fins);
    m.overlay(&[("host", host), ("fins", u)]);

    let (_, plc_in) = eval_plc_input("medium_bench", &m);
    let t0 = Instant::now();
    let out = verify_cdt3d_output(
        "medium_bench_cdt3d",
        &plc_in,
        &Cdt3dOptions {
            max_edge_len: Some(0.18),
            ..Cdt3dOptions::default()
        },
    );
    let dt_s = t0.elapsed().as_secs_f64();
    eprintln!(
        "medium PLC benchmark: {} input tris -> {} vertices, {} tets in {:.3} ms",
        plc_in.tris.len(),
        out.verts.len(),
        out.tets.len(),
        dt_s * 1e3
    );
    assert!(
        out.tets.len() >= 1_000,
        "expected >= 1000 refined tets, got {}",
        out.tets.len()
    );
    if cfg!(not(debug_assertions)) {
        assert!(dt_s < 15.0, "medium PLC cdt3d took too long: {dt_s:.3} s");
    }
}
