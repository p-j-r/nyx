// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Milestone 8 Part 8A verification:
//! Native mixed 3D `Tet + Prism` meshes (including curved mid-edge nodes) flow cleanly through
//! `MeshedModel`, `MeshReport`/`CurvedSummary`, `vvuq_report`, `nyx-ems` cavity eigenfrequency +
//! `wall_loss` / `cavity_metrics`, `nyx-dfs` electrostatics, and `nyx-sms` static elasticity
//! without `.solver_mesh()` panics, while simplex-only algorithms (`fdtd`, `eme`, simplex-only
//! `amr`, adjoint sensitivities) return structured `Error::Unsupported`.

use femcore::mesh::cells::{CellMesh, CellType};
use femcore::meshing::request::{summarise_swept_mesh, CurvedSummary};
use geom::eval::{Evaluator, Tier};
use geom::labels::LabelMap;
use geom::model::{FeatureList, Model};
use nyx_engine::meshing::{MeshedModel, Mesher};
use nyx_engine::{Engine, MeshSettings};
use nyx_physics::{Error, Mesh, Sizing};
use serde_json::{json, Value};
use std::sync::Arc;

const C0: f64 = 299_792_458.0;
const EPS0: f64 = 8.854_187_817e-12;

fn c(e: &mut Engine, cmd: &str, args: Value) -> Value {
    e.call(cmd, &args).unwrap_or_else(|err| panic!("{cmd}({args}) failed: {err}"))
}

fn find_face_label(eval: &geom::eval::Evaluated, labels: &LabelMap, mid: [f64; 3], tol: f64) -> Option<i32> {
    let cx = eval.complex();
    let mut best: Option<(f64, i32)> = None;
    for fi in 0..cx.facet_count() {
        let Some(lab) = labels.label_of_edge(fi as u32) else {
            continue;
        };
        let q = cx.facet_project(fi as u32, mid);
        let d = ((q[0] - mid[0]).powi(2) + (q[1] - mid[1]).powi(2) + (q[2] - mid[2]).powi(2)).sqrt();
        if d <= tol && best.is_none_or(|(bd, _)| d < bd) {
            best = Some((d, lab));
        }
    }
    best.map(|(_, lab)| lab)
}

/// Builds a conformal curved 3D `Tet` (core `z in [0, z_mid]`) + `Prism` (outer shell `z in [z_mid, lz]`)
/// mesh on `[0, lx] x [0, ly] x [0, lz]`, matching `Evaluated` + `LabelMap` domain and boundary labels.
fn build_curved_tet_prism_box(
    dims: [f64; 4],
    counts: [usize; 4],
) -> (FeatureList, Mesh, Arc<geom::eval::Evaluated>, LabelMap) {
    let [lx, ly, z_mid, lz] = dims;
    let [nx, ny, nz_tet, nz_prism] = counts;
    let mut m = Model::new_3d();
    let b_core = m.box_("core_box", (0.0, 0.0, 0.0), (lx, ly, z_mid));
    let b_shell = m.box_("shell_box", (0.0, 0.0, z_mid), (lx, ly, lz));
    m.overlay(&[("core", b_core), ("shell", b_shell)]);

    let ev = Arc::new(Evaluator::new().eval(&m.list, Tier::Complex).expect("eval 3D core+shell"));
    let labels = ev.label_map().expect("label map");
    let core_dom = labels.domain("core").expect("core domain");
    let shell_dom = labels.domain("shell").expect("shell domain");

    let nz = nz_tet + nz_prism;
    let vid = |ix: usize, iy: usize, iz: usize| -> u32 { ((iz * (ny + 1) + iy) * (nx + 1) + ix) as u32 };
    let z_of = |iz: usize| -> f64 {
        if iz <= nz_tet {
            z_mid * (iz as f64) / (nz_tet as f64)
        } else {
            z_mid + (lz - z_mid) * ((iz - nz_tet) as f64) / (nz_prism as f64)
        }
    };

    let mut cm = CellMesh::<3>::new();
    for iz in 0..=nz {
        let z = z_of(iz);
        for iy in 0..=ny {
            let y = ly * (iy as f64) / (ny as f64);
            for ix in 0..=nx {
                let x = lx * (ix as f64) / (nx as f64);
                cm.points.push([x, y, z]);
            }
        }
    }

    const TETS6: [[usize; 4]; 6] = [[0, 1, 2, 6], [0, 1, 6, 5], [0, 4, 5, 6], [0, 2, 3, 6], [0, 3, 7, 6], [0, 4, 6, 7]];
    let orient_tet = |pts: &[[f64; 3]], mut t: [u32; 4]| -> [u32; 4] {
        let (p0, p1, p2, p3) = (pts[t[0] as usize], pts[t[1] as usize], pts[t[2] as usize], pts[t[3] as usize]);
        let u = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
        let v = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
        let w = [p3[0] - p0[0], p3[1] - p0[1], p3[2] - p0[2]];
        let det = u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]);
        if det < 0.0 {
            t.swap(1, 2);
        }
        t
    };

    let face_mid = |pts: &[[f64; 3]], vs: &[u32]| -> [f64; 3] {
        let n = vs.len() as f64;
        let mut s = [0.0; 3];
        for &v in vs {
            let p = pts[v as usize];
            s[0] += p[0] / n;
            s[1] += p[1] / n;
            s[2] += p[2] / n;
        }
        s
    };

    let push_tagged_facet = |cm: &mut CellMesh<3>, vs: &[u32]| {
        let mid = face_mid(&cm.points, vs);
        if let Some(lab) = find_face_label(&ev, &labels, mid, 1.0e-7) {
            cm.push_facet(vs, lab);
        }
    };

    // 1. Interior Tet cells (`iz in 0..nz_tet`)
    for iz in 0..nz_tet {
        for iy in 0..ny {
            for ix in 0..nx {
                let c8 = [
                    vid(ix, iy, iz),
                    vid(ix + 1, iy, iz),
                    vid(ix + 1, iy + 1, iz),
                    vid(ix, iy + 1, iz),
                    vid(ix, iy, iz + 1),
                    vid(ix + 1, iy, iz + 1),
                    vid(ix + 1, iy + 1, iz + 1),
                    vid(ix, iy + 1, iz + 1),
                ];
                for t in &TETS6 {
                    let tet = orient_tet(&cm.points, [c8[t[0]], c8[t[1]], c8[t[2]], c8[t[3]]]);
                    cm.push_cell(CellType::Tet, &tet, core_dom);
                }
                if iz == 0 {
                    push_tagged_facet(&mut cm, &[c8[0], c8[2], c8[1]]);
                    push_tagged_facet(&mut cm, &[c8[0], c8[3], c8[2]]);
                }
                if ix == 0 {
                    push_tagged_facet(&mut cm, &[c8[0], c8[3], c8[7]]);
                    push_tagged_facet(&mut cm, &[c8[0], c8[7], c8[4]]);
                }
                if ix + 1 == nx {
                    push_tagged_facet(&mut cm, &[c8[1], c8[2], c8[6]]);
                    push_tagged_facet(&mut cm, &[c8[1], c8[6], c8[5]]);
                }
                if iy == 0 {
                    push_tagged_facet(&mut cm, &[c8[0], c8[1], c8[5]]);
                    push_tagged_facet(&mut cm, &[c8[0], c8[5], c8[4]]);
                }
                if iy + 1 == ny {
                    push_tagged_facet(&mut cm, &[c8[3], c8[2], c8[6]]);
                    push_tagged_facet(&mut cm, &[c8[3], c8[6], c8[7]]);
                }
            }
        }
    }

    // 2. Conformal Prism outer wall shell (`iz in nz_tet..nz`), sharing the `z = z_mid` tri faces (`[v4, v5, v6]`, `[v4, v6, v7]`)
    for iz in nz_tet..nz {
        for iy in 0..ny {
            for ix in 0..nx {
                let c8 = [
                    vid(ix, iy, iz),
                    vid(ix + 1, iy, iz),
                    vid(ix + 1, iy + 1, iz),
                    vid(ix, iy + 1, iz),
                    vid(ix, iy, iz + 1),
                    vid(ix + 1, iy, iz + 1),
                    vid(ix + 1, iy + 1, iz + 1),
                    vid(ix, iy + 1, iz + 1),
                ];
                // Prism 1 & Prism 2 share diagonal `(0,0)-(1,1)` matching Freudenthal top face diagonal `c8[4]-c8[6]`
                cm.push_cell(CellType::Prism, &[c8[0], c8[1], c8[2], c8[4], c8[5], c8[6]], shell_dom);
                cm.push_cell(CellType::Prism, &[c8[0], c8[2], c8[3], c8[4], c8[6], c8[7]], shell_dom);

                if iz == nz_tet {
                    push_tagged_facet(&mut cm, &[c8[0], c8[1], c8[2]]);
                    push_tagged_facet(&mut cm, &[c8[0], c8[2], c8[3]]);
                }
                if iz + 1 == nz {
                    push_tagged_facet(&mut cm, &[c8[4], c8[5], c8[6]]);
                    push_tagged_facet(&mut cm, &[c8[4], c8[6], c8[7]]);
                }
                if ix == 0 {
                    push_tagged_facet(&mut cm, &[c8[0], c8[3], c8[7], c8[4]]);
                }
                if ix + 1 == nx {
                    push_tagged_facet(&mut cm, &[c8[1], c8[2], c8[6], c8[5]]);
                }
                if iy == 0 {
                    push_tagged_facet(&mut cm, &[c8[0], c8[1], c8[5], c8[4]]);
                }
                if iy + 1 == ny {
                    push_tagged_facet(&mut cm, &[c8[3], c8[2], c8[6], c8[7]]);
                }
            }
        }
    }

    // 3. Add curved quadratic mid-edge nodes on both Tet interior edges and Prism shell edges
    //    (keeping outer boundary box faces flat so analytical PEC cavity & capacitor solutions remain exact).
    let mut curved_edges = Vec::new();
    let add_curved = |out: &mut Vec<([u32; 2], [f64; 3])>, a: u32, b: u32, delta: [f64; 3]| {
        let pa = cm.points[a as usize];
        let pb = cm.points[b as usize];
        out.push((
            [a, b],
            [0.5 * (pa[0] + pb[0]) + delta[0], 0.5 * (pa[1] + pb[1]) + delta[1], 0.5 * (pa[2] + pb[2]) + delta[2]],
        ));
    };
    let ix_mid = nx / 2;
    let iy_mid = ny / 2;
    // Shared edge on `z = z_mid` interface (touches both Tet and Prism)
    add_curved(&mut curved_edges, vid(ix_mid, iy_mid, nz_tet), vid(ix_mid + 1, iy_mid, nz_tet), [0.0, 2.5e-4, 2.0e-4]);
    // Pure Tet interior edge (`iz = nz_tet - 1` -> `iz = nz_tet`)
    add_curved(&mut curved_edges, vid(ix_mid, iy_mid, nz_tet - 1), vid(ix_mid, iy_mid, nz_tet), [2.5e-4, 1.5e-4, 0.0]);
    // Pure Prism interior horizontal edge at `z = z_mid + (lz - z_mid)/nz_prism`
    add_curved(
        &mut curved_edges,
        vid(ix_mid, iy_mid, nz_tet + 1),
        vid(ix_mid + 1, iy_mid, nz_tet + 1),
        [0.0, -2.5e-4, 1.5e-4],
    );
    cm.set_edge_nodes(curved_edges);

    let mesh = Mesh::D3(cm);
    nyx_physics::check_mesh(&mesh).expect("curved Tet+Prism mesh must pass check_mesh");
    (m.list, mesh, ev, labels)
}

struct FixedMixedMesher {
    mesh: Mesh,
    eval: Arc<geom::eval::Evaluated>,
    labels: LabelMap,
}

impl Mesher for FixedMixedMesher {
    fn mesh(
        &self,
        _geometry: &FeatureList,
        _settings: &MeshSettings,
        _sizing: Option<&Sizing>,
    ) -> Result<MeshedModel, Error> {
        MeshedModel::from_exchange(self.mesh.clone(), self.eval.clone(), self.labels.clone(), false)
    }
}

fn scalar_num(res: &nyx_physics::SolveResult, name: &str) -> Option<f64> {
    res.scalars.iter().find_map(|(k, v)| match (k == name, v) {
        (true, nyx_physics::Scalar::Num(x)) => Some(*x),
        _ => None,
    })
}

#[test]
fn curved_tet_prism_mesh_report_ems_cavity_wall_loss_dfs_and_unsupported_simplex_only() {
    let (lx, ly, z_mid, lz) = (0.04, 0.03, 0.01, 0.02);
    let (flist, mesh, eval, labels) = build_curved_tet_prism_box([lx, ly, z_mid, lz], [3, 3, 2, 2]);
    assert!(!mesh.is_pure_simplex(), "fixture must be mixed Tet + Prism");

    // 1. MeshedModel + MeshReport + CurvedSummary never panic on curved Tet + Prism
    let model = MeshedModel::from_exchange(mesh.clone(), eval.clone(), labels.clone(), false).unwrap();
    let solver_err = model.try_solver_mesh().expect_err("try_solver_mesh must refuse mixed Tet+Prism");
    assert!(matches!(solver_err, Error::Unsupported(_)), "expected Error::Unsupported, got {solver_err:?}");

    let md = model.mixed_mesh();
    let cs = CurvedSummary::from_mixed_mesh(&md).expect("CurvedSummary present on curved Tet+Prism");
    assert_eq!(cs.edges, 3);
    assert!(cs.cells > 2, "both Tet and Prism curved cells must be counted, got {}", cs.cells);
    assert!(cs.min_scaled_jacobian > 0.3 && cs.min_scaled_jacobian <= 1.0, "got {}", cs.min_scaled_jacobian);

    let report = summarise_swept_mesh(&mesh, &labels, &eval, true, &[]);
    assert!(report.element_counts.get("tet").copied().unwrap_or(0) > 0);
    assert!(report.element_counts.get("prism").copied().unwrap_or(0) > 0);
    assert_eq!(report.curved, Some(cs));

    // Helper building an Engine wired to our curved Tet+Prism mesher
    let make_engine = || -> Engine {
        let mesher = Arc::new(FixedMixedMesher { mesh: mesh.clone(), eval: eval.clone(), labels: labels.clone() });
        let mut e = Engine::with(nyx_engine::registry(), mesher);
        let proj = json!({
            "active": null,
            "format": 1,
            "title": "CurvedTetPrismM8A",
            "geometry": flist,
            "mesh": { "h": 0.01, "curved": true },
            "physics": []
        });
        c(&mut e, "project_load", json!({ "json": proj.to_string() }));
        c(&mut e, "mesh_build", json!({}));
        e
    };

    // 2. Engine vvuq_report + ems::cavity eigenfrequency + wall_loss + cavity_metrics on curved Tet+Prism
    let mut e_ems = make_engine();
    c(
        &mut e_ems,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": 2,
            "study_params": { "f_search": 6.2e9, "n_modes": 2 }
        }),
    );
    c(
        &mut e_ems,
        "set_material",
        json!({ "physics": "ems", "region": "core", "material": { "eps_r": 1.0, "mu_r": 1.0 } }),
    );
    c(
        &mut e_ems,
        "set_material",
        json!({ "physics": "ems", "region": "shell", "material": { "eps_r": 1.0, "mu_r": 1.0 } }),
    );
    c(&mut e_ems, "solve_run", json!({ "physics": "ems" }));
    let (ems_res, stale) = e_ems.result("ems").unwrap();
    assert!(!stale);
    let f_te110 = 0.5 * C0 * ((1.0 / lx).powi(2) + (1.0 / ly).powi(2)).sqrt(); // 6.2457 GHz
    let got_f = ems_res.solutions[0].value.expect("cavity mode frequency");
    assert!(
        (got_f - f_te110).abs() / f_te110 < 0.01,
        "expected PEC TE110 near {f_te110:.4e} Hz on curved Tet+Prism P2 mesh, got {got_f:.4e}"
    );

    let wl =
        c(&mut e_ems, "analyse", json!({ "physics": "ems", "analysis": "wall_loss", "params": { "r_s_ohm": 0.02 } }));
    assert!(wl["p_total_w"].as_f64().is_some_and(|v| v > 0.0 && v.is_finite()), "{wl}");
    assert!(wl["q_c"].as_f64().is_some_and(|v| v > 0.0 && v.is_finite()), "{wl}");

    let cm_rep = c(
        &mut e_ems,
        "analyse",
        json!({ "physics": "ems", "analysis": "cavity_metrics", "params": { "r_s_ohm": 0.02, "beta": 1.0 } }),
    );
    assert!(cm_rep["g_ohm"].as_f64().is_some_and(|v| v > 0.0 && v.is_finite()), "{cm_rep}");
    assert!((cm_rep["cavity_volume_m3"].as_f64().unwrap() - lx * ly * lz).abs() < 1e-10, "{cm_rep}");
    assert!((cm_rep["wall_area_m2"].as_f64().unwrap() - 2.0 * (lx * ly + lx * lz + ly * lz)).abs() < 1e-8, "{cm_rep}");

    let vvuq = e_ems.vvuq_report(None).expect("vvuq_report on curved Tet+Prism");
    assert!(vvuq.mesh_check.as_ref().is_some_and(|mc| mc.ok), "{vvuq:?}");

    // 3. dfs::electrostatic on curved Tet+Prism
    let mut e_dfs = make_engine();
    c(&mut e_dfs, "add_physics", json!({ "physics": "dfs", "study": "electrostatic", "order": 2 }));
    c(&mut e_dfs, "set_material", json!({ "physics": "dfs", "region": "core", "material": { "eps_r": 4.0 } }));
    c(&mut e_dfs, "set_material", json!({ "physics": "dfs", "region": "shell", "material": { "eps_r": 4.0 } }));
    c(
        &mut e_dfs,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & plane(z = 0)", "kind": "potential", "params": { "value": 0.0 } }),
    );
    c(
        &mut e_dfs,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & plane(z = 0.02)", "kind": "potential", "params": { "value": 1.0 } }),
    );
    c(&mut e_dfs, "solve_run", json!({ "physics": "dfs" }));
    let (dfs_res, _) = e_dfs.result("dfs").unwrap();
    let c_got = scalar_num(dfs_res, "capacitance C = 2 W_e / dV^2 (F; per metre in 2D)").expect("capacitance scalar");
    let c_exact = EPS0 * 4.0 * lx * ly / lz;
    assert!(
        (c_got - c_exact).abs() / c_exact < 1.0e-3,
        "curved Tet+Prism capacitor C={c_got:.6e} vs exact {c_exact:.6e}"
    );

    // 4. sms::static on curved Tet+Prism
    let mut e_sms = make_engine();
    c(&mut e_sms, "add_physics", json!({ "physics": "sms", "study": "static", "order": 1 }));
    c(
        &mut e_sms,
        "set_material",
        json!({ "physics": "sms", "region": "core", "material": { "E": 1.0e11, "nu": 0.25 } }),
    );
    c(
        &mut e_sms,
        "set_material",
        json!({ "physics": "sms", "region": "shell", "material": { "E": 1.0e11, "nu": 0.25 } }),
    );
    c(
        &mut e_sms,
        "add_condition",
        json!({ "physics": "sms", "on": "outer & plane(z = 0)", "kind": "fixed", "params": { "ux": 0.0, "uy": 0.0, "uz": 0.0 } }),
    );
    c(
        &mut e_sms,
        "add_condition",
        json!({ "physics": "sms", "on": "outer & plane(z = 0.02)", "kind": "load", "params": { "traction": [0.0, 0.0, 1.0e6] } }),
    );
    c(&mut e_sms, "solve_run", json!({ "physics": "sms" }));
    let (sms_res, _) = e_sms.result("sms").unwrap();
    assert!(sms_res.dofs > 0);

    // 5. Simplex-only algorithms return structured Error::Unsupported on Tet+Prism (never panic)
    let mut e_fdtd = make_engine();
    c(
        &mut e_fdtd,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "fdtd",
            "order": 1,
            "study_params": {
                "wavelength_min": 0.03,
                "run_time": 1.0e-10,
                "max_steps": 4
            }
        }),
    );
    c(&mut e_fdtd, "set_material", json!({ "physics": "ems", "region": "core", "material": { "eps_r": 1.0 } }));
    c(&mut e_fdtd, "set_material", json!({ "physics": "ems", "region": "shell", "material": { "eps_r": 1.0 } }));
    let err_fdtd = e_fdtd.solve_now(Some(vec!["ems".into()])).expect_err("FDTD must refuse Tet+Prism");
    assert!(matches!(err_fdtd, Error::Unsupported(_)), "expected Error::Unsupported for FDTD, got {err_fdtd:?}");

    let mut e_eme = make_engine();
    c(
        &mut e_eme,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "eme",
            "order": 1,
            "study_params": {
                "freq": 10.0e9,
                "n_modes": 1,
                "n_target": 1.0
            }
        }),
    );
    c(&mut e_eme, "set_material", json!({ "physics": "ems", "region": "core", "material": { "eps_r": 1.0 } }));
    c(&mut e_eme, "set_material", json!({ "physics": "ems", "region": "shell", "material": { "eps_r": 1.0 } }));
    let err_eme = e_eme.solve_now(Some(vec!["ems".into()])).expect_err("EME must refuse Tet+Prism");
    assert!(matches!(err_eme, Error::Unsupported(_)), "expected Error::Unsupported for EME, got {err_eme:?}");

    // Simplex-only AMR (`adapt_passes > 1`) across ems, dfs, sms
    c(&mut e_ems, "set_mesh", json!({ "adapt_passes": 2 }));
    let err_ems_amr = e_ems.solve_now(Some(vec!["ems".into()])).expect_err("EMS cavity AMR must refuse Tet+Prism");
    assert!(
        matches!(err_ems_amr, Error::Unsupported(_)),
        "expected Error::Unsupported for EMS AMR, got {err_ems_amr:?}"
    );

    c(
        &mut e_dfs,
        "set_study",
        json!({ "physics": "dfs", "kind": "electrostatic", "order": 1, "params": { "adapt_passes": 2 } }),
    );
    let err_dfs_amr = e_dfs.solve_now(Some(vec!["dfs".into()])).expect_err("DFS AMR must refuse Tet+Prism");
    assert!(
        matches!(err_dfs_amr, Error::Unsupported(_)),
        "expected Error::Unsupported for DFS AMR, got {err_dfs_amr:?}"
    );

    c(&mut e_sms, "set_mesh", json!({ "adapt_passes": 2 }));
    let err_sms_amr = e_sms.solve_now(Some(vec!["sms".into()])).expect_err("SMS 3D AMR must refuse Tet+Prism");
    assert!(
        matches!(err_sms_amr, Error::Unsupported(_)),
        "expected Error::Unsupported for SMS AMR, got {err_sms_amr:?}"
    );

    // Adjoint sensitivity on mixed Tet+Prism returns Error::Unsupported cleanly
    let reg = nyx_engine::registry();
    let p_ems = reg.get("ems").unwrap();
    let spec_ems = e_ems.project().spec("ems").unwrap();
    let mut ctx_ems = nyx_physics::Ctx::new(&model);
    let req_ems = nyx_physics::SensitivityRequest::new(
        nyx_physics::SensitivityObjective::Eigenfrequency { mode: 0, target_hz: None, scale_hz: None },
        vec![nyx_physics::DesignParam::MaterialScalar {
            region: "core".into(),
            property: "eps_r".into(),
            min: None,
            max: None,
        }],
    );
    let err_sens =
        p_ems.sensitivity(&mesh, spec_ems, &mut ctx_ems, &req_ems).expect_err("sensitivity must refuse Tet+Prism");
    assert!(
        matches!(err_sens, Error::Unsupported(_)),
        "expected Error::Unsupported for EMS sensitivity, got {err_sens:?}"
    );

    let p_dfs = reg.get("dfs").unwrap();
    let spec_dfs = e_dfs.project().spec("dfs").unwrap();
    let mut ctx_dfs = nyx_physics::Ctx::new(&model);
    let req_dfs = nyx_physics::SensitivityRequest::new(
        nyx_physics::SensitivityObjective::Compliance { target: None },
        vec![nyx_physics::DesignParam::MaterialScalar {
            region: "core".into(),
            property: "eps_r".into(),
            min: None,
            max: None,
        }],
    );
    let err_dfs_sens =
        p_dfs.sensitivity(&mesh, spec_dfs, &mut ctx_dfs, &req_dfs).expect_err("DFS sensitivity must refuse Tet+Prism");
    assert!(
        matches!(err_dfs_sens, Error::Unsupported(_)),
        "expected Error::Unsupported for DFS sensitivity, got {err_dfs_sens:?}"
    );

    let p_sms = reg.get("sms").unwrap();
    let spec_sms = e_sms.project().spec("sms").unwrap();
    let mut ctx_sms = nyx_physics::Ctx::new(&model);
    let req_sms = nyx_physics::SensitivityRequest::new(
        nyx_physics::SensitivityObjective::Compliance { target: None },
        vec![nyx_physics::DesignParam::MaterialScalar {
            region: "core".into(),
            property: "E".into(),
            min: None,
            max: None,
        }],
    );
    let err_sms_sens =
        p_sms.sensitivity(&mesh, spec_sms, &mut ctx_sms, &req_sms).expect_err("SMS sensitivity must refuse Tet+Prism");
    assert!(
        matches!(err_sms_sens, Error::Unsupported(_)),
        "expected Error::Unsupported for SMS sensitivity, got {err_sms_sens:?}"
    );
}

#[test]
fn swept_3d_curved_structured_pml_mesh_report_does_not_panic() {
    // Exercises `FemcoreMesher` -> `build_swept_3d_report` (`meshing.rs:1208`) on a curved 3D swept
    // mesh with structured PML (`Tet + Prism + Hex` with curved `edge_nodes`).
    let mut e = Engine::new();
    c(&mut e, "project_new", json!({ "title": "CurvedSweptPml3D", "dim": 3, "h": 0.45e-3 }));
    c(&mut e, "add_cylinder", json!({ "name": "core", "base": [0.0, 0.0, 0.0], "r": 0.6e-3, "h": 0.8e-3 }));
    c(&mut e, "add_box", json!({ "name": "clad", "min": [-1.2e-3, -1.2e-3, 0.0], "max": [1.2e-3, 1.2e-3, 0.8e-3] }));
    c(
        &mut e,
        "add_box",
        json!({ "name": "phys_win", "min": [-0.9e-3, -0.9e-3, 0.0], "max": [0.9e-3, 0.9e-3, 0.8e-3] }),
    );
    c(
        &mut e,
        "add_overlay",
        json!({
            "regions": [
                { "name": "air", "input": "clad" },
                { "name": "rod", "input": "core" }
            ]
        }),
    );
    c(
        &mut e,
        "add_absorbing_layer",
        json!({
            "name": "pml",
            "window": "phys_win",
            "mode": "Inward",
            "sides": ["XMin", "XMax", "YMin", "YMax"],
            "thickness": 0.3e-3,
            "layers": 2.0,
            "grading": 1.0,
            "regions": ["air"]
        }),
    );
    c(
        &mut e,
        "set_mesh",
        json!({
            "h": 0.45e-3,
            "curved": true,
            "pml_mode": "structured",
            "sweep_axis": "z",
            "sweep": [{ "thickness": 0.8e-3, "n": 2 }]
        }),
    );
    c(&mut e, "mesh_build", json!({}));
    let model = e.model().unwrap();
    assert!(!model.mesh().is_pure_simplex(), "expected Prism/Hex structured PML cells");
    let err = model.try_solver_mesh().expect_err("try_solver_mesh must refuse mixed swept PML mesh");
    assert!(matches!(err, Error::Unsupported(_)));
    let rep = model.report().expect("MeshReport present on swept 3D model");
    assert!(rep.curved.is_some(), "CurvedSummary must be computed without panicking: {rep:?}");
}
