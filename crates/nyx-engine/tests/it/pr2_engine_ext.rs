// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Integration tests for Wave 2 PR 2 `nyx-engine` + `nyx-physics` features and fixes:
//! - Registered Wave 1 analyses (`transmission_line(vacuum_solve=true)`, `wall_loss`, `cavity_metrics`, `dissipation`,
//!   standalone tabulated/Touchstone `network`).
//! - `O1-5`: Auto degree-6 / degree-8 quadrature on 2D `Tri` and 1D edges (eliminating false P2 `revolution: true`
//!   warnings while keeping 3D degree-4 behavior unchanged).
//! - `O3-3` + `O3-4`: `extremum` with `boundary` / `side` and real-nonnegative `sqrt(abs2(...))`.
//! - `O2-5`: `probe(average: true)` across discontinuous cell interfaces.
//! - `G7-4` + `G8-2`: `driven_sparams` command and comma-containing Floquet port names.
//! - `H6-1`: `pml` / `infinite_element` bounds auto-fill and auto-sync on `update_feature`.
//! - `FR-S4-1` + `O4-2`: `circuit` `resistor`/`port` branches & sweep axes, and `sms` `load` `traction` formula validation.

use nyx_engine::{Engine, FemcoreMesher};
use nyx_physics::{
    BcDesc, BcSpec, CellField, Ctx, Dims, DrivenPortData, Error, Field, FieldDesc, FieldLink, MaterialAssign, Mesh,
    ParamDesc, Physics, ProblemSpec, PropDesc, Registry, Scalar, Sizing, Solution, SolveResult, StudyDesc,
};
use serde_json::{json, Value};
use std::f64::consts::PI;
use std::sync::Arc;

fn cmd(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command '{name}' with args {args} failed: {err}"))
}

// ---------------------------------------------------------------------------
// Standalone polynomial + Floquet mock physics for exact closed-form tests
// ---------------------------------------------------------------------------

struct Pr2MockPoly;

fn poly_vals(x: f64, y: f64, z: f64) -> (f64, [f64; 2], [f64; 2], [f64; 2]) {
    // Degree-2 scalar p and degree-2 complex vector (Ex, Ey, Ez) exact in P2 Lagrange space.
    let p = 1.0 + x + 2.0 * z + 0.5 * x * x + 0.75 * z * z - 0.25 * y;
    let ex = [0.5 + x * z, 0.25 * x * x];
    let ey = [1.0 + x + z + 0.5 * y, 0.5 * z];
    let ez = [0.3 + z * z, 0.4 * x];
    (p, ex, ey, ez)
}

impl Physics for Pr2MockPoly {
    fn id(&self) -> &'static str {
        "ppm"
    }
    fn name(&self) -> &'static str {
        "PR2 Mock Polynomial"
    }
    fn studies(&self) -> Vec<StudyDesc> {
        vec![StudyDesc { kind: "poly".into(), name: "Poly".into(), doc: "".into(), dims: Dims::Both, params: vec![] }]
    }
    fn bc_kinds(&self) -> Vec<BcDesc> {
        vec![]
    }
    fn properties(&self) -> Vec<PropDesc> {
        vec![]
    }
    fn params(&self) -> Vec<ParamDesc> {
        vec![]
    }
    fn fields(&self, _study: &str) -> Vec<FieldDesc> {
        vec![FieldDesc::new("T", "1", &[], "")]
    }
    fn exports(&self) -> Vec<FieldLink> {
        vec![]
    }
    fn imports(&self) -> Vec<FieldLink> {
        vec![]
    }
    fn validate(&self, _s: &ProblemSpec, _m: &Mesh) -> Result<(), Error> {
        Ok(())
    }
    fn sizing(&self, _s: &ProblemSpec, _lib: Option<&Arc<femcore::material::Library>>) -> Sizing {
        Sizing::default()
    }
    fn solve(&self, mesh: &Mesh, spec: &ProblemSpec, _ctx: &mut Ctx) -> Result<SolveResult, Error> {
        let sm = mesh.discretise().map_err(Error::Invalid)?;
        let dim = sm.dim;
        let order = spec.order as usize;
        let nloc = sm.nloc(order);

        let local_coord = |c: usize, a: usize| -> [f64; 3] {
            let v = sm.cell(c);
            let to3 = |p: &[f64]| if dim == 2 { [p[0], 0.0, p[1]] } else { [p[0], p[1], p[2]] };
            if a <= dim {
                return to3(sm.point(v[a] as usize));
            }
            let mut k = dim + 1;
            for i in 0..=dim {
                for j in i + 1..=dim {
                    if k == a {
                        let pa = to3(sm.point(v[i] as usize));
                        let pb = to3(sm.point(v[j] as usize));
                        return [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1]), 0.5 * (pa[2] + pb[2])];
                    }
                    k += 1;
                }
            }
            unreachable!()
        };

        let n_cells = sm.n_cells();
        let (mut p_re, mut q_re, mut disc_re) = (vec![], vec![], vec![]);
        let (mut ex_re, mut ex_im, mut ey_re, mut ey_im, mut ez_re, mut ez_im) =
            (vec![], vec![], vec![], vec![], vec![], vec![]);
        let mut cell_doms = Vec::with_capacity(n_cells);
        for c in 0..n_cells {
            // Domain label on cells gives crisp jump across region interface (`x = 1.0`).
            let cx = {
                let v = sm.cell(c);
                (0..=dim).map(|k| sm.point(v[k] as usize)[0]).sum::<f64>() / ((dim + 1) as f64)
            };
            cell_doms.push(cx);
            for a in 0..nloc {
                let [x, y, z] = local_coord(c, a);
                let (pv, ex, ey, ez) = poly_vals(x, y, z);
                // Function whose boundary peak on z = 0 (`(1.0, 0.0)`) differs cleanly from volume interior peak
                // `(1.0, 0.5)`: `peak_fn = (1.0 - (z - 0.5)^2) * (1.0 + 0.5 * x) + 2.0 * x * (1.0 - x)`? Better:
                // on `[0, 2] x [0, 1]`, `1.0 + 4.0 * x * (2.0 - x) - 3.0 * z` has max at `(1, 0)` on z=0 (=5.0),
                // and let `bpeak = (1.0 + 4.0 * x * (2.0 - x)) * (0.25 + z)` wait - if max is at z=1, boundary z=0
                // still finds interior peak `x=1` (=1.25) instead of endpoints `x=0` or `x=2` (=0.25)!
                let bpeak = (1.0 + 4.0 * x * (2.0 - x)) * (0.25 + z);
                p_re.push(pv);
                q_re.push(bpeak);
                disc_re.push(if cx < 1.0 { 2.0 } else { 6.0 });
                ex_re.push(ex[0]);
                ex_im.push(ex[1]);
                ey_re.push(ey[0]);
                ey_im.push(ey[1]);
                ez_re.push(ez[0]);
                ez_im.push(ez[1]);
            }
        }

        let cf = |name: &str, re: Vec<f64>, im: Vec<f64>| CellField {
            name: name.into(),
            unit: "1".into(),
            nloc,
            re,
            im,
            sample_order: None,
        };
        let mut t: Vec<f64> = (0..sm.n_points())
            .map(|i| {
                let p = sm.point(i);
                let (x, y, z) = if dim == 2 { (p[0], 0.0, p[1]) } else { (p[0], p[1], p[2]) };
                poly_vals(x, y, z).0
            })
            .collect();
        if order == 2 {
            for &(a, b) in sm.edges() {
                let pa = sm.point(a as usize);
                let pb = sm.point(b as usize);
                let (x, y, z) = if dim == 2 {
                    (0.5 * (pa[0] + pb[0]), 0.0, 0.5 * (pa[1] + pb[1]))
                } else {
                    (0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1]), 0.5 * (pa[2] + pb[2]))
                };
                t.push(poly_vals(x, y, z).0);
            }
        }
        t.truncate(sm.n_dofs(order));

        Ok(SolveResult {
            physics: "ppm".into(),
            study: "poly".into(),
            order: spec.order,
            dim: dim as u8,
            dofs: sm.n_dofs(order),
            seconds: 0.0,
            solutions: vec![Solution {
                label: "only".into(),
                fields: vec![Field::scalar("T", "1", t)],
                value: Some(1.0),
                cell_fields: vec![
                    cf("p", p_re, vec![]),
                    cf("bpeak", q_re, vec![]),
                    cf("jump", disc_re, vec![]),
                    cf("Ex", ex_re, ex_im),
                    cf("Ey", ey_re, ey_im),
                    cf("Ez", ez_re, ez_im),
                ],
                ..Default::default()
            }],
            scalars: vec![],
            log: vec![],
            ..Default::default()
        })
    }
}

struct MockFloquetDriven;

impl Physics for MockFloquetDriven {
    fn id(&self) -> &'static str {
        "ems"
    }
    fn name(&self) -> &'static str {
        "Mock Driven Floquet"
    }
    fn studies(&self) -> Vec<StudyDesc> {
        vec![StudyDesc {
            kind: "driven".into(),
            name: "Driven".into(),
            doc: "".into(),
            dims: Dims::Two,
            params: vec![],
        }]
    }
    fn bc_kinds(&self) -> Vec<BcDesc> {
        vec![]
    }
    fn properties(&self) -> Vec<PropDesc> {
        vec![]
    }
    fn params(&self) -> Vec<ParamDesc> {
        vec![]
    }
    fn fields(&self, _study: &str) -> Vec<FieldDesc> {
        vec![FieldDesc::new("Ex", "V/m", &[], "")]
    }
    fn exports(&self) -> Vec<FieldLink> {
        vec![]
    }
    fn imports(&self) -> Vec<FieldLink> {
        vec![]
    }
    fn validate(&self, _s: &ProblemSpec, _m: &Mesh) -> Result<(), Error> {
        Ok(())
    }
    fn sizing(&self, _s: &ProblemSpec, _lib: Option<&Arc<femcore::material::Library>>) -> Sizing {
        Sizing::default()
    }
    fn solve(&self, mesh: &Mesh, spec: &ProblemSpec, _ctx: &mut Ctx) -> Result<SolveResult, Error> {
        let ports = vec![
            "top:(0,0)TE".to_string(),
            "bot:(0,0)TE".to_string(),
            "top:(-1,0)TE".to_string(),
            "bot:(-1,0)TE".to_string(),
        ];
        // Unitary column 0 & column 1 scattering at two frequencies:
        // f0 incident on port 0 ("top:(0,0)TE"): R = |0.3+0.1j|^2 + |0.2|^2 = 0.14, T = |0.8j|^2 + |0.469041575982343|^2 = 0.86 (sum=1.0).
        // f1 incident on port 0: R = 0.25 + 0.05 = 0.30, T = 0.50 + 0.20 = 0.70 (sum=1.0).
        let f0_col0 = [[0.3, 0.1], [0.0, 0.8], [0.2, 0.0], [(0.22_f64).sqrt(), 0.0]];
        let f1_col0 = [[0.5, 0.0], [(0.5_f64).sqrt(), 0.0], [(0.05_f64).sqrt(), 0.0], [(0.20_f64).sqrt(), 0.0]];
        let make_mat = |col0: [[f64; 2]; 4]| -> Vec<Vec<[f64; 2]>> {
            let mut m = vec![vec![[0.0, 0.0]; 4]; 4];
            for r in 0..4 {
                m[r][0] = col0[r];
                m[r][1] = [0.25, 0.0];
            }
            m
        };
        let pd = DrivenPortData {
            freqs_hz: vec![200.0e12, 220.0e12],
            ports: ports.clone(),
            z0_ohm: vec![vec![[377.0, 0.0]; 4]; 2],
            s_matrix: vec![make_mat(f0_col0), make_mat(f1_col0)],
            z_matrix: vec![],
            y_matrix: vec![],
            hdm_solves: 2,
            rom_dim: 0,
            anchor_freqs_hz: vec![200.0e12, 220.0e12],
            max_residual: 0.0,
        };
        let diff_channels = json!({
            "ports": [{ "name": "top" }, { "name": "bot" }],
            "channels": [
                { "index": 0, "name": "top:(0,0)TE", "port": "top" },
                { "index": 1, "name": "bot:(0,0)TE", "port": "bot" },
                { "index": 2, "name": "top:(-1,0)TE", "port": "top" },
                { "index": 3, "name": "bot:(-1,0)TE", "port": "bot" },
            ]
        });
        Ok(SolveResult {
            physics: "ems".into(),
            study: spec.study.kind.clone(),
            order: spec.order,
            dim: mesh.dim() as u8,
            dofs: mesh.n_points(),
            seconds: 0.001,
            solutions: vec![Solution {
                label: "f0".into(),
                fields: vec![Field::scalar("Ex", "V/m", vec![1.0; mesh.n_points()])],
                value: Some(200.0e12),
                ..Default::default()
            }],
            scalars: vec![pd.scalar(), ("diffraction_channels".into(), Scalar::Text(diff_channels.to_string()))],
            ..Default::default()
        })
    }
}

fn gl_integral_2d(deg: usize, mut f: impl FnMut(f64, f64) -> f64) -> f64 {
    let q = femcore::fem::facet_rule_degree(1, deg.max(9));
    let w_sum: f64 = q.w.iter().sum();
    assert!((w_sum - 1.0).abs() < 1e-12, "expected [0,1] edge rule weights summing to 1.0, got {w_sum}");
    let mut sum = 0.0;
    for (la, &wi) in q.lam.iter().zip(&q.w) {
        for (lb, &wj) in q.lam.iter().zip(&q.w) {
            sum += wi * wj * f(la[1], lb[1]);
        }
    }
    sum
}

// ---------------------------------------------------------------------------
// 1. Wave 1 analyses registered + transmission_line(vacuum_solve = true)
// ---------------------------------------------------------------------------

#[test]
fn pr2_transmission_line_vacuum_solve_closed_form() {
    let mut e = Engine::new();
    let w = 1.0e-3_f64;
    let d = 0.2e-3_f64;
    let eps_r = 4.0_f64;

    cmd(&mut e, "project_new", json!({ "title": "PR2 TLine", "dim": 2, "h": 0.08e-3, "ephemeral": true }));
    cmd(&mut e, "add_rect", json!({ "name": "sub", "min": [0.0, 0.0], "max": [w, d] }));
    cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "diel", "input": "sub" }] }));
    cmd(&mut e, "add_physics", json!({ "physics": "dfs", "study": "electrostatic", "order": 2 }));
    cmd(&mut e, "set_material", json!({ "physics": "dfs", "region": "diel", "material": { "eps_r": eps_r } }));
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & plane(z = 0)", "kind": "ground", "params": {} }),
    );
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & plane(z = 0.2e-3)", "kind": "terminal", "params": { "name": "sig" } }),
    );
    cmd(&mut e, "solve_run", json!({}));

    let listed = cmd(&mut e, "list_analyses", json!({}));
    let ids: Vec<String> =
        listed.as_array().unwrap().iter().filter_map(|x| x["analysis"].as_str().map(String::from)).collect();
    for expected in ["transmission_line", "wall_loss", "cavity_metrics", "dissipation"] {
        assert!(ids.iter().any(|s| s == expected), "missing '{expected}' in list_analyses: {ids:?}");
    }

    let rep = cmd(
        &mut e,
        "analyse",
        json!({
            "analysis": "transmission_line",
            "physics": "dfs",
            "params": { "vacuum_solve": true, "dv_v": 1.0 }
        }),
    );

    let eps0 = 8.854_187_812_8e-12_f64;
    let c0_exact = eps0 * w / d;
    let c_exact = eps_r * c0_exact;
    let c0_phys = 299_792_458.0_f64;
    let z0_exact = 1.0 / (c0_phys * (c_exact * c0_exact).sqrt());
    let vp_exact = c0_phys / eps_r.sqrt();

    let c_got = rep["c_per_m"].as_f64().unwrap();
    let c0_got = rep["c0_per_m"].as_f64().unwrap();
    let eps_got = rep["eps_eff"].as_f64().unwrap();
    let z0_got = rep["z0_ohm"].as_f64().unwrap();
    let vp_got = rep["v_phase_m_s"].as_f64().unwrap();

    assert!((eps_got - eps_r).abs() / eps_r < 1e-4, "eps_eff got {eps_got} vs {eps_r}");
    assert!((c0_got - c0_exact).abs() / c0_exact < 1e-3, "c0 got {c0_got} vs {c0_exact}");
    assert!((c_got - c_exact).abs() / c_exact < 1e-3, "c got {c_got} vs {c_exact}");
    assert!((z0_got - z0_exact).abs() / z0_exact < 1e-3, "z0 got {z0_got} vs {z0_exact}");
    assert!((vp_got - vp_exact).abs() / vp_exact < 1e-4, "vp got {vp_got} vs {vp_exact}");
}

// ---------------------------------------------------------------------------
// 2. Wall loss & cavity metrics (3D PEC box TE101 closed form + boundary names)
// ---------------------------------------------------------------------------

#[test]
fn pr2_wall_loss_and_cavity_metrics_closed_form() {
    let mut e = Engine::new();
    // Choose a > d > b so TE101 (m=1, n=0, p=1) is strictly the fundamental lowest-frequency mode.
    let (a, b, d) = (0.030_f64, 0.015_f64, 0.025_f64);
    let r_s = 0.02_f64;

    cmd(&mut e, "project_new", json!({ "title": "PR2 Cavity", "dim": 3, "h": 0.005, "ephemeral": true }));
    cmd(&mut e, "add_box", json!({ "name": "cav", "min": [0.0, 0.0, 0.0], "max": [a, b, d] }));
    cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "vac", "input": "cav" }] }));
    cmd(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": 2,
            "study_params": { "f_search": 7.5e9, "f_min": 3.0e9, "n_modes": 2 }
        }),
    );
    cmd(&mut e, "set_material", json!({ "physics": "ems", "region": "vac", "material": { "eps_r": 1.0 } }));
    cmd(&mut e, "add_condition", json!({ "physics": "ems", "on": "outer", "kind": "pec", "params": {} }));
    cmd(&mut e, "solve_run", json!({}));

    let wl = cmd(
        &mut e,
        "analyse",
        json!({ "analysis": "wall_loss", "physics": "ems", "params": { "r_s_ohm": r_s, "solution": 0 } }),
    );
    let cm = cmd(
        &mut e,
        "analyse",
        json!({ "analysis": "cavity_metrics", "physics": "ems", "params": { "r_s_ohm": r_s, "solution": 0 } }),
    );

    let mu0 = 4.0e-7 * PI;
    let eps0 = 8.854_187_812_8e-12_f64;
    let eta0 = (mu0 / eps0).sqrt();
    let f101_exact = 0.5 * 299_792_458.0 * (a.powi(-2) + d.powi(-2)).sqrt();
    let g101_exact = PI * eta0 * b * (a * a + d * d).powf(1.5)
        / (2.0 * (2.0 * a.powi(3) * b + 2.0 * b * d.powi(3) + a * d * (a * a + d * d)));

    let f_got = wl["freq_hz"].as_f64().unwrap();
    let q_c_got = wl["q_c"].as_f64().unwrap();
    let g_wl = wl["g_ohm"].as_f64().unwrap();
    let g_cm = cm["g_ohm"].as_f64().unwrap();
    let q0_cm = cm["q0"].as_f64().unwrap();

    assert!((f_got - f101_exact).abs() / f101_exact < 0.005, "TE101 freq {f_got} vs {f101_exact}");
    assert!((g_wl - g101_exact).abs() / g101_exact < 0.02, "wall_loss G {g_wl} vs {g101_exact}");
    assert!((g_cm - g_wl).abs() / g_wl < 1e-6, "cavity_metrics G {g_cm} vs wall_loss G {g_wl}");
    assert!((q_c_got * r_s - g_wl).abs() / g_wl < 1e-10);
    assert!((q0_cm - q_c_got).abs() / q_c_got < 1e-10);

    let boundaries = wl["boundaries"].as_array().unwrap();
    assert!(!boundaries.is_empty(), "expected per-boundary breakdown: {wl}");
    assert!(
        boundaries.iter().any(|row| row["name"].as_str().is_some_and(|n| n.starts_with("cav."))),
        "expected resolved boundary names on wall_loss report: {boundaries:?}"
    );
}

// ---------------------------------------------------------------------------
// 3. Structural dissipation analysis (forward domain names & materials)
// ---------------------------------------------------------------------------

#[test]
fn pr2_dissipation_structural_loss_closed_form() {
    let mut e = Engine::new();
    let (l, h) = (1.0_f64, 0.2_f64);
    let (youngs, nu, rho) = (100.0e9_f64, 0.0_f64, 2500.0_f64);
    let sigma0 = 1.0e6_f64;

    cmd(&mut e, "project_new", json!({ "title": "PR2 Dissipation", "dim": 2, "h": 0.1, "ephemeral": true }));
    cmd(&mut e, "add_rect", json!({ "name": "bar_r", "min": [0.0, 0.0], "max": [l, h] }));
    cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "bar", "input": "bar_r" }] }));
    cmd(&mut e, "add_physics", json!({ "physics": "sms", "study": "static", "order": 2 }));
    cmd(
        &mut e,
        "set_material",
        json!({ "physics": "sms", "region": "bar", "material": { "E": youngs, "nu": nu, "rho": rho } }),
    );
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "sms", "on": "bar_r.left", "kind": "fixed", "params": { "ux": 0.0 } }),
    );
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "sms", "on": "bar_r.bottom", "kind": "fixed", "params": { "uz": 0.0 } }),
    );
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "sms", "on": "bar_r.right", "kind": "load", "params": { "traction": [sigma0, 0.0, 0.0] } }),
    );
    cmd(&mut e, "solve_run", json!({}));

    let rep = cmd(
        &mut e,
        "analyse",
        json!({
            "analysis": "dissipation",
            "physics": "sms",
            "params": {
                "domains": { "bar": { "loss_angle": 2.5e-4 } },
                "plane": "stress",
                "thickness_m": 1.0,
                "freq_hz": 100.0
            }
        }),
    );

    let u_exact = 0.5 * sigma0 * sigma0 / youngs * l * h * 1.0;
    assert!((rep["u_el_J"].as_f64().unwrap() - u_exact).abs() / u_exact < 1e-4, "{rep}");
    assert!((rep["phi_eff"].as_f64().unwrap() - 2.5e-4).abs() < 1e-12, "{rep}");
    assert!((rep["q_mech"].as_f64().unwrap() - 4000.0).abs() / 4000.0 < 1e-8, "{rep}");
    assert_eq!(rep["domains"][0]["name"], json!("bar"));
}

// ---------------------------------------------------------------------------
// 4. Standalone tabulated & Touchstone network analysis without FEM solve
// ---------------------------------------------------------------------------

#[test]
fn pr2_network_tabulated_without_fem_result() {
    let mut e = Engine::new();
    // 1-port parallel RLC tank with f0 = 5 GHz, R = 10 kOhm, C = 100 fF -> Y(w) = 1/R + j*(w*C - 1/(w*L)).
    let f0 = 5.0e9_f64;
    let w0 = 2.0 * PI * f0;
    let c_f = 100.0e-15_f64;
    let l_h = 1.0 / (w0 * w0 * c_f);
    let r_ohm = 10.0e3_f64;

    let freqs: Vec<f64> = (0..121).map(|i| 4.5e9 + (i as f64) * 1.0e9 / 120.0).collect();
    let mut y_re = Vec::with_capacity(freqs.len());
    let mut y_im = Vec::with_capacity(freqs.len());
    let mut s1p = String::from("# Hz S RI R 50\n");
    for &f in &freqs {
        let w = 2.0 * PI * f;
        let g = 1.0 / r_ohm;
        let b = w * c_f - 1.0 / (w * l_h);
        y_re.push(g);
        y_im.push(b);
        // S = (Y0 - Y) / (Y0 + Y) with Y0 = 1/50
        let y0 = 1.0 / 50.0;
        let (nr, ni) = (y0 - g, -b);
        let (dr, di) = (y0 + g, b);
        let den = dr * dr + di * di;
        let s_re = (nr * dr + ni * di) / den;
        let s_im = (ni * dr - nr * di) / den;
        s1p.push_str(&format!("{f:.6e} {s_re:.10e} {s_im:.10e}\n"));
    }

    let rep_y = cmd(
        &mut e,
        "analyse",
        json!({ "analysis": "network", "physics": "ems", "params": { "freqs_hz": freqs, "y_re": y_re, "y_im": y_im } }),
    );
    let mode_y = rep_y["bbq_modes"].as_array().and_then(|a| a.first()).expect("bbq_mode from Y(w)");
    let f_y = mode_y["f_m_Hz"].as_f64().unwrap();
    assert!((f_y - f0).abs() / f0 < 1e-3, "tabulated Y(w) extracted f={f_y} vs {f0}");

    // Also omit `physics` cleanly for Touchstone `.s1p` when no FEM solve is stored.
    let rep_ts = cmd(&mut e, "analyse", json!({ "analysis": "network", "params": { "touchstone": s1p } }));
    let mode_ts = rep_ts["bbq_modes"].as_array().and_then(|a| a.first()).expect("bbq_mode from touchstone");
    let f_ts = mode_ts["f_m_Hz"].as_f64().unwrap();
    assert!((f_ts - f0).abs() / f0 < 1e-3, "Touchstone extracted f={f_ts} vs {f0}");
}

// ---------------------------------------------------------------------------
// 5. O1-5: Auto deg-6/8 quadrature on 2D Tri & no false P2 revolution warning
// ---------------------------------------------------------------------------

#[test]
fn pr2_o1_5_quadrature_deg6_deg8_and_p2_revolution() {
    let mut reg = Registry::new();
    reg.register(Arc::new(Pr2MockPoly)).unwrap();
    let mut e2 = Engine::with(reg, Arc::new(FemcoreMesher));
    cmd(&mut e2, "project_new", json!({ "title": "O1-5 2D", "dim": 2, "h": 0.35, "ephemeral": true }));
    cmd(&mut e2, "add_rect", json!({ "name": "sq", "min": [0.0, 0.0], "max": [1.0, 1.0] }));
    cmd(&mut e2, "add_overlay", json!({ "regions": [{ "name": "core", "input": "sq" }] }));
    cmd(&mut e2, "add_physics", json!({ "physics": "ppm", "study": "poly", "order": 2 }));
    cmd(&mut e2, "solve_run", json!({}));

    // Revolution P2 energy `abs2(Ex) + abs2(Ey) + abs2(Ez)` has integrand degree 4 + 1 = 5 -> auto deg-6 rule, NO warning!
    let rev = cmd(
        &mut e2,
        "integrate",
        json!({ "physics": "ppm", "expr": "abs2(Ex)+abs2(Ey)+abs2(Ez)", "revolution": true }),
    );
    let rev_exact = gl_integral_2d(10, |x, z| {
        let (_, ex, ey, ez) = poly_vals(x, 0.0, z);
        let mag2 = (ex[0] * ex[0] + ex[1] * ex[1]) + (ey[0] * ey[0] + ey[1] * ey[1]) + (ez[0] * ez[0] + ez[1] * ez[1]);
        2.0 * PI * x * mag2
    });
    let rev_got = rev["value"].as_f64().unwrap();
    assert!((rev_got - rev_exact).abs() / rev_exact < 1e-11, "rev integral {rev_got} vs {rev_exact}");
    let rev_warns = rev["warnings"].as_array().map(|a| a.as_slice()).unwrap_or(&[]);
    assert!(
        !rev_warns.iter().any(|w| w["code"] == "low_quadrature_order_for_formula"),
        "O1-5 unexpected quadrature warning on deg-5 revolution P2 integral: {rev_warns:?}"
    );

    // Degree-8 polynomial `p*p*p*p` on 2D Tri -> auto deg-8 rule (exact, no warning).
    let d8 = cmd(&mut e2, "integrate", json!({ "physics": "ppm", "expr": "p*p*p*p" }));
    let d8_exact = gl_integral_2d(10, |x, z| poly_vals(x, 0.0, z).0.powi(4));
    let d8_got = d8["value"].as_f64().unwrap();
    assert!((d8_got - d8_exact).abs() / d8_exact < 1e-11, "deg-8 integral {d8_got} vs {d8_exact}");
    let d8_warns = d8["warnings"].as_array().map(|a| a.as_slice()).unwrap_or(&[]);
    assert!(
        !d8_warns.iter().any(|w| w["code"] == "low_quadrature_order_for_formula"),
        "O1-5 unexpected quadrature warning on deg-8 integral: {d8_warns:?}"
    );

    // Degree-10 still exceeds deg-8 cap and warns.
    let d10 = cmd(&mut e2, "integrate", json!({ "physics": "ppm", "expr": "p*p*p*p*p" }));
    let d10_warns = d10["warnings"].as_array().expect("deg-10 should warn");
    assert!(d10_warns.iter().any(|w| w["code"] == "low_quadrature_order_for_formula"), "{d10}");

    // 3D Tet integrals stay at deg-4 and still warn on degree-6 (`p*p*p`).
    let mut reg3 = Registry::new();
    reg3.register(Arc::new(Pr2MockPoly)).unwrap();
    let mut e3 = Engine::with(reg3, Arc::new(FemcoreMesher));
    cmd(&mut e3, "project_new", json!({ "title": "O1-5 3D", "dim": 3, "h": 0.6, "ephemeral": true }));
    cmd(&mut e3, "add_box", json!({ "name": "bx", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 1.0] }));
    cmd(&mut e3, "add_overlay", json!({ "regions": [{ "name": "core", "input": "bx" }] }));
    cmd(&mut e3, "add_physics", json!({ "physics": "ppm", "study": "poly", "order": 2 }));
    cmd(&mut e3, "solve_run", json!({}));
    let d3_6 = cmd(&mut e3, "integrate", json!({ "physics": "ppm", "expr": "p*p*p" }));
    let d3_warns = d3_6["warnings"].as_array().expect("3D deg-6 must still warn under deg-4 rule");
    assert!(d3_warns.iter().any(|w| w["code"] == "low_quadrature_order_for_formula"), "{d3_6}");
}

// ---------------------------------------------------------------------------
// 6. O3-3 + O3-4 + O2-5: boundary extremum, sqrt(abs2(E)), probe(average=true)
// ---------------------------------------------------------------------------

#[test]
fn pr2_o3_boundary_extremum_sqrt_abs2_and_o2_5_probe_average() {
    let mut reg = Registry::new();
    reg.register(Arc::new(Pr2MockPoly)).unwrap();
    let mut e = Engine::with(reg, Arc::new(FemcoreMesher));
    cmd(&mut e, "project_new", json!({ "title": "O3+O2 2D", "dim": 2, "h": 0.4, "ephemeral": true }));
    cmd(&mut e, "add_rect", json!({ "name": "r_left", "min": [0.0, 0.0], "max": [1.0, 1.0] }));
    cmd(&mut e, "add_rect", json!({ "name": "r_right", "min": [1.0, 0.0], "max": [2.0, 1.0] }));
    cmd(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "left", "input": "r_left" }, { "name": "right", "input": "r_right" }] }),
    );
    cmd(&mut e, "add_physics", json!({ "physics": "ppm", "study": "poly", "order": 2 }));
    cmd(&mut e, "solve_run", json!({}));

    // O3-3: `bpeak = (1 + 4*x*(2-x)) * (0.25 + z)`.
    // On whole domain: max is 5.0 * 1.25 = 6.25 at `(1.0, 1.0)`.
    // On outer bottom boundary (`z = 0`): max is 5.0 * 0.25 = 1.25 at `(1.0, 0.0)`.
    let vol_max = cmd(&mut e, "extremum", json!({ "physics": "ppm", "expr": "bpeak", "interior": true }));
    assert!((vol_max["value"].as_f64().unwrap() - 6.25).abs() < 1e-10, "{vol_max}");

    let bnd_max = cmd(
        &mut e,
        "extremum",
        json!({ "physics": "ppm", "expr": "bpeak", "boundary": "outer & plane(z = 0)", "interior": true }),
    );
    assert!((bnd_max["value"].as_f64().unwrap() - 1.25).abs() < 1e-10, "boundary extremum: {bnd_max}");
    assert!((bnd_max["point"][1].as_f64().unwrap()).abs() < 1e-12, "boundary z must be 0: {bnd_max}");

    // Interface extremum with `side`: `jump` is 2.0 in `left`, 6.0 in `right`.
    let side_l =
        cmd(&mut e, "extremum", json!({ "physics": "ppm", "expr": "jump", "boundary": "left|right", "side": "left" }));
    let side_r =
        cmd(&mut e, "extremum", json!({ "physics": "ppm", "expr": "jump", "boundary": "left|right", "side": "right" }));
    assert!((side_l["value"].as_f64().unwrap() - 2.0).abs() < 1e-12, "{side_l}");
    assert!((side_r["value"].as_f64().unwrap() - 6.0).abs() < 1e-12, "{side_r}");

    // `side` without `boundary` is rejected.
    assert!(e.call("extremum", &json!({ "physics": "ppm", "expr": "jump", "side": "left" })).is_err());

    // O3-4: `extremum` on real nonnegative `sqrt(abs2(Ex)+abs2(Ey)+abs2(Ez))` succeeds with real value.
    let e_mag = cmd(
        &mut e,
        "extremum",
        json!({ "physics": "ppm", "expr": "sqrt(abs2(Ex)+abs2(Ey)+abs2(Ez))", "interior": true }),
    );
    let e_mag_expected = {
        let (_, ex, ey, ez) = poly_vals(2.0, 0.0, 1.0);
        ((ex[0] * ex[0] + ex[1] * ex[1]) + (ey[0] * ey[0] + ey[1] * ey[1]) + (ez[0] * ez[0] + ez[1] * ez[1])).sqrt()
    };
    let e_mag_got = e_mag["value"].as_f64().unwrap();
    assert!((e_mag_got - e_mag_expected).abs() < 1e-8, "sqrt(abs2) max {e_mag_got} vs {e_mag_expected}");

    // O2-5: `probe(average: true)` across discontinuous interface `(1.0, 0.5)` + interior `[0.31, 0.37]`.
    let p_avg = cmd(
        &mut e,
        "probe",
        json!({
            "physics": "ppm",
            "expr": "jump",
            "points": [[1.0, 0.5], [0.31, 0.37], [5.0, 0.5]],
            "average": true
        }),
    );
    assert_eq!(p_avg["inside"], json!([true, true, false]));
    let cc = p_avg["cell_counts"].as_array().unwrap();
    assert!(cc[0].as_u64().unwrap() >= 2, "expected >=2 interface cells at [1.0, 0.5]: {p_avg}");
    assert_eq!(cc[1], json!(1));
    assert_eq!(cc[2], json!(0));
    let v_iface = p_avg["values"][0].as_f64().unwrap();
    // Exact arithmetic mean across cells touching `(1.0, 0.5)`: wait - triangles along interface split at `(1.0, 0.5)`
    // could have 1 or more cells on each side; on uniform/symmetric mesh every vertex-free interface point `(1.0, 0.43)`
    // touches 2 edge-sharing cells (1 left, 1 right), giving exact 4.0! Check `0.43` guarantees strictly 2 edge-sharing cells.
    let p_edge =
        cmd(&mut e, "probe", json!({ "physics": "ppm", "expr": "jump", "points": [[1.0, 0.43]], "average": true }));
    assert_eq!(p_edge["cell_counts"][0], json!(2), "expected 2 triangles on shared edge: {p_edge}");
    assert!((p_edge["values"][0].as_f64().unwrap() - 4.0).abs() < 1e-12, "edge average must be 4.0: {p_edge}");
    assert!((v_iface - 4.0).abs() < 2.1 && v_iface > 2.0 && v_iface < 6.0);
    assert!((p_avg["values"][1].as_f64().unwrap() - 2.0).abs() < 1e-12);
    assert_eq!(p_avg["values"][2], json!(null));
}

// ---------------------------------------------------------------------------
// 7. G7-4 + G8-2: driven_sparams command + comma-safe Floquet ports
// ---------------------------------------------------------------------------

#[test]
fn pr2_g7_4_g8_2_driven_sparams_comma_ports() {
    let mut reg = Registry::new();
    reg.register(Arc::new(MockFloquetDriven)).unwrap();
    let mut e = Engine::with(reg, Arc::new(FemcoreMesher));

    cmd(&mut e, "project_new", json!({ "title": "Floquet SParams", "dim": 2, "h": 0.5, "ephemeral": true }));
    cmd(&mut e, "add_rect", json!({ "name": "box", "min": [0.0, 0.0], "max": [1.0, 1.0] }));
    cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "diel", "input": "box" }] }));
    cmd(&mut e, "add_physics", json!({ "physics": "ems", "study": "driven", "order": 1 }));
    let solve_out = cmd(
        &mut e,
        "solve_run",
        json!({
            "post_analyses": [{ "cmd": "driven_sparams", "args": { "port": "top:(0,0)TE" } }]
        }),
    );

    let sp_post = &solve_out["post_analyses"][0];
    let sp_direct = cmd(&mut e, "driven_sparams", json!({ "physics": "ems", "port": "top:(0,0)TE" }));
    assert_eq!(sp_post["ports"], sp_direct["ports"]);

    assert_eq!(
        sp_direct["ports"],
        json!(["top:(0,0)TE", "bot:(0,0)TE", "top:(-1,0)TE", "bot:(-1,0)TE"]),
        "comma-containing port names must not be CSV-split: {sp_direct}"
    );
    assert_eq!(sp_direct["incident_port"], json!("top:(0,0)TE"));
    assert_eq!(sp_direct["incident_index"], json!(0));

    let refl = sp_direct["reflectance"].as_array().unwrap();
    let tran = sp_direct["transmittance"].as_array().unwrap();
    assert!((refl[0].as_f64().unwrap() - 0.14).abs() < 1e-12, "{sp_direct}");
    assert!((tran[0].as_f64().unwrap() - 0.86).abs() < 1e-12, "{sp_direct}");
    assert!((refl[1].as_f64().unwrap() - 0.30).abs() < 1e-12, "{sp_direct}");
    assert!((tran[1].as_f64().unwrap() - 0.70).abs() < 1e-12, "{sp_direct}");
    assert!((sp_direct["channel_power"]["top:(0,0)TE"][0].as_f64().unwrap() - 0.10).abs() < 1e-12);
    assert!((sp_direct["channel_power"]["bot:(-1,0)TE"][1].as_f64().unwrap() - 0.20).abs() < 1e-12);
}

// ---------------------------------------------------------------------------
// 8. H6-1: PML bounds auto-fill & auto-sync on update_feature
// ---------------------------------------------------------------------------

#[test]
fn pr2_h6_1_pml_bounds_sync_and_fill_omitted() {
    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "H6-1 PML Sync", "dim": 2, "h": 0.25, "ephemeral": true }));
    cmd(&mut e, "add_rect", json!({ "name": "core", "min": [0.0, 0.0], "max": [1.0, 1.0] }));
    cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "diel", "input": "core" }] }));
    cmd(
        &mut e,
        "add_absorbing_layer",
        json!({ "name": "pml", "sides": ["XMax", "ZMax"], "thickness": 0.5, "layers": 4 }),
    );
    cmd(&mut e, "add_physics", json!({ "physics": "ems", "study": "modes", "order": 2 }));
    cmd(&mut e, "set_material", json!({ "physics": "ems", "region": "diel*", "material": { "eps_r": 2.25 } }));

    // 1. Manual `add_condition` omitting `bounds_lo` / `bounds_hi` auto-fills them cleanly.
    cmd(
        &mut e,
        "add_condition",
        json!({
            "physics": "ems",
            "on": "diel.pml_xmax",
            "kind": "pml",
            "params": { "x": "plus", "strength": 4.0 }
        }),
    );
    let bcs_manual = &e.project().spec("ems").unwrap().bcs;
    assert_eq!(bcs_manual[0].params["bounds_lo"], json!([1.0, 0.0, 0.0]));
    assert_eq!(bcs_manual[0].params["bounds_hi"], json!([1.5, 0.0, 1.0]));

    // 2. Full `add_pml_conditions` + `update_feature` on core rect + PML thickness auto-syncs all pieces.
    cmd(&mut e, "add_pml_conditions", json!({ "physics": "ems", "auto_scale": true }));
    cmd(&mut e, "update_feature", json!({ "name": "core", "fields": { "max": [2.0, 1.0] } }));
    let xmax_after_rect = e.project().spec("ems").unwrap().bcs.iter().find(|b| b.on == "diel.pml_xmax").unwrap();
    assert_eq!(xmax_after_rect.params["bounds_lo"], json!([2.0, 0.0, 0.0]), "{:?}", xmax_after_rect.params);
    assert_eq!(xmax_after_rect.params["bounds_hi"], json!([2.5, 0.0, 1.0]), "{:?}", xmax_after_rect.params);

    cmd(&mut e, "update_feature", json!({ "name": "pml", "fields": { "thickness": 0.8 } }));
    let xmax_after_thick = e.project().spec("ems").unwrap().bcs.iter().find(|b| b.on == "diel.pml_xmax").unwrap();
    assert_eq!(xmax_after_thick.params["bounds_lo"], json!([2.0, 0.0, 0.0]), "{:?}", xmax_after_thick.params);
    assert_eq!(xmax_after_thick.params["bounds_hi"], json!([2.8, 0.0, 1.0]), "{:?}", xmax_after_thick.params);

    // 3. 3D spherical PML `center` syncs when `update_feature` shifts the PML center.
    let mut e3 = Engine::new();
    cmd(&mut e3, "project_new", json!({ "title": "H6-1 Spherical", "dim": 3, "h": 0.4, "ephemeral": true }));
    cmd(&mut e3, "add_sphere", json!({ "name": "sph", "center": [0.0, 0.0, 0.0], "r": 1.0 }));
    cmd(&mut e3, "add_overlay", json!({ "regions": [{ "name": "air", "input": "sph" }] }));
    cmd(
        &mut e3,
        "add_absorbing_layer",
        json!({ "name": "spml", "coord": "Spherical", "center": [0.0, 0.0, 0.0], "thickness": 0.4, "layers": 3 }),
    );
    cmd(&mut e3, "add_physics", json!({ "physics": "ems", "study": "modes", "order": 1 }));
    cmd(&mut e3, "set_material", json!({ "physics": "ems", "region": "air*", "material": { "eps_r": 1.0 } }));
    cmd(&mut e3, "add_pml_conditions", json!({ "physics": "ems", "auto_scale": true }));
    cmd(
        &mut e3,
        "update_feature",
        json!({ "name": "spml", "fields": { "center": [0.1, -0.2, 0.3], "thickness": 0.6 } }),
    );
    let sph_bc = e3.project().spec("ems").unwrap().bcs.iter().find(|b| b.kind == "pml").unwrap();
    assert_eq!(sph_bc.params["center"], json!([0.1, -0.2, 0.3]), "{:?}", sph_bc.params);
    assert_eq!(sph_bc.params["thickness"], json!(0.6), "{:?}", sph_bc.params);
}

// ---------------------------------------------------------------------------
// 9. FR-S4-1 (circuit resistor/port) & O4-2 (sms load traction formula)
// ---------------------------------------------------------------------------

#[test]
fn pr2_fr_s4_1_circuit_resistor_port_and_o4_2_load_traction() {
    let mut e = Engine::new();
    let cat = e.catalog();
    let quant_schema = &cat.iter().find(|c| c.name == "circuit_quantize").unwrap().schema;
    let branch_kinds =
        quant_schema["properties"]["branches"]["items"]["properties"]["type"]["enum"].as_array().unwrap();
    assert!(branch_kinds.iter().any(|v| v == "resistor") && branch_kinds.iter().any(|v| v == "port"));

    // Quantize an LC + shunt resistor + 50 Ohm port network cleanly.
    let q = cmd(
        &mut e,
        "circuit_quantize",
        json!({
            "name": "damped_readout",
            "branches": [
                { "name": "C1", "node_a": "n1", "node_b": "gnd", "type": "capacitor", "c_fF": 200.0 },
                { "name": "L1", "node_a": "n1", "node_b": "gnd", "type": "inductor", "l_nH": 1.0 },
                { "name": "R1", "node_a": "n1", "node_b": "gnd", "type": "resistor", "r_kOhm": 10.0 },
                { "name": "P1", "node_a": "n1", "node_b": "gnd", "type": "port", "z0_ohm": 50.0 }
            ]
        }),
    );
    assert!(!q["spectrum"]["f01_hz"].as_array().unwrap().is_empty(), "{q}");
    let r_eff = 1.0 / (1.0 / 10_000.0 + 1.0 / 50.0);
    let kappa_exact = 1.0 / (2.0 * PI * 200.0e-15 * r_eff);
    let kappa_got = q["kappa_hz"][0].as_f64().unwrap();
    assert!((kappa_got - kappa_exact).abs() / kappa_exact < 1e-9, "kappa {kappa_got} vs {kappa_exact}");

    // Sweep `r_kOhm` / `z0_ohm` axes.
    let sw = cmd(
        &mut e,
        "circuit_sweep",
        json!({
            "spec": {
                "branches": [
                    { "name": "C1", "node_a": "n1", "node_b": "gnd", "type": "capacitor", "c_f": 2.0e-13 },
                    { "name": "L1", "node_a": "n1", "node_b": "gnd", "type": "inductor", "l_h": 1.0e-9 },
                    { "name": "R1", "node_a": "n1", "node_b": "gnd", "type": "resistor", "r_ohm": 5000.0 },
                    { "name": "P1", "node_a": "n1", "node_b": "gnd", "type": "port", "z0_ohm": 50.0 }
                ]
            },
            "axis_a": { "param_kind": "r_kOhm", "param_key": "R1", "values": [5.0, 10.0] },
            "axis_b": { "param_kind": "z0_ohm", "param_key": "P1", "values": [50.0, 75.0] }
        }),
    );
    assert_eq!(sw["axis_a_kind"], json!("r_ohm"), "{sw}");
    assert_eq!(sw["axis_a_values"], json!([5000.0, 10000.0]), "{sw}");
    assert_eq!(sw["axis_b_kind"], json!("z0_ohm"), "{sw}");
    assert_eq!(sw["points"].as_array().unwrap().len(), 4, "{sw}");

    // Invalid <= 0 resistance or impedance is rejected.
    assert!(e
        .call(
            "circuit_quantize",
            &json!({
                "branches": [
                    { "name": "C1", "node_a": "n1", "node_b": "gnd", "type": "capacitor", "c_f": 1e-13 },
                    { "name": "L1", "node_a": "n1", "node_b": "gnd", "type": "inductor", "l_h": 1e-9 },
                    { "name": "R1", "node_a": "n1", "node_b": "gnd", "type": "resistor", "r_ohm": 0.0 }
                ]
            }),
        )
        .is_err());
    assert!(e
        .call(
            "circuit_quantize",
            &json!({
                "branches": [
                    { "name": "C1", "node_a": "n1", "node_b": "gnd", "type": "capacitor", "c_f": 1e-13 },
                    { "name": "L1", "node_a": "n1", "node_b": "gnd", "type": "inductor", "l_h": 1e-9 },
                    { "name": "P1", "node_a": "n1", "node_b": "gnd", "type": "port", "z0_ohm": -10.0 }
                ]
            }),
        )
        .is_err());

    // O4-2: `sms` `set_condition` / solve accepts formula strings in `load.traction`.
    let mut e_sms = Engine::new();
    cmd(&mut e_sms, "project_new", json!({ "title": "O4-2 Traction", "dim": 2, "h": 0.25, "ephemeral": true }));
    cmd(&mut e_sms, "add_rect", json!({ "name": "b", "min": [0.0, 0.0], "max": [1.0, 1.0] }));
    cmd(&mut e_sms, "add_overlay", json!({ "regions": [{ "name": "bar", "input": "b" }] }));
    cmd(&mut e_sms, "add_physics", json!({ "physics": "sms", "study": "static", "order": 2 }));
    cmd(
        &mut e_sms,
        "set_material",
        json!({ "physics": "sms", "region": "bar", "material": { "E": 100.0e9, "nu": 0.3, "rho": 2500.0 } }),
    );
    cmd(
        &mut e_sms,
        "set_condition",
        json!({ "physics": "sms", "on": "b.left", "kind": "fixed", "params": { "ux": 0.0, "uz": 0.0 } }),
    );
    cmd(
        &mut e_sms,
        "set_condition",
        json!({ "physics": "sms", "on": "b.right", "kind": "load", "params": { "traction": ["1000.0 * sin(pi * z)", 0.0, "0.0"] } }),
    );
    let check_ok = cmd(&mut e_sms, "check_project", json!({}));
    assert_ne!(check_ok["ok"], json!(false), "{check_ok}");
}

#[test]
fn bench_pr3_add_cpw_add_contour_add_size_box_and_cavity_companion_slot_e2e() {
    // 1. O3-5 + O2-1 + O3-2: 2D axisymmetric SRF elliptical-arc cavity built with `add_contour` + `add_size(box=...)`,
    //    solved twice (iris PMC vs PEC for pi/0 passband), and analysed via `cavity_metrics` `companion_slot`.
    let (r_eq, a_iris, l_half) = (0.10_f64, 0.035_f64, 0.055_f64);
    let mut ec = Engine::new();
    cmd(&mut ec, "project_new", json!({ "title": "PR3 SRF Contour", "dim": 2, "h": 0.015, "ephemeral": true }));
    cmd(
        &mut ec,
        "add_contour",
        json!({
            "name": "cav",
            "segs": [
                { "Line": { "p0": [0.0, 0.0], "p1": [r_eq, 0.0], "role": "equator" } },
                { "EllArc": { "center": [0.05, 0.0], "radii": [r_eq - 0.05, l_half * 0.7], "angle_deg": 0.0, "a0_deg": 0.0, "sweep_deg": 90.0, "role": "dome" } },
                { "Line": { "p0": [0.05, l_half * 0.7], "p1": [a_iris, l_half], "role": "iris_wall" } },
                { "Line": { "p0": [a_iris, l_half], "p1": [0.0, l_half], "role": "iris_plane" } },
                { "Line": { "p0": [0.0, l_half], "p1": [0.0, 0.0], "role": "axis" } }
            ]
        }),
    );
    cmd(&mut ec, "add_overlay", json!({ "regions": [{ "name": "vac", "input": "cav" }] }));
    cmd(
        &mut ec,
        "add_size",
        json!({
            "name": "iris_refine",
            "sel": "region(vac)",
            "h": 0.006,
            "box": [[a_iris - 0.01, 0.0, l_half * 0.6], [r_eq, 0.0, l_half]]
        }),
    );
    cmd(
        &mut ec,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "axisymmetric_modes",
            "order": 2,
            "study_params": { "n_modes": 1, "f_search": 1.1e9, "azimuthal_order": 0 }
        }),
    );
    cmd(&mut ec, "set_material", json!({ "physics": "ems", "region": "vac", "material": { "eps_r": 1.0 } }));
    // Solve 0-mode (PEC on iris_plane, default outer PEC):
    cmd(&mut ec, "solve_run", json!({ "physics": "ems" }));
    cmd(&mut ec, "stash_result", json!({ "physics": "ems", "name": "cav_zero" }));
    let f0_info = cmd(&mut ec, "result_info", json!({ "physics": "ems" }));
    let f_zero = f0_info[0]["solutions"][0]["eigenvalue"][0]
        .as_f64()
        .or_else(|| f0_info[0]["solutions"][0]["value"].as_f64())
        .unwrap();

    // Switch iris_plane to PMC for pi-mode companion:
    cmd(&mut ec, "add_condition", json!({ "physics": "ems", "on": "cav.iris_plane", "kind": "pmc", "params": {} }));
    cmd(&mut ec, "solve_run", json!({ "physics": "ems" }));
    let cm_rep = cmd(
        &mut ec,
        "analyse",
        json!({
            "analysis": "cavity_metrics",
            "physics": "ems",
            "params": {
                "r_s_ohm": 2.0e-8,
                "companion_slot": "cav_zero",
                "exclude_boundaries": ["cav.iris_plane", "cav.axis"]
            }
        }),
    );
    let f_pi = cm_rep["freq_hz"].as_f64().unwrap();
    let expected_kcc = 2.0 * (f_pi - f_zero).abs() / (f_pi + f_zero);
    assert!((cm_rep["k_cc"].as_f64().unwrap() - expected_kcc).abs() < 1e-12);
    assert!(cm_rep["equipartition_err"].as_f64().unwrap() < 0.05);

    // 2. FR-S6-1: Zero-thickness (`t = 0`) and finite-thickness (`t = 0.2e-6`) CPW via `add_cpw` + `transmission_line`.
    for (label, t_val) in [("sheet_cpw", 0.0_f64), ("thick_cpw", 0.2e-6_f64)] {
        let mut e = Engine::new();
        cmd(&mut e, "project_new", json!({ "title": label, "dim": 2, "ephemeral": true }));
        let cpw_info = cmd(
            &mut e,
            "add_cpw",
            json!({
                "w": 10.0e-6,
                "s": 6.0e-6,
                "t": t_val,
                "layers": [
                    { "name": "sio2", "thickness": 0.55e-6, "material": { "eps_r": 3.9 } },
                    { "name": "si", "thickness": 150.0e-6, "material": { "eps_r": 11.45 } }
                ],
                "air_height": 150.0e-6,
                "half_width": 150.0e-6
            }),
        );
        assert_eq!(cpw_info["dfs_configured"], json!(true));
        cmd(&mut e, "solve_run", json!({ "physics": "dfs" }));
        let tl = cmd(
            &mut e,
            "analyse",
            json!({
                "analysis": "transmission_line",
                "physics": "dfs",
                "params": { "vacuum_solve": true }
            }),
        );
        let z0 = tl["z0_ohm"].as_f64().unwrap();
        let eps_eff = tl["eps_eff"].as_f64().unwrap();
        assert!(z0 > 35.0 && z0 < 75.0, "{label}: unexpected CPW Z0 = {z0} Ohm");
        assert!(eps_eff > 4.0 && eps_eff < 7.0, "{label}: unexpected CPW eps_eff = {eps_eff}");
    }
}

#[test]
fn bench_pr4_zener_ted_silicon_beam_and_axisym_e2e() {
    // 1. O6-1 / H4-1: Single-crystal Si [100] cantilever (plane stress) -> sms::eigenfrequency -> analyse("thermoelastic_q")
    let (l_beam, h_beam) = (360.0e-6_f64, 12.0e-6_f64);
    let mut e = Engine::new();
    cmd(&mut e, "project_new", json!({ "title": "PR4 Si Zener TED", "dim": 2, "h": 3.0e-6, "ephemeral": true }));
    cmd(&mut e, "add_rect", json!({ "name": "beam_r", "min": [0.0, -0.5 * h_beam], "max": [l_beam, 0.5 * h_beam] }));
    cmd(&mut e, "add_overlay", json!({ "regions": [{ "name": "beam", "input": "beam_r" }] }));
    cmd(
        &mut e,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "eigenfrequency",
            "order": 2,
            "study_params": { "n_modes": 2, "f_search": 100.0e3 }
        }),
    );
    cmd(&mut e, "set_physics_params", json!({ "physics": "sms", "params": { "plane": "stress" } }));
    cmd(&mut e, "set_material", json!({ "physics": "sms", "region": "beam", "material": "silicon" }));
    cmd(
        &mut e,
        "set_condition",
        json!({ "physics": "sms", "on": "outer & plane(x = 0)", "kind": "fixed", "params": { "ux": 0.0, "uz": 0.0 } }),
    );
    cmd(&mut e, "solve_run", json!({ "physics": "sms" }));

    // Silicon [100] constants matching materials/silicon.toml
    let (c11, c12) = (165.6e9_f64, 63.9e9_f64);
    let e_100 = c11 - 2.0 * c12 * c12 / (c11 + c12);
    let (rho_si, cp_si, k_si, alpha_si, t0) = (2329.0_f64, 700.0_f64, 148.0_f64, 2.6e-6_f64, 293.15_f64);
    let chi = k_si / (rho_si * cp_si);
    let delta_e = e_100 * alpha_si * alpha_si * t0 / (rho_si * cp_si);

    for sol_idx in [0usize, 1usize] {
        let rep = cmd(
            &mut e,
            "analyse",
            json!({ "analysis": "thermoelastic_q", "physics": "sms", "params": { "solution": sol_idx } }),
        );
        let f_hz = rep["freq_hz"].as_f64().unwrap();
        let omega = 2.0 * PI * f_hz;
        let xi_t = h_beam * (omega / (2.0 * chi)).sqrt();
        let ratio = (xi_t.sinh() + xi_t.sin()) / (xi_t.cosh() + xi_t.cos());
        let lr_q_inv = delta_e * (6.0 / (xi_t * xi_t) - 6.0 / (xi_t * xi_t * xi_t) * ratio);

        let q_inv = rep["q_ted_inv"].as_f64().unwrap();
        let rel_err = (q_inv - lr_q_inv).abs() / lr_q_inv;
        assert!(
            rel_err < 0.03,
            "Si cantilever mode {sol_idx} (f={f_hz:.1} Hz): q_ted_inv={q_inv:.3e} vs Lifshitz-Roukes={lr_q_inv:.3e} (rel={rel_err:.3e})"
        );
        assert!(rep["q_ted"].as_f64().unwrap() > 1.0e3);
        assert!(rep["delta_f_over_f"].as_f64().unwrap() > 0.0);
        assert!(rep["energy_balance_rel_err"].as_f64().unwrap() < 1.0e-8);
        assert!(rep["algebraic_residual"].as_f64().unwrap() < 1.0e-10);
    }

    // 2. Axisymmetric annular Si disk -> sms::axisymmetric_eigenfrequency -> analyse("thermoelastic_q")
    let mut ea = Engine::new();
    cmd(&mut ea, "project_new", json!({ "title": "PR4 Si Axisym TED", "dim": 2, "h": 4.0e-6, "ephemeral": true }));
    cmd(&mut ea, "add_rect", json!({ "name": "disk_r", "min": [20.0e-6, -8.0e-6], "max": [180.0e-6, 8.0e-6] }));
    cmd(&mut ea, "add_overlay", json!({ "regions": [{ "name": "disk", "input": "disk_r" }] }));
    cmd(
        &mut ea,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "axisymmetric_eigenfrequency",
            "order": 2,
            "study_params": { "n_modes": 1, "f_search": 100.0e3, "azimuthal_order": 0 }
        }),
    );
    cmd(&mut ea, "set_material", json!({ "physics": "sms", "region": "disk", "material": "silicon" }));
    cmd(
        &mut ea,
        "set_condition",
        json!({ "physics": "sms", "on": "outer & plane(x = 2e-5)", "kind": "fixed", "params": { "ux": 0.0, "uz": 0.0 } }),
    );
    cmd(&mut ea, "solve_run", json!({ "physics": "sms" }));
    let rep_ax = cmd(&mut ea, "analyse", json!({ "analysis": "thermoelastic_q", "physics": "sms" }));
    assert_eq!(rep_ax["axisymmetric"], json!(true));
    assert!(rep_ax["q_ted_inv"].as_f64().unwrap() > 0.0);
    assert!(rep_ax["q_ted"].as_f64().unwrap().is_finite());
    assert!(rep_ax["delta_f_over_f"].as_f64().unwrap() > 0.0);
    assert!(rep_ax["energy_balance_rel_err"].as_f64().unwrap() < 1.0e-6);
    assert!(rep_ax["algebraic_residual"].as_f64().unwrap() < 1.0e-10);
}

#[test]
fn bench_pr4_magnetodynamic_coupled_loop_and_inductance_matrix_e2e() {
    let tcr_coil_toml = r#"
format = 2
name = "tcr_coil"
kind = "metal"
reference_temperature = "300 K"
density = "8000 kg/m^3"
source = { cite = "Synthetic PR4 electrothermal coil material", verified = "2026-12-07" }

[thermal]
conductivity = "40.0 W/(m*K)"
specific_heat = "450 J/(kg*K)"

[electrical]
conductivity = { form = "tabulated_T", T = [250.0, 600.0, 900.0], values = [2.0e6, 0.8e6, 0.5e6], unit = "S/m" }
permeability = 1.0
"#;
    let air_toml = r#"
format = 2
name = "air_therm"
kind = "dielectric"
reference_temperature = "300 K"
density = "1.2 kg/m^3"
source = { cite = "Synthetic PR4 insulating air for electrothermal envelope", verified = "2026-12-07" }

[thermal]
conductivity = "4.0 W/(m*K)"
specific_heat = "1000 J/(kg*K)"

[electrical]
conductivity = "0.0 S/m"
permeability = 1.0
"#;

    // 1. 2D planar magnetodynamic <-> heat_stationary Anderson coupled loop + complex Z(f) inductance_matrix
    let mut e2 = Engine::new();
    cmd(
        &mut e2,
        "project_new",
        json!({ "title": "PR4 2D Eddy Electrothermal", "dim": 2, "h": 1.0e-3, "ephemeral": true }),
    );
    cmd(&mut e2, "add_rect", json!({ "name": "air_r", "min": [-4.0e-3, -4.0e-3], "max": [6.0e-3, 6.0e-3] }));
    cmd(&mut e2, "add_rect", json!({ "name": "wire_r", "min": [0.0, 0.0], "max": [2.0e-3, 2.0e-3] }));
    cmd(
        &mut e2,
        "add_overlay",
        json!({ "regions": [{ "name": "air", "input": "air_r" }, { "name": "wire", "input": "wire_r" }] }),
    );
    cmd(&mut e2, "add_size", json!({ "name": "wire_sz", "sel": "region(wire)", "h": 3.5e-4 }));
    cmd(&mut e2, "add_material", json!({ "name": "tcr_coil", "toml": tcr_coil_toml }));
    cmd(&mut e2, "add_material", json!({ "name": "air_therm", "toml": air_toml }));
    cmd(&mut e2, "add_physics", json!({ "physics": "dfs", "study": "heat_stationary", "order": 2 }));
    cmd(&mut e2, "set_material", json!({ "physics": "dfs", "region": "wire", "material": "tcr_coil" }));
    cmd(&mut e2, "set_material", json!({ "physics": "dfs", "region": "air", "material": "air_therm" }));
    cmd(
        &mut e2,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer", "kind": "convection", "params": { "h": 500.0, "t_ext": 300.0 } }),
    );

    let mut md_spec = ProblemSpec::new("dfs", 2, "magnetodynamic");
    md_spec.study.params = json!({ "freq": 50.0e3, "formulation": "cross_section" });
    md_spec.materials.insert("wire".into(), MaterialAssign::Named("tcr_coil".into()));
    md_spec.materials.insert("air".into(), MaterialAssign::Named("air_therm".into()));
    md_spec.bcs.push(BcSpec {
        on: "wire".into(),
        kind: "coil".into(),
        params: json!({ "name": "wire", "current": 70.0, "turns": 1, "stranded": false }),
    });
    md_spec.bcs.push(BcSpec { on: "outer".into(), kind: "ground".into(), params: json!({}) });

    cmd(
        &mut e2,
        "set_coupled_loop",
        json!({
            "max_iters": 12,
            "rtol": 1.0e-7,
            "anderson_m": 5,
            "auxiliary": serde_json::to_value(&md_spec).unwrap()
        }),
    );
    cmd(&mut e2, "solve_run", json!({ "physics": "dfs" }));

    let res2 = &e2.result("dfs").unwrap().0;
    let iters2 = res2.scalar("coupled_iterations").unwrap();
    let t_max2 = res2.scalar("T max (K)").unwrap();
    let ratio2 = res2.scalar("R_ac_over_R_dc").unwrap();
    assert!(iters2 <= 10.0, "2D eddy electrothermal took {iters2} iterations");
    assert!(t_max2 > 315.0, "expected significant Joule heating in 2D strip, got T_max={t_max2} K");
    assert!(ratio2 > 1.0, "expected skin-effect R_ac/R_dc > 1, got {ratio2}");

    let ind2 = cmd(&mut e2, "analyse", json!({ "analysis": "inductance_matrix", "physics": "dfs" }));
    assert!(ind2["inductance_matrix_H"][0][0].as_f64().unwrap() > 0.0);
    let z2 = &ind2["impedance_matrix_Ohm"];
    assert!(z2["r_ac"][0].as_f64().unwrap() > z2["r_dc"][0].as_f64().unwrap());

    // 2. 2D axisymmetric magnetodynamic <-> axisymmetric_heat_stationary + complex Z(f)
    let mut ea = Engine::new();
    cmd(
        &mut ea,
        "project_new",
        json!({ "title": "PR4 Axisym Eddy Electrothermal", "dim": 2, "h": 1.5e-3, "ephemeral": true }),
    );
    cmd(&mut ea, "add_rect", json!({ "name": "air_r", "min": [0.0, -0.01], "max": [0.015, 0.01] }));
    cmd(&mut ea, "add_rect", json!({ "name": "coil_r", "min": [0.005, -0.001], "max": [0.007, 0.001] }));
    cmd(
        &mut ea,
        "add_overlay",
        json!({ "regions": [{ "name": "air", "input": "air_r" }, { "name": "coil", "input": "coil_r" }] }),
    );
    cmd(&mut ea, "add_size", json!({ "name": "coil_sz", "sel": "region(coil)", "h": 3.5e-4 }));
    cmd(&mut ea, "add_material", json!({ "name": "tcr_coil", "toml": tcr_coil_toml }));
    cmd(&mut ea, "add_material", json!({ "name": "air_therm", "toml": air_toml }));
    cmd(&mut ea, "add_physics", json!({ "physics": "dfs", "study": "axisymmetric_heat_stationary", "order": 2 }));
    cmd(&mut ea, "set_material", json!({ "physics": "dfs", "region": "coil", "material": "tcr_coil" }));
    cmd(&mut ea, "set_material", json!({ "physics": "dfs", "region": "air", "material": "air_therm" }));
    cmd(
        &mut ea,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & !plane(x = 0)", "kind": "temperature", "params": { "value": 300.0 } }),
    );

    let mut ax_spec = ProblemSpec::new("dfs", 2, "axisymmetric_magnetodynamic");
    ax_spec.study.params = json!({ "freq": 50.0e3 });
    ax_spec.materials.insert("coil".into(), MaterialAssign::Named("tcr_coil".into()));
    ax_spec.materials.insert("air".into(), MaterialAssign::Named("air_therm".into()));
    ax_spec.bcs.push(BcSpec {
        on: "coil".into(),
        kind: "coil".into(),
        params: json!({ "name": "loop", "current": 80.0, "turns": 1, "stranded": false }),
    });
    ax_spec.bcs.push(BcSpec { on: "outer & !plane(x = 0)".into(), kind: "ground".into(), params: json!({}) });

    cmd(
        &mut ea,
        "set_coupled_loop",
        json!({
            "max_iters": 12,
            "rtol": 1.0e-7,
            "anderson_m": 5,
            "auxiliary": serde_json::to_value(&ax_spec).unwrap()
        }),
    );
    cmd(&mut ea, "solve_run", json!({ "physics": "dfs" }));

    let resa = &ea.result("dfs").unwrap().0;
    let iters_a = resa.scalar("coupled_iterations").unwrap();
    let t_max_a = resa.scalar("T max (K)").unwrap();
    assert!(iters_a <= 10.0, "axisym eddy electrothermal took {iters_a} iterations");
    assert!(t_max_a > 305.0, "expected Joule heating in axisym coil, got T_max={t_max_a} K");

    let ind_a = cmd(&mut ea, "analyse", json!({ "analysis": "inductance_matrix", "physics": "dfs" }));
    assert!(ind_a["inductance_matrix_H"][0][0].as_f64().unwrap() > 0.0);
    let z_a = &ind_a["impedance_matrix_Ohm"];
    assert!(z_a["r_ac"][0].as_f64().unwrap() > z_a["r_dc"][0].as_f64().unwrap());
}

#[test]
fn box_modes_preflight_rpc_runs_under_10ms_with_zero_geometry_zero_mesh_and_omitted_physics() {
    let mut e = Engine::new();

    // `list_analyses` exposes `box_modes`.
    let listed = cmd(&mut e, "list_analyses", json!({}));
    let list_arr = listed.as_array().expect("list_analyses array");
    assert!(
        list_arr.iter().any(|item| item["analysis"] == json!("box_modes")),
        "list_analyses missing box_modes: {listed}"
    );

    // 1. Multi-layer stack with omitted `physics` and zero geometry / zero mesh.
    let t0 = std::time::Instant::now();
    let rep = cmd(
        &mut e,
        "analyse",
        json!({
            "analysis": "box_modes",
            "params": {
                "a_m": 20.0e-3,
                "b_m": 12.0e-3,
                "layers": [
                    { "thickness_m": 0.5e-3, "eps_r": 11.45, "tan_delta": 1.0e-5 },
                    { "thickness_m": 3.0e-3, "eps_r": 1.0 }
                ],
                "f_min_hz": 0.0,
                "f_max_hz": 20.0e9,
                "band_hz": [5.0e9, 15.0e9],
                "wall_r_s_ohm": 1.0e-3
            }
        }),
    );
    let wall_dt = t0.elapsed();
    assert!(
        wall_dt.as_secs_f64() < 0.01,
        "box_modes RPC took {:.3} ms (expected < 10 ms)",
        wall_dt.as_secs_f64() * 1e3
    );
    assert_eq!(rep["analysis"], json!("box_modes"));
    assert_eq!(rep["physics"], json!("ems"));
    assert_eq!(rep["stale"], json!(false));
    assert!(rep["age_s"].is_null());
    assert!((rep["d_box_m"].as_f64().unwrap() - 3.5e-3).abs() < 1e-15);
    assert!(rep["cutoff_fundamental_hz"].as_f64().unwrap() > 0.0);
    let modes = rep["modes"].as_array().expect("modes array");
    assert!(!modes.is_empty(), "expected modes in 0..20 GHz");
    assert_eq!(rep["band_clear"], json!(false), "expected 5-15 GHz collision for 20x12 mm box");
    assert!(!rep["band_collisions"].as_array().unwrap().is_empty());
    assert!(!rep["warnings"].as_array().unwrap().is_empty());

    // 2. Homogeneous box via `box_size_m` + explicit `physics: "ems"` + `max_modes`.
    let hom = cmd(
        &mut e,
        "analyse",
        json!({
            "analysis": "box_modes",
            "physics": "ems",
            "params": {
                "box_size_m": [20.0e-3, 12.0e-3, 6.0e-3],
                "f_max_hz": 35.0e9,
                "band_hz": [4.0e9, 8.0e9],
                "max_modes": 3
            }
        }),
    );
    assert_eq!(hom["band_clear"], json!(true));
    assert!(hom["band_collisions"].as_array().unwrap().is_empty());
    assert!(hom["warnings"].as_array().unwrap().is_empty());
    let hom_modes = hom["modes"].as_array().unwrap();
    assert_eq!(hom_modes.len(), 3);
    assert_eq!(hom_modes[0]["kind"], json!("TM"));
    assert_eq!(hom_modes[0]["m"], json!(1));
    assert_eq!(hom_modes[0]["n"], json!(1));
    assert_eq!(hom_modes[0]["p"], json!(0));
    let f_tm110_exact = 299_792_458.0 / 2.0 * ((1.0_f64 / 20.0e-3).powi(2) + (1.0_f64 / 12.0e-3).powi(2)).sqrt();
    assert!((hom_modes[0]["freq_hz"].as_f64().unwrap() - f_tm110_exact).abs() / f_tm110_exact < 1e-10);
}

#[test]
fn phase0_end_to_end_box_modes_aaa_and_lumped_element_quantization_closure() {
    let mut e = Engine::new();

    // 1. Pre-flight box_modes check on a 2.8mm x 2.8mm Si (300 um) + Air (300 um) package
    let box_rep = cmd(
        &mut e,
        "analyse",
        json!({
            "analysis": "box_modes",
            "params": {
                "a_m": 2.8e-3,
                "b_m": 2.8e-3,
                "layers": [
                    { "thickness_m": 300.0e-6, "eps_r": 11.45 },
                    { "thickness_m": 300.0e-6, "eps_r": 1.0 }
                ],
                "f_min_hz": 1.0e9,
                "f_max_hz": 15.0e9,
                "band_hz": [3.0e9, 10.0e9]
            }
        }),
    );
    assert_eq!(box_rep["band_clear"], json!(true), "small package box must be mode-free in 3..10 GHz: {box_rep}");

    // 2. Build 3D resonator + feedline with a passive `lumped_element` shunt C (where ImageProm CircuitRom is None)
    cmd(&mut e, "project_new", json!({ "title": "Phase 0 E2E Closure", "dim": 3, "h": 420.0e-6, "ephemeral": true }));
    cmd(
        &mut e,
        "add_box",
        json!({ "name": "si_box", "min": [-1.4e-3, -1.4e-3, -300.0e-6], "max": [1.4e-3, 1.4e-3, 0.0] }),
    );
    cmd(
        &mut e,
        "add_box",
        json!({ "name": "air_box", "min": [-1.4e-3, -1.4e-3, 0.0], "max": [1.4e-3, 1.4e-3, 300.0e-6] }),
    );
    cmd(&mut e, "add_rect", json!({ "name": "p1_2d", "min": [-520.0e-6, -1.4e-3], "max": [-340.0e-6, -0.9e-3] }));
    cmd(&mut e, "add_sheet", json!({ "name": "port1_sheet", "input": "p1_2d", "z": 0.0 }));
    cmd(&mut e, "add_rect", json!({ "name": "feed_2d", "min": [-520.0e-6, -0.9e-3], "max": [-340.0e-6, 0.9e-3] }));
    cmd(&mut e, "add_sheet", json!({ "name": "feed_trace", "input": "feed_2d", "z": 0.0 }));
    cmd(&mut e, "add_rect", json!({ "name": "p2_2d", "min": [-520.0e-6, 0.9e-3], "max": [-340.0e-6, 1.4e-3] }));
    cmd(&mut e, "add_sheet", json!({ "name": "port2_sheet", "input": "p2_2d", "z": 0.0 }));
    cmd(&mut e, "add_rect", json!({ "name": "pad1_2d", "min": [-100.0e-6, -0.9e-3], "max": [500.0e-6, -100.0e-6] }));
    cmd(&mut e, "add_sheet", json!({ "name": "res_pad1", "input": "pad1_2d", "z": 0.0 }));
    cmd(&mut e, "add_rect", json!({ "name": "pad2_2d", "min": [-100.0e-6, 100.0e-6], "max": [500.0e-6, 0.9e-3] }));
    cmd(&mut e, "add_sheet", json!({ "name": "res_pad2", "input": "pad2_2d", "z": 0.0 }));
    cmd(&mut e, "add_rect", json!({ "name": "le_2d", "min": [80.0e-6, -100.0e-6], "max": [320.0e-6, 100.0e-6] }));
    cmd(&mut e, "add_sheet", json!({ "name": "shunt_elem", "input": "le_2d", "z": 0.0 }));
    cmd(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "si", "input": "si_box" }, { "name": "air", "input": "air_box" }] }),
    );

    cmd(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "driven",
            "order": 1,
            "study_params": {
                "f_min": 3.0e9,
                "f_max": 10.0e9,
                "n_points": 61,
                "sweep_mode": "adaptive_aaa",
                "aaa_tol": 1e-3,
                "max_hdm_solves": 16
            }
        }),
    );
    cmd(&mut e, "set_material", json!({ "physics": "ems", "region": "si", "material": { "eps_r": 11.45 } }));
    cmd(&mut e, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
    cmd(&mut e, "add_condition", json!({ "physics": "ems", "on": "feed_trace", "kind": "pec", "params": {} }));
    cmd(&mut e, "add_condition", json!({ "physics": "ems", "on": "res_pad1", "kind": "pec", "params": {} }));
    cmd(&mut e, "add_condition", json!({ "physics": "ems", "on": "res_pad2", "kind": "pec", "params": {} }));
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "port1_sheet", "kind": "lumped_port", "params": { "name": "p1", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] } }),
    );
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "port2_sheet", "kind": "lumped_port", "params": { "name": "p2", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] } }),
    );
    cmd(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "shunt_elem", "kind": "lumped_element", "params": { "name": "lc_shunt", "l_h": 15.0e-9, "c_f": 50.0e-15, "direction": [0.0, 1.0, 0.0] } }),
    );

    cmd(&mut e, "solve_run", json!({ "physics": "ems" }));
    let res = &e.result("ems").unwrap().0;
    assert!(nyx_physics::CircuitRom::of(res).is_none(), "lumped_element disables intrusive ImageProm CircuitRom");
    let pd = nyx_physics::DrivenPortData::of(res).expect("DrivenPortData present");
    assert_eq!(pd.freqs_hz.len(), 61);
    assert!(pd.hdm_solves <= 16, "expected AAA <= 16 HDM solves on 61-pt grid, got {}", pd.hdm_solves);

    // 3. Close the quantization loop via Phase 0A through epr, hamiltonian, and circuit_quantize
    let epr_rep = cmd(
        &mut e,
        "analyse",
        json!({
            "analysis": "epr",
            "physics": "ems",
            "params": { "ej_hz_override": { "p1": 15.0e9 }, "vf_order": 8 }
        }),
    );
    assert!(epr_rep["equipartition_error"].as_f64().unwrap() < 1e-8, "{epr_rep}");

    let ham_rep = cmd(
        &mut e,
        "analyse",
        json!({
            "analysis": "hamiltonian",
            "physics": "ems",
            "params": { "basis": "normal_fock", "ej_hz_override": { "p1": 15.0e9 }, "vf_order": 8 }
        }),
    );
    assert!(!ham_rep["f01_Hz"].as_array().unwrap().is_empty(), "{ham_rep}");

    let cq_rep = cmd(
        &mut e,
        "circuit_quantize",
        json!({
            "from_fem": {
                "em_slot": "ems",
                "junctions": [{ "name": "JJ1", "node_a": "p1", "e_j_GHz": 15.0, "c_j_fF": 2.0 }]
            }
        }),
    );
    assert!(!cq_rep["spectrum"]["f01_hz"].as_array().unwrap().is_empty(), "{cq_rep}");
}
