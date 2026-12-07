// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The axisymmetric eigenfrequency study (`sms`, ADR 68): the envelope, the typed problem and the library entry give the same modes; the
//! study refuses what it cannot say; with an absorbing layer the modes are complex and carry Q, an eigenvalue and a layer fraction.
//! The meshes are rings off the axis (the axis conditions are the kernel's K1, tested elsewhere).
use femcore::mesh::SimplexMesh;
use nyx_physics::*;
use nyx_sms::{Bc, BcKind, Problem, Sms, Study};
use serde_json::json;

/// A ring section `w` wide and `h` high, its inner edge at radius `r0`, as the (r, z) half plane: domain 1 everywhere; `left` is boundary 1.
fn ring(r0: f64, w: f64, h: f64, nx: usize, ny: usize) -> SimplexMesh {
    let flat = femcore::testkit::rect(w, h, nx, ny);
    let mut pts = flat.points.clone();
    for i in 0..flat.n_points() {
        pts[2 * i] += r0;
    }
    SimplexMesh::new(
        2,
        pts,
        flat.cells.clone(),
        flat.cell_labels.clone(),
        flat.facets.clone(),
        flat.facet_labels.clone(),
    )
}

fn exchange(mesh: &SimplexMesh) -> Mesh {
    Mesh::from_solver_mesh(mesh).unwrap()
}

struct Table;
impl LabelResolver for Table {
    fn domains(&self, r: &str) -> Result<Vec<i32>, Error> {
        match r {
            "bar" => Ok(vec![1]),
            "layer" => Ok(vec![2]),
            _ => Err(Error::invalid(format!("no region {r}"))),
        }
    }
    fn boundaries(&self, s: &str) -> Result<Vec<i32>, Error> {
        match s {
            "left" => Ok(vec![1]),
            "bottom" => Ok(vec![2]),
            "top" => Ok(vec![3]),
            "right" => Ok(vec![4]),
            _ => Err(Error::invalid(format!("no selector {s}"))),
        }
    }
}

fn spec(m: i64, f_search: f64) -> ProblemSpec {
    let mut s = ProblemSpec::new("sms", 2, "axisymmetric_eigenfrequency");
    s.study.params = json!({ "n_modes": 4, "f_search": f_search, "azimuthal_order": m });
    s.materials.insert(
        "bar".into(),
        MaterialAssign::Props([("E".to_string(), 70e9), ("nu".to_string(), 0.33), ("rho".to_string(), 2700.0)].into()),
    );
    s.bcs.push(BcSpec { on: "left".into(), kind: "fixed".into(), params: json!({ "ux": 0.0, "uy": 0.0, "uz": 0.0 }) });
    s
}

fn typed(m: i64, f_search: f64) -> Problem {
    let mut p = Problem::new(Study::AxisymmetricEigenfrequency { n_modes: 4, f_search, azimuthal_order: m }, 2);
    for (k, v) in [("E", 70e9), ("nu", 0.33), ("rho", 2700.0)] {
        p.materials.set(1, k, v);
    }
    p.bcs = vec![Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } }];
    p
}

fn frequencies(r: &SolveResult) -> Vec<f64> {
    r.solutions.iter().map(|s| s.value.unwrap()).collect()
}

fn scalar(r: &SolveResult, name: &str) -> Option<f64> {
    r.scalars.iter().find(|(n, _)| n == name).and_then(|(_, v)| match v {
        Scalar::Num(x) => Some(*x),
        _ => None,
    })
}

#[test]
fn the_envelope_the_typed_problem_and_the_library_entry_give_the_same_modes() {
    let mesh = ring(5.0e-3, 1.0e-3, 0.4e-3, 8, 3);
    let ex = exchange(&mesh);
    let table = Table;
    for m in [0i64, 2] {
        let env = Sms.solve(&ex, &spec(m, 0.0), &mut Ctx::new(&table)).unwrap();
        assert_eq!(
            (env.physics.as_str(), env.study.as_str(), env.dim, env.order),
            ("sms", "axisymmetric_eigenfrequency", 2, 2)
        );
        assert_eq!(env.dofs, 3 * mesh.n_dofs(2));
        let typ = nyx_sms::run(&ex, &typed(m, 0.0), &femcore::progress::Progress::new()).unwrap();
        // the library entry reads the plain eigenfrequency study and takes m as an argument
        let mut plain = typed(m, 0.0);
        plain.study = Study::Eigenfrequency { n_modes: 4, f_search: 0.0 };
        let (lib, _) = nyx_sms::solve_solid_axisym(&mesh, &plain, m as f64).unwrap();
        assert_eq!(frequencies(&env), frequencies(&typ), "m = {m}: envelope against typed problem");
        assert_eq!(frequencies(&typ), frequencies(&lib), "m = {m}: typed problem against library entry");
        assert!(frequencies(&env).iter().all(|f| *f > 0.0));
        assert!(env.log.iter().any(|l| l.contains(&format!("azimuthal order m = {m}"))), "{:?}", env.log);
        // every mode has an eigenvalue [Re f, Im f] and a layer fraction of 0 (no layer)
        for (j, s) in env.solutions.iter().enumerate() {
            let [re, im] = s.eigenvalue.expect("eigenvalue");
            assert_eq!(Some(re), s.value);
            assert!(im.abs() < 1e-8 * re, "a lossless ring has a real frequency, got Im f = {im}");
            assert_eq!(scalar(&env, &format!("layer fraction {}", j + 1)), Some(0.0));
        }
    }
}

#[test]
fn an_absorbing_layer_makes_the_modes_complex_with_q_and_a_layer_fraction() {
    // the outer part of the ring section is a layer (domain 2, absorbing towards +r)
    let mut mesh = ring(5.0e-3, 2.0e-3, 0.4e-3, 16, 3);
    for ci in 0..mesh.n_cells() {
        let v = mesh.cell(ci);
        let xc = (0..3).map(|k| mesh.point(v[k] as usize)[0]).sum::<f64>() / 3.0;
        mesh.cell_labels[ci] = if xc > 6.0e-3 { 2 } else { 1 };
    }
    let ex = exchange(&mesh);
    let table = Table;
    let mut s = spec(0, 0.0);
    s.materials.insert(
        "layer".into(),
        MaterialAssign::Props([("E".to_string(), 70e9), ("nu".to_string(), 0.33), ("rho".to_string(), 2700.0)].into()),
    );
    s.bcs.push(BcSpec {
        on: "layer".into(),
        kind: "pml".into(),
        params: json!({ "x": "plus", "strength": 3.0, "order": 2.0 }),
    });
    let r = Sms.solve(&ex, &s, &mut Ctx::new(&table)).unwrap();
    let mut seen_lossy = false;
    for (j, sol) in r.solutions.iter().enumerate() {
        let [re, im] = sol.eigenvalue.expect("eigenvalue");
        assert_eq!(Some(re), sol.value);
        let lf = scalar(&r, &format!("layer fraction {}", j + 1)).expect("layer fraction");
        assert!((0.0..=1.0).contains(&lf), "layer fraction {lf}");
        println!("mode {}: f = {re:.6e} {im:+.3e}i Hz, layer fraction {lf:.3}", j + 1);
        if im != 0.0 {
            seen_lossy = true;
            let q = scalar(&r, &format!("Q{}", j + 1)).expect("Q");
            assert!((q - re / (2.0 * im.abs())).abs() < 1e-9 * q.abs());
        }
    }
    assert!(seen_lossy, "no mode got an imaginary part from the layer");
    // some mode puts weight in the layer
    let fr: Vec<f64> = (1..=r.solutions.len()).map(|j| scalar(&r, &format!("layer fraction {j}")).unwrap()).collect();
    assert!(fr.iter().cloned().fold(0.0, f64::max) > 0.0, "{fr:?}");
}

#[test]
fn the_study_refuses_what_it_cannot_say() {
    let ring_mesh = ring(5.0e-3, 1.0e-3, 0.4e-3, 6, 2);
    let table = Table;
    let solve = |mesh: &SimplexMesh, s: &ProblemSpec| Sms.solve(&exchange(mesh), s, &mut Ctx::new(&table));
    let with = |kind: &str, on: &str, params: serde_json::Value| {
        let mut s = spec(0, 0.0);
        s.bcs.push(BcSpec { on: on.into(), kind: kind.into(), params });
        s
    };
    // 3D mesh
    let block = femcore::testkit::block(1.0, 0.5, 0.4, 3, 2, 2);
    let e = solve(&block, &spec(0, 0.0)).unwrap_err();
    assert!(e.to_string().contains("2D"), "{e}");
    // a mesh in x < 0
    let flat = femcore::testkit::rect(1.0e-3, 0.4e-3, 4, 2);
    let mut pts = flat.points.clone();
    for i in 0..flat.n_points() {
        pts[2 * i] -= 0.5e-3;
    }
    let neg = SimplexMesh::new(
        2,
        pts,
        flat.cells.clone(),
        flat.cell_labels.clone(),
        flat.facets.clone(),
        flat.facet_labels.clone(),
    );
    let e = solve(&neg, &spec(0, 0.0)).unwrap_err();
    assert!(e.to_string().contains("x >= 0"), "{e}");
    // a load or a Floquet pair is rejected; a low-reflecting boundary requires f_search > 0 and works through Sms + nyx_sms::run
    let e = solve(&ring_mesh, &with("load", "right", json!({ "traction": [0.0, 0.0, -1e5] }))).unwrap_err();
    assert!(e.to_string().contains("static"), "{e}");
    let e = solve(&ring_mesh, &with("periodic", "left", json!({ "dest": "right", "phase": 0.5 }))).unwrap_err();
    assert!(e.to_string().contains("Floquet"), "{e}");
    let e = solve(&ring_mesh, &with("low_reflecting", "right", json!({}))).unwrap_err();
    assert!(e.to_string().contains("search frequency"), "{e}");
    // with f_search > 0, low_reflecting damps outgoing cylindrical waves in both Sms::solve and nyx_sms::run
    let mut s_lrb = spec(0, 200e3);
    s_lrb.bcs.push(BcSpec { on: "right".into(), kind: "low_reflecting".into(), params: json!({}) });
    let r_lrb = solve(&ring_mesh, &s_lrb).unwrap();
    assert!(r_lrb.solutions.iter().any(|s| s.eigenvalue.is_some_and(|e| e[0] > 0.0 && e[1] > 0.0)));
    // the typed problem also accepts LowReflecting when f_search > 0
    let mut p = typed(0, 200e3);
    p.bcs.push(Bc { labels: vec![4], kind: BcKind::LowReflecting });
    let r_typed = nyx_sms::run(&exchange(&ring_mesh), &p, &femcore::progress::Progress::new()).unwrap();
    assert!(r_typed.solutions.iter().any(|s| s.eigenvalue.is_some_and(|e| e[0] > 0.0 && e[1] > 0.0)));
    // and a good one passes, so the refusals above are about their own cause
    solve(&ring_mesh, &spec(0, 0.0)).unwrap();
}

#[test]
fn the_study_is_listed_with_its_three_parameters_and_sizes_like_an_eigenfrequency_study() {
    let sd = Sms.studies().into_iter().find(|s| s.kind == "axisymmetric_eigenfrequency").expect("study");
    assert_eq!(sd.dims, Dims::Two);
    let names: Vec<&str> = sd.params.iter().map(|p| p.name.as_str()).collect();
    assert_eq!(names, ["n_modes", "f_search", "azimuthal_order", "prestress", "damping", "min_freq_hz", "solver"]);
    assert!(!Sms.fields("axisymmetric_eigenfrequency").is_empty());
    // physics-driven sizing: a search frequency gives a wavelength per active region; none gives nothing
    let sz = Sms.sizing(&spec(0, 715e6), None);
    assert!(sz.wavelengths.contains_key("bar"), "{:?}", sz.wavelengths);
    assert!(Sms.sizing(&spec(0, 0.0), None).wavelengths.is_empty());
}

// ---- bodies that touch the axis (K1 of ADR 69), through the study -------------------------------------------------------------------------

/// `J_n(x)` by the periodic trapezoid rule (spectrally accurate), as in `axisym_axis.rs`.
fn bessel(n: i32, x: f64) -> f64 {
    let steps = 400;
    (0..steps)
        .map(|k| {
            let t = 2.0 * std::f64::consts::PI * k as f64 / steps as f64;
            (n as f64 * t - x * t.sin()).cos()
        })
        .sum::<f64>()
        / steps as f64
}

/// A thin solid disk (mesh from the axis, z from `-t/2` to `t/2`), domain 1, nothing fixed.
fn disk(rr: f64, t: f64) -> SimplexMesh {
    let h = t / 2.0;
    let m = femcore::testkit::parts_mesh(&[femcore::testkit::part(0.0, -t / 2.0, rr, t / 2.0, 1, Some(h))], h);
    SimplexMesh::new(2, m.points, m.cells, m.cell_labels, m.facets, m.facet_labels)
}

#[test]
fn a_solid_disk_touching_the_axis_is_solved_by_the_study_and_matches_the_contour_closed_form() {
    let (e, nu, rho, rr, t) = (70e9_f64, 0.33_f64, 2700.0_f64, 1.0e-3_f64, 2.0e-5_f64);
    // first root of lambda J0(lambda) / J1(lambda) = 1 - nu by bisection on (1, 3), then f = lambda / (2 pi R) sqrt(E / (rho (1 - nu^2)))
    let g = |x: f64| x * bessel(0, x) / bessel(1, x) - (1.0 - nu);
    let (mut a, mut b) = (1.0_f64, 3.0_f64);
    for _ in 0..60 {
        let mid = 0.5 * (a + b);
        if g(a) * g(mid) <= 0.0 {
            b = mid;
        } else {
            a = mid;
        }
    }
    let want = 0.5 * (a + b) / (2.0 * std::f64::consts::PI * rr) * (e / (rho * (1.0 - nu * nu))).sqrt();
    let mesh = disk(rr, t);
    let ex = exchange(&mesh);
    let table = Table;
    let mut s = spec(0, want);
    s.bcs.clear();
    let env = Sms.solve(&ex, &s, &mut Ctx::new(&table)).unwrap();
    let mut p = typed(0, want);
    p.bcs.clear();
    let typ = nyx_sms::run(&ex, &p, &femcore::progress::Progress::new()).unwrap();
    let mut plain = p.clone();
    plain.study = Study::Eigenfrequency { n_modes: 4, f_search: want };
    let (lib, _) = nyx_sms::solve_solid_axisym(&mesh, &plain, 0.0).unwrap();
    assert_eq!(frequencies(&env), frequencies(&typ));
    assert_eq!(frequencies(&typ), frequencies(&lib));
    let got = frequencies(&env).into_iter().min_by(|a, b| (a - want).abs().total_cmp(&(b - want).abs())).unwrap();
    println!("disk on the axis through the study: {got:.6e} Hz against the contour closed form {want:.6e} Hz");
    assert!((got / want - 1.0).abs() < 1e-3, "{got} against {want}");
    assert!(
        env.log.iter().any(|l| l.to_lowercase().contains("axis")),
        "the log names the axis condition: {:?}",
        env.log
    );
}

#[test]
fn piezo_axisymmetric_supports_low_reflecting_boundary_r6b() {
    let ring_mesh = ring(5.0e-3, 1.0e-3, 0.4e-3, 6, 2);
    let mut p = typed(0, 200e3);
    p.piezoelectric = nyx_sms::PiezoMode::On;
    p.materials.default.insert("eps_r".into(), 9.0);
    p.bcs.push(Bc { labels: vec![1], kind: BcKind::Ground });
    p.bcs.push(Bc { labels: vec![4], kind: BcKind::LowReflecting });
    let r = nyx_sms::run(&exchange(&ring_mesh), &p, &femcore::progress::Progress::new()).unwrap();
    assert!(
        r.solutions.iter().any(|sol| sol.eigenvalue.is_some_and(|e| e[0] > 0.0 && e[1] > 0.0)),
        "expected damped complex eigenmodes from axisymmetric piezo LRB"
    );
}

/// Builds a convex half-circle sphere cross-section (`r >= 0, z in [-R, R]`) with CCW triangles.
fn sphere_half_mesh(radius: f64, nr: usize, nt: usize) -> SimplexMesh {
    let mut pts = Vec::with_capacity(2 * (1 + nr * (nt + 1)));
    pts.push(0.0);
    pts.push(0.0);
    let vid = |ir: usize, it: usize| -> u32 {
        if ir == 0 {
            0
        } else {
            (1 + (ir - 1) * (nt + 1) + it) as u32
        }
    };
    for ir in 1..=nr {
        let rr = radius * (ir as f64) / (nr as f64);
        for it in 0..=nt {
            let th = std::f64::consts::PI * (it as f64) / (nt as f64);
            let r = if it == 0 || it == nt { 0.0 } else { rr * th.sin() };
            let z = rr * th.cos();
            pts.push(r);
            pts.push(z);
        }
    }
    let mut cells = Vec::new();
    let mut cell_labels = Vec::new();
    for it in 0..nt {
        cells.extend_from_slice(&[vid(0, 0), vid(1, it + 1), vid(1, it)]);
        cell_labels.push(1);
    }
    for ir in 1..nr {
        for it in 0..nt {
            let (a, b, c, d) = (vid(ir, it), vid(ir, it + 1), vid(ir + 1, it + 1), vid(ir + 1, it));
            cells.extend_from_slice(&[a, b, c]);
            cell_labels.push(1);
            cells.extend_from_slice(&[a, c, d]);
            cell_labels.push(1);
        }
    }
    let mut facets = Vec::new();
    let mut facet_labels = Vec::new();
    for it in 0..nt {
        facets.extend_from_slice(&[vid(nr, it), vid(nr, it + 1)]);
        facet_labels.push(1);
    }
    facets.extend_from_slice(&[vid(0, 0), vid(1, 0)]);
    facet_labels.push(2);
    facets.extend_from_slice(&[vid(1, nt), vid(0, 0)]);
    facet_labels.push(2);
    for ir in 1..nr {
        facets.extend_from_slice(&[vid(ir, 0), vid(ir + 1, 0)]);
        facet_labels.push(2);
        facets.extend_from_slice(&[vid(ir + 1, nt), vid(ir, nt)]);
        facet_labels.push(2);
    }
    SimplexMesh::new(2, pts, cells, cell_labels, facets, facet_labels)
}

#[test]
fn ax_6_axisymmetric_sphere_classifies_toroidal_and_spheroidal_modes() {
    let mesh = sphere_half_mesh(0.01, 6, 16);
    let ex = exchange(&mesh);

    let text_scalar = |r: &SolveResult, name: &str| -> Option<String> {
        r.scalars.iter().find(|(n, _)| n == name).and_then(|(_, v)| match v {
            Scalar::Text(s) => Some(s.clone()),
            _ => None,
        })
    };

    // M = 0 sphere: search around T_{1,2}^0 (~125 kHz) and S_{1,2}^0 (~132 kHz)
    let mut p0 =
        Problem::new(Study::AxisymmetricEigenfrequency { n_modes: 4, f_search: 120.0e3, azimuthal_order: 0 }, 2);
    for (k, v) in [("E", 70e9), ("nu", 0.30), ("rho", 2700.0)] {
        p0.materials.set(1, k, v);
    }
    p0.min_freq_hz = 50.0e3;
    let r0 = nyx_sms::run(&ex, &p0, &femcore::progress::Progress::new()).unwrap();
    let mut saw_tor_m0 = false;
    let mut saw_sph_m0 = false;
    for j in 1..=r0.solutions.len() {
        let cls = text_scalar(&r0, &format!("mode class {j}")).expect("mode class");
        let par = text_scalar(&r0, &format!("axial parity {j}")).expect("axial parity");
        let ts = scalar(&r0, &format!("toroidal share {j}")).expect("toroidal share");
        let ls = scalar(&r0, &format!("longitudinal share {j}")).expect("longitudinal share");
        assert!(matches!(par.as_str(), "symmetric" | "antisymmetric" | "mixed"));
        if cls == "toroidal" {
            saw_tor_m0 = true;
            assert!(ls < 0.02, "toroidal mode should be nearly divergence-free, got long={ls}");
            let ang = scalar(&r0, &format!("angular order {j}")).expect("angular order");
            assert!(ang >= 1.0, "toroidal angular order must be >= 1, got {ang}");
        } else if matches!(cls.as_str(), "spheroidal" | "quasi-longitudinal") {
            saw_sph_m0 = true;
            assert!(ts < 0.25, "spheroidal mode should have low toroidal share, got {ts}");
        }
    }
    assert!(saw_tor_m0 && saw_sph_m0, "M=0 sphere must expose both toroidal and spheroidal families");

    // M = 2 sphere: toroidal and spheroidal modes BOTH mix u_r, u_z, u_theta, yet classification separates them
    let mut p2 = p0.clone();
    p2.study = Study::AxisymmetricEigenfrequency { n_modes: 4, f_search: 125.0e3, azimuthal_order: 2 };
    let r2 = nyx_sms::run(&ex, &p2, &femcore::progress::Progress::new()).unwrap();
    let mut saw_tor_m2 = false;
    let mut saw_sph_m2 = false;
    for j in 1..=r2.solutions.len() {
        let cls = text_scalar(&r2, &format!("mode class {j}")).expect("mode class");
        let ts = scalar(&r2, &format!("toroidal share {j}")).expect("toroidal share");
        let sr = scalar(&r2, &format!("spheroidal radial share {j}")).expect("spheroidal radial share");
        let rn = scalar(&r2, &format!("radial nodes {j}")).expect("radial nodes");
        assert!(rn >= 0.0 && rn.is_finite());
        if cls == "toroidal" {
            saw_tor_m2 = true;
            assert!(ts > 0.5 && sr < 0.15, "M=2 toroidal mismatch: ts={ts}, sr={sr}");
        } else if matches!(cls.as_str(), "spheroidal" | "quasi-longitudinal") {
            saw_sph_m2 = true;
            assert!(ts < 0.20, "M=2 spheroidal mismatch: ts={ts}");
        }
    }
    assert!(saw_tor_m2 && saw_sph_m2, "M=2 sphere must cleanly separate toroidal vs spheroidal families");
}
