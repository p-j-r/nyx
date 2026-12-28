// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The unified meshing interface: the simple and the adaptive mesher make meshes of the same model with the same names and labels, and
//! the adaptive one puts its boundary and interface vertices on the exact curves of the geometry.
use femcore::mesh::quality::mesh_quality;
use femcore::meshing::geomdrive::{evaluate, mesh_geom_2d, GeomMeshOpts};
use femcore::meshing::{mesh_model, Adaptive, MeshPlan, Mesher};
use geom::model::{Model, RegionKind};
use std::collections::BTreeSet;

fn disk(r: f64) -> Model {
    let mut m = Model::new_2d();
    let d = m.circle("disk", (0.0, 0.0), r);
    m.overlay(&[("disk", d)]);
    m
}

/// A core disk in a square cladding: one curved interface, one straight outer boundary.
fn core_in_clad(r: f64) -> Model {
    let mut m = Model::new_2d();
    let clad = m.rect("clad", (-1.0, -1.0), (1.0, 1.0));
    let core = m.circle("core", (0.0, 0.0), r);
    m.overlay_full(
        &[
            ("clad", clad, RegionKind::Material, None),
            ("core", core, RegionKind::Material, None),
        ],
        &[],
    );
    m
}

fn area(mesh: &femcore::mesh::SimplexMesh, label: Option<i32>) -> f64 {
    (0..mesh.n_cells())
        .filter(|&c| label.is_none_or(|l| mesh.cell_labels[c] == l))
        .map(|c| {
            let v = mesh.cell(c);
            let p = |i: usize| {
                (
                    mesh.points[2 * v[i] as usize],
                    mesh.points[2 * v[i] as usize + 1],
                )
            };
            let (a, b, c) = (p(0), p(1), p(2));
            0.5 * ((b.0 - a.0) * (c.1 - a.1) - (c.0 - a.0) * (b.1 - a.1)).abs()
        })
        .sum()
}

fn labels(mesh: &femcore::mesh::SimplexMesh) -> (BTreeSet<i32>, BTreeSet<i32>) {
    (
        mesh.cell_labels.iter().copied().collect(),
        mesh.facet_labels.iter().copied().collect(),
    )
}

#[test]
fn the_simple_mesher_through_the_interface_is_the_old_path() {
    let m = core_in_clad(0.4);
    let a = mesh_model(&m.list, &MeshPlan::simple(0.15)).unwrap();
    let b = mesh_geom_2d(evaluate(&m.list).unwrap(), &GeomMeshOpts::new(0.15)).unwrap();
    assert_eq!(a.mesh.cells, b.mesh.cells);
    assert_eq!(a.mesh.points, b.mesh.points);
    assert_eq!(a.mesh.facet_labels, b.mesh.facet_labels);
}

#[test]
fn adaptation_keeps_names_labels_and_geometry_vertices() {
    let m = core_in_clad(0.4);
    let simple = mesh_model(&m.list, &MeshPlan::simple(0.2)).unwrap();
    let adapted = mesh_model(&m.list, &MeshPlan::adaptive(0.2, 0.5)).unwrap();
    assert_eq!(
        labels(&simple.mesh),
        labels(&adapted.mesh),
        "the same domain and boundary numbers"
    );
    assert_eq!(simple.domain("core"), adapted.domain("core"));
    assert!(
        adapted.mesh.n_cells() > 2 * simple.mesh.n_cells(),
        "{} vs {}",
        adapted.mesh.n_cells(),
        simple.mesh.n_cells()
    );
    // the four corners of the cladding are still vertices
    for c in [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]] {
        assert!(
            (0..adapted.mesh.n_points()).any(|i| (adapted.mesh.points[2 * i] - c[0])
                .hypot(adapted.mesh.points[2 * i + 1] - c[1])
                < 1e-12),
            "corner {c:?} lost"
        );
    }
    // the outside is still the square
    assert!((area(&adapted.mesh, None) - 4.0).abs() < 1e-12);
}

#[test]
fn adapted_interface_vertices_lie_on_the_circle_and_the_core_area_converges() {
    let r = 0.4;
    let m = core_in_clad(r);
    // a coarse chord polygon on purpose: max_dev h/4
    let mut plan = MeshPlan::adaptive(0.25, 0.4);
    plan.opts.max_dev = Some(0.25 / 4.0);
    let simple_plan = MeshPlan {
        mesher: Mesher::Simple,
        ..plan.clone()
    };
    let simple = mesh_model(&m.list, &simple_plan).unwrap();
    let adapted = mesh_model(&m.list, &plan).unwrap();
    let core = adapted.domain("core").unwrap();
    // every vertex between the two domains is on the circle
    let mut on_interface = vec![false; adapted.mesh.n_points()];
    let mut seen = std::collections::HashMap::new();
    for c in 0..adapted.mesh.n_cells() {
        let v = adapted.mesh.cell(c);
        for k in 0..3 {
            let e = (v[k].min(v[(k + 1) % 3]), v[k].max(v[(k + 1) % 3]));
            seen.entry(e)
                .or_insert_with(Vec::new)
                .push(adapted.mesh.cell_labels[c]);
        }
    }
    for ((a, b), ls) in &seen {
        if ls.len() == 2 && ls[0] != ls[1] {
            on_interface[*a as usize] = true;
            on_interface[*b as usize] = true;
        }
    }
    let mut n = 0;
    for (i, on) in on_interface.iter().enumerate() {
        if *on {
            n += 1;
            let rr = adapted.mesh.points[2 * i].hypot(adapted.mesh.points[2 * i + 1]);
            assert!((rr - r).abs() < 1e-9, "interface vertex at radius {rr}");
        }
    }
    assert!(n > 20, "only {n} interface vertices");
    // the core area is closer to the disk than the coarse chord polygon
    let exact = std::f64::consts::PI * r * r;
    let e_simple = (area(&simple.mesh, simple.domain("core")) - exact).abs();
    let e_adapted = (area(&adapted.mesh, Some(core)) - exact).abs();
    assert!(
        e_adapted < 0.5 * e_simple,
        "area error {e_adapted} vs {e_simple}"
    );
    let q = mesh_quality_of(&adapted.mesh);
    assert!(q > 0.2, "worst triangle quality {q}");
}

fn mesh_quality_of(mesh: &femcore::mesh::SimplexMesh) -> f64 {
    let a = femcore::adapt::work::simplex_to_adapt::<2>(mesh).unwrap();
    mesh_quality(&a, None).min
}

#[test]
fn the_adaptive_mesher_is_deterministic() {
    let m = core_in_clad(0.4);
    let a = mesh_model(&m.list, &MeshPlan::adaptive(0.2, 0.5)).unwrap();
    let b = mesh_model(&m.list, &MeshPlan::adaptive(0.2, 0.5)).unwrap();
    assert_eq!(a.mesh.cells, b.mesh.cells);
    assert_eq!(a.mesh.points, b.mesh.points);
}

#[test]
fn a_cell_cap_is_reported_and_leaves_a_valid_mesh() {
    let m = disk(0.5);
    let mut plan = MeshPlan::adaptive(0.2, 0.05);
    plan.mesher = Mesher::Adaptive(Adaptive {
        scale: 0.05,
        max_cells: Some(3000),
        ..Adaptive::default()
    });
    let (g, rep) =
        femcore::meshing::mesh_evaluated_report(evaluate(&m.list).unwrap(), &plan).unwrap();
    let rep = rep.unwrap();
    assert!(rep.capped);
    assert!(g.mesh.n_cells() > 0);
}

// ------------------------------------------------------------------ estimator and loop

use femcore::adapt::estimate::recovered_hessians;

#[test]
fn the_recovered_hessian_of_a_quadratic_is_its_constant_hessian() {
    // u = x^2 + 3 z^2 + x z has the Hessian [[2, 1], [1, 6]] (positive definite, so its absolute value is itself)
    let m = Model::new_2d();
    let mut m = m;
    let r = m.rect("plate", (0.0, 0.0), (1.0, 1.0));
    m.overlay(&[("plate", r)]);
    let g = mesh_model(&m.list, &MeshPlan::simple(0.08)).unwrap();
    let u: Vec<f64> = (0..g.mesh.n_points())
        .map(|i| {
            let (x, z) = (g.mesh.points[2 * i], g.mesh.points[2 * i + 1]);
            x * x + 3.0 * z * z + x * z
        })
        .collect();
    let h = recovered_hessians(&g.mesh, &u).unwrap();
    let mut worst: f64 = 0.0;
    let mut n = 0;
    #[allow(clippy::needless_range_loop)]
    for i in 0..g.mesh.n_points() {
        let (x, z) = (g.mesh.points[2 * i], g.mesh.points[2 * i + 1]);
        if x > 0.2 && x < 0.8 && z > 0.2 && z < 0.8 {
            n += 1;
            for (a, b, e) in [(0, 0, 2.0), (0, 1, 1.0), (1, 1, 6.0)] {
                worst = worst.max((h[i][a][b] - e).abs() / e);
            }
        }
    }
    assert!(n > 20);
    assert!(
        worst < 0.1,
        "worst relative error of the interior Hessian {worst}"
    );
}

#[test]
fn recovery_does_not_smear_a_kink_over_an_interface() {
    // u = x on the left, 3x on the right of x = 0: continuous, each side linear. One-sided recovery sees no curvature anywhere.
    let mut m = Model::new_2d();
    let l = m.rect("left", (-1.0, 0.0), (0.0, 1.0));
    let r = m.rect("right", (0.0, 0.0), (1.0, 1.0));
    m.overlay(&[("left", l), ("right", r)]);
    let g = mesh_model(&m.list, &MeshPlan::simple(0.1)).unwrap();
    let u: Vec<f64> = (0..g.mesh.n_points())
        .map(|i| {
            let x = g.mesh.points[2 * i];
            if x > 0.0 {
                3.0 * x
            } else {
                x
            }
        })
        .collect();
    let h = recovered_hessians(&g.mesh, &u).unwrap();
    let on_interface: Vec<usize> = (0..g.mesh.n_points())
        .filter(|&i| g.mesh.points[2 * i].abs() < 1e-12)
        .collect();
    assert!(on_interface.len() > 5);
    for i in on_interface {
        let n = h[i][0][0].abs() + h[i][1][1].abs() + h[i][0][1].abs();
        assert!(n < 1e-9, "Hessian {:?} at the interface vertex {i}", h[i]);
    }
}

// ------------------------------------------------------------------ caching

use femcore::meshing::{MeshCache, Reuse};

#[test]
fn the_cache_answers_repeats_and_equal_models_without_meshing() {
    let mut cache = MeshCache::new(4);
    let plan = MeshPlan::simple(0.15);
    let (a, r1) = cache.mesh(&core_in_clad(0.4).list, &plan).unwrap();
    assert!(matches!(r1, Reuse::Meshed { change: None }));
    // a separately built, equal model hits
    let (b, r2) = cache.mesh(&core_in_clad(0.4).list, &plan).unwrap();
    assert_eq!(r2, Reuse::Hit);
    assert_eq!(a.mesh.cells, b.mesh.cells);
    assert_eq!(a.mesh.points, b.mesh.points);
    // a changed radius, and a changed plan, mesh again; the change report says what kind of change it was
    let (_, r3) = cache.mesh(&core_in_clad(0.45).list, &plan).unwrap();
    assert!(matches!(r3, Reuse::Meshed { change: Some(_) }));
    let (_, r4) = cache
        .mesh(&core_in_clad(0.4).list, &MeshPlan::simple(0.2))
        .unwrap();
    assert!(matches!(r4, Reuse::Meshed { .. }));
    assert_eq!(cache.stats.requests, 4);
    assert_eq!(cache.stats.hits, 1);
}

#[test]
fn extruding_through_other_layers_reuses_the_section() {
    use femcore::meshing::mesher::Layer;
    let mut cache = MeshCache::default();
    let plan = MeshPlan::simple(0.2);
    let list = core_in_clad(0.4).list;
    let layers = |t: f64| {
        vec![Layer {
            thickness: t,
            n: 3,
            domain_offset: 0,
            fill: None,
        }]
    };
    let (a, r1) = cache.mesh_extruded(&list, &plan, &layers(1.0)).unwrap();
    let (b, r2) = cache.mesh_extruded(&list, &plan, &layers(2.0)).unwrap();
    assert!(matches!(r1, Reuse::Meshed { .. }));
    assert_eq!(r2, Reuse::Hit);
    assert_eq!(a.mesh.n_cells(), b.mesh.n_cells());
    let top = |g: &femcore::meshing::geomdrive::MeshedGeom| {
        (0..g.mesh.n_points())
            .map(|i| g.mesh.points[3 * i + 1])
            .fold(0.0, f64::max)
    };
    assert!((top(&a) - 1.0).abs() < 1e-12 && (top(&b) - 2.0).abs() < 1e-12);
}

/// Study (run with `--ignored --nocapture`): a 20-point sweep of the SOI wire width, meshed with and without the cache, then the same sweep
/// again as a repeat.
#[test]
#[ignore]
fn cache_sweep_timing() {
    use femcore::testkit::soi::SoiWire;
    let widths: Vec<f64> = (0..20).map(|i| 400e-9 + 10e-9 * i as f64).collect();
    let lists: Vec<_> = widths
        .iter()
        .map(|&w| {
            SoiWire {
                width: w,
                ..SoiWire::default()
            }
            .model()
            .list
        })
        .collect();
    let plan = MeshPlan::simple(0.3e-6);
    let t = std::time::Instant::now();
    for l in &lists {
        mesh_model(l, &plan).unwrap();
    }
    let cold = t.elapsed().as_secs_f64();
    let mut cache = MeshCache::new(32);
    let t = std::time::Instant::now();
    for l in &lists {
        cache.mesh(l, &plan).unwrap();
    }
    let first = t.elapsed().as_secs_f64();
    let t = std::time::Instant::now();
    for l in &lists {
        cache.mesh(l, &plan).unwrap();
    }
    let again = t.elapsed().as_secs_f64();
    eprintln!("20 widths: no cache {cold:.3}s; cache first pass {first:.3}s (eval {:.3}s, mesh {:.3}s); repeat {again:.4}s", cache.stats.eval_seconds, cache.stats.mesh_seconds);
}

// ---------------------------------------------------------------- structured absorbing layers

/// A two-material box with an absorbing frame of thickness 0.5 and four layers, window x in [-1.5, 1.5], z in [-0.5, 0.8].
fn boxed_pml() -> Model {
    let mut m = Model::new_2d();
    let air = m.rect("air", (-2.0, -1.0), (2.0, 1.3));
    let sub = m.rect("sub", (-2.0, -1.0), (2.0, 0.0));
    let win = m.rect("window", (-1.5, -0.5), (1.5, 0.8));
    m.overlay(&[("air", air), ("sub", sub)]);
    m.pml("pml", win, &[], 0.5, 4.0, 2.0);
    m
}

fn label_areas(mesh: &femcore::mesh::SimplexMesh) -> std::collections::BTreeMap<i32, f64> {
    mesh.cell_labels
        .iter()
        .copied()
        .collect::<BTreeSet<_>>()
        .into_iter()
        .map(|l| (l, area(mesh, Some(l))))
        .collect()
}

fn mixed_label_areas(
    md: &femcore::mesh::MixedDiscretisation,
) -> std::collections::BTreeMap<i32, f64> {
    let cm = md.to_cell_mesh::<2>().unwrap();
    let mut out = std::collections::BTreeMap::new();
    for c in 0..cm.n_cells() {
        *out.entry(cm.label[c]).or_insert(0.0) += cm.measure(c);
    }
    out
}

fn structured(plan: MeshPlan) -> MeshPlan {
    MeshPlan {
        pml: femcore::meshing::PmlMode::Structured,
        ..plan
    }
}

fn inline_pml(plan: MeshPlan) -> MeshPlan {
    MeshPlan {
        pml: femcore::meshing::PmlMode::Inline,
        ..plan
    }
}

#[test]
fn structured_layers_have_the_labels_areas_and_walls_of_the_inline_ones() {
    let m = boxed_pml();
    let inline = mesh_model(&m.list, &inline_pml(MeshPlan::simple(0.25))).unwrap();
    let st = mesh_model(&m.list, &structured(MeshPlan::simple(0.25))).unwrap();
    // Default `MeshPlan::simple` (`PmlMode::Auto`) selects structured layers automatically
    let auto_st = mesh_model(&m.list, &MeshPlan::simple(0.25)).unwrap();
    let st_md = st.discretise_mixed().unwrap();
    let auto_md = auto_st.discretise_mixed().unwrap();
    st_md.check().unwrap();
    assert_eq!(auto_md.cell_conn, st_md.cell_conn);
    // the same names mean the same numbers, and each piece fills the same area
    assert_eq!(st.labels, inline.labels);
    let (ai, as_) = (label_areas(&inline.mesh), mixed_label_areas(&st_md));
    assert_eq!(
        ai.keys().collect::<Vec<_>>(),
        as_.keys().collect::<Vec<_>>()
    );
    for (l, a) in &ai {
        assert!(
            (a - as_[l]).abs() < 1e-9 * 16.0,
            "label {l}: inline {a} structured {}",
            as_[l]
        );
    }
    assert!(
        !st.domains("air*").is_empty()
            && st.pml_materials(3.0).len() == inline.pml_materials(3.0).len()
    );
    // every outer edge has one facet, interior edges only when separating distinct domains (P3), and the facets carry the inline mesh's labels
    let mut owners: std::collections::HashMap<(u32, u32), Vec<i32>> =
        std::collections::HashMap::new();
    for c in 0..st_md.n_cells() {
        let v = st_md.cell(c);
        let nv = v.len();
        let dom = st_md.cell_labels[c];
        for k in 0..nv {
            let (a, b) = (v[k].min(v[(k + 1) % nv]), v[k].max(v[(k + 1) % nv]));
            owners.entry((a, b)).or_default().push(dom);
        }
    }
    let mut seen = BTreeSet::new();
    let mut st_outer = BTreeSet::new();
    for f in 0..st_md.n_facets() {
        let v = st_md.facet(f);
        let key = (v[0].min(v[1]), v[0].max(v[1]));
        let cell_doms = &owners[&key];
        assert!(
            cell_doms.len() == 1 || (cell_doms.len() == 2 && cell_doms[0] != cell_doms[1]),
            "a facet on a same-domain interior edge"
        );
        if cell_doms.len() == 1 {
            st_outer.insert(st_md.facet_labels[f]);
        }
        assert!(seen.insert(key), "a facet twice");
    }
    assert_eq!(
        seen.iter().filter(|k| owners[*k].len() == 1).count(),
        owners.values().filter(|o| o.len() == 1).count(),
        "an outer edge without a facet"
    );
    let inline_ext = inline.mesh.exterior_facets();
    let inline_outer: BTreeSet<i32> = (0..inline.mesh.n_facets())
        .filter(|&f| inline_ext[f])
        .map(|f| inline.mesh.facet_labels[f])
        .collect();
    assert_eq!(st_outer, inline_outer, "the same outer boundary numbers");
    let st_all: BTreeSet<i32> = st_md.boundary_labels().into_iter().collect();
    assert!(
        st_all.is_subset(&labels(&inline.mesh).1),
        "structured facet labels are a subset of inline labels"
    );
    // four layers across the thickness on the right: the x coordinates beyond the window are 4 distinct values
    let mut xs: Vec<f64> = (0..st_md.n_points())
        .map(|i| st_md.points[2 * i])
        .filter(|&x| x > 1.5 + 1e-9)
        .collect();
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    xs.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    assert_eq!(xs.len(), 4, "{xs:?}");
    assert!((xs[3] - 2.0).abs() < 1e-12);
    // no cell has non-positive area
    let st_cm = st_md.to_cell_mesh::<2>().unwrap();
    assert!((0..st_cm.n_cells()).all(|c| st_cm.measure(c) > 0.0));
}

#[test]
fn structured_layers_follow_an_adaptive_window() {
    let m = boxed_pml();
    let plan = structured(MeshPlan::adaptive(0.25, 0.5));
    let st = mesh_model(&m.list, &plan).unwrap();
    let st_md = st.discretise_mixed().unwrap();
    st_md.check().unwrap();
    let inline = mesh_model(&m.list, &inline_pml(MeshPlan::adaptive(0.25, 0.5))).unwrap();
    assert_eq!(
        st_md.domain_labels().into_iter().collect::<BTreeSet<_>>(),
        labels(&inline.mesh).0
    );
    let (ai, as_) = (label_areas(&inline.mesh), mixed_label_areas(&st_md));
    for (l, a) in &ai {
        assert!((a - as_[l]).abs() < 1e-8, "label {l}: {a} vs {}", as_[l]);
    }
    // the physical window kept its refinement; the layers are one quad column per boundary edge, so there are far fewer layer cells
    assert!(
        st_md.n_cells() <= inline.mesh.n_cells(),
        "{} vs {}",
        st_md.n_cells(),
        inline.mesh.n_cells()
    );
}

#[test]
fn a_model_without_layers_is_left_alone_and_a_round_window_is_refused() {
    let m = core_in_clad(0.4);
    let plain = mesh_model(&m.list, &MeshPlan::simple(0.2)).unwrap();
    let st = mesh_model(&m.list, &structured(MeshPlan::simple(0.2))).unwrap();
    assert_eq!(plain.mesh.cells, st.mesh.cells);
    // a window with round corners is not a box: the structured builder says so instead of making a bad mesh
    let mut r = Model::new_2d();
    let air = r.rect("air", (-2.0, -2.0), (2.0, 2.0));
    let win = r.circle("window", (0.0, 0.0), 1.2);
    r.overlay(&[("air", air)]);
    r.pml("pml", win, &[], 0.5, 4.0, 2.0);
    let e = mesh_model(&r.list, &structured(MeshPlan::simple(0.25))).err();
    assert!(e.is_some(), "a round window must be refused");
}

/// 3D by sweeping the 2D section: the adapted (and the structured-layer) section extruded along y fills the right volume with positive tets.
#[test]
fn an_adapted_section_extruded_to_3d_has_the_volume_and_the_labels() {
    use femcore::meshing::mesher::Layer;
    let layers = vec![Layer {
        thickness: 0.6,
        n: 3,
        domain_offset: 0,
        fill: None,
    }];
    let vol = |m: &femcore::mesh::SimplexMesh| -> (f64, f64) {
        let (mut total, mut min) = (0.0, f64::INFINITY);
        for c in 0..m.n_cells() {
            let v = m.cell(c);
            let p =
                |i: usize| -> [f64; 3] { std::array::from_fn(|k| m.points[3 * v[i] as usize + k]) };
            let (a, b, c2, d) = (p(0), p(1), p(2), p(3));
            let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            let w = [c2[0] - a[0], c2[1] - a[1], c2[2] - a[2]];
            let x = [d[0] - a[0], d[1] - a[1], d[2] - a[2]];
            let det = u[0] * (w[1] * x[2] - w[2] * x[1]) - u[1] * (w[0] * x[2] - w[2] * x[0])
                + u[2] * (w[0] * x[1] - w[1] * x[0]);
            total += det.abs() / 6.0;
            min = f64::min(min, det.abs() / 6.0);
        }
        (total, min)
    };
    for (name, list, plan) in [
        (
            "adaptive disk",
            core_in_clad(0.4).list,
            MeshPlan::adaptive(0.2, 0.5),
        ),
        (
            "structured layers",
            boxed_pml().list,
            structured(MeshPlan::adaptive(0.25, 0.5)),
        ),
    ] {
        let mut cache = MeshCache::default();
        let (g2, _) = cache.mesh(&list, &plan).unwrap();
        let (g3, _) = cache.mesh_extruded(&list, &plan, &layers).unwrap();
        let (v, min) = vol(&g3.mesh);
        let expect = area(&g2.mesh, None) * 0.6;
        assert!(
            (v - expect).abs() < 1e-9 * expect.max(1.0),
            "{name}: volume {v} vs {expect}"
        );
        assert!(min > 0.0, "{name}: smallest tet {min}");
        assert_eq!(g3.mesh.dim, 3);
        assert_eq!(
            g3.mesh.n_cells(),
            3 * 3 * g2.mesh.n_cells(),
            "{name}: three tets per prism, three layers"
        );
        eprintln!(
            "{name}: {} triangles -> {} tets",
            g2.mesh.n_cells(),
            g3.mesh.n_cells()
        );
    }
}

/// A sweep layer with `fill` takes that one domain number for all its cells (cladding above and below a patterned slab), the other
/// layers keep the section's domains; the offset is not used with a fill.
#[test]
fn a_fill_layer_gives_all_its_cells_one_domain() {
    use femcore::meshing::mesher::Layer;
    let list = core_in_clad(0.4).list;
    let plan = MeshPlan::adaptive(0.2, 0.5);
    let mut cache = MeshCache::default();
    let (g2, _) = cache.mesh(&list, &plan).unwrap();
    let count =
        |m: &femcore::mesh::SimplexMesh, l: i32| m.cell_labels.iter().filter(|&&x| x == l).count();
    let ids: Vec<i32> = {
        let mut v = g2.mesh.cell_labels.clone();
        v.sort_unstable();
        v.dedup();
        v
    };
    assert!(ids.len() >= 2, "the section has two domains: {ids:?}");
    let (a, b) = (ids[0], ids[1]);
    let layers = vec![
        Layer {
            thickness: 0.1,
            n: 2,
            domain_offset: 7,
            fill: Some(a),
        },
        Layer {
            thickness: 0.2,
            n: 3,
            domain_offset: 0,
            fill: None,
        },
        Layer {
            thickness: 0.1,
            n: 1,
            domain_offset: 0,
            fill: Some(a),
        },
    ];
    let (g3, _) = cache.mesh_extruded(&list, &plan, &layers).unwrap();
    let (na, nb) = (count(&g2.mesh, a), count(&g2.mesh, b));
    let all = na + nb;
    // three tetrahedra per prism: the two fill layers (2 + 1 slabs) are domain a everywhere, the middle layer (3 slabs) keeps both
    assert_eq!(
        count(&g3.mesh, b),
        3 * 3 * nb,
        "domain b only in the unfilled layer"
    );
    assert_eq!(
        count(&g3.mesh, a),
        3 * 3 * na + 3 * 3 * all,
        "domain a in the unfilled layer's a part and in both fill layers"
    );
    assert_eq!(
        count(&g3.mesh, a + 7),
        0,
        "the offset of a filled layer is not used"
    );
}

#[test]
fn native_structured_layers_keep_their_quadrilaterals_and_split_to_the_simplex_mesh() {
    use femcore::meshing::pml_geom::{structured_pml, structured_pml_native, Native};
    let m = boxed_pml();
    let start = mesh_model(&m.list, &inline_pml(MeshPlan::simple(0.25))).unwrap();
    let (split, report) = structured_pml(start.clone()).unwrap();
    let Native::Cells(cells, rep2) = structured_pml_native(start).unwrap() else {
        panic!("the model has a Pml")
    };
    assert_eq!(report, rep2);
    use femcore::mesh::cells::CellType;
    let quads: Vec<usize> = (0..cells.n_cells())
        .filter(|&c| cells.types[c] == CellType::Quad)
        .collect();
    let tris: Vec<usize> = (0..cells.n_cells())
        .filter(|&c| cells.types[c] == CellType::Tri)
        .collect();
    assert_eq!(
        quads.len(),
        report.layer_quads,
        "the layers are quadrilaterals"
    );
    assert_eq!(
        tris.len(),
        report.physical_cells,
        "the window stays triangles"
    );
    // `split.mesh` holds the physical triangle core while the uncut mixed view holds triangles + layer quads without splitting
    assert_eq!(split.mesh.n_cells(), tris.len());
    let mixed = split.discretise_mixed().unwrap();
    mixed.check().unwrap();
    assert_eq!(mixed.n_cells(), tris.len() + quads.len());
    assert!(split.into_exchange_mesh().unwrap().discretise().is_err());
    // the layer quadrilaterals have positive area (native order is counter-clockwise: 0, 1, 2, 3) and the labels geom gave the pieces
    for &q in &quads {
        let v = cells.cell(q);
        let (a, b, c, d) = (
            cells.points[v[0] as usize],
            cells.points[v[1] as usize],
            cells.points[v[2] as usize],
            cells.points[v[3] as usize],
        );
        let area = 0.5
            * ((a[0] * b[1] - b[0] * a[1])
                + (b[0] * c[1] - c[0] * b[1])
                + (c[0] * d[1] - d[0] * c[1])
                + (d[0] * a[1] - a[0] * d[1]));
        assert!(
            area > 0.0,
            "quadrilateral {q} has area {area} (counter-clockwise)"
        );
        assert!(mixed.cell_labels.contains(&cells.label[q]));
    }
}

fn build_10_finger_idc_2d() -> Model {
    let mut m = Model::new_2d();
    let host = m.rect("die", (-120e-6, -90e-6), (120e-6, 90e-6));
    let mut overlays: Vec<(&str, geom::model::FeatureId)> = vec![("die", host)];
    let mut names: Vec<String> = Vec::new();
    let finger_w = 6e-6;
    let gap = 4e-6;
    let pitch = finger_w + gap; // 10 um pitch -> 10 fingers span [-48..48] um
    let finger_len = 90e-6;
    for i in 0..10 {
        names.push(format!("finger_{i}"));
    }
    let bus_bot = m.rect("bus_bot", (-55e-6, -68e-6), (55e-6, -56e-6));
    let bus_top = m.rect("bus_top", (-55e-6, 56e-6), (55e-6, 68e-6));
    overlays.push(("bus_bot", bus_bot));
    overlays.push(("bus_top", bus_top));
    for (i, fname) in names.iter().enumerate() {
        let x0 = -48e-6 + (i as f64) * pitch;
        let x1 = x0 + finger_w;
        let (z0, z1) = if i % 2 == 0 {
            (-56e-6, -56e-6 + finger_len)
        } else {
            (56e-6 - finger_len, 56e-6)
        };
        let fid = m.rect(fname, (x0, z0), (x1, z1));
        overlays.push((fname.as_str(), fid));
    }
    m.overlay(&overlays);
    m
}

#[test]
fn ruppert_10_finger_idc_completes_cleanly_and_reports_steiner_cap_warning_or_strict_err() {
    use femcore::meshing::request::{mesh_request, MeshRequest, MesherRequest};

    let idc = build_10_finger_idc_2d();
    let base_req = MeshRequest {
        h: 4.0e-6,
        max_dev: None,
        mesher: MesherRequest::Simple,
        pml_mode: femcore::meshing::request::PmlModeRequest::Auto,
        structured_pml: None,
        waves: None,
        curved: false,
        geom_order: None,
        gap_cells: None,
        z_coarsen: false,
        max_cells: None,
        dz_min: None,
        max_z_slabs: None,
        z_growth_ratio: None,
        max_steiner_multiplier: None,
        strict_mesh: true,
        singular_edges: None,
        quarter_point_xi: None,
        corner_grading: false,
        boundary_layers: None,
        first_layer: None,
        growth_ratio: None,
    };

    // 1. Default Steiner budget on 10-finger IDC completes cleanly with 0 dropped slivers & logs via Progress
    let prog = femcore::progress::Progress::new();
    let (g_ok, rep_ok) = {
        let _guard = femcore::progress::install(&prog);
        mesh_request(&idc.list, &base_req)
            .expect("10-finger IDC with default Steiner budget must pass strict_mesh")
    };
    assert!(
        g_ok.warnings.is_empty(),
        "unexpected MeshedGeom warnings: {:?}",
        g_ok.warnings
    );
    assert!(
        rep_ok.warnings.is_empty(),
        "unexpected MeshReport warnings: {:?}",
        rep_ok.warnings
    );
    let logs = prog.log();
    assert!(
        logs.iter()
            .any(|l| l.contains("complete=true") && l.contains("dropped_slivers=0")),
        "expected Ruppert completion note in progress log, got {logs:?}"
    );
    let total_area = area(&g_ok.mesh, None);
    let expected_area = 240e-6 * 180e-6;
    assert!((total_area - expected_area).abs() < 1e-12 * expected_area);

    // 2. Setting `max_steiner_multiplier = Some(1)` (strict_mesh = false) triggers `!refinement_complete` warning
    let capped_req = MeshRequest {
        max_steiner_multiplier: Some(1),
        strict_mesh: false,
        ..base_req.clone()
    };
    let (g_cap, rep_cap) =
        mesh_request(&idc.list, &capped_req).expect("non-strict capped IDC should return warning");
    assert!(
        !g_cap.warnings.is_empty(),
        "expected warning on MeshedGeom when max_steiner_multiplier=1"
    );
    assert!(
        !rep_cap.warnings.is_empty(),
        "expected warning on MeshReport when max_steiner_multiplier=1"
    );
    assert!(rep_cap
        .warnings
        .iter()
        .any(|w| w.contains("Ruppert refinement stopped before completion")));

    // 3. Setting `max_steiner_multiplier = Some(1)` with `strict_mesh = true` returns Err
    let strict_cap_req = MeshRequest {
        max_steiner_multiplier: Some(1),
        strict_mesh: true,
        ..base_req
    };
    let err = mesh_request(&idc.list, &strict_cap_req)
        .err()
        .expect("strict_mesh=true must fail on incomplete Ruppert");
    assert!(
        err.contains("strict_mesh") && err.contains("refinement_complete=false"),
        "err = {err}"
    );
}

#[test]
fn fill_grid_1000_to_1_ratio_via_geom_completes_under_250ms_and_matches_across_threads() {
    use femcore::meshing::request::{mesh_request, MeshRequest, MesherRequest};
    use geom::expr::Expr;
    use geom::select::Selector;

    let mut m = Model::new_2d();
    let outer = m.rect("outer_die", (-500e-6, -500e-6), (500e-6, 500e-6));
    let inner = m.rect("fine_island", (-1.0e-6, -1.0e-6), (1.0e-6, 1.0e-6));
    m.overlay(&[("outer_die", outer), ("fine_island", inner)]);
    // 1000:1 ratio: h_global = 250 um, fine_island size rule = 0.25 um
    m.size(
        "fine_inner",
        Selector::parse("name(fine_island)").unwrap(),
        Some(Expr::Num(0.25e-6)),
        None,
        None,
    );

    let req = MeshRequest {
        h: 250e-6,
        max_dev: None,
        mesher: MesherRequest::Simple,
        pml_mode: femcore::meshing::request::PmlModeRequest::Auto,
        structured_pml: None,
        waves: None,
        curved: false,
        geom_order: None,
        gap_cells: None,
        z_coarsen: false,
        max_cells: None,
        dz_min: None,
        max_z_slabs: None,
        z_growth_ratio: None,
        max_steiner_multiplier: None,
        strict_mesh: true,
        singular_edges: None,
        quarter_point_xi: None,
        corner_grading: false,
        boundary_layers: None,
        first_layer: None,
        growth_ratio: None,
    };

    let t0 = std::time::Instant::now();
    let (g1, rep1) = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap()
        .install(|| mesh_request(&m.list, &req).unwrap());
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let limit_ms = if std::env::var_os("CI").is_some() {
        1500.0
    } else {
        250.0
    };
    assert!(
        elapsed_ms < limit_ms,
        "1000:1 geom 2D mesh took {elapsed_ms:.2} ms (expected < {limit_ms:.0} ms)"
    );
    assert!(rep1.warnings.is_empty(), "{:?}", rep1.warnings);

    let (g8, _) = rayon::ThreadPoolBuilder::new()
        .num_threads(8)
        .build()
        .unwrap()
        .install(|| mesh_request(&m.list, &req).unwrap());
    assert_eq!(g1.mesh.points, g8.mesh.points);
    assert_eq!(g1.mesh.cells, g8.mesh.cells);
    assert_eq!(g1.mesh.facets, g8.mesh.facets);
}

#[test]
fn rhombic_periodic_cell_matches_slanted_and_horizontal_walls() {
    use femcore::periodic::{match_vertices, nodal_relations};
    use femcore::props::Periodic;
    use geom::select::Selector;

    let a = 0.50e-6_f64;
    let hx = 0.5 * a;
    let hz = 0.5 * 3.0_f64.sqrt() * a;
    let check_model = |tag: &str, m: &Model| {
        for (name, plan) in [
            ("simple", MeshPlan::simple(0.06 * a)),
            ("adaptive", MeshPlan::adaptive(0.06 * a, 0.35)),
        ] {
            let g = mesh_model(&m.list, &plan).unwrap_or_else(|e| panic!("{tag}/{name}: {e}"));
            assert!(
                g.warnings.is_empty(),
                "{tag}/{name} unexpected warnings: {:?}",
                g.warnings
            );
            let check_pair = |src_sel: &str, dst_sel: &str| {
                let src = g.select(src_sel).unwrap();
                let dst = g.select(dst_sel).unwrap();
                let per = Periodic {
                    source: src,
                    dest: dst,
                    phase: 0.37,
                };
                let matched = match_vertices(&g.mesh, &per)
                    .unwrap_or_else(|e| panic!("{tag}/{name} ({src_sel} -> {dst_sel}): {e}"));
                let rels = nodal_relations(&g.mesh, 2, 1, &matched, 0.37)
                    .unwrap_or_else(|e| panic!("{tag}/{name} nodal_relations: {e}"));
                assert!(!rels.is_empty());
            };
            check_pair(
                "outer & normal([-0.8660254037844386, 0, 0.5], 5)",
                "outer & normal([0.8660254037844386, 0, -0.5], 5)",
            );
            check_pair(
                "outer & plane(z = 0)",
                &format!("outer & plane(z = {hz:e})"),
            );
        }
    };

    // 1. Empty 60-degree rhombic primitive cell (isolates slanted Polygon constraint splitting)
    let mut m_empty = Model::new_2d();
    let cell0 = m_empty.polygon("cell", &[(0.0, 0.0), (a, 0.0), (a + hx, hz), (hx, hz)]);
    m_empty.overlay(&[("cell", cell0)]);
    m_empty.periodic(
        "px",
        Selector::parse("outer & normal([-0.8660254037844386, 0, 0.5], 5)").unwrap(),
        Selector::parse("outer & normal([0.8660254037844386, 0, -0.5], 5)").unwrap(),
        (a, 0.0, 0.0),
    );
    m_empty.periodic(
        "pz",
        Selector::parse("outer & plane(z = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(z = {hz:e})")).unwrap(),
        (hx, 0.0, hz),
    );
    check_model("empty_rhombus", &m_empty);

    // 2. 60-degree rhombic primitive cell with off-center circular scatterer & fine region sizing
    let mut m_hole = Model::new_2d();
    let cell1 = m_hole.polygon("cell", &[(0.0, 0.0), (a, 0.0), (a + hx, hz), (hx, hz)]);
    let hole = m_hole.circle("hole", (0.58 * a, 0.42 * hz), 0.18 * a);
    m_hole.overlay(&[("cell", cell1), ("hole", hole)]);
    m_hole.size(
        "hole_fine",
        Selector::Region("hole".into()),
        Some(geom::expr::Expr::Num(0.025 * a)),
        None,
        None,
    );
    m_hole.periodic(
        "px",
        Selector::parse("outer & normal([-0.8660254037844386, 0, 0.5], 5)").unwrap(),
        Selector::parse("outer & normal([0.8660254037844386, 0, -0.5], 5)").unwrap(),
        (a, 0.0, 0.0),
    );
    m_hole.periodic(
        "pz",
        Selector::parse("outer & plane(z = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(z = {hz:e})")).unwrap(),
        (hx, 0.0, hz),
    );
    check_model("scatterer_rhombus", &m_hole);
}

#[test]
fn repro_h1_2_stack_overflow_on_2mb_thread() {
    use femcore::meshing::request::{mesh_request_native, MeshRequest, MesherRequest};
    use geom::expr::Expr;
    use geom::model::{PmlCoordKind, RegionDef};
    use geom::select::Selector;

    let hdl = std::thread::Builder::new()
        .name("worker-1mb".into())
        .stack_size(1024 * 1024)
        .spawn(|| {
            for (h_bnd, mesher) in [
                (0.2, MesherRequest::Simple),
                (0.1, MesherRequest::Simple),
                (
                    0.2,
                    MesherRequest::Adaptive {
                        scale: 1.0,
                        grade: 0.4,
                        max_cells: Some(2_000_000),
                    },
                ),
            ] {
                let mut m = Model::new_3d();
                let outer = m.sphere("outer", (0.0, 0.0, 0.0), 2.0);
                let cube = m.box_("body", (-0.4, -0.4, -0.4), (0.4, 0.4, 0.4));
                let outer_shell = m.difference("outer_d", outer, &[cube]);
                m.overlay_defs(
                    vec![
                        RegionDef {
                            name: "Air".into(),
                            input: outer_shell,
                            kind: RegionKind::Material,
                            pinned_id: None,
                        },
                        RegionDef {
                            name: "Body".into(),
                            input: cube,
                            kind: RegionKind::Material,
                            pinned_id: None,
                        },
                    ],
                    vec![],
                );
                m.absorbing_layer("ie", PmlCoordKind::Spherical, 0.5, 4.0);
                m.size(
                    "s_bnd",
                    Selector::parse("boundary(region(Body))").unwrap(),
                    Some(Expr::Num(h_bnd)),
                    None,
                    None,
                );
                m.size(
                    "s_reg",
                    Selector::Region("Body".into()),
                    Some(Expr::Num(0.4)),
                    None,
                    None,
                );
                let req = MeshRequest {
                    h: 0.4,
                    mesher,
                    ..MeshRequest::default()
                };
                let (ex_mesh, ..) =
                    mesh_request_native(&m.list, &req).expect("H1-2 1MB thread mesh");
                let femcore::mesh::Mesh::D3(cm) = ex_mesh else {
                    panic!("D3")
                };
                assert!(cm.n_cells() > 0);
            }
        })
        .expect("spawn 1MB worker");
    hdl.join()
        .expect("H1-2 worker panicked or overflowed stack");
}

fn assert_all_cells_positive_2d(tag: &str, ex_mesh: &femcore::mesh::Mesh) {
    let femcore::mesh::Mesh::D2(cm) = ex_mesh else {
        panic!("D2")
    };
    assert!(cm.n_cells() > 0, "{tag}: empty mesh");
    for c in 0..cm.n_cells() {
        let meas = cm.measure(c);
        if !(meas.is_finite() && meas > 0.0) {
            let vs = cm.cell(c);
            let pts: Vec<_> = vs.iter().map(|&v| (v, cm.points[v as usize])).collect();
            panic!(
                "{tag}: cell {c} ({:?}, label={}) has non-positive measure {meas:e}, verts={pts:?}, total_cells={}",
                cm.types[c],
                cm.label[c],
                cm.n_cells()
            );
        }
    }
    let md = femcore::mesh::MixedDiscretisation::from_cell_mesh(cm).expect("MixedDiscretisation");
    md.validate_conforming().expect("validate_conforming");
}

#[test]
fn repro_ax_em_2_nanorod_2d_measure() {
    use femcore::meshing::request::{mesh_request_native, MeshRequest, MesherRequest};
    use geom::expr::Expr;
    use geom::model::{Keep, PmlCoordKind};
    use geom::select::Selector;

    for (r_dom, h_rod, h_glob) in [(400e-9, 3e-9, 30e-9), (500e-9, 4e-9, 30e-9)] {
        for mesher in [
            MesherRequest::Simple,
            MesherRequest::Adaptive {
                scale: 1.0,
                grade: 0.4,
                max_cells: Some(2_000_000),
            },
        ] {
            let mut m = Model::new_2d();
            let dom = m.circle("air", (0.0, 0.0), r_dom);
            let rod = m.rect("rod", (0.0, -50e-9), (15e-9, 50e-9));
            m.overlay(&[("air", dom), ("rod", rod)]);
            m.cut("axis", (1.0, 0.0, 0.0), 0.0, Keep::Above);
            m.absorbing_layer("pml", PmlCoordKind::Spherical, 250e-9, 4.0);
            m.size(
                "rod_h",
                Selector::Region("rod".into()),
                Some(Expr::Num(h_rod)),
                None,
                None,
            );
            let req = MeshRequest {
                h: h_glob,
                mesher,
                ..MeshRequest::default()
            };
            let (ex_mesh, ..) =
                mesh_request_native(&m.list, &req).expect("AX-EM-2 nanorod 2D mesh");
            assert_all_cells_positive_2d(&format!("AX-EM-2 r={r_dom:e} h_rod={h_rod:e}"), &ex_mesh);
        }
    }
}

#[test]
fn repro_ax_mech_2_half_circle_boundary_size() {
    use femcore::meshing::request::{mesh_request_native, MeshRequest, MesherRequest};
    use geom::expr::Expr;
    use geom::model::{Keep, PmlCoordKind};
    use geom::select::Selector;

    for with_pml in [false, true] {
        for mesher in [
            MesherRequest::Simple,
            MesherRequest::Adaptive {
                scale: 1.0,
                grade: 0.4,
                max_cells: Some(2_000_000),
            },
        ] {
            let mut m = Model::new_2d();
            let sph = m.circle("sphere", (0.0, 0.0), 10e-6);
            m.overlay(&[("sphere", sph)]);
            m.cut("axis", (1.0, 0.0, 0.0), 0.0, Keep::Above);
            if with_pml {
                m.absorbing_layer("pml", PmlCoordKind::Spherical, 2e-6, 4.0);
            }
            m.size(
                "rim",
                Selector::parse("boundary(region(sphere))").unwrap(),
                Some(Expr::Num(0.05e-6)),
                None,
                None,
            );
            let req = MeshRequest {
                h: 0.5e-6,
                mesher,
                ..MeshRequest::default()
            };
            let (ex_mesh, ..) = mesh_request_native(&m.list, &req)
                .expect("AX-MECH-2 half-circle boundary h=0.05um");
            assert_all_cells_positive_2d(&format!("AX-MECH-2 pml={with_pml}"), &ex_mesh);
        }
    }
}

#[test]
fn repro_ax_mech_1_union_rect_circle_toroid() {
    use femcore::meshing::request::{mesh_request_native, MeshRequest};
    use geom::model::Keep;

    for (z_half, center_r, r_tube) in [
        (1.0e-6, 33.0e-6, 3.5e-6),
        (1.0e-6, 32.5e-6, 3.5e-6),
        (0.8e-6, 33.0e-6, 3.5e-6),
        (1.0e-6, 33.0e-6, 3.35e-6),
    ] {
        let mut m = Model::new_2d();
        let disk = m.rect("disk", (0.0, -z_half), (32.0e-6, z_half));
        let tube = m.circle("tube", (center_r, 0.0), r_tube);
        let tor = m.union("toroid", &[disk, tube]);
        m.overlay(&[("toroid", tor)]);
        m.cut("axis", (1.0, 0.0, 0.0), 0.0, Keep::Above);
        for h in [0.6e-6, 0.35e-6, 0.25e-6, 0.2e-6] {
            let req = MeshRequest {
                h,
                ..MeshRequest::default()
            };
            let (ex_mesh, ..) = mesh_request_native(&m.list, &req).unwrap_or_else(|e| {
                panic!("AX-MECH-1 failed at ({z_half:e}, {center_r:e}, {r_tube:e}, h={h:e}): {e}")
            });
            assert_all_cells_positive_2d("AX-MECH-1", &ex_mesh);
        }
    }
}

#[test]
fn curved_cylinder_and_sliver_healing_produce_valid_2d_meshes() {
    // FR-B-2: Convex cylinder r=15 inside air box across several element sizes (curved chord slivers)
    let mut m = Model::new_2d();
    let air = m.rect("air", (-30.0, -30.0), (30.0, 30.0));
    let cyl = m.circle("cyl", (0.0, 0.0), 15.0);
    m.overlay(&[("air", air), ("cyl", cyl)]);
    for h in [5.0, 3.1, 1.7] {
        let g = mesh_geom_2d(evaluate(&m.list).unwrap(), &GeomMeshOpts::new(h))
            .unwrap_or_else(|e| panic!("2D curved cylinder r=15 failed at h={h}: {e}"));
        assert!(g.mesh.n_cells() > 0);
        g.mesh
            .check()
            .unwrap_or_else(|e| panic!("FR-B-2 cyl h={h} invalid mesh: {e}"));
    }

    // Concave hole inside a union around a circle also stays watertight with no boundary-edge failure
    let mut mh = Model::new_2d();
    let plate = mh.rect("plate", (-20.0, -20.0), (20.0, 20.0));
    let hole = mh.circle("via", (0.0, 0.0), 5.0);
    let plate_cut = mh.difference("plate_cut", plate, &[hole]);
    mh.overlay(&[("plate", plate_cut)]);
    for h in [3.5, 1.8] {
        let gh = mesh_geom_2d(evaluate(&mh.list).unwrap(), &GeomMeshOpts::new(h))
            .unwrap_or_else(|e| panic!("2D circular hole failed at h={h}: {e}"));
        assert!(gh.mesh.n_cells() > 0);
        gh.mesh
            .check()
            .unwrap_or_else(|e| panic!("FR-B-2 hole h={h} invalid mesh: {e}"));
    }
}

#[test]
fn narrow_2d_sheet_gap_warns_by_default_and_refines_under_gap_cells() {
    let mut m = Model::new_2d();
    let box_ = m.rect("box", (-20e-6, -20e-6), (20e-6, 20e-6));
    let s0 = m.segment("s0", (-10e-6, 0.0), (10e-6, 0.0));
    let s1 = m.segment("s1", (-10e-6, 1.0e-6), (10e-6, 1.0e-6));
    m.sheet("bot_plate", s0, 0.0);
    m.sheet("top_plate", s1, 0.0);
    m.overlay(&[("box", box_)]);

    let g_coarse = mesh_geom_2d(evaluate(&m.list).unwrap(), &GeomMeshOpts::new(10e-6)).unwrap();
    assert!(
        g_coarse
            .warnings
            .iter()
            .any(|w| w.contains("narrow 2D gap")),
        "expected narrow 2D gap warning (PCB-A-3), got {:?}",
        g_coarse.warnings
    );

    let mut opts_gap = GeomMeshOpts::new(10e-6);
    opts_gap.gap_cells = Some(3.0);
    let g_fine = mesh_geom_2d(evaluate(&m.list).unwrap(), &opts_gap).unwrap();
    assert!(
        !g_fine.warnings.iter().any(|w| w.contains("narrow 2D gap")),
        "unexpected narrow 2D gap warning when gap_cells=3: {:?}",
        g_fine.warnings
    );
    assert!(g_fine.mesh.n_cells() > g_coarse.mesh.n_cells());
}

#[test]
fn o2_1_size_in_box_refines_locally_in_2d_and_3d_without_global_leakage() {
    use femcore::meshing::request::{mesh_request_native, MeshRequest};
    use geom::select::Selector;

    // 1. 2D: box-scoped size rule refines strictly around (0.4..0.6)^2 while leaving (0..0.2)^2 coarse
    let mut m2 = Model::new_2d();
    m2.param("h_loc", "0.025");
    let sq = m2.rect("sq", (0.0, 0.0), (1.0, 1.0));
    m2.overlay(&[("sq", sq)]);
    m2.size_in_box(
        "box_fine",
        Selector::parse("region(sq)").unwrap(),
        Some("h_loc".into()),
        None,
        None,
        (0.4, 0.0, 0.4),
        (0.6, 0.0, 0.6),
    );
    let (m2_mesh, ..) = mesh_request_native(
        &m2.list,
        &MeshRequest {
            h: 0.25,
            ..MeshRequest::default()
        },
    )
    .unwrap();
    let femcore::mesh::Mesh::D2(cm2) = &m2_mesh else {
        panic!("expected D2 mesh");
    };
    let mut inner_edges = Vec::new();
    let mut corner_edges = Vec::new();
    for ci in 0..cm2.n_cells() {
        let vs = cm2.cell(ci);
        let cx: f64 = vs.iter().map(|&v| cm2.points[v as usize][0]).sum::<f64>() / 3.0;
        let cz: f64 = vs.iter().map(|&v| cm2.points[v as usize][1]).sum::<f64>() / 3.0;
        let max_e = (0..3)
            .map(|k| {
                let p0 = cm2.points[vs[k] as usize];
                let p1 = cm2.points[vs[(k + 1) % 3] as usize];
                (p1[0] - p0[0]).hypot(p1[1] - p0[1])
            })
            .fold(0.0_f64, f64::max);
        if (0.42..=0.58).contains(&cx) && (0.42..=0.58).contains(&cz) {
            inner_edges.push(max_e);
        } else if cx <= 0.2 && cz <= 0.2 {
            corner_edges.push(max_e);
        }
    }
    assert!(
        !inner_edges.is_empty(),
        "expected refined cells inside 2D box"
    );
    let inner_mean = inner_edges.iter().sum::<f64>() / inner_edges.len() as f64;
    assert!(
        inner_mean < 0.055,
        "2D box interior should be refined (mean edge {inner_mean})"
    );
    if !corner_edges.is_empty() {
        let corner_mean = corner_edges.iter().sum::<f64>() / corner_edges.len() as f64;
        assert!(
            corner_mean > 0.12,
            "2D box rule must not leak globally (corner mean {corner_mean})"
        );
    }

    // 2. 3D: lattice + CDT3D honor box-scoped size with parametric expression without leaking globally
    let mut m3 = Model::new_3d();
    m3.param("h_fine", "0.08");
    let b = m3.box_("b", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
    m3.overlay(&[("b", b)]);
    m3.size_in_box(
        "box_fine3",
        Selector::parse("region(b)").unwrap(),
        Some("h_fine".into()),
        None,
        None,
        (0.4, 0.4, 0.4),
        (0.6, 0.6, 0.6),
    );
    let ev3 = femcore::meshing::geomdrive::evaluate(&m3.list).unwrap();
    let (m3_mesh, ..) = mesh_request_native(
        &m3.list,
        &MeshRequest {
            h: 0.4,
            ..MeshRequest::default()
        },
    )
    .unwrap();
    let femcore::mesh::Mesh::D3(cm3) = &m3_mesh else {
        panic!("expected D3 mesh");
    };
    let mut inner_3 = Vec::new();
    let mut outer_3 = Vec::new();
    for ci in 0..cm3.n_cells() {
        let vs = cm3.cell(ci);
        let cen =
            [0, 1, 2].map(|k| vs.iter().map(|&v| cm3.points[v as usize][k]).sum::<f64>() / 4.0);
        let d_center = (cen[0] - 0.5)
            .abs()
            .max((cen[1] - 0.5).abs())
            .max((cen[2] - 0.5).abs());
        let d_corner = cen[0].hypot(cen[1]).hypot(cen[2]);
        let mut max_e = 0.0_f64;
        for i in 0..vs.len() {
            for j in (i + 1)..vs.len() {
                let p0 = cm3.points[vs[i] as usize];
                let p1 = cm3.points[vs[j] as usize];
                max_e = max_e.max(
                    ((p1[0] - p0[0]).powi(2) + (p1[1] - p0[1]).powi(2) + (p1[2] - p0[2]).powi(2))
                        .sqrt(),
                );
            }
        }
        if d_center < 0.08 {
            inner_3.push(max_e);
        } else if d_corner < 0.25 {
            outer_3.push(max_e);
        }
    }
    assert!(!inner_3.is_empty(), "expected refined 3D tets inside box");
    let inner3_mean = inner_3.iter().sum::<f64>() / inner_3.len() as f64;
    assert!(
        inner3_mean < 0.14,
        "3D box interior should be refined (mean {inner3_mean})"
    );
    if !outer_3.is_empty() {
        let outer3_mean = outer_3.iter().sum::<f64>() / outer_3.len() as f64;
        assert!(
            outer3_mean > 0.22,
            "3D box rule must not leak globally (corner mean {outer3_mean})"
        );
    }
    let _ = ev3;
}
