// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! 2D Ruppert mesher regressions: default Steiner budget on fine meshes (V3, LA4), actionable `strict_mesh`
//! errors, and CDT polygon-corner boundary edges (C6).

use femcore::meshing::geomdrive::{evaluate, mesh_geom_2d, GeomMeshOpts};
use geom::model::Model;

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

fn shoelace(p: &[(f64, f64)]) -> f64 {
    let n = p.len();
    0.5 * (0..n)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % n]);
            a.0 * b.1 - b.0 * a.1
        })
        .sum::<f64>()
        .abs()
}

const C6_A: [(f64, f64); 4] = [
    (17.46, 17.46),
    (26.49, 0.0),
    (17.46, -17.46),
    (-17.46, -17.46),
];
const C6_B: [(f64, f64); 3] = [(100.97, 0.0), (118.59, 37.16), (147.25, 71.05)];
const C6_HALF: f64 = 147.25e-9;

fn c6_pts(p: &[(f64, f64)]) -> Vec<(f64, f64)> {
    p.iter().map(|&(x, y)| (x * 1e-9, y * 1e-9)).collect()
}

/// C6 as a pure 2D model: `sub = cell`, `f2 = cell \ (A u B)` (overlay order, `f2` wins).
fn c6_model_2d() -> Model {
    let mut m = Model::new_2d();
    let cell = m.rect("cell", (-C6_HALF, -C6_HALF), (C6_HALF, C6_HALF));
    let cell2 = m.rect("cell2", (-C6_HALF, -C6_HALF), (C6_HALF, C6_HALF));
    let a = m.polygon("A", &c6_pts(&C6_A));
    let b = m.polygon("B", &c6_pts(&C6_B));
    let ab = m.union("AB", &[a, b]);
    let f2 = m.difference("f2", cell2, &[ab]);
    m.overlay(&[("sub", cell), ("f2", f2)]);
    m
}

fn c6_film_area() -> f64 {
    (2.0 * C6_HALF).powi(2) - shoelace(&c6_pts(&C6_A)) - shoelace(&c6_pts(&C6_B))
}

#[test]
fn c6_2d_polygon_corner_boundary_edges_mesh_at_all_sizes() {
    let m = c6_model_2d();
    let exact_film = c6_film_area();
    for h_nm in [150.0, 100.0, 80.0, 60.0, 50.0, 40.0, 30.0, 20.0] {
        let ev = evaluate(&m.list).unwrap();
        let g = mesh_geom_2d(ev, &GeomMeshOpts::new(h_nm * 1e-9))
            .unwrap_or_else(|e| panic!("C6 2D h={h_nm} nm failed: {e}"));
        let f2 = g.domain("f2").unwrap();
        let film = area(&g.mesh, Some(f2));
        assert!(
            (film - exact_film).abs() <= 1e-9 * exact_film,
            "h={h_nm} nm: film area {film:e} != exact {exact_film:e}"
        );
        let total = area(&g.mesh, None);
        let exact_total = (2.0 * C6_HALF).powi(2);
        assert!((total - exact_total).abs() <= 1e-9 * exact_total);
    }
}

#[test]
fn c6_sweep_z_polygon_corner_boundary_edges_mesh_at_all_sizes() {
    use femcore::meshing::mesher::{sweep_model_3d_axis, Layer, RemappedLayer};
    use std::collections::BTreeMap;
    let mut m = Model::new_3d();
    let cell_a = m.rect("cell_a", (-C6_HALF, -C6_HALF), (C6_HALF, C6_HALF));
    let cell_b = m.rect("cell_b", (-C6_HALF, -C6_HALF), (C6_HALF, C6_HALF));
    let a = m.polygon("A", &c6_pts(&C6_A));
    let b = m.polygon("B", &c6_pts(&C6_B));
    let ab = m.union("AB", &[a, b]);
    let f2p = m.difference("f2p", cell_b, &[ab]);
    let f2 = m.extrude_along("f2", geom::model::Axis::Z, f2p, 0.0, 100e-9);
    let sub = m.extrude_along("sub", geom::model::Axis::Z, cell_a, -100e-9, 0.0);
    m.overlay(&[("sub", sub), ("f2", f2)]);
    let ev = evaluate(&m.list).unwrap();
    let labels = geom::labels::compile(&ev).unwrap();
    let sizes = femcore::meshing::geomdrive3::Sizes3::default();
    let layer = |t: f64| -> RemappedLayer {
        (
            Layer {
                thickness: t,
                n: 1,
                domain_offset: 0,
                fill: None,
            },
            BTreeMap::new(),
        )
    };
    for h_nm in [150.0, 100.0, 80.0, 60.0, 50.0, 40.0, 30.0, 20.0] {
        let mesh = sweep_model_3d_axis(
            &ev,
            &labels,
            h_nm * 1e-9,
            None,
            25.0,
            &sizes,
            &[layer(100e-9), layer(100e-9)],
            geom::model::Axis::Z,
        )
        .unwrap_or_else(|e| panic!("C6 sweep h={h_nm} nm failed: {e}"));
        mesh.check().unwrap();
    }
}

#[test]
fn v3_fine_square_default_steiner_budget_completes() {
    let mut m = Model::new_2d();
    let r = m.rect("sq", (0.0, 0.0), (2.6e-6, 2.6e-6));
    m.overlay(&[("sq", r)]);
    let g = mesh_geom_2d(evaluate(&m.list).unwrap(), &GeomMeshOpts::new(10e-9))
        .unwrap_or_else(|e| panic!("V3 failed: {e}"));
    assert!(g.warnings.is_empty(), "{:?}", g.warnings);
    let a = area(&g.mesh, None);
    assert!((a - 2.6e-6 * 2.6e-6).abs() < 1e-9 * a);
    assert!(
        g.mesh.n_points() > 100_000 && g.mesh.n_cells() > 200_000,
        "pts = {}, cells = {}",
        g.mesh.n_points(),
        g.mesh.n_cells()
    );
}

/// LA4: a thin curved wall (3 mm shell of 0.6 m radius, a quarter of a dome in the (r, z) plane) at `h = t / 3`.
/// The refinement works on the convex hull of the shapes, most of which lies inside the dome and outside the shell.
fn la4_shell() -> Model {
    let mut m = Model::new_2d();
    let outer = m.circle("outer", (0.0, 0.0), 0.603);
    let inner = m.circle("inner", (0.0, 0.0), 0.6);
    let ring = m.difference("ring", outer, &[inner]);
    let quad = m.rect("quad", (0.0, 0.0), (1.0, 1.0));
    let shell = m.intersect("shell", &[ring, quad]);
    m.overlay(&[("shell", shell)]);
    m
}

#[test]
fn la4_thin_curved_shell_default_steiner_budget_completes() {
    let m = la4_shell();
    let g = mesh_geom_2d(evaluate(&m.list).unwrap(), &GeomMeshOpts::new(1e-3))
        .unwrap_or_else(|e| panic!("LA4 failed: {e}"));
    assert!(g.warnings.is_empty(), "{:?}", g.warnings);
    let exact = 0.25 * std::f64::consts::PI * (0.603f64.powi(2) - 0.6f64.powi(2));
    let a = area(&g.mesh, None);
    assert!((a - exact).abs() < 1e-3 * exact, "area {a} vs {exact}");
}

#[test]
fn strict_mesh_names_the_steiner_cap_and_the_fix_when_the_multiplier_is_too_low() {
    let m = la4_shell();
    let mut opts = GeomMeshOpts::new(1e-3);
    opts.max_steiner_multiplier = Some(2);
    let err = mesh_geom_2d(evaluate(&m.list).unwrap(), &opts)
        .err()
        .expect("a 2x Steiner cap cannot complete LA4");
    assert!(err.contains("strict_mesh check failed"), "{err}");
    assert!(err.contains("refinement_complete=false"), "{err}");
    assert!(
        err.contains("added_vertices == max_additional_vertices")
            && err.contains("max_steiner_multiplier=2"),
        "{err}"
    );
    assert!(
        err.contains("increase max_steiner_multiplier, lower min_angle_deg, or increase h"),
        "{err}"
    );
    // non-strict: the same advice is a warning and the mesh is returned
    opts.strict_mesh = false;
    let g = mesh_geom_2d(evaluate(&m.list).unwrap(), &opts).unwrap();
    assert!(
        g.warnings
            .iter()
            .any(|w| w.contains("increase max_steiner_multiplier")),
        "{:?}",
        g.warnings
    );
}
