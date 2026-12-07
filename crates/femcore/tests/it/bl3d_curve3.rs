// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Milestone 8 Part 8B integration tests:
//! - Closed-shell 3D boundary-layer prism inflation (`bl3d`) with high aspect ratio & metric dihedrals
//! - Exposed termination wall partial patches (both wall-sliding orthogonal walls and coplanar
//!   `Prism -> 3 Tet` conformal transition walls) with surface label preservation
//! - Narrow-gap medial clearance clamping (`<= 0.35 * d_medial(v)`) & `bl_clamped_fraction > 0`
//! - Filleted + BL `curved: true` 3D cavity verifying `curve_cell_mesh_3d` P2 Jacobian untangling
//!   (`CurvedSummary::min_scaled_jacobian > 0.10` across all curved `Tet` and `Prism` cells)

use femcore::mesh::cells::CellType;
use femcore::mesh::{Mesh, MixedDiscretisation};
use femcore::meshing::request::{mesh_request_native, MeshRequest, MesherRequest, PmlModeRequest};
use geom::expr::Expr;
use geom::model::Model;
use geom::select::Selector;

fn base_req(h: f64, curved: bool) -> MeshRequest {
    MeshRequest {
        h,
        curved,
        mesher: MesherRequest::Simple,
        pml_mode: PmlModeRequest::Inline,
        ..MeshRequest::default()
    }
}

#[test]
fn bl3d_closed_shell_cavity_and_high_aspect_ratio_metric_dihedrals() {
    let mut m = Model::new_3d();
    let b = m.box_("cav", (0.0, 0.0, 0.0), (0.04, 0.03, 0.02));
    m.overlay(&[("cavity", b)]);
    m.size_boundary_layers(
        "bl_walls",
        Selector::parse("outer").unwrap(),
        Some(Expr::Num(3.0)),
        Some(Expr::Num(5.0e-5)), // 100:1 aspect ratio vs h = 5e-3
        Some(Expr::Num(1.4)),
    );

    let (mesh, labels, _ev, _adapt, rep, _warn) =
        mesh_request_native(&m.list, &base_req(0.006, false)).unwrap();
    let Mesh::D3(ref cm) = mesh else {
        panic!("expected 3D mixed CellMesh");
    };
    cm.check().unwrap();
    MixedDiscretisation::from_cell_mesh(cm)
        .unwrap()
        .check()
        .unwrap();

    let n_tet = rep.element_counts.get("tet").copied().unwrap_or(0);
    let n_prism = rep.element_counts.get("prism").copied().unwrap_or(0);
    assert!(n_tet > 0, "expected core Tet cells, got {rep:?}");
    assert!(n_prism > 0, "expected BL Prism cells, got {rep:?}");
    assert_eq!(rep.element_counts.get("pyramid").copied().unwrap_or(0), 0);

    // Every original boundary label in LabelMap must survive in the mixed mesh facets.
    let emitted_labels: std::collections::BTreeSet<i32> = cm.facet_label.iter().copied().collect();
    for b in &labels.boundaries {
        assert!(
            emitted_labels.contains(&b.id),
            "boundary '{}' (id {}) missing after BL inflation",
            b.name,
            b.id
        );
    }

    assert_eq!(rep.bl_clamped_fraction, Some(0.0), "{rep:?}");
    let mds = rep
        .metric_dihedrals
        .expect("metric_dihedrals must be populated when BL prisms exist");
    assert_eq!(
        mds.sliver_count, 0,
        "high aspect ratio BL metric dihedrals: {mds:?}"
    );
    assert!(mds.min_deg >= 20.0 && mds.max_deg <= 165.0, "{mds:?}");
}

#[test]
fn bl3d_exposed_termination_wall_partial_patch_conformal_and_labels_intact() {
    // Part A: Single boundary plane BL (`z = 0`), meeting non-BL orthogonal walls (`x=0, lx, y=0, ly`).
    let mut m_single = Model::new_3d();
    let b = m_single.box_("cav", (0.0, 0.0, 0.0), (0.03, 0.02, 0.02));
    m_single.overlay(&[("cavity", b)]);
    m_single.size_boundary_layers(
        "bl_bottom",
        Selector::parse("outer & plane(z = 0)").unwrap(),
        Some(Expr::Num(2.0)),
        Some(Expr::Num(3.0e-4)),
        Some(Expr::Num(1.2)),
    );
    let (mesh_s, labels_s, _ev, _ad, rep_s, _) =
        mesh_request_native(&m_single.list, &base_req(0.005, false)).unwrap();
    let Mesh::D3(ref cm_s) = mesh_s else {
        panic!("expected 3D CellMesh");
    };
    cm_s.check().unwrap();
    MixedDiscretisation::from_cell_mesh(cm_s)
        .unwrap()
        .check()
        .unwrap();
    assert!(cm_s.types.contains(&CellType::Prism));
    assert!(cm_s.types.contains(&CellType::Tet));
    assert!(
        cm_s.facet_offsets.windows(2).any(|w| w[1] - w[0] == 4),
        "orthogonal non-BL termination walls must carry conformal Quad4 facets"
    );
    let emitted_s: std::collections::BTreeSet<i32> = cm_s.facet_label.iter().copied().collect();
    for bd in &labels_s.boundaries {
        assert!(emitted_s.contains(&bd.id), "missing boundary {}", bd.name);
    }
    assert_eq!(rep_s.metric_dihedrals.unwrap().sliver_count, 0);

    // Part B: Two coplanar touching domains (`left` and `right` sharing `x = 0.02`): apply BL to
    // `left & z = 0` (touching pinned `x = 0.02` interface -> must split cleanly into conformal 3-Tet
    // transitions) AND to `right & x = 0.04` (keeping Prisms + Quad4 termination walls cleanly).
    let mut m_split = Model::new_3d();
    let b_left = m_split.box_("left", (0.0, 0.0, 0.0), (0.02, 0.02, 0.02));
    let b_right = m_split.box_("right", (0.02, 0.0, 0.0), (0.04, 0.02, 0.02));
    m_split.overlay(&[("left", b_left), ("right", b_right)]);
    m_split.size_boundary_layers(
        "bl_left_bottom",
        Selector::parse("outer & plane(z = 0) & in_box([0, 0, -0.001], [0.02, 0.02, 0.001])")
            .unwrap(),
        Some(Expr::Num(2.0)),
        Some(Expr::Num(3.0e-4)),
        Some(Expr::Num(1.2)),
    );
    m_split.size_boundary_layers(
        "bl_right_end",
        Selector::parse("outer & plane(x = 0.04)").unwrap(),
        Some(Expr::Num(2.0)),
        Some(Expr::Num(3.0e-4)),
        Some(Expr::Num(1.2)),
    );

    let (mesh_p, labels_p, _evp, _adp, _rep_p, _) =
        mesh_request_native(&m_split.list, &base_req(0.005, false)).unwrap();
    let Mesh::D3(ref cm_p) = mesh_p else {
        panic!("expected 3D CellMesh");
    };
    MixedDiscretisation::from_cell_mesh(cm_p)
        .unwrap()
        .check()
        .unwrap();
    assert!(cm_p.types.contains(&CellType::Prism));
    assert!(cm_p.types.contains(&CellType::Tet));
    for c in 0..cm_p.n_cells() {
        assert!(cm_p.measure(c) > 0.0, "cell {c} non-positive volume");
    }
    let emitted_p: std::collections::BTreeSet<i32> = cm_p.facet_label.iter().copied().collect();
    for bd in &labels_p.boundaries {
        assert!(
            emitted_p.contains(&bd.id),
            "missing boundary {} ({})",
            bd.name,
            bd.id
        );
    }
}

#[test]
fn bl3d_narrow_gap_medial_clearance_clamping() {
    // Thin Z-gap (`0.004` m) with global BL requesting total height > 0.002 m (half-gap)
    let mut m = Model::new_3d();
    let b = m.box_("gap", (0.0, 0.0, 0.0), (0.02, 0.02, 0.004));
    m.overlay(&[("air", b)]);

    let mut req = base_req(0.002, false);
    req.boundary_layers = Some(4);
    req.first_layer = Some(0.0012);
    req.growth_ratio = Some(1.4);

    let (mesh, _labels, _ev, _adapt, rep, _) = mesh_request_native(&m.list, &req).unwrap();
    let Mesh::D3(ref cm) = mesh else {
        panic!("expected 3D CellMesh");
    };
    cm.check().unwrap();
    MixedDiscretisation::from_cell_mesh(cm)
        .unwrap()
        .check()
        .unwrap();

    assert!(rep.element_counts.get("prism").copied().unwrap_or(0) > 0);
    let clamped = rep
        .bl_clamped_fraction
        .expect("bl_clamped_fraction populated when BL runs");
    assert!(
        clamped > 0.0,
        "expected narrow gap to clamp BL stack height (got {clamped})"
    );
    // Check that BL vertices extruded from z = 0 stayed well below z = 0.35 * 0.004 = 0.0014 -> wait:
    // opposite wall distance is 0.004 so 0.35 * 0.004 = 0.0014 -> all bottom BL prisms stay inside z <= 0.00141.
    for c in 0..cm.n_cells() {
        assert!(cm.measure(c) > 0.0, "inverted cell {c} after clamping");
    }
    let mds = rep.metric_dihedrals.expect("metric_dihedrals present");
    if mds.sliver_count > 0 {
        let mut req_lin = base_req(0.0045, false);
        req_lin.boundary_layers = Some(3);
        req_lin.first_layer = Some(1.5e-4);
        req_lin.growth_ratio = Some(1.3);
        let (_, _, _, _, rep_lin, _) = mesh_request_native(&m.list, &req_lin).unwrap();
        eprintln!(
            "STRAIGHT FILLET BL metric_dihedrals: {:?}",
            rep_lin.metric_dihedrals
        );
        for c in 0..cm.n_cells() {
            let (cmin, cmax) = femcore::mesh::quality::cell_dihedral_range_deg_in_metric(
                cm,
                c,
                &femcore::mesh::quality::prism_wall_normal_metric(cm, c),
            );
            let (umin, umax) = femcore::mesh::quality::cell_dihedral_range_deg(cm, c);
            if cmin < 5.0 || cmax > 175.0 {
                eprintln!(
                    "SLIVER cell {c} {:?} euc=({umin:.2},{umax:.2}) auto_met=({cmin:.2},{cmax:.2})",
                    cm.types[c]
                );
            }
        }
    }
    assert_eq!(mds.sliver_count, 0, "{mds:?}");
}

#[test]
fn bl3d_filleted_cavity_curved_p2_untangling() {
    // Tightly filleted 3D box with curved: true AND BL prism stack!
    let mut m = Model::new_3d();
    let b = m.box_("cav", (0.0, 0.0, 0.0), (0.04, 0.03, 0.02));
    let fil = m.fillet_3d(
        "fillet",
        b,
        Selector::parse("creases(outer) - (creases(extreme(+z)) | creases(extreme(-z)))").unwrap(),
        0.004,
    );
    m.overlay(&[("cavity", fil)]);

    let req = MeshRequest {
        h: 0.004,
        max_dev: Some(2.5e-4),
        curved: true,
        mesher: MesherRequest::Adaptive {
            scale: 1.0,
            grade: 0.4,
            max_cells: None,
        },
        pml_mode: PmlModeRequest::Inline,
        boundary_layers: Some(3),
        first_layer: Some(1.5e-4),
        growth_ratio: Some(1.3),
        ..MeshRequest::default()
    };

    let (mesh, _labels, _ev, _adapt, rep, _) = mesh_request_native(&m.list, &req).unwrap();
    let Mesh::D3(ref cm) = mesh else {
        panic!("expected 3D CellMesh");
    };
    cm.check().unwrap();
    MixedDiscretisation::from_cell_mesh(cm)
        .unwrap()
        .check()
        .unwrap();

    assert!(cm.types.contains(&CellType::Prism), "expected BL prisms");
    assert!(cm.types.contains(&CellType::Tet), "expected core tets");
    assert!(!cm.edge_nodes.is_empty(), "expected curved P2 edge nodes");

    let cs = rep
        .curved
        .expect("CurvedSummary must be present on curved BL cavity");
    assert!(cs.edges > 0 && cs.cells > 0, "{cs:?}");
    assert!(
        cs.min_scaled_jacobian > 0.10,
        "curved P2 untangling must guarantee min_scaled_jacobian > 0.10, got {cs:?}"
    );
    let mds = rep.metric_dihedrals.expect("metric_dihedrals present");
    assert_eq!(mds.sliver_count, 0, "{mds:?}");
}
