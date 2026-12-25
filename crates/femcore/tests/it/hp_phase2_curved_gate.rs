// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 2 Gate verification suite for arbitrary-order (`p = 2..=6`) curved geometry:
//! 1. Unit sphere (`Tet`, `p = 2..=6`) volume convergence, Jacobian positivity, and spatial rates.
//! 2. Drilled slab (`Prism`, `p = 2..=6`) swept volume convergence, zero downgrades/inversions.
//! 3. Curved `hp::h1` assembled mass matrix volume `c^T M c` matches `IsoparametricCell::measure()`.
//! 4. Extreme boundary bump inversion fallback preserves `C^0` conformity and zero inverted cells.
//! 5. `.fmsh` v4 round-trip fidelity for `p = 5`/`p = 6` alongside legacy v2/v3 compatibility.

use femcore::fem_mixed::IsoparametricCell;
use femcore::hp::assemble::assemble_h1_scalar;
use femcore::hp::dofmap::HpDofMap;
use femcore::hp::geom::{edge_interior_nodes_01, tri_face_interior_bary};
use femcore::hp::{HpOrderSpec, HpSpace};
use femcore::linalg::csr::RCsr as Csr;
use femcore::mesh::cells::{CellMesh, CellType, HighOrderGeom};
use femcore::mesh::io::fmsh::{decode, encode};
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::mesh::Mesh;
use femcore::meshing::curve_ho::{
    ho_cell_scaled_jacobian_min, sweep_model_3d_cells_ho, validate_and_fix_high_order_mesh,
};
use femcore::meshing::geomdrive::{evaluate, GeomMeshOpts};
use femcore::meshing::geomdrive3::{sphere_cavity_with, Sizes3};
use femcore::meshing::mesher::Layer;
use femcore::meshing::request::CurvedSummary;
use geom::model::{Axis, Model};
use std::collections::BTreeMap;
use std::f64::consts::PI;

fn total_iso_measure(md: &MixedDiscretisation) -> f64 {
    (0..md.n_cells())
        .map(|c| IsoparametricCell::from_mesh(md, c).measure())
        .sum()
}

fn mesh_ho_stats<const D: usize>(
    cm: &CellMesh<D>,
    md: &MixedDiscretisation,
) -> (usize, usize, f64) {
    let mut curved_cells = 0usize;
    let mut inverted_cells = 0usize;
    let mut min_sj = f64::INFINITY;
    for c in 0..cm.n_cells() {
        if !md.cell_is_curved(c) {
            continue;
        }
        curved_cells += 1;
        let sj = ho_cell_scaled_jacobian_min(cm, md, c);
        if !sj.is_finite() || sj <= 0.0 {
            inverted_cells += 1;
        }
        min_sj = if sj.is_finite() { min_sj.min(sj) } else { -1.0 };
    }
    if !min_sj.is_finite() {
        min_sj = 1.0;
    }
    (curved_cells, inverted_cells, min_sj)
}

fn build_drilled_slab_model() -> (geom::eval::Evaluated, geom::labels::LabelMap) {
    // Same dimensions as examples/12_drilled_plate.nyx.json:
    // [0.0, 0.4] x [0.0, 0.04] x [0.0, 0.2] with through-hole at (0.2, 0.1), R = 0.04 along Y.
    let mut m = Model::new_3d();
    let rect = m.rect("plate_box", (0.0, 0.0), (0.4, 0.2));
    let hole = m.circle("hole", (0.2, 0.1), 0.04);
    let plate_2d = m.difference("plate_2d", rect, &[hole]);
    let slab = m.extrude("slab", plate_2d, 0.0, 0.04);
    m.overlay(&[("plate", slab)]);
    let ev = evaluate(&m.list).unwrap();
    let labels = ev.label_map().unwrap();
    (ev, labels)
}

fn sphere_cell_mesh(h: f64, curved: bool, geom_order: Option<u8>) -> (CellMesh<3>, Vec<String>) {
    let mut opts = GeomMeshOpts::new(h);
    opts.curved = curved;
    opts.geom_order = geom_order;
    let g = sphere_cavity_with(1.0, &opts).unwrap();
    let cm = match g.cells.expect("sphere_cavity_with must populate g.cells") {
        Mesh::D3(c) => c,
        Mesh::D2(_) => panic!("expected 3D CellMesh for sphere"),
    };
    (cm, g.warnings)
}

fn drilled_slab_cell_mesh(
    h: f64,
    geom_order: u8,
) -> (
    CellMesh<3>,
    femcore::meshing::curve_ho::HighOrderCurveReport,
) {
    let (ev, labels) = build_drilled_slab_model();
    let layers = vec![(
        Layer {
            thickness: 0.04,
            n: 2,
            domain_offset: 0,
            fill: None,
        },
        BTreeMap::new(),
    )];
    sweep_model_3d_cells_ho(
        &ev,
        &labels,
        h,
        None,
        25.0,
        &Sizes3::default(),
        &layers,
        Axis::Y,
        true,
        geom_order,
    )
    .unwrap()
}

fn mass_matrix_constant_integral(m: &Csr, n_vertices: usize) -> f64 {
    // In hierarchical hp H¹ bases, the constant function u(x) == 1 has coefficient 1 on vertex
    // hat DOFs `0..n_vertices` and 0 on all higher-order edge/face/cell bubble DOFs.
    let mut total = 0.0_f64;
    for r in 0..n_vertices {
        let (cols, vals) = m.row(r);
        for (&c, &v) in cols.iter().zip(vals) {
            if (c as usize) < n_vertices {
                total += v;
            }
        }
    }
    total
}

fn dist3(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

#[test]
fn gate_sphere_volume_convergence_p2_to_p6() {
    let exact_vol = (4.0 / 3.0) * PI;
    let hs = [0.65_f64, 0.45_f64];
    let orders = [2u8, 3, 4, 5, 6];
    let mut errs = [[0.0_f64; 5]; 2];

    eprintln!("=== Gate 1: Unit Sphere Volume Convergence (Tet, p=2..=6) ===");
    eprintln!(
        "{:>6} {:>3} {:>7} {:>7} {:>6} {:>5} {:>10} {:>12} {:>8}",
        "h", "p", "n_tets", "curved", "down", "inv", "min_sj", "rel_err", "rate"
    );

    for (hi, &h) in hs.iter().enumerate() {
        for (pi, &p) in orders.iter().enumerate() {
            let (cm, warnings) = sphere_cell_mesh(h, true, Some(p));
            let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
            let vol = total_iso_measure(&md);
            let rel_err = (vol - exact_vol).abs() / exact_vol;
            errs[hi][pi] = rel_err;

            let (curved_cells, inverted_cells, min_sj) = mesh_ho_stats(&cm, &md);
            let cs = CurvedSummary::from_exchange_mesh(&Mesh::D3(cm.clone()), false)
                .expect("curved sphere must produce CurvedSummary");
            let rate_str = if hi == 1 && errs[0][pi] > 0.0 && rel_err > 0.0 {
                let r = (errs[0][pi] / rel_err).ln() / (hs[0] / hs[1]).ln();
                format!("{r:.3}")
            } else {
                "-".to_string()
            };
            eprintln!(
                "{h:>6.2} {p:>3} {:>7} {curved_cells:>7} {:>6} {inverted_cells:>5} {min_sj:>10.5} {rel_err:>12.4e} {rate_str:>8}",
                cm.n_cells(),
                cs.downgraded_cells
            );
            if !warnings.is_empty() {
                eprintln!("  warnings (h={h}, p={p}): {warnings:?}");
            }
            if cs.downgraded_cells > 0 {
                eprintln!(
                    "  NOTE: downgraded_cells = {} at (h={h}, p={p})",
                    cs.downgraded_cells
                );
            }

            assert!(
                curved_cells > 0,
                "sphere (h={h}, p={p}) must have curved cells"
            );
            assert_eq!(
                inverted_cells, 0,
                "sphere (h={h}, p={p}) has {inverted_cells} inverted cells"
            );
            assert_eq!(
                cs.inverted_cells, 0,
                "CurvedSummary (h={h}, p={p}) reports {} inverted cells",
                cs.inverted_cells
            );
            assert!(
                min_sj > 0.0,
                "sphere (h={h}, p={p}) min_sj={min_sj} must be > 0"
            );
            assert!(
                cs.min_scaled_jacobian > 0.0,
                "CurvedSummary (h={h}, p={p}) min_sj={} must be > 0",
                cs.min_scaled_jacobian
            );
        }

        // Monotonic error reduction with polynomial order until tolerance floor (< 1e-7).
        for pi in 1..orders.len() {
            let prev = errs[hi][pi - 1];
            let cur = errs[hi][pi];
            if prev >= 1e-7 {
                assert!(
                    cur < prev,
                    "sphere h={h}: rel_err did not decrease monotonically from p={} ({prev:.4e}) to p={} ({cur:.4e})",
                    orders[pi - 1],
                    orders[pi]
                );
            }
        }
        assert!(
            errs[hi][orders.len() - 1] < 1e-6,
            "sphere h={h}: p=6 rel_err {:.4e} >= 1e-6",
            errs[hi][orders.len() - 1]
        );
    }

    // Spatial convergence rates between h1 and h2.
    let log_h = (hs[0] / hs[1]).ln();
    for (pi, (&p, &min_rate)) in orders
        .iter()
        .zip([2.5_f64, 3.3, 4.3, 5.0, 5.5].iter())
        .enumerate()
    {
        let e1 = errs[0][pi];
        let e2 = errs[1][pi];
        let rate = (e1 / e2).ln() / log_h;
        eprintln!("sphere spatial rate p={p}: e(h1)={e1:.4e}, e(h2)={e2:.4e}, rate={rate:.3}");
        if e2 >= 1e-8 {
            assert!(
                rate > min_rate,
                "sphere p={p}: spatial rate {rate:.3} <= {min_rate:.2} (e1={e1:.4e}, e2={e2:.4e})"
            );
        }
    }
}

#[test]
fn gate_drilled_slab_volume_convergence_p2_to_p6() {
    let exact_vol = (0.4 * 0.2 - PI * 0.04 * 0.04) * 0.04;
    let hs = [0.035_f64, 0.018_f64];
    let orders = [2u8, 3, 4, 5, 6];
    let mut errs = [[0.0_f64; 5]; 2];

    eprintln!("=== Gate 2: Drilled Slab Volume Convergence (Prism, p=2..=6) ===");
    eprintln!(
        "{:>7} {:>3} {:>8} {:>12} {:>8} {:>10} {:>5} {:>5}",
        "h", "p", "n_prisms", "rel_err", "rate", "min_sj", "down", "inv"
    );

    for (hi, &h) in hs.iter().enumerate() {
        for (pi, &p) in orders.iter().enumerate() {
            let (cm, rep) = drilled_slab_cell_mesh(h, p);
            let tet_count = cm.types.iter().filter(|&&t| t == CellType::Tet).count();
            let prism_count = cm.types.iter().filter(|&&t| t == CellType::Prism).count();
            assert_eq!(
                tet_count, 0,
                "drilled slab must contain zero Tets (got {tet_count})"
            );
            assert_eq!(
                prism_count,
                cm.n_cells(),
                "all drilled slab cells must be Prisms"
            );
            assert_eq!(
                rep.inverted_cells, 0,
                "drilled slab (h={h}, p={p}) inverted_cells != 0"
            );
            assert_eq!(
                rep.downgraded_cells, 0,
                "drilled slab (h={h}, p={p}) downgraded_cells != 0"
            );
            assert!(
                rep.min_scaled_jacobian > 0.1,
                "drilled slab (h={h}, p={p}) min_sj={} <= 0.1",
                rep.min_scaled_jacobian
            );

            let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
            let vol = total_iso_measure(&md);
            let rel_err = (vol - exact_vol).abs() / exact_vol;
            errs[hi][pi] = rel_err;
            let rate_str = if hi == 1 && errs[0][pi] > 0.0 && rel_err > 0.0 {
                let r = (errs[0][pi] / rel_err).ln() / (hs[0] / hs[1]).ln();
                format!("{r:.3}")
            } else {
                "-".to_string()
            };
            eprintln!(
                "{h:>7.3} {p:>3} {prism_count:>8} {rel_err:>12.4e} {rate_str:>8} {:>10.5} {:>5} {:>5}",
                rep.min_scaled_jacobian, rep.downgraded_cells, rep.inverted_cells
            );
        }

        for pi in 1..orders.len() {
            let prev = errs[hi][pi - 1];
            let cur = errs[hi][pi];
            if prev >= 1e-10 {
                assert!(
                    cur < prev,
                    "drilled slab h={h}: rel_err did not decrease monotonically from p={} ({prev:.4e}) to p={} ({cur:.4e})",
                    orders[pi - 1],
                    orders[pi]
                );
            }
        }
        assert!(
            errs[hi][orders.len() - 1] < 1e-8,
            "drilled slab h={h}: p=6 rel_err {:.4e} >= 1e-8",
            errs[hi][orders.len() - 1]
        );
    }
}

#[test]
fn gate_curved_hp_mass_matches_measure_p2_to_p6() {
    eprintln!("=== Gate 3: Curved hp::h1 Mass Integral vs IsoparametricCell::measure() ===");
    for p in 2u8..=6 {
        let (cm_sph, _) = sphere_cell_mesh(0.65, true, Some(p));
        let md_sph = MixedDiscretisation::from_cell_mesh(&cm_sph).unwrap();
        let vol_iso_sph = total_iso_measure(&md_sph);
        let spec_sph = HpOrderSpec::uniform(&md_sph, p);
        let dm_sph = HpDofMap::new(&md_sph, HpSpace::H1, spec_sph);
        let nc_sph = md_sph.n_cells();
        let (_, m_sph) =
            assemble_h1_scalar(&md_sph, &dm_sph, &vec![0.0; nc_sph], &vec![1.0; nc_sph]);
        let vol_fem_sph = mass_matrix_constant_integral(&m_sph, md_sph.n_points());
        let rel_sph = (vol_fem_sph - vol_iso_sph).abs() / vol_iso_sph;
        eprintln!(
            "  Sphere Tet   p={p}: dofs={:>6} vol_iso={vol_iso_sph:.12} vol_fem={vol_fem_sph:.12} rel={rel_sph:.3e}",
            dm_sph.n_dofs
        );
        assert!(
            rel_sph < 1e-12,
            "sphere p={p}: mass integral {vol_fem_sph} vs iso measure {vol_iso_sph} (rel={rel_sph:.3e})"
        );

        let (cm_slab, _) = drilled_slab_cell_mesh(0.035, p);
        let md_slab = MixedDiscretisation::from_cell_mesh(&cm_slab).unwrap();
        let vol_iso_slab = total_iso_measure(&md_slab);
        let spec_slab = HpOrderSpec::uniform(&md_slab, p);
        let dm_slab = HpDofMap::new(&md_slab, HpSpace::H1, spec_slab);
        let nc_slab = md_slab.n_cells();
        let (_, m_slab) =
            assemble_h1_scalar(&md_slab, &dm_slab, &vec![0.0; nc_slab], &vec![1.0; nc_slab]);
        let vol_fem_slab = mass_matrix_constant_integral(&m_slab, md_slab.n_points());
        let rel_slab = (vol_fem_slab - vol_iso_slab).abs() / vol_iso_slab;
        eprintln!(
            "  Slab   Prism p={p}: dofs={:>6} vol_iso={vol_iso_slab:.12} vol_fem={vol_fem_slab:.12} rel={rel_slab:.3e}",
            dm_slab.n_dofs
        );
        assert!(
            rel_slab < 1e-12,
            "slab p={p}: mass integral {vol_fem_slab} vs iso measure {vol_iso_slab} (rel={rel_slab:.3e})"
        );
    }
}

#[test]
fn gate_inversion_fallback_preserves_conformity_and_zero_inverted() {
    // Two positively oriented tetrahedra sharing triangular face [1, 2, 3].
    let mut cm = CellMesh::<3>::new();
    cm.points = vec![
        [0.0, 0.0, 0.0], // 0
        [1.0, 0.0, 0.0], // 1
        [0.0, 1.0, 0.0], // 2
        [0.0, 0.0, 1.0], // 3
        [1.0, 1.0, 1.0], // 4
    ];
    cm.push_cell(CellType::Tet, &[0, 1, 2, 3], 1);
    cm.push_cell(CellType::Tet, &[1, 4, 2, 3], 2);
    cm.push_facet(&[0, 3, 2], 1);
    cm.push_facet(&[0, 1, 3], 1);
    cm.push_facet(&[0, 2, 1], 1);
    cm.push_facet(&[1, 4, 2], 2);
    cm.push_facet(&[4, 3, 2], 2);
    cm.push_facet(&[1, 3, 4], 2);

    // Inject an aggressive p=5 boundary bump on shared edge [1, 2] and shared face [1, 2, 3]
    // driving the Jacobian strongly negative near the center of the patch.
    let p = 5u8;
    let t_int = edge_interior_nodes_01(p as usize);
    let edge_pts: Vec<[f64; 3]> = t_int
        .iter()
        .map(|&t| {
            let bump = 0.85 * (4.0 * t * (1.0 - t));
            [1.0 - t - bump, t - bump, -bump]
        })
        .collect();
    let bary = tri_face_interior_bary(p as usize);
    let face_pts: Vec<[f64; 3]> = bary
        .iter()
        .map(|&[l1, l2, l3]| {
            let bump = 25.0 * l1 * l2 * l3;
            [l1 - bump, l2 - bump, l3 - bump]
        })
        .collect();
    cm.set_ho_geom(HighOrderGeom::<3> {
        max_order: p,
        edge_nodes: vec![([1, 2], p, edge_pts)],
        tri_face_nodes: vec![([1, 2, 3], p, face_pts)],
        quad_face_nodes: Vec::new(),
        cell_nodes: Vec::new(),
    });

    let md_before = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
    let sj0_before = ho_cell_scaled_jacobian_min(&cm, &md_before, 0);
    let sj1_before = ho_cell_scaled_jacobian_min(&cm, &md_before, 1);
    assert!(
        sj0_before < 0.0 || sj1_before < 0.0,
        "test setup must induce negative Jacobian before fallback (sj0={sj0_before}, sj1={sj1_before})"
    );

    let report = validate_and_fix_high_order_mesh(&mut cm, p, false);
    eprintln!(
        "=== Gate 4: Inversion Fallback ===\n  before min_sj=({sj0_before:.4}, {sj1_before:.4}) -> after geom_order={} downgraded={} inverted={} min_sj={:.5}",
        report.geom_order, report.downgraded_cells, report.inverted_cells, report.min_scaled_jacobian
    );
    assert!(report.downgraded_cells > 0, "expected downgraded_cells > 0");
    assert_eq!(report.inverted_cells, 0, "expected inverted_cells == 0");
    assert!(
        report.min_scaled_jacobian > 0.0,
        "expected min_scaled_jacobian > 0.0"
    );

    let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
    md.check().unwrap();
    md.validate_conforming().unwrap();

    // Shared face [1, 2, 3]:
    // Tet 0 = [0, 1, 2, 3] => xi0 = [l1, l2, l3]
    // Tet 1 = [1, 4, 2, 3] => xi1 = [0.0, l2, l3]
    let iso0 = IsoparametricCell::from_mesh(&md, 0);
    let iso1 = IsoparametricCell::from_mesh(&md, 1);
    let mut max_gap = 0.0_f64;
    for &[l1, l2, l3] in &[
        [0.2_f64, 0.3, 0.5],
        [0.5, 0.25, 0.25],
        [0.1, 0.7, 0.2],
        [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
        [0.05, 0.15, 0.8],
        [0.6, 0.35, 0.05],
    ] {
        debug_assert!((l1 + l2 + l3 - 1.0).abs() < 1e-14);
        let x0 = iso0.eval(&[l1, l2, l3]).x;
        let x1 = iso1.eval(&[0.0, l2, l3]).x;
        let gap = dist3(x0, x1);
        max_gap = max_gap.max(gap);
        assert!(
            gap < 1e-13,
            "shared face C^0 mismatch at ({l1},{l2},{l3}): x0={x0:?}, x1={x1:?}, gap={gap:.3e}"
        );
    }
    eprintln!("  shared face max C^0 gap = {max_gap:.3e}");
}

#[test]
fn gate_fmsh_v4_and_v2_v3_compatibility() {
    eprintln!("=== Gate 5: .fmsh v4 Round-Trip & v2/v3 Compatibility ===");

    // 1. p = 5 curved sphere -> v4
    let (cm_sph5, _) = sphere_cell_mesh(0.65, true, Some(5));
    assert!(cm_sph5.has_high_order_geom());
    let vol_sph5 = total_iso_measure(&MixedDiscretisation::from_cell_mesh(&cm_sph5).unwrap());
    let bytes_sph5 = encode(&cm_sph5);
    assert_eq!(
        bytes_sph5[4], 4,
        "p=5 curved sphere must encode as .fmsh v4"
    );
    let back_sph5 = decode::<3>(&bytes_sph5).unwrap();
    assert_eq!(back_sph5.ho_geom, cm_sph5.ho_geom);
    let vol_sph5_back =
        total_iso_measure(&MixedDiscretisation::from_cell_mesh(&back_sph5).unwrap());
    assert!(
        (vol_sph5_back - vol_sph5).abs() < 1e-14,
        "sphere p=5 volume drift after .fmsh v4 round-trip: {}",
        (vol_sph5_back - vol_sph5).abs()
    );
    eprintln!(
        "  Sphere p=5: .fmsh v{} ({} bytes), vol_diff={:.3e}",
        bytes_sph5[4],
        bytes_sph5.len(),
        (vol_sph5_back - vol_sph5).abs()
    );

    // 2. p = 6 curved drilled slab -> v4
    let (cm_slab6, _) = drilled_slab_cell_mesh(0.035, 6);
    assert!(cm_slab6.has_high_order_geom());
    let vol_slab6 = total_iso_measure(&MixedDiscretisation::from_cell_mesh(&cm_slab6).unwrap());
    let bytes_slab6 = encode(&cm_slab6);
    assert_eq!(
        bytes_slab6[4], 4,
        "p=6 curved drilled slab must encode as .fmsh v4"
    );
    let back_slab6 = decode::<3>(&bytes_slab6).unwrap();
    assert_eq!(back_slab6.ho_geom, cm_slab6.ho_geom);
    let vol_slab6_back =
        total_iso_measure(&MixedDiscretisation::from_cell_mesh(&back_slab6).unwrap());
    assert!(
        (vol_slab6_back - vol_slab6).abs() < 1e-14,
        "slab p=6 volume drift after .fmsh v4 round-trip: {}",
        (vol_slab6_back - vol_slab6).abs()
    );
    eprintln!(
        "  Slab   p=6: .fmsh v{} ({} bytes), vol_diff={:.3e}",
        bytes_slab6[4],
        bytes_slab6.len(),
        (vol_slab6_back - vol_slab6).abs()
    );

    // 3. Straight mesh -> v2
    let (cm_v2, _) = sphere_cell_mesh(0.65, false, None);
    assert!(cm_v2.ho_geom.is_none() && cm_v2.edge_nodes.is_empty());
    let bytes_v2 = encode(&cm_v2);
    assert_eq!(bytes_v2[4], 2, "straight mesh must still emit .fmsh v2");
    let back_v2 = decode::<3>(&bytes_v2).unwrap();
    assert!(back_v2.ho_geom.is_none() && back_v2.edge_nodes.is_empty());
    assert_eq!(back_v2.points, cm_v2.points);
    eprintln!(
        "  Sphere p=1: .fmsh v{} ({} bytes)",
        bytes_v2[4],
        bytes_v2.len()
    );

    // 4. Legacy quadratic p = 2 curved mesh (ho_geom: None) -> v3
    let (cm_v3, _) = sphere_cell_mesh(0.65, true, Some(2));
    assert!(cm_v3.ho_geom.is_none() && !cm_v3.edge_nodes.is_empty());
    let vol_v3 = total_iso_measure(&MixedDiscretisation::from_cell_mesh(&cm_v3).unwrap());
    let bytes_v3 = encode(&cm_v3);
    assert_eq!(
        bytes_v3[4], 3,
        "legacy p=2 curved mesh must still emit .fmsh v3"
    );
    let back_v3 = decode::<3>(&bytes_v3).unwrap();
    assert!(back_v3.ho_geom.is_none());
    assert_eq!(back_v3.edge_nodes, cm_v3.edge_nodes);
    let vol_v3_back = total_iso_measure(&MixedDiscretisation::from_cell_mesh(&back_v3).unwrap());
    assert!(
        (vol_v3_back - vol_v3).abs() < 1e-14,
        "sphere p=2 volume drift after .fmsh v3 round-trip: {}",
        (vol_v3_back - vol_v3).abs()
    );
    eprintln!(
        "  Sphere p=2: .fmsh v{} ({} bytes), vol_diff={:.3e}",
        bytes_v3[4],
        bytes_v3.len(),
        (vol_v3_back - vol_v3).abs()
    );
}
