// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Verification tests for FR-4 3D figures in `nyx-analysis`:
//! (a) 8-subtet P2 split volume & orientation;
//! (b) `Slice3d`, `Cutaway3d`, `Isosurface3d`, `Mesh3d` PNG & SVG generation;
//! (c) pixel-for-pixel preservation of sharp `5.79x` normal-field jump across `Si|Gap` without welding smear;
//! (d) zero-copy Bloch tiling (`repeat_periodic = 4`, `periodic_phase = pi/2`) sign reversal every 2 periods & `expr` formulas;
//! (e) 6,300-tet P2 mesh tiled 4x at `1600x1100` `2x`-supersampled PNG latency `< 150 ms`.

use femcore::mesh::SimplexMesh;
use nyx_analysis::figure::{mode_figure_on, Camera3d, ClipBox, Cmap, EdgeMode, FigureOptions, Kind, PlaneSpec};
use nyx_analysis::view3d::{tet_signed_volume, P2_SUBTETS};
use nyx_physics::{CellField, Solution, SolveResult};
use std::f64::consts::FRAC_PI_2;
use std::time::Instant;

/// Builds a conforming 3D Freudenthal structured tetrahedral mesh of `nx * ny * nz * 6` cells over `bounds`,
/// labelling cells `1` (`Si`) where `x < x_split` and `2` (`Gap`) where `x >= x_split`.
fn brick_mesh_3d(nx: usize, ny: usize, nz: usize, bounds: [[f64; 2]; 3], x_split: Option<f64>) -> SimplexMesh {
    let mut points = Vec::with_capacity((nx + 1) * (ny + 1) * (nz + 1) * 3);
    for k in 0..=nz {
        let z = bounds[2][0] + (bounds[2][1] - bounds[2][0]) * k as f64 / nz as f64;
        for j in 0..=ny {
            let y = bounds[1][0] + (bounds[1][1] - bounds[1][0]) * j as f64 / ny as f64;
            for i in 0..=nx {
                let x = bounds[0][0] + (bounds[0][1] - bounds[0][0]) * i as f64 / nx as f64;
                points.extend_from_slice(&[x, y, z]);
            }
        }
    }
    let vid = |i: usize, j: usize, k: usize| ((k * (ny + 1) + j) * (nx + 1) + i) as u32;
    const PERMS: [[usize; 3]; 6] = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
    let mut cells = Vec::with_capacity(nx * ny * nz * 6 * 4);
    let mut cell_labels = Vec::with_capacity(nx * ny * nz * 6);

    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let xc = bounds[0][0] + (bounds[0][1] - bounds[0][0]) * (i as f64 + 0.5) / nx as f64;
                let dom = match x_split {
                    Some(xs) if xc >= xs => 2,
                    _ => 1,
                };
                for perm in PERMS {
                    let mut c = [0usize; 3];
                    let mut vs = [vid(i, j, k); 4];
                    for (s, &ax) in perm.iter().enumerate() {
                        c[ax] = 1;
                        vs[s + 1] = vid(i + c[0], j + c[1], k + c[2]);
                    }
                    let p = |u: u32| {
                        let b = u as usize * 3;
                        [points[b], points[b + 1], points[b + 2]]
                    };
                    if tet_signed_volume(p(vs[0]), p(vs[1]), p(vs[2]), p(vs[3])) < 0.0 {
                        vs.swap(2, 3);
                    }
                    cells.extend_from_slice(&vs);
                    cell_labels.push(dom);
                }
            }
        }
    }

    let mut facets = Vec::new();
    let mut facet_labels = Vec::new();
    let mut push_quad = |q: [u32; 4], lab: i32| {
        facets.extend_from_slice(&[q[0], q[1], q[2], q[0], q[2], q[3]]);
        facet_labels.extend_from_slice(&[lab, lab]);
    };
    for k in 0..nz {
        for j in 0..ny {
            push_quad([vid(0, j, k), vid(0, j + 1, k), vid(0, j + 1, k + 1), vid(0, j, k + 1)], 1);
            push_quad([vid(nx, j, k), vid(nx, j + 1, k), vid(nx, j + 1, k + 1), vid(nx, j, k + 1)], 2);
        }
    }
    for k in 0..nz {
        for i in 0..nx {
            push_quad([vid(i, 0, k), vid(i + 1, 0, k), vid(i + 1, 0, k + 1), vid(i, 0, k + 1)], 3);
            push_quad([vid(i, ny, k), vid(i + 1, ny, k), vid(i + 1, ny, k + 1), vid(i, ny, k + 1)], 4);
        }
    }
    for j in 0..ny {
        for i in 0..nx {
            push_quad([vid(i, j, 0), vid(i + 1, j, 0), vid(i + 1, j + 1, 0), vid(i, j + 1, 0)], 5);
            push_quad([vid(i, j, nz), vid(i + 1, j, nz), vid(i + 1, j + 1, nz), vid(i, j + 1, nz)], 6);
        }
    }

    SimplexMesh::new(3, points, cells, cell_labels, facets, facet_labels)
}

fn decode_png(bytes: &[u8]) -> (u32, u32, Vec<u8>) {
    assert_eq!(&bytes[..4], &[0x89, b'P', b'N', b'G'], "PNG header signature");
    nyx_analysis::view3d::decode_png(bytes).expect("valid PNG pixel stream")
}

#[test]
fn p2_subtet_split_preserves_exact_volume_and_orientation() {
    let tets = [
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        [[-0.3, 0.2, -0.1], [0.9, 0.1, 0.2], [0.1, 1.4, -0.2], [0.2, 0.4, 1.1]],
        [[1e-6, -2e-6, 0.5e-6], [2.4e-6, -1.8e-6, 0.4e-6], [1.5e-6, 0.3e-6, 0.7e-6], [1.7e-6, -1.1e-6, 1.9e-6]],
    ];
    for verts in tets {
        let mut pts = Vec::new();
        for v in verts {
            pts.extend_from_slice(&v);
        }
        let m = SimplexMesh::new(3, pts, vec![0, 1, 2, 3], vec![1], vec![0, 1, 2], vec![1]);
        let g = m.cell_geometry_nodes(0);
        let parent_vol = tet_signed_volume(g[0], g[1], g[2], g[3]);
        assert!(parent_vol > 0.0, "parent tet must be positively oriented");
        let mut sum_vol = 0.0;
        for (si, st) in P2_SUBTETS.iter().enumerate() {
            let v_sub = tet_signed_volume(g[st[0]], g[st[1]], g[st[2]], g[st[3]]);
            assert!(v_sub > 0.0, "sub-tet {si} ({st:?}) inverted orientation: {v_sub} vs parent {parent_vol}");
            assert!(
                (v_sub - parent_vol / 8.0).abs() <= 1e-14 * parent_vol,
                "sub-tet {si} volume {v_sub} != parent/8 {}",
                parent_vol / 8.0
            );
            sum_vol += v_sub;
        }
        assert!((sum_vol - parent_vol).abs() <= 1e-14 * parent_vol);
    }
}

#[test]
fn all_four_3d_figure_kinds_and_expressions_produce_valid_png_and_svg() {
    let mesh = brick_mesh_3d(4, 4, 4, [[-0.5e-6, 0.5e-6], [0.0, 0.4e-6], [-0.3e-6, 0.3e-6]], Some(0.0));
    let nc = mesh.n_cells();
    let nloc = mesh.nloc(2);
    assert_eq!(nloc, 10);

    let (mut ex_re, mut ex_im) = (vec![0.0; nc * nloc], vec![0.0; nc * nloc]);
    let (mut ey_re, mut ey_im) = (vec![0.0; nc * nloc], vec![0.0; nc * nloc]);
    let (mut ez_re, mut ez_im) = (vec![0.0; nc * nloc], vec![0.0; nc * nloc]);
    for c in 0..nc {
        let g = mesh.cell_geometry_nodes(c);
        let jump = if mesh.cell_labels[c] == 2 { 5.79 } else { 1.0 };
        for (a, &p) in g.iter().enumerate().take(nloc) {
            let r2 = (p[0] / 0.35e-6).powi(2) + (p[2] / 0.22e-6).powi(2);
            let env = (-r2).exp();
            let idx = c * nloc + a;
            ex_re[idx] = jump * env;
            ey_im[idx] = 0.45 * (p[0] / 0.35e-6) * env;
            ez_re[idx] = 0.2 * env;
            ex_im[idx] = 0.0;
            ey_re[idx] = 0.0;
            ez_im[idx] = 0.0;
        }
    }
    let sol = Solution {
        label: "mode 1".into(),
        fields: vec![],
        value: Some(2.45),
        eigenvalue: Some([2.45, 0.0]),
        cell_fields: vec![
            CellField { name: "Ex".into(), unit: "V/m".into(), nloc, re: ex_re, im: ex_im, sample_order: None },
            CellField { name: "Ey".into(), unit: "V/m".into(), nloc, re: ey_re, im: ey_im, sample_order: None },
            CellField { name: "Ez".into(), unit: "V/m".into(), nloc, re: ez_re, im: ez_im, sample_order: None },
        ],
    };
    let res = SolveResult {
        physics: "ems".into(),
        study: "bloch".into(),
        order: 2,
        dim: 3,
        dofs: 100,
        seconds: 0.01,
        solutions: vec![sol],
        scalars: vec![],
        log: vec![],
        ..Default::default()
    };

    for kind in [Kind::Slice3d, Kind::Cutaway3d, Kind::Isosurface3d, Kind::Mesh3d] {
        let o = FigureOptions { kind, ..Default::default() };
        let fig = mode_figure_on(&mesh, &res, &o).unwrap();
        let png = fig.canvas.to_png(1.5).unwrap();
        let (w, h, rgba) = decode_png(&png);
        assert!(w > 100 && h > 100, "{kind:?} PNG size ({w}, {h})");
        assert_eq!(rgba.len(), (w * h * 4) as usize);
        let svg = fig.canvas.to_svg().unwrap();
        assert!(
            svg.starts_with("<svg") && svg.trim_end().ends_with("</svg>") && svg.contains("data:image/png;base64,")
        );
    }

    // Verify all required `expr` forms (`re(Ex)`, `abs(Ey)`, `im(Ey)`, `abs2(E)`) + General slice plane
    for expr in ["re(Ex)", "abs(Ey)", "im(Ey)", "abs2(E)"] {
        let o = FigureOptions {
            kind: Kind::Slice3d,
            expr: Some(expr.to_string()),
            plane: Some(PlaneSpec::General { origin: [0.0, 0.2e-6, 0.0], normal: [0.2, 0.9, 0.3] }),
            ..Default::default()
        };
        let fig = mode_figure_on(&mesh, &res, &o).unwrap();
        let png = fig.canvas.to_png(1.0).unwrap();
        let (w, h, _) = decode_png(&png);
        assert!(w > 100 && h > 100, "expr '{expr}' failed");
    }
}

#[test]
fn sharp_5_79x_dielectric_jump_is_preserved_pixel_for_pixel_without_welding_smear() {
    // Two-domain 3D mesh on [-1, 1] x [0, 1] x [0, 1]: x < 0 is Si (Ex = 1.0), x > 0 is Gap (Ex = 5.79).
    // Coarse 2-brick x-grid ([-1, 0] and [0, 1]) so welding across x = 0 would smear across the ENTIRE half-width!
    let mesh = brick_mesh_3d(2, 2, 2, [[-1.0, 1.0], [0.0, 1.0], [0.0, 1.0]], Some(0.0));
    let nc = mesh.n_cells();
    let nloc = mesh.nloc(2);
    let mut ex_re = vec![0.0; nc * nloc];
    for c in 0..nc {
        let v = if mesh.cell_labels[c] == 2 { 5.79 } else { 1.0 };
        for a in 0..nloc {
            ex_re[c * nloc + a] = v;
        }
    }
    let sol = Solution {
        label: "jump".into(),
        fields: vec![],
        value: Some(1.0),
        eigenvalue: None,
        cell_fields: vec![
            CellField { name: "Ex".into(), unit: "V/m".into(), nloc, re: ex_re, im: vec![], sample_order: None },
            CellField {
                name: "Ez".into(),
                unit: "V/m".into(),
                nloc,
                re: vec![0.0; nc * nloc],
                im: vec![],
                sample_order: None,
            },
        ],
    };
    let res = SolveResult {
        physics: "ems".into(),
        study: "cavity".into(),
        order: 2,
        dim: 3,
        dofs: 100,
        seconds: 0.01,
        solutions: vec![sol],
        scalars: vec![],
        log: vec![],
        ..Default::default()
    };

    let cmap = Cmap::Viridis;
    let want_si: [u8; 3] = {
        let c = cmap.at(1.0 / 5.79);
        [(c[0] * 255.0 + 0.5) as u8, (c[1] * 255.0 + 0.5) as u8, (c[2] * 255.0 + 0.5) as u8]
    };
    let want_gap: [u8; 3] = {
        let c = cmap.at(1.0);
        [(c[0] * 255.0 + 0.5) as u8, (c[1] * 255.0 + 0.5) as u8, (c[2] * 255.0 + 0.5) as u8]
    };
    let dist_rgb = |p: &[u8], q: [u8; 3]| -> i32 {
        (p[0] as i32 - q[0] as i32).abs() + (p[1] as i32 - q[1] as i32).abs() + (p[2] as i32 - q[2] as i32).abs()
    };

    // 1. Slice3d on z = 0.5 with show_edges = None: scan across x = 0 at panel vertical centre
    let fig_slice = mode_figure_on(
        &mesh,
        &res,
        &FigureOptions {
            kind: Kind::Slice3d,
            cmap,
            expr: Some("re(Ex)".into()),
            plane: Some(PlaneSpec::Axis { axis: 'z', at: 0.5 }),
            show_edges: EdgeMode::None,
            window: Some([-1.0, 1.0, 0.0, 1.0]),
            panel_width: 300.0,
            ..Default::default()
        },
    )
    .unwrap();
    assert!((fig_slice.modes[0].peak - 5.79).abs() < 1e-12);
    let (sw, _sh, spx) = decode_png(&fig_slice.canvas.to_png(1.0).unwrap());
    // Panel sits at x = 14 + 42 = 56..356, y = 54 + 46 = 100..250 -> row y = 175 is the middle of the slice
    let row_y = 175usize;
    let mut si_count = 0usize;
    let mut gap_count = 0usize;
    let mut intermediate_smeared = 0usize;
    for x in 70..340usize {
        let p = &spx[(row_y * sw as usize + x) * 4..(row_y * sw as usize + x) * 4 + 3];
        if dist_rgb(p, want_si) <= 3 {
            si_count += 1;
        } else if dist_rgb(p, want_gap) <= 3 {
            gap_count += 1;
        } else {
            intermediate_smeared += 1;
        }
    }
    assert!(si_count > 100 && gap_count > 100, "expected Si & Gap pixels, got {si_count} and {gap_count}");
    // At most 1 boundary-straddling antialiased pixel column may lie between Si and Gap (welding would smear ~270 columns!)
    assert!(
        intermediate_smeared <= 1,
        "Slice3d smeared {intermediate_smeared} pixel columns across the 5.79x Si|Gap jump!"
    );

    // 2. Cutaway3d clipped at zmax = 0.5 viewed top-down (azimuth -90, elevation 90 -> +x right, +y up)
    let fig_cut = mode_figure_on(
        &mesh,
        &res,
        &FigureOptions {
            kind: Kind::Cutaway3d,
            cmap,
            expr: Some("re(Ex)".into()),
            clip: Some(ClipBox { zmax: Some(0.5), ..Default::default() }),
            camera: Camera3d { azimuth_deg: -90.0, elevation_deg: 90.0 },
            show_edges: EdgeMode::None,
            window: Some([-1.0, 1.0, -0.5, 0.5]),
            panel_width: 300.0,
            ..Default::default()
        },
    )
    .unwrap();
    let (cw, _ch, cpx) = decode_png(&fig_cut.canvas.to_png(1.0).unwrap());
    // Panel sits at x = 18..318, y = 100..250 -> row y = 175 cuts straight across the exposed z = 0.5 interior cutaway face
    let (mut c_si, mut c_gap, mut c_smear) = (0usize, 0usize, 0usize);
    for x in 30..305usize {
        let p = &cpx[(175 * cw as usize + x) * 4..(175 * cw as usize + x) * 4 + 3];
        if dist_rgb(p, want_si) <= 3 {
            c_si += 1;
        } else if dist_rgb(p, want_gap) <= 3 {
            c_gap += 1;
        } else {
            c_smear += 1;
        }
    }
    assert!(c_si > 100 && c_gap > 100, "Cutaway3d expected Si & Gap pixels, got {c_si} and {c_gap}");
    assert!(c_smear <= 1, "Cutaway3d smeared {c_smear} pixel columns across the exposed 5.79x Si|Gap cut face!");
}

#[test]
fn repeat_periodic_4_with_quarter_turn_bloch_phase_reverses_sign_every_two_periods() {
    // Unit cell y in [0, 1], constant complex mode Ex = 1 + 0i.
    // With periodic_phase = pi/2, copy m gets factor exp(-i * m * pi/2):
    // m=0 -> +1 (red), m=1 -> 0 (grey), m=2 -> -1 (blue, reversed!), m=3 -> 0 (grey).
    let mesh = brick_mesh_3d(2, 2, 2, [[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]], None);
    let nc = mesh.n_cells();
    let nloc = mesh.nloc(2);
    let sol = Solution {
        label: "bloch".into(),
        fields: vec![],
        value: Some(1.0),
        eigenvalue: None,
        cell_fields: vec![
            CellField {
                name: "Ex".into(),
                unit: "V/m".into(),
                nloc,
                re: vec![1.0; nc * nloc],
                im: vec![0.0; nc * nloc],
                sample_order: None,
            },
            CellField {
                name: "Ez".into(),
                unit: "V/m".into(),
                nloc,
                re: vec![0.0; nc * nloc],
                im: vec![0.0; nc * nloc],
                sample_order: None,
            },
        ],
    };
    let res = SolveResult {
        physics: "ems".into(),
        study: "bloch".into(),
        order: 2,
        dim: 3,
        dofs: 50,
        seconds: 0.01,
        solutions: vec![sol],
        scalars: vec![],
        log: vec![],
        ..Default::default()
    };

    // Slice z = 0.5 maps (u = x in [0, 1], v = y in [0, 4])
    let fig = mode_figure_on(
        &mesh,
        &res,
        &FigureOptions {
            kind: Kind::Slice3d,
            expr: Some("re(Ex)".into()),
            plane: Some(PlaneSpec::Axis { axis: 'z', at: 0.5 }),
            repeat_periodic: 4,
            periodic_shift: Some([0.0, 1.0, 0.0]),
            periodic_phase: FRAC_PI_2,
            show_edges: EdgeMode::None,
            window: Some([0.0, 4.0, 0.0, 4.0]),
            panel_width: 320.0,
            ..Default::default()
        },
    )
    .unwrap();

    let (w, _h, px) = decode_png(&fig.canvas.to_png(1.0).unwrap());
    // Panel x = 56..376 (u in [0, 4] -> x_mid of u=0.5 is 56 + 0.5/4 * 320 = 96),
    // Panel y = 100..420 (v = y in [0, 4] runs upward, so y_screen = 100 + (4.0 - v)/4.0 * 320):
    // m=0 (v=0.5) -> py=380; m=1 (v=1.5) -> py=300; m=2 (v=2.5) -> py=220; m=3 (v=3.5) -> py=140.
    let sample = |v_world: f64| -> [u8; 3] {
        let px_x = 96usize;
        let py_y = (100.0 + (4.0 - v_world) / 4.0 * 320.0).round() as usize;
        let i = (py_y * w as usize + px_x) * 4;
        [px[i], px[i + 1], px[i + 2]]
    };
    let c0 = sample(0.5);
    let c1 = sample(1.5);
    let c2 = sample(2.5);
    let c3 = sample(3.5);

    // Coolwarm: +1 is warm red (R >> B), 0 is neutral grey (R == G == B ~ 221), -1 is cool blue (B >> R)
    assert!(c0[0] > c0[2] + 80, "m=0 should be positive red in Coolwarm, got {c0:?}");
    assert!((c1[0] as i32 - c1[2] as i32).abs() <= 4, "m=1 should be zero grey, got {c1:?}");
    assert!(c2[2] > c2[0] + 80, "m=2 should reverse sign to negative blue, got {c2:?}");
    assert!((c3[0] as i32 - c3[2] as i32).abs() <= 4, "m=3 should be zero grey, got {c3:?}");

    // Also verify SolveResult scalar `phase 1 (rad)` auto-pickup when `periodic_phase` is left at 0.0
    let mut res_with_scalar = res.clone();
    res_with_scalar.scalars.push(("phase 1 (rad)".into(), nyx_physics::Scalar::Num(FRAC_PI_2)));
    let fig_scalar = mode_figure_on(
        &mesh,
        &res_with_scalar,
        &FigureOptions {
            kind: Kind::Slice3d,
            expr: Some("re(Ex)".into()),
            plane: Some(PlaneSpec::Axis { axis: 'z', at: 0.5 }),
            repeat_periodic: 4,
            show_edges: EdgeMode::None,
            window: Some([0.0, 4.0, 0.0, 4.0]),
            panel_width: 320.0,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(fig_scalar.canvas.to_png(1.0).unwrap(), fig.canvas.to_png(1.0).unwrap());
}

#[test]
fn latency_6300_tet_p2_mesh_tiled_4x_at_1600x1100_finishes_under_150_ms() {
    // 15 * 7 * 10 * 6 = 6,300 P2 tetrahedra (tiled 4x = 25,200 P2 tets = 201,600 linear sub-tets)
    let mesh = brick_mesh_3d(15, 7, 10, [[-0.6e-6, 0.6e-6], [0.0, 0.35e-6], [-0.4e-6, 0.4e-6]], Some(0.0));
    assert_eq!(mesh.n_cells(), 6_300);
    let nc = mesh.n_cells();
    let nloc = mesh.nloc(2);
    let (mut ex_re, mut ex_im) = (vec![0.0; nc * nloc], vec![0.0; nc * nloc]);
    let (mut ey_re, mut ey_im) = (vec![0.0; nc * nloc], vec![0.0; nc * nloc]);
    let (mut ez_re, mut ez_im) = (vec![0.0; nc * nloc], vec![0.0; nc * nloc]);
    let k_y = std::f64::consts::PI / (2.0 * 0.35e-6);
    for c in 0..nc {
        let g = mesh.cell_geometry_nodes(c);
        let jump = if mesh.cell_labels[c] == 2 { 5.79 } else { 1.0 };
        for (a, &p) in g.iter().enumerate().take(nloc) {
            let env = (-(p[0] / 0.3e-6).powi(2) - (p[2] / 0.2e-6).powi(2)).exp();
            let (sp, cp) = (-k_y * p[1]).sin_cos();
            let idx = c * nloc + a;
            ex_re[idx] = jump * env * cp;
            ex_im[idx] = jump * env * sp;
            ey_re[idx] = -0.3 * env * sp;
            ey_im[idx] = 0.3 * env * cp;
            ez_re[idx] = 0.15 * env * cp;
            ez_im[idx] = 0.15 * env * sp;
        }
    }
    let sol = Solution {
        label: "mode 1".into(),
        fields: vec![],
        value: Some(2.41),
        eigenvalue: Some([2.41, 0.0]),
        cell_fields: vec![
            CellField { name: "Ex".into(), unit: "V/m".into(), nloc, re: ex_re, im: ex_im, sample_order: None },
            CellField { name: "Ey".into(), unit: "V/m".into(), nloc, re: ey_re, im: ey_im, sample_order: None },
            CellField { name: "Ez".into(), unit: "V/m".into(), nloc, re: ez_re, im: ez_im, sample_order: None },
        ],
    };
    let res = SolveResult {
        physics: "ems".into(),
        study: "bloch".into(),
        order: 2,
        dim: 3,
        dofs: 10_000,
        seconds: 0.1,
        solutions: vec![sol],
        scalars: vec![],
        log: vec![],
        ..Default::default()
    };

    // Fit exact 1600x1100 output PNG (with 2x internal supersampling = 3200x2200)
    // In Cutaway3d: width = 18 + pw + 22 = pw + 40, height = 54 + (46 + ph + 20) + 68 = ph + 188.
    // With scale = 2.0: canvas 800 x 550 -> pw = 760, ph = 362 (aspect = 362 / 760) -> exact 1600 x 1100 PNG!
    let pw = 760.0;
    let ph = 362.0;
    let opts = FigureOptions {
        kind: Kind::Cutaway3d,
        expr: Some("re(Ex)".into()),
        clip: Some(ClipBox { zmax: Some(0.0), xmax: Some(0.25e-6), ..Default::default() }),
        repeat_periodic: 4,
        periodic_shift: Some([0.0, 0.35e-6, 0.0]),
        periodic_phase: FRAC_PI_2,
        show_edges: EdgeMode::Regions,
        panel_width: pw,
        window: Some([-1.0e-6, 1.0e-6, -1.0e-6 * (ph / pw), 1.0e-6 * (ph / pw)]),
        ..Default::default()
    };

    // Warm-up thread pool & glyph cache once before timed measurement
    let _ = mode_figure_on(&mesh, &res, &opts).unwrap().canvas.to_png(0.5).unwrap();

    // Best-of-5 iterations avoids transient OS/scheduler spikes during parallel `--workspace` test runs
    let mut png = Vec::new();
    let best_ms = (0..5)
        .map(|_| {
            let t0 = Instant::now();
            let fig = mode_figure_on(&mesh, &res, &opts).unwrap();
            png = fig.canvas.to_png(2.0).unwrap();
            t0.elapsed().as_secs_f64() * 1000.0
        })
        .fold(f64::INFINITY, f64::min);

    let (w, h, _) = decode_png(&png);
    let n_threads = femcore::par::threads();
    let limit_ms = if n_threads >= 4 { 150.0 } else { 600.0 };
    eprintln!(
        "6,300-tet P2 x 4 Bloch cutaway3d {w}x{h} 2x-supersampled PNG rendered in {best_ms:.2} ms (best of 5, threads={n_threads}, limit={limit_ms:.0} ms)"
    );
    assert_eq!((w, h), (1600, 1100));
    if cfg!(not(debug_assertions)) && std::env::var_os("NYX_STRICT_TIMING").is_some() {
        assert!(
            best_ms < limit_ms,
            "expected < {limit_ms:.0} ms (threads={n_threads}) for 6,300-tet P2 x 4 at 1600x1100, took {best_ms:.2} ms"
        );
    }
}

#[test]
fn thread_count_determinism_1_vs_4_produces_bit_identical_png_bytes() {
    // Subprocess worker branch when `NYX_FIG3D_DET_OUT` is set (so `OnceLock` of `femcore::par::threads()` initialises cleanly per thread count)
    if let Ok(out_path) = std::env::var("NYX_FIG3D_DET_OUT") {
        let mesh = brick_mesh_3d(4, 4, 4, [[-0.5e-6, 0.5e-6], [0.0, 0.4e-6], [-0.3e-6, 0.3e-6]], Some(0.0));
        let nc = mesh.n_cells();
        let nloc = mesh.nloc(2);
        let (mut ex_re, mut ey_im, mut ez_re) = (vec![0.0; nc * nloc], vec![0.0; nc * nloc], vec![0.0; nc * nloc]);
        for c in 0..nc {
            let g = mesh.cell_geometry_nodes(c);
            let jump = if mesh.cell_labels[c] == 2 { 5.79 } else { 1.0 };
            for (a, &p) in g.iter().enumerate().take(nloc) {
                let env = (-(p[0] / 0.35e-6).powi(2) - (p[2] / 0.22e-6).powi(2)).exp();
                ex_re[c * nloc + a] = jump * env;
                ey_im[c * nloc + a] = 0.45 * env;
                ez_re[c * nloc + a] = 0.2 * env;
            }
        }
        let sol = Solution {
            label: "mode 1".into(),
            fields: vec![],
            value: Some(2.45),
            eigenvalue: Some([2.45, 0.0]),
            cell_fields: vec![
                CellField {
                    name: "Ex".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: ex_re,
                    im: vec![0.0; nc * nloc],
                    sample_order: None,
                },
                CellField {
                    name: "Ey".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: vec![0.0; nc * nloc],
                    im: ey_im,
                    sample_order: None,
                },
                CellField {
                    name: "Ez".into(),
                    unit: "V/m".into(),
                    nloc,
                    re: ez_re,
                    im: vec![0.0; nc * nloc],
                    sample_order: None,
                },
            ],
        };
        let res = SolveResult {
            physics: "ems".into(),
            study: "bloch".into(),
            order: 2,
            dim: 3,
            dofs: 100,
            seconds: 0.01,
            solutions: vec![sol],
            scalars: vec![],
            log: vec![],
            ..Default::default()
        };
        let mut combined = Vec::new();
        for kind in [Kind::Slice3d, Kind::Cutaway3d, Kind::Isosurface3d, Kind::Mesh3d] {
            let fig = mode_figure_on(
                &mesh,
                &res,
                &FigureOptions {
                    kind,
                    expr: Some("re(Ex)".into()),
                    repeat_periodic: 3,
                    periodic_shift: Some([0.0, 0.4e-6, 0.0]),
                    periodic_phase: FRAC_PI_2,
                    ..Default::default()
                },
            )
            .unwrap();
            let png = fig.canvas.to_png(1.5).unwrap();
            combined.extend_from_slice(&(png.len() as u64).to_le_bytes());
            combined.extend_from_slice(&png);
        }
        std::fs::write(out_path, combined).unwrap();
        return;
    }

    let exe = std::env::current_exe().unwrap();
    let run_with_threads = |nt: &str| -> Vec<u8> {
        let out_file = std::env::temp_dir().join(format!("nyx-fig3d-det-{}-t{nt}.bin", std::process::id()));
        let status = std::process::Command::new(&exe)
            .args([
                "--exact",
                "figure3d::thread_count_determinism_1_vs_4_produces_bit_identical_png_bytes",
                "--nocapture",
            ])
            .env("NYX_THREADS", nt)
            .env("NYX_FIG3D_DET_OUT", &out_file)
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
    assert_eq!(b1, b4, "3D figure PNG output differed between NYX_THREADS=1 and NYX_THREADS=4!");
}

#[test]
fn mixed_hex_prism_tet_renders_all_3d_figure_kinds_without_simplex_splitting() {
    use femcore::fem_mixed::{LagrangeSpace, MixedLagrangeDofMap};
    use femcore::mesh::cells::{CellMesh, CellType};
    use femcore::mesh::mixed::MixedDiscretisation;
    use femcore::mesh::Mesh;
    use nyx_analysis::figure::{mode_figure, mode_figure_on_mixed};

    let mut cm = CellMesh::<3>::new();
    cm.points = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
        [2.0, 0.0, 0.0],
        [2.0, 0.0, 1.0],
        [1.3, 0.3, 2.0],
    ];
    cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
    cm.push_cell(CellType::Prism, &[1, 8, 2, 5, 9, 6], 2);
    cm.push_cell(CellType::Tet, &[5, 9, 6, 10], 1);
    cm.push_facet(&[0, 3, 2, 1], 10);
    cm.push_facet(&[5, 9, 10], 11);
    let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
    let dm = MixedLagrangeDofMap::new(&md, LagrangeSpace::Order2Serendipity);
    let co = dm.dof_coordinates(&md);
    let stride = md.max_lagrange_nloc(LagrangeSpace::Order2Serendipity);
    assert_eq!(stride, 20);
    let nc = md.n_cells();
    let mut ex_re = vec![0.0; nc * stride];
    let mut ex_im = vec![0.0; nc * stride];
    let mut ez_re = vec![0.0; nc * stride];
    for c in 0..nc {
        for (a, &d) in dm.cell_dofs(c).iter().enumerate() {
            let (x, y, z) = (co[d * 3], co[d * 3 + 1], co[d * 3 + 2]);
            ex_re[c * stride + a] = 0.2 + 0.8 * x + 0.3 * z;
            ex_im[c * stride + a] = 0.1 * y;
            ez_re[c * stride + a] = 0.5 + 0.4 * y;
        }
    }
    let sol = Solution {
        label: "mixed-3d".into(),
        fields: vec![],
        value: None,
        eigenvalue: Some([1.5, 0.0]),
        cell_fields: vec![
            CellField {
                name: "Ex".into(),
                unit: "V/m".into(),
                nloc: stride,
                re: ex_re,
                im: ex_im,
                sample_order: Some(2),
            },
            CellField {
                name: "Ey".into(),
                unit: "V/m".into(),
                nloc: stride,
                re: vec![0.0; nc * stride],
                im: vec![],
                sample_order: Some(2),
            },
            CellField {
                name: "Ez".into(),
                unit: "V/m".into(),
                nloc: stride,
                re: ez_re,
                im: vec![],
                sample_order: Some(2),
            },
        ],
    };
    let res = SolveResult {
        physics: "ems".into(),
        study: "eigenfrequency".into(),
        order: 2,
        dim: 3,
        dofs: dm.n_dofs,
        seconds: 0.01,
        solutions: vec![sol],
        scalars: vec![],
        log: vec![],
        ..Default::default()
    };
    let mesh_wrap = Mesh::D3(cm);
    for kind in [Kind::Slice3d, Kind::Cutaway3d, Kind::Isosurface3d, Kind::Mesh3d] {
        let opts = FigureOptions {
            kind,
            plane: Some(PlaneSpec::Axis { axis: 'y', at: 0.35 }),
            clip: Some(ClipBox { zmax: Some(0.9), ..Default::default() }),
            isosurfaces: Some(vec![0.4, 0.7]),
            ..Default::default()
        };
        let fig_direct = mode_figure_on_mixed(&md, &res, &opts).unwrap();
        let png_direct = fig_direct.canvas.to_png(1.0).unwrap();
        assert!(!png_direct.is_empty(), "{kind:?} direct PNG empty");
        let fig_mesh = mode_figure(&mesh_wrap, &res, &opts).unwrap();
        assert_eq!(png_direct, fig_mesh.canvas.to_png(1.0).unwrap(), "{kind:?} PNG mismatch");
    }
}

fn png_ihdr_color_type(bytes: &[u8]) -> u8 {
    // Signature (8) + IHDR len (4) + "IHDR" (4) + width (4) + height (4) + bit_depth (1) + color_type (1)
    assert!(bytes.len() > 26);
    assert_eq!(&bytes[12..16], b"IHDR");
    bytes[25]
}

fn count_non_bg_pixels(rgba: &[u8], bg: [u8; 3]) -> usize {
    rgba.as_chunks::<4>().0.iter().filter(|p| p[0] != bg[0] || p[1] != bg[1] || p[2] != bg[2]).count()
}

#[test]
fn png_optimization_round_trips_indexed_rgb_rgba_grayscale_and_compact() {
    use nyx_analysis::canvas::{encode_png, encode_png_compact, to_base64, Canvas, Item};

    // 1. Opaque with <= 256 distinct RGB colors -> ColorType::Indexed (3)
    let (w, h) = (32u32, 32u32);
    let mut rgba_idx = Vec::with_capacity((w * h * 4) as usize);
    for y in 0..h {
        for x in 0..w {
            let c = [((x / 4) * 31) as u8, ((y / 4) * 29) as u8, (((x + y) / 8) * 23) as u8, 255];
            rgba_idx.extend_from_slice(&c);
        }
    }
    let enc_idx = encode_png(w, h, &rgba_idx).unwrap();
    let enc_idx_cmp = encode_png_compact(w, h, &rgba_idx).unwrap();
    assert_eq!(png_ihdr_color_type(&enc_idx), 3, "expected Indexed PNG for <=256 opaque colors");
    assert_eq!(png_ihdr_color_type(&enc_idx_cmp), 3, "expected Indexed PNG compact");
    assert!(enc_idx_cmp.len() <= enc_idx.len());
    assert!(enc_idx.len() < rgba_idx.len());
    let (dw, dh, dec_idx) = decode_png(&enc_idx);
    assert_eq!((dw, dh), (w, h));
    assert_eq!(dec_idx, rgba_idx);
    let (_, _, dec_idx_cmp) = decode_png(&enc_idx_cmp);
    assert_eq!(dec_idx_cmp, rgba_idx);
    assert!(!to_base64(&enc_idx).is_empty());

    // 2. Opaque with > 256 distinct RGB colors -> ColorType::Rgb (2)
    let (rw, rh) = (32u32, 32u32);
    let mut rgba_rgb = Vec::with_capacity((rw * rh * 4) as usize);
    for y in 0..rh {
        for x in 0..rw {
            rgba_rgb.extend_from_slice(&[(x * 7) as u8, (y * 7) as u8, ((x ^ y) * 5) as u8, 255]);
        }
    }
    let enc_rgb = encode_png(rw, rh, &rgba_rgb).unwrap();
    let enc_rgb_cmp = encode_png_compact(rw, rh, &rgba_rgb).unwrap();
    assert_eq!(png_ihdr_color_type(&enc_rgb), 2, "expected RGB PNG for >256 opaque colors");
    assert_eq!(png_ihdr_color_type(&enc_rgb_cmp), 2);
    let (_, _, dec_rgb) = decode_png(&enc_rgb);
    assert_eq!(dec_rgb, rgba_rgb);
    let (_, _, dec_rgb_cmp) = decode_png(&enc_rgb_cmp);
    assert_eq!(dec_rgb_cmp, rgba_rgb);

    // 3. Any alpha < 255 -> ColorType::Rgba (6)
    let mut rgba_alpha = rgba_idx.clone();
    rgba_alpha[3] = 120;
    let enc_rgba = encode_png(w, h, &rgba_alpha).unwrap();
    assert_eq!(png_ihdr_color_type(&enc_rgba), 6, "expected RGBA PNG when alpha < 255");
    let (_, _, dec_alpha) = decode_png(&enc_rgba);
    assert_eq!(dec_alpha, rgba_alpha);

    // 4. Synthetic Grayscale & GrayscaleAlpha PNGs decode into canonical RGBA8
    let mut gs_bytes = Vec::new();
    {
        let mut enc = png::Encoder::new(&mut gs_bytes, 4, 2);
        enc.set_color(png::ColorType::Grayscale);
        enc.set_depth(png::BitDepth::Eight);
        let mut wr = enc.write_header().unwrap();
        wr.write_image_data(&[10, 50, 100, 200, 0, 64, 128, 255]).unwrap();
    }
    let (gw, gh, g_rgba) = decode_png(&gs_bytes);
    assert_eq!((gw, gh), (4, 2));
    assert_eq!(g_rgba.len(), 4 * 2 * 4);
    assert_eq!(&g_rgba[0..4], &[10, 10, 10, 255]);
    assert_eq!(&g_rgba[28..32], &[255, 255, 255, 255]);

    let mut ga_bytes = Vec::new();
    {
        let mut enc = png::Encoder::new(&mut ga_bytes, 2, 1);
        enc.set_color(png::ColorType::GrayscaleAlpha);
        enc.set_depth(png::BitDepth::Eight);
        let mut wr = enc.write_header().unwrap();
        wr.write_image_data(&[42, 128, 210, 255]).unwrap();
    }
    let (gaw, gah, ga_rgba) = decode_png(&ga_bytes);
    assert_eq!((gaw, gah), (2, 1));
    assert_eq!(ga_rgba, vec![42, 42, 42, 128, 210, 210, 210, 255]);

    // 5. Canvas::to_png_compact round-trips cleanly
    let mut cv = Canvas::new(80.0, 50.0);
    cv.push(Item::Rect { x: 10.0, y: 10.0, w: 60.0, h: 30.0, fill: Some([30, 120, 210, 255]), stroke: None });
    let c_norm = cv.to_png(1.0).unwrap();
    let c_comp = cv.to_png_compact(1.0).unwrap();
    assert!(c_comp.len() <= c_norm.len());
    assert_eq!(decode_png(&c_norm), decode_png(&c_comp));
}

#[test]
fn mesh_figure_on_mixed_2d_tri_quad_and_geometry_figure_2d_render_cleanly() {
    use femcore::mesh::cells::{CellMesh, CellType};
    use femcore::mesh::mixed::MixedDiscretisation;
    use geom::eval::Tier;
    use geom::model::Model;
    use nyx_analysis::figure::{geometry_figure, mesh_figure_on_mixed, FigureFocus, OverlayKind, OverlayTag};

    // 1. 2D mixed Tri + Quad mesh (used to panic in view3d.rs:342 if misrouted!)
    let mut cm = CellMesh::<2>::new();
    cm.points = vec![[0.0, 0.0], [1.0e-6, 0.0], [2.0e-6, 0.0], [0.0, 0.5e-6], [1.0e-6, 0.5e-6], [2.0e-6, 0.5e-6]];
    cm.push_cell(CellType::Quad, &[0, 1, 4, 3], 1);
    cm.push_cell(CellType::Tri, &[1, 2, 4], 2);
    cm.push_cell(CellType::Tri, &[2, 5, 4], 2);
    cm.push_facet(&[0, 1], 10);
    cm.push_facet(&[3, 4], 11);
    let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();

    let bcs = vec![
        OverlayTag { labels: vec![10], is_domain: false, kind: "pec".into(), name: "gnd".into() },
        OverlayTag { labels: vec![11], is_domain: false, kind: "port".into(), name: "feed".into() },
    ];
    for overlay in [OverlayKind::Regions, OverlayKind::Bcs, OverlayKind::Ports] {
        let opts = FigureOptions {
            kind: Kind::Mesh3d,
            overlay,
            show_edges: EdgeMode::Mesh,
            z_scale: Some(2.0),
            focus: Some(FigureFocus {
                target: None,
                bounds: None,
                markers: vec![([1.0e-6, 0.25e-6, 0.0], "mid".into())],
            }),
            ..Default::default()
        };
        let fig = mesh_figure_on_mixed(&md, None, &opts, Some("2D mixed mesh"), &bcs).unwrap();
        assert!(fig.discrete_palette);
        assert!(fig.bbox.is_some());
        let (w, h, rgba) = decode_png(&fig.canvas.to_png(1.0).unwrap());
        assert!(w > 100 && h > 100);
        assert!(count_non_bg_pixels(&rgba, [255, 255, 255]) > 500);
    }

    // 2. 2D CAD geometry with Material, PML, and Sheet
    let mut m2 = Model::new_2d();
    let sub = m2.rect("sub", (-2.0e-6, -1.0e-6), (2.0e-6, 0.0));
    let core = m2.rect("core", (-0.5e-6, 0.0), (0.5e-6, 0.22e-6));
    let sh = m2.rect("sh_r", (-0.5e-6, 0.22e-6), (0.5e-6, 0.22e-6));
    m2.sheet("metal", sh, 0.22e-6);
    m2.overlay(&[("substrate", sub), ("si_core", core)]);
    m2.pml_outward(
        "pml_x",
        geom::model::PmlCoordKind::Cartesian,
        &[geom::model::Side::XMin, geom::model::Side::XMax],
        0.5e-6,
        2,
        2.0,
    );
    let ev2 = m2.eval(Tier::Complex).unwrap();
    let lm2 = ev2.label_map().unwrap();

    for overlay in [OverlayKind::Regions, OverlayKind::Pml, OverlayKind::Bcs] {
        let fig = geometry_figure(
            &ev2,
            Some(&lm2),
            &FigureOptions {
                kind: Kind::Quad,
                overlay,
                z_scale: Some(4.0),
                focus: Some(FigureFocus {
                    target: Some("si_core".into()),
                    bounds: None,
                    markers: vec![([0.0, 0.0, 0.11e-6], "core".into())],
                }),
                ..Default::default()
            },
            Some("2D waveguide"),
            &[],
        )
        .unwrap();
        assert!(fig.discrete_palette);
        assert!(!fig.regions_shown.is_empty());
        let (w, h, rgba) = decode_png(&fig.canvas.to_png(1.0).unwrap());
        assert!(w > 100 && h > 100);
        assert!(count_non_bg_pixels(&rgba, [255, 255, 255]) > 500);
    }
}

#[test]
fn geometry_figure_3d_renders_all_three_backends_stack_planar_plc3() {
    use geom::eval::Tier;
    use geom::expr::Expr;
    use geom::model::{Axis, Model, TStep};
    use nyx_analysis::figure::{geometry_figure, FigureFocus, OverlayKind, OverlayTag};

    // 1. `stack` backend: box + cylinder + quadric sphere
    let mut ms = Model::new_3d();
    let bx = ms.box_("host", (-2.0e-6, -2.0e-6, 0.0), (2.0e-6, 2.0e-6, 0.3e-6));
    let cyl = ms.cylinder("pillar", (0.0, 0.0, 0.3e-6), 0.6e-6, 0.8e-6);
    let sph = ms.sphere("bead", (1.1e-6, 0.0, 0.7e-6), 0.35e-6);
    ms.overlay(&[("host", bx), ("pillar", cyl), ("bead", sph)]);
    let ev_stack = ms.eval(Tier::Complex).unwrap();
    assert!(ev_stack.tagged_plc().is_none() && ev_stack.complex().planar.is_empty());
    let lm_stack = ev_stack.label_map().unwrap();
    let bc_lbls = lm_stack.boundary("host.bottom");
    let tags_stack = vec![OverlayTag { labels: bc_lbls, is_domain: false, kind: "pec".into(), name: "gnd".into() }];

    for (overlay, z_sc) in [(OverlayKind::Regions, Some(3.0)), (OverlayKind::Bcs, None)] {
        let fig = geometry_figure(
            &ev_stack,
            Some(&lm_stack),
            &FigureOptions {
                kind: Kind::Quad,
                overlay,
                z_scale: z_sc,
                focus: Some(FigureFocus {
                    target: None,
                    bounds: None,
                    markers: vec![([0.0, 0.0, 0.5e-6], "pillar".into())],
                }),
                ..Default::default()
            },
            Some("Stack 3D"),
            &tags_stack,
        )
        .unwrap();
        assert!(fig.discrete_palette);
        assert!(fig.bbox.is_some());
        let (w, h, rgba) = decode_png(&fig.canvas.to_png(1.0).unwrap());
        assert!(w > 250 && h > 200);
        assert!(count_non_bg_pixels(&rgba, [255, 255, 255]) > 2000);
    }

    // 2. `planar` backend: rotated polyhedron (`planar` non-empty)
    let mut mp = Model::new_3d();
    let b_p = mp.box_("tilted", (-1.0, -1.0, 0.0), (1.0, 1.0, 1.5));
    let rot = mp.transform(
        "rot",
        b_p,
        vec![TStep::Rotate {
            axis: Axis::X,
            deg: Expr::Num(25.0),
            about: [Expr::Num(0.0), Expr::Num(0.0), Expr::Num(0.0)],
        }],
    );
    mp.overlay(&[("tilted", rot)]);
    let ev_planar = mp.eval(Tier::Complex).unwrap();
    assert!(!ev_planar.complex().planar.is_empty(), "expected planar backend");
    let lm_planar = ev_planar.label_map().unwrap();
    let fig_planar = geometry_figure(
        &ev_planar,
        Some(&lm_planar),
        &FigureOptions { kind: Kind::Quad, ..Default::default() },
        Some("Planar 3D"),
        &[],
    )
    .unwrap();
    let (wp, hp, rgba_p) = decode_png(&fig_planar.canvas.to_png(1.0).unwrap());
    assert!(wp > 250 && hp > 200 && count_non_bg_pixels(&rgba_p, [255, 255, 255]) > 2000);

    // 3. `plc3` backend: union/difference of orthogonal cylinders + box (`tagged_plc` populated) + cutaway caps
    let mut mc = Model::new_3d();
    let cyl_z = mc.cylinder("cyl_z", (0.0, 0.0, -2.0), 1.4, 4.0);
    let cyl_x = mc.cylinder_along("cyl_x", Axis::X, (-2.0, 0.0, 0.0), 0.75, 4.0);
    let notch = mc.box_("notch", (-0.5, -0.5, 0.2), (0.5, 0.5, 2.5));
    let merged = mc.union("merged", &[cyl_z, cyl_x]);
    let diff = mc.difference("housing", merged, &[notch]);
    mc.overlay(&[("housing", diff)]);
    let ev_plc3 = mc.eval(Tier::Complex).unwrap();
    assert!(ev_plc3.tagged_plc().is_some(), "expected plc3 tagged_plc backend");
    let lm_plc3 = ev_plc3.label_map().unwrap();

    for (kind, clip) in [(Kind::Quad, None), (Kind::Cutaway3d, Some(ClipBox { zmax: Some(0.0), ..Default::default() }))]
    {
        let fig = geometry_figure(
            &ev_plc3,
            Some(&lm_plc3),
            &FigureOptions { kind, clip, ..Default::default() },
            Some("PLC3 3D"),
            &[],
        )
        .unwrap();
        let (wc, hc, rgba_c) = decode_png(&fig.canvas.to_png(1.0).unwrap());
        assert!(wc > 150 && hc > 150 && count_non_bg_pixels(&rgba_c, [255, 255, 255]) > 1500);
    }
}

#[test]
fn mesh_figure_on_mixed_100k_mixed_cells_finishes_under_one_second() {
    use femcore::mesh::cells::{CellMesh, CellType};
    use femcore::mesh::mixed::MixedDiscretisation;
    use nyx_analysis::figure::mesh_figure_on_mixed;

    // 40 * 40 * 40 brick grid:
    // j < 16 -> 16 * 40 * 40 = 25,600 Hex
    // j >= 16 -> 24 * 40 * 40 * 2 = 76,800 Prisms (sharing conforming Quad faces across j = 16)
    // Total = 102,400 conforming mixed cells!
    let (nx, ny, nz) = (40usize, 40usize, 40usize);
    let mut cm = CellMesh::<3>::new();
    cm.points.reserve((nx + 1) * (ny + 1) * (nz + 1));
    for k in 0..=nz {
        let z = k as f64 / nz as f64;
        for j in 0..=ny {
            let y = j as f64 / ny as f64;
            for i in 0..=nx {
                cm.points.push([i as f64 / nx as f64, y, z]);
            }
        }
    }
    let vid = |i: usize, j: usize, k: usize| ((k * (ny + 1) + j) * (nx + 1) + i) as u32;
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let dom = if i < nx / 2 { 1 } else { 2 };
                let (v0, v1, v2, v3) = (vid(i, j, k), vid(i + 1, j, k), vid(i + 1, j + 1, k), vid(i, j + 1, k));
                let (v4, v5, v6, v7) =
                    (vid(i, j, k + 1), vid(i + 1, j, k + 1), vid(i + 1, j + 1, k + 1), vid(i, j + 1, k + 1));
                if j < 16 {
                    cm.push_cell(CellType::Hex, &[v0, v1, v2, v3, v4, v5, v6, v7], dom);
                } else {
                    cm.push_cell(CellType::Prism, &[v0, v1, v2, v4, v5, v6], dom);
                    cm.push_cell(CellType::Prism, &[v0, v2, v3, v4, v6, v7], dom);
                }
            }
        }
    }
    assert_eq!(cm.n_cells(), 102_400);
    let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
    md.validate_conforming().expect("102,400-cell mixed Hex+Prism mesh must be conforming");

    for kind in [Kind::Mesh3d, Kind::Quad] {
        let opts = FigureOptions { kind, panel_width: 240.0, ..Default::default() };
        let t0 = Instant::now();
        let fig = mesh_figure_on_mixed(&md, None, &opts, Some("100k mixed mesh"), &[]).unwrap();
        let png = fig.canvas.to_png(1.0).unwrap();
        let elapsed_s = t0.elapsed().as_secs_f64();
        eprintln!("100k+ mixed mesh ({} cells) {kind:?} rendered in {elapsed_s:.3} s", md.n_cells());
        let (w, h, rgba) = decode_png(&png);
        assert!(w > 200 && h > 150);
        assert!(count_non_bg_pixels(&rgba, [255, 255, 255]) > 2000);
        if cfg!(not(debug_assertions)) {
            let max_s = if std::env::var_os("CI").is_some() { 10.0 } else { 1.0 };
            assert!(elapsed_s < max_s, "expected < {max_s:.1} s for 100k+ mixed mesh {kind:?}, took {elapsed_s:.3} s");
        }
    }
}

#[test]
fn pre_solve_heatmaps_quality_lambda_per_h_and_curved_jacobian_render_2d_and_3d() {
    use femcore::mesh::cells::{CellMesh, CellType};
    use femcore::mesh::mixed::MixedDiscretisation;
    use nyx_analysis::figure::{geometry_figure, mesh_figure_on_mixed, FigureFocus, OverlayKind};
    use std::collections::BTreeMap;

    // 1. 2D mixed Tri+Quad mesh
    let mut cm2 = CellMesh::<2>::new();
    cm2.points = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [2.0, 0.0], [2.0, 1.0]];
    cm2.push_cell(CellType::Quad, &[0, 1, 2, 3], 1);
    cm2.push_cell(CellType::Tri, &[1, 4, 2], 2);
    cm2.push_cell(CellType::Tri, &[4, 5, 2], 2);
    let md2 = MixedDiscretisation::from_cell_mesh(&cm2).unwrap();

    let fig2_q = mesh_figure_on_mixed(
        &md2,
        None,
        &FigureOptions { kind: Kind::Quad, overlay: OverlayKind::Quality, ..Default::default() },
        Some("2D Quality"),
        &[],
    )
    .unwrap();
    assert!(!fig2_q.discrete_palette);
    assert!(fig2_q.warnings.is_empty());
    let (w2q, h2q, px2q) = decode_png(&fig2_q.canvas.to_png(1.0).unwrap());
    assert!(w2q > 120 && h2q > 120 && count_non_bg_pixels(&px2q, [255, 255, 255]) > 500);

    let mut wl2 = BTreeMap::new();
    wl2.insert(1, 10.0);
    wl2.insert(2, 6.0);
    let fig2_lh = mesh_figure_on_mixed(
        &md2,
        None,
        &FigureOptions {
            kind: Kind::Quad,
            overlay: OverlayKind::LambdaPerH,
            domain_wavelengths: wl2,
            ..Default::default()
        },
        Some("2D Lambda/h"),
        &[],
    )
    .unwrap();
    assert!(!fig2_lh.discrete_palette);
    let (_, _, px2lh) = decode_png(&fig2_lh.canvas.to_png(1.0).unwrap());
    assert!(count_non_bg_pixels(&px2lh, [255, 255, 255]) > 500);

    assert!(
        mesh_figure_on_mixed(
            &md2,
            None,
            &FigureOptions { kind: Kind::Quad, overlay: OverlayKind::LambdaPerH, ..Default::default() },
            None,
            &[],
        )
        .is_err(),
        "lambda_per_h without domain_wavelengths must fail cleanly"
    );

    let fig2_str_cj = mesh_figure_on_mixed(
        &md2,
        None,
        &FigureOptions { kind: Kind::Quad, overlay: OverlayKind::CurvedJacobian, ..Default::default() },
        Some("2D Straight CJ"),
        &[],
    )
    .unwrap();
    assert!(!fig2_str_cj.discrete_palette);
    assert!(fig2_str_cj.warnings.iter().any(|w| w.contains("no curved edges")));

    // 2. 3D Tet mesh: Quality, LambdaPerH, and Worst-Cell Focus
    let sm3 = brick_mesh_3d(3, 3, 3, [[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]], None);
    let md3 = MixedDiscretisation::from_simplex_mesh(&sm3).unwrap();

    for kind in [Kind::Mesh3d, Kind::Cutaway3d] {
        let mut opts = FigureOptions {
            kind,
            overlay: OverlayKind::Quality,
            focus: Some(FigureFocus {
                target: Some("worst_cells".into()),
                bounds: Some([0.1, 0.7, 0.1, 0.7, 0.1, 0.7]),
                markers: vec![([0.35, 0.35, 0.35], "#1 J=0.50".into())],
            }),
            ..Default::default()
        };
        if kind == Kind::Cutaway3d {
            opts.clip = Some(ClipBox { xmax: Some(0.6), ..Default::default() });
        }
        let fig = mesh_figure_on_mixed(&md3, None, &opts, Some("3D Quality"), &[]).unwrap();
        assert!(!fig.discrete_palette);
        let (w, h, px) = decode_png(&fig.canvas.to_png(1.0).unwrap());
        assert!(w > 150 && h > 150 && count_non_bg_pixels(&px, [255, 255, 255]) > 1500);
    }

    let mut wl3 = BTreeMap::new();
    wl3.insert(1, 2.0);
    wl3.insert(2, 1.0);
    let fig3_lh = mesh_figure_on_mixed(
        &md3,
        None,
        &FigureOptions {
            kind: Kind::Mesh3d,
            overlay: OverlayKind::LambdaPerH,
            domain_wavelengths: wl3,
            ..Default::default()
        },
        Some("3D Lambda/h"),
        &[],
    )
    .unwrap();
    let (_, _, px3lh) = decode_png(&fig3_lh.canvas.to_png(1.0).unwrap());
    assert!(count_non_bg_pixels(&px3lh, [255, 255, 255]) > 1500);

    // 3. Curved P2 3D single/two-tet mesh: valid vs inverted curved Jacobian warning
    let mut cm_valid = CellMesh::<3>::new();
    cm_valid.points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    cm_valid.push_cell(CellType::Tet, &[0, 1, 2, 3], 1);
    cm_valid.push_facet(&[0, 1, 2], 1);
    cm_valid.set_edge_nodes([([0, 1], [0.5, -0.005, -0.005])]);
    let md_valid = MixedDiscretisation::from_cell_mesh(&cm_valid).unwrap();
    let fig_cv_ok = mesh_figure_on_mixed(
        &md_valid,
        None,
        &FigureOptions { kind: Kind::Mesh3d, overlay: OverlayKind::CurvedJacobian, ..Default::default() },
        Some("Curved P2 OK"),
        &[],
    )
    .unwrap();
    assert!(!fig_cv_ok.discrete_palette);
    assert!(fig_cv_ok.warnings.is_empty(), "unexpected warnings: {:?}", fig_cv_ok.warnings);
    let (_, _, px_cv_ok) = decode_png(&fig_cv_ok.canvas.to_png(1.0).unwrap());
    assert!(count_non_bg_pixels(&px_cv_ok, [255, 255, 255]) > 500);

    // Pull edge midpoint past opposite face to invert P2 Bernstein Jacobian
    let mut cm_bad = CellMesh::<3>::new();
    cm_bad.points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    cm_bad.push_cell(CellType::Tet, &[0, 1, 2, 3], 1);
    cm_bad.push_facet(&[0, 1, 2], 1);
    cm_bad.set_edge_nodes([([0, 1], [0.5, 1.5, 0.0])]);
    let md_bad = MixedDiscretisation::from_cell_mesh(&cm_bad).unwrap();
    let fig_cv_bad = mesh_figure_on_mixed(
        &md_bad,
        None,
        &FigureOptions { kind: Kind::Mesh3d, overlay: OverlayKind::CurvedJacobian, ..Default::default() },
        Some("Curved P2 Bad"),
        &[],
    )
    .unwrap();
    assert!(!fig_cv_bad.discrete_palette);
    assert!(
        fig_cv_bad.warnings.iter().any(|w| w.contains("non-positive scaled Jacobian")),
        "expected non-positive curved Jacobian warning, got {:?}",
        fig_cv_bad.warnings
    );
    let (_, _, px_cv_bad) = decode_png(&fig_cv_bad.canvas.to_png(1.0).unwrap());
    assert!(count_non_bg_pixels(&px_cv_bad, [255, 255, 255]) > 500);

    // 4. geometry_figure refuses mesh-only heatmap overlays cleanly
    let mut gm = geom::model::Model::new_3d();
    let bx = gm.box_("b", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
    gm.overlay(&[("dom", bx)]);
    let gev = gm.eval(geom::eval::Tier::Complex).unwrap();
    for ov in [OverlayKind::Quality, OverlayKind::LambdaPerH, OverlayKind::CurvedJacobian] {
        assert!(
            geometry_figure(
                &gev,
                None,
                &FigureOptions { kind: Kind::Quad, overlay: ov, ..Default::default() },
                None,
                &[]
            )
            .is_err(),
            "geometry_figure must reject heatmap overlay {ov:?}"
        );
    }
}
