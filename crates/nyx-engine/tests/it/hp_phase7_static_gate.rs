// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 7.1 arbitrary-order (`p = 3..=8`) 3D static solid mechanics (`sms::static`) gate tests.

use femcore::hp::geom::{edge_interior_nodes_01, quad_face_interior_nodes_01};
use femcore::mesh::cells::{canonical_quad_face, CellMesh, CellType, HighOrderGeom};
use femcore::progress::Progress;
use femcore::props::Materials;
use nyx_engine::Engine;
use nyx_physics::{HpModalData, Mesh, PreparedMesh};
use nyx_sms::problem::{Bc, BcKind, Problem, Study, SymmetryParity, TractionComp};
use nyx_sms::run_prepared;
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

const SI_E_PA: f64 = 169.0e9;
const SI_NU: f64 = 0.28;
const SI_RHO: f64 = 2329.0;
const SI_ALPHA: f64 = 2.6e-6;

fn call(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command `{name}` failed: {err}"))
}

fn iso_mat(e_pa: f64, nu: f64, rho: f64) -> Materials {
    let mut m = Materials::default();
    m.set(1, "E", e_pa);
    m.set(1, "nu", nu);
    m.set(1, "rho", rho);
    m
}

/// Builds a conforming `nx x ny x nz` swept `Prism` box `[0, lx] x [0, ly] x [0, lz]` with face
/// labels `1: -x, 2: +x, 3: -y, 4: +y, 5: -z, 6: +z`.
fn prism_box_mesh(nx: usize, ny: usize, nz: usize, lx: f64, ly: f64, lz: f64) -> Mesh {
    let mut cm = CellMesh::<3>::new();
    let idx = |i: usize, j: usize, k: usize| -> u32 { ((k * (ny + 1) + j) * (nx + 1) + i) as u32 };
    for k in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                cm.points.push([lx * (i as f64 / nx as f64), ly * (j as f64 / ny as f64), lz * (k as f64 / nz as f64)]);
            }
        }
    }
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let (v000, v100, v110, v010) = (idx(i, j, k), idx(i + 1, j, k), idx(i + 1, j + 1, k), idx(i, j + 1, k));
                let (v001, v101, v111, v011) =
                    (idx(i, j, k + 1), idx(i + 1, j, k + 1), idx(i + 1, j + 1, k + 1), idx(i, j + 1, k + 1));
                cm.push_cell(CellType::Prism, &[v000, v100, v110, v001, v101, v111], 1);
                cm.push_cell(CellType::Prism, &[v000, v110, v010, v001, v111, v011], 1);
            }
        }
    }
    for k in 0..nz {
        for j in 0..ny {
            cm.push_facet(&[idx(0, j, k), idx(0, j, k + 1), idx(0, j + 1, k + 1), idx(0, j + 1, k)], 1);
            cm.push_facet(&[idx(nx, j, k), idx(nx, j + 1, k), idx(nx, j + 1, k + 1), idx(nx, j, k + 1)], 2);
        }
    }
    for k in 0..nz {
        for i in 0..nx {
            cm.push_facet(&[idx(i, 0, k), idx(i + 1, 0, k), idx(i + 1, 0, k + 1), idx(i, 0, k + 1)], 3);
            cm.push_facet(&[idx(i, ny, k), idx(i, ny, k + 1), idx(i + 1, ny, k + 1), idx(i + 1, ny, k)], 4);
        }
    }
    for j in 0..ny {
        for i in 0..nx {
            cm.push_facet(&[idx(i, j, 0), idx(i + 1, j + 1, 0), idx(i + 1, j, 0)], 5);
            cm.push_facet(&[idx(i, j, 0), idx(i, j + 1, 0), idx(i + 1, j + 1, 0)], 5);
            cm.push_facet(&[idx(i, j, nz), idx(i + 1, j, nz), idx(i + 1, j + 1, nz)], 6);
            cm.push_facet(&[idx(i, j, nz), idx(i + 1, j + 1, nz), idx(i, j + 1, nz)], 6);
        }
    }
    Mesh::D3(cm)
}

/// Builds a conforming `nx x ny x nz` swept `Hex` box `[0, lx] x [0, ly] x [0, lz]` with face
/// labels `1: -x, 2: +x, 3: -y, 4: +y, 5: -z, 6: +z`.
fn hex_box_mesh(nx: usize, ny: usize, nz: usize, lx: f64, ly: f64, lz: f64) -> Mesh {
    let mut cm = CellMesh::<3>::new();
    let idx = |i: usize, j: usize, k: usize| -> u32 { ((k * (ny + 1) + j) * (nx + 1) + i) as u32 };
    for k in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                cm.points.push([lx * (i as f64 / nx as f64), ly * (j as f64 / ny as f64), lz * (k as f64 / nz as f64)]);
            }
        }
    }
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                cm.push_cell(
                    CellType::Hex,
                    &[
                        idx(i, j, k),
                        idx(i + 1, j, k),
                        idx(i + 1, j + 1, k),
                        idx(i, j + 1, k),
                        idx(i, j, k + 1),
                        idx(i + 1, j, k + 1),
                        idx(i + 1, j + 1, k + 1),
                        idx(i, j + 1, k + 1),
                    ],
                    1,
                );
            }
        }
    }
    for k in 0..nz {
        for j in 0..ny {
            cm.push_facet(&[idx(0, j, k), idx(0, j, k + 1), idx(0, j + 1, k + 1), idx(0, j + 1, k)], 1);
            cm.push_facet(&[idx(nx, j, k), idx(nx, j + 1, k), idx(nx, j + 1, k + 1), idx(nx, j, k + 1)], 2);
        }
    }
    for k in 0..nz {
        for i in 0..nx {
            cm.push_facet(&[idx(i, 0, k), idx(i + 1, 0, k), idx(i + 1, 0, k + 1), idx(i, 0, k + 1)], 3);
            cm.push_facet(&[idx(i, ny, k), idx(i, ny, k + 1), idx(i + 1, ny, k + 1), idx(i + 1, ny, k)], 4);
        }
    }
    for j in 0..ny {
        for i in 0..nx {
            cm.push_facet(&[idx(i, j, 0), idx(i, j + 1, 0), idx(i + 1, j + 1, 0), idx(i + 1, j, 0)], 5);
            cm.push_facet(&[idx(i, j, nz), idx(i + 1, j, nz), idx(i + 1, j + 1, nz), idx(i, j + 1, nz)], 6);
        }
    }
    Mesh::D3(cm)
}

/// Builds a conforming `nx x ny x nz` `Tet` box (6 tets per brick) `[0, lx] x [0, ly] x [0, lz]`.
fn tet_box_mesh(nx: usize, ny: usize, nz: usize, lx: f64, ly: f64, lz: f64) -> Mesh {
    let mut cm = CellMesh::<3>::new();
    let idx = |i: usize, j: usize, k: usize| -> u32 { ((k * (ny + 1) + j) * (nx + 1) + i) as u32 };
    for k in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                cm.points.push([lx * (i as f64 / nx as f64), ly * (j as f64 / ny as f64), lz * (k as f64 / nz as f64)]);
            }
        }
    }
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let v0 = idx(i, j, k);
                let v1 = idx(i + 1, j, k);
                let v2 = idx(i + 1, j + 1, k);
                let v3 = idx(i, j + 1, k);
                let v4 = idx(i, j, k + 1);
                let v5 = idx(i + 1, j, k + 1);
                let v6 = idx(i + 1, j + 1, k + 1);
                let v7 = idx(i, j + 1, k + 1);
                // Kuhn 6-tet decomposition along diagonal (v0 -> v6)
                cm.push_cell(CellType::Tet, &[v0, v1, v2, v6], 1);
                cm.push_cell(CellType::Tet, &[v0, v2, v3, v6], 1);
                cm.push_cell(CellType::Tet, &[v0, v3, v7, v6], 1);
                cm.push_cell(CellType::Tet, &[v0, v7, v4, v6], 1);
                cm.push_cell(CellType::Tet, &[v0, v4, v5, v6], 1);
                cm.push_cell(CellType::Tet, &[v0, v5, v1, v6], 1);
            }
        }
    }
    for k in 0..nz {
        for j in 0..ny {
            cm.push_facet(&[idx(0, j, k), idx(0, j, k + 1), idx(0, j + 1, k + 1)], 1);
            cm.push_facet(&[idx(0, j, k), idx(0, j + 1, k + 1), idx(0, j + 1, k)], 1);
            cm.push_facet(&[idx(nx, j, k), idx(nx, j + 1, k + 1), idx(nx, j + 1, k)], 2);
            cm.push_facet(&[idx(nx, j, k), idx(nx, j, k + 1), idx(nx, j + 1, k + 1)], 2);
        }
    }
    for k in 0..nz {
        for i in 0..nx {
            cm.push_facet(&[idx(i, 0, k), idx(i + 1, 0, k), idx(i + 1, 0, k + 1)], 3);
            cm.push_facet(&[idx(i, 0, k), idx(i + 1, 0, k + 1), idx(i, 0, k + 1)], 3);
            cm.push_facet(&[idx(i, ny, k), idx(i, ny, k + 1), idx(i + 1, ny, k + 1)], 4);
            cm.push_facet(&[idx(i, ny, k), idx(i + 1, ny, k + 1), idx(i + 1, ny, k)], 4);
        }
    }
    for j in 0..ny {
        for i in 0..nx {
            cm.push_facet(&[idx(i, j, 0), idx(i + 1, j + 1, 0), idx(i + 1, j, 0)], 5);
            cm.push_facet(&[idx(i, j, 0), idx(i, j + 1, 0), idx(i + 1, j + 1, 0)], 5);
            cm.push_facet(&[idx(i, j, nz), idx(i + 1, j, nz), idx(i + 1, j + 1, nz)], 6);
            cm.push_facet(&[idx(i, j, nz), idx(i + 1, j + 1, nz), idx(i, j + 1, nz)], 6);
        }
    }
    Mesh::D3(cm)
}

#[test]
fn uniaxial_and_quadratic_traction_patch_tests_tet_prism_hex() {
    let lx = 1.0e-6;
    let ly = 1.0e-6;
    let lz = 0.5e-6;
    let sigma0 = 1.0e7;
    let mu = SI_E_PA / (2.0 * (1.0 + SI_NU));
    // Scale s keeps displacement O(1e-9 m) and stress O(1e7 Pa).
    let s = 1.0e8;

    let cases: [(&str, Mesh); 3] = [
        ("tet", tet_box_mesh(2, 2, 1, lx, ly, lz)),
        ("prism", prism_box_mesh(2, 2, 1, lx, ly, lz)),
        ("hex", hex_box_mesh(2, 2, 1, lx, ly, lz)),
    ];

    for (name, mesh) in cases {
        let prep = PreparedMesh::from_mesh(mesh);
        for order in [3usize, 4usize] {
            // 1. Uniaxial tension: exact linear displacement and constant stress sigma_xx = sigma0.
            let mut pu = Problem::new(Study::Static, order);
            pu.materials = iso_mat(SI_E_PA, SI_NU, SI_RHO);
            pu.bcs = vec![
                Bc { labels: vec![1, 3, 5], kind: BcKind::Symmetry { parity: SymmetryParity::Even } },
                Bc { labels: vec![2], kind: BcKind::Load([sigma0, 0.0, 0.0]) },
            ];
            let ru = run_prepared(&prep, &pu, &Progress::new()).unwrap();
            assert_eq!(ru.order, order as u8);
            assert_eq!(ru.dim, 3);
            assert_eq!(ru.study, "static");
            let umax_ex = (sigma0 / SI_E_PA) * (lx * lx + (SI_NU * ly).powi(2) + (SI_NU * lz).powi(2)).sqrt();
            let err_u = (ru.scalar("max |u| (m)").unwrap() - umax_ex).abs() / umax_ex;
            let err_vm = (ru.scalar("max von Mises (Pa)").unwrap() - sigma0).abs() / sigma0;
            assert!(err_u < 1e-10, "{name} p={order} uniaxial u err={err_u:e}");
            assert!(err_vm < 1e-10, "{name} p={order} uniaxial vm err={err_vm:e}");
            let sol = &ru.solutions[0];
            assert!(sol.fields.iter().all(|f| f.sample_order == Some(2)));
            assert!(sol.cell_fields.iter().all(|cf| cf.sample_order == Some(2)));
            let hp = HpModalData::of(&ru).expect("hp_modes payload attached");
            assert_eq!(hp.solutions[0].unit, "m");
            assert!(hp.solutions[0].im.is_empty());

            // 2. Exact divergence-free cubic polynomial field with pure quadratic tractions:
            // u = s * (x^3 - 3 x y^2, y^3 - 3 x^2 y, 0)
            // sigma_xx = 6 mu s (x^2 - y^2), sigma_yy = -sigma_xx, sigma_xy = -12 mu s x y
            // sigma_zz = sigma_yz = sigma_xz = 0
            // Exact Even symmetry on x=0, y=0, z=0; exact traction-free on z=lz.
            let c6 = 6.0 * mu * s;
            let c12 = -12.0 * mu * s;
            let mut pq = Problem::new(Study::Static, order);
            pq.materials = iso_mat(SI_E_PA, SI_NU, SI_RHO);
            pq.bcs = vec![
                Bc { labels: vec![1, 3, 5], kind: BcKind::Symmetry { parity: SymmetryParity::Even } },
                Bc {
                    labels: vec![2],
                    kind: BcKind::LoadExpr([
                        TractionComp::Expr(format!("{c6:.17e} * ({lx:.17e}*{lx:.17e} - y*y)")),
                        TractionComp::Expr(format!("{c12:.17e} * {lx:.17e} * y")),
                        TractionComp::Const(0.0),
                    ]),
                },
                Bc {
                    labels: vec![4],
                    kind: BcKind::LoadExpr([
                        TractionComp::Expr(format!("{c12:.17e} * x * {ly:.17e}")),
                        TractionComp::Expr(format!("{c6:.17e} * ({ly:.17e}*{ly:.17e} - x*x)")),
                        TractionComp::Const(0.0),
                    ]),
                },
            ];
            let rq = run_prepared(&prep, &pq, &Progress::new()).unwrap();
            let umax_q = s * 2.0_f64.sqrt() * 2.0 * lx.powi(3);
            let vm_max_q = 12.0 * 3.0_f64.sqrt() * mu * s * lx * lx;
            let err_uq = (rq.scalar("max |u| (m)").unwrap() - umax_q).abs() / umax_q;
            let err_vmq = (rq.scalar("max von Mises (Pa)").unwrap() - vm_max_q).abs() / vm_max_q;
            assert!(err_uq < 1e-10, "{name} p={order} quadratic-traction u err={err_uq:e}");
            assert!(err_vmq < 1e-10, "{name} p={order} quadratic-traction vm err={err_vmq:e}");
        }
    }
}

/// Builds a curved 3-patch positive-octant thick-walled spherical shell `[a, b]` using `Hex`
/// elements. When `geom_order == 2`, attaches quadratic `edge_nodes` and `quad_face_nodes`; when
/// `geom_order >= 3`, attaches exact `HighOrderGeom<3>` GLL interior nodes on every edge and face.
fn spherical_shell_octant_hex_mesh(nr: usize, nt: usize, a: f64, b: f64, geom_order: u8) -> Mesh {
    let mut cm = CellMesh::<3>::new();
    let mut vmap: BTreeMap<(usize, usize, usize, usize), u32> = BTreeMap::new();
    let mut p_meta: BTreeMap<u32, [f64; 4]> = BTreeMap::new();

    // Map cube boundary coordinate `(px, py, pz)` in `[0, 1]^3` with `max = 1` and radius `r`.
    let project = |r: f64, c: [f64; 3]| -> [f64; 3] {
        let len = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
        [r * c[0] / len, r * c[1] / len, r * c[2] / len]
    };

    let mut points: Vec<[f64; 3]> = Vec::new();
    let mut get_v = |ir: usize, ix: usize, iy: usize, iz: usize| -> u32 {
        *vmap.entry((ir, ix, iy, iz)).or_insert_with(|| {
            let r = a + (b - a) * (ir as f64 / nr as f64);
            let c = [ix as f64 / nt as f64, iy as f64 / nt as f64, iz as f64 / nt as f64];
            let id = points.len() as u32;
            points.push(project(r, c));
            p_meta.insert(id, [r, c[0], c[1], c[2]]);
            id
        })
    };

    // Three right-handed gnomonic patches covering the positive octant:
    // Patch 0 (+x): k -> x, s -> y, t -> z
    // Patch 1 (+y): k -> y, s -> z, t -> x
    // Patch 2 (+z): k -> z, s -> x, t -> y
    for patch in 0..3usize {
        let cube = |s: usize, t: usize| -> (usize, usize, usize) {
            match patch {
                0 => (nt, s, t),
                1 => (t, nt, s),
                _ => (s, t, nt),
            }
        };
        for ir in 0..nr {
            for is in 0..nt {
                for it in 0..nt {
                    let mut v = |dr: usize, ds: usize, dt: usize| -> u32 {
                        let (ix, iy, iz) = cube(is + ds, it + dt);
                        get_v(ir + dr, ix, iy, iz)
                    };
                    let v000 = v(0, 0, 0);
                    let v100 = v(1, 0, 0);
                    let v110 = v(1, 1, 0);
                    let v010 = v(0, 1, 0);
                    let v001 = v(0, 0, 1);
                    let v101 = v(1, 0, 1);
                    let v111 = v(1, 1, 1);
                    let v011 = v(0, 1, 1);
                    cm.push_cell(CellType::Hex, &[v000, v100, v110, v010, v001, v101, v111, v011], 1);
                    if ir == 0 {
                        cm.push_facet(&[v000, v001, v011, v010], 4);
                    }
                    if ir + 1 == nr {
                        cm.push_facet(&[v100, v110, v111, v101], 5);
                    }
                    if is == 0 {
                        let lbl = match patch {
                            0 => 2, // y = 0
                            1 => 3, // z = 0
                            _ => 1, // x = 0
                        };
                        cm.push_facet(&[v000, v100, v101, v001], lbl);
                    }
                    if it == 0 {
                        let lbl = match patch {
                            0 => 3, // z = 0
                            1 => 1, // x = 0
                            _ => 2, // y = 0
                        };
                        cm.push_facet(&[v000, v010, v110, v100], lbl);
                    }
                }
            }
        }
    }
    cm.points = points;

    // Collect unique edges and quad faces for exact spherical projection.
    let mut edge_set = BTreeSet::<[u32; 2]>::new();
    let mut quad_set = BTreeSet::<[u32; 4]>::new();
    for ci in 0..cm.n_cells() {
        let vs = cm.cell(ci);
        for &(la, lb) in femcore::mesh::mixed::HEX_EDGES.iter() {
            let (u, v) = (vs[la], vs[lb]);
            edge_set.insert([u.min(v), u.max(v)]);
        }
        for lq in femcore::mesh::mixed::HEX_QUAD_FACES {
            quad_set.insert(canonical_quad_face([vs[lq[0]], vs[lq[1]], vs[lq[2]], vs[lq[3]]]));
        }
    }

    let lerp_proj = |ids: &[u32], weights: &[f64]| -> [f64; 3] {
        let mut r = 0.0;
        let mut c = [0.0; 3];
        for (&id, &w) in ids.iter().zip(weights) {
            let m = p_meta[&id];
            r += w * m[0];
            c[0] += w * m[1];
            c[1] += w * m[2];
            c[2] += w * m[3];
        }
        project(r, c)
    };

    if geom_order == 2 {
        for e in edge_set {
            cm.edge_nodes.push((e, lerp_proj(&e, &[0.5, 0.5])));
        }
        for q in quad_set {
            cm.quad_face_nodes.push((q, lerp_proj(&q, &[0.25; 4])));
        }
    } else if geom_order >= 3 {
        let mut ho = HighOrderGeom::<3> { max_order: geom_order, ..Default::default() };
        let ts = edge_interior_nodes_01(geom_order as usize);
        for e in edge_set {
            let pts: Vec<[f64; 3]> = ts.iter().map(|&t| lerp_proj(&e, &[1.0 - t, t])).collect();
            ho.edge_nodes.push((e, geom_order, pts));
        }
        let uvs = quad_face_interior_nodes_01(geom_order as usize);
        for q in quad_set {
            let pts: Vec<[f64; 3]> = uvs
                .iter()
                .map(|&[u, v]| lerp_proj(&q, &[(1.0 - u) * (1.0 - v), u * (1.0 - v), u * v, (1.0 - u) * v]))
                .collect();
            ho.quad_face_nodes.push((q, geom_order, pts));
        }
        cm.ho_geom = Some(ho);
    }

    Mesh::D3(cm)
}

#[test]
fn curved_thick_walled_pressurized_spherical_shell_lame_p4_beats_p2() {
    let (a, b, p_in) = (1.0_f64, 2.0_f64, 1.0e6_f64);
    let (e_pa, nu, rho) = (70.0e9_f64, 0.3_f64, 2700.0_f64);
    let factor = p_in * a.powi(3) / (b.powi(3) - a.powi(3));
    let lame_ur = |r: f64| factor / e_pa * ((1.0 - 2.0 * nu) * r + (1.0 + nu) * b.powi(3) / (2.0 * r * r));
    let lame_sig_rr = |r: f64| factor * (1.0 - b.powi(3) / r.powi(3));
    let lame_sig_th = |r: f64| factor * (1.0 + b.powi(3) / (2.0 * r.powi(3)));
    let lame_vm = |r: f64| (lame_sig_th(r) - lame_sig_rr(r)).abs();

    let solve_shell = |order: usize, geom_order: u8| {
        let mesh = spherical_shell_octant_hex_mesh(2, 2, a, b, geom_order);
        let prep = PreparedMesh::from_mesh(mesh);
        let mixed = prep.check_and_mixed().unwrap();
        let mut p = Problem::new(Study::Static, order);
        p.materials = iso_mat(e_pa, nu, rho);
        p.bcs = vec![
            Bc { labels: vec![1, 2, 3], kind: BcKind::Symmetry { parity: SymmetryParity::Even } },
            Bc {
                labels: vec![4],
                kind: BcKind::LoadExpr([
                    TractionComp::Expr(format!("{:.17e} * x", p_in / a)),
                    TractionComp::Expr(format!("{:.17e} * y", p_in / a)),
                    TractionComp::Expr(format!("{:.17e} * z", p_in / a)),
                ]),
            },
        ];
        let res = run_prepared(&prep, &p, &Progress::new()).unwrap();
        let p2_dm =
            femcore::fem_mixed::MixedLagrangeDofMap::new(&mixed, femcore::fem_mixed::LagrangeSpace::Order2Serendipity);
        let sol = &res.solutions[0];
        let u_f = sol.field("u").unwrap();
        let vm_f = sol.field("von Mises").unwrap();
        let sxx = sol.field("sxx").unwrap();
        let syy = sol.field("syy").unwrap();
        let szz = sol.field("szz").unwrap();
        let sxy = sol.field("sxy").unwrap();
        let syz = sol.field("syz").unwrap();
        let sxz = sol.field("sxz").unwrap();

        // Evaluate exact curved physical coordinates at each P2 node via `IsoparametricCell`
        // (supports both `geom_order = 2` `edge_nodes` and `geom_order = 4` `ho_geom`).
        let mut p2_coords = vec![[0.0_f64; 3]; p2_dm.n_dofs];
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        for c_idx in 0..mixed.n_cells() {
            let iso = femcore::fem_mixed::IsoparametricCell::from_mesh(&mixed, c_idx);
            let ref_nodes = femcore::fem_mixed::lagrange_ref_nodes(
                mixed.cell_type(c_idx),
                femcore::fem_mixed::LagrangeSpace::Order2Serendipity,
            );
            for (local_a, &gd) in p2_dm.cell_dofs(c_idx).iter().enumerate() {
                p2_coords[gd] = iso.eval_into(&ref_nodes[local_a], &mut sn, &mut sdn).x;
            }
        }

        let mut max_ur_err = 0.0_f64;
        let mut max_sth_err = 0.0_f64;
        for (i, &[x, y, z]) in p2_coords.iter().enumerate() {
            let r = (x * x + y * y + z * z).sqrt();
            if (r - a).abs() > 0.05 && (r - b).abs() > 0.05 {
                let (nx, ny, nz) = (x / r, y / r, z / r);
                let ur_num = u_f.values[3 * i] * nx + u_f.values[3 * i + 1] * ny + u_f.values[3 * i + 2] * nz;
                max_ur_err = max_ur_err.max((ur_num - lame_ur(r)).abs() / lame_ur(a));
                // Trace of Cauchy stress = sigma_rr + 2 sigma_theta -> sigma_theta = 0.5 * (tr(sigma) - n^T sigma n).
                let s_rr = sxx.values[i] * nx * nx
                    + syy.values[i] * ny * ny
                    + szz.values[i] * nz * nz
                    + 2.0 * (sxy.values[i] * nx * ny + syz.values[i] * ny * nz + sxz.values[i] * nx * nz);
                let tr = sxx.values[i] + syy.values[i] + szz.values[i];
                let s_th = 0.5 * (tr - s_rr);
                max_sth_err = max_sth_err.max((s_th - lame_sig_th(r)).abs() / lame_sig_th(a));
            }
        }
        let umax_err = (res.scalar("max |u| (m)").unwrap() - lame_ur(a)).abs() / lame_ur(a);
        let vmax_err = (vm_f.values.iter().cloned().fold(0.0_f64, f64::max) - lame_vm(a)).abs() / lame_vm(a);
        (umax_err, vmax_err, max_ur_err, max_sth_err)
    };

    let (u2, vm2, ur2, st2) = solve_shell(2, 2);
    let (u4, vm4, ur4, st4) = solve_shell(4, 4);
    eprintln!(
        "lame spherical shell errors: p2(umax={u2:.3e}, vm={vm2:.3e}, ur_int={ur2:.3e}, sig_th_int={st2:.3e}) vs p4(umax={u4:.3e}, vm={vm4:.3e}, ur_int={ur4:.3e}, sig_th_int={st4:.3e})"
    );
    assert!(u4 < 1e-4, "p4 max |u| err={u4:e} (p2={u2:e})");
    assert!(vm4 < 5e-3, "p4 max von Mises err={vm4:e} (p2={vm2:e})");
    assert!(ur4 < 1e-4, "p4 interior u_r err={ur4:e} (p2={ur2:e})");
    assert!(st4 < 5e-3, "p4 interior sigma_theta err={st4:e} (p2={st2:e})");
    assert!(u4 * 10.0 < u2, "expected p4 u error ({u4:e}) << p2 ({u2:e})");
    assert!(vm4 * 10.0 < vm2, "expected p4 vm error ({vm4:e}) << p2 ({vm2:e})");
    assert!(st4 * 10.0 < st2, "expected p4 sigma_theta error ({st4:e}) << p2 ({st2:e})");
}

#[test]
fn free_thermal_expansion_silicon_block_p3_via_engine() {
    let (lx, ly, lz) = (1.0e-6_f64, 0.8e-6_f64, 0.6e-6_f64);
    let dt = 100.0_f64;
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "thermal_p3", "dim": 3 }));
    call(&mut e, "add_box", json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [lx, ly, lz] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "si", "input": "box" }] }));
    call(&mut e, "set_mesh", json!({ "h": 0.5e-6 }));
    call(&mut e, "add_physics", json!({ "physics": "sms", "study": "static", "order": 3 }));
    call(
        &mut e,
        "set_physics_params",
        json!({
            "physics": "sms",
            "params": {
                "thermal": "uniform",
                "temperature": 293.15 + dt,
                "t_ref": 293.15
            }
        }),
    );
    call(
        &mut e,
        "set_material",
        json!({
            "physics": "sms",
            "region": "si",
            "material": { "E": SI_E_PA, "nu": SI_NU, "rho": SI_RHO, "alpha": SI_ALPHA }
        }),
    );
    for face in ["outer & plane(x = 0)", "outer & plane(y = 0)", "outer & plane(z = 0)"] {
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "sms", "on": face, "kind": "symmetry", "params": { "parity": "even" } }),
        );
    }
    call(&mut e, "mesh_build", json!({}));
    call(&mut e, "solve_run", json!({}));
    let (res, _) = e.result("sms").unwrap();
    let umax = res.scalar("max |u| (m)").unwrap();
    let vmax = res.scalar("max von Mises (Pa)").unwrap();
    let umax_ex = SI_ALPHA * dt * (lx * lx + ly * ly + lz * lz).sqrt();
    assert!((umax - umax_ex).abs() / umax_ex < 1e-10, "umax={umax:e} vs exact={umax_ex:e}");
    assert!(vmax < 1e-3, "expected zero thermal stress, got max von Mises={vmax:e} Pa");
}

#[test]
fn static_p4_iterative_pmg_matches_direct_via_engine() {
    let solve = |solver: &str| {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("cantilever_{solver}"), "dim": 3 }));
        call(&mut e, "add_box", json!({ "name": "beam", "min": [0.0, 0.0, 0.0], "max": [2.0e-6, 0.5e-6, 0.4e-6] }));
        call(&mut e, "add_overlay", json!({ "regions": [{ "name": "si", "input": "beam" }] }));
        call(&mut e, "set_mesh", json!({ "h": 0.6e-6 }));
        call(&mut e, "add_physics", json!({ "physics": "sms", "study": "static", "order": 4 }));
        call(&mut e, "set_physics_params", json!({ "physics": "sms", "params": { "solver": solver } }));
        call(
            &mut e,
            "set_material",
            json!({
                "physics": "sms",
                "region": "si",
                "material": { "E": SI_E_PA, "nu": SI_NU, "rho": SI_RHO }
            }),
        );
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "sms", "on": "outer & plane(x = 0)", "kind": "fixed", "params": {} }),
        );
        call(
            &mut e,
            "add_condition",
            json!({
                "physics": "sms",
                "on": "outer & plane(x = 2e-6)",
                "kind": "load",
                "params": { "traction": [0.0, 0.0, -1.0e6] }
            }),
        );
        call(&mut e, "mesh_build", json!({}));
        call(&mut e, "solve_run", json!({}));
        e.result("sms").unwrap().0.clone()
    };

    let r_dir = solve("direct");
    let r_it = solve("iterative");
    assert_eq!(r_it.diagnostics.as_ref().unwrap().solver_kind, "pmg_pcg");
    assert_eq!(r_dir.diagnostics.as_ref().unwrap().solver_kind, "direct_chol");

    let u_dir = r_dir.scalar("max |u| (m)").unwrap();
    let u_it = r_it.scalar("max |u| (m)").unwrap();
    let vm_dir = r_dir.scalar("max von Mises (Pa)").unwrap();
    let vm_it = r_it.scalar("max von Mises (Pa)").unwrap();
    assert!((u_it - u_dir).abs() / u_dir < 1e-8, "u_it={u_it:e} vs u_dir={u_dir:e}");
    assert!((vm_it - vm_dir).abs() / vm_dir < 1e-8, "vm_it={vm_it:e} vs vm_dir={vm_dir:e}");
}
