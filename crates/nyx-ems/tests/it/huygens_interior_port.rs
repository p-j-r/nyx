// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Integration and physics verification for interior unilateral Huygens wave ports
//! (`WavePortBc { interior: true, direction: Some(...) }`) on both Tet (`SimplexMesh`)
//! and Swept/Mixed (`MixedDiscretisation`: Prism + Hex) meshes.

use femcore::linalg::csr::c;
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::mesh::SimplexMesh;
use femcore::optical::C0;
use femcore::progress::Progress;
use femcore::props::{Pml, PmlCoord, PmlDir, PmlProfile};
use nyx_ems::problem::{decode, EmeFieldMode};
use nyx_ems::{solve_driven, solve_driven_mixed, DgtdConfig, EmeGridSpec, Ems, Problem, Study, WavePortBc};
use nyx_physics::{
    discretise_mixed, validate::validate_spec, BcSpec, Ctx, DrivenPortData, Error, LabelResolver, Mesh, ProblemSpec,
};
use serde_json::json;
use std::collections::BTreeMap;

struct StaticResolver {
    domains: BTreeMap<String, Vec<i32>>,
    boundaries: BTreeMap<String, Vec<i32>>,
}

impl LabelResolver for StaticResolver {
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
        self.domains.get(region).cloned().ok_or_else(|| Error::invalid(format!("unknown domain '{region}'")))
    }

    fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
        self.boundaries.get(selector).cloned().ok_or_else(|| Error::invalid(format!("unknown boundary '{selector}'")))
    }
}

fn orient_tet(points: &[f64], mut t: [u32; 4]) -> [u32; 4] {
    let p = |i: u32| -> [f64; 3] {
        let k = i as usize * 3;
        [points[k], points[k + 1], points[k + 2]]
    };
    let (p0, p1, p2, p3) = (p(t[0]), p(t[1]), p(t[2]), p(t[3]));
    let a = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
    let b = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
    let d = [p3[0] - p0[0], p3[1] - p0[1], p3[2] - p0[2]];
    let det =
        a[0] * (b[1] * d[2] - b[2] * d[1]) - a[1] * (b[0] * d[2] - b[2] * d[0]) + a[2] * (b[0] * d[1] - b[1] * d[0]);
    if det < 0.0 {
        t.swap(0, 1);
    }
    t
}

#[derive(Clone, Copy)]
enum Band {
    MinPml,
    Phys,
    MaxPml,
}

impl Band {
    fn idx(self) -> usize {
        match self {
            Self::MinPml => 0,
            Self::Phys => 1,
            Self::MaxPml => 2,
        }
    }

    fn dir(self) -> PmlDir {
        match self {
            Self::MinPml => PmlDir::Minus,
            Self::Phys => PmlDir::Off,
            Self::MaxPml => PmlDir::Plus,
        }
    }
}

struct TensorWaveguideMeshes {
    simplex: SimplexMesh,
    mixed: MixedDiscretisation,
    mixed_exchange: Mesh,
    pml_domains: Vec<(i32, PmlDir, PmlDir, PmlDir, bool)>,
    core_domain: i32,
    clad_domain: i32,
}

/// Builds conformal Tet (`SimplexMesh`) and Mixed (`Prism` + `Hex`) meshes for a Cartesian
/// multi-region waveguide optionally enclosed by YMin/YMax and lateral PMLs.
///
/// Central X columns are decomposed in `(x, y)` into Z-extruded `Prism` cells while outer X columns
/// stay `Hex` cells so the Mixed mesh contains genuine `Prism` + `Hex` cells whose `y = const`
/// interior port planes carry `Quad4` facets (whereas the split `SimplexMesh` has `Tri3` facets).
#[allow(clippy::too_many_arguments)]
fn build_waveguide_tensor_meshes(
    xs: &[f64],
    ys: &[f64],
    zs: &[f64],
    x_bands: &[Band],
    y_bands: &[Band],
    z_bands: &[Band],
    core_x_range: std::ops::Range<usize>,
    core_z_range: std::ops::Range<usize>,
    p1_iy: Option<usize>,
    p2_iy: Option<usize>,
) -> TensorWaveguideMeshes {
    let nx = xs.len() - 1;
    let ny = ys.len() - 1;
    let nz = zs.len() - 1;
    assert_eq!(x_bands.len(), nx);
    assert_eq!(y_bands.len(), ny);
    assert_eq!(z_bands.len(), nz);

    let vid = |ix: usize, iy: usize, iz: usize| -> u32 { ((iz * (ny + 1) + iy) * (nx + 1) + ix) as u32 };

    let mut pts_s = Vec::with_capacity((nx + 1) * (ny + 1) * (nz + 1) * 3);
    let mut cm = CellMesh::<3>::new();
    for &z in zs {
        for &y in ys {
            for &x in xs {
                pts_s.extend_from_slice(&[x, y, z]);
                cm.points.push([x, y, z]);
            }
        }
    }

    let core_dom = 1i32;
    let clad_dom = 2i32;
    let mut pml_meta: BTreeMap<i32, (PmlDir, PmlDir, PmlDir, bool)> = BTreeMap::new();

    let mut cells_s = Vec::new();
    let mut cell_labels_s = Vec::new();

    // Six Kuhn tetrahedra per unit cube splitting every `(x, y)`, `(y, z)`, `(x, z)` face along `(0,0)->(1,1)`.
    const KUHN: [[[usize; 3]; 4]; 6] = [
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 1, 1]],
        [[0, 0, 0], [1, 0, 0], [1, 0, 1], [1, 1, 1]],
        [[0, 0, 0], [0, 1, 0], [1, 1, 0], [1, 1, 1]],
        [[0, 0, 0], [0, 1, 0], [0, 1, 1], [1, 1, 1]],
        [[0, 0, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1]],
        [[0, 0, 0], [0, 0, 1], [0, 1, 1], [1, 1, 1]],
    ];

    for (iz, &zb) in z_bands.iter().enumerate() {
        for (iy, &yb) in y_bands.iter().enumerate() {
            for (ix, &xb) in x_bands.iter().enumerate() {
                let is_core = core_x_range.contains(&ix) && core_z_range.contains(&iz);
                let dom = match (xb, yb, zb) {
                    (Band::Phys, Band::Phys, Band::Phys) => {
                        if is_core {
                            core_dom
                        } else {
                            clad_dom
                        }
                    }
                    _ => {
                        let code = (xb.idx() * 9 + yb.idx() * 3 + zb.idx()) * 2 + usize::from(is_core);
                        let lbl = 100 + code as i32;
                        pml_meta.entry(lbl).or_insert((xb.dir(), yb.dir(), zb.dir(), is_core));
                        lbl
                    }
                };

                let v = |a: usize, b: usize, c_: usize| vid(ix + a, iy + b, iz + c_);
                for kt in &KUHN {
                    let tet = orient_tet(
                        &pts_s,
                        [
                            v(kt[0][0], kt[0][1], kt[0][2]),
                            v(kt[1][0], kt[1][1], kt[1][2]),
                            v(kt[2][0], kt[2][1], kt[2][2]),
                            v(kt[3][0], kt[3][1], kt[3][2]),
                        ],
                    );
                    cells_s.extend_from_slice(&tet);
                    cell_labels_s.push(dom);
                }

                // Mixed: inner clad/core X columns extruded as Prisms along Z; outer X columns stay Hexes.
                if (1..nx.saturating_sub(1)).contains(&ix) {
                    let p0 = [v(0, 0, 0), v(1, 0, 0), v(1, 1, 0), v(0, 0, 1), v(1, 0, 1), v(1, 1, 1)];
                    let p1 = [v(0, 0, 0), v(1, 1, 0), v(0, 1, 0), v(0, 0, 1), v(1, 1, 1), v(0, 1, 1)];
                    cm.push_cell(CellType::Prism, &p0, dom);
                    cm.push_cell(CellType::Prism, &p1, dom);
                } else {
                    let hex = [
                        v(0, 0, 0),
                        v(1, 0, 0),
                        v(1, 1, 0),
                        v(0, 1, 0),
                        v(0, 0, 1),
                        v(1, 0, 1),
                        v(1, 1, 1),
                        v(0, 1, 1),
                    ];
                    cm.push_cell(CellType::Hex, &hex, dom);
                }
            }
        }
    }

    let mut facets_s = Vec::new();
    let mut facet_labels_s = Vec::new();
    let mut push_face = |quad: [u32; 4], lbl: i32, split_mixed: bool| {
        if split_mixed {
            cm.push_facet(&[quad[0], quad[1], quad[2]], lbl);
            cm.push_facet(&[quad[0], quad[2], quad[3]], lbl);
        } else {
            cm.push_facet(&quad, lbl);
        }
        // Diagonal (0, 2) = `(0,0)->(1,1)` matches the Kuhn face triangulation on every axis-aligned plane.
        facets_s.extend_from_slice(&[quad[0], quad[1], quad[2], quad[0], quad[2], quad[3]]);
        facet_labels_s.extend_from_slice(&[lbl, lbl]);
    };

    // Exterior boundary facets: PEC shell (`1`) on XMin/XMax/ZMin/ZMax, plus `2`/`3` (PEC or exterior ports) on YMin/YMax.
    for iz in 0..nz {
        for ix in 0..nx {
            push_face([vid(ix, 0, iz), vid(ix + 1, 0, iz), vid(ix + 1, 0, iz + 1), vid(ix, 0, iz + 1)], 2, false);
            push_face([vid(ix, ny, iz), vid(ix + 1, ny, iz), vid(ix + 1, ny, iz + 1), vid(ix, ny, iz + 1)], 3, false);
        }
    }
    for iy in 0..ny {
        for iz in 0..nz {
            push_face([vid(0, iy, iz), vid(0, iy + 1, iz), vid(0, iy + 1, iz + 1), vid(0, iy, iz + 1)], 1, false);
            push_face([vid(nx, iy, iz), vid(nx, iy + 1, iz), vid(nx, iy + 1, iz + 1), vid(nx, iy, iz + 1)], 1, false);
        }
        for ix in 0..nx {
            let split = (1..nx.saturating_sub(1)).contains(&ix);
            push_face([vid(ix, iy, 0), vid(ix + 1, iy, 0), vid(ix + 1, iy + 1, 0), vid(ix, iy + 1, 0)], 1, split);
            push_face([vid(ix, iy, nz), vid(ix + 1, iy, nz), vid(ix + 1, iy + 1, nz), vid(ix, iy + 1, nz)], 1, split);
        }
    }

    if let Some(iy1) = p1_iy {
        for iz in 0..nz {
            for ix in 0..nx {
                push_face(
                    [vid(ix, iy1, iz), vid(ix + 1, iy1, iz), vid(ix + 1, iy1, iz + 1), vid(ix, iy1, iz + 1)],
                    101,
                    false,
                );
            }
        }
    }
    if let Some(iy2) = p2_iy {
        for iz in 0..nz {
            for ix in 0..nx {
                push_face(
                    [vid(ix, iy2, iz), vid(ix + 1, iy2, iz), vid(ix + 1, iy2, iz + 1), vid(ix, iy2, iz + 1)],
                    102,
                    false,
                );
            }
        }
    }

    let simplex = SimplexMesh::new(3, pts_s, cells_s, cell_labels_s, facets_s, facet_labels_s);
    let mixed_exchange = Mesh::D3(cm);
    let mixed = discretise_mixed(&mixed_exchange).expect("discretise mixed waveguide mesh");
    let pml_domains = pml_meta.into_iter().map(|(dom, (dx, dy, dz, is_core))| (dom, dx, dy, dz, is_core)).collect();
    TensorWaveguideMeshes { simplex, mixed, mixed_exchange, pml_domains, core_domain: core_dom, clad_domain: clad_dom }
}

fn configure_soi_materials(p: &mut Problem, m: &TensorWaveguideMeshes, strength: f64) {
    let eps_si = 12.08;
    let eps_sio2 = 2.085;
    p.materials.set(m.core_domain, "eps_r", eps_si);
    p.materials.set(m.core_domain, "mu_r", 1.0);
    p.materials.set(m.clad_domain, "eps_r", eps_sio2);
    p.materials.set(m.clad_domain, "mu_r", 1.0);
    for &(dom, dx, dy, dz, is_core) in &m.pml_domains {
        p.materials.set(dom, "eps_r", if is_core { eps_si } else { eps_sio2 });
        p.materials.set(dom, "mu_r", 1.0);
        p.materials.pml.insert(
            dom,
            Pml {
                x: dx,
                y: dy,
                z: dz,
                coord: PmlCoord::Cartesian,
                profile: PmlProfile::KappaPolynomial { kappa_max: 1.5 },
                order: 2.0,
                strength,
                ..Default::default()
            },
        );
    }
}

fn driven_study(freqs: Vec<f64>, sweep_mode: &str) -> Study {
    Study::Driven {
        f_min: freqs[0],
        f_max: *freqs.last().unwrap(),
        n_points: freqs.len(),
        freqs_hz: Some(freqs),
        prom_tol: None,
        max_hdm_solves: 4,
        strict_prom_tol: false,
        seed_freqs_hz: Vec::new(),
        store_fields_at: Vec::new(),
        solver: "direct".into(),
        blr_tol: 1e-6,
        sweep_mode: sweep_mode.into(),
        aaa_tol: 1e-3,
    }
}

fn build_soi_with_pml_meshes() -> TensorWaveguideMeshes {
    let um = 1.0e-6;
    // Transverse cross-section: XMin PML (2) | Left Clad (2) | Si Core (4) | Right Clad (2) | XMax PML (2)
    let xs = [
        -1.50 * um,
        -1.15 * um,
        -0.80 * um,
        -0.48 * um,
        -0.225 * um,
        -0.1125 * um,
        0.0,
        0.1125 * um,
        0.225 * um,
        0.48 * um,
        0.80 * um,
        1.15 * um,
        1.50 * um,
    ];
    let x_bands = [
        Band::MinPml,
        Band::MinPml,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::MaxPml,
        Band::MaxPml,
    ];
    // Vertical stack: ZMin PML (2) | Bot Clad (2) | Si Core (2) | Top Clad (2) | ZMax PML (2)
    let zs = [
        -1.25 * um,
        -0.92 * um,
        -0.60 * um,
        -0.28 * um,
        0.0,
        0.11 * um,
        0.22 * um,
        0.50 * um,
        0.82 * um,
        1.14 * um,
        1.46 * um,
    ];
    let z_bands = [
        Band::MinPml,
        Band::MinPml,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::MaxPml,
        Band::MaxPml,
    ];
    // Longitudinal propagation along Y: YMin PML (4) | Inlet (2) | DUT (3) | Outlet (2) | YMax PML (4)
    let ys = [
        -0.64 * um,
        -0.48 * um,
        -0.32 * um,
        -0.16 * um,
        0.0,
        0.09 * um,
        0.18 * um,
        0.27 * um,
        0.36 * um,
        0.45 * um,
        0.54 * um,
        0.63 * um,
        0.79 * um,
        0.95 * um,
        1.11 * um,
        1.27 * um,
    ];
    let y_bands = [
        Band::MinPml,
        Band::MinPml,
        Band::MinPml,
        Band::MinPml,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::MaxPml,
        Band::MaxPml,
        Band::MaxPml,
        Band::MaxPml,
    ];
    build_waveguide_tensor_meshes(&xs, &ys, &zs, &x_bands, &y_bands, &z_bands, 4..8, 4..6, Some(6), Some(9))
}

#[test]
fn waveport_interior_validation_and_decode_guards() {
    // 1. Envelope decode & validation checks for `interior` and `direction`.
    let resolver = StaticResolver {
        domains: BTreeMap::from([("wg".into(), vec![1])]),
        boundaries: BTreeMap::from([("p1".into(), vec![101])]),
    };
    let make_spec = |params: serde_json::Value| -> ProblemSpec {
        let mut s = ProblemSpec::new("ems", 1, "driven");
        s.study.params = json!({ "f_min": 10e9, "f_max": 10e9, "n_points": 1 });
        s.materials.insert("wg".into(), nyx_physics::MaterialAssign::Props(BTreeMap::from([("eps_r".into(), 1.0)])));
        s.bcs.push(BcSpec { on: "p1".into(), kind: "waveport".into(), params });
        s
    };

    // Valid interior + unnormalized direction -> decoded & normalized to unit vector.
    let good_spec = make_spec(json!({ "name": "p1", "mode": 1, "interior": true, "direction": [0.0, 2.5, 0.0] }));
    validate_spec(&Ems, &good_spec).expect("valid interior waveport passes validate_spec");
    let decoded = decode(&good_spec, &Ctx::new(&resolver)).expect("decodes valid interior waveport");
    assert!(decoded.waveports[0].interior);
    let dir = decoded.waveports[0].direction.expect("normalized direction present");
    assert!((dir[0]).abs() < 1e-14 && (dir[1] - 1.0).abs() < 1e-12 && dir[2].abs() < 1e-14);

    // Missing direction when interior = true -> rejected at decode.
    let no_dir = make_spec(json!({ "name": "p1", "mode": 1, "interior": true }));
    let err_no_dir = decode(&no_dir, &Ctx::new(&resolver)).unwrap_err().to_string();
    assert!(err_no_dir.contains("direction"), "expected error mentioning direction, got: {err_no_dir}");

    // Zero direction vector -> rejected at decode.
    let zero_dir = make_spec(json!({ "name": "p1", "mode": 1, "interior": true, "direction": [0.0, 0.0, 0.0] }));
    let err_zero = decode(&zero_dir, &Ctx::new(&resolver)).unwrap_err().to_string();
    assert!(err_zero.contains("direction"), "expected zero-direction error, got: {err_zero}");

    // Wrong length direction -> rejected.
    let bad_len = make_spec(json!({ "name": "p1", "mode": 1, "interior": true, "direction": [0.0, 1.0] }));
    assert!(decode(&bad_len, &Ctx::new(&resolver)).is_err());

    // Zero direction even when interior = false -> rejected.
    let ext_zero = make_spec(json!({ "name": "p1", "mode": 1, "interior": false, "direction": [0.0, 0.0, 0.0] }));
    assert!(decode(&ext_zero, &Ctx::new(&resolver)).is_err());

    // Problem::check_finite rejects NaN/Inf/zero/missing direction on interior=true.
    let mut p_bad = Problem::new(driven_study(vec![10e9], "uniform"), 1);
    p_bad.waveports.push(WavePortBc {
        labels: vec![101],
        name: "p1".into(),
        mode: 1,
        n_eff_guess: None,
        z0_ohm: None,
        tem: false,
        interior: true,
        direction: Some([f64::NAN, 1.0, 0.0]),
    });
    assert!(p_bad.check_finite().is_err());
    p_bad.waveports[0].direction = None;
    assert!(p_bad.check_finite().is_err());

    // 2. Runtime mesh/solver guards on small tensor waveguide (Tet + Mixed).
    let wg = build_waveguide_tensor_meshes(
        &[0.0, 0.01, 0.02],
        &[0.0, 0.01, 0.02, 0.03, 0.04],
        &[0.0, 0.005, 0.01],
        &[Band::Phys, Band::Phys],
        &[Band::Phys; 4],
        &[Band::Phys, Band::Phys],
        0..2,
        0..2,
        Some(1),
        Some(3),
    );
    let make_prob = |wp1: WavePortBc, wp2: WavePortBc| -> Problem {
        let mut p = Problem::new(driven_study(vec![12e9], "uniform"), 1);
        p.materials.set(wg.core_domain, "eps_r", 1.0);
        p.materials.set(wg.core_domain, "mu_r", 1.0);
        p.pec = vec![1];
        p.waveports = vec![wp1, wp2];
        p
    };

    // 2a. interior = true placed on exterior facets (labels 2, 3) -> error.
    let ext_labeled_int = make_prob(
        WavePortBc {
            labels: vec![2],
            name: "p1".into(),
            mode: 1,
            n_eff_guess: None,
            z0_ohm: None,
            tem: false,
            interior: true,
            direction: Some([0.0, 1.0, 0.0]),
        },
        WavePortBc {
            labels: vec![3],
            name: "p2".into(),
            mode: 1,
            n_eff_guess: None,
            z0_ohm: None,
            tem: false,
            interior: true,
            direction: Some([0.0, -1.0, 0.0]),
        },
    );
    let e_tet = solve_driven(&wg.simplex, &ext_labeled_int).unwrap_err();
    let e_mix = solve_driven_mixed(&wg.mixed_exchange, &wg.mixed, &ext_labeled_int).unwrap_err();
    assert!(e_tet.contains("exterior") || e_tet.contains("interior"), "unexpected tet error: {e_tet}");
    assert!(e_mix.contains("exterior") || e_mix.contains("interior"), "unexpected mixed error: {e_mix}");

    // 2b. interior = false placed on internal facets (labels 101, 102) -> error guiding user to `interior`.
    let int_labeled_ext = make_prob(
        WavePortBc {
            labels: vec![101],
            name: "p1".into(),
            mode: 1,
            n_eff_guess: None,
            z0_ohm: None,
            tem: false,
            interior: false,
            direction: None,
        },
        WavePortBc {
            labels: vec![102],
            name: "p2".into(),
            mode: 1,
            n_eff_guess: None,
            z0_ohm: None,
            tem: false,
            interior: false,
            direction: None,
        },
    );
    let e2_tet = solve_driven(&wg.simplex, &int_labeled_ext).unwrap_err();
    let e2_mix = solve_driven_mixed(&wg.mixed_exchange, &wg.mixed, &int_labeled_ext).unwrap_err();
    assert!(e2_tet.contains("interior"), "expected hint mentioning interior on tet, got: {e2_tet}");
    assert!(e2_mix.contains("interior"), "expected hint mentioning interior on mixed, got: {e2_mix}");

    // 2c. interior = true with tangent/nearly parallel `direction` -> error.
    let bad_dir = make_prob(
        WavePortBc {
            labels: vec![101],
            name: "p1".into(),
            mode: 1,
            n_eff_guess: None,
            z0_ohm: None,
            tem: false,
            interior: true,
            direction: Some([1.0, 0.0, 0.0]),
        },
        WavePortBc {
            labels: vec![102],
            name: "p2".into(),
            mode: 1,
            n_eff_guess: None,
            z0_ohm: None,
            tem: false,
            interior: true,
            direction: Some([0.0, -1.0, 0.0]),
        },
    );
    assert!(solve_driven(&wg.simplex, &bad_dir).is_err());
    assert!(solve_driven_mixed(&wg.mixed_exchange, &wg.mixed, &bad_dir).is_err());

    // 2d. EME and DGTD cleanly reject `interior = true`.
    let mut p_eme = Problem::new(
        Study::Eme {
            freq: 193e12,
            n_target: 2.3,
            evanescent: false,
            n_modes: 1,
            grid: EmeGridSpec::Uniform { n_cells: 4, n_modes: None, bend_radius: None },
            y_range: None,
            port_modes: 1,
            port_z0_ohm: 50.0,
            reconstruct_fields: EmeFieldMode::None,
        },
        1,
    );
    p_eme.materials.set(wg.core_domain, "eps_r", 12.0);
    p_eme.waveports = bad_dir.waveports.clone();
    p_eme.waveports[0].direction = Some([0.0, 1.0, 0.0]);
    let eme_err =
        nyx_ems::run(&Mesh::from_solver_mesh(&wg.simplex).unwrap(), &p_eme, &Progress::new()).unwrap_err().to_string();
    assert!(eme_err.contains("interior"), "unexpected EME error: {eme_err}");

    let mut p_dgtd = Problem::new(Study::Dgtd(DgtdConfig::default()), 1);
    p_dgtd.waveports = p_eme.waveports.clone();
    let dgtd_err =
        nyx_ems::run(&Mesh::from_solver_mesh(&wg.simplex).unwrap(), &p_dgtd, &Progress::new()).unwrap_err().to_string();
    assert!(dgtd_err.contains("interior"), "unexpected DGTD error: {dgtd_err}");
}

#[test]
fn interior_huygens_soi_waveguide_with_pml_achieves_high_transmission_tet_and_mixed() {
    let m = build_soi_with_pml_meshes();
    assert!(m.mixed.n_cells() > 0);
    let Mesh::D3(cm_soi) = &m.mixed_exchange else { unreachable!() };
    assert!(cm_soi.types.contains(&CellType::Prism));
    assert!(cm_soi.types.contains(&CellType::Hex));

    let freq_hz = C0 / 1.55e-6;
    let mut prob = Problem::new(driven_study(vec![freq_hz], "uniform"), 2);
    configure_soi_materials(&mut prob, &m, 3.5);
    prob.pec = vec![1, 2, 3];
    prob.waveports = vec![
        WavePortBc {
            labels: vec![101],
            name: "p_in".into(),
            mode: 1,
            n_eff_guess: Some(2.4),
            z0_ohm: None,
            tem: false,
            interior: true,
            direction: Some([0.0, 1.0, 0.0]),
        },
        WavePortBc {
            labels: vec![102],
            name: "p_out".into(),
            mode: 1,
            n_eff_guess: Some(2.4),
            z0_ohm: None,
            tem: false,
            interior: true,
            direction: Some([0.0, -1.0, 0.0]),
        },
    ];

    let mut failures = Vec::new();
    for (tag, res) in [
        ("Tet", solve_driven(&m.simplex, &prob).expect("tet SOI Huygens solve")),
        ("Mixed", solve_driven_mixed(&m.mixed_exchange, &m.mixed, &prob).expect("mixed SOI Huygens solve")),
    ] {
        let wpm = res
            .scalars
            .iter()
            .find_map(|(k, v)| match (k.as_str(), v) {
                ("waveport_modes", nyx_physics::Scalar::Text(s)) => Some(s.as_str()),
                _ => None,
            })
            .unwrap_or("{}");
        let dpd = DrivenPortData::of(&res).expect("DrivenPortData");
        let s11 = c(dpd.s_matrix[0][0][0][0], dpd.s_matrix[0][0][0][1]);
        let s21 = c(dpd.s_matrix[0][1][0][0], dpd.s_matrix[0][1][0][1]);
        let s12 = c(dpd.s_matrix[0][0][1][0], dpd.s_matrix[0][0][1][1]);
        let s22 = c(dpd.s_matrix[0][1][1][0], dpd.s_matrix[0][1][1][1]);
        let r11 = s11.norm_sqr();
        let t21 = s21.norm_sqr();
        let r22 = s22.norm_sqr();
        let t12 = s12.norm_sqr();
        eprintln!(
            "[{tag} SOI Huygens+PML] |S11|^2={r11:.3e}, |S21|^2={t21:.6}, |S22|^2={r22:.3e}, |S12|^2={t12:.6}, z0={:?}, modes={wpm}",
            dpd.z0_ohm[0]
        );
        if !(r11 < 1e-4 && t21 > 0.999 && r22 < 1e-4 && t12 > 0.999 && (s12 - s21).norm() < 5e-3) {
            failures.push(format!("{tag}: r11={r11:.3e}, t21={t21:.6}, r22={r22:.3e}, t12={t12:.6}"));
        }
    }
    assert!(failures.is_empty(), "SOI failures: {failures:?}");
}

#[test]
fn interior_huygens_multimode_sweep_and_exterior_lateral_pml_non_regression() {
    // 1. Multi-mode WR-90 rectangular waveguide with YMin/YMax PML + two interior modes (TE10, TE20)
    //    across two frequencies via `"auto"` sweep mode (`AdaptiveAaa`), plus unilateral quiet-inlet check.
    let (a, b) = (22.86e-3, 10.16e-3);
    let xs: Vec<f64> = (0..=8).map(|i| a * (i as f64) / 8.0).collect();
    let zs: Vec<f64> = (0..=2).map(|i| b * (i as f64) / 2.0).collect();
    let ys = [
        -0.024, -0.020, -0.016, -0.012, -0.008, -0.004, 0.0, 0.003, 0.006, 0.009, 0.012, 0.015, 0.018, 0.021, 0.024,
        0.028, 0.032, 0.036, 0.040, 0.044, 0.048,
    ];
    let y_bands = [
        Band::MinPml,
        Band::MinPml,
        Band::MinPml,
        Band::MinPml,
        Band::MinPml,
        Band::MinPml,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::Phys,
        Band::MaxPml,
        Band::MaxPml,
        Band::MaxPml,
        Band::MaxPml,
        Band::MaxPml,
        Band::MaxPml,
    ];
    let mm = build_waveguide_tensor_meshes(
        &xs,
        &ys,
        &zs,
        &[Band::Phys; 8],
        &y_bands,
        &[Band::Phys; 2],
        0..8,
        0..2,
        Some(8),
        Some(12),
    );
    let mut prob_mm = Problem::new(driven_study(vec![15.0e9, 16.0e9], "auto"), 2);
    prob_mm.materials.set(mm.core_domain, "eps_r", 1.0);
    prob_mm.materials.set(mm.core_domain, "mu_r", 1.0);
    for &(dom, dx, dy, dz, _) in &mm.pml_domains {
        prob_mm.materials.set(dom, "eps_r", 1.0);
        prob_mm.materials.set(dom, "mu_r", 1.0);
        prob_mm.materials.pml.insert(
            dom,
            Pml {
                x: dx,
                y: dy,
                z: dz,
                coord: PmlCoord::Cartesian,
                profile: PmlProfile::KappaPolynomial { kappa_max: 1.5 },
                order: 2.0,
                strength: 5.5,
                ..Default::default()
            },
        );
    }
    prob_mm.pec = vec![1];
    for (lbl, name, dir) in [(101, "p1", [0.0, 1.0, 0.0]), (102, "p2", [0.0, -1.0, 0.0])] {
        for mode in 1..=2 {
            prob_mm.waveports.push(WavePortBc {
                labels: vec![lbl],
                name: format!("{name}_m{mode}"),
                mode,
                n_eff_guess: None,
                z0_ohm: None,
                tem: false,
                interior: true,
                direction: Some(dir),
            });
        }
    }

    let mut mm_failures = Vec::new();
    for (tag, res) in [
        ("Tet MM", solve_driven(&mm.simplex, &prob_mm).expect("tet multimode Huygens")),
        ("Mixed MM", solve_driven_mixed(&mm.mixed_exchange, &mm.mixed, &prob_mm).expect("mixed multimode Huygens")),
    ] {
        let wpm = res
            .scalars
            .iter()
            .find_map(|(k, v)| match (k.as_str(), v) {
                ("waveport_modes", nyx_physics::Scalar::Text(s)) => Some(s.as_str()),
                _ => None,
            })
            .unwrap_or("{}");
        let dpd = DrivenPortData::of(&res).expect("DrivenPortData");
        assert_eq!(dpd.freqs_hz.len(), 2);
        assert_eq!(dpd.ports.len(), 4);
        eprintln!("[{tag} modes]: {wpm}");
        for fi in 0..2 {
            let s_r11 = c(dpd.s_matrix[fi][0][0][0], dpd.s_matrix[fi][0][0][1]).norm_sqr();
            let s_t21_1 = c(dpd.s_matrix[fi][2][0][0], dpd.s_matrix[fi][2][0][1]).norm_sqr();
            let s_xtalk = c(dpd.s_matrix[fi][3][0][0], dpd.s_matrix[fi][3][0][1]).norm_sqr();
            let s_r22_m2 = c(dpd.s_matrix[fi][1][1][0], dpd.s_matrix[fi][1][1][1]).norm_sqr();
            let s_t21_2 = c(dpd.s_matrix[fi][3][1][0], dpd.s_matrix[fi][3][1][1]).norm_sqr();
            eprintln!(
                "[{tag} f[{fi}]]: |S11|^2={s_r11:.3e}, |S21_m1|^2={s_t21_1:.6}, |S_xtalk|^2={s_xtalk:.3e}, |S21_m2|^2={s_t21_2:.6}"
            );
            if !(s_r11 < 1e-4 && s_r22_m2 < 1e-4 && s_t21_1 > 0.999 && s_t21_2 > 0.999 && s_xtalk < 1e-4) {
                mm_failures.push(format!(
                    "{tag} f[{fi}]: r11={s_r11:.3e}, t1={s_t21_1:.6}, t2={s_t21_2:.6}, xt={s_xtalk:.3e}"
                ));
            }
        }
        // Unilateral launch check on port-0 solution (`sols[0]`): forward DUT cells carry strong E,
        // whereas inlet buffer behind `p1` (`y in (0.0, 0.006)`) has near-zero scattered/backward field.
        let sol0 = &res.solutions[0];
        let e_mag = sol0.field("|E|").expect("|E| field");
        let dof_coords: Vec<[f64; 3]> = match tag {
            "Tet MM" => mm.simplex.points.as_chunks::<3>().0.to_vec(),
            _ => match &mm.mixed_exchange {
                Mesh::D3(cm) => cm.points.clone(),
                _ => unreachable!(),
            },
        };
        let mut max_inlet_behind = 0.0f64;
        let mut max_dut = 0.0f64;
        for (vi, &p) in dof_coords.iter().enumerate() {
            if vi >= e_mag.values.len() {
                break;
            }
            let mag = e_mag.values[vi].abs();
            if p[1] > 0.0005 && p[1] < 0.0055 {
                max_inlet_behind = max_inlet_behind.max(mag);
            } else if p[1] > 0.007 && p[1] < 0.017 {
                max_dut = max_dut.max(mag);
            }
        }
        assert!(max_dut > 0.0, "{tag}: expected non-zero forward field in DUT");
        let back_ratio = max_inlet_behind / max_dut;
        eprintln!("[{tag}] backward/forward |E| ratio behind p1: {back_ratio:.3e}");
        if back_ratio >= 0.05 {
            mm_failures.push(format!("{tag} back_ratio={back_ratio:.3e}"));
        }
    }
    eprintln!("[MM summary] failures={mm_failures:?}");

    // 2. Exterior waveport (`interior = false`) non-regression with lateral X/Z PML touching the port plane.
    let um = 1.0e-6;
    let ext = build_waveguide_tensor_meshes(
        &[
            -1.75 * um,
            -1.40 * um,
            -1.05 * um,
            -0.75 * um,
            -0.48 * um,
            -0.225 * um,
            0.0,
            0.225 * um,
            0.48 * um,
            0.75 * um,
            1.05 * um,
            1.40 * um,
            1.75 * um,
        ],
        &[0.0, 0.09 * um, 0.18 * um, 0.27 * um],
        &[
            -1.50 * um,
            -1.15 * um,
            -0.80 * um,
            -0.50 * um,
            -0.25 * um,
            0.0,
            0.22 * um,
            0.47 * um,
            0.75 * um,
            1.05 * um,
            1.40 * um,
            1.75 * um,
        ],
        &[
            Band::MinPml,
            Band::MinPml,
            Band::Phys,
            Band::Phys,
            Band::Phys,
            Band::Phys,
            Band::Phys,
            Band::Phys,
            Band::Phys,
            Band::Phys,
            Band::MaxPml,
            Band::MaxPml,
        ],
        &[Band::Phys; 3],
        &[
            Band::MinPml,
            Band::MinPml,
            Band::Phys,
            Band::Phys,
            Band::Phys,
            Band::Phys,
            Band::Phys,
            Band::Phys,
            Band::Phys,
            Band::MaxPml,
            Band::MaxPml,
        ],
        5..7,
        5..6,
        None,
        None,
    );
    let mut prob_ext = Problem::new(driven_study(vec![C0 / 1.55e-6], "uniform"), 2);
    configure_soi_materials(&mut prob_ext, &ext, 3.5);
    prob_ext.pec = vec![1];
    prob_ext.waveports = vec![
        WavePortBc {
            labels: vec![2],
            name: "p1".into(),
            mode: 1,
            n_eff_guess: Some(2.4),
            z0_ohm: None,
            tem: false,
            interior: false,
            direction: None,
        },
        WavePortBc {
            labels: vec![3],
            name: "p2".into(),
            mode: 1,
            n_eff_guess: Some(2.4),
            z0_ohm: None,
            tem: false,
            interior: false,
            direction: None,
        },
    ];
    for (tag, res) in [
        ("Tet Ext+LatPML", solve_driven(&ext.simplex, &prob_ext).expect("tet exterior+lat PML")),
        (
            "Mixed Ext+LatPML",
            solve_driven_mixed(&ext.mixed_exchange, &ext.mixed, &prob_ext).expect("mixed exterior+lat PML"),
        ),
    ] {
        let dpd = DrivenPortData::of(&res).expect("DrivenPortData");
        let s11 = c(dpd.s_matrix[0][0][0][0], dpd.s_matrix[0][0][0][1]).norm_sqr();
        let s21 = c(dpd.s_matrix[0][1][0][0], dpd.s_matrix[0][1][0][1]).norm_sqr();
        eprintln!("[{tag}]: |S11|^2={s11:.3e}, |S21|^2={s21:.6}");
        if !(s11 < 1e-4 && s21 > 0.999) {
            mm_failures.push(format!("{tag}: r11={s11:.3e}, t21={s21:.6}"));
        }
    }
    assert!(mm_failures.is_empty(), "Multimode Huygens failures: {mm_failures:?}");
}
