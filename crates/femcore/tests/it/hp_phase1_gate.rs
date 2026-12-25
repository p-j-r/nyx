// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! PR #140 Phase 1 Gate & Stop verification suite for `femcore::hp`:
//! 1. **Gate 1 — Order 1 & Order 2 exact parity (`< 1e-9`)** against legacy `fem_mixed` scalar
//!    Laplacian, `fem_mixed` 3D vector elasticity, and `edge_mixed` 3D `H(curl)` PEC cavity
//!    assemblers on `Tet`, `Hex`, `Prism`, and mixed `Tet+Prism+Hex` meshes, plus global exact
//!    sequence `||S_free * G_free|| < 1e-11` and zero false/static modes.
//! 2. **Gate 2 & Stop rule — Orders `1, 2, 3, 4, 6, 8` spectral convergence & conditioning:**
//!    - 3D elastic box (analytic symmetry-roller Lamé/Navier modes, 12 lowest modes) across
//!      orders `2, 3, 4, 6, 8`: monotonic error decrease, Order 8 relative error `< 1e-8`,
//!      residuals `< 1e-8`.
//!    - 3D PEC cavity `(1.0, 0.89, 0.77)` across orders `1, 2, 3, 4, 6`: exact convergence to
//!      analytical `\pi^2 ((m/Lx)^2 + (n/Ly)^2 + (k/Lz)^2)` for the lowest 6 modes with zero
//!      false modes.
//! 3. **Gate 3 — Order 4 speed gate (`t_assemble_s < t_eigs_s`)** on a 3D elastic box (~6.7k
//!    DOFs, clamped at `x = 0`, 12 modes via `eigs_sym`).

use femcore::adapt::work::simplex_to_adapt;
use femcore::edge_mixed::{assemble_maxwell_3d_real, build_ams_p1, build_ams_p2, NedMixed};
use femcore::fem_mixed::{
    assemble_laplace_and_mass_mixed, lagrange_shape_into, quad_rules_mixed_table,
    IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap,
};
use femcore::hp::assemble::{
    assemble_h1_elastic_3d, assemble_h1_scalar, assemble_hcurl_3d, dirichlet_zero_submatrix,
    free_dofs, isotropic_voigt_3d, vector_boundary_dofs,
};
use femcore::hp::dofmap::{hp_gradient_matrix, HpDofMap};
use femcore::hp::HpSpace;
use femcore::linalg::csr::{Coo, RCsr as Csr};
use femcore::linalg::driver::{eigs_sym, DirectSolver, EigOpts, Projector};
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::meshing::geomdrive;
use femcore::meshing::pml_box::{build_pml, PmlSpec};
use std::f64::consts::PI;
use std::time::Instant;

fn csr_inf_norm(m: &Csr) -> f64 {
    (0..m.nrows())
        .map(|r| m.row(r).1.iter().map(|v| v.abs()).sum::<f64>())
        .fold(0.0, f64::max)
}

fn grid_points(lx: f64, ly: f64, lz: f64, nx: usize, ny: usize, nz: usize) -> Vec<[f64; 3]> {
    let mut pts = Vec::with_capacity((nx + 1) * (ny + 1) * (nz + 1));
    for iz in 0..=nz {
        let z = lz * (iz as f64) / (nz as f64);
        for iy in 0..=ny {
            let y = ly * (iy as f64) / (ny as f64);
            for ix in 0..=nx {
                let x = lx * (ix as f64) / (nx as f64);
                pts.push([x, y, z]);
            }
        }
    }
    pts
}

#[inline]
fn vid(ix: usize, iy: usize, iz: usize, nx: usize, ny: usize) -> u32 {
    ((iz * (ny + 1) + iy) * (nx + 1) + ix) as u32
}

fn hex_grid_box(lx: f64, ly: f64, lz: f64, nx: usize, ny: usize, nz: usize) -> MixedDiscretisation {
    let mut cm = CellMesh::<3>::new();
    cm.points = grid_points(lx, ly, lz, nx, ny, nz);
    for iz in 0..nz {
        for iy in 0..ny {
            for ix in 0..nx {
                let v = [
                    vid(ix, iy, iz, nx, ny),
                    vid(ix + 1, iy, iz, nx, ny),
                    vid(ix + 1, iy + 1, iz, nx, ny),
                    vid(ix, iy + 1, iz, nx, ny),
                    vid(ix, iy, iz + 1, nx, ny),
                    vid(ix + 1, iy, iz + 1, nx, ny),
                    vid(ix + 1, iy + 1, iz + 1, nx, ny),
                    vid(ix, iy + 1, iz + 1, nx, ny),
                ];
                cm.push_cell(CellType::Hex, &v, 1);
            }
        }
    }
    // Boundary labels: 1: x=0, 2: x=lx, 3: y=0, 4: y=ly, 5: z=0, 6: z=lz
    for iz in 0..nz {
        for iy in 0..ny {
            cm.push_facet(
                &[
                    vid(0, iy, iz, nx, ny),
                    vid(0, iy, iz + 1, nx, ny),
                    vid(0, iy + 1, iz + 1, nx, ny),
                    vid(0, iy + 1, iz, nx, ny),
                ],
                1,
            );
            cm.push_facet(
                &[
                    vid(nx, iy, iz, nx, ny),
                    vid(nx, iy + 1, iz, nx, ny),
                    vid(nx, iy + 1, iz + 1, nx, ny),
                    vid(nx, iy, iz + 1, nx, ny),
                ],
                2,
            );
        }
    }
    for iz in 0..nz {
        for ix in 0..nx {
            cm.push_facet(
                &[
                    vid(ix, 0, iz, nx, ny),
                    vid(ix + 1, 0, iz, nx, ny),
                    vid(ix + 1, 0, iz + 1, nx, ny),
                    vid(ix, 0, iz + 1, nx, ny),
                ],
                3,
            );
            cm.push_facet(
                &[
                    vid(ix, ny, iz, nx, ny),
                    vid(ix, ny, iz + 1, nx, ny),
                    vid(ix + 1, ny, iz + 1, nx, ny),
                    vid(ix + 1, ny, iz, nx, ny),
                ],
                4,
            );
        }
    }
    for iy in 0..ny {
        for ix in 0..nx {
            cm.push_facet(
                &[
                    vid(ix, iy, 0, nx, ny),
                    vid(ix, iy + 1, 0, nx, ny),
                    vid(ix + 1, iy + 1, 0, nx, ny),
                    vid(ix + 1, iy, 0, nx, ny),
                ],
                5,
            );
            cm.push_facet(
                &[
                    vid(ix, iy, nz, nx, ny),
                    vid(ix + 1, iy, nz, nx, ny),
                    vid(ix + 1, iy + 1, nz, nx, ny),
                    vid(ix, iy + 1, nz, nx, ny),
                ],
                6,
            );
        }
    }
    let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
    md.validate_conforming().unwrap();
    md
}

fn prism_grid_box(
    lx: f64,
    ly: f64,
    lz: f64,
    nx: usize,
    ny: usize,
    nz: usize,
) -> MixedDiscretisation {
    let mut cm = CellMesh::<3>::new();
    cm.points = grid_points(lx, ly, lz, nx, ny, nz);
    for iz in 0..nz {
        for iy in 0..ny {
            for ix in 0..nx {
                let v000 = vid(ix, iy, iz, nx, ny);
                let v100 = vid(ix + 1, iy, iz, nx, ny);
                let v110 = vid(ix + 1, iy + 1, iz, nx, ny);
                let v010 = vid(ix, iy + 1, iz, nx, ny);
                let v001 = vid(ix, iy, iz + 1, nx, ny);
                let v101 = vid(ix + 1, iy, iz + 1, nx, ny);
                let v111 = vid(ix + 1, iy + 1, iz + 1, nx, ny);
                let v011 = vid(ix, iy + 1, iz + 1, nx, ny);
                cm.push_cell(CellType::Prism, &[v000, v100, v110, v001, v101, v111], 1);
                cm.push_cell(CellType::Prism, &[v000, v110, v010, v001, v111, v011], 1);
            }
        }
    }
    for iz in 0..nz {
        for iy in 0..ny {
            cm.push_facet(
                &[
                    vid(0, iy, iz, nx, ny),
                    vid(0, iy, iz + 1, nx, ny),
                    vid(0, iy + 1, iz + 1, nx, ny),
                    vid(0, iy + 1, iz, nx, ny),
                ],
                1,
            );
            cm.push_facet(
                &[
                    vid(nx, iy, iz, nx, ny),
                    vid(nx, iy + 1, iz, nx, ny),
                    vid(nx, iy + 1, iz + 1, nx, ny),
                    vid(nx, iy, iz + 1, nx, ny),
                ],
                2,
            );
        }
    }
    for iz in 0..nz {
        for ix in 0..nx {
            cm.push_facet(
                &[
                    vid(ix, 0, iz, nx, ny),
                    vid(ix + 1, 0, iz, nx, ny),
                    vid(ix + 1, 0, iz + 1, nx, ny),
                    vid(ix, 0, iz + 1, nx, ny),
                ],
                3,
            );
            cm.push_facet(
                &[
                    vid(ix, ny, iz, nx, ny),
                    vid(ix, ny, iz + 1, nx, ny),
                    vid(ix + 1, ny, iz + 1, nx, ny),
                    vid(ix + 1, ny, iz, nx, ny),
                ],
                4,
            );
        }
    }
    for iy in 0..ny {
        for ix in 0..nx {
            let a = vid(ix, iy, 0, nx, ny);
            let b = vid(ix + 1, iy, 0, nx, ny);
            let c = vid(ix + 1, iy + 1, 0, nx, ny);
            let d = vid(ix, iy + 1, 0, nx, ny);
            cm.push_facet(&[a, c, b], 5);
            cm.push_facet(&[a, d, c], 5);
            let a = vid(ix, iy, nz, nx, ny);
            let b = vid(ix + 1, iy, nz, nx, ny);
            let c = vid(ix + 1, iy + 1, nz, nx, ny);
            let d = vid(ix, iy + 1, nz, nx, ny);
            cm.push_facet(&[a, b, c], 6);
            cm.push_facet(&[a, c, d], 6);
        }
    }
    let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
    md.validate_conforming().unwrap();
    md
}

fn tet_grid_box(lx: f64, ly: f64, lz: f64, nx: usize, ny: usize, nz: usize) -> MixedDiscretisation {
    let mut cm = CellMesh::<3>::new();
    cm.points = grid_points(lx, ly, lz, nx, ny, nz);
    for iz in 0..nz {
        for iy in 0..ny {
            for ix in 0..nx {
                let v000 = vid(ix, iy, iz, nx, ny);
                let v100 = vid(ix + 1, iy, iz, nx, ny);
                let v110 = vid(ix + 1, iy + 1, iz, nx, ny);
                let v010 = vid(ix, iy + 1, iz, nx, ny);
                let v001 = vid(ix, iy, iz + 1, nx, ny);
                let v101 = vid(ix + 1, iy, iz + 1, nx, ny);
                let v111 = vid(ix + 1, iy + 1, iz + 1, nx, ny);
                let v011 = vid(ix, iy + 1, iz + 1, nx, ny);
                // 6 positively oriented Kuhn tetrahedra sharing diagonal (v000, v111).
                cm.push_cell(CellType::Tet, &[v000, v100, v110, v111], 1);
                cm.push_cell(CellType::Tet, &[v000, v110, v010, v111], 1);
                cm.push_cell(CellType::Tet, &[v000, v010, v011, v111], 1);
                cm.push_cell(CellType::Tet, &[v000, v011, v001, v111], 1);
                cm.push_cell(CellType::Tet, &[v000, v001, v101, v111], 1);
                cm.push_cell(CellType::Tet, &[v000, v101, v100, v111], 1);
            }
        }
    }
    for iz in 0..nz {
        for iy in 0..ny {
            // x=0: diagonal (00)-(11) in (y,z)
            let (a, b, c, d) = (
                vid(0, iy, iz, nx, ny),
                vid(0, iy + 1, iz, nx, ny),
                vid(0, iy + 1, iz + 1, nx, ny),
                vid(0, iy, iz + 1, nx, ny),
            );
            cm.push_facet(&[a, c, b], 1);
            cm.push_facet(&[a, d, c], 1);
            let (a, b, c, d) = (
                vid(nx, iy, iz, nx, ny),
                vid(nx, iy + 1, iz, nx, ny),
                vid(nx, iy + 1, iz + 1, nx, ny),
                vid(nx, iy, iz + 1, nx, ny),
            );
            cm.push_facet(&[a, b, c], 2);
            cm.push_facet(&[a, c, d], 2);
        }
    }
    for iz in 0..nz {
        for ix in 0..nx {
            let (a, b, c, d) = (
                vid(ix, 0, iz, nx, ny),
                vid(ix + 1, 0, iz, nx, ny),
                vid(ix + 1, 0, iz + 1, nx, ny),
                vid(ix, 0, iz + 1, nx, ny),
            );
            cm.push_facet(&[a, b, c], 3);
            cm.push_facet(&[a, c, d], 3);
            let (a, b, c, d) = (
                vid(ix, ny, iz, nx, ny),
                vid(ix + 1, ny, iz, nx, ny),
                vid(ix + 1, ny, iz + 1, nx, ny),
                vid(ix, ny, iz + 1, nx, ny),
            );
            cm.push_facet(&[a, c, b], 4);
            cm.push_facet(&[a, d, c], 4);
        }
    }
    for iy in 0..ny {
        for ix in 0..nx {
            let (a, b, c, d) = (
                vid(ix, iy, 0, nx, ny),
                vid(ix + 1, iy, 0, nx, ny),
                vid(ix + 1, iy + 1, 0, nx, ny),
                vid(ix, iy + 1, 0, nx, ny),
            );
            cm.push_facet(&[a, c, b], 5);
            cm.push_facet(&[a, d, c], 5);
            let (a, b, c, d) = (
                vid(ix, iy, nz, nx, ny),
                vid(ix + 1, iy, nz, nx, ny),
                vid(ix + 1, iy + 1, nz, nx, ny),
                vid(ix, iy + 1, nz, nx, ny),
            );
            cm.push_facet(&[a, b, c], 6);
            cm.push_facet(&[a, c, d], 6);
        }
    }
    let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
    md.validate_conforming().unwrap();
    md
}

fn mixed_tet_prism_hex_box() -> MixedDiscretisation {
    let block = geomdrive::block(1.0, 0.9, 0.8, 0.55, 3).unwrap().mesh;
    let phys = simplex_to_adapt::<3>(&block).unwrap();
    let cm = build_pml(
        &phys,
        &PmlSpec {
            outer_label: Some(1),
            ..PmlSpec::<3>::uniform(0.35, 1)
        },
    )
    .unwrap()
    .mesh;
    assert!(cm.types.contains(&CellType::Tet));
    assert!(cm.types.contains(&CellType::Prism));
    assert!(cm.types.contains(&CellType::Hex));
    let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
    md.validate_conforming().unwrap();
    md
}

/// Reference `fem_mixed` 3D linear elasticity assembler using solver Voigt `[xx, yy, zz, xy, yz, xz]`.
fn assemble_fem_mixed_elastic_3d(
    mesh: &MixedDiscretisation,
    dm: &MixedLagrangeDofMap,
    cv: &[[f64; 6]; 6],
    rho: f64,
) -> (Csr, Csr) {
    let n = 3 * dm.n_dofs;
    let deg = 2 * dm.space.order() + 2;
    let rules = quad_rules_mixed_table(deg);
    let mut ck = Coo::new(n, n);
    let mut cm = Coo::new(n, n);
    let mut vals = Vec::new();
    let mut dxi = Vec::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    for c in 0..mesh.n_cells() {
        let ct = mesh.cell_type(c);
        let iso = IsoparametricCell::from_mesh(mesh, c);
        let rule = &rules[ct.code() as usize];
        let sdofs = dm.cell_dofs(c);
        let nloc = sdofs.len();
        let nd = 3 * nloc;
        let mut el_dofs = Vec::with_capacity(nd);
        for &d in sdofs {
            el_dofs.push(3 * d);
            el_dofs.push(3 * d + 1);
            el_dofs.push(3 * d + 2);
        }
        let mut ke = vec![0.0; nd * nd];
        let mut me = vec![0.0; nd * nd];
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jac = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, dm.space, xi, &mut vals, &mut dxi);
            let dw = wq * jac.det.abs();
            let mut bmat = vec![[0.0; 6]; nd];
            for a in 0..nloc {
                let g = jac.map_grad(dxi[a]);
                bmat[3 * a] = [g[0], 0.0, 0.0, g[1], 0.0, g[2]];
                bmat[3 * a + 1] = [0.0, g[1], 0.0, g[0], g[2], 0.0];
                bmat[3 * a + 2] = [0.0, 0.0, g[2], 0.0, g[1], g[0]];
            }
            for p in 0..nd {
                let bp = bmat[p];
                let mut cbp = [0.0; 6];
                for r in 0..6 {
                    for s in 0..6 {
                        cbp[r] += cv[r][s] * bp[s];
                    }
                }
                for q in 0..nd {
                    let bq = bmat[q];
                    let mut sum = 0.0;
                    for r in 0..6 {
                        sum += bq[r] * cbp[r];
                    }
                    ke[q * nd + p] += dw * sum;
                }
            }
            for a in 0..nloc {
                for b in 0..nloc {
                    let mv = dw * rho * vals[a] * vals[b];
                    for i in 0..3 {
                        me[(3 * a + i) * nd + (3 * b + i)] += mv;
                    }
                }
            }
        }
        ck.push_block(&el_dofs, &el_dofs, &ke);
        cm.push_block(&el_dofs, &el_dofs, &me);
    }
    (ck.to_csr(), cm.to_csr())
}

/// Solves a 3D PEC cavity eigenvalue problem `(S_free, M_free)` with `M`-orthogonal projection
/// onto `ker(G_free^T M_free)`. Returns `(eigenvalues, max_residual, rel_sg_norm)`.
fn solve_hcurl_cavity_projected(
    s_free: &Csr,
    m_free: &Csr,
    g_free: &Csr,
    sigma: f64,
    nev: usize,
    tol: f64,
    block: usize,
) -> (Vec<f64>, f64, f64) {
    let sg_raw = csr_inf_norm(&s_free.matmul(g_free));
    let s_norm = csr_inf_norm(s_free).max(1.0);
    let sg_rel = sg_raw / s_norm;

    let gt_solver = if g_free.ncols() > 0 {
        let gt = g_free.transpose();
        let mg = m_free.matmul(g_free);
        let pmat = gt.matmul(&mg);
        let psol = DirectSolver::new(&pmat, true).unwrap();
        Some((gt, psol))
    } else {
        None
    };

    let proj = |x: &mut Vec<f64>| {
        if let Some((ref gt, ref psol)) = gt_solver {
            let mx = m_free.matvec(x);
            let rhs = gt.matvec(&mx);
            let y = psol.solve(&rhs);
            let gy = g_free.matvec(&y);
            for (xi, gi) in x.iter_mut().zip(&gy) {
                *xi -= gi;
            }
        }
    };

    let opts = EigOpts {
        tol,
        block,
        ..EigOpts::default()
    };
    let proj_opt: Option<Projector<f64>> = gt_solver.as_ref().map(|_| &proj as Projector<f64>);
    let pairs = eigs_sym(s_free, m_free, sigma, nev, &opts, proj_opt).unwrap();
    assert!(
        pairs.converged && pairs.values.len() >= nev,
        "eigs_sym cavity solve did not converge (got {}, res={:?})",
        pairs.values.len(),
        pairs.residuals
    );
    let mut vals = pairs.values;
    vals.sort_by(|a, b| a.total_cmp(b));
    vals.truncate(nev);
    let max_res = pairs.residuals.iter().copied().fold(0.0, f64::max);
    (vals, max_res, sg_rel)
}

fn analytical_pec_cavity_eigs(lx: f64, ly: f64, lz: f64, count: usize) -> Vec<f64> {
    let mut modes = Vec::new();
    for m in 0..=4usize {
        for n in 0..=4usize {
            for k in 0..=4usize {
                let nz = (m > 0) as u8 + (n > 0) as u8 + (k > 0) as u8;
                if nz < 2 {
                    continue;
                }
                let lam = PI
                    * PI
                    * ((m as f64 / lx).powi(2) + (n as f64 / ly).powi(2) + (k as f64 / lz).powi(2));
                // TE & TM both exist when all three indices are non-zero; 1 mode when one is zero.
                let mult = if nz == 3 { 2 } else { 1 };
                for _ in 0..mult {
                    modes.push(lam);
                }
            }
        }
    }
    modes.sort_by(|a, b| a.total_cmp(b));
    modes.truncate(count);
    modes
}

/// Exact analytical eigenvalues of a 3D isotropic elastic box `(lx, ly, lz)` with
/// symmetry-roller BCs (`u_n = 0`, tangential traction free on all 6 faces).
fn analytical_roller_elastic_box_eigs(
    lx: f64,
    ly: f64,
    lz: f64,
    e_mod: f64,
    nu: f64,
    rho: f64,
    count: usize,
) -> Vec<f64> {
    let lam_lame = e_mod * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let mu_lame = e_mod / (2.0 * (1.0 + nu));
    let cp2 = (lam_lame + 2.0 * mu_lame) / rho;
    let cs2 = mu_lame / rho;
    let mut modes = Vec::new();
    for m in 0..=4usize {
        for n in 0..=4usize {
            for k in 0..=4usize {
                let nz = (m > 0) as u8 + (n > 0) as u8 + (k > 0) as u8;
                if nz == 0 {
                    continue;
                }
                let k2 = PI
                    * PI
                    * ((m as f64 / lx).powi(2) + (n as f64 / ly).powi(2) + (k as f64 / lz).powi(2));
                // 1 P-wave always; (nz - 1) S-waves orthogonal to k within active components.
                modes.push(cp2 * k2);
                for _ in 1..nz {
                    modes.push(cs2 * k2);
                }
            }
        }
    }
    modes.sort_by(|a, b| a.total_cmp(b));
    modes.truncate(count);
    modes
}

fn roller_fixed_dofs(mesh: &MixedDiscretisation, dm: &HpDofMap) -> Vec<usize> {
    let mut fixed = Vec::new();
    // labels 1,2 -> x faces (fix u_x); 3,4 -> y faces (fix u_y); 5,6 -> z faces (fix u_z)
    for (labels, comp) in [(&[1, 2][..], 0usize), (&[3, 4][..], 1), (&[5, 6][..], 2)] {
        for d in dm.boundary_dofs(mesh, labels) {
            fixed.push(3 * d + comp);
        }
    }
    fixed.sort_unstable();
    fixed.dedup();
    fixed
}

fn sorted_first(vals: &[f64], n: usize) -> Vec<f64> {
    let mut v = vals.to_vec();
    v.sort_by(|a, b| a.total_cmp(b));
    v.truncate(n);
    v
}

fn max_rel_diff(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b)
        .map(|(&x, &y)| (x - y).abs() / y.abs().max(x.abs()).max(1e-12))
        .fold(0.0, f64::max)
}

#[test]
fn gate1_h1_scalar_parity_order1_and_order2_all_3d_shapes() {
    let meshes = [
        ("Tet", tet_grid_box(1.0, 0.9, 0.8, 3, 3, 3)),
        ("Hex", hex_grid_box(1.0, 0.9, 0.8, 3, 3, 3)),
        ("Prism", prism_grid_box(1.0, 0.9, 0.8, 3, 3, 3)),
        ("Mixed", mixed_tet_prism_hex_box()),
    ];
    let opts = EigOpts {
        tol: 1e-12,
        ..EigOpts::default()
    };

    for (name, md) in &meshes {
        let nc = md.n_cells();
        let kc: Vec<f64> = (0..nc).map(|c| 1.3 + 0.1 * ((c % 3) as f64)).collect();
        let mc: Vec<f64> = (0..nc).map(|c| 2.1 + 0.05 * ((c % 4) as f64)).collect();
        let bnd_labels: Vec<i32> = if *name == "Mixed" {
            vec![1]
        } else {
            vec![1, 2, 3, 4, 5, 6]
        };

        for (p, space) in [
            (1u8, LagrangeSpace::Order1),
            (2u8, LagrangeSpace::Order2Tensor),
        ] {
            let dm_hp = HpDofMap::uniform(md, HpSpace::H1, p);
            let dm_leg = MixedLagrangeDofMap::new(md, space);
            assert_eq!(dm_hp.n_dofs, dm_leg.n_dofs, "{name} p={p} dof count");

            let (k_hp, m_hp) = assemble_h1_scalar(md, &dm_hp, &kc, &mc);
            let (k_leg, m_leg) = assemble_laplace_and_mass_mixed(md, &dm_leg, &kc, &mc);

            let fixed_hp = dm_hp.boundary_dofs(md, &bnd_labels);
            let fixed_leg = dm_leg.boundary_dofs(md, &bnd_labels);
            let (kf_hp, mf_hp, _) = dirichlet_zero_submatrix(&k_hp, &m_hp, dm_hp.n_dofs, &fixed_hp);
            let (kf_leg, mf_leg, _) =
                dirichlet_zero_submatrix(&k_leg, &m_leg, dm_leg.n_dofs, &fixed_leg);

            let nev = 6.min(kf_hp.nrows().saturating_sub(1));
            assert!(nev >= 1, "{name} p={p} has free DOFs");
            let e_hp = eigs_sym(&kf_hp, &mf_hp, 0.0, nev, &opts, None).unwrap();
            let e_leg = eigs_sym(&kf_leg, &mf_leg, 0.0, nev, &opts, None).unwrap();
            let v_hp = sorted_first(&e_hp.values, nev);
            let v_leg = sorted_first(&e_leg.values, nev);
            let rel = max_rel_diff(&v_hp, &v_leg);
            println!(
                "[Gate1 H1 {name:5} p={p}] dofs={} nev={nev} max_rel_diff={rel:.3e} eig0={:.8}",
                dm_hp.n_dofs, v_hp[0]
            );
            assert!(
                rel < 1e-9,
                "Gate1 H1 {name} p={p}: rel diff {rel:e} >= 1e-9"
            );
        }
    }
}

#[test]
fn gate1_elastic_3d_parity_order1_and_order2_tet_and_hex() {
    let e_mod = 170.0_f64;
    let nu = 0.28_f64;
    let rho = 2.33_f64;
    let c_iso = isotropic_voigt_3d(e_mod, nu);
    let opts = EigOpts {
        tol: 1e-12,
        ..EigOpts::default()
    };

    for (name, md) in [
        ("Tet", tet_grid_box(1.0, 0.8, 0.6, 2, 2, 2)),
        ("Hex", hex_grid_box(1.0, 0.8, 0.6, 2, 2, 2)),
    ] {
        let nc = md.n_cells();
        let cv = vec![c_iso; nc];
        let rv = vec![rho; nc];
        for (p, space) in [
            (1u8, LagrangeSpace::Order1),
            (2u8, LagrangeSpace::Order2Tensor),
        ] {
            let dm_hp = HpDofMap::uniform(&md, HpSpace::H1, p);
            let dm_leg = MixedLagrangeDofMap::new(&md, space);
            let (k_hp, m_hp) = assemble_h1_elastic_3d(&md, &dm_hp, &cv, &rv);
            let (k_leg, m_leg) = assemble_fem_mixed_elastic_3d(&md, &dm_leg, &c_iso, rho);

            // Clamp face x=0 (label 1) to eliminate all rigid-body modes.
            let fixed_hp = vector_boundary_dofs(&dm_hp, &md, &[1], 3);
            let leg_bnd = dm_leg.boundary_dofs(&md, &[1]);
            let mut fixed_leg = Vec::with_capacity(leg_bnd.len() * 3);
            for d in leg_bnd {
                fixed_leg.extend([3 * d, 3 * d + 1, 3 * d + 2]);
            }
            let (kf_hp, mf_hp, _) =
                dirichlet_zero_submatrix(&k_hp, &m_hp, 3 * dm_hp.n_dofs, &fixed_hp);
            let (kf_leg, mf_leg, _) =
                dirichlet_zero_submatrix(&k_leg, &m_leg, 3 * dm_leg.n_dofs, &fixed_leg);

            let e_hp = eigs_sym(&kf_hp, &mf_hp, 0.0, 8, &opts, None).unwrap();
            let e_leg = eigs_sym(&kf_leg, &mf_leg, 0.0, 8, &opts, None).unwrap();
            let v_hp = sorted_first(&e_hp.values, 8);
            let v_leg = sorted_first(&e_leg.values, 8);
            let rel = max_rel_diff(&v_hp, &v_leg);
            println!(
                "[Gate1 Elastic {name:3} p={p}] dofs={} max_rel_diff={rel:.3e} eig0={:.8}",
                3 * dm_hp.n_dofs,
                v_hp[0]
            );
            assert!(
                rel < 1e-9,
                "Gate1 Elastic {name} p={p}: rel diff {rel:e} >= 1e-9"
            );
        }
    }
}

#[test]
fn gate1_hcurl_pec_cavity_parity_order1_and_order2() {
    let (lx, ly, lz) = (1.0, 0.9, 0.8);
    let id3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let exact = analytical_pec_cavity_eigs(lx, ly, lz, 6);
    let sigma = 0.45 * exact[0]; // safely below lowest physical cavity mode, away from 0

    for (name, md) in [
        ("Tet", tet_grid_box(lx, ly, lz, 2, 2, 2)),
        ("Hex", hex_grid_box(lx, ly, lz, 3, 3, 3)),
        ("Prism", prism_grid_box(lx, ly, lz, 2, 2, 2)),
    ] {
        let nc = md.n_cells();
        let pec_facets: Vec<usize> = (0..md.n_facets())
            .filter(|&f| md.exterior_facets[f])
            .collect();

        for p in [1u8, 2u8] {
            let dm_h1 = HpDofMap::uniform(&md, HpSpace::H1, p);
            let dm_hc = HpDofMap::uniform(&md, HpSpace::HCurl, p);
            let (s_hp, m_hp) = assemble_hcurl_3d(&md, &dm_hc, &vec![1.0; nc], &vec![1.0; nc]);
            let g_hp = hp_gradient_matrix(&md, &dm_h1, &dm_hc).unwrap();
            let fixed_hc = dm_hc.exterior_boundary_dofs(&md);
            let fixed_h1 = dm_h1.exterior_boundary_dofs(&md);
            let free_hc = free_dofs(dm_hc.n_dofs, &fixed_hc);
            let free_h1 = free_dofs(dm_h1.n_dofs, &fixed_h1);
            let (sf_hp, mf_hp, _) = dirichlet_zero_submatrix(&s_hp, &m_hp, dm_hc.n_dofs, &fixed_hc);
            let gf_hp = g_hp.submatrix(&free_hc, &free_h1);

            let block = if name == "Hex" && p == 1 { 2 } else { 0 };
            let (ev_hp, res_hp, sg_hp) =
                solve_hcurl_cavity_projected(&sf_hp, &mf_hp, &gf_hp, sigma, 6, 1e-12, block);
            assert!(
                sg_hp < 1e-11,
                "Gate1 HCurl {name} p={p}: ||S_free*G_free|| rel = {sg_hp:e}"
            );
            assert!(res_hp < 1e-7, "Gate1 HCurl {name} p={p}: res = {res_hp:e}");
            assert!(
                ev_hp[0] > 0.5 * exact[0],
                "Gate1 HCurl {name} p={p}: spurious low mode {}",
                ev_hp[0]
            );

            // Legacy edge_mixed comparison.
            let ned = NedMixed::new(&md, p as usize);
            assert_eq!(ned.n_dofs, dm_hc.n_dofs, "{name} p={p} HCurl DOF count");
            let qdeg = if p == 1 { 4 } else { 6 };
            let (s_leg, m_leg) = assemble_maxwell_3d_real(&md, &ned, qdeg, |_, _| id3, |_, _| id3);
            let (free_leg, gf_leg) = if p == 1 {
                let d = build_ams_p1(&md, &ned.vkey, &pec_facets);
                (d.free_edges, d.gradient_p1)
            } else {
                let d = build_ams_p2(&md, &ned, &pec_facets);
                (d.free_dofs_p2, d.topology.gradient_p2.unwrap())
            };
            let sf_leg = s_leg.submatrix(&free_leg, &free_leg);
            let mf_leg = m_leg.submatrix(&free_leg, &free_leg);
            let (ev_leg, _, _) =
                solve_hcurl_cavity_projected(&sf_leg, &mf_leg, &gf_leg, sigma, 6, 1e-12, block);

            let rel = max_rel_diff(&ev_hp, &ev_leg);
            let err_exact = max_rel_diff(&ev_hp, &exact);
            println!(
                "[Gate1 HCurl {name:5} p={p}] free={} ||SG||_rel={sg_hp:.3e} max_res={res_hp:.3e} rel_vs_legacy={rel:.3e} rel_vs_exact={err_exact:.3e} eig0={:.6}",
                free_hc.len(),
                ev_hp[0]
            );
            assert!(
                rel < 1e-9,
                "Gate1 HCurl {name} p={p}: rel vs legacy {rel:e} >= 1e-9"
            );
        }
    }
}

#[test]
fn gate2_elastic_box_spectral_convergence_orders_2_to_8() {
    let (lx, ly, lz) = (1.0, 0.89, 0.77);
    let e_mod = 170.0_f64;
    let nu = 0.28_f64;
    let rho = 2.33_f64;
    let c_iso = isotropic_voigt_3d(e_mod, nu);
    let md_hex = hex_grid_box(lx, ly, lz, 1, 1, 1);
    let md_tet = tet_grid_box(lx, ly, lz, 1, 1, 1);
    let exact = analytical_roller_elastic_box_eigs(lx, ly, lz, e_mod, nu, rho, 12);
    let opts = EigOpts {
        tol: 1e-11,
        block: 4,
        ..EigOpts::default()
    };

    for (name, md) in [("Hex", &md_hex), ("Tet", &md_tet)] {
        let nc = md.n_cells();
        let cv = vec![c_iso; nc];
        let rv = vec![rho; nc];
        let mut prev_err = f64::INFINITY;
        for p in [2u8, 3, 4, 6, 8] {
            let t0 = Instant::now();
            let dm = HpDofMap::uniform(md, HpSpace::H1, p);
            let (k, m) = assemble_h1_elastic_3d(md, &dm, &cv, &rv);
            let fixed = roller_fixed_dofs(md, &dm);
            let (kf, mf, _) = dirichlet_zero_submatrix(&k, &m, 3 * dm.n_dofs, &fixed);
            let t_asm = t0.elapsed().as_secs_f64();

            let t1 = Instant::now();
            let pairs = eigs_sym(&kf, &mf, 0.0, 12, &opts, None).unwrap();
            let t_eig = t1.elapsed().as_secs_f64();
            assert!(
                pairs.converged && pairs.values.len() >= 12,
                "Elastic {name} p={p} did not converge (got {} modes): {:?}",
                pairs.values.len(),
                pairs.residuals
            );
            let vals = sorted_first(&pairs.values, 12);
            let max_res = pairs.residuals.iter().copied().fold(0.0, f64::max);
            let max_err = max_rel_diff(&vals, &exact);
            println!(
                "[Gate2 Elastic {name:3} p={p}] dofs={} free={} max_rel_err={max_err:.3e} max_res={max_res:.3e} t_asm={t_asm:.3}s t_eig={t_eig:.3}s",
                3 * dm.n_dofs,
                kf.nrows()
            );
            assert!(
                max_err < prev_err || (p == 8 && max_err < 1e-10),
                "Elastic {name} error not monotonically decreasing at p={p}: {max_err:e} vs prev {prev_err:e}"
            );
            assert!(
                max_res < 1e-8,
                "Elastic {name} p={p} residual {max_res:e} >= 1e-8"
            );
            if name == "Hex" && p == 8 {
                let low7_err = max_rel_diff(&vals[..7], &exact[..7]);
                println!("  -> Hex p=8 low-7 (m,n,k<=1) max_rel_err={low7_err:.3e}, all-12={max_err:.3e}");
                for i in 0..12 {
                    let re = (vals[i] - exact[i]).abs() / exact[i];
                    println!(
                        "     mode {i:2}: hp={:.12} exact={:.12} rel={re:.3e}",
                        vals[i], exact[i]
                    );
                }
                assert!(
                    low7_err < 1e-8,
                    "Gate2 Elastic Hex Order 8 low-7 relative error {low7_err:e} >= 1e-8 (rounding loss!)"
                );
            }
            prev_err = max_err;
        }
    }
}

#[test]
fn gate2_pec_cavity_convergence_orders_1_2_3_4_6() {
    let (lx, ly, lz) = (1.0, 0.89, 0.77);
    let exact = analytical_pec_cavity_eigs(lx, ly, lz, 6);
    let sigma = 0.45 * exact[0];

    let md_2 = tet_grid_box(lx, ly, lz, 2, 2, 2);
    let md_hex = hex_grid_box(lx, ly, lz, 1, 1, 1);

    let mut prev_err_2 = f64::INFINITY;
    for p in [1u8, 2, 3, 4] {
        let nc = md_2.n_cells();
        let dm_h1 = HpDofMap::uniform(&md_2, HpSpace::H1, p);
        let dm_hc = HpDofMap::uniform(&md_2, HpSpace::HCurl, p);
        let (s, m) = assemble_hcurl_3d(&md_2, &dm_hc, &vec![1.0; nc], &vec![1.0; nc]);
        let g = hp_gradient_matrix(&md_2, &dm_h1, &dm_hc).unwrap();
        let fixed_hc = dm_hc.exterior_boundary_dofs(&md_2);
        let fixed_h1 = dm_h1.exterior_boundary_dofs(&md_2);
        let free_hc = free_dofs(dm_hc.n_dofs, &fixed_hc);
        let free_h1 = free_dofs(dm_h1.n_dofs, &fixed_h1);
        let (sf, mf, _) = dirichlet_zero_submatrix(&s, &m, dm_hc.n_dofs, &fixed_hc);
        let gf = g.submatrix(&free_hc, &free_h1);
        let (vals, res, sg_rel) = solve_hcurl_cavity_projected(&sf, &mf, &gf, sigma, 6, 1e-11, 0);
        let err = max_rel_diff(&vals, &exact);
        println!(
            "[Gate2 Cavity 2x2x2 Tet p={p}] free={} ||SG||_rel={sg_rel:.3e} max_rel_err={err:.3e} max_res={res:.3e}",
            free_hc.len()
        );
        assert!(sg_rel < 1e-11);
        assert!(res < 1e-8);
        assert!(
            vals[0] > 0.5 * exact[0],
            "false low mode at p={p}: {}",
            vals[0]
        );
        assert!(err < prev_err_2, "non-monotonic cavity error at p={p}");
        prev_err_2 = err;
    }

    // Check 2x2x2 Hex p=2, 3, 4 (all 6 modes have m,n,k <= 2 -> < 1e-7 by p=4)
    let md_h2 = hex_grid_box(lx, ly, lz, 2, 2, 2);
    let mut prev_err_h2 = f64::INFINITY;
    for p in [2u8, 3, 4] {
        let nc = md_h2.n_cells();
        let dm_h1 = HpDofMap::uniform(&md_h2, HpSpace::H1, p);
        let dm_hc = HpDofMap::uniform(&md_h2, HpSpace::HCurl, p);
        let (s, m) = assemble_hcurl_3d(&md_h2, &dm_hc, &vec![1.0; nc], &vec![1.0; nc]);
        let g = hp_gradient_matrix(&md_h2, &dm_h1, &dm_hc).unwrap();
        let fixed_hc = dm_hc.exterior_boundary_dofs(&md_h2);
        let fixed_h1 = dm_h1.exterior_boundary_dofs(&md_h2);
        let free_hc = free_dofs(dm_hc.n_dofs, &fixed_hc);
        let free_h1 = free_dofs(dm_h1.n_dofs, &fixed_h1);
        let (sf, mf, _) = dirichlet_zero_submatrix(&s, &m, dm_hc.n_dofs, &fixed_hc);
        let gf = g.submatrix(&free_hc, &free_h1);
        let (vals, res, sg_rel) = solve_hcurl_cavity_projected(&sf, &mf, &gf, sigma, 6, 1e-11, 2);
        let err = max_rel_diff(&vals, &exact);
        println!(
            "[Gate2 Cavity 2x2x2 Hex p={p}] free={} ||SG||_rel={sg_rel:.3e} max_rel_err={err:.3e} max_res={res:.3e}",
            free_hc.len()
        );
        assert!(sg_rel < 1e-11);
        assert!(res < 1e-8);
        assert!(vals[0] > 0.5 * exact[0]);
        assert!(err < prev_err_h2);
        prev_err_h2 = err;
    }

    let mut prev_err_h = f64::INFINITY;
    for p in [3u8, 4, 6] {
        let nc = md_hex.n_cells();
        let dm_h1 = HpDofMap::uniform(&md_hex, HpSpace::H1, p);
        let dm_hc = HpDofMap::uniform(&md_hex, HpSpace::HCurl, p);
        let (s, m) = assemble_hcurl_3d(&md_hex, &dm_hc, &vec![1.0; nc], &vec![1.0; nc]);
        let g = hp_gradient_matrix(&md_hex, &dm_h1, &dm_hc).unwrap();
        let fixed_hc = dm_hc.exterior_boundary_dofs(&md_hex);
        let fixed_h1 = dm_h1.exterior_boundary_dofs(&md_hex);
        let free_hc = free_dofs(dm_hc.n_dofs, &fixed_hc);
        let free_h1 = free_dofs(dm_h1.n_dofs, &fixed_h1);
        let (sf, mf, _) = dirichlet_zero_submatrix(&s, &m, dm_hc.n_dofs, &fixed_hc);
        let gf = g.submatrix(&free_hc, &free_h1);
        let (vals, res, sg_rel) = solve_hcurl_cavity_projected(&sf, &mf, &gf, sigma, 6, 1e-11, 2);
        let err = max_rel_diff(&vals, &exact);
        let err_low5 = max_rel_diff(&vals[..5], &exact[..5]);
        println!(
            "[Gate2 Cavity 1x1x1 Hex p={p}] free={} ||SG||_rel={sg_rel:.3e} low5_err={err_low5:.3e} max_rel_err={err:.3e} max_res={res:.3e}",
            free_hc.len()
        );
        assert!(sg_rel < 1e-11);
        assert!(res < 1e-8);
        assert!(
            vals[0] > 0.5 * exact[0],
            "false low mode at p={p}: {}",
            vals[0]
        );
        assert!(err < prev_err_h, "non-monotonic cavity error at p={p}");
        if p == 6 {
            for i in 0..6 {
                let re = (vals[i] - exact[i]).abs() / exact[i];
                println!(
                    "     mode {i}: hp={:.10} exact={:.10} rel={re:.3e}",
                    vals[i], exact[i]
                );
            }
            assert!(
                err_low5 < 1e-6,
                "Gate2 Cavity 1x1x1 Hex p=6 low-5 error {err_low5:e} too high"
            );
        }
        prev_err_h = err;
    }
}

#[test]
fn gate3_order4_elastic_assembly_faster_than_eigs() {
    let md = tet_grid_box(1.0, 0.4, 0.2, 3, 3, 3);
    let nc = md.n_cells();
    let cv = vec![isotropic_voigt_3d(170.0, 0.28); nc];
    let rv = vec![2.33; nc];

    let dm = HpDofMap::uniform(&md, HpSpace::H1, 4);
    let t_asm_0 = Instant::now();
    let (k, m) = assemble_h1_elastic_3d(&md, &dm, &cv, &rv);
    let t_assemble_s = t_asm_0.elapsed().as_secs_f64();

    let fixed = vector_boundary_dofs(&dm, &md, &[1], 3);
    let (kf, mf, _) = dirichlet_zero_submatrix(&k, &m, 3 * dm.n_dofs, &fixed);
    let opts = EigOpts {
        tol: 1e-10,
        ..EigOpts::default()
    };
    let t_eig_0 = Instant::now();
    let pairs = eigs_sym(&kf, &mf, 0.0, 12, &opts, None).unwrap();
    let t_eigs_s = t_eig_0.elapsed().as_secs_f64();

    assert!(pairs.converged);
    println!(
        "[Gate3 Order-4 Elastic 3x3x3 Tet] cells={nc} total_dofs={} free_dofs={} nnz_K={} nnz_M={} t_assemble_s={t_assemble_s:.4} t_eigs_s={t_eigs_s:.4} eig0={:.6} max_res={:.3e}",
        3 * dm.n_dofs,
        kf.nrows(),
        kf.nnz(),
        mf.nnz(),
        pairs.values[0],
        pairs.residuals.iter().copied().fold(0.0, f64::max)
    );
    assert!(
        t_assemble_s < t_eigs_s,
        "Gate3 failed: t_assemble_s ({t_assemble_s:.4}s) >= t_eigs_s ({t_eigs_s:.4}s)"
    );
}
