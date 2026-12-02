// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Makhlin local invariants `(G_1, G_2, G_3)` and Cartan KAK Weyl-chamber geometry
//! for two-qubit gates and computational effective Hamiltonians (Makhlin 2002; Zhang, Vala, Sastry & Whaley 2003).

use crate::circuit::effective::EffectiveHamiltonian;
use femcore::linalg::dense::Dense;
use femcore::linalg::driver::dense_eigh;
use femcore::linalg::expm::expm;
use femcore::linalg::scalar::{Scalar, C64};
use nyx_physics::Error;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, SQRT_2};

const UNITARITY_TOL: f64 = 1.0e-6;
const DEGEN_CLUSTER_TOL: f64 = 1.0e-8;

/// Local-unitary invariant classification and Weyl-chamber geometry of a two-qubit gate `U in U(4)`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct WeylGateAnalysis {
    pub makhlin_g1: f64,
    pub makhlin_g2: f64,
    pub makhlin_g3: f64,
    pub weyl_coords_rad: [f64; 3],
    pub weyl_coords_pi: [f64; 3],
    pub is_perfect_entangler: bool,
    pub distance_to_perfect_entangler_rad: f64,
    pub entangling_power: f64,
    pub gate_distances_rad: BTreeMap<String, f64>,
    pub max_unitarity_err: f64,
    pub invariant_check_err: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gate_time_s: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pauli_hz: Option<BTreeMap<String, f64>>,
}

fn bell_matrix() -> Dense<C64> {
    let inv_s2 = 1.0 / SQRT_2;
    let entries = [
        [C64::new(1.0, 0.0), C64::ZERO, C64::ZERO, C64::new(0.0, 1.0)],
        [C64::ZERO, C64::new(0.0, 1.0), C64::new(1.0, 0.0), C64::ZERO],
        [C64::ZERO, C64::new(0.0, 1.0), C64::new(-1.0, 0.0), C64::ZERO],
        [C64::new(1.0, 0.0), C64::ZERO, C64::ZERO, C64::new(0.0, -1.0)],
    ];
    Dense::from_fn(4, 4, |r, c| entries[r][c].scale(inv_s2))
}

fn det_4x4(u: &Dense<C64>) -> C64 {
    let minor3 = |r1: usize, r2: usize, r3: usize, c1: usize, c2: usize, c3: usize| -> C64 {
        u[(r1, c1)] * (u[(r2, c2)] * u[(r3, c3)] - u[(r2, c3)] * u[(r3, c2)])
            - u[(r1, c2)] * (u[(r2, c1)] * u[(r3, c3)] - u[(r2, c3)] * u[(r3, c1)])
            + u[(r1, c3)] * (u[(r2, c1)] * u[(r3, c2)] - u[(r2, c2)] * u[(r3, c1)])
    };
    u[(0, 0)] * minor3(1, 2, 3, 1, 2, 3) - u[(0, 1)] * minor3(1, 2, 3, 0, 2, 3) + u[(0, 2)] * minor3(1, 2, 3, 0, 1, 3)
        - u[(0, 3)] * minor3(1, 2, 3, 0, 1, 2)
}

fn makhlin_from_weyl(c: [f64; 3]) -> (f64, f64, f64) {
    let (c1, c2, c3) = (c[0], c[1], c[2]);
    let cos_prod = c1.cos() * c2.cos() * c3.cos();
    let sin_prod = c1.sin() * c2.sin() * c3.sin();
    let g1 = cos_prod * cos_prod - sin_prod * sin_prod;
    let g2 = 0.25 * (2.0 * c1).sin() * (2.0 * c2).sin() * (2.0 * c3).sin();
    let g3 = 4.0 * g1 - (2.0 * c1).cos() * (2.0 * c2).cos() * (2.0 * c3).cos();
    (g1, g2, g3)
}

/// Simultaneous real-orthogonal eigendecomposition of complex symmetric unitary `M = R + i I`.
fn eigenvalues_complex_sym_unitary(m: &Dense<C64>) -> Result<[C64; 4], Error> {
    let mut r_flat = vec![0.0_f64; 16];
    let mut i_sym = [[0.0_f64; 4]; 4];
    for r in 0..4 {
        for c in 0..4 {
            r_flat[r * 4 + c] = 0.5 * (m[(r, c)].re + m[(c, r)].re);
            i_sym[r][c] = 0.5 * (m[(r, c)].im + m[(c, r)].im);
        }
    }
    let (r_vals, mut vecs) = dense_eigh(&r_flat, 4).map_err(Error::from_kernel)?;

    // Split any degenerate eigenspaces of Re(M) using Im(M)
    let mut start = 0usize;
    while start < 4 {
        let mut end = start + 1;
        while end < 4 && (r_vals[end] - r_vals[start]).abs() <= DEGEN_CLUSTER_TOL {
            end += 1;
        }
        let deg = end - start;
        if deg >= 2 {
            let mut sub_flat = vec![0.0_f64; deg * deg];
            for a in 0..deg {
                for b in 0..=a {
                    let mut acc = 0.0_f64;
                    for p in 0..4 {
                        for q in 0..4 {
                            acc += vecs[start + a][p] * i_sym[p][q] * vecs[start + b][q];
                        }
                    }
                    sub_flat[a * deg + b] = acc;
                    sub_flat[b * deg + a] = acc;
                }
            }
            let (_, sub_vecs) = dense_eigh(&sub_flat, deg).map_err(Error::from_kernel)?;
            let mut rotated = vec![[0.0_f64; 4]; deg];
            for k in 0..deg {
                for p in 0..4 {
                    rotated[k][p] = (0..deg).map(|a| vecs[start + a][p] * sub_vecs[k][a]).sum();
                }
            }
            for k in 0..deg {
                vecs[start + k].copy_from_slice(&rotated[k]);
            }
        }
        start = end;
    }

    let mut lambdas = [C64::ZERO; 4];
    for (k, slot) in lambdas.iter_mut().enumerate() {
        let mut val = C64::ZERO;
        for p in 0..4 {
            for q in 0..4 {
                val += m[(p, q)].scale(vecs[k][p] * vecs[k][q]);
            }
        }
        *slot = val;
    }
    Ok(lambdas)
}

fn canonical_weyl_coords(lambdas: &[C64; 4], target_g1: f64, target_g2: f64, target_g3: f64) -> ([f64; 3], f64) {
    let mut best_c = [0.0_f64; 3];
    let mut best_err = f64::INFINITY;

    for sign in [1.0_f64, -1.0_f64] {
        let mut phi = [0.0_f64; 4];
        for k in 0..4 {
            let ang = (sign * lambdas[k].im).atan2(sign * lambdas[k].re);
            phi[k] = if ang <= -PI + 1.0e-12 { PI } else { ang };
        }
        phi.sort_by(|a, b| b.total_cmp(a));
        let sum_phi: f64 = phi.iter().sum();
        let m = (sum_phi / (2.0 * PI)).round() as isize;
        if m > 0 {
            let count = (m as usize).min(4);
            for p in phi.iter_mut().take(count) {
                *p -= 2.0 * PI;
            }
        } else if m < 0 {
            let count = ((-m) as usize).min(4);
            for p in phi.iter_mut().skip(4 - count) {
                *p += 2.0 * PI;
            }
        }
        phi.sort_by(|a, b| b.total_cmp(a));

        let c1_raw = 0.5 * (phi[0] + phi[1]);
        let c2_raw = 0.5 * (phi[0] + phi[2]);
        let c3_raw = 0.5 * (phi[1] + phi[2]);
        if c1_raw > FRAC_PI_2 + 1.0e-9 {
            continue;
        }
        let c1_clamped = c1_raw.clamp(0.0, FRAC_PI_2);
        let c2_clamped = c2_raw.clamp(0.0, c1_clamped);
        let (mut c1, mut c2, mut c3) = if c3_raw < -1.0e-12 {
            ((PI - c1_clamped).max(0.0), c2_clamped, (-c3_raw).max(0.0))
        } else {
            (c1_clamped, c2_clamped, c3_raw.max(0.0))
        };

        // Canonical boundary folds of the Weyl tetrahedron
        if (c1 - PI).abs() < 1.0e-12 && c2 < 1.0e-12 {
            c1 = 0.0;
            c2 = 0.0;
            c3 = 0.0;
        }
        if (c1 + c2 - PI).abs() < 1.0e-12 && c3 < 1.0e-12 {
            c3 = 0.0;
        }
        c3 = c3.min(c2);
        c1 = c1.min(PI - c2).max(c2);

        let (g1_r, g2_r, g3_r) = makhlin_from_weyl([c1, c2, c3]);
        let err = (g1_r - target_g1).abs().max((g2_r - target_g2).abs()).max((g3_r - target_g3).abs());
        let better = if (err - best_err).abs() > 1.0e-12 {
            err < best_err
        } else {
            (c1, c2, c3) < (best_c[0], best_c[1], best_c[2])
        };
        if better {
            best_err = err;
            best_c = [c1, c2, c3];
        }
    }

    (best_c, best_err)
}

fn euclid3(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Computes Makhlin local invariants `(G_1, G_2, G_3)`, canonical Cartan Weyl coordinates,
/// perfect-entangler distance, entangling power, and distances to reference gates for `u in U(4)`.
pub fn analyze_two_qubit_unitary(u: &Dense<C64>) -> Result<WeylGateAnalysis, Error> {
    if u.rows() != 4 || u.cols() != 4 {
        return Err(Error::invalid(format!(
            "two-qubit Weyl analysis requires a 4x4 unitary matrix, got {}x{}",
            u.rows(),
            u.cols()
        )));
    }
    let mut max_unitarity_err = 0.0_f64;
    for a in 0..4 {
        for b in 0..4 {
            let mut dot = C64::ZERO;
            for r in 0..4 {
                dot += u[(r, a)].conj() * u[(r, b)];
            }
            let target = if a == b { C64::ONE } else { C64::ZERO };
            max_unitarity_err = max_unitarity_err.max((dot - target).norm());
        }
    }
    if max_unitarity_err > UNITARITY_TOL || !max_unitarity_err.is_finite() {
        return Err(Error::invalid(format!(
            "matrix is not unitary within {UNITARITY_TOL:.1e} (max ||U^H U - I|| = {max_unitarity_err:.3e})"
        )));
    }

    let d = det_4x4(u);
    let phase = -0.25 * d.arg();
    let det_norm = C64::new(phase.cos(), phase.sin()).scale(1.0 / d.norm().powf(0.25));
    let u_su4 = Dense::from_fn(4, 4, |r, c| u[(r, c)] * det_norm);

    let q = bell_matrix();
    let u_b = q.adjoint().matmul(&u_su4).matmul(&q);
    let u_bt = Dense::from_fn(4, 4, |r, c| u_b[(c, r)]);
    let m = u_bt.matmul(&u_b);

    let tr_m: C64 = (0..4).map(|i| m[(i, i)]).sum();
    let tr_m_sq = tr_m * tr_m;
    let mut tr_m2 = C64::ZERO;
    for i in 0..4 {
        for k in 0..4 {
            tr_m2 += m[(i, k)] * m[(k, i)];
        }
    }

    let g1_c = tr_m_sq.scale(1.0 / 16.0);
    let makhlin_g1 = g1_c.re;
    let makhlin_g2 = g1_c.im;
    let makhlin_g3 = (tr_m_sq - tr_m2).scale(0.25).re;

    let lambdas = eigenvalues_complex_sym_unitary(&m)?;
    let (c, invariant_check_err) = canonical_weyl_coords(&lambdas, makhlin_g1, makhlin_g2, makhlin_g3);
    let [c1, c2, c3] = c;

    let distance_to_perfect_entangler_rad =
        [0.0_f64, (FRAC_PI_2 - (c1 + c2)) / SQRT_2, ((c1 - c2) - FRAC_PI_2) / SQRT_2, ((c2 + c3) - FRAC_PI_2) / SQRT_2]
            .into_iter()
            .fold(0.0_f64, f64::max);
    let is_perfect_entangler = distance_to_perfect_entangler_rad <= 1.0e-9;

    let entangling_power =
        ((2.0 / 9.0) * (1.0 - (makhlin_g1 * makhlin_g1 + makhlin_g2 * makhlin_g2).sqrt())).clamp(0.0, 2.0 / 9.0);

    let mut gate_distances_rad = BTreeMap::new();
    let d_id = euclid3(c, [0.0, 0.0, 0.0]).min(euclid3(c, [PI, 0.0, 0.0]));
    gate_distances_rad.insert("identity".into(), d_id);
    gate_distances_rad.insert("cnot_cz".into(), euclid3(c, [FRAC_PI_2, 0.0, 0.0]));
    gate_distances_rad.insert("iswap".into(), euclid3(c, [FRAC_PI_2, FRAC_PI_2, 0.0]));
    gate_distances_rad.insert("swap".into(), euclid3(c, [FRAC_PI_2, FRAC_PI_2, FRAC_PI_2]));
    gate_distances_rad.insert("b_gate".into(), euclid3(c, [FRAC_PI_2, FRAC_PI_4, 0.0]));
    gate_distances_rad.insert("sqrt_swap".into(), euclid3(c, [0.75 * PI, FRAC_PI_4, FRAC_PI_4]));
    gate_distances_rad.insert("sqrt_swap_dag".into(), euclid3(c, [FRAC_PI_4, FRAC_PI_4, FRAC_PI_4]));

    Ok(WeylGateAnalysis {
        makhlin_g1,
        makhlin_g2,
        makhlin_g3,
        weyl_coords_rad: [c1, c2, c3],
        weyl_coords_pi: [c1 / PI, c2 / PI, c3 / PI],
        is_perfect_entangler,
        distance_to_perfect_entangler_rad,
        entangling_power,
        gate_distances_rad,
        max_unitarity_err,
        invariant_check_err,
        gate_time_s: None,
        pauli_hz: None,
    })
}

fn pauli_1q(idx: usize) -> [[C64; 2]; 2] {
    match idx {
        0 => [[C64::ONE, C64::ZERO], [C64::ZERO, C64::ONE]],
        1 => [[C64::ZERO, C64::ONE], [C64::ONE, C64::ZERO]],
        2 => [[C64::ZERO, C64::new(0.0, -1.0)], [C64::new(0.0, 1.0), C64::ZERO]],
        _ => [[C64::ONE, C64::ZERO], [C64::ZERO, C64::new(-1.0, 0.0)]],
    }
}

/// Evaluates `U(t) = exp(-i 2*pi*t H_eff)` for a 4x4 two-qubit [`EffectiveHamiltonian`]
/// and returns its Pauli decomposition, Makhlin invariants, and Weyl-chamber geometry.
pub fn analyze_effective_hamiltonian_gate(
    h_eff: &EffectiveHamiltonian,
    gate_time_s: Option<f64>,
) -> Result<WeylGateAnalysis, Error> {
    let d = h_eff.h_eff_re_hz.len();
    if d != 4 || h_eff.h_eff_im_hz.len() != 4 || h_eff.h_eff_re_hz.iter().any(|r| r.len() != 4) {
        return Err(Error::invalid(format!(
            "two-qubit Weyl gate analysis requires a 4x4 effective Hamiltonian (2 qubits), got {d}x{d}"
        )));
    }
    if let Some(t) = gate_time_s {
        if !t.is_finite() || t <= 0.0 {
            return Err(Error::invalid(format!("gate_time_s must be finite and > 0, got {t}")));
        }
    }

    let h = Dense::from_fn(4, 4, |r, c| C64::new(h_eff.h_eff_re_hz[r][c], h_eff.h_eff_im_hz[r][c]));

    const LABELS: [&str; 4] = ["I", "X", "Y", "Z"];
    let mut pauli_hz = BTreeMap::new();
    for (a, la) in LABELS.iter().enumerate() {
        let pa = pauli_1q(a);
        for (b, lb) in LABELS.iter().enumerate() {
            let pb = pauli_1q(b);
            let mut tr = C64::ZERO;
            for row in 0..4 {
                for col in 0..4 {
                    tr += h[(row, col)] * (pa[col / 2][row / 2] * pb[col % 2][row % 2]);
                }
            }
            pauli_hz.insert(format!("{la}{lb}"), 0.25 * tr.re);
        }
    }

    let t_s = if let Some(t) = gate_time_s {
        t
    } else {
        let h_zz = pauli_hz["ZZ"].abs();
        let h_zi = pauli_hz["ZI"];
        let h_iz = pauli_hz["IZ"];
        let delta_local = (h_zi - h_iz).abs();
        let j_xy = ["XX", "XY", "YX", "YY"].iter().map(|k| pauli_hz[*k] * pauli_hz[*k]).sum::<f64>().sqrt();
        let j_nl = ["XX", "XY", "YX", "YY", "XZ", "YZ", "ZX", "ZY", "ZZ"]
            .iter()
            .map(|k| pauli_hz[*k] * pauli_hz[*k])
            .sum::<f64>()
            .sqrt();
        if h_zz > 1.0e2 && (delta_local > 2.0 * j_xy || h_zz >= 0.5 * j_xy) {
            1.0 / (8.0 * h_zz)
        } else if j_xy > 1.0e2 {
            SQRT_2 / (8.0 * j_xy)
        } else if j_nl > 1.0e2 {
            1.0 / (8.0 * j_nl)
        } else {
            50.0e-9
        }
    };

    // Subtract scalar trace offset before expm so only traceless generator enters scaling/squaring
    let mean_diag: f64 = 0.25 * (0..4).map(|i| h[(i, i)].re).sum::<f64>();
    let phase_scale = -2.0 * PI * t_s;
    let a = Dense::from_fn(4, 4, |r, c| {
        let mut hij = h[(r, c)];
        if r == c {
            hij -= C64::new(mean_diag, 0.0);
        }
        hij * C64::new(0.0, phase_scale)
    });
    let u = expm(&a);
    let mut analysis = analyze_two_qubit_unitary(&u)?;
    analysis.gate_time_s = Some(t_s);
    analysis.pauli_hz = Some(pauli_hz);
    Ok(analysis)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuit::report::quantize_circuit;
    use nyx_physics::{CircuitBasisConfig, CircuitBranch, CircuitBranchKind, CircuitSpec, EigensolverKind};

    fn kron2(a: &Dense<C64>, b: &Dense<C64>) -> Dense<C64> {
        Dense::from_fn(4, 4, |r, c| a[(r / 2, c / 2)] * b[(r % 2, c % 2)])
    }

    fn su2_rot(nx: f64, ny: f64, nz: f64, theta: f64) -> Dense<C64> {
        let norm = (nx * nx + ny * ny + nz * nz).sqrt().max(1.0);
        let (x, y, z) = (nx / norm, ny / norm, nz / norm);
        let c = (0.5 * theta).cos();
        let s = (0.5 * theta).sin();
        let i = C64::new(0.0, 1.0);
        Dense::from_fn(2, 2, |r, col| match (r, col) {
            (0, 0) => C64::new(c, -s * z),
            (0, 1) => C64::new(-s * y, -s * x),
            (1, 0) => C64::new(s * y, -s * x),
            _ => C64::new(c, s * z),
        } + i.scale(0.0))
    }

    fn from_rows(rows: [[C64; 4]; 4]) -> Dense<C64> {
        Dense::from_fn(4, 4, |r, c| rows[r][c])
    }

    #[test]
    fn canonical_gates_match_exact_makhlin_weyl_and_local_invariance() {
        let i_mat = Dense::<C64>::identity(4);
        let cz_mat = from_rows([
            [C64::ONE, C64::ZERO, C64::ZERO, C64::ZERO],
            [C64::ZERO, C64::ONE, C64::ZERO, C64::ZERO],
            [C64::ZERO, C64::ZERO, C64::ONE, C64::ZERO],
            [C64::ZERO, C64::ZERO, C64::ZERO, C64::new(-1.0, 0.0)],
        ]);
        let cnot_mat = from_rows([
            [C64::ONE, C64::ZERO, C64::ZERO, C64::ZERO],
            [C64::ZERO, C64::ONE, C64::ZERO, C64::ZERO],
            [C64::ZERO, C64::ZERO, C64::ZERO, C64::ONE],
            [C64::ZERO, C64::ZERO, C64::ONE, C64::ZERO],
        ]);
        let iswap_mat = from_rows([
            [C64::ONE, C64::ZERO, C64::ZERO, C64::ZERO],
            [C64::ZERO, C64::ZERO, C64::new(0.0, 1.0), C64::ZERO],
            [C64::ZERO, C64::new(0.0, 1.0), C64::ZERO, C64::ZERO],
            [C64::ZERO, C64::ZERO, C64::ZERO, C64::ONE],
        ]);
        let swap_mat = from_rows([
            [C64::ONE, C64::ZERO, C64::ZERO, C64::ZERO],
            [C64::ZERO, C64::ZERO, C64::ONE, C64::ZERO],
            [C64::ZERO, C64::ONE, C64::ZERO, C64::ZERO],
            [C64::ZERO, C64::ZERO, C64::ZERO, C64::ONE],
        ]);
        let hp = C64::new(0.5, 0.5);
        let hm = C64::new(0.5, -0.5);
        let sqrt_swap = from_rows([
            [C64::ONE, C64::ZERO, C64::ZERO, C64::ZERO],
            [C64::ZERO, hp, hm, C64::ZERO],
            [C64::ZERO, hm, hp, C64::ZERO],
            [C64::ZERO, C64::ZERO, C64::ZERO, C64::ONE],
        ]);
        let sqrt_swap_dag = sqrt_swap.adjoint();
        // Exact Cartan canonical B gate: exp(i (pi/4 XX + pi/8 YY))
        let b_gen = Dense::from_fn(4, 4, |r, c| {
            let xx = match (r ^ c) == 3 {
                true => C64::ONE,
                false => C64::ZERO,
            };
            let yy = match (r, c) {
                (0, 3) | (3, 0) => C64::new(-1.0, 0.0),
                (1, 2) | (2, 1) => C64::ONE,
                _ => C64::ZERO,
            };
            (xx.scale(0.5 * FRAC_PI_2) + yy.scale(0.5 * FRAC_PI_4)) * C64::new(0.0, 1.0)
        });
        let b_gate = expm(&b_gen);

        let a_id = analyze_two_qubit_unitary(&i_mat).unwrap();
        assert!((a_id.makhlin_g1 - 1.0).abs() < 1e-12 && (a_id.makhlin_g3 - 3.0).abs() < 1e-12);
        assert!(a_id.gate_distances_rad["identity"] < 1e-12 && !a_id.is_perfect_entangler);
        assert!(a_id.entangling_power < 1e-12);

        for a_ent in [&analyze_two_qubit_unitary(&cz_mat).unwrap(), &analyze_two_qubit_unitary(&cnot_mat).unwrap()] {
            assert!(a_ent.invariant_check_err < 1e-11);
            assert!(a_ent.gate_distances_rad["cnot_cz"] < 1e-11);
            assert!(a_ent.is_perfect_entangler);
            assert!((a_ent.entangling_power - 2.0 / 9.0).abs() < 1e-11);
        }

        let a_is = analyze_two_qubit_unitary(&iswap_mat).unwrap();
        assert!(a_is.gate_distances_rad["iswap"] < 1e-11 && a_is.is_perfect_entangler);
        assert!((a_is.makhlin_g3 + 1.0).abs() < 1e-11);

        let a_sw = analyze_two_qubit_unitary(&swap_mat).unwrap();
        assert!(a_sw.gate_distances_rad["swap"] < 1e-11 && !a_sw.is_perfect_entangler);
        assert!((a_sw.makhlin_g1 + 1.0).abs() < 1e-11 && (a_sw.makhlin_g3 + 3.0).abs() < 1e-11);

        let a_ssw = analyze_two_qubit_unitary(&sqrt_swap).unwrap();
        assert!(a_ssw.gate_distances_rad["sqrt_swap"] < 1e-11 && a_ssw.is_perfect_entangler);
        assert!((a_ssw.makhlin_g2 + 0.25).abs() < 1e-11 && (a_ssw.entangling_power - 1.0 / 6.0).abs() < 1e-11);

        let a_sswd = analyze_two_qubit_unitary(&sqrt_swap_dag).unwrap();
        assert!(a_sswd.gate_distances_rad["sqrt_swap_dag"] < 1e-11 && a_sswd.is_perfect_entangler);
        assert!((a_sswd.makhlin_g2 - 0.25).abs() < 1e-11 && (a_sswd.entangling_power - 1.0 / 6.0).abs() < 1e-11);

        let a_b = analyze_two_qubit_unitary(&b_gate).unwrap();
        assert!(a_b.gate_distances_rad["b_gate"] < 1e-11 && a_b.is_perfect_entangler);

        // CZ(theta) analytic entangling power check (strictly non-perfect entangler for 0 < theta < pi/2? No, c1 = theta/2 < pi/4)
        let theta = 0.73_f64;
        let cz_th = from_rows([
            [C64::ONE, C64::ZERO, C64::ZERO, C64::ZERO],
            [C64::ZERO, C64::ONE, C64::ZERO, C64::ZERO],
            [C64::ZERO, C64::ZERO, C64::ONE, C64::ZERO],
            [C64::ZERO, C64::ZERO, C64::ZERO, C64::new(theta.cos(), theta.sin())],
        ]);
        let a_th = analyze_two_qubit_unitary(&cz_th).unwrap();
        let want_ep = (2.0 / 9.0) * (0.5 * theta).sin().powi(2);
        assert!((a_th.entangling_power - want_ep).abs() < 1e-12);
        assert!(!a_th.is_perfect_entangler && a_th.distance_to_perfect_entangler_rad > 0.0);

        // Local SU(2) x SU(2) invariance test on CNOT, iSWAP, sqrt(SWAP)
        let k_left = kron2(&su2_rot(1.0, -2.0, 0.5, 1.37), &su2_rot(-0.4, 1.1, 2.2, 2.11));
        let k_right = kron2(&su2_rot(0.7, 0.3, -1.9, 0.88), &su2_rot(1.5, 1.0, 0.2, 1.79));
        for gate in [&cnot_mat, &iswap_mat, &sqrt_swap, &b_gate] {
            let ref_a = analyze_two_qubit_unitary(gate).unwrap();
            let sand = k_left.matmul(gate).matmul(&k_right);
            let test_a = analyze_two_qubit_unitary(&sand).unwrap();
            assert!((test_a.makhlin_g1 - ref_a.makhlin_g1).abs() < 1e-11);
            assert!((test_a.makhlin_g2 - ref_a.makhlin_g2).abs() < 1e-11);
            assert!((test_a.makhlin_g3 - ref_a.makhlin_g3).abs() < 1e-11);
            for axis in 0..3 {
                assert!((test_a.weyl_coords_rad[axis] - ref_a.weyl_coords_rad[axis]).abs() < 1e-11);
            }
            assert!((test_a.entangling_power - ref_a.entangling_power).abs() < 1e-11);
        }

        // Dense grid sweep over interior of Weyl tetrahedron confirming zero inverse gaps
        for c1_f in [0.15_f64, 0.35, 0.48, 0.62, 0.78] {
            for c2_f in [0.05_f64, 0.15, 0.21] {
                if c1_f > 1.0 - c2_f - 0.02 || c2_f > c1_f - 0.02 {
                    continue;
                }
                for c3_f in [0.03_f64, c2_f * 0.6] {
                    let (c1, c2, c3) = (c1_f * PI, c2_f * PI, c3_f * PI);
                    let gen = Dense::from_fn(4, 4, |r, c| {
                        let xx = if (r ^ c) == 3 { C64::ONE } else { C64::ZERO };
                        let yy = match (r, c) {
                            (0, 3) | (3, 0) => C64::new(-1.0, 0.0),
                            (1, 2) | (2, 1) => C64::ONE,
                            _ => C64::ZERO,
                        };
                        let zz =
                            if r == c { C64::new(if r == 0 || r == 3 { 1.0 } else { -1.0 }, 0.0) } else { C64::ZERO };
                        (xx.scale(0.5 * c1) + yy.scale(0.5 * c2) + zz.scale(0.5 * c3)) * C64::new(0.0, 1.0)
                    });
                    let u_test = expm(&gen);
                    let an = analyze_two_qubit_unitary(&u_test).unwrap();
                    assert!(an.invariant_check_err < 1e-10, "c=({c1_f},{c2_f},{c3_f})");
                    for (got, want) in an.weyl_coords_rad.iter().zip([c1, c2, c3]) {
                        assert!((got - want).abs() < 1e-10, "got={got} want={want}");
                    }
                }
            }
        }
    }

    #[test]
    fn coupled_transmon_effective_hamiltonian_synthesizes_cz_perfect_entangler() {
        let spec = CircuitSpec {
            name: Some("coupled_transmons_cz".into()),
            branches: vec![
                CircuitBranch {
                    name: "J1".into(),
                    node_a: "0".into(),
                    node_b: "1".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 16.0e9, c_j_f: 70.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "J2".into(),
                    node_a: "0".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Junction { e_j_hz: 11.0e9, c_j_f: 68.0e-15, harmonics: vec![] },
                },
                CircuitBranch {
                    name: "Cc".into(),
                    node_a: "1".into(),
                    node_b: "2".into(),
                    kind: CircuitBranchKind::Capacitor { c_f: 1.2e-15 },
                },
            ],
            basis: CircuitBasisConfig {
                n_charge_cut: 10,
                n_evals: 8,
                eigensolver: EigensolverKind::Dense,
                ..Default::default()
            },
            ..Default::default()
        };
        let (rep, _) = quantize_circuit(&spec).unwrap();
        let h_eff = rep.spectrum.h_eff.as_ref().expect("4x4 h_eff required");
        let w = analyze_effective_hamiltonian_gate(h_eff, None).unwrap();
        assert!(
            w.is_perfect_entangler,
            "expected natural CZ perfect entangler, d_pe={:.4e}",
            w.distance_to_perfect_entangler_rad
        );
        assert!(
            w.gate_distances_rad["cnot_cz"] < 5.0e-2,
            "expected close to CZ, dist={:.4e}",
            w.gate_distances_rad["cnot_cz"]
        );
        assert!(w.invariant_check_err < 1.0e-11);
    }
}
