// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Interior extremum search, polynomial degree estimation, and quadrature warnings.

use super::dag::Region;
use super::{Kind, Prep, BLOCK};
use femcore::fem_mixed::{lagrange_nloc, lagrange_shape_into, IsoparametricCell};
use femcore::fieldexpr::{Fun, Op, Tree};
use femcore::linalg::csr::C;
use femcore::mesh::cells::CellType;
use nyx_physics::Error;
use rayon::prelude::*;
use serde_json::{json, Value};

/// Result of [`Prep::extremum_with_interior`]: nodal extremum and optional strict P2 interior refinement.
pub(super) struct ExtremumSearch {
    pub(super) nodal: (f64, usize, usize),
    pub(super) interior: Option<(f64, usize, [f64; 3])>,
}

/// Evaluates whether a formula is an exact polynomial of degree <= 4 under the quadrature rule.
pub(super) fn expr_poly_degree(tree: &Tree, prep: &Prep) -> Option<usize> {
    match tree {
        Tree::Num(_) => Some(0),
        Tree::Leaf(i) => match prep.leaves.get(*i).map(|l| &l.kind) {
            Some(Kind::Const(_) | Kind::Normal(_)) => Some(0),
            Some(Kind::Coord(_)) => Some(1),
            Some(Kind::Cell(_) | Kind::Dof(_)) => Some(prep.order),
            Some(Kind::Transferred { order, .. }) => Some(*order),
            None => None,
        },
        Tree::Neg(a) | Tree::Call(Fun::Re | Fun::Im | Fun::Conj, a) => expr_poly_degree(a, prep),
        Tree::Call(Fun::Abs2, a) => expr_poly_degree(a, prep).map(|d| d.saturating_mul(2)),
        Tree::Bin(Op::Add | Op::Sub, a, b) => Some(expr_poly_degree(a, prep)?.max(expr_poly_degree(b, prep)?)),
        Tree::Bin(Op::Mul, a, b) => Some(expr_poly_degree(a, prep)?.saturating_add(expr_poly_degree(b, prep)?)),
        Tree::Bin(Op::Div, a, b) => {
            if expr_poly_degree(b, prep) == Some(0) {
                expr_poly_degree(a, prep)
            } else {
                None
            }
        }
        Tree::Pow(a, n) => expr_poly_degree(a, prep).map(|d| d.saturating_mul(*n as usize)),
        Tree::Bin(Op::And | Op::Or, _, _)
        | Tree::Call(_, _)
        | Tree::Call2(_, _, _)
        | Tree::Cmp(_, _, _)
        | Tree::Where(_, _, _) => None,
    }
}

pub(super) fn quadrature_warnings(
    trees: &[Tree],
    prep: &Prep,
    revolution: bool,
) -> Vec<nyx_physics::DiagnosticWarning> {
    let extra = usize::from(revolution);
    let mut needs_warn = false;
    let mut max_deg: Option<usize> = Some(0);
    for t in trees {
        match expr_poly_degree(t, prep).map(|d| d + extra) {
            Some(d) if d <= 4 => {
                if let Some(cur) = max_deg {
                    max_deg = Some(cur.max(d));
                }
            }
            Some(d) => {
                needs_warn = true;
                max_deg = max_deg.map(|cur| cur.max(d));
            }
            None => {
                needs_warn = true;
                max_deg = None;
            }
        }
    }
    if !needs_warn {
        return Vec::new();
    }
    let detail = match max_deg {
        Some(d) => format!("integrand polynomial degree (~{d}) exceeds the degree-4 quadrature rule"),
        None => "non-polynomial integrand (e.g., sqrt, abs, trig/exp, where, or non-constant quotient) evaluated with degree-4 quadrature".to_string(),
    };
    vec![nyx_physics::DiagnosticWarning {
        code: "low_quadrature_order_for_formula".into(),
        severity: nyx_physics::DiagnosticSeverity::Warning,
        message: format!("{detail}; single-pass integral carries quadrature truncation error"),
    }]
}

pub(super) fn attach_quadrature_warnings(out: &mut Value, warnings: Vec<nyx_physics::DiagnosticWarning>) {
    if warnings.is_empty() {
        return;
    }
    if out.get("note").is_none() {
        out["note"] = json!(warnings[0].message);
    }
    out["warnings"] = json!(warnings);
}

pub(super) fn project_ref_step(ct: CellType, base: &[f64; 3], delta: &[f64; 3], alpha: f64) -> Option<[f64; 3]> {
    let mut xi = [0.0_f64; 3];
    match ct {
        CellType::Tri => {
            let mut u = (base[0] + alpha * delta[0]).clamp(0.0, 1.0);
            let mut v = (base[1] + alpha * delta[1]).clamp(0.0, 1.0);
            if u + v > 1.0 {
                let s = u + v;
                u /= s;
                v /= s;
            }
            xi = [u, v, 0.0];
        }
        CellType::Quad => {
            xi[0] = (base[0] + alpha * delta[0]).clamp(-1.0, 1.0);
            xi[1] = (base[1] + alpha * delta[1]).clamp(-1.0, 1.0);
        }
        CellType::Tet => {
            let mut u = (base[0] + alpha * delta[0]).clamp(0.0, 1.0);
            let mut v = (base[1] + alpha * delta[1]).clamp(0.0, 1.0);
            let mut w = (base[2] + alpha * delta[2]).clamp(0.0, 1.0);
            if u + v + w > 1.0 {
                let s = u + v + w;
                u /= s;
                v /= s;
                w /= s;
            }
            xi = [u, v, w];
        }
        CellType::Prism => {
            let mut u = (base[0] + alpha * delta[0]).clamp(0.0, 1.0);
            let mut v = (base[1] + alpha * delta[1]).clamp(0.0, 1.0);
            if u + v > 1.0 {
                let s = u + v;
                u /= s;
                v /= s;
            }
            xi = [u, v, (base[2] + alpha * delta[2]).clamp(-1.0, 1.0)];
        }
        CellType::Hex => {
            xi = [
                (base[0] + alpha * delta[0]).clamp(-1.0, 1.0),
                (base[1] + alpha * delta[1]).clamp(-1.0, 1.0),
                (base[2] + alpha * delta[2]).clamp(-1.0, 1.0),
            ];
        }
    }
    xi.iter().all(|x| x.is_finite()).then_some(xi)
}

fn ref_seeds(ct: CellType) -> Vec<[f64; 3]> {
    let mut seeds = Vec::new();
    match ct {
        CellType::Tri => {
            const M: usize = 6;
            for i in 0..=M {
                for j in 0..=(M - i) {
                    seeds.push([i as f64 / M as f64, j as f64 / M as f64, 0.0]);
                }
            }
        }
        CellType::Quad => {
            const M: usize = 6;
            for i in 0..=M {
                let u = -1.0 + 2.0 * (i as f64) / (M as f64);
                for j in 0..=M {
                    let v = -1.0 + 2.0 * (j as f64) / (M as f64);
                    seeds.push([u, v, 0.0]);
                }
            }
        }
        CellType::Tet => {
            const M: usize = 4;
            for i in 0..=M {
                for j in 0..=(M - i) {
                    for k in 0..=(M - i - j) {
                        seeds.push([i as f64 / M as f64, j as f64 / M as f64, k as f64 / M as f64]);
                    }
                }
            }
        }
        CellType::Prism => {
            const M: usize = 4;
            for i in 0..=M {
                for j in 0..=(M - i) {
                    for l in 0..=M {
                        let w = -1.0 + 2.0 * (l as f64) / (M as f64);
                        seeds.push([i as f64 / M as f64, j as f64 / M as f64, w]);
                    }
                }
            }
        }
        CellType::Hex => {
            const M: usize = 4;
            for i in 0..=M {
                let u = -1.0 + 2.0 * (i as f64) / (M as f64);
                for j in 0..=M {
                    let v = -1.0 + 2.0 * (j as f64) / (M as f64);
                    for k in 0..=M {
                        let w = -1.0 + 2.0 * (k as f64) / (M as f64);
                        seeds.push([u, v, w]);
                    }
                }
            }
        }
    }
    seeds
}

pub(super) fn solve_small_sym(n: usize, a: &[[f64; 3]; 3], rhs: &[f64; 3]) -> Option<[f64; 3]> {
    let mut m = [[0.0_f64; 4]; 3];
    for i in 0..n {
        for j in 0..n {
            m[i][j] = a[i][j];
        }
        m[i][n] = rhs[i];
    }
    for col in 0..n {
        let piv = (col..n).max_by(|&i, &j| m[i][col].abs().total_cmp(&m[j][col].abs()))?;
        if m[piv][col].abs() <= 1e-18 {
            return None;
        }
        m.swap(col, piv);
        let (head, tail) = m.split_at_mut(col + 1);
        let pivot_row = &head[col];
        for row in tail.iter_mut().take(n - col - 1) {
            let f = row[col] / pivot_row[col];
            for (dst, &src) in row[col..=n].iter_mut().zip(&pivot_row[col..=n]) {
                *dst -= f * src;
            }
        }
    }
    let mut x = [0.0_f64; 3];
    for i in (0..n).rev() {
        let mut s = m[i][n];
        for j in (i + 1)..n {
            s -= m[i][j] * x[j];
        }
        x[i] = s / m[i][i];
        if !x[i].is_finite() {
            return None;
        }
    }
    Some(x)
}

impl Prep {
    /// Physical coordinates at reference coordinate `xi` inside `cell` (accounting for curved/mixed cells).
    pub(super) fn ref_point(&self, cell: usize, xi: &[f64; 3]) -> Vec<f64> {
        let dim = self.mesh.dim;
        IsoparametricCell::from_mesh(&self.mesh, cell).eval(xi).x[..dim].to_vec()
    }

    /// The largest or smallest value at the nodes of the cells of the region: (value, cell, local node).
    #[allow(dead_code)]
    pub(super) fn extremum(&self, tree: &Tree, region: &Region, max: bool) -> Result<(f64, usize, usize), Error> {
        Ok(self.extremum_with_interior(tree, region, max)?.nodal)
    }

    /// Finds the nodal extremum and, for order-2 fields (`order == 2`), searches peak candidate cells via
    /// reference-domain sub-sampling and damped Newton refinement for interior extrema.
    pub(super) fn extremum_with_interior(
        &self,
        tree: &Tree,
        region: &Region,
        max: bool,
    ) -> Result<ExtremumSearch, Error> {
        self.reject_normal()?;
        let nloc = self.nloc;
        let dim = self.mesh.dim;
        let nb = self.mesh.n_cells().div_ceil(BLOCK);
        let better = |a: f64, b: f64| if max { a > b } else { a < b };
        const CAND_CAP: usize = 32;

        struct BlockOut {
            best: Option<(f64, usize, usize)>,
            cands: Vec<(f64, usize)>,
        }

        let block = |b: usize| -> BlockOut {
            let mut best: Option<(f64, usize, usize)> = None;
            let mut cands: Vec<(f64, usize)> = Vec::new();
            let mut loc = vec![C::new(0.0, 0.0); self.leaves.len() * nloc];
            let mut at = vec![C::new(0.0, 0.0); self.leaves.len()];
            for c in b * BLOCK..((b + 1) * BLOCK).min(self.mesh.n_cells()) {
                if !region.mask[c] {
                    continue;
                }
                self.gather(c, &mut loc);
                let cloc = lagrange_nloc(self.mesh.cell_type(c), self.space);
                let mut cell_best: Option<f64> = None;
                for a in 0..cloc {
                    for (i, x) in at.iter_mut().enumerate() {
                        *x = loc[i * nloc + a];
                    }
                    let v = tree.eval(&at).re;
                    if v.is_nan() {
                        return BlockOut { best: Some((f64::NAN, c, a)), cands: vec![] };
                    }
                    if cell_best.is_none_or(|cv| better(v, cv)) {
                        cell_best = Some(v);
                    }
                    if best.is_none_or(|(bv, _, _)| better(v, bv)) {
                        best = Some((v, c, a));
                    }
                }
                if self.order == 2 {
                    if let Some(cv) = cell_best {
                        if cands.len() < CAND_CAP || cands.last().is_some_and(|&(w, _)| better(cv, w)) {
                            cands.push((cv, c));
                            cands.sort_by(|x, y| if max { y.0.total_cmp(&x.0) } else { x.0.total_cmp(&y.0) });
                            if cands.len() > CAND_CAP {
                                cands.truncate(CAND_CAP);
                            }
                        }
                    }
                }
            }
            BlockOut { best, cands }
        };
        let parts: Vec<BlockOut> = (0..nb).into_par_iter().map(block).collect();
        let mut best: Option<(f64, usize, usize)> = None;
        let mut all_cands: Vec<(f64, usize)> = Vec::new();
        for part in parts {
            if let Some(p) = part.best {
                if p.0.is_nan() {
                    return Err(Error::NonFinite("the expression is NaN at a node".into()));
                }
                if best.is_none_or(|(bv, _, _)| better(p.0, bv)) {
                    best = Some(p);
                }
            }
            all_cands.extend(part.cands);
        }
        let nodal = best.ok_or_else(|| Error::invalid("there is nothing to compare"))?;

        let mut interior: Option<(f64, usize, [f64; 3])> = None;
        if self.order == 2 && !all_cands.is_empty() {
            all_cands.sort_by(|x, y| if max { y.0.total_cmp(&x.0) } else { x.0.total_cmp(&y.0) });
            all_cands.truncate(CAND_CAP);

            let mut seed_cache: [Vec<[f64; 3]>; 5] = [vec![], vec![], vec![], vec![], vec![]];
            let mut loc = vec![C::new(0.0, 0.0); self.leaves.len() * nloc];
            let mut work = vec![C::new(0.0, 0.0); self.leaves.len()];
            let mut sh = Vec::with_capacity(27);
            let mut dxi = Vec::with_capacity(27);

            for (_, c) in all_cands {
                let ct = self.mesh.cell_type(c);
                let seeds = &mut seed_cache[ct.code() as usize];
                if seeds.is_empty() {
                    *seeds = ref_seeds(ct);
                }
                self.gather(c, &mut loc);
                let space = self.space;
                let mut eval_xi = |xi: &[f64; 3]| -> Option<f64> {
                    lagrange_shape_into(ct, space, xi, &mut sh, &mut dxi);
                    let v = self.at_point(tree, &loc, &sh, None, &mut work).re;
                    v.is_finite().then_some(v)
                };

                let mut cur: Option<(f64, [f64; 3])> = None;
                for s in seeds.iter() {
                    if let Some(v) = eval_xi(s) {
                        if cur.as_ref().is_none_or(|(bv, _)| better(v, *bv)) {
                            cur = Some((v, *s));
                        }
                    }
                }
                let Some((mut cur_v, mut cur_xi)) = cur else { continue };

                // Damped Newton / steepest-ascent refinement in `dim` reference coordinates.
                let h = 1.0e-5;
                for _iter in 0..8 {
                    let mut g = [0.0_f64; 3];
                    let mut hess = [[0.0_f64; 3]; 3];
                    for k in 0..dim {
                        let mut dk = [0.0_f64; 3];
                        dk[k] = 1.0;
                        let vp = project_ref_step(ct, &cur_xi, &dk, h).and_then(|x| eval_xi(&x));
                        let vm = project_ref_step(ct, &cur_xi, &dk, -h).and_then(|x| eval_xi(&x));
                        match (vp, vm) {
                            (Some(vp), Some(vm)) => {
                                g[k] = (vp - vm) / (2.0 * h);
                                hess[k][k] = (vp - 2.0 * cur_v + vm) / (h * h);
                            }
                            (Some(vp), None) => g[k] = (vp - cur_v) / h,
                            (None, Some(vm)) => g[k] = (cur_v - vm) / h,
                            (None, None) => {}
                        }
                    }
                    for k1 in 0..dim {
                        for k2 in (k1 + 1)..dim {
                            let (mut dpp, mut dpm, mut dmp, mut dmm) = ([0.0; 3], [0.0; 3], [0.0; 3], [0.0; 3]);
                            dpp[k1] = 1.0;
                            dpp[k2] = 1.0;
                            dpm[k1] = 1.0;
                            dpm[k2] = -1.0;
                            dmp[k1] = -1.0;
                            dmp[k2] = 1.0;
                            dmm[k1] = -1.0;
                            dmm[k2] = -1.0;
                            if let (Some(fpp), Some(fpm), Some(fmp), Some(fmm)) = (
                                project_ref_step(ct, &cur_xi, &dpp, h).and_then(|x| eval_xi(&x)),
                                project_ref_step(ct, &cur_xi, &dpm, h).and_then(|x| eval_xi(&x)),
                                project_ref_step(ct, &cur_xi, &dmp, h).and_then(|x| eval_xi(&x)),
                                project_ref_step(ct, &cur_xi, &dmm, h).and_then(|x| eval_xi(&x)),
                            ) {
                                let mix = (fpp - fpm - fmp + fmm) / (4.0 * h * h);
                                hess[k1][k2] = mix;
                                hess[k2][k1] = mix;
                            }
                        }
                    }
                    let mut dirs: Vec<[f64; 3]> = Vec::with_capacity(2);
                    let neg_g = [-g[0], -g[1], -g[2]];
                    if let Some(step) = solve_small_sym(dim, &hess, &neg_g) {
                        let norm2: f64 = (0..dim).map(|k| step[k] * step[k]).sum();
                        if norm2.is_finite() && norm2 > 0.0 && norm2 <= 16.0 {
                            dirs.push(step);
                        }
                    }
                    let g_norm = (0..dim).map(|k| g[k] * g[k]).sum::<f64>().sqrt();
                    if g_norm > 1.0e-18 {
                        let sign = if max { 1.0 } else { -1.0 };
                        dirs.push(std::array::from_fn(|k| sign * 0.25 * g[k] / g_norm));
                    }
                    let mut improved = false;
                    for dir in dirs {
                        let mut alpha = 1.0;
                        for _ in 0..8 {
                            if let Some(cand_xi) = project_ref_step(ct, &cur_xi, &dir, alpha) {
                                if let Some(cand_v) = eval_xi(&cand_xi) {
                                    if better(cand_v, cur_v) {
                                        cur_v = cand_v;
                                        cur_xi = cand_xi;
                                        improved = true;
                                        break;
                                    }
                                }
                            }
                            alpha *= 0.5;
                        }
                        if improved {
                            break;
                        }
                    }
                    if !improved {
                        break;
                    }
                }

                let margin = 1.0e-11 * (1.0 + nodal.0.abs());
                let beats_nodal = if max { cur_v > nodal.0 + margin } else { cur_v < nodal.0 - margin };
                if beats_nodal && interior.as_ref().is_none_or(|(iv, _, _)| better(cur_v, *iv)) {
                    interior = Some((cur_v, c, cur_xi));
                }
            }
        }

        Ok(ExtremumSearch { nodal, interior })
    }
}
