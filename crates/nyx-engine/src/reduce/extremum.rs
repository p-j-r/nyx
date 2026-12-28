// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Interior extremum search, polynomial degree estimation, and quadrature warnings.

use super::dag::Region;
use super::eval::HpEvalScratch;
use super::{Face, HpModalPart, Kind, Prep, BLOCK};
use femcore::fem_mixed::{
    eval_facet_jacobian_verts, facet_vertices_to_cell_ref, lagrange_nloc, lagrange_ref_nodes, lagrange_shape_into,
    IsoparametricCell,
};
use femcore::fieldexpr::{Fun, Op, Tree};
use femcore::linalg::csr::C;
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::FacetType;
use nyx_physics::Error;
use rayon::prelude::*;
use serde_json::{json, Value};

/// Result of [`Prep::extremum_with_interior`]: nodal extremum and optional strict P2 interior refinement.
pub(super) struct ExtremumSearch {
    pub(super) nodal: (f64, usize, usize),
    pub(super) interior: Option<(f64, usize, [f64; 3])>,
}

/// Physical peak sample evaluated on a boundary facet.
pub(super) struct BoundaryExtremum {
    pub(super) value: f64,
    pub(super) cell: usize,
    pub(super) facet: usize,
    pub(super) point: Vec<f64>,
}

/// Result of [`Prep::extremum_boundary_with_interior`]: facet nodal extremum and optional P2 interior refinement.
pub(super) struct BoundaryExtremumSearch {
    pub(super) nodal: BoundaryExtremum,
    pub(super) interior: Option<BoundaryExtremum>,
}

/// Evaluates whether a formula is an exact polynomial of degree <= 4 under the quadrature rule.
pub(super) fn expr_poly_degree(tree: &Tree, prep: &Prep) -> Option<usize> {
    match tree {
        Tree::Num(_) => Some(0),
        Tree::Leaf(i) => match prep.leaves.get(*i).map(|l| &l.kind) {
            Some(Kind::Const(_) | Kind::Normal(_)) => Some(0),
            Some(Kind::Coord(_)) => Some(1),
            Some(Kind::Cell(_) | Kind::Dof(_) | Kind::EmeBasis(_)) => Some(prep.order),
            Some(Kind::HpModal { order, part, .. }) => match part {
                HpModalPart::Norm | HpModalPart::ENorm | HpModalPart::HNorm => None,
                HpModalPart::Comp(_)
                | HpModalPart::ReComp(_)
                | HpModalPart::ImComp(_)
                | HpModalPart::EComp(_)
                | HpModalPart::EReComp(_)
                | HpModalPart::EImComp(_)
                | HpModalPart::HComp(_)
                | HpModalPart::HReComp(_)
                | HpModalPart::HImComp(_) => Some(*order),
            },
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
    active_deg: usize,
) -> Vec<nyx_physics::DiagnosticWarning> {
    let extra = usize::from(revolution);
    let mut needs_warn = false;
    let mut max_deg: Option<usize> = Some(0);
    for t in trees {
        match expr_poly_degree(t, prep).map(|d| d + extra) {
            Some(d) if d <= active_deg => {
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
        Some(d) => format!("integrand polynomial degree (~{d}) exceeds the degree-{active_deg} quadrature rule"),
        None => format!(
            "non-polynomial integrand (e.g., sqrt, abs, trig/exp, where, or non-constant quotient) evaluated with degree-{active_deg} quadrature"
        ),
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

        let has_hp = self.has_hp_modal();
        let block = |b: usize| -> BlockOut {
            let mut best: Option<(f64, usize, usize)> = None;
            let mut cands: Vec<(f64, usize)> = Vec::new();
            let mut loc = vec![C::new(0.0, 0.0); self.leaves.len() * nloc];
            let mut at = vec![C::new(0.0, 0.0); self.leaves.len()];
            let mut hp_sc = HpEvalScratch::default();
            let mut refs_cache: [Vec<[f64; 3]>; 5] = [vec![], vec![], vec![], vec![], vec![]];
            for (c, &in_reg) in
                region.mask.iter().enumerate().take(((b + 1) * BLOCK).min(self.mesh.n_cells())).skip(b * BLOCK)
            {
                if !in_reg {
                    continue;
                }
                self.gather(c, &mut loc);
                let ct = self.mesh.cell_type(c);
                let cloc = lagrange_nloc(ct, self.space);
                let mut cell_best: Option<f64> = None;
                let refs = if has_hp {
                    let entry = &mut refs_cache[ct.code() as usize];
                    if entry.is_empty() {
                        *entry = lagrange_ref_nodes(ct, self.space);
                    }
                    entry.as_slice()
                } else {
                    &[]
                };
                for a in 0..cloc {
                    for (i, x) in at.iter_mut().enumerate() {
                        *x = if has_hp && matches!(self.leaves[i].kind, Kind::HpModal { .. }) {
                            self.eval_hp_leaf(&self.leaves[i], c, refs[a], &mut hp_sc)
                        } else {
                            loc[i * nloc + a]
                        };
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
            let mut hp_sc = HpEvalScratch::default();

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
                    let v = if has_hp {
                        self.at_point_hp(tree, c, *xi, &loc, &sh, None, None, &mut hp_sc, &mut work).re
                    } else {
                        self.at_point(tree, &loc, &sh, None, &mut work).re
                    };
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

    /// Finds the extremum over nodes (and optional P2 interior points) of the given boundary facets.
    pub(super) fn extremum_boundary_with_interior(
        &self,
        tree: &Tree,
        faces: &[Face],
        max: bool,
    ) -> Result<BoundaryExtremumSearch, Error> {
        let dim = self.mesh.dim;
        let nloc = self.nloc;
        let better = |a: f64, b: f64| if max { a > b } else { a < b };
        const CAND_CAP: usize = 32;

        struct BlockOut {
            best: Option<BoundaryExtremum>,
            cands: Vec<(f64, usize)>,
        }

        let has_hp = self.has_hp_modal();
        let nb = faces.len().div_ceil(BLOCK);
        let block = |b: usize| -> BlockOut {
            let mut best: Option<BoundaryExtremum> = None;
            let mut cands: Vec<(f64, usize)> = Vec::new();
            let mut loc = vec![C::new(0.0, 0.0); self.leaves.len() * nloc];
            let mut work = Vec::with_capacity(self.leaves.len());
            let (mut sh, mut dxi) = (Vec::with_capacity(27), Vec::with_capacity(27));
            let mut hp_sc = HpEvalScratch::default();
            let start = b * BLOCK;
            let end = ((b + 1) * BLOCK).min(faces.len());
            for (offset, face) in faces[start..end].iter().enumerate() {
                let f_idx = start + offset;
                let c = face.cells[0];
                let ct = self.mesh.cell_type(c);
                let fv = &face.v[..face.ftype.nv()];
                let center = self.cell_center(c);
                self.gather(c, &mut loc);
                let mut f_best: Option<f64> = None;
                for uv in facet_ref_nodes(face.ftype, self.order) {
                    let (x_q, _, n_hat) = eval_facet_jacobian_verts(&self.mesh, face.ftype, fv, &uv);
                    let normal = self.orient_normal(n_hat, &x_q, &center);
                    let Some(cell_xi) = facet_vertices_to_cell_ref(&self.mesh, c, fv, uv) else {
                        continue;
                    };
                    lagrange_shape_into(ct, self.space, &cell_xi, &mut sh, &mut dxi);
                    let v = if has_hp {
                        self.at_point_hp(tree, c, cell_xi, &loc, &sh, Some(&normal), None, &mut hp_sc, &mut work).re
                    } else {
                        self.at_point(tree, &loc, &sh, Some(&normal), &mut work).re
                    };
                    if v.is_nan() {
                        return BlockOut {
                            best: Some(BoundaryExtremum {
                                value: f64::NAN,
                                cell: c,
                                facet: f_idx,
                                point: x_q[..dim].to_vec(),
                            }),
                            cands: vec![],
                        };
                    }
                    if f_best.is_none_or(|bv| better(v, bv)) {
                        f_best = Some(v);
                    }
                    if best.as_ref().is_none_or(|b| better(v, b.value)) {
                        best = Some(BoundaryExtremum { value: v, cell: c, facet: f_idx, point: x_q[..dim].to_vec() });
                    }
                }
                if self.order == 2 {
                    if let Some(fv_best) = f_best {
                        if cands.len() < CAND_CAP || cands.last().is_some_and(|&(w, _)| better(fv_best, w)) {
                            cands.push((fv_best, f_idx));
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
        let mut best: Option<BoundaryExtremum> = None;
        let mut all_cands: Vec<(f64, usize)> = Vec::new();
        for part in parts {
            if let Some(p) = part.best {
                if p.value.is_nan() {
                    return Err(Error::NonFinite("the expression is NaN on a boundary facet".into()));
                }
                if best.as_ref().is_none_or(|b| better(p.value, b.value)) {
                    best = Some(p);
                }
            }
            all_cands.extend(part.cands);
        }
        let nodal = best.ok_or_else(|| Error::invalid("the boundary has no facets to evaluate"))?;

        let mut interior: Option<BoundaryExtremum> = None;
        if self.order == 2 && !all_cands.is_empty() {
            all_cands.sort_by(|x, y| if max { y.0.total_cmp(&x.0) } else { x.0.total_cmp(&y.0) });
            all_cands.truncate(CAND_CAP);
            let mut loc = vec![C::new(0.0, 0.0); self.leaves.len() * nloc];
            let mut work = Vec::with_capacity(self.leaves.len());
            let mut sh = Vec::with_capacity(27);
            let mut dxi = Vec::with_capacity(27);
            let mut hp_sc = HpEvalScratch::default();

            for (_, f_idx) in all_cands {
                let face = &faces[f_idx];
                let c = face.cells[0];
                let ct = self.mesh.cell_type(c);
                let fv = &face.v[..face.ftype.nv()];
                let center = self.cell_center(c);
                let fdim = if face.ftype == FacetType::Edge2 { 1 } else { 2 };
                self.gather(c, &mut loc);
                let mut eval_uv = |uv: [f64; 2]| -> Option<(f64, [f64; 3])> {
                    let (x_q, _, n_hat) = eval_facet_jacobian_verts(&self.mesh, face.ftype, fv, &uv);
                    let normal = self.orient_normal(n_hat, &x_q, &center);
                    let cell_xi = facet_vertices_to_cell_ref(&self.mesh, c, fv, uv)?;
                    lagrange_shape_into(ct, self.space, &cell_xi, &mut sh, &mut dxi);
                    let v = if has_hp {
                        self.at_point_hp(tree, c, cell_xi, &loc, &sh, Some(&normal), None, &mut hp_sc, &mut work).re
                    } else {
                        self.at_point(tree, &loc, &sh, Some(&normal), &mut work).re
                    };
                    v.is_finite().then_some((v, x_q))
                };

                let mut cur: Option<(f64, [f64; 2], [f64; 3])> = None;
                for uv in facet_interior_seeds(face.ftype) {
                    if let Some((v, xq)) = eval_uv(uv) {
                        if cur.as_ref().is_none_or(|(bv, _, _)| better(v, *bv)) {
                            cur = Some((v, uv, xq));
                        }
                    }
                }
                let Some((mut cur_v, mut cur_uv, mut cur_xq)) = cur else { continue };

                let h = 1.0e-5;
                for _ in 0..8 {
                    let mut g = [0.0_f64; 2];
                    let mut hess = [[0.0_f64; 2]; 2];
                    for k in 0..fdim {
                        let mut uv_p = cur_uv;
                        let mut uv_m = cur_uv;
                        uv_p[k] += h;
                        uv_m[k] -= h;
                        let vp = clamp_facet_if_step(face.ftype, uv_p).and_then(|u| eval_uv(u).map(|x| x.0));
                        let vm = clamp_facet_if_step(face.ftype, uv_m).and_then(|u| eval_uv(u).map(|x| x.0));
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
                    if fdim == 2 {
                        let u_pp = clamp_facet_if_step(face.ftype, [cur_uv[0] + h, cur_uv[1] + h]);
                        let u_pm = clamp_facet_if_step(face.ftype, [cur_uv[0] + h, cur_uv[1] - h]);
                        let u_mp = clamp_facet_if_step(face.ftype, [cur_uv[0] - h, cur_uv[1] + h]);
                        let u_mm = clamp_facet_if_step(face.ftype, [cur_uv[0] - h, cur_uv[1] - h]);
                        if let (Some(fpp), Some(fpm), Some(fmp), Some(fmm)) = (
                            u_pp.and_then(|u| eval_uv(u).map(|x| x.0)),
                            u_pm.and_then(|u| eval_uv(u).map(|x| x.0)),
                            u_mp.and_then(|u| eval_uv(u).map(|x| x.0)),
                            u_mm.and_then(|u| eval_uv(u).map(|x| x.0)),
                        ) {
                            let mix = (fpp - fpm - fmp + fmm) / (4.0 * h * h);
                            hess[0][1] = mix;
                            hess[1][0] = mix;
                        }
                    }
                    let mut dirs: Vec<[f64; 2]> = Vec::with_capacity(2);
                    if fdim == 1 {
                        if hess[0][0].abs() > 1.0e-18 {
                            let s = -g[0] / hess[0][0];
                            if s.is_finite() && s.abs() <= 4.0 {
                                dirs.push([s, 0.0]);
                            }
                        }
                    } else {
                        let det = hess[0][0] * hess[1][1] - hess[0][1] * hess[1][0];
                        if det.is_finite() && det.abs() > 1.0e-18 {
                            let d0 = (-g[0] * hess[1][1] + g[1] * hess[0][1]) / det;
                            let d1 = (hess[0][0] * (-g[1]) - (-g[0]) * hess[1][0]) / det;
                            if d0 * d0 + d1 * d1 <= 16.0 {
                                dirs.push([d0, d1]);
                            }
                        }
                    }
                    let g_norm = g[0].hypot(g[1]);
                    if g_norm > 1.0e-18 {
                        let sign = if max { 1.0 } else { -1.0 };
                        dirs.push([sign * 0.25 * g[0] / g_norm, sign * 0.25 * g[1] / g_norm]);
                    }
                    let mut improved = false;
                    for dir in dirs {
                        let mut alpha = 1.0;
                        for _ in 0..8 {
                            let cand =
                                clamp_facet_uv(face.ftype, [cur_uv[0] + alpha * dir[0], cur_uv[1] + alpha * dir[1]]);
                            if let Some((cand_v, cand_xq)) = eval_uv(cand) {
                                if better(cand_v, cur_v) {
                                    cur_v = cand_v;
                                    cur_uv = cand;
                                    cur_xq = cand_xq;
                                    improved = true;
                                    break;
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

                let margin = 1.0e-11 * (1.0 + nodal.value.abs());
                let beats_nodal = if max { cur_v > nodal.value + margin } else { cur_v < nodal.value - margin };
                if beats_nodal && interior.as_ref().is_none_or(|b| better(cur_v, b.value)) {
                    interior =
                        Some(BoundaryExtremum { value: cur_v, cell: c, facet: f_idx, point: cur_xq[..dim].to_vec() });
                }
            }
        }

        Ok(BoundaryExtremumSearch { nodal, interior })
    }
}

fn facet_ref_nodes(ft: FacetType, order: usize) -> Vec<[f64; 2]> {
    match (ft, order >= 2) {
        (FacetType::Edge2, false) => vec![[-1.0, 0.0], [1.0, 0.0]],
        (FacetType::Edge2, true) => vec![[-1.0, 0.0], [1.0, 0.0], [0.0, 0.0]],
        (FacetType::Tri3, false) => vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]],
        (FacetType::Tri3, true) => vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5]],
        (FacetType::Quad4, false) => vec![[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]],
        (FacetType::Quad4, true) => vec![
            [-1.0, -1.0],
            [1.0, -1.0],
            [1.0, 1.0],
            [-1.0, 1.0],
            [0.0, -1.0],
            [1.0, 0.0],
            [0.0, 1.0],
            [-1.0, 0.0],
            [0.0, 0.0],
        ],
    }
}

fn facet_interior_seeds(ft: FacetType) -> Vec<[f64; 2]> {
    match ft {
        FacetType::Edge2 => (-3..=3).map(|k| [k as f64 * 0.25, 0.0]).collect(),
        FacetType::Tri3 => {
            let mut out = Vec::new();
            for i in 1..6 {
                for j in 1..(6 - i) {
                    out.push([i as f64 / 6.0, j as f64 / 6.0]);
                }
            }
            out
        }
        FacetType::Quad4 => {
            let mut out = Vec::new();
            for i in -2..=2 {
                for j in -2..=2 {
                    out.push([i as f64 * 0.4, j as f64 * 0.4]);
                }
            }
            out
        }
    }
}

fn clamp_facet_if_step(ft: FacetType, uv: [f64; 2]) -> Option<[f64; 2]> {
    let ok = match ft {
        FacetType::Edge2 => uv[0] >= -1.0 - 1e-12 && uv[0] <= 1.0 + 1e-12,
        FacetType::Tri3 => uv[0] >= -1e-12 && uv[1] >= -1e-12 && uv[0] + uv[1] <= 1.0 + 1e-12,
        FacetType::Quad4 => uv[0].abs() <= 1.0 + 1e-12 && uv[1].abs() <= 1.0 + 1e-12,
    };
    ok.then(|| clamp_facet_uv(ft, uv))
}

fn clamp_facet_uv(ft: FacetType, uv: [f64; 2]) -> [f64; 2] {
    match ft {
        FacetType::Edge2 => [uv[0].clamp(-1.0, 1.0), 0.0],
        FacetType::Tri3 => {
            let mut u = uv[0].max(0.0);
            let mut v = uv[1].max(0.0);
            let s = u + v;
            if s > 1.0 {
                u /= s;
                v /= s;
            }
            [u, v]
        }
        FacetType::Quad4 => [uv[0].clamp(-1.0, 1.0), uv[1].clamp(-1.0, 1.0)],
    }
}
