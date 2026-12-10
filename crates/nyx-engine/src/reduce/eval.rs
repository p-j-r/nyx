// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Volume integration, boundary face integration, and node evaluation kernels on `MixedDiscretisation`.

use super::dag::{dot_n, dot_n_complex, BatchSum, ConfinementBatch, DomainMap, FastLeaf, FlatDag, Region, Sum};
use super::{cell_vol_simplex, interp, invalid, Face, Kind, Prep, SideSpec, BLOCK};
use femcore::fem::{facet_rule, facet_rule_degree, quad_rule, shape, RefElement};
use femcore::fem_mixed::{
    eval_facet_jacobian_verts, facet_rule_mixed, facet_vertices_to_cell_ref, lagrange_nloc, lagrange_ref_nodes,
    lagrange_shape_into, quad_rules_mixed_table, IsoparametricCell,
};
use femcore::fieldexpr::Tree;
use femcore::linalg::csr::C;
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::{cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, FacetType};
use nyx_physics::eme_basis::{EmeFieldBasis, EmeFieldEvaluator};
use nyx_physics::{Error, LabelResolver};
use rayon::prelude::*;

impl Prep {
    pub(super) fn eme_basis(&self) -> Option<&EmeFieldBasis> {
        self.leaves.iter().find_map(|l| {
            if matches!(l.kind, Kind::EmeBasis(_)) {
                l.res.extensions.as_ref().and_then(|e| e.eme_basis.as_ref())
            } else {
                None
            }
        })
    }

    pub(super) fn bbox(&self) -> ([f64; 3], [f64; 3]) {
        if self.mesh.n_cells() > 0 {
            return self.mesh.bbox();
        }
        self.eme_basis().and_then(EmeFieldBasis::bbox).unwrap_or_else(|| self.mesh.bbox())
    }

    pub(super) fn dim(&self) -> usize {
        if self.mesh.dim > 0 {
            self.mesh.dim
        } else if self.eme_basis().is_some() {
            3
        } else {
            self.mesh.dim
        }
    }

    pub(super) fn region(&self, region: Option<&str>) -> Result<Region, Error> {
        let n = self.mesh.n_cells();
        let Some(text) = region.filter(|r| !r.trim().is_empty()) else {
            return Ok(Region { mask: vec![true; n], cells: n });
        };
        let labels = self.model.domains(text)?;
        let mask: Vec<bool> = self.mesh.cell_labels.iter().map(|l| labels.contains(l)).collect();
        let cells = mask.iter().filter(|m| **m).count();
        if cells == 0 {
            return invalid(format!("the region '{text}' has no cells"));
        }
        Ok(Region { mask, cells })
    }

    /// Maps each cell in `region` to its domain index in `self.model.regions()`, optionally filtered by `region_filter`.
    pub(super) fn build_domain_map(&self, region: &Region, region_filter: Option<&str>) -> Result<DomainMap, Error> {
        use std::collections::HashMap;
        let allowed = match region_filter.filter(|r| !r.trim().is_empty()) {
            Some(text) => Some(self.model.domains(text)?),
            None => None,
        };
        let mut names: Vec<String> = Vec::new();
        let mut cells: Vec<usize> = Vec::new();
        let mut id_to_dom: HashMap<i32, usize> = HashMap::new();
        for (id, name) in self.model.regions() {
            if allowed.as_ref().is_some_and(|a| !a.contains(&id)) {
                continue;
            }
            let d_idx = match names.iter().position(|n| *n == name) {
                Some(i) => i,
                None => {
                    names.push(name);
                    cells.push(0);
                    names.len() - 1
                }
            };
            id_to_dom.insert(id, d_idx);
        }
        let n_cells = self.mesh.n_cells();
        let mut cell_dom = vec![usize::MAX; n_cells];
        for (c, dom_out) in cell_dom.iter_mut().enumerate().take(n_cells) {
            if !region.mask[c] {
                continue;
            }
            let lbl = self.mesh.cell_labels[c];
            let d_idx = match id_to_dom.get(&lbl) {
                Some(&d) => d,
                None => {
                    let d = names.len();
                    names.push(format!("domain {lbl}"));
                    cells.push(0);
                    id_to_dom.insert(lbl, d);
                    d
                }
            };
            *dom_out = d_idx;
            cells[d_idx] += 1;
        }
        Ok(DomainMap { names, cells, cell_dom })
    }

    /// Values of every leaf at active local nodes `0..cloc` of cell `c` (trailing padding `cloc..nloc` zeroed).
    pub(super) fn gather(&self, c: usize, loc: &mut [C]) {
        let nloc = self.nloc;
        let ct = self.mesh.cell_type(c);
        let cloc = lagrange_nloc(ct, self.space);
        let dofs = self.dof_map.as_ref().map(|dm| dm.cell_dofs(c));
        let need_coords = self.leaves.iter().any(|l| matches!(l.kind, Kind::Coord(_) | Kind::EmeBasis(_)));
        let coord_nodes: Option<Vec<[f64; 3]>> = need_coords.then(|| {
            let iso = IsoparametricCell::from_mesh(&self.mesh, c);
            let refs = lagrange_ref_nodes(ct, self.space);
            let (mut sn, mut sdn) = (Vec::with_capacity(27), Vec::with_capacity(27));
            let dim = self.mesh.dim;
            refs.iter()
                .map(|xi| {
                    let x = iso.eval_into(xi, &mut sn, &mut sdn).x;
                    femcore::section::wafer_point(&x[..dim], dim)
                })
                .collect()
        });
        let eme_eval = if self.leaves.iter().any(|l| matches!(l.kind, Kind::EmeBasis(_))) {
            self.eme_basis().and_then(|b| EmeFieldEvaluator::new(b).ok())
        } else {
            None
        };
        let eme_eh_nodes = eme_eval.as_ref().map(|ev| {
            coord_nodes.as_ref().expect("coord_nodes present").iter().map(|pt| ev.eval_eh(*pt)).collect::<Vec<_>>()
        });
        for (i, l) in self.leaves.iter().enumerate() {
            let out = &mut loc[i * nloc..(i + 1) * nloc];
            match &l.kind {
                Kind::Cell(k) => {
                    let f = &l.res.solutions[l.sol].cell_fields[*k];
                    let re = &f.re[c * nloc..c * nloc + cloc];
                    if f.im.is_empty() {
                        for a in 0..cloc {
                            out[a] = C::new(re[a], 0.0);
                        }
                    } else {
                        let im = &f.im[c * nloc..c * nloc + cloc];
                        for a in 0..cloc {
                            out[a] = C::new(re[a], im[a]);
                        }
                    }
                }
                Kind::Transferred { node_re, node_im, .. } => {
                    let re = &node_re[c * nloc..c * nloc + cloc];
                    if node_im.is_empty() {
                        for a in 0..cloc {
                            out[a] = C::new(re[a], 0.0);
                        }
                    } else {
                        let im = &node_im[c * nloc..c * nloc + cloc];
                        for a in 0..cloc {
                            out[a] = C::new(re[a], im[a]);
                        }
                    }
                }
                Kind::Dof(vals) => {
                    let cell_dofs = dofs.as_ref().expect("dof_map present for Kind::Dof");
                    for a in 0..cloc {
                        out[a] = C::new(vals[cell_dofs[a]], 0.0);
                    }
                }
                Kind::Coord(axis) => {
                    let pts = coord_nodes.as_ref().expect("coord_nodes present");
                    for a in 0..cloc {
                        out[a] = C::new(pts[a][*axis], 0.0);
                    }
                }
                Kind::Const(vals) => {
                    out[..cloc].fill(C::new(vals[c], 0.0));
                }
                Kind::EmeBasis(comp) => {
                    if let Some(ehs) = eme_eh_nodes.as_ref() {
                        for a in 0..cloc {
                            out[a] = match ehs[a] {
                                Some((e, h)) => comp.eval(e, h),
                                None => C::new(0.0, 0.0),
                            };
                        }
                    } else {
                        out[..cloc].fill(C::new(0.0, 0.0));
                    }
                }
                Kind::Normal(_) => out[..cloc].fill(C::new(0.0, 0.0)),
            }
            out[cloc..nloc].fill(C::new(0.0, 0.0));
        }
    }

    /// Evaluates every leaf at one point (`n.len() == cloc`): interpolant of active nodal values or cell constant.
    pub(super) fn at_point(
        &self,
        tree: &Tree,
        loc: &[C],
        n: &[f64],
        normal: Option<&[f64; 3]>,
        work: &mut Vec<C>,
    ) -> C {
        self.at_point_with_eme(tree, loc, n, normal, None, work)
    }

    pub(super) fn at_point_with_eme(
        &self,
        tree: &Tree,
        loc: &[C],
        n: &[f64],
        normal: Option<&[f64; 3]>,
        eme_eh: Option<([C; 3], [C; 3])>,
        work: &mut Vec<C>,
    ) -> C {
        work.clear();
        let cloc = n.len();
        for (i, l) in self.leaves.iter().enumerate() {
            let nodes = &loc[i * self.nloc..i * self.nloc + cloc];
            work.push(match &l.kind {
                Kind::Const(_) => nodes[0],
                Kind::Normal(a) => C::new(normal.map_or(f64::NAN, |v| v[*a]), 0.0),
                Kind::EmeBasis(comp) => match eme_eh {
                    Some((e, h)) => comp.eval(e, h),
                    None => interp(n, nodes),
                },
                _ => interp(n, nodes),
            });
        }
        tree.eval(work)
    }

    /// Like [`Prep::at_point`] at quadrature point `q` of cell `c`, reading transferred leaves at `quad_offsets[c] + q`.
    pub(super) fn at_quad_point(&self, tree: &Tree, c: usize, q: usize, loc: &[C], n: &[f64], work: &mut Vec<C>) -> C {
        work.clear();
        let cloc = n.len();
        for (i, l) in self.leaves.iter().enumerate() {
            work.push(match &l.kind {
                Kind::Const(_) => loc[i * self.nloc],
                Kind::Normal(_) => C::new(f64::NAN, 0.0),
                Kind::Transferred { quad_re, quad_im, quad_offsets, .. } => {
                    let idx = quad_offsets[c] + q;
                    C::new(quad_re[idx], if quad_im.is_empty() { 0.0 } else { quad_im[idx] })
                }
                _ => interp(n, &loc[i * self.nloc..i * self.nloc + cloc]),
            });
        }
        tree.eval(work)
    }

    pub(super) fn complex_flags(&self) -> Vec<bool> {
        self.leaves.iter().map(|l| l.complex).collect()
    }

    pub(super) fn has_transferred_leaf(&self) -> bool {
        self.leaves.iter().any(|l| matches!(l.kind, Kind::Transferred { .. }))
    }

    pub(super) fn vol_quad_degree(&self, trees: &[Tree], revolution: bool) -> usize {
        if self.mesh.dim != 2 || self.has_transferred_leaf() {
            return 4;
        }
        let extra = usize::from(revolution);
        let mut deg = 4usize;
        for t in trees {
            match super::extremum::expr_poly_degree(t, self).map(|d| d + extra) {
                Some(d) if d <= 4 => {}
                Some(d) if d <= 6 => deg = deg.max(6),
                Some(_) => return 8,
                None => {
                    if revolution {
                        return 8;
                    }
                }
            }
        }
        deg
    }

    pub(super) fn facet_quad_degree(&self, trees: &[Tree], revolution: bool) -> usize {
        if self.mesh.dim != 2 || self.has_transferred_leaf() {
            return 4;
        }
        let extra = usize::from(revolution);
        let mut max_d = 0usize;
        let mut non_poly_rev = false;
        for t in trees {
            match super::extremum::expr_poly_degree(t, self).map(|d| d + extra) {
                Some(d) => max_d = max_d.max(d),
                None => {
                    if revolution {
                        non_poly_rev = true;
                    }
                }
            }
        }
        if non_poly_rev || max_d > 8 {
            9
        } else if max_d > 6 {
            8
        } else if max_d > 4 {
            6
        } else {
            4
        }
    }

    /// Precomputes mixed shape function tables `[cell_type.code()][q][a]` for `self.space` at `degree`.
    fn mixed_quad_shapes(&self, degree: usize) -> ([femcore::fem_mixed::MixedQuadRule; 5], [Vec<Vec<f64>>; 5]) {
        let rules = quad_rules_mixed_table(degree);
        let mut sh = Vec::with_capacity(27);
        let mut dxi = Vec::with_capacity(27);
        let mut shape_table: [Vec<Vec<f64>>; 5] = [vec![], vec![], vec![], vec![], vec![]];
        for ct in [CellType::Tri, CellType::Quad, CellType::Tet, CellType::Prism, CellType::Hex] {
            let r = &rules[ct.code() as usize];
            let mut per_q = Vec::with_capacity(r.pts.len());
            for pt in &r.pts {
                lagrange_shape_into(ct, self.space, pt, &mut sh, &mut dxi);
                per_q.push(sh.clone());
            }
            shape_table[ct.code() as usize] = per_q;
        }
        (rules, shape_table)
    }

    /// `sum over the region of tree dV` (reproducing straight-simplex degree-4 quadrature bits identically when `deg <= 4`).
    pub(super) fn integrate(&self, tree: &Tree, region: &Region, revolution: bool) -> Result<Sum, Error> {
        self.reject_normal()?;
        let dim = self.mesh.dim;
        if revolution && dim != 2 {
            return invalid("`revolution` applies to a 2D (r, z) mesh");
        }
        femcore::par::threads();
        let qdeg = self.vol_quad_degree(std::slice::from_ref(tree), revolution);
        let el = RefElement::new(dim, self.order, qdeg);
        let quad = quad_rule(dim, qdeg);
        let (mixed_rules, mixed_shapes) = self.mixed_quad_shapes(qdeg);
        let nloc = self.nloc;
        let nb = self.mesh.n_cells().div_ceil(BLOCK);
        let block = |b: usize| -> Sum {
            let mut s = Sum { re: 0.0, im: 0.0, measure: 0.0 };
            let mut loc = vec![C::new(0.0, 0.0); self.leaves.len() * nloc];
            let mut work = Vec::with_capacity(self.leaves.len());
            let (mut sn, mut sdn) = (Vec::with_capacity(27), Vec::with_capacity(27));
            for (c, &in_reg) in
                region.mask.iter().enumerate().take(((b + 1) * BLOCK).min(self.mesh.n_cells())).skip(b * BLOCK)
            {
                if !in_reg {
                    continue;
                }
                self.gather(c, &mut loc);
                let ct = self.mesh.cell_type(c);
                let straight_simplex = matches!(ct, CellType::Tri | CellType::Tet) && !self.mesh.cell_is_curved(c);
                if straight_simplex {
                    let (mut cre, mut cim, mut cm) = (0.0, 0.0, 0.0);
                    let v = self.mesh.cell(c);
                    for q in 0..el.w.len() {
                        let mut f = self.at_quad_point(tree, c, q, &loc, &el.n[q], &mut work);
                        let mut w = el.w[q];
                        if revolution {
                            let mut r = 0.0;
                            for (k, &vk) in v.iter().enumerate() {
                                r += quad.lam[q][k] * self.mesh.point(vk as usize)[0];
                            }
                            let rho = 2.0 * std::f64::consts::PI * r;
                            f = C::new(f.re * rho, f.im * rho);
                            w *= rho;
                        }
                        cre += el.w[q] * f.re;
                        cim += el.w[q] * f.im;
                        cm += w;
                    }
                    let vol = cell_vol_simplex(&self.mesh, c);
                    s.re += vol * cre;
                    s.im += vol * cim;
                    s.measure += vol * cm;
                } else {
                    let rule = &mixed_rules[ct.code() as usize];
                    let shs = &mixed_shapes[ct.code() as usize];
                    let iso = IsoparametricCell::from_mesh(&self.mesh, c);
                    for (q, pt) in rule.pts.iter().enumerate() {
                        let ev = iso.eval_into(pt, &mut sn, &mut sdn);
                        let w_phys = rule.w[q] * ev.det.abs();
                        let rho = if revolution { 2.0 * std::f64::consts::PI * ev.x[0] } else { 1.0 };
                        let mut f = self.at_quad_point(tree, c, q, &loc, &shs[q], &mut work);
                        if revolution {
                            f = C::new(f.re * rho, f.im * rho);
                        }
                        s.re += w_phys * f.re;
                        s.im += w_phys * f.im;
                        s.measure += w_phys * rho;
                    }
                }
            }
            s
        };
        let parts: Vec<Sum> = (0..nb).into_par_iter().map(block).collect();
        let mut t = Sum { re: 0.0, im: 0.0, measure: 0.0 };
        for p in parts {
            t.re += p.re;
            t.im += p.im;
            t.measure += p.measure;
        }
        if !(t.re.is_finite() && t.im.is_finite()) {
            return Err(Error::NonFinite(
                "the integral is not finite (a division by zero, or a field with NaN)".into(),
            ));
        }
        Ok(t)
    }

    pub(super) fn fast_leaves(&self) -> (Vec<FastLeaf<'_>>, bool) {
        let mut has_slow = false;
        let v = self
            .leaves
            .iter()
            .map(|l| match &l.kind {
                Kind::Cell(k) => {
                    let f = &l.res.solutions[l.sol].cell_fields[*k];
                    if f.im.is_empty() {
                        FastLeaf::CellReal(&f.re)
                    } else {
                        FastLeaf::CellComplex(&f.re, &f.im)
                    }
                }
                Kind::Const(vals) => FastLeaf::Const(vals),
                Kind::Transferred { quad_re, quad_im, quad_offsets, .. } => {
                    if quad_im.is_empty() {
                        FastLeaf::QuadReal(quad_re, quad_offsets)
                    } else {
                        FastLeaf::QuadComplex(quad_re, quad_im, quad_offsets)
                    }
                }
                _ => {
                    has_slow = true;
                    FastLeaf::Slow
                }
            })
            .collect();
        (v, has_slow)
    }

    #[inline]
    pub(super) fn set_const_leaves(fast: &[FastLeaf<'_>], c: usize, work: &mut [C]) {
        for (i, fl) in fast.iter().enumerate() {
            if let FastLeaf::Const(vals) = fl {
                work[i] = C::new(vals[c], 0.0);
            }
        }
    }

    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    pub(super) fn interp_fast_leaves(
        &self,
        fast: &[FastLeaf<'_>],
        c: usize,
        q: usize,
        n: &[f64],
        loc: &[C],
        normal: Option<&[f64; 3]>,
        work: &mut [C],
    ) {
        let nloc = self.nloc;
        let cloc = n.len();
        let base = c * nloc;
        for (i, fl) in fast.iter().enumerate() {
            match fl {
                FastLeaf::CellReal(re) => {
                    work[i] = C::new(dot_n(n, &re[base..base + cloc]), 0.0);
                }
                FastLeaf::CellComplex(re, im) => {
                    work[i] = dot_n_complex(n, &re[base..base + cloc], &im[base..base + cloc]);
                }
                FastLeaf::QuadReal(re, offs) => {
                    work[i] = C::new(re[offs[c] + q], 0.0);
                }
                FastLeaf::QuadComplex(re, im, offs) => {
                    let idx = offs[c] + q;
                    work[i] = C::new(re[idx], im[idx]);
                }
                FastLeaf::Const(_) => {}
                FastLeaf::Slow => {
                    work[i] = match &self.leaves[i].kind {
                        Kind::Normal(a) => C::new(normal.map_or(f64::NAN, |v| v[*a]), 0.0),
                        _ => interp(n, &loc[i * nloc..i * nloc + cloc]),
                    };
                }
            }
        }
    }

    /// Single-pass bit-exact batch volume integral over all `trees` and optional `dom_map` (`by_region`).
    pub(super) fn integrate_batch(
        &self,
        trees: &[Tree],
        region: &Region,
        dom_map: Option<&DomainMap>,
        revolution: bool,
    ) -> Result<BatchSum, Error> {
        self.reject_normal()?;
        let dim = self.mesh.dim;
        if revolution && dim != 2 {
            return invalid("`revolution` applies to a 2D (r, z) mesh");
        }
        let nthreads = femcore::par::threads();
        let qdeg = self.vol_quad_degree(trees, revolution);
        let el = RefElement::new(dim, self.order, qdeg);
        let quad = quad_rule(dim, qdeg);
        let (mixed_rules, mixed_shapes) = self.mixed_quad_shapes(qdeg);
        let nloc = self.nloc;
        let n_trees = trees.len();
        let n_doms = dom_map.map_or(0, |m| m.names.len());
        let nb = self.mesh.n_cells().div_ceil(BLOCK);
        let (fast_leaves, has_slow) = self.fast_leaves();
        let dag = FlatDag::compile(trees, self.leaves.len());
        let work_len = dag.as_ref().map_or(self.leaves.len(), FlatDag::reg_len);
        let block = |b: usize| -> BatchSum {
            let mut total = vec![(0.0, 0.0); n_trees];
            let mut measure = 0.0;
            let mut region_totals = vec![vec![(0.0, 0.0); n_trees]; n_doms];
            let mut region_measures = vec![0.0; n_doms];
            let mut loc = if has_slow { vec![C::new(0.0, 0.0); self.leaves.len() * nloc] } else { vec![] };
            let mut work = vec![C::new(0.0, 0.0); work_len];
            let mut cell_acc = vec![(0.0, 0.0); n_trees];
            let (mut sn, mut sdn) = (Vec::with_capacity(27), Vec::with_capacity(27));
            for (c, &in_reg) in
                region.mask.iter().enumerate().take(((b + 1) * BLOCK).min(self.mesh.n_cells())).skip(b * BLOCK)
            {
                if !in_reg {
                    continue;
                }
                if has_slow {
                    self.gather(c, &mut loc);
                }
                Self::set_const_leaves(&fast_leaves, c, &mut work);
                cell_acc.fill((0.0, 0.0));
                let mut cm = 0.0;
                let ct = self.mesh.cell_type(c);
                let straight_simplex = matches!(ct, CellType::Tri | CellType::Tet) && !self.mesh.cell_is_curved(c);
                let vol = if straight_simplex {
                    let v = self.mesh.cell(c);
                    for q in 0..el.w.len() {
                        let n = &el.n[q];
                        self.interp_fast_leaves(&fast_leaves, c, q, n, &loc, None, &mut work);
                        let mut w = el.w[q];
                        let rho = if revolution {
                            let mut r = 0.0;
                            for (k, &vk) in v.iter().enumerate() {
                                r += quad.lam[q][k] * self.mesh.point(vk as usize)[0];
                            }
                            let rho = 2.0 * std::f64::consts::PI * r;
                            w *= rho;
                            rho
                        } else {
                            1.0
                        };
                        let wq = el.w[q];
                        cm += w;
                        if let Some(d) = &dag {
                            d.eval_all(&mut work);
                            if revolution {
                                for (t, &root) in d.roots.iter().enumerate() {
                                    let f = work[root];
                                    cell_acc[t].0 += wq * (f.re * rho);
                                    cell_acc[t].1 += wq * (f.im * rho);
                                }
                            } else {
                                for (t, &root) in d.roots.iter().enumerate() {
                                    let f = work[root];
                                    cell_acc[t].0 += wq * f.re;
                                    cell_acc[t].1 += wq * f.im;
                                }
                            }
                        } else {
                            for (t, tree) in trees.iter().enumerate() {
                                let mut f = tree.eval(&work);
                                if revolution {
                                    f = C::new(f.re * rho, f.im * rho);
                                }
                                cell_acc[t].0 += wq * f.re;
                                cell_acc[t].1 += wq * f.im;
                            }
                        }
                    }
                    cell_vol_simplex(&self.mesh, c)
                } else {
                    let rule = &mixed_rules[ct.code() as usize];
                    let shs = &mixed_shapes[ct.code() as usize];
                    let iso = IsoparametricCell::from_mesh(&self.mesh, c);
                    for (q, pt) in rule.pts.iter().enumerate() {
                        self.interp_fast_leaves(&fast_leaves, c, q, &shs[q], &loc, None, &mut work);
                        let ev = iso.eval_into(pt, &mut sn, &mut sdn);
                        let w_phys = rule.w[q] * ev.det.abs();
                        let rho = if revolution { 2.0 * std::f64::consts::PI * ev.x[0] } else { 1.0 };
                        cm += w_phys * rho;
                        if let Some(d) = &dag {
                            d.eval_all(&mut work);
                            for (t, &root) in d.roots.iter().enumerate() {
                                let f = work[root];
                                cell_acc[t].0 += w_phys * (f.re * rho);
                                cell_acc[t].1 += w_phys * (f.im * rho);
                            }
                        } else {
                            for (t, tree) in trees.iter().enumerate() {
                                let f = tree.eval(&work);
                                cell_acc[t].0 += w_phys * (f.re * rho);
                                cell_acc[t].1 += w_phys * (f.im * rho);
                            }
                        }
                    }
                    1.0
                };
                let dm = vol * cm;
                measure += dm;
                if let Some(dm_map) = dom_map {
                    let d = dm_map.cell_dom[c];
                    region_measures[d] += dm;
                    let rt = &mut region_totals[d];
                    for t in 0..n_trees {
                        let dv0 = vol * cell_acc[t].0;
                        let dv1 = vol * cell_acc[t].1;
                        total[t].0 += dv0;
                        total[t].1 += dv1;
                        rt[t].0 += dv0;
                        rt[t].1 += dv1;
                    }
                } else {
                    for t in 0..n_trees {
                        total[t].0 += vol * cell_acc[t].0;
                        total[t].1 += vol * cell_acc[t].1;
                    }
                }
            }
            BatchSum { total, measure, region_totals, region_measures }
        };
        let parts: Vec<BatchSum> = if nthreads <= 1 || nb <= 1 {
            (0..nb).map(block).collect()
        } else {
            (0..nb).into_par_iter().map(block).collect()
        };
        let mut out = BatchSum {
            total: vec![(0.0, 0.0); n_trees],
            measure: 0.0,
            region_totals: vec![vec![(0.0, 0.0); n_trees]; n_doms],
            region_measures: vec![0.0; n_doms],
        };
        for p in parts {
            out.measure += p.measure;
            for t in 0..n_trees {
                out.total[t].0 += p.total[t].0;
                out.total[t].1 += p.total[t].1;
            }
            for d in 0..n_doms {
                out.region_measures[d] += p.region_measures[d];
                for t in 0..n_trees {
                    out.region_totals[d][t].0 += p.region_totals[d][t].0;
                    out.region_totals[d][t].1 += p.region_totals[d][t].1;
                }
            }
        }
        if out.total.iter().any(|(re, im)| !(re.is_finite() && im.is_finite()))
            || out.region_totals.iter().flatten().any(|(re, im)| !(re.is_finite() && im.is_finite()))
        {
            return Err(Error::NonFinite(
                "the integral is not finite (a division by zero, or a field with NaN)".into(),
            ));
        }
        Ok(out)
    }

    /// Single-pass bit-exact confinement integral across all cells and target regions.
    pub(super) fn confinement_batch(
        &self,
        power_trees: &[Tree],
        regions: &[Region],
        revolution: bool,
    ) -> Result<ConfinementBatch, Error> {
        self.reject_normal()?;
        let dim = self.mesh.dim;
        if revolution && dim != 2 {
            return invalid("`revolution` applies to a 2D (r, z) mesh");
        }
        let nthreads = femcore::par::threads();
        let qdeg = self.vol_quad_degree(power_trees, revolution);
        let el = RefElement::new(dim, self.order, qdeg);
        let quad = quad_rule(dim, qdeg);
        let (mixed_rules, mixed_shapes) = self.mixed_quad_shapes(qdeg);
        let nloc = self.nloc;
        let n_sols = power_trees.len();
        let n_regs = regions.len();
        let nb = self.mesh.n_cells().div_ceil(BLOCK);
        let (fast_leaves, has_slow) = self.fast_leaves();
        let dag = FlatDag::compile(power_trees, self.leaves.len());
        let work_len = dag.as_ref().map_or(self.leaves.len(), FlatDag::reg_len);
        let block = |b: usize| -> ConfinementBatch {
            let mut total = vec![0.0; n_sols];
            let mut inside = vec![vec![0.0; n_sols]; n_regs];
            let mut loc = if has_slow { vec![C::new(0.0, 0.0); self.leaves.len() * nloc] } else { vec![] };
            let mut work = vec![C::new(0.0, 0.0); work_len];
            let mut cell_acc = vec![0.0; n_sols];
            let (mut sn, mut sdn) = (Vec::with_capacity(27), Vec::with_capacity(27));
            for c in b * BLOCK..((b + 1) * BLOCK).min(self.mesh.n_cells()) {
                if has_slow {
                    self.gather(c, &mut loc);
                }
                Self::set_const_leaves(&fast_leaves, c, &mut work);
                cell_acc.fill(0.0);
                let ct = self.mesh.cell_type(c);
                let straight_simplex = matches!(ct, CellType::Tri | CellType::Tet) && !self.mesh.cell_is_curved(c);
                let vol = if straight_simplex {
                    let v = self.mesh.cell(c);
                    for q in 0..el.w.len() {
                        let n = &el.n[q];
                        self.interp_fast_leaves(&fast_leaves, c, q, n, &loc, None, &mut work);
                        let rho = if revolution {
                            let mut r = 0.0;
                            for (k, &vk) in v.iter().enumerate() {
                                r += quad.lam[q][k] * self.mesh.point(vk as usize)[0];
                            }
                            2.0 * std::f64::consts::PI * r
                        } else {
                            1.0
                        };
                        let wq = el.w[q];
                        if let Some(d) = &dag {
                            d.eval_all(&mut work);
                            if revolution {
                                for (s, &root) in d.roots.iter().enumerate() {
                                    let f = work[root];
                                    cell_acc[s] += wq * (f.re * rho);
                                }
                            } else {
                                for (s, &root) in d.roots.iter().enumerate() {
                                    let f = work[root];
                                    cell_acc[s] += wq * f.re;
                                }
                            }
                        } else {
                            for (s, tree) in power_trees.iter().enumerate() {
                                let mut f = tree.eval(&work);
                                if revolution {
                                    f = C::new(f.re * rho, f.im * rho);
                                }
                                cell_acc[s] += wq * f.re;
                            }
                        }
                    }
                    cell_vol_simplex(&self.mesh, c)
                } else {
                    let rule = &mixed_rules[ct.code() as usize];
                    let shs = &mixed_shapes[ct.code() as usize];
                    let iso = IsoparametricCell::from_mesh(&self.mesh, c);
                    for (q, pt) in rule.pts.iter().enumerate() {
                        self.interp_fast_leaves(&fast_leaves, c, q, &shs[q], &loc, None, &mut work);
                        let ev = iso.eval_into(pt, &mut sn, &mut sdn);
                        let w_phys = rule.w[q] * ev.det.abs();
                        let rho = if revolution { 2.0 * std::f64::consts::PI * ev.x[0] } else { 1.0 };
                        if let Some(d) = &dag {
                            d.eval_all(&mut work);
                            for (s, &root) in d.roots.iter().enumerate() {
                                let f = work[root];
                                cell_acc[s] += w_phys * (f.re * rho);
                            }
                        } else {
                            for (s, tree) in power_trees.iter().enumerate() {
                                let f = tree.eval(&work);
                                cell_acc[s] += w_phys * (f.re * rho);
                            }
                        }
                    }
                    1.0
                };
                for s in 0..n_sols {
                    total[s] += vol * cell_acc[s];
                }
                for (r, reg) in regions.iter().enumerate() {
                    if reg.mask[c] {
                        let br = &mut inside[r];
                        for s in 0..n_sols {
                            br[s] += vol * cell_acc[s];
                        }
                    }
                }
            }
            ConfinementBatch { total, inside }
        };
        let parts: Vec<ConfinementBatch> = if nthreads <= 1 || nb <= 1 {
            (0..nb).map(block).collect()
        } else {
            (0..nb).into_par_iter().map(block).collect()
        };
        let mut out = ConfinementBatch { total: vec![0.0; n_sols], inside: vec![vec![0.0; n_sols]; n_regs] };
        for p in parts {
            for s in 0..n_sols {
                out.total[s] += p.total[s];
            }
            for r in 0..n_regs {
                for s in 0..n_sols {
                    out.inside[r][s] += p.inside[r][s];
                }
            }
        }
        if out.total.iter().any(|x| !x.is_finite()) || out.inside.iter().flatten().any(|x| !x.is_finite()) {
            return Err(Error::NonFinite(
                "the integral is not finite (a division by zero, or a field with NaN)".into(),
            ));
        }
        Ok(out)
    }

    /// A leaf that is the normal of a boundary has no meaning in a volume integral, an extremum or a probe.
    pub(super) fn reject_normal(&self) -> Result<(), Error> {
        if self.leaves.iter().any(|l| matches!(l.kind, Kind::Normal(_))) {
            return invalid(
                "`nx`, `ny` and `nz` are the normal of a boundary: they exist in `integrate` with `boundary`",
            );
        }
        Ok(())
    }

    pub(super) fn cell_center(&self, c: usize) -> [f64; 3] {
        let vs = self.mesh.cell(c);
        let mut center = [0.0; 3];
        for &v in vs {
            let p = self.mesh.point3(v as usize);
            center[0] += p[0];
            center[1] += p[1];
            center[2] += p[2];
        }
        let inv = 1.0 / (vs.len() as f64);
        [center[0] * inv, center[1] * inv, center[2] * inv]
    }

    /// Faces of a boundary or `a|b` interface on `MixedDiscretisation` (supporting `Edge2`, `Tri3`, and cyclic `Quad4`).
    pub(super) fn boundary_faces(
        &self,
        labels: &[i32],
        side: Option<&SideSpec>,
        name: &str,
    ) -> Result<Vec<Face>, Error> {
        use std::collections::HashMap;
        let dim = self.mesh.dim;
        let key = |v: &[u32]| -> [u32; 4] {
            let mut k = [u32::MAX; 4];
            k[..v.len()].copy_from_slice(v);
            k[..v.len()].sort_unstable();
            k
        };
        let has_facets = self.mesh.facet_labels.iter().any(|l| labels.contains(l));
        let pair: Option<(Vec<i32>, Vec<i32>)> = match name.split_once('|') {
            Some((a, b)) if !has_facets && !b.contains('|') => {
                match (self.model.domains(a.trim()), self.model.domains(b.trim())) {
                    (Ok(a), Ok(b)) if !a.is_empty() && !b.is_empty() => Some((a, b)),
                    _ => None,
                }
            }
            _ => None,
        };
        let mut faces: Vec<Face> = vec![];
        let mut index: HashMap<[u32; 4], usize> = HashMap::new();
        if pair.is_none() {
            let chosen: Vec<usize> = self
                .mesh
                .facet_labels
                .iter()
                .enumerate()
                .filter_map(|(f, l)| labels.contains(l).then_some(f))
                .collect();
            if chosen.is_empty() {
                return invalid(format!(
                    "the boundary '{name}' has no facets in the mesh of this result: an outer boundary, or an interface `a|b` between two regions, can be integrated over"
                ));
            }
            for f in chosen {
                let v = self.mesh.facet(f);
                let ftype = self.mesh.facet_type(f);
                let mut vs = [0u32; 4];
                vs[..v.len()].copy_from_slice(v);
                if index.insert(key(v), faces.len()).is_none() {
                    faces.push(Face { ftype, v: vs, cells: vec![] });
                }
            }
        }
        let mut push_candidate = |ftype: FacetType, fv: &[u32], c: usize| {
            let k = key(fv);
            match index.get(&k) {
                Some(&i) => faces[i].cells.push(c),
                None if pair.is_some() => {
                    let mut vs = [0u32; 4];
                    vs[..fv.len()].copy_from_slice(fv);
                    index.insert(k, faces.len());
                    faces.push(Face { ftype, v: vs, cells: vec![c] });
                }
                None => {}
            }
        };
        for c in 0..self.mesh.n_cells() {
            let ct = self.mesh.cell_type(c);
            let vs = self.mesh.cell(c);
            if dim == 2 {
                for &(a, b) in cell_local_edges(ct) {
                    push_candidate(FacetType::Edge2, &[vs[a], vs[b]], c);
                }
            } else {
                for lf in cell_local_tri_faces(ct) {
                    push_candidate(FacetType::Tri3, &[vs[lf[0]], vs[lf[1]], vs[lf[2]]], c);
                }
                for lf in cell_local_quad_faces(ct) {
                    push_candidate(FacetType::Quad4, &[vs[lf[0]], vs[lf[1]], vs[lf[2]], vs[lf[3]]], c);
                }
            }
        }
        if let Some((a, b)) = &pair {
            let label = |c: usize| self.mesh.cell_labels[c];
            faces.retain(|f| match f.cells.as_slice() {
                [c, d] => {
                    (a.contains(&label(*c)) && b.contains(&label(*d)))
                        || (b.contains(&label(*c)) && a.contains(&label(*d)))
                }
                _ => false,
            });
            if faces.is_empty() {
                return invalid(format!("the regions of '{name}' do not touch in the mesh of this result"));
            }
        }
        let regions = self.model.regions();
        let domain =
            |l: i32| regions.iter().find(|(id, _)| *id == l).map_or_else(|| format!("domain {l}"), |(_, n)| n.clone());
        let mut out = Vec::with_capacity(faces.len());
        for f in faces {
            let near = || -> String {
                f.cells.iter().map(|c| domain(self.mesh.cell_labels[*c])).collect::<Vec<_>>().join(" and ")
            };
            let picked = match side {
                None if f.cells.len() == 1 => f.cells[0],
                None => {
                    return invalid(format!(
                        "the boundary '{name}' is an interface between {}: the fields and the materials differ across it, so give `side`, the region to read them in (the normal points out of it)",
                        near()
                    ))
                }
                Some(SideSpec::Axis(ax, pos)) => {
                    let want_sign = if *pos { -1.0 } else { 1.0 };
                    let pick: Vec<usize> = f
                        .cells
                        .iter()
                        .copied()
                        .filter(|&c| self.face_geometry(&f, c).1[*ax] * want_sign > 1e-6)
                        .collect();
                    match pick.as_slice() {
                        [one, ..] => *one,
                        [] => {
                            return invalid(format!(
                                "the boundary '{name}' has no adjacent cell on the `{}{}` side",
                                if *pos { "+" } else { "-" },
                                ["x", "y", "z"][*ax]
                            ))
                        }
                    }
                }
                Some(SideSpec::Domains(s)) => {
                    let pick: Vec<usize> = f
                        .cells
                        .iter()
                        .copied()
                        .filter(|&c| s.contains(&self.mesh.cell_labels[c]))
                        .collect();
                    match pick.as_slice() {
                        [one] => *one,
                        [] => {
                            return invalid(format!(
                                "the boundary '{name}' has a face next to {} only, not to the `side` region you gave",
                                near()
                            ))
                        }
                        [a, b] if self.mesh.cell_labels[*a] == self.mesh.cell_labels[*b] => {
                            if self.face_geometry(&f, *a).1[2] >= 0.0 {
                                *a
                            } else {
                                *b
                            }
                        }
                        _ => {
                            return invalid(format!(
                                "the boundary '{name}' has a face with {} both in `side`: name the region on one side only",
                                near()
                            ))
                        }
                    }
                }
            };
            out.push(Face { ftype: f.ftype, v: f.v, cells: vec![picked] });
        }
        Ok(out)
    }

    /// Face measure and unit outward normal in wafer axes pointing out of `cell`.
    pub(super) fn face_geometry(&self, face: &Face, cell: usize) -> (f64, [f64; 3]) {
        let dim = self.mesh.dim;
        let center = self.cell_center(cell);
        match face.ftype {
            FacetType::Edge2 => {
                let p0 = self.mesh.point3(face.v[0] as usize);
                let p1 = self.mesh.point3(face.v[1] as usize);
                let n = [p1[1] - p0[1], -(p1[0] - p0[0]), 0.0];
                let len = n[0].hypot(n[1]);
                let toward = n[0] * (center[0] - p0[0]) + n[1] * (center[1] - p0[1]);
                let s = if toward > 0.0 { -1.0 } else { 1.0 } / len;
                let m = [n[0] * s, n[1] * s, 0.0];
                (len, femcore::section::wafer_point(&m[..2], 2))
            }
            FacetType::Tri3 => {
                let p0 = self.mesh.point3(face.v[0] as usize);
                let p1 = self.mesh.point3(face.v[1] as usize);
                let p2 = self.mesh.point3(face.v[2] as usize);
                let a = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
                let b = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
                let n = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
                let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
                let toward = n[0] * (center[0] - p0[0]) + n[1] * (center[1] - p0[1]) + n[2] * (center[2] - p0[2]);
                let s = if toward > 0.0 { -1.0 } else { 1.0 } / len;
                let m = [n[0] * s, n[1] * s, n[2] * s];
                (0.5 * len, femcore::section::wafer_point(&m[..dim], dim))
            }
            FacetType::Quad4 => {
                let fv = &face.v[..4];
                let rule = facet_rule_mixed(FacetType::Quad4, 4);
                let mut area = 0.0;
                let (x0, _, mut n_hat) = eval_facet_jacobian_verts(&self.mesh, FacetType::Quad4, fv, &[0.0, 0.0]);
                for (q, uv) in rule.pts.iter().enumerate() {
                    let (_, ds, _) = eval_facet_jacobian_verts(&self.mesh, FacetType::Quad4, fv, uv);
                    area += rule.w[q] * ds;
                }
                let toward =
                    n_hat[0] * (center[0] - x0[0]) + n_hat[1] * (center[1] - x0[1]) + n_hat[2] * (center[2] - x0[2]);
                if toward > 0.0 {
                    n_hat = [-n_hat[0], -n_hat[1], -n_hat[2]];
                }
                (area, femcore::section::wafer_point(&n_hat[..dim], dim))
            }
        }
    }

    /// Evaluates boundary quadrature normal oriented out of `cell` at `x_q`.
    pub(super) fn orient_normal(&self, mut n_hat: [f64; 3], x_q: &[f64; 3], center: &[f64; 3]) -> [f64; 3] {
        let dim = self.mesh.dim;
        let toward: f64 = (0..dim).map(|k| n_hat[k] * (center[k] - x_q[k])).sum();
        if toward > 0.0 {
            for nk in n_hat.iter_mut().take(dim) {
                *nk = -*nk;
            }
        }
        femcore::section::wafer_point(&n_hat[..dim], dim)
    }

    /// `sum over the faces of tree dS` (supports `Edge2`, `Tri3`, and `Quad4`, straight or curved).
    pub(super) fn integrate_boundary(&self, tree: &Tree, faces: &[Face], revolution: bool) -> Result<Sum, Error> {
        let dim = self.mesh.dim;
        if revolution && dim != 2 {
            return invalid("`revolution` applies to a 2D (r, z) mesh");
        }
        femcore::par::threads();
        let qdeg = self.facet_quad_degree(std::slice::from_ref(tree), revolution);
        let simp_rule = if qdeg <= 4 { facet_rule(dim - 1) } else { facet_rule_degree(dim - 1, qdeg) };
        let mixed_facet_rules = [
            facet_rule_mixed(FacetType::Edge2, qdeg),
            facet_rule_mixed(FacetType::Tri3, 4),
            facet_rule_mixed(FacetType::Quad4, 4),
        ];
        let nloc = self.nloc;
        let nb = faces.len().div_ceil(BLOCK);
        let block = |b: usize| -> Sum {
            let mut s = Sum { re: 0.0, im: 0.0, measure: 0.0 };
            let mut loc = vec![C::new(0.0, 0.0); self.leaves.len() * nloc];
            let mut work = Vec::with_capacity(self.leaves.len());
            let mut lam = vec![0.0; dim + 1];
            let (mut sh, mut dxi) = (Vec::with_capacity(27), Vec::with_capacity(27));
            for face in &faces[b * BLOCK..((b + 1) * BLOCK).min(faces.len())] {
                let c = face.cells[0];
                self.gather(c, &mut loc);
                let ct = self.mesh.cell_type(c);
                let straight_simplex = matches!(ct, CellType::Tri | CellType::Tet)
                    && matches!(face.ftype, FacetType::Edge2 | FacetType::Tri3)
                    && !self.mesh.cell_is_curved(c);
                if straight_simplex {
                    let (measure, normal) = self.face_geometry(face, c);
                    let fv = &face.v[..dim];
                    let v = self.mesh.cell(c);
                    let (mut cre, mut cim, mut cm) = (0.0, 0.0, 0.0);
                    for (q, lf) in simp_rule.lam.iter().enumerate() {
                        lam.fill(0.0);
                        for (j, &vj) in fv.iter().enumerate() {
                            let at = v.iter().position(|&x| x == vj).expect("a face vertex is a vertex of its cell");
                            lam[at] = lf[j];
                        }
                        let (n, _) = shape(&lam, self.order);
                        let mut g = self.at_point(tree, &loc, &n, Some(&normal), &mut work);
                        let mut w = simp_rule.w[q];
                        if revolution {
                            let r: f64 =
                                fv.iter().enumerate().map(|(j, &vj)| lf[j] * self.mesh.point(vj as usize)[0]).sum();
                            let rho = 2.0 * std::f64::consts::PI * r;
                            g = C::new(g.re * rho, g.im * rho);
                            w *= rho;
                        }
                        cre += simp_rule.w[q] * g.re;
                        cim += simp_rule.w[q] * g.im;
                        cm += w;
                    }
                    s.re += measure * cre;
                    s.im += measure * cim;
                    s.measure += measure * cm;
                } else {
                    let fidx = match face.ftype {
                        FacetType::Edge2 => 0,
                        FacetType::Tri3 => 1,
                        FacetType::Quad4 => 2,
                    };
                    let rule = &mixed_facet_rules[fidx];
                    let fv = &face.v[..face.ftype.nv()];
                    let center = self.cell_center(c);
                    for (q, &uv) in rule.pts.iter().enumerate() {
                        let (x_q, ds, n_hat) = eval_facet_jacobian_verts(&self.mesh, face.ftype, fv, &uv);
                        let normal = self.orient_normal(n_hat, &x_q, &center);
                        let cell_xi = facet_vertices_to_cell_ref(&self.mesh, c, fv, uv)
                            .expect("face vertices must be vertices of adjacent cell");
                        lagrange_shape_into(ct, self.space, &cell_xi, &mut sh, &mut dxi);
                        let w_phys = rule.w[q] * ds;
                        let rho = if revolution { 2.0 * std::f64::consts::PI * x_q[0] } else { 1.0 };
                        let mut g = self.at_point(tree, &loc, &sh, Some(&normal), &mut work);
                        if revolution {
                            g = C::new(g.re * rho, g.im * rho);
                        }
                        s.re += w_phys * g.re;
                        s.im += w_phys * g.im;
                        s.measure += w_phys * rho;
                    }
                }
            }
            s
        };
        let parts: Vec<Sum> = (0..nb).into_par_iter().map(block).collect();
        let mut t = Sum { re: 0.0, im: 0.0, measure: 0.0 };
        for p in parts {
            t.re += p.re;
            t.im += p.im;
            t.measure += p.measure;
        }
        if !(t.re.is_finite() && t.im.is_finite()) {
            return Err(Error::NonFinite(
                "the integral is not finite (a division by zero, or a field with NaN)".into(),
            ));
        }
        Ok(t)
    }

    /// Single-pass bit-exact batch boundary integral over all `trees` across `faces` in `BLOCK = 2048` face chunks.
    pub(super) fn integrate_boundary_batch(
        &self,
        trees: &[Tree],
        faces: &[Face],
        revolution: bool,
    ) -> Result<BatchSum, Error> {
        let dim = self.mesh.dim;
        if revolution && dim != 2 {
            return invalid("`revolution` applies to a 2D (r, z) mesh");
        }
        femcore::par::threads();
        let qdeg = self.facet_quad_degree(trees, revolution);
        let simp_rule = if qdeg <= 4 { facet_rule(dim - 1) } else { facet_rule_degree(dim - 1, qdeg) };
        let mixed_facet_rules = [
            facet_rule_mixed(FacetType::Edge2, qdeg),
            facet_rule_mixed(FacetType::Tri3, 4),
            facet_rule_mixed(FacetType::Quad4, 4),
        ];
        let nloc = self.nloc;
        let n_trees = trees.len();
        let nb = faces.len().div_ceil(BLOCK);
        let block = |b: usize| -> BatchSum {
            let mut total = vec![(0.0, 0.0); n_trees];
            let mut measure = 0.0;
            let mut loc = vec![C::new(0.0, 0.0); self.leaves.len() * nloc];
            let mut work = vec![C::new(0.0, 0.0); self.leaves.len()];
            let mut lam = vec![0.0; dim + 1];
            let (mut sh, mut dxi) = (Vec::with_capacity(27), Vec::with_capacity(27));
            let mut face_acc = vec![(0.0, 0.0); n_trees];
            for face in &faces[b * BLOCK..((b + 1) * BLOCK).min(faces.len())] {
                let c = face.cells[0];
                self.gather(c, &mut loc);
                let ct = self.mesh.cell_type(c);
                let straight_simplex = matches!(ct, CellType::Tri | CellType::Tet)
                    && matches!(face.ftype, FacetType::Edge2 | FacetType::Tri3)
                    && !self.mesh.cell_is_curved(c);
                face_acc.fill((0.0, 0.0));
                if straight_simplex {
                    let (f_measure, normal) = self.face_geometry(face, c);
                    let fv = &face.v[..dim];
                    let v = self.mesh.cell(c);
                    let mut cm = 0.0;
                    for (q, lf) in simp_rule.lam.iter().enumerate() {
                        lam.fill(0.0);
                        for (j, &vj) in fv.iter().enumerate() {
                            let at = v.iter().position(|&x| x == vj).expect("a face vertex is a vertex of its cell");
                            lam[at] = lf[j];
                        }
                        let (n, _) = shape(&lam, self.order);
                        let cloc = n.len();
                        for (i, l) in self.leaves.iter().enumerate() {
                            let nodes = &loc[i * nloc..i * nloc + cloc];
                            work[i] = match &l.kind {
                                Kind::Const(_) => nodes[0],
                                Kind::Normal(a) => C::new(normal[*a], 0.0),
                                _ => interp(&n, nodes),
                            };
                        }
                        let mut w = simp_rule.w[q];
                        let rho = if revolution {
                            let r: f64 =
                                fv.iter().enumerate().map(|(j, &vj)| lf[j] * self.mesh.point(vj as usize)[0]).sum();
                            let rho = 2.0 * std::f64::consts::PI * r;
                            w *= rho;
                            rho
                        } else {
                            1.0
                        };
                        let wq = simp_rule.w[q];
                        cm += w;
                        for (t, tree) in trees.iter().enumerate() {
                            let mut g = tree.eval(&work);
                            if revolution {
                                g = C::new(g.re * rho, g.im * rho);
                            }
                            face_acc[t].0 += wq * g.re;
                            face_acc[t].1 += wq * g.im;
                        }
                    }
                    measure += f_measure * cm;
                    for t in 0..n_trees {
                        total[t].0 += f_measure * face_acc[t].0;
                        total[t].1 += f_measure * face_acc[t].1;
                    }
                } else {
                    let fidx = match face.ftype {
                        FacetType::Edge2 => 0,
                        FacetType::Tri3 => 1,
                        FacetType::Quad4 => 2,
                    };
                    let rule = &mixed_facet_rules[fidx];
                    let fv = &face.v[..face.ftype.nv()];
                    let center = self.cell_center(c);
                    for (q, &uv) in rule.pts.iter().enumerate() {
                        let (x_q, ds, n_hat) = eval_facet_jacobian_verts(&self.mesh, face.ftype, fv, &uv);
                        let normal = self.orient_normal(n_hat, &x_q, &center);
                        let cell_xi = facet_vertices_to_cell_ref(&self.mesh, c, fv, uv)
                            .expect("face vertices must be vertices of adjacent cell");
                        lagrange_shape_into(ct, self.space, &cell_xi, &mut sh, &mut dxi);
                        let cloc = sh.len();
                        for (i, l) in self.leaves.iter().enumerate() {
                            let nodes = &loc[i * nloc..i * nloc + cloc];
                            work[i] = match &l.kind {
                                Kind::Const(_) => nodes[0],
                                Kind::Normal(a) => C::new(normal[*a], 0.0),
                                _ => interp(&sh, nodes),
                            };
                        }
                        let w_phys = rule.w[q] * ds;
                        let rho = if revolution { 2.0 * std::f64::consts::PI * x_q[0] } else { 1.0 };
                        measure += w_phys * rho;
                        for (t, tree) in trees.iter().enumerate() {
                            let mut g = tree.eval(&work);
                            if revolution {
                                g = C::new(g.re * rho, g.im * rho);
                            }
                            face_acc[t].0 += w_phys * g.re;
                            face_acc[t].1 += w_phys * g.im;
                        }
                    }
                    for t in 0..n_trees {
                        total[t].0 += face_acc[t].0;
                        total[t].1 += face_acc[t].1;
                    }
                }
            }
            BatchSum { total, measure, region_totals: vec![], region_measures: vec![] }
        };
        let parts: Vec<BatchSum> = (0..nb).into_par_iter().map(block).collect();
        let mut out =
            BatchSum { total: vec![(0.0, 0.0); n_trees], measure: 0.0, region_totals: vec![], region_measures: vec![] };
        for p in parts {
            out.measure += p.measure;
            for t in 0..n_trees {
                out.total[t].0 += p.total[t].0;
                out.total[t].1 += p.total[t].1;
            }
        }
        if out.total.iter().any(|(re, im)| !(re.is_finite() && im.is_finite())) {
            return Err(Error::NonFinite(
                "the integral is not finite (a division by zero, or a field with NaN)".into(),
            ));
        }
        Ok(out)
    }

    /// Physical coordinates of active local node `a` (`0..cloc`) of cell `c`.
    pub(super) fn node_point(&self, c: usize, a: usize) -> Vec<f64> {
        let dim = self.mesh.dim;
        let ct = self.mesh.cell_type(c);
        let refs = lagrange_ref_nodes(ct, self.space);
        assert!(a < refs.len(), "local node {a} out of range for {ct:?} ({})", refs.len());
        IsoparametricCell::from_mesh(&self.mesh, c).eval(&refs[a]).x[..dim].to_vec()
    }
}
