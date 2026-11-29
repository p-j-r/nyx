// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Volume integration, boundary face integration, and node evaluation kernels.

use super::dag::{dot_n, dot_n_complex, BatchSum, ConfinementBatch, DomainMap, FastLeaf, FlatDag, Region, Sum};
use super::{cell_vol, interp, invalid, Face, Kind, Prep, SideSpec, BLOCK};
use femcore::fem::{facet_rule, facets_with, geometry, quad_rule, shape, RefElement};
use femcore::fieldexpr::Tree;
use femcore::linalg::csr::C;
use nyx_physics::{Error, LabelResolver};
use rayon::prelude::*;

impl Prep {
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

    /// The values of every leaf at the nodes of cell `c`: `loc[i * nloc + a]`.
    pub(super) fn gather(&self, c: usize, dofs: &mut Vec<usize>, loc: &mut [C]) {
        let nloc = self.nloc;
        let need_dofs = self.leaves.iter().any(|l| matches!(l.kind, Kind::Dof(_)));
        if need_dofs {
            self.mesh.cell_dofs(c, self.order, dofs);
        }
        for (i, l) in self.leaves.iter().enumerate() {
            let out = &mut loc[i * nloc..(i + 1) * nloc];
            match &l.kind {
                Kind::Cell(k) => {
                    let f = &l.res.solutions[l.sol].cell_fields[*k];
                    let re = &f.re[c * nloc..(c + 1) * nloc];
                    if f.im.is_empty() {
                        for a in 0..nloc {
                            out[a] = C::new(re[a], 0.0);
                        }
                    } else {
                        let im = &f.im[c * nloc..(c + 1) * nloc];
                        for a in 0..nloc {
                            out[a] = C::new(re[a], im[a]);
                        }
                    }
                }
                Kind::Transferred { node_re, node_im, .. } => {
                    let re = &node_re[c * nloc..(c + 1) * nloc];
                    if node_im.is_empty() {
                        for a in 0..nloc {
                            out[a] = C::new(re[a], 0.0);
                        }
                    } else {
                        let im = &node_im[c * nloc..(c + 1) * nloc];
                        for a in 0..nloc {
                            out[a] = C::new(re[a], im[a]);
                        }
                    }
                }
                Kind::Dof(vals) => {
                    for a in 0..nloc {
                        out[a] = C::new(vals[dofs[a]], 0.0);
                    }
                }
                Kind::Coord(axis) => {
                    for (a, o) in out.iter_mut().enumerate() {
                        *o = C::new(self.node_xyz(c, a)[*axis], 0.0);
                    }
                }
                Kind::Const(vals) => {
                    for o in out.iter_mut() {
                        *o = C::new(vals[c], 0.0);
                    }
                }
                Kind::Normal(_) => out.fill(C::new(0.0, 0.0)),
            }
        }
    }

    /// The value of every leaf at one point of the cell: the interpolant of its nodal values, or the cell's own value for a constant one.
    pub(super) fn at_point(
        &self,
        tree: &Tree,
        loc: &[C],
        n: &[f64],
        normal: Option<&[f64; 3]>,
        work: &mut Vec<C>,
    ) -> C {
        work.clear();
        for (i, l) in self.leaves.iter().enumerate() {
            let nodes = &loc[i * self.nloc..(i + 1) * self.nloc];
            work.push(match &l.kind {
                Kind::Const(_) => nodes[0],
                Kind::Normal(a) => C::new(normal.map_or(f64::NAN, |v| v[*a]), 0.0),
                _ => interp(n, nodes),
            });
        }
        tree.eval(work)
    }

    /// Like [`Prep::at_point`] at quadrature point `q` of cell `c` (`nq` points per cell): reads transferred leaves directly at `(c, q)`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn at_quad_point(
        &self,
        tree: &Tree,
        c: usize,
        q: usize,
        nq: usize,
        loc: &[C],
        n: &[f64],
        work: &mut Vec<C>,
    ) -> C {
        work.clear();
        for (i, l) in self.leaves.iter().enumerate() {
            work.push(match &l.kind {
                Kind::Const(_) => loc[i * self.nloc],
                Kind::Normal(_) => C::new(f64::NAN, 0.0),
                Kind::Transferred { quad_re, quad_im, .. } => {
                    let idx = c * nq + q;
                    C::new(quad_re[idx], if quad_im.is_empty() { 0.0 } else { quad_im[idx] })
                }
                _ => interp(n, &loc[i * self.nloc..(i + 1) * self.nloc]),
            });
        }
        tree.eval(work)
    }

    /// The wafer coordinates `(x, y, z)` of local node `a` of cell `c` (the corners, then the edge midpoints of a P2 cell).
    pub(super) fn node_xyz(&self, c: usize, a: usize) -> [f64; 3] {
        let dim = self.mesh.dim;
        let v = self.mesh.cell(c);
        let mut p = [0.0; 3];
        if a <= dim {
            p[..dim].copy_from_slice(self.mesh.point(v[a] as usize));
        } else {
            let mut k = dim + 1;
            'find: for i in 0..=dim {
                for j in i + 1..=dim {
                    if k == a {
                        let (q, r) = (self.mesh.point(v[i] as usize), self.mesh.point(v[j] as usize));
                        for d in 0..dim {
                            p[d] = 0.5 * (q[d] + r[d]);
                        }
                        break 'find;
                    }
                    k += 1;
                }
            }
        }
        femcore::section::wafer_point(&p[..dim], dim)
    }

    pub(super) fn complex_flags(&self) -> Vec<bool> {
        self.leaves.iter().map(|l| l.complex).collect()
    }

    /// `sum over the region of tree dV` (see the module comment for the rule and the order of the sums).
    pub(super) fn integrate(&self, tree: &Tree, region: &Region, revolution: bool) -> Result<Sum, Error> {
        self.reject_normal()?;
        let dim = self.mesh.dim;
        if revolution && dim != 2 {
            return invalid("`revolution` applies to a 2D (r, z) mesh");
        }
        femcore::par::threads();
        let el = RefElement::new(dim, self.order, 4);
        let quad = quad_rule(dim, 4);
        let geo = geometry(&self.mesh);
        let nq = el.w.len();
        let nloc = self.nloc;
        let nb = self.mesh.n_cells().div_ceil(BLOCK);
        let block = |b: usize| -> Sum {
            let mut s = Sum { re: 0.0, im: 0.0, measure: 0.0 };
            let mut loc = vec![C::new(0.0, 0.0); self.leaves.len() * nloc];
            let mut dofs = vec![];
            let mut work = Vec::with_capacity(self.leaves.len());
            for c in b * BLOCK..((b + 1) * BLOCK).min(self.mesh.n_cells()) {
                if !region.mask[c] {
                    continue;
                }
                self.gather(c, &mut dofs, &mut loc);
                let (mut cre, mut cim, mut cm) = (0.0, 0.0, 0.0);
                let v = self.mesh.cell(c);
                for q in 0..nq {
                    let mut f = self.at_quad_point(tree, c, q, nq, &loc, &el.n[q], &mut work);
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
                s.re += geo.vol[c] * cre;
                s.im += geo.vol[c] * cim;
                s.measure += geo.vol[c] * cm;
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

    pub(super) fn fast_leaves(&self, nq: usize) -> (Vec<FastLeaf<'_>>, bool) {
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
                Kind::Transferred { quad_re, quad_im, .. } => {
                    if quad_im.is_empty() {
                        FastLeaf::QuadReal(quad_re, nq)
                    } else {
                        FastLeaf::QuadComplex(quad_re, quad_im, nq)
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
        let base = c * nloc;
        for (i, fl) in fast.iter().enumerate() {
            match fl {
                FastLeaf::CellReal(re) => {
                    work[i] = C::new(dot_n(n, &re[base..base + nloc]), 0.0);
                }
                FastLeaf::CellComplex(re, im) => {
                    work[i] = dot_n_complex(n, &re[base..base + nloc], &im[base..base + nloc]);
                }
                FastLeaf::QuadReal(re, nq) => {
                    work[i] = C::new(re[c * *nq + q], 0.0);
                }
                FastLeaf::QuadComplex(re, im, nq) => {
                    let idx = c * *nq + q;
                    work[i] = C::new(re[idx], im[idx]);
                }
                FastLeaf::Const(_) => {}
                FastLeaf::Slow => {
                    work[i] = match &self.leaves[i].kind {
                        Kind::Normal(a) => C::new(normal.map_or(f64::NAN, |v| v[*a]), 0.0),
                        _ => interp(n, &loc[i * nloc..(i + 1) * nloc]),
                    };
                }
            }
        }
    }

    /// Single-pass bit-exact batch volume integral over all `trees` and optional `dom_map` (`by_region`).
    /// Preserves the exact `BLOCK = 2048` summation order and `geo.vol[c] * cre` grouping so every result matches standalone
    /// `integrate` bit-for-bit (`to_bits()`) across any thread count.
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
        let el = RefElement::new(dim, self.order, 4);
        let quad = quad_rule(dim, 4);
        let nq = el.w.len();
        let nloc = self.nloc;
        let n_trees = trees.len();
        let n_doms = dom_map.map_or(0, |m| m.names.len());
        let nb = self.mesh.n_cells().div_ceil(BLOCK);
        let (fast_leaves, has_slow) = self.fast_leaves(nq);
        let dag = FlatDag::compile(trees, self.leaves.len());
        let work_len = dag.as_ref().map_or(self.leaves.len(), FlatDag::reg_len);
        let block = |b: usize| -> BatchSum {
            let mut total = vec![(0.0, 0.0); n_trees];
            let mut measure = 0.0;
            let mut region_totals = vec![vec![(0.0, 0.0); n_trees]; n_doms];
            let mut region_measures = vec![0.0; n_doms];
            let mut loc = if has_slow { vec![C::new(0.0, 0.0); self.leaves.len() * nloc] } else { vec![] };
            let mut dofs = vec![];
            let mut work = vec![C::new(0.0, 0.0); work_len];
            let mut cell_acc = vec![(0.0, 0.0); n_trees];
            for c in b * BLOCK..((b + 1) * BLOCK).min(self.mesh.n_cells()) {
                if !region.mask[c] {
                    continue;
                }
                if has_slow {
                    self.gather(c, &mut dofs, &mut loc);
                }
                Self::set_const_leaves(&fast_leaves, c, &mut work);
                cell_acc.fill((0.0, 0.0));
                let mut cm = 0.0;
                let v = self.mesh.cell(c);
                for q in 0..nq {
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
                let vol = cell_vol(&self.mesh, c);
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

    /// Single-pass bit-exact confinement integral: accumulates `total` over all cells and `inside[r]` over each target region `r`
    /// in ONE `BLOCK = 2048` pass with exact `to_bits()` parity to standalone `integrate`.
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
        let el = RefElement::new(dim, self.order, 4);
        let quad = quad_rule(dim, 4);
        let nq = el.w.len();
        let nloc = self.nloc;
        let n_sols = power_trees.len();
        let n_regs = regions.len();
        let nb = self.mesh.n_cells().div_ceil(BLOCK);
        let (fast_leaves, has_slow) = self.fast_leaves(nq);
        let dag = FlatDag::compile(power_trees, self.leaves.len());
        let work_len = dag.as_ref().map_or(self.leaves.len(), FlatDag::reg_len);
        let block = |b: usize| -> ConfinementBatch {
            let mut total = vec![0.0; n_sols];
            let mut inside = vec![vec![0.0; n_sols]; n_regs];
            let mut loc = if has_slow { vec![C::new(0.0, 0.0); self.leaves.len() * nloc] } else { vec![] };
            let mut dofs = vec![];
            let mut work = vec![C::new(0.0, 0.0); work_len];
            let mut cell_acc = vec![0.0; n_sols];
            for c in b * BLOCK..((b + 1) * BLOCK).min(self.mesh.n_cells()) {
                if has_slow {
                    self.gather(c, &mut dofs, &mut loc);
                }
                Self::set_const_leaves(&fast_leaves, c, &mut work);
                cell_acc.fill(0.0);
                let v = self.mesh.cell(c);
                for q in 0..nq {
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
                let vol = cell_vol(&self.mesh, c);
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
    /// The faces of a boundary, each read in one cell. `labels` are the boundary numbers of the name; the facets of the solver mesh that carry
    /// them are the outer boundaries. An interface between two regions (`"oxide|silicon"`) has no facets in the solver mesh, so when the name
    /// carries none and reads `a|b` with `a` and `b` regions, the faces are those shared by a cell of `a` and a cell of `b`, which is what the
    /// geometry names `a|b`. A face with one cell is read there. A face with two cells is read in the one whose domain is in `side`; with no
    /// `side`, or with both cells in it, that is an error, because the fields and the materials are not continuous across an interface.
    pub(super) fn boundary_faces(
        &self,
        labels: &[i32],
        side: Option<&SideSpec>,
        name: &str,
    ) -> Result<Vec<Face>, Error> {
        use std::collections::HashMap;
        let dim = self.mesh.dim;
        let key = |v: &[u32]| -> [u32; 3] {
            let mut k = [u32::MAX; 3];
            k[..v.len()].copy_from_slice(v);
            k[..v.len()].sort_unstable();
            k
        };
        let pair: Option<(Vec<i32>, Vec<i32>)> = match name.split_once('|') {
            Some((a, b)) if facets_with(&self.mesh, labels).next().is_none() && !b.contains('|') => {
                match (self.model.domains(a.trim()), self.model.domains(b.trim())) {
                    (Ok(a), Ok(b)) if !a.is_empty() && !b.is_empty() => Some((a, b)),
                    _ => None,
                }
            }
            _ => None,
        };
        // every face of the cells that may belong to the boundary, with the cells next to it, in the order the faces are first met
        let mut faces: Vec<Face> = vec![];
        let mut index: HashMap<[u32; 3], usize> = HashMap::new();
        if pair.is_none() {
            let chosen: Vec<usize> = facets_with(&self.mesh, labels).collect();
            if chosen.is_empty() {
                return invalid(format!(
                    "the boundary '{name}' has no facets in the mesh of this result: an outer boundary, or an interface `a|b` between two regions, can be integrated over"
                ));
            }
            for f in chosen {
                let v = self.mesh.facet(f);
                let mut vs = [0u32; 3];
                vs[..dim].copy_from_slice(v);
                if index.insert(key(v), faces.len()).is_none() {
                    faces.push(Face { v: vs, cells: vec![] });
                }
            }
        }
        let mut face = [0u32; 3];
        for c in 0..self.mesh.n_cells() {
            let v = self.mesh.cell(c);
            for m in 0..=dim {
                let mut n = 0;
                for (a, &va) in v.iter().enumerate() {
                    if a != m {
                        face[n] = va;
                        n += 1;
                    }
                }
                let k = key(&face[..dim]);
                match index.get(&k) {
                    Some(&i) => faces[i].cells.push((c, m)),
                    None if pair.is_some() => {
                        index.insert(k, faces.len());
                        faces.push(Face { v: face, cells: vec![(c, m)] });
                    }
                    None => {}
                }
            }
        }
        if let Some((a, b)) = &pair {
            let label = |c: usize| self.mesh.cell_labels[c];
            faces.retain(|f| match f.cells.as_slice() {
                [(c, _), (d, _)] => {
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
                f.cells.iter().map(|(c, _)| domain(self.mesh.cell_labels[*c])).collect::<Vec<_>>().join(" and ")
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
                    // A cell on the +ax side of the facet has its outward normal across the facet pointing in -ax (n[ax] < 0).
                    let want_sign = if *pos { -1.0 } else { 1.0 };
                    let pick: Vec<(usize, usize)> = f
                        .cells
                        .iter()
                        .copied()
                        .filter(|&(c, opp)| self.face_geometry(&f.v, c, opp).1[*ax] * want_sign > 1e-6)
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
                    let pick: Vec<(usize, usize)> = f
                        .cells
                        .iter()
                        .copied()
                        .filter(|(c, _)| s.contains(&self.mesh.cell_labels[*c]))
                        .collect();
                    match pick.as_slice() {
                        [one] => *one,
                        [] => {
                            return invalid(format!(
                                "the boundary '{name}' has a face next to {} only, not to the `side` region you gave",
                                near()
                            ))
                        }
                        [a, b] if self.mesh.cell_labels[a.0] == self.mesh.cell_labels[b.0] => {
                            // Sheet embedded inside a single homogeneous region (rb == ra): pick the -z cell (outward normal +z)
                            if self.face_geometry(&f.v, a.0, a.1).1[2] >= 0.0 {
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
            out.push(Face { v: f.v, cells: vec![picked] });
        }
        Ok(out)
    }

    /// The measure of a face (an edge's length in 2D, a triangle's area in 3D) and its unit normal in wafer axes, pointing out of the cell
    /// whose vertex `opposite` (local number) is not on the face.
    pub(super) fn face_geometry(&self, v: &[u32; 3], cell: usize, opposite: usize) -> (f64, [f64; 3]) {
        let dim = self.mesh.dim;
        let p0 = self.mesh.point(v[0] as usize);
        let n = if dim == 2 {
            let p1 = self.mesh.point(v[1] as usize);
            [p1[1] - p0[1], -(p1[0] - p0[0]), 0.0]
        } else {
            let (p1, p2) = (self.mesh.point(v[1] as usize), self.mesh.point(v[2] as usize));
            let a = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
            let b = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
            [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
        };
        let len = n[..dim].iter().map(|x| x * x).sum::<f64>().sqrt();
        let far = self.mesh.point(self.mesh.cell(cell)[opposite] as usize);
        let toward: f64 = (0..dim).map(|k| n[k] * (far[k] - p0[k])).sum();
        let s = if toward > 0.0 { -1.0 } else { 1.0 } / len;
        let m = [n[0] * s, n[1] * s, n[2] * s];
        let measure = if dim == 2 { len } else { 0.5 * len };
        (measure, femcore::section::wafer_point(&m[..dim], dim))
    }

    /// `sum over the faces of tree dS` (module comment, "Boundary integrals"): the facet rule at points mapped into the barycentric
    /// coordinates of the cell each face is read in; blocks of `BLOCK` faces in face order, so the bits do not depend on the threads.
    pub(super) fn integrate_boundary(&self, tree: &Tree, faces: &[Face], revolution: bool) -> Result<Sum, Error> {
        let dim = self.mesh.dim;
        if revolution && dim != 2 {
            return invalid("`revolution` applies to a 2D (r, z) mesh");
        }
        femcore::par::threads();
        let rule = facet_rule(dim - 1);
        let nloc = self.nloc;
        let nb = faces.len().div_ceil(BLOCK);
        let block = |b: usize| -> Sum {
            let mut s = Sum { re: 0.0, im: 0.0, measure: 0.0 };
            let mut loc = vec![C::new(0.0, 0.0); self.leaves.len() * nloc];
            let mut dofs = vec![];
            let mut work = Vec::with_capacity(self.leaves.len());
            let mut lam = vec![0.0; dim + 1];
            for face in &faces[b * BLOCK..((b + 1) * BLOCK).min(faces.len())] {
                let (c, opposite) = face.cells[0];
                self.gather(c, &mut dofs, &mut loc);
                let (measure, normal) = self.face_geometry(&face.v, c, opposite);
                let fv = &face.v[..dim];
                let v = self.mesh.cell(c);
                let (mut cre, mut cim, mut cm) = (0.0, 0.0, 0.0);
                for (q, lf) in rule.lam.iter().enumerate() {
                    lam.fill(0.0);
                    for (j, &vj) in fv.iter().enumerate() {
                        let at = v.iter().position(|&x| x == vj).expect("a face vertex is a vertex of its cell");
                        lam[at] = lf[j];
                    }
                    let (n, _) = shape(&lam, self.order);
                    let mut g = self.at_point(tree, &loc, &n, Some(&normal), &mut work);
                    let mut w = rule.w[q];
                    if revolution {
                        let r: f64 =
                            fv.iter().enumerate().map(|(j, &vj)| lf[j] * self.mesh.point(vj as usize)[0]).sum();
                        let rho = 2.0 * std::f64::consts::PI * r;
                        g = C::new(g.re * rho, g.im * rho);
                        w *= rho;
                    }
                    cre += rule.w[q] * g.re;
                    cim += rule.w[q] * g.im;
                    cm += w;
                }
                s.re += measure * cre;
                s.im += measure * cim;
                s.measure += measure * cm;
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
        let rule = facet_rule(dim - 1);
        let nloc = self.nloc;
        let n_trees = trees.len();
        let nb = faces.len().div_ceil(BLOCK);
        let block = |b: usize| -> BatchSum {
            let mut total = vec![(0.0, 0.0); n_trees];
            let mut measure = 0.0;
            let mut loc = vec![C::new(0.0, 0.0); self.leaves.len() * nloc];
            let mut dofs = vec![];
            let mut work = vec![C::new(0.0, 0.0); self.leaves.len()];
            let mut lam = vec![0.0; dim + 1];
            let mut face_acc = vec![(0.0, 0.0); n_trees];
            for face in &faces[b * BLOCK..((b + 1) * BLOCK).min(faces.len())] {
                let (c, opposite) = face.cells[0];
                self.gather(c, &mut dofs, &mut loc);
                let (f_measure, normal) = self.face_geometry(&face.v, c, opposite);
                let fv = &face.v[..dim];
                let v = self.mesh.cell(c);
                face_acc.fill((0.0, 0.0));
                let mut cm = 0.0;
                for (q, lf) in rule.lam.iter().enumerate() {
                    lam.fill(0.0);
                    for (j, &vj) in fv.iter().enumerate() {
                        let at = v.iter().position(|&x| x == vj).expect("a face vertex is a vertex of its cell");
                        lam[at] = lf[j];
                    }
                    let (n, _) = shape(&lam, self.order);
                    for (i, l) in self.leaves.iter().enumerate() {
                        let nodes = &loc[i * nloc..(i + 1) * nloc];
                        work[i] = match &l.kind {
                            Kind::Const(_) => nodes[0],
                            Kind::Normal(a) => C::new(normal[*a], 0.0),
                            _ => interp(&n, nodes),
                        };
                    }
                    let mut w = rule.w[q];
                    let rho = if revolution {
                        let r: f64 =
                            fv.iter().enumerate().map(|(j, &vj)| lf[j] * self.mesh.point(vj as usize)[0]).sum();
                        let rho = 2.0 * std::f64::consts::PI * r;
                        w *= rho;
                        rho
                    } else {
                        1.0
                    };
                    let wq = rule.w[q];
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

    /// The coordinates of local node `a` of cell `c`.
    pub(super) fn node_point(&self, c: usize, a: usize) -> Vec<f64> {
        let dim = self.mesh.dim;
        let v = self.mesh.cell(c);
        if a <= dim {
            return self.mesh.point(v[a] as usize).to_vec();
        }
        let mut k = dim + 1;
        for i in 0..=dim {
            for j in i + 1..=dim {
                if k == a {
                    let (p, q) = (self.mesh.point(v[i] as usize), self.mesh.point(v[j] as usize));
                    return (0..dim).map(|d| 0.5 * (p[d] + q[d])).collect();
                }
                k += 1;
            }
        }
        unreachable!("local node {a} of a cell with {} nodes", self.nloc)
    }
}
