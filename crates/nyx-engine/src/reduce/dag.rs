// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Flattened DAG bytecode evaluator and deterministic chunk reductions.

use femcore::fieldexpr::{Fun, Op, Tree};
use femcore::linalg::csr::C;

pub(super) struct Region {
    pub(super) mask: Vec<bool>,
    pub(super) cells: usize,
}

pub(super) struct Sum {
    pub(super) re: f64,
    pub(super) im: f64,
    pub(super) measure: f64,
}

/// Per-cell domain index map for `by_region: true` single-pass reductions.
pub(super) struct DomainMap {
    pub(super) names: Vec<String>,
    pub(super) cells: Vec<usize>,
    pub(super) cell_dom: Vec<usize>,
}

/// Output of a single-pass batch integral over `trees`.
pub(super) struct BatchSum {
    pub(super) total: Vec<(f64, f64)>,
    pub(super) measure: f64,
    pub(super) region_totals: Vec<Vec<(f64, f64)>>,
    pub(super) region_measures: Vec<f64>,
}

/// Output of a single-pass batch confinement integral over `power_trees` and `regions`.
pub(super) struct ConfinementBatch {
    pub(super) total: Vec<f64>,
    pub(super) inside: Vec<Vec<f64>>,
}

/// Pre-borrowed leaf view avoiding per-cell `loc` buffer copies for `Cell` and `Const` leaves.
pub(super) enum FastLeaf<'a> {
    CellReal(&'a [f64]),
    CellComplex(&'a [f64], &'a [f64]),
    QuadReal(&'a [f64], &'a [usize]),
    QuadComplex(&'a [f64], &'a [f64], &'a [usize]),
    Const(&'a [f64]),
    Slow,
}

#[inline(always)]
pub(super) fn dot_n(n: &[f64], s: &[f64]) -> f64 {
    if n.len() == 6 && s.len() == 6 {
        let mut r = 0.0;
        r += n[0] * s[0];
        r += n[1] * s[1];
        r += n[2] * s[2];
        r += n[3] * s[3];
        r += n[4] * s[4];
        r += n[5] * s[5];
        r
    } else if n.len() == 10 && s.len() == 10 {
        let mut r = 0.0;
        for a in 0..10 {
            r += n[a] * s[a];
        }
        r
    } else {
        let mut r = 0.0;
        for a in 0..n.len() {
            r += n[a] * s[a];
        }
        r
    }
}

#[inline(always)]
pub(super) fn dot_n_complex(n: &[f64], sr: &[f64], si: &[f64]) -> C {
    if n.len() == 6 && sr.len() == 6 && si.len() == 6 {
        let (mut r, mut im_v) = (0.0, 0.0);
        r += n[0] * sr[0];
        im_v += n[0] * si[0];
        r += n[1] * sr[1];
        im_v += n[1] * si[1];
        r += n[2] * sr[2];
        im_v += n[2] * si[2];
        r += n[3] * sr[3];
        im_v += n[3] * si[3];
        r += n[4] * sr[4];
        im_v += n[4] * si[4];
        r += n[5] * sr[5];
        im_v += n[5] * si[5];
        C::new(r, im_v)
    } else if n.len() == 10 && sr.len() == 10 && si.len() == 10 {
        let (mut r, mut im_v) = (0.0, 0.0);
        for a in 0..10 {
            r += n[a] * sr[a];
            im_v += n[a] * si[a];
        }
        C::new(r, im_v)
    } else {
        let (mut r, mut im_v) = (0.0, 0.0);
        for a in 0..n.len() {
            r += n[a] * sr[a];
            im_v += n[a] * si[a];
        }
        C::new(r, im_v)
    }
}

/// Flattened, common-subexpression-deduplicated instruction step for batch tree evaluation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum FlatStep {
    Num(C),
    Add(usize, usize),
    Sub(usize, usize),
    Mul(usize, usize),
    Div(usize, usize),
    Neg(usize),
    Abs(usize),
    Abs2(usize),
    Re(usize),
    Im(usize),
    Conj(usize),
    Pow(usize, u32),
}

pub(super) struct FlatDag {
    pub(super) n_leaves: usize,
    pub(super) steps: Vec<FlatStep>,
    pub(super) roots: Vec<usize>,
}

impl FlatDag {
    pub(super) fn compile(trees: &[Tree], n_leaves: usize) -> Option<Self> {
        fn add_node(t: &Tree, n_leaves: usize, steps: &mut Vec<FlatStep>) -> Option<usize> {
            let step = match t {
                Tree::Leaf(i) => return Some(*i),
                Tree::Num(z) => FlatStep::Num(*z),
                Tree::Neg(a) => FlatStep::Neg(add_node(a, n_leaves, steps)?),
                Tree::Bin(Op::Add, a, b) => FlatStep::Add(add_node(a, n_leaves, steps)?, add_node(b, n_leaves, steps)?),
                Tree::Bin(Op::Sub, a, b) => FlatStep::Sub(add_node(a, n_leaves, steps)?, add_node(b, n_leaves, steps)?),
                Tree::Bin(Op::Mul, a, b) => FlatStep::Mul(add_node(a, n_leaves, steps)?, add_node(b, n_leaves, steps)?),
                Tree::Bin(Op::Div, a, b) => FlatStep::Div(add_node(a, n_leaves, steps)?, add_node(b, n_leaves, steps)?),
                Tree::Call(Fun::Abs, a) => FlatStep::Abs(add_node(a, n_leaves, steps)?),
                Tree::Call(Fun::Abs2, a) => FlatStep::Abs2(add_node(a, n_leaves, steps)?),
                Tree::Call(Fun::Re, a) => FlatStep::Re(add_node(a, n_leaves, steps)?),
                Tree::Call(Fun::Im, a) => FlatStep::Im(add_node(a, n_leaves, steps)?),
                Tree::Call(Fun::Conj, a) => FlatStep::Conj(add_node(a, n_leaves, steps)?),
                Tree::Pow(a, n) => FlatStep::Pow(add_node(a, n_leaves, steps)?, *n),
                _ => return None,
            };
            if let Some(pos) = steps.iter().position(|s| *s == step) {
                Some(n_leaves + pos)
            } else {
                steps.push(step);
                Some(n_leaves + steps.len() - 1)
            }
        }

        let mut steps = Vec::new();
        let mut roots = Vec::with_capacity(trees.len());
        for t in trees {
            roots.push(add_node(t, n_leaves, &mut steps)?);
        }
        Some(FlatDag { n_leaves, steps, roots })
    }

    #[inline]
    pub(super) fn reg_len(&self) -> usize {
        self.n_leaves + self.steps.len()
    }

    #[inline(always)]
    pub(super) fn eval_all(&self, reg: &mut [C]) {
        for (k, &step) in self.steps.iter().enumerate() {
            let v = match step {
                FlatStep::Num(z) => z,
                FlatStep::Neg(a) => {
                    let z = reg[a];
                    C::new(-z.re, -z.im)
                }
                FlatStep::Add(a, b) => {
                    let (x, y) = (reg[a], reg[b]);
                    C::new(x.re + y.re, x.im + y.im)
                }
                FlatStep::Sub(a, b) => {
                    let (x, y) = (reg[a], reg[b]);
                    C::new(x.re - y.re, x.im - y.im)
                }
                FlatStep::Mul(a, b) => {
                    let (x, y) = (reg[a], reg[b]);
                    C::new(x.re * y.re - x.im * y.im, x.re * y.im + x.im * y.re)
                }
                FlatStep::Div(a, b) => {
                    let (x, y) = (reg[a], reg[b]);
                    let d = y.re * y.re + y.im * y.im;
                    C::new((x.re * y.re + x.im * y.im) / d, (x.im * y.re - x.re * y.im) / d)
                }
                FlatStep::Abs(a) => {
                    let z = reg[a];
                    C::new((z.re * z.re + z.im * z.im).sqrt(), 0.0)
                }
                FlatStep::Abs2(a) => {
                    let z = reg[a];
                    C::new(z.re * z.re + z.im * z.im, 0.0)
                }
                FlatStep::Re(a) => C::new(reg[a].re, 0.0),
                FlatStep::Im(a) => C::new(reg[a].im, 0.0),
                FlatStep::Conj(a) => {
                    let z = reg[a];
                    C::new(z.re, -z.im)
                }
                FlatStep::Pow(a, n) => {
                    let z = reg[a];
                    let mut r = z;
                    for _ in 1..n {
                        r = C::new(r.re * z.re - r.im * z.im, r.re * z.im + r.im * z.re);
                    }
                    r
                }
            };
            reg[self.n_leaves + k] = v;
        }
    }
}
