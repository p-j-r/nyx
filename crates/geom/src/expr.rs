// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! Parameter expressions: a number or a small safe formula over named parameters. The grammar mirrors nyx `femcore::expr`
//! (numbers, `+ - * / ^ **`, relational `< <= > >= == !=`, boolean `&& || !`, conditionals `if(cond, a, b)`, parentheses,
//! the functions `sin cos tan exp log ln log10 sqrt abs sinh cosh tanh atan atan2 asin acos hypot floor ceil min max step`,
//! and the constants `pi e`) with parameter names in place of `x y z`. Nothing in an expression can run code.
//!
//! Parsed ASTs are cached in a thread-safe deterministic `BTreeMap` cache (`OnceLock<RwLock<BTreeMap<...>>>`) so repeated
//! evaluations and parameter sweeps do not re-tokenize or re-parse expression strings. Forward-mode automatic differentiation
//! is provided via [`Dual`], [`eval_text_dual`], and [`Env::eval_dual`].

use crate::error::{GeomError, GeomResult};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::ops::{Add, Div, Mul, Neg, Sub};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, OnceLock, RwLock};

/// A number or an expression string; serialises as a bare JSON number or string (`untagged`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Expr {
    Num(f64),
    Text(String),
}

impl From<f64> for Expr {
    fn from(v: f64) -> Expr {
        Expr::Num(v)
    }
}
impl From<i32> for Expr {
    fn from(v: i32) -> Expr {
        Expr::Num(v as f64)
    }
}
impl From<&str> for Expr {
    fn from(s: &str) -> Expr {
        Expr::Text(s.to_string())
    }
}
impl From<String> for Expr {
    fn from(s: String) -> Expr {
        Expr::Text(s)
    }
}
impl From<&Expr> for Expr {
    fn from(e: &Expr) -> Expr {
        e.clone()
    }
}

impl Expr {
    /// Source text for printing (numbers use Rust's shortest round-trip form).
    pub fn source(&self) -> String {
        match self {
            Expr::Num(v) => format!("{v:?}"),
            Expr::Text(s) => s.clone(),
        }
    }

    /// Returns the deterministic sorted set of free parameter names referenced by this expression.
    pub fn free_vars(&self) -> Result<BTreeSet<String>, String> {
        match self {
            Expr::Num(_) => Ok(BTreeSet::new()),
            Expr::Text(s) => free_vars(s),
        }
    }
}

/// Forward-mode dual number `(val, deriv)` carrying a primal scalar value and its first derivative `d(val)/dtheta`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dual {
    pub val: f64,
    pub deriv: f64,
}

impl Dual {
    #[inline]
    pub const fn new(val: f64, deriv: f64) -> Self {
        Self { val, deriv }
    }

    #[inline]
    pub const fn constant(val: f64) -> Self {
        Self { val, deriv: 0.0 }
    }

    #[inline]
    pub const fn variable(val: f64) -> Self {
        Self { val, deriv: 1.0 }
    }

    #[inline]
    pub fn is_finite(self) -> bool {
        self.val.is_finite() && self.deriv.is_finite()
    }

    #[inline]
    pub fn to_radians(self) -> Self {
        let k = std::f64::consts::PI / 180.0;
        Self { val: self.val * k, deriv: self.deriv * k }
    }

    #[inline]
    pub fn sin(self) -> Self {
        let (s, c) = self.val.sin_cos();
        Self { val: s, deriv: if self.deriv == 0.0 { 0.0 } else { c * self.deriv } }
    }

    #[inline]
    pub fn cos(self) -> Self {
        let (s, c) = self.val.sin_cos();
        Self { val: c, deriv: if self.deriv == 0.0 { 0.0 } else { -s * self.deriv } }
    }

    #[inline]
    pub fn sin_cos(self) -> (Self, Self) {
        let (s, c) = self.val.sin_cos();
        if self.deriv == 0.0 {
            (Self::constant(s), Self::constant(c))
        } else {
            (Self::new(s, c * self.deriv), Self::new(c, -s * self.deriv))
        }
    }

    #[inline]
    pub fn tan(self) -> Self {
        let t = self.val.tan();
        let c = self.val.cos();
        Self { val: t, deriv: if self.deriv == 0.0 { 0.0 } else { self.deriv / (c * c) } }
    }

    #[inline]
    pub fn sinh(self) -> Self {
        Self { val: self.val.sinh(), deriv: if self.deriv == 0.0 { 0.0 } else { self.val.cosh() * self.deriv } }
    }

    #[inline]
    pub fn cosh(self) -> Self {
        Self { val: self.val.cosh(), deriv: if self.deriv == 0.0 { 0.0 } else { self.val.sinh() * self.deriv } }
    }

    #[inline]
    pub fn tanh(self) -> Self {
        let th = self.val.tanh();
        Self { val: th, deriv: if self.deriv == 0.0 { 0.0 } else { (1.0 - th * th) * self.deriv } }
    }

    #[inline]
    pub fn atan(self) -> Self {
        Self {
            val: self.val.atan(),
            deriv: if self.deriv == 0.0 { 0.0 } else { self.deriv / (1.0 + self.val * self.val) },
        }
    }

    #[inline]
    pub fn atan2(self, x: Self) -> Self {
        let val = self.val.atan2(x.val);
        if self.deriv == 0.0 && x.deriv == 0.0 {
            return Self { val, deriv: 0.0 };
        }
        let h = self.val.hypot(x.val);
        if h == 0.0 {
            return Self { val, deriv: f64::NAN };
        }
        let inv_h = 1.0 / h;
        let u = x.val * inv_h;
        let v = self.val * inv_h;
        Self { val, deriv: (u * self.deriv - v * x.deriv) * inv_h }
    }

    #[inline]
    pub fn asin(self) -> Self {
        let val = self.val.asin();
        let deriv = if self.deriv == 0.0 {
            if (-1.0..=1.0).contains(&self.val) {
                0.0
            } else {
                f64::NAN
            }
        } else {
            self.deriv / (1.0 - self.val * self.val).sqrt()
        };
        Self { val, deriv }
    }

    #[inline]
    pub fn acos(self) -> Self {
        let val = self.val.acos();
        let deriv = if self.deriv == 0.0 {
            if (-1.0..=1.0).contains(&self.val) {
                0.0
            } else {
                f64::NAN
            }
        } else {
            -self.deriv / (1.0 - self.val * self.val).sqrt()
        };
        Self { val, deriv }
    }

    #[inline]
    pub fn sqrt(self) -> Self {
        let val = self.val.sqrt();
        let deriv = if self.deriv == 0.0 {
            if self.val >= 0.0 {
                0.0
            } else {
                f64::NAN
            }
        } else if val > 0.0 {
            self.deriv / (2.0 * val)
        } else {
            f64::NAN
        };
        Self { val, deriv }
    }

    #[inline]
    pub fn hypot(self, other: Self) -> Self {
        let h = self.val.hypot(other.val);
        let deriv = if self.deriv == 0.0 && other.deriv == 0.0 {
            0.0
        } else if h == 0.0 {
            f64::NAN
        } else {
            (self.val / h) * self.deriv + (other.val / h) * other.deriv
        };
        Self { val: h, deriv }
    }

    #[inline]
    pub fn exp(self) -> Self {
        let e = self.val.exp();
        Self { val: e, deriv: if self.deriv == 0.0 { 0.0 } else { e * self.deriv } }
    }

    #[inline]
    pub fn ln(self) -> Self {
        let val = self.val.ln();
        let deriv = if self.deriv == 0.0 {
            if self.val > 0.0 {
                0.0
            } else {
                f64::NAN
            }
        } else {
            self.deriv / self.val
        };
        Self { val, deriv }
    }

    #[inline]
    pub fn log10(self) -> Self {
        let val = self.val.log10();
        let deriv = if self.deriv == 0.0 {
            if self.val > 0.0 {
                0.0
            } else {
                f64::NAN
            }
        } else {
            self.deriv / (self.val * std::f64::consts::LN_10)
        };
        Self { val, deriv }
    }

    #[inline]
    pub fn abs(self) -> Self {
        let val = self.val.abs();
        let deriv = if self.deriv == 0.0 {
            0.0
        } else if self.val > 0.0 {
            self.deriv
        } else if self.val < 0.0 {
            -self.deriv
        } else {
            0.0
        };
        Self { val, deriv }
    }

    #[inline]
    pub fn powf(self, exp: Self) -> Self {
        let val = self.val.powf(exp.val);
        if self.deriv == 0.0 && exp.deriv == 0.0 {
            return Self { val, deriv: 0.0 };
        }
        if exp.deriv == 0.0 {
            let deriv = if exp.val == 0.0 {
                0.0
            } else if exp.val == 1.0 {
                self.deriv
            } else {
                exp.val * self.val.powf(exp.val - 1.0) * self.deriv
            };
            return Self { val, deriv };
        }
        let term1 =
            if self.deriv == 0.0 || exp.val == 0.0 { 0.0 } else { exp.val * self.val.powf(exp.val - 1.0) * self.deriv };
        let term2 = if val == 0.0 && self.val == 0.0 && exp.val > 0.0 { 0.0 } else { val * self.val.ln() * exp.deriv };
        Self { val, deriv: term1 + term2 }
    }

    #[inline]
    pub fn floor(self) -> Self {
        Self { val: self.val.floor(), deriv: 0.0 }
    }

    #[inline]
    pub fn ceil(self) -> Self {
        Self { val: self.val.ceil(), deriv: 0.0 }
    }

    #[inline]
    pub fn step(self) -> Self {
        Self { val: (self.val >= 0.0) as u8 as f64, deriv: 0.0 }
    }

    #[inline]
    pub fn min(self, other: Self) -> Self {
        if self.val <= other.val {
            self
        } else {
            other
        }
    }

    #[inline]
    pub fn max(self, other: Self) -> Self {
        if self.val >= other.val {
            self
        } else {
            other
        }
    }
}

impl From<f64> for Dual {
    #[inline]
    fn from(val: f64) -> Self {
        Self::constant(val)
    }
}

impl Add for Dual {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self { val: self.val + rhs.val, deriv: self.deriv + rhs.deriv }
    }
}

impl Sub for Dual {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self { val: self.val - rhs.val, deriv: self.deriv - rhs.deriv }
    }
}

impl Mul for Dual {
    type Output = Self;
    #[inline]
    fn mul(self, rhs: Self) -> Self {
        let deriv =
            if self.deriv == 0.0 && rhs.deriv == 0.0 { 0.0 } else { self.deriv * rhs.val + self.val * rhs.deriv };
        Self { val: self.val * rhs.val, deriv }
    }
}

impl Div for Dual {
    type Output = Self;
    #[inline]
    fn div(self, rhs: Self) -> Self {
        let val = self.val / rhs.val;
        let deriv = if self.deriv == 0.0 && rhs.deriv == 0.0 {
            if rhs.val == 0.0 {
                f64::NAN
            } else {
                0.0
            }
        } else {
            (self.deriv * rhs.val - self.val * rhs.deriv) / (rhs.val * rhs.val)
        };
        Self { val, deriv }
    }
}

impl Neg for Dual {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self { val: -self.val, deriv: -self.deriv }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum BinOp {
    Add,
    Sub,
    Mul,
    Div,
    Pow,
    Lt,
    Le,
    Gt,
    Ge,
    Eq,
    Ne,
    And,
    Or,
}

#[derive(Clone, Debug)]
enum Node {
    Num(f64),
    Var(String),
    Neg(Box<Node>),
    Not(Box<Node>),
    Bin(BinOp, Box<Node>, Box<Node>),
    Call(Func, Vec<Node>),
    If(Box<Node>, Box<Node>, Box<Node>),
}

#[derive(Clone, Copy, Debug)]
enum Func {
    Sin,
    Cos,
    Tan,
    Exp,
    Log,
    Log10,
    Sqrt,
    Abs,
    Tanh,
    Sinh,
    Cosh,
    Atan,
    Atan2,
    Asin,
    Acos,
    Hypot,
    Floor,
    Ceil,
    Min,
    Max,
    Step,
}

struct P<'a> {
    s: &'a [u8],
    i: usize,
}

impl P<'_> {
    fn ws(&mut self) {
        while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() {
            self.i += 1;
        }
    }
    fn peek(&mut self) -> Option<u8> {
        self.ws();
        self.s.get(self.i).copied()
    }
    fn peek2(&mut self) -> Option<(u8, u8)> {
        self.ws();
        if self.i + 1 < self.s.len() {
            Some((self.s[self.i], self.s[self.i + 1]))
        } else {
            None
        }
    }
    fn expr(&mut self) -> Result<Node, String> {
        self.logical_or()
    }
    fn logical_or(&mut self) -> Result<Node, String> {
        let mut l = self.logical_and()?;
        while self.peek2() == Some((b'|', b'|')) {
            self.i += 2;
            let r = self.logical_and()?;
            l = Node::Bin(BinOp::Or, Box::new(l), Box::new(r));
        }
        Ok(l)
    }
    fn logical_and(&mut self) -> Result<Node, String> {
        let mut l = self.equality()?;
        while self.peek2() == Some((b'&', b'&')) {
            self.i += 2;
            let r = self.equality()?;
            l = Node::Bin(BinOp::And, Box::new(l), Box::new(r));
        }
        Ok(l)
    }
    fn equality(&mut self) -> Result<Node, String> {
        let mut l = self.comparison()?;
        loop {
            let op = match self.peek2() {
                Some((b'=', b'=')) => BinOp::Eq,
                Some((b'!', b'=')) => BinOp::Ne,
                _ => break,
            };
            self.i += 2;
            let r = self.comparison()?;
            l = Node::Bin(op, Box::new(l), Box::new(r));
        }
        Ok(l)
    }
    fn comparison(&mut self) -> Result<Node, String> {
        let mut l = self.additive()?;
        loop {
            let (op, adv) = match (self.peek2(), self.peek()) {
                (Some((b'<', b'=')), _) => (BinOp::Le, 2),
                (Some((b'>', b'=')), _) => (BinOp::Ge, 2),
                (_, Some(b'<')) => (BinOp::Lt, 1),
                (_, Some(b'>')) => (BinOp::Gt, 1),
                _ => break,
            };
            self.i += adv;
            let r = self.additive()?;
            l = Node::Bin(op, Box::new(l), Box::new(r));
        }
        Ok(l)
    }
    fn additive(&mut self) -> Result<Node, String> {
        let mut l = self.term()?;
        while let Some(c) = self.peek() {
            if c == b'+' || c == b'-' {
                self.i += 1;
                let r = self.term()?;
                let op = if c == b'+' { BinOp::Add } else { BinOp::Sub };
                l = Node::Bin(op, Box::new(l), Box::new(r));
            } else {
                break;
            }
        }
        Ok(l)
    }
    fn term(&mut self) -> Result<Node, String> {
        let mut l = self.unary()?;
        while let Some(c) = self.peek() {
            if (c == b'*' && self.s.get(self.i + 1) != Some(&b'*')) || c == b'/' {
                self.i += 1;
                let r = self.unary()?;
                let op = if c == b'*' { BinOp::Mul } else { BinOp::Div };
                l = Node::Bin(op, Box::new(l), Box::new(r));
            } else {
                break;
            }
        }
        Ok(l)
    }
    fn unary(&mut self) -> Result<Node, String> {
        match self.peek() {
            Some(b'-') => {
                self.i += 1;
                Ok(Node::Neg(Box::new(self.unary()?)))
            }
            Some(b'+') => {
                self.i += 1;
                self.unary()
            }
            Some(b'!') => {
                self.i += 1;
                Ok(Node::Not(Box::new(self.unary()?)))
            }
            _ => self.power(),
        }
    }
    fn power(&mut self) -> Result<Node, String> {
        let base = self.atom()?;
        match self.peek() {
            Some(b'^') => {
                self.i += 1;
                let e = self.unary()?;
                Ok(Node::Bin(BinOp::Pow, Box::new(base), Box::new(e)))
            }
            Some(b'*') if self.s.get(self.i + 1) == Some(&b'*') => {
                self.i += 2;
                let e = self.unary()?;
                Ok(Node::Bin(BinOp::Pow, Box::new(base), Box::new(e)))
            }
            _ => Ok(base),
        }
    }
    fn atom(&mut self) -> Result<Node, String> {
        let c = self.peek().ok_or("unexpected end of expression")?;
        if c == b'(' {
            self.i += 1;
            let e = self.expr()?;
            if self.peek() != Some(b')') {
                return Err("missing ')'".into());
            }
            self.i += 1;
            return Ok(e);
        }
        if c.is_ascii_digit() || c == b'.' {
            let st = self.i;
            while self.i < self.s.len() && (self.s[self.i].is_ascii_digit() || self.s[self.i] == b'.') {
                self.i += 1;
            }
            if self.i < self.s.len() && (self.s[self.i] == b'e' || self.s[self.i] == b'E') {
                let save = self.i;
                self.i += 1;
                if self.i < self.s.len() && (self.s[self.i] == b'+' || self.s[self.i] == b'-') {
                    self.i += 1;
                }
                if self.i < self.s.len() && self.s[self.i].is_ascii_digit() {
                    while self.i < self.s.len() && self.s[self.i].is_ascii_digit() {
                        self.i += 1;
                    }
                } else {
                    self.i = save;
                }
            }
            let t = std::str::from_utf8(&self.s[st..self.i]).unwrap_or("");
            return t.parse::<f64>().map(Node::Num).map_err(|_| format!("bad number '{t}'"));
        }
        if c.is_ascii_alphabetic() || c == b'_' {
            let st = self.i;
            while self.i < self.s.len() && (self.s[self.i].is_ascii_alphanumeric() || self.s[self.i] == b'_') {
                self.i += 1;
            }
            let name = std::str::from_utf8(&self.s[st..self.i]).unwrap_or("").to_string();
            if self.peek() == Some(b'(') {
                self.i += 1;
                let mut args = vec![];
                if self.peek() != Some(b')') {
                    loop {
                        args.push(self.expr()?);
                        match self.peek() {
                            Some(b',') => self.i += 1,
                            Some(b')') => break,
                            _ => return Err("expected ',' or ')'".into()),
                        }
                    }
                }
                self.i += 1;
                if name == "if" {
                    if args.len() != 3 {
                        return Err("if takes 3 argument(s)".into());
                    }
                    let mut it = args.into_iter();
                    let cond = it.next().unwrap();
                    let then_br = it.next().unwrap();
                    let else_br = it.next().unwrap();
                    return Ok(Node::If(Box::new(cond), Box::new(then_br), Box::new(else_br)));
                }
                let (f, arity) = match name.as_str() {
                    "sin" => (Func::Sin, 1),
                    "cos" => (Func::Cos, 1),
                    "tan" => (Func::Tan, 1),
                    "exp" => (Func::Exp, 1),
                    "log" | "ln" => (Func::Log, 1),
                    "log10" => (Func::Log10, 1),
                    "sqrt" => (Func::Sqrt, 1),
                    "abs" => (Func::Abs, 1),
                    "tanh" => (Func::Tanh, 1),
                    "sinh" => (Func::Sinh, 1),
                    "cosh" => (Func::Cosh, 1),
                    "atan" | "arctan" => (Func::Atan, 1),
                    "atan2" => (Func::Atan2, 2),
                    "asin" | "arcsin" => (Func::Asin, 1),
                    "acos" | "arccos" => (Func::Acos, 1),
                    "hypot" => (Func::Hypot, 2),
                    "floor" => (Func::Floor, 1),
                    "ceil" => (Func::Ceil, 1),
                    "min" => (Func::Min, 2),
                    "max" => (Func::Max, 2),
                    "step" => (Func::Step, 1),
                    _ => return Err(format!("unknown function '{name}'")),
                };
                if args.len() != arity {
                    return Err(format!("{name} takes {arity} argument(s)"));
                }
                return Ok(Node::Call(f, args));
            }
            return Ok(match name.as_str() {
                "pi" => Node::Num(std::f64::consts::PI),
                "e" => Node::Num(std::f64::consts::E),
                _ => Node::Var(name),
            });
        }
        Err(unexpected_char_error(c as char, None))
    }
}

fn parse_uncached(text: &str) -> Result<Node, String> {
    if text.is_empty() {
        return Err("empty expression".into());
    }
    let mut p = P { s: text.as_bytes(), i: 0 };
    let root = p.expr()?;
    p.ws();
    if p.i != p.s.len() {
        return Err(unexpected_char_error(p.s[p.i] as char, Some(p.i + 1)));
    }
    Ok(root)
}

const MAX_AST_CACHE_ENTRIES: usize = 16_384;

static AST_CACHE_HITS: AtomicU64 = AtomicU64::new(0);

fn ast_cache() -> &'static RwLock<BTreeMap<String, Arc<Node>>> {
    static CACHE: OnceLock<RwLock<BTreeMap<String, Arc<Node>>>> = OnceLock::new();
    CACHE.get_or_init(|| RwLock::new(BTreeMap::new()))
}

fn parse_cached(text: &str) -> Result<Arc<Node>, String> {
    let key = text.trim();
    if key.is_empty() {
        return Err("empty expression".into());
    }
    if let Ok(guard) = ast_cache().read() {
        if let Some(hit) = guard.get(key) {
            AST_CACHE_HITS.fetch_add(1, Ordering::Relaxed);
            return Ok(Arc::clone(hit));
        }
    }
    let parsed = Arc::new(parse_uncached(key)?);
    if let Ok(mut guard) = ast_cache().write() {
        if let Some(hit) = guard.get(key) {
            AST_CACHE_HITS.fetch_add(1, Ordering::Relaxed);
            return Ok(Arc::clone(hit));
        }
        if guard.len() < MAX_AST_CACHE_ENTRIES {
            guard.insert(key.to_string(), Arc::clone(&parsed));
        }
    }
    Ok(parsed)
}

/// Number of parsed expression ASTs currently retained in the global deterministic cache.
pub fn cached_ast_count() -> usize {
    ast_cache().read().map(|g| g.len()).unwrap_or(0)
}

/// Returns `true` if the trimmed expression `text` is currently present in the global AST cache.
pub fn is_ast_cached(text: &str) -> bool {
    let key = text.trim();
    ast_cache().read().map(|g| g.contains_key(key)).unwrap_or(false)
}

/// Total number of AST cache hits served without re-parsing since process start.
pub fn ast_cache_hits() -> u64 {
    AST_CACHE_HITS.load(Ordering::Relaxed)
}

fn collect_vars(n: &Node, out: &mut BTreeSet<String>) {
    match n {
        Node::Num(_) => {}
        Node::Var(v) => {
            out.insert(v.clone());
        }
        Node::Neg(a) | Node::Not(a) => collect_vars(a, out),
        Node::Bin(_, a, b) => {
            collect_vars(a, out);
            collect_vars(b, out);
        }
        Node::Call(_, args) => {
            for a in args {
                collect_vars(a, out);
            }
        }
        Node::If(c, a, b) => {
            collect_vars(c, out);
            collect_vars(a, out);
            collect_vars(b, out);
        }
    }
}

/// Returns the deterministic sorted set of free parameter names in `text` (using the cached AST).
pub fn free_vars(text: &str) -> Result<BTreeSet<String>, String> {
    let root = parse_cached(text).map_err(|e| format!("in expression '{text}': {e}"))?;
    let mut out = BTreeSet::new();
    collect_vars(&root, &mut out);
    Ok(out)
}

#[inline]
fn is_truthy(v: f64) -> bool {
    v != 0.0
}

fn ev(n: &Node, env: &dyn Fn(&str) -> Option<f64>) -> Result<f64, String> {
    Ok(match n {
        Node::Num(c) => *c,
        Node::Var(v) => env(v).ok_or_else(|| format!("unknown name '{v}'"))?,
        Node::Neg(a) => -ev(a, env)?,
        Node::Not(a) => (!is_truthy(ev(a, env)?)) as u8 as f64,
        Node::If(cond, a, b) => {
            let c = ev(cond, env)?;
            if is_truthy(c) {
                ev(a, env)?
            } else {
                ev(b, env)?
            }
        }
        Node::Bin(BinOp::And, a, b) => {
            let l = ev(a, env)?;
            if !is_truthy(l) {
                0.0
            } else {
                is_truthy(ev(b, env)?) as u8 as f64
            }
        }
        Node::Bin(BinOp::Or, a, b) => {
            let l = ev(a, env)?;
            if is_truthy(l) {
                1.0
            } else {
                is_truthy(ev(b, env)?) as u8 as f64
            }
        }
        Node::Bin(op, a, b) => {
            let (l, r) = (ev(a, env)?, ev(b, env)?);
            match op {
                BinOp::Add => l + r,
                BinOp::Sub => l - r,
                BinOp::Mul => l * r,
                BinOp::Div => l / r,
                BinOp::Pow => l.powf(r),
                BinOp::Lt => (l < r) as u8 as f64,
                BinOp::Le => (l <= r) as u8 as f64,
                BinOp::Gt => (l > r) as u8 as f64,
                BinOp::Ge => (l >= r) as u8 as f64,
                BinOp::Eq => (l == r) as u8 as f64,
                BinOp::Ne => (l != r) as u8 as f64,
                BinOp::And | BinOp::Or => unreachable!(),
            }
        }
        Node::Call(f, a) => {
            let x = ev(&a[0], env)?;
            match f {
                Func::Sin => x.sin(),
                Func::Cos => x.cos(),
                Func::Tan => x.tan(),
                Func::Exp => x.exp(),
                Func::Log => {
                    if x <= 0.0 {
                        return Err(format!("log domain error: argument {x} must be positive"));
                    }
                    x.ln()
                }
                Func::Log10 => {
                    if x <= 0.0 {
                        return Err(format!("log10 domain error: argument {x} must be positive"));
                    }
                    x.log10()
                }
                Func::Sqrt => {
                    if x < 0.0 {
                        return Err(format!("sqrt domain error: argument {x} is negative"));
                    }
                    x.sqrt()
                }
                Func::Abs => x.abs(),
                Func::Tanh => x.tanh(),
                Func::Sinh => x.sinh(),
                Func::Cosh => x.cosh(),
                Func::Atan => x.atan(),
                Func::Atan2 => x.atan2(ev(&a[1], env)?),
                Func::Asin => {
                    if !(-1.0..=1.0).contains(&x) {
                        return Err(format!("asin domain error: argument {x} outside [-1, 1]"));
                    }
                    x.asin()
                }
                Func::Acos => {
                    if !(-1.0..=1.0).contains(&x) {
                        return Err(format!("acos domain error: argument {x} outside [-1, 1]"));
                    }
                    x.acos()
                }
                Func::Hypot => x.hypot(ev(&a[1], env)?),
                Func::Floor => x.floor(),
                Func::Ceil => x.ceil(),
                Func::Step => (x >= 0.0) as u8 as f64,
                Func::Min => x.min(ev(&a[1], env)?),
                Func::Max => x.max(ev(&a[1], env)?),
            }
        }
    })
}

fn ev_dual(n: &Node, env: &dyn Fn(&str) -> Option<Dual>) -> Result<Dual, String> {
    Ok(match n {
        Node::Num(c) => Dual::constant(*c),
        Node::Var(v) => env(v).ok_or_else(|| format!("unknown name '{v}'"))?,
        Node::Neg(a) => -ev_dual(a, env)?,
        Node::Not(a) => Dual::constant((!is_truthy(ev_dual(a, env)?.val)) as u8 as f64),
        Node::If(cond, a, b) => {
            let c = ev_dual(cond, env)?;
            if is_truthy(c.val) {
                ev_dual(a, env)?
            } else {
                ev_dual(b, env)?
            }
        }
        Node::Bin(BinOp::And, a, b) => {
            let l = ev_dual(a, env)?;
            if !is_truthy(l.val) {
                Dual::constant(0.0)
            } else {
                Dual::constant(is_truthy(ev_dual(b, env)?.val) as u8 as f64)
            }
        }
        Node::Bin(BinOp::Or, a, b) => {
            let l = ev_dual(a, env)?;
            if is_truthy(l.val) {
                Dual::constant(1.0)
            } else {
                Dual::constant(is_truthy(ev_dual(b, env)?.val) as u8 as f64)
            }
        }
        Node::Bin(op, a, b) => {
            let (l, r) = (ev_dual(a, env)?, ev_dual(b, env)?);
            match op {
                BinOp::Add => l + r,
                BinOp::Sub => l - r,
                BinOp::Mul => l * r,
                BinOp::Div => l / r,
                BinOp::Pow => l.powf(r),
                BinOp::Lt => Dual::constant((l.val < r.val) as u8 as f64),
                BinOp::Le => Dual::constant((l.val <= r.val) as u8 as f64),
                BinOp::Gt => Dual::constant((l.val > r.val) as u8 as f64),
                BinOp::Ge => Dual::constant((l.val >= r.val) as u8 as f64),
                BinOp::Eq => Dual::constant((l.val == r.val) as u8 as f64),
                BinOp::Ne => Dual::constant((l.val != r.val) as u8 as f64),
                BinOp::And | BinOp::Or => unreachable!(),
            }
        }
        Node::Call(f, a) => {
            let x = ev_dual(&a[0], env)?;
            match f {
                Func::Sin => x.sin(),
                Func::Cos => x.cos(),
                Func::Tan => x.tan(),
                Func::Exp => x.exp(),
                Func::Log => {
                    if x.val <= 0.0 {
                        return Err(format!("log domain error: argument {} must be positive", x.val));
                    }
                    x.ln()
                }
                Func::Log10 => {
                    if x.val <= 0.0 {
                        return Err(format!("log10 domain error: argument {} must be positive", x.val));
                    }
                    x.log10()
                }
                Func::Sqrt => {
                    if x.val < 0.0 {
                        return Err(format!("sqrt domain error: argument {} is negative", x.val));
                    }
                    x.sqrt()
                }
                Func::Abs => x.abs(),
                Func::Tanh => x.tanh(),
                Func::Sinh => x.sinh(),
                Func::Cosh => x.cosh(),
                Func::Atan => x.atan(),
                Func::Atan2 => x.atan2(ev_dual(&a[1], env)?),
                Func::Asin => {
                    if !(-1.0..=1.0).contains(&x.val) {
                        return Err(format!("asin domain error: argument {} outside [-1, 1]", x.val));
                    }
                    x.asin()
                }
                Func::Acos => {
                    if !(-1.0..=1.0).contains(&x.val) {
                        return Err(format!("acos domain error: argument {} outside [-1, 1]", x.val));
                    }
                    x.acos()
                }
                Func::Hypot => x.hypot(ev_dual(&a[1], env)?),
                Func::Floor => x.floor(),
                Func::Ceil => x.ceil(),
                Func::Step => x.step(),
                Func::Min => x.min(ev_dual(&a[1], env)?),
                Func::Max => x.max(ev_dual(&a[1], env)?),
            }
        }
    })
}

/// Evaluates `text` with names resolved by `env`; the result must be finite.
pub fn eval_text(text: &str, env: &dyn Fn(&str) -> Option<f64>) -> Result<f64, String> {
    let ast = parse_cached(text).map_err(|e| format!("in expression '{text}': {e}"))?;
    let v = ev(&ast, env).map_err(|e| format!("in expression '{text}': {e}"))?;
    if v.is_finite() {
        Ok(v)
    } else {
        Err(format!("expression '{text}' is not a finite number ({v})"))
    }
}

/// Evaluates `text` in forward-mode dual arithmetic with names resolved by `env`; value and derivative must be finite.
pub fn eval_text_dual(text: &str, env: &dyn Fn(&str) -> Option<Dual>) -> Result<Dual, String> {
    let ast = parse_cached(text).map_err(|e| format!("in expression '{text}': {e}"))?;
    let d = ev_dual(&ast, env).map_err(|e| format!("in expression '{text}': {e}"))?;
    if d.is_finite() {
        Ok(d)
    } else {
        Err(format!("expression '{text}' produced a non-finite dual value ({}, d={})", d.val, d.deriv))
    }
}

/// Named parameters evaluated in order; later parameters may use earlier ones.
#[derive(Clone, Debug, Default)]
pub struct Env {
    pub vars: Vec<(String, f64)>,
}

impl Env {
    pub fn get(&self, name: &str) -> Option<f64> {
        self.vars.iter().rev().find(|(n, _)| n == name).map(|(_, v)| *v)
    }

    pub fn eval(&self, e: &Expr, what: &str) -> GeomResult<f64> {
        match e {
            Expr::Num(v) if v.is_finite() => Ok(*v),
            Expr::Num(v) => Err(GeomError(format!("{what} is not a finite number ({v})"))),
            Expr::Text(s) => eval_text(s, &|n| self.get(n)).map_err(|m| GeomError(format!("{what}: {m}"))),
        }
    }

    pub fn eval2(&self, e: &[Expr; 2], what: &str) -> GeomResult<[f64; 2]> {
        Ok([self.eval(&e[0], what)?, self.eval(&e[1], what)?])
    }

    /// Evaluates `e` and its exact first derivative with respect to scalar parameter `param`.
    pub fn eval_dual(&self, e: &Expr, param: &str, what: &str) -> GeomResult<Dual> {
        match e {
            Expr::Num(v) if v.is_finite() => Ok(Dual::constant(*v)),
            Expr::Num(v) => Err(GeomError(format!("{what} is not a finite number ({v})"))),
            Expr::Text(s) => {
                eval_text_dual(s, &|n| self.get(n).map(|val| Dual::new(val, if n == param { 1.0 } else { 0.0 })))
                    .map_err(|m| GeomError(format!("{what}: {m}")))
            }
        }
    }

    /// Evaluates `e` in forward-mode dual arithmetic with explicit per-variable derivative seeds `derivs`.
    pub fn eval_dual_with(&self, e: &Expr, derivs: &BTreeMap<String, f64>, what: &str) -> GeomResult<Dual> {
        match e {
            Expr::Num(v) if v.is_finite() => Ok(Dual::constant(*v)),
            Expr::Num(v) => Err(GeomError(format!("{what} is not a finite number ({v})"))),
            Expr::Text(s) => {
                eval_text_dual(s, &|n| self.get(n).map(|val| Dual::new(val, derivs.get(n).copied().unwrap_or(0.0))))
                    .map_err(|m| GeomError(format!("{what}: {m}")))
            }
        }
    }
}

fn unexpected_char_error(ch: char, pos: Option<usize>) -> String {
    if ch == '?' {
        return match pos {
            Some(p) => {
                format!("unexpected '?' at position {p} (ternary 'a ? b : c' is not supported; use if(cond, a, b))")
            }
            None => "unexpected '?' (ternary 'a ? b : c' is not supported; use if(cond, a, b))".into(),
        };
    }
    match pos {
        Some(p) => format!("unexpected '{ch}' at position {p}"),
        None => format!("unexpected '{ch}'"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn evaluates() {
        let env = Env { vars: vec![("w".into(), 0.5), ("t".into(), 3.0)] };
        let f = |s: &str| env.eval(&Expr::Text(s.into()), "x");
        assert!((f("-w/2-1e-6").unwrap() + 0.250001).abs() < 1e-15);
        #[cfg(not(miri))]
        {
            assert_eq!(f("2^3^2").unwrap(), 512.0);
            assert_eq!(f("-2^2").unwrap(), -4.0);
            assert_eq!(f("max(w, t)").unwrap(), 3.0);
            assert_eq!(f("2**3").unwrap(), 8.0);
        }
        #[cfg(miri)]
        {
            assert!((f("2^3^2").unwrap() - 512.0).abs() < 1e-10);
            assert!((f("-2^2").unwrap() + 4.0).abs() < 1e-10);
            assert_eq!(f("max(w, t)").unwrap(), 3.0);
            assert!((f("2**3").unwrap() - 8.0).abs() < 1e-10);
        }
        for bad in ["__import__('os')", "w.real", "foo(1)", "1 +", "(1", "w t", "", "zz", "1/0", "sqrt(-1)"] {
            assert!(f(bad).is_err(), "{bad}");
        }
        assert!(env.eval(&Expr::Num(f64::NAN), "radius of core").unwrap_err().0.contains("radius of core"));
    }

    #[test]
    fn ast_cache_reuses_same_arc() {
        let a = parse_cached("  sin(w) + hypot(w, t) ").unwrap();
        let b = parse_cached("sin(w) + hypot(w, t)").unwrap();
        assert!(Arc::ptr_eq(&a, &b));
        assert!(cached_ast_count() >= 1);
    }

    #[test]
    fn extended_math_conditionals_and_dual() {
        let env = Env { vars: vec![("x".into(), 0.6), ("y".into(), 0.8), ("flag".into(), 1.0)] };
        let ev = |s: &str| env.eval(&Expr::Text(s.into()), "test").unwrap();
        assert!((ev("atan2(y, x)") - 0.8_f64.atan2(0.6)).abs() < 1e-15);
        assert!((ev("asin(x)") - 0.6_f64.asin()).abs() < 1e-15);
        assert!((ev("acos(y)") - 0.8_f64.acos()).abs() < 1e-15);
        assert!((ev("hypot(x, y)") - 1.0).abs() < 1e-15);
        assert_eq!(ev("floor(2.9)"), 2.0);
        assert_eq!(ev("ceil(2.1)"), 3.0);
        assert_eq!(ev("if(x < y && !(flag == 0), 10 * x, 1 / 0)"), 6.0);
        assert_eq!(ev("if(x > y || flag == 0, 1 / 0, y + 2)"), 2.8);

        for bad in ["asin(2)", "acos(-1.5)", "hypot(1)", "atan2(1)", "if(1, 2)", "floor(1, 2)"] {
            assert!(env.eval(&Expr::Text(bad.into()), "bad").is_err(), "{bad}");
        }

        let d = env.eval_dual(&Expr::Text("if(x < y, hypot(x, y) + asin(x), 0)".into()), "x", "d").unwrap();
        let expected_deriv = 0.6 / 1.0 + 1.0 / (1.0 - 0.36_f64).sqrt();
        assert!((d.val - (1.0 + 0.6_f64.asin())).abs() < 1e-15);
        assert!((d.deriv - expected_deriv).abs() < 1e-14);

        for bad in ["? + 1", "x > 0 ? 1 : 0"] {
            let err = env.eval(&Expr::Text(bad.into()), "ternary").unwrap_err().0;
            assert!(err.contains("ternary") && err.contains("if(cond, a, b)"), "{bad}: {err}");
        }
    }
}
