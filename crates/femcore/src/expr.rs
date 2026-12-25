// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! A small, safe expression evaluator for user input such as `293.15 + 50*exp(-((x-0.5)^2)/0.01)` (initial temperature
//! fields, for example). Numbers, `+ - * / ^` (and `**`), parentheses, the functions
//! `sin cos tan exp log ln log10 sqrt abs sinh cosh tanh atan arctan min max step`
//! and the names `x y z pi e`; nothing else, so no input can run code.
//!
//! ## Lockstep Contract with `geom::expr` (Track 3B / `tests/expr_grammar.rs`)
//! `femcore::expr` and `geom::expr` share an identical grammar, operator precedence (`^`/`**` right-associative,
//! unary `-`/`+` lower precedence than `^` so `-2^2 == -4`), whitespace skipping (`is_ascii_whitespace`), and
//! built-in function table (enforced by `crates/femcore/tests/expr_grammar.rs`). Any future Track 3B extension
//! (such as adding `atan2` or `Dual` automatic differentiation) MUST update both `geom::expr` and `femcore::expr`
//! in lockstep so the parity test suite never diverges.

#[derive(Clone, Debug)]
enum Node {
    Num(f64),
    Var(u8), // 0 x, 1 y, 2 z
    Neg(Box<Node>),
    Bin(char, Box<Node>, Box<Node>),
    Call(Func, Vec<Node>),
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
    Min,
    Max,
    Step,
}

#[derive(Clone, Debug)]
pub struct Expr {
    root: Node,
    pub source: String,
}

struct P<'a> {
    s: &'a [u8],
    i: usize,
}

impl<'a> P<'a> {
    fn ws(&mut self) {
        while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() {
            self.i += 1;
        }
    }
    fn peek(&mut self) -> Option<u8> {
        self.ws();
        self.s.get(self.i).copied()
    }
    fn expr(&mut self) -> Result<Node, String> {
        let mut l = self.term()?;
        while let Some(c) = self.peek() {
            if c == b'+' || c == b'-' {
                self.i += 1;
                let r = self.term()?;
                l = Node::Bin(c as char, Box::new(l), Box::new(r));
            } else {
                break;
            }
        }
        Ok(l)
    }
    fn term(&mut self) -> Result<Node, String> {
        let mut l = self.unary()?;
        while let Some(c) = self.peek() {
            if c == b'*' && self.s.get(self.i + 1) != Some(&b'*') || c == b'/' {
                self.i += 1;
                let r = self.unary()?;
                l = Node::Bin(c as char, Box::new(l), Box::new(r));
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
            _ => self.power(),
        }
    }
    fn power(&mut self) -> Result<Node, String> {
        let base = self.atom()?;
        match self.peek() {
            Some(b'^') => {
                self.i += 1;
                let e = self.unary()?;
                Ok(Node::Bin('^', Box::new(base), Box::new(e)))
            }
            Some(b'*') if self.s.get(self.i + 1) == Some(&b'*') => {
                self.i += 2;
                let e = self.unary()?;
                Ok(Node::Bin('^', Box::new(base), Box::new(e)))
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
            while self.i < self.s.len()
                && (self.s[self.i].is_ascii_digit() || self.s[self.i] == b'.')
            {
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
            let t = std::str::from_utf8(&self.s[st..self.i]).unwrap();
            return t
                .parse::<f64>()
                .map(Node::Num)
                .map_err(|_| format!("bad number '{t}'"));
        }
        if c.is_ascii_alphabetic() || c == b'_' {
            let st = self.i;
            while self.i < self.s.len()
                && (self.s[self.i].is_ascii_alphanumeric() || self.s[self.i] == b'_')
            {
                self.i += 1;
            }
            let name = std::str::from_utf8(&self.s[st..self.i])
                .unwrap()
                .to_string();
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
            return match name.as_str() {
                "x" => Ok(Node::Var(0)),
                "y" => Ok(Node::Var(1)),
                "z" => Ok(Node::Var(2)),
                "pi" => Ok(Node::Num(std::f64::consts::PI)),
                "e" => Ok(Node::Num(std::f64::consts::E)),
                _ => Err(format!("unknown name '{name}' (use x, y, z, pi, e)")),
            };
        }
        Err(unexpected_char_error(c as char, None))
    }
}

impl Expr {
    pub fn parse(text: &str) -> Result<Expr, String> {
        let mut p = P {
            s: text.as_bytes(),
            i: 0,
        };
        if text.trim().is_empty() {
            return Err("empty expression".into());
        }
        let root = p.expr()?;
        p.ws();
        if p.i != p.s.len() {
            return Err(unexpected_char_error(p.s[p.i] as char, Some(p.i + 1)));
        }
        Ok(Expr {
            root,
            source: text.to_string(),
        })
    }

    /// Parses `text` with contextual error wrapping matching `geom::expr::eval_text` diagnostics.
    pub fn parse_checked(text: &str) -> Result<Expr, String> {
        Expr::parse(text).map_err(|e| format!("in expression '{text}': {e}"))
    }

    /// Evaluates the expression at 3D point `p = [x, y, z]`.
    pub fn eval_point(&self, p: [f64; 3]) -> f64 {
        self.eval(p[0], p[1], p[2])
    }

    /// Evaluates the expression at `(x, y, z)` and returns `Err` when the result is non-finite (`NaN`/`Inf`),
    /// matching `geom::expr::eval_text` finiteness guarantees.
    pub fn eval_checked(&self, x: f64, y: f64, z: f64) -> Result<f64, String> {
        let v = self.eval(x, y, z);
        if v.is_finite() {
            Ok(v)
        } else {
            Err(format!(
                "in expression '{}': evaluates to non-finite value ({v})",
                self.source
            ))
        }
    }

    pub fn eval(&self, x: f64, y: f64, z: f64) -> f64 {
        fn ev(n: &Node, v: [f64; 3]) -> f64 {
            match n {
                Node::Num(c) => *c,
                Node::Var(i) => v[*i as usize],
                Node::Neg(a) => -ev(a, v),
                Node::Bin(op, a, b) => {
                    let (l, r) = (ev(a, v), ev(b, v));
                    match op {
                        '+' => l + r,
                        '-' => l - r,
                        '*' => l * r,
                        '/' => l / r,
                        _ => l.powf(r),
                    }
                }
                Node::Call(f, a) => {
                    let x = ev(&a[0], v);
                    match f {
                        Func::Sin => x.sin(),
                        Func::Cos => x.cos(),
                        Func::Tan => x.tan(),
                        Func::Exp => x.exp(),
                        Func::Log => x.ln(),
                        Func::Log10 => x.log10(),
                        Func::Sqrt => x.sqrt(),
                        Func::Abs => x.abs(),
                        Func::Tanh => x.tanh(),
                        Func::Sinh => x.sinh(),
                        Func::Cosh => x.cosh(),
                        Func::Atan => x.atan(),
                        Func::Step => {
                            if x >= 0.0 {
                                1.0
                            } else {
                                0.0
                            }
                        }
                        Func::Min => x.min(ev(&a[1], v)),
                        Func::Max => x.max(ev(&a[1], v)),
                    }
                }
            }
        }
        ev(&self.root, [x, y, z])
    }
}

/// Parses `text` with `geom::expr`-compatible contextual error wrapping.
pub fn parse_checked(text: &str) -> Result<Expr, String> {
    Expr::parse_checked(text)
}

/// Evaluates `text` at dof coordinates (flat, `dim` per point) in the wafer axes: `x`, `y`, `z`. On a 2D cross-section the mesh is the x-z
/// plane, so the second mesh axis is `z` and `y` is 0.
pub fn eval_at(text: &str, coords: &[f64], dim: usize) -> Result<Vec<f64>, String> {
    let e = Expr::parse(text)?;
    coords
        .chunks(dim)
        .map(|p| {
            let w = crate::section::wafer_point(p, dim);
            e.eval_checked(w[0], w[1], w[2])
        })
        .collect()
}

fn unexpected_char_error(ch: char, pos: Option<usize>) -> String {
    if ch == '?' {
        return match pos {
            Some(p) => format!(
                "unexpected '?' at position {p} (ternary 'a ? b : c' is not supported; use step(...) here or where(cond, a, b) in reduction/condition formulas)"
            ),
            None => "unexpected '?' (ternary 'a ? b : c' is not supported; use step(...) here or where(cond, a, b) in reduction/condition formulas)".into(),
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
        let e = Expr::parse("sin(pi*x)+2*x^2 - -y").unwrap();
        let v = e.eval(0.5, 3.0, 0.0);
        assert!((v - (1.0 + 0.5 + 3.0)).abs() < 1e-14);
        assert_eq!(Expr::parse("2^3^2").unwrap().eval(0.0, 0.0, 0.0), 512.0);
        assert_eq!(Expr::parse("-2^2").unwrap().eval(0.0, 0.0, 0.0), -4.0);
        assert!((Expr::parse("1.5e3*x").unwrap().eval(2.0, 0.0, 0.0) - 3000.0).abs() < 1e-9);
        assert_eq!(Expr::parse("2**3").unwrap().eval(0.0, 0.0, 0.0), 8.0);
        assert_eq!(Expr::parse("max(x, 3)").unwrap().eval(1.0, 0.0, 0.0), 3.0);
        for bad in [
            "__import__('os')",
            "x.real",
            "foo(1)",
            "1 +",
            "(1",
            "x y",
            "",
        ] {
            assert!(Expr::parse(bad).is_err(), "{bad}");
        }
        assert!(eval_at("1/x", &[0.0, 0.0], 2).is_err());
        assert!(eval_at("sqrt(x)", &[-1.0, 0.0], 2).is_err());
    }

    #[test]
    fn seam_a4_checked_eval_and_grammar_lockstep() {
        let e = parse_checked("atan(x) + arctan(y) + ln(e) + step(z)").unwrap();
        let v = e.eval_checked(1.0, 1.0, 0.0).unwrap();
        assert!((v - (std::f64::consts::FRAC_PI_2 + 2.0)).abs() < 1e-14);
        assert!((e.eval_point([1.0, 1.0, 0.0]) - v).abs() < 1e-15);
        // Non-finite evaluation is cleanly rejected by eval_checked.
        let div_zero = parse_checked("1 / x").unwrap();
        assert!(div_zero.eval_checked(0.0, 0.0, 0.0).is_err());
        let neg_sqrt = parse_checked("sqrt(x)").unwrap();
        assert!(neg_sqrt.eval_checked(-1.0, 0.0, 0.0).is_err());
        // Contextual parse error includes the source expression.
        let err = parse_checked("1 +").unwrap_err();
        assert!(
            err.contains("1 +"),
            "expected contextual parse error, got: {err}"
        );
        // Ternary syntax gives a clear hint about step(...) / where(...).
        for bad in ["? + 1", "x ? 1 : 0"] {
            let err = Expr::parse(bad).unwrap_err();
            assert!(
                err.contains("ternary") && err.contains("where(") && err.contains("step("),
                "{bad}: {err}"
            );
        }
    }
}
