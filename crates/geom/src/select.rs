// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Selectors: small serialisable rules that resolve against an evaluated complex to typed entity sets (regions, facets,
//! edges, vertices). The text form (`name(core.top) | interface(Si, BOX)`) parses to the serde form and prints back deterministically.
//! `suggest` goes the other way: for a picked set it returns the simplest selectors that resolve to exactly that set.
//!
//! Facets are the codimension-1 entities: edges in a 2D model, faces in a 3D model (reported with kind `Edges` / `Faces`).
//! `A & extreme(+z)` evaluates `extreme` inside the set `A` (so "the top of the substrate" is `boundary(region(S)) & extreme(+z)`).
//! Coordinates are in the wafer frame: x lateral, y along the propagation direction, z the surface normal. A 2D model is the x-z
//! cross-section (its entities have y = 0).
//! A selector that matches nothing is not an error: the result carries a warning naming the empty atom.

use crate::complex::{Complex, FaceGeom};
use crate::curve::Curve;
use crate::error::{GeomError, GeomResult};
use crate::eval::Evaluated;
use crate::expr::Expr;
use crate::math::*;
use crate::model::Axis;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Cmp {
    Lt,
    Le,
    Gt,
    Ge,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum BoxMode {
    Within,
    Touching,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum SurfKind {
    Plane,
    Cylinder,
    EllipticCylinder,
    Cone,
    Sphere,
    Torus,
    Line,
    Circle,
    Ellipse,
}

impl SurfKind {
    fn token(self) -> &'static str {
        match self {
            SurfKind::Plane => "plane",
            SurfKind::Cylinder => "cylinder",
            SurfKind::EllipticCylinder => "elliptic_cylinder",
            SurfKind::Cone => "cone",
            SurfKind::Sphere => "sphere",
            SurfKind::Torus => "torus",
            SurfKind::Line => "line",
            SurfKind::Circle => "circle",
            SurfKind::Ellipse => "ellipse",
        }
    }

    fn facet_kind_str(self) -> &'static str {
        match self {
            SurfKind::EllipticCylinder => "elliptic cylinder",
            other => other.token(),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum NormalSpec {
    /// `+x`, `-z`, ...
    Axis {
        axis: Axis,
        positive: bool,
    },
    Vector([Expr; 3]),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum Selector {
    Name(String),
    Tag(String),
    Region(String),
    Boundary(Box<Selector>),
    Creases(Box<Selector>),
    Outer,
    /// `None`: any neighbour (including the void)
    Interface(String, Option<String>),
    From(String, String),
    Kind(SurfKind),
    Radius(Expr, Option<Expr>),
    Area(Cmp, Expr),
    Plane(Axis, Expr, Option<Expr>),
    PlaneVec([Expr; 3], Expr, Option<Expr>),
    Normal(NormalSpec, Option<Expr>),
    Extreme(Axis, bool),
    InBox([Expr; 3], [Expr; 3], BoxMode),
    InBox2([Expr; 2], [Expr; 2], BoxMode),
    Adjacent(Box<Selector>),
    Sharp(Expr),
    Id(i32),
    Union(Box<Selector>, Box<Selector>),
    Inter(Box<Selector>, Box<Selector>),
    Diff(Box<Selector>, Box<Selector>),
    Not(Box<Selector>),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum EntityKind {
    Regions,
    Faces,
    Edges,
    Vertices,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct EntitySet {
    pub kind: EntityKind,
    /// sorted, unique
    pub ids: Vec<u32>,
}

impl EntitySet {
    pub fn new(kind: EntityKind, mut ids: Vec<u32>) -> EntitySet {
        ids.sort_unstable();
        ids.dedup();
        EntitySet { kind, ids }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Resolved {
    pub set: EntitySet,
    pub warnings: Vec<String>,
}

// ------------------------------------------------------------------------------------------------ text form

struct Parser<'a> {
    s: &'a str,
    i: usize,
}

fn bad<T>(msg: impl Into<String>) -> Result<T, GeomError> {
    Err(GeomError(msg.into()))
}

fn parse_expr(s: &str) -> Expr {
    let t = s.trim();
    match t.parse::<f64>() {
        Ok(v)
            if v.is_finite()
                && !t.is_empty()
                && !t.eq_ignore_ascii_case("nan")
                && !t.to_ascii_lowercase().contains("inf") =>
        {
            Expr::Num(v)
        }
        _ => Expr::Text(t.to_string()),
    }
}

fn parse_vec3(s: &str) -> GeomResult<[Expr; 3]> {
    let t = s.trim();
    let inner = t
        .strip_prefix('[')
        .and_then(|x| x.strip_suffix(']'))
        .ok_or_else(|| GeomError(format!("expected a vector like [x, y, z], found '{t}'")))?;
    let parts = split_top(inner);
    if parts.len() != 3 {
        return bad(format!("a vector needs three components, found '{t}'"));
    }
    Ok([parse_expr(&parts[0]), parse_expr(&parts[1]), parse_expr(&parts[2])])
}

fn parse_box_vec(s: &str) -> GeomResult<Vec<Expr>> {
    let t = s.trim();
    let inner = t
        .strip_prefix('[')
        .and_then(|x| x.strip_suffix(']'))
        .ok_or_else(|| GeomError(format!("expected a vector like [x, y, z] or [x, z], found '{t}'")))?;
    let parts = split_top(inner);
    if parts.len() != 2 && parts.len() != 3 {
        return bad(format!(
            "a vector needs three components [x, y, z] (or two components [x, z] in 2D in_box), found '{t}'"
        ));
    }
    Ok(parts.iter().map(|p| parse_expr(p)).collect())
}

fn is_selector_keyword(word: &str) -> bool {
    matches!(
        word,
        "name"
            | "tag"
            | "region"
            | "boundary"
            | "adjacent"
            | "creases"
            | "edges"
            | "interface"
            | "from"
            | "kind"
            | "radius"
            | "area"
            | "plane"
            | "normal"
            | "extreme"
            | "in_box"
            | "sharp"
            | "id"
    )
}

/// Splits at top-level commas (not inside () or []).
fn split_top(s: &str) -> Vec<String> {
    let (mut depth, mut cur, mut out) = (0i32, String::new(), vec![]);
    for c in s.chars() {
        match c {
            '(' | '[' => depth += 1,
            ')' | ']' => depth -= 1,
            _ => {}
        }
        if c == ',' && depth == 0 {
            out.push(cur.trim().to_string());
            cur.clear();
        } else {
            cur.push(c);
        }
    }
    if !cur.trim().is_empty() || !out.is_empty() {
        out.push(cur.trim().to_string());
    }
    out
}

fn axis_of(s: &str) -> GeomResult<Axis> {
    match s.trim() {
        "x" => Ok(Axis::X),
        "y" => Ok(Axis::Y),
        "z" => Ok(Axis::Z),
        o => bad(format!("expected an axis x, y or z, found '{o}'")),
    }
}

impl Parser<'_> {
    fn ws(&mut self) {
        while self.s[self.i..].starts_with(char::is_whitespace) {
            self.i += self.s[self.i..].chars().next().map_or(1, char::len_utf8);
        }
    }
    fn peek(&mut self) -> Option<char> {
        self.ws();
        self.s[self.i..].chars().next()
    }
    fn sel(&mut self) -> GeomResult<Selector> {
        let mut l = self.unary()?;
        while let Some(c) = self.peek() {
            let ctor: fn(Box<Selector>, Box<Selector>) -> Selector = match c {
                '|' => Selector::Union,
                '&' => Selector::Inter,
                '-' => Selector::Diff,
                _ => break,
            };
            self.i += 1;
            let r = self.unary()?;
            l = ctor(Box::new(l), Box::new(r));
        }
        Ok(l)
    }
    fn unary(&mut self) -> GeomResult<Selector> {
        match self.peek() {
            Some('!') => {
                self.i += 1;
                Ok(Selector::Not(Box::new(self.unary()?)))
            }
            Some('(') => {
                self.i += 1;
                let s = self.sel()?;
                if self.peek() != Some(')') {
                    return bad("missing ')' in selector");
                }
                self.i += 1;
                Ok(s)
            }
            Some(_) => self.atom(),
            None => bad("a selector is missing after an operator"),
        }
    }
    fn atom(&mut self) -> GeomResult<Selector> {
        let st = self.i;
        while self.s[self.i..].starts_with(|c: char| c.is_ascii_alphanumeric() || c == '_') {
            self.i += 1;
        }
        let word = &self.s[st..self.i];
        if word.is_empty() {
            return bad(format!(
                "unexpected '{}' in selector at position {}",
                self.s[self.i..].chars().next().unwrap_or('?'),
                self.i + 1
            ));
        }
        if word == "outer" && self.peek() != Some('(') {
            return Ok(Selector::Outer);
        }
        if self.s[self.i..].starts_with(":edge")
            && !self.s[self.i + 5..].starts_with(|c: char| c.is_ascii_alphanumeric() || c == '_')
        {
            self.i += 5;
            return Ok(Selector::Name(format!("{word}:edge")));
        }
        if self.peek() != Some('(') {
            if is_selector_keyword(word) {
                return bad(format!("'{word}' needs arguments in parentheses, like {word}(...)"));
            }
            // Check for dotted bare identifiers like `box.top` or `src.bottom` (without advancing past whitespace).
            let mut end = st + word.len();
            while self.s[end..].starts_with('.') {
                let seg_st = end + 1;
                let mut seg_end = seg_st;
                while self.s[seg_end..].starts_with(|c: char| c.is_ascii_alphanumeric() || c == '_') {
                    seg_end += 1;
                }
                if seg_end == seg_st {
                    break;
                }
                end = seg_end;
            }
            let bare = &self.s[st..end];
            if let Some(prefix) = bare.strip_suffix(".bottom") {
                return bad(format!(
                    "bare identifier '{bare}' is not a valid selector; did you mean name({bare}), name({prefix}.zmin) (3D boxes use .zmin/.zmax rather than .bottom/.top), or tag({bare})?"
                ));
            }
            if let Some(prefix) = bare.strip_suffix(".top") {
                return bad(format!(
                    "bare identifier '{bare}' is not a valid selector; did you mean name({bare}), name({prefix}.zmax) (3D boxes use .zmin/.zmax rather than .bottom/.top), or tag({bare})?"
                ));
            }
            if bare.contains('.') {
                return bad(format!(
                    "bare identifier '{bare}' is not a valid selector; did you mean name({bare}) or tag({bare})?"
                ));
            }
            if word.eq_ignore_ascii_case("exterior") {
                return bad(
                    "bare identifier 'exterior' is not a valid selector (use 'outer' for exterior boundaries; valid terms: outer, name(...), tag(...), region(...), boundary(...), creases(...), interface(...), from(...), kind(...), radius(...), area(...), plane(...), normal(...), extreme(...), in_box(...), adjacent(...), sharp(...), id(...))"
                        .to_string(),
                );
            }
            return bad(format!(
                "bare identifier '{word}' is not a valid selector; did you mean region({word}), name({word}), or tag({word})?"
            ));
        }
        self.i += 1;
        let (st, mut depth) = (self.i, 1);
        while self.i < self.s.len() {
            match self.s.as_bytes()[self.i] {
                b'(' | b'[' => depth += 1,
                b')' | b']' => {
                    depth -= 1;
                    if depth == 0 {
                        break;
                    }
                }
                _ => {}
            }
            self.i += 1;
        }
        if depth != 0 {
            return bad(format!("missing ')' after '{word}('"));
        }
        let raw = &self.s[st..self.i];
        self.i += 1;
        let args = split_top(raw);
        let n = args.len();
        let need = |lo: usize, hi: usize| -> GeomResult<()> {
            if n < lo || n > hi {
                bad(format!(
                    "{word}(...) takes {} argument(s), found {n}",
                    if lo == hi { lo.to_string() } else { format!("{lo} to {hi}") }
                ))
            } else {
                Ok(())
            }
        };
        Ok(match word {
            "name" => {
                need(1, 1)?;
                Selector::Name(args[0].clone())
            }
            "tag" => {
                need(1, 1)?;
                Selector::Tag(args[0].clone())
            }
            "region" => {
                need(1, 1)?;
                Selector::Region(args[0].clone())
            }
            "boundary" | "adjacent" | "creases" | "edges" => {
                need(1, 1)?;
                let inner = Box::new(parse(&args[0])?);
                match word {
                    "boundary" => Selector::Boundary(inner),
                    "adjacent" => Selector::Adjacent(inner),
                    _ => Selector::Creases(inner),
                }
            }
            "interface" => {
                need(2, 2)?;
                Selector::Interface(args[0].clone(), if args[1] == "*" { None } else { Some(args[1].clone()) })
            }
            "from" => {
                need(2, 2)?;
                Selector::From(args[0].clone(), args[1].clone())
            }
            "kind" => {
                need(1, 1)?;
                Selector::Kind(match args[0].as_str() {
                    "plane" => SurfKind::Plane,
                    "cylinder" => SurfKind::Cylinder,
                    "elliptic_cylinder" | "elliptic cylinder" => SurfKind::EllipticCylinder,
                    "cone" => SurfKind::Cone,
                    "sphere" => SurfKind::Sphere,
                    "torus" => SurfKind::Torus,
                    "line" => SurfKind::Line,
                    "circle" => SurfKind::Circle,
                    "ellipse" => SurfKind::Ellipse,
                    o => {
                        return bad(format!(
                            "unknown kind '{o}' (plane, cylinder, elliptic_cylinder, cone, sphere, torus, line, circle, ellipse)"
                        ))
                    }
                })
            }
            "radius" => {
                need(1, 2)?;
                Selector::Radius(parse_expr(&args[0]), args.get(1).map(|a| parse_expr(a)))
            }
            "area" => {
                need(1, 1)?;
                let a = &args[0];
                let (cmp, rest) = if let Some(r) = a.strip_prefix("<=") {
                    (Cmp::Le, r)
                } else if let Some(r) = a.strip_prefix(">=") {
                    (Cmp::Ge, r)
                } else if let Some(r) = a.strip_prefix('<') {
                    (Cmp::Lt, r)
                } else if let Some(r) = a.strip_prefix('>') {
                    (Cmp::Gt, r)
                } else {
                    return bad(format!("area(...) needs a comparison like area(>1e-12), found '{a}'"));
                };
                Selector::Area(cmp, parse_expr(rest))
            }
            "plane" => {
                if args.first().is_some_and(|a| a.starts_with('[')) {
                    need(2, 3)?;
                    Selector::PlaneVec(parse_vec3(&args[0])?, parse_expr(&args[1]), args.get(2).map(|a| parse_expr(a)))
                } else {
                    need(1, 2)?;
                    let (ax, val) = args[0].split_once('=').ok_or_else(|| {
                        GeomError(format!("plane(...) needs 'axis = value' or '[nx, ny, nz], d', found '{}'", args[0]))
                    })?;
                    Selector::Plane(axis_of(ax)?, parse_expr(val), args.get(1).map(|a| parse_expr(a)))
                }
            }
            "normal" => {
                need(1, 2)?;
                let a = args[0].as_str();
                let spec = if a.starts_with('[') {
                    NormalSpec::Vector(parse_vec3(a)?)
                } else {
                    let (positive, ax) = match a.as_bytes().first() {
                        Some(b'+') => (true, &a[1..]),
                        Some(b'-') => (false, &a[1..]),
                        _ => (true, a),
                    };
                    NormalSpec::Axis { axis: axis_of(ax)?, positive }
                };
                Selector::Normal(spec, args.get(1).map(|a| parse_expr(a)))
            }
            "extreme" => {
                need(1, 1)?;
                let a = args[0].as_str();
                let (positive, ax) = match a.as_bytes().first() {
                    Some(b'+') => (true, &a[1..]),
                    Some(b'-') => (false, &a[1..]),
                    _ => (true, a),
                };
                Selector::Extreme(axis_of(ax)?, positive)
            }
            "in_box" => {
                need(2, 3)?;
                let mode = match args.get(2).map(String::as_str) {
                    None | Some("within") => BoxMode::Within,
                    Some("touching") => BoxMode::Touching,
                    Some(o) => return bad(format!("in_box mode must be within or touching, found '{o}'")),
                };
                let v0 = parse_box_vec(&args[0])?;
                let v1 = parse_box_vec(&args[1])?;
                match (v0.len(), v1.len()) {
                    (3, 3) => Selector::InBox(
                        [v0[0].clone(), v0[1].clone(), v0[2].clone()],
                        [v1[0].clone(), v1[1].clone(), v1[2].clone()],
                        mode,
                    ),
                    (2, 2) => Selector::InBox2([v0[0].clone(), v0[1].clone()], [v1[0].clone(), v1[1].clone()], mode),
                    _ => {
                        return bad(format!(
                            "in_box(...) vectors in selector must have matching dimensions ([x, y, z] or 2D [x, z]), found '{}' and '{}'",
                            args[0], args[1]
                        ))
                    }
                }
            }
            "sharp" => {
                need(1, 1)?;
                Selector::Sharp(parse_expr(&args[0]))
            }
            "id" => {
                need(1, 1)?;
                Selector::Id(
                    args[0]
                        .parse::<i32>()
                        .map_err(|_| GeomError(format!("id(...) needs an integer, found '{}'", args[0])))?,
                )
            }
            o => {
                let valid = "outer, name(...), tag(...), region(...), boundary(...), creases(...), interface(...), from(...), kind(...), radius(...), area(...), plane(...), normal(...), extreme(...), in_box(...), adjacent(...), sharp(...), id(...)";
                let hint =
                    if o.eq_ignore_ascii_case("exterior") { " (use 'outer' for exterior boundaries)" } else { "" };
                return bad(format!("unknown selector term '{o}'{hint}; valid terms: {valid}"));
            }
        })
    }
}

fn parse(s: &str) -> GeomResult<Selector> {
    let mut p = Parser { s, i: 0 };
    let r = p.sel()?;
    if p.peek().is_some() {
        return bad(format!("unexpected '{}' in selector at position {}", &s[p.i..p.i + 1], p.i + 1));
    }
    Ok(r)
}

fn pe(e: &Expr) -> String {
    e.source()
}

fn pv(v: &[Expr; 3]) -> String {
    format!("[{}, {}, {}]", pe(&v[0]), pe(&v[1]), pe(&v[2]))
}

fn sign_axis(a: Axis, positive: bool) -> String {
    format!("{}{}", if positive { "+" } else { "-" }, a.name())
}

impl std::fmt::Display for Selector {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let bin = |f: &mut std::fmt::Formatter<'_>, a: &Selector, op: &str, b: &Selector| {
            write!(f, "{a} {op} ")?;
            if matches!(b, Selector::Union(..) | Selector::Inter(..) | Selector::Diff(..)) {
                write!(f, "({b})")
            } else {
                write!(f, "{b}")
            }
        };
        match self {
            Selector::Name(n) => write!(f, "name({n})"),
            Selector::Tag(n) => write!(f, "tag({n})"),
            Selector::Region(n) => write!(f, "region({n})"),
            Selector::Boundary(s) => write!(f, "boundary({s})"),
            Selector::Creases(s) => write!(f, "creases({s})"),
            Selector::Outer => write!(f, "outer"),
            Selector::Interface(a, b) => write!(f, "interface({a}, {})", b.as_deref().unwrap_or("*")),
            Selector::From(a, b) => write!(f, "from({a}, {b})"),
            Selector::Kind(k) => write!(f, "kind({})", k.token()),
            Selector::Radius(r, t) => match t {
                Some(t) => write!(f, "radius({}, {})", pe(r), pe(t)),
                None => write!(f, "radius({})", pe(r)),
            },
            Selector::Area(c, v) => {
                let op = match c {
                    Cmp::Lt => "<",
                    Cmp::Le => "<=",
                    Cmp::Gt => ">",
                    Cmp::Ge => ">=",
                };
                write!(f, "area({op}{})", pe(v))
            }
            Selector::Plane(a, v, t) => match t {
                Some(t) => write!(f, "plane({} = {}, {})", a.name(), pe(v), pe(t)),
                None => write!(f, "plane({} = {})", a.name(), pe(v)),
            },
            Selector::PlaneVec(n, d, t) => match t {
                Some(t) => write!(f, "plane({}, {}, {})", pv(n), pe(d), pe(t)),
                None => write!(f, "plane({}, {})", pv(n), pe(d)),
            },
            Selector::Normal(n, t) => {
                let ns = match n {
                    NormalSpec::Axis { axis, positive } => sign_axis(*axis, *positive),
                    NormalSpec::Vector(v) => pv(v),
                };
                match t {
                    Some(t) => write!(f, "normal({ns}, {})", pe(t)),
                    None => write!(f, "normal({ns})"),
                }
            }
            Selector::Extreme(a, p) => write!(f, "extreme({})", sign_axis(*a, *p)),
            Selector::InBox(lo, hi, m) => {
                write!(
                    f,
                    "in_box({}, {}, {})",
                    pv(lo),
                    pv(hi),
                    if *m == BoxMode::Within { "within" } else { "touching" }
                )
            }
            Selector::InBox2(lo, hi, m) => {
                write!(
                    f,
                    "in_box([{}, {}], [{}, {}], {})",
                    pe(&lo[0]),
                    pe(&lo[1]),
                    pe(&hi[0]),
                    pe(&hi[1]),
                    if *m == BoxMode::Within { "within" } else { "touching" }
                )
            }
            Selector::Adjacent(s) => write!(f, "adjacent({s})"),
            Selector::Sharp(deg) => write!(f, "sharp({})", pe(deg)),
            Selector::Id(i) => write!(f, "id({i})"),
            Selector::Union(a, b) => bin(f, a, "|", b),
            Selector::Inter(a, b) => bin(f, a, "&", b),
            Selector::Diff(a, b) => bin(f, a, "-", b),
            Selector::Not(s) => {
                if matches!(**s, Selector::Union(..) | Selector::Inter(..) | Selector::Diff(..)) {
                    write!(f, "!({s})")
                } else {
                    write!(f, "!{s}")
                }
            }
        }
    }
}

impl Selector {
    pub fn parse(text: &str) -> GeomResult<Selector> {
        parse(text)
    }
    pub fn atoms(&self) -> usize {
        match self {
            Selector::Union(a, b) | Selector::Inter(a, b) | Selector::Diff(a, b) => a.atoms() + b.atoms(),
            Selector::Not(a) | Selector::Boundary(a) | Selector::Adjacent(a) | Selector::Creases(a) => 1 + a.atoms(),
            _ => 1,
        }
    }
    pub fn or(self, o: Selector) -> Selector {
        Selector::Union(Box::new(self), Box::new(o))
    }
    pub fn and(self, o: Selector) -> Selector {
        Selector::Inter(Box::new(self), Box::new(o))
    }
    pub fn minus(self, o: Selector) -> Selector {
        Selector::Diff(Box::new(self), Box::new(o))
    }
}

// ------------------------------------------------------------------------------------------------ resolution

struct Ctx<'a> {
    ev: &'a Evaluated,
    warnings: Vec<String>,
    depth: usize,
    no_id: bool,
}

fn num(ev: &Evaluated, e: &Expr, what: &str) -> GeomResult<f64> {
    ev.scene().env.eval(e, what)
}

fn norm3v(v: V3) -> V3 {
    unit3(v)
}

impl Ctx<'_> {
    fn facets(&self) -> EntityKind {
        if self.ev.list.dim == 2 {
            EntityKind::Edges
        } else {
            EntityKind::Faces
        }
    }

    fn empty_warn(&mut self, atom: &Selector, set: EntitySet) -> EntitySet {
        if set.ids.is_empty() {
            let mut msg = format!("'{atom}' matches nothing");
            if self.ev.list.dim == 3 {
                match atom {
                    Selector::Name(n) => {
                        if let Some(prefix) = n.strip_suffix(".bottom") {
                            msg.push_str(&format!(
                                " (hint: 3D boxes use '.zmin' and '.zmax' rather than '.bottom' and '.top'; did you mean 'name({prefix}.zmin)'?)"
                            ));
                        } else if let Some(prefix) = n.strip_suffix(".top") {
                            msg.push_str(&format!(
                                " (hint: 3D boxes use '.zmin' and '.zmax' rather than '.bottom' and '.top'; did you mean 'name({prefix}.zmax)'?)"
                            ));
                        }
                    }
                    Selector::From(f, role) if role == "bottom" || role == "top" => {
                        let zrole = if role == "bottom" { "zmin" } else { "zmax" };
                        msg.push_str(&format!(
                            " (hint: 3D boxes use 'zmin' and 'zmax' rather than 'bottom' and 'top'; did you mean 'from({f}, {zrole})'?)"
                        ));
                    }
                    _ => {}
                }
            } else if self.ev.list.dim == 2 {
                match atom {
                    Selector::Plane(Axis::Y, ..) => {
                        msg.push_str(
                            " (hint: a 2D model lies in the (x, z) plane with y = 0; did you mean 'plane(x = ...)' or 'plane(z = ...)'?)",
                        );
                    }
                    Selector::Normal(NormalSpec::Axis { axis: Axis::Y, .. }, _) => {
                        msg.push_str(
                            " (hint: a 2D model lies in the (x, z) plane with y = 0, so boundaries only have x and z normals; did you mean 'normal(+x)'/'normal(-x)' or 'normal(+z)'/'normal(-z)'?)",
                        );
                    }
                    Selector::Extreme(Axis::Y, _) => {
                        msg.push_str(
                            " (hint: a 2D model lies in the (x, z) plane with y = 0; did you mean an x or z extremum such as 'min(x)'/'max(x)'/'min(z)'/'max(z)'?)",
                        );
                    }
                    _ => {}
                }
            }
            self.warnings.push(msg);
        }
        set
    }

    fn all_facets(&self) -> Vec<u32> {
        (0..self.ev.complex().facet_count() as u32).collect()
    }

    fn all_of_kind(&self, kind: EntityKind) -> EntitySet {
        let cx = self.ev.complex();
        let n = match kind {
            EntityKind::Regions => cx.regions.len(),
            EntityKind::Faces => cx.faces.len(),
            EntityKind::Edges => {
                if self.ev.list.dim == 2 {
                    cx.edges.len()
                } else {
                    cx.edges3.len()
                }
            }
            EntityKind::Vertices => cx.vertices.len(),
        } as u32;
        EntitySet::new(kind, (0..n).collect())
    }

    fn is_polymorphic_box(s: &Selector) -> bool {
        match s {
            Selector::InBox(..) | Selector::InBox2(..) => true,
            Selector::Not(a) => Self::is_polymorphic_box(a),
            Selector::Union(a, b) | Selector::Inter(a, b) | Selector::Diff(a, b) => {
                Self::is_polymorphic_box(a) && Self::is_polymorphic_box(b)
            }
            _ => false,
        }
    }

    fn region_id(&self, name: &str) -> Option<u32> {
        self.ev.complex().regions.iter().position(|r| r.name == name).map(|i| i as u32)
    }

    fn filter(&self, universe: Option<&EntitySet>, f: impl Fn(u32) -> bool) -> Vec<u32> {
        match universe {
            Some(u) if u.kind == self.facets() => u.ids.iter().copied().filter(|&i| f(i)).collect(),
            _ => self.all_facets().into_iter().filter(|&i| f(i)).collect(),
        }
    }

    fn gtol(&self) -> f64 {
        1e-7 * self.ev.bounds().diagonal()
    }

    fn feature_tags(&mut self, tag: &str, out: &mut Vec<EntitySet>) -> GeomResult<()> {
        let list = &self.ev.list;
        let cx = self.ev.complex();
        // tags on features: all facets that descend from the feature (through transforms, patterns and Booleans)
        let mut feats: Vec<u32> = vec![];
        for f in list.features.iter().filter(|f| f.tags.iter().any(|t| t == tag)) {
            let mut stack = vec![f.id];
            while let Some(id) = stack.pop() {
                feats.push(id);
                if let Some(ff) = list.feature(id) {
                    stack.extend(ff.op.inputs());
                }
            }
        }
        for (fid, role, t) in &self.ev.scene().auto_tags {
            if t == tag {
                let ids: Vec<u32> = (0..cx.facet_count() as u32)
                    .filter(|&i| cx.facet_prov(i).iter().any(|p| p.feature == *fid && &p.role == role))
                    .collect();
                out.push(EntitySet::new(self.facets(), ids));
            }
        }
        if !feats.is_empty() {
            let ids: Vec<u32> = (0..cx.facet_count() as u32)
                .filter(|&i| cx.facet_prov(i).iter().any(|p| feats.contains(&p.feature)))
                .collect();
            out.push(EntitySet::new(self.facets(), ids));
        }
        Ok(())
    }

    fn face_matches_box(&self, fi: u32, bx: &Aabb, mode: BoxMode) -> bool {
        let cx = self.ev.complex();
        let fb = cx.facet_bbox(fi);
        match mode {
            BoxMode::Within => {
                if !fb.overlaps(bx) {
                    return false;
                }
                if (0..3).all(|k| fb.lo[k] >= bx.lo[k] && fb.hi[k] <= bx.hi[k])
                    && cx.facet_samples(fi).into_iter().all(|p| bx.contains(p))
                {
                    return true;
                }
                for k in 0..3 {
                    let mut dir = [0.0; 3];
                    dir[k] = 1.0;
                    let (lo_k, hi_k) = facet_proj_range(cx, fi, dir);
                    if lo_k < bx.lo[k] || hi_k > bx.hi[k] {
                        return false;
                    }
                }
                cx.facet_samples(fi).into_iter().all(|p| bx.contains(p))
            }
            BoxMode::Touching => {
                if !fb.overlaps(bx) {
                    return false;
                }
                if cx.facet_samples(fi).into_iter().any(|p| bx.contains(p)) {
                    return true;
                }
                let center = bx.center();
                for (ei, e) in cx.edges3.iter().enumerate() {
                    if e.faces.contains(&fi) && e.bbox.overlaps(bx) {
                        let (q, _) = self.ev.edge3_closest(ei as u32, center);
                        if bx.contains(q) {
                            return true;
                        }
                    }
                }
                // Alternating projection (PocS) between the trimmed CAD face (`facet_project`) and `bx`
                // seeded on the 3x3x3 grid of the clamped overlap box `fb ∩ bx`.
                let ib_lo = [fb.lo[0].max(bx.lo[0]), fb.lo[1].max(bx.lo[1]), fb.lo[2].max(bx.lo[2])];
                let ib_hi = [fb.hi[0].min(bx.hi[0]), fb.hi[1].min(bx.hi[1]), fb.hi[2].min(bx.hi[2])];
                if (0..3).any(|k| ib_lo[k] > ib_hi[k]) {
                    return false;
                }
                for tx in [0.5, 0.0, 1.0] {
                    for ty in [0.5, 0.0, 1.0] {
                        for tz in [0.5, 0.0, 1.0] {
                            let mut q = [
                                ib_lo[0] + tx * (ib_hi[0] - ib_lo[0]),
                                ib_lo[1] + ty * (ib_hi[1] - ib_lo[1]),
                                ib_lo[2] + tz * (ib_hi[2] - ib_lo[2]),
                            ];
                            for _ in 0..4 {
                                let p = cx.facet_project(fi, q);
                                if bx.contains(p) {
                                    return true;
                                }
                                q = [
                                    p[0].clamp(bx.lo[0], bx.hi[0]),
                                    p[1].clamp(bx.lo[1], bx.hi[1]),
                                    p[2].clamp(bx.lo[2], bx.hi[2]),
                                ];
                            }
                        }
                    }
                }
                false
            }
        }
    }

    fn eval_in_box(&mut self, s: &Selector, universe: Option<&EntitySet>, a: V3, b: V3, mode: BoxMode) -> EntitySet {
        let cx = self.ev.complex();
        let facets = self.facets();
        let (lo, hi) =
            ([a[0].min(b[0]), a[1].min(b[1]), a[2].min(b[2])], [a[0].max(b[0]), a[1].max(b[1]), a[2].max(b[2])]);
        let t = self.gtol();
        let bx = Aabb::new(lo, hi).pad(t);
        let two_d = self.ev.list.dim == 2;
        let kind = universe.map_or(facets, |u| u.kind);
        let pool: Vec<u32> = match universe {
            Some(u) if u.kind == kind => u.ids.clone(),
            _ => self.all_of_kind(kind).ids,
        };
        let matches_box = |mut b: Aabb| -> bool {
            if two_d {
                // y is out of the x-z cross-section: ignore it
                b.lo[1] = lo[1];
                b.hi[1] = hi[1];
            }
            match mode {
                BoxMode::Within => (0..3).all(|k| b.lo[k] >= bx.lo[k] && b.hi[k] <= bx.hi[k]),
                BoxMode::Touching => b.overlaps(&bx),
            }
        };
        let ids: Vec<u32> = pool
            .into_iter()
            .filter(|&i| match kind {
                EntityKind::Faces if !two_d => self.face_matches_box(i, &bx, mode),
                k if k == facets => matches_box(cx.facet_bbox(i)),
                EntityKind::Edges => {
                    let e = &cx.edges3[i as usize];
                    let p0 = cx.vertices[e.v0 as usize].p;
                    let p1 = cx.vertices[e.v1 as usize].p;
                    let pm = self.ev.edge3_eval(i, 0.5);
                    let mut b = e.bbox;
                    b.grow(p0);
                    b.grow(p1);
                    b.grow(pm);
                    match mode {
                        BoxMode::Within => {
                            (0..3).all(|k| b.lo[k] >= bx.lo[k] && b.hi[k] <= bx.hi[k])
                                && bx.contains(p0)
                                && bx.contains(p1)
                                && bx.contains(pm)
                        }
                        BoxMode::Touching => {
                            b.overlaps(&bx)
                                && (bx.contains(p0)
                                    || bx.contains(p1)
                                    || bx.contains(pm)
                                    || bx.contains(self.ev.edge3_closest(i, bx.center()).0))
                        }
                    }
                }
                EntityKind::Regions => matches_box(cx.regions[i as usize].bbox),
                EntityKind::Vertices => {
                    let mut p = cx.vertices[i as usize].p;
                    if two_d {
                        p[1] = lo[1];
                    }
                    bx.contains(p)
                }
                _ => false,
            })
            .collect();
        self.empty_warn(s, EntitySet::new(kind, ids))
    }

    fn go(&mut self, s: &Selector, universe: Option<&EntitySet>) -> GeomResult<EntitySet> {
        let cx = self.ev.complex();
        let facets = self.facets();
        Ok(match s {
            Selector::Name(n) => {
                if let Some(sheet) = n.strip_suffix(":edge") {
                    let es = cx.sheet_perimeter_edges(sheet);
                    return Ok(self.empty_warn(s, EntitySet::new(EntityKind::Edges, es)));
                }
                let ids: Vec<u32> = self.all_facets().into_iter().filter(|&i| cx.facet_name(i) == n).collect();
                if ids.is_empty() {
                    let es: Vec<u32> =
                        (0..cx.edges3.len() as u32).filter(|&e| cx.edges3[e as usize].name == *n).collect();
                    if !es.is_empty() {
                        return Ok(EntitySet::new(EntityKind::Edges, es));
                    }
                    if let Some((owner, role)) = n.split_once('.') {
                        let list = &self.ev.list;
                        let prov_ids: Vec<u32> = self
                            .all_facets()
                            .into_iter()
                            .filter(|&i| {
                                cx.facet_prov(i).iter().any(|p| {
                                    p.role == role
                                        && (p.instance == owner
                                            || list.feature(p.feature).is_some_and(|ff| ff.name == owner))
                                })
                            })
                            .collect();
                        if !prov_ids.is_empty() {
                            return Ok(EntitySet::new(facets, prov_ids));
                        }
                    }
                    let vs: Vec<u32> =
                        (0..cx.vertices.len() as u32).filter(|&v| cx.vertices[v as usize].name == *n).collect();
                    self.empty_warn(s, EntitySet::new(if vs.is_empty() { facets } else { EntityKind::Vertices }, vs))
                } else {
                    EntitySet::new(facets, ids)
                }
            }
            Selector::Tag(t) => {
                let mut sets = vec![];
                self.feature_tags(t, &mut sets)?;
                let list = &self.ev.list;
                if self.depth > 8 {
                    return bad(format!("tag '{t}' is defined in terms of itself"));
                }
                for f in &list.features {
                    if let crate::model::Op::Tag { sel, name } = &f.op {
                        if name == t && !f.suppressed {
                            self.depth += 1;
                            let r = self.go(sel, None);
                            self.depth -= 1;
                            sets.push(r?);
                        }
                    }
                }
                let kind = sets.first().map_or(facets, |x| x.kind);
                if sets.iter().any(|x| x.kind != kind) {
                    return bad(format!("tag '{t}' is attached to entities of different kinds"));
                }
                let set = EntitySet::new(kind, sets.into_iter().flat_map(|x| x.ids).collect());
                self.empty_warn(s, set)
            }
            Selector::Region(n) => {
                let ids = self.region_id(n).into_iter().collect();
                self.empty_warn(s, EntitySet::new(EntityKind::Regions, ids))
            }
            Selector::Boundary(inner) => {
                let r = self.go(inner, None)?;
                if r.kind != EntityKind::Regions {
                    return bad(format!("selector boundary(...) needs regions, but '{inner}' selects {:?}", r.kind));
                }
                let ids = self.all_facets().into_iter().filter(|&i| {
                    let (a, b) = cx.facet_sides(i);
                    a.is_some_and(|x| r.ids.contains(&x)) || b.is_some_and(|x| r.ids.contains(&x))
                });
                let set = EntitySet::new(facets, ids.collect());
                self.empty_warn(s, set)
            }
            Selector::Creases(inner) => {
                if self.ev.list.dim != 3 {
                    return bad(
                        "selector creases(...) is only defined for 3D models; in 2D use boundary(...) to select edges",
                    );
                }
                let r = self.go(inner, None)?;
                if r.kind != EntityKind::Faces {
                    return bad(format!("selector creases(...) needs Faces in 3D, but '{inner}' selects {:?}", r.kind));
                }
                let nf = cx.faces.len();
                let mut in_faces = vec![false; nf];
                for &fi in &r.ids {
                    if (fi as usize) < nf {
                        in_faces[fi as usize] = true;
                    }
                }
                let ids: Vec<u32> = (0..cx.edges3.len() as u32)
                    .filter(|&ei| {
                        cx.edges3[ei as usize].faces.iter().any(|&fi| (fi as usize) < nf && in_faces[fi as usize])
                    })
                    .collect();
                self.empty_warn(s, EntitySet::new(EntityKind::Edges, ids))
            }
            Selector::Outer => {
                let ids = self.filter(universe, |i| {
                    let (a, b) = cx.facet_sides(i);
                    (a.is_none() != b.is_none()) && !cx.facet_is_conductor_cavity(i)
                });
                EntitySet::new(facets, ids)
            }
            Selector::Interface(a, b) => {
                let (ra, rb) = (self.region_id(a), b.as_ref().map(|b| self.region_id(b)));
                if ra.is_none() || matches!(rb, Some(None)) {
                    self.warnings.push(format!("'{s}': no region with that name"));
                    return Ok(EntitySet::new(facets, vec![]));
                }
                let ra = ra.unwrap();
                let ids = self.filter(None, |i| {
                    let (l, r) = cx.facet_sides(i);
                    match rb {
                        None => l == Some(ra) || r == Some(ra),
                        Some(rb) => (l == Some(ra) && r == rb) || (r == Some(ra) && l == rb),
                    }
                });
                self.empty_warn(s, EntitySet::new(facets, ids))
            }
            Selector::From(f, role) => {
                let list = &self.ev.list;
                let ids = self.filter(None, |i| {
                    cx.facet_prov(i).iter().any(|p| {
                        &p.role == role && (&p.instance == f || list.feature(p.feature).is_some_and(|ff| &ff.name == f))
                    })
                });
                self.empty_warn(s, EntitySet::new(facets, ids))
            }
            Selector::Kind(k) => {
                let want = k.facet_kind_str();
                let ids = self.filter(universe, |i| cx.facet_kind(i) == want);
                self.empty_warn(s, EntitySet::new(facets, ids))
            }
            Selector::Radius(r, t) => {
                let rv = num(self.ev, r, "radius()")?;
                let tv = match t {
                    Some(t) => num(self.ev, t, "radius() tolerance")?,
                    None => 1e-6 * rv.abs(),
                };
                let ids = self.filter(universe, |i| cx.facet_radius(i).is_some_and(|x| (x - rv).abs() <= tv));
                self.empty_warn(s, EntitySet::new(facets, ids))
            }
            Selector::Area(c, v) => {
                let v = num(self.ev, v, "area()")?;
                let ids = self.filter(universe, |i| {
                    let m = cx.facet_measure(i);
                    match c {
                        Cmp::Lt => m < v,
                        Cmp::Le => m <= v,
                        Cmp::Gt => m > v,
                        Cmp::Ge => m >= v,
                    }
                });
                self.empty_warn(s, EntitySet::new(facets, ids))
            }
            Selector::Plane(ax, v, t) => {
                let (v, t) = (
                    num(self.ev, v, "plane()")?,
                    match t {
                        Some(t) => num(self.ev, t, "plane() tolerance")?,
                        None => self.gtol(),
                    },
                );
                if self.ev.list.dim == 2 && *ax == Axis::Y {
                    return Ok(self.empty_warn(s, EntitySet::new(facets, Vec::new())));
                }
                let k = ax.index();
                let ids = self.filter(universe, |i| {
                    let b = cx.facet_bbox(i);
                    (b.lo[k] - v).abs() <= t && (b.hi[k] - v).abs() <= t
                });
                self.empty_warn(s, EntitySet::new(facets, ids))
            }
            Selector::PlaneVec(nv, d, t) => {
                let raw_n = [
                    num(self.ev, &nv[0], "plane()")?,
                    num(self.ev, &nv[1], "plane()")?,
                    num(self.ev, &nv[2], "plane()")?,
                ];
                let nl = norm3(raw_n);
                if nl <= 1e-12 {
                    return bad("selector plane(...) needs a nonzero normal vector");
                }
                let n_unit = mul3(raw_n, 1.0 / nl);
                let d_unit = num(self.ev, d, "plane()")? / nl;
                let t = match t {
                    Some(te) => num(self.ev, te, "plane() tolerance")?,
                    None => self.gtol(),
                };
                let ids = self.filter(universe, |i| {
                    let (lo, hi) = facet_proj_range(cx, i, n_unit);
                    (lo - d_unit).abs() <= t && (hi - d_unit).abs() <= t
                });
                self.empty_warn(s, EntitySet::new(facets, ids))
            }
            Selector::Normal(n, t) => {
                let dir = match n {
                    NormalSpec::Axis { axis, positive } => {
                        let mut d = [0.0; 3];
                        d[axis.index()] = if *positive { 1.0 } else { -1.0 };
                        d
                    }
                    NormalSpec::Vector(v) => norm3v([
                        num(self.ev, &v[0], "normal()")?,
                        num(self.ev, &v[1], "normal()")?,
                        num(self.ev, &v[2], "normal()")?,
                    ]),
                };
                let ang = match t {
                    Some(t) => num(self.ev, t, "normal() tolerance")?,
                    None => 0.5,
                };
                let cos_tol = ang.to_radians().cos();
                let ids = self.filter(universe, |i| {
                    let interface = {
                        let (a, b) = cx.facet_sides(i);
                        a.is_some() && b.is_some()
                    };
                    cx.facet_normals(i).iter().all(|n| {
                        let d = dot3(*n, dir);
                        d >= cos_tol || (interface && -d >= cos_tol)
                    })
                });
                self.empty_warn(s, EntitySet::new(facets, ids))
            }
            Selector::Extreme(ax, pos) => {
                if self.ev.list.dim == 2 && *ax == Axis::Y {
                    return Ok(self.empty_warn(s, EntitySet::new(facets, Vec::new())));
                }
                let mut dir = [0.0; 3];
                dir[ax.index()] = if *pos { 1.0 } else { -1.0 };
                let t = self.gtol();
                let pool = self.filter(universe, |_| true);
                let ranges: Vec<(u32, f64, f64)> = pool
                    .into_iter()
                    .map(|i| {
                        let (lo_d, hi_d) = facet_proj_range(cx, i, dir);
                        (i, lo_d, hi_d)
                    })
                    .collect();
                let best = ranges.iter().map(|&(_, _, hi_d)| hi_d).fold(f64::NEG_INFINITY, f64::max);
                let mut ids: Vec<u32> = ranges
                    .iter()
                    .filter_map(|&(i, lo_d, hi_d)| {
                        if (hi_d - best).abs() > t {
                            return None;
                        }
                        if hi_d - lo_d <= t
                            || (facet_is_curved(cx, i)
                                && curved_extreme_normal_align(cx, i, dir, best, t) >= 1.0 - 1e-4)
                        {
                            Some(i)
                        } else {
                            None
                        }
                    })
                    .collect();
                if ids.is_empty() {
                    ids = ranges
                        .into_iter()
                        .filter_map(|(i, _, hi_d)| {
                            if (hi_d - best).abs() <= t
                                && facet_is_curved(cx, i)
                                && curved_extreme_normal_align(cx, i, dir, best, t) > 1e-6
                            {
                                Some(i)
                            } else {
                                None
                            }
                        })
                        .collect();
                }
                self.empty_warn(s, EntitySet::new(facets, ids))
            }
            Selector::InBox(lo, hi, mode) => {
                let ev3 = |v: &[Expr; 3]| -> GeomResult<V3> {
                    Ok([
                        num(self.ev, &v[0], "in_box()")?,
                        num(self.ev, &v[1], "in_box()")?,
                        num(self.ev, &v[2], "in_box()")?,
                    ])
                };
                let (a, b) = (ev3(lo)?, ev3(hi)?);
                self.eval_in_box(s, universe, a, b, *mode)
            }
            Selector::InBox2(lo, hi, mode) => {
                if self.ev.list.dim != 2 {
                    return bad(
                        "2-component [x, z] vectors in in_box(...) selector are only valid for 2D models; in 3D use [x, y, z]",
                    );
                }
                let ev2 = |v: &[Expr; 2]| -> GeomResult<V3> {
                    Ok([num(self.ev, &v[0], "in_box()")?, 0.0, num(self.ev, &v[1], "in_box()")?])
                };
                let (a, b) = (ev2(lo)?, ev2(hi)?);
                self.eval_in_box(s, universe, a, b, *mode)
            }
            Selector::Adjacent(inner) => {
                let r = self.go(inner, None)?;
                match r.kind {
                    EntityKind::Regions => {
                        let nr = cx.regions.len();
                        let mut selected = vec![false; nr];
                        for &ri in &r.ids {
                            if (ri as usize) < nr {
                                selected[ri as usize] = true;
                            }
                        }
                        let mut adj = vec![false; nr];
                        for i in 0..cx.facet_count() as u32 {
                            let (a, b) = cx.facet_sides(i);
                            if let (Some(ra), Some(rb)) = (a, b) {
                                if (ra as usize) < nr && (rb as usize) < nr {
                                    if selected[ra as usize] && !selected[rb as usize] {
                                        adj[rb as usize] = true;
                                    }
                                    if selected[rb as usize] && !selected[ra as usize] {
                                        adj[ra as usize] = true;
                                    }
                                }
                            }
                        }
                        let ids = (0..nr as u32).filter(|&ri| adj[ri as usize]).collect();
                        EntitySet::new(EntityKind::Regions, ids)
                    }
                    EntityKind::Faces if facets == EntityKind::Faces => {
                        let nf = cx.faces.len();
                        let mut selected = vec![false; nf];
                        for &fi in &r.ids {
                            if (fi as usize) < nf {
                                selected[fi as usize] = true;
                            }
                        }
                        let mut adj = vec![false; nf];
                        for e in &cx.edges3 {
                            if e.faces.iter().any(|&fi| (fi as usize) < nf && selected[fi as usize]) {
                                for &fj in &e.faces {
                                    if (fj as usize) < nf && !selected[fj as usize] {
                                        adj[fj as usize] = true;
                                    }
                                }
                            }
                        }
                        let ids = (0..nf as u32).filter(|&fi| adj[fi as usize]).collect();
                        EntitySet::new(EntityKind::Faces, ids)
                    }
                    EntityKind::Edges if facets == EntityKind::Edges => {
                        let ne = cx.edges.len();
                        let nv = cx.vertices.len();
                        let mut selected = vec![false; ne];
                        let mut touched_v = vec![false; nv];
                        for &ei in &r.ids {
                            if let Some(ed) = cx.edges.get(ei as usize) {
                                selected[ei as usize] = true;
                                if (ed.v0 as usize) < nv {
                                    touched_v[ed.v0 as usize] = true;
                                }
                                if (ed.v1 as usize) < nv {
                                    touched_v[ed.v1 as usize] = true;
                                }
                            }
                        }
                        let mut adj = vec![false; ne];
                        for (vi, &tv) in touched_v.iter().enumerate() {
                            if tv {
                                for &ej in &cx.vertices[vi].edges {
                                    if (ej as usize) < ne && !selected[ej as usize] {
                                        adj[ej as usize] = true;
                                    }
                                }
                            }
                        }
                        let ids = (0..ne as u32).filter(|&ei| adj[ei as usize]).collect();
                        EntitySet::new(EntityKind::Edges, ids)
                    }
                    k => {
                        return bad(format!(
                            "selector adjacent(...) is defined for regions and {facets:?}, but '{inner}' selects {k:?}"
                        ))
                    }
                }
            }
            Selector::Sharp(deg_expr) => {
                let deg = num(self.ev, deg_expr, "sharp()")?;
                if !deg.is_finite() || !(0.0..=180.0).contains(&deg) {
                    return bad(format!(
                        "selector sharp(...) threshold {deg} must be finite and in [0.0, 180.0] degrees"
                    ));
                }
                if self.ev.list.dim == 3 {
                    let pool: Vec<u32> = match universe {
                        Some(u) if u.kind == EntityKind::Edges => u.ids.clone(),
                        _ => (0..cx.edges3.len() as u32).collect(),
                    };
                    let ids = pool.into_iter().filter(|&ei| edge3_max_dihedral_deg(self.ev, ei) > deg + 1e-9).collect();
                    self.empty_warn(s, EntitySet::new(EntityKind::Edges, ids))
                } else {
                    let turn = vertex_max_turning_deg_2d(cx);
                    let pool: Vec<u32> = match universe {
                        Some(u) if u.kind == EntityKind::Vertices => u.ids.clone(),
                        _ => (0..cx.vertices.len() as u32).collect(),
                    };
                    let ids = pool
                        .into_iter()
                        .filter(|&vi| turn.get(vi as usize).copied().unwrap_or(0.0) + 1e-9 >= deg)
                        .collect();
                    self.empty_warn(s, EntitySet::new(EntityKind::Vertices, ids))
                }
            }
            Selector::Id(n) => {
                if self.no_id {
                    return bad("id(...) cannot be used inside a label pin");
                }
                let lm = crate::labels::compile(self.ev)?;
                let ids = lm.edges_of_label(*n);
                self.empty_warn(s, EntitySet::new(facets, ids))
            }
            Selector::Union(a, b) | Selector::Inter(a, b) | Selector::Diff(a, b) => {
                let (poly_a, poly_b) = (Self::is_polymorphic_box(a), Self::is_polymorphic_box(b));
                let (x, y) = match s {
                    Selector::Inter(..) => {
                        if poly_a && !poly_b {
                            let y = self.go(b, universe)?;
                            let x = self.go(a, Some(&y))?;
                            (x, y)
                        } else {
                            let x = self.go(a, universe)?;
                            let y = self.go(b, Some(&x))?;
                            (x, y)
                        }
                    }
                    Selector::Diff(..) => {
                        if poly_a && !poly_b {
                            let y = self.go(b, universe)?;
                            let full = self.all_of_kind(y.kind);
                            let x = self.go(a, Some(universe.unwrap_or(&full)))?;
                            (x, y)
                        } else {
                            let x = self.go(a, universe)?;
                            let y = if poly_b { self.go(b, Some(&x))? } else { self.go(b, universe)? };
                            (x, y)
                        }
                    }
                    Selector::Union(..) => {
                        if poly_a && !poly_b {
                            let y = self.go(b, universe)?;
                            let full = self.all_of_kind(y.kind);
                            let x = self.go(a, Some(universe.unwrap_or(&full)))?;
                            (x, y)
                        } else if !poly_a && poly_b {
                            let x = self.go(a, universe)?;
                            let full = self.all_of_kind(x.kind);
                            let y = self.go(b, Some(universe.unwrap_or(&full)))?;
                            (x, y)
                        } else {
                            (self.go(a, universe)?, self.go(b, universe)?)
                        }
                    }
                    _ => unreachable!(),
                };
                if x.kind != y.kind && !x.ids.is_empty() && !y.ids.is_empty() {
                    return bad(format!(
                        "cannot combine {:?} ('{a}') with {:?} ('{b}') in one selector",
                        x.kind, y.kind
                    ));
                }
                let kind = if x.ids.is_empty() { y.kind } else { x.kind };
                let ids = match s {
                    Selector::Union(..) => x.ids.iter().chain(&y.ids).copied().collect(),
                    Selector::Inter(..) => x.ids.iter().copied().filter(|i| y.ids.contains(i)).collect(),
                    _ => x.ids.iter().copied().filter(|i| !y.ids.contains(i)).collect(),
                };
                EntitySet::new(kind, ids)
            }
            Selector::Not(a) => {
                let target_kind = if Self::is_polymorphic_box(a) { universe.map(|u| u.kind) } else { None };
                let full_opt = target_kind.map(|k| self.all_of_kind(k));
                let x = self.go(a, full_opt.as_ref())?;
                let full = full_opt.unwrap_or_else(|| self.all_of_kind(x.kind));
                EntitySet::new(x.kind, full.ids.into_iter().filter(|i| !x.ids.contains(i)).collect())
            }
        })
    }
}

impl Evaluated {
    /// Resolves a selector to an entity set plus warnings (an empty result is a warning, not an error).
    pub fn resolve(&self, sel: &Selector) -> GeomResult<Resolved> {
        self.resolve_inner(sel, false)
    }

    pub(crate) fn resolve_inner(&self, sel: &Selector, no_id: bool) -> GeomResult<Resolved> {
        let mut c = Ctx { ev: self, warnings: vec![], depth: 0, no_id };
        let set = c.go(sel, None)?;
        let mut warnings = c.warnings;
        if set.ids.is_empty() && warnings.is_empty() {
            warnings.push(format!("'{sel}' matches nothing"));
        }
        Ok(Resolved { set, warnings })
    }

    /// Selectors, simplest first, that each resolve to exactly `picked`; empty if none does.
    pub fn suggest(&self, picked: &EntitySet) -> Vec<Selector> {
        let cx = self.complex();
        let mut cands: Vec<Selector> = vec![];
        let facets = if self.list.dim == 2 { EntityKind::Edges } else { EntityKind::Faces };
        if picked.ids.is_empty() {
            return vec![];
        }
        match picked.kind {
            EntityKind::Regions => {
                let names: Vec<&str> = picked.ids.iter().map(|&i| cx.regions[i as usize].name.as_str()).collect();
                let mut it = names.iter().map(|n| Selector::Region(n.to_string()));
                let first = it.next().unwrap();
                cands.push(it.fold(first, |a, b| a.or(b)));
            }
            EntityKind::Vertices => {
                let mut names: Vec<&str> = picked.ids.iter().map(|&i| cx.vertices[i as usize].name.as_str()).collect();
                names.sort_unstable();
                names.dedup();
                cands.extend(names.iter().map(|n| Selector::Name(n.to_string())));
            }
            k if k == facets => {
                let mut names: Vec<&str> = picked.ids.iter().map(|&i| cx.facet_name(i)).collect();
                names.sort_unstable();
                names.dedup();
                let tags: Vec<String> = {
                    let mut t: Vec<String> = self.list.features.iter().flat_map(|f| f.tags.iter().cloned()).collect();
                    t.extend(self.list.features.iter().filter_map(|f| {
                        if let crate::model::Op::Tag { name, .. } = &f.op {
                            Some(name.clone())
                        } else {
                            None
                        }
                    }));
                    t.extend(self.scene().auto_tags.iter().map(|x| x.2.clone()));
                    t.sort();
                    t.dedup();
                    t
                };
                cands.extend(tags.into_iter().map(Selector::Tag));
                cands.extend(names.iter().map(|n| Selector::Name(n.to_string())));
                if names.len() > 1 && names.len() <= 4 {
                    let mut it = names.iter().map(|n| Selector::Name(n.to_string()));
                    let first = it.next().unwrap();
                    cands.push(it.fold(first, |a, b| a.or(b)));
                }
                // region based
                let sides: Vec<(Option<u32>, Option<u32>)> = picked.ids.iter().map(|&i| cx.facet_sides(i)).collect();
                for (ri, r) in cx.regions.iter().enumerate() {
                    cands.push(Selector::Boundary(Box::new(Selector::Region(r.name.clone()))));
                    cands.push(Selector::Interface(r.name.clone(), None));
                    for (rj, o) in cx.regions.iter().enumerate().skip(ri + 1) {
                        cands.push(Selector::Interface(r.name.clone(), Some(o.name.clone())));
                        let _ = rj;
                    }
                    let _ = &sides;
                }
                cands.push(Selector::Outer);
                // from(feature, role)
                let mut froms: Vec<(String, String)> = picked
                    .ids
                    .iter()
                    .flat_map(|&i| {
                        cx.facet_prov(i).iter().map(|p| {
                            (
                                self.list.feature(p.feature).map_or(p.instance.clone(), |f| f.name.clone()),
                                p.role.clone(),
                            )
                        })
                    })
                    .collect();
                froms.sort();
                froms.dedup();
                cands.extend(froms.into_iter().map(|(f, r)| Selector::From(f, r)));
                // geometric predicates on the picked set's extent
                let mut bb = Aabb::EMPTY;
                for &i in &picked.ids {
                    bb = bb.union(&cx.facet_bbox(i));
                }
                let t = 1e-7 * self.bounds().diagonal();
                let bx = |m: BoxMode| {
                    Selector::InBox(
                        [0, 1, 2].map(|k| Expr::Num(bb.lo[k] - t)),
                        [0, 1, 2].map(|k| Expr::Num(bb.hi[k] + t)),
                        m,
                    )
                };
                let mut geom: Vec<Selector> = vec![bx(BoxMode::Within)];
                for ax in [Axis::X, Axis::Y, Axis::Z] {
                    let k = ax.index();
                    if bb.hi[k] - bb.lo[k] <= t && (self.list.dim == 3 || k != 1) {
                        geom.push(Selector::Plane(ax, Expr::Num(bb.lo[k]), None));
                    }
                    for pos in [true, false] {
                        geom.push(Selector::Normal(NormalSpec::Axis { axis: ax, positive: pos }, None));
                        geom.push(Selector::Extreme(ax, pos));
                    }
                }
                let base: Vec<Selector> = names.iter().map(|n| Selector::Name(n.to_string())).collect();
                for g in &geom {
                    cands.push(g.clone());
                    if base.len() == 1 {
                        cands.push(base[0].clone().and(g.clone()));
                    }
                    for r in &cx.regions {
                        cands.push(Selector::Boundary(Box::new(Selector::Region(r.name.clone()))).and(g.clone()));
                    }
                }
                for g in &geom {
                    for n in &names {
                        cands.push(Selector::Name(n.to_string()).and(g.clone()));
                    }
                }
                if picked.ids.len() == 1 {
                    if let Ok(lm) = crate::labels::compile(self) {
                        if let Some(l) = lm.label_of_edge(picked.ids[0]) {
                            cands.push(Selector::Id(l));
                        }
                    }
                }
            }
            _ => {}
        }
        let mut out: Vec<(usize, String, Selector)> = vec![];
        for c in cands {
            if let Ok(r) = self.resolve(&c) {
                if r.set == *picked {
                    let t = c.to_string();
                    if !out.iter().any(|o| o.1 == t) {
                        out.push((c.atoms(), t, c));
                    }
                }
            }
        }
        out.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        out.into_iter().map(|o| o.2).collect()
    }
}

fn facet_is_curved(cx: &Complex, i: u32) -> bool {
    !matches!(cx.facet_kind(i), "plane" | "line")
}

fn solve_quad_roots(a: f64, b: f64, c: f64, out: &mut [f64; 2]) -> usize {
    let scale = a.abs().max(b.abs()).max(c.abs());
    if scale == 0.0 {
        return 0;
    }
    if a.abs() <= 1e-14 * scale {
        if b.abs() <= 1e-14 * scale {
            return 0;
        }
        out[0] = -c / b;
        return 1;
    }
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 {
        if disc > -1e-15 * b * b {
            out[0] = -0.5 * b / a;
            return 1;
        }
        return 0;
    }
    let sq = disc.sqrt();
    let q = -0.5 * (b + sq.copysign(b));
    out[0] = q / a;
    out[1] = if q.abs() > 1e-300 { c / q } else { -b / a };
    2
}

/// Exact candidate interior stationary parameters of `dot2(n2, c.eval(t))` on `(c, t0, t1)`.
fn curve_stationary_params_2d(c: &Curve, t0: f64, t1: f64, n2: V2, out: &mut Vec<f64>) {
    let (lo, hi) = (t0.min(t1), t0.max(t1));
    match *c {
        Curve::Line { .. } => {}
        Curve::Circle { .. } => {
            if n2[0] != 0.0 || n2[1] != 0.0 {
                let th = n2[1].atan2(n2[0]);
                for cand in [th, th + std::f64::consts::PI] {
                    if c.in_range(cand, t0, t1, 1e-12) {
                        out.push(cand);
                    }
                }
            }
        }
        Curve::Ellipse { a, b, phi, .. } => {
            let (sp, cp) = phi.sin_cos();
            let alpha = a * (n2[0] * cp + n2[1] * sp);
            let beta = b * (-n2[0] * sp + n2[1] * cp);
            if alpha != 0.0 || beta != 0.0 {
                let th = beta.atan2(alpha);
                for cand in [th, th + std::f64::consts::PI] {
                    if c.in_range(cand, t0, t1, 1e-12) {
                        out.push(cand);
                    }
                }
            }
        }
        Curve::QuadraticBezier { p0, p1, p2 } => {
            let (f0, f1, f2) = (dot2(n2, p0), dot2(n2, p1), dot2(n2, p2));
            let den = f0 - 2.0 * f1 + f2;
            if den.abs() > 1e-30 {
                let t = (f0 - f1) / den;
                if t > lo && t < hi {
                    out.push(t);
                }
            }
        }
        Curve::CubicBezier { p0, p1, p2, p3 } => {
            let (f0, f1, f2, f3) = (dot2(n2, p0), dot2(n2, p1), dot2(n2, p2), dot2(n2, p3));
            let (d0, d1, d2) = (f1 - f0, f2 - f1, f3 - f2);
            let mut roots = [0.0; 2];
            let nr = solve_quad_roots(d0 - 2.0 * d1 + d2, 2.0 * (d1 - d0), d0, &mut roots);
            for &t in &roots[..nr] {
                if t > lo && t < hi {
                    out.push(t);
                }
            }
        }
    }
}

/// Exact `[min, max]` of `dot2(n2, c.eval(t))` over `t in [t0, t1]`.
fn curve_proj_range_2d(c: &Curve, t0: f64, t1: f64, n2: V2) -> (f64, f64) {
    let va = dot2(n2, c.eval(t0));
    let vb = dot2(n2, c.eval(t1));
    let (mut lo, mut hi) = (va.min(vb), va.max(vb));
    let mut cands = Vec::with_capacity(4);
    curve_stationary_params_2d(c, t0, t1, n2, &mut cands);
    for tc in cands {
        let v = dot2(n2, c.eval(tc));
        lo = lo.min(v);
        hi = hi.max(v);
    }
    (lo, hi)
}

fn aabb_proj_range(b: Aabb, dir_world: V3) -> (f64, f64) {
    if b.is_empty() {
        return (f64::INFINITY, f64::NEG_INFINITY);
    }
    let mut lo = 0.0;
    let mut hi = 0.0;
    for ((&d, &lo_k), &hi_k) in dir_world.iter().zip(&b.lo).zip(&b.hi) {
        let a = d * lo_k;
        let c = d * hi_k;
        lo += a.min(c);
        hi += a.max(c);
    }
    (lo, hi)
}

/// Exact `[min, max]` of `dot3(dir_world, p)` over all points `p` of facet `i` (`||dir_world|| == 1`).
fn facet_proj_range(cx: &Complex, i: u32, dir_world: V3) -> (f64, f64) {
    let n_int = cx.iv(dir_world);
    if cx.dim != 3 {
        let Some(ed) = cx.edges.get(i as usize) else {
            return (f64::INFINITY, f64::NEG_INFINITY);
        };
        let Some(c) = cx.curves.get(ed.curve as usize) else {
            return aabb_proj_range(ed.bbox, dir_world);
        };
        return curve_proj_range_2d(c, ed.t0, ed.t1, [n_int[0], n_int[1]]);
    }

    let Some(f) = cx.faces.get(i as usize) else {
        return (f64::INFINITY, f64::NEG_INFINITY);
    };
    if cx.stack.is_none() && cx.planar.is_empty() {
        if let Some(cx3) = cx.complex3() {
            if let Some(plc) = &cx3.tagged_plc {
                let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
                for t in &plc.tris {
                    if t.face_id.0 != i {
                        continue;
                    }
                    for &vi in &t.v {
                        let d = dot3(dir_world, plc.verts[vi as usize]);
                        lo = lo.min(d);
                        hi = hi.max(d);
                    }
                }
                for (ei, e) in cx.edges3.iter().enumerate() {
                    if e.faces.contains(&i) {
                        if let Some(cr) = cx3.crease(ei as u32) {
                            for k in 0..=16 {
                                let d = dot3(dir_world, cr.eval((k as f64) / 16.0));
                                lo = lo.min(d);
                                hi = hi.max(d);
                            }
                        }
                    }
                }
                if cx3.surface_of(i).is_some_and(|s| s.kind_name() != "plane") && !f.bbox.is_empty() {
                    let far = 16.0 * f.bbox.diagonal().max(1.0);
                    let q_hi = cx.facet_project(i, add3(f.bbox.center(), mul3(dir_world, far)));
                    let q_lo = cx.facet_project(i, sub3(f.bbox.center(), mul3(dir_world, far)));
                    for q in [q_lo, q_hi] {
                        let d = dot3(dir_world, q);
                        lo = lo.min(d);
                        hi = hi.max(d);
                    }
                }
                return if lo <= hi { (lo, hi) } else { aabb_proj_range(f.bbox, dir_world) };
            }
        }
    }
    match f.geom {
        FaceGeom::Planar { plane, cell } => {
            let Some(pd) = cx.planar.get(plane as usize) else {
                return aabb_proj_range(f.bbox, dir_world);
            };
            let Some(reg) = pd.cx.regions.get(cell as usize) else {
                return aabb_proj_range(f.bbox, dir_world);
            };
            let base = dot3(n_int, pd.o);
            let n2 = [dot3(n_int, pd.u), dot3(n_int, pd.v)];
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            let has_outer = reg.loops.iter().any(|&li| pd.cx.loops[li as usize].area > 0.0);
            for &li in &reg.loops {
                let lp = &pd.cx.loops[li as usize];
                if has_outer && lp.area <= 0.0 {
                    continue;
                }
                for &(e2, _) in &lp.edges {
                    let ed = &pd.cx.edges[e2 as usize];
                    let (elo, ehi) = curve_proj_range_2d(&pd.cx.curves[ed.curve as usize], ed.t0, ed.t1, n2);
                    lo = lo.min(base + elo);
                    hi = hi.max(base + ehi);
                }
            }
            if lo <= hi {
                (lo, hi)
            } else {
                aabb_proj_range(f.bbox, dir_world)
            }
        }
        FaceGeom::Cap { cell, z } => {
            let Some(ov) = cx.stack.as_ref().map(|s| &s.overlay) else {
                return aabb_proj_range(f.bbox, dir_world);
            };
            let Some(reg) = ov.regions.get(cell as usize) else {
                return aabb_proj_range(f.bbox, dir_world);
            };
            let base = n_int[2] * z;
            let n2 = [n_int[0], n_int[1]];
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            let has_outer = reg.loops.iter().any(|&li| ov.loops[li as usize].area > 0.0);
            for &li in &reg.loops {
                let lp = &ov.loops[li as usize];
                if has_outer && lp.area <= 0.0 {
                    continue;
                }
                for &(e2, _) in &lp.edges {
                    let ed = &ov.edges[e2 as usize];
                    let (elo, ehi) = curve_proj_range_2d(&ov.curves[ed.curve as usize], ed.t0, ed.t1, n2);
                    lo = lo.min(base + elo);
                    hi = hi.max(base + ehi);
                }
            }
            if lo <= hi {
                (lo, hi)
            } else {
                aabb_proj_range(f.bbox, dir_world)
            }
        }
        FaceGeom::Lateral { edge, z0, z1 } => {
            let Some(ov) = cx.stack.as_ref().map(|s| &s.overlay) else {
                return aabb_proj_range(f.bbox, dir_world);
            };
            let Some(ed) = ov.edges.get(edge as usize) else {
                return aabb_proj_range(f.bbox, dir_world);
            };
            let (clo, chi) = curve_proj_range_2d(&ov.curves[ed.curve as usize], ed.t0, ed.t1, [n_int[0], n_int[1]]);
            let (za, zb) = (n_int[2] * z0, n_int[2] * z1);
            (clo + za.min(zb), chi + za.max(zb))
        }
        FaceGeom::Quadric(b) => {
            if f.bbox.is_empty() {
                if let Some(surf) = cx.facet_surface(i) {
                    let hit_hi = surf.project(mul3(dir_world, 1e6));
                    let hit_lo = surf.project(mul3(dir_world, -1e6));
                    let a = dot3(dir_world, hit_lo.p);
                    let c = dot3(dir_world, hit_hi.p);
                    return (a.min(c), a.max(c));
                }
            }
            let nr = n_int[0].hypot(n_int[1]);
            let nz = n_int[2];
            match b {
                crate::prim::Body::Sphere { c, r } => {
                    let c0 = dot3(n_int, c);
                    (c0 - r, c0 + r)
                }
                crate::prim::Body::Torus { c, big, small } => {
                    let c0 = dot3(n_int, c);
                    let ext = big * nr + small;
                    (c0 - ext, c0 + ext)
                }
                crate::prim::Body::Disk { c, r, .. } | crate::prim::Body::Annulus { c, r_out: r, .. } => {
                    let c0 = dot3(n_int, c);
                    (c0 - r * nr, c0 + r * nr)
                }
                crate::prim::Body::CylSide { c, r, h, .. } => {
                    let c0 = dot3(n_int, c);
                    let z_lo = 0.0_f64.min(nz * h);
                    let z_hi = 0.0_f64.max(nz * h);
                    (c0 - r * nr + z_lo, c0 + r * nr + z_hi)
                }
                crate::prim::Body::Cone { c, r0, r1, h } | crate::prim::Body::ConeSide { c, r0, r1, h, .. } => {
                    let c0 = dot3(n_int, c);
                    let c1 = c0 + nz * h;
                    let lo = (c0 - r0 * nr).min(c1 - r1 * nr);
                    let hi = (c0 + r0 * nr).max(c1 + r1 * nr);
                    (lo, hi)
                }
            }
        }
    }
}

/// Maximum `|dot(n_world, dir_world)|` over points on curved facet `i` that achieve `dot(dir_world, p) == best` within `tol`.
fn curved_extreme_normal_align(cx: &Complex, i: u32, dir_world: V3, best: f64, tol: f64) -> f64 {
    let n_int = cx.iv(dir_world);
    let n2 = [n_int[0], n_int[1]];
    let curve_align = |c: &Curve, t0: f64, t1: f64, z_int: f64| -> f64 {
        let mut cands = vec![t0, t1];
        curve_stationary_params_2d(c, t0, t1, n2, &mut cands);
        let mut max_align = 0.0_f64;
        for tc in cands {
            let q = c.eval(tc);
            let pw = cx.wv([q[0], q[1], z_int]);
            if (dot3(dir_world, pw) - best).abs() <= tol {
                let tg = c.tangent(tc);
                let nw = cx.wv([tg[1], -tg[0], 0.0]);
                max_align = max_align.max(dot3(nw, dir_world).abs());
            }
        }
        max_align
    };

    if cx.dim != 3 {
        let Some(ed) = cx.edges.get(i as usize) else {
            return 0.0;
        };
        let Some(c) = cx.curves.get(ed.curve as usize) else {
            return 0.0;
        };
        return curve_align(c, ed.t0, ed.t1, 0.0);
    }

    let Some(f) = cx.faces.get(i as usize) else {
        return 0.0;
    };
    if cx.stack.is_none() && cx.planar.is_empty() {
        if let Some(cx3) = cx.complex3() {
            if let (Some(surf), Some(plc)) = (cx3.surface_of(i), cx3.tagged_plc.as_ref()) {
                let mut max_align = 0.0_f64;
                let far = 16.0 * f.bbox.diagonal().max(1.0);
                let q_ext = cx.facet_project(i, add3(f.bbox.center(), mul3(dir_world, far)));
                if (dot3(dir_world, q_ext) - best).abs() <= tol {
                    max_align = max_align.max(dot3(surf.normal(q_ext), dir_world).abs());
                }
                for t in &plc.tris {
                    if t.face_id.0 != i {
                        continue;
                    }
                    for &vi in &t.v {
                        let pv = plc.verts[vi as usize];
                        if (dot3(dir_world, pv) - best).abs() <= tol {
                            max_align = max_align.max(dot3(surf.normal(pv), dir_world).abs());
                        }
                    }
                }
                return max_align;
            }
        }
    }
    match f.geom {
        FaceGeom::Lateral { edge, z0, z1 } => {
            if n_int[2].abs() > 0.5 {
                return 0.0;
            }
            let Some(ov) = cx.stack.as_ref().map(|s| &s.overlay) else {
                return 0.0;
            };
            let Some(ed) = ov.edges.get(edge as usize) else {
                return 0.0;
            };
            curve_align(&ov.curves[ed.curve as usize], ed.t0, ed.t1, 0.5 * (z0 + z1))
        }
        FaceGeom::Quadric(b) => match b {
            crate::prim::Body::Sphere { .. } | crate::prim::Body::Torus { .. } => 1.0,
            crate::prim::Body::CylSide { .. } => {
                if n_int[2].abs() > 0.5 {
                    0.0
                } else {
                    1.0
                }
            }
            crate::prim::Body::Cone { r0, r1, h, .. } | crate::prim::Body::ConeSide { r0, r1, h, .. } => {
                let s = h.hypot(r0 - r1);
                if s <= 0.0 {
                    0.0
                } else if n_int[2].abs() > 0.5 {
                    (r0 - r1).abs() / s
                } else {
                    h / s
                }
            }
            crate::prim::Body::Disk { .. } | crate::prim::Body::Annulus { .. } => 0.0,
        },
        FaceGeom::Planar { .. } | FaceGeom::Cap { .. } => {
            if let Some(surf) = cx.facet_surface(i) {
                let probe = add3(f.bbox.center(), mul3(dir_world, 16.0 * f.bbox.diagonal().max(1.0)));
                dot3(surf.project(probe).n, dir_world).abs()
            } else {
                0.0
            }
        }
    }
}

/// World-frame unit normal of 3D face `fi` at `p_world`, oriented from `first` (`region_neg`) to `second` (`region_pos`).
pub(crate) fn face_normal_f2s_at(cx: &Complex, fi: u32, p_world: V3) -> V3 {
    let Some(f) = cx.faces.get(fi as usize) else {
        return [0.0, 0.0, 1.0];
    };
    let n_ref = if cx.stack.is_none() && cx.planar.is_empty() {
        if let Some(plc) = cx.complex3().and_then(|c| c.tagged_plc.as_ref()) {
            let mut best_d2 = f64::INFINITY;
            let mut best_n = [0.0, 0.0, 1.0];
            for t in &plc.tris {
                if t.face_id.0 != fi {
                    continue;
                }
                let a = plc.verts[t.v[0] as usize];
                let b = plc.verts[t.v[1] as usize];
                let c = plc.verts[t.v[2] as usize];
                let mut cr = cross3(sub3(b, a), sub3(c, a));
                if t.region_neg == f.second && t.region_pos == f.first {
                    cr = mul3(cr, -1.0);
                }
                let len2 = dot3(cr, cr);
                if len2 <= 1e-300 {
                    continue;
                }
                let q = crate::complex::closest_point_on_tri3(p_world, a, b, c);
                let d = sub3(p_world, q);
                let d2 = dot3(d, d);
                if d2 < best_d2 {
                    best_d2 = d2;
                    best_n = mul3(cr, 1.0 / len2.sqrt());
                }
            }
            best_n
        } else {
            [0.0, 0.0, 1.0]
        }
    } else {
        let pi = cx.iv(p_world);
        let n_int = match f.geom {
            FaceGeom::Planar { plane, .. } => cx.planar[plane as usize].n,
            FaceGeom::Cap { .. } => [0.0, 0.0, 1.0],
            FaceGeom::Lateral { edge, .. } => {
                let ov = &cx.stack.as_ref().expect("stack").overlay;
                let (t, _) = ov.edge_closest(edge, [pi[0], pi[1]]);
                to3(ov.edge_normal(edge, t))
            }
            FaceGeom::Quadric(b) => b.normal(pi),
        };
        unit3(cx.wv(n_int))
    };
    if let Some(surf) = cx.facet_surface(fi) {
        let sn = unit3(surf.normal(p_world));
        if norm3(sn) > 0.5 {
            return if dot3(sn, n_ref) >= 0.0 { sn } else { mul3(sn, -1.0) };
        }
    }
    n_ref
}

/// Maximum dihedral turning angle (degrees in `[0, 180]`) between adjacent faces along 3D edge `ei` at its midpoint.
fn edge3_max_dihedral_deg(ev: &Evaluated, ei: u32) -> f64 {
    let cx = ev.complex();
    let Some(e) = cx.edges3.get(ei as usize) else {
        return 0.0;
    };
    if e.faces.len() < 2 {
        return 0.0;
    }
    let mid = ev.edge3_eval(ei, 0.5);
    let normals: Vec<V3> = e.faces.iter().map(|&fi| face_normal_f2s_at(cx, fi, mid)).collect();
    let mut max_deg = 0.0f64;
    for i in 0..e.faces.len() {
        let fi = e.faces[i];
        let fa = &cx.faces[fi as usize];
        let na = normals[i];
        for (&fj, &nb) in e.faces.iter().zip(normals.iter()).skip(i + 1) {
            let fb = &cx.faces[fj as usize];
            if fa.first != fa.second && fb.first != fb.second {
                for s in [fa.first, fa.second] {
                    if fb.first == s || fb.second == s {
                        let va = if fa.first == s { na } else { mul3(na, -1.0) };
                        let vb = if fb.first == s { nb } else { mul3(nb, -1.0) };
                        let ang = dot3(va, vb).clamp(-1.0, 1.0).acos().to_degrees();
                        max_deg = max_deg.max(ang);
                    }
                }
            } else {
                let ang = dot3(na, nb).abs().clamp(0.0, 1.0).acos().to_degrees();
                max_deg = max_deg.max(ang);
            }
        }
    }
    max_deg
}

/// Maximum turning angle (degrees in `[0, 180]`) between incident edges at each 2D vertex.
fn vertex_max_turning_deg_2d(cx: &Complex) -> Vec<f64> {
    let mut max_turn = vec![0.0f64; cx.vertices.len()];
    for lp in &cx.loops {
        let m = lp.edges.len();
        if m == 0 {
            continue;
        }
        for k in 0..m {
            let (ea, fwd_a) = lp.edges[k];
            let (eb, fwd_b) = lp.edges[(k + 1) % m];
            let ed_a = &cx.edges[ea as usize];
            let ed_b = &cx.edges[eb as usize];
            if ea == eb && fwd_a != fwd_b {
                continue;
            }
            let vi = if fwd_a { ed_a.v1 } else { ed_a.v0 };
            let vx = &cx.vertices[vi as usize];
            if vx.edges.len() < 2 && ed_a.v0 != ed_a.v1 {
                continue;
            }
            let ca = &cx.curves[ed_a.curve as usize];
            let cb = &cx.curves[ed_b.curve as usize];
            let ta_end = if fwd_a { ed_a.t1 } else { ed_a.t0 };
            let tb_start = if fwd_b { ed_b.t0 } else { ed_b.t1 };
            let t_in = mul2(ca.tangent(ta_end), if fwd_a { 1.0 } else { -1.0 });
            let t_out = mul2(cb.tangent(tb_start), if fwd_b { 1.0 } else { -1.0 });
            let ang = dot2(t_in, t_out).clamp(-1.0, 1.0).acos().to_degrees();
            if ang > max_turn[vi as usize] {
                max_turn[vi as usize] = ang;
            }
        }
    }
    max_turn
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::error::GeomErrorKind;
    use crate::eval::Tier;
    use crate::model::{Keep, Model, TStep};

    #[test]
    fn adjacent_uses_shared_edge_in_3d_and_shared_vertex_in_2d() {
        // 2x2 grid of 3D boxes: (0,0) and (1,1) top caps share corner vertex (1,1,1) ONLY, NOT a 3D edge!
        let mut m = Model::new_3d();
        let b00 = m.box_("b00", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        let b10 = m.box_("b10", (1.0, 0.0, 0.0), (2.0, 1.0, 1.0));
        let b01 = m.box_("b01", (0.0, 1.0, 0.0), (1.0, 2.0, 1.0));
        let b11 = m.box_("b11", (1.0, 1.0, 0.0), (2.0, 2.0, 1.0));
        m.overlay(&[("r00", b00), ("r10", b10), ("r01", b01), ("r11", b11)]);
        let ev = m.eval(Tier::Complex).unwrap();

        let top00 = ev.resolve(&Selector::parse("boundary(region(r00)) & plane(z = 1)").unwrap()).unwrap().set;
        let top11 = ev.resolve(&Selector::parse("boundary(region(r11)) & plane(z = 1)").unwrap()).unwrap().set;
        let top10 = ev.resolve(&Selector::parse("boundary(region(r10)) & plane(z = 1)").unwrap()).unwrap().set;
        let top01 = ev.resolve(&Selector::parse("boundary(region(r01)) & plane(z = 1)").unwrap()).unwrap().set;
        assert_eq!(top00.ids.len(), 1);
        assert_eq!(top11.ids.len(), 1);

        let adj = ev.resolve(&Selector::parse("adjacent(boundary(region(r00)) & plane(z = 1))").unwrap()).unwrap().set;
        assert_eq!(adj.kind, EntityKind::Faces);
        assert!(adj.ids.contains(&top10.ids[0]) && adj.ids.contains(&top01.ids[0]));
        assert!(
            !adj.ids.contains(&top11.ids[0]),
            "shared-edge 3D adjacent(...) must NOT include diagonal corner-only neighbor"
        );

        // Region adjacency is also shared-face (r00 adjacent to r10 and r01, NOT diagonal r11)
        let radj = ev.resolve(&Selector::parse("adjacent(region(r00))").unwrap()).unwrap().set;
        let r11_id = ev.resolve(&Selector::parse("region(r11)").unwrap()).unwrap().set.ids[0];
        assert_eq!(radj.ids.len(), 2);
        assert!(!radj.ids.contains(&r11_id));

        // Rejecting invalid kind (Edges in 3D) cleanly
        let err = ev.resolve(&Selector::parse("adjacent(creases(boundary(region(r00))))").unwrap()).unwrap_err();
        assert_eq!(err.kind(), GeomErrorKind::BadSelector);

        // 2D shared-vertex edge adjacency
        let mut m2 = Model::new_2d();
        let r = m2.rect("r", (0.0, 0.0), (2.0, 1.0));
        m2.overlay(&[("r", r)]);
        let ev2 = m2.eval(Tier::Complex).unwrap();
        let adj2 = ev2.resolve(&Selector::parse("adjacent(name(r.top))").unwrap()).unwrap().set;
        assert_eq!(adj2.kind, EntityKind::Edges);
        assert_eq!(adj2.ids.len(), 2); // r.left and r.right, NOT r.bottom
    }

    #[test]
    fn kind_elliptic_cylinder_parses_round_trips_and_resolves() {
        let s1 = Selector::parse("kind(elliptic_cylinder)").unwrap();
        let s2 = Selector::parse("kind(elliptic cylinder)").unwrap();
        assert_eq!(s1, Selector::Kind(SurfKind::EllipticCylinder));
        assert_eq!(s1, s2);
        assert_eq!(s1.to_string(), "kind(elliptic_cylinder)");
        assert_eq!(Selector::parse(&s1.to_string()).unwrap(), s1);
        let json = serde_json::to_string(&s1).unwrap();
        assert_eq!(serde_json::from_str::<Selector>(&json).unwrap(), s1);

        let mut m = Model::new_3d();
        let host = m.box_("host", (-10.0, -10.0, -1.0), (10.0, 10.0, 4.0));
        let cyl = m.cylinder("cyl", (-4.0, 0.0, 0.0), 1.0, 2.0);
        let ep = m.ellipse("ep", (4.0, 0.0), (2.0, 1.0), 15.0);
        let ec = m.extrude_along("ec", Axis::Z, ep, 0.0, 2.0);
        m.overlay(&[("host", host), ("cyl", cyl), ("ec", ec)]);
        let ev = m.eval(Tier::Complex).unwrap();

        let ell_set = ev.resolve(&s1).unwrap().set;
        let cyl_set = ev.resolve(&Selector::parse("kind(cylinder)").unwrap()).unwrap().set;
        assert_eq!(ell_set.kind, EntityKind::Faces);
        assert_eq!(ell_set.ids.len(), 1);
        assert_eq!(cyl_set.ids.len(), 1);
        assert_ne!(ell_set.ids, cyl_set.ids);
    }

    #[test]
    fn oblique_plane_vec_parses_round_trips_and_selects_slanted_faces() {
        for txt in ["plane([1, 1, 0], 1)", "plane([1, 1, 0], 1, 1e-6)", "plane(z = 0)", "plane(y = 0.5, 1e-9)"] {
            let s = Selector::parse(txt).unwrap();
            let printed = s.to_string();
            assert_eq!(Selector::parse(&printed).unwrap(), s);
            assert_eq!(Selector::parse(&printed).unwrap().to_string(), printed);
            let j = serde_json::to_string(&s).unwrap();
            assert_eq!(serde_json::from_str::<Selector>(&j).unwrap(), s);
        }
        assert!(Selector::parse("plane(q = 1)").is_err());

        let mut m = Model::new_3d();
        let b = m.box_("blk", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        m.overlay(&[("blk", b)]);
        m.cut("slant", (1.0, 1.0, 0.0), 1.0, Keep::Below);
        let ev = m.eval(Tier::Complex).unwrap();

        let want = ev.resolve(&Selector::parse("name(slant.cut)").unwrap()).unwrap().set;
        let got1 = ev.resolve(&Selector::parse("plane([1, 1, 0], 1)").unwrap()).unwrap().set;
        let got2 = ev.resolve(&Selector::parse("plane([1, 1, 0], 1, 1e-6)").unwrap()).unwrap().set;
        assert_eq!(got1, want);
        assert_eq!(got2, want);
    }

    #[test]
    fn creases_and_edges_alias_select_3d_edges_and_reject_invalid_inputs() {
        let s_canon = Selector::parse("creases(boundary(region(core)))").unwrap();
        let s_alias = Selector::parse("edges(boundary(region(core)))").unwrap();
        assert_eq!(s_canon, s_alias);
        assert_eq!(s_canon.to_string(), "creases(boundary(region(core)))");
        let j = serde_json::to_string(&s_canon).unwrap();
        assert_eq!(serde_json::from_str::<Selector>(&j).unwrap(), s_canon);

        let mut m = Model::new_3d();
        let clad = m.box_("clad", (-2.0, -2.0, -2.0), (2.0, 2.0, 2.0));
        let core = m.box_("core", (-0.5, -0.5, -0.5), (0.5, 0.5, 0.5));
        m.overlay(&[("clad", clad), ("core", core)]);
        let ev = m.eval(Tier::Complex).unwrap();

        let cr = ev.resolve(&s_canon).unwrap().set;
        assert_eq!(cr.kind, EntityKind::Edges);
        assert_eq!(cr.ids.len(), 12);

        // Top 4 creases via polymorphic in_box in both orders
        let top_a = ev
            .resolve(&Selector::parse("creases(boundary(region(core))) & in_box([-1, -1, 0.4], [1, 1, 0.6])").unwrap())
            .unwrap()
            .set;
        let top_b = ev
            .resolve(&Selector::parse("in_box([-1, -1, 0.4], [1, 1, 0.6]) & creases(boundary(region(core)))").unwrap())
            .unwrap()
            .set;
        assert_eq!(top_a, top_b);
        assert_eq!(top_a.ids.len(), 4);

        // Passing Regions instead of Faces in 3D is a BadSelector error
        let err3 = ev.resolve(&Selector::parse("creases(region(core))").unwrap()).unwrap_err();
        assert_eq!(err3.kind(), GeomErrorKind::BadSelector);

        // Calling creases(...) on a 2D model is a BadSelector error
        let mut m2 = Model::new_2d();
        let r = m2.rect("r", (0.0, 0.0), (1.0, 1.0));
        m2.overlay(&[("r", r)]);
        let ev2 = m2.eval(Tier::Complex).unwrap();
        let err2 = ev2.resolve(&Selector::parse("creases(boundary(region(r)))").unwrap()).unwrap_err();
        assert_eq!(err2.kind(), GeomErrorKind::BadSelector);
    }

    #[test]
    fn extreme_resolves_curved_bodies_cylinders_elliptic_cylinders_and_cones() {
        let mut m = Model::new_3d();
        let host = m.box_("host", (-15.0, -15.0, -5.0), (15.0, 15.0, 10.0));
        let sph = m.sphere("sph", (-8.0, 0.0, 3.0), 1.2);
        let tor = m.torus("tor", (0.0, -8.0, 3.0), 2.0, 0.5);
        let cyl = m.cylinder("cyl", (8.0, 0.0, 0.0), 1.1, 2.5);
        let ep = m.ellipse("ep", (0.0, 8.0), (2.2, 0.9), 30.0);
        let ell = m.extrude_along("ell", Axis::Z, ep, 0.0, 2.5);
        let cone = m.cone("cone", (8.0, 8.0, 0.0), 1.5, 0.5, 2.0);
        m.overlay(&[("host", host), ("sph", sph), ("tor", tor), ("cyl", cyl), ("ell", ell), ("cone", cone)]);
        let ev = m.eval(Tier::Complex).unwrap();

        // Sphere: extreme(+z) and extreme(-x) both select its closed spherical face
        let sph_z = ev.resolve(&Selector::parse("boundary(region(sph)) & extreme(+z)").unwrap()).unwrap().set;
        let sph_x = ev.resolve(&Selector::parse("boundary(region(sph)) & extreme(-x)").unwrap()).unwrap().set;
        assert_eq!(sph_z.ids.len(), 1);
        assert_eq!(sph_z, sph_x);
        assert_eq!(ev.complex().facet_kind(sph_z.ids[0]), "sphere");

        // Torus: extreme(+z) and extreme(+x) both select the torus face
        let tor_z = ev.resolve(&Selector::parse("boundary(region(tor)) & extreme(+z)").unwrap()).unwrap().set;
        let tor_x = ev.resolve(&Selector::parse("boundary(region(tor)) & extreme(+x)").unwrap()).unwrap().set;
        assert_eq!(tor_z.ids.len(), 1);
        assert_eq!(tor_z, tor_x);
        assert_eq!(ev.complex().facet_kind(tor_z.ids[0]), "torus");

        // Circular cylinder: extreme(+z) -> flat top cap; extreme(+x) -> curved cylinder side wall
        let cyl_z = ev.resolve(&Selector::parse("boundary(region(cyl)) & extreme(+z)").unwrap()).unwrap().set;
        let cyl_x = ev.resolve(&Selector::parse("boundary(region(cyl)) & extreme(+x)").unwrap()).unwrap().set;
        assert_eq!(cyl_z.ids.len(), 1);
        assert_eq!(cyl_x.ids.len(), 1);
        assert_eq!(ev.complex().facet_kind(cyl_z.ids[0]), "plane");
        assert_eq!(ev.complex().facet_kind(cyl_x.ids[0]), "cylinder");

        // Rotated elliptic cylinder: extreme(+z) -> flat top cap; extreme(+x) / extreme(+y) -> elliptic cylinder side wall
        let ell_z = ev.resolve(&Selector::parse("boundary(region(ell)) & extreme(+z)").unwrap()).unwrap().set;
        let ell_x = ev.resolve(&Selector::parse("boundary(region(ell)) & extreme(+x)").unwrap()).unwrap().set;
        let ell_y = ev.resolve(&Selector::parse("boundary(region(ell)) & extreme(+y)").unwrap()).unwrap().set;
        assert_eq!(ell_z.ids.len(), 1);
        assert_eq!(ell_x.ids.len(), 1);
        assert_eq!(ell_x, ell_y);
        assert_eq!(ev.complex().facet_kind(ell_z.ids[0]), "plane");
        assert_eq!(ev.complex().facet_kind(ell_x.ids[0]), "elliptic cylinder");

        // Cone frustum: extreme(+z) -> flat top disk; extreme(+x) -> sloped ConeSide
        let cone_z = ev.resolve(&Selector::parse("boundary(region(cone)) & extreme(+z)").unwrap()).unwrap().set;
        let cone_x = ev.resolve(&Selector::parse("boundary(region(cone)) & extreme(+x)").unwrap()).unwrap().set;
        assert_eq!(cone_z.ids.len(), 1);
        assert_eq!(cone_x.ids.len(), 1);
        assert_eq!(ev.complex().facet_kind(cone_z.ids[0]), "plane");
        assert_eq!(ev.complex().facet_kind(cone_x.ids[0]), "cone");

        // Also check rotated polyhedron unused helper import sanity
        let _ = TStep::Translate([Expr::Num(0.0), Expr::Num(0.0), Expr::Num(0.0)]);
    }

    #[test]
    fn sharp_parses_round_trips_and_resolves_2d_and_3d() {
        for txt in ["sharp(30)", "sharp(0)", "sharp(180)", "sharp(45.5)"] {
            let s = Selector::parse(txt).unwrap();
            let printed = s.to_string();
            assert_eq!(Selector::parse(&printed).unwrap(), s);
            assert_eq!(Selector::parse(&printed).unwrap().to_string(), printed);
            let j = serde_json::to_string(&s).unwrap();
            assert_eq!(serde_json::from_str::<Selector>(&j).unwrap(), s);
            assert_eq!(s.atoms(), 1);
        }
        assert!(Selector::parse("sharp").is_err());
        assert!(Selector::parse("sharp()").is_err());
        assert!(Selector::parse("sharp(10, 20)").is_err());

        // 1. 3D box (12 right-angle edges) vs chamfered (45 deg) vs filleted (tangent 0 deg vertical seams)
        let mut m3 = Model::new_3d();
        let bx = m3.box_("bx", (0.0, 0.0, 0.0), (2.0, 2.0, 1.0));
        m3.overlay(&[("bx", bx)]);
        let ev_box = m3.eval(Tier::Complex).unwrap();
        let sh30 = ev_box.resolve(&Selector::parse("sharp(30)").unwrap()).unwrap().set;
        assert_eq!(sh30.kind, EntityKind::Edges);
        assert_eq!(sh30.ids.len(), 12);
        let sh90 = ev_box.resolve(&Selector::parse("sharp(90)").unwrap()).unwrap().set;
        assert!(sh90.ids.is_empty());

        // Validation: negative or > 180 or NaN threshold is BadSelector
        let err_neg = ev_box.resolve(&Selector::parse("sharp(-5)").unwrap()).unwrap_err();
        assert_eq!(err_neg.kind(), GeomErrorKind::BadSelector);
        let err_hi = ev_box.resolve(&Selector::parse("sharp(181)").unwrap()).unwrap_err();
        assert_eq!(err_hi.kind(), GeomErrorKind::BadSelector);

        // Chamfered 2D octagon extruded in Z: 8 chamfer edges at 45 deg, 16 cap edges at 90 deg
        let mut mc = Model::new_3d();
        let ch = mc.polygon(
            "ch",
            &[(0.2, 0.0), (1.8, 0.0), (2.0, 0.2), (2.0, 1.8), (1.8, 2.0), (0.2, 2.0), (0.0, 1.8), (0.0, 0.2)],
        );
        let ext_ch = mc.extrude_along("ext_ch", Axis::Z, ch, 0.0, 1.0);
        mc.overlay(&[("ch", ext_ch)]);
        let ev_ch = mc.eval(Tier::Complex).unwrap();
        let ch30 = ev_ch.resolve(&Selector::parse("sharp(30)").unwrap()).unwrap().set;
        let ch60 = ev_ch.resolve(&Selector::parse("sharp(60)").unwrap()).unwrap().set;
        assert_eq!(ch30.ids.len(), 24); // 8 vertical (45 deg) + 16 cap (90 deg)
        assert_eq!(ch60.ids.len(), 16); // only 16 cap edges (90 > 60), excludes 8 chamfer edges (45 < 60)

        // Filleted 2D RoundedRect extruded in Z: 8 vertical tangent edges (0 deg), 16 cap edges (90 deg)
        let mut mf = Model::new_3d();
        let rr = mf.rounded_rect("rr", (0.0, 0.0), (2.0, 2.0), 0.3);
        let ext_rr = mf.extrude_along("ext_rr", Axis::Z, rr, 0.0, 1.0);
        mf.overlay(&[("rr", ext_rr)]);
        let ev_rr = mf.eval(Tier::Complex).unwrap();
        let rr30 = ev_rr.resolve(&Selector::parse("sharp(30)").unwrap()).unwrap().set;
        let rr0 = ev_rr.resolve(&Selector::parse("sharp(0)").unwrap()).unwrap().set;
        assert_eq!(rr30.ids.len(), 16);
        assert_eq!(rr0.ids.len(), 16); // tangent vertical seams have 0 deg dihedral angle

        // 3D curved plc3: slanted cut cylinder -> curved intersection crease between Cylinder3 and Plane3
        let mut mp = Model::new_3d();
        let cyl = mp.cylinder("pin", (0.0, 0.0, 0.0), 0.5, 1.0);
        mp.overlay(&[("pin", cyl)]);
        mp.cut("slant", (0.4, 0.0, 1.0), 0.5, Keep::Below);
        let ev_plc = mp.eval(Tier::Complex).unwrap();
        assert!(ev_plc.tagged_plc().is_some());
        let plc30 = ev_plc.resolve(&Selector::parse("sharp(30)").unwrap()).unwrap().set;
        assert_eq!(plc30.kind, EntityKind::Edges);
        assert!(!plc30.ids.is_empty());

        // 2D corners: rect (4 vertices >= 90), chamfer (8 vertices >= 45, 0 >= 60), rounded_rect (0 >= 30)
        let mut m2 = Model::new_2d();
        let r2 = m2.rect("r2", (0.0, 0.0), (2.0, 1.0));
        m2.overlay(&[("r2", r2)]);
        let ev2 = m2.eval(Tier::Complex).unwrap();
        let v30 = ev2.resolve(&Selector::parse("sharp(30)").unwrap()).unwrap().set;
        let v90 = ev2.resolve(&Selector::parse("sharp(90)").unwrap()).unwrap().set;
        let v91 = ev2.resolve(&Selector::parse("sharp(91)").unwrap()).unwrap().set;
        assert_eq!(v30.kind, EntityKind::Vertices);
        assert_eq!(v30.ids.len(), 4);
        assert_eq!(v90.ids.len(), 4);
        assert!(v91.ids.is_empty());

        let mut m2f = Model::new_2d();
        let rr2 = m2f.rounded_rect("rr2", (0.0, 0.0), (2.0, 2.0), 0.3);
        m2f.overlay(&[("rr2", rr2)]);
        let ev2f = m2f.eval(Tier::Complex).unwrap();
        assert!(ev2f.resolve(&Selector::parse("sharp(1)").unwrap()).unwrap().set.ids.is_empty());
    }

    #[test]
    fn exterior_selector_errors_suggest_outer_and_list_valid_terms() {
        let e1 = Selector::parse("exterior").unwrap_err().to_string();
        assert!(e1.contains("'outer'") && e1.contains("name(...)"), "{e1}");
        let e2 = Selector::parse("exterior(1)").unwrap_err().to_string();
        assert!(e2.contains("'outer'") && e2.contains("outer, name(...)"), "{e2}");
        let e3 = Selector::parse("bogus_term(1)").unwrap_err().to_string();
        assert!(e3.contains("outer, name(...)"), "{e3}");
    }
}
