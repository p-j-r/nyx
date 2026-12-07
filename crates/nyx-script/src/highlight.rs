// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Semantic `.nys` syntax highlighting and inline diagnostics backed by `ruff_python_parser` tokens and AST.
//!
//! Runs completely in-process with error recovery (`parse_unchecked_source`) so mid-typing incomplete scripts always produce sorted,
//! non-overlapping highlight spans plus live syntax and unknown-`nyx`-command diagnostics without spawning the script worker.

use std::collections::{BTreeMap, HashSet};
use std::ops::Range;

use nyx_engine::Engine;
use ruff_python_ast::token::TokenKind;
use ruff_python_ast::visitor::{self, Visitor};
use ruff_python_ast::{
    Comprehension, Decorator, ExceptHandler, Expr, Parameters, Pattern, PySourceType, Stmt,
};
use ruff_text_size::{Ranged, TextRange};

/// Semantic token class for `.nys` syntax highlighting.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum TokenClass {
    Keyword,
    Singleton,
    NyxNamespace,
    NyxCommand,
    NyxBuiltin,
    BuiltinFunction,
    BuiltinType,
    FunctionDef,
    FunctionCall,
    ClassDef,
    Decorator,
    Parameter,
    KeywordArg,
    Property,
    Constant,
    Variable,
    String,
    Docstring,
    Number,
    Operator,
    Punctuation,
    Comment,
    Error,
}

/// A highlighted byte span indexing directly into the input source string.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HighlightSpan {
    pub range: Range<usize>,
    pub class: TokenClass,
}

/// A live syntax or semantic diagnostic span indexing directly into the input source string.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DiagnosticSpan {
    pub range: Range<usize>,
    pub message: String,
}

/// Output of [`highlight`]: sorted, non-overlapping highlight spans and inline diagnostics.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct HighlightResult {
    pub spans: Vec<HighlightSpan>,
    pub diagnostics: Vec<DiagnosticSpan>,
}

/// Returns the set of valid attribute names on `nyx`: every engine catalog command name plus `"call"`, `"aio"`, `"geometry_figure"`, `"mesh_figure"`, and `"special"`.
pub fn command_names(engine: &Engine) -> HashSet<String> {
    let mut names: HashSet<String> = engine.catalog().into_iter().map(|c| c.name).collect();
    names.insert("call".to_string());
    names.insert("aio".to_string());
    names.insert("geometry_figure".to_string());
    names.insert("mesh_figure".to_string());
    names.insert("special".to_string());
    names
}

/// Produces semantic highlight spans and live diagnostics for a `.nys` script.
///
/// Always succeeds even on incomplete or syntactically invalid mid-typing code. Every returned byte range indexes directly into `src`
/// (including when `src` starts with a UTF-8 BOM `\u{feff}`), and `spans` are guaranteed strictly sorted, non-overlapping, non-empty,
/// and aligned to UTF-8 character boundaries.
pub fn highlight(src: &str, nyx_commands: Option<&HashSet<String>>) -> HighlightResult {
    let (bom_offset, body) = match src.strip_prefix('\u{feff}') {
        Some(rest) => (3usize, rest),
        None => (0usize, src),
    };

    let parsed = ruff_python_parser::parse_unchecked_source(body, PySourceType::Python);

    // Pass 1: lexical base from parsed.tokens()
    let mut token_map: BTreeMap<(usize, usize), TokenClass> = BTreeMap::new();
    for tok in parsed.tokens() {
        let Some(class) = classify_token(tok.kind()) else {
            continue;
        };
        let r = tok.range();
        let start = r.start().to_usize() + bom_offset;
        let end = r.end().to_usize() + bom_offset;
        if start < end
            && end <= src.len()
            && src.is_char_boundary(start)
            && src.is_char_boundary(end)
        {
            token_map.insert((start, end), class);
        }
    }

    // Pass 2: AST + local-scope semantic overlay
    let mut overlay = SemanticOverlay {
        src,
        bom_offset,
        nyx_commands,
        tokens: &mut token_map,
        scopes: Vec::new(),
        diagnostics: Vec::new(),
    };
    overlay.visit_module_body(&parsed.syntax().body);
    let mut diagnostics = overlay.diagnostics;

    // Pass 3: syntax errors from parser
    for err in parsed.errors() {
        let r = err.location;
        let start = r.start().to_usize() + bom_offset;
        let end = r.end().to_usize() + bom_offset;
        let range = clamp_diagnostic_range(src, start, end);
        diagnostics.push(DiagnosticSpan {
            range,
            message: err.error.to_string(),
        });
    }
    diagnostics.sort_by(|a, b| {
        (a.range.start, a.range.end, &a.message).cmp(&(b.range.start, b.range.end, &b.message))
    });
    diagnostics.dedup();

    // Finalize spans: strictly sorted, non-overlapping, non-empty, UTF-8 char boundaries
    let mut spans = Vec::with_capacity(token_map.len());
    let mut last_end = 0usize;
    for ((start, end), class) in token_map {
        let s = start.max(last_end);
        if s < end && end <= src.len() && src.is_char_boundary(s) && src.is_char_boundary(end) {
            spans.push(HighlightSpan {
                range: s..end,
                class,
            });
            last_end = end;
        }
    }

    HighlightResult { spans, diagnostics }
}

/// Maps a lexical `TokenKind` to its base `TokenClass`, returning `None` for layout/whitespace trivia.
fn classify_token(kind: TokenKind) -> Option<TokenClass> {
    match kind {
        TokenKind::Newline
        | TokenKind::NonLogicalNewline
        | TokenKind::Indent
        | TokenKind::Dedent
        | TokenKind::EndOfFile => None,

        TokenKind::Comment => Some(TokenClass::Comment),
        TokenKind::Int | TokenKind::Float | TokenKind::Complex => Some(TokenClass::Number),
        TokenKind::String
        | TokenKind::FStringStart
        | TokenKind::FStringMiddle
        | TokenKind::FStringEnd
        | TokenKind::TStringStart
        | TokenKind::TStringMiddle
        | TokenKind::TStringEnd => Some(TokenClass::String),

        TokenKind::True | TokenKind::False | TokenKind::None => Some(TokenClass::Singleton),
        TokenKind::Identifier => Some(TokenClass::Variable),
        TokenKind::Unknown => Some(TokenClass::Error),

        TokenKind::Lpar
        | TokenKind::Rpar
        | TokenKind::Lsqb
        | TokenKind::Rsqb
        | TokenKind::Lbrace
        | TokenKind::Rbrace
        | TokenKind::Colon
        | TokenKind::Comma
        | TokenKind::Semi
        | TokenKind::Dot
        | TokenKind::Ellipsis
        | TokenKind::Rarrow => Some(TokenClass::Punctuation),

        k if k.is_non_soft_keyword() || k.is_soft_keyword() => Some(TokenClass::Keyword),
        _ => Some(TokenClass::Operator),
    }
}

fn floor_char_boundary(s: &str, mut idx: usize) -> usize {
    idx = idx.min(s.len());
    while idx > 0 && !s.is_char_boundary(idx) {
        idx -= 1;
    }
    idx
}

fn ceil_char_boundary(s: &str, mut idx: usize) -> usize {
    idx = idx.min(s.len());
    while idx < s.len() && !s.is_char_boundary(idx) {
        idx += 1;
    }
    idx
}

fn clamp_diagnostic_range(src: &str, start: usize, end: usize) -> Range<usize> {
    let mut s = floor_char_boundary(src, start);
    let mut e = ceil_char_boundary(src, end);
    if e < s {
        e = s;
    }
    if s == e && !src.is_empty() {
        if s < src.len() {
            if let Some(ch) = src[s..].chars().next() {
                e = s + ch.len_utf8();
            }
        } else if let Some(ch) = src.chars().next_back() {
            s = src.len() - ch.len_utf8();
            e = src.len();
        }
    }
    s..e
}

fn is_all_caps(name: &str) -> bool {
    let trimmed = name.trim_matches('_');
    trimmed.chars().count() >= 2
        && trimmed.chars().any(char::is_uppercase)
        && trimmed.chars().all(|c| !c.is_lowercase())
}

fn is_nyx_builtin(name: &str) -> bool {
    matches!(
        name,
        "where" | "material" | "region" | "trace" | "lnot" | "Sym"
    ) || crate::trace::FUNCS_1.contains(&name)
        || crate::trace::FUNCS_2.iter().any(|(n, _)| *n == name)
        || crate::trace::CONDS.iter().any(|(n, _)| *n == name)
}

fn is_builtin_type(name: &str) -> bool {
    matches!(
        name,
        "bool"
            | "bytearray"
            | "bytes"
            | "classmethod"
            | "complex"
            | "dict"
            | "float"
            | "frozenset"
            | "int"
            | "list"
            | "memoryview"
            | "object"
            | "property"
            | "set"
            | "slice"
            | "staticmethod"
            | "str"
            | "super"
            | "tuple"
            | "type"
            | "BaseException"
            | "Exception"
            | "ArithmeticError"
            | "AssertionError"
            | "AttributeError"
            | "BufferError"
            | "EOFError"
            | "FloatingPointError"
            | "GeneratorExit"
            | "ImportError"
            | "ModuleNotFoundError"
            | "IndexError"
            | "KeyError"
            | "KeyboardInterrupt"
            | "LookupError"
            | "MemoryError"
            | "NameError"
            | "NotImplementedError"
            | "OSError"
            | "OverflowError"
            | "RecursionError"
            | "ReferenceError"
            | "RuntimeError"
            | "StopAsyncIteration"
            | "StopIteration"
            | "SyntaxError"
            | "IndentationError"
            | "TabError"
            | "SystemError"
            | "SystemExit"
            | "TypeError"
            | "UnboundLocalError"
            | "UnicodeError"
            | "UnicodeDecodeError"
            | "UnicodeEncodeError"
            | "UnicodeTranslateError"
            | "ValueError"
            | "ZeroDivisionError"
            | "FileExistsError"
            | "FileNotFoundError"
            | "IsADirectoryError"
            | "NotADirectoryError"
            | "PermissionError"
            | "ProcessLookupError"
            | "TimeoutError"
            | "Warning"
            | "UserWarning"
            | "DeprecationWarning"
            | "PendingDeprecationWarning"
            | "SyntaxWarning"
            | "RuntimeWarning"
            | "FutureWarning"
            | "ImportWarning"
            | "UnicodeWarning"
            | "BytesWarning"
            | "ResourceWarning"
    )
}

fn is_builtin_function(name: &str) -> bool {
    matches!(
        name,
        "abs"
            | "aiter"
            | "all"
            | "anext"
            | "any"
            | "ascii"
            | "bin"
            | "breakpoint"
            | "callable"
            | "chr"
            | "compile"
            | "delattr"
            | "dir"
            | "divmod"
            | "enumerate"
            | "eval"
            | "exec"
            | "filter"
            | "format"
            | "getattr"
            | "globals"
            | "hasattr"
            | "hash"
            | "help"
            | "hex"
            | "id"
            | "input"
            | "isinstance"
            | "issubclass"
            | "iter"
            | "len"
            | "locals"
            | "map"
            | "max"
            | "min"
            | "next"
            | "oct"
            | "open"
            | "ord"
            | "pow"
            | "print"
            | "range"
            | "repr"
            | "reversed"
            | "round"
            | "setattr"
            | "sorted"
            | "sum"
            | "vars"
            | "zip"
            | "__import__"
    )
}

#[derive(Default)]
struct Scope {
    params: HashSet<String>,
    locals: HashSet<String>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ScopeBinding {
    Param,
    Local,
}

fn collect_param_names(params: &Parameters) -> HashSet<String> {
    let mut names = HashSet::new();
    for p in params
        .posonlyargs
        .iter()
        .chain(params.args.iter())
        .chain(params.kwonlyargs.iter())
    {
        names.insert(p.parameter.name.to_string());
    }
    if let Some(v) = &params.vararg {
        names.insert(v.name.to_string());
    }
    if let Some(k) = &params.kwarg {
        names.insert(k.name.to_string());
    }
    names
}

fn collect_target_bindings(target: &Expr, out: &mut HashSet<String>) {
    match target {
        Expr::Name(n) => {
            out.insert(n.id.to_string());
        }
        Expr::Tuple(t) => {
            for e in &t.elts {
                collect_target_bindings(e, out);
            }
        }
        Expr::List(l) => {
            for e in &l.elts {
                collect_target_bindings(e, out);
            }
        }
        Expr::Starred(s) => collect_target_bindings(&s.value, out),
        _ => {}
    }
}

fn collect_pattern_bindings(pattern: &Pattern, out: &mut HashSet<String>) {
    match pattern {
        Pattern::MatchAs(p) => {
            if let Some(name) = &p.name {
                out.insert(name.to_string());
            }
            if let Some(sub) = &p.pattern {
                collect_pattern_bindings(sub, out);
            }
        }
        Pattern::MatchOr(p) => {
            for sub in &p.patterns {
                collect_pattern_bindings(sub, out);
            }
        }
        Pattern::MatchSequence(p) => {
            for sub in &p.patterns {
                collect_pattern_bindings(sub, out);
            }
        }
        Pattern::MatchStar(p) => {
            if let Some(name) = &p.name {
                out.insert(name.to_string());
            }
        }
        Pattern::MatchMapping(p) => {
            for sub in &p.patterns {
                collect_pattern_bindings(sub, out);
            }
            if let Some(rest) = &p.rest {
                out.insert(rest.to_string());
            }
        }
        Pattern::MatchClass(p) => {
            for sub in &p.arguments.patterns {
                collect_pattern_bindings(sub, out);
            }
            for kw in &p.arguments.keywords {
                collect_pattern_bindings(&kw.pattern, out);
            }
        }
        _ => {}
    }
}

fn collect_walrus_in_expr(expr: &Expr, out: &mut HashSet<String>) {
    struct WalrusCollector<'a>(&'a mut HashSet<String>);
    impl<'a> Visitor<'a> for WalrusCollector<'_> {
        fn visit_expr(&mut self, expr: &'a Expr) {
            match expr {
                Expr::Lambda(_) => {}
                Expr::Named(n) => {
                    collect_target_bindings(&n.target, self.0);
                    self.visit_expr(&n.value);
                }
                _ => visitor::walk_expr(self, expr),
            }
        }
    }
    WalrusCollector(out).visit_expr(expr);
}

fn collect_scope_locals(stmts: &[Stmt]) -> HashSet<String> {
    let mut locals = HashSet::new();
    let mut excluded = HashSet::new();
    collect_stmts_bindings(stmts, &mut locals, &mut excluded);
    for name in excluded {
        locals.remove(&name);
    }
    locals
}

fn collect_stmts_bindings(
    stmts: &[Stmt],
    out: &mut HashSet<String>,
    excluded: &mut HashSet<String>,
) {
    for stmt in stmts {
        match stmt {
            Stmt::FunctionDef(f) => {
                out.insert(f.name.to_string());
            }
            Stmt::ClassDef(c) => {
                out.insert(c.name.to_string());
            }
            Stmt::TypeAlias(t) => {
                collect_target_bindings(&t.name, out);
            }
            Stmt::Assign(a) => {
                for t in &a.targets {
                    collect_target_bindings(t, out);
                }
                collect_walrus_in_expr(&a.value, out);
            }
            Stmt::AnnAssign(a) => {
                collect_target_bindings(&a.target, out);
                if let Some(v) = &a.value {
                    collect_walrus_in_expr(v, out);
                }
            }
            Stmt::AugAssign(a) => {
                collect_target_bindings(&a.target, out);
                collect_walrus_in_expr(&a.value, out);
            }
            Stmt::For(f) => {
                collect_target_bindings(&f.target, out);
                collect_walrus_in_expr(&f.iter, out);
                collect_stmts_bindings(&f.body, out, excluded);
                collect_stmts_bindings(&f.orelse, out, excluded);
            }
            Stmt::While(w) => {
                collect_walrus_in_expr(&w.test, out);
                collect_stmts_bindings(&w.body, out, excluded);
                collect_stmts_bindings(&w.orelse, out, excluded);
            }
            Stmt::If(i) => {
                collect_walrus_in_expr(&i.test, out);
                collect_stmts_bindings(&i.body, out, excluded);
                for clause in &i.elif_else_clauses {
                    if let Some(t) = &clause.test {
                        collect_walrus_in_expr(t, out);
                    }
                    collect_stmts_bindings(&clause.body, out, excluded);
                }
            }
            Stmt::With(w) => {
                for item in &w.items {
                    collect_walrus_in_expr(&item.context_expr, out);
                    if let Some(vars) = &item.optional_vars {
                        collect_target_bindings(vars, out);
                    }
                }
                collect_stmts_bindings(&w.body, out, excluded);
            }
            Stmt::Match(m) => {
                collect_walrus_in_expr(&m.subject, out);
                for case in &m.cases {
                    collect_pattern_bindings(&case.pattern, out);
                    if let Some(g) = &case.guard {
                        collect_walrus_in_expr(g, out);
                    }
                    collect_stmts_bindings(&case.body, out, excluded);
                }
            }
            Stmt::Try(t) => {
                collect_stmts_bindings(&t.body, out, excluded);
                for handler in &t.handlers {
                    let ExceptHandler::ExceptHandler(h) = handler;
                    if let Some(name) = &h.name {
                        out.insert(name.to_string());
                    }
                    collect_stmts_bindings(&h.body, out, excluded);
                }
                collect_stmts_bindings(&t.orelse, out, excluded);
                collect_stmts_bindings(&t.finalbody, out, excluded);
            }
            Stmt::Import(imp) => {
                for alias in &imp.names {
                    let bound = alias
                        .asname
                        .as_ref()
                        .map(|a| a.as_str())
                        .unwrap_or_else(|| {
                            alias
                                .name
                                .as_str()
                                .split('.')
                                .next()
                                .unwrap_or(alias.name.as_str())
                        });
                    out.insert(bound.to_string());
                }
            }
            Stmt::ImportFrom(imp) => {
                for alias in &imp.names {
                    if alias.name.as_str() == "*" {
                        continue;
                    }
                    let bound = alias
                        .asname
                        .as_ref()
                        .map(|a| a.as_str())
                        .unwrap_or(alias.name.as_str());
                    out.insert(bound.to_string());
                }
            }
            Stmt::Global(g) => {
                for name in &g.names {
                    excluded.insert(name.to_string());
                }
            }
            Stmt::Nonlocal(n) => {
                for name in &n.names {
                    excluded.insert(name.to_string());
                }
            }
            Stmt::Expr(e) => collect_walrus_in_expr(&e.value, out),
            Stmt::Return(r) => {
                if let Some(v) = &r.value {
                    collect_walrus_in_expr(v, out);
                }
            }
            Stmt::Assert(a) => {
                collect_walrus_in_expr(&a.test, out);
                if let Some(m) = &a.msg {
                    collect_walrus_in_expr(m, out);
                }
            }
            Stmt::Raise(r) => {
                if let Some(e) = &r.exc {
                    collect_walrus_in_expr(e, out);
                }
                if let Some(c) = &r.cause {
                    collect_walrus_in_expr(c, out);
                }
            }
            _ => {}
        }
    }
}

struct SemanticOverlay<'a> {
    src: &'a str,
    bom_offset: usize,
    nyx_commands: Option<&'a HashSet<String>>,
    tokens: &'a mut BTreeMap<(usize, usize), TokenClass>,
    scopes: Vec<Scope>,
    diagnostics: Vec<DiagnosticSpan>,
}

impl<'a> SemanticOverlay<'a> {
    fn to_src_range(&self, r: TextRange) -> Range<usize> {
        let s = r.start().to_usize() + self.bom_offset;
        let e = r.end().to_usize() + self.bom_offset;
        s..e
    }

    fn upgrade_token(&mut self, r: TextRange, class: TokenClass) {
        let s = r.start().to_usize() + self.bom_offset;
        let e = r.end().to_usize() + self.bom_offset;
        if s < e {
            if let Some(slot) = self.tokens.get_mut(&(s, e)) {
                *slot = class;
            }
        }
    }

    fn upgrade_docstring(&mut self, r: TextRange) {
        let start = r.start().to_usize() + self.bom_offset;
        let end = r.end().to_usize() + self.bom_offset;
        if start >= end {
            return;
        }
        for (&(_, tok_end), class) in self.tokens.range_mut((start, 0)..=(end, usize::MAX)) {
            if tok_end <= end && *class == TokenClass::String {
                *class = TokenClass::Docstring;
            }
        }
    }

    fn lookup_scope(&self, name: &str) -> Option<ScopeBinding> {
        for scope in self.scopes.iter().rev() {
            if scope.params.contains(name) {
                return Some(ScopeBinding::Param);
            }
            if scope.locals.contains(name) {
                return Some(ScopeBinding::Local);
            }
        }
        None
    }

    fn is_shadowed(&self, name: &str) -> bool {
        self.lookup_scope(name).is_some()
    }

    fn mark_leading_docstring(&mut self, body: &[Stmt]) {
        if let Some(Stmt::Expr(expr_stmt)) = body.first() {
            if let Expr::StringLiteral(lit) = &*expr_stmt.value {
                self.upgrade_docstring(lit.range());
            }
        }
    }

    fn visit_module_body(&mut self, body: &'a [Stmt]) {
        let locals = collect_scope_locals(body);
        self.scopes.push(Scope {
            params: HashSet::new(),
            locals,
        });
        self.mark_leading_docstring(body);
        for stmt in body {
            self.visit_stmt(stmt);
        }
        self.scopes.pop();
    }

    fn mark_decorator_target(&mut self, expr: &'a Expr) {
        match expr {
            Expr::Name(n) => self.upgrade_token(n.range(), TokenClass::Decorator),
            Expr::Attribute(a) => {
                self.mark_decorator_target(&a.value);
                self.upgrade_token(a.attr.range(), TokenClass::Decorator);
            }
            Expr::Call(c) => {
                self.mark_decorator_target(&c.func);
                self.visit_call_arguments(&c.arguments);
            }
            other => self.visit_expr(other),
        }
    }

    fn visit_decorator_node(&mut self, dec: &'a Decorator) {
        let at_start = dec.range().start().to_usize() + self.bom_offset;
        if let Some(slot) = self.tokens.get_mut(&(at_start, at_start + 1)) {
            *slot = TokenClass::Decorator;
        }
        self.mark_decorator_target(&dec.expression);
    }

    fn visit_parameters_in_enclosing_scope(&mut self, params: &'a Parameters) {
        for p in params
            .posonlyargs
            .iter()
            .chain(params.args.iter())
            .chain(params.kwonlyargs.iter())
        {
            self.upgrade_token(p.parameter.name.range(), TokenClass::Parameter);
            if let Some(ann) = &p.parameter.annotation {
                self.visit_expr(ann);
            }
            if let Some(def) = &p.default {
                self.visit_expr(def);
            }
        }
        if let Some(v) = &params.vararg {
            self.upgrade_token(v.name.range(), TokenClass::Parameter);
            if let Some(ann) = &v.annotation {
                self.visit_expr(ann);
            }
        }
        if let Some(k) = &params.kwarg {
            self.upgrade_token(k.name.range(), TokenClass::Parameter);
            if let Some(ann) = &k.annotation {
                self.visit_expr(ann);
            }
        }
    }

    fn visit_call_arguments(&mut self, args: &'a ruff_python_ast::Arguments) {
        for arg in &args.args {
            self.visit_expr(arg);
        }
        for kw in &args.keywords {
            if let Some(arg_ident) = &kw.arg {
                self.upgrade_token(arg_ident.range(), TokenClass::KeywordArg);
            }
            self.visit_expr(&kw.value);
        }
    }

    fn classify_nyx_cmd_call(&mut self, attr_range: TextRange, cmd: &str, is_aio: bool) {
        if let Some(cmds) = self.nyx_commands {
            if cmds.contains(cmd) && !matches!(cmd, "aio" | "special") {
                self.upgrade_token(attr_range, TokenClass::NyxCommand);
            } else {
                self.upgrade_token(attr_range, TokenClass::Error);
                let prefix = if is_aio { "aio." } else { "" };
                let r = self.to_src_range(attr_range);
                let range = clamp_diagnostic_range(self.src, r.start, r.end);
                self.diagnostics.push(DiagnosticSpan {
                    range,
                    message: format!("unknown nyx command `nyx.{prefix}{cmd}`"),
                });
            }
        } else {
            self.upgrade_token(attr_range, TokenClass::NyxCommand);
        }
    }

    fn classify_nyx_special_call(&mut self, attr_range: TextRange, fn_name: &str) {
        if crate::special::FUNCTIONS.contains(&fn_name) {
            self.upgrade_token(attr_range, TokenClass::NyxCommand);
        } else {
            self.upgrade_token(attr_range, TokenClass::Error);
            let r = self.to_src_range(attr_range);
            let range = clamp_diagnostic_range(self.src, r.start, r.end);
            self.diagnostics.push(DiagnosticSpan {
                range,
                message: format!("unknown nyx function `nyx.special.{fn_name}`"),
            });
        }
    }

    fn visit_comprehension_expr(
        &mut self,
        generators: &'a [Comprehension],
        visit_body: impl FnOnce(&mut Self),
    ) {
        if let Some((first, rest)) = generators.split_first() {
            self.visit_expr(&first.iter);
            let mut locals = HashSet::new();
            for gen in generators {
                collect_target_bindings(&gen.target, &mut locals);
            }
            self.scopes.push(Scope {
                params: HashSet::new(),
                locals,
            });
            self.visit_expr(&first.target);
            for cond in &first.ifs {
                self.visit_expr(cond);
            }
            for gen in rest {
                self.visit_expr(&gen.iter);
                self.visit_expr(&gen.target);
                for cond in &gen.ifs {
                    self.visit_expr(cond);
                }
            }
            visit_body(self);
            self.scopes.pop();
        } else {
            visit_body(self);
        }
    }
}

impl<'a> Visitor<'a> for SemanticOverlay<'a> {
    fn visit_stmt(&mut self, stmt: &'a Stmt) {
        match stmt {
            Stmt::FunctionDef(f) => {
                for dec in &f.decorator_list {
                    self.visit_decorator_node(dec);
                }
                self.upgrade_token(f.name.range(), TokenClass::FunctionDef);
                if let Some(tp) = &f.type_params {
                    self.visit_type_params(tp);
                }
                self.visit_parameters_in_enclosing_scope(&f.parameters);
                if let Some(ret) = &f.returns {
                    self.visit_expr(ret);
                }
                let params = collect_param_names(&f.parameters);
                let locals = collect_scope_locals(&f.body);
                self.scopes.push(Scope { params, locals });
                self.mark_leading_docstring(&f.body);
                for s in &f.body {
                    self.visit_stmt(s);
                }
                self.scopes.pop();
            }
            Stmt::ClassDef(c) => {
                for dec in &c.decorator_list {
                    self.visit_decorator_node(dec);
                }
                self.upgrade_token(c.name.range(), TokenClass::ClassDef);
                if let Some(tp) = &c.type_params {
                    self.visit_type_params(tp);
                }
                if let Some(args) = &c.arguments {
                    self.visit_call_arguments(args);
                }
                let locals = collect_scope_locals(&c.body);
                self.scopes.push(Scope {
                    params: HashSet::new(),
                    locals,
                });
                self.mark_leading_docstring(&c.body);
                for s in &c.body {
                    self.visit_stmt(s);
                }
                self.scopes.pop();
            }
            _ => visitor::walk_stmt(self, stmt),
        }
    }

    fn visit_expr(&mut self, expr: &'a Expr) {
        match expr {
            Expr::Lambda(l) => {
                let params = if let Some(p) = &l.parameters {
                    self.visit_parameters_in_enclosing_scope(p);
                    collect_param_names(p)
                } else {
                    HashSet::new()
                };
                self.scopes.push(Scope {
                    params,
                    locals: HashSet::new(),
                });
                self.visit_expr(&l.body);
                self.scopes.pop();
            }
            Expr::ListComp(c) => {
                self.visit_comprehension_expr(&c.generators, |this| this.visit_expr(&c.elt));
            }
            Expr::SetComp(c) => {
                self.visit_comprehension_expr(&c.generators, |this| this.visit_expr(&c.elt));
            }
            Expr::Generator(c) => {
                self.visit_comprehension_expr(&c.generators, |this| this.visit_expr(&c.elt));
            }
            Expr::DictComp(c) => {
                self.visit_comprehension_expr(&c.generators, |this| {
                    if let Some(k) = &c.key {
                        this.visit_expr(k);
                    }
                    this.visit_expr(&c.value);
                });
            }
            Expr::Call(call) => {
                self.visit_call_arguments(&call.arguments);
                match &*call.func {
                    Expr::Attribute(outer) => {
                        if let Expr::Name(n) = &*outer.value {
                            if n.id.as_str() == "nyx" && !self.is_shadowed("nyx") {
                                self.upgrade_token(n.range(), TokenClass::NyxNamespace);
                                self.classify_nyx_cmd_call(
                                    outer.attr.range(),
                                    outer.attr.as_str(),
                                    false,
                                );
                                return;
                            }
                        } else if let Expr::Attribute(inner) = &*outer.value {
                            if inner.attr.as_str() == "aio" {
                                if let Expr::Name(n) = &*inner.value {
                                    if n.id.as_str() == "nyx" && !self.is_shadowed("nyx") {
                                        self.upgrade_token(n.range(), TokenClass::NyxNamespace);
                                        self.upgrade_token(
                                            inner.attr.range(),
                                            TokenClass::NyxNamespace,
                                        );
                                        self.classify_nyx_cmd_call(
                                            outer.attr.range(),
                                            outer.attr.as_str(),
                                            true,
                                        );
                                        return;
                                    }
                                }
                            } else if inner.attr.as_str() == "special" {
                                if let Expr::Name(n) = &*inner.value {
                                    if n.id.as_str() == "nyx" && !self.is_shadowed("nyx") {
                                        self.upgrade_token(n.range(), TokenClass::NyxNamespace);
                                        self.upgrade_token(
                                            inner.attr.range(),
                                            TokenClass::NyxNamespace,
                                        );
                                        self.classify_nyx_special_call(
                                            outer.attr.range(),
                                            outer.attr.as_str(),
                                        );
                                        return;
                                    }
                                }
                            }
                        }
                        self.visit_expr(&outer.value);
                        self.upgrade_token(outer.attr.range(), TokenClass::FunctionCall);
                    }
                    Expr::Name(n) => {
                        let name = n.id.as_str();
                        let class = if self.is_shadowed(name) {
                            TokenClass::FunctionCall
                        } else if is_nyx_builtin(name) {
                            TokenClass::NyxBuiltin
                        } else if is_builtin_type(name) {
                            TokenClass::BuiltinType
                        } else if is_builtin_function(name) {
                            TokenClass::BuiltinFunction
                        } else {
                            TokenClass::FunctionCall
                        };
                        self.upgrade_token(n.range(), class);
                    }
                    other => self.visit_expr(other),
                }
            }
            Expr::Attribute(attr) => {
                if let Expr::Name(n) = &*attr.value {
                    if n.id.as_str() == "nyx" && !self.is_shadowed("nyx") {
                        self.upgrade_token(n.range(), TokenClass::NyxNamespace);
                        let name = attr.attr.as_str();
                        let class = if matches!(name, "aio" | "special") {
                            TokenClass::NyxNamespace
                        } else if self.nyx_commands.is_some_and(|cmds| cmds.contains(name))
                            || (self.nyx_commands.is_none() && name == "call")
                        {
                            TokenClass::NyxCommand
                        } else {
                            TokenClass::Property
                        };
                        self.upgrade_token(attr.attr.range(), class);
                        return;
                    }
                } else if let Expr::Attribute(inner) = &*attr.value {
                    if inner.attr.as_str() == "aio" {
                        if let Expr::Name(n) = &*inner.value {
                            if n.id.as_str() == "nyx" && !self.is_shadowed("nyx") {
                                self.upgrade_token(n.range(), TokenClass::NyxNamespace);
                                self.upgrade_token(inner.attr.range(), TokenClass::NyxNamespace);
                                let name = attr.attr.as_str();
                                let class = if self.nyx_commands.is_some_and(|cmds| {
                                    cmds.contains(name) && !matches!(name, "aio" | "special")
                                }) {
                                    TokenClass::NyxCommand
                                } else {
                                    TokenClass::Property
                                };
                                self.upgrade_token(attr.attr.range(), class);
                                return;
                            }
                        }
                    } else if inner.attr.as_str() == "special" {
                        if let Expr::Name(n) = &*inner.value {
                            if n.id.as_str() == "nyx" && !self.is_shadowed("nyx") {
                                self.upgrade_token(n.range(), TokenClass::NyxNamespace);
                                self.upgrade_token(inner.attr.range(), TokenClass::NyxNamespace);
                                let name = attr.attr.as_str();
                                let class = if crate::special::FUNCTIONS.contains(&name) {
                                    TokenClass::NyxCommand
                                } else {
                                    TokenClass::Property
                                };
                                self.upgrade_token(attr.attr.range(), class);
                                return;
                            }
                        }
                    }
                }
                self.visit_expr(&attr.value);
                self.upgrade_token(attr.attr.range(), TokenClass::Property);
            }
            Expr::Name(n) => {
                let name = n.id.as_str();
                let class = match self.lookup_scope(name) {
                    Some(ScopeBinding::Param) => TokenClass::Parameter,
                    Some(ScopeBinding::Local) => {
                        if is_all_caps(name) {
                            TokenClass::Constant
                        } else {
                            TokenClass::Variable
                        }
                    }
                    None => {
                        if name == "nyx" || name == "params" {
                            TokenClass::NyxNamespace
                        } else if is_builtin_type(name) {
                            TokenClass::BuiltinType
                        } else if is_builtin_function(name) {
                            TokenClass::BuiltinFunction
                        } else if is_nyx_builtin(name) {
                            TokenClass::NyxBuiltin
                        } else if is_all_caps(name) {
                            TokenClass::Constant
                        } else {
                            TokenClass::Variable
                        }
                    }
                };
                self.upgrade_token(n.range(), class);
            }
            _ => visitor::walk_expr(self, expr),
        }
    }
}
