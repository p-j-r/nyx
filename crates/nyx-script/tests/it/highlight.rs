// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Integration tests for `nyx_script::highlight`: real `.nys` scripts, semantic scoping and shadowing,
//! catalog command validation, incomplete mid-typing recovery, UTF-8 BOM, and Unicode safety.

use std::collections::HashSet;

use nyx_engine::Engine;
use nyx_script::highlight::{command_names, highlight, HighlightResult, TokenClass};

fn assert_invariants(src: &str, res: &HighlightResult) {
    let mut prev_end = 0usize;
    for span in &res.spans {
        assert!(
            span.range.start < span.range.end,
            "empty span {:?} for class {:?}",
            span.range,
            span.class
        );
        assert!(
            span.range.end <= src.len(),
            "span {:?} out of bounds for len {}",
            span.range,
            src.len()
        );
        assert!(
            span.range.start >= prev_end,
            "overlapping or unsorted spans: prev_end={prev_end}, span={:?}",
            span.range
        );
        assert!(
            src.is_char_boundary(span.range.start) && src.is_char_boundary(span.range.end),
            "span {:?} not on UTF-8 char boundaries",
            span.range
        );
        prev_end = span.range.end;
    }

    for diag in &res.diagnostics {
        assert!(
            diag.range.start <= diag.range.end && diag.range.end <= src.len(),
            "diagnostic range {:?} out of bounds for len {}",
            diag.range,
            src.len()
        );
        assert!(
            src.is_char_boundary(diag.range.start) && src.is_char_boundary(diag.range.end),
            "diagnostic range {:?} not on UTF-8 char boundaries",
            diag.range
        );
        if !src.is_empty() {
            assert!(
                diag.range.start < diag.range.end,
                "zero-width diagnostic {:?} on non-empty input: {}",
                diag.range,
                diag.message
            );
        }
        assert!(
            !diag.message.is_empty(),
            "diagnostic message must not be empty"
        );
    }
}

fn token_texts<'a>(src: &'a str, res: &HighlightResult) -> Vec<(&'a str, TokenClass)> {
    res.spans
        .iter()
        .map(|s| (&src[s.range.clone()], s.class))
        .collect()
}

fn classes_for(src: &str, res: &HighlightResult, needle: &str) -> Vec<TokenClass> {
    res.spans
        .iter()
        .filter(|s| &src[s.range.clone()] == needle)
        .map(|s| s.class)
        .collect()
}

fn nth_class(src: &str, res: &HighlightResult, needle: &str, occurrence: usize) -> TokenClass {
    let matches = classes_for(src, res, needle);
    *matches.get(occurrence).unwrap_or_else(|| {
        panic!("expected occurrence {occurrence} of `{needle}`, found {matches:?} in:\n{src}")
    })
}

fn sample_commands() -> HashSet<String> {
    let engine = Engine::new();
    command_names(&engine)
}

#[test]
fn command_names_includes_catalog_call_and_aio() {
    let cmds = sample_commands();
    assert!(cmds.contains("call"));
    assert!(cmds.contains("aio"));
    assert!(cmds.contains("project_new"));
    assert!(cmds.contains("set_param"));
    assert!(cmds.contains("solve_run"));
    assert!(cmds.contains("integrate"));
}

#[test]
fn real_nys_script_semantic_classification() {
    let src = r#""""Waveguide cross-section sweep."""
# Constants and parameters
C0 = 299792458.0
LAMBDA = 1.55e-6
E = 1.0

nyx.project_new(dim=2, title="waveguide")
nyx.set_param(name="w", value=5e-7)
nyx.add_physics(physics="ems", study="modes", study_params={"freq": C0 / LAMBDA})

def energy_density(p, scale=1.0):
    """Compute electric field energy density."""
    e = p["E"]
    return scale * where(lt(p.x, 0.0), material("silica"), region("Si")) * norm2(e)

nyx.integrate(expr=energy_density, wait=True)
nyx.call("solve_run", physics="ems", wait=False)
res = nyx.aio.solve_run(physics="ems")
val = params["w"]
"#;
    let cmds = sample_commands();
    let res = highlight(src, Some(&cmds));
    assert_invariants(src, &res);
    assert!(
        res.diagnostics.is_empty(),
        "unexpected diagnostics: {:?}",
        res.diagnostics
    );

    // Module and function docstrings
    assert_eq!(
        nth_class(src, &res, r#""""Waveguide cross-section sweep.""""#, 0),
        TokenClass::Docstring
    );
    assert_eq!(
        nth_class(
            src,
            &res,
            r#""""Compute electric field energy density.""""#,
            0
        ),
        TokenClass::Docstring
    );

    // Comments
    assert_eq!(
        nth_class(src, &res, "# Constants and parameters", 0),
        TokenClass::Comment
    );

    // Constants vs single-letter variable
    assert_eq!(
        classes_for(src, &res, "C0"),
        vec![TokenClass::Constant, TokenClass::Constant]
    );
    assert_eq!(
        classes_for(src, &res, "LAMBDA"),
        vec![TokenClass::Constant, TokenClass::Constant]
    );
    assert_eq!(classes_for(src, &res, "E"), vec![TokenClass::Variable]);

    // Nyx namespace and valid commands
    assert!(classes_for(src, &res, "nyx")
        .iter()
        .all(|&c| c == TokenClass::NyxNamespace));
    assert_eq!(
        classes_for(src, &res, "aio"),
        vec![TokenClass::NyxNamespace]
    );
    assert_eq!(
        classes_for(src, &res, "params"),
        vec![TokenClass::NyxNamespace]
    );
    assert_eq!(
        classes_for(src, &res, "project_new"),
        vec![TokenClass::NyxCommand]
    );
    assert_eq!(
        classes_for(src, &res, "set_param"),
        vec![TokenClass::NyxCommand]
    );
    assert_eq!(
        classes_for(src, &res, "add_physics"),
        vec![TokenClass::NyxCommand]
    );
    assert_eq!(
        classes_for(src, &res, "integrate"),
        vec![TokenClass::NyxCommand]
    );
    assert_eq!(classes_for(src, &res, "call"), vec![TokenClass::NyxCommand]);
    assert_eq!(
        classes_for(src, &res, "solve_run"),
        vec![TokenClass::NyxCommand]
    );

    // Keyword arguments
    assert_eq!(classes_for(src, &res, "dim"), vec![TokenClass::KeywordArg]);
    assert_eq!(
        classes_for(src, &res, "title"),
        vec![TokenClass::KeywordArg]
    );
    assert_eq!(
        classes_for(src, &res, "study_params"),
        vec![TokenClass::KeywordArg]
    );
    assert_eq!(classes_for(src, &res, "expr"), vec![TokenClass::KeywordArg]);
    assert_eq!(
        classes_for(src, &res, "wait"),
        vec![TokenClass::KeywordArg, TokenClass::KeywordArg]
    );

    // Function def, parameters, local var, property, Nyx builtins
    assert_eq!(
        nth_class(src, &res, "energy_density", 0),
        TokenClass::FunctionDef
    );
    assert_eq!(
        nth_class(src, &res, "energy_density", 1),
        TokenClass::Variable
    );
    assert_eq!(
        classes_for(src, &res, "p"),
        vec![
            TokenClass::Parameter,
            TokenClass::Parameter,
            TokenClass::Parameter
        ]
    );
    assert_eq!(
        classes_for(src, &res, "scale"),
        vec![TokenClass::Parameter, TokenClass::Parameter]
    );
    assert_eq!(
        classes_for(src, &res, "e"),
        vec![TokenClass::Variable, TokenClass::Variable]
    );
    assert_eq!(classes_for(src, &res, "x"), vec![TokenClass::Property]);
    assert_eq!(
        classes_for(src, &res, "where"),
        vec![TokenClass::NyxBuiltin]
    );
    assert_eq!(classes_for(src, &res, "lt"), vec![TokenClass::NyxBuiltin]);
    assert_eq!(
        classes_for(src, &res, "material"),
        vec![TokenClass::NyxBuiltin]
    );
    assert_eq!(
        classes_for(src, &res, "region"),
        vec![TokenClass::NyxBuiltin]
    );
    assert_eq!(
        classes_for(src, &res, "norm2"),
        vec![TokenClass::NyxBuiltin]
    );

    // Singletons
    assert_eq!(classes_for(src, &res, "True"), vec![TokenClass::Singleton]);
    assert_eq!(classes_for(src, &res, "False"), vec![TokenClass::Singleton]);
}

#[test]
fn local_shadowing_overrides_nyx_builtins_and_params() {
    let src = r#"
region = "Si"
nyx.set_material(physics="ems", region=region, material="silicon")

for step in range(5):
    print(step)

doubled = [step * 2 for step in range(3)]
s = sqrt(4.0)

def outer(p):
    def inner():
        return p
    def shadowed():
        p = 42
        return p
    return inner() + shadowed()

def caller():
    return step(1.0)
"#;
    let cmds = sample_commands();
    let res = highlight(src, Some(&cmds));
    assert_invariants(src, &res);
    assert!(res.diagnostics.is_empty());

    // `region` assigned locally -> Variable, while kwarg `region=` -> KeywordArg
    assert_eq!(
        classes_for(src, &res, "region"),
        vec![
            TokenClass::Variable,
            TokenClass::KeywordArg,
            TokenClass::Variable
        ]
    );
    // `material=` is KeywordArg
    assert_eq!(
        classes_for(src, &res, "material"),
        vec![TokenClass::KeywordArg]
    );

    // `step` is bound in module scope by `for step in range(5)` -> Variable everywhere at module scope,
    // and in `caller()` module-level `step` shadows NyxBuiltin so `step(1.0)` is FunctionCall!
    assert_eq!(nth_class(src, &res, "step", 0), TokenClass::Variable);
    assert_eq!(nth_class(src, &res, "step", 1), TokenClass::Variable);
    assert_eq!(nth_class(src, &res, "step", 2), TokenClass::Variable);
    assert_eq!(nth_class(src, &res, "step", 3), TokenClass::Variable);
    assert_eq!(nth_class(src, &res, "step", 4), TokenClass::FunctionCall);

    // Builtin functions
    assert_eq!(
        classes_for(src, &res, "range"),
        vec![TokenClass::BuiltinFunction, TokenClass::BuiltinFunction]
    );
    assert_eq!(
        classes_for(src, &res, "print"),
        vec![TokenClass::BuiltinFunction]
    );
    // Unshadowed NyxBuiltin
    assert_eq!(classes_for(src, &res, "sqrt"), vec![TokenClass::NyxBuiltin]);

    // Enclosing parameter vs inner local shadow
    assert_eq!(
        classes_for(src, &res, "p"),
        vec![
            TokenClass::Parameter, // def outer(p)
            TokenClass::Parameter, // inner: return p
            TokenClass::Variable,  // shadowed: p = 42
            TokenClass::Variable,  // shadowed: return p
        ]
    );
}

#[test]
fn comprehension_shadowing_does_not_leak_to_enclosing_scope() {
    let src = r#"
xs = [step * 2 for step in range(3)]
y = step(1.5)
"#;
    let res = highlight(src, None);
    assert_invariants(src, &res);
    assert_eq!(
        classes_for(src, &res, "step"),
        vec![
            TokenClass::Variable,
            TokenClass::Variable,
            TokenClass::NyxBuiltin
        ]
    );
}

#[test]
fn unknown_nyx_commands_produce_error_and_diagnostic() {
    let src = r#"
nyx.bogus_cmd(x=1)
nyx.aio.also_bogus(y=2)
f = nyx.project_new
g = nyx.aio
h = nyx.not_a_cmd
"#;
    let cmds = sample_commands();
    let res = highlight(src, Some(&cmds));
    assert_invariants(src, &res);

    assert_eq!(classes_for(src, &res, "bogus_cmd"), vec![TokenClass::Error]);
    assert_eq!(
        classes_for(src, &res, "also_bogus"),
        vec![TokenClass::Error]
    );
    assert_eq!(
        classes_for(src, &res, "project_new"),
        vec![TokenClass::NyxCommand]
    );
    assert_eq!(
        classes_for(src, &res, "aio"),
        vec![TokenClass::NyxNamespace, TokenClass::NyxNamespace]
    );
    assert_eq!(
        classes_for(src, &res, "not_a_cmd"),
        vec![TokenClass::Property]
    );

    assert_eq!(res.diagnostics.len(), 2);
    assert_eq!(&src[res.diagnostics[0].range.clone()], "bogus_cmd");
    assert!(res.diagnostics[0].message.contains("nyx.bogus_cmd"));
    assert_eq!(&src[res.diagnostics[1].range.clone()], "also_bogus");
    assert!(res.diagnostics[1].message.contains("nyx.aio.also_bogus"));

    // Without catalog, unknown commands are treated as NyxCommand with no unknown-command diagnostics
    let res_no_cat = highlight(src, None);
    assert_invariants(src, &res_no_cat);
    assert_eq!(
        classes_for(src, &res_no_cat, "bogus_cmd"),
        vec![TokenClass::NyxCommand]
    );
    assert!(res_no_cat.diagnostics.is_empty());
}

#[test]
fn classes_decorators_lambdas_builtins_and_methods() {
    let src = r#"
@my_decorator
@pkg.trace_wrap(label="test")
class Solver:
    """Custom solver helper."""
    def run(self, x: float) -> int:
        fn = lambda a, b=1: a + b
        items = list(range(int(x)))
        try:
            return items.index(fn(1))
        except ValueError as err:
            raise RuntimeError(str(err)) from None
"#;
    let res = highlight(src, None);
    assert_invariants(src, &res);
    assert!(res.diagnostics.is_empty());

    assert_eq!(
        classes_for(src, &res, "@"),
        vec![TokenClass::Decorator, TokenClass::Decorator]
    );
    assert_eq!(
        classes_for(src, &res, "my_decorator"),
        vec![TokenClass::Decorator]
    );
    assert_eq!(classes_for(src, &res, "pkg"), vec![TokenClass::Decorator]);
    assert_eq!(
        classes_for(src, &res, "trace_wrap"),
        vec![TokenClass::Decorator]
    );
    assert_eq!(
        classes_for(src, &res, "label"),
        vec![TokenClass::KeywordArg]
    );
    assert_eq!(classes_for(src, &res, "Solver"), vec![TokenClass::ClassDef]);
    assert_eq!(
        nth_class(src, &res, r#""""Custom solver helper.""""#, 0),
        TokenClass::Docstring
    );
    assert_eq!(classes_for(src, &res, "run"), vec![TokenClass::FunctionDef]);
    assert_eq!(classes_for(src, &res, "self"), vec![TokenClass::Parameter]);
    assert_eq!(
        classes_for(src, &res, "float"),
        vec![TokenClass::BuiltinType]
    );
    assert_eq!(
        classes_for(src, &res, "int"),
        vec![TokenClass::BuiltinType, TokenClass::BuiltinType]
    );
    assert_eq!(
        classes_for(src, &res, "list"),
        vec![TokenClass::BuiltinType]
    );
    assert_eq!(classes_for(src, &res, "str"), vec![TokenClass::BuiltinType]);
    assert_eq!(
        classes_for(src, &res, "ValueError"),
        vec![TokenClass::BuiltinType]
    );
    assert_eq!(
        classes_for(src, &res, "RuntimeError"),
        vec![TokenClass::BuiltinType]
    );
    assert_eq!(classes_for(src, &res, "None"), vec![TokenClass::Singleton]);
    assert_eq!(
        classes_for(src, &res, "a"),
        vec![TokenClass::Parameter, TokenClass::Parameter]
    );
    assert_eq!(
        classes_for(src, &res, "b"),
        vec![TokenClass::Parameter, TokenClass::Parameter]
    );
    assert_eq!(
        classes_for(src, &res, "index"),
        vec![TokenClass::FunctionCall]
    );
    assert_eq!(nth_class(src, &res, "fn", 0), TokenClass::Variable);
    assert_eq!(nth_class(src, &res, "fn", 1), TokenClass::FunctionCall);
}

#[test]
fn f_strings_highlight_interpolated_expressions() {
    let src = r#"
def fmt(n_eff, mode):
    return f"mode {mode}: n_eff = {n_eff:.4f} (abs={abs(n_eff)})"
"#;
    let res = highlight(src, None);
    assert_invariants(src, &res);
    assert!(res.diagnostics.is_empty());

    assert_eq!(
        classes_for(src, &res, "mode"),
        vec![TokenClass::Parameter, TokenClass::Parameter]
    );
    assert_eq!(
        classes_for(src, &res, "n_eff"),
        vec![
            TokenClass::Parameter,
            TokenClass::Parameter,
            TokenClass::Parameter
        ]
    );
    assert_eq!(
        classes_for(src, &res, "abs"),
        vec![TokenClass::BuiltinFunction]
    );

    let toks = token_texts(src, &res);
    assert!(toks
        .iter()
        .any(|&(t, c)| t == "f\"" && c == TokenClass::String));
    assert!(toks
        .iter()
        .any(|&(t, c)| t == "mode " && c == TokenClass::String));
    assert!(toks
        .iter()
        .any(|&(t, c)| t == "{" && c == TokenClass::Punctuation));
    assert!(toks
        .iter()
        .any(|&(t, c)| t == "}" && c == TokenClass::Punctuation));
}

#[test]
fn soft_keywords_match_and_case_vs_identifiers() {
    let src = r#"
match = 1
case = 2
match match:
    case 1:
        pass
"#;
    let res = highlight(src, None);
    assert_invariants(src, &res);
    assert!(res.diagnostics.is_empty());

    assert_eq!(
        classes_for(src, &res, "match"),
        vec![
            TokenClass::Variable,
            TokenClass::Keyword,
            TokenClass::Variable
        ]
    );
    assert_eq!(
        classes_for(src, &res, "case"),
        vec![TokenClass::Variable, TokenClass::Keyword]
    );
}

#[test]
fn mid_typing_incomplete_code_recovers_cleanly() {
    let cases = [
        // Unclosed single-quoted string followed by valid line
        "x = 'unclosed\ny = 42\n",
        // Unclosed double-quoted string
        "nyx.set_param(name=\"width",
        // Unclosed triple-quoted string
        "s = \"\"\"hello\nworld",
        // Unclosed f-string and open interpolation brace
        "msg = f\"value = {x",
        "msg = f\"value = {",
        // Partial scientific notation and hex literal
        "val = 1e-\n",
        "bad = 0x\n",
        // Unclosed paren mid-call
        "nyx.set_param(name=\"w\", value=",
        // Broken indentation / incomplete def
        "def f(x):\n",
    ];

    let cmds = sample_commands();
    for src in cases {
        let res = highlight(src, Some(&cmds));
        assert_invariants(src, &res);
        assert!(
            !res.spans.is_empty(),
            "expected non-empty highlight spans for incomplete input:\n{src}"
        );
    }

    // Verify single-line unclosed string does NOT swallow the next line's `y = 42`
    let unclosed = "x = 'unclosed\ny = 42\n";
    let res = highlight(unclosed, Some(&cmds));
    assert_eq!(classes_for(unclosed, &res, "y"), vec![TokenClass::Variable]);
    assert_eq!(classes_for(unclosed, &res, "42"), vec![TokenClass::Number]);
    assert!(!res.diagnostics.is_empty());

    // Verify partial `1e-` parses cleanly with spans for `1`, `e`, `-`
    let sci = "val = 1e-\n";
    let res_sci = highlight(sci, Some(&cmds));
    assert_eq!(classes_for(sci, &res_sci, "1"), vec![TokenClass::Number]);
    assert_eq!(classes_for(sci, &res_sci, "-"), vec![TokenClass::Operator]);

    // Verify invalid hex `0x` yields Error token + diagnostic
    let hex = "bad = 0x\n";
    let res_hex = highlight(hex, Some(&cmds));
    assert!(res_hex.spans.iter().any(|s| s.class == TokenClass::Error));
    assert!(!res_hex.diagnostics.is_empty());
}

#[test]
fn utf8_bom_shifts_all_span_and_diagnostic_offsets() {
    let src = "\u{feff}nyx.project_new(dim=2)\nnyx.bogus()\nx = (\n";
    let cmds = sample_commands();
    let res = highlight(src, Some(&cmds));
    assert_invariants(src, &res);

    // Every span must slice to the exact expected token directly in `src` (not off by 3 bytes!)
    assert_eq!(nth_class(src, &res, "nyx", 0), TokenClass::NyxNamespace);
    assert_eq!(
        nth_class(src, &res, "project_new", 0),
        TokenClass::NyxCommand
    );
    assert_eq!(nth_class(src, &res, "dim", 0), TokenClass::KeywordArg);
    assert_eq!(nth_class(src, &res, "2", 0), TokenClass::Number);
    assert_eq!(nth_class(src, &res, "bogus", 0), TokenClass::Error);

    // First span starts at byte 3 (immediately after the 3-byte BOM)
    assert_eq!(res.spans[0].range, 3..6);
    assert_eq!(&src[res.spans[0].range.clone()], "nyx");

    // Diagnostics include both unknown command `bogus` and unclosed `(` with exact BOM-shifted slices
    assert!(res
        .diagnostics
        .iter()
        .any(|d| &src[d.range.clone()] == "bogus"));
    assert!(res.diagnostics.len() >= 2);
}

#[test]
fn unicode_comments_strings_and_identifiers() {
    let src = "# λ = 1.55 µm — Si waveguide\nλ = 1.55e-6\nε_r = 12.1\nlabel = \"µm — π\"\nω = (\n";
    let res = highlight(src, None);
    assert_invariants(src, &res);

    assert_eq!(
        nth_class(src, &res, "# λ = 1.55 µm — Si waveguide", 0),
        TokenClass::Comment
    );
    assert_eq!(nth_class(src, &res, "λ", 0), TokenClass::Variable);
    assert_eq!(nth_class(src, &res, "1.55e-6", 0), TokenClass::Number);
    assert_eq!(nth_class(src, &res, "ε_r", 0), TokenClass::Variable);
    assert_eq!(nth_class(src, &res, "\"µm — π\"", 0), TokenClass::String);
    assert_eq!(nth_class(src, &res, "ω", 0), TokenClass::Variable);
    assert!(!res.diagnostics.is_empty());
}

#[test]
fn empty_and_whitespace_inputs() {
    for src in ["", "   \n\t\r\n  ", "\u{feff}"] {
        let res = highlight(src, None);
        assert_invariants(src, &res);
        assert!(res.spans.is_empty());
        assert!(res.diagnostics.is_empty());
    }
}
