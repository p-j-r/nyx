// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Static AST lint pass over `nyx` script calls (S4/S7): catches unknown commands, unknown keyword arguments with closest-parameter
//! suggestions, and invalid string-literal enum arguments before the script reaches Monty or the engine.
//!
//! Scripts that fail to parse return `Ok(())` so Monty reports the syntax error normally. Dynamic expressions (variables, function calls,
//! f-strings, `**kwargs` splats) are never rejected statically.

use std::collections::HashMap;

use nyx_engine::commands::CommandDesc;
use nyx_engine::Engine;
use ruff_python_ast::visitor::{self, Visitor};
use ruff_python_ast::{Arguments, Expr, Stmt};
use ruff_text_size::Ranged;
use serde_json::Value;

/// 1-based source line number for a UTF-8 byte offset.
fn line_of(src: &str, offset: usize) -> usize {
    src[..offset.min(src.len())]
        .bytes()
        .filter(|&b| b == b'\n')
        .count()
        + 1
}

/// Levenshtein edit distance between two strings (character-level).
fn levenshtein(a: &str, b: &str) -> usize {
    let a: Vec<char> = a.chars().collect();
    let b: Vec<char> = b.chars().collect();
    let mut prev: Vec<usize> = (0..=b.len()).collect();
    let mut curr = vec![0; b.len() + 1];
    for (i, &ca) in a.iter().enumerate() {
        curr[0] = i + 1;
        for (j, &cb) in b.iter().enumerate() {
            let cost = usize::from(ca != cb);
            curr[j + 1] = (prev[j + 1] + 1).min(curr[j] + 1).min(prev[j] + cost);
        }
        std::mem::swap(&mut prev, &mut curr);
    }
    prev[b.len()]
}

/// Closest candidate in `candidates` (lowercase distance primary, exact distance tie-breaker).
fn closest<'a>(
    needle: &str,
    candidates: impl IntoIterator<Item = &'a str>,
) -> Option<(&'a str, usize)> {
    let needle_low = needle.to_lowercase();
    let mut best: Option<(&'a str, usize, usize)> = None;
    for cand in candidates {
        let low_dist = levenshtein(&needle_low, &cand.to_lowercase());
        let raw_dist = levenshtein(needle, cand);
        match best {
            None => best = Some((cand, low_dist, raw_dist)),
            Some((_, best_low, best_raw)) if (low_dist, raw_dist) < (best_low, best_raw) => {
                best = Some((cand, low_dist, raw_dist));
            }
            _ => {}
        }
    }
    best.map(|(cand, low_dist, _)| (cand, low_dist))
}

/// Extracts string enum choices from a parameter schema (`"enum"`, or `"oneOf"` containing `"enum"`).
/// Returns `None` if no string enum applies or if an unconstrained `"string"` branch exists.
fn string_enum(schema: &Value) -> Option<Vec<String>> {
    if let Some(arr) = schema.get("enum").and_then(Value::as_array) {
        let choices: Vec<String> = arr
            .iter()
            .filter_map(Value::as_str)
            .map(str::to_string)
            .collect();
        return if choices.is_empty() {
            None
        } else {
            Some(choices)
        };
    }
    if let Some(alts) = schema.get("oneOf").and_then(Value::as_array) {
        let mut choices = Vec::new();
        for alt in alts {
            if alt.get("enum").is_none() && allows_arbitrary_string(alt) {
                return None;
            }
            if let Some(arr) = alt.get("enum").and_then(Value::as_array) {
                choices.extend(arr.iter().filter_map(Value::as_str).map(str::to_string));
            }
        }
        return if choices.is_empty() {
            None
        } else {
            Some(choices)
        };
    }
    None
}

fn allows_arbitrary_string(schema: &Value) -> bool {
    match schema.get("type") {
        Some(Value::String(s)) => s == "string",
        Some(Value::Array(arr)) => arr.iter().any(|v| v.as_str() == Some("string")),
        _ => false,
    }
}

fn is_axis_enum(choices: &[String]) -> bool {
    choices.len() == 3 && choices[0] == "X" && choices[1] == "Y" && choices[2] == "Z"
}

struct Linter<'a> {
    name: &'a str,
    src: &'a str,
    catalog: &'a HashMap<&'a str, &'a CommandDesc>,
    aliases: &'a HashMap<&'a str, CommandDesc>,
    cmd_names: &'a [&'a str],
    alias_names: &'a [&'a str],
    in_try_body: usize,
    problems: Vec<String>,
}

impl Linter<'_> {
    fn push(&mut self, msg: String) {
        if !self.problems.contains(&msg) {
            self.problems.push(msg);
        }
    }

    fn check_enum(
        &mut self,
        cmd: &str,
        desc: &CommandDesc,
        param: &str,
        param_schema: &Value,
        val: &str,
        offset: usize,
    ) {
        if self.in_try_body > 0 {
            return;
        }
        let Some(choices) = string_enum(param_schema) else {
            return;
        };
        if is_axis_enum(&choices) {
            if choices.iter().any(|c| c.eq_ignore_ascii_case(val)) {
                return;
            }
        } else if choices.iter().any(|c| c == val) {
            return;
        }
        let line = line_of(self.src, offset);
        let hint = closest(val, choices.iter().map(String::as_str))
            .map(|(best, _)| format!("; did you mean '{best}'?"))
            .unwrap_or_default();
        let valid = choices
            .iter()
            .map(|c| format!("'{c}'"))
            .collect::<Vec<_>>()
            .join(", ");
        let usage = crate::stubs::compact_signature(desc);
        self.push(format!(
            "{}:{line}: invalid value '{val}' for `{param}` in `nyx.{cmd}`{hint} (expected one of: {valid})\nusage: {usage}",
            self.name
        ));
    }

    fn check_unknown_kwarg(
        &mut self,
        cmd: &str,
        desc: &CommandDesc,
        kw: &str,
        props: Option<&serde_json::Map<String, Value>>,
        offset: usize,
    ) {
        let line = line_of(self.src, offset);
        let hint = props
            .and_then(|p| closest(kw, p.keys().map(String::as_str)))
            .map(|(best, _)| format!("; did you mean '{best}'?"))
            .unwrap_or_default();
        let usage = crate::stubs::compact_signature(desc);
        self.push(format!(
            "{}:{line}: unknown keyword argument '{kw}' for `nyx.{cmd}`{hint}\nusage: {usage}",
            self.name
        ));
    }

    fn check_call(
        &mut self,
        cmd: &str,
        is_aio: bool,
        is_call_wrapper: bool,
        arguments: &Arguments,
        offset: usize,
    ) {
        let desc = self
            .catalog
            .get(cmd)
            .copied()
            .or_else(|| (!is_aio).then(|| self.aliases.get(cmd)).flatten());
        let Some(desc) = desc else {
            let line = line_of(self.src, offset);
            let prefix = if is_aio { "aio." } else { "" };
            let candidates = self.cmd_names.iter().copied().chain(
                (!is_aio)
                    .then_some(self.alias_names.iter().copied())
                    .into_iter()
                    .flatten(),
            );
            let hint = closest(cmd, candidates)
                .filter(|(_, dist)| *dist <= 3)
                .map(|(best, _)| format!("; did you mean `nyx.{prefix}{best}`?"))
                .unwrap_or_default();
            self.push(format!(
                "{}:{line}: unknown command `nyx.{prefix}{cmd}`{hint}",
                self.name
            ));
            return;
        };

        let props = desc.schema.get("properties").and_then(Value::as_object);
        let allow_additional = desc
            .schema
            .get("additionalProperties")
            .and_then(Value::as_bool)
            == Some(true);
        let has_kw_splat = arguments.keywords.iter().any(|k| k.arg.is_none());

        for k in &arguments.keywords {
            let Some(arg_ident) = &k.arg else {
                continue;
            };
            let param = arg_ident.as_str();
            let k_offset = k.range.start().to_usize();
            if let Some(param_schema) = props.and_then(|p| p.get(param)) {
                if let Expr::StringLiteral(s) = &k.value {
                    self.check_enum(
                        cmd,
                        desc,
                        param,
                        param_schema,
                        s.value.to_str(),
                        s.range().start().to_usize(),
                    );
                }
            } else if !allow_additional && !has_kw_splat {
                self.check_unknown_kwarg(cmd, desc, param, props, k_offset);
            }
        }

        // Also validate literal dict form: `nyx.<cmd>({...})` or `nyx.call("<cmd>", {...})`
        let dict_pos = usize::from(is_call_wrapper);
        if arguments.keywords.is_empty() && arguments.args.len() == dict_pos + 1 {
            if let Some(Expr::Dict(d)) = arguments.args.get(dict_pos) {
                let has_dict_splat = d.items.iter().any(|item| item.key.is_none());
                for item in &d.items {
                    let Some(Expr::StringLiteral(key_lit)) = &item.key else {
                        continue;
                    };
                    let param = key_lit.value.to_str();
                    let k_offset = key_lit.range().start().to_usize();
                    if let Some(param_schema) = props.and_then(|p| p.get(param)) {
                        if let Expr::StringLiteral(val_lit) = &item.value {
                            self.check_enum(
                                cmd,
                                desc,
                                param,
                                param_schema,
                                val_lit.value.to_str(),
                                val_lit.range().start().to_usize(),
                            );
                        }
                    } else if !allow_additional && !has_dict_splat {
                        self.check_unknown_kwarg(cmd, desc, param, props, k_offset);
                    }
                }
            }
        }
    }
}

impl<'a> Visitor<'a> for Linter<'_> {
    fn visit_stmt(&mut self, stmt: &'a Stmt) {
        if let Stmt::Try(t) = stmt {
            self.in_try_body += 1;
            for s in &t.body {
                self.visit_stmt(s);
            }
            self.in_try_body -= 1;
            for h in &t.handlers {
                self.visit_except_handler(h);
            }
            for s in &t.orelse {
                self.visit_stmt(s);
            }
            for s in &t.finalbody {
                self.visit_stmt(s);
            }
            return;
        }
        visitor::walk_stmt(self, stmt);
    }

    fn visit_expr(&mut self, e: &'a Expr) {
        if let Expr::Call(c) = e {
            let offset = c.range().start().to_usize();
            if let Expr::Attribute(outer) = &*c.func {
                if let Expr::Name(n) = &*outer.value {
                    if n.id.as_str() == "nyx" {
                        let attr = outer.attr.as_str();
                        if attr == "call" {
                            if let Some(Expr::StringLiteral(s)) = c.arguments.args.first() {
                                self.check_call(
                                    s.value.to_str(),
                                    false,
                                    true,
                                    &c.arguments,
                                    offset,
                                );
                            }
                        } else if !matches!(attr, "aio" | "special") {
                            self.check_call(attr, false, false, &c.arguments, offset);
                        }
                    }
                } else if let Expr::Attribute(inner) = &*outer.value {
                    if matches!(&*inner.value, Expr::Name(n) if n.id.as_str() == "nyx") {
                        if inner.attr.as_str() == "aio" {
                            self.check_call(outer.attr.as_str(), true, false, &c.arguments, offset);
                        } else if inner.attr.as_str() == "special" {
                            let fn_name = outer.attr.as_str();
                            if !crate::special::FUNCTIONS.contains(&fn_name) {
                                let line = line_of(self.src, offset);
                                let hint =
                                    closest(fn_name, crate::special::FUNCTIONS.iter().copied())
                                        .filter(|(_, dist)| *dist <= 3)
                                        .map(|(best, _)| {
                                            format!("; did you mean `nyx.special.{best}`?")
                                        })
                                        .unwrap_or_default();
                                self.push(format!(
                                    "{}:{line}: unknown function `nyx.special.{fn_name}`{hint}",
                                    self.name
                                ));
                            }
                        }
                    }
                }
            }
        }
        visitor::walk_expr(self, e);
    }
}

/// Validates `nyx.<cmd>(...)`, `nyx.aio.<cmd>(...)`, and `nyx.call("<cmd>", ...)` calls against `engine.catalog()`.
/// Returns `Ok(())` on parse errors so Monty reports syntax errors normally.
pub fn check(name: &str, src: &str, engine: &Engine) -> Result<(), String> {
    let src = src.strip_prefix('\u{feff}').unwrap_or(src);
    let Ok(parsed) = ruff_python_parser::parse_module(src) else {
        return Ok(());
    };
    let catalog = engine.catalog();
    let by_name: HashMap<&str, &CommandDesc> =
        catalog.iter().map(|c| (c.name.as_str(), c)).collect();
    let mut aliases = HashMap::new();
    if let Some(&fig) = by_name.get("figure") {
        aliases.insert(
            "geometry_figure",
            crate::stubs::figure_alias_desc(fig, "geometry_figure", "geometry"),
        );
        aliases.insert(
            "mesh_figure",
            crate::stubs::figure_alias_desc(fig, "mesh_figure", "mesh"),
        );
    }
    aliases.insert("transaction", crate::stubs::transaction_alias_desc());
    let cmd_names: Vec<&str> = catalog.iter().map(|c| c.name.as_str()).collect();
    let alias_names: Vec<&str> = aliases.keys().copied().collect();
    let mut linter = Linter {
        name,
        src,
        catalog: &by_name,
        aliases: &aliases,
        cmd_names: &cmd_names,
        alias_names: &alias_names,
        in_try_body: 0,
        problems: Vec::new(),
    };
    for stmt in &parsed.syntax().body {
        linter.visit_stmt(stmt);
    }
    if linter.problems.is_empty() {
        Ok(())
    } else {
        linter.problems.truncate(5);
        Err(linter.problems.join("\n"))
    }
}
