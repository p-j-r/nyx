// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Unified `bolero` fuzz and regression tests for `nyx_script::trace::guard`, `femcore::formula::parse`, and `nyx_script::kernel` limits.

use bolero::TypeGenerator;
use femcore::fieldexpr::Tree;
use femcore::formula::{parse as parse_formula, Named, Names};
use nyx_script::kernel::{parse_timeout_secs, push_bounded_output, MAX_TIMEOUT};
use nyx_script::trace;

struct FuzzNames;

impl Names for FuzzNames {
    fn name(&mut self, name: &str) -> Result<Option<Named>, String> {
        Ok(match name {
            "x" => Some(Named::Scalar(Tree::Leaf(0))),
            "y" => Some(Named::Scalar(Tree::Leaf(1))),
            "z" => Some(Named::Scalar(Tree::Leaf(2))),
            "V" => Some(Named::Scalar(Tree::Leaf(3))),
            "Ex" => Some(Named::Scalar(Tree::Leaf(4))),
            "Ey" => Some(Named::Scalar(Tree::Leaf(5))),
            "Ez" => Some(Named::Scalar(Tree::Leaf(6))),
            "E" => Some(Named::Vector(vec![
                (0, Tree::Leaf(4)),
                (1, Tree::Leaf(5)),
                (2, Tree::Leaf(6)),
            ])),
            _ => None,
        })
    }

    fn material(&mut self, name: &str) -> Result<Tree, String> {
        if name.trim().is_empty() {
            Err("empty material".into())
        } else {
            Ok(Tree::num(1.0))
        }
    }

    fn region(&mut self, name: &str) -> Result<Tree, String> {
        if name.trim().is_empty() {
            Err("empty region".into())
        } else {
            Ok(Tree::Leaf(7))
        }
    }
}

#[derive(Debug, TypeGenerator)]
struct KernelFuzzCase {
    timeout_bits: u64,
    cap: u16,
    chunk_splits: [u8; 4],
    payload: Vec<u8>,
}

#[test]
fn fuzz_trace_guard_and_formula_parse_no_panic() {
    let mut wrapped = String::new();
    bolero::check!()
        .with_iterations(512)
        .for_each(|bytes: &[u8]| {
            let text = String::from_utf8_lossy(bytes);
            let snippet: &str = match text.char_indices().nth(2048) {
                Some((idx, _)) => &text[..idx],
                None => &text,
            };

            let _ = trace::guard("fuzz.py", snippet);

            wrapped.clear();
            wrapped.push_str("def helper(x):\n    return x\n");
            wrapped.push_str("def target(x, y, z):\n    return (");
            wrapped.push_str(snippet);
            wrapped.push_str(")\nnyx.ems(eps_r=target)\n");
            let _ = trace::guard("fuzz_wrapped.py", &wrapped);

            let mut names = FuzzNames;
            if let Ok(tree) = parse_formula(snippet, &mut names) {
                assert!(
                    tree.leaves() <= 8,
                    "unexpected leaf index: {}",
                    tree.leaves()
                );
            }
        });
}

#[test]
fn fuzz_kernel_timeout_and_bounded_printer_no_panic() {
    bolero::check!()
        .with_type::<KernelFuzzCase>()
        .with_iterations(512)
        .for_each(|case: &KernelFuzzCase| {
            let secs = f64::from_bits(case.timeout_bits);
            let res = parse_timeout_secs(secs, "timeout_s");
            if !secs.is_finite() || secs < 0.0 {
                assert!(
                    res.is_err(),
                    "non-finite or negative timeout {secs} must fail"
                );
            } else if let Ok(d) = res {
                assert!(
                    d <= MAX_TIMEOUT,
                    "clamped duration {d:?} exceeded MAX_TIMEOUT"
                );
            }

            let text = String::from_utf8_lossy(&case.payload);
            let cap = usize::from(case.cap);
            let mut out = String::new();
            let total = text.len();
            let mut prev = 0usize;
            for &raw_pos in &case.chunk_splits {
                if total == 0 {
                    push_bounded_output(&mut out, cap, "");
                    continue;
                }
                let raw = (usize::from(raw_pos) * total / 256).clamp(prev, total);
                let mut end = raw;
                while end > prev && !text.is_char_boundary(end) {
                    end -= 1;
                }
                push_bounded_output(&mut out, cap, &text[prev..end]);
                assert!(
                    out.len() <= cap,
                    "output len {} exceeded cap {cap}",
                    out.len()
                );
                prev = end;
            }
            push_bounded_output(&mut out, cap, &text[prev..]);
            assert!(
                out.len() <= cap,
                "output len {} exceeded cap {cap}",
                out.len()
            );
            assert!(std::str::from_utf8(out.as_bytes()).is_ok());
        });
}

#[test]
fn regression_trace_guard_rejects_over_500_rounds() {
    use std::fmt::Write as _;

    let mut src = String::from("def h0(p):\n    return 1.0 if p > 0.0 else 0.0\n");
    for i in 1..505usize {
        let _ = writeln!(src, "def h{i}(p):\n    return p + 1.0");
    }
    src.push_str("def f(x, y, z):\n    return ");
    for i in 0..505usize {
        if i > 0 {
            src.push_str(" + ");
        }
        let _ = write!(src, "h{i}(x)");
    }
    src.push_str("\nnyx.ems(eps_r=f)\n");

    let err = trace::guard("deep_helpers.py", &src)
        .expect_err("trace::guard must reject >500 helper call rounds with explicit Err");
    assert!(err.contains("500"), "unexpected error message: {err}");
}

#[test]
fn regression_convert_rejects_deep_nesting_and_shared_dag_without_panic() {
    use monty_types::unstable::{object_from_graph, MontyGraph, MontyNode};
    use nyx_script::convert::{from_object, from_object_with_limits, try_to_object, ConvertLimits};
    use nyx_script::kernel::Kernel;
    use nyx_script::{Limits, Options};
    use serde_json::Value;
    use std::path::PathBuf;

    // 1. Direct ObjectRef -> Value with depth = 5000 nested list
    let mut deep_graph = MontyGraph::new();
    let mut cur = deep_graph.push(MontyNode::Int(1));
    for _ in 0..5000 {
        cur = deep_graph.push(MontyNode::List(vec![cur]));
    }
    let deep_obj = object_from_graph(deep_graph, cur).unwrap();
    let err = from_object(deep_obj.as_ref()).expect_err("depth 5000 nested list must fail cleanly");
    assert!(err.contains("depth"), "unexpected error: {err}");

    // 2. Direct ObjectRef -> Value with 40-deep shared DAG x = [x, x]
    let mut dag_graph = MontyGraph::new();
    let mut cur = dag_graph.push(MontyNode::Int(1));
    for _ in 0..40 {
        cur = dag_graph.push(MontyNode::List(vec![cur, cur]));
    }
    let dag_obj = object_from_graph(dag_graph, cur).unwrap();
    let err = from_object(dag_obj.as_ref()).expect_err("40-deep shared DAG must fail cleanly");
    assert!(err.contains("node"), "unexpected error: {err}");
    let err_ret = from_object_with_limits(
        dag_obj.as_ref(),
        ConvertLimits {
            max_depth: 128,
            max_nodes: 100_000,
            max_bytes: 2 << 20,
        },
    )
    .expect_err("40-deep shared DAG under return limits must fail cleanly");
    assert!(err_ret.contains("node"), "unexpected error: {err_ret}");

    // 3. Direct Value -> MontyObject with depth = 5000 nested array (dropped iteratively)
    let mut deep_val = Value::from(1);
    for _ in 0..5000 {
        deep_val = Value::Array(vec![deep_val]);
    }
    let err = try_to_object(&deep_val, ConvertLimits::default())
        .expect_err("depth 5000 JSON Value must fail cleanly");
    assert!(err.contains("depth"), "unexpected error: {err}");
    let mut drop_cur = Some(deep_val);
    while let Some(Value::Array(mut items)) = drop_cur.take() {
        drop_cur = items.pop();
    }

    // 4. End-to-end through Kernel worker for depth=5000 nested list and 40-deep [x, x] shared DAG
    let root = std::env::temp_dir().join(format!("nyx-convert-sec06-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).unwrap();
    let e = nyx_engine::Engine::new();
    let mut k = Kernel::new(
        &e,
        Limits::default(),
        Options {
            root: root.clone(),
            worker: Some(PathBuf::from(env!("CARGO_BIN_EXE_nyx-script-worker"))),
            on_print: None,
        },
    )
    .unwrap();
    let mut e = e;

    let deep_err = k
        .run(
            &mut e,
            "deep5000.nys",
            "x = 1\nfor _ in range(5000):\n    x = [x]\nx",
            None,
            None,
            true,
        )
        .expect_err("depth = 5000 script return must fail cleanly with Err");
    assert!(!deep_err.is_empty());

    let dag_err = k
        .run(
            &mut e,
            "dag40.nys",
            "x = 1\nfor _ in range(40):\n    x = [x, x]\nx",
            None,
            None,
            true,
        )
        .expect_err("40-deep [x, x] shared DAG script return must fail cleanly with Err");
    assert!(dag_err.contains("node"), "unexpected error: {dag_err}");

    let _ = std::fs::remove_dir_all(&root);
}
