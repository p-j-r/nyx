+++
title = "Benchmarks & Validation"
description = "Full numerical results, publication plates, live CI checks, SQuADDS hardware parity, and a candid engineering audit split into four focused reports."
template = "benchmarks/list.html"
page_template = "benchmarks/page.html"
sort_by = "weight"

[extra]
kicker = "VERIFICATION, VALIDATION & HARDWARE BENCHMARKS"
math = true
+++

Validation in `nyx` runs inside repeatable Rust integration tests (`crates/nyx-engine/tests/validation_*.rs`, `squadds_smoke.rs`, `squadds_engine_smoke.rs`, `fr25_33_e2e.rs`) and the benchmark driver `crates/nyx-engine/examples/squadds_bench.rs`. Rather than squeezing 418 SQuADDS runs, hardware datasets, and audit findings onto one long page, we organise them into four focused benchmark reports below. Each report pairs plain-language takeaways with exact numerical data, error bars, and known limits—including every gate failure observed on the frozen `9480093a` baseline. Tagged releases (`v0.3` and onward) re-run the validation and tutorial verification suite automatically in CI.
