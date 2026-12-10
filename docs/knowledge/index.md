---
okf_version: "0.1"
title: "nyx Knowledge Base"
summary: "Progressive-disclosure architecture decisions, crate feature cards, and cross-cutting concepts for nyx."
---
# `nyx` Knowledge Base (OKF)

This directory uses Google's **Open Knowledge Format (OKF)** as the single machine-checked source of truth for agents and contributors. Read this root index first, then follow **only** the `features/` cards and `decisions/` relevant to your change.

> **Organic Growth Policy:** Do **not** artificially cap the number of feature cards or decision records. Add or update cards locally as features evolve, and compact/archive superseded records periodically. Structural integrity (valid OKF frontmatter, existing `owned_files`, working links, full crate coverage, and Mermaid DAG parity) is enforced in Rust by `crates/nyx-engine/tests/layering.rs`.

## Sections
- [**Decisions (`decisions/`)**](decisions/index.md) — Enduring cross-crate architectural trade-offs and scientific policies (`type: decision`).
- [**Feature Cards (`features/`)**](features/index.md) — Surgical module-level guides (`owned_files`, `do_not_touch`, `invariants`, `tests`, `known_limits`; `type: reference`).
- [**Concepts (`concepts/`)**](concepts/index.md) — Shared cross-cutting models such as `CellMesh` conformity and Two-Tier Determinism (`type: concept`).
- **Frozen Contracts & History:** [Interface Contracts](../architecture/contracts/README.md) · [Historical ADR Archive](../history/adr/README.md) · [Historical Plans](../history/README.md)

## Workspace Dependency DAG (Verified Against `layering.rs`)

```mermaid
flowchart LR
  %% Leaves (&[]): geom, nyx-store, nyx-storage, nyx-materials, nyx-connect
  femcore --> geom
  nyx-physics --> femcore
  nyx-dfs --> nyx-physics & femcore
  nyx-sms --> nyx-physics & femcore
  nyx-ems --> nyx-physics & femcore
  nyx-analysis --> nyx-physics & femcore & geom
  nyx-engine --> nyx-physics & nyx-dfs & nyx-sms & nyx-ems & nyx-analysis & nyx-store & nyx-storage & nyx-materials & femcore & geom
  nyx-install --> nyx-connect & nyx-store
  nyx-mcp --> nyx-engine & nyx-script
  nyx-script --> nyx-engine
  nyx --> nyx-engine & nyx-connect & nyx-script
```
