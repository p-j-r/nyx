---
type: decision
id: "0134"
status: active
owned_files:
  - website/site-prep/src/main.rs
  - website/site-prep/src/sanitize.rs
  - .github/workflows/pages.yml
---
# 0134: Isolated Zola Project Hub & Fail-Closed Confidentiality Gate

## Decision
The public project hub lives in `website/` (Zola static site) fed by the standalone `website/site-prep` Rust extractor, enforcing a fail-closed confidentiality deny-list (`site-prep --check`) before publication.

## Constraints & Rules
- Do not add Node.js or web dependencies to the root Cargo workspace (`playwright-core`/`axe-core` a11y checks stay isolated inside `.github/workflows/pages.yml`).
- Only run `site-prep --check` on PRs when `website/**`, `docs/api/**`, `docs/ux/tokens.json`, or `materials/**` change (always run on main/release pushes).
