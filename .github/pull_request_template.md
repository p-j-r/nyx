## Summary
<!-- What changed and why? Reference any related issue or ADR. -->

## Verification
- [ ] `bash docs/architecture/check_code_to_adr.sh` passes (new files mapped in `docs/architecture/CODE_TO_ADR.md`)
- [ ] `cargo fmt --check` passes on formatted crates (ADR 65)
- [ ] `cargo clippy --release --workspace --all-targets --no-deps -- -D warnings` passes
- [ ] Relevant `--release` tests pass (`tools/vvuq_ci.sh --tier 1` or `tools/vvuq_ci.ps1 -Tier 1`)
- [ ] No unintended changes to golden baselines (`**/tests/golden/**`, `crates/geom/golden/**`)
- [ ] For UI, figure, or website changes: checked contrast/colour-vision cues, keyboard navigation, and accessibility (`ACCESSIBILITY.md` / `website/scripts/a11y-check.mjs`)

## Licensing
- [ ] I agree to the contribution licensing terms in `CONTRIBUTING.md`.
