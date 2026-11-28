+++
title = "Accessibility Statement"
description = "What nyx currently implements and checks for accessibility across the desktop application, CLI, and nyxart.org, what has not yet been evaluated, and how to report barriers."
template = "section.html"

[extra]
kicker = "ACCESSIBILITY · TARGET WCAG 2.2 AA"
+++

Accessibility in `nyx` is a continuing project responsibility that users and contributors can hold us accountable to, not a one-time checkbox. We work towards **WCAG 2.2 Level AA** for `nyxart.org` and equivalent practical usability across the desktop application, headless CLI, scripts, and generated figures.

To keep this statement strictly factual, this page lists **only what is implemented and verified in the repository today**, followed honestly by **what has not yet been audited or remains pointer-centric**. We treat WCAG 2.2 Level AA as a target standard and do not claim audited conformance.

## Implemented Today

### Desktop Application (`nyx`, `crates/app`)

- **Compile-time contrast tests (`crates/app/src/tokens.rs`, `docs/ux/tokens.json`):** Unit test `every_text_and_edge_pair_has_its_contrast` verifies Light and Dark themes on every test run:
  - Primary body text against page, card, raised, tint, chip, and canvas surfaces: **≥ 7:1**
  - Secondary text (`muted`), links/accents, `on_accent`, `on_activity`, `activity_text`, `success`, and `danger`: **≥ 4.5:1** (including dark ink `#1D1224` on `#D96AA4` in dark mode at 5.62:1)
  - Default control borders (`CONTROL_EDGE`): **≥ 3:1**
- **High Contrast mode (`crates/app/src/theme.rs`):** Switches control borders to `CONTROL_EDGE_HIGH` (**≥ 4.5:1** against page, card, and raised surfaces) and promotes divider lines to control borders.
- **Colour-vision deficiency (CVD) palettes & redundant cues (`crates/app/src/{tokens,regions,colormap,cvd}.rs`):**
  - **Tested 8-colour region palettes** for dark and light viewports (`REGIONS_ON_DARK_CANVAS`, `REGIONS_ON_LIGHT_CANVAS`), verified under Machado, Oliveira & Fernandes (2009) protanopia and deuteranopia simulation (OKLab distance **≥ 6.0** across all pairs; worst pairs **6.7** dark and **8.8** light; normal vision **≥ 15.0**).
  - **Non-colour redundancy:** Every geometric region carries a high-contrast number chip and legend row; slots 9–16 add a 1 px diagonal hatch pattern in 2D views (falling back to neutral grey on unhatched 3D surfaces); slots 17 and above use neutral grey (`≥ 3:1` vs canvas) plus number chips; absorbing layers (PML) share a lightness-graded grey hatched row. Status indicators (`success`, `danger`, `activity`) always pair colour with a glyph and a word, and selected regions draw a 2 px text-colour outline alongside a highlighted legend row.
  - **Field colormaps (`crates/app/src/colormap.rs`):** `Viridis` default, `Cividis (colour-vision safe)` (Nunez, Anderton & Renslow, 2018), `Inferno`, `Cool-warm`, and `Gray`. `Turbo (rainbow)` explicitly labels itself in the UI as a rainbow colormap whose non-monotonic lightness can misrepresent equal steps.
  - **Built-in CVD screenshot simulator (`crates/app/src/cvd.rs`):** Scripted runs support `cvd protan|deutan|tritan` using Machado, Oliveira & Fernandes (2009) matrices so developers can inspect screenshots under simulated colour-vision differences (documented as an approximation, not a substitute for feedback from real users).
- **Zoom, DPI scaling & keyboard shortcuts:** `Ctrl+=` / `Ctrl+-` / `Ctrl+0` UI zoom, persistent high-DPI scaling settings, command palette (`Ctrl+K`), tab shortcuts (`Alt+1`–`Alt+6`), `F5` Compute, `Esc` Stop, and `Ctrl+N`/`O`/`W`/`Shift+R`. `eframe 0.37` also bundles AccessKit integration for standard UI widgets, though the desktop app has not yet been audited with screen readers.

### Headless CLI, Scripts & MCP Server (`nyx`, `nyx-script`, `nyx-mcp`)

- Every action maps onto the same **118 JSON-Schema commands** (`nyx api list`), so full simulation workflows run non-visually via `nyx --batch`, `nyx check --json`, `nyx run`, `nyx-setup status --json`, `nyx queue`, and `nyx-mcp` stdio tools with plain-text logs, JSON, and HDF5 outputs.

### Project Website (`https://nyxart.org/`)

- **Shared contrast-verified palette:** `_tokens.scss` is generated directly from `docs/ux/tokens.json`, paired with a persistent Light/Dark toggle (`aria-pressed`), `@media (prefers-contrast: more)`, and `@media (forced-colors: active)`.
- **Navigation, focus & motion:** Semantic landmarks (`<header>`, `<nav>`, `<main>`, `<footer>`, `<article>`), `lang="en"`, Skip to main content link, visible `:focus-visible` outlines, `scope="col"` on data table headers, `aria-live="polite"` result counters on live filters, `prefers-reduced-motion: reduce` support across CSS and JS, keyboard-operable slideshow and platform tabs, `tabindex="-1"` on decorative sidenote toggles, descriptive `alt` text on plates and logo, and zero horizontal overflow on mobile reflow (390×844).
- **Automated CI audit (`website/scripts/a11y-check.mjs`):** On website pull requests and deployments, Chromium runs `axe-core` (WCAG 2.0, 2.1, and 2.2 A/AA rules) across all built routes in both Light and Dark themes, checks that `[aria-hidden="true"]` subtrees have no focusable descendants, verifies KaTeX emits `<math>` MathML elements without errors, and checks mobile viewport width.

## Known Limitations & Ongoing Work

1. **No human screen-reader audit yet on `nyxart.org`:** Automated `axe-core` runs and KaTeX MathML structural checks catch only part of real-world barriers. Neither the site pages nor multi-row matrices in the Engineering Notes have been walked through end-to-end with NVDA, VoiceOver, or JAWS.
2. **Desktop GUI screen-reader and viewport keyboard audit:** Although `eframe 0.37` bundles `accesskit` for standard widgets, the desktop app has not been audited with NVDA, VoiceOver, or Orca. Pan, zoom, and field probing inside the custom-painted `wgpu` 2D/3D viewport are currently pointer-driven; the CLI, `.nys` scripts, and JSON commands serve as the non-visual alternative today.
3. **Exported static figures (`nyx-analysis`):** Exported PNG/SVG mode galleries and 3D slice renders are visual outputs. Underlying scalars, error budgets, and field reductions remain accessible as plain text, JSON, and HDF5 datasets, and `Cividis` is available for colour-vision-safe field plots.

## Reporting Barriers & Expectations

If any part of `nyx` or `nyxart.org` blocks you, please report it:

- **Public GitHub issue:** Open an issue with the [Accessibility report](https://github.com/p-j-r/nyx/issues/new?template=accessibility.yml) form (`accessibility` label).
- **Private email (if you prefer not to share assistive-technology or personal details publicly):** Email Paul Joseph Robin at [pauljr1363@outlook.com](mailto:pauljr1363@outlook.com).

**Best-effort maintenance with accountability:** `nyx` is maintained on a best-effort basis without fixed response SLAs, while treating accessibility as a continuing responsibility that you can hold us accountable to. See `ACCESSIBILITY.md` in the [GitHub repository](https://github.com/p-j-r/nyx) for contributor guidelines and check commands.
