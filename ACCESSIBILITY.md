# Accessibility Statement

`nyx` treats accessibility as a continuing responsibility that users and contributors can hold the project accountable to, rather than a one-time checklist. We aim towards the **Web Content Accessibility Guidelines (WCAG) 2.2 Level AA** for the project website and equivalent practical usability across the desktop workbench, headless CLI, scripts, and generated figures.

This statement is strictly factual: **we list only the measures currently implemented and tested in this repository, followed by what has not yet been evaluated or fixed.** We treat WCAG 2.2 Level AA as a target standard and **do not claim audited conformance**.

## What Is Implemented Today

### Desktop Application (`nyx`, `crates/app`)

- **Automated contrast verification (`crates/app/src/tokens.rs`, `docs/ux/tokens.json`, ADR 88):** Unit test `every_text_and_edge_pair_has_its_contrast` checks every Light and Dark colour-role pair at compile/test time:
  - Primary body text against page, card, raised, tint, chip, and canvas backgrounds: **≥ 7:1**
  - Secondary text (`muted`), links/accents, `on_accent`, `on_activity`, `activity_text`, `success`, and `danger` against their surfaces: **≥ 4.5:1** (`on_accent` uses dark ink `#1D1224` on dark pink `#D96AA4` at 5.62:1 because white text fails contrast there)
  - Default control borders (`CONTROL_EDGE`) against page and card surfaces: **≥ 3:1**
- **High Contrast mode (`crates/app/src/theme.rs`):** Enabling High Contrast switches control borders to `CONTROL_EDGE_HIGH` (**≥ 4.5:1** against page, card, and raised surfaces) and promotes divider lines to control borders.
- **Colour-vision deficiency (CVD) palettes & redundant cues (`crates/app/src/{tokens,regions,colormap,cvd}.rs`):**
  - **Tested 8-colour region palettes** for both dark and light viewports (`REGIONS_ON_DARK_CANVAS`, `REGIONS_ON_LIGHT_CANVAS`). Unit tests `any_two_regions_can_be_told_apart` and `region_palettes_reproduce_the_validator_numbers` verify pairwise perceptual distance under Machado, Oliveira & Fernandes (2009) protanopia and deuteranopia simulation at severity `1.0` (OKLab distance **≥ 6.0** across all pairs; measured worst pairs **6.7** dark and **8.8** light; normal vision **≥ 15.0**).
  - **Non-colour redundancy:** Colour is never the sole carrier of meaning. Every geometric region carries a high-contrast numeric chip and a legend entry; region slots 9–16 add a 1 px diagonal hatch pattern on 2D views (or neutral grey on 3D surfaces without hatching); slots 17 and above use neutral grey (`REGION_GREY`, **≥ 3:1** against canvas and **≥ 6.0** OKLab CVD distance from all eight hues) with numeric chips; absorbing layers (PML) share a dedicated lightness-graded grey hatched row. Status states (`success`, `danger`, `activity`) always pair colour with both a glyph and a word, and selected regions draw a 2 px text-colour outline alongside a highlighted legend row.
  - **Field colormaps (`crates/app/src/colormap.rs`):** `Viridis` is the default perceptually uniform colormap; **`Cividis (colour-vision safe)`** (Nunez, Anderton & Renslow, 2018) is built in alongside `Inferno`, `Cool-warm`, and `Gray`. `Turbo (rainbow)` explicitly labels itself in the UI as a rainbow map whose non-monotonic lightness can distort steps.
  - **Built-in CVD screenshot simulator (`crates/app/src/cvd.rs`):** Scripted UI captures support `cvd protan|deutan|tritan` using Machado, Oliveira & Fernandes (2009) matrices so contributors can inspect screenshots under simulated colour-vision differences. As noted in source documentation, simulation is an approximation and not a substitute for feedback from people with colour-vision differences.
- **Zoom, DPI scaling & keyboard shortcuts (`crates/app/src/{menu,app}.rs`, ADR 130):**
  - UI zoom shortcuts (`Ctrl+=`, `Ctrl+-`, `Ctrl+0`) and persistent scaling settings (`scale_mode`, `zoom`, `NYX_SCALE`).
  - Core workflow shortcuts listed in one shared action table (`menu::ACTIONS`) and exposed through the command palette (`Ctrl+K`): `F5` Compute, `Esc` Stop, `Ctrl+N` New workflow, `Ctrl+O` Open, `Ctrl+W` Close tab, `Ctrl+Shift+R` Script editor, and `Alt+1`–`Alt+6` workflow tabs.
- **Desktop toolkit accessibility tree:** `eframe 0.37` bundles `accesskit` for standard UI controls, though the desktop window has not yet been audited with screen readers (see Known Limitations).

### Headless CLI, Scripts & MCP Server (`nyx`, `nyx-script`, `nyx-mcp`)

- **Non-visual parity:** Every modelling, meshing, solve, convergence, validation, and analysis action maps onto the same **118 JSON-Schema commands** (`nyx api list`, `nyx api show <cmd> --json`). Users can drive simulations via `nyx --batch`, `nyx check --json`, `nyx run`, `nyx-setup status --json`, `nyx queue`, and `nyx-mcp` stdio tools with plain-text logs, JSON reports, and HDF5 outputs — without needing the GUI window.

### Project Website (`https://nyxart.org/`, `website/`)

- **Contrast tokens & themes:** `website/site-prep` generates `_tokens.scss` directly from `docs/ux/tokens.json`, paired with a persistent Light/Dark toggle (`aria-pressed`) and `@media (prefers-contrast: more)` / `@media (forced-colors: active)` styles (`website/sass/_a11y.scss`).
- **Structure, keyboard & motion:** Semantic HTML landmarks (`<header>`, `<nav>`, `<main id="main-content">`, `<footer>`, `<article>`), `lang="en"`, keyboard-focusable **Skip to main content** link, visible `:focus-visible` indicator, `scope="col"` on data table headers, `aria-live="polite"` result counters on live filters, `prefers-reduced-motion: reduce` support across CSS and JS (the hero slideshow starts paused when reduced motion is preferred and pauses on hover, focus, hidden tab, or explicit Pause), keyboard-operable slideshow and platform tabs, `tabindex="-1"` on decorative checkboxes in sidenotes, descriptive `alt` text on plates and logo, and zero-horizontal-overflow mobile reflow at 390×844.
- **Automated CI audit (`website/scripts/a11y-check.mjs`):** On pull requests and deployments affecting the website (`.github/workflows/pages.yml`), Chromium runs `axe-core` (WCAG 2.0, 2.1, and 2.2 A/AA rules) across all built routes in both Light and Dark themes, checks that `[aria-hidden="true"]` subtrees contain no focusable descendants, verifies KaTeX emits `<math>` MathML elements without errors, and checks mobile viewport width for horizontal overflow.

## Known Limitations & Ongoing Work

We keep this section candid so users and contributors can see where real gaps remain:

1. **No human screen-reader audit yet on `nyxart.org`:** While CI runs automated `axe-core` checks and verifies that KaTeX produces `<math>` MathML alongside visual rendering, automated scanners only catch a subset of barriers. Neither the website pages nor multi-row matrices and equations in the Engineering Notes have been walked through end-to-end with NVDA, VoiceOver, or JAWS.
2. **Desktop GUI screen-reader and viewport keyboard audit:** Although `eframe 0.37` integrates `accesskit` for standard widgets, `nyx` has not yet been tested end-to-end with NVDA, VoiceOver, or Orca. In addition, interactive pan, zoom, and field probing inside the custom-painted `wgpu` 2D/3D viewport are primarily pointer-driven today; the headless CLI, `.nys` scripts, and `nyx api` JSON commands serve as the keyboard and screen-reader alternative in the meantime.
3. **Exported static figures (`nyx-analysis`):** Mode galleries and 3D slice renders exported as PNG/SVG are visual media. Underlying eigenvalues, effective indices, quality factors, error budgets, and scalar integrals remain accessible in machine-readable JSON, solver text logs, and HDF5 files, and `Cividis` is provided as a colour-vision-safe colormap option.

## Reporting Barriers & How We Respond

If you encounter an accessibility barrier — on `nyxart.org`, in the desktop application, in exported plots/colormaps, in documentation, or in CLI output — please tell us:

- **Public issue (preferred when you are comfortable sharing publicly):** Open an issue with the [**Accessibility report**](https://github.com/p-j-r/nyx/issues/new?template=accessibility.yml) template (`accessibility` label).
- **Private email (if you prefer not to post assistive-technology setup or personal context publicly):** Email **Paul Joseph Robin** at [pauljr1363@outlook.com](mailto:pauljr1363@outlook.com) with the page URL or `nyx` component, what you tried to do, and what blocked it.

**Response expectations:** `nyx` is maintained on a **best-effort basis** with no fixed response SLA. That said, accessibility is a standing project responsibility that you can hold us accountable to: confirmed barriers are triaged alongside functional bugs, documented honestly until resolved, and never dismissed silently or marked fixed without verification.

## Contributor Notes

When changing UI widgets, palettes, plots, or website templates:

- Keep desktop colour roles inside `docs/ux/tokens.json` and `crates/app/src/tokens.rs` (`cargo test --release -p nyx --test colour_literals` and unit tests in `tokens.rs` enforce this).
- Never encode state or physics regions by colour alone; pair hues with shapes, hatches, numeric labels, or text.
- Run the website automated audit locally before submitting website changes: `node website/scripts/a11y-check.mjs website/public`.
- Use the accessibility verification item in [`.github/pull_request_template.md`](.github/pull_request_template.md).
