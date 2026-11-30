# Product Feedback & Yakforms Setup Guide (`docs/FEEDBACK_FORM.md`)

`nyx` uses a zero-telemetry, two-tier feedback flow rooted at `https://nyxart.org/feedback/` (`website/content/feedback/_index.md`, `website/templates/feedback.html`, and `website/static/js/nyx-hub.js`).

Every installed `v0.3.0+` desktop application (**Help → Send Feedback…**) opens `https://nyxart.org/feedback/#mood=...&area=...&note=...&ctx=...`. Because the handoff uses an RFC 3986 `#` URL fragment:

1. **Zero server-log leakage:** The `#` fragment is parsed exclusively in the user's browser (`window.location.hash`) and is never sent in the HTTP request to `nyxart.org`.
2. **No rebuild needed for installed apps:** Connecting or updating your Yakforms form in `website/config.toml` automatically updates the live `/feedback/` destination for every installed `v0.3.0` desktop binary.

---

## 1. Creating the Form on Yakforms (Framaforms)

1. Sign in to [Yakforms](https://yakforms.org/) (or your self-hosted Yakforms / Drupal Webform instance) and create a new form titled **`nyx Product Feedback`**.
2. Add the following **6 fields** using the exact **Form key** (`machine_name`) column below so query-string pre-filling (`?mood=...&area=...&notes=...&goal=...&friction=...&context=...`) works automatically:

| # | Field Label | Yakforms Component Type | Form Key (`machine_name`) | Required | Options / Configuration |
|---|-------------|-------------------------|---------------------------|----------|-------------------------|
| 1 | **Overall experience (Mood)** | Select options (Radio / Dropdown) | `mood` | No | `smooth\|Smooth`<br>`small_friction\|Small friction`<br>`confusing\|Confusing`<br>`slow\|Slow`<br>`bug\|Bug`<br>`idea\|Idea` |
| 2 | **Workflow areas** | Select options (Checkboxes, multiple) | `area` | No | `geometry\|Geometry`<br>`materials\|Materials`<br>`meshing\|Meshing`<br>`physics_solver\|Physics & Solver`<br>`script_editor\|Script editor`<br>`results_plots\|Results & Plots`<br>`install_mcp\|Install / AI MCP` |
| 3 | **What were you trying to accomplish?** | Textarea | `goal` | No | 3 rows |
| 4 | **Where did you hesitate, retry, or expect something different?** | Textarea | `friction` | No | 4 rows |
| 5 | **Quick note or formatted feedback Markdown** | Textarea (or Textfield) | `notes` | No | Allows pasting the full Markdown packet copied by the **"Copy feedback & open Yakforms"** button |
| 6 | **Context Snapshot (optional)** | Textarea | `context` | No | Non-sensitive `nyx` version, OS/arch, active tab, solver/mesh summary |

3. In Yakforms **Form settings → Advanced settings** (if embedding via `<iframe>`), ensure framing is permitted for `https://nyxart.org`, or leave the direct **"Copy feedback & open Yakforms →"** button as the primary one-click path.

---

## 2. Connecting Yakforms in `website/config.toml`

Open `website/config.toml` and set `feedback_form_url` under `[extra]`:

```toml
[extra]
# Paste your published Yakforms URL to activate the Yakforms CTA and lazy-loaded iframe on /feedback/
feedback_form_url = "https://yakforms.org/form/nyx-feedback"
```

Then rebuild and deploy the website:

```sh
zola --root website check
zola --root website build
```

### How `/feedback/` Behaves in Each Mode

- **When `feedback_form_url` is set (`"https://yakforms.org/form/..."`):**
  - Renders a primary **"Copy feedback & open Yakforms →"** button that copies the formatted Markdown packet to the clipboard and opens `feedback_form_url` with `?mood=...&area=...&notes=...&goal=...&friction=...&context=...` appended.
  - Renders a direct link to the Yakforms form and a responsive, lazy-loaded `<iframe loading="lazy" title="nyx feedback form (Yakforms)">` embed.
  - Retains the **"Copy formatted feedback"**, **"Open pre-filled GitHub Issue"** (`.github/ISSUE_TEMPLATE/feedback.yml`), and **"Private / accessibility barrier reporting"** (`/accessibility/`) options alongside Yakforms.
- **When `feedback_form_url = ""` (default):**
  - Renders **"Copy formatted feedback"** as the primary button, paired with **"Open pre-filled GitHub Issue"** (`.github/ISSUE_TEMPLATE/feedback.yml`) and **"Private / accessibility barrier reporting"** (`/accessibility/`).
