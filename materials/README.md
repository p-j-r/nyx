# Material Library (`materials/*.toml`)

This folder holds the shipped, provenance-checked material files loaded by `nyx`. Each `.toml` file defines one material identified by its filename stem (case-insensitively).

## Adding your own manual `.toml` materials

**Do not put personal materials directly in an installed `materials/` directory** (updates may overwrite it). Instead, place your `<name>.toml` files in your **user materials folder**:

- **Windows / macOS:** `Documents/nyx/materials/` (or `$NYX_WORKSPACE/materials`)
- **Linux:** `~/Documents/nyx/materials/` (or `$NYX_WORKSPACE/materials`)

You can also set the `NYX_MATERIALS` environment variable to one or more directories (`;` separated on Windows, `:` on Unix). Both `NYX_MATERIALS` and the user folder **overlay** this bundled library — all shipped materials stay available, and your files can extend them:

```toml
format = 2
extends = "silicon"
source = "Measured in-house, 2026"

[optical]
model = "constant"
n = 3.48
```

In the GUI **Materials** tab, the custom folder path is shown at the top alongside a **Reload** button, or you can paste raw TOML under **Download or import material** (`toml` format).

See [docs/MATERIALS.md](../docs/MATERIALS.md) for the full format reference (`format = 2`, units, tensors, temperature curves, and `extends` rules).
