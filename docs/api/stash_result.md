# `stash_result`

**Stash a solved result under a name** · access `edit`: changes the project

Saves an in-memory snapshot of the latest solved result (and its problem spec) for `physics` under `name` so subsequent solves can overwrite `physics` (for example with another azimuthal order, wavevector, or backward effective-index target). Field reductions (`integrate`, `field_op`, `field`, `probe`, `line_cut`, `slice_grid`, `extremum`) can reference stashed slots via backtick-quoted targets `` `slot:field` `` / `` `slot:sol:field` `` (or `material("slot:eps_r")` / `{"physics": slot, "field": ...}` handles), and `analyse` can pair stashed slots across `optomechanics`, `saw`, `chi2_overlap`, `eo_vpi`, and `nrps`.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `name` | text | yes |  | slot name (1..64 ASCII alphanumeric, '_', or '-') |
| `physics` | text: `dfs`, `ems`, `sms` | yes |  | the three-letter code of the physics |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"stash_result","args":{"name":"<name>","physics":"dfs"}}
```
