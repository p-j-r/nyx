# `stash_result`

**Stash a solved result under a name** · access `edit`: changes the project

Saves an in-memory snapshot of the latest solved result (and its problem spec) for `physics` under `name` so subsequent solves can overwrite `physics` (for example with another azimuthal order, wavevector, or backward effective-index target) and `analyse("optomechanics", ...)` can pair them via `optical_slot`, `stokes_slot`, or `mechanical_slot`.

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
