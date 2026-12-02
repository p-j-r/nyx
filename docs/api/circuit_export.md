# `circuit_export`

**Export quantized circuit results** · access `expensive`: starts a mesh build or a solve, or writes files

Writes full quantized circuit report, spectrum table, and effective Hamiltonian to JSON or CSV.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `format` | text: `json`, `csv` | no |  | export format (inferred from path extension if omitted) |
| `handle` | text | yes |  | handle returned by circuit_quantize |
| `path` | text | yes |  | output path (.json or .csv) |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"circuit_export","args":{"handle":"<handle>","path":"<path>"}}
```
