# `macromodel_export`

**Export passive SPICE/Verilog-A macromodel** · access `expensive`: starts a mesh build or a solve, or writes files

Fits a passive causal rational scattering macromodel via Relaxed Vector Fitting (e^{+j*omega*t}) with Hamiltonian passivity certification and KYP/Youla factorization on a solved CircuitRom or DrivenPortData result, and writes a SPICE3 `.subckt` and/or Verilog-A `.va` netlist.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `enforce_passivity` | true or false | no |  | enforce global Hamiltonian passivity sigma_max(S) <= 1 + 1e-9 and KYP certification (default true) |
| `enforce_reciprocal` | true or false | no |  | enforce reciprocal symmetry S = S^T (auto-detected from S when omitted) |
| `format` | text: `spice`, `verilog_a`, `both` | no |  | netlist format (inferred from .va extension if omitted, else spice; 'both' writes SPICE and sibling .va) |
| `model_name` | text | no |  | subcircuit or Verilog-A module name (default nyx_macromodel) |
| `network_params` | object | no |  | optional network analysis parameters forwarded to network evaluation (e.g. freqs_hz, terminations_ohm) |
| `order` | integer | no |  | target Vector Fitting pole order (automatically bounded by frequency sample count, default 8) |
| `path` | text | yes |  | output path (.sp/.cir for SPICE3 subcircuit or .va for Verilog-A; with format='both', writes <path> and sibling .va) |
| `physics` | text: `dfs`, `ems`, `sms` | no |  | the three-letter code of the physics |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"macromodel_export","args":{"path":"<path>"}}
```
