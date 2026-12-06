# `driven_sparams`

**Read driven port S-parameters and power** · access `read`: reads the project or the results

Returns structured complex S-parameters (`ports` as a list of verbatim port names preserving commas such as `top:(0,0)TE`, `freqs_hz`, `z0_ohm`, `s_matrix` as `[re, im]` pairs, `s21_db`) together with per-port/channel power (`channel_power`) and summed logical-port power `reflectance` and `transmittance` for the selected incident `port` (index or verbatim name, default 0).

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `physics` | text: `dfs`, `ems`, `sms` | no |  | the three-letter code of the physics |
| `port` | text or integer | no |  | optional incident port name (preserved verbatim, including commas such as 'top:(0,0)TE') or 0-based port index; default 0 |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"driven_sparams","args":{}}
```
