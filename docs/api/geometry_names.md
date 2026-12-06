# `geometry_names`

**Evaluate the geometry and list its names** · access `read`: reads the project or the results

Evaluates the model and returns the region names (with label, kind, area/volume `measure`, and per-region `bbox` `{ min, max }`), boundary names, groups, and overall bounding box a problem can use. Instant; it reports a geometry that does not evaluate.

## Arguments

None.

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"geometry_names","args":{}}
```
