# `add_split`

**Split** · access `edit`: changes the project

Non-destructively partitions `target` along `tool`, keeping all resulting pieces separated by shared conformal interfaces. [build; dimensions [2, 3]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `name` | text | no |  | a name for the feature; default the kind and a number (`rect1`) |
| `target` | text or integer | yes |  | the feature to partition. the name of an earlier feature (or its id) |
| `tool` | text or integer | yes |  | the cutting curve, sheet, or solid feature. the name of an earlier feature (or its id) |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_split","args":{"target":"<target>","tool":"<tool>"}}
```
