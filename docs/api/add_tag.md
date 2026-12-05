# `add_tag`

**Tag** · access `edit`: changes the project

Gives a selection a name (a boundary group) to refer to later. [naming; dimensions [2, 3]]

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `feature_name` | text | no |  | optional name for the Tag feature in the feature list; default `tag1`, `tag2`, ... |
| `name` | text | no |  | the tag. the boundary group tag name delivered to Op::Tag (or pass `tag`) |
| `sel` | text | yes |  | what to tag. selector text, e.g. `outer & plane(x = 0)` |
| `tag` | text | no |  | alias for `name`: the boundary group tag name |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"add_tag","args":{"sel":"<sel>"}}
```
