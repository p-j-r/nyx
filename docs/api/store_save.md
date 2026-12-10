# `store_save`

**Save into a workspace** · access `expensive`: starts a mesh build or a solve, or writes files

Binds the project to a workflow folder (`<workspace>/workflows/<slug>`, created or reused when `workflow` is given) or stores a new version of it. Later solves are recorded in `runs.jsonl`.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `workflow` | text | no |  | optional workflow title/slug to reuse or create inside the workspace |
| `workspace` | text | no |  | workspace folder, needed the first time |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"store_save","args":{}}
```
