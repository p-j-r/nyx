# `set_output`

**Configure HDF5 persistence and workspace quota policy** · access `edit`: changes the project

Configures workspace persistence (`store_fields`: `"none" | "scalars" | "fields"`, optional component/domain/PML filters `store_field_names`, `store_field_domains`, `exclude_pml_fields`), rolling HDF5 retention (`keep_fields_last`, `keep_fields_best_k`), workspace disk quota (`max_workspace_gb`, `quota_policy`: `"downgrade" | "error"`), and verbose run logs (`verbose_log`). In-memory `SolveResult` and `save_fields` RAM behavior remain unaffected.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `exclude_pml_fields` | true or false | no |  | zero out PML regions when persisting HDF5 fields without mutating in-memory SolveResult; default false |
| `keep_fields_best_k` | null or object or list of 2 (any) | no |  | KPI-aware retention protecting top-K runs on a metric from field eviction; null disables |
| `keep_fields_last` | integer or null | no |  | retain blobs/<rid>.h5 for only the newest N runs across the workflow; null disables |
| `max_workspace_gb` | number or null | no |  | workspace disk cap in GB (10^9 bytes); null disables |
| `quota_policy` | text or null: `downgrade`, `error`, `null` | no |  | action when workspace usage >= max_workspace_gb: 'downgrade' (default) or 'error'; null resets to 'downgrade' |
| `store_field_domains` | list of text or null | no |  | persistence-only whitelist of domain names whose DOFs/cells are saved (excluded domains masked to 0 on disk); null persists all |
| `store_field_names` | list of text or null | no |  | persistence-only whitelist of field/component names (e.g. ["E", "u"]); null persists all |
| `store_fields` | text or null: `none`, `scalars`, `fields`, `null` | no |  | HDF5 persistence policy ('none', 'scalars', or 'fields'); null resets to context default |
| `verbose_log` | true or false | no |  | write blobs/<rid>.log on successful runs as well as failures; default false |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"set_output","args":{}}
```
