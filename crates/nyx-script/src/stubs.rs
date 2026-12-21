// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The type stub of the `nyx` module (S4): `Engine::catalog()` written as Python declarations. Monty type-checks a script against it before the
//! script runs, so a misspelled command, a misspelled or missing argument fails in milliseconds with the line named, and an editor that reads the
//! same text (`nyx api stubs` writes it as `nyx.pyi`) offers the commands and their documentation while the script is written.
//!
//! Only names and required-ness are checked, not value types: the catalog's schemas say `number` for a field that also takes an expression
//! text (`"w/2"`), and a static check that refused a script the engine accepts would be worse than none. Values are `Any`; the engine checks them.

use nyx_engine::commands::CommandDesc;
use nyx_engine::Engine;
use serde_json::Value;
use std::collections::BTreeMap;
use std::sync::{Mutex, OnceLock};

const KEYWORDS: &[&str] = &[
    "False", "None", "True", "and", "as", "assert", "async", "await", "break", "class", "continue",
    "def", "del", "elif", "else", "except", "finally", "for", "from", "global", "if", "import",
    "in", "is", "lambda", "nonlocal", "not", "or", "pass", "raise", "return", "try", "while",
    "with", "yield",
];

/// One docstring line must not break the triple quotes or the indentation.
fn doc_line(s: &str) -> String {
    s.replace("\"\"\"", "'''")
        .replace('\\', "\\\\")
        .replace(['\n', '\r'], " ")
}

struct ParamLayout<'a> {
    required: Vec<&'a str>,
    optional: Vec<&'a str>,
    docs: Vec<String>,
    open: bool,
}

fn param_layout(c: &CommandDesc) -> ParamLayout<'_> {
    let props = c.schema.get("properties").and_then(Value::as_object);
    let required_list: Vec<&str> = c
        .schema
        .get("required")
        .and_then(Value::as_array)
        .map(|r| r.iter().filter_map(Value::as_str).collect())
        .unwrap_or_default();
    // a name that is a Python keyword cannot be written as `name=value`: the script uses `nyx.call("command", **{"from": 1})` and the stub accepts it
    let mut open = c
        .schema
        .get("additionalProperties")
        .and_then(Value::as_bool)
        .unwrap_or(false);
    let mut prop_entries: Vec<(&String, &Value)> = props.into_iter().flatten().collect();
    prop_entries.sort_by_key(|(k, _)| k.as_str());
    let mut required = Vec::new();
    let mut optional = Vec::new();
    let mut docs = Vec::new();
    for (key, def) in prop_entries {
        let d = def.get("description").and_then(Value::as_str).unwrap_or("");
        docs.push(format!("{key}: {}", doc_line(d)));
        if KEYWORDS.contains(&key.as_str())
            || !key.chars().all(|ch| ch.is_alphanumeric() || ch == '_')
        {
            open = true;
        } else if required_list.contains(&key.as_str()) {
            required.push(key.as_str());
        } else {
            optional.push(key.as_str());
        }
    }
    ParamLayout {
        required,
        optional,
        docs,
        open,
    }
}

/// Compact single-line Python signature for inline error recovery hints (`usage: nyx.<cmd>(...)`).
pub fn compact_signature(c: &CommandDesc) -> String {
    let layout = param_layout(c);
    let mut params: Vec<String> = layout.required.iter().map(|k| (*k).to_string()).collect();
    params.extend(layout.optional.iter().map(|k| format!("{k}=...")));
    match (params.is_empty(), layout.open) {
        (true, false) => format!("nyx.{}()", c.name),
        (true, true) => format!("nyx.{}(**kwargs)", c.name),
        (false, false) => format!("nyx.{}(*, {})", c.name, params.join(", ")),
        (false, true) => format!("nyx.{}(*, {}, **kwargs)", c.name, params.join(", ")),
    }
}

/// Derives a script-only figure wrapper descriptor (`geometry_figure` or `mesh_figure`) from `figure`'s catalog entry, keeping `physics` optional.
pub(crate) fn figure_alias_desc(
    figure: &CommandDesc,
    name: &str,
    default_source: &str,
) -> CommandDesc {
    let mut c = figure.clone();
    c.name = name.to_string();
    c.title = format!(
        "Draw pre-solve {default_source} view (defaults to source=\"{default_source}\", kind=\"quad\"; physics is optional)"
    );
    if let Some(obj) = c.schema.as_object_mut() {
        obj.insert("required".to_string(), Value::Array(Vec::new()));
    }
    c
}

/// Descriptor for the script-only `nyx.transaction()` context manager.
pub(crate) fn transaction_alias_desc() -> CommandDesc {
    CommandDesc {
        name: "transaction".to_string(),
        title: "Open an atomic transaction (`with nyx.transaction():`)".to_string(),
        description: "Snapshots project, mesh, results, and check state on entry and restores them on exception unless disarmed by a pollable solve/mesh or disk export.".to_string(),
        access: nyx_engine::Access::Edit,
        schema: serde_json::json!({
            "type": "object",
            "properties": {},
            "additionalProperties": false
        }),
    }
}

fn method(c: &CommandDesc) -> String {
    let layout = param_layout(c);
    let mut params: Vec<String> = layout
        .required
        .iter()
        .map(|key| format!("{key}: Any"))
        .collect();
    // required first, then the optional ones (a keyword-only parameter may follow another without a default, but keeping the order is clearer)
    params.extend(
        layout
            .optional
            .iter()
            .map(|key| format!("{key}: Any = ...")),
    );
    // `*` must be followed by a named parameter, so a command with none takes `**more` alone
    let sig = match (params.is_empty(), layout.open) {
        (true, false) => String::new(),
        (true, true) => ", **more: Any".to_string(),
        (false, false) => format!(", *, {}", params.join(", ")),
        (false, true) => format!(", *, {}, **more: Any", params.join(", ")),
    };
    let mut s = format!("    def {}(self{sig}) -> Any:\n", c.name);
    let title = doc_line(&c.title);
    s.push_str(if title.starts_with('"') {
        "        \"\"\" "
    } else {
        "        \"\"\""
    });
    s.push_str(&title);
    // the command's own description is what an agent that writes a script reads: when to use it, what it returns, what it refuses
    if !c.description.is_empty() {
        s.push_str(&format!("\n\n        {}", doc_line(&c.description)));
    }
    for d in layout.docs {
        s.push_str(&format!("\n\n        {d}"));
    }
    if s.ends_with('"') {
        s.push(' ');
    }
    s.push_str("\"\"\"\n        ...\n");
    s
}

/// One command as a script sees it: its Python signature and its full documentation (what `api command=...` answers). `None` for a name that is
/// not a command.
pub fn command_stub(engine: &Engine, name: &str) -> Option<String> {
    engine.catalog().iter().find(|c| c.name == name).map(method)
}

/// Every command with its title, one per line.
pub fn command_list(engine: &Engine) -> String {
    engine
        .catalog()
        .iter()
        .map(|c| format!("{:22} {}", c.name, c.title))
        .collect::<Vec<_>>()
        .join("\n")
}

/// The stub of `nyx` for the commands of `engine`: a class with one method per command and the global `nyx` of that class.
/// Cached per compiled physics registry since `Engine::catalog()` schemas are static for a build.
pub fn nyx_pyi(engine: &Engine) -> String {
    static CACHE: OnceLock<Mutex<BTreeMap<Vec<String>, String>>> = OnceLock::new();
    let key: Vec<String> = engine
        .registry()
        .ids()
        .into_iter()
        .map(str::to_string)
        .collect();
    let cache = CACHE.get_or_init(|| Mutex::new(BTreeMap::new()));
    if let Some(cached) = cache.lock().unwrap_or_else(|e| e.into_inner()).get(&key) {
        return cached.clone();
    }
    let mut s = String::from("# nyx.pyi -- generated from Engine::catalog(); do not edit. `nyx` is the object every nyx script has: one method per engine command.\nfrom typing import Any\n\n");
    // the commands that wait for a job also exist as futures: `await asyncio.gather(nyx.aio.solve_run(...), nyx.aio.solve_run(...))`
    s.push_str("class _NyxAio:\n    \"\"\"The commands that wait for a job, as futures. The engine runs one heavy job at a time, so this overlaps waiting with other work and lets a script post-process each result as it arrives; it does not make solves faster.\"\"\"\n");
    for c in engine
        .catalog()
        .into_iter()
        .filter(|c| crate::kernel::POLLABLE.contains(&c.name.as_str()))
    {
        s.push_str(&method(&c).replacen("    def ", "    async def ", 1));
    }
    s.push_str("\nclass _NyxTxn:\n    \"\"\"Context manager for rollback-safe engine transactions (`with nyx.transaction():`).\"\"\"\n    def __enter__(self) -> _NyxTxn: ...\n    def __exit__(self, exc_type: Any, exc_val: Any, exc_tb: Any) -> bool: ...\n\n");
    s.push_str("class _NyxSpecial:\n    \"\"\"Fast special mathematical functions (`nyx.special`) accepting scalar `float` or sequence `list[float]` inputs.\"\"\"\n");
    s.push_str("    def sph_jn(self, n: int, x: Any) -> Any:\n        \"\"\"Spherical Bessel function of the first kind j_n(x) (scalar or list).\"\"\"\n        ...\n");
    s.push_str("    def sph_yn(self, n: int, x: Any) -> Any:\n        \"\"\"Spherical Bessel function of the second kind y_n(x) (scalar or list, x != 0).\"\"\"\n        ...\n");
    s.push_str("    def sph_jn_all(self, n_max: int, x: Any) -> list[Any]:\n        \"\"\"Spherical Bessel functions [j_0(x), ..., j_{n_max}(x)].\"\"\"\n        ...\n");
    s.push_str("    def sph_yn_all(self, n_max: int, x: Any) -> list[Any]:\n        \"\"\"Spherical Bessel functions [y_0(x), ..., y_{n_max}(x)] (x != 0).\"\"\"\n        ...\n");
    s.push_str("    def bessel_j(self, n: int, x: Any) -> Any:\n        \"\"\"Cylindrical Bessel function of the first kind J_n(x) (integer n >= 0, scalar or list).\"\"\"\n        ...\n");
    s.push_str("    def bessel_y(self, n: int, x: Any) -> Any:\n        \"\"\"Cylindrical Neumann function Y_n(x) (integer n >= 0, x > 0, scalar or list).\"\"\"\n        ...\n\n");
    s.push_str("class _Nyx:\n    aio: _NyxAio\n    special: _NyxSpecial\n");
    s.push_str("    def call(self, name: str, args: dict[str, Any] = ..., /, **kwargs: Any) -> Any:\n        \"\"\"Any command by name, with its arguments as keywords or as one dict.\"\"\"\n        ...\n");
    let catalog = engine.catalog();
    let fig_desc = catalog.iter().find(|c| c.name == "figure");
    for c in &catalog {
        s.push_str(&method(c));
    }
    if let Some(fig) = fig_desc {
        s.push_str(&method(&figure_alias_desc(
            fig,
            "geometry_figure",
            "geometry",
        )));
        s.push_str(&method(&figure_alias_desc(fig, "mesh_figure", "mesh")));
    }
    s.push_str("    def transaction(self) -> _NyxTxn:\n        \"\"\"Open an atomic transaction (`with nyx.transaction():`). Rolls back project/mesh/results/checks on exception unless auto-committed/disarmed by starting a pollable solve/mesh or disk export.\"\"\"\n        ...\n");
    s.push_str("\nnyx: _Nyx\nparams: dict[str, Any]  # the values given to the script (script_run params); a script reads params.get(\"w\", 500e-9)\n");
    s.push_str(&crate::trace::stub());
    cache
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .insert(key, s.clone());
    s
}

/// Type stub (`__init__.pyi`) for the external CPython [`nyx.Session`] RPC client (`nyx api stubs --client`).
/// Shares [`Engine::catalog()`] method signatures without Monty-only globals (`nyx.aio`, `params`, or traced DSL helpers).
pub fn nyx_client_pyi(engine: &Engine) -> String {
    static CLIENT_CACHE: OnceLock<Mutex<BTreeMap<Vec<String>, String>>> = OnceLock::new();
    let key: Vec<String> = engine
        .registry()
        .ids()
        .into_iter()
        .map(str::to_string)
        .collect();
    let cache = CLIENT_CACHE.get_or_init(|| Mutex::new(BTreeMap::new()));
    if let Some(cached) = cache.lock().unwrap_or_else(|e| e.into_inner()).get(&key) {
        return cached.clone();
    }
    let mut s = String::from(concat!(
        "# SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial\n",
        "# Copyright (C) 2026 p-j-r\n",
        "# __init__.pyi -- generated from Engine::catalog(); do not edit (`nyx api stubs --client`).\n",
        "from __future__ import annotations\n\n",
        "import contextlib\n",
        "import os\n",
        "from collections.abc import Iterator, Mapping, Sequence\n",
        "from dataclasses import dataclass\n",
        "from pathlib import Path\n",
        "from typing import Any\n\n",
        "__version__: str\n\n",
        "class NyxError(Exception):\n",
        "    message: str\n",
        "    code: int | None\n",
        "    data: Any\n",
        "    stderr_tail: str\n",
        "    def __init__(self, message: str, *, code: int | None = ..., data: Any = ..., stderr_tail: str = ...) -> None: ...\n\n",
        "class NyxNotFoundError(NyxError): ...\n",
        "class NyxProtocolMismatchError(NyxError): ...\n\n",
        "class NyxCommandError(NyxError):\n",
        "    cmd: str | None\n",
        "    def __init__(self, message: str, *, cmd: str | None = ..., code: int | None = ..., data: Any = ..., stderr_tail: str = ...) -> None: ...\n\n",
        "class NyxCancelledError(NyxError): ...\n\n",
        "class NyxProcessCrashedError(NyxError):\n",
        "    returncode: int | None\n",
        "    def __init__(self, message: str, *, returncode: int | None = ..., stderr_tail: str = ...) -> None: ...\n\n",
        "def find_nyx_binary(executable: str | os.PathLike[str] | None = ...) -> tuple[list[str], Path]: ...\n\n",
        "@dataclass\n",
        "class SliceGrid:\n",
        "    values: Any\n",
        "    u_coords: list[float]\n",
        "    v_coords: list[float]\n",
        "    origin: list[float]\n",
        "    u: list[float]\n",
        "    v: list[float]\n",
        "    complex: bool\n",
        "    shape: tuple[int, ...]\n",
        "    inside_count: int\n",
        "    total_points: int\n",
        "    stale: bool\n",
        "    age_s: float | None\n",
        "    validated: Any\n",
        "    physics: list[str]\n",
        "    meta: dict[str, Any]\n",
        "    @property\n",
        "    def extent(self) -> list[float]: ...\n\n",
        "class Session:\n",
        "    server_info: dict[str, Any]\n",
        "    executable: Path\n",
        "    def __init__(\n",
        "        self,\n",
        "        executable: str | os.PathLike[str] | None = ...,\n",
        "        *,\n",
        "        workspace: str | os.PathLike[str] | None = ...,\n",
        "        workflow: str | None = ...,\n",
        "        store: bool = ...,\n",
        "        sandbox: str | os.PathLike[str] | None = ...,\n",
        "        isolate: bool = ...,\n",
        "        owner: str = ...,\n",
        "        ephemeral: bool = ...,\n",
        "        timeout: float | None = ...,\n",
        "        cancel_timeout: float = ...,\n",
        "    ) -> None: ...\n",
        "    @property\n",
        "    def stderr_tail(self) -> str: ...\n",
        "    def __enter__(self) -> Session: ...\n",
        "    def __exit__(self, *exc: Any) -> None: ...\n",
        "    def close(self) -> None: ...\n",
        "    def shutdown(self) -> Any: ...\n",
        "    def ping(self) -> dict[str, Any]: ...\n",
        "    def commands(self) -> list[dict[str, Any]]: ...\n",
        "    def catalog(self) -> list[dict[str, Any]]: ...\n",
        "    def call(self, cmd: str, args: Mapping[str, Any] | None = ..., /, **kwargs: Any) -> Any:\n",
        "        \"\"\"Invoke any nyx engine command by name.\"\"\"\n",
        "        ...\n",
        "    def batch(self, calls: Sequence[tuple[str, Mapping[str, Any] | None]]) -> list[Any]: ...\n",
        "    def slice_grid_array(\n",
        "        self,\n",
        "        expr: Any,\n",
        "        *,\n",
        "        nx: int = ...,\n",
        "        ny: int = ...,\n",
        "        bounds: Any = ...,\n",
        "        origin: Any = ...,\n",
        "        u: Any = ...,\n",
        "        v: Any = ...,\n",
        "        plane: str | None = ...,\n",
        "        offset: float | None = ...,\n",
        "        physics: str | None = ...,\n",
        "        solution: int = ...,\n",
        "        wavelength: float | None = ...,\n",
        "    ) -> SliceGrid: ...\n",
        "    def field_array(\n",
        "        self,\n",
        "        physics: str,\n",
        "        field: str,\n",
        "        *,\n",
        "        solution: int = ...,\n",
        "        cell: bool | None = ...,\n",
        "    ) -> tuple[Any, dict[str, Any]]: ...\n",
        "    def mesh_points(self, *, physics: str | None = ...) -> tuple[Any, dict[str, Any]]: ...\n",
        "    @contextlib.contextmanager\n",
        "    def ephemeral_loop(self) -> Iterator[Session]: ...\n",
        "    @contextlib.contextmanager\n",
        "    def store_fields_policy(self, policy: str | None) -> Iterator[Session]: ...\n",
        "    def open_or_create_workflow(\n",
        "        self,\n",
        "        title: str,\n",
        "        *,\n",
        "        workspace: str | os.PathLike[str] | None = ...,\n",
        "    ) -> Any: ...\n",
        "    def export_nys(self, path: str | os.PathLike[str] | None = ...) -> str: ...\n",
        "    def open_h5(self, path: str | os.PathLike[str]) -> Any: ...\n",
    ));
    for c in engine.catalog() {
        s.push_str(&method(&c));
    }
    s.push_str(concat!(
        "\ndef connect(\n",
        "    executable: str | os.PathLike[str] | None = ...,\n",
        "    *,\n",
        "    workspace: str | os.PathLike[str] | None = ...,\n",
        "    workflow: str | None = ...,\n",
        "    store: bool = ...,\n",
        "    sandbox: str | os.PathLike[str] | None = ...,\n",
        "    isolate: bool = ...,\n",
        "    owner: str = ...,\n",
        "    ephemeral: bool = ...,\n",
        "    timeout: float | None = ...,\n",
        "    cancel_timeout: float = ...,\n",
        ") -> Session: ...\n",
    ));
    cache
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .insert(key, s.clone());
    s
}
