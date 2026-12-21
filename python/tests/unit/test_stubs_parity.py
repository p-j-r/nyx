# SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
# Copyright (C) 2026 p-j-r
from __future__ import annotations

import ast
from pathlib import Path
import sys
import unittest

SRC_DIR = Path(__file__).resolve().parents[2] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import nyx  # noqa: E402


class TestStubsParity(unittest.TestCase):
    def test_stub_covers_all_exports_and_session_methods(self) -> None:
        client_path = SRC_DIR / "nyx" / "_client.py"
        stub_path = SRC_DIR / "nyx" / "__init__.pyi"
        client_tree = ast.parse(client_path.read_text(encoding="utf-8"))
        stub_tree = ast.parse(stub_path.read_text(encoding="utf-8"))

        stub_top_names: set[str] = set()
        stub_session_names: set[str] = set()
        for node in stub_tree.body:
            if isinstance(node, (ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)):
                stub_top_names.add(node.name)
                if isinstance(node, ast.ClassDef) and node.name == "Session":
                    for item in node.body:
                        if isinstance(item, (ast.FunctionDef, ast.AsyncFunctionDef)):
                            stub_session_names.add(item.name)
            elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
                stub_top_names.add(node.target.id)

        for name in nyx.__all__:
            self.assertIn(name, stub_top_names, f"missing __all__ export {name!r} in __init__.pyi")

        client_session_names: set[str] = set()
        for node in client_tree.body:
            if isinstance(node, ast.ClassDef) and node.name == "Session":
                for item in node.body:
                    if isinstance(item, (ast.FunctionDef, ast.AsyncFunctionDef)):
                        if not item.name.startswith("_") or item.name in ("__init__", "__enter__", "__exit__"):
                            client_session_names.add(item.name)

        missing = sorted(client_session_names - stub_session_names)
        self.assertEqual(missing, [], f"Session methods missing from __init__.pyi: {missing}")


if __name__ == "__main__":
    unittest.main()
