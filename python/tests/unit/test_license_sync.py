# SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
# Copyright (C) 2026 p-j-r
from __future__ import annotations

from pathlib import Path
import unittest


class TestLicenseSync(unittest.TestCase):
    def test_python_license_and_notice_match_repo_root(self) -> None:
        python_dir = Path(__file__).resolve().parents[2]
        repo_root = python_dir.parent
        for name in ("LICENSE", "NOTICE"):
            root_file = repo_root / name
            pkg_file = python_dir / name
            self.assertTrue(pkg_file.is_file(), f"missing {pkg_file}")
            self.assertEqual(
                pkg_file.read_bytes(),
                root_file.read_bytes(),
                f"python/{name} drifted from repo-root {name}",
            )


if __name__ == "__main__":
    unittest.main()
