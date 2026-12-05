# SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
# Copyright (C) 2026 p-j-r
"""Pure-Python RPC client for the nyx finite-element simulation engine."""

from ._client import (
    NyxCancelledError,
    NyxCommandError,
    NyxError,
    NyxNotFoundError,
    NyxProcessCrashedError,
    NyxProtocolMismatchError,
    Session,
    SliceGrid,
    __all__ as _client_all,
    __version__,
    connect,
    find_nyx_binary,
)

__all__ = list(_client_all)
