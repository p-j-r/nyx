// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Consolidated integration tests for `nyx-install`.

mod e2e_smoke;
mod hermetic_tx;
mod license_audit;
mod update;
#[cfg(windows)]
mod windows_integration;
