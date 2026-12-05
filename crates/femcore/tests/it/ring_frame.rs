// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The optical ring modes in the wafer frame: with the time convention e^{j omega t} of the rest of the library, exp(-i m theta) with m > 0
//! carries power along +theta, i.e. +y (and m < 0 along -y). The elastic ring tests (frame of the model axes, frozen frequencies, torsion,
//! the sign of theta, the average about the ring axis) moved to `nyx-sms/tests/ring_frame.rs` with the solid kernel.
#[allow(unused_imports)]
use crate::common;
