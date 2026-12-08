// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! `geom`: a lean CSG-over-B-rep geometry kernel for the nyx FEM stack.
pub mod arrange;
pub mod bvh;
pub mod cad3;
pub mod complex;
pub mod curve;
pub mod curve3;
pub mod diff;
pub mod dllp;
pub mod error;
pub mod eval;
pub mod expr;
pub mod gds;
pub mod labels;
pub mod lint;
pub mod math;
pub mod model;
pub mod planar;
pub mod plc3;
pub mod poly_batch;
pub mod predicates;
pub mod prim;
pub mod print;
pub mod query;
pub mod scene;
pub mod select;
pub mod sim;
pub mod ssi_tier1;
pub mod stack;
pub mod step_export;
pub mod surface3;
pub mod sweep_loft;
pub mod tess;
pub mod topo3;
pub mod velocity;
pub use error::{GeomError, GeomResult};
pub use model::{Microstrip, SteppedAirbridge};
