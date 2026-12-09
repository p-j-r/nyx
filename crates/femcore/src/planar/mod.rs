// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Analytical planar (2D triangle) boundary-element, M-layer Green's function, and mesh-free
//! planar model extraction kernels.

pub mod model;
pub mod stack;
pub mod wilton;

pub use model::{
    BoxWallPanel, LayerPropInput, PlanarBuildError, PlanarModel, PlanarModelOptions, RwgEdge,
    TriPanel,
};
pub use stack::{
    DielectricLayer, ImageSeriesFastPath, LayeredStack, SpectralImpedances,
    StaticGreenComplexParts, StaticGreenParts, StaticGreenTable,
};
