// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The error type of the crate: plain-language messages that name the features involved. Converts into `String` because the
//! femcore APIs use `Result<_, String>`.

use std::fmt;

/// Structured category of a [`GeomError`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GeomErrorKind {
    Validation,
    ToleranceOrGraze,
    UnsupportedOp,
    BadSelector,
    IoOrParse,
    TopologyCheck,
    Unknown,
}

#[derive(Clone, Debug, PartialEq)]
pub struct GeomError(pub String);

pub type GeomResult<T> = Result<T, GeomError>;

impl GeomError {
    /// Deterministically classifies this error into a structured [`GeomErrorKind`].
    pub fn kind(&self) -> GeomErrorKind {
        let s = self.0.as_str();
        if s.starts_with("self-check failed")
            || s.starts_with("topology check failed")
            || s.starts_with("internal error:")
            || s.contains("non-manifold")
            || s.contains("is not closed")
            || s.contains("disagrees with its")
            || s.contains("same region on both sides")
            || s.contains("revisited an edge")
            || s.contains("loop changes region")
            || s.contains("boundary of dropped region")
        {
            return GeomErrorKind::TopologyCheck;
        }
        if s.contains("in selector")
            || s.contains("selector")
            || s.contains("selects 3D edges")
            || s.contains("selects 3D faces")
            || s.contains("selects vertices")
            || s.contains("boundary pins in 3D")
            || s.contains("only boundary facets can be pinned")
            || s.contains("matches nothing")
            || s.contains("needs arguments in parentheses")
            || s.contains("missing ')'")
            || s.contains("expected an axis")
            || s.contains("expected a vector")
            || s.contains("vector needs three components")
            || s.contains("cannot combine ")
        {
            return GeomErrorKind::BadSelector;
        }
        if s.contains("graze")
            || s.contains("grazing")
            || s.contains("nearly coincident")
            || s.contains("almost tangent")
            || s.contains("within the tolerance")
            || s.contains("move them apart")
            || s.contains("move it by more than")
            || s.contains("tolerance")
            || s.contains("collapsed under")
            || s.contains("collapsed to degenerate")
            || s.contains("too close")
        {
            return GeomErrorKind::ToleranceOrGraze;
        }
        if s.contains("not implemented")
            || s.contains("not supported")
            || s.contains("unsupported")
            || s.contains("cannot be revolved")
            || s.contains("cannot contain curved")
            || s.contains("must share a sweep axis")
            || s.contains("only disjoint bodies")
            || s.contains("no prismatic host")
            || s.contains("must lie clear of every other face")
        {
            return GeomErrorKind::UnsupportedOp;
        }
        if s.contains("GDSII")
            || s.contains("import_gds")
            || s.contains("max_file_bytes")
            || s.contains("max_records")
            || s.contains("max_depth")
            || s.contains("max_instances")
            || s.contains("max_polygons")
            || s.contains("max_decompose_vertices")
            || s.contains("truncated")
            || s.contains("parse")
        {
            return GeomErrorKind::IoOrParse;
        }
        if s.contains("must be")
            || s.contains("zero or negative")
            || s.contains("unknown feature")
            || s.contains("unknown parameter")
            || s.contains("not a finite number")
            || s.contains("non-finite")
            || s.contains("duplicate")
            || s.contains("already defined")
            || s.contains("invalid")
            || s.contains("is a 2D profile")
            || s.contains("is a 3D solid")
            || s.contains("has no extent")
            || s.contains("needs 3 or more")
            || s.contains("conflicting")
            || s.contains("touches or exceeds")
            || s.contains("closes the profile")
            || s.contains("pinned to")
            || s.contains("nested more than")
            || s.contains("no region")
            || s.contains("cannot ")
            || s.contains("negative ")
            || s.contains("empty")
        {
            return GeomErrorKind::Validation;
        }
        GeomErrorKind::Unknown
    }
}

impl fmt::Display for GeomError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for GeomError {}

impl From<GeomError> for String {
    fn from(e: GeomError) -> String {
        e.0
    }
}

impl From<String> for GeomError {
    fn from(s: String) -> GeomError {
        GeomError(s)
    }
}

impl From<&str> for GeomError {
    fn from(s: &str) -> GeomError {
        GeomError(s.to_string())
    }
}

/// `err!("...", args)` builds an `Err(GeomError)`.
#[macro_export]
macro_rules! err {
    ($($t:tt)*) => { Err($crate::error::GeomError(format!($($t)*))) };
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn classifies_all_error_kinds_deterministically() {
        assert_eq!(GeomError("self-check failed: edge is non-manifold".into()).kind(), GeomErrorKind::TopologyCheck);
        assert_eq!(
            GeomError("pin 'e' selects 3D edges ([0]), not 3D faces; boundary pins in 3D must select faces".into())
                .kind(),
            GeomErrorKind::BadSelector
        );
        assert_eq!(
            GeomError("the z levels differ close to but not within the tolerance 1e-9 m".into()).kind(),
            GeomErrorKind::ToleranceOrGraze
        );
        assert_eq!(
            GeomError("prismatic solids of one model must share a sweep axis".into()).kind(),
            GeomErrorKind::UnsupportedOp
        );
        assert_eq!(GeomError("GDSII stream is missing HEADER record".into()).kind(), GeomErrorKind::IoOrParse);
        assert_eq!(GeomError("Rect 'r' has zero or negative width or height".into()).kind(), GeomErrorKind::Validation);
        assert_eq!(GeomError("something completely unexpected".into()).kind(), GeomErrorKind::Unknown);
    }
}
