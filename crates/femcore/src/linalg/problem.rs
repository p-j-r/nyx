//! Shared symmetry classification of eigenproblem pencils `(A, B)`.

/// Structure of the pencil `(A, B)`, which selects the projected problem and inner product.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Symmetry {
    /// `A` Hermitian (real symmetric for real scalars) and `B` Hermitian positive definite (or
    /// absent), the shift real: the shifted operator is self-adjoint in the `B` inner product.
    Hermitian,
    /// Anything else, including complex-symmetric PML problems (needs a complex scalar).
    General,
}
