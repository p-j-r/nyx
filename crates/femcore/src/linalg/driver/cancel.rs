use crate::linalg::linop::LinearOperator;
use crate::linalg::scalar::Scalar;
use crate::progress;
use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};

/// Panic payload that carries a cancel out of the library's loops (the operator trait has no way to return an error).
pub(super) struct CancelUnwind;

/// The shift-and-invert operator with a cancel check and an optional projection around it.
pub(super) struct Guarded<'a, T: Scalar, O: LinearOperator<T>> {
    pub(super) inner: O,
    pub(super) project: Option<super::eigs::Projector<'a, T>>,
    pub(super) _t: std::marker::PhantomData<T>,
}

impl<T: Scalar, O: LinearOperator<T>> Guarded<'_, T, O> {
    fn finish(&self, y: &mut [T], nrhs: usize) {
        let Some(p) = self.project else { return };
        let n = self.inner.dim();
        for c in 0..nrhs {
            let mut col = y[c * n..(c + 1) * n].to_vec();
            p(&mut col);
            y[c * n..(c + 1) * n].copy_from_slice(&col);
        }
    }
}

impl<T: Scalar, O: LinearOperator<T>> LinearOperator<T> for Guarded<'_, T, O> {
    fn dim(&self) -> usize {
        self.inner.dim()
    }
    fn apply(&self, x: &[T], y: &mut [T]) {
        self.apply_block(x, y, 1)
    }
    fn apply_block(&self, x: &[T], y: &mut [T], nrhs: usize) {
        if progress::check().is_err() {
            resume_unwind(Box::new(CancelUnwind));
        }
        self.inner.apply_block(x, y, nrhs);
        self.finish(y, nrhs);
    }
    fn apply_block_with_bx(&self, x: &[T], bx: &[T], y: &mut [T], nrhs: usize) {
        if progress::check().is_err() {
            resume_unwind(Box::new(CancelUnwind));
        }
        self.inner.apply_block_with_bx(x, bx, y, nrhs);
        self.finish(y, nrhs);
    }
    fn try_apply_block(&self, x: &[T], y: &mut [T], nrhs: usize) -> Result<(), String> {
        if progress::check().is_err() {
            return Err(progress::CANCELLED.into());
        }
        self.inner.try_apply_block(x, y, nrhs)?;
        self.finish(y, nrhs);
        Ok(())
    }
    fn try_apply_block_with_bx(
        &self,
        x: &[T],
        bx: &[T],
        y: &mut [T],
        nrhs: usize,
    ) -> Result<(), String> {
        if progress::check().is_err() {
            return Err(progress::CANCELLED.into());
        }
        self.inner.try_apply_block_with_bx(x, bx, y, nrhs)?;
        self.finish(y, nrhs);
        Ok(())
    }
}

/// Call inside an operator or preconditioner application: leaves the library's loop with a cancel when the job was cancelled.
pub fn cancel_point() {
    if progress::check().is_err() {
        resume_unwind(Box::new(CancelUnwind));
    }
}

/// Runs a library solve, turning a cancel raised by [`cancel_point`] or a [`SolverUnwind`](crate::linalg::direct::SolverUnwind)
/// raised inside an operator/preconditioner into `Err(...)`.
pub fn catching_cancel<R>(f: impl FnOnce() -> R) -> Result<R, String> {
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(r) => Ok(r),
        Err(payload) if payload.is::<CancelUnwind>() => Err(progress::CANCELLED.into()),
        Err(payload) => match payload.downcast::<crate::linalg::direct::SolverUnwind>() {
            Ok(su) => match su.0 {
                crate::linalg::direct::SolverError::Cancelled => Err(progress::CANCELLED.into()),
                other => Err(format!("linear solver failed: {other}")),
            },
            Err(payload) => resume_unwind(payload),
        },
    }
}
