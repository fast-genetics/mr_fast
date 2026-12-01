// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! R's linear algebra as the pinned platform computes it: the matrix type (column-major, as
//! R stores a matrix), `t`, `diag` (R: src/library/base/R/diag.R, src/main/array.c), and the
//! modules with the reference BLAS loops, the LAPACK routines behind `solve`, and R's own
//! wrappers (`%*%`, `crossprod`, `solve`, `eigen` of a 1 x 1 matrix).
// The loops are written as the Fortran and C originals write them (indices, comparisons that
// are false for a NaN, the order of every operation), which is not the style clippy prefers.
#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::manual_clamp, clippy::neg_cmp_op_on_partial_ord,
         clippy::assign_op_pattern, clippy::manual_memcpy, clippy::manual_range_contains, clippy::needless_late_init,
         clippy::excessive_precision, clippy::nonminimal_bool, clippy::collapsible_else_if, clippy::type_complexity,
         clippy::manual_div_ceil, clippy::manual_contains)]
pub mod blas;
pub mod lapack;
pub mod solve;
pub use solve::{crossprod, eigen_symmetric_1x1, matprod, solve, solve_inverse, Eigen};

/// A matrix of doubles stored by columns: element (i, j) is `data[i + j * nrow]`.
#[derive(Clone, Debug, PartialEq)]
pub struct Matrix {
    pub nrow: usize,
    pub ncol: usize,
    pub data: Vec<f64>,
}

impl Matrix {
    /// `matrix(data, nrow, ncol)`: the data fill the columns one after the other.
    pub fn new(nrow: usize, ncol: usize, data: Vec<f64>) -> Matrix {
        assert_eq!(data.len(), nrow * ncol, "Matrix::new: data length is not nrow x ncol");
        Matrix { nrow, ncol, data }
    }
    pub fn zeros(nrow: usize, ncol: usize) -> Matrix { Matrix { nrow, ncol, data: vec![0.0; nrow * ncol] } }
    /// `cbind` of columns of equal length.
    pub fn from_cols(cols: &[&[f64]]) -> Matrix {
        let nrow = cols.first().map(|c| c.len()).unwrap_or(0);
        let mut data = Vec::with_capacity(nrow * cols.len());
        for c in cols { assert_eq!(c.len(), nrow, "Matrix::from_cols: columns of unequal length"); data.extend_from_slice(c); }
        Matrix { nrow, ncol: cols.len(), data }
    }
    /// A vector as a one-column matrix (how `%*%` treats a vector on the right).
    pub fn col_vector(x: &[f64]) -> Matrix { Matrix { nrow: x.len(), ncol: 1, data: x.to_vec() } }
    /// A vector as a one-row matrix (how `%*%` treats a vector on the left, and `t(x)`).
    pub fn row_vector(x: &[f64]) -> Matrix { Matrix { nrow: 1, ncol: x.len(), data: x.to_vec() } }
    #[inline] pub fn get(&self, i: usize, j: usize) -> f64 { self.data[i + j * self.nrow] }
    #[inline] pub fn set(&mut self, i: usize, j: usize, v: f64) { self.data[i + j * self.nrow] = v; }
    pub fn col(&self, j: usize) -> &[f64] { &self.data[j * self.nrow..(j + 1) * self.nrow] }
    pub fn col_mut(&mut self, j: usize) -> &mut [f64] { let n = self.nrow; &mut self.data[j * n..(j + 1) * n] }
    pub fn row(&self, i: usize) -> Vec<f64> { (0..self.ncol).map(|j| self.get(i, j)).collect() }
    /// `t(x)`.
    pub fn t(&self) -> Matrix {
        let mut out = Matrix::zeros(self.ncol, self.nrow);
        for j in 0..self.ncol { for i in 0..self.nrow { out.data[j + i * self.ncol] = self.data[i + j * self.nrow]; } }
        out
    }
    /// `diag(x)` of a matrix: its diagonal, of length min(nrow, ncol).
    pub fn diag(&self) -> Vec<f64> { (0..self.nrow.min(self.ncol)).map(|i| self.get(i, i)).collect() }
    /// `diag(n)`: the identity.
    pub fn identity(n: usize) -> Matrix { Matrix::from_diag(&vec![1.0; n]) }
    /// `diag(x)` of a vector of length at least 2 (and `diag(x, length(x))` of any vector): the
    /// square matrix with `x` on the diagonal and zeros elsewhere. Note that R's `diag(x)` of
    /// one number is the identity of that size, which is `Matrix::identity`.
    pub fn from_diag(x: &[f64]) -> Matrix {
        let n = x.len();
        let mut out = Matrix::zeros(n, n);
        for i in 0..n { out.data[i + i * n] = x[i]; }
        out
    }
}
