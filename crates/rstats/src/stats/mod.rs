// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! R's statistics routines as R 4.3.3 computes them on the pinned platform: summaries
//! (`summary`), variances and covariances (`cov`), ordering, medians and quantiles (`order`),
//! least squares (`lm`), kernel density estimates (`density`, with `fft` and `approx`), and
//! `optim` (`optim`). Each module names the files of R it follows.
pub mod approx;
pub mod cov;
pub mod density;
pub mod fft;
pub mod lm;
pub mod optim;
pub mod order;
pub mod summary;

//pub use approx::approx;
pub use cov::{cor, cor_matrix, cov, cov_matrix, sd, var, Use};
//pub use density::{bw_nrd0, density, Bandwidth, Density};
pub use lm::{lm, lm_fit, lm_wfit, predict_lm, summary_lm, Lm, Predict, Qr, SummaryLm};
//pub use optim::{optim_nelder_mead, optimhess, Optim, OptimControl};
pub use order::{iqr, mad, median, order, quantile7, sort};
pub use summary::{col_means, col_sums, cumsum, max, mean, mean_na_rm, min, range, row_means, row_sums, sum, weighted_mean, which_max, which_min};

/// A value together with the warnings R gave while computing it, in their order.
#[derive(Clone, Debug, PartialEq)]
pub struct Warned<T> {
    pub value: T,
    pub warnings: Vec<String>,
}
impl<T> Warned<T> {
    pub fn quiet(value: T) -> Warned<T> { Warned { value, warnings: Vec::new() } }
}
