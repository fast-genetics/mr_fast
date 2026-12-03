// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! MR-PRESSO: `MRPRESSO::mr_presso` (MR-PRESSO: R/mr_presso.R) and TwoSampleMR's wrapper
//! `run_mr_presso` (TwoSampleMR: R/other_formats.R).
pub mod fast;
pub mod presso;
pub mod stream;
pub mod wrapper;
pub use fast::{mr_presso_fast, mr_presso_fast_fixes};
pub use presso::{mr_presso, mr_presso_fixes};
pub use stream::Stream;
pub use wrapper::{run_mr_presso, run_mr_presso_fast, run_mr_presso_fast_fixes, run_mr_presso_fixes};
