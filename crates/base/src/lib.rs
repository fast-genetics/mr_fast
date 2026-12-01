// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! What every part of the port shares: values as R holds them (with its missing value), the
//! text form in which the answer key stores a result, tab-separated tables, and the harness
//! that runs the bundled answer key (`tests/golden`).
pub mod f80;
pub mod golden;
pub mod table;
pub mod value;
pub use table::Table;
pub use value::{hex, is_na, Frame, Outcome, Value, NA_REAL};
