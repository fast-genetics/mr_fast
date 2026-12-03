#!/bin/bash
# Build bin/mr_fast. Needs a Rust toolchain (https://rustup.rs) and network access for the one
# dependency, the shared library fast_core, which Cargo fetches at the tag in Cargo.toml.
# CARGO can point at cargo.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
CARGO=${CARGO:-cargo}
cd "$HERE"
"$CARGO" build --release --locked
mkdir -p bin
# copy, then rename: a binary that is running somewhere keeps working
cp "${CARGO_TARGET_DIR:-target}/release/mr_fast" bin/mr_fast.new
mv -f bin/mr_fast.new bin/mr_fast
bin/mr_fast selftest
