#!/bin/sh
# Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
# SPDX-License-Identifier: BSD-2-Clause

# Every test suite and check, as the test image runs them (see Dockerfile).
set -eu
cd "$(dirname "$0")/.."

make cpp-test
make python-test
make python-check
cd rust
cargo fmt --check
cargo clippy --locked --all-targets -- -D warnings
cargo test --locked
