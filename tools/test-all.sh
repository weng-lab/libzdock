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

# The ZDOCK differential test's C++ side must run on glibc 2.40 or older
# (rust/src/cscan.rs). On a newer glibc it runs through tools/legacy-glibc
# when Docker is there; without Docker (inside the test image) those two
# tests are skipped and say so, and CI's Rust job runs them on Ubuntu 24.04.
skip=""
glibc=$(getconf GNU_LIBC_VERSION | sed -n 's/^glibc 2\.\([0-9]*\).*/\1/p')
if [ -z "${LIBPDB_CXX_RUN:-}" ] && [ "${glibc:-0}" -gt 40 ]; then
    if docker info >/dev/null 2>&1; then
        LIBPDB_CXX_RUN="$PWD/../tools/legacy-glibc/run"
        export LIBPDB_CXX_RUN
    else
        echo "test-all: glibc 2.$glibc and no Docker: the ZDOCK differential test is skipped" >&2
        skip="--skip fixtures_agree_with_the_cxx_reader --skip mutated_files_agree_with_the_cxx_reader"
    fi
fi
# shellcheck disable=SC2086 # $skip is two words per test, or empty
cargo test --locked -- $skip
