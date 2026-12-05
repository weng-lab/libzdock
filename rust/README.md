<!--
Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
SPDX-License-Identifier: BSD-2-Clause
-->

# libpdb (Rust)

Rust port of the modernized PDB record layer — the C++17
[`zdock::pdb::Record`](../include/Record.hpp) class — as an independent,
Cargo-managed crate. It implements the February 1992 Brookhaven PDB format,
the PDBRUN 5/6 USER scene records, and the zlab `ZDATOM` mark_sur extension,
with record text byte-for-byte identical to the C++ class it ports.

Status: **scaffold (R0)** — the record API lands phase by phase; see
[`docs/libpdb-rust-port-plan.md`](../docs/libpdb-rust-port-plan.md) for the
plan, the pinned semantics, and the phase gates. The C++ test suite in
[`test/record.cpp`](../test/record.cpp) is the executable specification.

## Building and testing

```bash
cargo test
cargo clippy -- -D warnings
cargo fmt --check
```

`cargo test` includes a differential fuzz test (`tests/differential.rs`): it
compiles the C++ parser (`$CXX` or `c++`) and compares both on mutated record
lines.

```bash
LIBPDB_FUZZ_SEED=7 LIBPDB_FUZZ_LINES=1000000 cargo test --release --test differential
```

The crate is development-only for now: it is not wired into the GNU make
build, CI, or any release flow (mirroring `python/` as an independent
uv-managed project).
