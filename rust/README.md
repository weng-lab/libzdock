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

Beyond the record layer it ports the PDB file wrapper (`Pdb`, from
`zdock::PDB`) and the (M-)ZDOCK output reader (`Zdock`, from
`zdock::ZDOCK`), with the same values bit for bit: the C library
conversions and Eigen's summation order are reproduced, not approximated.
The docking transforms (`LigandTransform`, `MultimerTransform`, from
`zdock::TransformLigand` / `TransformMultimer`) use nalgebra and match the
C++ classes to within rounding (below 1e-12 on protein coordinates) rather
than bit for bit. `Constraints` reads constraint files as `zdock::Constraints`
does, `std::regex` backtracking and `stoi`/`stod` range errors included.

Status: **record layer complete (R0–R7); `Pdb`, `Zdock` (P1), the
transforms (P2), the constraints (P3) and the seven tools (P4) ported** — see
[`docs/libpdb-rust-port-plan.md`](../docs/libpdb-rust-port-plan.md) for the
plan, the pinned semantics, and the phase gates. The C++ test suite in
[`test/record.cpp`](../test/record.cpp) is the executable specification.

## The tools

`cargo build --release` builds the seven command-line tools as the C++
build names them: `zdsplit`, `zdunsplit`, `centroids`, `createlig`,
`createmultimer`, `constraints` and `pruning` (in `target/release/`). They
take the same options and write the same output; `tests/tools.rs` checks
them against the C++ tools (it builds those with GNU make in a scratch
directory, so it needs `make`, a C++ compiler and the submodules). On
production data, the `tools` stage of `tools/parity/run_all.sh` runs both
on every job output in `/zdockdata/output`: on 2026-12-05 all 293,773
commands on 41,531 jobs were identical.

## Building and testing

```bash
cargo test
cargo clippy -- -D warnings
cargo fmt --check
```

`cargo test` includes differential fuzz tests: `tests/differential.rs`
compiles the C++ record parser (`$CXX` or `c++`) and compares both on mutated
record lines; `tests/differential_zdock.rs` and `tests/differential_pdb.rs`
do the same for the ZDOCK reader and the PDB wrapper on mutated files, and
`tests/differential_transform.rs` compares the transforms within a tolerance
on every fixture prediction (the PDB and transform ones need the Eigen
submodule, `contrib/eigen`).

The ZDOCK reader parses with `sscanf`, and the port reads numbers as the
glibc the C++ library was written against did (Ubuntu 14.04's 2.19, read the
same through 2.40). glibc 2.41, 2.42 and 2.43 each changed how `%lf` reads
some malformed numbers (`nan(1)`, `1e`, `0x1p`, `0x.`; `src/cscan.rs` has
the table), so on a host with glibc 2.41 or newer `differential_zdock` runs
its C++ side on glibc 2.39 in a container, and refuses to run without it:

```bash
LIBPDB_CXX_RUN="$PWD/../tools/legacy-glibc/run" cargo test --test differential_zdock
```

`tools/test-all.sh` does this by itself on such a host when Docker is
there; without Docker (inside the test image, Ubuntu 26.04) it skips the two
differential ZDOCK tests and says so, and CI's Rust job runs them on Ubuntu
24.04.

```bash
LIBPDB_FUZZ_SEED=7 LIBPDB_FUZZ_LINES=1000000 cargo test --release --test differential
LIBPDB_FUZZ_SEED=7 LIBPDB_ZDOCK_FILES=200000 cargo test --release --test differential_zdock
LIBPDB_FUZZ_SEED=7 LIBPDB_PDB_FILES=50000 cargo test --release --test differential_pdb
```

The crate is development-only for now: it is not wired into the GNU make
build, CI, or any release flow (mirroring `python/` as an independent
uv-managed project).
