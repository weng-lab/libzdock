// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! Typed PDB record parsing and formatting.
//!
//! Rust port of the C++17 `zdock::pdb::Record` layer (`include/Record.hpp`,
//! `src/record/`): the February 1992 Brookhaven PDB format, the PDBRUN 5/6
//! USER scene annotation records, and the zlab ZDATOM mark_sur extension,
//! reproducing the C++ class's record text byte-for-byte.
//!
//! See `docs/libpdbpp-rewrite-plan.md` (the C++ specification and work log)
//! and `docs/libpdb-rust-port-plan.md` (this port's plan and work log).
//!
//! The crate is a scaffold at R0: the record API lands phase by phase, with
//! the C++ test suite in `test/record.cpp` as the executable specification.
