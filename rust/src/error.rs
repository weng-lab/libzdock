// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! Errors of the PDB and ZDOCK layers: one variant per C++ exception class
//! in `src/common/Exception.hpp`, each displaying that class's `what()` text.

use std::fmt;

/// An error of the PDB or ZDOCK layer.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Error {
    /// `zdock::Exception`: an invalid operation or input.
    Invalid(String),
    /// `zdock::AtomNotFoundException`
    AtomNotFound(String),
    /// `zdock::PDBOpenException`: the PDB file could not be opened.
    PdbOpen(String),
    /// `zdock::ZDOCKInvalidFormat`: the (M-)ZDOCK file did not parse.
    ZdockInvalidFormat(String),
    /// `zdock::ZDOCKUnsupported`: an accessor of the other format.
    ZdockUnsupported(String),
    /// `zdock::ConstraintException`: a constraints file did not read.
    Constraint(String),
    /// `zdock::PathException`: a path that does not resolve.
    Path(String),
}

impl Error {
    /// `PDBOpenException(fn)`
    pub(crate) fn pdb_open(file: &str) -> Self {
        Error::PdbOpen(format!("Error opening PDB file '{file}'"))
    }

    /// `ZDOCKInvalidFormat(fn, msg)`
    pub(crate) fn zdock_format(file: &str, msg: &str) -> Self {
        let detail = if msg.is_empty() {
            String::new()
        } else {
            format!(": {msg}")
        };
        Error::ZdockInvalidFormat(format!("Error opening ZDOCK file '{file}'{detail}"))
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (Error::Invalid(m)
        | Error::AtomNotFound(m)
        | Error::PdbOpen(m)
        | Error::ZdockInvalidFormat(m)
        | Error::ZdockUnsupported(m)
        | Error::Constraint(m)
        | Error::Path(m)) = self;
        f.write_str(m)
    }
}

impl std::error::Error for Error {}
