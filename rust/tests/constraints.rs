// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! The C++ constraints suite (`test/constraints.cpp`) ported.

use libpdb::{Constraint, ConstraintType, Constraints, Error};
use std::path::PathBuf;

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../test/data/Constraints")
        .join(name)
}

/// Invariant: a record keeps both atom identities, the distance and the
/// type (MAX by default), and writes back tab-separated.
#[test]
fn records_parse_and_format() {
    let min = Constraint::parse(b"13 OE2 GLU A 5 101 OD1 ASP b 12 7.3 MIN").unwrap();
    let max = Constraint::parse(b"14 CA ALA B 6 102 N GLY c 13 8.5").unwrap();
    let r = &min.rec_coord;
    assert_eq!(
        (
            r.serial_num,
            r.atom_name.as_str(),
            r.res_name.as_str(),
            r.chain,
            r.res_num
        ),
        (13, "OE2", "GLU", 'A', 5)
    );
    let l = &min.lig_coord;
    assert_eq!(
        (
            l.serial_num,
            l.atom_name.as_str(),
            l.res_name.as_str(),
            l.chain,
            l.res_num
        ),
        (101, "OD1", "ASP", 'b', 12)
    );
    assert_eq!(min.distance, 7.3);
    assert_eq!(min.constraint_type, ConstraintType::Min);
    assert_eq!(max.constraint_type, ConstraintType::Max);
    assert_eq!(
        min.text(),
        "13\tOE2\tGLU\tA\t5\t101\tOD1\tASP\tb\t12\t7.3\tMIN"
    );
}

/// Invariant: a file yields one constraint per line, in order.
#[test]
fn valid_files_load() {
    let c = Constraints::read(data("valid.constraints")).unwrap();
    assert_eq!(c.constraints().len(), 2);
    assert_eq!(c.constraints()[0].constraint_type, ConstraintType::Min);
    assert_eq!(c.constraints()[1].constraint_type, ConstraintType::Max);
    assert_eq!(c.constraints()[1].distance, 8.5);
}

/// Invariant: a malformed file fails whole and names its one-based line;
/// a missing one fails to resolve.
#[test]
fn malformed_and_missing_files_fail() {
    let err = Constraints::read(data("invalid.constraints")).unwrap_err();
    assert_eq!(
        err,
        Error::Constraint("Error reading constraints (line: 2)".into())
    );
    assert!(matches!(
        Constraints::read(data("missing.constraints")),
        Err(Error::Path(_))
    ));
}

/// Invariant: a line outside the grammar is a format error.
#[test]
fn malformed_records_are_rejected() {
    let err = Constraint::parse(b"not a constraint").unwrap_err();
    assert_eq!(err.to_string(), "Constraint format error");
}

/// Invariant: CRLF endings and negative residue numbers are accepted.
#[test]
fn crlf_and_negative_residue_numbers_parse() {
    let c = Constraint::parse(b"13 CA GLU A -5 101 CA ASP b -12 7.3 MIN\r").unwrap();
    assert_eq!((c.rec_coord.res_num, c.lig_coord.res_num), (-5, -12));
    assert_eq!(c.constraint_type, ConstraintType::Min);
}
