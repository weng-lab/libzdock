// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! The C++ PDB suite (`test/pdb.cpp`) ported: lookups, filters, copies,
//! models, and the errors.

use libpdb::{Error, Pdb, RecordCoord};
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../test/data")
        .join(name)
}

const ATOM: &str =
    "ATOM      1  N   GLY A   1       1.000   2.000   3.000  1.00 10.00           N\n";

/// A PDB file that exists for one test.
struct TemporaryPdb(PathBuf);

impl TemporaryPdb {
    fn new(text: &str) -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let n = NEXT.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!("libpdb-test-{}-{n}.pdb", std::process::id()));
        std::fs::write(&path, text).unwrap();
        Self(path)
    }
}

impl Drop for TemporaryPdb {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

fn met_n() -> RecordCoord {
    RecordCoord {
        serial_num: 352,
        atom_name: "N".into(),
        res_name: "MET".into(),
        chain: 'b',
        res_num: 1,
    }
}

/// Invariant: serial and full-identity lookups find the same atom.
#[test]
fn atoms_are_found_by_identity() {
    let pdb = Pdb::read(data("2OOB/ligand.pdb")).unwrap();
    let by_serial = pdb.by_serial(352).unwrap();
    assert!(std::ptr::eq(pdb.by_coord(&met_n()).unwrap(), by_serial));
    assert_eq!(by_serial.as_atom().serial_num, 352);
}

/// Invariant: a lookup never returns an atom whose identity differs.
#[test]
fn absent_or_mismatched_identities_are_not_found() {
    let pdb = Pdb::read(data("2OOB/ligand.pdb")).unwrap();
    let wrong = RecordCoord {
        atom_name: "CA".into(),
        ..met_n()
    };
    assert!(matches!(pdb.by_serial(-1), Err(Error::AtomNotFound(_))));
    assert!(matches!(pdb.by_coord(&wrong), Err(Error::AtomNotFound(_))));
}

/// Invariant: a filter selects atoms and coordinates, never records.
#[test]
fn filters_select_atoms_but_keep_records() {
    let path = data("2OOB/ligand.pdb");
    let all = Pdb::read(&path).unwrap();
    let ca = Pdb::read_filtered(&path, |r| r.as_atom().name.trim() == "CA").unwrap();
    assert!(ca.atoms().len() < all.atoms().len());
    assert_eq!(ca.records().len(), all.records().len());
    assert_eq!(ca.matrix().len(), ca.atoms().len());
    assert!(ca.atoms().all(|a| a.as_atom().name.trim() == "CA"));
}

/// Invariant: a copy has the same values and shares no record with its
/// source, so changing one leaves the other.
#[test]
fn copies_share_nothing() {
    let original = Pdb::read(data("2OOB/ligand.pdb")).unwrap();
    let mut copied = original.clone();
    assert_eq!(copied, original);
    let x = original.atoms().next().unwrap().as_atom().xyz[0];
    let mut moved = copied.matrix().to_vec();
    moved[0][0] += 10.0;
    copied.set_matrix(&moved).unwrap();
    assert_eq!(original.atoms().next().unwrap().as_atom().xyz[0], x);
    assert_eq!(copied.atoms().next().unwrap().as_atom().xyz[0], x + 10.0);
    assert!(!std::ptr::eq(
        copied.atoms().next().unwrap(),
        original.atoms().next().unwrap()
    ));
}

/// Invariant: a copy keeps the filter's selection without filtering again,
/// and its atoms are its own records.
#[test]
fn copies_keep_the_selection() {
    let mut seen = 0;
    let original = Pdb::read_filtered(data("2OOB/ligand.pdb"), |_| {
        seen += 1;
        seen == 1
    })
    .unwrap();
    let copied = original.clone();
    assert_eq!(original.atoms().len(), 1);
    assert_eq!(copied.atoms().len(), 1);
    assert_eq!(copied.records().len(), original.records().len());
    let atom = copied.atoms().next().unwrap();
    assert!(copied.records().iter().any(|r| std::ptr::eq(r, atom)));
}

/// Invariant: a copy's model atoms are the copy's records, not the source's.
#[test]
fn copied_models_point_into_the_copy() {
    let original = Pdb::read(data("PDB/models.pdb")).unwrap();
    let copied = original.clone();
    assert_eq!(copied.nmodels(), original.nmodels());
    assert_eq!(copied.matrix(), original.matrix());
    let atom = copied.model_atoms(0).next().unwrap();
    assert!(copied.records().iter().any(|r| std::ptr::eq(r, atom)));
    assert!(!std::ptr::eq(atom, original.model_atoms(0).next().unwrap()));
}

/// Invariant: a missing file fails with the open error and its message.
#[test]
fn missing_files_fail_to_open() {
    let err = Pdb::read("/path/that/does/not/exist.pdb").unwrap_err();
    assert_eq!(
        err,
        Error::PdbOpen("Error opening PDB file '/path/that/does/not/exist.pdb'".into())
    );
}

/// Invariant: the matrix, centroid and updates address model 1, and the
/// other models keep their coordinates.
#[test]
fn models_expose_and_update_the_first() {
    let mut pdb = Pdb::read(data("PDB/models.pdb")).unwrap();
    assert_eq!(pdb.nmodels(), 2);
    assert_eq!(pdb.models()[0].model_num(), 1);
    assert_eq!(pdb.models()[1].model_num(), 2);
    assert_eq!(pdb.matrix().len(), 2);
    assert_eq!(pdb.matrix()[0][0], 1.0);
    assert_eq!(pdb.centroid(), Ok([2.5, 3.5, 4.5]));
    let updated: Vec<[f64; 3]> = pdb.matrix().iter().map(|c| c.map(|v| v + 5.0)).collect();
    assert_eq!(pdb.set_matrix(&updated).unwrap(), &updated[..]);
    assert_eq!(pdb.matrix(), &updated[..]);
    assert_eq!(pdb.models()[1].matrix()[0][0], 7.0);
    // the update reaches the records themselves
    let first = pdb.records().iter().find(|r| r.is_atom()).unwrap();
    assert_eq!(first.as_atom().xyz, [6.0, 7.0, 8.0]);
}

/// Invariant: a matrix of the wrong width and an append to a model that does
/// not exist both fail.
#[test]
fn invalid_matrix_and_model_operations_fail() {
    let mut pdb = Pdb::read(data("2OOB/ligand.pdb")).unwrap();
    let narrower = pdb.matrix()[1..].to_vec();
    assert!(matches!(pdb.set_matrix(&narrower), Err(Error::Invalid(_))));
    let atom = pdb.atoms().next().unwrap().clone();
    assert!(matches!(pdb.append(atom, 1), Err(Error::Invalid(_))));
}

/// Invariant: an empty structure has no centroid.
#[test]
fn empty_structures_have_no_centroid() {
    assert!(matches!(Pdb::new().centroid(), Err(Error::Invalid(_))));
}

/// Invariant: a MODEL number outside 0-99999 fails before anything is sized
/// by it.
#[test]
fn model_numbers_are_bounded() {
    for number in ["      -1", "99999999", "  100000", "-9999999"] {
        let file = TemporaryPdb::new(&format!("MODEL {number}\n{ATOM}ENDMDL\n"));
        let err = Pdb::read(&file.0).unwrap_err();
        assert!(
            err.to_string()
                .starts_with("Invalid MODEL number in PDB file"),
            "{number}: {err}"
        );
    }
}

/// Invariant: atoms, matrix and lookup agree when model numbering starts
/// late (the empty models before it hold no atoms).
#[test]
fn atoms_come_from_the_first_model_with_any() {
    let file = TemporaryPdb::new(&format!("MODEL        5\n{ATOM}ENDMDL\n"));
    let mut pdb = Pdb::read(&file.0).unwrap();
    assert_eq!(pdb.nmodels(), 5);
    assert_eq!(pdb.models()[0].model_num(), 0);
    assert_eq!(pdb.atoms().len(), 1);
    assert_eq!(pdb.matrix().len(), 1);
    assert!(std::ptr::eq(
        pdb.by_serial(1).unwrap(),
        pdb.atoms().next().unwrap()
    ));
    let moved: Vec<[f64; 3]> = pdb.matrix().iter().map(|c| c.map(|v| v + 1.0)).collect();
    pdb.set_matrix(&moved).unwrap();
    assert_eq!(pdb.atoms().next().unwrap().as_atom().xyz[2], 4.0);
}
