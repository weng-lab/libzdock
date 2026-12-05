// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! The C++ ZDOCK suite (`test/zdock.cpp`, `test/zdock_errors.cpp`) ported:
//! the same fixtures, values and failures.

// the expected angles are the fixtures' six-decimal text, not constants
#![allow(clippy::approx_constant)]

use libpdb::{Error, Zdock};
use std::path::PathBuf;

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../test/data/ZDOCK")
        .join(name)
}

fn read(name: &str) -> Zdock {
    Zdock::read(data(name)).unwrap()
}

/// Invariant: M-ZDOCK output keeps its metadata, structure and predictions,
/// and the ZDOCK-only accessors refuse it.
#[test]
fn mzdock_output_parses() {
    let z = read("mzdock.out");
    assert!(z.is_mzdock() && !z.is_zdock() && !z.is_switched());
    assert!(matches!(z.receptor(), Err(Error::ZdockUnsupported(_))));
    assert!(matches!(z.ligand(), Err(Error::ZdockUnsupported(_))));
    assert_eq!(z.npredictions(), 1500);
    assert_eq!(z.symmetry(), Ok(24));
    assert_eq!(z.boxsize(), 81);
    assert_eq!(z.spacing(), 1.2);
    let s = z.structure().unwrap();
    assert_eq!(s.filename, b"/tmp/structure.pdb");
    assert_eq!(s.translation, [12.348, 1.190, 16.040]);
    assert_eq!(s.rotation, [2.380392, 2.500101, 0.0]);
    let p = z.predictions()[10];
    assert_eq!(
        (p.translation, p.rotation, p.score),
        ([3, 6, 0], [2.410160, 1.065020, 0.0], 18.06)
    );
    let p = z.predictions()[200];
    assert_eq!(
        (p.translation, p.rotation, p.score),
        ([4, 5, 0], [2.649080, 0.822633, 0.0], 14.14)
    );
}

/// Invariant: old-style output (four header lines) is version 0 with a fixed,
/// unrotated receptor, and the M-ZDOCK-only accessors refuse it.
#[test]
fn old_style_zdock_output_parses() {
    let z = read("2MTA.zd.out");
    assert!(z.is_zdock() && z.is_fixed() && !z.is_switched());
    assert!(z.structure().is_err() && z.symmetry().is_err());
    assert_eq!(
        (z.npredictions(), z.boxsize(), z.spacing(), z.version()),
        (54000, 128, 1.2, 0)
    );
    let r = z.receptor().unwrap();
    assert_eq!(r.filename, b"2MTA_r_u.pdb");
    assert_eq!(
        (r.rotation, r.translation),
        ([0.0; 3], [24.214, 2.719, 19.743])
    );
    let l = z.ligand().unwrap();
    assert_eq!(l.filename, b"2MTA_l_u.pdb");
    assert_eq!(
        (l.rotation, l.translation),
        ([-2.161817, 2.994959, 0.315678], [5.128, 30.543, 21.422])
    );
    let p = z.predictions()[10];
    assert_eq!(
        (p.translation, p.rotation, p.score),
        ([12, 105, 122], [-1.675516, 1.515235, 1.068565], 1182.094)
    );
    let p = z.predictions()[200];
    assert_eq!(
        (p.translation, p.rotation, p.score),
        ([122, 125, 97], [-2.722714, 0.977824, 0.441928], 1052.015)
    );
}

/// Invariant: new-style output (five header lines) is version 1 and reads
/// the receptor and ligand lines in file order when not switched.
#[test]
fn new_style_zdock_output_parses() {
    let z = read("6GWC.zd.out");
    assert!(z.is_zdock() && !z.is_fixed() && !z.is_switched());
    assert_eq!(
        (z.npredictions(), z.boxsize(), z.spacing(), z.version()),
        (2000, 144, 1.2, 1)
    );
    let r = z.receptor().unwrap();
    assert_eq!(r.filename, b"/tmp/tmpx09xwv");
    assert_eq!(
        (r.rotation, r.translation),
        ([-3.141593, 2.153910, -1.714959], [22.977, -55.978, -37.418])
    );
    let l = z.ligand().unwrap();
    assert_eq!(l.filename, b"/tmp/tmpL7uaFH");
    assert_eq!(
        (l.rotation, l.translation),
        ([2.380392, 2.500101, -0.120466], [9.821, 3.935, 2.207])
    );
    let p = z.predictions()[80];
    assert_eq!(
        (p.translation, p.rotation, p.score),
        ([132, 129, 7], [-0.523599, 2.343981, -1.040456], 1061.583)
    );
    let p = z.predictions()[933];
    assert_eq!(
        (p.translation, p.rotation, p.score),
        ([21, 13, 17], [0.0, 1.569311, -3.003978], 855.715)
    );
}

/// Invariant: switched new-style output reads the ligand line before the
/// receptor line.
#[test]
fn switched_zdock_output_parses() {
    let z = read("4EEW.zd.out");
    assert!(z.is_switched());
    assert_eq!((z.npredictions(), z.boxsize(), z.version()), (2000, 128, 1));
    let r = z.receptor().unwrap();
    assert_eq!(r.filename, b"/tmp/tmprW_Py4");
    assert_eq!(
        (r.rotation, r.translation),
        ([-2.617994, 1.450119, -2.739050], [-4.599, -21.244, -12.573])
    );
    let l = z.ligand().unwrap();
    assert_eq!(l.filename, b"/tmp/tmpWuoYDX");
    assert_eq!(
        (l.rotation, l.translation),
        ([2.380392, 2.500101, -0.120466], [-37.470, -28.981, -1.051])
    );
    let p = z.predictions()[1999];
    assert_eq!(
        (p.translation, p.rotation, p.score),
        ([121, 99, 125], [-1.308997, 1.504028, 0.636812], 565.418)
    );
    let p = z.predictions()[0];
    assert_eq!(
        (p.translation, p.rotation, p.score),
        ([4, 34, 17], [-3.141593, 0.899350, -2.069907], 1099.992)
    );
}

/// Invariant: unreadable files, bad headers, mixed formats, rows after the
/// predictions that are not predictions, and symmetry below two all fail
/// as format errors.
#[test]
fn malformed_input_is_rejected() {
    for name in [
        "does-not-exist.zdock",
        "invalid_header.out",
        "incomplete_translation.out",
        "mixed_after_mzdock.out",
        "mixed_after_zdock.out",
        "invalid_prediction.out",
        "invalid_symmetry.out",
    ] {
        assert!(
            matches!(Zdock::read(data(name)), Err(Error::ZdockInvalidFormat(_))),
            "{name}"
        );
    }
    let message = Zdock::read(data("invalid_symmetry.out"))
        .unwrap_err()
        .to_string();
    assert!(
        message.contains("M-ZDOCK symmetry cannot be less than 2"),
        "{message}"
    );
}

/// Invariant: C2 homodimers parse as M-ZDOCK with symmetry two.
#[test]
fn twofold_symmetry_is_accepted() {
    let z = read("mzdock_c2.out");
    assert!(z.is_mzdock());
    assert_eq!(z.symmetry(), Ok(2));
    assert_eq!(z.npredictions(), 1);
}

/// Invariant: the written text keeps each format's header and row shape.
#[test]
fn text_keeps_each_format() {
    let text = |name| String::from_utf8(read(name).to_bytes()).unwrap();
    assert!(text("6GWC.zd.out").starts_with("144\t1.2\t0\n"));
    assert!(text("2MTA.zd.out").starts_with("128\t1.2\n"));
    let m = text("mzdock.out");
    assert!(m.starts_with("81\t1.2\t24\n"));
    assert!(m.contains("4.916730\t0.938406\t78\t73\t21.22"));
}

/// Invariant: a structure line keeps a long name whole, then three tabs.
#[test]
fn long_structure_names_stay_whole() {
    let mut z = read("6GWC.zd.out");
    z.receptor_mut().unwrap().filename = vec![b'x'; 1000];
    let text = z.receptor().unwrap().to_bytes();
    assert!(text.starts_with(&[vec![b'x'; 1000], vec![b'\t']].concat()));
    assert_eq!(text.iter().filter(|&&b| b == b'\t').count(), 3);
}
