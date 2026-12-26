// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! The C++ transform suites (`test/rotation.cpp`, `test/prediction.cpp`,
//! `test/multimer.cpp`) ported: the Euler matrices, the 2OOB reference
//! poses, rigidity, the C2 axis, and the errors.

// the reference values are the C++ suite's literals, digit for digit
#![allow(clippy::excessive_precision)]

use libpdb::nalgebra::{Matrix3, Matrix4};
use libpdb::{Error, LigandTransform, MultimerTransform, Pdb, Zdock, euler_rotation};
use std::f64::consts::PI;
use std::path::PathBuf;

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../test/data")
        .join(name)
}

fn zdock(name: &str) -> Zdock {
    Zdock::read(data(name)).unwrap()
}

/// Invariant: Euler rotations match the established matrices, forward and
/// inverse (to 1e-24 in the squared norm, as in C++).
#[test]
fn euler_rotations_match_the_reference_matrices() {
    let s = 1.224_646_799_147_35e-16;
    let cases: [([f64; 3], bool, [f64; 9]); 7] = [
        (
            [0.3, 10.2, 0.1],
            false,
            [
                0.971_636_616_828_838,
                0.114_650_906_882_496,
                -0.206_827_112_314_684,
                0.225_921_103_010_707,
                -0.708_457_854_264_245,
                0.668_615_826_873_495,
                -0.069_870_881_287_094_8,
                -0.696_378_229_328_232,
                -0.714_265_652_027_2,
            ],
        ),
        (
            [8.2, -1.2, -21.0],
            true,
            [
                0.470_965_061_939_832,
                -0.412_444_527_669_252,
                0.779_795_756_610_472,
                -0.097_045_322_204_632_2,
                0.854_380_927_745_508,
                0.510_505_079_056_932,
                -0.876_797_648_189_256,
                -0.316_105_586_632_715,
                0.362_357_754_476_674,
            ],
        ),
        (
            [0.3, 10.2, 0.1],
            true,
            [
                0.971_636_616_828_838,
                0.225_921_103_010_707,
                -0.069_870_881_287_094_8,
                0.114_650_906_882_496,
                -0.708_457_854_264_245,
                -0.696_378_229_328_232,
                -0.206_827_112_314_684,
                0.668_615_826_873_495,
                -0.714_265_652_027_2,
            ],
        ),
        (
            [0.0, 1.0, 0.0],
            false,
            [
                1.0,
                0.0,
                0.0,
                0.0,
                0.540_302_305_868_14,
                -0.841_470_984_807_897,
                0.0,
                0.841_470_984_807_897,
                0.540_302_305_868_14,
            ],
        ),
        (
            [PI, 0.0, 0.0],
            false,
            [-1.0, -s, 0.0, s, -1.0, 0.0, 0.0, 0.0, 1.0],
        ),
        (
            [0.0, PI, 0.0],
            false,
            [1.0, 0.0, 0.0, 0.0, -1.0, -s, 0.0, s, -1.0],
        ),
        (
            [0.0, 0.0, PI],
            false,
            [-1.0, -s, 0.0, s, -1.0, 0.0, 0.0, 0.0, 1.0],
        ),
    ];
    for (angles, inverse, expected) in cases {
        let got: Matrix4<f64> = euler_rotation(angles, inverse).to_homogeneous();
        let want = Matrix3::from_row_slice(&expected).to_homogeneous();
        assert!(
            (got - want).norm_squared() < 1e-24,
            "{angles:?} {inverse}: {got}"
        );
    }
}

/// Invariant: the parsed 2OOB predictions reproduce the reference ligand
/// poses (squared distance summed over 574 atoms below 1.5e-4, as in C++).
#[test]
fn ligand_poses_match_the_2oob_references() {
    let z = zdock("2OOB/zdock.out.pruned");
    assert_eq!(z.npredictions(), 292);
    let ligand = Pdb::read(data("2OOB/ligand.pdb")).unwrap();
    assert_eq!(ligand.matrix().len(), 574);
    let transform = LigandTransform::new(&z).unwrap();
    for i in 1..=10 {
        let reference = Pdb::read(data(&format!("2OOB/ligand.{i}.pdb"))).unwrap();
        let pose = transform.apply(ligand.matrix(), &z.predictions()[i - 1]);
        let squared: f64 = pose
            .iter()
            .zip(reference.matrix())
            .map(|(a, b)| (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>())
            .sum();
        assert!(squared < 1.5e-4, "pose {i}: {squared}");
    }
}

/// Invariant: a ligand transform refuses M-ZDOCK output.
#[test]
fn ligand_transforms_need_zdock_output() {
    let err = LigandTransform::new(&zdock("ZDOCK/mzdock.out")).unwrap_err();
    assert_eq!(
        err,
        Error::ZdockUnsupported("Ligand transformation requires ZDOCK output".into())
    );
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt()
}

/// Invariant: the M-ZDOCK transform gives the independently composed
/// reference pose (to 1e-12, relative), keeps all distances, and places
/// subunits apart.
#[test]
fn multimer_poses_are_rigid_and_match_the_reference() {
    let z = zdock("ZDOCK/mzdock.out");
    let t = MultimerTransform::new(&z).unwrap();
    let input = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
    let first = t.apply(&input, &z.predictions()[0], 0).unwrap();
    let second = t.apply(&input, &z.predictions()[0], 1).unwrap();
    let expected = [
        [
            -19.855_310_217_231_672,
            17.358_073_888_770_218,
            0.666_941_280_683_854,
        ],
        [
            -20.543_392_706_773_322,
            17.338_265_216_204_988,
            1.392_303_331_026_556,
        ],
        [
            -20.711_382_348_244_648,
            18.994_614_060_996_65,
            -0.100_441_786_103_513,
        ],
    ];
    let diff: f64 = first
        .iter()
        .zip(&expected)
        .map(|(a, b)| distance(*a, *b).powi(2))
        .sum();
    let norm: f64 = expected.iter().flatten().map(|x| x * x).sum();
    assert!(diff.sqrt() <= 1e-12 * norm.sqrt(), "{first:?}");
    for i in 0..3 {
        for j in 0..3 {
            let d = distance(input[i], input[j]);
            assert!((distance(first[i], first[j]) - d).abs() < 1e-12);
            assert!((distance(second[i], second[j]) - d).abs() < 1e-12);
        }
    }
    assert!(distance(first[0], second[0]) > 1.0);
}

/// Invariant: for symmetry two the operator taking subunit A onto B is a
/// 180-degree rotation: symmetric, self-inverse, trace -1, determinant 1.
#[test]
fn c2_subunits_are_related_by_a_twofold_axis() {
    let z = zdock("ZDOCK/mzdock_c2.out");
    let t = MultimerTransform::new(&z).unwrap();
    let input = [
        [0.0, 0.0, 0.0],
        [4.0, 0.0, 0.0],
        [0.0, 3.0, 0.0],
        [1.0, 2.0, 5.0],
    ];
    let a = t.apply(&input, &z.predictions()[0], 0).unwrap();
    let b = t.apply(&input, &z.predictions()[0], 1).unwrap();
    let edges = |m: &[[f64; 3]]| Matrix3::from_fn(|r, c| m[c + 1][r] - m[0][r]);
    let rotation = edges(&b) * edges(&a).try_inverse().unwrap();
    assert!((rotation - rotation.transpose()).norm() < 1e-9);
    assert!((rotation * rotation - Matrix3::identity()).norm() < 1e-9);
    assert!((rotation.trace() + 1.0).abs() < 1e-9);
    assert!((rotation.determinant() - 1.0).abs() < 1e-9);
}

/// Invariant: the chain alphabet has 52 unique identifiers.
#[test]
fn chain_identifiers_cover_the_alphabet() {
    let chains = MultimerTransform::CHAINS;
    assert_eq!(chains.len(), 52);
    assert!(chains.chars().all(|c| chains.matches(c).count() == 1));
}

/// Invariant: ZDOCK output and components outside the symmetry fail.
#[test]
fn multimer_transforms_reject_incompatible_requests() {
    assert!(matches!(
        MultimerTransform::new(&zdock("ZDOCK/6GWC.zd.out")),
        Err(Error::ZdockUnsupported(_))
    ));
    let z = zdock("ZDOCK/mzdock.out");
    let t = MultimerTransform::new(&z).unwrap();
    assert!(t.pose(&z.predictions()[0], 23).is_ok());
    assert!(matches!(
        t.pose(&z.predictions()[0], 24),
        Err(Error::ZdockUnsupported(_))
    ));
}
