// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! Differential test of the docking transforms: every prediction of every
//! fixture, and of synthetic files with random angles and grid cells around
//! the box edges, goes through the C++ classes (`src/zdock/Transform*`, with
//! Eigen) and through [`LigandTransform`] / [`MultimerTransform`] (with
//! nalgebra). The placed probe points must agree to `TOLERANCE`: the two
//! libraries round differently, so this is a tolerance, not bit equality.
//!
//! `LIBPDB_FUZZ_SEED` selects other synthetic files.

use libpdb::{LigandTransform, MultimerTransform, Zdock};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::OnceLock;

/// Coordinates reach a few hundred units; rounding differs near 1e-13.
const TOLERANCE: f64 = 1e-9;

const PROBE: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [1.0, 2.0, 3.0],
    [-37.5, 18.0, 5.125],
    [112.25, -64.5, 9.0],
];

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..")
}

/// Builds the C++ driver once per test run.
fn cxx_driver() -> &'static Path {
    static DRIVER: OnceLock<PathBuf> = OnceLock::new();
    DRIVER.get_or_init(build_driver)
}

fn build_driver() -> PathBuf {
    let exe = Path::new(env!("CARGO_TARGET_TMPDIR")).join("transform_dump");
    let cxx = std::env::var("CXX").unwrap_or_else(|_| "c++".into());
    let root = root();
    let mut command = Command::new(&cxx);
    command.args(["-std=c++17", "-O2", "-o"]).arg(&exe);
    for dir in [
        "src/common",
        "include",
        "src/record",
        "src/zdock",
        "contrib/eigen",
    ] {
        command.arg("-I").arg(root.join(dir));
    }
    command.arg(root.join("rust/tests/cxx/transform_dump.cpp"));
    for file in [
        "src/zdock/ZDOCK.cpp",
        "src/zdock/TransformLigand.cpp",
        "src/zdock/TransformMultimer.cpp",
        "src/zdock/TransformUtil.cpp",
    ] {
        command.arg(root.join(file));
    }
    let status = command
        .status()
        .unwrap_or_else(|e| panic!("cannot run the C++ compiler {cxx}: {e}"));
    assert!(status.success(), "the C++ driver does not compile");
    exe
}

/// The same lines from this crate, as numbers.
fn rust_poses(path: &Path) -> Vec<Vec<f64>> {
    let z = Zdock::read(path).unwrap();
    let flat = |m: Vec<[f64; 3]>| m.into_iter().flatten().collect::<Vec<f64>>();
    let mut out = Vec::new();
    if z.is_mzdock() {
        let t = MultimerTransform::new(&z).unwrap();
        for p in z.predictions() {
            for n in 0..usize::try_from(t.symmetry()).unwrap() {
                out.push(flat(t.apply(&PROBE, p, n).unwrap()));
            }
        }
    } else {
        let t = LigandTransform::new(&z).unwrap();
        for p in z.predictions() {
            out.push(flat(t.apply(&PROBE, p)));
        }
    }
    out
}

fn assert_agreement(paths: &[PathBuf]) {
    let list =
        Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("transform-list-{}", paths.len()));
    let names: Vec<String> = paths.iter().map(|p| p.display().to_string()).collect();
    std::fs::write(&list, names.join("\n") + "\n").unwrap();
    let output = Command::new(cxx_driver())
        .stdin(std::fs::File::open(&list).unwrap())
        .stderr(Stdio::inherit())
        .output()
        .unwrap();
    assert!(output.status.success(), "the C++ driver failed");
    let text = String::from_utf8(output.stdout).unwrap();
    let mut cxx = text.lines();
    let (mut lines, mut worst, mut failures) = (0usize, 0.0f64, 0usize);
    let mut report = String::new();
    for path in paths {
        for (i, rust) in rust_poses(path).into_iter().enumerate() {
            let line = cxx.next().expect("the C++ driver printed fewer poses");
            let values: Vec<f64> = line.split(' ').map(|v| v.parse().unwrap()).collect();
            assert_eq!(values.len(), rust.len());
            let diff = values
                .iter()
                .zip(&rust)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0, f64::max);
            worst = worst.max(diff);
            lines += 1;
            if diff > TOLERANCE {
                failures += 1;
                if failures <= 5 {
                    writeln!(
                        report,
                        "{} pose {i}: {diff:e}\n  C++  {line}\n  Rust {rust:?}",
                        path.display()
                    )
                    .unwrap();
                }
            }
        }
    }
    assert!(cxx.next().is_none(), "the C++ driver printed more poses");
    eprintln!("{lines} poses, largest difference {worst:e}");
    assert!(
        failures == 0,
        "{failures} poses differ by more than {TOLERANCE:e}:\n{report}"
    );
}

/// SplitMix64: enough randomness without a dependency.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn real(&mut self, lo: f64, hi: f64) -> f64 {
        #[allow(clippy::cast_precision_loss)]
        let unit = (self.next() >> 11) as f64 / (1u64 << 53) as f64;
        lo + unit * (hi - lo)
    }

    fn int(&mut self, lo: i32, hi: i32) -> i32 {
        let span = u64::try_from(hi - lo + 1).unwrap();
        lo + i32::try_from(self.next() % span).unwrap()
    }
}

/// A synthetic file of each format with random angles, translations and
/// grid cells from a box below to a box above.
fn synthetic(rng: &mut Rng, dir: &Path) -> Vec<PathBuf> {
    let mut files = Vec::new();
    for (k, kind) in ["fixed", "new", "switched", "mzdock"]
        .into_iter()
        .enumerate()
    {
        let boxsize = rng.int(60, 161);
        let angles = |rng: &mut Rng| {
            format!(
                "{:.6}\t{:.6}\t{:.6}",
                rng.real(-7.0, 7.0),
                rng.real(-7.0, 7.0),
                rng.real(-7.0, 7.0)
            )
        };
        let structure = |rng: &mut Rng, name: &str| {
            format!(
                "{name}\t{:.3}\t{:.3}\t{:.3}",
                rng.real(-90.0, 90.0),
                rng.real(-90.0, 90.0),
                rng.real(-90.0, 90.0)
            )
        };
        let mut text = match kind {
            "fixed" => format!(
                "{boxsize}\t1.2\n{}\n{}\n{}\n",
                angles(rng),
                structure(rng, "r.pdb"),
                structure(rng, "l.pdb")
            ),
            "mzdock" => format!(
                "{boxsize}\t1.2\t{}\n{}\n{}\n",
                rng.int(2, 12),
                angles(rng),
                structure(rng, "s.pdb")
            ),
            _ => format!(
                "{boxsize}\t1.2\t{}\n{}\n{}\n{}\n{}\n",
                u8::from(kind == "switched"),
                angles(rng),
                angles(rng),
                structure(rng, "a.pdb"),
                structure(rng, "b.pdb")
            ),
        };
        for _ in 0..500 {
            let cell = |rng: &mut Rng| rng.int(-boxsize, 2 * boxsize);
            if kind == "mzdock" {
                let (a, b, x, y) = (
                    rng.real(-7.0, 7.0),
                    rng.real(-7.0, 7.0),
                    cell(rng),
                    cell(rng),
                );
                writeln!(text, "{a:.6}\t{b:.6}\t{x}\t{y}\t{:.2}", rng.real(0.0, 30.0)).unwrap();
            } else {
                let r = angles(rng);
                let (x, y, z) = (cell(rng), cell(rng), cell(rng));
                writeln!(text, "{r}\t{x}\t{y}\t{z}\t{:.3}", rng.real(0.0, 2000.0)).unwrap();
            }
        }
        let path = dir.join(format!("synthetic-{k}.out"));
        std::fs::write(&path, text).unwrap();
        files.push(path);
    }
    files
}

/// Invariant: every fixture prediction (all 54,000 old-style ones, every
/// subunit of the M-ZDOCK ones) places the probe points as C++ does.
#[test]
fn fixture_poses_agree_with_the_cxx_transforms() {
    let data = root().join("test/data");
    let paths: Vec<PathBuf> = [
        "ZDOCK/2MTA.zd.out",
        "ZDOCK/6GWC.zd.out",
        "ZDOCK/4EEW.zd.out",
        "ZDOCK/mzdock.out",
        "ZDOCK/mzdock_c2.out",
        "2OOB/zdock.out.pruned",
    ]
    .iter()
    .map(|f| data.join(f))
    .collect();
    assert_agreement(&paths);
}

/// Invariant: random poses in every format, including grid cells outside
/// the box on either side, place the probe points as C++ does.
#[test]
fn synthetic_poses_agree_with_the_cxx_transforms() {
    let seed =
        std::env::var("LIBPDB_FUZZ_SEED").map_or(1, |v| v.parse().expect("bad LIBPDB_FUZZ_SEED"));
    eprintln!("LIBPDB_FUZZ_SEED={seed}");
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("transform-synthetic");
    std::fs::create_dir_all(&dir).unwrap();
    let paths = synthetic(&mut Rng(seed), &dir);
    assert_agreement(&paths);
}
