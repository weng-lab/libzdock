// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! The seven command-line tools against the C++ ones: each case runs the
//! C++ tool (built here with GNU make into a scratch directory) and the
//! Rust tool with the same arguments, each in its own copy of a work
//! directory, and both must agree on the exit status, the error output
//! (the program path aside, without the `duration:` line), the files they
//! write, and the standard output. Coordinates may differ in the last
//! printed digit (the transforms agree to rounding, not bit for bit); every
//! other byte must match.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::OnceLock;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..")
}

fn scratch() -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR")).join("tools")
}

/// Builds the C++ tools once per test run, outside the repository's bin/.
fn cxx_bin() -> &'static Path {
    static BIN: OnceLock<PathBuf> = OnceLock::new();
    BIN.get_or_init(|| {
        let out = scratch().join("cxx");
        let make = std::env::var("MAKE").unwrap_or_else(|_| "make".into());
        let status = Command::new(&make)
            .arg("-C")
            .arg(root())
            .arg("-j4")
            .arg("all")
            .arg(format!("BIN_DIR={}", out.join("bin").display()))
            .arg(format!("OBJ_DIR={}", out.join("build").display()))
            .arg(format!("LIB_DIR={}", out.join("lib").display()))
            .status()
            .unwrap_or_else(|e| panic!("cannot run {make}: {e}"));
        assert!(status.success(), "the C++ tools do not build");
        out.join("bin")
    })
}

fn rust_bin(tool: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_BIN_EXE_zdsplit")).parent().unwrap();
    dir.join(tool)
}

/// Replaces the structure file names (the first field) on the given header
/// lines of a ZDOCK file and keeps the first `keep` lines.
fn rewrite(source: &str, names: &[(usize, &str)], keep: usize) -> String {
    let text = std::fs::read_to_string(root().join("test/data").join(source)).unwrap();
    let mut lines: Vec<String> = text.lines().take(keep).map(str::to_owned).collect();
    for &(index, name) in names {
        let line = &lines[index];
        let sep = line.find(['\t', ' ']).unwrap();
        lines[index] = format!("{name}{}", &line[sep..]);
    }
    lines.join("\n") + "\n"
}

/// The work directory: ZDOCK files naming local PDB files, and constraints.
fn make_work(dir: &Path) {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let ligand = root().join("test/data/2OOB/ligand.pdb");
    for name in ["lig.pdb", "rec.pdb", "struct.pdb"] {
        std::fs::copy(&ligand, dir.join(name)).unwrap();
    }
    std::fs::copy(
        root().join("test/data/PDB/models.pdb"),
        dir.join("models.pdb"),
    )
    .unwrap();
    let files = [
        (
            "z_old.out",
            rewrite("ZDOCK/2MTA.zd.out", &[(2, "rec.pdb"), (3, "lig.pdb")], 304),
        ),
        (
            "z_new.out",
            rewrite("ZDOCK/6GWC.zd.out", &[(3, "rec.pdb"), (4, "lig.pdb")], 405),
        ),
        (
            "z_sw.out",
            rewrite("ZDOCK/4EEW.zd.out", &[(3, "rec.pdb"), (4, "lig.pdb")], 405),
        ),
        (
            "z_abs.out",
            rewrite(
                "ZDOCK/6GWC.zd.out",
                &[(3, "/nonexistent/r.pdb"), (4, "lig.pdb")],
                10,
            ),
        ),
        (
            "m.out",
            rewrite("ZDOCK/mzdock.out", &[(2, "struct.pdb")], 203),
        ),
        (
            "m2.out",
            rewrite("ZDOCK/mzdock_c2.out", &[(2, "struct.pdb")], 4),
        ),
        (
            "p.out",
            rewrite(
                "2OOB/zdock.out.pruned",
                &[(3, "rec.pdb"), (4, "lig.pdb")],
                297,
            ),
        ),
    ];
    for (name, text) in files {
        std::fs::write(dir.join(name), text).unwrap();
    }
    let constraints = [
        (
            "c.cons",
            "352 N MET b 1 451 CG1 ILE b 13 30.0\n371 C ILE b 3 851 NZ LYS b 63 6.0 MIN\n",
        ),
        ("c_max.cons", "651 CG ASP b 39 352 N MET b 1 25.5 MAX\n"),
        ("c_missing.cons", "352 N MET b 1 999 CA ALA b 7 10.0\n"),
        (
            "c_bad.cons",
            "352 N MET b 1 451 CG1 ILE b 13 30.0\nnonsense\n",
        ),
        ("c_empty.cons", ""),
    ];
    for (name, text) in constraints {
        std::fs::write(dir.join(name), text).unwrap();
    }
}

/// Every file of a directory with its bytes.
fn snapshot(dir: &Path) -> Vec<(String, Vec<u8>)> {
    let mut files: Vec<(String, Vec<u8>)> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| {
            let e = e.unwrap();
            (
                e.file_name().to_string_lossy().into_owned(),
                std::fs::read(e.path()).unwrap(),
            )
        })
        .collect();
    files.sort();
    files
}

/// Two record lines that differ only in coordinates, by at most the last
/// printed digit.
fn coordinates_close(a: &str, b: &str) -> bool {
    let atom = |s: &str| s.starts_with("ATOM  ") || s.starts_with("HETATM");
    if !(atom(a) && atom(b)) || a.len() != b.len() || a.len() < 54 {
        return false;
    }
    if a[..30] != b[..30] || a[54..] != b[54..] {
        return false;
    }
    (0..3).all(|k| {
        let field = |s: &str| s[30 + 8 * k..38 + 8 * k].trim().parse::<f64>().ok();
        matches!((field(a), field(b)), (Some(x), Some(y)) if (x - y).abs() <= 0.0011)
    })
}

/// Compares two outputs; returns the number of coordinate-only differences
/// or a description of the first real one.
fn compare_text(what: &str, cxx: &[u8], rust: &[u8]) -> Result<usize, String> {
    if cxx == rust {
        return Ok(0);
    }
    let (c, r) = (String::from_utf8_lossy(cxx), String::from_utf8_lossy(rust));
    let (cl, rl): (Vec<&str>, Vec<&str>) = (c.split('\n').collect(), r.split('\n').collect());
    if cl.len() != rl.len() {
        return Err(format!(
            "{what}: {} lines in C++, {} in Rust",
            cl.len(),
            rl.len()
        ));
    }
    let mut close = 0;
    for (i, (a, b)) in cl.iter().zip(&rl).enumerate() {
        if a != b {
            if coordinates_close(a, b) {
                close += 1;
            } else {
                return Err(format!(
                    "{what} line {}:\n  C++  {a:?}\n  Rust {b:?}",
                    i + 1
                ));
            }
        }
    }
    Ok(close)
}

struct Outcome {
    status: Option<i32>,
    stdout: Vec<u8>,
    stderr: String,
    files: Vec<(String, Vec<u8>)>,
}

fn run(exe: &Path, args: &[&str], dir: &Path) -> Outcome {
    let output = Command::new(exe)
        .args(args)
        .current_dir(dir)
        .output()
        .unwrap();
    let prog = exe.display().to_string();
    let stderr: String = String::from_utf8_lossy(&output.stderr)
        .replace(&prog, "PROG")
        .split_inclusive('\n')
        .filter(|l| !l.starts_with("duration: "))
        .collect();
    Outcome {
        status: output.status.code(),
        stdout: output.stdout,
        stderr,
        files: snapshot(dir),
    }
}

const CASES: &[(&str, &[&str])] = &[
    ("zdsplit", &["-n", "120", "z_old.out"]),
    ("zdsplit", &["-n", "1", "m2.out"]),
    ("zdsplit", &["-p", "part.", "z_new.out", "-n", "77"]),
    ("zdsplit", &["z_sw.out"]),
    ("zdsplit", &["-n", "0", "z_new.out"]),
    ("zdsplit", &["-n", "-3", "z_new.out"]),
    ("zdsplit", &["-n", "x", "z_new.out"]),
    ("zdsplit", &["-n", "5", "-q", "z_new.out"]),
    ("zdsplit", &["-h", "-q"]),
    ("zdsplit", &["-n"]),
    ("zdsplit", &[]),
    ("zdsplit", &["missing.out"]),
    ("zdsplit", &["-p", "nodir/x.", "z_new.out"]),
    (
        "zdunsplit",
        &["zdsplit.aaaa", "zdsplit.aaab", "zdsplit.aaac"],
    ),
    ("zdunsplit", &["z_new.out", "m.out", "z_old.out"]),
    ("zdunsplit", &["z_new.out", "missing.out"]),
    ("zdunsplit", &[]),
    ("zdunsplit", &["-x"]),
    ("centroids", &["z_new.out"]),
    ("centroids", &["-n", "25", "z_sw.out"]),
    ("centroids", &["-n", "-1", "z_old.out"]),
    ("centroids", &["-n", "100000", "-c", "Q", "p.out"]),
    ("centroids", &["-n", "0", "z_new.out"]),
    ("centroids", &["-c", "", "-n", "3", "z_new.out"]),
    ("centroids", &["m.out"]),
    ("centroids", &["-l", "lig.pdb", "-n", "3", "m.out"]),
    ("centroids", &["-l", "missing.pdb", "z_new.out"]),
    ("centroids", &["z_abs.out", "-l", "lig.pdb"]),
    ("createlig", &["z_new.out"]),
    ("createlig", &["-n", "7", "-c", "z_sw.out"]),
    ("createlig", &["-ac", "-n", "2", "z_old.out"]),
    ("createlig", &["-n", "40", "p.out"]),
    ("createlig", &["-n", "0", "z_new.out"]),
    ("createlig", &["-n", "-1", "z_new.out"]),
    ("createlig", &["-n", "401", "z_new.out"]),
    ("createlig", &["m.out"]),
    ("createlig", &["-l", "lig.pdb", "m.out"]),
    ("createlig", &["-c", "-r", "missing.pdb", "z_new.out"]),
    ("createlig", &["-c", "z_abs.out"]),
    ("createlig", &["-l", "models.pdb", "-a", "z_new.out"]),
    ("createmultimer", &["-n", "3", "m.out"]),
    ("createmultimer", &["-m", "3", "-n", "10", "m.out"]),
    ("createmultimer", &["-a", "-m", "0", "m2.out"]),
    ("createmultimer", &["m2.out"]),
    ("createmultimer", &["-m", "24", "m.out"]),
    ("createmultimer", &["-m", "-2", "m.out"]),
    ("createmultimer", &["z_new.out"]),
    ("createmultimer", &["-n", "0", "m.out"]),
    ("createmultimer", &["-r", "missing.pdb", "m.out"]),
    (
        "createmultimer",
        &["-r", "models.pdb", "-a", "-m", "1", "m.out"],
    ),
    ("constraints", &["z_new.out", "c.cons"]),
    ("constraints", &["z_sw.out", "c.cons"]),
    ("constraints", &["z_old.out", "c_max.cons"]),
    ("constraints", &["p.out", "c.cons"]),
    ("constraints", &["m.out", "c.cons"]),
    ("constraints", &["m.out", "c_max.cons"]),
    ("constraints", &["z_new.out", "c_missing.cons"]),
    ("constraints", &["z_new.out", "c_bad.cons"]),
    ("constraints", &["z_new.out", "c_empty.cons"]),
    ("constraints", &["z_new.out", "nope.cons"]),
    ("constraints", &["z_new.out"]),
    ("constraints", &[]),
    ("constraints", &["-r", "missing.pdb", "z_new.out", "c.cons"]),
    ("pruning", &["z_new.out"]),
    ("pruning", &["-c", "8", "-C", "z_sw.out"]),
    ("pruning", &["-c", "4.5", "p.out"]),
    ("pruning", &["-c", "6", "m.out"]),
    ("pruning", &["-C", "-c", "3", "m.out"]),
    ("pruning", &["m2.out"]),
    ("pruning", &["-c", "25", "p.out"]),
    ("pruning", &["-C", "-c", "40", "z_old.out"]),
    ("pruning", &["-c", "abc", "z_new.out"]),
    ("pruning", &["-c", "1e999", "z_new.out"]),
    ("pruning", &["-c", "inf", "-C", "p.out"]),
    ("pruning", &["-l", "missing.pdb", "z_new.out"]),
];

/// Invariant: every case gives the same status, errors, files and output
/// from the C++ and the Rust tool.
#[test]
fn tools_agree_with_the_cxx_tools() {
    let (cxx_dir, rust_dir) = (scratch().join("work-cxx"), scratch().join("work-rust"));
    make_work(&cxx_dir);
    make_work(&rust_dir);
    let mut report = String::new();
    let (mut failures, mut close) = (0, 0);
    for (tool, args) in CASES {
        let cxx = run(&cxx_bin().join(tool), args, &cxx_dir);
        let rust = run(&rust_bin(tool), args, &rust_dir);
        let label = format!("{tool} {args:?}");
        let mut problems = Vec::new();
        if cxx.status != rust.status {
            problems.push(format!("status {:?} vs {:?}", cxx.status, rust.status));
        }
        if cxx.stderr != rust.stderr {
            problems.push(format!(
                "stderr:\n  C++  {:?}\n  Rust {:?}",
                cxx.stderr, rust.stderr
            ));
        }
        match compare_text("stdout", &cxx.stdout, &rust.stdout) {
            Ok(n) => close += n,
            Err(e) => problems.push(e),
        }
        let names = |o: &Outcome| o.files.iter().map(|f| f.0.clone()).collect::<Vec<_>>();
        if names(&cxx) != names(&rust) {
            problems.push(format!("files {:?} vs {:?}", names(&cxx), names(&rust)));
        } else {
            for ((name, a), (_, b)) in cxx.files.iter().zip(&rust.files) {
                if let Err(e) = compare_text(name, a, b) {
                    problems.push(e);
                }
            }
        }
        if !problems.is_empty() {
            failures += 1;
            writeln!(report, "{label}:\n{}", problems.join("\n")).unwrap();
        }
    }
    eprintln!(
        "{} cases, {close} lines with last-digit coordinate differences",
        CASES.len()
    );
    assert!(failures == 0, "{failures} cases differ:\n{report}");
}
