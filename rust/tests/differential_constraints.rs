// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! Differential fuzz test of the constraint parser: mutated lines go through
//! the C++ `operator>>` (`std::regex`, `stoi`, `stod`) and `operator<<`, and
//! through [`Constraint`], and both must agree on the error message or on
//! the written text and the distance's bits.
//!
//! `LIBPDB_FUZZ_SEED` and `LIBPDB_CONSTRAINT_LINES` select another or a
//! longer run.

use libpdb::Constraint;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..")
}

fn cxx_driver() -> PathBuf {
    let exe = Path::new(env!("CARGO_TARGET_TMPDIR")).join("constraint_dump");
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
    command
        .arg(root.join("rust/tests/cxx/constraint_dump.cpp"))
        .arg(root.join("src/zdock/Constraints.cpp"));
    let status = command
        .status()
        .unwrap_or_else(|e| panic!("cannot run the C++ compiler {cxx}: {e}"));
    assert!(status.success(), "the C++ driver does not compile");
    exe
}

fn summary(line: &str) -> String {
    match Constraint::parse(line.as_bytes()) {
        Ok(c) => format!("OK {} {:016x}", c.text(), c.distance.to_bits()),
        Err(e) => format!("ERR {e}"),
    }
}

/// SplitMix64: enough randomness for mutations without a dependency.
struct Rng(u64);

impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) % n as u64) as usize
    }

    fn pick<T: Copy>(&mut self, items: &[T]) -> T {
        items[self.below(items.len())]
    }
}

const SEEDS: [&str; 4] = [
    "13 OE2 GLU A 5 101 OD1 ASP b 12 7.3 MIN",
    "14 CA ALA B 6 102 N GLY c 13 8.5",
    "352 N MET b 1 7 CA LYS A -3 12.25 MAX",
    "1 C1 HEM   201 2 O1 HOH W 1000 3.0",
];

const TOKENS: [&str; 28] = [
    " ",
    "  ",
    "\t",
    "-",
    "0",
    "2147483647",
    "2147483648",
    "-2147483648",
    "-2147483649",
    "99999999999999999999",
    ".",
    "..5",
    "1.2.3",
    "5.",
    ".5",
    "0.0000001",
    "1e5",
    "MIN",
    "MAX",
    "MID",
    "min",
    "ca",
    "A1",
    "",
    "\x0b",
    "*",
    "\r",
    "1234567.89",
];

fn mutate(rng: &mut Rng) -> String {
    let mut fields: Vec<String> = rng.pick(&SEEDS).split(' ').map(str::to_owned).collect();
    for _ in 0..=rng.below(3) {
        let i = rng.below(fields.len());
        match rng.below(5) {
            0 | 1 => fields[i] = rng.pick(&TOKENS).to_owned(),
            2 => {
                fields.remove(i);
                if fields.is_empty() {
                    fields.push(String::new());
                }
            }
            3 => fields.insert(i, rng.pick(&TOKENS).to_owned()),
            _ => fields[i].push_str(rng.pick(&TOKENS)),
        }
    }
    let seps = [" ", "  ", "\t", " \t "];
    let mut line = String::new();
    for (k, f) in fields.iter().enumerate() {
        if k > 0 {
            line.push_str(rng.pick(&seps));
        }
        line.push_str(f);
    }
    if rng.below(10) == 0 {
        line.push('\r');
    }
    line.replace('\n', "")
}

/// Invariant: on mutated lines both parsers fail with the same message or
/// read and write the same constraint.
#[test]
fn mutated_lines_agree_with_the_cxx_parser() {
    let env = |name: &str, default: u64| {
        std::env::var(name).map_or(default, |v| {
            v.parse().unwrap_or_else(|_| panic!("bad {name}"))
        })
    };
    let seed = env("LIBPDB_FUZZ_SEED", 1);
    let count = env("LIBPDB_CONSTRAINT_LINES", 50_000) as usize;
    let mut rng = Rng(seed);
    let mut lines: Vec<String> = SEEDS.iter().map(|s| (*s).to_owned()).collect();
    lines.push(format!("1 CA ALA A 1 2 CA ALA B 2 1{}", "0".repeat(400)));
    lines.push(format!("1 CA ALA A 1 2 CA ALA B 2 0.{}1", "0".repeat(320)));
    while lines.len() < count {
        lines.push(mutate(&mut rng));
    }
    let input = Path::new(env!("CARGO_TARGET_TMPDIR")).join("constraint-lines");
    std::fs::write(&input, lines.join("\n") + "\n").unwrap();
    let output = Command::new(cxx_driver())
        .stdin(std::fs::File::open(&input).unwrap())
        .stderr(Stdio::inherit())
        .output()
        .unwrap();
    let text = String::from_utf8(output.stdout).unwrap();
    let cxx: Vec<&str> = text.lines().collect();
    assert!(
        output.status.success() && cxx.len() == lines.len(),
        "the C++ driver stopped"
    );
    let (mut ok, mut differences) = (0, 0);
    let mut report = String::new();
    for (line, cxx) in lines.iter().zip(&cxx) {
        ok += usize::from(cxx.starts_with("OK"));
        let rust = summary(line);
        if rust != *cxx {
            differences += 1;
            if differences <= 8 {
                writeln!(report, "line {line:?}\n  C++  {cxx}\n  Rust {rust}").unwrap();
            }
        }
    }
    eprintln!("LIBPDB_FUZZ_SEED={seed}: {} lines, {ok} parse", lines.len());
    assert!(differences == 0, "{differences} lines differ:\n{report}");
}
