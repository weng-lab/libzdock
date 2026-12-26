// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! Differential fuzz test of the (M-)ZDOCK reader: mutated output files go
//! through the C++ class (`src/zdock/ZDOCK.cpp`, compiled here with `$CXX`
//! or `c++`) and through [`Zdock`], and both must agree on the error message
//! or on every value (doubles bit for bit) and the written text.
//!
//! Deterministic by default; `LIBPDB_FUZZ_SEED` and `LIBPDB_ZDOCK_FILES`
//! select another or a longer run.
//!
//! The C++ reader parses with glibc's `sscanf`, and the port reproduces the
//! glibc it was written against (2.19; `src/cscan.rs`), which later glibc
//! changed for malformed numbers (2.41, 2.42, 2.43). On a host with glibc 2.41
//! or newer the C++ side must run on an older one: `LIBPDB_CXX_RUN` names a
//! command the compiler and the driver are run through, such as
//! `../tools/legacy-glibc/run` (glibc 2.39 in a container).

use libpdb::{Structure, Zdock};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::OnceLock;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..")
}

/// Builds the C++ driver once per test run.
fn cxx_driver() -> &'static Path {
    static DRIVER: OnceLock<PathBuf> = OnceLock::new();
    DRIVER.get_or_init(build_driver)
}

/// A command for the C++ side: through `$LIBPDB_CXX_RUN` when it is set.
fn cxx_command(program: impl AsRef<std::ffi::OsStr>) -> Command {
    match std::env::var_os("LIBPDB_CXX_RUN").filter(|r| !r.is_empty()) {
        Some(runner) => {
            let mut c = Command::new(runner);
            c.arg(program);
            c
        }
        None => Command::new(program),
    }
}

/// The C++ side's glibc must read numbers as 2.19 does: 2.40 or older.
fn check_glibc() {
    let out = cxx_command("getconf")
        .arg("GNU_LIBC_VERSION")
        .output()
        .expect("getconf GNU_LIBC_VERSION");
    let text = String::from_utf8_lossy(&out.stdout).trim().to_string();
    let minor = text
        .strip_prefix("glibc 2.")
        .and_then(|m| m.split('.').next())
        .and_then(|m| m.parse::<u32>().ok());
    assert!(
        minor.is_some_and(|m| m <= 40),
        "the C++ reader would run on {text:?}, whose sscanf reads malformed \
         numbers differently from glibc 2.19 (src/cscan.rs); run it on an older \
         glibc: LIBPDB_CXX_RUN=\"$PWD/../tools/legacy-glibc/run\" cargo test \
         --test differential_zdock"
    );
}

fn build_driver() -> PathBuf {
    check_glibc();
    let exe = Path::new(env!("CARGO_TARGET_TMPDIR")).join("zdock_dump");
    let cxx = std::env::var("CXX").unwrap_or_else(|_| "c++".into());
    let root = root();
    let status = cxx_command(&cxx)
        .args(["-std=c++17", "-O1", "-o"])
        .arg(&exe)
        .arg("-I")
        .arg(root.join("src/common")) // the full Exception.hpp first
        .arg("-I")
        .arg(root.join("include"))
        .arg(root.join("rust/tests/cxx/zdock_dump.cpp"))
        .arg(root.join("src/zdock/ZDOCK.cpp"))
        .status()
        .unwrap_or_else(|e| panic!("cannot run the C++ compiler {cxx}: {e}"));
    assert!(status.success(), "the C++ driver does not compile");
    exe
}

fn hex(out: &mut String, bytes: &[u8]) {
    out.push(' ');
    for b in bytes {
        write!(out, "{b:02x}").unwrap();
    }
}

fn bits(out: &mut String, x: f64) {
    write!(out, " {:016x}", x.to_bits()).unwrap();
}

fn structure(out: &mut String, s: &Structure) {
    hex(out, &s.filename);
    for x in s.translation.iter().chain(&s.rotation) {
        bits(out, *x);
    }
}

/// The driver's summary line from this crate.
fn summary(path: &Path) -> String {
    let z = match Zdock::read(path) {
        Ok(z) => z,
        Err(e) => return format!("ERR {e}"),
    };
    let mut out = format!(
        "OK {} {} {} {} {}",
        u8::from(z.is_mzdock()),
        u8::from(z.is_switched()),
        u8::from(z.is_fixed()),
        z.version(),
        z.boxsize()
    );
    bits(&mut out, z.spacing());
    if z.is_mzdock() {
        write!(out, " {}", z.symmetry().unwrap()).unwrap();
        structure(&mut out, z.structure().unwrap());
    } else {
        structure(&mut out, z.receptor().unwrap());
        structure(&mut out, z.ligand().unwrap());
    }
    write!(out, " {}", z.npredictions()).unwrap();
    for p in z.predictions() {
        for x in p.rotation {
            bits(&mut out, x);
        }
        let [a, b, c] = p.translation;
        write!(out, " {a} {b} {c}").unwrap();
        bits(&mut out, p.score);
    }
    hex(&mut out, &z.to_bytes());
    out
}

/// Writes each file, runs both readers, and fails on the first differences.
fn assert_agreement(files: &[Vec<u8>], tag: &str) {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("zdock-{tag}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut paths = Vec::with_capacity(files.len());
    for (i, bytes) in files.iter().enumerate() {
        let path = dir.join(format!("{i}.out"));
        std::fs::write(&path, bytes).unwrap();
        paths.push(path);
    }
    let list = dir.join("list");
    let names: Vec<String> = paths.iter().map(|p| p.display().to_string()).collect();
    std::fs::write(&list, names.join("\n") + "\n").unwrap();
    let output = cxx_command(cxx_driver())
        .stdin(std::fs::File::open(&list).unwrap())
        .stderr(Stdio::inherit())
        .output()
        .unwrap();
    let text = String::from_utf8(output.stdout).unwrap();
    let cxx: Vec<&str> = text.split_terminator('\n').collect();
    assert!(
        output.status.success() && cxx.len() == files.len(),
        "the C++ driver stopped"
    );
    // what the inputs exercised (shown with --nocapture)
    let mut outcomes = std::collections::BTreeMap::<String, usize>::new();
    for line in &cxx {
        let key = match line.split_once("': ") {
            Some((_, msg)) => format!("ERR {}", msg.split(" (line").next().unwrap_or(msg)),
            None if line.starts_with("ERR") => "ERR (no detail)".to_owned(),
            None => line.split(' ').take(5).collect::<Vec<_>>().join(" "),
        };
        *outcomes.entry(key).or_default() += 1;
    }
    eprintln!("{tag}: {outcomes:#?}");
    let mut report = String::new();
    let mut differences = 0;
    for ((path, bytes), cxx) in paths.iter().zip(files).zip(&cxx) {
        let rust = summary(path);
        if rust != *cxx {
            differences += 1;
            if differences <= 5 {
                let input = String::from_utf8_lossy(bytes);
                writeln!(report, "input {input:?}\n  C++  {cxx}\n  Rust {rust}").unwrap();
            }
        }
    }
    assert!(
        differences == 0,
        "{differences} of {} files differ:\n{report}",
        files.len()
    );
    std::fs::remove_dir_all(&dir).unwrap();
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

/// Tokens at the edges of the C conversions.
const TOKENS: [&str; 40] = [
    "1e",
    "1e+",
    "1e-3",
    "1ex",
    "0e5",
    "0x1p3",
    "0x",
    "0x.",
    "0x.8",
    "0X1P-2",
    "0x1p",
    "nan",
    "-nan",
    "NaN",
    "nan(1)",
    "inf",
    "-INF",
    "infinity",
    "infin",
    ".",
    "-",
    "+",
    "+.5",
    "1.5.3",
    "99999999999",
    "-99999999999999999999",
    "2147483648",
    "1e999",
    "-1e999",
    "1e-999",
    "0x1.8p-1074",
    "-0",
    "00012",
    "abc",
    "1,5",
    "5.",
    ".e1",
    "0.e1",
    "12.348",
    "-3.141593",
];

const SEPARATORS: [&str; 6] = ["\t", " ", "  ", "\t\t", "", "\x0b"];

/// One random change to one line of a file.
fn mutate(rng: &mut Rng, file: &str) -> Vec<u8> {
    let mut lines: Vec<String> = file.split('\n').map(str::to_owned).collect();
    let rounds = 1 + rng.below(3);
    for _ in 0..rounds {
        let i = rng.below(lines.len());
        let fields: Vec<String> = lines[i].split('\t').map(str::to_owned).collect();
        match rng.below(10) {
            0..=2 => {
                let mut fields = fields;
                let f = rng.below(fields.len());
                fields[f] = rng.pick(&TOKENS).to_owned();
                lines[i] = fields.join("\t");
            }
            3 => {
                let mut fields = fields;
                let f = rng.below(fields.len());
                fields.truncate(f);
                lines[i] = fields.join("\t");
            }
            4 => {
                let sep = rng.pick(&SEPARATORS);
                lines[i] = fields.join(sep);
            }
            5 => {
                lines.remove(i);
                if lines.is_empty() {
                    lines.push(String::new());
                }
            }
            6 => {
                let line = lines[i].clone();
                lines.insert(i, line);
            }
            7 => {
                let mut fields = fields;
                fields.push(rng.pick(&TOKENS).to_owned());
                lines[i] = fields.join("\t");
            }
            8 => lines[i].push_str(rng.pick(&["\r", " ", "\t", "x", "\u{0}"])),
            _ => {
                let cut = rng.below(lines[i].len() + 1);
                if lines[i].is_char_boundary(cut) {
                    lines[i].truncate(cut);
                }
            }
        }
    }
    let mut text = lines.join("\n");
    if rng.below(4) == 0 {
        text.push('\n');
    }
    text.into_bytes()
}

/// The fixtures, cut to the header and a few predictions.
fn seeds() -> Vec<String> {
    let dir = root().join("test/data/ZDOCK");
    [
        "2MTA.zd.out",
        "6GWC.zd.out",
        "4EEW.zd.out",
        "mzdock.out",
        "mzdock_c2.out",
    ]
    .iter()
    .map(|name| {
        let text = std::fs::read_to_string(dir.join(name)).unwrap();
        text.lines().take(8).collect::<Vec<_>>().join("\n")
    })
    .collect()
}

/// Invariant: on mutated files both readers fail with the same message or
/// read the same values and write the same text.
#[test]
fn mutated_files_agree_with_the_cxx_reader() {
    let env = |name: &str, default: u64| {
        std::env::var(name).map_or(default, |v| {
            v.parse().unwrap_or_else(|_| panic!("bad {name}"))
        })
    };
    let seed = env("LIBPDB_FUZZ_SEED", 1);
    let count = env("LIBPDB_ZDOCK_FILES", 20_000) as usize;
    let seeds = seeds();
    let mut rng = Rng(seed);
    let mut files: Vec<Vec<u8>> = seeds.iter().map(|s| s.clone().into_bytes()).collect();
    while files.len() < count {
        let seed_file = &seeds[rng.below(seeds.len())];
        files.push(mutate(&mut rng, seed_file));
    }
    eprintln!("LIBPDB_FUZZ_SEED={seed} LIBPDB_ZDOCK_FILES={count}");
    assert_agreement(&files, "mutated");
}

/// Invariant: the whole fixtures, including the 54,000-prediction file, read
/// and write alike.
#[test]
fn fixtures_agree_with_the_cxx_reader() {
    let dir = root().join("test/data/ZDOCK");
    let mut files = Vec::new();
    for entry in std::fs::read_dir(dir).unwrap() {
        files.push(std::fs::read(entry.unwrap().path()).unwrap());
    }
    files.push(Vec::new()); // an empty file
    files.push(b"\n\n\n".to_vec());
    assert_agreement(&files, "fixtures");
}
