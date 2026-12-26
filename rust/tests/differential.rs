// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! Differential fuzz test: mutated record lines go through the C++ parser
//! (`src/record/`, compiled here with `$CXX` or `c++`) and through this
//! crate, and both must agree on the record kind, the PDBRUN version state,
//! the rejection count, the rendered text, and the exact atom values.
//!
//! Deterministic by default. `LIBPDB_FUZZ_SEED` and `LIBPDB_FUZZ_LINES`
//! select another or a longer run.
//!
//! Lines are Latin-1 `String`s (one char per byte), as the crate's reader
//! returns them. The fixed tests below hold what the fuzzing found.

use libpdb::{ParseContext, Record, WriteContext, read_record_line};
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
    DRIVER.get_or_init(|| {
        let exe = Path::new(env!("CARGO_TARGET_TMPDIR")).join("record_dump");
        let cxx = std::env::var("CXX").unwrap_or_else(|_| "c++".into());
        let root = root();
        let status = Command::new(&cxx)
            .args(["-std=c++17", "-O1", "-o"])
            .arg(&exe)
            .arg("-I")
            .arg(root.join("include"))
            .arg("-I")
            .arg(root.join("src/record"))
            .arg(root.join("rust/tests/cxx/record_dump.cpp"))
            .args(
                ["Record.cpp", "Columns.cpp", "RecordText.cpp"]
                    .map(|f| root.join("src/record").join(f)),
            )
            .status()
            .unwrap_or_else(|e| panic!("cannot run the C++ compiler {cxx}: {e}"));
        assert!(status.success(), "the C++ driver does not compile");
        exe
    })
}

/// Runs the C++ side over `<version>|<line>` inputs; one summary per input.
fn run_cxx(inputs: &[String], tag: &str) -> Vec<String> {
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("fuzz-{tag}.txt"));
    let bytes: Vec<u8> = (inputs.join("\n") + "\n")
        .chars()
        .map(|c| c as u8)
        .collect();
    std::fs::write(&path, bytes).unwrap();
    let output = Command::new(cxx_driver())
        .stdin(std::fs::File::open(&path).unwrap())
        .stderr(Stdio::inherit())
        .output()
        .unwrap();
    let text: String = output.stdout.iter().map(|&b| char::from(b)).collect();
    let lines: Vec<String> = text.split_terminator('\n').map(str::to_owned).collect();
    assert!(
        output.status.success() && lines.len() == inputs.len(),
        "the C++ parser stopped ({}) at input {:?}",
        output.status,
        inputs.get(lines.len())
    );
    lines
}

/// The same summary from this crate; a panic is reported as one.
fn run_rust(input: &str) -> String {
    std::panic::catch_unwind(|| {
        let mut context = ParseContext {
            pdbrun_version: i32::from(input.as_bytes()[0] - b'0'),
            coordinate_rejections: 0,
        };
        let record = Record::parse(&input[2..], &mut context);
        let mut out = format!(
            "{}\t{}\t",
            context.pdbrun_version, context.coordinate_rejections
        );
        let Some(record) = record else {
            return out + "NONE";
        };
        let text = |pdbrun_version| record.chars_with_context(&WriteContext { pdbrun_version });
        write!(out, "{}\t{}\t{}\t", record.kind(), text(5), text(6)).unwrap();
        if record.is_atom() {
            let atom = record.as_atom();
            let mut values = atom.xyz.to_vec();
            values.push(atom.occupancy.unwrap_or(-1.0));
            values.push(atom.temp_factor.unwrap_or(-1.0));
            if let Some(z) = &atom.zdatom {
                values.extend([z.rad, z.chg]);
            }
            for value in values {
                write!(out, " {:016x}", value.to_bits()).unwrap();
            }
        }
        out
    })
    .unwrap_or_else(|_| "PANIC".into())
}

fn assert_agreement(inputs: &[String], tag: &str) {
    let cxx = run_cxx(inputs, tag);
    let mut differences = 0;
    let mut report = String::new();
    for (input, cxx) in inputs.iter().zip(&cxx) {
        let rust = run_rust(input);
        if &rust != cxx {
            differences += 1;
            if differences <= 10 {
                writeln!(report, "input {input:?}\n  C++  {cxx:?}\n  Rust {rust:?}").unwrap();
            }
        }
    }
    assert!(
        differences == 0,
        "{differences} of {} inputs differ; the first ones:\n{report}",
        inputs.len()
    );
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

const NUMBERS: [&str; 12] = [
    "0.12345678901",
    "-9223372036854775808",
    "99999999999",
    "1e5",
    "nan",
    "-.5",
    "-0.0",
    "123456.789",
    "999999999",
    "+3",
    "0.0005",
    "7",
];

fn mutate(rng: &mut Rng, line: &str) -> String {
    let mut s = line.as_bytes().to_vec();
    for _ in 0..rng.pick(&[0, 1, 1, 2, 4]) {
        if s.is_empty() {
            break;
        }
        let i = rng.below(s.len());
        match rng.below(10) {
            0..=2 => s[i] = rng.pick(b" 0123456789.-+*AZaz"),
            3 => s.truncate(i),
            4 => s.insert(i, rng.pick(b" 09A-")),
            5 => {
                s.remove(i);
            }
            6 => {
                // a whole number right-justified over one 8-column field
                let number = rng.pick(&NUMBERS);
                let field = format!("{:>8}", &number[..number.len().min(8)]);
                let end = (i + 8).min(s.len());
                s.splice(i..end, field.into_bytes());
            }
            7 => s = s.to_ascii_lowercase(),
            8 => s[i] = 0x80 + rng.below(0x80) as u8,
            _ => {
                let number = format!(" {} ", rng.pick(&NUMBERS));
                s.splice(i..i, number.into_bytes());
            }
        }
    }
    s.into_iter().map(char::from).collect()
}

/// Invariant: on any record line, well-formed or damaged, both parsers give
/// the same record, the same text, and the same values.
#[test]
fn mutated_record_lines_agree_with_the_cxx_parser() {
    let env = |name: &str, default: u64| {
        std::env::var(name).map_or(default, |v| {
            v.parse().unwrap_or_else(|_| panic!("bad {name}"))
        })
    };
    let seed = env("LIBPDB_FUZZ_SEED", 1);
    let count = env("LIBPDB_FUZZ_LINES", 100_000) as usize;
    let data = root().join("test/data");
    let mut corpus: Vec<String> = Vec::new();
    for file in [
        "record_fixtures.pdb",
        "ZDATOM/mark_sur.pdb",
        "2OOB/ligand.pdb",
    ] {
        let text = std::fs::read_to_string(data.join(file)).unwrap();
        // a file holds many near-identical atoms: a sample is enough
        corpus.extend(
            text.lines()
                .filter(|l| !l.is_empty())
                .take(130)
                .map(str::to_owned),
        );
    }
    let mut rng = Rng(seed);
    let mut inputs = Vec::with_capacity(count);
    while inputs.len() < count {
        let seed_line = rng.below(corpus.len());
        let line = mutate(&mut rng, &corpus[seed_line]);
        let version = rng.pick(&['5', '6', '7']);
        inputs.push(format!("{version}|{line}"));
    }
    eprintln!("LIBPDB_FUZZ_SEED={seed} LIBPDB_FUZZ_LINES={count}");
    assert_agreement(&inputs, "mutated");
}

fn check(lines: &[&str], tag: &str) {
    let inputs: Vec<String> = lines.iter().map(|l| (*l).to_owned()).collect();
    assert_agreement(&inputs, tag);
}

/// Invariant: USER subtypes match case-insensitively, as the legacy
/// strncasecmp did.
#[test]
fn lowercase_user_subtypes_classify_alike() {
    check(
        &[
            "6|USER  pdbrun 5",
            "6|USER  radius   1.250",
            "6|USER  gfx begin lines",
            "5|USER  Window",
        ],
        "lowercase",
    );
}

/// Invariant: a truncated USER GFX line is a generic USER record.
#[test]
fn bare_gfx_line_does_not_fault() {
    check(&["6|USER  GFX "], "gfx");
}

/// Invariant: v5 number tokens of any length or value parse and render alike.
#[test]
fn v5_number_tokens_agree() {
    check(
        &[
            "5|USER  BGCOLOR 0.10A0 0.200 0.300", // prefix value kept or not
            "5|USER  BGCOLOR 0.123456789012 0.200 0.300", // reads past kPow10
            "5|USER  COLOR red 999999999 0 0",    // int overflow on write
            "5|USER  CHAIN -9223372036854775808 1", // int64 negation
        ],
        "tokens",
    );
}

/// Invariant: a non-ASCII byte is one column and survives a round trip, as
/// in the C++ reader.
#[test]
fn non_utf8_bytes_keep_the_columns() {
    let bytes = b"ATOM      1  C\xe9  ALA A   1      11.000  12.000  13.000  1.00  2.00\n";
    let mut line = String::new();
    assert!(read_record_line(&mut &bytes[..], &mut line));
    let record = Record::parse(&line, &mut ParseContext::default()).expect("the atom must parse");
    assert_eq!(record.as_atom().xyz[0], 11.0);
    let mut out = [0u8; 83];
    let length = record.write_into(&mut out, &WriteContext::default());
    assert_eq!(out[..length], bytes[..bytes.len() - 1]);
}

/// Invariant: a value without a fixed-point text is written as `*`, never as
/// a position that looks valid.
#[test]
fn unrepresentable_coordinates_are_stars() {
    for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1e9, -1e300] {
        let mut record = Record::new(libpdb::RecordType::Atom);
        record.as_atom_mut().xyz[0] = x;
        assert_eq!(&record.chars()[30..38], "********", "for {x}");
    }
}

/// Invariant: a Real column needs a digit and the point besides its decimals;
/// without decimals one column is enough.
#[test]
fn narrow_real_columns_render_like_cxx() {
    for (width, places, value, expected) in [(4, 3, 0.5, "****"), (1, 0, 5.0, "5")] {
        let mut buf = vec![b' '; width];
        let mut spec = libpdb::ColumnSpec::new(0, width as u8, libpdb::ColumnKind::Real);
        spec.places = places;
        libpdb::ColumnWriter::new(&mut buf).write_real(value, &spec);
        assert_eq!(buf, expected.as_bytes());
    }
}
