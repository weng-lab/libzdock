// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! Differential test of the PDB wrapper: files go through the C++ class
//! (`src/pdb/PDB.cpp` with Eigen, compiled here with `$CXX` or `c++` at the
//! default build's `-O3`) and through [`Pdb`], and both must agree on the
//! error message or on the records, models, atoms, coordinate matrices and
//! centroid (doubles bit for bit), and on the records after a matrix update.
//!
//! Deterministic by default; `LIBPDB_FUZZ_SEED` and `LIBPDB_PDB_FILES`
//! select another or a longer run.

use libpdb::Pdb;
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
        let exe = Path::new(env!("CARGO_TARGET_TMPDIR")).join("pdb_dump");
        let cxx = std::env::var("CXX").unwrap_or_else(|_| "c++".into());
        let root = root();
        let mut command = Command::new(&cxx);
        command.args(["-std=c++17", "-O3", "-o"]).arg(&exe);
        for dir in ["src/common", "include", "src/record", "contrib/eigen"] {
            command.arg("-I").arg(root.join(dir));
        }
        command.arg(root.join("rust/tests/cxx/pdb_dump.cpp"));
        command.arg(root.join("src/pdb/PDB.cpp"));
        for file in ["Record.cpp", "Columns.cpp", "RecordText.cpp"] {
            command.arg(root.join("src/record").join(file));
        }
        let status = command
            .status()
            .unwrap_or_else(|e| panic!("cannot run the C++ compiler {cxx}: {e}"));
        assert!(status.success(), "the C++ driver does not compile");
        exe
    })
}

fn fnv(mut h: u64, text: &str) -> u64 {
    for c in text.chars().chain(['\n']) {
        h = (h ^ u64::from(c as u32 as u8)).wrapping_mul(0x100_0000_01b3);
    }
    h
}

fn records(out: &mut String, pdb: &Pdb) {
    let h = pdb
        .records()
        .iter()
        .fold(0xcbf2_9ce4_8422_2325, |h, r| fnv(h, &r.chars()));
    write!(out, " {}:{h:016x}", pdb.records().len()).unwrap();
}

fn bits(out: &mut String, x: f64) {
    write!(out, " {:016x}", x.to_bits()).unwrap();
}

fn matrix(out: &mut String, m: &[[f64; 3]]) {
    write!(out, " m{}", m.len()).unwrap();
    for c in m {
        for x in c {
            bits(out, *x);
        }
    }
}

/// The driver's summary line from this crate.
fn summary(path: &Path) -> String {
    let mut pdb = match Pdb::read(path) {
        Ok(p) => p,
        Err(e) => return format!("ERR {e}"),
    };
    let mut out = String::from("OK");
    records(&mut out, &pdb);
    write!(out, " models {}", pdb.nmodels()).unwrap();
    for m in pdb.models() {
        write!(out, " [{} {}]", m.model_num(), m.len()).unwrap();
        matrix(&mut out, m.matrix());
    }
    out.push_str(" atoms");
    for a in pdb.atoms() {
        write!(out, " {}", a.as_atom().serial_num).unwrap();
    }
    matrix(&mut out, pdb.matrix());
    if let Ok(c) = pdb.centroid() {
        out.push_str(" c");
        for x in c {
            bits(&mut out, x);
        }
    }
    let shifted: Vec<[f64; 3]> = pdb.matrix().iter().map(|c| c.map(|v| v + 1.5)).collect();
    pdb.set_matrix(&shifted).unwrap();
    records(&mut out, &pdb);
    out
}

fn assert_agreement(files: &[Vec<u8>], tag: &str) {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("pdb-{tag}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut paths = Vec::with_capacity(files.len());
    for (i, bytes) in files.iter().enumerate() {
        let path = dir.join(format!("{i}.pdb"));
        std::fs::write(&path, bytes).unwrap();
        paths.push(path);
    }
    paths.push(dir.join("missing.pdb"));
    let list = dir.join("list");
    let names: Vec<String> = paths.iter().map(|p| p.display().to_string()).collect();
    std::fs::write(&list, names.join("\n") + "\n").unwrap();
    let output = Command::new(cxx_driver())
        .stdin(std::fs::File::open(&list).unwrap())
        .stderr(Stdio::inherit())
        .output()
        .unwrap();
    let text = String::from_utf8(output.stdout).unwrap();
    let cxx: Vec<&str> = text.split_terminator('\n').collect();
    assert!(
        output.status.success() && cxx.len() == paths.len(),
        "the C++ driver stopped"
    );
    let (mut errors, mut models, mut centroids) = (0, 0, 0);
    let mut report = String::new();
    let mut differences = 0;
    for (path, cxx) in paths.iter().zip(&cxx) {
        errors += usize::from(cxx.starts_with("ERR"));
        models += usize::from(cxx.contains(" ["));
        centroids += usize::from(cxx.contains(" c "));
        let rust = summary(path);
        if rust != *cxx {
            differences += 1;
            if differences <= 3 {
                let cut = |s: &str| s.chars().take(600).collect::<String>();
                writeln!(
                    report,
                    "file {}\n  C++  {}\n  Rust {}",
                    path.display(),
                    cut(cxx),
                    cut(&rust)
                )
                .unwrap();
            }
        }
    }
    eprintln!(
        "{tag}: {} files, {errors} errors, {models} with models, {centroids} centroids",
        paths.len()
    );
    assert!(
        differences == 0,
        "{differences} of {} files differ:\n{report}",
        paths.len()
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

const MODEL_LINES: [&str; 10] = [
    "MODEL        1",
    "MODEL        2",
    "MODEL        3",
    "MODEL        0",
    "MODEL       12",
    "MODEL    99999",
    "MODEL   100000",
    "MODEL       -1",
    "MODEL     abc",
    "MODEL",
];

/// A file cut from the corpus with MODEL/ENDMDL lines and damage mixed in.
fn mutate(rng: &mut Rng, corpus: &[String]) -> Vec<u8> {
    let n = 1 + rng.below(60);
    let start = rng.below(corpus.len());
    let mut lines: Vec<String> = corpus.iter().cycle().skip(start).take(n).cloned().collect();
    for _ in 0..rng.below(8) {
        let at = rng.below(lines.len() + 1);
        let line = match rng.below(8) {
            0..=2 => rng.pick(&MODEL_LINES).to_owned(),
            3 | 4 => "ENDMDL".to_owned(),
            5 => "X".repeat(320 + rng.below(8)), // around the 323-character limit
            6 => {
                let mut l = corpus[rng.below(corpus.len())].clone();
                l.push('\r');
                l
            }
            _ => corpus[rng.below(corpus.len())].replacen("ATOM  ", "HETATM", 1),
        };
        lines.insert(at, line);
    }
    let mut text = lines.join("\n");
    text.push('\n');
    text.chars().map(|c| c as u32 as u8).collect()
}

fn corpus_files() -> Vec<PathBuf> {
    let data = root().join("test/data");
    let mut files: Vec<PathBuf> = [
        "record_fixtures.pdb",
        "ZDATOM/mark_sur.pdb",
        "PDB/models.pdb",
    ]
    .iter()
    .map(|f| data.join(f))
    .collect();
    for entry in std::fs::read_dir(data.join("2OOB")).unwrap() {
        let path = entry.unwrap().path();
        if path.extension().is_some_and(|e| e == "pdb") {
            files.push(path);
        }
    }
    files.sort();
    files
}

/// Invariant: every PDB fixture reads to the same records, atoms, matrix
/// and centroid (the 2OOB ligands' centroids test Eigen's summation order
/// on hundreds of atoms).
#[test]
fn fixtures_agree_with_the_cxx_class() {
    let files: Vec<Vec<u8>> = corpus_files()
        .iter()
        .map(|p| std::fs::read(p).unwrap())
        .collect();
    assert_agreement(&files, "fixtures");
}

/// Invariant: on files mixing models, ENDMDL, bad MODEL numbers, CRLF and
/// overlong lines both read alike.
#[test]
fn mutated_files_agree_with_the_cxx_class() {
    let env = |name: &str, default: u64| {
        std::env::var(name).map_or(default, |v| {
            v.parse().unwrap_or_else(|_| panic!("bad {name}"))
        })
    };
    let seed = env("LIBPDB_FUZZ_SEED", 1);
    let count = env("LIBPDB_PDB_FILES", 5_000) as usize;
    let mut corpus = Vec::new();
    for path in corpus_files() {
        let bytes = std::fs::read(path).unwrap();
        let text: String = bytes.iter().map(|&b| char::from(b)).collect();
        corpus.extend(text.lines().take(200).map(str::to_owned));
    }
    let mut rng = Rng(seed);
    let files: Vec<Vec<u8>> = (0..count).map(|_| mutate(&mut rng, &corpus)).collect();
    eprintln!("LIBPDB_FUZZ_SEED={seed} LIBPDB_PDB_FILES={count}");
    assert_agreement(&files, "mutated");
}
