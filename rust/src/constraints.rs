// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! Distance constraints between two atoms: a port of `zdock::Constraint`
//! and `zdock::Constraints` (`src/zdock/Constraints.*`).
//!
//! A line is matched against the C++ grammar
//!
//! ```text
//! ^([0-9]+)\s+([A-Z0-9]+)\s+([A-Z0-9]+)\s+(.)\s+(-?[0-9]+)
//!  \s+([0-9]+)\s+([A-Z0-9]+)\s+([A-Z0-9]+)\s+(.)\s+(-?[0-9]+)
//!  \s+([0-9.]+)(\s+(MIN|MAX))?$
//! ```
//!
//! by a small backtracking matcher that tries alternatives in the order
//! `std::regex` does, so a blank chain (`ALA   6`: the chain is the middle
//! blank) matches as in C++. The numbers convert as `std::stoi` and
//! `std::stod` do, failing on values out of range.

use crate::cscan::{self, is_c_space};
use crate::error::Error;
use crate::pdb::RecordCoord;
use std::path::Path;

/// Whether the distance is a lower or an upper bound.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ConstraintType {
    /// At least this distance apart.
    Min,
    /// At most this distance apart (the default).
    #[default]
    Max,
}

/// One constraint: two atoms and a distance bound.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Constraint {
    /// The receptor (first structure) atom.
    pub rec_coord: RecordCoord,
    /// The ligand (second structure) atom.
    pub lig_coord: RecordCoord,
    /// The distance.
    pub distance: f64,
    /// The kind of bound.
    pub constraint_type: ConstraintType,
}

/// One element of the grammar.
#[derive(Clone, Copy)]
enum Item {
    /// `\s+`
    Space,
    /// `[0-9]+`, captured
    Digits,
    /// `-?[0-9]+`, captured
    Signed,
    /// `[A-Z0-9]+`, captured
    Name,
    /// `.` (any character but a line terminator), captured
    Any,
    /// `[0-9.]+`, captured
    Decimal,
    /// `(\s+(MIN|MAX))?$`, the type captured (empty when absent)
    Tail,
}

const GRAMMAR: [Item; 22] = {
    use Item::{Any, Decimal, Digits, Name, Signed, Space, Tail};
    [
        Digits, Space, Name, Space, Name, Space, Any, Space, Signed, Space, Digits, Space, Name,
        Space, Name, Space, Any, Space, Signed, Space, Decimal, Tail,
    ]
};

fn run_len(s: &[u8], at: usize, class: impl Fn(u8) -> bool) -> usize {
    s[at..].iter().take_while(|&&b| class(b)).count()
}

/// Matches `GRAMMAR[i..]` at `at`, greedy with backtracking; pushes each
/// capture as a byte range.
fn matches(s: &[u8], i: usize, at: usize, caps: &mut Vec<(usize, usize)>) -> bool {
    let Some(&item) = GRAMMAR.get(i) else {
        return at == s.len();
    };
    let mut try_lengths = |lengths: &mut dyn Iterator<Item = usize>, capture: bool| {
        for n in lengths {
            if capture {
                caps.push((at, at + n));
            }
            if matches(s, i + 1, at + n, caps) {
                return true;
            }
            if capture {
                caps.pop();
            }
        }
        false
    };
    match item {
        Item::Space => {
            let n = run_len(s, at, is_c_space);
            try_lengths(&mut (1..=n).rev(), false)
        }
        Item::Digits => {
            let n = run_len(s, at, |b| b.is_ascii_digit());
            try_lengths(&mut (1..=n).rev(), true)
        }
        Item::Name => {
            let n = run_len(s, at, |b| b.is_ascii_uppercase() || b.is_ascii_digit());
            try_lengths(&mut (1..=n).rev(), true)
        }
        Item::Decimal => {
            let n = run_len(s, at, |b| b.is_ascii_digit() || b == b'.');
            try_lengths(&mut (1..=n).rev(), true)
        }
        Item::Any => {
            let ok = s.get(at).is_some_and(|&b| b != b'\n' && b != b'\r');
            try_lengths(&mut (1..=usize::from(ok)), true)
        }
        Item::Signed => {
            let sign = usize::from(s.get(at) == Some(&b'-'));
            let n = run_len(s, at + sign, |b| b.is_ascii_digit());
            // with the sign first (greedy `-?`), then without it
            let mut lengths = (1..=n).rev().map(|k| k + sign);
            if try_lengths(&mut lengths, true) {
                return true;
            }
            sign == 1 && {
                let n = run_len(s, at, |b| b.is_ascii_digit());
                try_lengths(&mut (1..=n).rev(), true)
            }
        }
        Item::Tail => {
            let n = run_len(s, at, is_c_space);
            for k in (1..=n).rev() {
                let word = at + k;
                if s.len() == word + 3 && (&s[word..] == b"MIN" || &s[word..] == b"MAX") {
                    caps.push((word, word + 3));
                    return true;
                }
            }
            if at == s.len() {
                caps.push((at, at));
                return true;
            }
            false
        }
    }
}

/// `std::stoi`: the value, or `None` outside the `int` range.
fn stoi(text: &[u8]) -> Option<i32> {
    std::str::from_utf8(text).ok()?.parse::<i32>().ok()
}

/// `std::stod` on `[0-9.]+`: the longest decimal prefix; `None` without a
/// digit or when `strtod` reports a range error (overflow, or a nonzero
/// value that underflows to a subnormal or zero).
fn stod(text: &[u8]) -> Option<f64> {
    let int = run_len(text, 0, |b| b.is_ascii_digit());
    let mut end = int;
    if text.get(end) == Some(&b'.') {
        end += 1 + run_len(text, end + 1, |b| b.is_ascii_digit());
    }
    let number = &text[..end];
    if !number.iter().any(u8::is_ascii_digit) {
        return None;
    }
    let value: f64 = std::str::from_utf8(number).ok()?.parse().ok()?;
    let nonzero = number.iter().any(|&b| (b'1'..=b'9').contains(&b));
    let range_error = value.is_infinite() || (nonzero && !value.is_normal());
    (!range_error).then_some(value)
}

fn latin1(bytes: &[u8]) -> String {
    bytes.iter().map(|&b| char::from(b)).collect()
}

impl Constraint {
    /// Parses one constraint line (one trailing CR is ignored).
    pub fn parse(line: &[u8]) -> Result<Self, Error> {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        let mut caps = Vec::with_capacity(12);
        if !matches(line, 0, 0, &mut caps) {
            return Err(Error::Constraint("Constraint format error".into()));
        }
        let cap = |k: usize| &line[caps[k].0..caps[k].1];
        let invalid = || Error::Constraint("Constraint format error; invalid number".into());
        let coord = |base: usize| -> Result<RecordCoord, Error> {
            Ok(RecordCoord {
                serial_num: stoi(cap(base)).ok_or_else(invalid)?,
                atom_name: latin1(cap(base + 1)),
                res_name: latin1(cap(base + 2)),
                chain: char::from(cap(base + 3)[0]),
                res_num: stoi(cap(base + 4)).ok_or_else(invalid)?,
            })
        };
        Ok(Constraint {
            rec_coord: coord(0)?,
            lig_coord: coord(5)?,
            distance: stod(cap(10)).ok_or_else(invalid)?,
            constraint_type: if cap(11) == b"MIN" {
                ConstraintType::Min
            } else {
                ConstraintType::Max
            },
        })
    }

    /// The C++ `operator<<` text: tab-separated fields, the distance as
    /// `ostream` writes a double (`%g`), then `MIN` or `MAX`.
    pub fn text(&self) -> String {
        let c = |r: &RecordCoord| {
            format!(
                "{}\t{}\t{}\t{}\t{}",
                r.serial_num, r.atom_name, r.res_name, r.chain, r.res_num
            )
        };
        let kind = match self.constraint_type {
            ConstraintType::Min => "MIN",
            ConstraintType::Max => "MAX",
        };
        format!(
            "{}\t{}\t{}\t{kind}",
            c(&self.rec_coord),
            c(&self.lig_coord),
            cscan::general(self.distance, 6)
        )
    }
}

/// A constraints file: one constraint per line.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Constraints {
    filename: String,
    constraints: Vec<Constraint>,
}

impl Constraints {
    /// Reads a constraints file (its real path must exist). A malformed
    /// line fails the whole file, naming its one-based line.
    pub fn read(path: impl AsRef<Path>) -> Result<Self, Error> {
        let path = path.as_ref();
        let real = std::fs::canonicalize(path)
            .map_err(|_| Error::Path(format!("realpath not found for '{}'", path.display())))?;
        let filename = real.display().to_string();
        let bytes = match std::fs::File::open(&real) {
            // a read error (a directory, say) ends the file, as the stream does
            Ok(_) => std::fs::read(&real).unwrap_or_default(),
            Err(_) => {
                return Err(Error::Constraint(format!(
                    "Error opening file '{filename}'"
                )));
            }
        };
        let mut constraints = Vec::new();
        let body = bytes.strip_suffix(b"\n").unwrap_or(&bytes);
        if !bytes.is_empty() {
            for (index, line) in body.split(|&b| b == b'\n').enumerate() {
                let constraint = Constraint::parse(line).map_err(|_| {
                    Error::Constraint(format!("Error reading constraints (line: {})", index + 1))
                })?;
                constraints.push(constraint);
            }
        }
        Ok(Self {
            filename,
            constraints,
        })
    }

    /// The file's real path.
    pub fn filename(&self) -> &str {
        &self.filename
    }

    /// The constraints, in file order.
    pub fn constraints(&self) -> &[Constraint] {
        &self.constraints
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: the chain may be a blank between runs of blanks, as the
    /// backtracking `std::regex` match finds it, and a `-` may be the chain.
    #[test]
    fn blank_and_dash_chains_backtrack_like_std_regex() {
        let c = Constraint::parse(b"14 CA ALA   6 102 N GLY c 13 8.5").unwrap();
        assert_eq!((c.rec_coord.chain, c.rec_coord.res_num), (' ', 6));
        let c = Constraint::parse(b"14 CA ALA - -6 102 N GLY c 13 8.5 MIN").unwrap();
        assert_eq!((c.rec_coord.chain, c.rec_coord.res_num), ('-', -6));
        assert_eq!(c.constraint_type, ConstraintType::Min);
        assert!(Constraint::parse(b"14 CA ALA 6 102 N GLY c 13 8.5").is_err());
    }

    /// Invariant: numbers convert as `stoi`/`stod` do: a prefix for the
    /// distance, and range errors fail.
    #[test]
    fn numbers_convert_like_stoi_and_stod() {
        let c = Constraint::parse(b"1 CA ALA A 1 2 CA ALA B 2 1.2.3").unwrap();
        assert_eq!(c.distance, 1.2);
        for bad in [
            "1 CA ALA A 1 2 CA ALA B 2 .",
            "2147483648 CA ALA A 1 2 CA ALA B 2 1",
            "1 CA ALA A -2147483649 2 CA ALA B 2 1",
        ] {
            let err = Constraint::parse(bad.as_bytes()).unwrap_err();
            assert_eq!(
                err.to_string(),
                "Constraint format error; invalid number",
                "{bad}"
            );
        }
        let huge = format!("1 CA ALA A 1 2 CA ALA B 2 1{}", "0".repeat(400));
        assert!(Constraint::parse(huge.as_bytes()).is_err());
    }
}
