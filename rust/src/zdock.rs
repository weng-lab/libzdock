// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! The (M-)ZDOCK output file parser: a port of `zdock::ZDOCK`
//! (`include/ZDOCK.hpp`, `src/zdock/ZDOCK.cpp`) that reads every file the
//! C++ class reads to the same values and rejects the same files with the
//! same messages, and writes the same text.
//!
//! A file is header lines, then prediction lines. A line is a prediction when
//! `sscanf` converts 7 fields (ZDOCK: three angles, three grid cells, a
//! score) or else 5 (M-ZDOCK: two angles, two cells, a score); `cscan`
//! reproduces the C library conversions that decide this. Old-style ZDOCK
//! (receptor fixed) has 4 header lines, new-style 5, M-ZDOCK 3.

use crate::cscan::{self, Conv, Value};
use crate::error::Error;
use std::path::{Path, PathBuf};

/// A structure record of the header: the receptor, the ligand, or the
/// M-ZDOCK structure.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Structure {
    /// The PDB file name, as the bytes the file holds.
    pub filename: Vec<u8>,
    /// The initial translation, in coordinate units.
    pub translation: [f64; 3],
    /// The initial rotation.
    pub rotation: [f64; 3],
}

impl Structure {
    /// The file name as a path (the bytes as they are, on Unix).
    #[cfg(unix)]
    pub fn path(&self) -> PathBuf {
        use std::os::unix::ffi::OsStrExt;
        PathBuf::from(std::ffi::OsStr::from_bytes(&self.filename))
    }

    /// The header line: the name (whole, at any length), a tab, and the
    /// translation as `%.3f` fields.
    pub fn to_bytes(&self) -> Vec<u8> {
        let [x, y, z] = self.translation.map(|v| cscan::fixed(v, 3));
        let mut out = self.filename.clone();
        out.extend_from_slice(cscan::bounded(format!("\t{x}\t{y}\t{z}")).as_bytes());
        out
    }
}

/// One (M-)ZDOCK prediction.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Prediction {
    /// The rotation (the third angle is 0 for M-ZDOCK).
    pub rotation: [f64; 3],
    /// The translation in grid cells (the third is 0 for M-ZDOCK).
    pub translation: [i32; 3],
    /// The score.
    pub score: f64,
    /// Whether this is an M-ZDOCK prediction.
    pub is_mzdock: bool,
}

impl Prediction {
    /// The prediction line, as the engine writes it.
    pub fn text(&self) -> String {
        let f = cscan::fixed;
        let [r0, r1, r2] = self.rotation;
        let [t0, t1, t2] = self.translation;
        cscan::bounded(if self.is_mzdock {
            format!(
                "{}\t{}\t{t0}\t{t1}\t{}",
                f(r0, 6),
                f(r1, 6),
                f(self.score, 2)
            )
        } else {
            format!(
                "{}\t{}\t{}\t{t0}\t{t1}\t{t2}\t{}",
                f(r0, 6),
                f(r1, 6),
                f(r2, 6),
                f(self.score, 3)
            )
        })
    }
}

/// A parsed (M-)ZDOCK output file.
#[derive(Clone, Debug, PartialEq)]
pub struct Zdock {
    receptor: Structure,
    ligand: Structure,
    predictions: Vec<Prediction>,
    boxsize: i32,
    spacing: f64,
    is_switched: bool,
    is_mzdock: bool,
    is_fixed: bool,
    version: i32,
    symmetry: i32,
    filename: PathBuf,
}

const ZDOCK_ROW: [Conv; 7] = [
    Conv::Real,
    Conv::Real,
    Conv::Real,
    Conv::Int,
    Conv::Int,
    Conv::Int,
    Conv::Real,
];
const MZDOCK_ROW: [Conv; 5] = [Conv::Real, Conv::Real, Conv::Int, Conv::Int, Conv::Real];
const ANGLES: [Conv; 3] = [Conv::Real, Conv::Real, Conv::Real];

/// The lines `std::getline` yields: split at `\n`, no final empty line.
fn getlines(bytes: &[u8]) -> impl Iterator<Item = &[u8]> {
    let body = bytes.strip_suffix(b"\n").unwrap_or(bytes);
    let mut lines = body.split(|&b| b == b'\n');
    if bytes.is_empty() {
        lines.next(); // an empty file has no line at all
    }
    lines
}

/// `stringstream(line) >> filename >> x >> y >> z`
fn structure_line(line: &[u8], structure: &mut Structure) -> bool {
    let mut pos = 0;
    let Some(name) = cscan::stream_token(line, &mut pos) else {
        return false;
    };
    let mut xyz = [0.0; 3];
    for v in &mut xyz {
        match cscan::stream_double(line, &mut pos) {
            Some(x) => *v = x,
            None => return false,
        }
    }
    structure.filename = name.to_vec();
    structure.translation = xyz;
    true
}

/// Stores the converted angles into `rotation`, as `sscanf` does.
fn store_angles(values: &[Value], rotation: &mut [f64; 3]) {
    for (slot, value) in rotation.iter_mut().zip(values) {
        *slot = value.real();
    }
}

impl Zdock {
    /// Reads an (M-)ZDOCK output file. A file that cannot be read parses as
    /// an empty one, so it fails with the header error, as in C++.
    pub fn read(path: impl AsRef<Path>) -> Result<Self, Error> {
        let path = path.as_ref();
        let bytes = std::fs::read(path).unwrap_or_default();
        Self::parse(&bytes, path)
    }

    /// Parses the text of an (M-)ZDOCK output file; `path` names it in
    /// errors and in [`Zdock::filename`].
    pub fn parse(bytes: &[u8], path: impl AsRef<Path>) -> Result<Self, Error> {
        let filename = path.as_ref().to_path_buf();
        let name = filename.display().to_string();
        let fail = |msg: &str| Error::zdock_format(&name, msg);
        let mut z = Zdock {
            receptor: Structure::default(),
            ligand: Structure::default(),
            predictions: Vec::new(),
            boxsize: 0,
            spacing: 0.0,
            is_switched: false,
            is_mzdock: false,
            is_fixed: false,
            version: 0,
            symmetry: 0,
            filename,
        };

        let mut header: Vec<&[u8]> = Vec::new();
        let mut header_done = false;
        for (index, line) in getlines(bytes).enumerate() {
            let linenum = index + 1;
            let seven = cscan::sscanf(line, &ZDOCK_ROW);
            if seven.len() == 7 {
                if z.is_mzdock {
                    return Err(fail(&format!(
                        "Invalid M-ZDOCK prediction (line {linenum})"
                    )));
                }
                header_done = true;
                z.predictions.push(Prediction {
                    rotation: [seven[0].real(), seven[1].real(), seven[2].real()],
                    translation: [seven[3].int(), seven[4].int(), seven[5].int()],
                    score: seven[6].real(),
                    is_mzdock: false,
                });
                continue;
            }
            let five = cscan::sscanf(line, &MZDOCK_ROW);
            if five.len() == 5 {
                if !z.is_mzdock && !z.predictions.is_empty() {
                    return Err(fail(&format!("Invalid ZDOCK prediction (line {linenum})")));
                }
                z.is_mzdock = true;
                header_done = true;
                z.predictions.push(Prediction {
                    rotation: [five[0].real(), five[1].real(), 0.0],
                    translation: [five[2].int(), five[3].int(), 0],
                    score: five[4].real(),
                    is_mzdock: true,
                });
            } else if !header_done {
                header.push(line);
            } else {
                return Err(fail(&format!("Invalid prediction (line {linenum})")));
            }
        }

        // the header
        if z.is_mzdock {
            if header.len() != 3 {
                return Err(fail("M-ZDOCK header error"));
            }
            let first = cscan::sscanf(header[0], &[Conv::Int, Conv::Real, Conv::Int]);
            if first.len() != 3 {
                return Err(fail("M-ZDOCK header error"));
            }
            (z.boxsize, z.spacing, z.symmetry) = (first[0].int(), first[1].real(), first[2].int());
            // M-ZDOCK docks Cn cyclic multimers for any n >= 2, C2 homodimers
            // included (Pierce, Tong & Weng 2005, Bioinformatics 21(8):1472)
            if z.symmetry < 2 {
                return Err(fail("M-ZDOCK symmetry cannot be less than 2"));
            }
        } else if header.len() == 5 {
            z.version = 1; // new style: five header lines
            let first = cscan::sscanf(header[0], &[Conv::Int, Conv::Real, Conv::Int]);
            if first.len() != 3 {
                return Err(fail("ZDOCK header error"));
            }
            (z.boxsize, z.spacing) = (first[0].int(), first[1].real());
            z.is_switched = first[2].int() != 0;
        } else if header.len() == 4 {
            z.is_fixed = true; // old style: four header lines, receptor fixed
            let first = cscan::sscanf(header[0], &[Conv::Int, Conv::Real]);
            if first.len() != 2 {
                return Err(fail("ZDOCK header error"));
            }
            (z.boxsize, z.spacing) = (first[0].int(), first[1].real());
        } else {
            return Err(fail("ZDOCK header error"));
        }

        // the receptor (or the M-ZDOCK structure)
        let old = usize::from(z.version == 0);
        if !z.is_fixed {
            let angles = cscan::sscanf(header[1], &ANGLES);
            if (angles.len() != 3 && !z.is_mzdock) || (angles.len() < 2 && z.is_mzdock) {
                return Err(fail("Unable to obtain receptor initial rotation"));
            }
            store_angles(&angles, &mut z.receptor.rotation);
        }
        let receptor_line = header[if z.is_switched { 4 } else { 3 } - old];
        if !structure_line(receptor_line, &mut z.receptor) {
            return Err(fail("Unable to obtain receptor initial translation"));
        }

        // the ligand (the C++ messages say "receptor" here too)
        if !z.is_mzdock {
            let angles = cscan::sscanf(header[if z.is_fixed { 1 } else { 2 }], &ANGLES);
            if angles.len() != 3 {
                return Err(fail("Unable to obtain receptor initial rotation"));
            }
            store_angles(&angles, &mut z.ligand.rotation);
            let ligand_line = header[if z.is_switched { 3 } else { 4 } - old];
            if !structure_line(ligand_line, &mut z.ligand) {
                return Err(fail("Unable to obtain receptor initial translation"));
            }
        }
        Ok(z)
    }

    /// The box size.
    pub fn boxsize(&self) -> i32 {
        self.boxsize
    }

    /// The grid spacing.
    pub fn spacing(&self) -> f64 {
        self.spacing
    }

    /// Whether the receptor and ligand lines are switched.
    pub fn is_switched(&self) -> bool {
        self.is_switched
    }

    /// Whether this is M-ZDOCK output.
    pub fn is_mzdock(&self) -> bool {
        self.is_mzdock
    }

    /// Whether this is ZDOCK output.
    pub fn is_zdock(&self) -> bool {
        !self.is_mzdock
    }

    /// Whether the receptor was fixed (old-style output).
    pub fn is_fixed(&self) -> bool {
        self.is_fixed
    }

    /// The format version: 0 for old-style and M-ZDOCK, 1 for new-style.
    pub fn version(&self) -> i32 {
        self.version
    }

    /// The file this was read from.
    pub fn filename(&self) -> &Path {
        &self.filename
    }

    /// The symmetry (M-ZDOCK only).
    pub fn symmetry(&self) -> Result<i32, Error> {
        if !self.is_mzdock {
            return Err(Error::ZdockUnsupported(
                "symmetry() not supported for ZDOCK output".into(),
            ));
        }
        Ok(self.symmetry)
    }

    fn zdock_only(&self, what: &str) -> Result<(), Error> {
        if self.is_mzdock {
            return Err(Error::ZdockUnsupported(format!(
                "{what}() not supported for M-ZDOCK output"
            )));
        }
        Ok(())
    }

    fn mzdock_only(&self) -> Result<(), Error> {
        if !self.is_mzdock {
            return Err(Error::ZdockUnsupported(
                "structure() not supported for ZDOCK output".into(),
            ));
        }
        Ok(())
    }

    /// The receptor (ZDOCK only).
    pub fn receptor(&self) -> Result<&Structure, Error> {
        self.zdock_only("receptor")?;
        Ok(&self.receptor)
    }

    /// The receptor, to change (ZDOCK only).
    pub fn receptor_mut(&mut self) -> Result<&mut Structure, Error> {
        self.zdock_only("receptor")?;
        Ok(&mut self.receptor)
    }

    /// The ligand (ZDOCK only).
    pub fn ligand(&self) -> Result<&Structure, Error> {
        self.zdock_only("ligand")?;
        Ok(&self.ligand)
    }

    /// The ligand, to change (ZDOCK only).
    pub fn ligand_mut(&mut self) -> Result<&mut Structure, Error> {
        self.zdock_only("ligand")?;
        Ok(&mut self.ligand)
    }

    /// The structure (M-ZDOCK only).
    pub fn structure(&self) -> Result<&Structure, Error> {
        self.mzdock_only()?;
        Ok(&self.receptor)
    }

    /// The structure, to change (M-ZDOCK only).
    pub fn structure_mut(&mut self) -> Result<&mut Structure, Error> {
        self.mzdock_only()?;
        Ok(&mut self.receptor)
    }

    /// The number of predictions.
    pub fn npredictions(&self) -> usize {
        self.predictions.len()
    }

    /// The predictions.
    pub fn predictions(&self) -> &[Prediction] {
        &self.predictions
    }

    /// The predictions, to change.
    pub fn predictions_mut(&mut self) -> &mut Vec<Prediction> {
        &mut self.predictions
    }

    /// The file's text, as the C++ `operator<<` writes it: the header, then
    /// one line per prediction, with no final newline.
    pub fn to_bytes(&self) -> Vec<u8> {
        let f = cscan::fixed;
        let angles = |r: &[f64; 3]| format!("{}\t{}\t{}", f(r[0], 6), f(r[1], 6), f(r[2], 6));
        let head = if self.is_mzdock {
            format!(
                "{}\t{}\t{}\n{}\n",
                self.boxsize,
                f(self.spacing, 1),
                self.symmetry,
                angles(&self.receptor.rotation)
            )
        } else if self.is_fixed {
            format!(
                "{}\t{}\n{}\n",
                self.boxsize,
                f(self.spacing, 1),
                angles(&self.ligand.rotation)
            )
        } else {
            format!(
                "{}\t{}\t{}\n{}\n{}\n",
                self.boxsize,
                f(self.spacing, 1),
                i32::from(self.is_switched),
                angles(&self.receptor.rotation),
                angles(&self.ligand.rotation)
            )
        };
        let mut out = cscan::bounded(head).into_bytes();
        let (first, second) = if self.is_switched {
            (&self.ligand, &self.receptor)
        } else {
            (&self.receptor, &self.ligand)
        };
        out.extend(first.to_bytes());
        if !self.is_mzdock {
            out.push(b'\n');
            out.extend(second.to_bytes());
        }
        for prediction in &self.predictions {
            out.push(b'\n');
            out.extend_from_slice(prediction.text().as_bytes());
        }
        out
    }
}
