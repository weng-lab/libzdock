// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! A PDB file as records, atoms, models and a coordinate matrix: a port of
//! `zdock::PDB` (`include/PDB.hpp`, `src/pdb/PDB.cpp`).
//!
//! The C++ class shares each record between its record list, its atom list
//! and its models through `shared_ptr`, so a coordinate update through the
//! matrix shows in every list. Here the [`Pdb`] owns its records once and
//! the atom lists hold indices into them, which gives the same behavior:
//! [`Pdb::set_matrix`] changes the records [`Pdb::records`] returns, and a
//! clone is a deep copy that shares nothing with its source (the C++ copy
//! constructor's contract).
//!
//! One difference: the atom filter applies while reading only (the C++ class
//! keeps it and applies it to later appends too, which no tool does).

use crate::cscan::is_c_space;
use crate::error::Error;
use crate::payload::RecordPayload;
use crate::reader::read_record_line;
use crate::record::{ParseContext, Record};
use crate::record_type::RecordType;
use std::io::BufReader;
use std::path::Path;

/// The widest model number the MODEL record holds. Models are stored by
/// number, so an unchecked one could allocate without limit.
const MAX_MODEL_NUMBER: i32 = 99_999;

/// A coordinate: x, y, z.
pub type Coord = [f64; 3];

/// The `3 x n` coordinate matrix, one column (atom) per entry.
pub type Matrix = Vec<Coord>;

/// The identity of an atom: what a constraint names.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RecordCoord {
    /// ATOM/HETATM serial number
    pub serial_num: i32,
    /// Atom name (trimmed)
    pub atom_name: String,
    /// Residue name (trimmed)
    pub res_name: String,
    /// Chain ID
    pub chain: char,
    /// Residue number
    pub res_num: i32,
}

/// One model of a multi-model file: its atoms and their coordinates.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Model {
    model_num: i32,
    atoms: Vec<usize>,
    matrix: Matrix,
}

impl Model {
    /// The model number; 0 for a model that has no atoms.
    pub fn model_num(&self) -> i32 {
        self.model_num
    }

    /// The coordinates of the model's atoms.
    pub fn matrix(&self) -> &[Coord] {
        &self.matrix
    }

    /// The number of atoms.
    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    /// Whether the model has no atoms.
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }
}

/// A PDB file: every record read, the selected atoms, and the models.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Pdb {
    records: Vec<Record>,
    atoms: Vec<usize>,
    matrix: Matrix,
    models: Vec<Model>,
}

/// C++ `Utils::trim_copy`: strips C `isspace` characters at both ends.
fn trim(s: &str) -> &str {
    s.trim_matches(|c: char| u8::try_from(c).is_ok_and(is_c_space))
}

impl Pdb {
    /// An empty structure.
    pub fn new() -> Self {
        Self::default()
    }

    /// Reads a PDB file, keeping every atom.
    pub fn read(path: impl AsRef<Path>) -> Result<Self, Error> {
        Self::read_filtered(path, |_| true)
    }

    /// Reads a PDB file, keeping as atoms only the ATOM/HETATM records the
    /// filter accepts (every record stays in [`Pdb::records`]).
    pub fn read_filtered(
        path: impl AsRef<Path>,
        mut filter: impl FnMut(&Record) -> bool,
    ) -> Result<Self, Error> {
        let path = path.as_ref();
        let name = path.display().to_string();
        let file = std::fs::File::open(path).map_err(|_| Error::pdb_open(&name))?;
        let mut input = BufReader::new(file);
        let mut pdb = Pdb::new();
        let mut model = 0usize;
        let mut context = ParseContext::default();
        let mut line = String::new();
        // the pinned line semantics: an overlong line or a read error ends
        // the file; lines that parse as no record are dropped
        while read_record_line(&mut input, &mut line) {
            let Some(record) = Record::parse(&line, &mut context) else {
                continue;
            };
            match record.payload() {
                RecordPayload::Model(m) if record.kind() == RecordType::Model => {
                    if !(0..=MAX_MODEL_NUMBER).contains(&m.num) {
                        return Err(Error::Invalid(format!(
                            "Invalid MODEL number in PDB file '{name}'"
                        )));
                    }
                    model = usize::try_from(m.num).unwrap_or(0);
                    while pdb.models.len() < model {
                        pdb.models.push(Model::default());
                    }
                }
                _ if record.kind() == RecordType::Endmdl => model = 0,
                _ => {}
            }
            if record.kind() != RecordType::Unknown {
                pdb.push(record, model, &mut filter)?;
            }
        }
        Ok(pdb)
    }

    /// Appends a record, an atom to `model` (0: the structure itself, `k`:
    /// model `k`, which must exist). UNKNOWN records are dropped.
    pub fn append(&mut self, record: Record, model: usize) -> Result<(), Error> {
        self.push(record, model, &mut |_| true)
    }

    fn push(
        &mut self,
        record: Record,
        model: usize,
        filter: &mut dyn FnMut(&Record) -> bool,
    ) -> Result<(), Error> {
        if model > self.models.len() {
            return Err(Error::Invalid("PDB model index is out of range".into()));
        }
        if record.kind() == RecordType::Unknown {
            return Ok(());
        }
        let index = self.records.len();
        if matches!(record.kind(), RecordType::Atom | RecordType::Hetatm) && filter(&record) {
            let xyz = record.as_atom().xyz;
            if model == 0 {
                self.atoms.push(index);
                self.matrix.push(xyz);
            } else {
                let m = &mut self.models[model - 1];
                m.atoms.push(index);
                m.matrix.push(xyz);
                m.model_num = i32::try_from(model).unwrap_or(i32::MAX);
            }
        }
        self.records.push(record);
        Ok(())
    }

    /// The first model with atoms, else the first model; `None` without
    /// models.
    fn first_model(&self) -> Option<usize> {
        if self.models.is_empty() {
            return None;
        }
        Some(
            self.models
                .iter()
                .position(|m| !m.atoms.is_empty())
                .unwrap_or(0),
        )
    }

    fn atom_indices(&self) -> &[usize] {
        match self.first_model() {
            Some(m) => &self.models[m].atoms,
            None => &self.atoms,
        }
    }

    /// The coordinate matrix: of the first model with atoms, if there are
    /// models.
    pub fn matrix(&self) -> &[Coord] {
        match self.first_model() {
            Some(m) => &self.models[m].matrix,
            None => &self.matrix,
        }
    }

    /// Sets the coordinates of the atoms [`Pdb::atoms`] returns, which must
    /// be as many as the matrix has columns.
    pub fn set_matrix(&mut self, m: &[Coord]) -> Result<&[Coord], Error> {
        let model = self.first_model();
        let (atoms, matrix) = match model {
            Some(k) => {
                let m = &mut self.models[k];
                (&m.atoms, &mut m.matrix)
            }
            None => (&self.atoms, &mut self.matrix),
        };
        if m.len() != atoms.len() {
            return Err(Error::Invalid(
                "PDB coordinate matrix dimensions do not match its atoms".into(),
            ));
        }
        for (&index, xyz) in atoms.iter().zip(m) {
            self.records[index].as_atom_mut().xyz = *xyz;
        }
        matrix.clear();
        matrix.extend_from_slice(m);
        Ok(matrix)
    }

    /// The models.
    pub fn models(&self) -> &[Model] {
        &self.models
    }

    /// The number of models.
    pub fn nmodels(&self) -> usize {
        self.models.len()
    }

    /// The atoms of model `k` (counted from 0, as in [`Pdb::models`]).
    pub fn model_atoms(&self, k: usize) -> impl Iterator<Item = &Record> {
        self.models[k].atoms.iter().map(|&i| &self.records[i])
    }

    /// Every record read or appended, in order (UNKNOWN records excepted).
    pub fn records(&self) -> &[Record] {
        &self.records
    }

    /// Every record, to change in place. Coordinates changed here do not
    /// reach [`Pdb::matrix`]; use [`Pdb::set_matrix`] for those.
    pub fn records_mut(&mut self) -> &mut [Record] {
        &mut self.records
    }

    /// The atoms of [`Pdb::atoms`], to change in place (the same caveat as
    /// [`Pdb::records_mut`] for coordinates).
    pub fn atoms_mut(&mut self) -> impl Iterator<Item = &mut Record> {
        let indices: &[usize] = match self.first_model() {
            Some(m) => &self.models[m].atoms,
            None => &self.atoms,
        };
        // indices ascend (atoms are appended in file order)
        let mut wanted = indices.iter().copied().peekable();
        self.records
            .iter_mut()
            .enumerate()
            .filter_map(move |(i, r)| {
                (wanted.peek() == Some(&i)).then(|| {
                    wanted.next();
                    r
                })
            })
    }

    /// The atoms: those of the first model with atoms, if there are models.
    pub fn atoms(&self) -> impl ExactSizeIterator<Item = &Record> {
        self.atom_indices().iter().map(|&i| &self.records[i])
    }

    /// The atom with this serial number (the first, if several).
    pub fn by_serial(&self, serial: i32) -> Result<&Record, Error> {
        self.atoms()
            .find(|a| a.as_atom().serial_num == serial)
            .ok_or_else(|| Error::AtomNotFound("Atom not found.".into()))
    }

    /// The atom with this serial number, if its name, residue name, chain
    /// and residue number match too.
    pub fn by_coord(&self, coord: &RecordCoord) -> Result<&Record, Error> {
        let record = self.by_serial(coord.serial_num)?;
        let atom = record.as_atom();
        if trim(&atom.name) == coord.atom_name
            && trim(&atom.residue.name) == coord.res_name
            && atom.residue.chain_id == coord.chain
            && atom.residue.seq_num == coord.res_num
        {
            Ok(record)
        } else {
            Err(Error::AtomNotFound("Atom not found.".into()))
        }
    }

    /// The mean coordinate of [`Pdb::matrix`].
    pub fn centroid(&self) -> Result<Coord, Error> {
        let m = self.matrix();
        if m.is_empty() {
            return Err(Error::Invalid(
                "Cannot calculate the centroid of an empty PDB".into(),
            ));
        }
        Ok(crate::linalg::rowwise_mean(m))
    }
}
