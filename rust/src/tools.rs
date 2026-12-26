// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! The structure tools as library calls: `createlig`, `centroids` and
//! `createmultimer` write to any [`Write`] what the command-line tools print
//! on stdout, and return the error the tools would report. The binaries in
//! `src/bin/` parse their options and call these; a caller in another
//! program (the ZDOCK server) gets the same bytes without a subprocess.

use crate::cli;
use crate::{Error, LigandTransform, MultimerTransform, Pdb, Record, RecordType, Zdock};
use std::ffi::OsString;
use std::io::Write;

/// `createlig`'s options (the tool's defaults from [`Default`]).
#[derive(Clone, Debug)]
pub struct CreateLig {
    /// `-n`: the prediction, from 1 (a negative `-n` wraps, as `size_t`).
    pub n: u64,
    /// `-l`: the ligand PDB; else the one the ZDOCK header names.
    pub ligand: Option<OsString>,
    /// `-r`: the receptor PDB (with `complex`); else the header's.
    pub receptor: Option<OsString>,
    /// `-c`: the receptor after the ligand.
    pub complex: bool,
    /// `-a`: every record, not only ATOM and HETATM.
    pub all: bool,
}

impl Default for CreateLig {
    fn default() -> Self {
        CreateLig {
            n: 1,
            ligand: None,
            receptor: None,
            complex: false,
            all: false,
        }
    }
}

/// `centroids`' options.
#[derive(Clone, Debug)]
pub struct Centroids {
    /// `-n`: the top predictions to place (negative: all).
    pub n: i32,
    /// `-l`: the ligand PDB; else the one the ZDOCK header names.
    pub ligand: Option<OsString>,
    /// `-c`: the chain ID of the records written.
    pub chain: u8,
}

impl Default for Centroids {
    fn default() -> Self {
        Centroids {
            n: 1,
            ligand: None,
            chain: b'Z',
        }
    }
}

/// `createmultimer`'s options.
#[derive(Clone, Debug)]
pub struct CreateMultimer {
    /// `-n`: the prediction, from 1 (a negative `-n` wraps, as `size_t`).
    pub n: u64,
    /// `-m`: the one component to write; -1 for all.
    pub mer: i32,
    /// `-r`: the monomer PDB; else the one the M-ZDOCK header names.
    pub structure: Option<OsString>,
    /// `-a`: every record, not only ATOM and HETATM.
    pub all: bool,
}

impl Default for CreateMultimer {
    fn default() -> Self {
        CreateMultimer {
            n: 1,
            mer: -1,
            structure: None,
            all: false,
        }
    }
}

fn write_pdb(out: &mut dyn Write, pdb: &Pdb, all: bool) {
    let _ = if all {
        cli::write_records(out, pdb.records())
    } else {
        cli::write_records(out, pdb.atoms())
    };
}

/// `createlig`: the ligand of prediction `n` placed in the receptor frame
/// (port of `src/CreateLigand.cpp`), and with `complex` the receptor after it.
pub fn createlig(out: &mut dyn Write, zdockfn: &OsString, o: &CreateLig) -> Result<(), Error> {
    let z = Zdock::read(zdockfn)?;
    let count = z.npredictions();
    if o.n < 1 || o.n > count as u64 {
        return Err(Error::Invalid(format!(
            "Invalid prediction; valid range 1 - {count}"
        )));
    }
    let pred = z.predictions()[usize::try_from(o.n - 1).unwrap_or(0)];
    let ligfn = match &o.ligand {
        Some(l) => l.into(),
        None => cli::copath(zdockfn, &z.ligand()?.filename)?,
    };
    let mut lig = Pdb::read(ligfn)?;
    let transform = LigandTransform::new(&z)?;
    let placed = transform.apply(lig.matrix(), &pred);
    lig.set_matrix(&placed)?;
    let rec = if o.complex {
        let recfn = match &o.receptor {
            Some(r) => r.into(),
            None => cli::copath(zdockfn, &z.receptor()?.filename)?,
        };
        Some(Pdb::read(recfn)?)
    } else {
        None
    };
    write_pdb(out, &lig, o.all);
    if let Some(rec) = rec {
        write_pdb(out, &rec, o.all);
    }
    let _ = out.flush();
    Ok(())
}

/// `centroids`: the ligand centroid of the top `n` predictions as HETATM
/// records (port of `src/Centroids.cpp`). A negative `n` means all, as the
/// C++ `size_t` conversion has it.
pub fn centroids(out: &mut dyn Write, zdockfn: &OsString, o: &Centroids) -> Result<(), Error> {
    let z = Zdock::read(zdockfn)?;
    #[allow(clippy::cast_sign_loss)]
    let n = i64::from(o.n) as u64; // int to size_t: negative wraps to "all"
    if n < 1 {
        return Err(Error::Invalid(format!(
            "Invalid prediction; valid range 1 - {}",
            z.npredictions()
        )));
    }
    let n = usize::try_from(n)
        .unwrap_or(usize::MAX)
        .min(z.npredictions());
    let ligfn = match &o.ligand {
        Some(l) => l.into(),
        None => cli::copath(zdockfn, &z.ligand()?.filename)?,
    };
    let lig = Pdb::read(ligfn)?;
    let centroid = lig.centroid()?;
    if n > 0 {
        let transform = LigandTransform::new(&z)?;
        for (i, pred) in z.predictions()[..n].iter().enumerate() {
            let pose = transform.apply(&[centroid], pred)[0];
            let mut record = Record::new(RecordType::Hetatm);
            let atom = record.as_atom_mut();
            let number = i32::try_from(i + 1).unwrap_or(i32::MAX);
            atom.serial_num = number;
            atom.name = "N".into();
            atom.alt_loc = '\0';
            atom.residue.name = "HOH".into();
            atom.residue.chain_id = char::from(o.chain);
            atom.residue.seq_num = number;
            atom.residue.insert_code = '\0';
            atom.xyz = pose;
            atom.occupancy = Some(1.0);
            atom.temp_factor = Some(0.0);
            atom.element = "N".into();
            atom.charge = String::new();
            let _ = cli::write_records(out, [&record]);
        }
    }
    let _ = out.flush();
    Ok(())
}

/// Places one component, renames its chains, and writes it.
fn write_component(
    out: &mut dyn Write,
    rec: &mut Pdb,
    placed: &[[f64; 3]],
    chain: char,
    all: bool,
) -> Result<(), Error> {
    rec.set_matrix(placed)?;
    let mut emit = |r: &mut Record| {
        if matches!(r.kind(), RecordType::Atom | RecordType::Hetatm) {
            r.as_atom_mut().residue.chain_id = chain;
        }
        let _ = cli::write_records(out, [&*r]);
    };
    if all {
        rec.records_mut().iter_mut().for_each(&mut emit);
    } else {
        rec.atoms_mut().for_each(&mut emit);
    }
    Ok(())
}

/// `createmultimer`: the subunits of M-ZDOCK prediction `n` (all, or
/// component `mer`), each with its own chain ID and the monomer's serials
/// (port of `src/CreateMultimer.cpp`).
pub fn createmultimer(
    out: &mut dyn Write,
    zdockfn: &OsString,
    o: &CreateMultimer,
) -> Result<(), Error> {
    let z = Zdock::read(zdockfn)?;
    let count = z.npredictions();
    if o.n < 1 || o.n > count as u64 {
        return Err(Error::Invalid(format!(
            "Invalid prediction; valid range 1 - {count}"
        )));
    }
    let symmetry = z.symmetry()?;
    let chains = MultimerTransform::CHAINS.len() as i32;
    if o.mer < -1 || o.mer >= symmetry || o.mer >= chains || (o.mer == -1 && symmetry > chains) {
        return Err(Error::Invalid(format!(
            "Invalid component; valid range 0 - {}",
            symmetry - 1
        )));
    }
    let pred = z.predictions()[usize::try_from(o.n - 1).unwrap_or(0)];
    let recfn = match &o.structure {
        Some(r) => r.into(),
        None => cli::copath(zdockfn, &z.structure()?.filename)?,
    };
    let mut rec = Pdb::read(recfn)?;
    let transform = MultimerTransform::new(&z)?;
    let monomer = rec.matrix().to_vec();
    let chain = |i: usize| char::from(MultimerTransform::CHAINS.as_bytes()[i]);
    let components: Vec<usize> = match usize::try_from(o.mer) {
        Ok(m) => vec![m],
        Err(_) => (0..usize::try_from(symmetry).unwrap_or(0)).collect(),
    };
    for i in components {
        let placed = transform.apply(&monomer, &pred, i)?;
        write_component(out, &mut rec, &placed, chain(i), o.all)?;
    }
    let _ = out.flush();
    Ok(())
}
