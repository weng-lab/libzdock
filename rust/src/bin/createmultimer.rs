// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! `createmultimer`: the subunits of M-ZDOCK prediction `-n` (all, or
//! component `-m`), each with its own chain ID and the monomer's serials
//! (port of `src/CreateMultimer.cpp`).

use libpdb::cli::{self, Opt};
use libpdb::{Error, MultimerTransform, Pdb, RecordType, Zdock};
use std::ffi::OsString;
use std::io::Write;
use std::process::ExitCode;

const USAGE: &str = "[options] <zdock output>\n\n  -n <integer>    index of prediction in M-ZDOCK file (defaults to 1; the top prediction)\n  -r <filename>   structure PDB filename; defaults to structure in M-ZDOCK output\n  -m <mer>        component of multimer to output (all if not specified)\n  -a              return all records (by default only ATOM and HETATM are returned)\n";

struct Options {
    n: u64,
    mer: i32,
    structure: Option<OsString>,
    all: bool,
}

/// Places component `i`, renames its chains, and writes it.
fn write_component(
    out: &mut impl Write,
    rec: &mut Pdb,
    placed: &[[f64; 3]],
    chain: char,
    all: bool,
) -> Result<(), Error> {
    rec.set_matrix(placed)?;
    let mut emit = |r: &mut libpdb::Record| {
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

fn create(zdockfn: &OsString, o: &Options) -> Result<(), Error> {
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
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    let components: Vec<usize> = match usize::try_from(o.mer) {
        Ok(m) => vec![m],
        Err(_) => (0..usize::try_from(symmetry).unwrap_or(0)).collect(),
    };
    for i in components {
        let placed = transform.apply(&monomer, &pred, i)?;
        write_component(&mut out, &mut rec, &placed, chain(i), o.all)?;
    }
    let _ = out.flush();
    Ok(())
}

fn main() -> ExitCode {
    let prog = cli::program_name();
    let (opts, operands) = cli::getopt(&prog, &cli::arguments(), "ahn:r:m:");
    let mut o = Options {
        n: 1,
        mer: -1,
        structure: None,
        all: false,
    };
    for opt in &opts {
        match opt {
            Opt::Flag('a', _) => o.all = true,
            Opt::Flag('m', Some(v)) => match cli::parse_int(v) {
                Ok(x) => o.mer = x,
                Err(e) => return cli::fail(&prog, USAGE, &e.to_string()),
            },
            #[allow(clippy::cast_sign_loss)]
            Opt::Flag('n', Some(v)) => match cli::parse_int(v) {
                Ok(x) => o.n = i64::from(x) as u64, // int to size_t: negative wraps
                Err(e) => return cli::fail(&prog, USAGE, &e.to_string()),
            },
            Opt::Flag('r', Some(v)) => o.structure = Some(v.clone()),
            Opt::Flag('h', _) => {
                cli::usage(&prog, USAGE, None);
                return ExitCode::SUCCESS;
            }
            _ => {
                opt.report();
                cli::usage(&prog, USAGE, None);
                return ExitCode::from(1);
            }
        }
    }
    let Some(zdockfn) = operands.first() else {
        return cli::fail(&prog, USAGE, "No ZDOCK output file specified.");
    };
    match create(zdockfn, &o) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => cli::fail(&prog, USAGE, &e.to_string()),
    }
}
