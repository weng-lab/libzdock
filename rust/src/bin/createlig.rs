// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! `createlig`: the ligand of prediction `-n` placed in the receptor frame,
//! with `-c` the receptor too (port of `src/CreateLigand.cpp`).

use libpdb::cli::{self, Opt};
use libpdb::{Error, LigandTransform, Pdb, Zdock};
use std::ffi::OsString;
use std::io::Write;
use std::process::ExitCode;

const USAGE: &str = "[options] <zdock output>\n\n  -n <integer>    index of prediction in ZDOCK file (defaults to 1; the top prediction)\n  -c              create complex; by default only ligand is created\n  -r <filename>   receptor PDB filename; defaults to receptor in ZDOCK output\n  -l <filename>   ligand PDB filename; defaults to ligand in ZDOCK output\n  -a              return all records (by default only ATOM and HETATM are returned)\n";

struct Options {
    n: u64,
    ligand: Option<OsString>,
    receptor: Option<OsString>,
    complex: bool,
    all: bool,
}

fn write(out: &mut impl Write, pdb: &Pdb, all: bool) {
    let _ = if all {
        cli::write_records(out, pdb.records())
    } else {
        cli::write_records(out, pdb.atoms())
    };
}

fn create(zdockfn: &OsString, o: &Options) -> Result<(), Error> {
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
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    write(&mut out, &lig, o.all);
    if let Some(rec) = rec {
        write(&mut out, &rec, o.all);
    }
    let _ = out.flush();
    Ok(())
}

fn main() -> ExitCode {
    let prog = cli::program_name();
    let (opts, operands) = cli::getopt(&prog, &cli::arguments(), "achn:l:r:");
    let mut o = Options {
        n: 1,
        ligand: None,
        receptor: None,
        complex: false,
        all: false,
    };
    for opt in &opts {
        match opt {
            Opt::Flag('a', _) => o.all = true,
            Opt::Flag('c', _) => o.complex = true,
            #[allow(clippy::cast_sign_loss)]
            Opt::Flag('n', Some(v)) => match cli::parse_int(v) {
                Ok(x) => o.n = i64::from(x) as u64, // int to size_t: negative wraps
                Err(e) => return cli::fail(&prog, USAGE, &e.to_string()),
            },
            Opt::Flag('l', Some(v)) => o.ligand = Some(v.clone()),
            Opt::Flag('r', Some(v)) => o.receptor = Some(v.clone()),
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
