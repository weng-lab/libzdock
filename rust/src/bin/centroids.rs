// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! `centroids`: the ligand centroid of the top `-n` predictions as HETATM
//! records (port of `src/Centroids.cpp`). A negative `-n` means all, as the
//! C++ `size_t` conversion has it.

use libpdb::cli::{self, Opt};
use libpdb::{Error, LigandTransform, Pdb, Record, RecordType, Zdock};
use std::ffi::OsString;
use std::io::Write;
use std::os::unix::ffi::OsStrExt;
use std::process::ExitCode;

const USAGE: &str = "[options] <zdock output>\n\n  -n <integer>    number of centroids to generate (top-n) (defaults to 1; the top prediction)\n  -l <filename>   ligand PDB filename; defaults to receptor in ZDOCK output\n  -c <char>       chain id to use for output (defaults to 'Z')\n";

fn centroids(
    zdockfn: &OsString,
    ligand: Option<&OsString>,
    n: i32,
    chain: u8,
) -> Result<(), Error> {
    let z = Zdock::read(zdockfn)?;
    #[allow(clippy::cast_sign_loss)]
    let n = i64::from(n) as u64; // int to size_t: negative wraps to "all"
    if n < 1 {
        return Err(Error::Invalid(format!(
            "Invalid prediction; valid range 1 - {}",
            z.npredictions()
        )));
    }
    let n = usize::try_from(n)
        .unwrap_or(usize::MAX)
        .min(z.npredictions());
    let ligfn = match ligand {
        Some(l) => l.into(),
        None => cli::copath(zdockfn, &z.ligand()?.filename)?,
    };
    let lig = Pdb::read(ligfn)?;
    let centroid = lig.centroid()?;
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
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
            atom.residue.chain_id = char::from(chain);
            atom.residue.seq_num = number;
            atom.residue.insert_code = '\0';
            atom.xyz = pose;
            atom.occupancy = Some(1.0);
            atom.temp_factor = Some(0.0);
            atom.element = "N".into();
            atom.charge = String::new();
            let _ = cli::write_records(&mut out, [&record]);
        }
    }
    let _ = out.flush();
    Ok(())
}

fn main() -> ExitCode {
    let prog = cli::program_name();
    let (opts, operands) = cli::getopt(&prog, &cli::arguments(), "hn:l:c:");
    let (mut n, mut ligand, mut chain) = (1, None, b'Z');
    for opt in &opts {
        match opt {
            Opt::Flag('c', Some(v)) => chain = v.as_bytes().first().copied().unwrap_or(0),
            Opt::Flag('n', Some(v)) => match cli::parse_int(v) {
                Ok(x) => n = x,
                Err(e) => return cli::fail(&prog, USAGE, &e.to_string()),
            },
            Opt::Flag('l', Some(v)) => ligand = Some(v.clone()),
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
    let start = std::time::Instant::now();
    match centroids(zdockfn, ligand.as_ref(), n, chain) {
        Ok(()) => {
            eprintln!("duration: {} sec", cli::seconds(cli::toc(start)));
            ExitCode::SUCCESS
        }
        Err(e) => cli::fail(&prog, USAGE, &e.to_string()),
    }
}
