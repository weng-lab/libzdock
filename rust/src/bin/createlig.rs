// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! `createlig`: the ligand of prediction `-n` placed in the receptor frame,
//! with `-c` the receptor too (port of `src/CreateLigand.cpp`).

use libpdb::cli::{self, Opt};
use libpdb::tools::{self, CreateLig};
use std::io::Write;
use std::process::ExitCode;

const USAGE: &str = "[options] <zdock output>\n\n  -n <integer>    index of prediction in ZDOCK file (defaults to 1; the top prediction)\n  -c              create complex; by default only ligand is created\n  -r <filename>   receptor PDB filename; defaults to receptor in ZDOCK output\n  -l <filename>   ligand PDB filename; defaults to ligand in ZDOCK output\n  -a              return all records (by default only ATOM and HETATM are returned)\n";

fn main() -> ExitCode {
    let prog = cli::program_name();
    let (opts, operands) = cli::getopt(&prog, &cli::arguments(), "achn:l:r:");
    let mut o = CreateLig::default();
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
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    let result = tools::createlig(&mut out, zdockfn, &o);
    let _ = out.flush();
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => cli::fail(&prog, USAGE, &e.to_string()),
    }
}
