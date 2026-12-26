// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! `createmultimer`: the subunits of M-ZDOCK prediction `-n` (all, or
//! component `-m`), each with its own chain ID and the monomer's serials
//! (port of `src/CreateMultimer.cpp`).

use libpdb::cli::{self, Opt};
use libpdb::tools::{self, CreateMultimer};
use std::io::Write;
use std::process::ExitCode;

const USAGE: &str = "[options] <zdock output>\n\n  -n <integer>    index of prediction in M-ZDOCK file (defaults to 1; the top prediction)\n  -r <filename>   structure PDB filename; defaults to structure in M-ZDOCK output\n  -m <mer>        component of multimer to output (all if not specified)\n  -a              return all records (by default only ATOM and HETATM are returned)\n";

fn main() -> ExitCode {
    let prog = cli::program_name();
    let (opts, operands) = cli::getopt(&prog, &cli::arguments(), "ahn:r:m:");
    let mut o = CreateMultimer::default();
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
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    let result = tools::createmultimer(&mut out, zdockfn, &o);
    let _ = out.flush();
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => cli::fail(&prog, USAGE, &e.to_string()),
    }
}
