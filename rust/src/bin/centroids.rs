// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! `centroids`: the ligand centroid of the top `-n` predictions as HETATM
//! records (port of `src/Centroids.cpp`). A negative `-n` means all, as the
//! C++ `size_t` conversion has it.

use libpdb::cli::{self, Opt};
use libpdb::tools::{self, Centroids};
use std::io::Write;
use std::os::unix::ffi::OsStrExt;
use std::process::ExitCode;

const USAGE: &str = "[options] <zdock output>\n\n  -n <integer>    number of centroids to generate (top-n) (defaults to 1; the top prediction)\n  -l <filename>   ligand PDB filename; defaults to receptor in ZDOCK output\n  -c <char>       chain id to use for output (defaults to 'Z')\n";

fn main() -> ExitCode {
    let prog = cli::program_name();
    let (opts, operands) = cli::getopt(&prog, &cli::arguments(), "hn:l:c:");
    let mut o = Centroids::default();
    for opt in &opts {
        match opt {
            Opt::Flag('c', Some(v)) => o.chain = v.as_bytes().first().copied().unwrap_or(0),
            Opt::Flag('n', Some(v)) => match cli::parse_int(v) {
                Ok(x) => o.n = x,
                Err(e) => return cli::fail(&prog, USAGE, &e.to_string()),
            },
            Opt::Flag('l', Some(v)) => o.ligand = Some(v.clone()),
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
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    let result = tools::centroids(&mut out, zdockfn, &o);
    let _ = out.flush();
    match result {
        Ok(()) => {
            eprintln!("duration: {} sec", cli::seconds(cli::toc(start)));
            ExitCode::SUCCESS
        }
        Err(e) => cli::fail(&prog, USAGE, &e.to_string()),
    }
}
