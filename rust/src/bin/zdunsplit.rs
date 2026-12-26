// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! `zdunsplit`: joins (M-)ZDOCK output files: the first file's header and
//! every file's predictions, in order (port of `src/UnSplit.cpp`).

use libpdb::cli::{self, Opt};
use libpdb::{Error, Zdock};
use std::ffi::OsString;
use std::process::ExitCode;

const USAGE: &str = "<zdock output> [file] [...]\n\n";

fn unsplit(files: &[OsString]) -> Result<Zdock, Error> {
    let mut z = Zdock::read(&files[0])?;
    for file in &files[1..] {
        let more = Zdock::read(file)?;
        z.predictions_mut().extend_from_slice(more.predictions());
    }
    Ok(z)
}

fn main() -> ExitCode {
    let prog = cli::program_name();
    let (opts, files) = cli::getopt(&prog, &cli::arguments(), "h");
    // "h" is the only option: the first option decides
    if let Some(opt) = opts.first() {
        if let Opt::Flag('h', _) = opt {
            cli::usage(&prog, USAGE, None);
            return ExitCode::SUCCESS;
        }
        opt.report();
        cli::usage(&prog, USAGE, None);
        return ExitCode::from(1);
    }
    if files.is_empty() {
        return cli::fail(&prog, USAGE, "No ZDOCK output file(s) specified.");
    }
    let start = std::time::Instant::now();
    match unsplit(&files) {
        Ok(z) => {
            let _ = cli::write_zdock(&mut std::io::stdout().lock(), &z);
            eprintln!("duration: {} sec", cli::seconds(cli::toc(start)));
            ExitCode::SUCCESS
        }
        Err(e) => cli::fail(&prog, USAGE, &e.to_string()),
    }
}
