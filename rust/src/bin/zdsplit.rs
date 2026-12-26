// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! `zdsplit`: splits (M-)ZDOCK output into files of `-n` predictions each,
//! named `<prefix>aaaa`, `<prefix>aaab`, ... (port of `src/Split.cpp`).

use libpdb::cli::{self, Opt};
use libpdb::{Error, Zdock};
use std::ffi::OsString;
use std::io::Write;
use std::os::unix::ffi::{OsStrExt, OsStringExt};
use std::process::ExitCode;

const USAGE: &str = "[options] <zdock output>\n\n  -n <integer>    chunk size (defaults to input size)\n  -p <string>     output filename prefix (defaults to \"zdsplit.\")\n";

/// The chunk suffix: `i` in base 26 over four letters, `aaaa` first.
fn suffix(i: u64) -> Result<String, Error> {
    if i >= 26u64.pow(4) {
        return Err(Error::Invalid("Too many output chunks".into()));
    }
    let letter = |k: u32| char::from(b'a' + u8::try_from(i / 26u64.pow(k) % 26).unwrap_or(0));
    Ok([3, 2, 1, 0].map(letter).iter().collect())
}

fn split(zdockfn: &OsString, chunksize: i32, prefix: &[u8]) -> Result<(), Error> {
    let z = Zdock::read(zdockfn)?;
    let chunksize = if chunksize == -1 {
        // the C++ narrows the count to int
        #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
        let n = z.npredictions() as i32;
        n
    } else {
        chunksize
    };
    if chunksize <= 0 {
        return Err(Error::Invalid(
            "Chunk size must be greater than zero".into(),
        ));
    }
    let size = usize::try_from(chunksize).unwrap_or(usize::MAX);
    let mut chunk = z.clone();
    for (index, part) in z.predictions().chunks(size).enumerate() {
        *chunk.predictions_mut() = part.to_vec();
        let name = [prefix, suffix(index as u64)?.as_bytes()].concat();
        let path = OsString::from_vec(name);
        let mut file = std::fs::File::create(&path).map_err(|_| {
            Error::Invalid(format!(
                "Error opening output file '{}'.",
                path.to_string_lossy()
            ))
        })?;
        let mut text = chunk.to_bytes();
        text.push(b'\n');
        let _ = file.write_all(&text);
    }
    Ok(())
}

fn main() -> ExitCode {
    let prog = cli::program_name();
    let (opts, operands) = cli::getopt(&prog, &cli::arguments(), "hn:p:");
    let mut prefix = b"zdsplit.".to_vec();
    let mut chunksize = -1;
    for opt in &opts {
        match opt {
            Opt::Flag('n', Some(v)) => match cli::parse_int(v) {
                Ok(n) => chunksize = n,
                Err(e) => return cli::fail(&prog, USAGE, &e.to_string()),
            },
            Opt::Flag('p', Some(v)) => prefix = v.as_bytes().to_vec(),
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
    match split(zdockfn, chunksize, &prefix) {
        Ok(()) => {
            eprintln!("duration: {} sec", cli::seconds(cli::toc(start)));
            ExitCode::SUCCESS
        }
        Err(e) => cli::fail(&prog, USAGE, &e.to_string()),
    }
}
