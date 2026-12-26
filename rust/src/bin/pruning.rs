// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! `pruning`: greedy RMSD clustering of the predictions on the structure's
//! CA atoms; keeps each cluster's first member, or with `-C` every
//! prediction with its cluster number as the score (port of
//! `src/Pruning.cpp`).

use libpdb::cli::{self, Opt};
use libpdb::{Error, LigandTransform, MultimerTransform, Pdb, Zdock};
use std::ffi::OsString;
use std::io::Write;
use std::path::PathBuf;
use std::process::ExitCode;

const USAGE: &str = "[options] <zdock output>\n\n  -c <double>     cutoff RMSD (defaults to 16.00)\n  -C              return all prediction, but with score replaced by\n                  cluster number.\n  -l <filename>   structure PDB filename; defaults to ligand in ZDOCK\n";

/// The sum of squared differences of two flat coordinate arrays.
fn squared_distance(a: &[f64], b: &[f64]) -> f64 {
    let mut acc = [0.0; 4];
    let (ca, cb) = (a.chunks_exact(4), b.chunks_exact(4));
    let (ra, rb) = (ca.remainder(), cb.remainder());
    for (x, y) in ca.zip(cb) {
        for k in 0..4 {
            let d = x[k] - y[k];
            acc[k] += d * d;
        }
    }
    let tail: f64 = ra.iter().zip(rb).map(|(x, y)| (x - y) * (x - y)).sum();
    (acc[0] + acc[1]) + (acc[2] + acc[3]) + tail
}

fn flat(m: Vec<[f64; 3]>) -> Vec<f64> {
    m.into_iter().flatten().collect()
}

fn prune(
    z: &mut Zdock,
    strucfn: PathBuf,
    cutoff: f64,
    clusters_as_score: bool,
) -> Result<(), Error> {
    let mzdock = z.is_mzdock();
    let kind = if mzdock { "M-ZDOCK" } else { "ZDOCK" };
    eprintln!(
        "Pruning for {kind}; cutoff: {}",
        libpdb::cli::fixed(cutoff, 2)
    );
    let pdb = Pdb::read_filtered(strucfn, |r| {
        r.as_atom().name.trim_matches(cli::is_space) == "CA"
    })?;
    #[allow(clippy::cast_precision_loss)]
    let size = pdb.matrix().len() as f64;
    let v = z.predictions().to_vec();
    let n = v.len();
    // every pose up front ("left" and "right" side for M-ZDOCK)
    let (poses0, poses1): (Vec<Vec<f64>>, Vec<Vec<f64>>) = if mzdock {
        let t = MultimerTransform::new(z)?;
        let other = usize::try_from(2 % t.symmetry()).unwrap_or(0);
        let mut left = Vec::with_capacity(n);
        let mut right = Vec::with_capacity(n);
        for p in &v {
            left.push(flat(t.apply(pdb.matrix(), p, 0)?));
            right.push(flat(t.apply(pdb.matrix(), p, other)?));
        }
        (left, right)
    } else {
        let t = LigandTransform::new(z)?;
        (
            v.iter().map(|p| flat(t.apply(pdb.matrix(), p))).collect(),
            Vec::new(),
        )
    };
    let rmsd = |a: &[f64], b: &[f64]| (squared_distance(a, b) / size).sqrt();
    let mut label = vec![0i32; n];
    let (mut clusters, mut assigned) = (0i32, 0usize);
    let mut kept = Vec::new();
    let spinner = ['|', '/', '-', '\\'];
    let mut spins = 0usize;
    let mut err = std::io::stderr().lock();
    for i in 0..n {
        if i % 100 == 0 {
            spins += 1;
            #[allow(clippy::cast_precision_loss)]
            let percent = 100.0 * assigned as f64 / n as f64;
            let _ = write!(
                err,
                "\r{} prediction: {i}, clusters: {clusters} ({}%)",
                spinner[spins % 4],
                libpdb::cli::fixed(percent, 2)
            );
            let _ = err.flush();
        }
        if label[i] != 0 {
            continue;
        }
        label[i] = clusters + 1;
        assigned += 1;
        let mut seed = v[i];
        if clusters_as_score {
            seed.score = f64::from(label[i]);
        }
        kept.push(seed);
        for j in i + 1..n {
            if label[j] != 0 {
                continue;
            }
            let d = if mzdock {
                rmsd(&poses0[i], &poses0[j]).min(rmsd(&poses0[i], &poses1[j]))
            } else {
                rmsd(&poses0[i], &poses0[j])
            };
            if d < cutoff {
                label[j] = clusters + 1;
                assigned += 1;
                if clusters_as_score {
                    let mut member = v[j];
                    member.score = f64::from(label[j]);
                    kept.push(member);
                }
            }
        }
        clusters += 1;
    }
    let _ = writeln!(err, "\r- prediction: {n}, clusters: {clusters} (100.00%)");
    *z.predictions_mut() = kept;
    Ok(())
}

fn run(
    zdockfn: &OsString,
    structure: Option<&OsString>,
    cutoff: f64,
    clusters: bool,
) -> Result<Zdock, Error> {
    let mut z = Zdock::read(zdockfn)?;
    let strucfn = match structure {
        Some(s) => s.into(),
        None if z.is_mzdock() => cli::copath(zdockfn, &z.structure()?.filename)?,
        None => cli::copath(zdockfn, &z.ligand()?.filename)?,
    };
    prune(&mut z, strucfn, cutoff, clusters)?;
    Ok(z)
}

fn main() -> ExitCode {
    let prog = cli::program_name();
    let (opts, operands) = cli::getopt(&prog, &cli::arguments(), "hc:l:C");
    let (mut cutoff, mut structure, mut clusters) = (16.0, None, false);
    for opt in &opts {
        match opt {
            Opt::Flag('c', Some(v)) => match cli::parse_double(v) {
                Ok(x) => cutoff = x,
                Err(e) => return cli::fail(&prog, USAGE, &e.to_string()),
            },
            Opt::Flag('l', Some(v)) => structure = Some(v.clone()),
            Opt::Flag('C', _) => clusters = true,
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
    match run(zdockfn, structure.as_ref(), cutoff, clusters) {
        Ok(z) => {
            let _ = cli::write_zdock(&mut std::io::stdout().lock(), &z);
            eprintln!("duration: {} sec", cli::seconds(cli::toc(start)));
            ExitCode::SUCCESS
        }
        Err(e) => cli::fail(&prog, USAGE, &e.to_string()),
    }
}
