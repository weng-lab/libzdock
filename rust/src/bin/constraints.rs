// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! `constraints`: keeps the (M-)ZDOCK predictions whose poses satisfy every
//! distance constraint (port of `src/FilterConstraints.cpp`).

use libpdb::cli::{self, Opt};
use libpdb::{
    ConstraintType, Constraints, Error, LigandTransform, MultimerTransform, Pdb, Prediction, Zdock,
};
use std::ffi::OsString;
use std::path::PathBuf;
use std::process::ExitCode;

const USAGE: &str = "[options] <zdock output> <constraints file>\n\n  -r <filename>   receptor PDB filename; defaults to receptor in (M-)ZDOCK output\n  -l <filename>   ligand PDB filename; defaults to ligand in ZDOCK output\n";

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// The bounds: MAX constraints are (-1, d), MIN ones (d, f64::MAX).
fn bounds(c: &Constraints) -> Vec<(f64, f64)> {
    c.constraints()
        .iter()
        .map(|x| match x.constraint_type {
            ConstraintType::Max => (-1.0, x.distance),
            ConstraintType::Min => (x.distance, f64::MAX),
        })
        .collect()
}

fn not_found(e: &Error) -> Error {
    Error::Constraint(format!("Constraint Error: {e}"))
}

fn filter_mzdock(z: &Zdock, recfn: PathBuf, confn: &OsString) -> Result<Vec<Prediction>, Error> {
    let ccc = Constraints::read(confn)?;
    let structure = Pdb::read(recfn)?;
    if ccc.constraints().is_empty() {
        return Err(Error::Constraint("No constraints specified".into()));
    }
    let (mut s0, mut s1, mut s2) = (Pdb::new(), Pdb::new(), Pdb::new());
    for x in ccc.constraints() {
        let r1 = structure
            .by_coord(&x.rec_coord)
            .map_err(|e| not_found(&e))?
            .clone();
        let r2 = structure
            .by_coord(&x.lig_coord)
            .map_err(|e| not_found(&e))?
            .clone();
        s0.append(r2.clone(), 0)?; // one side
        s1.append(r1, 0)?; // the original
        s2.append(r2, 0)?; // the other side
    }
    let bounds = bounds(&ccc);
    let t = MultimerTransform::new(z)?;
    let other = usize::try_from(2 % t.symmetry()).unwrap_or(0);
    let mut kept = Vec::new();
    for p in z.predictions() {
        // compare poses p0 and p2 with pose p1 (the middle structure)
        let p0 = t.apply(s0.matrix(), p, 0)?;
        let p1 = t.apply(s1.matrix(), p, 1)?;
        let p2 = t.apply(s2.matrix(), p, other)?;
        let accepted = bounds.iter().enumerate().all(|(i, &(min, max))| {
            let d = distance(p1[i], p0[i]).min(distance(p1[i], p2[i]));
            !(d > max || d < min)
        });
        if accepted {
            kept.push(*p);
        }
    }
    Ok(kept)
}

fn filter_zdock(
    z: &Zdock,
    recfn: PathBuf,
    ligfn: PathBuf,
    confn: &OsString,
) -> Result<Vec<Prediction>, Error> {
    let ccc = Constraints::read(confn)?;
    let receptor = Pdb::read(recfn)?;
    let ligand = Pdb::read(ligfn)?;
    if ccc.constraints().is_empty() {
        return Err(Error::Constraint("No constraints specified".into()));
    }
    let (mut recatoms, mut ligatoms) = (Pdb::new(), Pdb::new());
    for x in ccc.constraints() {
        let r = receptor
            .by_coord(&x.rec_coord)
            .map_err(|e| not_found(&e))?
            .clone();
        let l = ligand
            .by_coord(&x.lig_coord)
            .map_err(|e| not_found(&e))?
            .clone();
        recatoms.append(r, 0)?;
        ligatoms.append(l, 0)?;
    }
    let bounds = bounds(&ccc);
    let t = LigandTransform::new(z)?;
    let mut kept = Vec::new();
    for p in z.predictions() {
        let pose = t.apply(ligatoms.matrix(), p);
        let accepted = bounds.iter().enumerate().all(|(i, &(min, max))| {
            let d = distance(pose[i], recatoms.matrix()[i]);
            !(d > max || d < min)
        });
        if accepted {
            kept.push(*p);
        }
    }
    Ok(kept)
}

fn run(
    zdockfn: &OsString,
    confn: &OsString,
    receptor: Option<&OsString>,
    ligand: Option<&OsString>,
) -> Result<Zdock, Error> {
    let mut z = Zdock::read(zdockfn)?;
    let recfn = match receptor {
        Some(r) => r.into(),
        None if z.is_mzdock() => cli::copath(zdockfn, &z.structure()?.filename)?,
        None => cli::copath(zdockfn, &z.receptor()?.filename)?,
    };
    let kept = if z.is_mzdock() {
        eprintln!("M-ZDOCK Constraints Filter");
        filter_mzdock(&z, recfn, confn)?
    } else {
        let ligfn = match ligand {
            Some(l) => l.into(),
            None => cli::copath(zdockfn, &z.ligand()?.filename)?,
        };
        eprintln!("ZDOCK Constraints Filter");
        filter_zdock(&z, recfn, ligfn, confn)?
    };
    *z.predictions_mut() = kept;
    Ok(z)
}

fn main() -> ExitCode {
    let prog = cli::program_name();
    let (opts, operands) = cli::getopt(&prog, &cli::arguments(), "hr:l:");
    let (mut receptor, mut ligand) = (None, None);
    for opt in &opts {
        match opt {
            Opt::Flag('r', Some(v)) => receptor = Some(v.clone()),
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
    let (zdockfn, confn) = match operands.as_slice() {
        [z, c, ..] => (z, c),
        [_] => return cli::fail(&prog, USAGE, "No constraints file specified."),
        [] => return cli::fail(&prog, USAGE, "No ZDOCK output file specified."),
    };
    let start = std::time::Instant::now();
    match run(zdockfn, confn, receptor.as_ref(), ligand.as_ref()) {
        Ok(z) => {
            let _ = cli::write_zdock(&mut std::io::stdout().lock(), &z);
            eprintln!("duration: {} sec", cli::seconds(cli::toc(start)));
            ExitCode::SUCCESS
        }
        Err(e) => cli::fail(&prog, USAGE, &e.to_string()),
    }
}
