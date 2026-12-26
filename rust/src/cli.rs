// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! What the command-line tools (`src/bin/`) share, ported from the C++
//! tools and `Utils.hpp`: GNU `getopt` option scanning, `parseInt` and
//! `parseDouble`, `realpath` and `copath`, the usage and error output, and
//! record and ZDOCK output.

use crate::cscan::is_c_space;
use crate::error::Error;
use crate::record::Record;
use crate::zdock::Zdock;
use std::ffi::{OsStr, OsString};
use std::io::Write;
use std::os::unix::ffi::{OsStrExt, OsStringExt};
use std::path::PathBuf;

/// One result of option scanning.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Opt {
    /// An option, with its argument when it takes one.
    Flag(char, Option<OsString>),
    /// An unknown option or a missing argument, with glibc's message: the
    /// tool prints it when it reaches it ([`Opt::report`]), then its usage,
    /// and exits with 1.
    Bad(String),
}

/// GNU `getopt` over `args` (without the program name) for `optstring`
/// (`"hn:p:"`): the options in order, stopping after the first bad one,
/// and the operands in order. Like glibc, it permutes, so operands may come
/// before options; `--` ends the options, and a lone `-` is an operand.
pub fn getopt(prog: &str, args: &[OsString], optstring: &str) -> (Vec<Opt>, Vec<OsString>) {
    let takes = |c: u8| -> Option<bool> {
        let spec = optstring.as_bytes();
        let i = spec.iter().position(|&s| s == c && c != b':')?;
        Some(spec.get(i + 1) == Some(&b':'))
    };
    let mut opts = Vec::new();
    let mut operands = Vec::new();
    let mut i = 0;
    while i < args.len() {
        let arg = args[i].as_bytes();
        i += 1;
        if arg == b"--" {
            operands.extend(args[i..].iter().cloned());
            break;
        }
        if arg.len() < 2 || arg[0] != b'-' {
            operands.push(OsString::from_vec(arg.to_vec()));
            continue;
        }
        let mut k = 1;
        while k < arg.len() {
            let c = arg[k];
            k += 1;
            match takes(c) {
                None => {
                    opts.push(Opt::Bad(format!(
                        "{prog}: invalid option -- '{}'",
                        char::from(c)
                    )));
                    return (opts, operands);
                }
                Some(false) => opts.push(Opt::Flag(char::from(c), None)),
                Some(true) => {
                    let value = if k < arg.len() {
                        arg[k..].to_vec()
                    } else if i < args.len() {
                        i += 1;
                        args[i - 1].as_bytes().to_vec()
                    } else {
                        opts.push(Opt::Bad(format!(
                            "{prog}: option requires an argument -- '{}'",
                            char::from(c)
                        )));
                        return (opts, operands);
                    };
                    opts.push(Opt::Flag(char::from(c), Some(OsString::from_vec(value))));
                    break;
                }
            }
        }
    }
    (opts, operands)
}

impl Opt {
    /// Prints a bad option's glibc message (nothing for a good one).
    pub fn report(&self) {
        if let Opt::Bad(message) = self {
            eprintln!("{message}");
        }
    }
}

/// Prints the usage with an error and returns exit status 1.
pub fn fail(prog: &str, text: &str, err: &str) -> std::process::ExitCode {
    usage(prog, text, Some(err));
    std::process::ExitCode::from(1)
}

fn lossy(s: &OsStr) -> String {
    s.to_string_lossy().into_owned()
}

/// `Utils::parseInt`: `std::stoi` over the whole text (leading whitespace
/// and a sign allowed, nothing after the digits, within `int`).
pub fn parse_int(value: &OsStr) -> Result<i32, Error> {
    let bad = || Error::Invalid(format!("Invalid numeric option '{}'", lossy(value)));
    let s = value.as_bytes();
    let start = s.iter().take_while(|&&b| is_c_space(b)).count();
    let body = &s[start..];
    let unsigned = match body.first() {
        Some(b'+' | b'-') => &body[1..],
        _ => body,
    };
    if unsigned.is_empty() || !unsigned.iter().all(u8::is_ascii_digit) {
        return Err(bad());
    }
    std::str::from_utf8(body)
        .ok()
        .and_then(|t| t.parse().ok())
        .ok_or_else(bad)
}

/// `Utils::parseDouble`: `std::stod` over the whole text, which must be one
/// `strtod` number (decimal, hex, `inf`, `nan`) without a range error.
pub fn parse_double(value: &OsStr) -> Result<f64, Error> {
    let bad = || Error::Invalid(format!("Invalid numeric option '{}'", lossy(value)));
    let s = value.as_bytes();
    let start = s.iter().take_while(|&&b| is_c_space(b)).count();
    let (number, used) = crate::cscan::strtod_prefix(&s[start..]).ok_or_else(bad)?;
    if start + used != s.len() {
        return Err(bad());
    }
    Ok(number)
}

/// `realpath(3)`.
pub fn realpath(file: &[u8]) -> Result<Vec<u8>, Error> {
    std::fs::canonicalize(OsStr::from_bytes(file))
        .map(|p| p.into_os_string().into_vec())
        .map_err(|_| {
            Error::Path(format!(
                "realpath not found for '{}'",
                String::from_utf8_lossy(file)
            ))
        })
}

/// `Utils::dirname`: up to and including the last `/` (but a trailing `/`
/// is dropped, as in C++), or nothing.
fn dirname(path: &[u8]) -> &[u8] {
    match path.iter().rposition(|&b| b == b'/') {
        Some(p) => &path[..(p + 1).min(path.len() - 1)],
        None => b"",
    }
}

/// `Utils::copath`: `file` as given when absolute, else relative to the
/// directory of `path`; resolved with `realpath`.
pub fn copath(path: &OsStr, file: &[u8]) -> Result<PathBuf, Error> {
    if file.is_empty() {
        return Err(Error::Path("Cannot resolve an empty path".into()));
    }
    let joined = if file[0] == b'/' {
        file.to_vec()
    } else {
        [dirname(path.as_bytes()), file].concat()
    };
    Ok(PathBuf::from(OsString::from_vec(realpath(&joined)?)))
}

/// The tools' `usage(cmd, err)`: `Error: <err>` and a blank line when
/// there is an error, then the usage text, all on stderr.
pub fn usage(prog: &str, text: &str, err: Option<&str>) {
    let mut e = std::io::stderr().lock();
    if let Some(err) = err {
        let _ = write!(e, "Error: {err}\n\n");
    }
    let _ = writeln!(e, "usage: {prog} {text}");
}

/// A record line as bytes (records hold Latin-1 text, one char per byte).
pub fn record_bytes(record: &Record) -> Vec<u8> {
    record
        .chars()
        .chars()
        .map(|c| u8::try_from(u32::from(c)).unwrap_or(b'?'))
        .collect()
}

/// Writes records, one per line.
pub fn write_records<'a>(
    out: &mut (impl Write + ?Sized),
    records: impl IntoIterator<Item = &'a Record>,
) -> std::io::Result<()> {
    for r in records {
        out.write_all(&record_bytes(r))?;
        out.write_all(b"\n")?;
    }
    Ok(())
}

/// Writes a ZDOCK file's text and a newline (`std::cout << z << std::endl`).
pub fn write_zdock(out: &mut impl Write, z: &Zdock) -> std::io::Result<()> {
    out.write_all(&z.to_bytes())?;
    out.write_all(b"\n")?;
    out.flush()
}

/// The program name for messages: `argv[0]` as given.
pub fn program_name() -> String {
    std::env::args_os()
        .next()
        .map(|a| lossy(&a))
        .unwrap_or_default()
}

/// The arguments after the program name.
pub fn arguments() -> Vec<OsString> {
    std::env::args_os().skip(1).collect()
}

/// `Utils::tic` / `toc`: seconds since `start`, at microsecond resolution.
pub fn toc(start: std::time::Instant) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let us = start.elapsed().as_micros() as f64;
    us / 1_000_000.0
}

/// `printf("%.Nf", x)`.
pub fn fixed(x: f64, precision: usize) -> String {
    crate::cscan::fixed(x, precision)
}

/// C `isspace` in the "C" locale, for `Utils::trim_copy`.
pub fn is_space(c: char) -> bool {
    u8::try_from(c).is_ok_and(is_c_space)
}

/// `std::cerr << seconds`: the default `ostream` double format.
pub fn seconds(s: f64) -> String {
    crate::cscan::general(s, 6)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn os(v: &[&str]) -> Vec<OsString> {
        v.iter().map(OsString::from).collect()
    }

    /// Invariant: options permute past operands, cluster, take attached or
    /// separate arguments (even ones starting with '-'), and stop at `--`.
    #[test]
    fn getopt_scans_like_glibc() {
        let (opts, ops) = getopt(
            "p",
            &os(&["file", "-ac", "-n", "-1", "-mx", "--", "-z"]),
            "m:can:",
        );
        assert_eq!(
            opts,
            vec![
                Opt::Flag('a', None),
                Opt::Flag('c', None),
                Opt::Flag('n', Some("-1".into())),
                Opt::Flag('m', Some("x".into())),
            ]
        );
        assert_eq!(ops, os(&["file", "-z"]));
        let (opts, _) = getopt("p", &os(&["-q"]), "a");
        assert_eq!(opts, vec![Opt::Bad("p: invalid option -- 'q'".into())]);
        let (opts, _) = getopt("p", &os(&["-n"]), "n:");
        assert_eq!(
            opts,
            vec![Opt::Bad("p: option requires an argument -- 'n'".into())]
        );
    }

    /// Invariant: numeric options parse as stoi/stod over the whole text.
    #[test]
    fn numeric_options_parse_like_stoi_and_stod() {
        let int = |s: &str| parse_int(OsStr::new(s)).ok();
        assert_eq!(int(" +5"), Some(5));
        assert_eq!(int("-3"), Some(-3));
        for bad in ["5 ", "", "-", "+-1", "2147483648", "1e3", "0x10"] {
            assert_eq!(int(bad), None, "{bad}");
        }
        let real = |s: &str| parse_double(OsStr::new(s)).ok();
        assert_eq!(real("16"), Some(16.0));
        assert_eq!(real(" 1e1"), Some(10.0));
        assert_eq!(real("0x10"), Some(16.0));
        assert_eq!(real("inf"), Some(f64::INFINITY));
        for bad in ["1e", "1.5x", "", "1e999", "1e-400"] {
            assert_eq!(real(bad), None, "{bad}");
        }
    }

    /// Invariant: the directory keeps its slash, except a trailing one.
    #[test]
    fn dirname_matches_utils() {
        assert_eq!(dirname(b"/a/b/c.out"), b"/a/b/");
        assert_eq!(dirname(b"c.out"), b"");
        assert_eq!(dirname(b"/x"), b"/");
        assert_eq!(dirname(b"dir/"), b"dir");
    }
}
