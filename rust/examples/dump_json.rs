// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! The Rust counterpart of `bin/compare_parsers --dump-json <file>`: emits
//! this crate's records for one file as one JSON line with the same field
//! names and value formats, so `tools/parity/snapshot.py compare --binary`
//! can run against it and its output can be diffed byte for byte with the
//! C++ dump. A line-for-line port of `dumpJsonFile` and `emitModernFields`
//! in `tools/compare_parsers.cpp`.
//!
//! ```console
//! cargo build --release --example dump_json
//! target/release/examples/dump_json --dump-json <file>
//! target/release/examples/dump_json --dump-atoms <file>
//! ```

use libpdb::{
    ParseContext, Record, RecordPayload, RecordType, Residue, WriteContext, read_record_line,
};
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufReader, BufWriter, Write};
use std::process::ExitCode;

fn json_escape(out: &mut String, s: &str) {
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\u{8}' => out.push_str("\\b"),
            '\u{c}' => out.push_str("\\f"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            // the strings are Latin-1 (one char per byte): control and
            // non-ASCII bytes escape as \u00XX, as the C++ dump does
            c if (c as u32) < 0x20 || (c as u32) >= 0x80 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
}

fn json_str(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    json_escape(&mut out, s);
    out.push('"');
    out
}

fn json_char(c: char) -> String {
    json_str(&c.to_string())
}

/// C's `printf("%.17g", v)`.
fn json_real(v: f64) -> String {
    const P: i32 = 17;
    if v.is_nan() {
        return if v.is_sign_negative() { "-nan" } else { "nan" }.to_string();
    }
    if v.is_infinite() {
        return if v < 0.0 { "-inf" } else { "inf" }.to_string();
    }
    // the exponent %e would print at precision P-1 (after its rounding)
    let e_form = format!("{:.*e}", (P - 1) as usize, v);
    let (mantissa, exp) = e_form.split_once('e').expect("exponent form");
    let x: i32 = exp.parse().expect("exponent");
    let strip = |s: &str| -> String {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s.to_string()
        }
    };
    if (-4..P).contains(&x) {
        strip(&format!("{:.*}", (P - 1 - x) as usize, v))
    } else {
        let sign = if x < 0 { '-' } else { '+' };
        format!("{}e{}{:02}", strip(mantissa), sign, x.abs())
    }
}

struct Fields(String);

impl Fields {
    fn key(&mut self, name: &str) {
        if self.0.len() > 1 {
            self.0.push(',');
        }
        self.0.push('"');
        self.0.push_str(name);
        self.0.push_str("\":");
    }
    fn int(&mut self, name: &str, v: i64) {
        self.key(name);
        let _ = write!(self.0, "{v}");
    }
    fn real(&mut self, name: &str, v: f64) {
        self.key(name);
        self.0.push_str(&json_real(v));
    }
    fn str(&mut self, name: &str, v: &str) {
        self.key(name);
        self.0.push_str(&json_str(v));
    }
    fn chr(&mut self, name: &str, v: char) {
        self.key(name);
        self.0.push_str(&json_char(v));
    }
    fn residue(&mut self, prefix: &str, r: &Residue) {
        self.str(&format!("{prefix}name"), &r.name);
        self.chr(&format!("{prefix}chainId"), r.chain_id);
        self.int(&format!("{prefix}seqNum"), r.seq_num.into());
        self.chr(&format!("{prefix}insertCode"), r.insert_code);
    }
}

fn mismatch(kind: RecordType) -> ! {
    panic!("payload does not match record type {kind:?}")
}

/// The parsed-field emission for one record, `emitModernFields` in Rust.
#[allow(clippy::too_many_lines)]
fn emit_fields(r: &Record) -> String {
    use RecordPayload as P;
    use RecordType as T;
    let mut f = Fields(String::from("{"));
    let kind = r.kind();
    match (kind, r.payload()) {
        (T::Atom | T::Hetatm | T::Sigatm, _) => {
            let a = r.as_atom();
            if let Some(z) = &a.zdatom {
                f.int("zdatom.type", z.kind.into());
                f.int("zdatom.surface", z.surface.into());
                f.real("zdatom.rad", z.rad);
                f.str("zdatom.segid", &z.segid);
                f.real("zdatom.chg", z.chg);
            } else {
                f.int("serialNum", a.serial_num.into());
                f.str("name", &a.name);
                f.chr("altLoc", a.alt_loc);
                f.residue("residue.", &a.residue);
                for (i, v) in a.xyz.iter().enumerate() {
                    f.real(&format!("xyz[{i}]"), *v);
                }
                f.real("occupancy", a.occupancy.unwrap_or(0.0));
                f.real("tempFactor", a.temp_factor.unwrap_or(0.0));
                f.str("element", &a.element);
                f.str("charge", &a.charge);
            }
        }
        (T::Anisou | T::Siguij, P::Anisou(a)) => {
            f.int("serialNum", a.serial_num.into());
            f.str("name", &a.name);
            f.chr("altLoc", a.alt_loc);
            f.residue("residue.", &a.residue);
            for (i, v) in a.u.iter().enumerate() {
                f.int(&format!("u[{i}]"), (*v).into());
            }
        }
        (T::Author, P::Author(a)) => {
            f.int("continuation", a.continuation.into());
            f.str("authors", &a.authors);
        }
        (T::Caveat, P::Caveat(c)) => {
            f.int("continuation", c.continuation.into());
            f.str("id", &c.id);
            f.str("text", &c.text);
        }
        (T::Compnd, P::Compnd(c)) => {
            f.int("continuation", c.continuation.into());
            f.str("compound", &c.compound);
        }
        (T::Conect, P::Conect(c)) => {
            f.int("serialNum", c.serial_num.into());
            for (i, v) in c.covalent.iter().enumerate() {
                f.int(&format!("covalent[{i}]"), (*v).into());
            }
            for (b, bond) in c.bonds.iter().enumerate() {
                for (i, v) in bond.hydrogen.iter().enumerate() {
                    f.int(&format!("bonds[{b}].hydrogen[{i}]"), (*v).into());
                }
                f.int(&format!("bonds[{b}].salt"), bond.salt.into());
            }
        }
        (T::Cryst1, P::Cryst1(c)) => {
            f.real("a", c.a);
            f.real("b", c.b);
            f.real("c", c.c);
            f.real("alpha", c.alpha);
            f.real("beta", c.beta);
            f.real("gamma", c.gamma);
            f.str("spaceGrp", &c.space_grp);
            f.int("z", c.z.into());
        }
        (T::Formul, P::Formul(x)) => {
            f.int("component", x.component.into());
            f.str("hetId", &x.het_id);
            f.int("continuation", x.continuation.into());
            f.chr("exclude", x.exclude);
            f.str("formula", &x.formula);
        }
        (T::Ftnote | T::Remark | T::Symdes | T::Mtxdes | T::Cmpdes | T::Agrdes, P::Agrdes(a)) => {
            f.int("num", a.num.into());
            f.str("text", &a.text);
        }
        (T::Header, P::Header(h)) => {
            f.str("classification", &h.classification);
            f.str("timestamp", &h.timestamp);
            f.str("id", &h.id);
        }
        (T::Helix, P::Helix(h)) => {
            f.int("serialNum", h.serial_num.into());
            f.str("id", &h.id);
            for (i, res) in h.residues.iter().enumerate() {
                f.residue(&format!("residues[{i}]."), res);
            }
            f.int("type", h.kind.into());
            f.str("comment", &h.comment);
            f.int("length", h.length.into());
        }
        (T::Het, P::Het(h)) => {
            f.residue("hetGrp.", &h.het_grp);
            f.int("numAtoms", h.num_atoms.into());
            f.str("text", &h.text);
        }
        (T::Jrnl, P::Jrnl(j)) => f.str("text", &j.text),
        (T::Keywds, P::Keywds(k)) => {
            f.int("continuation", k.continuation.into());
            f.str("keywds", &k.keywds);
        }
        (T::Master, P::Master(m)) => {
            f.int("numRemark", m.num_remark.into());
            f.int("numFtnote", m.num_ftnote.into());
            f.int("numHet", m.num_het.into());
            f.int("numHelix", m.num_helix.into());
            f.int("numSheet", m.num_sheet.into());
            f.int("numTurn", m.num_turn.into());
            f.int("numSite", m.num_site.into());
            f.int("numTransform", m.num_transform.into());
            f.int("numCoordinate", m.num_coordinate.into());
            f.int("numTer", m.num_ter.into());
            f.int("numConect", m.num_conect.into());
            f.int("numSeqres", m.num_seqres.into());
        }
        (T::Mdltyp, P::Mdltyp(m)) => {
            f.int("continuation", m.continuation.into());
            f.str("comment", &m.comment);
        }
        (T::Model, P::Model(m)) => f.int("num", m.num.into()),
        (T::Nummdl, P::Nummdl(n)) => f.int("number", n.number.into()),
        (T::Mtrix, P::Mtrix(m)) => {
            f.int("rowNum", m.row_num.into());
            f.int("serialNum", m.serial_num.into());
            f.real("m1", m.m1);
            f.real("m2", m.m2);
            f.real("m3", m.m3);
            f.real("v", m.v);
            f.int("given", m.given.into());
        }
        (T::Obslte, P::Obslte(o)) => {
            f.int("continuation", o.continuation.into());
            f.str("timestamp", &o.timestamp);
            f.str("oldId", &o.old_id);
            for (i, v) in o.id_map.iter().enumerate() {
                f.str(&format!("idMap[{i}]"), v);
            }
        }
        (T::Origx, P::Origx(o)) => {
            f.int("rowNum", o.row_num.into());
            f.real("o1", o.o1);
            f.real("o2", o.o2);
            f.real("o3", o.o3);
            f.real("t", o.t);
        }
        (T::Revdat, P::Revdat(t)) => {
            f.int("modification", t.modification.into());
            f.int("continuation", t.continuation.into());
            f.str("timestamp", &t.timestamp);
            f.str("id", &t.id);
            f.int("modType", t.mod_type.into());
            for (i, v) in t.record.iter().enumerate() {
                f.str(&format!("record[{i}]"), v);
            }
        }
        (T::Scale, P::Scale(s)) => {
            f.int("rowNum", s.row_num.into());
            f.real("s1", s.s1);
            f.real("s2", s.s2);
            f.real("s3", s.s3);
            f.real("u", s.u);
        }
        (T::Seqres, P::Seqres(s)) => {
            f.int("serialNum", s.serial_num.into());
            f.chr("chainId", s.chain_id);
            f.int("count", s.count.into());
            for (i, v) in s.names.iter().enumerate() {
                f.str(&format!("names[{i}]"), v);
            }
        }
        (T::Sheet, P::Sheet(s)) => {
            f.int("strandNum", s.strand_num.into());
            f.str("id", &s.id);
            f.int("count", s.count.into());
            for (i, res) in s.residues.iter().enumerate() {
                f.residue(&format!("residues[{i}]."), res);
            }
            f.int("sense", s.sense.into());
            for (i, atom) in s.atoms.iter().enumerate() {
                f.str(&format!("atoms[{i}].name"), &atom.name);
                f.residue(&format!("atoms[{i}].residue."), &atom.residue);
            }
        }
        (T::Site, P::Site(s)) => {
            f.int("seqNum", s.seq_num.into());
            f.str("id", &s.id);
            f.int("count", s.count.into());
            for (i, res) in s.residues.iter().enumerate() {
                f.residue(&format!("residues[{i}]."), res);
            }
        }
        (T::Source, P::Source(s)) => {
            f.int("continuation", s.continuation.into());
            f.str("name", &s.name);
        }
        (T::Split, P::Split(s)) => {
            f.int("continuation", s.continuation.into());
            for (i, v) in s.id_map.iter().enumerate() {
                f.str(&format!("idMap[{i}]"), v);
            }
        }
        (T::Sprsde, P::Sprsde(s)) => {
            f.int("continuation", s.continuation.into());
            f.str("timestamp", &s.timestamp);
            f.str("id", &s.id);
            for (i, v) in s.supersede.iter().enumerate() {
                f.str(&format!("supersede[{i}]"), v);
            }
        }
        (T::Ssbond, P::Ssbond(s)) => {
            f.int("seqNum", s.seq_num.into());
            for (i, res) in s.residues.iter().enumerate() {
                f.residue(&format!("residues[{i}]."), res);
            }
            f.int("sym1", s.sym1.into());
            f.int("sym2", s.sym2.into());
            f.real("length", s.length);
        }
        (T::Symop, P::Symop(s)) => {
            f.int("rowNum", s.row_num.into());
            f.int("serialNum", s.serial_num.into());
            f.real("s1", s.s1);
            f.real("s2", s.s2);
            f.real("s3", s.s3);
            f.real("t", s.t);
        }
        (T::Ter, P::Ter(t)) => {
            f.int("serialNum", t.serial_num.into());
            f.residue("residue.", &t.residue);
        }
        (T::Title, P::Title(t)) => {
            f.int("continuation", t.continuation.into());
            f.str("text", &t.text);
        }
        (T::Trnsfm, P::Trnsfm(t)) => {
            f.int("resultSerialNum", t.result_serial_num.into());
            f.int("applySerialNum", t.apply_serial_num.into());
            f.int("sourceSerialNum", t.source_serial_num.into());
        }
        (T::Turn, P::Turn(t)) => {
            f.int("seqNum", t.seq_num.into());
            f.str("id", &t.id);
            for (i, res) in t.residues.iter().enumerate() {
                f.residue(&format!("residues[{i}]."), res);
            }
            f.str("comment", &t.comment);
        }
        (T::Tvect, P::Tvect(t)) => {
            f.int("serialNum", t.serial_num.into());
            f.real("t1", t.t1);
            f.real("t2", t.t2);
            f.real("t3", t.t3);
            f.str("comment", &t.comment);
        }
        (T::User, P::User(u)) => {
            f.str("subtype", &u.subtype);
            f.str("text", &u.text);
        }
        (T::UserPdbrun, P::UserPdbrun(u)) => f.int("version", u.version.into()),
        (T::UserEyePos | T::UserAtPos, P::UserEyePos(e)) => {
            for (i, v) in e.xyz.iter().enumerate() {
                f.real(&format!("xyz[{i}]"), *v);
            }
        }
        (T::UserWindow, P::UserWindow(w)) => {
            f.real("left", w.left);
            f.real("right", w.right);
            f.real("bottom", w.bottom);
            f.real("top", w.top);
            f.real("hither", w.hither);
            f.real("yon", w.yon);
        }
        (T::UserFocus, P::UserFocus(x)) => f.real("focus", x.focus),
        (T::UserViewport, P::UserViewport(v)) => {
            f.real("xmin", v.xmin);
            f.real("xmax", v.xmax);
            f.real("ymin", v.ymin);
            f.real("ymax", v.ymax);
        }
        (T::UserBgColor, P::UserBgColor(b)) => {
            for (i, v) in b.rgb.iter().enumerate() {
                f.real(&format!("rgb[{i}]"), *v);
            }
        }
        (T::UserAngle, P::UserAngle(a)) => {
            f.int("which", a.which.unwrap_or(0).into());
            f.int("atom0", a.atom0.into());
            f.int("atom1", a.atom1.into());
            f.int("atom2", a.atom2.into());
            f.int("atom3", a.atom3.into());
            f.real("angle", a.angle);
        }
        (T::UserDistance, P::UserDistance(d)) => {
            f.int("which", d.which.unwrap_or(0).into());
            f.int("atom0", d.atom0.into());
            f.int("atom1", d.atom1.into());
            f.real("distance", d.distance);
        }
        (T::UserFile, P::UserFile(x)) => {
            f.str("filename", &x.filename);
            f.int("model", x.model.unwrap_or(0).into());
        }
        (T::UserMarkname | T::UserMark, P::UserMarkname(m)) => f.str("markname", &m.markname),
        (T::UserCName, P::UserCName(c)) => {
            for (i, v) in c.rgb.iter().enumerate() {
                f.real(&format!("rgb[{i}]"), *v);
            }
            f.str("name", &c.name);
        }
        (T::UserColor | T::UserGfxColor, P::UserColor(c)) => {
            for (i, v) in c.rgb.iter().enumerate() {
                f.real(&format!("rgb[{i}]"), *v);
            }
            f.str("spec", &c.spec);
        }
        (T::UserRadius, P::UserRadius(x)) => f.real("radius", x.radius),
        (T::UserObject | T::UserEndObj, P::UserObject(o)) => f.int("model", o.model.into()),
        (T::UserChain, P::UserChain(c)) => {
            f.int("atom0", c.atom0.into());
            f.int("atom1", c.atom1.into());
        }
        (T::UserGfxBegin, P::UserGfxBegin(b)) => f.int("primitive", b.primitive as i64),
        (
            T::UserGfxNormal
            | T::UserGfxVertex
            | T::UserGfxTextPos
            | T::UserGfxMove
            | T::UserGfxDraw
            | T::UserGfxMarker
            | T::UserGfxPoint,
            P::UserGfxPoint(p),
        ) => {
            for (i, v) in p.xyz.iter().enumerate() {
                f.real(&format!("xyz[{i}]"), *v);
            }
        }
        (T::UserGfxFont, P::UserGfxFont(x)) => {
            f.int("size", x.size.into());
            f.str("name", &x.name);
        }
        (T::UserGfxLabel, P::UserGfxLabel(l)) => {
            if let Some(xyz) = &l.xyz {
                for (i, v) in xyz.iter().enumerate() {
                    f.real(&format!("xyz[{i}]"), *v);
                }
            }
            f.str("text", &l.text);
        }
        // the C++ switch's default: no fields for these kinds
        (
            T::Unknown
            | T::End
            | T::Endmdl
            | T::Expdta
            | T::Cmpont
            | T::Aggrgt
            | T::Zdatom
            | T::UserGfxEnd,
            _,
        ) => {}
        (kind, _) => mismatch(kind),
    }
    f.0.push('}');
    f.0
}

fn dump_json_file(path: &str) -> ExitCode {
    let Ok(file) = File::open(path) else {
        eprintln!("cannot open {path}");
        return ExitCode::from(2);
    };
    let mut input = BufReader::new(file);
    let stdout = std::io::stdout();
    let mut out = BufWriter::new(stdout.lock());
    let mut body = String::from("{\"records\":[");
    let mut line = String::new();
    let mut line_no = 0usize;
    let mut rejected = 0usize;
    let mut pdbrun_version = ParseContext::default().pdbrun_version;
    while read_record_line(&mut input, &mut line) {
        line_no += 1;
        let mut line_context = ParseContext {
            pdbrun_version,
            ..ParseContext::default()
        };
        let parsed = Record::parse(&line, &mut line_context);
        pdbrun_version = line_context.pdbrun_version;
        if line_no > 1 {
            body.push(',');
        }
        match parsed {
            Some(record) => {
                let write_context = WriteContext { pdbrun_version };
                let _ = write!(
                    body,
                    "{{\"line\":{line_no},\"type\":{},\"text\":{},\"fields\":{}}}",
                    record.kind() as i32,
                    json_str(&record.chars_with_context(&write_context)),
                    emit_fields(&record)
                );
            }
            None => {
                let _ = write!(
                    body,
                    "{{\"line\":{line_no},\"type\":{},\"text\":{},\"fields\":{{}}}}",
                    RecordType::Unknown as i32,
                    json_str(&Record::unknown_from(&line).chars())
                );
                if Record::looks_like_coordinate(&line) {
                    rejected += 1;
                }
            }
        }
    }
    let _ = write!(body, "],\"rejectedCoordinates\":{rejected}}}");
    body.push('\n');
    // the strings are Latin-1 chars and every char >= 0x80 is escaped, so
    // the body is ASCII
    if out
        .write_all(body.as_bytes())
        .and_then(|()| out.flush())
        .is_err()
    {
        return ExitCode::from(2);
    }
    ExitCode::SUCCESS
}

/// `dumpAtomsFile` in Rust: every atom record (ATOM, HETATM, SIGATM) with
/// every parsed atom field, ZDATOM included, one JSON array per line.
fn dump_atoms_file(path: &str) -> ExitCode {
    let Ok(file) = File::open(path) else {
        eprintln!("cannot open {path}");
        return ExitCode::from(2);
    };
    let opt_real = |v: Option<f64>| v.map_or_else(|| "null".to_string(), json_real);
    let mut input = BufReader::new(file);
    let mut out = BufWriter::new(std::io::stdout().lock());
    let mut line = String::new();
    let mut line_no = 0usize;
    let mut pdbrun_version = ParseContext::default().pdbrun_version;
    while read_record_line(&mut input, &mut line) {
        line_no += 1;
        let mut context = ParseContext {
            pdbrun_version,
            ..ParseContext::default()
        };
        let parsed = Record::parse(&line, &mut context);
        pdbrun_version = context.pdbrun_version;
        let Some(record) = parsed.filter(Record::is_atom) else {
            continue;
        };
        let a = record.as_atom();
        let mut row = format!(
            "[{line_no},{},{},{},{},{},{},{},{}",
            record.kind() as i32,
            a.serial_num,
            json_str(&a.name),
            json_char(a.alt_loc),
            json_str(&a.residue.name),
            json_char(a.residue.chain_id),
            a.residue.seq_num,
            json_char(a.residue.insert_code)
        );
        for v in a.xyz {
            row.push(',');
            row.push_str(&json_real(v));
        }
        let _ = write!(
            row,
            ",{},{},{},{},{},",
            opt_real(a.occupancy),
            opt_real(a.temp_factor),
            json_str(&a.element),
            json_str(&a.charge),
            json_str(&a.segid)
        );
        match &a.zdatom {
            Some(z) => {
                let _ = write!(
                    row,
                    "[{},{},{},{},{}]",
                    z.kind,
                    z.surface,
                    json_real(z.rad),
                    json_str(&z.segid),
                    json_real(z.chg)
                );
            }
            None => row.push_str("null"),
        }
        row.push_str("]\n");
        if out.write_all(row.as_bytes()).is_err() {
            return ExitCode::from(2);
        }
    }
    if out.flush().is_err() {
        return ExitCode::from(2);
    }
    ExitCode::SUCCESS
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    match args.as_slice() {
        [_, flag, path] if flag == "--dump-json" => dump_json_file(path),
        [_, flag, path] if flag == "--dump-atoms" => dump_atoms_file(path),
        _ => {
            eprintln!("usage: dump_json --dump-json|--dump-atoms <file>");
            ExitCode::from(2)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::json_real;

    /// Invariant: the emitter matches C's `%.17g` on the shapes the dump
    /// produces (integers, fractions, tiny and huge magnitudes, -0).
    #[test]
    fn real_matches_printf_g17() {
        assert_eq!(json_real(0.0), "0");
        assert_eq!(json_real(-0.0), "-0");
        assert_eq!(json_real(1.0), "1");
        assert_eq!(json_real(0.1), "0.10000000000000001");
        assert_eq!(json_real(-12.345), "-12.345000000000001");
        assert_eq!(json_real(1e-5), "1.0000000000000001e-05");
        assert_eq!(json_real(1e17), "1e+17");
        assert_eq!(
            json_real(123_456_789_012_345_680.0),
            "1.2345678901234568e+17"
        );
        assert_eq!(json_real(0.0001), "0.0001");
    }
}
