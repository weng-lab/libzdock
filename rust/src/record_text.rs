// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! Per-family layout tables, the parse binders, and the record text
//! writer, ported from `src/record/RecordText.cpp`. The read and write
//! walks share the columns; the continuation columns render `%D` (zero as
//! blanks) and the text columns left-justify at their precision, exactly
//! as the legacy write formats did.

use crate::columns::{ColumnKind, ColumnReader, ColumnSpec, ColumnWriter};
use crate::fields::{is_cxx_space, parse_fixed_int, parse_fixed_real};
use crate::payload::{
    AuthorRecord, CompndRecord, ExpdtaRecord, KeywdsRecord, MdltypRecord, RecordPayload,
    SourceRecord, TitleRecord,
};
use crate::record::Record;
use crate::record_type::RecordType;

macro_rules! payload_mut {
    ($record:expr, $variant:ident) => {
        match $record.payload_mut() {
            RecordPayload::$variant(p) => p,
            _ => unreachable!(concat!(stringify!($variant), " record without its payload")),
        }
    };
}
macro_rules! payload_ref {
    ($record:expr, $variant:ident) => {
        match $record.payload() {
            RecordPayload::$variant(p) => p,
            _ => unreachable!(concat!(stringify!($variant), " record without its payload")),
        }
    };
}

// Layout tables for the simple families.
const fn int_col(offset: u16, width: u8, zero_as_blank: bool) -> ColumnSpec {
    ColumnSpec {
        offset,
        width,
        kind: ColumnKind::Int,
        places: 0,
        left_justify: false,
        fill: b' ',
        zero_as_blank,
        precision: -1,
    }
}

const fn text_col(offset: u16, width: u8, left_justify: bool, precision: i8) -> ColumnSpec {
    ColumnSpec {
        offset,
        width,
        kind: ColumnKind::Str,
        places: 0,
        left_justify,
        fill: b' ',
        zero_as_blank: false,
        precision,
    }
}

const fn real_col(offset: u16, width: u8, places: u8) -> ColumnSpec {
    ColumnSpec {
        offset,
        width,
        kind: ColumnKind::Real,
        places,
        left_justify: false,
        fill: b' ',
        zero_as_blank: false,
        precision: -1,
    }
}

/// A Literal run of one fill character (the format's literal spaces).
const fn lit_col(offset: u16, width: u8) -> ColumnSpec {
    ColumnSpec {
        offset,
        width,
        kind: ColumnKind::Literal,
        places: 0,
        left_justify: false,
        fill: b' ',
        zero_as_blank: false,
        precision: -1,
    }
}

const AUTHOR_COLS: [ColumnSpec; 2] = [int_col(8, 2, true), text_col(10, 69, true, 69)];
const TITLE_COLS: [ColumnSpec; 2] = [int_col(8, 2, true), text_col(10, 70, true, 70)];
const COMPND_COLS: [ColumnSpec; 2] = [int_col(7, 3, true), text_col(10, 70, true, 70)];
const KEYWDS_COLS: [ColumnSpec; 2] = [int_col(8, 2, true), text_col(10, 69, true, 69)];
const SOURCE_COLS: [ColumnSpec; 2] = [int_col(7, 3, true), text_col(10, 69, true, 69)];
const MDLTYP_COLS: [ColumnSpec; 2] = [int_col(8, 2, true), text_col(10, 70, true, 70)];
const EXPDTA_COLS: [ColumnSpec; 3] = [
    ColumnSpec::new(0, 8, ColumnKind::Skip),
    int_col(8, 2, true),
    text_col(10, 69, true, -1),
];

/// Standard ATOM/HETATM/SIGATM layout (read columns; the write styles ride
/// along). The Literal runs are the format's literal spaces, which the
/// legacy walk matched one by one — a non-space there is a hard mismatch
/// driving the fallback chain.
const ATOM_COLS: [ColumnSpec; 18] = [
    ColumnSpec::new(0, 6, ColumnKind::Skip),
    int_col(6, 5, false),
    lit_col(11, 1),
    text_col(12, 4, true, -1),
    ColumnSpec::new(16, 1, ColumnKind::Char),
    text_col(17, 4, true, -1),
    ColumnSpec::new(21, 1, ColumnKind::Char),
    int_col(22, 4, false),
    ColumnSpec::new(26, 1, ColumnKind::Char),
    lit_col(27, 3),
    real_col(30, 8, 3),
    real_col(38, 8, 3),
    real_col(46, 8, 3),
    real_col(54, 6, 2),
    real_col(60, 6, 2),
    lit_col(66, 10),
    text_col(76, 2, false, -1),
    text_col(78, 2, false, -1),
];

/// The ATOM write layout: the read layout's ten blank columns at 67-76
/// become six blanks plus the wwPDB segID (73-76, left-justified), which
/// is written only when a salvaged record carries one; an empty segid
/// renders four blanks, byte-identical to the pinned writer.
const ATOM_WRITE_COLS: [ColumnSpec; 19] = [
    ColumnSpec::new(0, 6, ColumnKind::Skip),
    int_col(6, 5, false),
    lit_col(11, 1),
    text_col(12, 4, true, -1),
    ColumnSpec::new(16, 1, ColumnKind::Char),
    text_col(17, 4, true, -1),
    ColumnSpec::new(21, 1, ColumnKind::Char),
    int_col(22, 4, false),
    ColumnSpec::new(26, 1, ColumnKind::Char),
    lit_col(27, 3),
    real_col(30, 8, 3),
    real_col(38, 8, 3),
    real_col(46, 8, 3),
    real_col(54, 6, 2),
    real_col(60, 6, 2),
    lit_col(66, 6),
    text_col(72, 4, true, -1),
    text_col(76, 2, false, -1),
    text_col(78, 2, false, -1),
];

/// The salvage read layout for standard ATOM/HETATM lines whose wwPDB
/// segID (73-76) breaks the pinned blank-column literal: the standard
/// columns through the coordinates are required, occupancy and
/// tempFactor parse when their columns hold reals, and the tail columns
/// carry the segID, element, and charge without the blank requirement.
const ATOM_SALVAGE_COLS: [ColumnSpec; 19] = [
    ColumnSpec::new(0, 6, ColumnKind::Skip),
    int_col(6, 5, false),
    lit_col(11, 1),
    text_col(12, 4, true, -1),
    ColumnSpec::new(16, 1, ColumnKind::Char),
    text_col(17, 4, true, -1),
    ColumnSpec::new(21, 1, ColumnKind::Char),
    int_col(22, 4, false),
    ColumnSpec::new(26, 1, ColumnKind::Char),
    lit_col(27, 3),
    real_col(30, 8, 3),
    real_col(38, 8, 3),
    real_col(46, 8, 3),
    real_col(54, 6, 2),
    real_col(60, 6, 2),
    ColumnSpec::new(66, 6, ColumnKind::Skip),
    text_col(72, 4, true, -1),
    text_col(76, 2, false, -1),
    text_col(78, 2, false, -1),
];

/// The distinct 82-column ZDATOM layout (mark_sur extension): type,
/// surface, radius, segment id, and charge instead of occupancy,
/// tempFactor, element, and charge. The declared record length is 82.
const ZDATOM_COLS: [ColumnSpec; 23] = [
    ColumnSpec::new(0, 6, ColumnKind::Skip),
    int_col(6, 5, false),
    lit_col(11, 1),
    text_col(12, 4, true, -1),
    ColumnSpec::new(16, 1, ColumnKind::Char),
    text_col(17, 4, true, -1),
    ColumnSpec::new(21, 1, ColumnKind::Char),
    int_col(22, 4, false),
    ColumnSpec::new(26, 1, ColumnKind::Char),
    lit_col(27, 3),
    real_col(30, 8, 3),
    real_col(38, 8, 3),
    real_col(46, 8, 3),
    lit_col(54, 1),
    int_col(55, 2, false),
    lit_col(57, 4),
    int_col(61, 2, false),
    lit_col(63, 1),
    real_col(64, 4, 2),
    lit_col(68, 4),
    text_col(72, 4, false, -1),
    lit_col(76, 1),
    real_col(77, 5, 2),
];

/// Continuation-plus-text families: one typed int and one string bound to
/// the payload members directly. The record-name region before the first
/// column is skipped, its width taken from the first column's offset.
pub(crate) fn parse_cont_text(line: &str, kind: RecordType) -> Option<Record> {
    let mut reader = ColumnReader::new(line.as_bytes());
    let mut record = Record::new(kind);
    let cols: &[ColumnSpec] = match kind {
        RecordType::Author => &AUTHOR_COLS,
        RecordType::Title => &TITLE_COLS,
        RecordType::Compnd => &COMPND_COLS,
        RecordType::Keywds => &KEYWDS_COLS,
        RecordType::Source => &SOURCE_COLS,
        RecordType::Mdltyp => &MDLTYP_COLS,
        _ => unreachable!("parse_cont_text on a non continuation-text family"),
    };
    reader.skip_chars(cols[0].offset as usize);
    let (value, ok) = reader.read_int(cols[0].width as usize);
    if !ok {
        return None;
    }
    let text = reader.read_string(cols[1].width as usize);
    match record.payload_mut() {
        RecordPayload::Author(p) => {
            p.continuation = value as i32;
            p.authors = text;
        }
        RecordPayload::Title(p) => {
            p.continuation = value as i32;
            p.text = text;
        }
        RecordPayload::Compnd(p) => {
            p.continuation = value as i32;
            p.compound = text;
        }
        RecordPayload::Keywds(p) => {
            p.continuation = value as i32;
            p.keywds = text;
        }
        RecordPayload::Source(p) => {
            p.continuation = value as i32;
            p.name = text;
        }
        RecordPayload::Mdltyp(p) => {
            p.continuation = value as i32;
            p.comment = text;
        }
        _ => unreachable!("parse_cont_text on a non continuation-text payload"),
    }
    Some(record)
}

pub(crate) fn parse_expdta(line: &str) -> Option<Record> {
    let mut reader = ColumnReader::new(line.as_bytes());
    let mut record = Record::new(RecordType::Expdta);
    reader.skip_chars(EXPDTA_COLS[0].width as usize);
    let (value, ok) = reader.read_int(EXPDTA_COLS[1].width as usize);
    if !ok {
        return None;
    }
    let technique = reader.read_string(EXPDTA_COLS[2].width as usize);
    if let RecordPayload::Expdta(e) = record.payload_mut() {
        e.continuation = value as i32;
        e.technique = technique;
    }
    Some(record)
}

/// One verbatim character from a Char column (the C++ `readChars(w)[0]`).
fn read_char(reader: &mut ColumnReader, width: usize) -> char {
    reader.read_chars(width).as_bytes()[0] as char
}

/// The atom head binder shared by the standard, ZDATOM, and salvage
/// layouts: serial through the coordinates (columns 0-53), every column
/// required.
fn parse_atom_head(reader: &mut ColumnReader, atom: &mut crate::payload::AtomRecord) -> Option<()> {
    let (serial, ok) = reader.read_int(ATOM_COLS[1].width as usize);
    if !ok {
        return None;
    }
    atom.serial_num = serial as i32;
    if !reader.match_literals(ATOM_COLS[2].fill, ATOM_COLS[2].width as usize) {
        return None;
    }
    atom.name = reader.read_string(ATOM_COLS[3].width as usize);
    atom.alt_loc = read_char(reader, ATOM_COLS[4].width as usize);
    atom.residue.name = reader.read_string(ATOM_COLS[5].width as usize);
    atom.residue.chain_id = read_char(reader, ATOM_COLS[6].width as usize);
    let (seq, ok) = reader.read_int(ATOM_COLS[7].width as usize);
    if !ok {
        return None;
    }
    atom.residue.seq_num = seq as i32;
    atom.residue.insert_code = read_char(reader, ATOM_COLS[8].width as usize);
    if !reader.match_literals(ATOM_COLS[9].fill, ATOM_COLS[9].width as usize) {
        return None;
    }
    for (xyz_index, spec) in ATOM_COLS[10..=12].iter().enumerate() {
        let (value, ok) = reader.read_real(spec.width as usize);
        if !ok {
            return None;
        }
        atom.xyz[xyz_index] = value;
    }
    Some(())
}

/// The atom payload binder: reads the standard layout columns in table
/// order into the typed members. Occupancy and temp factor are set only
/// when their columns parsed or defaulted (an all-blank column defaults
/// to 0.0 and sets the field, exactly as the C++ binder does).
pub(crate) fn parse_atom_columns(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(ATOM_COLS[0].width as usize);
    let crate::payload::RecordPayload::Atom(atom) = record.payload_mut() else {
        unreachable!("atom record without the atom payload")
    };
    if parse_atom_head(reader, atom).is_none() {
        return false;
    }
    for (index, field) in [(13usize, 0usize), (14, 1)] {
        let (value, ok) = reader.read_real(ATOM_COLS[index].width as usize);
        if !ok {
            return false;
        }
        let stored = if field == 0 {
            &mut atom.occupancy
        } else {
            &mut atom.temp_factor
        };
        *stored = Some(value);
    }
    if !reader.match_literals(ATOM_COLS[15].fill, ATOM_COLS[15].width as usize) {
        return false;
    }
    atom.element = reader.read_string(ATOM_COLS[16].width as usize);
    atom.charge = reader.read_string(ATOM_COLS[17].width as usize);
    true
}

/// The salvage binder: the standard head (serial through the coordinates)
/// is required, occupancy and temp factor are set when their columns hold
/// reals (a failed read has already advanced the cursor past its field),
/// and the wwPDB tail columns are kept when present instead of requiring
/// the pinned blank-column literal.
pub(crate) fn parse_atom_salvage_columns(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(ATOM_SALVAGE_COLS[0].width as usize);
    let crate::payload::RecordPayload::Atom(atom) = record.payload_mut() else {
        unreachable!("atom record without the atom payload")
    };
    if parse_atom_head(reader, atom).is_none() {
        return false;
    }
    for index in [13usize, 14] {
        let (value, ok) = reader.read_real(ATOM_SALVAGE_COLS[index].width as usize);
        if ok {
            if index == 13 {
                atom.occupancy = Some(value);
            } else {
                atom.temp_factor = Some(value);
            }
        }
    }
    reader.skip_chars(ATOM_SALVAGE_COLS[15].width as usize);
    atom.segid = reader.read_string(ATOM_SALVAGE_COLS[16].width as usize);
    atom.element = reader.read_string(ATOM_SALVAGE_COLS[17].width as usize);
    atom.charge = reader.read_string(ATOM_SALVAGE_COLS[18].width as usize);
    // the salvage exists to keep a tail the strict layout refuses; a line
    // whose tail carries no segID, element, or charge has nothing to keep
    // and stays on the junk path (truncated standard lines never reach
    // this binder, and pinned CRLF junk keeps its fallback). An overflow
    // '*' in the tail marks an unrepresentable value — the pinned
    // loud-degradation case — and must not be reclassified as a clean
    // record.
    if atom.segid.is_empty() && atom.element.is_empty() && atom.charge.is_empty() {
        return false;
    }
    if atom.segid.contains('*') || atom.element.contains('*') || atom.charge.contains('*') {
        return false;
    }
    true
}

/// The ZDATOM payload binder: fills the mark_sur extension on a fresh
/// record, so a failed standard attempt leaves nothing behind.
pub(crate) fn parse_zdatom_columns(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(ZDATOM_COLS[0].width as usize);
    let crate::payload::RecordPayload::Atom(atom) = record.payload_mut() else {
        unreachable!("atom record without the atom payload")
    };
    if parse_atom_head(reader, atom).is_none() {
        return false;
    }
    if !reader.match_literals(ZDATOM_COLS[13].fill, ZDATOM_COLS[13].width as usize) {
        return false;
    }
    let mut zdatom = crate::payload::Zdatom::default();
    let (small, ok) = reader.read_int(ZDATOM_COLS[14].width as usize);
    if !ok {
        return false;
    }
    zdatom.kind = small as i32;
    if !reader.match_literals(ZDATOM_COLS[15].fill, ZDATOM_COLS[15].width as usize) {
        return false;
    }
    let (small, ok) = reader.read_int(ZDATOM_COLS[16].width as usize);
    if !ok {
        return false;
    }
    zdatom.surface = small as i32;
    if !reader.match_literals(ZDATOM_COLS[17].fill, ZDATOM_COLS[17].width as usize) {
        return false;
    }
    let (value, ok) = reader.read_real(ZDATOM_COLS[18].width as usize);
    if !ok {
        return false;
    }
    zdatom.rad = value;
    if !reader.match_literals(ZDATOM_COLS[19].fill, ZDATOM_COLS[19].width as usize) {
        return false;
    }
    zdatom.segid = reader.read_string(ZDATOM_COLS[20].width as usize);
    if !reader.match_literals(ZDATOM_COLS[21].fill, ZDATOM_COLS[21].width as usize) {
        return false;
    }
    let (value, ok) = reader.read_real(ZDATOM_COLS[22].width as usize);
    if !ok {
        return false;
    }
    zdatom.chg = value;
    atom.zdatom = Some(zdatom);
    true
}

/// The declared record length: 80 columns for every standard record, 82
/// for a ZDATOM-marked atom; the buffer accommodates the widest layout
/// plus a terminator.
fn declared_length(record: &Record) -> usize {
    if record.is_atom() && record.as_atom().zdatom.is_some() {
        82
    } else {
        80
    }
}

fn write_atom_columns(atom: &crate::payload::AtomRecord, writer: &mut ColumnWriter) {
    writer.write_int(i64::from(atom.serial_num), &ATOM_WRITE_COLS[1]);
    writer.write_string(&atom.name, &ATOM_WRITE_COLS[3]);
    writer.write_char(atom.alt_loc as u8, &ATOM_WRITE_COLS[4]);
    writer.write_string(&atom.residue.name, &ATOM_WRITE_COLS[5]);
    writer.write_char(atom.residue.chain_id as u8, &ATOM_WRITE_COLS[6]);
    writer.write_int(i64::from(atom.residue.seq_num), &ATOM_WRITE_COLS[7]);
    writer.write_char(atom.residue.insert_code as u8, &ATOM_WRITE_COLS[8]);
    writer.write_real(atom.xyz[0], &ATOM_WRITE_COLS[10]);
    writer.write_real(atom.xyz[1], &ATOM_WRITE_COLS[11]);
    writer.write_real(atom.xyz[2], &ATOM_WRITE_COLS[12]);
    writer.write_real(atom.occupancy.unwrap_or(0.0), &ATOM_WRITE_COLS[13]);
    writer.write_real(atom.temp_factor.unwrap_or(0.0), &ATOM_WRITE_COLS[14]);
    writer.write_string(&atom.segid, &ATOM_WRITE_COLS[16]);
    writer.write_string(&atom.element, &ATOM_WRITE_COLS[17]);
    writer.write_string(&atom.charge, &ATOM_WRITE_COLS[18]);
}

fn write_zdatom_columns(
    atom: &crate::payload::AtomRecord,
    zdatom: &crate::payload::Zdatom,
    writer: &mut ColumnWriter,
) {
    writer.write_int(i64::from(atom.serial_num), &ZDATOM_COLS[1]);
    writer.write_string(&atom.name, &ZDATOM_COLS[3]);
    writer.write_char(atom.alt_loc as u8, &ZDATOM_COLS[4]);
    writer.write_string(&atom.residue.name, &ZDATOM_COLS[5]);
    writer.write_char(atom.residue.chain_id as u8, &ZDATOM_COLS[6]);
    writer.write_int(i64::from(atom.residue.seq_num), &ZDATOM_COLS[7]);
    writer.write_char(atom.residue.insert_code as u8, &ZDATOM_COLS[8]);
    writer.write_real(atom.xyz[0], &ZDATOM_COLS[10]);
    writer.write_real(atom.xyz[1], &ZDATOM_COLS[11]);
    writer.write_real(atom.xyz[2], &ZDATOM_COLS[12]);
    writer.write_int(i64::from(zdatom.kind), &ZDATOM_COLS[14]);
    writer.write_int(i64::from(zdatom.surface), &ZDATOM_COLS[16]);
    writer.write_real(zdatom.rad, &ZDATOM_COLS[18]);
    writer.write_string(&zdatom.segid, &ZDATOM_COLS[20]);
    writer.write_real(zdatom.chg, &ZDATOM_COLS[22]);
}

/// Renders the record into the caller's 83-byte buffer, pre-filled with
/// spaces over the declared length, and returns the trailing-blank-trimmed
/// length (keeping at least one character). Families whose write tables
/// have not been ported yet format as empty; the USER records' sequential
/// renderer lands with the USER phase.
pub(crate) fn write_into(
    record: &Record,
    out: &mut [u8; 83],
    context: &crate::record::WriteContext,
) -> usize {
    if crate::record::is_user_family(record.kind()) {
        // the USER records render sequentially (version-dependent prefixes,
        // minimal and fixed-width fields); the layouts stay within the
        // 80-column record length
        let text = user_chars(record, context);
        let length = text.len().min(82);
        out[..length].copy_from_slice(&text.as_bytes()[..length]);
        let mut trimmed = length;
        while trimmed > 1 && is_cxx_space(out[trimmed - 1]) {
            trimmed -= 1;
        }
        out[trimmed] = 0;
        return trimmed;
    }
    let length = declared_length(record);
    out[..length].fill(b' ');
    let mut writer = ColumnWriter::new(&mut out[..length]);
    match record.kind() {
        RecordType::Unknown => {
            let junk = match record.payload() {
                RecordPayload::Unknown(u) => u.junk.as_bytes(),
                _ => unreachable!("UNKNOWN record without the unknown payload"),
            };
            let junk = String::from_utf8_lossy(junk).into_owned();
            writer.write_literal(0, b"UNKNOWN:  ??");
            // the pinned six-column junk window, left-justified at its
            // precision
            writer.write_string(&junk, &text_col(12, 6, true, 6));
            writer.write_literal(18, b"??");
        }
        RecordType::End => writer.write_literal(0, b"END"),
        RecordType::Endmdl => writer.write_literal(0, b"ENDMDL"),
        RecordType::Atom | RecordType::Hetatm | RecordType::Sigatm => {
            let prefix: &[u8] = match record.kind() {
                RecordType::Atom => b"ATOM  ",
                RecordType::Hetatm => b"HETATM",
                _ => b"SIGATM",
            };
            writer.write_literal(0, prefix);
            let atom = record.as_atom();
            if let Some(zdatom) = &atom.zdatom {
                write_zdatom_columns(atom, zdatom, &mut writer);
            } else {
                write_atom_columns(atom, &mut writer);
            }
        }
        RecordType::Author
        | RecordType::Title
        | RecordType::Compnd
        | RecordType::Keywds
        | RecordType::Source
        | RecordType::Mdltyp => {
            let (name, cols, continuation, text): (&[u8], &[ColumnSpec], i32, &str) =
                match record.payload() {
                    RecordPayload::Author(AuthorRecord {
                        continuation,
                        authors,
                    }) => (b"AUTHOR  ", &AUTHOR_COLS, *continuation, authors),
                    RecordPayload::Title(TitleRecord { continuation, text }) => {
                        (b"TITLE   ", &TITLE_COLS, *continuation, text)
                    }
                    RecordPayload::Compnd(CompndRecord {
                        continuation,
                        compound,
                    }) => (b"COMPND ", &COMPND_COLS, *continuation, compound),
                    RecordPayload::Keywds(KeywdsRecord {
                        continuation,
                        keywds,
                    }) => (b"KEYWDS  ", &KEYWDS_COLS, *continuation, keywds),
                    RecordPayload::Source(SourceRecord { continuation, name }) => {
                        (b"SOURCE ", &SOURCE_COLS, *continuation, name)
                    }
                    RecordPayload::Mdltyp(MdltypRecord {
                        continuation,
                        comment,
                    }) => (b"MDLTYP  ", &MDLTYP_COLS, *continuation, comment),
                    _ => unreachable!("continuation-text record without its payload"),
                };
            debug_assert_eq!(name.len(), cols[0].offset as usize);
            writer.write_literal(0, name);
            writer.write_int(i64::from(continuation), &cols[0]);
            writer.write_string(text, &cols[1]);
        }
        RecordType::Expdta => {
            if let RecordPayload::Expdta(ExpdtaRecord {
                continuation,
                technique,
            }) = record.payload()
            {
                writer.write_literal(0, b"EXPDTA  ");
                writer.write_int(i64::from(*continuation), &EXPDTA_COLS[1]);
                writer.write_string(technique, &EXPDTA_COLS[2]);
            }
        }
        RecordType::Helix => {
            write_helix(payload_ref!(record, Helix), &mut writer);
        }
        RecordType::Sheet => {
            write_sheet(payload_ref!(record, Sheet), &mut writer);
        }
        RecordType::Site => {
            write_site(payload_ref!(record, Site), &mut writer);
        }
        RecordType::Ssbond => {
            write_ssbond(payload_ref!(record, Ssbond), &mut writer);
        }
        RecordType::Ter => {
            write_ter(payload_ref!(record, Ter), &mut writer);
        }
        RecordType::Turn => {
            write_turn(payload_ref!(record, Turn), &mut writer);
        }
        RecordType::Cmpont => {
            write_cmpont(payload_ref!(record, Cmpont), &mut writer);
        }
        RecordType::Conect => {
            write_conect(payload_ref!(record, Conect), &mut writer);
        }
        RecordType::Cryst1 => {
            write_cryst1(payload_ref!(record, Cryst1), &mut writer);
        }
        RecordType::Mtrix => {
            write_mtrix(payload_ref!(record, Mtrix), &mut writer);
        }
        RecordType::Origx | RecordType::Scale => {
            write_origx_scale(record, &mut writer, record.kind() == RecordType::Scale);
        }
        RecordType::Symop => {
            write_symop(payload_ref!(record, Symop), &mut writer);
        }
        RecordType::Revdat => {
            write_revdat(payload_ref!(record, Revdat), &mut writer);
        }
        RecordType::Seqres => {
            write_seqres(payload_ref!(record, Seqres), &mut writer);
        }
        RecordType::Split => {
            write_split(payload_ref!(record, Split), &mut writer);
        }
        RecordType::Obslte | RecordType::Sprsde => {
            write_obslte_sprsde(record, &mut writer, record.kind() == RecordType::Sprsde);
        }
        RecordType::Master => {
            write_master(payload_ref!(record, Master), &mut writer);
        }
        RecordType::Aggrgt => {
            write_aggrgt(payload_ref!(record, Aggrgt), &mut writer);
        }
        RecordType::Trnsfm => {
            write_trnsfm(payload_ref!(record, Trnsfm), &mut writer);
        }
        RecordType::Tvect => {
            write_tvect(payload_ref!(record, Tvect), &mut writer);
        }
        RecordType::Het => {
            write_het(payload_ref!(record, Het), &mut writer);
        }
        RecordType::Formul => {
            write_formul(payload_ref!(record, Formul), &mut writer);
        }
        RecordType::Header => {
            write_header(payload_ref!(record, Header), &mut writer);
        }
        RecordType::Caveat => {
            write_caveat(payload_ref!(record, Caveat), &mut writer);
        }
        RecordType::Jrnl => {
            write_jrnl(payload_ref!(record, Jrnl), &mut writer);
        }
        RecordType::Model => {
            write_model(payload_ref!(record, Model), &mut writer);
        }
        RecordType::Anisou | RecordType::Siguij => {
            // the u columns write differently: legacy ANISOU renders %7d (a
            // parsed zero is a right-justified 0) while legacy SIGUIJ
            // renders %7D (a parsed zero is a blank field)
            write_anisou(
                payload_ref!(record, Anisou),
                &mut writer,
                record.kind() == RecordType::Siguij,
            );
        }
        RecordType::Nummdl => {
            write_nummdl(payload_ref!(record, Nummdl), &mut writer);
        }
        RecordType::Ftnote
        | RecordType::Remark
        | RecordType::Symdes
        | RecordType::Mtxdes
        | RecordType::Cmpdes
        | RecordType::Agrdes => {
            write_agrdes(payload_ref!(record, Agrdes), &mut writer, record.kind());
        }
        // Families whose write tables land in later phases format as
        // empty; so do the USER records until their sequential renderer
        // lands.
        _ => {
            out[0] = 0;
            return 0;
        }
    }
    let mut trimmed = length;
    while trimmed > 1 && is_cxx_space(out[trimmed - 1]) {
        trimmed -= 1;
    }
    out[trimmed] = 0;
    trimmed
}

// ---------------------------------------------------------------------------
// Residue-heavy and structural families (R5). Read and write columns
// coincide except where noted (REVDAT, SPLIT, OBSLTE/SPRSDE, HEADER,
// MODEL, NUMMDL have dual tables).
// ---------------------------------------------------------------------------

const HELIX_COLS: [ColumnSpec; 20] = [
    ColumnSpec::new(0, 7, ColumnKind::Skip),
    int_col(7, 3, true),
    lit_col(10, 1),
    text_col(11, 3, false, -1),
    lit_col(14, 1),
    text_col(15, 4, true, -1),
    ColumnSpec::new(19, 1, ColumnKind::Char),
    lit_col(20, 1),
    int_col(21, 4, false),
    ColumnSpec::new(25, 1, ColumnKind::Char),
    lit_col(26, 1),
    text_col(27, 4, true, -1),
    ColumnSpec::new(31, 1, ColumnKind::Char),
    lit_col(32, 1),
    int_col(33, 4, false),
    ColumnSpec::new(37, 1, ColumnKind::Char),
    int_col(38, 2, true),
    text_col(40, 30, true, -1),
    lit_col(70, 1),
    int_col(71, 5, true),
];

const SHEET_COLS: [ColumnSpec; 28] = [
    ColumnSpec::new(0, 6, ColumnKind::Skip),
    int_col(6, 4, true),
    lit_col(10, 1),
    text_col(11, 3, false, -1),
    int_col(14, 2, false),
    lit_col(16, 1),
    text_col(17, 4, true, -1),
    ColumnSpec::new(21, 1, ColumnKind::Char),
    int_col(22, 4, false),
    ColumnSpec::new(26, 1, ColumnKind::Char),
    lit_col(27, 1),
    text_col(28, 4, true, -1),
    ColumnSpec::new(32, 1, ColumnKind::Char),
    int_col(33, 4, false),
    ColumnSpec::new(37, 1, ColumnKind::Char),
    int_col(38, 2, false),
    lit_col(40, 1),
    text_col(41, 4, true, -1),
    text_col(45, 4, true, -1),
    ColumnSpec::new(49, 1, ColumnKind::Char),
    int_col(50, 4, true),
    ColumnSpec::new(54, 1, ColumnKind::Char),
    lit_col(55, 1),
    text_col(56, 4, true, -1),
    text_col(60, 4, true, -1),
    ColumnSpec::new(64, 1, ColumnKind::Char),
    int_col(65, 4, true),
    ColumnSpec::new(69, 1, ColumnKind::Char),
];

const SITE_COLS: [ColumnSpec; 26] = [
    ColumnSpec::new(0, 7, ColumnKind::Skip),
    int_col(7, 3, false),
    lit_col(10, 1),
    text_col(11, 3, false, -1),
    lit_col(14, 1),
    int_col(15, 2, false),
    lit_col(17, 1),
    text_col(18, 4, true, -1),
    ColumnSpec::new(22, 1, ColumnKind::Char),
    int_col(23, 4, true),
    ColumnSpec::new(27, 1, ColumnKind::Char),
    lit_col(28, 1),
    text_col(29, 4, true, -1),
    ColumnSpec::new(33, 1, ColumnKind::Char),
    int_col(34, 4, true),
    ColumnSpec::new(38, 1, ColumnKind::Char),
    lit_col(39, 1),
    text_col(40, 4, true, -1),
    ColumnSpec::new(44, 1, ColumnKind::Char),
    int_col(45, 4, true),
    ColumnSpec::new(49, 1, ColumnKind::Char),
    lit_col(50, 1),
    text_col(51, 4, true, -1),
    ColumnSpec::new(55, 1, ColumnKind::Char),
    int_col(56, 4, true),
    ColumnSpec::new(60, 1, ColumnKind::Char),
];

const SSBOND_COLS: [ColumnSpec; 20] = [
    ColumnSpec::new(0, 7, ColumnKind::Skip),
    int_col(7, 3, true),
    lit_col(10, 1),
    text_col(11, 4, true, -1),
    ColumnSpec::new(15, 1, ColumnKind::Char),
    lit_col(16, 1),
    int_col(17, 4, false),
    ColumnSpec::new(21, 1, ColumnKind::Char),
    lit_col(22, 3),
    text_col(25, 4, true, -1),
    ColumnSpec::new(29, 1, ColumnKind::Char),
    lit_col(30, 1),
    int_col(31, 4, true),
    ColumnSpec::new(35, 1, ColumnKind::Char),
    ColumnSpec::new(36, 23, ColumnKind::Skip),
    int_col(59, 6, true),
    lit_col(65, 1),
    int_col(66, 6, true),
    lit_col(72, 1),
    real_col(73, 5, 2),
];

const TER_COLS: [ColumnSpec; 7] = [
    ColumnSpec::new(0, 6, ColumnKind::Skip),
    int_col(6, 5, false),
    ColumnSpec::new(11, 6, ColumnKind::Skip),
    text_col(17, 4, true, -1),
    ColumnSpec::new(21, 1, ColumnKind::Char),
    int_col(22, 4, false),
    ColumnSpec::new(26, 1, ColumnKind::Char),
];

const TURN_COLS: [ColumnSpec; 16] = [
    ColumnSpec::new(0, 7, ColumnKind::Skip),
    int_col(7, 3, true),
    lit_col(10, 1),
    text_col(11, 3, false, -1),
    lit_col(14, 1),
    text_col(15, 4, true, -1),
    ColumnSpec::new(19, 1, ColumnKind::Char),
    int_col(20, 4, false),
    ColumnSpec::new(24, 1, ColumnKind::Char),
    lit_col(25, 1),
    text_col(26, 4, true, -1),
    ColumnSpec::new(30, 1, ColumnKind::Char),
    int_col(31, 4, false),
    ColumnSpec::new(35, 1, ColumnKind::Char),
    ColumnSpec::new(36, 4, ColumnKind::Skip),
    text_col(40, 30, true, -1),
];

const CMPONT_COLS: [ColumnSpec; 14] = [
    ColumnSpec::new(0, 7, ColumnKind::Skip),
    int_col(7, 3, false),
    lit_col(10, 1),
    text_col(11, 4, false, -1),
    ColumnSpec::new(15, 1, ColumnKind::Char),
    lit_col(16, 1),
    int_col(17, 4, false),
    ColumnSpec::new(21, 1, ColumnKind::Char),
    lit_col(22, 1),
    text_col(23, 4, false, -1),
    ColumnSpec::new(27, 1, ColumnKind::Char),
    lit_col(28, 1),
    int_col(29, 4, false),
    ColumnSpec::new(33, 1, ColumnKind::Char),
];

const CONECT_COLS: [ColumnSpec; 12] = [
    ColumnSpec::new(0, 6, ColumnKind::Skip),
    int_col(6, 5, false),
    int_col(11, 5, true),
    int_col(16, 5, true),
    int_col(21, 5, true),
    int_col(26, 5, true),
    int_col(31, 5, true),
    int_col(36, 5, true),
    int_col(41, 5, true),
    int_col(46, 5, true),
    int_col(51, 5, true),
    int_col(56, 5, true),
];

const CRYST1_COLS: [ColumnSpec; 10] = [
    ColumnSpec::new(0, 6, ColumnKind::Skip),
    real_col(6, 9, 3),
    real_col(15, 9, 3),
    real_col(24, 9, 3),
    real_col(33, 7, 2),
    real_col(40, 7, 2),
    real_col(47, 7, 2),
    lit_col(54, 1),
    text_col(55, 11, true, -1),
    int_col(66, 4, false),
];

const MTRIX_COLS: [ColumnSpec; 11] = [
    ColumnSpec::new(0, 5, ColumnKind::Skip),
    int_col(5, 1, false),
    lit_col(6, 1),
    int_col(7, 3, false),
    real_col(10, 10, 6),
    real_col(20, 10, 6),
    real_col(30, 10, 6),
    ColumnSpec::new(40, 5, ColumnKind::Skip),
    real_col(45, 10, 5),
    lit_col(55, 3),
    int_col(58, 2, true),
];

const ORIGX_SCALE_COLS: [ColumnSpec; 8] = [
    ColumnSpec::new(0, 5, ColumnKind::Skip),
    int_col(5, 1, false),
    ColumnSpec::new(6, 4, ColumnKind::Skip),
    real_col(10, 10, 6),
    real_col(20, 10, 6),
    real_col(30, 10, 6),
    ColumnSpec::new(40, 5, ColumnKind::Skip),
    real_col(45, 10, 5),
];

const SYMOP_COLS: [ColumnSpec; 9] = [
    ColumnSpec::new(0, 5, ColumnKind::Skip),
    int_col(5, 1, false),
    lit_col(6, 1),
    int_col(7, 3, false),
    real_col(10, 10, 6),
    real_col(20, 10, 6),
    real_col(30, 10, 6),
    ColumnSpec::new(40, 5, ColumnKind::Skip),
    real_col(45, 10, 5),
];

const REVDAT_READ_COLS: [ColumnSpec; 17] = [
    ColumnSpec::new(0, 7, ColumnKind::Skip),
    int_col(7, 3, true),
    int_col(10, 2, true),
    lit_col(12, 1),
    text_col(13, 9, true, -1),
    lit_col(22, 1),
    text_col(23, 4, false, -1),
    lit_col(27, 4),
    int_col(31, 1, false),
    lit_col(32, 7),
    text_col(39, 6, true, -1),
    lit_col(45, 1),
    text_col(46, 6, true, -1),
    lit_col(52, 1),
    text_col(53, 6, true, -1),
    lit_col(59, 1),
    text_col(60, 6, true, -1),
];

const REVDAT_WRITE_COLS: [ColumnSpec; 14] = [
    ColumnSpec::new(0, 7, ColumnKind::Skip),
    int_col(7, 3, true),
    int_col(10, 2, true),
    lit_col(12, 1),
    text_col(13, 9, true, -1),
    lit_col(22, 1),
    text_col(23, 4, false, -1),
    lit_col(27, 4),
    int_col(31, 1, false),
    lit_col(32, 7),
    text_col(39, 7, true, -1),
    text_col(46, 7, true, -1),
    text_col(53, 7, true, -1),
    text_col(60, 6, true, -1),
];

const SEQRES_COLS: [ColumnSpec; 21] = [
    ColumnSpec::new(0, 6, ColumnKind::Skip),
    int_col(6, 4, false),
    lit_col(10, 1),
    ColumnSpec::new(11, 1, ColumnKind::Char),
    lit_col(12, 1),
    int_col(13, 4, false),
    lit_col(17, 2),
    text_col(19, 4, true, -1),
    text_col(23, 4, true, -1),
    text_col(27, 4, true, -1),
    text_col(31, 4, true, -1),
    text_col(35, 4, true, -1),
    text_col(39, 4, true, -1),
    text_col(43, 4, true, -1),
    text_col(47, 4, true, -1),
    text_col(51, 4, true, -1),
    text_col(55, 4, true, -1),
    text_col(59, 4, true, -1),
    text_col(63, 4, true, -1),
    text_col(67, 4, true, -1),
    text_col(71, 4, true, -1),
];

const SPLIT_READ_COLS: [ColumnSpec; 30] = {
    let mut cols = [ColumnSpec::new(0, 0, ColumnKind::Skip); 30];
    cols[0] = ColumnSpec::new(0, 8, ColumnKind::Skip);
    cols[1] = int_col(8, 2, true);
    cols[2] = lit_col(10, 1);
    let mut i = 0;
    while i < 14 {
        // the array indexes step by 2 (literal, id pairs); the column
        // offsets step by 5 per pair
        cols[3 + i * 2] = text_col(11 + i as u16 * 5, 4, false, -1);
        if i + 1 < 14 {
            cols[4 + i * 2] = lit_col(15 + i as u16 * 5, 1);
        }
        i += 1;
    }
    cols
};

const SPLIT_WRITE_COLS: [ColumnSpec; 17] = {
    let mut cols = [ColumnSpec::new(0, 0, ColumnKind::Skip); 17];
    cols[0] = ColumnSpec::new(0, 8, ColumnKind::Skip);
    cols[1] = int_col(8, 2, true);
    cols[2] = lit_col(10, 1);
    let mut i = 0;
    while i < 13 {
        cols[3 + i] = text_col(11 + i as u16 * 5, 5, true, -1);
        i += 1;
    }
    cols[16] = text_col(76, 4, true, -1);
    cols
};

const OBSLTE_READ_COLS: [ColumnSpec; 24] = {
    let mut cols = [ColumnSpec::new(0, 0, ColumnKind::Skip); 24];
    cols[0] = ColumnSpec::new(0, 8, ColumnKind::Skip);
    cols[1] = int_col(8, 2, true);
    cols[2] = lit_col(10, 1);
    cols[3] = text_col(11, 9, true, -1);
    cols[4] = lit_col(20, 1);
    cols[5] = text_col(21, 4, false, -1);
    cols[6] = ColumnSpec::new(25, 6, ColumnKind::Skip);
    let mut i = 0;
    while i < 9 {
        // the array indexes step by 2 (literal, id pairs); the column
        // offsets step by 5 per pair
        cols[7 + i * 2] = text_col(31 + i as u16 * 5, 4, false, -1);
        if i + 1 < 9 {
            cols[8 + i * 2] = lit_col(35 + i as u16 * 5, 1);
        }
        i += 1;
    }
    cols
};

const OBSLTE_WRITE_COLS: [ColumnSpec; 15] = {
    let mut cols = [ColumnSpec::new(0, 0, ColumnKind::Skip); 15];
    cols[0] = ColumnSpec::new(0, 8, ColumnKind::Skip);
    cols[1] = int_col(8, 2, true);
    cols[2] = lit_col(10, 1);
    cols[3] = text_col(11, 9, true, -1);
    cols[4] = lit_col(20, 1);
    cols[5] = text_col(21, 10, true, -1);
    let mut i = 0;
    while i < 8 {
        cols[6 + i] = text_col(31 + i as u16 * 5, 5, true, -1);
        i += 1;
    }
    cols[14] = text_col(71, 4, true, -1);
    cols
};

const MASTER_COLS: [ColumnSpec; 13] = [
    ColumnSpec::new(0, 10, ColumnKind::Skip),
    int_col(10, 5, false),
    int_col(15, 5, false),
    int_col(20, 5, false),
    int_col(25, 5, false),
    int_col(30, 5, false),
    int_col(35, 5, false),
    int_col(40, 5, false),
    int_col(45, 5, false),
    int_col(50, 5, false),
    int_col(55, 5, false),
    int_col(60, 5, false),
    int_col(65, 5, false),
];

const AGGRGT_COLS: [ColumnSpec; 34] = {
    let mut cols = [ColumnSpec::new(0, 0, ColumnKind::Skip); 34];
    cols[0] = ColumnSpec::new(0, 7, ColumnKind::Skip);
    cols[1] = int_col(7, 3, false);
    cols[2] = lit_col(10, 1);
    cols[3] = int_col(11, 3, false);
    let mut i = 0;
    while i < 14 {
        // the array indexes step by 2 (literal, int pairs); the column
        // offsets step by 4 per pair. The C++ table carries two trailing
        // entries (columns 70-73) no binder touches; they are ported
        // verbatim.
        cols[4 + i * 2] = lit_col(14 + i as u16 * 4, 1);
        cols[5 + i * 2] = int_col(15 + i as u16 * 4, 3, false);
        i += 1;
    }
    cols[32] = lit_col(70, 1);
    cols[33] = int_col(71, 3, false);
    cols
};

const TRNSFM_COLS: [ColumnSpec; 6] = [
    ColumnSpec::new(0, 7, ColumnKind::Skip),
    int_col(7, 3, false),
    lit_col(10, 1),
    int_col(11, 3, false),
    lit_col(14, 1),
    int_col(15, 3, false),
];

const TVECT_COLS: [ColumnSpec; 6] = [
    ColumnSpec::new(0, 7, ColumnKind::Skip),
    int_col(7, 3, true),
    real_col(10, 10, 5),
    real_col(20, 10, 5),
    real_col(30, 10, 5),
    text_col(40, 30, true, -1),
];

const HET_COLS: [ColumnSpec; 10] = [
    ColumnSpec::new(0, 7, ColumnKind::Skip),
    text_col(7, 4, true, -1),
    lit_col(11, 1),
    ColumnSpec::new(12, 1, ColumnKind::Char),
    int_col(13, 4, false),
    ColumnSpec::new(17, 1, ColumnKind::Char),
    lit_col(18, 2),
    int_col(20, 5, false),
    ColumnSpec::new(25, 5, ColumnKind::Skip),
    text_col(30, 40, true, -1),
];

const FORMUL_COLS: [ColumnSpec; 7] = [
    ColumnSpec::new(0, 8, ColumnKind::Skip),
    int_col(8, 2, true),
    lit_col(10, 2),
    text_col(12, 4, true, -1),
    int_col(16, 2, true),
    ColumnSpec::new(18, 1, ColumnKind::Char),
    text_col(19, 51, true, -1),
];

const HEADER_COLS: [ColumnSpec; 5] = [
    ColumnSpec::new(0, 10, ColumnKind::Skip),
    text_col(10, 40, true, -1),
    text_col(50, 9, false, -1),
    lit_col(59, 3),
    text_col(62, 4, false, -1),
];

// HEADER writes a different geometry than it reads: the legacy writer
// renders the date left-justified in 11 columns followed by a literal
// space (so a short or spilled date sits at the left of its field),
// while the reader slices a 9-column date. Well-formed 9-character
// dates render identically either way; an overlong classification that
// spills into the date columns does not.
const HEADER_WRITE_COLS: [ColumnSpec; 5] = [
    ColumnSpec::new(0, 10, ColumnKind::Skip),
    text_col(10, 40, true, -1),
    text_col(50, 11, true, -1),
    lit_col(61, 1),
    text_col(62, 4, true, -1),
];

const CAVEAT_COLS: [ColumnSpec; 6] = [
    ColumnSpec::new(0, 8, ColumnKind::Skip),
    int_col(8, 2, true),
    lit_col(10, 1),
    text_col(11, 4, false, -1),
    lit_col(15, 4),
    text_col(19, 60, true, -1),
];

const JRNL_COLS: [ColumnSpec; 2] = [
    ColumnSpec::new(0, 12, ColumnKind::Skip),
    text_col(12, 67, true, -1),
];

// The description family reads identically but writes in two styles:
// FTNOTE and REMARK render %3D (zero as blanks) and a left-justified
// text, while AGRDES, SYMDES, MTXDES, and CMPDES render a plain %3d and
// a right-justified 68-column text.
const AGRDES_COLS: [ColumnSpec; 4] = [
    ColumnSpec::new(0, 7, ColumnKind::Skip),
    int_col(7, 3, true),
    lit_col(10, 1),
    text_col(11, 68, true, -1),
];

const AGRDES_PLAIN_WRITE_COLS: [ColumnSpec; 4] = [
    ColumnSpec::new(0, 7, ColumnKind::Skip),
    int_col(7, 3, false),
    lit_col(10, 1),
    text_col(11, 68, false, -1),
];

// ANISOU and SIGUIJ share the atom-layout identification columns and the
// six %7D thermal tensors (zero rendered as blanks on write).
const ANISOU_COLS: [ColumnSpec; 16] = [
    ColumnSpec::new(0, 6, ColumnKind::Skip),
    int_col(6, 5, false),
    lit_col(11, 1),
    text_col(12, 4, true, -1),
    ColumnSpec::new(16, 1, ColumnKind::Char),
    text_col(17, 4, true, -1),
    ColumnSpec::new(21, 1, ColumnKind::Char),
    int_col(22, 4, false),
    ColumnSpec::new(26, 1, ColumnKind::Char),
    lit_col(27, 1),
    int_col(28, 7, false),
    int_col(35, 7, false),
    int_col(42, 7, false),
    int_col(49, 7, false),
    int_col(56, 7, false),
    int_col(63, 7, false),
];

// SIGUIJ writes the same layout as ANISOU except that the u columns use
// the zero-as-blank emitter (%7D), as the legacy write table does.
const SIGUIJ_WRITE_COLS: [ColumnSpec; 16] = [
    ColumnSpec::new(0, 6, ColumnKind::Skip),
    int_col(6, 5, false),
    lit_col(11, 1),
    text_col(12, 4, true, -1),
    ColumnSpec::new(16, 1, ColumnKind::Char),
    text_col(17, 4, true, -1),
    ColumnSpec::new(21, 1, ColumnKind::Char),
    int_col(22, 4, false),
    ColumnSpec::new(26, 1, ColumnKind::Char),
    lit_col(27, 1),
    int_col(28, 7, true),
    int_col(35, 7, true),
    int_col(42, 7, true),
    int_col(49, 7, true),
    int_col(56, 7, true),
    int_col(63, 7, true),
];

// MODEL reads its number from columns 7-14 (non-standard layout used by
// the repository fixtures) but writes %5d at columns 10-14; the pinned
// quirk round-trips because both parse to the same value.
const MODEL_READ_COLS: [ColumnSpec; 2] = [
    ColumnSpec::new(0, 6, ColumnKind::Skip),
    int_col(6, 8, false),
];

const MODEL_WRITE_COLS: [ColumnSpec; 2] = [
    ColumnSpec::new(0, 9, ColumnKind::Skip),
    int_col(9, 5, false),
];

const NUMMDL_COLS: [ColumnSpec; 2] = [
    ColumnSpec::new(0, 10, ColumnKind::Skip),
    int_col(10, 4, false),
];

const NUMMDL_WRITE_COLS: [ColumnSpec; 2] = [
    ColumnSpec::new(0, 10, ColumnKind::Skip),
    ColumnSpec {
        offset: 10,
        width: 4,
        kind: ColumnKind::Int,
        places: 0,
        left_justify: true,
        fill: b' ',
        zero_as_blank: false,
        precision: -1,
    },
];

/// Reads one Residue group (name, chain, sequence, insertion code) at the
/// given column base; the sequence number is required.
fn read_residue(
    reader: &mut ColumnReader,
    cols: &[ColumnSpec],
    base: usize,
) -> Option<crate::payload::Residue> {
    let name = reader.read_string(cols[base].width as usize);
    let chain_id = read_char(reader, cols[base + 1].width as usize);
    let (seq, ok) = reader.read_int(cols[base + 2].width as usize);
    if !ok {
        return None;
    }
    let insert_code = read_char(reader, cols[base + 3].width as usize);
    Some(crate::payload::Residue {
        name,
        chain_id,
        seq_num: seq as i32,
        insert_code,
    })
}

fn write_residue(
    residue: &crate::payload::Residue,
    writer: &mut ColumnWriter,
    cols: &[ColumnSpec],
    base: usize,
) {
    writer.write_string(&residue.name, &cols[base]);
    writer.write_char(residue.chain_id as u8, &cols[base + 1]);
    writer.write_int(i64::from(residue.seq_num), &cols[base + 2]);
    writer.write_char(residue.insert_code as u8, &cols[base + 3]);
}

/// Writes the family's record-name prefix, asserting it exactly fills the
/// region before the first column.
fn write_family_prefix(writer: &mut ColumnWriter, name: &[u8], cols: &[ColumnSpec]) {
    let expected = if cols[0].kind == ColumnKind::Skip {
        cols[0].width as usize
    } else {
        cols[0].offset as usize
    };
    debug_assert_eq!(name.len(), expected);
    writer.write_literal(0, name);
}

/// Reads one residue group whose columns sit around a separator literal
/// (the HELIX/SSBOND/CMPONT `%4s%c %4d%c` shape): name and chain at
/// base/base+1, the literal at base+2, sequence and insertion code at
/// base+3/base+4.
fn read_residue_separated(
    reader: &mut ColumnReader,
    cols: &[ColumnSpec],
    base: usize,
) -> Option<crate::payload::Residue> {
    let name = reader.read_string(cols[base].width as usize);
    let chain_id = read_char(reader, cols[base + 1].width as usize);
    if !reader.match_literals(cols[base + 2].fill, cols[base + 2].width as usize) {
        return None;
    }
    let (seq, ok) = reader.read_int(cols[base + 3].width as usize);
    if !ok {
        return None;
    }
    let insert_code = read_char(reader, cols[base + 4].width as usize);
    Some(crate::payload::Residue {
        name,
        chain_id,
        seq_num: seq as i32,
        insert_code,
    })
}

fn write_residue_separated(
    residue: &crate::payload::Residue,
    writer: &mut ColumnWriter,
    cols: &[ColumnSpec],
    base: usize,
) {
    writer.write_string(&residue.name, &cols[base]);
    writer.write_char(residue.chain_id as u8, &cols[base + 1]);
    writer.write_int(i64::from(residue.seq_num), &cols[base + 3]);
    writer.write_char(residue.insert_code as u8, &cols[base + 4]);
}

fn parse_helix(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(HELIX_COLS[0].width as usize);
    let h = payload_mut!(record, Helix);
    let (v, ok) = reader.read_int(HELIX_COLS[1].width as usize);
    if !ok {
        return None;
    }
    h.serial_num = v as i32;
    if !reader.match_literals(HELIX_COLS[2].fill, HELIX_COLS[2].width as usize) {
        return None;
    }
    h.id = reader.read_string(HELIX_COLS[3].width as usize);
    if !reader.match_literals(HELIX_COLS[4].fill, HELIX_COLS[4].width as usize) {
        return None;
    }
    for i in 0..2 {
        if i > 0 && !reader.match_literals(HELIX_COLS[10].fill, HELIX_COLS[10].width as usize) {
            return None;
        }
        h.residues[i] = read_residue_separated(reader, &HELIX_COLS, 5 + i * 6)?;
    }
    let (v, ok) = reader.read_int(HELIX_COLS[16].width as usize);
    if !ok {
        return None;
    }
    h.kind = v as i32;
    h.comment = reader.read_string(HELIX_COLS[17].width as usize);
    if !reader.match_literals(HELIX_COLS[18].fill, HELIX_COLS[18].width as usize) {
        return None;
    }
    let (v, ok) = reader.read_int(HELIX_COLS[19].width as usize);
    if !ok {
        return None;
    }
    h.length = v as i32;
    Some(())
}

fn write_helix(h: &crate::payload::HelixRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"HELIX  ", &HELIX_COLS);
    writer.write_int(i64::from(h.serial_num), &HELIX_COLS[1]);
    writer.write_string(&h.id, &HELIX_COLS[3]);
    for i in 0..2 {
        write_residue_separated(&h.residues[i], writer, &HELIX_COLS, 5 + i * 6);
    }
    writer.write_int(i64::from(h.kind), &HELIX_COLS[16]);
    writer.write_string(&h.comment, &HELIX_COLS[17]);
    writer.write_int(i64::from(h.length), &HELIX_COLS[19]);
}

fn parse_sheet(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(SHEET_COLS[0].width as usize);
    let s = payload_mut!(record, Sheet);
    let (v, ok) = reader.read_int(SHEET_COLS[1].width as usize);
    if !ok {
        return None;
    }
    s.strand_num = v as i32;
    if !reader.match_literals(SHEET_COLS[2].fill, SHEET_COLS[2].width as usize) {
        return None;
    }
    s.id = reader.read_string(SHEET_COLS[3].width as usize);
    let (v, ok) = reader.read_int(SHEET_COLS[4].width as usize);
    if !ok {
        return None;
    }
    s.count = v as i32;
    if !reader.match_literals(SHEET_COLS[5].fill, SHEET_COLS[5].width as usize) {
        return None;
    }
    s.residues[0] = read_residue(reader, &SHEET_COLS, 6)?;
    if !reader.match_literals(SHEET_COLS[10].fill, SHEET_COLS[10].width as usize) {
        return None;
    }
    s.residues[1] = read_residue(reader, &SHEET_COLS, 11)?;
    let (v, ok) = reader.read_int(SHEET_COLS[15].width as usize);
    if !ok {
        return None;
    }
    s.sense = v as i32;
    if !reader.match_literals(SHEET_COLS[16].fill, SHEET_COLS[16].width as usize) {
        return None;
    }
    s.atoms[0].name = reader.read_string(SHEET_COLS[17].width as usize);
    s.atoms[0].residue = read_residue(reader, &SHEET_COLS, 18)?;
    if !reader.match_literals(SHEET_COLS[22].fill, SHEET_COLS[22].width as usize) {
        return None;
    }
    s.atoms[1].name = reader.read_string(SHEET_COLS[23].width as usize);
    s.atoms[1].residue = read_residue(reader, &SHEET_COLS, 24)?;
    Some(())
}

fn write_sheet(s: &crate::payload::SheetRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"SHEET ", &SHEET_COLS);
    writer.write_int(i64::from(s.strand_num), &SHEET_COLS[1]);
    writer.write_string(&s.id, &SHEET_COLS[3]);
    writer.write_int(i64::from(s.count), &SHEET_COLS[4]);
    write_residue(&s.residues[0], writer, &SHEET_COLS, 6);
    write_residue(&s.residues[1], writer, &SHEET_COLS, 11);
    writer.write_int(i64::from(s.sense), &SHEET_COLS[15]);
    writer.write_string(&s.atoms[0].name, &SHEET_COLS[17]);
    write_residue(&s.atoms[0].residue, writer, &SHEET_COLS, 18);
    writer.write_string(&s.atoms[1].name, &SHEET_COLS[23]);
    write_residue(&s.atoms[1].residue, writer, &SHEET_COLS, 24);
}

fn parse_site(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(SITE_COLS[0].width as usize);
    let s = payload_mut!(record, Site);
    let (v, ok) = reader.read_int(SITE_COLS[1].width as usize);
    if !ok {
        return None;
    }
    s.seq_num = v as i32;
    if !reader.match_literals(SITE_COLS[2].fill, SITE_COLS[2].width as usize) {
        return None;
    }
    s.id = reader.read_string(SITE_COLS[3].width as usize);
    if !reader.match_literals(SITE_COLS[4].fill, SITE_COLS[4].width as usize) {
        return None;
    }
    let (v, ok) = reader.read_int(SITE_COLS[5].width as usize);
    if !ok {
        return None;
    }
    s.count = v as i32;
    for i in 0..4 {
        let base = 6 + i * 5;
        if !reader.match_literals(SITE_COLS[base].fill, SITE_COLS[base].width as usize) {
            return None;
        }
        s.residues[i] = read_residue(reader, &SITE_COLS, base + 1)?;
    }
    Some(())
}

fn write_site(s: &crate::payload::SiteRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"SITE   ", &SITE_COLS);
    writer.write_int(i64::from(s.seq_num), &SITE_COLS[1]);
    writer.write_string(&s.id, &SITE_COLS[3]);
    writer.write_int(i64::from(s.count), &SITE_COLS[5]);
    for i in 0..4 {
        write_residue(&s.residues[i], writer, &SITE_COLS, 7 + i * 5);
    }
}

fn parse_ssbond(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(SSBOND_COLS[0].width as usize);
    let s = payload_mut!(record, Ssbond);
    let (v, ok) = reader.read_int(SSBOND_COLS[1].width as usize);
    if !ok {
        return None;
    }
    s.seq_num = v as i32;
    if !reader.match_literals(SSBOND_COLS[2].fill, SSBOND_COLS[2].width as usize) {
        return None;
    }
    for i in 0..2 {
        if i > 0 && !reader.match_literals(SSBOND_COLS[8].fill, SSBOND_COLS[8].width as usize) {
            return None;
        }
        s.residues[i] = read_residue_separated(reader, &SSBOND_COLS, 3 + i * 6)?;
    }
    reader.skip_chars(SSBOND_COLS[14].width as usize);
    let (v, ok) = reader.read_int(SSBOND_COLS[15].width as usize);
    if !ok {
        return None;
    }
    s.sym1 = v as i32;
    if !reader.match_literals(SSBOND_COLS[16].fill, SSBOND_COLS[16].width as usize) {
        return None;
    }
    let (v, ok) = reader.read_int(SSBOND_COLS[17].width as usize);
    if !ok {
        return None;
    }
    s.sym2 = v as i32;
    if !reader.match_literals(SSBOND_COLS[18].fill, SSBOND_COLS[18].width as usize) {
        return None;
    }
    let (v, ok) = reader.read_real(SSBOND_COLS[19].width as usize);
    if !ok {
        return None;
    }
    s.length = v;
    Some(())
}

fn write_ssbond(s: &crate::payload::SsbondRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"SSBOND ", &SSBOND_COLS);
    writer.write_int(i64::from(s.seq_num), &SSBOND_COLS[1]);
    for i in 0..2 {
        write_residue_separated(&s.residues[i], writer, &SSBOND_COLS, 3 + i * 6);
    }
    writer.write_int(i64::from(s.sym1), &SSBOND_COLS[15]);
    writer.write_int(i64::from(s.sym2), &SSBOND_COLS[17]);
    writer.write_real(s.length, &SSBOND_COLS[19]);
}

fn parse_ter(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(TER_COLS[0].width as usize);
    let t = payload_mut!(record, Ter);
    let (v, ok) = reader.read_int(TER_COLS[1].width as usize);
    if !ok {
        return None;
    }
    t.serial_num = v as i32;
    reader.skip_chars(TER_COLS[2].width as usize);
    t.residue = read_residue(reader, &TER_COLS, 3)?;
    Some(())
}

fn write_ter(t: &crate::payload::TerRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"TER   ", &TER_COLS);
    writer.write_int(i64::from(t.serial_num), &TER_COLS[1]);
    write_residue(&t.residue, writer, &TER_COLS, 3);
}

fn parse_turn(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(TURN_COLS[0].width as usize);
    let t = payload_mut!(record, Turn);
    let (v, ok) = reader.read_int(TURN_COLS[1].width as usize);
    if !ok {
        return None;
    }
    t.seq_num = v as i32;
    if !reader.match_literals(TURN_COLS[2].fill, TURN_COLS[2].width as usize) {
        return None;
    }
    t.id = reader.read_string(TURN_COLS[3].width as usize);
    if !reader.match_literals(TURN_COLS[4].fill, TURN_COLS[4].width as usize) {
        return None;
    }
    t.residues[0] = read_residue(reader, &TURN_COLS, 5)?;
    if !reader.match_literals(TURN_COLS[9].fill, TURN_COLS[9].width as usize) {
        return None;
    }
    t.residues[1] = read_residue(reader, &TURN_COLS, 10)?;
    reader.skip_chars(TURN_COLS[14].width as usize);
    t.comment = reader.read_string(TURN_COLS[15].width as usize);
    Some(())
}

fn write_turn(t: &crate::payload::TurnRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"TURN   ", &TURN_COLS);
    writer.write_int(i64::from(t.seq_num), &TURN_COLS[1]);
    writer.write_string(&t.id, &TURN_COLS[3]);
    write_residue(&t.residues[0], writer, &TURN_COLS, 5);
    write_residue(&t.residues[1], writer, &TURN_COLS, 10);
    writer.write_string(&t.comment, &TURN_COLS[15]);
}

fn parse_cmpont(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(CMPONT_COLS[0].width as usize);
    let c = payload_mut!(record, Cmpont);
    let (v, ok) = reader.read_int(CMPONT_COLS[1].width as usize);
    if !ok {
        return None;
    }
    c.seq_num = v as i32;
    if !reader.match_literals(CMPONT_COLS[2].fill, CMPONT_COLS[2].width as usize) {
        return None;
    }
    for i in 0..2 {
        if i > 0 && !reader.match_literals(CMPONT_COLS[8].fill, CMPONT_COLS[8].width as usize) {
            return None;
        }
        c.residues[i] = read_residue_separated(reader, &CMPONT_COLS, 3 + i * 6)?;
    }
    Some(())
}

fn write_cmpont(c: &crate::payload::CmpontRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"CMPONT ", &CMPONT_COLS);
    writer.write_int(i64::from(c.seq_num), &CMPONT_COLS[1]);
    for i in 0..2 {
        write_residue_separated(&c.residues[i], writer, &CMPONT_COLS, 3 + i * 6);
    }
}

fn parse_conect(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(CONECT_COLS[0].width as usize);
    let c = payload_mut!(record, Conect);
    let (v, ok) = reader.read_int(CONECT_COLS[1].width as usize);
    if !ok {
        return None;
    }
    c.serial_num = v as i32;
    // columns 2-5: covalent[0..3]; columns 6-7: bonds[0].hydrogen[0..1];
    // column 8: bonds[0].salt; columns 9-10: bonds[1].hydrogen[0..1];
    // column 11: bonds[1].salt
    for i in 0..4 {
        let (v, ok) = reader.read_int(CONECT_COLS[2 + i].width as usize);
        if !ok {
            return None;
        }
        c.covalent[i] = v as i32;
    }
    let (v, ok) = reader.read_int(CONECT_COLS[6].width as usize);
    if !ok {
        return None;
    }
    c.bonds[0].hydrogen[0] = v as i32;
    let (v, ok) = reader.read_int(CONECT_COLS[7].width as usize);
    if !ok {
        return None;
    }
    c.bonds[0].hydrogen[1] = v as i32;
    let (v, ok) = reader.read_int(CONECT_COLS[8].width as usize);
    if !ok {
        return None;
    }
    c.bonds[0].salt = v as i32;
    let (v, ok) = reader.read_int(CONECT_COLS[9].width as usize);
    if !ok {
        return None;
    }
    c.bonds[1].hydrogen[0] = v as i32;
    let (v, ok) = reader.read_int(CONECT_COLS[10].width as usize);
    if !ok {
        return None;
    }
    c.bonds[1].hydrogen[1] = v as i32;
    let (v, ok) = reader.read_int(CONECT_COLS[11].width as usize);
    if !ok {
        return None;
    }
    c.bonds[1].salt = v as i32;
    Some(())
}

fn write_conect(c: &crate::payload::ConectRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"CONECT", &CONECT_COLS);
    writer.write_int(i64::from(c.serial_num), &CONECT_COLS[1]);
    for i in 0..4 {
        writer.write_int(i64::from(c.covalent[i]), &CONECT_COLS[2 + i]);
    }
    writer.write_int(i64::from(c.bonds[0].hydrogen[0]), &CONECT_COLS[6]);
    writer.write_int(i64::from(c.bonds[0].hydrogen[1]), &CONECT_COLS[7]);
    writer.write_int(i64::from(c.bonds[0].salt), &CONECT_COLS[8]);
    writer.write_int(i64::from(c.bonds[1].hydrogen[0]), &CONECT_COLS[9]);
    writer.write_int(i64::from(c.bonds[1].hydrogen[1]), &CONECT_COLS[10]);
    writer.write_int(i64::from(c.bonds[1].salt), &CONECT_COLS[11]);
}

fn parse_cryst1(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(CRYST1_COLS[0].width as usize);
    let c = payload_mut!(record, Cryst1);
    for (index, field) in CRYST1_COLS[1..7].iter().enumerate() {
        let (v, ok) = reader.read_real(field.width as usize);
        if !ok {
            return None;
        }
        match index {
            0 => c.a = v,
            1 => c.b = v,
            2 => c.c = v,
            3 => c.alpha = v,
            4 => c.beta = v,
            _ => c.gamma = v,
        }
    }
    if !reader.match_literals(CRYST1_COLS[7].fill, CRYST1_COLS[7].width as usize) {
        return None;
    }
    c.space_grp = reader.read_string(CRYST1_COLS[8].width as usize);
    let (v, ok) = reader.read_int(CRYST1_COLS[9].width as usize);
    if !ok {
        return None;
    }
    c.z = v as i32;
    Some(())
}

fn write_cryst1(c: &crate::payload::Cryst1Record, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"CRYST1", &CRYST1_COLS);
    for (value, field) in [
        (c.a, &CRYST1_COLS[1]),
        (c.b, &CRYST1_COLS[2]),
        (c.c, &CRYST1_COLS[3]),
        (c.alpha, &CRYST1_COLS[4]),
        (c.beta, &CRYST1_COLS[5]),
        (c.gamma, &CRYST1_COLS[6]),
    ] {
        writer.write_real(value, field);
    }
    writer.write_string(&c.space_grp, &CRYST1_COLS[8]);
    writer.write_int(i64::from(c.z), &CRYST1_COLS[9]);
}

fn parse_mtrix(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(MTRIX_COLS[0].width as usize);
    let m = payload_mut!(record, Mtrix);
    let (v, ok) = reader.read_int(MTRIX_COLS[1].width as usize);
    if !ok {
        return None;
    }
    m.row_num = v as i32;
    if !reader.match_literals(MTRIX_COLS[2].fill, MTRIX_COLS[2].width as usize) {
        return None;
    }
    let (v, ok) = reader.read_int(MTRIX_COLS[3].width as usize);
    if !ok {
        return None;
    }
    m.serial_num = v as i32;
    for (index, field) in MTRIX_COLS[4..7].iter().enumerate() {
        let (v, ok) = reader.read_real(field.width as usize);
        if !ok {
            return None;
        }
        match index {
            0 => m.m1 = v,
            1 => m.m2 = v,
            _ => m.m3 = v,
        }
    }
    reader.skip_chars(MTRIX_COLS[7].width as usize);
    let (v, ok) = reader.read_real(MTRIX_COLS[8].width as usize);
    if !ok {
        return None;
    }
    m.v = v;
    if !reader.match_literals(MTRIX_COLS[9].fill, MTRIX_COLS[9].width as usize) {
        return None;
    }
    let (v, ok) = reader.read_int(MTRIX_COLS[10].width as usize);
    if !ok {
        return None;
    }
    m.given = v as i32;
    Some(())
}

fn write_mtrix(m: &crate::payload::MtrixRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"MTRIX", &MTRIX_COLS);
    writer.write_int(i64::from(m.row_num), &MTRIX_COLS[1]);
    writer.write_int(i64::from(m.serial_num), &MTRIX_COLS[3]);
    for (value, field) in [
        (m.m1, &MTRIX_COLS[4]),
        (m.m2, &MTRIX_COLS[5]),
        (m.m3, &MTRIX_COLS[6]),
    ] {
        writer.write_real(value, field);
    }
    writer.write_real(m.v, &MTRIX_COLS[8]);
    writer.write_int(i64::from(m.given), &MTRIX_COLS[10]);
}

fn parse_origx_scale(reader: &mut ColumnReader, record: &mut Record, scale: bool) -> Option<()> {
    reader.skip_chars(ORIGX_SCALE_COLS[0].width as usize);
    let (row, ok) = reader.read_int(ORIGX_SCALE_COLS[1].width as usize);
    if !ok {
        return None;
    }
    reader.skip_chars(ORIGX_SCALE_COLS[2].width as usize);
    let mut values = [0.0f64; 4];
    for (index, field) in ORIGX_SCALE_COLS[3..6].iter().enumerate() {
        let (v, ok) = reader.read_real(field.width as usize);
        if !ok {
            return None;
        }
        values[index] = v;
    }
    reader.skip_chars(ORIGX_SCALE_COLS[6].width as usize);
    let (v, ok) = reader.read_real(ORIGX_SCALE_COLS[7].width as usize);
    if !ok {
        return None;
    }
    values[3] = v;
    if scale {
        let s = payload_mut!(record, Scale);
        s.row_num = row as i32;
        [s.s1, s.s2, s.s3] = values[..3].try_into().unwrap();
        s.u = values[3];
    } else {
        let o = payload_mut!(record, Origx);
        o.row_num = row as i32;
        [o.o1, o.o2, o.o3] = values[..3].try_into().unwrap();
        o.t = values[3];
    }
    Some(())
}

fn write_origx_scale(record: &Record, writer: &mut ColumnWriter, scale: bool) {
    write_family_prefix(
        writer,
        if scale { b"SCALE" } else { b"ORIGX" },
        &ORIGX_SCALE_COLS,
    );
    if scale {
        let s = payload_ref!(record, Scale);
        writer.write_int(i64::from(s.row_num), &ORIGX_SCALE_COLS[1]);
        for (value, field) in [
            (s.s1, &ORIGX_SCALE_COLS[3]),
            (s.s2, &ORIGX_SCALE_COLS[4]),
            (s.s3, &ORIGX_SCALE_COLS[5]),
            (s.u, &ORIGX_SCALE_COLS[7]),
        ] {
            writer.write_real(value, field);
        }
    } else {
        let o = payload_ref!(record, Origx);
        writer.write_int(i64::from(o.row_num), &ORIGX_SCALE_COLS[1]);
        for (value, field) in [
            (o.o1, &ORIGX_SCALE_COLS[3]),
            (o.o2, &ORIGX_SCALE_COLS[4]),
            (o.o3, &ORIGX_SCALE_COLS[5]),
            (o.t, &ORIGX_SCALE_COLS[7]),
        ] {
            writer.write_real(value, field);
        }
    }
}

fn parse_symop(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(SYMOP_COLS[0].width as usize);
    let s = payload_mut!(record, Symop);
    let (v, ok) = reader.read_int(SYMOP_COLS[1].width as usize);
    if !ok {
        return None;
    }
    s.row_num = v as i32;
    if !reader.match_literals(SYMOP_COLS[2].fill, SYMOP_COLS[2].width as usize) {
        return None;
    }
    let (v, ok) = reader.read_int(SYMOP_COLS[3].width as usize);
    if !ok {
        return None;
    }
    s.serial_num = v as i32;
    for (index, field) in SYMOP_COLS[4..7].iter().enumerate() {
        let (v, ok) = reader.read_real(field.width as usize);
        if !ok {
            return None;
        }
        match index {
            0 => s.s1 = v,
            1 => s.s2 = v,
            _ => s.s3 = v,
        }
    }
    reader.skip_chars(SYMOP_COLS[7].width as usize);
    let (v, ok) = reader.read_real(SYMOP_COLS[8].width as usize);
    if !ok {
        return None;
    }
    s.t = v;
    Some(())
}

fn write_symop(s: &crate::payload::SymopRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"SYMOP", &SYMOP_COLS);
    writer.write_int(i64::from(s.row_num), &SYMOP_COLS[1]);
    writer.write_int(i64::from(s.serial_num), &SYMOP_COLS[3]);
    for (value, field) in [
        (s.s1, &SYMOP_COLS[4]),
        (s.s2, &SYMOP_COLS[5]),
        (s.s3, &SYMOP_COLS[6]),
        (s.t, &SYMOP_COLS[8]),
    ] {
        writer.write_real(value, field);
    }
}

fn parse_revdat(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(REVDAT_READ_COLS[0].width as usize);
    let r = payload_mut!(record, Revdat);
    for (index, field) in [(1usize, 0usize), (2, 1)] {
        let (v, ok) = reader.read_int(REVDAT_READ_COLS[index].width as usize);
        if !ok {
            return None;
        }
        if field == 0 {
            r.modification = v as i32;
        } else {
            r.continuation = v as i32;
        }
    }
    if !reader.match_literals(REVDAT_READ_COLS[3].fill, REVDAT_READ_COLS[3].width as usize) {
        return None;
    }
    r.timestamp = reader.read_string(REVDAT_READ_COLS[4].width as usize);
    if !reader.match_literals(REVDAT_READ_COLS[5].fill, REVDAT_READ_COLS[5].width as usize) {
        return None;
    }
    r.id = reader.read_string(REVDAT_READ_COLS[6].width as usize);
    if !reader.match_literals(REVDAT_READ_COLS[7].fill, REVDAT_READ_COLS[7].width as usize) {
        return None;
    }
    let (v, ok) = reader.read_int(REVDAT_READ_COLS[8].width as usize);
    if !ok {
        return None;
    }
    r.mod_type = v as i32;
    if !reader.match_literals(REVDAT_READ_COLS[9].fill, REVDAT_READ_COLS[9].width as usize) {
        return None;
    }
    for i in 0..4 {
        r.record[i] = reader.read_string(REVDAT_READ_COLS[10 + i * 2].width as usize);
        if i + 1 < 4
            && !reader.match_literals(
                REVDAT_READ_COLS[11 + i * 2].fill,
                REVDAT_READ_COLS[11 + i * 2].width as usize,
            )
        {
            return None;
        }
    }
    Some(())
}

fn write_revdat(r: &crate::payload::RevdatRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"REVDAT ", &REVDAT_WRITE_COLS);
    writer.write_int(i64::from(r.modification), &REVDAT_WRITE_COLS[1]);
    writer.write_int(i64::from(r.continuation), &REVDAT_WRITE_COLS[2]);
    writer.write_string(&r.timestamp, &REVDAT_WRITE_COLS[4]);
    writer.write_string(&r.id, &REVDAT_WRITE_COLS[6]);
    writer.write_int(i64::from(r.mod_type), &REVDAT_WRITE_COLS[8]);
    for i in 0..4 {
        writer.write_string(&r.record[i], &REVDAT_WRITE_COLS[10 + i]);
    }
}

fn parse_seqres(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(SEQRES_COLS[0].width as usize);
    let s = payload_mut!(record, Seqres);
    let (v, ok) = reader.read_int(SEQRES_COLS[1].width as usize);
    if !ok {
        return None;
    }
    s.serial_num = v as i32;
    if !reader.match_literals(SEQRES_COLS[2].fill, SEQRES_COLS[2].width as usize) {
        return None;
    }
    s.chain_id = read_char(reader, SEQRES_COLS[3].width as usize);
    if !reader.match_literals(SEQRES_COLS[4].fill, SEQRES_COLS[4].width as usize) {
        return None;
    }
    let (v, ok) = reader.read_int(SEQRES_COLS[5].width as usize);
    if !ok {
        return None;
    }
    s.count = v as i32;
    if !reader.match_literals(SEQRES_COLS[6].fill, SEQRES_COLS[6].width as usize) {
        return None;
    }
    for i in 0..13 {
        s.names[i] = reader.read_string(SEQRES_COLS[7 + i].width as usize);
    }
    Some(())
}

fn write_seqres(s: &crate::payload::SeqresRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"SEQRES", &SEQRES_COLS);
    writer.write_int(i64::from(s.serial_num), &SEQRES_COLS[1]);
    writer.write_char(s.chain_id as u8, &SEQRES_COLS[3]);
    writer.write_int(i64::from(s.count), &SEQRES_COLS[5]);
    for i in 0..13 {
        writer.write_string(&s.names[i], &SEQRES_COLS[7 + i]);
    }
}

fn parse_split(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(SPLIT_READ_COLS[0].width as usize);
    let s = payload_mut!(record, Split);
    let (v, ok) = reader.read_int(SPLIT_READ_COLS[1].width as usize);
    if !ok {
        return None;
    }
    s.continuation = v as i32;
    if !reader.match_literals(SPLIT_READ_COLS[2].fill, SPLIT_READ_COLS[2].width as usize) {
        return None;
    }
    for i in 0..14 {
        s.id_map[i] = reader.read_string(SPLIT_READ_COLS[3 + i * 2].width as usize);
        if i + 1 < 14
            && !reader.match_literals(
                SPLIT_READ_COLS[4 + i * 2].fill,
                SPLIT_READ_COLS[4 + i * 2].width as usize,
            )
        {
            return None;
        }
    }
    Some(())
}

fn write_split(s: &crate::payload::SplitRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"SPLIT   ", &SPLIT_WRITE_COLS);
    writer.write_int(i64::from(s.continuation), &SPLIT_WRITE_COLS[1]);
    for i in 0..13 {
        writer.write_string(&s.id_map[i], &SPLIT_WRITE_COLS[3 + i]);
    }
    writer.write_string(&s.id_map[13], &SPLIT_WRITE_COLS[16]);
}

fn parse_obslte_sprsde(reader: &mut ColumnReader, record: &mut Record, sprsde: bool) -> Option<()> {
    reader.skip_chars(OBSLTE_READ_COLS[0].width as usize);
    let (continuation, ok) = reader.read_int(OBSLTE_READ_COLS[1].width as usize);
    if !ok {
        return None;
    }
    if !reader.match_literals(OBSLTE_READ_COLS[2].fill, OBSLTE_READ_COLS[2].width as usize) {
        return None;
    }
    let timestamp = reader.read_string(OBSLTE_READ_COLS[3].width as usize);
    if !reader.match_literals(OBSLTE_READ_COLS[4].fill, OBSLTE_READ_COLS[4].width as usize) {
        return None;
    }
    let id = reader.read_string(OBSLTE_READ_COLS[5].width as usize);
    reader.skip_chars(OBSLTE_READ_COLS[6].width as usize);
    let mut ids: [String; 9] = std::array::from_fn(|_| String::new());
    for i in 0..9 {
        ids[i] = reader.read_string(OBSLTE_READ_COLS[7 + i * 2].width as usize);
        if i + 1 < 9
            && !reader.match_literals(
                OBSLTE_READ_COLS[8 + i * 2].fill,
                OBSLTE_READ_COLS[8 + i * 2].width as usize,
            )
        {
            return None;
        }
    }
    if sprsde {
        let s = payload_mut!(record, Sprsde);
        s.continuation = continuation as i32;
        s.timestamp = timestamp;
        s.id = id;
        s.supersede = ids;
    } else {
        let o = payload_mut!(record, Obslte);
        o.continuation = continuation as i32;
        o.timestamp = timestamp;
        o.old_id = id;
        o.id_map = ids;
    }
    Some(())
}

fn write_obslte_sprsde(record: &Record, writer: &mut ColumnWriter, sprsde: bool) {
    write_family_prefix(
        writer,
        if sprsde { b"SPRSDE  " } else { b"OBSLTE  " },
        &OBSLTE_WRITE_COLS,
    );
    if sprsde {
        let s = payload_ref!(record, Sprsde);
        writer.write_int(i64::from(s.continuation), &OBSLTE_WRITE_COLS[1]);
        writer.write_string(&s.timestamp, &OBSLTE_WRITE_COLS[3]);
        writer.write_string(&s.id, &OBSLTE_WRITE_COLS[5]);
        for i in 0..8 {
            writer.write_string(&s.supersede[i], &OBSLTE_WRITE_COLS[6 + i]);
        }
        writer.write_string(&s.supersede[8], &OBSLTE_WRITE_COLS[14]);
    } else {
        let o = payload_ref!(record, Obslte);
        writer.write_int(i64::from(o.continuation), &OBSLTE_WRITE_COLS[1]);
        writer.write_string(&o.timestamp, &OBSLTE_WRITE_COLS[3]);
        writer.write_string(&o.old_id, &OBSLTE_WRITE_COLS[5]);
        for i in 0..8 {
            writer.write_string(&o.id_map[i], &OBSLTE_WRITE_COLS[6 + i]);
        }
        writer.write_string(&o.id_map[8], &OBSLTE_WRITE_COLS[14]);
    }
}

fn parse_master(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(MASTER_COLS[0].width as usize);
    let m = payload_mut!(record, Master);
    let fields = [
        &mut m.num_remark,
        &mut m.num_ftnote,
        &mut m.num_het,
        &mut m.num_helix,
        &mut m.num_sheet,
        &mut m.num_turn,
        &mut m.num_site,
        &mut m.num_transform,
        &mut m.num_coordinate,
        &mut m.num_ter,
        &mut m.num_conect,
        &mut m.num_seqres,
    ];
    for (index, field) in fields.into_iter().enumerate() {
        let (v, ok) = reader.read_int(MASTER_COLS[1 + index].width as usize);
        if !ok {
            return None;
        }
        *field = v as i32;
    }
    Some(())
}

fn write_master(m: &crate::payload::MasterRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"MASTER    ", &MASTER_COLS);
    let fields = [
        m.num_remark,
        m.num_ftnote,
        m.num_het,
        m.num_helix,
        m.num_sheet,
        m.num_turn,
        m.num_site,
        m.num_transform,
        m.num_coordinate,
        m.num_ter,
        m.num_conect,
        m.num_seqres,
    ];
    for (index, value) in fields.iter().enumerate() {
        writer.write_int(i64::from(*value), &MASTER_COLS[1 + index]);
    }
}

fn parse_aggrgt(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(AGGRGT_COLS[0].width as usize);
    let a = payload_mut!(record, Aggrgt);
    let (v, ok) = reader.read_int(AGGRGT_COLS[1].width as usize);
    if !ok {
        return None;
    }
    a.serial_num = v as i32;
    if !reader.match_literals(AGGRGT_COLS[2].fill, AGGRGT_COLS[2].width as usize) {
        return None;
    }
    let (v, ok) = reader.read_int(AGGRGT_COLS[3].width as usize);
    if !ok {
        return None;
    }
    a.num_components = v as i32;
    for i in 0..14 {
        if !reader.match_literals(
            AGGRGT_COLS[4 + i * 2].fill,
            AGGRGT_COLS[4 + i * 2].width as usize,
        ) {
            return None;
        }
        let (v, ok) = reader.read_int(AGGRGT_COLS[5 + i * 2].width as usize);
        if !ok {
            return None;
        }
        a.cmpont_serial_nums[i] = v as i32;
    }
    Some(())
}

fn write_aggrgt(a: &crate::payload::AggrgtRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"AGGRGT ", &AGGRGT_COLS);
    writer.write_int(i64::from(a.serial_num), &AGGRGT_COLS[1]);
    writer.write_int(i64::from(a.num_components), &AGGRGT_COLS[3]);
    for i in 0..14 {
        writer.write_int(i64::from(a.cmpont_serial_nums[i]), &AGGRGT_COLS[5 + i * 2]);
    }
}

fn parse_trnsfm(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(TRNSFM_COLS[0].width as usize);
    let t = payload_mut!(record, Trnsfm);
    let (v, ok) = reader.read_int(TRNSFM_COLS[1].width as usize);
    if !ok {
        return None;
    }
    t.result_serial_num = v as i32;
    if !reader.match_literals(TRNSFM_COLS[2].fill, TRNSFM_COLS[2].width as usize) {
        return None;
    }
    let (v, ok) = reader.read_int(TRNSFM_COLS[3].width as usize);
    if !ok {
        return None;
    }
    t.apply_serial_num = v as i32;
    if !reader.match_literals(TRNSFM_COLS[4].fill, TRNSFM_COLS[4].width as usize) {
        return None;
    }
    let (v, ok) = reader.read_int(TRNSFM_COLS[5].width as usize);
    if !ok {
        return None;
    }
    t.source_serial_num = v as i32;
    Some(())
}

fn write_trnsfm(t: &crate::payload::TrnsfmRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"TRNSFM ", &TRNSFM_COLS);
    writer.write_int(i64::from(t.result_serial_num), &TRNSFM_COLS[1]);
    writer.write_int(i64::from(t.apply_serial_num), &TRNSFM_COLS[3]);
    writer.write_int(i64::from(t.source_serial_num), &TRNSFM_COLS[5]);
}

fn parse_tvect(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(TVECT_COLS[0].width as usize);
    let t = payload_mut!(record, Tvect);
    let (v, ok) = reader.read_int(TVECT_COLS[1].width as usize);
    if !ok {
        return None;
    }
    t.serial_num = v as i32;
    for (index, field) in TVECT_COLS[2..5].iter().enumerate() {
        let (v, ok) = reader.read_real(field.width as usize);
        if !ok {
            return None;
        }
        match index {
            0 => t.t1 = v,
            1 => t.t2 = v,
            _ => t.t3 = v,
        }
    }
    t.comment = reader.read_string(TVECT_COLS[5].width as usize);
    Some(())
}

fn write_tvect(t: &crate::payload::TvectRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"TVECT  ", &TVECT_COLS);
    writer.write_int(i64::from(t.serial_num), &TVECT_COLS[1]);
    for (value, field) in [
        (t.t1, &TVECT_COLS[2]),
        (t.t2, &TVECT_COLS[3]),
        (t.t3, &TVECT_COLS[4]),
    ] {
        writer.write_real(value, field);
    }
    writer.write_string(&t.comment, &TVECT_COLS[5]);
}

fn parse_het(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(HET_COLS[0].width as usize);
    let h = payload_mut!(record, Het);
    h.het_grp.name = reader.read_string(HET_COLS[1].width as usize);
    if !reader.match_literals(HET_COLS[2].fill, HET_COLS[2].width as usize) {
        return None;
    }
    h.het_grp.chain_id = read_char(reader, HET_COLS[3].width as usize);
    let (v, ok) = reader.read_int(HET_COLS[4].width as usize);
    if !ok {
        return None;
    }
    h.het_grp.seq_num = v as i32;
    h.het_grp.insert_code = read_char(reader, HET_COLS[5].width as usize);
    if !reader.match_literals(HET_COLS[6].fill, HET_COLS[6].width as usize) {
        return None;
    }
    let (v, ok) = reader.read_int(HET_COLS[7].width as usize);
    if !ok {
        return None;
    }
    h.num_atoms = v as i32;
    reader.skip_chars(HET_COLS[8].width as usize);
    h.text = reader.read_string(HET_COLS[9].width as usize);
    Some(())
}

fn write_het(h: &crate::payload::HetRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"HET    ", &HET_COLS);
    writer.write_string(&h.het_grp.name, &HET_COLS[1]);
    writer.write_char(h.het_grp.chain_id as u8, &HET_COLS[3]);
    writer.write_int(i64::from(h.het_grp.seq_num), &HET_COLS[4]);
    writer.write_char(h.het_grp.insert_code as u8, &HET_COLS[5]);
    writer.write_int(i64::from(h.num_atoms), &HET_COLS[7]);
    writer.write_string(&h.text, &HET_COLS[9]);
}

fn parse_formul(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(FORMUL_COLS[0].width as usize);
    let f = payload_mut!(record, Formul);
    let (v, ok) = reader.read_int(FORMUL_COLS[1].width as usize);
    if !ok {
        return None;
    }
    f.component = v as i32;
    if !reader.match_literals(FORMUL_COLS[2].fill, FORMUL_COLS[2].width as usize) {
        return None;
    }
    f.het_id = reader.read_string(FORMUL_COLS[3].width as usize);
    let (v, ok) = reader.read_int(FORMUL_COLS[4].width as usize);
    if !ok {
        return None;
    }
    f.continuation = v as i32;
    f.exclude = read_char(reader, FORMUL_COLS[5].width as usize);
    f.formula = reader.read_string(FORMUL_COLS[6].width as usize);
    Some(())
}

fn write_formul(f: &crate::payload::FormulRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"FORMUL  ", &FORMUL_COLS);
    writer.write_int(i64::from(f.component), &FORMUL_COLS[1]);
    writer.write_string(&f.het_id, &FORMUL_COLS[3]);
    writer.write_int(i64::from(f.continuation), &FORMUL_COLS[4]);
    writer.write_char(f.exclude as u8, &FORMUL_COLS[5]);
    writer.write_string(&f.formula, &FORMUL_COLS[6]);
}

fn parse_header(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(HEADER_COLS[0].width as usize);
    let h = payload_mut!(record, Header);
    h.classification = reader.read_string(HEADER_COLS[1].width as usize);
    h.timestamp = reader.read_string(HEADER_COLS[2].width as usize);
    if !reader.match_literals(HEADER_COLS[3].fill, HEADER_COLS[3].width as usize) {
        return None;
    }
    h.id = reader.read_string(HEADER_COLS[4].width as usize);
    Some(())
}

fn write_header(h: &crate::payload::HeaderRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"HEADER    ", &HEADER_WRITE_COLS);
    writer.write_string(&h.classification, &HEADER_WRITE_COLS[1]);
    writer.write_string(&h.timestamp, &HEADER_WRITE_COLS[2]);
    writer.write_string(&h.id, &HEADER_WRITE_COLS[4]);
}

fn parse_caveat(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(CAVEAT_COLS[0].width as usize);
    let c = payload_mut!(record, Caveat);
    let (v, ok) = reader.read_int(CAVEAT_COLS[1].width as usize);
    if !ok {
        return None;
    }
    c.continuation = v as i32;
    if !reader.match_literals(CAVEAT_COLS[2].fill, CAVEAT_COLS[2].width as usize) {
        return None;
    }
    c.id = reader.read_string(CAVEAT_COLS[3].width as usize);
    if !reader.match_literals(CAVEAT_COLS[4].fill, CAVEAT_COLS[4].width as usize) {
        return None;
    }
    c.text = reader.read_string(CAVEAT_COLS[5].width as usize);
    Some(())
}

fn write_caveat(c: &crate::payload::CaveatRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"CAVEAT  ", &CAVEAT_COLS);
    writer.write_int(i64::from(c.continuation), &CAVEAT_COLS[1]);
    writer.write_string(&c.id, &CAVEAT_COLS[3]);
    writer.write_string(&c.text, &CAVEAT_COLS[5]);
}

fn parse_jrnl(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(JRNL_COLS[0].width as usize);
    let j = payload_mut!(record, Jrnl);
    j.text = reader.read_string(JRNL_COLS[1].width as usize);
    Some(())
}

fn write_jrnl(j: &crate::payload::JrnlRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"JRNL        ", &JRNL_COLS);
    writer.write_string(&j.text, &JRNL_COLS[1]);
}

fn parse_agrdes(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(AGRDES_COLS[0].width as usize);
    let a = payload_mut!(record, Agrdes);
    let (v, ok) = reader.read_int(AGRDES_COLS[1].width as usize);
    if !ok {
        return None;
    }
    a.num = v as i32;
    if !reader.match_literals(AGRDES_COLS[2].fill, AGRDES_COLS[2].width as usize) {
        return None;
    }
    a.text = reader.read_string(AGRDES_COLS[3].width as usize);
    Some(())
}

fn write_agrdes(a: &crate::payload::AgrdesRecord, writer: &mut ColumnWriter, kind: RecordType) {
    // the description family reads identically but writes in two styles:
    // FTNOTE and REMARK render %3D (zero as blanks) and a left-justified
    // text; AGRDES, SYMDES, MTXDES, and CMPDES render a plain %3d and a
    // right-justified 68-column text
    let blank_zero = matches!(kind, RecordType::Ftnote | RecordType::Remark);
    let (name, cols): (&[u8], &[ColumnSpec; 4]) = if blank_zero {
        (
            match kind {
                RecordType::Ftnote => b"FTNOTE ",
                _ => b"REMARK ",
            },
            &AGRDES_COLS,
        )
    } else {
        (
            match kind {
                RecordType::Symdes => b"SYMDES ",
                RecordType::Mtxdes => b"MTXDES ",
                RecordType::Cmpdes => b"CMPDES ",
                _ => b"AGRDES ",
            },
            &AGRDES_PLAIN_WRITE_COLS,
        )
    };
    write_family_prefix(writer, name, cols);
    writer.write_int(i64::from(a.num), &cols[1]);
    writer.write_string(&a.text, &cols[3]);
}

fn parse_anisou(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(ANISOU_COLS[0].width as usize);
    let a = payload_mut!(record, Anisou);
    let (v, ok) = reader.read_int(ANISOU_COLS[1].width as usize);
    if !ok {
        return None;
    }
    a.serial_num = v as i32;
    if !reader.match_literals(ANISOU_COLS[2].fill, ANISOU_COLS[2].width as usize) {
        return None;
    }
    a.name = reader.read_string(ANISOU_COLS[3].width as usize);
    a.alt_loc = read_char(reader, ANISOU_COLS[4].width as usize);
    a.residue.name = reader.read_string(ANISOU_COLS[5].width as usize);
    a.residue.chain_id = read_char(reader, ANISOU_COLS[6].width as usize);
    let (v, ok) = reader.read_int(ANISOU_COLS[7].width as usize);
    if !ok {
        return None;
    }
    a.residue.seq_num = v as i32;
    a.residue.insert_code = read_char(reader, ANISOU_COLS[8].width as usize);
    if !reader.match_literals(ANISOU_COLS[9].fill, ANISOU_COLS[9].width as usize) {
        return None;
    }
    for i in 0..6 {
        let (v, ok) = reader.read_int(ANISOU_COLS[10 + i].width as usize);
        if !ok {
            return None;
        }
        a.u[i] = v as i32;
    }
    Some(())
}

fn write_anisou(a: &crate::payload::AnisouRecord, writer: &mut ColumnWriter, zero_blank: bool) {
    let cols: &[ColumnSpec; 16] = if zero_blank {
        &SIGUIJ_WRITE_COLS
    } else {
        &ANISOU_COLS
    };
    write_family_prefix(writer, if zero_blank { b"SIGUIJ" } else { b"ANISOU" }, cols);
    writer.write_int(i64::from(a.serial_num), &cols[1]);
    writer.write_string(&a.name, &cols[3]);
    writer.write_char(a.alt_loc as u8, &cols[4]);
    writer.write_string(&a.residue.name, &cols[5]);
    writer.write_char(a.residue.chain_id as u8, &cols[6]);
    writer.write_int(i64::from(a.residue.seq_num), &cols[7]);
    writer.write_char(a.residue.insert_code as u8, &cols[8]);
    for i in 0..6 {
        writer.write_int(i64::from(a.u[i]), &cols[10 + i]);
    }
}

fn parse_model(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(MODEL_READ_COLS[0].width as usize);
    let (v, ok) = reader.read_int(MODEL_READ_COLS[1].width as usize);
    if !ok {
        return None;
    }
    payload_mut!(record, Model).num = v as i32;
    Some(())
}

fn write_model(m: &crate::payload::ModelRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"MODEL    ", &MODEL_WRITE_COLS);
    writer.write_int(i64::from(m.num), &MODEL_WRITE_COLS[1]);
}

fn parse_nummdl(reader: &mut ColumnReader, record: &mut Record) -> Option<()> {
    reader.skip_chars(NUMMDL_COLS[0].width as usize);
    let (v, ok) = reader.read_int(NUMMDL_COLS[1].width as usize);
    if !ok {
        return None;
    }
    payload_mut!(record, Nummdl).number = v as i32;
    Some(())
}

fn write_nummdl(n: &crate::payload::NummdlRecord, writer: &mut ColumnWriter) {
    write_family_prefix(writer, b"NUMMDL    ", &NUMMDL_WRITE_COLS);
    writer.write_int(i64::from(n.number), &NUMMDL_WRITE_COLS[1]);
}

/// Dispatches one residue-heavy or structural family line to its binder.
pub(crate) fn parse_family(line: &str, kind: RecordType) -> Option<Record> {
    let mut reader = ColumnReader::new(line.as_bytes());
    let mut record = Record::new(kind);
    let ok = match kind {
        RecordType::Helix => parse_helix(&mut reader, &mut record),
        RecordType::Sheet => parse_sheet(&mut reader, &mut record),
        RecordType::Site => parse_site(&mut reader, &mut record),
        RecordType::Ssbond => parse_ssbond(&mut reader, &mut record),
        RecordType::Ter => parse_ter(&mut reader, &mut record),
        RecordType::Turn => parse_turn(&mut reader, &mut record),
        RecordType::Cmpont => parse_cmpont(&mut reader, &mut record),
        RecordType::Conect => parse_conect(&mut reader, &mut record),
        RecordType::Cryst1 => parse_cryst1(&mut reader, &mut record),
        RecordType::Mtrix => parse_mtrix(&mut reader, &mut record),
        RecordType::Origx | RecordType::Scale => {
            parse_origx_scale(&mut reader, &mut record, kind == RecordType::Scale)
        }
        RecordType::Symop => parse_symop(&mut reader, &mut record),
        RecordType::Revdat => parse_revdat(&mut reader, &mut record),
        RecordType::Seqres => parse_seqres(&mut reader, &mut record),
        RecordType::Split => parse_split(&mut reader, &mut record),
        RecordType::Obslte | RecordType::Sprsde => {
            parse_obslte_sprsde(&mut reader, &mut record, kind == RecordType::Sprsde)
        }
        RecordType::Master => parse_master(&mut reader, &mut record),
        RecordType::Aggrgt => parse_aggrgt(&mut reader, &mut record),
        RecordType::Trnsfm => parse_trnsfm(&mut reader, &mut record),
        RecordType::Tvect => parse_tvect(&mut reader, &mut record),
        RecordType::Het => parse_het(&mut reader, &mut record),
        RecordType::Formul => parse_formul(&mut reader, &mut record),
        RecordType::Header => parse_header(&mut reader, &mut record),
        RecordType::Caveat => parse_caveat(&mut reader, &mut record),
        RecordType::Jrnl => parse_jrnl(&mut reader, &mut record),
        RecordType::Model => parse_model(&mut reader, &mut record),
        RecordType::Nummdl => parse_nummdl(&mut reader, &mut record),
        RecordType::Anisou | RecordType::Siguij => parse_anisou(&mut reader, &mut record),
        RecordType::Ftnote
        | RecordType::Remark
        | RecordType::Symdes
        | RecordType::Mtxdes
        | RecordType::Cmpdes
        | RecordType::Agrdes => parse_agrdes(&mut reader, &mut record),
        // handled by their dedicated paths in Record::parse
        RecordType::Author
        | RecordType::Title
        | RecordType::Compnd
        | RecordType::Keywds
        | RecordType::Source
        | RecordType::Mdltyp
        | RecordType::Expdta
        | RecordType::Atom
        | RecordType::Hetatm
        | RecordType::Sigatm
        | RecordType::End
        | RecordType::Endmdl
        | RecordType::Unknown => return None,
        // families whose tables land in later phases
        _ => return None,
    };
    if ok.is_some() { Some(record) } else { None }
}

#[doc(hidden)]
pub fn __probe_aggrgt() {
    for (i, c) in AGGRGT_COLS.iter().enumerate() {
        eprintln!(
            "[{i:2}] off={} w={} kind={:?}",
            c.offset,
            c.width,
            match c.kind {
                ColumnKind::Skip => "Skip",
                ColumnKind::Literal => "Lit",
                ColumnKind::Int => "Int",
                ColumnKind::Real => "Real",
                ColumnKind::Str => "Str",
                ColumnKind::Char => "Char",
            }
        );
    }
}

// ---------------------------------------------------------------------------
// USER records (R6). The PDBRUN layouts are version-dependent (v5 and v6
// tables); the v5 libc scanf paths use whitespace-delimited tokens instead
// of fixed columns, with dedicated bounded parsers.
// ---------------------------------------------------------------------------

const USER_PDBRUN_COLS: [ColumnSpec; 3] = [
    ColumnSpec::new(0, 12, ColumnKind::Skip),
    lit_col(12, 1),
    int_col(13, 2, false),
];
const USER_EYE_POS_COLS: [ColumnSpec; 7] = [
    ColumnSpec::new(0, 12, ColumnKind::Skip),
    lit_col(12, 1),
    real_col(13, 9, 3),
    lit_col(22, 1),
    real_col(23, 9, 3),
    lit_col(32, 1),
    real_col(33, 9, 3),
];
const USER_WINDOW_COLS: [ColumnSpec; 13] = [
    ColumnSpec::new(0, 12, ColumnKind::Skip),
    lit_col(12, 1),
    real_col(13, 9, 3),
    lit_col(22, 1),
    real_col(23, 9, 3),
    lit_col(32, 1),
    real_col(33, 9, 3),
    lit_col(42, 1),
    real_col(43, 9, 3),
    lit_col(52, 1),
    real_col(53, 9, 3),
    lit_col(62, 1),
    real_col(63, 9, 3),
];
const USER_FOCUS_COLS: [ColumnSpec; 3] = [
    ColumnSpec::new(0, 11, ColumnKind::Skip),
    lit_col(11, 2),
    real_col(13, 9, 3),
];
const USER_VIEWPORT_COLS: [ColumnSpec; 9] = [
    ColumnSpec::new(0, 14, ColumnKind::Skip),
    lit_col(14, 1),
    real_col(15, 9, 3),
    lit_col(24, 1),
    real_col(25, 9, 3),
    lit_col(34, 1),
    real_col(35, 9, 3),
    lit_col(44, 1),
    real_col(45, 9, 3),
];
const USER_BG_COLOR_COLS: [ColumnSpec; 7] = [
    ColumnSpec::new(0, 13, ColumnKind::Skip),
    lit_col(13, 1),
    real_col(14, 5, 3),
    lit_col(19, 1),
    real_col(20, 5, 3),
    lit_col(25, 1),
    real_col(26, 5, 3),
];
const USER_RADIUS_COLS: [ColumnSpec; 3] = [
    ColumnSpec::new(0, 12, ColumnKind::Skip),
    lit_col(12, 1),
    real_col(13, 7, 3),
];
const USER_OBJECT_COLS: [ColumnSpec; 3] = [
    ColumnSpec::new(0, 12, ColumnKind::Skip),
    lit_col(12, 1),
    int_col(13, 3, false),
];
const USER_ANGLE6_COLS: [ColumnSpec; 11] = [
    ColumnSpec::new(0, 11, ColumnKind::Skip),
    lit_col(11, 1),
    int_col(12, 6, false),
    lit_col(18, 1),
    int_col(19, 6, false),
    lit_col(24, 1),
    int_col(25, 6, false),
    lit_col(30, 1),
    int_col(31, 6, false),
    lit_col(36, 1),
    real_col(37, 9, 3),
];
const USER_ANGLE5_COLS: [ColumnSpec; 13] = [
    ColumnSpec::new(0, 11, ColumnKind::Skip),
    lit_col(11, 1),
    int_col(12, 2, false),
    lit_col(14, 1),
    int_col(15, 6, false),
    lit_col(21, 1),
    int_col(22, 6, false),
    lit_col(27, 1),
    int_col(28, 6, false),
    lit_col(33, 1),
    int_col(34, 6, false),
    lit_col(39, 1),
    real_col(40, 8, 3),
];
const USER_DISTANCE6_COLS: [ColumnSpec; 7] = [
    ColumnSpec::new(0, 14, ColumnKind::Skip),
    lit_col(14, 1),
    int_col(15, 6, false),
    lit_col(21, 1),
    int_col(22, 6, false),
    lit_col(27, 1),
    real_col(28, 9, 3),
];
const USER_DISTANCE5_COLS: [ColumnSpec; 9] = [
    ColumnSpec::new(0, 14, ColumnKind::Skip),
    lit_col(14, 1),
    int_col(15, 2, false),
    lit_col(17, 1),
    int_col(18, 6, false),
    lit_col(24, 1),
    int_col(25, 6, false),
    lit_col(31, 1),
    real_col(32, 8, 3),
];
const USER_FILE6_COLS: [ColumnSpec; 5] = [
    ColumnSpec::new(0, 10, ColumnKind::Skip),
    lit_col(10, 1),
    int_col(11, 4, false),
    lit_col(15, 1),
    text_col(16, 56, true, -1),
];
const USER_FILE5_COLS: [ColumnSpec; 3] = [
    ColumnSpec::new(0, 10, ColumnKind::Skip),
    lit_col(10, 1),
    text_col(11, 61, true, -1),
];
const USER_MARKNAME6_COLS: [ColumnSpec; 3] = [
    ColumnSpec::new(0, 14, ColumnKind::Skip),
    lit_col(14, 1),
    text_col(15, 57, true, -1),
];
const USER_MARK6_COLS: [ColumnSpec; 3] = [
    ColumnSpec::new(0, 10, ColumnKind::Skip),
    lit_col(10, 1),
    text_col(11, 57, true, -1),
];
const USER_CNAME6_COLS: [ColumnSpec; 9] = [
    ColumnSpec::new(0, 11, ColumnKind::Skip),
    lit_col(11, 1),
    real_col(12, 5, 3),
    lit_col(17, 1),
    real_col(18, 5, 3),
    lit_col(23, 1),
    real_col(24, 5, 3),
    lit_col(29, 1),
    text_col(30, 38, true, -1),
];
const USER_CHAIN6_COLS: [ColumnSpec; 5] = [
    ColumnSpec::new(0, 11, ColumnKind::Skip),
    lit_col(11, 1),
    int_col(12, 6, false),
    lit_col(18, 1),
    int_col(19, 6, false),
];
const USER_GFX_BEGIN6_COLS: [ColumnSpec; 3] = [
    ColumnSpec::new(0, 15, ColumnKind::Skip),
    lit_col(15, 1),
    text_col(16, 32, true, -1),
];
const USER_GFX_COLOR6_COLS: [ColumnSpec; 9] = [
    ColumnSpec::new(0, 15, ColumnKind::Skip),
    lit_col(15, 1),
    real_col(16, 5, 3),
    lit_col(21, 1),
    real_col(22, 5, 3),
    lit_col(27, 1),
    real_col(28, 5, 3),
    lit_col(33, 1),
    text_col(34, 38, true, -1),
];
const USER_GFX_POINT6_COLS: [ColumnSpec; 7] = [
    ColumnSpec::new(0, 16, ColumnKind::Skip),
    lit_col(16, 1),
    real_col(17, 9, 3),
    lit_col(26, 1),
    real_col(27, 9, 3),
    lit_col(36, 1),
    real_col(37, 9, 3),
];
const USER_GFX_TEXT_POS6_COLS: [ColumnSpec; 7] = [
    ColumnSpec::new(0, 17, ColumnKind::Skip),
    lit_col(17, 1),
    real_col(18, 9, 3),
    lit_col(27, 1),
    real_col(28, 9, 3),
    lit_col(37, 1),
    real_col(38, 9, 3),
];
const USER_GFX_FONT6_COLS: [ColumnSpec; 5] = [
    ColumnSpec::new(0, 14, ColumnKind::Skip),
    lit_col(14, 1),
    int_col(15, 3, false),
    lit_col(18, 1),
    text_col(19, 53, true, -1),
];
const USER_GFX_LABEL6_COLS: [ColumnSpec; 3] = [
    ColumnSpec::new(0, 15, ColumnKind::Skip),
    lit_col(15, 1),
    text_col(16, 56, true, -1),
];
const USER_GFX_MOVE5_COLS: [ColumnSpec; 7] = [
    ColumnSpec::new(0, 14, ColumnKind::Skip),
    lit_col(14, 1),
    real_col(15, 9, 3),
    lit_col(24, 1),
    real_col(25, 9, 3),
    lit_col(34, 1),
    real_col(35, 9, 3),
];
const USER_GFX_MARKER5_COLS: [ColumnSpec; 7] = [
    ColumnSpec::new(0, 16, ColumnKind::Skip),
    lit_col(16, 1),
    real_col(17, 9, 3),
    lit_col(26, 1),
    real_col(27, 9, 3),
    lit_col(36, 1),
    real_col(37, 9, 3),
];
const USER_GFX_POINT5_COLS: [ColumnSpec; 7] = [
    ColumnSpec::new(0, 15, ColumnKind::Skip),
    lit_col(15, 1),
    real_col(16, 9, 3),
    lit_col(25, 1),
    real_col(26, 9, 3),
    lit_col(35, 1),
    real_col(36, 9, 3),
];
const USER_COLS: [ColumnSpec; 3] = [
    ColumnSpec::new(0, 4, ColumnKind::Skip),
    text_col(4, 2, false, -1),
    text_col(6, 66, true, -1),
];

/// Whitespace-delimited token scanner for the v5 libc paths: bounded by
/// the destination size (the %38s/%53s bounds).
fn scan_whitespace_token<'a>(rest: &mut &'a [u8], bound: usize) -> Option<&'a [u8]> {
    let mut i = 0usize;
    while i < rest.len() && rest[i] == b' ' {
        i += 1;
    }
    let start = i;
    while i < rest.len() && rest[i] != b' ' && rest[i] != 0 && rest[i] != b'\n' && i - start < bound
    {
        i += 1;
    }
    if i == start {
        return None;
    }
    let token = &rest[start..i];
    *rest = &rest[i..];
    Some(token)
}

fn trim_cxx_space(mut token: &[u8]) -> &[u8] {
    while !token.is_empty() && is_cxx_space(token[token.len() - 1]) {
        token = &token[..token.len() - 1];
    }
    token
}

fn scan_whitespace_real(rest: &mut &[u8]) -> (f64, bool) {
    let Some(token) = scan_whitespace_token(rest, 32) else {
        return (0.0, false);
    };
    parse_fixed_real(trim_cxx_space(token))
}

fn scan_whitespace_int(rest: &mut &[u8]) -> (i64, bool) {
    let Some(token) = scan_whitespace_token(rest, 20) else {
        return (0, false);
    };
    parse_fixed_int(trim_cxx_space(token))
}

// Fixed-width and minimal field renderers for the USER appends; the
// minimal forms reproduce the libc %d / %.Nf conversions the v5 write
// formats use (no width, no padding).
fn render_fixed_real(value: f64, width: usize, places: usize) -> String {
    let mut buf = [b' '; 48];
    let mut writer = ColumnWriter::new(&mut buf);
    writer.write_real(value, &real_col(0, width as u8, places as u8));
    String::from_utf8_lossy(&buf[..width]).into_owned()
}

fn render_fixed_int(value: i64, width: usize, zero_as_blank: bool, left_justify: bool) -> String {
    let mut buf = [b' '; 48];
    let mut writer = ColumnWriter::new(&mut buf);
    let mut spec = int_col(0, width as u8, zero_as_blank);
    spec.left_justify = left_justify;
    writer.write_int(value, &spec);
    String::from_utf8_lossy(&buf[..width]).into_owned()
}

fn render_minimal_real(value: f64, places: usize) -> String {
    let rendered = render_fixed_real(value, 24, places);
    match rendered.find(|c: char| c != ' ') {
        Some(first) => rendered[first..].to_string(),
        None => String::new(),
    }
}

fn render_minimal_int(value: i64) -> String {
    let rendered = render_fixed_int(value, 24, false, false);
    match rendered.find(|c: char| c != ' ') {
        Some(first) => rendered[first..].to_string(),
        None => String::new(),
    }
}

fn render_fixed_str(text: &str, width: usize, left_justify: bool) -> String {
    let mut buf = [b' '; 128];
    let mut writer = ColumnWriter::new(&mut buf);
    let mut spec = text_col(0, width as u8, left_justify, -1);
    spec.precision = -1;
    writer.write_string(text, &spec);
    String::from_utf8_lossy(&buf[..width]).into_owned()
}

/// The graphics primitive name for a captured USER GFX BEGIN text,
/// mirroring the legacy getGfxType matchers (case-insensitive, the wire
/// spellings with hyphens).
fn gfx_type_of(text: &str) -> crate::record_type::GfxType {
    use crate::record_type::GfxType;
    let bytes = text.as_bytes();
    let equals = |offset: usize, literal: &[u8]| -> bool {
        if offset + literal.len() > bytes.len() {
            return false;
        }
        for (i, &l) in literal.iter().enumerate() {
            let c = bytes[offset + i];
            if c != l && !(c.is_ascii_lowercase() && c - b'a' + b'A' == l) {
                return false;
            }
        }
        true
    };
    let first = *bytes.first().unwrap_or(&0);
    let upper = |c: u8| c.to_ascii_uppercase();
    match first {
        c if upper(c) == b'L' => {
            if equals(1, b"INE-LOOP") {
                return GfxType::LineLoop;
            }
            if equals(1, b"INE-STRIP") {
                return GfxType::LineStrip;
            }
            if equals(1, b"INES") {
                return GfxType::Lines;
            }
        }
        c if upper(c) == b'M' => {
            if equals(1, b"ARKERS") {
                return GfxType::Markers;
            }
        }
        c if upper(c) == b'P' => {
            if equals(1, b"OINTS") {
                return GfxType::Points;
            }
            if equals(1, b"OLYGON") {
                return GfxType::Polygon;
            }
        }
        c if upper(c) == b'Q' => {
            if equals(1, b"UAD-STRIP") {
                return GfxType::QuadStrip;
            }
            if equals(1, b"UADS") {
                return GfxType::Quads;
            }
        }
        c if upper(c) == b'T' => {
            if equals(1, b"RIANGLE-FAN") {
                return GfxType::TriangleFan;
            }
            if equals(1, b"RIANGLE-STRIP") {
                return GfxType::TriangleStrip;
            }
            if equals(1, b"RIANGLES") {
                return GfxType::Triangles;
            }
        }
        _ => {}
    }
    GfxType::Unknown
}

/// Reads a fixed-column run of Real fields with their separating literals
/// (`first`, `stride` in table indexes).
fn parse_user_fixed_reals(
    reader: &mut ColumnReader,
    cols: &[ColumnSpec],
    first: usize,
    count: usize,
    stride: usize,
    values: &mut [f64],
) -> bool {
    for i in 0..count {
        if i > 0 {
            let lit = &cols[first + i * stride - 1];
            if !reader.match_literals(lit.fill, lit.width as usize) {
                return false;
            }
        }
        let (v, ok) = reader.read_real(cols[first + i * stride].width as usize);
        if !ok {
            return false;
        }
        values[i] = v;
    }
    true
}

fn parse_user_pdbrun(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(USER_PDBRUN_COLS[0].width as usize);
    if !reader.match_literals(USER_PDBRUN_COLS[1].fill, USER_PDBRUN_COLS[1].width as usize) {
        return false;
    }
    let (version, ok) = reader.read_int(USER_PDBRUN_COLS[2].width as usize);
    if !ok {
        return false;
    }
    payload_mut!(record, UserPdbrun).version = version as i32;
    true
}

fn parse_user_eye_pos(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(USER_EYE_POS_COLS[0].width as usize);
    if !reader.match_literals(
        USER_EYE_POS_COLS[1].fill,
        USER_EYE_POS_COLS[1].width as usize,
    ) {
        return false;
    }
    let mut xyz = [0.0f64; 3];
    if !parse_user_fixed_reals(reader, &USER_EYE_POS_COLS, 2, 3, 2, &mut xyz) {
        return false;
    }
    payload_mut!(record, UserEyePos).xyz = xyz;
    true
}

fn parse_user_window(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(USER_WINDOW_COLS[0].width as usize);
    if !reader.match_literals(USER_WINDOW_COLS[1].fill, USER_WINDOW_COLS[1].width as usize) {
        return false;
    }
    let mut values = [0.0f64; 6];
    if !parse_user_fixed_reals(reader, &USER_WINDOW_COLS, 2, 6, 2, &mut values) {
        return false;
    }
    let w = payload_mut!(record, UserWindow);
    [w.left, w.right, w.bottom, w.top, w.hither, w.yon] = values;
    true
}

fn parse_user_focus(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(USER_FOCUS_COLS[0].width as usize);
    if !reader.match_literals(USER_FOCUS_COLS[1].fill, USER_FOCUS_COLS[1].width as usize) {
        return false;
    }
    let (focus, ok) = reader.read_real(USER_FOCUS_COLS[2].width as usize);
    if !ok {
        return false;
    }
    payload_mut!(record, UserFocus).focus = focus;
    true
}

fn parse_user_viewport(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(USER_VIEWPORT_COLS[0].width as usize);
    if !reader.match_literals(
        USER_VIEWPORT_COLS[1].fill,
        USER_VIEWPORT_COLS[1].width as usize,
    ) {
        return false;
    }
    let mut values = [0.0f64; 4];
    if !parse_user_fixed_reals(reader, &USER_VIEWPORT_COLS, 2, 4, 2, &mut values) {
        return false;
    }
    let v = payload_mut!(record, UserViewport);
    [v.xmin, v.xmax, v.ymin, v.ymax] = values;
    true
}

fn parse_user_bg_color6(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(USER_BG_COLOR_COLS[0].width as usize);
    if !reader.match_literals(
        USER_BG_COLOR_COLS[1].fill,
        USER_BG_COLOR_COLS[1].width as usize,
    ) {
        return false;
    }
    let mut rgb = [0.0f64; 3];
    if !parse_user_fixed_reals(reader, &USER_BG_COLOR_COLS, 2, 3, 2, &mut rgb) {
        return false;
    }
    payload_mut!(record, UserBgColor).rgb = rgb;
    true
}

fn parse_user_radius(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(USER_RADIUS_COLS[0].width as usize);
    if !reader.match_literals(USER_RADIUS_COLS[1].fill, USER_RADIUS_COLS[1].width as usize) {
        return false;
    }
    let (radius, ok) = reader.read_real(USER_RADIUS_COLS[2].width as usize);
    if !ok {
        return false;
    }
    payload_mut!(record, UserRadius).radius = radius;
    true
}

fn parse_user_angle(
    reader: &mut ColumnReader,
    record: &mut Record,
    cols: &[ColumnSpec],
    v5: bool,
) -> bool {
    reader.skip_chars(cols[0].width as usize);
    if !reader.match_literals(cols[1].fill, cols[1].width as usize) {
        return false;
    }
    let a = payload_mut!(record, UserAngle);
    let mut base = 2usize;
    if v5 {
        let (v, ok) = reader.read_int(cols[2].width as usize);
        if !ok {
            return false;
        }
        a.which = Some(v as i32);
        if !reader.match_literals(cols[3].fill, cols[3].width as usize) {
            return false;
        }
        base = 4;
    }
    for (index, field) in [(base, 0usize), (base + 2, 1), (base + 4, 2), (base + 6, 3)] {
        let (v, ok) = reader.read_int(cols[index].width as usize);
        if !ok {
            return false;
        }
        match field {
            0 => a.atom0 = v as i32,
            1 => a.atom1 = v as i32,
            2 => a.atom2 = v as i32,
            _ => a.atom3 = v as i32,
        }
        if !reader.match_literals(cols[index + 1].fill, cols[index + 1].width as usize) {
            return false;
        }
    }
    let (angle, ok) = reader.read_real(cols[base + 8].width as usize);
    if !ok {
        return false;
    }
    a.angle = angle;
    true
}

fn parse_user_distance(
    reader: &mut ColumnReader,
    record: &mut Record,
    cols: &[ColumnSpec],
    v5: bool,
) -> bool {
    reader.skip_chars(cols[0].width as usize);
    if !reader.match_literals(cols[1].fill, cols[1].width as usize) {
        return false;
    }
    let d = payload_mut!(record, UserDistance);
    let mut base = 2usize;
    if v5 {
        let (v, ok) = reader.read_int(cols[2].width as usize);
        if !ok {
            return false;
        }
        d.which = Some(v as i32);
        if !reader.match_literals(cols[3].fill, cols[3].width as usize) {
            return false;
        }
        base = 4;
    }
    let (v, ok) = reader.read_int(cols[base].width as usize);
    if !ok {
        return false;
    }
    d.atom0 = v as i32;
    if !reader.match_literals(cols[base + 1].fill, cols[base + 1].width as usize) {
        return false;
    }
    let (v, ok) = reader.read_int(cols[base + 2].width as usize);
    if !ok {
        return false;
    }
    d.atom1 = v as i32;
    if !reader.match_literals(cols[base + 3].fill, cols[base + 3].width as usize) {
        return false;
    }
    let (distance, ok) = reader.read_real(cols[base + 4].width as usize);
    if !ok {
        return false;
    }
    d.distance = distance;
    true
}

fn parse_user_file(
    reader: &mut ColumnReader,
    record: &mut Record,
    cols: &[ColumnSpec],
    v5: bool,
) -> bool {
    reader.skip_chars(cols[0].width as usize);
    if !reader.match_literals(cols[1].fill, cols[1].width as usize) {
        return false;
    }
    let f = payload_mut!(record, UserFile);
    if v5 {
        f.filename = reader.read_string(cols[2].width as usize);
        return true;
    }
    let (model, ok) = reader.read_int(cols[2].width as usize);
    if !ok {
        return false;
    }
    f.model = Some(model as i32);
    if !reader.match_literals(cols[3].fill, cols[3].width as usize) {
        return false;
    }
    f.filename = reader.read_string(cols[4].width as usize);
    true
}

fn parse_user_markname(
    reader: &mut ColumnReader,
    record: &mut Record,
    cols: &[ColumnSpec],
) -> bool {
    reader.skip_chars(cols[0].width as usize);
    if !reader.match_literals(cols[1].fill, cols[1].width as usize) {
        return false;
    }
    payload_mut!(record, UserMarkname).markname = reader.read_string(cols[2].width as usize);
    true
}

fn parse_user_rgb_name(
    reader: &mut ColumnReader,
    record: &mut Record,
    cols: &[ColumnSpec],
) -> bool {
    reader.skip_chars(cols[0].width as usize);
    if !reader.match_literals(cols[1].fill, cols[1].width as usize) {
        return false;
    }
    let mut rgb = [0.0f64; 3];
    if !parse_user_fixed_reals(reader, cols, 2, 3, 2, &mut rgb) {
        return false;
    }
    if !reader.match_literals(cols[7].fill, cols[7].width as usize) {
        return false;
    }
    let name = reader.read_string(cols[8].width as usize);
    match record.payload_mut() {
        RecordPayload::UserCName(c) => {
            c.rgb = rgb;
            c.name = name;
        }
        RecordPayload::UserColor(c) => {
            c.rgb = rgb;
            c.spec = name;
        }
        _ => unreachable!("rgb-name record without its payload"),
    }
    true
}

fn parse_user_chain6(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(USER_CHAIN6_COLS[0].width as usize);
    if !reader.match_literals(USER_CHAIN6_COLS[1].fill, USER_CHAIN6_COLS[1].width as usize) {
        return false;
    }
    let (atom0, ok) = reader.read_int(USER_CHAIN6_COLS[2].width as usize);
    if !ok {
        return false;
    }
    if !reader.match_literals(USER_CHAIN6_COLS[3].fill, USER_CHAIN6_COLS[3].width as usize) {
        return false;
    }
    let (atom1, ok) = reader.read_int(USER_CHAIN6_COLS[4].width as usize);
    if !ok {
        return false;
    }
    let c = payload_mut!(record, UserChain);
    c.atom0 = atom0 as i32;
    c.atom1 = atom1 as i32;
    true
}

fn parse_user_object(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(USER_OBJECT_COLS[0].width as usize);
    if !reader.match_literals(USER_OBJECT_COLS[1].fill, USER_OBJECT_COLS[1].width as usize) {
        return false;
    }
    let (model, ok) = reader.read_int(USER_OBJECT_COLS[2].width as usize);
    if !ok {
        return false;
    }
    payload_mut!(record, UserObject).model = model as i32;
    true
}

fn parse_user_gfx_begin6(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(USER_GFX_BEGIN6_COLS[0].width as usize);
    if !reader.match_literals(
        USER_GFX_BEGIN6_COLS[1].fill,
        USER_GFX_BEGIN6_COLS[1].width as usize,
    ) {
        return false;
    }
    let b = payload_mut!(record, UserGfxBegin);
    b.unknown = reader.read_string(USER_GFX_BEGIN6_COLS[2].width as usize);
    b.primitive = gfx_type_of(&b.unknown);
    true
}

fn parse_user_gfx_color6(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(USER_GFX_COLOR6_COLS[0].width as usize);
    if !reader.match_literals(
        USER_GFX_COLOR6_COLS[1].fill,
        USER_GFX_COLOR6_COLS[1].width as usize,
    ) {
        return false;
    }
    let mut rgb = [0.0f64; 3];
    if !parse_user_fixed_reals(reader, &USER_GFX_COLOR6_COLS, 2, 3, 2, &mut rgb) {
        return false;
    }
    if !reader.match_literals(
        USER_GFX_COLOR6_COLS[7].fill,
        USER_GFX_COLOR6_COLS[7].width as usize,
    ) {
        return false;
    }
    let c = payload_mut!(record, UserColor);
    c.rgb = rgb;
    c.spec = reader.read_string(USER_GFX_COLOR6_COLS[8].width as usize);
    true
}

fn parse_user_gfx_point6(
    reader: &mut ColumnReader,
    record: &mut Record,
    cols: &[ColumnSpec],
) -> bool {
    reader.skip_chars(cols[0].width as usize);
    if !reader.match_literals(cols[1].fill, cols[1].width as usize) {
        return false;
    }
    let mut xyz = [0.0f64; 3];
    if !parse_user_fixed_reals(reader, cols, 2, 3, 2, &mut xyz) {
        return false;
    }
    payload_mut!(record, UserGfxPoint).xyz = xyz;
    true
}

fn parse_user_gfx_font6(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(USER_GFX_FONT6_COLS[0].width as usize);
    if !reader.match_literals(
        USER_GFX_FONT6_COLS[1].fill,
        USER_GFX_FONT6_COLS[1].width as usize,
    ) {
        return false;
    }
    let (size, ok) = reader.read_int(USER_GFX_FONT6_COLS[2].width as usize);
    if !ok {
        return false;
    }
    if !reader.match_literals(
        USER_GFX_FONT6_COLS[3].fill,
        USER_GFX_FONT6_COLS[3].width as usize,
    ) {
        return false;
    }
    let f = payload_mut!(record, UserGfxFont);
    f.size = size as i32;
    f.name = reader.read_string(USER_GFX_FONT6_COLS[4].width as usize);
    true
}

fn parse_user_gfx_label6(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(USER_GFX_LABEL6_COLS[0].width as usize);
    if !reader.match_literals(
        USER_GFX_LABEL6_COLS[1].fill,
        USER_GFX_LABEL6_COLS[1].width as usize,
    ) {
        return false;
    }
    payload_mut!(record, UserGfxLabel).text =
        reader.read_string(USER_GFX_LABEL6_COLS[2].width as usize);
    true
}

fn parse_user_generic(reader: &mut ColumnReader, record: &mut Record) -> bool {
    reader.skip_chars(USER_COLS[0].width as usize);
    let u = payload_mut!(record, User);
    u.subtype = reader.read_string(USER_COLS[1].width as usize);
    u.text = reader.read_string(USER_COLS[2].width as usize);
    true
}

// The v5 libc USER records parse with whitespace-delimited tokens after
// their fixed subtype prefix; a matching failure leaves the remaining
// members at their defaults while the record still parses.
fn parse_user_bg_color5(line: &str, record: &mut Record) -> bool {
    let mut rest = line.as_bytes().get(13..).unwrap_or(&[]); // after "USER  BGCOLOR"
    let mut rgb = [0.0f64; 3];
    for value in &mut rgb {
        // matching failure: keep the defaults
        let (v, ok) = scan_whitespace_real(&mut rest);
        if !ok {
            break;
        }
        *value = v;
    }
    payload_mut!(record, UserBgColor).rgb = rgb;
    true
}

fn parse_user_cname5(line: &str, record: &mut Record, gfx: bool) -> bool {
    // "USER  GFX COLOR" vs "USER  CNAME"/"USER  COLOR"
    let prefix = if gfx { 15 } else { 11 };
    let mut rest = line.as_bytes().get(prefix..).unwrap_or(&[]);
    let name = scan_whitespace_token(&mut rest, 38)
        .map(String::from_utf8_lossy)
        .map(|c| c.into_owned())
        .unwrap_or_default();
    let mut rgb = [0.0f64; 3];
    for value in &mut rgb {
        // matching failure: keep the defaults
        let (v, ok) = scan_whitespace_real(&mut rest);
        if !ok {
            break;
        }
        *value = v;
    }
    match record.payload_mut() {
        RecordPayload::UserCName(c) => {
            c.name = name;
            c.rgb = rgb;
        }
        RecordPayload::UserColor(c) => {
            c.spec = name;
            c.rgb = rgb;
        }
        _ => unreachable!("cname record without its payload"),
    }
    true
}

fn parse_user_chain5(line: &str, record: &mut Record) -> bool {
    let mut rest = line.as_bytes().get(11..).unwrap_or(&[]);
    let c = payload_mut!(record, UserChain);
    let (atom0, ok) = scan_whitespace_int(&mut rest);
    if ok {
        c.atom0 = atom0 as i32;
    }
    let (atom1, ok) = scan_whitespace_int(&mut rest);
    if ok {
        c.atom1 = atom1 as i32;
    }
    true
}

fn parse_user_gfx_font5(line: &str, record: &mut Record) -> bool {
    let mut rest = line.as_bytes().get(15..).unwrap_or(&[]);
    let name = scan_whitespace_token(&mut rest, 53)
        .map(String::from_utf8_lossy)
        .map(|c| c.into_owned())
        .unwrap_or_default();
    let f = payload_mut!(record, UserGfxFont);
    f.name = name;
    let (size, ok) = scan_whitespace_int(&mut rest);
    if ok {
        f.size = size as i32;
    }
    true
}

fn parse_user_gfx_label5(line: &str, record: &mut Record) -> bool {
    let mut rest = line.as_bytes().get(15..).unwrap_or(&[]);
    let l = payload_mut!(record, UserGfxLabel);
    let mut xyz = [0.0f64; 3];
    for value in &mut xyz {
        let (v, ok) = scan_whitespace_real(&mut rest);
        if !ok {
            // matching failure: everything keeps its default
            return true;
        }
        *value = v;
    }
    l.xyz = Some(xyz);
    // the scanset takes the rest of the line verbatim, bounded to 26
    let mut i = 0usize;
    while i < rest.len() && rest[i] == b' ' {
        i += 1;
    }
    let mut end = i;
    while end < rest.len() && rest[end] != b'\n' && end - i < 26 {
        end += 1;
    }
    l.text = String::from_utf8_lossy(&rest[i..end]).into_owned();
    true
}

/// Dispatches one USER-family line to its binder under the context's
/// PDBRUN version; a failed USER record parses with the generic USER
/// columns, keeping the subtype text (the pinned fallback).
pub(crate) fn parse_user(
    line: &str,
    kind: RecordType,
    context: &mut crate::record::ParseContext,
) -> Option<Record> {
    let v5 = context.pdbrun_version < 6;
    let mut reader = ColumnReader::new(line.as_bytes());
    let mut record = Record::new(kind);
    let ok = match kind {
        RecordType::User => parse_user_generic(&mut reader, &mut record),
        RecordType::UserPdbrun => {
            let ok = parse_user_pdbrun(&mut reader, &mut record);
            if ok && let RecordPayload::UserPdbrun(p) = record.payload() {
                context.pdbrun_version = p.version;
            }
            ok
        }
        RecordType::UserEyePos | RecordType::UserAtPos => {
            parse_user_eye_pos(&mut reader, &mut record)
        }
        RecordType::UserWindow => parse_user_window(&mut reader, &mut record),
        RecordType::UserFocus => parse_user_focus(&mut reader, &mut record),
        RecordType::UserViewport => parse_user_viewport(&mut reader, &mut record),
        RecordType::UserBgColor => {
            if v5 {
                parse_user_bg_color5(line, &mut record)
            } else {
                parse_user_bg_color6(&mut reader, &mut record)
            }
        }
        RecordType::UserAngle => parse_user_angle(
            &mut reader,
            &mut record,
            if v5 {
                &USER_ANGLE5_COLS
            } else {
                &USER_ANGLE6_COLS
            },
            v5,
        ),
        RecordType::UserDistance => parse_user_distance(
            &mut reader,
            &mut record,
            if v5 {
                &USER_DISTANCE5_COLS
            } else {
                &USER_DISTANCE6_COLS
            },
            v5,
        ),
        RecordType::UserFile => parse_user_file(
            &mut reader,
            &mut record,
            if v5 {
                &USER_FILE5_COLS
            } else {
                &USER_FILE6_COLS
            },
            v5,
        ),
        RecordType::UserMarkname => {
            if v5 {
                false // v5 has no MARKNAME reader; it never classifies
            } else {
                parse_user_markname(&mut reader, &mut record, &USER_MARKNAME6_COLS)
            }
        }
        RecordType::UserMark => {
            if v5 {
                false
            } else {
                parse_user_markname(&mut reader, &mut record, &USER_MARK6_COLS)
            }
        }
        RecordType::UserCName | RecordType::UserColor => {
            if v5 {
                parse_user_cname5(line, &mut record, false)
            } else {
                parse_user_rgb_name(&mut reader, &mut record, &USER_CNAME6_COLS)
            }
        }
        RecordType::UserRadius => parse_user_radius(&mut reader, &mut record),
        RecordType::UserObject | RecordType::UserEndObj => {
            if v5 {
                parse_user_object(&mut reader, &mut record)
            } else {
                true // v6 renders the subtype with no fields
            }
        }
        RecordType::UserChain => {
            if v5 {
                parse_user_chain5(line, &mut record)
            } else {
                parse_user_chain6(&mut reader, &mut record)
            }
        }
        RecordType::UserGfxBegin => {
            if v5 {
                false // v5 has no GFX BEGIN reader; it never classifies
            } else {
                parse_user_gfx_begin6(&mut reader, &mut record)
            }
        }
        RecordType::UserGfxEnd => true, // v6: the subtype renders with no fields
        RecordType::UserGfxColor => {
            if v5 {
                parse_user_cname5(line, &mut record, true)
            } else {
                parse_user_gfx_color6(&mut reader, &mut record)
            }
        }
        RecordType::UserGfxNormal | RecordType::UserGfxVertex => {
            if v5 {
                false // v5 has no readers; these never classify
            } else {
                parse_user_gfx_point6(&mut reader, &mut record, &USER_GFX_POINT6_COLS)
            }
        }
        RecordType::UserGfxTextPos => {
            if v5 {
                false
            } else {
                parse_user_gfx_point6(&mut reader, &mut record, &USER_GFX_TEXT_POS6_COLS)
            }
        }
        RecordType::UserGfxFont => {
            if v5 {
                parse_user_gfx_font5(line, &mut record)
            } else {
                parse_user_gfx_font6(&mut reader, &mut record)
            }
        }
        RecordType::UserGfxLabel => {
            if v5 {
                parse_user_gfx_label5(line, &mut record)
            } else {
                parse_user_gfx_label6(&mut reader, &mut record)
            }
        }
        RecordType::UserGfxMove
        | RecordType::UserGfxDraw
        | RecordType::UserGfxMarker
        | RecordType::UserGfxPoint => {
            if v5 {
                let cols = match kind {
                    RecordType::UserGfxMove | RecordType::UserGfxDraw => &USER_GFX_MOVE5_COLS,
                    RecordType::UserGfxMarker => &USER_GFX_MARKER5_COLS,
                    _ => &USER_GFX_POINT5_COLS,
                };
                parse_user_gfx_point6(&mut reader, &mut record, cols)
            } else {
                true // v6 has no writers and no readers: fields stay unset
            }
        }
        _ => false,
    };
    if ok {
        return Some(record);
    }
    // the pinned fallback: a failed USER record parses with the generic
    // USER columns, keeping the subtype text
    let mut reader = ColumnReader::new(line.as_bytes());
    let mut generic = Record::new(RecordType::User);
    if parse_user_generic(&mut reader, &mut generic) {
        return Some(generic);
    }
    None
}

/// The USER record renderer: version-dependent prefixes, fixed-width and
/// minimal field renders, the count-zero suppressions, the GFX BEGIN
/// primitive substitution, and the v5 label quoting. Trailing blanks are
/// trimmed by the caller's convention.
fn user_chars(record: &Record, context: &crate::record::WriteContext) -> String {
    let v5 = context.pdbrun_version < 6;
    let mut out = String::new();
    let sep = |out: &mut String| out.push(' ');
    match record.kind() {
        RecordType::User => {
            let u = payload_ref!(record, User);
            out += "USER";
            out += &render_fixed_str(&u.subtype, 2, true);
            out += &render_fixed_str(&u.text, 66, true);
        }
        RecordType::UserPdbrun => {
            let p = payload_ref!(record, UserPdbrun);
            out += "USER  PDBRUN ";
            out += &render_fixed_int(i64::from(p.version), 2, false, false);
        }
        RecordType::UserEyePos => {
            let e = payload_ref!(record, UserEyePos);
            out += "USER  EYEPOS ";
            for i in 0..3 {
                if i > 0 {
                    sep(&mut out);
                }
                out += &render_fixed_real(e.xyz[i], 9, 3);
            }
        }
        RecordType::UserAtPos => {
            let e = payload_ref!(record, UserEyePos);
            out += "USER  ATPOS  ";
            for i in 0..3 {
                if i > 0 {
                    sep(&mut out);
                }
                out += &render_fixed_real(e.xyz[i], 9, 3);
            }
        }
        RecordType::UserWindow => {
            let w = payload_ref!(record, UserWindow);
            out += "USER  WINDOW ";
            let values = [w.left, w.right, w.bottom, w.top, w.hither, w.yon];
            for (i, value) in values.iter().enumerate() {
                if i > 0 {
                    sep(&mut out);
                }
                out += &render_fixed_real(*value, 9, 3);
            }
        }
        RecordType::UserFocus => {
            let f = payload_ref!(record, UserFocus);
            out += if v5 { "USER  FOCUS " } else { "USER  FOCUS  " };
            out += &render_fixed_real(f.focus, 9, 3);
        }
        RecordType::UserViewport => {
            let v = payload_ref!(record, UserViewport);
            out += "USER  VIEWPORT ";
            let values = [v.xmin, v.xmax, v.ymin, v.ymax];
            for (i, value) in values.iter().enumerate() {
                if i > 0 {
                    sep(&mut out);
                }
                out += &render_fixed_real(*value, 9, 3);
            }
        }
        RecordType::UserBgColor => {
            let b = payload_ref!(record, UserBgColor);
            out += "USER  BGCOLOR ";
            for i in 0..3 {
                if i > 0 {
                    sep(&mut out);
                }
                out += &if v5 {
                    render_minimal_real(b.rgb[i], 3)
                } else {
                    render_fixed_real(b.rgb[i], 5, 3)
                };
            }
        }
        RecordType::UserAngle => {
            let a = payload_ref!(record, UserAngle);
            out += "USER  ANGLE ";
            if v5 {
                out += &render_fixed_int(i64::from(a.which.unwrap_or(0)), 2, false, false);
                sep(&mut out);
            }
            for atom in [a.atom0, a.atom1, a.atom2, a.atom3] {
                out += &render_fixed_int(i64::from(atom), 6, false, false);
                sep(&mut out);
            }
            out += &render_fixed_real(a.angle, if v5 { 8 } else { 9 }, 3);
        }
        RecordType::UserDistance => {
            let d = payload_ref!(record, UserDistance);
            out += "USER  DISTANCE ";
            if v5 {
                out += &render_fixed_int(i64::from(d.which.unwrap_or(0)), 2, false, false);
                sep(&mut out);
            }
            for atom in [d.atom0, d.atom1] {
                out += &render_fixed_int(i64::from(atom), 6, false, false);
                sep(&mut out);
            }
            out += &render_fixed_real(d.distance, if v5 { 8 } else { 9 }, 3);
        }
        RecordType::UserFile => {
            let f = payload_ref!(record, UserFile);
            out += "USER  FILE ";
            if v5 {
                out += &render_fixed_str(&f.filename, 61, true);
            } else {
                out += &render_fixed_int(i64::from(f.model.unwrap_or(0)), 4, false, false);
                sep(&mut out);
                out += &render_fixed_str(&f.filename, 56, true);
            }
        }
        RecordType::UserMarkname => {
            if v5 {
                return String::new(); // the v5 writer cannot emit MARKNAME
            }
            let m = payload_ref!(record, UserMarkname);
            out += "USER  MARKNAME ";
            out += &render_fixed_str(&m.markname, 57, true);
        }
        RecordType::UserMark => {
            if v5 {
                return String::new(); // the v5 writer cannot emit MARK
            }
            let m = payload_ref!(record, UserMarkname);
            out += "USER  MARK ";
            out += &render_fixed_str(&m.markname, 57, true);
        }
        RecordType::UserCName => {
            let c = payload_ref!(record, UserCName);
            out += "USER  CNAME ";
            if v5 {
                // the v5 libc %-.38s is a precision: truncate, never pad
                out += &c.name.chars().take(38).collect::<String>();
                for value in c.rgb {
                    sep(&mut out);
                    out += &render_minimal_real(value, 3);
                }
            } else {
                for (i, value) in c.rgb.iter().enumerate() {
                    if i > 0 {
                        sep(&mut out);
                    }
                    out += &render_fixed_real(*value, 5, 3);
                }
                sep(&mut out);
                out += &render_fixed_str(&c.name, 42, true);
            }
        }
        RecordType::UserColor => {
            let c = payload_ref!(record, UserColor);
            out += "USER  COLOR ";
            if v5 {
                out += &c.spec.chars().take(38).collect::<String>();
                for value in c.rgb {
                    sep(&mut out);
                    out += &render_minimal_real(value, 3);
                }
            } else {
                for (i, value) in c.rgb.iter().enumerate() {
                    if i > 0 {
                        sep(&mut out);
                    }
                    out += &render_fixed_real(*value, 5, 3);
                }
                sep(&mut out);
                out += &render_fixed_str(&c.spec, 42, true);
            }
        }
        RecordType::UserRadius => {
            let r = payload_ref!(record, UserRadius);
            out += "USER  RADIUS ";
            out += &render_fixed_real(r.radius, 7, 3);
        }
        RecordType::UserObject => {
            if v5 {
                let o = payload_ref!(record, UserObject);
                out += "USER  OBJECT ";
                out += &render_fixed_int(i64::from(o.model), 3, false, false);
            } else {
                out += "USER  OBJECT";
            }
        }
        RecordType::UserEndObj => {
            if v5 {
                let o = payload_ref!(record, UserObject);
                out += "USER  ENDOBJ ";
                out += &render_fixed_int(i64::from(o.model), 3, false, false);
            } else {
                out += "USER  ENDOBJ";
            }
        }
        RecordType::UserChain => {
            let c = payload_ref!(record, UserChain);
            out += "USER  CHAIN ";
            if v5 {
                out += &render_minimal_int(i64::from(c.atom0));
                sep(&mut out);
                out += &render_minimal_int(i64::from(c.atom1));
            } else {
                out += &render_fixed_int(i64::from(c.atom0), 6, false, false);
                sep(&mut out);
                out += &render_fixed_int(i64::from(c.atom1), 6, false, false);
            }
        }
        RecordType::UserGfxBegin => {
            let b = payload_ref!(record, UserGfxBegin);
            out += "USER  GFX BEGIN ";
            let name = match b.primitive {
                crate::record_type::GfxType::Unknown => b.unknown.clone(),
                primitive => primitive.to_string(),
            };
            out += &render_fixed_str(&name, 32, true);
        }
        RecordType::UserGfxEnd => {
            out += "USER  GFX END";
        }
        RecordType::UserGfxColor => {
            let c = payload_ref!(record, UserColor);
            out += "USER  GFX COLOR ";
            if v5 {
                out += &c.spec.chars().take(38).collect::<String>(); // %-.38s precision
                for value in c.rgb {
                    sep(&mut out);
                    out += &render_minimal_real(value, 3);
                }
            } else {
                for (i, value) in c.rgb.iter().enumerate() {
                    if i > 0 {
                        sep(&mut out);
                    }
                    out += &render_fixed_real(*value, 5, 3);
                }
                sep(&mut out);
                out += &c.spec; // the legacy v6 write uses a plain %s
            }
        }
        RecordType::UserGfxNormal | RecordType::UserGfxVertex | RecordType::UserGfxTextPos => {
            let p = payload_ref!(record, UserGfxPoint);
            out += match record.kind() {
                RecordType::UserGfxNormal => "USER  GFX NORMAL ",
                RecordType::UserGfxVertex => "USER  GFX VERTEX ",
                _ => "USER  GFX TEXTPOS ",
            };
            for i in 0..3 {
                if i > 0 {
                    sep(&mut out);
                }
                out += &render_fixed_real(p.xyz[i], 9, 3);
            }
        }
        RecordType::UserGfxFont => {
            let f = payload_ref!(record, UserGfxFont);
            out += "USER  GFX FONT ";
            if v5 {
                out += &f.name.chars().take(53).collect::<String>(); // %-.53s precision
                sep(&mut out);
                out += &render_minimal_int(i64::from(f.size));
            } else {
                out += &render_fixed_int(i64::from(f.size), 3, false, false);
                sep(&mut out);
                out += &render_fixed_str(&f.name, 53, true);
            }
        }
        RecordType::UserGfxLabel => {
            let l = payload_ref!(record, UserGfxLabel);
            out += "USER  GFX LABEL ";
            if v5 {
                let xyz = l.xyz.unwrap_or([0.0; 3]);
                for value in xyz {
                    out += &render_fixed_real(value, 9, 3);
                    sep(&mut out);
                }
                out.push('"');
                out += &l.text.chars().take(24).collect::<String>(); // %-.24s precision
                out.push('"');
            } else {
                out += &render_fixed_str(&l.text, 56, true);
            }
        }
        RecordType::UserGfxMove
        | RecordType::UserGfxDraw
        | RecordType::UserGfxMarker
        | RecordType::UserGfxPoint => {
            if !v5 {
                return String::new(); // the v6 writer cannot emit these
            }
            let p = payload_ref!(record, UserGfxPoint);
            out += match record.kind() {
                RecordType::UserGfxMove => "USER  GFX MOVE ",
                RecordType::UserGfxDraw => "USER  GFX DRAW ",
                RecordType::UserGfxMarker => "USER  GFX MARKER ",
                _ => "USER  GFX POINT ",
            };
            for i in 0..3 {
                if i > 0 {
                    sep(&mut out);
                }
                out += &render_fixed_real(p.xyz[i], 9, 3);
            }
        }
        _ => return String::new(),
    }
    out
}
