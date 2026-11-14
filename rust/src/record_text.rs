// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! Per-family layout tables, the parse binders, and the record text
//! writer, ported from `src/record/RecordText.cpp`. The read and write
//! walks share the columns; the continuation columns render `%D` (zero as
//! blanks) and the text columns left-justify at their precision, exactly
//! as the legacy write formats did.

use crate::columns::{ColumnKind, ColumnReader, ColumnSpec, ColumnWriter};
use crate::fields::is_cxx_space;
use crate::payload::{
    AuthorRecord, CompndRecord, ExpdtaRecord, KeywdsRecord, MdltypRecord, RecordPayload,
    SourceRecord, TitleRecord,
};
use crate::record::Record;
use crate::record_type::RecordType;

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
    _context: &crate::record::WriteContext,
) -> usize {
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
