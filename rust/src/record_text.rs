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
