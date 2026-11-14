// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! Bounded, table-driven column access over one record line, ported from
//! `src/record/Columns.{hpp,cpp}`: the [`ColumnSpec`] layout descriptors,
//! the [`ColumnReader`] field extraction, and the [`ColumnWriter`]
//! fixed-width emitter.

use crate::fields::{
    POW10, is_cxx_space, render_char, render_int, render_real, render_string, scan_fixed,
};

/// Column kinds of a record layout. `Skip` columns advance without reading
/// (the record-name field, blank gaps); `Literal` columns expect a run of
/// one specific character (the format's literal spaces, end-of-line
/// tolerated per character); `Int` and `Real` columns convert with the
/// shared fixed-format parser; `Str` columns carry trailing-blank-stripped
/// text; `Char` columns capture verbatim, space-padded. On the write side
/// a `Literal` column is indistinguishable from `Skip`: the record line is
/// pre-filled with the literal character.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ColumnKind {
    Skip,
    Literal,
    Int,
    Real,
    Str,
    Char,
}

/// One fixed-width column of a record layout: its start offset in the
/// 0-based record line, its width, and its kind. The write-side emitter
/// style rides along (ignored while parsing) so one table per record can
/// drive both walks where the read and write layouts coincide.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ColumnSpec {
    pub offset: u16,
    pub width: u8,
    pub kind: ColumnKind,
    /// Real: digits after the decimal point
    pub places: u8,
    /// write: left-justified field
    pub left_justify: bool,
    /// write: pad character (`b' '` or `b'0'`)
    pub fill: u8,
    /// write Int: zero renders as blanks (`%D`)
    pub zero_as_blank: bool,
    /// write Str: maximum length, -1 unbounded
    pub precision: i8,
}

impl ColumnSpec {
    /// A column with the default emitter style: right-justified, blank
    /// fill, unbounded precision — the common read-and-write case.
    #[must_use]
    pub const fn new(offset: u16, width: u8, kind: ColumnKind) -> Self {
        Self {
            offset,
            width,
            kind,
            places: 0,
            left_justify: false,
            fill: b' ',
            zero_as_blank: false,
            precision: -1,
        }
    }
}

impl Default for ColumnSpec {
    fn default() -> Self {
        Self::new(0, 0, ColumnKind::Skip)
    }
}

/// Bounded, table-driven field extraction over one record line, with the
/// pinned legacy field semantics: fields starting at or past end-of-line
/// yield their documented defaults instead of failing (0, 0.0, empty
/// string, or spaces), every field started on the line counts toward the
/// match count including skipped fields, and a numeric conversion is a
/// hard mismatch unless the whole field matches the fixed-format grammar.
pub struct ColumnReader<'a> {
    line: &'a [u8],
    cursor: usize,
    nmatch: i32,
}

impl<'a> ColumnReader<'a> {
    #[must_use]
    pub fn new(line: &'a [u8]) -> Self {
        Self {
            line,
            cursor: 0,
            nmatch: 0,
        }
    }

    /// At end-of-line (NUL, newline, or past it).
    #[must_use]
    pub fn at_end(&self) -> bool {
        self.cursor >= self.line.len()
            || self.line[self.cursor] == b'\0'
            || self.line[self.cursor] == b'\n'
    }

    /// Number of fields started on the line.
    #[must_use]
    pub fn nmatch(&self) -> i32 {
        self.nmatch
    }

    /// Consumes one literal character; tolerated without consuming at
    /// end-of-line. Returns false on a mismatch.
    pub fn match_literal(&mut self, expected: u8) -> bool {
        if self.cursor < self.line.len() && self.line[self.cursor] == expected {
            self.cursor += 1;
            return true;
        }
        self.at_end() // a literal past end-of-line is tolerated
    }

    /// Consumes a run of one literal character (the format's literal
    /// spaces); a mismatch before end-of-line is a hard mismatch,
    /// characters at end-of-line are tolerated, exactly as the legacy
    /// format walk matched its literal characters one by one.
    pub fn match_literals(&mut self, expected: u8, count: usize) -> bool {
        for _ in 0..count {
            if self.cursor < self.line.len()
                && self.line[self.cursor] != b'\0'
                && self.line[self.cursor] != b'\n'
            {
                if self.line[self.cursor] != expected {
                    return false;
                }
                self.cursor += 1;
            }
        }
        true
    }

    /// Reads one Int column (default 0); the bool reports a full match.
    pub fn read_int(&mut self, width: usize) -> (i64, bool) {
        if !self.begin_field() {
            return (0, true);
        }
        let mut field = self.slice(width);
        while !field.is_empty() && is_cxx_space(field[field.len() - 1]) {
            field = &field[..field.len() - 1];
        }
        if field.is_empty() {
            // an all-blank field parses as 0, exactly as legacy
            // strtol("") did, with the field started
            return (0, true);
        }
        let (d, _m, negative, ok) = scan_fixed(field, false);
        let v = d as i64;
        (if negative { -v } else { v }, ok)
    }

    /// Reads one Real column (default 0.0); the bool reports a full match.
    pub fn read_real(&mut self, width: usize) -> (f64, bool) {
        if !self.begin_field() {
            return (0.0, true);
        }
        let mut field = self.slice(width);
        while !field.is_empty() && is_cxx_space(field[field.len() - 1]) {
            field = &field[..field.len() - 1];
        }
        if field.is_empty() {
            // an all-blank field parses as 0.0, exactly as legacy
            // strtod("") did, with the field started
            return (0.0, true);
        }
        let (d, m, negative, ok) = scan_fixed(field, true);
        let mut v = d as f64;
        if negative {
            v = -v;
        }
        (v / POW10[m as usize], ok)
    }

    /// Reads one Str column: trailing blanks stripped.
    pub fn read_string(&mut self, width: usize) -> String {
        if !self.begin_field() {
            return String::new();
        }
        let mut field = self.slice(width);
        while !field.is_empty() && is_cxx_space(field[field.len() - 1]) {
            field = &field[..field.len() - 1];
        }
        String::from_utf8_lossy(field).into_owned()
    }

    /// Reads one Char column: verbatim, space-padded to the width.
    pub fn read_chars(&mut self, width: usize) -> String {
        let mut value = vec![b' '; width];
        if !self.begin_field() {
            return String::from_utf8_lossy(&value).into_owned();
        }
        let field = self.slice(width);
        value[..field.len()].copy_from_slice(field);
        String::from_utf8_lossy(&value).into_owned()
    }

    /// Skips one ignored field.
    pub fn skip_chars(&mut self, width: usize) {
        if self.begin_field() {
            self.slice(width);
        }
    }

    /// Counts a started field; false at end-of-line.
    fn begin_field(&mut self) -> bool {
        if self.at_end() {
            return false;
        }
        self.nmatch += 1;
        true
    }

    /// Consumes up to width chars, stopping at end-of-line.
    fn slice(&mut self, width: usize) -> &'a [u8] {
        let mut end = self.cursor;
        while end < self.line.len()
            && self.line[end] != b'\0'
            && self.line[end] != b'\n'
            && end - self.cursor < width
        {
            end += 1;
        }
        let s = &self.line[self.cursor..end];
        self.cursor = end;
        s
    }
}

/// Fixed-width column formatting into a caller-owned buffer sized to the
/// declared record length and pre-filled with spaces, with the pinned
/// legacy emitter semantics: right or left justification, blank or zero
/// fill, `'*'` overflow markers, and `%D` integers that render zero as
/// blanks. Every field renders exactly its descriptor width at its
/// descriptor offset, so the writer is bounded by construction; a table
/// claiming a field past the buffer end is a table-definition error and
/// panics.
pub struct ColumnWriter<'a> {
    out: &'a mut [u8],
}

impl<'a> ColumnWriter<'a> {
    pub fn new(out: &'a mut [u8]) -> Self {
        Self { out }
    }

    /// Writes raw text (the record-name prefix) at an absolute offset.
    pub fn write_literal(&mut self, offset: usize, text: &[u8]) {
        assert!(
            offset + text.len() <= self.out.len(),
            "record layout overruns the record buffer"
        );
        self.out[offset..offset + text.len()].copy_from_slice(text);
    }

    pub fn write_int(&mut self, value: i64, spec: &ColumnSpec) {
        let window = self.field(spec);
        render_int(
            value,
            window,
            spec.left_justify,
            spec.fill,
            spec.zero_as_blank,
        );
    }

    pub fn write_real(&mut self, value: f64, spec: &ColumnSpec) {
        let window = self.field(spec);
        render_real(
            value,
            window,
            spec.places as usize,
            spec.left_justify,
            spec.fill,
        );
    }

    pub fn write_string(&mut self, s: &str, spec: &ColumnSpec) {
        let window = self.field(spec);
        render_string(
            s.as_bytes(),
            window,
            spec.left_justify,
            spec.fill,
            spec.precision,
        );
    }

    pub fn write_char(&mut self, c: u8, spec: &ColumnSpec) {
        let window = self.field(spec);
        render_char(c, window, spec.left_justify, spec.fill);
    }

    /// The field's exact window; a table claiming a field past the buffer
    /// end is a table-definition error.
    fn field(&mut self, spec: &ColumnSpec) -> &mut [u8] {
        let start = spec.offset as usize;
        let end = start + spec.width as usize;
        assert!(
            end <= self.out.len(),
            "record layout overruns the record buffer"
        );
        // the split borrows disjoint windows across calls
        &mut self.out[start..end]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: fields starting at or past end-of-line yield their
    /// documented defaults (0, 0.0, empty, spaces) without counting, while
    /// every field started on the line counts — including skipped fields.
    #[test]
    fn defaults_and_nmatch_match_the_pinned_semantics() {
        let mut reader = ColumnReader::new(b"12  ");
        let (v, ok) = reader.read_int(2);
        assert_eq!((v, ok), (12, true));
        reader.skip_chars(1);
        let (r, ok) = reader.read_real(2);
        assert_eq!((r, ok), (0.0, true)); // all-blank field parses as 0.0
        assert!(ok);
        assert_eq!(reader.nmatch(), 3);
        // at end-of-line: defaults, no further counting
        let (v, _) = reader.read_int(4);
        assert_eq!(v, 0);
        assert_eq!(reader.read_string(4), "");
        assert_eq!(reader.read_chars(4), "    ");
        assert_eq!(reader.nmatch(), 3);
    }

    /// Invariant: a numeric field holding anything outside the fixed-format
    /// grammar is a hard mismatch, and the parsed prefix value is still
    /// stored exactly as the legacy conversion stored it.
    #[test]
    fn numeric_mismatch_stores_the_prefix_value() {
        let mut reader = ColumnReader::new(b"12ab  ");
        let (v, ok) = reader.read_int(4);
        assert_eq!((v, ok), (12, false));
        let (r, ok) = reader.read_real(2);
        assert_eq!((r, ok), (0.0, true)); // "  " all-blank
        let (v, _) = reader.read_int(1);
        assert_eq!(v, 0); // past end-of-line: the default, uncounted
        assert_eq!(reader.nmatch(), 2);
    }

    /// Invariant: Str fields strip trailing blanks; Char fields capture
    /// verbatim and pad to the width with blanks.
    #[test]
    fn string_and_char_fields_follow_the_pinned_trims() {
        let mut reader = ColumnReader::new(b" CA ABC  ");
        assert_eq!(reader.read_string(4), " CA");
        assert_eq!(reader.read_chars(5), "ABC  ");
        // short line: chars pad with spaces to the full width
        let mut reader = ColumnReader::new(b"A");
        assert_eq!(reader.read_chars(3), "A  ");
    }

    /// Invariant: literal characters must match on the line; a mismatch
    /// before end-of-line is a hard mismatch while a literal at
    /// end-of-line is tolerated without consuming.
    #[test]
    fn literal_matching_tolerates_only_end_of_line() {
        let mut reader = ColumnReader::new(b"  A");
        assert!(reader.match_literals(b' ', 2));
        assert!(!reader.match_literal(b' ')); // 'A' does not match
        let mut reader = ColumnReader::new(b" ");
        assert!(reader.match_literals(b' ', 3)); // the rest is end-of-line
        let mut reader = ColumnReader::new(b"");
        assert!(reader.match_literal(b' ')); // tolerated at end-of-line
        // NUL and newline end the line for literal matching too
        let mut reader = ColumnReader::new(b" \0A");
        assert!(reader.match_literals(b' ', 3));
    }

    /// Invariant: the slice walk stops at NUL and newline, so an embedded
    /// terminator ends the field without consuming past it.
    #[test]
    fn slices_stop_at_line_terminators() {
        let mut reader = ColumnReader::new(b"AB\nCD");
        assert_eq!(reader.read_string(4), "AB");
        assert!(reader.at_end());
    }

    /// Invariant: writing through a table into a pre-filled buffer and
    /// reading the same widths back yields the original values — the
    /// writer and reader are inverse walks over one layout.
    #[test]
    fn writer_and_reader_round_trip_one_layout() {
        let mut layout = [
            ColumnSpec::new(0, 6, ColumnKind::Str),
            ColumnSpec::new(6, 5, ColumnKind::Int),
            ColumnSpec::new(11, 8, ColumnKind::Real),
            ColumnSpec::new(19, 1, ColumnKind::Char),
        ];
        layout[0].left_justify = true; // record-name columns render left-justified
        layout[2].places = 2; // Real columns declare their decimal places
        let mut buf = vec![b' '; 20];
        {
            let mut writer = ColumnWriter::new(&mut buf);
            writer.write_string("HELIX", &layout[0]);
            writer.write_int(-42, &layout[1]);
            writer.write_real(12.34, &layout[2]);
            writer.write_char(b'A', &layout[3]);
        }
        assert_eq!(String::from_utf8_lossy(&buf), "HELIX   -42   12.34A");
        let mut reader = ColumnReader::new(&buf);
        assert_eq!(reader.read_string(6), "HELIX");
        let (v, ok) = reader.read_int(5);
        assert_eq!((v, ok), (-42, true));
        let (r, ok) = reader.read_real(8);
        assert_eq!((r, ok), (12.34, true));
        assert_eq!(reader.read_chars(1), "A");
    }

    /// Invariant: a table claiming a field past the buffer end is a
    /// table-definition error, not a silent overwrite.
    #[test]
    #[should_panic(expected = "record layout overruns the record buffer")]
    fn layout_overrun_is_a_table_definition_error() {
        let mut buf = vec![b' '; 4];
        let spec = ColumnSpec::new(2, 3, ColumnKind::Int);
        let mut writer = ColumnWriter::new(&mut buf);
        writer.write_int(1, &spec);
    }

    /// Invariant: write_literal places raw text at an absolute offset and
    /// refuses to overrun the buffer.
    #[test]
    fn write_literal_places_raw_text() {
        let mut buf = vec![b' '; 10];
        {
            let mut writer = ColumnWriter::new(&mut buf);
            writer.write_literal(2, b"ATOM");
        }
        assert_eq!(String::from_utf8_lossy(&buf), "  ATOM    ");
        let mut buf = vec![b' '; 4];
        let mut writer = ColumnWriter::new(&mut buf);
        assert!(
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                writer.write_literal(2, b"ATOM");
            }))
            .is_err()
        );
    }
}
