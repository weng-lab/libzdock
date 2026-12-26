// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! The typed record: the record kind plus its payload, with wrong-kind
//! field access a typed error instead of a silent union misread. Ported
//! from `include/Record.hpp` and `src/record/Record.cpp`.

use crate::fields::{decode, encode};
use crate::payload::{AtomRecord, RecordPayload, UnknownRecord, payload_for};
use crate::record_type::RecordType;

/// Caller-owned PDBRUN version state: parsing a USER PDBRUN record updates
/// the context owned by the caller instead of process globals, and
/// formatting takes the output version explicitly. (The USER records land
/// in a later phase.)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ParseContext {
    pub pdbrun_version: i32,
    /// Input-quality diagnostic: the number of lines this context has seen
    /// that announce themselves as coordinate data (ATOM, HETATM, or a
    /// mark_sur line) yet parse as no record at all — the caller's signal
    /// that a file is losing atoms, never silently swallowed as UNKNOWN.
    pub coordinate_rejections: usize,
}

impl Default for ParseContext {
    fn default() -> Self {
        Self {
            pdbrun_version: 6,
            coordinate_rejections: 0,
        }
    }
}

/// The output-side counterpart of [`ParseContext`]: the PDBRUN version the
/// USER records render under.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WriteContext {
    pub pdbrun_version: i32,
}

impl Default for WriteContext {
    fn default() -> Self {
        Self { pdbrun_version: 6 }
    }
}

/// A typed record: the record kind plus its payload.
#[derive(Clone, Debug, PartialEq)]
pub struct Record {
    kind: RecordType,
    payload: RecordPayload,
}

impl Record {
    /// A record of the given kind with its payload default-constructed
    /// (`payload_for`); UNKNOWN with empty junk.
    #[must_use]
    pub fn new(kind: RecordType) -> Self {
        Self {
            kind,
            payload: payload_for(kind),
        }
    }

    /// The record kind (the C++ `type()`; `type` is a Rust keyword).
    #[must_use]
    pub fn kind(&self) -> RecordType {
        self.kind
    }

    /// The typed payload.
    #[must_use]
    pub fn payload(&self) -> &RecordPayload {
        &self.payload
    }

    /// The typed payload, mutable.
    pub fn payload_mut(&mut self) -> &mut RecordPayload {
        &mut self.payload
    }

    /// True for the ATOM, HETATM, and SIGATM kinds (the ZDATOM kind is a
    /// distinct record kind and reports false, exactly as the C++ class).
    #[must_use]
    pub fn is_atom(&self) -> bool {
        matches!(
            self.kind,
            RecordType::Atom | RecordType::Hetatm | RecordType::Sigatm
        )
    }

    /// The atom payload; panics for a non-atom record, as the C++
    /// `std::get` throws.
    #[track_caller]
    #[must_use]
    pub fn as_atom(&self) -> &AtomRecord {
        match &self.payload {
            RecordPayload::Atom(a) => a,
            _ => panic!("as_atom on a non-atom record"),
        }
    }

    /// The atom payload, mutable; panics for a non-atom record.
    #[track_caller]
    pub fn as_atom_mut(&mut self) -> &mut AtomRecord {
        match &mut self.payload {
            RecordPayload::Atom(a) => a,
            _ => panic!("as_atom on a non-atom record"),
        }
    }

    /// Parses one record line: classifies it and walks the layout table
    /// for its family. Returns `None` on a hard field mismatch (the caller
    /// falls back to [`Record::unknown_from`], as the legacy parse did)
    /// and for record families whose tables have not been ported yet.
    /// USER PDBRUN parsing updates the context owned by the caller, never
    /// process-global state.
    pub fn parse(line: &str, context: &mut ParseContext) -> Option<Self> {
        let bytes = encode(line);
        let bytes: &[u8] = &bytes;
        let kind = classify_line(line);
        if kind == RecordType::Unknown {
            return Some(Self::unknown_from(line));
        }
        let mut kind = kind;
        if kind == RecordType::User {
            kind = classify_user_subtype(bytes.get(6..).unwrap_or(&[]), context.pdbrun_version);
        }
        match kind {
            RecordType::End | RecordType::Endmdl => Some(Self::new(kind)),
            RecordType::Author
            | RecordType::Title
            | RecordType::Compnd
            | RecordType::Keywds
            | RecordType::Source
            | RecordType::Mdltyp => crate::record_text::parse_cont_text(bytes, kind),
            RecordType::Expdta => crate::record_text::parse_expdta(bytes),
            RecordType::Atom | RecordType::Hetatm | RecordType::Sigatm => {
                {
                    // the standard 80-column layout
                    let mut reader = crate::columns::ColumnReader::new(bytes);
                    let mut record = Self::new(kind);
                    if crate::record_text::parse_atom_columns(&mut reader, &mut record) {
                        return Some(record);
                    }
                }
                {
                    // the ZDATOM fallback: a fresh record, so the failed
                    // standard attempt leaves no partially written fields
                    // behind
                    let mut reader = crate::columns::ColumnReader::new(bytes);
                    let mut record = Self::new(kind);
                    if crate::record_text::parse_zdatom_columns(&mut reader, &mut record) {
                        return Some(record);
                    }
                }
                {
                    // the salvage fallback: a standard head whose wwPDB
                    // segID (73-76) and element (77-78) tail breaks the
                    // pinned blank-column literal, yet fails the numeric
                    // mark_sur tail -- classified as the standard record it
                    // announces itself as, with the tail fields kept; a
                    // genuine numeric ZDATOM line never reaches this path
                    // because the ZDATOM parse above accepts it
                    let mut reader = crate::columns::ColumnReader::new(bytes);
                    let mut record = Self::new(kind);
                    if crate::record_text::parse_atom_salvage_columns(&mut reader, &mut record) {
                        return Some(record);
                    }
                }
                if Self::looks_like_coordinate(line) {
                    context.coordinate_rejections += 1;
                }
                None // the caller falls back to the junk record
            }
            // All other families whose tables have landed.
            _ => {
                if is_user_family(kind) {
                    crate::record_text::parse_user(bytes, kind, context)
                } else {
                    crate::record_text::parse_family(bytes, kind)
                }
            }
        }
    }

    /// True when the line announces itself as coordinate data: an ATOM or
    /// HETATM record name (mark_sur lines included — they also start with
    /// ATOM). Callers use it together with
    /// `ParseContext::coordinate_rejections` to warn or fail loudly when a
    /// file loses atoms.
    #[must_use]
    pub fn looks_like_coordinate(line: &str) -> bool {
        line.as_bytes().starts_with(b"ATOM") || line.as_bytes().starts_with(b"HETATM")
    }

    /// The UNKNOWN junk fallback: the line right-aligned in 72 columns
    /// with `*` overflow, exactly as the legacy setUnknown produced.
    #[must_use]
    pub fn unknown_from(line: &str) -> Self {
        const JUNK_WIDTH: usize = 72; // the pinned unknown-junk field
        let mut record = Self::new(RecordType::Unknown);
        let mut junk = vec![b' '; JUNK_WIDTH];
        {
            let mut writer = crate::columns::ColumnWriter::new(&mut junk);
            writer.write_string(
                line,
                &crate::columns::ColumnSpec::new(0, 72, crate::columns::ColumnKind::Str),
            );
        }
        if let RecordPayload::Unknown(UnknownRecord { junk: stored }) = &mut record.payload {
            *stored = decode(&junk);
        }
        record
    }

    /// The record text with trailing blanks trimmed, bounded by the
    /// declared record length; thread-safe by construction. Non-ASCII bytes
    /// are Latin-1 chars here: write files from [`Record::write_into`]. Record
    /// families whose write tables have not been ported yet format as
    /// empty.
    #[must_use]
    pub fn chars(&self) -> String {
        self.chars_with_context(&WriteContext::default())
    }

    /// [`Record::chars`] under an explicit output context.
    #[must_use]
    pub fn chars_with_context(&self, context: &WriteContext) -> String {
        let mut buf = [0u8; 83];
        let length = self.write_into(&mut buf, context);
        decode(&buf[..length])
    }

    /// Allocation-free formatting into the caller's record buffer (sized
    /// for the widest declared layout plus a terminator); renders the same
    /// text as [`Record::chars`], NUL-terminated, returning the trimmed
    /// length. The hot-path counterpart of `chars()` for streaming loops.
    pub fn write_into(&self, out: &mut [u8; 83], context: &WriteContext) -> usize {
        crate::record_text::write_into(self, out, context)
    }
}

/// Record-name dispatch over the upper-cased first four characters
/// (space-padded), mirroring the legacy first-4-char classification. The
/// USER subtypes dispatch on the PDBRUN version and land with the USER
/// records; for now every USER line classifies as USER.
#[must_use]
pub(crate) fn classify_line(line: &str) -> RecordType {
    const KEYS: [(&[u8; 4], RecordType); 50] = [
        (b"ANIS", RecordType::Anisou),
        (b"ATOM", RecordType::Atom),
        (b"AUTH", RecordType::Author),
        (b"CAVE", RecordType::Caveat),
        (b"COMP", RecordType::Compnd),
        (b"CONE", RecordType::Conect),
        (b"CRYS", RecordType::Cryst1),
        (b"END ", RecordType::End),
        (b"ENDM", RecordType::Endmdl),
        (b"FORM", RecordType::Formul),
        (b"FTNO", RecordType::Ftnote),
        (b"HEAD", RecordType::Header),
        (b"HELI", RecordType::Helix),
        (b"HET ", RecordType::Het),
        (b"HETA", RecordType::Hetatm),
        (b"JRNL", RecordType::Jrnl),
        (b"KEYW", RecordType::Keywds),
        (b"MAST", RecordType::Master),
        (b"MDLT", RecordType::Mdltyp),
        (b"MTRI", RecordType::Mtrix),
        (b"NUMM", RecordType::Nummdl),
        (b"OBSL", RecordType::Obslte),
        (b"ORIG", RecordType::Origx),
        (b"REMA", RecordType::Remark),
        (b"REVD", RecordType::Revdat),
        (b"SCAL", RecordType::Scale),
        (b"SEQR", RecordType::Seqres),
        (b"SHEE", RecordType::Sheet),
        (b"SIGA", RecordType::Sigatm),
        (b"SIGU", RecordType::Siguij),
        (b"SITE", RecordType::Site),
        (b"SOUR", RecordType::Source),
        (b"SPLI", RecordType::Split),
        (b"SPRS", RecordType::Sprsde),
        (b"SSBO", RecordType::Ssbond),
        (b"TER ", RecordType::Ter),
        (b"TITL", RecordType::Title),
        (b"TURN", RecordType::Turn),
        (b"TVEC", RecordType::Tvect),
        (b"USER", RecordType::User),
        (b"MODE", RecordType::Model),
        (b"EXPD", RecordType::Expdta),
        (b"SYMD", RecordType::Symdes),
        (b"SYMO", RecordType::Symop),
        (b"MTXD", RecordType::Mtxdes),
        (b"CMPD", RecordType::Cmpdes),
        (b"CMPO", RecordType::Cmpont),
        (b"TRNS", RecordType::Trnsfm),
        (b"AGRD", RecordType::Agrdes),
        (b"AGGR", RecordType::Aggrgt),
    ];
    let bytes = line.as_bytes();
    let mut key = [b' '; 4];
    for (i, slot) in key.iter_mut().enumerate() {
        if i >= bytes.len() || bytes[i] == 0 || bytes[i] == b'\n' {
            break;
        }
        let c = bytes[i];
        *slot = if c.is_ascii_lowercase() {
            c - b'a' + b'A'
        } else {
            c
        };
    }
    for (k, t) in KEYS {
        if &key == k {
            return t;
        }
    }
    RecordType::Unknown
}

/// True for the USER family: the plain USER record and every USER_PDBRUN
/// subtype (the C++ `type_ == USER || type_ >= USER_PDBRUN` check over the
/// enum order).
#[must_use]
pub(crate) fn is_user_family(kind: RecordType) -> bool {
    kind == RecordType::User || kind >= RecordType::UserPdbrun
}

/// The USER subtype dispatch for one PDBRUN version, mirroring the legacy
/// pdbrun5Type/pdbrun6Type matchers over the text after "USER  ": the
/// first subtype letter selects the group and the remaining characters are
/// matched case-insensitively against fragments that carry their own
/// separating blanks.
#[must_use]
pub(crate) fn classify_user_subtype(text: &[u8], pdbrun_version: i32) -> RecordType {
    fn matches(text: &[u8], offset: usize, literal: &[u8]) -> bool {
        if offset + literal.len() > text.len() {
            return false;
        }
        for (i, &l) in literal.iter().enumerate() {
            let c = text[offset + i];
            if c != l && !(c.is_ascii_lowercase() && c - b'a' + b'A' == l) {
                return false;
            }
        }
        true
    }
    let boundary = |offset: usize| {
        offset >= text.len() || text[offset] == 0 || text[offset] == b'\n' || text[offset] == b' '
    };
    if pdbrun_version != 5 && pdbrun_version != 6 {
        // the legacy default branch recognizes only PDBRUN
        if matches(text, 1, b"DBRUN ") {
            return RecordType::UserPdbrun;
        }
        return RecordType::User;
    }
    let first = *text.first().unwrap_or(&0);
    let upper = |c: u8| c.to_ascii_uppercase();
    match first {
        c if upper(c) == b'A' => {
            if matches(text, 1, b"NGLE ") {
                return RecordType::UserAngle;
            }
            if matches(text, 1, b"TPOS ") {
                return RecordType::UserAtPos;
            }
        }
        c if upper(c) == b'B' => {
            if matches(text, 1, b"GCOLOR ") {
                return RecordType::UserBgColor;
            }
        }
        c if upper(c) == b'C' => {
            if matches(text, 1, b"HAIN ") {
                return RecordType::UserChain;
            }
            if matches(text, 1, b"NAME ") {
                return RecordType::UserCName;
            }
            if matches(text, 1, b"OLOR ") {
                return RecordType::UserColor;
            }
        }
        c if upper(c) == b'D' => {
            if matches(text, 1, b"ISTANCE ") {
                return RecordType::UserDistance;
            }
        }
        c if upper(c) == b'E' => {
            if pdbrun_version == 6 && matches(text, 1, b"NDOBJ") && boundary(6) {
                return RecordType::UserEndObj;
            }
            if pdbrun_version == 5 && matches(text, 1, b"NDOBJ ") {
                return RecordType::UserEndObj;
            }
            if matches(text, 1, b"YEPOS ") {
                return RecordType::UserEyePos;
            }
        }
        c if upper(c) == b'F' => {
            if matches(text, 1, b"ILE ") {
                return RecordType::UserFile;
            }
            if matches(text, 1, b"OCUS ") {
                return RecordType::UserFocus;
            }
        }
        c if upper(c) == b'G' => {
            if pdbrun_version == 6 {
                if text.len() < 5
                    || (text[1] != b'F' && text[1] != b'f')
                    || text[2] != b'X'
                    || text[3] != b' '
                {
                    return RecordType::User;
                }
                return match text[4] {
                    c if upper(c) == b'B' && matches(text, 5, b"EGIN ") => RecordType::UserGfxBegin,
                    c if upper(c) == b'C' && matches(text, 5, b"OLOR ") => RecordType::UserGfxColor,
                    c if upper(c) == b'E' && matches(text, 5, b"ND") && boundary(7) => {
                        RecordType::UserGfxEnd
                    }
                    c if upper(c) == b'F' && matches(text, 5, b"ONT ") => RecordType::UserGfxFont,
                    c if upper(c) == b'L' && matches(text, 5, b"ABEL ") => RecordType::UserGfxLabel,
                    c if upper(c) == b'N' && matches(text, 5, b"ORMAL ") => {
                        RecordType::UserGfxNormal
                    }
                    c if upper(c) == b'T' && matches(text, 5, b"EXTPOS ") => {
                        RecordType::UserGfxTextPos
                    }
                    c if upper(c) == b'V' && matches(text, 5, b"ERTEX ") => {
                        RecordType::UserGfxVertex
                    }
                    _ => RecordType::User,
                };
            }
            if !matches(text, 1, b"FX ") {
                return RecordType::User;
            }
            if matches(text, 4, b"COLOR ") {
                return RecordType::UserGfxColor;
            }
            if matches(text, 4, b"DRAW ") {
                return RecordType::UserGfxDraw;
            }
            if matches(text, 4, b"FONT ") {
                return RecordType::UserGfxFont;
            }
            if matches(text, 4, b"LABEL ") {
                return RecordType::UserGfxLabel;
            }
            if matches(text, 4, b"MARKER ") {
                return RecordType::UserGfxMarker;
            }
            if matches(text, 4, b"MOVE ") {
                return RecordType::UserGfxMove;
            }
            if matches(text, 4, b"POINT ") {
                return RecordType::UserGfxPoint;
            }
        }
        c if upper(c) == b'M' => {
            if matches(text, 1, b"ARKNAME ") {
                // the longer name must win
                return RecordType::UserMarkname;
            }
            if matches(text, 1, b"ARK ") {
                return RecordType::UserMark;
            }
        }
        c if upper(c) == b'O' => {
            if pdbrun_version == 6 {
                if matches(text, 1, b"BJECT") && boundary(6) {
                    return RecordType::UserObject;
                }
            } else if matches(text, 1, b"BJECT ") {
                return RecordType::UserObject;
            }
        }
        c if upper(c) == b'P' => {
            if matches(text, 1, b"DBRUN ") {
                return RecordType::UserPdbrun;
            }
        }
        c if upper(c) == b'R' => {
            if matches(text, 1, b"ADIUS ") {
                return RecordType::UserRadius;
            }
        }
        c if upper(c) == b'V' => {
            if matches(text, 1, b"IEWPORT ") {
                return RecordType::UserViewport;
            }
        }
        c if upper(c) == b'W' => {
            if matches(text, 1, b"INDOW ") {
                return RecordType::UserWindow;
            }
        }
        _ => {}
    }
    RecordType::User
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: classification upper-cases and space-pads the first four
    /// characters and stops at NUL, newline, or the line end, so "end",
    /// "END", and "END  " all classify as END while "ENDED" does not.
    #[test]
    fn classification_matches_the_legacy_first_four_chars() {
        assert_eq!(classify_line("AUTHOR   1x"), RecordType::Author);
        assert_eq!(classify_line("author   1x"), RecordType::Author);
        assert_eq!(classify_line("END"), RecordType::End);
        assert_eq!(classify_line("end  "), RecordType::End);
        assert_eq!(classify_line("END  "), RecordType::End);
        assert_eq!(classify_line("ENDED"), RecordType::Unknown);
        assert_eq!(classify_line("HETATM"), RecordType::Hetatm);
        assert_eq!(classify_line("HET "), RecordType::Het);
        assert_eq!(classify_line("HETAT"), RecordType::Hetatm);
        assert_eq!(classify_line(""), RecordType::Unknown);
        assert_eq!(classify_line("US"), RecordType::Unknown); // padded, no key
        assert_eq!(classify_line("USER"), RecordType::User);
        assert_eq!(classify_line("AB\0CD"), RecordType::Unknown);
        assert_eq!(classify_line("ATOM   "), RecordType::Atom);
    }

    /// Invariant: the unknown fallback right-aligns the line in 72 columns
    /// with '*' overflow, and the fresh UNKNOWN record carries empty junk.
    #[test]
    fn unknown_from_right_aligns_with_star_overflow() {
        let short = Record::unknown_from("JUNK");
        assert_eq!(short.chars(), "UNKNOWN:  ??      ??"); // junk[' ' * 6]
        match short.payload() {
            RecordPayload::Unknown(u) => {
                assert!(u.junk.ends_with("JUNK")); // right-aligned in 72
                assert_eq!(u.junk.len(), 72);
            }
            _ => panic!("expected the unknown payload"),
        }
        let long = Record::unknown_from(&"X".repeat(73));
        match long.payload() {
            RecordPayload::Unknown(u) => assert_eq!(u.junk, "*".repeat(72)),
            _ => panic!("expected the unknown payload"),
        }
        assert_eq!(
            Record::new(RecordType::Unknown).chars(),
            "UNKNOWN:  ??      ??"
        );
    }

    /// Invariant: the coordinate predicate matches exactly the ATOM and
    /// HETATM announce forms, and the default contexts carry version 6.
    #[test]
    fn coordinate_predicate_and_default_contexts() {
        assert!(Record::looks_like_coordinate("ATOM      1"));
        assert!(Record::looks_like_coordinate("HETATM    1"));
        assert!(Record::looks_like_coordinate("ATOM")); // mark_sur lines
        // the C++ predicate compares the first four/six characters, so a
        // longer word that opens with the record name also matches
        assert!(Record::looks_like_coordinate("ATOMX"));
        assert!(!Record::looks_like_coordinate("HETA"));
        assert!(!Record::looks_like_coordinate("TITLE"));
        assert_eq!(ParseContext::default().pdbrun_version, 6);
        assert_eq!(ParseContext::default().coordinate_rejections, 0);
        assert_eq!(WriteContext::default().pdbrun_version, 6);
    }

    /// Invariant: is_atom covers exactly ATOM, HETATM, and SIGATM; the
    /// ZDATOM kind carries the atom payload but reports false, and as_atom
    /// panics for non-atom payloads.
    #[test]
    fn atom_accessors_follow_the_cxx_semantics() {
        assert!(Record::new(RecordType::Atom).is_atom());
        assert!(Record::new(RecordType::Hetatm).is_atom());
        assert!(Record::new(RecordType::Sigatm).is_atom());
        assert!(!Record::new(RecordType::Zdatom).is_atom());
        assert!(Record::new(RecordType::Zdatom).as_atom().zdatom.is_none());
        let panicked = std::panic::catch_unwind(|| {
            let record = Record::new(RecordType::Title);
            let _ = record.as_atom();
        })
        .is_err();
        assert!(panicked);
    }
}
