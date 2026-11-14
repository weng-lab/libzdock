// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! Golden tests ported from the C++ characterization suite
//! (`test/record.cpp`): the frozen canonical record texts, the pinned
//! field values, and the fallback semantics, asserted against the public
//! Rust API. Phase gates extend this suite family by family.

use libpdb::{ParseContext, Record, RecordPayload, RecordType, WriteContext};

/// The C++ tests use `record.as<T>()`; the Rust port exposes the payload
/// enum, and these helpers keep the golden tables readable.
fn author(r: &Record) -> &libpdb::AuthorRecord {
    match r.payload() {
        RecordPayload::Author(a) => a,
        _ => panic!("expected the author payload"),
    }
}

fn title(r: &Record) -> &libpdb::TitleRecord {
    match r.payload() {
        RecordPayload::Title(t) => t,
        _ => panic!("expected the title payload"),
    }
}

fn compnd(r: &Record) -> &libpdb::CompndRecord {
    match r.payload() {
        RecordPayload::Compnd(c) => c,
        _ => panic!("expected the compnd payload"),
    }
}

/// Invariant: for every simple-family line (continuation-plus-text
/// records, END, ENDMDL, and UNKNOWN junk, including CRLF, truncated,
/// continued, full-width, and lowercase forms), parse yields the pinned
/// record kind and chars() renders the pinned canonical text — the exact
/// bytes the retired legacy writer produced, frozen here as explicit
/// expectations (ported from test/record.cpp).
#[test]
fn simple_families_parse_and_format_canonically() {
    let lines: [(&str, &str); 20] = [
        ("AUTHOR   1VELDE, A.V.D.", "AUTHOR   1VELDE, A.V.D."),
        (
            "AUTHOR   1AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\
             AAAAAAAAAAAAAAAAAAAAAAA",
            "AUTHOR   1AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\
             AAAAAAAAAAAAAAAAAAAAAAA",
        ),
        ("AUTHOR   2 SMITH, J.", "AUTHOR   2 SMITH, J."),
        ("AUTHOR    0 SMITH, J.", "AUTHOR    0 SMITH, J."),
        ("AUTHOR   1VELDE, A.V.D.\r\n", "AUTHOR   1VELDE, A.V.D."),
        ("AUTHOR", "AUTHOR"),
        ("TITLE    1LYSOZYME", "TITLE    1LYSOZYME"),
        ("TITLE    2 SOME TEXT", "TITLE    2 SOME TEXT"),
        (
            "TITLE    1TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT\
             TTTTTTTTTTTTTTTTTTTTTTTT",
            "TITLE    1TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT\
             TTTTTTTTTTTTTTTTTTTTTTTT",
        ),
        ("TITLE", "TITLE"),
        ("COMPND   1LYSOZYME", "COMPND   1LYSOZYME"),
        ("COMPND  10 TEN", "COMPND  10 TEN"),
        ("KEYWDS   1LYSOZYME", "KEYWDS   1LYSOZYME"),
        ("SOURCE   1HUMAN", "SOURCE   1HUMAN"),
        ("MDLTYP   1TETRAMER", "MDLTYP   1TETRAMER"),
        ("END", "END"),
        ("ENDMDL", "ENDMDL"),
        ("END  ", "END"),
        ("author   1velde", "AUTHOR   1velde"),
        ("SOME UNKNOWN JUNK TEXT\r\n", "UNKNOWN:  ??      ??"),
    ];
    for (input, expected) in lines {
        let mut context = ParseContext::default();
        let parsed = Record::parse(input, &mut context);
        let parsed = parsed.unwrap_or_else(|| panic!("no record for {input:?}"));
        assert_eq!(parsed.chars(), expected, "canonical text for {input:?}");
    }
}

/// Invariant: continuation numbers land as typed ints, text keeps its
/// leading blanks (only trailing blanks are stripped), truncation yields
/// defaults, and the AUTHOR continuation is an int as the rewrite
/// requires (ported from test/record.cpp).
#[test]
fn simple_family_fields_parse_into_the_pinned_typed_values() {
    let mut context = ParseContext::default();

    let a = Record::parse("AUTHOR   1VELDE, A.V.D.", &mut context).expect("parses");
    assert_eq!(author(&a).continuation, 1);
    assert_eq!(author(&a).authors, "VELDE, A.V.D.");

    let t = Record::parse("TITLE    2 SOME TEXT", &mut context).expect("parses");
    assert_eq!(title(&t).continuation, 2);
    assert_eq!(title(&t).text, " SOME TEXT");

    let c = Record::parse("COMPND  10 TEN", &mut context).expect("parses");
    assert_eq!(compnd(&c).continuation, 10);
    assert_eq!(compnd(&c).compound, " TEN");

    // In "AUTHOR    0 SMITH, J." the zero sits in the text field (column
    // 10); the continuation columns are blank and parse as the
    // blank-field zero, exactly as the legacy reader saw it.
    let z = Record::parse("AUTHOR    0 SMITH, J.", &mut context).expect("parses");
    assert_eq!(author(&z).continuation, 0);
    assert_eq!(author(&z).authors, "0 SMITH, J.");

    let truncated = Record::parse("AUTHOR", &mut context).expect("parses");
    assert_eq!(author(&truncated).continuation, 0);
    assert!(author(&truncated).authors.is_empty());
}

/// Invariant: a hard numeric mismatch yields None, and the caller-visible
/// junk fallback renders exactly what the legacy UNKNOWN fallback
/// rendered (ported from test/record.cpp).
#[test]
fn simple_family_hard_mismatches_fall_back_like_the_legacy_parse() {
    let mut context = ParseContext::default();
    let mismatch = "AUTHOR  X ";
    assert!(Record::parse(mismatch, &mut context).is_none());
    assert_eq!(
        Record::unknown_from(mismatch).chars(),
        "UNKNOWN:  ??      ??"
    );
}

/// Invariant: lines with no recognized record kind parse to UNKNOWN junk
/// records whose rendering matches the legacy fallback, including the
/// pinned bounded forms for overlong lines (ported from test/record.cpp).
#[test]
fn unknown_lines_parse_as_junk_records_matching_legacy() {
    for line in [
        "SOME UNKNOWN JUNK TEXT\r\n".to_string(),
        "X".repeat(120),
        "X".repeat(300),
    ] {
        let mut context = ParseContext::default();
        let parsed = Record::parse(&line, &mut context).expect("junk parses");
        assert_eq!(parsed.kind(), RecordType::Unknown);
        assert!(matches!(parsed.payload(), RecordPayload::Unknown(_)));
        // the pinned junk render the retired legacy fallback produced:
        // the short CRLF line blanks the tail, overlong lines fill with
        // the overflow stars
        let expected = if line.starts_with("SOME") {
            "UNKNOWN:  ??      ??"
        } else {
            "UNKNOWN:  ??******??"
        };
        assert_eq!(parsed.chars(), expected, "junk render for {line:?}");
    }
}

/// Invariant: rendering works from constructed payloads without a prior
/// parse, reproducing the legacy writer's continuation, padding, and
/// trailing-blank conventions; families without write tables yet format
/// as empty (ported from test/record.cpp; the fresh-atom golden lands
/// with the ATOM family).
#[test]
fn fresh_simple_records_format_from_typed_payloads() {
    assert_eq!(Record::new(RecordType::Author).chars(), "AUTHOR");
    assert_eq!(Record::new(RecordType::End).chars(), "END");
    assert_eq!(Record::new(RecordType::Endmdl).chars(), "ENDMDL");
    // families whose write tables land in later phases format as empty
    assert_eq!(Record::new(RecordType::Helix).chars(), "");

    let mut a = Record::new(RecordType::Author);
    if let RecordPayload::Author(payload) = a.payload_mut() {
        payload.continuation = 2;
        payload.authors = " SMITH, J.".to_string();
    }
    assert_eq!(a.chars(), "AUTHOR   2 SMITH, J.");

    let mut c = Record::new(RecordType::Compnd);
    if let RecordPayload::Compnd(payload) = c.payload_mut() {
        payload.continuation = 10;
        payload.compound = " TEN".to_string();
    }
    assert_eq!(c.chars(), "COMPND  10 TEN");
}

/// Invariant: the allocation-free renderer produces exactly the chars()
/// text, NUL-terminated at the trimmed length, writing nothing past the
/// declared record length inside the 83-byte buffer (ported from
/// test/record.cpp).
#[test]
fn write_into_renders_the_same_bounded_text_as_chars() {
    let lines = [
        "AUTHOR   1VELDE, A.V.D.".to_string(),
        format!("AUTHOR   1{}", "A".repeat(69)),
        "TITLE    2 SOME TEXT".to_string(),
        "COMPND  10 TEN".to_string(),
        "KEYWDS   1LYSOZYME".to_string(),
        "SOURCE   1HUMAN".to_string(),
        "MDLTYP   1TETRAMER".to_string(),
        "END".to_string(),
        "ENDMDL".to_string(),
        "X".repeat(120),
        "X".repeat(300),
    ];
    for line in lines {
        let mut context = ParseContext::default();
        let parsed = Record::parse(&line, &mut context).expect("parses");
        let mut buf = [b'#'; 83]; // sentinel past the record length
        let length = parsed.write_into(&mut buf, &WriteContext::default());
        assert!(length <= 80);
        assert_eq!(buf[length], 0);
        assert_eq!(String::from_utf8_lossy(&buf[..length]), parsed.chars());
        for byte in &buf[81..] {
            assert_eq!(*byte, b'#', "nothing written past the record length");
        }
    }
}
