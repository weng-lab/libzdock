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

fn atom(r: &Record) -> &libpdb::AtomRecord {
    match r.payload() {
        RecordPayload::Atom(a) => a,
        _ => panic!("expected the atom payload"),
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
    // Deliberate deviation: a fresh atom renders with unset occupancy and
    // temp factor (as 0.00); the legacy fresh-record 1.0 occupancy
    // default is a struct-level quirk the typed payload does not carry.
    // Parsed atoms are unaffected.
    assert_eq!(
        Record::new(RecordType::Atom).chars(),
        "ATOM      0              0       0.000   0.000   0.000  0.00  0.00"
    );
    // the generic USER record renders its prefix with blank subtype and
    // text fields, trimmed
    assert_eq!(Record::new(RecordType::User).chars(), "USER");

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

/// Invariant: the standard atom layout lands in the typed members at its
/// wwPDB columns exactly as the legacy parser stores them (the golden
/// suite's values), with names right-trimmed and codes verbatim (ported
/// from test/record.cpp).
#[test]
fn atom_columns_parse_into_the_pinned_typed_values() {
    let mut context = ParseContext::default();
    let parsed = Record::parse(
        "ATOM    352  N   MET b   1      20.321  -9.325  38.937  1.00 15.91\
         \u{0020}          N",
        &mut context,
    )
    .expect("parses");
    assert_eq!(parsed.kind(), RecordType::Atom);
    let a = atom(&parsed);
    assert_eq!(a.serial_num, 352);
    assert_eq!(a.name, " N");
    assert_eq!(a.alt_loc, ' ');
    assert_eq!(a.residue.name, "MET");
    assert_eq!(a.residue.chain_id, 'b');
    assert_eq!(a.residue.seq_num, 1);
    assert_eq!(a.residue.insert_code, ' ');
    assert_eq!(a.xyz, [20.321, -9.325, 38.937]);
    assert_eq!(a.occupancy, Some(1.0));
    assert_eq!(a.temp_factor, Some(15.91));
    assert_eq!(a.element, " N");
    assert!(a.charge.is_empty());
    assert!(a.zdatom.is_none());

    // HETATM and SIGATM classify to their own kinds over the same layout.
    for line in [
        "HETATM 9999  O   HOH A 999       1.500  -2.250   3.750  0.50 \
         20.00           O",
        "SIGATM    1  N   ALA A   1       0.020   0.020   0.020  0.00  \
         1.00",
    ] {
        let parsed = Record::parse(line, &mut context).expect("parses");
        assert!(matches!(parsed.payload(), RecordPayload::Atom(_)));
    }
}

/// Invariant: an atom line that fails the standard layout parses with the
/// 82-column ZDATOM extension (type retained), one that fails both falls
/// back to the junk record, and a truncated line parses as ATOM with
/// defaults — all byte-for-byte with the legacy path (ported from
/// test/record.cpp).
#[test]
fn atom_lines_fall_back_to_zdatom_and_to_junk_like_the_legacy_parse() {
    let mut context = ParseContext::default();

    let zdatom_line = "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1     1 1.23\
                       \u{0020}    ALA  1.50";
    let z = Record::parse(zdatom_line, &mut context).expect("parses");
    assert_eq!(z.kind(), RecordType::Atom);
    let zdatom = z.as_atom().zdatom.as_ref().expect("zdatom set");
    assert_eq!(zdatom.kind, 1);
    assert_eq!(zdatom.surface, 1);
    assert_eq!(zdatom.rad, 1.23);
    assert_eq!(zdatom.segid, " ALA");
    assert_eq!(zdatom.chg, 1.5);
    assert_eq!(z.chars(), zdatom_line);

    // The junk fallback for lines that fit neither layout.
    for junk_line in [
        "ATOM   1X",
        "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 10.00\r\n",
    ] {
        assert!(Record::parse(junk_line, &mut context).is_none());
        // the pinned junk render the retired legacy fallback produced:
        // the short mismatch blanks the tail, the CRLF line keeps its
        // truncated atom text in the junk window
        let expected = if junk_line == "ATOM   1X" {
            "UNKNOWN:  ??      ??"
        } else {
            "UNKNOWN:  ??    AT??"
        };
        assert_eq!(Record::unknown_from(junk_line).chars(), expected);
    }

    // Truncated atom lines parse with defaults, not junk.
    let truncated = Record::parse("ATOM", &mut context).expect("parses");
    assert_eq!(truncated.kind(), RecordType::Atom);
    assert_eq!(truncated.as_atom().serial_num, 0);
    assert_eq!(truncated.as_atom().xyz[0], 0.0);
    assert_eq!(
        truncated.chars(),
        "ATOM      0              0       0.000   0.000   0.000  0.00  0.00"
    );
}

/// Invariant: an ATOM/HETATM line that fails the pinned blank-column
/// literal at 67-76 because it carries a wwPDB segID (73-76, left-
/// justified), element (77-78, right-justified), and optionally a charge
/// (79-80), and that also fails the numeric mark_sur tail, parses as the
/// standard record it announces with the tail fields kept, renders
/// byte-identically to its input, and round-trips stably. The legacy
/// parser stores such lines as junk — the deliberate modern gain,
/// asserted here as a classification difference rather than text parity
/// (ported from test/record.cpp).
#[test]
fn standard_atom_lines_with_a_wwpdb_tail_salvage_their_fields() {
    let head = "    1" // %5d serial
        .to_string()
        + " " // literal space
        + " CA " // %-4s atom name
        + " " // %c altLoc
        + "ALA " // %-4s residue name
        + "A" // %c chain id
        + "   1" // %4d sequence
        + " " // %c insert code
        + "   " // literal spaces
        + "   1.000   2.000   3.000" // %8.3f coordinates
        + "  1.00 22.00"; // %6.2f occupancy, tempFactor
    // (prefix, tail, segid, element, charge)
    let fixtures: [(&str, &str, &str, &str, &str); 4] = [
        // the dominant corpus shape: chain-letter segID, one-letter element
        ("ATOM  ", "      A    C", "A", " C", ""),
        // a segID carrying digits ("1SG"-style masked shape)
        ("ATOM  ", "      1AB  N", "1AB", " N", ""),
        // a charge in columns 79-80 (right-justified like the element)
        ("ATOM  ", "      A    C2-", "A", " C", "2-"),
        // the HETATM shape
        ("HETATM", "      W    O", "W", " O", ""),
    ];
    for (prefix, tail, segid, element, charge) in fixtures {
        let line = format!("{prefix}{head}{tail}");
        let mut context = ParseContext::default();
        let parsed = Record::parse(&line, &mut context).expect("salvages");
        assert!(
            parsed.kind() == RecordType::Atom || parsed.kind() == RecordType::Hetatm,
            "wrong kind for {line:?}"
        );
        // the deliberate divergence from the retired legacy parser, which
        // stored these lines as junk
        let a = atom(&parsed);
        assert!(a.zdatom.is_none());
        assert_eq!(a.serial_num, 1);
        assert_eq!(a.name, " CA");
        assert_eq!(a.residue.name, "ALA");
        assert_eq!(a.residue.chain_id, 'A');
        assert_eq!(a.residue.seq_num, 1);
        assert_eq!(a.xyz, [1.0, 2.0, 3.0]);
        assert_eq!(a.occupancy, Some(1.0));
        assert_eq!(a.temp_factor, Some(22.0));
        assert_eq!(a.segid, segid);
        assert_eq!(a.element, element);
        assert_eq!(a.charge, charge);
        // the render restores the input byte-for-byte and round-trips
        assert_eq!(parsed.chars(), line);
        let mut again = ParseContext::default();
        let reread = Record::parse(parsed.chars().as_str(), &mut again).expect("round-trips");
        assert_eq!(reread.as_atom().segid, a.segid);
        assert_eq!(reread.as_atom().element, a.element);
        assert_eq!(reread.chars(), parsed.chars());
        // the tail stays out of the coordinate-rejection census
        assert_eq!(context.coordinate_rejections, 0);
    }
}

/// Invariant: a coordinate-looking line that no layout accepts returns no
/// record, increments the caller's ParseContext rejection counter (the
/// warning/error hook), and is distinguishable from non-coordinate junk,
/// which does not count; the pinned charge-overflow render degrades to
/// junk and counts too (ported from test/record.cpp).
#[test]
fn unparsable_coordinate_lines_are_counted_not_silent() {
    let broken_coords = "ATOM      1  CA  ALA A   1      XX.000   2.000   3.000  1.00 22.00\
                         \u{0020}     A    C";
    let mut context = ParseContext::default();
    assert!(Record::parse(broken_coords, &mut context).is_none());
    assert_eq!(context.coordinate_rejections, 1);
    assert!(Record::looks_like_coordinate(broken_coords));

    let junk = "GARBAGE AND NOT A RECORD AT ALL";
    let junk_record = Record::parse(junk, &mut context).expect("junk parses");
    assert_eq!(junk_record.kind(), RecordType::Unknown);
    assert_eq!(context.coordinate_rejections, 1); // unchanged
    assert!(!Record::looks_like_coordinate(junk));

    // the pinned '*****' charge-overflow render degrades loudly and counts
    let overflow = "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1     1 1.23\
                    \u{0020}    ALA -12.3";
    let mut overflow_context = ParseContext::default();
    let rendered = Record::parse(overflow, &mut overflow_context).expect("parses");
    let stars = rendered.chars();
    assert!(stars.contains("*****"));
    let mut reread_context = ParseContext::default();
    assert!(Record::parse(stars.as_str(), &mut reread_context).is_none());
    assert_eq!(reread_context.coordinate_rejections, 1);
}

/// Invariant: the pinned charge forms render across the full 82-column
/// layout, the zero-less input normalizes to "-0.15", and a charge too
/// wide for %5.2f renders as asterisks and the rendered line re-parses as
/// UNKNOWN junk (the read itself accepts the value; only the render
/// overflows) — every parsable rendering matches the legacy text
/// byte-for-byte (ported from test/record.cpp).
#[test]
fn zdatom_charges_survive_the_pinned_cases() {
    let base = "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1     1 1.23\
                \u{0020}    ALA "
        .to_string();
    let cases: [(&str, f64, &str); 5] = [
        (" 1.50", 1.5, " 1.50"),
        (" 0.25", 0.25, " 0.25"),
        ("-0.45", -0.45, "-0.45"),
        (" -.15", -0.15, "-0.15"),
        ("-12.3", -12.3, "*****"),
    ];
    let mut context = ParseContext::default();
    for (suffix, charge, rendered) in cases {
        let line = format!("{base}{suffix}");
        let parsed = Record::parse(&line, &mut context).expect("parses");
        assert_eq!(
            parsed.as_atom().zdatom.as_ref().expect("zdatom").chg,
            charge
        );
        assert_eq!(parsed.chars(), format!("{base}{rendered}"));
        // the rendered line re-parses and re-renders stably; the asterisk
        // rendering degrades to the junk fallback exactly as the legacy
        // one does
        let mut again = ParseContext::default();
        let reread = Record::parse(parsed.chars().as_str(), &mut again);
        if rendered == "*****" {
            assert!(reread.is_none());
            assert_eq!(
                Record::unknown_from(parsed.chars().as_str()).chars(),
                "UNKNOWN:  ??******??"
            );
        } else {
            let reread = reread.expect("round-trips");
            assert_eq!(
                reread.as_atom().zdatom.as_ref().expect("zdatom").chg,
                charge
            );
            assert_eq!(reread.chars(), parsed.chars());
        }
    }
}

/// Invariant (deliberate deviation): the ZDATOM fallback parses on a
/// fresh record, so occupancy stays unset instead of carrying the failed
/// standard attempt's partial write; ZDATOM text never renders occupancy,
/// so no golden line changes (ported from test/record.cpp).
#[test]
fn clean_zdatom_parse_leaves_occupancy_unset() {
    let mut context = ParseContext::default();
    let z = Record::parse(
        "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1     1 1.23\
         \u{0020}    ALA  1.50",
        &mut context,
    )
    .expect("parses");
    assert!(z.as_atom().occupancy.is_none());
    assert!(z.as_atom().temp_factor.is_none());
}

/// Invariant: the 82-column ZDATOM layout renders fully (the pinned
/// full-width case), writes nothing past the declared length in the
/// 83-byte buffer, and standard atoms stay at 80 columns (ported from
/// test/record.cpp).
#[test]
fn zdatom_records_render_82_columns_inside_the_write_buffer() {
    let mut context = ParseContext::default();
    let z = Record::parse(
        "ATOM      1  CA  ALA A   1      12.345  -6.789  10.000  1     1 1.23\
         \u{0020}    ALA  1.50",
        &mut context,
    )
    .expect("parses");
    assert_eq!(z.chars().len(), 82);
    assert_eq!(
        z.chars(),
        "ATOM      1  CA  ALA A   1      12.345  -6.789  10.000  1     1 1.23\
         \u{0020}    ALA  1.50"
    );
    let mut buf = [b'#'; 83];
    let n = z.write_into(&mut buf, &WriteContext::default());
    assert_eq!(n, 82);
    assert_eq!(buf[82], 0); // the terminator lands at the declared length
    assert_eq!(String::from_utf8_lossy(&buf[..82]), z.chars());
}

/// Invariant: every real 82-column ZDATOM line from the stored example
/// results (1UDH/1POH and blank segment ids, zero-less and normalized
/// charge forms) parses to the same kind and byte-identical text, and the
/// rendered line re-parses and re-renders stably (ported from
/// test/record.cpp; the fixture ships in the shared test data).
#[test]
fn real_mark_sur_fixtures_round_trip() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../test/data/ZDATOM/mark_sur.pdb"
    );
    let data = std::fs::read_to_string(path).expect("mark_sur fixture readable");
    for line in data.lines() {
        assert_eq!(line.len(), 82, "82-column fixture line: {line:?}");
        let mut context = ParseContext::default();
        let parsed = Record::parse(line, &mut context).expect("parses");
        assert!(parsed.as_atom().zdatom.is_some(), "zdatom set for {line:?}");
        // the render canonicalizes zero-less charges (pinned in the charge
        // test) and re-parses stably
        let mut again = ParseContext::default();
        let reread = Record::parse(parsed.chars().as_str(), &mut again).expect("round-trips");
        assert!(reread.as_atom().zdatom.is_some());
        assert_eq!(
            reread.as_atom().zdatom.as_ref().expect("zdatom").chg,
            parsed.as_atom().zdatom.as_ref().expect("zdatom").chg
        );
        assert_eq!(reread.chars(), parsed.chars());
    }
}

/// The C++ tests use `record.as<T>()`; this macro keeps the golden tables
/// readable.
macro_rules! payload_of {
    ($record:expr, $variant:ident) => {
        match $record.payload() {
            RecordPayload::$variant(p) => p,
            _ => panic!(concat!("expected the ", stringify!($variant), " payload")),
        }
    };
}

/// Invariant: every structural, residue-heavy, and single-value record
/// line (the characterization fixtures plus continued and zero-valued
/// forms) parses and renders its pinned canonical text — the exact bytes
/// the retired legacy writer produced, including the %D zero-as-blank
/// continuations and the MODEL read/write column asymmetry, frozen here
/// as explicit expectations; each rendered line re-parses and re-renders
/// stably (ported from test/record.cpp).
#[test]
fn structural_families_parse_and_format_canonically() {
    let lines: [(&str, &str); 62] = [
        (
            "HELIX    1  H1 ALA A   10  LEU A   15  1                                     6",
            "HELIX    1  H1 ALA A   10  LEU A   15  1",
        ),
        (
            "HELIX    0  H1 ALA A   10  LEU A   15  0                                     0",
            "HELIX       H1 ALA A   10  LEU A   15",
        ),
        (
            "SHEET    1  S1 5 ALA A  10  LEU A  15  0  N  ALA A  10   O  LEU A  15",
            "SHEET    1  S1 5 ALA A  10  LEU A  15  0  N  ALA A  10   O  LEU A  15",
        ),
        (
            "SHEET    0  S1 0 ALA A   0  LEU A   0  0  N  ALA A   0   O  LEU A   0",
            "SHEET       S1 0 ALA A   0  LEU A   0  0  N  ALA A       O  LEU A",
        ),
        (
            "SITE     1 CAT  2 GLY A  10  ALA A  15  VAL A  20  LEU A  25",
            "SITE     1 CAT  2 GLY A  10  ALA A  15  VAL A  20  LEU A  25",
        ),
        ("SITE     0 CAT  0", "SITE     0 CAT  0"),
        (
            "SSBOND   1 CYS A   10    CYS A   25    1555   1555  2.05",
            "SSBOND   1 CYS A   10    CYS A   25                                       0.00",
        ),
        (
            "SSBOND   0 CYS A   10    CYS A   25       0     0  0.00",
            "SSBOND     CYS A   10    CYS A   25                                       0.00",
        ),
        ("TER       1      ALA A  10", "TER       1      ALA A  10"),
        ("TER       0      ALA A   0", "TER       0      ALA A   0"),
        (
            "TURN     1  T1 ALA A  10  LEU A  15     TURN",
            "TURN     1  T1 ALA A  10  LEU A  15     TURN",
        ),
        (
            "TURN     0  T1 ALA A  10  LEU A  15     ",
            "TURN        T1 ALA A  10  LEU A  15",
        ),
        (
            "CMPONT   1  ALAA    1   ALAA    2",
            "CMPONT   1  ALAA    1   ALAA    2",
        ),
        (
            "CONECT    1    2    3    4    5    6    7    8",
            "CONECT    1    2    3    4    5    6    7    8",
        ),
        (
            "CONECT    0    0    0    0    0    0    0    0    0    0    0",
            "CONECT    0",
        ),
        (
            "CRYST1   78.900   78.900   85.700  90.00  90.00  90.00 P 21 21 21    8",
            "CRYST1   78.900   78.900   85.700  90.00  90.00  90.00 P 21 21 21    8",
        ),
        (
            "MTRIX1   1  1.000000  0.000000  0.000000        0.00000",
            "MTRIX1   1  1.000000  0.000000  0.000000        0.00000",
        ),
        (
            "MTRIX1   0  0.000000  0.000000  0.000000        0.00000        0",
            "MTRIX1   0  0.000000  0.000000  0.000000        0.00000",
        ),
        (
            "ORIGX1      1.000000  0.000000  0.000000        0.00000",
            "ORIGX1      1.000000  0.000000  0.000000        0.00000",
        ),
        (
            "SCALE1      0.017400  0.000000  0.000000        0.00000",
            "SCALE1      0.017400  0.000000  0.000000        0.00000",
        ),
        (
            "SYMOP1   1  1.000000  0.000000  0.000000        0.00000",
            "SYMOP1   1  1.000000  0.000000  0.000000        0.00000",
        ),
        (
            "REVDAT   1   29-MAR-95 1LYZ    1       REVDAT",
            "REVDAT   1   29-MAR-95 1LYZ    1       REVDAT",
        ),
        (
            "REVDAT   0   00-XXX-00 0XXX    0       ",
            "REVDAT       00-XXX-00 0XXX    0",
        ),
        ("SEQRES   1 A    2  GLY  ALA", "SEQRES   1 A    2  GLY  ALA"),
        ("SEQRES   0 A    0  ", "SEQRES   0 A    0"),
        ("SPLIT    1 1ABZ 2CDZ", "SPLIT    1 1ABZ 2CDZ"),
        ("SPLIT    0 ", "SPLIT"),
        (
            "OBSLTE   1 24-JAN-95 1LYZ      2LYZ",
            "OBSLTE   1 24-JAN-95 1LYZ      2LYZ",
        ),
        (
            "OBSLTE   0 00-XXX-00 0XXX     ",
            "OBSLTE     00-XXX-00 0XXX",
        ),
        (
            "SPRSDE   1 24-JAN-95 1LYZ      2LYZ",
            "SPRSDE   1 24-JAN-95 1LYZ      2LYZ",
        ),
        (
            "MASTER        2    0    1    1    1    1    1    0  126    1   10    1",
            "MASTER        2    0    1    1    1    1    1    0  126    1   10    1",
        ),
        (
            "MASTER        0    0    0    0    0    0    0    0    0    0    0    0",
            "MASTER        0    0    0    0    0    0    0    0    0    0    0    0",
        ),
        (
            "AGGRGT   1   2   3   4   0   0   0   0   0   0   0   0   0   0   0   0",
            "AGGRGT   1   2   3   4   0   0   0   0   0   0   0   0   0   0   0   0",
        ),
        (
            "AGGRGT   0   0   0   0   0   0   0   0   0   0   0   0   0   0   0   0",
            "AGGRGT   0   0   0   0   0   0   0   0   0   0   0   0   0   0   0   0",
        ),
        ("TRNSFM   1   1   1", "TRNSFM   1   1   1"),
        ("TRNSFM   0   0   0", "TRNSFM   0   0   0"),
        (
            "TVECT    1   0.10000   0.20000   0.30000VECTOR",
            "TVECT    1   0.10000   0.20000   0.30000VECTOR",
        ),
        (
            "TVECT    0   0.00000   0.00000   0.00000",
            "TVECT        0.00000   0.00000   0.00000",
        ),
        (
            "HET    NAG  A   1      14     N-ACETYL-D-GLUCOSAMINE",
            "HET    NAG  A   1      14     N-ACETYL-D-GLUCOSAMINE",
        ),
        ("HET    NAG  A   1      14", "HET    NAG  A   1      14"),
        ("FORMUL   2  HOH  1*(H2 O)", "FORMUL   2  HOH  1*(H2 O)"),
        ("FORMUL   0    0  0 ", "FORMUL        0"),
        (
            "HEADER    TRANSFERASE24-JAN-95   1LYZ",
            "HEADER    TRANSFERASE24-JAN-95   1LYZ",
        ),
        ("HEADER                        ", "HEADER"),
        (
            "CAVEAT   1 1LYZ    SOME WARNING TEXT",
            "CAVEAT   1 1LYZ    SOME WARNING TEXT",
        ),
        ("CAVEAT   0 0XXX    ", "CAVEAT     0XXX"),
        ("JRNL        TO BE PUBLISHED", "JRNL        TO BE PUBLISHED"),
        ("JRNL        ", "JRNL"),
        ("MODEL        1", "MODEL        1"),
        ("MODEL    ", "MODEL        0"),
        ("NUMMDL    2", "NUMMDL    2"),
        ("NUMMDL    ", "NUMMDL    0"),
        ("EXPDTA   1X-RAY DIFFRACTION", "EXPDTA   1X-RAY DIFFRACTION"),
        ("EXPDTA   0", "EXPDTA"),
        (
            "AGRDES   1                                             AN AGGREGATE DESCRIPTION",
            "AGRDES   1                                             AN AGGREGATE DESCRIPTION",
        ),
        ("AGRDES   0 ", "AGRDES   0"),
        (
            "SYMDES   1                                               A SYMMETRY DESCRIPTION",
            "SYMDES   1                                               A SYMMETRY DESCRIPTION",
        ),
        (
            "MTXDES   1                                                 A MATRIX DESCRIPTION",
            "MTXDES   1                                                 A MATRIX DESCRIPTION",
        ),
        (
            "CMPDES   1                                                A COMPONENT DESCRIPTION",
            "CMPDES   1                                                A COMPONENT DESCRIPTI",
        ),
        ("FTNOTE   1 A FOOTNOTE", "FTNOTE   1 A FOOTNOTE"),
        (
            "REMARK   1 RRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRR",
            "REMARK   1 RRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRRR",
        ),
        ("REMARK   0 ", "REMARK"),
    ];
    for (input, expected) in lines {
        let mut context = ParseContext::default();
        let parsed = Record::parse(input, &mut context);
        let parsed = parsed.unwrap_or_else(|| panic!("no record for {input:?}"));
        assert_eq!(parsed.chars(), expected, "canonical text for {input:?}");
        // the rendered line re-parses and re-renders stably
        let mut again = ParseContext::default();
        let reread = Record::parse(parsed.chars().as_str(), &mut again)
            .unwrap_or_else(|| panic!("no re-record for {input:?}"));
        assert_eq!(reread.chars(), parsed.chars(), "stable text for {input:?}");
    }
}

/// Invariant: HEADER reads a 9-column date but writes an 11-column left-
/// justified date plus a literal space, so a classification that overflows
/// its 40 columns and spills characters into the date field renders back
/// at the spill position — the rendered line is the input line again,
/// byte-for-byte (ported from test/record.cpp).
#[test]
fn header_writes_its_date_left_justified_like_the_legacy_writer() {
    let input = "HEADER    TEN ELEVEN TWELVE THIRTEEN FOURTEEN FIFTEE";
    assert_eq!(input.len(), 52);
    let mut context = ParseContext::default();
    let parsed = Record::parse(input, &mut context).expect("parses");
    let h = payload_of!(parsed, Header);
    assert_eq!(h.classification, "TEN ELEVEN TWELVE THIRTEEN FOURTEEN FIFT");
    assert_eq!(h.timestamp, "EE");
    assert_eq!(h.id, "");
    assert_eq!(parsed.chars(), input);
    // the rendered line re-parses to the same fields
    let mut again = ParseContext::default();
    let reread = Record::parse(parsed.chars().as_str(), &mut again).expect("round-trips");
    assert_eq!(payload_of!(reread, Header).classification, h.classification);
    assert_eq!(payload_of!(reread, Header).timestamp, h.timestamp);
    assert_eq!(reread.chars(), parsed.chars());
}

/// Invariant: the two families write the same u-column layout with
/// different zero emitters — legacy ANISOU uses plain %7d (a parsed zero
/// is a right-justified 0, so the line keeps its full width) and legacy
/// SIGUIJ uses %7D (a parsed zero is a blank field, so trailing zeros
/// trim away) — and each form round-trips stably (ported from
/// test/record.cpp).
#[test]
fn anisou_and_siguij_render_parsed_zeros_differently() {
    let head = "    1" // %5d serial
        .to_string()
        + " " // literal space
        + " N  " // %-4s atom name
        + " " // %c altLoc
        + "GLY " // %-4s residue name
        + "A" // %c chain id
        + "  12" // %4d sequence
        + "  " // %c insert code + literal space
        + "   1234"; // %7d u[0]
    let zero_plain = "      0"; // %7d of 0
    let zero_blank = "       "; // %7D of 0
    let all_zero_anisou = "ANISOU".to_string()
        + &head
        + zero_plain
        + zero_plain
        + zero_plain
        + zero_plain
        + zero_plain;
    let all_zero_siguij = "SIGUIJ".to_string()
        + &head
        + zero_blank
        + zero_blank
        + zero_blank
        + zero_blank
        + zero_blank;
    let mixed_anisou =
        "ANISOU".to_string() + &head + zero_plain + "   -567" + "      8" + zero_plain + "   9012";
    let mixed_siguij =
        "SIGUIJ".to_string() + &head + zero_blank + "   -567" + "      8" + zero_blank + "   9012";
    // (line, render, u payload)
    let anisou_fixtures: [(&str, &str, [i32; 6]); 2] = [
        (
            all_zero_anisou.as_str(),
            all_zero_anisou.as_str(),
            [1234, 0, 0, 0, 0, 0],
        ),
        (
            mixed_anisou.as_str(),
            mixed_anisou.as_str(),
            [1234, 0, -567, 8, 0, 9012],
        ),
    ];
    let siguij_fixtures: [(&str, &str, [i32; 6]); 2] = [
        // the all-blank u tail parses as zeros and trims away on render
        (
            all_zero_siguij.as_str(),
            &format!("SIGUIJ{head}"),
            [1234, 0, 0, 0, 0, 0],
        ),
        (
            mixed_siguij.as_str(),
            mixed_siguij.as_str(),
            [1234, 0, -567, 8, 0, 9012],
        ),
    ];
    for (fixtures, zero_plain_kind) in [(&anisou_fixtures, true), (&siguij_fixtures, false)] {
        for (line, render, u) in fixtures.iter() {
            let _ = zero_plain_kind;
            let mut context = ParseContext::default();
            let parsed = Record::parse(line, &mut context).expect("parses");
            // the render matches the hand-derived canonical form, which is
            // the exact text the retired legacy writer produced
            assert_eq!(parsed.chars(), *render, "canonical text for {line:?}");
            let a = payload_of!(parsed, Anisou);
            assert_eq!(a.u, *u);
            // the rendered line re-parses to the same payload
            let mut again = ParseContext::default();
            let reread = Record::parse(parsed.chars().as_str(), &mut again).expect("round-trips");
            assert_eq!(payload_of!(reread, Anisou).u, a.u);
            assert_eq!(reread.chars(), parsed.chars());
        }
    }
}

/// Invariant: representative members land in their typed payload fields
/// at their wwPDB columns, matching the golden struct assertions (ported
/// from test/record.cpp).
#[test]
fn structural_family_fields_parse_into_the_pinned_typed_values() {
    let mut context = ParseContext::default();
    let spaces23 = " ".repeat(23);

    let helix = Record::parse(
        "HELIX    1  H1 ALA A   10  LEU A   15  1                       \
         \u{0020}          6",
        &mut context,
    )
    .expect("parses");
    let h = payload_of!(helix, Helix);
    assert_eq!(h.serial_num, 1);
    assert_eq!(h.id, " H1");
    assert_eq!(h.residues[0].name, "ALA");
    assert_eq!(h.residues[0].seq_num, 10);
    assert_eq!(h.residues[1].name, "LEU");
    assert_eq!(h.kind, 1);
    assert_eq!(h.length, 6);

    let conect = Record::parse(
        "CONECT    1    2    3    4    5    6    7    8",
        &mut context,
    )
    .expect("parses");
    let c = payload_of!(conect, Conect);
    assert_eq!(c.serial_num, 1);
    assert_eq!(c.covalent[0], 2);
    assert_eq!(c.covalent[3], 5);
    assert_eq!(c.bonds[0].hydrogen[0], 6);
    assert_eq!(c.bonds[0].hydrogen[1], 7);
    assert_eq!(c.bonds[0].salt, 8);
    // the line ends after bonds[0].salt; bonds[1] parses with defaults
    assert_eq!(c.bonds[1].hydrogen[0], 0);
    assert_eq!(c.bonds[1].salt, 0);

    let cmpont = Record::parse("CMPONT   1  ALAA    1   ALAA    2", &mut context).expect("parses");
    let c = payload_of!(cmpont, Cmpont);
    assert_eq!(c.seq_num, 1);
    assert_eq!(c.residues[0].name, " ALA");
    assert_eq!(c.residues[0].chain_id, 'A');
    assert_eq!(c.residues[0].seq_num, 1);
    assert_eq!(c.residues[1].name, " ALA");
    assert_eq!(c.residues[1].seq_num, 2);

    let ssbond = Record::parse(
        &format!("SSBOND   1 CYS A   10    CYS A   25 {spaces23}  1555   1555  2.05"),
        &mut context,
    )
    .expect("parses");
    let s = payload_of!(ssbond, Ssbond);
    assert_eq!(s.seq_num, 1);
    assert_eq!(s.residues[0].name, "CYS");
    assert_eq!(s.residues[0].seq_num, 10);
    assert_eq!(s.residues[1].name, "CYS");
    assert_eq!(s.residues[1].seq_num, 25);
    assert_eq!(s.sym1, 1555);
    assert_eq!(s.sym2, 1555);
    assert_eq!(s.length, 2.05);

    let cryst1 = Record::parse(
        "CRYST1   78.900   78.900   85.700  90.00  90.00  90.00 P 21 21 21    8",
        &mut context,
    )
    .expect("parses");
    let c = payload_of!(cryst1, Cryst1);
    assert_eq!(c.a, 78.9);
    assert_eq!(c.gamma, 90.0);
    assert_eq!(c.space_grp, "P 21 21 21");
    assert_eq!(c.z, 8);

    let model = Record::parse("MODEL        1", &mut context).expect("parses");
    assert_eq!(payload_of!(model, Model).num, 1);

    let caveat =
        Record::parse("CAVEAT   1 1LYZ    SOME WARNING TEXT", &mut context).expect("parses");
    let c = payload_of!(caveat, Caveat);
    assert_eq!(c.id, "1LYZ");
    assert_eq!(c.text, "SOME WARNING TEXT");
}

/// The USER fixture tables, ported from the retired characterization suite
/// (test/pdb_records.cpp at c045df4~1 — the frozen canonical texts the
/// modern C++ class pinned before the legacy parser's removal).
mod user_fixtures {
    pub const V6: [(&str, &str); 26] = [
        ("USER_PDBRUN", "USER  PDBRUN  6"),
        ("USER_EYEPOS", "USER  EYEPOS     1.000     2.000     3.000"),
        ("USER_ATPOS", "USER  ATPOS      4.000     5.000     6.000"),
        (
            "USER_WINDOW",
            "USER  WINDOW     1.000     2.000     3.000     4.000     5.000     6.000",
        ),
        ("USER_FOCUS", "USER  FOCUS      1.500"),
        (
            "USER_VIEWPORT",
            "USER  VIEWPORT     1.000     2.000     3.000     4.000",
        ),
        ("USER_BGCOLOR", "USER  BGCOLOR 0.100 0.200 0.300"),
        (
            "USER_ANGLE",
            "USER  ANGLE      1      2      3      4   109.500",
        ),
        ("USER_DISTANCE", "USER  DISTANCE      1      2     3.500"),
        ("USER_FILE", "USER  FILE    1 /tmp/foo.pdb"),
        ("USER_MARKNAME", "USER  MARKNAME MARK1"),
        ("USER_MARK", "USER  MARK MARK1"),
        ("USER_CNAME", "USER  CNAME 1.000 0.000 0.000 RED"),
        ("USER_COLOR", "USER  COLOR 0.000 1.000 0.000 GREEN"),
        ("USER_RADIUS", "USER  RADIUS   1.250"),
        ("USER_OBJECT", "USER  OBJECT"),
        ("USER_ENDOBJ", "USER  ENDOBJ"),
        ("USER_CHAIN", "USER  CHAIN      1     10"),
        ("USER_GFX_BEGIN", "USER  GFX BEGIN LINES"),
        ("USER_GFX_END", "USER  GFX END"),
        ("USER_GFX_COLOR", "USER  GFX COLOR 1.000 0.000 0.000 RED"),
        (
            "USER_GFX_NORMAL",
            "USER  GFX NORMAL     0.000     0.000     1.000",
        ),
        (
            "USER_GFX_VERTEX",
            "USER  GFX VERTEX     1.000     2.000     3.000",
        ),
        ("USER_GFX_FONT", "USER  GFX FONT  10 Helvetica"),
        (
            "USER_GFX_TEXTPOS",
            "USER  GFX TEXTPOS     1.000     2.000     3.000",
        ),
        ("USER_GFX_LABEL", "USER  GFX LABEL LABEL TEXT"),
    ];
    pub const V5: [(&str, &str); 30] = [
        ("USER_PDBRUN", "USER  PDBRUN  5"),
        ("USER_EYEPOS", "USER  EYEPOS     1.000     2.000     3.000"),
        ("USER_ATPOS", "USER  ATPOS      4.000     5.000     6.000"),
        (
            "USER_WINDOW",
            "USER  WINDOW     1.000     2.000     3.000     4.000     5.000     6.000",
        ),
        ("USER_FOCUS", "USER  FOCUS     1.500"),
        (
            "USER_VIEWPORT",
            "USER  VIEWPORT     1.000     2.000     3.000     4.000",
        ),
        ("USER_BGCOLOR", "USER  BGCOLOR 0.100 0.200 0.300"),
        (
            "USER_ANGLE",
            "USER  ANGLE  1      1      2      3      4  109.500",
        ),
        ("USER_DISTANCE", "USER  DISTANCE  1      1      2    3.500"),
        ("USER_FILE", "USER  FILE /tmp/foo.pdb"),
        ("USER_OBJECT", "USER  OBJECT   1"),
        ("USER_ENDOBJ", "USER  ENDOBJ   1"),
        ("USER_CHAIN", "USER  CHAIN 1 10"),
        ("USER_RADIUS", "USER  RADIUS   1.250"),
        ("USER_CNAME", "USER  CNAME RED 0.100 0.200 0.300"),
        ("USER_COLOR", "USER  COLOR RED 1.000 0.000 0.000"),
        ("USER_GFX_COLOR", "USER  GFX COLOR RED 1.000 0.000 0.000"),
        ("USER_GFX_FONT", "USER  GFX FONT Helvetica 10"),
        (
            "USER_GFX_MOVE",
            "USER  GFX MOVE     1.000     2.000     3.000",
        ),
        (
            "USER_GFX_DRAW",
            "USER  GFX DRAW     1.000     2.000     3.000",
        ),
        (
            "USER_GFX_MARKER",
            "USER  GFX MARKER     1.000     2.000     3.000",
        ),
        (
            "USER_GFX_POINT",
            "USER  GFX POINT     1.000     2.000     3.000",
        ),
        // v5 has no dedicated reader/writer: these parse and format as USER.
        ("USER", "USER  MARKNAME MARK1"),
        ("USER", "USER  MARK MARK1"),
        ("USER", "USER  GFX BEGIN LINES"),
        ("USER", "USER  GFX END"),
        ("USER", "USER  GFX NORMAL     0.000     0.000     1.000"),
        ("USER", "USER  GFX VERTEX     1.000     2.000     3.000"),
        ("USER", "USER  GFX TEXTPOS     1.000     2.000     3.000"),
        ("USER", "USER  XX SOMETHING"),
    ];
}

/// Invariant: v6 USER records keep their specific kinds and text across a
/// parse/format cycle under the default PDBRUN input version, and the
/// parsed fields land in their typed payloads (ported from the retired
/// test/pdb_records.cpp).
#[test]
fn pdbrun6_user_records_round_trip() {
    for (type_name, line) in user_fixtures::V6 {
        let mut context = ParseContext::default();
        let parsed =
            Record::parse(line, &mut context).unwrap_or_else(|| panic!("no record for {line:?}"));
        assert_eq!(parsed.kind().to_string(), type_name, "kind for {line:?}");
        assert_eq!(parsed.chars(), line, "canonical text for {line:?}");
        // the rendered line re-parses and re-renders stably
        let mut again = ParseContext::default();
        let reread = Record::parse(parsed.chars().as_str(), &mut again)
            .unwrap_or_else(|| panic!("no re-record for {line:?}"));
        assert_eq!(reread.chars(), parsed.chars(), "stable text for {line:?}");
    }
}

/// Invariant: v5 USER records round-trip under v5, and records without a
/// v5 reader degrade to plain USER records carrying the line remainder
/// (ported from the retired test/pdb_records.cpp).
#[test]
fn pdbrun5_user_records_round_trip() {
    let write_context = WriteContext { pdbrun_version: 5 };
    for (type_name, line) in user_fixtures::V5 {
        let mut context = ParseContext {
            pdbrun_version: 5,
            ..Default::default()
        };
        let parsed =
            Record::parse(line, &mut context).unwrap_or_else(|| panic!("no record for {line:?}"));
        assert_eq!(parsed.kind().to_string(), type_name, "kind for {line:?}");
        assert_eq!(
            parsed.chars_with_context(&write_context),
            line,
            "canonical text for {line:?}"
        );
        // the rendered line re-parses and re-renders stably under v5
        let mut again = ParseContext {
            pdbrun_version: 5,
            ..Default::default()
        };
        let reread = Record::parse(
            parsed.chars_with_context(&write_context).as_str(),
            &mut again,
        )
        .unwrap_or_else(|| panic!("no re-record for {line:?}"));
        assert_eq!(
            reread.chars_with_context(&write_context),
            parsed.chars_with_context(&write_context),
            "stable text for {line:?}"
        );
    }
}

/// Invariant: USER MARKNAME formats as an empty string under v5 output
/// (the count-zero suppression; ported from the retired
/// test/pdb_records.cpp).
#[test]
fn v5_formatting_suppresses_records_the_v5_writer_cannot_emit() {
    let mut record = Record::new(RecordType::UserMarkname);
    if let RecordPayload::UserMarkname(m) = record.payload_mut() {
        m.markname = "MARK1".to_string();
    }
    let context = WriteContext { pdbrun_version: 5 };
    assert_eq!(record.chars_with_context(&context), "");
    // and MARK under v6 keeps its text
    let mut mark = Record::new(RecordType::UserMark);
    if let RecordPayload::UserMarkname(m) = mark.payload_mut() {
        m.markname = "MARK1".to_string();
    }
    assert_eq!(mark.chars(), "USER  MARK MARK1");
}

/// Invariant (pinned legacy quirk): the v5 reader captures the quotes into
/// the label text and the v5 writer wraps the text in quotes again, so
/// each parse/format cycle adds one pair of quotes; no stable form exists
/// (ported from the retired test/pdb_records.cpp).
#[test]
fn v5_gfx_label_quoting_degenerates_across_cycles() {
    let mut context = ParseContext {
        pdbrun_version: 5,
        ..Default::default()
    };
    let label = Record::parse(
        "USER  GFX LABEL     1.000     2.000     3.000 \"LABEL TEXT\"",
        &mut context,
    )
    .expect("parses");
    assert_eq!(label.kind(), RecordType::UserGfxLabel);
    let l = payload_of!(label, UserGfxLabel);
    assert_eq!(l.xyz.expect("xyz set")[0], 1.0);
    assert_eq!(l.text, "\"LABEL TEXT\"");
    let write_context = WriteContext { pdbrun_version: 5 };
    assert_eq!(
        label.chars_with_context(&write_context),
        "USER  GFX LABEL     1.000     2.000     3.000 \"\"LABEL TEXT\"\""
    );
}

/// Invariant: the four v5 libc sscanf paths whose %s conversions had no
/// width (USER CNAME/COLOR/GFX COLOR name/spec and USER GFX FONT name)
/// read at most destination-size-minus-one characters, so a long token
/// cannot run past the record; the numeric conversions that follow no
/// longer match, and their members keep their defaults (ported from the
/// retired test/pdb_records.cpp).
#[test]
fn v5_libc_string_reads_are_bounded_to_their_destinations() {
    let token = "A".repeat(200);
    let cases: [(&str, &str, usize); 4] = [
        ("USER_CNAME", &format!("USER  CNAME {token}"), 38),
        ("USER_COLOR", &format!("USER  COLOR {token}"), 38),
        ("USER_GFX_COLOR", &format!("USER  GFX COLOR {token}"), 38),
        ("USER_GFX_FONT", &format!("USER  GFX FONT {token}"), 53),
    ];
    for (type_name, line, bound) in cases {
        let mut context = ParseContext {
            pdbrun_version: 5,
            ..Default::default()
        };
        let parsed = Record::parse(line, &mut context).expect("parses");
        assert_eq!(parsed.kind().to_string(), type_name, "kind for {type_name}");
        match parsed.payload() {
            RecordPayload::UserCName(c) => {
                assert_eq!(c.name.len(), bound);
                assert_eq!(c.rgb, [0.0; 3]); // the numeric keeps its default
            }
            RecordPayload::UserColor(c) => {
                assert_eq!(c.spec.len(), bound);
                assert_eq!(c.rgb, [0.0; 3]);
            }
            RecordPayload::UserGfxFont(f) => {
                assert_eq!(f.name.len(), bound);
                assert_eq!(f.size, 0);
            }
            _ => panic!("unexpected payload for {type_name}"),
        }
    }
}

/// Invariant: parsing USER PDBRUN updates the caller-owned context, so the
/// records after it parse and render under the declared version, and the
/// state never leaks between contexts (the C++ ParseContext contract).
#[test]
fn pdbrun_version_state_is_caller_owned() {
    let mut context = ParseContext::default();
    let parsed = Record::parse("USER  PDBRUN  5", &mut context).expect("parses");
    assert_eq!(parsed.kind(), RecordType::UserPdbrun);
    assert_eq!(payload_of!(parsed, UserPdbrun).version, 5);
    assert_eq!(context.pdbrun_version, 5); // the context followed
    // a v5 line now classifies and renders under v5 (explicit output
    // context)
    let focus = Record::parse("USER  FOCUS     1.500", &mut context).expect("parses");
    assert_eq!(focus.kind(), RecordType::UserFocus);
    assert_eq!(
        focus.chars_with_context(&WriteContext { pdbrun_version: 5 }),
        "USER  FOCUS     1.500"
    );
    // a fresh context stays at v6
    let mut fresh = ParseContext::default();
    let focus6 = Record::parse("USER  FOCUS     1.500", &mut fresh).expect("parses");
    assert_eq!(focus6.chars(), "USER  FOCUS      1.500");
}

/// Invariant: the shared record fixture corpus (`test/data/
/// record_fixtures.pdb` — the same file the modern C++ suite and the
/// legacy-vs-modern parity harness consume) round-trips line by line:
/// every line parses, renders back to itself under the file's implied
/// PDBRUN output version, and re-parses stably. The corpus carries its
/// own PDBRUN switches as USER PDBRUN lines, exactly as production files
/// do.
#[test]
fn shared_fixture_corpus_round_trips() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../test/data/record_fixtures.pdb"
    );
    let data = std::fs::read_to_string(path).expect("corpus readable");
    let mut context = ParseContext::default();
    for line in data.lines() {
        let parsed =
            Record::parse(line, &mut context).unwrap_or_else(|| panic!("no record for {line:?}"));
        let write_context = WriteContext {
            pdbrun_version: context.pdbrun_version,
        };
        assert_eq!(
            parsed.chars_with_context(&write_context),
            line,
            "canonical text for {line:?}"
        );
        // the rendered line re-parses and re-renders stably
        let mut again = ParseContext {
            pdbrun_version: context.pdbrun_version,
            ..Default::default()
        };
        let reread = Record::parse(
            parsed.chars_with_context(&write_context).as_str(),
            &mut again,
        )
        .unwrap_or_else(|| panic!("no re-record for {line:?}"));
        assert_eq!(
            reread.chars_with_context(&write_context),
            line,
            "stable text for {line:?}"
        );
    }
}
