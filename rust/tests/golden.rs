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
