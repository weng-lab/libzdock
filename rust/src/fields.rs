// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! The shared fixed-format number grammar and the fixed-width field
//! emitters, ported from `src/record/Columns.cpp` (`scanFixed`, the
//! `parseFixed*` functions, and the `ColumnWriter` renderers).

use std::borrow::Cow;

/// The largest total digit count the fixed-format parser accepts in a Real
/// column. Every layout table keeps its Real fields within this bound: the
/// exact decimal `D / 10^m` with `D < 10^10` and `m <= 10` is exactly
/// representable, so one correctly-rounded division by a static power of
/// ten reproduces `strtod` bit-for-bit. A table claiming a wider Real field
/// is a table-definition error, not a runtime case.
pub const MAX_REAL_DIGITS: usize = 10;

/// The largest total digit count the fixed-format parser accepts in an Int
/// column; `D < 10^18` always fits a 64-bit accumulator.
pub const MAX_INT_DIGITS: usize = 18;

/// Exact powers of ten for Real conversion: the layouts are width-only, so
/// the scale comes from the field itself, exactly as legacy `strtod` saw it.
pub(crate) const POW10: [f64; MAX_REAL_DIGITS + 1] =
    [1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10];

/// The C `isspace` set in the "C" locale (`' '`, `\t`, `\n`, `\v`, `\f`,
/// `\r`); the trailing-blank trims must not deviate from the legacy walks,
/// and Rust's `is_ascii_whitespace` differs by excluding vertical tab.
pub(crate) fn is_cxx_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0B | 0x0C | b'\r')
}

/// Record text is bytes: one byte is one column, whatever its encoding. It
/// is held in `String`s as Latin-1 (byte N is char N), so no byte is lost or
/// widened; [`encode`] is the exact inverse.
pub(crate) fn decode(bytes: &[u8]) -> String {
    bytes.iter().map(|&b| char::from(b)).collect()
}

/// The bytes of a record text. Chars beyond Latin-1, which no decoded line
/// holds, keep their UTF-8 bytes.
pub(crate) fn encode(text: &str) -> Cow<'_, [u8]> {
    if text.is_ascii() {
        return Cow::Borrowed(text.as_bytes());
    }
    let mut out = Vec::with_capacity(text.len());
    for c in text.chars() {
        match u8::try_from(c) {
            Ok(b) => out.push(b),
            Err(_) => out.extend_from_slice(c.encode_utf8(&mut [0; 4]).as_bytes()),
        }
    }
    Cow::Owned(out)
}

/// The supported fixed-format grammar (everything else is rejected, never
/// guessed): optional leading blanks, an optional sign, and a decimal
/// number with at least one digit — digits with an optional point and
/// fraction, or a point followed by digits. Inner blanks, tabs, carriage
/// returns, exponents, inf/nan, and hex are hard mismatches; legacy
/// `strtod`'s acceptance of leading tabs and exponent forms is a
/// deliberate, pinned divergence (fixed-format PDB never contains them).
///
/// On rejection the accumulated prefix value is still returned (legacy
/// `strtol`/`strtod` semantics), so callers observe the same partial
/// value. Digit accumulation wraps exactly like the C++ `std::uint64_t`
/// accumulator, so oversized fields return the same prefix value before
/// the total-digit cap rejects them.
///
/// `keep_point` (Real) allows a trailing point with no fraction digits, as
/// `strtod` does; the Int grammar rejects it. The `ok` flag reports a full
/// match; `digits`, `fraction`, and `negative` carry the accumulated
/// numerator, its scale, and the sign on both full matches and
/// rejections.
pub(crate) fn scan_fixed(field: &[u8], keep_point: bool) -> (u64, i32, bool, bool) {
    let mut i = 0usize;
    let n = field.len();
    while i < n && field[i] == b' ' {
        i += 1;
    }
    let negative = i < n && field[i] == b'-';
    if negative || (i < n && field[i] == b'+') {
        i += 1;
    }

    let mut d: u64 = 0;
    let mut m: i32 = 0;
    let mut total: i32 = 0;
    let mut any_digit = false;
    while i < n && field[i].is_ascii_digit() {
        d = d.wrapping_mul(10).wrapping_add(u64::from(field[i] - b'0'));
        total += 1;
        any_digit = true;
        i += 1;
    }
    if keep_point && i < n && field[i] == b'.' {
        i += 1;
        while i < n && field[i].is_ascii_digit() {
            if total < MAX_INT_DIGITS as i32 {
                // later digits cannot change the value
                d = d.wrapping_mul(10).wrapping_add(u64::from(field[i] - b'0'));
                m += 1;
            }
            total += 1;
            any_digit = true;
            i += 1;
        }
    }
    let ok = if !any_digit || i != n {
        false
    } else {
        let cap = if keep_point {
            MAX_REAL_DIGITS as i32
        } else {
            MAX_INT_DIGITS as i32
        };
        total <= cap
    };
    (d, m, negative, ok)
}

/// The signed value of a scanned Int; the digits may have wrapped.
pub(crate) fn int_value(digits: u64, negative: bool) -> i64 {
    let v = digits as i64;
    if negative { v.wrapping_neg() } else { v }
}

/// The value of a scanned Real. Accepted fields divide once, by an exact
/// power of ten; only a rejected field can have more fraction digits.
pub(crate) fn real_value(digits: u64, fraction: i32, negative: bool) -> f64 {
    let mut v = digits as f64;
    if negative {
        v = -v;
    }
    let mut fraction = fraction as usize;
    while fraction > MAX_REAL_DIGITS {
        v /= POW10[MAX_REAL_DIGITS];
        fraction -= MAX_REAL_DIGITS;
    }
    v / POW10[fraction]
}

/// Parses one Int column with the shared fixed-format grammar; returns the
/// value (the stored prefix on rejection) and whether the whole field
/// matched.
#[must_use]
pub fn parse_fixed_int(field: &[u8]) -> (i64, bool) {
    let (d, _m, negative, ok) = scan_fixed(field, false);
    (int_value(d, negative), ok)
}

/// Parses one Real column with the shared fixed-format grammar; returns
/// the value (the stored prefix on rejection) and whether the whole field
/// matched.
#[must_use]
pub fn parse_fixed_real(field: &[u8]) -> (f64, bool) {
    let (d, m, negative, ok) = scan_fixed(field, true);
    (real_value(d, m, negative), ok)
}

/// The pinned integer emitter: right or left justification within the
/// fixed width, `' '` or `'0'` fill (zero fill moves the sign to the field
/// start), `%D` zero-as-blank, and `'*'` overflow markers filling the
/// field. `window` is the field's exact slice of the record line, which
/// must already be pre-filled (the record buffer is blank-filled by the
/// caller).
pub(crate) fn render_int(
    value: i64,
    window: &mut [u8],
    left_justify: bool,
    fill: u8,
    zero_as_blank: bool,
) {
    let width_total = window.len() as i32;
    let mut width = width_total;
    let zero = if zero_as_blank { b' ' } else { b'0' };
    let negative = value < 0;
    let magnitude: u64 = if negative {
        0u64.wrapping_sub(value as u64)
    } else {
        value as u64
    };

    if negative {
        width -= 1; // the sign shares the field, as in the legacy emitter
    }
    let mut digits = [0u8; 24];
    let mut n = 0usize;
    let mut v = magnitude;
    if v != 0 {
        loop {
            digits[n] = b'0' + (v % 10) as u8;
            n += 1;
            v /= 10;
            if v == 0 {
                break;
            }
        }
    } else {
        digits[0] = zero;
        n = 1;
    }
    let ndigits = n;
    if n as i32 > width {
        window.fill(b'*');
        return;
    }

    let mut cursor = 0usize;
    if negative && fill == b'0' {
        window[cursor] = b'-';
        cursor += 1;
    }
    if !left_justify {
        for _ in 0..(width - ndigits as i32) {
            window[cursor] = fill;
            cursor += 1;
        }
    }
    if negative && fill == b' ' {
        window[cursor] = b'-';
        cursor += 1;
    }
    while n > 0 {
        n -= 1;
        window[cursor] = digits[n];
        cursor += 1;
    }
    if left_justify {
        for _ in 0..(width - ndigits as i32) {
            window[cursor] = fill;
            cursor += 1;
        }
    }
    debug_assert_eq!(cursor, width_total as usize);
}

/// The pinned fixed-point emitter, reproducing the legacy rounding
/// ((value + 0.5) truncated at the scaled integer), the `'*'`, and the
/// sign placement conventions of the legacy `%<w>.<p>f` writer exactly.
/// NaN, infinity, and values past the exact integer range of a double have
/// no fixed-point text and render as `'*'`.
pub(crate) fn render_real(
    value: f64,
    window: &mut [u8],
    places: usize,
    left_justify: bool,
    fill: u8,
) {
    let width = window.len();
    let mut value = value;
    let negative = value < 0.0;
    if negative {
        value = -value;
    }
    for _ in 0..places {
        value *= 10.0;
    }
    let needed = places + if places == 0 { 1 } else { 2 };
    if value.is_nan() || value >= 1e15 || needed > width {
        window.fill(b'*');
        return;
    }
    let mut intval = (value + 0.5) as i64;

    let mut place: isize = width as isize - 1;
    for _ in 0..places {
        window[place as usize] = b'0' + (intval % 10) as u8;
        intval /= 10;
        place -= 1;
    }
    if places > 0 {
        window[place as usize] = b'.';
        place -= 1;
    }
    if intval == 0 {
        window[place as usize] = b'0';
        place -= 1;
    }
    while place >= 0 {
        if intval == 0 {
            break;
        }
        window[place as usize] = b'0' + (intval % 10) as u8;
        intval /= 10;
        place -= 1;
    }
    if intval != 0 {
        window.fill(b'*');
        return;
    }
    if place < 0 && negative {
        window.fill(b'*');
        return;
    }

    if left_justify {
        let mut from = (place + 1) as usize;
        let mut to = usize::from(negative);
        while from < width {
            window[to] = window[from];
            from += 1;
            to += 1;
        }
        while to < width {
            window[to] = fill;
            to += 1;
        }
        if negative {
            window[0] = b'-';
        }
    } else {
        let mut to = place;
        while to >= 0 {
            window[to as usize] = fill;
            to -= 1;
        }
        if negative {
            if fill == b' ' {
                window[place as usize] = b'-';
            } else {
                window[0] = b'-';
            }
        }
    }
}

/// The pinned string emitter: an optional precision truncates, an overlong
/// value overflows to `'*'`, otherwise the value is justified in the field
/// with the fill character.
pub(crate) fn render_string(
    s: &[u8],
    window: &mut [u8],
    left_justify: bool,
    fill: u8,
    precision: i8,
) {
    let width = window.len();
    let mut len = s.len();
    if precision >= 0 && len > precision as usize {
        len = precision as usize;
    }
    if len > width {
        window.fill(b'*');
        return;
    }

    let mut cursor = 0usize;
    if !left_justify {
        while width - cursor > len {
            window[cursor] = fill;
            cursor += 1;
        }
    }
    window[cursor..cursor + len].copy_from_slice(&s[..len]);
    cursor += len;
    if left_justify {
        while cursor < width {
            window[cursor] = fill;
            cursor += 1;
        }
    }
}

/// The pinned single-character emitter: NUL renders as a blank, and the
/// fill convention leaves exactly one cell to the fill on the right-
/// justified side — the left-justified form leaves the *last* cell
/// untouched (the record buffer's pre-fill shows through), exactly as the
/// legacy emitter did.
pub(crate) fn render_char(c: u8, window: &mut [u8], left_justify: bool, fill: u8) {
    let c = if c == 0 { b' ' } else { c };
    let width = window.len();
    let mut cursor = 0usize;
    if left_justify {
        window[cursor] = c;
        cursor += 1;
    }
    while width - cursor > 1 {
        window[cursor] = fill;
        cursor += 1;
    }
    if !left_justify {
        window[cursor] = c;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    type IntCase = (i64, usize, bool, u8, bool, &'static [u8]);
    type RealCase = (f64, usize, usize, bool, u8, &'static [u8]);
    type StrCase = (&'static [u8], usize, bool, u8, i8, &'static [u8]);

    /// Invariant: the Int grammar accepts only optional blanks, an optional
    /// sign, and digits; on rejection the parsed prefix value is still
    /// returned, exactly as the legacy `strtol` path stored it.
    #[test]
    fn int_grammar_accepts_only_the_pinned_forms() {
        const CASES: [(&[u8], i64, bool); 16] = [
            (b"123", 123, true),
            (b"  42", 42, true),
            (b"-7", -7, true),
            (b"+7", 7, true),
            (b"007", 7, true),
            (b"0", 0, true),
            (b"-0", 0, true),
            (b"", 0, false),
            (b"   ", 0, false),
            (b"-", 0, false),
            (b"+", 0, false),
            (b"1a", 1, false),
            (b"12 ", 12, false),
            (b"1.5", 1, false),
            (b"-12x", -12, false),
            (b"1e5", 1, false),
        ];
        for (field, value, ok) in CASES {
            let (parsed, matched) = parse_fixed_int(field);
            assert_eq!(parsed, value, "value for {field:?}");
            assert_eq!(matched, ok, "match for {field:?}");
        }
    }

    /// Invariant: the Int digit cap is 18; longer digit runs store their
    /// wrapped prefix value (like the C++ uint64 accumulator) and are
    /// rejected by the cap.
    #[test]
    fn int_digit_cap_rejects_oversized_fields() {
        let (value, ok) = parse_fixed_int(b"999999999999999999"); // 18 nines
        assert!(ok);
        assert_eq!(value, 999_999_999_999_999_999);

        let (_, ok) = parse_fixed_int(b"9999999999999999999"); // 19 nines
        assert!(!ok);
    }

    /// Invariant: the Real grammar accepts `-.15` (no leading digit), a
    /// trailing point, and produces negative zero for `-0.00`; everything
    /// else — lone point, exponent, inner blanks — is rejected with the
    /// prefix value stored.
    #[test]
    fn real_grammar_accepts_only_the_pinned_forms() {
        let (v, ok) = parse_fixed_real(b"1.5");
        assert!(ok);
        assert_eq!(v, 1.5);

        let (v, ok) = parse_fixed_real(b"3.");
        assert!(ok);
        assert_eq!(v, 3.0);

        let (v, ok) = parse_fixed_real(b".5");
        assert!(ok);
        assert_eq!(v, 0.5);

        let (v, ok) = parse_fixed_real(b"-.15");
        assert!(ok);
        assert_eq!(v, -0.15);

        let (v, ok) = parse_fixed_real(b"-0.00");
        assert!(ok);
        assert!(v == 0.0 && v.is_sign_negative(), "negative zero expected");

        let (v, ok) = parse_fixed_real(b"-0");
        assert!(ok);
        assert!(v.is_sign_negative(), "-0 must keep its sign");

        const REJECTED: [&[u8]; 9] = [
            b"",
            b".",
            b"-",
            b"1e5",
            b"nan",
            b"inf",
            b"1 2",
            b"12.34.56",
            b"12 ",
        ];
        for field in REJECTED {
            let (_, ok) = parse_fixed_real(field);
            assert!(!ok, "expected rejection for {field:?}");
        }
    }

    /// Invariant: the Real digit cap is 10 total digits; the accepted
    /// maximum is exactly representable and converts bit-for-bit like the
    /// legacy strtod path.
    #[test]
    fn real_digit_cap_and_exactness() {
        let (v, ok) = parse_fixed_real(b"9999999999"); // 10 digits
        assert!(ok);
        assert_eq!(v, 9_999_999_999.0);

        let (_, ok) = parse_fixed_real(b"12345678901"); // 11 digits
        assert!(!ok);

        // exactness: one division by an exact power of ten reproduces the
        // same bits as the literal
        for (field, literal) in [
            (b"0.1".as_slice(), 0.1f64),
            (b"123.456".as_slice(), 123.456f64),
            (b"-0.15".as_slice(), -0.15f64),
        ] {
            let (v, ok) = parse_fixed_real(field);
            assert!(ok);
            assert_eq!(v.to_bits(), literal.to_bits(), "bits for {field:?}");
        }
    }

    /// Invariant: `is_cxx_space` matches the C `isspace` set exactly —
    /// including vertical tab, which Rust's `is_ascii_whitespace` excludes.
    #[test]
    fn cxx_space_matches_the_c_isspace_set() {
        for b in 0u8..=127 {
            let expected = matches!(b, b' ' | b'\t' | b'\n' | 0x0B | 0x0C | b'\r');
            assert_eq!(is_cxx_space(b), expected, "byte {b:#04x}");
        }
    }

    /// Invariant: the integer emitter reproduces the legacy justification,
    /// sign placement, `%D` zero-as-blank, and `'*'` overflow exactly.
    #[test]
    fn render_int_matches_the_legacy_emitter() {
        let cases: [IntCase; 12] = [
            // (value, width, left_justify, fill, zero_as_blank, expected)
            (42, 5, false, b' ', false, b"   42"),
            (-42, 5, false, b' ', false, b"  -42"),
            (0, 5, false, b' ', false, b"    0"),
            (0, 5, false, b' ', true, b"     "),
            (42, 5, true, b' ', false, b"42   "),
            (-42, 5, true, b' ', false, b"-42  "),
            (42, 5, false, b'0', false, b"00042"),
            (-42, 5, false, b'0', false, b"-0042"),
            (-42, 5, true, b'0', false, b"-4200"),
            (123456, 5, false, b' ', false, b"*****"),
            (-123456, 5, false, b' ', false, b"*****"),
            (
                999_999_999_999_999_999,
                18,
                false,
                b' ',
                false,
                b"999999999999999999",
            ),
        ];
        for (value, width, left_justify, fill, zero_as_blank, expected) in cases {
            let mut window = vec![b'.'; width];
            render_int(value, &mut window, left_justify, fill, zero_as_blank);
            assert_eq!(window.as_slice(), expected, "rendering {value}");
        }
    }

    /// Invariant: the fixed-point emitter reproduces the legacy
    /// (value + 0.5) truncation rounding, sign placement, and `'*'`
    /// overflow — including the rounded-up 0.125 case that a
    /// correctly-rounded printf would render differently.
    #[test]
    fn render_real_matches_the_legacy_emitter() {
        let cases: [RealCase; 12] = [
            // (value, width, places, left_justify, fill, expected)
            (12.34, 8, 2, false, b' ', b"   12.34"),
            (-12.34, 8, 2, false, b' ', b"  -12.34"),
            (0.0, 8, 2, false, b' ', b"    0.00"),
            (12.34, 8, 2, true, b' ', b"12.34   "),
            (-1.5, 8, 2, false, b'0', b"-0001.50"),
            (1.5, 8, 2, false, b'0', b"00001.50"),
            (0.125, 6, 2, false, b' ', b"  0.13"),
            (123456.78, 8, 2, false, b' ', b"********"), // integer overflow
            (0.004, 3, 3, false, b' ', b"***"),          // places too wide
            (-0.004, 6, 3, false, b' ', b"-0.004"),      // sign after the fill
            (-0.004, 5, 3, false, b' ', b"*****"),       // no room: sign would precede
            (-123.45, 5, 2, false, b' ', b"*****"),      // no room for the sign
        ];
        for (value, width, places, left_justify, fill, expected) in cases {
            let mut window = vec![b'.'; width];
            render_real(value, &mut window, places, left_justify, fill);
            assert_eq!(window.as_slice(), expected, "rendering {value}");
        }
    }

    /// Invariant: the string emitter truncates at the precision, overflows
    /// overlong unbounded values to `'*'`, and justifies with the fill.
    #[test]
    fn render_string_matches_the_legacy_emitter() {
        let cases: [StrCase; 6] = [
            (b"ab", 5, false, b' ', -1, b"   ab"),
            (b"ab", 5, true, b' ', -1, b"ab   "),
            (b"ab", 5, false, b'0', -1, b"000ab"),
            (b"abcdef", 5, false, b' ', 2, b"   ab"), // precision truncates
            (b"abcdef", 5, false, b' ', -1, b"*****"), // unbounded overflow
            (b"", 3, false, b' ', -1, b"   "),
        ];
        for (s, width, left_justify, fill, precision, expected) in cases {
            let mut window = vec![b'.'; width];
            render_string(s, &mut window, left_justify, fill, precision);
            assert_eq!(window.as_slice(), expected, "rendering {s:?}");
        }
    }

    /// Invariant: NUL renders as a blank; the right-justified form fills
    /// every cell but the last, and the left-justified form leaves the
    /// last cell untouched (the record buffer's pre-fill shows through) —
    /// the legacy emitter's pinned asymmetry.
    #[test]
    fn render_char_leaves_the_pinned_cell_pattern() {
        let mut window = [b'X'; 3];
        render_char(b'A', &mut window, false, b' ');
        assert_eq!(window.as_slice(), b"  A");

        let mut window = [b'X'; 3];
        render_char(b'A', &mut window, true, b' ');
        assert_eq!(window.as_slice(), b"A X"); // the trailing pre-fill survives

        let mut window = [b'X'; 1];
        render_char(0, &mut window, false, b' ');
        assert_eq!(window.as_slice(), b" ");
    }
}
