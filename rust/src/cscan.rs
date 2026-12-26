// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! The C and C++ library number conversions the ZDOCK reader relies on,
//! reproduced exactly: glibc `sscanf` `%lf` and `%d` (with the whitespace
//! directives between them), libstdc++ `istream >> std::string` and
//! `istream >> double` in the "C" locale, and glibc `printf` `%.Nf`.
//!
//! The C++ reader (`src/zdock/ZDOCK.cpp`) decides a line's kind by how many
//! fields `sscanf` converts, so how far each conversion reads is observable
//! behavior: `0e5` is one number, `1ex` stops before the `x`, `nan(1)` stops
//! at the parenthesis. `tests/differential_zdock.rs` checks every rule here
//! against the C library on mutated input.

/// C `isspace` in the "C" locale.
pub(crate) fn is_c_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// One `sscanf` conversion.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Conv {
    /// `%lf`
    Real,
    /// `%d`
    Int,
}

/// One converted value.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Value {
    Real(f64),
    Int(i32),
}

impl Value {
    pub(crate) fn real(self) -> f64 {
        match self {
            Value::Real(x) => x,
            Value::Int(i) => f64::from(i),
        }
    }

    pub(crate) fn int(self) -> i32 {
        match self {
            Value::Int(i) => i,
            Value::Real(_) => unreachable!("an %lf field read as %d"),
        }
    }
}

/// glibc `sscanf(line.c_str(), fmt, ...)` for a format of `convs` joined by
/// whitespace directives (`"%lf\t%lf\t%d"`): returns the values converted
/// before the first failure, so the length is `sscanf`'s return value (a
/// leading input failure, EOF there, reads as 0: no caller tells them apart).
/// The input ends at the first NUL, as a C string does.
pub(crate) fn sscanf(line: &[u8], convs: &[Conv]) -> Vec<Value> {
    let input = match line.iter().position(|&b| b == 0) {
        Some(end) => &line[..end],
        None => line,
    };
    let mut pos = 0;
    let mut values = Vec::with_capacity(convs.len());
    for conv in convs {
        // the whitespace directive and the conversion both skip whitespace
        while pos < input.len() && is_c_space(input[pos]) {
            pos += 1;
        }
        let value = match conv {
            Conv::Real => scan_real(input, &mut pos).map(Value::Real),
            Conv::Int => scan_int(input, &mut pos).map(Value::Int),
        };
        match value {
            Some(v) => values.push(v),
            None => break,
        }
    }
    values
}

fn lower(b: u8) -> u8 {
    b.to_ascii_lowercase()
}

/// glibc `%lf` at `pos` (whitespace already skipped): collects the characters
/// the scanner accepts, then converts them with `strtod`.
///
/// This is the glibc the C++ library was written and run against (Ubuntu 14.04's
/// 2.19, read the same through 2.40). Later glibc reads some malformed numbers
/// differently, measured on 2.19, 2.39, 2.41, 2.42 and 2.43: 2.41 reads
/// `nan(chars)` (2.19 stops after `nan`) and fails an unclosed `nan(`; 2.42
/// fails an incomplete exponent (2.19 reads `1e`, `1e+`, `0x1p` as 1); 2.43
/// fails a hex prefix and point without a digit (2.19 reads `0x.` as 0). The
/// port keeps 2.19's reading on every glibc (`tests/differential_zdock.rs`
/// checks it against the C++ reader under such a glibc).
fn scan_real(s: &[u8], pos: &mut usize) -> Option<f64> {
    let at = |i: usize| s.get(i).copied();
    let mut i = *pos;
    let mut buf: Vec<u8> = Vec::new();
    let mut c = at(i)?; // end of input: input failure
    let mut got_sign = 0;
    if c == b'-' || c == b'+' {
        buf.push(c);
        got_sign = 1;
        i += 1;
        c = at(i)?; // a sign then the end: conversion failure
    }
    let negative = buf.first() == Some(&b'-');
    let sign = |x: f64| if negative { -x } else { x };

    // "nan", "inf" and "infinity", any case; a partial word fails
    if lower(c) == b'n' {
        if s.len() < i + 3 || !s[i..i + 3].eq_ignore_ascii_case(b"nan") {
            return None;
        }
        *pos = i + 3;
        return Some(sign(f64::NAN));
    }
    if lower(c) == b'i' {
        if s.len() < i + 3 || !s[i..i + 3].eq_ignore_ascii_case(b"inf") {
            return None;
        }
        i += 3;
        if at(i).map(lower) == Some(b'i') {
            if s.len() < i + 5 || !s[i..i + 5].eq_ignore_ascii_case(b"inity") {
                return None;
            }
            i += 5;
        }
        *pos = i;
        return Some(sign(f64::INFINITY));
    }

    let mut hex = false;
    let mut exp_char = b'e';
    let mut got_digit = false;
    let mut got_dot = false;
    let mut got_e = false;
    let mut next = Some(c);
    if c == b'0' {
        buf.push(b'0');
        i += 1;
        next = at(i);
        if next.map(lower) == Some(b'x') {
            buf.push(b'x');
            hex = true;
            exp_char = b'p';
            i += 1;
            next = at(i);
        } else {
            got_digit = true;
        }
    }
    while let Some(c) = next {
        if c.is_ascii_digit() || (!got_e && hex && c.is_ascii_hexdigit()) {
            buf.push(c);
            got_digit = true;
        } else if got_e && buf.last() == Some(&exp_char) && (c == b'-' || c == b'+') {
            buf.push(c);
        } else if got_digit && !got_e && lower(c) == exp_char {
            buf.push(exp_char);
            got_e = true;
            got_dot = true;
        } else if !got_e && !got_dot && c == b'.' {
            buf.push(c);
            got_dot = true;
        } else {
            break;
        }
        i += 1;
        next = at(i);
    }
    if buf.len() == got_sign || (hex && buf.len() == 2 + got_sign) {
        return None;
    }
    *pos = i;
    strtod(&buf)
}

/// glibc `strtod` over a buffer `scan_real` collected (an optional sign, then
/// a decimal or `0x` number, possibly with an incomplete exponent tail that
/// `strtod` leaves unread); `None` when no number converts.
fn strtod(buf: &[u8]) -> Option<f64> {
    let (negative, body) = match buf.first() {
        Some(b'-') => (true, &buf[1..]),
        Some(b'+') => (false, &buf[1..]),
        _ => (false, buf),
    };
    let value = if body.len() >= 2 && body[0] == b'0' && lower(body[1]) == b'x' {
        parse_hex(&body[2..]).unwrap_or(0.0) // no hex digit: strtod reads the "0"
    } else {
        parse_decimal(body)?
    };
    Some(if negative { -value } else { value })
}

/// glibc `strtod` at the start of `s` (no leading whitespace): the value
/// and the bytes it used, or `None` when nothing converts or the value is
/// out of range (`ERANGE`: an overflow, or a nonzero value that underflows
/// to a subnormal or zero), as `std::stod` fails.
pub(crate) fn strtod_prefix(s: &[u8]) -> Option<(f64, usize)> {
    let sign = usize::from(matches!(s.first(), Some(b'+' | b'-')));
    let negative = s.first() == Some(&b'-');
    let body = &s[sign..];
    let starts =
        |word: &[u8]| body.len() >= word.len() && body[..word.len()].eq_ignore_ascii_case(word);
    let signed = |x: f64| if negative { -x } else { x };
    if starts(b"infinity") {
        return Some((signed(f64::INFINITY), sign + 8));
    }
    if starts(b"inf") {
        return Some((signed(f64::INFINITY), sign + 3));
    }
    if starts(b"nan") {
        let mut used = 3;
        if body.get(3) == Some(&b'(') {
            let n = body[4..]
                .iter()
                .take_while(|b| b.is_ascii_alphanumeric() || **b == b'_')
                .count();
            if body.get(4 + n) == Some(&b')') {
                used = 5 + n;
            }
        }
        return Some((signed(f64::NAN), sign + used));
    }
    let (value, used, nonzero) = if starts(b"0x") {
        let digits = &body[2..];
        let int = digits.iter().take_while(|b| b.is_ascii_hexdigit()).count();
        let mut end = int;
        if digits.get(end) == Some(&b'.') {
            end += 1 + digits[end + 1..]
                .iter()
                .take_while(|b| b.is_ascii_hexdigit())
                .count();
        }
        if !digits[..end].iter().any(u8::is_ascii_hexdigit) {
            (0.0, 1, false) // no hex digit: only the "0" converts
        } else {
            let mut used = end;
            if matches!(digits.get(end), Some(b'p' | b'P')) {
                let tail = &digits[end + 1..];
                let es = usize::from(matches!(tail.first(), Some(b'+' | b'-')));
                let n = tail[es..].iter().take_while(|b| b.is_ascii_digit()).count();
                if n > 0 {
                    used = end + 1 + es + n;
                }
            }
            let nonzero = digits[..end].iter().any(|&b| b != b'0' && b != b'.');
            (parse_hex(&digits[..used])?, 2 + used, nonzero)
        }
    } else {
        let int = body.iter().take_while(|b| b.is_ascii_digit()).count();
        let mut end = int;
        if body.get(end) == Some(&b'.') {
            end += 1 + body[end + 1..]
                .iter()
                .take_while(|b| b.is_ascii_digit())
                .count();
        }
        if !body[..end].iter().any(u8::is_ascii_digit) {
            return None;
        }
        let mut used = end;
        if matches!(body.get(end), Some(b'e' | b'E')) {
            let tail = &body[end + 1..];
            let es = usize::from(matches!(tail.first(), Some(b'+' | b'-')));
            let n = tail[es..].iter().take_while(|b| b.is_ascii_digit()).count();
            if n > 0 {
                used = end + 1 + es + n;
            }
        }
        let nonzero = body[..end].iter().any(|b| (b'1'..=b'9').contains(b));
        (parse_decimal(&body[..used])?, used, nonzero)
    };
    let range_error = value.is_infinite() || (nonzero && !value.is_normal());
    (!range_error).then_some((signed(value), sign + used))
}

/// A decimal mantissa with an optional exponent; an exponent with no digits
/// is not part of the number. `None` without a mantissa digit.
fn parse_decimal(body: &[u8]) -> Option<f64> {
    let mut end = body.len();
    if let Some(e) = body.iter().position(|&b| lower(b) == b'e') {
        let tail = &body[e + 1..];
        let digits = tail
            .strip_prefix(b"+")
            .or_else(|| tail.strip_prefix(b"-"))
            .unwrap_or(tail);
        if digits.is_empty() {
            end = e;
        }
    }
    let number = &body[..end];
    let mantissa_end = number
        .iter()
        .position(|&b| lower(b) == b'e')
        .unwrap_or(number.len());
    if !number[..mantissa_end].iter().any(u8::is_ascii_digit) {
        return None;
    }
    // ASCII digits, '.', 'e' and a sign only: valid UTF-8; Rust's parser is
    // correctly rounded like glibc's
    std::str::from_utf8(number).ok()?.parse::<f64>().ok()
}

/// The hex digits of a `0x` number (after the `0x`): `None` without a digit.
/// Correctly rounded (round half to even), as glibc's `strtod` is.
fn parse_hex(body: &[u8]) -> Option<f64> {
    let mut mant: u64 = 0;
    let mut sticky = false;
    let mut exp2: i64 = 0; // value = (mant + sticky) * 2^exp2
    let mut any_digit = false;
    let mut seen_dot = false;
    let mut i = 0;
    while i < body.len() {
        let b = body[i];
        if b == b'.' && !seen_dot {
            seen_dot = true;
        } else if let Some(d) = (b as char).to_digit(16) {
            any_digit = true;
            if mant >> 60 == 0 {
                mant = (mant << 4) | u64::from(d);
                if seen_dot {
                    exp2 -= 4;
                }
            } else {
                sticky |= d != 0;
                if !seen_dot {
                    exp2 += 4;
                }
            }
        } else {
            break;
        }
        i += 1;
    }
    if !any_digit {
        return None;
    }
    // a binary exponent, used only when it has digits
    if i < body.len() && lower(body[i]) == b'p' {
        let tail = &body[i + 1..];
        let (neg, digits) = match tail.first() {
            Some(b'-') => (true, &tail[1..]),
            Some(b'+') => (false, &tail[1..]),
            _ => (false, tail),
        };
        let n = digits.iter().take_while(|b| b.is_ascii_digit()).count();
        if n > 0 {
            let mut e: i64 = 0;
            for &d in &digits[..n] {
                e = (e * 10 + i64::from(d - b'0')).min(1 << 40);
            }
            exp2 += if neg { -e } else { e };
        }
    }
    if mant == 0 {
        return Some(0.0);
    }
    Some(compose(mant, sticky, exp2))
}

/// `(mant + sticky) * 2^exp2` rounded to the nearest double, ties to even.
fn compose(mant: u64, sticky: bool, exp2: i64) -> f64 {
    let lz = i64::from(mant.leading_zeros());
    let m = mant << lz;
    let e = exp2 - lz; // value = m * 2^e, m in [2^63, 2^64)
    let top = e + 63; // the unbiased exponent of the leading bit
    if top > 1023 {
        return f64::INFINITY;
    }
    let drop: i64 = if top >= -1022 { 11 } else { 11 + (-1022 - top) };
    let (kept, round_up) = if drop > 64 {
        (0u64, false)
    } else if drop == 64 {
        let half = 1u64 << 63;
        (0u64, m > half || (m == half && sticky))
    } else {
        let kept = m >> drop;
        let rem = m & ((1u64 << drop) - 1);
        let half = 1u64 << (drop - 1);
        (
            kept,
            rem > half || (rem == half && (sticky || kept & 1 == 1)),
        )
    };
    let mut kept = kept + u64::from(round_up);
    if top >= -1022 {
        let mut top = top;
        if kept == 1 << 53 {
            kept >>= 1;
            top += 1;
        }
        if top > 1023 {
            return f64::INFINITY;
        }
        let biased = u64::try_from(top + 1023).unwrap_or(0);
        f64::from_bits((biased << 52) | (kept & ((1 << 52) - 1)))
    } else {
        f64::from_bits(kept) // a subnormal; 2^52 rounds into the least normal
    }
}

/// glibc `%d` at `pos` (whitespace already skipped): a sign and decimal
/// digits, converted by `strtol` (saturating at the `long` range) and stored
/// into an `int` by truncation.
fn scan_int(s: &[u8], pos: &mut usize) -> Option<i32> {
    let mut i = *pos;
    if i >= s.len() {
        return None;
    }
    let negative = s[i] == b'-';
    if s[i] == b'-' || s[i] == b'+' {
        i += 1;
    }
    let start = i;
    let mut value: i128 = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        value = (value * 10 + i128::from(s[i] - b'0')).min(i128::from(u64::MAX));
        i += 1;
    }
    if i == start {
        return None;
    }
    *pos = i;
    let value = if negative { -value } else { value };
    let long = value.clamp(i128::from(i64::MIN), i128::from(i64::MAX)) as i64;
    #[allow(clippy::cast_possible_truncation)]
    Some(long as i32) // C stores the long into an int: the low 32 bits
}

/// libstdc++ `istream >> std::string`: skips whitespace, reads up to the next.
pub(crate) fn stream_token<'a>(s: &'a [u8], pos: &mut usize) -> Option<&'a [u8]> {
    while *pos < s.len() && is_c_space(s[*pos]) {
        *pos += 1;
    }
    let start = *pos;
    while *pos < s.len() && !is_c_space(s[*pos]) {
        *pos += 1;
    }
    (*pos > start).then(|| &s[start..*pos])
}

/// libstdc++ `istream >> double` in the "C" locale: skips whitespace, collects
/// a sign, digits, one point and an exponent, and fails unless `strtod`
/// converts all of them to a finite value.
pub(crate) fn stream_double(s: &[u8], pos: &mut usize) -> Option<f64> {
    while *pos < s.len() && is_c_space(s[*pos]) {
        *pos += 1;
    }
    let mut i = *pos;
    let mut xtrc: Vec<u8> = Vec::new();
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        xtrc.push(s[i]);
        i += 1;
    }
    let mut found_mantissa = false;
    while i < s.len() && s[i] == b'0' {
        if !found_mantissa {
            xtrc.push(b'0');
        }
        found_mantissa = true;
        i += 1;
    }
    let mut found_dec = false;
    let mut found_sci = false;
    while i < s.len() {
        let c = s[i];
        if c.is_ascii_digit() {
            xtrc.push(c);
            found_mantissa = true;
        } else if c == b'.' && !found_dec && !found_sci {
            xtrc.push(c);
            found_dec = true;
        } else if (c == b'e' || c == b'E') && !found_sci && found_mantissa {
            xtrc.push(b'e');
            found_sci = true;
            i += 1;
            if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
                xtrc.push(s[i]);
            } else {
                continue;
            }
        } else {
            break;
        }
        i += 1;
    }
    *pos = i;
    // strtod must take the whole text; an incomplete exponent fails here
    let exponent_ok = match xtrc.iter().position(|&b| b == b'e') {
        Some(e) => xtrc[e + 1..].iter().any(u8::is_ascii_digit),
        None => true,
    };
    if !exponent_ok {
        return None;
    }
    let value = parse_decimal(&xtrc)?;
    value.is_finite().then_some(value)
}

/// glibc `printf("%.Nf", x)`: correctly rounded fixed notation, with `nan`,
/// `-nan`, `inf` and `-inf` for the non-finite values.
pub(crate) fn fixed(x: f64, precision: usize) -> String {
    if x.is_nan() {
        return if x.is_sign_negative() { "-nan" } else { "nan" }.into();
    }
    if x.is_infinite() {
        return if x < 0.0 { "-inf" } else { "inf" }.into();
    }
    format!("{x:.precision$}")
}

/// `ostream << double` with the default flags (`%g` at `precision`
/// significant digits): fixed or scientific by the exponent, trailing zeros
/// dropped.
pub(crate) fn general(x: f64, precision: usize) -> String {
    if !x.is_finite() {
        return fixed(x, 0);
    }
    if x == 0.0 {
        return if x.is_sign_negative() { "-0" } else { "0" }.into();
    }
    let p = precision.max(1);
    let sci = format!("{x:.prec$e}", prec = p - 1); // correctly rounded
    let (mantissa, exponent) = sci.split_once('e').unwrap_or((&sci, "0"));
    let exponent: i64 = exponent.parse().unwrap_or(0);
    let trim = |s: &str| {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_owned()
        } else {
            s.to_owned()
        }
    };
    #[allow(clippy::cast_possible_wrap)]
    if exponent < -4 || exponent >= p as i64 {
        let sign = if exponent < 0 { '-' } else { '+' };
        format!("{}e{sign}{:02}", trim(mantissa), exponent.abs())
    } else {
        #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
        let decimals = (p as i64 - 1 - exponent) as usize;
        trim(&format!("{x:.decimals$}"))
    }
}

/// `snprintf` into the C++ writer's `char s[256]`: at most 255 bytes.
pub(crate) fn bounded(mut text: String) -> String {
    text.truncate(255); // ASCII only: every byte is a boundary
    text
}

#[cfg(test)]
mod tests {
    use super::*;

    fn count(line: &str, convs: &[Conv]) -> usize {
        sscanf(line.as_bytes(), convs).len()
    }

    /// Invariant: the conversions read exactly as far as glibc 2.19 does (the
    /// C++ reader's glibc), so the field count that classifies a ZDOCK line
    /// matches it (cases from a probe of glibc 2.19, identical on 2.39; the
    /// comments give what glibc 2.43 reads instead).
    #[test]
    fn sscanf_field_counts_match_glibc() {
        let rd = [Conv::Real, Conv::Int];
        for (line, n) in [
            ("0e5\t3", 2),
            ("1e\t3", 2),  // 2.43: 0 (from 2.42 an incomplete exponent fails)
            ("1ex 3", 1),  // 2.43: 0
            ("1e+ 3", 2),  // 2.43: 0
            ("1E-x 3", 1), // 2.43: 0
            ("1e+5 3", 2),
            ("0x 3", 0),
            ("0x. 3", 2),   // 2.43: 0 (from 2.43 a hex number needs a digit)
            ("0x.p1 3", 1), // 2.43: 0
            ("0x1p 3", 2),  // 2.43: 0
            ("0x1.p 3", 2), // 2.43: 0
            ("0x1p-2x 3", 1),
            ("0x.8p1 3", 2),
            ("00x1 3", 1),
            ("1e5e 3", 1),
            ("-nan 3", 2),
            ("nan(1) 3", 1),   // 2.43: 2 (from 2.41 the parenthesis is read)
            ("nan(a_b) 3", 1), // 2.43: 2
            ("nan( 3", 1),     // 2.43: 0
            ("nanx 3", 1),
            ("infx 3", 1),
            ("infin 3", 0),
            ("infinity 3", 2),
            ("- 3", 0),
            ("+.5 3", 2),
            (". 3", 0),
            ("1.5.3 3", 1),
            ("", 0),
        ] {
            assert_eq!(count(line, &rd), n, "{line:?}");
        }
        let v = sscanf(b"+.5 -99999999999999999999", &rd);
        assert_eq!(v[0].real(), 0.5);
        // strtol saturates at LONG_MIN, then the int takes its low 32 bits
        assert_eq!(v[1].int(), 0);
        let v = sscanf(b"0 99999999999", &rd);
        assert_eq!(v[1].int(), 99_999_999_999_i64 as i32);
    }

    /// Invariant: hex numbers round to nearest, ties to even, including in
    /// the subnormal range and at the overflow boundary.
    #[test]
    fn hex_floats_round_like_strtod() {
        let real = |s: &str| sscanf(s.as_bytes(), &[Conv::Real])[0].real();
        assert_eq!(real("0x1.8p1"), 3.0);
        assert_eq!(real("0x.8"), 0.5);
        assert_eq!(real("0x1.00000000000008p0"), 1.0); // a tie: stays even
        assert_eq!(real("0x1.00000000000018p0"), 1.0 + 2.0 * f64::EPSILON);
        assert_eq!(real("0x1.000000000000080001p0"), 1.0 + f64::EPSILON);
        assert_eq!(real("0x1p-1074"), f64::from_bits(1));
        assert_eq!(real("0x1p-1075"), 0.0); // a tie with zero: even
        assert_eq!(real("0x1.1p-1075"), f64::from_bits(1));
        assert_eq!(real("0x1.fffffffffffff8p1023"), f64::INFINITY);
        assert_eq!(real("0x1.fffffffffffffp1023"), f64::MAX);
    }

    /// Invariant: stream extraction reads like libstdc++ (cases from a probe
    /// of GCC 15): an incomplete exponent or an overflow fails the stream,
    /// leading zeros count as a mantissa, and a second point starts the
    /// next number.
    #[test]
    fn stream_doubles_match_libstdcxx() {
        let three = |s: &str| {
            let mut pos = 0;
            let b = s.as_bytes();
            stream_token(b, &mut pos)?;
            Some([
                stream_double(b, &mut pos)?,
                stream_double(b, &mut pos)?,
                stream_double(b, &mut pos)?,
            ])
        };
        assert_eq!(three("f 0e5 3 4"), Some([0.0, 3.0, 4.0]));
        assert_eq!(three("f 1e 3 4"), None);
        assert_eq!(three("f 1.5.3 4"), Some([1.5, 0.3, 4.0]));
        assert_eq!(three("f 1e999 3 4"), None);
        assert_eq!(three("f 1e-999 3 4"), Some([0.0, 3.0, 4.0]));
        assert_eq!(three("f +5 3 4"), Some([5.0, 3.0, 4.0]));
        assert_eq!(three("f 0x1 3 4"), None);
        assert_eq!(three("f inf 3 4"), None);
        assert_eq!(three("f .e1 3 4"), None);
        assert_eq!(three("f 0.e1 3 4"), Some([0.0, 3.0, 4.0]));
        assert_eq!(three("f"), None);
    }

    /// Invariant: fixed notation matches glibc for signs, rounding and the
    /// non-finite values.
    #[test]
    fn fixed_matches_printf() {
        assert_eq!(fixed(-0.0, 3), "-0.000");
        assert_eq!(fixed(2.5, 0), "2");
        assert_eq!(fixed(0.125, 2), "0.12");
        assert_eq!(fixed(-f64::NAN, 1), "-nan");
        assert_eq!(fixed(f64::NEG_INFINITY, 6), "-inf");
        assert_eq!(bounded("x".repeat(300)).len(), 255);
        assert_eq!(general(7.3, 6), "7.3");
        assert_eq!(general(1234567.0, 6), "1.23457e+06");
        assert_eq!(general(0.0001, 6), "0.0001");
        assert_eq!(general(0.00001234, 6), "1.234e-05");
        assert_eq!(general(999999.5, 6), "1e+06");
        assert_eq!(general(100.0, 6), "100");
    }
}
