// Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
// SPDX-License-Identifier: BSD-2-Clause

//! The pinned input-line semantics, carried over from the retired upstream
//! reader: read one record line through a 4x81-character getline buffer,
//! strip exactly one trailing CR, and fail the read for lines that do not
//! fit (production read loops stop at that point).

use crate::fields::decode;
use std::io::BufRead;

/// The getline capacity: the retired upstream reader read into a
/// 4x81-character buffer, so a line may hold at most 323 characters plus
/// the terminator.
const GETLINE_CAPACITY: usize = 4 * 81;

/// Reads one record line into `line` as Latin-1 (one char per byte, so the
/// columns hold whatever the file's encoding); returns false when the stream failed
/// or the line does not fit the buffer. A failed read leaves the caller's
/// loop to stop, as the C++ stream failure does.
pub fn read_record_line<R: BufRead>(input: &mut R, line: &mut String) -> bool {
    line.clear();
    let mut buf: Vec<u8> = Vec::new();
    match input.read_until(b'\n', &mut buf) {
        Ok(0) => return false, // no characters extracted: the stream failed
        Ok(_) => {}
        Err(_) => return false,
    }
    if buf.last() == Some(&b'\n') {
        buf.pop();
    }
    if buf.len() > GETLINE_CAPACITY - 1 {
        return false; // the line does not fit the 4x81 buffer: the read fails
    }
    // the C++ reader takes the buffer as a C string: a NUL ends the line
    if let Some(end) = buf.iter().position(|&b| b == 0) {
        buf.truncate(end);
    }
    // strip exactly one trailing CR (the pinned CRLF input fix)
    if buf.last() == Some(&b'\r') {
        buf.pop();
    }
    line.push_str(&decode(&buf));
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    /// Invariant: a short line reads with exactly one trailing CR stripped,
    /// an empty line reads as empty, and EOF with no bytes fails.
    #[test]
    fn short_crlf_and_empty_lines_read() {
        let mut input = Cursor::new(b"AUTHOR   1VELDE, A.V.D.\r\nEND\n\n".to_vec());
        let mut line = String::new();
        assert!(read_record_line(&mut input, &mut line));
        assert_eq!(line, "AUTHOR   1VELDE, A.V.D.");
        assert!(read_record_line(&mut input, &mut line));
        assert_eq!(line, "END");
        assert!(read_record_line(&mut input, &mut line));
        assert_eq!(line, "");
        assert!(!read_record_line(&mut input, &mut line)); // EOF
    }

    /// Invariant: a lone CR is data stripped only at end-of-line, a
    /// missing trailing newline still reads at EOF, and lines beyond the
    /// 323-character getline capacity fail the read.
    #[test]
    fn capacity_and_cr_semantics_match_the_pinned_reader() {
        let mut input = Cursor::new(b"A\rB\r\n120".to_vec());
        let mut line = String::new();
        assert!(read_record_line(&mut input, &mut line));
        assert_eq!(line, "A\rB"); // the interior CR survives; one trailing CR strips
        assert!(read_record_line(&mut input, &mut line));
        assert_eq!(line, "120"); // no trailing newline: still reads

        let fits = format!("{}\n", "X".repeat(323));
        let mut input = Cursor::new(fits.into_bytes());
        let mut line = String::new();
        assert!(read_record_line(&mut input, &mut line));
        assert_eq!(line.len(), 323);

        let overlong = format!("{}\n", "X".repeat(324));
        let mut input = Cursor::new(overlong.into_bytes());
        let mut line = String::new();
        assert!(!read_record_line(&mut input, &mut line));

        let cr_fit = format!("{}\r\n", "X".repeat(322)); // 323 chars incl. the CR
        let mut input = Cursor::new(cr_fit.into_bytes());
        let mut line = String::new();
        assert!(read_record_line(&mut input, &mut line));
        assert_eq!(line.len(), 322);

        let cr_over = format!("{}\r\n", "X".repeat(323)); // 324 chars incl. the CR
        let mut input = Cursor::new(cr_over.into_bytes());
        let mut line = String::new();
        assert!(!read_record_line(&mut input, &mut line));
    }
}
