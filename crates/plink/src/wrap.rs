// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The line wrapping of PLINK's log messages. Follows plink_common.c (`wordwrap`).

/// `wordwrap(0, ss)` and the split into lines: `message` ends with a newline and may already
/// hold newlines that PLINK's source put there (each stretch is then wrapped as the C code
/// wraps a message without them, which is the only kind it is called on). Spaces are turned
/// into newlines so that no line is longer than 79 characters where a space allows it.
pub fn wordwrap(message: &str) -> Vec<String> {
    let mut out = Vec::new();
    let body = message.strip_suffix('\n').unwrap_or(message);
    for part in body.split('\n') {
        let mut buf: Vec<u8> = part.as_bytes().to_vec();
        buf.push(b'\n');
        wrap_in_place(&mut buf, 0);
        buf.pop();
        out.extend(String::from_utf8_lossy(&buf).split('\n').map(|s| s.to_string()));
    }
    out
}

/// `wordwrap(suffix_len, ss)` for the start of a line that PLINK completes later (the text
/// ends with a space, and `suffix_len` characters will follow it on the same line).
pub fn wordwrap_open(message: &str, suffix_len: usize) -> String {
    let mut buf: Vec<u8> = message.as_bytes().to_vec();
    wrap_in_place(&mut buf, suffix_len);
    String::from_utf8_lossy(&buf).into_owned()
}

/// The C function, with positions in place of pointers. With `suffix_len` 0, `ss` ends with
/// the newline; otherwise with a space. A position past its end is the terminating zero.
fn wrap_in_place(ss: &mut [u8], suffix_len: usize) {
    let n = ss.len();
    let at = |ss: &[u8], k: usize| if k < n { ss[k] } else { 0 };
    let find_space = |ss: &[u8], from: usize| (from..n).find(|&k| ss[k] == b' ');
    let mut token_start = 0usize;
    let mut line_end = 79usize;
    loop {
        while at(ss, token_start) == b' ' { token_start += 1; }
        if token_start > line_end {
            loop {
                ss[line_end] = b'\n';
                line_end += 80;
                if token_start <= line_end { break; }
            }
        }
        let token_end = match find_space(ss, token_start) {
            None => {
                if token_start + 79 == line_end { return; }
                let end = n;       // the terminating zero
                if suffix_len == 0 {
                    if end <= line_end + 1 { return; }
                } else if end + suffix_len <= line_end {
                    return;
                }
                // the last token (or what will follow the text) does not fit: a new line
                if token_start > 0 { ss[token_start - 1] = b'\n'; }
                return;
            }
            Some(e) => e,
        };
        if token_end > line_end {
            if token_start + 79 != line_end {
                ss[token_start - 1] = b'\n';
                line_end = token_start + 79;
                if token_end > line_end {
                    // a single very long token: nothing to do but give it its own line
                    ss[token_end] = b'\n';
                    line_end = token_end + 80;
                }
            } else {
                ss[token_end] = b'\n';
                line_end = token_end + 80;
            }
        }
        token_start = token_end + 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn as_plink_wraps() {
        assert_eq!(wordwrap("Warning: 'rsNOTINPANEL2' is missing from the main dataset, and is a top variant.\n"),
            vec!["Warning: 'rsNOTINPANEL2' is missing from the main dataset, and is a top", "variant."]);
        assert_eq!(wordwrap("Warning: '1:12345' is missing from the main dataset, and is a top variant.\n"),
            vec!["Warning: '1:12345' is missing from the main dataset, and is a top variant."]);
        assert_eq!(wordwrap("short\n"), vec!["short"]);
    }
}
