// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! What a run of a command says and leaves behind besides its tables: the warnings and errors
//! of the originals on stderr, in their order (`Warning: <message>`, `Error: <message>`), the
//! log file `PREFIX.log`, and the exit status. Follows no original; the texts of the messages
//! are those the port returns (`fast_base::Outcome`).
use fast_base::{Outcome, Value};

/// Exit statuses: done; done, but some pairs have a message; bad arguments, unreadable input
/// or something the port refuses; the original would have stopped.
pub const DONE: i32 = 0;
pub const SOME_PAIRS_FAILED: i32 = 1;
pub const USAGE: i32 = 2;
pub const ORIGINAL_STOPPED: i32 = 3;

#[derive(Clone, Debug, PartialEq)]
pub enum Message {
    Warning(String),
    Error(String),
}

pub struct Session {
    /// Nothing is printed (the self-test reads `messages` instead).
    pub quiet: bool,
    pub messages: Vec<Message>,
    pub status: i32,
    log: Vec<String>,
}

impl Session {
    pub fn new(quiet: bool, command_line: &[String]) -> Session {
        let log = vec![format!("mr_fast {}", env!("CARGO_PKG_VERSION")), format!("command: mr_fast {}", command_line.join(" "))];
        Session { quiet, messages: Vec::new(), status: DONE, log }
    }
    /// A line of the tool itself (not of an original): to stderr and to the log.
    pub fn say(&mut self, line: &str) {
        if !self.quiet { eprintln!("mr_fast: {line}"); }
        self.log.push(format!("mr_fast: {line}"));
    }
    /// A line for the log only.
    pub fn note(&mut self, line: &str) { self.log.push(line.to_string()); }
    pub fn warn(&mut self, message: &str) {
        if !self.quiet { eprintln!("Warning: {message}"); }
        self.log.push(format!("Warning: {message}"));
        self.messages.push(Message::Warning(message.to_string()));
    }
    /// The original stopped with this message (status 3), or the port refuses the input with
    /// a message of its own, which starts with "mr_fast:" (status 2).
    pub fn stop(&mut self, message: &str) {
        if !self.quiet { eprintln!("Error: {message}"); }
        self.log.push(format!("Error: {message}"));
        self.messages.push(Message::Error(message.to_string()));
        self.raise(if message.starts_with("mr_fast:") { USAGE } else { ORIGINAL_STOPPED });
    }
    pub fn raise(&mut self, status: i32) { if status > self.status { self.status = status; } }
    /// The warnings and the error of one call of an original, and its value when it returned.
    pub fn take(&mut self, call: &str, o: Outcome) -> Option<Value> {
        self.note(&format!("call: {call}"));
        for w in &o.warnings { self.warn(w); }
        match o.value {
            Ok(v) => Some(v),
            Err(m) => { self.stop(&m); None }
        }
    }
    pub fn wrote(&mut self, path: &str, rows: usize) { self.note(&format!("wrote: {path} ({rows} rows)")); }
    pub fn write_log(&mut self, prefix: &str) -> Result<(), String> {
        self.log.push(format!("exit status: {}", self.status));
        let path = format!("{prefix}.log");
        std::fs::write(&path, self.log.join("\n") + "\n").map_err(|e| format!("{path}: {e}"))
    }
}

/// The messages of a run as its stderr shows them (the tests read them back with this): a
/// line that starts with `Warning: ` or `Error: ` opens a message, a line that starts with
/// `mr_fast` is the tool's own, and any other line continues the message before it.
pub fn parse_messages(stderr: &str) -> Vec<Message> {
    let mut out: Vec<Message> = Vec::new();
    let mut open = false;
    for line in stderr.lines() {
        if let Some(m) = line.strip_prefix("Warning: ") { out.push(Message::Warning(m.to_string())); open = true; }
        else if let Some(m) = line.strip_prefix("Error: ") { out.push(Message::Error(m.to_string())); open = true; }
        else if line.starts_with("mr_fast") { open = false; }
        else if open {
            match out.last_mut() { Some(Message::Warning(m)) | Some(Message::Error(m)) => { m.push('\n'); m.push_str(line); } None => {} }
        }
    }
    out
}
