// fem-contact - src/trace.rs
// Timing lines on standard error, switched on by an environment variable.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! With `FEM_CONTACT_TRACE` set, the library writes one line per phase and
//! per contact round with the time it took. Without it nothing is written
//! and the text of a line is never built.

use std::sync::OnceLock;
use std::time::Instant;

/// Whether the timing lines are switched on.
pub fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("FEM_CONTACT_TRACE").is_some())
}

/// Writes the line if tracing is on.
pub fn line(text: impl FnOnce() -> String) {
    if on() {
        eprintln!("fem-contact: {}", text());
    }
}

/// Seconds since `start`.
pub fn since(start: Instant) -> f64 {
    start.elapsed().as_secs_f64()
}
