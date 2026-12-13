// fem-contact - src/ccx/numbers.rs
// Numbers in the fixed formats of the CalculiX result files.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

/// Mantissa digits and decimal exponent of the value rounded to `decimals`
/// places after the first digit.
fn split(value: f64, decimals: usize) -> (String, i32) {
    let text = format!("{:.*e}", decimals, value + 0.0);
    let (mantissa, exponent) = text.split_once('e').unwrap_or((&text, "0"));
    (mantissa.to_string(), exponent.parse().unwrap_or(0))
}

/// The value as C formats it with `%.{decimals}E`: `-1.23456E-03`.
pub fn sci(value: f64, decimals: usize) -> String {
    let (mantissa, exponent) = split(value, decimals);
    let sign = if exponent < 0 { '-' } else { '+' };
    format!("{mantissa}E{sign}{:02}", exponent.abs())
}

/// The value as Fortran formats it with `E14.7`: `0.1000000E+01`.
pub fn fortran(value: f64) -> String {
    if value == 0.0 {
        return "0.0000000E+00".to_string();
    }
    let (mantissa, exponent) = split(value.abs(), 6);
    let digits: String = mantissa.chars().filter(|c| c.is_ascii_digit()).collect();
    let exponent = exponent + 1;
    let sign = if exponent < 0 { '-' } else { '+' };
    let minus = if value < 0.0 { "-" } else { "" };
    format!("{minus}0.{digits}E{sign}{:02}", exponent.abs())
}
