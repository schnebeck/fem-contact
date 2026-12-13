// fem-contact - tests/ccx.rs
// The example decks against the results of CalculiX 2.20 for the same decks.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The tables of `tests/data/*.ccx.dat` are the .dat files CalculiX 2.20
//! wrote for `examples/*.inp`; `scripts/compare-ccx.sh` makes them anew in
//! a container and points `FEM_CONTACT_CCX_DIR` at them. Every number of
//! every table must agree within 1e-6 of the largest value of its table.

use fem_contact::ccx::{dat, read, run, ReadOptions};
use fem_contact::Limits;

const LIMIT: f64 = 1e-6;

/// The headed tables of a .dat text: title and rows of numbers.
fn tables(text: &str) -> Vec<(String, Vec<Vec<f64>>)> {
    let mut found: Vec<(String, Vec<Vec<f64>>)> = Vec::new();
    for line in text.lines().map(str::trim).filter(|line| !line.is_empty()) {
        let numbers: Result<Vec<f64>, _> = line.split_whitespace().map(str::parse).collect();
        match (numbers, found.last_mut()) {
            (Ok(row), Some(table)) => table.1.push(row),
            _ => found.push((line.to_string(), Vec::new())),
        }
    }
    found
}

/// Largest difference relative to the largest value of its table.
fn compare(name: &str) -> f64 {
    let deck_text = std::fs::read_to_string(format!("examples/{name}.inp")).expect("deck");
    let deck = read(&deck_text, &ReadOptions::default()).expect("deck reads");
    let outcomes = run(&deck, &Limits::default()).expect("deck solves");
    let ours = tables(&dat(&deck, &outcomes));
    let dir = std::env::var("FEM_CONTACT_CCX_DIR").unwrap_or_else(|_| "tests/data".to_string());
    let reference = std::fs::read_to_string(format!("{dir}/{name}.ccx.dat"))
        .or_else(|_| std::fs::read_to_string(format!("{dir}/{name}.dat")))
        .expect("CalculiX table");
    let theirs = tables(&reference);
    assert_eq!(ours.len(), theirs.len(), "{name}: number of tables");
    let mut worst = 0.0f64;
    for ((title, rows), (their_title, their_rows)) in ours.iter().zip(&theirs) {
        assert_eq!(title, their_title);
        assert_eq!(rows.len(), their_rows.len(), "{title}");
        let values = their_rows.iter().flat_map(|row| &row[row.len() - 3..]);
        let largest = values.fold(0.0f64, |top, value| top.max(value.abs()));
        for (row, their_row) in rows.iter().zip(their_rows) {
            let values = row.len() - 3;
            assert_eq!(row[..values], their_row[..values], "{title}: node numbers");
            for (value, theirs) in row[values..].iter().zip(&their_row[values..]) {
                worst = worst.max((value - theirs).abs() / largest.max(f64::MIN_POSITIVE));
            }
        }
    }
    println!("{name}: largest relative difference to CalculiX {worst:.2e}");
    worst
}

#[test]
fn cantilever_agrees_with_calculix() {
    assert!(compare("cantilever") < LIMIT);
}

#[test]
fn layers_agree_with_calculix() {
    assert!(compare("layers") < LIMIT);
}
