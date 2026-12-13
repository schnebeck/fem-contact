// fem-contact - tests/deck.rs
// The input deck reader: what it accepts, what it refuses, and the files it writes.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use fem_contact::ccx::{frd, read, run, vtu, DeckError, ReadOptions, Totals};
use fem_contact::Limits;

/// One corner tetrahedron, four C3D4 or ten C3D10 nodes, held at three
/// corners and pulled at the fourth, followed by `extra` and one step.
fn deck(quadratic: bool, extra: &str, step: &str) -> String {
    let mut text = String::from("*NODE\n1, 0, 0, 0\n2, 1, 0, 0\n3, 0, 1, 0\n4, 0, 0, 1\n");
    if quadratic {
        text.push_str("5, 0.5, 0, 0\n6, 0.5, 0.5, 0\n7, 0, 0.5, 0\n8, 0, 0, 0.5\n9, 0.5, 0, 0.5\n10, 0, 0.5, 0.5\n");
        text.push_str("*ELEMENT, TYPE=C3D10, ELSET=SOLID\n1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10\n");
    } else {
        text.push_str("*ELEMENT, TYPE=C3D4, ELSET=SOLID\n1, 1, 2, 3, 4\n");
    }
    text.push_str("*NSET, NSET=BASE\n1, 2, 3\n*MATERIAL, NAME=STEEL\n*ELASTIC\n210000, 0.3\n");
    text.push_str("*SOLID SECTION, ELSET=SOLID, MATERIAL=STEEL\n*BOUNDARY\nBASE, 1, 3\n");
    text.push_str(extra);
    text.push_str("*STEP\n*STATIC\n*CLOAD\n4, 3, 100.\n");
    text.push_str(step);
    text.push_str("*END STEP\n");
    text
}

fn refused(text: &str) -> DeckError {
    read(text, &ReadOptions::default()).expect_err("the deck is refused")
}

#[test]
fn ten_node_deck_solves_and_writes_files() {
    let text = deck(true, "", "*NODE PRINT, NSET=BASE, TOTALS=ONLY\nRF\n");
    let deck = read(&text, &ReadOptions::default()).expect("deck reads");
    assert_eq!(deck.steps[0].prints[0].totals, Totals::Only);
    let outcomes = run(&deck, &Limits::default()).expect("solves");
    let carried: f64 = (0..3).map(|node| outcomes[0].forces[node][2]).sum();
    assert!((carried + 100.0).abs() < 1e-9, "{carried}");
    assert!(outcomes[0].moves[3][2] > 0.0);
    let written = frd(&deck, &outcomes);
    assert!(written.starts_with("    1C\n"));
    assert!(written.contains(" -4  DISP        4    1\n"));
    assert!(written.ends_with(" 9999\n"));
    assert!(vtu(&deck, &outcomes)
        .contains("<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n24\n"));
}

#[test]
fn linear_elements_only_on_request() {
    let error = refused(&deck(false, "", ""));
    assert!(error.message.contains("C3D4"), "{error}");
    let options = ReadOptions {
        linear_as_quadratic: true,
    };
    let deck = read(&deck(false, "", ""), &options).expect("turned into C3D10");
    assert_eq!(deck.nodes.len(), 10);
    assert_eq!(deck.node_ids[4..], [5, 6, 7, 8, 9, 10]);
    run(&deck, &Limits::default()).expect("solves");
}

#[test]
fn keywords_outside_the_subset_are_refused_with_their_line() {
    let cases = [
        (
            "*CONTACT PAIR, INTERACTION=SI, TYPE=NODE TO SURFACE\nA, B\n",
            "contact",
        ),
        (
            "*EQUATION\n2\n1, 1, 1.0, 2, 1, -1.0\n",
            "linear constraints",
        ),
        ("*SPRING, ELSET=S\n", "spring"),
        ("*DLOAD\nSOLID, GRAV, 9810, 0, 0, -1\n", "*DLOAD"),
        ("*AMPLITUDE, NAME=A\n0, 0, 1, 1\n", "*AMPLITUDE"),
        ("*MAGIC\n", "*MAGIC"),
    ];
    for (extra, expected) in cases {
        let error = refused(&deck(true, extra, ""));
        assert_eq!(error.line, 22, "{error}");
        assert!(error.to_string().contains(expected), "{error}");
    }
}

#[test]
fn settings_that_change_the_result_are_refused() {
    let nlgeom = deck(true, "", "").replace("*STEP\n", "*STEP, NLGEOM\n");
    assert!(refused(&nlgeom).message.contains("NLGEOM"));
    let unknown = deck(true, "", "").replace("*BOUNDARY\n", "*BOUNDARY, AMPLITUDE=A\n");
    assert!(refused(&unknown).message.contains("AMPLITUDE"));
    let rotation = deck(true, "", "").replace("BASE, 1, 3", "BASE, 4, 6");
    assert!(refused(&rotation).message.contains("degree of freedom"));
    let no_section =
        deck(true, "", "").replace("*SOLID SECTION, ELSET=SOLID, MATERIAL=STEEL\n", "");
    assert!(refused(&no_section).message.contains("SOLID SECTION"));
    let open = deck(true, "", "").replace("*END STEP\n", "");
    assert!(refused(&open).message.contains("END STEP"));
    let outside = deck(true, "*CLOAD\n4, 1, 1.0\n", "");
    assert!(refused(&outside).message.contains("outside a *STEP"));
}

#[test]
fn sets_generate_and_name_other_sets() {
    let extra = "*NSET, NSET=RANGE, GENERATE\n1, 3, 1\n*NSET, NSET=BOTH\nRANGE, 4\n";
    let step = "*NODE PRINT, NSET=BOTH\nU, RF, S\n";
    let deck = read(&deck(true, extra, step), &ReadOptions::default()).expect("deck reads");
    let print = &deck.steps[0].prints[0];
    assert_eq!(print.nodes, vec![0, 1, 2, 3]);
    assert!(print.displacements && print.forces);
    assert!(deck.notes.iter().any(|note| note.contains("variable S")));
}

#[test]
fn loads_follow_op_new_and_op_mod() {
    let mut text = deck(true, "", "");
    text.push_str("*STEP\n*STATIC\n*CLOAD\n4, 1, 50.\n*END STEP\n");
    text.push_str("*STEP\n*STATIC\n*CLOAD, OP=NEW\n4, 2, 25.\n*BOUNDARY, OP=NEW\nBASE, 1, 3\n4, 3, 3, 0.001\n*END STEP\n");
    let deck = read(&text, &ReadOptions::default()).expect("deck reads");
    assert_eq!(deck.steps[1].loads, vec![(3, 0, 50.0), (3, 2, 100.0)]);
    assert_eq!(deck.steps[2].loads, vec![(3, 1, 25.0)]);
    assert!(deck.steps[2].supports.contains(&(3, 2, 0.001)));
    let outcomes = run(&deck, &Limits::default()).expect("solves");
    assert!((outcomes[2].moves[3][2] - 0.001).abs() < 1e-15);
    assert_eq!(outcomes[2].time, 3.0);
}
