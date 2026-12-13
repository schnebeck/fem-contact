// fem-contact - src/ccx/frd.rs
// Results in the CalculiX .frd format: nodes, elements, displacements per step.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The file follows the ASCII layout CalculiX writes, so CalculiX GraphiX
//! (cgx) and converters such as ccx2paraview read it: a node block (2C),
//! an element block (3C, type 6 for the ten-node tetrahedron, nodes in the
//! CalculiX order) and one DISP block per step with the displacements of
//! every node in the short format, six significant digits.

use std::fmt::Write as _;

use super::deck::Deck;
use super::numbers::sci;
use super::run::Outcome;

fn displacements(text: &mut String, deck: &Deck, step: usize, outcome: &Outcome) {
    let count = deck.nodes.len();
    let _ = writeln!(text, "    1PSTEP{step:>26}{:>12}{step:>12}          ", 1);
    let time = format!("{:.9}", outcome.time);
    let _ = writeln!(
        text,
        "  100CL{:>5}{time:>12}{count:>12}{:>22}{step:>5}{:>12}",
        100 + step,
        0,
        1
    );
    let _ = writeln!(text, " -4  {:<8}{:>5}{:>5}", "DISP", 4, 1);
    for (at, name) in ["D1", "D2", "D3"].iter().enumerate() {
        let _ = writeln!(text, " -5  {name:<8}{:>5}{:>5}{:>5}{:>5}", 1, 2, at + 1, 0);
    }
    let _ = writeln!(
        text,
        " -5  {:<8}{:>5}{:>5}{:>5}{:>5}{:>5}ALL",
        "ALL", 1, 2, 0, 0, 1
    );
    for (id, moved) in deck.node_ids.iter().zip(&outcome.moves) {
        let [x, y, z] = moved.map(|value| sci(value, 5));
        let _ = writeln!(text, " -1{id:>10}{x:>12}{y:>12}{z:>12}");
    }
    text.push_str(" -3\n");
}

/// The deck and the results of its steps as the text of an .frd file.
pub fn frd(deck: &Deck, outcomes: &[Outcome]) -> String {
    let mut text = String::from("    1C\n");
    let program = format!("fem-contact {}", env!("CARGO_PKG_VERSION"));
    let _ = writeln!(text, "{:<72}", format!("    1UPGM               {program}"));
    for (at, (name, _)) in deck.materials.iter().enumerate() {
        let _ = writeln!(text, "{:<72}", format!("    1UMAT{:>5}{name}", at + 1));
    }
    let _ = writeln!(text, "    2C{:>30}{:>38}", deck.nodes.len(), 1);
    for (id, point) in deck.node_ids.iter().zip(&deck.nodes) {
        let [x, y, z] = point.map(|value| sci(value, 5));
        let _ = writeln!(text, " -1{id:>10}{x:>12}{y:>12}{z:>12}");
    }
    text.push_str(" -3\n");
    let _ = writeln!(text, "    3C{:>30}{:>38}", deck.elements.len(), 1);
    for (at, element) in deck.elements.iter().enumerate() {
        let material = deck.element_material[at] + 1;
        let _ = writeln!(
            text,
            " -1{:>10}{:>5}{:>5}{material:>5}",
            deck.element_ids[at], 6, 0
        );
        text.push_str(" -2");
        for node in element {
            let _ = write!(text, "{:>10}", deck.node_ids[*node]);
        }
        text.push('\n');
    }
    text.push_str(" -3\n");
    for (at, outcome) in outcomes.iter().enumerate() {
        displacements(&mut text, deck, at + 1, outcome);
    }
    text.push_str(" 9999\n");
    text
}
