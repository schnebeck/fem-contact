// fem-contact - src/ccx/dat.rs
// Tables of the node output requests in the layout of the CalculiX .dat file.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! For every step and every `*NODE PRINT` of that step: the displacements
//! (U), the node forces (RF) and their sums over the set (TOTALS), each a
//! headed table with seven significant digits as CalculiX writes them.

use std::fmt::Write as _;

use super::deck::{Deck, Totals};
use super::numbers::{fortran, sci};
use super::run::Outcome;

fn table(text: &mut String, title: &str, set: &str, time: f64) {
    let _ = write!(
        text,
        "\n {title} for set {set} and time  {}\n\n",
        fortran(time)
    );
}

fn row(values: [f64; 3]) -> String {
    values
        .map(|value| format!("{:>14}", sci(value, 6)))
        .concat()
}

/// The node output requests of the deck as the text of a .dat file.
pub fn dat(deck: &Deck, outcomes: &[Outcome]) -> String {
    let mut text = String::new();
    for (step, outcome) in deck.steps.iter().zip(outcomes) {
        for print in &step.prints {
            if print.displacements {
                table(
                    &mut text,
                    "displacements (vx,vy,vz)",
                    &print.set,
                    outcome.time,
                );
                for node in &print.nodes {
                    let _ = writeln!(
                        text,
                        "{:>10}{}",
                        deck.node_ids[*node],
                        row(outcome.moves[*node])
                    );
                }
            }
            if !print.forces {
                continue;
            }
            if print.totals != Totals::Only {
                table(&mut text, "forces (fx,fy,fz)", &print.set, outcome.time);
                for node in &print.nodes {
                    let _ = writeln!(
                        text,
                        "{:>10}{}",
                        deck.node_ids[*node],
                        row(outcome.forces[*node])
                    );
                }
            }
            if print.totals != Totals::No {
                let mut sum = [0.0; 3];
                for node in &print.nodes {
                    for axis in 0..3 {
                        sum[axis] += outcome.forces[*node][axis];
                    }
                }
                table(
                    &mut text,
                    "total force (fx,fy,fz)",
                    &print.set,
                    outcome.time,
                );
                let _ = writeln!(text, "      {}", row(sum));
            }
        }
    }
    text
}
