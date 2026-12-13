// fem-contact - src/ccx/refuse.rs
// Clear refusals of the keywords the reader does not handle.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! Every keyword outside the supported subset ends the reading with its
//! name and line, since leaving it out could change the result. Some get a
//! reason of their own.

use super::cards::{fail, Card, DeckError};

const CONTACT: [&str; 9] = [
    "CONTACT PAIR",
    "SURFACE INTERACTION",
    "SURFACE BEHAVIOR",
    "FRICTION",
    "SURFACE",
    "GAP",
    "CONTACT PRINT",
    "CONTACT FILE",
    "CONTACT OUTPUT",
];

/// The refusal of a keyword outside the subset.
pub fn refuse<T>(card: &Card) -> Result<T, DeckError> {
    let keyword = card.keyword.as_str();
    let reason = if CONTACT.contains(&keyword) {
        "contact is not read from decks: CalculiX contact (node-to-surface, surface-to-surface, gap elements) has no exact counterpart in the node pairs of fem-contact"
    } else {
        match keyword {
            "EQUATION" => "fem-contact has no general linear constraints",
            "SPRING" => "fem-contact has no spring elements",
            "RIGID BODY" | "COUPLING" | "DISTRIBUTING" | "KINEMATIC" => {
                "couplings are not read from decks"
            }
            "INCLUDE" => "the deck must be one file",
            "DLOAD" | "DSLOAD" | "TEMPERATURE" | "AMPLITUDE" | "TRANSFORM" | "ORIENTATION" => {
                "this load or setting is not supported"
            }
            "PLASTIC" | "HYPERELASTIC" | "CREEP" | "USER MATERIAL" => {
                "only linear elastic materials are supported"
            }
            "FREQUENCY"
            | "BUCKLE"
            | "DYNAMIC"
            | "HEAT TRANSFER"
            | "VISCO"
            | "COUPLED TEMPERATURE-DISPLACEMENT" => "only linear static steps are supported",
            _ => "the keyword is not supported",
        }
    };
    fail(card.line, format!("*{keyword}: {reason}"))
}
