// fem-contact - src/ccx/read.rs
// Reading of the model part of an input deck and the dispatch of all keywords.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use std::collections::BTreeMap;

use crate::element::Elastic;

use super::cards::{cards, fail, real, whole, Card, DeckError};
use super::deck::{Deck, Print, Sets};
use super::refuse::refuse;

/// Settings of the reader.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ReadOptions {
    /// Turn C3D4 elements into C3D10 with mid-side nodes on the straight
    /// edges instead of refusing them. The results then differ from those
    /// of CalculiX for C3D4.
    pub linear_as_quadratic: bool,
}

/// The reader's state while it walks through the cards.
pub(super) struct Reader {
    pub deck: Deck,
    pub nodes: Sets,
    pub elements: Sets,
    pub raw: Vec<Vec<usize>>,
    pub sections: Vec<Option<usize>>,
    pub materials: Vec<(String, Option<Elastic>)>,
    pub linear: Option<usize>,
    pub step: Option<usize>,
    pub statics: bool,
    pub supports: BTreeMap<(usize, usize), f64>,
    pub loads: BTreeMap<(usize, usize), f64>,
    pub prints: Vec<Print>,
    pub printed: bool,
}

impl Reader {
    fn node(&mut self, card: &Card) -> Result<(), DeckError> {
        card.allow(&["NSET"])?;
        let mut added = Vec::new();
        for row in &card.data {
            let id = whole(row, 0)?;
            let point = [real(row, 1)?, real(row, 2)?, real(row, 3)?];
            let at = self.deck.nodes.len();
            if self.nodes.index.insert(id, at).is_some() {
                return fail(row.line, format!("node {id} is defined twice"));
            }
            self.deck.nodes.push(point);
            self.deck.node_ids.push(id);
            added.push(at);
        }
        if let Some(name) = card.value("NSET") {
            self.nodes
                .sets
                .entry(name.to_string())
                .or_default()
                .extend(added);
        }
        Ok(())
    }

    fn element(&mut self, card: &Card) -> Result<(), DeckError> {
        card.allow(&["TYPE", "ELSET"])?;
        let kind = card.required("TYPE")?;
        let count = match kind {
            "C3D10" => 10,
            "C3D4" if self.linear.is_none() => {
                self.linear = Some(card.line);
                4
            }
            "C3D4" => 4,
            other => return fail(card.line, format!("element type {other} is not supported; fem-contact has C3D10 (and C3D4 on request)")),
        };
        let mut added = Vec::new();
        for row in &card.data {
            if row.fields.len() != count + 1 {
                return fail(
                    row.line,
                    format!("a {kind} element needs its number and {count} nodes"),
                );
            }
            let id = whole(row, 0)?;
            let mut nodes = Vec::with_capacity(count);
            for at in 1..=count {
                nodes.push(self.nodes.at(whole(row, at)?, row.line)?);
            }
            let at = self.raw.len();
            if self.elements.index.insert(id, at).is_some() {
                return fail(row.line, format!("element {id} is defined twice"));
            }
            self.raw.push(nodes);
            self.sections.push(None);
            self.deck.element_ids.push(id);
            added.push(at);
        }
        if let Some(name) = card.value("ELSET") {
            self.elements
                .sets
                .entry(name.to_string())
                .or_default()
                .extend(added);
        }
        Ok(())
    }

    fn set(&mut self, card: &Card, nodes: bool) -> Result<(), DeckError> {
        let key = if nodes { "NSET" } else { "ELSET" };
        card.allow(&[key, "GENERATE"])?;
        let name = card.required(key)?.to_string();
        let sets = if nodes {
            &mut self.nodes
        } else {
            &mut self.elements
        };
        sets.fill(&name, &card.data, card.has("GENERATE"))
    }

    fn note(&mut self, card: &Card, what: &str) {
        let text = format!("line {}: *{} {what}", card.line, card.keyword);
        self.deck.notes.push(text);
    }

    fn dispatch(&mut self, card: &Card) -> Result<(), DeckError> {
        match card.keyword.as_str() {
            "HEADING" => {
                let lines: Vec<String> =
                    card.data.iter().map(|row| row.fields.join(", ")).collect();
                self.deck.heading = lines.join(" ");
            }
            "NODE" => self.node(card)?,
            "ELEMENT" => self.element(card)?,
            "NSET" => self.set(card, true)?,
            "ELSET" => self.set(card, false)?,
            "MATERIAL" => self.material(card)?,
            "ELASTIC" => self.elastic(card)?,
            "DENSITY" | "EXPANSION" => {
                self.note(card, "has no effect without gravity or temperature loads")
            }
            "SOLID SECTION" => self.section(card)?,
            "BOUNDARY" => self.boundary(card)?,
            "CLOAD" => self.cload(card)?,
            "STEP" => self.open_step(card)?,
            "STATIC" => self.statics(card)?,
            "END STEP" => self.close_step(card)?,
            "NODE PRINT" => self.node_print(card)?,
            "NODE FILE" | "EL FILE" | "EL PRINT" | "NODE OUTPUT" | "ELEMENT OUTPUT" | "OUTPUT" => {
                self.note(
                    card,
                    "is not written; the .frd file holds the displacements of every step",
                )
            }
            _ => return refuse(card),
        }
        Ok(())
    }
}

/// Reads an input deck.
pub fn read(text: &str, options: &ReadOptions) -> Result<Deck, DeckError> {
    let mut reader = Reader {
        deck: Deck::default(),
        nodes: Sets {
            kind: "node",
            all: "NALL",
            ..Sets::default()
        },
        elements: Sets {
            kind: "element",
            all: "EALL",
            ..Sets::default()
        },
        raw: Vec::new(),
        sections: Vec::new(),
        materials: Vec::new(),
        linear: None,
        step: None,
        statics: false,
        supports: BTreeMap::new(),
        loads: BTreeMap::new(),
        prints: Vec::new(),
        printed: false,
    };
    for card in cards(text)? {
        reader.dispatch(&card)?;
    }
    reader.finish(options)
}
