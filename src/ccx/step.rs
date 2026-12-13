// fem-contact - src/ccx/step.rs
// Reading of supports, loads, steps and output requests, and the end of reading.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! Supports and loads follow the CalculiX rules: a `*BOUNDARY` before the
//! first step holds in every step; within a step `OP=MOD` (the default)
//! adds or changes values and `OP=NEW` first removes all earlier ones of
//! that keyword. A step that asks for no `*NODE PRINT` keeps the requests
//! of the step before.

use super::cards::{fail, real, whole, Card, Data, DeckError};
use super::deck::{DeckStep, Print, Totals};
use super::read::Reader;

fn axis(row: &Data, at: usize) -> Result<usize, DeckError> {
    let dof = whole(row, at)?;
    if !(1..=3).contains(&dof) {
        let message = format!("degree of freedom {dof}: nodes of C3D10 elements have 1 to 3 only");
        return fail(row.line, message);
    }
    Ok(dof as usize - 1)
}

fn renew(card: &Card) -> Result<bool, DeckError> {
    card.allow(&["OP"])?;
    match card.value("OP") {
        None | Some("MOD") => Ok(false),
        Some("NEW") => Ok(true),
        Some(other) => fail(card.line, format!("OP={other} is not known")),
    }
}

impl Reader {
    fn in_step(&self, card: &Card) -> Result<(), DeckError> {
        match self.step {
            Some(_) => Ok(()),
            None => fail(card.line, format!("*{} outside a *STEP", card.keyword)),
        }
    }

    pub(super) fn boundary(&mut self, card: &Card) -> Result<(), DeckError> {
        if renew(card)? {
            self.supports.clear();
        }
        for row in &card.data {
            let first = axis(row, 1)?;
            let last = if row.fields.len() > 2 {
                axis(row, 2)?
            } else {
                first
            };
            let value = if row.fields.len() > 3 {
                real(row, 3)?
            } else {
                0.0
            };
            let target = row.fields.first().map(String::as_str).unwrap_or("");
            for node in self.nodes.target(target, row.line)? {
                for along in first..=last {
                    self.supports.insert((node, along), value);
                }
            }
        }
        Ok(())
    }

    pub(super) fn cload(&mut self, card: &Card) -> Result<(), DeckError> {
        self.in_step(card)?;
        if renew(card)? {
            self.loads.clear();
        }
        for row in &card.data {
            let along = axis(row, 1)?;
            let value = real(row, 2)?;
            let target = row.fields.first().map(String::as_str).unwrap_or("");
            for node in self.nodes.target(target, row.line)? {
                self.loads.insert((node, along), value);
            }
        }
        Ok(())
    }

    pub(super) fn open_step(&mut self, card: &Card) -> Result<(), DeckError> {
        if self.step.is_some() {
            return fail(card.line, "*STEP inside a step");
        }
        card.allow(&["NLGEOM", "INC", "INCF"])?;
        if card.has("NLGEOM") && card.value("NLGEOM") != Some("NO") {
            return fail(card.line, "NLGEOM: geometric nonlinearity is not supported");
        }
        self.step = Some(card.line);
        self.statics = false;
        self.printed = false;
        Ok(())
    }

    pub(super) fn statics(&mut self, card: &Card) -> Result<(), DeckError> {
        self.in_step(card)?;
        card.allow(&["SOLVER", "DIRECT"])?;
        self.statics = true;
        Ok(())
    }

    pub(super) fn close_step(&mut self, card: &Card) -> Result<(), DeckError> {
        let Some(line) = self.step else {
            return fail(card.line, "*END STEP without *STEP");
        };
        if !self.statics {
            return fail(
                line,
                "the step has no *STATIC; only linear static steps are supported",
            );
        }
        let flat = |map: &std::collections::BTreeMap<(usize, usize), f64>| {
            map.iter()
                .map(|((node, along), value)| (*node, *along, *value))
                .collect()
        };
        self.deck.steps.push(DeckStep {
            line,
            supports: flat(&self.supports),
            loads: flat(&self.loads),
            prints: self.prints.clone(),
        });
        self.step = None;
        Ok(())
    }

    pub(super) fn node_print(&mut self, card: &Card) -> Result<(), DeckError> {
        self.in_step(card)?;
        card.allow(&["NSET", "TOTALS", "GLOBAL", "FREQUENCY"])?;
        let set = card.required("NSET")?.to_string();
        let mut nodes = self.nodes.named(&set, card.line)?;
        nodes.sort_unstable_by_key(|node| self.deck.node_ids[*node]);
        nodes.dedup();
        let totals = match card.value("TOTALS") {
            None | Some("NO") => Totals::No,
            Some("YES") => Totals::Yes,
            Some("ONLY") => Totals::Only,
            Some(other) => return fail(card.line, format!("TOTALS={other} is not known")),
        };
        let mut print = Print {
            set,
            nodes,
            displacements: false,
            forces: false,
            totals,
        };
        for row in &card.data {
            for field in &row.fields {
                match field.to_ascii_uppercase().as_str() {
                    "U" => print.displacements = true,
                    "RF" => print.forces = true,
                    other => self.deck.notes.push(format!(
                        "line {}: *NODE PRINT variable {other} is not written",
                        row.line
                    )),
                }
            }
        }
        if !self.printed {
            self.prints.clear();
            self.printed = true;
        }
        self.prints.push(print);
        Ok(())
    }
}
