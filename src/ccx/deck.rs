// fem-contact - src/ccx/deck.rs
// The content of an input deck: nodes, elements, sets, materials and steps.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use std::collections::HashMap;

use crate::element::Elastic;

use super::cards::{fail, Data, DeckError};

/// A node output request of a step (`*NODE PRINT`).
#[derive(Debug, Clone, PartialEq)]
pub struct Print {
    /// Name of the node set.
    pub set: String,
    /// Indices of its nodes, sorted by node number.
    pub nodes: Vec<usize>,
    /// Displacements (`U`) are asked for.
    pub displacements: bool,
    /// Node forces (`RF`) are asked for.
    pub forces: bool,
    /// Sums of the forces: no, yes, or only the sums.
    pub totals: Totals,
}

/// Whether a force output gives the sums over the set.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Totals {
    No,
    Yes,
    Only,
}

/// The state of one step at its end: what holds and what loads the model.
#[derive(Debug, Clone, PartialEq)]
pub struct DeckStep {
    /// Line of the `*STEP` keyword.
    pub line: usize,
    /// Prescribed displacements: node index, axis 0 to 2, value.
    pub supports: Vec<(usize, usize, f64)>,
    /// Concentrated forces: node index, axis 0 to 2, value.
    pub loads: Vec<(usize, usize, f64)>,
    pub prints: Vec<Print>,
}

/// Everything the deck defines, with node and element numbers of the file.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Deck {
    pub heading: String,
    pub nodes: Vec<[f64; 3]>,
    pub node_ids: Vec<u64>,
    /// Ten-node tetrahedra in the CalculiX order, as node indices.
    pub elements: Vec<[usize; 10]>,
    pub element_ids: Vec<u64>,
    /// Material index of every element.
    pub element_material: Vec<usize>,
    /// Material names and constants.
    pub materials: Vec<(String, Elastic)>,
    pub steps: Vec<DeckStep>,
    /// Keywords that were read but change nothing the program computes,
    /// such as output requests it does not write.
    pub notes: Vec<String>,
}

/// Node or element sets by name, with a lookup of file numbers.
#[derive(Debug, Default)]
pub struct Sets {
    pub index: HashMap<u64, usize>,
    pub sets: HashMap<String, Vec<usize>>,
    pub kind: &'static str,
    /// Name of the set of all members, defined unless the deck defines it.
    pub all: &'static str,
}

impl Sets {
    /// The index of the numbered node or element.
    pub fn at(&self, id: u64, line: usize) -> Result<usize, DeckError> {
        match self.index.get(&id) {
            Some(at) => Ok(*at),
            None => fail(line, format!("{} {id} is not defined", self.kind)),
        }
    }

    /// The members of a named set.
    pub fn named(&self, name: &str, line: usize) -> Result<Vec<usize>, DeckError> {
        match self.sets.get(name) {
            Some(members) => Ok(members.clone()),
            None if name == self.all => Ok((0..self.index.len()).collect()),
            None => fail(line, format!("the {} set {name} is not defined", self.kind)),
        }
    }

    /// The members a field names: a number or the name of a set.
    pub fn target(&self, field: &str, line: usize) -> Result<Vec<usize>, DeckError> {
        match field.parse::<u64>() {
            Ok(id) => Ok(vec![self.at(id, line)?]),
            Err(_) => self.named(&field.to_ascii_uppercase(), line),
        }
    }

    /// Adds the members of the data lines to the set; with `generate`
    /// every line is first, last and an optional step.
    pub fn fill(&mut self, name: &str, data: &[Data], generate: bool) -> Result<(), DeckError> {
        let mut members = Vec::new();
        for row in data {
            if generate {
                let numbers = row.fields.iter().map(|field| field.parse::<u64>());
                let numbers: Vec<u64> = numbers
                    .collect::<Result<_, _>>()
                    .or_else(|_| fail(row.line, "GENERATE needs first, last and step"))?;
                let (first, last) = (numbers.first().copied(), numbers.get(1).copied());
                let (Some(first), Some(last)) = (first, last) else {
                    return fail(row.line, "GENERATE needs first, last and step");
                };
                let step = numbers.get(2).copied().unwrap_or(1).max(1);
                for id in (first..=last).step_by(step as usize) {
                    members.push(self.at(id, row.line)?);
                }
            } else {
                for field in &row.fields {
                    members.extend(self.target(field, row.line)?);
                }
            }
        }
        self.sets
            .entry(name.to_string())
            .or_default()
            .extend(members);
        Ok(())
    }
}
