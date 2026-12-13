// fem-contact - src/assemble.rs
// Assembles the lower triangle of the stiffness matrix in the unknowns.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use rayon::prelude::*;

use crate::element::{stiffness, Stiffness};
use crate::error::Error;
use crate::model::Model;
use crate::numbering::{Numbering, NONE};

/// Entries are merged whenever this many have been collected.
const BLOCK: usize = 8_000_000;
/// Elements whose entries are worked out together.
const BATCH: usize = 16_384;

/// Lower triangle of the matrix as entries of column, row and value, and the
/// right-hand side.
#[derive(Debug, Default)]
pub struct System {
    pub entries: Vec<(u32, u32, f64)>,
    pub forces: Vec<f64>,
    merged: usize,
}

impl System {
    /// Sorts the entries by column and row and adds up those of one place.
    fn merge(&mut self) {
        self.entries
            .par_sort_unstable_by_key(|entry| (entry.0, entry.1));
        let mut kept = 0;
        for index in 0..self.entries.len() {
            let entry = self.entries[index];
            if kept > 0
                && self.entries[kept - 1].0 == entry.0
                && self.entries[kept - 1].1 == entry.1
            {
                self.entries[kept - 1].2 += entry.2;
            } else {
                self.entries[kept] = entry;
                kept += 1;
            }
        }
        self.entries.truncate(kept);
        self.merged = kept;
    }
}

/// Stiffness of an element of the model, with the checks of its names.
pub fn element_stiffness(model: &Model, element: usize) -> Result<Box<Stiffness>, Error> {
    let material = *model.element_material.get(element).ok_or(Error::Model)?;
    let elastic = *model.materials.get(material).ok_or(Error::Model)?;
    if !elastic.usable() {
        return Err(Error::Material { material });
    }
    let mut places = [[0.0; 3]; 10];
    for (index, node) in model.elements[element].iter().enumerate() {
        places[index] = *model.nodes.get(*node).ok_or(Error::Model)?;
    }
    stiffness(&places, elastic).ok_or(Error::Inverted { element })
}

/// Entries of one element and what its prescribed values take from the
/// right-hand side, as row and force.
struct Share {
    entries: Vec<(u32, u32, f64)>,
    shifts: Vec<(usize, f64)>,
}

fn element_share(model: &Model, numbering: &Numbering, element: usize) -> Result<Share, Error> {
    let matrix = element_stiffness(model, element)?;
    let nodes = model.elements[element];
    let mut share = Share {
        entries: Vec::with_capacity(465),
        shifts: Vec::new(),
    };
    for p in 0..30 {
        for q in 0..30 {
            let value = matrix[p][q];
            for (row_slot, row_factor) in numbering.terms[nodes[p / 3]][p % 3] {
                if row_slot == NONE || numbering.equations[row_slot] == NONE {
                    continue;
                }
                let row = numbering.equations[row_slot];
                for (column_slot, column_factor) in numbering.terms[nodes[q / 3]][q % 3] {
                    if column_slot == NONE {
                        continue;
                    }
                    let part = value * row_factor * column_factor;
                    let column = numbering.equations[column_slot];
                    if column == NONE {
                        let shift = part * numbering.values[column_slot];
                        share.shifts.push((row, shift));
                    } else if row >= column {
                        share.entries.push((column as u32, row as u32, part));
                    }
                }
            }
        }
    }
    Ok(share)
}

/// Assembles matrix and right-hand side. The elements are worked out on all
/// cores, a batch at a time, and added in their order. Prescribed values move to the
/// right-hand side; `entry_limit` bounds the merged entries.
pub fn assemble(model: &Model, numbering: &Numbering, entry_limit: usize) -> Result<System, Error> {
    let mut system = System {
        forces: vec![0.0; numbering.unknowns],
        ..System::default()
    };
    for (dof, value) in &model.loads {
        for (slot, factor) in numbering.expand(*dof).ok_or(Error::Model)? {
            if numbering.equations[slot] != NONE {
                system.forces[numbering.equations[slot]] += factor * value;
            }
        }
    }
    let count = model.elements.len();
    let mut first = 0;
    // Every turn takes at least one element.
    while first < count {
        let last = (first + BATCH).min(count);
        let shares: Vec<Result<Share, Error>> = (first..last)
            .into_par_iter()
            .map(|element| element_share(model, numbering, element))
            .collect();
        first = last;
        for share in shares {
            let share = share?;
            system.entries.extend(share.entries);
            for (row, value) in share.shifts {
                system.forces[row] -= value;
            }
        }
        if system.entries.len() >= system.merged + BLOCK {
            system.merge();
            if system.entries.len() > entry_limit {
                let entries = system.entries.len();
                return Err(Error::SystemLimit {
                    unknowns: numbering.unknowns,
                    entries,
                });
            }
        }
    }
    system.merge();
    if system.entries.len() > entry_limit {
        let entries = system.entries.len();
        return Err(Error::SystemLimit {
            unknowns: numbering.unknowns,
            entries,
        });
    }
    Ok(system)
}
