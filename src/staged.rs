// fem-contact - src/staged.rs
// Stiffness of the elements assembled once, solved repeatedly with added springs.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The contact iteration changes only springs between node pairs. The
//! element matrix is therefore assembled once; every round adds the entries
//! of the springs and the beams and factorises the sum. The forces of the
//! model loads and of the prescribed values of the supports are worked out
//! with the matrix and start the right-hand side of every round.

use std::time::Instant;

use faer::sparse::{SparseColMat, Triplet};

use crate::assemble::assemble;
use crate::error::Error;
use crate::factors::{self, Factors, Ordering};
use crate::model::{Dof, Limits, Model};
use crate::numbering::{number, Numbering, NONE};
use crate::pattern::Pattern;

/// Entry of the lower triangle of the matrix: column, row and value.
pub type Entry = (u32, u32, f64);

/// The numbered model with the assembled stiffness of its elements.
#[derive(Debug, Clone)]
pub struct Base {
    pub numbering: Numbering,
    pub entries: Vec<Entry>,
    /// Right-hand side of the model loads, less what the prescribed values
    /// of the supports take through the element matrix.
    pub forces: Vec<f64>,
    /// Places of all entries a round can add, with the symbolic
    /// factorisation; without it every round works its matrix out anew.
    pub pattern: Option<Pattern>,
    /// Order in which the factorisation eliminates the unknowns.
    pub ordering: Ordering,
}

/// One solution of the base with added entries.
#[derive(Debug, Clone)]
pub struct Run {
    /// Displacement of every node.
    pub moves: Vec<[f64; 3]>,
    /// Motion of every reference point.
    pub references: Vec<[f64; 6]>,
    pub factor_seconds: f64,
    /// What a solution short of full accuracy needs to be finished.
    pub pending: Option<Box<crate::round::Pending>>,
}

impl Base {
    pub fn new(model: &Model, limits: &Limits) -> Result<Base, Error> {
        let numbering = number(model)?;
        let unknowns = numbering.unknowns;
        if unknowns > limits.unknowns || unknowns > u32::MAX as usize {
            return Err(Error::SystemLimit {
                unknowns,
                entries: 0,
            });
        }
        let system = assemble(model, &numbering, limits.entries)?;
        Ok(Base {
            numbering,
            entries: system.entries,
            forces: system.forces,
            pattern: None,
            ordering: limits.ordering,
        })
    }

    /// Fixes the places of the matrix: those of the elements and `places`.
    /// Rounds whose added entries lie on these places reuse the ordering
    /// and the symbolic factorisation.
    pub fn prepare(&mut self, places: &[Entry]) -> Result<(), Error> {
        let started = Instant::now();
        let pattern = Pattern::new(
            self.numbering.unknowns,
            &self.entries,
            places,
            self.ordering,
        )?;
        crate::trace::line(|| {
            let seconds = crate::trace::since(started);
            format!("pattern of {} entries in {seconds:.3} s", pattern.entries())
        });
        self.pattern = Some(pattern);
        Ok(())
    }

    /// Factorises the base with the added entries from the list of all
    /// entries, for a base without fixed places.
    pub fn factorise_listed(&self, added: &[Entry]) -> Result<Factors, Error> {
        let unknowns = self.numbering.unknowns;
        let all = self.entries.iter().chain(added.iter());
        let triplets: Vec<Triplet<usize, usize, f64>> = all
            .map(|entry| Triplet::new(entry.1 as usize, entry.0 as usize, entry.2))
            .collect();
        let matrix =
            SparseColMat::<usize, f64>::try_new_from_triplets(unknowns, unknowns, &triplets);
        let matrix = matrix.map_err(|_| Error::Model)?;
        drop(triplets);
        factors::factorise(matrix.as_ref(), self.ordering)
    }

    /// The degree of freedom as a sum of unknowns times factors. Held
    /// parts are left out; see `prescribed` for those with a value.
    pub fn terms(&self, dof: Dof) -> Result<Vec<(usize, f64)>, Error> {
        let numbering = &self.numbering;
        let slots = numbering.expand(dof).ok_or(Error::Model)?;
        let known = |term: &(usize, f64)| term.0 != NONE && numbering.equations[term.0] != NONE;
        let numbered = |term: (usize, f64)| (numbering.equations[term.0], term.1);
        Ok(slots.into_iter().filter(known).map(numbered).collect())
    }

    /// Whether the degree of freedom depends on a held slot with a value
    /// other than zero. Springs and beams leave held parts out, so such a
    /// degree of freedom must not carry them.
    pub fn prescribed(&self, dof: Dof) -> Result<bool, Error> {
        let numbering = &self.numbering;
        let slots = numbering.expand(dof).ok_or(Error::Model)?;
        let held = |term: &(usize, f64)| {
            term.0 != NONE && numbering.equations[term.0] == NONE && numbering.values[term.0] != 0.0
        };
        Ok(slots.iter().any(held))
    }

    /// Adds the energy stiffness / 2 * (sum of factor * unknown)^2.
    pub fn form(&self, entries: &mut Vec<Entry>, terms: &[(usize, f64)], stiffness: f64) {
        for (row, row_factor) in terms {
            for (column, column_factor) in terms {
                if row >= column {
                    let value = stiffness * row_factor * column_factor;
                    entries.push((*column as u32, *row as u32, value));
                }
            }
        }
    }

    /// Adds a force at a degree of freedom to the right-hand side.
    pub fn load(&self, forces: &mut [f64], dof: Dof, value: f64) -> Result<(), Error> {
        for (equation, factor) in self.terms(dof)? {
            forces[equation] += factor * value;
        }
        Ok(())
    }
}
