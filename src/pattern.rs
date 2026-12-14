// fem-contact - src/pattern.rs
// Fixed places of the matrix entries with a symbolic factorisation that every round reuses.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The contact rounds change values of the matrix, not its places: every
//! spring of a pair and every beam has its entries from the start, with the
//! value zero while it is not active. The ordering and the symbolic
//! factorisation are therefore worked out once; a round fills the values
//! and runs the numeric factorisation only.

use std::sync::Arc;

use crate::error::Error;
use crate::factors::{self, Factors, Ordering};
use crate::supernodal::Plan;
use crate::staged::Entry;
use faer::sparse::linalg::cholesky::SymbolicCholesky;
use faer::sparse::{SparseColMatRef, SymbolicSparseColMat};

/// Lower triangle in compressed columns with the values of the elements.
#[derive(Debug, Clone)]
pub struct Pattern {
    shape: SymbolicSparseColMat<usize>,
    values: Vec<f64>,
    factors: Arc<SymbolicCholesky<usize>>,
    plan: Option<Arc<Plan>>,
}

fn place_of(entry: &Entry) -> (u32, u32) {
    (entry.0, entry.1)
}

impl Pattern {
    /// `base` holds the entries of the elements, sorted by column and row
    /// without repeats; `places` names further places in any order.
    pub fn new(
        unknowns: usize,
        base: &[Entry],
        places: &[Entry],
        ordering: Ordering,
    ) -> Result<Pattern, Error> {
        let ascending = base
            .windows(2)
            .all(|pair| place_of(&pair[0]) < place_of(&pair[1]));
        let inside = |entry: &Entry| (entry.1 as usize) < unknowns && entry.0 <= entry.1;
        if !ascending || !base.iter().chain(places).all(inside) {
            return Err(Error::Model);
        }
        let mut extra: Vec<(u32, u32)> = places.iter().map(place_of).collect();
        extra.sort_unstable();
        extra.dedup();
        let mut columns = vec![0usize; unknowns + 1];
        let mut rows = Vec::with_capacity(base.len() + extra.len());
        let mut values = Vec::with_capacity(base.len() + extra.len());
        let (mut next_base, mut next_extra) = (0, 0);
        // Every turn takes one entry of at least one of the two lists.
        while next_base < base.len() || next_extra < extra.len() {
            let from_base = base.get(next_base).map(place_of);
            let from_extra = extra.get(next_extra).copied();
            let base_first = match (from_base, from_extra) {
                (Some(left), Some(right)) => left <= right,
                (Some(_), None) => true,
                _ => false,
            };
            let place = if base_first { from_base } else { from_extra };
            let Some(place) = place else {
                break;
            };
            if from_extra == Some(place) {
                next_extra += 1;
            }
            let value = if base_first {
                next_base += 1;
                base[next_base - 1].2
            } else {
                0.0
            };
            columns[place.0 as usize + 1] += 1;
            rows.push(place.1 as usize);
            values.push(value);
        }
        for column in 0..unknowns {
            columns[column + 1] += columns[column];
        }
        let entries = rows.len();
        let shape = SymbolicSparseColMat::new_checked(unknowns, unknowns, columns, None, rows);
        let factors = factors::symbolic(shape.as_ref(), ordering)
            .ok_or(Error::SystemLimit { unknowns, entries })?;
        let plan = factors::plan_for(&factors, shape.as_ref());
        Ok(Pattern {
            shape,
            values,
            factors,
            plan,
        })
    }

    /// Number of places in the lower triangle.
    pub fn entries(&self) -> usize {
        self.values.len()
    }

    fn place(&self, column: usize, row: usize) -> Option<usize> {
        let shape = self.shape.as_ref();
        let range = shape.col_range(column);
        let first = range.start;
        let found = shape.row_idx()[range].binary_search(&row).ok()?;
        Some(first + found)
    }

    /// Values of the elements plus the added entries. Without a place for
    /// one of them there are no values.
    pub fn filled(&self, added: &[Entry]) -> Option<Vec<f64>> {
        let mut values = self.values.clone();
        for (column, row, value) in added {
            let place = self.place(*column as usize, *row as usize)?;
            values[place] += value;
        }
        Some(values)
    }

    /// Numeric factorisation of the values at the places of the pattern.
    pub fn factorise(&self, values: &[f64]) -> Result<Factors, Error> {
        let matrix = SparseColMatRef::new(self.shape.as_ref(), values);
        factors::numeric(&self.factors, self.plan.as_deref(), matrix)
    }
}
