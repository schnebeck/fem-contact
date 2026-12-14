// fem-contact - src/supernodal.rs
// Own numeric supernodal Cholesky factorisation in the layout of faer.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The symbolic factorisation of `faer` fixes the supernodes and the
//! places of their values; this module fills the values in the same
//! layout, so the solves of `faer` use them unchanged. The supernodes are
//! worked off in their order: Cholesky of the square top, triangular solve
//! of the rows below, then the update `L21 * L21^T` is subtracted from the
//! later supernodes it touches. Large supernodes go to a graphics card
//! when one is open; the update reaches the host in panels of columns.

use std::time::Instant;

use faer::sparse::linalg::cholesky::{SymbolicCholesky, SymbolicCholeskyRaw};
use faer::sparse::SymbolicSparseColMatRef;

use crate::accel::Device;
use crate::dense::processor;
use crate::error::Error;
use crate::update::scatter;

/// Supernodes with at least this many flops go to the card or, when it
/// is chosen, to single precision on the processor.
const DEVICE_FLOPS: f64 = 2e8;

/// A card pays off when its supernodes hold at least this many flops.
const CARD_WORTH: f64 = 1e12;

/// Supernodes, their rows and where the values of the matrix go.
#[derive(Debug, Clone)]
pub struct Plan {
    pub(crate) begin: Vec<usize>,
    pub(crate) rows_at: Vec<usize>,
    pub(crate) rows: Vec<usize>,
    pub(crate) values_at: Vec<usize>,
    pub(crate) owner: Vec<u32>,
    map: Vec<usize>,
}

impl Plan {
    /// Plan for the lower triangle `lower` of the matrix whose symbolic
    /// factorisation is `symbolic`; `None` for a simplicial one.
    pub fn new(
        symbolic: &SymbolicCholesky<usize>,
        lower: SymbolicSparseColMatRef<'_, usize>,
    ) -> Option<Plan> {
        let SymbolicCholeskyRaw::Supernodal(nodes) = symbolic.raw() else {
            return None;
        };
        let count = nodes.n_supernodes();
        let mut begin = nodes.supernode_begin().to_vec();
        begin.push(nodes.supernode_end()[count - 1]);
        let values_at = nodes.col_ptr_for_val().to_vec();
        let row_ptr = nodes.col_ptr_for_row_idx();
        let mut rows_at = vec![0];
        let mut rows = Vec::new();
        let mut owner = vec![0u32; lower.ncols()];
        for node in 0..count {
            let width = begin[node + 1] - begin[node];
            let height = (values_at[node + 1] - values_at[node]) / width;
            rows.extend_from_slice(&nodes.row_idx()[row_ptr[node]..][..height - width]);
            rows_at.push(rows.len());
            owner[begin[node]..begin[node + 1]].fill(node as u32);
        }
        let mut plan = Plan {
            begin,
            rows_at,
            rows,
            values_at,
            owner,
            map: Vec::new(),
        };
        let inverse: Vec<usize> = match symbolic.perm() {
            Some(perm) => perm.arrays().1.to_vec(),
            None => (0..lower.ncols()).collect(),
        };
        for column in 0..lower.ncols() {
            for &row in lower.row_idx_of_col_raw(column) {
                let (a, b) = (inverse[row], inverse[column]);
                plan.map.push(plan.place(a.max(b), a.min(b)));
            }
        }
        Some(plan)
    }

    /// Index in the values of the factor of the entry (`row`, `column`).
    pub(crate) fn place(&self, row: usize, column: usize) -> usize {
        let node = self.owner[column] as usize;
        let (first, end) = (self.begin[node], self.begin[node + 1]);
        let local = if row < end {
            row - first
        } else {
            let pattern = &self.rows[self.rows_at[node]..self.rows_at[node + 1]];
            end - first + pattern.binary_search(&row).expect("row in the pattern")
        };
        self.values_at[node] + (column - first) * self.height(node) + local
    }

    /// True when the supernodes large enough for a card hold enough work
    /// to make up for the copies.
    pub fn worth_a_card(&self) -> bool {
        let flops: f64 = (0..self.begin.len() - 1)
            .map(|node| {
                let width = (self.begin[node + 1] - self.begin[node]) as f64;
                let below = self.height(node) as f64 - width;
                width * width * (width / 3.0 + below) + below * below * width
            })
            .filter(|&flops| flops >= DEVICE_FLOPS)
            .sum();
        flops >= CARD_WORTH
    }

    pub(crate) fn height(&self, node: usize) -> usize {
        self.begin[node + 1] - self.begin[node] + self.rows_at[node + 1] - self.rows_at[node]
    }

    /// Values of the factor of the matrix with the values `values` at the
    /// places of the plan's lower triangle. With `single` the card computes
    /// its supernodes in single precision, with `processor_single` the
    /// processor its large ones.
    pub fn factorise(
        &self,
        values: &[f64],
        device: Option<&Device>,
        single: bool,
        processor_single: bool,
    ) -> Result<Vec<f64>, Error> {
        let mut factor = vec![0.0; *self.values_at.last().unwrap_or(&0)];
        for (&place, &value) in self.map.iter().zip(values) {
            factor[place] += value;
        }
        let mut relative = Vec::new();
        let mut spent = [0.0f64; 3];
        let mut count = 0usize;
        for node in 0..self.begin.len() - 1 {
            let width = self.begin[node + 1] - self.begin[node];
            let height = self.height(node);
            let below = height - width;
            let (_, tail) = factor.split_at_mut(self.values_at[node]);
            let (block, later) = tail.split_at_mut(height * width);
            let flops = (width * width) as f64 * (width as f64 / 3.0 + below as f64)
                + (below * below * width) as f64;
            let clock = Instant::now();
            let mut update = |first: usize, end: usize, panel: &[f64]| {
                let clock = Instant::now();
                scatter(self, node, first, end, panel, later, &mut relative);
                spent[2] += clock.elapsed().as_secs_f64();
            };
            match device {
                Some(card) if flops >= DEVICE_FLOPS => {
                    if !card.supernode(block, height, width, single, &mut update) {
                        return Err(Error::NotHeld);
                    }
                    spent[0] += clock.elapsed().as_secs_f64();
                    count += 1;
                }
                _ => {
                    let narrow = processor_single && flops >= DEVICE_FLOPS;
                    processor(block, height, width, flops, narrow, &mut update)?;
                    spent[1] += clock.elapsed().as_secs_f64();
                }
            }
        }
        if std::env::var_os("FEM_CONTACT_TRACE").is_some() {
            let [card, host, scattered] = spent;
            eprintln!("fem-contact: own factor: card {count} nodes {card:.2} s, processor {host:.2} s, scatter within both {scattered:.2} s");
        }
        Ok(factor)
    }
}
