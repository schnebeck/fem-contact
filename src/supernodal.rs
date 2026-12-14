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

use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::cholesky::llt::factor::{
    cholesky_in_place, cholesky_in_place_scratch, LltRegularization,
};
use faer::linalg::matmul::matmul;
use faer::linalg::matmul::triangular::{self, BlockStructure};
use faer::linalg::triangular_solve::solve_lower_triangular_in_place;
use faer::prelude::*;
use faer::sparse::linalg::cholesky::{SymbolicCholesky, SymbolicCholeskyRaw};
use faer::sparse::SymbolicSparseColMatRef;
use faer::{get_global_parallelism, Accum, MatMut, MatRef, Par};

use crate::accel::Device;
use crate::error::Error;
use crate::update::scatter;

/// Supernodes with at least this many flops go to the card.
const DEVICE_FLOPS: f64 = 2e8;

/// A card pays off when its supernodes hold at least this many flops.
const CARD_WORTH: f64 = 1e12;

/// Supernodes with at least this many flops use all threads.
const PARALLEL_FLOPS: f64 = 1e6;

/// Panel of an update on the processor, in values.
const PANEL_VALUES: usize = 1 << 22;

/// Widest panel of an update, in columns.
const PANEL_COLUMNS: usize = 512;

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
    /// places of the plan's lower triangle; with `single` the card computes
    /// its supernodes in single precision.
    pub fn factorise(
        &self,
        values: &[f64],
        device: Option<&Device>,
        single: bool,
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
                    processor(block, height, width, flops, &mut update)?;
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

fn processor(
    block: &mut [f64],
    height: usize,
    width: usize,
    flops: f64,
    update: &mut dyn FnMut(usize, usize, &[f64]),
) -> Result<(), Error> {
    let par = if flops >= PARALLEL_FLOPS {
        get_global_parallelism()
    } else {
        Par::Seq
    };
    let below = height - width;
    let mut whole = MatMut::from_column_major_slice_mut(block, height, width);
    let (mut top, mut bottom) = whole.rb_mut().split_at_row_mut(width);
    let scratch = cholesky_in_place_scratch::<f64>(width, par, Default::default());
    let mut buffer = MemBuffer::try_new(scratch).map_err(|_| Error::NotHeld)?;
    let regularization = LltRegularization::default();
    cholesky_in_place(
        top.rb_mut(),
        regularization,
        par,
        MemStack::new(&mut buffer),
        Default::default(),
    )
    .map_err(|_| Error::NotHeld)?;
    if below == 0 {
        return Ok(());
    }
    solve_lower_triangular_in_place(top.rb(), bottom.rb_mut().transpose_mut(), par);
    let lower: MatRef<'_, f64> = bottom.rb();
    let span = (PANEL_VALUES / below).clamp(1, below).min(PANEL_COLUMNS);
    let mut panel = vec![0.0; below * span];
    let mut first = 0;
    while first < below {
        let end = (first + span).min(below);
        let tall = below - first;
        let values = &mut panel[..tall * (end - first)];
        let wide = end - first;
        let target = MatMut::from_column_major_slice_mut(values, tall, wide);
        let (square, rest) = target.split_at_row_mut(wide);
        let right = lower.subrows(first, wide).transpose();
        triangular::matmul(
            square,
            BlockStructure::TriangularLower,
            Accum::Replace,
            lower.subrows(first, wide),
            BlockStructure::Rectangular,
            right,
            BlockStructure::Rectangular,
            1.0,
            par,
        );
        matmul(
            rest,
            Accum::Replace,
            lower.subrows(end, below - end),
            right,
            1.0,
            par,
        );
        update(first, end, values);
        first = end;
    }
    Ok(())
}
