// fem-contact - src/refine.rs
// Iterative refinement of solves with a factor from single precision.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! A factor whose large supernodes came from single precision solves to
//! about seven digits. The residual `b - A x` in double precision, solved
//! with the same factor and added to `x`, gains about seven digits per
//! step; the steps end when the residual is small against `b`.

use faer::prelude::*;
use faer::sparse::SparseColMat;
use faer::{MatMut, MatRef};

/// Most refinement steps.
const STEPS: usize = 5;

/// Residual against the right-hand side at which the steps end.
const ENOUGH: f64 = 1e-10;

/// `y = A x` for the symmetric matrix given by its lower triangle.
fn product(lower: &SparseColMat<usize, f64>, x: &[f64], y: &mut [f64]) {
    y.fill(0.0);
    let lower = lower.as_ref();
    for column in 0..lower.ncols() {
        let rows = lower.symbolic().row_idx_of_col_raw(column);
        let values = lower.val_of_col(column);
        for (&row, &value) in rows.iter().zip(values) {
            y[row] += value * x[column];
            if row != column {
                y[column] += value * x[row];
            }
        }
    }
}

fn largest(values: &[f64]) -> f64 {
    values.iter().fold(0.0, |top, value| top.max(value.abs()))
}

/// Solves every column of `right` with `substitute` and refines it
/// against `lower`.
pub fn solve(
    lower: &SparseColMat<usize, f64>,
    right: MatMut<'_, f64>,
    substitute: &dyn Fn(MatMut<'_, f64>),
) {
    let mut right = right;
    let size = right.nrows();
    let mut steps = 0;
    for column in 0..right.ncols() {
        let given: Vec<f64> = (0..size).map(|row| right[(row, column)]).collect();
        let mut solution = given.clone();
        substitute(MatMut::from_column_major_slice_mut(&mut solution, size, 1));
        let mut residual = vec![0.0; size];
        let scale = largest(&given).max(f64::MIN_POSITIVE);
        for _ in 0..STEPS {
            product(lower, &solution, &mut residual);
            for (left, &wanted) in residual.iter_mut().zip(&given) {
                *left = wanted - *left;
            }
            if largest(&residual) <= ENOUGH * scale {
                break;
            }
            substitute(MatMut::from_column_major_slice_mut(&mut residual, size, 1));
            for (value, &change) in solution.iter_mut().zip(&residual) {
                *value += change;
            }
            steps += 1;
        }
        let solved = MatRef::from_column_major_slice(&solution, size, 1);
        right.rb_mut().col_mut(column).copy_from(solved.col(0));
    }
    if std::env::var_os("FEM_CONTACT_TRACE").is_some() {
        eprintln!("fem-contact: refinement steps {steps}");
    }
}
