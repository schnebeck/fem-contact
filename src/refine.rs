// fem-contact - src/refine.rs
// Iterative refinement of solves with a factor from single precision.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! A factor whose large supernodes came from single precision solves to
//! a few digits only. Conjugate gradients on the matrix in double
//! precision, with that factor as preconditioner, regain the full
//! accuracy in a few steps; they end when the residual is small against
//! the right-hand side.

use faer::prelude::*;
use faer::sparse::SparseColMat;
use faer::{MatMut, MatRef};
use rayon::prelude::*;

use crate::accel;

/// Most refinement steps.
const STEPS: usize = 12;

/// Residual against the right-hand side at which a full solve ends.
pub const FULL: f64 = 1e-10;

/// Columns per task of a parallel product.
const CHUNK: usize = 4096;

/// `y += A x` for the columns `columns` of the symmetric matrix given by
/// its lower triangle.
fn add_columns(
    lower: &SparseColMat<usize, f64>,
    columns: std::ops::Range<usize>,
    x: &[f64],
    y: &mut [f64],
) {
    let lower = lower.as_ref();
    for column in columns {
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

/// `y = A x`; in parallel every task sums its columns into its own vector.
fn product(lower: &SparseColMat<usize, f64>, x: &[f64], y: &mut [f64]) {
    let size = x.len();
    y.fill(0.0);
    if !accel::parallel_products() || size < 2 * CHUNK {
        add_columns(lower, 0..size, x, y);
        return;
    }
    let sum = (0..size.div_ceil(CHUNK))
        .into_par_iter()
        .fold(
            || vec![0.0; size],
            |mut part, chunk| {
                add_columns(
                    lower,
                    chunk * CHUNK..((chunk + 1) * CHUNK).min(size),
                    x,
                    &mut part,
                );
                part
            },
        )
        .reduce(
            || vec![0.0; size],
            |mut left, right| {
                left.iter_mut().zip(&right).for_each(|(a, b)| *a += b);
                left
            },
        );
    y.copy_from_slice(&sum);
}

fn largest(values: &[f64]) -> f64 {
    values.iter().fold(0.0, |top, value| top.max(value.abs()))
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Improves `solution` of `A x = given` by conjugate gradients on
/// `lower`, preconditioned with the inexact factor behind `precondition`,
/// until the residual is at most `goal` times the largest given value.
/// Returns the steps taken.
pub fn improve(
    lower: &SparseColMat<usize, f64>,
    given: &[f64],
    solution: &mut [f64],
    precondition: &dyn Fn(&mut Vec<f64>),
    goal: f64,
) -> usize {
    let size = given.len();
    let scale = largest(given).max(f64::MIN_POSITIVE);
    let mut residual = vec![0.0; size];
    product(lower, solution, &mut residual);
    for (left, &wanted) in residual.iter_mut().zip(given) {
        *left = wanted - *left;
    }
    let mut steps = 0;
    if largest(&residual) <= goal * scale {
        trace(steps, goal);
        return steps;
    }
    let mut direction = residual.clone();
    precondition(&mut direction);
    let mut rho = dot(&residual, &direction);
    let mut image = vec![0.0; size];
    while steps < STEPS && largest(&residual) > goal * scale && rho > 0.0 {
        product(lower, &direction, &mut image);
        let alpha = rho / dot(&direction, &image);
        for row in 0..size {
            solution[row] += alpha * direction[row];
            residual[row] -= alpha * image[row];
        }
        let mut search = residual.clone();
        precondition(&mut search);
        let next = dot(&residual, &search);
        let beta = next / rho;
        rho = next;
        for row in 0..size {
            direction[row] = search[row] + beta * direction[row];
        }
        steps += 1;
    }
    trace(steps, goal);
    steps
}

fn trace(steps: usize, goal: f64) {
    if std::env::var_os("FEM_CONTACT_TRACE").is_some() {
        eprintln!("fem-contact: refinement steps {steps} to {goal:.0e}");
    }
}

/// Solves every column of `right` to the residual `goal`, starting from
/// the substitution with the inexact factor.
pub fn solve(
    lower: &SparseColMat<usize, f64>,
    right: MatMut<'_, f64>,
    substitute: &dyn Fn(MatMut<'_, f64>),
    goal: f64,
) {
    let mut right = right;
    let size = right.nrows();
    let precondition =
        |values: &mut Vec<f64>| substitute(MatMut::from_column_major_slice_mut(values, size, 1));
    for column in 0..right.ncols() {
        let given: Vec<f64> = (0..size).map(|row| right[(row, column)]).collect();
        let mut solution = given.clone();
        precondition(&mut solution);
        improve(lower, &given, &mut solution, &precondition, goal);
        let solved = MatRef::from_column_major_slice(&solution, size, 1);
        right.rb_mut().col_mut(column).copy_from(solved.col(0));
    }
}
