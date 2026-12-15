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

/// Most refinement steps.
const STEPS: usize = 12;

/// Residual against the right-hand side at which the steps end. At 1e-12
/// the results of a contact analysis with 726 000 unknowns match the
/// double precision factorisation in every printed digit, for about one
/// step more than 1e-10 needs.
const ENOUGH: f64 = 1e-12;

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

/// `y = A x`.
fn product(lower: &SparseColMat<usize, f64>, x: &[f64], y: &mut [f64]) {
    y.fill(0.0);
    add_columns(lower, 0..x.len(), x, y);
}

fn largest(values: &[f64]) -> f64 {
    values.iter().fold(0.0, |top, value| top.max(value.abs()))
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Solves every column of `right` by conjugate gradients on `lower`,
/// preconditioned with the inexact factor behind `substitute`.
pub fn solve(
    lower: &SparseColMat<usize, f64>,
    right: MatMut<'_, f64>,
    substitute: &dyn Fn(MatMut<'_, f64>),
) {
    let mut right = right;
    let size = right.nrows();
    let precondition =
        |values: &mut Vec<f64>| substitute(MatMut::from_column_major_slice_mut(values, size, 1));
    let mut steps = 0;
    for column in 0..right.ncols() {
        let given: Vec<f64> = (0..size).map(|row| right[(row, column)]).collect();
        let scale = largest(&given).max(f64::MIN_POSITIVE);
        let mut solution = given.clone();
        precondition(&mut solution);
        let mut residual = vec![0.0; size];
        product(lower, &solution, &mut residual);
        for (left, &wanted) in residual.iter_mut().zip(&given) {
            *left = wanted - *left;
        }
        let mut direction = residual.clone();
        precondition(&mut direction);
        let mut rho = dot(&residual, &direction);
        let mut image = vec![0.0; size];
        for _ in 0..STEPS {
            if largest(&residual) <= ENOUGH * scale || rho <= 0.0 {
                break;
            }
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
        let solved = MatRef::from_column_major_slice(&solution, size, 1);
        right.rb_mut().col_mut(column).copy_from(solved.col(0));
    }
    if std::env::var_os("FEM_CONTACT_TRACE").is_some() {
        eprintln!("fem-contact: refinement steps {steps}");
    }
}
