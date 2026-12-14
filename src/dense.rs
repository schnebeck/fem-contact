// fem-contact - src/dense.rs
// Dense work of one supernode on the processor, in double or single precision.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! Cholesky of the square top of a supernode, triangular solve of the rows
//! below it and the update `L21 * L21^T` in panels of columns, of which only
//! the lower part is computed. In single precision the block is copied to
//! `f32` and back, and every panel reaches the caller in `f64`.

use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::cholesky::llt::factor::{
    cholesky_in_place, cholesky_in_place_scratch, LltRegularization,
};
use faer::linalg::matmul::matmul;
use faer::linalg::matmul::triangular::{self, BlockStructure};
use faer::linalg::triangular_solve::solve_lower_triangular_in_place;
use faer::prelude::*;
use faer::traits::{ComplexField, RealField};
use faer::{get_global_parallelism, Accum, MatMut, MatRef, Par};

use crate::error::Error;

/// Supernodes with at least this many flops use all threads.
const PARALLEL_FLOPS: f64 = 1e6;

/// Panel of an update, in values.
const PANEL_VALUES: usize = 1 << 22;

/// Widest panel of an update, in columns.
const PANEL_COLUMNS: usize = 512;

/// Works off the supernode `block` (`height` x `width`, column-major) and
/// hands its update to `update`; with `single` in single precision.
pub fn processor(
    block: &mut [f64],
    height: usize,
    width: usize,
    flops: f64,
    single: bool,
    update: &mut dyn FnMut(usize, usize, &[f64]),
) -> Result<(), Error> {
    let par = if flops >= PARALLEL_FLOPS {
        get_global_parallelism()
    } else {
        Par::Seq
    };
    if !single {
        return dense(block, height, width, par, 1.0, update);
    }
    let mut narrow: Vec<f32> = block.iter().map(|&value| value as f32).collect();
    let mut wide = Vec::new();
    let mut widen = |first: usize, end: usize, panel: &[f32]| {
        wide.clear();
        wide.extend(panel.iter().map(|&value| value as f64));
        update(first, end, &wide);
    };
    dense(&mut narrow, height, width, par, 1.0f32, &mut widen)?;
    for (value, &narrowed) in block.iter_mut().zip(&narrow) {
        *value = narrowed as f64;
    }
    Ok(())
}

fn dense<T: ComplexField<Real = T> + RealField + Copy>(
    block: &mut [T],
    height: usize,
    width: usize,
    par: Par,
    one: T,
    update: &mut dyn FnMut(usize, usize, &[T]),
) -> Result<(), Error> {
    let below = height - width;
    let mut whole = MatMut::from_column_major_slice_mut(block, height, width);
    let (mut top, mut bottom) = whole.rb_mut().split_at_row_mut(width);
    let scratch = cholesky_in_place_scratch::<T>(width, par, Default::default());
    let mut buffer = MemBuffer::try_new(scratch).map_err(|_| Error::NotHeld)?;
    let regularization = LltRegularization::default();
    let stack = MemStack::new(&mut buffer);
    cholesky_in_place(top.rb_mut(), regularization, par, stack, Default::default())
        .map_err(|_| Error::NotHeld)?;
    if below == 0 {
        return Ok(());
    }
    solve_lower_triangular_in_place(top.rb(), bottom.rb_mut().transpose_mut(), par);
    let lower: MatRef<'_, T> = bottom.rb();
    let span = (PANEL_VALUES / below).clamp(1, below).min(PANEL_COLUMNS);
    let mut panel = vec![T::zero_impl(); below * span];
    let mut first = 0;
    while first < below {
        let end = (first + span).min(below);
        let (tall, wide) = (below - first, end - first);
        let values = &mut panel[..tall * wide];
        let target = MatMut::from_column_major_slice_mut(values, tall, wide);
        let (square, rest) = target.split_at_row_mut(wide);
        let right = lower.subrows(first, wide).transpose();
        let full = BlockStructure::Rectangular;
        let left = lower.subrows(first, wide);
        let lower_part = BlockStructure::TriangularLower;
        triangular::matmul(
            square,
            lower_part,
            Accum::Replace,
            left,
            full,
            right,
            full,
            one,
            par,
        );
        let tail = lower.subrows(end, below - end);
        matmul(rest, Accum::Replace, tail, right, one, par);
        update(first, end, values);
        first = end;
    }
    Ok(())
}
