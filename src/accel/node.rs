// fem-contact - src/accel/node.rs
// One supernode on the card, with the update in panels that overlap the scatter.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The card runs its calls in order but returns to the host as soon as a
//! product is queued; only the copy back waits for it. So the product of
//! the next panel is queued before the processor scatters the current one,
//! and both work at the same time. Two device panels and two host panels
//! take turns.

use std::ffi::c_void;

use super::{Device, Kernels, Ptr, PANEL_COLUMNS, PANEL_VALUES};

/// Host side of one panel; in single precision the card's values arrive
/// in `narrow` and are widened into `wide`.
struct Host {
    wide: Vec<f64>,
    narrow: Vec<f32>,
}

/// The device memory of one supernode and its layout.
struct Shape {
    lower: Ptr,
    rows: usize,
    cols: usize,
    below: usize,
    width: usize,
    single: bool,
}

impl Shape {
    fn columns(&self, first: usize) -> (usize, usize) {
        (first, (first + self.width).min(self.below))
    }

    /// Queues the product of the panel from column `first` into `u`.
    fn queue(&self, k: &dyn Kernels, first: usize, u: Ptr) -> bool {
        let (first, end) = self.columns(first);
        let height = self.below - first;
        let size = if self.single { 4 } else { 8 };
        let from = unsafe { self.lower.cast::<u8>().add(first * size) }.cast::<c_void>();
        let (wide, rows) = (end - first, self.rows);
        match self.single {
            true => k.gemm32(height, wide, self.cols, from, rows, from, rows, u, height),
            false => k.gemm(height, wide, self.cols, from, rows, from, rows, u, height),
        }
    }

    /// Waits for the panel from column `first` in `u` and copies it home.
    fn fetch(&self, k: &dyn Kernels, first: usize, u: Ptr, host: &mut Host) -> usize {
        let (first, end) = self.columns(first);
        let count = (self.below - first) * (end - first);
        if !self.single {
            return if k.download(host.wide.as_mut_ptr().cast(), u, count * 8) {
                count
            } else {
                0
            };
        }
        if !k.download(host.narrow.as_mut_ptr().cast(), u, count * 4) {
            return 0;
        }
        for (wide, &value) in host.wide[..count].iter_mut().zip(&host.narrow[..count]) {
            *wide = value as f64;
        }
        count
    }
}

impl Device {
    /// Factorises the supernode `block` (`rows` x `cols`, column-major):
    /// Cholesky of the top square, triangular solve of the rows below it.
    /// Then hands the update `L21 * L21^T` to `update` in panels of whole
    /// columns: first column, end column and the values from the first
    /// column's row down, column-major. With `single` the card computes in
    /// single precision. False when a call fails or a pivot is not
    /// positive; `block` then keeps an undefined state.
    pub fn supernode(
        &self,
        block: &mut [f64],
        rows: usize,
        cols: usize,
        single: bool,
        update: &mut dyn FnMut(usize, usize, &[f64]),
    ) -> bool {
        let mut buffers = self
            .buffers
            .lock()
            .unwrap_or_else(|poison| poison.into_inner());
        let size = if single { 4 } else { 8 };
        let bytes = block.len() * size;
        let Some(a) = self.reserve(&mut buffers.block, bytes) else {
            return false;
        };
        let k = self.kernels.as_ref();
        let below = rows - cols;
        let lower = unsafe { a.cast::<u8>().add(cols * size) }.cast::<c_void>();
        let ok = if single {
            let mut narrow: Vec<f32> = block.iter().map(|&value| value as f32).collect();
            let fine = k.upload(a, narrow.as_ptr().cast(), bytes)
                && k.potrf32(cols, a, rows)
                && (below == 0 || k.trsm32(below, cols, a, rows, lower, rows))
                && k.download(narrow.as_mut_ptr().cast(), a, bytes);
            for (wide, &value) in block.iter_mut().zip(&narrow) {
                *wide = value as f64;
            }
            fine
        } else {
            k.upload(a, block.as_ptr().cast(), bytes)
                && k.potrf(cols, a, rows)
                && (below == 0 || k.trsm(below, cols, a, rows, lower, rows))
                && k.download(block.as_mut_ptr().cast(), a, bytes)
        };
        if !ok || below == 0 {
            return ok;
        }
        let width = (PANEL_VALUES / below).clamp(1, below).min(PANEL_COLUMNS);
        let panel = below * width;
        let mut u = [std::ptr::null_mut(); 2];
        for (slot, at) in buffers.panels.iter_mut().zip(&mut u) {
            let Some(reserved) = self.reserve(slot, panel * size) else {
                return false;
            };
            *at = reserved;
        }
        let host = || Host {
            wide: vec![0.0; panel],
            narrow: if single { vec![0.0; panel] } else { Vec::new() },
        };
        let mut hosts = [host(), host()];
        let shape = Shape {
            lower,
            rows,
            cols,
            below,
            width,
            single,
        };
        if !shape.queue(k, 0, u[0]) {
            return false;
        }
        let mut count = shape.fetch(k, 0, u[0], &mut hosts[0]);
        let (mut first, mut turn) = (0, 0);
        while first < below {
            if count == 0 {
                return false;
            }
            let (_, end) = shape.columns(first);
            let next = end < below;
            if next && !shape.queue(k, end, u[1 - turn]) {
                return false;
            }
            update(first, end, &hosts[turn].wide[..count]);
            if next {
                count = shape.fetch(k, end, u[1 - turn], &mut hosts[1 - turn]);
            }
            first = end;
            turn = 1 - turn;
        }
        true
    }
}
