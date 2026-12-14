// fem-contact - src/accel/mod.rs
// Graphics cards as optional helpers of the sparse Cholesky factorisation.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The libraries of a graphics card are opened while the program runs:
//! HIP with rocBLAS and rocSOLVER for AMD cards, the CUDA runtime with
//! cuBLAS and cuSOLVER for NVIDIA cards. Nothing of them is needed to
//! build or to start the program; without them the processor does all
//! the work. The environment variable `FEM_CONTACT_ACCEL` chooses: `auto`
//! (the default) tries HIP and then CUDA, `hip` or `cuda` only that one,
//! `cpu` uses the own supernodal factorisation without a card and `off`
//! leaves the factorisation to `faer`.

#[cfg(feature = "accel")]
mod cuda;
#[cfg(feature = "accel")]
mod hip;

use std::ffi::c_void;
use std::sync::{Mutex, OnceLock};

/// Device memory address.
pub type Ptr = *mut c_void;

/// The calls a card offers, in the column-major layout of BLAS.
pub trait Kernels: Send + Sync {
    /// Reserves `bytes` of device memory.
    fn alloc(&self, bytes: usize) -> Option<Ptr>;
    /// Gives device memory back.
    fn free(&self, at: Ptr);
    /// Copies `bytes` from host to device.
    fn upload(&self, to: Ptr, from: *const c_void, bytes: usize) -> bool;
    /// Copies `bytes` from device to host.
    fn download(&self, to: *mut c_void, from: Ptr, bytes: usize) -> bool;
    /// Cholesky factor of the lower `n` x `n` matrix at `a`; false when
    /// the matrix is not positive definite or the call fails.
    fn potrf(&self, n: usize, a: Ptr, lda: usize) -> bool;
    /// `B := B * L^-T` with the lower triangle `L` (`n` x `n`) and `B` (`m` x `n`).
    fn trsm(&self, m: usize, n: usize, l: Ptr, ldl: usize, b: Ptr, ldb: usize) -> bool;
    /// `C := A * B^T` with `A` (`m` x `k`), `B` (`n` x `k`) and `C` (`m` x `n`).
    #[allow(clippy::too_many_arguments)]
    fn gemm(&self, m: usize, n: usize, k: usize, a: Ptr, lda: usize, b: Ptr, ldb: usize, c: Ptr, ldc: usize) -> bool;
}

/// Device buffers that grow with the largest supernode.
struct Buffers {
    block: (Ptr, usize),
    panel: (Ptr, usize),
}

// SAFETY: device addresses are plain numbers to the host; the mutex of the
// owning `Device` serialises every use.
unsafe impl Send for Buffers {}

/// An opened graphics card.
pub struct Device {
    name: String,
    kernels: Box<dyn Kernels>,
    buffers: Mutex<Buffers>,
}

/// Largest panel of an update in values, about 512 MB.
pub const PANEL_VALUES: usize = 1 << 26;

/// Widest panel of an update, in columns; narrow panels waste little on
/// the upper triangle that the product computes in vain.
pub const PANEL_COLUMNS: usize = 2048;

impl Device {
    fn new(name: String, kernels: Box<dyn Kernels>) -> Device {
        let none = (std::ptr::null_mut(), 0);
        let buffers = Mutex::new(Buffers { block: none, panel: none });
        Device { name, kernels, buffers }
    }

    /// Name of the library family and the card.
    pub fn name(&self) -> &str {
        &self.name
    }

    fn reserve(&self, slot: &mut (Ptr, usize), bytes: usize) -> Option<Ptr> {
        if slot.1 < bytes {
            if !slot.0.is_null() {
                self.kernels.free(slot.0);
            }
            *slot = (std::ptr::null_mut(), 0);
            let at = self.kernels.alloc(bytes)?;
            *slot = (at, bytes);
        }
        Some(slot.0)
    }

    /// Factorises the supernode `block` (`rows` x `cols`, column-major):
    /// Cholesky of the top square, triangular solve of the rows below it.
    /// Then hands the update `L21 * L21^T` to `update` in panels of whole
    /// columns: first column, end column and the values from the first
    /// column's row down, column-major. False when a call fails or a pivot
    /// is not positive; `block` then keeps an undefined state.
    pub fn supernode(&self, block: &mut [f64], rows: usize, cols: usize, update: &mut dyn FnMut(usize, usize, &[f64])) -> bool {
        let mut buffers = self.buffers.lock().unwrap_or_else(|poison| poison.into_inner());
        let bytes = std::mem::size_of_val(block);
        let Some(a) = self.reserve(&mut buffers.block, bytes) else {
            return false;
        };
        let k = &self.kernels;
        let below = rows - cols;
        let lower = unsafe { a.cast::<f64>().add(cols) }.cast::<c_void>();
        let ok = k.upload(a, block.as_ptr().cast(), bytes)
            && k.potrf(cols, a, rows)
            && (below == 0 || k.trsm(below, cols, a, rows, lower, rows))
            && k.download(block.as_mut_ptr().cast(), a, bytes);
        if !ok || below == 0 {
            return ok;
        }
        let width = (PANEL_VALUES / below).clamp(1, below).min(PANEL_COLUMNS);
        let Some(u) = self.reserve(&mut buffers.panel, below * width * 8) else {
            return false;
        };
        let mut host = vec![0.0f64; below * width];
        let mut first = 0;
        while first < below {
            let end = (first + width).min(below);
            let height = below - first;
            let from = unsafe { lower.cast::<f64>().add(first) }.cast::<c_void>();
            let values = &mut host[..height * (end - first)];
            let fine = k.gemm(height, end - first, cols, from, rows, from, rows, u, height)
                && k.download(values.as_mut_ptr().cast(), u, values.len() * 8);
            if !fine {
                return false;
            }
            update(first, end, values);
            first = end;
        }
        true
    }
}

static DEVICE: OnceLock<Option<Device>> = OnceLock::new();
static OWN: OnceLock<bool> = OnceLock::new();

fn choice() -> String {
    std::env::var("FEM_CONTACT_ACCEL").unwrap_or_else(|_| "auto".into()).to_ascii_lowercase()
}

#[cfg(feature = "accel")]
fn open(wanted: &str) -> Option<Device> {
    match wanted {
        "hip" => hip::open(),
        "cuda" => cuda::open(),
        "auto" => hip::open().or_else(cuda::open),
        _ => None,
    }
}

#[cfg(not(feature = "accel"))]
fn open(_wanted: &str) -> Option<Device> {
    None
}

/// The card in use, opened on the first call.
pub fn device() -> Option<&'static Device> {
    DEVICE
        .get_or_init(|| {
            let wanted = choice();
            let found = open(&wanted);
            if let Some(device) = &found {
                if std::env::var_os("FEM_CONTACT_TRACE").is_some() {
                    eprintln!("fem-contact: accelerator {}", device.name());
                }
            }
            found
        })
        .as_ref()
}

/// True when the own supernodal factorisation runs, with or without card.
pub fn own_factorisation() -> bool {
    *OWN.get_or_init(|| choice() == "cpu" || device().is_some())
}
