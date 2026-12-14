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
//! (the default) tries HIP and then CUDA and uses a card only for
//! systems whose large supernodes hold enough work, `hip` or `cuda` only that one,
//! `cpu` uses the own supernodal factorisation without a card and `off`
//! leaves the factorisation to `faer`.

#[cfg(feature = "accel")]
mod cuda;
#[cfg(feature = "accel")]
mod cuda_calls;
#[cfg(feature = "accel")]
mod hip;
#[cfg(feature = "accel")]
mod hip_calls;

use std::ffi::c_void;
use std::sync::atomic::{AtomicU8, Ordering};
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
    fn gemm(
        &self,
        m: usize,
        n: usize,
        k: usize,
        a: Ptr,
        lda: usize,
        b: Ptr,
        ldb: usize,
        c: Ptr,
        ldc: usize,
    ) -> bool;
    /// `potrf` in single precision.
    fn potrf32(&self, n: usize, a: Ptr, lda: usize) -> bool;
    /// `trsm` in single precision.
    fn trsm32(&self, m: usize, n: usize, l: Ptr, ldl: usize, b: Ptr, ldb: usize) -> bool;
    /// `gemm` in single precision.
    #[allow(clippy::too_many_arguments)]
    fn gemm32(
        &self,
        m: usize,
        n: usize,
        k: usize,
        a: Ptr,
        lda: usize,
        b: Ptr,
        ldb: usize,
        c: Ptr,
        ldc: usize,
    ) -> bool;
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
        let buffers = Mutex::new(Buffers {
            block: none,
            panel: none,
        });
        Device {
            name,
            kernels,
            buffers,
        }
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
        let k = &self.kernels;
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
        let Some(u) = self.reserve(&mut buffers.panel, below * width * size) else {
            return false;
        };
        let mut host = vec![0.0f64; below * width];
        let mut narrow = if single {
            vec![0.0f32; below * width]
        } else {
            Vec::new()
        };
        let mut first = 0;
        while first < below {
            let end = (first + width).min(below);
            let height = below - first;
            let from = unsafe { lower.cast::<u8>().add(first * size) }.cast::<c_void>();
            let count = height * (end - first);
            let fine = if single {
                let fine = k.gemm32(height, end - first, cols, from, rows, from, rows, u, height)
                    && k.download(narrow.as_mut_ptr().cast(), u, count * 4);
                for (wide, &value) in host[..count].iter_mut().zip(&narrow[..count]) {
                    *wide = value as f64;
                }
                fine
            } else {
                k.gemm(height, end - first, cols, from, rows, from, rows, u, height)
                    && k.download(host.as_mut_ptr().cast(), u, count * 8)
            };
            if !fine {
                return false;
            }
            update(first, end, &host[..count]);
            first = end;
        }
        true
    }
}

static DEVICE: OnceLock<Option<Device>> = OnceLock::new();
static CARD: AtomicU8 = AtomicU8::new(UNSET);
static PARALLEL: AtomicU8 = AtomicU8::new(UNSET);
static NARROW: AtomicU8 = AtomicU8::new(UNSET);

const UNSET: u8 = 2;

/// A switch whose first value comes from the environment variable `name`
/// (`0` or `1`), else from `default`.
fn switch(slot: &AtomicU8, name: &str, default: bool) -> bool {
    let value = slot.load(Ordering::Relaxed);
    if value != UNSET {
        return value == 1;
    }
    let chosen = std::env::var(name).map_or(default, |text| text.trim() == "1");
    slot.store(u8::from(chosen), Ordering::Relaxed);
    chosen
}

/// Lets the factorisation use a card or keeps it on the processor.
pub fn set_card(enabled: bool) {
    CARD.store(u8::from(enabled), Ordering::Relaxed);
}

/// Spreads the matrix-vector products of the refined solves over all
/// threads, or keeps them on one.
pub fn set_parallel_products(enabled: bool) {
    PARALLEL.store(u8::from(enabled), Ordering::Relaxed);
}

/// True when the refined solves spread their matrix-vector products;
/// `FEM_CONTACT_PARALLEL_PRODUCTS` gives the first value.
pub fn parallel_products() -> bool {
    switch(&PARALLEL, "FEM_CONTACT_PARALLEL_PRODUCTS", false)
}

/// Lets the processor compute the large supernodes of large systems in
/// single precision; the solves then refine the result.
pub fn set_processor_single(enabled: bool) {
    NARROW.store(u8::from(enabled), Ordering::Relaxed);
}

/// True when the processor computes large supernodes in single precision;
/// `FEM_CONTACT_PROCESSOR_SINGLE` gives the first value.
pub fn processor_single() -> bool {
    switch(&NARROW, "FEM_CONTACT_PROCESSOR_SINGLE", false)
}

/// The outcome of the search for a card once it has run: the name of
/// the card or none; `None` while nobody has looked yet.
pub fn known() -> Option<Option<String>> {
    DEVICE
        .get()
        .map(|found| found.as_ref().map(|device| device.name().to_string()))
}

/// Name of the card that the factorisation can use, whether it is
/// switched on or not. The first call opens the libraries.
pub fn found() -> Option<String> {
    opened().map(|device| device.name().to_string())
}

fn choice() -> String {
    std::env::var("FEM_CONTACT_ACCEL")
        .unwrap_or_else(|_| "auto".into())
        .to_ascii_lowercase()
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

/// The card in use, opened on the first call; none while switched off.
pub fn device() -> Option<&'static Device> {
    opened().filter(|_| switch(&CARD, "FEM_CONTACT_CARD", true))
}

fn opened() -> Option<&'static Device> {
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

/// True when the card computes in single precision; the solves then
/// refine the result. `FEM_CONTACT_ACCEL_DOUBLE` keeps double precision.
pub fn single() -> bool {
    std::env::var_os("FEM_CONTACT_ACCEL_DOUBLE").is_none()
}

/// True when the own supernodal factorisation runs without a card.
pub fn processor_only() -> bool {
    choice() == "cpu"
}

/// True when the own supernodal factorisation runs, with or without card.
pub fn own_factorisation() -> bool {
    processor_only() || processor_single() || device().is_some()
}
