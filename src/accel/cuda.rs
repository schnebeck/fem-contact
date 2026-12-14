// fem-contact - src/accel/cuda.rs
// NVIDIA cards through the CUDA runtime, cuBLAS and cuSOLVER, opened at run time.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use std::ffi::c_void;
use std::sync::Mutex;

use libloading::Library;

use super::hip::first;
use super::{Device, Kernels, Ptr};

type Handle = *mut c_void;

const RUNTIME: &[&str] = &[
    "libcudart.so",
    "libcudart.so.13",
    "libcudart.so.12",
    "cudart64_13.dll",
    "cudart64_12.dll",
];
const BLAS: &[&str] = &[
    "libcublas.so",
    "libcublas.so.13",
    "libcublas.so.12",
    "cublas64_13.dll",
    "cublas64_12.dll",
];
const SOLVER: &[&str] = &[
    "libcusolver.so",
    "libcusolver.so.12",
    "libcusolver.so.11",
    "cusolver64_12.dll",
    "cusolver64_11.dll",
];

/// Variables that name the folder of an installed CUDA toolkit.
const HOMES: &[&str] = &["CUDA_PATH", "CUDA_HOME"];

// cuBLAS enumerations.
const NONE: i32 = 0;
const TRANSPOSE: i32 = 1;
const LOWER: i32 = 0;
const NON_UNIT: i32 = 0;
const RIGHT: i32 = 1;

type Trsm32 = unsafe extern "C" fn(
    Handle,
    i32,
    i32,
    i32,
    i32,
    i32,
    i32,
    *const f32,
    Ptr,
    i32,
    Ptr,
    i32,
) -> i32;
type Gemm32 = unsafe extern "C" fn(
    Handle,
    i32,
    i32,
    i32,
    i32,
    i32,
    *const f32,
    Ptr,
    i32,
    Ptr,
    i32,
    *const f32,
    Ptr,
    i32,
) -> i32;
type Trsm = unsafe extern "C" fn(
    Handle,
    i32,
    i32,
    i32,
    i32,
    i32,
    i32,
    *const f64,
    Ptr,
    i32,
    Ptr,
    i32,
) -> i32;
type Gemm = unsafe extern "C" fn(
    Handle,
    i32,
    i32,
    i32,
    i32,
    i32,
    *const f64,
    Ptr,
    i32,
    Ptr,
    i32,
    *const f64,
    Ptr,
    i32,
) -> i32;
type Potrf = unsafe extern "C" fn(Handle, i32, i32, Ptr, i32, Ptr, i32, Ptr) -> i32;
type PotrfSize = unsafe extern "C" fn(Handle, i32, i32, Ptr, i32, *mut i32) -> i32;

struct Cuda {
    malloc: unsafe extern "C" fn(*mut Ptr, usize) -> i32,
    free: unsafe extern "C" fn(Ptr) -> i32,
    memcpy: unsafe extern "C" fn(Ptr, *const c_void, usize, i32) -> i32,
    trsm: Trsm,
    gemm: Gemm,
    trsm32: Trsm32,
    gemm32: Gemm32,
    potrf: Potrf,
    potrf_size: PotrfSize,
    potrf32: Potrf,
    potrf32_size: PotrfSize,
    blas: Handle,
    solver: Handle,
    info: Ptr,
    work: Mutex<(usize, usize)>,
    _libraries: [Library; 3],
}

// SAFETY: the handles are used under the mutex of the owning device.
unsafe impl Send for Cuda {}
unsafe impl Sync for Cuda {}

macro_rules! symbol {
    ($library:expr, $name:literal) => {
        *unsafe { $library.get($name) }.ok()?
    };
}

pub(super) fn open() -> Option<Device> {
    let runtime = first(RUNTIME, HOMES)?;
    let blas = first(BLAS, HOMES)?;
    let solver = first(SOLVER, HOMES)?;
    let count: unsafe extern "C" fn(*mut i32) -> i32 = symbol!(runtime, b"cudaGetDeviceCount\0");
    let mut cards = 0;
    if unsafe { count(&mut cards) } != 0 || cards < 1 {
        return None;
    }
    let blas_create: unsafe extern "C" fn(*mut Handle) -> i32 = symbol!(blas, b"cublasCreate_v2\0");
    let solver_create: unsafe extern "C" fn(*mut Handle) -> i32 =
        symbol!(solver, b"cusolverDnCreate\0");
    let (mut blas_handle, mut solver_handle): (Handle, Handle) =
        (std::ptr::null_mut(), std::ptr::null_mut());
    if unsafe { blas_create(&mut blas_handle) } != 0
        || unsafe { solver_create(&mut solver_handle) } != 0
    {
        return None;
    }
    let mut kernels = Cuda {
        malloc: symbol!(runtime, b"cudaMalloc\0"),
        free: symbol!(runtime, b"cudaFree\0"),
        memcpy: symbol!(runtime, b"cudaMemcpy\0"),
        trsm: symbol!(blas, b"cublasDtrsm_v2\0"),
        gemm: symbol!(blas, b"cublasDgemm_v2\0"),
        trsm32: symbol!(blas, b"cublasStrsm_v2\0"),
        gemm32: symbol!(blas, b"cublasSgemm_v2\0"),
        potrf32: symbol!(solver, b"cusolverDnSpotrf\0"),
        potrf32_size: symbol!(solver, b"cusolverDnSpotrf_bufferSize\0"),
        potrf: symbol!(solver, b"cusolverDnDpotrf\0"),
        potrf_size: symbol!(solver, b"cusolverDnDpotrf_bufferSize\0"),
        blas: blas_handle,
        solver: solver_handle,
        info: std::ptr::null_mut(),
        work: Mutex::new((0, 0)),
        _libraries: [runtime, blas, solver],
    };
    kernels.info = kernels.alloc(8)?;
    Some(Device::new("CUDA".into(), Box::new(kernels)))
}

impl Kernels for Cuda {
    fn alloc(&self, bytes: usize) -> Option<Ptr> {
        let mut at: Ptr = std::ptr::null_mut();
        (unsafe { (self.malloc)(&mut at, bytes) } == 0).then_some(at)
    }

    fn free(&self, at: Ptr) {
        unsafe { (self.free)(at) };
    }

    fn upload(&self, to: Ptr, from: *const c_void, bytes: usize) -> bool {
        unsafe { (self.memcpy)(to, from, bytes, 1) == 0 }
    }

    fn download(&self, to: *mut c_void, from: Ptr, bytes: usize) -> bool {
        unsafe { (self.memcpy)(to, from, bytes, 2) == 0 }
    }

    fn potrf(&self, n: usize, a: Ptr, lda: usize) -> bool {
        self.factor(n, a, lda, false)
    }

    fn trsm(&self, m: usize, n: usize, l: Ptr, ldl: usize, b: Ptr, ldb: usize) -> bool {
        let one = 1.0f64;
        let (m, n, ldl, ldb) = (m as i32, n as i32, ldl as i32, ldb as i32);
        unsafe {
            (self.trsm)(
                self.blas, RIGHT, LOWER, TRANSPOSE, NON_UNIT, m, n, &one, l, ldl, b, ldb,
            ) == 0
        }
    }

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
    ) -> bool {
        let (one, zero) = (1.0f64, 0.0f64);
        let (m, n, k) = (m as i32, n as i32, k as i32);
        let (lda, ldb, ldc) = (lda as i32, ldb as i32, ldc as i32);
        unsafe {
            (self.gemm)(
                self.blas, NONE, TRANSPOSE, m, n, k, &one, a, lda, b, ldb, &zero, c, ldc,
            ) == 0
        }
    }
    fn potrf32(&self, n: usize, a: Ptr, lda: usize) -> bool {
        self.factor(n, a, lda, true)
    }

    fn trsm32(&self, m: usize, n: usize, l: Ptr, ldl: usize, b: Ptr, ldb: usize) -> bool {
        let one = 1.0f32;
        let (m, n, ldl, ldb) = (m as i32, n as i32, ldl as i32, ldb as i32);
        unsafe {
            (self.trsm32)(
                self.blas, RIGHT, LOWER, TRANSPOSE, NON_UNIT, m, n, &one, l, ldl, b, ldb,
            ) == 0
        }
    }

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
    ) -> bool {
        let (one, zero) = (1.0f32, 0.0f32);
        let (m, n, k) = (m as i32, n as i32, k as i32);
        let (lda, ldb, ldc) = (lda as i32, ldb as i32, ldc as i32);
        unsafe {
            (self.gemm32)(
                self.blas, NONE, TRANSPOSE, m, n, k, &one, a, lda, b, ldb, &zero, c, ldc,
            ) == 0
        }
    }
}

impl Cuda {
    /// Cholesky factor in double or single precision with the workspace
    /// that cuSOLVER asks for.
    fn factor(&self, n: usize, a: Ptr, lda: usize, single: bool) -> bool {
        let (n, lda) = (n as i32, lda as i32);
        let (size_of, run) = if single {
            (self.potrf32_size, self.potrf32)
        } else {
            (self.potrf_size, self.potrf)
        };
        let mut size = 0i32;
        if unsafe { size_of(self.solver, LOWER, n, a, lda, &mut size) } != 0 {
            return false;
        }
        let mut work = self
            .work
            .lock()
            .unwrap_or_else(|poison| poison.into_inner());
        let bytes = size.max(1) as usize * 8;
        if work.1 < bytes {
            if work.0 != 0 {
                self.free(work.0 as Ptr);
            }
            let Some(at) = self.alloc(bytes) else {
                *work = (0, 0);
                return false;
            };
            *work = (at as usize, bytes);
        }
        let status = unsafe {
            run(
                self.solver,
                LOWER,
                n,
                a,
                lda,
                work.0 as Ptr,
                size,
                self.info,
            )
        };
        let mut info = 0i32;
        status == 0 && self.download((&mut info as *mut i32).cast(), self.info, 4) && info == 0
    }
}
