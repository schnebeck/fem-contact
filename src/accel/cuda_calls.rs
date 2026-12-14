// fem-contact - src/accel/cuda_calls.rs
// The kernels of NVIDIA cards, mapped to the calls of their libraries.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use std::ffi::c_void;

use super::cuda::{Cuda, LOWER, NONE, NON_UNIT, RIGHT, TRANSPOSE};
use super::{Kernels, Ptr};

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
