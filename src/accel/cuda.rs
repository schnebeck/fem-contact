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

use super::search::{checked, first, memory, note, symbol, version};
use super::{Device, Kernels, Ptr};

pub(super) type Handle = *mut c_void;

const RUNTIME: &[&str] = &[
    "libcudart.so",
    "libcudart.so.13",
    "libcudart.so.12",
    "/usr/local/cuda/lib64/libcudart.so",
    "/opt/cuda/lib64/libcudart.so",
    "cudart64_13.dll",
    "cudart64_12.dll",
];
const BLAS: &[&str] = &[
    "libcublas.so",
    "libcublas.so.13",
    "libcublas.so.12",
    "/usr/local/cuda/lib64/libcublas.so",
    "/opt/cuda/lib64/libcublas.so",
    "cublas64_13.dll",
    "cublas64_12.dll",
];
const SOLVER: &[&str] = &[
    "libcusolver.so",
    "libcusolver.so.12",
    "libcusolver.so.11",
    "/usr/local/cuda/lib64/libcusolver.so",
    "/opt/cuda/lib64/libcusolver.so",
    "cusolver64_12.dll",
    "cusolver64_11.dll",
];

/// Variables that name the folder of an installed CUDA toolkit.
const HOMES: &[&str] = &["CUDA_PATH", "CUDA_HOME"];

// cuBLAS enumerations.
pub(super) const NONE: i32 = 0;
pub(super) const TRANSPOSE: i32 = 1;
pub(super) const LOWER: i32 = 0;
pub(super) const NON_UNIT: i32 = 0;
pub(super) const RIGHT: i32 = 1;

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

pub(super) struct Cuda {
    pub(super) malloc: unsafe extern "C" fn(*mut Ptr, usize) -> i32,
    pub(super) free: unsafe extern "C" fn(Ptr) -> i32,
    pub(super) memcpy: unsafe extern "C" fn(Ptr, *const c_void, usize, i32) -> i32,
    pub(super) trsm: Trsm,
    pub(super) gemm: Gemm,
    pub(super) trsm32: Trsm32,
    pub(super) gemm32: Gemm32,
    pub(super) potrf: Potrf,
    pub(super) potrf_size: PotrfSize,
    pub(super) potrf32: Potrf,
    pub(super) potrf32_size: PotrfSize,
    pub(super) blas: Handle,
    pub(super) solver: Handle,
    pub(super) info: Ptr,
    pub(super) work: Mutex<(usize, usize)>,
    pub(super) _libraries: [Library; 3],
}

// SAFETY: the handles are used under the mutex of the owning device.
unsafe impl Send for Cuda {}
unsafe impl Sync for Cuda {}

pub(super) fn open() -> Option<Device> {
    let runtime = first(RUNTIME, HOMES)?;
    let blas = first(BLAS, HOMES)?;
    let solver = first(SOLVER, HOMES)?;
    version(&runtime, b"cudaDriverGetVersion\0", "CUDA driver version");
    version(&runtime, b"cudaRuntimeGetVersion\0", "CUDA runtime version");
    let count: unsafe extern "C" fn(*mut i32) -> i32 = symbol!(runtime, b"cudaGetDeviceCount\0");
    let mut cards = 0;
    if !checked("cudaGetDeviceCount", unsafe { count(&mut cards) }) {
        return None;
    }
    note(format!("CUDA cards {cards}"));
    if cards < 1 {
        return None;
    }
    let blas_create: unsafe extern "C" fn(*mut Handle) -> i32 = symbol!(blas, b"cublasCreate_v2\0");
    let solver_create: unsafe extern "C" fn(*mut Handle) -> i32 =
        symbol!(solver, b"cusolverDnCreate\0");
    let (mut blas_handle, mut solver_handle): (Handle, Handle) =
        (std::ptr::null_mut(), std::ptr::null_mut());
    if !checked("cublasCreate", unsafe { blas_create(&mut blas_handle) })
        || !checked("cusolverDnCreate", unsafe {
            solver_create(&mut solver_handle)
        })
    {
        return None;
    }
    let name = format!("CUDA {}", card_name().unwrap_or_default())
        .trim()
        .to_string();
    memory(&runtime, b"cudaMemGetInfo\0");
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
    note(format!("taken {name}"));
    Some(Device::new(name, Box::new(kernels)))
}

/// Name of the first card from the driver library, which every NVIDIA
/// driver installs beside the runtime.
fn card_name() -> Option<String> {
    type Init = unsafe extern "C" fn(u32) -> i32;
    type Name = unsafe extern "C" fn(*mut u8, i32, i32) -> i32;
    let driver = ["nvcuda.dll", "libcuda.so.1", "libcuda.so"]
        .iter()
        .find_map(|name| unsafe { Library::new(name) }.ok())?;
    let init = unsafe { driver.get::<Init>(b"cuInit\0") }.ok()?;
    let call = unsafe { driver.get::<Name>(b"cuDeviceGetName\0") }.ok()?;
    let mut text = [0u8; 256];
    if unsafe { init(0) } != 0 || unsafe { call(text.as_mut_ptr(), 255, 0) } != 0 {
        return None;
    }
    let name = std::ffi::CStr::from_bytes_until_nul(&text).ok()?;
    Some(name.to_string_lossy().into_owned())
}
