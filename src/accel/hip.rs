// fem-contact - src/accel/hip.rs
// AMD cards through HIP, rocBLAS and rocSOLVER, opened at run time.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use std::ffi::{c_void, CStr};

use libloading::Library;

use super::{Device, Kernels, Ptr};

pub(super) type Handle = *mut c_void;

const HIP: &[&str] = &[
    "libamdhip64.so",
    "libamdhip64.so.7",
    "libamdhip64.so.6",
    "/opt/rocm/lib/libamdhip64.so",
    "amdhip64_7.dll",
    "amdhip64_6.dll",
];
const BLAS: &[&str] = &[
    "librocblas.so",
    "librocblas.so.5",
    "librocblas.so.4",
    "/opt/rocm/lib/librocblas.so",
    "rocblas.dll",
];
const SOLVER: &[&str] = &[
    "librocsolver.so",
    "librocsolver.so.0",
    "/opt/rocm/lib/librocsolver.so",
    "rocsolver.dll",
];

/// Variables that name the folder of an installed ROCm or HIP SDK.
const HOMES: &[&str] = &["HIP_PATH", "ROCM_PATH"];

// rocBLAS enumerations.
pub(super) const NONE: i32 = 111;
pub(super) const TRANSPOSE: i32 = 112;
pub(super) const LOWER: i32 = 122;
pub(super) const NON_UNIT: i32 = 131;
pub(super) const RIGHT: i32 = 142;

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

pub(super) struct Hip {
    pub(super) malloc: unsafe extern "C" fn(*mut Ptr, usize) -> i32,
    pub(super) free: unsafe extern "C" fn(Ptr) -> i32,
    pub(super) memcpy: unsafe extern "C" fn(Ptr, *const c_void, usize, i32) -> i32,
    pub(super) trsm: Trsm,
    pub(super) gemm: Gemm,
    pub(super) trsm32: Trsm32,
    pub(super) gemm32: Gemm32,
    pub(super) potrf: unsafe extern "C" fn(Handle, i32, i32, Ptr, i32, *mut i32) -> i32,
    pub(super) potrf32: unsafe extern "C" fn(Handle, i32, i32, Ptr, i32, *mut i32) -> i32,
    pub(super) handle: Handle,
    pub(super) info: Ptr,
    pub(super) _libraries: [Library; 3],
}

// SAFETY: the rocBLAS handle is used under the mutex of the owning device.
unsafe impl Send for Hip {}
unsafe impl Sync for Hip {}

/// Opens the first library of `names` found by the system search or in
/// `bin`, `lib` or `lib64` below the folder named by one of `homes`.
pub(super) fn first(names: &[&str], homes: &[&str]) -> Option<Library> {
    let mut places: Vec<std::path::PathBuf> = names.iter().map(Into::into).collect();
    for home in homes.iter().filter_map(std::env::var_os) {
        for part in ["bin", "lib", "lib64"] {
            places.extend(
                names
                    .iter()
                    .map(|name| std::path::Path::new(&home).join(part).join(name)),
            );
        }
    }
    places
        .iter()
        .find_map(|place| unsafe { Library::new(place) }.ok())
}

macro_rules! symbol {
    ($library:expr, $name:literal) => {
        *unsafe { $library.get($name) }.ok()?
    };
}

pub(super) fn open() -> Option<Device> {
    let hip = first(HIP, HOMES)?;
    let blas = first(BLAS, HOMES)?;
    let solver = first(SOLVER, HOMES)?;
    let count: unsafe extern "C" fn(*mut i32) -> i32 = symbol!(hip, b"hipGetDeviceCount\0");
    let mut cards = 0;
    if unsafe { count(&mut cards) } != 0 || cards < 1 {
        return None;
    }
    let create: unsafe extern "C" fn(*mut Handle) -> i32 =
        symbol!(blas, b"rocblas_create_handle\0");
    let mut handle: Handle = std::ptr::null_mut();
    if unsafe { create(&mut handle) } != 0 {
        return None;
    }
    let mut name = String::from("HIP");
    if let Ok(props) =
        unsafe { hip.get::<unsafe extern "C" fn(*mut u8, i32, i32) -> i32>(b"hipDeviceGetName\0") }
    {
        let mut text = [0u8; 256];
        if unsafe { props(text.as_mut_ptr(), 255, 0) } == 0 {
            if let Ok(card) = CStr::from_bytes_until_nul(&text) {
                name = format!("HIP {}", card.to_string_lossy());
            }
        }
    }
    let mut kernels = Hip {
        malloc: symbol!(hip, b"hipMalloc\0"),
        free: symbol!(hip, b"hipFree\0"),
        memcpy: symbol!(hip, b"hipMemcpy\0"),
        trsm: symbol!(blas, b"rocblas_dtrsm\0"),
        gemm: symbol!(blas, b"rocblas_dgemm\0"),
        trsm32: symbol!(blas, b"rocblas_strsm\0"),
        gemm32: symbol!(blas, b"rocblas_sgemm\0"),
        potrf32: symbol!(solver, b"rocsolver_spotrf\0"),
        potrf: symbol!(solver, b"rocsolver_dpotrf\0"),
        handle,
        info: std::ptr::null_mut(),
        _libraries: [hip, blas, solver],
    };
    kernels.info = kernels.alloc(8)?;
    Some(Device::new(name, Box::new(kernels)))
}
