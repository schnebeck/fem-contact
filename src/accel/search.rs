// fem-contact - src/accel/search.rs
// Library search for the graphics card and the record of each attempt.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! Each library tried, each missing function and each failing call of the
//! search is written to a record, so that a report can tell why no card
//! was taken. With `FEM_CONTACT_TRACE` set the lines go to standard error
//! as well.

use std::path::{Path, PathBuf};
use std::sync::Mutex;

use libloading::Library;

/// Most lines the record keeps; the search ends long before.
const LIMIT: usize = 400;

static RECORD: Mutex<Vec<String>> = Mutex::new(Vec::new());

/// Adds one line to the record.
pub fn note(line: String) {
    if std::env::var_os("FEM_CONTACT_TRACE").is_some() {
        eprintln!("fem-contact: {line}");
    }
    let mut record = RECORD.lock().unwrap_or_else(|poison| poison.into_inner());
    if record.len() < LIMIT {
        record.push(line);
    }
}

/// The lines written so far.
pub fn record() -> Vec<String> {
    RECORD
        .lock()
        .unwrap_or_else(|poison| poison.into_inner())
        .clone()
}

/// Places for the library `names`: first the bare names for the system
/// search, then `bin`, `lib` and `lib64` below the folders named by the
/// variables `homes`.
fn places(names: &[&str], homes: &[&str]) -> Vec<PathBuf> {
    let mut places: Vec<PathBuf> = names.iter().map(Into::into).collect();
    for home in homes.iter().filter_map(std::env::var_os) {
        for part in ["bin", "lib", "lib64"] {
            places.extend(
                names
                    .iter()
                    .map(|name| Path::new(&home).join(part).join(name)),
            );
        }
    }
    places
}

/// Opens the first library of `names` that loads; notes every place
/// that failed and the one taken.
pub(super) fn first(names: &[&str], homes: &[&str]) -> Option<Library> {
    for place in places(names, homes) {
        match unsafe { Library::new(&place) } {
            Ok(library) => {
                note(format!("loaded {}", place.display()));
                return Some(library);
            }
            Err(error) => note(format!("not loaded {}: {error}", place.display())),
        }
    }
    note(format!("none of {} loaded", names.join(", ")));
    None
}

/// Notes a failing call by its name and status; true when it succeeded.
pub(super) fn checked(call: &str, status: i32) -> bool {
    if status != 0 {
        note(format!("{call} failed with status {status}"));
    }
    status == 0
}

/// Looks up a function of a library; notes and returns none when the
/// library lacks it.
macro_rules! symbol {
    ($library:expr, $name:literal) => {
        match unsafe { $library.get($name) } {
            Ok(found) => *found,
            Err(_) => {
                $crate::accel::search::note(format!(
                    "missing function {}",
                    String::from_utf8_lossy(&$name[..$name.len() - 1])
                ));
                return None;
            }
        }
    };
}
pub(super) use symbol;

/// Version numbers as the runtimes give them: major * 1000 + minor * 10
/// for CUDA, major * 10^7 + minor * 10^5 + patch for HIP.
pub(super) fn version(library: &Library, name: &[u8], label: &str) {
    let Ok(call) = (unsafe { library.get::<unsafe extern "C" fn(*mut i32) -> i32>(name) }) else {
        return;
    };
    let mut number = 0;
    if unsafe { call(&mut number) } == 0 {
        note(format!("{label} {number}"));
    }
}

/// Notes the free and the whole memory of the card from a call of the
/// form `MemGetInfo(free, total)`.
pub(super) fn memory(library: &Library, name: &[u8]) {
    type Info = unsafe extern "C" fn(*mut usize, *mut usize) -> i32;
    let Ok(call) = (unsafe { library.get::<Info>(name) }) else {
        return;
    };
    let (mut free, mut total) = (0usize, 0usize);
    if unsafe { call(&mut free, &mut total) } == 0 {
        let mib = |bytes: usize| bytes >> 20;
        note(format!(
            "card memory {} MiB, free {} MiB",
            mib(total),
            mib(free)
        ));
    }
}
