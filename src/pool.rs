// fem-contact - src/pool.rs
// The one thread pool of the library, sized to the physical cores.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! Assembly, factorisation and solution run on one pool with a thread per
//! physical core. Every calculation enters the pool, so calculations that
//! are started side by side share its threads instead of each bringing
//! their own; the thread that asked waits and stays free of the work.
//! `set_threads` before the first calculation, or else
//! `FEM_CONTACT_THREADS`, sets another thread count.

use std::sync::OnceLock;

use rayon::{ThreadPool, ThreadPoolBuilder};

static POOL: OnceLock<Option<ThreadPool>> = OnceLock::new();
static WANTED: OnceLock<usize> = OnceLock::new();

/// Number of threads of the pool.
pub fn threads() -> usize {
    let asked = WANTED.get().copied().or_else(|| {
        let text = std::env::var("FEM_CONTACT_THREADS").ok();
        text.and_then(|text| text.parse::<usize>().ok())
    });
    match asked {
        Some(count) if count > 0 => count.min(256),
        _ => num_cpus::get_physical().max(1),
    }
}

/// Sets the thread count of the pool, for a caller with a setting of its
/// own. It counts only before the first calculation builds the pool and
/// only once; the result tells whether it counts. Zero keeps one thread
/// per physical core.
pub fn set_threads(count: usize) -> bool {
    POOL.get().is_none() && WANTED.set(count).is_ok()
}

fn pool() -> Option<&'static ThreadPool> {
    let build = || {
        ThreadPoolBuilder::new()
            .num_threads(threads())
            .thread_name(|index| format!("fem-contact-{index}"))
            .build()
            .ok()
    };
    POOL.get_or_init(build).as_ref()
}

/// Runs the work on the pool of the library. Without a pool the work runs
/// on the calling thread.
pub fn run<T: Send>(work: impl FnOnce() -> T + Send) -> T {
    match pool() {
        Some(pool) => pool.install(work),
        None => work(),
    }
}
