// fem-contact - src/watch.rs
// Stop signal, progress and time limit of a calculation.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The calculation asks the watch between its stages and before every
//! round of the contact iteration. The watch ends the calculation with a
//! named error when the caller has set the stop signal or the time allowed
//! has passed. Through the same handle the calculation tells the caller
//! where it stands: the stage and, in the contact iteration, the round with
//! the pairs that still change.

use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::time::Instant;

use crate::error::Error;

/// Stages of a calculation in their order.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum Stage {
    /// Numbering, assembly and the symbolic factorisation.
    #[default]
    Assemble,
    /// The step that tightens the beams with a preload.
    Preload,
    /// The load step of this index.
    Load(usize),
}

/// Where a running calculation stands.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Progress {
    pub stage: Stage,
    /// Round of the contact iteration in the stage; 0 outside of it.
    pub round: usize,
    /// Contact pairs that change their state in the last round.
    pub changed: usize,
}

/// Handle shared between the caller and a running calculation: the caller
/// sets the stop signal and reads the progress.
#[derive(Debug, Clone, Default)]
pub struct Stop {
    signal: Arc<AtomicBool>,
    progress: Arc<Mutex<Progress>>,
}

impl Stop {
    /// Asks the calculation to end at its next check.
    pub fn stop(&self) {
        self.signal.store(true, Ordering::Relaxed);
    }

    pub fn stopped(&self) -> bool {
        self.signal.load(Ordering::Relaxed)
    }

    /// The progress as the calculation last reported it.
    pub fn progress(&self) -> Progress {
        match self.progress.lock() {
            Ok(progress) => progress.clone(),
            Err(_) => Progress::default(),
        }
    }

    fn report(&self, update: impl FnOnce(&mut Progress)) {
        if let Ok(mut progress) = self.progress.lock() {
            update(&mut progress);
        }
    }
}

#[derive(Debug, Clone)]
pub struct Watch {
    stop: Option<Stop>,
    started: Instant,
    seconds: f64,
}

impl Watch {
    /// A watch that starts now and allows the given time.
    pub fn new(stop: Option<Stop>, seconds: f64) -> Watch {
        Watch {
            stop,
            started: Instant::now(),
            seconds,
        }
    }

    pub fn seconds(&self) -> f64 {
        self.started.elapsed().as_secs_f64()
    }

    /// Reports the start of `stage`.
    pub fn stage(&self, stage: Stage) {
        if let Some(stop) = &self.stop {
            stop.report(|progress| {
                *progress = Progress {
                    stage,
                    ..Progress::default()
                }
            });
        }
    }

    /// Reports a finished round of the contact iteration.
    pub fn round(&self, round: usize, changed: usize) {
        if let Some(stop) = &self.stop {
            stop.report(|progress| {
                progress.round = round;
                progress.changed = changed;
            });
        }
    }

    pub fn check(&self) -> Result<(), Error> {
        if self.stop.as_ref().is_some_and(Stop::stopped) {
            return Err(Error::Stopped);
        }
        if self.seconds() > self.seconds {
            return Err(Error::Duration {
                seconds: self.seconds,
            });
        }
        Ok(())
    }
}
