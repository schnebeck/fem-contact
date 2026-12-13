// fem-contact - src/rounds.rs
// The caller's part in the contact rounds of a load step: own forces and the end of the rounds.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! `Contact::settle_with` runs the rounds of a load step with a caller
//! that takes part in every round. Before a round is solved, the caller
//! adds forces of its own to the right-hand side, for example the forces of
//! a soft seal between two faces that follow the motions of the round
//! before. After the round is solved, the caller judges it: it may end the
//! step although pairs still change, when the results it reads have become
//! steady, or hold the step on although the pairs have settled, while its
//! own forces still move. `Plain` takes no part; with it the rounds are
//! those of `Contact::settle`.

use crate::contact::Pair;
use crate::error::Error;
use crate::staged::{Base, Run};

/// A solved contact round as the caller sees it.
#[derive(Debug, Clone, Copy)]
pub struct Round<'a> {
    /// Number of the round in the load step, counted from 1.
    pub number: usize,
    pub run: &'a Run,
    pub pairs: &'a [Pair],
    /// Closed pairs as the round used them.
    pub closed: &'a [bool],
    /// Closed pairs as the next round would use them.
    pub next: &'a [bool],
    /// Pressure and shear stress along the two tangents of every pair.
    pub stresses: &'a [[f64; 3]],
    /// Pairs that slide.
    pub slips: &'a [bool],
    /// Pairs that change between open and closed.
    pub changed: usize,
    /// Difference of the shear stresses used and the stresses of the
    /// friction law, relative to their sum.
    pub apart: f64,
    /// Whether the pairs have settled: no pair changes and the shear
    /// stresses agree with the friction law.
    pub settled: bool,
}

/// What the caller decides about a solved round.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    /// Another round follows.
    Continue,
    /// The load step ends with this round.
    End,
}

/// The caller's part in the contact rounds of one load step.
pub trait Rounds {
    /// Adds the caller's forces of the coming round to the right-hand
    /// side, before the forces of the friction laws join it. The default
    /// adds none.
    fn forces(&mut self, _base: &Base, _forces: &mut [f64]) -> Result<(), Error> {
        Ok(())
    }

    /// Judges a solved round. The default ends the step when the pairs
    /// have settled. An error ends the calculation with it.
    fn judge(&mut self, round: &Round) -> Result<Verdict, Error> {
        Ok(if round.settled {
            Verdict::End
        } else {
            Verdict::Continue
        })
    }
}

/// A caller that takes no part in the rounds.
#[derive(Debug, Clone, Copy, Default)]
pub struct Plain;

impl Rounds for Plain {}
