// fem-contact - src/contact.rs
// Contact pairs: springs between coincident nodes, settled by rounds.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! A closed pair is held by three springs in its frame: one along the
//! normal and two in the tangent plane, whose stiffness follows the
//! friction state of the pair. An open pair is free. The pressure of a pair
//! is its stiffness per area times its overclosure. A round solves the
//! model with the springs of the closed pairs and then closes every pair
//! that overlaps, opens every pair that is apart and renews the friction
//! state; the state has settled when a round changes no pair and the shear
//! stresses agree with the friction law, or when a caller that takes part
//! in the rounds ends the step (see `rounds`). A pair at the edge of the
//! closed area can change with every round, because its pressure is next to
//! zero in both states; such a pair stays open.

use crate::contact_blend::side_terms;
pub use crate::contact_blend::Blend;
use crate::error::Error;
use crate::friction::Slide;
use crate::friction_law::TOLERANCE;
use crate::model::Limits;
use crate::rounds::{Plain, Round, Rounds, Verdict};
use crate::staged::{Base, Entry, Run};
use crate::watch::Watch;

pub use crate::pair::{gap, Pair};

/// Contact stiffness per area for steel parts in N and mm, in N/mm^3.
pub const DEFAULT_STIFFNESS: f64 = 2.0e6;
/// Largest number of rounds of one load step.
pub const ROUNDS: usize = 40;
/// A pair that has changed its state more often than this stays open.
const FLIPS: u8 = 3;
/// A pair keeps its state while its gap is below this share of the largest gap.
pub const HOLD: f64 = 1e-9;

/// The displacement of the upper side relative to the lower one along an
/// axis of the pair frame, as a sum of unknowns times factors.
pub fn relative(base: &Base, pair: &Pair, axis: usize) -> Result<Vec<(usize, f64)>, Error> {
    let mut terms = Vec::new();
    for global in 0..3 {
        let share = pair.frame[axis][global];
        if share == 0.0 {
            continue;
        }
        let above = side_terms(base, pair, true, global)?;
        terms.extend(
            above
                .into_iter()
                .map(|(unknown, factor)| (unknown, share * factor)),
        );
        let below = side_terms(base, pair, false, global)?;
        terms.extend(
            below
                .into_iter()
                .map(|(unknown, factor)| (unknown, -share * factor)),
        );
    }
    Ok(terms)
}

/// Entries of value zero on every place the springs of the pairs can take:
/// the normal spring, and for the springs in the plane all products of the
/// terms along the two tangents.
pub fn places(base: &Base, pairs: &[Pair]) -> Result<Vec<Entry>, Error> {
    let mut entries = Vec::new();
    for pair in pairs {
        base.form(&mut entries, &relative(base, pair, 1)?, 0.0);
        let mut plane = relative(base, pair, 0)?;
        plane.extend(relative(base, pair, 2)?);
        base.form(&mut entries, &plane, 0.0);
    }
    Ok(entries)
}

/// Entries of the springs of the closed pairs and the forces of their
/// friction laws, added to `forces`.
pub fn springs(
    base: &Base,
    pairs: &[Pair],
    closed: &[bool],
    slide: &Slide,
    forces: &mut [f64],
) -> Result<Vec<Entry>, Error> {
    let mut entries = Vec::new();
    for (index, pair) in pairs.iter().enumerate() {
        if !closed[index] {
            continue;
        }
        let terms = relative(base, pair, 1)?;
        base.form(&mut entries, &terms, pair.stiffness * pair.area);
        slide.add(base, index, pair, &mut entries, forces)?;
    }
    Ok(entries)
}

/// The settled state of one load step.
#[derive(Debug, Clone)]
pub struct Settled {
    pub run: Run,
    pub rounds: usize,
    pub factor_seconds: f64,
    /// Pairs at the edge of the closed area that kept changing and stay open.
    pub undecided: usize,
    /// Pressure and shear stress along the two tangents of every pair.
    pub stresses: Vec<[f64; 3]>,
    /// Pairs that slide.
    pub slips: Vec<bool>,
    /// The caller ended the step before the pairs settled.
    pub early: bool,
}

/// State of the pairs that one load step hands to the next.
#[derive(Debug, Clone)]
pub struct State {
    pub closed: Vec<bool>,
    pub slide: Slide,
    /// How often a pair has changed between open and closed. A pair that
    /// keeps changing stays open, in the following load steps as well.
    pub flips: Vec<u8>,
}

impl State {
    /// All pairs closed and sticking; `coulomb` lets them slide.
    pub fn new(pairs: usize, coulomb: bool) -> State {
        State {
            closed: vec![true; pairs],
            slide: Slide::new(pairs, coulomb),
            flips: vec![0; pairs],
        }
    }

    /// Ends a load step: the pairs that stay open keep their mark, the
    /// other pairs start the next step with a count of zero.
    pub fn rest(&mut self) {
        for count in &mut self.flips {
            if *count <= FLIPS {
                *count = 0;
            }
        }
    }
}

/// What every round of a load step works with.
#[derive(Debug, Clone, Copy)]
pub struct Contact<'a> {
    pub base: &'a Base,
    pub pairs: &'a [Pair],
    pub limits: &'a Limits,
    pub watch: &'a Watch,
}

impl Contact<'_> {
    /// Solves the base with the fixed entries and the forces until the
    /// state of the pairs does not change. `state` holds the state to start
    /// from and the settled state at the end.
    pub fn settle(
        &self,
        state: &mut State,
        fixed: &[Entry],
        forces: &[f64],
    ) -> Result<Settled, Error> {
        self.settle_with(state, fixed, forces, &mut Plain)
    }

    /// Solves like `settle`, with `rounds` taking part in every round: it
    /// adds its forces before a round and judges the round after it.
    pub fn settle_with(
        &self,
        state: &mut State,
        fixed: &[Entry],
        forces: &[f64],
        rounds: &mut dyn Rounds,
    ) -> Result<Settled, Error> {
        let (base, pairs) = (self.base, self.pairs);
        let State {
            closed,
            slide,
            flips,
        } = state;
        let mut factor_seconds = 0.0;
        for round in 1..=ROUNDS {
            self.watch.check()?;
            let mut added = fixed.to_vec();
            let mut shifted = forces.to_vec();
            rounds.forces(base, &mut shifted)?;
            added.extend(springs(base, pairs, closed, slide, &mut shifted)?);
            let run = base.run(&added, &shifted, self.limits)?;
            factor_seconds += run.factor_seconds;
            let gaps: Vec<f64> = pairs.iter().map(|pair| gap(pair, &run.moves)[1]).collect();
            let reach = gaps.iter().fold(0.0_f64, |most, gap| most.max(gap.abs()));
            let hold = HOLD * reach;
            let wanted = |index: usize| {
                if flips[index] > FLIPS {
                    false
                } else if closed[index] {
                    gaps[index] < hold
                } else {
                    gaps[index] < -hold
                }
            };
            let next: Vec<bool> = (0..pairs.len()).map(wanted).collect();
            let stress = |(index, pair): (usize, &Pair)| {
                slide.stress(index, pair, closed[index], &run.moves)
            };
            let stresses: Vec<[f64; 3]> = pairs.iter().enumerate().map(stress).collect();
            let slips: Vec<bool> = (0..pairs.len())
                .map(|index| closed[index] && slide.slides(index))
                .collect();
            crate::trace::line(|| {
                let text = crate::friction_trace::summary(slide, pairs, closed, &run.moves);
                format!("round {round}: {text}")
            });
            let apart = slide.renew(pairs, closed, &run.moves);
            let changed = (0..pairs.len())
                .filter(|index| next[*index] != closed[*index])
                .count();
            crate::trace::line(|| {
                format!("round {round}: {changed} pairs changed, shear apart {apart:.3e}")
            });
            self.watch.round(round, changed);
            let settled = next == *closed && apart <= TOLERANCE;
            let view = Round {
                number: round,
                run: &run,
                pairs,
                closed,
                next: &next,
                stresses: &stresses,
                slips: &slips,
                changed,
                apart,
                settled,
            };
            if rounds.judge(&view)? == Verdict::End {
                let run = base.finish(run, self.limits)?;
                return Ok(Settled {
                    run,
                    rounds: round,
                    factor_seconds,
                    undecided: flips.iter().filter(|count| **count > FLIPS).count(),
                    stresses,
                    slips,
                    early: !settled,
                });
            }
            for index in 0..pairs.len() {
                if next[index] != closed[index] {
                    flips[index] += 1;
                }
            }
            *closed = next;
        }
        Err(Error::Contact { rounds: ROUNDS })
    }
}
