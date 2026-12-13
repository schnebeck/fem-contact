// fem-contact - src/kernel.rs
// The stages of a calculation for callers that run their load steps themselves.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! `analyse` covers models whose load steps are loads at degrees of
//! freedom and whose beams are plain beams. A caller with steps of its own,
//! for example a second solve that keeps the contact state of the first,
//! or with matrices of its own between reference points, works with the
//! stages directly:
//!
//! 1. `Base::new` numbers the model and assembles its elements once.
//! 2. `places` and `transformed` give the places of the springs and the
//!    beams; `Base::prepare` fixes them with the symbolic factorisation.
//! 3. `Contact::settle_with` runs the rounds of one load step from a
//!    `State`, with a caller that takes part in them (see `Rounds`);
//!    `Base::run` solves once with given entries and forces.
//! 4. `Slide::carry` and `State::rest` hand the state to the next step.
//!
//! The work runs on the pool of the library when it is started with `run`.

pub use crate::assemble::{assemble, element_stiffness, System};
pub use crate::beam_entries::transformed;
pub use crate::contact::{gap, places, relative, springs, Contact, Settled, State, HOLD, ROUNDS};
pub use crate::friction_law::TOLERANCE;
pub use crate::numbering::Numbering;
pub use crate::pool::{run, set_threads};
pub use crate::rounds::{Plain, Round, Rounds, Verdict};
pub use crate::spread::{expansion, Share};
pub use crate::staged::{Base, Entry, Run};
pub use crate::watch::Watch;
