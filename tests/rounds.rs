// fem-contact - tests/rounds.rs
// A caller that takes part in the contact rounds: own forces and an early end.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! Two steel blocks stand on each other, the lower one held at its
//! bottom. The stages of the kernel run one load step that presses the
//! upper block down: once with its force on the right-hand side, once with
//! a caller that adds the same force in every round, which gives the same
//! state; a caller that ends the step after its first round gets that round.

mod common;

use common::{hold_bottom, stack, Stack};
use fem_contact::kernel::{places, Base, Contact, Plain, Round, Rounds, State, Verdict, Watch};
use fem_contact::{Dof, Error, Limits};

/// Force along y on every node of the top face.
const PUSH: f64 = -400.0;

fn pressed() -> Stack {
    let mut stack = stack([10.0, 5.0, 10.0], [3, 2, 3], 2.0e6, 0.3);
    hold_bottom(&mut stack);
    stack
}

/// Adds the push on the top face in every round and counts the rounds.
struct Pushing<'a> {
    top: &'a [usize],
    seen: usize,
}

impl Rounds for Pushing<'_> {
    fn forces(&mut self, base: &Base, forces: &mut [f64]) -> Result<(), Error> {
        for node in self.top {
            base.load(
                forces,
                Dof::Node {
                    node: *node,
                    axis: 1,
                },
                PUSH,
            )?;
        }
        Ok(())
    }

    fn judge(&mut self, round: &Round) -> Result<Verdict, Error> {
        self.seen = round.number;
        Ok(if round.settled {
            Verdict::End
        } else {
            Verdict::Continue
        })
    }
}

/// Ends the step after its first round.
struct First;

impl Rounds for First {
    fn judge(&mut self, _round: &Round) -> Result<Verdict, Error> {
        Ok(Verdict::End)
    }
}

/// The base with the places of all pairs fixed.
fn base(stack: &Stack, limits: &Limits) -> Base {
    let mut base = Base::new(&stack.model, limits).expect("base");
    let spots = places(&base, &stack.model.pairs).expect("places");
    base.prepare(&spots).expect("pattern");
    base
}

#[test]
fn forces_of_a_caller_act_like_given_forces() {
    let stack = pressed();
    let limits = Limits::default();
    let base = base(&stack, &limits);
    let watch = Watch::new(None, limits.seconds);
    let contact = Contact {
        base: &base,
        pairs: &stack.model.pairs,
        limits: &limits,
        watch: &watch,
    };
    let count = stack.model.pairs.len();
    let mut given = base.forces.clone();
    for node in &stack.top {
        base.load(
            &mut given,
            Dof::Node {
                node: *node,
                axis: 1,
            },
            PUSH,
        )
        .expect("load");
    }
    let mut state = State::new(count, true);
    let plain = contact
        .settle_with(&mut state, &[], &given, &mut Plain)
        .expect("plain rounds");
    let mut state = State::new(count, true);
    let mut caller = Pushing {
        top: &stack.top,
        seen: 0,
    };
    let joined = contact
        .settle_with(&mut state, &[], &base.forces, &mut caller)
        .expect("rounds with a caller");
    assert_eq!(plain.rounds, joined.rounds);
    assert_eq!(caller.seen, joined.rounds);
    assert!(!plain.early && !joined.early);
    for (one, two) in plain.run.moves.iter().zip(&joined.run.moves) {
        for axis in 0..3 {
            assert!((one[axis] - two[axis]).abs() <= 1e-12 * (1.0 + one[axis].abs()));
        }
    }
    let carried: f64 = joined
        .stresses
        .iter()
        .zip(&stack.model.pairs)
        .map(|(stress, pair)| stress[0] * pair.area)
        .sum();
    let pushed = -PUSH * stack.top.len() as f64;
    assert!((carried - pushed).abs() < 1e-6 * pushed);
}

#[test]
fn a_caller_can_end_the_step_early() {
    let stack = pressed();
    let limits = Limits::default();
    let base = base(&stack, &limits);
    let watch = Watch::new(None, limits.seconds);
    let contact = Contact {
        base: &base,
        pairs: &stack.model.pairs,
        limits: &limits,
        watch: &watch,
    };
    let mut forces = base.forces.clone();
    for node in &stack.top {
        base.load(
            &mut forces,
            Dof::Node {
                node: *node,
                axis: 1,
            },
            PUSH,
        )
        .expect("load");
    }
    let mut state = State::new(stack.model.pairs.len(), true);
    let settled = contact
        .settle_with(&mut state, &[], &forces, &mut First)
        .expect("first round");
    assert_eq!(settled.rounds, 1);
    let mut state = State::new(stack.model.pairs.len(), true);
    let full = contact.settle(&mut state, &[], &forces).expect("rounds");
    assert_eq!(settled.early, full.rounds > 1);
}
