// fem-contact - src/steps.rs
// The load steps: an optional preload step, then the steps of the caller.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! When a beam carries a preload, a preload step comes first: the preloads
//! pull the reference points of their beams together, those beams act free
//! along their axis, and the contact settles. Each load step of the caller
//! then sets the beams whole, keeps the preloaded ones at their preload in
//! the state of the preload step, applies its loads and settles the contact
//! again. Every step starts from the contact state and the slip of the step
//! before. The loads of a step are its whole loads, not an increment; the
//! model loads and the prescribed values of the supports act in every step.

use crate::beam_entries::{entries, held, tighten};
use crate::contact::{Contact, Settled, State};
use crate::error::Error;
use crate::model::{Dof, Model};
use crate::staged::Run;
use crate::vector::Frame;
use crate::watch::Stage;

/// Loads of one load step, in addition to the loads of the model.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Step {
    pub loads: Vec<(Dof, f64)>,
}

impl Step {
    /// A step without loads of its own.
    pub fn new() -> Step {
        Step::default()
    }

    /// The step with a force or moment at a degree of freedom.
    pub fn with(mut self, dof: Dof, value: f64) -> Step {
        self.loads.push((dof, value));
        self
    }

    /// Adds a force along one axis at every listed node.
    pub fn push(&mut self, nodes: &[usize], axis: usize, force: f64) {
        let load = |node: &usize| (Dof::Node { node: *node, axis }, force);
        self.loads.extend(nodes.iter().map(load));
    }
}

/// One settled step with what its results are worked out from.
#[derive(Debug, Clone)]
pub(crate) struct Raw {
    pub settled: Settled,
    /// Closed pairs as the last round used them.
    pub closed: Vec<bool>,
    pub preload: bool,
    /// Loads of the step from the caller, without preloads.
    pub loads: Vec<(Dof, f64)>,
}

/// What the steps work with.
#[derive(Clone, Copy)]
pub(crate) struct Stages<'a> {
    pub contact: Contact<'a>,
    pub model: &'a Model,
    pub frames: &'a [Frame],
}

impl Stages<'_> {
    /// Settles one step under the loads, then hands the slip on.
    fn settle(
        &self,
        state: &mut State,
        fixed: &[crate::staged::Entry],
        loads: &[(Dof, f64)],
    ) -> Result<(Settled, Vec<bool>), Error> {
        let base = self.contact.base;
        let mut forces = base.forces.clone();
        for (dof, value) in loads {
            base.load(&mut forces, *dof, *value)?;
        }
        let settled = self.contact.settle(state, fixed, &forces)?;
        let closed = state.closed.clone();
        let pairs = self.contact.pairs;
        state.slide.carry(pairs, &state.closed, &settled.run.moves);
        state.rest();
        Ok((settled, closed))
    }

    /// Runs the preload step, if a beam has a preload, and the load steps.
    /// With `coulomb` the closed pairs slide beyond Coulomb's limit;
    /// without it they stick.
    pub fn run(&self, steps: &[Step], coulomb: bool) -> Result<Vec<Raw>, Error> {
        let (base, model, frames) = (self.contact.base, self.model, self.frames);
        let mut state = State::new(self.contact.pairs.len(), coulomb);
        let tightened = tighten(model, frames);
        let mut found = Vec::with_capacity(steps.len() + 1);
        let mut first: Option<Run> = None;
        if model.beams.iter().any(|beam| beam.preload.is_some()) {
            self.contact.watch.stage(Stage::Preload);
            let fixed = entries(base, model, frames, true)?;
            let (settled, closed) = self.settle(&mut state, &fixed, &tightened)?;
            first = Some(settled.run.clone());
            found.push(Raw {
                settled,
                closed,
                preload: true,
                loads: Vec::new(),
            });
        }
        let fixed = entries(base, model, frames, false)?;
        for (index, step) in steps.iter().enumerate() {
            self.contact.watch.stage(Stage::Load(index));
            let mut loads = tightened.clone();
            if let Some(first) = &first {
                loads.extend(held(model, frames, first));
            }
            loads.extend(step.loads.iter().copied());
            let (settled, closed) = self.settle(&mut state, &fixed, &loads)?;
            found.push(Raw {
                settled,
                closed,
                preload: false,
                loads: step.loads.clone(),
            });
        }
        Ok(found)
    }
}
