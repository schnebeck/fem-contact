// fem-contact - src/analysis.rs
// The calculation in load steps: checks, assembly, contact rounds and results.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The element matrix is assembled once, and the places of all springs and
//! beams join it before the ordering and the symbolic factorisation are
//! worked out; every contact round then runs a numeric factorisation only.
//! With Coulomb's law the pairs slide beyond the limit. If the sliding
//! state does not settle within the rounds and the options allow it, the
//! calculation runs again with sticking pairs and says so in its result; a
//! state that has not settled is never a result.

use crate::contact::{places, Contact, Pair};
use crate::error::Error;
use crate::model::{Dof, Limits, Model};
use crate::result::{step_result, Analysis, Sliding};
use crate::staged::Base;
use crate::steps::{Raw, Stages, Step};
use crate::watch::{Stage, Stop, Watch};

/// How the closed pairs take shear.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Friction {
    /// Coulomb's law with the coefficient of every pair.
    #[default]
    Coulomb,
    /// Closed pairs stick.
    Sticking,
}

/// Settings of a calculation.
#[derive(Debug, Clone)]
pub struct Options {
    pub limits: Limits,
    pub friction: Friction,
    /// Whether a sliding state that does not settle is calculated again
    /// with sticking pairs; without it the calculation ends with
    /// `Error::Contact`.
    pub fallback: bool,
    /// Signal that ends the calculation at its next round.
    pub stop: Option<Stop>,
}

impl Default for Options {
    fn default() -> Options {
        Options {
            limits: Limits::default(),
            friction: Friction::Coulomb,
            fallback: true,
            stop: None,
        }
    }
}

/// Ends with the model error when a pair side or a beam end depends on a
/// support with a prescribed value other than zero.
fn plain_supports(base: &Base, model: &Model) -> Result<(), Error> {
    for pair in &model.pairs {
        let mut nodes = vec![pair.lower, pair.upper];
        nodes.extend(pair.blend.iter().flat_map(|blend| blend.nodes));
        for node in nodes {
            for axis in 0..3 {
                if base.prescribed(Dof::Node { node, axis })? {
                    return Err(Error::Model);
                }
            }
        }
    }
    for beam in &model.beams {
        for coupling in [beam.foot, beam.head] {
            for component in 0..6 {
                let dof = Dof::Reference {
                    coupling,
                    component,
                };
                if base.prescribed(dof)? {
                    return Err(Error::Model);
                }
            }
        }
    }
    Ok(())
}

/// Runs the steps with sliding pairs and, if that does not settle and the
/// options allow it, with sticking ones.
fn settled_steps(
    stages: &Stages,
    steps: &[Step],
    options: &Options,
) -> Result<(Vec<Raw>, Sliding), Error> {
    if options.friction == Friction::Sticking {
        return Ok((stages.run(steps, false)?, Sliding::Sticking));
    }
    match stages.run(steps, true) {
        Ok(raws) => Ok((raws, Sliding::Followed)),
        Err(Error::Contact { .. }) if options.fallback => {
            Ok((stages.run(steps, false)?, Sliding::Unsettled))
        }
        Err(other) => Err(other),
    }
}

/// Calculates the model in its load steps: the preload step when a beam
/// carries a preload, then every step of `steps`. The work runs on the
/// thread pool of the library.
pub fn analyse(model: &Model, steps: &[Step], options: &Options) -> Result<Analysis, Error> {
    crate::pool::run(|| analyse_on_pool(model, steps, options))
}

fn analyse_on_pool(model: &Model, steps: &[Step], options: &Options) -> Result<Analysis, Error> {
    let watch = Watch::new(options.stop.clone(), options.limits.seconds);
    watch.stage(Stage::Assemble);
    crate::validate::check(model)?;
    if steps
        .iter()
        .flat_map(|step| &step.loads)
        .any(|load| !load.1.is_finite())
    {
        return Err(Error::Model);
    }
    let frames = crate::beam_entries::frames(model)?;
    let mut base = Base::new(model, &options.limits)?;
    plain_supports(&base, model)?;
    watch.check()?;
    let pairs: &[Pair] = &model.pairs;
    let mut spots = places(&base, pairs)?;
    spots.extend(crate::beam_entries::entries(&base, model, &frames, false)?);
    base.prepare(&spots)?;
    drop(spots);
    crate::trace::line(|| format!("assembly and pattern {:.3} s", watch.seconds()));
    watch.check()?;
    let contact = Contact {
        base: &base,
        pairs,
        limits: &options.limits,
        watch: &watch,
    };
    let stages = Stages {
        contact,
        model,
        frames: &frames,
    };
    let (raws, sliding) = settled_steps(&stages, steps, options)?;
    let first = raws
        .iter()
        .find(|raw| raw.preload)
        .map(|raw| &raw.settled.run);
    let mut preload = None;
    let mut results = Vec::with_capacity(steps.len());
    for raw in &raws {
        let result = step_result(model, &base, &frames, raw, first)?;
        if raw.preload {
            preload = Some(result);
        } else {
            results.push(result);
        }
    }
    Ok(Analysis {
        preload,
        steps: results,
        sliding,
        unknowns: base.numbering.unknowns,
        entries: base.entries.len(),
        seconds: watch.seconds(),
        threads: rayon::current_num_threads(),
    })
}
