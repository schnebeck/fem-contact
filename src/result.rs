// fem-contact - src/result.rs
// Results of the load steps: motions, reactions, contact states and beam forces.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use crate::beam_entries::end_forces;
use crate::contact::{gap, Pair};
use crate::error::Error;
use crate::model::Model;
use crate::staged::{Base, Run};
use crate::steps::Raw;
use crate::vector::Frame;

/// State of a contact pair at the end of a step.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContactState {
    Open,
    Stick,
    Slip,
}

/// Contact result of one pair.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PairResult {
    pub state: ContactState,
    /// Contact pressure; zero for an open pair.
    pub pressure: f64,
    /// Shear stress along the first and the second tangent of the pair:
    /// what the spring of the pair carries for the relative motion of the
    /// upper side along that tangent.
    pub shear: [f64; 2],
    /// Displacement of the upper side relative to the lower one along the
    /// first tangent, the normal and the second tangent.
    pub gap: [f64; 3],
}

impl PairResult {
    /// Force of the lower side on the upper side in x, y, z: pressure
    /// along the normal, shear against the relative motion, times area.
    pub fn force(&self, pair: &Pair) -> [f64; 3] {
        let local = [-self.shear[0], self.pressure, -self.shear[1]];
        std::array::from_fn(|axis| {
            pair.area
                * (0..3)
                    .map(|row| local[row] * pair.frame[row][axis])
                    .sum::<f64>()
        })
    }
}

/// Results of one step.
#[derive(Debug, Clone, PartialEq)]
pub struct StepResult {
    /// Whether this is the step that tightens the preloaded beams.
    pub preload: bool,
    /// Displacement of every node.
    pub moves: Vec<[f64; 3]>,
    /// Motion of every reference point: three displacements, three rotations.
    pub references: Vec<[f64; 6]>,
    /// Reaction at every support, in the order of the supports.
    pub reactions: Vec<f64>,
    /// Contact result of every pair.
    pub pairs: Vec<PairResult>,
    /// End forces of every beam in its frame, foot at places 0 to 5 and
    /// head at 6 to 11 (forces, then moments); place 7 is the axial force,
    /// positive in tension.
    pub beams: Vec<[f64; 12]>,
    /// Contact rounds, each one factorisation.
    pub rounds: usize,
    /// Pairs at the edge of the closed area that kept changing and stay open.
    pub undecided: usize,
    pub factor_seconds: f64,
}

impl StepResult {
    /// Sum of the forces of the listed pairs on their upper sides in x, y, z.
    pub fn contact_force(&self, pairs: &[Pair], listed: &[usize]) -> [f64; 3] {
        let mut sum = [0.0; 3];
        for index in listed {
            let force = self.pairs[*index].force(&pairs[*index]);
            for axis in 0..3 {
                sum[axis] += force[axis];
            }
        }
        sum
    }
}

/// How the friction law entered the result.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sliding {
    /// The pairs followed Coulomb's law.
    Followed,
    /// The pairs were asked to stick.
    Sticking,
    /// The sliding state did not settle; the result is that of sticking pairs.
    Unsettled,
}

/// Results of all steps.
#[derive(Debug, Clone, PartialEq)]
pub struct Analysis {
    /// The preload step, when a beam carries a preload.
    pub preload: Option<StepResult>,
    /// The load steps in their order.
    pub steps: Vec<StepResult>,
    pub sliding: Sliding,
    pub unknowns: usize,
    /// Entries in the lower triangle of the element matrix.
    pub entries: usize,
    pub seconds: f64,
    pub threads: usize,
}

/// Contact results of the pairs in the settled state of a step.
fn pair_results(pairs: &[Pair], raw: &Raw) -> Vec<PairResult> {
    let settled = &raw.settled;
    let one = |(index, pair): (usize, &Pair)| {
        let [pressure, along, across] = settled.stresses[index];
        let state = if !raw.closed[index] {
            ContactState::Open
        } else if settled.slips[index] {
            ContactState::Slip
        } else {
            ContactState::Stick
        };
        PairResult {
            state,
            pressure,
            shear: [along, across],
            gap: gap(pair, &settled.run.moves),
        }
    };
    pairs.iter().enumerate().map(one).collect()
}

/// The results of one settled step; `first` is the state under preload.
pub(crate) fn step_result(
    model: &Model,
    base: &Base,
    frames: &[Frame],
    raw: &Raw,
    first: Option<&Run>,
) -> Result<StepResult, Error> {
    let run = &raw.settled.run;
    let beams = end_forces(model, frames, run, first, raw.preload);
    let pairs = pair_results(&model.pairs, raw);
    let reactions = crate::reactions::reactions(model, base, frames, raw, &pairs, &beams)?;
    Ok(StepResult {
        preload: raw.preload,
        moves: run.moves.clone(),
        references: run.references.clone(),
        reactions,
        pairs,
        beams,
        rounds: raw.settled.rounds,
        undecided: raw.settled.undecided,
        factor_seconds: raw.settled.factor_seconds,
    })
}
