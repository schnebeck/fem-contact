// fem-contact - src/reactions.rs
// Reactions at the supports from the internal forces of elements, pairs and beams.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The reaction at a support is the internal force at its slot less the
//! load there. Internal forces come from the elements that touch the slot,
//! from the springs of the closed pairs (normal stiffness times gap and the
//! shear stress of the law, times area) and from the end forces of the
//! beams, preloads included. The loads are those of the model and those of
//! the step; preloads are part of the beam forces.

use crate::assemble::element_stiffness;
use crate::beam_entries::place_of;
use crate::contact_blend::side;
use crate::error::Error;
use crate::model::{Dof, Model};
use crate::numbering::{Numbering, NONE};
use crate::result::{ContactState, PairResult};
use crate::staged::Base;
use crate::steps::Raw;
use crate::vector::Frame;

/// Adds `value` at the degree of freedom to the forces per slot.
fn add(numbering: &Numbering, internal: &mut [f64], dof: Dof, value: f64) -> Result<(), Error> {
    for (slot, factor) in numbering.expand(dof).ok_or(Error::Model)? {
        internal[slot] += factor * value;
    }
    Ok(())
}

/// Internal forces of the elements that touch a wanted slot.
fn elements(
    model: &Model,
    numbering: &Numbering,
    moves: &[[f64; 3]],
    wanted: &[bool],
    internal: &mut [f64],
) -> Result<(), Error> {
    let touches = |node: &usize| {
        let terms = numbering.terms[*node].iter().flatten();
        terms
            .into_iter()
            .any(|term| term.0 != NONE && wanted[term.0])
    };
    for (element, nodes) in model.elements.iter().enumerate() {
        if !nodes.iter().any(touches) {
            continue;
        }
        let matrix = element_stiffness(model, element)?;
        for p in 0..30 {
            let force: f64 = (0..30)
                .map(|q| matrix[p][q] * moves[nodes[q / 3]][q % 3])
                .sum();
            for (slot, factor) in numbering.terms[nodes[p / 3]][p % 3] {
                if slot != NONE {
                    internal[slot] += factor * force;
                }
            }
        }
    }
    Ok(())
}

/// Internal forces of the springs of the closed pairs.
fn pairs(
    model: &Model,
    numbering: &Numbering,
    results: &[PairResult],
    internal: &mut [f64],
) -> Result<(), Error> {
    for (pair, result) in model.pairs.iter().zip(results) {
        if result.state == ContactState::Open {
            continue;
        }
        let normal = pair.stiffness * result.gap[1];
        let local = [result.shear[0], normal, result.shear[1]];
        let global: [f64; 3] = std::array::from_fn(|axis| {
            pair.area
                * (0..3)
                    .map(|row| local[row] * pair.frame[row][axis])
                    .sum::<f64>()
        });
        for (upper, sign) in [(true, 1.0), (false, -1.0)] {
            for (node, weight) in side(pair, upper) {
                for axis in 0..3 {
                    let value = sign * weight * global[axis];
                    add(numbering, internal, Dof::Node { node, axis }, value)?;
                }
            }
        }
    }
    Ok(())
}

/// Internal forces of the beams from their end forces.
fn beams(
    model: &Model,
    numbering: &Numbering,
    frames: &[Frame],
    forces: &[[f64; 12]],
    internal: &mut [f64],
) -> Result<(), Error> {
    for ((beam, frame), ends) in model.beams.iter().zip(frames).zip(forces) {
        for (place, value) in ends.iter().enumerate() {
            let (coupling, block, axis) = place_of(beam, place);
            for global in 0..3 {
                let component = 3 * block + global;
                let dof = Dof::Reference {
                    coupling,
                    component,
                };
                add(numbering, internal, dof, frame[axis][global] * value)?;
            }
        }
    }
    Ok(())
}

/// Reaction at every support of the model in the settled step.
pub(crate) fn reactions(
    model: &Model,
    base: &Base,
    frames: &[Frame],
    raw: &Raw,
    results: &[PairResult],
    forces: &[[f64; 12]],
) -> Result<Vec<f64>, Error> {
    let numbering = &base.numbering;
    let slot = |support: &(Dof, f64)| numbering.slot(support.0).ok_or(Error::Model);
    let slots: Vec<usize> = model.supports.iter().map(slot).collect::<Result<_, _>>()?;
    if slots.is_empty() {
        return Ok(Vec::new());
    }
    let mut wanted = vec![false; numbering.values.len()];
    for slot in &slots {
        wanted[*slot] = true;
    }
    let mut internal = vec![0.0; numbering.values.len()];
    let moves = &raw.settled.run.moves;
    elements(model, numbering, moves, &wanted, &mut internal)?;
    pairs(model, numbering, results, &mut internal)?;
    beams(model, numbering, frames, forces, &mut internal)?;
    for (dof, value) in model.loads.iter().chain(&raw.loads) {
        add(numbering, &mut internal, *dof, -value)?;
    }
    Ok(slots.iter().map(|slot| internal[*slot]).collect())
}
