// fem-contact - src/solve.rs
// Solves a linear static model with a sparse Cholesky factorisation.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use std::time::Instant;

use faer::linalg::solvers::Solve;
use faer::sparse::{SparseColMat, Triplet};
use faer::{Mat, Side};

use crate::assemble::{assemble, element_stiffness};
use crate::error::Error;
use crate::model::{Limits, Model, Solution, Stats};
use crate::numbering::{number, Numbering, NONE};

/// Displacement of every node from the values of the slots.
fn node_moves(numbering: &Numbering) -> Vec<[f64; 3]> {
    let value = |terms: &[(usize, f64); 3]| {
        let part = |term: &(usize, f64)| {
            if term.0 == NONE {
                0.0
            } else {
                term.1 * numbering.values[term.0]
            }
        };
        terms.iter().map(part).sum::<f64>()
    };
    numbering
        .terms
        .iter()
        .map(|node| [value(&node[0]), value(&node[1]), value(&node[2])])
        .collect()
}

/// Internal forces of the elements, gathered per slot.
fn internal_forces(
    model: &Model,
    numbering: &Numbering,
    moves: &[[f64; 3]],
) -> Result<Vec<f64>, Error> {
    let mut forces = vec![0.0; numbering.values.len()];
    for element in 0..model.elements.len() {
        let matrix = element_stiffness(model, element)?;
        let nodes = model.elements[element];
        for p in 0..30 {
            let force: f64 = (0..30)
                .map(|q| matrix[p][q] * moves[nodes[q / 3]][q % 3])
                .sum();
            for (slot, factor) in numbering.terms[nodes[p / 3]][p % 3] {
                if slot != NONE {
                    forces[slot] += factor * force;
                }
            }
        }
    }
    Ok(forces)
}

/// Solves a linear model of elements, couplings, supports and loads in one
/// factorisation. The result holds the displacements, the motion of the
/// reference points and the reactions at the supports. Beams and contact
/// pairs need the load steps of `analyse`; a model with them is refused.
pub fn solve(model: &Model, limits: &Limits) -> Result<Solution, Error> {
    crate::pool::run(|| solve_on_pool(model, limits))
}

fn solve_on_pool(model: &Model, limits: &Limits) -> Result<Solution, Error> {
    let started = Instant::now();
    crate::validate::check(model)?;
    if !model.beams.is_empty() || !model.pairs.is_empty() {
        return Err(Error::Model);
    }
    let mut numbering = number(model)?;
    let unknowns = numbering.unknowns;
    if unknowns > limits.unknowns || unknowns > u32::MAX as usize {
        return Err(Error::SystemLimit {
            unknowns,
            entries: 0,
        });
    }
    let system = assemble(model, &numbering, limits.entries)?;
    let entries = system.entries.len();
    let triplets: Vec<Triplet<usize, usize, f64>> = system
        .entries
        .iter()
        .map(|entry| Triplet::new(entry.1 as usize, entry.0 as usize, entry.2))
        .collect();
    let matrix = SparseColMat::<usize, f64>::try_new_from_triplets(unknowns, unknowns, &triplets);
    let matrix = matrix.map_err(|_| Error::Model)?;
    drop(triplets);
    let assemble_seconds = started.elapsed().as_secs_f64();

    let factoring = Instant::now();
    let factors = matrix
        .sp_cholesky(Side::Lower)
        .map_err(|_| Error::NotHeld)?;
    let factor_seconds = factoring.elapsed().as_secs_f64();

    let solving = Instant::now();
    let mut unknown_values = Mat::<f64>::from_fn(unknowns, 1, |row, _| system.forces[row]);
    factors.solve_in_place(&mut unknown_values);
    for slot in 0..numbering.equations.len() {
        if numbering.equations[slot] != NONE {
            numbering.values[slot] = unknown_values[(numbering.equations[slot], 0)];
        }
    }
    let solve_seconds = solving.elapsed().as_secs_f64();

    let moves = node_moves(&numbering);
    let internal = internal_forces(model, &numbering, &moves)?;
    let mut applied = vec![0.0; numbering.values.len()];
    for (dof, value) in &model.loads {
        for (slot, factor) in numbering.expand(*dof).ok_or(Error::Model)? {
            applied[slot] += factor * value;
        }
    }
    let largest = internal
        .iter()
        .fold(0.0_f64, |most, force| most.max(force.abs()));
    let unbalance = |slot: usize| (internal[slot] - applied[slot]).abs();
    let open = (0..internal.len()).filter(|slot| numbering.equations[*slot] != NONE);
    let residual = open.map(unbalance).fold(0.0, f64::max) / largest.max(f64::MIN_POSITIVE);
    let sound = moves.iter().flatten().all(|value| value.is_finite());
    if !sound || residual > limits.residual {
        return Err(Error::Residual { found: residual });
    }
    let reaction = |support: &(crate::model::Dof, f64)| {
        let slot = numbering.slot(support.0).unwrap_or(0);
        internal[slot] - applied[slot]
    };
    let reference = |index: usize| numbering.reference(index, &numbering.values);
    Ok(Solution {
        reactions: model.supports.iter().map(reaction).collect(),
        references: (0..model.couplings.len()).map(reference).collect(),
        moves,
        stats: Stats {
            unknowns,
            entries,
            assemble_seconds,
            factor_seconds,
            solve_seconds,
            residual,
        },
    })
}
