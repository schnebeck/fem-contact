// fem-contact - src/round.rs
// One solution of the staged model: numeric factorisation, substitution and check.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! A round fills the values of its matrix at the fixed places, factorises
//! them numerically and substitutes the forces. The solution is checked
//! against the equations of the round before it is handed out.

use std::time::Instant;

use faer::Mat;

use crate::error::Error;
use crate::factors::Factors;
use crate::model::Limits;
use crate::numbering::NONE;
use crate::staged::{Base, Entry, Run};

/// Residual of a round against the limit of the run; the rounds before
/// the last solve only this far.
const ROUGH: f64 = 0.5;

fn substitute(factors: &Factors, right: &[f64], goal: f64) -> Vec<f64> {
    let mut solved = Mat::<f64>::from_fn(right.len(), 1, |row, _| right[row]);
    factors.solve_to(solved.as_mut(), goal);
    (0..right.len()).map(|row| solved[(row, 0)]).collect()
}

/// A round solved short of full accuracy, kept so that the last round can
/// be finished without a new factorisation.
#[derive(Debug, Clone)]
pub struct Pending {
    factors: Factors,
    added: Vec<Entry>,
    forces: Vec<f64>,
    solved: Vec<f64>,
}

fn largest(values: &[f64]) -> f64 {
    values
        .iter()
        .fold(0.0_f64, |most, value| most.max(value.abs()))
}

impl Base {
    /// Solves the base with the added entries for the forces.
    pub fn run(&self, added: &[Entry], forces: &[f64], limits: &Limits) -> Result<Run, Error> {
        let unknowns = self.numbering.unknowns;
        if forces.len() != unknowns {
            return Err(Error::Model);
        }
        let started = Instant::now();
        let filled = self.pattern.as_ref().and_then(|pattern| {
            let values = pattern.filled(added)?;
            Some(pattern.factorise(&values))
        });
        let factors = match filled {
            Some(factors) => factors?,
            None => self.factorise_listed(added)?,
        };
        let factor_seconds = started.elapsed().as_secs_f64();
        let goal = ROUGH * limits.residual;
        let solved = substitute(&factors, forces, goal);
        crate::trace::line(|| {
            let seconds = crate::trace::since(started) - factor_seconds;
            format!("factorised in {factor_seconds:.3} s, substituted in {seconds:.3} s")
        });
        self.checked(added, forces, &solved, limits)?;
        let mut run = self.spread(&solved, factor_seconds);
        if factors.inexact() {
            let (added, forces) = (added.to_vec(), forces.to_vec());
            run.pending = Some(Box::new(Pending {
                factors,
                added,
                forces,
                solved,
            }));
        }
        Ok(run)
    }

    /// Brings a round solved short of full accuracy to full accuracy with
    /// the factor it kept.
    pub fn finish(&self, run: Run, limits: &Limits) -> Result<Run, Error> {
        let Some(pending) = run.pending else {
            return Ok(run);
        };
        let Pending {
            factors,
            added,
            forces,
            mut solved,
        } = *pending;
        let started = Instant::now();
        factors.finish(&forces, &mut solved);
        crate::trace::line(|| format!("finished in {:.3} s", crate::trace::since(started)));
        self.checked(&added, &forces, &solved, limits)?;
        Ok(self.spread(&solved, run.factor_seconds))
    }

    /// Ends with the residual error unless the solution satisfies the
    /// equations to the limit of the run.
    fn checked(
        &self,
        added: &[Entry],
        forces: &[f64],
        solved: &[f64],
        limits: &Limits,
    ) -> Result<(), Error> {
        let mut left = vec![0.0; solved.len()];
        for (column, row, value) in self.entries.iter().chain(added.iter()) {
            let (column, row) = (*column as usize, *row as usize);
            left[row] += value * solved[column];
            if row != column {
                left[column] += value * solved[row];
            }
        }
        let most = largest(forces);
        let unbalance = left
            .iter()
            .zip(forces)
            .map(|(left, force)| (left - force).abs());
        let residual = unbalance.fold(0.0, f64::max) / most.max(f64::MIN_POSITIVE);
        let sound = solved.iter().all(|value| value.is_finite());
        if !sound || (most > 0.0 && residual > limits.residual) {
            return Err(Error::Residual { found: residual });
        }
        Ok(())
    }

    /// The solution as displacements of the nodes and motions of the
    /// reference points; held slots take their prescribed values.
    fn spread(&self, solved: &[f64], factor_seconds: f64) -> Run {
        let numbering = &self.numbering;
        let value = |slot: usize| match numbering.equations[slot] {
            NONE => numbering.values[slot],
            equation => solved[equation],
        };
        let values: Vec<f64> = (0..numbering.equations.len()).map(value).collect();
        let part = |term: &(usize, f64)| match term.0 {
            NONE => 0.0,
            slot => term.1 * values[slot],
        };
        let along = |terms: &[(usize, f64); 3]| terms.iter().map(part).sum::<f64>();
        let node =
            |terms: &[[(usize, f64); 3]; 3]| [along(&terms[0]), along(&terms[1]), along(&terms[2])];
        let count = (values.len() - numbering.references) / 6;
        let reference = |index: usize| numbering.reference(index, &values);
        Run {
            moves: numbering.terms.iter().map(node).collect(),
            references: (0..count).map(reference).collect(),
            factor_seconds,
            pending: None,
        }
    }
}
