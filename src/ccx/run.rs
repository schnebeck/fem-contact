// fem-contact - src/ccx/run.rs
// Solution of every step of a deck and the node forces CalculiX reports as RF.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The steps of a deck hold no contact, so each one is a linear problem of
//! its own: the model gets the supports and loads of the step and is
//! solved in one factorisation. Only nodes of elements take part; a support
//! of another node changes nothing and is passed over, a load on one is
//! refused. The node forces are the element forces summed at every node,
//! which is what CalculiX prints as RF: the reaction at a held degree of
//! freedom and the applied load at a free one.

use crate::forces::element_forces;
use crate::model::{Dof, Limits, Model};
use crate::solve::solve;

use super::cards::{fail, DeckError};
use super::deck::Deck;

/// Results of one step for every node of the deck.
#[derive(Debug, Clone, PartialEq)]
pub struct Outcome {
    /// Total time at the end of the step, one per step as CalculiX counts.
    pub time: f64,
    pub moves: Vec<[f64; 3]>,
    pub forces: Vec<[f64; 3]>,
}

/// Why a deck cannot be solved.
#[derive(Debug, Clone, PartialEq)]
pub enum RunError {
    Deck(DeckError),
    Solver { step: usize, error: crate::Error },
}

impl std::fmt::Display for RunError {
    fn fmt(&self, out: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            RunError::Deck(error) => write!(out, "{error}"),
            RunError::Solver { step, error } => write!(out, "step {step}: {error}"),
        }
    }
}

impl std::error::Error for RunError {}

fn base(deck: &Deck) -> (Model, Vec<usize>) {
    let mut map = vec![usize::MAX; deck.nodes.len()];
    let mut nodes = Vec::new();
    for element in &deck.elements {
        for node in element {
            if map[*node] == usize::MAX {
                map[*node] = nodes.len();
                nodes.push(deck.nodes[*node]);
            }
        }
    }
    let elements = deck
        .elements
        .iter()
        .map(|element| element.map(|node| map[node]))
        .collect();
    let model = Model {
        nodes,
        elements,
        materials: deck.materials.iter().map(|(_, elastic)| *elastic).collect(),
        element_material: deck.element_material.clone(),
        ..Model::default()
    };
    (model, map)
}

/// Solves every step of the deck.
pub fn run(deck: &Deck, limits: &Limits) -> Result<Vec<Outcome>, RunError> {
    let (mut model, map) = base(deck);
    let mut outcomes = Vec::with_capacity(deck.steps.len());
    for (index, step) in deck.steps.iter().enumerate() {
        model.supports.clear();
        model.loads.clear();
        for (node, axis, value) in &step.supports {
            if map[*node] != usize::MAX {
                model.supports.push((
                    Dof::Node {
                        node: map[*node],
                        axis: *axis,
                    },
                    *value,
                ));
            }
        }
        for (node, axis, value) in &step.loads {
            if map[*node] == usize::MAX {
                let message = format!(
                    "node {} carries a load but belongs to no element",
                    deck.node_ids[*node]
                );
                return Err(RunError::Deck(fail::<()>(step.line, message).unwrap_err()));
            }
            model.loads.push((
                Dof::Node {
                    node: map[*node],
                    axis: *axis,
                },
                *value,
            ));
        }
        let solver = |error| RunError::Solver {
            step: index + 1,
            error,
        };
        let solution = solve(&model, limits).map_err(solver)?;
        let mut forces = vec![[0.0; 3]; model.nodes.len()];
        for element in 0..model.elements.len() {
            let found = element_forces(&model, &solution.moves, element).map_err(solver)?;
            for (node, force) in model.elements[element].iter().zip(found) {
                for axis in 0..3 {
                    forces[*node][axis] += force[axis];
                }
            }
        }
        let spread = |values: &[[f64; 3]]| -> Vec<[f64; 3]> {
            map.iter()
                .map(|at| {
                    if *at == usize::MAX {
                        [0.0; 3]
                    } else {
                        values[*at]
                    }
                })
                .collect()
        };
        outcomes.push(Outcome {
            time: (index + 1) as f64,
            moves: spread(&solution.moves),
            forces: spread(&forces),
        });
    }
    Ok(outcomes)
}
