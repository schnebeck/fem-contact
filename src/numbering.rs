// fem-contact - src/numbering.rs
// Numbers the unknowns and expresses every node displacement by them.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use crate::error::Error;
use crate::model::{Dof, Model};

/// Marks a degree of freedom that carries no equation.
pub const NONE: usize = usize::MAX;

/// One node displacement as a sum of up to three slots times a factor. A free
/// node has one term; a coupled node has the displacement of its reference
/// point and two rotation terms.
pub type Terms = [(usize, f64); 3];

/// The six motions of a distributing coupling as sums of slots times factors.
pub type Sums = [Vec<(usize, f64)>; 6];

/// The slots of the model are the displacements of the uncoupled nodes and
/// the six motions of every reference point. A slot is an unknown with an
/// equation number or it is prescribed.
#[derive(Debug, Clone, PartialEq)]
pub struct Numbering {
    /// Terms of the three displacements of every node.
    pub terms: Vec<[Terms; 3]>,
    /// Equation number of every slot, `NONE` for a prescribed one.
    pub equations: Vec<usize>,
    /// Value of every slot; zero for the unknowns until they are solved.
    pub values: Vec<f64>,
    pub unknowns: usize,
    /// First slot of the reference points.
    pub references: usize,
    /// For a distributing coupling, its six motions as sums of slots times
    /// factors; its own six slots carry no equation then.
    pub spread: Vec<Option<Sums>>,
}

impl Numbering {
    pub fn slot(&self, dof: Dof) -> Option<usize> {
        match dof {
            Dof::Node { node, axis } if axis < 3 => {
                let [(slot, factor), (_, second), (_, third)] = *self.terms.get(node)?.get(axis)?;
                (factor == 1.0 && second == 0.0 && third == 0.0).then_some(slot)
            }
            Dof::Local { node, axis } if axis < 3 && node < self.terms.len() => {
                Some(3 * node + axis)
            }
            Dof::Reference {
                coupling,
                component,
            } if component < 6 => {
                let slot = self.references + 6 * coupling + component;
                (slot < self.equations.len()).then_some(slot)
            }
            _ => None,
        }
    }

    /// The degree of freedom as a sum of slots times factors.
    pub fn expand(&self, dof: Dof) -> Option<Vec<(usize, f64)>> {
        match dof {
            Dof::Node { node, axis } if axis < 3 => {
                let terms = self.terms.get(node)?[axis];
                Some(terms.into_iter().filter(|term| term.0 != NONE).collect())
            }
            Dof::Reference {
                coupling,
                component,
            } if component < 6 => match self.spread.get(coupling)? {
                Some(sums) => Some(sums[component].clone()),
                None => Some(vec![(self.slot(dof)?, 1.0)]),
            },
            other => Some(vec![(self.slot(other)?, 1.0)]),
        }
    }

    /// The six motions of a reference point from the values of the slots.
    pub fn reference(&self, coupling: usize, values: &[f64]) -> [f64; 6] {
        let first = self.references + 6 * coupling;
        let value = |terms: &Vec<(usize, f64)>| {
            terms
                .iter()
                .map(|(slot, factor)| factor * values[*slot])
                .sum()
        };
        match self.spread.get(coupling) {
            Some(Some(sums)) => [0, 1, 2, 3, 4, 5].map(|component| value(&sums[component])),
            _ => [0, 1, 2, 3, 4, 5].map(|component| values[first + component]),
        }
    }
}

/// Slot sums of the distributing couplings; the nodes of one must be free
/// of rigid couplings.
fn spread_sums(
    model: &Model,
    terms: &[[Terms; 3]],
    coupled: &[bool],
) -> Result<Vec<Option<Sums>>, Error> {
    let mut found = Vec::with_capacity(model.couplings.len());
    for coupling in &model.couplings {
        if !coupling.spread {
            found.push(None);
            continue;
        }
        if coupling
            .nodes
            .iter()
            .any(|node| *node >= coupled.len() || coupled[*node])
        {
            return Err(Error::Model);
        }
        let shares = crate::spread::expansion(model, coupling).ok_or(Error::Model)?;
        let sums = shares.map(|component| {
            let mut sum = Vec::new();
            for (node, axis, factor) in component {
                for (slot, part) in terms[node][axis] {
                    if slot != NONE {
                        sum.push((slot, factor * part));
                    }
                }
            }
            sum
        });
        found.push(Some(sums));
    }
    Ok(found)
}

/// Builds the numbering. A node in two couplings, a support at a coupled
/// node or a name that does not exist ends with the model error.
pub fn number(model: &Model) -> Result<Numbering, Error> {
    let count = model.nodes.len();
    let references = 3 * count;
    let free =
        |node: usize| [0, 1, 2].map(|axis| [(3 * node + axis, 1.0), (NONE, 0.0), (NONE, 0.0)]);
    let mut terms: Vec<[Terms; 3]> = (0..count).map(free).collect();
    let mut coupled = vec![false; count];
    let rigid = model
        .couplings
        .iter()
        .enumerate()
        .filter(|(_, coupling)| !coupling.spread);
    for (index, coupling) in rigid {
        let base = references + 6 * index;
        for node in &coupling.nodes {
            if *node >= count || coupled[*node] {
                return Err(Error::Model);
            }
            coupled[*node] = true;
            let place = model.nodes[*node];
            let arm = [0, 1, 2].map(|axis| place[axis] - coupling.point[axis]);
            // Displacement of the reference point plus rotation cross arm.
            terms[*node] = [
                [(base, 1.0), (base + 4, arm[2]), (base + 5, -arm[1])],
                [(base + 1, 1.0), (base + 5, arm[0]), (base + 3, -arm[2])],
                [(base + 2, 1.0), (base + 3, arm[1]), (base + 4, -arm[0])],
            ];
        }
    }
    // A node with a frame moves by its three slots along the local axes.
    for (node, axes) in &model.frames {
        if *node >= count || coupled[*node] {
            return Err(Error::Model);
        }
        let slot = 3 * node;
        terms[*node] =
            [0, 1, 2].map(|axis| [0, 1, 2].map(|local| (slot + local, axes[local][axis])));
    }
    let slots = references + 6 * model.couplings.len();
    let spread = spread_sums(model, &terms, &coupled)?;
    let mut numbering = Numbering {
        terms,
        equations: vec![0; slots],
        values: vec![0.0; slots],
        unknowns: 0,
        references,
        spread,
    };
    for (index, sums) in numbering.spread.iter().enumerate() {
        if sums.is_some() {
            for component in 0..6 {
                numbering.equations[references + 6 * index + component] = NONE;
            }
        }
    }
    for node in (0..count).filter(|node| coupled[*node]) {
        for axis in 0..3 {
            numbering.equations[3 * node + axis] = NONE;
        }
    }
    // A node that no element uses has no stiffness; it carries no equation.
    let mut used = vec![false; count];
    for element in &model.elements {
        for node in element {
            *used.get_mut(*node).ok_or(Error::Model)? = true;
        }
    }
    for node in (0..count).filter(|node| !used[*node]) {
        for axis in 0..3 {
            numbering.equations[3 * node + axis] = NONE;
        }
    }
    for (dof, value) in &model.supports {
        let slot = numbering.slot(*dof).ok_or(Error::Model)?;
        let coupled_node = match dof {
            Dof::Node { node, .. } | Dof::Local { node, .. } => coupled[*node],
            Dof::Reference { coupling, .. } => numbering.spread[*coupling].is_some(),
        };
        if coupled_node || !value.is_finite() {
            return Err(Error::Model);
        }
        numbering.equations[slot] = NONE;
        numbering.values[slot] = *value;
    }
    for slot in 0..slots {
        if numbering.equations[slot] != NONE {
            numbering.equations[slot] = numbering.unknowns;
            numbering.unknowns += 1;
        }
    }
    Ok(numbering)
}
