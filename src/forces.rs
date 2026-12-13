// fem-contact - src/forces.rs
// Node forces of the elements and section forces of a free body.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The node forces of an element are its stiffness times the displacements
//! of its nodes: the forces the element takes from its nodes. Cut a body
//! along a surface of nodes and take the elements on one side as the free
//! body; the node forces of those elements at the cut nodes, summed, are
//! the section force the other side exerts, with its moment about a point.

use crate::assemble::element_stiffness;
use crate::error::Error;
use crate::model::Model;
use crate::vector::{cross, sub};

/// Node forces of one element for the displacements `moves`, in x, y, z
/// per element node.
pub fn element_forces(
    model: &Model,
    moves: &[[f64; 3]],
    element: usize,
) -> Result<[[f64; 3]; 10], Error> {
    let nodes = *model.elements.get(element).ok_or(Error::Model)?;
    if nodes.iter().any(|node| *node >= moves.len()) {
        return Err(Error::Model);
    }
    let matrix = element_stiffness(model, element)?;
    let mut found = [[0.0; 3]; 10];
    for p in 0..30 {
        found[p / 3][p % 3] = (0..30)
            .map(|q| matrix[p][q] * moves[nodes[q / 3]][q % 3])
            .sum();
    }
    Ok(found)
}

/// Section force and moment about `point` that the elements `elements`
/// take from the nodes `cut`: forces x, y, z, then moments about x, y, z.
pub fn section_forces(
    model: &Model,
    moves: &[[f64; 3]],
    elements: &[usize],
    cut: &[usize],
    point: [f64; 3],
) -> Result<[f64; 6], Error> {
    let mut on_cut = vec![false; model.nodes.len()];
    for node in cut {
        *on_cut.get_mut(*node).ok_or(Error::Model)? = true;
    }
    let mut found = [0.0; 6];
    for element in elements {
        let forces = element_forces(model, moves, *element)?;
        for (place, node) in model.elements[*element].iter().enumerate() {
            if !on_cut[*node] {
                continue;
            }
            let arm = sub(model.nodes[*node], point);
            let moment = cross(arm, forces[place]);
            for axis in 0..3 {
                found[axis] += forces[place][axis];
                found[3 + axis] += moment[axis];
            }
        }
    }
    Ok(found)
}
