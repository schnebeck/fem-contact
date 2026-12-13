// fem-contact - src/spread.rs
// Distributing couplings: a reference point that follows the mean motion of its nodes.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! A distributing coupling moves its reference point with the weighted
//! mean motion of its nodes, the kind other programs call RBE3. The nodes
//! keep their own degrees of freedom, and the coupling adds no stiffness
//! between them. With weights w_i that sum to one, the centre
//! c = sum w_i x_i and the arms a_i = x_i - c, the mean rotation is
//! theta = J^-1 sum w_i a_i x u_i with J = sum w_i (|a_i|^2 I - a_i a_i^T),
//! and the reference point p moves by u_mean + theta x (p - c). The six
//! motions of the point are therefore fixed sums of node displacements; the
//! numbering replaces them by these sums, and forces at the point spread
//! to the nodes in the same proportions.
//!
//! The weight of a node is the area it stands for on the element faces
//! whose six nodes all lie in the set: a twelfth of a face for a corner, a
//! quarter for a mid-side node. A set without such faces weighs its nodes
//! equally.

use crate::model::{Coupling, Model};
use crate::vector::{cross, dot, sub, Vector};

/// Inverse of a symmetric 3 x 3 matrix; `None` when it is nearly singular.
fn inverse(m: [Vector; 3], scale: f64) -> Option<[Vector; 3]> {
    let rows = [cross(m[1], m[2]), cross(m[2], m[0]), cross(m[0], m[1])];
    let determinant = dot(m[0], rows[0]);
    // A NaN determinant fails the comparison as well.
    let regular = determinant.abs() > 1e-9 * scale.powi(3);
    if !regular {
        return None;
    }
    // The cross products of the rows are the columns of the inverse.
    Some([0, 1, 2].map(|row| [0, 1, 2].map(|column| rows[column][row] / determinant)))
}

/// Area weights of the nodes, summing to one.
fn weights(model: &Model, nodes: &[usize]) -> Vec<f64> {
    let found = crate::areas::node_areas(&model.nodes, &model.elements, nodes);
    let total: f64 = found.iter().sum();
    if total > 0.0 {
        found.iter().map(|weight| weight / total).collect()
    } else {
        vec![1.0 / nodes.len() as f64; nodes.len()]
    }
}

/// One node displacement in a sum: node, axis and factor.
pub type Share = (usize, usize, f64);

/// The six motions of the reference point as sums of node displacements:
/// displacements along x, y, z, then rotations about x, y, z. `None` when
/// the nodes lie on one line and fix no rotation.
pub fn expansion(model: &Model, coupling: &Coupling) -> Option<[Vec<Share>; 6]> {
    let nodes = &coupling.nodes;
    let weights = weights(model, nodes);
    let place = |node: &usize| model.nodes[*node];
    let mut centre = [0.0; 3];
    for (node, weight) in nodes.iter().zip(&weights) {
        for axis in 0..3 {
            centre[axis] += weight * place(node)[axis];
        }
    }
    let arms: Vec<Vector> = nodes.iter().map(|node| sub(place(node), centre)).collect();
    let mut inertia = [[0.0; 3]; 3];
    let mut gyration = 0.0;
    for (arm, weight) in arms.iter().zip(&weights) {
        let square = dot(*arm, *arm);
        gyration += weight * square;
        for row in 0..3 {
            inertia[row][row] += weight * square;
            for column in 0..3 {
                inertia[row][column] -= weight * arm[row] * arm[column];
            }
        }
    }
    let turn = inverse(inertia, gyration)?;
    let offset = sub(coupling.point, centre);
    let mut found: [Vec<Share>; 6] = Default::default();
    for (index, (arm, weight)) in arms.iter().zip(&weights).enumerate() {
        for component in 0..3 {
            let mut unit = [0.0; 3];
            unit[component] = 1.0;
            let lever = cross(*arm, unit);
            let rotation = [0, 1, 2].map(|row| weight * dot(turn[row], lever));
            let shift = cross(rotation, offset);
            for axis in 0..3 {
                let own = if axis == component { *weight } else { 0.0 };
                found[axis].push((nodes[index], component, own + shift[axis]));
                found[3 + axis].push((nodes[index], component, rotation[axis]));
            }
        }
    }
    Some(found)
}
