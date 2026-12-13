// fem-contact - src/contact_blend.rs
// Sides of a contact pair: a node, or a point of a face blended from its nodes.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! A pair joins two coincident nodes. Where the meshes of two bodies do
//! not match, a node of one body meets the other body at a point of one of
//! its faces; that side of the pair moves with the six face nodes times
//! their shape function values at the point, which the caller supplies as
//! weights.

use crate::contact::Pair;
use crate::error::Error;
use crate::model::Dof;
use crate::staged::Base;

/// A point of a face with six nodes in place of one side of a pair.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Blend {
    pub nodes: [usize; 6],
    pub weights: [f64; 6],
    /// Whether the point takes the place of the upper side.
    pub upper: bool,
}

/// Nodes and factors of one side of the pair.
pub(crate) fn side(pair: &Pair, upper: bool) -> Vec<(usize, f64)> {
    match pair.blend {
        Some(blend) if blend.upper == upper => {
            blend.nodes.iter().copied().zip(blend.weights).collect()
        }
        _ => vec![(if upper { pair.upper } else { pair.lower }, 1.0)],
    }
}

/// Displacement of one side of the pair.
pub fn side_motion(pair: &Pair, upper: bool, moves: &[[f64; 3]]) -> [f64; 3] {
    let mut found = [0.0; 3];
    for (node, weight) in side(pair, upper) {
        for axis in 0..3 {
            found[axis] += weight * moves[node][axis];
        }
    }
    found
}

/// Displacement of one side of the pair along an axis as a sum of
/// unknowns times factors.
pub fn side_terms(
    base: &Base,
    pair: &Pair,
    upper: bool,
    axis: usize,
) -> Result<Vec<(usize, f64)>, Error> {
    let mut terms = Vec::new();
    for (node, weight) in side(pair, upper) {
        let more = base.terms(Dof::Node { node, axis })?;
        terms.extend(
            more.into_iter()
                .map(|(unknown, factor)| (unknown, weight * factor)),
        );
    }
    Ok(terms)
}
