// fem-contact - src/pair.rs
// A contact pair: two coincident nodes with their frame, area, stiffness and friction.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use crate::contact_blend::{side_motion, Blend};
use crate::vector::{frame, to_local, Frame};

/// Two coincident nodes of two bodies with the area they stand for. The
/// rows of `frame` are the first tangent, the normal and the second
/// tangent; the normal points from the lower side to the upper side, so a
/// positive gap along it opens the pair. A pair with a blend has a point of
/// a face in place of one node, see `contact_blend`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pair {
    pub lower: usize,
    pub upper: usize,
    pub frame: Frame,
    pub area: f64,
    /// Spring stiffness per area along the normal and in the plane.
    pub stiffness: f64,
    /// Coefficient of friction; zero for a frictionless pair.
    pub friction: f64,
    pub blend: Option<Blend>,
    /// Number of the contact face the pair belongs to, for the caller's
    /// sums over a face; the calculation carries it along unread.
    pub group: usize,
}

impl Pair {
    /// A frictionless pair; `None` for a normal without length.
    pub fn new(
        lower: usize,
        upper: usize,
        normal: [f64; 3],
        area: f64,
        stiffness: f64,
    ) -> Option<Pair> {
        Some(Pair {
            lower,
            upper,
            frame: frame(normal)?,
            area,
            stiffness,
            friction: 0.0,
            blend: None,
            group: 0,
        })
    }

    /// The pair with the coefficient of friction `friction`.
    pub fn with_friction(mut self, friction: f64) -> Pair {
        self.friction = friction;
        self
    }

    /// The pair as part of the contact face `group`.
    pub fn with_group(mut self, group: usize) -> Pair {
        self.group = group;
        self
    }

    /// Unit normal from the lower to the upper side.
    pub fn normal(&self) -> [f64; 3] {
        self.frame[1]
    }
}

/// Displacement of the upper side relative to the lower one in the frame
/// of the pair: first tangent, normal, second tangent.
pub fn gap(pair: &Pair, moves: &[[f64; 3]]) -> [f64; 3] {
    let [lower, upper] = [false, true].map(|upper| side_motion(pair, upper, moves));
    to_local(&pair.frame, [0, 1, 2].map(|axis| upper[axis] - lower[axis]))
}
