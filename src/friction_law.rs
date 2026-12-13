// fem-contact - src/friction_law.rs
// Coulomb's law of one closed pair in its linear form about the solution before.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! A closed pair carries a shear stress in its tangent plane that follows
//! from the distance of the pair from its anchor, the relative position at
//! which the pair is free of shear. While the stiffness of the pair times
//! that distance stays below friction times pressure the pair sticks and
//! its spring has the stiffness of the pair. Beyond the limit the pair
//! slides: its shear stress has the size of Coulomb's limit and points
//! along the distance. A round solves the law of a sliding pair in its
//! linear form about the solution before: the limit stress as a force, no
//! stiffness along the slip and the stiffness limit / distance across it.

/// Stiffness that a sliding pair keeps in every direction of the plane,
/// relative to its contact stiffness; it holds a body in place that only
/// friction holds.
pub(crate) const FLOOR: f64 = 1e-7;
/// Largest difference of the stresses used and the stresses of the law,
/// summed over the closed area, relative to the sum of the stresses.
pub const TOLERANCE: f64 = 1e-4;

/// Law of one pair in the plane, as the next round uses it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Law {
    Stick,
    /// Slides along `along` with the shear stress `limit`; `across` is the
    /// stiffness across the slip per area.
    Slip {
        along: [f64; 2],
        limit: f64,
        across: f64,
    },
}

/// Shear stress of the linear form of a law at the distance `away` for a
/// pair of the stiffness `stiffness` per area.
pub(crate) fn used(law: &Law, away: [f64; 2], stiffness: f64) -> [f64; 2] {
    match law {
        Law::Stick => [stiffness * away[0], stiffness * away[1]],
        Law::Slip {
            along,
            limit,
            across,
        } => {
            let side = across * (along[0] * away[1] - along[1] * away[0]);
            let floor = FLOOR * stiffness;
            [
                limit * along[0] - side * along[1] + floor * away[0],
                limit * along[1] + side * along[0] + floor * away[1],
            ]
        }
    }
}

/// The law of a pair at the distance `away` under the pressure and its
/// shear stress there.
pub(crate) fn law(friction: f64, pressure: f64, away: [f64; 2], stiffness: f64) -> (Law, [f64; 2]) {
    let length = away[0].hypot(away[1]);
    let limit = friction * pressure;
    if stiffness * length <= limit {
        return (Law::Stick, used(&Law::Stick, away, stiffness));
    }
    let slip = Law::Slip {
        along: [away[0] / length, away[1] / length],
        limit,
        across: limit / length,
    };
    (slip, used(&slip, away, stiffness))
}

/// The law of a pair that is open in the solution: should it close in the
/// next round it enters sliding along its distance from the anchor with no
/// shear stress yet, so that its first round carries no sticking stress
/// from an anchor it has moved away from while open.
pub(crate) fn onset(away: [f64; 2], stiffness: f64) -> Law {
    let length = away[0].hypot(away[1]);
    if length * stiffness < 1e-9 {
        return Law::Stick;
    }
    Law::Slip {
        along: [away[0] / length, away[1] / length],
        limit: 0.0,
        across: 0.0,
    }
}
