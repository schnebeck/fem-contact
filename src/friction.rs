// fem-contact - src/friction.rs
// Coulomb friction of the closed pairs: secant springs in the tangent plane.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The law of every pair follows `friction_law`. State, direction and
//! pressure follow from the solution of the round before; the rounds end
//! when the stresses used and the stresses of the law agree. A pair that
//! closes enters its first closed round sliding without shear, since its
//! anchor may lie far behind the place where it touches; the round after
//! gives it its law. A sliding pair that comes back past its anchor turns
//! and sticks from the turning point. At the end of a load step the anchors
//! move by the slip, so the next step starts from the slid state.

use crate::contact::{gap, relative, Pair};
use crate::error::Error;
pub use crate::friction_law::Law;
use crate::friction_law::{law, onset, used, FLOOR};
use crate::staged::{Base, Entry};

/// Friction state of all pairs.
#[derive(Debug, Clone, PartialEq)]
pub struct Slide {
    /// Whether closed pairs follow Coulomb's law; without it they stick.
    pub coulomb: bool,
    /// Relative position along the two tangents at which a pair is free
    /// of shear.
    pub anchors: Vec<[f64; 2]>,
    pub laws: Vec<Law>,
}

/// Distance of a pair from its anchor in the tangent plane.
pub(crate) fn reach(pair: &Pair, anchor: &[f64; 2], moves: &[[f64; 3]]) -> [f64; 2] {
    let apart = gap(pair, moves);
    [apart[0] - anchor[0], apart[2] - anchor[1]]
}

pub(crate) fn pressure(pair: &Pair, moves: &[[f64; 3]]) -> f64 {
    (-gap(pair, moves)[1] * pair.stiffness).max(0.0)
}

impl Slide {
    pub fn new(pairs: usize, coulomb: bool) -> Slide {
        Slide {
            coulomb,
            anchors: vec![[0.0; 2]; pairs],
            laws: vec![Law::Stick; pairs],
        }
    }

    /// Entries of the springs of one closed pair in the plane and the
    /// forces of its law at the anchor.
    pub(crate) fn add(
        &self,
        base: &Base,
        index: usize,
        pair: &Pair,
        entries: &mut Vec<Entry>,
        forces: &mut [f64],
    ) -> Result<(), Error> {
        let terms = [relative(base, pair, 0)?, relative(base, pair, 2)?];
        let anchor = self.anchors[index];
        // The stress at the pair's own place is the part of the linear
        // form that does not depend on the motion.
        let fixed = used(&self.laws[index], [-anchor[0], -anchor[1]], pair.stiffness);
        for place in 0..2 {
            for (equation, factor) in &terms[place] {
                forces[*equation] -= factor * fixed[place] * pair.area;
            }
        }
        let isotropic = match self.laws[index] {
            Law::Stick => pair.stiffness,
            Law::Slip { along, across, .. } => {
                let scale = |factor: f64| move |term: &(usize, f64)| (term.0, factor * term.1);
                let mut side: Vec<(usize, f64)> = terms[0].iter().map(scale(-along[1])).collect();
                side.extend(terms[1].iter().map(scale(along[0])));
                base.form(entries, &side, across * pair.area);
                FLOOR * pair.stiffness
            }
        };
        for place in 0..2 {
            base.form(entries, &terms[place], isotropic * pair.area);
        }
        Ok(())
    }

    /// Pressure and shear stress along the two tangents of a pair in the
    /// solution.
    pub fn stress(&self, index: usize, pair: &Pair, closed: bool, moves: &[[f64; 3]]) -> [f64; 3] {
        if !closed {
            return [0.0; 3];
        }
        let away = reach(pair, &self.anchors[index], moves);
        let shear = used(&self.laws[index], away, pair.stiffness);
        [pressure(pair, moves), shear[0], shear[1]]
    }

    pub fn slides(&self, index: usize) -> bool {
        self.laws[index] != Law::Stick
    }

    /// Sets the law of every pair from the solution of a round and returns
    /// the difference of the stresses used and the stresses of the law
    /// relative to their sum. `closed` is the state the round was solved with.
    pub fn renew(&mut self, pairs: &[Pair], closed: &[bool], moves: &[[f64; 3]]) -> f64 {
        if !self.coulomb {
            return 0.0;
        }
        let mut apart = 0.0;
        let mut whole = 0.0;
        for (index, pair) in pairs.iter().enumerate() {
            let stiffness = pair.stiffness;
            if !closed[index] {
                self.laws[index] = onset(reach(pair, &self.anchors[index], moves), stiffness);
                continue;
            }
            let away = reach(pair, &self.anchors[index], moves);
            let before = used(&self.laws[index], away, stiffness);
            let (mut next, mut wanted) = law(pair.friction, pressure(pair, moves), away, stiffness);
            if let Law::Slip { along, limit, .. } = self.laws[index] {
                // A sliding pair that has come back past its anchor turns:
                // it sticks from the turning point on, where its stress is
                // the limit along the old direction.
                if along[0] * away[0] + along[1] * away[1] < 0.0 {
                    let hold = limit / stiffness;
                    self.anchors[index] = [
                        self.anchors[index][0] + away[0] - along[0] * hold,
                        self.anchors[index][1] + away[1] - along[1] * hold,
                    ];
                    next = Law::Stick;
                    wanted = used(&next, [along[0] * hold, along[1] * hold], stiffness);
                }
            }
            let differ = (before[0] - wanted[0]).hypot(before[1] - wanted[1]);
            let size = before[0].hypot(before[1]).max(wanted[0].hypot(wanted[1]));
            apart += differ * pair.area;
            whole += size * pair.area;
            self.laws[index] = next;
        }
        if whole > 0.0 {
            apart / whole
        } else {
            0.0
        }
    }

    /// Moves the anchors to the end of a settled load step: a closed pair
    /// keeps its shear stress as a sticking pair, an open pair starts free
    /// of shear where it stands.
    pub fn carry(&mut self, pairs: &[Pair], closed: &[bool], moves: &[[f64; 3]]) {
        for (index, pair) in pairs.iter().enumerate() {
            let apart = gap(pair, moves);
            let kept = if closed[index] {
                used(
                    &self.laws[index],
                    reach(pair, &self.anchors[index], moves),
                    pair.stiffness,
                )
            } else {
                [0.0; 2]
            };
            self.anchors[index] = [
                apart[0] - kept[0] / pair.stiffness,
                apart[2] - kept[1] / pair.stiffness,
            ];
            self.laws[index] = Law::Stick;
        }
    }
}
