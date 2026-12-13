// fem-contact - src/ccx/finish.rs
// The end of reading: elements with ten nodes and a material each.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! C3D4 elements are refused unless the options ask to turn them into
//! C3D10: the mid-side nodes then sit at the midpoints of the straight
//! edges, shared by neighbouring elements, and are numbered on from the
//! largest node number of the deck.

use std::collections::HashMap;

use crate::element::EDGES;

use super::cards::{fail, DeckError};
use super::deck::Deck;
use super::read::{ReadOptions, Reader};

impl Reader {
    fn quadratic(
        &mut self,
        corners: &[usize],
        middles: &mut HashMap<(usize, usize), usize>,
        next_id: &mut u64,
    ) -> [usize; 10] {
        let mut element = [0usize; 10];
        element[..4].copy_from_slice(corners);
        for (slot, (first, second)) in EDGES.iter().enumerate() {
            let [a, b] = [corners[*first], corners[*second]];
            let next = self.deck.nodes.len();
            let node = *middles.entry((a.min(b), a.max(b))).or_insert(next);
            if node == next {
                let [p, q] = [self.deck.nodes[a], self.deck.nodes[b]];
                *next_id += 1;
                self.deck
                    .nodes
                    .push([0, 1, 2].map(|axis| 0.5 * (p[axis] + q[axis])));
                self.deck.node_ids.push(*next_id);
            }
            element[4 + slot] = node;
        }
        element
    }

    fn elements(&mut self, options: &ReadOptions) -> Result<(), DeckError> {
        if let (Some(line), false) = (self.linear, options.linear_as_quadratic) {
            let message = "C3D4 is not supported: fem-contact computes ten-node tetrahedra; \
                the option to turn C3D4 into C3D10 (--c3d4-as-c3d10) gives results that differ from C3D4";
            return fail(line, message);
        }
        let mut middles = HashMap::new();
        let mut next_id = self.deck.node_ids.iter().max().copied().unwrap_or(0);
        for nodes in std::mem::take(&mut self.raw) {
            let element = match nodes.len() {
                10 => std::array::from_fn(|at| nodes[at]),
                _ => self.quadratic(&nodes, &mut middles, &mut next_id),
            };
            self.deck.elements.push(element);
        }
        Ok(())
    }

    fn materials(&mut self) -> Result<(), DeckError> {
        let mut map = vec![usize::MAX; self.materials.len()];
        for (at, section) in self.sections.iter().enumerate() {
            let id = self.deck.element_ids[at];
            let Some(material) = section else {
                return fail(0, format!("element {id} has no *SOLID SECTION"));
            };
            if map[*material] == usize::MAX {
                let (name, elastic) = &self.materials[*material];
                let Some(elastic) = elastic else {
                    return fail(0, format!("material {name} has no *ELASTIC"));
                };
                map[*material] = self.deck.materials.len();
                self.deck.materials.push((name.clone(), *elastic));
            }
            self.deck.element_material.push(map[*material]);
        }
        Ok(())
    }

    /// Checks the deck as a whole and hands it out.
    pub(super) fn finish(mut self, options: &ReadOptions) -> Result<Deck, DeckError> {
        if let Some(line) = self.step {
            return fail(line, "the step has no *END STEP");
        }
        if self.deck.steps.is_empty() {
            return fail(0, "the deck holds no *STEP");
        }
        if self.raw.is_empty() {
            return fail(0, "the deck holds no elements");
        }
        self.elements(options)?;
        self.materials()?;
        Ok(self.deck)
    }
}
