// fem-contact - tests/common/mod.rs
// Test helper: boxes of ten-node tetrahedra and two stacked boxes with contact pairs.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! A box is a grid of cubes, each cut into six tetrahedra around its
//! diagonal, with mid-side nodes on every edge. Two stacked boxes have
//! nodes of their own; the nodes of the lower top face and the upper
//! bottom face coincide and form the contact pairs.

#![allow(dead_code)]

use fem_contact::{node_areas, quadratic, Elastic, Model, Pair};

pub const STEEL: Elastic = Elastic {
    modulus: 210_000.0,
    poisson: 0.3,
};

pub struct Block {
    pub nodes: Vec<[f64; 3]>,
    pub elements: Vec<[usize; 10]>,
    pub size: [f64; 3],
}

impl Block {
    /// Nodes whose coordinate along `axis` equals `value`.
    pub fn plane(&self, axis: usize, value: f64) -> Vec<usize> {
        plane(&self.nodes, axis, value, self.size[axis])
    }

    /// Nodes on the surface of the box.
    pub fn surface(&self) -> Vec<usize> {
        let outside = |node: &usize| {
            let place = self.nodes[*node];
            (0..3).any(|axis| {
                place[axis].abs() < 1e-9 * self.size[axis]
                    || (place[axis] - self.size[axis]).abs() < 1e-9 * self.size[axis]
            })
        };
        (0..self.nodes.len()).filter(outside).collect()
    }

    /// The node at `place`.
    pub fn at(&self, place: [f64; 3]) -> usize {
        at(&self.nodes, place)
    }
}

/// Nodes of `nodes` whose coordinate along `axis` equals `value`, within a
/// tolerance relative to `scale`.
pub fn plane(nodes: &[[f64; 3]], axis: usize, value: f64, scale: f64) -> Vec<usize> {
    let near = |node: &usize| (nodes[*node][axis] - value).abs() < 1e-9 * scale;
    (0..nodes.len()).filter(near).collect()
}

/// The node of `nodes` at `place`.
pub fn at(nodes: &[[f64; 3]], place: [f64; 3]) -> usize {
    nodes
        .iter()
        .position(|node| (0..3).all(|axis| (node[axis] - place[axis]).abs() < 1e-12))
        .expect("a node at the place")
}

/// Deterministic value between -0.5 and 0.5 for a counter.
fn scatter(seed: usize) -> f64 {
    let mixed = (seed as u64)
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    ((mixed >> 33) as f64) / (1u64 << 31) as f64 - 0.5
}

/// Box from the origin to `size` with `cells` cubes per axis, each cut into
/// six tetrahedra. `distortion` moves the inner corners by that share of a
/// cell; the edges stay straight.
pub fn block(size: [f64; 3], cells: [usize; 3], distortion: f64) -> Block {
    let count = [cells[0] + 1, cells[1] + 1, cells[2] + 1];
    let index = |i: usize, j: usize, k: usize| (i * count[1] + j) * count[2] + k;
    let mut corners = Vec::new();
    for i in 0..count[0] {
        for j in 0..count[1] {
            for k in 0..count[2] {
                let grid = [i, j, k];
                let inner = (0..3).all(|axis| grid[axis] > 0 && grid[axis] < cells[axis]);
                let place = |axis: usize| {
                    let step = size[axis] / cells[axis] as f64;
                    let shift = if inner {
                        distortion * step * scatter(3 * index(i, j, k) + axis)
                    } else {
                        0.0
                    };
                    grid[axis] as f64 * step + shift
                };
                corners.push([place(0), place(1), place(2)]);
            }
        }
    }
    let orders = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    let mut tets = Vec::new();
    for i in 0..cells[0] {
        for j in 0..cells[1] {
            for k in 0..cells[2] {
                for order in orders {
                    let mut at = [i, j, k];
                    let mut tet = [index(i, j, k); 4];
                    for (step, axis) in order.iter().enumerate() {
                        at[*axis] += 1;
                        tet[step + 1] = index(at[0], at[1], at[2]);
                    }
                    tets.push(tet);
                }
            }
        }
    }
    let (nodes, elements) = quadratic(&corners, &tets).expect("valid grid");
    Block {
        nodes,
        elements,
        size,
    }
}

/// Two boxes of `size` stacked along y with contact pairs in between.
pub struct Stack {
    pub model: Model,
    pub size: [f64; 3],
    /// Nodes of the lower box at y = 0.
    pub bottom: Vec<usize>,
    /// Nodes of the upper box at y = 2 h.
    pub top: Vec<usize>,
    /// Number of nodes of the lower box; the upper box follows.
    pub split: usize,
}

impl Stack {
    /// The node of the lower or the upper box at `place`.
    pub fn node(&self, upper: bool, place: [f64; 3]) -> usize {
        let range = if upper {
            self.split..self.model.nodes.len()
        } else {
            0..self.split
        };
        let nodes = &self.model.nodes[range];
        let offset = if upper { self.split } else { 0 };
        offset + at(nodes, place)
    }

    /// Area of the interface.
    pub fn area(&self) -> f64 {
        self.size[0] * self.size[2]
    }
}

/// Two boxes of `size` with `cells` cubes, the upper one on top of the
/// lower one, joined by pairs of the stiffness `stiffness` per area and
/// the coefficient of friction `friction`.
pub fn stack(size: [f64; 3], cells: [usize; 3], stiffness: f64, friction: f64) -> Stack {
    let lower = block(size, cells, 0.0);
    let height = size[1];
    let split = lower.nodes.len();
    let mut nodes = lower.nodes.clone();
    nodes.extend(
        lower
            .nodes
            .iter()
            .map(|node| [node[0], node[1] + height, node[2]]),
    );
    let mut elements = lower.elements.clone();
    elements.extend(
        lower
            .elements
            .iter()
            .map(|element| element.map(|node| node + split)),
    );
    let face = lower.plane(1, height);
    let areas = node_areas(&lower.nodes, &lower.elements, &face);
    // The partner of a node of the lower top face is the copy of the
    // lower bottom node below it, which the upper box holds at y = h.
    let pair = |(node, area): (&usize, &f64)| {
        let place = lower.nodes[*node];
        let partner = split + lower.at([place[0], 0.0, place[2]]);
        let made = Pair::new(*node, partner, [0.0, 1.0, 0.0], *area, stiffness);
        made.expect("a normal").with_friction(friction)
    };
    let pairs: Vec<Pair> = face.iter().zip(&areas).map(pair).collect();
    let mut model = Model::uniform(nodes, elements, STEEL);
    model.pairs = pairs;
    let bottom = lower.plane(1, 0.0);
    let top = plane(&model.nodes, 1, 2.0 * height, height);
    Stack {
        model,
        size,
        bottom,
        top,
        split,
    }
}

/// Holds the stack against rigid motions in the plane at the corners of
/// its bottom face without hindering its lateral strain, and the bottom
/// face along y.
pub fn hold_bottom(stack: &mut Stack) {
    let origin = stack.node(false, [0.0, 0.0, 0.0]);
    let along = stack.node(false, [stack.size[0], 0.0, 0.0]);
    let bottom = stack.bottom.clone();
    stack.model.hold(&bottom, 1, 0.0);
    stack.model.hold(&[origin], 0, 0.0);
    stack.model.hold(&[origin, along], 2, 0.0);
}
