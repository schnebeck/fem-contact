// fem-contact - src/mesh.rs
// Ten-node tetrahedra from a mesh of four-node tetrahedra.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! Every edge gets one mid-side node in its middle, shared by all elements
//! around the edge, so the quadratic mesh stays conforming. A tetrahedron
//! with negative volume has its corners 1 and 2 swapped first, so every
//! element comes out with positive volume.

use std::collections::HashMap;

use crate::element::EDGES;
use crate::vector::{cross, dot, sub};

/// Nodes and ten-node elements of a quadratic mesh.
pub type Quadratic = (Vec<[f64; 3]>, Vec<[usize; 10]>);

/// Six times the signed volume of the tetrahedron with these corners.
pub fn volume6(corners: [[f64; 3]; 4]) -> f64 {
    let [a, b, c] = [1, 2, 3].map(|to| sub(corners[to], corners[0]));
    dot(a, cross(b, c))
}

/// The nodes with the mid-side nodes appended and the ten-node elements of
/// the four-node tetrahedra `tets`; `None` when a tetrahedron names a node
/// that does not exist.
pub fn quadratic(nodes: &[[f64; 3]], tets: &[[usize; 4]]) -> Option<Quadratic> {
    let mut all = nodes.to_vec();
    let mut mids: HashMap<(usize, usize), usize> = HashMap::new();
    let mut elements = Vec::with_capacity(tets.len());
    for tet in tets {
        let mut corners = *tet;
        if corners.iter().any(|corner| *corner >= nodes.len()) {
            return None;
        }
        if volume6(corners.map(|node| nodes[node])) < 0.0 {
            corners.swap(1, 2);
        }
        let mut element = [0; 10];
        element[..4].copy_from_slice(&corners);
        for (slot, (first, second)) in EDGES.iter().enumerate() {
            let [a, b] = [corners[*first], corners[*second]];
            let key = (a.min(b), a.max(b));
            let next = all.len();
            let node = *mids.entry(key).or_insert(next);
            if node == next {
                let [p, q] = [nodes[a], nodes[b]];
                all.push([0, 1, 2].map(|axis| (p[axis] + q[axis]) / 2.0));
            }
            element[4 + slot] = node;
        }
        elements.push(element);
    }
    Some((all, elements))
}
