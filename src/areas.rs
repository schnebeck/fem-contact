// fem-contact - src/areas.rs
// The area every node of a node set stands for on the element faces of the set.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! A face of six nodes is taken as four triangles, so a corner stands for
//! a twelfth and a mid-side node for a quarter of the face area. Only
//! faces whose six nodes all lie in the set count. The areas serve as the
//! areas of contact pairs and as the weights of distributing couplings.

use std::collections::HashMap;

use crate::element::FACES;
use crate::vector::{cross, dot, sub};

/// Area of every node of `set`, in the order of `set`, from the faces of
/// the elements whose six nodes all lie in the set. The area of a face is
/// that of the triangle of its corners.
pub fn node_areas(nodes: &[[f64; 3]], elements: &[[usize; 10]], set: &[usize]) -> Vec<f64> {
    let index: HashMap<usize, usize> = set
        .iter()
        .enumerate()
        .map(|(place, node)| (*node, place))
        .collect();
    let mut found = vec![0.0; set.len()];
    for element in elements {
        for face in FACES {
            let places: Option<Vec<usize>> = face
                .iter()
                .map(|corner| index.get(&element[*corner]).copied())
                .collect();
            let Some(places) = places else {
                continue;
            };
            let [a, b, c] = [0, 1, 2].map(|corner| nodes[element[face[corner]]]);
            let normal = cross(sub(b, a), sub(c, a));
            let area = 0.5 * dot(normal, normal).sqrt();
            for (corner, place) in places.iter().enumerate() {
                found[*place] += if corner < 3 { area / 12.0 } else { area / 4.0 };
            }
        }
    }
    found
}
