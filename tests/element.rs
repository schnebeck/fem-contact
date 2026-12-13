// fem-contact - tests/element.rs
// The ten-node tetrahedron: symmetry, rigid-body motions and constant strain.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

mod common;

use common::STEEL;
use fem_contact::element::{shapes, stiffness, stress, POINTS};

/// One distorted element with straight edges.
fn element() -> [[f64; 3]; 10] {
    let block = common::block([2.0, 3.0, 1.5], [3, 3, 3], 0.4);
    let nodes = block.elements[40];
    nodes.map(|node| block.nodes[node])
}

/// The six rigid-body motions of the nodes: three shifts, three small rotations.
fn rigid_motions(nodes: &[[f64; 3]; 10]) -> Vec<[f64; 30]> {
    let mut motions = Vec::new();
    for mode in 0..6 {
        let mut motion = [0.0; 30];
        for (node, place) in nodes.iter().enumerate() {
            let moved = match mode {
                0 => [1.0, 0.0, 0.0],
                1 => [0.0, 1.0, 0.0],
                2 => [0.0, 0.0, 1.0],
                3 => [0.0, -place[2], place[1]],
                4 => [place[2], 0.0, -place[0]],
                _ => [-place[1], place[0], 0.0],
            };
            motion[3 * node..3 * node + 3].copy_from_slice(&moved);
        }
        motions.push(motion);
    }
    motions
}

#[test]
fn the_shape_functions_sum_to_one_and_pick_their_node() {
    for point in POINTS {
        let sum: f64 = shapes(point).iter().sum();
        assert!((sum - 1.0).abs() < 1e-14);
    }
    assert_eq!(shapes([0.0, 1.0, 0.0, 0.0])[1], 1.0);
    assert_eq!(shapes([0.5, 0.0, 0.5, 0.0])[6], 1.0);
}

#[test]
fn the_stiffness_is_symmetric() {
    let matrix = stiffness(&element(), STEEL).expect("stiffness");
    let largest = matrix
        .iter()
        .flatten()
        .fold(0.0_f64, |most, value| most.max(value.abs()));
    for row in 0..30 {
        for column in 0..row {
            assert!((matrix[row][column] - matrix[column][row]).abs() < 1e-12 * largest);
        }
    }
}

#[test]
fn rigid_body_motions_of_a_free_element_cost_no_force() {
    let nodes = element();
    let matrix = stiffness(&nodes, STEEL).expect("stiffness");
    let largest = matrix
        .iter()
        .flatten()
        .fold(0.0_f64, |most, value| most.max(value.abs()));
    let mut worst = 0.0_f64;
    for motion in rigid_motions(&nodes) {
        for row in 0..30 {
            let force: f64 = (0..30)
                .map(|column| matrix[row][column] * motion[column])
                .sum();
            worst = worst.max(force.abs() / largest);
        }
    }
    println!("largest force of a rigid motion relative to the largest stiffness: {worst:.2e}");
    assert!(worst < 1e-11);
}

#[test]
fn a_stretch_costs_energy() {
    let nodes = element();
    let matrix = stiffness(&nodes, STEEL).expect("stiffness");
    let mut motion = [0.0; 30];
    for (node, place) in nodes.iter().enumerate() {
        motion[3 * node] = 1e-3 * place[0];
    }
    let energy: f64 = (0..30)
        .map(|row| {
            (0..30)
                .map(|column| motion[row] * matrix[row][column] * motion[column])
                .sum::<f64>()
        })
        .sum();
    assert!(energy > 0.0);
}

#[test]
fn a_linear_displacement_gives_the_stress_of_its_strain() {
    let nodes = element();
    let strain = 1e-3;
    let moves = nodes.map(|place| [strain * place[0], 0.0, 0.0]);
    let [lambda, mu] = STEEL.lame();
    let found = stress(&nodes, &moves, STEEL, [0.1, 0.2, 0.3, 0.4]).expect("stress");
    assert!((found[0] - (lambda + 2.0 * mu) * strain).abs() < 1e-9 * found[0]);
    assert!((found[1] - lambda * strain).abs() < 1e-9 * found[0]);
    assert!(found[3].abs() < 1e-9 * found[0]);
}

#[test]
fn an_element_without_volume_is_refused() {
    let mut nodes = element();
    for node in &mut nodes {
        node[2] = 0.0;
    }
    assert!(stiffness(&nodes, STEEL).is_none());
}
