// fem-contact - tests/solver.rs
// Linear solver against closed forms: patch test, rigid motions, supports and refusals.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

mod common;

use common::STEEL;
use fem_contact::element::stiffness;
use fem_contact::{solve, Dof, Elastic, Limits, Model};

/// A displacement field with constant strain: stretch, shear and a shift.
fn field(place: [f64; 3]) -> [f64; 3] {
    let [x, y, z] = place;
    [
        1e-3 * x + 4e-4 * y - 2e-4 * z + 0.01,
        -3e-4 * x + 5e-4 * y + 1e-4 * z - 0.02,
        2e-4 * x - 1e-4 * y - 6e-4 * z + 0.03,
    ]
}

#[test]
fn patch_test_a_constant_strain_is_reproduced_on_a_distorted_mesh() {
    let block = common::block([4.0, 3.0, 2.0], [4, 3, 3], 0.45);
    let mut model = Model::uniform(block.nodes.clone(), block.elements.clone(), STEEL);
    let surface = block.surface();
    for node in &surface {
        for axis in 0..3 {
            model.supports.push((
                Dof::Node { node: *node, axis },
                field(block.nodes[*node])[axis],
            ));
        }
    }
    let solution = solve(&model, &Limits::default()).expect("solution");
    let mut worst = 0.0_f64;
    for (node, moved) in solution.moves.iter().enumerate() {
        let wanted = field(block.nodes[node]);
        for axis in 0..3 {
            worst = worst.max((moved[axis] - wanted[axis]).abs());
        }
    }
    let inner = block.nodes.len() - surface.len();
    println!(
        "patch test: {inner} inner nodes, largest error {worst:.2e} at displacements up to 0.03"
    );
    assert!(inner > 50);
    assert!(worst < 1e-12);
}

#[test]
fn rigid_body_motions_of_a_free_mesh_cost_no_force() {
    let block = common::block([4.0, 3.0, 2.0], [3, 2, 2], 0.4);
    let model = Model::uniform(block.nodes.clone(), block.elements.clone(), STEEL);
    let mut worst = 0.0_f64;
    let mut largest = 0.0_f64;
    for mode in 0..6 {
        let motion = |place: [f64; 3]| match mode {
            0 => [1.0, 0.0, 0.0],
            1 => [0.0, 1.0, 0.0],
            2 => [0.0, 0.0, 1.0],
            3 => [0.0, -place[2], place[1]],
            4 => [place[2], 0.0, -place[0]],
            _ => [-place[1], place[0], 0.0],
        };
        let mut forces = vec![0.0; 3 * block.nodes.len()];
        for nodes in &model.elements {
            let places = nodes.map(|node| model.nodes[node]);
            let matrix = stiffness(&places, STEEL).expect("stiffness");
            for row in 0..30 {
                for column in 0..30 {
                    largest = largest.max(matrix[row][column].abs());
                    forces[3 * nodes[row / 3] + row % 3] +=
                        matrix[row][column] * motion(block.nodes[nodes[column / 3]])[column % 3];
                }
            }
        }
        worst = forces
            .iter()
            .fold(worst, |most, force| most.max(force.abs()));
    }
    println!(
        "free mesh: largest force of a rigid motion relative to the largest stiffness {:.2e}",
        worst / largest
    );
    assert!(worst < 1e-10 * largest);
}

#[test]
fn six_supports_hold_a_free_mesh_and_fewer_do_not() {
    let block = common::block([4.0, 3.0, 2.0], [2, 2, 2], 0.0);
    let corner = |place: [f64; 3]| {
        block
            .nodes
            .iter()
            .position(|node| *node == place)
            .expect("corner")
    };
    let [origin, along_x, along_y] = [
        corner([0.0, 0.0, 0.0]),
        corner([4.0, 0.0, 0.0]),
        corner([0.0, 3.0, 0.0]),
    ];
    let held = [
        (origin, 0),
        (origin, 1),
        (origin, 2),
        (along_x, 1),
        (along_x, 2),
        (along_y, 2),
    ];
    let mut model = Model::uniform(block.nodes.clone(), block.elements.clone(), STEEL);
    model.supports = held
        .iter()
        .map(|(node, axis)| {
            (
                Dof::Node {
                    node: *node,
                    axis: *axis,
                },
                0.0,
            )
        })
        .collect();
    let far = corner([4.0, 3.0, 2.0]);
    model.loads = vec![
        (Dof::Node { node: far, axis: 0 }, 100.0),
        (
            Dof::Node {
                node: along_y,
                axis: 0,
            },
            -100.0,
        ),
    ];
    let solution = solve(&model, &Limits::default()).expect("held mesh");
    assert!(solution.stats.residual < 1e-9);
    model.supports.truncate(3);
    let refused = solve(&model, &Limits::default()).expect_err("a mesh that can still turn");
    assert!(
        ["not_held", "residual"].contains(&refused.name()),
        "{refused:?}"
    );
}

#[test]
fn a_node_in_two_couplings_and_a_bad_material_are_refused_by_name() {
    let block = common::block([1.0, 1.0, 1.0], [1, 1, 1], 0.0);
    let mut model = Model::uniform(block.nodes.clone(), block.elements.clone(), STEEL);
    model.couple([0.0; 3], &[0, 1]);
    model.couple([1.0; 3], &[1, 2]);
    assert_eq!(
        solve(&model, &Limits::default())
            .expect_err("refusal")
            .name(),
        "model"
    );
    let soft = Elastic {
        modulus: 0.0,
        poisson: 0.3,
    };
    let mut model = Model::uniform(block.nodes.clone(), block.elements.clone(), soft);
    model.hold(&block.plane(0, 0.0), 0, 0.0);
    assert_eq!(
        solve(&model, &Limits::default())
            .expect_err("refusal")
            .name(),
        "material"
    );
    let tight = Limits {
        unknowns: 10,
        ..Limits::default()
    };
    let model = Model::uniform(block.nodes.clone(), block.elements.clone(), STEEL);
    assert_eq!(
        solve(&model, &tight).expect_err("refusal").name(),
        "system_limit"
    );
}
