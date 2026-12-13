// fem-contact - tests/beam.rs
// The beam: its two matrix parts and an oblique cantilever against its closed form.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use fem_contact::beam::{forces, split, stiffness};
use fem_contact::{analyse, Beam, Dof, Model, Options, Section, Step};

fn sample() -> Section {
    Section {
        axial: 4.0e5,
        bending: 4.1e7,
        shear: 3.0e6,
        torsion: 3.2e7,
        length: 30.0,
    }
}

#[test]
fn the_two_parts_make_up_the_matrix() {
    let matrix = stiffness(&sample());
    let (bent, axial) = split(&matrix);
    for row in 0..12 {
        for column in 0..12 {
            let sum = bent[row][column] + axial[row][column];
            assert!((sum - matrix[row][column]).abs() <= 1e-9 * matrix[row][column].abs());
        }
    }
}

#[test]
fn the_bent_part_lets_the_ends_move_apart_along_the_axis() {
    let (bent, _) = split(&stiffness(&sample()));
    let mut apart = [0.0; 12];
    apart[7] = 0.1;
    assert!(forces(&bent, &apart).iter().all(|force| force.abs() < 1e-9));
}

#[test]
fn the_bent_part_carries_a_turn_of_the_head() {
    let (bent, axial) = split(&stiffness(&sample()));
    let mut turned = [0.0; 12];
    turned[9] = 1e-3;
    let moment = forces(&bent, &turned)[9];
    assert!(moment > 0.0);
    assert!(forces(&axial, &turned)
        .iter()
        .all(|force| force.abs() < 1e-9));
}

/// A cantilever along (1, 2, 2) / 3, clamped at the origin and loaded at
/// its tip by `force`; the result is the tip displacement and the end
/// forces of the beam.
fn oblique(force: [f64; 3]) -> ([f64; 6], [f64; 12]) {
    let section = sample();
    let length = section.length;
    let tip = [length / 3.0, 2.0 * length / 3.0, 2.0 * length / 3.0];
    let mut model = Model::default();
    let root = model.couple([0.0; 3], &[]);
    let end = model.couple(tip, &[]);
    for component in 0..6 {
        let dof = Dof::Reference {
            coupling: root,
            component,
        };
        model.supports.push((dof, 0.0));
    }
    model.beams.push(Beam {
        foot: root,
        head: end,
        section,
        preload: None,
    });
    let mut step = Step::new();
    for (component, value) in force.iter().enumerate() {
        let dof = Dof::Reference {
            coupling: end,
            component,
        };
        step = step.with(dof, *value);
    }
    let analysis = analyse(&model, &[step], &Options::default()).expect("analysis");
    let result = &analysis.steps[0];
    (result.references[end], result.beams[0])
}

#[test]
fn an_oblique_cantilever_bends_and_stretches_as_its_closed_form() {
    let section = sample();
    let length = section.length;
    let across = [2.0 / 5.0_f64.sqrt(), -1.0 / 5.0_f64.sqrt(), 0.0];
    let size = 1000.0;
    let (moved, ends) = oblique(across.map(|value| size * value));
    let deflection: f64 = (0..3).map(|axis| moved[axis] * across[axis]).sum();
    let bending = size * length.powi(3) / (3.0 * section.bending);
    let shear = size * length / section.shear;
    println!(
        "oblique cantilever: deflection {deflection:.6e}, closed form {:.6e}",
        bending + shear
    );
    assert!((deflection / (bending + shear) - 1.0).abs() < 1e-9);
    let moment = (ends[3].powi(2) + ends[5].powi(2)).sqrt();
    assert!((moment / (size * length) - 1.0).abs() < 1e-9);

    let axis = [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0];
    let (moved, ends) = oblique(axis.map(|value| size * value));
    let stretch: f64 = (0..3).map(|place| moved[place] * axis[place]).sum();
    assert!((stretch / (size / section.axial) - 1.0).abs() < 1e-9);
    assert!((ends[7] / size - 1.0).abs() < 1e-9);
}
