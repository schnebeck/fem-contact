// fem-contact - tests/closed_forms.rs
// Linear solver against closed forms: a bar in tension, a cantilever, a bar on a coupling.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

mod common;

use common::STEEL;
use fem_contact::{solve, Dof, Limits, Model};

#[test]
fn a_bar_in_tension_follows_hooke() {
    let [length, width] = [100.0, 10.0];
    let block = common::block([length, width, width], [10, 2, 2], 0.3);
    let mut model = Model::uniform(block.nodes.clone(), block.elements.clone(), STEEL);
    let stretch = 0.05;
    let fixed = block.plane(0, 0.0);
    model.hold(&fixed, 0, 0.0);
    model.hold(&block.plane(0, length), 0, stretch);
    let origin = block
        .nodes
        .iter()
        .position(|node| *node == [0.0, 0.0, 0.0])
        .expect("origin");
    let beside = block
        .nodes
        .iter()
        .position(|node| *node == [0.0, width, 0.0])
        .expect("corner");
    model.hold(&[origin], 1, 0.0);
    model.hold(&[origin, beside], 2, 0.0);
    let solution = solve(&model, &Limits::default()).expect("solution");
    let force: f64 = solution.reactions[..fixed.len()].iter().sum();
    let expected = -STEEL.modulus * width * width * stretch / length;
    println!(
        "bar: force {force:.6} N, Hooke {expected:.6} N, deviation {:.2e}",
        force / expected - 1.0
    );
    assert!((force / expected - 1.0).abs() < 1e-10);
    let narrowing = solution.moves[beside][1];
    assert!((narrowing + STEEL.poisson * stretch / length * width).abs() < 1e-12);
}

#[test]
fn a_cantilever_bends_like_a_beam_with_shear() {
    let [length, height] = [100.0, 10.0];
    let block = common::block([length, height, height], [20, 2, 2], 0.0);
    let mut model = Model::uniform(block.nodes.clone(), block.elements.clone(), STEEL);
    let clamped = block.plane(0, 0.0);
    for axis in 0..3 {
        model.hold(&clamped, axis, 0.0);
    }
    let tip = model.couple(
        [length, height / 2.0, height / 2.0],
        &block.plane(0, length),
    );
    let force = 1000.0;
    model.loads.push((
        Dof::Reference {
            coupling: tip,
            component: 1,
        },
        force,
    ));
    let solution = solve(&model, &Limits::default()).expect("solution");
    let inertia = height.powi(4) / 12.0;
    let shear_modulus = STEEL.modulus / (2.0 * (1.0 + STEEL.poisson));
    let bending = force * length.powi(3) / (3.0 * STEEL.modulus * inertia);
    let shear = force * length / (5.0 / 6.0 * shear_modulus * height * height);
    let found = solution.references[tip][1];
    println!(
        "cantilever: deflection {found:.5} mm, beam with shear {:.5} mm, deviation {:.2} %",
        bending + shear,
        (found / (bending + shear) - 1.0) * 100.0
    );
    assert!((found / (bending + shear) - 1.0).abs() < 0.02);
}

#[test]
fn a_bar_pulled_through_a_distributing_coupling_follows_hooke() {
    let [length, width] = [100.0, 10.0];
    let block = common::block([length, width, width], [10, 2, 2], 0.3);
    let mut model = Model::uniform(block.nodes.clone(), block.elements.clone(), STEEL);
    let fixed = block.plane(0, 0.0);
    for axis in 0..3 {
        model.hold(&fixed, axis, 0.0);
    }
    let end = block.plane(0, length);
    let tip = model.couple_spread([length, width / 2.0, width / 2.0], &end);
    let force = 10_000.0;
    model.loads.push((
        Dof::Reference {
            coupling: tip,
            component: 0,
        },
        force,
    ));
    let solution = solve(&model, &Limits::default()).expect("solution");
    let found = solution.references[tip][0];
    let mean = end.iter().map(|node| solution.moves[*node][0]).sum::<f64>() / end.len() as f64;
    let hooke = force * length / (STEEL.modulus * width * width);
    println!("bar: reference {found:.6e} mm, mean of the face {mean:.6e} mm, Hooke {hooke:.6e} mm");
    assert!((found / hooke - 1.0).abs() < 0.02);
    assert!((found / mean - 1.0).abs() < 0.01);
    let turned = (0..3).map(|axis| solution.references[tip][3 + axis].abs());
    assert!(turned.fold(0.0, f64::max) * width < 1e-3 * hooke);
}
