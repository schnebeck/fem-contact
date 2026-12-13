// fem-contact - tests/contact.rs
// Two blocks in frictionless contact: pressure, reactions and an opening interface.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! Two steel blocks 10 x 5 x 10 stand on each other; the lower one rests
//! on its bottom face. The upper one is pressed down by a uniform force on
//! its top face or by a prescribed displacement of that face.

mod common;

use common::{hold_bottom, stack, Stack};
use fem_contact::element::FACES;
use fem_contact::{
    analyse, node_areas, solve, ContactState, Limits, Options, Ordering, Step, DEFAULT_STIFFNESS,
};

const SIZE: [f64; 3] = [10.0, 5.0, 10.0];
const CELLS: [usize; 3] = [3, 2, 3];

fn frictionless() -> Stack {
    let mut stack = stack(SIZE, CELLS, DEFAULT_STIFFNESS, 0.0);
    hold_bottom(&mut stack);
    stack
}

/// A step that pushes the top face with the force `force` along y,
/// spread over the nodes by their areas.
fn pressed(stack: &Stack, force: f64) -> Step {
    let areas = node_areas(&stack.model.nodes, &stack.model.elements, &stack.top);
    let whole: f64 = areas.iter().sum();
    let mut step = Step::new();
    for (node, area) in stack.top.iter().zip(&areas) {
        step.push(&[*node], 1, force * area / whole);
    }
    step
}

/// Mean pressure of every face of six nodes in the interface, each node
/// weighted with the share of the face it stands for: a twelfth for a
/// corner, a quarter for a mid-side node.
fn face_means(stack: &Stack, pressures: &[f64]) -> Vec<f64> {
    let mut place = vec![None; stack.model.nodes.len()];
    for (index, pair) in stack.model.pairs.iter().enumerate() {
        place[pair.lower] = Some(index);
    }
    let mut means = Vec::new();
    for element in &stack.model.elements {
        for face in FACES {
            let pairs: Option<Vec<usize>> =
                face.iter().map(|corner| place[element[*corner]]).collect();
            let Some(pairs) = pairs else {
                continue;
            };
            let share = |slot: usize| if slot < 3 { 1.0 / 12.0 } else { 0.25 };
            means.push(
                (0..6)
                    .map(|slot| share(slot) * pressures[pairs[slot]])
                    .sum(),
            );
        }
    }
    means
}

#[test]
fn frictionless_pressure_equals_load_over_area() {
    let stack = frictionless();
    let force = -50_000.0;
    let analysis =
        analyse(&stack.model, &[pressed(&stack, force)], &Options::default()).expect("analysis");
    let step = &analysis.steps[0];
    let nominal = -force / stack.area();
    let mut carried = 0.0;
    for (pair, result) in stack.model.pairs.iter().zip(&step.pairs) {
        assert_ne!(result.state, ContactState::Open);
        carried += result.pressure * pair.area;
    }
    let mean = carried / stack.area();
    let pressures: Vec<f64> = step.pairs.iter().map(|result| result.pressure).collect();
    let means = face_means(&stack, &pressures);
    let worst = means.iter().fold(0.0_f64, |most, value| {
        most.max((value / nominal - 1.0).abs())
    });
    println!(
        "pressure: mean {mean:.4} N/mm2, nominal {nominal:.4} N/mm2, {} faces, largest deviation of a face mean {:.2} %, rounds {}",
        means.len(),
        100.0 * worst,
        step.rounds
    );
    assert_eq!(means.len(), 2 * CELLS[0] * CELLS[2]);
    assert!((mean / nominal - 1.0).abs() < 1e-6);
    assert!(worst < 0.03);
    let reaction: f64 = step.reactions[..stack.bottom.len()].iter().sum();
    assert!((reaction + force).abs() < 1e-6 * force.abs());
}

/// Holds the top face of the upper block at the displacement `value`
/// along y and its corners against rigid motions in the plane; the result
/// is the index of the first of these supports.
fn hold_top(stack: &mut Stack, value: f64) -> usize {
    let first = stack.model.supports.len();
    let top = stack.top.clone();
    stack.model.hold(&top, 1, value);
    let height = 2.0 * SIZE[1];
    let origin = stack.node(true, [0.0, height, 0.0]);
    let along = stack.node(true, [SIZE[0], height, 0.0]);
    stack.model.hold(&[origin], 0, 0.0);
    stack.model.hold(&[origin, along], 2, 0.0);
    first
}

#[test]
fn a_prescribed_displacement_presses_with_the_reaction_of_its_face() {
    let mut stack = frictionless();
    let first = hold_top(&mut stack, -0.002);
    let analysis = analyse(&stack.model, &[Step::new()], &Options::default()).expect("analysis");
    let step = &analysis.steps[0];
    let pushed: f64 = step.reactions[first..first + stack.top.len()].iter().sum();
    let held: f64 = step.reactions[..stack.bottom.len()].iter().sum();
    let carried: f64 = stack
        .model
        .pairs
        .iter()
        .zip(&step.pairs)
        .map(|(pair, result)| result.pressure * pair.area)
        .sum();
    let strain = 0.002 / (2.0 * SIZE[1]);
    let uniaxial = common::STEEL.modulus * strain * stack.area();
    println!(
        "pushed {pushed:.1} N, held {held:.1} N, carried {carried:.1} N, uniaxial without contact softness {uniaxial:.1} N"
    );
    assert!((pushed + carried).abs() < 1e-6 * carried);
    assert!((held - carried).abs() < 1e-6 * carried);
    assert!(carried > 0.9 * uniaxial && carried < uniaxial);
}

#[test]
fn blocks_held_apart_open_every_pair() {
    let mut stack = frictionless();
    let first = hold_top(&mut stack, 0.001);
    let analysis = analyse(&stack.model, &[Step::new()], &Options::default()).expect("analysis");
    let step = &analysis.steps[0];
    let open = step
        .pairs
        .iter()
        .filter(|result| result.state == ContactState::Open);
    assert_eq!(open.count(), stack.model.pairs.len());
    for result in &step.pairs {
        assert!((result.gap[1] - 0.001).abs() < 1e-12);
        assert_eq!(result.pressure, 0.0);
    }
    let pulled = step.reactions[first..]
        .iter()
        .fold(0.0_f64, |most, value| most.max(value.abs()));
    println!(
        "held apart: {} rounds, largest reaction {pulled:.2e} N",
        step.rounds
    );
    assert!(pulled < 1e-6);
}

#[test]
fn a_pair_on_a_moved_support_and_a_linear_solve_with_pairs_are_refused() {
    let mut stack = frictionless();
    let lower = stack.model.pairs[0].lower;
    stack.model.hold(&[lower], 1, 0.001);
    let refused = analyse(&stack.model, &[Step::new()], &Options::default()).expect_err("refusal");
    assert_eq!(refused.name(), "model");
    let refused = solve(&frictionless().model, &Limits::default()).expect_err("refusal");
    assert_eq!(refused.name(), "model");
}

#[test]
fn both_orderings_give_the_same_displacements() {
    let mut stack = stack(SIZE, [6, 3, 6], DEFAULT_STIFFNESS, 0.3);
    hold_bottom(&mut stack);
    let mut step = pressed(&stack, -2000.0);
    for node in &stack.top {
        step.push(&[*node], 0, 0.5);
    }
    let moves = |ordering: Ordering| {
        let mut options = Options::default();
        options.limits.ordering = ordering;
        let analysis = analyse(&stack.model, std::slice::from_ref(&step), &options);
        analysis.expect("analysis").steps[0].moves.clone()
    };
    let dissection = moves(Ordering::Dissection);
    let amd = moves(Ordering::Amd);
    let largest = amd
        .iter()
        .flatten()
        .fold(0.0f64, |most, value| most.max(value.abs()));
    assert!(largest > 0.0);
    for (first, second) in dissection.iter().flatten().zip(amd.iter().flatten()) {
        assert!(
            (first - second).abs() <= 1e-9 * largest,
            "{first} against {second}"
        );
    }
}
