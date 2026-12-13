// fem-contact - tests/preload.rs
// A preloaded beam clamps two blocks: the preload step and a working load after it.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! Two steel blocks 10 x 5 x 10 stand on each other. A round bar of 6 mm
//! runs from the middle of the bottom face to the middle of the top face,
//! coupled to both faces by distributing couplings, and is tightened with
//! 20 kN. The working load pulls the top face up.

mod common;

use common::{hold_bottom, stack, STEEL};
use fem_contact::{analyse, node_areas, Analysis, Beam, Options, Section, Step, DEFAULT_STIFFNESS};

const SIZE: [f64; 3] = [10.0, 5.0, 10.0];
const PRELOAD: f64 = 20_000.0;

/// The analysis with the given pulls on the top face, one step each, and
/// the area of the interface.
fn clamped(pulls: &[f64]) -> (Analysis, Vec<f64>) {
    let mut stack = stack(SIZE, [3, 2, 3], DEFAULT_STIFFNESS, 0.2);
    hold_bottom(&mut stack);
    let height = 2.0 * SIZE[1];
    let (bottom, top) = (stack.bottom.clone(), stack.top.clone());
    let model = &mut stack.model;
    let foot = model.couple_spread([5.0, 0.0, 5.0], &bottom);
    let head = model.couple_spread([5.0, height, 5.0], &top);
    model.beams.push(Beam {
        foot,
        head,
        section: Section::round(6.0, height, STEEL),
        preload: Some(PRELOAD),
    });
    let areas = node_areas(&model.nodes, &model.elements, &top);
    let whole: f64 = areas.iter().sum();
    let step = |pull: &f64| {
        let mut step = Step::new();
        for (node, area) in top.iter().zip(&areas) {
            step.push(&[*node], 1, pull * area / whole);
        }
        step
    };
    let steps: Vec<Step> = pulls.iter().map(step).collect();
    let analysis = analyse(&stack.model, &steps, &Options::default()).expect("analysis");
    let pair_areas = stack.model.pairs.iter().map(|pair| pair.area).collect();
    (analysis, pair_areas)
}

/// Clamp force of the interface and axial force of the bar.
fn forces(result: &fem_contact::StepResult, areas: &[f64]) -> [f64; 2] {
    let clamp = result
        .pairs
        .iter()
        .zip(areas)
        .map(|(pair, area)| pair.pressure * area)
        .sum();
    [clamp, result.beams[0][7]]
}

#[test]
fn the_preload_step_clamps_the_interface_with_the_preload() {
    let (analysis, areas) = clamped(&[0.0, 5_000.0]);
    let preload = analysis.preload.as_ref().expect("a preload step");
    let [clamp, bar] = forces(preload, &areas);
    println!(
        "preload: clamp {clamp:.2} N, bar {bar:.2} N, rounds {}",
        preload.rounds
    );
    assert!((bar / PRELOAD - 1.0).abs() < 1e-12);
    assert!((clamp / PRELOAD - 1.0).abs() < 1e-6);

    let [clamp, bar] = forces(&analysis.steps[0], &areas);
    println!("load step without load: clamp {clamp:.2} N, bar {bar:.2} N");
    assert!((bar / PRELOAD - 1.0).abs() < 1e-6);
    assert!((clamp / PRELOAD - 1.0).abs() < 1e-6);
}

#[test]
fn a_working_load_raises_the_bar_force_by_a_share_and_relieves_the_interface() {
    let pull = 5_000.0;
    let (analysis, areas) = clamped(&[pull]);
    let [clamp, bar] = forces(&analysis.steps[0], &areas);
    let share = (bar - PRELOAD) / pull;
    println!(
        "working load {pull} N: bar {bar:.1} N, clamp {clamp:.1} N, load share of the bar {share:.4}"
    );
    assert!((bar - clamp - pull).abs() < 1e-6 * PRELOAD);
    assert!(share > 0.0 && share < 0.5);
}
