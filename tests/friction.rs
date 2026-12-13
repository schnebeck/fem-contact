// fem-contact - tests/friction.rs
// Coulomb friction: the law of one pair and two blocks sheared below and above the limit.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The single-pair tests drive the friction state of one pair of two
//! nodes with the coefficient 0.1 under 200 N/mm^2 directly. The block
//! tests press a steel block 10 x 5 x 10 onto another with 10 kN and shear
//! it at its top. A soft round bar tethers the top to a fixed point above,
//! so that the block stays in place when the interface slides.

mod common;

use common::{stack, STEEL};
use fem_contact::friction::Slide;
use fem_contact::{
    analyse, Analysis, Beam, ContactState, Dof, Options, Pair, Section, Step, DEFAULT_STIFFNESS,
};

const FRICTION: f64 = 0.1;
const SHIFT: f64 = 0.004;
const PRESSURE: f64 = 200.0;

fn pair() -> Pair {
    Pair::new(0, 1, [0.0, 1.0, 0.0], 1.0, DEFAULT_STIFFNESS)
        .expect("a normal")
        .with_friction(FRICTION)
}

/// Motions of the two nodes: the upper one shifted along x and pressed.
fn moved(shift: f64) -> [[f64; 3]; 2] {
    [[0.0; 3], [shift, -PRESSURE / DEFAULT_STIFFNESS, 0.0]]
}

#[test]
fn a_pair_closing_away_from_its_anchor_starts_free_of_shear_and_then_slides() {
    let pairs = [pair()];
    let mut slide = Slide::new(1, true);
    let open = [[0.0; 3], [SHIFT, 0.01, 0.0]];
    slide.renew(&pairs, &[false], &open);
    let shut = moved(SHIFT);
    let first = slide.stress(0, &pairs[0], true, &shut);
    let limit = FRICTION * PRESSURE;
    assert!((first[0] - PRESSURE).abs() < 1e-9, "pressure {}", first[0]);
    assert!(
        first[1].hypot(first[2]) < 1e-3 * limit,
        "first closed round carries shear {first:?}"
    );
    slide.renew(&pairs, &[true], &shut);
    let next = slide.stress(0, &pairs[0], true, &shut);
    assert!(
        (next[1] - limit).abs() < 1e-3 * limit && next[2].abs() < 1e-9,
        "next round shear {next:?}, limit {limit}"
    );
}

#[test]
fn a_sliding_pair_that_comes_back_past_its_anchor_sticks_from_the_turning_point() {
    let pairs = [pair()];
    let limit = FRICTION * PRESSURE;
    let mut slide = Slide::new(1, true);
    slide.renew(&pairs, &[true], &moved(SHIFT));
    assert!(slide.slides(0));
    let back = moved(-SHIFT / 4.0);
    slide.renew(&pairs, &[true], &back);
    assert!(!slide.slides(0));
    let turned = slide.stress(0, &pairs[0], true, &back);
    assert!((turned[1] - limit).abs() < 1e-9 * limit, "{turned:?}");
    let further = 0.5 * limit / DEFAULT_STIFFNESS;
    let on = slide.stress(0, &pairs[0], true, &moved(-SHIFT / 4.0 - further));
    assert!((on[1] - 0.5 * limit).abs() < 1e-6 * limit, "{on:?}");
}

#[test]
fn a_slid_pair_turning_back_in_the_next_step_sticks_from_where_it_slid() {
    let pairs = [pair()];
    let limit = FRICTION * PRESSURE;
    let mut slide = Slide::new(1, true);
    let slid = moved(SHIFT);
    slide.renew(&pairs, &[true], &slid);
    slide.renew(&pairs, &[true], &slid);
    slide.carry(&pairs, &[true], &slid);
    let back = 0.25 * limit / DEFAULT_STIFFNESS;
    let returned = moved(SHIFT - back);
    slide.renew(&pairs, &[true], &returned);
    assert!(!slide.slides(0));
    let shear = slide.stress(0, &pairs[0], true, &returned)[1];
    println!("shear after sliding {limit} N/mm2 and turning back: {shear:.4} N/mm2");
    assert!((shear - 0.75 * limit).abs() < 1e-3 * limit);
}

const SIZE: [f64; 3] = [10.0, 5.0, 10.0];
const CLAMP: f64 = 10_000.0;
const MU: f64 = 0.2;

/// Shears the stack with the forces `shears` along x in its steps and
/// returns the pairs with the analysis.
fn sheared(shears: &[f64]) -> (Vec<Pair>, Analysis) {
    let mut stack = stack(SIZE, [3, 2, 3], DEFAULT_STIFFNESS, MU);
    let bottom = stack.bottom.clone();
    stack.model.fix(&bottom);
    let height = 2.0 * SIZE[1];
    let top = stack.top.clone();
    let model = &mut stack.model;
    let centre = model.couple_spread([5.0, height, 5.0], &top);
    let length = 20.0;
    let anchor = model.couple([5.0, height + length, 5.0], &[]);
    for component in 0..6 {
        let dof = Dof::Reference {
            coupling: anchor,
            component,
        };
        model.supports.push((dof, 0.0));
    }
    model.beams.push(Beam {
        foot: centre,
        head: anchor,
        section: Section::round(4.0, length, STEEL),
        preload: None,
    });
    let at = |component: usize| Dof::Reference {
        coupling: centre,
        component,
    };
    let steps: Vec<Step> = shears
        .iter()
        .map(|shear| Step::new().with(at(1), -CLAMP).with(at(0), *shear))
        .collect();
    let analysis = analyse(&stack.model, &steps, &Options::default()).expect("analysis");
    (stack.model.pairs, analysis)
}

/// Clamp force, interface shear along x on the upper block, the share of
/// sliding pairs and the force of the tether on the block along x.
fn interface((pairs, analysis): &(Vec<Pair>, Analysis), step: usize) -> [f64; 4] {
    let result = &analysis.steps[step];
    let all: Vec<usize> = (0..pairs.len()).collect();
    let force = result.contact_force(pairs, &all);
    let closed = result
        .pairs
        .iter()
        .filter(|pair| pair.state != ContactState::Open);
    let sliding = closed
        .clone()
        .filter(|pair| pair.state == ContactState::Slip);
    let share = sliding.count() as f64 / closed.count() as f64;
    [force[1], force[0], share, -result.beams[0][0]]
}

#[test]
fn shear_below_the_limit_sticks_and_above_it_slides_with_mu_times_clamp() {
    let shears = [0.5 * MU * CLAMP, 1.5 * MU * CLAMP];
    let analysis = sheared(&shears);
    for (step, shear) in shears.iter().enumerate() {
        let [clamp, friction, share, tether] = interface(&analysis, step);
        println!(
            "shear {shear:.0} N: clamp {clamp:.1} N, friction {friction:.1} N, limit {:.1} N, sliding share {share:.3}, tether {tether:.1} N, rounds {}",
            MU * clamp,
            analysis.1.steps[step].rounds
        );
        assert!((shear + friction + tether).abs() < 1e-6 * shear);
    }
    // Below the limit the interface holds the block: the tether takes a
    // few percent, and only pairs of low pressure at the rim slide.
    let [clamp, friction, share, tether] = interface(&analysis, 0);
    assert!(friction.abs() < MU * clamp);
    assert!(tether.abs() < 0.05 * shears[0]);
    assert!(share < 0.5);
    // Above it every closed pair slides, and the interface carries mu
    // times its clamp force; the small rest is the stiffness a sliding
    // pair keeps so that it stays held.
    let [clamp, friction, share, _] = interface(&analysis, 1);
    assert_eq!(share, 1.0);
    assert!((friction.abs() / (MU * clamp) - 1.0).abs() < 0.01);
}

#[test]
fn a_slid_block_unloaded_stays_where_it_slid() {
    let analysis = sheared(&[1.5 * MU * CLAMP, 0.0]);
    let [_, _, slid, loaded] = interface(&analysis, 0);
    let [clamp, friction, _, tether] = interface(&analysis, 1);
    let shift = |step: usize| analysis.1.steps[step].references[0][0];
    println!(
        "slid {:.5} mm with tether {loaded:.1} N; unloaded {:.5} mm, tether {tether:.1} N, friction {friction:.1} N, limit {:.1} N",
        shift(0),
        shift(1),
        MU * clamp
    );
    assert_eq!(slid, 1.0);
    assert!((friction + tether).abs() < 1e-6 * tether.abs());
    assert!(friction.abs() < MU * clamp);
    assert!(shift(1) > 0.9 * shift(0));
    assert!(tether.abs() > 0.9 * loaded.abs());
}
