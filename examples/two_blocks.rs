// fem-contact - examples/two_blocks.rs
// Two blocks in frictional contact, pressed and sheared in three load steps.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! Run with `cargo run --release --example two_blocks`. A steel block of
//! 20 x 10 x 20 mm stands on an equal block that is fixed at its bottom face.
//! The coefficient of friction is 0.2. A round bar of 8 mm ties the top of the
//! upper block to a fixed point 20 mm above it, so the upper block stays in
//! place when the interface slides. The steps press it with 10 kN, then
//! shear it with 1 kN and 3 kN. The bar takes a part of the press force
//! along its axis, so the clamp force of the interface is a little below
//! 10 kN and Coulomb's limit a little below 2 kN: the second step stays
//! below it, the third goes beyond. For every step the example prints how
//! many pairs stick, slide or are open, the clamp and friction force of
//! the interface and the shear force in the bar.

use fem_contact::{
    analyse, node_areas, quadratic, Beam, ContactState, Dof, Elastic, Model, Options, Pair,
    Section, Step, DEFAULT_STIFFNESS,
};

const STEEL: Elastic = Elastic {
    modulus: 210_000.0,
    poisson: 0.3,
};
const SIZE: [f64; 3] = [20.0, 10.0, 20.0];
const CELLS: usize = 4;

/// Nodes and ten-node elements of a block of `SIZE` with its bottom at
/// the height `base`: a grid of cubes, six tetrahedra each.
fn block(base: f64) -> (Vec<[f64; 3]>, Vec<[usize; 10]>) {
    let count = CELLS + 1;
    let index = |i: usize, j: usize, k: usize| (i * count + j) * count + k;
    let mut corners = Vec::new();
    for i in 0..count {
        for j in 0..count {
            for k in 0..count {
                let step = |axis: usize, at: usize| SIZE[axis] * at as f64 / CELLS as f64;
                corners.push([step(0, i), base + step(1, j), step(2, k)]);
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
    for i in 0..CELLS {
        for j in 0..CELLS {
            for k in 0..CELLS {
                for order in orders {
                    let mut at = [i, j, k];
                    let mut tet = [index(i, j, k); 4];
                    for (place, axis) in order.iter().enumerate() {
                        at[*axis] += 1;
                        tet[place + 1] = index(at[0], at[1], at[2]);
                    }
                    tets.push(tet);
                }
            }
        }
    }
    quadratic(&corners, &tets).expect("a valid grid")
}

/// Nodes of the model at the height `y`, those of the first `split` nodes
/// or of the rest.
fn level(model: &Model, y: f64, upper: bool, split: usize) -> Vec<usize> {
    let range = if upper {
        split..model.nodes.len()
    } else {
        0..split
    };
    range
        .filter(|node| (model.nodes[*node][1] - y).abs() < 1e-9)
        .collect()
}

fn main() -> Result<(), fem_contact::Error> {
    let height = SIZE[1];
    let (mut nodes, mut elements) = block(0.0);
    let split = nodes.len();
    let (upper_nodes, upper_elements) = block(height);
    nodes.extend(upper_nodes);
    elements.extend(
        upper_elements
            .iter()
            .map(|element| element.map(|node| node + split)),
    );
    let mut model = Model::uniform(nodes, elements, STEEL);

    // Contact pairs: every node of the lower top face with its partner of
    // the upper bottom face, which sits at the same place.
    let face = level(&model, height, false, split);
    let partners = level(&model, height, true, split);
    let areas = node_areas(&model.nodes, &model.elements, &face);
    for (lower, area) in face.iter().zip(&areas) {
        let place = model.nodes[*lower];
        let upper = *partners
            .iter()
            .find(|node| model.nodes[**node] == place)
            .expect("a partner node");
        let pair = Pair::new(*lower, upper, [0.0, 1.0, 0.0], *area, DEFAULT_STIFFNESS)
            .expect("a normal")
            .with_friction(0.2);
        model.pairs.push(pair);
    }

    // The lower block is fixed at its bottom face.
    let bottom = level(&model, 0.0, false, split);
    model.fix(&bottom);

    // The loads act on the top face through a distributing coupling; a
    // round bar of 8 mm ties it to a clamped point above.
    let top = level(&model, 2.0 * height, true, split);
    let centre = [SIZE[0] / 2.0, 2.0 * height, SIZE[2] / 2.0];
    let load_point = model.couple_spread(centre, &top);
    let anchor = model.couple([centre[0], centre[1] + 20.0, centre[2]], &[]);
    for component in 0..6 {
        let dof = Dof::Reference {
            coupling: anchor,
            component,
        };
        model.supports.push((dof, 0.0));
    }
    let bar = Section::round(8.0, 20.0, STEEL);
    model.beams.push(Beam {
        foot: load_point,
        head: anchor,
        section: bar,
        preload: None,
    });

    let at = |component: usize| Dof::Reference {
        coupling: load_point,
        component,
    };
    let press = -10_000.0;
    let steps: Vec<Step> = [0.0, 1_000.0, 3_000.0]
        .iter()
        .map(|shear| Step::new().with(at(1), press).with(at(0), *shear))
        .collect();
    let analysis = analyse(&model, &steps, &Options::default())?;

    println!(
        "{} nodes, {} elements, {} pairs, {} unknowns, {} threads, {:.2} s",
        model.nodes.len(),
        model.elements.len(),
        model.pairs.len(),
        analysis.unknowns,
        analysis.threads,
        analysis.seconds
    );
    let all: Vec<usize> = (0..model.pairs.len()).collect();
    for (index, step) in analysis.steps.iter().enumerate() {
        let count =
            |state: ContactState| step.pairs.iter().filter(|pair| pair.state == state).count();
        let force = step.contact_force(&model.pairs, &all);
        let largest = step
            .pairs
            .iter()
            .map(|pair| pair.pressure)
            .fold(0.0, f64::max);
        println!(
            "step {}: shear {:>6.0} N | stick {:>3}, slip {:>3}, open {:>3} | clamp {:>8.1} N, friction {:>7.1} N, largest pressure {:>6.1} N/mm2 | bar shear {:>7.1} N, top shift {:.5} mm, rounds {}",
            index + 1,
            steps[index].loads[1].1,
            count(ContactState::Stick),
            count(ContactState::Slip),
            count(ContactState::Open),
            force[1],
            force[0],
            largest,
            -step.beams[0][0],
            step.references[load_point][0],
            step.rounds
        );
    }
    Ok(())
}
