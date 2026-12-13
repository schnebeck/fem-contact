// fem-contact - src/beam_entries.rs
// Matrix entries, preload forces and end forces of the beams in the load steps.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The twelve places of a beam matrix are motions of its two reference
//! points in the frame of the beam. Each place is a sum of unknowns: the
//! global motions of the point, each a sum of unknowns itself, times the
//! row of the frame. The entries of a beam are T^T K T for that map T.
//! Under preload a beam with a preload acts without its axial part; under
//! the load steps it acts whole, and forces keep its axial part at the
//! preload in the tightened state (see `beam`).

use crate::beam::{forces, split, stiffness, Beam, Matrix};
use crate::error::Error;
use crate::model::{Dof, Model};
use crate::staged::{Base, Entry, Run};
use crate::vector::{frame, sub, Frame};

fn reference(coupling: usize, component: usize) -> Dof {
    Dof::Reference {
        coupling,
        component,
    }
}

/// Coupling, motion block (0 displacement, 1 rotation) and local axis of
/// a place of the beam matrix.
pub(crate) fn place_of(beam: &Beam, place: usize) -> (usize, usize, usize) {
    let coupling = if place < 6 { beam.foot } else { beam.head };
    (coupling, (place % 6) / 3, place % 3)
}

/// The frame of every beam, with its y axis from the foot to the head.
pub fn frames(model: &Model) -> Result<Vec<Frame>, Error> {
    let frame_of = |beam: &Beam| {
        let foot = model.couplings.get(beam.foot).ok_or(Error::Model)?.point;
        let head = model.couplings.get(beam.head).ok_or(Error::Model)?.point;
        frame(sub(head, foot)).ok_or(Error::Model)
    };
    model.beams.iter().map(frame_of).collect()
}

/// Sums of unknowns at the twelve places of the beam.
fn places(base: &Base, beam: &Beam, frame: &Frame) -> Result<Vec<Vec<(usize, f64)>>, Error> {
    let mut found = Vec::with_capacity(12);
    for place in 0..12 {
        let (coupling, block, axis) = place_of(beam, place);
        let mut terms = Vec::new();
        for global in 0..3 {
            let share = frame[axis][global];
            if share == 0.0 {
                continue;
            }
            for (unknown, factor) in base.terms(reference(coupling, 3 * block + global))? {
                terms.push((unknown, share * factor));
            }
        }
        found.push(terms);
    }
    Ok(found)
}

/// Lower triangle of T^T K T for a beam matrix K whose twelve places are
/// sums of unknowns, place p being sum T_pu x_u over its terms. A caller
/// with a matrix of its own between two reference points, such as a chain
/// of beams and springs condensed to its ends, gets its entries here.
pub fn transformed(matrix: &Matrix, terms: &[Vec<(usize, f64)>]) -> Vec<Entry> {
    let mut unknowns: Vec<usize> = terms.iter().flatten().map(|term| term.0).collect();
    unknowns.sort_unstable();
    unknowns.dedup();
    let local = |unknown: usize| unknowns.binary_search(&unknown).unwrap_or(0);
    let size = unknowns.len();
    let mut map = vec![vec![0.0; size]; 12];
    for (place, place_terms) in terms.iter().enumerate() {
        for (unknown, factor) in place_terms {
            map[place][local(*unknown)] += factor;
        }
    }
    let mut product = vec![vec![0.0; size]; 12];
    for row in 0..12 {
        for middle in 0..12 {
            let value = matrix[row][middle];
            if value != 0.0 {
                for column in 0..size {
                    product[row][column] += value * map[middle][column];
                }
            }
        }
    }
    let mut found = Vec::new();
    for high in 0..size {
        for low in 0..=high {
            let value: f64 = (0..12)
                .map(|place| map[place][high] * product[place][low])
                .sum();
            if value != 0.0 {
                found.push((unknowns[low] as u32, unknowns[high] as u32, value));
            }
        }
    }
    found
}

/// The matrix a beam acts with: under preload a beam with a preload
/// without its axial part, otherwise whole.
fn acting(beam: &Beam, preload_step: bool) -> Matrix {
    let matrix = stiffness(&beam.section);
    match beam.preload {
        Some(_) if preload_step => split(&matrix).0,
        _ => matrix,
    }
}

/// Entries of all beams in the preload step or in the load steps.
pub fn entries(
    base: &Base,
    model: &Model,
    frames: &[Frame],
    preload_step: bool,
) -> Result<Vec<Entry>, Error> {
    let mut found = Vec::new();
    for (beam, frame) in model.beams.iter().zip(frames) {
        let matrix = acting(beam, preload_step);
        found.extend(transformed(&matrix, &places(base, beam, frame)?));
    }
    Ok(found)
}

/// Adds the local force `value` at a place of the beam as global loads.
fn place_load(loads: &mut Vec<(Dof, f64)>, beam: &Beam, frame: &Frame, place: usize, value: f64) {
    let (coupling, block, axis) = place_of(beam, place);
    for global in 0..3 {
        let share = frame[axis][global];
        if share != 0.0 {
            loads.push((reference(coupling, 3 * block + global), share * value));
        }
    }
}

/// Forces of the preloads: each pulls the reference points of its beam
/// together along the beam axis.
pub fn tighten(model: &Model, frames: &[Frame]) -> Vec<(Dof, f64)> {
    let mut loads = Vec::new();
    for (beam, frame) in model.beams.iter().zip(frames) {
        if let Some(preload) = beam.preload {
            place_load(&mut loads, beam, frame, 1, preload);
            place_load(&mut loads, beam, frame, 7, -preload);
        }
    }
    loads
}

/// Motions of the two ends of the beam in its frame.
pub fn local_ends(run: &Run, beam: &Beam, frame: &Frame) -> [f64; 12] {
    std::array::from_fn(|place| {
        let (coupling, block, axis) = place_of(beam, place);
        let motion = run.references[coupling];
        (0..3)
            .map(|global| frame[axis][global] * motion[3 * block + global])
            .sum()
    })
}

/// Forces that keep the axial part of the preloaded beams at their state
/// `first` under preload.
pub fn held(model: &Model, frames: &[Frame], first: &Run) -> Vec<(Dof, f64)> {
    let mut loads = Vec::new();
    for (beam, frame) in model.beams.iter().zip(frames) {
        if beam.preload.is_none() {
            continue;
        }
        let (_, axial) = split(&stiffness(&beam.section));
        let kept = forces(&axial, &local_ends(first, beam, frame));
        for (place, value) in kept.iter().enumerate() {
            place_load(&mut loads, beam, frame, place, *value);
        }
    }
    loads
}

/// End forces of every beam in its frame: what the beam takes from its
/// reference points, the preload included; place 7 is the axial force,
/// positive in tension. `first` is the state under preload.
pub fn end_forces(
    model: &Model,
    frames: &[Frame],
    run: &Run,
    first: Option<&Run>,
    preload_step: bool,
) -> Vec<[f64; 12]> {
    let one = |(beam, frame): (&Beam, &Frame)| {
        let mut found = forces(&acting(beam, preload_step), &local_ends(run, beam, frame));
        let Some(preload) = beam.preload else {
            return found;
        };
        if let (false, Some(first)) = (preload_step, first) {
            let (_, axial) = split(&stiffness(&beam.section));
            let kept = forces(&axial, &local_ends(first, beam, frame));
            for place in 0..12 {
                found[place] -= kept[place];
            }
        }
        found[1] -= preload;
        found[7] += preload;
        found
    };
    model.beams.iter().zip(frames).map(one).collect()
}
