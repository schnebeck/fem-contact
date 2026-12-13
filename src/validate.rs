// fem-contact - src/validate.rs
// Checks of the model names and values before any work starts.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! Every index the model names must exist and every value must be finite;
//! the numbering checks couplings, frames and supports on top. A model that
//! fails ends with `Error::Model` before a matrix is built.

use crate::beam::Beam;
use crate::contact::Pair;
use crate::error::Error;
use crate::model::Model;

fn finite(values: &[f64]) -> bool {
    values.iter().all(|value| value.is_finite())
}

fn pair_sound(pair: &Pair, count: usize) -> bool {
    let nodes = [pair.lower, pair.upper];
    let blended = pair
        .blend
        .is_none_or(|blend| blend.nodes.iter().all(|node| *node < count) && finite(&blend.weights));
    let unit = pair
        .frame
        .iter()
        .all(|row| (row.iter().map(|value| value * value).sum::<f64>() - 1.0).abs() < 1e-9);
    nodes.iter().all(|node| *node < count)
        && blended
        && unit
        && pair.area.is_finite()
        && pair.area >= 0.0
        && pair.stiffness.is_finite()
        && pair.stiffness > 0.0
        && pair.friction.is_finite()
        && pair.friction >= 0.0
}

fn beam_sound(beam: &Beam, model: &Model) -> bool {
    let couplings = model.couplings.len();
    let section = &beam.section;
    let values = [
        section.axial,
        section.bending,
        section.shear,
        section.torsion,
        section.length,
    ];
    let points = beam.foot < couplings
        && beam.head < couplings
        && model.couplings[beam.foot].point != model.couplings[beam.head].point;
    points
        && finite(&values)
        && values.iter().all(|value| *value >= 0.0)
        && section.length > 0.0
        && beam.preload.is_none_or(f64::is_finite)
}

/// Checks the names and values of the model.
pub fn check(model: &Model) -> Result<(), Error> {
    let count = model.nodes.len();
    let nodes_sound = model.nodes.iter().all(|node| finite(node));
    let elements_sound = model
        .elements
        .iter()
        .all(|element| element.iter().all(|node| *node < count));
    let materials_sound = model.element_material.len() == model.elements.len()
        && model
            .element_material
            .iter()
            .all(|material| *material < model.materials.len());
    let loads_sound = model.loads.iter().all(|load| load.1.is_finite());
    let pairs_sound = model.pairs.iter().all(|pair| pair_sound(pair, count));
    let beams_sound = model.beams.iter().all(|beam| beam_sound(beam, model));
    let all = [
        nodes_sound,
        elements_sound,
        materials_sound,
        loads_sound,
        pairs_sound,
        beams_sound,
    ];
    if all.iter().all(|sound| *sound) {
        Ok(())
    } else {
        Err(Error::Model)
    }
}
