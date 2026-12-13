// fem-contact - src/beam.rs
// Stiffness of a straight beam between the reference points of two couplings.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The matrix is set up in the frame of the beam, whose y axis runs from
//! the foot to the head (see `vector::frame`). Each end has the six
//! motions of a reference point: displacements along x, y, z and rotations
//! about x, y, z; the foot takes the places 0 to 5, the head 6 to 11.
//! Bending follows the beam theory with shear deformation (Timoshenko);
//! the section bends alike in both planes.
//!
//! A beam with a preload is tightened in a step of its own before the load
//! steps. In that step it is free along its axis: it acts with its matrix
//! less the axial rows and columns (`split`), and the preload pulls its two
//! reference points together. In the load steps it acts whole, and forces
//! keep its axial part at the preload in the tightened state.

/// Places of the axial motion of the two ends in the beam matrix.
const AXIAL: [usize; 2] = [1, 7];

/// A beam between the reference points of the couplings `foot` and `head`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Beam {
    pub foot: usize,
    pub head: usize,
    pub section: Section,
    /// Axial force the beam is tightened with before the load steps.
    pub preload: Option<f64>,
}

/// Stiffnesses of the beam.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Section {
    /// Axial stiffness of the whole beam E A / L, for example in N/mm.
    pub axial: f64,
    /// Bending stiffness E I, for example in N mm^2.
    pub bending: f64,
    /// Shear stiffness G A_s, for example in N; zero for a beam without
    /// shear deformation.
    pub shear: f64,
    /// Torsional stiffness G I_p, for example in N mm^2.
    pub torsion: f64,
    /// Length of the beam.
    pub length: f64,
}

impl Section {
    /// The section of a round bar of the diameter `diameter` and the
    /// length `length` with the elastic constants of `material`; the shear
    /// area is nine tenths of the area.
    pub fn round(diameter: f64, length: f64, material: crate::element::Elastic) -> Section {
        let area = std::f64::consts::PI * diameter * diameter / 4.0;
        let inertia = std::f64::consts::PI * diameter.powi(4) / 64.0;
        let shear_modulus = material.modulus / (2.0 * (1.0 + material.poisson));
        Section {
            axial: material.modulus * area / length,
            bending: material.modulus * inertia,
            shear: shear_modulus * 0.9 * area,
            torsion: shear_modulus * 2.0 * inertia,
            length,
        }
    }
}

pub type Matrix = [[f64; 12]; 12];

/// Adds the bending in one plane: `shift` is the place of the deflection,
/// `turn` the place of the rotation and `sign` the sign that makes the
/// rotation the slope of the deflection.
fn plane(matrix: &mut Matrix, section: &Section, shift: usize, turn: usize, sign: f64) {
    let length = section.length;
    let shear = if section.shear > 0.0 {
        12.0 * section.bending / (section.shear * length * length)
    } else {
        0.0
    };
    let scale = section.bending / (length.powi(3) * (1.0 + shear));
    let near = (4.0 + shear) * length * length;
    let far = (2.0 - shear) * length * length;
    let slope = 6.0 * length;
    let values = [
        [12.0, slope, -12.0, slope],
        [slope, near, -slope, far],
        [-12.0, -slope, 12.0, -slope],
        [slope, far, -slope, near],
    ];
    let places = [shift, turn, shift + 6, turn + 6];
    let signs = [1.0, sign, 1.0, sign];
    for row in 0..4 {
        for column in 0..4 {
            let value = scale * values[row][column] * signs[row] * signs[column];
            matrix[places[row]][places[column]] += value;
        }
    }
}

fn bar(matrix: &mut Matrix, place: usize, stiffness: f64) {
    matrix[place][place] += stiffness;
    matrix[place + 6][place + 6] += stiffness;
    matrix[place][place + 6] -= stiffness;
    matrix[place + 6][place] -= stiffness;
}

/// Stiffness matrix of the beam.
pub fn stiffness(section: &Section) -> Matrix {
    let mut matrix = [[0.0; 12]; 12];
    bar(&mut matrix, 1, section.axial);
    bar(&mut matrix, 4, section.torsion / section.length);
    // A rotation about x tilts the axis towards +z, one about z towards -x.
    plane(&mut matrix, section, 2, 3, 1.0);
    plane(&mut matrix, section, 0, 5, -1.0);
    matrix
}

/// Forces and moments that the motions of the two ends raise at the ends.
pub fn forces(matrix: &Matrix, motions: &[f64; 12]) -> [f64; 12] {
    let mut found = [0.0; 12];
    for row in 0..12 {
        found[row] = (0..12)
            .map(|column| matrix[row][column] * motions[column])
            .sum();
    }
    found
}

/// The matrix without the axial rows and columns, and the rest.
pub fn split(matrix: &Matrix) -> (Matrix, Matrix) {
    let mut bent = *matrix;
    let mut axial = [[0.0; 12]; 12];
    for row in 0..12 {
        for column in 0..12 {
            if AXIAL.contains(&row) || AXIAL.contains(&column) {
                bent[row][column] = 0.0;
                axial[row][column] = matrix[row][column];
            }
        }
    }
    (bent, axial)
}
