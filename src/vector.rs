// fem-contact - src/vector.rs
// Small vector helpers and the local frame of a direction.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! A contact pair and a beam work in a local frame whose second axis is a
//! given direction: the normal of the pair, the axis of the beam. The frame
//! is held as three rows, the unit vectors of the local axes in x, y, z.
//! The first axis is the global x axis projected onto the plane normal to
//! the direction, or the global z axis when the direction lies close to x;
//! the third axis is the cross product of the first and the second. For
//! the direction +y the frame is the global one.

pub type Vector = [f64; 3];

/// Rows of a frame: the unit vectors of the three local axes.
pub type Frame = [Vector; 3];

pub fn sub(a: Vector, b: Vector) -> Vector {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub fn cross(a: Vector, b: Vector) -> Vector {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn unit(a: Vector) -> Option<Vector> {
    let length = dot(a, a).sqrt();
    if !length.is_finite() || length <= 0.0 {
        return None;
    }
    Some(a.map(|value| value / length))
}

/// The frame whose second axis points along `direction`; `None` for a
/// direction without length.
pub fn frame(direction: Vector) -> Option<Frame> {
    let second = unit(direction)?;
    let seed = if second[0].abs() > 0.9 {
        [0.0, 0.0, 1.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    let along = dot(seed, second);
    let first = unit(sub(seed, second.map(|value| value * along)))?;
    let third = cross(first, second);
    Some([first, second, third])
}

/// Components of the global vector `a` along the local axes.
pub fn to_local(frame: &Frame, a: Vector) -> Vector {
    [0, 1, 2].map(|local| dot(frame[local], a))
}
