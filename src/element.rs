// fem-contact - src/element.rs
// Ten-node tetrahedron for linear elastic isotropic material.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

/// Corner pairs of the mid-side nodes 4 to 9.
pub const EDGES: [(usize, usize); 6] = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)];

/// Corners and mid-side nodes of the four faces: three corners, then the
/// mid-side nodes of the edges between them.
pub const FACES: [[usize; 6]; 4] = [
    [0, 1, 2, 4, 5, 6],
    [0, 1, 3, 4, 8, 7],
    [1, 2, 3, 5, 9, 8],
    [0, 2, 3, 6, 9, 7],
];

/// The four integration points in volume coordinates. The rule integrates
/// polynomials of degree two exactly, which covers the stiffness of an
/// element with straight edges.
pub const POINTS: [[f64; 4]; 4] = {
    let a = 0.585_410_196_624_968_5;
    let b = 0.138_196_601_125_010_5;
    [[a, b, b, b], [b, a, b, b], [b, b, a, b], [b, b, b, a]]
};

/// Stiffness of one element as 30 by 30 values, three per node.
pub type Stiffness = [[f64; 30]; 30];

/// Elastic constants of an isotropic material.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Elastic {
    pub modulus: f64,
    pub poisson: f64,
}

impl Elastic {
    /// Lame constants lambda and mu.
    pub fn lame(&self) -> [f64; 2] {
        let lambda =
            self.modulus * self.poisson / ((1.0 + self.poisson) * (1.0 - 2.0 * self.poisson));
        [lambda, self.modulus / (2.0 * (1.0 + self.poisson))]
    }

    pub fn usable(&self) -> bool {
        self.modulus.is_finite() && self.modulus > 0.0 && (0.0..0.5).contains(&self.poisson)
    }
}

/// Shape functions at the volume coordinates `l`.
pub fn shapes(l: [f64; 4]) -> [f64; 10] {
    let mut values = [0.0; 10];
    for corner in 0..4 {
        values[corner] = l[corner] * (2.0 * l[corner] - 1.0);
    }
    for (index, (first, second)) in EDGES.iter().enumerate() {
        values[4 + index] = 4.0 * l[*first] * l[*second];
    }
    values
}

/// Derivatives of the shape functions by the volume coordinates.
fn slopes(l: [f64; 4]) -> [[f64; 4]; 10] {
    let mut slopes = [[0.0; 4]; 10];
    for corner in 0..4 {
        slopes[corner][corner] = 4.0 * l[corner] - 1.0;
    }
    for (index, (first, second)) in EDGES.iter().enumerate() {
        slopes[4 + index][*first] = 4.0 * l[*second];
        slopes[4 + index][*second] = 4.0 * l[*first];
    }
    slopes
}

/// Derivatives of the shape functions by x, y, z at the volume coordinates
/// `l`, and the determinant of the mapping. The free coordinates are the
/// volume coordinates 1 to 3; coordinate 0 follows from their sum.
pub fn gradients(nodes: &[[f64; 3]; 10], l: [f64; 4]) -> Option<([[f64; 3]; 10], f64)> {
    let slopes = slopes(l);
    let local = |node: usize, free: usize| slopes[node][free + 1] - slopes[node][0];
    let mut jacobian = [[0.0; 3]; 3];
    for node in 0..10 {
        for axis in 0..3 {
            for free in 0..3 {
                jacobian[axis][free] += nodes[node][axis] * local(node, free);
            }
        }
    }
    let j = jacobian;
    let minor = |r: [usize; 2], c: [usize; 2]| {
        j[r[0]][c[0]] * j[r[1]][c[1]] - j[r[0]][c[1]] * j[r[1]][c[0]]
    };
    let determinant = j[0][0] * minor([1, 2], [1, 2]) - j[0][1] * minor([1, 2], [0, 2])
        + j[0][2] * minor([1, 2], [0, 1]);
    if !determinant.is_finite() || determinant <= 0.0 {
        return None;
    }
    // inverse[free][axis] is the derivative of a free coordinate by x, y or z.
    let rest = |index: usize| [(index + 1) % 3, (index + 2) % 3];
    let mut inverse = [[0.0; 3]; 3];
    for free in 0..3 {
        for axis in 0..3 {
            inverse[free][axis] = minor(rest(axis), rest(free)) / determinant;
        }
    }
    let mut result = [[0.0; 3]; 10];
    for node in 0..10 {
        for axis in 0..3 {
            result[node][axis] = (0..3)
                .map(|free| local(node, free) * inverse[free][axis])
                .sum();
        }
    }
    Some((result, determinant))
}

/// Stiffness matrix of the element; `None` for an element without positive
/// volume at an integration point.
pub fn stiffness(nodes: &[[f64; 3]; 10], material: Elastic) -> Option<Box<Stiffness>> {
    let [lambda, mu] = material.lame();
    let mut matrix = Box::new([[0.0; 30]; 30]);
    for point in POINTS {
        let (g, determinant) = gradients(nodes, point)?;
        let weight = determinant / 24.0;
        for a in 0..10 {
            for b in 0..10 {
                let dot: f64 = (0..3).map(|axis| g[a][axis] * g[b][axis]).sum();
                for i in 0..3 {
                    for j in 0..3 {
                        let mut value = lambda * g[a][i] * g[b][j] + mu * g[a][j] * g[b][i];
                        if i == j {
                            value += mu * dot;
                        }
                        matrix[3 * a + i][3 * b + j] += weight * value;
                    }
                }
            }
        }
    }
    Some(matrix)
}

/// Stresses xx, yy, zz, xy, yz, zx at the volume coordinates `l` for the
/// node displacements `moves`.
pub fn stress(
    nodes: &[[f64; 3]; 10],
    moves: &[[f64; 3]; 10],
    material: Elastic,
    l: [f64; 4],
) -> Option<[f64; 6]> {
    let (g, _) = gradients(nodes, l)?;
    let [lambda, mu] = material.lame();
    let slope = |i: usize, j: usize| (0..10).map(|node| moves[node][i] * g[node][j]).sum::<f64>();
    let trace = slope(0, 0) + slope(1, 1) + slope(2, 2);
    let normal = |i: usize| lambda * trace + 2.0 * mu * slope(i, i);
    let shear = |i: usize, j: usize| mu * (slope(i, j) + slope(j, i));
    Some([
        normal(0),
        normal(1),
        normal(2),
        shear(0, 1),
        shear(1, 2),
        shear(2, 0),
    ])
}
