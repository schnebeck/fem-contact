// fem-contact - tests/supernodal.rs
// The own supernodal factorisation against the one of faer.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use faer::sparse::{SparseColMatRef, SymbolicSparseColMatRef};
use faer::Mat;
use fem_contact::factors::{numeric, symbolic, Ordering};
use fem_contact::supernodal::Plan;

/// Lower triangle of a diagonally dominant 27-point stencil on a cube
/// with three unknowns per point.
fn grid(side: usize) -> (usize, Vec<usize>, Vec<usize>, Vec<f64>) {
    let points = side * side * side;
    let index = |x: usize, y: usize, z: usize| (z * side + y) * side + x;
    let mut col_ptr = vec![0usize];
    let (mut rows, mut values) = (Vec::new(), Vec::new());
    for point in 0..points {
        let (x, y, z) = (point % side, (point / side) % side, point / (side * side));
        let mut near = Vec::new();
        for (dx, dy, dz) in (0..27).map(|k| (k % 3, (k / 3) % 3, k / 9)) {
            let (nx, ny, nz) = (x + dx, y + dy, z + dz);
            if nx >= 1 && ny >= 1 && nz >= 1 && nx <= side && ny <= side && nz <= side {
                near.push(index(nx - 1, ny - 1, nz - 1));
            }
        }
        near.sort_unstable();
        for dof in 0..3 {
            let column = 3 * point + dof;
            for &other in &near {
                for other_dof in 0..3 {
                    let row = 3 * other + other_dof;
                    if row > column {
                        rows.push(row);
                        values.push(-0.1 - 0.01 * ((row * 7 + column) % 5) as f64);
                    } else if row == column {
                        rows.push(row);
                        values.push(1.0 + 0.6 * 81.0);
                    }
                }
            }
            col_ptr.push(rows.len());
        }
    }
    (3 * points, col_ptr, rows, values)
}

#[test]
fn own_supernodal_factor_solves_like_faer() {
    let (size, col_ptr, rows, values) = grid(14);
    let shape = SymbolicSparseColMatRef::new_checked(size, size, &col_ptr, None, &rows);
    let matrix = SparseColMatRef::new(shape, &values);
    let found = symbolic(shape, Ordering::Amd).expect("symbolic");
    let plan = Plan::new(&found, shape).expect("supernodal structure");
    let theirs = numeric(&found, None, matrix).expect("faer");
    let ours = numeric(&found, Some(&plan), matrix).expect("own");
    let right = Mat::<f64>::from_fn(size, 1, |row, _| 1.0 + (row % 11) as f64);
    let (mut a, mut b) = (right.clone(), right.clone());
    theirs.solve_in_place(a.as_mut());
    ours.solve_in_place(b.as_mut());
    let worst = (0..size)
        .map(|row| (a[(row, 0)] - b[(row, 0)]).abs())
        .fold(0.0, f64::max);
    let scale = (0..size).map(|row| a[(row, 0)].abs()).fold(0.0, f64::max);
    assert!(
        worst <= 1e-10 * scale,
        "solutions differ by {worst:e} of {scale:e}"
    );
}
