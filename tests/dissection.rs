// fem-contact - tests/dissection.rs
// The nested dissection ordering on a regular grid of unknowns.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use faer::perm::PermRef;
use faer::sparse::linalg::cholesky::{factorize_symbolic_cholesky, SymmetricOrdering};
use faer::sparse::SymbolicSparseColMatRef;
use faer::Side;

/// Lower triangle of a 27-point stencil on a cube of `side` points with
/// three unknowns per point, like a mesh of solid elements.
fn grid(side: usize) -> (usize, Vec<usize>, Vec<usize>) {
    let points = side * side * side;
    let size = 3 * points;
    let index = |x: usize, y: usize, z: usize| (z * side + y) * side + x;
    let mut col_ptr = vec![0usize];
    let mut rows = Vec::new();
    for point in 0..points {
        let (x, y, z) = (point % side, (point / side) % side, point / (side * side));
        let mut near = Vec::new();
        for dz in 0..3 {
            for dy in 0..3 {
                for dx in 0..3 {
                    let (nx, ny, nz) = (x + dx, y + dy, z + dz);
                    if nx >= 1 && ny >= 1 && nz >= 1 && nx <= side && ny <= side && nz <= side {
                        near.push(index(nx - 1, ny - 1, nz - 1));
                    }
                }
            }
        }
        near.sort_unstable();
        for dof in 0..3 {
            let column = 3 * point + dof;
            for &other in &near {
                for other_dof in 0..3 {
                    let row = 3 * other + other_dof;
                    if row >= column {
                        rows.push(row);
                    }
                }
            }
            col_ptr.push(rows.len());
        }
    }
    (size, col_ptr, rows)
}

#[test]
fn dissection_orders_every_unknown_once_and_cuts_the_fill() {
    let (size, col_ptr, rows) = grid(22);
    let lower = SymbolicSparseColMatRef::new_checked(size, size, &col_ptr, None, &rows);
    let forward = fem_contact::nd::order(lower);
    let mut inverse = vec![usize::MAX; size];
    for (position, &unknown) in forward.iter().enumerate() {
        assert_eq!(
            inverse[unknown],
            usize::MAX,
            "unknown {unknown} ordered twice"
        );
        inverse[unknown] = position;
    }
    assert_eq!(forward.len(), size);
    let params = Default::default();
    let amd =
        factorize_symbolic_cholesky(lower, Side::Lower, SymmetricOrdering::Amd, params).unwrap();
    let perm = PermRef::new_checked(&forward, &inverse, size);
    let custom =
        factorize_symbolic_cholesky(lower, Side::Lower, SymmetricOrdering::Custom(perm), params)
            .unwrap();
    let ratio = custom.len_val() as f64 / amd.len_val() as f64;
    assert!(
        ratio < 1.0,
        "fill of the dissection is {ratio:.3} of the minimum degree"
    );
    assert_eq!(
        fem_contact::nd::order(lower),
        forward,
        "the ordering must repeat"
    );
}
