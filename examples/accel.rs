// fem-contact - examples/accel.rs
// Times the numeric factorisation of faer, of the own code and of the card on a stored pattern.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! Usage: `accel <pattern.bin>`. The file holds the lower triangle as
//! little-endian numbers: n and nnz (u64), n + 1 column pointers (u64)
//! and nnz row indices (u32). The values make the matrix diagonally
//! dominant, so it is positive definite.

use std::io::Read;
use std::time::Instant;

use faer::sparse::{SparseColMatRef, SymbolicSparseColMatRef};
use faer::Mat;
use fem_contact::factors::{numeric, symbolic, Factors, Ordering};
use fem_contact::supernodal::Plan;

fn number(bytes: &[u8], at: usize) -> u64 {
    u64::from_le_bytes(bytes[at..at + 8].try_into().unwrap())
}

fn solve(factors: &Factors, size: usize) -> Mat<f64> {
    let mut right = Mat::<f64>::from_fn(size, 1, |row, _| 1.0 + (row % 7) as f64);
    factors.solve_in_place(right.as_mut());
    right
}

fn main() {
    let path = std::env::args().nth(1).expect("pattern file");
    let mut bytes = Vec::new();
    std::fs::File::open(&path)
        .unwrap()
        .read_to_end(&mut bytes)
        .unwrap();
    let size = number(&bytes, 0) as usize;
    let count = number(&bytes, 8) as usize;
    let col_ptr: Vec<usize> = (0..=size)
        .map(|i| number(&bytes, 16 + 8 * i) as usize)
        .collect();
    let base = 16 + 8 * (size + 1);
    let rows: Vec<usize> = (0..count)
        .map(|i| u32::from_le_bytes(bytes[base + 4 * i..][..4].try_into().unwrap()) as usize)
        .collect();
    let mut degree = vec![0.0f64; size];
    let mut values = vec![0.0; count];
    for column in 0..size {
        for at in col_ptr[column]..col_ptr[column + 1] {
            if rows[at] != column {
                values[at] = -0.1 - 0.01 * ((rows[at] * 7 + column) % 5) as f64;
                degree[column] -= values[at];
                degree[rows[at]] -= values[at];
            }
        }
    }
    for column in 0..size {
        for at in col_ptr[column]..col_ptr[column + 1] {
            if rows[at] == column {
                values[at] = 1.0 + degree[column];
            }
        }
    }
    let shape = SymbolicSparseColMatRef::new_checked(size, size, &col_ptr, None, &rows);
    let matrix = SparseColMatRef::new(shape, &values);
    let clock = Instant::now();
    let found = symbolic(shape, Ordering::Dissection).expect("symbolic");
    let plan = Plan::new(&found, shape).expect("supernodal");
    println!(
        "n {size}, factor values {:.3e}, symbolic and plan {:.2} s",
        found.len_val(),
        clock.elapsed().as_secs_f64()
    );
    if let Some(card) = fem_contact::accel::device() {
        println!("card: {}", card.name());
    }
    let mut reference = None;
    for round in 0..2 {
        let clock = Instant::now();
        let theirs = numeric(&found, None, matrix).expect("faer");
        let faer_seconds = clock.elapsed().as_secs_f64();
        let clock = Instant::now();
        let ours = numeric(&found, Some(&plan), matrix).expect("own");
        let own_seconds = clock.elapsed().as_secs_f64();
        let a = reference.get_or_insert_with(|| solve(&theirs, size));
        let clock = Instant::now();
        let b = solve(&ours, size);
        let solve_seconds = clock.elapsed().as_secs_f64();
        let worst = (0..size)
            .map(|row| (a[(row, 0)] - b[(row, 0)]).abs())
            .fold(0.0, f64::max);
        println!("round {round}: faer {faer_seconds:.2} s, own {own_seconds:.2} s, own solve {solve_seconds:.2} s, largest difference {worst:.2e}");
    }
}
