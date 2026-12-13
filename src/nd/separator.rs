// fem-contact - src/nd/separator.rs
// Vertex separator from an edge bisection, and its refinement.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The smallest vertex cover of the cut edges of an edge bisection
//! separates the two sides. The refinement then moves a separator vertex into a side
//! when that makes the separator lighter: its neighbours on the other side
//! join the separator in its place. The move with the largest gain comes
//! first; a vertex without neighbours on the other side always leaves the
//! separator.

use std::collections::BinaryHeap;

use super::bisect::SIDE_LIMIT;
use super::cover;
use super::graph::Graph;

/// Marker of a separator vertex in the side array.
pub const SEPARATOR: u8 = 2;

const PASSES: usize = 12;

/// Turns the edge bisection `side` into a vertex separator.
pub fn separate(graph: &Graph, side: &mut [u8]) {
    for vertex in cover::cover(graph, side) {
        side[vertex] = SEPARATOR;
    }
    refine(graph, side);
}

/// Weight that joins the separator when `vertex` moves into side `to`.
fn joining(graph: &Graph, side: &[u8], vertex: usize, to: u8) -> u64 {
    graph
        .neighbours(vertex)
        .iter()
        .filter(|&&other| side[other as usize] == 1 - to)
        .map(|&other| graph.weights[other as usize] as u64)
        .sum()
}

/// Best move of a separator vertex: gain and target side.
fn best_move(
    graph: &Graph,
    side: &[u8],
    vertex: usize,
    load: &[u64; 2],
    limit: u64,
) -> Option<(i64, u8)> {
    let own = graph.weights[vertex] as u64;
    let mut best: Option<(i64, u8)> = None;
    for to in 0..2u8 {
        let joined = joining(graph, side, vertex, to);
        if load[to as usize] + own > limit {
            continue;
        }
        let value = own as i64 - joined as i64;
        if best.is_none_or(|(top, _)| value > top) {
            best = Some((value, to));
        }
    }
    best
}

/// Greedy passes that make the separator lighter.
pub fn refine(graph: &Graph, side: &mut [u8]) {
    let limit = (graph.total() as f64 * SIDE_LIMIT) as u64;
    let mut load = [0u64; 2];
    for vertex in 0..graph.len() {
        if side[vertex] != SEPARATOR {
            load[side[vertex] as usize] += graph.weights[vertex] as u64;
        }
    }
    for _ in 0..PASSES {
        let mut heap = BinaryHeap::new();
        for vertex in 0..graph.len() {
            if side[vertex] != SEPARATOR {
                continue;
            }
            if let Some((value, to)) = best_move(graph, side, vertex, &load, limit) {
                if value > 0 {
                    heap.push((value, vertex, to));
                }
            }
        }
        let mut improved = false;
        while let Some((_, vertex, _)) = heap.pop() {
            if side[vertex] != SEPARATOR {
                continue;
            }
            let Some((value, to)) = best_move(graph, side, vertex, &load, limit) else {
                continue;
            };
            if value <= 0 {
                continue;
            }
            side[vertex] = to;
            load[to as usize] += graph.weights[vertex] as u64;
            for &other in graph.neighbours(vertex) {
                let other = other as usize;
                if side[other] == 1 - to {
                    side[other] = SEPARATOR;
                    load[(1 - to) as usize] -= graph.weights[other] as u64;
                }
            }
            improved = true;
        }
        if !improved {
            break;
        }
    }
}
