// fem-contact - src/nd/bisect.rs
// Edge bisection of a graph: first cut on the coarsest graph and refinement.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The first cut grows side 0 breadth first from a start vertex until it
//! holds half the weight; of several starts the one with the lightest cut
//! wins. The refinement after Fiduccia and Mattheyses moves boundary
//! vertices one by one to the other side, the one with the largest gain in
//! cut weight first, also through worse states, and keeps the best state of
//! the pass. A move that would make a side heavier than its limit is left
//! out.

use std::collections::{BinaryHeap, VecDeque};

use super::graph::Graph;
use super::random::Random;

/// Largest share of the total weight on one side.
pub const SIDE_LIMIT: f64 = 0.55;

const STARTS: usize = 8;
const PASSES: usize = 6;

/// Weight of the edges between the two sides.
pub fn cut(graph: &Graph, side: &[u8]) -> i64 {
    let mut sum = 0i64;
    for vertex in 0..graph.len() {
        let pairs = graph
            .neighbours(vertex)
            .iter()
            .zip(graph.edge_weights(vertex));
        for (&other, &edge) in pairs {
            if side[other as usize] != side[vertex] {
                sum += edge as i64;
            }
        }
    }
    sum / 2
}

/// First cut of a small graph.
pub fn first(graph: &Graph, random: &mut Random) -> Vec<u8> {
    let half = graph.total() / 2;
    let mut best: Option<(i64, Vec<u8>)> = None;
    for _ in 0..STARTS {
        let mut side = vec![1u8; graph.len()];
        let mut grown = 0u64;
        let mut queue = VecDeque::new();
        let start = random.below(graph.len());
        queue.push_back(start);
        side[start] = 0;
        while let Some(vertex) = queue.pop_front() {
            grown += graph.weights[vertex] as u64;
            if grown >= half {
                break;
            }
            for &other in graph.neighbours(vertex) {
                if side[other as usize] == 1 {
                    side[other as usize] = 0;
                    queue.push_back(other as usize);
                }
            }
        }
        for vertex in queue {
            side[vertex] = 1;
        }
        refine(graph, &mut side);
        let weight = cut(graph, &side);
        if best.as_ref().is_none_or(|(lightest, _)| weight < *lightest) {
            best = Some((weight, side));
        }
    }
    best.map(|(_, side)| side).unwrap_or_default()
}

/// Gain of moving `vertex` to the other side.
fn gain(graph: &Graph, side: &[u8], vertex: usize) -> i64 {
    let mut sum = 0i64;
    let pairs = graph
        .neighbours(vertex)
        .iter()
        .zip(graph.edge_weights(vertex));
    for (&other, &edge) in pairs {
        if side[other as usize] == side[vertex] {
            sum -= edge as i64;
        } else {
            sum += edge as i64;
        }
    }
    sum
}

/// Fiduccia-Mattheyses passes on an edge bisection.
pub fn refine(graph: &Graph, side: &mut [u8]) {
    let size = graph.len();
    let limit = (graph.total() as f64 * SIDE_LIMIT) as u64;
    let mut load = [0u64; 2];
    for vertex in 0..size {
        load[side[vertex] as usize] += graph.weights[vertex] as u64;
    }
    let mut version = vec![0u32; size];
    let mut locked = vec![false; size];
    for _ in 0..PASSES {
        let mut heap = BinaryHeap::new();
        for vertex in 0..size {
            let value = gain(graph, side, vertex);
            if value > -(graph.edge_weights(vertex).iter().sum::<u32>() as i64) {
                heap.push((value, version[vertex], vertex));
            }
        }
        let mut moves: Vec<usize> = Vec::new();
        let (mut change, mut best_change, mut best_len) = (0i64, 0i64, 0usize);
        let patience = 64.max(size / 50);
        while let Some((value, stamp, vertex)) = heap.pop() {
            if locked[vertex] || stamp != version[vertex] {
                continue;
            }
            let to = 1 - side[vertex] as usize;
            if load[to] + graph.weights[vertex] as u64 > limit {
                continue;
            }
            locked[vertex] = true;
            load[to] += graph.weights[vertex] as u64;
            load[1 - to] -= graph.weights[vertex] as u64;
            side[vertex] = to as u8;
            change += value;
            moves.push(vertex);
            if change > best_change {
                best_change = change;
                best_len = moves.len();
            } else if moves.len() - best_len > patience {
                break;
            }
            for &other in graph.neighbours(vertex) {
                let other = other as usize;
                if !locked[other] {
                    version[other] += 1;
                    heap.push((gain(graph, side, other), version[other], other));
                }
            }
        }
        for &vertex in moves[best_len..].iter().rev() {
            let back = 1 - side[vertex] as usize;
            load[back] += graph.weights[vertex] as u64;
            load[1 - back] -= graph.weights[vertex] as u64;
            side[vertex] = back as u8;
        }
        for &vertex in &moves {
            locked[vertex] = false;
        }
        if best_change <= 0 {
            break;
        }
    }
}
