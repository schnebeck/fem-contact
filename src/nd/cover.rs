// fem-contact - src/nd/cover.rs
// Smallest vertex cover of the cut edges of a bisection.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The cut edges join boundary vertices of side 0 to boundary vertices of
//! side 1, a bipartite graph. By Koenig's theorem its smallest vertex cover
//! has as many vertices as a largest matching: after the matching, the
//! vertices reachable from unmatched side-0 vertices along alternating
//! paths are marked, and the cover is the unmarked side-0 vertices with the
//! marked side-1 vertices. Removing the cover leaves no edge between the
//! sides, so it is a vertex separator.

use super::graph::Graph;

const NONE: u32 = u32::MAX;

/// Vertices of the smallest cover of the edges between side 0 and side 1.
pub fn cover(graph: &Graph, side: &[u8]) -> Vec<usize> {
    let left: Vec<usize> = (0..graph.len())
        .filter(|&vertex| side[vertex] == 0)
        .filter(|&vertex| {
            graph
                .neighbours(vertex)
                .iter()
                .any(|&other| side[other as usize] == 1)
        })
        .collect();
    let mut mate = vec![NONE; graph.len()];
    let mut stamp = vec![0u32; graph.len()];
    for (round, &vertex) in left.iter().enumerate() {
        augment(graph, side, vertex, &mut mate, &mut stamp, round as u32 + 1);
    }
    let mut marked = vec![false; graph.len()];
    let mut stack: Vec<usize> = left
        .iter()
        .copied()
        .filter(|&vertex| mate[vertex] == NONE)
        .collect();
    for &vertex in &stack {
        marked[vertex] = true;
    }
    while let Some(vertex) = stack.pop() {
        for &other in graph.neighbours(vertex) {
            let other = other as usize;
            if side[other] != 1 || marked[other] {
                continue;
            }
            marked[other] = true;
            let back = mate[other];
            if back != NONE && !marked[back as usize] {
                marked[back as usize] = true;
                stack.push(back as usize);
            }
        }
    }
    let mut chosen: Vec<usize> = left
        .iter()
        .copied()
        .filter(|&vertex| !marked[vertex])
        .collect();
    chosen.extend((0..graph.len()).filter(|&vertex| side[vertex] == 1 && marked[vertex]));
    chosen
}

/// Searches an augmenting path from the side-0 vertex `start` and flips it.
fn augment(
    graph: &Graph,
    side: &[u8],
    start: usize,
    mate: &mut [u32],
    stamp: &mut [u32],
    round: u32,
) {
    let mut path: Vec<(usize, usize)> = vec![(start, 0)];
    while let Some(&(vertex, from)) = path.last() {
        let neighbours = graph.neighbours(vertex);
        let mut next = from;
        let mut step = None;
        while next < neighbours.len() {
            let other = neighbours[next] as usize;
            next += 1;
            if side[other] != 1 || stamp[other] == round {
                continue;
            }
            stamp[other] = round;
            step = Some(other);
            break;
        }
        let top = path.len() - 1;
        path[top].1 = next;
        let Some(other) = step else {
            path.pop();
            continue;
        };
        let back = mate[other];
        if back != NONE {
            path.push((back as usize, 0));
            continue;
        }
        let mut target = other;
        for &(left, _) in path.iter().rev() {
            let previous = mate[left];
            mate[left] = target as u32;
            mate[target] = left as u32;
            if previous == NONE {
                break;
            }
            target = previous as usize;
        }
        return;
    }
}
