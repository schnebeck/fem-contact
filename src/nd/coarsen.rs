// fem-contact - src/nd/coarsen.rs
// Coarsening of a graph by heavy-edge matching.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! Every vertex is paired with the unmatched neighbour it shares the
//! heaviest edge with; each pair becomes one vertex of the coarser graph
//! with the summed weight, and parallel edges add up. The vertices are
//! visited in a shuffled order from a fixed seed, so the result is the same
//! in every run. A coarse vertex never grows beyond a cap, which keeps the
//! coarsest graph splittable into two balanced halves.

use super::graph::Graph;
use super::random::Random;

/// Coarsening stops at this many vertices.
pub const COARSEST: usize = 120;

/// One coarser level: its graph and, for every vertex of the finer graph,
/// the vertex of this graph that holds it.
pub struct Level {
    pub graph: Graph,
    pub map: Vec<u32>,
}

/// Coarser and coarser graphs of `fine`, coarsest last.
pub fn coarsen(fine: &Graph, random: &mut Random) -> Vec<Level> {
    let mut levels: Vec<Level> = Vec::new();
    let cap = (3 * fine.total() / COARSEST as u64).max(2) as u32;
    loop {
        let current = levels.last().map_or(fine, |level| &level.graph);
        if current.len() <= COARSEST {
            break;
        }
        let level = contract(current, cap, random);
        if level.graph.len() * 10 > current.len() * 9 {
            break;
        }
        levels.push(level);
    }
    levels
}

fn contract(graph: &Graph, cap: u32, random: &mut Random) -> Level {
    let size = graph.len();
    let unmatched = u32::MAX;
    let mut mate = vec![unmatched; size];
    for vertex in random.shuffled(size) {
        if mate[vertex] != unmatched {
            continue;
        }
        let mut best = vertex;
        let mut heaviest = 0;
        let pairs = graph
            .neighbours(vertex)
            .iter()
            .zip(graph.edge_weights(vertex));
        for (&other, &edge) in pairs {
            let other = other as usize;
            let fits = graph.weights[vertex] + graph.weights[other] <= cap;
            if mate[other] == unmatched && fits && edge > heaviest {
                best = other;
                heaviest = edge;
            }
        }
        mate[vertex] = best as u32;
        mate[best] = vertex as u32;
    }
    let mut map = vec![unmatched; size];
    let mut count = 0u32;
    for vertex in 0..size {
        if map[vertex] == unmatched {
            map[vertex] = count;
            map[mate[vertex] as usize] = count;
            count += 1;
        }
    }
    let mut coarse = Graph::empty();
    let mut slot = vec![usize::MAX; count as usize];
    for vertex in 0..size {
        let partner = mate[vertex] as usize;
        if partner < vertex {
            continue;
        }
        let own = map[vertex];
        let begin = coarse.targets.len();
        let pair = [vertex, partner];
        let members = if partner == vertex {
            &pair[..1]
        } else {
            &pair[..]
        };
        let mut weight = 0;
        for &member in members {
            weight += graph.weights[member];
            let pairs = graph
                .neighbours(member)
                .iter()
                .zip(graph.edge_weights(member));
            for (&other, &edge) in pairs {
                let target = map[other as usize];
                if target == own {
                    continue;
                }
                let at = slot[target as usize];
                if at != usize::MAX && at >= begin {
                    coarse.edges[at] += edge;
                } else {
                    slot[target as usize] = coarse.targets.len();
                    coarse.targets.push(target);
                    coarse.edges.push(edge);
                }
            }
        }
        coarse.starts.push(coarse.targets.len());
        coarse.weights.push(weight);
    }
    Level { graph: coarse, map }
}
