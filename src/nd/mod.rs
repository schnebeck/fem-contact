// fem-contact - src/nd/mod.rs
// Multilevel nested dissection ordering of the unknowns.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! A vertex separator splits the graph of the matrix into two parts that
//! share no entry. The parts come first and the separator last, so the
//! factorisation of one part creates no fill in the other; the parts are
//! split again until they are small. Each split coarsens the part by
//! heavy-edge matching, cuts the coarsest graph in two, refines the cut on
//! every finer level and turns it into a thin vertex separator. The two
//! sides are ordered in parallel.

mod bisect;
mod coarsen;
mod cover;
mod graph;
mod random;
mod separator;

use faer::sparse::SymbolicSparseColMatRef;
use rayon::prelude::*;

use graph::Graph;
use random::Random;
use separator::SEPARATOR;

/// Parts up to this many vertices keep their given order.
const LEAF: usize = 32;

/// Order of the unknowns: position `k` of the result holds the unknown
/// that the factorisation eliminates as the `k`-th one.
pub fn order(lower: SymbolicSparseColMatRef<'_, usize>) -> Vec<usize> {
    let lists = graph::unknowns(lower);
    let (merged, group) = graph::compress(&lists);
    drop(lists);
    let ids: Vec<u32> = (0..merged.len() as u32).collect();
    let vertices = dissect(&merged, &ids);
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); merged.len()];
    for (unknown, &vertex) in group.iter().enumerate() {
        members[vertex as usize].push(unknown);
    }
    vertices
        .into_iter()
        .flat_map(|vertex| std::mem::take(&mut members[vertex as usize]))
        .collect()
}

/// Elimination order of the graph `sub`, whose vertex `i` is `ids[i]`.
fn dissect(sub: &Graph, ids: &[u32]) -> Vec<u32> {
    if sub.len() <= LEAF {
        return ids.to_vec();
    }
    let pieces = components(sub);
    if pieces.len() > 1 {
        let orders: Vec<Vec<u32>> = pieces
            .par_iter()
            .map(|piece| descend(sub, ids, piece))
            .collect();
        return orders.concat();
    }
    let mut random = Random::new(sub.len() as u64);
    let side = bisection(sub, &mut random);
    let mut groups: [Vec<u32>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for (index, &value) in side.iter().enumerate() {
        groups[value as usize].push(index as u32);
    }
    if groups[0].is_empty() || groups[1].is_empty() {
        return ids.to_vec();
    }
    let (mut first, second) = rayon::join(
        || descend(sub, ids, &groups[0]),
        || descend(sub, ids, &groups[1]),
    );
    first.extend(second);
    first.extend(groups[2].iter().map(|&index| ids[index as usize]));
    first
}

/// Order of the part `piece` of `sub`.
fn descend(sub: &Graph, ids: &[u32], piece: &[u32]) -> Vec<u32> {
    let mut local = vec![0u32; sub.len()];
    let child = sub.induced(piece, &mut local);
    let child_ids: Vec<u32> = piece.iter().map(|&index| ids[index as usize]).collect();
    dissect(&child, &child_ids)
}

/// Side of every vertex: 0, 1 or the separator.
fn bisection(sub: &Graph, random: &mut Random) -> Vec<u8> {
    let levels = coarsen::coarsen(sub, random);
    let coarsest = levels.last().map_or(sub, |level| &level.graph);
    let mut side = bisect::first(coarsest, random);
    for index in (0..levels.len()).rev() {
        let finer = if index == 0 {
            sub
        } else {
            &levels[index - 1].graph
        };
        side = levels[index]
            .map
            .iter()
            .map(|&coarse| side[coarse as usize])
            .collect();
        bisect::refine(finer, &mut side);
    }
    separator::separate(sub, &mut side);
    debug_assert!(side.iter().all(|&value| value <= SEPARATOR));
    side
}

/// Connected components of a graph, as lists of vertices.
fn components(graph: &Graph) -> Vec<Vec<u32>> {
    let mut seen = vec![false; graph.len()];
    let mut pieces = Vec::new();
    for start in 0..graph.len() {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        let mut piece = vec![start as u32];
        let mut next = 0;
        while next < piece.len() {
            let vertex = piece[next] as usize;
            next += 1;
            for &other in graph.neighbours(vertex) {
                if !seen[other as usize] {
                    seen[other as usize] = true;
                    piece.push(other);
                }
            }
        }
        pieces.push(piece);
    }
    pieces
}
