// fem-contact - src/nd/graph.rs
// Weighted graphs for the nested dissection ordering.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! A graph holds its neighbour lists in one array with start offsets, a
//! weight per edge and a weight per vertex. The graph of the matrix has one
//! vertex per unknown; unknowns with the same neighbours and joined to each
//! other, such as the three displacements of a node, are merged into one
//! vertex that weighs as many unknowns as it holds.

use std::collections::HashMap;

use faer::sparse::SymbolicSparseColMatRef;

/// Undirected graph with vertex and edge weights.
pub struct Graph {
    pub starts: Vec<usize>,
    pub targets: Vec<u32>,
    pub edges: Vec<u32>,
    pub weights: Vec<u32>,
}

impl Graph {
    pub fn len(&self) -> usize {
        self.weights.len()
    }

    pub fn neighbours(&self, vertex: usize) -> &[u32] {
        &self.targets[self.starts[vertex]..self.starts[vertex + 1]]
    }

    pub fn edge_weights(&self, vertex: usize) -> &[u32] {
        &self.edges[self.starts[vertex]..self.starts[vertex + 1]]
    }

    pub fn total(&self) -> u64 {
        self.weights.iter().map(|&weight| weight as u64).sum()
    }

    /// Graph of the vertices in `part`; `local` maps a vertex of this graph
    /// to its index in the part plus one and is left all zero again.
    pub fn induced(&self, part: &[u32], local: &mut [u32]) -> Graph {
        for (index, &vertex) in part.iter().enumerate() {
            local[vertex as usize] = index as u32 + 1;
        }
        let mut graph = Graph::empty();
        for &vertex in part {
            let vertex = vertex as usize;
            let pairs = self
                .neighbours(vertex)
                .iter()
                .zip(self.edge_weights(vertex));
            for (&target, &edge) in pairs {
                let index = local[target as usize];
                if index > 0 {
                    graph.targets.push(index - 1);
                    graph.edges.push(edge);
                }
            }
            graph.starts.push(graph.targets.len());
            graph.weights.push(self.weights[vertex]);
        }
        for &vertex in part {
            local[vertex as usize] = 0;
        }
        graph
    }

    pub fn empty() -> Graph {
        Graph {
            starts: vec![0],
            targets: Vec::new(),
            edges: Vec::new(),
            weights: Vec::new(),
        }
    }
}

/// Graph of the unknowns: both triangles of the pattern without the
/// diagonal, every neighbour list sorted.
pub fn unknowns(lower: SymbolicSparseColMatRef<'_, usize>) -> Vec<Vec<u32>> {
    let size = lower.ncols();
    let mut lists = vec![Vec::new(); size];
    for column in 0..size {
        for &row in &lower.row_idx()[lower.col_range(column)] {
            if row != column {
                lists[row].push(column as u32);
                lists[column].push(row as u32);
            }
        }
    }
    for list in &mut lists {
        list.sort_unstable();
        list.dedup();
    }
    lists
}

/// Closed neighbourhood of `vertex`, sorted.
fn closed(lists: &[Vec<u32>], vertex: usize) -> Vec<u32> {
    let mut set = lists[vertex].clone();
    let at = set.partition_point(|&other| other < vertex as u32);
    set.insert(at, vertex as u32);
    set
}

/// Merges unknowns with the same closed neighbourhood. Returns the merged
/// graph and for every unknown the vertex that holds it.
pub fn compress(lists: &[Vec<u32>]) -> (Graph, Vec<u32>) {
    let size = lists.len();
    let mut group = vec![0u32; size];
    let mut leaders: Vec<usize> = Vec::new();
    let mut weights: Vec<u32> = Vec::new();
    let mut seen: HashMap<(u64, usize), Vec<u32>> = HashMap::new();
    for vertex in 0..size {
        let set = closed(lists, vertex);
        let key = (fingerprint(&set), set.len());
        let candidates = seen.entry(key).or_default();
        let same = candidates
            .iter()
            .copied()
            .find(|&id| closed(lists, leaders[id as usize]) == set);
        let id = match same {
            Some(id) => id,
            None => {
                let id = leaders.len() as u32;
                leaders.push(vertex);
                weights.push(0);
                candidates.push(id);
                id
            }
        };
        group[vertex] = id;
        weights[id as usize] += 1;
    }
    let mut graph = Graph::empty();
    for &leader in &leaders {
        let own = group[leader];
        let mut targets: Vec<u32> = lists[leader]
            .iter()
            .map(|&other| group[other as usize])
            .filter(|&id| id != own)
            .collect();
        targets.sort_unstable();
        targets.dedup();
        graph.edges.extend(std::iter::repeat_n(1, targets.len()));
        graph.targets.extend(targets);
        graph.starts.push(graph.targets.len());
    }
    graph.weights = weights;
    (graph, group)
}

/// Order-independent hash of a vertex set.
fn fingerprint(set: &[u32]) -> u64 {
    set.iter().fold(0u64, |sum, &vertex| {
        let mut x = vertex as u64 + 0x9e37_79b9_7f4a_7c15;
        x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        sum.wrapping_add(x ^ (x >> 31))
    })
}
