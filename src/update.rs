// fem-contact - src/update.rs
// Subtraction of a supernode's update from the later supernodes.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! Column `j` of the update of a supernode belongs to the column given by
//! row `j` of its pattern; the columns that fall into one later supernode
//! follow each other. For such a group the rows of the update are matched
//! once against the rows of the target, then every column subtracts its
//! values at those places. The columns of one target are disjoint in
//! memory, so large groups subtract their columns in parallel.

use rayon::prelude::*;

use crate::supernodal::Plan;

/// Groups at least this large subtract in parallel.
const PARALLEL_VALUES: usize = 1 << 15;

#[derive(Clone, Copy)]
struct Shared(*mut f64);

// SAFETY: every column of a group writes its own column of the target.
unsafe impl Send for Shared {}
unsafe impl Sync for Shared {}

impl Shared {
    fn at(self, index: usize) -> *mut f64 {
        // SAFETY: the callers stay inside the values of the later supernodes.
        unsafe { self.0.add(index) }
    }
}

/// Subtracts the panel of columns `first..end` of the update of `node`
/// from `later`, the values of all supernodes after `node`. `relative`
/// keeps one place list per target between the calls.
pub fn scatter(
    plan: &Plan,
    node: usize,
    first: usize,
    end: usize,
    panel: &[f64],
    later: &mut [f64],
    relative: &mut Vec<Vec<usize>>,
) {
    let pattern = &plan.rows[plan.rows_at[node]..plan.rows_at[node + 1]];
    let below = pattern.len();
    let tall = below - first;
    let origin = plan.values_at[node + 1];
    let mut groups: Vec<(usize, usize, usize)> = Vec::new();
    let mut start = first;
    while start < end {
        let target = plan.owner[pattern[start]] as usize;
        let t_end = plan.begin[target + 1];
        let mut stop = start + 1;
        while stop < end && pattern[stop] < t_end {
            stop += 1;
        }
        if relative.len() <= groups.len() {
            relative.push(Vec::new());
        }
        places(plan, target, &pattern[start..], &mut relative[groups.len()]);
        groups.push((start, stop, target));
        start = stop;
    }
    let shared = Shared(later.as_mut_ptr());
    let relative = &relative[..];
    let column = |(group, j): (usize, usize)| {
        let (start, _, target) = groups[group];
        let at = plan.values_at[target] - origin
            + (pattern[j] - plan.begin[target]) * plan.height(target);
        let source = &panel[(j - first) * tall..][..tall];
        let places = &relative[group];
        for row in j..below {
            // SAFETY: column `j` writes only inside its own column of the target.
            unsafe { *shared.at(at + places[row - start]) -= source[row - first] };
        }
    };
    let columns = groups
        .iter()
        .enumerate()
        .flat_map(|(group, &(start, stop, _))| (start..stop).map(move |j| (group, j)));
    if (end - first) * tall >= PARALLEL_VALUES {
        columns
            .collect::<Vec<_>>()
            .into_par_iter()
            .with_min_len(4)
            .for_each(column);
    } else {
        columns.for_each(column);
    }
}

/// Places in the target supernode of the rows `rows`, which lie in it.
fn places(plan: &Plan, target: usize, rows: &[usize], into: &mut Vec<usize>) {
    let (t_first, t_end) = (plan.begin[target], plan.begin[target + 1]);
    let t_pattern = &plan.rows[plan.rows_at[target]..plan.rows_at[target + 1]];
    into.clear();
    let mut cursor = 0;
    for &row in rows {
        if row < t_end {
            into.push(row - t_first);
            continue;
        }
        while t_pattern[cursor] != row {
            cursor += 1;
        }
        into.push(t_end - t_first + cursor);
    }
}
