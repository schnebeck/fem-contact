// fem-contact - src/friction_trace.rs
// Trace line on the friction demand of the closed pairs.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! For every closed pair the shear stress a sticking spring would carry at
//! the solution is compared with Coulomb's limit friction times pressure.
//! The line gives quantiles of that ratio over the closed pairs, weighted by
//! area, together with the mean pressure and the mean tangential distance
//! from the anchor. A ratio above one means the pair slides.

use crate::contact::Pair;
use crate::friction::{pressure, reach, Slide};

/// Quantiles of the demand ratio and mean values of the closed pairs.
pub fn summary(slide: &Slide, pairs: &[Pair], closed: &[bool], moves: &[[f64; 3]]) -> String {
    if !slide.coulomb {
        return String::from("no friction");
    }
    let mut ratios: Vec<(f64, f64)> = Vec::new();
    let mut area = 0.0;
    let mut press = 0.0;
    let mut distance = 0.0;
    for (index, pair) in pairs.iter().enumerate() {
        if !closed[index] {
            continue;
        }
        let away = reach(pair, &slide.anchors[index], moves);
        let length = away[0].hypot(away[1]);
        let limit = pair.friction * pressure(pair, moves);
        let ratio = if limit > 0.0 {
            pair.stiffness * length / limit
        } else {
            f64::INFINITY
        };
        ratios.push((ratio, pair.area));
        area += pair.area;
        press += pressure(pair, moves) * pair.area;
        distance += length * pair.area;
    }
    if area <= 0.0 {
        return String::from("no closed pair");
    }
    ratios.sort_by(|a, b| a.0.total_cmp(&b.0));
    let quantile = |share: f64| {
        let mut sum = 0.0;
        for (ratio, weight) in &ratios {
            sum += weight;
            if sum >= share * area {
                return *ratio;
            }
        }
        ratios.last().map_or(0.0, |item| item.0)
    };
    format!(
        "demand/limit q10 {:.3e} q50 {:.3e} q90 {:.3e}; mean p {:.3e}, mean slip {:.3e}, closed {}",
        quantile(0.1),
        quantile(0.5),
        quantile(0.9),
        press / area,
        distance / area,
        ratios.len()
    )
}
