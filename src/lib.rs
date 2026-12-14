// fem-contact - src/lib.rs
// Linear elastic finite elements with node-to-node penalty contact and Coulomb friction.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! `fem-contact` solves static, linear elastic models of ten-node
//! tetrahedra, joined by rigid and distributing couplings and by beams,
//! with contact between coincident node pairs. A closed pair is a set of
//! penalty springs; its tangential springs follow Coulomb's law with
//! sticking and sliding. The contact state settles in rounds, each one
//! numeric factorisation of a sparse Cholesky decomposition whose ordering
//! and symbolic part are worked out once. Beams can carry a preload that a
//! preload step applies before the load steps.
//!
//! [`solve`] handles a model without contact and beams in one
//! factorisation; [`analyse`] runs the load steps of a model with them.
//! [`kernel`] opens the stages of a calculation to callers that run their
//! load steps themselves.
//!
//! ```
//! use fem_contact::{quadratic, solve, Elastic, Limits, Model};
//!
//! # fn main() -> Result<(), fem_contact::Error> {
//! // A unit cube of six tetrahedra around its diagonal from corner 0 to 7.
//! let corners = vec![
//!     [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0],
//!     [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0], [1.0, 1.0, 1.0],
//! ];
//! let tets = vec![
//!     [0, 1, 3, 7], [0, 2, 3, 7], [0, 2, 6, 7],
//!     [0, 4, 6, 7], [0, 4, 5, 7], [0, 1, 5, 7],
//! ];
//! let (nodes, elements) = quadratic(&corners, &tets).expect("valid corners");
//! let steel = Elastic { modulus: 210_000.0, poisson: 0.3 };
//! let mut model = Model::uniform(nodes, elements, steel);
//! let at = |z: f64| -> Vec<usize> {
//!     (0..model.nodes.len()).filter(|node| model.nodes[*node][2] == z).collect()
//! };
//! let (bottom, top) = (at(0.0), at(1.0));
//! model.fix(&bottom);
//! model.push(&top, 2, -100.0 / top.len() as f64);
//! let solution = solve(&model, &Limits::default())?;
//! let carried: f64 = solution.reactions.iter().sum();
//! assert!((carried - 100.0).abs() < 1e-6);
//! # Ok(())
//! # }
//! ```

#![allow(clippy::needless_range_loop)]

pub mod accel;
mod analysis;
mod areas;
mod assemble;
pub mod beam;
mod beam_entries;
pub mod ccx;
mod contact;
mod contact_blend;
mod dense;
pub mod element;
mod error;
pub mod factors;
mod forces;
pub mod friction;
mod friction_law;
mod friction_trace;
pub mod kernel;
mod mesh;
mod model;
pub mod nd;
mod numbering;
mod pair;
mod pattern;
mod pool;
mod reactions;
mod refine;
mod result;
mod round;
mod rounds;
mod solve;
mod spread;
mod staged;
mod steps;
pub mod supernodal;
mod trace;
mod update;
mod validate;
mod vector;
mod watch;

pub use analysis::{analyse, Friction, Options};
pub use areas::node_areas;
pub use beam::{Beam, Section};
pub use contact::{Blend, Pair, DEFAULT_STIFFNESS};
pub use element::Elastic;
pub use error::Error;
pub use factors::Ordering;
pub use forces::{element_forces, section_forces};
pub use mesh::{quadratic, volume6};
pub use model::{Coupling, Dof, Limits, Model, Solution, Stats};
pub use pool::threads;
pub use result::{Analysis, ContactState, PairResult, Sliding, StepResult};
pub use solve::solve;
pub use steps::Step;
pub use watch::{Progress, Stage, Stop};
