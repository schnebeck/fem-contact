// fem-contact - src/ccx/mod.rs
// CalculiX input decks in, CalculiX and VTK result files out.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! A subset of the CalculiX input format, enough for linear static models
//! of ten-node tetrahedra: `*NODE`, `*ELEMENT` (C3D10; C3D4 only on
//! request, turned into C3D10), `*NSET` and `*ELSET` (with `GENERATE` and
//! sets of sets), `*MATERIAL` with `*ELASTIC` (isotropic),
//! `*SOLID SECTION`, `*BOUNDARY`, `*CLOAD` (both with `OP=NEW|MOD`),
//! `*STEP`/`*STATIC`/`*END STEP` for any number of steps and `*NODE PRINT`
//! with U and RF. `*HEADING`, `*DENSITY`, `*EXPANSION` and the other
//! output requests are read and change nothing. Every other keyword and
//! every unknown parameter is refused with its line, since passing over
//! it could change the result; this holds for contact, equations,
//! springs and couplings, which the reader leaves out.
//!
//! [`read`] gives a [`Deck`], [`run`] solves its steps, and [`frd`], [`dat`]
//! and [`vtu`] write the results.

mod cards;
mod dat;
mod deck;
mod finish;
mod frd;
mod material;
mod numbers;
mod read;
mod refuse;
mod run;
mod step;
mod vtu;

pub use cards::DeckError;
pub use dat::dat;
pub use deck::{Deck, DeckStep, Print, Totals};
pub use frd::frd;
pub use read::{read, ReadOptions};
pub use run::{run, Outcome, RunError};
pub use vtu::vtu;
