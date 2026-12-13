// fem-contact - src/error.rs
// Named reasons why a model or a solution is refused.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use std::fmt;

/// Reason why a model or a solution is refused. Every refusal carries one
/// of these; nothing ends in a panic or in a silent result.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// The model names a node, element, material, coupling or beam that
    /// does not exist, holds a node twice, holds a value that is not finite
    /// or out of range, or asks for something the chosen solver does not
    /// offer.
    Model,
    /// A material has no positive modulus or a Poisson ratio outside 0 to 0.5.
    Material { material: usize },
    /// An element has no positive volume at an integration point.
    Inverted { element: usize },
    /// The system has more unknowns or matrix entries than the limit allows.
    SystemLimit { unknowns: usize, entries: usize },
    /// The stiffness matrix is not positive definite: a part is not held.
    NotHeld,
    /// The solution does not satisfy the equations to the required accuracy.
    Residual { found: f64 },
    /// The state of the contact pairs did not settle within the rounds.
    Contact { rounds: usize },
    /// The caller has ended the calculation.
    Stopped,
    /// The calculation took longer than the time allowed.
    Duration { seconds: f64 },
}

impl Error {
    /// Stable name of the error for texts and logs.
    pub fn name(&self) -> &'static str {
        match self {
            Error::Model => "model",
            Error::Material { .. } => "material",
            Error::Inverted { .. } => "inverted",
            Error::SystemLimit { .. } => "system_limit",
            Error::NotHeld => "not_held",
            Error::Residual { .. } => "residual",
            Error::Contact { .. } => "contact",
            Error::Stopped => "stopped",
            Error::Duration { .. } => "duration",
        }
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Model => write!(f, "the model is inconsistent or incomplete"),
            Error::Material { material } => {
                write!(f, "material {material} has no usable elastic constants")
            }
            Error::Inverted { element } => write!(f, "element {element} has no positive volume"),
            Error::SystemLimit { unknowns, entries } => write!(
                f,
                "the system exceeds the limits ({unknowns} unknowns, {entries} entries)"
            ),
            Error::NotHeld => write!(f, "the stiffness matrix is singular: a part is not held"),
            Error::Residual { found } => {
                write!(f, "the solution misses the equations by {found:.3e}")
            }
            Error::Contact { rounds } => {
                write!(f, "the contact state did not settle in {rounds} rounds")
            }
            Error::Stopped => write!(f, "the calculation was stopped"),
            Error::Duration { seconds } => {
                write!(f, "the calculation took longer than {seconds} s")
            }
        }
    }
}

impl std::error::Error for Error {}
