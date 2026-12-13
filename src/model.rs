// fem-contact - src/model.rs
// A static model: mesh, materials, couplings, supports, loads, beams and contact pairs.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use crate::beam::Beam;
use crate::contact::Pair;
use crate::element::Elastic;
use crate::factors::Ordering;

/// One degree of freedom of the model.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Dof {
    /// Displacement of a node along x, y or z (axis 0 to 2).
    Node { node: usize, axis: usize },
    /// Displacement of a node along axis 0 to 2 of its own frame, see
    /// `Model::frames`; for a node without a frame the same as `Node`.
    Local { node: usize, axis: usize },
    /// Motion of the reference point of a coupling: displacements along x,
    /// y, z (component 0 to 2) and rotations about x, y, z (3 to 5).
    Reference { coupling: usize, component: usize },
}

/// Coupling of nodes to a reference point. A rigid coupling moves the nodes
/// with the point like a rigid body, and they lose their own degrees of
/// freedom. A distributing one (`spread`) moves the point with the mean
/// motion of the nodes, which keep their degrees of freedom.
#[derive(Debug, Clone, PartialEq)]
pub struct Coupling {
    pub point: [f64; 3],
    pub nodes: Vec<usize>,
    pub spread: bool,
}

/// Limits of one solution run.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Limits {
    /// Upper bound of the number of unknowns.
    pub unknowns: usize,
    /// Upper bound of the entries in the lower triangle of the matrix.
    pub entries: usize,
    /// Largest residual of the equations relative to the largest force.
    pub residual: f64,
    /// Longest time of a calculation in seconds.
    pub seconds: f64,
    /// Order in which the factorisation eliminates the unknowns.
    pub ordering: Ordering,
}

impl Default for Limits {
    fn default() -> Limits {
        Limits {
            unknowns: 1_500_000,
            entries: 150_000_000,
            residual: 1e-6,
            seconds: 1800.0,
            ordering: Ordering::default(),
        }
    }
}

/// The whole model. Units are the caller's; they only have to be
/// consistent, for example N, mm and N/mm^2.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Model {
    pub nodes: Vec<[f64; 3]>,
    /// Ten-node tetrahedra: four corners, then the mid-side nodes in the
    /// order of `element::EDGES`.
    pub elements: Vec<[usize; 10]>,
    pub materials: Vec<Elastic>,
    /// Index into `materials` for every element.
    pub element_material: Vec<usize>,
    pub couplings: Vec<Coupling>,
    /// Nodes with an own frame: the rows are the unit vectors of the three
    /// local axes in x, y, z. Supports of such a node use `Dof::Local`.
    pub frames: Vec<(usize, [[f64; 3]; 3])>,
    /// Prescribed values of degrees of freedom.
    pub supports: Vec<(Dof, f64)>,
    /// Forces at node and reference displacements, moments at reference
    /// rotations. They act in every load step.
    pub loads: Vec<(Dof, f64)>,
    /// Beams between the reference points of two couplings.
    pub beams: Vec<Beam>,
    /// Contact pairs between the faces of the bodies.
    pub pairs: Vec<Pair>,
}

impl Model {
    /// A model of one material without couplings, supports and loads.
    pub fn uniform(nodes: Vec<[f64; 3]>, elements: Vec<[usize; 10]>, material: Elastic) -> Model {
        let count = elements.len();
        Model {
            nodes,
            elements,
            materials: vec![material],
            element_material: vec![0; count],
            ..Model::default()
        }
    }

    /// Prescribes the displacement of every listed node along one axis.
    pub fn hold(&mut self, nodes: &[usize], axis: usize, value: f64) {
        let support = |node: &usize| (Dof::Node { node: *node, axis }, value);
        self.supports.extend(nodes.iter().map(support));
    }

    /// Holds every listed node in place along all three axes.
    pub fn fix(&mut self, nodes: &[usize]) {
        for axis in 0..3 {
            self.hold(nodes, axis, 0.0);
        }
    }

    /// Adds a force along one axis at every listed node.
    pub fn push(&mut self, nodes: &[usize], axis: usize, force: f64) {
        let load = |node: &usize| (Dof::Node { node: *node, axis }, force);
        self.loads.extend(nodes.iter().map(load));
    }

    /// Couples the nodes rigidly to a reference point; the result is its index.
    pub fn couple(&mut self, point: [f64; 3], nodes: &[usize]) -> usize {
        self.couplings.push(Coupling {
            point,
            nodes: nodes.to_vec(),
            spread: false,
        });
        self.couplings.len() - 1
    }

    /// Couples the reference point to the mean motion of the nodes; the
    /// result is its index.
    pub fn couple_spread(&mut self, point: [f64; 3], nodes: &[usize]) -> usize {
        let index = self.couple(point, nodes);
        self.couplings[index].spread = true;
        index
    }
}

/// Sizes and times of one linear solution run.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Stats {
    pub unknowns: usize,
    /// Entries in the lower triangle of the matrix.
    pub entries: usize,
    pub assemble_seconds: f64,
    pub factor_seconds: f64,
    pub solve_seconds: f64,
    /// Largest residual of the equations relative to the largest force.
    pub residual: f64,
}

/// Result of a linear solution run.
#[derive(Debug, Clone, PartialEq)]
pub struct Solution {
    /// Displacement of every node.
    pub moves: Vec<[f64; 3]>,
    /// Motion of every reference point: three displacements, three rotations.
    pub references: Vec<[f64; 6]>,
    /// Reaction at every support, in the order of the supports.
    pub reactions: Vec<f64>,
    pub stats: Stats,
}
