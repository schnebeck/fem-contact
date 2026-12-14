// fem-contact - src/factors.rs
// Sparse Cholesky factors with a choice of the fill-reducing ordering.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! The symbolic factorisation holds the ordering and the places of the
//! factor; it depends on the places of the matrix only and serves every
//! numeric factorisation of matrices with these places.

use std::sync::Arc;

use faer::dyn_stack::{MemBuffer, MemStack};
use faer::perm::PermRef;
use faer::sparse::linalg::cholesky::{
    factorize_symbolic_cholesky, LltRef, SymbolicCholesky, SymmetricOrdering,
};
use faer::sparse::{SparseColMat, SparseColMatRef, SymbolicSparseColMat, SymbolicSparseColMatRef};
use faer::{get_global_parallelism, Conj, MatMut, Side};

use crate::accel;
use crate::error::Error;
use crate::nd;
use crate::refine;
use crate::supernodal::Plan;

/// Smallest system that the nested dissection orders; below it the
/// approximate minimum degree gives as little fill at less cost.
pub const DISSECTION_FROM: usize = 20_000;

/// Order in which the factorisation eliminates the unknowns.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Ordering {
    /// Approximate minimum degree.
    Amd,
    /// Multilevel nested dissection of the graph of the matrix; systems
    /// below `DISSECTION_FROM` unknowns use approximate minimum degree.
    #[default]
    Dissection,
}

/// Symbolic factorisation of a lower triangle with the given ordering.
pub fn symbolic(
    lower: SymbolicSparseColMatRef<'_, usize>,
    ordering: Ordering,
) -> Option<Arc<SymbolicCholesky<usize>>> {
    let params = Default::default();
    let found = match ordering {
        Ordering::Dissection if lower.ncols() >= DISSECTION_FROM => {
            let forward = nd::order(lower);
            let mut inverse = vec![0usize; forward.len()];
            for (position, &unknown) in forward.iter().enumerate() {
                inverse[unknown] = position;
            }
            let perm = PermRef::new_checked(&forward, &inverse, forward.len());
            factorize_symbolic_cholesky(lower, Side::Lower, SymmetricOrdering::Custom(perm), params)
        }
        _ => factorize_symbolic_cholesky(lower, Side::Lower, SymmetricOrdering::Amd, params),
    };
    found.ok().map(Arc::new)
}

/// Symbolic and numeric factorisation of a matrix given by its lower triangle.
pub fn factorise(
    matrix: SparseColMatRef<'_, usize, f64>,
    ordering: Ordering,
) -> Result<Factors, Error> {
    let unknowns = matrix.ncols();
    let entries = matrix.compute_nnz();
    let found = symbolic(matrix.symbolic(), ordering);
    let found = found.ok_or(Error::SystemLimit { unknowns, entries })?;
    let plan = plan_for(&found, matrix.symbolic());
    numeric(&found, plan.as_deref(), matrix)
}

/// Plan of the own supernodal factorisation when it is chosen.
pub fn plan_for(
    symbolic: &SymbolicCholesky<usize>,
    lower: SymbolicSparseColMatRef<'_, usize>,
) -> Option<Arc<Plan>> {
    if !accel::own_factorisation() {
        return None;
    }
    let plan = Plan::new(symbolic, lower)?;
    if !plan.worth_a_card() && !accel::processor_only() {
        return None;
    }
    Some(Arc::new(plan))
}

/// Numeric factorisation: with the plan by the own supernodal code and
/// the card when one is open, else by `faer`. When the card fails, the
/// processor repeats the work.
pub fn numeric(
    symbolic: &Arc<SymbolicCholesky<usize>>,
    plan: Option<&Plan>,
    matrix: SparseColMatRef<'_, usize, f64>,
) -> Result<Factors, Error> {
    let Some(plan) = plan else {
        return Factors::new(symbolic, matrix);
    };
    let values = matrix.val();
    let device = accel::device().filter(|_| plan.worth_a_card());
    let single = device.is_some() && accel::single();
    let narrow = accel::processor_single() && plan.worth_a_card();
    let (numeric, inexact) = match plan.factorise(values, device, single, narrow) {
        Ok(numeric) => (numeric, single || narrow),
        Err(_) if device.is_some() => (plan.factorise(values, None, false, narrow)?, narrow),
        Err(error) => return Err(error),
    };
    let exact = match inexact {
        true => Some(Arc::new(owned(matrix))),
        false => None,
    };
    Ok(Factors {
        symbolic: Arc::clone(symbolic),
        numeric,
        exact,
    })
}

/// Copy of a lower triangle for the refinement of the solves.
fn owned(matrix: SparseColMatRef<'_, usize, f64>) -> SparseColMat<usize, f64> {
    let shape = matrix.symbolic();
    let size = shape.ncols();
    let places = SymbolicSparseColMat::new_checked(
        size,
        size,
        shape.col_ptr().to_vec(),
        None,
        shape.row_idx().to_vec(),
    );
    SparseColMat::new(places, matrix.val().to_vec())
}

/// Numeric Cholesky factors of a symmetric matrix given by its lower triangle.
#[derive(Debug, Clone)]
pub struct Factors {
    symbolic: Arc<SymbolicCholesky<usize>>,
    numeric: Vec<f64>,
    /// The matrix itself when the factor is inexact and solves refine.
    exact: Option<Arc<SparseColMat<usize, f64>>>,
}

impl Factors {
    /// Factorises the matrix whose places are those of the symbolic factorisation.
    pub fn new(
        symbolic: &Arc<SymbolicCholesky<usize>>,
        matrix: SparseColMatRef<'_, usize, f64>,
    ) -> Result<Factors, Error> {
        let mut numeric = vec![0.0; symbolic.len_val()];
        let par = get_global_parallelism();
        let scratch = symbolic.factorize_numeric_llt_scratch::<f64>(par, Default::default());
        let mut buffer = MemBuffer::try_new(scratch).map_err(|_| Error::NotHeld)?;
        symbolic
            .factorize_numeric_llt::<f64>(
                &mut numeric,
                matrix,
                Side::Lower,
                Default::default(),
                par,
                MemStack::new(&mut buffer),
                Default::default(),
            )
            .map_err(|_| Error::NotHeld)?;
        Ok(Factors {
            symbolic: Arc::clone(symbolic),
            numeric,
            exact: None,
        })
    }

    /// Replaces the right-hand sides by the solutions.
    pub fn solve_in_place(&self, right: MatMut<'_, f64>) {
        self.solve_to(right, refine::FULL);
    }

    /// Replaces the right-hand sides by solutions whose residual is at
    /// most `goal` times the largest right-hand value; exact factors
    /// reach full accuracy in any case.
    pub fn solve_to(&self, right: MatMut<'_, f64>, goal: f64) {
        match &self.exact {
            Some(lower) => refine::solve(lower, right, &|column| self.substitute(column), goal),
            None => self.substitute(right),
        }
    }

    /// True when the factor is inexact and solves refine.
    pub fn inexact(&self) -> bool {
        self.exact.is_some()
    }

    /// Brings `solution` of the system with the right-hand side `given` to
    /// full accuracy; nothing to do for exact factors.
    pub fn finish(&self, given: &[f64], solution: &mut [f64]) {
        let Some(lower) = &self.exact else {
            return;
        };
        let size = given.len();
        let precondition = |values: &mut Vec<f64>| {
            self.substitute(MatMut::from_column_major_slice_mut(values, size, 1))
        };
        refine::improve(lower, given, solution, &precondition, refine::FULL);
    }

    fn substitute(&self, right: MatMut<'_, f64>) {
        let par = get_global_parallelism();
        let scratch = self
            .symbolic
            .solve_in_place_scratch::<f64>(right.ncols(), par);
        let mut buffer = MemBuffer::new(scratch);
        LltRef::<'_, usize, f64>::new(&self.symbolic, &self.numeric).solve_in_place_with_conj(
            Conj::No,
            right,
            par,
            MemStack::new(&mut buffer),
        );
    }
}
