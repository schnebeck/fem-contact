# fem-contact

**English** · [Deutsch](README.de.md)

> **fem-contact** – static finite elements with frictional contact, beams and preload, in pure Rust

`fem-contact` computes how elastic parts deform when they press on each other, rub, slide and lift off. You
describe the parts as a mesh of quadratic tetrahedra, connect them with contact pairs, couplings and beams, and run
one or more load steps. The library settles which pairs touch, which stick and which slide, and hands back
displacements, reactions, contact pressures and the forces in every beam.

It was developed as the finite element kernel of the bolted-joint program MCalc, where it computes clamped plate
stacks with preloaded bolts, partial lift-off of the interfaces and slip under transverse loads. This crate holds
the generic core of that kernel; everything specific to bolted joints stayed behind.

## What it does

- **Quadratic solids:** ten-node tetrahedra with four-point integration, one isotropic linear elastic material per
  element. `quadratic()` turns a mesh of linear tetrahedra (for example from
  [tet-mesher](https://github.com/schnebeck/tet-mesher)) into ten-node elements.
- **Contact pairs:** a pair joins two coincident nodes of two bodies, with its own normal, area, penalty stiffness
  and coefficient of friction. A side may also be a point on a six-node face, for meshes that do not match there.
  `node_areas()` works out the area every node of a face stands for.
- **Coulomb friction:** a closed pair sticks until its shear reaches mu times its pressure and slides beyond. A pair
  that turns back while sliding sticks again from its turning point, and the slip of one load step is the starting
  point of the next.
- **Load steps:** each step carries its own loads; the contact state and the slip pass from step to step, so
  loading, unloading and reversing follow the friction history.
- **Beams with preload:** Timoshenko beams between the reference points of two couplings, in any direction. A beam
  with a preload is tightened in a step of its own before the load steps and keeps that preload afterwards, the
  way a bolt does.
- **Couplings and supports:** rigid couplings, distributing couplings (the kind other programs call RBE3), fixed
  or prescribed displacements, and supports in a local frame per node for oblique or radial restraints.
- **Results you can check:** displacements, motions of reference points, reactions at every support, pressure,
  shear, gap and state (open, stick, slip) of every pair, end forces of every beam, node forces of every element and
  section forces of a free body.
- **Fast rounds:** the element matrix is assembled once. The places of all contact springs and beams are known up
  front, so the ordering and the symbolic part of the sparse Cholesky factorisation (from `faer`) are worked out
  once, and each contact round runs only a numeric factorisation. Large systems are ordered by a multilevel
  nested dissection of their own, which cuts the work of a factorisation to a fifth on a million unknowns.
- **Parallel and controllable:** assembly and factorisation run on a thread pool sized to the physical cores. A
  `Stop` handle ends a running calculation and reports the stage and round it has reached; a time limit and size
  limits guard against runaway models.
- **Open stages:** programs with load steps of their own build on `fem_contact::kernel`: assembly, fixed places,
  contact rounds with hooks for forces of their own and an end of the step on their own terms.

## Scope and limits

`fem-contact` covers a well-defined part of structural mechanics, and it covers it carefully:

- **Linear elasticity, small displacements.** Materials are isotropic and linear; geometry does not update with
  the deformation. Plasticity, large rotations, dynamics and temperature are outside its scope.
- **Node-to-node contact.** Pairs are given by the caller and stay paired, which suits matching meshes and small
  sliding. There is no contact search; parts that slide far relative to their mesh size need pairs that a new
  model run sets up again.
- **Penalty springs.** A closed pair overlaps by its pressure over its stiffness. The default stiffness of
  2·10⁶ N/mm³ (for N and mm) keeps that below a micrometre at typical pressures in steel.
- **Pressures per face, not per node.** On quadratic faces the pressure of single pairs alternates between corner
  and mid-side nodes. Resultants such as clamp and friction force, and the pressure averaged over a face, are
  accurate; read pressure fields as such averages.
- **Sliding pairs keep a trace of stiffness.** A sliding pair keeps 10⁻⁷ of its stiffness in the tangent plane, so
  that a body held only by friction stays held. Over long slips this adds a small force on top of Coulomb's limit.
- **Settling in rounds.** A load step takes at most 40 rounds. If the sliding state does not settle, the
  calculation runs again with sticking pairs and says so, unless you ask for an error instead.
- **Beams bend alike in both planes.** The section has one bending stiffness, as round bars and bolts do.
- **No mesher.** Meshes come from the caller, for example from tet-mesher, or as a CalculiX deck through
  `fem-solve`; the library itself takes and returns plain Rust values.

## Try it without writing code

The program `fem-solve` takes a CalculiX input deck, solves it with this library and writes the result files
CalculiX would write. A model can therefore come from any pre-processor that exports CalculiX decks, and the
results open in CalculiX GraphiX (cgx) or, through ccx2paraview or the VTU file, in ParaView.

```bash
cargo install --git https://github.com/schnebeck/fem-contact --bin fem-solve
fem-solve examples/cantilever.inp --vtu
```

From a clone, `cargo run --release --bin fem-solve -- examples/cantilever.inp --vtu` does the same. The run
leaves three files beside the deck:

- `cantilever.frd`: nodes, elements and the displacements of every step, in the ASCII layout of CalculiX
  (`cgx -v cantilever.frd`).
- `cantilever.dat`: the tables the deck asks for with `*NODE PRINT`, displacements (U), node forces (RF) and
  their sums (TOTALS), laid out as in the .dat file of CalculiX.
- `cantilever.vtu` (only with `--vtu`): mesh, material numbers and one displacement field per step as a VTK XML
  file for ParaView and other VTK readers.

Two decks come along: [examples/cantilever.inp](examples/cantilever.inp), a bar meshed with tet-mesher, held at
one end and loaded in three steps (a transverse load, a new load with `OP=NEW`, a prescribed displacement), and
[examples/layers.inp](examples/layers.inp), a block of two materials with `GENERATE` sets and a set made of sets.

**Agreement with CalculiX.** CalculiX 2.20 solved both decks; `tests/ccx.rs` compares every number of every table
of its .dat files with the numbers of `fem-solve`. The largest difference, relative to the largest value of its
table, is 1.0e-10 for the cantilever and 2.3e-15 for the block, both far inside the rounding of the seven
printed digits. `scripts/compare-ccx.sh` installs CalculiX in a throwaway Debian container, runs it on the decks and
repeats the comparison.

**What the reader understands.** The reader takes the subset of the CalculiX format that this library can
compute exactly; everything else stops the run with the keyword and its line, because leaving it out could change
the result.

| Keyword | Read as |
|---|---|
| `*NODE` | node numbers and coordinates, optional `NSET=` |
| `*ELEMENT` | `TYPE=C3D10`, optional `ELSET=`; `C3D4` only with `--c3d4-as-c3d10` (see below) |
| `*NSET`, `*ELSET` | lists of numbers and of set names, `GENERATE`; `NALL` and `EALL` exist without definition |
| `*MATERIAL`, `*ELASTIC` | isotropic: one line with modulus and Poisson ratio |
| `*SOLID SECTION` | `ELSET=` and `MATERIAL=`; every element needs one |
| `*BOUNDARY` | `node or set, first dof[, last dof[, value]]`, dofs 1 to 3, `OP=MOD` or `OP=NEW`; before the first step it holds in all steps |
| `*CLOAD` | `node or set, dof, value` inside a step, `OP=MOD` or `OP=NEW` |
| `*STEP`, `*STATIC`, `*END STEP` | any number of linear static steps; time increments change nothing in a linear step |
| `*NODE PRINT` | `NSET=`, `TOTALS=YES/ONLY`, variables `U` and `RF`; the requests carry on into later steps until a step makes its own |
| `*HEADING`, `*DENSITY`, `*EXPANSION`, `*NODE FILE`, `*EL FILE`, `*EL PRINT`, output requests | read without effect; the program prints a note |

Refused, among others: contact (`*CONTACT PAIR`, `*SURFACE INTERACTION`, `*SURFACE BEHAVIOR`, `*FRICTION`,
`*SURFACE`, gap elements), `*EQUATION`, `*SPRING`, couplings and rigid bodies, distributed and thermal loads,
`*AMPLITUDE`, `*TRANSFORM`, `*INCLUDE`, `NLGEOM`, nonlinear materials and every other procedure than `*STATIC`.

**Limits of the program.**

- Contact stays in the library. CalculiX contact (node-to-surface, surface-to-surface, gap elements) works
  differently from the node pairs of fem-contact, so a deck with contact is refused rather than computed with
  another model.
- The .frd file holds displacements only, no stresses or strains.
- `--c3d4-as-c3d10` gives every linear tetrahedron mid-side nodes on its straight edges. The mesh then computes as
  quadratic elements, which is often closer to the exact solution but not what CalculiX computes for C3D4.
- Each step is solved on its own from the unloaded state with the supports and loads that hold in it. For linear
  static steps this is what CalculiX does as well.
- RF is the sum of the element forces at a node, as in CalculiX: the reaction at a held degree of freedom, the
  applied load at a free one.

## Usage

```toml
[dependencies]
fem-contact = { git = "https://github.com/schnebeck/fem-contact" }
```

A sketch of a contact model; [examples/two_blocks.rs](examples/two_blocks.rs) is the complete program:

```rust
use fem_contact::{analyse, node_areas, ContactState, Dof, Model, Options, Pair, Step, DEFAULT_STIFFNESS};

// nodes and ten-node elements of two blocks, the lower top face meeting the upper bottom face
let mut model = Model::uniform(nodes, elements, steel);
let areas = node_areas(&model.nodes, &model.elements, &lower_face);
for ((lower, upper), area) in lower_face.iter().zip(&upper_face).zip(&areas) {
    let pair = Pair::new(*lower, *upper, [0.0, 1.0, 0.0], *area, DEFAULT_STIFFNESS)
        .expect("a normal")
        .with_friction(0.2);
    model.pairs.push(pair);
}
model.fix(&bottom);
let top = model.couple_spread([10.0, 20.0, 10.0], &top_face);
let at = |component| Dof::Reference { coupling: top, component };

let steps = [
    Step::new().with(at(1), -10_000.0),
    Step::new().with(at(1), -10_000.0).with(at(0), 1_000.0),
];
let analysis = analyse(&model, &steps, &Options::default())?;
for step in &analysis.steps {
    let sliding = step.pairs.iter().filter(|pair| pair.state == ContactState::Slip).count();
    println!("{sliding} pairs slide, {} rounds", step.rounds);
}
```

`solve()` handles a model without contact and beams in a single factorisation.

## Graphics card and single precision

Large systems, from about a million unknowns on, spend most of their time in the numeric factorisation. With the
feature `accel` (on by default) the library looks for the HIP libraries of an AMD card (ROCm on Linux, HIP SDK on
Windows) or for CUDA, cuBLAS and cuSOLVER of an NVIDIA card when it starts, in the system search path and below
`HIP_PATH`, `ROCM_PATH`, `CUDA_PATH` or `CUDA_HOME`, and on Linux also in `/opt/rocm/lib`, `/usr/local/cuda/lib64` and
`/opt/cuda/lib64`. A card needs the libraries of ROCm or of the CUDA toolkit, not only the graphics driver. Nothing has to be installed to build or run it; without a card
it computes on the processor as before.

When a card is found, the large blocks of the factorisation run on it in single precision, and conjugate gradients
on the matrix in double precision bring every solution back to full accuracy. The same refinement serves the
option to compute those blocks in single precision on the processor, which pays on machines with few cores.

| Threads | Processor (faer) | Single precision on the processor | Card |
| --- | --- | --- | --- |
| 2 | 797 s | 532 s | 311 s |
| 4 | 450 s | 348 s | 310 s |
| 8 | 286 s | 278 s | 316 s |

The table holds a whole contact analysis of a bolted flange with 1.05 million unknowns and 14 rounds on a Ryzen
with eight cores and a Radeon AI PRO R9700, refined to a residual of 1e-12; all results agree in every printed digit.
With many fast cores neither single precision nor the card pays: the refinement then costs about as much as the
faster factorisation saves.

`accel::set_card` and `accel::set_processor_single` switch both at run time. `FEM_CONTACT_ACCEL` chooses the search
(`auto`, `hip`, `cuda`, `cpu` for the own factorisation without a card, `off`), `FEM_CONTACT_CARD=0` and
`FEM_CONTACT_PROCESSOR_SINGLE=1` set the first values of the switches.

`accel::search_record` tells why a card was taken or not: every library tried with the loader's answer, the
versions of driver and runtime, failing calls with their status, the name and the memory of the card. A program
can put these lines into a support report; `FEM_CONTACT_TRACE` prints them while the search runs.

## Documentation and examples

- [docs/howto.md](docs/howto.md): building a model, contact pairs, beams and preload, load steps, reading results,
  errors
- [docs/algorithm.md](docs/algorithm.md): how the kernel works, stage by stage, with its constants
- [examples/two_blocks.rs](examples/two_blocks.rs): `cargo run --release --example two_blocks` presses and shears
  two blocks and prints the contact states and forces of every step
- [examples/cantilever.inp](examples/cantilever.inp), [examples/layers.inp](examples/layers.inp): CalculiX decks
  for `fem-solve`
- [scripts/compare-ccx.sh](scripts/compare-ccx.sh): repeats the comparison with CalculiX in a container
- [CHANGELOG.md](CHANGELOG.md)

## Development

```bash
cargo test --release
cargo clippy --all-targets -- -D warnings
cargo fmt --check
```

`FEM_CONTACT_THREADS` sets the number of threads; `FEM_CONTACT_TRACE` makes the library report every stage and
contact round with its timing on standard error.

## License

Copyright (C) 2026 Thorsten Schnebeck.

`fem-contact` is free software under the GNU General Public License, version 3 or later
(`GPL-3.0-or-later`). The full text is in [COPYING](COPYING) and [LICENSES/GPL-3.0-or-later.txt](LICENSES/GPL-3.0-or-later.txt).
There is no warranty, to the extent permitted by law.
