# Changelog

All notable changes of `fem-contact`, newest first. The project follows
[Semantic Versioning](https://semver.org/).

## 0.6.2

- **Search record:** `accel::search_record` lists every library tried for a card with the loader's answer, the
  driver and runtime versions, failing calls with their status, and the name and memory of the card taken.
  `FEM_CONTACT_TRACE` prints the lines as well.
- **CUDA card name:** the name of an NVIDIA card comes from the driver library (`nvcuda.dll`, `libcuda.so.1`).
- **Refinement to 1e-12:** the conjugate gradients after a single precision factorisation run until the residual is
  below 1e-12 of the load. On a bolted flange with 726 000 unknowns the results then match the double precision
  factorisation in every printed digit, where 1e-10 left the last digit of six values different; it takes about
  one step more, 3 instead of 2.

## 0.6.1

- **CUDA on Linux:** besides the system search and `CUDA_PATH`/`CUDA_HOME`, the libraries of an NVIDIA card are
  looked for in `/usr/local/cuda/lib64` and `/opt/cuda/lib64`, where NVIDIA's installer and Arch Linux put them
  without registering the folder with the loader.

## 0.6.0

- **Graphics cards:** large systems can be factorised on an AMD card through HIP, rocBLAS and rocSOLVER or on an
  NVIDIA card through CUDA, cuBLAS and cuSOLVER. The libraries are opened at run time; a build without them or a
  machine without a card keeps working on the processor. The feature `accel` (default) holds this code.
- **Own supernodal Cholesky:** the numeric factorisation follows faer's symbolic structure and value layout and
  hands the large supernodes to the card or, on request, to the processor in single precision.
- **Single precision with refinement:** a factor whose large blocks came from single precision preconditions
  conjugate gradients on the matrix in double precision until the residual is below 1e-10 of the load; the
  results match the double precision solution.
- **Switches:** `accel::set_card` and `accel::set_processor_single` at run time, the environment variables
  `FEM_CONTACT_ACCEL`, `FEM_CONTACT_CARD` and `FEM_CONTACT_PROCESSOR_SINGLE` for their first values; `accel::found`
  and `accel::known` name the card.
- **Measured** on a bolted flange with 1.05 million unknowns and 14 contact rounds (Ryzen with eight cores, Radeon
  AI PRO R9700): with two threads 791 s on the processor, 500 s in single precision, 274 s with the card; with
  four threads 449 s, 323 s and 235-253 s; with eight threads 283 s, 251-265 s and 264-297 s.

## 0.5.0

- **Nested dissection:** the module `nd` orders the unknowns by multilevel nested dissection: supervariables,
  heavy-edge coarsening, Fiduccia-Mattheyses refinement and the smallest vertex cover of the cut as separator,
  both sides in parallel. It is the default ordering from 20 000 unknowns on; the field `Limits::ordering`
  selects it, and `Ordering::Amd` keeps the approximate minimum degree. On a bolted flange with 348 000 unknowns
  the fill drops from 3.01e8 to 2.12e8 and the flops of one factorisation from 5.3e11 to 2.2e11; with
  1.05 million unknowns from 2.87e9 to 1.37e9 and from 2.5e13 to 5.4e12, within 2 % of METIS. One factorisation
  of the larger system takes 18 s instead of 72 s on eight cores.

## 0.3.0

- **CalculiX decks:** the module `ccx` reads a subset of the CalculiX input format (`*NODE`, `*ELEMENT` C3D10,
  `*NSET`/`*ELSET` with `GENERATE`, `*MATERIAL`/`*ELASTIC`, `*SOLID SECTION`, `*BOUNDARY`, `*CLOAD`, linear
  static steps, `*NODE PRINT`) and refuses every other keyword with its line. C3D4 elements are refused or, on
  request, turned into C3D10.
- **Result files:** `frd`, `dat` and `vtu` write displacements per step in the .frd layout of CalculiX, the
  `*NODE PRINT` tables of displacements and node forces in the .dat layout, and mesh and displacements as a VTK
  XML file.
- **Program `fem-solve`:** solves a deck from the command line and writes `.frd`, `.dat` and, with `--vtu`, `.vtu`.
- **Comparison with CalculiX:** two example decks and the tables CalculiX 2.20 wrote for them; the test agrees to
  1e-10 relative, and `scripts/compare-ccx.sh` repeats the comparison in a container.

## 0.2.0

- **Stages for own load steps:** the module `kernel` opens the stages of a calculation (`Base`, `places`,
  `transformed`, `springs`, `Contact`, `State`, `Numbering`, `expansion`, `element_stiffness`, `run`) for programs
  that run their load steps themselves.
- **Taking part in the rounds:** `Contact::settle_with` takes a `Rounds` value that adds forces before every round
  and may end the step after a round; `Settled::early` records such an end. `settle` runs with `Plain`, which ends
  the step when the pairs have settled.
- **Contact faces:** `Pair::group` and `Pair::with_group` number the face a pair belongs to.
- **Threads:** `kernel::set_threads` sets the size of the pool before its first use.

## 0.1.0

First release of the finite element kernel that was developed for the bolted-joint program MCalc, as a library of
its own.

- **Elements:** ten-node tetrahedra for isotropic linear elastic materials, several materials per model;
  `quadratic()` adds mid-side nodes to a mesh of linear tetrahedra.
- **Couplings and supports:** rigid and distributing couplings with six motions of their reference point; fixed and
  prescribed displacements, also in a frame of their own per node.
- **Contact:** node-to-node pairs with their own normal, area, penalty stiffness and coefficient of friction, a side
  optionally blended from the nodes of a six-node face; `node_areas()` gives the areas of the nodes of a face set.
- **Friction:** Coulomb's law with sticking and sliding, a secant linearisation of the sliding law, entry of
  closing pairs without shear, sticking from the turning point of a pair that turns back, and slip carried from
  one load step to the next. A sliding state that does not settle is computed again with sticking pairs, or
  refused on request.
- **Beams:** Timoshenko beams in any direction between two reference points; a preload step tightens beams with a
  preload, and the load steps keep it.
- **Solver:** element matrix assembled once on all threads, fixed places of all springs and beams with one ordering
  and symbolic factorisation, a numeric sparse Cholesky factorisation (`faer`) per contact round, residual check
  of every solution; `solve()` for linear models without contact in one factorisation.
- **Results:** displacements, reference motions, reactions, pressure, shear, gap and state of every pair, beam end
  forces, element node forces and section forces of free bodies.
- **Control:** stop handle with progress, time and size limits, thread count from the physical cores or
  `FEM_CONTACT_THREADS`, trace lines with `FEM_CONTACT_TRACE`.
- **Example:** `two_blocks` presses and shears two blocks with a coefficient of friction of 0.2 in three load
  steps.
