# How fem-contact computes a model

This page follows one call of `analyse()` from the model to the results. The numbers in it are the constants of the
source; the module that holds each stage is named in brackets. `solve()` shares the first four stages and then
factorises once (section 9).

## 1. Model check (`validate`)

Before any matrix is built the model is refused with `Error::Model` when a node coordinate or a load is not finite,
an element names a missing node, an element has no material or a missing one, a pair names a missing node or has a
frame that is not of unit rows, a negative area, a stiffness that is not positive or a negative friction
coefficient, or a beam names a missing coupling, has two reference points in the same place or a section value
that is negative or not finite.

## 2. Numbering (`numbering`, `spread`)

Every node has three slots for its displacements, every coupling six for the motion of its reference point. A
node displacement is written as a sum of up to three slots times factors:

- a free node is its own slot,
- a node of a rigid coupling is the displacement of the reference point plus the rotation of the point crossed
  with the arm from the point to the node; its own slots carry no equation,
- a node with a frame moves by its three slots along the local axes, so `Dof::Local` addresses them directly.

A distributing coupling replaces its six slots by fixed sums of node displacements. With area weights w_i that sum
to one, the centre c = Σ w_i x_i and the arms a_i = x_i − c, the mean rotation is θ = J⁻¹ Σ w_i a_i × u_i with
J = Σ w_i (|a_i|² I − a_i a_iᵀ), and the reference point p moves by u_mean + θ × (p − c). The weights are the node
areas of section 6 on the faces of the set; a set without such faces weighs its nodes equally. A set whose nodes lie
on one line fixes no rotation and is refused.

Slots of nodes that no element uses carry no equation. Supports take their slot out of the equations and give it
its value; the remaining slots are numbered in order and become the unknowns. A node in two rigid couplings, a
support at a rigidly coupled node or at a distributing reference point ends with `Error::Model`.

## 3. Element stiffness (`element`)

The ten-node tetrahedron uses the quadratic shape functions in volume coordinates and the four-point rule at
(0.5854102, 0.1381966, 0.1381966, 0.1381966) and its permutations, each point with a quarter of the volume. The rule
integrates polynomials of degree two exactly and so covers the stiffness of an element with straight edges. The material enters through the Lamé constants. An element whose Jacobian is not
positive at an integration point ends with `Error::Inverted`; a material with a modulus that is not positive or a
Poisson ratio outside [0, 0.5) ends with `Error::Material`.

## 4. Assembly (`assemble`)

The elements are worked out on all threads in batches of 16 384 and added in their order, so the result does not
depend on the thread count. Each entry of an element matrix is spread over the slots of its two node displacements;
entries in the lower triangle of the unknowns are kept, entries against a held slot move to the right-hand side
times the prescribed value. Whenever 8 000 000 entries have been collected they are sorted and duplicates summed.
More unknowns or entries than the limits allow (by default 1 500 000 and 150 000 000) end with
`Error::SystemLimit`.

The model loads are spread over the slots of their degree of freedom in the same way. Together with the share of
the prescribed values they start the right-hand side of every round (`staged`).

## 5. Fixed places and symbolic factorisation (`pattern`)

The contact rounds change values of the matrix, not its places. Every spring a pair can carry and every beam
therefore gets its places at the start, with the value zero. The ordering and the symbolic Cholesky factorisation
of this pattern (from `faer`) are worked out once; a round fills in the values of the springs and beams it needs
and runs the numeric factorisation only.

The ordering decides how much fill the factorisation creates. Systems from 20 000 unknowns on get a multilevel
nested dissection (`nd`); smaller ones the approximate minimum degree of `faer`:

1. Unknowns with the same closed neighbourhood, such as the three displacements of a node, become one weighted
   vertex.
2. A vertex separator splits the graph into two parts without a common entry. The parts are ordered first, in
   parallel, the separator last; the parts are split again down to 32 vertices.
3. Each split coarsens the part by heavy-edge matching from a fixed seed down to about 120 vertices, grows a first
   cut breadth first from eight starts, and refines the cut on every finer level with Fiduccia-Mattheyses passes.
4. The smallest vertex cover of the cut edges (Koenig's theorem, from a largest matching) becomes the separator;
   greedy moves then make it lighter where that keeps the sides balanced.

The result is the same in every run. On the meshes of a bolted flange the fill comes within a few percent of
METIS; see the CHANGELOG for measured times.

## 6. Contact pairs (`pair`, `contact`, `contact_blend`, `areas`)

A pair has a frame of three rows: first tangent, normal, second tangent. The first tangent is the global x axis
projected onto the plane normal to the pair, or the global z axis when the normal lies within about 25° of x; the
second tangent is the cross product of the first tangent and the normal. For the normal +y the frame is the global
one. The gap of a pair is the displacement of its upper side relative to its lower side in this frame; a side is a
node, or a point of a six-node face whose motion is the sum of the face nodes times their weights.

`node_areas()` takes a face of six nodes as four triangles: a corner stands for a twelfth, a mid-side node for a
quarter of the area of the triangle of the corners.

A closed pair carries three springs of its stiffness times its area: one along the normal, two along the tangents.
Its pressure is the stiffness times the overclosure, zero for an open pair.

## 7. Contact rounds (`contact`)

At the start of the calculation every pair is closed and sticking. A round

1. adds the springs of the closed pairs and the forces of their friction laws to the beams of the step,
2. factorises and solves, and checks the residual (section 10),
3. closes every open pair whose gap is below −h and keeps every closed pair whose gap is below +h, with
   h = 10⁻⁹ times the largest gap of all pairs,
4. renews the friction law of every pair from the solution (section 8).

The step has settled when no pair changes its state and the shear stresses used in the round agree with those of
the friction law to 10⁻⁴, summed over the closed area and relative to the sum of the stresses. A pair at the edge of
the contact zone can change with every round, because its pressure is next to zero in either state: a pair that
has changed more than three times stays open, in later steps as well. A step that has not settled after 40 rounds
ends with `Error::Contact`; with `Options::fallback` the whole calculation then runs again with sticking pairs and
reports `Sliding::Unsettled`.

A caller of `Contact::settle_with` takes part through `Rounds`: its forces join the step forces before the springs
of step 1, and after step 4 it may end the step itself, which `Settled::early` records.

## 8. Friction law (`friction`, `friction_law`)

Each pair has an anchor: the relative tangential position at which it is free of shear. Its distance from the
anchor is d. With the stiffness k of the pair, its pressure p and the coefficient μ:

- **Stick** while k·|d| ≤ μ·p: the shear stress is k·d.
- **Slip** beyond: the shear stress has the size μ·p and points along d. A round solves this law in its linear form
  about the solution before: the limit stress as a force, no stiffness along the slip direction and the stiffness
  μ·p / |d| across it. A sliding pair keeps 10⁻⁷·k in every direction of the plane, which holds a body that only
  friction holds.
- **Onset:** a pair that is open in a round enters the next round, should it close, sliding along its distance
  from the anchor with zero shear, since its anchor may lie far behind the place where it touches. The round after
  gives it its law.
- **Turning point:** a sliding pair whose distance from the anchor has turned against its slip direction sticks
  from the turning point on. Its anchor moves so that its stress there is the limit along the old direction.

At the end of a step the anchors move by the slip: a closed pair keeps its shear stress as a sticking pair, an open
pair starts free of shear where it stands. The next step starts from this state, so unloading after a slip leaves
the slip in place.

## 9. Beams and preload (`beam`, `beam_entries`, `steps`)

The beam matrix is the two-node Timoshenko beam with twelve places, set up in the frame of the beam whose y axis
runs from the foot to the head (the frame of section 6 with the beam axis in place of the normal). Its bending
part uses φ = 12·EI / (G·A_s·L²); with a shear stiffness of zero the beam bends without shear deformation. Each
place is a sum of unknowns: the global motions of the reference point times the row of the frame. The entries are
TᵀKT for that map.

When a beam carries a preload, a preload step comes first. In it each preloaded beam acts with its matrix less the
axial rows and columns, so it is free along its axis, and its preload pulls the two reference points together. The
load steps then set the whole matrix and add forces that keep the axial part at its state of the preload step:
the axial force of the beam is the preload plus the axial stiffness times the change of length since then. Beams
without a preload act whole in every step.

## 10. Residual check (`round`)

After every solution the equations of the round are evaluated with the solved values. The largest unbalance
relative to the largest force must stay below 10⁻⁶ (`Limits::residual`), and every value must be finite; otherwise
the calculation ends with `Error::Residual`. A matrix that is not positive definite fails already in the
factorisation with `Error::NotHeld`.

## 11. Results (`result`, `reactions`, `forces`)

- **Pairs:** state, pressure and shear of the last round with the states it used, and the gap.
- **Beams:** end forces in the beam frame, the preload included.
- **Reactions:** the internal force at the slot of a support less the loads there. The internal force collects the
  elements that touch the slot, the springs of the closed pairs (normal stiffness times gap and the shear stress of
  the law, times area) and the end forces of the beams. Supports with a prescribed value other than zero may not
  sit on pair or beam nodes, since springs and beams leave held slots out of their entries; such a model is refused.
- **Free bodies:** `element_forces()` is the element stiffness times the node displacements; `section_forces()`
  sums these over a set of elements at the nodes of a cut and takes the moment about a point.

`solve()` runs sections 1 to 4, factorises the assembled matrix once with the right-hand side of the model loads
and the prescribed values, checks the residual and returns displacements and reactions. It refuses models with
pairs or beams.

## 12. Threads, tracing and stopping (`pool`, `trace`, `watch`)

All work runs on one thread pool with a thread per physical core; `kernel::set_threads` before the first use, or
else `FEM_CONTACT_THREADS`, sets another count (at most 256). Calculations started side by side share the pool. `FEM_CONTACT_TRACE` writes one line per phase and two
per contact round to standard error: the factorisation time, the quantiles of the friction demand k·|d| / (μ·p) of
the closed pairs, the number of changing pairs and the remaining difference of the shear stresses. The watch asks
the `Stop` handle and the time limit (by default 1800 s) before every round.

## Constants

| Constant | Value | Module |
| --- | --- | --- |
| Default contact stiffness | 2·10⁶ per area (N/mm³ in N and mm) | `contact` |
| Rounds per step | 40 | `contact` |
| Changes before a pair stays open | 3 | `contact` |
| Gap band for keeping a state | 10⁻⁹ of the largest gap | `contact` |
| Friction tolerance | 10⁻⁴ | `friction_law` |
| Stiffness kept by a sliding pair | 10⁻⁷ of its stiffness | `friction_law` |
| Elements per assembly batch | 16 384 | `assemble` |
| Entries between merges | 8 000 000 | `assemble` |
| Residual limit | 10⁻⁶ | `model` |
| Unknowns, entries, seconds | 1 500 000, 150 000 000, 1800 | `model` |
