# Using fem-contact

This guide builds a model step by step: mesh and material, supports and loads, couplings, contact pairs, beams
with preload, load steps, and finally the results. For what happens inside, see [algorithm.md](algorithm.md).

## Add the dependency

The crate is not on crates.io; add it as a git dependency:

```toml
[dependencies]
fem-contact = { git = "https://github.com/schnebeck/fem-contact" }
```

Pin a commit with `rev = "..."` for reproducible builds. Build in release mode for anything beyond toy models; the
sparse factorisation is slow without optimisation.

## Units

The library has no units of its own. Use any consistent set; the examples use N, mm and N/mm² (MPa), so
stiffnesses per area are in N/mm³ and beam bending stiffnesses in N·mm².

## Mesh and material

A `Model` holds the nodes and the ten-node tetrahedra. An element lists its four corners first, then the mid-side
nodes of the edges 0-1, 1-2, 2-0, 0-3, 1-3 and 2-3 (`element::EDGES`). The corners must give a positive volume.

```rust
use fem_contact::{quadratic, Elastic, Model};

let steel = Elastic { modulus: 210_000.0, poisson: 0.3 };
let (nodes, elements) = quadratic(&corners, &tets).expect("valid corner indices");
let mut model = Model::uniform(nodes, elements, steel);
```

`quadratic()` takes linear tetrahedra, fixes their orientation and adds shared mid-side nodes. For several
materials, fill `model.materials` and give each element its index in `model.element_material`.

Bodies that touch each other through contact need nodes of their own on both sides of the interface. Mesh each
body separately with the same surface triangulation on the common face, then append the nodes and elements of the
second body with shifted indices.

## Supports and loads

Supports are prescribed values of degrees of freedom; `Dof::Node { node, axis }` names a node displacement along
x, y or z (axis 0, 1, 2).

```rust
model.fix(&bottom);                 // all three directions held at zero
model.hold(&top, 1, -0.002);        // prescribed displacement along y
model.push(&edge, 0, 25.0);         // a force along x at every listed node
```

Model loads (`model.loads`) act in every load step. Make sure the model cannot move as a rigid body: six
independent supports at least, or contact and friction that hold it. A model that is not held ends with
`Error::NotHeld` or `Error::Residual`.

For a restraint that is not along x, y or z, give the node a frame in `model.frames` (rows are the unit vectors of
its local axes) and support it with `Dof::Local { node, axis }`. A radial support of a cylinder face, for example,
holds the axial and circumferential local axes and leaves the radial one free.

## Couplings

A coupling ties a set of nodes to a reference point with six motions: three displacements and three rotations,
addressed as `Dof::Reference { coupling, component }`.

- `model.couple(point, &nodes)` is rigid: the nodes move with the point like a rigid body. Their own degrees of
  freedom vanish, so they cannot carry supports of their own.
- `model.couple_spread(point, &nodes)` is distributing: the point follows the area-weighted mean motion of the
  nodes, which keep their freedom. Use it to apply a resultant force and moment to a face without stiffening it.

A rigid coupling without nodes is a free point in space, useful as the clamped end of a beam.

## Contact pairs

A `Pair` joins a node of the lower body with the coincident node of the upper body:

```rust
use fem_contact::{node_areas, Pair, DEFAULT_STIFFNESS};

let areas = node_areas(&model.nodes, &model.elements, &lower_face);
for ((lower, upper), area) in lower_face.iter().zip(&upper_face).zip(&areas) {
    let pair = Pair::new(*lower, *upper, normal, *area, DEFAULT_STIFFNESS)
        .expect("a normal with length")
        .with_friction(0.15);
    model.pairs.push(pair);
}
```

- **Normal:** points from the lower body into the upper body, that is along the outer normal of the lower face. A
  positive gap along it opens the pair.
- **Area:** the share of the interface the pair stands for. `node_areas()` gives it from the element faces whose
  six nodes all lie in the node set: a twelfth of a face for a corner, a quarter for a mid-side node.
- **Stiffness:** penalty stiffness per area along the normal and in the tangent plane. A closed pair overlaps by
  pressure over stiffness. `DEFAULT_STIFFNESS` (2·10⁶ N/mm³) suits steel in N and mm; scale it with the modulus for
  other materials.
- **Friction:** the coefficient of Coulomb's law; zero for a frictionless pair.
- **Blend:** where the meshes do not match, one side of a pair can be a point on a six-node face. Set
  `pair.blend = Some(Blend { nodes, weights, upper })` with the six face nodes, their shape function values at the
  point, and which side the point replaces.

Every pair starts closed and sticking. Nodes of a pair must not carry a prescribed displacement other than zero;
fixed nodes are fine.

## Beams and preload

A `Beam` runs between the reference points of two couplings. Its frame has the y axis from the foot to the head,
and its section bends alike in both planes:

```rust
use fem_contact::{Beam, Section};

let foot = model.couple_spread([0.0, 0.0, 0.0], &nut_face);
let head = model.couple_spread([0.0, 30.0, 0.0], &head_face);
model.beams.push(Beam {
    foot,
    head,
    section: Section::round(10.0, 30.0, steel),
    preload: Some(20_000.0),
});
```

`Section::round` gives axial, bending, shear and torsional stiffness of a round bar; fill `Section` yourself for
any other section. A beam with a preload is tightened in a preload step before the load steps: the preload pulls
its two reference points together while the beam is free along its axis, and the contact settles. In the load
steps the beam acts whole and keeps its preload in the tightened state, so a working load changes its axial force
by the share the stiffnesses give it.

## Load steps

A `Step` holds the loads of one step in addition to the model loads. The loads of a step are its whole loads, not
an increment:

```rust
use fem_contact::{analyse, Dof, Options, Step};

let at = |component| Dof::Reference { coupling: top, component };
let steps = [
    Step::new().with(at(1), -10_000.0),                         // press
    Step::new().with(at(1), -10_000.0).with(at(0), 3_000.0),    // press and shear
    Step::new().with(at(1), -10_000.0),                         // shear removed
];
let analysis = analyse(&model, &steps, &Options::default())?;
```

The contact state and the slip pass from step to step: a pair that slid in the second step keeps its slip in the
third and sticks from there.

`Options` sets:

- `friction`: `Friction::Coulomb` (the coefficients of the pairs) or `Friction::Sticking` (all closed pairs
  stick),
- `fallback`: whether a sliding state that does not settle in 40 rounds is computed again with sticking pairs
  (`analysis.sliding` is then `Sliding::Unsettled`), or ends with `Error::Contact`,
- `limits`: largest number of unknowns and matrix entries, the residual accepted and the time allowed,
- `stop`: a `Stop` handle. Call `stop.stop()` from another thread to end the calculation; `stop.progress()` tells
  the stage and the contact round.

## Reading the results

`analysis.preload` holds the preload step when there is one, `analysis.steps` the load steps in their order. A
`StepResult` gives:

- `moves`: the displacement of every node; `references`: the six motions of every reference point,
- `reactions`: the reaction at every support, in the order of `model.supports`,
- `pairs`: per pair the `state` (`Open`, `Stick`, `Slip`), the `pressure`, the `shear` along the two tangents and
  the `gap` in the pair frame. `PairResult::force()` turns them into the force on the upper body;
  `StepResult::contact_force()` sums it over a list of pairs,
- `beams`: the end forces of every beam in its frame. Places 0 to 5 belong to the foot, 6 to 11 to the head, each
  three forces then three moments; place 7 is the axial force, positive in tension,
- `rounds` and `undecided`: contact rounds of the step, and pairs at the edge of the contact zone that kept
  changing and were left open.

Section forces inside a body come from a free body: take the elements on one side of a cut and the nodes of the
cut, and `section_forces(&model, &step.moves, &elements, &cut, point)` returns the force and the moment about
`point` that the rest of the body exerts on them. `element_forces()` gives the node forces of a single element.

Pressures of single pairs alternate between corner and mid-side nodes of the quadratic faces. Sum forces over the
interface, or average the pressure over a face, before you compare it with a nominal value.

## Errors

Every refusal is an `Error` with a stable `name()`:

| Error | Meaning |
| --- | --- |
| `Model` | a missing index, a value that is not finite, a node in two rigid couplings, a support at a coupled node, a pair or beam on a moved support, or beams and pairs passed to `solve()` |
| `Material` | a modulus that is not positive or a Poisson ratio outside 0 to 0.5 |
| `Inverted` | an element without positive volume |
| `SystemLimit` | more unknowns or matrix entries than the limits allow |
| `NotHeld` | the matrix is singular: a part can move freely |
| `Residual` | the solution misses the equations by more than the limit |
| `Contact` | the contact state did not settle within 40 rounds |
| `Stopped`, `Duration` | the caller stopped the calculation, or it ran out of time |

## Running the steps yourself

`analyse` is enough when every step is a set of loads at degrees of freedom. A program with load steps of its own
(a second solve that keeps the contact state of the first, matrices of its own between reference points, forces
that depend on the solution) uses the stages in `fem_contact::kernel` directly; the module documentation lists
them in order. Two hooks keep such a program in charge of the rounds:

- `Contact::settle_with` takes a `Rounds` value. Its `forces` adds forces of the caller before every round, and
  its `judge` sees the result of the round (changes, open pairs, stresses) and decides whether the step goes on.
  `Settled::early` tells that the caller ended the step before the pairs settled.
- `Pair::with_group` numbers the contact face of a pair, so results can be summed per face.

`kernel::set_threads` sets the size of the thread pool before its first use, in place of `FEM_CONTACT_THREADS`.

## CalculiX decks

The module `fem_contact::ccx` reads the CalculiX subset of `fem-solve` (the README lists it) and writes the
result files; the program is a thin layer over it.

```rust
use fem_contact::ccx::{dat, frd, read, run, vtu, ReadOptions};

let text = std::fs::read_to_string("job.inp")?;
let deck = read(&text, &ReadOptions::default())?;      // DeckError names the line
for note in &deck.notes {
    println!("note: {note}");                          // keywords read without effect
}
let outcomes = run(&deck, &fem_contact::Limits::default())?;
std::fs::write("job.frd", frd(&deck, &outcomes))?;
std::fs::write("job.dat", dat(&deck, &outcomes))?;
std::fs::write("job.vtu", vtu(&deck, &outcomes))?;
```

A `Deck` holds the nodes with their numbers from the deck, the C3D10 elements, one material per element and the
steps with their supports, loads and print requests. `run` gives one `Outcome` per step: the step time, the
displacements and the node forces of every node, in the order of `deck.nodes`. A deck can also be read only to
build a `Model` of its own, for example to add contact pairs between parts the deck defines.

`ReadOptions::linear_as_quadratic` turns C3D4 elements into C3D10 with mid-side nodes on the straight edges; the
new nodes are numbered on from the largest node number of the deck.

## Tips

- Check a new model with `Friction::Sticking` first; it settles in few rounds and shows whether supports and loads
  are right.
- A body held only by frictionless contact rests on the small stiffness that sliding pairs keep. Add supports that
  stop its rigid motions in the plane when they carry no load anyway.
- Set `FEM_CONTACT_TRACE=1` to see every round with the number of changing pairs and the friction demand of the
  closed pairs.
