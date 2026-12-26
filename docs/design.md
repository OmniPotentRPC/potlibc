<!-- SPDX-FileCopyrightText: 2026 Rohit Goswami -->
<!-- SPDX-License-Identifier: BSD-3-Clause -->
# Generated sources and state isolation

`upstream/potlib2023/` retains the PotLib 2023 deposit apart from documented
local numerical corrections. The build compiles the corrected sources through
derived files written into the Meson build directory.
`tools/surface_inventory.py` classifies all 403 deposited Fortran files.
`tools/surface_facts.py` holds the charge, spin and reference geometry of each
surface. It checks each quote against its file and reads coordinates from the
deposit.
`tools/generate_surface.py` writes a generated surface, utility unit, and C ABI
adapter into the Meson build directory for each of the 387 surface roots.

The source transform normalizes legacy fixed-form declarations, repairs
deposited declarations that modern gfortran rejects, embeds parameter files
into per-plugin initialization, and generates the adapter selected by the
declared interface family or callable signature. No full Hessian is generated
or stored.

`tools/evaluation.py` writes one of two kinds of evaluation:

- *Deposited gradient.* The source computes the gradient beside the energy, on a
  type that carries one direction. One pass gives the energy and the forces, and
  the slope of that gradient along the direction is the Hessian product. The pass
  for the forces also carries the slope of the energy along one direction with a
  part along every coordinate. Where the gradient does not give that slope to
  1e-8, or is not finite, for example because it divides by the sine of a
  straight angle, the forces come from the energy, one pass for each coordinate.
- *Lanes.* The plugin holds the surface twice. The first copy carries the slopes
  of the energy along the three coordinates of an atom in one pass, so the forces
  take one pass for each atom. The second copy carries a coordinate, the
  direction and their mixed term, and gives one component of a Hessian product
  in each pass. A suffix on the program units and COMMON blocks of the second
  copy keeps the two apart.

A deposited gradient is used only where it is the derivative of the energy,
which many are not. `tools/audit_gradients.py` compares a build with
`-Dderivatives=deposited`, which returns every finite gradient as the source
computes it, with a build that differentiates each energy. It does so at
ordinary, bound, distant, straight and flat shapes, and compares the forces with
the slope of the energy at 20,000 random shapes. `data/gradients.json` holds the
decision and the largest differences for each surface, and the default build
reads it. Both builds need `--buildtype=release`: a source that reads an unset
variable can pass without optimization and fail with it.

Three families of sources round the unit of their gradient, so it is
off by a constant factor of 2.1e-6, 4e-9 or 1.6e-9. The generator replaces that
unit with the ratio of the energy and length units of the source. CBE retains
the deposited analytic force path, whose unit is rounded by the first of these
factors. Its adapter multiplies the forces, the Hessian-vector products and the
jet by the exact unit over the rounded one.

Eight OH2 sources return the slope of a spline from the call after the one that
computes it, without saving it. The generator adds the missing `SAVE`. Each
handle has the static data of its plugin to itself, so handles on different
threads do not share that slope.

`src/dual2_mod.f90` is the only source of the derivative rules.
`tools/arithmetic.py` derives the types with one and three directions from it.
The generated files contain a copy of the arithmetic, because gfortran inlines it
only within a file, and only with `-fno-semantic-interposition` under `-fPIC`.
Inlining and the smaller type are what make a pass fast.

Many three-atom sources branch where the atoms lie on a line: they skip an angle
term, clip a cosine, or take the square root of zero. The mixed term follows the
branch and loses the curvature of the skipped term. All of these losses lie in
the bend, or in the motion of a middle atom that sits exactly halfway. One check
in `src/collinear.c` therefore covers every three-atom surface: it compares that
curvature with the extrapolated slope of the analytic gradient, corrects it when
it differs, and reports `POTLIBC_ERROR_NO_CURVATURE` when the surface has a kink
at the halfway point. Away from the line the check costs a few comparisons.

Larger surfaces lose curvature in the same way, but in any bend, torsion or
out-of-plane angle, so no short list of motions covers them. `src/aligned.c`
looks for three atoms on a line and four in a plane. At such a shape it compares
the product with the slope of the analytic gradient along one generic direction.
Only a product that fails is replaced, or refused at a kink.

Some deposits give the elements of a diabatic matrix. For the four H3+ surfaces
and the 30 surfaces with two states, `DIABATIC_STATES` in
`tools/surface_facts.py` names the size of the matrix. The plugin then has
`potlibc_generated_diabats`, which fills the matrix with the first and second
derivatives of each element. The energy routine
passes it to `lowest_eigenvalue` in `src/dual2_mod.f90`, which differentiates the
eigenvalue analytically. States within 1e-13 hartree of the lowest one meet it.
The eigenvalue then has a derivative only if all of these states change alike,
as they do where all atoms are far apart. Otherwise the derivative is NaN, and
the call returns `POTLIBC_ERROR_NONFINITE_RESULT`.

16 sources compute the eigenvalues themselves, and `DIAGONALIZING_SOURCES` names
them. Their energy stays that of the source, and `potlibc_generated_diabats` takes
the matrix from the arguments of the source routine. The O3 sources keep it in a
local array, so the generator adds a common block that shares it.

`potlib_plugin_diabatic_states` runs `potlibc_generated_diabats` once for each
three coordinates, as the energy path does for forces, and returns the elements
with their gradients. The host calls it from `potlibc_evaluate_diabatic_states()`.
No eigenvalue is involved, so the elements have gradients where states meet.

A bend term takes its angle from an inverse cosine, which has no derivative at
180 degrees. The generator replaces it with `angle_at_kink`, and `src/kink.c`
decides from the rest angle and the strength of the term whether the energy has
a kink there. At a kink the derivative lanes are NaN, so the call returns
`POTLIBC_ERROR_NONFINITE_RESULT`, unless the caller asks only for the energy.
Where a term needs the plane of three atoms in line, or a torsion about a bond
with an atom on its line, the energy itself jumps. The generator adds
`plane_at_line` or `no_torsion` there, and every call returns
`POTLIBC_ERROR_DISCONTINUOUS`. Where a source uses the plane or torsion in many
terms, the generator adds `normal_at_line`, `torsion_at_line`,
`no_perpendicular_part` or `trisector_at_line` instead. They give the limit for
one way off the line. The adapter evaluates the source for four ways, or 17 with
`trisector_at_line`, and compares the results: energies that differ give that
status, derivatives that differ become NaN, and equal results are the limit.
`torsion_at_half_turn` does the same for the two signs of a torsion of 180 degrees,
where a source takes the torsion as a number. With several such torsions the adapter
evaluates every combination of signs.

The CBE surface adds a third generated variant on third-order jets
(`src/jet3_mod.f90`): a value and its first three derivatives along one
direction, with exact product rules. `tools/catalog.py::to_jet3` retypes the
`dual2` variant under `j`-prefixed names, and wraps every double-precision
literal outside a `PARAMETER` as a jet constant so that a constant operand is
counted like any other jet operation. The adapter exports the optional symbol
`potlib_plugin_gradient_jet`, which `potlibc_gradient_jet()` looks up to set
`POTLIBC_CAP_GRADIENT_JET`. Only `ch52008` carries it, so no other plugin links
the jet module. The jet is compiled with the surface at `-O3` and
`-ffp-contract=off`, and reproduces the standalone CBE kernel bit for bit,
including its operation count. The adapter then corrects the unit of the
gradient. Contraction is off because the compiler default
`-ffp-contract=fast` forms fused multiply-adds on an FMA target, and those
operations do not match the reference rounding.

The dual intrinsics use explicit boundary conventions. `abs(0)` and `sqrt(0)`
select a zero subgradient, constant `exp` tangents remain zero even when the
primal overflows, and integral-valued real powers use the integer rule so
negative bases do not pass through `log` and `x**2.0` keeps its curvature at
zero. A positive non-integral power of zero has zero derivatives: that is exact
above an exponent of two, and below it a derivative diverges, so the rule is the
one for `sqrt(0)`. The square of an absolute value is smooth where
the absolute value is not. The surfaces that need such a square at a flat molecule
call `square_of_shifted_abs` or `mean_size_of_torsions` instead; `FLAT_SHAPES` in
`tools/generate_surface.py` lists them. Mixed scalar/dual `min` and `max`
overloads preserve a constant bound at a clipping tie. Comparisons otherwise
select branches from the primal value; consistency probes avoid
nondifferentiable switching surfaces.

`ch52008` is compiled at `-O3` with `-ffp-contract=off`, so the exact-parity
contract does not depend on whether the toolchain's default `-march` includes
FMA. `phsch3-ia`, `phsch3-s-1-8`,
`phsch3-s-2-0`, `phsch3-ii`, `phsch3-s-2-5`, `phsch3-iii`,
`phsch3-s-2-2`, `phsch3-aprp`, and `ch4t8` are compiled at `-O0`, because
higher optimization faults those legacy implementations even though the
generated adapter is unchanged. `-finit-derived` and `-finit-real=zero`
are applied to `h3dmbe`, `sioh`, and `oh2m3a2001`; to that `phsch3` set
plus `ch3nh2`, `phsh-aprp`, and `ch4t8`; and to every surface id that
starts with `c2h6`. These are per-surface compiler rules, not edits to
the vendor sources.

POTLIB surfaces retain mutable process state in COMMON blocks and variables
with SAVE storage. Every generated plugin is linked with symbolic references
bound to that plugin. `potlibc_create` copies the plugin bytes into a new
anonymous file and loads that file with `dlopen`. The dynamic linker therefore
creates a distinct data image for every handle, while shared dependencies such
as libgfortran and libc remain in the base namespace. Closing a handle unloads
only its private plugin image.

After initialization and metadata selection, every generated adapter other
than CBE (`ch52008`) snapshots its writable ELF data segments. Each pass
restores that snapshot before entering the transformed surface. In a plugin with
two copies of its surface, `src/surface_copies.ld` tells the linker to gather the
static storage of each copy, and a pass leaves out the storage of the copy that
it does not enter. A segment of 4 MB or more is not copied: its snapshot is a
file mapped in its place, and a restore drops the pages that the pass wrote.
`ch4t8` holds 130 MB of work arrays and writes few of them. CBE keeps the
deposited analytic `pot` path and does not restore a snapshot. Its isolation is
still the private plugin image.
The snapshot preserves initialized parameter tables while preventing work
arrays, COMMON blocks, and SAVE variables mutated by one seed from
contaminating another seed. Formatted parameter records are read into the
real lane of dual values and their derivative lanes are initialized
explicitly.

A `STOP` in a deposited source would end the process. Each plugin defines the
gfortran runtime functions that `STOP` and `CALL EXIT` compile to, and they
jump back to the public function that called the surface, which returns
`POTLIBC_ERROR_SURFACE_STOPPED`. The generator adds a call that takes the same
path where a deposited energy jumps, which returns
`POTLIBC_ERROR_DISCONTINUOUS`.

Evaluation takes no global lock, and the design does not consume glibc ELF
namespaces. Creation takes one, because deposited sources read parameters
through Fortran unit numbers that all plugins share. Evaluations touch only
their handle's private image and, except for CBE, its snapshot; no surface
reads a file after its handle exists. The parallel test keeps 128 handles
live across 64 threads and compares eight surfaces bit-for-bit with serial
evaluation. That test is also built and run with ThreadSanitizer when the
compiler accepts `-fsanitize=thread` at compile time and at link time.
