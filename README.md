<!-- SPDX-FileCopyrightText: 2026 Rohit Goswami -->
<!-- SPDX-License-Identifier: BSD-3-Clause -->
# potlibc

potlibc provides a stable C ABI for all 387 surface versions in the PotLib
2023 deposit. Each handle loads a private in-memory
copy of its generated surface plugin, isolating Fortran COMMON and SAVE state
without a global lock or an ELF namespace per handle. Coordinates are Bohr,
energies Hartree, and forces Hartree/Bohr.

The full user guide, generated C API reference, and exhaustive surface catalog
are published at <https://potlibc.rgoswami.me/>. The current
per-handle loader requires Linux.

```sh
meson setup build
meson compile -C build
meson test -C build
meson compile -C build test-tsan
```

`test-tsan` is defined only when the C compiler accepts `-fsanitize=thread`
at compile time and at link time.

The runnable C examples are [`energy.c`](examples/energy.c) and
[`hvp.c`](examples/hvp.c); Meson builds and executes them as part of the test
suite.

Use `potlibc_create()` for fixed-size surfaces or `potlibc_create_sized()` for
variable-body surfaces with an id from [SURFACES.md](SURFACES.md), inspect
capabilities with `potlibc_get_metadata()`, and then call `potlibc_evaluate()`
or `potlibc_hessian_vector_product()`. HVP is generated with forward-dual
directional propagation, never a materialized Hessian, for every surface.
`potlibc_get_atom()` describes one atom. In 21 surfaces some atoms are merged
groups or model atoms instead of elements: their atomic number is 0, and their
kind, label and mass say what they are.
`potlibc_get_electronic_state()` gives the total charge, and the spin
multiplicity of the 53 surfaces whose deposit states it. Four H3+ surfaces have
charge 1. The charge of 22 surfaces with merged groups, model atoms or ionic
force fields is `POTLIBC_UNKNOWN_CHARGE`, and an unknown multiplicity is 0.
`potlibc_get_reference_geometry()` gives a geometry from the deposit for 102
surfaces and says where it comes from: 67 were deposited for the surface itself
and 35, such as the one of CBE (`ch52008`), for another surface of the same
system. For the other 285 it says `POTLIBC_GEOMETRY_NONE`.
CBE (`ch52008`) also reports `POTLIBC_CAP_GRADIENT_JET`, and
`potlibc_gradient_jet()` returns the first three directional derivatives of
its analytic gradient with an operation-count roundoff report. The jet orders
are `H v`, `D^3 V(v, v)` and `D^4 V(v, v, v)`, laid out as
`[order][count][3 * atom_count]`. They come from the deposited analytic
gradient differentiated in forward mode, with no differencing step, and the
report holds the jet operation count and the largest magnitude among the
gradient and the returned orders. Their product with `DBL_EPSILON` is an
operation-count estimate of the roundoff, not a rigorous bound. Other surfaces
return `POTLIBC_ERROR_UNSUPPORTED` for it.
50 surfaces come from a matrix of diabatic energies and couplings.
`potlibc_get_diabatic_state_count()` gives the number of states, and
`potlibc_evaluate_diabatic_states()` gives the energy of each state, the couplings
between them and the gradients of both. 33 surfaces have two states, 14 have
three, and three O3 surfaces have 6 or 14.
The all-surface consistency test uses
`potlibc_energy_directional_derivative()` as the dual oracle for each
analytic force, and a Richardson-extrapolated centered difference of that
derivative as the check on the projected Hessian-vector product. It also
compares the force with a difference of the energy alone. The test
synthesizes its probe geometry and does not use the reference geometry, where
fragments can be too far apart to give a useful derivative.

The vendor tree retains the PotLib 2023 deposit apart from documented local
numerical corrections. `tools/surface_inventory.py` classifies the deposit and
`tools/generate_surface.py` derives family adapters from POTLIB headers and
interface metadata at build time. [SURFACES.md](SURFACES.md) explicitly accounts
for every Fortran source entry. [PROVENANCE.md](PROVENANCE.md) records every
vendor-file hash and correction.
The generated-source transforms and state-isolation design are documented in
[docs/design.md](docs/design.md).

The per-handle loader uses Linux `memfd_create` and `/proc/self/fd`.

See [`CHANGELOG.md`](CHANGELOG.md) for notable changes. To cite potlibc, use
the metadata in [`CITATION.cff`](CITATION.cff), and also cite the PotLib 2023
deposit that it lists under `references`.
