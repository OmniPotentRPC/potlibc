.. SPDX-FileCopyrightText: 2026 Rohit Goswami
.. SPDX-License-Identifier: BSD-3-Clause

Generated adapter design
========================

Inventory and generation
------------------------

``tools/surface_inventory.py`` classifies all 403 deposited Fortran files and
selects 387 surface roots. At Meson configure time, that inventory determines
one custom generation target and one shared plugin per surface.
``tools/surface_facts.py`` adds the charge, the spin and the reference geometry
of each surface. It checks every quote against its file and reads the
coordinates from the deposit, so an entry without its source fails the build.

The generator chooses an adapter from the declared PotLib interface family or
the parsed callable signature. Parameter files are embedded so plugin
instances do not depend on a mutable working directory. The generated plugin
exports a small internal ABI consumed only by ``libpotlibc``; applications use
the stable public ABI in ``potlibc.h``.

Dual propagation
----------------

Each transformed scalar carries its value and one or more slopes. A surface
whose deposited gradient equals the derivative of its energy evaluates in one
pass, and the slope of that gradient along a direction is :math:`H(x)v`. For
every other surface, one pass carries the slopes along the three coordinates of
an atom, and a second copy of the surface with coordinate, direction and mixed
slopes computes :math:`H(x)v`, one component in each pass. Storage is linear in
the coordinate count in both cases.

``data/gradients.json`` records which kind each surface uses and how far its
deposited gradient is from the derivative of the energy.
``tools/audit_gradients.py`` makes that record from two builds, one with
``-Dderivatives=deposited`` and one with ``-Dderivatives=lanes``. Both need
``--buildtype=release``, because a source that reads an unset variable can pass
without optimization. The library also compares each deposited gradient with the
slope of the energy along one generic direction, which the same pass carries, and
falls back to the derivatives of the energy where they differ.

Three-atom surfaces need one more step. Their sources often branch where the
atoms lie on a line, and the mixed lane then lacks the curvature of the skipped
term. ``src/collinear.c`` checks that curvature against the slope of the
analytic gradient and corrects it, so no surface needs its own repair.
``src/aligned.c`` does the same for larger surfaces with three atoms on a line or
four in a plane. See :doc:`accuracy`.

Kinks of bend energies
----------------------

An angle from an inverse cosine has no derivative at 180 degrees. The generator
replaces the inverse cosine of a bend term with ``angle_at_kink``, which also
takes the rest angle and the strength of the term. ``src/kink.c`` decides from
these whether the energy has a kink. If it does, the derivative lanes become NaN,
so every result that depends on them is refused and the energy is not. The host
passes each plugin the address of a flag through ``potlibc_kink_energy_only``.
The flag is set while a caller asks only for the energy, and the lanes are then
zero. ``tilt_at_kink`` does the same for an angle that turns at 90 degrees, where
a bond lies in a plane. Without a kink there it keeps the lanes, because the
square of the angle still has a curvature.

Third-order jets on CBE
-----------------------

The CH5 surface keeps a third generated variant built on ``jet3_mod``: a
forward-mode jet carrying a primal value and three exact derivative lanes
(``d1``..``d3``) along one direction. Elementary operations use the product
rule and increment a module-wide operation counter; integer real powers follow
the same zero-subgradient conventions as the dual path.

``tools/catalog.py::to_jet3`` retypes the ``dual2`` transform under
``j``-prefixed names and lifts literals to jet constants so constants participate
in the same arithmetic tally as dynamic values. The CBE adapter exports
``potlib_plugin_gradient_jet``. During handle creation, ``create_handle()``
resolves that symbol into the stored function pointer and, when it is present,
sets :c:macro:`POTLIBC_CAP_GRADIENT_JET`; :c:func:`potlibc_gradient_jet` calls
the stored pointer. No other catalog surface links ``jet3_mod``. The jet kernel
and the standalone CBE surface are compiled at ``-O3`` with
``-ffp-contract=off`` and checked bit-for-bit against committed references,
including the reported operation count and scale. The references are those of the
standalone kernel times the factor 1 + 2.06e-6, with which the adapter corrects the
rounded unit of the deposited gradient. Contraction is disabled so
the compiler does not form fused multiply-add instructions on FMA targets,
preserving bitwise reproducibility against the reference rounding.

Diabatic states
---------------

A plugin whose source gives a diabatic matrix exports
``potlib_plugin_diabatic_state_count`` and ``potlib_plugin_diabatic_states``.
``create_handle()`` resolves both or neither, sets
:c:macro:`POTLIBC_CAP_DIABATIC_STATES` when they are present, and refuses a
plugin with only one of them or with fewer than two states. The plugin runs
``potlibc_generated_diabats`` once for each three coordinates, as the energy
does for forces, so :c:func:`potlibc_evaluate_diabatic_states` returns the
elements and their gradients without an eigenvalue, and they keep their
gradients where states meet.

State isolation
---------------

On handle creation, ``libpotlibc`` copies the selected plugin into an
anonymous file and loads that unique image. Initialization runs once.
Generated adapters other than CBE (``ch52008``) then snapshot writable ELF
segments, and each pass restores that snapshot before invoking transformed
surface code. A pass leaves out the storage of the copy of the surface that
it does not enter, and a segment of 4 MB or more is mapped instead of
copied. CBE keeps the deposited analytic ``pot`` path and does not restore a
snapshot. Its isolation is still the private plugin image.

Five surfaces read their parameter file in the first evaluation instead of
during initialization. Their adapters evaluate once before the snapshot, so a
restored image already holds the parameters.

STOP statements
---------------

gfortran compiles ``STOP``, ``ERROR STOP`` and ``CALL EXIT`` to calls into its
runtime library, which end the process. ``src/plugin_state.c`` defines those
functions inside each plugin, and the plugin binds its calls to them. They jump
back to the public function that called the surface, which returns
:c:enumerator:`POTLIBC_ERROR_SURFACE_STOPPED`. The next call restores the
snapshot, so an interrupted evaluation leaves nothing behind.

The same path reports a geometry at which a deposited energy jumps. The
generator adds a call to ``potlibc_discontinuous`` there, and the public
function returns :c:enumerator:`POTLIBC_ERROR_DISCONTINUOUS`. For a plane of three
atoms in line and for a torsion without a value, the generator adds
``plane_at_line`` and ``no_torsion``, and ``src/kink.c`` decides whether the
energy jumps. Some sources use such a plane or torsion in many terms. There the
generator adds ``normal_at_line``, ``torsion_at_line``, ``no_perpendicular_part``
or ``trisector_at_line``, which give the limit for one way off the line. The
plugin evaluates the source for four ways, or 17 with ``trisector_at_line``, and
compares the results. Where a source takes a torsion as a number, the generator
adds ``torsion_at_half_turn``. At 180 degrees the plugin evaluates the source for
both signs, and compares these too.

``ch5j1`` and ``ch5j2`` pick a hydrogen by its distance from carbon. Where two
are equally far, the adapter evaluates both choices, and ``src/kink.c`` decides
whether their energies jump, their derivatives differ, or both agree.

Shared libraries and COMMON blocks
----------------------------------

Symbolic references are bound within each plugin. Distinct handles therefore
do not share the surface's Fortran ``COMMON`` blocks or ``SAVE`` variables,
while standard runtime libraries remain shared in the base namespace.

Platform boundary
-----------------

The current loader depends on Linux ``memfd_create``, ``/proc/self/fd``, and
the thread-safe glibc ``dlopen``/``dlclose`` implementation. Other platforms
are not supported by this release, even though the public header contains
portable symbol-visibility declarations.
