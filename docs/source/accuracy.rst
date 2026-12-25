.. SPDX-FileCopyrightText: 2026 Rohit Goswami
.. SPDX-License-Identifier: BSD-3-Clause

Accuracy and thread safety
==========================

What the HVP computes
---------------------

Generated mixed dual values carry a coordinate seed, a direction seed, and
their mixed term. Forces read the coordinate derivative; HVPs read the mixed
derivative. The implementation therefore computes the derivative of the
analytic gradient in one pass and never forms a finite-difference Hessian.

Branches are selected from primal values. At nonsmooth points, ``abs(0)`` and
``sqrt(0)`` use a zero subgradient, clipping ties preserve a constant bound,
integral real powers use integer arithmetic for negative bases and for a base
of zero, and ``tanh`` of an argument that overflowed is a constant. A positive
non-integral power of zero has zero derivatives. An
HVP at a branch or clipping boundary is the derivative of that selected
convention, not a claim that a classical Hessian exists there.

Measured checks
---------------

The release test suite reports:

.. code-block:: text

   CBE energy=0x1.885b2451b0c6p-6 energy_abs_error=0x0p+0 force_max_abs_error=0x0p+0 hvp_max_abs_error=0x0p+0
   threading: 128 concurrent handles across 64 threads and 8 surfaces, bit-identical energy and forces

The CBE regression compares one energy, all 18 force components, and all 18
HVP components bit-for-bit with committed hexadecimal references. Its maximum
absolute error is exactly zero for each quantity.

The complete Meson run passed 415 of 415 tests. This includes 387 of 387
per-surface dual consistency cases. For every catalog surface, that test:

#. compares the dual directional energy derivative with
   ``-dot(force, direction)``;
#. compares the same derivative with a Richardson-extrapolated centered
   difference of the energy, which the dual derivatives do not enter;
#. compares a projected analytic HVP with a Richardson-extrapolated centered
   difference of dual directional derivatives; and
#. scales the acceptance bound from double-precision roundoff, measured
   truncation, coordinate dimension, and displaced derivative magnitudes.

The finite-difference probe is an independent check, not the production HVP
algorithm. The adaptive bound is preferable to one global decimal tolerance
because the catalog spans dimensions and energy scales that differ by orders
of magnitude.

These checks compare a surface with its own derivatives, so an adapter that
computes nothing or misses a parameter would pass them. Three more tests look at
the energy itself. One evaluates every catalog surface at several geometries and
fails when the energy is zero or never changes. One compares 13 surfaces that
set parameters at start-up with energies of the original Fortran. The third compares
repaired surfaces with other references from outside their adapter: the output
files that the deposit ships for its nickel surfaces, the POTLIB 2001 edition of
the same surface, and the published barrier of H + C2H6.

Two tests look for faults that depend on the geometry or on the calling program.
One requires the forces to go over smoothly where a torsion is 0, 90 or 180
degrees, as in planar and staggered molecules. The other fills the free memory
with two different patterns before each call and requires every catalog surface
to return the same bits.

Results that differ from the deposited code
-------------------------------------------

``PROVENANCE.md`` lists the lines of the deposit that potlibc corrects. For
``ch5jg2008`` the correction changes the energies and forces of nearly every
geometry.

The Jordan-Gilbert surface depends on the handedness of the hydrogens of
methane. A correction of 2011 to the deposit tests it and swaps two hydrogens
when needed. The test takes hydrogens 3, 4 and 5, which is right for
``ch5jg2.f`` and ``ch5jg2001.f``, where carbon is atom 2. In ``ch5jg2008.f``
carbon is atom 1 and the matching hydrogens are 2, 3 and 4, so the deposited
test gives the opposite hand. At the H + CH4 saddle point that the header of
``ch5jg2008.f`` lists, the deposited code gives an energy that is 2.32 kcal/mol
too high and a force of 9e-3 hartree/bohr.

potlibc tests hydrogens 2, 3 and 4. The largest force at that saddle point is
then 9e-6 hartree/bohr, and ``ch5jg2008`` agrees with ``ch5jg2001``.
``ch5jg2008x`` is the older edition without a reorder, where the caller has to
put the hydrogens in the right order.

Concurrency contract
--------------------

Legacy surfaces retain mutable Fortran ``COMMON`` and ``SAVE`` state.
``potlibc`` gives each handle a separately loaded plugin image. Adapters
other than CBE (``ch52008``) restore that image's initialized writable-data
snapshot before each seed evaluation. CBE does not restore a snapshot.
No global evaluation lock is used.
Creation takes a process-wide lock, because the deposited sources read their
parameters through Fortran unit numbers that all plugins share. No surface
reads a file after its handle exists.

The parallel regression holds 128 handles live across 64 threads for eight
surfaces and requires energy and every force bit to match serial
evaluation. The same case is available under ThreadSanitizer through the
``test-tsan`` target when the compiler accepts ``-fsanitize=thread`` at
compile time and at link time.

The supported contract is concurrent calls on distinct handles. Calls on one
handle must be externally serialized.
