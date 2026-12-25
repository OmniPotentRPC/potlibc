.. SPDX-FileCopyrightText: 2026 Rohit Goswami
.. SPDX-License-Identifier: BSD-3-Clause

Accuracy and thread safety
==========================

What the HVP computes
---------------------

Generated mixed dual values carry a coordinate seed, a direction seed, and
their mixed term. Forces read the coordinate derivative; HVPs read the mixed
derivative. The implementation therefore computes the derivative of the
analytic gradient in one pass. It never forms a finite-difference Hessian.

Branches are selected from primal values. At nonsmooth points, ``abs(0)`` and
``sqrt(0)`` use a zero subgradient, clipping ties preserve a constant bound,
integral real powers use integer arithmetic for negative bases and for a base
of zero, and ``tanh`` of an argument that overflowed is a constant. A positive
non-integral power of zero has zero derivatives.
Energies and forces keep the value of the branch that the source selects.

That is not enough for a second derivative. A source may skip a term where the
term and its slope are zero, for example the angle term of a collinear
molecule, or take ``sqrt(0)`` there. The energy and the forces are right, but
the mixed derivative of the selected branch lacks the curvature of that term.

Three atoms on a line
---------------------

Many sources of three-atom surfaces have such a branch where the atoms lie on
a line. For these surfaces, :c:func:`potlibc_hessian_vector_product` checks the
curvature of the bend at each geometry that lies on a line or close to one. If
the middle atom is halfway between the others, it also checks the curvature of
the motion of that atom along the line. No other motion can be affected.

The check takes the slope of the analytic gradient between nearby shapes and
extrapolates it to a step of zero.

- If the mixed derivative agrees with the slope at steps of about 0.001 bohr,
  the product is returned unchanged.
- If it does not agree, that one curvature is replaced by the extrapolated
  slope. The product then equals the differences of the forces.
- If the middle atom is exactly halfway and the slope depends on the direction
  of approach, the surface has a kink. The call returns
  :c:enumerator:`POTLIBC_ERROR_NO_CURVATURE`, and no product. This happens with
  the first atom in the middle for ``fh2n2`` to ``fh2n5`` and their variants,
  ``fh25av``, the ``brh2sec`` and ``brh2so`` surfaces, ``oh2m3a`` and
  ``oh2m3n``. Their sources use an angle that has no value there.

A few sources leave out the term for very small bends too, not only on the line.
For ``clh2dima`` this range ends about 0.0001 bohr from the line, and the product
describes the surface around it. For ``brh2dim3c`` and ``clh2dim3c`` with the
halogen in the middle it is wider than 0.001 bohr, and the product describes the
surface inside it. Differences of the forces depend on whether their step leaves
the range.

A product on a line takes two to three times as long as elsewhere, and five to
seven times with the middle atom exactly halfway. Other shapes cost the same as
without the check.

Outside these geometries, an HVP at a branch or clipping boundary is the
derivative of the branch that the source selects. It is not a claim that a
classical Hessian exists there. This includes surfaces with more than three
atoms.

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
#. compares a projected analytic HVP with a Richardson-extrapolated centered
   difference of dual directional derivatives; and
#. scales the acceptance bound from double-precision roundoff, measured
   truncation, coordinate dimension, and displaced derivative magnitudes.

The finite-difference probe is an independent check, not the production HVP
algorithm. The production code only extrapolates gradients for three atoms on a
line, as described above. The adaptive bound is preferable to one global decimal
tolerance because the catalog spans dimensions and energy scales that differ by
orders of magnitude.

The consistency cases do not reach a line by chance. A separate test puts each
atom of every three-atom surface in the middle, on the line and just off it, and
compares the products with differences of the forces.

These checks compare a surface with its own derivatives, so an adapter that
computes nothing or misses a parameter would pass them. Three more tests look at
the energy itself. One evaluates every catalog surface at several geometries and
fails when the energy is zero or never changes. One compares ten surfaces that
read a parameter file with energies of the original Fortran. The third compares
repaired surfaces with other references from outside their adapter: the output
files that the deposit ships for its nickel surfaces, the POTLIB 2001 edition of
the same surface, and the published barrier of H + C2H6.

Two tests look for faults that depend on the geometry or on the calling program.
One requires the forces to go over smoothly where a torsion is 0, 90 or 180
degrees, as in planar and staggered molecules. The other fills the free memory
with two different patterns before each call and requires every catalog surface
to return the same bits.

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
