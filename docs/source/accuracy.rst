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
  ``fh25av``, the ``brh2sec`` and ``brh2so`` surfaces and ``oh2m3n``.
  Their sources use an angle that has no value there.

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

The complete Meson run passed 418 of 418 tests. This includes 387 of 387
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

Another test covers ``nich4``: the error where its energy jumps, and the
energies of the original Fortran on both sides and with hydrogen in the metal.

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

``ch5j1`` and ``ch5j2`` differ from the deposit where the mean distance of the
four methane hydrogens, atoms 2, 3, 4 and 6, from carbon is between 3.019 and
3.119 bohr. The angle of methane goes over to 90 degrees there. The deposit
computes the coefficients of that switch from ``F``, and sets ``F`` to ``PI/2``
three lines later. Its energy in this band depends on what was in memory.
Compiled with gfortran, it is 0.27 hartree too high at 3.04 bohr. potlibc sets
``F`` first. The switch then meets the pieces on both sides, and the forces
agree with the slope of the energy.

These two surfaces also differ from the deposit for some orders of the
hydrogens. The surface treats the hydrogen farthest from carbon as the incoming
one, and trades its distances with those of atom 6. The deposit leaves the
coordinates of the out-of-plane term untraded. That term also expects one
handedness of atoms 2, 3 and 4, and nothing tests it. With the incoming hydrogen
as atom 1, the energy of the reactants is 5.9 kcal/mol too high. At the H + CH4
saddle point, the wrong hand is 0.93 kcal/mol too high. potlibc trades the
coordinates too, and swaps atoms 2 and 3 for the wrong hand. It takes the hand
from carbon, as the later surface ``ch5jg2001`` of the authors does. The energy
stays the same for the order that the deposit expects, as long as carbon does
not pass through the plane of atoms 2, 3 and 4.

Two jumps remain in ``ch5j1`` and ``ch5j2``:

* Where carbon passes through the plane of atoms 2, 3 and 4, the energy is
  continuous and the force on carbon jumps. The jump is up to 0.012 hartree/bohr
  while atom 1 is 3.5 to 5 bohr from carbon. Past the plane the energy is lower
  than in the deposited code. With H2 above CH3 and carbon 0.3 bohr past the
  plane, the difference is up to 2.4 kcal/mol, and with 0.6 bohr up to 6.
* Where atoms 1 and 6 are equally far from carbon, the surface changes which of
  them is the incoming hydrogen, and the energy jumps. The largest jumps found
  are 12 kcal/mol at 2.8 to 3.5 bohr, 9 at 3.5 to 5 bohr and 0.3 at 5 to 8 bohr.
  The deposited code has jumps of about the same size.

``ch5jg2``, ``ch5jg2001`` and ``ch5jg2008`` test the handedness in the deposit,
and their energy itself jumps where carbon passes through the plane of the three
hydrogens. The jump is 0.6 kcal/mol with H2 above CH3, 2.6 to 3 bohr from
carbon, and up to 3 kcal/mol for other places of the two hydrogens.

``ch4o98`` and ``ch4o95-2001`` have the same energy for every order of the
methane hydrogens. Their out-of-plane bend needs three hydrogens in a
right-handed order. The deposit swaps two of them by a fixed rule, which is
right for only half of the 24 orders. Near the saddle point of CH4 + O the other
half gives an energy that is 3.57 kcal/mol higher. The authors added a test of
the handedness to ``ch4o98-2001`` in 1999, and potlibc uses that test. A
right-handed order keeps its energy as long as carbon does not pass through the
plane of three hydrogens.

The hand changes when carbon passes through that plane, and the force on carbon
jumps there. The jump is up to 0.02 hartree/bohr while the fourth hydrogen is 3
to 5 bohr from the plane, and below 0.001 from 6 bohr on. The energy is
continuous, and ``ch4o98-2001`` has the same jump. With carbon 0.3 bohr past the
plane the energy is up to 4 kcal/mol lower than in the deposited code.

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
