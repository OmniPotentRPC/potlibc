.. SPDX-FileCopyrightText: 2026 Rohit Goswami
.. SPDX-License-Identifier: BSD-3-Clause

Accuracy and thread safety
==========================

What the HVP computes
---------------------

An HVP is the derivative of the analytic gradient along the direction, carried
through the source in forward mode. It never forms a finite-difference Hessian.
Where the deposited gradient of a surface is the derivative of its energy, that
gradient is differentiated in one pass. For the other surfaces, mixed dual values
carry a coordinate, the direction and their mixed term through the energy, and
each pass gives one component of the product. ``data/gradients.json`` records the
choice for each surface and the shapes that it rests on.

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

``clh2dima`` leaves out the term for very small bends too, not only on the line.
This range ends about 0.0001 bohr from the line, and the product describes the
surface around it. The deposits of ``brh2dim3c``, ``brh2dim3c2001`` and
``clh2dim3c`` have a wider range of this kind, which potlibc removes. See
`Results that differ from the deposited code`_.

A product on a line takes two to three times as long as elsewhere, and five to
seven times with the middle atom exactly halfway. Other shapes cost the same as
without the check.

Aligned atoms on larger surfaces
--------------------------------

Sources with more than three atoms have the same branches, for a bend of three
atoms and for a torsion or an out-of-plane bend of four. The product is therefore
checked where three atoms lie within 1e-4 of a line, or four atoms within 1e-7 of
a plane. Both limits are shares of the longest distance between these atoms.
Staggered ethane is such a shape, because each H-C-C-H lies in a plane.

The check compares the product with the slope of the forces along one direction
that moves every atom.

- If they agree, the product is returned unchanged. This is the usual case.
- If they do not agree, the slope of the forces is extrapolated to a step of zero
  and replaces the product.
- If the forces at the shape are far from those beside it, down to 1e-6 of its
  size away, no product is right. Some sources divide by a rounding error where
  three atoms are on a line. The call returns
  :c:enumerator:`POTLIBC_ERROR_NO_CURVATURE`.
- If the slopes of the two sides differ, or grow as the step falls, the surface
  has a kink. The call returns :c:enumerator:`POTLIBC_ERROR_NO_CURVATURE`. A mean
  of both sides is never returned.

A kink can pass the check if it is small against the change of the forces over the
steps of the check, as at the fully flat molecule of ``phsh-aprp`` (see below).

A product at such a shape usually takes 1.3 to 2 times as long as elsewhere, and
10 to 25 times for ``ch52008``, whose product is fast. A refused one takes 4 to
30 times as long, and a replaced one up to 60 times. Other shapes cost the same
as without the check.

Bend angles of 180 degrees
--------------------------

Many surfaces of methane and similar molecules have an energy such as
``k*(angle - rest)**2`` for each bend. Its slope is not zero at 180 degrees,
where the angle turns around. The energy has a kink there, the forces of the two
sides point in opposite directions, and no force exists. The kinks are 0.2 to
0.4 hartree/rad where the bonds are short, and 2.4 for ``nich4``.

At such a shape a call that asks for a force, a directional derivative, a
product or a jet returns :c:enumerator:`POTLIBC_ERROR_NONFINITE_RESULT`. A call
of :c:func:`potlibc_evaluate` without forces returns the energy. This covers 51
surfaces: ``ch4*`` and ``ch5*`` with such a bend, ``c2h6*``, ``c2h7``,
``c2h7pot5``, ``clnh3-2012``, ``geh4oh-2014``, ``geh5*``, ``nh3*``, ``nh4*``,
``sih4cl``, ``sih5*`` and ``nich4``.

Rounding can leave the cosine of three atoms in line up to three units in the
last place from 1, so the refused shapes are those within four units. That is
an angle of 4e-8 rad. A path that passes closer to a kink than that is rare, and
forces and products next to it are available.

The angles are H-X-H for all of these surfaces, and O-H-H, H-O-H, H-H-X or H-C-C
where the surface has a bend for them. ``c2h7`` and ``c2h7pot5`` also take the
size of the tilt between a C-H or C-C bond and the normal of a plane through
three neighbours of the carbon. That has a kink at 90 degrees, where the carbon
lies in the plane, for example with H-H-C in line. The refused shapes there are
those within 1.4e-14 rad.

Most of these surfaces take the tilt of a bond from the plane of three hydrogens,
and test on which side of it the central atom is. They have the same kink where
that atom lies exactly in the plane, as in a flat CH3 near another molecule:
``ch4*``, ``ch5j1``, ``ch5j2``, ``ch5jg2``, ``ch5jg2001``, ``ch5jg2008``,
``ch5jj*``, ``ch52008``, ``geh4oh-2014``, ``geh5*``, ``nh4``, ``nh42001``,
``sih4cl`` and ``sih5*``. The force on the central atom jumps there, by up to 0.03
hartree/bohr for carbon, 0.08 for silicon and germanium, and 0.2 for nitrogen.

A free flat CH3 can have the kink too. The rest angle of the tilt goes to 90
degrees only when the other atoms are far away and the three bonds have their
rest length. Away from that length the jump in a free CH3 is up to 0.002
hartree/bohr. Where the slope of the energy is less than 1e-10 hartree/rad, the
forces and products are returned. The other surfaces have no such test, or a rest
angle of 90 degrees in the plane, and are smooth there.

A bend that has no strength at the shape, because an atom is far away or a
switch is zero, makes no kink, and nothing is refused. Neither is a straight
H-C-N in ``ch4cn-2016`` and ``nh3cn``, where 180 degrees is the rest angle and
the energy is smooth.

``nich4`` has the same kink in another angle, which is taken between a bond of
carbon and the plane of three points. One of these is a surface point at z = 0
straight below or above carbon. With two hydrogens at z = 0 the bond to it can be
normal to the plane. ``nich4`` maps the distances to the surface point, so the
cosine of an angle there can also lie beyond 1. The source holds the angle at 0
or 180 degrees in that whole region. The energy is smooth there, and the forces
are returned.

Energies that jump
------------------

The out-of-plane bend of methane takes its angles from the normal of the plane
of three hydrogens. With these three exactly in line there is no such plane. The
energy has another limit from each side, and no value is right. The limits were
up to 0.3 hartree apart at the shapes that were checked. In the deposited code
rounding decides which one comes out. Every call returns
:c:enumerator:`POTLIBC_ERROR_DISCONTINUOUS` there, also a call for the energy
alone. This holds for ``ch4*``, ``ch5*``, ``geh4oh-2014``, ``geh5*``, ``nh4``,
``nh42001``, ``nich4``, ``sih4cl`` and ``sih5*``. ``ch4*`` and ``ch5*`` stand for
the surfaces that also have the kinks above. For ``nich4``, the surface point below
or above carbon can take the place of a hydrogen.

``c2h7`` and ``c2h7pot5`` use the torsion about the C-C bond. It has no value
with a hydrogen exactly in line with both carbons, so they return the same error
there. They also have the out-of-plane bend, for the methyl group of atoms 5 to 8.
Its third hydrogen is a point on the C-C bond, at 72 % of the way from atom 5 to
atom 1. The energy jumps by up to 0.2 hartree where two hydrogens of the group are
exactly in line with that point.

``c2h6cl-rev2019``, ``c2h6f-rev2019``, ``c2h6h-rev2019``, ``c2h6o-v2020``,
``c2h6oh-v2020``, ``ch3nh2``, ``h2o2``, ``phoh-aprp``, ``phsh-aprp`` and the
``phsch3`` surfaces also use a torsion or a normal that is missing where atoms are
exactly in line. ``nh3code1`` and ``nh3code2`` use the axis that has the same angle
to the three N-H bonds. There is no single one where two hydrogens are in line with
nitrogen, on the same side of it. For these surfaces, potlibc compares the limits
from four sides, and from 17 for ``nh3code1`` and ``nh3code2``. With one atom about
14 bohr away, the energy of these two can differ in a few degrees around the line
only. Of 1280 random straight shapes, one jump was still missed, by 1e-10 hartree.
The rules are:

- Where the energies differ by more than 1e-11 hartree, every call returns
  :c:enumerator:`POTLIBC_ERROR_DISCONTINUOUS`. The limits were up to 0.3 hartree
  apart at the shapes that were checked.
- Where only the derivatives differ, the energy is returned. The same holds where
  a bend angle of 180 degrees has no derivative. A call for a force returns
  :c:enumerator:`POTLIBC_ERROR_NONFINITE_RESULT`.
- Where all agree, the energy and the forces are returned. This is the case where
  the term of the torsion has no strength, for example.

``phoh-aprp``, ``phsh-aprp`` and the ``phsch3`` surfaces have one more jump, which
needs no atoms in line. The coupling of their electronic states takes the six
torsions of the carbon ring as numbers. Where one is 180 degrees, it is also -180
degrees, and the energy differs by up to 6e-3 hartree at strongly bent rings. For
``phoh-aprp`` it was up to 2e-2 hartree with a stretched O-H bond. Four neighboring
carbons then lie in one plane, with the outer two on opposite sides of the middle
bond. potlibc compares the energies for each choice of the signs and applies the
same rules as above. The torsions of an ordinary ring are near zero, and a flat
molecule keeps its energy and forces.

``nah25f``, ``nah25f2001``, ``nah25g`` and ``nah25g2001`` use the angle between the
H-H bond and the line from its center to sodium. With sodium at that center there
is no such line, and the limits of the energy are up to 0.2 hartree apart. Every
call returns the same error within 1e-7 times the H-H distance of the center. The
source knows the distance from the center only to that precision.

On the other surfaces, the refused shapes are those within 1.4e-14 rad, which is
the rounding of the coordinates. Next to them the energy and the forces are returned, but the energy
changes fast. The forces can be 4e5 hartree/bohr at 1e-6 bohr from the line, and
5e3 at 1e-4 bohr. Two cases have an energy:

- With the central atom on the same line, all normals of the line are
  perpendicular to its bonds. The energy has a limit and is returned. A force
  does not exist, and a call for it returns
  :c:enumerator:`POTLIBC_ERROR_NONFINITE_RESULT`.
- Where the term is below 1e-14 hartree, for example with one of the hydrogens
  far away, the energy and the forces are returned.

Equally near atoms in c2h6f-rev2019
-----------------------------------

The C-H-F bend of ``c2h6f-rev2019`` uses only the carbon and the hydrogen that
are nearest to fluorine. Where two are equally near, the bend changes from one
to the other, and the source has no value of its own.

.. list-table::
   :header-rows: 1

   * - Fluorine is equally far from
     - What jumps
     - Result
   * - both carbons
     - the energy, by up to 2.5 kcal/mol
     - :c:enumerator:`POTLIBC_ERROR_DISCONTINUOUS`
   * - its two nearest hydrogens, with different C-H-F bends
     - the energy, by up to 0.3 kcal/mol with a C-H bond up to 0.4 bohr longer
     - :c:enumerator:`POTLIBC_ERROR_DISCONTINUOUS`
   * - its two nearest hydrogens, with the same C-H-F bend
     - the force
     - :c:enumerator:`POTLIBC_ERROR_NONFINITE_RESULT`, and the energy without
       forces

The jumps are for shapes less than 60 kcal/mol above C2H6 + F. Distances count as
equal within 64 units in the last place. Next to these shapes the energy and the
force are those of the deposit, so the total energy of a trajectory that crosses
one changes by the size of the jump. Nothing is refused where fluorine is too far
away for the bend to act.

Other branches
--------------

Outside these geometries, an HVP at a branch or clipping boundary is the
derivative of the branch that the source selects. It is not a claim that a
classical Hessian exists there.

Flat molecules
--------------

The ``phsch3`` surfaces and ``phsh-aprp`` have the square of the distance of a
ring atom or substituent from the plane of its neighbours. Their sources take the
distance from an absolute value, which has no derivative at a flat shape,
although the square has one. potlibc computes the square directly, so that the
Hessian-vector product keeps its curvature.

``phsh-aprp`` has rest distances of up to 5e-5 angstrom instead of zero, so its
forces jump slightly at a flat ring. At the fully flat molecule, the second
derivative between the turn of the S-H bond and the folding of the ring does not
exist. That element of the product, about 5e-4 hartree/bohr**2, has no meaning.

Ground state of a diabatic matrix
---------------------------------

The deposited files of ``h3pluskbnn``, ``h3pluskbnnd``, ``h3plusuno`` and
``h3plusunod`` give the elements of a 3x3 diabatic matrix. potlibc returns the
lowest eigenvalue of that matrix, with analytic first and second derivatives.
This is the ground state, and exchanging two hydrogens does not change it.

30 surfaces have a 2x2 matrix: those of LiFH, NaFH and NaH2, ``mch-*``,
``mxh-*``, ``yrh-der``, ``brh2so``, ``brh2so2001`` and ``brh2secd``. potlibc
returns the lowest eigenvalue here too. The first element U11 describes the
reactants. At the products of the LiFH, NaFH and NaH2 surfaces it lies 0.08 to
0.23 hartree above the ground state. The matrix of the BrH2 surfaces holds the
spin-orbit coupling. The files of ``lifhd``, ``nah26-der`` and the ``nah2-7``
surfaces also give the ground state, and it agrees with potlibc.

16 more surfaces come from such a matrix: ``ch3nh2``, ``nh3code1``, ``nh3code2``,
``phoh-aprp``, ``phsh-aprp``, the ``phsch3-*`` surfaces, ``o3-6-5ap-2023``,
``o3-14-3ap-2022`` and ``o3-14-3ap-2023``. Their sources compute the eigenvalues
themselves.
:c:func:`potlibc_evaluate_diabatic_states` returns the elements of all these
matrices with their gradients. They agree with the deposited files to 1e-9
hartree, except for ``phsh-aprp`` and the ``phsch3-*`` surfaces. There the
energies of the states differ by up to 4e-8 hartree, because the files round the
force-field constants to single precision and potlibc reads them in double
precision. The O3 files hold the matrix in eV, and potlibc converts it with the
factor that they use for their energies.

Where the two lowest states meet, the energy has a kink and no gradient, and
every call that needs the energy returns
:c:enumerator:`POTLIBC_ERROR_NONFINITE_RESULT`. The diabatic energies and the
couplings have gradients there. The KBNN surfaces have such a kink at
equilateral shapes with a side below 0.676 bohr. The NaH2 surfaces have one at
some shapes with both hydrogens at the same distance from Na, and the ``mch-*``
surfaces along a line of bent shapes. States within 1e-13 hartree count as equal,
so a crossing with a smaller coupling gives the same status.
Next to it the forces are right, and the curvature grows as the inverse of the
distance from the kink.

Measured checks
---------------

The release test suite reports:

.. code-block:: text

   CBE energy=0x1.885b2451b0c6p-6 energy_abs_error=0x0p+0 force_max_abs_error=0x0p+0 hvp_max_abs_error=0x0p+0
   threading: 128 concurrent handles across 64 threads and 8 surfaces, bit-identical energy and forces

The CBE regression compares one energy, all 18 force components, and all 18
HVP components bit-for-bit with committed hexadecimal references. Its maximum
absolute error is exactly zero for each quantity. The references are the values of
the deposited kernel. Those of the forces and products are multiplied by
1 + 2.06e-6, because the source rounds the unit of its gradient to 0.0201723, where
its energy and length units give 0.0201723416.

The complete Meson run passed 436 of 436 tests. This includes 387 of 387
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
algorithm. The production code only extrapolates gradients for atoms on a line or
in a plane, as described above. The adaptive bound is preferable to one global decimal
tolerance because the catalog spans dimensions and energy scales that differ by
orders of magnitude.

The consistency cases do not reach a line by chance. A separate test puts each
atom of every three-atom surface in the middle, on the line and just off it, and
compares the products with differences of the forces. Another puts three atoms of
every larger surface on a line and four in a plane. It requires the product to
equal the slope of the forces, or an error where the slopes of both sides differ.

These checks compare a surface with its own derivatives, so an adapter that
computes nothing or misses a parameter would pass them. One test compares every
catalog surface with the original Fortran, compiled outside potlibc, at two to
four geometries: bent shapes, separated fragments and, for three atoms, one long
distance. The energies agree to a relative 1e-6, and the force along one
direction agrees with a difference of the energy. ``h3bkmp3`` needs 1e-5, because
its source writes constants in single precision. The test lists the deposits that
had to be corrected first. Where the deposit gives a diabatic matrix, its lowest
eigenvalue is the reference.

Three more tests look at the energy itself. One evaluates every catalog surface
at several geometries and fails when the energy is zero or never changes. One
compares 13 surfaces that set parameters at start-up with energies of the original
Fortran. The third compares repaired surfaces with other references from outside
their adapter: the output files that the deposit ships for its nickel surfaces,
the POTLIB 2001 edition of the same surface, and the published barrier of
H + C2H6.

Three tests look for faults that depend on the geometry or on the calling program.
One requires the forces to go over smoothly where a torsion is 0, 90 or 180
degrees, as in planar and staggered molecules. One turns shapes with three atoms
in line and requires the same energy each time, or the status of a jump each time
where the formula has no limit. The third fills the free memory
with two different patterns before each call and requires every catalog surface
to return the same bits.

A further test puts pairs of hydrogens in line with the atom between them on the
51 surfaces with a kink there, and does the same for the other angles on 10 of
them. It also puts the central atom in the plane of three hydrogens on 35
surfaces. It requires the energy at the kink, no derivative there, and all
derivatives next to it. On six surfaces it requires the right product for a flat
group without a kink.

The same is done for three hydrogens in line, and for the shapes of C2H7 above.
The test compares the energies on different sides of each shape. It requires
:c:enumerator:`POTLIBC_ERROR_DISCONTINUOUS` where they differ and an energy where
they agree.

The test of ``soc-fh2o-nn`` requires the error where its energy jumps, and the
energies of the original Fortran next to it and where F is equally far from both
hydrogens of a symmetric water molecule.

One more test turns one or two torsions of the ring of phenol, thiophenol and
thioanisole to 180 degrees on ten surfaces. It requires the error in each
orientation, and an energy and forces for the flat molecules.

Another test covers ``nich4``: the error where its energy jumps, and the
energies of the original Fortran on both sides and with hydrogen in the metal.
It also moves CH4 from 21 to 15 bohr above the nickel and looks for steps. The
comparison with the output files of the deposit takes all 24 orders of the
hydrogens at the along-surface saddle point, and two orders elsewhere.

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
  while atom 1 is 3.5 to 5 bohr from carbon. With carbon exactly in the plane
  no force exists, and a call that asks for one returns
  :c:enumerator:`POTLIBC_ERROR_NONFINITE_RESULT`. Past the plane the energy is
  lower than in the deposited code. With carbon at most 0.3 bohr past the plane,
  the difference is up to 2.4 kcal/mol. Farther past it, the difference is up to
  9 for shapes less than 60 kcal/mol above CH4 + H.
* Where atoms 1 and 6 are equally far from carbon, the surface changes which of
  them is the incoming hydrogen, and the energy jumps. The largest jumps found
  are 12 kcal/mol at 2.8 to 3.5 bohr, 9 at 3.5 to 5 bohr and 0.3 at 5 to 8 bohr.
  The deposited code has jumps of about the same size, and returns one of the
  two energies. potlibc computes both and returns
  :c:enumerator:`POTLIBC_ERROR_DISCONTINUOUS` where they differ by more than
  1e-10 hartree. The same holds for atom 6 with atom 2, 3 or 4, and for any two
  hydrogens that are the farthest from carbon. Where a mirror plane swaps the
  two hydrogens, both energies are the same. The call then returns the energy,
  and refuses forces and products if those of the two choices differ.

The out-of-plane bend of ``ch5jg2``, ``ch5jg2001`` and ``ch5jg2008`` is a sum over
the four groups of three methane hydrogens. The deposit tests the handedness of
one group, and a swap turns all four terms. The energy then jumps where carbon
passes through the plane of that group, which includes a straight H-C-H angle.
The jump is 0.6 kcal/mol with H2 straight above CH3, 2.6 to 3 bohr from carbon,
and up to 3 for other places of H2. At a straight H-C-H angle it is up to 11
kcal/mol, for shapes less than 100 kcal/mol above CH4 + H.

potlibc tests each group, as the authors do in ``ch4o98-2001``, and the energy is
continuous. That changes nothing while carbon is inside the four hydrogens. Past
the plane of three of them the energy differs from that of the deposit. With H2
straight above CH3 and carbon 0.6 bohr past the plane, it is 1.0 kcal/mol higher
at 2.6 bohr and 0.2 at 4.5 bohr. In less regular shapes it is higher or lower:

.. list-table::
   :header-rows: 1

   * - Energy above CH4 + H
     - Largest difference from the deposit
   * - Up to 20 kcal/mol
     - 4 kcal/mol
   * - 20 to 40 kcal/mol
     - 6 kcal/mol
   * - 40 to 100 kcal/mol
     - 14 kcal/mol

The force on carbon still jumps at the plane, by up to 0.017 hartree/bohr, and is
refused exactly in the plane.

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

``ch4f-so`` and ``ch4f-noso`` have the same fixed rule, and potlibc uses the same
test there. The deposited energies of the two hands are up to 0.12 kcal/mol
apart, on the product side of CH4 + F. Where carbon passes through the plane, the
force on it jumps by less than 0.001 hartree/bohr, and with carbon 0.3 bohr past
the plane the energy is up to 0.15 kcal/mol lower than in the deposited code.

``nich4`` differs from the deposit in its bend term. The term averages over 20
ways to choose the hydrogens that take part. Each needs three of the points in
the order that puts the fourth on the positive side of their plane. The deposit
lists them by atom number, which is the wrong hand in about half of the cases,
so its energy depends on the order of the hydrogens. At the authors'
along-surface saddle point the 24 orders are up to 0.83 kcal/mol apart. potlibc
swaps two points when the hand is wrong. Its energies, in kcal/mol, at the six
geometries of the deposit are:

.. list-table::
   :header-rows: 1

   * - Geometry
     - Deposit, order as filed
     - Deposit, all orders
     - potlibc, all orders
   * - CH4 far from the metal
     - 0.000
     - 0.000 to 0.002
     - -0.011
   * - Adsorbed CH4
     - 0.477
     - 0.477 to 0.635
     - 0.440 to 0.441
   * - Along-surface saddle point
     - 13.993
     - 13.993 to 14.823
     - 13.993 to 13.994
   * - CH3 and H side by side
     - 6.233
     - 5.908 to 6.233
     - 6.232
   * - Through-surface saddle point
     - 36.451
     - 36.312 to 36.451
     - 36.450 to 36.451
   * - CH3 with H below the surface
     - 16.325
     - 15.990 to 16.325
     - 16.325

Both saddle points and both wells of CH3 and H stay as published. Intact CH4
does not. Its energy falls by 0.011 kcal/mol far from the metal and by 0.037
adsorbed, and the largest force at the authors' free CH4 rises from 2e-6 to
6.9e-4 hartree/bohr, so its minimum lies at a slightly different shape.

Where the four points of the test lie in one plane, the hand changes and the
energy has a small step. It was at most 2e-4 kcal/mol for the shapes below 40
kcal/mol that were scanned, and 0.17 kcal/mol at 505 kcal/mol.

The deposited ``nich4`` also has steps far above the nickel. The energy of free
CH4 rises by 9.9 kcal/mol when carbon comes down to 18.7 bohr and falls again at
16.7 bohr. The bend term takes the distance of an atom from the surface from the
electron density there. ``DISTA`` sets ``R(MAPB2(KC,1))`` to ``R(MAPB2(KC,5))``
to 200 bohr when the density is zero, and uses 20 bohr when it is below 1e-6.
The atoms leave the range of the nickel one after the other, and the weights of
the 20 ways are wrong while some atoms are at 20 and others at 200 bohr. potlibc
replaces 200.0 by 20.0 in these six lines. The energy of free CH4 then has no
steps, and its forces follow the slope. Energies with all atoms in range of the
nickel do not change. One step stays as deposited: at a density of 1e-6 the
distance goes from 20.07 to 20 bohr, which changes the energy by 0.003 kcal/mol
when a bond of CH4 is stretched to twice its length.

``brh2dim3c``, ``brh2dim3c2001`` and ``clh2dim3c`` differ from the deposit where
the three atoms are nearly on a line. The deposit sets three elements of its
matrix to zero where the squared sine of the angle at the first hydrogen is below
1e-6, up to about 0.003 bohr from the line. The energy has a step at the edge of
that range, of up to 3e-4 hartree for the two bromine surfaces and 6e-6 for
``clh2dim3c``. It also depends on which hydrogen comes first, and its curvature
inside is not that of the surface around it. The elements vanish on the line by
themselves, so potlibc computes them everywhere. Energies on the line and outside
the range do not change.

``clh2dima`` keeps its energies, but its forces differ from those of the deposited
formulas with one atom far away. The coupling of its two H-Cl states is a root of
differences that are smaller than the rounding of the numbers they come from. The
eigenvalue routine of the source also turns the matrix by angles without digits
there. Of 20,000 shapes with one atom 20 to 60 bohr away, 50 had a force that was
off by more than 1e-6 hartree/bohr, all from 35 bohr on. potlibc writes these
differences as products and takes the slope from the LAPACK states. No energy
changes by more than 4e-15 hartree. ``clh2dims`` has the same routine, but no such
force was found. It takes the LAPACK states too.

One difference is small. ``nh3cn`` rounds pi to 3.1415926 in the rest angle of
H-C-N, and potlibc takes 180 degrees. That changes the energy by up to
about 1e-8 hartree.

Steps in the spin-orbit term of soc-fh2o-nn
-------------------------------------------

``soc-fh2o-nn`` adds a spin-orbit term to ``fh2o-pipnn``. The term takes a
torsion, and at some shapes no torsion exists: H1-O-H2 is straight, or F is in
line with H2 and the centre of mass of O-H1. Near the products the same holds
where O-H or H-F is in line with the centres of mass of O-H and H-F. The deposit
takes a fixed torsion there, but the energy next to such a shape depends on the
direction of the bend, by up to 0.21 kcal/mol. No value is right, and potlibc
returns :c:enumerator:`POTLIBC_ERROR_DISCONTINUOUS` within 1e-8 rad of it. A
small bend gives the energy on that side. The forces grow without limit towards
the shape. ``fh2o-pipnn`` has no such term and no such steps.

A switch in the O-H distance leads from the term of the reactants to that of the
products. Where it leaves a term less than a millionth of its size, a missing
torsion in that term does not matter and potlibc returns the energy. An example
is a straight H-O-H with one O-H bond of 2 Angstrom.

The term also has one form for each hydrogen that F can be closer to. Where F is
equally far from both, the energy can change by up to 0.023 kcal/mol from one
side to the other when an O-H bond is long. Below 45 kcal/mol the step was at
most 0.0007 kcal/mol. Where the energies of both sides differ by more than 1e-11
hartree, potlibc returns :c:enumerator:`POTLIBC_ERROR_DISCONTINUOUS`. They agree
where both O-H bonds have the same length, because the two sides are then mirror
images. There potlibc returns the energy. It also returns forces and products if
those of both forms agree to 1e-8 hartree/bohr, which holds for O-H bonds up to
about 1.25 Angstrom. Otherwise a call for them returns
:c:enumerator:`POTLIBC_ERROR_NONFINITE_RESULT`.

Surfaces where equal atoms have different roles
------------------------------------------------

A surface need not give the same energy when two atoms of the same element
trade places. Many published forms give one atom its own role, and potlibc
returns their values unchanged. The order of the atoms then matters, and not
only their elements. The numbers below are in kcal/mol, along the reaction path
of each surface unless the entry says otherwise.

``ch5jg2001x``, ``ch5jg2x``, ``ch5jgx``, ``ch5jg2008x``
   The hydrogens of methane need the right hand. Trading two of them changes the
   energy by 0.5 in the reactants, 2.3 at the saddle point and 3.2 in the
   products. POTLIB withdrew these files in 2011 and corrected the others. Use
   ``ch5jg2001``, which sets the order itself. If you need one of the four, give
   the hydrogens a, b and d so that (a - C) · [(b - C) × (d - C)] is positive.
   They are atoms 3, 4 and 5 with carbon as atom 2, and in ``ch5jg2008x`` atoms
   2, 3 and 4 with carbon as atom 1.
``ch5j1``, ``ch5j2``
   Atom 1 is the hydrogen that forms H-H with atom 6. Another methane hydrogen in
   its place raises the energy by 0.64 at the saddle point and by 8.9 in the
   products.
``nh4``, ``nh42001``, ``nh42009``, ``nh3oh-2013``
   The last hydrogen attacks NH3 or belongs to OH. Trading it with a hydrogen of
   NH3 changes the energy by tens to hundreds. The three hydrogens of NH3, atoms
   1, 3 and 4, can stand in any order.
``c2h7``, ``c2h7pot5``
   Atom 5 is the carbon that loses a hydrogen to atom 9. Trading the two methyl
   groups changes the energy at the saddle point by 130. The order within a
   methyl group makes no difference there, and at most 0.07 in strongly distorted
   shapes.
``fh2n5b``, ``fh2n5b2001``
   The Sato parameter of both H-F pairs uses the distance from F to the first
   hydrogen. Trading the hydrogens changes the energy by up to 1.8 for shapes
   less than 60 above the lowest energy. ``fh2n5`` has no such change.
``o3-14-3ap-2022``, ``o3-14-3ap-2023``, ``o3-6-5ap-2023``
   The fit restrains the neural network to be nearly the same for each order of
   the atoms, but does not enforce it. Trading two atoms changes the ground-state
   energy by up to 2.9, 4.5 and 4.9 for shapes less than 60 above O2 + O.
``soc-fh2o-nn``
   Trading the two hydrogens changes the energy by up to 0.07. The energy also
   has steps, see `Steps in the spin-orbit term of soc-fh2o-nn`_.

The attacking hydrogen has a role of its own in the other surfaces for H + CH4,
H + SiH4, H + GeH4 and OH + CH4 too. A program that follows a reaction has to
keep the numbering from the reactants to the products, and cannot use such a
surface for a trajectory in which a hydrogen with another role reacts.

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
