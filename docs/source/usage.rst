.. SPDX-FileCopyrightText: 2026 Rohit Goswami
.. SPDX-License-Identifier: BSD-3-Clause

C usage
=======

Create, inspect, evaluate, and destroy
--------------------------------------

The catalog identifier selects a surface. Fixed-size surfaces use
:c:func:`potlibc_create`; variable-size surfaces require
:c:func:`potlibc_create_sized`. Metadata pointers are borrowed from the handle
and remain valid until :c:func:`potlibc_destroy`.

This complete example evaluates one six-atom geometry:

.. literalinclude:: ../../examples/energy.c
   :language: c
   :linenos:

``force`` is :math:`-\nabla E`. Pass ``NULL`` for it when only energy is
required. For a batch of ``count`` geometries, flatten coordinates and forces
as ``[count][atom_count][3]`` and provide ``count`` energy values.

Elements and pseudo-atoms
-------------------------

:c:member:`potlibc_metadata.atomic_numbers` gives the element of each atom in
the order that the surface expects. In 21 surfaces (``chc*``, ``mch-*``,
``mxh-*`` and ``yrh-der``) some atoms are not one element. Their atomic number
is zero, and :c:func:`potlibc_get_atom` says what they are:

.. code-block:: c

   potlibc_atom atom;
   if (potlibc_get_atom(surface, 0, &atom) == POTLIBC_SUCCESS &&
       atom.kind != POTLIBC_ATOM_ELEMENT) {
       printf("%s is a %s\n", atom.label, atom.description);
   }

A pseudo-atom is either a group of atoms merged into one mass point or a model
atom that stands for no particular element. Its label ends with a star, because
the source letters ``C`` and ``Y`` would otherwise read as carbon and yttrium.
Check :c:member:`potlibc_atom.mass_source` before you use the mass:
:c:member:`potlibc_atom.mass` is NaN when no source states one, and for an
element, where the caller chooses the isotope.

Charge and spin
---------------

:c:func:`potlibc_get_electronic_state` gives the total charge and the spin
multiplicity :math:`2S+1`:

.. code-block:: c

   potlibc_electronic_state state;
   potlibc_get_electronic_state(surface, &state);
   if (state.charge == POTLIBC_UNKNOWN_CHARGE) {
       printf("charge unknown: %s\n", state.charge_reference);
   }

:c:member:`potlibc_electronic_state.charge_source` tells how the charge is
known. The four H3+ surfaces name the ion, so their charge of 1 is stated. For
361 surfaces the deposit gives a formula without a sign, and the charge is
zero. The charge of ``chc*``, ``mch-*``, ``mxh-*``, ``yrh-der`` and ``sioh`` is
unknown, because these stand for groups, for model atoms, or for a sum of ions
that the caller chooses.

The multiplicity is zero unless the deposit states it for the whole system. A
"singlet" or "triplet" curve of a diatomic inside a LEPS surface does not count.
Both values come with the file of the deposit and its words.

Reference geometry
------------------

:c:func:`potlibc_get_reference_geometry` gives a geometry of the deposit in Bohr
and in the published atom order:

.. code-block:: c

   potlibc_reference_geometry geometry;
   potlibc_get_reference_geometry(surface, &geometry);
   if (geometry.source != POTLIBC_GEOMETRY_NONE) {
       double energy;
       printf("%s\n", geometry.description);
       potlibc_evaluate(surface, 1, geometry.coordinates, &energy, NULL);
   }

``POTLIBC_GEOMETRY_SURFACE`` means that the deposit gives the geometry for this
surface. ``POTLIBC_GEOMETRY_SYSTEM`` means that it gives the geometry for
another surface of the same system, so a saddle point there need not be one
here. A geometry can also be a plain test input, such as two molecules 10
angstrom apart. Read
:c:member:`potlibc_reference_geometry.description` before you use one as the
start of a calculation. Without a geometry, ``coordinates`` is ``NULL`` and
:c:member:`potlibc_metadata.reference_geometry` holds zeros.

Hessian-vector products
-----------------------

:c:func:`potlibc_hessian_vector_product` computes
:math:`H(x)v = \nabla^2 E(x)v` directly with forward dual numbers. It
does not allocate or expose a dense Hessian.

.. literalinclude:: ../../examples/hvp.c
   :language: c
   :linenos:

Diabatic states
---------------

50 surfaces come from a matrix of diabatic energies and couplings, and their
energy is its lowest eigenvalue. :c:func:`potlibc_get_diabatic_state_count` gives
the number of states, which is zero for the other surfaces, and
:c:func:`potlibc_evaluate_diabatic_states` gives the elements of the matrix and
their gradients:

.. code-block:: c

   size_t states;
   potlibc_get_diabatic_state_count(surface, &states); /* 2 for nafh2d */

   double energies[2], coupling[1];
   double energy_gradients[2][9], coupling_gradient[1][9];
   potlibc_evaluate_diabatic_states(surface, 1, x, energies, coupling,
                                    energy_gradients[0], coupling_gradient[0]);

With ``N`` states there are ``N (N - 1) / 2`` couplings, in the order 12, 13, ...,
1N, 23, and so on. Both gradients are derivatives and not forces, and each may be
``NULL``. The order of the states and the sign of the couplings are those of the
source. These surfaces advertise :c:macro:`POTLIBC_CAP_DIABATIC_STATES`, and the
others return :c:enumerator:`POTLIBC_ERROR_UNSUPPORTED` for the call. The catalog
lists the number of states of each surface. These surfaces have them:

.. list-table::
   :header-rows: 1

   * - States
     - Surfaces
   * - 2
     - ``nafh1v``, ``nafh1v2001``, ``nafh2d``, ``nafh2v``, ``lifhd``, ``lifhj``,
       ``lifhjs``, ``nah25f``, ``nah25f2001``, ``nah25g``, ``nah25g2001``,
       ``nah26-der``, the six ``nah2-7`` surfaces, ``brh2so``, ``brh2so2001``,
       ``brh2secd``, the five ``mch-*``, the three ``mxh-*``, ``yrh-der``,
       ``ch3nh2``, ``nh3code1`` and ``nh3code2``
   * - 3
     - ``h3pluskbnn``, ``h3pluskbnnd``, ``h3plusuno``, ``h3plusunod``,
       ``phoh-aprp``, ``phsh-aprp`` and the eight ``phsch3-*``
   * - 6
     - ``o3-6-5ap-2023``
   * - 14
     - ``o3-14-3ap-2022`` and ``o3-14-3ap-2023``

``h3dmbe`` and ``h3dmbe2001`` also describe an excited state. Their source gives
its adiabatic energy and no diabatic matrix, so they have no states here.

Gradient jets
-------------

:c:func:`potlibc_gradient_jet` evaluates directional derivatives of the
analytic gradient through a chosen order. Any finite direction vector
:math:`v` is accepted; it need not be normalized. Order ``k`` is the
:math:`k`-th derivative with respect to :math:`t` of
:math:`\nabla E(x + t v)` at :math:`t = 0`, so scaling :math:`v` by a scalar
:math:`a` scales that order by :math:`a^k`. Order 1 matches
:c:func:`potlibc_hessian_vector_product`; higher orders contract the energy
tensor along :math:`v` without finite differencing.

Only surfaces that advertise :c:macro:`POTLIBC_CAP_GRADIENT_JET` support the
call. ``order`` must lie between 1 and :c:macro:`POTLIBC_JET_MAX_ORDER`.
Coordinates and directions share the same row-major layout as
:c:func:`potlibc_evaluate`. The jet buffer has shape
``[order][count][3 * atom_count]``: slice ``jet + (k - 1) * count * 3 *
atom_count`` holds order ``k``. Pass a ``NULL`` :c:struct:`potlibc_jet_report`
when the optional operation count and scale are not needed.

The reported :c:member:`potlibc_jet_report.operations` and
:c:member:`potlibc_jet_report.scale` help estimate roundoff as
``operations * scale * DBL_EPSILON``; they are indicative, not certified bounds.

Always inspect :c:member:`potlibc_metadata.capabilities` before calling an
optional operation. All 387 generated PotLib 2023 adapters in this release
advertise energy, force, and HVP support; the CH5 (``ch52008``) surface also
advertises :c:macro:`POTLIBC_CAP_GRADIENT_JET`.

Errors
------

Every fallible call returns :c:enum:`potlibc_status`.
:c:func:`potlibc_status_string` returns a static diagnostic string suitable
for logs. Failed creation leaves the output handle as ``NULL``. Input and
output arrays may not overlap, and coordinates and directions must be finite.

Some deposited sources execute ``STOP`` for a geometry they do not cover. The
call then returns :c:enumerator:`POTLIBC_ERROR_SURFACE_STOPPED`, the calling
program continues, and the handle stays usable for other geometries. A surface
that refuses during creation returns the same status and no handle.

A three-atom surface can have a kink where its atoms lie on a line with one
exactly halfway, and a larger surface where three atoms lie on a line or four in
a plane. A Hessian-vector product does not exist there, and the call returns
:c:enumerator:`POTLIBC_ERROR_NO_CURVATURE`. Energies and forces are still
available. See :doc:`accuracy`.

The energy of ``h3pluskbnn`` and ``h3pluskbnnd`` has a kink at very small
equilateral shapes, where the two lowest states meet. The NaH2 and ``mch-*``
surfaces have such points as well. No force exists there, and the call returns :c:enumerator:`POTLIBC_ERROR_NONFINITE_RESULT`. See
:doc:`accuracy`.

Where a bend angle is exactly 180 degrees, the energy of many surfaces of
methane and similar molecules has a kink, and no force exists. The same holds
for ``c2h7`` and ``c2h7pot5`` with a carbon in the plane of its neighbours, and
for 35 surfaces with the central atom exactly in the plane of three hydrogens, as
in a flat CH3. A call for a force or a product then returns
:c:enumerator:`POTLIBC_ERROR_NONFINITE_RESULT`. Pass ``NULL`` for the forces to
get the energy. The refused range is 4e-8 rad wide, so a small bend is enough to
leave it. For a flat CH3, a shift of carbon by 1e-9 bohr out of the plane gives
the force on that side. See :doc:`accuracy`.

The energy of ``nich4`` jumps when carbon crosses z = 0. With carbon at z = 0
no energy is right, and the call returns
:c:enumerator:`POTLIBC_ERROR_DISCONTINUOUS`. A small shift of the whole
molecule along z gives the energy on that side. The handle stays usable.

The energy of ``ch5j1`` and ``ch5j2`` jumps in the same way where the two
hydrogens farthest from carbon are equally far from it. A change of 1e-9 bohr in
one of the distances gives the energy on that side. See :doc:`accuracy`.

``c2h6f-rev2019`` returns the same error where fluorine is equally far from both
carbons, or from its two nearest hydrogens if their C-H-F bends differ. See
:doc:`accuracy`.

The energies of many surfaces of methane and similar molecules jump where three
hydrogens are exactly in line, and those of ``c2h7`` and ``c2h7pot5`` where a
hydrogen is exactly in line with both carbons, or two hydrogens with a point on
the C-C bond. They return the same error, for the energy too. So do some shapes
with three atoms in line on the C2H6X surfaces, ``ch3nh2``, ``h2o2``,
``nh3code1``, ``nh3code2``, ``phoh-aprp``, ``phsh-aprp`` and the ``phsch3``
surfaces, and ``nah25f``, ``nah25f2001``, ``nah25g`` and ``nah25g2001`` with sodium
halfway between the hydrogens. The refused shapes are as wide as the rounding of
the coordinates. See :doc:`accuracy`.

``soc-fh2o-nn`` returns the same status where H-O-H is straight, and at a few
other shapes with three points in line. A small bend gives an energy. It also does
where F is equally far from both hydrogens and the O-H bonds differ. With equal
O-H bonds it returns the energy, but no force if the bonds are long. See
:doc:`accuracy`.

``phoh-aprp``, ``phsh-aprp`` and the ``phsch3`` surfaces return the same status
where a torsion of the carbon ring is exactly 180 degrees and the energy jumps.
This happens only in a strongly bent ring. A shift of one carbon by 1e-9 bohr out
of the plane gives the energy on that side.

Ownership and concurrency
-------------------------

A handle owns one private plugin image. Adapters other than CBE restore a
writable-data snapshot before each seed. Different handles may be evaluated
concurrently. Do not overlap two
calls on the same handle, and do not destroy a handle while a call is active.
Create one handle per worker when a surface is shared by a thread pool. Handles
may be created from several threads; the library creates them one at a time.
