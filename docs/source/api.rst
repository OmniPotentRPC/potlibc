.. SPDX-FileCopyrightText: 2026 Rohit Goswami
.. SPDX-License-Identifier: BSD-3-Clause

C API reference
===============

The public ABI is declared entirely in ``include/potlibc.h``. This reference
is generated from that header by Doxygen and Breathe.

Types
-----

.. doxygentypedef:: potlibc_handle
   :project: potlibc

.. doxygenenum:: potlibc_status
   :project: potlibc

.. doxygenenum:: potlibc_capability
   :project: potlibc

.. doxygendefine:: POTLIBC_JET_MAX_ORDER
   :project: potlibc

.. doxygenstruct:: potlibc_jet_report
   :project: potlibc
   :members:

.. doxygenstruct:: potlibc_metadata
   :project: potlibc
   :members:

.. doxygenenum:: potlibc_atom_kind
   :project: potlibc

.. doxygenenum:: potlibc_mass_source
   :project: potlibc

.. doxygenstruct:: potlibc_atom
   :project: potlibc
   :members:

.. doxygenenum:: potlibc_charge_source
   :project: potlibc

.. doxygendefine:: POTLIBC_UNKNOWN_CHARGE
   :project: potlibc

.. doxygenstruct:: potlibc_electronic_state
   :project: potlibc
   :members:

.. doxygenenum:: potlibc_geometry_source
   :project: potlibc

.. doxygenstruct:: potlibc_reference_geometry
   :project: potlibc
   :members:

Functions
---------

.. doxygenfunction:: potlibc_create
   :project: potlibc

.. doxygenfunction:: potlibc_create_sized
   :project: potlibc

.. doxygenfunction:: potlibc_destroy
   :project: potlibc

.. doxygenfunction:: potlibc_get_metadata
   :project: potlibc

.. doxygenfunction:: potlibc_get_atom
   :project: potlibc

.. doxygenfunction:: potlibc_get_electronic_state
   :project: potlibc

.. doxygenfunction:: potlibc_get_reference_geometry
   :project: potlibc

.. doxygenfunction:: potlibc_evaluate
   :project: potlibc

.. doxygenfunction:: potlibc_energy_directional_derivative
   :project: potlibc

.. doxygenfunction:: potlibc_hessian_vector_product
   :project: potlibc

.. doxygenfunction:: potlibc_gradient_jet
   :project: potlibc

.. doxygenfunction:: potlibc_get_diabatic_state_count
   :project: potlibc

.. doxygenfunction:: potlibc_evaluate_diabatic_states
   :project: potlibc

.. doxygenfunction:: potlibc_status_string
   :project: potlibc
