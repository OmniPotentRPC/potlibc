# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause

threads = dependency('threads')
test_env = environment()
test_env.set('POTLIBC_PLUGIN_DIR', meson.current_build_dir() / '..')
test_env.set('POTLIBC_MATH_LIB', potlib_rgsafemath.full_path())
test_env.set('POTLIBC_RGSM_INCLUDE', rgsafemath_inc_dir)
test_env.set(
  'TSAN_OPTIONS',
  'suppressions=' + (meson.current_source_dir() / 'tsan.supp'),
)

dual_edge_test = executable(
  'test-dual2',
  ['test_dual2.f90', '../src/dual2_mod.f90', '../src/kink.c',
   '../src/plugin_state.c'],
  dependencies: [lapack, potlibc_math_dep],
)
test('dual intrinsic edge cases', dual_edge_test)

c_api_test = executable(
  'test-c-api',
  'test_c_api.c',
  include_directories: potlibc_inc,
  link_with: potlibc,
  dependencies: libm,
)
test('C API and CBE exact parity', c_api_test, env: test_env)

jet_test = executable(
  'test-jet',
  'test_jet.c',
  include_directories: potlibc_inc,
  link_with: potlibc,
  dependencies: libm,
)
test('ch52008 gradient jet bit goldens', jet_test, env: test_env)

jet_differences_test = executable(
  'test-jet-differences',
  'test_jet_differences.c',
  include_directories: potlibc_inc,
  link_with: potlibc,
  dependencies: libm,
)
test('ch52008 gradient jet finite-difference oracle', jet_differences_test, env: test_env)

jet3_powers_test = executable(
  'test-jet3-powers',
  ['test_jet3_powers.f90', '../src/jet3_mod.f90', '../src/kink.c',
   '../src/plugin_state.c'],
  dependencies: [potlibc_math_dep],
)
test('jet3 integer powers at zero', jet3_powers_test)

fortran_api_test = executable(
  'test-fortran-api',
  'test_fortran_api.f90',
  include_directories: potlibc_inc,
  link_with: potlibc,
)
test('Fortran API and CBE exact parity', fortran_api_test, env: test_env)

symmetric_dual2_hessian_test = executable(
  'test-symmetric-dual2-hessian',
  'test_symmetric_dual2_hessian.c',
  include_directories: potlibc_inc,
  link_with: potlibc,
  dependencies: libm,
)
test(
  'H3 collinear dual2 Hessians',
  symmetric_dual2_hessian_test,
  env: test_env,
)
test(
  'CHC symmetric dual2 Hessian',
  symmetric_dual2_hessian_test,
  args: ['chc'],
  env: test_env,
)

oh_stretch_hessian_test = executable(
  'test-oh-stretch-hessian',
  'test_oh_stretch_hessian.c',
  include_directories: potlibc_inc,
  link_with: potlibc,
  dependencies: libm,
)
test('OH stretch dual2 Hessian', oh_stretch_hessian_test, env: test_env)

thread_test = executable(
  'test-threads',
  'test_threads.c',
  include_directories: potlibc_inc,
  link_with: potlibc,
  dependencies: threads,
)
test('parallel isolated handles', thread_test, env: test_env)

overhead_test = executable(
  'test-overhead',
  'test_overhead.c',
  include_directories: potlibc_inc,
  link_with: potlibc,
  dependencies: cc.find_library('dl'),
)
test('per-evaluation overhead', overhead_test, env: test_env)

stop_test = executable(
  'test-stop',
  'test_stop.c',
  include_directories: potlibc_inc,
  link_with: potlibc,
)
test('STOP in a deposited source', stop_test, env: test_env)

nickel_methane_test = executable(
  'test-nickel-methane',
  'test_nickel_methane.c',
  include_directories: potlibc_inc,
  link_with: potlibc,
  dependencies: libm,
)
test('methane on nickel', nickel_methane_test, env: test_env)

unset_memory_test = executable(
  'test-unset-memory',
  'test_unset_memory.c',
  include_directories: potlibc_inc,
  link_with: potlibc,
  dependencies: libm,
)

consistency_test = executable(
  'test-consistency',
  'test_consistency.c',
  include_directories: potlibc_inc,
  link_with: potlibc,
  dependencies: libm,
)
foreach surface_case : surface_test_cases
  test(
    'dual consistency ' + surface_case,
    consistency_test,
    args: [surface_case],
    env: test_env,
    timeout: 120,
  )
endforeach

test(
  'generated catalog consistency',
  python,
  args: [
    files('test_catalog.py'),
    inventory,
    vendor,
    files('../data/surfaces.json'),
    meson.current_build_dir() / '..',
  ],
)

test(
  'triatomic internal coordinate ordering',
  python,
  args: [files('test_internal_coordinate_order.py')],
  env: test_env,
)

test(
  'triatomic numeric internal-coordinate checks',
  python,
  args: [files('test_internal_coordinate_numeric.py')],
  env: test_env,
  depends: [potlibc, potlib_rgsafemath],
)

test(
  'native unit conversion',
  python,
  args: [files('test_native_units.py')],
  env: test_env,
)

test(
  'published atom order',
  python,
  args: [files('test_atom_order.py')],
  env: test_env,
)

test(
  'HF dimer surfaces',
  python,
  args: [files('test_hf_dimers.py')],
  env: test_env,
)

test(
  'atom kinds and pseudo-atoms',
  python,
  args: [files('test_atom_kinds.py')],
  env: test_env,
)

test(
  'forces and products from energy differences',
  python,
  args: [files('test_energy_differences.py')],
  env: test_env,
  timeout: 120,
)

test(
  'charges, spins and reference geometries',
  python,
  args: [files('test_deposit_facts.py')],
  env: test_env,
)

test(
  'ground state of H3+',
  python,
  args: [files('test_h3plus.py')],
  env: test_env,
)

test(
  'ground states of surfaces with two states',
  python,
  args: [files('test_two_states.py')],
  env: test_env,
)

test(
  'diabatic states and couplings',
  python,
  args: [files('test_diabatic_states.py')],
  env: test_env,
  timeout: 120,
)

test(
  'FH2O surfaces',
  python,
  args: [files('test_fh2o.py')],
  env: test_env,
)

test(
  'energies of the original Fortran',
  python,
  args: [files('test_original_energies.py')],
  env: test_env,
)

test(
  'nonzero energy across the catalog',
  python,
  args: [files('test_nonzero_energy.py'), surface_test_cases],
  env: test_env,
  timeout: 300,
)

test(
  'reference energies',
  python,
  args: [files('test_reference_energies.py'), vendor],
  env: test_env,
  timeout: 120,
)

test(
  'original energies across the catalog',
  python,
  args: [files('test_deposit_energies.py'), surface_test_cases],
  env: test_env,
  timeout: 600,
)

test(
  'smooth forces at symmetric torsions',
  python,
  args: [files('test_torsions.py')],
  env: test_env,
  timeout: 300,
)

test(
  'shapes with atoms in line',
  python,
  args: [files('test_straight_shapes.py')],
  env: test_env,
  timeout: 300,
)

test(
  'independence of earlier memory contents',
  unset_memory_test,
  args: surface_test_cases,
  env: test_env,
  timeout: 600,
)

test(
  'products of three atoms on a line',
  python,
  args: [files('test_collinear_products.py'), surface_test_cases],
  env: test_env,
  timeout: 600,
)

test(
  'products of flat and straight molecules',
  python,
  args: [files('test_flat_products.py')],
  env: test_env,
  timeout: 300,
)

test(
  'kinks of straight bend angles',
  python,
  args: [files('test_bend_kinks.py')],
  env: test_env,
  timeout: 300,
)

test(
  'energy jumps of atoms in line',
  python,
  args: [files('test_energy_jumps.py')],
  env: test_env,
  timeout: 300,
)

test(
  'equally near atoms of c2h6f-rev2019',
  python,
  args: [files('test_nearest_atoms.py')],
  env: test_env,
)

test(
  'DIM-3C surfaces next to a line',
  python,
  args: [files('test_dim3c_line.py')],
  env: test_env,
)

test(
  'products of larger surfaces at aligned atoms',
  python,
  args: [files('test_aligned_products.py')],
  env: test_env,
  timeout: 900,
)

test(
  'energy jumps at equal distances',
  python,
  args: [files('test_equal_distances.py')],
  env: test_env,
)

test(
  'forces with an atom far away',
  python,
  args: [files('test_far_atoms.py')],
  env: test_env,
)

test(
  'limits of atoms in line',
  python,
  args: [files('test_line_limits.py')],
  env: test_env,
  timeout: 300,
)

test(
  'ring torsions of 180 degrees',
  python,
  args: [files('test_half_turns.py')],
  env: test_env,
  timeout: 600,
)

test(
  'first-order arithmetic',
  python,
  args: [files('test_first_order_arithmetic.py')],
  env: test_env,
  depends: potlib_rgsafemath,
  timeout: 120,
)

test(
  'deposited gradients',
  python,
  args: [files('test_deposited_gradients.py')],
  env: test_env,
  is_parallel: false,
  timeout: 600,
)

test(
  'separate copies of a surface',
  python,
  args: [files('test_surface_copies.py')],
  env: test_env,
)

test(
  'no output from the surfaces',
  python,
  args: [files('test_no_output.py')],
  env: test_env,
  timeout: 300,
)

if cc.has_argument('-fsanitize=thread') and cc.has_link_argument('-fsanitize=thread')
  tsan_test = executable(
    'test-threads-tsan',
    ['test_threads.c', '../src/potlibc.c', '../src/collinear.c',
     '../src/aligned.c'],
    include_directories: potlibc_inc,
    c_args: [
      '-fsanitize=thread',
      '-DPOTLIBC_BUILDING_LIBRARY',
      '-DPOTLIBC_PLUGIN_DIR="@0@"'.format(meson.current_build_dir() / '..'),
    ],
    link_args: ['-fsanitize=thread'],
    dependencies: [threads, dl, libm, potlibc_math_dep],
  )
  run_target(
    'test-tsan',
    command: tsan_test,
    env: test_env,
  )
endif
