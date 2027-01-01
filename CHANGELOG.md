<!-- SPDX-FileCopyrightText: 2026 Rohit Goswami -->
<!-- SPDX-License-Identifier: BSD-3-Clause -->
# Changelog

All notable changes to potlibc are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [0.4.0] - 2027-01-01

### Added

- Shared `libpotlib_rgsafemath` bridge built against `rgsafemath` 0.28.1 so `libpotlibc` and all 387 surface plugins share one certified math runtime without snapshotting runtime state per handle.
- Documentation site discovery endpoints under `.well-known/security.txt`, `.well-known/agent-skills/`, and `robots.txt` directives.

### Changed

- First-order dual, second-order dual, third-order jet, collinear-angle, aligned-frame, and kink routines evaluate elementary functions and dot products through `rgsafemath` 0.28.1 for reproducible results across hosts and compilers.
- Refreshed `ch52008` bit goldens for the two Hessian-vector product entries (up to 6 units in the last place) and five displaced jet entries (up to 3 units in the last place) shifted by certified rounding. Energies and forces keep identical bits.
- Documentation pages drop external webfont stylesheets in favor of local system fonts.

## [0.3.0] - 2026-12-26

**Read this first if you used 0.2.2.** Many surfaces return other numbers now.
Repeat a calculation that used one of them. The entries under Fixed give the
size of each change and its reason.

- 83 surfaces have another energy at ordinary shapes, or had none:
  - The 30 surfaces with a 2x2 diabatic matrix return the ground state instead of
    the first element: `lifhd`, `lifhj`, `lifhjs`, `nafh1v`, `nafh1v2001`,
    `nafh2d`, `nafh2v`, all `nah2*`, `mch-*` and `mxh-*` surfaces, `yrh-der`,
    `brh2so`, `brh2so2001` and `brh2secd`.
  - The four H3+ surfaces also return the ground state: `h3pluskbnn`,
    `h3pluskbnnd`, `h3plusuno` and `h3plusunod`.
  - 13 surfaces returned zero: `ch4cl`, `ch4o00`, `ch4o98`, `ch4oh`, `ch5j1`,
    `ch5j2`, `ch5jgx`, `ch5jj`, `geh5`, `nh4`, `sih5-2`, `h3-bh` and `oh3`.
  - Ten had lost parameters: `ch4t8`, `clh2dims`, `n4pes-l-imls-g2-v1`,
    `oh2dim`, `oh2m2adp`, `oh2m2ap`, `oh2m3a`, `oh2m3n`, `oh2pol` and `pes-h3cl`.
  - 17 have other corrections: `ch5jg2`, `ch5jg2x`, `ch5jj2`, `ch5jg2001`,
    `ch5jg2008`, `ch4o95-2001`, `ch4f-so`, `ch4f-noso`, `f2h2s2`, `f2h2s2-2001`,
    `f2h2sqsbde`, `bjkkl`, `h3dmbev`, `fh2o-pipnn`, `niheam5`, `oh2sl2001` with a
    distance above 30 bohr, and `nh3cn` by up to 1e-8 hartree.
  - Nine gave no energy, or ended the program: `clh2g1`, `soc-fh2o-nn`, `nich4`,
    `niheam6`, `niheam7` and the four N2O surfaces.
- The energies of the other 304 agree with 0.2.2 to 1e-11 hartree at ordinary
  shapes. They need not have the same bits. A few of these surfaces change at
  special shapes, such as atoms in line.
- The forces, Hessian-vector products and jets of `ch52008` are larger by a factor
  of 1 + 2.06e-6, so they no longer have the bits of the reference kernel. Its
  energy has the same bits as before.
- The forces of `nafh2d`, `clh2dima`, `oh2sl`, `oh2m3a`, `oh2m3n` and the 2001
  editions of the last three were wrong at some shapes. So were Hessian-vector
  products of many surfaces with three atoms in line or four in a plane.
- 190 surfaces publish other atomic numbers. Check code that takes elements or
  masses from `potlibc_metadata.atomic_numbers`. The order of the coordinates is
  the same. The four N2O surfaces take three atoms instead of four.
- More calls return an error, where the energy jumps or has a kink, and a surface
  no longer ends the program with `STOP`. Treat every status other than
  `POTLIBC_SUCCESS` as a failure. Four values are new.
- `nich4` and `niheam5` to `niheam7` have a fixed size: create them with
  `potlibc_create`.

A program compiled with 0.2.2 runs with 0.3.0 without a new build. The library
name `libpotlibc.so.0`, the structs and the old status values are the same.
Install the library together with its surfaces: 0.3.0 refuses the surface files of
0.2.2 with `POTLIBC_ERROR_PLUGIN_ABI`.

### Added

- Citation metadata in `CITATION.cff` (CFF 1.2.0), `codemeta.json`
  (CodeMeta 2.0) and `.zenodo.json`. Each records the potlibc version,
  author, license and repository, and cites the PotLib 2023 deposit.
  `RELEASING.md` lists their version strings and release dates with the
  other release versions.
- `potlibc_get_atom()` describes one atom of a surface: a label, the atomic
  number, whether it is an element, a merged group of atoms or a model atom, and
  the mass of a pseudo-atom with its publication. `potlibc_metadata` keeps its
  layout, so compiled callers still work.
- `potlibc_get_electronic_state()` gives the charge of a surface, its spin
  multiplicity where the deposit states it, and the file and words that say so.
  Four H3+ surfaces have charge 1 and 361 are neutral. The charge of 22 surfaces
  is `POTLIBC_UNKNOWN_CHARGE`. 53 surfaces state a multiplicity.
- `potlibc_get_reference_geometry()` gives the reference geometry of a surface
  with its description and its place in the deposit, or says that there is none.
  `data/surfaces.json` holds the same charges, spins and geometries.
- `potlibc_evaluate_diabatic_states()` gives the diabatic energies of a surface,
  the couplings between the states and the gradients of both, for the 50 surfaces
  whose source has such a matrix. Before, potlibc gave only its lowest eigenvalue.
  `potlibc_get_diabatic_state_count()` gives the number of states: two for 33
  surfaces, such as those of NaFH, NaH2 and NH3, three for 14, and 6 or 14 for
  the three O3 surfaces with several states. `POTLIBC_CAP_DIABATIC_STATES` marks
  them, and `data/surfaces.json` and the catalog give the number of states. No
  existing call or struct changes.
- The catalog and the accuracy guide say where equal atoms have different roles,
  so that their order changes the energy: `ch5jg2001x`, `ch5jg2x`, `ch5jgx`,
  `ch5jg2008x`, `ch5j1`, `ch5j2`, `nh4`, `nh42001`, `nh42009`, `nh3oh-2013`,
  `c2h7`, `c2h7pot5` and `soc-fh2o-nn`. The values are those of the deposit.
- The catalog and the accuracy guide also list `fh2n5b`, `fh2n5b2001`,
  `o3-14-3ap-2022`, `o3-14-3ap-2023` and `o3-6-5ap-2023`. Trading equal atoms
  changes their energies by up to 1.8, 1.8, 2.9, 4.5 and 4.9 kcal/mol for shapes
  less than 60 kcal/mol above the lowest energy. The values are those of the
  deposit.
- A test compares every surface with energies of the original Fortran, compiled
  outside potlibc.
- The catalog notes of `ch4f-so`, `ch4f-noso`, `ch4o98` and `ch4o95-2001` say that
  their Morse term between carbon and fluorine or oxygen uses the C-H length, and
  why potlibc keeps it. Those of the first two name the paper with the published
  saddle points, which their headers do not cite.
- `POTLIBC_ERROR_ATOM_INDEX` is appended to the status enum. `potlibc_get_atom()`
  returns it for an atom that the surface does not have.
- `POTLIBC_ERROR_SURFACE_STOPPED` is appended to the status enum. A deposited
  source that executes `STOP` now makes the call return this status. Before, it
  ended the calling program, with exit code 0. The handle stays usable. This
  covers every surface, both at creation and in each evaluation.
- `POTLIBC_ERROR_NO_CURVATURE` is appended to the status enum. A Hessian-vector
  product returns it where a surface has a kink with three atoms on a line or four
  in a plane.
- `POTLIBC_ERROR_DISCONTINUOUS` is appended to the status enum. It says that the
  energy of the surface jumps at the geometry, so that no value is right.
  `nich4` returns it with carbon at z = 0, where it had returned
  `POTLIBC_ERROR_NONFINITE_RESULT`.
- The Meson option `derivatives` chooses where forces come from. The default,
  `recorded`, uses the gradient of a source where a test found it exact.
- The manual is at <https://potlibc.rgoswami.me/>. Its pages have descriptions and
  a preview image for shared links.

### Changed

- Energies and forces are faster for every surface but `ch52008`, which already
  used its deposited gradient. Half of the 387 surfaces are at least 5 times as
  fast, 385 are more than twice as fast, and 80 more than 10 times. `ch4oh2014`
  goes from 2.0 ms to 0.02 ms, and `ch4t8` is 240 times as fast. 207 surfaces
  take the forces from the gradient in their source, in one pass. The others
  carry the three coordinates of an atom in one pass, where they took one pass
  for each coordinate. The ABI is the same.
- Hessian-vector products of the 207 surfaces are at least 4 times as fast, and
  half of them 8 times. The other surfaces gain less, 1.4 times in the middle.
- `data/gradients.json` records for each surface with a gradient in its source
  whether that gradient is the derivative of the energy, and has a derivative of
  its own, at every tested shape. 36 of 243 fail, and potlibc does not use them.
  `tools/audit_gradients.py` makes the record from two release builds, and refuses
  to write it from a build without optimization. At each call, potlibc also
  compares the gradient with the slope of the energy along one direction, and
  differentiates the energy where they differ.
- `oh2m2ap`, `oh2m2adp`, `oh2m3n`, `oh2m3a` and their 2001 editions take the
  forces from the gradient in their source. An optimized build had computed that
  gradient wrongly, because the source reads the slope of a spline without saving
  it, and `oh2m3a` also left out part of it. potlibc did not use it, so no result
  was wrong. The build now repairs both.

### Fixed

- Shapes with three atoms exactly in line no longer depend on rounding. Some
  orientations of the same shape had returned an energy and others an error.
  - `fh26sec` and `fh26sec2001` return the energy of every collinear shape.
  - `phsh-aprp` returns the energy at a C-S-H angle of 180 degrees, and the
    `phsch3-*` surfaces at an H-C-H angle of 180 degrees.
  - `phoh-aprp`, `phsh-aprp`, the `phsch3-*` surfaces, `nah25f`, `nah25f2001`,
    `nah25g` and `nah25g2001` are among the surfaces below that report a jump of
    the energy.
- `ch4f-so` uses its own parameters. It had read `CONST-noso` from
  `ch4f-noso.tar`, so its energies near contact were those of `ch4f-noso`, 1 to 2
  millihartree away.
- `h3dmbev` computes its damping factors before the first evaluation, and now
  returns the same energies as `h3dmbe`. They had been 0.016 to 0.03 hartree too
  high.
- Every surface now publishes a real atomic number or marks the atom as a
  pseudo-atom. Before, 91 surfaces published 0 without a reason.
  - The 59 aluminium cluster surfaces publish 13 for each atom.
  - Seven deposits without a header publish the order that their readme, test
    geometry or sketch gives: H H F O for `fh2o-pipnn` and `soc-fh2o-nn`,
    H O O O for `ho3-pes`, H H H O O for `h3o2-pipnn`, H H H Cl for `pes-h3cl`,
    C H H H C H H H H for `c2h7pot5` and H H H C N H O C C H H H for
    `pes-shell`.
  - The 21 `chc*`, `mch-*`, `mxh-*` and `yrh-der` surfaces have atoms that are
    not one element. These keep the atomic number 0, and `potlibc_get_atom()`,
    the atom-order text and `data/surfaces.json` mark each one. The mass is 15 u
    for the two groups of `chc*`, which is inferred for `chc`, `chc5m0`,
    `chc6m0` and `chc7m10`. No source states the masses of the `mch-*` surfaces.
  - `data/surfaces.json` lists the elements of `vbo-beta1`, `vbo2-beta1` and
    `sioh`, which the library already published.
- `nafh2d` returns forces and Hessian-vector products that agree with its energy.
  A `DBLE` in the source had dropped the derivatives of one distance, and the
  forces were off by up to 0.0065 hartree/bohr in the interaction region.
- `oh2sl` and `oh2sl2001` have forces when H-H is longer than 37.8 bohr. The
  source cuts the energy to eight decimals there, and every force was zero,
  also for an OH molecule far from its bond length.
- `oh2sl2001` returns the energy of `oh2sl` when O-H1 or H-H is longer than 30
  bohr. The deposited file converts the distances from bohr to angstrom several
  times there, and the energy of OH + H was 5.16 hartree instead of 0.03. The
  surface catalog notes this departure from the deposit.
- `c2h6f-rev2019` returns the same energy whichever hydrogen the fluorine takes,
  and no longer crashes the process. The source writes past the end of three
  arrays that it never reads, which changed the energy by up to 0.05 hartree
  when the sixth hydrogen left.
- `c2h6f-rev2019`, `c2h6h-rev2019`, `c2h6cl-rev2019`, `c2h6o-v2020` and
  `c2h6oh-v2020` no longer read coordinates outside their arrays. The reads
  belong to a term that the source multiplies by zero. They could make the
  result non-finite at distorted shapes, or end the program. The build now
  leaves that term out, and no other energy changes.
- `clh2g3`, `clh2g3v`, `clh2gq` and `clh2gqq` return an energy, forces and
  Hessian-vector products whenever the three atoms are on a line. They had
  returned `POTLIBC_ERROR_NONFINITE_RESULT` at many of these geometries, and
  wrong Hessian-vector products at others.
- `pes-h3cl` returns the right forces and Hessian-vector products when an H-H or
  H-Cl bond points along the line between the two molecules.
- `soc-fh2o-nn` no longer crashes the process. It evaluated its network without
  loading the weights. It now also returns the spin-orbit corrected energy that
  its readme describes, where it had asked for the uncorrected one, and it has
  finite derivatives at planar shapes.
- `fh2o-pipnn` compares all six distances with the range of its fit. It had left
  out H2-O and F-O, so with the first hydrogen far away it returned the constant
  energy for shapes outside the fit, and exchanging the two hydrogens changed
  the energy.
- `h3bkmp` and `h3bkmp3` Hessian-vector products now agree with a central
  difference of the force at the symmetric collinear H3 saddle. The London
  term had squared the absolute value of an exchange gap. That gap is zero
  when two bonds match, and the zero subgradient of `abs` then dropped the
  mixed second derivative. The energy and the gradient are unchanged.
- Hessian-vector products keep the curvature of a term such as `x**2.d0` when
  `x` is exactly zero. `dual2` treated every positive real power of zero as a
  constant, so the OH stretch of `ch4oh2014`, `ch4oh2001` and `geh4oh-2014` had
  no force constant at the OH equilibrium length. `x**1.d0` likewise keeps its
  first derivative at zero. Positive non-integral powers of zero still have zero
  derivatives, which the design notes now state.
- `ch4oh2014` publishes its atoms as H C H H H O H, the order that the surface
  accepts. The catalogue had taken C H H H H O H from the formula. The same
  mistake is corrected for 62 more surfaces, in `data/surfaces.json` and in the
  `atomic_numbers` of `potlibc_get_metadata()`, where only `ch52008` was already
  right:
  - H first and the central atom second: `ch4oh`, `ch4oh2001`, `geh4oh-2014`,
    `ch4cn-2016`, `ch4cl`, `ch4cl2001`, `ch4cl2005`, `ch4br`, `ch4f-noso`,
    `ch4f-so`, `ch4f2006`, `ch4o-2014`, `ch4o00`, `ch4o01-2001`, `ch4o98`,
    `ch52008`, `ch5jg2`, `ch5jg2001`, `ch5jg2001x`, `ch5jg2x`, `ch5jgx`,
    `ch5jj`, `ch5jj2`, `ch5jj2001`, `sih4cl`, `sih5-1-2001`, `sih5-2-2001`,
    `sih5-2`, `geh5`, `geh5-2001`, `nh4`, `nh42001`, `nh42009`, `clnh3-2012`,
    `nh3cn` and `nh3oh-2013`.
  - H H H H C H: `ch5j1` and `ch5j2`.
  - C H H H C H H H H: `c2h7`. H H N C H H H: `ch3nh2`.
  - The hetero atom before the ring hydrogens: `phoh-aprp` and `phsh-aprp`. S
    and the methyl group after them: the eight `phsch3-*` surfaces.
  - Each HF molecule together: H F H F for `f2h2s2-2001` and `f2h2sqsbde2001`,
    F H F H for `f2h2s2` and `f2h2sqsbde`.
  - O before N: `n2o2-3a-mb-pip-meg2`, `pes-n2o2-triplet-umn-v1` and the six
    `no2-*` surfaces.

  Energies, forces and the coordinate order of the input are unchanged. Code
  that assigned elements or masses from the published order now gets the right
  ones.
- The four N2O surfaces `pes-n2o-3ap-umn-v1`, `pes-n2o-3app-umn-v1`,
  `n2o-3ap-gpip` and `n2o-3app-gpip` take three atoms. The catalogue had read
  the header of a helper routine for N2O2 further down each file, so they asked
  for four atoms and then failed or crashed the process. All six N2O surfaces
  publish O N N.
- The first header in a source file now describes the surface. The last one had
  won, so 52 more surfaces were listed as `ABC`, as a sentence from a comment
  or under another surface's name, and 34 of them published atomic number 0.
  `h2o2` publishes H O O H, `ch4o95-2001` and `ch4o98-2001` H C H H H O,
  `hcl2lep` H Cl Cl, `hf2eleps` H F F, and `ihielepsa` and `ihielepsb` I H I,
  which are the orders that they accept.
- `f2h2s2` and `f2h2sqsbde` measure the dimer from the center of mass of each HF
  molecule, as their source does, instead of from the middle of each bond. This
  changes their energies and forces. `f2h2sqsbde` now gives the energy that its
  source quotes for the minimum.
- `f2h2s2`, `f2h2sqsbde`, `f2h2s2-2001` and `f2h2sqsbde2001` evaluate flat and
  collinear dimers. Rounding decided whether these geometries, which include the
  minimum, returned `POTLIBC_ERROR_NONFINITE_RESULT`, because an inverse cosine
  has no derivative there.
- `f2h2s2-2001` centers its third radial Gaussian at 4.9 bohr, as `f2h2s2` does.
  The deposit has 4.09. This changes its energies and forces.
- `bjkkl` returns the whole interaction energy of the HF dimer. It had returned
  only the term that does not depend on how the molecules are turned, had
  measured from the middle of each bond, and had read a card number beside the
  source as part of a statement, which dropped the dipole-dipole term. It
  publishes F H F H.
- Ten surfaces return the energies of the original Fortran: `ch4t8`,
  `clh2dims`, `n4pes-l-imls-g2-v1`, `oh2dim`, `oh2m2adp`, `oh2m2ap`, `oh2m3a`,
  `oh2m3n`, `oh2pol` and `pes-h3cl`. Parameters that a source reads from its
  file in one statement with several items, or as a whole array, had been lost
  without an error. The energies of `n4pes-l-imls-g2-v1` were off by up to 2.6
  hartree at the geometries that its authors publish. `ch4t8` and `oh2dim` had
  ended the calling program instead. `ch4t8` now takes the Radau coordinates of
  its deposited calling routine, and `oh2dim` adds its bending term.
- `pes-h3cl` turns the two molecules by the right angle at long range. It had
  taken the torsion in radians for degrees, which changed the energy by some
  0.1 meV.
- `oh2dim` keeps the energy zero that its source states, O far from H2. The
  surface catalog notes that the deposited file, compiled unchanged, gives
  energies that are lower by 109.489 kcal/mol.
- 13 surfaces that returned zero for every geometry compute their energy:
  `ch4cl`, `ch4o00`, `ch4o98`, `ch4oh`, `ch5j1`, `ch5j2`, `ch5jgx`, `ch5jj`,
  `geh5`, `nh4`, `sih5-2`, `h3-bh` and `oh3`. Their adapters had passed the
  geometry through a common block that the source does not read. Nine of them
  have a POTLIB 2001 edition and agree with it.
- `clh2g1` and `nich4` ended the calling program at the first evaluation, and
  `niheam6` and `niheam7` crashed. All of them return energies now. `niheam5` had
  returned about -313 hartree, and now returns the energy of the deposit.
  The nickel surfaces reproduce the energies and gradients that the deposit
  ships for them.
- `nich4` publishes the atoms H H H H C, and `niheam5`, `niheam6` and `niheam7`
  publish H Ni Ni Ni, the atoms that their archives let move. They are
  fixed-size surfaces now: `potlibc_create` accepts them, and
  `potlibc_create_sized` returns `POTLIBC_ERROR_ATOM_COUNT_UNEXPECTED`.
- The forces, Hessian-vector products and jets of `ch52008` are larger by a factor
  of 1 + 2.06e-6, and the forces now equal the slope of the energy. The source rounds
  the unit of its gradient. The energy is unchanged. The other surfaces with such a
  rounded unit already used the exact one.
- `ch5jg2`, `ch5jg2x` and `ch5jj2` return the energies of their 2001 editions.
  They had converted their constants to internal units twice.
- Handles that are created or evaluated in parallel no longer read each other's
  parameter files. `ch4br`, `ch4f-noso`, `ch4f-so`, `ch4t8` and `pes-h3cl` read
  theirs once, at creation; before, they read it in every evaluation.
- Planar and staggered molecules have forces. An inverse cosine has no
  derivative at a torsion of 0 or 180 degrees, so `phoh-aprp`, `phsh-aprp`, the
  eight `phsch3-*` surfaces, `h2o2`, `c2h7` and `c2h7pot5` could return
  `POTLIBC_ERROR_NONFINITE_RESULT` there, which includes the equilibrium shapes
  of ethane, phenol, thiophenol and thioanisole. The forces of
  `c2h6cl-rev2019`, `c2h6f-rev2019`, `c2h6h-rev2019`, `c2h6o-v2020` and
  `c2h6oh-v2020` no longer jump at a torsion of 90 degrees.
- The energies of `nah2-7l2001`, `niheam6`, `niheam7`, `phsh-aprp` and the
  `phsch3-*` surfaces no longer depend on what the program computed before. The
  sources use memory that they never set.
- Forces and Hessian-vector products stay finite where an exponential overflows
  inside `tanh` or in a denominator, for example with one atom far away in
  `brh2dim3c`, `brh2dim3c2001`, `c2h7`, `c2h7pot5` and `geh4oh-2014`.
- `nafh2d` and `nafh2v` return a status instead of crashing when all atoms
  coincide.
- The surface catalog notes that the deposited source of `c2h7` and `c2h7pot5`
  gives a reaction energy of -1.09 kcal/mol for H + C2H6, where its publication
  gives -0.43. potlibc returns the values of the source.
- `potlibc_metadata.reference_geometry` holds a geometry of the deposit for 102
  surfaces, `ch52008` among them. Before, it held zeros for all 387. It still
  does for the 285 surfaces without a geometry in the deposit.
- `ch5jg2008` returns the energies and forces of the Jordan-Gilbert surface, the
  same as `ch5jg2001`. The deposited `ch5jg2008.f` tests the wrong three
  hydrogens for the handedness of methane and then swaps two that were in order.
  This raised the H + CH4 saddle point of its own header by 2.32 kcal/mol and
  left a force of 9e-3 hartree/bohr there. The result now differs from the
  deposited code; `PROVENANCE.md` gives the correction.
- Hessian-vector products of three atoms on a line, or up to about 0.0001 bohr
  off it, equal the differences of the forces. Many sources skip a term on the
  line, and its curvature was lost. At the collinear saddle of `clh2dima` the
  bend curvature was 16% too large. This also covers `clh2dims`, `fh2n4`,
  the `fh2n5` surfaces, `fh25av`, `lifhj`, `lifhjs`, `brh2dim3c`, `clh2dim3c`
  and `nah26-der`. 24 surfaces have no curvature when the first atom is exactly
  halfway between the others, and had returned a number there. They now return
  `POTLIBC_ERROR_NO_CURVATURE`. Energies and forces are unchanged.
- `nich4` returns the energy of the deposited code when a hydrogen is close to
  the nickel atoms. The source leaves arrays unset there, so the energy depended
  on earlier memory contents and could be wrong by thousands of hartree.
- `ch5j1` and `ch5j2` have a smooth energy when the mean distance of the four
  methane hydrogens from carbon is between 3.019 and 3.119 bohr. The deposited
  code uses a value there before it sets it. The energy was off by up to 0.07
  hartree and the forces by up to 4 hartree/bohr at the shapes that were checked,
  and some shapes returned `POTLIBC_ERROR_NONFINITE_RESULT`. The result now
  differs from the deposited code in this band.
- `oh2m3a`, `oh2m3a2001`, `oh2m3n` and `oh2m3n2001` return the right forces and
  Hessian-vector products when both O-H distances are equal. The forces were off
  by up to 0.13 hartree/bohr for O-H distances of 1.7 bohr or more, and by more
  for shorter ones. The energies are unchanged. The catalog notes that `oh2m3n`
  and `oh2m3n2001` have a cusp with the oxygen halfway between the hydrogens.
- `ch4o98` and `ch4o95-2001` return the same energy for every order of the
  methane hydrogens. The deposited code depends on the handedness of that order
  and gives two energies, 3.57 kcal/mol apart near the saddle point of CH4 + O.
  The surfaces now use the handedness test of `ch4o98-2001`. The result differs
  from the deposited code for left-handed orders, and where carbon has passed
  through the plane of three hydrogens.
- `ch4f-so` and `ch4f-noso` return the same energy for every order of the
  methane hydrogens. The deposited code gives two energies, up to 0.12 kcal/mol
  apart on the product side of CH4 + F. The surfaces now use the handedness test
  of `ch4o98-2001`. The result differs from the deposited code for left-handed
  orders, and where carbon has passed through the plane of three hydrogens.
- `h3pluskbnn`, `h3pluskbnnd`, `h3plusuno` and `h3plusunod` return the ground
  state of H3+, the lowest eigenvalue of the 3x3 diabatic matrix that the
  deposited files give. They had returned the first diagonal element, whose
  energy changed when the third hydrogen was exchanged with another one. Forces
  and Hessian-vector products follow. The two KBNN surfaces return
  `POTLIBC_ERROR_NONFINITE_RESULT` at equilateral shapes with a side below 0.676
  bohr, where two states meet and the energy has no gradient.
- `nich4` gives the same energy, to 0.002 kcal/mol at the geometries of the
  deposit, for every order of the four hydrogens. Its bend term took three
  points by atom number, which is the wrong hand in about half of the
  combinations it averages, and the energy of the authors' along-surface saddle
  point changed by up to 0.83 kcal/mol. Both saddle points and both wells of
  CH3 + H keep their published energies. Intact CH4 does not: its energy falls
  by 0.011 kcal/mol far from the metal and by 0.037 adsorbed, and the largest
  force at the authors' free CH4 rises from 2e-6 to 6.9e-4 hartree/bohr. The
  result now differs from the deposited code.
- 51 surfaces of methane, ammonia, silane, germane and ethane reactions refuse
  the forces and Hessian-vector products where a bend angle is exactly 180
  degrees and the energy has a kink. The call returns
  `POTLIBC_ERROR_NONFINITE_RESULT`, whose message now says that no finite energy
  or derivative exists at the geometry. Before, it returned a force of one side,
  or products of up to 2e6, or an error, depending on the orientation. A call
  without forces returns the energy. The angles are H-X-H, and O-H-H, H-O-H,
  H-C-C and similar ones where the surface has a bend for them. `c2h7` and
  `c2h7pot5` have the same kink where a carbon lies in the plane of the other
  carbon and two of its hydrogens, as with a straight H-H-C. Shapes 1e-7 rad
  away from a kink are not affected.
- `nich4` returns the energy with two or more hydrogens at z = 0. Before, it
  often returned an error there. It also returns the forces, unless the energy
  has a kink at the shape.
- `ch4cn-2016` and `nh3cn` return the right Hessian-vector products for a
  straight H-C-N. The bend curvature was off by up to 0.01. `nh3cn` now takes
  180 degrees as the rest angle of H-C-N, where its source rounds pi to
  3.1415926. This changes its energies by up to about 1e-8 hartree.
- Hessian-vector products of `phsch3-*` and `phsh-aprp` at a flat ring equal the
  differences of the forces. They were off by up to 0.07 hartree/bohr^2, because
  the square of a distance that is zero at such a shape had lost its curvature.
  `phsh-aprp` also lost the turn of the S-H bond in some orientations of the flat
  molecule.
- The 30 surfaces whose files give a 2x2 diabatic matrix return their ground
  state, the lowest eigenvalue of that matrix. They had returned its first
  element U11, which describes the reactants. These are the LiFH, NaFH, NaH2,
  `mch-*` and `mxh-*` surfaces, `yrh-der`, `brh2so`, `brh2so2001` and `brh2secd`.
  Energies change most at the products: by up to 0.23 hartree for LiFH, 0.21 for
  NaFH and the models, and 0.09 for NaH2. The reaction energy of
  Li + HF -> LiF + H is now 0.006 hartree instead of 0.235 for `lifhj`. The BrH2
  surfaces are now zero at Br + H2, as their sources state, and were 0.0056
  hartree there. Forces and Hessian-vector products follow. Where the two states
  meet, as in NaH2 with both hydrogens at the same distance from Na, the call
  returns `POTLIBC_ERROR_NONFINITE_RESULT`.
- A Hessian-vector product is no longer NaN when a source takes the square root
  of a value below 1e-200, as the coupling of the `nah2-7` surfaces does.
- `nich4` has no energy steps where methane enters or leaves the range of the
  nickel. The energy of free CH4 rose by 9.9 kcal/mol with carbon 18.7 bohr
  above the surface and fell again at 16.7 bohr. The deposited code has these
  steps: it puts an atom with zero electron density 200 bohr from the surface,
  and one with a tiny density 20 bohr. potlibc uses 20 bohr for both.
- `soc-fh2o-nn` returns `POTLIBC_ERROR_DISCONTINUOUS` where its spin-orbit term
  has no torsion, as with a straight H-O-H. It returned success, though a small
  bend changes the energy by up to 0.21 kcal/mol, depending on the direction.
  It also does where F is equally far from both hydrogens and the energies of the
  two sides differ, as they can by 4e-5 hartree. Rounding had decided which one
  came back. Where only the forces differ, it returns the energy and refuses the
  force.
- `phoh-aprp`, `phsh-aprp` and the eight `phsch3` surfaces return the same error
  where a torsion of the ring is exactly 180 degrees and the energy jumps. The
  coupling of their states takes these torsions as numbers, and 180 degrees is also
  -180. The energy steps by up to 6e-3 hartree there at strongly bent rings, and by
  up to 2e-2 hartree for `phoh-aprp` with a stretched O-H bond. A flat molecule has
  no such step and keeps its energy and forces.
- 40 surfaces of methane, ammonia, silane and germane reactions return
  `POTLIBC_ERROR_DISCONTINUOUS` where three hydrogens are exactly in line and
  the central atom is beside that line. Their out-of-plane bend uses the plane of
  the three hydrogens, which does not exist there, and the energy has another
  limit from each side. Before, rounding decided the energy, and forces of more
  than 1e15 hartree/bohr came back as a success. With the central atom on the same
  line the energy has a limit, and it is returned. `ch52008`, `nich4`, `ch5j1`
  and `ch5j2` are among these surfaces.
- `c2h7` and `c2h7pot5` return the same error where a hydrogen is exactly in line
  with both carbons, because the torsion about the C-C bond has no value there.
  They also do with two hydrogens of the reacting methyl group (atoms 6 to 8)
  exactly in line with a point on the C-C bond, which takes the place of the
  third hydrogen in the out-of-plane bend.
- `c2h6f-rev2019` says where its energy or force jumps. Its C-H-F bend uses only
  the carbon and the hydrogen nearest to fluorine. With fluorine equally far from
  both carbons, or from two hydrogens with different bends, the call returns
  `POTLIBC_ERROR_DISCONTINUOUS`. With fluorine equally far from two hydrogens with
  the same bend, a call for a force returns `POTLIBC_ERROR_NONFINITE_RESULT`.
  Before, the order of the atoms picked one side, and the call succeeded. All
  other shapes keep their values.
- Hessian-vector products of surfaces with more than three atoms are right where
  three atoms lie on a line or four in a plane. About 35 surfaces, most of them
  for CH4 or NH3 with a fourth atom, had divided by the sine of the angle there and
  returned products of up to 1e28 hartree/bohr^2, or had lost the curvature of a
  term, as `ch3nh2` and `c2h7` did. At a kink, or where the forces at the shape
  are far from those next to it, the call returns `POTLIBC_ERROR_NO_CURVATURE`,
  where it had returned a number.
- `brh2dim3c`, `brh2dim3c2001` and `clh2dim3c` keep all elements of their matrix
  when the atoms are nearly on a line. The deposit sets three of them to zero
  there. This left an energy step of up to 3e-4 hartree about 0.001 bohr from the
  line, an energy that depended on the order of the two hydrogens, and products
  that followed the surface on one side of the step or on the other.
- `ch5j1` and `ch5j2` return one energy for every order of hydrogens 2, 3 and 4,
  and when the incoming hydrogen trades places with a hydrogen of methane. The
  deposited code expects one handedness of methane and never tests it, which
  raised the H + CH4 saddle point by 0.93 kcal/mol for the other hand. Its
  out-of-plane term also took the coordinates in the order of the caller. With
  the incoming hydrogen as atom 1, the reactants were 5.9 kcal/mol too high. The
  surfaces now take the hand from carbon, as `ch5jg2001` does. The result differs
  from the deposited code for these orders, and where carbon has passed through
  the plane of hydrogens 2, 3 and 4. The force on carbon jumps at that plane, and
  is refused exactly in it.
- `ch5j1` and `ch5j2` return `POTLIBC_ERROR_DISCONTINUOUS` where the two
  hydrogens farthest from carbon are equally far from it and the energy jumps, by
  up to 12 kcal/mol. The source takes the farthest hydrogen as the incoming one,
  and before, the call returned the energy of one of the two choices.
- The energy of `ch5jg2`, `ch5jg2001` and `ch5jg2008` no longer jumps where
  carbon passes through the plane of three methane hydrogens, or where an H-C-H
  angle is straight. The deposited code tests the handedness of one group of
  three hydrogens for all four. Its energy jumps by up to 3 kcal/mol when carbon
  crosses CH3 near H2, and by up to 11 at a straight H-C-H angle. The surfaces
  now test each group, as `ch4o98-2001` does. Past the plane of three hydrogens
  this changes the energy by up to 4 kcal/mol for shapes less than 20 kcal/mol
  above CH4 + H, and by up to 14 for shapes less than 100 above. The force on
  carbon still jumps there, and is refused exactly in the plane.
- 23 more surfaces return `POTLIBC_ERROR_DISCONTINUOUS` where three atoms are
  exactly in line and the energy has another limit from each side: the eight
  `phsch3` surfaces, `phsh-aprp`, `phoh-aprp`, `ch3nh2`, `h2o2`, `nh3code1`,
  `nh3code2`, `c2h6cl-rev2019`, `c2h6f-rev2019`, `c2h6h-rev2019`, `c2h6o-v2020`
  and `c2h6oh-v2020`, and `nah25f`, `nah25f2001`, `nah25g` and `nah25g2001` with
  Na halfway between the hydrogens. Their sources take a torsion, a normal or an
  axis from atoms in line, where it does not exist. Before, rounding decided the
  energy, and forces of up to 9e16 hartree/bohr came back as a success. Where all
  sides have the same limit, the energy and the forces are now that limit. For
  `nh3code1` and `nh3code2` this compares 17 sides instead of 4, because with one
  atom about 14 bohr away the energy can differ in a few degrees around the line
  only.
- A cosine that rounding takes past 1 or -1 counts as 1 or -1 in an inverse
  cosine, and a call for the energy alone returns the energy there. Some shapes
  with atoms in line had no energy in one orientation and an energy in another,
  for example `ch3nh2` and `nh3code1` with a straight H-C-H or H-N-H angle.
- 35 surfaces of methane, ammonia, silane and germane reactions refuse the forces
  and Hessian-vector products where the central atom lies exactly in the plane of
  three hydrogens and the force jumps, as in a flat CH3 near another molecule.
  The call returns `POTLIBC_ERROR_NONFINITE_RESULT`. Before, 30 of them returned
  the force of one side, although the two sides differ by up to 0.2 hartree/bohr.
  The energy is still returned. A free flat CH3 whose bonds do not have their
  rest length can be refused too. The accuracy page lists the surfaces.
- 14 surfaces, among them `h3dmbe`, `nafh2d`, `oh2m3n` and `oh2pol`, no longer
  write messages of their source to the output of the calling program.
- The forces and Hessian-vector products of `clh2dima` are right with Cl or one
  hydrogen far away. From 35 bohr on, about 4 in 1000 shapes had a force that was
  off by more than 1e-6 hartree/bohr, in one case by 0.5. The coupling of the two
  H-Cl states and the eigenvalue routine of the source lose their digits there.
  Both keep them now. `clh2dims` has the same eigenvalue routine and also gets its
  forces from LAPACK. No energy changes by more than 4e-15 hartree.

## [0.2.2] - 2026-11-22

### Fixed

- `ch52008` is compiled with `-ffp-contract=off` as well as `-O3`. CBE energy,
  force, HVP and gradient-jet values are an IEEE bit contract with the
  reference kernel. The default `-ffp-contract=fast` forms fused multiply-adds
  when the compiler targets an FMA ISA, such as x86-64-v3, and those fused
  operations disagree with the reference bits.

## [0.2.1] - 2026-11-21

### Fixed

- Every math-using C test now links `libm`, which `tests/meson.build` looks up
  once and keeps optional. The symmetric `dual2` Hessian test did not link it
  at all, so it could fail to link on toolchains where `libm` is a separate
  library.
- The docs linkcheck ignores `iopscience.iop.org` and sets
  `linkcheck_timeout = 20` and `linkcheck_retries = 2`, so a slow host or a
  transient network error no longer fails the build.
- The documented total in `docs/source/accuracy.rst` is 403 of 403 Meson tests
  (previously 400), with 387 of 387 per-surface dual consistency cases.
- `tools/validate_generated_surfaces.py` compiles `dual2_mod` and `jet3_mod`
  and links each generated surface plugin to the modules that its `use`
  statements name, instead of always linking `dual2_mod`. `ch52008` uses
  `jet3_mod` in its generated source, utility, and adapter, so it did not
  compile before. This change shipped in 0.2.0 but was missing from the 0.2.0
  notes.

## [0.2.0] - 2026-11-21

### Added

- `potlibc_gradient_jet()` and `POTLIBC_CAP_GRADIENT_JET`: the first three
  directional derivatives of the CBE (`ch52008`) analytic gradient, laid out
  as `[order][count][3 * atom_count]`, with a `potlibc_jet_report` of the jet
  operation count and the scale for an operation-count roundoff estimate.
  Other surfaces return `POTLIBC_ERROR_UNSUPPORTED`. The new status
  `POTLIBC_ERROR_JET_ORDER` is appended to the enum.
- `jet3_mod`, a third-order forward-mode jet, and a generated `jet3` variant of
  the CH5 surface. Tests pin its bits, operation count and scale against the
  standalone CBE kernel, check each order against a Richardson-extrapolated
  finite difference of the lower orders, require that a 1e-5 relative error in
  an order-3 component is detected, and pin integer powers at zero.

### Fixed

- The files that `docs/generate_surface_catalog.py` and `tools/catalog.py`
  generate carry valid SPDX headers. The copyright text and the license
  expression each sit on their own line, so the license reads
  `BSD-3-Clause` instead of including Python string quotes.

## [0.1.1] - 2026-11-20

### Fixed

- Preserved the LSTH and ALC auxiliary-barrier Hessian on their symmetric
  coordinate planes by squaring the signed permutation factor before applying
  its absolute-value convention to odd powers.
- Mixed scalar and dual `min` and `max` keep a constant bound, and a zero
  derivative, when the primal values tie. This includes a dual argument
  followed by a real or integer bound.
- The following adapters now return native Bohr and Hartree values instead
  of the v0.1.0 behavior: `n3pes`, `o3pes`, `o4pes`, `c2h7`,
  `c2h7pot5`, `no2-2ap-pip-nn`, `no2-4ap-pip-nn`, `no2-6ap-pip-nn`,
  `fh2o-pipnn`, `soc-fh2o-nn`, `ho3-pes`, `h3o2-pipnn`, `pes-h3cl`, and
  `ch3nh2`.
- Conversion uses shared constants from `tools/generate_surface.py`:
  Bohr coordinates are multiplied by `BOHR_TO_ANGSTROM` before the
  deposited routine runs, kcal/mol energies are divided by
  `KCAL_PER_HARTREE`, and eV energies are divided by `EV_PER_HARTREE`.
  `ch3nh2` applies only the coordinate conversion because its deposited
  routine already returns Hartree.
- `pes-shell` forwards Bohr coordinates directly to `f` instead of
  multiplying by `BOHR_TO_ANGSTROM`, because `pes_shell.f90` uses
  `a0 = 2.d0` Bohr (`test.f90` divides input Angstrom coordinates by
  `auang` before calling `f`) and already returns Hartree energies and
  Hartree/Bohr gradients.
- The public header, README, and user guide now match the implementation.
  `POTLIBC_ERROR_INVALID_SURFACE_ID` is a syntax and path check. A well
  formed identifier with no loadable plugin returns
  `POTLIBC_ERROR_SURFACE_UNAVAILABLE`. `potlibc_create_sized` rejects a
  zero atom count with `POTLIBC_ERROR_INVALID_ATOM_COUNT`. The consistency
  test uses `potlibc_energy_directional_derivative()` as the force oracle.
  CBE (`ch52008`) does not restore a writable data snapshot. Documented
  compiler flags match `meson.build`, and `test-tsan` exists only when the
  compiler accepts `-fsanitize=thread` at compile time and at link time.
  The regression suite count is 400.

## [0.1.0] - 2026-11-18

### Added

- Vendored the PotLib 2023 surface deposit verbatim, with a recorded
  SHA-256 digest for every vendor file.
- A stable C ABI (`potlibc_create`, `potlibc_create_sized`,
  `potlibc_evaluate`, `potlibc_energy_directional_derivative`,
  `potlibc_hessian_vector_product`, `potlibc_destroy`) and the Meson build
  that generates one isolated plugin per catalog surface.
- Generated per-surface Fortran adapters, parameter data, and a
  mixed-forward-dual implementation so every surface exposes energy,
  analytic forces, and an analytic Hessian-vector product without forming
  a dense Hessian.
- A parity and parallel-isolation test suite, runnable C documentation
  examples, and a Sphinx and Doxygen user and API guide covering
  provenance, generated-source design, accuracy, and the full surface
  catalog.
- A documentation link check and a DOI resolution check, run alongside the
  existing warnings-as-errors documentation build and regression suite.

### Changed

- Enriched surface catalog metadata and recognized additional vendor
  header variants when extracting each surface's formula, coordinates,
  reference, and DOIs.

### Fixed

- Linked the C API test against `libm` so Meson builds it without a
  missing symbol on toolchains that do not link it implicitly.
- Derived each surface's internal-coordinate ordering and metadata
  directly from its declared interface family instead of a shared
  default, and honored the per-surface triatomic internal-coordinate
  order this requires.
- Replaced the GitHub Pages workflow's unresolvable pinned action
  references, which had been silently failing every deployment to
  `main`, with the actions' real release commits.
- Corrected the test count documented for the regression suite, which had
  fallen out of date after two triatomic internal-coordinate tests were
  added.
