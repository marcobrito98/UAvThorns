# Proca star and Bowen–York puncture

This thorn reads the static, odd-parity, axisymmetric Proca-star tables used by
`UAv_IDBHProcaHair`, optionally boosts the complex star, and supplies its
matter sources to the **UAvThorns** version of `TwoPunctures`. It then sets
the real and imaginary fields in `ComplexProcaBase`. The black hole has the
usual Bowen–York bare mass, momentum, and spin; the star's position, axis,
and coordinate velocity are independently configurable.

## Scope and limitations

The conformal metric is flat and the slice is maximal. The tabulated star has
two distinct spatial metric functions, so the exact isolated-star geometry
cannot be recovered by this construction, even when the black-hole mass is
zero. For the supplied `0.82.dat`, the largest difference `|F2-F1|` is
approximately 0.0263; the corresponding azimuthal-to-meridional spatial metric
ratio differs from unity by up to 5.1%. The constraint solve also changes the
physical electric field and scalar potential. Thus this creates a
constraint-solved **approximation** to the supplied star, not its exact
non-conformally-flat equilibrium solution. The star can subsequently adjust
and emit transients. Its mass, charge, and density profile should be measured
again rather than assumed to equal the isolated solution's values.

Only the stationary, nonrotating (`m=0`, `W=H3=0`), odd-equatorial-parity
input family is supported. In the star's rest frame the construction fixes
the complex phase so that the spatial potential is real and the electric
field and scalar potential are imaginary at the initial time. A nonzero
`boost_velocity` transforms the full four-potential, field strength, and seed
metric, including the spatially varying complex phase. A boosted star carries
matter momentum, so it requires the momentum-constraint solve described below.
The requested boost must have magnitude below one and the transformed initial
slice must be spacelike in the isolated-star metric; otherwise the run aborts.
The input field is not
attenuated at the puncture; the resulting regular correction need not be
smooth there, so spectral convergence must be assessed rather than assumed.
The boost is the coordinate velocity used to transform the seed in the
asymptotically Cartesian frame, not the star's measured momentum. The final
metric, lapse and shift differ from the boosted isolated-star values, so the
star's subsequent coordinate velocity need not equal this input. Neither
the velocity nor the black hole's Bowen–York momentum automatically gives
zero total ADM momentum or a quasi-circular orbit.

The sample parameter file is deliberately a short, coarse **demonstration**,
not a validated production simulation. In particular it has no mesh refinement
and a nearby outer boundary. Use grid, spectral, outer-boundary, and puncture
mask convergence studies and measure the apparent horizon before using data
for research. A small Newton residual alone does not establish accuracy.

## Construction and conventions

For `gamma_ij = psi^4 delta_ij`, choose `K = 0` and
`K_ij = psi^-2 Abar_ij`, where `Abar_ij = Abar_BY_ij + (L W)_ij`.
The Bowen–York part describes the puncture; the longitudinal part is
determined by the star's momentum density. From the translated, rotated,
and optionally boosted star we retain `A_i`, the electric density
`Ebar^i = sqrt(gamma_seed) E_seed^i`, and the scalar density
`Phibar = sqrt(gamma_seed) Aphi_seed`. The generally non-flat seed metric
is used to construct those densities but is not the final conformal metric.

The physical matter fields are

```
A_i   = A_i,star
E^i   = psi^-6 Ebar^i
Aphi  = psi^-6 Phibar
```

applied separately to the real and imaginary parts. Consequently, in the
conventions of `ComplexProcaEvolve`, the Proca constraint is
`div_flat(Ebar) + mu^2 Phibar = 0` and is preserved by the rescaling, up to
errors in the tabulated solution and its interpolation. The source and its
analytic Jacobian supplied to TwoPunctures give

```
Delta psi + (Abar_ij Abar^ij) / (8 psi^7)
  + 1/4 [ (|Ebar|^2 + |curl A|^2) psi^-3
          + mu^2 |Phibar|^2 psi^-7 + mu^2 |A|^2 psi ] = 0.
```

The momentum equations in the same flat conformal metric are

```
(L W)^ij = d^i W^j + d^j W^i - (2/3) delta^ij d_k W^k
Delta W^i + (1/3) d^i d_j W^j = 8 pi psi^10 j^i
8 pi psi^10 j^i = 2 Re[(Ebar x Bbar*)^i + mu^2 Phibar A_i*],
```

where `Bbar = curl A`. With these matter variables the right-hand side is
independent of `psi`; the momentum equation is linear, although the current
implementation solves it together with the Hamiltonian equation. For zero
boost the matter momentum vanishes and the original scalar solve remains the
default. The vector correction is added to the Bowen–York curvature both in
the Hamiltonian equation and on the evolution grid. The boosted solve has
four spectral unknowns instead of one and can require substantially more
initialization time and memory.

The electric, magnetic, and mass terms match the `1/(8 pi)` energy-density
normalization in `ComplexProcaEvolve`. The conformal scaling follows the
Einstein–Proca phase-space construction described by [Isenberg and
Maxwell](https://arxiv.org/abs/2106.15027); the puncture and Bowen–York
conventions follow [TwoPunctures_BBHSF](https://www.einsteintoolkit.org/thornguide/Scalar/TwoPunctures_BBHSF/documentation.html).

The table must contain ten columns `x theta F1 F2 F0 W H1 H2 H3 V`, with
uniform `x` and `theta`, radial index fastest, `0 <= x <= 1` and
`0 <= theta <= pi/2`. Blank lines are optional. `x = mu*r/(c+mu*r)`;
`compactification` sets `c` and `omega` is the dimensionless frequency
`omega_physical/mu`, matching the existing star reader. The supplied table
contains 1600 by 60 points, even though the example in the notes describes a
401 by 60 table; the reader determines both dimensions from the file.
`normalization_Tmunu` has the same 0/1/2 meanings as in `UAv_IDBHProcaHair`.

## Build and run

Add both `UAvThorns/TwoPunctures` and `UAvThorns/UAv_ProcaStarPuncture` to the
configuration's thorn list and rebuild Cactus. The new thorn relies on the
small optional nonlinear-source hook added to **this repository's**
`TwoPunctures`; another implementation with the same thorn name does not
provide that hook. If this Cactus checkout uses symlinks in `arrangements/`,
ensure the new thorn also has an arrangement symlink to its repository
directory. The example uses the user's provided data path; change
`UAv_ProcaStarPuncture::star_file` if the table is elsewhere.

After rebuilding, run for example:

```
./exe/cactus_<configuration> arrangements/UAvThorns/UAv_ProcaStarPuncture/par/proca_star_puncture.par
```

The example's black hole is at `(2.125, 0, 0)` and the star is at `(-2, 0,
0)`. With `swap_xz = no`, the black-hole location is
`center_offset + (par_b, 0, 0)`; `star_center` is in the simulation's
Cartesian coordinates. `axis_theta` and `axis_phi` specify the star axis in
radians in the simulation frame. The first puncture's mass is a **bare mass**,
and `par_P_plus`/`par_S_plus` are Bowen–York parameters, not automatically
the final measured horizon quantities. The second puncture's mass, momentum,
and spin must be zero. Use `ADMBase::metric_type = physical`. The default
`TwoPunctures::give_bare_mass = yes` uses the bare mass directly. To target
the plus puncture's internal-end ADM mass in one run instead, use e.g.:

```ini
TwoPunctures::give_bare_mass = no
TwoPunctures::target_M_plus  = 0.5
TwoPunctures::par_m_plus     = 0.5  # initial guess
TwoPunctures::par_m_minus    = 0
TwoPunctures::target_M_minus = 0
```

Only the plus bare mass is adjusted. The reported `Puncture 1 ADM mass`
must agree with the requested value to `TwoPunctures::adm_tol` (absolute);
this is not a target for the horizon mass or the binary's total ADM mass.

`TwoPunctures::use_uav_proca_source = yes` enables the source and analytic
Jacobian. To give the star a velocity, additionally set, for example,

```
TwoPunctures::solve_momentum_constraint = yes
UAv_ProcaStarPuncture::boost_velocity[1] = -0.08
```

The short `par/proca_star_puncture_boost.par` illustrates this setup; its
velocity and black-hole momentum are not an orbit prescription. The default
velocity is zero, so existing unboosted parameter files remain valid. External
initial guesses are not supported with the momentum solve. The solve aborts
if its weighted spectral residual exceeds `Newton_tol`;
increase the iteration limit or adjust the initial configuration if it fails.
`UAv_ProcaStarPuncture::gauss1` and `gauss2` are fourth-order physical Gauss
residuals calculated at analysis times. They are zero-filled outside the
local interior and require at least two ghost zones. The sample outputs the
energy density, lapse, and both McLachlan's and Lean's Hamiltonian constraints
as 1D and 2D HDF5 slices. The HDF5 and scalar reduction interval is 128
iterations, so the four-iteration demonstration only writes the initial slice;
reduce those intervals or run for longer to get a time series. For meaningful
constraint norms, exclude a region around the puncture and account for physical
and refinement boundaries.

## Checks performed

The standalone test below checks input parsing, the seed Gauss constraint,
the magnetic curl against independent finite differences, arbitrary axis
rotations, and the nonlinear source Jacobian for `mu=1` and `mu=1.5702`:

```
gcc -std=c99 -O2 -Wall -Wextra -Werror src/star_data.c test/star_data_test.c -lm -o /tmp/star_data_test
/tmp/star_data_test /path/to/0.82.dat
```

Boosted-field checks use an analytic flat-space Proca solution, a constant
non-Minkowski seed metric, finite-difference Gauss and curl checks, and an
optional check of the supplied `0.82.dat` table:

```
gcc -std=c99 -O2 -Wall -Wextra -Werror src/star_data.c test/boost_test.c -lm -o /tmp/proca_boost_test
/tmp/proca_boost_test /path/to/0.82.dat
```

`test/proca_boost_tests.ipynb` runs these checks and sets up single-grid
boosted convergence runs, including the momentum constraint and both Gauss
components. Edit its paths and grid settings before running it.

For the unboosted case, the demonstration parameter file completed four RK4 iterations with the
supplied data, tilted star, and nonzero black-hole momentum and spin. Its
24 x 24 x 16 spectral solve reached a residual of `4.88e-9`; a zero-black-hole
star-only solve also converged. An intentionally disabled Newton iteration
was verified to abort rather than return unconverged data.
With the optional source disabled, the existing TwoPunctures vacuum test
reproduced 85 reference output files with a maximum scaled numerical
difference of approximately `5e-13`.

For an initial-data check, within `|x|, |y|, |z| < 3` and outside a radius
1.5 sphere about the puncture, the RMS Gauss residuals were `5.95e-4`,
`4.44e-5`, and `2.87e-6` at spacings 0.5, 0.25, and 0.125. The independent
Lean Hamiltonian RMS values were `1.18e-3`, `5.84e-5`, and `1.31e-5` at the
same spacings with 24 x 24 x 16 spectral points. At spacing 0.125, increasing
the spectral grid to 36 x 36 x 24 reduced the Hamiltonian RMS to `3.58e-6`
and its masked maximum from `8.15e-4` to `4.90e-5`. These are limited test
cases, not a proof of convergence for other configurations.

For a boosted initial slice with the supplied table, velocity
`(0.04, -0.08, 0.03)`, and 24 x 24 x 16 spectral points, the Lean Hamiltonian
RMS was `1.42e-3`, `7.17e-5`, and `1.73e-5` at spacings 0.5, 0.25, and
0.125. The corresponding vector momentum-constraint RMS was `5.60e-4`,
`2.77e-5`, and `2.08e-6`. These use `|x|, |y|, |z| < 2.5` and exclude a
radius 1.5 sphere about `(2.125, 0, 0)`; the fine run had a different outer
grid boundary, outside that comparison region. A surface-flux check on the
`[-2.5, 2.5]^3` box agreed with the enclosed matter momentum source within
0.2% on the 0.25 grid. The boosted example also completed four RK4 steps,
and the zero-boost data matched the previous executable in the compared
grid outputs. A two-process boosted initial slice and a small two-level
ML_BSSN run with both trackers for four iterations also completed; tracker
outputs were finite. These checks do not establish production or orbital
accuracy.

At the zero-mass second focus, the vector curvature interpolation uses a
symmetric estimate of the smooth Cartesian limit, avoiding an ambiguous
angular coordinate when a grid point lies exactly on the focus. Spectral
and grid convergence around that point should still be checked.

To repeat a masked comparison, enable 3D ASCII output as noted in the example,
keep `IOASCII::one_file_per_group = yes`, run a single initial slice at each
resolution, and use e.g.

```
python3 test/constraint_norm.py --center 2.125 0 0 --radius 1.5 --box 2.5 \
  run/leanbssnmol-ham.xyz.asc run/leanbssnmol-mom.xyz.asc \
  run/uav_procastarpuncture-gauss1.xyz.asc run/uav_procastarpuncture-gauss2.xyz.asc
```

For vector groups the script reports the RMS and maximum Euclidean magnitude.
It expects files containing a single iteration and refinement level; it
should not be used directly on overlapping AMR levels. Test it with
`python3 test/test_constraint_norm.py`.
