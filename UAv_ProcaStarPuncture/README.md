# Proca star and Bowen–York puncture

This thorn reads the static, odd-parity, axisymmetric Proca-star tables used by
`UAv_IDBHProcaHair` and provides their matter contribution to the Hamiltonian
equation solved by the **UAvThorns** version of `TwoPunctures`.  It then sets
the real and imaginary fields in `ComplexProcaBase`.  The black hole has the
usual Bowen–York bare mass, momentum, and spin; the star's position and axis
are independently configurable.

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
input family is supported. The star has no independent boost parameter. The
construction fixes the complex phase so that the spatial potential is real and
the electric field and scalar potential are imaginary at the initial time.
Those fields have zero total matter momentum density; it is in this restricted
case that the analytic Bowen–York tensor solves the momentum constraints.
The black hole may have arbitrary momentum and spin. The input field is not
attenuated at the puncture; the resulting regular correction need not be
smooth there, so spectral convergence must be assessed rather than assumed.

The sample parameter file is deliberately a short, coarse **demonstration**,
not a validated production simulation. In particular it has no mesh refinement
and a nearby outer boundary. Use grid, spectral, outer-boundary, and puncture
mask convergence studies and measure the apparent horizon before using data
for research. A small Newton residual alone does not establish accuracy.

## Construction and conventions

For `gamma_ij = psi^4 delta_ij`, choose `K = 0` and
`K_ij = psi^-2 Abar_ij`, with `Abar_ij` the single-puncture Bowen–York tensor.
From the tabulated star we retain `A_i`, the electric density
`Ebar^i = sqrt(gamma_star) E_star^i`, and the scalar density
`Phibar = sqrt(gamma_star) Aphi_star`. Their spatial orientation and centre
are transformed with the star. The original, generally non-flat metric is
used to construct those densities but is not the final conformal metric.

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
          + mu^2 Phibar^2 psi^-7 + mu^2 |A|^2 psi ] = 0.
```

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
and spin must be zero. `ADMBase::metric_type` must be `physical`.

`TwoPunctures::use_uav_proca_source = yes` enables the source and analytic
Jacobian. The solve aborts if its spectral residual exceeds `Newton_tol`;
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

The included parameter file built and completed four RK4 iterations with the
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

To repeat a masked comparison, enable 3D ASCII output as noted in the example,
run a single initial slice at each resolution, and use e.g.

```
python3 test/constraint_norm.py --center 2.125 0 0 --radius 1.5 --box 3 run/hc.xyz.asc run/gauss2.xyz.asc
```

The script expects files containing a single iteration and refinement level;
it should not be used directly on overlapping AMR levels.
