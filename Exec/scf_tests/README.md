# Self-consistent field tests

[stars](stars) initializes one or more stars from a list of masses and checks
the equilibrium in C++. The [analysis scripts](analysis) compare the results
on different grids, plot density slices at initialization, and measure how
much the stars move when Castro advances the solution.

Run the commands below from `Exec/scf_tests`. They use serial LLVM builds
with separate build directories for each dimension and equation of state.
The analysis scripts require NumPy, Matplotlib and yt.

See the [SCF guide](../../Docs/source/self_consistent_field.rst) for solver
requirements. To run the full suite, skip to the [equilibrium comparisons](#run-the-equilibrium-comparisons)
after building the Helmholtz executable below.

## Start with a spherical white dwarf

Build the 3D Helmholtz problem and run the spherical reference check on a
uniform grid. The executable stops after initialization.

```sh
make -C stars -j4 COMP=llvm USE_MPI=FALSE EOS_DIR=helmholtz TMP_BUILD_DIR=tmp_build_dir/helm executable=CastroHelm.ex
(cd stars && ./CastroHelm.ex inputs_helm_nonrotating.test "amr.n_cell=32 32 32" amr.max_level=0 castro.scf_relax_tol=1.e-6)
```

The [test](stars/Prob.cpp) automatically checks each converged model. For a spherical Helmholtz model the test integrates
hydrostatic balance using the EOS pressure derivative at fixed temperature.
For an index-one polytrope it uses the analytic Lane-Emden mass and radius.
The relative errors in mass and radius and the virial error must each be
below 1%. Rotating models check the virial error, period, kinetic energy,
and gravitational binding energy.

Repeat with `"amr.n_cell=64 64 64"` to check convergence. For an
index-one polytrope, use the polytrope executable built below and append
`eos.polytrope_gamma=2 eos.polytrope_K=4.249e10` to the same command.

## Choose the initial configuration

Each entry in `problem.mass` gives a stellar mass in solar units. The
test starts each star from an index-one polytrope of radius $10^9$ cm.
It normalizes the sampled density on the base grid and gives child cells
the parent density to preserve the initial mass. SCF determines the final
central densities, shapes and radii.

- [Nonrotating star](stars/inputs_helm_nonrotating) uses `castro.do_rotation=0`.
- [Rotating star](stars/inputs_helm_rotating) uses `castro.rotational_period` in seconds.
- [Multiple stars](stars/inputs_helm_multiple) places the masses in cyclic
  order about the barycenter. The first star starts on the negative x axis
  for rotation about z. The default input gives four unequal masses.
  To put equal masses at opposite corners of a rhombus, use the second
  command below.

```sh
(cd stars && ./CastroHelm.ex inputs_helm_rotating problem.mass=0.45 castro.rotational_period=65 max_step=0)
(cd stars && ./CastroHelm.ex inputs_helm_multiple "problem.mass=0.90 0.60 0.90 0.60" castro.rotational_period=60 max_step=0)
```

All stars share one period and rotate synchronously in a plane through
the barycenter. This excludes hierarchical systems with different orbital
periods. Use a centered 3D Cartesian domain. The build parameter
`SCF_MAX_STARS` sets the capacity of the orbital matrix and the array
of positions captured by GPU kernels. It defaults to 8. Rebuild after
changing it.

## Run the equilibrium comparisons

### Three-dimensional tests

Build the Helmholtz executable above first. The full suite also uses the
polytrope and the existing [binary problem](../science/wdmerger) with
its [standard inputs](../science/wdmerger/inputs).

```sh
make -C stars -j4 COMP=llvm USE_MPI=FALSE EOS_DIR=polytrope TMP_BUILD_DIR=tmp_build_dir/poly executable=CastroPoly.ex
make -C ../science/wdmerger -j4 COMP=llvm USE_MPI=FALSE executable=CastroBinary.ex
python analysis/run_scf.py results --stars stars/CastroHelm.ex --polytrope stars/CastroPoly.ex --wdmerger ../science/wdmerger/CastroBinary.ex
```

Choose a fresh output directory each time. The script runs the spherical
reference tests, stationary and rotating stars, four corotating systems,
and two detached binaries at two AMR resolutions. All runs use at most
96 cells per side at the finest resolution. The binary comparison uses
a blocking factor of 8 so both 40 and 48 base cells fit. Each case keeps
its inputs, log and diagnostic files. The script writes density slices
and `equilibrium.csv` with dimensionless errors expressed as fractions.

Use `--jobs 2` to run two cases concurrently. Add `--orbit` to evolve
the 31 s binary for a quarter orbit (7.75 s) from spherical and SCF
initial conditions on a uniform 48³ grid.
This takes substantially longer than initialization alone. The script
writes `orbit.csv` and `orbit.png` with changes in separation, orbital
phase and peak density. To regenerate the tables and plots from existing
runs, use `python analysis/run_scf.py results --analyze-only`, adding
`--orbit` if the evolution runs are available.

The binary runs set `problem.roche_radius_factor=-1` to use the specified
period. Both stars must have uniform composition, and the orbit must be
circular with zero initial phase. The solver measures masses from the
initial grid. The usual binary diagnostics measure the relaxed centers
and Roche radii. The optional inspiral driving force retains the Keplerian
separation as its reference.

### Axisymmetric single stars

For a single star, build `Exec/scf_tests/stars` with `DIM=2`. The
stationary and rotating inputs select cylindrical $(R,z)$ coordinates
and put the symmetry axis at $R=0$. Each cell represents an annulus
of volume $2\pi R\,\Delta R\,\Delta z$. Castro sets the rotation
axis along $z$, so the centrifugal potential is
$-\Omega^2 R^2/2$. Detached stars orbiting one another require 3D.

Use half as many radial as axial cells to match the 3D cell spacing.
These commands run the eight R-Z comparisons.

```sh
make -C stars -j4 DIM=2 COMP=llvm USE_MPI=FALSE EOS_DIR=helmholtz TMP_BUILD_DIR=tmp_build_dir/rz executable=CastroHelmRZ.ex
make -C stars -j4 DIM=2 COMP=llvm USE_MPI=FALSE EOS_DIR=polytrope TMP_BUILD_DIR=tmp_build_dir/rzpoly executable=CastroPolyRZ.ex
python analysis/run_scf.py results_rz --rz --stars stars/CastroHelmRZ.ex --polytrope stars/CastroPolyRZ.ex
```

The `--rz` option selects the single-star cases and plots the radial
half-plane. Rows with the same case name in the two CSV files have the
same cell spacing. Compare the volume-equivalent radius, peak density
and rotational kinetic energy in cgs units for the rotating models.

### Plot individual models

The comparison script generates the slices automatically. For custom
runs, set `max_step=0`, `amr.plot_files_output=1` and `amr.plot_int=1`.
For example, plot the orbital plane of a single configuration or compare
the two 31 s binaries from the 3D suite in a meridional plane.

```sh
python analysis/scf_slices.py --stars results/quad/plt00000
python analysis/scf_slices.py --binary results/binary31_40/plt00000 results/binary31_48/plt00000 --meridional --width-fraction 0.8
```

Use `--labels` for panel labels and `--axis` for the rotation axis.
Use `--stationary` and `--rotating` with two plotfiles each to compare single
stars. Check AMR coverage near the surface when interpreting a protrusion.
The Poisson boundary buffer can clear refinement tags even above the
density threshold.

## Does the model stay at rest?

Compare the two initializations at each resolution. As the mesh is
refined, a stationary solution should show decreasing acceleration
and decreasing density changes over a fixed physical time. Convergence
of the SCF iteration alone does not establish either property.

### First timestep

Choose a fresh output directory for each command. The script reads the
initial and first-step plotfiles with yt.

```sh
python analysis/scf_convergence.py spin_step --rz --exe stars/CastroHelmRZ.ex --one-step
python analysis/scf_convergence.py binary_step --exe ../science/wdmerger/CastroBinary.ex --one-step
```

The first-step binary sweep uses 48 through 96 cells per side in
increments of eight. The quarter-orbit sweep uses 48, 56 and 64.
Use `--cells 64 --cfl-factor 0.5` or `--cells 64 --cfl-factor 0.25`
to check timestep sensitivity. Keep both plotfiles for each run to
repeat the analysis with `--one-step --analyze-only`.

For these initially stationary models, compute the acceleration in each
cell from the velocity change divided by the actual timestep. Weight each
cell by its initial mass above ambient, including the annular volume
factor in R-Z. For each star subtract its mean acceleration vector and
plot the RMS magnitude of the remaining acceleration over all stellar
material. This measures internal readjustment in both studies. Only the
axial component contributes to the mean vector in axisymmetry.

For the equal-mass binary, split the domain at the plane halfway between
the stars. The second panel shows the mass-weighted RMS magnitude of
the two stellar mean accelerations. This separates motion of the stars
as a whole from their internal readjustment.

For the spherical control, pressure and gravity balance in isolation.
Starting it in the rotating frame leaves a centrifugal acceleration
$\Omega^2 R$ at cylindrical radius $R$. The dashed curve shows
$\Omega^2\sqrt{\langle R^2\rangle_M}$ computed from each initial
spherical profile. This acceleration persists under refinement. A star
initialized in rotational equilibrium should approach zero acceleration.

The CSV reports total, bulk and internal RMS accelerations in
$\mathrm{cm}\,\mathrm{s}^{-2}$. It also reports the volume integral
of the absolute density change divided by the initial mass above ambient
and timestep, in percent per second. This finite-step response depends
on the CFL number. Compare matched runs at the same resolution and CFL.

For the extended binary sweep, append
`--cells 48 56 64 72 80 88 96 112 128 160` to the binary command.

### Evolution over a fixed fraction of a period

```sh
python analysis/scf_convergence.py spin --rz --exe stars/CastroHelmRZ.ex --jobs 2
python analysis/scf_convergence.py orbit --exe ../science/wdmerger/CastroBinary.ex --jobs 2
```

The default comparison window $T$ is one quarter of the rotational
period. Use `--fraction 1` for a full period. The same number of steps
would cover different physical times on different grids.

The axisymmetric study follows a 0.45 solar mass star. Both
initial conditions come from SCF at fixed mass, temperature and
composition. One is spherical and the other includes rotation. Both
restart at time zero with the same 50 s rotation period and zero velocity
in the rotating frame. The plot shows the mean absolute rate of change
of the maximum density, in percent of its initial value per second.

$$
A_\rho = \frac{100}{T\rho_{\rm max}(0)}
\sum_{j=1}^{N} |\rho_{\rm max}(t_j)-\rho_{\rm max}(t_{j-1})|,
\qquad t_j = jT/N.
$$

Interpolate the step diagnostics to $N=32$ equal intervals to compare
the same time scales even when the timestep changes. Use `--intervals`
to check sensitivity to the sampling cadence. Taking the absolute value
before summing counts both expansion and contraction. This measures
internal readjustment and is insensitive to shape changes that preserve
the peak density.

The binary study follows two 0.90 solar mass stars in a 31 s orbit, starting
from either two spherical models or a joint SCF solution. The sponge
and dynamical relaxation are disabled. Let $\mathbf{d}$ point from
the primary to the secondary center of mass in the rotating frame. The
plot measures $|\mathbf{d}(T)-\mathbf{d}(0)|/|\mathbf{d}(0)|$
at the end of the window. This includes both radial and angular drift
and cancels translation of the system as a whole. The table also reports
the smallest mass assigned to the secondary by the stellar mask as a
percentage of its initial value. This is a check that the secondary
remains identifiable during the run. It does not measure a disruption time.

Each study writes `convergence.png` and `convergence.csv`. Changes in
the tables are percentages and phase drift is in degrees. Both tables
record the period fraction and duration in seconds. Use
`--cells 32 64` for a short R-Z test or `--cells 48 56 64` for the
binary. The cell count refers to the axial direction in R-Z and each
side in 3D. To regenerate a figure, use the same directory and grid
selection with `--analyze-only`. The executable is optional in this mode.
A shorter `--fraction` can reuse a longer trajectory. The script
interpolates to the requested endpoint if it falls between timesteps.

## How the equilibrium is computed

### Single star

For a star at rest in the rotating frame, the Bernoulli equation is

$$
\Phi + \phi + H = \mathrm{constant}
$$

where $\Phi$ is the gravitational potential, $\phi$ is the
rotational potential ($\phi = -\omega^2 R^2/2$ for rigid-body rotation,
where $R$ is distance from the rotation axis), and $H$ is the pressure
integral along the chosen isotherm.

At fixed temperature and composition the specific Gibbs free energy
$g = h - Ts$ satisfies $dg = dP/\rho$. We take the minimum
initial density as the ambient density and set $H=0$ there. Thus

$$
H = \int_{P_{\rm amb}}^P \frac{dP'}{\rho(P')} = g - g_{\rm amb}.
$$

Inside the star we call the EOS with $(T, g_{\rm amb} + H)$ to
recover the density. For a cold EOS with constant entropy we can use
$(T, h_{\rm amb} + H)$ instead. Exterior cells retain the ambient
density.

For each gravity solve, keep the effective potential fixed and solve for
the Bernoulli constant $C$ such that

$$
M(C) = \int_{H>0} (\rho - \rho_{\rm amb})\,dV = M_{\rm target},
\qquad H = C - \Phi - \phi.
$$

The Newton update uses $d\rho/dC = \rho/(\partial P/\partial\rho)_T$.
Only uncovered cells contribute. Relaxation stops when both the maximum
density change divided by the peak density and the relative mass error
are below the requested tolerance.

After each Poisson solve, Castro reports a dimensionless Bernoulli
residual. For gravitational binding energy $W$, this is

$$
\epsilon_H = \frac{1}{|W|} \sum_i
\int_{V_i} |H + \Phi + \phi - C_i|\,(\rho-\rho_{\rm amb})\,dV.
$$

The integral uses the updated potential and excludes the temporary
accelerations used to hold the centers fixed. It measures how closely the
fluid satisfies the equilibrium equation, independently of the stopping
criteria. Weighting by mass gives tenuous surface layers little influence.

For a stationary, isolated sphere the surface condition gives
$R=-GM/C$, with the potential set to zero at infinity. For a
rotating model the reported radius is that of a sphere with the volume
of the positive-enthalpy cells. The star must fit inside the largest centered
sphere in the domain and, for rotation, inside the estimated corotation
radius $(GM/\omega^2)^{1/3}$. This restriction excludes the distant
region where the centrifugal potential makes the enthalpy positive again.

### Detached systems

The `stars` test starts with the masses in the supplied order around a regular
polygon. The first vertex lies along the negative x axis for rotation
about z. A Newton iteration finds point-mass positions satisfying

$$
\mathbf{f}_i = \Omega^2 \mathbf{r}_i +
    \sum_{j\ne i} \frac{G M_j (\mathbf{r}_j - \mathbf{r}_i)}
    {|\mathbf{r}_j - \mathbf{r}_i|^3} = 0.
$$

For two stars this gives Kepler's law. More generally, the same masses may
admit several equilibria. The initial ordering matters and convergence is
not guaranteed. Every core must be resolved on the base grid. SCF samples
the common temperature from the first core and the composition from each
core.

At fixed effective potential $\Phi_{\rm eff}=\Phi+\phi$, the solver assigns cells
to the nearest center. For
each star it solves for a Bernoulli constant and two components of a
temporary acceleration in the orbital plane. With $\mathbf{x}$ the
planar displacement from that star's center, the equations are

$$
H_i = C_i - \Phi_\mathrm{eff} + \mathbf{b}_i \cdot \mathbf{x},
\qquad \int (\rho - \rho_\mathrm{amb})\,dV = M_i,
\qquad \int \mathbf{x}(\rho - \rho_\mathrm{amb})\,dV = 0.
$$

Once the density and acceleration have settled, the solver uses the
point-mass Jacobian again to adjust the centers. The acceleration residual
is $\langle\mathbf{b}\rangle_M - \mathbf{b}_i$, where the mean is
weighted by target mass. A common acceleration cannot change the relative
orbit. The center update preserves the barycenter and removes the freedom
to rotate the whole configuration. For each star, the magnitude of the
residual and its change must both fall below
$\Omega^2 |\mathbf{r}_i|$ times `castro.scf_relax_tol`.

Each star must fit within half the distance to its nearest neighbor and
clear the domain boundary. A failure at this geometric cutoff does not
determine the physical onset of mass transfer. The multiple-star test
checks the component masses, the virial error and the full net force on
each star using the final gravity field. Convergence at initialization
does not imply dynamical stability.
