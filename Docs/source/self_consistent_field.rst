************************************
Self-Consistent Field Initialization
************************************

Introduction
============

The self-consistent field (SCF) method is a way to generate
equilibrium rotating (or non-rotating) initial configurations. It can
generate single or multiple star systems. The SCF method was originally
developed in the 1960s, but it was a variant proposed by Hachisu in 1986
(:cite:`hachisu:1986a,hachisu:1986b`) that ended up becoming the
most popular technique. The SCF method was originally developed
for rapidly rotating single stars, but was soon extended to apply
to rotating binary systems, and it has been applied to construct
initial conditions by several groups studying binary white dwarf
or neutron star systems using several types of rotation laws
(:cite:`newtohline:1997,swc:2000,motl:2002,dsouza:2006,motl:2007,even:2009,kadam:2018,yoshida:2018`).
It has also been used for constructing toroidal configurations
(:cite:`kim:2016`).
The technique assumes a uniform temperature and composition (more generally,
a barotropic equation of state), self-gravitation represented by the
Poisson equation, and a well-defined rotation law (often rigid-body rotation).
Castro solves for single stars and detached systems at fixed stellar masses
and angular velocity.
The mass constraint determines the Bernoulli constant at each iteration.

We note that while the Hachisu SCF method iteratively solves the
integral form of the Euler equations (essentially, it solves the Bernoulli
equation from classical fluid dynamics), other approaches have been used
in the literature. Usually these directly solve the coupled Poisson and
Bernoulli equations rather than relying on indirect iterative coupling
between them. See, for example, :cite:`eriguchi:1985,fujisawa:2015` and
:cite:`clement:1974,aksenov:1994`. These alternative methods are generally
more powerful and promise faster convergence, but are also more difficult
to implement. See also :cite:`jackson:2005` for yet another approach.



Usage and Code Parameters
=========================

Compile with ``USE_GRAV=TRUE`` and ``USE_ROTATION=TRUE``, select Poisson
gravity and set ``castro.do_scf_initial_model = 1``. Castro calls
``scf_relaxation()`` before ``problem_post_init()``, so initial diagnostics
see the relaxed state. Any compatible problem can use this path without
calling the solver itself.

Initialize the stars in a uniform ambient medium. Castro uses the minimum
density on the averaged-down base grid as the ambient density. Cells above
ambient that share faces form a single fluid region. Each core and the gap
between neighboring stars must be resolved on the base grid. A bridge of
material above ambient joins two stars into one region, even if the stars
are separated on a finer grid.

For each region Castro measures the mass above ambient and the center of
mass, including the contribution from refined cells. It keeps this mass
fixed while adjusting the density and orbital positions. Regions are
identified once, before relaxation. A problem that needs precise target
masses should normalize its profiles during initialization. The
``Exec/scf_tests/stars`` problem normalizes each profile on the base grid
and assigns its density to all child cells to preserve the seed mass.

The test reads ``problem.mass`` in solar masses. For a rotating star
with a period of 65 seconds, use the following settings::

   problem.mass = 0.45
   castro.do_scf_initial_model = 1
   castro.do_rotation = 1
   castro.rotational_period = 65.0

For a stationary star set ``castro.do_rotation = 0`` and omit the period.
Each star starts from an index-one polytrope with a trial
radius of :math:`10^9` cm. The final radius, central density and shape are
outputs of relaxation. The initial model must resolve the stellar core
on the base grid. SCF samples the temperature and composition at the
center and uses them throughout the star. It evaluates the EOS at the
ambient density with those same values to set the zero of enthalpy.

Use ``castro.scf_relax_tol`` for convergence and
``castro.scf_max_iterations`` to limit the number of gravity iterations.


Single Star Algorithm
=====================

The Bernoulli equation tells us

.. math::
   \Phi + \phi + H = \mathrm{constant}

where :math:`\Phi` is the gravitational potential, :math:`\phi` is the
rotational potential (:math:`\phi = -\omega^2 R^2/2` for rigid-body rotation,
where :math:`R` is the radius in the equatorial plane), and :math:`H` is the
enthalpy.

At fixed temperature and composition the specific Gibbs free energy
:math:`g = h - Ts` satisfies :math:`dg = dP/\rho`. We take the minimum
initial density as the ambient density and set :math:`H=0` there. Thus

.. math::
   H = \int_{P_{\rm amb}}^P \frac{dP'}{\rho(P')} = g - g_{\rm amb}.

Inside the star we call the EOS with :math:`(T, g_{\rm amb} + H)` to
recover the density. For a cold EOS with constant entropy we can use
:math:`(T, h_{\rm amb} + H)` instead. Exterior cells retain the ambient
density.

For each gravity solve, keep the effective potential fixed and solve for
the Bernoulli constant :math:`C` such that

.. math::
   M(C) = \int_{H>0} (\rho - \rho_{\rm amb})\,dV = M_{\rm target},
   \qquad H = C - \Phi - \phi.

The Newton update uses :math:`d\rho/dC = \rho/(\partial P/\partial\rho)_T`.
Only uncovered cells contribute. Relaxation stops when both the maximum
density change divided by the peak density and the relative mass error
are below the requested tolerance.

After each Poisson solve, Castro reports a dimensionless Bernoulli
residual. For gravitational binding energy :math:`W`, this is

.. math::
   \epsilon_H = \frac{1}{|W|} \sum_i
   \int_{V_i} |H + \Phi + \phi - C_i|\,(\rho-\rho_{\rm amb})\,dV.

The integral uses the updated potential and excludes the temporary
accelerations used to hold the centers fixed. It measures how closely the
fluid satisfies the equilibrium equation, independently of the stopping
criteria. Weighting by mass gives tenuous surface layers little influence.

For a stationary, isolated sphere the surface condition gives
:math:`R=-GM/C`, with the potential set to zero at infinity. For a
rotating model the reported radius is that of a sphere with the volume
of the positive-enthalpy cells. The star must fit inside the largest centered
sphere in the domain and, for rotation, inside the estimated corotation
radius :math:`(GM/\omega^2)^{1/3}`. This restriction excludes the distant
region where the centrifugal potential makes the enthalpy positive again.

Checking a single star
----------------------

The ``Exec/scf_tests/stars`` problem automatically checks each
converged model. For a spherical Helmholtz model the test integrates
hydrostatic balance using the EOS pressure derivative at fixed temperature.
For an index-one polytrope it uses the analytic Lane-Emden mass and radius.
The relative errors in mass and radius and the virial error must each be
below 1%. Rotating models check the virial error, period, kinetic energy,
and gravitational binding energy.

To compare uniform grids, run ``inputs_helm_nonrotating.test`` with
``amr.max_level=0 castro.scf_relax_tol=1.e-6`` and set ``amr.n_cell`` to
``32 32 32`` and then ``64 64 64``. For the analytic test, build with
``EOS_DIR=polytrope`` and add ``eos.polytrope_gamma=2 eos.polytrope_K=4.249e10``
to both runs.

Axisymmetric single stars
-------------------------

For a single star, build ``Exec/scf_tests/stars`` with ``DIM=2``. The
stationary and rotating inputs select cylindrical :math:`(R,z)` coordinates
and put the symmetry axis at :math:`R=0`. Each cell represents an annulus
of volume :math:`2\pi R\,\Delta R\,\Delta z`. Castro sets the rotation
axis along :math:`z`, so the centrifugal potential is
:math:`-\Omega^2 R^2/2`. Detached stars orbiting one another require 3D.

Use half as many radial as axial cells to match the cell spacing of the
3D Cartesian tests. For example, from the problem directory::

   make -j4 DIM=2 COMP=llvm USE_MPI=FALSE
   ./Castro2d.llvm.ex inputs_helm_rotating "amr.n_cell=48 96" castro.rotational_period=50 problem.temperature=3.e6 problem.ambient_dens=1.e-4

Detached systems in corotation
==============================

In ``Exec/scf_tests/stars``, run ``inputs_helm_multiple`` for four stars
with distinct masses. The number of entries in ``problem.mass`` gives
the number of stars. For example, these settings place equal masses on
opposite corners of a rhombus::

   problem.mass = 0.90 0.60 0.90 0.60
   castro.do_rotation = 1
   castro.rotational_period = 60.0

All stars share one period and rotate synchronously in a plane through
the barycenter. This excludes hierarchical systems with different orbital
periods. Use a centered 3D Cartesian domain. The build parameter
``SCF_MAX_STARS`` sets the capacity of the orbital matrix and the array
of positions captured by GPU kernels. It defaults to 8. Rebuild after
changing it.

The stars test starts with the masses in the supplied order around a regular
polygon. The first vertex lies along the negative x axis for rotation
about z. A Newton iteration finds point-mass positions satisfying

.. math::

   \mathbf{f}_i = \Omega^2 \mathbf{r}_i +
       \sum_{j\ne i} \frac{G M_j (\mathbf{r}_j - \mathbf{r}_i)}
       {|\mathbf{r}_j - \mathbf{r}_i|^3} = 0.

For two stars this gives Kepler's law. More generally, the same masses may
admit several equilibria. The initial ordering matters and convergence is
not guaranteed. Every core must be resolved on the base grid. SCF samples
the common temperature from the first core and the composition from each
core.

At fixed potential, the solver assigns cells to the nearest center. For
each star it solves for a Bernoulli constant and two components of a
temporary acceleration in the orbital plane. With :math:`\mathbf{x}` the
planar displacement from that star's center, the equations are

.. math::

   H_i = C_i - \Phi_\mathrm{eff} + \mathbf{b}_i \cdot \mathbf{x},
   \qquad \int (\rho - \rho_\mathrm{amb})\,dV = M_i,
   \qquad \int \mathbf{x}(\rho - \rho_\mathrm{amb})\,dV = 0.

Once the density and acceleration have settled, the solver uses the
point-mass Jacobian again to adjust the centers. The acceleration residual
is :math:`\langle\mathbf{b}\rangle_M - \mathbf{b}_i`, where the mean is
weighted by target mass. A common acceleration cannot change the relative
orbit. The center update preserves the barycenter and removes the freedom
to rotate the whole configuration. For each star, the magnitude of the
residual and its change must both fall below
:math:`\Omega^2 |\mathbf{r}_i|` times ``castro.scf_relax_tol``.

Each star must fit within half the distance to its nearest neighbor and
clear the domain boundary. A failure at this geometric cutoff does not
determine the physical onset of mass transfer. The multiple-star test
checks the component masses, the virial error and the full net force on
each star using the final gravity field. Convergence at initialization
does not imply dynamical stability.

Detached white dwarf binaries
==============================

For a circular, synchronously rotating pair, build in
``Exec/science/wdmerger``. To reproduce the 66 s example, create a local
inputs file that includes the standard problem settings. Specify both
masses in solar masses and the period in seconds::

   FILE = inputs
   problem.roche_radius_factor = -1
   problem.nsub = 2
   problem.mass_P = 0.90
   problem.mass_S = 0.60
   castro.do_scf_initial_model = 1
   castro.do_rotation = 1
   castro.rotational_period = 66.0
   castro.scf_relax_tol = 1.e-3
   geometry.prob_lo = -3.2e9 -3.2e9 -3.2e9
   geometry.prob_hi =  3.2e9  3.2e9  3.2e9
   amr.n_cell = 48 48 48
   amr.blocking_factor = 8
   amr.max_level = 1
   amr.ref_ratio = 2
   amr.refine.density.value_greater = 1.e4
   max_step = 0

Set ``problem.roche_radius_factor`` to a negative value to select the
specified period. Otherwise ``wdmerger`` computes the period from the
Roche radius. Use a 3D Cartesian domain centered on the barycenter with zero orbital phase
and eccentricity. Each star must have uniform composition (no envelope),
and both share ``problem.stellar_temp``.
The problem constructs two spherical initial models along the axis
specified by ``problem.axis_1``. SCF conserves their measured grid masses,
which can differ slightly from the input masses. After convergence,
``wdmerger`` measures the stellar centers of mass on the relaxed grid and
uses them for the separation diagnostics and Roche radii. The optional
inspiral driving force retains the Keplerian separation as its reference.

To follow SCF initialization with dynamical relaxation, set
``problem.relaxation_damping_factor`` to a positive value in ``wdmerger``.
SCF holds the requested period fixed at initialization. During evolution,
dynamical relaxation damps velocities in the rotating frame and updates
the period from the gravitational forces on the two stars.

Save the example as ``inputs.local`` alongside ``inputs``. For a serial GNU
build, run ``./Castro3d.gnu.ex inputs.local``. The example stops after
initialization and writes diagnostics using the relaxed density distribution.

Viewing rotational deformation
==============================

Write density plotfiles at initialization with ``max_step=0``,
``amr.plot_files_output=1`` and ``amr.plot_int=1``. From ``Exec/scf_tests``,
plot the full orbital plane for one or more systems with yt::

   python analysis/scf_slices.py --stars stars/plt00000

This writes ``scf_stars.png``. Use ``--labels`` with one label per plotfile
and ``--axis`` to select the rotation axis (default z). For example::

   python analysis/scf_slices.py --stars stars/tri_plt00000 stars/quad_plt00000 --labels Triangle Quadruple

For a closer look at the deformation in ``wdmerger``, compare two resolutions::

   python analysis/scf_slices.py --binary ../science/wdmerger/b64_plt00000 ../science/wdmerger/b96_plt00000 --meridional --width-fraction 0.8

Here ``b64_plt`` and ``b96_plt`` are the plotfile prefixes for runs with
64 and 96 base cells per side. The meridional slice shows the line of
centers horizontally and the rotation axis vertically. Omit
``--meridional`` for the orbital plane. Use ``--stationary`` and
``--rotating`` with two plotfiles each to compare single stars.

Repeating the equilibrium comparisons
------------------------------------

From ``Exec/scf_tests``, build the three serial executables with separate
build directories for the two stellar equations of state. For example,
with LLVM::

   make -C stars -j4 COMP=llvm USE_MPI=FALSE EOS_DIR=helmholtz TMP_BUILD_DIR=tmp_build_dir/helm executable=CastroHelm.ex
   make -C stars -j4 COMP=llvm USE_MPI=FALSE EOS_DIR=polytrope TMP_BUILD_DIR=tmp_build_dir/poly executable=CastroPoly.ex
   make -C ../science/wdmerger -j4 COMP=llvm USE_MPI=FALSE executable=CastroBinary.ex

With NumPy, Matplotlib and yt installed, run::

   python analysis/run_scf.py results --stars stars/CastroHelm.ex --polytrope stars/CastroPoly.ex --wdmerger ../science/wdmerger/CastroBinary.ex

Choose a fresh output directory each time. The script runs the spherical
reference tests, stationary and rotating stars, four corotating systems,
and two detached binaries at two AMR resolutions. All runs use at most
96 cells per side at the finest resolution. The binary comparison uses
a blocking factor of 8 so both 40 and 48 base cells fit. Each case keeps
its inputs, log and diagnostic files. The script writes density slices
and ``equilibrium.csv`` with dimensionless errors expressed as fractions.

Use ``--jobs 2`` to run two cases concurrently. Add ``--orbit`` to evolve
the 31 s binary for a quarter orbit (7.75 s) from spherical and SCF
initial conditions on a uniform 48³ grid.
This takes substantially longer than initialization alone. The script
writes ``orbit.csv`` and ``orbit.png`` with changes in separation, orbital
phase and peak density. To regenerate the tables and plots from existing
runs, use ``python analysis/run_scf.py results --analyze-only``, adding
``--orbit`` if the evolution runs are available.


For the eight axisymmetric comparisons, build the two ``stars`` executables
with ``DIM=2`` and distinct names. From ``Exec/scf_tests`` run::

   make -C stars -j4 DIM=2 COMP=llvm USE_MPI=FALSE EOS_DIR=helmholtz TMP_BUILD_DIR=tmp_build_dir/rz executable=CastroHelmRZ.ex
   make -C stars -j4 DIM=2 COMP=llvm USE_MPI=FALSE EOS_DIR=polytrope TMP_BUILD_DIR=tmp_build_dir/rzpoly executable=CastroPolyRZ.ex
   python analysis/run_scf.py results_rz --rz --stars stars/CastroHelmRZ.ex --polytrope stars/CastroPolyRZ.ex

The ``--rz`` option selects the single-star cases and plots the radial
half-plane. Rows with the same case name in the two CSV files have the
same cell spacing. Compare the volume-equivalent radius, peak density
and rotational kinetic energy in cgs units for the rotating models.

Convergence toward a stationary star
-----------------------------------

Use the Helmholtz executables above to compare spherical and rotating
initial models on a sequence of uniform grids. From ``Exec/scf_tests``,
choose a fresh output directory for each study::

   python analysis/scf_convergence.py spin --rz --exe stars/CastroHelmRZ.ex --jobs 2
   python analysis/scf_convergence.py orbit --exe ../science/wdmerger/CastroBinary.ex --jobs 2

Compare the two initializations at each resolution. As the mesh is
refined, a stationary solution should show decreasing acceleration
and decreasing density changes over a fixed physical time. Convergence
of the SCF iteration alone does not establish either property.

The default comparison window :math:`T` is one quarter of the rotational
period. Use ``--fraction 1`` for a full period. The same number of steps
would cover different physical times on different grids.

The axisymmetric study follows a 0.45 solar mass star. Both
initial conditions come from SCF at fixed mass, temperature and
composition. One is spherical and the other includes rotation. Both
restart at time zero with the same 50 s rotation period and zero velocity
in the rotating frame. The plot shows the mean absolute rate of change
of the maximum density, in percent of its initial value per second.

.. math::

   A_\rho = \frac{100}{T\rho_{\rm max}(0)}
   \sum_{j=1}^{N} |\rho_{\rm max}(t_j)-\rho_{\rm max}(t_{j-1})|,
   \qquad t_j = jT/N.

Interpolate the step diagnostics to :math:`N=32` equal intervals to compare
the same time scales even when the timestep changes. Use ``--intervals``
to check sensitivity to the sampling cadence. Taking the absolute value
before summing counts both expansion and contraction. This measures
internal readjustment and is insensitive to shape changes that preserve
the peak density.

The binary study follows two 0.90 solar mass stars in a 31 s orbit, starting
from either two spherical models or a joint SCF solution. The sponge
and dynamical relaxation are disabled. Let :math:`\mathbf{d}` point from
the primary to the secondary center of mass in the rotating frame. The
plot measures :math:`|\mathbf{d}(T)-\mathbf{d}(0)|/|\mathbf{d}(0)|`
at the end of the window. This includes both radial and angular drift
and cancels translation of the system as a whole. The table also reports
the smallest mass assigned to the secondary by the stellar mask as a
percentage of its initial value. This is a check that the secondary
remains identifiable during the run. It does not measure a disruption time.

Each study writes ``convergence.png`` and ``convergence.csv``. Changes in
the tables are percentages and phase drift is in degrees. Both tables
record the period fraction and duration in seconds. Use
``--cells 32 64`` for a short R-Z test or ``--cells 48 56 64`` for the
binary. The cell count refers to the axial direction in R-Z and each
side in 3D. To regenerate a figure, use the same directory and grid
selection with ``--analyze-only``. The executable is optional in this mode.
A shorter ``--fraction`` can reuse a longer trajectory. The script
interpolates to the requested endpoint if it falls between timesteps.

First-step balance
^^^^^^^^^^^^^^^^^^

Measure the response to one full Castro update with yt::

   python analysis/scf_convergence.py spin_step --rz --exe stars/CastroHelmRZ.ex --one-step
   python analysis/scf_convergence.py binary_step --exe ../science/wdmerger/CastroBinary.ex --one-step

The first-step binary sweep uses 48 through 96 cells per side in
increments of eight. The quarter-orbit sweep uses 48, 56 and 64.
Use ``--cells 64 --cfl-factor 0.5`` or ``--cells 64 --cfl-factor 0.25``
to check timestep sensitivity. Keep both plotfiles for each run to
repeat the analysis with ``--one-step --analyze-only``.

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
:math:`\Omega^2 R` at cylindrical radius :math:`R`. The dashed curve shows
:math:`\Omega^2\sqrt{\langle R^2\rangle_M}` computed from each initial
spherical profile. This acceleration persists under refinement. A star
initialized in rotational equilibrium should approach zero acceleration.

The CSV reports total, bulk and internal RMS accelerations in
:math:`\mathrm{cm}\,\mathrm{s}^{-2}`. It also reports the volume integral
of the absolute density change divided by the initial mass above ambient
and timestep, in percent per second. This finite-step response depends
on the CFL number. Compare matched runs at the same resolution and CFL.
