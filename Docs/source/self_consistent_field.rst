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
Castro solves for single stars and detached binaries at fixed component masses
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

Compile with ``USE_GRAV=TRUE`` and ``USE_ROTATION=TRUE``. The problem
constructs an initial density distribution at uniform temperature and
composition within each star. For a single star, the problem calls
``scf_relaxation({target_mass})`` in ``Castro::problem_post_init()`` with the
target stellar mass in grams.
The ``castro.do_scf_initial_model`` flag controls this call in
``Exec/scf_tests/single_star`` and ``Exec/science/wdmerger``. Other problems
that use SCF must provide their own call.

The single-star test reads ``problem.mass`` in solar masses and converts
it to grams for both initialization and relaxation. For a rotating star
with a period of 65 seconds, use the following settings::

   problem.mass = 0.45
   castro.do_scf_initial_model = 1
   castro.do_rotation = 1
   castro.rotational_period = 65.0

For a stationary star set ``castro.do_rotation = 0`` and omit the period.
The single-star problem starts from an index-one polytrope with a trial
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

For a stationary, isolated sphere the surface condition gives
:math:`R=-GM/C`, with the potential set to zero at infinity. For a
rotating model the reported radius is that of a sphere with the volume
of the positive-enthalpy cells. The star must fit inside the largest centered
sphere in the domain and, for rotation, inside the estimated corotation
radius :math:`(GM/\omega^2)^{1/3}`. This restriction excludes the distant
region where the centrifugal potential makes the enthalpy positive again.

Checking a single star
----------------------

The ``Exec/scf_tests/single_star`` problem automatically checks each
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

Detached white dwarf binaries
==============================

For a circular, synchronously rotating pair, start with the
``Exec/science/wdmerger`` inputs and specify both masses in solar masses
and the period in seconds. For example::

   problem.mass_P = 0.90
   problem.mass_S = 0.60
   castro.do_scf_initial_model = 1
   castro.do_rotation = 1
   castro.rotational_period = 66.0

The period takes precedence over ``problem.roche_radius_factor``. Use a
3D Cartesian domain centered on the barycenter with zero orbital phase
and eccentricity. Each star must have uniform composition (no envelope),
and both share ``problem.stellar_temp``.
The problem constructs two spherical initial models and calls
``scf_relaxation({mass_P, mass_S})`` with both masses in grams. The first
star lies on the negative side of the barycenter. At initialization,
``wdmerger`` measures the stellar centers of mass on the relaxed grid and
uses them to set the initial separation and Roche radii.

To follow SCF initialization with dynamical relaxation, set
``problem.relaxation_damping_factor`` to a positive value in ``wdmerger``.
SCF holds the requested period fixed at initialization. During evolution,
dynamical relaxation damps velocities in the rotating frame and updates
the period from the gravitational forces on the two stars.

SCF infers the separation axis from the location of the initial density
maximum. Both stellar cores must be resolved on the base grid at the
positions predicted by Kepler's law. SCF samples the common temperature
from the first core and the composition from each core.

The initial separation follows Kepler's law. At each trial separation,
the barycenter determines both stellar positions. For each star SCF adds
a temporary linear term :math:`b_i x` to the Bernoulli solution. Here
:math:`x` is the displacement from that star's center projected along
the outward direction from the barycenter.
It adjusts the Bernoulli constant and :math:`b_i` together to enforce the
component mass and zero first moment about the star's center.
Once the density and accelerations settle, SCF corrects the separation
using the derivative of the relative point-mass acceleration.
The two outward directions are opposite, so the relative correction
:math:`|b_2+b_1|/(\Omega^2 a)` must fall below ``castro.scf_relax_tol``.
Each star must fit inside its half of the separation and clear the domain
boundary. Contact and mass transfer are outside this model.

Build and run ``./Castro3d.gnu.ex inputs`` in ``Exec/scf_tests/binary``
with a serial GNU build. The C++ test uses the wdmerger stellar masks
and final gravity field to check the component masses, barycenter and
orbital force balance. It also checks the virial error and compares the
separation with Kepler's law for this detached pair.

Viewing rotational deformation
==============================

Write density plotfiles at initialization with ``max_step=0``,
``amr.plot_files_output=1`` and ``amr.plot_int=1``. From ``Exec/scf_tests``,
compare two resolutions of the same binary with yt::

   python analysis/scf_slices.py --binary binary/b64_plt00000 binary/b96_plt00000 --meridional --width-fraction 0.8

Here ``b64_plt`` and ``b96_plt`` are the plotfile prefixes for runs with
64 and 96 base cells per side. The meridional slice shows the line of
centers horizontally and the rotation axis vertically. Omit
``--meridional`` for the orbital plane. Use ``--stationary`` and
``--rotating`` with two plotfiles each to compare single stars.
