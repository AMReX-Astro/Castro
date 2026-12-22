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
Castro solves for a single star at fixed mass and angular velocity.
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

To use the SCF initialization technique, you must compile with
``USE_GRAV=TRUE`` and ``USE_ROTATION=TRUE``, and enable the method
with ``castro.do_scf_initial_model`` = ``1``. You are responsible
for initializing the grid with an initial guess at the mass distribution.
This guess does not need to be accurate -- for example, just initializing
with a uniform spherical mass distribution should be sufficient.
(See ``Exec/scf_tests/single_star``.) However, it is important that
the grid is isothermal and has a uniform composition. This temperature
and composition will be retained for the final equilibrium configuration.

To prescribe the stellar mass in solar masses and a rotation period in
seconds, use the following settings from ``single_star/inputs_helm_rotating``::

   castro.scf_mass = 0.45
   castro.do_rotation = 1
   castro.rotational_period = 100.0

For a stationary star set ``castro.do_rotation = 0`` and omit the period.
The single-star problem starts from an index-one polytrope with a trial
radius of :math:`10^9` cm. The final radius, central density and shape are
outputs of relaxation.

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
