************************************
Self-Consistent Field Initialization
************************************

Castro's self-consistent field (SCF) method constructs a star at rest or
a detached stellar system in rigid rotation
(:cite:`hachisu:1986a,hachisu:1986b`). The problem supplies initial
density profiles. Castro holds the stellar masses and rotation period
fixed while solving for the density distribution and gravitational
potential together. The stellar shapes, central densities and orbital
separations follow from the solution.

Enabling SCF
============

Build with ``USE_GRAV=TRUE`` and ``USE_ROTATION=TRUE``. For a rotating model,
set the period in seconds. For example::

   castro.do_grav = 1
   gravity.gravity_type = PoissonGrav
   castro.do_scf_initial_model = 1
   castro.do_rotation = 1
   castro.rotational_period = 50.0

For a nonrotating star, set ``castro.do_rotation = 0`` and omit the period.
Castro runs SCF before ``problem_post_init()``, so problem diagnostics see
the relaxed state. No problem-specific solver call is needed.

Initial model requirements
==========================

* Embed the stars in a uniform, positive-density ambient medium. On the
  averaged-down base grid, face-connected cells above the minimum density
  form one region. Resolve each core and the ambient gaps on that grid.
  Castro conserves each region's initial mass above ambient, including
  refined cells. Normalize the initial profiles on the mesh if precise
  target masses are required.
* Use a common temperature and uniform composition within each star.
  SCF samples the temperature at the center of the first region and the
  composition at the center of each region on the base grid. It does
  not preserve temperature or composition gradients.
  The equation of state must support inversion from temperature and
  specific Gibbs free energy. A cold, constant-entropy equation of state
  can use temperature and specific enthalpy instead.
* A single star can use axisymmetric R-Z or 3D Cartesian geometry.
  Multiple stars require a 3D Cartesian domain centered on the barycenter
  and a common orbital period. The orbital solver supports up to eight
  regions. Leave room for each star inside the domain and within half
  the distance to its nearest neighbor.

Equilibrium equations
=====================

In a frame rotating with angular velocity :math:`\Omega`, a fluid at
rest satisfies

.. math::

   \frac{\nabla P}{\rho} = -\nabla\Phi_{\rm eff}, \qquad
   \Phi_{\rm eff} = \Phi - \frac{1}{2}\Omega^2 R^2, \qquad
   \nabla^2\Phi = 4\pi G\rho,

where :math:`R` is the distance to the rotation axis. Integrating the
force balance gives one Bernoulli constant :math:`C_i` per star,

.. math::

   H + \Phi_{\rm eff} = C_i, \qquad
   H(P) = \int_{P_{\rm amb}}^P \frac{dP'}{\rho(P')}.

The surface is where :math:`H=0`. Each region has a barotrope, a relation
between pressure and density along which :math:`dH=dP/\rho`.
At fixed temperature and composition,
the specific Gibbs free energy :math:`g=h-Ts` satisfies
:math:`dg=dP/\rho`. Thus :math:`H=g-g_{\rm amb}`, and the equation of state
recovers the density from :math:`(T,g_{\rm amb}+H)`. For a cold equation of state
with constant entropy, :math:`H=h-h_{\rm amb}` also holds.

At fixed potential, Castro adjusts :math:`C_i` to recover each star's
initial mass above ambient. For multiple stars, a temporary acceleration
:math:`\mathbf{b}_i` holds each center in place while the density adjusts.
With :math:`\mathbf{x}` the displacement from that center in the orbital plane,
the constraints are

.. math::

   H_i = C_i - \Phi_{\rm eff} + \mathbf{b}_i\cdot\mathbf{x}, \qquad
   dm = (\rho-\rho_{\rm amb})\,dV,

.. math::

   \int_{V_i} dm = M_i, \qquad
   \int_{V_i} \mathbf{x}\,dm = 0.

The Newton update uses :math:`d\rho/dC_i=d\rho/dH`. Along the prescribed
isotherm this derivative is :math:`\rho/(\partial P/\partial\rho)_{T,X}`.
For a single star only the mass constraint is needed and :math:`\mathbf{b}_i=0`.
Castro solves Poisson's equation again with the updated density. For
multiple stars, it adjusts the centers to eliminate the relative
accelerations :math:`\mathbf{a}_i=\langle\mathbf{b}\rangle_M-\mathbf{b}_i`,
where the mean is weighted by stellar mass.
This determines the orbit at the prescribed period.

For an isolated nonrotating sphere, the surface condition gives the
radius :math:`R=-GM/C` when the potential vanishes at infinity. For a
rotating star Castro reports the radius of a sphere with the same
volume as the cells with positive enthalpy.

Convergence and diagnostics
===========================

Each star's relative mass error and maximum density change divided by
its peak density must fall below ``castro.scf_relax_tol``. For multiple stars,
the magnitude of :math:`\mathbf{a}_i` and its change between iterations must also
fall below this tolerance after division by :math:`\Omega^2|\mathbf{r}_i|`, where
:math:`\mathbf{r}_i` is the center relative to the barycenter. ``castro.scf_max_iterations``
limits the number of iterations.

After each gravity solve, Castro also reports the Bernoulli residual
and virial error. Both use the updated potential and exclude the
temporary accelerations.

.. math::

   \epsilon_H = \frac{1}{|W|}\sum_i
     \int_{V_i} |H + \Phi_{\rm eff} - C_i|\,dm, \qquad
   \epsilon_{\rm vir} = \frac{|2K+W+3\Pi|}{|W|}.

Here :math:`K` is rotational kinetic energy, :math:`W` is gravitational
binding energy, and :math:`\Pi` is the volume integral of pressure above
ambient. These diagnostics measure equilibrium independently of the
iteration stopping criteria. Convergence does not guarantee dynamical
stability.

See the `Exec/scf_tests README
<https://github.com/AMReX-Astro/Castro/blob/main/Exec/scf_tests/README.md>`_
for example inputs, build commands, and tests of how closely the models
remain at rest during evolution.
