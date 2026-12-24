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
  The equation of state must support inversion from temperature and
  specific Gibbs free energy. A cold, constant-entropy equation of state
  can use temperature and specific enthalpy instead.
* A single star can use axisymmetric R-Z or 3D Cartesian geometry.
  Multiple stars require a 3D Cartesian domain centered on the barycenter
  and a common orbital period. Leave room for each star inside the domain
  and within half the distance to its nearest neighbor.

Set ``castro.scf_relax_tol`` for the relative convergence tolerance and
``castro.scf_max_iterations`` for the iteration limit. Convergence of the
initial model does not guarantee dynamical stability.

See the `Exec/scf_tests README
<https://github.com/AMReX-Astro/Castro/blob/main/Exec/scf_tests/README.md>`_
for example inputs, build commands, the equilibrium equations, and tests
of how closely the models remain at rest during evolution.
