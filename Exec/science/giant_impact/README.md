# Giant impact

The default problem follows an oblique collision of two differentiated
bodies in three dimensions. The target and impactor have 0.9 and 0.1 Earth
masses, respectively. Each has a 30% iron core by mass and a granite
mantle. The orbit is parabolic with a nominal impact angle of 45 degrees.
The two-dimensional option models a head-on collision in cylindrical R-Z.

## Build and run

Use a Microphysics checkout with the multi-material Tillotson EOS
([Microphysics #2172](https://github.com/AMReX-Astro/Microphysics/pull/2172)).
Set `MICROPHYSICS_HOME` to that checkout. From this directory, using
GNU Make 4 and the default CPU build, run

```sh
make -j4
./Castro3d.gnu.ex inputs
```

For LLVM, use `make -j4 COMP=llvm` and `./Castro3d.llvm.ex inputs`.
The executable builds the models at startup. The default run stops at
2,800 s and writes plotfiles about every 700 s. Use separate output
directories for different runs.

| Input | Default | Meaning |
| --- | --- | --- |
| `problem.binary` | 1 | Set to 0 for the isolated target at rest at the origin. |
| `problem.separation` | 2 | Initial center separation in units of the sum of the two radii. Use at least 1 and keep both bodies inside the domain. |
| `problem.impact_angle` | 45 in 3D, 0 in 2D | Angle in degrees at nominal contact, from 0 (head-on) to 90 (grazing). |
| `problem.nsub` | 4 | Number of quadrature samples along each cell direction. |

## Geometry and orbit

The centers start on the y-axis in the center-of-mass frame. Relative
motion lies in the x-y plane with angular momentum along +z. The impact
angle is measured from the inward line of centers when the separation
equals the sum of the spherical radii, R. At initial separation d, the
relative speed is sqrt(2 GM/d) for combined mass M. Conservation of
specific angular momentum gives the transverse fraction of this speed
as sin(impact angle) times sqrt(R/d). Tidal deformation can shift the
actual time and angle of first contact.

The default mesh covers z >= 0 with a symmetry boundary at z = 0.
The gravity multipole expansion is centered on this plane. Reflection
suppresses modes that break orbital-plane symmetry. For full-system
mass, energy and z angular momentum, double integrals taken over the
simulated cells only. The normal momentum cancels under reflection.

To include both hemispheres at the same resolution, run

```sh
./Castro3d.gnu.ex inputs geometry.prob_lo="-2.56e9 -2.56e9 -2.56e9" \
    castro.lo_bc="2 2 2" amr.n_cell="128 128 128"
```

For an axisymmetric head-on calculation, use

```sh
make -j4 DIM=2
./Castro2d.gnu.ex inputs
```

The inputs file selects the geometry by build dimension. All AMR levels
advance with the same timestep. The default finest spacing is 200 km.
For 100 km, double the base cell counts in each direction. For 50 km,
also append the following arguments.

```sh
amr.max_level=2 amr.refine.rock.max_level=2 \
    amr.ref_ratio="2 2" amr.regrid_int="4 4"
```

## Initial state

`initial_model.H` integrates spherical hydrostatic balance at an auxiliary
temperature of 300 K. It adjusts the central pressure to match the desired
mass and inverts the active EOS along the isotherm using the pressure
derivative at fixed temperature. The nominal radial step is 2.5 km.
The core ends at its prescribed mass. The mantle ends at 1 MPa because
the smoothed Tillotson law has no sharp zero-pressure surface. This
numerical cutoff leaves a small pressure mismatch with the ambient medium.

`problem_initialize_state_data.H` interpolates each layer separately and
averages mass, momentum, total energy and species masses. Subcell
weights are uniform in 3D and proportional to cylindrical radius in 2D. The material labels are advected through
Castro's species mechanism. The dilute ambient granite starts at rest.
It can mix with the mantle and ejecta. Clamping the ambient temperature
can change the energy of dilute material.

The spherical profiles neglect initial tides. Mapping the surface and
core boundary onto finite cells also perturbs hydrostatic balance. Check
the isolated target and compare resolutions before interpreting material
mixing or the amount of escaping mass.
