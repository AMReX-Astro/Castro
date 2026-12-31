# Giant impact

The default problem follows an oblique collision of two differentiated
bodies in three dimensions. The target and impactor have 0.9 and 0.1 Earth
masses, respectively. Each has a 30% Fe85Si15 core by mass and a forsterite
mantle. The orbit is parabolic with a nominal impact angle of 45 degrees.
The two-dimensional option models a head-on collision in cylindrical R-Z.

## Build and run

Use a Microphysics checkout with `eos.rocky_regularization` and the bundled `rocky.net`
([Microphysics #2172](https://github.com/AMReX-Astro/Microphysics/pull/2172)).
Set `MICROPHYSICS_HOME` to that checkout. From this directory, using
GNU Make 4 and the default CPU build, run

```sh
make -j4
./Castro3d.gnu.ex inputs
```

For LLVM, use `make -j4 COMP=llvm` and `./Castro3d.llvm.ex inputs`.
The executable builds the models at startup. The requested stop time is
2,800 s with plot output every 700 s. Use separate output
directories for different runs.

| Input | Default | Meaning |
| --- | --- | --- |
| `problem.binary` | 1 | Set to 0 for the isolated target at rest at the origin. |
| `problem.separation` | 2 | Initial center separation in units of the sum of the two radii. Use at least 1 and keep both bodies inside the domain. |
| `problem.impact_angle` | 45 in 3D, 0 in 2D | Angle in degrees at nominal contact, from 0 (head-on) to 90 (grazing). |
| `problem.nsub` | 4 | Number of quadrature samples along each cell direction. |

## Thermal pressure regularization

The supplied inputs set `eos.rocky_regularization = 5.e-4` erg/(g K).
Rocky adds a pressure of ρRT for every composition, where R is this
coefficient. At fixed density and temperature the internal energy is
unchanged. At three-phase equilibrium the sound speed becomes √(RT),
about 1 cm/s at the forsterite triple point. This keeps the sound speed
finite in Castro's characteristic tracing.

The coefficient is a numerical choice. At the initial ambient density
and temperature it adds only 3e-7 dyn/cm², which still dominates the
cold saturation pressure. Check sensitivity to R when studying dilute
ejecta. Keep R fixed across restarts. Set it to zero for a new run to
recover rocky's unregularized default.

## Current validation limits

This setup is experimental. Earlier tests without regularization exposed
a problem at the cold surface. At 300 K, a cell
containing both condensed forsterite and vapor can have a very small
saturation pressure and adiabatic sound speed. Characteristic tracing
uses inverse powers of the sound speed. The unregularized
axisymmetric calculation rejected the first step after the estimated CFL
timestep collapsed. Uniform meshes from 800 to 50 km exhibited the same
failure. A 1600 km 3D test rejected invalid species fractions and an
800 km 3D test trapped during the transverse update.

To inspect a 2D initial model without advancing, build with `make -j4 DIM=2`
and run `./Castro2d.gnu.ex inputs max_step=0`. For a single-level test
at 100 km use `amr.max_level=0 "amr.n_cell=256 512"`. When running in a
separate directory, link `rocky_tables.dat` from the build directory or
set `eos.rocky_table_file` to its absolute path.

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

`initial_model.H` integrates spherical hydrostatic balance at a fixed
temperature of 300 K. It adjusts the central pressure to match the desired
mass and inverts the active EOS along the isotherm using the pressure
derivative at fixed temperature. The nominal radial step is 2.5 km.
The core ends at its prescribed mass. A surface pressure of 1 MPa selects
the condensed branch of the cold mantle isotherm. This
numerical cutoff leaves a small pressure mismatch with the ambient medium.

`problem_initialize_state_data.H` interpolates each layer separately and
averages mass, momentum, total energy and species masses. Subcell
weights are uniform in 3D and proportional to cylindrical radius in 2D.
The material labels are advected through
Castro's species mechanism. Mixed cells equilibrate at common temperature and
pressure. The dilute ambient forsterite starts at rest at 300 K and
2e-6 g/cm³, above the rocky density floor of 1e-6 g/cm³.
It can mix with the mantle and ejecta. Clamping the ambient temperature
can change the energy of dilute material.

The default pressure floor is `1.e-120` dyn/cm². At the 250 K temperature
floor, unregularized pure forsterite has a saturation pressure of about `2.9e-102`
dyn/cm². Castro's equal-mass mixture estimate of `4.6e-98` dyn/cm²
would clip that pressure. On startup and restart this problem honors
an explicit positive `castro.small_pres` from the inputs. This floor
does not change the surface pressure used to construct the bodies.

The spherical profiles neglect initial tides. Mapping the surface and
core boundary onto finite cells also perturbs hydrostatic balance. Check
the isolated target and compare resolutions before interpreting material
mixing or the amount of escaping mass.
