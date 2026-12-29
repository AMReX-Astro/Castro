# Head-on giant impact

This problem follows two differentiated bodies approaching on a parabolic
orbit along the symmetry axis of a cylindrical R-Z grid. The target and
impactor have 0.9 and 0.1 Earth masses, respectively. Each has a 30% iron
core by mass and a granite mantle. The collision has zero angular momentum.
It is a test of compression, release, and material transport. An oblique
Moon-forming collision would require three dimensions.

## Build and run

Use a Microphysics checkout with the multi-material Tillotson EOS
([Microphysics #2172](https://github.com/AMReX-Astro/Microphysics/pull/2172)).
Set `MICROPHYSICS_HOME` to that checkout. From this directory, using
GNU Make 4 and the default CPU build, run

```sh
make -j4
./Castro2d.gnu.ex inputs
```

For LLVM, use `make -j4 COMP=llvm` and `./Castro2d.llvm.ex inputs`.
The executable builds the models at startup. The default run stops at
2,800 s and writes plotfiles about every 700 s. Use separate output
directories for different runs.

| Input | Default | Meaning |
| --- | --- | --- |
| `problem.binary` | 1 | Set to 0 for the isolated target at rest at the origin. |
| `problem.separation` | 2 | Initial center separation in units of the sum of the two radii. Use at least 1 and keep both bodies inside the domain. |
| `problem.nsub` | 4 | Number of quadrature samples along each cell direction. |

The default grid has 200 km finest spacing. All AMR levels advance with
the same timestep. To run at 100 km, append `amr.n_cell="128 256"`.
For 50 km, append all of the following arguments.

```sh
amr.n_cell="128 256" amr.max_level=2 amr.refine.rock.max_level=2 \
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
averages mass, axial momentum, total energy, and species masses using
cylindrical volume weights. The material labels are advected through
Castro's species mechanism. The dilute ambient granite starts at rest.
It can mix with the mantle and ejecta. Clamping the ambient temperature
can change the energy of dilute material.

The spherical profiles neglect initial tides. Mapping the surface and
core boundary onto finite cells also perturbs hydrostatic balance. Check
the isolated target and compare resolutions before interpreting material
mixing or the amount of escaping mass.
