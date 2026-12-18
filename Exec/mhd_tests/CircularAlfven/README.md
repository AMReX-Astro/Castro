# Circularly polarized Alfvén wave

This problem tests the convergence of the CTU MHD solver on a smooth,
finite-amplitude wave. The transverse magnetic field rotates as the wave
propagates, but its magnitude stays constant. The magnetic pressure is
therefore uniform, and the wave is an exact nonlinear solution of ideal
MHD. After one period the solution returns to the initial state.

The test follows [Gardiner & Stone (2008), §6.3](https://arxiv.org/pdf/0712.2634#page=22),
*An unsplit Godunov method for ideal MHD via constrained transport in three
dimensions*. Here the propagation direction is set by the input wave vector.

## Initial conditions

The wave vector k is given in cycles per unit length by `problem.k_x`,
`problem.k_y`, and `problem.k_z`. The unit vector n points along k.
The transverse unit vectors t₁ and t₂ span the plane in which the field
rotates. For the default wave along the x–y diagonal,

    k  = (1, 1, 0)
    n  = k / |k| = (1, 1, 0) / √2
    t₁ = (−1, 1, 0) / √2
    t₂ = n × t₁ = (0, 0, 1)

In Castro's magnetic field units, the Alfvén speed, wavelength, and
period are

    vₐ = B₀ / √ρ₀
    λ  = 1 / |k|
    T  = λ / |vₐ|

The exact solution at position x and time t is

    φ  = 2π (k · x − |k| vₐ t)
    δB = A (t₁ cos φ + t₂ sin φ)

    B  = B₀ n + δB
    u  = −δB / √ρ₀
    ρ  = ρ₀
    p  = p₀

The default inputs use ρ₀ = 1, p₀ = 0.1, B₀ = 1, A = 0.1
(`problem.amplitude`), and γ = 5/3.

The velocity is sampled at cell centers. Each normal magnetic field
component is averaged analytically over its face. For example, on an
x-face the average of δBₓ is its value at the face center multiplied by

    sinc(π k_y Δy) sinc(π k_z Δz)

where sinc(θ) = sin(θ) / θ and sinc(0) = 1. These face averages give
zero discrete divergence to roundoff.

## Running the problem

From `Exec/mhd_tests/CircularAlfven`, build the executable with

```bash
make -j4 USE_MPI=FALSE
```

The box is periodic in all directions. Choose a nonzero k such that
k_x L_x, k_y L_y, and k_z L_z are integers, where L is the box length
along each axis.
If you change the wave vector, background field, or density, set
`stop_time` to the new period T = 1 / (|k| |vₐ|).

### Diagonal in the x–y plane (default)

The default wave has k = (1, 1, 0) and T = 1/√2. The solution is
independent of z.

```bash
./Castro3d.gnu.ex inputs
```

### Grid-aligned along x

For k = (1, 0, 0), the period is T = 1.

```bash
./Castro3d.gnu.ex inputs problem.k_y=0 stop_time=1 amr.plot_file=x_plt
```

### Oblique in three dimensions

For a wave that varies in all three directions, use a unit cube with
k = (1, 2, 3) and T = 1/√14.

```bash
./Castro3d.gnu.ex inputs geometry.prob_hi="1 1 1" amr.n_cell="32 32 32" \
    problem.k_y=2 problem.k_z=3 stop_time=0.2672612419124244 amr.plot_file=xyz_plt
```

## Measuring convergence

At the end of each run, `problem_post_simulation()` prints the error in
each velocity and magnetic field component against the exact solution
at the final simulation time. This also works for a fraction of a period
and with plotfiles disabled.

Velocity is compared at cell centers. The magnetic field is compared
against analytic face averages, counting only the low face of each cell
in each direction so that shared and periodic faces count once.

For a component error e, the reported norms are

    L-1   = mean(|e|)
    L-2   = √mean(e²)
    L-inf = max(|e|)

Let E(N) be one of these norms for N cells along the x-axis.
The observed order of convergence is

    order = log₂(E(N) / E(2N))

Check the maximum absolute `Div_B` separately. It should remain near roundoff.

For the default domain, double all three cell counts together to keep the
cells cubic. Use the same CFL number at every resolution. For example,

```bash
for n in 32 64 128; do
    ./Castro3d.gnu.ex inputs amr.n_cell="$n $n $((n / 4))" \
        amr.plot_file="n${n}_plt"
done
```

Repeat with `castro.ppm_type=1` for PPM, using a different plotfile
prefix. The default is PLM (`castro.ppm_type=0`).
