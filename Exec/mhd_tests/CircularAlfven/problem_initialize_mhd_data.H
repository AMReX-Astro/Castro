#ifndef problem_initialize_mhd_data_H
#define problem_initialize_mhd_data_H

#include <prob_parameters.H>
#include <numbers>

AMREX_GPU_HOST_DEVICE AMREX_INLINE
Real alfven_face_field (int i, int j, int k, int ibdir,
                        const GeometryData& geomdata, Real phase_shift)
{
    const Real* dx = geomdata.CellSize();
    const Real* problo = geomdata.ProbLo();

    const int index[3] = {i, j, k};
    const Real wave_number[3] = {problem::k_x(), problem::k_y(), problem::k_z()};

    // At t = 0 the magnetic field is
    //
    //   B = B₀ n + A (t₁ cos φ + t₂ sin φ)
    //   φ = 2π (k_x x + k_y y + k_z z)
    //
    // For example, on an x-face with center (x_f, y_c, z_c), we need
    //
    //   <B_x> = 1/(Δy Δz) ∫∫ B_x(x_f, y_c + η, z_c + ζ) dη dζ
    //
    // where η runs from −Δy/2 to Δy/2 and ζ from −Δz/2 to Δz/2.
    // At fixed ζ, let φ_c be the phase at η = 0.  Averaging in y gives
    //
    //   1/Δy ∫ cos(φ_c + 2π k_y η) dη = cos(φ_c) sin(π k_y Δy)/(π k_y Δy)
    //                                 = cos(φ_c) sinc(π k_y Δy)
    //
    // The same factor multiplies sin(φ_c).  Averaging in z gives a
    // second factor, so we evaluate the wave at the face center with
    // amplitude A sinc(π k_y Δy) sinc(π k_z Δz), where sinc(0) = 1.
    // These exact face averages preserve zero divergence to roundoff.
    Real phase = 0.0_rt;
    Real amplitude = problem::amplitude();
    for (int d = 0; d < 3; ++d) {
        const Real offset = d == ibdir ? 0.0_rt : 0.5_rt;
        const Real x = problo[d] + dx[d] * (static_cast<Real>(index[d]) + offset);
        phase += wave_number[d] * x;

        // Multiply by sinc(arg) in each transverse direction, skipping sinc(0) = 1.
        if (d != ibdir && wave_number[d] != 0.0_rt) {
            const Real arg = std::numbers::pi_v<Real> * wave_number[d] * dx[d];
            amplitude *= std::sin(arg) / arg;
        }
    }
    phase = 2.0_rt * std::numbers::pi_v<Real> * (phase - phase_shift);

    return problem::B_0() * problem::normal()[ibdir] +
        amplitude * (problem::t1()[ibdir] * std::cos(phase) +
                     problem::t2()[ibdir] * std::sin(phase));
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void problem_initialize_mhd_data (int i, int j, int k,
                                  Array4<Real> const& B, const int ibdir,
                                  const GeometryData& geomdata)
{

    B(i,j,k) = alfven_face_field(i, j, k, ibdir, geomdata, 0.0_rt);
}
#endif
