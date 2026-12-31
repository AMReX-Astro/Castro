#ifndef problem_initialize_state_data_H
#define problem_initialize_state_data_H

#include <prob_parameters.H>
#include <eos.H>
#include <numbers>

AMREX_GPU_HOST_DEVICE AMREX_INLINE
GpuArray<Real, 3> alfven_velocity (int i, int j, int k,
                                   const GeometryData& geomdata,
                                   Real phase_shift)
{
    const Real* dx = geomdata.CellSize();
    const Real* problo = geomdata.ProbLo();

    const Real x = problo[0] + dx[0] * (static_cast<Real>(i) + 0.5_rt);
    const Real y = problo[1] + dx[1] * (static_cast<Real>(j) + 0.5_rt);
    const Real z = problo[2] + dx[2] * (static_cast<Real>(k) + 0.5_rt);

    const Real phase = 2.0_rt * std::numbers::pi_v<Real> *
        (problem::k_x() * x + problem::k_y() * y + problem::k_z() * z - phase_shift);
    const Real u1 = -problem::amplitude() * std::cos(phase) / std::sqrt(problem::rho_0());
    const Real u2 = -problem::amplitude() * std::sin(phase) / std::sqrt(problem::rho_0());

    const Real u = u1 * problem::t1()[0] + u2 * problem::t2()[0];
    const Real v = u1 * problem::t1()[1] + u2 * problem::t2()[1];
    const Real w = u1 * problem::t1()[2] + u2 * problem::t2()[2];

    return {u, v, w};
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void problem_initialize_state_data (int i, int j, int k,
                                    Array4<Real> const& state,
                                    const GeometryData& geomdata)
{

    const auto vel = alfven_velocity(i, j, k, geomdata, 0.0_rt);
    const Real u = vel[0];
    const Real v = vel[1];
    const Real w = vel[2];

    state(i,j,k,URHO) = problem::rho_0();
    state(i,j,k,UMX) = problem::rho_0() * u;
    state(i,j,k,UMY) = problem::rho_0() * v;
    state(i,j,k,UMZ) = problem::rho_0() * w;

    // Castro adds the magnetic energy from the face fields.
    state(i,j,k,UEDEN) = problem::rhoe_0() +
        0.5_rt * problem::rho_0() * (u * u + v * v + w * w);
    state(i,j,k,UEINT) = problem::rhoe_0();
    state(i,j,k,UTEMP) = problem::T_0();

    for (int n = 0; n < NumSpec; n++) {
        state(i,j,k,UFS+n) = 0.0_rt;
    }
    state(i,j,k,UFS) = state(i,j,k,URHO);
}
#endif
