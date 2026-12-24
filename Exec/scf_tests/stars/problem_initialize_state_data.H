#ifndef problem_initialize_state_data_H
#define problem_initialize_state_data_H

#include <prob_parameters.H>
#include <stellar_data.H>
#include <eos.H>
#include <Castro_util.H>
#include <numbers>

AMREX_GPU_HOST_DEVICE AMREX_INLINE
scf::Position seed_position (int i, int j, int k, const GeometryData& geomdata)
{
    amrex::GpuArray<Real, 3> pos{};
    position(i, j, k, geomdata, pos);
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        pos[d] -= problem::center[d];
    }

    return pos;
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void problem_initialize_state_data (int i, int j, int k, Array4<Real> const& state, const GeometryData& geomdata)
{
    const auto pos = seed_position(i, j, k, geomdata);
    // Seed each star with an n = 1 Lane-Emden profile normalized to its target mass.
    const int star = scf::nearest_star(pos, problem::initial_centers, problem::nstars);
    const Real r = (pos - problem::initial_centers[star]).vectorLength();
    state(i,j,k,URHO) = problem::ambient_dens;
    constexpr Real R = 1.e9_rt; // Trial radius in cm for the initial models
    if (r < R) {
        constexpr Real pi = std::numbers::pi_v<Real>;
        const Real rho_c = pi * problem::mass[star] / (4.0_rt * R*R*R);
        const Real x = pi * r / R;
        state(i,j,k,URHO) += problem::scale[star] * rho_c * (x > 0.0_rt ? std::sin(x) / x : 1.0_rt);
    }

    state(i,j,k,UMX) = 0.0_rt;
    state(i,j,k,UMY) = 0.0_rt;
    state(i,j,k,UMZ) = 0.0_rt;

    state(i,j,k,UTEMP) = problem::temperature;
    for (int n = 0; n < NumSpec; n++) {
        state(i,j,k,UFS+n) = state(i,j,k,URHO) / static_cast<Real>(NumSpec);
    }

    eos_t eos_state;
    eos_state.rho = state(i,j,k,URHO);
    eos_state.T = state(i,j,k,UTEMP);
    for (int n = 0; n < NumSpec; n++) {
        eos_state.xn[n] = state(i,j,k,UFS+n) / state(i,j,k,URHO);
    }

    eos(eos_input_rt, eos_state);

    state(i,j,k,UEINT) = eos_state.e * state(i,j,k,URHO);
    state(i,j,k,UEDEN) = state(i,j,k,UEINT) +
        0.5_rt * (state(i,j,k,UMX) * state(i,j,k,UMX) +
                  state(i,j,k,UMY) * state(i,j,k,UMY) +
                  state(i,j,k,UMZ) * state(i,j,k,UMZ)) / state(i,j,k,URHO);

}
#endif
