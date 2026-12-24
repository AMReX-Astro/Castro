#ifndef problem_initialize_state_data_H
#define problem_initialize_state_data_H

#include <prob_parameters.H>
#include <stellar_data.H>
#include <eos.H>
#include <Castro_util.H>
#include <numbers>

/// Locate the parent base cell relative to the system center.
AMREX_GPU_HOST_DEVICE AMREX_INLINE
scf::Position seed_position (int i, int j, int k, const GeometryData& geomdata)
{
    amrex::GpuArray<Real, 3> pos{};
    position(i, j, k, geomdata, pos);
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        // Refined cells inherit the base-cell average so refinement preserves
        // the discrete mass of the seed.
        const Real dx = problem::base_dx[d];
        if (dx > geomdata.CellSize(d)) {
            const Real lo = geomdata.ProbLo(d);
            pos[d] = lo + (std::floor((pos[d] - lo) / dx) + 0.5_rt) * dx;
        }
        pos[d] -= problem::center[d];
    }
    return pos;
}

/// Density above ambient for the index-one Lane-Emden seed.
AMREX_GPU_HOST_DEVICE AMREX_INLINE
Real seed_density (const scf::Position& pos, int star)
{
    constexpr Real R = 1.e9_rt;
    constexpr Real pi = std::numbers::pi_v<Real>;
    const Real r = (pos - problem::initial_centers[star]).vectorLength();
    if (r >= R) {
        return 0.0_rt;
    }
    const Real rho_c = pi * problem::mass[star] / (4.0_rt * R*R*R);
    const Real x = pi * r / R;
    return rho_c * (x > 0.0_rt ? std::sin(x) / x : 1.0_rt);
}

/// Fill a cell with the stellar seed or the ambient state.
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void problem_initialize_state_data (int i, int j, int k, Array4<Real> const& state, const GeometryData& geomdata)
{
    const auto pos = seed_position(i, j, k, geomdata);
    const int star = scf::nearest_star(pos, problem::initial_centers, problem::nstars);
    state(i,j,k,URHO) = problem::ambient_dens + problem::scale[star] * seed_density(pos, star);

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
