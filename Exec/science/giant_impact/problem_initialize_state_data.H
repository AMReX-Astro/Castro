#ifndef problem_initialize_state_data_H
#define problem_initialize_state_data_H

#include <ambient.H>
#include <fundamental_constants.H>
#include <prob_parameters.H>
#include <initial_model.H>

namespace giant_impact {

// Interpolate within one layer so that the core boundary stays sharp.
AMREX_GPU_HOST_DEVICE AMREX_INLINE
point_t sample (const layer_t& layer, Real radius)
{
    const auto& table = layer.data;
    int lo = 0;
    int hi = layer.n - 1;
    while (hi - lo > 1) {
        const auto mid = (lo + hi) / 2;
        if (table[mid].r < radius) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    const auto& left = table[lo];
    const auto& right = table[hi];
    const auto f = (radius - left.r) / (right.r - left.r);
    return {radius, std::lerp(left.rho, right.rho, f), std::lerp(left.e, right.e, f)};
}

} // namespace giant_impact

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void problem_initialize_state_data (int i, int j, int k, Array4<Real> const& state,
                                    const GeometryData& geomdata)
{
    using namespace giant_impact;
    static_assert(AMREX_SPACEDIM == 2 || AMREX_SPACEDIM == 3);
    static_assert(NumSpec == 2);

    const auto dx = geomdata.CellSize();
    const auto lo = geomdata.ProbLo();
    const auto& ambient_state = ambient::ambient_state;
    const int n = problem::nsub;
    const auto& target = model_storage::get().target;
    const auto& impactor = model_storage::get().impactor;

    Real volume = 0.0_rt;
    Real cell_mass = 0.0_rt;
    Real core_mass = 0.0_rt;
    Real mantle_mass = 0.0_rt;
    Real xmom = 0.0_rt;
    Real ymom = 0.0_rt;
    Real energy = 0.0_rt;

    // In R-Z the first coordinate is cylindrical radius and the volume
    // weight is proportional to it. Cartesian subcells have equal volume.
    const int nz = AMREX_SPACEDIM == 3 ? n : 1;
    for (int c = 0; c < nz; ++c) {
#if AMREX_SPACEDIM == 3
        const Real z = lo[2] + dx[2] * (k + (c + 0.5_rt) / n);
#else
        constexpr Real z = 0.0_rt;
#endif
        for (int b = 0; b < n; ++b) {
            const Real y = lo[1] + dx[1] * (j + (b + 0.5_rt) / n);
            for (int a = 0; a < n; ++a) {
                const Real x = lo[0] + dx[0] * (i + (a + 0.5_rt) / n);
                const Real weight = AMREX_SPACEDIM == 3 ? 1.0_rt : x;
                const Real r2 = x * x + z * z;
                const Real rt = std::sqrt(r2 + (y - target.y) * (y - target.y));
                const Real ri = std::sqrt(r2 + (y - impactor.y) * (y - impactor.y));

                const model_t* body = nullptr;
                Real radius = 0.0_rt;
                if (rt < target.mantle.radius()) {
                    body = &target;
                    radius = rt;
                } else if (problem::binary && ri < impactor.mantle.radius()) {
                    body = &impactor;
                    radius = ri;
                }

                volume += weight;
                if (body == nullptr) {
                    const Real dm = weight * ambient_state[URHO];
                    cell_mass += dm;
                    mantle_mass += dm;
                    energy += weight * ambient_state[UEINT];
                    continue;
                }

                const bool core = radius < body->core.radius();
                const auto point = sample(core ? body->core : body->mantle, radius);
                const Real dm = weight * point.rho;
                if (core) {
                    core_mass += dm;
                } else {
                    mantle_mass += dm;
                }
                cell_mass += dm;
                xmom += dm * body->vx;
                ymom += dm * body->vy;
                energy += dm * (point.e + 0.5_rt * (body->vx * body->vx + body->vy * body->vy));
            }
        }
    }

    state(i,j,k,URHO) = cell_mass / volume;
    state(i,j,k,UMX) = xmom / volume;
    state(i,j,k,UMY) = ymom / volume;
    state(i,j,k,UMZ) = 0.0_rt;
    state(i,j,k,UEDEN) = energy / volume;
    state(i,j,k,UEINT) = (energy - 0.5_rt * (xmom * xmom + ymom * ymom) / cell_mass) / volume;
    state(i,j,k,UTEMP) = temperature;
    state(i,j,k,UFS + Species::Fesi - 1) = core_mass / volume;
    state(i,j,k,UFS + Species::Fo - 1) = mantle_mass / volume;
}

#endif
