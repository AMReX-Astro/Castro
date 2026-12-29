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
    static_assert(AMREX_SPACEDIM == 2 && NumSpec == 2);

    const auto dx = geomdata.CellSize();
    const auto lo = geomdata.ProbLo();
    const auto& ambient_state = ambient::ambient_state;
    const int n = problem::nsub;

    Real volume = 0.0_rt;
    Real cell_mass = 0.0_rt;
    Real iron_mass = 0.0_rt;
    Real granite_mass = 0.0_rt;
    Real momentum = 0.0_rt;
    Real energy = 0.0_rt;

    // Integrate conserved quantities over the cell. Only the radius varies
    // in the cylindrical volume element across equal-sized subcells.
    for (int a = 0; a < n; ++a) {
        const Real r = lo[0] + dx[0] * (i + (a + 0.5_rt) / n);
        for (int b = 0; b < n; ++b) {
            const Real z = lo[1] + dx[1] * (j + (b + 0.5_rt) / n);
            const Real rt = std::hypot(r, z - target.z);
            const Real ri = std::hypot(r, z - impactor.z);
            point_t point{0.0_rt, ambient_state[URHO], ambient_state[UEINT] / ambient_state[URHO]};
            Real velocity = 0.0_rt;
            bool core = false;
            if (rt < target.mantle.radius()) {
                core = rt < target.core.radius();
                point = core ? sample(target.core, rt) : sample(target.mantle, rt);
                velocity = target.velocity;
            } else if (problem::binary && ri < impactor.mantle.radius()) {
                core = ri < impactor.core.radius();
                point = core ? sample(impactor.core, ri) : sample(impactor.mantle, ri);
                velocity = impactor.velocity;
            }

            const Real dm = r * point.rho;
            if (core) {
                iron_mass += dm;
            } else {
                granite_mass += dm;
            }
            volume += r;
            cell_mass += dm;
            momentum += dm * velocity;
            energy += dm * (point.e + 0.5_rt * velocity * velocity);
        }
    }

    state(i,j,k,URHO) = cell_mass / volume;
    state(i,j,k,UMX) = 0.0_rt;
    state(i,j,k,UMY) = momentum / volume;
    state(i,j,k,UMZ) = 0.0_rt;
    state(i,j,k,UEDEN) = energy / volume;
    state(i,j,k,UEINT) = (energy - 0.5_rt * momentum * momentum / cell_mass) / volume;
    state(i,j,k,UTEMP) = temperature;
    state(i,j,k,UFS + Species::Iron - 1) = iron_mass / volume;
    state(i,j,k,UFS + Species::Granite - 1) = granite_mass / volume;
}

#endif
