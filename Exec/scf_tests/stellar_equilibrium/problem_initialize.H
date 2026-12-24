#ifndef problem_initialize_H
#define problem_initialize_H

#include <AMReX_ParmParse.H>
#include <fundamental_constants.H>
#include <problem_initialize_state_data.H>
#include <scf_orbit.H>

/// Set the seed positions and normalize each density profile to its requested mass.
AMREX_INLINE
void problem_initialize ()
{
    amrex::Vector<amrex::Real> masses;
    amrex::ParmParse("problem").getarr("mass", masses);
    for (auto& mass : masses) {
        mass *= C::M_solar;
    }
    // Keep the seed arrays alive for grid initialization and release them
    // before AMReX tears down the managed arena.
    static scf::Centers centers;
    static amrex::Gpu::ManagedVector<Real> mass_data, scale_data;
    centers = scf::initial_centers(masses, castro::rot_axis == 1 ? 1 : 0);
    mass_data.resize(masses.size());
    scale_data.resize(masses.size());
    amrex::ExecOnFinalize([] {
        centers = scf::Centers{};
        mass_data = amrex::Gpu::ManagedVector<Real>{};
        scale_data = amrex::Gpu::ManagedVector<Real>{};
    });
    problem::initial_centers = centers.data();
    problem::mass = mass_data.data();
    problem::scale = scale_data.data();
    problem::nstars = static_cast<int>(masses.size());
    for (int n = 0; n < problem::nstars; ++n) {
        problem::mass[n] = masses[n];
        problem::scale[n] = 1.0_rt;
    }

    if (!castro::do_scf_initial_model) {
        return;
    }

    // Normalize the sampled profiles before the initial gravity solve.
    amrex::Vector<int> cells;
    amrex::ParmParse("amr").getarr("n_cell", cells, 0, AMREX_SPACEDIM);
    const amrex::Box domain(amrex::IntVect(0), amrex::IntVect(cells) - 1);
    const auto gd = amrex::Geometry(domain).data();
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        problem::base_dx[d] = gd.CellSize(d);
    }
    for (int n = 0; n < problem::nstars; ++n) {
        amrex::ReduceOps<amrex::ReduceOpSum> sum;
        amrex::ReduceData<amrex::Real> data(sum);
        using Tuple = typename decltype(data)::Type;
        sum.eval(domain, data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> Tuple {
            const auto pos = seed_position(i, j, k, gd);
            if (scf::nearest_star(pos, problem::initial_centers, problem::nstars) != n) {
                return {0.0_rt};
            }
            return {seed_density(pos, n) * geometry_util::volume(i,j,k,gd)};
        });
        const Real mass = amrex::get<0>(data.value());
        if (!(mass > 0.0_rt)) {
            amrex::Abort("Unresolved initial stellar model");
        }
        problem::scale[n] = problem::mass[n] / mass;
    }
}
#endif
