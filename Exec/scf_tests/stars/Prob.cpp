#include <Castro.H>
#include <Gravity.H>
#include <problem_initialize_state_data.H>

AMREX_GPU_MANAGED int problem::nstars;
AMREX_GPU_MANAGED amrex::Real problem::mass[scf::max_stars];
AMREX_GPU_MANAGED amrex::Real problem::scale[scf::max_stars];
AMREX_GPU_MANAGED scf::Centers problem::initial_centers;

void Castro::problem_post_init()
{
    if (!castro::do_scf_initial_model || !castro::do_grav || gravity->get_gravity_type() != "PoissonGrav") {
        return;
    }

    // The analytic normalization of a Lane-Emden profile is only approximate
    // on a mesh. The driver has already averaged the density down to level 0.
    const auto& state0 = get_new_data(State_Type);
    const auto gd = Geom().data();
    for (int n = 0; n < problem::nstars; ++n) {
        ReduceOps<ReduceOpSum> sum;
        ReduceData<Real> data(sum);
        using Tuple = typename decltype(data)::Type;
        for (MFIter mfi(state0, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto s = state0.const_array(mfi);
            sum.eval(mfi.tilebox(), data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> Tuple {
                const auto pos = seed_position(i, j, k, gd);
                if (scf::nearest_star(pos, problem::initial_centers, problem::nstars) != n) {
                    return {0.0_rt};
                }
                return {(s(i,j,k,URHO) - problem::ambient_dens) * geometry_util::volume(i,j,k,gd)};
            });
        }
        Real mass = amrex::get<0>(data.value());
        ParallelDescriptor::ReduceRealSum(mass);
        if (!(mass > 0.0_rt)) {
            amrex::Abort("Unresolved initial stellar model");
        }
        problem::scale[n] = problem::mass[n] / mass;
    }

    // Re-evaluate the EOS and gravity for the normalized profiles.
    const int finest = parent->finestLevel();
    for (int lev = finest; lev >= 0; --lev) {
        auto& level_data = getLevel(lev);
        auto& state_new = level_data.get_new_data(State_Type);
        const auto geomdata = level_data.Geom().data();
        for (MFIter mfi(state_new, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto s = state_new.array(mfi);
            amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                problem_initialize_state_data(i, j, k, s, geomdata);
            });
        }
        if (lev < finest) {
            level_data.avgDown();
        }
    }
    gravity->multilevel_solve_for_new_phi(0, finest);
}
