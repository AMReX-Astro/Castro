#ifndef problem_post_scf_H
#define problem_post_scf_H

#include <wdmerger_util.H>

/// Check each star using wdmerger's stellar masks and the final gravity field.
inline void check_binary (Castro& star, int finest, Real period, Real kinetic, Real binding, Real virial)
{
    if (!problem::check_scf) {
        return;
    }
    constexpr Real tol = 0.01_rt;
    if (!(period == castro::rotational_period && period > 0.0_rt &&
          kinetic > 0.0_rt && binding < 0.0_rt && virial < tol)) {
        amrex::Abort("SCF binary failed the rotation or virial check");
    }

    const int axis = problem::axis_1 - 1;
    const Real omega2 = get_omega() * get_omega();
    Real barycenter = 0.0_rt;
    Real separation = 0.0_rt;

    for (int n = 0; n < 2; ++n) {
        ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum> sums;
        ReduceData<Real, Real, Real> data(sums);
        using Tuple = typename decltype(data)::Type;
        for (int lev = 0; lev <= finest; ++lev) {
            auto& level = star.getLevel(lev);
            const auto gd = level.Geom().data();
            const auto& state = level.get_new_data(State_Type);
            const auto& gravity = level.get_new_data(Gravity_Type);
            const MultiFab* mask = lev < finest ? &star.getLevel(lev+1).build_fine_mask() : nullptr;
            for (MFIter mfi(state, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const auto s = state.const_array(mfi);
                const auto g = gravity.const_array(mfi);
                const auto valid = mask ? mask->const_array(mfi) : Array4<const Real>{};
                sums.eval(mfi.tilebox(), data,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) -> Tuple {
                    const Real rho = s(i,j,k,URHO);
                    if ((valid && !valid(i,j,k)) || stellar_mask(i,j,k,gd,rho,n == 0) < 0.0_rt) {
                        return {0.0_rt, 0.0_rt, 0.0_rt};
                    }
                    GpuArray<Real, 3> r{};
                    position(i, j, k, gd, r);
                    const Real dm = rho * geometry_util::volume(i, j, k, gd);
                    return {dm, dm * (r[axis] - problem::center[axis]), dm * g(i,j,k,axis)};
                });
            }
        }

        const auto result = data.value();
        Real totals[] = {amrex::get<0>(result), amrex::get<1>(result), amrex::get<2>(result)};
        ParallelDescriptor::ReduceRealSum(totals, 3);
        const Real target = n == 0 ? problem::mass_P : problem::mass_S;
        if (!(std::abs(totals[0] / target - 1.0_rt) < castro::scf_relax_tol)) {
            amrex::Abort("SCF binary missed a component mass");
        }

        const Real x = totals[1] / totals[0];
        const Real force_error = std::abs(1.0_rt + totals[2] / (omega2 * totals[1]));
        Print() << "Star " << n+1 << " center (cm) = " << x << " relative force error = " << force_error << "\n";
        if (!(force_error < tol)) {
            amrex::Abort("SCF binary failed the orbital force check");
        }
        barycenter += totals[1];
        separation += n == 0 ? -x : x;
    }

    const Real total = problem::mass_P + problem::mass_S;
    const Real kepler = std::cbrt(C::Gconst * total / omega2);
    if (!(std::abs(barycenter / total) < castro::scf_relax_tol * separation &&
          std::abs(separation / kepler - 1.0_rt) < tol)) {
        amrex::Abort("SCF binary failed the barycenter or separation check");
    }
}

/// Run the usual initialization diagnostics on the relaxed state.
inline void problem_post_scf (Castro& base, int finest, const scf::Centers&, int count,
                              Real, Real, Real, Real period, Real kinetic, Real binding, Real virial)
{
    if (count != 2) {
        amrex::Abort("wdmerger requires two disconnected SCF regions on the base grid");
    }
    check_binary(base, finest, period, kinetic, binding, virial);
    base.problem_post_timestep();
}
#endif
