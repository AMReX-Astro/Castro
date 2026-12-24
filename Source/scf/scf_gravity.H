#ifndef CASTRO_SCF_GRAVITY_H
#define CASTRO_SCF_GRAVITY_H

#include <scf_regions.H>
#include <Gravity.H>

namespace scf {

    using namespace amrex;

    using LevelData = Vector<MultiFab>;

    /// Store the negative effective potential inside the region's cutoff.
    inline Real effective_potential (Castro& base, const LevelData& rho_old, LevelData& neg_phi_eff,
                                     Position center, Real cutoff)
    {
        for (int lev = 0; lev < rho_old.size(); ++lev) {

            auto geomdata = base.getLevel(lev).Geom().data();

            const auto& phi = base.getLevel(lev).get_new_data(PhiGrav_Type);
#ifdef _OPENMP
#pragma omp parallel
#endif
            for (MFIter mfi(phi, TilingIfNotGPU()); mfi.isValid(); ++mfi) {

                const Box& bx = mfi.tilebox();

                const auto rho = rho_old[lev].const_array(mfi);
                const auto neg_phi_eff_arr = neg_phi_eff[lev].array(mfi);
                auto phi_arr = phi.const_array(mfi);

                amrex::ParallelFor(bx,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const auto coord = geomdata.Coord();

                    auto r = relative_position(i, j, k, geomdata);

                    auto omega = get_omega_vec(geomdata, j);
                    // Beyond the region the centrifugal term can make H positive again.
                    const Real phi_rot = do_rotation ? rotational_potential(r, omega, coord) : 0.0_rt;
                    const Real r2 = (Position(r) - center).radSquared();
                    if (rho(i,j,k) == 0.0_rt || r2 > cutoff * cutoff) {
                        neg_phi_eff_arr(i,j,k) = std::numeric_limits<Real>::lowest();
                        return;
                    }

                    neg_phi_eff_arr(i,j,k) = -phi_arr(i,j,k) - phi_rot;
                });

            }

        }

        Real potential_depth = 0.0_rt;
        for (const auto& phi : neg_phi_eff) {
            potential_depth = std::max(potential_depth, phi.max(0));
        }

        if (!(potential_depth > 0.0_rt)) {
            amrex::Abort("SCF found no potential well. Check the initial density and domain size.");
        }
        return potential_depth;
    }

    /// Compute g = -grad(Phi) on the final hierarchy and synchronize coarse levels.
    inline void update_gravity (Castro& base, Gravity& grav, int finest)
    {
        for (int lev = 0; lev <= finest; ++lev) {
            auto& level = base.getLevel(lev);
            grav.get_new_grav_vector(lev, level.get_new_data(Gravity_Type),
                                     level.get_state_data(Gravity_Type).curTime());
        }
        for (int lev = finest-1; lev >= 0; --lev) {
            base.getLevel(lev).avgDown();
        }
    }

    /// Regridding may change the finest level before the multilevel Poisson solve.
    inline void solve_poisson (Amr& hierarchy, Gravity& grav, Real time)
    {
        if (hierarchy.maxLevel() > 0) {
            hierarchy.regrid(0, time);
        }
        grav.multilevel_solve_for_new_phi(0, hierarchy.finestLevel());
    }

} // namespace scf
#endif
