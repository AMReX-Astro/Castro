#ifndef CASTRO_SCF_FIXED_POINT_H
#define CASTRO_SCF_FIXED_POINT_H

#include <scf_diagnostics.H>
#include <scf_orbit.H>
#include <AMReX_GpuPrint.H>
#include <numbers>

namespace scf::fixed_point {

    using namespace amrex;

    // Per-region working data for the constrained fixed-point iteration.
    struct Correction {
        Position acceleration{};
        Position previous_residual{};

        // Response for the current Bernoulli iterate.
        Real mass{};
        Real peak{};
        Real volume{};
        RealVectND<2> moment{};
        Real dM_dC{};
        RealVectND<2> dM_db{};
        GpuArray<Real, 3> dQ_db{}; // Symmetric planar response (xx, xy, yy).
        Real norm{};
    };

    /// Store a fluid at rest in the rotating frame.
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    void set_state (const Array4<Real>& state_arr, int i, int j, int k, const scf_eos_t& eos_state)
    {
        state_arr(i,j,k,URHO)  = eos_state.rho;
        state_arr(i,j,k,UTEMP) = eos_state.T;
        state_arr(i,j,k,UEINT) = state_arr(i,j,k,URHO) * eos_state.e;
        for (int n = 0; n < NumSpec; ++n) {
            state_arr(i,j,k,UFS+n) = state_arr(i,j,k,URHO) * eos_state.xn[n];
        }

#if NAUX_NET > 0
        for (int n = 0; n < NumAux; ++n) {
            state_arr(i,j,k,UFX+n) = eos_state.rho * eos_state.aux[n];
        }
#endif

        state_arr(i,j,k,UMX) = 0.0_rt;
        state_arr(i,j,k,UMY) = 0.0_rt;
        state_arr(i,j,k,UMZ) = 0.0_rt;

        state_arr(i,j,k,UEDEN) = state_arr(i,j,k,UEINT);
    }

    /// Evaluate the density, mass, first moment and their derivatives at fixed potential.
    inline void evaluate_trial (Castro& base, const LevelData& rho_old, const LevelData& neg_phi_eff,
                                Vector<Region>& regions, const Position* centers, Correction& correction, int region)
    {
        auto& component = regions[region];
        const int count = static_cast<int>(regions.size());
        const int axis_x = count > 1 ? rot_axis % 3 : 0;
        const int axis_y = count > 1 ? (rot_axis + 1) % 3 : 1;
        const Barotrope barotrope(component.surface);
        const Real bernoulli = component.bernoulli;
        const auto accel = correction.acceleration;

        // Accumulate over uncovered cells from all levels for this iterate only.
        correction.mass = 0.0_rt;
        correction.moment = {};
        correction.dM_dC = 0.0_rt;
        correction.dM_db = {};
        correction.dQ_db = {};
        correction.norm = 0.0_rt;
        correction.peak = 0.0_rt;
        correction.volume = 0.0_rt;
        component.edge = 0.0_rt;

        for (int lev = 0; lev < rho_old.size(); ++lev) {

            const auto geomdata = base.getLevel(lev).Geom().data();
            auto& state = base.getLevel(lev).get_new_data(State_Type);
            ReduceOps<ReduceOpMax, ReduceOpSum, ReduceOpSum, ReduceOpMax, ReduceOpSum, ReduceOpMax,
                      ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum,
                      ReduceOpSum, ReduceOpSum, ReduceOpSum> reduce_op;
            ReduceData<Real, Real, Real, Real, Real, Real, Real, Real, Real, Real, Real, Real, Real> reduce_data(reduce_op);
            using ReduceTuple = typename decltype(reduce_data)::Type;

#ifdef _OPENMP
#pragma omp parallel
#endif
            for (MFIter mfi(state, TilingIfNotGPU()); mfi.isValid(); ++mfi) {

                const Box& bx = mfi.tilebox();

                const auto neg_phi_eff_arr = neg_phi_eff[lev].const_array(mfi);
                const auto state_arr = state.array(mfi);
                const auto old_density = rho_old[lev].const_array(mfi);

                reduce_op.eval(bx, reduce_data,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
                {
                    Real norm = 0.0;
                    Real dm = 0.0_rt, dmdc = 0.0_rt, rho = 0.0_rt, dv = 0.0_rt, extent = 0.0_rt;

                    const Position r = relative_position(i, j, k, geomdata);
                    const Position dr = r - centers[region];
                    const Real x = dr[axis_x];
                    const Real y = dr[axis_y];

                    // Masked coarse cells will be filled by averaging down.
                    const Real old_rho = old_density(i,j,k);
                    if (old_rho > 0.0_rt && nearest_star(r, centers, count) == region) {

                        const Real H = bernoulli + neg_phi_eff_arr(i,j,k) + accel.dotProduct(dr);

                        scf_eos_t eos_state;
                        eos_state.rho = state_arr(i,j,k,URHO);
#if NAUX_NET > 0
                        for (int n = 0; n < NumAux; ++n) {
                            eos_state.aux[n] = state_arr(i,j,k,UFX+n) / eos_state.rho;
                        }
#endif
                        barotrope.invert_enthalpy(H, eos_state);
                        if (!eos_state.converged) {
                            AMREX_DEVICE_PRINTF("SCF region %d, level %d, cell (%d,%d,%d): T = %g, H = %g, rho = %g\n",
                                                region+1, lev, i, j, k, eos_state.T, H, eos_state.rho);
                            amrex::Abort("SCF density inversion failed to converge");
                        }
                        set_state(state_arr, i, j, k, eos_state);

                        rho = eos_state.rho;
                        norm = std::abs(rho - old_rho);
                        if (H > 0.0_rt) {
                            dv = geometry_util::volume(i, j, k, geomdata);
                            dm = (rho - barotrope.rho_surface) * dv;
                            dmdc = barotrope.drho_dH(eos_state) * dv;
                            extent = dr.vectorLength() + geomdata.CellSize(0);
                        }
                    }

                    return {norm, dm, dmdc, rho, dv, extent, x*dm, y*dm, x*dmdc, y*dmdc,
                            x*x*dmdc, x*y*dmdc, y*y*dmdc};
                });

            }

            ReduceTuple hv = reduce_data.value();
            correction.norm = amrex::max(correction.norm, amrex::get<0>(hv));
            correction.mass += amrex::get<1>(hv);
            correction.dM_dC += amrex::get<2>(hv);
            correction.peak = amrex::max(correction.peak, amrex::get<3>(hv));
            correction.volume += amrex::get<4>(hv);
            component.edge = amrex::max(component.edge, amrex::get<5>(hv));
            correction.moment[0] += amrex::get<6>(hv);
            correction.moment[1] += amrex::get<7>(hv);
            correction.dM_db[0] += amrex::get<8>(hv);
            correction.dM_db[1] += amrex::get<9>(hv);
            correction.dQ_db[0] += amrex::get<10>(hv);
            correction.dQ_db[1] += amrex::get<11>(hv);
            correction.dQ_db[2] += amrex::get<12>(hv);
        }

        ParallelDescriptor::ReduceRealSum(correction.mass);
        ParallelDescriptor::ReduceRealSum(correction.dM_dC);
        if (count > 1) {
            ParallelDescriptor::ReduceRealSum(correction.moment.dataPtr(), 2);
            ParallelDescriptor::ReduceRealSum(correction.dM_db.dataPtr(), 2);
            ParallelDescriptor::ReduceRealSum(correction.dQ_db.data(), 3);
        }
    }

    /// Solve for the mass and both planar first moments. Eliminate dC first,
    /// using dQ/dC = dM/db to obtain the symmetric response at fixed mass.
    inline void newton_step (Region& region, Correction& correction, Real potential_depth, bool constrain_center)
    {
        Real dC = (region.target_mass - correction.mass) / correction.dM_dC;
        if (constrain_center) {
            const auto& m = correction.dM_db;
            const auto rhs = -(correction.moment + m * dC);
            const Real xx = correction.dQ_db[0] - m[0] * m[0] / correction.dM_dC;
            const Real xy = correction.dQ_db[1] - m[0] * m[1] / correction.dM_dC;
            const Real yy = correction.dQ_db[2] - m[1] * m[1] / correction.dM_dC;
            const Real det = xx * yy - xy * xy;
            if (!(xx > 0.0_rt && det > 0.0_rt)) {
                amrex::Abort("SCF cannot resolve the stellar moments in the orbital plane. Check the grid resolution.");
            }
            const RealVectND<2> db((yy * rhs[0] - xy * rhs[1]) / det,
                                   (xx * rhs[1] - xy * rhs[0]) / det);
            correction.acceleration[rot_axis % 3] += db[0];
            correction.acceleration[(rot_axis + 1) % 3] += db[1];
            dC -= m.dotProduct(db) / correction.dM_dC;
        }
        const Real bound = 0.5_rt * (potential_depth + region.bernoulli);
        region.bernoulli += std::clamp(dC, -bound, bound);
    }

    /// Solve the stellar constraints while the gravitational potential stays fixed.
    inline void solve_bernoulli (Castro& base, const LevelData& rho_old, const LevelData& neg_phi_eff,
                                 Vector<Region>& regions, const Position* centers, Correction& correction, int region,
                                 Real potential_depth, bool first_iteration)
    {
        auto& component = regions[region];
        const bool multiple = regions.size() > 1;
        const Real moment_scale = component.target_mass * component.center.vectorLength();

        // Half the central potential is the surface potential for an n = 1 polytrope.
        if (first_iteration || component.bernoulli <= -potential_depth) {
            component.bernoulli = -0.5_rt * potential_depth;
        }

        for (int iter = 1; ; ++iter) {
            evaluate_trial(base, rho_old, neg_phi_eff, regions, centers, correction, region);
            if (std::abs(correction.mass / component.target_mass - 1.0_rt) < 0.1_rt * scf_relax_tol &&
                (!multiple || correction.moment.vectorLength() < 1.e-5_rt * scf_relax_tol * moment_scale)) {
                ParallelDescriptor::ReduceRealMax(correction.peak);
                ParallelDescriptor::ReduceRealMax(correction.norm);
                ParallelDescriptor::ReduceRealSum(correction.volume);
                ParallelDescriptor::ReduceRealMax(component.edge);
                return;
            }
            if (iter >= 30 || !(correction.dM_dC > 0.0_rt)) {
                std::ostringstream msg;
                msg << "SCF region " << region+1 << ", Bernoulli iteration " << iter
                    << ": mass = " << correction.mass / C::M_solar << ", target = "
                    << component.target_mass / C::M_solar << " solar masses";
                if (multiple) {
                    msg << ", relative first moment = " << correction.moment.vectorLength() / moment_scale;
                }
                msg << (correction.dM_dC > 0.0_rt ? ". Stellar constraints did not converge."
                                             : ". No positive mass response. Check the resolved stellar core.");
                amrex::Abort(msg.str());
            }
            newton_step(component, correction, potential_depth, multiple);
        }
    }

    /// Solve H = C - Phi_eff + b dot x at fixed gravity, subject to M = M_target and Q = 0.
    inline void solve_density (Castro& base, int finest_level, Vector<Region>& regions, Vector<Correction>& corrections,
                               bool first_iteration)
    {
        // The potential stays fixed during the Bernoulli solve. Update the state
        // in place, retaining the old density for the convergence test.
        LevelData rho_old(finest_level + 1);
        LevelData neg_phi_eff(finest_level + 1);
        for (int lev = 0; lev <= finest_level; ++lev) {
            const auto& state = base.getLevel(lev).get_new_data(State_Type);
            rho_old[lev].define(state.boxArray(), state.DistributionMap(), 1, 0);
            neg_phi_eff[lev].define(state.boxArray(), state.DistributionMap(), 1, 0);
            MultiFab::Copy(rho_old[lev], state, URHO, 0, 1, 0);
            if (lev < finest_level) {
                const auto& mask = base.getLevel(lev+1).build_fine_mask();
                MultiFab::Multiply(rho_old[lev], mask, 0, 0, 1, 0);
            }
        }

        const auto centers = region_centers(regions);
        for (int region = 0; region < regions.size(); ++region) {
            const Real cutoff = radial_limit(base.Geom(), regions, region);
            const Real depth = effective_potential(base, rho_old, neg_phi_eff,
                                                   regions[region].center, cutoff);
            solve_bernoulli(base, rho_old, neg_phi_eff, regions, centers.data(), corrections[region], region,
                            depth, first_iteration);
        }

        for (int lev = finest_level-1; lev >= 0; --lev) {
            base.getLevel(lev).avgDown();
        }
    }

    /// Only differences in the artificial accelerations affect the relative orbit.
    /// The physical residual has the opposite sign from the centering term.
    inline Centers orbital_residual (const Vector<Region>& regions, const Vector<Correction>& corrections)
    {
        Centers residual(regions.size());
        Position mean{};
        Real total = 0.0_rt;
        for (int n = 0; n < regions.size(); ++n) {
            mean += corrections[n].acceleration * regions[n].target_mass;
            total += regions[n].target_mass;
        }
        mean /= total;
        for (int n = 0; n < regions.size(); ++n) {
            residual[n] = mean - corrections[n].acceleration;
        }
        return residual;
    }

    /// Check equilibrium before moving the stellar centers.
    inline bool finalize_iteration (Vector<Region>& regions, Vector<Correction>& corrections,
                                    const Equilibrium& model, int iter)
    {
        const bool multiple = regions.size() > 1;
        Real density_error = 0.0_rt;
        Real peak_density = 0.0_rt;
        Real force_error = 0.0_rt;
        Real force_change = 0.0_rt;
        const auto residual = orbital_residual(regions, corrections);
        for (int n = 0; n < regions.size(); ++n) {
            auto& correction = corrections[n];
            density_error = std::max(density_error, correction.norm / correction.peak);
            peak_density = std::max(peak_density, correction.peak);
            if (multiple) {
                const Real scale = amrex::Math::powi<2>(get_omega()) * regions[n].center.vectorLength();
                force_error = std::max(force_error, residual[n].vectorLength() / scale);
                const auto change = residual[n] - correction.previous_residual;
                force_change = std::max(force_change, change.vectorLength() / scale);
                correction.previous_residual = residual[n];
            }
        }

        {
            amrex::Print os;
            os << "\n\n";
            os << "   Relaxation iterations completed: " << iter << "\n";
            os << "   Maximum density change / peak density: " << density_error << "\n";
            os << "   Relative mass error: " << model.mass_error << "\n";
            if (multiple) {
                if (regions.size() == 2) {
                    os << "   Separation (cm): " << (regions[1].center - regions[0].center).vectorLength() << "\n";
                }
                os << "   Component masses (solar masses):";
                for (const Real mass : model.component_masses) {
                    os << " " << mass / C::M_solar;
                }
                os << "\n";
                os << "   Relative acceleration correction: " << force_error << "\n";
                os << "   Change in relative correction: " << force_change << "\n";
            } else {
                // For a sphere H = 0 at C = -GM/R. This avoids rounding the volume to whole cells.
                const Real radius = do_rotation
                    ? std::cbrt(3.0_rt * corrections[0].volume / (4.0_rt * std::numbers::pi_v<Real>))
                    : -C::Gconst * regions[0].target_mass / regions[0].bernoulli;
                os << (do_rotation ? "   Volume-equivalent radius (cm): " : "   Spherical radius (cm): ")
                   << radius << "\n";
            }
            os << "   Peak density: " << peak_density << "\n";
            if (do_rotation) {
                os << "   Rotational period (s): " << rotational_period << "\n";
            }
            os << "   Kinetic energy: " << model.kinetic << "\n";
            os << "   Potential energy: " << model.potential << "\n";
            os << "   Pressure integral above ambient: " << model.pressure << "\n";
            os << "   Relative Bernoulli residual: " << model.bernoulli_error << "\n";
            os << "   Virial error: " << model.virial << "\n";
            os << "   Mass: " << model.mass / C::M_solar << " solar masses\n";
        }

        if (density_error < scf_relax_tol && model.mass_error < scf_relax_tol &&
            force_error < scf_relax_tol && force_change < scf_relax_tol) {
            return true;
        }

        if (iter >= scf_max_iterations) {
            std::ostringstream msg;
            msg << "SCF reached castro.scf_max_iterations = " << scf_max_iterations
                << " before meeting castro.scf_relax_tol = " << scf_relax_tol
                << ". Final relative errors: density = " << density_error << ", mass = " << model.mass_error;
            if (multiple) {
                msg << ", acceleration correction = " << force_error << ", change = " << force_change;
            }
            amrex::Abort(msg.str());
        }

        // Let the density and acceleration settle before correcting the orbit.
        if (density_error < 0.25_rt * scf_relax_tol && force_error >= scf_relax_tol &&
            force_change < 0.15_rt * force_error) {
            Vector<Real> masses;
            for (const auto& region : regions) {
                masses.push_back(region.target_mass);
            }
            auto centers = region_centers(regions);
            update_centers(masses, centers, residual);
            for (int n = 0; n < regions.size(); ++n) {
                regions[n].center = centers[n];
            }
        }
        return false;
    }

    /// Relax the density and potential in place at fixed region masses and
    /// rotation period. Return the converged centers, Bernoulli constants
    /// and surface extents for the driver to check on the final hierarchy.
    inline void solve (Castro& base, Amr& hierarchy, Gravity& grav, Vector<Region>& regions)
    {
        check_orbit_size(static_cast<int>(regions.size()));
        Vector<Correction> corrections(regions.size());
        const Real time = base.get_state_data(State_Type).curTime();
        for (int iter = 1; ; ++iter) {
            // H_i = C_i - Phi_eff + b_i dot (r - r_i), at fixed mass and center.
            solve_density(base, hierarchy.finestLevel(), regions, corrections, iter == 1);

            // Adapt the grid between density iterates, then solve Laplacian(Phi) = 4 pi G rho.
            if (hierarchy.maxLevel() > 0) {
                hierarchy.regrid(0, time);
            }
            grav.multilevel_solve_for_new_phi(0, hierarchy.finestLevel());

            const auto model = measure_equilibrium(base, hierarchy.finestLevel(), regions);
            if (finalize_iteration(regions, corrections, model, iter)) {
                return;
            }
        }
    }

} // namespace scf::fixed_point
#endif
