#ifndef CASTRO_SCF_DIAGNOSTICS_H
#define CASTRO_SCF_DIAGNOSTICS_H

#include <scf_gravity.H>
#include <numbers>
#include <tuple>

#if __has_include(<problem_post_scf.H>)
#include <problem_post_scf.H>
#endif

namespace scf {

    using namespace amrex;

    struct Equilibrium {
        Real mass;
        Real mass_error;
        Real peak_density;
        Real radius;
        Real kinetic;
        Real potential;
        Real pressure;
        Real virial;
        Real bernoulli_error;
    };

    /// Integrate the updated state on uncovered cells after the gravity solve.
    inline auto integrals (Castro& base, int new_finest, Vector<Region>& regions)
    {
        const auto centers = region_centers(regions);
        const int count = static_cast<int>(regions.size());
        Real kin_eng = 0.0;
        Real pot_eng = 0.0;
        Real pressure_integral = 0.0;
        Real imbalance = 0.0_rt;
        for (int index = 0; index < count; ++index) {
            auto& region = regions[index];
            region.mass = 0.0_rt;
            const Isotherm isotherm(region.surface);
            const Real bernoulli = region.bernoulli;
            const Real surface_pressure = region.surface.p;

            for (int lev = 0; lev <= new_finest; ++lev) {

                auto& cs = base.getLevel(lev);
                const auto geomdata = cs.Geom().data();
                const auto& state_new = cs.get_new_data(State_Type);
                const auto& phi_new = cs.get_new_data(PhiGrav_Type);
                const MultiFab* mask = lev < new_finest ? &base.getLevel(lev+1).build_fine_mask() : nullptr;

                ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum> reduce_op;
                ReduceData<Real, Real, Real, Real, Real> reduce_data(reduce_op);
                using ReduceTuple = typename decltype(reduce_data)::Type;

#ifdef _OPENMP
#pragma omp parallel
#endif
                for (MFIter mfi(state_new, TilingIfNotGPU()); mfi.isValid(); ++mfi) {

                    const Box& bx = mfi.tilebox();

                    const auto state_arr = state_new.const_array(mfi);
                    const auto phi_arr = phi_new.const_array(mfi);
                    const auto mask_arr = mask ? mask->const_array(mfi) : Array4<const Real>{};

                    reduce_op.eval(bx, reduce_data,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
                    {
                        if ((mask_arr && mask_arr(i,j,k) <= 0.0_rt) || state_arr(i,j,k,URHO) <= 0.0_rt) {
                            return {0.0_rt, 0.0_rt, 0.0_rt, 0.0_rt, 0.0_rt};
                        }

                        const auto r = relative_position(i, j, k, geomdata);
                        if (nearest_star(r, centers, count) != index) {
                            return {0.0_rt, 0.0_rt, 0.0_rt, 0.0_rt, 0.0_rt};
                        }

                        const Real dV = geometry_util::volume(i, j, k, geomdata);
                        const Real dM = (state_arr(i,j,k,URHO) - isotherm.rho_surface) * dV;

                        const Real phi_rot = do_rotation ?
                            rotational_potential(r, get_omega_vec(geomdata, j), geomdata.Coord()) : 0.0_rt;
                        const Real dK = -phi_rot * dM;
                        const Real dU = 0.5_rt * phi_arr(i,j,k) * dM;

                        scf_eos_t eos_state;

                        eos_state.rho = state_arr(i,j,k,URHO);
                        eos_state.T   = state_arr(i,j,k,UTEMP);
                        for (int n = 0; n < NumSpec; ++n) {
                            eos_state.xn[n] = state_arr(i,j,k,UFS+n) / state_arr(i,j,k,URHO);
                        }
#if NAUX_NET > 0
                        for (int n = 0; n < NumAux; ++n) {
                            eos_state.aux[n] = state_arr(i,j,k,UFX+n) / state_arr(i,j,k,URHO);
                        }
#endif

                        eos(eos_input_rt, eos_state);

                        const Real dE = (eos_state.p - surface_pressure) * dV;
                        // Test physical equilibrium with the updated potential.
                        const Real residual = isotherm.enthalpy(eos_state) + phi_arr(i,j,k) + phi_rot - bernoulli;
                        return {dM, dK, dU, dE, std::abs(residual) * amrex::max(dM, 0.0_rt)};
                    });

                }

                ReduceTuple hv = reduce_data.value();
                region.mass += amrex::get<0>(hv);
                kin_eng += amrex::get<1>(hv);
                pot_eng += amrex::get<2>(hv);
                pressure_integral += amrex::get<3>(hv);
                imbalance += amrex::get<4>(hv);
            }
            ParallelDescriptor::ReduceRealSum(region.mass);
        }

        ParallelDescriptor::ReduceRealSum(kin_eng);
        ParallelDescriptor::ReduceRealSum(pot_eng);
        ParallelDescriptor::ReduceRealSum(pressure_integral);
        ParallelDescriptor::ReduceRealSum(imbalance);
        return std::tuple{kin_eng, pot_eng, pressure_integral, imbalance};
    }

    inline Equilibrium measure_equilibrium (Castro& base, int finest, Vector<Region>& regions)
    {
        const auto [kinetic, potential, pressure, imbalance] = integrals(base, finest, regions);
        const Real virial = std::abs(2.0_rt * kinetic + potential + 3.0_rt * pressure) / std::abs(potential);
        Real mass = 0.0_rt;
        Real mass_error = 0.0_rt;
        Real peak_density = 0.0_rt;
        Real stellar_volume = 0.0_rt;
        for (const auto& component : regions) {
            mass += component.mass;
            mass_error = std::max(mass_error, std::abs(component.mass / component.target_mass - 1.0_rt));
            peak_density = std::max(peak_density, component.peak);
            stellar_volume += component.volume;
        }

        // For an isolated sphere H = 0 at C = -GM/R. This locates
        // the surface without rounding its volume to whole cells.
        const Real radius = do_rotation
            ? std::cbrt(3.0_rt * stellar_volume / (4.0_rt * std::numbers::pi_v<Real>))
            : -C::Gconst * regions[0].target_mass / regions[0].bernoulli;

        return {mass, mass_error, peak_density, radius, kinetic, potential, pressure, virial, imbalance / std::abs(potential)};
    }

    inline void finalize (Castro& base, Gravity& grav, int finest, const Vector<Region>& regions,
                          const Equilibrium& model)
    {
        check_surface(base.Geom(), regions);
        update_gravity(base, grav, finest);
#if __has_include(<problem_post_scf.H>)
        problem_post_scf(base, finest, region_centers(regions), static_cast<int>(regions.size()),
                         model.radius, model.mass, model.peak_density,
                         do_rotation ? rotational_period : 0.0_rt, model.kinetic, model.potential, model.virial);
#else
        amrex::ignore_unused(model);
#endif
        Print() << "  Relaxation completed!\n";
    }

} // namespace scf
#endif
