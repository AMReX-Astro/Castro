#ifndef CASTRO_SCF_DIAGNOSTICS_H
#define CASTRO_SCF_DIAGNOSTICS_H

#include <scf_gravity.H>

namespace scf {

    using namespace amrex;

    struct Equilibrium {
        Real mass;
        Real mass_error;
        Vector<Real> component_masses;
        Real kinetic;
        Real potential;
        Real pressure;
        Real virial;
        Real bernoulli_error;
    };

    /// Measure a candidate on the current hierarchy without changing the
    /// region constraints or advancing the iteration. Count uncovered cells once.
    inline Equilibrium measure_equilibrium (Castro& base, int finest, const Vector<Region>& regions)
    {
        const auto positions = region_centers(regions);
        const auto* centers = positions.data();
        const int count = static_cast<int>(regions.size());
        Equilibrium model{};
        model.component_masses.resize(count);
        Real imbalance = 0.0_rt;
        for (int index = 0; index < count; ++index) {
            const auto& region = regions[index];
            auto& mass = model.component_masses[index];
            const Barotrope barotrope(region.surface);
            const Real bernoulli = region.bernoulli;
            const Real surface_pressure = region.surface.p;

            for (int lev = 0; lev <= finest; ++lev) {

                auto& cs = base.getLevel(lev);
                const auto geomdata = cs.Geom().data();
                const auto& state_new = cs.get_new_data(State_Type);
                const auto& phi_new = cs.get_new_data(PhiGrav_Type);
                const MultiFab* mask = lev < finest ? &base.getLevel(lev+1).build_fine_mask() : nullptr;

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
                        const Real dM = (state_arr(i,j,k,URHO) - barotrope.rho_surface) * dV;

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
                        const Real residual = barotrope.enthalpy(eos_state) + phi_arr(i,j,k) + phi_rot - bernoulli;
                        return {dM, dK, dU, dE, std::abs(residual) * amrex::max(dM, 0.0_rt)};
                    });

                }

                ReduceTuple hv = reduce_data.value();
                mass += amrex::get<0>(hv);
                model.kinetic += amrex::get<1>(hv);
                model.potential += amrex::get<2>(hv);
                model.pressure += amrex::get<3>(hv);
                imbalance += amrex::get<4>(hv);
            }
            ParallelDescriptor::ReduceRealSum(mass);
            model.mass += mass;
            model.mass_error = std::max(model.mass_error, std::abs(mass / region.target_mass - 1.0_rt));
        }

        ParallelDescriptor::ReduceRealSum(model.kinetic);
        ParallelDescriptor::ReduceRealSum(model.potential);
        ParallelDescriptor::ReduceRealSum(model.pressure);
        ParallelDescriptor::ReduceRealSum(imbalance);
        model.virial = std::abs(2.0_rt * model.kinetic + model.potential + 3.0_rt * model.pressure)
                      / std::abs(model.potential);
        model.bernoulli_error = imbalance / std::abs(model.potential);
        return model;
    }

} // namespace scf
#endif
