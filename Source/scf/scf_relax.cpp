#include <limits>
#include <numbers>

#include <Castro.H>
#include <fundamental_constants.H>
#include <Gravity.H>
#include <Rotation.H>

using namespace amrex;

#ifdef GRAVITY
#ifdef ROTATION

namespace scf {

    struct scf_eos_t : eos_t {
        bool converged{};
    };

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Real scale_factor (int i, int j, int k,
                       const GeometryData& geomdata,
                       GpuArray<Real, 3> scf_r)
    {
        const auto *dx = geomdata.CellSize();

        GpuArray<Real, 3> r = {0.0};
        position(i, j, k, geomdata, r);
        for (int n = 0; n < AMREX_SPACEDIM; ++n) {
            r[n] -= problem::center[n];
        }

        // Do a trilinear interpolation to find the contribution from
        // this grid point. Limit so that only the nearest zone centers
        // can participate. This implies that the maximum allowable
        // distance from the target location is 0.5 * dx.

        GpuArray<Real, 3> rr = {0.0};

        for (int n = 0; n < AMREX_SPACEDIM; ++n) {
            rr[n] = std::abs(r[n] - scf_r[n]) / dx[n];
        }

        Real scale;

        if (rr[0] > 1.0_rt || rr[1] > 1.0_rt || rr[2] > 1.0_rt) {
            scale = 0.0;
        }
        else {
            scale = (1.0_rt - rr[0]) * (1.0_rt - rr[1]) * (1.0_rt - rr[2]);
        }

        return scale;
    }

}

void Castro::scf_relaxation() {

    AMREX_ASSERT(level == 0);

    // First do some sanity checks.

    // Maximum density must be set.

    if (scf_maximum_density <= 0) {
        amrex::Error("castro.scf_maximum_density must be set for SCF relaxation.");
    }

    // Equatorial radius and polar radius must both
    // be positive, and the polar radius cannot be
    // larger than the equatorial radius.

    if (scf_equatorial_radius <= 0) {
        amrex::Error("Equatorial radius must be positive for SCF relaxation.");
    }

    if (scf_polar_radius <= 0) {
        amrex::Error("Polar radius must be positive for SCF relaxation.");
    }

    if (scf_polar_radius > scf_equatorial_radius) {
        amrex::Error("Polar radius must not be larger than equatorial radius for SCF relaxation.");
    }

    // Now do the SCF solve.

    do_hscf_solve();

    // Update the gravitational field. Since we don't need this
    // during the iterations, we only do it once at the end.

    for (int lev = 0; lev <= parent->finestLevel(); ++lev)
    {
        MultiFab& grav_new = getLevel(lev).get_new_data(Gravity_Type);
        gravity->get_new_grav_vector(lev, grav_new, getLevel(lev).state[Gravity_Type].curTime());
    }

    // Perform a final pass to ensure we're consistent with AMR.

    for (int lev = parent->finestLevel()-1; lev >= 0; --lev) {
        getLevel(lev).avgDown();
    }

}

void
Castro::do_hscf_solve()
{

    // Do the initial relaxation setup. We need to fix two points
    // to uniquely determine an equilibrium configuration for a
    // rotating star. We are provided the distance from the center,
    // and the axis we're measuring on.

    GpuArray<Real, 3> scf_r_A = {problem::center[0], problem::center[1], problem::center[2]};
    GpuArray<Real, 3> scf_r_B = {problem::center[0], problem::center[1], problem::center[2]};

    // Note that the sign is somewhat arbitrary here.

    scf_r_A[0] += castro::scf_equatorial_radius;
    scf_r_B[2] += castro::scf_polar_radius;

    // At fixed temperature and composition, dH = dP/rho = dg.
    // A cold EOS has constant entropy, so dH = dh in that case.
    // Set H = 0 at the ambient density supplied by initdata.
    const bool use_gibbs = is_input_valid(eos_input_tg);
    if (!use_gibbs && !is_input_valid(eos_input_th)) {
        amrex::Abort("SCF requires (T,g) or a cold EOS supporting (T,h)");
    }

    const Real rho_surface = get_new_data(State_Type).min(URHO);
    if (!(rho_surface > 0 && rho_surface < scf_maximum_density)) {
        amrex::Abort("SCF requires an ambient density between zero and the peak density");
    }

    // Regridding can recompute UTEMP from the interpolated energy.
    // Keep the initial isotherm fixed throughout relaxation.
    const Real temperature = get_new_data(State_Type).max(UTEMP);
    Real surface = std::numeric_limits<Real>::lowest();
    Real p_surface = 0.0_rt;
    Real target_h_max = 0.0;

    for (int lev = 0; lev <= parent->finestLevel(); ++lev) {

        MultiFab& state_new = getLevel(lev).get_new_data(State_Type);

        ReduceOps<ReduceOpMax, ReduceOpMax, ReduceOpMax> reduce_op;
        ReduceData<Real, Real, Real> reduce_data(reduce_op);
        using ReduceTuple = typename decltype(reduce_data)::Type;

#ifdef _OPENMP
#pragma omp parallel
#endif
        for (MFIter mfi(state_new, TilingIfNotGPU()); mfi.isValid(); ++mfi) {

            const Box& bx = mfi.tilebox();

            auto state_arr = state_new[mfi].array();

            reduce_op.eval(bx, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
            {
                eos_t eos_state;

                eos_state.rho = castro::scf_maximum_density;
                eos_state.T   = temperature;
                for (int n = 0; n < NumSpec; ++n) {
                    eos_state.xn[n] = state_arr(i,j,k,UFS+n) / state_arr(i,j,k,URHO);
                }
#if NAUX_NET > 0
                for (int n = 0; n < NumAux; ++n) {
                    eos_state.aux[n] = state_arr(i,j,k,UFX+n) / state_arr(i,j,k,URHO);
                }
#endif

                eos(eos_input_rt, eos_state);

                if (!use_gibbs && eos_state.dsdr != 0.0_rt) {
                    amrex::Abort("SCF requires (T,g) for a thermal EOS");
                }
                const Real target = use_gibbs ? eos_state.g : eos_state.h;

                eos_state.rho = rho_surface;
                eos(eos_input_rt, eos_state);
                const Real ambient = use_gibbs ? eos_state.g : eos_state.h;

                return {target - ambient, ambient, eos_state.p};
            });

        }

        ReduceTuple hv = reduce_data.value();
        target_h_max = amrex::max(target_h_max, amrex::get<0>(hv));
        surface = amrex::max(surface, amrex::get<1>(hv));
        p_surface = amrex::max(p_surface, amrex::get<2>(hv));

    }

    ParallelDescriptor::ReduceRealMax(target_h_max);
    ParallelDescriptor::ReduceRealMax(surface);
    ParallelDescriptor::ReduceRealMax(p_surface);
    if (!(target_h_max > 0.0_rt)) {
        amrex::Abort("SCF requires a positive enthalpy difference");
    }

    // Iterate until the system is relaxed by filling the level data
    // and then doing a multilevel gravity solve.

    Real radius = scf_equatorial_radius;
    int ctr = 1;

    while (ctr <= scf_max_iterations) {

        const Real time = getLevel(0).state[State_Type].curTime();
        const int finest_level = parent->finestLevel();
        const int n_levs = finest_level + 1;

        Vector<std::unique_ptr<MultiFab>> psi(n_levs);
        Vector<std::unique_ptr<MultiFab>> enthalpy(n_levs);
        Vector<std::unique_ptr<MultiFab>> state_vec(n_levs);
        Vector<std::unique_ptr<MultiFab>> phi(n_levs);

        // Construct a local MultiFab for the rotational psi.
        // This does not change over the loop iterations, but
        // this (and the data to follow) must be constructed
        // inside the loop on each iteration because of regrids.

        for (int lev = 0; lev <= finest_level; ++lev) {

            psi[lev] = std::make_unique<MultiFab>(getLevel(lev).grids, getLevel(lev).dmap, 1, 0);

#ifdef _OPENMP
#pragma omp parallel
#endif
            for (MFIter mfi((*psi[lev]), TilingIfNotGPU()); mfi.isValid(); ++mfi) {

                const Box& bx = mfi.tilebox();

                fill_rotational_psi(bx, (*psi[lev]).array(mfi), time);

            }

        }

        // Construct a local MultiFab for the enthalpy.

        for (int lev = 0; lev <= finest_level; ++lev) {
            enthalpy[lev] = std::make_unique<MultiFab>(getLevel(lev).grids, getLevel(lev).dmap, 1, 0);
        }

        // Construct a local MultiFab for the state data. We do
        // this because we have to mask out the state several times
        // in the below calculation, and it's easiest to have a scratch
        // copy of the data to work with.

        for (int lev = 0; lev <= finest_level; ++lev) {
            state_vec[lev] = std::make_unique<MultiFab>(getLevel(lev).grids, getLevel(lev).dmap, NUM_STATE, 0);
            phi[lev] = std::make_unique<MultiFab>(getLevel(lev).grids, getLevel(lev).dmap, 1, 0);
        }

        // Copy in the state data. Mask it out on coarse levels.

        for (int lev = 0; lev <= finest_level; ++lev) {

            MultiFab::Copy((*state_vec[lev]), getLevel(lev).get_new_data(State_Type), 0, 0, NUM_STATE, 0);
            MultiFab::Copy((*phi[lev]), getLevel(lev).get_new_data(PhiGrav_Type), 0, 0, 1, 0);

            if (lev < finest_level) {
                const MultiFab& mask = getLevel(lev+1).build_fine_mask();

                for (int n = 0; n < NUM_STATE; ++n) {
                    MultiFab::Multiply((*state_vec[lev]), mask, 0, n, 1, 0);
                }

                MultiFab::Multiply((*phi[lev]), mask, 0, 0, 1, 0);
            }

        }

        // First step is to find the rotational frequency.

        Real phi_A = 0.0;
        Real psi_A = 0.0;
        Real phi_B = 0.0;
        Real psi_B = 0.0;

        for (int lev = 0; lev <= finest_level; ++lev) {

            auto geomdata = parent->Geom(lev).data();

            ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum> reduce_op;
            ReduceData<Real, Real, Real, Real> reduce_data(reduce_op);
            using ReduceTuple = typename decltype(reduce_data)::Type;

#ifdef _OPENMP
#pragma omp parallel
#endif
            for (MFIter mfi((*phi[lev]), TilingIfNotGPU()); mfi.isValid(); ++mfi) {

                const Box& bx = mfi.tilebox();

                auto phi_arr = (*phi[lev])[mfi].array();
                auto psi_arr = (*psi[lev])[mfi].array();

                reduce_op.eval(bx, reduce_data,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
                {
                    Real scale_A = scf::scale_factor(i, j, k, geomdata, scf_r_A);

                    Real dphi_A = scale_A * phi_arr(i,j,k);
                    Real dpsi_A = scale_A * psi_arr(i,j,k);

                    Real scale_B = scf::scale_factor(i, j, k, geomdata, scf_r_B);

                    Real dphi_B = scale_B * phi_arr(i,j,k);
                    Real dpsi_B = scale_B * psi_arr(i,j,k);

                    return {dphi_A, dpsi_A, dphi_B, dpsi_B};
                });
            }

            ReduceTuple hv = reduce_data.value();
            phi_A += amrex::get<0>(hv);
            psi_A += amrex::get<1>(hv);
            phi_B += amrex::get<2>(hv);
            psi_B += amrex::get<3>(hv);

        }

        ParallelDescriptor::ReduceRealSum(phi_A);
        ParallelDescriptor::ReduceRealSum(psi_A);
        ParallelDescriptor::ReduceRealSum(phi_B);
        ParallelDescriptor::ReduceRealSum(psi_B);

        // Now update the square of the rotation frequency, following Hachisu (Equation 16).
        // Deal carefully with the special case where phi_A and phi_B are equal -- we assume
        // this is the non-rotating case, and we want to handle that gracefully. Since the
        // rotation module knows to treat rotational_period = 0 as effectively disabling
        // rotation, we'll use that approach.

        if (std::abs(scf_polar_radius - scf_equatorial_radius) / std::abs(scf_equatorial_radius) < 1.e-6) {

            rotational_period = 0.0;

        } else {

            Real omegasq = -(phi_A - phi_B) / (psi_A - psi_B);

            if (omegasq < 0.0 && ParallelDescriptor::IOProcessor()) {
                std::cerr << "Omega squared = " << omegasq << " is negative in the relaxation step; aborting." << std::endl;
                amrex::Error();
            }

            Real omega = std::sqrt(omegasq);

            // Rotational period is 2 pi / omega.
            // Let's also be sure not to let the period
            // change by too much in a single iteration.

            rotational_period = amrex::min(1.1_rt * rotational_period,
                                           amrex::max(0.9_rt * rotational_period,
                                                      2.0_rt * std::numbers::pi / omega));

        }


        // Second step is to evaluate the Bernoulli constant.

        Real bernoulli = 0.0;

        for (int lev = 0; lev <= finest_level; ++lev) {

            auto geomdata = parent->Geom(lev).data();

            ReduceOps<ReduceOpSum> reduce_op;
            ReduceData<Real> reduce_data(reduce_op);
            using ReduceTuple = typename decltype(reduce_data)::Type;

#ifdef _OPENMP
#pragma omp parallel
#endif
            for (MFIter mfi((*phi[lev]), TilingIfNotGPU()); mfi.isValid(); ++mfi) {

                const Box& bx = mfi.tilebox();

                auto phi_arr = (*phi[lev])[mfi].array();

                reduce_op.eval(bx, reduce_data,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
                {
                    const auto coord = geomdata.Coord();

                    GpuArray<Real, 3> r = {0.0};
                    position(i, j, k, geomdata, r);
                    for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                        r[n] -= problem::center[n];
                    }

                    Real scale = scf::scale_factor(i, j, k, geomdata, scf_r_A);

                    auto omega = get_omega_vec(geomdata, j);
                    Real bernoulli_zone = scale * (phi_arr(i,j,k) + rotational_potential(r, omega, coord));

                    return {bernoulli_zone};
                });

            }

            ReduceTuple hv = reduce_data.value();
            bernoulli += amrex::get<0>(hv);

        }

        ParallelDescriptor::ReduceRealSum(bernoulli);



        // Third step is to construct the enthalpy field and
        // find the maximum enthalpy for the star.

        for (int lev = 0; lev <= finest_level; ++lev) {

            auto geomdata = parent->Geom(lev).data();

            enthalpy[lev]->setVal(0.0);

#ifdef _OPENMP
#pragma omp parallel
#endif
            for (MFIter mfi((*phi[lev]), TilingIfNotGPU()); mfi.isValid(); ++mfi) {

                const Box& bx = mfi.tilebox();

                auto state_arr = (*state_vec[lev]).const_array(mfi);
                auto enthalpy_arr = (*enthalpy[lev])[mfi].array();
                auto phi_arr = (*phi[lev])[mfi].array();

                amrex::ParallelFor(bx,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const auto coord = geomdata.Coord();

                    // The Bernoulli equation says that energy is conserved:
                    // enthalpy + gravitational potential + rotational potential = const
                    // We already have the constant, so our goal is to construct the enthalpy field.

                    GpuArray<Real, 3> r = {0.0};
                    position(i, j, k, geomdata, r);
                    for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                        r[n] -= problem::center[n];
                    }

                    auto omega = get_omega_vec(geomdata, j);
                    // Beyond the star the centrifugal term can make H positive again.
                    const Real r2 = r[0]*r[0] + r[1]*r[1] + r[2]*r[2];
                    if (state_arr(i,j,k,URHO) == 0.0_rt || r2 > radius * radius) {
                        return;
                    }

                    enthalpy_arr(i,j,k) = bernoulli - phi_arr(i,j,k) - rotational_potential(r, omega, coord);
                });

            }

        }

        Real actual_h_max = 0.0;
        Real actual_rho_max = 0.0;

        for (int lev = 0; lev <= finest_level; ++lev) {

            actual_h_max = std::max(actual_h_max, enthalpy[lev]->max(0));
            actual_rho_max = std::max(actual_rho_max, state_vec[lev]->max(URHO));

        }

        if (!(actual_h_max > 0.0_rt)) {
            amrex::Abort("SCF found no positive enthalpy inside the star");
        }

        Real Linf_norm = 0.0;

        // Finally, update the density using the enthalpy field.

        for (int lev = 0; lev <= finest_level; ++lev) {

            ReduceOps<ReduceOpMax> reduce_op;
            ReduceData<Real> reduce_data(reduce_op);
            using ReduceTuple = typename decltype(reduce_data)::Type;

#ifdef _OPENMP
#pragma omp parallel
#endif
            for (MFIter mfi((*state_vec[lev]), TilingIfNotGPU()); mfi.isValid(); ++mfi) {

                const Box& bx = mfi.tilebox();

                auto enthalpy_arr = (*enthalpy[lev])[mfi].array();
                auto state_arr = (*state_vec[lev])[mfi].array();

                reduce_op.eval(bx, reduce_data,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
                {
                    Real norm = 0.0;

                    // Masked coarse cells will be filled by averaging down.
                    if (state_arr(i,j,k,URHO) > 0.0) {

                        Real old_rho = state_arr(i,j,k,URHO);

                        // Rescale the enthalpy by the maximum allowed value.

                        enthalpy_arr(i,j,k) = target_h_max * (enthalpy_arr(i,j,k) / actual_h_max);

                        scf::scf_eos_t eos_state;

                        eos_state.rho = state_arr(i,j,k,URHO); // Initial guess for the EOS
                        eos_state.T   = temperature;
                        for (int n = 0; n < NumSpec; ++n) {
                            eos_state.xn[n] = state_arr(i,j,k,UFS+n) / state_arr(i,j,k,URHO);
                        }
#if NAUX_NET > 0
                        for (int n = 0; n < NumAux; ++n) {
                            eos_state.aux[n] = state_arr(i,j,k,UFX+n) / state_arr(i,j,k,URHO);
                        }
#endif
                        if (enthalpy_arr(i,j,k) <= 0.0_rt) {
                            eos_state.rho = rho_surface;
                            eos(eos_input_rt, eos_state);
                        } else if (use_gibbs) {
                            eos_state.g = surface + enthalpy_arr(i,j,k);
                            eos(eos_input_tg, eos_state);
                        } else {
                            eos_state.h = surface + enthalpy_arr(i,j,k);
                            eos(eos_input_th, eos_state);
                        }
                        if (!eos_state.converged) {
                            amrex::Abort("SCF density inversion failed to converge");
                        }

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

                        state_arr(i,j,k,UMX) = 0.0;
                        state_arr(i,j,k,UMY) = 0.0;
                        state_arr(i,j,k,UMZ) = 0.0;

                        state_arr(i,j,k,UEDEN) = state_arr(i,j,k,UEINT);

                        // Convergence test

                        // Zones only participate in this test if they have a density
                        // that is above a certain fraction of the peak, to avoid
                        // oscillations in low density zones stalling convergence.

                        Real drho = std::abs(state_arr(i,j,k,URHO) - old_rho) / old_rho;

                        if (state_arr(i,j,k,URHO) / actual_rho_max > 1.0e-3_rt) {
                            norm = drho;
                        }
                    }

                    return {norm};
                });

            }

            ReduceTuple hv = reduce_data.value();
            Linf_norm = amrex::max(Linf_norm, amrex::get<0>(hv));

        }

        ParallelDescriptor::ReduceRealMax(Linf_norm);

        // Copy state data back to its source, and synchronize it on coarser levels.

        for (int lev = 0; lev <= finest_level; ++lev) {
            MultiFab::Copy(getLevel(lev).get_new_data(State_Type), (*state_vec[lev]), 0, 0, NUM_STATE, 0);
            MultiFab::Copy(getLevel(lev).get_new_data(PhiGrav_Type), (*phi[lev]), 0, 0, 1, 0);
        }

        for (int lev = finest_level-1; lev >= 0; --lev) {
            getLevel(lev).avgDown();
        }

        // Since we've changed the density distribution on the grid, regrid.

        if (parent->maxLevel() > 0) {
            parent->regrid(0, time);
        }

        // Regridding can add or remove levels and change the grid layout.
        const int new_finest = parent->finestLevel();
        gravity->multilevel_solve_for_new_phi(0, new_finest);

        // Use the updated state and solved potential on uncovered cells.

        Real kin_eng = 0.0;
        Real pot_eng = 0.0;
        Real pressure_integral = 0.0;
        Real mass = 0.0;

        for (int lev = 0; lev <= new_finest; ++lev) {

            auto& cs = getLevel(lev);
            const auto geomdata = cs.Geom().data();
            const auto& state_new = cs.get_new_data(State_Type);
            const auto& phi_new = cs.get_new_data(PhiGrav_Type);
            const MultiFab* mask = lev < new_finest ? &getLevel(lev+1).build_fine_mask() : nullptr;

            ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum> reduce_op;
            ReduceData<Real, Real, Real, Real> reduce_data(reduce_op);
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
                    Real dM = 0.0, dK = 0.0, dU = 0.0, dE = 0.0;

                    if ((!mask_arr || mask_arr(i,j,k) > 0.0_rt) && state_arr(i,j,k,URHO) > 0.0_rt) {
                        const auto coord = geomdata.Coord();

                        GpuArray<Real, 3> r = {0.0};
                        position(i, j, k, geomdata, r);
                        for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                            r[n] -= problem::center[n];
                        }

                        Real dV = geometry_util::volume(i, j, k, geomdata);
                        dM = state_arr(i,j,k,URHO) * dV;

                        auto omega = get_omega_vec(geomdata, j);
                        dK = -rotational_potential(r, omega, coord) * dM;

                        dU = 0.5_rt * phi_arr(i,j,k) * dM;

                        eos_t eos_state;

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

                        dE = (eos_state.p - p_surface) * dV;
                    }

                    return {dM, dK, dU, dE};
                });

            }

            ReduceTuple hv = reduce_data.value();
            mass += amrex::get<0>(hv);
            kin_eng += amrex::get<1>(hv);
            pot_eng += amrex::get<2>(hv);
            pressure_integral += amrex::get<3>(hv);

        }

        ParallelDescriptor::ReduceRealSum(kin_eng);
        ParallelDescriptor::ReduceRealSum(pot_eng);
        ParallelDescriptor::ReduceRealSum(pressure_integral);
        ParallelDescriptor::ReduceRealSum(mass);

        Real virial_error = std::abs(2.0 * kin_eng + pot_eng + 3.0 * pressure_integral) / std::abs(pot_eng);

        // Now check to see if we're converged.

        int is_relaxed = 0;

        if (Linf_norm < scf_relax_tol) {
            is_relaxed = 1;
        }

        if (ParallelDescriptor::IOProcessor()) {

            // Grab the value for the solar mass.

            std::cout << std::endl << std::endl;
            std::cout << "   Relaxation iterations completed: " << ctr << std::endl;
            std::cout << "   L-infinity norm of residual (relative to old state): " << Linf_norm << std::endl;
            std::cout << "   Rotational period (s): " << rotational_period << std::endl;
            std::cout << "   Kinetic energy: " << kin_eng << std::endl;
            std::cout << "   Potential energy: " << pot_eng << std::endl;
            std::cout << "   Pressure integral above ambient: " << pressure_integral << std::endl;
            std::cout << "   Virial error: " << virial_error << std::endl;
            std::cout << "   Mass: " << mass / C::M_solar << " solar masses" << std::endl;

            if (is_relaxed == 1) {
                std::cout << "  Relaxation completed!" << std::endl;
            }

            std::cout << std::endl << std::endl;

        }

        if (is_relaxed == 1) {
            break;
        }

        ctr++;

    }

}
#endif
#endif
