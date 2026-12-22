#include <algorithm>
#include <limits>
#include <numbers>

#include <Castro.H>
#include <fundamental_constants.H>
#include <Gravity.H>
#include <Rotation.H>

using namespace amrex;

#ifdef GRAVITY
#ifdef ROTATION

#if __has_include(<problem_scf_check.H>)
#include <problem_scf_check.H>
#endif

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
        // this grid point. Only the two nearest centers along each
        // axis contribute. In RZ use reflection symmetry on the axis.

        GpuArray<Real, 3> rr = {0.0};

        for (int n = 0; n < AMREX_SPACEDIM; ++n) {
            rr[n] = std::abs(r[n] - scf_r[n]) / dx[n];
        }

        if (geomdata.Coord() == 1 && scf_r[0] == 0.0_rt) {
            rr[0] = std::abs(r[0] / dx[0] - 0.5_rt);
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

    if (scf_mass > 0.0_rt) {
        if (scf_maximum_density > 0 || scf_initial_equatorial_radius > 0 || scf_initial_polar_radius > 0) {
            amrex::Abort("Specify either scf_mass or the HSCF peak density and radii");
        }
        if (do_rotation && !rotation_include_centrifugal) {
            amrex::Abort("Rotating SCF requires the centrifugal potential");
        }
    } else {
        // Maximum density must be set.

        if (scf_maximum_density <= 0) {
            amrex::Error("castro.scf_maximum_density must be set for SCF relaxation.");
        }

        // Equatorial radius and polar radius must both
        // be positive, and the polar radius cannot be
        // larger than the equatorial radius.

        if (scf_initial_equatorial_radius <= 0) {
            amrex::Error("castro.scf_initial_equatorial_radius must be positive.");
        }

        if (scf_initial_polar_radius <= 0) {
            amrex::Error("castro.scf_initial_polar_radius must be positive.");
        }

        if (scf_initial_polar_radius > scf_initial_equatorial_radius) {
            amrex::Error("castro.scf_initial_polar_radius must not exceed castro.scf_initial_equatorial_radius.");
        }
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

    // With a prescribed mass and rotation rate the mass integral fixes
    // the Bernoulli constant. Otherwise use two points on the surface.

    const int pole = rot_axis - 1;
    const int equator = pole == 0 ? 1 : 0;
    const bool fixed_mass = scf_mass > 0.0_rt;
    const Real target_mass = scf_mass * C::M_solar;
    const Real ratio = fixed_mass ? 1.0_rt : scf_initial_polar_radius / scf_initial_equatorial_radius;
    const Real input_period = do_rotation ? rotational_period : 0.0_rt;
    if (pole < 0 || pole >= AMREX_SPACEDIM || equator >= AMREX_SPACEDIM || geom.IsSPHERICAL() ||
        (ratio < 1 && (!do_rotation || !rotation_include_centrifugal))) {
        amrex::Abort("SCF requires a Cartesian or RZ star with a consistent rotation axis");
    }

    if (scf_relax_tol <= 0.0_rt || scf_max_iterations < 1) {
        amrex::Abort("SCF requires positive tolerance and iteration limit");
    }

    // At fixed temperature and composition, dH = dP/rho = dg.
    // A cold EOS has constant entropy, so dH = dh in that case.
    // Set H = 0 at the ambient density supplied by initdata.
    const bool use_gibbs = is_input_valid(eos_input_tg);
    if (!use_gibbs && !is_input_valid(eos_input_th)) {
        amrex::Abort("SCF requires (T,g) or a cold EOS supporting (T,h)");
    }

    const Real rho_surface = get_new_data(State_Type).min(URHO);
    if (!(rho_surface > 0 && (fixed_mass || rho_surface < scf_maximum_density))) {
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

                eos_state.rho = fixed_mass ? rho_surface : castro::scf_maximum_density;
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

                if (!fixed_mass) {
                    eos_state.rho = rho_surface;
                    eos(eos_input_rt, eos_state);
                }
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
    if (!fixed_mass && !(target_h_max > 0.0_rt)) {
        amrex::Abort("SCF requires a positive enthalpy difference");
    }

    // Iterate until the system is relaxed by filling the level data
    // and then doing a multilevel gravity solve.

    Real radius = scf_initial_equatorial_radius;
    // Restrict the mass integral to the central potential well. Reject
    // solutions reaching the box or the estimated corotation radius.
    Real limit = std::numeric_limits<Real>::max();
    if (fixed_mass) {
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            if (!(geom.IsRZ() && d == 0)) {
                limit = std::min(limit, problem::center[d] - geom.ProbLo(d));
            }
            limit = std::min(limit, geom.ProbHi(d) - problem::center[d]);
        }
        if (do_rotation) {
            limit = std::min(limit, std::cbrt(C::Gconst * target_mass / (get_omega() * get_omega())));
        }
    }
    Real mass_constant = 0.0_rt;
    Real previous_scale = 0.0_rt;
    int ctr = 1;

    while (ctr <= scf_max_iterations) {

        const Real time = getLevel(0).state[State_Type].curTime();
        const int finest_level = parent->finestLevel();
        const int n_levs = finest_level + 1;

        GpuArray<Real, 3> scf_r_A = {0.0_rt};
        GpuArray<Real, 3> scf_r_B = {0.0_rt};

        scf_r_A[equator] = radius;
        scf_r_B[pole] = radius * ratio;

        if (!fixed_mass) {
            // A positive H outside the box cannot be distinguished from a
            // truncated star. Require the whole spheroid to fit.
            for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                const Real extent = d == pole ? radius * ratio : radius;
                const bool on_axis = geom.IsRZ() && d == 0;
                if ((!on_axis && problem::center[d] - extent < geom.ProbLo(d)) ||
                    problem::center[d] + extent > geom.ProbHi(d)) {
                    amrex::Abort("SCF star extends outside the domain");
                }
            }
        }

        Vector<std::unique_ptr<MultiFab>> enthalpy(n_levs);
        Vector<std::unique_ptr<MultiFab>> state_vec(n_levs);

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
        }

        // Copy in the state data. Mask it out on coarse levels.

        for (int lev = 0; lev <= finest_level; ++lev) {

            MultiFab::Copy((*state_vec[lev]), getLevel(lev).get_new_data(State_Type), 0, 0, NUM_STATE, 0);

            if (lev < finest_level) {
                const MultiFab& mask = getLevel(lev+1).build_fine_mask();

                for (int n = 0; n < NUM_STATE; ++n) {
                    MultiFab::Multiply((*state_vec[lev]), mask, 0, n, 1, 0);
                }
            }

        }

        const Real old_period = rotational_period;
        Real bernoulli = 0.0_rt;
        if (!fixed_mass) {
            // First step is to find the rotational frequency.

            // Interpolate each potential on the finest level for which
            // the entire stencil is available. Mixing levels can double
            // count contributions near a coarse-fine boundary.
            Real phi_A = 0.0;
            Real phi_B = 0.0;
            bool found_A = false;
            bool found_B = ratio == 1.0_rt;

            for (int lev = finest_level; lev >= 0 && !(found_A && found_B); --lev) {

                auto geomdata = parent->Geom(lev).data();

                ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum> reduce_op;
                ReduceData<Real, Real, Real, Real> reduce_data(reduce_op);
                using ReduceTuple = typename decltype(reduce_data)::Type;

                const auto& phi = getLevel(lev).get_new_data(PhiGrav_Type);
#ifdef _OPENMP
#pragma omp parallel
#endif
                for (MFIter mfi(phi, TilingIfNotGPU()); mfi.isValid(); ++mfi) {

                    const Box& bx = mfi.tilebox();

                    auto phi_arr = phi.const_array(mfi);

                    reduce_op.eval(bx, reduce_data,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
                    {
                        Real scale_A = scf::scale_factor(i, j, k, geomdata, scf_r_A);

                        Real dphi_A = scale_A * phi_arr(i,j,k);

                        Real scale_B = scf::scale_factor(i, j, k, geomdata, scf_r_B);

                        Real dphi_B = scale_B * phi_arr(i,j,k);

                        return {dphi_A, scale_A, dphi_B, scale_B};
                    });
                }

                ReduceTuple hv = reduce_data.value();
                Real sums[] = {amrex::get<0>(hv), amrex::get<1>(hv),
                               amrex::get<2>(hv), amrex::get<3>(hv)};
                ParallelDescriptor::ReduceRealSum(sums, 4);

                // The interpolation weights of a complete stencil sum to one.
                constexpr Real tol = 64.0_rt * std::numeric_limits<Real>::epsilon();
                if (!found_A && std::abs(sums[1] - 1.0_rt) < tol) {
                    phi_A = sums[0];
                    found_A = true;
                }
                if (!found_B && std::abs(sums[3] - 1.0_rt) < tol) {
                    phi_B = sums[2];
                    found_B = true;
                }
            }

            if (!found_A || !found_B) {
                amrex::Abort("SCF surface interpolation stencil lies outside the domain");
            }

            // Now update the square of the rotation frequency, following Hachisu (Equation 16).
            // For rigid rotation psi_A = -R_A^2/2 and psi_B = 0.
            // Equal radii specify a non-rotating star.

            if (ratio == 1.0_rt) {

                rotational_period = 0.0;

            } else {

                Real omegasq = 2.0_rt * (phi_A - phi_B) / (radius * radius);

                if (!(omegasq > 0.0_rt)) {
                    amrex::Abort("SCF found a nonpositive squared angular velocity");
                }

                Real omega = std::sqrt(omegasq);

                // Rotational period is 2 pi / omega.

                rotational_period = 2.0_rt * std::numbers::pi_v<Real> / omega;

            }

            // Second step is to evaluate the Bernoulli constant at A.

            bernoulli = phi_A - 0.5_rt * get_omega() * get_omega() * radius * radius;
        }

        // For a fixed mass, first store the negative effective potential.
        // The mass constraint determines the additive constant below.
        const Real cutoff = fixed_mass ? limit : radius;

        // Find the maximum over uncovered cells.

        for (int lev = 0; lev <= finest_level; ++lev) {

            auto geomdata = parent->Geom(lev).data();

            enthalpy[lev]->setVal(0.0);

            const auto& phi = getLevel(lev).get_new_data(PhiGrav_Type);
#ifdef _OPENMP
#pragma omp parallel
#endif
            for (MFIter mfi(phi, TilingIfNotGPU()); mfi.isValid(); ++mfi) {

                const Box& bx = mfi.tilebox();

                auto state_arr = (*state_vec[lev]).const_array(mfi);
                auto enthalpy_arr = (*enthalpy[lev])[mfi].array();
                auto phi_arr = phi.const_array(mfi);

                amrex::ParallelFor(bx,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const auto coord = geomdata.Coord();

                    // The Bernoulli equation says that energy is conserved:
                    // enthalpy + gravitational potential + rotational potential = const

                    GpuArray<Real, 3> r = {0.0};
                    position(i, j, k, geomdata, r);
                    for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                        r[n] -= problem::center[n];
                    }

                    auto omega = get_omega_vec(geomdata, j);
                    // Beyond the star the centrifugal term can make H positive again.
                    const Real r2 = r[0]*r[0] + r[1]*r[1] + r[2]*r[2];
                    if (state_arr(i,j,k,URHO) == 0.0_rt || r2 > cutoff * cutoff) {
                        if (fixed_mass) {
                            enthalpy_arr(i,j,k) = std::numeric_limits<Real>::lowest();
                        }
                        return;
                    }

                    enthalpy_arr(i,j,k) = bernoulli - phi_arr(i,j,k) - (do_rotation ? rotational_potential(r, omega, coord) : 0.0_rt);
                });

            }

        }

        Real actual_h_max = 0.0;

        for (int lev = 0; lev <= finest_level; ++lev) {

            actual_h_max = std::max(actual_h_max, enthalpy[lev]->max(0));

        }

        if (!(actual_h_max > 0.0_rt)) {
            amrex::Abort("SCF found no positive enthalpy inside the star");
        }

        // Half the central potential is the surface potential for a
        // spherical n = 1 polytrope. Reuse the previous root when possible.
        if (fixed_mass && (ctr == 1 || mass_constant <= -actual_h_max)) {
            mass_constant = -0.5_rt * actual_h_max;
        }

        Real Linf_norm = 0.0;
        Real peak_density = 0.0_rt;
        Real stellar_volume = 0.0_rt;
        Real edge = 0.0_rt;
        int mass_iter = 0;

        // Solve M(C) at fixed potential before updating gravity. The scratch
        // state supplies the next EOS guess, while the original state stays
        // unchanged for the outer convergence test.
        while (true) {
            Real trial_mass = 0.0_rt;
            Real derivative = 0.0_rt;
            Linf_norm = peak_density = stellar_volume = edge = 0.0_rt;

            // Finally, update the density using the enthalpy field.

            for (int lev = 0; lev <= finest_level; ++lev) {

                const auto geomdata = parent->Geom(lev).data();
                const auto& initial = getLevel(lev).get_new_data(State_Type);
                ReduceOps<ReduceOpMax, ReduceOpSum, ReduceOpSum, ReduceOpMax, ReduceOpSum, ReduceOpMax> reduce_op;
                ReduceData<Real, Real, Real, Real, Real, Real> reduce_data(reduce_op);
                using ReduceTuple = typename decltype(reduce_data)::Type;

#ifdef _OPENMP
#pragma omp parallel
#endif
                for (MFIter mfi((*state_vec[lev]), TilingIfNotGPU()); mfi.isValid(); ++mfi) {

                    const Box& bx = mfi.tilebox();

                    auto enthalpy_arr = (*enthalpy[lev])[mfi].array();
                    auto state_arr = (*state_vec[lev])[mfi].array();
                    const auto old_state = initial.const_array(mfi);

                    reduce_op.eval(bx, reduce_data,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
                    {
                        Real norm = 0.0;
                        Real dm = 0.0_rt, dmdc = 0.0_rt, rho = 0.0_rt, dv = 0.0_rt, extent = 0.0_rt;

                        // Masked coarse cells will be filled by averaging down.
                        if (state_arr(i,j,k,URHO) > 0.0) {

                            Real old_rho = old_state(i,j,k,URHO);

                            const Real H = fixed_mass ? mass_constant + enthalpy_arr(i,j,k)
                                                      : target_h_max * (enthalpy_arr(i,j,k) / actual_h_max);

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
                            if (H <= 0.0_rt) {
                                eos_state.rho = rho_surface;
                                eos(eos_input_rt, eos_state);
                            } else if (use_gibbs) {
                                eos_state.g = surface + H;
                                eos(eos_input_tg, eos_state);
                            } else {
                                eos_state.h = surface + H;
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

                            rho = eos_state.rho;
                            norm = std::abs(rho - old_rho);
                            if (fixed_mass && H > 0.0_rt) {
                                dv = geometry_util::volume(i, j, k, geomdata);
                                dm = (rho - rho_surface) * dv;
                                // dH = dP/rho, so d(rho)/dC = rho / (dP/drho)_T.
                                dmdc = rho * dv / eos_state.dpdr;
                                GpuArray<Real, 3> r{};
                                position(i, j, k, geomdata, r);
                                for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                                    r[d] -= problem::center[d];
                                }
                                extent = std::sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2]) + geomdata.CellSize(0);
                            }
                        }

                        return {norm, dm, dmdc, rho, dv, extent};
                    });

                }

                ReduceTuple hv = reduce_data.value();
                Linf_norm = amrex::max(Linf_norm, amrex::get<0>(hv));
                trial_mass += amrex::get<1>(hv);
                derivative += amrex::get<2>(hv);
                peak_density = amrex::max(peak_density, amrex::get<3>(hv));
                stellar_volume += amrex::get<4>(hv);
                edge = amrex::max(edge, amrex::get<5>(hv));

            }

            if (!fixed_mass) {
                break;
            }
            ParallelDescriptor::ReduceRealSum(trial_mass);
            ParallelDescriptor::ReduceRealSum(derivative);
            if (std::abs(trial_mass / target_mass - 1.0_rt) < 0.1_rt * scf_relax_tol) {
                break;
            }
            if (++mass_iter >= 30 || !(derivative > 0.0_rt)) {
                amrex::Abort("SCF mass constraint failed to converge");
            }
            const Real step = (target_mass - trial_mass) / derivative;
            const Real bound = 0.5_rt * (actual_h_max + mass_constant);
            mass_constant += std::clamp(step, -bound, bound);
        }

        ParallelDescriptor::ReduceRealMax(peak_density);
        Linf_norm /= fixed_mass ? peak_density : scf_maximum_density;
        if (fixed_mass) {
            ParallelDescriptor::ReduceRealSum(stellar_volume);
            ParallelDescriptor::ReduceRealMax(edge);
            // For an isolated sphere H = 0 at C = -GM/R. This locates
            // the surface without rounding its volume to whole cells.
            radius = do_rotation ? std::cbrt(3.0_rt * stellar_volume / (4.0_rt * std::numbers::pi_v<Real>))
                                 : -C::Gconst * target_mass / mass_constant;
        }
        ParallelDescriptor::ReduceRealMax(Linf_norm);

        // Copy state data back to its source, and synchronize it on coarser levels.

        for (int lev = 0; lev <= finest_level; ++lev) {
            MultiFab::Copy(getLevel(lev).get_new_data(State_Type), (*state_vec[lev]), 0, 0, NUM_STATE, 0);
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
                        dM = (state_arr(i,j,k,URHO) - (fixed_mass ? rho_surface : 0.0_rt)) * dV;

                        auto omega = get_omega_vec(geomdata, j);
                        if (do_rotation) {
                            dK = -rotational_potential(r, omega, coord) * dM;
                        }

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

        const Real scale = fixed_mass ? mass / target_mass : target_h_max / actual_h_max;
        const Real period_change = (fixed_mass || ratio == 1.0_rt) ? 0.0_rt : std::abs(old_period / rotational_period - 1.0_rt);

        if (Linf_norm < scf_relax_tol && period_change < scf_relax_tol &&
            std::abs(scale - 1.0_rt) < scf_relax_tol) {
            if (fixed_mass && edge >= limit) {
                amrex::Abort("SCF star reaches the domain or corotation boundary");
            }
            is_relaxed = 1;
        }

        if (ParallelDescriptor::IOProcessor()) {

            // Grab the value for the solar mass.

            std::cout << std::endl << std::endl;
            std::cout << "   Relaxation iterations completed: " << ctr << std::endl;
            std::cout << "   Maximum density change / peak density: " << Linf_norm << std::endl;
            if (fixed_mass) {
                std::cout << "   Relative mass error: " << std::abs(scale - 1.0_rt) << std::endl;
                std::cout << (do_rotation ? "   Volume-equivalent radius (cm): " : "   Spherical radius (cm): ")
                          << radius << std::endl;
                std::cout << "   Peak density: " << peak_density << std::endl;
            } else {
                std::cout << "   Enthalpy scale: " << scale << std::endl;
                std::cout << "   Equatorial radius (cm): " << radius << std::endl;
            }
            if (do_rotation && rotational_period > 0.0_rt) {
                std::cout << "   Rotational period (s): " << rotational_period << std::endl;
            }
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
#if __has_include(<problem_scf_check.H>)
            problem_scf_check(*this, new_finest, radius, mass, peak_density,
                              fixed_mass ? input_period : rotational_period,
                              kin_eng, pot_eng, virial_error);
#endif
            return;
        }

        // At fixed shape and central density the potential scales as R^2.
        // Wait until the change in the scale estimate is small compared
        // with the correction. Repeated corrections while the density is
        // still responding to the previous radius can overshoot the box.
        constexpr Real settling_fraction = 0.1_rt;
        if (!fixed_mass && previous_scale > 0.0_rt &&
            std::abs(scale - previous_scale) < settling_fraction * std::abs(scale - 1.0_rt)) {
            radius *= std::sqrt(scale);
            previous_scale = 0.0_rt;
        } else {
            previous_scale = scale;
        }

        ctr++;

    }

    amrex::Abort("SCF failed to converge within castro.scf_max_iterations");
}
#endif
#endif
