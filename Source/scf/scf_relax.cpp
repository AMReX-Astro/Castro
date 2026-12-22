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

}

Real Castro::scf_relaxation(std::initializer_list<Real> masses)
{
    AMREX_ASSERT(level == 0);

    if (masses.size() != 1 && masses.size() != 2) {
        amrex::Abort("SCF requires one or two target masses");
    }
    const int nstars = static_cast<int>(masses.size());
    const bool pair = nstars == 2;
    GpuArray<Real, 2> targets{};
    std::copy(masses.begin(), masses.end(), targets.begin());
    for (Real m : masses) {
        if (!(m > 0.0_rt)) {
            amrex::Abort("SCF requires positive target masses in grams");
        }
    }
    const Real target_mass = targets[0] + targets[1];
    if (do_rotation && !rotation_include_centrifugal) {
        amrex::Abort("Rotating SCF requires the centrifugal potential");
    }

    const Real omega2 = do_rotation ? get_omega() * get_omega() : 0.0_rt;
    Real separation = pair ? std::cbrt(C::Gconst * target_mass / omega2) : 0.0_rt;
    const Real input_period = do_rotation ? rotational_period : 0.0_rt;
    if (geom.IsSPHERICAL() || (do_rotation && (rot_axis < 1 || rot_axis > AMREX_SPACEDIM))) {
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
    if (!(rho_surface > 0.0_rt)) {
        amrex::Abort("SCF requires a positive ambient density");
    }

    // Regridding can recompute UTEMP from the interpolated energy.
    // Keep the initial isotherm fixed throughout relaxation.
    const auto& initial_state = get_new_data(State_Type);
    Real temperature = 0.0_rt;
    int axis = 0;
    GpuArray<GpuArray<Real, NumSpec>, 2> compositions{};
    GpuArray<Real, 2> surface_value{}, surface_pressure{};
    if (pair) {
        if (AMREX_SPACEDIM != 3 || geom.Coord() != 0 || !do_rotation) {
            amrex::Abort("Binary SCF requires a rotating 3D Cartesian model");
        }

        // The initial stars lie along a coordinate axis through the barycenter.
        // Either density peak identifies that axis, even for equal masses.
        const auto peak = initial_state.maxIndex(URHO);
        Real distance = 0.0_rt;
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            if (problem::center[d] != 0.5_rt * (geom.ProbLo(d) + geom.ProbHi(d))) {
                amrex::Abort("Binary SCF requires a domain centered on the barycenter");
            }
            const Real delta = std::abs(geom.CellCenter(peak[d], d) - problem::center[d]);
            if (delta > distance) {
                distance = delta;
                axis = d;
            }
        }
        if (axis == rot_axis - 1) {
            amrex::Abort("The binary separation axis must lie in the orbital plane");
        }

        // Sample the two cores at the initial Kepler positions. The atmosphere
        // need not share either stellar composition or the stellar temperature.
        for (int n = 0; n < nstars; ++n) {
            GpuArray<Real, 3> pos{};
            for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                pos[d] = problem::center[d];
            }
            pos[axis] += separation * (n == 0 ? -targets[1] : targets[0]) / target_mass;
            const auto cell = geom.CellIndex(pos.data());
            const Box core(cell, cell);
            const Real rho = initial_state.max(core, URHO);
            if (!(rho > rho_surface)) {
                amrex::Abort("SCF requires a resolved stellar core at each initial orbital position");
            }
            if (n == 0) {
                temperature = initial_state.max(core, UTEMP);
            }
            for (int k = 0; k < NumSpec; ++k) {
                compositions[n][k] = initial_state.max(core, UFS+k) / rho;
            }

            eos_t ambient;
            ambient.rho = rho_surface;
            ambient.T = temperature;
            for (int k = 0; k < NumSpec; ++k) {
                ambient.xn[k] = compositions[n][k];
            }
#ifdef AUX_THERMO
            set_aux_comp_from_X(ambient);
#endif
            eos(eos_input_rt, ambient);
            if (!use_gibbs && ambient.dsdr != 0.0_rt) {
                amrex::Abort("SCF requires (T,g) for a thermal EOS");
            }
            surface_value[n] = use_gibbs ? ambient.g : ambient.h;
            surface_pressure[n] = ambient.p;
        }
    } else {
        temperature = initial_state.max(UTEMP);
        Real surface = std::numeric_limits<Real>::lowest();
        Real p_surface = 0.0_rt;

        for (int lev = 0; lev <= parent->finestLevel(); ++lev) {

            MultiFab& state_new = getLevel(lev).get_new_data(State_Type);

            ReduceOps<ReduceOpMax, ReduceOpMax> reduce_op;
            ReduceData<Real, Real> reduce_data(reduce_op);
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

                    eos_state.rho = rho_surface;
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
                    const Real ambient = use_gibbs ? eos_state.g : eos_state.h;

                    return {ambient, eos_state.p};
                });

            }

            ReduceTuple hv = reduce_data.value();
            surface = amrex::max(surface, amrex::get<0>(hv));
            p_surface = amrex::max(p_surface, amrex::get<1>(hv));

        }

        ParallelDescriptor::ReduceRealMax(surface);
        ParallelDescriptor::ReduceRealMax(p_surface);

        surface_value[0] = surface;
        surface_pressure[0] = p_surface;
    }

    // Restrict the mass integral to the central potential well. Reject
    // solutions reaching the box or the estimated corotation radius.
    Real limit = std::numeric_limits<Real>::max();
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        if (!(geom.IsRZ() && d == 0)) {
            limit = std::min(limit, problem::center[d] - geom.ProbLo(d));
        }
        limit = std::min(limit, geom.ProbHi(d) - problem::center[d]);
    }
    if (do_rotation) {
        limit = std::min(limit, std::cbrt(C::Gconst * target_mass / (get_omega() * get_omega())));
    }

    GpuArray<Real, 2> constants{}, acceleration{};
    int ctr = 1;

    while (ctr <= scf_max_iterations) {

        const Real time = getLevel(0).state[State_Type].curTime();
        const int finest_level = parent->finestLevel();
        const int n_levs = finest_level + 1;

        Vector<std::unique_ptr<MultiFab>> neg_phi_eff(n_levs);
        Vector<std::unique_ptr<MultiFab>> state_vec(n_levs);

        // Construct a local MultiFab for the negative effective potential.

        for (int lev = 0; lev <= finest_level; ++lev) {
            neg_phi_eff[lev] = std::make_unique<MultiFab>(getLevel(lev).grids, getLevel(lev).dmap, 1, 0);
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

        // At fixed period the barycenter fixes the two offsets for a
        // trial separation. A plane halfway between them partitions the grid.
        const auto previous_acceleration = acceleration;
        Real split = 0.0_rt;
        GpuArray<Real, 2> centers{};
        if (pair) {
            centers[0] = -separation * targets[1] / target_mass;
            centers[1] =  separation * targets[0] / target_mass;
            split = 0.5_rt * (centers[0] + centers[1]);
        }
        Real Linf_norm = 0.0_rt;
        Real peak_density = 0.0_rt;
        Real stellar_volume = 0.0_rt;
        Real edge_fraction = 0.0_rt;
        for (int star = 0; star < nstars; ++star) {
            const Real offset = centers[star];
            const Real star_mass = targets[star];
            const auto composition = compositions[star];
            const Real surface = surface_value[star];
            Real bernoulli = constants[star];
            Real accel = acceleration[star];
            Real cutoff = limit;
            if (pair) {
                const Real x = problem::center[axis] + offset;
                cutoff = std::min({0.5_rt * separation, limit, geom.ProbHi(axis) - x, x - geom.ProbLo(axis)});
                if (!(cutoff > 0.0_rt)) {
                    amrex::Abort("SCF binary lies outside the domain");
                }
            }

            // For a fixed mass, first store the negative effective potential.
            // The mass constraint determines the additive constant below.

            for (int lev = 0; lev <= finest_level; ++lev) {

                auto geomdata = parent->Geom(lev).data();

                neg_phi_eff[lev]->setVal(0.0);

                const auto& phi = getLevel(lev).get_new_data(PhiGrav_Type);
#ifdef _OPENMP
#pragma omp parallel
#endif
                for (MFIter mfi(phi, TilingIfNotGPU()); mfi.isValid(); ++mfi) {

                    const Box& bx = mfi.tilebox();

                    auto state_arr = (*state_vec[lev]).const_array(mfi);
                    auto neg_phi_eff_arr = (*neg_phi_eff[lev])[mfi].array();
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
                        const Real phi_rot = do_rotation ? rotational_potential(r, omega, coord) : 0.0_rt;
                        r[axis] -= offset;
                        const Real r2 = r[0]*r[0] + r[1]*r[1] + r[2]*r[2];
                        if (state_arr(i,j,k,URHO) == 0.0_rt || r2 > cutoff * cutoff) {
                            neg_phi_eff_arr(i,j,k) = std::numeric_limits<Real>::lowest();
                            return;
                        }

                        neg_phi_eff_arr(i,j,k) = -phi_arr(i,j,k) - phi_rot;
                    });

                }

            }

            Real potential_depth = 0.0;

            for (int lev = 0; lev <= finest_level; ++lev) {

                potential_depth = std::max(potential_depth, neg_phi_eff[lev]->max(0));

            }

            if (!(potential_depth > 0.0_rt)) {
                amrex::Abort("SCF found no potential well inside the domain");
            }

            // Half the central potential is the surface potential for a
            // spherical n = 1 polytrope. Reuse the previous root when possible.
            if (ctr == 1 || bernoulli <= -potential_depth) {
                bernoulli = -0.5_rt * potential_depth;
            }

            Real star_norm, star_peak, star_volume, edge;
            int mass_iter = 0;

            // Solve M(C) at fixed potential before updating gravity. The scratch
            // state supplies the next EOS guess, while the original state stays
            // unchanged for the outer convergence test.
            while (true) {
                Real trial_mass = 0.0_rt;
                Real derivative = 0.0_rt;
                Real moment = 0.0_rt, first = 0.0_rt, second = 0.0_rt;
                star_norm = star_peak = star_volume = edge = 0.0_rt;

                // Finally, update the density using the enthalpy field.

                for (int lev = 0; lev <= finest_level; ++lev) {

                    const auto geomdata = parent->Geom(lev).data();
                    const auto& initial = getLevel(lev).get_new_data(State_Type);
                    ReduceOps<ReduceOpMax, ReduceOpSum, ReduceOpSum, ReduceOpMax, ReduceOpSum, ReduceOpMax,
                              ReduceOpSum, ReduceOpSum, ReduceOpSum> reduce_op;
                    ReduceData<Real, Real, Real, Real, Real, Real, Real, Real, Real> reduce_data(reduce_op);
                    using ReduceTuple = typename decltype(reduce_data)::Type;

#ifdef _OPENMP
#pragma omp parallel
#endif
                    for (MFIter mfi((*state_vec[lev]), TilingIfNotGPU()); mfi.isValid(); ++mfi) {

                        const Box& bx = mfi.tilebox();

                        auto neg_phi_eff_arr = (*neg_phi_eff[lev])[mfi].array();
                        auto state_arr = (*state_vec[lev])[mfi].array();
                        const auto old_state = initial.const_array(mfi);

                        reduce_op.eval(bx, reduce_data,
                        [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
                        {
                            Real norm = 0.0;
                            Real dm = 0.0_rt, dmdc = 0.0_rt, rho = 0.0_rt, dv = 0.0_rt, extent = 0.0_rt;

                            GpuArray<Real, 3> r{};
                            position(i, j, k, geomdata, r);
                            for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                                r[d] -= problem::center[d];
                            }
                            const bool belongs = !pair || (r[axis] > split) == (star == 1);
                            r[axis] -= offset;
                            const Real x = r[axis];

                            // Masked coarse cells will be filled by averaging down.
                            if (belongs && state_arr(i,j,k,URHO) > 0.0) {

                                Real old_rho = old_state(i,j,k,URHO);

                                const Real H = bernoulli + neg_phi_eff_arr(i,j,k) + accel * x;

                                scf::scf_eos_t eos_state;

                                eos_state.rho = state_arr(i,j,k,URHO); // Initial guess for the EOS
                                eos_state.T   = temperature;
                                for (int n = 0; n < NumSpec; ++n) {
                                    eos_state.xn[n] = pair ? composition[n] : state_arr(i,j,k,UFS+n) / state_arr(i,j,k,URHO);
                                }
#if NAUX_NET > 0
                                for (int n = 0; n < NumAux; ++n) {
                                    eos_state.aux[n] = state_arr(i,j,k,UFX+n) / state_arr(i,j,k,URHO);
                                }
#endif
#ifdef AUX_THERMO
                                if (pair) {
                                    set_aux_comp_from_X(eos_state);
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
                                if (H > 0.0_rt) {
                                    dv = geometry_util::volume(i, j, k, geomdata);
                                    dm = (rho - rho_surface) * dv;
                                    // dH = dP/rho, so d(rho)/dC = rho / (dP/drho)_T.
                                    dmdc = rho * dv / eos_state.dpdr;
                                    extent = std::sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2]) + geomdata.CellSize(0);
                                }
                            }

                            return {norm, dm, dmdc, rho, dv, extent, x*dm, x*dmdc, x*x*dmdc};
                        });

                    }

                    ReduceTuple hv = reduce_data.value();
                    star_norm = amrex::max(star_norm, amrex::get<0>(hv));
                    trial_mass += amrex::get<1>(hv);
                    derivative += amrex::get<2>(hv);
                    star_peak = amrex::max(star_peak, amrex::get<3>(hv));
                    star_volume += amrex::get<4>(hv);
                    edge = amrex::max(edge, amrex::get<5>(hv));
                    moment += amrex::get<6>(hv);
                    first += amrex::get<7>(hv);
                    second += amrex::get<8>(hv);

                }

                ParallelDescriptor::ReduceRealSum(trial_mass);
                ParallelDescriptor::ReduceRealSum(derivative);
                if (pair) {
                    ParallelDescriptor::ReduceRealSum(moment);
                    ParallelDescriptor::ReduceRealSum(first);
                    ParallelDescriptor::ReduceRealSum(second);
                }
                if (std::abs(trial_mass / star_mass - 1.0_rt) < 0.1_rt * scf_relax_tol &&
                    (!pair || std::abs(moment) < 1.e-5_rt * scf_relax_tol * star_mass * separation)) {
                    break;
                }
                if (++mass_iter >= 30 || !(derivative > 0.0_rt)) {
                    amrex::Abort("SCF mass constraint failed to converge");
                }
                // Constrain both mass and first moment. A linear term in H
                // holds the star at its trial center during relaxation.
                Real step = (star_mass - trial_mass) / derivative;
                if (pair) {
                    const Real inertia = second - first * first / derivative;
                    if (!(inertia > 0.0_rt)) {
                        amrex::Abort("SCF cannot resolve the stellar mass distribution");
                    }
                    const Real da = -(moment + first * step) / inertia;
                    accel += da;
                    step -= da * first / derivative;
                }
                const Real bound = 0.5_rt * (potential_depth + bernoulli);
                bernoulli += std::clamp(step, -bound, bound);
            }

            ParallelDescriptor::ReduceRealMax(star_peak);
            ParallelDescriptor::ReduceRealMax(star_norm);
            ParallelDescriptor::ReduceRealSum(star_volume);
            ParallelDescriptor::ReduceRealMax(edge);
            Linf_norm = std::max(Linf_norm, star_norm / star_peak);
            peak_density = std::max(peak_density, star_peak);
            stellar_volume += star_volume;
            edge_fraction = std::max(edge_fraction, edge / cutoff);
            constants[star] = bernoulli;
            acceleration[star] = accel;
        }

        // For an isolated sphere H = 0 at C = -GM/R. This locates
        // the surface without rounding its volume to whole cells.
        const Real stellar_radius = do_rotation ? std::cbrt(3.0_rt * stellar_volume / (4.0_rt * std::numbers::pi_v<Real>))
                                        : -C::Gconst * target_mass / constants[0];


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
        Real secondary_mass = 0.0_rt;

        for (int lev = 0; lev <= new_finest; ++lev) {

            auto& cs = getLevel(lev);
            const auto geomdata = cs.Geom().data();
            const auto& state_new = cs.get_new_data(State_Type);
            const auto& phi_new = cs.get_new_data(PhiGrav_Type);
            const MultiFab* mask = lev < new_finest ? &getLevel(lev+1).build_fine_mask() : nullptr;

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
                    Real dM2 = 0.0_rt;
                    Real dM = 0.0, dK = 0.0, dU = 0.0, dE = 0.0;

                    if ((!mask_arr || mask_arr(i,j,k) > 0.0_rt) && state_arr(i,j,k,URHO) > 0.0_rt) {
                        const auto coord = geomdata.Coord();

                        GpuArray<Real, 3> r = {0.0};
                        position(i, j, k, geomdata, r);
                        for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                            r[n] -= problem::center[n];
                        }

                        Real dV = geometry_util::volume(i, j, k, geomdata);
                        dM = (state_arr(i,j,k,URHO) - rho_surface) * dV;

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

                        const bool secondary = pair && r[axis] > split;
                        dM2 = secondary ? dM : 0.0_rt;
                        dE = (eos_state.p - surface_pressure[secondary ? 1 : 0]) * dV;
                    }

                    return {dM, dK, dU, dE, dM2};
                });

            }

            ReduceTuple hv = reduce_data.value();
            mass += amrex::get<0>(hv);
            kin_eng += amrex::get<1>(hv);
            pot_eng += amrex::get<2>(hv);
            pressure_integral += amrex::get<3>(hv);
            secondary_mass += amrex::get<4>(hv);

        }

        ParallelDescriptor::ReduceRealSum(kin_eng);
        ParallelDescriptor::ReduceRealSum(pot_eng);
        ParallelDescriptor::ReduceRealSum(pressure_integral);
        ParallelDescriptor::ReduceRealSum(mass);

        Real virial_error = std::abs(2.0 * kin_eng + pot_eng + 3.0 * pressure_integral) / std::abs(pot_eng);

        // Now check to see if we're converged.

        Real mass_error = std::abs(mass / target_mass - 1.0_rt);
        Real force_error = 0.0_rt;
        Real force_change = 0.0_rt;
        if (pair) {
            ParallelDescriptor::ReduceRealSum(secondary_mass);
            mass_error = std::max(std::abs((mass-secondary_mass)/targets[0] - 1.0_rt),
                                  std::abs(secondary_mass/targets[1] - 1.0_rt));
            // A common acceleration cancels from the relative orbit.
            const Real relative = acceleration[1] - acceleration[0];
            const Real previous = previous_acceleration[1] - previous_acceleration[0];
            force_error = std::abs(relative) / (omega2 * separation);
            force_change = std::abs(relative - previous) / (omega2 * separation);
        }
        const bool is_relaxed = Linf_norm < scf_relax_tol && mass_error < scf_relax_tol &&
                                force_error < scf_relax_tol && force_change < scf_relax_tol;
        if (is_relaxed && pair && edge_fraction >= 1.0_rt) {
            amrex::Abort("Binary SCF requires detached stars inside their separate potential wells");
        }
        if (is_relaxed && edge_fraction >= 1.0_rt) {
            amrex::Abort("SCF star reaches the domain or corotation boundary");
        }

        if (ParallelDescriptor::IOProcessor()) {

            std::cout << std::endl << std::endl;
            std::cout << "   Relaxation iterations completed: " << ctr << std::endl;
            std::cout << "   Maximum density change / peak density: " << Linf_norm << std::endl;
            std::cout << "   Relative mass error: " << mass_error << std::endl;
            if (pair) {
                std::cout << "   Separation (cm): " << separation << std::endl;
                std::cout << "   Component masses (solar masses): " << (mass - secondary_mass) / C::M_solar
                          << " " << secondary_mass / C::M_solar << std::endl;
                std::cout << "   Relative acceleration correction: " << force_error << std::endl;
            } else {
                std::cout << (do_rotation ? "   Volume-equivalent radius (cm): " : "   Spherical radius (cm): ")
                          << stellar_radius << std::endl;
            }
            std::cout << "   Peak density: " << peak_density << std::endl;
            if (input_period > 0.0_rt) {
                std::cout << "   Rotational period (s): " << input_period << std::endl;
            }
            std::cout << "   Kinetic energy: " << kin_eng << std::endl;
            std::cout << "   Potential energy: " << pot_eng << std::endl;
            std::cout << "   Pressure integral above ambient: " << pressure_integral << std::endl;
            std::cout << "   Virial error: " << virial_error << std::endl;
            std::cout << "   Mass: " << mass / C::M_solar << " solar masses" << std::endl;

            if (is_relaxed) {
                std::cout << "  Relaxation completed!" << std::endl;
            }

            std::cout << std::endl << std::endl;

        }

        if (is_relaxed) {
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

#if __has_include(<problem_scf_check.H>)
            problem_scf_check(*this, new_finest, stellar_radius, mass, peak_density,
                              input_period, kin_eng, pot_eng, virial_error);
#endif
            return separation;
        }

        // For a circular orbit the relative acceleration is GM/a^2 - omega^2 a.
        // Its derivative at the Kepler separation is -3 omega^2.
        // Let the self-gravity of each displaced star settle before moving it again.
        if (pair && Linf_norm < 0.25_rt * scf_relax_tol && force_error >= scf_relax_tol &&
            force_change < 0.15_rt * force_error) {
            separation += (acceleration[1] - acceleration[0]) / (3.0_rt * omega2);
        }
        ctr++;

    }

    amrex::Abort("SCF failed to converge within castro.scf_max_iterations");
    return 0.0_rt;
}
#endif
#endif
