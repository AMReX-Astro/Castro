#include <algorithm>
#include <limits>
#include <numbers>
#include <sstream>

#include <AMReX_GpuPrint.H>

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
        Real g{};
        bool converged{};
    };

    using LevelData = Vector<std::unique_ptr<MultiFab>>;

    struct Star {
        Real target_mass{};
        Real center{};
        Real cutoff{};
        Real bernoulli{};
        Real acceleration{};
        scf_eos_t surface{};

        // Integrals and extrema for the current Bernoulli iterate.
        Real mass{};
        Real moment{};
        Real dM_dC{};
        Real dM_db{};
        Real dQ_db{};
        Real norm{};
        Real peak{};
        Real volume{};
        Real edge{};
    };

    /// Place both stars about the barycenter.
    void set_centers (Star& primary, Star& secondary, Real separation)
    {
        const Real total = primary.target_mass + secondary.target_mass;
        primary.center = -separation * secondary.target_mass / total;
        secondary.center = separation * primary.target_mass / total;
    }

    /// Assign cells to the nearer center along the binary axis.
    Real dividing_plane (const Vector<Star>& stars)
    {
        return stars.size() == 2 ? 0.5_rt * (stars[0].center + stars[1].center) : 0.0_rt;
    }

    /// Sample the uniform composition of each core and set H = 0 at the ambient density.
    void initialize_surfaces (Vector<Star>& stars, const MultiFab& initial_state,
                              const Geometry& geom, int axis, Real rho_surface, bool use_gibbs)
    {
        Real temperature = 0.0_rt;
        for (int n = 0; n < stars.size(); ++n) {
            GpuArray<Real, 3> pos{};
            for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                pos[d] = problem::center[d];
            }
            auto& star = stars[n];
            pos[axis] += star.center;
            const auto cell = geom.CellIndex(pos.data());
            if (!geom.Domain().contains(cell)) {
                amrex::Abort("SCF star " + std::to_string(n+1) +
                             " has its center outside the domain. Enlarge the domain.");
            }
            const Box core(cell, cell);
            const Real rho = initial_state.max(core, URHO);
            if (!(rho > rho_surface)) {
                amrex::Abort("SCF could not resolve the core of star " + std::to_string(n+1) +
                             " on level 0. Check the initial position and base grid resolution.");
            }
            if (n == 0) {
                temperature = initial_state.max(core, UTEMP);
            }
            auto& surface = star.surface;
            surface.rho = rho_surface;
            surface.T = temperature;
            for (int k = 0; k < NumSpec; ++k) {
                surface.xn[k] = initial_state.max(core, UFS+k) / rho;
            }
#if NAUX_NET > 0 && !defined(AUX_THERMO)
            for (int k = 0; k < NumAux; ++k) {
                surface.aux[k] = initial_state.max(core, UFX+k) / rho;
            }
#endif
#ifdef AUX_THERMO
            set_aux_comp_from_X(surface);
#endif
            eos(eos_input_rt, surface);
            if (!use_gibbs && surface.dsdr != 0.0_rt) {
                amrex::Abort("SCF requires (T,g) for a thermal EOS");
            }
        }
    }

    /// Store the negative effective potential inside the star's cutoff.
    Real effective_potential (Castro& base, const LevelData& state_vec, LevelData& neg_phi_eff,
                              int axis, Real offset, Real cutoff)
    {
        const int finest_level = static_cast<int>(state_vec.size()) - 1;
        for (int lev = 0; lev <= finest_level; ++lev) {

            auto geomdata = base.getLevel(lev).Geom().data();

            neg_phi_eff[lev]->setVal(0.0);

            const auto& phi = base.getLevel(lev).get_new_data(PhiGrav_Type);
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
            amrex::Abort("SCF found no potential well. Check the initial density and domain size.");
        }
        return potential_depth;
    }

    /// Evaluate the density, mass, first moment and their derivatives at fixed potential.
    void evaluate_trial (Castro& base, const LevelData& state_vec, const LevelData& neg_phi_eff,
                         Vector<Star>& stars, int star, int axis)
    {
        const int finest_level = static_cast<int>(state_vec.size()) - 1;
        auto& component = stars[star];
        const Real offset = component.center;
        const bool pair = stars.size() == 2;
        const Real split = dividing_plane(stars);
        const bool use_gibbs = is_input_valid(eos_input_tg);
        const Real surface_value = use_gibbs ? component.surface.g : component.surface.h;
        const Real temperature = component.surface.T;
        const Real rho_surface = component.surface.rho;
        // Capture only the EOS inputs needed by the device kernel.
        GpuArray<Real, NumSpec> composition{};
        for (int n = 0; n < NumSpec; ++n) {
            composition[n] = component.surface.xn[n];
        }
        const Real bernoulli = component.bernoulli;
        const Real accel = component.acceleration;

        // Accumulate over uncovered cells from all levels for this iterate only.
        component.mass = 0.0_rt;
        component.moment = 0.0_rt;
        component.dM_dC = 0.0_rt;
        component.dM_db = 0.0_rt;
        component.dQ_db = 0.0_rt;
        component.norm = 0.0_rt;
        component.peak = 0.0_rt;
        component.volume = 0.0_rt;
        component.edge = 0.0_rt;

        for (int lev = 0; lev <= finest_level; ++lev) {

            const auto geomdata = base.getLevel(lev).Geom().data();
            const auto& initial = base.getLevel(lev).get_new_data(State_Type);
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
                            eos_state.xn[n] = composition[n];
                        }
#if NAUX_NET > 0
                        for (int n = 0; n < NumAux; ++n) {
                            eos_state.aux[n] = state_arr(i,j,k,UFX+n) / state_arr(i,j,k,URHO);
                        }
#endif
#ifdef AUX_THERMO
                        set_aux_comp_from_X(eos_state);
#endif
                        if (H <= 0.0_rt) {
                            eos_state.rho = rho_surface;
                            eos(eos_input_rt, eos_state);
                        } else if (use_gibbs) {
                            eos_state.g = surface_value + H;
                            eos(eos_input_tg, eos_state);
                        } else {
                            eos_state.h = surface_value + H;
                            eos(eos_input_th, eos_state);
                        }
                        if (!eos_state.converged) {
                            AMREX_DEVICE_PRINTF("SCF star %d, level %d, cell (%d,%d,%d): T = %g, H = %g, rho = %g\n",
                                                star+1, lev, i, j, k, temperature, H, eos_state.rho);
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
            component.norm = amrex::max(component.norm, amrex::get<0>(hv));
            component.mass += amrex::get<1>(hv);
            component.dM_dC += amrex::get<2>(hv);
            component.peak = amrex::max(component.peak, amrex::get<3>(hv));
            component.volume += amrex::get<4>(hv);
            component.edge = amrex::max(component.edge, amrex::get<5>(hv));
            component.moment += amrex::get<6>(hv);
            component.dM_db += amrex::get<7>(hv);
            component.dQ_db += amrex::get<8>(hv);

        }

        ParallelDescriptor::ReduceRealSum(component.mass);
        ParallelDescriptor::ReduceRealSum(component.dM_dC);
        if (pair) {
            ParallelDescriptor::ReduceRealSum(component.moment);
            ParallelDescriptor::ReduceRealSum(component.dM_db);
            ParallelDescriptor::ReduceRealSum(component.dQ_db);
        }
    }

    /// Newton update for M = target and, for a binary, Q = integral(x rho dV) = 0.
    /// Here x is the displacement along the line of centers relative to this star.
    /// With H = C - Phi_eff + b x, the Jacobian is symmetric since dQ/dC = dM/db.
    void newton_step (Star& star, Real potential_depth, bool pair)
    {
        Real dC = (star.target_mass - star.mass) / star.dM_dC;
        if (pair) {
            const Real schur = star.dQ_db - star.dM_db * star.dM_db / star.dM_dC;
            if (!(schur > 0.0_rt)) {
                amrex::Abort("SCF cannot resolve the stellar mass distribution along the binary axis. "
                             "Check the grid resolution.");
            }
            const Real db = -(star.moment + star.dM_db * dC) / schur;
            star.acceleration += db;
            dC -= db * star.dM_db / star.dM_dC;
        }
        const Real bound = 0.5_rt * (potential_depth + star.bernoulli);
        star.bernoulli += std::clamp(dC, -bound, bound);
    }

    /// Solve the stellar constraints while the gravitational potential stays fixed.
    void solve_bernoulli (Castro& base, const LevelData& state_vec, const LevelData& neg_phi_eff,
                          Vector<Star>& stars, int star, int axis, Real separation,
                          Real potential_depth, bool first_iteration)
    {
        auto& component = stars[star];
        const bool pair = stars.size() == 2;
        // Half the central potential is the surface potential for an n = 1 polytrope.
        if (first_iteration || component.bernoulli <= -potential_depth) {
            component.bernoulli = -0.5_rt * potential_depth;
        }

        for (int iter = 1; ; ++iter) {
            evaluate_trial(base, state_vec, neg_phi_eff, stars, star, axis);
            if (std::abs(component.mass / component.target_mass - 1.0_rt) < 0.1_rt * scf_relax_tol &&
                (!pair || std::abs(component.moment) < 1.e-5_rt * scf_relax_tol * component.target_mass * separation)) {
                ParallelDescriptor::ReduceRealMax(component.peak);
                ParallelDescriptor::ReduceRealMax(component.norm);
                ParallelDescriptor::ReduceRealSum(component.volume);
                ParallelDescriptor::ReduceRealMax(component.edge);
                return;
            }
            if (iter >= 30 || !(component.dM_dC > 0.0_rt)) {
                std::ostringstream msg;
                msg << "SCF star " << star+1 << ", Bernoulli iteration " << iter
                    << ": mass = " << component.mass / C::M_solar << ", target = "
                    << component.target_mass / C::M_solar << " solar masses";
                if (pair) {
                    msg << ", first moment / (M a) = " << component.moment / (component.target_mass * separation);
                }
                msg << (component.dM_dC > 0.0_rt ? ". Stellar constraints did not converge."
                                             : ". No positive mass response. Check the resolved stellar core.");
                amrex::Abort(msg.str());
            }
            newton_step(component, potential_depth, pair);
        }
    }

    struct Diagnostics {
        Real mass;
        Real secondary_mass;
        Real kinetic;
        Real potential;
        Real pressure;
        Real virial;
        Real radius{};
        Real peak_density{};
        Real density_error{};
        Real mass_error{};
        Real force_error{};
        Real force_change{};
        Real relative_acceleration{};

        /// Both the density distribution and the relative orbit must have settled.
        bool converged () const
        {
            return density_error < scf_relax_tol && mass_error < scf_relax_tol &&
                   force_error < scf_relax_tol && force_change < scf_relax_tol;
        }

        /// Let the self-gravity of each displaced star settle before moving it again.
        bool ready_to_adjust_separation () const
        {
            return density_error < 0.25_rt * scf_relax_tol && force_error >= scf_relax_tol &&
                   force_change < 0.15_rt * force_error;
        }
    };

    /// Integrate the updated state on uncovered cells after the gravity solve.
    Diagnostics integrals (Castro& base, int new_finest, const Vector<Star>& stars, int axis)
    {
        const bool pair = stars.size() == 2;
        const Real split = dividing_plane(stars);
        const Real rho_surface = stars[0].surface.rho;
        const GpuArray<Real, 2> surface_pressure{stars[0].surface.p, stars.back().surface.p};
        Real kin_eng = 0.0;
        Real pot_eng = 0.0;
        Real pressure_integral = 0.0;
        Real mass = 0.0;
        Real secondary_mass = 0.0_rt;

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
        if (pair) {
            ParallelDescriptor::ReduceRealSum(secondary_mass);
        }
        return {mass, secondary_mass, kin_eng, pot_eng, pressure_integral, virial_error};
    }

    /// Keplerian separation for a binary or the corotation limit for one star.
    Real corotation_radius (const Vector<Star>& stars)
    {
        if (!do_rotation) {
            return std::numeric_limits<Real>::max();
        }
        const Real mass = stars[0].target_mass + (stars.size() == 2 ? stars[1].target_mass : 0.0_rt);
        return std::cbrt(C::Gconst * mass / amrex::Math::powi<2>(get_omega()));
    }

    /// Infer the orbital axis and sample the isotherm once, before any regrids.
    int initialize_stars (Castro& base, std::initializer_list<Real> masses,
                          Vector<Star>& stars, Real& separation)
    {
        if (masses.size() != 1 && masses.size() != 2) {
            amrex::Abort("SCF requires one or two target masses");
        }
        stars.resize(masses.size());
        for (int n = 0; n < stars.size(); ++n) {
            stars[n].target_mass = masses.begin()[n];
            if (!(stars[n].target_mass > 0.0_rt)) {
                amrex::Abort("SCF requires positive target masses in grams");
            }
        }

        const auto& initial_state = base.get_new_data(State_Type);
        const auto& geom = base.Geom();
        const bool pair = stars.size() == 2;
        if (do_rotation && !rotation_include_centrifugal) {
            amrex::Abort("Rotating SCF requires the centrifugal potential");
        }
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

        const Real rho_surface = initial_state.min(URHO);
        if (!(rho_surface > 0.0_rt)) {
            amrex::Abort("SCF requires a positive ambient density");
        }

        int axis = 0;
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
            separation = corotation_radius(stars);
            set_centers(stars[0], stars[1], separation);
        }
        // Keep the same isotherm even if regridding recomputes UTEMP from energy.
        initialize_surfaces(stars, initial_state, geom, axis, rho_surface, use_gibbs);
        return axis;
    }

    /// Limit the integration to the central potential well.
    Real radial_limit (const Geometry& geom, Real corotation)
    {
        Real limit = corotation;
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            if (!(geom.IsRZ() && d == 0)) {
                limit = std::min(limit, problem::center[d] - geom.ProbLo(d));
            }
            limit = std::min(limit, geom.ProbHi(d) - problem::center[d]);
        }
        return limit;
    }

    /// Solve H = C - Phi_eff + b x at fixed gravity, subject to M = M_target and Q = 0.
    void solve_density (Castro& base, int finest_level, Vector<Star>& stars,
                        int axis, Real separation, bool first_iteration)
    {
        const bool pair = stars.size() == 2;
        if (pair) {
            set_centers(stars[0], stars[1], separation);
        }
        const Real limit = radial_limit(base.Geom(), corotation_radius(stars));
        const int n_levs = finest_level + 1;

        LevelData neg_phi_eff(n_levs);
        LevelData state_vec(n_levs);

        // Mask covered cells in the scratch state used for the inner EOS iterations.
        for (int lev = 0; lev <= finest_level; ++lev) {
            const auto& state = base.getLevel(lev).get_new_data(State_Type);
            neg_phi_eff[lev] = std::make_unique<MultiFab>(state.boxArray(), state.DistributionMap(), 1, 0);
            state_vec[lev] = std::make_unique<MultiFab>(state.boxArray(), state.DistributionMap(), NUM_STATE, 0);
            MultiFab::Copy(*state_vec[lev], state, 0, 0, NUM_STATE, 0);

            if (lev < finest_level) {
                const MultiFab& mask = base.getLevel(lev+1).build_fine_mask();

                for (int n = 0; n < NUM_STATE; ++n) {
                    MultiFab::Multiply(*state_vec[lev], mask, 0, n, 1, 0);
                }
            }
        }

        const auto& geom = base.Geom();
        for (int star = 0; star < stars.size(); ++star) {
            auto& component = stars[star];
            component.cutoff = limit;
            if (pair) {
                const Real x = problem::center[axis] + component.center;
                component.cutoff = std::min({0.5_rt * separation, limit, geom.ProbHi(axis) - x, x - geom.ProbLo(axis)});
                if (!(component.cutoff > 0.0_rt)) {
                    amrex::Abort("SCF binary lies outside the domain. Enlarge the domain to contain both stars.");
                }
            }

            const Real depth = effective_potential(base, state_vec, neg_phi_eff, axis,
                                                   component.center, component.cutoff);
            solve_bernoulli(base, state_vec, neg_phi_eff, stars, star, axis,
                            separation, depth, first_iteration);
        }

        // Replace the old density only after measuring the change for both stars.
        for (int lev = 0; lev <= finest_level; ++lev) {
            MultiFab::Copy(base.getLevel(lev).get_new_data(State_Type), *state_vec[lev], 0, 0, NUM_STATE, 0);
        }

        for (int lev = finest_level-1; lev >= 0; --lev) {
            base.getLevel(lev).avgDown();
        }
    }

    /// Measure the density, mass and relative acceleration residuals.
    Diagnostics diagnostics (Castro& base, int finest, const Vector<Star>& stars, int axis,
                             Real separation, Real previous)
    {
        auto diag = integrals(base, finest, stars, axis);
        const bool pair = stars.size() == 2;
        const Real target_mass = stars[0].target_mass + (pair ? stars[1].target_mass : 0.0_rt);
        Real stellar_volume = 0.0_rt;
        for (const auto& component : stars) {
            diag.density_error = std::max(diag.density_error, component.norm / component.peak);
            diag.peak_density = std::max(diag.peak_density, component.peak);
            stellar_volume += component.volume;
        }

        // For an isolated sphere H = 0 at C = -GM/R. This locates
        // the surface without rounding its volume to whole cells.
        diag.radius = do_rotation
            ? std::cbrt(3.0_rt * stellar_volume / (4.0_rt * std::numbers::pi_v<Real>))
            : -C::Gconst * target_mass / stars[0].bernoulli;

        diag.mass_error = std::abs(diag.mass / target_mass - 1.0_rt);
        if (pair) {
            const Real primary_mass = diag.mass - diag.secondary_mass;
            diag.mass_error = std::max(std::abs(primary_mass / stars[0].target_mass - 1.0_rt),
                                       std::abs(diag.secondary_mass / stars[1].target_mass - 1.0_rt));
            diag.relative_acceleration = stars[1].acceleration - stars[0].acceleration;
            // A common acceleration cancels from the relative orbit.
            const Real orbital_acceleration = amrex::Math::powi<2>(get_omega()) * separation;
            diag.force_error = std::abs(diag.relative_acceleration) / orbital_acceleration;
            diag.force_change = std::abs(diag.relative_acceleration - previous) / orbital_acceleration;
        }
        return diag;
    }

    /// Reject a converged model truncated by the integration boundary.
    void check_surface (const Vector<Star>& stars, Real separation)
    {
        for (int n = 0; n < stars.size(); ++n) {
            const auto& component = stars[n];
            if (component.edge >= component.cutoff) {
                std::ostringstream msg;
                msg << "SCF star " << n+1 << " reaches its cutoff at " << component.cutoff << " cm. ";
                if (stars.size() == 2 && component.cutoff == 0.5_rt * separation) {
                    msg << "Detached stars must fit inside half the separation. Try a longer orbital period.";
                } else if (component.cutoff == corotation_radius(stars)) {
                    msg << "The star reaches corotation. Try a longer rotation period.";
                } else {
                    msg << "Enlarge the computational domain.";
                }
                amrex::Abort(msg.str());
            }
        }
    }

    /// Report the residuals used for convergence and the independent virial check.
    void print_iteration (int ctr, Real separation, const Diagnostics& diag)
    {
        amrex::Print os;
        os << "\n\n";
        os << "   Relaxation iterations completed: " << ctr << "\n";
        os << "   Maximum density change / peak density: " << diag.density_error << "\n";
        os << "   Relative mass error: " << diag.mass_error << "\n";
        if (separation > 0.0_rt) {
            os << "   Separation (cm): " << separation << "\n";
            os << "   Component masses (solar masses): " << (diag.mass - diag.secondary_mass) / C::M_solar
               << " " << diag.secondary_mass / C::M_solar << "\n";
            os << "   Relative acceleration correction: " << diag.force_error << "\n";
            os << "   Change in relative correction: " << diag.force_change << "\n";
        } else {
            os << (do_rotation ? "   Volume-equivalent radius (cm): " : "   Spherical radius (cm): ")
               << diag.radius << "\n";
        }
        os << "   Peak density: " << diag.peak_density << "\n";
        if (do_rotation) {
            os << "   Rotational period (s): " << rotational_period << "\n";
        }
        os << "   Kinetic energy: " << diag.kinetic << "\n";
        os << "   Potential energy: " << diag.potential << "\n";
        os << "   Pressure integral above ambient: " << diag.pressure << "\n";
        os << "   Virial error: " << diag.virial << "\n";
        os << "   Mass: " << diag.mass / C::M_solar << " solar masses\n";
    }

    /// Compute g = -grad(Phi) on the final hierarchy and synchronize coarse levels.
    void finalize_model (Castro& base, Gravity& grav, int finest, const Vector<Star>& stars, Real separation,
                         const Diagnostics& diag)
    {
        check_surface(stars, separation);
        for (int lev = 0; lev <= finest; ++lev) {
            auto& level = base.getLevel(lev);
            grav.get_new_grav_vector(lev, level.get_new_data(Gravity_Type),
                                     level.get_state_data(Gravity_Type).curTime());
        }
        for (int lev = finest-1; lev >= 0; --lev) {
            base.getLevel(lev).avgDown();
        }
#if __has_include(<problem_scf_check.H>)
        problem_scf_check(base, finest, diag.radius, diag.mass, diag.peak_density,
                          do_rotation ? rotational_period : 0.0_rt, diag.kinetic, diag.potential, diag.virial);
#else
        amrex::ignore_unused(diag);
#endif
        Print() << "  Relaxation completed!\n";
    }

    /// Regridding may change the finest level before the multilevel Poisson solve.
    void solve_poisson (Amr& hierarchy, Gravity& grav, Real time)
    {
        if (hierarchy.maxLevel() > 0) {
            hierarchy.regrid(0, time);
        }
        grav.multilevel_solve_for_new_phi(0, hierarchy.finestLevel());
    }

    /// Include all residuals in the error even when the iteration log is unavailable.
    void report_nonconvergence (const Diagnostics& diag, bool pair)
    {
        std::ostringstream msg;
        msg << "SCF reached castro.scf_max_iterations = " << scf_max_iterations
            << " before meeting castro.scf_relax_tol = " << scf_relax_tol
            << ". Final relative errors: density = " << diag.density_error << ", mass = " << diag.mass_error;
        if (pair) {
            msg << ", acceleration correction = " << diag.force_error << ", change = " << diag.force_change;
        }
        amrex::Abort(msg.str());
    }
} // namespace scf

Real Castro::scf_relaxation(std::initializer_list<Real> masses)
{
    AMREX_ASSERT(level == 0);
    if (!do_grav || !gravity || gravity->get_gravity_type() != "PoissonGrav") {
        amrex::Abort("SCF requires castro.do_grav = 1 and gravity.gravity_type = PoissonGrav");
    }

    Vector<scf::Star> stars;
    Real separation = 0.0_rt;
    const int axis = scf::initialize_stars(*this, masses, stars, separation);
    scf::Diagnostics diag{};

    for (int iter = 1; iter <= scf_max_iterations; ++iter) {

        // H_i = C_i - Phi_eff + b_i (x - x_i), at fixed mass and center.
        scf::solve_density(*this, parent->finestLevel(), stars, axis, separation, iter == 1);

        // Laplacian(Phi) = 4 pi G rho.
        scf::solve_poisson(*parent, *gravity, state[State_Type].curTime());

        const int finest = parent->finestLevel();
        diag = scf::diagnostics(*this, finest, stars, axis, separation, diag.relative_acceleration);
        scf::print_iteration(iter, separation, diag);

        if (diag.converged()) {
            scf::finalize_model(*this, *gravity, finest, stars, separation, diag);
            return separation;
        }

        // At the Keplerian separation, d(GM/a^2 - omega^2 a)/da = -3 omega^2.
        if (stars.size() == 2 && diag.ready_to_adjust_separation()) {
            separation += diag.relative_acceleration / (3.0_rt * amrex::Math::powi<2>(get_omega()));
        }
    }

    scf::report_nonconvergence(diag, stars.size() == 2);
    return 0.0_rt;
}
#endif
#endif
