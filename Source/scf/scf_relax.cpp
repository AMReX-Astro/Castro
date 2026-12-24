#include <algorithm>
#include <limits>
#include <numbers>
#include <sstream>
#include <tuple>
#include <utility>

#include <AMReX_GpuPrint.H>
#include <AMReX_RealVect.H>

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

    using LevelData = Vector<MultiFab>;

    using Position = RealVectND<3>;
    constexpr int max_stars = 2;

    struct Star {
        Real target_mass{};
        Position center{};
        Real bernoulli{};
        Real acceleration{}; // Positive away from the barycenter.
        Real previous_acceleration{};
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

    /// Distance between the centers of the binary.
    Real separation (const Vector<Star>& stars)
    {
        return (stars[1].center - stars[0].center).vectorLength();
    }

    /// Place both stars about the barycenter along a unit vector from primary to secondary.
    void set_centers (Star& primary, Star& secondary, const Position& direction, Real distance)
    {
        const Real total = primary.target_mass + secondary.target_mass;
        primary.center = direction * (-distance * secondary.target_mass / total);
        secondary.center = direction * (distance * primary.target_mass / total);
    }

    /// Capture just the stellar positions in device kernels.
    auto stellar_centers (const Vector<Star>& stars)
    {
        GpuArray<Position, max_stars> centers{};
        for (int n = 0; n < stars.size(); ++n) {
            centers[n] = stars[n].center;
        }
        return centers;
    }

    /// Break ties in favor of the first star so each cell is counted exactly once.
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    int nearest_star (const Position& r, const GpuArray<Position, max_stars>& centers, int count)
    {
        int nearest = 0;
        Real distance2 = (r - centers[0]).radSquared();
        for (int n = 1; n < count; ++n) {
            const Real d2 = (r - centers[n]).radSquared();
            if (d2 < distance2) {
                nearest = n;
                distance2 = d2;
            }
        }
        return nearest;
    }

    /// Sample the uniform composition of each core and set H = 0 at the ambient density.
    void initialize_surfaces (Vector<Star>& stars, const MultiFab& initial_state,
                              const Geometry& geom, Real rho_surface, bool use_gibbs)
    {
        Real temperature = 0.0_rt;
        for (int n = 0; n < stars.size(); ++n) {
            auto& star = stars[n];
            GpuArray<Real, 3> pos{};
            for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                pos[d] = problem::center[d] + star.center[d];
            }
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

    /// Position relative to the origin of the rotating frame.
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    GpuArray<Real, 3> relative_position (int i, int j, int k, const GeometryData& geomdata)
    {
        GpuArray<Real, 3> r{};
        position(i, j, k, geomdata, r);
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            r[d] -= problem::center[d];
        }
        return r;
    }

    /// Store the negative effective potential inside the star's cutoff.
    Real effective_potential (Castro& base, const LevelData& rho_old, LevelData& neg_phi_eff,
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
                    // Beyond the star the centrifugal term can make H positive again.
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

    /// Evaluate the density, mass, first moment and their derivatives at fixed potential.
    void evaluate_trial (Castro& base, const LevelData& rho_old, const LevelData& neg_phi_eff,
                         Vector<Star>& stars, int star)
    {
        auto& component = stars[star];
        const auto centers = stellar_centers(stars);
        const int count = static_cast<int>(stars.size());
        const Real radius = component.center.vectorLength();
        const Position outward = radius > 0.0_rt ? component.center / radius : Position{};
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

        for (int lev = 0; lev < rho_old.size(); ++lev) {

            const auto geomdata = base.getLevel(lev).Geom().data();
            auto& state = base.getLevel(lev).get_new_data(State_Type);
            ReduceOps<ReduceOpMax, ReduceOpSum, ReduceOpSum, ReduceOpMax, ReduceOpSum, ReduceOpMax,
                      ReduceOpSum, ReduceOpSum, ReduceOpSum> reduce_op;
            ReduceData<Real, Real, Real, Real, Real, Real, Real, Real, Real> reduce_data(reduce_op);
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
                    const Position dr = r - centers[star];
                    const Real x = dr.dotProduct(outward);

                    // Masked coarse cells will be filled by averaging down.
                    const Real old_rho = old_density(i,j,k);
                    if (old_rho > 0.0_rt && nearest_star(r, centers, count) == star) {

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
                            extent = dr.vectorLength() + geomdata.CellSize(0);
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
        if (count > 1) {
            ParallelDescriptor::ReduceRealSum(component.moment);
            ParallelDescriptor::ReduceRealSum(component.dM_db);
            ParallelDescriptor::ReduceRealSum(component.dQ_db);
        }
    }

    /// Newton update for M = target and, for a binary, Q = integral(x rho dV) = 0.
    /// Here x is the displacement from this star along its outward radial direction.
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
    void solve_bernoulli (Castro& base, const LevelData& rho_old, const LevelData& neg_phi_eff,
                          Vector<Star>& stars, int star,
                          Real potential_depth, bool first_iteration)
    {
        auto& component = stars[star];
        const bool pair = stars.size() == 2;
        component.previous_acceleration = component.acceleration;

        // Half the central potential is the surface potential for an n = 1 polytrope.
        if (first_iteration || component.bernoulli <= -potential_depth) {
            component.bernoulli = -0.5_rt * potential_depth;
        }

        for (int iter = 1; ; ++iter) {
            evaluate_trial(base, rho_old, neg_phi_eff, stars, star);
            if (std::abs(component.mass / component.target_mass - 1.0_rt) < 0.1_rt * scf_relax_tol &&
                (!pair || std::abs(component.moment) < 1.e-5_rt * scf_relax_tol * component.target_mass * separation(stars))) {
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
                    msg << ", first moment / (M a) = " << component.moment / (component.target_mass * separation(stars));
                }
                msg << (component.dM_dC > 0.0_rt ? ". Stellar constraints did not converge."
                                             : ". No positive mass response. Check the resolved stellar core.");
                amrex::Abort(msg.str());
            }
            newton_step(component, potential_depth, pair);
        }
    }

    /// Integrate the updated state on uncovered cells after the gravity solve.
    auto integrals (Castro& base, int new_finest, Vector<Star>& stars)
    {
        const auto centers = stellar_centers(stars);
        const int count = static_cast<int>(stars.size());
        Real kin_eng = 0.0;
        Real pot_eng = 0.0;
        Real pressure_integral = 0.0;
        for (int index = 0; index < count; ++index) {
            auto& star = stars[index];
            star.mass = 0.0_rt;
            const Real rho_surface = star.surface.rho;
            const Real surface_pressure = star.surface.p;

            for (int lev = 0; lev <= new_finest; ++lev) {

                auto& cs = base.getLevel(lev);
                const auto geomdata = cs.Geom().data();
                const auto& state_new = cs.get_new_data(State_Type);
                const auto& phi_new = cs.get_new_data(PhiGrav_Type);
                const MultiFab* mask = lev < new_finest ? &base.getLevel(lev+1).build_fine_mask() : nullptr;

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
                        if ((mask_arr && mask_arr(i,j,k) <= 0.0_rt) || state_arr(i,j,k,URHO) <= 0.0_rt) {
                            return {0.0_rt, 0.0_rt, 0.0_rt, 0.0_rt};
                        }

                        const auto r = relative_position(i, j, k, geomdata);
                        if (nearest_star(r, centers, count) != index) {
                            return {0.0_rt, 0.0_rt, 0.0_rt, 0.0_rt};
                        }

                        const Real dV = geometry_util::volume(i, j, k, geomdata);
                        const Real dM = (state_arr(i,j,k,URHO) - rho_surface) * dV;

                        Real dK = 0.0_rt;
                        if (do_rotation) {
                            dK = -rotational_potential(r, get_omega_vec(geomdata, j), geomdata.Coord()) * dM;
                        }

                        const Real dU = 0.5_rt * phi_arr(i,j,k) * dM;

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

                        const Real dE = (eos_state.p - surface_pressure) * dV;
                        return {dM, dK, dU, dE};
                    });

                }

                ReduceTuple hv = reduce_data.value();
                star.mass += amrex::get<0>(hv);
                kin_eng += amrex::get<1>(hv);
                pot_eng += amrex::get<2>(hv);
                pressure_integral += amrex::get<3>(hv);
            }
            ParallelDescriptor::ReduceRealSum(star.mass);
        }

        ParallelDescriptor::ReduceRealSum(kin_eng);
        ParallelDescriptor::ReduceRealSum(pot_eng);
        ParallelDescriptor::ReduceRealSum(pressure_integral);
        return std::tuple{kin_eng, pot_eng, pressure_integral};
    }

    /// Keplerian separation for a binary or the corotation limit for one star.
    Real corotation_radius (const Vector<Star>& stars)
    {
        if (!do_rotation) {
            return std::numeric_limits<Real>::max();
        }
        Real mass = 0.0_rt;
        for (const auto& star : stars) {
            mass += star.target_mass;
        }
        return std::cbrt(C::Gconst * mass / amrex::Math::powi<2>(get_omega()));
    }

    /// Infer the orbital axis and sample the isotherm once, before any regrids.
    void initialize_stars (Castro& base, std::initializer_list<Real> masses, Vector<Star>& stars)
    {
        if (masses.size() == 0 || masses.size() > max_stars) {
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

        if (pair) {
            int axis = 0;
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
            Position direction{};
            direction[axis] = 1.0_rt;
            set_centers(stars[0], stars[1], direction, corotation_radius(stars));
        }
        // Keep the same isotherm even if regridding recomputes UTEMP from energy.
        initialize_surfaces(stars, initial_state, geom, rho_surface, use_gibbs);
    }

    /// Detached stars must fit within half the distance to their nearest neighbor.
    Real detached_limit (const Vector<Star>& stars, int star)
    {
        Real limit = std::numeric_limits<Real>::max();
        for (int n = 0; n < stars.size(); ++n) {
            if (n != star) {
                limit = std::min(limit, 0.5_rt * (stars[n].center - stars[star].center).vectorLength());
            }
        }
        return limit;
    }

    Real radial_limit (const Geometry& geom, const Vector<Star>& stars, int star)
    {
        Real limit = std::min(corotation_radius(stars), detached_limit(stars, star));
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            const Real x = problem::center[d] + stars[star].center[d];
            if (!(geom.IsRZ() && d == 0)) {
                limit = std::min(limit, x - geom.ProbLo(d));
            }
            limit = std::min(limit, geom.ProbHi(d) - x);
        }
        if (!(limit > 0.0_rt)) {
            amrex::Abort("SCF stellar center lies outside the domain. Enlarge the domain.");
        }
        return limit;
    }

    /// Solve H = C - Phi_eff + b x at fixed gravity, subject to M = M_target and Q = 0.
    void solve_density (Castro& base, int finest_level, Vector<Star>& stars, bool first_iteration)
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

        for (int star = 0; star < stars.size(); ++star) {
            const Real cutoff = radial_limit(base.Geom(), stars, star);
            const Real depth = effective_potential(base, rho_old, neg_phi_eff,
                                                   stars[star].center, cutoff);
            solve_bernoulli(base, rho_old, neg_phi_eff, stars, star,
                            depth, first_iteration);
        }

        for (int lev = finest_level-1; lev >= 0; --lev) {
            base.getLevel(lev).avgDown();
        }
    }

    /// Reject a converged model truncated by the integration boundary.
    void check_surface (const Geometry& geom, const Vector<Star>& stars)
    {
        for (int n = 0; n < stars.size(); ++n) {
            const Real cutoff = radial_limit(geom, stars, n);
            if (stars[n].edge >= cutoff) {
                std::ostringstream msg;
                msg << "SCF star " << n+1 << " reaches its cutoff at " << cutoff << " cm. ";
                if (cutoff == detached_limit(stars, n)) {
                    msg << "Detached stars must fit inside half the separation. Try a longer orbital period.";
                } else if (cutoff == corotation_radius(stars)) {
                    msg << "The star reaches corotation. Try a longer rotation period.";
                } else {
                    msg << "Enlarge the computational domain.";
                }
                amrex::Abort(msg.str());
            }
        }
    }

    /// Compute g = -grad(Phi) on the final hierarchy and synchronize coarse levels.
    void update_gravity (Castro& base, Gravity& grav, int finest)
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
    void solve_poisson (Amr& hierarchy, Gravity& grav, Real time)
    {
        if (hierarchy.maxLevel() > 0) {
            hierarchy.regrid(0, time);
        }
        grav.multilevel_solve_for_new_phi(0, hierarchy.finestLevel());
    }

    /// Fractional imbalance of the relative orbit. The outward radial directions
    /// are opposite, so the corrections add and a common acceleration cancels.
    auto orbital_correction (const Vector<Star>& stars)
    {
        if (stars.size() == 1) {
            return std::pair{0.0_rt, 0.0_rt};
        }
        const Real scale = amrex::Math::powi<2>(get_omega()) * separation(stars);
        const Real current = stars[0].acceleration + stars[1].acceleration;
        const Real previous = stars[0].previous_acceleration + stars[1].previous_acceleration;
        return std::pair{current / scale, std::abs(current - previous) / scale};
    }

    /// Check equilibrium at the current separation. For an unconverged binary,
    /// update the separation only after the density and acceleration have settled.
    bool finalize_iteration (Castro& base, Gravity& grav, int finest, Vector<Star>& stars, int iter)
    {
        const auto [kinetic, potential, pressure] = integrals(base, finest, stars);
        const Real virial = std::abs(2.0_rt * kinetic + potential + 3.0_rt * pressure) / std::abs(potential);
        const bool pair = stars.size() == 2;
        Real mass = 0.0_rt;
        Real mass_error = 0.0_rt;
        Real density_error = 0.0_rt;
        Real peak_density = 0.0_rt;
        Real stellar_volume = 0.0_rt;
        for (const auto& component : stars) {
            mass += component.mass;
            mass_error = std::max(mass_error, std::abs(component.mass / component.target_mass - 1.0_rt));
            density_error = std::max(density_error, component.norm / component.peak);
            peak_density = std::max(peak_density, component.peak);
            stellar_volume += component.volume;
        }

        // For an isolated sphere H = 0 at C = -GM/R. This locates
        // the surface without rounding its volume to whole cells.
        const Real radius = do_rotation
            ? std::cbrt(3.0_rt * stellar_volume / (4.0_rt * std::numbers::pi_v<Real>))
            : -C::Gconst * stars[0].target_mass / stars[0].bernoulli;

        const auto [correction, force_change] = orbital_correction(stars);
        const Real force_error = std::abs(correction);

        {
            amrex::Print os;
            os << "\n\n";
            os << "   Relaxation iterations completed: " << iter << "\n";
            os << "   Maximum density change / peak density: " << density_error << "\n";
            os << "   Relative mass error: " << mass_error << "\n";
            if (pair) {
                os << "   Separation (cm): " << separation(stars) << "\n";
                os << "   Component masses (solar masses):";
                for (const auto& star : stars) {
                    os << " " << star.mass / C::M_solar;
                }
                os << "\n";
                os << "   Relative acceleration correction: " << force_error << "\n";
                os << "   Change in relative correction: " << force_change << "\n";
            } else {
                os << (do_rotation ? "   Volume-equivalent radius (cm): " : "   Spherical radius (cm): ")
                   << radius << "\n";
            }
            os << "   Peak density: " << peak_density << "\n";
            if (do_rotation) {
                os << "   Rotational period (s): " << rotational_period << "\n";
            }
            os << "   Kinetic energy: " << kinetic << "\n";
            os << "   Potential energy: " << potential << "\n";
            os << "   Pressure integral above ambient: " << pressure << "\n";
            os << "   Virial error: " << virial << "\n";
            os << "   Mass: " << mass / C::M_solar << " solar masses\n";
        }

        if (density_error < scf_relax_tol && mass_error < scf_relax_tol &&
            force_error < scf_relax_tol && force_change < scf_relax_tol) {
            check_surface(base.Geom(), stars);
            update_gravity(base, grav, finest);
#if __has_include(<problem_scf_check.H>)
            problem_scf_check(base, finest, radius, mass, peak_density,
                              do_rotation ? rotational_period : 0.0_rt, kinetic, potential, virial);
#endif
            Print() << "  Relaxation completed!\n";
            return true;
        }

        if (iter >= scf_max_iterations) {
            std::ostringstream msg;
            msg << "SCF reached castro.scf_max_iterations = " << scf_max_iterations
                << " before meeting castro.scf_relax_tol = " << scf_relax_tol
                << ". Final relative errors: density = " << density_error << ", mass = " << mass_error;
            if (pair) {
                msg << ", acceleration correction = " << force_error << ", change = " << force_change;
            }
            amrex::Abort(msg.str());
        }

        // At the Keplerian separation, d(GM/a^2 - omega^2 a)/da = -3 omega^2.
        if (pair && density_error < 0.25_rt * scf_relax_tol && force_error >= scf_relax_tol &&
            force_change < 0.15_rt * force_error) {
            for (auto& star : stars) {
                star.center *= 1.0_rt + correction / 3.0_rt;
            }
        }
        return false;
    }
} // namespace scf

void Castro::scf_relaxation(std::initializer_list<Real> masses)
{
    AMREX_ASSERT(level == 0);
    if (!do_grav || !gravity || gravity->get_gravity_type() != "PoissonGrav") {
        amrex::Abort("SCF requires castro.do_grav = 1 and gravity.gravity_type = PoissonGrav");
    }

    Vector<scf::Star> stars;
    scf::initialize_stars(*this, masses, stars);

    for (int iter = 1; ; ++iter) {

        // H_i = C_i - Phi_eff + b_i x, at fixed mass and center.
        scf::solve_density(*this, parent->finestLevel(), stars, iter == 1);

        // Laplacian(Phi) = 4 pi G rho.
        scf::solve_poisson(*parent, *gravity, state[State_Type].curTime());

        if (scf::finalize_iteration(*this, *gravity, parent->finestLevel(), stars, iter)) {
            return;
        }
    }
}
#endif
#endif
