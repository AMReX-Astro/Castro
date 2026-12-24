#include <algorithm>
#include <limits>
#include <numbers>
#include <sstream>
#include <tuple>
#include <utility>

#include <AMReX_GpuPrint.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_MultiFabUtil.H>

#include <Castro.H>
#include <fundamental_constants.H>
#include <Gravity.H>
#include <Rotation.H>
#include <scf.H>

using namespace amrex;

#ifdef GRAVITY
#ifdef ROTATION

#if __has_include(<problem_post_scf.H>)
#include <problem_post_scf.H>
#endif

namespace scf {

    struct scf_eos_t : eos_t {
        Real g{};
        bool converged{};
    };

    using LevelData = Vector<MultiFab>;

    struct Region {
        Real target_mass{};
        Position center{};
        Real bernoulli{};
        Position acceleration{};
        Position previous_residual{};
        scf_eos_t surface{};

        // Integrals and extrema for the current Bernoulli iterate.
        Real mass{};
        RealVectND<2> moment{};
        Real dM_dC{};
        RealVectND<2> dM_db{};
        GpuArray<Real, 3> dQ_db{}; // Symmetric planar response (xx, xy, yy).
        Real norm{};
        Real peak{};
        Real volume{};
        Real edge{};
    };

    /// Capture just the stellar positions in device kernels.
    auto region_centers (const Vector<Region>& regions)
    {
        Centers centers{};
        for (int n = 0; n < regions.size(); ++n) {
            centers[n] = regions[n].center;
        }
        return centers;
    }

    /// Sample the uniform composition of each core and set H = 0 at the ambient density.
    void initialize_surfaces (Vector<Region>& regions, const MultiFab& initial_state,
                              const Geometry& geom, Real rho_surface, bool use_gibbs)
    {
        Real temperature = 0.0_rt;
        for (int n = 0; n < regions.size(); ++n) {
            auto& region = regions[n];
            GpuArray<Real, 3> pos{};
            for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                pos[d] = problem::center[d] + region.center[d];
            }
            const auto cell = geom.CellIndex(pos.data());
            if (!geom.Domain().contains(cell)) {
                amrex::Abort("SCF region " + std::to_string(n+1) +
                             " has its center outside the domain. Enlarge the domain.");
            }
            const Box core(cell, cell);
            const Real rho = initial_state.max(core, URHO);
            if (!(rho > rho_surface)) {
                amrex::Abort("SCF could not resolve the core of region " + std::to_string(n+1) +
                             " on level 0. Check the initial position and base grid resolution.");
            }
            if (n == 0) {
                temperature = initial_state.max(core, UTEMP);
            }
            auto& surface = region.surface;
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

    /// Store the negative effective potential inside the region's cutoff.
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

    /// Evaluate the density, mass, first moment and their derivatives at fixed potential.
    void evaluate_trial (Castro& base, const LevelData& rho_old, const LevelData& neg_phi_eff,
                         Vector<Region>& regions, int region)
    {
        auto& component = regions[region];
        const auto centers = region_centers(regions);
        const int count = static_cast<int>(regions.size());
        const int axis_x = count > 1 ? rot_axis % 3 : 0;
        const int axis_y = count > 1 ? (rot_axis + 1) % 3 : 1;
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
        const auto accel = component.acceleration;

        // Accumulate over uncovered cells from all levels for this iterate only.
        component.mass = 0.0_rt;
        component.moment = {};
        component.dM_dC = 0.0_rt;
        component.dM_db = {};
        component.dQ_db = {};
        component.norm = 0.0_rt;
        component.peak = 0.0_rt;
        component.volume = 0.0_rt;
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
                            AMREX_DEVICE_PRINTF("SCF region %d, level %d, cell (%d,%d,%d): T = %g, H = %g, rho = %g\n",
                                                region+1, lev, i, j, k, temperature, H, eos_state.rho);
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

                    return {norm, dm, dmdc, rho, dv, extent, x*dm, y*dm, x*dmdc, y*dmdc,
                            x*x*dmdc, x*y*dmdc, y*y*dmdc};
                });

            }

            ReduceTuple hv = reduce_data.value();
            component.norm = amrex::max(component.norm, amrex::get<0>(hv));
            component.mass += amrex::get<1>(hv);
            component.dM_dC += amrex::get<2>(hv);
            component.peak = amrex::max(component.peak, amrex::get<3>(hv));
            component.volume += amrex::get<4>(hv);
            component.edge = amrex::max(component.edge, amrex::get<5>(hv));
            component.moment[0] += amrex::get<6>(hv);
            component.moment[1] += amrex::get<7>(hv);
            component.dM_db[0] += amrex::get<8>(hv);
            component.dM_db[1] += amrex::get<9>(hv);
            component.dQ_db[0] += amrex::get<10>(hv);
            component.dQ_db[1] += amrex::get<11>(hv);
            component.dQ_db[2] += amrex::get<12>(hv);
        }

        ParallelDescriptor::ReduceRealSum(component.mass);
        ParallelDescriptor::ReduceRealSum(component.dM_dC);
        if (count > 1) {
            ParallelDescriptor::ReduceRealSum(component.moment.dataPtr(), 2);
            ParallelDescriptor::ReduceRealSum(component.dM_db.dataPtr(), 2);
            ParallelDescriptor::ReduceRealSum(component.dQ_db.data(), 3);
        }
    }

    /// Solve for the mass and both planar first moments. Eliminate dC first,
    /// using dQ/dC = dM/db to obtain the symmetric response at fixed mass.
    void newton_step (Region& region, Real potential_depth, bool constrain_center)
    {
        Real dC = (region.target_mass - region.mass) / region.dM_dC;
        if (constrain_center) {
            const auto& m = region.dM_db;
            const auto rhs = -(region.moment + m * dC);
            const Real xx = region.dQ_db[0] - m[0] * m[0] / region.dM_dC;
            const Real xy = region.dQ_db[1] - m[0] * m[1] / region.dM_dC;
            const Real yy = region.dQ_db[2] - m[1] * m[1] / region.dM_dC;
            const Real det = xx * yy - xy * xy;
            if (!(xx > 0.0_rt && det > 0.0_rt)) {
                amrex::Abort("SCF cannot resolve the stellar moments in the orbital plane. Check the grid resolution.");
            }
            const RealVectND<2> db((yy * rhs[0] - xy * rhs[1]) / det,
                                   (xx * rhs[1] - xy * rhs[0]) / det);
            region.acceleration[rot_axis % 3] += db[0];
            region.acceleration[(rot_axis + 1) % 3] += db[1];
            dC -= m.dotProduct(db) / region.dM_dC;
        }
        const Real bound = 0.5_rt * (potential_depth + region.bernoulli);
        region.bernoulli += std::clamp(dC, -bound, bound);
    }

    /// Solve the stellar constraints while the gravitational potential stays fixed.
    void solve_bernoulli (Castro& base, const LevelData& rho_old, const LevelData& neg_phi_eff,
                          Vector<Region>& regions, int region,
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
            evaluate_trial(base, rho_old, neg_phi_eff, regions, region);
            if (std::abs(component.mass / component.target_mass - 1.0_rt) < 0.1_rt * scf_relax_tol &&
                (!multiple || component.moment.vectorLength() < 1.e-5_rt * scf_relax_tol * moment_scale)) {
                ParallelDescriptor::ReduceRealMax(component.peak);
                ParallelDescriptor::ReduceRealMax(component.norm);
                ParallelDescriptor::ReduceRealSum(component.volume);
                ParallelDescriptor::ReduceRealMax(component.edge);
                return;
            }
            if (iter >= 30 || !(component.dM_dC > 0.0_rt)) {
                std::ostringstream msg;
                msg << "SCF region " << region+1 << ", Bernoulli iteration " << iter
                    << ": mass = " << component.mass / C::M_solar << ", target = "
                    << component.target_mass / C::M_solar << " solar masses";
                if (multiple) {
                    msg << ", relative first moment = " << component.moment.vectorLength() / moment_scale;
                }
                msg << (component.dM_dC > 0.0_rt ? ". Stellar constraints did not converge."
                                             : ". No positive mass response. Check the resolved stellar core.");
                amrex::Abort(msg.str());
            }
            newton_step(component, potential_depth, multiple);
        }
    }

    /// Integrate the updated state on uncovered cells after the gravity solve.
    auto integrals (Castro& base, int new_finest, Vector<Region>& regions)
    {
        const auto centers = region_centers(regions);
        const int count = static_cast<int>(regions.size());
        Real kin_eng = 0.0;
        Real pot_eng = 0.0;
        Real pressure_integral = 0.0;
        for (int index = 0; index < count; ++index) {
            auto& region = regions[index];
            region.mass = 0.0_rt;
            const Real rho_surface = region.surface.rho;
            const Real surface_pressure = region.surface.p;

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
                region.mass += amrex::get<0>(hv);
                kin_eng += amrex::get<1>(hv);
                pot_eng += amrex::get<2>(hv);
                pressure_integral += amrex::get<3>(hv);
            }
            ParallelDescriptor::ReduceRealSum(region.mass);
        }

        ParallelDescriptor::ReduceRealSum(kin_eng);
        ParallelDescriptor::ReduceRealSum(pot_eng);
        ParallelDescriptor::ReduceRealSum(pressure_integral);
        return std::tuple{kin_eng, pot_eng, pressure_integral};
    }

    /// Corotation radius for a point mass with the total stellar mass.
    Real corotation_radius (const Vector<Region>& regions)
    {
        if (!do_rotation) {
            return std::numeric_limits<Real>::max();
        }
        Real mass = 0.0_rt;
        for (const auto& region : regions) {
            mass += region.target_mass;
        }
        return std::cbrt(C::Gconst * mass / amrex::Math::powi<2>(get_omega()));
    }

    /// Label the face-connected material on the averaged-down base grid.
    /// Ambient cells are zero, unclaimed cells are positive, labels are negative.
    int label_regions (const MultiFab& state, Real ambient, iMultiFab& labels)
    {
        // Averaging identical ambient values can leave a few ulps of excess density.
        const Real cutoff = ambient * (1.0_rt + 64.0_rt * std::numeric_limits<Real>::epsilon());
        labels.setVal(0);
        for (MFIter mfi(labels, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto rho = state.const_array(mfi);
            const auto id = labels.array(mfi);
            amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                id(i,j,k) = rho(i,j,k,URHO) > cutoff ? 1 : 0;
            });
        }

        int count = 0;
        while (labels.max(0) > 0) {
            if (++count > max_stars) {
                amrex::Abort("SCF found more disconnected regions than SCF_MAX_STARS");
            }
            const IntVect seed = labels.maxIndex(0);
            labels.setVal(-count, Box(seed, seed), 0);

            // Opposite colors share faces. Each sweep reads only the other
            // color, including neighbors across box and MPI rank boundaries.
            Long sum = labels.sum(0);
            Long previous;
            do {
                previous = sum;
                for (int color = 0; color < 2; ++color) {
                    labels.FillBoundary();
                    for (MFIter mfi(labels, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                        const auto id = labels.array(mfi);
                        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                            if (((i+j+k) & 1) == color && id(i,j,k) == 1) {
                                const IntVect cell(AMREX_D_DECL(i,j,k));
                                for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                                    const auto step = IntVect::TheDimensionVector(d);
                                    if (id(cell-step) == -count || id(cell+step) == -count) {
                                        id(cell) = -count;
                                        break;
                                    }
                                }
                            }
                        });
                    }
                }
                // Each claimed cell strictly decreases the sum of labels.
                sum = labels.sum(0);
            } while (sum != previous);
        }
        if (count == 0) {
            amrex::Abort("SCF found no material above the ambient density");
        }
        return count;
    }

    /// Average the first moments down separately. Multiplying the base density
    /// by the coarse cell position would lose the subcell mass distribution.
    MultiFab initial_moments (Castro& base, Amr& hierarchy, Real ambient)
    {
        MultiFab fine;
        for (int lev = hierarchy.finestLevel(); lev >= 0; --lev) {
            auto& level_data = base.getLevel(lev);
            const auto& state = level_data.get_new_data(State_Type);
            const auto gd = level_data.Geom().data();
            MultiFab moments(state.boxArray(), state.DistributionMap(), 3, 0);
            for (MFIter mfi(state, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const auto rho = state.const_array(mfi);
                const auto q = moments.array(mfi);
                amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    const auto r = relative_position(i, j, k, gd);
                    for (int d = 0; d < 3; ++d) {
                        q(i,j,k,d) = (rho(i,j,k,URHO) - ambient) * r[d];
                    }
                });
            }
            if (lev < hierarchy.finestLevel()) {
                amrex::average_down(fine, moments, hierarchy.Geom(lev+1), hierarchy.Geom(lev),
                                    0, 3, hierarchy.refRatio(lev));
            }
            fine = std::move(moments);
        }
        return fine;
    }

    /// Measure each component once. Its mass is conserved throughout relaxation.
    Vector<Region> identify_regions (Castro& base, Amr& hierarchy, Real ambient)
    {
        const auto& state = base.get_new_data(State_Type);
        const auto gd = base.Geom().data();
        iMultiFab labels(state.boxArray(), state.DistributionMap(), 1, 1);
        const int count = label_regions(state, ambient, labels);
        if (count > 1 && (AMREX_SPACEDIM != 3 || gd.Coord() != 0 || !do_rotation || !(get_omega() > 0.0_rt))) {
            amrex::Abort("Multiple SCF regions require a rotating 3D Cartesian model");
        }
        const auto moments = initial_moments(base, hierarchy, ambient);
        Vector<Region> regions(count);
        Position barycenter{};
        Real total = 0.0_rt;
        for (int n = 0; n < count; ++n) {
            ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum> sums;
            ReduceData<Real, Real, Real, Real> data(sums);
            using Tuple = typename decltype(data)::Type;
            for (MFIter mfi(state, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const auto rho = state.const_array(mfi);
                const auto id = labels.const_array(mfi);
                const auto q = moments.const_array(mfi);
                sums.eval(mfi.tilebox(), data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> Tuple {
                    if (id(i,j,k) != -(n+1)) {
                        return {0.0_rt, 0.0_rt, 0.0_rt, 0.0_rt};
                    }
                    const Real dv = geometry_util::volume(i, j, k, gd);
                    return {dv * (rho(i,j,k,URHO) - ambient), dv * q(i,j,k,0), dv * q(i,j,k,1), dv * q(i,j,k,2)};
                });
            }
            const auto result = data.value();
            Real integrals[] = {amrex::get<0>(result), amrex::get<1>(result), amrex::get<2>(result), amrex::get<3>(result)};
            ParallelDescriptor::ReduceRealSum(integrals, 4);
            auto& region = regions[n];
            region.target_mass = integrals[0];
            if (!(region.target_mass > 0.0_rt) || !std::isfinite(region.target_mass)) {
                amrex::Abort("SCF requires a finite positive mass in every region");
            }
            const Position moment(integrals[1], integrals[2], integrals[3]);
            region.center = moment / region.target_mass;
            total += region.target_mass;
            barycenter += moment;
        }

        barycenter /= total;
        for (auto& region : regions) {
            region.center -= barycenter;
            if (count > 1) {
                region.center[rot_axis-1] = 0.0_rt;
                if (!(region.center.vectorLength() > 0.0_rt)) {
                    amrex::Abort("SCF requires nonzero orbital radii for multiple regions");
                }
            }
        }
        return regions;
    }

    /// Sample the isotherm once, before any regrids.
    Vector<Region> initialize_regions (Castro& base, Amr& hierarchy)
    {
        const auto& initial_state = base.get_new_data(State_Type);
        const auto& geom = base.Geom();
        if (do_rotation && !rotation_include_centrifugal) {
            amrex::Abort("Rotating SCF requires the centrifugal potential");
        }
        if (geom.IsSPHERICAL() || (do_rotation && (rot_axis < 1 || rot_axis > AMREX_SPACEDIM))) {
            amrex::Abort("SCF requires a Cartesian or RZ region with a consistent rotation axis");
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

        auto regions = identify_regions(base, hierarchy, rho_surface);
        if (regions.size() > 1) {
            for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                if (problem::center[d] != 0.5_rt * (geom.ProbLo(d) + geom.ProbHi(d))) {
                    amrex::Abort("SCF requires a domain centered on the barycenter");
                }
            }
        }
        // Keep the same isotherm even if regridding recomputes UTEMP from energy.
        initialize_surfaces(regions, initial_state, geom, rho_surface, use_gibbs);
        return regions;
    }

    /// Detached regions must fit within half the distance to their nearest neighbor.
    Real detached_limit (const Vector<Region>& regions, int region)
    {
        Real limit = std::numeric_limits<Real>::max();
        for (int n = 0; n < regions.size(); ++n) {
            if (n != region) {
                limit = std::min(limit, 0.5_rt * (regions[n].center - regions[region].center).vectorLength());
            }
        }
        return limit;
    }

    Real radial_limit (const Geometry& geom, const Vector<Region>& regions, int region)
    {
        Real limit = std::min(corotation_radius(regions), detached_limit(regions, region));
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            const Real x = problem::center[d] + regions[region].center[d];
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

    /// Solve H = C - Phi_eff + b dot x at fixed gravity, subject to M = M_target and Q = 0.
    void solve_density (Castro& base, int finest_level, Vector<Region>& regions, bool first_iteration)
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

        for (int region = 0; region < regions.size(); ++region) {
            const Real cutoff = radial_limit(base.Geom(), regions, region);
            const Real depth = effective_potential(base, rho_old, neg_phi_eff,
                                                   regions[region].center, cutoff);
            solve_bernoulli(base, rho_old, neg_phi_eff, regions, region,
                            depth, first_iteration);
        }

        for (int lev = finest_level-1; lev >= 0; --lev) {
            base.getLevel(lev).avgDown();
        }
    }

    /// Reject a converged model truncated by the integration boundary.
    void check_surface (const Geometry& geom, const Vector<Region>& regions)
    {
        for (int n = 0; n < regions.size(); ++n) {
            const Real cutoff = radial_limit(geom, regions, n);
            if (regions[n].edge >= cutoff) {
                std::ostringstream msg;
                msg << "SCF region " << n+1 << " reaches its cutoff at " << cutoff << " cm. ";
                if (cutoff == detached_limit(regions, n)) {
                    msg << "Detached regions must fit inside half the separation. Try a longer orbital period.";
                } else if (cutoff == corotation_radius(regions)) {
                    msg << "The region reaches corotation. Try a longer rotation period.";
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

    /// Only differences in the artificial accelerations affect the relative orbit.
    /// The physical residual has the opposite sign from the centering term.
    auto orbital_residual (Vector<Region>& regions, Centers& residual)
    {
        Real error = 0.0_rt;
        Real change = 0.0_rt;
        if (regions.size() > 1) {
            Position mean{};
            Real total = 0.0_rt;
            for (const auto& region : regions) {
                mean += region.acceleration * region.target_mass;
                total += region.target_mass;
            }
            mean /= total;
            for (int i = 0; i < regions.size(); ++i) {
                auto& region = regions[i];
                const Real scale = amrex::Math::powi<2>(get_omega()) * region.center.vectorLength();
                residual[i] = mean - region.acceleration;
                error = std::max(error, residual[i].vectorLength() / scale);
                change = std::max(change, (residual[i] - region.previous_residual).vectorLength() / scale);
                region.previous_residual = residual[i];
            }
        }
        return std::pair{error, change};
    }

    /// Check equilibrium before moving the stellar centers.
    bool finalize_iteration (Castro& base, Gravity& grav, int finest, Vector<Region>& regions, int iter)
    {
        const auto [kinetic, potential, pressure] = integrals(base, finest, regions);
        const Real virial = std::abs(2.0_rt * kinetic + potential + 3.0_rt * pressure) / std::abs(potential);
        const bool multiple = regions.size() > 1;
        Real mass = 0.0_rt;
        Real mass_error = 0.0_rt;
        Real density_error = 0.0_rt;
        Real peak_density = 0.0_rt;
        Real stellar_volume = 0.0_rt;
        for (const auto& component : regions) {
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
            : -C::Gconst * regions[0].target_mass / regions[0].bernoulli;

        Centers residual{};
        const auto [force_error, force_change] = orbital_residual(regions, residual);

        {
            amrex::Print os;
            os << "\n\n";
            os << "   Relaxation iterations completed: " << iter << "\n";
            os << "   Maximum density change / peak density: " << density_error << "\n";
            os << "   Relative mass error: " << mass_error << "\n";
            if (multiple) {
                if (regions.size() == 2) {
                    os << "   Separation (cm): " << (regions[1].center - regions[0].center).vectorLength() << "\n";
                }
                os << "   Component masses (solar masses):";
                for (const auto& region : regions) {
                    os << " " << region.mass / C::M_solar;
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
            check_surface(base.Geom(), regions);
            update_gravity(base, grav, finest);
#if __has_include(<problem_post_scf.H>)
            problem_post_scf(base, finest, region_centers(regions), static_cast<int>(regions.size()),
                              radius, mass, peak_density,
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
} // namespace scf

void Castro::scf_relaxation()
{
    AMREX_ASSERT(level == 0);
    if (!do_grav || !gravity || gravity->get_gravity_type() != "PoissonGrav") {
        amrex::Abort("SCF requires castro.do_grav = 1 and gravity.gravity_type = PoissonGrav");
    }

    do_hscf_solve();
}

void Castro::do_hscf_solve()
{
    auto regions = scf::initialize_regions(*this, *parent);
    for (int iter = 1; ; ++iter) {

        // H_i = C_i - Phi_eff + b_i dot (r - r_i), at fixed mass and center.
        scf::solve_density(*this, parent->finestLevel(), regions, iter == 1);

        // Laplacian(Phi) = 4 pi G rho.
        scf::solve_poisson(*parent, *gravity, state[State_Type].curTime());

        if (scf::finalize_iteration(*this, *gravity, parent->finestLevel(), regions, iter)) {
            return;
        }
    }
}
#endif
#endif
