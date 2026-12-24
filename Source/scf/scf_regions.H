#ifndef CASTRO_SCF_REGIONS_H
#define CASTRO_SCF_REGIONS_H

#include <scf.H>
#include <scf_eos.H>
#include <Rotation.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <fundamental_constants.H>
#include <limits>
#include <algorithm>
#include <sstream>

namespace scf {

    using namespace amrex;

    struct Region {
        Real target_mass{};
        Position center{};
        Real bernoulli{};
        scf_eos_t surface{};
        Real edge{};
    };

    /// Capture just the stellar positions in device kernels.
    inline auto region_centers (const Vector<Region>& regions)
    {
        Centers centers{};
        for (int n = 0; n < regions.size(); ++n) {
            centers[n] = regions[n].center;
        }
        return centers;
    }

    /// Sample the uniform composition of each core and set H = 0 at the ambient density.
    inline void initialize_surfaces (Vector<Region>& regions, const MultiFab& initial_state,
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

    /// Corotation radius for a point mass with the total stellar mass.
    inline Real corotation_radius (const Vector<Region>& regions)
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
    inline int label_regions (const MultiFab& state, Real ambient, iMultiFab& labels)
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
    inline MultiFab initial_moments (Castro& base, Amr& hierarchy, Real ambient)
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
    inline Vector<Region> identify_regions (Castro& base, Amr& hierarchy, Real ambient)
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
    inline Vector<Region> initialize_regions (Castro& base, Amr& hierarchy)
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
    inline Real detached_limit (const Vector<Region>& regions, int region)
    {
        Real limit = std::numeric_limits<Real>::max();
        for (int n = 0; n < regions.size(); ++n) {
            if (n != region) {
                limit = std::min(limit, 0.5_rt * (regions[n].center - regions[region].center).vectorLength());
            }
        }
        return limit;
    }

    /// Bound the density solve by corotation, detachment and the physical domain.
    inline Real radial_limit (const Geometry& geom, const Vector<Region>& regions, int region)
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

    /// Reject a converged model truncated by the integration boundary.
    inline void check_surface (const Geometry& geom, const Vector<Region>& regions)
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

} // namespace scf
#endif
