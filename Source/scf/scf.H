#ifndef CASTRO_SCF_H
#define CASTRO_SCF_H

#include <AMReX_RealVect.H>
#include <AMReX_Vector.H>

namespace scf {
    // Capacity of the device capture and the fixed-size AMReX orbital solve.
    constexpr int max_stars = SCF_MAX_STARS;
    static_assert(max_stars > 0);
    using Position = amrex::RealVectND<3>;
    using Centers = amrex::GpuArray<Position, max_stars>;

    /// Break ties in favor of the first star so each cell is counted exactly once.
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    int nearest_star (const Position& r, const Centers& centers, int count)
    {
        int nearest = 0;
        amrex::Real distance2 = (r - centers[0]).radSquared();
        for (int n = 1; n < count; ++n) {
            const amrex::Real d2 = (r - centers[n]).radSquared();
            if (d2 < distance2) {
                nearest = n;
                distance2 = d2;
            }
        }
        return nearest;
    }
}
#endif
