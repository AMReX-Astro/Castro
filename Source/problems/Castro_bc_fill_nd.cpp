
#include <AMReX_BLFort.H>
#include <Castro.H>
#include <Castro_bc_fill_nd.H>
#include <Castro_generic_fill.H>
#include <problem_bc_fill.H>
#ifdef HYBRID_MOMENTUM
#include <hybrid.H>
#endif

/// Pass the launch-time snapshot when the problem hook accepts it as its first argument.
template <typename... Args>
AMREX_GPU_DEVICE AMREX_INLINE
void call_problem_bc_fill(castro_values const& cp, Args const&... args)
{
    if constexpr (requires { problem_bc_fill(cp, args...); }) {
        problem_bc_fill(cp, args...);
    } else {
        problem_bc_fill(args...);
    }
}


using namespace amrex;

void ca_statefill(Box const& bx, FArrayBox& data,
                  const int dcomp, const int numcomp,
                  Geometry const& geom, const Real time,
                  const Vector<BCRec>& bcr, const int bcomp,
                  const int scomp)
{
    // Here dcomp is the component in the destination array that we
    // are filling and bcr is a vector of length ncomp which are the
    // BC values corresponding to components dcomp to dcomp + ncomp -
    // 1

    // First, fill all the BC data using the default routines.
    // We replace inflow with outflow in the generic fill to ensure that
    // valid data is always present.

    Vector<BCRec> bcr_noinflow{bcr};
    for (auto & bc : bcr_noinflow) {
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            if (bc.lo(dir) == amrex::BCType::ext_dir) {
                bc.setLo(dir, amrex::BCType::foextrap);
            }
            if (bc.hi(dir) == amrex::BCType::ext_dir) {
                bc.setHi(dir, amrex::BCType::foextrap);
            }
        }
    }

    GpuBndryFuncFab<CastroGenericFill> gpu_bndry_func(CastroGenericFill{});
    gpu_bndry_func(bx, data, dcomp, numcomp, geom, time, bcr_noinflow, bcomp, scomp);

    // At this point, if we filling anything other than the full state (numcomp == NUM_STATE),
    // we assume that we are doing a derive or some other routine which is not actually setting
    // boundary conditions on the state data. So we immediately return. This means that the derive
    // data may not be exactly what the user wants at the physical boundary, but the impact of that
    // is usually negligible.

    if (numcomp != NUM_STATE) {
        return;
    }

    // Fill ambient BCs.

    const auto state = data.array(dcomp);
    ambient_fill(bx, state, geom, bcr);

    // Now we consider external BCs (HSE).  Note, if we are at a
    // corner where two (or three) faces want to do HSE, we may run
    // into a situation that the data is not valid in the corner where
    // we start the integration.  We'll abort, for now, if we run into
    // this case.
    //
    // The future fix is to first call ext_fill on the ghost cells
    // that are not corners and then call it a second time on just the
    // corners.

#if AMREX_SPACEDIM == 2
    if ((bcr[URHO].lo(0) == amrex::BCType::ext_dir && bcr[URHO].lo(1) == amrex::BCType::ext_dir) ||
        (bcr[URHO].lo(0) == amrex::BCType::ext_dir && bcr[URHO].hi(1) == amrex::BCType::ext_dir) ||
        (bcr[URHO].hi(0) == amrex::BCType::ext_dir && bcr[URHO].lo(1) == amrex::BCType::ext_dir) ||
        (bcr[URHO].hi(0) == amrex::BCType::ext_dir && bcr[URHO].hi(1) == amrex::BCType::ext_dir)) {
        amrex::Error("Error: external boundaries meeting at a corner not supported");
    }
#endif

#if AMREX_SPACEDIM == 3
    if ((bcr[URHO].lo(0) == amrex::BCType::ext_dir &&           // xl, yl, zl corner
         (bcr[URHO].lo(1) == amrex::BCType::ext_dir || bcr[URHO].lo(2) == amrex::BCType::ext_dir)) ||
        (bcr[URHO].lo(1) == amrex::BCType::ext_dir && bcr[URHO].lo(2) == amrex::BCType::ext_dir) ||
        (bcr[URHO].lo(0) == amrex::BCType::ext_dir &&           // xl, yr, zl corner
         (bcr[URHO].hi(1) == amrex::BCType::ext_dir || bcr[URHO].lo(2) == amrex::BCType::ext_dir)) ||
        (bcr[URHO].hi(1) == amrex::BCType::ext_dir && bcr[URHO].lo(2) == amrex::BCType::ext_dir) ||
        (bcr[URHO].lo(0) == amrex::BCType::ext_dir &&           // xl, yl, zr corner
         (bcr[URHO].lo(1) == amrex::BCType::ext_dir || bcr[URHO].hi(2) == amrex::BCType::ext_dir)) ||
        (bcr[URHO].lo(1) == amrex::BCType::ext_dir && bcr[URHO].hi(2) == amrex::BCType::ext_dir) ||
        (bcr[URHO].lo(0) == amrex::BCType::ext_dir &&           // xl, yr, zr corner
         (bcr[URHO].hi(1) == amrex::BCType::ext_dir || bcr[URHO].hi(2) == amrex::BCType::ext_dir)) ||
        (bcr[URHO].hi(1) == amrex::BCType::ext_dir && bcr[URHO].hi(2) == amrex::BCType::ext_dir) ||
        (bcr[URHO].hi(0) == amrex::BCType::ext_dir &&           // xr, yl, zl corner
         (bcr[URHO].lo(1) == amrex::BCType::ext_dir || bcr[URHO].lo(2) == amrex::BCType::ext_dir)) ||
        (bcr[URHO].lo(1) == amrex::BCType::ext_dir && bcr[URHO].lo(2) == amrex::BCType::ext_dir) ||
        (bcr[URHO].hi(0) == amrex::BCType::ext_dir &&           // xr, yr, zl corner
         (bcr[URHO].hi(1) == amrex::BCType::ext_dir || bcr[URHO].lo(2) == amrex::BCType::ext_dir)) ||
        (bcr[URHO].hi(1) == amrex::BCType::ext_dir && bcr[URHO].lo(2) == amrex::BCType::ext_dir) ||
        (bcr[URHO].hi(0) == amrex::BCType::ext_dir &&           // xr, yl, zr corner
         (bcr[URHO].lo(1) == amrex::BCType::ext_dir || bcr[URHO].hi(2) == amrex::BCType::ext_dir)) ||
        (bcr[URHO].lo(1) == amrex::BCType::ext_dir && bcr[URHO].hi(2) == amrex::BCType::ext_dir) ||
        (bcr[URHO].hi(0) == amrex::BCType::ext_dir &&           // xr, yr, zr corner
         (bcr[URHO].hi(1) == amrex::BCType::ext_dir || bcr[URHO].hi(2) == amrex::BCType::ext_dir)) ||
        (bcr[URHO].hi(1) == amrex::BCType::ext_dir && bcr[URHO].hi(2) == amrex::BCType::ext_dir)) {
        amrex::Error("Error: external boundaries meeting at a corner not supported");
    }
#endif

#ifdef GRAVITY
    hse_fill(bx, state, geom, bcr, time);
#endif

    // Finally, override with problem-specific boundary conditions.

    // Copy BCs to an Array1D so they can be passed by value to the ParallelFor.

    Array1D<BCRec, 0, NUM_STATE - 1> bcs;
    for (int n = 0; n < numcomp; ++n) {
        bcs(n) = bcr[n];
    }

    const auto geomdata = geom.data();

#ifdef HYBRID_MOMENTUM
    // Ignore periodic directions when testing whether a cell is outside
    // the domain. For example, if x is periodic and y is reflecting,
    // recompute hybrid momenta in the y ghost cells, including the
    // x-y corners, but leave the x-only ghost cells unchanged.
    Box domain = geom.Domain();
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        if (geom.isPeriodic(dir)) {
            domain.setRange(dir, bx.smallEnd(dir), bx.length(dir));
        }
    }
#endif

    amrex::ParallelFor(bx,
    [=, cp = Castro::cp.values()] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        call_problem_bc_fill(cp, i, j, k, state, time, bcs, geomdata);

#ifdef HYBRID_MOMENTUM
        // The radial direction and moment arm depend on the ghost cell's
        // position. Project the Cartesian momenta after all BC overrides.
        if (!domain.contains(IntVect(i, j, k))) {
            set_hybrid_momentum(i, j, k, state, geomdata);
        }
#endif
    });
}

