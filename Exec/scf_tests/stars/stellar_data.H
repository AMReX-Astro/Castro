#ifndef CASTRO_STELLAR_DATA_H
#define CASTRO_STELLAR_DATA_H

#include <scf.H>

namespace problem {
    extern AMREX_GPU_MANAGED int nstars;
    extern AMREX_GPU_MANAGED amrex::Real mass[scf::max_stars];
    extern AMREX_GPU_MANAGED amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> base_dx;
    extern AMREX_GPU_MANAGED amrex::Real scale[scf::max_stars];
    extern AMREX_GPU_MANAGED scf::Centers initial_centers;
}
#endif
