#ifndef problem_initialize_H
#define problem_initialize_H

#include <AMReX_ParmParse.H>
#include <fundamental_constants.H>
#include <stellar_data.H>
#include <scf_orbit.H>

AMREX_INLINE
void problem_initialize ()
{
    amrex::Vector<amrex::Real> masses;
    amrex::ParmParse("problem").getarr("mass", masses);
    for (auto& mass : masses) {
        mass *= C::M_solar;
    }
    problem::initial_centers = scf::initial_centers(masses, castro::rot_axis == 1 ? 1 : 0);
    problem::nstars = static_cast<int>(masses.size());
    for (int n = 0; n < problem::nstars; ++n) {
        problem::mass[n] = masses[n];
        problem::scale[n] = 1.0_rt;
    }
}
#endif
