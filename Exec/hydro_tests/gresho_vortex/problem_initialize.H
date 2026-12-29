// This sets up the Gresho vortex problem as described in
// Miczek, Röpke, and Edelmann (2015), A&A 576, A50, Section 4.
//
// By choosing the reference pressure, p0, we can specify the
// Mach number

#ifndef problem_initialize_H
#define problem_initialize_H

#include <prob_parameters.H>
#include <eos.H>

AMREX_INLINE
void problem_initialize ()
{
    const Geometry& dgeom = DefaultGeometry();

    const Real* problo = dgeom.ProbLo();
    const Real* probhi = dgeom.ProbHi();


    for (int n = 0; n < AMREX_SPACEDIM; ++n) {
        problem::center[n] = 0.5_rt * (problo[n] + probhi[n]);
    }

    // characteristic scales
    problem::x_r = probhi[0] - problo[0];
    problem::q_r = 0.4_rt * M_PI * problem::x_r / problem::t_r;

    // The azimuthal speed peaks at r = 1/5, where it equals q_r.
    // Restoring the pressure scale rho0 q_r^2 in Eq. (13) gives
    // p(1/5) = p0 + rho0 q_r^2 / 2.  Solving for the central pressure
    // at the specified peak Mach number M0 gives the dimensional
    // form of Eq. (14),
    //
    // p0 = rho0 q_r^2 (1 / (gamma M0^2) - 1/2).

    problem::p0 = problem::rho0 * std::pow(problem::q_r, 2.0) *
        (1.0_rt / (eos_rp::eos_gamma * std::pow(problem::M0, 2.0)) - 0.5_rt);

}

#endif
