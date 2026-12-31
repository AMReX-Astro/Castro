#ifndef problem_initialize_H
#define problem_initialize_H

#include <prob_parameters.H>
#include <eos.H>

AMREX_INLINE
void problem_initialize ()
{
    const Geometry& dgeom = DefaultGeometry();

    const int coord_type = dgeom.Coord();
    const Real* problo = dgeom.ProbLo();
    const Real* probhi = dgeom.ProbHi();

    problem::set_split(0, problem::frac() * (problo[0] + probhi[0]));
#if AMREX_SPACEDIM >= 2
    problem::set_split(1, problem::frac() * (problo[1] + probhi[1]));
#else
    problem::set_split(1, 0.0);
#endif
#if AMREX_SPACEDIM == 3
    problem::set_split(2, problem::frac() * (problo[2] + probhi[2]));
#else
    problem::set_split(2, 0.0);
#endif

    // compute the internal energy (erg/cc)
    Real xn[NumSpec] = {0.0};
    xn[0] = 1.0_rt;

    eos_t eos_state;

    eos_state.rho = problem::rho();
    eos_state.p = problem::p();
    eos_state.T = 100000.0_rt;  // initial guess
    for (int n = 0; n < NumSpec; n++) {
        eos_state.xn[n] = xn[n];
    }

#ifdef AUX_THERMO
    set_aux_comp_from_X(eos_state);
#endif
    eos(eos_input_rp, eos_state);

    problem::set_rhoe(problem::rho() * eos_state.e);
    problem::set_T(eos_state.T);
}
#endif
