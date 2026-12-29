#ifndef problem_initialize_H
#define problem_initialize_H

#include <Castro.H>
#include <prob_parameters.H>
#include <eos.H>

AMREX_INLINE
void problem_initialize ()
{
    const Geometry& dgeom = DefaultGeometry();

    const int coord_type = dgeom.Coord();
    const Real* problo = dgeom.ProbLo();
    const Real* probhi = dgeom.ProbHi();

    eos_t eos_state;

    // Given the inputs of small_dens and small_temp, figure out small_pres.

    if (Castro::cp.small_dens > 0.0_rt && Castro::cp.small_temp > 0.0_rt) {
        eos_state.rho = Castro::cp.small_dens;
        eos_state.T   = Castro::cp.small_temp;
        for (int n = 0; n < NumSpec; n++) {
            eos_state.xn[n]  = 1.0_rt / static_cast<Real>(NumSpec);
        }

        eos(eos_input_rt, eos_state);

        Castro::cp.small_pres = eos_state.p;
        Castro::cp.small_ener = eos_state.e;
    }
}
#endif
