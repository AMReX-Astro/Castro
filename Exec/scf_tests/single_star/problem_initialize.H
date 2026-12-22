#ifndef problem_initialize_H
#define problem_initialize_H

#include <prob_parameters.H>

AMREX_INLINE
void problem_initialize ()
{
    if (!(castro::scf_mass > 0.0_rt)) {
        amrex::Abort("single_star requires a positive castro.scf_mass in solar masses");
    }
}
#endif
