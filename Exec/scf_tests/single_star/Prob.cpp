#include <Castro.H>
#include <fundamental_constants.H>
#include <prob_parameters.H>

void Castro::problem_post_init()
{
#if defined(GRAVITY) && defined(ROTATION)
    if (castro::do_scf_initial_model) {
        scf_relaxation({problem::mass * C::M_solar});
    }
#endif
}
