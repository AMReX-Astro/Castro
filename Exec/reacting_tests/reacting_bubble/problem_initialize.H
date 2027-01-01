#ifndef problem_initialize_H
#define problem_initialize_H

#include <prob_parameters.H>
#include <eos.H>
#include <model_parser.H>
#include <ambient.H>

AMREX_INLINE
void problem_initialize ()
{

    // Read initial model

    read_model_file(problem::model_name());

    // set the ambient state for the upper boundary condition

    auto ambient_state = ambient::ambient_state();
    ambient_state[URHO] = model::profile(0).state(model::npts()-1, model::idens);
    ambient_state[UTEMP] = model::profile(0).state(model::npts()-1, model::itemp);
    for (int n = 0; n < NumSpec; n++) {
        ambient_state[UFS+n] = ambient_state[URHO] * model::profile(0).state(model::npts()-1, model::ispec+n);
    }

    ambient_state[UMX] = 0.0_rt;
    ambient_state[UMY] = 0.0_rt;
    ambient_state[UMZ] = 0.0_rt;

    // make the ambient state thermodynamically consistent

    eos_t eos_state;
    eos_state.rho = ambient_state[URHO];
    eos_state.T = ambient_state[UTEMP];
    for (int n = 0; n < NumSpec; n++) {
        eos_state.xn[n] = ambient_state[UFS+n] / eos_state.rho;
    }

    eos(eos_input_rt, eos_state);

    ambient_state[UEINT] = eos_state.rho * eos_state.e;
    ambient_state[UEDEN] = eos_state.rho * eos_state.e;
    ambient::set_ambient_state(ambient_state);

}

#endif
