#ifndef INITIALIZE_STATE_DATA_H
#define INITIALIZE_STATE_DATA_H

#include <params_type.H>
#include <problem_initialize_state_data.H>

/// Pass the launch-time snapshot when the problem hook accepts it as its first argument.
template <typename... Args>
AMREX_GPU_DEVICE AMREX_INLINE
void call_problem_initialize_state_data(castro_values const& cp, Args const&... args)
{
    if constexpr (requires { problem_initialize_state_data(cp, args...); }) {
        problem_initialize_state_data(cp, args...);
    } else {
        problem_initialize_state_data(args...);
    }
}

#endif
