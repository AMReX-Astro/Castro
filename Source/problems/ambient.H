#ifndef ambient_H
#define ambient_H

#include <parameter_update.H>
#include <state_indices.H>

namespace ambient {
    using State = amrex::GpuArray<amrex::Real, NUM_STATE>;

    namespace detail {
        // Use a distinct type even if another array has the same size.
        struct Values {
            State ambient_state;
        };
        using Storage = parameter_update::Storage<Values>;
    }

    AMREX_GPU_HOST_DEVICE void ambient_state (int) = delete;
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    State const& ambient_state () noexcept
    {
        return detail::Storage::get().ambient_state;
    }

    void set_ambient_state () = delete;
    inline void set_ambient_state (State const& state)
    {
        detail::Storage::host.ambient_state = state;
        detail::Storage::publish();
    }
}

#endif
