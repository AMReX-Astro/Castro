#ifndef MODEL_PARSER_DATA_H
#define MODEL_PARSER_DATA_H

#include <algorithm>
#include <AMReX.H>
#include <AMReX_REAL.H>
#include <AMReX_GpuContainers.H>

#include <network_properties.H>
#include <parameter_update.H>

using namespace amrex;

namespace model
{

    // integer keys for indexing the model_state array

    constexpr int nvars = 4 + NumSpec + NumAux;
    constexpr int idens = 0;
    constexpr int itemp = 1;
    constexpr int ipres = 2;
    constexpr int ivelr = 3;
    constexpr int ispec = 4;
#if NAUX_NET > 0
    constexpr int iaux = 4 + NumSpec;
#else
    constexpr int iaux = -1;
#endif

    inline bool initialized = false;

    struct initial_model_t {
        amrex::Array2D<amrex::Real, 0, NPTS_MODEL-1, 0, nvars-1> state;
        amrex::Array1D<amrex::Real, 0, NPTS_MODEL-1> r;
        int npts;

        // A static work buffer may be reused for more than one profile.
        void reset (int count)
        {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(count >= 0 && count <= NPTS_MODEL,
                                             "Invalid model size. Check MAX_NPTS_MODEL.");
            std::fill(state.begin(), state.end(), 0.0_rt);
            std::fill(r.begin(), r.end(), 0.0_rt);
            npts = count;
        }
    };

    // Tolerance used for getting the total star mass equal to the desired mass.
    // It can be reasonably small, since there will always be a central density
    // value that can give the desired mass on the grid.

    const amrex::Real mass_tol = 1.0e-6_rt;

    // Tolerance used when iterating over a zone to force it into HSE by adjusting
    // the current density (and possibly temperature). Should be very small (~1.e-10).

    const amrex::Real hse_tol = 1.0e-10_rt;

    namespace detail {
        struct Profiles {
            amrex::Array1D<initial_model_t, 0, NUM_MODELS-1> profile;
        };
        using Storage = parameter_update::Storage<Profiles>;
    }

    AMREX_GPU_HOST_DEVICE void profile () = delete;
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    initial_model_t const& profile (int index) noexcept
    {
        return detail::Storage::get().profile(index);
    }

    AMREX_GPU_HOST_DEVICE void npts (int, int) = delete;
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    int npts (int index = 0) noexcept { return profile(index).npts; }

    // Publish only completed profiles. The caller can reuse its work buffer
    // immediately, including when constructing another model.
    void set_profile () = delete;
    inline void set_profile (int index, initial_model_t const& value)
    {
        AMREX_ALWAYS_ASSERT(index >= 0 && index < NUM_MODELS);
        AMREX_ALWAYS_ASSERT(value.npts >= 2 && value.npts <= NPTS_MODEL);
        detail::Storage::host.profile(index) = value;
        detail::Storage::publish();
        initialized = true;
    }
}
#endif
