#ifndef CASTRO_PARAMETER_UPDATE_H
#define CASTRO_PARAMETER_UPDATE_H

#include <AMReX_Gpu.H>
#include <type_traits>

namespace parameter_update {

/// Publish one parameter group between launches from the host control thread.
/// AMReX creates blocking CUDA and HIP streams. The legacy null stream orders
/// this copy after earlier kernels on those streams, even with per-thread
/// default streams enabled. Wait before reusing the host source buffer.
template <typename Device, typename Values>
void publish (Device& device, Values const& host)
{
#ifdef AMREX_USE_CUDA
    AMREX_CUDA_SAFE_CALL(cudaMemcpyToSymbolAsync(device, &host, sizeof(host), 0,
                                                cudaMemcpyHostToDevice, cudaStreamLegacy));
    AMREX_CUDA_SAFE_CALL(cudaStreamSynchronize(cudaStreamLegacy));
#elif defined(AMREX_USE_HIP)
    AMREX_HIP_SAFE_CALL(hipMemcpyToSymbol(device, &host, sizeof(host), 0, hipMemcpyHostToDevice));
#elif defined(AMREX_USE_SYCL)
    amrex::Gpu::synchronize();
    amrex::Gpu::memcpy_from_host_to_device_global_async(device, &host, sizeof(host));
    amrex::Gpu::streamSynchronize();
#else
    amrex::ignore_unused(device, host);
#endif
}

#ifdef AMREX_USE_GPU
namespace detail {
    template <typename T>
    inline AMREX_DEVICE_GLOBAL_VARIABLE(T, device){};
}
#endif

/// One instance per distinct data type. Populate host during setup, then
/// publish once before any kernel reads the data through get().
template <typename T>
struct Storage {
    static_assert(std::is_trivially_copyable_v<T>);
    inline static T host{};

    static void publish ()
    {
#ifdef AMREX_USE_GPU
        parameter_update::publish(detail::device<T>, host);
#endif
    }

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    static T const& get () noexcept
    {
        AMREX_IF_ON_HOST((return host;))
#ifdef AMREX_USE_SYCL
        AMREX_IF_ON_DEVICE((return detail::device<T>.get();))
#else
        AMREX_IF_ON_DEVICE((return detail::device<T>;))
#endif
    }
};

}
#endif
