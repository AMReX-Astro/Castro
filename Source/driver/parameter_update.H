#ifndef CASTRO_PARAMETER_UPDATE_H
#define CASTRO_PARAMETER_UPDATE_H

#include <AMReX_Gpu.H>

namespace parameter_update {

/// Publish one parameter group between launches from the host control thread.
/// AMReX creates blocking CUDA and HIP streams. The legacy null stream orders
/// this copy after earlier kernels on those streams, even with per-thread
/// default streams enabled. Wait before reusing the host source buffer.
template <typename Device, typename Values>
void publish (Device& device, Values const& host)
{
#if defined(AMREX_USE_CUDA)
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

}
#endif
