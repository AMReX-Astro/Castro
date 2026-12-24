#ifndef CASTRO_SCF_EOS_H
#define CASTRO_SCF_EOS_H

#include <Castro.H>
#include <AMReX_GpuPrint.H>

namespace scf {

    using namespace amrex;

    struct scf_eos_t : eos_t {
        Real g{};
        bool converged{};
    };

    /// Capture only the EOS inputs needed on the device.
    struct Isotherm {
        Real temperature;
        Real rho_surface;
        bool use_gibbs;
        Real surface_value;
        GpuArray<Real, NumSpec> composition{};

        explicit Isotherm (const scf_eos_t& surface)
            : temperature(surface.T), rho_surface(surface.rho),
              use_gibbs(is_input_valid(eos_input_tg)), surface_value(use_gibbs ? surface.g : surface.h)
        {
            for (int n = 0; n < NumSpec; ++n) {
                composition[n] = surface.xn[n];
            }
        }

        AMREX_GPU_HOST_DEVICE AMREX_INLINE
        Real enthalpy (const scf_eos_t& state) const
        {
            return (use_gibbs ? state.g : state.h) - surface_value;
        }

        /// Invert H = g - g_surface on an isotherm, or h - h_surface for a cold EOS.
        AMREX_GPU_HOST_DEVICE AMREX_INLINE
        void set_state (const Array4<Real>& state_arr, int i, int j, int k,
                        int region, int lev, Real H, scf_eos_t& eos_state) const
        {
            eos_state.rho = state_arr(i,j,k,URHO); // Initial guess for the EOS
            eos_state.T   = temperature;
            for (int n = 0; n < NumSpec; ++n) {
                eos_state.xn[n] = composition[n];
            }
#if NAUX_NET > 0
            for (int n = 0; n < NumAux; ++n) {
                eos_state.aux[n] = state_arr(i,j,k,UFX+n) / state_arr(i,j,k,URHO);
            }
#endif
#ifdef AUX_THERMO
            set_aux_comp_from_X(eos_state);
#endif
            if (H <= 0.0_rt) {
                eos_state.rho = rho_surface;
                eos(eos_input_rt, eos_state);
            } else if (use_gibbs) {
                eos_state.g = surface_value + H;
                eos(eos_input_tg, eos_state);
            } else {
                eos_state.h = surface_value + H;
                eos(eos_input_th, eos_state);
            }
            if (!eos_state.converged) {
                AMREX_DEVICE_PRINTF("SCF region %d, level %d, cell (%d,%d,%d): T = %g, H = %g, rho = %g\n",
                                    region+1, lev, i, j, k, temperature, H, eos_state.rho);
                amrex::Abort("SCF density inversion failed to converge");
            }

            state_arr(i,j,k,URHO)  = eos_state.rho;
            state_arr(i,j,k,UTEMP) = eos_state.T;
            state_arr(i,j,k,UEINT) = state_arr(i,j,k,URHO) * eos_state.e;
            for (int n = 0; n < NumSpec; ++n) {
                state_arr(i,j,k,UFS+n) = state_arr(i,j,k,URHO) * eos_state.xn[n];
            }

#if NAUX_NET > 0
            for (int n = 0; n < NumAux; ++n) {
                state_arr(i,j,k,UFX+n) = eos_state.rho * eos_state.aux[n];
            }
#endif

            state_arr(i,j,k,UMX) = 0.0;
            state_arr(i,j,k,UMY) = 0.0;
            state_arr(i,j,k,UMZ) = 0.0;

            state_arr(i,j,k,UEDEN) = state_arr(i,j,k,UEINT);
        }
    };

} // namespace scf
#endif
