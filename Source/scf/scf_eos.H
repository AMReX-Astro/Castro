#ifndef CASTRO_SCF_EOS_H
#define CASTRO_SCF_EOS_H

#include <Castro.H>

namespace scf {

    using namespace amrex;

    struct scf_eos_t : eos_t {
        Real g{};
        bool converged{};
    };

    /// Thermodynamic relation along a region's fixed-composition barotrope.
    /// H is zero at the ambient density and increases inward as dH = dP/rho.
    struct Barotrope {
        Real temperature;
        Real rho_surface;
        bool use_gibbs;
        Real surface_value;
        GpuArray<Real, NumSpec> composition{};

        /// Anchor the barotrope at the ambient state.
        explicit Barotrope (const scf_eos_t& surface)
            : temperature(surface.T), rho_surface(surface.rho),
              use_gibbs(is_input_valid(eos_input_tg)), surface_value(use_gibbs ? surface.g : surface.h)
        {
            for (int n = 0; n < NumSpec; ++n) {
                composition[n] = surface.xn[n];
            }
        }

        /// Set the reference state for the isothermal or cold EOS inversion.
        static void initialize_surface (scf_eos_t& surface)
        {
            const bool gibbs = is_input_valid(eos_input_tg);
            if (!gibbs && !is_input_valid(eos_input_th)) {
                amrex::Abort("SCF requires (T,g) or a cold EOS supporting (T,h)");
            }
            eos(eos_input_rt, surface);
            if (!gibbs && surface.dsdr != 0.0_rt) {
                amrex::Abort("SCF requires (T,g) for a thermal EOS");
            }
        }

        /// Evaluate H relative to the surface at the same composition.
        AMREX_GPU_HOST_DEVICE AMREX_INLINE
        Real enthalpy (const scf_eos_t& state) const
        {
            return (use_gibbs ? state.g : state.h) - surface_value;
        }

        /// Differentiate along the barotrope at fixed temperature and composition.
        AMREX_GPU_HOST_DEVICE AMREX_INLINE
        static Real drho_dH (const scf_eos_t& state)
        {
            return state.rho / state.dpdr;
        }

        /// Recover the thermodynamic state at H, using the supplied density
        /// as the initial guess. Outside the star return the ambient state.
        AMREX_GPU_HOST_DEVICE AMREX_INLINE
        void invert_enthalpy (Real H, scf_eos_t& eos_state) const
        {
            eos_state.T   = temperature;
            for (int n = 0; n < NumSpec; ++n) {
                eos_state.xn[n] = composition[n];
            }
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
        }
    };

} // namespace scf
#endif
