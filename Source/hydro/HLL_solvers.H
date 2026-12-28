#ifndef HLL_SOLVERS_H
#define HLL_SOLVERS_H

#include <array>

#include <AMReX_REAL.H>

namespace HLL {

    ///
    /// convert the primitive variable state to the conserved state
    /// Note: this does not fill the passives.
    ///
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    std::array<amrex::Real, NUM_STATE>
    prim_to_cons_state(int idir, const RiemannState& qstate) {

        std::array<amrex::Real, NUM_STATE> U;

        U[URHO] = qstate.rho;

        if (idir == 0) {
            U[UMX]  = qstate.rho * qstate.un;
            U[UMY]  = qstate.rho * qstate.ut;
            U[UMZ]  = qstate.rho * qstate.utt;
        } else if (idir == 1) {
            U[UMX]  = qstate.rho * qstate.ut;
            U[UMY]  = qstate.rho * qstate.un;
            U[UMZ]  = qstate.rho * qstate.utt;
        } else {
            U[UMX]  = qstate.rho * qstate.ut;
            U[UMY]  = qstate.rho * qstate.utt;
            U[UMZ]  = qstate.rho * qstate.un;
        }

        U[UEDEN] = qstate.rhoe +
            0.5_rt * qstate.rho * (qstate.un * qstate.un +
                                   qstate.ut * qstate.ut +
                                   qstate.utt * qstate.utt);
        U[UEINT] = qstate.rhoe;

        // we don't care about T here, but initialize it to make NaN
        // checking happy
        U[UTEMP] = 0.0;

#ifdef SHOCK_VAR
        U[USHK] = 0.0;
#endif

#ifdef NSE_NET
        U[UMUP] = 0.0;
        U[UMUN] = 0.0;
#endif

        return U;
    }

    ///
    /// Given a primitive state, compute the flux in direction idir
    /// NOTE: this does not handle the passives, since they are not
    /// held in RiemannState
    ///
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    std::array<amrex::Real, NUM_STATE>
    compute_flux_q(const RiemannState& qint,
                   const int idir) {

        int im1, im2, im3;

        if (idir == 0) {
            im1 = UMX;
            im2 = UMY;
            im3 = UMZ;

        } else if (idir == 1) {
            im1 = UMY;
            im2 = UMX;
            im3 = UMZ;

        } else {
            im1 = UMZ;
            im2 = UMX;
            im3 = UMY;
        }

        // Compute fluxes, order as conserved state (not q)

        std::array<amrex::Real, NUM_STATE> F;

        F[URHO] = qint.rho * qint.un;

        F[im1] = F[URHO] * qint.un + qint.p;
        F[im2] = F[URHO] * qint.ut;
        F[im3] = F[URHO] * qint.utt;

        Real rhoetot = qint.rhoe + 0.5_rt * qint.rho *
            (qint.un * qint.un +
             qint.ut * qint.ut +
             qint.utt * qint.utt);

        F[UEDEN] = qint.un * (rhoetot + qint.p);
        F[UEINT] = qint.un * qint.rhoe;

        F[UTEMP] = 0.0;
#ifdef SHOCK_VAR
        F[USHK] = 0.0;
#endif

#ifdef NSE_NET
        F[UMUP] = 0.0;
        F[UMUN] = 0.0;
#endif

#ifdef HYBRID_MOMENTUM
        amrex::Error("hybrid momentum not supported yet with HLLC)");
#endif

        return F;

    }


    ///
    /// A HLLC Riemann solver for pure hydrodynamics.  This is based
    /// on Toro (2009) alternate formulation (Eqs. 10.43 and 10.44),
    /// since this gives the pressure in the star region directly.  It
    /// uses the simplest estimate of the wave speeds, since those
    /// should work for a general EOS.
    ///
    /// @param ql          the left interface state
    /// @param qr          the right interface state
    /// @param qaux_arr    the auxiliary state
    /// @param uflx        the flux through the interface
    /// @param qgdnv       an approximate Godunov state on the interface
    /// @param idir        coordinate direction for the solve (0 = x, 1 = y, 2 = z)
    ///
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    void
    HLLC(const int i, const int j, const int k, const int idir,
         amrex::Array4<amrex::Real const> const& qleft_arr,
         amrex::Array4<amrex::Real const> const& qright_arr,
         amrex::Array4<amrex::Real const> const& qaux_arr,
         Array4<Real> const& flux,
         Array4<Real> const& qgdnv, const bool store_full_state,
         const GeometryData& geom,
         const bool special_bnd_lo, const bool special_bnd_hi,
         GpuArray<int, 3> const& domlo, GpuArray<int, 3> const& domhi) {

        int icoord = geom.Coord();

        // deal with hard walls
        Real bnd_fac = 1.0_rt;

        if (idir == 0) {
            if ((i == domlo[0] && special_bnd_lo) ||
                (i == domhi[0]+1 && special_bnd_hi)) {
                bnd_fac = 0.0_rt;
            }

        } else if (idir == 1) {
            if ((j == domlo[1] && special_bnd_lo) ||
                (j == domhi[1]+1 && special_bnd_hi)) {
                bnd_fac = 0.0_rt;
            }

        } else {
            if ((k == domlo[2] && special_bnd_lo) ||
                (k == domhi[2]+1 && special_bnd_hi)) {
                bnd_fac = 0.0_rt;
            }
        }


        int iu{};
        if (idir == 0) {
            iu = UMX;
        } else if (idir == 1) {
            iu = UMY;
        } else {
            iu = UMZ;
        }

        RiemannState ql;
        RiemannState qr;
        RiemannAux raux;

        load_input_states(i, j, k, idir,
                          qleft_arr, qright_arr, qaux_arr,
                          ql, qr, raux);

        // compute the sound speeds
        const amrex::Real cs_l = std::sqrt(ql.gamc * ql.p / ql.rho);
        const amrex::Real cs_r = std::sqrt(qr.gamc * qr.p / qr.rho);

        // use the simplest estimates of the wave speeds

        const amrex::Real S_l = std::min(ql.un - cs_l, qr.un - cs_r);
        const amrex::Real S_r = std::max(ql.un + cs_l, qr.un + cs_r);

        // Estimate of the contact speed -- this is Toro Eq. 10.37,
        // Batten et al. SIAM J. Sci. and Stat. Comp., 18:1553 (1997)

        const amrex::Real S_c = (qr.p - ql.p + ql.rho * ql.un * (S_l - ql.un)
                                             - qr.rho * qr.un * (S_r - qr.un)) /
            (ql.rho * (S_l - ql.un) - qr.rho * (S_r - qr.un));

        // D* is used to control the pressure addition to the star
        // flux.

        std::array<amrex::Real, NUM_STATE> D_star{};

        D_star[iu] = 1.0_rt;
        D_star[UEDEN] = S_c;

        // compute the fluxes corresponding to the left and right
        // states

        auto F_l = compute_flux_q(ql, idir);
        auto F_r = compute_flux_q(qr, idir);

        for (int ipassive = 0; ipassive < npassive; ipassive++) {
            int nqp = qpassmap(ipassive);
            int n  = upassmap(ipassive);

            F_l[n] = qleft_arr(i,j,k,nqp) * F_l[URHO];
            F_r[n] = qright_arr(i,j,k,nqp) * F_r[URHO];
        }

        // compute the star pressure -- this is Toro Eq. 10.42 which
        // averages the left and right pressures via the jump
        // conditions.

        amrex::Real pstar_lr = 0.5_rt * (ql.p + qr.p) +
            0.5 * (ql.rho * (S_l - ql.un) * (S_c - ql.un) +
                   qr.rho * (S_r - qr.un) * (S_c - qr.un));


        if (S_r <= 0.0_rt) {
            // R region
            for (int n = 0; n < NUM_STATE; ++n) {
                flux(i,j,k,n) = F_r[n];
            }

    #ifdef HYBRID_MOMENTUM
            qgdnv(i,j,k,GDRHO) = qr.rho;
    #endif
            if (idir == 0) {
                qgdnv(i,j,k,GDU) = qr.un;
                qgdnv(i,j,k,GDV) = qr.ut;
                qgdnv(i,j,k,GDW) = qr.utt;
            } else if (idir == 1) {
                qgdnv(i,j,k,GDU) = qr.ut;
                qgdnv(i,j,k,GDV) = qr.un;
                qgdnv(i,j,k,GDW) = qr.utt;
            } else {
                qgdnv(i,j,k,GDU) = qr.ut;
                qgdnv(i,j,k,GDV) = qr.utt;
                qgdnv(i,j,k,GDW) = qr.un;
            }
            qgdnv(i,j,k,GDPRES) = qr.p;

        } else if (S_r > 0.0_rt && S_c <= 0.0_rt) {
            // R* region
            auto U_r = prim_to_cons_state(idir, qr);
            for (int ipassive = 0; ipassive < npassive; ipassive++) {
                int nqp = qpassmap(ipassive);
                int n  = upassmap(ipassive);
                U_r[n] = qr.rho * qright_arr(i,j,k,nqp);
            }

            for (int n = 0; n < NUM_STATE; ++n) {
                flux(i,j,k,n) = (S_c * (S_r * U_r[n] - F_r[n]) +
                                 S_r * pstar_lr * D_star[n]) / (S_r - S_c);
            }

    #ifdef HYBRID_MOMENTUM
            qgdnv(i,j,k,GDRHO) = qr.rho * (S_r - qr.un) / (S_r - S_c);
    #endif
            if (idir == 0) {
                qgdnv(i,j,k,GDU) = S_c;
                qgdnv(i,j,k,GDV) = qr.ut;
                qgdnv(i,j,k,GDW) = qr.utt;
            } else if (idir == 1) {
                qgdnv(i,j,k,GDU) = qr.ut;
                qgdnv(i,j,k,GDV) = S_c;
                qgdnv(i,j,k,GDW) = qr.utt;
            } else {
                qgdnv(i,j,k,GDU) = qr.ut;
                qgdnv(i,j,k,GDV) = qr.utt;
                qgdnv(i,j,k,GDW) = S_c;
            }
            qgdnv(i,j,k,GDPRES) = pstar_lr;

        } else if (S_c > 0.0_rt && S_l < 0.0_rt) {
            // L* region
            auto U_l = prim_to_cons_state(idir, ql);
            for (int ipassive = 0; ipassive < npassive; ipassive++) {
                int nqp = qpassmap(ipassive);
                int n  = upassmap(ipassive);
                U_l[n] = ql.rho * qleft_arr(i,j,k,nqp);
            }

            for (int n = 0; n < NUM_STATE; ++n) {
                flux(i,j,k,n) = (S_c * (S_l * U_l[n] - F_l[n]) +
                                 S_l * pstar_lr * D_star[n]) / (S_l - S_c);
            }

    #ifdef HYBRID_MOMENTUM
            qgdnv(i,j,k,GDRHO) = ql.rho * (S_l - ql.un) / (S_l - S_c);
    #endif
            if (idir == 0) {
                qgdnv(i,j,k,GDU) = S_c;
                qgdnv(i,j,k,GDV) = ql.ut;
                qgdnv(i,j,k,GDW) = ql.utt;
            } else if (idir == 1) {
                qgdnv(i,j,k,GDU) = ql.ut;
                qgdnv(i,j,k,GDV) = S_c;
                qgdnv(i,j,k,GDW) = ql.utt;
            } else {
                qgdnv(i,j,k,GDU) = ql.ut;
                qgdnv(i,j,k,GDV) = ql.utt;
                qgdnv(i,j,k,GDW) = S_c;
            }
            qgdnv(i,j,k,GDPRES) = pstar_lr;

        } else {
            // L region
            for (int n = 0; n < NUM_STATE; ++n) {
                flux(i,j,k,n) = F_l[n];
            }

    #ifdef HYBRID_MOMENTUM
            qgdnv(i,j,k,GDRHO) = ql.rho;
    #endif
            if (idir == 0) {
                qgdnv(i,j,k,GDU) = ql.un;
                qgdnv(i,j,k,GDV) = ql.ut;
                qgdnv(i,j,k,GDW) = ql.utt;
            } else if (idir == 1) {
                qgdnv(i,j,k,GDU) = ql.ut;
                qgdnv(i,j,k,GDV) = ql.un;
                qgdnv(i,j,k,GDW) = ql.utt;
            } else {
                qgdnv(i,j,k,GDU) = ql.ut;
                qgdnv(i,j,k,GDV) = ql.utt;
                qgdnv(i,j,k,GDW) = ql.un;
            }
            qgdnv(i,j,k,GDPRES) = ql.p;
        }

        // In curvilinear directions where we apply the pressure gradient
        // separately, subtract the interface pressure only after the HLLC
        // solve.  The pressure jump changes the normal velocity from u_K
        // to S_c across the outer wave.  Omitting pressure from the jump
        // conditions would give F_rho * u_K instead of F_rho * S_c for
        // the advective momentum flux in the star region.
        if (!mom_flux_has_p(idir, idir, icoord)) {
            flux(i,j,k,iu) -= qgdnv(i,j,k,GDPRES);
        }

        // now store the state

        if (store_full_state) {
            amrex::Error("not yet implemented");
        }
    }
}

#endif
