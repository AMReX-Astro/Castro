#ifndef HLL_SOLVERS_H
#define HLL_SOLVERS_H

#include <AMReX_REAL.H>
#include <riemann_type.H>

namespace HLL {

    ///
    /// A simple HLL Riemann solver for pure hydrodynamics.  This takes just a
    /// single interface's data and returns the HLL flux
    ///
    /// @param ql     the left interface state
    /// @param qr     the right interface state
    /// @param cl     sound speed on the left interface
    /// @param cr     sound speed on the right interface
    /// @param idir   coordinate direction for the solve (0 = x, 1 = y, 2 = z)
    /// @param coord  geometry type (0 = Cartesian, 1 = axisymmetric, 2 = spherical)
    /// @param[out] flux_hll   the HLL fluxes
    ///
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    void
    HLL(const Real* ql, const Real* qr,
        const Real cl, const Real cr,
        const int idir, const int coord,
        Real* flux_hll) {

      // This is the HLLE solver.  We should apply it to zone averages
      // (not reconstructed states) at an interface in the presence of
      // shocks to avoid the odd-even decoupling / carbuncle phenomenon.
      //
      // See: Einfeldt, B.  et al. 1991, JCP, 92, 273
      //      Einfeldt, B. 1988, SIAM J NA, 25, 294


      constexpr Real small_hll = 1.e-10_rt;

      int ivel, ivelt, iveltt;
      int imom, imomt, imomtt;

      if (idir == 0) {
        ivel = QU;
        ivelt = QV;
        iveltt = QW;

        imom = UMX;
        imomt = UMY;
        imomtt = UMZ;

      } else if (idir == 1) {
        ivel = QV;
        ivelt = QU;
        iveltt = QW;

        imom = UMY;
        imomt = UMX;
        imomtt = UMZ;

      } else {
        ivel = QW;
        ivelt = QU;
        iveltt = QV;

        imom = UMZ;
        imomt = UMX;
        imomtt = UMY;
      }

      Real rhol_sqrt = std::sqrt(ql[QRHO]);
      Real rhor_sqrt = std::sqrt(qr[QRHO]);

      Real rhod = 1.0_rt/(rhol_sqrt + rhor_sqrt);


      // compute the average sound speed. This uses an approximation from
      // E88, eq. 5.6, 5.7 that assumes gamma falls between 1
      // and 5/3
      Real cavg = std::sqrt( (rhol_sqrt*cl*cl + rhor_sqrt*cr*cr)*rhod +
                             0.5_rt*rhol_sqrt*rhor_sqrt*rhod*rhod*std::pow(qr[ivel] - ql[ivel], 2));


      // Roe eigenvalues (E91, eq. 5.3b)
      Real uavg = (rhol_sqrt*ql[ivel] + rhor_sqrt*qr[ivel])*rhod;

      Real a1 = uavg - cavg;
      Real a4 = uavg + cavg;


      // signal speeds (E91, eq. 4.5)
      Real bl = std::min(a1, ql[ivel] - cl);
      Real br = std::max(a4, qr[ivel] + cr);

      Real bm = std::min(0.0_rt, bl);
      Real bp = std::max(0.0_rt, br);

      Real bd = bp - bm;

      if (std::abs(bd) < small_hll * std::max(std::abs(bm), std::abs(bp))) {
          return;
      }

      // we'll overwrite the passed in flux with the HLL flux

      bd = 1.0_rt/bd;

      // compute the fluxes according to E91, eq. 4.4b -- note that the
      // min/max above picks the correct flux if we are not in the star
      // region

      // density flux
      Real fl_tmp = ql[QRHO]*ql[ivel];
      Real fr_tmp = qr[QRHO]*qr[ivel];

      flux_hll[URHO] = (bp*fl_tmp - bm*fr_tmp)*bd + bp*bm*bd*(qr[QRHO] - ql[QRHO]);

      // normal momentum flux.  Note for 1-d and 2-d non cartesian
      // r-coordinate, we leave off the pressure term and handle that
      // separately in the update, to accommodate different geometries
      fl_tmp = ql[QRHO]*ql[ivel]*ql[ivel];
      fr_tmp = qr[QRHO]*qr[ivel]*qr[ivel];
      if (mom_flux_has_p(idir, idir, coord)) {
        fl_tmp = fl_tmp + ql[QPRES];
        fr_tmp = fr_tmp + qr[QPRES];
      }

      flux_hll[imom] = (bp*fl_tmp - bm*fr_tmp)*bd + bp*bm*bd*(qr[QRHO]*qr[ivel] - ql[QRHO]*ql[ivel]);

      // transverse momentum flux
      fl_tmp = ql[QRHO]*ql[ivel]*ql[ivelt];
      fr_tmp = qr[QRHO]*qr[ivel]*qr[ivelt];

      flux_hll[imomt] = (bp*fl_tmp - bm*fr_tmp)*bd + bp*bm*bd*(qr[QRHO]*qr[ivelt] - ql[QRHO]*ql[ivelt]);


      fl_tmp = ql[QRHO]*ql[ivel]*ql[iveltt];
      fr_tmp = qr[QRHO]*qr[ivel]*qr[iveltt];

      flux_hll[imomtt] = (bp*fl_tmp - bm*fr_tmp)*bd + bp*bm*bd*(qr[QRHO]*qr[iveltt] - ql[QRHO]*ql[iveltt]);

      // total energy flux
      Real rhoEl = ql[QREINT] + 0.5_rt*ql[QRHO]*(ql[ivel]*ql[ivel] + ql[ivelt]*ql[ivelt] + ql[iveltt]*ql[iveltt]);
      fl_tmp = ql[ivel]*(rhoEl + ql[QPRES]);

      Real rhoEr = qr[QREINT] + 0.5_rt*qr[QRHO]*(qr[ivel]*qr[ivel] + qr[ivelt]*qr[ivelt] + qr[iveltt]*qr[iveltt]);
      fr_tmp = qr[ivel]*(rhoEr + qr[QPRES]);

      flux_hll[UEDEN] = (bp*fl_tmp - bm*fr_tmp)*bd + bp*bm*bd*(rhoEr - rhoEl);


      // eint flux
      fl_tmp = ql[QREINT]*ql[ivel];
      fr_tmp = qr[QREINT]*qr[ivel];

      flux_hll[UEINT] = (bp*fl_tmp - bm*fr_tmp)*bd + bp*bm*bd*(qr[QREINT] - ql[QREINT]);


      // passively-advected scalar fluxes
      for (int ipassive = 0; ipassive < npassive; ipassive++) {
          const int n  = upassmap(ipassive);
          const int nqs = qpassmap(ipassive);

          fl_tmp = ql[QRHO]*ql[nqs]*ql[ivel];
          fr_tmp = qr[QRHO]*qr[nqs]*qr[ivel];

          flux_hll[n] = (bp*fl_tmp - bm*fr_tmp)*bd + bp*bm*bd*(qr[QRHO]*qr[nqs] - ql[QRHO]*ql[nqs]);
      }
    }


#ifndef RADIATION
    ///
    /// Construct the HLLC trace on side K of the contact.
    ///
    /// @param q       state ahead of the outer wave
    /// @param S       outer speed S_K on this side
    /// @param S_c     contact speed
    /// @param pstar   common star pressure after applying the pressure floor
    /// @return Primitive star state in face-local coordinates.
    ///
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    RiemannState
    star_state(const RiemannState& q, Real S, Real S_c, Real pstar)
    {
        // Across the outer wave, conservation of mass and total energy gives
        //
        //   ρ* = χ ρ,     χ = (S_K − u) / (S_K − S_c)
        //   E* = χ E + (p* S_c − p u) / (S_K − S_c).
        //
        // Here E is an energy density.  Subtract the star kinetic energy
        // analytically.  The transverse terms cancel since v* = v, w* = w.
        // Write p* S_c − p u = p Δu + S_c Δp.  Keep Δp explicit so
        // the energy jump also uses the chosen p* if the floor is active.
        const Real du = S_c - q.un;
        const Real dp = pstar - q.p;
        const Real inv_dS = 1.0_rt / (S - S_c);
        const Real chi = (S - q.un) * inv_dS;
        const Real work = (q.p * du + S_c * dp) * inv_dS;

        RiemannState star = q;
        star.rho = chi * q.rho;
        star.rhoe = chi * (q.rhoe - 0.5_rt * q.rho * du * (S_c + q.un)) + work;
        star.un = S_c;
        star.p = pstar;
        return star;
    }

    ///
    /// Sample the HLLC fan at x/t = 0 for pure hydrodynamics.
    /// See Toro (2009), Eqs. 10.37 and 10.42–10.44.
    ///
    /// @param ql          left primitive state
    /// @param qr          right primitive state
    /// @param[out] qint   sampled state with independent pressure and ρe
    ///
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    void
    HLLC(const RiemannState& ql, const RiemannState& qr, RiemannState& qint)
    {
        // Estimate the outer speeds using the local adiabatic sound speeds.
        const Real c_l = std::sqrt(ql.gamc * ql.p / ql.rho);
        const Real c_r = std::sqrt(qr.gamc * qr.p / qr.rho);
        const Real S_l = amrex::min(ql.un - c_l, qr.un - c_r);
        const Real S_r = amrex::max(ql.un + c_l, qr.un + c_r);

        if (S_l >= 0.0_rt) {
            qint = ql;
            return;
        }
        if (S_r <= 0.0_rt) {
            qint = qr;
            return;
        }

        // Equate the two momentum jumps
        //
        //   p* = p_L + C_L (u_L − S_c) = p_R + C_R (S_c − u_R).
        //
        // Group the pressure difference separately so
        // a large common pressure cannot bury a small velocity.
        const Real C_l = ql.rho * (ql.un - S_l);
        const Real C_r = qr.rho * (S_r - qr.un);
        const Real inv_sum = 1.0_rt / (C_l + C_r);
        const Real S_c = (C_l * ql.un + C_r * qr.un + (ql.p - qr.p)) * inv_sum;

        // Eliminating S_c gives Toro's common pressure P_LR,
        //
        //   p* = [C_R p_L + C_L p_R + C_L C_R (u_L − u_R)] / (C_L + C_R).
        //
        // With this pressure the flux from the sampled state satisfies
        // F* = F_K + S_K (U*_K − U_K) for the Euler equations.  In a
        // strong expansion the floor can override the momentum jump.
        // Apply it before constructing the star state so the momentum
        // flux and pressure work use the same pressure.
        const Real pstar = amrex::max(small_pres,
            (C_r * ql.p + C_l * qr.p + C_l * C_r * (ql.un - qr.un)) * inv_sum);

        if (S_c > 0.0_rt) {
            qint = star_state(ql, S_l, S_c, pstar);
        } else if (S_c < 0.0_rt) {
            qint = star_state(qr, S_r, S_c, pstar);
        } else {
            // No preferred trace at a stationary contact.  Average the
            // primitive star states, just as we average the passives.
            const auto lstar = star_state(ql, S_l, S_c, pstar);
            const auto rstar = star_state(qr, S_r, S_c, pstar);
            qint.rho = 0.5_rt * (lstar.rho + rstar.rho);
            qint.rhoe = 0.5_rt * (lstar.rhoe + rstar.rhoe);
            qint.ut = 0.5_rt * (ql.ut + qr.ut);
            qint.utt = 0.5_rt * (ql.utt + qr.utt);
            qint.gamc = 0.5_rt * (ql.gamc + qr.gamc);
            qint.un = S_c;
            qint.p = pstar;
        }
    }
#endif
}

#endif
