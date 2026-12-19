#include <AMReX_Geometry.H>
#include <AMReX_Gpu.H>

#include <state_indices.H>

#include <castro_params.H>
#include <eos.H>
#include <conductivity.H>
#include <diffusion_util.H>

using namespace amrex;

void
fill_temp_cond(const Box& bx,
               Array4<Real const> const& U_arr,
               Array4<Real> const& coeff_arr) {

  amrex::ParallelFor(bx,
  [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
  {

    eos_t eos_state;
    eos_state.rho  = U_arr(i,j,k,URHO);
    Real rhoinv = 1.0_rt/eos_state.rho;

    eos_state.T = U_arr(i,j,k,UTEMP);   // needed as an initial guess
    eos_state.e = U_arr(i,j,k,UEINT) * rhoinv;
    for (int n = 0; n < NumSpec; n++) {
      eos_state.xn[n] = U_arr(i,j,k,UFS+n) * rhoinv;
    }
#if NAUX_NET > 0
    for (int n = 0; n < NumAux; n++) {
      eos_state.aux[n] = U_arr(i,j,k,UFX+n) * rhoinv;
    }
#endif

    if (eos_state.e < 0.0_rt) {
      eos_state.T = castro::small_temp;
      eos(eos_input_rt, eos_state);
    } else {
      eos(eos_input_re, eos_state);
    }


    if (eos_state.rho > castro::diffuse_cutoff_density) {
      conductivity(eos_state);

      if (eos_state.rho < castro::diffuse_cutoff_density_hi) {
        Real multiplier = (eos_state.rho - castro::diffuse_cutoff_density) /
          (castro::diffuse_cutoff_density_hi - castro::diffuse_cutoff_density);
        eos_state.conductivity = eos_state.conductivity * multiplier;
      }
    } else {
      eos_state.conductivity = 0.0_rt;
    }
    coeff_arr(i,j,k) = castro::diffuse_cond_scale_fac * eos_state.conductivity;

  });
}


void
fill_temp_diff_coeff(const Box& bx,
                     Array4<Real const> const& U_arr,
                     Array4<Real> const& coeff_arr) {

  amrex::ParallelFor(bx,
  [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
  {

    eos_t eos_state;
    eos_state.rho  = U_arr(i,j,k,URHO);
    Real rhoinv = 1.0_rt/eos_state.rho;

    eos_state.T = U_arr(i,j,k,UTEMP);   // needed as an initial guess
    eos_state.e = U_arr(i,j,k,UEINT) * rhoinv;
    for (int n = 0; n < NumSpec; n++) {
      eos_state.xn[n] = U_arr(i,j,k,UFS+n) * rhoinv;
    }
#if NAUX_NET > 0
    for (int n = 0; n < NumAux; n++) {
      eos_state.aux[n] = U_arr(i,j,k,UFX+n) * rhoinv;
    }
#endif

    if (eos_state.e < 0.0_rt) {
      eos_state.T = castro::small_temp;
      eos(eos_input_rt, eos_state);
    } else {
      eos(eos_input_re, eos_state);
    }


    if (eos_state.rho > castro::diffuse_cutoff_density) {
      conductivity(eos_state);

      if (eos_state.rho < castro::diffuse_cutoff_density_hi) {
        Real multiplier = (eos_state.rho - castro::diffuse_cutoff_density) /
          (castro::diffuse_cutoff_density_hi - castro::diffuse_cutoff_density);
        eos_state.conductivity = eos_state.conductivity * multiplier;
      }
    } else {
      eos_state.conductivity = 0.0_rt;
    }
    coeff_arr(i,j,k) = castro::diffuse_cond_scale_fac * eos_state.conductivity *
      rhoinv / eos_state.cv;

  });
}



void
fill_temp_cond_face(const Box& bx, int idir,
                    Array4<Real const> const& cell_cond,
                    Array4<Real> const& face_cond)
{
    amrex::ParallelFor(bx,
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        if (idir == 0) {
            face_cond(i,j,k) = 0.5_rt * (cell_cond(i,j,k) + cell_cond(i-1,j,k));
        } else if (idir == 1) {
            face_cond(i,j,k) = 0.5_rt * (cell_cond(i,j,k) + cell_cond(i,j-1,k));
        } else {
            face_cond(i,j,k) = 0.5_rt * (cell_cond(i,j,k) + cell_cond(i,j,k-1));
        }
    });
}

void
apply_temp_diffusion_operator(const Box& bx, const Geometry& geom,
                              Array4<Real const> const& Temp_array,
                              GpuArray<Array4<Real const>, AMREX_SPACEDIM> const& face_coeffs,
                              Array4<Real> const& TempDiff_array)
{
    const auto dx = geom.CellSizeArray();
    const auto dxinv = geom.InvCellSizeArray();
    const auto problo = geom.ProbLoArray();
    const int coord = geom.Coord();
    ParallelFor(bx,
    [=] AMREX_GPU_DEVICE (int i, int j, int k)
    {
        for (int idir = 0; idir < AMREX_SPACEDIM; ++idir) {
            int il = i;
            int jl = j;  // NOLINT(misc-confusable-identifiers)
            int kl = k;

            int ir = i;
            int jr = j;
            int kr = k;

            Real dxinv2 = dxinv[idir]*dxinv[idir];
            Real kth_r;
            Real kth_l;

            if (idir == 0) {
                il = i - 1;
                ir = i + 1;
                kth_r = face_coeffs[0](ir,jr,kr);
                kth_l = face_coeffs[0](i ,j ,k);
            }
#if AMREX_SPACEDIM >= 2
            else if (idir == 1) {
                jl = j - 1;
                jr = j + 1;
                kth_r = face_coeffs[1](ir,jr,kr);
                kth_l = face_coeffs[1](i ,j ,k);
            }
#endif
#if AMREX_SPACEDIM == 3
            else {
                kl = k - 1;
                kr = k + 1;
                kth_r = face_coeffs[2](ir,jr,kr);
                kth_l = face_coeffs[2](i ,j ,k);
            }
#endif

#if AMREX_SPACEDIM < 3
            // Apply geometric terms for curvilinear coordinates

            if ((coord != 0) && (idir == 0)) {
                // In curilinear radial direction

                Real rr = problo[idir] + static_cast<Real>(ir) * dx[idir];
                Real rl = problo[idir] + static_cast<Real>(i) * dx[idir];
                Real rc = problo[idir] + (static_cast<Real>(i) + 0.5_rt) * dx[idir];

                if (coord == 1) {
                    // Cylindrical radial equation looks like: 1/r d(r kth dT/dr)/dr

                    kth_r *= rr;
                    kth_l *= rl;
                    dxinv2 *= 1.0_rt / rc;
                } else {
                    // Spherical radial equation looks like: 1/r^2 d(r^2 kth dT/dr)/dr

                    kth_r *= rr * rr;
                    kth_l *= rl * rl;
                    dxinv2 *= 1.0_rt / (rc * rc) ;
                }
            } else if ((coord == 2) && (idir == 1)) {
                // In spherical theta direction
                // Spherical theta equation looks like: 1/r^2 sin(θ) d(sin(θ) kth dT/dθ)/dθ

                Real rc = problo[0] + (static_cast<Real>(i) + 0.5_rt) * dx[0];
                Real thetar = problo[idir] + static_cast<Real>(jr) * dx[idir];
                Real thetal = problo[idir] + static_cast<Real>(j) * dx[idir];
                Real thetac = problo[idir] + (static_cast<Real>(j) + 0.5_rt) * dx[idir];

                kth_r *= std::sin(thetar);
                kth_l *= std::sin(thetal);
                dxinv2 *= 1.0_rt / (rc * rc * std::sin(thetac));
            }
#endif
            TempDiff_array(i,j,k) += dxinv2 *
                (kth_r * (Temp_array(ir,jr,kr) - Temp_array(i ,j ,k )) -
                 kth_l * (Temp_array(i ,j ,k ) - Temp_array(il,jl,kl)));
        }
    });
}
