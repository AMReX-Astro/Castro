#ifndef CASTRO_DIFFUSION_UTIL_H
#define CASTRO_DIFFUSION_UTIL_H

#include <AMReX_Geometry.H>

// Arithmetic face conductivity and conservative div(k grad T), shared by
// valid-cell explicit diffusion and old-time source ghost construction.
void fill_temp_cond_face(const amrex::Box& bx, int idir,
                         amrex::Array4<amrex::Real const> const& cell_cond,
                         amrex::Array4<amrex::Real> const& face_cond);

void apply_temp_diffusion_operator(const amrex::Box& bx, const amrex::Geometry& geom,
                                   amrex::Array4<amrex::Real const> const& temperature,
                                   amrex::GpuArray<amrex::Array4<amrex::Real const>, AMREX_SPACEDIM> const& face_coeffs,
                                   amrex::Array4<amrex::Real> const& diff_term);

void
fill_temp_cond(const amrex::Box& bx,
               amrex::Array4<amrex::Real const> const& U_arr,
               amrex::Array4<amrex::Real> const& coeff_arr);

void
fill_temp_diff_coeff(const amrex::Box& bx,
                     amrex::Array4<amrex::Real const> const& U_arr,
                     amrex::Array4<amrex::Real> const& coeff_arr);

#endif
