#include <Derive.H>
#include <Castro.H>
#include <model_parser.H>

using namespace amrex;

namespace {

  AMREX_GPU_HOST_DEVICE AMREX_INLINE
  Real cell_pressure (int i, int j, int k, Array4<Real const> const& dat)
  {
    Real const rhoInv = 1.0_rt / dat(i,j,k,URHO);

    eos_t eos_state;
    eos_state.rho = dat(i,j,k,URHO);
    eos_state.T = dat(i,j,k,UTEMP);
    eos_state.e = dat(i,j,k,UEINT) * rhoInv;
    for (int n = 0; n < NumSpec; n++) {
      eos_state.xn[n] = dat(i,j,k,UFS+n) * rhoInv;
    }
#if NAUX_NET > 0
    for (int n = 0; n < NumAux; n++) {
      eos_state.aux[n] = dat(i,j,k,UFX+n) * rhoInv;
    }
#endif

    if (eos_state.e <= 0.0_rt) {
      eos(eos_input_rt, eos_state);
    } else {
      eos(eos_input_re, eos_state);
    }
    return eos_state.p;
  }

}

// Sample the same finest-level background used by problem_initialize_state_data.
void ca_derpi(const Box& bx, FArrayBox& derfab, int dcomp, int /*ncomp*/,
              const FArrayBox& datfab, const Geometry& geomdata,
              Real /*time*/, const int* /*bcrec*/, int /*level*/)
{
  Real const dz = geomdata.CellSize(AMREX_SPACEDIM-1);
  Real const zlo = geomdata.ProbLo(AMREX_SPACEDIM-1);
  auto const dat = datfab.const_array();
  auto const der = derfab.array();

  amrex::ParallelFor(bx,
  [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
  {
    Real const height = zlo + dz * (static_cast<Real>(AMREX_D_PICK(i,j,k)) + 0.5_rt);
    Real const p0 = interpolate(height, model::ipres);
    der(i,j,k,dcomp) = cell_pressure(i,j,k,dat) - p0;
  });
}

void ca_derpioverp0(const Box& bx, FArrayBox& derfab, int dcomp, int /*ncomp*/,
                    const FArrayBox& datfab, const Geometry& geomdata,
                    Real /*time*/, const int* /*bcrec*/, int /*level*/)
{
  Real const dz = geomdata.CellSize(AMREX_SPACEDIM-1);
  Real const zlo = geomdata.ProbLo(AMREX_SPACEDIM-1);
  auto const dat = datfab.const_array();
  auto const der = derfab.array();

  amrex::ParallelFor(bx,
  [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
  {
    Real const height = zlo + dz * (static_cast<Real>(AMREX_D_PICK(i,j,k)) + 0.5_rt);
    Real const p0 = interpolate(height, model::ipres);
    der(i,j,k,dcomp) = (cell_pressure(i,j,k,dat) - p0) / p0;
  });
}

void ca_derrhopert(const Box& bx, FArrayBox& derfab, int dcomp, int /*ncomp*/,
                    const FArrayBox& datfab, const Geometry& geomdata,
                    Real /*time*/, const int* /*bcrec*/, int /*level*/)
{
  Real const dz = geomdata.CellSize(AMREX_SPACEDIM-1);
  Real const zlo = geomdata.ProbLo(AMREX_SPACEDIM-1);
  auto const dat = datfab.const_array();
  auto const der = derfab.array();

  amrex::ParallelFor(bx,
  [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
  {
    Real const height = zlo + dz * (static_cast<Real>(AMREX_D_PICK(i,j,k)) + 0.5_rt);
    der(i,j,k,dcomp) = dat(i,j,k,URHO) - interpolate(height, model::idens);
  });
}

void ca_dertpert(const Box& bx, FArrayBox& derfab, int dcomp, int /*ncomp*/,
                 const FArrayBox& datfab, const Geometry& geomdata,
                 Real /*time*/, const int* /*bcrec*/, int /*level*/)
{
  Real const dz = geomdata.CellSize(AMREX_SPACEDIM-1);
  Real const zlo = geomdata.ProbLo(AMREX_SPACEDIM-1);
  auto const dat = datfab.const_array();
  auto const der = derfab.array();

  amrex::ParallelFor(bx,
  [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
  {
    Real const height = zlo + dz * (static_cast<Real>(AMREX_D_PICK(i,j,k)) + 0.5_rt);
    der(i,j,k,dcomp) = dat(i,j,k,UTEMP) - interpolate(height, model::itemp);
  });
}
