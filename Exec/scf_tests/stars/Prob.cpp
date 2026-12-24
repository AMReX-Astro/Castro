#include <Castro.H>
#include <stellar_data.H>

AMREX_GPU_MANAGED int problem::nstars;
AMREX_GPU_MANAGED amrex::Real problem::mass[scf::max_stars];
AMREX_GPU_MANAGED scf::Centers problem::initial_centers;

void Castro::problem_post_init()
{
#if defined(GRAVITY) && defined(ROTATION)
    if (castro::do_scf_initial_model) {
        const amrex::Vector<amrex::Real> masses(problem::mass, problem::mass + problem::nstars);
        scf_relaxation(masses, castro::rot_axis == 1 ? 1 : 0);
    }
#endif
}
