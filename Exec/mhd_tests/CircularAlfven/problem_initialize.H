#ifndef problem_initialize_H
#define problem_initialize_H

#include <prob_parameters.H>
#include <eos.H>

AMREX_INLINE
void problem_initialize ()
{

    // Construct a right-handed basis with normal along the wave vector.
    const Real kxy = std::sqrt(problem::k_x() * problem::k_x() +
                               problem::k_y() * problem::k_y());
    const Real knorm = std::sqrt(kxy * kxy + problem::k_z() * problem::k_z());
    if (knorm == 0.0_rt) {
        amrex::Abort("CircularAlfven requires a nonzero wave vector");
    }

    problem::set_normal(0, problem::k_x() / knorm);
    problem::set_normal(1, problem::k_y() / knorm);
    problem::set_normal(2, problem::k_z() / knorm);

    // The magnetic and velocity perturbations rotate in the plane
    // perpendicular to the wave vector.  Choose the first unit vector
    // in this plane, t1, along the normalized cross product ẑ × normal.
    if (kxy > 0.0_rt) {
        problem::set_t1(0, -problem::k_y() / kxy);
        problem::set_t1(1, problem::k_x() / kxy);
    } else {
        // For a wave along the z-axis the cross product vanishes, so use x̂.
        problem::set_t1(0, 1.0_rt);
        problem::set_t1(1, 0.0_rt);
    }
    problem::set_t1(2, 0.0_rt);

    // The second transverse unit vector is t2 = normal × t1.
    // The magnetic perturbation points along t1 at φ = 0 and t2 at φ = π/2.
    problem::set_t2(0, -problem::normal()[2] * problem::t1()[1]);
    problem::set_t2(1, problem::normal()[2] * problem::t1()[0]);
    problem::set_t2(2, kxy / knorm);

    // compute the internal energy (erg/cc)

    eos_t eos_state;
    eos_state.rho = problem::rho_0();
    eos_state.p = problem::p_0();
    eos_state.T = 100.0_rt;  // initial guess
    for (int n = 0; n < NumSpec; n++) {
        eos_state.xn[n] = 0.0_rt;
    }
    eos_state.xn[0] = 1.0_rt;

    eos(eos_input_rp, eos_state);

    problem::set_rhoe_0(problem::rho_0() * eos_state.e);
    problem::set_T_0(eos_state.T);
}
#endif
