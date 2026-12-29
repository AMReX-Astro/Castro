#ifndef problem_initialize_H
#define problem_initialize_H

#include <ambient.H>
#include <initial_model.H>
#include <eos.H>
#include <prob_parameters.H>

AMREX_INLINE
void problem_initialize ()
{
    if (problem::nsub < 1 || (problem::binary && problem::separation < 1.0_rt)) {
        amrex::Abort("giant_impact requires nsub >= 1 and non-overlapping bodies");
    }

    using namespace giant_impact;

    constexpr Real mass = 5.9722e27_rt;
    constexpr Real fraction = 0.1_rt;
    build_model(target, (1.0_rt - fraction) * mass);
    target.z = 0.0_rt;
    target.velocity = 0.0_rt;
    if (problem::binary) {
        build_model(impactor, fraction * mass);

        // Parabolic approach along the symmetry axis in the center-of-mass frame.
        const Real separation = problem::separation * (target.mantle.radius() + impactor.mantle.radius());
        const Real speed = std::sqrt(2.0_rt * C::Gconst * mass / separation);
        target.z = -fraction * separation;
        impactor.z = (1.0_rt - fraction) * separation;
        target.velocity = fraction * speed;
        impactor.velocity = -(1.0_rt - fraction) * speed;
    }

    // Use the mantle composition outside both bodies.
    auto& a = ambient::ambient_state;
    eos_t s{};
    s.rho = a[URHO];
    s.T = a[UTEMP];
    s.xn[Species::Granite - 1] = 1.0_rt;
    eos(eos_input_rt, s);
    for (int n = 0; n < NumSpec; ++n) {
        a[UFS + n] = s.rho * s.xn[n];
    }
    a[UEINT] = s.rho * s.e;
    a[UEDEN] = a[UEINT];
}
#endif
