#ifndef problem_initialize_H
#define problem_initialize_H

#include <AMReX_ParmParse.H>
#include <ambient.H>
#include <castro_params.H>
#include <initial_model.H>
#include <eos.H>
#include <prob_parameters.H>

namespace giant_impact {

AMREX_INLINE
void build_models (models_t& models)
{
    auto& target = models.target;
    auto& impactor = models.impactor;
    constexpr Real mass = 5.9722e27_rt;
    constexpr Real fraction = 0.1_rt;
    build_model(target, (1.0_rt - fraction) * mass);
    target.y = 0.0_rt;
    target.vx = 0.0_rt;
    target.vy = 0.0_rt;
    if (problem::binary) {
        build_model(impactor, fraction * mass);

        // On a parabolic orbit v(r) = sqrt(2 G M / r). Conserve the
        // specific angular momentum R v(R) sin(theta) from contact at R
        // back to the initial separation. Choose angular momentum along +z.
        const Real contact = target.mantle.radius() + impactor.mantle.radius();
        const Real separation = problem::separation * contact;
        const Real speed = std::sqrt(2.0_rt * C::Gconst * mass / separation);
        const Real theta = problem::impact_angle * M_PI / 180.0_rt;
        const Real sin_initial = std::sin(theta) * std::sqrt(contact / separation);
        const Real transverse = speed * sin_initial;
        const Real inward = speed * std::sqrt(1.0_rt - sin_initial * sin_initial);

        target.y = -fraction * separation;
        impactor.y = (1.0_rt - fraction) * separation;
        target.vx = fraction * transverse;
        target.vy = fraction * inward;
        impactor.vx = -(1.0_rt - fraction) * transverse;
        impactor.vy = -(1.0_rt - fraction) * inward;
    }
}

} // namespace giant_impact

AMREX_INLINE
void problem_initialize ()
{
    if (problem::nsub < 1 || (problem::binary && problem::separation < 1.0_rt)) {
        amrex::Abort("giant_impact requires nsub >= 1 and non-overlapping bodies");
    }

    if (problem::impact_angle < 0.0_rt || problem::impact_angle > 90.0_rt) {
        amrex::Abort("giant_impact requires an impact angle between 0 and 90 degrees");
    }
#if AMREX_SPACEDIM == 2
    if (problem::impact_angle != 0.0_rt) {
        amrex::Abort("Axisymmetric giant impacts must be head-on");
    }
#endif

    using namespace giant_impact;

    // Castro raises the floor using an equal-mass mixture at small_dens
    // and small_temp. Pure forsterite can have a lower vapor pressure.
    amrex::Real pressure_floor{};
    amrex::ParmParse pp("castro");
    if (pp.query("small_pres", pressure_floor) && pressure_floor > 0.0_rt) {
        castro::set_small_pres(pressure_floor);
    }

    // Center the gravity multipole expansion on the barycenter, including
    // when the orbital plane is a symmetry boundary.
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        problem::center[d] = 0.0_rt;
    }

    model_storage::initialize(build_models);

    // Use the mantle composition outside both bodies.
    auto& a = ambient::ambient_state;
    eos_t s{};
    s.rho = a[URHO];
    s.T = a[UTEMP];
    s.xn[Species::Fo - 1] = 1.0_rt;
    eos(eos_input_rt, s);
    for (int n = 0; n < NumSpec; ++n) {
        a[UFS + n] = s.rho * s.xn[n];
    }
    a[UEINT] = s.rho * s.e;
    a[UEDEN] = a[UEINT];
}
#endif
