#include <Castro.H>

#if defined(GRAVITY) && defined(ROTATION)
#include <scf_fixed_point.H>

void Castro::scf_relaxation()
{
    AMREX_ASSERT(level == 0);
    if (!do_grav || !gravity || gravity->get_gravity_type() != "PoissonGrav") {
        amrex::Abort("SCF requires castro.do_grav = 1 and gravity.gravity_type = PoissonGrav");
    }

    do_hscf_solve();
}

void Castro::do_hscf_solve()
{
    auto regions = scf::initialize_regions(*this, *parent);
    scf::fixed_point::solve(*this, *parent, *gravity, regions);
    scf::check_surface(Geom(), regions);
    scf::update_gravity(*this, *gravity, parent->finestLevel());
    amrex::Print() << "  Relaxation completed!\n";
}
#endif
