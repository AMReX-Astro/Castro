#ifndef problem_post_scf_H
#define problem_post_scf_H

/// Run the usual initialization diagnostics on the relaxed state.
inline void problem_post_scf (Castro& base, int, const scf::Centers&, int count,
                              Real, Real, Real, Real, Real, Real, Real)
{
    if (count != 2) {
        amrex::Abort("wdmerger requires two disconnected SCF regions on the base grid");
    }
    base.problem_post_timestep();
}
#endif
