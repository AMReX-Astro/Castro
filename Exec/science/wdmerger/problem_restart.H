#ifndef problem_restart_H
#define problem_restart_H

#include <iostream>
#include <fstream>

AMREX_INLINE
void problem_restart (const std::string& checkpoint_dir)
{
    std::ifstream com;
    com.open(checkpoint_dir + "/COM", std::ios::in);

    amrex::Real value{};
    for (int d = 0; d < 3; ++d) {
        com >> value;
        problem::set_center(d, value);
    }

    amrex::Real primary{}, secondary{};
    com >> primary >> secondary;
    problem::set_mass_P(primary);
    problem::set_mass_S(secondary);
    for (int d = 0; d < 3; ++d) {
        com >> primary >> secondary;
        problem::set_com_P(d, primary);
        problem::set_com_S(d, secondary);
    }
    for (int d = 0; d < 3; ++d) {
        com >> primary >> secondary;
        problem::set_vel_P(d, primary);
        problem::set_vel_S(d, secondary);
    }
    com >> primary >> secondary;
    if (!com) {
        amrex::Error("Could not read COM from the checkpoint.");
    }
    problem::set_t_ff_P(primary);
    problem::set_t_ff_S(secondary);

    com.close();



    std::ifstream relaxation;
    relaxation.open(checkpoint_dir + "/Relaxation", std::ios::in);

    if (relaxation.is_open()) {
        int done = 0;
        relaxation >> done;
        problem::set_relaxation_is_done(done);
        relaxation.close();
    }
    else {
        if (problem::problem() == 1) {
            amrex::Error("No Relaxation file found in the checkpoint.");
        }
    }

    std::ifstream radial_damping;
    radial_damping.open(checkpoint_dir + "/RadialDamping", std::ios::in);

    if (radial_damping.is_open()) {
        int done = 0;
        radial_damping >> done;
        problem::set_radial_damping_is_done(done);
        radial_damping.close();
    }
    else {
        if (problem::problem() == 1) {
            amrex::Error("No RadialDamping file found in the checkpoint.");
        }
    }

}

#endif
