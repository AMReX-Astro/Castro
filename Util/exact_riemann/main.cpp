#include <iostream>
#include <iomanip>
#include <cstring>
#include <fstream>
#include <vector>

#include <AMReX_ParmParse.H>

#include <extern_parameters.H>
#include <prob_parameters.H>
#include <eos.H>
#include <network.H>

#include <exact_riemann.H>

#include <castro_params.H>

int main(int argc, char *argv[]) {

    amrex::Initialize(argc, argv);

    std::cout << "starting the exact Riemann solver..." << std::endl;

    // initialize the Castro runtime parameters

    amrex::ParmParse pp("castro");
#include <castro_queries.H>

    // initialize the external runtime parameters in C++

    init_prob_parameters();

    init_extern_parameters();

    // now initialize the C++ Microphysics
#ifdef REACTIONS
    network_init();
#endif

    amrex::Real min_temp = castro::small_temp();
    amrex::Real min_dens = castro::small_dens();
    eos_init(min_temp, min_dens);
    castro::set_small_temp(min_temp);
    castro::set_small_dens(min_dens);

    exact_riemann();

}
