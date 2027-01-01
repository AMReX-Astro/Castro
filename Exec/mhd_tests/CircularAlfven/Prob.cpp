#include <Castro.H>
#include <problem_initialize_state_data.H>
#include <problem_initialize_mhd_data.H>

using namespace amrex;

#ifdef DO_PROBLEM_POST_SIMULATION
void Castro::problem_post_simulation (Vector<std::unique_ptr<AmrLevel> >& amr_level)
{
    // MHD is single-level. Evaluate the wave at the actual stopping time.
    auto& castro = dynamic_cast<Castro&>(*amr_level[0]);
    const Real time = castro.get_state_data(State_Type).curTime();
    const auto geomdata = castro.geom.data();
    const auto& S = castro.get_new_data(State_Type);

    const Real knorm = std::sqrt(problem::k_x() * problem::k_x() +
                                 problem::k_y() * problem::k_y() +
                                 problem::k_z() * problem::k_z());
    const Real va = problem::B_0() / std::sqrt(problem::rho_0());
    const Real phase_shift = knorm * va * time;  // cycles

    MultiFab error(S.boxArray(), S.DistributionMap(), 6, 0);

    for (MFIter mfi(error, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto state = S.const_array(mfi);
        const auto err = error.array(mfi);
        const GpuArray<Array4<Real const>, 3> B = {
            castro.get_new_data(Mag_Type_x).const_array(mfi),
            castro.get_new_data(Mag_Type_y).const_array(mfi),
            castro.get_new_data(Mag_Type_z).const_array(mfi)};

        amrex::ParallelFor(mfi.tilebox(),
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const auto vel = alfven_velocity(i, j, k, geomdata, phase_shift);
            for (int d = 0; d < 3; ++d) {
                err(i,j,k,d) = state(i,j,k,UMX+d) / state(i,j,k,URHO) - vel[d];

                // Count each periodic face once by taking the low face of each cell.
                err(i,j,k,3+d) = B[d](i,j,k) - alfven_face_field(i, j, k, d, geomdata, phase_shift);
            }
        });
    }

    const Real ncells = static_cast<Real>(castro.geom.Domain().numPts());
    const char* names[] = {"x_velocity", "y_velocity", "z_velocity", "B_x", "B_y", "B_z"};
    const std::string stars(78, '*');
    amrex::Print() << stars << "\n"
                   << " CircularAlfven errors against the analytic solution at t = " << time << "\n";
    for (int n = 0; n < error.nComp(); ++n) {
        const Real L1 = error.norm1(n) / ncells;
        const Real L2 = error.norm2(n) / std::sqrt(ncells);
        const Real Linf = error.norm0(n);
        amrex::Print() << " " << names[n] << "  L-1 = " << L1
                       << "  L-2 = " << L2 << "  L-inf = " << Linf << "\n";
    }
    amrex::Print() << stars << "\n";
}
#endif
