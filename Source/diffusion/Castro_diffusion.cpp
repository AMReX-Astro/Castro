
#include <Castro.H>

#include <diffusion_util.H>
#include <AMReX_BoxList.H>

using std::string;

#include <Diffusion.H>

void
Castro::construct_old_diff_source(MultiFab& source, MultiFab& state_in, Real time, Real dt, int ng)
{
    BL_PROFILE("Castro::construct_old_diff_source()");

    amrex::ignore_unused(dt);

    const Real strt_time = ParallelDescriptor::second();

    // Compute valid-cell sources with the selected direct or MLMG operator.
    // The extra ghost construction below leaves these values unchanged.
    MultiFab TempDiffTerm(grids, dmap, 1, 0);

    add_temp_diffusion_to_source(source, state_in, TempDiffTerm, time);

    if (diffuse_temp && ng > 0) {
        // do_old_sources() requests ng source ghosts when recomputation is
        // enabled. Evaluate the full old-time diffusion source here: temporal
        // interpolation of Source_Type would mix a full old source with a
        // new-time corrector, which represents a different quantity.
        //
        // state_in is Sborder, already filled and cleaned at this fine-level
        // time. Each source cell needs temperature and conductivity one cell
        // farther out to form its face fluxes. Thus ng source ghosts require
        // at least ng + 1 state ghosts (normally three and four in CTU).
        AMREX_ALWAYS_ASSERT(source.nGrow() >= ng);
        AMREX_ALWAYS_ASSERT(state_in.nGrow() >= ng + 1);

#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
        for (MFIter mfi(source, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const Box bx = mfi.growntilebox(ng);
            // Subtract the whole valid grid box, including other tiles, so
            // only ghost cells receive the additional diffusion source.
            const BoxList ghost_boxes = amrex::boxDiff(bx, mfi.validbox());
            if (ghost_boxes.isEmpty()) {
                continue;
            }
            const Box state_box = amrex::grow(bx, 1);

            FArrayBox temperature(state_box, 1, The_Async_Arena());
            FArrayBox conductivity_cc(state_box, 1, The_Async_Arena());
            FArrayBox diff_term(bx, 1, The_Async_Arena());
            // The shared divergence routine accumulates into this buffer.
            diff_term.setVal<RunOn::Device>(0.0_rt);

            // Use the same filled state for temperature and cell-centered
            // conductivity, including its density, energy, and composition.
            auto const u = state_in.const_array(mfi);
            auto const temp = temperature.array();
            amrex::ParallelFor(state_box,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                temp(i,j,k) = u(i,j,k,UTEMP);
            });
            fill_temp_cond(state_box, u, conductivity_cc.array());

            // Average conductivity to the two faces of each source cell,
            // using the same averaging as the valid-cell diffusion operator.
            Array<FArrayBox, AMREX_SPACEDIM> conductivity_face;
            GpuArray<Array4<Real const>, AMREX_SPACEDIM> face_arrays;
            for (int idir = 0; idir < AMREX_SPACEDIM; ++idir) {
                const Box faces = amrex::surroundingNodes(bx, idir);
                conductivity_face[idir] = FArrayBox(faces, 1, The_Async_Arena());
                fill_temp_cond_face(faces, idir, conductivity_cc.const_array(),
                                    conductivity_face[idir].array());
                face_arrays[idir] = conductivity_face[idir].const_array();
            }

            auto const diff = diff_term.array();
            auto const src = source.array(mfi);
            for (const Box& ghost_box : ghost_boxes) {
                // Extend div(k grad T) onto the filled state ghosts. This
                // centered stencil supplies source ghosts even when MLMG is
                // selected: MLMG still handles valid cells and their boundary
                // treatment, and is not applied outside the valid grid box.
                apply_temp_diffusion_operator(ghost_box, geom, temperature.const_array(),
                                               face_arrays, diff);
                // Heat conduction supplies the same volumetric energy rate
                // to internal and total energy. Add it to any gravity/rotation
                // contributions already present in these source ghosts.
                amrex::ParallelFor(ghost_box,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    src(i,j,k,UEDEN) += diff(i,j,k);
                    src(i,j,k,UEINT) += diff(i,j,k);
                });
            }
        }
    }

    if (verbose > 1)
    {
        const int IOProc = ParallelDescriptor::IOProcessorNumber();
        amrex::Real run_time = ParallelDescriptor::second() - strt_time;
        amrex::Real llevel = level;
#ifdef BL_LAZY
        Lazy::QueueReduction( [=] () mutable {
#endif
        ParallelDescriptor::ReduceRealMax(run_time,IOProc);

        amrex::Print() << "Castro::construct_old_diff_source() time = " << run_time
                       << " on level " << llevel << "\n" << "\n";
#ifdef BL_LAZY
        });
#endif
    }
}

void
Castro::construct_new_diff_source(MultiFab& source, MultiFab& state_old, MultiFab& state_new, Real time, Real dt)
{
    BL_PROFILE("Castro::construct_new_diff_source()");

    const Real strt_time = ParallelDescriptor::second();

    MultiFab TempDiffTerm(grids, dmap, 1, 0);

    Real mult_factor = 0.5;

    add_temp_diffusion_to_source(source, state_new, TempDiffTerm, time, mult_factor);

    // Store the corrector, (D_new - D_old)/2, since the full old source
    // was already applied. This is not the instantaneous new-time source
    // and must not be used as that endpoint in a source ghost interpolation.

    mult_factor = -0.5;
    Real old_time = time - dt;

    add_temp_diffusion_to_source(source, state_old, TempDiffTerm, old_time, mult_factor);

    if (verbose > 1)
    {
        const int IOProc = ParallelDescriptor::IOProcessorNumber();
        amrex::Real run_time = ParallelDescriptor::second() - strt_time;
        amrex::Real llevel = level;

#ifdef BL_LAZY
        Lazy::QueueReduction( [=] () mutable {
#endif
        ParallelDescriptor::ReduceRealMax(run_time,IOProc);

        amrex::Print() << "Castro::construct_new_diff_source() time = " << run_time
                       << " on level " << llevel << "\n" << "\n";
#ifdef BL_LAZY
        });
#endif
    }
}

// **********************************************************************************************

void
Castro::add_temp_diffusion_to_source (MultiFab& ext_src, MultiFab& state_in, MultiFab& DiffTerm, Real t, Real mult_factor)
{
    BL_PROFILE("Castro::add_temp_diffusion_to_sources()");

    // Define an explicit temperature update.
    DiffTerm.setVal(0.);
    if (diffuse_temp == 1) {
        getTempDiffusionTerm(t, state_in, DiffTerm);
    }

    if (diffuse_temp == 1) {
       MultiFab::Saxpy(ext_src,mult_factor,DiffTerm,0,UEDEN,1,0);  // NOLINT(readability-suspicious-call-argument)
       MultiFab::Saxpy(ext_src,mult_factor,DiffTerm,0,UEINT,1,0);  // NOLINT(readability-suspicious-call-argument)
    }
}


void
Castro::getTempDiffusionTerm (Real time, MultiFab& state_in, MultiFab& TempDiffTerm)
{
    BL_PROFILE("Castro::getTempDiffusionTerm()");

   // This path computes valid-cell diffusion, with the selected operator's
   // existing coarse-fine and physical boundary treatment. Old-time source
   // ghosts are constructed separately in construct_old_diff_source().

   // Fill coefficients at this level.
   Vector<std::unique_ptr<MultiFab> > coeffs(AMREX_SPACEDIM);
   for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
       coeffs[dir] = std::make_unique<MultiFab>(getEdgeBoxArray(dir), dmap, 1, 0);
   }

   // Fill temperature at this level.
   MultiFab Temperature(grids, dmap, 1, 1);

   {
       FillPatchIterator fpi(*this, state_in, 1, time, State_Type, 0, NUM_STATE);
       MultiFab& grown_state = fpi.get_mf();

       MultiFab::Copy(Temperature, grown_state, UTEMP, 0, 1, 1);

#ifdef _OPENMP
#pragma omp parallel
#endif
       {
           FArrayBox coeff_cc(The_Async_Arena());;

           for (MFIter mfi(grown_state, TilingIfNotGPU()); mfi.isValid(); ++mfi)
           {

               const Box& bx = mfi.tilebox();

               // Create an array for storing cell-centered conductivity data.
               // It needs to have a ghost zone for the next step.

               const Box& obx = amrex::grow(bx, 1);
               coeff_cc.resize(obx, 1);

               Array4<Real> const coeff_arr = coeff_cc.array();
               Array4<Real const> const U_arr = grown_state.array(mfi);

               fill_temp_cond(obx, U_arr, coeff_arr);

               for (int idir = 0; idir < AMREX_SPACEDIM; ++idir) {

                   const Box& nbx = amrex::surroundingNodes(bx, idir);

                   Array4<Real> const edge_coeff_arr = (*coeffs[idir]).array(mfi);

                   fill_temp_cond_face(nbx, idir, coeff_arr, edge_coeff_arr);
               }
           }
       }

   }

   MultiFab CrseTemp;

   if (diffuse_use_amrex_mlmg) {

       if (level > 0) {
           // Fill temperature at next coarser level, if it exists.
           const BoxArray& crse_grids = getLevel(level-1).boxArray();
           const DistributionMapping& crse_dmap = getLevel(level-1).DistributionMap();
           CrseTemp.define(crse_grids,crse_dmap,1,1);
           FillPatch(getLevel(level-1),CrseTemp,1,time,State_Type,UTEMP,1);
       }

       // Evaluates ∇ ⋅(k_th ∇T) using AMReX
       diffusion->applyop(level, Temperature, CrseTemp, TempDiffTerm, coeffs);

   } else {
       // Evaluates ∇ ⋅(k_th ∇T) without using AMReX
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
       for (MFIter mfi(Temperature, TilingIfNotGPU()); mfi.isValid(); ++mfi)
       {
           GpuArray<Array4<Real const>, AMREX_SPACEDIM> face_arrays;
           for (int idir = 0; idir < AMREX_SPACEDIM; ++idir) {
               face_arrays[idir] = coeffs[idir]->const_array(mfi);
           }
           apply_temp_diffusion_operator(mfi.tilebox(), geom, Temperature.const_array(mfi),
                                          face_arrays, TempDiffTerm.array(mfi));
       }
   }
}
