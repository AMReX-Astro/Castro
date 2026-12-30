#include <fstream>
#include <iomanip>
#include <vector>
#include <algorithm>
#include <string>
#include <Castro.H>

#include <particles_params.H>


using namespace amrex;

#ifdef AMREX_PARTICLES

std::unique_ptr<AmrTracerParticleContainer> Castro::TracerPC;

namespace {
    std::vector<int>  timestamp_indices;
    //
    const std::string chk_tracer_particle_file("Tracer");
}

void
Castro::read_particle_params ()
{

    if (!castro::do_tracer_particles() || particles::timestamp_dir().empty()) {
        return;
    }

    if (ParallelDescriptor::IOProcessor()) {
        if (!amrex::UtilCreateDirectory(particles::timestamp_dir(), 0755)) {
            amrex::CreateDirectoryFailed(particles::timestamp_dir());
        }

        const auto filename = particles::timestamp_dir() + "/HEADER";
        if (!amrex::FileExists(filename)) {
            std::ofstream header(filename);
            header << "part-ID\norigin-CPU\n"
                   AMREX_D_TERM(<< "x\n", << "y\n", << "z\n")
                   << "time\n"
                   AMREX_D_TERM(<< "vx\n", << "vy\n", << "vz\n");
            if (particles::timestamp_density()) {
                header << "density\n";
            }
            if (particles::timestamp_temperature()) {
                header << "temperature\n";
            }
            header.close();
            if (!header) {
                amrex::FileOpenFailed(filename);
            }
        }
    }
    //
    // Force other processors to wait till directory is built.
    //
    ParallelDescriptor::Barrier();
}

void
Castro::init_particles ()
{
    BL_PROFILE("Castro::init_particles()");

    if (level > 0)
        return;

    if (castro::do_tracer_particles())
    {
        BL_ASSERT(TracerPC == nullptr);

        TracerPC = std::make_unique<AmrTracerParticleContainer>(parent);

        TracerPC->SetVerbose(particles::particle_verbose());

        if (! particles::particle_init_file().empty())
        {
            TracerPC->InitFromAsciiFile(particles::particle_init_file(),0);
        }
    }
}

void
Castro::ParticleCheckPoint(const std::string& dir)
{
    if (level == 0)
    {
        if (TracerPC)
            TracerPC->Checkpoint(dir, chk_tracer_particle_file);
    }
}

void
Castro::ParticlePlotFile(const std::string& dir)
{
    if (level == 0)
    {
      //  We call TracerPC->Checkpoint instead of TracerPC->WritePlotFile
      //  so that the particle ids also get written out.
        if (TracerPC)
            TracerPC->Checkpoint(dir, chk_tracer_particle_file);
    }
}

void
Castro::ParticlePostRestart (const std::string& restart_file)
{
    if (level == 0)
    {
        if (castro::do_tracer_particles())
        {
            BL_ASSERT(TracerPC == nullptr);

            TracerPC = std::make_unique<AmrTracerParticleContainer>(parent);

            TracerPC->SetVerbose(particles::particle_verbose());
            //
            // We want to be able to add new particles on a restart.
            // As well as the ability to write the particles out to an ascii file.
            //
            if (!particles::restart_from_nonparticle_chkfile())
            {
                TracerPC->Restart(parent->theRestartFile(), chk_tracer_particle_file);
            }

            if (!particles::particle_restart_file().empty())
            {
                TracerPC->InitFromAsciiFile(particles::particle_restart_file(),0);
            }

            if (!particles::particle_output_file().empty())
            {
                TracerPC->WriteAsciiFile(particles::particle_output_file());
            }
        }
    }
}

std::unique_ptr<MultiFab>
Castro::ParticleDerive(const std::string& name,
                       Real               time,
                       int                ngrow)
{
    BL_PROFILE("Castro::ParticleDerive()");

  if (TracerPC && name == "particle_count")
  {
      auto derive_dat = new MultiFab(grids,dmap,1,0);
      MultiFab    temp_dat(grids,dmap,1,0);
      temp_dat.setVal(0);
      TracerPC->Increment(temp_dat,level);
      MultiFab::Copy(*derive_dat,temp_dat,0,0,1,0);
      return std::unique_ptr<MultiFab>(derive_dat);
  }
  else if (TracerPC && name == "total_particle_count")
  {
      //
      // We want the total particle count at this level or higher.
      //
      auto derive_dat = ParticleDerive("particle_count",time,ngrow);

      IntVect trr(AMREX_D_DECL(1,1,1));

      for (int lev = level+1; lev <= parent->finestLevel(); lev++)
      {
          BoxArray ba = parent->boxArray(lev);
          const DistributionMapping& dm = parent->DistributionMap(lev);

          MultiFab temp_dat(ba,dm,1,0);

          trr *= parent->refRatio(lev-1);

          ba.coarsen(trr);

          MultiFab ctemp_dat(ba,dm,1,0);

          temp_dat.setVal(0);
          ctemp_dat.setVal(0);

          TracerPC->Increment(temp_dat,lev);

          for (MFIter mfi(temp_dat); mfi.isValid(); ++mfi)
          {
              const FArrayBox& ffab =  temp_dat[mfi];
              FArrayBox&       cfab = ctemp_dat[mfi];
              const Box&       fbx  = ffab.box();

              BL_ASSERT(cfab.box() == amrex::coarsen(fbx,trr));

              for (IntVect p = fbx.smallEnd(); p <= fbx.bigEnd(); fbx.next(p))
              {
                  const Real val = ffab(p);
                  if (val > 0)
                      cfab(amrex::coarsen(p,trr)) += val;
              }
          }

          temp_dat.clear();

          MultiFab dat(grids,dmap,1,0);
          dat.setVal(0);
          dat.copy(ctemp_dat);

          MultiFab::Add(*derive_dat,dat,0,0,1,0);
      }

      return derive_dat;
  }
  else
  {
     return AmrLevel::derive(name,time,ngrow);
  }
}

void
Castro::TimestampParticles (int ngrow)
{
    static bool first = true;
    static int imax = -1;
    if (first)
    {
        first = false;

        // have to do it here, not in read_particle_params, because Density, ..., are set after
        // read_particle_params is called.
        if (particles::timestamp_density()) {
            timestamp_indices.push_back(URHO);
            std::cout << "Density = " << URHO << std::endl;
        }
        if (particles::timestamp_temperature()) {
            timestamp_indices.push_back(UTEMP);
            std::cout << "Temp = " << UTEMP << std::endl;
        }

        if (!timestamp_indices.empty()) {
            imax = *(std::max_element(timestamp_indices.begin(), timestamp_indices.end()));
        }
    }

    if ( TracerPC && !particles::timestamp_dir().empty())
    {
        std::string basename = particles::timestamp_dir();

        if (basename[basename.length()-1] != '/') basename += '/';

        basename += "Timestamp";

        int finest_level = parent->finestLevel();
        Real time        = state[State_Type].curTime();

        for (int lev = level; lev <= finest_level; lev++)
        {
            if (TracerPC->NumberOfParticlesAtLevel(lev) <= 0) continue;

            MultiFab& S_new = parent->getLevel(lev).get_new_data(State_Type);

            if (imax >= 0) {  // FillPatchIterator will fail otherwise
                int ng = (lev == level) ? ngrow : 1;
                FillPatchIterator fpi(parent->getLevel(lev), S_new,
                                      ng, time, State_Type, 0, imax+1);
                const MultiFab& S = fpi.get_mf();
                TracerPC->Timestamp(basename, S    , lev, time, timestamp_indices);
            } else {
                TracerPC->Timestamp(basename, S_new, lev, time, timestamp_indices);
            }
        }
    }
}

#endif

void
Castro::advance_particles(int iteration, Real time, Real dt)
{
    if (TracerPC)
    {
        int ng = iteration;
        Real t = time + 0.5*dt;

        MultiFab Ucc(grids,dmap,AMREX_SPACEDIM,ng); // cell centered velocity

        {
            FillPatchIterator fpi(*this, Ucc, ng, t, State_Type, URHO, AMREX_SPACEDIM+1);
            const MultiFab& S = fpi.get_mf();

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(Ucc, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const Box& bx = mfi.growntilebox();
                auto const state_arr = S.const_array(mfi);
                auto const vel = Ucc.array(mfi);

                amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    const Real rho_inv = 1.0_rt / state_arr(i,j,k,URHO);
                    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
                        vel(i,j,k,dir) = state_arr(i,j,k,UMX+dir) * rho_inv;
                    }
                });
            }
        }

        TracerPC->AdvectWithUcc(Ucc, level, dt);
    }
}
