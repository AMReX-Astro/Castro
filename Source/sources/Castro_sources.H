#ifndef CASTRO_SOURCES_H
#define CASTRO_SOURCES_H

///
/// Returns true if flag corresponding to source type ``src`` is set.
///
/// @param src      integer, index corresponding to source type
///
    bool source_flag(int src);


///
/// Returns whether any sources are actually applied.
///
    bool apply_sources();

    static int get_output_at_completion();


///
/// Add source terms to ``state``
///
/// @param state    State
/// @param source   Source terms
/// @param dt       timestep
/// @param ng       number of ghost cells
///
    static void apply_source_to_state (amrex::MultiFab& state, const amrex::MultiFab& source, amrex::Real dt, int ng);


///
/// Evaluate full source terms at the requested time
///
/// @param source   MultiFab to save sources to
/// @param state_old   Old state
/// @param state_new   New state
/// @param time     the current simulation time
/// @param dt       the timestep to advance (e.g., go from time to
///                    time + dt)
/// @param apply_to_state   whether to apply the source to state_new
/// @param fill_ghost   fill source ghost cells for tracing or shock detection
///
    void do_sources(
#ifdef MHD
                        amrex::MultiFab& Bx,
                        amrex::MultiFab& By,
                        amrex::MultiFab& Bz,
#endif
                        amrex::MultiFab& source,
                        amrex::MultiFab& state_old, amrex::MultiFab& state_new,
                        amrex::Real time, amrex::Real dt, bool apply_to_state = true,
                        bool fill_ghost = false);


///
/// Evaluate full source terms at the requested time (convenience wrapper for CTU advance)
///
/// @param time     the current simulation time
/// @param dt       the timestep to advance (e.g., go from time to
///                    time + dt)
///
    advance_status do_sources (amrex::Real time, amrex::Real dt, bool old_time = true, bool apply_to_state = true);


///
/// Evaluate a full source at the requested time
///
/// @param src      integer corresponding to source type to construct
/// @param source   MultiFab to save sources to
/// @param state    State data
/// @param time     the current simulation time
/// @param dt       the timestep to advance (e.g., go from time to
///                    time + dt)
///
    void construct_source(int src, amrex::MultiFab& source,
                              amrex::MultiFab& state,
                              amrex::Real time, amrex::Real dt);

///
/// Construct the final source update correction
///
/// @param corrector   MultiFab to save the update correction to
/// @param state_old    Old state
/// @param state_new    New state
/// @param time     the current simulation time
/// @param dt       the timestep to advance (e.g., go from time to
///                    time + dt)
/// @param apply_to_state   whether to apply the source to state_new
///
    // source_old and source_new contain full sources; corrector receives only the correction.
    void do_source_corrector(
#ifdef MHD
                        amrex::MultiFab& Bx,
                        amrex::MultiFab& By,
                        amrex::MultiFab& Bz,
#endif
                        amrex::MultiFab& corrector,
                        amrex::MultiFab& state_old, amrex::MultiFab& state_new,
                        const amrex::MultiFab& source_old, const amrex::MultiFab& source_new,
                        amrex::Real time, amrex::Real dt, bool apply_to_state = true);


///
/// Construct the final source update correction (convenience wrapper for CTU advance)
///
/// @param time     the current simulation time
/// @param dt       the timestep to advance (e.g., go from time to
///                    time + dt)
///
    advance_status do_source_corrector (amrex::Real time, amrex::Real dt);


///
/// Construct a specialized gravity/rotation/sponge/external update.
///
/// @param src          Integer corresponding to type of source to construct
/// @param source       MultiFab to save source to
/// @param state_old    Old state
/// @param state_new    New state
/// @param time         the current simulation time
/// @param dt       t   he timestep to advance (e.g., go from time to
///                    time + dt)
///
    void construct_source_update(int src, amrex::MultiFab& source,
                              amrex::MultiFab& state_old, amrex::MultiFab& state_new,
                              amrex::Real time, amrex::Real dt);


///
/// Evaluate diagnostics quantities describing the effect of an
/// update on the state. The optional parameter local determines
/// whether we want to do this calculation globally over all processes
/// or locally just on this processor. The latter is useful if you
/// are evaluating the contribution from multiple source changes at once
/// and want to amortize the cost of the parallel reductions.
/// Note that the resultant output is volume-weighted.
///
/// @param source   MultiFab containing source
/// @param dt       timestep
/// @param local    boolean, do we want to do this calculation
///                 globally over all processes
///                 or locally just on this processor?
///
    amrex::Vector<amrex::Real> evaluate_source_change(const amrex::MultiFab& source, amrex::Real dt,
                                                      bool local = false);


///
/// Print the change due to a given source term update.
/// We assume here that the input array is lined up with
/// the ``NUM_STATE`` components of ``State_Type`` because we are
/// interested in printing changes to energy, mass, etc.
///
/// @param update       Real Vector of changes
///
    static void print_source_change(const amrex::Vector<amrex::Real>& update);


///
/// For the old-time or new-time sources update, evaluate the change in the state
/// for all source terms, then print the results.
///
/// @param dt       timestep
/// @param is_new   boolean, do we get the new or old state data?
///
    void print_all_source_changes(amrex::Real dt, bool is_new);


///
/// Evaluate the change to the state due to sources and then print it.
///
/// @param source       update to the state
/// @param dt           timestep (will multiply the update)
/// @param source_name  string to associate with this source
///
    void evaluate_and_print_source_change(const amrex::MultiFab& source, amrex::Real dt,
                                          const std::string& source_name);



///
/// Center source terms in time, storing in ``S_new``
///
/// @param S_new    MultiFab to store centered sources in
/// @param src_old  Old source term
/// @param src_new  New source term
/// @param dt       timestep
///
    static void time_center_source_terms (amrex::MultiFab& S_new,
                                          amrex::MultiFab& src_old,
                                          amrex::MultiFab& src_new,
                                          amrex::Real dt = 1.0);

#ifdef SPONGE

///
/// Construct sponge source terms at old timestep
///
/// @param source   MultiFab to save source terms to
/// @param state    Old state
/// @param time     current time
/// @param dt       timestep
///
    static void construct_old_sponge_source(amrex::MultiFab& source, amrex::MultiFab& state,
                                     amrex::Real time, amrex::Real dt);


///
/// Construct sponge source terms at new timestep
///
/// @param source       MultiFab to save source terms to
/// @param state_old    Old state
/// @param state_new    New state
/// @param time         current time
/// @param dt           timestep
///
    void construct_new_sponge_source(amrex::MultiFab& source, const amrex::MultiFab& state_old,
                                     amrex::MultiFab& state_new, amrex::Real time, amrex::Real dt);


///
/// Compute the sponge source given a state
///
/// @param bx           Box to operate over
/// @param state        input state
/// @param source       source incremented with the sponge
/// @param dt           timestep
///
    void apply_sponge(const amrex::Box& bx,
                      amrex::Array4<amrex::Real const> const& state,
                      amrex::Array4<amrex::Real> const& source,
                      amrex::Real dt);

#endif


///
/// Create external source terms at old timestep
///
/// @param source   MultiFab to save source terms to
/// @param state    Old state
/// @param time     current time
/// @param dt       timestep
///
    void construct_old_ext_source(amrex::MultiFab& source, const amrex::MultiFab& state,
                                  amrex::Real time, amrex::Real dt);


///
/// Create external source terms at new timestep
///
/// @param source       MultiFab to save source terms to
/// @param state_old    Old state
/// @param state_new    New state
/// @param time         current time
/// @param dt           timestep
///
    void construct_new_ext_source(amrex::MultiFab& source,
                                  const amrex::MultiFab& state_old, const amrex::MultiFab& state_new,
                                  amrex::Real time, amrex::Real dt);


///
/// Fill ``ext_src`` with external sources
///
/// @param time         current time
/// @param dt           timestep
/// @param state_old    Old state
/// @param state_new    New state
/// @param ext_src      MultiFab to save sources to
///
    void fill_ext_source(const amrex::Real time, const amrex::Real dt,
                         const amrex::MultiFab& state_old, const amrex::MultiFab& state_new,
                         amrex::MultiFab& ext_src);


#ifdef TRUE_SDC
///
/// Construct thermal sources at old timestep
///
/// @param source   MultiFab to save sources to
/// @param state    Old state
/// @param time     current time
/// @param dt       timestep
///
    void construct_old_thermo_source(amrex::MultiFab& source, amrex::MultiFab& state,
                                     amrex::Real time, amrex::Real dt);


///
/// Fill ``ext_src`` with thermal sources
///
/// @param state_in    input state
/// @param thermo_src  MultiFab to fill with sources
///
    void fill_thermo_source(const amrex::MultiFab& state_in, amrex::MultiFab& thermo_src);
#endif

///
/// Construct axisymmetric geometry source at old timestep
///
/// @param source   MultiFab to save sources to
/// @param state    Old state
/// @param time     current time
/// @param dt       timestep
///
    void construct_old_geom_source(amrex::MultiFab& source, const amrex::MultiFab& state,
                                   amrex::Real time, amrex::Real dt);


///
/// Construct axisymmetric geometry source at new timestep
///
/// @param source       MultiFab to save sources to
/// @param state_old    Old state
/// @param state_new    New state
/// @param time         current time
/// @param dt           timestep
///
    void construct_new_geom_source(amrex::MultiFab& source, const amrex::MultiFab& state_old,
                                   const amrex::MultiFab& state_new, amrex::Real time, amrex::Real dt);


///
/// Fill ``ext_src`` with 2D cylindrical R-Z geometry sources
///
/// @param time     current time
/// @param dt       timestep
/// @param S        state
/// @param ext_src  MultiFab to fill with sources
///
    void fill_RZ_geom_source(amrex::Real time, amrex::Real dt,
                             const amrex::MultiFab& cons_state, amrex::MultiFab& geom_src);


///
/// Fill ``ext_src`` with 2D spherical R-Theta geometry sources
///
/// @param time     current time
/// @param dt       timestep
/// @param S        state
/// @param ext_src  MultiFab to fill with sources
///
    void fill_RTheta_geom_source(amrex::Real time, amrex::Real dt,
                                 const amrex::MultiFab& cons_state, amrex::MultiFab& geom_src);


///
/// Perform all operations that occur prior to computing the predictor sources
/// and the hydro advance.
///
/// @param time     current time
/// @param dt       timestep
///

    advance_status pre_advance_operators (amrex::Real time, amrex::Real dt);

///
/// Perform all operations that occur after computing the predictor sources
/// but before the hydro advance.
///
/// @param time     current time
/// @param dt       timestep
///

    advance_status pre_hydro_operators (amrex::Real time, amrex::Real dt);


///
/// Perform all operations that occur after the hydro source
/// but before the corrector sources.
///
/// @param time     current time
/// @param dt       timestep
///

    advance_status post_hydro_operators (amrex::Real time, amrex::Real dt);


///
/// Perform all operations that occur after the corrector sources.
///
/// @param time     current time
/// @param dt       timestep
///

    advance_status post_advance_operators (amrex::Real time, amrex::Real dt);

#endif
