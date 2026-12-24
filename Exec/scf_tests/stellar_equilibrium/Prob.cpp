#include <Castro.H>
#include <scf_diagnostics.H>
#include <stellar_data.H>

using namespace amrex;

AMREX_GPU_MANAGED int problem::nstars;
AMREX_GPU_MANAGED amrex::Real* problem::mass;
AMREX_GPU_MANAGED amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> problem::base_dx{};
AMREX_GPU_MANAGED amrex::Real* problem::scale;
AMREX_GPU_MANAGED scf::Position* problem::initial_centers;

namespace {

    struct spherical_model {
        Real radius;
        Real mass;
    };

    /// Compute the spherical reference mass and radius at the measured central density.
    spherical_model scf_reference (Real rho_c)
    {
        constexpr Real pi = std::numbers::pi_v<Real>;

        eos_t state;
        state.T = problem::temperature;
        state.rho = rho_c;
        for (int n = 0; n < NumSpec; ++n) {
            state.xn[n] = 1.0_rt / NumSpec;
        }
        eos(eos_input_rt, state);

        if (eos_name == "polytrope") {
            // The n = 1 Lane-Emden solution is rho = rho_c sin(xi)/xi.
            if (std::abs(state.dpdr * rho_c / state.p - 2.0_rt) > 1.e-10_rt) {
                amrex::Abort("The analytic SCF test requires polytrope_gamma = 2");
            }
            const Real K = state.p / (rho_c * rho_c);
            const Real R = std::sqrt(pi * K / (2.0_rt * C::Gconst));
            return {R, 4.0_rt * rho_c * R * R * R / pi};
        }

        // Integrate dP/dr = -G m rho/r^2 and dm/dr = 4 pi r^2 rho.
        // Using x = sqrt(log(rho_c/rho)) puts the surface at a known
        // endpoint and makes r linear in x near the center.
        const Real xmax = std::sqrt(std::log(rho_c / problem::ambient_dens));
        constexpr int nsteps = 4096;
        const Real dx = xmax / nsteps;
        const Real r0 = dx * std::sqrt(3.0_rt * state.dpdr / (2.0_rt * pi * C::Gconst * rho_c));
        spherical_model y{r0, 4.0_rt * pi * rho_c * r0 * r0 * r0 / 3.0_rt};

        auto rhs = [&] (Real x, spherical_model z) -> spherical_model {
            state.rho = rho_c * std::exp(-x*x);
            eos(eos_input_rt, state);
            const Real drdx = 2.0_rt * x * state.dpdr * z.radius * z.radius / (C::Gconst * z.mass);
            return {drdx, 4.0_rt * pi * z.radius * z.radius * state.rho * drdx};
        };

        for (int i = 1; i < nsteps; ++i) {
            const Real x = i * dx;
            auto step = [&] (Real h, spherical_model k) -> spherical_model {
                return {y.radius + h * k.radius, y.mass + h * k.mass};
            };
            const auto k1 = rhs(x, y);
            const auto k2 = rhs(x + dx/2, step(dx/2, k1));
            const auto k3 = rhs(x + dx/2, step(dx/2, k2));
            const auto k4 = rhs(x + dx, step(dx, k3));
            y.radius += dx/6 * (k1.radius + 2*k2.radius + 2*k3.radius + k4.radius);
            y.mass += dx/6 * (k1.mass + 2*k2.mass + 2*k3.mass + k4.mass);
        }
        return y;
    }

    /// Integrate the net force in the rotating frame independently of the SCF corrections.
    void check_orbits (Castro& base, int finest, const scf::Position* centers, Real tol)
    {
        const Real omega2 = amrex::Math::powi<2>(get_omega());
        const int axis = castro::rot_axis - 1;
        const int count = problem::nstars;
        Vector<int> matched(count, 0);
        for (int n = 0; n < count; ++n) {
            ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum> sums;
            ReduceData<Real, Real, Real, Real> data(sums);
            using Tuple = typename decltype(data)::Type;
            for (int lev = 0; lev <= finest; ++lev) {
                auto& level = base.getLevel(lev);
                const auto gd = level.Geom().data();
                const auto& state = level.get_new_data(State_Type);
                const auto& gravity = level.get_new_data(Gravity_Type);
                const MultiFab* mask = lev < finest ? &base.getLevel(lev+1).build_fine_mask() : nullptr;
                for (MFIter mfi(state, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                    const auto s = state.const_array(mfi);
                    const auto g = gravity.const_array(mfi);
                    const auto valid = mask ? mask->const_array(mfi) : Array4<const Real>{};
                    sums.eval(mfi.tilebox(), data,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) -> Tuple {
                        GpuArray<Real, 3> r{};
                        position(i, j, k, gd, r);
                        for (int d = 0; d < 3; ++d) {
                            r[d] -= problem::center[d];
                        }
                        if ((valid && !valid(i,j,k)) || scf::nearest_star(r, centers, count) != n) {
                            return {0.0_rt, 0.0_rt, 0.0_rt, 0.0_rt};
                        }
                        const Real dm = (s(i,j,k,URHO) - problem::ambient_dens) * geometry_util::volume(i,j,k,gd);
                        r[axis] = 0.0_rt;
                        return {dm, dm * (g(i,j,k,0) + omega2 * r[0]),
                                    dm * (g(i,j,k,1) + omega2 * r[1]),
                                    dm * (g(i,j,k,2) + omega2 * r[2])};
                    });
                }
            }

            const auto result = data.value();
            Real totals[] = {amrex::get<0>(result), amrex::get<1>(result), amrex::get<2>(result), amrex::get<3>(result)};
            ParallelDescriptor::ReduceRealSum(totals, 4);
            const scf::Position force(totals[1], totals[2], totals[3]);
            const Real error = force.vectorLength() / (totals[0] * omega2 * centers[n].vectorLength());
            Print() << "Star " << n+1 << " center (cm) = " << centers[n] << " relative force error = " << error << "\n";
            const int seed = scf::nearest_star(centers[n], problem::initial_centers, count);
            if (matched[seed]) {
                amrex::Abort("Two relaxed regions match the same initial star");
            }
            matched[seed] = true;
            if (!(std::abs(totals[0] / problem::mass[seed] - 1.0_rt) < castro::scf_relax_tol && error < tol)) {
                amrex::Abort("SCF failed the component mass or orbital force check");
            }
        }
    }
}

void Castro::problem_post_init()
{
    if (!castro::do_scf_initial_model) {
        return;
    }

    // Measure the relaxed state independently of the iteration history.
    constexpr Real tol = 0.01_rt;
    const int finest = parent->finestLevel();
    const auto regions = scf::initialize_regions(*this, *parent);
    if (regions.size() != problem::nstars) {
        amrex::Abort("SCF did not recover all the initial stars. Check the base grid resolution.");
    }
    const auto model = scf::measure_equilibrium(*this, finest, regions);
    if (!(model.potential < 0.0_rt && model.virial < tol)) {
        amrex::Abort("SCF equilibrium failed the virial check");
    }

    if (problem::nstars > 1) {
        const auto centers = scf::region_centers(regions);
        check_orbits(*this, finest, centers.data(), tol);
        return;
    }

    const Real mass = model.mass;
    if (!(std::abs(mass / problem::mass[0] - 1.0_rt) < castro::scf_relax_tol)) {
        amrex::Abort("SCF missed the requested stellar mass");
    }
    if (castro::do_rotation) {
        Real rho_phi = 0.0_rt;
        for (int lev = 0; lev <= finest; ++lev) {
            auto& cs = getLevel(lev);
            rho_phi += cs.volProductSum(cs.get_new_data(State_Type),
                                        cs.get_new_data(PhiGrav_Type), URHO, 0);
        }
        if (!(castro::rotational_period > 0.0_rt && model.kinetic > 0.0_rt &&
              std::abs(rho_phi / (2.0_rt * model.potential) - 1.0_rt) < 1.e-7_rt)) {
            amrex::Abort("SCF rotating equilibrium failed the energy check");
        }
        return;
    }

    if (model.kinetic != 0.0_rt) {
        amrex::Abort("Stationary SCF model has nonzero rotational kinetic energy");
    }

    // For a sphere H_c + Phi_c = Phi(R) = -GM/R. Use the central
    // density and potential on the final hierarchy to infer the radius.
    auto core = regions[0].surface;
    Real phi_c = 0.0_rt;
    for (int lev = 0; lev <= finest; ++lev) {
        auto& cs = getLevel(lev);
        core.rho = std::max(core.rho, cs.get_new_data(State_Type).max(URHO));
        phi_c = std::min(phi_c, cs.get_new_data(PhiGrav_Type).min(0));
    }
    eos(eos_input_rt, core);
    const Real H_c = scf::Barotrope(regions[0].surface).enthalpy(core);
    const Real radius = -C::Gconst * mass / (H_c + phi_c);
    const auto ref = scf_reference(core.rho);
    const Real radius_error = std::abs(radius / ref.radius - 1.0_rt);
    const Real mass_error = std::abs(mass / ref.mass - 1.0_rt);
    Print() << "   Reference radius (cm): " << ref.radius << "\n"
            << "   Reference mass (solar masses): " << ref.mass / C::M_solar << "\n"
            << "   Relative radius error: " << radius_error << "\n"
            << "   Relative reference mass error: " << mass_error << "\n";
    if (!(radius_error < tol && mass_error < tol)) {
        amrex::Abort("SCF radius or mass differs from the spherical reference by more than 1%");
    }
}
