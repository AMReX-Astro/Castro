#ifndef INITIAL_MODEL_H
#define INITIAL_MODEL_H

#include <eos.H>
#include <microphysics_data.H>
#include <fundamental_constants.H>
#include <prob_parameters.H>

namespace giant_impact {

constexpr int max_points = 4096;
constexpr Real dr = 2.5e5_rt;
constexpr Real temperature = 300.0_rt;

// Use a small positive pressure (1 MPa) to select the condensed surface.
constexpr Real surface_pressure = 1.e7_rt;

struct point_t {
    Real r, rho, e;
};

struct layer_t {
    int n;
    point_t data[max_points];

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    Real radius () const { return data[n-1].r; }
};

struct model_t {
    layer_t core, mantle;
    // The initial line of centers is the second coordinate (y or axial Z).
    Real y, vx, vy;
};

struct models_t {
    model_t target, impactor;
};

using model_storage = microphysics::Data<models_t>;

// Invert the isotherm locally. Start from the previous shell's density
// and keep Newton iterates bracketed near the free surface.
AMREX_INLINE
void solve_density (eos_t& state, Real pressure)
{
    Real lo = 1.0_rt;
    Real hi = EOSData::maxdens();
    for (int iter = 0; iter < 64; ++iter) {
        state.T = temperature;
        eos(eos_input_rt, state);
        const Real residual = state.p - pressure;
        if (std::abs(residual) < 1.e-10_rt * pressure) {
            return;
        }
        if (residual > 0.0_rt) {
            hi = state.rho;
        } else {
            lo = state.rho;
        }
        if (state.dpdr > 0.0_rt) {
            state.rho -= residual / state.dpdr;
        }
        if (state.rho <= lo || state.rho >= hi) {
            state.rho = 0.5_rt * (lo + hi);
        }
    }
    amrex::Abort("giant_impact: could not invert the initial isotherm");
}

// Integrate dm/dr = 4 pi r^2 rho and dP/dr = -G m rho / r^2.
// The last shell ends at the desired core mass or the surface pressure.
AMREX_INLINE
void build_layer (layer_t& layer, int species, Real core_mass,
                  Real& r, Real& mass, Real& pressure)
{
    constexpr Real sphere = 4.0_rt * M_PI / 3.0_rt;
    eos_t state{};
    state.xn[species] = 1.0_rt;
    state.rho = 10.0_rt;
    const bool core = species == Species::Fesi - 1;
    layer.n = 0;

    while (layer.n < max_points) {
        solve_density(state, pressure);
        layer.data[layer.n++] = {r, state.rho, state.e};
        if (pressure <= surface_pressure || (core && mass >= core_mass * (1.0_rt - 1.e-12_rt))) {
            return;
        }

        // Estimate the midpoint state and adjust the shell width at a boundary.
        Real h = dr;
        Real dPdr = 0.0_rt;
        for (int iter = 0; iter < 3; ++iter) {
            const Real mid = r + 0.5_rt * h;
            const Real m_mid = mass + sphere * state.rho * (mid * mid * mid - r * r * r);
            const Real g = C::Gconst * m_mid / (mid * mid);
            solve_density(state, amrex::max(surface_pressure, pressure - 0.5_rt * h * g * state.rho));
            dPdr = -g * state.rho;
            h = amrex::min(dr, (surface_pressure - pressure) / dPdr);
            if (core) {
                const Real outer = std::cbrt(r * r * r + (core_mass - mass) / (sphere * state.rho));
                h = amrex::min(h, outer - r);
            }
        }
        const Real next = r + h;
        mass += sphere * state.rho * (next * next * next - r * r * r);
        pressure = amrex::max(surface_pressure, pressure + h * dPdr);
        r = next;
    }
    amrex::Abort("giant_impact: increase max_points for this model");
}

// Shoot on central pressure. Keep separate profiles on the two sides
// of the density discontinuity at the core-mantle boundary.
AMREX_INLINE
void build_model (model_t& body, Real desired_mass)
{
    const Real core_mass = 0.3_rt * desired_mass;
    Real lo = surface_pressure;
    Real hi = 7.e12_rt;
    for (int iter = 0; iter < 50; ++iter) {
        const Real central_pressure = 0.5_rt * (lo + hi);
        Real pressure = central_pressure;
        Real mass = 0.0_rt;
        Real r = 0.0_rt;
        build_layer(body.core, Species::Fesi - 1, core_mass, r, mass, pressure);
        if (pressure > surface_pressure) {
            build_layer(body.mantle, Species::Fo - 1, core_mass, r, mass, pressure);
        }
        if (std::abs(mass - desired_mass) < 1.e-9_rt * desired_mass) {
            amrex::Print() << "Planet mass = " << mass << " g, radius = " << r
                           << " cm, core radius = " << body.core.radius() << " cm\n";
            return;
        }
        if (mass < desired_mass) {
            lo = central_pressure;
        } else {
            hi = central_pressure;
        }
    }
    amrex::Abort("giant_impact: could not match the requested planet mass");
}

} // namespace giant_impact

#endif
