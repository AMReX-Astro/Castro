#ifndef CASTRO_SCF_ORBIT_H
#define CASTRO_SCF_ORBIT_H

#include <scf.H>
#include <AMReX_ConstexprFor.H>
#include <AMReX_LUSolver.H>
#include <Rotation.H>
#include <fundamental_constants.H>
#include <limits>
#include <numbers>
#include <numeric>

namespace scf {

    using namespace amrex;

    namespace orbit {
        constexpr int max_regions = 8;
    }

    /// The fixed-size LU factorization is only needed for multiple regions.
    inline void check_orbit_size (int count)
    {
        if (count > orbit::max_regions) {
            amrex::Abort("SCF orbital solve supports at most " + std::to_string(orbit::max_regions) +
                         " regions, got " + std::to_string(count));
        }
    }

    /// Move the centers by one Newton step at fixed angular velocity.
    template <int N>
    inline void update_centers_impl (const Vector<Real>& masses, Centers& centers, const Centers& acceleration)
    {
        // Linearize gravity plus centrifugal acceleration in the orbital plane.
        // Divide by omega^2 so the Jacobian is dimensionless.
        const int axes[] = {rot_axis % 3, (rot_axis + 1) % 3};
        const Real omega2 = amrex::Math::powi<2>(get_omega());
        const Real total = std::accumulate(masses.begin(), masses.end(), 0.0_rt);
        const Real length = std::cbrt(C::Gconst * total / omega2);

        // Two planar coordinates per region and one orientation constraint.
        constexpr int angle = 2 * N;
        Array2D<Real, 0, angle, 0, angle, Order::C> jac{};
        Real rhs[angle + 1]{};
        Real delta[angle + 1]{};
        for (int k = 0; k < angle; ++k) {
            jac(k,k) = 1.0_rt;
        }

        for (int i = 0; i < N; ++i) {
            for (int d = 0; d < 2; ++d) {
                const int k = 2*i + d;
                rhs[k] = -acceleration[i][axes[d]] / omega2;

                // A rigid rotation leaves the equilibrium unchanged. Constrain
                // sum M_i (r_i cross delta r_i) = 0 to fix the orientation.
                const Real tangent = d == 0 ? -centers[i][axes[1]] : centers[i][axes[0]];
                jac(k,angle) = tangent / length;
                jac(angle,k) = (masses[i] / total) * jac(k,angle);
            }

            for (int j = 0; j < N; ++j) {
                if (i == j) {
                    continue;
                }
                const Position r = centers[j] - centers[i];
                const Real distance = r.vectorLength();
                if (!(distance > 0.0_rt) || !std::isfinite(distance)) {
                    amrex::Abort("Invalid SCF stellar separation");
                }
                const Position unit = r / distance;
                const Real weight = C::Gconst * masses[j] / (omega2 * amrex::Math::powi<3>(distance));
                for (int d = 0; d < 2; ++d) {
                    for (int e = 0; e < 2; ++e) {
                        const Real derivative = weight * (3.0_rt * unit[axes[d]] * unit[axes[e]] - (d == e));
                        jac(2*i+d,2*i+e) += derivative;
                        jac(2*i+d,2*j+e) -= derivative;
                    }
                }
            }
        }

        LUSolver<angle + 1, Real> solve(jac);
        solve(delta, rhs);

        Position barycenter{};
        for (int i = 0; i < N; ++i) {
            for (int d = 0; d < 2; ++d) {
                centers[i][axes[d]] += delta[2*i+d];
            }
            barycenter += centers[i] * (masses[i] / total);
        }
        for (int i = 0; i < N; ++i) {
            centers[i] -= barycenter;
            const Real radius = centers[i].vectorLength();
            if (!(radius > 0.0_rt) || !std::isfinite(radius)) {
                amrex::Abort("SCF requires finite, nonzero orbital radii");
            }
        }
    }

    /// Instantiate only the orbital matrix sizes supported by the LU solve.
    inline void update_centers (const Vector<Real>& masses, Centers& centers, const Centers& acceleration)
    {
        const int count = static_cast<int>(masses.size());
        check_orbit_size(count);
        amrex::constexpr_for<2, orbit::max_regions + 1>([&] (auto n) {
            if (count == n) {
                update_centers_impl<n>(masses, centers, acceleration);
            }
        });
    }

    /// Point-mass equilibrium relative to the barycenter, with masses in grams.
    inline Centers initial_centers (const Vector<Real>& masses, int first_axis)
    {
        if (masses.empty()) {
            amrex::Abort("SCF requires at least one mass");
        }
        check_orbit_size(static_cast<int>(masses.size()));
        for (Real mass : masses) {
            if (!(mass > 0.0_rt) || !std::isfinite(mass)) {
                amrex::Abort("SCF requires positive finite masses in grams");
            }
        }
        Centers centers(masses.size(), Position{});
        if (masses.size() == 1) {
            return centers;
        }
        if (AMREX_SPACEDIM != 3 || !do_rotation || !(get_omega() > 0.0_rt) ||
            rot_axis < 1 || rot_axis > 3 || first_axis < 0 || first_axis > 2 || first_axis == rot_axis-1) {
            amrex::Abort("Multiple SCF stars require a rotating 3D model with the first axis in the orbital plane");
        }

        // Start with a regular polygon. The input order selects the cyclic order.
        const int second_axis = 3 - (rot_axis - 1) - first_axis;
        const Real total = std::accumulate(masses.begin(), masses.end(), 0.0_rt);
        const Real omega2 = amrex::Math::powi<2>(get_omega());
        const Real length = std::cbrt(C::Gconst * total / omega2);
        const Real radius = length / std::cbrt(static_cast<Real>(masses.size()));
        Position barycenter{};
        for (int i = 0; i < masses.size(); ++i) {
            const Real theta = 2.0_rt * std::numbers::pi_v<Real> * i / static_cast<Real>(masses.size());
            centers[i][first_axis] = -radius * std::cos(theta);
            centers[i][second_axis] = -radius * std::sin(theta);
            barycenter += centers[i] * (masses[i] / total);
        }
        for (int i = 0; i < masses.size(); ++i) {
            centers[i] -= barycenter;
        }

        // Solve g_i + omega^2 r_i = 0 for the initial point masses.
        Centers acceleration(masses.size());
        for (int iter = 0; iter < 30; ++iter) {
            Real error = 0.0_rt;
            for (int i = 0; i < masses.size(); ++i) {
                acceleration[i] = centers[i] * omega2;
                for (int j = 0; j < masses.size(); ++j) {
                    if (j != i) {
                        const Position r = centers[j] - centers[i];
                        const Real distance = r.vectorLength();
                        if (!(distance > 0.0_rt) || !std::isfinite(distance)) {
                            amrex::Abort("Invalid SCF point-mass separation");
                        }
                        acceleration[i] += r * (C::Gconst * masses[j] / amrex::Math::powi<3>(distance));
                    }
                }
                error = std::max(error, acceleration[i].vectorLength() / (omega2 * length));
            }
            if (error < 100.0_rt * std::numeric_limits<Real>::epsilon()) {
                return centers;
            }
            update_centers(masses, centers, acceleration);
        }
        amrex::Abort("SCF could not find a point-mass equilibrium for this mass ordering");
        return centers;
    }

} // namespace scf
#endif
