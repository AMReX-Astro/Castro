"""Compare spherical and rotating SCF initial models after one update or a fixed fraction of a period."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np

from run_scf import (BINARY_PERIOD, EXEC, PERIOD_FRACTION, SPIN_PERIOD, STELLAR_EQUILIBRIUM,
                     orbit_case, orbit_diagnostics, run)


def evolve(args, n, rotating):
    """Change only the initial equilibrium within each resolution pair."""
    output = args.output / str(n)
    options = []
    if args.one_step:
        cfl = (0.8 if args.rz else 0.5) * args.cfl_factor
        options = ["amr.plot_files_output=1", "amr.plot_vars=density xmom ymom zmom",
                   f"castro.cfl={cfl}"]
    if not args.rz:
        case = orbit_case(args.exe, n, rotating, args.stop_time)
        if args.one_step:
            case[-1].extend([*options, "max_step=1"])
        run(case, output, args.table, False)
        return

    # Both stars start at rest in the rotating frame. Use the same restart
    # path so only the centrifugal potential during initialization differs.
    name = f"rotation{rotating}"
    case = name, args.exe, STELLAR_EQUILIBRIUM / "inputs_helm_rotating", n, [
        "amr.checkpoint_files_output=1", "amr.check_int=1", "castro.scf_relax_tol=1.e-6",
        "problem.temperature=3.e6", "problem.ambient_dens=1.e-4",
        f"castro.do_rotation={rotating}", f"castro.rotational_period={SPIN_PERIOD}"]
    case[-1].extend(options)
    run(case, output, args.table, True)
    path = output / name
    with (path / "evolve.log").open("w") as log:
        subprocess.run([args.exe.resolve(), "inputs", "amr.restart=chk00000",
                        "castro.do_scf_initial_model=0", "castro.do_rotation=1",
                        f"max_step={1 if args.one_step else 50000}", f"stop_time={args.stop_time}", "amr.checkpoint_files_output=0"],
                       cwd=path, stdout=log, stderr=subprocess.STDOUT, check=True)


def measure(path, rz, stop_time, intervals):
    """Average absolute fractional changes on a common physical time grid."""
    if rz:
        t, density = np.loadtxt(path / "grid_diag.out", usecols=(1, 21), unpack=True, ndmin=2)
        if not (t[0] == 0 and t[-1] >= stop_time and np.all(np.diff(t) > 0)):
            raise ValueError(f"Incomplete rotation window in {path}")
        change = 100 * (density / density[0] - 1)
    else:
        t, sep, phase, change, displacement = orbit_diagnostics(path, stop_time)

    # Uniform bins give every resolution the same cadence. Taking absolute
    # differences before summing prevents a rebound from canceling a decrease.
    samples = np.interp(np.linspace(0, stop_time, intervals + 1), t, change)
    data = {"duration_s": stop_time, "intervals": intervals,
            "density_rate_pct_per_s": np.abs(np.diff(samples)).sum() / stop_time,
            "max_density_change_pct": max(max(abs(change[t <= stop_time])), abs(samples[-1])),
            "final_density_change_pct": samples[-1]}
    if not rz:
        ts, secondary = np.loadtxt(path / "secondary_diag.out", usecols=(1, 2), unpack=True)
        minimum = min(min(secondary[ts <= stop_time]), np.interp(stop_time, ts, secondary))
        data.update(position_error_pct=displacement[-1], max_separation_change_pct=max(abs(sep)),
                    phase_deg=phase[-1], min_secondary_mass_pct=100 * minimum / secondary[0])
    return data


def first_step(path, rz):
    """Mass-weighted velocity response of the fluid initially above ambient."""
    import yt

    yt.set_log_level(40)

    def snapshot(step):
        """Read the uniform grid at the requested step."""
        ds = yt.load(str(path / f"plt{step:05d}"))
        # Use the native grid when possible. A covering grid can round its
        # outer edge beyond the nonperiodic domain on the 56-cell mesh.
        if ds.index.num_grids == 1:
            grid = ds.index.grids[0]
        else:
            grid = ds.covering_grid(0, ds.domain_left_edge, ds.domain_dimensions)
        rho = grid["boxlib", "density"].d
        vel = np.stack([grid["boxlib", axis + "mom"].d / rho for axis in "xyz"])
        return float(ds.current_time.to_value("s")), rho, vel, float(ds.domain_width[0].to_value("cm"))

    t0, rho, v0, width = snapshot(0)
    dt, final, v1, _ = snapshot(1)
    if t0 != 0 or dt <= 0 or np.any(v0):
        raise ValueError(f"Expected an initially stationary rotating-frame model in {path}")
    acc = (v1 - v0) / dt
    # Common volume factors cancel. In R-Z an annulus has volume proportional to R.
    volume = 1.0
    if rz:
        radius = (np.arange(len(rho)) + 0.5)[:, None, None] * (width / len(rho))
        volume = radius
    mass = (rho - rho.min()) * volume
    total = mass.sum()
    rms2 = (mass * np.sum(acc**2, axis=0)).sum() / total
    if rz:
        # Only axial acceleration survives the azimuthal average.
        bulk2 = ((mass * acc[1]).sum() / total)**2
    else:
        # Split the equal-mass pair at the initial midplane between the stars.
        bulk2 = 0.0
        for side in (slice(None, len(rho) // 2), slice(len(rho) // 2, None)):
            dm = mass[side]
            force = (dm * acc[:, side]).sum(axis=(1, 2, 3))
            bulk2 += force.dot(force) / (dm.sum() * total)
    data = {"period_fraction": dt / (SPIN_PERIOD if rz else BINARY_PERIOD), "dt_s": dt,
            "rms_cm_s2": np.sqrt(rms2), "bulk_cm_s2": np.sqrt(bulk2),
            "internal_cm_s2": np.sqrt(rms2 - bulk2),
            "density_l1_pct_per_s": 100 * (volume * abs(final - rho)).sum() / (total * dt)}
    if rz:
        # A spherical model balances pressure and gravity alone.
        omega = 2 * np.pi / SPIN_PERIOD
        data["centrifugal_rms_cm_s2"] = omega**2 * np.sqrt((mass * radius**2).sum() / total)
    return data


def analyze(args):
    """Plot paired runs with identical physical domain and cell spacing."""
    rows = []
    key = "density_rate_pct_per_s" if args.rz else "position_error_pct"
    keys = [key]
    if args.one_step:
        keys = ["internal_cm_s2"] if args.rz else ["internal_cm_s2", "bulk_cm_s2"]
    fig, axes = plt.subplots(1, len(keys), figsize=(7 if len(keys) == 1 else 10, 4.4),
                             squeeze=False, layout="constrained")
    ax = axes[0, 0]
    for rotating, label, color, marker in [(0, "Spherical", "#ae501f", "o"),
                                            (1, "Rotating SCF", "#006a89", "s")]:
        series = []
        for n in args.cells:
            name = f"rotation{rotating}" if args.rz else f"orbit{rotating}"
            path = args.output / str(n) / name
            if args.one_step:
                data = first_step(path, args.rz)
            else:
                data = {"period_fraction": args.fraction, **measure(path, args.rz, args.stop_time, args.intervals)}
            if not np.isfinite(list(data.values())).all():
                raise ValueError(f"Invalid diagnostics for {name} at {n}")
            rows.append({"cells": n, "initial_model": label, **data})
            series.append(data)
        for panel, field in zip(axes.flat, keys):
            panel.plot(args.cells, [item[field] for item in series], color=color,
                       marker=marker, linewidth=2, label=label)

    if args.rz:
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.set_xlabel("Axial cells  (radial cells = half the axial count)")
        if args.one_step:
            prediction = [row["centrifugal_rms_cm_s2"] for row in rows if row["initial_model"] == "Spherical"]
            ax.plot(args.cells, prediction, "--", color="#382716", label="Centrifugal RMS (spherical model)")
            ax.set_ylabel("Internal RMS acceleration (cm/s²)")
            ax.set_title(f"First update  ·  {SPIN_PERIOD} s rotating star")
        else:
            ax.yaxis.set_major_formatter(matplotlib.ticker.StrMethodFormatter("{x:g}"))
            ax.set_ylabel("Mean absolute peak-density change (% per s)")
            ax.set_title(f"0.45 solar mass star  ·  {args.stop_time:g} s of a {SPIN_PERIOD} s rotation")
    else:
        for panel in axes.flat:
            panel.set_ylim(bottom=0)
            panel.set_xlabel("Cells per side")
        if args.one_step:
            fig.suptitle(f"First update  ·  {BINARY_PERIOD} s binary")
            ax.set_ylabel("Internal RMS acceleration (cm/s²)")
            axes[0, 1].set_ylabel("Bulk RMS acceleration (cm/s²)")
        else:
            ax.set_ylabel("Relative position drift (% of initial separation)")
            ax.set_title(f"Two 0.90 solar mass stars  ·  {args.stop_time:g} s of a {BINARY_PERIOD} s orbit")
    for panel in axes.flat:
        panel.set_xticks(args.cells, labels=args.cells)
        panel.grid(alpha=.2)
        panel.spines[["right", "top"]].set_visible(False)
        panel.legend(frameon=False)
    fig.savefig(args.output / "convergence.png", dpi=180)
    plt.close(fig)
    with (args.output / "convergence.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    """Run a resolution sweep or regenerate the figure from archived diagnostics."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--rz", action="store_true", help="use axisymmetric single stars instead of a binary")
    parser.add_argument("--exe", type=Path, help="Helmholtz executable for stellar_equilibrium (R-Z) or wdmerger (3D)")
    parser.add_argument("--cells", type=int, nargs="+", help="axial cells in R-Z or cells per side in 3D")
    parser.add_argument("--intervals", type=int, default=32, help="number of equal time intervals for density changes")
    parser.add_argument("--fraction", type=float, help="fraction of a period to evolve or analyze")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--table", type=Path, default=EXEC.parent / "external/Microphysics/EOS/helmholtz/helm_table.dat")
    parser.add_argument("--one-step", action="store_true", help="measure the first hydrodynamic update")
    parser.add_argument("--cfl-factor", type=float, default=1.0, help="scale the CFL for a one-step study")
    parser.add_argument("--analyze-only", action="store_true")
    args = parser.parse_args()
    if not 0 < args.cfl_factor <= 1 or (not args.one_step and args.cfl_factor != 1):
        parser.error("--cfl-factor requires --one-step and a factor in (0, 1]")
    if args.one_step and args.fraction is not None:
        parser.error("--one-step and --fraction select different measurement windows")
    if args.fraction is None:
        args.fraction = PERIOD_FRACTION
    if args.intervals < 1:
        parser.error("--intervals must be positive")
    if not 0 < args.fraction <= 1:
        parser.error("--fraction must be in (0, 1]")
    args.stop_time = (SPIN_PERIOD if args.rz else BINARY_PERIOD) * args.fraction
    if args.cells is None:
        if args.rz:
            args.cells = [32, 64, 128, 256, 512]
        else:
            args.cells = list(range(48, 97, 8)) if args.one_step else [48, 56, 64]
    block = 32 if args.rz else 8
    if args.cells != sorted(set(args.cells)) or any(n <= 0 or n % block for n in args.cells):
        parser.error(f"cell counts must be increasing positive multiples of {block}")
    if not args.analyze_only:
        if not args.exe or not args.exe.is_file() or args.jobs < 1:
            parser.error("provide an executable and a positive job count")
        args.output.mkdir(parents=True)
        with ThreadPoolExecutor(args.jobs) as pool:
            runs = []
            for n in args.cells:
                (args.output / str(n)).mkdir()
                for rotating in (0, 1):
                    runs.append(pool.submit(evolve, args, n, rotating))
            for task in runs:
                task.result()
    analyze(args)


if __name__ == "__main__":
    main()
