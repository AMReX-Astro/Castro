"""Compare spherical and rotating SCF initial models over a fixed fraction of a period."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np

from run_scf import (BINARY_PERIOD, EXEC, PERIOD_FRACTION, SPIN_PERIOD, STARS,
                     orbit_case, orbit_diagnostics, run)


def evolve(args, n, rotating):
    """Change only the initial equilibrium within each resolution pair."""
    output = args.output / str(n)
    if not args.rz:
        run(orbit_case(args.exe, n, rotating, args.stop_time), output, args.table, False)
        return

    # Both stars start at rest in the rotating frame. Use the same restart
    # path so only the centrifugal potential during initialization differs.
    name = f"rotation{rotating}"
    case = name, args.exe, STARS / "inputs_helm_rotating", n, [
        "amr.checkpoint_files_output=1", "amr.check_int=1", "castro.scf_relax_tol=1.e-6",
        "problem.temperature=3.e6", "problem.ambient_dens=1.e-4",
        f"castro.do_rotation={rotating}", f"castro.rotational_period={SPIN_PERIOD}"]
    run(case, output, args.table, True)
    path = output / name
    with (path / "evolve.log").open("w") as log:
        subprocess.run([args.exe.resolve(), "inputs", "amr.restart=chk00000",
                        "castro.do_scf_initial_model=0", "castro.do_rotation=1",
                        "max_step=50000", f"stop_time={args.stop_time}", "amr.checkpoint_files_output=0"],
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


def analyze(args):
    """Plot paired runs with identical physical domain and cell spacing."""
    rows = []
    key = "density_rate_pct_per_s" if args.rz else "position_error_pct"
    fig, ax = plt.subplots(figsize=(7, 4.4), layout="constrained")
    for rotating, label, color, marker in [(0, "Spherical", "#ae501f", "o"),
                                            (1, "Rotating SCF", "#006a89", "s")]:
        values = []
        for n in args.cells:
            name = f"rotation{rotating}" if args.rz else f"orbit{rotating}"
            data = measure(args.output / str(n) / name, args.rz, args.stop_time, args.intervals)
            if not np.isfinite(list(data.values())).all():
                raise ValueError(f"Invalid diagnostics for {name} at {n}")
            rows.append({"cells": n, "initial_model": label, "period_fraction": args.fraction, **data})
            values.append(data[key])
        ax.plot(args.cells, values, color=color, marker=marker, linewidth=2, label=label)

    if args.rz:
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(matplotlib.ticker.StrMethodFormatter("{x:g}"))
        ax.set_xlabel("Axial cells  (radial cells = half the axial count)")
        ax.set_ylabel("Mean absolute peak-density change (% per s)")
        ax.set_title(f"0.45 solar mass star  ·  {args.stop_time:g} s of a {SPIN_PERIOD} s rotation")
    else:
        ax.set_ylim(bottom=0)
        ax.set_xlabel("Cells per side")
        ax.set_ylabel("Relative position drift (% of initial separation)")
        ax.set_title(f"Two 0.90 solar mass stars  ·  {args.stop_time:g} s of a {BINARY_PERIOD} s orbit")
    ax.set_xticks(args.cells, labels=args.cells)
    ax.grid(alpha=.2)
    ax.spines[["right", "top"]].set_visible(False)
    ax.legend(frameon=False)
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
    parser.add_argument("--exe", type=Path, help="Helmholtz executable for stars (R-Z) or wdmerger (3D)")
    parser.add_argument("--cells", type=int, nargs="+", help="axial cells in R-Z or cells per side in 3D")
    parser.add_argument("--intervals", type=int, default=32, help="number of equal time intervals for density changes")
    parser.add_argument("--fraction", type=float, default=PERIOD_FRACTION, help="fraction of a period to evolve or analyze")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--table", type=Path, default=EXEC.parent / "external/Microphysics/EOS/helmholtz/helm_table.dat")
    parser.add_argument("--analyze-only", action="store_true")
    args = parser.parse_args()
    if args.intervals < 1:
        parser.error("--intervals must be positive")
    if not 0 < args.fraction <= 1:
        parser.error("--fraction must be in (0, 1]")
    args.stop_time = (SPIN_PERIOD if args.rz else BINARY_PERIOD) * args.fraction
    args.cells = args.cells or ([32, 64, 128, 256, 512] if args.rz else [48, 56, 64])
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
