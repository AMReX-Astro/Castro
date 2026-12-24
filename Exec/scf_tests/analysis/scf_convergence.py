"""Compare spherical and rotating SCF initial models over one period."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np

from run_scf import EXEC, STARS, orbit_case, orbit_diagnostics, run


def evolve(args, n, rotating):
    """Change only the initial equilibrium within each resolution pair."""
    output = args.output / str(n)
    if not args.rz:
        run(orbit_case(args.exe, n, rotating), output, args.table, False)
        return

    # Both stars start at rest in the rotating frame. Use the same restart
    # path so only the centrifugal potential during initialization differs.
    name = f"rotation{rotating}"
    case = name, args.exe, STARS / "inputs_helm_rotating", n, [
        "amr.checkpoint_files_output=1", "amr.check_int=1", "castro.scf_relax_tol=1.e-6",
        "problem.temperature=3.e6", "problem.ambient_dens=1.e-4",
        f"castro.do_rotation={rotating}", "castro.rotational_period=50"]
    run(case, output, args.table, True)
    path = output / name
    with (path / "evolve.log").open("w") as log:
        subprocess.run([args.exe.resolve(), "inputs", "amr.restart=chk00000",
                        "castro.do_scf_initial_model=0", "castro.do_rotation=1",
                        "max_step=50000", "stop_time=50", "amr.checkpoint_files_output=0"],
                       cwd=path, stdout=log, stderr=subprocess.STDOUT, check=True)


def measure(path, rz):
    """Keep both endpoint and maximum changes to expose cancellation."""
    if rz:
        t, density = np.loadtxt(path / "grid_diag.out", usecols=(1, 21), unpack=True, ndmin=2)
        if not (np.isclose(t[0], 0) and np.isclose(t[-1], 50) and np.all(np.diff(t) > 0)):
            raise ValueError(f"Incomplete rotation in {path}")
        change = 100 * (density / density[0] - 1)
        return {"max_density_change_pct": max(abs(change)), "final_density_change_pct": change[-1]}

    _, sep, phase, change, displacement = orbit_diagnostics(path)
    secondary = np.loadtxt(path / "secondary_diag.out", usecols=2)
    return {"position_error_pct": displacement[-1], "max_separation_change_pct": max(abs(sep)),
            "phase_deg": phase[-1], "min_secondary_mass_pct": 100 * min(secondary) / secondary[0],
            "max_density_change_pct": max(abs(change)),
            "final_density_change_pct": change[-1]}


def analyze(args):
    """Plot paired runs with identical physical domain and cell spacing."""
    rows = []
    key = "max_density_change_pct" if args.rz else "position_error_pct"
    fig, ax = plt.subplots(figsize=(7, 4.4), layout="constrained")
    for rotating, label, color, marker in [(0, "Spherical", "#ae501f", "o"),
                                            (1, "Rotating SCF", "#006a89", "s")]:
        values = []
        for n in args.cells:
            name = f"rotation{rotating}" if args.rz else f"orbit{rotating}"
            data = measure(args.output / str(n) / name, args.rz)
            if not np.isfinite(list(data.values())).all():
                raise ValueError(f"Invalid diagnostics for {name} at {n}")
            rows.append({"cells": n, "initial_model": label, **data})
            values.append(data[key])
        ax.plot(args.cells, values, color=color, marker=marker, linewidth=2, label=label)

    if args.rz:
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(matplotlib.ticker.StrMethodFormatter("{x:g}"))
        ax.set_xlabel("Axial cells  (radial cells = half the axial count)")
        ax.set_ylabel("Largest change in peak density (%)")
        ax.set_title("One rotation of a 0.45 solar mass star  ·  50 s")
    else:
        ax.set_ylim(bottom=0)
        ax.set_xlabel("Cells per side")
        ax.set_ylabel("Relative position drift (% of initial separation)")
        ax.set_title("One orbit of two 0.90 solar mass stars  ·  31 s")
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
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--table", type=Path, default=EXEC.parent / "external/Microphysics/EOS/helmholtz/helm_table.dat")
    parser.add_argument("--analyze-only", action="store_true")
    args = parser.parse_args()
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
