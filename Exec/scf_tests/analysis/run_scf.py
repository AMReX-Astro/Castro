"""Run the SCF comparisons in separate directories and regenerate the yt figures."""

import argparse
import concurrent.futures
import csv
from pathlib import Path
import subprocess

ANALYSIS = Path(__file__).resolve().parent
EXEC = ANALYSIS.parents[1]
STELLAR_EQUILIBRIUM = EXEC / "scf_tests/stellar_equilibrium"
WDMERGER = EXEC / "science/wdmerger"

# Compare the initial readjustment over the same fraction of either period.
PERIOD_FRACTION = 0.25
BINARY_PERIOD = 31
SPIN_PERIOD = 50

# Select the period instead of the Roche radius when placing the initial stars.
BINARY_OPTIONS = ["problem.roche_radius_factor=-1", "problem.nsub=2",
                  "castro.scf_relax_tol=1.e-3", "gravity.v=0"]


def cases(args):
    """Yield name, executable, inputs file, grid size, and ParmParse overrides."""
    for n in (32, 64):
        reference = STELLAR_EQUILIBRIUM / "inputs_helm_nonrotating.test"
        tol = ["castro.scf_relax_tol=1.e-6"]
        yield f"helm{n}", args.stars, reference, n, tol
        yield f"poly{n}", args.polytrope, reference, n, tol + [
            "eos.polytrope_gamma=2", "eos.polytrope_K=4.249e10"]

    for n in (64, 96):
        cold = ["problem.temperature=3.e6", "problem.ambient_dens=1.e-4"]
        yield f"static{n}", args.stars, STELLAR_EQUILIBRIUM / "inputs_helm_nonrotating", n, cold
        yield f"spin{n}", args.stars, STELLAR_EQUILIBRIUM / "inputs_helm_rotating", n, cold + [
            f"castro.rotational_period={SPIN_PERIOD}"]

    if args.rz:
        return

    for name, masses, period in [
            ("pair", "0.90 0.60", 80), ("triangle", "0.90 0.75 0.60", 60),
            ("rhombus", "0.90 0.60 0.90 0.60", 60), ("quad", "0.90 0.80 0.70 0.60", 60)]:
        yield name, args.stars, STELLAR_EQUILIBRIUM / "inputs_helm_multiple", 96, [
            f"problem.mass={masses}", f"castro.rotational_period={period}"]

    for n in (40, 48):
        for period, mass in [(31, 0.90), (66, 0.60)]:
            yield f"binary{period}_{n}", args.wdmerger, WDMERGER / "inputs", n, [
                *BINARY_OPTIONS, "castro.do_scf_initial_model=1",
                "amr.max_level=1", "amr.blocking_factor=8", "amr.ref_ratio=2",
                "amr.refine.density.value_greater=1.e4",
                "geometry.prob_lo=-3.2e9 -3.2e9 -3.2e9", "geometry.prob_hi=3.2e9 3.2e9 3.2e9",
                f"problem.mass_S={mass}", f"castro.rotational_period={period}"]

    if args.orbit:
        for scf in (0, 1):
            yield orbit_case(args.wdmerger, 48, scf, BINARY_PERIOD * PERIOD_FRACTION)


def orbit_case(exe, n, scf, stop_time):
    """Use a single uniform grid for the 31 s equal-mass binary."""
    return f"orbit{scf}", exe, WDMERGER / "inputs", n, [
        "max_step=10000", f"stop_time={stop_time}", "castro.init_shrink=0.1", "castro.do_sponge=0",
        "castro.cfl=0.5", "problem.mass_S=0.9", f"castro.rotational_period={BINARY_PERIOD}",
        *BINARY_OPTIONS, f"amr.max_grid_size={n}", "amr.blocking_factor=8",
        "geometry.prob_lo=-1.95e9 -1.95e9 -1.95e9", "geometry.prob_hi=1.95e9 1.95e9 1.95e9",
        f"castro.do_scf_initial_model={scf}", "problem.relaxation_damping_factor=0"]


def run(case, output, table, rz):
    """Keep logs, inputs, and plotfiles together without overwriting earlier runs."""
    name, exe, inputs, n, overrides = case
    path = output / name
    path.mkdir()
    print(f"Running {name}", flush=True)
    (path / "helm_table.dat").symlink_to(table.resolve(strict=True))
    # Resolve the FILE include before moving multiple-star inputs.
    model = inputs.read_text().replace("FILE = ", f"FILE = {inputs.parent}/")
    plot = not name.startswith(("orbit", "poly", "helm", "rotation"))
    cells = f"{n // 2} {n}" if rz else f"{n} {n} {n}"
    options = [f"amr.n_cell={cells}", "amr.max_level=0", "max_step=0",
               "amr.checkpoint_files_output=0", f"amr.plot_files_output={int(plot)}",
               "amr.plot_int=1", "amr.plot_vars=density", "amr.derive_plot_vars=NONE"]
    (path / "inputs").write_text(model + "\n" + "\n".join(options + overrides) + "\n")
    with (path / "run.log").open("w") as log:
        subprocess.run([exe.resolve(), "inputs"], cwd=path, stdout=log,
                       stderr=subprocess.STDOUT, check=True)


def summarize(output, names):
    """Read the final SCF diagnostics. Errors in the CSV are fractions."""
    fields = {"iterations": "Relaxation iterations completed", "virial": "Virial error",
              "bernoulli": "Relative Bernoulli residual", "radius_error": "Relative radius error",
              "separation_cm": "Separation (cm)", "volume_radius_cm": "Volume-equivalent radius (cm)",
              "peak_density": "Peak density", "kinetic_energy": "Kinetic energy"}
    rows = []
    for name in names:
        log = (output / name / "run.log").read_text()
        if "Relaxation completed!" not in log:
            raise ValueError(f"Incomplete SCF run in {name}")
        row = {"case": name}
        forces = []
        for line in log.splitlines():
            key, _, value = line.strip().partition(": ")
            for column, label in fields.items():
                if key == label:
                    row[column] = int(value) if column == "iterations" else float(value)
            if "relative force error =" in line:
                forces.append(float(line.split()[-1]))
        required = {"iterations", "virial", "bernoulli"}
        if name.startswith(("poly", "helm", "static")):
            required.add("radius_error")
        elif name.startswith("spin"):
            required.update(("volume_radius_cm", "kinetic_energy"))
        elif name.startswith("binary"):
            required.add("separation_cm")
        else:
            required.add("max_force_error")
            if name == "pair":
                required.add("separation_cm")
            if forces:
                row["max_force_error"] = max(forces)
        if required - row.keys():
            raise ValueError(f"Missing {required - row.keys()} in {name}/run.log")
        rows.append(row)
    with (output / "equilibrium.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, ["case", *fields, "max_force_error"])
        writer.writeheader()
        writer.writerows(rows)


def slices(output, rz):
    """Use the same yt layouts as the standalone slice comparisons."""
    from scf_slices import compare

    def plot(name):
        """Return the initial plotfile path for this case."""
        return str(output / name / "plt00000")

    single = [(label, plot(f"{name}{n}"))
              for label, name in [("Stationary", "static"), ("Rotating", "spin")]
              for n in (64, 96)]
    compare(single, 2, "single", .86, "y", output=output / "scf_single.png")
    if rz:
        return
    for period, width in [(31, .60), (66, .90)]:
        binary = [("Binary", plot(f"binary{period}_{n}")) for n in (40, 48)]
        compare(binary, 1, "binary", width, "y", output=output / f"binary{period}.png")
    multiple = [("Binary · 80 s", plot("pair")), ("Triangle · 60 s", plot("triangle")),
                ("Rhombus · 60 s", plot("rhombus")), ("Four distinct masses · 60 s", plot("quad"))]
    compare(multiple, 2, "stars", 1.0, "z", output=output / "scf_stars.png")


def orbit_diagnostics(path, stop_time):
    """Measure drift of the relative position vector in the rotating frame."""
    import numpy as np

    t, separation = np.loadtxt(path / "star_diag.out", usecols=(1, 2), unpack=True)
    tp, xp, yp, zp = np.loadtxt(path / "primary_diag.out", usecols=(1, 5, 6, 7), unpack=True)
    tq, xq, yq, zq = np.loadtxt(path / "secondary_diag.out", usecols=(1, 5, 6, 7), unpack=True)
    tg, density = np.loadtxt(path / "grid_diag.out", usecols=(1, 21), unpack=True)
    if not (np.isclose(t[0], 0) and t[-1] >= stop_time and np.all(np.diff(t) > 0)
            and all(np.array_equal(t, ts) for ts in (tp, tq, tg))):
        raise ValueError(f"Incomplete or mismatched orbital diagnostics in {path}")
    phase = np.degrees(np.unwrap(np.arctan2(yq - yp, xq - xp)))
    phase -= phase[0]
    change = 100 * (separation / separation[0] - 1)
    peak = 100 * (density / density[0] - 1)
    relative = np.column_stack((xq - xp, yq - yp, zq - zp))
    displacement = 100 * np.linalg.norm(relative - relative[0], axis=1) / separation[0]
    # Allow a shorter comparison window on a completed trajectory.
    if t[-1] > stop_time:
        times = np.append(t[t < stop_time], stop_time)
        return times, *(np.interp(times, t, a) for a in (change, phase, peak, displacement))
    return t, change, phase, peak, displacement


def orbit_comparison(output):
    """Compare center separation, rotating-frame phase, and peak density for a quarter orbit."""
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 1, figsize=(8, 7), sharex=True, layout="constrained")
    rows = []
    stop_time = BINARY_PERIOD * PERIOD_FRACTION
    for scf, label, color in [(0, "Spherical", "#ae501f"), (1, "SCF", "#006a89")]:
        path = output / f"orbit{scf}"
        t, change, phase, peak, drift = orbit_diagnostics(path, stop_time)
        rows.append([label, PERIOD_FRACTION, stop_time, drift[-1], max(abs(change)), phase[-1], peak[-1]])
        for ax, values in zip(axes, (change, phase, peak)):
            ax.plot(t / BINARY_PERIOD, values, label=label, color=color, linewidth=2)
    for ax, title in zip(axes, ("Separation change (%)", "Phase drift (degrees)", "Peak density change (%)")):
        ax.set_title(title, loc="left", fontsize=11)
        ax.grid(alpha=.2)
        ax.spines[["right", "top"]].set_visible(False)
        ax.set_xlim(0, PERIOD_FRACTION)
    axes[0].legend(frameon=False)
    axes[-1].set_xlabel("Elapsed orbital periods")
    fig.savefig(output / "orbit.png", dpi=180)
    plt.close(fig)
    with (output / "orbit.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["initial_model", "period_fraction", "duration_s", "position_error_pct",
                         "max_separation_change_pct", "phase_deg", "final_density_change_pct"])
        writer.writerows(rows)


def main():
    """Run the selected cases or analyze an existing output directory."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="fresh output directory")
    parser.add_argument("--stars", type=Path, help="Helmholtz stars executable")
    parser.add_argument("--polytrope", type=Path, help="polytropic stars executable")
    parser.add_argument("--wdmerger", type=Path, help="wdmerger executable")
    parser.add_argument("--table", type=Path, default=EXEC.parent / "external/Microphysics/EOS/helmholtz/helm_table.dat")
    parser.add_argument("--jobs", type=int, default=1, help="number of concurrent serial runs")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--rz", action="store_true", help="run only the single-star comparisons with DIM=2 builds")
    mode.add_argument("--orbit", action="store_true", help="also evolve both initial models for a quarter orbit")
    parser.add_argument("--analyze-only", action="store_true", help="reuse existing runs")
    args = parser.parse_args()
    output = args.output.resolve()
    models = list(cases(args))
    if not args.analyze_only:
        if args.jobs < 1 or not all(exe and exe.is_file() for _, exe, *_ in models):
            parser.error("provide --stars, --polytrope, and (in 3D) --wdmerger executables and a positive job count")
        if output.exists():
            parser.error(f"{output} already exists. Choose a fresh directory or use --analyze-only")
        output.mkdir(parents=True)
        with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
            list(pool.map(lambda case: run(case, output, args.table, args.rz), models))
    summarize(output, [name for name, *_ in models if not name.startswith("orbit")])
    slices(output, args.rz)
    if args.orbit:
        orbit_comparison(output)


if __name__ == "__main__":
    main()
