"""Compare initial density slices from stars and wdmerger.

Use --stars with one or more plotfiles to see the whole orbital plane.
For example, --stars pair/plt00000 triple/plt00000 --labels Pair Triangle.
Single-star comparisons accept 2D cylindrical (R-Z) or 3D Cartesian data.
Run with max_step=0 amr.plot_files_output=1 amr.plot_int=1
amr.plot_vars=density amr.derive_plot_vars=NONE. Use a common domain.
"""

import argparse

import matplotlib
matplotlib.use("agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from mpl_toolkits.axes_grid1 import ImageGrid
import yt


def compare(models, ncols, name, width_fraction, axis, *, output=None):
    """Use the wdmerger_slice and subch_res_compare ImageGrid layout."""
    field = "density"
    binary = name == "binary"
    first = yt.load(models[0][1])
    rz = first.dimensionality == 2 and first.geometry == "cylindrical" and name == "single"
    nrows = (len(models) + ncols - 1) // ncols
    panel_width = 3.6 if rz else 5.5
    fig = plt.figure(figsize=(11 if binary else panel_width * ncols, 5 * nrows))
    grid = ImageGrid(fig, 111, nrows_ncols=(nrows, ncols), axes_pad=0.52,
                     label_mode="L", cbar_mode="single", cbar_pad=0.18,
                     cbar_size="3%")

    length = width_fraction * first.domain_width[0]
    width = (length, length / 2 if binary and axis == "z" else length)
    for index, (label, pf) in enumerate(models):
        ds = first if index == 0 else yt.load(pf)
        if ds.current_time != 0 or ds.dimensionality != (2 if rz else 3) or ds.geometry != first.geometry:
            raise ValueError(f"{pf} must be at t = 0 with the same geometry as the other models")

        if rz:
            # The symmetry axis is the left edge of the radial half-plane.
            center = [length / 2, ds.domain_center[1], 0 * length]
            slc = yt.SlicePlot(ds, "theta", field, center=center, width=(length, 2 * length), fontsize=14)
            slc.set_buff_size((1024, 2048))
        else:
            slc = yt.SlicePlot(ds, axis, field, center="c", width=width, fontsize=14)
            if axis == "y":
                slc.swap_axes()  # Put the rotation axis (z) vertically.
            slc.set_buff_size((2048, 1024) if binary and axis == "z" else (1024, 1024))
        slc.set_axes_unit("km")
        slc.set_log(field, True)
        slc.set_zlim(field, 1.e3, 2.e6 if name == "single" else 3.e7)
        slc.set_cmap(field, "magma")

        plot = slc.plots[field]
        plot.figure = fig
        plot.axes = grid[index].axes
        plot.cax = grid.cbar_axes[0]
        slc.render()

        if binary and axis == "y":
            # Crop after swapping axes to keep the same x range as the orbital slice.
            half_height = length.to_value("km") / 4
            plot.axes.set_ylim(-half_height, half_height)
        plot.axes.ticklabel_format(style="plain", axis="both")
        plot.axes.xaxis.set_major_locator(MaxNLocator(4))
        n = ds.domain_dimensions[0]
        # In R-Z the third yt coordinate is an angle, not a cell width.
        dx = min(grid.dds[0].to_value("km") for grid in ds.index.grids)
        mesh = rf"${n} \times {ds.domain_dimensions[1]}$" if rz else rf"${n}^3$"
        if ds.index.max_level:
            mesh += f" + {ds.index.max_level} AMR level" + ("s" if ds.index.max_level > 1 else "")
        spacing = "r" if rz else "x"
        title = f"{label}    {mesh}" + ("\n" if rz else "    ")
        plot.axes.set_title(title + rf"$\Delta {spacing} = {dx:.5g}$ km", fontsize=11 if rz else 12)

    for index in range(len(models), len(grid)):
        grid[index].set_visible(False)

    grid[0].text(0.04, 0.93, r"$t = 0$ s", transform=grid[0].transAxes,
                 color="white", fontsize=12, va="top")
    fig.savefig(output or f"scf_{name}.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for model in ("stationary", "rotating", "binary"):
        parser.add_argument(f"--{model}", nargs=2, metavar=("COARSE", "FINE"))
    parser.add_argument("--stars", nargs="+", metavar="PLOTFILE",
                        help="show complete stellar systems, one panel per plotfile")
    parser.add_argument("--labels", nargs="+", help="one title per --stars plotfile")
    parser.add_argument("--axis", choices=("x", "y", "z"), default="z",
                        help="rotation axis for --stars")
    parser.add_argument("--meridional", action="store_true",
                        help="show the binary in the x-z plane through the rotation axis")
    parser.add_argument("--width-fraction", type=float, default=1.0,
                        help="fraction of the domain width to display")
    args = parser.parse_args()
    if not 0 < args.width_fraction <= 1:
        parser.error("--width-fraction must be in (0, 1]")

    if args.labels and (not args.stars or len(args.labels) != len(args.stars)):
        parser.error("supply one --labels entry per --stars plotfile")
    if args.stars:
        labels = args.labels or [""] * len(args.stars)
        compare(list(zip(labels, args.stars)), min(2, len(args.stars)), "stars",
                args.width_fraction, args.axis)

    single = [(name, pf) for name, files in (("Stationary", args.stationary),
                                             ("Rotating", args.rotating))
              for pf in files or []]
    if single:
        compare(single, 2, "single", args.width_fraction, "y")
    if args.binary:
        compare([("Binary", pf) for pf in args.binary], 1, "binary",
                args.width_fraction, "y" if args.meridional else "z")
    if not single and not args.binary and not args.stars:
        parser.error("supply at least one model")
