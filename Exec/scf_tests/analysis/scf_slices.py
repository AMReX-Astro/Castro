"""Compare t=0 density slices from the single_star and binary SCF tests.

Pass two plotfiles per model, in order of increasing resolution. Run with
max_step=0 amr.plot_files_output=1 amr.plot_int=1 amr.plot_vars=density
amr.derive_plot_vars=NONE. Use the same domain for both resolutions.
"""

import argparse

import matplotlib
matplotlib.use("agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from mpl_toolkits.axes_grid1 import ImageGrid
import yt


def compare(rows, binary=False, meridional=False, width_fraction=1.0):
    """Use the wdmerger_slice and subch_res_compare ImageGrid layout."""
    field = "density"
    ncols = 1 if binary else 2
    nrows = 2 if binary else len(rows)
    fig = plt.figure(figsize=(11, 5 * nrows))
    grid = ImageGrid(fig, 111, nrows_ncols=(nrows, ncols), axes_pad=0.52,
                     label_mode="L", cbar_mode="single", cbar_pad=0.18,
                     cbar_size="3%")

    axis = "z" if binary and not meridional else "y"
    width = None
    for row, (label, plotfiles) in enumerate(rows):
        for col, pf in enumerate(plotfiles):
            ds = yt.load(pf)
            if ds.current_time != 0 or ds.dimensionality != 3:
                raise ValueError(f"{pf} must be a 3D plotfile at t = 0")

            if width is None:
                length = width_fraction * ds.domain_width[0]
                width = (length, length / 2 if axis == "z" else length)

            slc = yt.SlicePlot(ds, axis, field,
                               center="c", width=width, fontsize=14)
            if axis == "y":
                slc.swap_axes()  # Put the rotation axis (z) vertically.
            slc.set_axes_unit("km")
            slc.set_buff_size((2048, 1024) if axis == "z" else (1024, 1024))
            slc.set_log(field, True)
            slc.set_zlim(field, 1.e3, 3.e7 if binary else 2.e6)
            slc.set_cmap(field, "magma")

            plot = slc.plots[field]
            plot.figure = fig
            plot.axes = grid[2 * row + col].axes
            plot.cax = grid.cbar_axes[0]
            slc.render()

            if binary and meridional:
                # Crop after swapping axes to keep the same x range as the orbital slice.
                half_height = length.to_value("km") / 4
                plot.axes.set_ylim(-half_height, half_height)
            plot.axes.ticklabel_format(style="plain", axis="both")
            plot.axes.xaxis.set_major_locator(MaxNLocator(4))
            n = ds.domain_dimensions[0]
            dx = ds.index.get_smallest_dx().to_value("km")
            mesh = rf"${n}^3$"
            if ds.index.max_level:
                mesh += f" + {ds.index.max_level} AMR level" + ("s" if ds.index.max_level > 1 else "")
            plot.axes.set_title(rf"{label}    {mesh}    $\Delta x = {dx:.5g}$ km", fontsize=12)

    grid[0].text(0.04, 0.93, r"$t = 0$ s", transform=grid[0].transAxes,
                 color="white", fontsize=12, va="top")
    name = "binary" if binary else "single"
    fig.savefig(f"scf_{name}.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for model in ("stationary", "rotating", "binary"):
        parser.add_argument(f"--{model}", nargs=2, metavar=("COARSE", "FINE"))
    parser.add_argument("--meridional", action="store_true",
                        help="show the binary in the x-z plane through the rotation axis")
    parser.add_argument("--width-fraction", type=float, default=1.0,
                        help="fraction of the domain width to display")
    args = parser.parse_args()
    if not 0 < args.width_fraction <= 1:
        parser.error("--width-fraction must be in (0, 1]")

    single = [(name, files) for name, files in (("Stationary", args.stationary),
                                                ("Rotating", args.rotating)) if files]
    if single:
        compare(single, width_fraction=args.width_fraction)
    if args.binary:
        compare([("Binary", args.binary)], binary=True, meridional=args.meridional,
                width_fraction=args.width_fraction)
    if not single and not args.binary:
        parser.error("supply at least one pair of plotfiles")
