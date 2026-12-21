#!/usr/bin/env python

import os
import sys
import yt
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox

# assume that our data is in CGS
from yt.units import cm


def colorbar_locator(image_axes):
    def locate(cax, renderer):
        # Match the image's actual height after its fixed aspect is applied,
        # while keeping the colorbar column allocated by constrained layout.
        image_axes.apply_aspect()
        image_box = image_axes.get_position()
        colorbar_box = cax.get_position(original=True)
        return Bbox.from_extents(colorbar_box.x0, image_box.y0,
                                 colorbar_box.x1, image_box.y1)

    return locate


plotfile = sys.argv[1]

# slice plot of temperature
ds = yt.load(plotfile)

xctr = 0.5*(ds.domain_left_edge[0] + ds.domain_right_edge[0])
L_x = ds.domain_right_edge[0] - ds.domain_left_edge[0]

vfrac = 0.5

L_y = vfrac * (ds.domain_right_edge[1] - ds.domain_left_edge[1])
ymin = ds.domain_left_edge[1]
ymax = ds.domain_left_edge[1] + L_y
yctr = 0.5 * (ymin + ymax)


figsize = (8.0, 9.0)

fig = plt.figure(figsize=figsize, layout="constrained")
fig.get_layout_engine().set(w_pad=0.02, wspace=0.0)

# Give each image and colorbar a GridSpec slot so constrained layout can
# reserve space for the colorbar ticks and labels between image columns.
grid = fig.add_gridspec(3, 4, width_ratios=[1, 0.04, 1, 0.04])


fields = ["density", "magvel", "MachNumber", "Temp", "X(Mg24)", "enuc"]

for i, f in enumerate(fields):

    sp = yt.SlicePlot(ds, "z", f,
                      center=[xctr, yctr, 0.0*cm],
                      width=[L_x, L_y, 0.0*cm],
                      origin="native", fontsize="10")
    sp.set_buff_size((2000,2000))

    if f == "pressure":
        sp.set_log(f, False)

    elif f == "magvel":
        sp.set_log(f, False)
        #sp.set_zlim(f, 1.e-3, 2.5e-2)
        sp.set_cmap(f, "magma")

    elif f == "Gamma_1":
        sp.set_log(f, False)
        #sp.set_zlim(f, 1.e-3, 2.5e-2)

    elif f == "Temp":
        sp.set_log(f, False)
        #sp.set_zlim(f, 1.e-3, 2.5e-2)

    elif f == "X(C12)":
        sp.set_cmap(f, "plasma")
        #sp.set_log(f, False)
        #sp.set_zlim(f, 1.e-3, 2.5e-2)

    elif f == "enuc":
        sp.set_cmap(f, "bwr")
        sp.set_log(f, linthresh=1.e8)
        sp.set_zlim(f, -1.e13, 1.e13)

    if f == "density":
        sp.annotate_grids()

    sp.set_axes_unit("cm")

    plot = sp.plots[f]
    row, col = divmod(i, 2)
    plot.figure = fig
    plot.axes = fig.add_subplot(grid[row, 2 * col])
    plot.cax = fig.add_subplot(grid[row, 2 * col + 1])
    sp._setup_plots()

    # yt sets explicit axes positions, which removes them from layout.
    # Restore their GridSpec slots and let constrained layout place them.
    for ax, slot in ((plot.axes, grid[row, 2 * col]),
                     (plot.cax, grid[row, 2 * col + 1])):
        ax.set_subplotspec(slot)
        ax.set_in_layout(True)

    # Keep aspect-ratio whitespace on the left, away from the colorbar.
    plot.axes.set_anchor("E")
    plot.cax.set_axes_locator(colorbar_locator(plot.axes))
    # Keep the scientific-notation multiplier from reserving space on the
    # image side of the colorbar.
    plot.cax.yaxis.get_offset_text().set_horizontalalignment("left")

    # Show coordinate labels only along the outside of the image grid.
    if row < 2:
        plot.axes.set_xlabel("")
        plot.axes.tick_params(axis="x", labelbottom=False)
        plot.axes.xaxis.offsetText.set_visible(False)
    if col > 0:
        plot.axes.set_ylabel("")
        plot.axes.tick_params(axis="y", labelleft=False)
        plot.axes.yaxis.offsetText.set_visible(False)

# yt also changes the figure size when setting up each slice.
fig.set_size_inches(figsize)
fig.savefig(f"{os.path.basename(plotfile)}_slice.png",
            bbox_inches="tight")
