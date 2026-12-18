# `LoopAdvection`

This is the magnetic loop advection test from Gardiner & Stone (2005).
a magnentic flux frozen into a uniform medium (constant denstiy and
pressure) is advected for one period.  The vector potential is
initialized in the z-direction, making the field have x and y
components.

The domain is 1 x 0.5 x 0.125 in size (2x wider in x then y, with it
squashed in the vertical / z-direction).  The advective velocity has
the same 2:1 in x:y meaning that the loop should return to its
starting position after 1 s of evolution.

This setup as also used in Miniati & Martin in section 3.3.3

## Analysis scripts

`analysis/loop.py` can be used to visualize the magnetic pressure.
