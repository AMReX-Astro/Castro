#!/usr/bin/env python

# a simple routine to parse particle files and dump out the particle
# histories into separate files (1 file per particle) so that they can
# be plotted elsewhere

import sys
import parseparticles


#-----------------------------------------------------------------------------
def main(particle_dir):

    pc = parseparticles.ParticleCollection(particle_dir)

    # this returns a dict whose keys are a unique identifier (based on
    # id and CPU) and values are the actual particle objects
    particles = pc.get_particles()

    # loop over ParticleHistory in the ParticleCollection
    for n, ph in enumerate(particles.values()):

        dim = ph.dim

        # output to a file
        with open(f"particle_history.{n:03d}", "w") as of:

            # header
            for line in str(ph).split("\n"):
                of.write(f"# {line}\n")

            # column labels
            if dim == 1:
                of.write(f"# {'time':20s} {'x':20s}\n")
            elif dim == 2:
                of.write(f"# {'time':20s} {'x':20s} {'y':20s}\n")
            else:
                of.write(f"# {'time':20s} {'x':20s} {'y':20s} {'z':20s}\n")

            # t, x, [y, [z]] in columns
            for p in ph.history:

                if dim == 1:
                    of.write(f"  {p.t:20.10f} {p.xyz[0]:20.10f}\n")
                elif dim == 2:
                    of.write(f"  {p.t:20.10f} {p.xyz[0]:20.10f} {p.xyz[1]:20.10f}\n")
                else:
                    of.write(f"  {p.t:20.10f} {p.xyz[0]:20.10f} {p.xyz[1]:20.10f} {p.xyz[2]:20.10f}\n")

if __name__== "__main__":

    if (len(sys.argv) == 1):
        print("ERROR: no particle directory specified\n")
        sys.exit(2)

    main(sys.argv[1])
