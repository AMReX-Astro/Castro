#!/usr/bin/env python

import sys
import parseparticles

import matplotlib.pyplot as plt


def main(files):

    # this returns a dict whose keys are a unique identifier (based on
    # id and CPU) and values are the actual particle objects
    particlesDict = parseparticles.parse_particle_file(files)

    # get just the particle objects
    particles = particlesDict.values()

    # print out some info and test the routines
    print("number of unique particles = ", len(particles))

    fig, ax = plt.subplots()

    for n in range(len(particles)):

        # get numpy arrays containing the time and coordinate
        # information for particle 0
        coords, _ = particles[n].flatten()

        ax.scatter([coords[0,0]], [coords[1,0]], marker="x")
        ax.plot(coords[0,:], coords[1,:])

    ax.set_xlabel("x")
    ax.set_ylabel("y")

    ax.set_aspect("equal")

    fig.savefig("particle_paths.png")


if __name__ == "__main__":

    if (len(sys.argv) == 1):
        print("ERROR: no particle data files specified\n")
        sys.exit(2)

    main(sys.argv[1:])
