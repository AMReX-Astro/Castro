#!/usr/bin/env python

import sys

import parseparticles

import matplotlib.pyplot as plt


def main(particle_dir):

    pc = parseparticles.ParticleCollection(particle_dir)

    # this returns a dict whose keys are a unique identifier (based on
    # id and CPU) and values are the actual particle objects
    particles = pc.get_particles()

    # print out some info and test the routines
    print("number of unique particles = ", len(particles))

    fig, ax = plt.subplots()

    for _, p in particles.items():

        # get numpy arrays containing the time and coordinate
        # information for particle 0
        coords, _ = p.flatten()

        ax.scatter([coords[0,0]], [coords[1,0]], marker="x")
        ax.plot(coords[0,:], coords[1,:])

    ax.set_xlabel("x")
    ax.set_ylabel("y")

    ax.set_aspect("equal")

    fig.savefig("particle_paths.png")


if __name__ == "__main__":

    if (len(sys.argv) == 1):
        print("ERROR: no particle data directory specified\n")
        sys.exit(2)

    main(sys.argv[1])
