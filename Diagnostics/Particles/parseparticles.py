"""
 a module for parsing MAESTRO particle files

  Particle histories in MAESTRO are stored in a set of files, e.g.
  timestamp_#, where the # in the file name is the number of the CPU
  (actually MPI process) with particles.  As particles advect, they
  may jump to different CPUs, so a given particle's history may
  initially be written out in one file and then switch to a different
  file.  This module sorts the particle data to be in proper time
  order.

  This module should be imported in your own python script, for example:

    >>> import parseparticles
    >>> myparticles = parseparticles.parseParticleFile(myParticleFiles)

    where myParticleFiles is a list of the timestamp files containing
    the particle data.

    This returns a dictionary whose keys are internal ids (comprised
    of the particle's id and its origin CPU) and values are particle
    objects, which contain all of the associated information about a
    particle's history


  Usually we don't care about the original particle ID information, so
  we just strip out the particle objects into a list:

    >>> particles = myparticles.values()

    Here, each item in the list is a particle object.


  Each particle object contains data describing the particle
  identity, as well as a history.  The history itself is a list of
  ParticleInstance objects.  Each ParticleInstance object stores
  the state of the particle at an instance in time.  For example:

    >>> time = particles[n].history[i].t

    is the time associated with ParticleInstance i of particle n.
    There is a unique ParticleInstance for particle n for every
    timestep of this particle's existence.

    Coordinate information is accessed as:

    >>> x = particles[n].history[i].xyz[0]

    for the x-coordinate (xyz[1] would be y, etc.).

    State data is stored in a numpy array.  The state names
    corresponding to each data element are stored in the main particle
    object and can be looked-up via the get_var_index() method.  For
    example, to store the density of particle n at timestep i into the
    dens variable, we would do:

    >>> idens = particles[n].get_var_index("density")
    >>> dens = particles[n].history[i].data[idens]

    Any field that was stored in the original timestamp file would be
    present in the data array (and the name should be available
    via get_var_index())


  The total number of particles can be found simply as len(particles),
  and the number of ParticleInstances for a given particle can be
  found as len(particles[n].history)
"""

import sys
from pathlib import Path

import numpy


class Particle:
    """a Particle object represents a single instance of a
    particle, and will carry the position, time, and associated data.

    """

    __slots__ = ['xyz', 't', 'data']    # memory management

    def __init__(self, xyz, t, data):
        self.xyz = xyz
        self.t = t
        self.data = data

    def __str__(self):
        string = f"particle pos: ({self.xyz[0]:.5g}, {self.xyz[1]:.5g}, {self.xyz[2]:.5g})\n"
        string += f"        time: {self.t:.5g}\n"
        return string

    def __lt__(self, other):
        # we sort on time
        return self.t < other.t


class ParticleHistory:
    """a ParticleHistory object stores a history of a single particle, each
    element of which is a Particle object.

    """

    __slots__ = ["pid", "origin_cpu", "dim", "finalized",
                 "history", "data_names"]

    def __init__(self, pid, origin_cpu, dim, data_names):
        """initialize a particle object

        """

        # a Castro particle is identified by 2 numbers, the pid and
        # the CPU that it was created on.  Together, these uniquely
        # identify the particle.
        self.pid = pid
        self.origin_cpu = origin_cpu

        # dimensionality of particle data
        self.dim = dim

        # finalized is 1 when we have finished adding data and sorted
        # the history in time-order
        self.finalized = 0

        # the history list will store instances of the particle at
        # different times.
        self.history = []

        # the data_names will store the names of the data associated
        # with each particle instance
        self.data_names = list(data_names)

    def add_instance(self, xyz, t=0.0, *,
                     data_values=None):
        """add a Particle object to the particle history to store a
           single instance (in time) of this particle

        """

        if self.finalized == 1:
            print("ERROR: particle data finalized before add_instance call")
            sys.exit(2)

        xyz = numpy.asarray(xyz)

        if data_values:
            data_values = numpy.asarray(data_values)
        else:
            data_values = []

        # add this particle instance to the particle history
        self.history.append(Particle(xyz, t, data_values))

    def finalize(self):
        """Sort the particle histories in time order (since they may
        have been spread across multiple processors / files.

        finalize() should only be called after all particle data
        has been read in

        """

        # sort the history by time -- the Particle objects use
        # time as their value for comparison, so sort() should handle
        # this nicely for us.
        self.history.sort()

        self.finalized = 1

    def flatten(self):
        """Return numpy arrays with the coordinates and time for all
        instances of this particle

        """

        if not self.finalized:
            print("ERROR: particle data not finalized before flatten call")
            sys.exit(2)

        npts = len(self.history)
        coords = numpy.empty((self.dim, npts), dtype=numpy.float64)
        time = numpy.empty(npts, dtype=numpy.float64)

        for n, hist in enumerate(self.history):
            coords[:, n] = hist.xyz[:self.dim]
            time[n] = hist.t

        return coords, time

    def get_var_index(self, varname):
        """Returns the index into the history[].data array
        corresponding to the variable varname

        """

        index = self.data_names.index(varname)

        return index

    def __str__(self):
        string = (f"particle ID:           {self.pid}\n" +
                  f"particle origin CPU:   {self.origin_cpu}\n" +
                  f"dimensionality:        {self.dim}\n" +
                  f"num. stored instances: {len(self.history)}\n" +
                 "associated data: \n")

        for item in self.data_names:
            string += f"  {item}"

        string += "\n"

        return string


class ParticleCollection:
    """A collection of all the particle trajectories in a simulation.
    This is constructed from the timestamp directory that Castro
    outputs particle data to.

    """

    def __init__(self, timestamp_dir):

        timestamp_dir = Path(timestamp_dir)
        self.header = timestamp_dir / "HEADER"

        # parse the header
        fields = []
        with open(self.header) as hf:
            for line in hf:
                fields.append(line.strip())

        assert fields[0] == "part-ID"
        assert fields[1] == "origin-CPU"

        self.ipid = 0
        self.icpu = 1

        # first out the dimensionality
        assert fields[2] == "x"
        assert fields[3] == "y"
        if fields[4] == "z":
            self.dim = 3
        else:
            self.dim = 2

        self.ix = 2

        # time is next
        self.it = self.ix + self.dim

        # one velocity for each dim
        assert len([q for q in fields if q.startswith("v")]) == self.dim

        self.ivel = self.it + 1

        # other data
        self.idata = self.ivel + self.dim
        self.data_names = fields[self.idata:]
        self.num_data = len(fields) - self.idata

        # get the particle files
        self.particle_files = timestamp_dir.glob("Timestamp_*")

        # main dictionary holding all the particles
        self.particles = {}

        # this should be > then number of threads that output particle
        # info
        self.idfactor = 10000

        # parse the files
        for pfile in self.particle_files:
            self._parse_file(pfile)

        # finish up by making sure that each particle's history is
        # in proper time-order
        for pc in self.particles.values():
            pc.finalize()

    def _parse_file(self, part_file):
        """Read in all the particle data from a file and add each particle
        instance to the PARTICLES dictionary, grouping all of the history
        for a unique particle (identified by the pid and origin_cpu)
        together in a particle object in the dictionary

        """

        # read the file line by line
        with open(part_file) as pf:

            for line in pf:

                # skip blank lines
                if line.isspace():
                    continue

                # normal particle data -- first find the required particle data
                fields = [float(v) for v in line.split()]

                pid = int(fields[self.ipid])
                origin_cpu = int(fields[self.icpu])

                _id = pid * self.idfactor + origin_cpu

                xyz = fields[self.ix:self.ix+self.dim]
                time = fields[self.it]

                data_values = fields[self.idata:]

                if len(data_values) != self.num_data:
                    print("ERROR: number of data values not equal to number of names")
                    sys.exit(2)

                if not _id in self.particles:
                    p = ParticleHistory(pid, origin_cpu, self.dim, self.data_names)
                    self.particles[_id] = p

                self.particles[_id].add_instance(xyz=xyz,
                                                 t=time,
                                                 data_values=data_values)

    def get_particles(self):
        return self.particles
