******************
Runtime Parameters
******************

Introduction to Runtime Parameters
==================================

Castro uses AMReX's ``ParmParse`` class to read runtime parameters
from the inputs file.  At build time, Castro and Microphysics generate
C++ code to read and access their parameters.  Problem-specific
parameters are defined separately in ``_prob_params`` (see
:doc:`creating_a_problem`).

Castro-specific parameters
--------------------------

``Source/driver/_cpp_parameters`` groups parameters by namespace.
For example, this entry defines the inputs key ``castro.small_dens``::

    @namespace: castro

    # the small density cutoff
    small_dens    Real    -1.e200

In C++, read the value with ``castro::small_dens()`` and change it
on the host with ``castro::set_small_dens(value)``.  In GPU builds,
setters keep the device copy up to date.  Strings are host-only.

Each entry has the following fields::

    name   type   default   [ifdef]

* ``name`` is the parameter name.  For backwards compatibility,
  ``(v, verbose)`` maps the inputs key ``castro.v`` to the C++ getter
  ``castro::verbose()``.
* ``type`` is ``int``, ``bool``, ``Real``, or ``string``.
* ``default`` is a single value or a pair ``(normal, debug)`` for
  regular and ``AMREX_DEBUG`` builds.
* The optional ``ifdef`` names a preprocessor macro that must be
  defined to include the parameter.

Comments immediately preceding an entry supply its documentation.

Microphysics parameters
-----------------------

The build collects the ``_parameters`` files for the selected EOS,
network, integrator, and other Microphysics modules.  These files
also group parameters by namespace and use the following format::

    name   data-type   default-value   [priority]

The optional integer ``priority`` defaults to zero.  If multiple files
define the same parameter, the highest priority takes precedence.
Microphysics also provides C++ getters and host setters.

Parameters by Namespace
=======================

.. toctree::

   runtime_parameters
