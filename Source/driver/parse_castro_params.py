#!/usr/bin/env python

"""Generate runtime parameter getters and host setters for all namespaces.
The query and job_info headers use the same storage for each parameter.

parameters have the format:

  name  type  default  [ifdef]

the first three (name, type, default) are mandatory:

  name: the name of the parameter.  This will be the same name as the
    variable in C++ unless a pair is specified as (name, cpp_name)

  type: the C++ data type (int, bool, Real, string)

  default: the default value.  If specified as a pair, (a, b), then
    the first value is the normal default and the second is for
    debug mode (#ifdef AMREX_DEBUG)

the next are optional:

   ifdef: only define this parameter if the name provided is #ifdef-ed

Any line beginning with a "#" is ignored

Commands begin with a "@":

   @namespace: sets the namespace that these will be under (see below)

     e.g. @namespace castro

Note: categories listed in the input file aren't used for code generation
but are used for the documentation generation


Numeric getters select host or device storage. Strings stay on the host.
"""

import argparse
import re
import sys

import runtime_parameters as rp

CWARNING = """
// This file is automatically created by parse_castro_params.py at build time.
// To update or add runtime parameters, please edit _cpp_parameters and rebuild.\n
"""

def read_param_file(infile):

    params = []

    namespace = None

    try:
        f = open(infile, encoding="UTF-8")
    except OSError:
        sys.exit("error opening the input file")

    for line in f:
        if line[0] == "#":
            continue

        if line.strip() == "":
            continue

        if line[0] == "@":
            # this is a command
            cmd, value = line.split(":")
            if cmd == "@namespace":
                fields = value.split()
                namespace = fields[0]

            else:
                sys.exit("invalid command")

            continue

        # this splits the line into separate fields.  A field is a
        # single word or a pair in parentheses like "(a, b)"
        fields = re.findall(r'[\w\"\+\.-]+|\([\w+\.-]+\s*,\s*[\w\+\.-]+\)', line)

        name = fields[0]
        if name[0] == "(":
            name, cpp_var_name = re.findall(r"\w+", name)
        else:
            cpp_var_name = name

        dtype = fields[1].lower()

        default = fields[2]
        if default[0] == "(":
            default, debug_default = re.findall(r"\w+", default)
        else:
            debug_default = None

        try:
            ifdef = fields[3]
        except IndexError:
            ifdef = None

        if namespace is None:
            sys.exit("namespace not set")

        params.append(rp.Param(name, dtype, default,
                               cpp_var_name=cpp_var_name,
                               namespace=namespace,
                               debug_default=debug_default,
                               ifdef=ifdef))


    return params


def write_group(stream, fields, render, *, blank_after_endif=False):
    """Keep the same preprocessor guards in each generated file."""
    for flag in sorted({p.ifdef for p in fields}, key=repr):
        if flag:
            stream.write(f"#ifdef {flag}\n")
        for p in fields:
            if p.ifdef == flag:
                stream.write(render(p))
        if flag:
            stream.write("#endif\n")
            if blank_after_endif:
                stream.write("\n")


def write_accessors(header, source, fields):
    """Generate host setters and host/device getters for one parameter group."""
    numeric = [p for p in fields if p.dtype != "string"]
    strings = [p for p in fields if p.dtype == "string"]
    header.write("""namespace detail {
struct Values {
""")
    # Group by type before feature guards to keep the device copy compact.
    for dtype in sorted({p.dtype for p in numeric}, reverse=True):
        write_group(header, [p for p in numeric if p.dtype == dtype],
                    lambda p: f"    {p.get_cxx_decl()} {p.cpp_var_name};\n")
    header.write("""};

/// Read-only reference to the host parameters. Setters update the underlying object.
extern Values const& host;

/// GPU kernels have read-only access to a separate copy. The host updates
/// this copy after parsing and whenever a setter changes a value.
#ifdef AMREX_USE_SYCL
extern AMREX_DEVICE_GLOBAL_VARIABLE(Values, device);
#elif defined(AMREX_USE_GPU)
extern AMREX_GPU_CONSTANT Values device;
#endif

/// The compiler selects the read-only reference returned to each getter.
/// CPU code reads the host object and GPU code reads the device copy.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Values const& values () noexcept
{
    AMREX_IF_ON_HOST((return host;))
#ifdef AMREX_USE_SYCL
    AMREX_IF_ON_DEVICE((return device.get();))
#else
    AMREX_IF_ON_DEVICE((return device;))
#endif
}
}

void read_parameters (amrex::ParmParse& pp);

""")
    source.write("""namespace detail {
#ifdef AMREX_USE_SYCL
AMREX_DEVICE_GLOBAL_VARIABLE(Values, device);
#elif defined(AMREX_USE_GPU)
AMREX_GPU_CONSTANT Values device;
#endif

namespace {
Values current{};

/// Publish the entire group once after parsing or after a host update.
void publish ()
{
#ifdef AMREX_USE_GPU
    parameter_update::publish(device, current);
#endif
}

""")
    write_group(source, strings, lambda p: f"std::string {p.cpp_var_name};\n")
    source.write("}\nValues const& host = current;\n}\n\n")
    source.write("/// Read all inputs before the first device copy.\n"
                 "void read_parameters (amrex::ParmParse& pp)\n{\n")
    for p in fields:
        p.nm_pre = "detail::" if p.dtype == "string" else "detail::current."
    write_group(source, fields, lambda p: p.get_default_string() + p.get_query_string())
    source.write("    detail::publish();\n}\n\n")

    def accessors(p):
        """Emit the public API and keep all mutable data in the source file."""
        var = p.cpp_var_name
        # A lone function decays to a pointer, so "if (do_hydro)" is
        # always true. An overload set needs a target signature instead,
        # even after a using declaration or macro expansion.
        qualifier = "" if p.dtype == "string" else "AMREX_GPU_HOST_DEVICE "
        guard = (f"{qualifier}void {var} (int) = delete;\n"
                 f"void set_{var} () = delete;\n")
        if p.dtype == "string":
            return (guard + f"std::string const& {var} ();\n"
                    f"void set_{var} (std::string const& value);\n")
        return (guard + f"AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE {p.get_cxx_decl()} {var} () noexcept "
                f"{{ return detail::values().{var}; }}\n"
                f"void set_{var} ({p.get_cxx_decl()} value);\n")

    def definitions(p):
        """Only changed numeric values require a copy."""
        var = p.cpp_var_name
        if p.dtype == "string":
            return (f"std::string const& {var} () {{ return detail::{var}; }}\n"
                    f"void set_{var} (std::string const& value) {{ detail::{var} = value; }}\n")
        return (f"void set_{var} ({p.get_cxx_decl()} value)\n{{\n"
                f"    if (detail::current.{var} != value) {{\n"
                f"        detail::current.{var} = value;\n"
                "        detail::publish();\n    }\n}\n")

    write_group(header, fields, accessors, blank_after_endif=True)
    write_group(source, fields, definitions)


def write_headers_and_source(params, out_directory):
    """Generate storage, input queries and job_info output for each group."""
    with open(f"{out_directory}/runtime_params.cpp", "w", encoding="UTF-8") as source:
        source.write(CWARNING)
        source.write("#include <castro_limits.H>\n#include <parameter_update.H>\n#include <AMReX_ParmParse.H>\n")
        source.write('using amrex::literals::operator""_rt;\n')
        for name in sorted({p.namespace for p in params}):
            fields = [p for p in params if p.namespace == name]
            source.write(f"#include <{name}_params.H>\nnamespace {name} {{\n")
            with open(f"{out_directory}/{name}_params.H", "w", encoding="UTF-8") as header:
                guard = f"CASTRO_{name.upper()}_PARAMS_H"
                header.write(f"#ifndef {guard}\n#define {guard}\n")
                header.write(CWARNING)
                header.write("#include <AMReX_REAL.H>\n#include <AMReX_Gpu.H>\n")
                header.write("#include <string>\n")
                header.write("#include <AMReX_ParmParse.H>\n")
                header.write(f"namespace {name} {{\n")
                write_accessors(header, source, fields)
                header.write("}\n#endif\n")
            source.write("}\n\n")

            with open(f"{out_directory}/{name}_queries.H", "w", encoding="UTF-8") as queries:
                queries.write(CWARNING)
                queries.write(f"{name}::read_parameters(pp);\n")

            def job_entry(p):
                """Use the same getters for output as for application reads."""
                p.nm_pre = f"{name}::"
                key = f"{name}::{p.cpp_var_name}"
                return p.get_job_info_test().replace(key, key + "()")

            with open(f"{out_directory}/{name}_job_info_tests.H", "w", encoding="UTF-8") as job_info:
                write_group(job_info, fields, job_entry)


def main():
    """the main driver"""
    parser = argparse.ArgumentParser()
    parser.add_argument("-o", type=str, default=None,
                        help="output directory for the generated files")
    parser.add_argument("input_file", type=str, nargs=1,
                        help="input file containing the list of parameters we will define")

    args = parser.parse_args()

    p = read_param_file(args.input_file[0])
    write_headers_and_source(p, args.o)

if __name__ == "__main__":
    main()
