#!/usr/bin/env python

"""Generate read-only problem getters and host setters from _prob_params.

Each row contains a name, type, default, optional input flag (y or n),
and optional array length (an integer or nspec). Only numeric fields
are copied to the device.
"""

import argparse
import os
import re
import sys

import runtime_parameters as rp

CXX_HEADER = """
#ifndef PROBLEM_PARAMETERS_H
#define PROBLEM_PARAMETERS_H
#include <string>
#include <AMReX_Gpu.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>
#include <network_properties.H>

"""

CXX_FOOTER = """
#endif
"""


def get_next_line(fin):
    """return the next, non-blank line, with comments stripped"""
    line = fin.readline()

    pos = line.find("#")

    while (pos == 0 or line.strip() == "") and line:
        line = fin.readline()
        pos = line.find("#")

    if pos == -1:
        return line.strip()
    return line[:pos]


def parse_param_file(params_list, param_file):
    """read all the parameters in the prob_param_files and add valid
    parameters to the params list.  This returns the parameter list.

    """

    namespace = "problem"

    try:
        f = open(param_file)
    except FileNotFoundError:
        sys.exit(f"write_probdata.py: ERROR: file {param_file} does not exist")

    line = get_next_line(f)

    err = 0

    while line and not err:

        # this splits the line into separate fields.  A field is a
        # single word or a pair in parentheses like "(a, b)"
        fields = re.findall(r'[\w\"\+\./\-]+|\([\w+\./\-]+\s*,\s*[\w\+\.\-]+\)', line)

        if len(fields) < 3:
            print("write_probdata.py: ERROR: missing one or more fields in parameter definition.")
            err = 1
            continue

        name = fields[0]
        dtype = fields[1]
        default = fields[2]

        current_param = rp.Param(name, dtype, default,
                                 namespace=namespace)

        # optional field: in namelist
        try:
            in_namelist_in = fields[3]
            if in_namelist_in in ["y", "Y"]:
                in_namelist = True
            else:
                in_namelist = False

        except IndexError:
            in_namelist = False


        # optional field: size
        try:
            size = fields[4]
        except IndexError:
            size = 1

        current_param.in_namelist = in_namelist
        current_param.size = size

        # check to see if this parameter is defined in the current
        # list if we delete the old one and take the new one (we
        # assume that later files automatically have higher
        # priority)
        p_names = [p.name for p in params_list]
        try:
            idx = p_names.index(current_param.name)
        except ValueError:
            pass
        else:
            params_list.pop(idx)

        if not err == 1:
            params_list.append(current_param)

        line = get_next_line(f)

    return err


def abort(outfile):
    """ abort exits when there is an error.  A dummy stub file is written
    out, which will cause a compilation failure """

    fout = open(outfile, "w")
    fout.write("There was an error parsing the parameter files")
    fout.close()
    sys.exit(1)


def write_probin(prob_param_files, cxx_prefix):
    """write_probin will read through the list of parameter files and
    C++ header and source files to manage the runtime parameters"""

    params = []

    print(" ")
    print(f"write_probdata.py: creating prob_param C++ files")

    # read the parameters defined in the parameter files

    for f in prob_param_files:
        err = parse_param_file(params, f)
        if err:
            abort(f"Error parsing {f}")


    # now handle the C++ -- we need to write a header and a .cpp file
    # for the parameters

    cxx_base = os.path.basename(cxx_prefix)

    numeric = [p for p in params if p.dtype != "string"]
    strings = [p for p in params if p.dtype == "string"]
    for p in numeric:
        if p.size == "nspec":
            p.size = "NumSpec"

    with open(f"{cxx_prefix}_parameters.H", "w") as header:
        header.write(CXX_HEADER)
        header.write(f"void init_{cxx_base}_parameters ();\n\n")
        header.write("namespace problem {\n\n")
        header.write("struct NumericParameters {\n")
        for p in numeric:
            suffix = f"[{p.size}]" if p.is_array() else ""
            header.write(f"    {p.get_cxx_decl()} {p.name}{suffix};\n")
        header.write("};\n\nstruct Parameters : NumericParameters {\n")
        for p in strings:
            header.write(f"    std::string {p.name};\n")
        header.write("""};

namespace detail {
extern Parameters const& host;
#ifdef AMREX_USE_GPU
extern AMREX_DEVICE_GLOBAL_VARIABLE(NumericParameters, device);
#endif

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
NumericParameters const& values () noexcept
{
    AMREX_IF_ON_HOST((return host;))
#ifdef AMREX_USE_SYCL
    AMREX_IF_ON_DEVICE((return device.get();))
#else
    AMREX_IF_ON_DEVICE((return device;))
#endif
}
}

""")
        # Deleted overloads prevent bare getters and setters converting to bool.
        for p in params:
            if p.dtype == "string":
                header.write(f"void {p.name} (int) = delete;\n"
                             f"inline std::string const& {p.name} () {{ return detail::host.{p.name}; }}\n\n")
            else:
                result = "auto const&" if p.is_array() else p.get_cxx_decl()
                header.write(f"AMREX_GPU_HOST_DEVICE void {p.name} (int) = delete;\n"
                             "AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE\n"
                             f"{result} {p.name} () noexcept {{ return detail::values().{p.name}; }}\n\n")
            args = "int index, " if p.is_array() else ""
            dtype = "std::string const&" if p.dtype == "string" else p.get_cxx_decl()
            header.write(f"void set_{p.name} () = delete;\n"
                         f"void set_{p.name} ({args}{dtype} value);\n\n")
        header.write("}\n")
        header.write(CXX_FOOTER)

    with open(f"{cxx_prefix}_job_info_tests.H", "w") as job_info:
        for p in params:
            if p.in_namelist and not p.is_array():
                p.nm_pre = "problem::detail::host."
                job_info.write(p.get_job_info_test())

    with open(f"{cxx_prefix}_parameters.cpp", "w") as source:
        source.write(f"#include <{cxx_base}_parameters.H>\n")
        source.write("""#include <parameter_update.H>
#include <AMReX_ParmParse.H>

namespace problem {
namespace detail {
#ifdef AMREX_USE_GPU
AMREX_DEVICE_GLOBAL_VARIABLE(NumericParameters, device);
#endif
namespace {
Parameters current{};
}
Parameters const& host = current;

void publish ()
{
#ifdef AMREX_USE_GPU
    NumericParameters const& values = current;
    parameter_update::publish(device, values);
#endif
}
}

""")
        for p in params:
            args = "int index, " if p.is_array() else ""
            index = "[index]" if p.is_array() else ""
            dtype = "std::string const&" if p.dtype == "string" else p.get_cxx_decl()
            source.write(f"void set_{p.name} ({args}{dtype} value)\n{{\n"
                         f"    detail::current.{p.name}{index} = value;\n")
            if p.dtype != "string":
                source.write("    detail::publish();\n")
            source.write("}\n\n")
        source.write("}\n\n")
        source.write(f"void init_{cxx_base}_parameters ()\n{{\n")
        source.write("""    using namespace amrex;
    auto& params = problem::detail::current;
    amrex::ParmParse pp("problem");
""")
        for p in params:
            p.nm_pre = "params."
            if p.is_array():
                source.write(f"    for (auto& e : params.{p.name}) {{\n"
                             f"        e = {p.default_format()};\n"
                             "    }\n")
            else:
                source.write(f"    {p.get_default_string()}")
            if p.in_namelist:
                source.write(f"    {p.get_query_string()}")
            source.write("\n")
        source.write("    problem::detail::publish();\n}\n")


def main():

    parser = argparse.ArgumentParser()
    parser.add_argument('-p', type=str, help='problem parameter file names (space separated in quotes)')
    parser.add_argument('--cxx_prefix', type=str, default="prob",
                        help="a name to use in the C++ file names")

    args = parser.parse_args()

    prob_params = args.p.split()

    write_probin(prob_params, args.cxx_prefix)

if __name__ == "__main__":
    main()
