#!/usr/bin/env python

"""Generate the host parameter struct and per-namespace numeric snapshots.
The query and job_info headers both access the owning struct.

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


The generated files are <struct_name>_type.H and, for each namespace,
<name>_queries.H and <name>_job_info_tests.H.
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

def write_headers_and_source(params, out_directory, struct_name, without_castro_class):

    # Static members of Castro, keyed by the input file namespace.
    members = {"castro": "cp", "gravity": "gp", "radiation": "rp",
               "diffusion": "dp", "particles": "partp", "radsolve": "rsp"}
    for p in params:
        if without_castro_class:
            p.nm_pre = f"{struct_name}.{p.namespace}."
        else:
            p.nm_pre = f"Castro::{members[p.namespace]}."

    # find all the namespaces
    namespaces = sorted({q.namespace for q in params})

    for nm in namespaces:

        params_nm = [q for q in params if q.namespace == nm]
        # sort by repr since None may be present
        ifdefs = sorted({q.ifdef for q in params_nm}, key=repr)

        with open(f"{out_directory}/{nm}_queries.H", "w", encoding="UTF-8") as queries, \
             open(f"{out_directory}/{nm}_job_info_tests.H", "w", encoding="UTF-8") as job_info:
            queries.write(CWARNING)
            for flag in ifdefs:
                if flag:
                    queries.write(f"#ifdef {flag}\n")
                    job_info.write(f"#ifdef {flag}\n")
                for p in params_nm:
                    if p.ifdef == flag:
                        queries.write(p.get_default_string())
                        queries.write(p.get_query_string())
                        queries.write("\n")
                        job_info.write(p.get_job_info_test())
                if flag:
                    queries.write("#endif\n")
                    job_info.write("#endif\n")

    # now write a single file that contains all of the parameter structs
    # to minimize padding, we want to sort on type

    try:
        sf = open(f"{out_directory}/{struct_name}_type.H", "w", encoding="UTF-8")
    except OSError:
        sys.exit(f"unable to open {struct_name}_type.H for writing")

    sf.write(CWARNING)
    sf.write(f"#ifndef {struct_name.upper()}_TYPE_H\n")
    sf.write(f"#define {struct_name.upper()}_TYPE_H\n\n")

    sf.write("#include <castro_limits.H>\n#include <type_traits>\n\n")
    # Keep host strings out of the numeric base copied into device lambdas.
    for nm in namespaces:
        fields = [p for p in params if p.namespace == nm]
        for strings in (False, True):
            if strings:
                sf.write(f"struct {nm}_t : {nm}_values {{\n")
            else:
                sf.write(f"struct {nm}_values {{\n")
            group = [p for p in fields if (p.dtype == "string") == strings]
            for flag in sorted({p.ifdef for p in group}, key=repr):
                if flag:
                    sf.write(f"#ifdef {flag}\n")
                for p in sorted(group, key=lambda p: p.dtype):
                    if p.ifdef == flag:
                        sf.write(p.get_struct_entry())
                if flag:
                    sf.write("#endif\n")
            if strings:
                sf.write(f"    [[nodiscard]] {nm}_values values() const noexcept {{ return *this; }}\n")
            sf.write("};\n")
            if not strings:
                sf.write(f"static_assert(std::is_trivially_copyable_v<{nm}_values>);\n")
            sf.write("\n")

    # Standalone utilities have no Castro class to own the groups.
    if without_castro_class:
        sf.write(f"struct {struct_name}_t {{\n")
        for nm in namespaces:
            sf.write(f"    {nm}_t {nm};\n")
        sf.write("};\n\n")

    sf.write("#endif\n")
    sf.close()


def main():
    """the main driver"""
    parser = argparse.ArgumentParser()
    parser.add_argument("-o", type=str, default=None,
                        help="output directory for the generated files")
    parser.add_argument("-s", type=str, default="params",
                        help="name for the name struct that will hold the parameters")
    parser.add_argument("--without-castro-class", action="store_true", help="don't include Castro:: in the struct namespace")
    parser.add_argument("input_file", type=str, nargs=1,
                        help="input file containing the list of parameters we will define")

    args = parser.parse_args()

    p = read_param_file(args.input_file[0])
    write_headers_and_source(p, args.o, args.s, args.without_castro_class)

if __name__ == "__main__":
    main()
