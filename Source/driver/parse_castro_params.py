#!/usr/bin/env python

"""Generate runtime parameters and numeric snapshots for device captures.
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


All groups get query and job_info headers. Numeric types are defined in
<struct_name>_type.H. The numeric objects and individual strings are declared
in <struct_name>_members.H. Other groups retain their namespace globals.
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


def write_group(stream, fields, render):
    """Keep the same preprocessor guards in each generated file."""
    for flag in sorted({p.ifdef for p in fields}, key=repr):
        if flag:
            stream.write(f"#ifdef {flag}\n")
        for p in fields:
            if p.ifdef == flag:
                stream.write(render(p))
        if flag:
            stream.write("#endif\n")


def write_struct(stream, name, fields):
    """Generate a trivially copyable group of numeric parameters."""
    numeric = sorted((p for p in fields if p.dtype != "string"), key=lambda p: p.dtype)

    stream.write(f"struct {name}_values {{\n")
    write_group(stream, numeric, lambda p: p.get_struct_entry())
    stream.write("};\n")
    stream.write(f"static_assert(std::is_trivially_copyable_v<{name}_values>);\n\n")


def write_globals(source, out_directory, name, fields, member=None, owner="Castro::"):
    """Expose struct fields as host references and leave other groups managed."""
    def declaration(p, external=False):
        """Declare a host alias or bind it to the parameter's only storage."""
        if member is None:
            return p.get_declare_string(with_extern=external)
        var = p.cpp_var_name
        alias = f"{p.get_cxx_decl()}& {var}"
        if external:
            return f"extern {alias};\n"
        prefix = "" if p.dtype == "string" else f"{member}."
        return f"{alias} = {owner}{prefix}{var};\n"

    with open(f"{out_directory}/{name}_params.H", "w", encoding="UTF-8") as header:
        header.write(CWARNING)
        header.write("#pragma once\n#include <AMReX_REAL.H>\n#include <AMReX_Gpu.H>\n")
        header.write("#include <castro_limits.H>\n#include <string>\n\n")
        header.write(f"namespace {name} {{\n")
        write_group(header, fields, lambda p: declaration(p, external=True))
        header.write("}\n")

    source.write(f"#include <{name}_params.H>\n")
    source.write(f"namespace {name} {{\n")
    write_group(source, fields, declaration)
    source.write("}\n\n")


def write_headers_and_source(params, out_directory, struct_name, without_castro_class):
    """Generate parameter storage, input queries and job_info output for each group."""
    members = {"castro": "cp", "gravity": "gp"}
    owner = "::" if without_castro_class else "Castro::"

    storage = "inline " if without_castro_class else "inline static "
    with open(f"{out_directory}/{struct_name}_members.H", "w", encoding="UTF-8") as declarations, \
         open(f"{out_directory}/{struct_name}_type.H", "w", encoding="UTF-8") as types, \
         open(f"{out_directory}/runtime_params.cpp", "w", encoding="UTF-8") as source:
        declarations.write(CWARNING)
        types.write(CWARNING)
        types.write("#pragma once\n#include <AMReX_REAL.H>\n#include <castro_limits.H>\n")
        types.write("#include <string>\n#include <type_traits>\n\n")
        types.write('using amrex::literals::operator""_rt;\n\n')
        source.write(CWARNING)
        source.write("#include <struct_params.H>\n" if without_castro_class else "#include <Castro.H>\n")

        for name in sorted({p.namespace for p in params}):
            fields = [p for p in params if p.namespace == name]
            if name in members:
                declarations.write(f"{storage}{name}_values {members[name]};\n")
                strings = [p for p in fields if p.dtype == "string"]
                write_group(declarations, strings, lambda p: f"{storage}{p.get_struct_entry(indent=0)}")
                write_struct(types, name, fields)
            write_globals(source, out_directory, name, fields, members.get(name), owner)

            with open(f"{out_directory}/{name}_queries.H", "w", encoding="UTF-8") as queries:
                queries.write(CWARNING)
                write_group(queries, fields, lambda p: p.get_default_string() + p.get_query_string() + "\n")

            with open(f"{out_directory}/{name}_job_info_tests.H", "w", encoding="UTF-8") as job_info:
                write_group(job_info, fields, lambda p: p.get_job_info_test())


def main():
    """the main driver"""
    parser = argparse.ArgumentParser()
    parser.add_argument("-o", type=str, default=None,
                        help="output directory for the generated files")
    parser.add_argument("-s", type=str, default="params",
                        help="prefix of the generated type header")
    parser.add_argument("--without-castro-class", action="store_true", help="use standalone cp and gp objects")
    parser.add_argument("input_file", type=str, nargs=1,
                        help="input file containing the list of parameters we will define")

    args = parser.parse_args()

    p = read_param_file(args.input_file[0])
    write_headers_and_source(p, args.o, args.s, args.without_castro_class)

if __name__ == "__main__":
    main()
