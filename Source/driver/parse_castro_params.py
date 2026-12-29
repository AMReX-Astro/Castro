#!/usr/bin/env python

"""This script parses the list of C++ runtime parameters and writes
the necessary header and source files to make them available in
Castro's C++ routines.  They are available in 2 ways: as global
parameter and in the form of a single struct.

parameters have the format:

  name  type  default  [ifdef]  [struct_only]

Append struct_only after migrating all uses of a parameter to the struct.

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


For a namespace, name, we write out:

  -- name_params.H  (for castro, included in Castro.H):
     sets up the namespace and extern parameters

  -- name_queries.H  (for castro, included in Castro.cpp):
     does the parmparse query to override the default in C++

  -- name_job_info_tests.H
     this tests the current value against the default and outputs
     into a file

  -- runtime_params.cpp
     has the actual definition of the variables (without extern)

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

        struct_only = len(fields) > 3 and fields[-1] == "struct_only"
        if struct_only:
            fields.pop()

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
        params[-1].struct_only = struct_only


    return params

def write_headers_and_source(params, out_directory, struct_name, without_castro_class):

    # output

    # Migrated controls have one storage location, including for job_info.
    owner = struct_name if without_castro_class else f"Castro::{struct_name}"
    for p in params:
        if p.struct_only:
            p.nm_pre = f"{owner}.{p.namespace}."

    # find all the namespaces
    namespaces = sorted({q.namespace for q in params})

    for nm in namespaces:

        params_nm = [q for q in params if q.namespace == nm]
        # sort by repr since None may be present
        ifdefs = sorted({q.ifdef for q in params_nm}, key=repr)

        # write name_params.H
        try:
            cp = open(f"{out_directory}/{nm}_params.H", "w", encoding="UTF-8")
        except OSError:
            sys.exit(f"unable to open {nm}_params.H for writing")

        cp.write(CWARNING)
        cp.write(f"#ifndef {nm.upper()}_PARAMS_H\n")
        cp.write(f"#define {nm.upper()}_PARAMS_H\n")

        cp.write("\n")
        cp.write(f"namespace {nm} {{\n")

        for ifdef in ifdefs:
            if ifdef is None:
                for p in [q for q in params_nm if q.ifdef is None]:
                    if not p.struct_only:
                        cp.write(p.get_declare_string(with_extern=True))
            else:
                cp.write(f"#ifdef {ifdef}\n")
                for p in [q for q in params_nm if q.ifdef == ifdef]:
                    if not p.struct_only:
                        cp.write(p.get_declare_string(with_extern=True))
                cp.write("#endif\n")
        cp.write("}\n\n")
        cp.write("#endif\n")
        cp.close()

        # write name_queries.H
        try:
            cq = open(f"{out_directory}/{nm}_queries.H", "w", encoding="UTF-8")
        except OSError:
            sys.exit(f"unable to open {nm}_queries.H for writing")

        cq.write(CWARNING)

        class_name = "Castro"
        if without_castro_class:
            class_name = None

        for ifdef in ifdefs:
            if ifdef is None:
                for p in [q for q in params_nm if q.ifdef is None]:
                    cq.write(p.get_default_string())
                    cq.write(p.get_query_string())
                    if not p.struct_only:
                        cq.write(p.get_query_struct_string(struct_name=struct_name, class_name=class_name))
                    cq.write("\n")
            else:
                cq.write(f"#ifdef {ifdef}\n")
                for p in [q for q in params_nm if q.ifdef == ifdef]:
                    cq.write(p.get_default_string())
                    cq.write(p.get_query_string())
                    if not p.struct_only:
                        cq.write(p.get_query_struct_string(struct_name=struct_name, class_name=class_name))
                    cq.write("\n")
                cq.write("#endif\n")
            cq.write("\n")
        cq.close()

        # write the job info tests
        try:
            jo = open(f"{out_directory}/{nm}_job_info_tests.H", "w", encoding="UTF-8")
        except OSError:
            sys.exit(f"unable to open {nm}_job_info_tests.H")

        for ifdef in ifdefs:
            if ifdef is None:
                for p in [q for q in params_nm if q.ifdef is None]:
                    jo.write(p.get_job_info_test())
            else:
                jo.write(f"#ifdef {ifdef}\n")
                for p in [q for q in params_nm if q.ifdef == ifdef]:
                    jo.write(p.get_job_info_test())
                jo.write("#endif\n")

        jo.close()

    # write a single C++ source file that actually defines the parameters
    # (one file for all namespaces)
    try:
        pf = open(f"{out_directory}/runtime_params.cpp", "w", encoding="UTF-8")
    except OSError:
        sys.exit(f"unable to open runtime_params.cpp")

    pf.write("#include <AMReX_REAL.H>\n")
    pf.write("#include <AMReX_Gpu.H>\n")
    pf.write("#include <castro_limits.H>\n\n")

    for nm in namespaces:
        pf.write(f"#include <{nm}_params.H>\n")
    pf.write("\n")

    for nm in namespaces:
        params_nm = [q for q in params if q.namespace == nm]
        # sort by repr since None may be present
        ifdefs = sorted({q.ifdef for q in params_nm}, key=repr)

        pf.write(f"namespace {nm} {{\n")

        for ifdef in ifdefs:
            if ifdef is None:
                for p in [q for q in params_nm if q.ifdef is None]:
                    if not p.struct_only:
                        pf.write(p.get_declare_string())
            else:
                pf.write(f"#ifdef {ifdef}\n")
                for p in [q for q in params_nm if q.ifdef == ifdef]:
                    if not p.struct_only:
                        pf.write(p.get_declare_string())
                pf.write("#endif\n")
        pf.write("}\n\n")

    pf.close()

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
            sf.write("};\n\n")

    sf.write("struct ParamValues {\n")
    for nm in namespaces:
        sf.write(f"    {nm}_values {nm};\n")
    sf.write("};\nstatic_assert(std::is_trivially_copyable_v<ParamValues>);\n\n")

    sf.write(f"struct {struct_name}_t {{\n")
    for nm in namespaces:
        sf.write(f"    {nm}_t {nm};\n")
    sf.write("    [[nodiscard]] ParamValues values() const noexcept {\n")
    sf.write("        return {" + ", ".join(namespaces) + "};\n    }\n};\n\n")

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
