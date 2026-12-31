"""Regression tests for missing parentheses on runtime parameter getters."""

import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile
import unittest


DRIVER = Path(__file__).resolve().parents[2] / "Source/driver"


class ParameterAccessTest(unittest.TestCase):
    """Exercise the same checker that runs before compilation."""

    def check(self, source):
        """Run on a problem header outside the Castro source tree."""
        checker = DRIVER / "check_param_access.py"
        with tempfile.TemporaryDirectory() as directory:
            header = Path(directory) / "problem.H"
            header.write_text(source, encoding="utf-8")
            return subprocess.run([sys.executable, str(checker), str(header)],
                                  capture_output=True, text=True, check=False)

    def test_missing_calls(self):
        """Bare getters, including silent conversions to bool, must stop the build."""
        result = self.check("""if (castro::do_hydro) {}
const auto& floor = castro::small_dens;
gravity::lnum = 3;
auto file = particles::particle_init_file;
if (radiation::comoving && radsolve::abstol > diffusion::mlmg_maxorder) {}
""")
        self.assertEqual(result.returncode, 1)
        self.assertEqual(result.stderr.count("error:"), 7)
        self.assertIn("problem.H:1:", result.stderr)
        self.assertIn("castro::do_hydro()", result.stderr)
        self.assertIn("problem.H:3:", result.stderr)
        self.assertIn("gravity::set_lnum(value)", result.stderr)

    def test_valid_code(self):
        """Allow calls with whitespace, comments, string literals and unrelated names."""
        result = self.check(r'''
// castro::do_hydro
/* gravity::lnum
   radsolve::abstol */
auto name = "particles::particle_init_file";
auto message = R"msg("radiation::comoving")msg";
using castro::small_dens;
if (castro :: do_hydro /* enabled */ ()) {
    castro::set_small_dens(castro::small_dens
                          ());
}
auto value = problem::small_dens;
auto n = gravity::lnum();
''')
        self.assertEqual(result.returncode, 0, result.stderr)


class GeneratedAccessorTest(unittest.TestCase):
    """Check C++ name lookup independently of the qualified-name scanner."""

    def test_accessor_conversions(self):
        """Compile generated accessors with minimal CPU declarations for AMReX."""
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            subprocess.run([sys.executable, str(DRIVER / "parse_castro_params.py"),
                            "-o", directory, str(DRIVER / "_cpp_parameters")], check=True)
            (root / "AMReX_REAL.H").write_text("namespace amrex { using Real = double; }")
            (root / "AMReX_ParmParse.H").write_text("namespace amrex { class ParmParse; }")
            (root / "AMReX_Gpu.H").write_text("""
#define AMREX_GPU_HOST_DEVICE
#define AMREX_FORCE_INLINE inline
#define EXPAND_HOST_CODE(...) __VA_ARGS__
#define AMREX_IF_ON_HOST(x) EXPAND_HOST_CODE x
#define AMREX_IF_ON_DEVICE(x)
""")
            compiler = shlex.split(os.environ.get("CXX", "c++"))

            def compile_body(body):
                """Use the same declarations for the positive and negative cases."""
                source = """
#include <castro_params.H>
using castro::do_hydro;
using castro::set_do_hydro;
namespace params = castro;
#define PARAM(name) castro::name
void consume(bool);
void test() {
""" + body + "\n}"
                return subprocess.run([*compiler, "-std=c++20", "-fsyntax-only",
                                       "-I", directory, "-x", "c++", "-"],
                                      input=source, capture_output=True, text=True, check=False)

            result = compile_body("""
if (do_hydro()) {}
consume(params::do_hydro());
auto floor = PARAM(small_dens)();
auto name = params::job_name();
set_do_hydro(do_hydro());
params::set_small_dens(floor);
PARAM(set_job_name)(name);
""")
            self.assertEqual(result.returncode, 0, result.stderr)
            for body in ("if (do_hydro) {}",
                         "consume(params::do_hydro);",
                         "auto floor = PARAM(small_dens);",
                         "using namespace castro; if (job_name) {}",
                         "auto ptr = &do_hydro;",
                         "if (set_do_hydro) {}",
                         "params::set_do_reflux(params::set_do_hydro);",
                         "auto setter = PARAM(set_job_name);"):
                with self.subTest(body=body):
                    self.assertNotEqual(compile_body(body).returncode, 0)


if __name__ == "__main__":
    unittest.main()
