"""Regression tests for missing parentheses on runtime parameter getters."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


class ParameterAccessTest(unittest.TestCase):
    """Exercise the same checker that runs before compilation."""

    def check(self, source):
        """Run on a problem header outside the Castro source tree."""
        checker = Path(__file__).resolve().parents[2] / "Source/driver/check_param_access.py"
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


if __name__ == "__main__":
    unittest.main()
