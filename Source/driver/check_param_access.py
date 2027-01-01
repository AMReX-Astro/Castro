"""Diagnose bare parameter names before C++ silently converts a getter to bool."""

import re
import sys
from pathlib import Path

from parse_castro_params import read_param_file


# Preserve line numbers and separate tokens on either side of comments.
NON_CODE = re.compile(
    r'//[^\n]*|/\*.*?\*/|R"([^\s()\\]{0,16})\(.*?\)\1"'
    r'|"(?:\\.|[^"\\])*"|(?<!\w)\'(?:\\.|[^\'\\\n])*\'',
    re.DOTALL,
)


def check_file(path, names, access):
    """Report old-style reads and writes, including names used in conditions."""
    text = path.read_text(encoding="utf-8")
    if "::" not in text:
        return True
    code = NON_CODE.sub(lambda m: " " + "\n" * m[0].count("\n"), text)
    valid = True
    for match in access.finditer(code):
        group, field = match.groups()
        if (group, field) not in names:
            continue
        if re.search(r"\busing\s+$", code[:match.start()]):
            continue
        line = code.count("\n", 0, match.start()) + 1
        name = f"{group}::{field}"
        print(f"{path}:{line}: error: missing () on runtime parameter {name}. "
              f"Read with {name}() or write with {group}::set_{field}(value).",
              file=sys.stderr)
        valid = False
    return valid


def main(paths):
    """Check qualified names from the same definitions as the accessor generator."""
    params = read_param_file(Path(__file__).with_name("_cpp_parameters"))
    names = {(p.namespace, p.cpp_var_name) for p in params}
    groups = "|".join(sorted({group for group, _ in names}))
    access = re.compile(rf"\b({groups})\s*::\s*(\w+)\b(?!\s*\()")

    valid = True
    for path in paths:
        if not check_file(Path(path), names, access):
            valid = False
    return 0 if valid else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
