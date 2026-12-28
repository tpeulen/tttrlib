# SPDX-License-Identifier: BSD-3-Clause
"""The installed tttrlib is known to Python by its name and version, however it was installed.

A wheel brings this information; the conda packages are installed by CMake, which wrote none until
0.27: `tttrlib.__version__` was "0.0.0" there, and so was the version in the analyses it stored.
"""
import os
import re
import unittest
from importlib.metadata import distributions, requires, version

import tttrlib

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))


def _pyproject():
    with open(os.path.join(REPO, "pyproject.toml"), encoding="utf-8") as fh:
        return fh.read()


class TestPackageMetadata(unittest.TestCase):
    def test_the_version_is_the_one_of_pyproject(self):
        declared = re.search(r'^version\s*=\s*"([^"]+)"', _pyproject(), re.M).group(1)
        self.assertEqual(version("tttrlib"), declared)
        self.assertEqual(tttrlib.__version__, declared)

    def test_it_is_installed_once(self):
        place = os.path.dirname(os.path.dirname(os.path.abspath(tttrlib.__file__)))
        found = [d.version for d in distributions(name="tttrlib", path=[place])]
        self.assertEqual(len(found), 1, found)

    def test_its_requirements_are_those_of_pyproject(self):
        block = re.search(r"^dependencies = \[(.*?)\]", _pyproject(), re.M | re.S).group(1)
        declared = sorted(re.findall(r'"([^"]+)"', block))
        needed = sorted(r for r in requires("tttrlib") or [] if "extra ==" not in r)
        self.assertEqual(needed, declared)


if __name__ == "__main__":
    unittest.main()
