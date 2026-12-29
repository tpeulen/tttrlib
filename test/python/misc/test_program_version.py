# SPDX-License-Identifier: BSD-3-Clause
"""The program `tttr` and the plugin host state the version that Python states.

A pre-release has a suffix (0.27.0a1) that a CMake project version cannot hold. The
program writes its version into every pipeline document, and the plugin host hands it
to every plugin, so both get the version with the suffix.
"""
import os
import re

import pytest
import tttrlib

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))


def _text(*parts):
    path = os.path.join(REPO, *parts)
    if not os.path.isfile(path):
        pytest.skip("needs the source tree: %s" % os.path.join(*parts))
    with open(path, encoding="utf-8") as fh:
        return fh.read()


@pytest.mark.parametrize("module", ["cli", "plugin"])
def test_the_version_string_is_the_package_version(module):
    text = _text("modules", module, "CMakeLists.txt")
    given = re.findall(r'TTTRLIB_VERSION_STRING="\$\{(\w+)\}"', text)
    assert given == ["TTTRLIB_PACKAGE_VERSION"]


def test_the_package_version_is_the_one_of_pyproject():
    declared = re.search(r'^version\s*=\s*"([^"]+)"', _text("pyproject.toml"), re.M).group(1)
    top = _text("CMakeLists.txt")
    assert 'SET(TTTRLIB_PACKAGE_VERSION "${CMAKE_MATCH_1}${CMAKE_MATCH_2}")' in top
    assert tttrlib.__version__ == declared
