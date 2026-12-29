# SPDX-License-Identifier: BSD-3-Clause
"""rcm_from_dye_solutions refuses channels it cannot use (values: test_rcm_dye_solutions.py)."""
import pytest

import tttrlib

def test_rcm_rejects_bad_layouts():
    with pytest.raises(ValueError):
        tttrlib.rcm_from_dye_solutions([1, 2], [1, 2], 1.0, [("A", "P")])
    with pytest.raises(ValueError):
        tttrlib.rcm_from_dye_solutions([1, 2], [1, 2], 1.0, [("A", "P"), ("A", "P")])
