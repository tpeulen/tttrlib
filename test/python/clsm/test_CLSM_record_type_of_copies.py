"""A PicoHarp image reads the same from a slice, a copy, a sum and a .pto file.

``CLSMImage`` finds a PicoHarp's frame and line markers by the record type of the stream. A
selection lost it, a copy left it uninitialised and a .pto reader never set it: each of them gave
an image without frames.
"""
import os

import numpy as np
import pytest

import tttrlib
from test_settings import DATA_ROOT

SP8 = DATA_ROOT / "imaging" / "leica" / "sp8" / "da" / "G-28_C-28_S1_6_1.ptu"
PICOHARP_T3 = 5


def test_copies_and_selections_keep_the_record_type():
    header_only = tttrlib.TTTR()
    header_only.header.set_tttr_record_type(PICOHARP_T3)
    assert header_only.get_tttr_record_type() == PICOHARP_T3
    data = tttrlib.TTTR(np.arange(10, dtype=np.uint64), np.zeros(10, dtype=np.uint16),
                        np.zeros(10, dtype=np.int8), np.zeros(10, dtype=np.int8))
    data.header.set_tttr_record_type(PICOHARP_T3)
    for other in (data[:10], data[2:5], tttrlib.TTTR(data), data + data):
        assert other.get_tttr_record_type() == PICOHARP_T3


@pytest.mark.skipif(not os.path.exists(SP8), reason="sample file not available")
@pytest.mark.parametrize("route", ["slice", "copy", "pto"])
def test_the_image_does_not_depend_on_the_route(route, tmp_path):
    data = tttrlib.TTTR(str(SP8), "PTU")
    expected = tttrlib.CLSMImage(data, channels=[1])
    assert expected.n_frames > 0
    if route == "slice":
        other = data[:len(data)]
    elif route == "copy":
        other = tttrlib.TTTR(data)
    else:
        path = str(tmp_path / "image.pto")
        assert data.write(path)
        other = tttrlib.TTTR(path)
    image = tttrlib.CLSMImage(other, channels=[1])
    assert image.shape == expected.shape
    np.testing.assert_array_equal(image.intensity, expected.intensity)
