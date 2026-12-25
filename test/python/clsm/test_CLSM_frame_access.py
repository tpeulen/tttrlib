"""Frames of a CLSMImage by index and by iteration.

``image[n]`` past the last frame returned what lay behind the frames, so ``for frame in image``
never ended and crashed.
"""
import os

import pytest

import tttrlib
from test_settings import DATA_ROOT

HT3 = DATA_ROOT / "imaging" / "pq" / "ht3" / "pq_ht3_clsm.ht3"


@pytest.fixture(scope="module")
def image():
    if not os.path.exists(HT3):
        pytest.skip("sample file not available")
    return tttrlib.CLSMImage(tttrlib.TTTR(str(HT3), "HT3"), fill=True, channels=[0, 1])


def test_iteration_ends_after_the_last_frame(image):
    lines = [len(frame) for frame in image]
    assert len(lines) == len(image) == image.n_frames
    assert set(lines) == {image.n_lines}


def test_an_index_outside_the_frames_raises(image):
    n = len(image)
    assert len(image[-1]) == len(image[n - 1]) == image.n_lines
    for outside in (n, n + 1, -n - 1):
        with pytest.raises(IndexError):
            image[outside]
        with pytest.raises((IndexError, RuntimeError)):
            image.frame_at(outside)
    assert len(image[0]) == image.n_lines
