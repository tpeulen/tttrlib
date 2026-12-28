"""A mask of True and False selects the events of a photon stream.

It was read as event numbers, so ``data[mask]`` had as many events as ``data``, all of them event 0 or 1.
"""

import numpy as np
import pytest
import tttrlib


@pytest.fixture
def data():
    n = 1000
    rng = np.random.default_rng(5)
    kinds = np.zeros(n, dtype=np.int8)
    kinds[::50] = 1
    return tttrlib.TTTR(
        np.arange(10, 10 + 3 * n, 3, dtype=np.uint64),
        rng.integers(0, 256, n).astype(np.uint16),
        rng.integers(0, 4, n).astype(np.int8),
        kinds,
    )


def _columns(t):
    return [np.array(c) for c in (t.macro_times, t.micro_times, t.routing_channels, t.event_types)]


@pytest.mark.parametrize("as_list", [False, True])
def test_a_mask_keeps_the_events_that_are_true(data, as_list):
    mask = np.asarray(data.micro_times) > 100
    assert 0 < mask.sum() < len(data)
    chosen = data[mask.tolist() if as_list else mask]
    assert len(chosen) == mask.sum()
    for got, column in zip(_columns(chosen), _columns(data)):
        np.testing.assert_array_equal(got, column[mask])


def test_the_photons_of_a_stream_with_markers(data):
    photons = data[data.event_types == 0]
    assert len(photons) == 980
    assert not np.any(photons.event_types)


def test_a_mask_and_its_event_numbers_are_the_same(data):
    mask = np.asarray(data.routing_channels) == 2
    for a, b in zip(_columns(data[mask]), _columns(data[np.flatnonzero(mask)])):
        np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize("value", [False, True])
def test_a_mask_of_one_value(data, value):
    assert len(data[np.full(len(data), value)]) == (len(data) if value else 0)


@pytest.mark.parametrize("n", [0, 1, 999, 1001])
def test_a_mask_of_another_length_is_refused(data, n):
    with pytest.raises(IndexError, match="1000 events"):
        data[np.ones(n, dtype=bool)]


def test_event_numbers_and_slices_stay_as_they_were(data):
    macro = np.asarray(data.macro_times)
    np.testing.assert_array_equal(data[[5, 1, 1]].macro_times, macro[[5, 1, 1]])
    np.testing.assert_array_equal(data[np.array([0, 999])].macro_times, macro[[0, 999]])
    np.testing.assert_array_equal(data[10:20:3].macro_times, macro[10:20:3])
    np.testing.assert_array_equal(data[7].macro_times, macro[[7]])
