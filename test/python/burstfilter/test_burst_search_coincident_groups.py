"""`burst_search_coincident`: a photon gets one vote from a detector group, not one per burst.

A search can return bursts that overlap (`lee` widens every burst by a few photons). A
photon in two bursts of the same group is still seen by one group only.
"""
import numpy as np
import tttrlib

RES = 1e-7


def stream(seed=5):
    """Group A (channel 0): two bursts 2 ms apart. Group B (channel 1): background only."""
    rng = np.random.default_rng(seed)
    background = 2000.0
    t_a = [rng.uniform(0.0, 1.0, rng.poisson(background))]
    for start in (0.3000, 0.3040):
        t_a.append(rng.uniform(start, start + 0.002, rng.poisson(60000.0 * 0.002)))
    t_a = np.concatenate(t_a)
    t_b = rng.uniform(0.0, 1.0, rng.poisson(background))
    seconds = np.concatenate([t_a, t_b])
    channels = np.concatenate([np.zeros(t_a.size), np.ones(t_b.size)]).astype(np.int8)
    order = np.argsort(seconds, kind="stable")
    ticks = np.round(seconds[order] / RES).astype(np.uint64)
    n = ticks.size
    tttr = tttrlib.TTTR(ticks, np.zeros(n, dtype=np.uint16), channels[order], np.zeros(n, dtype=np.int8))
    tttr.header.set_macro_time_resolution(RES)
    return tttr, channels[order]


PARAMETERS = dict(L=20, m=4, threshold=1e-4, s0=0.01, plus_minus=10)


def overlapping_bursts_of_group_a(tttr, channels):
    member = np.flatnonzero(channels == 0)
    selection = tttrlib.TTTR(tttr, member.astype(np.int32))
    bursts = np.asarray(selection.burst_search_by_name("lee", **PARAMETERS)).reshape(-1, 2)
    marks = np.zeros(len(channels), dtype=int)
    for first, last in bursts:
        marks[member[first]:member[last] + 1] += 1
    return marks


def test_one_group_alone_is_no_coincidence():
    tttr, channels = stream()
    marks = overlapping_bursts_of_group_a(tttr, channels)
    assert marks.max() == 2, "the fixture needs two bursts of one group that overlap"
    bursts = tttr.burst_search_coincident([[0], [1]], algorithm="lee", L=1, parameters=PARAMETERS)
    assert len(bursts) == 0


def test_with_one_group_required_the_bursts_of_that_group_come_back():
    tttr, channels = stream()
    marks = overlapping_bursts_of_group_a(tttr, channels)
    bursts = tttr.burst_search_coincident([[0], [1]], algorithm="lee", min_groups=1, L=1, parameters=PARAMETERS)
    covered = np.zeros(len(channels), dtype=bool)
    for first, last in bursts:
        covered[first:last + 1] = True
    np.testing.assert_array_equal(covered, marks > 0)
