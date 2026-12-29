"""A long pause in the photon stream does not fill the memory of a rolling trace.

`StreamingIntensityTrace.set_max_bins(m)` and `StreamingBurstAnalyzer.set_trace(width, m)`
keep the newest m bins. After a pause the trace holds the empty bins before the next
photon, as many as are kept, and the memory in use does not depend on the pause.
"""
import subprocess
import sys

import numpy as np
import pytest
import tttrlib

MEASURE = """
import resource, sys
import numpy as np
import tttrlib
{setup}
before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
{push}
after = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
unit = 1 if sys.platform == "darwin" else 1024          # bytes on macOS, kB on Linux
print((after - before) * unit)
"""


needs_rusage = pytest.mark.skipif(sys.platform == "win32", reason="Python has no resource module on Windows")


def memory_growth(setup, push):
    out = subprocess.run([sys.executable, "-c", MEASURE.format(setup=setup, push=push)],
                         capture_output=True, text=True, check=True)
    return int(out.stdout.strip().splitlines()[-1])


def old_rule(bins, max_bins):
    """Every bin from the first photon to the last, then the newest `max_bins` of them."""
    counts = np.bincount(np.asarray(bins) - bins[0])
    first = bins[0]
    if len(counts) > max_bins:
        first += len(counts) - max_bins
        counts = counts[-max_bins:]
    return first, counts.astype(float)


@pytest.mark.parametrize("gap", [1, 5, 999, 1000, 1001, 1002, 1500, 20000])
def test_the_trace_after_a_pause_is_that_of_the_filled_trace(gap):
    trace = tttrlib.StreamingIntensityTrace(1e-3, 50e-9)          # 20000 clocks per bin
    trace.set_max_bins(1000)
    bins = [3, 3, 4, 4 + gap, 4 + gap, 5 + gap]
    for b in bins:
        trace.push_photon(b * 20000 + 7)
    first, counts = old_rule(bins, 1000)
    assert trace.first_bin_index() == first
    np.testing.assert_array_equal(np.asarray(trace.counts()), counts)
    assert trace.photon_count() == len(bins)


def test_a_trace_that_keeps_every_bin_is_not_changed():
    trace = tttrlib.StreamingIntensityTrace(1e-3, 50e-9)
    for b in (2, 2, 50, 3000):
        trace.push_photon(b * 20000)
    assert trace.first_bin_index() == 2 and trace.n_bins() == 2999
    assert np.asarray(trace.counts()).sum() == 4


@needs_rusage
def test_the_memory_of_a_rolling_trace_does_not_grow_with_the_pause():
    grown = memory_growth(
        "trace = tttrlib.StreamingIntensityTrace(1e-3, 50e-9); trace.set_max_bins(1000); trace.push_photon(0)",
        "trace.push_photon(50_000_000 * 20000)\nassert trace.n_bins() == 1000 and trace.counts()[-1] == 1.0")
    assert grown < 100e6, "%d MB for a pause of 5e7 bins" % (grown // 1e6)


ANALYZER = """
a = tttrlib.StreamingBurstAnalyzer.from_setup(
    {"detectors": {"green": {"chs": [0]}}}, preset="single_color", min_photons=20, window_photons=10,
    window_time=1e-4, macro_time_resolution=12.5e-9, micro_time_resolution=16e-12, trace=(1e-3, 50))
zeros = lambda n, kind: np.zeros(n, dtype=kind)
a.push_np(np.arange(5, dtype=np.uint64) * 1000, zeros(5, np.uint16), zeros(5, np.int8))
"""


@needs_rusage
def test_the_memory_of_the_analyzer_trace_does_not_grow_with_the_pause():
    grown = memory_growth(
        ANALYZER,
        "a.push_np(np.array([5_000_000 * 80000 + 1, 5_000_000 * 80000 + 2], dtype=np.uint64), "
        "zeros(2, np.uint16), zeros(2, np.int8))\n"
        "counts = a.snapshot()['trace']['counts']['green']\n"
        "assert len(counts) == 50 and counts[-1] == 2 and sum(counts) == 2, counts")
    assert grown < 100e6, "%d MB for a pause of 5e6 bins" % (grown // 1e6)


@pytest.mark.parametrize("gap", [1, 49, 50, 51, 52, 300])
def test_the_analyzer_trace_after_a_pause_is_that_of_the_filled_trace(gap):
    a = tttrlib.StreamingBurstAnalyzer.from_setup(
        {"detectors": {"green": {"chs": [0]}}}, preset="single_color", min_photons=20, window_photons=10,
        window_time=1e-4, macro_time_resolution=12.5e-9, micro_time_resolution=16e-12, trace=(1e-3, 50))
    bins = [3, 3, 4, 4 + gap, 4 + gap, 5 + gap]
    macro = np.array([b * 80000 + 7 for b in bins], dtype=np.uint64)
    a.push_np(macro, np.zeros(len(bins), dtype=np.uint16), np.zeros(len(bins), dtype=np.int8))
    first, counts = old_rule(bins, 50)
    snap = a.snapshot()["trace"]
    np.testing.assert_array_equal(np.asarray(snap["counts"]["green"]), counts)
    assert a.trace_first_bin() == first


@pytest.mark.parametrize("width, ticks", [(1e-3, 80000), (1.0e-7, 7), (1e-9, 1)])
def test_the_analyzer_reports_the_width_that_its_trace_bins_have(width, ticks):
    """100 ns are 7.4 ticks of 13.5 ns: a bin has 7. One photon per tick gives 7 counts per bin."""
    resolution = 12.5e-9 if ticks == 80000 else 13.5e-9
    a = tttrlib.StreamingBurstAnalyzer.from_setup(
        {"detectors": {"green": {"chs": [0]}}}, preset="single_color", min_photons=20, window_photons=10,
        window_time=1e-4, macro_time_resolution=resolution, micro_time_resolution=16e-12, trace=(width, 50))
    assert a.trace_bin_width() == pytest.approx(ticks * resolution, rel=1e-12)
    n = min(ticks, 7) * 20
    macro = np.arange(n, dtype=np.uint64)
    a.push_np(macro, np.zeros(n, dtype=np.uint16), np.zeros(n, dtype=np.int8))
    trace = a.snapshot()["trace"]
    if ticks < 100:
        rate = np.asarray(trace["counts"]["green"]) / trace["bin_width_s"]
        np.testing.assert_allclose(rate, 1.0 / resolution)
