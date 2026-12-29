"""Live burst searches on blocks of the stream (`StreamingBurstAnalyzer.set_block_search`).

* `burst_search_on_times` (the C++ side of the block search) runs the registered
  searches: seen through one block that holds the whole stream, every search gives
  the bursts `TTTR.burst_search_by_name` finds in the same photons;
* the sliding window run on blocks gives the table of the photon-by-photon window,
  column for column, so the counting after the search is the same;
* in 0.5 s blocks a live max-tree finds what a search of the whole recording finds,
  in any chunking, the bursts disjoint and counted once.
"""
import json

import numpy as np
import pytest

import tttrlib

DT, MICRO_DT = 40e-9, 80e-12
SETUP = {"detectors": {"green": {"chs": [0, 2]}, "red": {"chs": [1, 3]}},
         "windows": {"prompt": [0, 250], "delayed": [250, 500]}}


def stream(seconds=20.0, background=7e3, bursts_per_s=4.0, seed=3):
    """Poisson background and Gaussian transits of 40-150 photons; channel 7 is no detector's."""
    rng = np.random.default_rng(seed)
    t = [rng.uniform(0, seconds, rng.poisson(background * seconds))]
    for centre in rng.uniform(0.05, seconds - 0.05, rng.poisson(bursts_per_s * seconds)):
        t.append(rng.normal(centre, 4e-4, rng.integers(40, 150)))
    macro = np.sort(np.concatenate(t) / DT).astype(np.uint64)
    n = len(macro)
    return (macro, rng.integers(0, 500, n).astype(np.uint16),
            rng.choice([0, 1, 2, 3, 7], n, p=[.24, .24, .24, .24, .04]).astype(np.int32))


def make(search, parameters=None, preset="pie", **kw):
    kw = {"min_photons": 30, "window_photons": 10, "window_time": 5e-4, **kw}
    return tttrlib.StreamingBurstAnalyzer.from_setup(
        SETUP, preset, macro_time_resolution=DT, micro_time_resolution=MICRO_DT,
        search=search, search_parameters=parameters, **kw)


def run(a, photons, splits=13):
    macro, micro, ch = photons
    for i in np.array_split(np.arange(len(macro)), splits):
        a.push_np(macro[i], micro[i], ch[i])
    a.flush()
    return a.table()


def whole(photons, search, **parameters):
    """The registered search over the detectors' photons of the whole stream, as index pairs
    into those photons (what the analyzer numbers its photons by)."""
    macro, micro, ch = photons
    keep = ch != 7
    n = int(keep.sum())
    d = tttrlib.TTTR(macro[keep], micro[keep], ch[keep].astype(np.int8), np.zeros(n, np.int8))
    d.header.set_macro_time_resolution(DT)
    return np.asarray(d.burst_search_by_name(search, **parameters)).reshape(-1, 2)


def pairs(table):
    return np.column_stack([table["First Photon"], table["Last Photon"]]).astype(int)


CASES = [
    ("maxtree", {}), ("maxtree", {"min_significance": 6.0, "m": 8, "delta": 0.3}),
    ("bayesian_blocks", {}), ("bayesian_blocks", {"p0": 0.01, "min_significance": 6.0}),
    ("cusum_sprt", {}), ("cusum_sprt", {"signal_to_background_ratio": 6.0, "background_cps": 7e3}),
]


@pytest.mark.parametrize("search, parameters", CASES)
def test_one_block_is_the_registered_search(search, parameters):
    photons = stream(8.0)
    floor = {"min_photons" if search == "cusum_sprt" else "L": 30}
    ref = whole(photons, search, **floor, **parameters)
    got = pairs(run(make(search, parameters, block=(1e3, 0.0)), photons))
    assert len(ref) > 10
    ref = ref[ref[:, 1] - ref[:, 0] + 1 >= 30]
    np.testing.assert_array_equal(got, ref)


def test_cusum_gives_the_last_burst_in_the_file_the_live_and_the_pipeline_search():
    """200 photons of background at 1 kHz, 100 at 100 kHz, twice: the stream ends in a burst."""
    rng = np.random.default_rng(2)
    gaps = np.concatenate([rng.exponential(1e-3, 200), rng.exponential(1e-5, 100)] * 2)
    macro = np.cumsum(np.round(gaps / DT)).astype(np.uint64)
    n = len(macro)
    photons = macro, np.full(n, 100, np.uint16), np.zeros(n, np.int32)
    parameters = {"background_cps": 1e3, "signal_to_background_ratio": 30.0, "alpha": 0.01, "beta": 0.01}
    ref = whole(photons, "cusum_sprt", min_photons=30, **parameters)
    assert np.abs(ref - [[200, 299], [500, 599]]).max() <= 6
    live = pairs(run(make("cusum_sprt", parameters, block=(1e3, 0.0)), photons))
    np.testing.assert_array_equal(live, ref)

    d = tttrlib.TTTR(macro, photons[1], photons[2].astype(np.int8), np.zeros(n, np.int8))
    d.header.set_macro_time_resolution(DT)
    result = tttrlib.BurstPipeline(json.dumps({
        "detectors": [{"name": "green", "chs": [0], "gates": [[0, 500]]}],
        "search": {"algorithm": "cusum_sprt", "scope": "detectors",
                   "parameters": {"min_photons": 30, **parameters}},
        "macro_time_resolution": DT, "micro_time_resolution_ns": MICRO_DT * 1e9})).run(d)
    got = np.column_stack([result.column_view("first_photon"), result.column_view("last_photon")])
    np.testing.assert_array_equal(got, ref)


def test_the_window_on_blocks_gives_the_same_table_as_photon_by_photon():
    photons = stream(8.0)
    one = run(make("sliding_window"), photons)
    a = tttrlib.StreamingBurstAnalyzer.from_setup(
        SETUP, "pie", min_photons=30, macro_time_resolution=DT, micro_time_resolution=MICRO_DT)
    a.set_block_search("sliding_window", {"L": 30, "m": 10, "T": 5e-4}, block=0.5, context=0.25)
    blocks = run(a, photons)
    assert len(one["First Photon"]) > 10
    assert list(one) == list(blocks)
    for name in one:
        np.testing.assert_array_equal(one[name], blocks[name], err_msg=name)


def test_detectors_outside_the_search_are_counted_by_time():
    photons = stream(8.0)
    kw = dict(preset="two_color", search_channels=[1, 3])
    one = run(make("sliding_window", window_time=1e-3, **kw), photons)
    a = make("sliding_window", window_time=1e-3, **kw)
    a.set_block_search("sliding_window", {"L": 30, "m": 10, "T": 1e-3})
    blocks = run(a, photons)
    assert len(one["First Photon"]) > 10 and one["Number of Photons (green)"].sum() > 0
    for name in one:
        np.testing.assert_array_equal(one[name], blocks[name], err_msg=name)


def test_maxtree_live_finds_what_the_whole_recording_gives():
    photons = stream(60.0)
    ref = whole(photons, "maxtree", L=30, min_significance=6.0)
    got = pairs(run(make("maxtree", {"min_significance": 6.0}), photons))
    assert len(ref) > 150
    assert (got[1:, 0] > got[:-1, 1]).all(), "a photon in two bursts"
    hit = [np.any((got[:, 0] <= b) & (got[:, 1] >= a)) for a, b in ref]
    extra = [not np.any((ref[:, 0] <= b) & (ref[:, 1] >= a)) for a, b in got]
    assert np.mean(hit) > 0.97 and np.mean(extra) < 0.04


@pytest.mark.parametrize("splits", [1, 7, 997])
def test_chunking_does_not_matter(splits):
    photons = stream(10.0)
    a = run(make("maxtree", {"min_significance": 6.0}), photons, 3)
    b = run(make("maxtree", {"min_significance": 6.0}), photons, splits)
    for name in a:
        np.testing.assert_array_equal(a[name], b[name], err_msg=name)


def test_a_burst_shows_after_block_and_context():
    macro, micro, ch = stream(10.0)
    a = make("maxtree", {"min_significance": 6.0}, block=(0.5, 0.25))
    for i in np.array_split(np.arange(len(macro)), 100):     # 0.1 s each
        a.push_np(macro[i], micro[i], ch[i])
    waiting = a.burst_count()
    a.flush()
    last = a.table()["Mean Macro Time (ms)"][waiting:] * 1e-3
    assert waiting > 10 and (last > macro[-1] * DT - 0.75 - 0.01).all()


def test_gaps_and_a_second_start():
    macro, micro, ch = stream(5.0)
    later = macro + np.uint64(3600 / DT)                      # an hour without photons
    a = make("maxtree", {"min_significance": 6.0})
    n = len(run(a, (macro, micro, ch))["First Photon"])
    assert n > 5
    assert len(run(a, (later, micro, ch))["First Photon"]) == 2 * n
    a.clear()
    assert a.burst_count() == 0
    assert len(run(a, (macro, micro, ch))["First Photon"]) == n


def test_wrong_names_are_refused_at_setup():
    with pytest.raises(Exception, match="no burst search 'nonsense'"):
        make("nonsense")
    with pytest.raises(Exception, match="no parameter 'sigma'"):
        make("maxtree", {"sigma": 3})
    with pytest.raises(ValueError):
        make("sliding_window", {"L": 3})
    a = make("maxtree")
    a.push_np(*stream(1.0))
    with pytest.raises(Exception, match="after the first photon"):
        a.set_block_search("maxtree")


def test_the_advertised_searches_are_registered():
    assert set(tttrlib.StreamingBurstAnalyzer.SEARCHES) <= set(tttrlib.TTTR.burst_search_algorithms())
