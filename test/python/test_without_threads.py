"""A process that cannot start threads computes the same as one that can.

A web page (WebAssembly without threads) is such a process, and so is one whose account has reached its
limit of processes: `std::thread` throws "Resource temporarily unavailable". Every function here takes the
number of its workers from the caller or from an environment variable, or always gave its work to a thread.

The calculation runs in two processes of its own, because tttrlib asks once whether threads can be started:
one as it is, one that has given up the right to start any.
"""
from __future__ import annotations

import os
import subprocess
import sys

import numpy as np
import pytest

resource = pytest.importorskip("resource", reason="the limit of processes is a POSIX one")

THREADS_STILL_START = 77

CHILD = r'''
import json, os, sys, threading
import numpy as np
import tttrlib

out, limited = sys.argv[1], sys.argv[2] == "limited"
if limited:
    import resource
    resource.setrlimit(resource.RLIMIT_NPROC, (0, 0))
    try:
        threading.Thread(target=int).start()
    except RuntimeError:
        pass
    else:
        sys.exit(77)  # an administrator's process, or a system that does not count threads

res = {}
rng = np.random.default_rng(4)

# --- the lifetimes of single bursts, after the search and during it
n_bursts, bins, dt = 300, 128, 0.2
macro, micro, chan, t = [], [], [], 0
for _ in range(n_bursts):
    n = int(rng.integers(60, 160))
    times = t + 200000 + np.cumsum(rng.integers(1, 100, n))
    macro.append(times); t = int(times[-1])
    micro.append(np.minimum(bins - 1, 6 + rng.exponential(3.0 / dt, n)).astype(np.uint16))
    chan.append(rng.integers(0, 2, n).astype(np.int8))
macro, micro, chan = np.concatenate(macro).astype(np.uint64), np.concatenate(micro), np.concatenate(chan)
tttr = tttrlib.TTTR()
tttr.append_events(macro, micro, chan, np.zeros_like(chan), False, 0)
tttr.header.set_macro_time_resolution(40e-9)
tttr.header.set_micro_time_resolution(dt * 1e-9)
tttr.header.set_number_of_micro_time_channels(bins)
irf = np.zeros(2 * bins)
irf[4:8] = irf[bins + 4:bins + 8] = [0.2, 1.0, 0.6, 0.1]
fits = [{"detector": "G", "model": "fit23", "irf": irf.tolist(),
         "setup": list(tttrlib.setup_vector("fit23", dt=dt, period=bins * dt, g_factor=1.0, l1=0.0, l2=0.0,
                                            soft_bifl_scatter_flag=False, objective="p2s_mle")),
         "background": np.full(2 * bins, 0.5 / bins).tolist(), "x0": [2.0, 0.1, 0.38, 1.22],
         "link": [0, 0, -1, 0], "n": bins, "sb": 0, "eb": bins, "vh_sb": 0, "vh_eb": bins, "shift": 0,
         "min_photons": 10, "dt": dt,
         "converged_index": list(tttrlib.result_names("fit23")).index("converged")}]
config = {"detectors": [{"name": "G", "chs": [0, 1], "gates": [[0, bins]]}],
          "search": {"algorithm": "cusum_sprt", "scope": "detectors",
                     "parameters": {"min_photons": 5, "background_cps": 500.0,
                                    "signal_to_background_ratio": 10.0, "alpha": 0.05, "beta": 0.05}},
          "selection": {"max_gap": 3, "min_photons": 20, "dt_max_active": True, "dt_max_ms": 0.15},
          "decays": {"binning": 1, "n_bins": bins},
          "micro_time_resolution_ns": dt, "macro_time_resolution": 40e-9}

def lifetimes(result, name):
    columns = [c for c in result.column_names() if c.startswith("fit|G|")]
    assert len(columns) > 5, result.column_names()
    for c in columns:
        res[name + c] = np.array(result.column_view(c))

pipe = tttrlib.BurstPipeline(json.dumps(config))
found = pipe.run(tttr)
assert found.n_bursts() > 200
pipe.fit(found, json.dumps({"fits": fits, "n_threads": 4}))
lifetimes(found, "after|")
lifetimes(tttrlib.BurstPipeline(json.dumps(dict(config, fits=fits, n_threads=4))).run(tttr), "during|")

# --- many decays at once (four workers unless a variable says otherwise)
x = np.arange(64) * 0.25
decays = rng.poisson(400 * np.exp(-x / 2.5) + 1.0, (256, 64)).astype(float)
pulse = np.zeros(64); pulse[0] = 1.0
res["decays"] = np.asarray(tttrlib.DecayFitNExp.fit_batch_flat(
    decays.ravel().tolist(), 256, 64, pulse.tolist(), np.ones(64).tolist(), [2.0], [1.0], [0],
    tttrlib.DecayFitNExpOptions()))

# --- a correlation, the number of workers from the environment
os.environ["TTTRLIB_NUM_THREADS"] = "4"
stream = tttrlib.TTTR()
times = np.cumsum(rng.integers(1, 200, 80000)).astype(np.uint64)
stream.append_events(times, np.zeros(80000, np.uint16), rng.integers(0, 2, 80000).astype(np.int8),
                     np.zeros(80000, np.int8), False, 0)
res["correlation"] = np.asarray(tttrlib.Correlator(tttr=stream, channels=([0], [1]), n_bins=9, n_casc=12).correlation)

# --- tables: read, histogram, write
table = tttrlib.DataStore()
table.add("a", rng.normal(size=70000)); table.add("b", rng.normal(size=70000))
path = os.path.join(out, "limited.csv" if limited else "free.csv")
tttrlib.write_csv(path, table, threads=3)
res["csv"] = np.frombuffer(open(path, "rb").read(), np.uint8)
back = tttrlib.read_csv(path, threads=3, block_size=1 << 18)
res["a"], res["b"] = np.array(back["a"]), np.array(back["b"])
res["histogram"] = np.asarray(tttrlib.histogram2d(res["a"], res["b"], bins=20, range=((-3, 3), (-3, 3)), threads=3)[0])

# --- a simulation: every molecule has random numbers of its own, so the workers do not change the photons
sample = json.loads(tttrlib.SimEngine.default_json())
sample["settings"]["n_ph_max"] = 20000
engine = tttrlib.SimEngine.from_json(json.dumps(sample))
engine.set_num_threads(3)
engine.set_parallel_threshold(1)
engine.run()
res["simulation"] = np.asarray(engine.arrival_time())

# --- photons written while they arrive
header = tttrlib.TTTRHeader()
header.set_macro_time_resolution(1e-8); header.set_micro_time_resolution(1e-11)
header.set_number_of_micro_time_channels(4096)
photons = tttrlib.PtoPhotonStream()
name = os.path.join(out, "limited.pto" if limited else "free.pto")
assert photons.create(name, header, "run"), photons.error()
photons.set_auto_checkpoint(1000)
for i in range(0, 80000, 700):
    n = len(times[i:i + 700])
    assert photons.append(times[i:i + 700], np.zeros(n, np.uint16), np.zeros(n, np.int8), np.zeros(n, np.int8))
assert photons.close(), photons.error()
assert photons.n_committed() == 80000
res["stream"] = np.asarray(tttrlib.TTTR(name).macro_times)
np.testing.assert_array_equal(res["stream"], times)

np.savez(os.path.join(out, "limited.npz" if limited else "free.npz"), **res)
'''


@pytest.fixture(scope="module")
def both(tmp_path_factory):
    out = tmp_path_factory.mktemp("threads")
    env = {k: v for k, v in os.environ.items() if k not in ("TTTRLIB_NUM_THREADS", "OMP_NUM_THREADS")}
    for kind in ("free", "limited"):
        run = subprocess.run([sys.executable, "-c", CHILD, str(out), kind], env=env, timeout=300,
                             capture_output=True, text=True, encoding="utf-8", errors="replace")
        if run.returncode == THREADS_STILL_START:
            pytest.skip("this process can start threads whatever its limit says")
        assert run.returncode == 0, f"{kind}: {run.stderr[-3000:]}"
    return np.load(out / "free.npz"), np.load(out / "limited.npz")


def test_the_lifetimes_of_the_bursts_are_the_same(both):
    free, limited = both
    columns = [c for c in free.files if c.startswith(("after|", "during|"))]
    assert columns
    for c in columns:
        np.testing.assert_array_equal(limited[c], free[c], err_msg=c)
    tau = limited["after|fit|G|x|0"]
    assert np.isfinite(tau).sum() > 200 and 1.0 < np.nanmedian(tau) < 5.0


@pytest.mark.parametrize("name", ["decays", "csv", "a", "b", "histogram", "simulation", "stream"])
def test_the_same_result_to_the_last_digit(both, name):
    free, limited = both
    assert limited[name].size > 0
    np.testing.assert_array_equal(limited[name], free[name])


def test_the_correlation_is_the_same(both):
    # the sum over the photons is taken in another order: the last digits may differ
    free, limited = both
    assert limited["correlation"].max() > 0.5
    np.testing.assert_allclose(limited["correlation"], free["correlation"], rtol=1e-12)
