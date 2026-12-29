"""Two lists of C++ objects that Python can read: the bursts of `StreamingBurstDetector`
and the emitters of `SimSystem`."""
import numpy as np
import pytest
import tttrlib


def test_the_bursts_of_the_streaming_detector():
    det = tttrlib.StreamingBurstDetector(10, 5e-6, 1e-8)     # 10 photons within 500 ticks
    times = list(range(0, 100000, 10000)) + list(range(200000, 200400, 10)) + [400000, 500000]
    for t in times:
        det.push_photon(t)
    det.flush()
    bursts = list(det.get_bursts())
    indices = np.asarray(det.get_burst_indices()).reshape(-1, 2)
    assert len(bursts) == len(indices) == 1
    burst = bursts[0]
    assert isinstance(burst, tttrlib.StreamingBurst)
    assert (burst.start_idx, burst.end_idx) == tuple(indices[0])
    assert burst.start_time == times[burst.start_idx]
    assert burst.end_time == times[burst.end_idx]
    assert burst.count == burst.end_idx - burst.start_idx + 1


def test_the_emitters_of_a_system():
    system = tttrlib.SimSystem()
    positions = [(0.1, 0.2, 0.3), (-1.0, 0.5, 2.0)]
    for x, y, z in positions:
        system.add_fluorophore(x, y, z, 0)
    emitters = list(system.emitters())
    assert len(emitters) == 2
    assert isinstance(emitters[0], tttrlib.SimEmitter)
    assert [(e.x, e.y, e.z) for e in emitters] == positions
    assert [e.species for e in emitters] == [0, 0]
