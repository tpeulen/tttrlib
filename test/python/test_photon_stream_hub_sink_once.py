"""`PhotonStreamHub.add_sink`: a consumer that is attached twice gets every photon once."""
import numpy as np
import tttrlib


class Counter(tttrlib.PhotonSink):
    def __init__(self):
        super().__init__()
        self.n = 0

    def submit(self, macro, micro, chan, etype, n):
        self.n += int(n)
        return True

    def flush(self):
        return True

    def sink_name(self):
        return "counter"


def events(n):
    return (np.arange(n, dtype=np.uint64), np.zeros(n, dtype=np.uint16),
            np.zeros(n, dtype=np.int8), np.zeros(n, dtype=np.int8))


def test_a_sink_added_twice_is_attached_once():
    hub, counter = tttrlib.PhotonStreamHub(), Counter()
    hub.add_sink(counter)
    hub.add_sink(counter)
    assert hub.n_sinks() == 1
    assert hub.submit_events(*events(500)), hub.error()
    assert counter.n == 500
    hub.remove_sink(counter)
    assert hub.n_sinks() == 0
    hub.submit_events(*events(500))
    assert counter.n == 500


def test_two_sinks_are_two_sinks():
    hub, a, b = tttrlib.PhotonStreamHub(), Counter(), Counter()
    hub.add_sink(a)
    hub.add_sink(b)
    assert hub.n_sinks() == 2
    assert hub.submit_events(*events(100)), hub.error()
    assert (a.n, b.n) == (100, 100)
