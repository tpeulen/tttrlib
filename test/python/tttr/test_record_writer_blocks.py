"""The record encoders write in blocks, not one fwrite per record, straight from the arrays.

One fwrite per 4-byte record took the C runtime's stream lock every time: about
50 ns an event (worse on Windows), the bulk of streaming a 6 MHz acquisition to
a PTU. Batching must not change a single byte: chunks of every size around the
block -- smaller, equal, larger, many blocks -- give the same records as one
write, and the stream's record count still matches what is on disk.
"""
import os
import tempfile

import numpy as np
import tttrlib

_TY_F8, _TY_I8 = 0x20000008, 0x10000008
_REC_MULTIHARP_T3 = 0x00010304


def _header(clock=2.5e-8, res=1e-11):
    probe = tttrlib.TTTR()
    probe.append_events(np.zeros(1, np.uint64), np.zeros(1, np.uint16),
                        np.zeros(1, np.int8), np.zeros(1, np.int8))
    h = probe.header
    h.set_tag("MeasDesc_GlobalResolution", clock, _TY_F8)
    h.set_tag("MeasDesc_Resolution", res, _TY_F8)
    h.set_tag("TTResultFormat_TTTRRecType", _REC_MULTIHARP_T3, _TY_I8)
    h.set_tag("MeasDesc_RecordingMode", 3, _TY_I8)
    return h


def _events(n, seed=3):
    rng = np.random.default_rng(seed)
    # gaps up to a few wraps: overflow records between photons too
    macro = np.cumsum(rng.integers(1, 3000, n)).astype(np.uint64)
    return (macro, rng.integers(0, 2000, n).astype(np.uint16),
            rng.integers(0, 4, n).astype(np.int8), np.zeros(n, np.int8))


def _stream(path, events, cuts):
    w = tttrlib.RecordStreamWriter(0)          # PTU
    assert w.create(path, _header(), "blocks")
    start = 0
    for end in list(cuts) + [len(events[0])]:
        assert w.submit_events(*(a[start:end] for a in events))
        start = end
    w.close() if hasattr(w, "close") else w.finish()
    return w


import pytest


@pytest.mark.parametrize("block", [None, "4096", str(1 << 20)])
def test_chunks_around_the_block_size_write_the_same_records(tmp_path, monkeypatch, block):
    if block is not None:   # TTTRLIB_WRITE_BLOCK_BYTES: the block, never the bytes
        monkeypatch.setenv("TTTRLIB_WRITE_BLOCK_BYTES", block)
    events = _events(200_000)
    one = str(tmp_path / "one.ptu")
    _stream(one, events, [])
    ref = open(one, "rb").read()
    # 16384 records = one 64 KiB block; cut below, at, above and far above it
    for cuts in ([1, 2, 3], [16383, 16384, 16385, 32768], list(range(7, 200_000, 9_999)),
                 [100_000]):
        path = str(tmp_path / f"c{len(cuts)}.ptu")
        _stream(path, events, cuts)
        assert open(path, "rb").read() == ref, cuts
    t = tttrlib.TTTR(one)
    assert len(t) == 200_000
    np.testing.assert_array_equal(t.macro_times, events[0])
    np.testing.assert_array_equal(t.micro_times, events[1])
