"""PTU dtime records are already binned; BinningFactor does not shrink the field."""
import numpy as np
import tttrlib


def test_binned_ptu_retains_photons_above_1024(tmp_path):
    micro = np.array([0, 1000, 1024, 1400, 1563], dtype=np.uint16)
    stream = tttrlib.TTTR(np.arange(len(micro), dtype=np.uint64), micro,
                          np.zeros(len(micro), dtype=np.int8), np.zeros(len(micro), dtype=np.int8))
    stream.header.set_macro_time_resolution(50e-9)
    stream.header.set_micro_time_resolution(32e-12)
    stream.header.set_int_tag("MeasDesc_BinningFactor", 32)
    stream.header.set_number_of_micro_time_channels(32768)
    path = tmp_path / "binned.ptu"
    assert stream.write(str(path), "PTU")
    loaded = tttrlib.TTTR(str(path), "PTU")
    assert loaded.header.number_of_micro_time_channels >= 1564
    counts, _ = loaded.get_microtime_histogram(1)
    assert counts[1563] == 1 and int(np.sum(counts)) == len(micro)
