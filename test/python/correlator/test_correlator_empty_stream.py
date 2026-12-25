"""A correlator of nothing has no duration; it used to read before the start of its arrays and crash."""
import numpy as np
import tttrlib


def test_a_correlator_can_be_made_from_a_container_without_photons():
    correlator = tttrlib.Correlator(tttr=tttrlib.TTTR())
    assert correlator.dt() == 0


def test_streams_without_photons_have_no_duration():
    correlator = tttrlib.Correlator()
    correlator.set_macrotimes(np.array([], dtype=np.uint64), np.array([], dtype=np.uint64))
    assert correlator.dt() == 0
