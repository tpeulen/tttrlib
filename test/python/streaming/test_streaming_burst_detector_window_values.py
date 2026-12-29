"""`StreamingBurstDetector`: a window value that is refused leaves the detector as it was."""
import pytest
import tttrlib


def detector():
    return tttrlib.StreamingBurstDetector(10, 5e-6, 1e-8)


@pytest.mark.parametrize("bad", [0, -3])
def test_a_refused_number_of_photons_is_not_stored(bad):
    det = detector()
    with pytest.raises(Exception):
        det.set_window_photons(bad)
    assert det.window_photons() == 10
    for t in range(0, 400, 10):              # the next photons are searched with 10
        det.push_photon(t)
    det.flush()
    assert det.photon_count() == 40
    assert len(det.get_burst_indices()) == 2


@pytest.mark.parametrize("bad", [0.0, -1e-6])
def test_a_refused_window_time_is_not_stored(bad):
    det = detector()
    with pytest.raises(Exception):
        det.set_window_time(bad)
    assert det.window_time() == 5e-6


def test_accepted_values_are_stored():
    det = detector()
    det.set_window_photons(5)
    det.set_window_time(1e-5)
    assert det.window_photons() == 5 and det.window_time() == 1e-5
