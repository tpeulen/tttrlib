"""Every column of a photon stream is what the file says, not what the memory held.

A reader that leaves a column unwritten shows the bytes that were in the memory
before: zeros in a fresh process, anything later on. The tests therefore fill
memory of the same size with other numbers, free it, and read again.
"""

import gc
import os

import numpy as np
import pytest

import tttrlib
from test_settings import settings

N = 20_000
COLUMNS = ("macro_times", "micro_times", "routing_channels", "event_types")


def _stream(n=N, event_type=0, channel=3, micro=77, step=100):
    d = tttrlib.TTTR()
    d.append_events(
        np.arange(1, n + 1, dtype=np.uint64) * step,
        np.full(n, micro, dtype=np.uint16),
        np.full(n, channel, dtype=np.int8),
        np.full(n, event_type, dtype=np.int8),
    )
    d.header.set_macro_time_resolution(12.5e-9)
    d.header.set_micro_time_resolution(16e-12)
    return d


def _dirty(n):
    """Leave memory of the size of *n* events behind that holds no zeros."""
    streams = [_stream(n, event_type=1, channel=99, micro=4321) for _ in range(3)]
    arrays = [np.full(n * w, 1, dtype=np.uint8) for w in (1, 1, 2, 8) for _ in range(3)]
    del streams, arrays
    gc.collect()


def _columns(d):
    return {name: np.array(getattr(d, name)) for name in COLUMNS}


def _assert_same(first, again, what):
    for name in COLUMNS:
        np.testing.assert_array_equal(first[name], again[name], err_msg=f"{what}: {name}")


def _read_twice(read, what):
    """The first read against two reads out of used memory."""
    first = _columns(read())
    n = first["macro_times"].size
    assert n > 0, what
    for _ in range(2):
        _dirty(n)
        _assert_same(first, _columns(read()), what)
    return first


# --- files of the instruments ------------------------------------------------

FILES = {
    "PTU T3": ("ptu_hh_t3_filename", "PTU"),
    "PTU T2": ("ptu_hh_t2_filename", "PTU"),
    "PTU PicoHarp": ("ptu_picoharp_t3_filename", "PTU"),
    "PTU generic": ("ptu_generic_t3_filename", "PTU"),
    "HT3": ("ht3_v1_filename", "HT3"),
    "HT3 compressed": ("ht3_sf_filename", "HT3"),
    "SPC-130": ("spc132_filename", "SPC-130"),
    "SPC-600": ("spc630_filename", "SPC-600_256"),
    "SPC-QC": ("spcqc_filename", "SPC-QC"),
    "SM": ("sm_filename", "SM"),
    "CZ-RAW": ("cz_raw_filename", "CZ-RAW"),
    "PHOTON-HDF5": ("photon_hdf_filename", "PHOTON-HDF5"),
}


@pytest.mark.slow
@pytest.mark.parametrize("name", FILES)
def test_a_file_reads_the_same_out_of_used_memory(name):
    key, container = FILES[name]
    path = settings.get(key, "")
    if not os.path.isfile(path):
        pytest.skip(f"no file for {name}")
    _read_twice(lambda: tttrlib.TTTR(path, container), name)


# --- files written here: the truth is known ----------------------------------

WRITTEN = {
    "PTU": (".ptu", "PTU"),
    "HT3": (".ht3", "HT3"),
    "SPC-130": (".spc", "SPC-130"),
    "SPC-600_256": (".spc", "SPC-600_256"),
    "SPC-600_4096": (".spc", "SPC-600_4096"),
    "PHOTON-HDF5": (".hdf5", "PHOTON-HDF5"),
    "CZ-RAW": (".raw", "CZ-RAW"),
    "SM": (".sm", "SM"),
    "PTO": (".pto", "PTO"),
}


@pytest.mark.parametrize("name", WRITTEN)
@pytest.mark.parametrize("n", [500, N])
def test_photons_are_read_as_photons(tmp_path, name, n):
    suffix, container = WRITTEN[name]
    path = str(tmp_path / ("a" + suffix))
    assert _stream(n).write(path, container)
    first = _read_twice(lambda: tttrlib.TTTR(path, container), name)
    assert first["macro_times"].size == n
    assert not first["event_types"].any(), f"{name}: photons read as markers"


def test_an_sm_file_has_photons_only(tmp_path):
    """The reader did not write the event types: photons became markers."""
    path = str(tmp_path / "a.sm")
    assert _stream(1_000_000).write(path, "SM")
    for _ in range(4):
        _dirty(1_000_000)
        read = tttrlib.TTTR(path, "SM")
        assert len(read) == 1_000_000
        assert np.count_nonzero(read.event_types) == 0
        assert np.count_nonzero(read.micro_times) == 0


@pytest.mark.parametrize("name", ["PTU", "HT3", "SPC-130", "PTO"])
def test_a_converted_sm_file_keeps_its_photons(tmp_path, name):
    """The wrong event types went into the converted file."""
    path = str(tmp_path / "a.sm")
    assert _stream().write(path, "SM")
    _dirty(N)
    suffix, container = WRITTEN[name]
    out = str(tmp_path / ("b" + suffix))
    assert tttrlib.TTTR(path, "SM").write(out, container)
    d = tttrlib.TTTR(out, container)
    assert len(d) == N
    assert np.count_nonzero(d.event_types) == 0


@pytest.mark.parametrize("missing", ["detectors", "nanotimes"])
def test_photon_hdf5_without_a_dataset(tmp_path, missing):
    path = str(tmp_path / "a.hdf5")
    data = tttrlib.DataStore("photons")
    data["timestamps"] = np.arange(1, N + 1, dtype=np.uint64)
    if missing != "detectors":
        data["detectors"] = np.full(N, 3, dtype=np.uint8)
    if missing != "nanotimes":
        data["nanotimes"] = np.full(N, 77, dtype=np.uint16)
    assert tttrlib.write_hdf5_table(path, data, "photon_data")
    first = _read_twice(lambda: tttrlib.TTTR(path, "PHOTON-HDF5"), missing)
    left_out, present = {
        "detectors": ("routing_channels", "micro_times"),
        "nanotimes": ("micro_times", "routing_channels"),
    }[missing]
    assert not first[left_out].any()
    assert first[present].all()
    assert not first["event_types"].any()


def test_a_container_with_times_only(tmp_path):
    path = str(tmp_path / "a.pto")
    store = tttrlib.DataStore("photons")
    store["macro_time"] = np.arange(1, N + 1, dtype=np.uint64)
    f = tttrlib.PtoFile()
    assert f.create(path, "photons")
    assert tttrlib.pto_add_store(f, "photons", "a", store)
    assert f.commit()
    f.close()
    first = _read_twice(lambda: tttrlib.TTTR(path), "container with times only")
    for name in COLUMNS[1:]:
        assert not first[name].any(), name


def test_wrong_event_types_of_an_old_conversion_are_named(tmp_path, capfd):
    """They are not changed: a marker may have been added on purpose."""
    path = str(tmp_path / "a.pto")
    d = _stream(100, event_type=1)
    d.header.tttr_container_type = 7  # SM
    assert d.write(path, "PTO")
    capfd.readouterr()
    assert np.all(np.array(tttrlib.TTTR(path).event_types) == 1)
    assert "converted from an SM file" in capfd.readouterr().err
    good = str(tmp_path / "b.pto")
    d = _stream(100)
    d.header.tttr_container_type = 7
    assert d.write(good, "PTO")
    capfd.readouterr()
    assert len(tttrlib.TTTR(good)) == 100
    assert "WARNING" not in capfd.readouterr().err


# --- a file inside a container -----------------------------------------------


@pytest.mark.parametrize("name", ["SM", "PTU", "HT3", "SPC-130", "CZ-RAW"])
def test_a_file_inside_a_container_reads_like_the_file(tmp_path, name):
    """An SM file in a container was read as a stream without photons."""
    suffix, container = WRITTEN[name]
    path, pto = str(tmp_path / ("a" + suffix)), str(tmp_path / "a.pto")
    assert _stream().write(path, container)
    f = tttrlib.PtoFile()
    assert f.create(pto, "photons")
    assert f.add_file("photons", container.lower(), "a" + suffix, path)
    assert f.commit()
    f.close()
    inside = _read_twice(lambda: tttrlib.TTTR(pto), name)
    _assert_same(_columns(tttrlib.TTTR(path, container)), inside, name)
    part = tttrlib.TTTR()
    assert tttrlib.pto_read_events(pto, 10, 5, part)
    np.testing.assert_array_equal(part.macro_times, inside["macro_times"][10:15])


# --- streams that are put together -------------------------------------------


def test_records_without_a_channel_get_channel_zero():
    records = np.full(N, 100, dtype="<u4").tobytes()
    cz = next(
        t for t in tttrlib.decodable_record_types()
        if tttrlib.record_type_name(t) == "CZ-CONFOCOR3"
    )
    for _ in range(3):
        _dirty(N)
        d = tttrlib.TTTR()
        d.decode_records(np.frombuffer(records, dtype=np.uint8), cz)
        assert len(d) == N
        assert not np.any(d.routing_channels)
        assert not np.any(d.event_types)


@pytest.mark.parametrize("strategy", [0, 1])
@pytest.mark.parametrize("compressed", [False, True])
def test_merged_streams_can_be_appended_to(strategy, compressed):
    a, b = _stream(1000), _stream(500, channel=5, step=130)
    if compressed:
        b.enable_macro_time_compression()
    a.merge(b, 0, 0, strategy)
    assert len(a) == 1500
    assert a.data().n_rows() == 1500
    assert sorted(a.used_routing_channels) == [3, 5]
    before = _columns(a)
    a.append(_stream(10, channel=7), False, 0)
    assert len(a) == 1510
    for name in COLUMNS:
        np.testing.assert_array_equal(np.array(getattr(a, name))[:1500], before[name])
    assert np.all(np.array(a.routing_channels)[1500:] == 7)


def test_an_unknown_way_to_merge_is_refused():
    a = _stream(100)
    with pytest.raises((ValueError, RuntimeError), match="strategy 2"):
        a.merge(_stream(50), 0, 0, 2)
    assert len(a) == 100


def test_slices_and_copies_out_of_used_memory():
    d = _stream()
    rows = np.arange(0, N, 2, dtype=np.int32)
    first = _read_twice(lambda: d[rows], "selection")
    assert not first["event_types"].any()
    _read_twice(lambda: tttrlib.TTTR(d), "copy")
