"""A write that did not work says so, and an SPC file keeps its channel width."""

import os
import subprocess
import sys

import numpy as np
import pytest
import tttrlib


def _stream(n=2000, macro=31.2e-9, micro=8e-12):
    data = tttrlib.TTTR()
    data.append_events(
        np.arange(n, dtype=np.uint64) * 50,
        (np.arange(n) % 4000).astype(np.uint16),
        np.zeros(n, dtype=np.int8),
        np.zeros(n, dtype=np.int8),
        False,
        0,
    )
    data.header.set_macro_time_resolution(macro)
    data.header.set_micro_time_resolution(micro)
    data.header.set_number_of_micro_time_channels(4096)
    return data


#: Every container that TTTR.write can write.
WRITABLE = [
    "PTU", "HT3", "SPC-130", "SPC-600_256", "SPC-600_4096", "SPC-QC", "SM", "CZ-RAW",
    "PHOTON-HDF5", "PHOTONS", "BRIGHTEYES-TTR", "PTO",
]

#: Run in a process of its own: what is tested was a crash, and a limit that stays.
_PRELUDE = """
import numpy as np, tttrlib
n = {n}
d = tttrlib.TTTR()
d.append_events(np.arange(n, dtype=np.uint64) * 50, (np.arange(n) % 200).astype(np.uint16),
                np.zeros(n, np.int8), np.zeros(n, np.int8), False, 0)
d.header.set_macro_time_resolution(1e-7)
d.header.set_micro_time_resolution(1e-11)
d.header.set_number_of_micro_time_channels(256)
def write():
    try:
        return d.write({path!r}, {container!r})
    except (OSError, RuntimeError) as error:
        print("raised", error)
        return False
"""

_LIMIT = """
import resource, signal
signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
resource.setrlimit(resource.RLIMIT_FSIZE, ({limit}, resource.RLIM_INFINITY))
"""


#: HDF5 1.10 (Ubuntu 24.04) crashes when the process ends after a file could not be closed. The
#: error is reported before that; the process then ends without the clean-up of HDF5.
_LEAVE_OLD_HDF5 = """
import os, re, sys
if sys.platform == "linux" and re.search(r"libhdf5[a-z_]*\\.so\\.10[0-9]", open("/proc/self/maps").read()):
    os._exit(0)
"""


def _run(code):
    run = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, errors="replace"
    )
    assert run.returncode == 0, (run.returncode, run.stdout[-500:], run.stderr[-1500:])


@pytest.mark.parametrize("container", WRITABLE)
def test_a_folder_that_is_not_there_is_an_error_not_a_crash(tmp_path, container):
    """PTU, SPC-130 and SPC-QC wrote their header through a null pointer."""
    path = str(tmp_path / "missing" / "x.dat")
    _run(_PRELUDE.format(n=10, path=path, container=container) + "assert write() is False\n")


@pytest.mark.skipif(sys.platform == "win32", reason="no limit of the file size there")
@pytest.mark.parametrize("limit", [100, 40_000, 150_000])
@pytest.mark.parametrize("container", WRITABLE)
def test_a_file_that_is_cut_off_is_an_error(tmp_path, container, limit):
    """The system refuses to write past *limit* bytes, as a full disk does."""
    path = str(tmp_path / "x.dat")
    _run(
        _PRELUDE.format(n=200_000, path=path, container=container)
        + "assert write() is True\n"  # it fits without the limit
        + _LIMIT.format(limit=limit)
        + "assert write() is False\n"
        + (_LEAVE_OLD_HDF5 if container == "PHOTON-HDF5" else "")
    )


@pytest.mark.skipif(sys.platform == "win32", reason="no limit of the file size there")
@pytest.mark.parametrize("container", ["PTU", "HT3", "SPC-130", "SM"])
def test_a_stream_that_is_cut_off_is_an_error(tmp_path, container):
    path = str(tmp_path / "x.dat")
    _run(
        _PRELUDE.format(n=200_000, path=path, container=container)
        + _LIMIT.format(limit=40_000)
        + "w = tttrlib.RecordStreamWriter({'PTU': 0, 'HT3': 1, 'SPC-130': 2, 'SM': 7}"
        + f"[{container!r}])\n"
        + f"assert w.create({path!r}, d.header), w.error()\n"
        + "ok = w.append(d.macro_times, d.micro_times, d.routing_channels, d.event_types)\n"
        + "ok = w.close() and ok\n"
        + "assert not ok\n"
        + "assert 'x.dat' in w.error(), w.error()\n"
    )


@pytest.mark.skipif(not os.path.exists("/dev/full"), reason="Linux: a device that is always full")
@pytest.mark.parametrize("container", ["PTU", "HT3", "SPC-130", "SPC-600_4096", "SM", "CZ-RAW"])
@pytest.mark.parametrize("n", [5, 200_000])
def test_a_full_disk_is_an_error(container, n):
    """Few records stay in the buffer until the file is closed."""
    _run(
        _PRELUDE.format(n=n, path="/dev/full", container=container) + "assert write() is False\n"
    )


@pytest.mark.parametrize("container,channels", [("SPC-130", 4096), ("SPC-600_4096", 4096)])
def test_an_spc_file_keeps_the_width_of_its_channels(tmp_path, container, channels):
    """Without a .set the reader takes macro clock / 4096, here 7.62 for 8 ps."""
    path = tmp_path / "a.spc"
    assert _stream().write(str(path), container)
    back = tttrlib.TTTR(str(path), container)
    assert back.header.micro_time_resolution == pytest.approx(8e-12, rel=1e-6)
    assert back.header.number_of_micro_time_channels == channels


def test_no_side_file_where_the_reader_finds_the_width_itself(tmp_path):
    path = tmp_path / "a.spc"
    assert _stream(micro=31.2e-9 / 4096).write(str(path), "SPC-130")
    assert not (tmp_path / "a.set").exists()


@pytest.mark.parametrize("tenths", [41, 82, 135, 312])
def test_the_macro_clock_of_an_spc_file_is_rounded(tmp_path, tenths):
    """4.1 ns was written as 4.0 ns: the product with 1e10 is 40.99999..."""
    clock = tenths / 10 * 1e-9
    path = tmp_path / "a.spc"
    assert _stream(macro=clock, micro=1e-12).write(str(path), "SPC-130")
    back = tttrlib.TTTR(str(path), "SPC-130")
    assert back.header.macro_time_resolution == pytest.approx(clock, rel=1e-9)


@pytest.mark.parametrize("container", ["SPC-600_256", "SPC-600_4096", "SM", "CZ-RAW"])
def test_a_marker_is_not_written_as_a_photon(tmp_path, container):
    """These formats have no markers; each one became a photon of its channel."""
    kind = np.zeros(100, dtype=np.int8)
    kind[::10] = 1
    data = tttrlib.TTTR()
    data.append_events(
        np.arange(100, dtype=np.uint64) * 50,
        np.full(100, 7, dtype=np.uint16),
        np.zeros(100, dtype=np.int8),
        kind,
        False,
        0,
    )
    data.header.set_macro_time_resolution(1e-7)
    path = tmp_path / "a.dat"
    assert data.write(str(path), container)
    back = tttrlib.TTTR(str(path), container)
    assert len(back) == 90


def test_an_ht3_file_says_what_its_channels_are_after_joining_them(tmp_path):
    """The tags it was read with won over the ones that were set."""
    first = tmp_path / "a.ht3"
    data = _stream(micro=1e-12)
    data.header.set_number_of_micro_time_channels(32768)
    assert data.write(str(first), "HT3")
    read = tttrlib.TTTR(str(first), "HT3")
    read.header.set_micro_time_resolution(4e-12)
    read.header.set_number_of_micro_time_channels(8192)
    second = tmp_path / "b.ht3"
    assert read.write(str(second), "HT3")
    back = tttrlib.TTTR(str(second), "HT3").header
    assert back.micro_time_resolution == pytest.approx(4e-12)
    assert back.number_of_micro_time_channels == 8192
