"""A file that names its format is not read as another one.

A record stream has no signature, so any bytes can be read as one. A PTU file read as SPC-130
gave thousands of photons that were never measured, without an error; read as HT3, the sizes of
its "header" asked for more memory than the computer had, and the system ended the program.
"""

import subprocess
import sys

import numpy as np
import pytest

import tttrlib

N = 5000
#: container type -> extension of the file tttrlib writes for it
WRITTEN = {
    "PTU": "ptu",
    "HT3": "ht3",
    "SPC-130": "spc",
    "PHOTON-HDF5": "h5",
    "PHOTONS": "photons",
    "PTO": "pto",
}
#: those with a signature in their first bytes
SIGNED = ("PTU", "PHOTON-HDF5", "PHOTONS", "PTO")


@pytest.fixture(scope="module")
def files(tmp_path_factory):
    rng = np.random.default_rng(0)
    photons = tttrlib.TTTR(
        np.cumsum(rng.integers(1, 2000, N)).astype(np.uint64),
        rng.integers(0, 4000, N).astype(np.uint16),
        rng.integers(0, 2, N).astype(np.int8),
        np.zeros(N, np.int8),
    )
    folder = tmp_path_factory.mktemp("containers")
    out = {}
    for name, extension in WRITTEN.items():
        out[name] = str(folder / ("run." + extension))
        photons.write(out[name])
    return out


@pytest.mark.parametrize("name", WRITTEN)
def test_a_file_opens_as_what_it_is(files, name):
    assert len(tttrlib.TTTR(files[name], name)) == N
    if name != "SPC-130":  # known by a plausible clock, and photons made from arrays have none
        assert len(tttrlib.TTTR(files[name])) == N


@pytest.mark.parametrize("name", SIGNED)
@pytest.mark.parametrize("asked", ["SPC-130", "SPC-600_256", "HT3", "CZ-RAW", "PTU", "PHOTONS", "PTO"])
def test_a_file_with_a_signature_is_refused_as_anything_else(files, name, asked):
    if asked == name:
        pytest.skip("its own format")
    with pytest.raises(RuntimeError, match=f"is a {name} file and cannot be read as {asked}"):
        tttrlib.TTTR(files[name], asked)
    number = tttrlib.inferTTTRFileType(files[asked]) if asked in files else -1
    if number >= 0:
        with pytest.raises(RuntimeError, match=f"is a {name} file and cannot be read as {asked}"):
            tttrlib.TTTR(files[name], number)


@pytest.mark.parametrize("asked", ["PTU", "HT3", "PHOTONS", "PTO"])
def test_a_file_without_the_signature_is_refused_as_a_format_that_has_one(files, asked):
    with pytest.raises(RuntimeError, match=f"is not a {asked} file"):
        tttrlib.TTTR(files["SPC-130"], asked)


def test_the_sizes_in_a_damaged_ht3_header_do_not_take_the_memory(files, tmp_path):
    """In a process of its own: the old reader was killed, and pytest with it."""
    with open(files["HT3"], "rb") as f:
        data = bytearray(f.read())
    # The header ends with SyncRate, StopAfter, StopReason, ImgHdrSize (int32) and nRecords (int64).
    good = tttrlib.TTTR(files["HT3"])
    end = len(data) - 4 * good.header.number_of_records if hasattr(
        good.header, "number_of_records") else good.header.end
    end = end() if callable(end) else end
    size_at = end - 8 - 4
    assert int.from_bytes(data[size_at:size_at + 4], "little") == 0
    data[size_at:size_at + 4] = (2**31 - 1).to_bytes(4, "little")
    broken = tmp_path / "broken.ht3"
    broken.write_bytes(data)
    script = (
        "import sys, resource\n"
        "resource.setrlimit(resource.RLIMIT_AS, (4 << 30, 4 << 30))\n"
        "import tttrlib\n"
        "print(len(tttrlib.TTTR(sys.argv[1], 'HT3')))\n"
        if sys.platform.startswith("linux") else
        "import sys, tttrlib\nprint(len(tttrlib.TTTR(sys.argv[1], 'HT3')))\n"
    )
    done = subprocess.run([sys.executable, "-c", script, str(broken)], capture_output=True, text=True,
                          errors="replace", timeout=120)
    assert done.returncode == 0, done.stderr[-2000:]
    assert int(done.stdout.split()[-1]) == N
