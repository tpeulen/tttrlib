"""The PTO.MFDB layer over PtoFile: tags, lineage, verified blobs, lock, interleave."""
import importlib.util
import os
import subprocess
import sys

import numpy as np
import pytest

import tttrlib


def _container(tmp_path):
    path = str(tmp_path / "m.pto")
    f = tttrlib.PtoFile()
    assert f.create(path, "test")
    return path, f


def test_blob_is_described_and_read_back_verified(tmp_path):
    path, f = _container(tmp_path)
    source = f.add("tttr_photon_stream", "ptu", "m.ptu", b"photons")
    uid = tttrlib.pto_add_blob(f, "calibration_data", "json", "cal", b'{"g": 1}',
                               operation_type="calibration", mime_type="application/json",
                               derived_from=source, software="ndxplorer 1.2")
    assert f.commit()
    f.close()

    f = tttrlib.PtoFile()
    assert f.open(path, False)
    assert tttrlib.pto_read_blob(f, uid) == b'{"g": 1}'
    assert tttrlib.pto_tag(f, uid, "_mmfdb_operation.operation_type") == "calibration"
    assert tttrlib.pto_tag(f, uid, "_mmfdb_operation.software_version") == "1.2"
    assert tttrlib.pto_tag(f, uid, "_mmfdb_artifact.size_bytes") == 8
    assert tttrlib.pto_tag(f, uid, "no.such_item", default=None) is None
    assert tttrlib.pto_tag(f, uid, "_mmfdb_operation.settings_hash") == \
        tttrlib.pto_settings_hash(None)
    assert tttrlib.pto_parents(f, uid) == [source]
    f.close()


def test_describing_twice_records_a_parent_once(tmp_path):
    _, f = _container(tmp_path)
    parent = f.add("tttr_photon_stream", "ptu", "m.ptu", b"x")
    uid = f.add("burst_table", "dstore", "b", b"y")
    tttrlib.pto_describe(f, uid, derived_from=[parent])
    tttrlib.pto_describe(f, uid, derived_from=[parent])
    assert tttrlib.pto_parents(f, uid) == [parent]
    ids = [t for t in f.tags_for(uid) if t.name == "_mmfdb_artifact.artifact_id"]
    assert len(ids) == 1


def test_a_corrupted_blob_is_refused(tmp_path):
    _, f = _container(tmp_path)
    uid = tttrlib.pto_add_blob(f, "calibration_data", "json", "cal", b"abc")
    assert f.update(uid, b"abd")
    with pytest.raises(RuntimeError, match="checksum"):
        tttrlib.pto_read_blob(f, uid)
    assert tttrlib.pto_read_blob(f, uid, verify=False) == b"abd"


def test_a_second_writer_is_told_who_holds_the_lock(tmp_path):
    path = str(tmp_path / "m.pto")
    with tttrlib.PtoWriteLock(path):
        with pytest.raises(tttrlib.PtoLockedError, match=f"open for writing by pid {os.getpid()}"):
            tttrlib.PtoWriteLock(path).acquire()
    tttrlib.PtoWriteLock(path).acquire().release()
    assert os.listdir(tmp_path) == []


@pytest.mark.skipif(importlib.util.find_spec("fcntl") is None,
                    reason="Windows removes no file that is open, so this cannot happen there")
def test_a_lock_on_the_file_of_a_writer_that_ended_is_not_a_lock(tmp_path, monkeypatch):
    """The second writer opens the lock file; before it locks, the first ends and a third begins.
    The second would then hold a deleted file, and write at the same time as the third."""
    import fcntl
    path = str(tmp_path / "m.pto")
    first, second, third = (tttrlib.PtoWriteLock(path) for _ in range(3))
    first.acquire()
    flock, pending = fcntl.flock, [True]

    def between_open_and_lock(fd, operation):
        if pending and operation & fcntl.LOCK_NB:
            pending.clear()
            first.release()
            third.acquire()
        return flock(fd, operation)

    monkeypatch.setattr(fcntl, "flock", between_open_and_lock)
    with pytest.raises(tttrlib.PtoLockedError):
        second.acquire()
    third.release()
    second.acquire().release()


def test_another_process_is_refused_until_the_first_is_done(tmp_path):
    path = str(tmp_path / "m.pto")
    code = """
import sys, tttrlib
try:
    tttrlib.PtoWriteLock(sys.argv[1]).acquire().release()
    print("locked")
except tttrlib.PtoLockedError as exc:
    print(exc)
"""

    def other_process():
        run = subprocess.run([sys.executable, "-c", code, path], capture_output=True, text=True,
                             timeout=120, check=True)
        return run.stdout.strip()

    with tttrlib.PtoWriteLock(path):
        assert f"is open for writing by pid {os.getpid()}." in other_process()
    assert other_process() == "locked"
    assert os.listdir(tmp_path) == []


@pytest.mark.skipif(os.name != "nt", reason="only Windows denies access to a file that is being removed")
def test_a_sidecar_that_is_just_being_removed_is_waited_for(tmp_path, monkeypatch):
    refused = []

    def open_while_it_is_removed(*args, **kwargs):
        if len(refused) < 3:
            refused.append(args)
            raise PermissionError(13, "Permission denied")
        return open(*args, **kwargs)

    monkeypatch.setattr(sys.modules[tttrlib.PtoWriteLock.__module__], "open",
                        open_while_it_is_removed, raising=False)
    path = tmp_path / "m.pto"
    with tttrlib.PtoWriteLock(path):
        with pytest.raises(tttrlib.PtoLockedError):
            tttrlib.PtoWriteLock(path).acquire()


def test_a_file_system_without_locks_keeps_no_empty_sidecar(tmp_path, monkeypatch):
    """A browser's file system and some network shares refuse the lock. The write goes ahead
    unlocked, and the sidecar that the attempt has made does not stay beside the container."""
    import errno

    def no_locks(handle, lock=True):
        raise OSError(errno.ENOTSUP, "Operation not supported")

    monkeypatch.setattr(sys.modules[tttrlib.PtoWriteLock.__module__], "_lock_file", no_locks)
    path = str(tmp_path / "m.pto")
    with tttrlib.PtoWriteLock(path):
        assert os.listdir(tmp_path) == []
    assert os.listdir(tmp_path) == []
    # a sidecar that names its writer is that writer's: it stays
    (tmp_path / "m.pto.lock").write_text("pid 1")
    tttrlib.PtoWriteLock(path).acquire().release()
    assert os.listdir(tmp_path) == ["m.pto.lock"]


def test_no_write_is_lost_between_processes(tmp_path):
    """Four processes add to one number under the lock; every addition is there at the end."""
    path = tmp_path / "count"
    path.write_text("0")
    code = """
import sys, time, tttrlib
path = sys.argv[1]
for _ in range(100):
    while True:
        try:
            lock = tttrlib.PtoWriteLock(path).acquire()
            break
        except tttrlib.PtoLockedError:
            time.sleep(0.0002)
    n = int(open(path).read())
    with open(path, "w") as f:
        f.write(str(n + 1))
    lock.release()
"""
    jobs = [subprocess.Popen([sys.executable, "-c", code, str(path)]) for _ in range(4)]
    assert [job.wait(timeout=120) for job in jobs] == [0] * 4
    assert path.read_text() == "400"


def test_the_bur_interleave_and_blank_column_are_dropped():
    store = tttrlib.DataStore()
    store.add("Number of Photons", np.array([0, 5, 0, 7, 0], dtype=float))
    store.add("Duration (ms)", np.array([0, 1.5, 0, 2.5, 0]))
    store.add(" ", np.zeros(5))
    out = tttrlib.deinterleave_burst_rows(store)
    assert out.n_rows() == 2 and out.n_columns() == 2
    assert list(out.column(0).numpy()) == [5, 7]
    assert store.n_rows() == 5 and store.n_columns() == 3   # the input is untouched


def test_a_table_that_is_not_interleaved_comes_back_unchanged():
    store = tttrlib.DataStore()
    store.add("x", np.array([1.0, 0.0, 2.0]))
    assert tttrlib.deinterleave_burst_rows(store) is store
