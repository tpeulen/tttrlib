"""Inspection data in a PTO container: what is refused.

A decay belongs to a detection channel, 0 or more. A call that stores nothing does not
report success.
"""
import pytest
import tttrlib

DECAY = [10, 50, 5000, 2500, 1200, 600, 300]


@pytest.fixture
def container(tmp_path):
    f = tttrlib.PtoFile()
    assert f.create(str(tmp_path / "inspection.pto"), "inspection")
    yield f
    f.close()


def test_a_negative_channel_is_refused(container):
    assert container.add_inspection_decay(-1, tttrlib.VectorUint32(DECAY), 0.032) is False
    assert not container.has(container.find("decay_ch-1"))
    assert container.add_inspection_decay(0, tttrlib.VectorUint32(DECAY), 0.032) is True
    assert container.has(container.find("decay_ch0"))


def test_a_call_without_data_is_no_success(container):
    empty = tttrlib.VectorUint32([])
    assert container.add_inspection_data(empty, 0.01, empty, 0.032, "") is False
    assert not container.has(container.find("time_trace"))
    assert not container.has(container.find("decay_ch0"))


def test_each_part_alone_is_stored(container):
    empty = tttrlib.VectorUint32([])
    assert container.add_inspection_data(tttrlib.VectorUint32([1, 2, 3]), 0.01, empty, 0.032, "") is True
    assert container.has(container.find("time_trace"))
    assert container.add_inspection_data(empty, 0.01, tttrlib.VectorUint32(DECAY), 0.032, "") is True
    assert container.has(container.find("decay_ch0"))
    assert container.add_inspection_data(empty, 0.01, empty, 0.032, '{"a": 1}') is True
    assert container.has(container.find("tttr_metadata"))
