# SPDX-License-Identifier: BSD-3-Clause
"""Writing a file as PTU keeps what its header says.

The tags are read here from the bytes of the file, not with tttrlib: a reader and
a writer that make the same mistake agree with each other. Three things were lost:

* the image header of an HT3 (one entry per 4-byte word, written as one byte: 256
  pixels became 0) and its frame marker (the value 4 read as marker number 4), so
  a scan of 40 frames came back as one;
* every character above 0x7F (PicoQuant's files hold one byte per character, 0xB5
  for the micro sign; UTF-8 was written);
* the values of a Float8Array, of which the reader also read past its buffer.
"""

import os
import struct
import tempfile
import unittest

import numpy as np

import tttrlib
from test_settings import DATA_AVAILABLE, settings  # type: ignore

EMPTY8, BOOL8, INT8, FLOAT8 = 0xFFFF0008, 0x00000008, 0x10000008, 0x20000008
FLOAT8_ARRAY, ANSI, WIDE, BLOB = 0x2001FFFF, 0x4001FFFF, 0x4002FFFF, 0xFFFFFFFF


def raw_tags(path):
    """``[((name, index), (type, bytes of the value))]`` in the order of the file."""
    tags = []
    with open(path, "rb") as f:
        assert f.read(16)[:6] == b"PQTTTR"
        while True:
            name, idx, typ, value = struct.unpack("<32siI8s", f.read(48))
            if typ in (FLOAT8_ARRAY, ANSI, WIDE, BLOB):
                value += f.read(struct.unpack("<q", value)[0])
            name = name.split(b"\0")[0].decode("ascii")
            if name == "Header_End":
                return tags
            tags.append(((name, idx), (typ, value)))


def ptu_bytes(*tags):
    out = b"PQTTTR\0\0" + b"1.0.00\0\0"
    basic = [("TTResultFormat_TTTRRecType", INT8, struct.pack("<q", 0x01010304)),
             ("MeasDesc_GlobalResolution", FLOAT8, struct.pack("<d", 5e-8)),
             ("MeasDesc_Resolution", FLOAT8, struct.pack("<d", 4e-12))]
    for name, typ, value in [*basic, *tags, ("Header_End", EMPTY8, bytes(8))]:
        head = name.encode().ljust(32, b"\0") + struct.pack("<iI", -1, typ)
        if typ in (FLOAT8_ARRAY, ANSI, WIDE, BLOB):
            head += struct.pack("<q", len(value))
        out += head + value
    return out + np.asarray([(3 << 25) | (7 << 10) | 5], dtype="<u4").tobytes()


class _Files(unittest.TestCase):

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = folder.name

    def path(self, name):
        return os.path.join(self.folder, name)

    def rewritten(self, *tags):
        """The raw tags after reading a PTU with *tags* and writing it again."""
        source, target = self.path("source.ptu"), self.path("target.ptu")
        with open(source, "wb") as f:
            f.write(ptu_bytes(*tags))
        data = tttrlib.TTTR(source)
        self.assertTrue(data.write(target))
        return data, dict(raw_tags(source)), dict(raw_tags(target))


class TestTagsOfAPtu(_Files):

    def test_text_keeps_its_encoding_and_ends_with_a_zero(self):
        for text in (b"", b"a", b"seven77", b"eight888", b"x" * 32, b"x" * 33,
                     b"Pinhole: 111.46 \xb5m, 20 \xb0C"):
            with self.subTest(text=text):
                padded = text.ljust((len(text) // 8 + 1) * 8, b"\0")
                data, before, after = self.rewritten(("File_Comment", ANSI, padded))
                self.assertEqual(data.header.tag("File_Comment")["value"], text.decode("latin-1"))
                self.assertEqual(after["File_Comment", -1], before["File_Comment", -1])

    def test_text_without_a_final_zero_ends_with_its_field(self):
        """Earlier versions wrote a text of 32 characters like this."""
        data, _, _ = self.rewritten(("File_Comment", ANSI, b"y" * 32), ("After", INT8, b"\xff" * 8))
        self.assertEqual(data.header.tag("File_Comment")["value"], "y" * 32)

    def test_array_of_numbers(self):
        values = [1.5, -2.25, 1e-12, 4e9]
        data, before, after = self.rewritten(
            ("Curve", FLOAT8_ARRAY, np.asarray(values, "<f8").tobytes()))
        self.assertEqual(list(data.header.tag("Curve")["value"]), values)
        self.assertEqual(after["Curve", -1], before["Curve", -1])

    def test_true_is_all_ones(self):
        _, before, after = self.rewritten(("On", BOOL8, b"\xff" * 8), ("Off", BOOL8, bytes(8)))
        self.assertEqual(after["On", -1], before["On", -1])
        self.assertEqual(after["Off", -1], before["Off", -1])

    @unittest.skipUnless(DATA_AVAILABLE, "no test data")
    def test_every_tag_of_a_scan_is_unchanged(self):
        """The number of records is the writer's own: it packs the overflows its way."""
        for key in ("clsm_sp5_filename", "clsm_sp8_filename", "clsm_single_frame_ptu_filename",
                    "microtime_th260_beads_filename", "zeiss980_cell1_idx4_filename"):
            with self.subTest(file=key):
                if not os.path.exists(settings[key]):
                    self.skipTest("not in this copy of the test data")
                target = self.path(key + ".ptu")
                data = tttrlib.TTTR(settings[key])
                self.assertTrue(data.write(target))
                before = [t for t in raw_tags(settings[key])
                          if t[0][0] != "TTResult_NumberOfRecords"]
                after = dict(raw_tags(target))
                self.assertEqual([(k, after.get(k)) for k, _ in before], before)


def scan(data):
    image = tttrlib.CLSMImage(data, channels=sorted({int(c) for c in np.unique(
        np.asarray(data.routing_channels)[np.asarray(data.event_types) == 0])}), fill=True)
    return np.asarray(image.intensity)


@unittest.skipUnless(DATA_AVAILABLE, "no test data")
class TestImageOfAnHt3(_Files):

    IMAGES = ("clsm_ht3_sample1_filename", "clsm_ht3_img_filename")

    def test_the_image_is_the_same_as_ptu(self):
        for key in self.IMAGES:
            with self.subTest(file=key):
                source = tttrlib.TTTR(settings[key])
                expected = scan(source)
                target = self.path(key + ".ptu")
                self.assertTrue(source.write(target))
                found = scan(tttrlib.TTTR(target))
                self.assertGreater(expected.sum(), 0)
                self.assertEqual(found.shape, expected.shape)
                np.testing.assert_array_equal(found, expected)

    def test_the_header_in_the_ptu(self):
        """PTU numbers the markers: 3 is the marker with the value 4."""
        target = self.path("image.ptu")
        tttrlib.TTTR(settings["clsm_ht3_img_filename"]).write(target)
        tags = dict(raw_tags(target))
        numbers = {n: struct.unpack("<q", tags["ImgHdr_" + n, -1][1])[0]
                   for n in ("Frame", "LineStart", "LineStop", "PixX", "PixY")}
        self.assertEqual(numbers,
                         {"Frame": 3, "LineStart": 1, "LineStop": 2, "PixX": 256, "PixY": 256})
        blob = tags["ImgHdr", -1][1][8:]
        self.assertEqual(np.frombuffer(blob, "<i4")[:8].tolist(), [3, 3, 3, 1, 2, 0, 256, 256])
        with open(settings["clsm_ht3_img_filename"], "rb") as f:
            self.assertIn(blob, f.read(4096))

    def test_a_streamed_ptu_numbers_the_markers_too(self):
        source = tttrlib.TTTR(settings["clsm_ht3_img_filename"])
        target = self.path("streamed.ptu")
        writer = tttrlib.RecordStreamWriter(0)
        self.assertTrue(writer.create(target, source.header), writer.error())
        writer.append(*(np.asarray(column)[:1000] for column in (
            source.macro_times, source.micro_times, source.routing_channels, source.event_types)))
        self.assertTrue(writer.close(), writer.error())
        tags = dict(raw_tags(target))
        self.assertEqual(struct.unpack("<q", tags["ImgHdr_Frame", -1][1])[0], 3)
        self.assertEqual(source.header.tag("ImgHdr_Frame")["value"], 4)  # the source keeps its own

    def test_back_to_ht3_and_through_a_pto(self):
        source = tttrlib.TTTR(settings["clsm_ht3_img_filename"])
        expected = scan(source)
        for between in ("image.ptu", "image.pto"):
            with self.subTest(between=between):
                self.assertTrue(source.write(self.path(between)))
                self.assertTrue(tttrlib.TTTR(self.path(between)).write(self.path("back.ht3")))
                back = tttrlib.TTTR(self.path("back.ht3"))
                self.assertEqual(back.header.tag("ImgHdr")["value"],
                                 source.header.tag("ImgHdr")["value"])
                np.testing.assert_array_equal(scan(back), expected)


if __name__ == "__main__":
    unittest.main()
