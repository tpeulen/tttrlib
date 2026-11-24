# SPDX-License-Identifier: BSD-3-Clause
"""A SymPhoTime configuration (.pus) reads as a PTU header with no records.

SymPhoTime 64 keeps its defaults (TCSPC levels and offsets per input, sync divider,
the Sepia II it drove) in a ``.pus`` file: magic ``PQDEFLT`` and the PTU tag layout,
nothing after ``Header_End``. Found reading the timeharp PC's PIE.pus (SymPhoTime
2.11, MultiHarp 150) to set up an acquisition the way SymPhoTime does.
"""
import json
import os
import struct
import subprocess
import sys
import tempfile
import unittest

import tttrlib


def _tag(ident, typ, value, idx=-1):
    head = ident.encode().ljust(32, b"\0") + struct.pack("<iI", idx, typ)
    if typ == 0x4001FFFF:                                   # AnsiString
        data = value.encode() + b"\0"
        data += b"\0" * (-len(data) % 8)
        return head + struct.pack("<q", len(data)) + data
    if typ == 0x20000008:                                   # Float8
        return head + struct.pack("<d", value)
    return head + struct.pack("<q", value)


def _write_pus(path):
    h = b"PQDEFLT\0" + b"1.0.00\0\0"
    h += _tag("CreatorSW_Name", 0x4001FFFF, "SymPhoTime 64")
    h += _tag("MultiHarp_SyncDivider", 0x10000008, 2)
    h += _tag("MultiHarp_Sync_TrgLevel", 0x10000008, -250)
    h += _tag("MultiHarp_Ch3_Offset", 0x10000008, 300)
    h += _tag("TCSPC_LastUsed_SN", 0x4001FFFF, "0000000")
    h += _tag("Default_SyncRate", 0x20000008, 25.0)
    h += _tag("Header_End", 0xFFFF0008, 0)
    with open(path, "wb") as f:
        f.write(h)


class TestPusHeader(unittest.TestCase):

    def test_a_pus_reads_as_a_header_of_zero_records(self):
        with tempfile.TemporaryDirectory() as d:
            fn = os.path.join(d, "PIE.pus")
            _write_pus(fn)
            t = tttrlib.TTTR(fn)                            # container inferred from the magic
            self.assertEqual(len(t), 0)
            tags = {x["name"]: x["value"] for x in json.loads(t.header.json)["tags"]}
            self.assertEqual(tags["MultiHarp_SyncDivider"], 2)
            self.assertEqual(tags["MultiHarp_Sync_TrgLevel"], -250)
            self.assertEqual(tags["MultiHarp_Ch3_Offset"], 300)
            self.assertEqual(tags["TCSPC_LastUsed_SN"], "0000000")
            self.assertAlmostEqual(tags["Default_SyncRate"], 25.0)

    def test_reading_a_pus_says_nothing_on_stderr(self):
        with tempfile.TemporaryDirectory() as d:
            fn = os.path.join(d, "PIE.pus")
            _write_pus(fn)
            code = f"import tttrlib; print(len(tttrlib.TTTR({fn!r}, 'PTU')))"
            flags = ["-S"] if sys.flags.no_site else []
            run = subprocess.run([sys.executable, *flags, "-c", code], capture_output=True,
                                 text=True, env=os.environ.copy())
            self.assertEqual(run.stdout.strip().splitlines()[-1], "0")
            self.assertNotIn("undefined", run.stderr)


if __name__ == "__main__":
    unittest.main()
