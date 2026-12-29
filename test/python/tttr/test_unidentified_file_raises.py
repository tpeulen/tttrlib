"""An unidentifiable file must raise, not read as zero photons.

`TTTR(path)` used to print "File ... not supported." to stderr and hand back a
TTTR with no events. A caller in a script, a notebook or a GUI then computed a
count rate, a correlation or a lifetime from nothing and saw no error at all —
anything that captured stderr, or simply was not watching it, got a
measurement that appeared to run and produced no signal (BUGS 2026-08-11, the
half the entry called "the dangerous one").

Detection failure is now an exception naming the path.
"""

import pathlib
import tempfile
import unittest

import tttrlib


class TestUnidentifiedFileRaises(unittest.TestCase):

    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp())

    def test_a_file_of_an_unknown_format_raises(self):
        p = self.tmp / "not_a_photon_file.bin"
        p.write_bytes(b"this is not any TTTR container" * 100)
        with self.assertRaises(Exception) as caught:
            tttrlib.TTTR(str(p))
        self.assertIn(str(p), str(caught.exception))

    def test_a_text_file_raises(self):
        """Text passed for a Becker & Hickl SPC-QC file whenever its first word had the raw bit."""
        texts = {
            "readme.md": "# Test data\n\nFiles of several instruments.\n" * 40,
            "table.csv": "time,counts\n" + "".join(f"{i},{i * 7 % 13}\n" for i in range(900)),
            "notes.txt": "d\u00e9tecteur vert, \u00b5s-ALEX, 20 \u00b0C\n" * 60,
            "cyrillic.txt": "\u0442\u0435\u043a\u0441\u0442 \u043d\u0430 \u0440\u0443\u0441\u0441\u043a\u043e\u043c\n" * 60,
            "refs.bib": "@article{key2020,\n  title = {A title},\n}\n" * 80,
            "short.txt": "\nabcdefghijk",
        }
        for first in range(0x20, 0x7F):  # every printable byte that decides the raw bit
            texts[f"word_{first}.txt"] = "abc" + chr(first) + " and more text after it\n" * 5
        for name, text in texts.items():
            with self.subTest(name=name):
                p = self.tmp / name
                p.write_bytes(text.encode("utf-8"))
                self.assertLess(tttrlib.inferTTTRFileType(str(p)), 0)
                with self.assertRaises(Exception):
                    tttrlib.TTTR(str(p))

    def test_a_missing_file_raises(self):
        with self.assertRaises(Exception):
            tttrlib.TTTR(str(self.tmp / "does_not_exist.ptu"))

    def test_the_message_says_what_failed_and_how_to_proceed(self):
        p = self.tmp / "mystery.dat"
        p.write_bytes(b"\x00\x01\x02\x03" * 256)
        with self.assertRaises(Exception) as caught:
            tttrlib.TTTR(str(p))
        msg = str(caught.exception)
        # The two things stderr never said: which step failed, and the way out.
        self.assertIn("could not be determined", msg)
        self.assertIn("container type", msg)

    def test_an_unknown_container_name_raises(self):
        p = self.tmp / "x.ptu"
        p.write_bytes(b"\x00" * 64)
        with self.assertRaises(Exception):
            tttrlib.TTTR(str(p), "NoSuchContainerFormat")

    def test_a_missing_file_is_called_missing(self):
        """Not "unsupported container type": the fault is in the path, not in the format."""
        p = self.tmp / "does_not_exist.ptu"
        for arguments in ((str(p),), (str(p), "auto"), (str(p), "auto", True)):
            with self.subTest(arguments=arguments[1:]):
                with self.assertRaises(RuntimeError) as caught:
                    tttrlib.TTTR(*arguments)
                msg = str(caught.exception)
                self.assertIn(str(p), msg)
                self.assertIn("does not exist", msg)
                self.assertNotIn("container type", msg)

    def test_an_empty_file_is_called_empty(self):
        p = self.tmp / "empty.ptu"
        p.write_bytes(b"")
        with self.assertRaises(RuntimeError) as caught:
            tttrlib.TTTR(str(p))
        msg = str(caught.exception)
        self.assertIn(str(p), msg)
        self.assertIn("is empty", msg)
        self.assertNotIn("container type", msg)

    def test_a_file_that_may_not_be_read_says_so(self):
        import os
        p = self.tmp / "locked.ptu"
        p.write_bytes(b"\x00" * 64)
        os.chmod(p, 0)
        try:
            if os.access(p, os.R_OK):
                self.skipTest("this user reads every file (administrator, or Windows)")
            with self.assertRaises(RuntimeError) as caught:
                tttrlib.TTTR(str(p))
            msg = str(caught.exception)
            self.assertIn(str(p), msg)
            self.assertIn("cannot be opened for reading", msg)
        finally:
            os.chmod(p, 0o600)

    def test_an_unknown_container_name_is_called_unknown(self):
        """With the names that are known, and without advice to pass a type: one was passed."""
        p = self.tmp / "x.ptu"
        p.write_bytes(b"\x00" * 64)
        with self.assertRaises(RuntimeError) as caught:
            tttrlib.TTTR(str(p), "NoSuchContainerFormat")
        msg = str(caught.exception)
        self.assertIn("'NoSuchContainerFormat' is not known", msg)
        self.assertIn("PTU", msg)
        self.assertIn(str(p), msg)
        self.assertNotIn("could not be determined", msg)

    def test_a_real_file_is_unaffected(self):
        from test_settings import settings, DATA_AVAILABLE  # type: ignore
        if not DATA_AVAILABLE:
            self.skipTest("Data directory not found")
        t = tttrlib.TTTR(settings["spc132_filename"], "SPC-130")
        self.assertGreater(len(t), 0)


if __name__ == "__main__":
    unittest.main()
