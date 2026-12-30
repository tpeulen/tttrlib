"""Asking for the type of a file prints nothing: a missing one is an answer (-1), not a message.

Eight checks each wrote "Error opening file" to the error output. In a program that changes its error
output while another thread asks, Windows ends the process at such a write (ChiSurf's tests, one run
in twenty).
"""
import subprocess
import sys


def test_a_missing_file_has_no_type_and_no_message(tmp_path):
    code = f"import tttrlib; print(tttrlib.inferTTTRFileType({str(tmp_path / 'none.ptu')!r}))"
    done = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert done.stdout.strip() == "-1", done.stderr
    assert "Error opening" not in done.stderr
