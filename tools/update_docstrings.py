#!/usr/bin/env python
# SPDX-License-Identifier: BSD-3-Clause
"""Write ``ext/documentation.i`` anew: the docstrings of the Python API.

The descriptions that ``help(tttrlib.X)`` shows are the Doxygen comments of the C++ headers.
Doxygen reads the headers that ``doc/Doxyfile`` names and writes XML; ``tools/doxy2swig.py``
turns the XML into ``%feature("docstring")`` lines; SWIG puts them into the wrapper at the
next build. The file is checked in, so a build needs neither Doxygen nor this script.

    python tools/update_docstrings.py                  # doxygen from PATH
    python tools/update_docstrings.py --doxygen /path/to/doxygen

Run it after a comment in a header under ``modules/`` changed. Then build and run
``python tools/check_api_docstrings.py``.
"""
from __future__ import annotations

import argparse
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
HEAD = ("// SPDX-License-Identifier: BSD-3-Clause\n"
        "// Made by tools/update_docstrings.py from the comments of the C++ headers. Do not edit:\n"
        "// change the comment in the header and run the script again.\n\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--doxygen", default=shutil.which("doxygen"), help="the doxygen program")
    parser.add_argument("--output", type=pathlib.Path, default=ROOT / "ext" / "documentation.i")
    args = parser.parse_args(argv)
    if not args.doxygen:
        print("doxygen was not found. Install it, or name it with --doxygen.", file=sys.stderr)
        return 2
    if not (ROOT / "doc" / "Doxyfile").is_file():
        print(f"doc/Doxyfile is not in {ROOT} (the source package from PyPI holds no doc/): "
              f"{args.output} is unchanged.", file=sys.stderr)
        return 1
    with tempfile.TemporaryDirectory(prefix="tttrlib-docstrings-") as work:
        work = pathlib.Path(work)
        # the Doxyfile of the documentation, XML only, written beside nothing in the source tree
        config = (ROOT / "doc" / "Doxyfile").read_text(encoding="utf-8")
        config += (f"\nGENERATE_HTML = NO\nGENERATE_XML = YES\nXML_OUTPUT = {(work / 'xml').as_posix()}\n"
                   "QUIET = YES\nWARNINGS = NO\n")
        done = subprocess.run([args.doxygen, "-"], input=config, text=True, cwd=ROOT / "doc",
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        index = work / "xml" / "index.xml"
        if done.returncode or not index.is_file():
            print(done.stdout[-2000:], file=sys.stderr)
            print(f"doxygen failed (exit {done.returncode}): {args.output} is unchanged.", file=sys.stderr)
            return 1
        made = work / "documentation.i"
        done = subprocess.run([sys.executable, str(ROOT / "tools" / "doxy2swig.py"), "--quiet", str(index), str(made)],
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if done.returncode or not made.is_file():
            print(done.stdout[-2000:], file=sys.stderr)
            print(f"doxy2swig failed (exit {done.returncode}): {args.output} is unchanged.", file=sys.stderr)
            return 1
        text = made.read_text(encoding="utf-8")
    entries = clean(text)
    if len(entries) < 100:
        print(f"only {len(entries)} docstrings came out: {args.output} is unchanged.", file=sys.stderr)
        return 1
    args.output.write_text(HEAD + "".join(entries), encoding="utf-8", newline="\n")
    print(f"wrote {args.output}: {len(entries)} docstrings")
    return 0


# an entry ends with ";  at the end of a line: on a line of its own, or behind the C++ name
# when the header has no comment. A quote inside the text is written \" and does not end it.
_ENTRY = re.compile(r'^%feature\("docstring"\) (?P<name>[^\n"]+?) "\n(?P<body>.*?)(?<!\\)";\n', re.S | re.M)
#: a class, a member, a template instance: what SWIG can attach a docstring to
_NAME = re.compile(r"[A-Za-z_~][\w:~<>, *&]*")


def clean(text):
    """The entries that say something, each as SWIG reads it.

    Left out: entries without text, and names that only Doxygen has (a nameless struct is
    ``X::[struct].bits`` or ``X::@0`` there, by version), which SWIG reads as an error.
    Blanks at line ends go, so a diff shows the changed text only.
    """
    entries = []
    for match in _ENTRY.finditer(text):
        name = match["name"]
        # doxy2swig puts the C++ name in front and the header behind: neither is for help()
        lines = [line.rstrip() for line in match["body"].split("\n")
                 if line.strip() != name and not line.startswith("C++ includes: ")]
        if not _NAME.fullmatch(name) or not any(lines):
            continue
        entries.append(f'%feature("docstring") {name} "\n' + "\n".join(lines).strip("\n") + '\n";\n\n')
    return entries


if __name__ == "__main__":
    raise SystemExit(main())
