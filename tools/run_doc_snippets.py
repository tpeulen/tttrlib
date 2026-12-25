#!/usr/bin/env python
# SPDX-License-Identifier: BSD-3-Clause
"""Run the Python code blocks of the documentation pages, so a page cannot promise what fails.

The blocks of one page run in order in one namespace, statement by statement, inside a new
temporary folder. What a page takes for granted (a file it names, a response function) goes into
a comment block the reader does not see::

    .. snippet-setup
       example_data("pq/ptu/pq_ptu_hh_t3.ptu", "measurement.ptu")

``example_data(source, name)`` *copies* a file of the test data (``TTTRLIB_DATA``) into the
folder: snippets write files, so they never get a path into the data itself.

A statement followed by ``# ValueError`` (any exception name) must raise that exception.
A block after the comment ``.. snippet-skip`` is not run; say why in the comment.

    TTTRLIB_DATA=/path/to/tttr-data python tools/run_doc_snippets.py [page.rst ...]
"""
from __future__ import annotations

import ast
import builtins
import contextlib
import io
import os
import pathlib
import re
import shutil
import sys
import tempfile
import textwrap
import traceback
import warnings

DOC = pathlib.Path(__file__).resolve().parent.parent / "doc"
DIRECTIVE = re.compile(r"^(\s*)\.\. (?:(?:code-block|code)::\s*(?:python|ipython3?)|(snippet-setup)|(snippet-skip.*))\s*$")


def blocks(text):
    """``(line number, code, kind)`` of the blocks of a page; kind is "", "setup" or "skip"."""
    lines = text.split("\n")
    i, skip = 0, False
    while i < len(lines):
        m = DIRECTIVE.match(lines[i])
        if not m:
            i += 1
            continue
        if m.group(3):
            skip, i = True, i + 1
            continue
        indent, j, body = len(m.group(1)), i + 1, []
        while j < len(lines) and (not lines[j].strip()
                                  or len(lines[j]) - len(lines[j].lstrip()) > indent):
            body.append(lines[j])
            j += 1
        first = next((k for k, l in enumerate(body) if l.strip() and not re.match(r"\s*:\w", l)), 0)
        yield i + 2 + first, textwrap.dedent("\n".join(body[first:])), \
            "setup" if m.group(2) else ("skip" if skip else "")
        skip = skip and bool(m.group(2))
        i = j


def expected_error(source, node):
    """The exception class named in a comment on the statement's last line, or None."""
    m = re.search(r"#\s*([A-Z]\w*Error)\b", source.split("\n")[node.end_lineno - 1])
    return getattr(builtins, m.group(1), None) if m else None


def run_page(path, data):
    """Run one page; returns ``(blocks run, [failure lines])``."""
    def example_data(source, name=None):
        target = pathlib.Path(name or pathlib.PurePath(source).name)
        target.parent.mkdir(parents=True, exist_ok=True)
        if (data / source).is_dir():
            shutil.copytree(data / source, target, copy_function=shutil.copyfile)
        else:
            shutil.copyfile(data / source, target)
        return str(target)

    space = {"__name__": "__main__", "example_data": example_data}
    failures, n = [], 0
    for line, code, kind in blocks(path.read_text(encoding="utf-8")):
        if kind == "skip":
            continue
        n += kind == ""
        try:
            tree = ast.parse(code)
        except SyntaxError as e:
            failures.append(f"{path.name}:{line + (e.lineno or 1) - 1}: {e.msg}")
            continue
        for node in tree.body:
            want = expected_error(code, node)
            where = f"{path.name}:{line + node.lineno - 1}"
            unit = ast.Module([node], [])
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    exec(compile(unit, str(path), "exec"), space)
            except Exception as e:  # noqa: BLE001 - the report is the point
                if want is None or not isinstance(e, want):
                    failures.append(f"{where}: {type(e).__name__}: {str(e)[:200]}")
                    if os.environ.get("SNIPPET_TRACEBACK"):
                        failures.append(traceback.format_exc())
            else:
                if want is not None:
                    failures.append(f"{where}: {want.__name__} expected, nothing raised")
    return n, failures


def main(argv):
    warnings.simplefilter("ignore")
    os.environ.setdefault("MPLBACKEND", "Agg")
    data = pathlib.Path(os.environ.get("TTTRLIB_DATA", "tttr-data")).resolve()
    pages = [pathlib.Path(a).resolve() for a in argv] or sorted(
        p for g in ("*.rst", "formats/*.rst", "whats_new/*.rst") for p in DOC.glob(g))
    failed, total = 0, 0
    home = os.getcwd()
    for page in pages:
        with tempfile.TemporaryDirectory(prefix="tttrlib-doc-") as folder:
            os.chdir(folder)
            try:
                n, failures = run_page(page, data)
            finally:
                os.chdir(home)
        total += n
        failed += len(failures)
        if n:
            print(f"{'FAIL' if failures else 'ok  '} {page.name}: {n} blocks", flush=True)
        for f in failures:
            print("     " + f, flush=True)
    print(f"{total} blocks, {failed} failures")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
