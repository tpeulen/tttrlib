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

A value that a page states is compared: an expression on a line of its own, or a ``print`` of one
expression, followed by a comment that is a Python literal, optionally with ``: explanation``
after it::

    tttrlib.default_links("fit23")        # [0, -1, -1, -1]
    record["micro_time_resolution_ps"]    # 3.2959
    joint.n_variables                     # 4: three lifetimes, one rho

A number must agree to the digits that are written. Other comments say what a line is for and
are not compared.

Markdown pages (``README.md``) are run the same way: the blocks are the fenced ``python``
blocks, the hidden ones are HTML comments, ``<!-- snippet-setup`` ... ``-->`` and
``<!-- snippet-skip: reason -->``.

    TTTRLIB_DATA=/path/to/tttr-data python tools/run_doc_snippets.py [page.rst|page.md ...]

Without arguments: every page of doc/ and the README.md of the repository.
"""
from __future__ import annotations

import ast
import builtins
import contextlib
import io
import math
import os
import pathlib
import re
import shutil
import sys
import tempfile
import textwrap
import tokenize
import traceback
import warnings

DOC = pathlib.Path(__file__).resolve().parent.parent / "doc"
DIRECTIVE = re.compile(r"^(\s*)\.\. (?:(?:code-block|code)::\s*(?:python|ipython3?)|(snippet-setup)|(snippet-skip.*))\s*$")


MD_FENCE = re.compile(r"^(\s*)```+\s*(python|py|ipython3?)\s*$", re.IGNORECASE)


def markdown_blocks(text):
    """The same for a Markdown page: fenced ``python`` blocks and HTML comments."""
    lines = text.split("\n")
    i, skip = 0, False
    while i < len(lines):
        stripped = lines[i].strip()
        if stripped.startswith("<!-- snippet-skip"):
            skip, i = True, i + 1
            continue
        setup = stripped == "<!-- snippet-setup"
        fence = MD_FENCE.match(lines[i])
        if not (setup or fence):
            i += 1
            continue
        j, body = i + 1, []
        while j < len(lines) and not (lines[j].strip() == "-->" if setup else lines[j].strip().startswith("```")):
            body.append(lines[j])
            j += 1
        yield i + 2, textwrap.dedent("\n".join(body)), "setup" if setup else ("skip" if skip else "")
        skip = skip and setup
        i = j + 1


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


def _literal(text):
    """The value of a literal, or of sums and products of numbers such as ``2 * 32``."""
    try:
        return ast.literal_eval(text)
    except (ValueError, SyntaxError, MemoryError):
        pass
    tree = ast.parse(text, mode="eval")  # SyntaxError: not a value
    allowed = (ast.Expression, ast.BinOp, ast.UnaryOp, ast.Constant, ast.Add, ast.Sub, ast.Mult,
               ast.Div, ast.Pow, ast.USub, ast.UAdd)
    if not all(isinstance(n, allowed) for n in ast.walk(tree)) or not all(
            isinstance(n.value, (int, float)) for n in ast.walk(tree) if isinstance(n, ast.Constant)):
        raise ValueError(text)
    return eval(compile(tree, "<stated>", "eval"), {"__builtins__": {}})


def stated_value(source, node):
    """``(found, value)``: the value that the comment after a bare expression or a ``print`` states."""
    if not isinstance(node, ast.Expr):
        return False, None
    call = node.value
    if (isinstance(call, ast.Call) and isinstance(call.func, ast.Name) and call.func.id == "print"
            and (len(call.args) != 1 or call.keywords)):
        return False, None
    lines = source.split("\n")[node.lineno - 1:node.end_lineno]
    comment = ""
    try:
        for token in tokenize.generate_tokens(io.StringIO("\n".join(lines) + "\n").readline):
            if token.type == tokenize.COMMENT and token.start[0] == len(lines):
                comment = token.string.lstrip("#").strip()
    except (tokenize.TokenError, IndentationError):
        return False, None
    for text in (comment, comment.split(": ")[0]) if comment else ():
        try:
            return True, _literal(text)
        except (ValueError, SyntaxError, MemoryError, TypeError, ZeroDivisionError):
            continue
    return False, None


def _digits(number):
    """Half a unit of the last digit that ``repr`` writes."""
    text = repr(number).lower()
    mantissa, _, exponent = text.partition("e")
    decimals = len(mantissa.partition(".")[2]) if "." in mantissa else 0
    return 0.5 * 10.0 ** (int(exponent or 0) - decimals)


def agrees(value, stated):
    """Whether a result is what the page says: numbers to the digits written, the rest equal."""
    if hasattr(value, "tolist"):
        value = value.tolist()
    if isinstance(stated, bool) or isinstance(stated, str) or stated is None:
        return type(value) is type(stated) and value == stated
    if isinstance(stated, int):
        return isinstance(value, (int, float)) and not isinstance(value, bool) and value == stated
    if isinstance(stated, float):
        return isinstance(value, (int, float)) and (
            math.isclose(value, stated, rel_tol=0, abs_tol=_digits(stated) * (1 + 1e-9)))
    if isinstance(stated, (list, tuple)):
        try:
            value = list(value)
        except TypeError:
            return False
        return len(value) == len(stated) and all(agrees(v, w) for v, w in zip(value, stated))
    if isinstance(stated, dict):
        try:
            return set(value) == set(stated) and all(agrees(value[k], stated[k]) for k in stated)
        except TypeError:
            return False
    return value == stated


def _expression(node):
    """The expression whose value a statement shows: itself, or the one argument of ``print``."""
    call = node.value
    if (isinstance(call, ast.Call) and isinstance(call.func, ast.Name) and call.func.id == "print"
            and len(call.args) == 1 and not call.keywords):
        return call.args[0]
    return call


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
    read = markdown_blocks if path.suffix.lower() == ".md" else blocks
    for line, code, kind in read(path.read_text(encoding="utf-8")):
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
            states, stated = (False, None) if want else stated_value(code, node)
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    if states:
                        value = eval(compile(ast.Expression(_expression(node)), str(path), "eval"), space)
                    else:
                        exec(compile(unit, str(path), "exec"), space)
            except Exception as e:  # noqa: BLE001 - the report is the point
                if want is None or not isinstance(e, want):
                    trace = traceback.format_exc() if os.environ.get("SNIPPET_TRACEBACK") else ""
                    failures.append(f"{where}: {type(e).__name__}: {str(e)[:200]}\n{trace}".rstrip())
            else:
                if want is not None:
                    failures.append(f"{where}: {want.__name__} expected, nothing raised")
                elif states and not agrees(value, stated):
                    failures.append(f"{where}: the page says {stated!r}, the result is {str(value)[:200]}")
    return n, failures


def main(argv):
    warnings.simplefilter("ignore")
    os.environ.setdefault("MPLBACKEND", "Agg")
    data = pathlib.Path(os.environ.get("TTTRLIB_DATA", "tttr-data")).resolve()
    pages = [pathlib.Path(a).resolve() for a in argv] or sorted(
        p for g in ("*.rst", "formats/*.rst", "modules/*.rst", "whats_new/*.rst") for p in DOC.glob(g)
    ) + [DOC.parent / "README.md"]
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
