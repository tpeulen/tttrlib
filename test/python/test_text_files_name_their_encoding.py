"""Every text file the package reads or writes names its encoding.

Without one Python takes the encoding of the system: UTF-8 on macOS and Linux, a code page on
Windows. There a file with "Å", "τ" or "χ²" could not be written, and one written elsewhere was
read as "Ã…". The output of another program is read as UTF-8, or at least with
``errors="replace"``, so that one letter in another code page does not end the reading.
"""

from __future__ import annotations

import ast
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]
SOURCE = ROOT / "ext" / "python"
#: Calls named ``open`` that open something else than a text file
OTHER = {
    "webbrowser",
    "Image",
    "PILImage",
    "tarfile",
    "wave",
    "os",
    "zipfile",
    "fits",
    "mrcfile",
    "urllib",
}


def _mode(call: ast.Call, position: int) -> str | None:
    """The mode of an ``open`` call; None when it is not a literal."""
    node: ast.expr | None = call.args[position] if len(call.args) > position else None
    for keyword in call.keywords:
        if keyword.arg == "mode":
            node = keyword.value
    if node is None:
        return "r"
    return node.value if isinstance(node, ast.Constant) and isinstance(node.value, str) else None


def unnamed(source: str) -> list[ast.Call]:
    """The calls that leave the encoding to the system."""
    found = []
    for node in ast.walk(ast.parse(source)):
        if not isinstance(node, ast.Call) or any(
            k.arg in ("encoding", None) for k in node.keywords
        ):
            continue
        name = (
            node.func.attr if isinstance(node.func, ast.Attribute) else getattr(node.func, "id", "")
        )
        if name == "read_text":
            bad = not node.args
        elif name == "write_text":
            bad = len(node.args) < 2
        elif name == "open" and isinstance(node.func, ast.Name):
            mode = _mode(node, 1)
            bad = bool(node.args) and len(node.args) < 4 and mode is not None and "b" not in mode
        elif name in ("open", "fdopen"):
            owner = getattr(node.func.value, "id", "")
            mode = _mode(node, 0 if name == "open" else 1)
            if owner in OTHER and name == "open" or mode is None or not set(mode) <= set("rwxabt+"):
                continue
            bad = "b" not in mode and (name == "fdopen" or bool(node.args))
        elif name in ("Popen", "run", "check_output"):
            given = {k.arg for k in node.keywords}
            bad = "text" in given and "errors" not in given
        elif name == "savetxt":  # the numbers are ASCII, a header need not be
            bad = any(k.arg == "header" for k in node.keywords)
        elif name in ("NamedTemporaryFile", "TemporaryFile"):
            mode = _mode(node, 0)
            bad = mode not in ("r", None) and "b" not in mode
        else:
            continue
        if bad:
            found.append(node)
    return found


def test_the_check_sees_what_it_is_for():
    source = (
        "open(p)\nopen(p, 'w')\nopen(p, 'rb')\nopen(p, encoding='utf-8')\np.read_text()\n"
        "p.write_text('x')\np.write_text('x', encoding='utf-8')\np.open('w')\nzipfile.open('a')\n"
        "tempfile.NamedTemporaryFile('w')\ntempfile.NamedTemporaryFile()\n"
        "np.savetxt(p, x, header='τ')\nnp.savetxt(p, x)\n"
        "subprocess.run(c, text=True)\nsubprocess.run(c, text=True, errors='replace')\n"
    )
    assert sorted(call.lineno for call in unnamed(source)) == [1, 2, 5, 6, 8, 10, 12, 14]


def test_every_text_file_names_its_encoding():
    offenders = []
    for path in sorted(SOURCE.rglob("*.py")):
        if {"test", "tests"} & set(path.relative_to(SOURCE).parts) or path.name == "conftest.py":
            continue
        name = path.relative_to(ROOT).as_posix()
        offenders += [f"{name}:{c.lineno}" for c in unnamed(path.read_text(encoding="utf-8"))]
    assert not offenders, f'{len(offenders)} without encoding="utf-8":\n' + "\n".join(offenders)
