#!/usr/bin/env python
# SPDX-License-Identifier: BSD-3-Clause
"""Check that the public Python API says what it does: ``help(tttrlib.X)`` for every class, function and method.

SWIG writes a signature and the C++ types of the arguments into every docstring. That is not a
description, so it is taken off first; what is left must say something. The descriptions come from
the comments of the C++ headers (``ext/documentation.i``, made by ``tools/update_docstrings.py``),
from ``%feature("docstring")`` lines in ``ext/python/*.i`` and from the Python helpers themselves.

    python tools/check_api_docstrings.py                 # numbers, and the check against the list
    python tools/check_api_docstrings.py --list          # every name without a description
    python tools/check_api_docstrings.py --write         # write the list anew

``doc/api-docstrings-baseline.txt`` lists the names that have no description yet. The check fails
when a name without a description is not on the list, and when a name on the list has one: the
list may only shrink. Beside it the tool counts, without failing, the callables whose description
names none of their arguments and those that return a value and do not say which.
"""
from __future__ import annotations

import argparse
import inspect
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parent.parent
BASELINE = ROOT / "doc" / "api-docstrings-baseline.txt"

#: C++ container templates and SWIG helpers: usable, nothing to describe
HELPER = re.compile(r"^(Vector|Map|Pair|Set|Shared|std_|vector_)|(Vector|Map|Pair|List)$|^SwigPy|^(cdata|memmove)$")
#: methods that every SWIG proxy or container has
PLUMBING = {"this", "thisown", "acquire", "disown", "own", "next", "previous", "advance", "incr", "decr",
            "equal", "distance", "copy", "value", "iterator", "swap", "append", "pop", "clear", "empty",
            "size", "begin", "end", "rbegin", "rend", "front", "back", "assign", "resize", "insert", "erase",
            "reserve", "capacity", "push_back", "pop_back", "get_allocator", "has_key", "keys", "values",
            "items", "key_iterator", "value_iterator", "count", "find", "lower_bound", "upper_bound", "asdict"}

_SIGNATURE = re.compile(r"^\s*(?:new_|delete_)?[\w.]+\((.*)\)(\s*->\s*(.+))?\s*$")
_TYPED = re.compile(r"^\s*\w+: \S.*$")            # "minlength: int", SWIG's list of C++ types
_MEMBER = re.compile(r"^\s*~?\w+(::~?\w+)+\s*$")  # "TTTR::get_microtime_histogram", from doxy2swig
_BOILERPLATE = re.compile(r"Proxy of C\+\+ \S+ class\.|C\+\+ includes: \S+")


def split_docstring(doc):
    """``(description, argument names, returns a value)`` of a docstring.

    SWIG puts one block per overload in front of the description: the call, ``Parameters``,
    a line of dashes and one ``name: C++ type`` line per argument. Everything from the first
    line that is none of these is the description.
    """
    names, returns, kept = [], False, []
    in_types = False
    for line in (doc or "").split("\n"):
        if kept:
            kept.append(line.strip())
            continue
        stripped = line.strip()
        m = _SIGNATURE.match(line)
        if m:
            for part in re.split(r",\s*(?![^()<>]*[)>])", m.group(1)):
                name = part.split("=")[0].strip().lstrip("*")
                if name and name != "self" and re.fullmatch(r"\w+", name):
                    names.append(name)
            if m.group(3) and m.group(3).strip() not in ("void", "None"):
                returns = True
            in_types = False
            continue
        if not stripped or _MEMBER.match(line):
            continue
        if stripped == "Parameters" or re.fullmatch(r"-{3,}", stripped):
            in_types = True
            continue
        if in_types and _TYPED.match(line):
            continue
        kept.append(stripped)
    text = _BOILERPLATE.sub("", " ".join(kept)).strip()
    # a description that is only the heading of an empty list says nothing
    text = re.sub(r"^(Parameters|Returns|Members)?\s*-*\s*$", "", text)
    return text, list(dict.fromkeys(names)), returns


def _own_arguments(obj):
    """The argument names of a function written in Python."""
    try:
        parameters = inspect.signature(obj).parameters.values()
    except (TypeError, ValueError):
        return []
    return [p.name for p in parameters
            if p.name not in ("self", "cls") and p.kind not in (p.VAR_POSITIONAL, p.VAR_KEYWORD)]


def public_api(module):
    """``(kind, name, docstring, object)`` of every public class, function and method of the module."""
    for name in sorted(vars(module), key=str.lower):
        obj = vars(module)[name]
        if name.startswith("_") or inspect.ismodule(obj) or name.endswith("_swigregister"):
            continue
        origin = getattr(obj, "__module__", None)
        if origin is not None and not str(origin).startswith(module.__name__):
            continue
        if inspect.isclass(obj):
            if HELPER.search(name):
                continue
            yield "class", name, vars(obj).get("__doc__"), obj
            for key in sorted(vars(obj)):
                if key.startswith("_") or key in PLUMBING:
                    continue
                value = inspect.getattr_static(obj, key)
                plain = value.__func__ if isinstance(value, (staticmethod, classmethod)) else value
                if isinstance(plain, property) or not callable(plain):
                    continue
                yield "method", f"{name}.{key}", getattr(plain, "__doc__", ""), plain
        elif inspect.isroutine(obj):
            yield "function", name, obj.__doc__, obj


def survey(module):
    """Per kind the names without a description, without arguments described, without the return value."""
    result = {"total": {}, "undescribed": [], "arguments": [], "returns": []}
    for kind, name, doc, obj in public_api(module):
        result["total"][kind] = result["total"].get(kind, 0) + 1
        text, arguments, returns = split_docstring(doc)
        arguments = arguments or (_own_arguments(obj) if kind != "class" else [])
        if not text:
            result["undescribed"].append(name)
            continue
        if kind == "class":
            continue
        lowered = text.lower()
        if arguments and not any(re.search(rf"\b{re.escape(a.lower())}\b", lowered) for a in arguments):
            result["arguments"].append(name)
        if returns and not re.search(r"\breturn|\bgives?\b|\byields?\b|:rtype|\btrue (when|if)\b|\bwhether\b", lowered):
            result["returns"].append(name)
    return result


def read_baseline(path):
    if not path.is_file():
        return set()
    return {line.strip() for line in path.read_text(encoding="utf-8").splitlines()
            if line.strip() and not line.startswith("#")}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--baseline", type=pathlib.Path, default=BASELINE)
    parser.add_argument("--write", action="store_true", help="write the list of names without a description")
    parser.add_argument("--list", action="store_true", help="print every name of the three groups")
    args = parser.parse_args(argv)

    import tttrlib

    result = survey(tttrlib)
    undescribed = set(result["undescribed"])
    total = sum(result["total"].values())
    print(f"tttrlib {getattr(tttrlib, '__version__', '?')}: {total} public names "
          f"({', '.join(f'{n} {k}s' if k != 'class' else f'{n} classes' for k, n in sorted(result['total'].items()))})")
    print(f"  without a description:            {len(undescribed)}")
    print(f"  description names no argument:    {len(result['arguments'])}")
    print(f"  returns a value, not said which:  {len(result['returns'])}")
    if args.list:
        for title, key in (("without a description", "undescribed"), ("names no argument", "arguments"),
                           ("return value not said", "returns")):
            print(f"\n{title}:")
            for name in result[key]:
                print(f"  {name}")
    if args.write:
        lines = ["# Public names of the Python API without a description (tools/check_api_docstrings.py).",
                 "# The list may only shrink: describe the name in its C++ header, run",
                 "# tools/update_docstrings.py, build, and take the name out here.", ""]
        args.baseline.write_text("\n".join(lines + sorted(undescribed, key=str.lower)) + "\n", encoding="utf-8")
        print(f"wrote {args.baseline}")
        return 0
    known = read_baseline(args.baseline)
    new = sorted(undescribed - known, key=str.lower)
    stale = sorted(known - undescribed, key=str.lower)
    for name in new:
        print(f"NEW   {name}: no description, and not on the list")
    for name in stale:
        print(f"STALE {name}: has a description now (or is gone): take it off the list")
    if new or stale:
        print(f"{len(new)} new, {len(stale)} stale: {args.baseline.name} must be exact")
        return 1
    print("the list is exact")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
