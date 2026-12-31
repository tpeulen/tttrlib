#!/usr/bin/env python3
"""Stops a documentation build when the installed tttrlib was not built from this checkout.

pip records where a package came from in ``direct_url.json``. A package from PyPI has no such
file, one from another folder names that folder.
"""
from __future__ import annotations

import importlib.metadata
import json
import sys
from pathlib import Path
from urllib.parse import unquote, urlparse
from urllib.request import url2pathname

ROOT = Path(__file__).resolve().parent.parent


def source_of(name: str = "tttrlib") -> Path | None:
    """The folder *name* was installed from, None for a package of an index."""
    text = importlib.metadata.distribution(name).read_text("direct_url.json")
    if not text:
        return None
    url = urlparse(json.loads(text)["url"])
    return Path(url2pathname(unquote(url.path))).resolve() if url.scheme == "file" else None


def main() -> int:
    source = source_of()
    if source != ROOT:
        print(f"tttrlib was installed from {source or 'a package index'}, not from {ROOT}")
        return 1
    import tttrlib

    print(f"tttrlib {tttrlib.__version__} from {ROOT}, installed in {tttrlib.__file__}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
