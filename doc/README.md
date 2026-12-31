# Documentation for tttrlib

The sources of https://tpeulen.github.io/tttrlib/. Start with `index.rst`.

## Layout

| path | what it is |
|---|---|
| `*.rst` | the manual: `install`, `getting-started`, `workflows` (question to guide), the guides listed in `user_guide.rst`, `languages` with one page per package, and `about.rst` with help and project pages |
| `formats/` | one page per file format tttrlib reads or writes, including `pto.rst` (the container) and `pto-mfdb.rst` (the profile) |
| `modules/` | theory pages and notebooks |
| `reference/` | **generated** API reference, one page per topic (`tools/build_api_reference.py`, run by `conf.py`) |
| `includes/`, `sphinxext/`, `static_root/`, `logos/`, `img/` | templates, extensions, CSS and figures the build uses |
| `whats_new/` | release notes: what changed and how to migrate |
| `auto_examples/` | **generated** by sphinx-gallery from `examples/`; not edited by hand |
| `xml/`, `_build/`, `_doxygen_build/` | **generated** (Doxygen XML, the built site); not in version control |

## Build

```bash
pip install .                                       # tttrlib must be importable
(cd doc && mkdir -p _build/api && doxygen)          # C++ descriptions for the reference
make -C doc html
```

The gallery scripts are shown but not run, so they have no pictures. To run them, set
`TTTRLIB_DOCS_EXECUTE_EXAMPLES=1`, `TTTRLIB_DATA=/path/to/tttr-data` and, to run three at
a time, `TTTRLIB_DOCS_JOBS=3`. The CI does this for the web page.

## Check

```bash
TTTRLIB_DATA=/path/to/tttr-data python tools/run_doc_snippets.py [doc/page.rst ...]
python tools/check_docs_pages.py doc/_build/html
(cd doc && python ../tools/check_docs_coverage.py api-coverage.yml . _build/html)
python tools/check_api_docstrings.py
```

`run_doc_snippets.py` runs the Python blocks of a page in order, in a temporary folder.
A hidden block at the top of a page provides its files:

```rst
.. snippet-setup

   example_data("pq/ptu/pq_ptu_hh_t3.ptu", "measurement.ptu")
```

`.. snippet-skip` before a block leaves it out. A statement with a comment such as
`# ValueError` must raise that error. A value written behind an expression or a `print`,
such as `len(data)  # 3506476` or `print(curve.mean())  # 1.27`, is compared with the
result; a number is compared to the digits that are written.

Without arguments the runner takes every page of `doc/`, `doc/modules/` and `README.md`.
In a Markdown file the fenced `python` blocks run; the setup is an HTML comment that
starts with `<!-- snippet-setup`, and `<!-- snippet-skip -->` before a block leaves it out.

`check_api_docstrings.py` imports the built module and looks at the docstring of every
public class, function and method. A name without a description must be on the list
`api-docstrings-baseline.txt`, and a name on the list must be without one: the list only
shrinks. The descriptions are the comments of the C++ headers;
`python tools/update_docstrings.py` (needs Doxygen) writes them into `ext/documentation.i`.
