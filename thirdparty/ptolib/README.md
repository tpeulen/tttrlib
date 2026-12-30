# ptolib

[![CI](https://github.com/tpeulen/ptolib/actions/workflows/ci.yml/badge.svg)](https://github.com/tpeulen/ptolib/actions/workflows/ci.yml)

**One file for a whole measurement**: raw data, tables, metadata and notes, in a container that is
updated in place. C++14 library, Python reader and writer, and command-line tools. MIT licence,
nothing to download at build time.

- **PTO, Portable Tagged Objects** (`.pto`): binds any payloads into one file. Each has an identity
  that survives rewriting, and typed tags describe the payloads and refer to them. Recomputing a
  table beside an 8 GB stream rewrites the table, not the file. The framing is
  [EBML](https://www.rfc-editor.org/rfc/rfc8794), the one of Matroska, so existing tools can walk it.
- **DataStore** (`.dstore`): a table of typed columns with text, masks, attributes and groups. Reads
  single columns and row windows, compresses per column, and selects rows by expressions
  (`"tau > 2.5 and tau < 4"`) with SIMD.

[Why it exists](docs/motivation.md) · [the PTO format](docs/pto.rst) ·
[the `.dstore` format](docs/dstore.md) · [building, codecs, vendoring](docs/building.md)

## Quick start

```cmake
include(FetchContent)
FetchContent_Declare(ptolib GIT_REPOSITORY https://github.com/tpeulen/ptolib GIT_TAG v0.5.0)
FetchContent_MakeAvailable(ptolib)
target_link_libraries(my_application PRIVATE ptolib::ptolib)
```

`add_subdirectory()` on a copy and `find_package(ptolib CONFIG REQUIRED)` on an installed one work
as well. Build in `Release` mode.

```cpp
#include <ptolib/ptolib.h>

pto::File f;
f.create("run.pto", "a measurement");
std::uint64_t uid = f.add("table", "raw", "notes.txt", bytes, n);

pto::DataStore t("bursts");
t.column(t.add_column("tau", pto::ColumnType::Float64)).set_f64(tau, n_rows);
t.set_n_rows(n_rows);
std::uint64_t tid = pto::pto_add_store(f, "table", "bursts", t);

pto::PtoTag tag;
tag.name = "derived_from"; tag.type = pto::PtoType::UID;
tag.target = tid; tag.u = uid;
f.add_tag(tag);
f.commit();

// later, from any process
pto::File g;
g.open("run.pto");
pto::DataStore back;
pto::pto_read_store(g, g.find("bursts"), back, {"tau"});   // one column: one seek
back.select_expression("tau > 2.5 and tau < 4");           // a bit mask, SIMD
```

A **file link** keeps a payload outside the container -- recorded by relative
path, size and SHA-256 -- so a project referencing many measurements stays
small; `stream`, `extract` and `open_address` read the target as if it were
inside, `verify_links` reports missing or changed targets, `relink` repairs a
moved one, and `pack`/`unpack` switch between linked and embedded
([`docs/pto.rst`](docs/pto.rst), "File links").

An object is also reachable by an **address**, a path that continues into the
container: `run.pto/bursts`, `proj.cs.pto/m000.pto/burstwise/bursts`. The
container is the shortest leading part that is an existing file; the rest names
the object ([`docs/pto.rst`](docs/pto.rst), "Addressing data inside a container").

```cpp
pto::File h;
pto::AddressTarget t;
h.open_address("run.pto/bursts", &t);   // t.uid is the "bursts" store
```

A file written by an append-only writer (one SeekHead, all objects in one
`Attachments`) opens read-only and reads like any other; to edit it,
`compact()` it to a new file first.

## Persistence guarantees

`File::commit()` moves the file from one state to the next. What the state
before consists of stays in place until the new index is written, so a session
that closes without a commit, or is killed, leaves the last committed state.
`File::open()` for reading takes no lock and may be called while another
process writes: it returns one committed state, never parts of two.

Two things are not covered. `update()` writes over the old payload when the new
one fits into its room; interrupted, it leaves parts of both. And the writer
does not wait for the disk, so a loss of power can undo the order of its writes.
Index checksums detect damaged indexes, not damaged payloads.

To replace a whole file safely, write and validate a separate one beside the
destination, close it, then atomically replace the destination. The standalone
`write_store()` works that way.

A damaged or hostile file gives an error, not a crash: lengths are checked before anything is sized by
them, and every CI run reads 80 000 randomly damaged files with the sanitizers. Compressed data can
still be large when decoded; a program that takes files from strangers should limit its memory.

## Python

`python/` is the reference implementation in Python: `ptolib.pto`, one
standard-library-only file that reads containers the C++ library writes (two-index
commits, tags, annotations, cues, the banner, executable bundles, coded
payloads) and writes containers the header opens for editing, with a reader
over byte ranges for HTTP; and `ptolib.dstore`, the table with numpy, version
4 compression included. It is what a project vendors when it wants the format
without a compiled dependency: `scripts/vendor_py.sh <dest>` copies `pto.py`
with its provenance line. `pip install ./python[all]` installs the package with
numpy and the codecs; `python -m pytest python/tests` checks it against the
golden files and against the `pto` tool in `build/`, and `pto dump FILE` is
the JSON both implementations must agree on for any file.

```python
from ptolib import PtoReader, PtoWriter, read_store, write_store
with PtoWriter("run.pto", title="a measurement") as w:
    w.add_coded("meta.json", "table", payload, "zstd", inner_encoding="json")
with PtoReader("run.pto") as r:
    r.read("meta.json")                         # decoded
r = PtoReader.open_stream(fetch, size)          # fetch(offset, n): an HTTP Range
```

## Tools

- `pto` -- `ls | tree | info | tags | cat | extract | verify | pack | add |
  link | relink | locate | embed | unembed | columns | groups | head | bundle | ui`.
  `pto FILE.pto` lists it; `pto verify FILE.pto` checks the framing with this
  reader's own walker and every file link's target. A container argument may be
  an address, `FILE.pto/<member>`.
- `ptoview` -- a terminal viewer over a container's table of contents.
- `pto_ebml_check` (option `PTOLIB_BUILD_EBML_CHECK`, needs libebml 1.x) --
  validates a container with the reference EBML implementation, which is the
  check that does not trust this code.

## Executable containers

`pto bundle run.pto -o run-x.pto` prepends a 12 KiB polyglot stub. On Linux and
macOS the result runs as a shell script that finds `pto` or `ptoview` and
opens itself; opened with the library it is an ordinary container whose EBML
header starts at `File::ebml_offset()`. See
"Executable containers" in [`docs/pto.rst`](docs/pto.rst).

## Performance

The expression engine and the range selectors evaluate a 512-row block at a time
straight into packed bits, in the widest SIMD tier the CPU has: **AVX-512**,
**AVX2** or **AVX** on x86-64 (selected at run time; the core is compiled for the
SSE2 baseline and carries these kernels beside it), **NEON** on aarch64, plain
vectorised loops elsewhere. The kernels are plain C++ loops, written once and
compiled once per tier. `pto::simd_tier()` reports the tier in use,
`pto::set_simd_tier()` forces one; every tier produces the same bits.

The wider tiers need GCC or Clang. MSVC cannot compile a function for another
instruction set than its file, so Windows builds with it run SSE2, or what
`/arch:AVX2` sets for the whole library. macOS stops at AVX2.

10 M rows on one core of an Apple M1 Pro (`build/ptobench` measures yours):

| | time |
|---|---:|
| select `a < 0.5` (float64) | 3.5 ms |
| select `(a-b)/(c-b) > 0.3 and a < 0.9` (float64) | 15 ms |
| the same in float32 | 8 ms |
| read a table of 110 MB | 15 ms |
| read it from zstd, 3.4 times smaller | 114 ms |

## Building and testing

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

Tested on Linux, macOS (arm64, x86-64) and Windows. Options, codec settings and the list of tests are
in [`docs/building.md`](docs/building.md); `doxygen Doxyfile` writes the API reference.

## Versions

A file written by any released version is read by every later one. The formats have version numbers of
their own (the EBML header's `DocTypeVersion`, the `.dstore` header's version word). The C++ API can
still change before 1.0; [`CHANGELOG.md`](CHANGELOG.md) names every change.

## Licence

MIT, copyright (c) 2026 Thomas-Otavio Peulen. The bundled libraries keep their own permissive
licences, see [`NOTICE`](NOTICE).
