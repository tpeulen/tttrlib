#!/usr/bin/env python
# SPDX-License-Identifier: BSD-3-Clause
"""Write the Python API reference (doc/reference/) from the built module and the C++ comments.

The names come from the module itself, so the reference lists what ``import tttrlib`` really
offers. The descriptions of the C++ classes and functions come from the Doxygen XML (doc/xml,
made by running ``doxygen`` in doc/): a SWIG proxy's own docstring says only which class it
wraps. Without the XML the pages are still written, with the docstrings alone.

doc/conf.py calls :func:`write_reference` when a documentation build starts. By hand::

    cd doc && doxygen && cd .. && python tools/build_api_reference.py
"""
from __future__ import annotations

import inspect
import pathlib
import re
import sys
import textwrap
import xml.etree.ElementTree as ET

ROOT = pathlib.Path(__file__).resolve().parent.parent

#: page -> (title, one sentence, module directories below modules/)
PAGES = {
    "core": ("Photon streams, headers, selections, setups",
             "The ``TTTR`` container, its header, masks and ranges, the detector setup reader, "
             "data stores, histograms and the registry.", ["core"]),
    "io": ("Files and tables",
           "Readers, writers, the PTO container, CSV, HDF5, MAT and TIFF.", ["io"]),
    "tables": ("Data stores and PTO containers",
               "Columns, stores, paths, links and the container file, from the vendored ptolib.",
               ["thirdparty/ptolib"]),
    "burst": ("Burst search and burst statistics",
              "Burst searches, filters, features, variance, 2CDE, recurrence, BurstML, PhotonMLE "
              "and the fused burst pipeline.", ["spectroscopy/burst", "spectroscopy/burstpipeline"]),
    "fret": ("Accurate FRET and corrections",
             "Correction factors, calibration, uncertainties, cross-talk and background.",
             ["spectroscopy/corrections"]),
    "decay": ("Fluorescence decays",
              "Decay models, priors, convolution, phasors, pattern fits and linearization.",
              ["spectroscopy/decay"]),
    "fcs": ("Correlation and fluctuations",
            "FCS, 2D fluorescence decay correlation, filtered FCS, PCH and FIDA.",
            ["spectroscopy/fcs", "spectroscopy/fluctuation"]),
    "hmm": ("Hidden Markov models and kinetics",
            "The photon-by-photon HMM, state decoding, posterior sampling and rate matrices.",
            ["spectroscopy/hmm", "spectroscopy/kinetics"]),
    "pda": ("Photon distribution analysis", "PDA histograms and burst-wise likelihoods.",
            ["spectroscopy/pda"]),
    "imaging": ("Images", "CLSM reconstruction, super-resolution and localization.", ["imaging"]),
    "streaming": ("Live analysis", "Consumers that take photons while they are measured.",
                  ["streaming"]),
    "simulation": ("Simulation", "The photon simulator and its samplers.", ["simulation"]),
    "math": ("Numerical kernels",
             "Clustering, embedding, image filters, deconvolution, HMM lattices and statistics.",
             ["math", "util", "plugin"]),
}
OTHER = "other"

#: Python-only helpers: the file that defines them -> page
PY_FILES = {
    "ChannelSetup.py": "core", "registry_access.py": "core", "pipeline_support.py": "core",
    "hist_support.py": "core", "TTTR.py": "core",
    "PtoMfdb.py": "tables", "Pto.i": "tables", "StoreFile.i": "tables", "datastore_support.py": "tables",
    "Hdf5Table.i": "io", "Table.i": "io",
    "CsvReader.i": "io", "CsvWriter.i": "io", "Tiff.i": "io", "BhSet.i": "io",
    "RecordStream.i": "io", "tttrlib.i": "core",
    "DecayFitPython.py": "decay", "FitNExpWrapper.py": "decay",
    "FfcsFilter.py": "fcs", "Embedding.py": "math", "NdImage.i": "math", "ImageOps.i": "math",
    "Watershed.i": "math", "Cluster.i": "math", "ImageLocalizer.py": "imaging",
    "TwoCDE.i": "burst", "BurstPipeline.i": "burst",
}
#: Functions that exist only in an interface file: the file -> page
INLINE_FILES = {
    "AccurateFret.i": "fret", "BlindIRF.i": "decay", "BurstSearchMaxTree.i": "burst", "CLSM.i": "imaging",
    "CLSMSuperRes.i": "imaging", "Cluster.i": "math", "DecayFit.i": "decay", "HMM.i": "hmm",
    "Histogram.i": "core", "Ptolib.i": "tables",
}
#: Constants: a pattern of the name -> page. Names without a pattern are internal.
CONSTANTS = {
    r"^(AXIS_|AxisKind_|HistStorage_|PIPELINE_)": "core",
    r"^(RECORD_|MAT_|MI_|TiffDType_|Csv|TableFormat_|Hdf5WriteMode_)": "io",
    r"^(PtoType_|kPto|LinkStatus_|ColumnType_|PTO_MFDB_|kStore|ExprScalarType_)": "tables",
    r"^(BURST_|SignificanceMode_|TrialsModel_)": "burst",
    r"^AFRET_": "fret",
    r"^PatternFitMode_": "decay",
    r"^HMM_": "hmm",
    r"^PDA_": "pda",
    r"^(CLSM_|SuperResMethod_|MARKER_POSITION_)": "imaging",
    r"^Sim(RecordFormat|Rng)": "simulation",
}
#: One line for names whose source has no comment that says what they are
DESCRIPTIONS = {
    "algorithms_json": "The registry entries of one capability as JSON; ``tttrlib.registry()`` gives them parsed.",
    "bincount1D": "Counts of every value of an integer array, into an array the caller gives.",
    "BitMask": "One bit per row: which rows of a column hold a value.",
    "blind_irf_estimate_array": "Response function of every channel estimated from the decays alone; "
                                "one column per channel, same shape out.",
    "BurstFeatureExtractor": "Size, duration, rate and photons per channel of the bursts of a ``BurstFilter``.",
    "compress_on_read_enabled": "True when macro times are compressed while a file is read (the default).",
    "configure_openmp": "Sets the number of threads from the environment; returns the number in use.",
    "CsvOptions": "How a CSV file is read: delimiter, quotes, header, precision, threads.",
    "CsvWriteOptions": "How a CSV file is written: delimiter, quoting, number format, columns.",
    "decay_fit23_model_curve": "The model of ``fit23`` for ``[tau, gamma, r0, rho]``, parallel then perpendicular.",
    "detect_features": "Which vector instructions the processor has; use ``get_avx_enabled()``.",
    "dfa_convolve": "Periodic decay of a rate spectrum convolved with a response, which may be shifted by a "
                    "fraction of a bin.",
    "dfa_convolved_decay": "``dfa_convolve`` with the method chosen by the library.",
    "dfa_periodic_decay": "Decay of a rate spectrum under periodic excitation, rates per bin.",
    "dfa_vv_vh_convolved": "``dfa_vv_vh_decay`` convolved with the response function.",
    "dfa_vv_vh_decay": "Parallel and perpendicular decay for spectra of donor, FRET and rotation rates.",
    "dirichlet_variates": "Dirichlet random numbers of the sampler of the hidden Markov model.",
    "gamma_variates": "Gamma random numbers of the sampler of the hidden Markov model.",
    "FretDimensionOutliers": "Bursts outside the physical range or the robust limits, per dimension.",
    "FretPopulationSplit": "Bursts sorted into donor only, acceptor only and FRET populations.",
    "GaussDataType": "Image, model and size, as the Gaussian fit of ``ImageLocalizer`` uses them.",
    "get_avx_compiled": "True when this build contains code for AVX.",
    "get_avx_enabled": "True when AVX is used on this computer.",
    "get_fma_enabled": "True when FMA is used on this computer.",
    "get_neon_compiled": "True when this build contains code for NEON.",
    "get_neon_enabled": "True when NEON is used on this computer.",
    "get_openmp_enabled": "True when this build uses several threads.",
    "get_openmp_num_threads": "Number of threads.",
    "HdbscanResult": "Labels, membership probabilities and persistence of ``hdbscan``.",
    "histogram1D_range_double": "``histogram1D_double`` with equal bins from ``lo`` to ``hi``.",
    "histogram2D_double": "Two-dimensional histogram of double values with given bin edges.",
    "histogram2D_int": "Two-dimensional histogram of integers with given bin edges.",
    "histogram2D_range_double": "Two-dimensional histogram with equal bins between two limits.",
    "init_auto_compress_on_read": "Reads the setting for compressed macro times when the library is loaded.",
    "is_false_value": "True for texts that switch a setting off, such as ``0`` or ``false``.",
    "is_feature_enabled_by_env": "Value of a setting given as an environment variable.",
    "localization": "Gaussian fit of a spot; use ``ImageLocalizer``.",
    "make_bin_edges_double": "Bin edges with equal steps, linear or logarithmic.",
    "max_tree_1d": "Component tree of a signal, one row ``[level, lo, hi, parent]`` per node.",
    "OptsCluster": "Settings of the spot search: background, shape, number of peaks.",
    "ResultsCluster": "Position, width, background and counts of a fitted spot.",
    "PtoFileBase": "C++ base of ``PtoFile``.",
    "safe_getenv": "Reads an environment variable.",
    "SimDecay": "Micro-time distribution of a simulated species: lifetimes, pattern, response.",
    "SimVectorGrid": "Field of vectors on a grid, such as the flow velocity in a simulation.",
    "tttr_index_out_of_range": "Raises the error for a photon index beyond the end.",
    "vector_CLSMFrame": "C++ list of frames.",
    "vector_CLSMLine": "C++ list of lines.",
    "vector_CLSMPixel": "C++ list of pixels.",
}


IMAGE_KERNELS = {
    "laplace8": "Second derivative with eight neighbours",
    "resize_area": "Resize by averaging over the area of a pixel",
    "resize_bicubic": "Resize with cubic interpolation",
    "resize_bilinear": "Resize with linear interpolation",
    "value_histogram": "Counts of the values between two limits, with an optional mask",
}


def description(name, module):
    """The entry of DESCRIPTIONS, or of the function a typed variant belongs to."""
    m = re.match(r"(.+)_(f64|u16)$", name)
    if m and hasattr(module, m.group(1)):
        kind = {"f64": "double precision", "u16": "16-bit integers"}[m.group(2)]
        return f"``{m.group(1)}`` for images in {kind}."
    if m and m.group(1) in IMAGE_KERNELS:
        return f"{IMAGE_KERNELS[m.group(1)]}, image in " + (
            "double precision." if m.group(2) == "f64" else "16-bit integers.")
    return DESCRIPTIONS.get(name, "")


#: C++ container templates and SWIG helpers: usable, but nothing to read about
HELPER = re.compile(r"^(Vector|Map|Pair|Set|Shared|std_)|(Vector|Map|Pair|List)$|^SwigPy|^(cdata|memmove)$")


def _text(node):
    """The text of a Doxygen XML node as reStructuredText (paragraphs joined by blank lines)."""
    if node is None:
        return ""

    def esc(s):
        return re.sub(r"([\\*`|_])", r"\\\1", s or "")

    def inline(n):
        out = esc(n.text)
        for c in n:
            if c.tag == "computeroutput":
                code = "".join(c.itertext()).strip().replace("`", "'")
                out += f" ``{code}`` " if code else ""
            elif c.tag == "ref":
                out += f"``{''.join(c.itertext())}``"
            elif c.tag == "formula":
                out += " :math:`" + "".join(c.itertext()).strip("$ ") + "` "
            elif c.tag in ("parameterlist", "simplesect", "itemizedlist", "orderedlist",
                           "programlisting", "table", "verbatim"):
                pass
            elif c.tag in ("ndash", "mdash"):
                out += " -- "
            else:
                out += inline(c)
            out += esc(c.tail)
        return out

    paras = []
    for p in (node.iter("para") if node.tag != "para" else [node]):
        t = re.sub(r"\s+", " ", inline(p)).strip()
        t = re.sub(r" ([.,;)]|:(?!math:`))", r"\1", t).replace("( ``", "(``").replace("( :math:", "(:math:")
        # inline markup needs a separator on both sides
        parts = re.split(r"(:math:`[^`]+`|``[^`]+``)", t)
        for i in range(1, len(parts), 2):
            before, after = parts[i - 1], parts[i + 1]
            if re.search(r"[A-Za-z0-9]$", before) or (i > 1 and not before):
                parts[i] = "\\ " + parts[i]
            if re.match(r"[A-Za-z0-9(]", after):
                parts[i] += "\\ "
        t = "".join(parts)
        if t:
            paras.append(t)
            break
    return paras[0] if paras else ""


def _describe(node):
    return _text(node.find("briefdescription")) or _text(node.find("detaileddescription"))


def _module_of(path):
    if "thirdparty/ptolib/" in (path or ""):
        return "thirdparty/ptolib"
    m = re.search(r"modules/(.+?)/(?:include|src)/", path or "")
    return m.group(1) if m else ""


def _page_of(module):
    for page, (_t, _s, dirs) in PAGES.items():
        if any(module == d or module.startswith(d + "/") for d in dirs):
            return page
    return OTHER


def read_doxygen(xml_dir):
    """``(classes, functions)``: name -> description, module, html page, members."""
    classes, functions = {}, {}
    if not (xml_dir / "index.xml").is_file():
        return classes, functions
    for f in sorted(xml_dir.glob("*.xml")):
        if f.name in ("index.xml", "Doxyfile.xml"):
            continue
        for cd in ET.parse(f).getroot().iter("compounddef"):
            kind = cd.get("kind")
            loc = cd.find("location")
            module = _module_of(loc.get("file") if loc is not None else "")
            if kind in ("class", "struct"):
                name = cd.findtext("compoundname", "").split("::")[-1]
                members = {}
                for md in cd.iter("memberdef"):
                    if md.get("prot") == "public":
                        text = _describe(md)
                        key = md.findtext("name", "")
                        if key not in members or (text and not members[key]):
                            members[key] = text
                # the first paragraph of the details says more than a repeated name
                entry = {"text": _describe(cd), "module": module, "html": cd.get("id") + ".html",
                         "members": members}
                if name not in classes or (entry["text"] and not classes[name]["text"]):
                    classes[name] = entry
            elif kind in ("namespace", "file"):
                for md in cd.iter("memberdef"):
                    if md.get("kind") != "function":
                        continue
                    loc = md.find("location")
                    text, key = _describe(md), md.findtext("name", "")
                    if key not in functions or (text and not functions[key]["text"]):
                        functions[key] = {
                            "text": text, "module": _module_of(loc.get("file") if loc is not None else ""),
                            "html": cd.get("id") + ".html"}
    return classes, functions


def python_sources():
    """name -> page, for functions and classes written in Python."""
    out = {}
    for f in list((ROOT / "ext/python").glob("*.py")) + list((ROOT / "ext/python").glob("*.i")):
        page = PY_FILES.get(f.name)
        if page is None and f.name.startswith("AccurateFret"):
            page = "fret"
        if page is None:
            continue
        for name in re.findall(r"^[ ]{0,4}(?:def|class) ([A-Za-z]\w*)", f.read_text(encoding="utf-8"), re.M):
            out.setdefault(name, page)
    return out


def inline_page(name, _texts={}):
    """The page of a function that only an interface file defines."""
    if re.search(r"_(f64|u16)$", name):
        return "math"
    if not _texts:
        _texts.update({f: (ROOT / "ext/python" / f).read_text(encoding="utf-8")
                       for f in INLINE_FILES if (ROOT / "ext/python" / f).is_file()})
    return next((INLINE_FILES[f] for f, t in _texts.items() if re.search(rf"\b{re.escape(name)}\b", t)), OTHER)


def _first_paragraph(doc):
    """The first descriptive paragraph of a docstring; "" for SWIG's generated text."""
    doc = inspect.cleandoc(doc or "")
    if not doc or doc.startswith("Proxy of C++"):
        return ""
    for para in re.split(r"\n\s*\n", doc):
        p = para.strip()
        if re.match(r"^\w+\(.*\)?(\s*->.*)?$", p.split("\n")[0]) or p.startswith(
                ("Parameters\n", "Returns\n", "Overload")):
            continue
        p = re.sub(r"\s+", " ", p)
        p = re.sub(r":(?:func|class|meth|mod|attr|data):`~?([^`<]+)`", r"``\1``", p)
        # keep ``literal`` as it is, escape the rest
        parts = re.split(r"(``.+?``)", p)
        return "".join(s if s.startswith("``") else re.sub(r"([\\*|`])|(?<=\w)(_)(?=\W|$)", r"\\\g<0>", s)
                       for s in parts)
    return ""


def _signature(obj, name):
    doc = inspect.cleandoc(getattr(obj, "__doc__", "") or "")
    m = re.match(rf"{re.escape(name)}\((.*?)\)(?:\s*->\s*(.+))?$", doc.split("\n")[0]) if doc else None
    if m:
        return f"{name}({m.group(1)})"
    try:
        return f"{name}{inspect.signature(obj)}"
    except (TypeError, ValueError):
        return f"{name}(...)"


def _short(text, width=78):
    return textwrap.shorten(text, width, placeholder=" ...")


def _table(rows, widths):
    out = [".. list-table::", f"   :widths: {widths}", ""]
    for a, b in rows:
        out += [f"   * - {a}", f"     - {b}" if b else "     -"]
    return out + [""]


def _class_block(name, cls, cxx):
    info = cxx.get(name, {})
    text = info.get("text") or _first_paragraph(cls.__doc__)
    out = [f".. _api-{name}:", "", name, "~" * len(name), ""]
    if text:
        out += [text, ""]
    rows = []
    members = dict(info.get("members", {}))
    for key in sorted(vars(cls)):
        if key.startswith("_") or key in ("this", "thisown"):
            continue
        value = inspect.getattr_static(cls, key)
        plain = value.__func__ if isinstance(value, (staticmethod, classmethod)) else value
        doc = _first_paragraph(getattr(plain, "__doc__", "")) if not isinstance(plain, property) else \
            _first_paragraph(getattr(plain.fget, "__doc__", "") if plain.fget else "")
        if doc.strip() in (key, ""):
            doc = ""
        rows.append((f"``{key}``" + ("" if isinstance(plain, property) else "\\ ()"),
                     doc or members.get(key, "")))
    if rows:
        out += _table(rows, "30 70")
    if info.get("html"):
        out += [f"`C++ page of {name} <../api/{info['html']}>`__", ""]
    return out


def write_reference(out_dir=None, xml_dir=None, module=None):
    """Write the reference pages; returns the number of names and of names without a description."""
    out_dir = pathlib.Path(out_dir or ROOT / "doc" / "reference")
    xml_dir = pathlib.Path(xml_dir or ROOT / "doc" / "xml")
    if module is None:
        try:
            import tttrlib as module
        except ImportError:
            out_dir.mkdir(parents=True, exist_ok=True)
            (out_dir / "index.rst").write_text(
                ".. _api_reference:\n\nPython API reference\n====================\n\n"
                "Not in this build: the reference is made from the installed ``tttrlib`` module.\n")
            return 0, []
    classes, functions = read_doxygen(xml_dir)
    py = python_sources()
    pages = {p: {"classes": [], "functions": [], "helpers": [], "constants": []} for p in list(PAGES) + [OTHER]}
    missing = []
    n = 0
    for name in sorted(vars(module), key=str.lower):
        obj = vars(module)[name]
        origin = getattr(obj, "__module__", None)
        if name.startswith("_") or inspect.ismodule(obj):
            continue
        if origin is not None and not str(origin).startswith(module.__name__):
            continue
        if inspect.isclass(obj):
            page = py.get(name) or _page_of(classes.get(name, {}).get("module", ""))
            page = inline_page(name) if page == OTHER else page
            if HELPER.search(name) and not classes.get(name, {}).get("text"):
                pages[page if page != OTHER else "core"]["helpers"].append(name)
                continue
            pages[page]["classes"].append(name)
            described = classes.get(name, {}).get("text") or _first_paragraph(obj.__doc__)
            if not described and description(name, module):
                described = classes.setdefault(name, {"text": "", "module": "", "html": "", "members": {}})["text"] = (
                    description(name, module))
        elif inspect.isroutine(obj):
            if name.endswith("_swigregister"):
                continue
            page = py.get(name) or _page_of(functions.get(name, {}).get("module", ""))
            page = inline_page(name) if page == OTHER else page
            pages[page]["functions"].append(name)
            described = _first_paragraph(obj.__doc__) or functions.get(name, {}).get("text")
            if not described and description(name, module):
                described = functions.setdefault(name, {})["text"] = description(name, module)
        else:
            page = next((p for pattern, p in CONSTANTS.items() if re.search(pattern, name)), None)
            if page:
                pages[page]["constants"].append(name)
            continue
        n += 1
        if not described:
            missing.append(name)
    out_dir.mkdir(parents=True, exist_ok=True)
    for old in out_dir.glob("*.rst"):  # a page of an earlier run may have no names any more
        if old.stem not in pages and old.stem != "index" or not any(pages.get(old.stem, {"": 1}).values()):
            old.unlink()
    texts = {}
    toc = []
    for page, content in pages.items():
        if not any(content.values()):
            continue
        title, sentence, _dirs = PAGES.get(page, ("Other names", "Names without a module of their own.", []))
        toc.append(page)
        body = [f".. _api_reference_{page}:", "", title, "=" * len(title), "", sentence, ""]
        if content["functions"]:
            body += ["Functions", "---------", ""]
            for name in content["functions"]:
                obj = getattr(module, name)
                text = _first_paragraph(obj.__doc__) or functions.get(name, {}).get("text", "")
                sig = _signature(obj, name).replace("\\", "\\\\")
                body += [f".. _api-{name}:", "", f"``{sig}``", *textwrap.indent(text or "", "   ").split("\n"), ""]
        if content["classes"]:
            body += ["Classes", "-------", ""]
            body += _table([(f":ref:`{c} <api-{c}>`", _short(classes.get(c, {}).get("text")
                             or _first_paragraph(getattr(module, c).__doc__)) if "``" not in
                             _short(classes.get(c, {}).get("text") or "") else
                             (classes.get(c, {}).get("text") or "")) for c in content["classes"]], "30 70")
            for name in content["classes"]:
                body += _class_block(name, getattr(module, name), classes)
        if content["constants"]:
            body += ["Constants", "---------", "",
                     ", ".join(f"``{c}``" for c in sorted(content["constants"])) + ".", ""]
        if content["helpers"]:
            body += ["Containers of the binding", "-------------------------", "",
                     "Typed C++ vectors, maps and pairs that some calls take or return: "
                     + ", ".join(f"``{h}``" for h in content["helpers"]) + ".", ""]
        texts[f"{page}.rst"] = "\n".join(body) + "\n"
    index = [".. _api_reference:", "", "Python API reference", "====================", "",
             f"Every class and function of ``tttrlib`` {getattr(module, '__version__', '')}, made from the",
             "installed module when the documentation is built. Descriptions come from the C++",
             "headers; the `C++ reference <../api/index.html>`__ has the full comments, equations and",
             "parameters. The R, Java and JavaScript bindings carry the same names (:doc:`../languages`).",
             "", "Parameter units, ranges and defaults of the algorithms are data, not prose: read them",
             "with ``tttrlib.registry()`` and ``tttrlib.describe(name)`` (:doc:`../pipelines`).", "",
             ".. toctree::", "   :maxdepth: 1", ""] + [f"   {p}" for p in toc] + [""]
    texts["index.rst"] = "\n".join(index)
    for fname, text in texts.items():
        path = out_dir / fname
        if not path.is_file() or path.read_text(encoding="utf-8") != text:
            path.write_text(text, encoding="utf-8")
    return n, missing


if __name__ == "__main__":
    total, without = write_reference(*sys.argv[1:3])
    print(f"{total} names, {len(without)} without a description: {', '.join(without)}")
