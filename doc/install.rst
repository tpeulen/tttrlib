.. _install:

Installation
============

.. list-table::
   :header-rows: 1
   :widths: 16 44 40

   * - Platform
     - pip (Python 3.9 to 3.13)
     - conda / mamba
   * - Linux
     - x86-64, glibc 2.28 or newer (``manylinux_2_28``)
     - x86-64 and ARM64 from ``bioconda`` (Python 3.10 to 3.13)
   * - macOS
     - Intel and Apple Silicon, macOS 26 or newer
     - Intel and Apple Silicon from ``bioconda`` (Python 3.10 to 3.13)
   * - Windows
     - x86-64
     - x86-64 from ``tpeulen`` (Python 3.9 to 3.13)
   * - Browser
     - Pyodide (Python 3.13, WebAssembly)
     - none

32-bit systems are not supported. Older macOS versions and Linux on ARM64: use conda, or
build from source.

The conda channels hold releases only; the last one is 0.26.2. The pre-release
``0.27.0a1`` is on PyPI. Inside a conda environment, install it with pip.

pip
---

.. code-block:: bash

   pip install tttrlib

A pre-release (``0.27.0a1`` is one) is only installed when you ask for it:

.. code-block:: bash

   pip install --pre tttrlib

NumPy is the only dependency. The examples also use Matplotlib and scikit-image:
``pip install "tttrlib[examples]"``.

conda or mamba
--------------

We recommend `Miniforge <https://github.com/conda-forge/miniforge>`__ and an
environment of its own.

.. code-block:: bash

   # Linux and macOS
   mamba create -n tttr -c conda-forge -c bioconda python=3.12 tttrlib

   # Windows
   mamba create -n tttr -c tpeulen -c conda-forge python=3.12 tttrlib

   mamba activate tttr

On Windows the pre-release is also a conda package, under the label ``rc`` of the channel:

.. code-block:: bash

   mamba create -n tttr -c tpeulen/label/rc -c conda-forge python=3.12 tttrlib

In the browser
--------------

A WebAssembly build for `Pyodide <https://pyodide.org>`__ (Python 3.13) is on PyPI, with
the platform tag ``pyemscripten_2025_0_wasm32``:

.. snippet-skip: runs in a browser

.. code-block:: python

   import micropip
   await micropip.install("tttrlib", pre=True)   # pre=True for a pre-release

Pyodide 0.28 does not know this tag. Give its ``micropip.install`` the address of the
wheel with the tag ``pyodide_2025_0_wasm32`` instead; the one of the development branch is
in the release `pyodide-dev
<https://github.com/Fluorescence-Tools/tttrlib/releases/tag/pyodide-dev>`__ on GitHub.

This build has no HDF5 and no threads: Photon-HDF5 files and tables in HDF5 raise an
error, and everything runs on one core.

Check the installation
----------------------

.. code-block:: python

   import tttrlib

   print(tttrlib.__version__)
   print(tttrlib.TTTR.get_supported_container_names())

The program ``tttr``
--------------------

The command line program ``tttr`` comes with the bioconda package of a release, from
0.27.0 on. The pip wheels and the conda package for Windows hold the Python library
only; there, build the program from source with ``-DBUILD_LIBRARY=ON``.

R, Java, ImageJ and JavaScript
------------------------------

* R: :doc:`r-package`
* ImageJ/Fiji and Java: :doc:`imagej-plugin`
* Node.js: :doc:`javascript-package`

From source
-----------

You need Git, a C++17 compiler, CMake 3.13 or newer, SWIG 4.1 or newer and the
HDF5 development files.

.. code-block:: bash

   # Debian, Ubuntu
   sudo apt-get install -y build-essential cmake libhdf5-dev python3-dev

   # macOS
   brew install cmake hdf5

pip installs SWIG and the other build tools by itself. On Windows you need Visual Studio
2022 with the C++ workload and HDF5, for example from vcpkg
(``vcpkg install hdf5:x64-windows``). Then:

.. code-block:: bash

   git clone https://github.com/fluorescence-tools/tttrlib.git
   cd tttrlib
   pip install .

For a debug build use ``pip install . --config-settings=cmake.build-type=Debug``.
The development branch is called ``dev``:

.. code-block:: bash

   pip install git+https://github.com/fluorescence-tools/tttrlib@dev

``BUILDING.md`` in the repository describes the CMake options, the other language
bindings, wheels and conda packages.

If something fails
------------------

``No matching distribution found``
   There is no wheel for your Python version or operating system (see the table),
   or you asked for a pre-release without ``--pre``. Use conda or build from source.

``ImportError`` after an update from source
   An older build is still in the environment: ``pip uninstall tttrlib`` until pip
   finds none, then install again.

``Unknown engine`` or SWIG errors during a build with CMake
   ``swig -version`` reports less than 4.1. SWIG from the Linux distribution is often
   too old: ``pip install "swig>=4.1"`` and make sure that ``which swig`` finds that one.

HDF5 not found during the build
   Set ``HDF5_ROOT`` to the folder that contains ``include`` and ``lib``.

Other questions: :doc:`troubleshooting` and the
`issue tracker <https://github.com/fluorescence-tools/tttrlib/issues>`__.
