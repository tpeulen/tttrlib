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
     - x86-64 and ARM64 from ``bioconda``
   * - macOS
     - Intel and Apple Silicon, macOS 26 or newer
     - Intel and Apple Silicon from ``bioconda``
   * - Windows
     - x86-64
     - x86-64 from ``tpeulen``

32-bit systems are not supported. Older macOS versions: use conda.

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

Check the installation
----------------------

.. code-block:: python

   import tttrlib

   print(tttrlib.__version__)
   print(tttrlib.TTTR.get_supported_container_names())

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

   pip install "swig>=4.1"

SWIG from the Linux distribution is often too old; the one from PyPI is current.
Then:

.. code-block:: bash

   git clone --recursive https://github.com/fluorescence-tools/tttrlib.git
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

``Unknown engine`` or SWIG errors during the build
   ``swig -version`` reports less than 4.1. Install the PyPI package and make sure
   that ``which swig`` finds that one.

HDF5 not found during the build
   Set ``HDF5_ROOT`` to the folder that contains ``include`` and ``lib``.

Other questions: :doc:`troubleshooting` and the
`issue tracker <https://github.com/fluorescence-tools/tttrlib/issues>`__.
