.. _examples:

Example Gallery
===============

Short programs with their pictures and output. Each page has a link to download the program.
The pictures are made with the tttrlib version of this documentation.

The example data are at `peulen.xyz/downloads/tttr-data <https://www.peulen.xyz/downloads/tttr-data/>`__.
To run the examples on your computer, download the source code and the data (about 1.5 GB):

.. code-block:: bash

   git clone https://github.com/Fluorescence-Tools/tttrlib.git
   cd tttrlib
   pip install pooch
   python test/download_test_data.py
   python examples/beginner/plot_01_reading_files.py

If the data are in another folder, set the environment variable ``TTTRLIB_DATA`` to it.
