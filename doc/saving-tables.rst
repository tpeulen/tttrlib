.. _saving_tables:

Tables: DataStore, CSV and HDF5
===============================

A ``DataStore`` is a table with named columns, for burst tables, fit results and
anything else with one value per row. Every column keeps its own data type, may have
missing values and units, and a table may contain further tables as groups.

Make and use a table
--------------------

.. code-block:: python

   import numpy as np
   import tttrlib

   store = tttrlib.DataStore("experiment")
   store.add_group("results", {
       "tau": np.array([3.9, 1.2, 4.1, 2.0]),
       "n_photons": np.array([80, 45, 120, 60]),
       "file": np.array(["a.ptu", "a.ptu", "b.ptu", "b.ptu"], dtype=object),
   })

   tau = store["results/tau"]                # a column
   tau[0], tau[-1], tau[1:3]                 # behaves like an array
   np.mean(tau)
   tau.numpy()                               # as a NumPy array
   store["results/file"] == "b.ptu"          # comparisons give a bool array

   store["results/efficiency"] = 1 - tau.numpy() / 4.2      # a new column
   store["meta/instrument"] = np.array(["MicroTime 200"], dtype=object)

   print(store.tree())                       # what is in it
   store.paths()                             # every column, by path

``store / "results" / "tau"`` is the same address as ``store["results/tau"]``, but
nothing is looked up before you use it.

.. warning::

   Two groups are two tables: their rows do not belong together. A histogram takes its
   columns from one group; two groups raise an error.

.. code-block:: python

   store.histogram("results/tau", "results/efficiency", bins=8)
   store.histogram("results/tau", "meta/instrument")         # ValueError

Units and descriptions
----------------------

.. code-block:: python

   tau.set_units("ns")
   tau.set_attribute("model", "one exponential")
   tau.units(), tau.attribute("model")

The native format and HDF5 store them with the column, CSV does not.

Missing values
--------------

A row can be marked as not measured. The column keeps its type: an integer column stays
an integer column, which is not possible with ``NaN``.

.. code-block:: python

   n = store["results/n_photons"]
   n.add_na_range(2, 3, "detector off")      # rows 2 up to, not including, 3
   n.valid(2)                                # False
   n.has_missing()                           # True
   n.mask_numpy()                            # one bool per row

.. note::

   ``n[2]`` still returns the number stored there. Ask ``valid`` or ``mask_numpy``.
   ``has_mask()`` tells how the information is stored, not whether something is missing.

``tttrlib.concat`` puts several tables below each other. Where a table lacks a column, its
rows are marked as missing, with the reason.

Save and load
-------------

.. list-table::
   :header-rows: 1
   :widths: 25 25 25 25

   * -
     - ``.dstore``
     - ``.h5``
     - ``.csv``
   * - Use it for
     - tttrlib only: exact and fast
     - other programs: h5py, pandas, MATLAB
     - spreadsheets
   * - Groups
     - yes
     - yes
     - no, one table
   * - Data types
     - all
     - all; bool becomes ``uint8``
     - guessed again from the text
   * - Missing values, units
     - yes
     - yes
     - empty cells, no units

A photon container (``.pto``) holds tables next to the photons they were computed from,
see :doc:`formats/pto`.

One set of functions works for all of them:

.. code-block:: python

   tttrlib.write_table("run.dstore", store)
   tttrlib.write_table("run.h5", store)
   tttrlib.write_table("run.csv", store.group("results"))

   back = tttrlib.read_table("run.dstore")
   part = tttrlib.read_table("run.h5", group="results", columns=["tau"])

   tttrlib.table_groups("run.dstore")
   tttrlib.table_columns("run.h5", "results")
   tttrlib.table_has("run.h5", "results")

The writer takes the format from the file name, the reader from the content. An object in
a container is addressed by its path: ``read_table("run.pto/bursts", group="results")``.

Large tables
~~~~~~~~~~~~

Columns lie one after the other in the file. Reading one column of twenty reads a
twentieth of the file, and a range of rows only that range:

.. code-block:: python

   tttrlib.load_store("run.dstore", columns=["tau"])
   tttrlib.read_hdf5("run.h5", group="results", first_row=1, n_rows=2)

``columns`` applies to every group: a name that occurs in three groups is read from all
three.

HDF5
----

Every column is one data set, every group an HDF5 group. ``write_hdf5`` replaces one
group and leaves the others alone, so a file can be built step by step:

.. code-block:: python

   tttrlib.write_hdf5("steps.h5", store.group("results"), group="/results")
   tttrlib.write_hdf5("steps.h5", store.group("meta"), group="/meta")
   tttrlib.hdf5_table_groups("steps.h5")          # ['/results', '/meta']
   tttrlib.hdf5_table_remove("steps.h5", "/meta")

* The group is replaced **completely**: columns that the new table does not have are
  gone. Writing ``"/"`` replaces the whole file.
* A file that exists and is not HDF5 is not overwritten, unless you pass
  ``mode=tttrlib.Hdf5WriteMode_Truncate``.
* HDF5 does not give back the space of a replaced group; ``h5repack`` does.
* Compression is off. It is much slower and saves little on measured numbers.

CSV
---

.. code-block:: python

   text = tttrlib.write_csv(None, store.group("results"))     # as a string
   tttrlib.write_csv("run.csv", store.group("results"), delimiter=";", na_rep="NA")
   table = tttrlib.read_csv("run.csv", delimiter=";")

* Numbers are written so that the same number is read back.
* Text that looks like a number comes back as a number. ``text_columns=["id"]`` prevents
  it.
* An empty text and a missing value look the same. ``na_rep="NA"`` makes the difference.

Selected rows
-------------

A table can carry a selection of its rows. ``write_csv`` and ``write_hdf5`` export the
selected rows only (``selected_only=False`` for all); ``.dstore`` keeps all rows and the
selection.

Functions: :ref:`api_reference_tables`.
