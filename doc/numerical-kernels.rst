.. _numerical_kernels:

General numerical tools
=======================

tttrlib contains the image, signal and clustering functions its own analyses need. They
are C++ and depend on nothing but NumPy, so you can use them without SciPy,
scikit-image or scikit-learn. Where a function has the name of a function in one of
these packages, it takes the same arguments and gives the same result.

Drop-in modules
---------------

.. list-table::
   :header-rows: 1
   :widths: 30 26 44

   * - Module
     - Replaces
     - Contains
   * - ``tttrlib.ndimage``
     - ``scipy.ndimage``
     - Filters, morphology, labels, distance transform, ``map_coordinates``
   * - ``tttrlib.signal``
     - ``scipy.signal``
     - ``lfilter``, ``savgol_filter``, ``savgol_coeffs``
   * - ``tttrlib.interpolate``
     - ``scipy.interpolate``
     - ``splrep`` with given knots, ``splev``
   * - ``tttrlib.matfile``
     - ``scipy.io``
     - ``loadmat``, ``savemat``, ``whosmat`` (MATLAB level 5)

.. code-block:: python

   import numpy as np
   import tttrlib
   import tttrlib.ndimage as ndi

   rng = np.random.default_rng(0)
   image = rng.poisson(1.0, (64, 64)).astype(float)
   image[10:20, 10:20] += 20
   image[40:55, 30:45] += 20

   smooth = ndi.gaussian_filter(image, 1.0)
   labels, n = ndi.label(smooth > 8)
   n                                             # 2

Clustering and embedding
------------------------

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Function
     - Purpose
   * - ``hdbscan``
     - Clusters of any shape, without giving their number
   * - ``kmeans``
     - A given number of compact clusters
   * - ``gaussian_mixture_1d``, ``gaussian_mixture_nd``
     - Overlapping normal populations; ``best_gaussian_mixture_*`` chooses their number
   * - ``umap``, ``tsne``
     - Two-dimensional maps of many features
   * - ``image_features_to_points``, ``points_to_label_image``
     - From image features to points and back to a label image

.. code-block:: python

   points = np.vstack([rng.normal((0, 0), 0.1, (200, 2)),
                       rng.normal((1, 1), 0.1, (200, 2))])
   result = tttrlib.hdbscan(points, min_cluster_size=20)
   result.labels, result.probabilities           # label -1 is noise

Scale the columns first: the distance is Euclidean, and a count in the thousands
outweighs a lifetime in nanoseconds.

Images
------

.. list-table::
   :header-rows: 1
   :widths: 36 64

   * - Function
     - Purpose
   * - ``estimate_drift``
     - Shift between two frames, with sub-pixel resolution
   * - ``watershed``
     - Separate touching objects, from markers
   * - ``marching_squares``
     - Contour lines
   * - ``richardson_lucy_2d``, ``richardson_lucy_3d``, ``wiener_deconvolve_2d``
     - Deconvolution with a point spread function
   * - ``airy_psf``, ``vectorial_psf``
     - Point spread functions

.. code-block:: python

   moved = np.roll(smooth, (0, 2), axis=(0, 1))
   dx, dy, score = tttrlib.estimate_drift(smooth, moved)      # dx = 2, dy = 0

Histograms and decays
---------------------

``histogram``, ``histogram2d`` and ``histogramdd`` count like NumPy, but faster on many
photons. ``decay_pattern_fit`` splits a decay into known patterns, and
``blind_irf_estimate_array`` estimates a response function from a decay.

Functions: :ref:`api_reference_math`.
