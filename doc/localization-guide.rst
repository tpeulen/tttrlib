.. _localization_guide:

Image Localization
==================

Image localization fits compact bright objects in two-dimensional images. In
tttrlib the public Python entry point is ``ImageLocalizer``. It wraps the
low-level ``localization`` Gaussian fitter and returns a ``GaussianFitResult``
with fitted parameters, the ROI offset, and an optional fitted model image.

Use this workflow when you already have a small 2D image or a cropped
``CLSMImage`` intensity plane and need the center position of an isolated bead,
spot, or emitter.

Basic Workflow
--------------

1. Convert the source image to a 2D ``numpy.ndarray``.
2. Crop a region of interest around one isolated point source.
3. Fit with ``ImageLocalizer.fit`` and request ``return_model=True`` when you
   want to inspect residuals.
4. Use ``GaussianFitResult.to_global`` to convert the fitted ROI-local center
   back to image coordinates.

The gallery example uses a synthetic placeholder image so it can run without
external data. Replace the ``image`` array with a real camera, CLSM, or other
microscopy image when applying the workflow:

* :doc:`auto_examples/microscopy_localization/plot_image_localization`

What is fitted
--------------

The model is one Gaussian on a constant background. For the pixel in column :math:`x`
and row :math:`y` (whole numbers from 0) it is

.. math::

   M(x, y) = b + A \exp\left[ -\frac{(x - x_0)^2}{2\sigma^2}
                              -\frac{(y - y_0)^2}{2\sigma^2\varepsilon^2} \right] .

:math:`(x_0, y_0)` is the centre (pixels), :math:`A` the amplitude (counts in the pixel
at the centre, above the background), :math:`\sigma` the width along :math:`x`
(pixels), :math:`\sigma\varepsilon` the width along :math:`y`, and :math:`b` the
background (counts per pixel). The ellipticity :math:`\varepsilon` is 1 unless the
localizer is made with ``allow_elliptical=True``. ``fit_background=False`` keeps
:math:`b` at its start value.

The fit minimises, over the :math:`n` pixels with the counts :math:`C_i`,

.. math::

   W = \frac{1}{n} \sum_{i=1}^{n} \left[ M_i - C_i \ln M_i \right] .

Up to a constant this is the negative logarithm of the Poisson likelihood. The result
is therefore the maximum-likelihood estimate for photon counts, not a least-squares
fit. This is the fit of a Gaussian plus a constant that Mortensen et al.
:cite:`mortensen2010optimized` recommend, and the likelihood of Smith et al.
:cite:`smith2010fast`. Give the fit photon counts: an offset or a gain of a camera
changes the result.

Two things differ from Smith et al. The Gaussian is taken at the centre of each pixel
and is not integrated over the pixel. For a spot with a true width
:math:`\sigma_\mathrm{PSF}` the fit then returns a :math:`\sigma^2` that is larger than
:math:`\sigma_\mathrm{PSF}^2` by about 1/12 pixel², and the centre without a shift.
And :math:`\sigma` is fitted, where Smith et al. keep it fixed.

The minimiser is L-BFGS :cite:`liu1989limited` with the exact gradient. :math:`x_0`
stays between 0 and the number of columns, :math:`y_0` between 0 and the number of
rows. :math:`\sigma`, :math:`\varepsilon` and :math:`b` stay positive, and :math:`A` is
free. The minimiser stops after 1000 iterations at the latest.

Without a ``guess`` the fit starts at the brightest pixel, with :math:`A` = maximum
minus minimum of the image, :math:`\sigma` = a sixth of the shorter side of the image
(at least 1 pixel) and :math:`b` = the minimum. ``guess`` replaces any of these:
``{"center": (x, y), "amplitude": ..., "sigma": ..., "background": ...,
"ellipticity": ...}``.

.. code-block:: python

   import numpy as np
   import tttrlib

   rng = np.random.default_rng(1)
   y, x = np.mgrid[0:15, 0:15]
   expected = 2.0 + 60.0 * np.exp(-((x - 7.3) ** 2 + (y - 6.6) ** 2) / (2 * 1.4 ** 2))
   image = rng.poisson(expected).astype(float)

   result = tttrlib.ImageLocalizer().fit(image, return_model=True)
   x0, y0 = result.center                      # column, row
   model = result.background + result.amplitude * np.exp(
       -((x - x0) ** 2 + (y - y0) ** 2) / (2 * result.sigma ** 2))
   bool(np.allclose(model, result.model))      # True
   photons = 2 * np.pi * result.amplitude * result.sigma ** 2 * result.ellipticity

What the result holds
~~~~~~~~~~~~~~~~~~~~~

``center`` is :math:`(x_0, y_0)` in the fitted region and ``to_global()`` the same in
the whole image. ``amplitude``, ``sigma``, ``ellipticity`` and ``background`` are
:math:`A`, :math:`\sigma`, :math:`\varepsilon` and :math:`b`. The spot has
:math:`N = 2\pi A \sigma^2 \varepsilon` photons.

``status`` is 1 and ``success`` is ``True`` after every fit. How the minimiser stopped
is in ``parameters[12]``: 1, 2 and 4 mean that the change of :math:`W`, the step or the
gradient fell below its limit; 5 means that 1000 iterations were not enough; 0 means
that :math:`W` was not finite at the start.

``chi2`` is :math:`\frac{1}{n} \sum_{C_i > 0} [C_i \ln(C_i / M_i) + C_i - M_i]`. It is
not the Poisson deviance (the :math:`2I^*` of Laurence and Chromy
:cite:`laurence2010efficient`). Compute that from the model:

.. code-block:: python

   seen = image > 0
   deviance = 2 * ((result.model - image).sum()
                   + (image[seen] * np.log(image[seen] / result.model[seen])).sum()) / image.size

It is near 1 per pixel when the model describes the image.

``ImageLocalizer(model=1)`` and ``model=2`` fit two and three Gaussians with their own
centres and amplitudes and one :math:`\sigma`, :math:`\varepsilon` and :math:`b`. Their
parameters are ``parameters[6:9]`` and ``parameters[9:12]``, each as (x, y, amplitude).
These fits need all 18 start values in ``initial``. The image from
``return_model=True`` holds the first Gaussian only.

Precision
~~~~~~~~~

The fit returns no uncertainty. For this model and Poisson counts no unbiased estimate
of a parameter :math:`\theta_a` has a smaller variance than the Cramér-Rao bound

.. math::

   \mathrm{Var}(\theta_a) \ge \left( I^{-1} \right)_{aa}, \qquad
   I_{ab} = \sum_{i=1}^{n} \frac{1}{M_i}
            \frac{\partial M_i}{\partial \theta_a} \frac{\partial M_i}{\partial \theta_b} ,

which is also what Smith et al. report with each fit. For the centre of a round spot,
equation 5 of Mortensen et al. gives the bound in closed form. With the pixel as the
unit of length it reads

.. math::

   \mathrm{Var}(x_0) = \frac{\sigma^2}{N}
       \left[ 1 + \int_0^1 \frac{\ln t}{1 + (A / b)\, t} \, dt \right]^{-1} ,
   \qquad N = 2\pi A \sigma^2 .

:math:`\sigma` is the fitted width, which already contains the pixel size. Without
background the bound is :math:`\sigma^2 / N`. The fit reaches the bound to within
2 %. The table has the standard deviation of the fitted centre (pixels, :math:`x_0`
and :math:`y_0` together) of 2000 simulated spots of 15 x 15 pixels, for two seeds of
the random numbers:

.. list-table::
   :header-rows: 1
   :widths: 12 12 12 14 28 22

   * - :math:`A`
     - :math:`\sigma`
     - :math:`b`
     - :math:`N`
     - Measured
     - Bound
   * - 60
     - 1.4
     - 2
     - 739
     - 0.0596, 0.0590
     - 0.0593
   * - 20
     - 1.4
     - 2
     - 246
     - 0.1194, 0.1183
     - 0.1171
   * - 200
     - 1.0
     - 0.5
     - 1257
     - 0.0290, 0.0285
     - 0.0289

The older equation of Thompson et al. :cite:`thompson2002precise` is for least-squares
fits. Mortensen et al. show that it gives errors that are too small.

Practical Checks
----------------

Before using fitted positions downstream:

* inspect the ROI, model, and residual image;
* keep one point source per ROI;
* start with a reasonable ``sigma`` and ``background`` guess when the image is
  noisy;
* verify the reported center is inside the ROI and matches the visible spot.

API Surface
-----------

``ImageLocalizer``
   Context-managed helper for fitting a 2D Gaussian model to NumPy arrays or
   compatible image objects.

``GaussianFitResult``
   Result container exposing ``center``, ``to_global()``, ``sigma``,
   ``amplitude``, ``background``, and the optional fitted ``model`` image.
