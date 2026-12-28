.. _fit_guide:

Fitting fluorescence decays
===========================

tttrlib fits decay histograms by maximum likelihood: photon counts are Poisson
distributed, and the fits use that. Results are therefore right also for decays with few
photons, where least squares gives a wrong lifetime.

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - You have
     - Use
   * - One detector, one or more lifetimes
     - ``FitNExp``, `One detector`_
   * - Parallel and perpendicular detectors
     - ``DecayFit2``, `Two polarisations`_
   * - Bursts of a single-molecule measurement
     - :doc:`burst-pipeline`
   * - An image
     - `Many decays`_
   * - The pure decays, and want their fractions
     - ``decay_pattern_fit`` or ``fit26``

One detector
------------

.. code-block:: python

   import numpy as np
   import tttrlib

   dt, period = 0.05, 12.8                              # ns
   t = (np.arange(256) + 0.5) * dt
   irf = np.exp(-0.5 * ((t - 1.0) / 0.1) ** 2)          # your measured response
   rng = np.random.default_rng(0)

   # simulate 70 % 4 ns and 30 % 1 ns, by amplitude
   lag = (t[:, None] - t[None, :]) % period
   decay = (0.7 * np.exp(-lag / 4.0) + 0.3 * np.exp(-lag / 1.0)) @ irf
   counts = rng.poisson(decay / decay.sum() * 200_000).astype(float)

   fitter = tttrlib.FitNExp(dt=dt, irf=irf, period=period)
   result = fitter(counts, [3.0, 0.5])                  # start values
   result["lifetimes"], result["amplitudes"], result["converged"]

The amplitudes need no start values; they follow from the lifetimes. ``tail_start=60``
fits the decay from channel 60 on and needs no response function.

Two polarisations
-----------------

A decay measured with polarised light contains the lifetime and the rotation of the dye.
Put both detectors into one array: parallel first, then perpendicular. The response
function and the background have the same layout.

* The response of each detector has the area 1. The sensitivity of the detectors is in
  ``g_factor``: parallel divided by perpendicular.
* The background sums to 1 over both detectors.

.. code-block:: python

   n = 256
   irf_2 = np.concatenate([irf, irf])
   background = np.full(2 * n, 1.0 / (2 * n))

   setup = tttrlib.setup_vector("fit23", dt=dt, period=period, g_factor=1.0)
   fit = tttrlib.DecayFit2("fit23", setup, irf_2.tolist())

   problem = tttrlib.DecayFitProblem(2, n, dt)          # detectors, channels, ns
   problem.irf = tttrlib.VectorDouble(irf_2.tolist())
   problem.background = tttrlib.VectorDouble(background.tolist())

   # simulate 2000 photons: tau 2 ns, 5 % background, r0 0.38, rho 1 ns
   curve = np.array(fit.model_curve([2.0, 0.05, 0.38, 1.0], problem))
   data = rng.poisson(curve / curve.sum() * 2000).astype(float)

   problem.data = tttrlib.VectorDouble(data.tolist())
   links = tttrlib.default_links("fit23", free=["rho"])  # tau is free anyway
   constraints = tttrlib.DecayFitConstraints(tttrlib.VectorInt32(links))
   outcome = fit.fit([3.0, 0.05, 0.38, 0.5], constraints, problem)

   names = tttrlib.decay_fit_parameter_names("fit23")
   dict(zip(names, outcome.parameters))
   tttrlib.results_as_dict("fit23", list(outcome.results))

``model_curve`` gives the curve of a model without data. ``problem.model`` holds the
fitted curve after the fit.

Models
~~~~~~

.. list-table::
   :widths: 14 50 36
   :header-rows: 1

   * - Name
     - Describes
     - Parameters
   * - ``fit23``
     - One lifetime with rotation. The standard for bursts.
     - ``tau``, ``gamma``, ``r0``, ``rho``
   * - ``fit24``
     - Two lifetimes, background and a constant offset
     - ``tau1``, ``gamma``, ``tau2``, ``A2``, ``offset``
   * - ``fit25``
     - Which of four given lifetimes fits best
     - ``tau1`` to ``tau4``, ``gamma``, ``r0``
   * - ``fit26``
     - The fractions of two given patterns
     - ``x1``
   * - ``fit_nexp``
     - Any number of lifetimes, as ``FitNExp``
     - lifetimes and amplitudes
   * - ``photonmle``
     - ``fit23`` from single photons, see :doc:`burst-pipeline`
     - ``tau``, ``gamma``, ``r0``, ``rho``

:math:`\gamma` is the background fraction, :math:`\rho` the rotational correlation time.
The library describes its models itself, with units, limits and defaults:

.. code-block:: python

   tttrlib.fit_names()
   tttrlib.decay_fit_parameter_names("fit24")
   tttrlib.decay_fit_result_names("fit24")
   tttrlib.decay_fit_setup_names("fit24")
   tttrlib.registry("fit")["fit24"]["description"]

Always build the setup with ``setup_vector``. It fills in the defaults and puts the
values in the right order.

Only a part of the decay
~~~~~~~~~~~~~~~~~~~~~~~~

Leave out channels with scattered light, a reflection or a second pulse. ``fit_start`` is
the first channel that is compared, ``fit_stop`` one past the last, both counted in each
detector:

.. code-block:: python

   setup = tttrlib.setup_vector("fit23", dt=dt, period=period, fit_start=20, fit_stop=220)
   fit = tttrlib.DecayFit2("fit23", setup, irf_2.tolist())

``problem.fit_start`` and ``problem.fit_stop`` do the same for one decay. Hand over the
whole decay and the whole response: light from before the range still arrives in it.
``gamma`` is then the background fraction inside the range, :math:`2I^*` counts the fitted
channels, and the fitted curve is 0 outside.

The rotational correlation time follows from the difference between the detectors, which
is largest right after the pulse. Fix ``rho`` if the range starts after the rise.
In ``fit_nexp`` a ``fit_start`` above 0 is a tail fit: exponentials from this channel on,
without the response.

Results
~~~~~~~

``twoIstar``
   Goodness of fit (:math:`2I^*`, a Poisson deviance per degree of freedom). It is
   close to 1 for a good fit with many photons.
``converged``, ``iterations``
   Whether the search ended by itself.
``r_scatter``, ``r_experimental``
   Steady-state anisotropy with and without background correction.

Errors of the parameters
~~~~~~~~~~~~~~~~~~~~~~~~

``fit.lnprob(parameters, constraints, problem)`` is the natural logarithm of the
probability of all counts in the fitted channels, plus that of the priors. It is not per
channel, so a sampler can use it as it is. For one free parameter its curvature at the
optimum gives the standard error:

.. code-block:: python

   x, h = np.array(out.parameters), np.array([0.02, 0, 0, 0])
   below, best, above = (fit.lnprob((x + k * h).tolist(), constraints, problem) for k in (-1, 0, 1))
   error_of_tau = 1 / np.sqrt((2 * best - below - above) / h[0] ** 2)

Free, fixed and linked parameters
---------------------------------

One number per parameter:

.. list-table::
   :widths: 14 86

   * - ``0``
     - free
   * - ``-1``
     - fixed at the start value
   * - ``1``, ``2``, ...
     - all parameters with the same number have one common value

.. code-block:: python

   tttrlib.default_links("fit23")                       # [0, -1, -1, -1]
   tttrlib.default_links("fit23", free=["gamma"])       # [0, 0, -1, -1]

Start with the defaults. Background and rotation cannot be determined from a short decay
with a poor response function. The fit then still converges and reports a good
:math:`2I^*`, but the values mean nothing.

If you know a parameter roughly, give it a prior instead of fixing it:

.. code-block:: python

   constraints.set_prior_json(3, '{"kind": "lognormal", "mu": 0.0, "sigma": 0.3}')

Kinds: ``uniform`` (limits), ``normal``, ``truncated_normal``, ``half_normal``,
``lognormal``, ``exponential``, ``gamma``, ``beta`` and ``product``.

Many decays
-----------

.. code-block:: python

   matrix = rng.poisson(curve / curve.sum() * 500, size=(100, 2 * n)).astype(float)

   batch = fit.fit_many(problem, matrix.ravel().tolist(), 100, 2 * n,
                        [3.0, 0.05, 0.38, 1.0], constraints)
   parameters = np.array(batch.parameters).reshape(100, -1)
   lifetimes = parameters[:, 0]

``FitNExp.fit_many`` does it for one detector. For images, ``FitNExp.fit_map`` and
``tttrlib.fit_image`` take a stack of pixel decays and leave out pixels with too few
photons. All of them use several processor cores (:doc:`configuration`).

Fit decays together
~~~~~~~~~~~~~~~~~~~

``fit_many`` treats every decay on its own. ``fit_linked`` fits them at the same time, so
they can share a parameter. Here every decay has its own lifetime, and all have the same
rotational correlation time (group 1):

.. code-block:: python

   rows = 3
   codes = tttrlib.DecayFitConstraints(tttrlib.VectorInt32([0, -1, -1, 1] * rows))
   joint = fit.fit_linked(problem, matrix[:rows].ravel().tolist(), rows, 2 * n,
                          [3.0, 0.05, 0.38, 1.0] * rows, codes)
   joint.n_variables                                    # 4: three lifetimes, one rho

Link what belongs to the instrument, or what is the same property of the molecule in all
measurements. Leave free what differs between the samples.

The response function
---------------------

* Measure it with the same settings and a similar count rate as the sample.
* ``tttrlib.dfa_convolve(rates, weights, irf, n_bins, shift, method)`` convolves a sum
  of exponentials. Method 0 (the default) is a recursion, method 1 uses Fourier
  transforms. Both give the same result, and the recursion is faster. Use method 1 if the
  response is so broad that it wraps around the laser period
  (:doc:`auto_examples/fluorescence_decay/plot_convolution_methods`).
* A changed response needs a new ``DecayFit2``.
* If the micro-time channels are not equally wide, linearize first:
  :doc:`tac-linearization`.

.. code-block:: python

   rates, weights = [dt / 4.0, dt / 1.0], [0.7, 0.3]    # 1 / (lifetime in channels)
   model = np.array(tttrlib.dfa_convolve(rates, weights, irf.tolist(), n, 0.0, 0))

When a fit goes wrong
---------------------

.. list-table::
   :widths: 42 58
   :header-rows: 1

   * - What you see
     - What it usually is
   * - ``irf has N samples, expected 2N``
     - The response is given for one detector. Stack parallel and perpendicular.
   * - The lifetime equals the laser period, or is much longer
     - Too few photons, or a wrong response. Compare the lifetime with the period: the
       fit does not warn you.
   * - :math:`2I^*` is ``NaN`` and nothing moved
     - The background is zero everywhere. Give a small constant one.
   * - :math:`\gamma` goes to 1
     - The background looks like the decay. Fix :math:`\gamma`, or use a measured
       background.
   * - The two lifetimes of ``fit24`` wander
     - The data show one lifetime only.
   * - ``fit25`` always chooses the same lifetime
     - The four lifetimes do not enclose the real one, or :math:`\gamma` is fixed at a
       wrong value.
   * - Everything is nonsense
     - The detectors are in the wrong order. Parallel comes first.

The classes ``Fit23`` to ``Fit26`` of version 0.26 are gone;
:doc:`whats_new/v0.27.0` shows how to replace them.

Examples
--------

* :doc:`auto_examples/fluorescence_decay/plot_decay_fit_interface`
* :doc:`auto_examples/fluorescence_decay/plot_fit23`,
  :doc:`plot_fit24 <auto_examples/fluorescence_decay/plot_fit24>`,
  :doc:`plot_fit25 <auto_examples/fluorescence_decay/plot_fit25>`,
  :doc:`plot_fit26 <auto_examples/fluorescence_decay/plot_fit26>`
* :doc:`auto_examples/flim/plot_mle_lifetime`

Functions: :ref:`api_reference_decay`.
