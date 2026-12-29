.. _fit_guide:

Fitting fluorescence decays
===========================

tttrlib fits decay histograms by maximum likelihood: photon counts are Poisson
distributed, and the fits use that. Results are therefore right also for decays with few
photons, where least squares gives a wrong lifetime. The formulas are in
`What the fits compute`_.

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - You have
     - Use
   * - One detector, one or more lifetimes
     - ``FitNExp``, `One detector`_
   * - Two detectors behind a polariser, VV and VH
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
The detector VV sees light that is polarised like the laser, the detector VH light that is
polarised at a right angle to it. Put both detectors into one array: VV first, then VH. The
response function and the background have the same layout.

* The response of each detector has the area 1. The sensitivity of the detectors is in
  ``g_factor``: VV divided by VH.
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
   Goodness of fit, :math:`2I^*`: a Poisson deviance per fitted channel
   (`What is minimised`_). It is close to 1 for a good fit with many photons.
``converged``, ``iterations``
   Whether the search ended before its limit of steps, and how often the score was
   computed. The search of the lifetime alone always reports ``True``.
``r_scatter``, ``r_experimental``
   Steady-state anisotropy with and without background correction
   (`Anisotropy from the photon numbers`_).
``selected_index``
   Only ``fit25``: the position of the chosen lifetime, 0 to 3.

``tttrlib.results_as_dict(name, outcome.results)`` gives these values by name.
``outcome.objective`` is :math:`2I^*` again, and ``fit.evaluate(parameters, problem)`` the
score :math:`\Phi` that the search minimises.

Errors of the parameters
~~~~~~~~~~~~~~~~~~~~~~~~

``fit.lnprob(parameters, constraints, problem)`` is the natural logarithm of the
probability of all counts in the fitted channels, plus that of the priors. It is not per
channel, so a sampler can use it as it is. For one free parameter its curvature at the
optimum gives the standard error:

.. code-block:: python

   outcome = fit.fit([3.0, 0.05, 0.38, 0.5], constraints, problem)
   x, h = np.array(outcome.parameters), np.array([0.02, 0, 0, 0])
   below, best, above = (fit.lnprob((x + k * h).tolist(), constraints, problem) for k in (-1, 0, 1))
   error_of_tau = 1 / np.sqrt((2 * best - below - above) / h[0] ** 2)

What the fits compute
---------------------

``fit23`` to ``fit26`` come from the analysis of single-molecule bursts with two
polarisations :cite:`schaffer_identification_1999`
(`doi:10.1021/jp9833597 <https://doi.org/10.1021/jp9833597>`__) by maximum likelihood
:cite:`maus2001experimental` (`doi:10.1021/ac000877g <https://doi.org/10.1021/ac000877g>`__).
The formulas below are those the library computes.

.. list-table::
   :header-rows: 1
   :widths: 18 58 24

   * - Symbol
     - Meaning
     - In the library
   * - :math:`N`
     - Channels of one detector
     - ``n_bins``
   * - :math:`W`
     - Fitted channels of one detector, ``fit_stop - fit_start``; :math:`N` for the whole
       decay
     -
   * - :math:`\Delta t`
     - Width of a channel (ns)
     - ``dt``
   * - :math:`T`
     - Time between two laser pulses (ns)
     - ``period``
   * - :math:`t_i = i\,\Delta t`
     - Time of channel :math:`i` (ns)
     -
   * - :math:`C_i`
     - Photons counted in channel :math:`i` (photons). VV has the channels 0 to
       :math:`N-1`, VH the channels :math:`N` to :math:`2N-1`.
     - ``problem.data``
   * - :math:`L_i`
     - Response function, area 1 in each detector
     - ``problem.irf``
   * - :math:`b_i`
     - Background pattern, sum 1 over both detectors
     - ``problem.background``
   * - :math:`m_i`, :math:`M_i`
     - Model curve with the sum 1, and expected photons (photons)
     - ``model_curve``, ``problem.model``
   * - :math:`S`, :math:`S_{VV}`, :math:`S_{VH}`
     - Photons in the fitted channels: of both detectors, of VV, of VH (photons)
     -
   * - :math:`\tau`, :math:`\rho`
     - Lifetime (ns) and rotational correlation time (ns)
     - ``tau``, ``rho``
   * - :math:`r_0`
     - Anisotropy at the time of the pulse (no unit)
     - ``r0``
   * - :math:`\gamma`
     - Share of the photons that follow the background pattern (no unit)
     - ``gamma``
   * - :math:`g`
     - Sensitivity of VV divided by that of VH (no unit)
     - ``g_factor``
   * - :math:`l_1`, :math:`l_2`
     - Mixing of the two polarisations by the objective (no unit)
       :cite:`koshioka_time-dependent_1995`
       (`doi:10.1366/0003702953963652 <https://doi.org/10.1366/0003702953963652>`__)
     - ``l1``, ``l2``

All sums over channels run over the fitted channels only.

The decay behind the response
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The laser pulses follow each other with the period :math:`T`. A channel therefore holds
light of the last pulse and of all pulses before it. For one lifetime :math:`\tau` and the
response :math:`L` of a detector the library computes

.. math::

   \left( L \otimes e^{-t/\tau} \right)_i
   = I_\tau(t_i) + \frac{e^{-t_i/\tau}}{1 - e^{-T/\tau}}\; I_\tau(T) ,
   \qquad
   I_\tau(t) = \int_0^{t} L(t')\, e^{-(t - t')/\tau}\, \mathrm{d}t' .

The first term is the light of the last pulse, the second what the earlier pulses left.
The integrals are sums over the channels by the trapezoid rule. The response is convolved
over all channels, also with a fit range. A response with light in channel 0 only means
"no response": the model is then the decay itself.

fit23: one lifetime with rotation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The fluorescence decays with :math:`\tau`, the anisotropy with :math:`\rho`. With
:math:`1/\tau_r = 1/\tau + 1/\rho` the two detectors see

.. math::

   D^{VV} &= L^{VV} \otimes \left[ e^{-t/\tau} + (2 - 3 l_1)\, r_0\, e^{-t/\tau_r} \right] \\
   D^{VH} &= \frac{1}{g}\; L^{VH} \otimes \left[ e^{-t/\tau} - (1 - 3 l_2)\, r_0\, e^{-t/\tau_r} \right]

and the model curve, which ``model_curve`` returns, is

.. math::

   m_i = (1 - \gamma)\, \frac{D_i}{\sum_j D_j} + \gamma\, b_i , \qquad M_i = S\, m_i .

:math:`D` is :math:`D^{VV}` followed by :math:`D^{VH}`. The background pattern is taken as
it is given: only with the sum 1 does :math:`m` sum to 1, and is :math:`\gamma` a share of
the photons. The ratio of the two detectors is part of the model, so a wrong
:math:`g` changes the fitted lifetime.

fit24: two lifetimes
~~~~~~~~~~~~~~~~~~~~

There is no rotation. Both detectors see the same decay, each behind its own response:

.. math::

   D = L \otimes \left[ (1 - A_2)\, e^{-t/\tau_1} + A_2\, e^{-t/\tau_2} \right] , \qquad
   m_i = (1 - \gamma)\, \frac{D_i}{\sum_j D_j} + \gamma\, \frac{b_i}{\sum_j b_j} + \frac{c}{W} .

:math:`A_2` is the amplitude of the second lifetime (no unit). :math:`c` is the ``offset``
(no unit): a constant in every fitted channel. This curve sums to :math:`1 + 2c`, so
:math:`2c` is the constant light divided by the sum of decay and background. The expected
photons are scaled in each detector on its own:

.. math::

   M_i = S_{VV}\, \frac{m_i}{\sum_{j \in VV} m_j} \quad (i \in VV), \qquad
   M_i = S_{VH}\, \frac{m_i}{\sum_{j \in VH} m_j} \quad (i \in VH) .

``fit24`` therefore does not use the ratio of the detectors: :math:`g`, :math:`l_1` and
:math:`l_2` change only the reported anisotropy.

fit25: the best of four lifetimes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For each of the four lifetimes ``fit25`` takes the curve of ``fit23`` with this lifetime,
the given :math:`r_0`, and :math:`\rho` from the photon numbers (`Free parameters`_). If
:math:`\gamma` is free it is searched for each lifetime. The lifetime with the smallest
:math:`2I^*` is chosen. ``fit25`` compares the sums VV + 2 VH, also with the objective
``"poisson_mle"`` (`What is minimised`_).

After the fit the first parameter, ``tau1``, holds the chosen lifetime, ``gamma`` its
background fraction, and ``selected_index`` its position. ``fit25`` has no ``model_curve``
for two detectors; ``problem.model`` holds the curve of the chosen lifetime.

fit26: two patterns
~~~~~~~~~~~~~~~~~~~

The model is a mixture of two measured or computed decays :math:`p` and :math:`q` with
the layout of the data:

.. math::

   M_i = S \left[ x_1\, \frac{p_i}{\sum_j p_j} + (1 - x_1)\, \frac{q_i}{\sum_j q_j} \right] .

Pattern 1 is handed over in place of the response (``problem.irf``), pattern 2 in place of
the background (``problem.background``). Nothing is convolved. :math:`x_1` is the share of
the photons that follow pattern 1 (no unit), searched between 0 and 1.

fit23 to fit25 with one detector
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``fit23``, ``fit24`` and ``fit25`` also take a problem with one detector,
``DecayFitProblem(1, n, dt)``. The curve is that of the model without rotation:
:math:`r_0` is set to 0 and returned as 0, :math:`g = 1` and :math:`l_1 = l_2 = 0`. The
constant of ``fit24`` is :math:`2c / W` in every fitted channel, so the curve sums to
:math:`1 + 2c` as with two detectors. The soft-BIFL term is off, and the two anisotropies
are ``nan``. The reported value is the Poisson deviance per fitted channel,

.. math::

   2I^* = \frac{2}{W} \sum_i \left[ M_i - C_i + C_i \ln \frac{C_i}{M_i} \right] ,

A channel without photons adds :math:`2 M_i / W`.

Free parameters
~~~~~~~~~~~~~~~

A parameter with the code ``0`` is free. What ``fit`` and ``fit_many`` do with it depends
on the model:

.. list-table::
   :header-rows: 1
   :widths: 12 44 44

   * - Model
     - Searched
     - Not searched
   * - ``fit23``
     - ``tau``, then ``tau`` and ``gamma`` together
     - ``r0`` keeps its start value. A free ``rho`` follows from the photon numbers.
   * - ``fit24``
     - ``tau1``, ``gamma``, ``tau2``, ``A2``, ``offset``
     -
   * - ``fit25``
     - ``gamma``
     - The four lifetimes and ``r0``. ``rho`` always follows from the photon numbers.
   * - ``fit26``
     - ``x1``
     -

A free :math:`\rho` is not searched. It follows from the lifetime and the steady-state
anisotropy :math:`r` (``r_scatter``, below) by the Perrin equation,

.. math::

   \rho = \frac{\tau}{r_0 / r - 1} ,

and is at least :math:`10^{-4}` ns. The equation has a solution only for
:math:`0 < r < r_0`; otherwise :math:`\rho` is :math:`10^{-4}` ns.

If only the lifetime of ``fit23`` is free, it is searched between 0.001 ns and the period
:math:`T`. In all other searches the lifetime has no upper limit. :math:`\gamma` stays
between 0 and 0.999.

A parameter with a group number is held in ``fit`` and ``fit_many``. ``fit_linked``
searches every parameter that is free or has a group number, also ``r0`` and ``rho`` of
``fit23``.

Anisotropy from the photon numbers
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``r_experimental`` is the steady-state anisotropy of all photons in the fitted channels,
``r_scatter`` that of the photons that are left without the background:

.. math::

   r_\mathrm{experimental} = \frac{S_{VV} - g\, S_{VH}}{(1 - 3 l_2)\, S_{VV} + (2 - 3 l_1)\, g\, S_{VH}} ,
   \qquad
   r_\mathrm{scatter} = \frac{F_{VV} - g\, F_{VH}}{(1 - 3 l_2)\, F_{VV} + (2 - 3 l_1)\, g\, F_{VH}} ,

.. math::

   F_{VV} = \frac{S_{VV} - \gamma\, S\, \beta_{VV}}{1 - \gamma} , \qquad
   \beta_{VV} = \frac{\sum_{i \in VV} b_i}{\max(1, \sum_i b_i)} ,

and the same for VH. :math:`\beta_{VV}` is the share of the background pattern in VV (no
unit). ``fit24`` reports :math:`r_\mathrm{experimental}` under both names.

What is minimised
~~~~~~~~~~~~~~~~~

The photons in a channel are Poisson distributed. ``fit23``, ``fit24`` and ``fit26``
minimise the score

.. math::

   \Phi = -\frac{1}{W} \left[ \sum_i C_i \ln M_i + s \right] ,

which ``evaluate`` returns (``fit26`` divides by :math:`2W`). :math:`s` is the soft-BIFL
term below. With a background pattern of the sum 1 the expected photons :math:`M_i` sum
to :math:`S` for all parameters. The smallest :math:`\Phi` is therefore the largest Poisson
probability of the counts, and also the largest probability of the multinomial
distribution of :cite:`maus2001experimental`.

The reported goodness of fit is

.. math::

   2I^* = \frac{2}{2W} \sum_{i,\; C_i > 0} C_i \ln \frac{C_i}{M_i} .

It is the :math:`2I^*` of :cite:`maus2001experimental` divided by the number of fitted
channels of both detectors, :math:`2W`. The number of free parameters is not subtracted.

``lnprob`` is the logarithm of the probability itself, not divided by the channels, with
the logarithm of the priors :math:`\pi_k` of the parameters :math:`x_k`:

.. math::

   \ln P = \sum_i \left[ C_i \ln M_i - M_i - \ln C_i! \right] + s + \sum_k \ln \pi_k(x_k) .

The setup value ``objective`` selects another statistic:

``"p2s_mle"``, and ``fit25`` also with ``"poisson_mle"``
   The sum :math:`Z_i = C_i^{VV} + 2\, C_i^{VH}` of each channel is compared. It does not
   depend on the rotation for :math:`g = 1` and :math:`l_1 = l_2 = 0`. In the score,
   :math:`\sum_i C_i \ln M_i` is replaced by :math:`\sum_i w_i` over the :math:`W`
   channels,

   .. math::

      w_i = \ln \sum_{k=0}^{\lfloor Z_i / 2 \rfloor}
            \frac{(M_i^{VV})^{Z_i - 2k}\, (M_i^{VH})^{k}}{(Z_i - 2k)!\; k!} ,

   the logarithm of the probability of :math:`Z_i`, without the constant
   :math:`-M_i^{VV} - M_i^{VH}`. Above :math:`Z_i = 500` a normal distribution with the
   mean :math:`M_i^{VV} + 2 M_i^{VH}` and the variance :math:`M_i^{VV} + 4 M_i^{VH}` is
   used. The reported value is :math:`2I^* = \frac{2}{W} \sum_i (w_i^0 - w_i)`, where
   :math:`w_i^0` is :math:`w_i` with the counts in place of the model. ``lnprob`` is
   :math:`\sum_i w_i - \sum_i M_i + s` plus the priors.
``"neyman_lsq"``, ``"gehrels_lsq"``
   Least squares, :math:`\chi^2 = \sum_i (M_i - C_i)^2 / \sigma_i^2` with
   :math:`\sigma_i^2 = \max(1, C_i)` or :math:`\sigma_i = 1 + \sqrt{C_i + 0.75}`. The score
   is :math:`\chi^2 / W`, the reported value :math:`\chi^2 / (2W)`, and ``lnprob`` is
   :math:`-\chi^2 / 2`.

The soft-BIFL term
~~~~~~~~~~~~~~~~~~

With ``soft_bifl_scatter_flag`` (on by default) the number of background photons
:math:`\gamma S` of a decay enters the score:

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Model
     - :math:`s`
   * - ``fit23`` with ``problem.background_count`` :math:`= \mu > 0`
     - :math:`\ln \mathrm{Poisson}(\gamma S \mid \mu) - \ln \mathrm{Poisson}(\mu \mid \mu)`:
       :math:`\mu` background photons are expected in this decay (rate times duration)
   * - ``fit23`` without
     - :math:`B \ln B - \ln \Gamma(B + 1)` with :math:`B = \gamma \max(1, \sum_i b_i)`
   * - ``fit25``
     - :math:`\gamma S \ln B - \ln \Gamma(\gamma S + 1)` with the same :math:`B`
   * - ``fit24``, ``fit26``
     - 0: the flag has no effect

:math:`\mathrm{Poisson}(x \mid \mu) = \mu^x e^{-\mu} / \Gamma(x + 1)`. For a background
pattern with the sum 1, :math:`B = \gamma`. The term of ``fit23`` without a count then
lies between -0.26 and 0 for every :math:`\gamma` and hardly changes a fit. In the last
two forms the library approximates :math:`\ln \Gamma`; at :math:`\gamma = 0.05` the term
of ``fit23`` differs by 0.0003 from the exact value.

Known limits
~~~~~~~~~~~~

* Counts are taken as whole numbers: 2.9 counts as 2.
* A lifetime longer than the period cannot be found when only the lifetime is free: the
  search ends at the period and reports ``converged``.
* With the statistic of the sums VV + 2 VH (``fit25``, ``"p2s_mle"``) the reported
  :math:`2I^*` is too low when a channel has photons in one detector only: every such
  channel lowers it by :math:`2 Z_i / W`. For 3000 photons in 2 x 256 channels it was -0.05
  where the formula above gives 1.30. The value is the same for the four lifetimes of
  ``fit25``, so the choice is not affected.
* ``fit24``: when :math:`\gamma + A_2` is above 0.999, :math:`\gamma` is set to 0.999, also
  when it is held.
* ``fit26``: :math:`x_1` is searched also when its code is ``-1``. ``fit`` scales both
  patterns to the sum 1; ``evaluate``, ``lnprob`` and ``model_curve`` take them as given.
  Hand over patterns with the sum 1.
* Priors: ``fit`` and ``fit_many`` use the limits of a prior, not its shape.
  ``fit_linked`` minimises the sum of the scores :math:`\Phi` of the decays minus
  :math:`2 \sum_k \ln \pi_k`. As :math:`\Phi` is per channel, a prior weighs :math:`2W` times
  more there than in ``lnprob`` (:math:`4W` times in ``fit26``).
* If the time axis is longer than the period and no photon lies after the first period,
  the channels after it are left out. The background pattern is cut there and not scaled.
  Hand over a pattern that is 0 after the first period and sums to 1 within it. With a
  pattern over the whole axis (256 channels, a period of 128 channels, 6000 photons,
  5 % background, 20 simulated decays) a free :math:`\gamma` went to 0 and the lifetime
  came out as 2.16 ns instead of 2.00 ns.
* The convolution is right only for lifetimes much longer than a channel. Shorter
  lifetimes come out too long: see "Known issues" in :doc:`whats_new/v0.27.0`.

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
     - all parameters with the same number have one common value (``fit_linked``)

.. code-block:: python

   tttrlib.default_links("fit23")                       # [0, -1, -1, -1]
   tttrlib.default_links("fit23", free=["gamma"])       # [0, 0, -1, -1]

What a free parameter does depends on the model: `Free parameters`_.

Start with the defaults. Background and rotation cannot be determined from a short decay
with a poor response function. The fit then still converges and reports a good
:math:`2I^*`, but the values mean nothing.

If you know a parameter roughly, give it a prior instead of fixing it:

.. code-block:: python

   constraints.set_prior_json(3, '{"kind": "lognormal", "mu": 0.0, "sigma": 0.3}')

Kinds: ``uniform`` (limits), ``normal``, ``truncated_normal``, ``half_normal``,
``lognormal``, ``exponential``, ``gamma``, ``beta`` and ``product``.

A prior counts in ``lnprob`` and in ``fit_linked``. ``fit`` and ``fit_many`` take only
its limits, as limits of the parameters they search (`Known limits`_).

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
     - The response is given for one detector. Stack VV and VH.
   * - The lifetime equals the laser period, or is much longer
     - Too few photons, or a wrong response. Compare the lifetime with the period: the
       fit does not warn you.
   * - :math:`2I^*` is too high, and a free :math:`\gamma` goes to 0
     - The background is zero everywhere. The model then holds fewer photons than the
       decay. Give a pattern with the sum 1, for example a constant one.
   * - :math:`\gamma` goes to 1
     - The background looks like the decay. Fix :math:`\gamma`, or use a measured
       background.
   * - The two lifetimes of ``fit24`` wander
     - The data show one lifetime only.
   * - ``fit25`` always chooses the same lifetime
     - The four lifetimes do not enclose the real one, or :math:`\gamma` is fixed at a
       wrong value.
   * - Everything is nonsense
     - The detectors are in the wrong order. VV comes first.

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
