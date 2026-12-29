.. _burst_analysis_guide:

Burst search
============

In a dilute solution molecules cross the laser focus one by one. Each crossing is a burst
of photons. The burst search finds them.

.. snippet-setup

   example_data("bh/bh_spc132_sm_dna/m000.spc", "m000.spc")

.. code-block:: python

   import tttrlib

   data = tttrlib.TTTR("m000.spc")
   # at least L photons; m consecutive photons within T seconds
   bursts = data.burst_search(L=30, m=10, T=0.5e-3).reshape(-1, 2)

   first, last = bursts[0]                 # photon indices, both inclusive
   sizes = bursts[:, 1] - bursts[:, 0] + 1
   durations = (data.macro_times[bursts[:, 1]] - data.macro_times[bursts[:, 0]]) \
       * data.header.macro_time_resolution  # seconds

``m / T`` is the count rate a burst must exceed, here 20 kHz. Set it to a few times the
background rate and well below the rate of a molecule in the focus. ``L`` sets the smallest
burst. The exact rule of every search is in :ref:`burst_what_is_computed`.

What to do next:

* a table with photon counts, rates and lifetimes per detector: :doc:`burst-pipeline`
* corrected FRET efficiencies: :doc:`accurate-fret`
* the search while the measurement runs: :doc:`live-analysis`

Search methods
--------------

``TTTR.burst_search(..., mode=...)`` selects the algorithm, and
``TTTR.burst_search_algorithms()`` returns the list of them with each
algorithm's parameter schema (labels, defaults, ranges and units), so a GUI can
build its controls without hard-coding anything. ``TTTR.burst_search_by_name(name,
**parameters)`` runs one by its name; plugins add their own to the same list.

They differ mainly in *what they assume a burst looks like*. The threshold
searches assume one rate scale; the tree and segmentation searches do not, which
is what lets them find dim and bright bursts in the same trace.

.. code-block:: python

   data.burst_search_algorithms().keys()
   dim_and_bright = data.burst_search_by_name("maxtree").reshape(-1, 2)

Try several on your data: :doc:`auto_examples/single_molecule/plot_burst_search_comparison`.

.. list-table::
   :header-rows: 1
   :widths: 16 30 26 28

   * - Mode
     - How it decides
     - Use it when
     - Origin
   * - ``sliding_window``
     - A photon is in a burst when ``m`` consecutive photons span less than
       ``T`` — one global count-rate threshold, one pass, no background model.
     - The default. Fastest, fully predictable, and hard to beat when bursts
       are bright and uniform.
     - The classical confocal burst search: Fries et al. (1998), *J. Phys.
       Chem. A* **102**, 6601, :doi:`10.1021/jp980965t`.
   * - ``cusum_sprt``
     - Locates burst edges by a cumulative-sum change point, then a sequential
       probability ratio test decides background vs. signal with explicit
       ``alpha``/``beta`` error rates.
     - You want edges placed by a test rather than a threshold, and can supply
       (or auto-estimate) a background rate.
     - CUSUM: Page (1954), *Biometrika* **41**, 100. SPRT: Wald (1945), *Ann.
       Math. Statist.* **16**, 117. Photon-by-photon detection of bursts of
       diffusing molecules: Zhang & Yang (2005), *J. Phys. Chem. B* **109**,
       21930, :doi:`10.1021/jp0546047`.
   * - ``kalman``
     - Tracks the binned count rate with a Kalman filter using Poisson
       measurement noise, and flags bins whose innovation is large relative to
       the filter's own uncertainty.
     - The background drifts. It responds to a *change* in rate, so a slow drift
       is tracked and ignored rather than detected.
     - Kalman (1960), *J. Basic Eng.* **82**, 35, :doi:`10.1115/1.3662552`.
   * - ``maxtree``
     - Builds the component tree of the local log rate — every connected
       component at every level — and keeps those that are maximally stable and
       statistically plausible. No level is chosen globally.
     - Dim and bright bursts coexist, or overlapping transits need deblending
       (the tree separates them without a watershed pass).
     - Borrowed from image segmentation. Max-tree: Salembier, Oliveras & Garrido
       (1998), *IEEE Trans. Image Process.* **7**, 555,
       :doi:`10.1109/83.663500`. Stability criterion (MSER): Matas et al.
       (2004), *Image Vis. Comput.* **22**, 761,
       :doi:`10.1016/j.imavis.2004.02.006`. Rolling-ball baseline: Sternberg
       (1983), *Computer* **16**, 22, :doi:`10.1109/MC.1983.1654163`.
   * - ``bayesian_blocks``
     - Finds by dynamic programming the single most probable partition of the
       photon stream into constant-rate intervals. No bins, no window duration,
       no phase — the only detection parameter is ``p0``, a false-alarm
       probability.
     - Burst *extent* matters, or bursts sit near the detection limit where a
       misaligned window loses the most. One of the slowest.
     - Gamma-ray astronomy, where it was built for time-tagged photon events
       from BATSE and Fermi — the same data model as a TTTR file. Scargle
       (1998), *ApJ* **504**, 405, :doi:`10.1086/306064`; Scargle et al. (2013),
       *ApJ* **764**, 167, :doi:`10.1088/0004-637X/764/2/167`. Made affordable by PELT pruning:
       Killick, Fearnhead & Eckley (2012), *JASA* **107**, 1590,
       :doi:`10.1080/01621459.2012.737745`. Two-stage trigger after Fermi GBM:
       Meegan et al. (2009), *ApJ* **702**, 791,
       :doi:`10.1088/0004-637X/702/1/791`.

.. list-table::
   :widths: 16 84

   * - ``lee``
     - Smooths the times between photons and applies a threshold to them; ``plus_minus``
       photons are added on both sides. For results comparable with the older program *Paris*.
   * - ``bocpd``
     - Bayesian online changepoint detection: a posterior over the length of the current
       segment of constant rate. Adams & MacKay (2007), :arxiv:`0710.3742`.
   * - ``coincident``
     - Keeps bursts found independently in several groups of detectors. Removes molecules
       without one of the dyes in PIE and ALEX data.

Choosing a detection statistic
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``maxtree`` and ``bayesian_blocks`` both test a candidate against the local
background, and ``significance_mode`` selects how:

.. list-table::
   :header-rows: 1
   :widths: 12 34 54

   * - Value
     - Statistic
     - Notes
   * - ``0``
     - Gaussian, :math:`(k-\mu)/\sqrt{\mu}`
     - The ``maxtree`` default, kept so earlier results reproduce exactly. It
       assumes the Poisson distribution is already normal, which is false at the
       counts typical here (~20 burst photons over ~2 expected), so a "4 sigma"
       threshold does not deliver the false-positive rate it appears to promise.
   * - ``1``
     - Exact Poisson upper tail
     - Correct when the background rate is known a priori.
   * - ``2``
     - Li & Ma (1983)
     - The ``bayesian_blocks`` default. Additionally propagates the uncertainty
       of a background that was *measured* rather than known, which is always
       the case here. Li & Ma (1983), *ApJ* **272**, 317, eq. 17,
       :doi:`10.1086/161295`.

With the default ``delta`` the choice matters for ``maxtree``: Li & Ma reaches
purity 0.994 against the Gaussian form's 0.964 on the simulated benchmark, for
about 0.02 less completeness.

With :math:`k` photons in the candidate and :math:`\mu` photons expected from the
background in the same time, the three statistics are:

* ``0``: :math:`S = (k - \mu) / \sqrt{\mu}`.
* ``1``: the probability :math:`p = \sum_{j \ge k} e^{-\mu} \mu^j / j!` of
  :math:`k` or more background photons, given as the :math:`S` of a normal
  distribution with the same one-sided tail, :math:`p = \tfrac{1}{2}\,
  \mathrm{erfc}(S / \sqrt{2})`. For :math:`k \le \mu` it is the value of ``0``.
* ``2``: equation 17 of Li & Ma (1983),

  .. math::

     S = \sqrt{2} \left\{ N_\mathrm{on} \ln\left[ \frac{1 + \alpha}{\alpha}
         \frac{N_\mathrm{on}}{N_\mathrm{on} + N_\mathrm{off}} \right]
         + N_\mathrm{off} \ln\left[ (1 + \alpha)
         \frac{N_\mathrm{off}}{N_\mathrm{on} + N_\mathrm{off}} \right] \right\}^{1/2} ,

  with :math:`N_\mathrm{on} = k`, the :math:`N_\mathrm{off}` background photons of a
  time :math:`t_\mathrm{off}` (s) and :math:`\alpha = t_\mathrm{on} / t_\mathrm{off}`,
  where :math:`t_\mathrm{on}` is the duration of the candidate (s). :math:`S` is
  negative when :math:`N_\mathrm{on} < \alpha N_\mathrm{off}`. ``bayesian_blocks``
  counts :math:`N_\mathrm{off}` and :math:`t_\mathrm{off}` in the two blocks that
  flank the region. ``maxtree`` has no counted background: it sets
  :math:`t_\mathrm{off}` to ``background_window`` (or to ``background_off_ratio``
  times :math:`t_\mathrm{on}` when that is set) and :math:`N_\mathrm{off}` to the
  background rate times :math:`t_\mathrm{off}`.

Both searches also accept ``max_false_alarm_rate``, which replaces the sigma
threshold with a post-trials one expressed in expected spurious bursts per
second. Unlike a bare sigma, one such setting means the same thing on a 10 s and
a 1 h acquisition. The trials correction is approximate — verify it against a
background-only measurement before relying on the absolute number.

For a rate :math:`f` (1/s), a measurement of :math:`T_\mathrm{acq}` (s) and
:math:`N` photons the threshold is the :math:`S` with the tail probability
:math:`p = f \, T_\mathrm{acq} \, m / N`: the stream counts as :math:`N / m`
independent trials.

Cost
~~~~

Measured on 127k photons (20 s at ~6 kcps, 8 cores), with the burst counts
agreeing to within about 2% across the photon-resolved methods:

.. list-table::
   :header-rows: 1
   :widths: 26 14 14 46

   * - Mode
     - Mphotons/s
     - Parallel
     - Notes
   * - ``sliding_window``
     - ~1100
     - no
     - One comparison per photon. Nothing will beat it.
   * - ``cusum_sprt``
     - ~250
     - no
     - One sequential test per photon.
   * - ``maxtree``
     - ~20
     - partly
     - Rate signal and rolling-ball baseline are threaded; the component-tree
       sweep is inherently sequential, which caps the achievable speed-up.
   * - ``bayesian_blocks``
     - ~15
     - yes (~6x)
     - Dominated by the segmentation, which uses PELT pruning to stay
       near-linear. ``trigger_contrast`` is the main cost knob — see below.
   * - ``kalman``
     - ~10
     - no
     - Cost set by ``dt`` rather than by the photon count.

The exact searches are one to two orders of magnitude slower than
``sliding_window``, which is inherent — they do strictly more work per photon —
so use ``sliding_window`` for real-time or very large files and the others when
the detection limit or the burst boundaries matter more than throughput.

If ``bayesian_blocks`` is still too slow, raise ``trigger_contrast`` before
anything else: it controls how much of the stream reaches the expensive stage at
all. Going from 2.5 to 4 roughly doubles throughput for about 0.006 less
completeness. Lowering it below ~2 is counterproductive — the trigger then fires
on so much background that, once regions are padded and merged, the segmentation
covers essentially the whole stream and the trigger stops filtering anything.

.. _burst_what_is_computed:

What the searches compute
-------------------------

:math:`t_i` is the macro time of photon :math:`i` (clock ticks) and :math:`\delta` the
macro-time resolution (s). Every search returns pairs ``[first, last]`` of photon
indices, both inclusive.

``burst_search(L, m, T, mode, alpha, beta)`` has five numbers for all searches, so each
search reads them in its own way. ``burst_search_by_name`` and the methods
``burst_search_<mode>`` take every parameter by its name, and
``burst_search_defaults(mode)`` returns the defaults.

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - ``mode``
     - What ``burst_search`` passes on
   * - ``sliding_window``
     - ``L``, ``m``, ``T`` (s)
   * - ``lee``
     - ``L``, ``m``, ``T`` as ``threshold`` (s), ``alpha`` as ``s0`` (s), ``beta`` as
       ``plus_minus``
   * - ``cusum_sprt``
     - ``L`` as ``min_photons``, ``m`` as ``background_cps`` (Hz), ``T`` as
       ``signal_to_background_ratio``, ``alpha``, ``beta``
   * - ``kalman``, ``bocpd``
     - ``L``, and ``T`` as the bin width ``dt`` (s) when it is positive
   * - ``maxtree``
     - ``L``, ``m``, and ``T`` as ``background_window`` (s) when it is positive
   * - ``bayesian_blocks``
     - ``L``, ``m``, and ``T`` as ``p0`` when it is positive
   * - ``coincident``
     - Raises an error: call ``burst_search_coincident``

Where ``T`` is not positive, and for every parameter that ``burst_search`` cannot pass,
the default holds. A ``mode`` that is not in the list runs ``sliding_window``.

``sliding_window``
~~~~~~~~~~~~~~~~~~

Window :math:`i` is the :math:`m` photons :math:`i \ldots i + m - 1`. It fires when

.. math::

   t_{i+m-1} - t_i \le \lfloor T / \delta \rfloor .

A run of firing windows :math:`a \ldots b` gives the burst ``[a, b + m - 1]``. It is kept
when it has at least :math:`L` photons.

.. code-block:: python

   import numpy as np

   t = data.macro_times.astype(np.int64)
   m, L = 10, 30
   ticks = int(0.5e-3 / data.header.macro_time_resolution)
   fires = t[m - 1:] - t[:len(t) - m + 1] <= ticks        # window i: photons i .. i+m-1
   edges = np.flatnonzero(np.diff(np.concatenate(([0], fires, [0]))))
   first, last = edges[0::2], edges[1::2] - 1 + m - 1     # runs of firing windows
   keep = last - first + 1 >= L
   bool(np.array_equal(np.stack([first[keep], last[keep]], axis=1), bursts))    # True

The :math:`m` photons of a window have :math:`m - 1` gaps. So between the first and the
last photon of a firing window the mean rate is at least :math:`(m - 1) / T`, 18 kHz
in the example. :math:`m / T` counts :math:`m` photons in the time :math:`T`.

This is the search of Eggeling et al. (1998) and Fries et al. (1998) in the form of
FRETBursts (Ingargiola et al. 2016): :math:`m` consecutive photons within :math:`T`, the
threshold named :math:`m / T`, and bursts below :math:`L` photons discarded. Bursts are
not fused. When one window between two firing windows fails, two bursts follow each
other and share up to :math:`m - 2` photons; 15 pairs of the 142 bursts of the example
do. ``BurstFilter.merge_bursts`` joins them.

``lee``
~~~~~~~

:math:`\Delta_i = (t_{i+1} - t_i)\,\delta` is the time between the photons :math:`i` and
:math:`i + 1` (s). :math:`\mu_i` and :math:`\sigma_i^2` are the mean and the variance of
the :math:`2m + 1` values :math:`\Delta_{i-m} \ldots \Delta_{i+m}`; beyond the ends of the
stream the first or the last value is repeated. The filter of Lee (1980) gives

.. math::

   f_i = \mu_i + \frac{\sigma_i^2}{\sigma_i^2 + s_0^2} \, (\Delta_i - \mu_i) .

A run :math:`f_a \ldots f_{b-1}` below ``threshold`` (s) is the photons :math:`a \ldots b`.
It is kept when it has at least :math:`L` photons. With :math:`p` = ``plus_minus`` the
search returns ``[a - p + 1, b + p + 1]``, limited to the stream.

``cusum_sprt``
~~~~~~~~~~~~~~

Two rates are compared: the background :math:`I_B` (``background_cps``, Hz) and the burst
:math:`I_1 = \rho\, I_B`, with :math:`\rho` = ``signal_to_background_ratio``. With
``background_cps=0`` :math:`I_B` is the median rate of consecutive groups of 100 photons.
With ``signal_to_background_ratio=0`` the burst rate is :math:`I_1 = I_0 / e^2 + I_B`,
where :math:`I_0` is the highest rate of consecutive groups of 30 photons.
:math:`\Delta_j` is the time before photon :math:`j` (s).

A burst starts where the cumulative sum of Page (1954) reaches :math:`h`:

.. math::

   S_j = \max\left(0,\; S_{j-1} + \ln\frac{I_1}{I_B} - (I_1 - I_B)\,\Delta_j\right) \ge h,
   \qquad
   h = -\ln\left[\frac{\alpha}{3}\,\frac{\ln(1/\alpha)}{(D + 1)^2}\right],
   \quad D = \ln\frac{I_1}{I_B} - \frac{I_1 - I_B}{I_1} .

From there the sequential test of Wald (1945) adds up the times of :math:`n` photons.
It decides for the burst, and starts again, when

.. math::

   \sum \Delta_j \le \frac{n \ln(I_1 / I_B) - \ln A}{I_1 - I_B},
   \qquad A = \frac{1 - \beta}{\alpha},

and for the background when

.. math::

   \sum \Delta_j > \frac{n \ln(I_1 / I_B) - \ln B}{I_1 - I_B},
   \qquad B = \frac{\beta}{1 - \alpha} .

:math:`\alpha` is the probability to take background for a burst and :math:`\beta` the
probability to take a burst for background. After the decision for the background the
cumulative sum runs on to the start of the next burst. The end of the burst is where a
cumulative sum that runs backwards from :math:`\mathrm{round}(\ln(1/\alpha) / D)` photons
before that start reaches :math:`h`. The burst is kept when it has at least
``min_photons`` photons.

A burst is returned when the start of the next one is found. In the example file
with the defaults that start lies 8 to 750 photons after the burst, 36 in the median.
A burst at the very end of a stream is not returned. The method follows Zhang & Yang
(2005).

``kalman``
~~~~~~~~~~

The photons are counted in bins of the width ``dt`` (s), :math:`c_b` in bin :math:`b`.
The filter of Kalman (1960) follows the count rate :math:`x` (Hz) and its variance
:math:`P` (Hz²). For every bin:

.. math::

   P^- = P + q, \qquad \nu = \frac{c_b}{dt} - x, \qquad
   S = P^- + r_\mathrm{scale}\,\frac{x}{dt}, \qquad z_b = \frac{|\nu|}{\sqrt{S}},

.. math::

   K = \frac{P^-}{S}, \qquad x \leftarrow x + K \nu, \qquad P \leftarrow (1 - K)\,P^- .

``q`` (Hz²) is the variance that the rate may gain from one bin to the next.
:math:`x / dt` is the variance of :math:`c_b / dt` for a Poisson count, so
``r_scale=1`` is shot noise. The filter starts with :math:`x = 0` and
:math:`P = 10^6` Hz². Bins with :math:`z_b` above ``z_thresh`` are marked, for a rise
and for a drop of the rate. At least ``min_len`` marked bins in a row count, and rows
with at most ``merge_gap`` bins between them are joined. The burst is all photons of
these bins, kept when it has at least :math:`L` photons. With ``per_channel=True`` and
up to 8 detectors :math:`x` is a vector with one rate per detector, and
:math:`z_b^2 = \nu^\mathsf{T} S^{-1} \nu`.

Choose ``dt`` so that a bin of background holds several photons. The example file has
2.5 kHz. With the defaults (``dt`` 0.1 ms, ``r_scale`` 0.1) a bin with one photon
already has :math:`z_b` near 10; the search then returns 625 bursts with 33 % of all
photons and a median rate of 2.5 kHz, which is the background. With ``dt=1e-3`` and
``r_scale=1`` it returns 252 bursts with a median rate of 12 kHz.

``bocpd``
~~~~~~~~~

The photons are counted in bins of the width ``dt`` (s). For every run length
:math:`r`, the number of bins since the last change of the rate, the rate has a Gamma
distribution with the parameters :math:`a_r` and :math:`b_r`. A run starts with
:math:`a` = ``prior_count`` and :math:`b` = ``prior_duration`` (bins); every bin adds
its count :math:`c` to :math:`a` and 1 to :math:`b`. The probabilities :math:`R(r)` of
the run lengths follow Adams & MacKay (2007), with :math:`H` = ``changepoint_prob``:

.. math::

   R(r + 1) \propto R_\mathrm{prev}(r)\,\pi_r\,(1 - H), \qquad
   R(0) \propto H \sum_r R_\mathrm{prev}(r)\,\pi_r, \qquad
   \pi_r = \frac{\lambda_r^{c}\, e^{-\lambda_r}}{c!}, \quad \lambda_r = \frac{a_r}{b_r} .

A bin is a changepoint when :math:`r = 0` is the most probable run length. Three things
differ from the paper. :math:`\pi_r` is the Poisson probability at the mean rate, where
the paper integrates over the rate. Run lengths above ``max_run`` are dropped. And the
paper gives :math:`R(r)` but no rule for a changepoint.

The search returns every stretch between two changepoints that has at least :math:`L`
photons. These are stretches of constant rate, of background as well as of bursts: in
the example file the defaults return 1345 stretches with 69 % of all photons and a
median rate of 2.5 kHz. Select the bursts among them by their count rate.

``maxtree``
~~~~~~~~~~~

The rate signal is :math:`s_j = \log_2[(m - 1) / \Delta_j]` with
:math:`\Delta_j = (t_{j+m-1} - t_j)\,\delta` (s), placed at photon
:math:`j + \lfloor (m - 1)/2 \rfloor`. The baseline is the running minimum of :math:`s`
over ``background_window`` (s) followed by the running maximum over the same window
(Sternberg 1983). The search works on the difference, the base-2 logarithm of rate
over background, in ``n_levels`` steps. A node of the max-tree (Salembier et al. 1998)
is a row of photons whose signal is at or above one level. A node with :math:`n`
photons at the level :math:`\ell` is a candidate when

* :math:`n \ge L`,
* :math:`2^\ell`, its rate over the baseline, is at least ``min_contrast``,
* its statistic :math:`S` for :math:`k = n` and :math:`\mu` = background rate times
  duration is at least ``min_significance``. The background rate is the baseline,
  raised by one factor for the whole stream so that its median is the median rate,
* its variation :math:`q = (n' - n) / n` is at most ``max_variation``, where
  :math:`n'` is the size of the node that encloses it ``delta`` below :math:`\ell`.

Candidates are taken from the smallest :math:`q` on, and a candidate that overlaps an
accepted one is dropped. :math:`q` follows the stability of Matas et al. (2004), here
as the growth towards lower levels only and with a fixed limit.

``bayesian_blocks``
~~~~~~~~~~~~~~~~~~~

1. The background rate :math:`r_B` (Hz) is the median rate of consecutive groups of
   100 photons.
2. A sliding window marks :math:`m` photons within :math:`m / (c\, r_B)` seconds, with
   :math:`c` = ``trigger_contrast``. Each marked run gets ``pad_photons`` photons more
   on both sides, and runs that touch are joined. A region with more than
   ``max_region_photons`` photons is split at a wide gap.
3. Each of these regions, with :math:`n` photons, is cut into the blocks that maximise
   the fitness of Scargle et al. (2013, equations 19 and 21),

   .. math::

      \sum_k \left[ N_k \ln\frac{N_k}{T_k} - 4 + \ln\left(73.53\; p_0\; n^{-0.478}\right) \right] ,

   where block :math:`k` has :math:`N_k` photons and the length :math:`T_k`. The
   length of a block is the sum of the intervals of its photons, and the interval of
   a photon reaches half way to each neighbour. The pruning of Killick et al. (2012)
   keeps the search fast and exact.
4. The first and the last block of a region give the local background. A block
   between them with :math:`k` photons is tested against it with the statistic
   :math:`S` and kept at ``min_significance`` or above. Kept blocks that touch are
   joined, and the burst is returned when it has at least :math:`L` photons. A region
   with fewer than three blocks gives no burst.

``coincident``
~~~~~~~~~~~~~~

``burst_search_coincident(channel_groups, algorithm, min_groups, L, parameters)`` runs
the search ``algorithm`` on the photons of each group of detectors. A burst found in
one group marks all photons of the whole stream between its first and its last photon.
Photons with at least ``min_groups`` marks are coincident (``min_groups=0``: as many
marks as there are groups with photons). Rows of coincident photons with at least
:math:`L` photons are returned. With two groups this is the dual-channel burst search
of Nir et al. (2006). The marks are counted per burst: two bursts of one group that
overlap give two marks.

Filter and merge
----------------

``BurstFilter`` keeps the photon stream and its bursts together:

.. code-block:: python

   burst_filter = tttrlib.BurstFilter(data)
   burst_filter.set_burst_parameters(30, 10, 0.5e-3)     # L, m, T
   burst_filter.find_bursts()
   burst_filter.merge_bursts(5)                          # gaps of up to 5 photons
   burst_filter.filter_by_size(40, -1)                   # photons; -1: no upper limit
   burst_filter.filter_by_duration(0.2e-3, 20e-3)        # seconds
   selected = burst_filter.get_bursts()                  # (bursts, 2)

Check it
--------

* The histogram of burst sizes falls smoothly from ``L`` on. A peak at the smallest size
  means that the threshold is close to the background.
* The search on a buffer measurement finds almost nothing.
* A slightly different ``T`` does not change the FRET histogram.

No bursts at all: ``T`` is in seconds, not in clock ticks. Too many: raise ``L`` or lower
``T``. More in :doc:`troubleshooting`.

Examples
--------

* :doc:`auto_examples/single_molecule/plot_01_burst_analysis`
* :doc:`auto_examples/single_molecule/plot_burst_analysis_json`
* :doc:`auto_examples/single_molecule/plot_burst_analysis_with_filter`
* :doc:`auto_examples/single_molecule/plot_burstfilter_dynamic_enhanced`
* :doc:`auto_examples/single_molecule/plot_fret_burst_analysis`
* :doc:`auto_examples/single_molecule/plot_complete_burst_analysis_pipeline`


References
----------

Primary sources for the algorithms above, in the order the table introduces them.

**Burst searches**

* Fries, J. R., Brand, L., Eggeling, C., Köllner, M. & Seidel, C. A. M. (1998).
  Quantitative identification of different single molecules by selective
  time-resolved confocal fluorescence spectroscopy. *J. Phys. Chem. A* **102**,
  6601–6613. :doi:`10.1021/jp980965t`
* Eggeling, C., Fries, J. R., Brand, L., Günther, R. & Seidel, C. A. M. (1998).
  Monitoring conformational dynamics of a single molecule by selective
  fluorescence spectroscopy. *Proc. Natl. Acad. Sci. USA* **95**, 1556–1561.
  :doi:`10.1073/pnas.95.4.1556`
* Ingargiola, A., Lerner, E., Chung, S., Weiss, S. & Michalet, X. (2016).
  FRETBursts: an open source toolkit for analysis of freely-diffusing
  single-molecule FRET. *PLoS ONE* **11**, e0160716.
  :doi:`10.1371/journal.pone.0160716`
* Nir, E., Michalet, X., Hamadani, K. M., Laurence, T. A., Neuhauser, D.,
  Kovchegov, Y. & Weiss, S. (2006). Shot-noise limited single-molecule FRET
  histograms: comparison between theory and experiments. *J. Phys. Chem. B*
  **110**, 22103–22124. :doi:`10.1021/jp063483n`
* Lee, J.-S. (1980). Digital image enhancement and noise filtering by use of
  local statistics. *IEEE Trans. Pattern Anal. Mach. Intell.* **PAMI-2**,
  165–168. :doi:`10.1109/TPAMI.1980.4766994`
* Page, E. S. (1954). Continuous inspection schemes. *Biometrika* **41**,
  100–115. :doi:`10.1093/biomet/41.1-2.100`
* Wald, A. (1945). Sequential tests of statistical hypotheses.
  *Ann. Math. Statist.* **16**, 117–186. :doi:`10.1214/aoms/1177731118`
* Zhang, K. & Yang, H. (2005). Photon-by-photon determination of emission bursts
  from diffusing single chromophores. *J. Phys. Chem. B* **109**, 21930–21937.
  :doi:`10.1021/jp0546047`
* Watkins, L. P. & Yang, H. (2005). Detection of intensity change points in
  time-resolved single-molecule measurements. *J. Phys. Chem. B* **109**,
  617–628. :doi:`10.1021/jp0467548`
* Kalman, R. E. (1960). A new approach to linear filtering and prediction
  problems. *J. Basic Eng.* **82**, 35–45. :doi:`10.1115/1.3662552`
* Adams, R. P. & MacKay, D. J. C. (2007). Bayesian online changepoint detection.
  :arxiv:`0710.3742`
* Salembier, P., Oliveras, A. & Garrido, L. (1998). Anti-extensive connected
  operators for image and sequence processing. *IEEE Trans. Image Process.*
  **7**, 555–570. :doi:`10.1109/83.663500`
* Matas, J., Chum, O., Urban, M. & Pajdla, T. (2004). Robust wide-baseline
  stereo from maximally stable extremal regions. *Image Vis. Comput.* **22**,
  761–767. :doi:`10.1016/j.imavis.2004.02.006`
* Sternberg, S. R. (1983). Biomedical image processing. *Computer* **16**,
  22–34. :doi:`10.1109/MC.1983.1654163`
* Scargle, J. D. (1998). Studies in astronomical time series analysis. V.
  Bayesian blocks, a new method to analyze structure in photon counting data.
  *ApJ* **504**, 405. :doi:`10.1086/306064`
* Scargle, J. D., Norris, J. P., Jackson, B. & Chiang, J. (2013). Studies in
  astronomical time series analysis. VI. Bayesian block representations.
  *ApJ* **764**, 167. :doi:`10.1088/0004-637X/764/2/167` (:arxiv:`1207.5578`)
* Killick, R., Fearnhead, P. & Eckley, I. A. (2012). Optimal detection of
  changepoints with a linear computational cost. *J. Am. Stat. Assoc.* **107**,
  1590–1598. :doi:`10.1080/01621459.2012.737745`
* Meegan, C. et al. (2009). The Fermi gamma-ray burst monitor. *ApJ* **702**,
  791. :doi:`10.1088/0004-637X/702/1/791`

**Detection statistics**

* Li, T.-P. & Ma, Y.-Q. (1983). Analysis methods for results in gamma-ray
  astronomy. *ApJ* **272**, 317. :doi:`10.1086/161295`
* Ofek, E. O. & Zackay, B. (2018). Optimal matched filter in the low-number
  count Poisson noise regime and implications for X-ray source detection.
  *AJ* **155**, 169. :doi:`10.3847/1538-3881/aab265` (:arxiv:`1709.01524`)

**Downstream burst analysis**

* Torella, J. P., Holden, S. J., Santoso, Y., Hohlbein, J. & Kapanidis, A. N.
  (2011). Identifying molecular dynamics in single-molecule FRET experiments
  with burst variance analysis. *Biophys. J.* **100**, 1568–1577.
  :doi:`10.1016/j.bpj.2011.01.066`
