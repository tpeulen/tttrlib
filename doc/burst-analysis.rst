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
burst.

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

With the default ``delta``, the choice matters more for ``maxtree`` than it used
to: Li & Ma reaches purity 0.994 against the Gaussian form's 0.964 on the
simulated benchmark, for about 0.02 less completeness.

Both searches also accept ``max_false_alarm_rate``, which replaces the sigma
threshold with a post-trials one expressed in expected spurious bursts per
second. Unlike a bare sigma, one such setting means the same thing on a 10 s and
a 1 h acquisition. The trials correction is approximate — verify it against a
background-only measurement before relying on the absolute number.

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
