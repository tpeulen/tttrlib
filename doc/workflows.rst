.. _workflow_index:

Which guide do I need?
======================

Every analysis starts the same way: read a file (:doc:`getting-started`), look at the
header, select the photons (:doc:`tttr-core`). Then:

.. list-table::
   :widths: 38 24 38
   :header-rows: 1

   * - You want
     - Guide
     - Classes and functions
   * - Read, select, cut, convert and write photons
     - :doc:`tttr-core`
     - ``TTTR``, ``TTTRHeader``, ``TTTRMask``, ``TTTRSelection``, ``TTTRRange``
   * - Know what a file format can hold
     - :doc:`file-formats`
     - ``pto_events``, ``PtoFile``
   * - Save a table and read a part of it
     - :doc:`saving-tables`
     - ``DataStore``, ``read_table``, ``write_table``
   * - Describe detectors and excitation windows once
     - :doc:`detector-setup`
     - ``read_channel_setup``, ``detection_setup``
   * - Find bursts
     - :doc:`burst-analysis`
     - ``TTTR.burst_search``, ``BurstFilter``, ``BurstFeatureExtractor``
   * - Make a table of bursts with rates, lifetimes and anisotropies
     - :doc:`burst-pipeline`
     - ``BurstPipeline``, ``PhotonMLE``
   * - Turn burst intensities into FRET efficiencies and distances
     - :doc:`accurate-fret`
     - ``auto_calibrate``, ``corrected_es``, ``accurate_fret``
   * - Fit photon-count histograms of FRET bursts
     - :doc:`pda-guide`
     - ``Pda``, ``PdaCallback``
   * - Find dynamics within bursts
     - :doc:`hmm-bva`, :doc:`hmm-state-decoding`
     - ``BurstVariance``, ``TwoCDE``, ``HMM``, ``BurstML``
   * - Fit fluorescence decays
     - :doc:`fit-guide`
     - ``DecayFit2``, ``FitNExp``, ``PatternFit``
   * - Correct the time axis of the TAC
     - :doc:`tac-linearization`
     - ``ReferenceDecayLinearization``
   * - Correlate intensities or lifetimes
     - :doc:`fcs-correlation`
     - ``Correlator``, ``CorrelatorPhotonStream``, ``FfcsFilter``
   * - Make intensity, lifetime and phasor images
     - :doc:`clsm-flim-guide`
     - ``CLSMSettings``, ``CLSMImage``
   * - Sharpen images (ISM, SOFI, SRRF)
     - :doc:`superres-guide`
     - ``CLSMISM``, ``CLSMSuperRes``
   * - Localize single emitters
     - :doc:`localization-guide`
     - ``ImageLocalizer``, ``GaussianFitResult``
   * - Watch a measurement while it runs, and record it
     - :doc:`live-analysis`
     - ``StreamingBurstAnalyzer``, ``PhotonStreamHub``, ``PtoPhotonStream``
   * - Simulate photon streams
     - :doc:`simulator-guide`
     - ``SimEngine``
   * - Cluster, embed, filter, deconvolve
     - :doc:`numerical-kernels`
     - ``hdbscan``, ``umap``, ``richardson_lucy_2d``

Each guide says what can go wrong and what to check before you trust a result.
