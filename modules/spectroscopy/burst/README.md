# `spectroscopy/burst` — Burst Search and Feature Extraction

Algorithms for identifying photon bursts and computing burst metrics in single-molecule fluorescence experiments.

## Micro-time observations in BurstML

`PhotonMLE.photon_log_prob` supplies the per-photon micro-time observation
model. Select `convolution_mode: "fit23"` for fit23's discrete IRF convolution,
G/leakage factors and full-range normalization. At fixed parameters its
native-bin emissions match `DecayFit2("fit23").model_curve`; its standalone
optimizer and the grouped P+2S objective remain distinct fitting procedures.
For a fit over a restricted micro-time window, set `conditional_window: true`
to normalize both signal and background over the retained bins. Gamma then
describes the background fraction within that window. The window is `fit_start` and
`fit_stop` of the configuration, or of the `mle` setup vector handed over as `setup`;
`DecayFit2("photonmle")` takes it from its setup and from the problem and always
normalizes over it. ChiSurf's PhotonMLE
burst path uses this option; the default full-range emission convention is
retained for compatibility with existing fit23 and BurstML callers.

`BurstML.set_microtime_emissions(signal, background)` attaches micro-time
probabilities to the loaded photons. The signal array is photon-major, with
one probability per state per photon; the background array has one probability
per photon. Obtain signal components with PhotonMLE gamma=0 and sigma=0,
and background components with gamma=1 and sigma=0. Use normalized background
patterns and normalize the distributions over the domain actually observed,
conditional on detection colour. Full-domain emissions can be checked by
summing their masses over all native bins and polarizations.

BurstML combines these components with its own state-dependent signal and
background rates. A background-mixed PhotonMLE likelihood must not be supplied
as the signal component. Recompute the emission arrays when fitting lifetime
parameters; the setter stores fixed probabilities for the current evaluation.
`clear_microtime_emissions()` restores colour-only observations, and replacing
the burst data clears them automatically.

For experimental duration-aware background fitting, pass
`background_duration_likelihood: true` and `background_rate_khz` to a
PhotonMLE fit. The rate must be measured independently for the detector's
selected channels and gates. `fit_tttr` uses the interval between its first
and last selected photons; `fit_photons` requires the same duration in ms for
each burst. The signal and background shapes are normalized over those gates.
The count term assumes a stationary Poisson rate and treats the burst as a
fixed-photon-count observation; it does not model a burst-search selection rule
or uncertainty in the measured rate. It is off by default and unavailable for
CSR-only data, which do not retain the photon arrival times. `duration_nll`
and `log_likelihood_joint` report its contribution separately from the photon
likelihood.

## Contents

- **`TTTRBurstSearch.cpp`**: the `TTTR::burst_search*` entry points — sliding
  window (m-out-of-n) and CUSUM/SPRT — defined here rather than in `core`, so
  core contains no burst-search code (they stay *members* because that is the
  public API in four languages; see the file header).
- **`BurstSearchDispatch.h` / `BurstSearchDispatch.cpp`**: the dispatch table a
  search is reached by name through (`burst_search(mode)`,
  `burst_search_by_name`), keyed on the registry key.
- **`BurstSearchKalman.h` / `BurstSearchKalman.cpp`**: Kalman-filtered count rate burst search with Mahalanobis detection.
- **`BurstSearchBOCPD.h` / `BurstSearchBOCPD.cpp`**: Bayesian Online Changepoint Detection (Adams & MacKay 2007) with Gamma-Poisson conjugate model.
- **`BurstSearchMaxTree.h` / `BurstSearchMaxTree.cpp`**: Max-tree attribute filtering burst search (threshold-free).
- **`BurstSearchBayesianBlocks.h` / `BurstSearchBayesianBlocks.cpp`**: Bayesian blocks burst search.
- **`BurstSearchRegistry.cpp`**: registers every built-in burst search (description + dispatch in one call) and the burst pipeline operations in the one registry (core, `Registry.h`) when the library loads.
- **`BurstSearchOnTimes.h` / `BurstSearchOnTimes.cpp`**: the same registered searches on a bare macro-time array, by name, for photons that are in no `TTTR` object yet (the live search of `StreamingBurstAnalyzer`).
- **`BurstSignificance.h`**: Exact Poisson and Li & Ma significance statistics,
  the sigma conversions and the trials correction.
- **`BurstConfidence.h` / `BurstConfidence.cpp`**: `TTTR::burst_confidence` —
  how strongly the photons support each burst, in sigma, measured against the
  background flanking it, so the number means the same for every search.
- **`BurstFeature.h` / `BurstFeature.cpp`**: the base a per-burst feature is
  built on — named photon streams, the per-photon KDE (`build_kde`) the 2CDE
  variants use, and the per-burst reduction.
- **`BurstFeatureExtractor.h` / `BurstFeatureExtractor.cpp`**: the burst table:
  counts, durations, mean macro/micro times, proximity ratio and corrected FRET
  efficiency per named detector.
- **`BurstFilter.h` / `BurstFilter.cpp`**: turning a raw burst list into an
  accepted one — channel and micro-time selection, size / duration /
  background filters, merging, and the JSON state a `.pto` records.
- **`RecurrenceAnalysis.h` / `RecurrenceAnalysis.cpp`**: recurrence analysis of
  single particles (RASP) — same-molecule probability from inter-burst gaps and
  the efficiencies of recurring bursts.
- **`BurstVariance.h` / `BurstVariance.cpp`**: the sub-burst variance engine BVA and SVA share —
  the ratio n_A/(n_A+n_B) of any two photon streams (channels + micro-time gates, or per-photon
  masks) over photon slices or (period-aligned) time windows on any per-photon time axis; per
  burst mean, SD (ddof), pooled ratio, binomial chi2, slice photon numbers; a per-burst static
  bound (quantile of binomial simulations of the burst's own slices, counter-based RNG, scaled
  by sqrt(dispersion), optionally with measured background rates mixed into every slice by its
  duration) and the classifier 1 static / 0 dynamic / -1 untested. `set_statistic(ANISOTROPY,
  G, l1, l2)` turns the ratio into the anisotropy of A = parallel, B = perpendicular photons
  (anisotropy variance, per detector). Example:
  `examples/single_molecule/plot_burst_variance.py`.
- **`TwoCDE.h` / `TwoCDE.cpp`**: Two-Channel Kernel Density Estimator (2CDE) analysis.
- **`BurstML.h` / `BurstML.cpp`**: Maximum-likelihood burst analysis with a combined diffusion-kinetics-photon observation model (Gopich, Kim, Chung, J. Chem. Phys. 159, 2023). The combined evolution operator is eigendecomposed once per parameter set and the log-likelihood of all bursts is maximised via Nelder-Mead. Uses the std-only symmetric eigensolver (`modules/math/include/SymmetricEigen.h`) and Nelder-Mead (`modules/math/include/NelderMead.h`). Verified to recover FRET efficiency on simulated 2-state bursts. See the `BurstML.h` file header for the `5n`/`(4+n)n` parameter layout.
- **`PhotonMLE.h` / `PhotonMLE.cpp`**: photon-by-photon maximum likelihood of a burst's lifetime and rotational correlation time from the micro times themselves, with background, scatter fraction and a count prior; the design is in `okf/design/photon-mle.md`.
- **`PhotonMLEModel.cpp`**: `PhotonMLE` as a decay model (`photonmle`) of the decay-fit registry.

## Excitation-aware 2CDE streams

`TwoCDE` selects FRET-2CDE photons from the donor and acceptor detectors under
donor excitation. For ALEX-2CDE, select all donor-excitation detectors and the
acceptor detector under acceptor excitation. Configure each stream with inclusive
PIE micro-time ranges, or call `set_alternation(period_ticks, offset_ticks)` and
supply half-open macro-phase ranges in ticks. Phase ranges may wrap across zero.
ALEX-2CDE rejects streams without disjoint excitation ranges; detector selection
alone cannot distinguish excitations. `set_stream_channel_ranges(name, channel, ranges)`
adds detector-specific inclusive micro-time gates that intersect those windows.
FRET-2CDE can also be used without gating
for single-excitation data. An empty stream in a burst yields NaN.

## Examples

- `examples/single_molecule/plot_burstml_two_state.py` (+ `.ipynb`): `BurstML` on simulated two-state diffusing FRET bursts -- likelihood profiles around the truth and the Nelder-Mead `fit`.
- `examples/single_molecule/plot_two_cde.py` (+ `.ipynb`): `TwoCDE` FRET-2CDE (Laplace/Gaussian) on static vs switching bursts, and ALEX-2CDE on acceptor blinking.
- `examples/single_molecule/plot_kalman_burst_detection.py` (+ `.ipynb`): `TTTR.burst_search_kalman` and the underlying `kalman_filter` on a simulated two-channel trace.
- `examples/single_molecule/plot_background_rate.py` (+ `.ipynb`): `estimate_background_rate` (corrections module) -- the tail MLE vs the naive 1/mean on a bursty stream, tail-fraction bias/variance.

## Dependencies

- Depends on `util`, `math` (BurstML uses `SymmetricEigen` and `NelderMead`), `core`,
  `plugin` (a search a plugin contributed), nlohmann/json.

## Adding a burst search

`TTTR::burst_search(L, m, T, mode, alpha, beta)` resolves `mode` through a
table (`BurstSearchDispatch.h`), so a new search is added where it is
implemented rather than by editing the dispatcher:

```cpp
register_burst_search("my_search",
    [](TTTR& d, int L, int m, double T, double alpha, double beta) {
        return d.my_search(L, m, T);
    });
```

Call it from `register_builtin_burst_searches()` for a search compiled in, or
through the plugin entry point for one that arrives in a shared library.

Two things about this seam are worth knowing before you use it:

**The narrow signature does not fit every algorithm.** `(L, m, T, alpha, beta)`
is what `TTTR::burst_search` publishes in three languages, and it cannot carry
an arbitrary parameter set. Three built-ins already reinterpret `T` — as the
Kalman bin width, the max-tree background window, and the Bayesian-blocks
`p0` — and that reinterpretation is a property of *this signature*, not of the
algorithms. A search whose parameters do not fit keeps its own full-fidelity
entry point and reinterprets what it can here; say so at the registration, not
in a comment inside a branch.

**An unrecognised mode runs the sliding window.** It does not raise. That has
always been the behaviour and callers rely on it, so the dispatcher does not
validate the name. If you need to know whether a name is real, ask
`burst_search_dispatch_names()` or the registry.

A duplicate registration is rejected rather than replacing the incumbent: which
of two searches answers to one name should not depend on which translation unit
initialised first.
