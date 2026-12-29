// SPDX-License-Identifier: MIT
//
// This file is the streaming module's SWIG interface, and it lives with the
// module like every other one. Until 2026-08-11 a second, DIVERGENT copy sat
// in `ext/python/Streaming.i`, left behind by the module relocation
// (`ac3cadda2`) -- and that copy was the one SWIG compiled, because
// `%include "Streaming.i"` resolves against the including file's own directory
// first. Edits made here did nothing at all, silently. The shadow copy is
// deleted; if you add one back, nothing here is compiled again.
%{
#include "StreamingCorrelator.h"
#include "StreamingCLSMImage.h"
#include "StreamingBurstDetector.h"
#include "StreamingDecayHistogram.h"
#include "StreamingIntensityTrace.h"
#include "StreamingBurstAnalyzer.h"
#include "BurstSearchOnTimes.h"
%}

// Map exception translations.
%exception {
    try {
        $action
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    }
}

// A chunk crosses the language boundary ONCE.
//
// The consumers here take (pointer, n) and loop in C++; the Python `push_np`
// helpers below used to loop in *Python* over `push_photon`, which measured
// 1.13 us/photon -- 30x a numpy histogram of the same photons, and enough to
// eat a tenth of a core on a 100 kHz live acquisition. The array overloads existed
// and were simply not reachable from Python: no numpy typemap mapped an
// ndarray onto their pointer arguments, so `push_photons(array, None, n)`
// raised.
//
// These typemaps + the `push_arrays` methods below make one chunk one call.
// The parameter names are deliberately distinctive: %apply is global and keyed
// by name, so a generic `(double* w, int n)` here would silently rewrite
// unrelated signatures in other modules.
%apply (unsigned long long* IN_ARRAY1, int DIM1) {(unsigned long long* st_macro_times, int st_n_macro_times)}
%apply (double* IN_ARRAY1, int DIM1)             {(double* st_weights, int st_n_weights)}
%apply (int* IN_ARRAY1, int DIM1)                {(int* st_channels, int st_n_channels)}
%apply (unsigned short* IN_ARRAY1, int DIM1)     {(unsigned short* st_microtimes, int st_n_microtimes)}

// SWIG doesn't parse C++ default arguments reliably; add explicit overloads
// before %include so Python callers can omit the weight.
%extend tttrlib::StreamingCorrelator {
    void push_photon(uint64_t macro_time) {
        $self->push_photon(macro_time, 1.0);
    }
    void push_photon(uint64_t macro_time, int channel) {
        $self->push_photon(macro_time, 1.0, channel);
    }
}
%extend tttrlib::StreamingDecayHistogram {
    void push_photon(uint16_t microtime) {
        $self->push_photon(microtime, 0, 1.0);
    }
    void push_photon(uint16_t microtime, int channel) {
        $self->push_photon(microtime, channel, 1.0);
    }
}
%extend tttrlib::StreamingPhasor {
    void push_photon(uint16_t microtime) {
        $self->push_photon(microtime, 1.0);
    }
}
%extend tttrlib::StreamingIntensityTrace {
    void push_photon(uint64_t macro_time) {
        $self->push_photon(macro_time, 1.0);
    }
}

%include "StreamingCLSMImage.h"
%include "StreamingCorrelator.h"
// The bursts of StreamingBurstDetector::get_bursts(): the struct is declared inside the
// class, and Python has no classes inside classes here. It is wrapped beside the detector
// as StreamingBurst, and a list of them as VectorStreamingBurst.
#ifdef SWIGPYTHON
%feature("flatnested") tttrlib::StreamingBurstDetector::Burst;
%rename(StreamingBurst) tttrlib::StreamingBurstDetector::Burst;
%feature("docstring") tttrlib::StreamingBurstDetector::Burst "
One burst that StreamingBurstDetector.get_bursts() found.

``start_idx`` and ``end_idx`` count photons from the first one pushed, both
belong to the burst. ``start_time`` and ``end_time`` are the macro times of
these two photons in ticks, ``count`` is the number of photons.
"
#endif
%include "StreamingBurstDetector.h"
#ifdef SWIGPYTHON
%template(VectorStreamingBurst) std::vector<tttrlib::StreamingBurstDetector::Burst>;
#endif
%include "StreamingDecayHistogram.h"
%include "StreamingIntensityTrace.h"
// The search function is C++; Python names it (set_block_search_named below).
%ignore tttrlib::StreamingBurstAnalyzer::set_block_search;
%ignore tttrlib::StreamingBurstAnalyzer::BlockSearch;
%include "StreamingBurstAnalyzer.h"

%feature("docstring") tttrlib::StreamingCorrelator::push_arrays "
Feeds a chunk of photons in one call.

The arrays hold one value per photon. Without channels every photon goes to both
channels: the autocorrelation. With channels the two channels are correlated and
the lag runs from channel 0 to channel 1. The macro times must not decrease, also
not from one chunk to the next. An array of another length than the macro times
raises an error. push_np does the same and converts any array-like first.

Parameters
----------
* `st_macro_times` :
    macro times (clock ticks); numpy array of uint64
* `st_weights` :
    weight of every photon; numpy array of float64. An empty array means 1 for
    every photon
* `st_channels` :
    channel of every photon: 0 is the first channel, every other value the
    second; numpy array of int32. An empty array means the autocorrelation
";

%extend tttrlib::StreamingCorrelator {
    // One chunk, one call. `st_n_weights == 0` means unit weights and
    // `st_n_channels == 0` means the autocorrelation (both channels fed).
    void push_arrays(
        unsigned long long* st_macro_times, int st_n_macro_times,
        double* st_weights, int st_n_weights,
        int* st_channels, int st_n_channels
    ) {
        if (st_n_weights != 0 && st_n_weights != st_n_macro_times)
            throw std::invalid_argument("push_arrays: weights and macro times differ in length");
        if (st_n_channels != 0 && st_n_channels != st_n_macro_times)
            throw std::invalid_argument("push_arrays: channels and macro times differ in length");
        const uint64_t* mt = reinterpret_cast<const uint64_t*>(st_macro_times);
        const double* w = st_n_weights ? st_weights : nullptr;
        if (st_n_channels)
            $self->push_photons(mt, w, st_channels, st_n_macro_times);
        else
            $self->push_photons(mt, w, st_n_macro_times);
    }

// Only the %pythoncode below is Python-only. push_arrays above is portable
// C++ over the IN_ARRAY1 typemaps, which rarrays.i/jarrays.i/jsarrays.i all
// implement for these types -- fencing it made bulk push Python-only for no
// reason, leaving the other three languages with per-photon calls at ~1.13us
// each (BUGS 2026-08-11).
#ifdef SWIGPYTHON
    %pythoncode %{
    @property
    def x_axis(self):
        import numpy as np
        return np.array(self.get_x_axis(), dtype=float)

    @property
    def correlation(self):
        import numpy as np
        return np.array(self.get_correlation(), dtype=float)

    @property
    def correlation_normalized(self):
        import numpy as np
        return np.array(self.get_correlation_normalized(), dtype=float)

    def push_np(self, macro_times, weights=None, channels=None):
        """Push a whole chunk of photons in one call.

        `channels` selects the cross-correlation: channel 0 and channel 1 are
        the two correlated streams and the lag runs 0 -> 1, exactly as in the
        batch correlator. Omitting it feeds every photon to both channels --
        the autocorrelation.
        """
        import numpy as np
        mt = np.ascontiguousarray(macro_times, dtype=np.uint64)
        w = (np.empty(0, dtype=float) if weights is None
             else np.ascontiguousarray(weights, dtype=float))
        c = (np.empty(0, dtype=np.int32) if channels is None
             else np.ascontiguousarray(channels, dtype=np.int32))
        self.push_arrays(mt, w, c)

    def __repr__(self):
        return (f"StreamingCorrelator(n_bins={self.n_bins()}, "
                f"n_casc={self.n_casc()}, photons={self.photon_count()})")
    %}
#endif
}

%feature("docstring") tttrlib::StreamingBurstDetector::push_arrays "
Feeds a chunk of photons in one call.

The macro times must not decrease, also not from one chunk to the next. push_np
does the same and converts any array-like first.

Parameters
----------
* `st_macro_times` :
    macro times of the photons (clock ticks); numpy array of uint64
";

%extend tttrlib::StreamingBurstDetector {
    void push_arrays(unsigned long long* st_macro_times, int st_n_macro_times) {
        $self->push_photons(
            reinterpret_cast<const uint64_t*>(st_macro_times), st_n_macro_times);
    }

// Only the %pythoncode below is Python-only. push_arrays above is portable
// C++ over the IN_ARRAY1 typemaps, which rarrays.i/jarrays.i/jsarrays.i all
// implement for these types -- fencing it made bulk push Python-only for no
// reason, leaving the other three languages with per-photon calls at ~1.13us
// each (BUGS 2026-08-11).
#ifdef SWIGPYTHON
    %pythoncode %{
    @property
    def bursts(self):
        return self.get_burst_indices()

    @property
    def burst_count(self):
        return len(self.get_burst_indices()) // 2

    def push_np(self, macro_times):
        """Feeds a chunk of photons in one call.

        `macro_times` are the macro times of the photons (clock ticks), as any
        array-like; they are converted to uint64. They must not decrease, also
        not from one chunk to the next.
        """
        import numpy as np
        self.push_arrays(np.ascontiguousarray(macro_times, dtype=np.uint64))
    %}
#endif
}

%feature("docstring") tttrlib::StreamingDecayHistogram::push_arrays "
Adds a chunk of photons in one call, each with the weight 1.

The arrays hold one value per photon. A photon with a channel outside 0 to
n_channels() - 1, or with a micro time of n_bins() or more, is ignored. A channel
array of another length than the micro times raises an error. push_np does the
same and converts any array-like first.

Parameters
----------
* `st_microtimes` :
    micro times of the photons (micro time channels); numpy array of uint16
* `st_channels` :
    channel of every photon, 0 to n_channels() - 1; numpy array of int32. An empty
    array puts every photon in channel 0
";

%extend tttrlib::StreamingDecayHistogram {
    // `st_n_channels == 0` puts every photon in channel 0.
    void push_arrays(
        unsigned short* st_microtimes, int st_n_microtimes,
        int* st_channels, int st_n_channels
    ) {
        if (st_n_channels != 0 && st_n_channels != st_n_microtimes)
            throw std::invalid_argument("push_arrays: channels and microtimes differ in length");
        $self->push_photons(
            reinterpret_cast<const uint16_t*>(st_microtimes),
            st_n_channels ? st_channels : nullptr,
            st_n_microtimes);
    }

// Only the %pythoncode below is Python-only. push_arrays above is portable
// C++ over the IN_ARRAY1 typemaps, which rarrays.i/jarrays.i/jsarrays.i all
// implement for these types -- fencing it made bulk push Python-only for no
// reason, leaving the other three languages with per-photon calls at ~1.13us
// each (BUGS 2026-08-11).
#ifdef SWIGPYTHON
    %pythoncode %{
    @property
    def histogram(self):
        import numpy as np
        nc = self.n_channels()
        nb = self.n_bins()
        return np.asarray(self.get_histogram(), dtype=float).reshape(nc, nb)

    def push_np(self, microtimes, channels=None):
        """Adds a chunk of photons in one call, each with the weight 1.

        `microtimes` are the micro times of the photons (micro time channels)
        and `channels` the channel of every photon (0 to n_channels() - 1), as
        any array-like; they are converted to uint16 and int32. Without
        `channels` every photon goes to channel 0. A photon with a channel or a
        micro time outside the histogram is ignored.
        """
        import numpy as np
        mt = np.ascontiguousarray(microtimes, dtype=np.uint16)
        ch = (np.empty(0, dtype=np.int32) if channels is None
              else np.ascontiguousarray(channels, dtype=np.int32))
        self.push_arrays(mt, ch)
    %}
#endif
}

%feature("docstring") tttrlib::StreamingPhasor::push_arrays "
Adds a chunk of photons to the phasor in one call, each with the weight 1.

push_np does the same and converts any array-like first.

Parameters
----------
* `st_microtimes` :
    micro times of the photons (micro time channels); numpy array of uint16
";

%extend tttrlib::StreamingPhasor {
    void push_arrays(unsigned short* st_microtimes, int st_n_microtimes) {
        $self->push_photons(
            reinterpret_cast<const uint16_t*>(st_microtimes), st_n_microtimes);
    }

// Only the %pythoncode below is Python-only. push_arrays above is portable
// C++ over the IN_ARRAY1 typemaps, which rarrays.i/jarrays.i/jsarrays.i all
// implement for these types -- fencing it made bulk push Python-only for no
// reason, leaving the other three languages with per-photon calls at ~1.13us
// each (BUGS 2026-08-11).
#ifdef SWIGPYTHON
    %pythoncode %{
    @property
    def phasor(self):
        return self.get_phasor()

    def push_np(self, microtimes):
        """Adds a chunk of photons to the phasor in one call, each with the weight 1.

        `microtimes` are the micro times of the photons (micro time channels),
        as any array-like; they are converted to uint16.
        """
        import numpy as np
        self.push_arrays(np.ascontiguousarray(microtimes, dtype=np.uint16))
    %}
#endif
}

%feature("docstring") tttrlib::StreamingIntensityTrace::push_arrays "
Adds a chunk of photons to the trace in one call.

The arrays hold one value per photon. A photon older than the oldest bin that is
kept raises an error, and so does a weight array of another length than the macro
times. push_np does the same and converts any array-like first.

Parameters
----------
* `st_macro_times` :
    macro times of the photons (clock ticks); numpy array of uint64
* `st_weights` :
    value that each photon adds to its bin; numpy array of float64. An empty array
    means 1 for every photon: the bins hold photon counts
";

%extend tttrlib::StreamingIntensityTrace {
    // `st_n_weights == 0` counts photons, which is what the batch
    // compute_intensity_trace does.
    void push_arrays(
        unsigned long long* st_macro_times, int st_n_macro_times,
        double* st_weights, int st_n_weights
    ) {
        if (st_n_weights != 0 && st_n_weights != st_n_macro_times)
            throw std::invalid_argument("push_arrays: weights and macro times differ in length");
        $self->push_photons(
            reinterpret_cast<const uint64_t*>(st_macro_times),
            st_n_weights ? st_weights : nullptr,
            st_n_macro_times);
    }

// Only the %pythoncode below is Python-only. push_arrays above is portable
// C++ over the IN_ARRAY1 typemaps, which rarrays.i/jarrays.i/jsarrays.i all
// implement for these types -- fencing it made bulk push Python-only for no
// reason, leaving the other three languages with per-photon calls at ~1.13us
// each (BUGS 2026-08-11).
#ifdef SWIGPYTHON
    %pythoncode %{
    @property
    def y(self):
        import numpy as np
        return np.asarray(self.counts(), dtype=float)

    @property
    def x(self):
        """Bin-start times of the retained bins, in seconds."""
        import numpy as np
        return np.asarray(self.get_time_axis(), dtype=float)

    def push_np(self, macro_times, weights=None):
        """Adds a chunk of photons to the trace in one call.

        `macro_times` are the macro times of the photons (clock ticks) and
        `weights` the value each photon adds to its bin, as any array-like; they
        are converted to uint64 and float64. Without `weights` every photon adds
        1 and the bins hold photon counts. A photon older than the oldest bin
        that is kept raises an error.
        """
        import numpy as np
        mt = np.ascontiguousarray(macro_times, dtype=np.uint64)
        w = (np.empty(0, dtype=float) if weights is None
             else np.ascontiguousarray(weights, dtype=float))
        self.push_arrays(mt, w)

    def __repr__(self):
        return (f"StreamingIntensityTrace(bin_width={self.bin_width():.3e} s, "
                f"bins={self.n_bins()}, photons={self.photon_count()})")
    %}
#endif
}

%feature("docstring") tttrlib::StreamingBurstAnalyzer::push_arrays "
Feeds a chunk of photons in one call.

The three arrays hold one value per photon. The macro times must not decrease, also
not from one chunk to the next. An array of another length than the macro times
raises an error. push_np does the same and converts any array-like first.

Parameters
----------
* `st_macro_times` :
    macro times (clock ticks); numpy array of uint64
* `st_microtimes` :
    micro times (micro time channels); numpy array of uint16. An empty array means
    micro time 0 for every photon
* `st_channels` :
    routing channels; numpy array of int32. An empty array means routing channel 0
    for every photon
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::set_block_search_named "
Searches the stream in blocks with a registered burst search, in place of the sliding window.

The Python method set_block_search calls this with a dictionary of parameters. The
photons are searched block by block, each block together with the photons of the
context before and after it. A burst still needs the minimum number of photons of
set_search; the window rule of set_search is not used. Call it before the first
photon. An unknown search or parameter raises an error.

Parameters
----------
* `algorithm` :
    name of the search: 'sliding_window', 'maxtree', 'bayesian_blocks' or 'cusum_sprt'
* `names` :
    names of the parameters of the search (list of strings)
* `values` :
    values of the parameters, in the order of names and of the same length
* `block` :
    length of a block (seconds), larger than 0
* `context` :
    length of the context on both sides of a block (seconds), 0 or larger
";

%extend tttrlib::StreamingBurstAnalyzer {
    // One chunk, one call. `st_n_microtimes == 0` means micro time 0 and
    // `st_n_channels == 0` means routing channel 0 for every photon.
    void push_arrays(
        unsigned long long* st_macro_times, int st_n_macro_times,
        unsigned short* st_microtimes, int st_n_microtimes,
        int* st_channels, int st_n_channels
    ) {
        if (st_n_microtimes != 0 && st_n_microtimes != st_n_macro_times)
            throw std::invalid_argument("push_arrays: micro times and macro times differ in length");
        if (st_n_channels != 0 && st_n_channels != st_n_macro_times)
            throw std::invalid_argument("push_arrays: channels and macro times differ in length");
        $self->push_photons(
            reinterpret_cast<const uint64_t*>(st_macro_times),
            st_n_microtimes ? reinterpret_cast<const uint16_t*>(st_microtimes) : nullptr,
            st_n_channels ? st_channels : nullptr,
            st_n_macro_times);
    }

    // A registered search by name, its parameters as two lists of equal length.
    void set_block_search_named(const std::string& algorithm,
                                const std::vector<std::string>& names,
                                const std::vector<double>& values,
                                double block, double context) {
        if (names.size() != values.size())
            throw std::invalid_argument("set_block_search: names and values differ in length");
        std::map<std::string, double> p;
        for (size_t i = 0; i < names.size(); ++i) p[names[i]] = values[i];
        tttrlib::check_burst_search_on_times(algorithm, p);
        const double dt = $self->macro_time_resolution();
        $self->set_block_search([=](const std::vector<int64_t>& times) {
            return tttrlib::burst_search_on_times(algorithm, p, times, dt);
        }, block, context);
    }

#ifdef SWIGPYTHON
    %pythoncode %{
    #: the searches a live analysis can run (`from_setup(search=...)`)
    SEARCHES = ("sliding_window", "maxtree", "bayesian_blocks", "cusum_sprt")

    def set_block_search(self, algorithm, parameters=None, block=0.5, context=0.25):
        """Search the stream in blocks of `block` seconds with a registered search.

        `algorithm` and `parameters` are those of `TTTR.burst_search_by_name`
        (one of :attr:`SEARCHES`). Each block is searched together with `context`
        seconds of photons on both sides, so a burst shows at most block +
        context after it was measured. The minimum photons of `set_search`
        still apply; its window rule does not.
        """
        p = dict(parameters or {})
        self.set_block_search_named(str(algorithm), [str(k) for k in p],
                                    [float(v) for v in p.values()], float(block), float(context))

    PRESETS = ("single_color", "two_color", "pie", "alex", "mfd", "three_color_pie")

    def push_np(self, macro_times, micro_times=None, channels=None):
        """Push a whole chunk of photons in one call into C++."""
        import numpy as np
        mt = np.ascontiguousarray(macro_times, dtype=np.uint64)
        mi = (np.empty(0, dtype=np.uint16) if micro_times is None
              else np.ascontiguousarray(micro_times, dtype=np.uint16))
        ch = (np.empty(0, dtype=np.int32) if channels is None
              else np.ascontiguousarray(channels, dtype=np.int32))
        self.push_arrays(mt, mi, ch)

    @classmethod
    def from_setup(cls, setup, preset="pie", *, min_photons=20, window_photons=10,
                   window_time=5e-4, macro_time_resolution=None, micro_time_resolution=None,
                   donor="green", acceptor="red", prompt="prompt", delay="delayed",
                   colors=("blue", "green", "red"), factors=None, subtract_background=False,
                   alex_period=None, alex_windows=None, search_channels=None,
                   histograms=True, trace=None, decays=None, photon_mle=None,
                   search="sliding_window", search_parameters=None, block=(0.5, 0.25)):
        """An analyzer configured from a ChiSurf/CMC channel definition.

        `setup` is the shared detector-setup dict: ``detectors`` (name ->
        ``chs``, optional ``micro_time_ranges``, ``g_factor``/``l1``/``l2``),
        ``windows`` (name -> [lo, hi] micro-time channels), ``tttr_reading``
        (``macro_time_resolution`` in ns and ``micro_time_resolution`` in ps, as
        the detector-setup editors write them -- ``micro_time_resolution_unit``
        ``"ns"`` overrides the latter; used when the arguments are None), and
        setup-level ``g_factor``/``l1``/``l2``.

        `preset` chooses the streams, quantities and histograms:

        * ``single_color`` -- every detector; histograms of photons and duration.
        * ``two_color`` -- donor and acceptor detectors without alternation:
          ``Proximity Ratio`` = acceptor / (donor + acceptor).
        * ``pie`` -- prompt/delay micro-time windows: ``Proximity Ratio``
          (DA / (DD + DA)) and ``Stoichiometry`` ((DD + DA) / (DD + DA + AA));
          with `factors` also ``FRET Efficiency`` / ``Stoichiometry
          (corrected)``; the E-S histogram.
        * ``alex`` -- as ``pie``, with the excitation separated by the
          macro-time phase of an alternation period: `alex_period` [s] and
          `alex_windows` ``{prompt: (lo, hi), delay: (lo, hi)}`` in seconds of
          the period (default: the first and second half).
        * ``mfd`` -- polarization-resolved detectors ``<colour>_par`` /
          ``<colour>_perp``: per colour ``r Experimental (<colour>)``
          (``r Scatter (<colour>)`` with background subtraction), the
          proximity ratio over the donor/acceptor colours, and mean micro times;
          in prompt streams when the setup has a `prompt` window.
        * ``three_color_pie`` -- `colors` (blue, green, red) as detectors and as
          excitation windows of the same names: proximity ratios
          ``Proximity Ratio (BG)``, ``(BR)``, ``(GR)`` and stoichiometries
          ``Stoichiometry (BG)``, ``(GR)``.

        `photon_mle` maps detector names to PhotonMLE configuration dictionaries.
        If omitted, ``setup["photon_mle"]`` is used. Each configuration must
        include a measured IRF and period; no IRF is fabricated.

        `search` is the burst search: ``sliding_window`` (photon by photon, with
        `window_photons` and `window_time`) or another of :attr:`SEARCHES`, run on
        blocks of the stream (`block`: its length and context in seconds, see
        :meth:`set_block_search`) with `search_parameters`; `min_photons` is the
        search's minimum too.

        `factors` is ``{"gamma", "beta", "alpha", "delta"}`` for the corrected
        two-colour E/S; `search_channels` restricts the burst search; `trace`
        is ``(bin_width_s, max_bins)``; `decays` is ``(n_bins, micro_range,
        per_burst)``. `histograms=False` adds none.
        """
        if preset not in cls.PRESETS:
            raise ValueError(f"unknown preset {preset!r}; one of {cls.PRESETS}")
        # the reading routine, in the units the setup editors write (ChannelSetup.py)
        if macro_time_resolution is None:
            macro_time_resolution = setup_macro_time_resolution(setup) or 0.0
        if micro_time_resolution is None:
            micro_time_resolution = setup_micro_time_resolution(setup) or 0.0
        a = cls(float(macro_time_resolution), float(micro_time_resolution))
        detectors = dict(setup.get("detectors") or {})
        for name, d in detectors.items():
            ranges = [int(x) for r in (d.get("micro_time_ranges") or []) for x in r]
            a.add_detector(str(name), [int(c) for c in d.get("chs", [])], ranges)
        windows = dict(setup.get("windows") or {})
        if preset == "alex":
            if not alex_period:
                raise ValueError("preset 'alex' needs alex_period (seconds)")
            ticks = lambda s: int(round(s / macro_time_resolution))
            period = ticks(alex_period)
            aw = alex_windows or {prompt: (0.0, alex_period / 2), delay: (alex_period / 2, alex_period)}
            for name, (lo, hi) in aw.items():
                a.add_phase_window(str(name), period, ticks(lo), ticks(hi))
        else:
            for name, (lo, hi) in windows.items():
                a.add_window(str(name), int(lo), int(hi))
        import json
        configs = setup.get("photon_mle", {}) if photon_mle is None else photon_mle
        if configs is False or configs is None:
            configs = {}
        if not isinstance(configs, dict):
            raise ValueError("photon_mle must map detector names to configurations")
        for name, raw in configs.items():
            if name not in detectors or not isinstance(raw, dict):
                raise ValueError("PhotonMLE configuration needs a known detector and a dictionary")
            cfg = dict(raw)
            det = detectors[name]
            raw_dt = float(micro_time_resolution) * 1e9
            binning = int(cfg.get("binning", 1))
            if raw_dt <= 0 or binning < 1:
                raise ValueError("PhotonMLE needs the device micro-time resolution and a positive binning")
            expected_dt = raw_dt * binning
            if "dt" in cfg and abs(float(cfg["dt"]) - expected_dt) > max(1e-12, expected_dt * 1e-8):
                raise ValueError("PhotonMLE IRF bin width does not match the device and binning")
            cfg.setdefault("dt", expected_dt)
            for key in ("g_factor", "l1", "l2"):
                target = "g" if key == "g_factor" else key
                cfg.setdefault(target, float(det.get(key, setup.get(key, 1.0 if key == "g_factor" else 0.0))))
            a.add_photon_mle(str(name), json.dumps(cfg))
        a._photon_mle_status = "active" if configs else "awaiting_irf"
        a.set_search(int(min_photons), int(window_photons), float(window_time))
        if search != "sliding_window":
            p = dict(search_parameters or {})
            p.setdefault("min_photons" if search == "cusum_sprt" else "L", int(min_photons))
            a.set_block_search(search, p, float(block[0]), float(block[1]))
        elif search_parameters:
            raise ValueError("the sliding window takes min_photons, window_photons and window_time")
        if search_channels is not None:
            a.set_search_channels([int(c) for c in search_channels])
        bg = bool(subtract_background)
        hists = []

        if preset == "single_color":
            hists += [("Number of Photons", 50, 0, 500), ("Duration (ms)", 50, 0.0, 10.0)]
        elif preset == "two_color":
            a.add_ratio("Proximity Ratio", [acceptor], [donor, acceptor], bg)
            hists += [("Proximity Ratio", 50, -0.1, 1.1)]
        elif preset in ("pie", "alex"):
            dd, da, aa = f"{prompt} {donor}", f"{prompt} {acceptor}", f"{delay} {acceptor}"
            a.add_ratio("Proximity Ratio", [da], [dd, da], bg)
            a.add_ratio("Stoichiometry", [dd, da], [dd, da, aa], bg)
            hists += [("Proximity Ratio", 50, -0.1, 1.1, "Stoichiometry", 50, -0.1, 1.1)]
            if factors is not None:
                f = {"gamma": 1.0, "beta": 1.0, "alpha": 0.0, "delta": 0.0}
                f.update(factors)
                a.add_corrected_fret("FRET Efficiency", "Stoichiometry (corrected)", dd, da, aa,
                                     f["gamma"], f["beta"], f["alpha"], f["delta"], bg)
                hists += [("FRET Efficiency", 50, -0.1, 1.1, "Stoichiometry (corrected)", 50, -0.1, 1.1)]
        elif preset == "mfd":
            pre = (prompt + " ") if prompt in windows else ""
            colours = [n[:-4] for n in detectors if n.endswith("_par") and n[:-4] + "_perp" in detectors]
            if not colours:
                raise ValueError("preset 'mfd' needs <colour>_par / <colour>_perp detectors")
            def pol(c, key, default):
                d = detectors.get(c + "_par") or {}
                return float(d.get(key, setup.get(key, default)))
            for c in colours:
                par, perp = pre + c + "_par", pre + c + "_perp"
                g, l1, l2 = pol(c, "g_factor", 1.0), pol(c, "l1", 0.0), pol(c, "l2", 0.0)
                a.add_anisotropy(f"r Experimental ({c})", par, perp, g, l1, l2, False)
                if bg:
                    a.add_anisotropy(f"r Scatter ({c})", par, perp, g, l1, l2, True)
                if pre:   # without windows the table already has the detector's mean micro time
                    a.add_mean_microtime(f"Mean Microtime ({pre.strip()} {c}_par) (ns)", par)
                hists += [(f"r Experimental ({c})", 50, -0.2, 0.6)]
            if donor in colours and acceptor in colours:
                don = [pre + donor + "_par", pre + donor + "_perp"]
                acc = [pre + acceptor + "_par", pre + acceptor + "_perp"]
                a.add_ratio("Proximity Ratio", acc, don + acc, bg)
                hists += [("Proximity Ratio", 50, -0.1, 1.1, f"r Experimental ({donor})", 40, -0.2, 0.6)]
        elif preset == "three_color_pie":
            b, g, r = colors
            s = lambda w, d: f"{w} {d}"
            a.add_ratio("Proximity Ratio (BG)", [s(b, g)], [s(b, b), s(b, g)], bg)
            a.add_ratio("Proximity Ratio (BR)", [s(b, r)], [s(b, b), s(b, r)], bg)
            a.add_ratio("Proximity Ratio (GR)", [s(g, r)], [s(g, g), s(g, r)], bg)
            a.add_ratio("Stoichiometry (BG)", [s(b, b), s(b, g), s(b, r)],
                        [s(b, b), s(b, g), s(b, r), s(g, g), s(g, r)], bg)
            a.add_ratio("Stoichiometry (GR)", [s(g, g), s(g, r)], [s(g, g), s(g, r), s(r, r)], bg)
            hists += [("Proximity Ratio (GR)", 50, -0.1, 1.1, "Stoichiometry (GR)", 50, -0.1, 1.1),
                      ("Proximity Ratio (BG)", 50, -0.1, 1.1, "Proximity Ratio (BR)", 50, -0.1, 1.1)]
        if histograms:
            for h in hists:
                if len(h) == 4:
                    a.add_histogram(h[0], int(h[1]), float(h[2]), float(h[3]), "", 0, 0.0, 0.0)
                else:
                    a.add_histogram(h[0], int(h[1]), float(h[2]), float(h[3]),
                                    h[4], int(h[5]), float(h[6]), float(h[7]))
        if trace is not None:
            a.set_trace(float(trace[0]), int(trace[1]))
        if decays is not None:
            a.set_decays(int(decays[0]), int(decays[1]), bool(decays[2]) if len(decays) > 2 else False)
        return a

    def histograms(self):
        """{name: {"counts", "x", "x_edges"[, "y", "y_edges"]}}; the name is
        ``x`` or ``"x vs y"``, counts are (nx,) or (nx, ny)."""
        import numpy as np
        out = {}
        for i in range(self.histogram_count()):
            x, y = self.histogram_x(i), self.histogram_y(i)
            counts = np.asarray(self.histogram(i), dtype=float)
            h = {"x": x, "x_edges": np.asarray(self.histogram_x_edges(i), dtype=float)}
            if y:
                h["y"] = y
                h["y_edges"] = np.asarray(self.histogram_y_edges(i), dtype=float)
                counts = counts.reshape(self.histogram_nx(i), self.histogram_ny(i))
            h["counts"] = counts
            out[f"{x} vs {y}" if y else x] = h
        return out

    def snapshot(self):
        """Everything a live view draws (no photon is rescanned): counters,
        per-stream background (cps), histograms, and traces/decays when set."""
        import numpy as np
        streams = list(self.stream_names())
        snap = {
            "revision": int(self.revision()),
            "bursts": int(self.burst_count()),
            "photons": int(self.photon_count()),
            "elapsed_s": float(self.elapsed_seconds()),
            "burst_rate_hz": float(self.burst_rate_hz()),
            "background_cps": {s: float(self.background_rate(s)) for s in streams},
            "histograms": self.histograms(),
        }
        snap["photon_mle_status"] = getattr(self, "_photon_mle_status", "not_configured")
        if self.photon_mle_count() and self.burst_count():
            names = [str(n) for n in self.table_names() if str(n).startswith("PhotonMLE ")]
            snap["photon_mle_latest"] = {n: float(self.last_table_value(n)) for n in names}
        if self.trace_bin_width() > 0:
            snap["trace"] = {
                "bin_width_s": float(self.trace_bin_width()),
                "first_bin": int(self.trace_first_bin()),
                "counts": {s: np.asarray(self.trace(s), dtype=float) for s in streams},
            }
        if self.decay_bins() > 0:
            snap["decays"] = {s: np.asarray(self.decay(s, False), dtype=float) for s in streams}
            snap["burst_decays"] = {s: np.asarray(self.decay(s, True), dtype=float) for s in streams}
        return snap

    _INT_COLUMNS = ("First Photon", "Last Photon", "Number of Photons")

    def table(self):
        """The burst table as {column: numpy array}, in the batch table's names
        and order; photon indices and counts are int64."""
        import numpy as np
        out = {}
        for name in self.table_names():
            col = np.asarray(self.table_column(name), dtype=float)
            if name.startswith(self._INT_COLUMNS) or "(photons)" in name:
                col = col.astype(np.int64)
            out[name] = col
        return out

    def __repr__(self):
        return (f"StreamingBurstAnalyzer(L={self.min_photons()}, m={self.window_photons()}, "
                f"T={self.window_time():.3g} s, bursts={self.burst_count()}, "
                f"photons={self.photon_count()})")
    %}
#endif
}
