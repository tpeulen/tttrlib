// SPDX-License-Identifier: BSD-3-Clause
//
// The decay fits, as one interface.
//
// This file used to wrap four estimator classes, a data container and a
// per-model JSON helper each, with a Python layer on top that re-implemented the
// same call once per model. All of that is gone: a fit is reached through
// `DecayFit2`, built by name, and what its parameters, setup and results mean is
// described in the registry rather than restated in a wrapper.
%{
#include "DecayFitProblem.h"
#include "DecayFitPrior.h"
#include "DecayFitContext.h"
#include "DecayFit.h"
#include "DecayFit23.h"   // for the raw model curve exposed below
#include "DecayFitModel.h"
#include "DecayFitNExp.h"
#include "DecayFitDFA.h"
#include <nlohmann/json.hpp>
#include <algorithm>
#include <cstdlib>
#include <cstring>
using json = nlohmann::json;
%}

%include <std_string.i>
%include <std_vector.i>
#ifdef SWIGJAVASCRIPT
// SWIG 4.2 ships no shared_ptr library for the Node-API backend; misc_types.i
// has already pulled in ext/js/js_shared_ptr.i, which supplies it.
#else
%include <std_shared_ptr.i>
#endif

// std::vector<std::string> is what the registry-driven name helpers return.
%template(VectorString) std::vector<std::string>;

// VectorInt32 (the link vector) and VectorDouble are already instantiated in
// misc_types.i; re-instantiating here would only shadow them.

// Member vectors must be returned BY VALUE, not by pointer into the object.
//
// Without this, `fit.fit(...).parameters[0]` segfaults: SWIG hands back a
// pointer to the member of a temporary that Python frees before the subscript
// runs. It only appears to work when the result is bound to a variable first,
// which makes it a trap that hides during development and crashes in a
// one-liner. %naturalvar gives these members copy semantics, which is also what
// a caller in any of the four languages expects of a field access.
%naturalvar DecayFitOutcome::parameters;
%naturalvar DecayFitOutcome::results;
%naturalvar DecayFitBatchOutcome::parameters;
%naturalvar DecayFitBatchOutcome::results;
%naturalvar DecayFitBatchOutcome::objective;
%naturalvar DecayFitProblem::data;
%naturalvar DecayFitProblem::irf;
%naturalvar DecayFitProblem::background;
%naturalvar DecayFitProblem::model;
%naturalvar DecayFitProblem::setup;
%naturalvar DecayFitConstraints::link;

%shared_ptr(DecayFitPrior)
%shared_ptr(UniformPrior)
%shared_ptr(NormalPrior)
%shared_ptr(TruncatedNormalPrior)
%shared_ptr(HalfNormalPrior)
%shared_ptr(LogNormalPrior)
%shared_ptr(ExponentialPrior)
%shared_ptr(GammaPrior)
%shared_ptr(BetaPrior)
%shared_ptr(ProductPrior)
// ProductPrior's constructor takes a vector of shared prior pointers; the
// %template is what lets a Python list of priors (or a VectorDecayFitPrior)
// reach it -- without it the class was not constructible from Python
// (found by the A/B 2026-08-17). Same pattern as VectorChannelPtr in HMM.i.
%template(VectorDecayFitPrior) std::vector<std::shared_ptr<DecayFitPrior>>;

// The abstract model and the raw factory stay out of the bindings: `DecayFit2`
// owns one and gives every language the same plain object, so no binding has to
// be taught shared-pointer-to-const-abstract-base.
%ignore make_decay_fit;
%ignore register_decay_fit;
%ignore DecayFitModel;
%ignore fit_batch;
%ignore fit_with_priors;
%ignore DecayFitLinkMap;

%feature("docstring") DecayFitProblem::get_json "
Gives the description of the problem as JSON text, without its arrays.

Returns
-------
JSON text with the keys n_channels, n_bins, dt, fit_start, fit_stop, setup (the
list of setup values) and n_patterns. Data, IRF, background, patterns and model
are not in it.
";

%feature("docstring") DecayFitProblem::set_json "
Sets the description of the problem from JSON text as get_json gives it.

The keys n_channels, n_bins, dt, fit_start, fit_stop and setup are read; a key
that is missing leaves its value as it is. The arrays data, irf, background and
model keep their length: set them to fit the new n_channels and n_bins.

Parameters
----------
* `payload` :
    JSON text of one object; text that is not JSON raises an error
";

%feature("docstring") DecayFitConstraints::get_json "
Gives the constraints as JSON text: the link vector and the priors.

Returns
-------
JSON text with the keys link (one integer per parameter: negative fixed, 0 free,
above 0 the number of the group it is linked in) and priors (one entry per prior
slot: the state of the prior, or null). set_json reads the same text.
";

%feature("docstring") DecayFitConstraints::set_json "
Replaces the constraints by those of a JSON text as get_json gives it.

Link vector and priors from before are dropped. A missing key link leaves all
parameters free, a missing key priors leaves them without priors.

Parameters
----------
* `payload` :
    JSON text of one object with the keys link and priors; text that is not JSON,
    or a prior of an unknown kind, raises an error
";

%feature("docstring") DecayFitConstraints::set_prior_json "
Sets the prior of one parameter from the JSON state of a prior.

The list of priors is made longer if it is shorter than slot + 1; the added
entries are without prior.

Parameters
----------
* `slot` :
    number of the parameter in the parameter vector, counted from 0. A negative
    number does nothing
* `payload` :
    JSON text of the prior: the key kind (one of DecayFitPrior.kinds()) and the
    numbers of that kind, as DecayFitPrior.get_json() gives it. The text null
    removes the prior of the slot
";

%feature("docstring") DecayFitPrior::get_json "
Gives the state of the prior as JSON text.

Returns
-------
JSON text of one object: the key kind and the numbers of the distribution, for
a normal prior kind, mu and sigma. from_json_string builds the prior again.
";

%feature("docstring") DecayFitPrior::from_json_string "
Builds a prior from its JSON state, as get_json gives it.

Parameters
----------
* `payload` :
    JSON text of one object with the key kind (one of DecayFitPrior.kinds()) and
    the numbers of that kind; a number that is missing takes the default of the
    kind. An unknown kind, the kind callable, or an object without kind raises
    an error

Returns
-------
the prior; None for the text null
";

%include "DecayFitProblem.h"
%include "DecayFitPrior.h"
%include "DecayFitModel.h"
%include "DecayFitNExp.i"

%extend DecayFitProblem {
    /*! The problem's scalar description as JSON — a provenance record. */
    std::string get_json() const {
        return $self->to_json().dump();
    }
    void set_json(const std::string& payload) {
        $self->from_json(json::parse(payload));
    }
}

%extend DecayFitConstraints {
    /*! Link vector and priors as JSON, round-trippable. */
    std::string get_json() const {
        return $self->to_json().dump();
    }
    void set_json(const std::string& payload) {
        *$self = DecayFitConstraints::from_json(json::parse(payload));
    }
    /*!
     * Attach a prior from the same `kind`/state payload the Python prior classes
     * serialise to, so a prior crosses the boundary losslessly in either
     * direction rather than being rebuilt by hand on each side.
     */
    void set_prior_json(int slot, const std::string& payload) {
        if (slot < 0) return;
        if ($self->priors.size() <= (size_t) slot) $self->priors.resize(slot + 1);
        $self->priors[slot] = DecayFitPrior::from_json(json::parse(payload));
    }
}

%extend DecayFitPrior {
    /*! The prior's `kind` and parameters, as JSON. */
    std::string get_json() const {
        return $self->to_json().dump();
    }
    /*! Build a prior from its JSON state (the inverse of `get_json`): any
     *  built-in kind, or one a drop-in plugin contributed. */
    static std::shared_ptr<DecayFitPrior> from_json_string(const std::string& payload) {
        return DecayFitPrior::from_json(json::parse(payload));
    }
}

// Raw model curve at given parameters, with no reference to any data.
//
// `DecayFit2::evaluate` cannot serve this purpose: fit23 profiles the model's
// amplitude against the observed counts, so evaluating against empty data gives
// an identically zero curve. Simulation needs the un-normalised curve, so the
// kernel's model function is exposed directly. Kept because a capability with no
// replacement should not disappear in a refactor.
%apply (double* INPLACE_ARRAY1, int DIM1) {
    (double* param, int n_param),
    (double* irf, int n_irf),
    (double* bg, int n_bg),
    (double* corrections, int n_corrections),
    (double* model, int n_model)
}

%feature("docstring") decay_fit23_model_curve "
Compute the model decay of fit23 for given parameters, without data.

The model has one fluorescence lifetime tau and one rotational correlation time rho
and is seen by the detectors VV and VH:
VV(t) = exp(-t/tau) + r0 (2 - 3 l1) exp(-t/tau - t/rho),
VH(t) = [exp(-t/tau) - r0 (1 - 3 l2) exp(-t/tau - t/rho)] / g.
Each decay is convolved with its instrument response, with the light of the earlier
excitation pulses added. The two decays together are scaled to the sum 1 - gamma, and
gamma times the background pattern is added. If the convolved decays sum to zero or
less, the result is gamma times the background pattern.

All arrays must be float64 NumPy arrays; `model` is changed in place.

Parameters
----------
* `param` :
    at least 4 values: tau, the fluorescence lifetime (in the unit of dt); gamma, the
    fraction of background, limited to 0 ... 0.999; r0, the fundamental anisotropy;
    rho, the rotational correlation time (in the unit of dt)
* `irf` :
    instrument response, 2 n values: n channels of VV, then n channels of VH
* `bg` :
    background pattern in the same layout, at least as long as irf. It is used as
    given: with the sum 1, gamma is the fraction of background counts
* `dt` :
    width of a micro time channel (in the unit of tau, for example nanoseconds)
* `corrections` :
    at least 5 values: the excitation period (in the unit of dt); the factor g; the
    mixing factors l1 and l2; convolution_stop, the last channel of the response
    that is read (channels)
* `model` :
    receives the model, at least as long as irf: n values of VV, then n values of VH

Raises ValueError when param has fewer than 4 values, corrections fewer than 5, irf
fewer than 2, or bg or model fewer than irf.
";
%inline %{
/*!
 * \brief Evaluate the fit23 model into \p model.
 *
 * \param param `[tau, gamma, r0, rho]`.
 * \param irf Instrument response, `2 * n_bins` (parallel then perpendicular).
 * \param bg Background pattern, same layout.
 * \param dt Micro-time bin width.
 * \param corrections `[period, g, l1, l2, convolution_stop]`.
 * \param model Output, same length as \p irf.
 */
void decay_fit23_model_curve(
        double* param, int n_param,
        double* irf, int n_irf,
        double* bg, int n_bg,
        double dt,
        double* corrections, int n_corrections,
        double* model, int n_model) {
    if (n_param < 4 || n_corrections < 5 || n_irf < 2 || n_bg < n_irf ||
        n_model < n_irf) {
        throw std::invalid_argument(
            "decay_fit23_model_curve: param needs 4 values, corrections 5, and "
            "bg/model must be at least as long as irf");
    }
    // Parameters go straight to the model, exactly as the previous binding did.
    // `correct_input` must NOT be applied here: it re-derives rho from the
    // integrated signals, which are not defined outside a fit, and the caller of
    // a model function is asking for the curve at the parameters it supplied.
    DecayFit23::modelf(param, irf, bg, n_irf / 2, dt, corrections, model);
}
%}

// The donor(x)FRET(x)anisotropy kernel. Exposed as plain functions so the
// physics can be tested on its own — against a direct periodic sum, against the
// closed-form anisotropy — without constructing a fit around it.
//
// ---------------------------------------------------------------------------
// These cross as NumPy buffers, and they used to cross as VectorDouble
// ---------------------------------------------------------------------------
// The default `std::vector<double>` typemaps convert through the Python
// sequence protocol, one boxed float per element each way, so the wrapper set
// the runtime of every call. Measured before the change (arm64, best of 200,
// recursive backend, one rate):
//
//   n_bins   list in    ndarray in
//       64    3.00 us      5.58 us
//      512   12.17 us     26.42 us
//     4096   85.50 us    192.92 us
//    16384  326.00 us    761.96 us
//
// Note which column is worse. Passing a NumPy array — the obvious thing to do,
// and what every caller in this repository does — was *twice* the cost of
// passing a list, because unboxing a NumPy scalar per element is more work than
// unboxing a float. The natural call was the slow one.
//
// The example this kernel exists to justify makes the point: it timed the two
// convolution backends with `irf.tolist()` inside the timing loop, so its
// "recursion vs transform" figure was substantially a measurement of this
// wrapper. See okf/bindings/marshalling-cost.md and PERF.md.
//
// The Python call is unchanged — same names, same order, and a list still works
// because a NumPy input typemap accepts any sequence. What changes is that an
// ndarray is now passed by pointer, and the return is an ndarray rather than a
// VectorDouble proxy.
// These typemaps are NOT Python-only, which is worth stating because it is easy
// to assume otherwise. `ext/r/rarrays.i`, `ext/java/jarrays.i` and
// `ext/js/jsarrays.i` implement the same `IN_ARRAY*` / `INPLACE_ARRAY*` /
// `ARGOUTVIEW(M)_ARRAY*` names against R vectors, Java arrays and JS
// TypedArrays, precisely so one %apply line serves all four languages. Verified
// by generating the R wrapper: `dfa_convolve(rates, weights, irf, n_bins,
// shift_bins, method)` takes plain R numeric vectors. So this conversion makes
// the call cheaper everywhere, not just in Python — no per-language surface,
// and no `#ifdef SWIGPYTHON`.

%clear (double* irf, int n_irf);

%apply (double* IN_ARRAY1, int DIM1) {
    (double* rates, int n_rates),
    (double* weights, int n_weights),
    (double* irf, int n_irf),
    (double* kd, int n_kd), (double* pd, int n_pd),
    (double* kf, int n_kf), (double* pf, int n_pf),
    (double* ka, int n_ka), (double* pa, int n_pa)
}
%apply (double** ARGOUTVIEWM_ARRAY1, int* DIM1) {(double** out, int* n_out)}

%{
// ARGOUTVIEWM hands ownership to NumPy and frees with free(), so the copy out
// of the std::vector has to be malloc'd rather than new'd.
static void dfa_mem_out(const std::vector<double>& v, double** out, int* n_out) {
    double* p = (double*) std::malloc(std::max<size_t>(v.size(), 1) * sizeof(double));
    if (p != nullptr && !v.empty())
        std::memcpy(p, v.data(), v.size() * sizeof(double));
    *out = p;
    *n_out = (int) v.size();
}

// A borrowed NumPy buffer as the vector the dfa:: signatures take. This is a
// memcpy-rate copy inside C++ (~0.5 ns/element); what it avoids is the
// Python-side conversion, which boxes one object per element.
static inline std::vector<double> dfa_mem_in(const double* p, int n) {
    return (p == nullptr || n <= 0) ? std::vector<double>()
                                    : std::vector<double>(p, p + n);
}
%}

%feature("docstring") dfa_periodic_decay "
The decay of a sum of exponentials under periodic excitation, without instrument
response.

Bin i of the result is the sum over all rates of
weight * exp(-rate * i) / (1 - exp(-rate * n_bins)):
the decay after one pulse plus what all earlier pulses left, for a period of n_bins
bins. A rate of 0 or less adds its weight to every bin.

Parameters
----------
* `rates` :
    decay rates per bin, that is (bin width) / (lifetime); float64 array or list
* `weights` :
    amplitude of each rate; same length as rates
* `n_bins` :
    number of bins of one excitation period (bins)

Returns
-------
float64 array of n_bins values.

Raises ValueError when rates and weights differ in length, when no rate is given or
when n_bins is 0.
";

%feature("docstring") dfa_vv_vh_decay "
The decays that the detectors VV and VH see for a donor with FRET and rotation, under
periodic excitation and without instrument response.

Every donor rate is combined with every FRET rate and every depolarisation rate:
f(t) = sum of pd pf exp(-(kd + kf) t) and
fr(t) = sum of pd pf pa exp(-(kd + kf + ka) t), with t in bins.
Both include what all earlier pulses left, for a period of n_bins bins (see
dfa_periodic_decay). Then VV = f + 2 r0 fr and VH = g (f - r0 fr).
One FRET rate of 0 with the weight 1 gives the decay of the donor alone.

Parameters
----------
* `kd` :
    decay rates of the donor per bin, that is (bin width) / (lifetime); float64 array
    or list
* `pd` :
    weight of each donor rate; same length as kd
* `kf` :
    FRET rates per bin
* `pf` :
    weight of each FRET rate; same length as kf
* `ka` :
    depolarisation rates per bin, that is (bin width) / (rotational correlation time)
* `pa` :
    weight of each depolarisation rate; same length as ka
* `r0` :
    fundamental anisotropy
* `g` :
    factor on the VH decay: the detection efficiency of VH relative to VV
* `n_bins` :
    number of bins of one excitation period (bins); the length of each decay

Returns
-------
float64 array of 2 * n_bins values: the VV decay, then the VH decay.

Raises ValueError when rates and their weights differ in length, when one of the three
sets of rates is empty or when n_bins is 0.
";

%feature("docstring") dfa_convolve "
A sum of exponentials under periodic excitation, convolved with the instrument
response.

The first n_bins values of `irf` are used. Values below 0 are set to 0 and the response
is scaled to the sum 1. With `shift_bins` other than 0 the response is then moved by
that many bins; a part that leaves the period at one end comes back at the other end.
The two methods give the same decay up to the error of the binning, which is small
when a lifetime spans many bins.

Parameters
----------
* `rates` :
    decay rates per bin, that is (bin width) / (lifetime), above 0; float64 array or
    list
* `weights` :
    amplitude of each rate; same length as rates
* `irf` :
    instrument response, at least n_bins values
* `n_bins` :
    number of bins of one excitation period (bins); the length of the result
* `shift_bins` :
    shift of the response (bins). It may be a fraction of a bin. A positive value
    moves the response to later bins
* `method` :
    0: convolution in time with the trapezoid rule. 1: product of the Fourier
    spectra. Every other value counts as 0

Returns
-------
float64 array of n_bins values.

Raises ValueError when rates and weights differ in length, when no rate is given or
when irf has fewer than n_bins values.
";

%feature("docstring") dfa_vv_vh_convolved "
The decays that the detectors VV and VH see for a donor with FRET and rotation,
convolved with the instrument response.

f and fr of dfa_vv_vh_decay are each convolved with the response as dfa_convolve does
it. Then VV = f + 2 r0 fr and VH = g (f - r0 fr). VV and VH get the same response.

Parameters
----------
* `kd` :
    decay rates of the donor per bin, that is (bin width) / (lifetime); float64 array
    or list
* `pd` :
    weight of each donor rate; same length as kd
* `kf` :
    FRET rates per bin
* `pf` :
    weight of each FRET rate; same length as kf
* `ka` :
    depolarisation rates per bin, that is (bin width) / (rotational correlation time)
* `pa` :
    weight of each depolarisation rate; same length as ka
* `r0` :
    fundamental anisotropy
* `g` :
    factor on the VH decay: the detection efficiency of VH relative to VV
* `irf` :
    instrument response, at least n_bins values; used as dfa_convolve describes
* `n_bins` :
    number of bins of one excitation period (bins); the length of each decay
* `shift_bins` :
    shift of the response (bins); may be a fraction; a positive value moves the
    response to later bins
* `method` :
    0: convolution in time with the trapezoid rule. 1: product of the Fourier
    spectra. Every other value counts as 0

Returns
-------
float64 array of 2 * n_bins values: the VV decay, then the VH decay.

Raises ValueError when rates and their weights differ in length, when one of the three
sets of rates is empty or when irf has fewer than n_bins values.
";

%feature("docstring") dfa_convolved_decay "
A sum of exponentials under periodic excitation, convolved with the instrument
response by the plain product of the Fourier spectra.

The first n_bins values of `irf` are used, values below 0 are set to 0, the response is
scaled to the sum 1 and moved by `shift_bins`. The decay of dfa_periodic_decay is then
convolved with it around the period:
result[i] = sum over j of response[j] * decay[(i - j) modulo n_bins].
dfa_convolve counts the first bin of the decay after a pulse by one half (trapezoid
rule), so its values differ from these.

Parameters
----------
* `rates` :
    decay rates per bin, that is (bin width) / (lifetime); float64 array or list
* `weights` :
    amplitude of each rate; same length as rates
* `irf` :
    instrument response, at least n_bins values
* `n_bins` :
    number of bins of one excitation period (bins); the length of the result
* `shift_bins` :
    shift of the response (bins); may be a fraction; a positive value moves the
    response to later bins

Returns
-------
float64 array of n_bins values.

Raises ValueError when rates and weights differ in length, when no rate is given or
when irf has fewer than n_bins values.
";

%inline %{
/*! VV/VH decay of a donor(x)FRET(x)anisotropy rate spectrum; see DecayFitDFA.h. */
void dfa_vv_vh_decay(
        double* kd, int n_kd, double* pd, int n_pd,
        double* kf, int n_kf, double* pf, int n_pf,
        double* ka, int n_ka, double* pa, int n_pa,
        double r0, double g, int n_bins,
        double** out, int* n_out) {
    std::vector<double> vv, vh;
    dfa::vv_vh_decay(dfa_mem_in(kd, n_kd), dfa_mem_in(pd, n_pd),
                     dfa_mem_in(kf, n_kf), dfa_mem_in(pf, n_pf),
                     dfa_mem_in(ka, n_ka), dfa_mem_in(pa, n_pa),
                     r0, g, (std::size_t) n_bins, vv, vh);
    vv.insert(vv.end(), vh.begin(), vh.end());   // returned in VV|VH layout
    dfa_mem_out(vv, out, n_out);
}

/*! One periodic multiexponential decay, from the closed form. */
void dfa_periodic_decay(
        double* rates, int n_rates, double* weights, int n_weights,
        int n_bins, double** out, int* n_out) {
    std::vector<std::complex<double>> spectrum;
    std::vector<double> decay;
    dfa::periodic_spectrum(dfa_mem_in(rates, n_rates), dfa_mem_in(weights, n_weights),
                           (std::size_t) n_bins, spectrum);
    dfa::inverse(spectrum, (std::size_t) n_bins, decay);
    dfa_mem_out(decay, out, n_out);
}

/*!
 * Convolve a periodic multiexponential with the IRF, choosing the backend.
 * method 0 = recursive (default, ~7x faster), 1 = spectral. Both describe the
 * same instrument: the spectral path pre-filters the IRF with the same [1/2,1/2]
 * kernel the recursion's trapezoid rule applies, so they do not sit half a bin
 * apart. See DecayFitDFA.h.
 */
void dfa_convolve(
        double* rates, int n_rates, double* weights, int n_weights,
        double* irf, int n_irf, int n_bins, double shift_bins, int method,
        double** out, int* n_out) {
    std::vector<double> decay;
    dfa::convolve(method == 1 ? dfa::ConvolutionMethod::Spectral
                              : dfa::ConvolutionMethod::Recursive,
                  dfa_mem_in(rates, n_rates), dfa_mem_in(weights, n_weights),
                  dfa_mem_in(irf, n_irf), (std::size_t) n_bins, shift_bins, decay);
    dfa_mem_out(decay, out, n_out);
}

/*! VV/VH decay convolved with the IRF, choosing the backend (0 rec, 1 spectral). */
void dfa_vv_vh_convolved(
        double* kd, int n_kd, double* pd, int n_pd,
        double* kf, int n_kf, double* pf, int n_pf,
        double* ka, int n_ka, double* pa, int n_pa,
        double r0, double g, double* irf, int n_irf,
        int n_bins, double shift_bins, int method,
        double** out, int* n_out) {
    std::vector<double> vv, vh;
    dfa::vv_vh_convolved(method == 1 ? dfa::ConvolutionMethod::Spectral
                                     : dfa::ConvolutionMethod::Recursive,
                         dfa_mem_in(kd, n_kd), dfa_mem_in(pd, n_pd),
                         dfa_mem_in(kf, n_kf), dfa_mem_in(pf, n_pf),
                         dfa_mem_in(ka, n_ka), dfa_mem_in(pa, n_pa),
                         r0, g, dfa_mem_in(irf, n_irf),
                         (std::size_t) n_bins, shift_bins, vv, vh);
    vv.insert(vv.end(), vh.begin(), vh.end());
    dfa_mem_out(vv, out, n_out);
}

/*!
 * A periodic decay convolved with a normalised IRF, the IRF carrying the
 * timeshift. The shift goes on the IRF and not on the decay: a phase ramp is
 * band-limited interpolation and the decay steps at the period boundary, so
 * shifting it rings and goes negative. See DecayFitDFA.h.
 */
void dfa_convolved_decay(
        double* rates, int n_rates, double* weights, int n_weights,
        double* irf, int n_irf, int n_bins, double shift_bins,
        double** out, int* n_out) {
    std::vector<std::complex<double>> si, sd;
    std::vector<double> decay;
    dfa::normalised_spectrum(dfa_mem_in(irf, n_irf), (std::size_t) n_bins, si);
    dfa::apply_timeshift(si, (std::size_t) n_bins, shift_bins);
    dfa::periodic_spectrum(dfa_mem_in(rates, n_rates), dfa_mem_in(weights, n_weights),
                           (std::size_t) n_bins, sd);
    for (std::size_t w = 0; w < si.size(); ++w) sd[w] *= si[w];
    dfa::inverse(sd, (std::size_t) n_bins, decay);
    dfa_mem_out(decay, out, n_out);
}
%}

%clear (double* rates, int n_rates);
%clear (double* weights, int n_weights);
%clear (double* irf, int n_irf);
%clear (double* kd, int n_kd);
%clear (double* pd, int n_pd);
%clear (double* kf, int n_kf);
%clear (double* pf, int n_pf);
%clear (double* ka, int n_ka);
%clear (double* pa, int n_pa);
%clear (double** out, int* n_out);


#ifdef SWIGPYTHON
%pythoncode "./ext/python/DecayFitPython.py"
%pythoncode "./ext/python/FitNExpWrapper.py"
#endif
