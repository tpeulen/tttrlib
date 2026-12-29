// SPDX-License-Identifier: MIT
#ifndef TTTRLIB_FSCONV_H
#define TTTRLIB_FSCONV_H

// Validation: A/B-TESTED 2026-12-29 -- fconv/fconv_per/fconv_per_cs (scalar and SIMD lifetime counts),
//   fconv_ref, the *_time_axis wrapper vs the convolution integral over whole channels in NumPy
//   (np.convolve, no recursion; the shares also by numerical integration) and a brute-force periodic
//   sum (IRF tiled over 40 periods, folded back): 1e-13 abs; sconv vs its trapezoid rule; shift_lamp vs np.interp; rescale* vs the closed
//   formulas; add_pile_up_to_model vs a Coates (1968) transcription (the pulses left before
//   each channel). test/python/decayfit/test_ab_decay_reference.py.
//   A/B-TESTED 2026-09-09 -- fconv_per_cs_jacobian: the value column against fconv_per_cs
//   (7e-16 relative to the peak) and every derivative column, the timeshift's included,
//   against a central difference of the shipped scalar route (3.5e-9 relative, which is the
//   finite difference's accuracy, not the dual's). test/python/decayfit/test_fconv_jacobian.py.
//   Register: okf/testing/algorithm-validation.md

#include <cmath>  /* std::ceil */
#include <numeric> /* std::accumulate */
#include <iostream>
#include <vector>
#include <algorithm> /* std::max */
#include <string.h> /* strcmp */
#include "Dual.h"   /* tttrlib::ad_value, for the AD-templated kernels below */

/* SIMD intrinsics and the runtime-dispatch macros live in info.h; the AVX
 * (x86_64) and NEON (AArch64) kernels in DecayConvolution.cpp are compiled in
 * per target and selected at runtime. No compiler-wide SIMD flag is required
 * here. */


/*!
 * @brief Scale model function to the data (old version)
 *
 * This function rescales the model function (fit) to the data by the number
 * of photons between a start and a stop micro time counting channel. The number
 * of photons between start and stop are counted and the model function is scaled
 * to match the data by area.
 *
 * This rescaling function does not consider the noise in the data when rescaling
 * the model.
 *
 * @param[in,out] fit model function that is scaled (modified in-place)
 * @param[in] decay the experimental data to which the model function is scaled
 * @param[out] scale the scaling parameter (the factor) by which the model
 * function is multiplied.
 * @param[in] start The start micro time channel
 * @param[in] stop The stop micro time channel
 */
void rescale(double *fit, double *decay, double *scale, int start, int stop);


/*!
 * @brief Scale model function to the data (with weights)
 *
 * This function rescales the model function (fit) to the data by the number
 * of photons between a start and a stop micro time counting channel. The number
 * of photons between start and stop are counted and the model function is scaled
 * to match the data by area considering the noise of the data.
 *
 * The scaling factor is computed by:
 *
 * scale = sum(fit*decay/w^2)/sum(fit^2/w^2)
 *
 * @param[in,out] fit model function that is scaled (modified in-place)
 * @param[in] decay the experimental data to which the model function is scaled
 * @param[in] w_sq squared weights of the data.
 * @param[out] scale the scaling parameter (the factor) by which the model
 * function is multiplied.
 * @param[in] start The start micro time channel
 * @param[in] stop The stop micro time channel
 */
void rescale_w(double *fit, double *decay, double *w_sq, double *scale, int start, int stop);


/*!
 * \brief Scale the model function to the data considering weights and background.
 *
 * This function scales the model function (fit) to the data by counting the number
 * of photons between a start and a stop micro time counting channel. The number
 * of photons between start and stop is counted, and the model function is scaled
 * to match the data by area, considering the noise of the data and a constant
 * offset of the data.
 *
 * The scaling parameter (scale) is calculated using the formula:
 * \f$ \text{scale} = \frac{\sum \text{fit} \cdot (\text{decay} - \text{bg}) \cdot (e^2 + 10^{-12})}{\sum \text{fit}^2 \cdot (e^2 + 10^{-12})} \f$
 *
 * where `e` is the third argument: the *inverse* error of each channel (so
 * `e^2` is the weight `1/sigma^2`, and the `1e-12` floor keeps a zero-error
 * channel from vanishing). Callers that hold errors pass `1/sigma`, not
 * `sigma^2` -- the A/B against the closed formula pins this reading.
 *
 * @param[in,out] fit Model function that is scaled (modified in-place).
 * @param[in] decay Experimental data to which the model function is scaled.
 * @param[in] w_sq Inverse errors `e = 1/sigma` of the data (weight = e^2 + 1e-12).
 * @param[in] bg Constant background of the data.
 * @param[out] scale The scaling parameter (the factor) by which the model
 * function is multiplied.
 * @param[in] start The start micro time channel.
 * @param[in] stop The stop micro time channel.
 */
void rescale_w_bg(double *fit, double *decay, double *w_sq, double bg, double *scale, int start, int stop);


/*!
 * @brief Convolve lifetime spectrum with instrument response (fast convolution,
 * low repetition rate)
 *
 * The integral is exact for a response recorded in channels, see
 * exponential_channel_shares().
 *
 * This function computes the convolution of a lifetime spectrum (a set of
 * lifetimes with corresponding amplitudes) with a instrument response function
 * (irf). This function does not consider periodic excitation and is suited for
 * experiments at low repetition rate.
 *
 * @param[out] fit model function. The convoluted decay is written to this array
 * @param[in] x lifetime spectrum (amplitude1, lifetime1, amplitude2, lifetime2, ...)
 * @param[in] lamp instrument response function
 * @param[in] numexp number of fluorescence lifetimes
 * @param[in] start first channel of the result; the channels before it are 0
 * @param[in] stop stop micro time index for convolution.
 * @param[in] dt time difference between two micro time channels
 */
void fconv(double *fit, double *x, double *lamp, int numexp, int start, int stop, double dt=0.05);


/*!
 * @brief Convolve lifetime spectrum with instrument response (fast convolution,
 * SIMD optimized for large lifetime spectra)
 *
 * This function is a modification of fconv for large lifetime spectra. The
 * lifetime spectrum is processed with SIMD intrinsics, several lifetimes at
 * once; spectra whose lifetime count is not a multiple of the register width
 * are zero padded.
 *
 * @deprecated Alias of fconv(). The scalar/SIMD choice is made at runtime
 * inside fconv() itself (AVX+FMA on x86_64, NEON on AArch64, scalar
 * elsewhere), so this name promises a decision the caller does not have.
 * Call fconv(); this shim goes away after one release.
 *
 * The parameters are those of fconv().
 */
void fconv_simd(double *fit, double *x, double *lamp, int numexp, int start, int stop, double dt=0.05);


/*!
 * @brief Convolve lifetime spectrum with instrument response (fast convolution,
 * high repetition rate)
 *
 * This function computes the convolution of a lifetime spectrum (a set of
 * lifetimes with corresponding amplitudes) with a instrument response function
 * (irf). This function does consider periodic excitation and is suited for experiments
 * at high repetition rate.
 *
 * `fit` is **overwritten**, as by every convolution in this header.
 *
 * An axis longer than the period: see fconv_per_cs().
 *
 * @param[out] fit model function. The convoluted decay is written to this array
 * @param[in] x lifetime spectrum (amplitude1, lifetime1, amplitude2, lifetime2, ...)
 * @param[in] lamp instrument response function
 * @param[in] numexp number of fluorescence lifetimes
 * @param[in] start first channel of the result; the channels before it are 0
 * @param[in] stop stop micro time index for convolution.
 * @param n_points number of points in the model function.
 * @param period excitation period in units of the fluorescence lifetimes (typically
 * nanoseconds)
 * @param[in] dt time difference between two micro time channels
 */
void fconv_per(
        double *fit, double *x, double *lamp, int numexp, int start, int stop,
        int n_points, double period, double dt=0.05
);
/*!
 * @brief Convolve lifetime spectrum with instrument response (fast convolution,
 * high repetition rate), SIMD optimized version
 *
 * @deprecated Alias of fconv_per(), which already selects the best kernel at
 * runtime; see fconv_simd(). Call fconv_per(); this shim goes away after one
 * release.
 *
 * @param[out] fit model function. The convoluted decay is written to this array
 * @param[in] x lifetime spectrum (amplitude1, lifetime1, amplitude2, lifetime2, ...)
 * @param[in] lamp instrument response function
 * @param[in] numexp number of fluorescence lifetimes
 * @param[in] start first channel of the result; the channels before it are 0
 * @param[in] stop stop micro time index for convolution.
 * @param n_points number of points in the model function.
 * @param period excitation period in units of the fluorescence lifetimes (typically
 * nanoseconds)
 * @param[in] dt time difference between two micro time channels
 */
void fconv_per_simd(
        double *fit, double *x, double *lamp, int numexp, int start, int stop,
        int n_points, double period, double dt=0.05
);


/*!
 * @brief Convolve lifetime spectrum - fast convolution, high repetition rate,
 * with convolution stop
 *
 * fast convolution, high repetition rate, with convolution stop for Paris
 *
 * `fit` is **overwritten** over `[0, stop]`, as in `fconv()` and `fconv_per()`.
 *
 * **An axis longer than the period.** The light of the earlier pulses is that of
 * the first period of `lamp`. The channels after the period go on with what `lamp`
 * holds there: a second pulse recorded with the response is in the model, without
 * one the decay continues. A counter that times from pulse to pulse leaves these
 * channels empty; they are then to be left out of a comparison with data (the fits
 * of this library do that when no photon was counted after the period).
 *
 * A response whose only light is in channel 0 is light that came anywhere within that
 * channel. The lifetime fits of this library take it as "no response" instead and use the
 * decay after a pulse at the start of the channel (FitConvolution.h).
 *
 * @param[out] fit model function. The convoluted decay is written to this array
 * @param[in] x lifetime spectrum (amplitude1, lifetime1, amplitude2, lifetime2, ...)
 * @param[in] lamp instrument response function
 * @param[in] numexp number of fluorescence lifetimes
 * @param[in] stop stop micro time index for convolution.
 * @param n_points number of points in the model function.
 * @param period excitation period in units of the fluorescence lifetimes (typically
 * nanoseconds)
 * @param conv_stop last channel of `lamp` that is read; it counts as dark after it
 * @param[in] dt time difference between two micro time channels
 */
void fconv_per_cs(double *fit, double *x, double *lamp, int numexp, int stop,
                  int n_points, double period, int conv_stop, double dt);


/*!
 * @brief Two-channel periodic convolution (as fconv_per_cs) for a pair of
 * detection channels that share the same set of lifetimes (e.g. the detectors
 * VV and VH of a polarisation-resolved decay).
 *
 * The result of two calls of fconv_per_cs(), but on AArch64 both channels are evaluated
 * together. ``x0[2k+1]`` must
 * equal ``x1[2k+1]`` for every lifetime k (only the amplitudes and IRF differ).
 */
void fconv_per_cs_2ch(double *fit0, double *fit1,
                      const double *x0, const double *x1,
                      const double *lamp0, const double *lamp1,
                      int numexp, int stop, int n_points,
                      double period, int conv_stop, double dt);


/*!
 * @brief What a detector channel collects of an exponential decay, header-only
 *
 * The response is a histogram: channel `i` holds the light that came anywhere within
 * the channel, so it is taken as constant over the channel. The decay is collected
 * over a whole channel as well. The light of response channel `i` then leaves in
 * channel `i + k`, for an amplitude of one and with `v = dt / tau`, `q = exp(-v)`,
 *
 *     k = 0:   dt (v - 1 + q) / v^2
 *     k >= 1:  dt ((1 - q) / v)^2 q^(k - 1)
 *
 * This is the integral itself, for every channel width. The trapezoid rule used
 * before has 1/2 and q^k: with 50 ps channels it gave 0.103 ns for 0.1 ns.
 *
 * @param[in] tau lifetime
 * @param[in] dt channel width
 * @param[out] same the share of the same channel (k = 0)
 * @param[out] next the share of the next channel (k = 1)
 */
template <typename T>
inline void exponential_channel_shares(const T &tau, double dt, T &same, T &next) {
    using std::exp;
    using tttrlib::ad_value;
    const T v = dt / tau;
    T part, mean;  // (v - 1 + q) / v^2 and (1 - q) / v
    if (std::fabs(ad_value(v)) < 0.25) {  // the closed form loses digits: series
        part = T(1.0 / 479001600.0);  // sum of (-v)^m / (m + 2)!
        static const double c[10] = {1. / 39916800, 1. / 3628800, 1. / 362880, 1. / 40320, 1. / 5040,
                                     1. / 720, 1. / 120, 1. / 24, 1. / 6, 1. / 2};
        for (double term : c) part = term - v * part;
        mean = 1.0 - v * part;
    } else {
        mean = (1.0 - exp(-v)) / v;
        part = (1.0 - mean) / v;
    }
    same = dt * part;
    next = dt * mean * mean;
}


/// The period of the excitation as the kernels need it: in channels, and what is left.
struct ExcitationPeriod {
    double period = 0.0;   ///< 0: a single pulse
    int whole = 0;         ///< channels of the response that end within the period
    bool partial = false;  ///< one more channel ends after it, by less than half of its width
    double rest = 0.0;     ///< time from the end of the whole channels to the end of the period

    ExcitationPeriod() = default;
    ExcitationPeriod(double period_, int n_points, double dt) : period(period_) {
        const int covered = std::max(0, std::min((int) std::ceil(period / dt - 0.5), n_points));
        partial = covered > 0 && period - covered * dt < 0.0;
        whole = covered - partial;
        rest = period - whole * dt;
    }
};


/*!
 * @brief `B` lifetimes of a spectrum convolved with a response, *added* to `fit`
 *
 * The one recursion behind every `fconv*` function; the NEON and AVX kernels in
 * DecayConvolution.cpp are transcriptions of it. For each lifetime `s` is what the light
 * before channel `i` leaves:
 *
 *     fit[i] += amplitude * (next * s + same * light[i]);   s = q * s + light[i]
 *
 * With periodic excitation a first pass over one period finds what a pulse leaves for the
 * next one. The sum over all earlier pulses is a geometric series, and it is the value of
 * `s` the second pass starts from.
 *
 * Each lifetime is a serial chain of dependent operations. `B` chains advance together, so
 * that the processor does not wait for one of them.
 *
 * @param[in,out] fit model, `end` channels, added to
 * @param[in] x interleaved amplitudes and lifetimes
 * @param[in] light the response, `end` channels and those of `pulses`
 * @param[in] numexp number of lifetimes, at most `B`
 * @param[in] end one past the last channel written
 * @param[in] pulses the period; it need not be a whole number of channels
 * @param[in] dt channel width
 */
template <int B, typename T, typename L>
void convolve_exponentials(T *fit, const T *x, const L *light, int numexp, int end,
                           const ExcitationPeriod &pulses, double dt) {
    using std::exp;
    T q[B], amp[B], s[B], both(0.0);
    for (int b = 0; b < B; b++) {
        s[b] = T(0.0);
        if (b >= numexp) {  // a lane without a lifetime adds nothing
            q[b] = T(0.0);
            amp[b] = T(0.0);
            continue;
        }
        const T tau = x[2 * b + 1];
        T same, next;
        exponential_channel_shares(tau, dt, same, next);
        q[b] = exp(-dt / tau);
        amp[b] = x[2 * b] * next;
        both += x[2 * b] * same;
    }
    if (pulses.period > 0.0) {
        for (int i = 0; i < pulses.whole; i++)
            for (int b = 0; b < B; b++) s[b] = s[b] * q[b] + light[i];
        for (int b = 0; b < B; b++) {
            if (b >= numexp) { s[b] = T(0.0); continue; }
            const T tau = x[2 * b + 1];
            s[b] = s[b] * exp(-pulses.rest / tau);
            if (pulses.partial) s[b] += light[pulses.whole];
            s[b] = s[b] / (1.0 - exp(-pulses.period / tau));
        }
    }
    for (int i = 0; i < end; i++) {
        T sum = both * light[i];
        for (int b = 0; b < B; b++) {
            sum += s[b] * amp[b];
            s[b] = s[b] * q[b] + light[i];
        }
        fit[i] += sum;
    }
}

/// How many lifetimes advance together in the header-only functions.
#define FCONV_AD_BLOCK 8

/// `fit[0, end)` = the spectrum convolved with the first `n_light` channels of `lamp`.
/// `periodic`: over `min(period, n_points)` channels, see convolve_exponentials().
template <typename T, typename L>
void convolve_spectrum_ad(T *fit, const T *x, const L *lamp, int numexp, int end, int n_light,
                          int n_points, bool periodic, double period, double dt) {
    const ExcitationPeriod pulses = periodic ? ExcitationPeriod(period, n_points, dt) : ExcitationPeriod();
    const int size = std::max(end, pulses.whole + pulses.partial);
    std::vector<L> light((std::size_t) std::max(size, 0), L(0.0));
    for (int i = 0; i < std::min(n_light, size); i++) light[i] = lamp[i];
    for (int i = 0; i < end; i++) fit[i] = T(0.0);
    for (int k = 0; k < numexp; k += FCONV_AD_BLOCK) {
        const int left = numexp - k;
        // As many lanes as lifetimes for the fits with one to four: a compiler that does not
        // make vector instructions of the lanes calculates the empty ones, too.
        const T *some = x + 2 * k;
        switch (left) {
            case 1: convolve_exponentials<1>(fit, some, light.data(), 1, end, pulses, dt); break;
            case 2: convolve_exponentials<2>(fit, some, light.data(), 2, end, pulses, dt); break;
            case 3:
            case 4: convolve_exponentials<4>(fit, some, light.data(), left, end, pulses, dt); break;
            default:
                convolve_exponentials<FCONV_AD_BLOCK>(fit, some, light.data(), left, end, pulses, dt);
        }
    }
}


/*!
 * @brief fconv_per_cs(), header-only and for dual numbers
 *
 * The result of fconv_per_cs(), also under `tttrlib::Dual<GradVec<N>>`
 * (modules/math/include/Dual.h): one pass gives the model and its derivatives with
 * respect to the entries of `x` that carry one.
 *
 * `L` is the sample type of the response, `double` for measured data. It is a dual
 * number when the time shift of the response is fitted: `fconv_per_cs_jacobian` gets that
 * column in this way.
 */
template <typename T, typename L = double>
void fconv_per_cs_ad(T *fit, const T *x, const L *lamp, int numexp,
                     int stop, int n_points, double period, int conv_stop,
                     double dt) {
    convolve_spectrum_ad(fit, x, lamp, numexp, stop + 1, std::min(conv_stop + 1, n_points),
                         n_points, true, period, dt);
}


/*!
 * @brief Convolve lifetime spectrum - fast convolution with reference compound
 * decay
 *
 * This function convolves a set of fluorescence lifetimes and with associated
 * amplitudes with an instrument response function. The provided amplitudes are
 * scaled prior to the convolution by area using a reference fluorescence lifetime.
 * The amplitudes are computed by
 *
 * amplitude_corrected = a * ( 1 /tauref - 1 / tau)
 *
 * where a and tau are provided amplitudes.
 *
 * @param[out] fit model function. The convoluted decay is written to this array
 * @param[in] x lifetime spectrum (amplitude1, lifetime1, amplitude2, lifetime2, ...)
 * @param[in] lamp instrument response function
 * @param[in] numexp number of fluorescence lifetimes
 * @param[in] start first channel of the result; the channels before it are 0
 * @param[in] stop stop micro time index for convolution.
 * @param tauref a reference lifetime used to rescale the amplitudes of the
 * fluorescence lifetime spectrum
 * @param[in] dt time difference between two micro time channels
 */
void fconv_ref(double *fit, double *x, double *lamp, int numexp, int start, int stop, double tauref, double dt=0.05);


/*!
 * @brief Convolve fluorescence decay curve with irf
 *
 * This function computes a convolved model function for a fluorescence decay
 * curve.
 *
 * @param fit convolved model function
 * @param p model function before convolution - fluorescence decay curve
 * @param lamp instrument response function
 * @param start start index of the convolution
 * @param stop stop index of the convolution
 */
void sconv(double *fit, double *p, double *lamp, int start, int stop);


/*!
 * @brief shift instrumnet response function
 *
 * @param lampsh
 * @param lamp
 * @param ts
 * @param n_points
 * @param out_value the value of the shifted response function outside of the
 * valid indices
 */
void shift_lamp(double *lampsh, double *lamp, double ts, int n_points, double out_value=0.0);


/*!
 * @brief Periodic decay and its exact derivatives with respect to every
 *        parameter, in one pass: the model curve and its Jacobian.
 *
 * The same model as `fconv_per_cs()` with the response shifted by `time_shift`
 * first, evaluated under forward-mode dual numbers
 * (`tttrlib::Dual<tttrlib::GradVec<N>>`) so the derivatives come out of the
 * same recursion that produces the curve. They are exact to round-off -- not a
 * finite difference -- and cost a small multiple of one model evaluation
 * rather than the `2 * n_parameters` evaluations a central-difference gradient
 * needs.
 *
 * **Parameters, and their order.** The Jacobian has one column per parameter:
 * columns `0 .. n_x - 1` are the entries of the lifetime spectrum in `x`'s own
 * interleaved order (`a0, tau0, a1, tau1, ...`), and the **last** column is
 * `d fit / d time_shift`. Every entry of `x` gets a column, amplitudes and
 * lifetimes alike; a caller fitting only some of them takes the columns it
 * wants. That is deliberate -- a subset would be policy, and the caller knows
 * its own parameter set.
 *
 * **Blocked, so the parameter count is not a compile-time bound.** `GradVec<N>`
 * is sized at compile time, but the number of parameters here is `2*numexp + 1`
 * and a fit may have any number of lifetimes. So one instantiation is used and
 * the columns are filled `FCONV_JAC_BLOCK` at a time: `ceil(n_params / B)`
 * passes, each carrying B directions through the recursion beside the value.
 * For 33 lifetimes that is 9 passes against the 134 evaluations a central
 * difference would need.
 *
 * @param[out] fit the model curve, `n_fit` points. Overwritten.
 * @param[out] jacobian `n_jac1 x n_jac2` row-major, `n_jac1 == n_fit` and
 *        `n_jac2 == n_x + 1`. Overwritten.
 * @param[in] x lifetime spectrum, `(amplitude, lifetime)` pairs.
 * @param[in] lamp instrument response function, `n_lamp == n_fit` samples.
 * @param period excitation period, same units as the lifetimes.
 * @param time_shift shift applied to `lamp` before the convolution, in
 *        samples, with `shift_lamp`'s sign convention (positive moves the
 *        response to earlier indices).
 * @param conv_stop convolution stop micro channel number.
 * @param stop stop micro time index; negative means `n_fit - 1`.
 * @param dt time between micro time channels.
 */
void fconv_per_cs_jacobian(
        double *fit, int n_fit,
        double *jacobian, int n_jac1, int n_jac2,
        double *x, int n_x,
        double *lamp, int n_lamp,
        double period, double time_shift, int conv_stop, int stop, double dt);

/// Parameter directions carried through one pass of `fconv_per_cs_jacobian`.
/// The total work is roughly `ceil(P/B)` passes each costing a value plus B
/// derivatives, so B trades passes against per-operation width; 8 matches
/// `FCONV_AD_BLOCK` and keeps `GradVec` in registers.
#define FCONV_JAC_BLOCK 8


/*!
 * @brief fconv(), header-only and for dual numbers
 *
 * @param[out] fit model, `stop` channels
 * @param[in] x interleaved amplitudes and lifetimes
 * @param[in] lamp the response, at least `stop` channels
 * @param[in] numexp number of lifetimes
 * @param[in] start first channel of the result; the channels before it are 0
 * @param[in] stop one past the last channel
 * @param[in] dt channel width
 */
template <typename T, typename L = double>
void fconv_ad(T *fit, const T *x, const L *lamp, int numexp, int start, int stop, double dt) {
    if (stop <= 0) return;
    convolve_spectrum_ad(fit, x, lamp, numexp, stop, stop, stop, false, 0.0, dt);
    for (int i = 0; i < std::min(start, stop); i++) fit[i] = T(0.0);
}


/*!
 * @brief Header-only core of shift_lamp(), so a consumer that only has this
 * header can shift a response function.
 *
 * Same body as shift_lamp() -- which now calls it -- rather than a second
 * one: `imp.bff` vendors this header byte for byte and evaluates a TCSPC
 * decay as a node in its model graph, and the timeshift is a *fit parameter*
 * there, so the shift has to be reachable without linking the library. The
 * alternative was a third implementation of a ten-line interpolation, which
 * is how two sides of a boundary end up disagreeing about what a shift is.
 * `fconv_per_cs_ad` above is the same arrangement for the same reason.
 *
 * Templated on the sample type for the same reason `fconv_per_cs_ad` is: the
 * response is measured data, but the *shift* may carry a derivative under
 * `tttrlib::Dual`, and then the interpolated output does too -- so the output
 * array is `T*`, not `double*`. It was `double*` until 2026-09-09, which meant
 * this template had never been instantiated with anything but `double`: a
 * `Dual` shift did not compile (there is no `floor(Dual)`, and the interpolated
 * `Dual` could not be stored). The claim above was aspirational; it is now
 * true, and `fconv_per_cs_jacobian` is the caller that makes it so.
 *
 * The integer part of the shift is taken from the shift's *value*
 * (`tttrlib::ad_value`): it is piecewise constant, so its derivative is zero
 * away from the steps, and the fractional part carries the whole derivative.
 *
 * @param[out] lampsh the shifted response function
 * @param[in] lamp the response function
 * @param[in] ts shift in samples; positive moves the response to *earlier*
 * indices (`lampsh[j] = lamp[j + ts]`). Note the sign: chisurf's
 * `shift_array(v, s)` is this function called with `-s`.
 * @param[in] n_points number of samples
 * @param[in] out_value what to write where the shift has no source sample
 */
template <typename T>
void shift_lamp_ad(T *lampsh, const double *lamp, T ts, int n_points,
                   double out_value = 0.0) {
    const int tsint = (int) std::floor(tttrlib::ad_value(ts));
    const T tsdbl = ts - (double) tsint;
    // Channel j interpolates lamp[j + tsint] (weight 1 - tsdbl) and
    // lamp[j + tsint + 1] (weight tsdbl). Where only one of the two lies
    // outside the response, only *its share* is replaced by out_value. Blanking
    // the whole channel -- which this did until 2026-09-14 -- made the result
    // jump as a shift crossed an integer, so a finite-difference derivative in
    // the shift saw a fabricated 1/h slope and a fitted timeshift stuck at its
    // start; chisurf's `shift_array` had already been corrected the same way.
    const int both_in_lo = tsint < 0 ? -tsint : 0;
    const int both_in_hi = n_points - (tsint + 1 > 0 ? tsint + 1 : 0);
    for (int j = 0; j < n_points; j++) {
        if (j >= both_in_lo && j < both_in_hi) {
            lampsh[j] = (1.0 - tsdbl) * lamp[j + tsint] + tsdbl * lamp[j + tsint + 1];
            continue;
        }
        const int i0 = j + tsint;
        const int i1 = i0 + 1;
        const double v0 = (i0 >= 0 && i0 < n_points) ? lamp[i0] : out_value;
        const double v1 = (i1 >= 0 && i1 < n_points) ? lamp[i1] : out_value;
        lampsh[j] = (1.0 - tsdbl) * v0 + tsdbl * v1;
    }
}


/*!
 * @brief Causal convolution of a sampled curve with a response, header-only
 *
 * `fit[i] = sum_{j=0..i} curve[j] * lamp[i - j]`: the curve's response as
 * seen from its start, truncated to the curve's length -- numpy's
 * `np.convolve(curve, lamp, "full")[:n_points]`. This is the convolution of
 * a model that is *already* a decay (an equation of time) rather than a
 * lifetime spectrum, which the `fconv*` family reconvolves analytically.
 * `sconv` above is a different quadrature (trapezoid end weights, `fit[0]`
 * zeroed) and is kept for its callers.
 *
 * Model type templated like `fconv_per_cs_ad`, so a `tttrlib::Dual` curve
 * carries its derivatives through; the response is data.
 *
 * @param[out] fit convolved curve, `n_points` long
 * @param[in] curve the curve to convolve, `n_points` long
 * @param[in] lamp the response, `n_points` long
 * @param[in] n_points number of samples
 */
template <typename T, typename L = double>
void convolve_causal_ad(T *fit, const T *curve, const L *lamp, int n_points) {
    for (int i = 0; i < n_points; i++) {
        T sum = T(0.0);
        for (int j = 0; j <= i; j++) sum += curve[j] * lamp[i - j];
        fit[i] = sum;
    }
}


/*!
 * @brief Full convolution of a sampled curve with a response, header-only
 *
 * `full[i] = sum_j curve[j] * lamp[i - j]` for every `i` the two overlap at:
 * `n_curve + n_lamp - 1` values, numpy's `np.convolve(curve, lamp, "full")`.
 * The shapes the modes below are cut from.
 *
 * @param[out] full `n_curve + n_lamp - 1` values
 * @param[in] curve the curve, `n_curve` long
 * @param[in] n_curve its length
 * @param[in] lamp the response, `n_lamp` long
 * @param[in] n_lamp its length
 */
template <typename T, typename L = double>
void convolve_full_ad(T *full, const T *curve, int n_curve, const L *lamp, int n_lamp) {
    const int n_full = n_curve + n_lamp - 1;
    for (int i = 0; i < n_full; i++) full[i] = T(0.0);
    for (int j = 0; j < n_curve; j++)
        for (int k = 0; k < n_lamp; k++) full[j + k] += curve[j] * lamp[k];
}


/*!
 * @brief Fold a response-broadened curve into a repetitive excitation
 *
 * Under excitation repeated every `period` samples, what reaches sample `i` is
 * the broadened response of the current pulse plus what spilled past the end
 * of every earlier one: `fit[i] = sum_{k>=0} full(i + k * period)`, read by
 * linear interpolation where `i + k * period` falls between samples (a
 * repetition period is rarely a whole number of channels). The curve's own
 * periodicity -- a decay that has not died away by the next pulse -- is the
 * curve's to carry; this folds the convolution's spill, which a convolution
 * truncated to the window drops.
 *
 * @param[out] fit `n_points` values
 * @param[in] n_points samples written
 * @param[in] full the full convolution, `n_full` long
 * @param[in] n_full its length
 * @param[in] period the repetition period in samples, positive
 */
template <typename T>
void fold_periodic_ad(T *fit, int n_points, const T *full, int n_full, double period) {
    for (int i = 0; i < n_points; i++) {
        T sum = (i < n_full) ? full[i] : T(0.0);
        for (int k = 1;; k++) {
            const double position = i + k * period;
            if (position > n_full - 1) break;
            const int j = (int) std::floor(position);
            const double f = position - j;
            sum += (1.0 - f) * full[j];
            if (f > 0.0 && j + 1 < n_full) sum += f * full[j + 1];
        }
        fit[i] = sum;
    }
}


/*!
 * @brief Coates pile-up scaling factors, header-only, model type templated
 *
 * The body of \ref add_pile_up_to_model, kept in the header (like
 * `shift_lamp_ad` above it) so a consumer holding only the header --
 * imp.bff's TCSPC decay node -- applies pile-up with this implementation
 * rather than a second one of its own. The scaling factors depend only on
 * the *data* (plain doubles); the model may be an autodiff type, which is
 * why only the final multiply touches `T`.
 *
 * Three edge cases carry chisurf's semantics (they were fixed there first,
 * 2026-09-02, and the two implementations must not disagree):
 *
 * - a measurement time that accounts for fewer excitation pulses than there
 *   are detected photons makes Coates' eq. 4 diverge; the model is left
 *   *unscaled* rather than turned into NaN;
 * - the detection probability is capped strictly below one so eq. 4 stays
 *   finite for a barely long enough measurement;
 * - a channel without a detected photon makes eq. 4 a 0/0 expression; its
 *   analytic p->0 limit is the number of excitation pulses remaining, so
 *   the scaling stays smooth instead of zeroing the model in every empty
 *   channel.
 *
 * @param[in,out] model the model function, scaled in place over [start, stop)
 * @param[in] n_model number of elements in the model array
 * @param[in] data the experimental decay (counts per channel)
 * @param[in] n_data number of elements in the experimental decay
 * @param[in] repetition_rate the repetition (excitation) rate in MHz
 * @param[in] instrument_dead_time the detection dead-time in nanoseconds
 * @param[in] measurement_time the measurement time in seconds
 * @param[in] start first channel of the window
 * @param[in] stop one past the last channel (negative: to the end)
 */
template <typename T>
void add_pile_up_to_model_ad(
        T* model, int n_model,
        const double* data, int n_data,
        double repetition_rate,
        double instrument_dead_time,
        double measurement_time,
        int start = 0,
        int stop = -1
) {
    stop = stop < 0 ? n_data : std::min(n_data, stop);
    stop = std::min(stop, n_model);
    start = start < 0 ? 0 : std::min(n_data, start);
    if (stop <= start) return;

    const double rate_hz = repetition_rate * 1e6;
    const double dead_s = instrument_dead_time * 1e-9;
    std::vector<double> cum_sum(n_data);
    std::partial_sum(data, data + n_data, cum_sum.begin(), std::plus<double>());
    const double n_pulse_detected = cum_sum[cum_sum.size() - 1];
    const double live_time = measurement_time - n_pulse_detected * dead_s;
    const double n_excitation_pulses = live_time * rate_hz;

    // Fewer excitation pulses than detected photons: the correction is
    // undefined (eq. 2's denominator reaches zero); leave the model alone.
    if (n_excitation_pulses <= n_pulse_detected) return;

    const double p_max = 1.0 - 1e-12;
    std::vector<double> sf(n_data, 0.0);
    double s = 0.0;
    for (int i = start; i < stop; i++) {
        // Coates (1968, eq. 4): the pulses that are left before channel i, those without a
        // photon in the channels 0 ... i-1. The photons of channel i itself are not taken off.
        const double remaining = n_excitation_pulses - (cum_sum[i] - data[i]);
        const double p = std::min(data[i] / remaining, p_max);
        const double rescaled = -std::log(1.0 - p);
        // 0/0 in an empty channel; the analytic p->0 limit is `remaining`.
        sf[i] = (rescaled <= 0.0) ? remaining : data[i] / rescaled;
        s += sf[i];
    }
    if (!(s > 0.0)) return;
    const double norm = (double)(stop - start) / s;
    for (int i = start; i < stop; i++)
        model[i] = model[i] * (sf[i] * norm);
}


/*!
 * @brief Add a pile-up distortion to the model function
 *
 * This function adds a pile up distortion to a model fluorescence decay. The
 * model used to compute the pile-up distortion follows the description of Coates
 * (1968, eq. 2 and eq. 4). The body is \ref add_pile_up_to_model_ad, with
 * chisurf's edge-case semantics (no NaN on a too-short measurement time, a
 * capped detection probability, the analytic limit in empty channels).
 *
 * Reference:
 * Coates, P.: The correction for photonpile-up in the measurement of radiative
 * lifetimes. J. Phys. E: Sci. Instrum. 1(8), 878–879 (1968)
 *
 * @param[in,out] model The array containing the model function
 * @param[in] n_model Number of elements in the model array
 * @param[in] data The array containing the experimental decay
 * @param[in] n_data number of elements in experimental decay
 * @param[in] repetition_rate The repetition-rate (excitation rate) in MHz
 * @param[in] instrument_dead_time The overall dead-time of the detection system in nanoseconds
 * @param[in] measurement_time The measurement time in seconds
 * @param[in] pile_up_model The model used to compute the pile up distortion.
 * @param start Start index for pile up
 * @param stop Stop index for pile up
 * (default "coates")
 */
void add_pile_up_to_model(
        double* model, int n_model,
        double* data, int n_data,
        double repetition_rate,
        double instrument_dead_time,
        double measurement_time,
        std::string pile_up_model = "coates",
        int start = 0,
        int stop = -1
);


/*!
 * \brief Threshold the amplitudes in the interleaved lifetime spectrum.
 *
 * Amplitudes with absolute values smaller than the specified threshold are
 * set to zero.
 *
 * @param[in,out] lifetime_spectrum Interleaved lifetime spectrum (amplitude, lifetime).
 * @param[in] n_lifetime_spectrum Number of elements in the lifetime spectrum.
 * @param[in] amplitude_threshold Threshold value for amplitude discrimination.
 */
void discriminate_small_amplitudes(
    double* lifetime_spectrum, int n_lifetime_spectrum,
    double amplitude_threshold
);


/*!
* \brief Compute the fluorescence decay for a lifetime spectrum and an instrument
* response function considering periodic excitation.
*
* Fills the pre-allocated output array `model` with a fluorescence
* intensity decay defined by a set of fluorescence lifetimes specified in the
* `lifetime_spectrum` parameter. The fluorescence decay is convolved
* (non-periodically) with an instrumental response function defined by
* `irf`.
*
* This function calculates a fluorescence intensity model that is
* convolved with an instrument response function (IRF). The fluorescence
* intensity model is specified by its fluorescence lifetime spectrum,
* represented by an interleaved array containing fluorescence lifetimes with
* corresponding amplitudes.
*
* This convolution only works with evenly linear spaced time axes.
*
* @param[in,out] model In-place output array that is filled with the values
* of the computed fluorescence intensity decay model.
* @param[in] n_model Number of elements in the output array.
* @param[in] time_axis Time-axis of the model.
* @param[in] n_time_axis Length of the time axis.
* @param[in] irf Instrument response function array.
* @param[in] n_irf Length of the instrument response function array.
* @param[in] lifetime_spectrum Interleaved array of amplitudes and fluorescence
* lifetimes in the form (amplitude, lifetime, amplitude, lifetime, ...).
* @param[in] n_lifetime_spectrum Number of elements in the lifetime spectrum.
* @param[in] convolution_start Start channel of convolution (position in array
* of IRF).
* @param[in] convolution_stop Convolution stop channel (the index on the time-axis).
* @param[in] period Period of repetition in units of the lifetime (usually,
* nano-seconds). Default value is 100.0.
*/
void fconv_per_cs_time_axis(
    double *model, int n_model,
    double *time_axis, int n_time_axis,
    double *irf, int n_irf,
    double *lifetime_spectrum, int n_lifetime_spectrum,
    int convolution_start = 0,
    int convolution_stop = -1,
    double period = 100.0
);


/*!
 * \brief Compute the fluorescence decay for a lifetime spectrum and an instrument response function.
 *
 * Fills the pre-allocated output array `inplace_output` with a fluorescence
 * intensity decay defined by a set of fluorescence lifetimes specified in the
 * `lifetime_spectrum` parameter. The fluorescence decay is convolved
 * (non-periodically) with an instrumental response function defined by
 * `instrument_response_function`.
 *
 * This function calculates a fluorescence intensity decay model that is
 * convolved with an instrument response function (IRF). The fluorescence
 * intensity decay model is specified by its fluorescence lifetime spectrum,
 * represented by an interleaved array containing fluorescence lifetimes with
 * corresponding amplitudes.
 *
 * The convolution supports unevenly spaced time axes.
 *
 * @param[in,out] inplace_output In-place output array that is filled with the
 * values of the computed fluorescence intensity decay model.
 * @param[in] n_output Number of elements in the output array.
 * @param[in] time_axis Time-axis of the fluorescence intensity decay model.
 * @param[in] n_time_axis Length of the time axis.
 * @param[in] instrument_response_function Instrument response function array.
 * @param[in] n_instrument_response_function Length of the instrument response function array.
 * @param[in] lifetime_spectrum Interleaved array of amplitudes and fluorescence
 * lifetimes in the form (amplitude, lifetime, amplitude, lifetime, ...).
 * @param[in] n_lifetime_spectrum Number of elements in the lifetime spectrum.
 * @param[in] convolution_start Start channel of convolution (position in array
 * of IRF).
 * @param[in] convolution_stop Convolution stop channel (the index on the time-axis).
 */
void fconv_cs_time_axis(
    double *inplace_output, int n_output,
    double *time_axis, int n_time_axis,
    double *instrument_response_function, int n_instrument_response_function,
    double *lifetime_spectrum, int n_lifetime_spectrum,
    int convolution_start = 0,
    int convolution_stop = -1
);



#endif //TTTRLIB_FSCONV_H
