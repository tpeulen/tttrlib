// SPDX-License-Identifier: MIT
#include "DecayConvolution.h"
#include "Registry.h"
#include "Verbose.h"
#include "info.h"
#include "GradVec.h"   /* the Jacobian pass carries GradVec<FCONV_JAC_BLOCK> */
#include <stdexcept>
#include <vector>
#include <algorithm>

/* rescaling -- old version. sum(fit)->sum(decay) */
void rescale(double *fit, double *decay, double *scale, int start, int stop) {
    /* scaling */
    if (*scale == 0.) {
        double sumfit = 0., sumcurve = 0.;
        for (int i = start; i < stop; i++) {
            sumfit += fit[i];
            sumcurve += decay[i];
        }
        if (sumfit != 0.) *scale = sumcurve / sumfit;
    }
    for (int i = start; i < stop; i++)
        fit[i] *= *scale;
}

/* rescaling -- new version. scale = sum(fit*decay/w^2)/sum(fit^2/w^2) */
void rescale_w(double *fit, double *decay, double *w_sq, double *scale, int start, int stop) {
    /* scaling */
    if (*scale == 0.) {
        double sumnom = 0., sumdenom = 0.;
        for (int i = start; i < stop; i++) {
            if (decay[i] != 0.) {
                sumnom += fit[i] * decay[i] / w_sq[i];
                sumdenom += fit[i] * fit[i] / w_sq[i];
            }
        }
        if (sumdenom != 0.) *scale = sumnom / sumdenom;
    }
    for (int i = start; i < stop; i++)
        fit[i] *= *scale;

}

/* rescaling -- new version + background. scale = sum(fit*decay/w^2)/sum(fit^2/w^2) */
void rescale_w_bg(double *fit, double *decay, double *e_sq, double bg, double *scale, int start, int stop) {
    double sumnom = 0., sumdenom = 0.;
    for (int i = start; i < stop; i++) {
        if(decay[i] > 0){
            double iwsq = (e_sq[i]*e_sq[i]+1e-12);
            sumnom += fit[i] * (decay[i] - bg) * iwsq;
            sumdenom += fit[i] * fit[i] * iwsq;
        }
    }
    if (sumdenom != 0.) *scale = sumnom / sumdenom;
    for (int i = start; i < stop; i++)
        fit[i] *= *scale;
if (is_verbose()) {
    std::clog << "RESCALE_W_BG" << std::endl;
    std::clog << "w_sq [start:stop]: "; for(int i=start; i<stop; i++) std::clog << e_sq[i] << " "; std::clog << std::endl;
    std::clog << "decay [start:stop]: "; for(int i=start; i<stop; i++) std::clog << decay[i] << " "; std::clog << std::endl;
    std::clog << "fit [start:stop]: "; for(int i=start; i<stop; i++) std::clog << fit[i] << " "; std::clog << std::endl;
    std::clog << "-- sumnom: " << sumnom << std::endl;
    std::clog << "-- sumdenom: " << sumdenom << std::endl;
    std::clog << "-- final scale: " << *scale << std::endl;
}
}


#if TTTRLIB_COMPILE_AVX
/// Horizontal sum of a `__m256d`, the standard two-step fold.
TTTRLIB_TARGET_AVX_FMA
static inline double fconv_hsum256(__m256d v) {
    const __m128d low = _mm256_castpd256_pd128(v);
    const __m128d high = _mm256_extractf128_pd(v, 1);
    const __m128d sum = _mm_add_pd(low, high);
    return _mm_cvtsd_f64(_mm_add_sd(sum, _mm_unpackhi_pd(sum, sum)));
}

// convolve_exponentials() of the header with AVX+FMA: 4R lifetimes. Only called after a
// check of the processor; the target attribute allows it in a file built without -mavx.
template <int R>
TTTRLIB_TARGET_AVX_FMA
static void convolve_exponentials_simd(double *fit, const double *x, const double *light, int numexp,
                                       int end, const ExcitationPeriod &pulses, double dt) {
    constexpr int kLanes = 4 * R;
    alignas(32) double q_[kLanes] = {}, amp_[kLanes] = {}, tail_[kLanes] = {}, last_[kLanes] = {};
    double both = 0.0;
    for (int b = 0; b < std::min(numexp, kLanes); ++b) {
        const double tau = x[2 * b + 1];
        double same, next;
        exponential_channel_shares(tau, dt, same, next);
        q_[b] = exp(-dt / tau);
        amp_[b] = x[2 * b] * next;
        both += x[2 * b] * same;
        if (!(pulses.period > 0.0)) continue;
        const double all = 1.0 / (1.0 - exp(-pulses.period / tau));
        tail_[b] = exp(-pulses.rest / tau) * all;
        last_[b] = pulses.partial ? light[pulses.whole] * all : 0.0;
    }
    __m256d q[R], amp[R], s[R];
    for (int r = 0; r < R; ++r) {
        q[r] = _mm256_load_pd(q_ + 4 * r);
        amp[r] = _mm256_load_pd(amp_ + 4 * r);
        s[r] = _mm256_setzero_pd();
    }
    for (int i = 0; i < pulses.whole; ++i) {
        const __m256d l = _mm256_set1_pd(light[i]);
        for (int r = 0; r < R; ++r) s[r] = _mm256_fmadd_pd(s[r], q[r], l);
    }
    for (int r = 0; r < R; ++r) s[r] = _mm256_fmadd_pd(s[r], _mm256_load_pd(tail_ + 4 * r), _mm256_load_pd(last_ + 4 * r));
    for (int i = 0; i < end; ++i) {
        const __m256d l = _mm256_set1_pd(light[i]);
        __m256d sum = _mm256_setzero_pd();
        for (int r = 0; r < R; ++r) {
            sum = _mm256_fmadd_pd(s[r], amp[r], sum);
            s[r] = _mm256_fmadd_pd(s[r], q[r], l);
        }
        fit[i] += fconv_hsum256(sum) + both * light[i];
    }
}
static const int kSimdWidth = 4, kSimdMaxRegisters = 4;  // 16 registers: 3R are live
#elif TTTRLIB_COMPILE_NEON
// convolve_exponentials() of the header with NEON: 2R lifetimes.
template <int R>
static void convolve_exponentials_simd(double *fit, const double *x, const double *light, int numexp,
                                       int end, const ExcitationPeriod &pulses, double dt) {
    constexpr int kLanes = 2 * R;
    double q_[kLanes] = {}, amp_[kLanes] = {}, tail_[kLanes] = {}, last_[kLanes] = {};
    double both = 0.0;
    for (int b = 0; b < std::min(numexp, kLanes); ++b) {
        const double tau = x[2 * b + 1];
        double same, next;
        exponential_channel_shares(tau, dt, same, next);
        q_[b] = exp(-dt / tau);
        amp_[b] = x[2 * b] * next;
        both += x[2 * b] * same;
        if (!(pulses.period > 0.0)) continue;
        const double all = 1.0 / (1.0 - exp(-pulses.period / tau));
        tail_[b] = exp(-pulses.rest / tau) * all;
        last_[b] = pulses.partial ? light[pulses.whole] * all : 0.0;
    }
    float64x2_t q[R], amp[R], s[R];
    for (int r = 0; r < R; ++r) {
        q[r] = vld1q_f64(q_ + 2 * r);
        amp[r] = vld1q_f64(amp_ + 2 * r);
        s[r] = vdupq_n_f64(0.0);
    }
    for (int i = 0; i < pulses.whole; ++i) {
        const float64x2_t l = vdupq_n_f64(light[i]);
        for (int r = 0; r < R; ++r) s[r] = vfmaq_f64(l, s[r], q[r]);
    }
    for (int r = 0; r < R; ++r) s[r] = vfmaq_f64(vld1q_f64(last_ + 2 * r), s[r], vld1q_f64(tail_ + 2 * r));
    for (int i = 0; i < end; ++i) {
        const float64x2_t l = vdupq_n_f64(light[i]);
        float64x2_t sum = vdupq_n_f64(0.0);
        for (int r = 0; r < R; ++r) {
            sum = vfmaq_f64(sum, s[r], amp[r]);
            s[r] = vfmaq_f64(l, s[r], q[r]);
        }
        fit[i] += vaddvq_f64(sum) + both * light[i];
    }
}
static const int kSimdWidth = 2, kSimdMaxRegisters = 8;
#endif

// From two lifetimes on the SIMD kernels are faster; for one they only cost set-up time.
static inline bool simd_convolution_available(int numexp) {
    if (numexp < 2) return false;
#if TTTRLIB_COMPILE_AVX
    return tttrlib::cpu_features::get_avx_enabled() && tttrlib::cpu_features::get_fma_enabled();
#elif TTTRLIB_COMPILE_NEON
    return tttrlib::cpu_features::get_neon_enabled();
#else
    return false;
#endif
}

// convolve_spectrum_ad() of the header with the best kernel of this processor. As many
// registers are in flight as the lifetimes that are left can use.
static void convolve_spectrum(double *fit, const double *x, const double *lamp, int numexp, int end,
                              int n_light, int n_points, bool periodic, double period, double dt) {
#if TTTRLIB_COMPILE_AVX || TTTRLIB_COMPILE_NEON
    if (simd_convolution_available(numexp)) {
        const ExcitationPeriod pulses = periodic ? ExcitationPeriod(period, n_points, dt) : ExcitationPeriod();
        const int size = std::max(end, pulses.whole + pulses.partial);
        std::vector<double> light((std::size_t) std::max(size, 0), 0.0);
        std::copy(lamp, lamp + std::max(0, std::min(n_light, size)), light.begin());
        std::fill(fit, fit + std::max(end, 0), 0.0);
        for (int k = 0; k < numexp;) {
            const int left = numexp - k;
            int registers = 1;
            while (registers < kSimdMaxRegisters && registers * kSimdWidth < left) registers *= 2;
            const double *xk = x + 2 * k;
            switch (registers) {
                case 1: convolve_exponentials_simd<1>(fit, xk, light.data(), left, end, pulses, dt); break;
                case 2: convolve_exponentials_simd<2>(fit, xk, light.data(), left, end, pulses, dt); break;
                case 4: convolve_exponentials_simd<4>(fit, xk, light.data(), left, end, pulses, dt); break;
                default: convolve_exponentials_simd<kSimdMaxRegisters>(fit, xk, light.data(), left, end, pulses, dt);
            }
            k += registers * kSimdWidth;
        }
        return;
    }
#endif
    convolve_spectrum_ad<double, double>(fit, x, lamp, numexp, end, n_light, n_points, periodic, period, dt);
}


void fconv(double *fit, double *x, double *lamp, int numexp, int start, int stop, double dt) {
    if (stop <= 0) return;
    convolve_spectrum(fit, x, lamp, numexp, stop, stop, stop, false, 0.0, dt);
    std::fill(fit, fit + std::max(0, std::min(start, stop)), 0.0);
}

/// Deprecated alias of fconv(), which chooses the kernel itself.
void fconv_simd(double *fit, double *x, double *lamp, int numexp, int start, int stop, double dt) {
    fconv(fit, x, lamp, numexp, start, stop, dt);
}


void fconv_per(double *fit, double *x, double *lamp, int numexp, int start, int stop,
               int n_points, double period, double dt) {
    if (is_verbose()) {
        std::clog << "FCONV_PER" << std::endl;
        std::clog << "-- numexp:" << numexp << std::endl;
        std::clog << "-- start:" << start << std::endl;
        std::clog << "-- stop:" << stop << std::endl;
        std::clog << "-- n_points:" << n_points << std::endl;
        std::clog << "-- period:" << period << std::endl;
        std::clog << "-- dt:" << dt << std::endl;
    }
    if (n_points <= 0) return;
    // The model covers the first period even if `stop` is before its end.
    if (stop < 0) stop = n_points;
    const int end = std::min(n_points, std::max(stop, (int) std::ceil(period / dt - 0.5)));
    convolve_spectrum(fit, x, lamp, numexp, end, n_points, n_points, true, period, dt);
    std::fill(fit + end, fit + n_points, 0.0);
    std::fill(fit, fit + std::max(0, std::min(start, n_points)), 0.0);
}

/// Deprecated alias of fconv_per(), which chooses the kernel itself.
void fconv_per_simd(double *fit, double *x, double *lamp, int numexp, int start, int stop,
                   int n_points, double period, double dt) {
    fconv_per(fit, x, lamp, numexp, start, stop, n_points, period, dt);
}


// Model curve and exact Jacobian in one forward-mode pass per block of
// parameters. See the header for the column order and why it is blocked.
void fconv_per_cs_jacobian(
        double *fit, int n_fit,
        double *jacobian, int n_jac1, int n_jac2,
        double *x, int n_x,
        double *lamp, int n_lamp,
        double period, double time_shift, int conv_stop, int stop, double dt) {
    if (n_lamp != n_fit)
        throw std::invalid_argument(
            "fconv_per_cs_jacobian: the response and the model must have the "
            "same number of points");
    if (n_x < 2 || (n_x % 2) != 0)
        throw std::invalid_argument(
            "fconv_per_cs_jacobian: the lifetime spectrum is (amplitude, "
            "lifetime) pairs, so its length must be even and at least 2");
    const int n_params = n_x + 1;              // + the timeshift
    if (n_jac1 != n_fit || n_jac2 != n_params)
        throw std::invalid_argument(
            "fconv_per_cs_jacobian: the jacobian must be (n_points, n_x + 1) "
            "-- one row per channel, one column per spectrum entry plus a last "
            "column for the timeshift");

    const int numexp = n_x / 2;
    const int n_points = n_fit;
    if (stop < 0) stop = n_points - 1;

    using Grad = tttrlib::GradVec<FCONV_JAC_BLOCK>;
    using D = tttrlib::Dual<Grad>;

    std::vector<D> xd(static_cast<size_t>(n_x));
    std::vector<D> lampsh(static_cast<size_t>(n_points));
    std::vector<D> fitd(static_cast<size_t>(n_points));

    for (int base = 0; base < n_params; base += FCONV_JAC_BLOCK) {
        // Seed this block's directions. Everything outside it is a constant in
        // this pass, which is what makes the pass cost one value evaluation
        // plus B derivatives rather than n_params of them.
        for (int j = 0; j < n_x; ++j) {
            const int lane = j - base;
            xd[static_cast<size_t>(j)] =
                (lane >= 0 && lane < FCONV_JAC_BLOCK) ? D(x[j], Grad::Unit(lane))
                                                      : D(x[j]);
        }
        const int shift_lane = n_x - base;
        const D ts = (shift_lane >= 0 && shift_lane < FCONV_JAC_BLOCK)
                         ? D(time_shift, Grad::Unit(shift_lane))
                         : D(time_shift);

        shift_lamp_ad<D>(lampsh.data(), lamp, ts, n_points);
        fconv_per_cs_ad<D, D>(fitd.data(), xd.data(), lampsh.data(), numexp,
                              stop, n_points, period, conv_stop, dt);

        const int n_lanes = std::min(FCONV_JAC_BLOCK, n_params - base);
        for (int i = 0; i < n_points; ++i)
            for (int lane = 0; lane < n_lanes; ++lane)
                jacobian[static_cast<size_t>(i) * n_params + base + lane] =
                    fitd[static_cast<size_t>(i)].grad[lane];
    }

    // The value is the same in every pass; take it from the last one.
    for (int i = 0; i < n_points; ++i) fit[i] = fitd[static_cast<size_t>(i)].val;
}


void fconv_per_cs(double *fit, double *x, double *lamp, int numexp, int stop,
                  int n_points, double period, int conv_stop, double dt)
{
    convolve_spectrum(fit, x, lamp, numexp, stop + 1, std::min(conv_stop + 1, n_points), n_points,
                      true, period, dt);
}


#if TTTRLIB_COMPILE_NEON
// convolve_exponentials() of the header for two detection channels, one per lane, and R
// lifetimes. The detection channels share the lifetimes; amplitudes and response differ.
template <int R>
static void convolve_exponentials_2ch(double *fit0, double *fit1, const double *x0, const double *x1,
                                      const double *light, int numexp, int end,
                                      const ExcitationPeriod &pulses, double dt) {
    float64x2_t q[R], amp[R], s[R], both = vdupq_n_f64(0.0);
    double tail[R] = {}, last[R] = {};
    for (int r = 0; r < R; ++r) {
        q[r] = amp[r] = s[r] = vdupq_n_f64(0.0);
        if (r >= numexp) continue;
        const double tau = x0[2 * r + 1];  // shared with x1
        double same, next;
        exponential_channel_shares(tau, dt, same, next);
        const float64x2_t a = float64x2_t{x0[2 * r], x1[2 * r]};
        q[r] = vdupq_n_f64(exp(-dt / tau));
        amp[r] = vmulq_n_f64(a, next);
        both = vfmaq_n_f64(both, a, same);
        last[r] = 1.0 / (1.0 - exp(-pulses.period / tau));
        tail[r] = exp(-pulses.rest / tau) * last[r];
    }
    for (int i = 0; i < pulses.whole; ++i) {
        const float64x2_t l = vld1q_f64(light + 2 * i);
        for (int r = 0; r < R; ++r) s[r] = vfmaq_f64(l, s[r], q[r]);
    }
    const float64x2_t partial = pulses.partial ? vld1q_f64(light + 2 * pulses.whole) : vdupq_n_f64(0.0);
    for (int r = 0; r < R; ++r) s[r] = vfmaq_n_f64(vmulq_n_f64(s[r], tail[r]), partial, last[r]);
    for (int i = 0; i < end; ++i) {
        const float64x2_t l = vld1q_f64(light + 2 * i);
        float64x2_t sum = vmulq_f64(both, l);
        for (int r = 0; r < R; ++r) {
            sum = vfmaq_f64(sum, s[r], amp[r]);
            s[r] = vfmaq_f64(l, s[r], q[r]);
        }
        fit0[i] += vgetq_lane_f64(sum, 0);
        fit1[i] += vgetq_lane_f64(sum, 1);
    }
}
#endif // TTTRLIB_COMPILE_NEON


void fconv_per_cs_2ch(double *fit0, double *fit1,
                      const double *x0, const double *x1,
                      const double *lamp0, const double *lamp1,
                      int numexp, int stop, int n_points,
                      double period, int conv_stop, double dt) {
#if TTTRLIB_COMPILE_NEON
    if (tttrlib::cpu_features::get_neon_enabled()) {
        const ExcitationPeriod pulses(period, n_points, dt);
        const int end = std::max(0, stop + 1), size = std::max(end, pulses.whole + pulses.partial);
        const int lit = std::min(std::min(conv_stop + 1, n_points), size);
        std::vector<double> light(2 * (std::size_t) size, 0.0);  // the two responses, interleaved
        for (int i = 0; i < lit; ++i) {
            light[2 * i] = lamp0[i];
            light[2 * i + 1] = lamp1[i];
        }
        std::fill(fit0, fit0 + end, 0.0);
        std::fill(fit1, fit1 + end, 0.0);
        for (int k = 0; k < numexp; k += 2)
            convolve_exponentials_2ch<2>(fit0, fit1, x0 + 2 * k, x1 + 2 * k, light.data(), numexp - k,
                                         end, pulses, dt);
        return;
    }
#endif
    // Scalar fallback: two independent single-channel convolutions.
    fconv_per_cs(fit0, const_cast<double *>(x0), const_cast<double *>(lamp0),
                 numexp, stop, n_points, period, conv_stop, dt);
    fconv_per_cs(fit1, const_cast<double *>(x1), const_cast<double *>(lamp1),
                 numexp, stop, n_points, period, conv_stop, dt);
}


/* fast convolution with reference compound decay */
void fconv_ref(double *fit, double *x, double *lamp, int numexp, int start, int stop, double tauref, double dt) {
    std::vector<double> corrected(x, x + 2 * std::max(numexp, 0));
    double sum_a = 0;
    for (int ne = 0; ne < numexp; ne++) {
        corrected[2 * ne] = x[2 * ne] * (1 / tauref - 1 / x[2 * ne + 1]);
        sum_a += x[2 * ne];
    }
    fconv(fit, corrected.data(), lamp, numexp, start, stop, dt);
    for (int i = std::max(start, 0); i < stop; i++) fit[i] += lamp[i] * sum_a;
}

/* slow convolution */
void sconv(double *fit, double *p, double *lamp, int start, int stop) {
    int i, j;
    /* convolution */
    for (i = start; i < stop; i++) {
        fit[i] = 0.5 * lamp[0] * p[i];
        for (j = 1; j < i; j++) fit[i] += lamp[j] * p[i - j];
        fit[i] += 0.5 * lamp[i] * p[0];
        fit[i] = fit[i];
    }
    fit[0] = 0;
}


/* shifting lamp */
void shift_lamp(double *lampsh, double *lamp, double ts, int n_points, double out_value) {
    // The body is `shift_lamp_ad<double>` in the header, so that a consumer
    // holding only the header -- imp.bff's TCSPC decay node, where the
    // timeshift is a fit parameter -- shifts a response function with this
    // implementation rather than a second one of its own.
    shift_lamp_ad<double>(lampsh, lamp, ts, n_points, out_value);
}


void add_pile_up_to_model(
        double* model, int n_model,
        double* data, int n_data,
        double repetition_rate,
        double instrument_dead_time,
        double measurement_time,
        std::string pile_up_model,
        int start,
        int stop
){
    // Window clamping lives in the template. (The line this replaces,
    // `stop = std::min(n_data, n_model);`, unconditionally overwrote a
    // caller's stop -- the parameter was silently ignored.)
    stop = stop < 0 ? n_data : std::min(n_data, stop);
    start = start < 0 ? 0 : std::min(n_data, start);
if (is_verbose()) {
    std::clog << "ADD PILE-UP" << std::endl;
    std::clog << "-- Repetition_rate [MHz]: " << repetition_rate << std::endl;
    std::clog << "-- Dead_time [ns]: " << instrument_dead_time << std::endl;
    std::clog << "-- Measurement_time [s]: " << measurement_time << std::endl;
    std::clog << "-- n_data: " << n_data << std::endl;
    std::clog << "-- n_model: " << n_model << std::endl;
    std::clog << "-- start: " << start << std::endl;
    std::clog << "-- stop: " << stop << std::endl;
}
    if(strcmp(pile_up_model.c_str(), "coates") == 0){
if (is_verbose()) {
        std::clog << "-- pile_up_model: " << pile_up_model << std::endl;
}
        // The body is `add_pile_up_to_model_ad<double>` in the header, so a
        // consumer holding only the header -- imp.bff's TCSPC decay node --
        // applies pile-up with this implementation rather than a second one
        // of its own. The template also carries chisurf's edge-case
        // semantics: a too-short measurement time leaves the model unscaled
        // instead of producing NaN, the detection probability is capped
        // strictly below one, and an empty channel takes the analytic p->0
        // limit instead of forcing the model to zero there.
        add_pile_up_to_model_ad<double>(
            model, n_model, data, n_data,
            repetition_rate, instrument_dead_time, measurement_time,
            start, stop);
    }
}


void discriminate_small_amplitudes(
        double* lifetime_spectrum, int n_lifetime_spectrum,
        double amplitude_threshold
){
    int number_of_exponentials = n_lifetime_spectrum / 2;
if (is_verbose()) {
    std::clog << "APPLY_AMPLITUDE_THRESHOLD" << std::endl;
    std::clog << "-- amplitude_threshold spectrum: " << amplitude_threshold << std::endl;
    std::clog << "-- lifetime spectrum before: ";
    for (int i=0; i < number_of_exponentials * 2; i++){
        std::clog << lifetime_spectrum[i] << ' ';
    }
    std::clog << std::endl;
}
    for(int ne = 0; ne<number_of_exponentials; ne++){
        double amplitude = lifetime_spectrum[2 * ne];
        if(std::abs(amplitude) < amplitude_threshold){
            lifetime_spectrum[2 * ne] = 0.0;
        }
    }
if (is_verbose()) {
    std::clog << "-- lifetime spectrum after: ";
    for (int i=0; i < number_of_exponentials * 2; i++){
        std::clog << lifetime_spectrum[i] << ' ';
    }
    std::clog << std::endl;
}
}


/* fast convolution, high repetition rate, with time axis */
void fconv_per_cs_time_axis(
        double* model, int n_model,
        double* time_axis, int n_time_axis,
        double *irf, int n_irf,
        double* lifetime_spectrum, int n_lifetime_spectrum,
        int convolution_start,
        int convolution_stop,
        double period
){
    double dt = time_axis[1] - time_axis[0];
    fconv_per(
            model, lifetime_spectrum, irf, (int) n_lifetime_spectrum / 2,
            convolution_start, convolution_stop, n_model, period, dt
    );
}


/* fast convolution, high repetition rate, with time axis */
void fconv_cs_time_axis(
        double* output, int n_output,
        double* time_axis, int n_time_axis,
        double *irf, int n_irf,
        double* lifetime_spectrum, int n_lifetime_spectrum,
        int convolution_start,
        int convolution_stop
){
    double dt = time_axis[1] - time_axis[0];
    fconv(
            output,
            lifetime_spectrum,
            irf,
            (int) n_lifetime_spectrum / 2,
            convolution_start, convolution_stop, dt
    );
}


// ---- registry entries (Registry.h, core): declared next to the code, registered
// when this library loads; a static consumer links the archive whole.
namespace {
const char* const kDecayConvolutionEntry = R"JSON({
  "name": "decay_convolution",
  "label": "Decay-model kernels: IRF convolution, periodicity, pile-up, lamp shift and rescaling",
  "summary": "The building blocks every decay model is assembled from: convolution of a lifetime spectrum with the IRF (single-shot and periodic, per-channel, SIMD), pile-up correction, lamp shift, and scaling to the data.",
  "description": "`fconv` and its periodic / per-channel / SIMD variants compute the reconvolution integral of an exponential lifetime spectrum with the measured IRF on the micro-time axis (the MLE decay models' kernels), `dfa_*` the anisotropy (VV/VH) forms, `add_pile_up_to_model` Coates' pile-up correction, `shift_lamp` a fractional-channel IRF shift, `rescale*` the maximum-likelihood scaling of a model to counts with or without a background pattern. These are the primitives; the models in the `fit` category compose them.",
  "operation_type": "analysis",
  "method": "fconv",
  "params_schema": {
    "type": "object",
    "properties": {
      "dt": {
        "type": "number",
        "title": "Bin width (ns)",
        "default": 1.0
      },
      "period": {
        "type": "number",
        "title": "Period (ns)"
      },
      "start": {
        "type": "integer",
        "title": "Start channel",
        "default": 0
      },
      "stop": {
        "type": "integer",
        "title": "Stop channel",
        "default": -1
      }
    }
  },
  "inputs": {
    "required": [
      "lifetime_spectrum",
      "irf"
    ]
  },
  "outputs": {
    "columns": [
      "model_decay"
    ]
  },
  "row_grain": "curve_point",
  "references": [
    {
      "type": "book",
      "authors": "O'Connor, D. V., Phillips, D.",
      "title": "Time-correlated Single Photon Counting",
      "publisher": "Academic Press",
      "year": 1984
    },
    {
      "type": "journal",
      "authors": "Coates, P. B.",
      "title": "The correction for photon 'pile-up' in the measurement of radiative lifetimes",
      "journal": "J Phys E",
      "year": 1968,
      "volume": "1",
      "pages": "878-879"
    }
  ],
  "api": [
    "fconv",
    "fconv_cs_time_axis",
    "fconv_per",
    "fconv_per_cs",
    "fconv_per_cs_2ch",
    "fconv_per_cs_jacobian",
    "fconv_per_cs_time_axis",
    "fconv_per_simd",
    "fconv_ref",
    "fconv_simd",
    "sconv",
    "dfa_convolve",
    "dfa_convolved_decay",
    "dfa_periodic_decay",
    "dfa_vv_vh_convolved",
    "dfa_vv_vh_decay",
    "add_pile_up_to_model",
    "shift_lamp",
    "rescale",
    "rescale_w",
    "rescale_w_bg",
    "discriminate_small_amplitudes",
    "decay_fit23_model_curve"
  ],
  "can_replay": false
})JSON";
bool register_decayconvolution_entries() {
    tttrlib::register_algorithm_json("decay", "decay_convolution", kDecayConvolutionEntry);
    return true;
}
const bool kDecayConvolutionRegistered = register_decayconvolution_entries();
}  // namespace
