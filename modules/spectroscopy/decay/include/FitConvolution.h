// SPDX-License-Identifier: BSD-3-Clause
/*!
 * \file FitConvolution.h
 * \brief The convolution the lifetime fits use: the periodic kernel, and the decay
 * itself for a response without a width.
 *
 * `fconv_per_cs` integrates with the trapezoid rule: channel 0 of the response counts
 * fully in channel 0 of the decay and half in the channels after it. That is right for
 * a pulse several channels wide and not for one whose only light is in channel 0,
 * which is how "no response" is written: the first channel came out twice too high
 * and a fitted lifetime 2 to 8 % too long at 256 channels.
 *
 * The fits therefore take such a response as what it means. The decay of an amplitude
 * a and a lifetime tau then has in channel i, with q = exp(-dt / tau) and the period T,
 *
 *     a * irf[0] * dt * (1 + q) / 2 * q^i / (1 - q^(T / dt)):
 *
 * the trapezoid rule over channel i of the decay after a pulse at the start of channel
 * 0, with what the earlier pulses left. Every other response goes through the kernel,
 * with the same result to the last bit. VV and VH are looked at one by one.
 */
#ifndef TTTRLIB_FITCONVOLUTION_H
#define TTTRLIB_FITCONVOLUTION_H

#include <cmath>

#include "DecayConvolution.h"

/*! \brief True when channel 0 is the only channel of \p irf with light: no response. */
inline bool is_no_response(const double *irf, int n) {
    if (n < 1 || !(irf[0] > 0.0)) return false;
    for (int i = 1; i < n; ++i)
        if (irf[i] != 0.0) return false;
    return true;
}

/*!
 * \brief Adds \p first, \p first * \p q, \p first * \p q^2, ... to the \p n channels of \p fit.
 * \tparam T `double`, or a dual number that carries derivatives.
 */
template <typename T>
inline void add_geometric(T *fit, int n, T first, const T &q) {
    for (int i = 0; i < n; ++i) {
        fit[i] += first;
        first = first * q;
    }
}

/*! \brief The decay after a periodic pulse of area \p light in channel 0; overwrites \p fit. */
template <typename T>
inline void decay_without_response(T *fit, const T *x, double light, int numexp, int n,
                                   double period, double dt) {
    using std::exp;
    for (int i = 0; i < n; ++i) fit[i] = T(0.0);
    for (int k = 0; k < numexp; ++k) {
        const T q = exp(-dt / x[2 * k + 1]);
        const T first = (0.5 * dt * light) * (q + 1.0) * x[2 * k] /
                        (1.0 - exp(-period / x[2 * k + 1]));
        add_geometric(fit, n, first, q);
    }
}

/*! \brief `fconv_per_cs` over all \p n channels, and the decay itself without a response. */
inline void fit_fconv_per_cs(double *fit, double *x, const double *irf, int numexp, int n,
                             double period, int conv_stop, double dt) {
    if (is_no_response(irf, n))
        decay_without_response(fit, x, irf[0], numexp, n, period, dt);
    else
        fconv_per_cs(fit, x, const_cast<double *>(irf), numexp, n - 1, n, period, conv_stop, dt);
}

/*! \brief `fconv_per_cs_ad` over all \p n channels, and the decay itself without a response. */
template <typename T>
inline void fit_fconv_per_cs_ad(T *fit, const T *x, const double *irf, int numexp, int n,
                                double period, int conv_stop, double dt) {
    if (is_no_response(irf, n))
        decay_without_response(fit, x, irf[0], numexp, n, period, dt);
    else
        fconv_per_cs_ad(fit, x, irf, numexp, n - 1, n, period, conv_stop, dt);
}

/*!
 * \brief `fconv_per_cs_2ch` over all \p n channels, and the decay itself in a channel
 * without a response.
 */
inline void fit_fconv_per_cs_2ch(double *fit0, double *fit1, double *x0, double *x1,
                                 const double *irf0, const double *irf1, int numexp, int n,
                                 double period, int conv_stop, double dt) {
    if (is_no_response(irf0, n) || is_no_response(irf1, n)) {
        fit_fconv_per_cs(fit0, x0, irf0, numexp, n, period, conv_stop, dt);
        fit_fconv_per_cs(fit1, x1, irf1, numexp, n, period, conv_stop, dt);
        return;
    }
    fconv_per_cs_2ch(fit0, fit1, x0, x1, const_cast<double *>(irf0), const_cast<double *>(irf1),
                     numexp, n - 1, n, period, conv_stop, dt);
}

#endif  // TTTRLIB_FITCONVOLUTION_H
