// SPDX-License-Identifier: BSD-3-Clause
/*!
 * \file FitRange.h
 * \brief The channels a decay fit compares with the data, and the setup slots that hold them.
 *
 * The range counts in every detection channel. The response is convolved over the whole
 * axis: light of a pulse before the range still arrives in it. After that only the range
 * exists. The photon counts are those of the range, signal and background are normalised
 * over it, and the model curve is zero outside. A share (gamma, an amplitude) is therefore
 * the share of the photons in the range.
 */
#ifndef TTTRLIB_FITRANGE_H
#define TTTRLIB_FITRANGE_H

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "DecayFitProblem.h"

/*!
 * \brief Slots of the `mle` setup block: fit23, fit24, fit25, fit26, photonmle.
 *
 * Must match the declaration order of the `fit_setup/mle` entry registered in
 * DecayFitModelMle.cpp (kMleSetupEntry), which is what `setup_vector` flattens by.
 */
namespace mle_setup {
enum Slot {
    kDt = 0,
    kPeriod,
    kGFactor,
    kL1,
    kL2,
    kConvolutionStop,
    kSoftBifl,
    kObjective,
    kFitStart,
    kFitStop,
    kMleSetupSize
};
}  // namespace mle_setup

/*! \brief Slot \p slot of \p setup, or \p fallback when the vector is short or holds no number there. */
inline double setup_at(const std::vector<double> &setup, int slot, double fallback) {
    if (slot < 0 || static_cast<std::size_t>(slot) >= setup.size()) return fallback;
    const double v = setup[static_cast<std::size_t>(slot)];
    return std::isfinite(v) ? v : fallback;
}

/*! \brief The channels `first` to `last - 1` of every detection channel. */
struct FitRange {
    int first = 0;
    int last = 0;

    int width() const { return last - first; }
    bool is_whole(int n_bins) const { return first <= 0 && last >= n_bins; }
    /*! What a score per channel of the whole axis is to be multiplied with. */
    double per_fitted_channel(int n_bins) const { return static_cast<double>(n_bins) / width(); }
};

/*!
 * \brief The range of \p p, narrowed by the \p start and \p stop of a model's setup.
 *
 * A negative stop is the end of the axis.
 * \throws std::invalid_argument when no channel is left.
 */
inline FitRange fit_range(const DecayFitProblem &p, double start, double stop) {
    const double n = static_cast<double>(p.n_bins);
    FitRange range;
    range.first = static_cast<int>(std::max(static_cast<double>(p.start_bin()), std::min(start, n)));
    range.last = static_cast<int>(std::min(static_cast<double>(p.stop_bin()), stop < 0.0 ? n : stop));
    if (range.last <= range.first)
        throw std::invalid_argument("fit_start and fit_stop leave no channel to fit: " +
                                    std::to_string(range.first) + " to " + std::to_string(range.last) +
                                    " of " + std::to_string(p.n_bins));
    return range;
}

/*!
 * \brief ln of the Poisson probability of the counts in \p range, given `problem.model`.
 * \return minus infinity when a channel with photons has no model.
 */
inline double poisson_log_likelihood(const DecayFitProblem &p, const FitRange &range) {
    double lnp = 0.0;
    for (int channel = 0; channel < p.n_channels; ++channel) {
        for (int bin = range.first; bin < range.last; ++bin) {
            const std::size_t i = static_cast<std::size_t>(channel) * p.n_bins + bin;
            const double c = p.data[i], m = p.model[i];
            if (c > 0.0) lnp += c * std::log(std::max(m, 0.0)) - std::lgamma(c + 1.0);
            lnp -= m;
        }
    }
    return lnp;
}

/*! \brief Sets both halves (VV, VH) of \p curve to zero outside \p range. */
template <typename T>
inline void clear_outside(T *curve, int n_bins, const FitRange &range) {
    if (range.is_whole(n_bins)) return;
    for (int half = 0; half < 2; ++half, curve += n_bins) {
        for (int i = 0; i < range.first; ++i) curve[i] = T(0.0);
        for (int i = range.last; i < n_bins; ++i) curve[i] = T(0.0);
    }
}

/*!
 * \brief Keeps the range of a pattern of whole detection channels and scales it to its old sum.
 * \return the share of the pattern that lies in the range (1 for an empty pattern).
 */
inline double pattern_in_range(std::vector<double> &pattern, int n_bins, const FitRange &range) {
    double all = 0.0, inside = 0.0;
    for (std::size_t i = 0; i < pattern.size(); ++i) {
        const int bin = static_cast<int>(i % static_cast<std::size_t>(n_bins));
        all += pattern[i];
        if (bin < range.first || bin >= range.last) pattern[i] = 0.0;
        else inside += pattern[i];
    }
    if (!(all > 0.0) || !(inside > 0.0)) return 1.0;
    const double scale = all / inside;
    for (double &value : pattern) value *= scale;
    return inside / all;
}

#endif  // TTTRLIB_FITRANGE_H
