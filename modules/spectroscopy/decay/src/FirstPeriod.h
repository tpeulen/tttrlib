// SPDX-License-Identifier: BSD-3-Clause
/*!
 * \file FirstPeriod.h
 * \brief A decay whose photons all lie in the first excitation period.
 *
 * A counter that times from pulse to pulse has a time axis longer than the
 * period, and no photon after the period (4096 channels of 16 ps, a pulse every
 * 25 ns). Those channels are no measurement of "no light": the next pulse started
 * the clock again. A model of the light has something there, so a comparison over
 * the whole axis pulls the lifetimes down.
 *
 * The fits therefore leave these channels out when none of them holds a photon,
 * and give what they give for the same data cut after the period. That is right
 * for a card whose axis runs past the period, too: photons that all fall in the
 * first period are drawn from the decay normalised over the first period, whatever
 * could have come later. With one photon after the period the whole axis is used.
 */
#ifndef TTTRLIB_FIRSTPERIOD_H
#define TTTRLIB_FIRSTPERIOD_H

#include <cmath>
#include <cstddef>
#include <vector>

#include "DecayFitModel.h"

/*!
 * \brief Channels the first period reaches into, at most \p n_bins.
 *
 * A period that ends inside a channel includes that channel: photons of the first
 * period are counted there. A period <= 0 is no period, and gives \p n_bins.
 */
inline int first_period_bins(double period, double dt, int n_bins) {
    if (!(period > 0.0) || !(dt > 0.0)) return n_bins;
    const double n = std::ceil(period / dt - 1e-6);
    return n >= 1.0 && n < n_bins ? static_cast<int>(n) : n_bins;
}

/*! \brief True when channels \p keep to \p n_bins of every detection channel are 0. */
inline bool empty_after(const std::vector<double> &data, int n_bins, int keep) {
    const std::size_t n = static_cast<std::size_t>(n_bins);
    for (std::size_t first = 0; first + n <= data.size(); first += n)
        for (std::size_t i = first + keep; i < first + n; ++i)
            if (data[i] != 0.0) return false;
    return true;
}

/*! \brief \p v (one or more blocks of \p from bins) with blocks of \p to bins: cut, or filled with 0. */
inline std::vector<double> with_block_size(const std::vector<double> &v, int from, int to) {
    const std::size_t blocks = v.size() / static_cast<std::size_t>(from);
    const std::size_t common = static_cast<std::size_t>(from < to ? from : to);
    std::vector<double> out(blocks * static_cast<std::size_t>(to), 0.0);
    for (std::size_t b = 0; b < blocks; ++b)
        for (std::size_t i = 0; i < common; ++i) out[b * to + i] = v[b * from + i];
    return out;
}

/*!
 * \brief Fits a decay without photons after the first period as the decay cut there.
 *
 * \tparam Model a decay model with `period()`, `channel_width(problem)`,
 * `range_of(problem)`, the channels its setup and the problem leave to be fitted, and
 * `background_is_a_share()`: true when the background parameter is a share of the
 * photons, false when it is an amplitude of the pattern as given.
 * The model curve is zero in the channels that are left out.
 */
template <class Model>
class FirstPeriodOnly final : public Model {
    /*! Bins to keep, or `n_bins` when the whole axis is to be used. */
    int bins_to_use(const DecayFitProblem &p) const {
        const int n = first_period_bins(this->period(), this->channel_width(p), p.n_bins);
        return n < p.n_bins && this->range_of(p).first < n && empty_after(p.data, p.n_bins, n) ? n : p.n_bins;
    }
    static DecayFitProblem cut(const DecayFitProblem &p, int n) {
        DecayFitProblem q = p;
        q.n_bins = n;
        if (q.fit_stop > n) q.fit_stop = n;
        for (auto *v : {&q.data, &q.irf, &q.background, &q.model}) *v = with_block_size(*v, p.n_bins, n);
        for (auto &pattern : q.patterns) pattern = with_block_size(pattern, p.n_bins, n);
        // For a model whose background parameter is a share of the photons, the pattern is
        // the distribution of the background photons over the channels that are compared,
        // and its sum is taken as given. The photons all lie in the first period, so the
        // part of the pattern that is kept gets the sum of the whole pattern back. A pattern
        // that is 0 after the period is not changed.
        if (Model::background_is_a_share()) {
            double whole = 0.0, kept = 0.0;
            for (double b : p.background) whole += b;
            for (double b : q.background) kept += b;
            if (kept > 0.0 && whole > kept) {
                const double scale = whole / kept;
                for (double &b : q.background) b *= scale;
            }
        }
        return q;
    }
    static void give_back(const DecayFitProblem &q, DecayFitProblem &p) {
        p.model = with_block_size(q.model, q.n_bins, p.n_bins);
        p.dt = q.dt;
    }

public:
    using Model::Model;

    double evaluate(const double *x, DecayFitProblem &p) const override {
        p.require_valid();
        const int n = bins_to_use(p);
        if (n == p.n_bins) return Model::evaluate(x, p);
        DecayFitProblem q = cut(p, n);
        const double score = Model::evaluate(x, q);
        give_back(q, p);
        return score;
    }

    double fit(double *x, const DecayFitConstraints &c, DecayFitProblem &p, double *r) const override {
        p.require_valid();
        const int n = bins_to_use(p);
        if (n == p.n_bins) return Model::fit(x, c, p, r);
        DecayFitProblem q = cut(p, n);
        const double score = Model::fit(x, c, q, r);
        give_back(q, p);
        return score;
    }

    double log_likelihood(double score, const DecayFitProblem &p) const override {
        const int n = bins_to_use(p);
        return Model::log_likelihood(score, n == p.n_bins ? p : cut(p, n));
    }

    double log_likelihood_per_score(const DecayFitProblem &p) const override {
        const int n = bins_to_use(p);
        return Model::log_likelihood_per_score(n == p.n_bins ? p : cut(p, n));
    }
};

#endif  // TTTRLIB_FIRSTPERIOD_H
