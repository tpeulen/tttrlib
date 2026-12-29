// SPDX-License-Identifier: BSD-3-Clause
/*!
 * \file DecayFitModelMle.cpp
 * \brief The Fit2x estimators, presented through the common fit interface.
 *
 * Each class here is a thin wrapper: it decodes the flat, registry-described
 * setup vector, packs the caller's parameters into the layout the numerical
 * kernel expects, runs the kernel unchanged, and unpacks the results into the
 * flat vector `results_schema` describes.
 *
 * That packing is the whole point. The kernels use one array holding optimised
 * parameters, two setup flags and two outputs together — a workable convention
 * inside a function, and a persistent hazard at an interface, where callers had
 * to know that a "4-parameter" model wanted an 8-element vector. Confining it to
 * these wrappers means the hazard exists in one place that is read together with
 * the schema it implements, instead of in every caller.
 *
 * The wrappers are immutable and hold no fitting state: the kernels keep theirs
 * in `thread_local` storage, so one model instance is safe to share across every
 * worker of a batch.
 */
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "Registry.h"

#include "DecayFit23.h"
#include "DecayFit24.h"
#include "DecayFit25.h"
#include "DecayFit26.h"
#include "DecayFitModel.h"
#include "DecayFitInRange.h"
#include "FirstPeriod.h"
#include "FitRange.h"

namespace {

using namespace mle_setup;

/*! Objective indices, in the declared order of the `objective` category. */
enum Objective { kPoissonMle = 0, kP2sMle, kNeymanLsq, kGehrelsLsq };


/*!
 * \brief What the four Fit2x estimators share.
 *
 * Holds the immutable setup and builds the `[period, g, l1, l2,
 * convolution_stop]` corrections array the kernels take, once, at construction.
 */
class MleDecayModelBase : public DecayFitModel {

protected:
    std::vector<double> setup_;
    std::vector<double> corrections_;   // as the kernels expect them
    double bifl_flag_;                  // -1 discounts background photons, else 0
    double p2s_flag_;                   // 1 scores the P+2S sum
    int objective_ = kPoissonMle;       // registry objective, handed to the kernels via the context

public:

    MleDecayModelBase(const std::vector<double> &setup, const std::vector<double> & /*irf*/)
        : setup_(setup) {
        const double objective = setup_at(setup_, kObjective, kPoissonMle);
        corrections_ = {
            setup_at(setup_, kPeriod, 0.0),
            setup_at(setup_, kGFactor, 1.0),
            setup_at(setup_, kL1, 0.0),
            setup_at(setup_, kL2, 0.0),
            setup_at(setup_, kConvolutionStop, -1.0),
        };
        // The kernels read these two as sign/magnitude flags out of the packed
        // parameter vector; the interface carries them as named setup instead.
        bifl_flag_ = setup_at(setup_, kSoftBifl, 1.0) != 0.0 ? -1.0 : 0.0;
        p2s_flag_ = (static_cast<int>(objective) == kP2sMle) ? 1.0 : 0.0;
        objective_ = static_cast<int>(objective);
        if (objective_ < kPoissonMle || objective_ > kGehrelsLsq) objective_ = kPoissonMle;
    }

    /*!
     * \brief Fill \p ctx and the integer counts for one evaluation.
     *
     * The counts conversion happens here, once per fit, rather than in the
     * statistics: `DecayFitProblem` stores `double` because pooled or rebinned
     * data is not integral, while the Poisson statistics index a factorial table
     * by count. Converting at the boundary keeps both true.
     */
    void bind(DecayFitProblem &problem, std::vector<int> &counts,
              std::vector<double> &corrections, DecayFitContext &ctx) const {
        problem.require_valid();
        ctx.objective = objective_;   // 0 poisson, 1 p2s, 2 neyman, 3 gehrels
        init_fact();   // idempotent (call_once); wcm_p2s needs the table
        const std::size_t n = problem.data.size();
        counts.resize(n);
        for (std::size_t i = 0; i < n; ++i) {
            counts[i] = static_cast<int>(problem.data[i]);
        }
        if (problem.model.size() != n) problem.model.assign(n, 0.0);

        // `convolution_stop = -1` means "to the end of the IRF". The kernels
        // never understood that sentinel — the Python constructor resolved it
        // before they saw it — and an unresolved -1 stops the convolution
        // immediately, yielding an identically zero model rather than an error.
        // Resolving it here is what makes -1 mean the same thing to every caller.
        corrections = corrections_for(problem);

        ctx.problem = &problem;
        ctx.counts = counts.data();
        ctx.corrections = corrections.data();
        // The kernels' "Nchannels" is bins per polarization, which is exactly
        // n_bins; the old container inferred it as size()/2 and so only ever
        // worked for two-channel data.
        ctx.n_bins = problem.n_bins;
        ctx.dt = setup_at(setup_, kDt, problem.dt);
        problem.dt = ctx.dt;
        ctx.range = range_of(problem);
    }

    /*!
     * \brief Hard bounds per parameter, from the priors on the constraints.
     *
     * A bound *is* a uniform prior here, so the box the optimiser sees is the
     * prior's support and there is no second bounds concept that could disagree
     * with it. Returns false when no prior bounds anything, so the caller can
     * leave the context's pointers null and the kernels skip the work entirely.
     */
    static bool bounds_from_priors(const DecayFitConstraints &constraints,
                                   int n_params,
                                   std::vector<double> &lower,
                                   std::vector<double> &upper) {
        const double inf = std::numeric_limits<double>::infinity();
        lower.assign(static_cast<std::size_t>(n_params), -inf);
        upper.assign(static_cast<std::size_t>(n_params), inf);
        bool any = false;
        for (int i = 0; i < n_params; ++i) {
            const auto prior = constraints.prior(i);
            if (!prior) continue;
            const auto support = prior->support();
            lower[static_cast<std::size_t>(i)] = support.first;
            upper[static_cast<std::size_t>(i)] = support.second;
            if (std::isfinite(support.first) || std::isfinite(support.second)) any = true;
        }
        return any;
    }

    /*! Point \p ctx at \p lower / \p upper when any prior actually bounds. */
    static void bind_bounds(const DecayFitConstraints &constraints, int n_params,
                            std::vector<double> &lower, std::vector<double> &upper,
                            DecayFitContext &ctx) {
        if (bounds_from_priors(constraints, n_params, lower, upper)) {
            ctx.lower = lower.data();
            ctx.upper = upper.data();
        }
    }

    /*! Legacy `fixed` mask for the kernels, derived from the link vector. */
    static std::vector<short> fixed_mask(const DecayFitConstraints &constraints,
                                         int n_params) {
        std::vector<short> fixed(static_cast<std::size_t>(n_params), 0);
        for (int i = 0; i < n_params; ++i) {
            // A linked slot is not free to this kernel: the shared value is
            // driven from outside, so the kernel must hold it where it is.
            fixed[static_cast<std::size_t>(i)] = constraints.code(i) != 0 ? 1 : 0;
        }
        return fixed;
    }

    /*! `corrections` for \p problem: -1, and a stop after the last bin, is the last bin. */
    std::vector<double> corrections_for(const DecayFitProblem &problem) const {
        std::vector<double> corrections = corrections_;
        const double last = static_cast<double>(problem.n_bins - 1);
        if (corrections.size() > 4 && (corrections[4] < 0.0 || corrections[4] > last)) {
            corrections[4] = last;
        }
        return corrections;
    }

    bool supports_lnprob() const override { return true; }

    /*! The objective the kernel scores with. */
    virtual int statistic() const { return objective_; }
    /*! Channels a kernel divides its score by, per bin: a pair counts as one, except in fit26. */
    virtual double channels_per_bin() const { return 1.0; }

    /*!
     * The kernels return chi2, or -ln P without the terms that no parameter changes, per
     * channel. The soft-BIFL term is in the score.
     */
    double log_likelihood(double score, const DecayFitProblem &p) const override {
        const FitRange range = range_of(p);
        const double sum = score * range.width() * channels_per_bin();
        if (statistic() == kNeymanLsq || statistic() == kGehrelsLsq) return -0.5 * sum;
        double left_out = 0.0;
        for (std::size_t first = 0; first < p.data.size(); first += static_cast<std::size_t>(p.n_bins))
            for (std::size_t i = first + range.first; i < first + range.last; ++i) {
                left_out += p.model[i];
                // wcm_p2s has the factorials
                if (statistic() == kPoissonMle) left_out += std::lgamma(static_cast<int>(p.data[i]) + 1.0);
            }
        return -sum - left_out;
    }

    /*! One unit of the score is the score of all channels of the range: see `log_likelihood`. */
    double log_likelihood_per_score(const DecayFitProblem &p) const override {
        const double channels = range_of(p).width() * channels_per_bin();
        return statistic() == kNeymanLsq || statistic() == kGehrelsLsq ? -0.5 * channels : -channels;
    }

    /*! What FirstPeriodOnly asks a model for. */
    double period() const { return setup_at(setup_, kPeriod, 0.0); }
    double channel_width(const DecayFitProblem &p) const { return setup_at(setup_, kDt, p.dt); }
    /*! gamma is the share of the background photons: the sum of the pattern is given. */
    static bool background_is_a_share() { return true; }

    /*! The channels that are compared: what the setup and the problem both allow. */
    FitRange range_of(const DecayFitProblem &p) const {
        return fit_range(p, setup_at(setup_, kFitStart, 0.0), setup_at(setup_, kFitStop, -1.0));
    }

    /*! True when the model is a mixture of the two patterns, not a decay behind a response. */
    static constexpr bool kResponseIsPattern = false;
};


/*!
 * \brief Fits the range of a problem: `fit_start` to `fit_stop` in each polarisation.
 *
 * The kernels sum counts, signal and background over all channels they are given, so
 * a range takes more than leaving terms out of a score: photons outside are taken away,
 * the background pattern is that of the range, and the kernels normalise the signal over
 * it (`DecayFitContext::range`). The reported score is per fitted channel. With the whole
 * axis the model is called as it is.
 */
template <class Model>
class InRange : public Model {
    static DecayFitProblem in_range(const DecayFitProblem &p, const FitRange &range) {
        DecayFitProblem q = p;
        for (std::size_t i = 0; i < q.data.size(); ++i) {
            const int bin = static_cast<int>(i % static_cast<std::size_t>(p.n_bins));
            if (bin < range.first || bin >= range.last) q.data[i] = 0.0;
        }
        q.background_count *= pattern_in_range(q.background, p.n_bins, range);
        if (Model::kResponseIsPattern) pattern_in_range(q.irf, p.n_bins, range);
        return q;
    }

public:
    using Model::Model;

    double evaluate(const double *x, DecayFitProblem &p) const override {
        p.require_valid();
        const FitRange range = this->range_of(p);
        if (range.is_whole(p.n_bins)) return Model::evaluate(x, p);
        DecayFitProblem q = in_range(p, range);
        const double score = Model::evaluate(x, q);
        p.model = q.model;
        p.dt = q.dt;
        return score * range.per_fitted_channel(p.n_bins);
    }

    double fit(double *x, const DecayFitConstraints &c, DecayFitProblem &p, double *r) const override {
        p.require_valid();
        const FitRange range = this->range_of(p);
        if (range.is_whole(p.n_bins)) return Model::fit(x, c, p, r);
        DecayFitProblem q = in_range(p, range);
        const double score = Model::fit(x, c, q, r) * range.per_fitted_channel(p.n_bins);
        if (r != nullptr) r[0] = score;
        p.model = q.model;
        p.dt = q.dt;
        return score;
    }

    bool model_curve(const double *x, const DecayFitProblem &p, double *curve) const override {
        if (p.n_bins <= 0) return Model::model_curve(x, p, curve);
        const FitRange range = this->range_of(p);
        return Model::model_curve(x, range.is_whole(p.n_bins) ? p : in_range(p, range), curve);
    }
};


/*! \brief One lifetime plus a time-resolved anisotropy. */
class Fit23Model : public MleDecayModelBase {
public:
    using MleDecayModelBase::MleDecayModelBase;

    const char *name() const override { return "fit23"; }
    int n_parameters(const DecayFitProblem &) const override { return 4; }
    int n_results(const DecayFitProblem &) const override { return 5; }

    double evaluate(const double *x, DecayFitProblem &problem) const override {
        std::vector<int> counts;
        std::vector<double> corrections;
        DecayFitContext ctx;
        bind(problem, counts, corrections, ctx);
        double packed[8] = {x[0], x[1], x[2], x[3], bifl_flag_, p2s_flag_, 0.0, 0.0};
        // Everything held: an evaluation asks for the score *at these values*,
        // so nothing may be re-derived from the data.
        short fixed[4] = {1, 1, 1, 1};
        return DecayFit23::evaluate(packed, fixed, &ctx);
    }

    bool model_curve(const double *x, const DecayFitProblem &problem,
                     double *curve) const override {
        if (problem.irf.empty() || problem.background.empty()) return false;
        std::vector<double> corrections = corrections_for(problem);
        // The parameters go to the model as given: `correct_input` re-derives rho
        // from integrated signals, which do not exist without data.
        double param[4] = {x[0], x[1], x[2], x[3]};
        modelf23_in_range(param,
                          const_cast<double *>(problem.irf.data()),
                          const_cast<double *>(problem.background.data()),
                          problem.n_bins, problem.dt, corrections.data(), curve, range_of(problem));
        return true;
    }

    double fit(double *x, const DecayFitConstraints &constraints,
               DecayFitProblem &problem, double *results) const override {
        std::vector<int> counts;
        std::vector<double> corrections;
        DecayFitContext ctx;
        bind(problem, counts, corrections, ctx);

        double packed[8] = {x[0], x[1], x[2], x[3], bifl_flag_, p2s_flag_, 0.0, 0.0};
        std::vector<short> fixed = fixed_mask(constraints, 4);
        std::vector<double> lower, upper;
        bind_bounds(constraints, 4, lower, upper, ctx);

        double two_istar;
        double row[7] = {0, 0, 0, 0, 0, 0, 0};
        // The unpolarized tau-only specialisation is an internal optimisation,
        // not a separate entry point: a caller asks for a fit and gets whichever
        // path applies.
        if (DecayFit23::fit_tau_only_unpolarized_row(
                problem.data.data(), static_cast<int>(problem.data.size()),
                packed, 4, fixed.data(), static_cast<int>(fixed.size()),
                bifl_flag_, p2s_flag_, &ctx, row, 7, true)) {
            for (int i = 0; i < 4; ++i) x[i] = row[i];
            two_istar = row[4];
            if (results != nullptr) {
                results[0] = two_istar;
                results[1] = (x[0] >= 0.0 && !ctx.at_bound) ? 1.0 : 0.0;
                results[2] = 0.0;      // the closed-form path does not iterate
                results[3] = row[5];
                results[4] = row[6];
            }
            return two_istar;
        }

        two_istar = DecayFit23::fit(packed, fixed.data(), &ctx);
        for (int i = 0; i < 4; ++i) x[i] = packed[i];
        if (results != nullptr) {
            results[0] = two_istar;
            results[1] = (packed[0] >= 0.0 && !ctx.at_bound) ? 1.0 : 0.0;
            results[2] = static_cast<double>(ctx.iterations);
            results[3] = packed[6];
            results[4] = packed[7];
        }
        return two_istar;
    }
};


/*! \brief Two lifetimes with a mixing fraction, scatter and an offset. */
class Fit24Model : public MleDecayModelBase {
public:
    Fit24Model(const std::vector<double> &setup, const std::vector<double> &irf)
        : MleDecayModelBase(setup, irf) {
        // A setup without this slot means the default of fit24, which is off.
        if (setup_at(setup_, kSoftBifl, 0.0) != 0.0)
            throw std::invalid_argument(
                "fit24 has no soft-BIFL term: set soft_bifl_scatter_flag to false. "
                "fit24 fits the background share gamma itself; fit23 and fit25 have the term");
        bifl_flag_ = 0.0;
    }

    const char *name() const override { return "fit24"; }
    int n_parameters(const DecayFitProblem &) const override { return 5; }
    int n_results(const DecayFitProblem &) const override { return 5; }

    double evaluate(const double *x, DecayFitProblem &problem) const override {
        std::vector<int> counts;
        std::vector<double> corrections;
        DecayFitContext ctx;
        bind(problem, counts, corrections, ctx);
        double packed[8] = {x[0], x[1], x[2], x[3], x[4], bifl_flag_, 0.0, 0.0};
        short fixed[5] = {1, 1, 1, 1, 1};
        return DecayFit24::evaluate(packed, fixed, &ctx);
    }

    bool model_curve(const double *x, const DecayFitProblem &problem,
                     double *curve) const override {
        if (problem.irf.empty() || problem.background.empty()) return false;
        std::vector<double> corrections = corrections_for(problem);
        double param[5] = {x[0], x[1], x[2], x[3], x[4]};
        modelf24_in_range(param,
                          const_cast<double *>(problem.irf.data()),
                          const_cast<double *>(problem.background.data()),
                          problem.n_bins, problem.dt, corrections.data(), curve, range_of(problem));
        return true;
    }

    double fit(double *x, const DecayFitConstraints &constraints,
               DecayFitProblem &problem, double *results) const override {
        std::vector<int> counts;
        std::vector<double> corrections;
        DecayFitContext ctx;
        bind(problem, counts, corrections, ctx);
        double packed[8] = {x[0], x[1], x[2], x[3], x[4], bifl_flag_, 0.0, 0.0};
        std::vector<short> fixed = fixed_mask(constraints, 5);
        std::vector<double> lower, upper;
        bind_bounds(constraints, 5, lower, upper, ctx);
        const double two_istar = DecayFit24::fit(packed, fixed.data(), &ctx);
        for (int i = 0; i < 5; ++i) x[i] = packed[i];
        if (results != nullptr) {
            results[0] = two_istar;
            results[1] = (packed[0] >= 0.0) ? 1.0 : 0.0;
            results[2] = static_cast<double>(ctx.iterations);
            results[3] = packed[6];
            results[4] = packed[7];
        }
        return two_istar;
    }
};


/*! \brief Picks whichever of four fixed lifetimes best describes the decay. */
class Fit25Model : public MleDecayModelBase {
public:
    using MleDecayModelBase::MleDecayModelBase;

    const char *name() const override { return "fit25"; }
    /*! The kernel takes P+2S for the Poisson objective, too. */
    int statistic() const override { return objective_ == kPoissonMle ? kP2sMle : objective_; }
    int n_parameters(const DecayFitProblem &) const override { return 6; }
    int n_results(const DecayFitProblem &) const override { return 6; }

    double evaluate(const double *x, DecayFitProblem &problem) const override {
        std::vector<int> counts;
        std::vector<double> corrections;
        DecayFitContext ctx;
        bind(problem, counts, corrections, ctx);
        double packed[9] = {x[0], x[1], x[2], x[3], x[4], x[5], bifl_flag_, 0.0, 0.0};
        short fixed[6] = {1, 1, 1, 1, 1, 1};
        return DecayFit25::evaluate(packed, fixed, &ctx);
    }

    double fit(double *x, const DecayFitConstraints &constraints,
               DecayFitProblem &problem, double *results) const override {
        std::vector<int> counts;
        std::vector<double> corrections;
        DecayFitContext ctx;
        bind(problem, counts, corrections, ctx);
        const double candidates[4] = {x[0], x[1], x[2], x[3]};
        double packed[9] = {x[0], x[1], x[2], x[3], x[4], x[5], bifl_flag_, 0.0, 0.0};
        std::vector<short> fixed = fixed_mask(constraints, 6);
        std::vector<double> lower, upper;
        bind_bounds(constraints, 6, lower, upper, ctx);
        const double two_istar = DecayFit25::fit(packed, fixed.data(), &ctx);
        for (int i = 0; i < 6; ++i) x[i] = packed[i];
        if (results != nullptr) {
            results[0] = two_istar;
            results[1] = (packed[0] >= 0.0) ? 1.0 : 0.0;
            results[2] = static_cast<double>(ctx.iterations);
            // This model classifies rather than measures, so which candidate won
            // is the answer. It used to be recoverable only by comparing the
            // returned lifetime back against the four inputs.
            results[3] = -1.0;
            for (int i = 0; i < 4; ++i) {
                if (candidates[i] == packed[0]) { results[3] = i; break; }
            }
            results[4] = packed[7];
            results[5] = packed[8];
        }
        return two_istar;
    }
};


/*!
 * Scalar observations use the marginal of a symmetric auxiliary two-channel
 * model. Only the first channel holds observations: each photon is counted once.
 * Equal model halves make the extra channel-label likelihood a parameter-independent
 * constant. The public curve and goodness are computed after marginalization.
 */
template<class Model>
class ScalarCapable : public Model {
    std::vector<double> scalar_setup(const DecayFitProblem &p) const {
        std::vector<double> s = {p.dt, p.n_bins * p.dt, 1.0, 0.0, 0.0, -1.0, 0.0,
                                 0.0, static_cast<double>(p.fit_start), static_cast<double>(p.fit_stop)};
        s.resize(std::max(s.size(), this->setup_.size()), 0.0);
        std::copy(this->setup_.begin(), this->setup_.end(), s.begin());
        s[kGFactor] = 1.0; s[kL1] = s[kL2] = 0.0;
        s[kSoftBifl] = 0.0;
        if (static_cast<int>(s[kObjective]) == kP2sMle) s[kObjective] = kPoissonMle;
        return s;
    }
    DecayFitProblem expanded(const DecayFitProblem &p) const {
        p.require_valid();
        DecayFitProblem q(2, p.n_bins, p.dt);
        q.fit_start = p.fit_start; q.fit_stop = p.fit_stop;
        std::copy(p.data.begin(), p.data.end(), q.data.begin());
        for (const auto *src : {&p.irf, &p.background}) {
            auto &dst = src == &p.irf ? q.irf : q.background;
            dst.resize(2 * p.n_bins, 0.0);
            for (int i = 0; i < p.n_bins && i < static_cast<int>(src->size()); ++i)
                dst[i] = dst[p.n_bins + i] = (*src)[i] * 0.5;
        }
        return q;
    }
    void scalar_parameters(std::vector<double> &x, DecayFitConstraints *c = nullptr) const {
        auto hold = [&](int i, double v) {
            x[i] = v;
            if (c) {
                if (c->link.size() < x.size()) c->link.resize(x.size(), 0);
                c->link[i] = -1;
                if (i < static_cast<int>(c->priors.size())) c->priors[i].reset();
            }
        };
        if (std::string(this->name()) == "fit23") { hold(2, 0.0); hold(3, 1.0); }
        if (std::string(this->name()) == "fit25") hold(5, 0.0);
    }
    double project(DecayFitProblem &p, const DecayFitProblem &q) const {
        p.model.resize(p.n_bins);
        double score = 0.0;
        const FitRange range = this->range_of(p);
        std::fill(p.model.begin(), p.model.end(), 0.0);
        for (int i = range.first; i < range.last; ++i) {
            const double expected = std::max(q.model[i] + q.model[p.n_bins + i], 1e-300);
            p.model[i] = expected;
            const double observed = p.data[i];
            if (this->objective_ == kNeymanLsq)
                score += (observed - expected) * (observed - expected) / std::max(1.0, observed);
            else if (this->objective_ == kGehrelsLsq) {
                const double sigma = 1 + std::sqrt(observed + .75);
                score += (observed - expected) * (observed - expected) / (sigma * sigma);
            } else
                score += 2 * (expected - observed + (observed > 0 ? observed * std::log(observed / expected) : 0));
        }
        return score / range.width();
    }
public:
    using Model::Model;
    double evaluate(const double *x, DecayFitProblem &p) const override {
        if (p.n_channels != 1) return Model::evaluate(x, p);
        auto q = expanded(p);
        std::vector<double> v(x, x + this->n_parameters(p)); scalar_parameters(v);
        Model neutral(scalar_setup(p), q.irf);
        if (std::string(this->name()) == "fit25") {
            const InRange<Fit23Model> forward(scalar_setup(p), q.irf);
            const double args[] = {v[0], v[4], 0.0, 1.0};
            forward.model_curve(args, q, q.model.data());
            const FitRange range = this->range_of(p);
            double total = 0.0;
            for (int i = range.first; i < range.last; ++i) total += p.data[i];
            for (double &value : q.model) value *= total;
        } else {
            neutral.evaluate(v.data(), q);
        }
        return project(p, q);
    }
    double log_likelihood(double score, const DecayFitProblem &p) const override {
        if (p.n_channels != 1) return Model::log_likelihood(score, p);
        const FitRange range = this->range_of(p);
        const bool squares = this->objective_ == kNeymanLsq || this->objective_ == kGehrelsLsq;
        return squares ? -0.5 * score * range.width() : poisson_log_likelihood(p, range);
    }
    /*! One detector: the score is chi2 or the Poisson deviance, per channel. */
    double log_likelihood_per_score(const DecayFitProblem &p) const override {
        if (p.n_channels != 1) return Model::log_likelihood_per_score(p);
        return -0.5 * this->range_of(p).width();
    }
    double fit(double *x, const DecayFitConstraints &c, DecayFitProblem &p, double *r) const override {
        if (p.n_channels != 1) return Model::fit(x, c, p, r);
        auto q = expanded(p); auto held = c;
        std::vector<double> v(x, x + this->n_parameters(p)); scalar_parameters(v, &held);
        Model neutral(scalar_setup(p), q.irf);
        neutral.fit(v.data(), held, q, r);
        std::copy(v.begin(), v.end(), x);
        const double score = project(p, q);
        if (r) {
            r[0] = score;
            const int n = this->n_results(p);
            r[n - 2] = r[n - 1] = std::numeric_limits<double>::quiet_NaN();
        }
        return score;
    }
    bool model_curve(const double *x, const DecayFitProblem &p, double *curve) const override {
        if (p.n_channels != 1) return Model::model_curve(x, p, curve);
        auto q = expanded(p);
        std::vector<double> v(x, x + this->n_parameters(p)); scalar_parameters(v);
        Model neutral(scalar_setup(p), q.irf);
        bool ok = neutral.model_curve(v.data(), q, q.model.data());
        if (!ok && std::string(this->name()) == "fit25") {
            const InRange<Fit23Model> forward(scalar_setup(p), q.irf);
            double args[] = {v[0], v[4], 0.0, 1.0};
            ok = forward.model_curve(args, q, q.model.data());
        }
        if (ok) for (int i = 0; i < p.n_bins; ++i) curve[i] = q.model[i] + q.model[p.n_bins + i];
        return ok;
    }
};


/*! \brief Mixing fraction between two fixed reference patterns. */
class Fit26Model : public MleDecayModelBase {
public:
    using MleDecayModelBase::MleDecayModelBase;

    static constexpr bool kResponseIsPattern = true;

    const char *name() const override { return "fit26"; }
    double channels_per_bin() const override { return 2.0; }
    int n_parameters(const DecayFitProblem &) const override { return 1; }
    int n_results(const DecayFitProblem &) const override { return 3; }

    double evaluate(const double *x, DecayFitProblem &problem) const override {
        std::vector<int> counts;
        std::vector<double> corrections;
        DecayFitContext ctx;
        bind(problem, counts, corrections, ctx);
        double packed[2] = {x[0], 0.0};
        short fixed[1] = {1};
        return DecayFit26::evaluate(packed, fixed, &ctx);
    }

    bool model_curve(const double *x, const DecayFitProblem &problem,
                     double *curve) const override {
        if (problem.irf.empty() || problem.background.empty()) return false;
        // This model *is* a mixture of the two reference patterns, which the
        // problem already carries as irf and background. Each pattern is divided by
        // its sum, as in the fit, so the curve sums to 1.
        const double f = x[0];
        const std::size_t n = problem.total_size();
        double s1 = 0.0, s2 = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            s1 += problem.irf[i];
            s2 += problem.background[i];
        }
        s1 = 1.0 / s1; s2 = 1.0 / s2;
        for (std::size_t i = 0; i < n; ++i) {
            curve[i] = f * (problem.irf[i] * s1) + (1.0 - f) * (problem.background[i] * s2);
        }
        return true;
    }

    double fit(double *x, const DecayFitConstraints &constraints,
               DecayFitProblem &problem, double *results) const override {
        std::vector<int> counts;
        std::vector<double> corrections;
        DecayFitContext ctx;
        bind(problem, counts, corrections, ctx);
        double packed[2] = {x[0], 0.0};
        std::vector<short> fixed = fixed_mask(constraints, 1);
        std::vector<double> lower, upper;
        bind_bounds(constraints, 1, lower, upper, ctx);
        const double two_istar = DecayFit26::fit(packed, fixed.data(), &ctx);
        x[0] = packed[0];
        if (results != nullptr) {
            results[0] = two_istar;
            results[1] = std::isfinite(two_istar) ? 1.0 : 0.0;
            results[2] = static_cast<double>(ctx.iterations);
        }
        return two_istar;
    }
};


}  // namespace


/*!
 * \brief Register the MLE decay models.
 *
 * Named and called explicitly rather than run from a static initialiser: an
 * unreferenced initialiser lets the linker drop this whole object file out of
 * libtttrlib_static.a. See src/DecayFitModelRegistration.h.
 */
namespace {

// What registry("fit") / registry("fit_setup") say about this family. Declared
// here, next to the models that implement it, and registered through the one
// registry (register_algorithm_json) -- there is no registry literal to keep
// in step with the code any more. The parameter order in `params_schema` IS
// the flat initial_values layout (DecayFitSetup.cpp derives it from here), so
// these blocks are normative, not documentation.
const char* const kFit23Entry = R"JSON({
  "name": "fit23",
  "operation_type": "tcspc_fitting",
  "api": ["DecayFit2"],
  "n_patterns": 0,
  "label": "Single lifetime + anisotropy (Fit23)",
  "summary": "Poisson MLE of one fluorescence lifetime with time-resolved anisotropy.",
  "description": "The single-molecule burst-MLE workhorse. Fits one lifetime to a polarization-resolved (Jordi VV|VH) decay by maximum likelihood, jointly modelling the anisotropy decay so the parallel and perpendicular channels are described together. Scatter (gamma) and anisotropy (r0, rho) are barely identifiable from a short burst decay against an auto-extracted background, so only tau is free by default; free the others when a measured IRF/background makes them meaningful. tau, gamma, r0, rho map to initial_values in that order.",
  "setup": {
    "category": "fit_setup",
    "name": "mle"
  },
  "params_schema": {
    "type": "object",
    "required": [
      "tau",
      "gamma",
      "r0",
      "rho"
    ],
    "properties": {
      "tau": {
        "type": "number",
        "title": "Lifetime tau (ns)",
        "default": 2.0,
        "minimum": 0.01,
        "maximum": 20.0,
        "unit": "ns",
        "fixed_default": false,
        "description": "Fluorescence lifetime. The one parameter fit by default."
      },
      "gamma": {
        "type": "number",
        "title": "Scatter fraction",
        "default": 0.1,
        "minimum": 0.0,
        "maximum": 1.0,
        "fixed_default": true,
        "description": "Fraction of the signal explained by the background/scatter pattern rather than the decay. Not identifiable against an auto-extracted (scatter-shaped) background, so fixed by default."
      },
      "r0": {
        "type": "number",
        "title": "Fundamental anisotropy r0",
        "default": 0.38,
        "minimum": -0.2,
        "maximum": 0.4,
        "fixed_default": true,
        "description": "Anisotropy at time zero, set by the dye's absorption/emission dipole angle (0.4 for parallel dipoles). fit and fit_many do not search it: it keeps its start value, also when it is free. fit_linked searches it when it is free."
      },
      "rho": {
        "type": "number",
        "title": "Rotational correlation time rho (ns)",
        "default": 1.22,
        "minimum": 0.01,
        "maximum": 100.0,
        "unit": "ns",
        "fixed_default": true,
        "description": "Rotational correlation time of the anisotropy decay. Fixed, it is used as given. Free, fit and fit_many do not search it: it follows from the lifetime, r0 and the steady-state anisotropy r of the photon numbers by the Perrin equation, rho = tau / (r0 / r - 1), and is 0.0001 ns when r is not between 0 and r0. fit_linked searches it when it is free."
      }
    }
  },
  "supports_lnprob": true,
  "supports_gradient": false,
  "results_schema": {
    "type": "object",
    "properties": {
      "twoIstar": {
        "type": "number",
        "title": "2I*",
        "description": "Goodness of the optimised fit: -2 ln(L(C|M)/L(C|C)), the Poisson deviance against a perfectly fitting model. Around 1 for a good fit to counting data; large values mean the model cannot describe the decay."
      },
      "converged": {
        "type": "boolean",
        "title": "Converged",
        "description": "False when the search stopped at its limit of iterations (tau is then -1), and when the search of the lifetime alone ended at a limit of the lifetime: 0.001 ns or the excitation period. True otherwise. Carried as 0.0 or 1.0 in the flat result vector."
      },
      "iterations": {
        "type": "integer",
        "title": "Iterations",
        "description": "Objective evaluations the optimiser needed. A row that ran to the limit is worth looking at even when its 2I* looks acceptable."
      },
      "r_scatter": {
        "type": "number",
        "title": "Anisotropy (scatter-corrected)",
        "description": "Steady-state anisotropy computed from the integrated signals after removing the background/scatter contribution."
      },
      "r_experimental": {
        "type": "number",
        "title": "Anisotropy (uncorrected)",
        "description": "Steady-state anisotropy computed from the raw integrated signals, without background subtraction."
      }
    }
  }
})JSON";

const char* const kFit24Entry = R"JSON({
  "name": "fit24",
  "operation_type": "tcspc_fitting",
  "api": ["DecayFit2"],
  "n_patterns": 0,
  "label": "Bi-exponential (Fit24)",
  "setup_defaults": {"soft_bifl_scatter_flag": false},
  "summary": "Poisson MLE of two lifetimes with a mixing fraction, scatter and a constant offset.",
  "description": "Two-lifetime maximum-likelihood fit for a decay that a single exponential cannot describe — a mixture of two states (e.g. FRET and no-FRET donor populations) with distinct lifetimes. The second component's amplitude fraction A2, a scatter fraction gamma and a constant offset are fit alongside the two lifetimes. Parameters map to initial_values as [tau1, gamma, tau2, A2, offset].",
  "setup": {
    "category": "fit_setup",
    "name": "mle"
  },
  "params_schema": {
    "type": "object",
    "required": [
      "tau1",
      "gamma",
      "tau2",
      "A2",
      "offset"
    ],
    "properties": {
      "tau1": {
        "type": "number",
        "title": "Lifetime 1 tau1 (ns)",
        "default": 1.0,
        "minimum": 0.01,
        "maximum": 20.0,
        "unit": "ns",
        "fixed_default": false,
        "description": "First (shorter) fluorescence lifetime."
      },
      "gamma": {
        "type": "number",
        "title": "Scatter fraction",
        "default": 0.0,
        "minimum": 0.0,
        "maximum": 1.0,
        "fixed_default": false,
        "description": "Share of the background pattern in the model curve, 0 to 0.999. The decay has the share 1 - gamma; the pattern is scaled to the sum 1 first."
      },
      "tau2": {
        "type": "number",
        "title": "Lifetime 2 tau2 (ns)",
        "default": 4.0,
        "minimum": 0.01,
        "maximum": 20.0,
        "unit": "ns",
        "fixed_default": false,
        "description": "Second (longer) fluorescence lifetime."
      },
      "A2": {
        "type": "number",
        "title": "Fraction of tau2",
        "default": 0.5,
        "minimum": 0.0,
        "maximum": 1.0,
        "fixed_default": false,
        "description": "Amplitude fraction of the second lifetime component."
      },
      "offset": {
        "type": "number",
        "title": "Constant offset",
        "default": 0.0,
        "minimum": 0.0,
        "maximum": 1000000.0,
        "fixed_default": true,
        "description": "Constant light as a share (no unit): offset divided by the number of fitted channels is added to every fitted channel of the model curve, which sums to 1 without it. 2 x offset is the constant light divided by the sum of decay and background."
      }
    }
  },
  "supports_lnprob": true,
  "supports_gradient": false,
  "results_schema": {
    "type": "object",
    "properties": {
      "twoIstar": {
        "type": "number",
        "title": "2I*",
        "description": "Poisson deviance of the optimised fit against a perfectly fitting model."
      },
      "converged": {
        "type": "boolean",
        "title": "Converged",
        "description": "False when the search stopped at its limit of iterations; tau1 and tau2 are then -1. True otherwise. Carried as 0.0 or 1.0."
      },
      "iterations": {
        "type": "integer",
        "title": "Iterations",
        "description": "Objective evaluations the optimiser needed."
      },
      "r_scatter": {
        "type": "number",
        "title": "Anisotropy (scatter-corrected)",
        "description": "Steady-state anisotropy from the integrated signals with the background/scatter contribution removed."
      },
      "r_experimental": {
        "type": "number",
        "title": "Anisotropy (uncorrected)",
        "description": "Steady-state anisotropy from the raw integrated signals."
      }
    }
  }
})JSON";

const char* const kFit25Entry = R"JSON({
  "name": "fit25",
  "operation_type": "tcspc_fitting",
  "api": ["DecayFit2"],
  "n_patterns": 0,
  "label": "Best of four fixed lifetimes (Fit25)",
  "summary": "Selects which of four fixed lifetimes best describes the decay.",
  "description": "A discrete selection rather than a continuous fit: the four lifetimes are held fixed, each is scored against the data, and the one best describing the decay is returned (with its scatter fraction). Useful when the sample is known to occupy one of a few discrete states and the goal is to classify rather than to measure a continuous lifetime. Parameters map to initial_values as [tau1, tau2, tau3, tau4, gamma, r0]; the four lifetimes are always fixed.",
  "setup": {
    "category": "fit_setup",
    "name": "mle"
  },
  "params_schema": {
    "type": "object",
    "required": [
      "tau1",
      "tau2",
      "tau3",
      "tau4",
      "gamma",
      "r0"
    ],
    "properties": {
      "tau1": {
        "type": "number",
        "title": "Candidate lifetime 1 (ns)",
        "default": 0.5,
        "minimum": 0.01,
        "maximum": 20.0,
        "unit": "ns",
        "fixed_default": true,
        "description": "First candidate lifetime (always fixed)."
      },
      "tau2": {
        "type": "number",
        "title": "Candidate lifetime 2 (ns)",
        "default": 1.5,
        "minimum": 0.01,
        "maximum": 20.0,
        "unit": "ns",
        "fixed_default": true,
        "description": "Second candidate lifetime (always fixed)."
      },
      "tau3": {
        "type": "number",
        "title": "Candidate lifetime 3 (ns)",
        "default": 2.5,
        "minimum": 0.01,
        "maximum": 20.0,
        "unit": "ns",
        "fixed_default": true,
        "description": "Third candidate lifetime (always fixed)."
      },
      "tau4": {
        "type": "number",
        "title": "Candidate lifetime 4 (ns)",
        "default": 4.0,
        "minimum": 0.01,
        "maximum": 20.0,
        "unit": "ns",
        "fixed_default": true,
        "description": "Fourth candidate lifetime (always fixed)."
      },
      "gamma": {
        "type": "number",
        "title": "Scatter fraction",
        "default": 0.0,
        "minimum": 0.0,
        "maximum": 1.0,
        "fixed_default": false,
        "description": "Fraction of the signal explained by the background/scatter pattern."
      },
      "r0": {
        "type": "number",
        "title": "Fundamental anisotropy r0",
        "default": 0.38,
        "minimum": 0.0,
        "maximum": 0.4,
        "fixed_default": true,
        "description": "Fundamental anisotropy (fixed input; part of the initial_values vector)."
      }
    }
  },
  "supports_lnprob": true,
  "supports_gradient": false,
  "results_schema": {
    "type": "object",
    "properties": {
      "twoIstar": {
        "type": "number",
        "title": "2I*",
        "description": "Poisson deviance of the winning candidate against a perfectly fitting model."
      },
      "converged": {
        "type": "boolean",
        "title": "Converged",
        "description": "Whether the scatter optimisation for the winning candidate reached its tolerance. Carried as 0.0 or 1.0."
      },
      "iterations": {
        "type": "integer",
        "title": "Iterations",
        "description": "Objective evaluations summed over the candidates scored."
      },
      "selected_index": {
        "type": "integer",
        "title": "Winning candidate",
        "description": "Which of the four candidate lifetimes best described the decay, as a 0-based index. This model classifies rather than measures, so the index is the answer; previously it could only be recovered by comparing the returned lifetime against the four inputs."
      },
      "r_scatter": {
        "type": "number",
        "title": "Anisotropy (scatter-corrected)",
        "description": "Steady-state anisotropy with the background/scatter contribution removed."
      },
      "r_experimental": {
        "type": "number",
        "title": "Anisotropy (uncorrected)",
        "description": "Steady-state anisotropy from the raw integrated signals."
      }
    }
  }
})JSON";

const char* const kFit26Entry = R"JSON({
  "name": "fit26",
  "operation_type": "tcspc_fitting",
  "api": ["DecayFit2"],
  "n_patterns": 2,
  "label": "Two-pattern mixture (Fit26)",
  "summary": "Fits the mixing fraction between two fixed reference patterns.",
  "description": "A one-parameter mixture: the model is a linear combination of two fixed reference decay patterns and only their mixing fraction x1 is fit. Used for species fractioning when the pure-component decays are known (e.g. two conformational states measured separately). The single parameter maps to initial_values as [x1].",
  "setup": {
    "category": "fit_setup",
    "name": "mle"
  },
  "params_schema": {
    "type": "object",
    "required": [
      "x1"
    ],
    "properties": {
      "x1": {
        "type": "number",
        "title": "Fraction of pattern 1",
        "default": 0.5,
        "minimum": 0.0,
        "maximum": 1.0,
        "fixed_default": false,
        "description": "Amplitude fraction of the first reference pattern; the second is 1 - x1."
      }
    }
  },
  "supports_lnprob": true,
  "supports_gradient": false,
  "results_schema": {
    "type": "object",
    "properties": {
      "twoIstar": {
        "type": "number",
        "title": "2I*",
        "description": "Poisson deviance of the optimised mixture against a perfectly fitting model."
      },
      "converged": {
        "type": "boolean",
        "title": "Converged",
        "description": "Whether the optimiser reached its tolerance. Carried as 0.0 or 1.0."
      },
      "iterations": {
        "type": "integer",
        "title": "Iterations",
        "description": "Objective evaluations the optimiser needed."
      }
    }
  }
})JSON";

const char* const kMleSetupEntry = R"JSON({
  "name": "mle",
  "operation_type": "tcspc_fitting",
  "api": ["DecayFitProblem", "DecayFitConstraints", "DecayFitOutcome", "DecayFitBatchOutcome", "DecayFitLinkedOutcome", "fit_linked", "fit_image", "fit_names", "result_names", "results_as_dict", "parameter_vector", "setup_vector", "default_links", "decay_fit_names", "decay_fit_parameter_names", "decay_fit_result_names", "decay_fit_setup_names", "decay_fit_setup_vector", "decay_fit_default_links", "decay_fit_is_registered", "install_plugin_decay_fits"],
  "label": "MLE decay-model construction inputs",
  "summary": "Inputs set once when an MLE decay model is built (not optimised).",
  "description": "The instrument description and correction factors shared by every MLE decay model (fit23/24/25/26). Supplied to the model constructor. Fit23/24/25 accept a one-channel problem as a scalar decay without anisotropy, or a two-channel Jordi (VV|VH) problem; the IRF and background have the same length as the data. Referenced from each fit entry's 'setup' link.",
  "params_schema": {
    "type": "object",
    "required": [
      "dt",
      "period",
      "g_factor",
      "l1",
      "l2",
      "convolution_stop",
      "soft_bifl_scatter_flag",
      "p2s_twoIstar_flag"
    ],
    "properties": {
      "dt": {
        "type": "number",
        "title": "Micro-time bin width (ns)",
        "default": 0.032,
        "minimum": 1e-06,
        "maximum": 1000.0,
        "unit": "ns",
        "description": "Time width of one micro-time channel. tau is reported in these units, so it must be in nanoseconds for the lifetime to be in nanoseconds."
      },
      "period": {
        "type": "number",
        "title": "Excitation period (ns)",
        "default": 13.5,
        "minimum": 0.001,
        "maximum": 10000.0,
        "unit": "ns",
        "description": "Time between excitation pulses. The decay is convolved over one period (wrap-around), so a lifetime longer than the period cannot be measured. A time axis longer than the period is allowed: when no photon was counted after the first period, the channels there are left out of the fit."
      },
      "g_factor": {
        "type": "number",
        "title": "G-factor",
        "default": 1.0,
        "minimum": 0.0,
        "maximum": 100.0,
        "description": "Detection-efficiency ratio of the two detectors: VV divided by VH. fit23 and fit25 use it in the model curve, so a wrong value changes the fitted lifetime. fit24 scales each detector on its own and uses it only for the reported anisotropy."
      },
      "l1": {
        "type": "number",
        "title": "Mixing l1",
        "default": 0.0,
        "minimum": 0.0,
        "maximum": 1.0,
        "advanced": true,
        "description": "Depolarisation/mixing correction between the parallel and perpendicular detection channels."
      },
      "l2": {
        "type": "number",
        "title": "Mixing l2",
        "default": 0.0,
        "minimum": 0.0,
        "maximum": 1.0,
        "advanced": true,
        "description": "Second depolarisation/mixing correction factor."
      },
      "convolution_stop": {
        "type": "integer",
        "title": "Convolution stop (channel)",
        "default": -1,
        "minimum": -1,
        "maximum": 1000000,
        "advanced": true,
        "description": "Last micro-time channel included in the convolution. -1 uses the full IRF length."
      },
      "soft_bifl_scatter_flag": {
        "type": "boolean",
        "title": "Discount background photons",
        "default": true,
        "description": "When true the score of fit23 and fit25 takes the number of background photons into account (soft BIFL). fit24 has no such term: its default is false, and true raises an error. fit26 fits a mixture of two patterns and does not use the flag."
      },
      "objective": {
        "type": "string",
        "title": "Objective",
        "default": "poisson_mle",
        "enum": [
          "poisson_mle",
          "p2s_mle",
          "neyman_lsq",
          "gehrels_lsq"
        ],
        "entries_of": {
          "category": "objective"
        },
        "description": "Which statistic the fit minimises, by name from the 'objective' category. 'p2s_mle' scores the anisotropy-free sum P + 2S; the default scores the parallel and perpendicular channels individually in a global fit. Replaces the former p2s_twoIstar_flag, so that adding a statistic does not mean adding a flag to every model."
      },
      "fit_start": {
        "type": "integer",
        "title": "First fitted channel",
        "default": 0,
        "minimum": 0,
        "maximum": 1000000,
        "advanced": true,
        "description": "First micro-time channel that is compared with the data, in every detection channel. The response is still convolved over the whole axis; photon counts, signal and background are those of the range, and the model curve is 0 outside it. A range that cuts the rise or the start of the decay leaves too little of the anisotropy to derive rho from it: hold rho then."
      },
      "fit_stop": {
        "type": "integer",
        "title": "Last fitted channel",
        "default": -1,
        "minimum": -1,
        "maximum": 1000000,
        "advanced": true,
        "description": "One past the last micro-time channel that is compared with the data; -1 fits to the end."
      }
    }
  }
})JSON";


}  // namespace

/// Register the Fit2x registry entries (fit23..fit26 and the fit2x setup block). Idempotent.
void register_fit_descriptors_mle() {
    tttrlib::register_algorithm_json("fit", "fit23", kFit23Entry);
    tttrlib::register_algorithm_json("fit", "fit24", kFit24Entry);
    tttrlib::register_algorithm_json("fit", "fit25", kFit25Entry);
    tttrlib::register_algorithm_json("fit", "fit26", kFit26Entry);
    tttrlib::register_algorithm_json("fit_setup", "mle", kMleSetupEntry);
}

void register_decay_fit_models_mle() {
    register_decay_fit("fit23", [](const std::vector<double> &s, const std::vector<double> &irf) {
        return std::make_shared<const FirstPeriodOnly<ScalarCapable<InRange<Fit23Model>>>>(s, irf);
    });
    register_decay_fit("fit24", [](const std::vector<double> &s, const std::vector<double> &irf) {
        return std::make_shared<const FirstPeriodOnly<ScalarCapable<InRange<Fit24Model>>>>(s, irf);
    });
    register_decay_fit("fit25", [](const std::vector<double> &s, const std::vector<double> &irf) {
        return std::make_shared<const FirstPeriodOnly<ScalarCapable<InRange<Fit25Model>>>>(s, irf);
    });
    register_decay_fit("fit26", [](const std::vector<double> &s, const std::vector<double> &irf) {
        return std::make_shared<const InRange<Fit26Model>>(s, irf);
    });
}
