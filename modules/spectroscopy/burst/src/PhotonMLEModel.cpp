// SPDX-License-Identifier: BSD-3-Clause
// Decay-fit registry adapter for the global per-photon model.
#include "PhotonMLE.h"
#include "DecayFitDescriptors.h"
#include "DecayFitModel.h"
#include "FitRange.h"
#include "Registry.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <mutex>
#include <nlohmann/json.hpp>

namespace {
using nlohmann::json;
using namespace mle_setup;

/*!
 * Values that may follow the `mle` setup block; no schema declares them, and a setup
 * without them is complete. The first channel dates from the time when `fit_start` was
 * not read: the later of the two holds.
 */
enum After { kFirstChannel = kMleSetupSize, kPolarizationResolved };

class PhotonMLEModel final : public DecayFitModel {
    std::vector<double> setup_;
    std::shared_ptr<const DecayFitModel> forward_;

    bool is_scalar(const DecayFitProblem &p) const {
        return p.n_channels == 1 || setup_at(setup_, kPolarizationResolved, 1.0) == 0.0;
    }
public:
    PhotonMLEModel(const std::vector<double> &setup, const std::vector<double> &irf)
        : setup_(setup) {
        if (setup_.size() > kFitStart)
            setup_[kFitStart] = std::max(setup_at(setup_, kFitStart, 0.0), setup_at(setup_, kFirstChannel, 0.0));
        auto forward_setup = setup_;
        if (setup_at(setup_, kPolarizationResolved, 1.0) == 0.0 && forward_setup.size() > kL2) {
            forward_setup[kGFactor] = 1.0; forward_setup[kL1] = forward_setup[kL2] = 0.0;
        }
        forward_ = make_decay_fit("fit23", forward_setup, irf);
    }
    const char *name() const override { return "photonmle"; }
    int n_parameters(const DecayFitProblem &) const override { return 4; }
    int n_results(const DecayFitProblem &) const override { return 5; }
    double evaluate(const double *x, DecayFitProblem &p) const override {
        if (is_scalar(p)) {
            const double scalar_x[4] = {x[0], x[1], 0.0, 1.0};
            return forward_->evaluate(scalar_x, p);
        }
        return forward_->evaluate(x, p);
    }
    bool supports_lnprob() const override { return forward_->supports_lnprob(); }
    double log_likelihood(double score, const DecayFitProblem &p) const override {
        return forward_->log_likelihood(score, p);
    }
    bool model_curve(const double *x, const DecayFitProblem &p, double *curve) const override {
        if (is_scalar(p)) {
            const double scalar_x[4] = {x[0], x[1], 0.0, 1.0};
            return forward_->model_curve(scalar_x, p, curve);
        }
        return forward_->model_curve(x, p, curve);
    }
    double fit(double *x, const DecayFitConstraints &constraints, DecayFitProblem &p,
               double *results) const override {
        p.require_valid();
        if ((p.n_channels != 1 && p.n_channels != 2) || p.n_bins <= 0 || p.irf.size() != static_cast<size_t>(p.n_channels * p.n_bins) ||
            p.background.size() != p.irf.size())
            throw std::invalid_argument("PhotonMLE model requires VV/VH data, IRF and background");
        if (setup_at(setup_, kSoftBifl, 0.0) != 0.0)
            throw std::invalid_argument("PhotonMLE model does not support soft-BIFL");
        if (setup_at(setup_, kObjective, 0.0) != 0.0)
            throw std::invalid_argument("PhotonMLE model uses the global Poisson objective");
        for (int i = 0; i < 4; ++i)
            if (constraints.code(i) > 0 || constraints.prior(i))
                throw std::invalid_argument("PhotonMLE model does not support linked parameters or explicit priors");
        json cfg = {{"convolution_mode", "fit23"}, {"fit_mode", "photon"}, {"setup", setup_},
                    {"dt", setup_at(setup_, kDt, p.dt)}, {"n", p.n_bins},
                    {"irf", p.irf}, {"background", p.background},
                    {"x0", std::vector<double>(x, x + 4)},
                    {"link", {constraints.is_fixed(0) ? -1 : 0, constraints.is_fixed(1) ? -1 : 0,
                              constraints.is_fixed(2) ? -1 : 0, constraints.is_fixed(3) ? -1 : 0}},
                    {"free_r0", !constraints.is_fixed(2)},
                    {"rho_mode", constraints.is_fixed(3) ? "fixed" : "perrin"}, {"n_threads", 1}};
        const double convolution_stop = setup_at(setup_, kConvolutionStop, -1.0);
        if (convolution_stop >= 0) cfg["convolution_stop"] = static_cast<int>(convolution_stop);
        const FitRange range = fit_range(p, setup_at(setup_, kFitStart, 0.0), setup_at(setup_, kFitStop, -1.0));
        cfg["fit_start"] = range.first;
        cfg["fit_stop"] = range.last;
        cfg["two_istar_channels"] = range.width();
        cfg["conditional_window"] = true;
        cfg["polarization_resolved"] = !is_scalar(p);
        const std::string key = cfg.dump();
        static thread_local std::string last_key;
        static thread_local std::shared_ptr<tttrlib::PhotonMLE> cached;
        if (!cached || key != last_key) { cached = std::make_shared<tttrlib::PhotonMLE>(key); last_key = key; }
        std::vector<int> bins, counts;
        for (size_t i = 0; i < p.data.size(); ++i) {
            const double value = p.data[i];
            if (!std::isfinite(value) || value < 0 || value > std::numeric_limits<int>::max())
                throw std::invalid_argument("PhotonMLE model requires finite nonnegative photon counts");
            const int n = static_cast<int>(value);
            if (n) { bins.push_back(static_cast<int>(i)); counts.push_back(n); }
        }
        long long indptr[2] = {0, static_cast<long long>(bins.size())};
        auto out = cached->fit_csr(indptr, 2, bins.data(), static_cast<int>(bins.size()),
                                   counts.data(), static_cast<int>(counts.size()), p.n_bins);
        const char *names[4] = {"tau", "gamma", "r0", "rho"};
        for (int i = 0; i < 4; ++i) x[i] = out->f64.at(names[i])[0];
        const double objective = out->f64.at("two_istar")[0];
        if (results) {
            results[0] = objective;
            results[1] = static_cast<double>(out->i64.at("converged")[0]);
            results[2] = static_cast<double>(out->i64.at("iterations")[0]);
            results[3] = out->f64.at("r_scatter")[0];
            results[4] = out->f64.at("r_experimental")[0];
        }
        p.reset_model();
        double signal_x[4] = {x[0], 0.0, x[2], x[3]};
        if (std::isfinite(x[0]) && model_curve(signal_x, p, p.model.data())) {
            // The model is that of the range: its photons, zero outside.
            double count = 0.0, signal_sum = 0.0, background_sum = 0.0;
            for (int pol = 0; pol < p.n_channels; ++pol)
                for (int i = pol * p.n_bins + range.first; i < pol * p.n_bins + range.last; ++i) {
                    count += static_cast<int>(p.data[i]);
                    signal_sum += p.model[i];
                    background_sum += p.background[i];
                }
            if (signal_sum > 0.0) {
                for (int pol = 0; pol < p.n_channels; ++pol)
                    for (int i = pol * p.n_bins + range.first; i < pol * p.n_bins + range.last; ++i)
                        p.model[i] = count * ((1.0 - x[1]) * p.model[i] / signal_sum +
                            (background_sum > 0.0 ? x[1] * p.background[i] / background_sum : 0.0));
            }
        }
        return objective;
    }
};
} // namespace

namespace tttrlib {
void register_photon_mle_model() {
    static std::once_flag once;
    std::call_once(once, [] {
        register_decay_descriptors();
        auto entries = nlohmann::ordered_json::parse(registry_category_json("fit"));
        if (!entries.contains("fit23")) throw std::runtime_error("PhotonMLE: fit23 descriptor unavailable");
        auto descriptor = entries.at("fit23");
        descriptor["name"] = "photonmle";
        descriptor["label"] = "PhotonMLE (global lifetime and anisotropy)";
        descriptor["summary"] = "Global photon-wise lifetime fit with a shared IRF lookup table.";
        descriptor["description"] = "Fits the global polarized photon likelihood with a discrete IRF, background pattern and instrument corrections. Rotation may be held or derived by the Perrin relation. P+2S and soft-BIFL are not supported by this model.";
        descriptor["api"] = nlohmann::ordered_json::array({"PhotonMLE", "PhotonMLEResult", "register_photon_mle_model"});
        if (!register_algorithm_json("fit", "photonmle", descriptor.dump()))
            throw std::runtime_error("PhotonMLE: could not register model descriptor");
        register_decay_fit("photonmle", [](const std::vector<double> &s, const std::vector<double> &irf) {
            return std::make_shared<const PhotonMLEModel>(s, irf);
        });
    });
}
} // namespace tttrlib
