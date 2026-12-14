// SPDX-License-Identifier: BSD-3-Clause
#include "BurstSearchOnTimes.h"

#include <stdexcept>

#include "BurstSearchBayesianBlocks.h"
#include "BurstSearchMaxTree.h"
#include "TTTR.h"

namespace tttrlib {

namespace {

using Parameters = std::map<std::string, double>;

/// Takes parameters by name; what is left over at the end is unknown.
class Reader {
public:
    Reader(const std::string& algorithm, const Parameters& p) : algorithm_(algorithm), left_(p) {}
    template <class T> void operator()(const char* name, T& target) {
        const auto it = left_.find(name);
        if (it == left_.end()) return;
        target = static_cast<T>(it->second);
        left_.erase(it);
    }
    template <class E> void choice(const char* name, E& target) {
        int v = static_cast<int>(target);
        (*this)(name, v);
        target = static_cast<E>(v);
    }
    void done() const {
        if (!left_.empty())
            throw std::invalid_argument("burst search '" + algorithm_ + "' has no parameter '" +
                                        left_.begin()->first + "'");
    }
private:
    std::string algorithm_;
    Parameters left_;
};

MaxTreeBurstSettings maxtree_settings(const Parameters& p) {
    MaxTreeBurstSettings s;
    Reader r("maxtree", p);
    r("L", s.L); r("m", s.m); r("delta", s.delta); r("max_variation", s.max_variation);
    r("background_window", s.background_window); r("min_contrast", s.min_contrast);
    r("min_duration", s.min_duration); r("max_duration", s.max_duration);
    r("n_levels", s.n_levels); r("min_significance", s.min_significance);
    r.choice("significance_mode", s.significance_mode);
    r("max_false_alarm_rate", s.max_false_alarm_rate);
    r("background_off_ratio", s.background_off_ratio);
    r.done();
    return s;
}

BayesianBlocksBurstSettings blocks_settings(const Parameters& p) {
    BayesianBlocksBurstSettings s;
    Reader r("bayesian_blocks", p);
    r("L", s.L); r("m", s.m); r("p0", s.p0); r("trigger_contrast", s.trigger_contrast);
    r("pad_photons", s.pad_photons); r("max_region_photons", s.max_region_photons);
    r("min_significance", s.min_significance);
    r("max_false_alarm_rate", s.max_false_alarm_rate);
    r.choice("significance_mode", s.significance_mode);
    r.choice("trials_model", s.trials_model);
    r.done();
    return s;
}

// The defaults of the two below are those of the TTTR methods.
struct CusumSettings {
    int min_photons = 20;
    double background_cps = 0.0, signal_to_background_ratio = 4.0, alpha = 0.05, beta = 0.05;
};
CusumSettings cusum_settings(const Parameters& p) {
    CusumSettings s;
    Reader r("cusum_sprt", p);
    r("min_photons", s.min_photons); r("background_cps", s.background_cps);
    r("signal_to_background_ratio", s.signal_to_background_ratio);
    r("alpha", s.alpha); r("beta", s.beta);
    r.done();
    return s;
}

struct SlidingSettings { int L = 20, m = 10; double T = 5e-4; };
SlidingSettings sliding_settings(const Parameters& p) {
    SlidingSettings s;
    Reader r("sliding_window", p);
    r("L", s.L); r("m", s.m); r("T", s.T);
    r.done();
    return s;
}

/// The searches that are methods of TTTR read their photons from one.
template <class F>
std::vector<long long> on_tttr(const std::vector<int64_t>& times, double resolution, F f) {
    const size_t n = times.size();
    std::vector<unsigned long long> macro(times.begin(), times.end());
    std::vector<unsigned short> micro(n, 0);
    std::vector<signed char> channel(n, 0), type(n, 0);
    const int k = static_cast<int>(n);
    TTTR t(macro.data(), k, micro.data(), k, channel.data(), k, type.data(), k);
    t.get_header()->set_macro_time_resolution(resolution);
    return f(t);
}

} // namespace

std::vector<std::string> burst_search_on_times_names() {
    return {"sliding_window", "maxtree", "bayesian_blocks", "cusum_sprt"};
}

void check_burst_search_on_times(const std::string& algorithm, const Parameters& p) {
    if (algorithm == "maxtree") { maxtree_settings(p); return; }
    if (algorithm == "bayesian_blocks") { blocks_settings(p); return; }
    if (algorithm == "cusum_sprt") { cusum_settings(p); return; }
    if (algorithm == "sliding_window") { sliding_settings(p); return; }
    std::string known;
    for (const auto& n : burst_search_on_times_names()) known += (known.empty() ? "" : ", ") + n;
    throw std::invalid_argument("no burst search '" + algorithm + "' on macro times; one of " + known);
}

std::vector<long long> burst_search_on_times(
    const std::string& algorithm, const Parameters& p,
    const std::vector<int64_t>& times, double resolution) {
    check_burst_search_on_times(algorithm, p);
    if (times.empty()) return {};
    if (algorithm == "maxtree") return burst_search_maxtree(times, resolution, maxtree_settings(p));
    if (algorithm == "bayesian_blocks")
        return burst_search_bayesian_blocks(times, resolution, blocks_settings(p));
    if (algorithm == "cusum_sprt") {
        const CusumSettings s = cusum_settings(p);
        return on_tttr(times, resolution, [&](TTTR& t) {
            return t.burst_search_cusum_sprt(s.min_photons, s.background_cps,
                                             s.signal_to_background_ratio, s.alpha, s.beta);
        });
    }
    const SlidingSettings s = sliding_settings(p);
    return on_tttr(times, resolution, [&](TTTR& t) {
        return t.burst_search_sliding_window(s.L, s.m, s.T);
    });
}

} // namespace tttrlib
