// SPDX-License-Identifier: BSD-3-Clause
// delta of acceptor-only bursts that were selected by S < cut: S contains I_DA,
// so the cut removes the upper tail of the very counts delta averages
#include "AccurateFretPopulations.h"
#include "AccurateFretDetail.h"

#include <algorithm>
#include <cmath>

namespace tttrlib {

using namespace afret_detail;

namespace {

// continued fraction of the incomplete beta function (modified Lentz):
// I_x(a, b) = x^a (1-x)^b / (a B(a, b)) * beta_fraction(a, b, x), for x < (a+1)/(a+b+2)
double beta_fraction(double a, double b, double x) {
    const double tiny = 1e-300;
    auto away = [tiny](double v) { return std::abs(v) < tiny ? tiny : v; };
    double c = 1.0, d = 1.0 / away(1.0 - (a + b) * x / (a + 1.0)), h = d;
    for (int m = 1; m <= 10000; ++m) {
        const double m2 = 2.0 * m;
        double t = m * (b - m) * x / ((a + m2 - 1.0) * (a + m2));
        d = 1.0 / away(1.0 + t * d);
        c = away(1.0 + t / c);
        h *= d * c;
        t = -(a + m) * (a + b + m) * x / ((a + m2) * (a + m2 + 1.0));
        d = 1.0 / away(1.0 + t * d);
        c = away(1.0 + t / c);
        h *= d * c;
        if (std::abs(d * c - 1.0) < 1e-15) break;
    }
    return h;
}

// one burst: x of its n = I_DA + I_AA counts are I_DA, and the cut admits up to `top` of them
struct CutBurst {
    double x, n, top, log_c, constant, background_aa;
    bool cut;
};

// E[X | X <= top] of a binomial with n trials and success probability p
double mean_below(const CutBurst& b, double p) {
    if (!b.cut) return b.n * p;
    const double q = 1.0 - p;
    // P(X <= top; n) = P(X <= top - 1; n - 1) + term, and E = n p P(X <= top - 1; n - 1) / P
    const double a = b.n - b.top;
    double ratio;
    if (q < (a + 1.0) / (b.n + 3.0)) {
        ratio = a / (p * b.n * beta_fraction(a, b.top + 1.0, q));
    } else {
        const double term = std::exp(b.log_c + b.top * std::log(p) + a * std::log(q));
        ratio = term / (1.0 - term * p * b.n * beta_fraction(b.top + 1.0, a, p) / (b.top + 1.0));
    }
    return b.n * p * (1.0 - ratio);
}

double excess(const std::vector<CutBurst>& bursts, double delta) {
    // the acceptor signal A of a burst with n counts: (1 + delta) A + constant + background_aa = n
    const double share = delta / (1.0 + delta);
    double sum = 0.0;
    for (const CutBurst& b : bursts) {
        const double p = (share * (b.n - b.constant - b.background_aa) + b.constant) / b.n;
        sum += b.x - mean_below(b, std::min(std::max(p, 1e-9), 1.0 - 1e-9));
    }
    return sum;
}

} // namespace

double direct_excitation_below_stoichiometry(const std::vector<double>& i_dd,
                                             const std::vector<double>& i_da,
                                             const std::vector<double>& i_aa, double alpha,
                                             double s_below, const FretFactors& f,
                                             const std::vector<double>& removed_da,
                                             const std::vector<double>& removed_aa) {
    require_same_length(i_da, i_dd, "direct_excitation_below_stoichiometry");
    if (!removed_da.empty()) require_same_length(i_da, removed_da, "direct_excitation_below_stoichiometry");
    if (!removed_aa.empty()) require_same_length(i_da, removed_aa, "direct_excitation_below_stoichiometry");
    const double plain = direct_excitation_from_acceptor_only(i_da, i_aa, i_dd, alpha, f.bg_dd,
                                                              f.bg_da, f.bg_aa);
    if (!(s_below < 1.0) || !(plain > 0.0)) return plain;
    const double k = s_below / ((1.0 - s_below) * f.beta), w = 1.0 + f.delta + k;
    if (!(w > 0.0)) return plain;

    std::vector<CutBurst> bursts;
    double total = 0.0;
    for (size_t i = 0; i < i_da.size(); ++i) {
        CutBurst b;
        // the counts as detected: background that was taken off before is put back
        const double r_da = removed_da.empty() ? 0.0 : removed_da[i];
        const double r_aa = removed_aa.empty() ? 0.0 : removed_aa[i];
        const double x = i_da[i] + r_da, y = i_aa[i] + r_aa;
        const bool whole = std::abs(x - std::round(x)) < 1e-6 && std::abs(y - std::round(y)) < 1e-6;
        b.x = whole ? std::round(x) : x;
        b.n = b.x + (whole ? std::round(y) : y);
        b.background_aa = f.bg_aa + r_aa;
        if (!(b.n > 0.0)) continue;
        const double f_dd = i_dd[i] - f.bg_dd;
        // S < s_below, solved for I_DA at this burst's I_DA + I_AA
        const double limit = ((f.delta + k) * (b.n - b.background_aa) + f.bg_da + r_da +
                              (f.alpha - f.gamma) * f_dd) / w;
        // the largest integer below the limit; values that are not counts lie
        // anywhere, on average half a count below it
        b.top = std::max(whole ? std::max(std::ceil(limit) - 1.0, b.x) : limit - 0.5, 0.0);
        b.cut = b.top < b.n;
        b.log_c = b.cut ? std::lgamma(b.n) - std::lgamma(b.n - b.top) - std::lgamma(b.top + 1.0) : 0.0;
        // I_DA = delta A + constant (leakage and background)
        b.constant = alpha * f_dd + f.bg_da + r_da;
        bursts.push_back(b);
        total += b.n;
    }
    // sum(I_DA) = sum(E[I_DA | S < s_below; delta]): one root, both sides rise with delta
    double d0 = plain, g0 = excess(bursts, d0);
    double d1 = d0 + g0 * (1.0 + d0) / total;
    for (int i = 0; i < 100 && std::abs(d1 - d0) > 1e-13; ++i) {
        const double g1 = excess(bursts, d1);
        const double slope = (g1 - g0) / (d1 - d0);
        const double next = slope < 0.0 ? d1 - g1 / slope : d1 + g1 * (1.0 + d1) / total;
        d0 = d1;
        g0 = g1;
        d1 = std::max(next, 1e-9);
    }
    return std::isfinite(d1) ? d1 : plain;
}

} // namespace tttrlib
