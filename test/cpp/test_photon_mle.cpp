// SPDX-License-Identifier: BSD-3-Clause
//
// PhotonMLE in C++: the exact scorer against a brute force written here (every photon
// against every IRF bin, through the second antiderivative of the periodic kernel), the
// table against the exact scorer, recovery of a known lifetime from photons drawn from
// the model, thread- and order-independence, and the rejected-burst sentinel.
#include <cmath>
#include <cstdio>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include "PhotonMLE.h"

using namespace tttrlib;

static int failures = 0;
#define CHECK(c, ...) do { if (!(c)) { std::printf("FAIL %s:%d: ", __FILE__, __LINE__); std::printf(__VA_ARGS__); std::printf("\n"); ++failures; } } while (0)

static const int kN = 250;
static const double kDt = 0.08, kT = 25.0;
static const int kLo = 20, kHi = 240;

static std::vector<double> irf_half() {
    std::vector<double> h(kN);
    const double s = 0.4 / 2.3548;
    for (int i = 0; i < kN; ++i) {
        const double a = (i * kDt - 2.0) / (std::sqrt(2.0) * s), b = ((i + 1) * kDt - 2.0) / (std::sqrt(2.0) * s);
        h[i] = 0.5 * (std::erf(b) - std::erf(a)) * 1e4;
    }
    return h;
}

static std::string config(const std::string &extra = "") {
    std::vector<double> h = irf_half();
    std::ostringstream o;
    o.precision(17);
    o << "{\"dt\":" << kDt << ",\"period\":" << kT << ",\"g\":1.1,\"l1\":0.02,\"l2\":0.03,"
      << "\"fit_start\":" << kLo << ",\"fit_stop\":" << kHi << ",\"x0\":[4.0,0.05,0.38,1.0],\"irf\":[";
    for (int p = 0; p < 2; ++p)
        for (int i = 0; i < kN; ++i) o << (p || i ? "," : "") << h[i] * (p ? 0.9 : 1.0);
    o << "],\"background\":[";
    for (int i = 0; i < 2 * kN; ++i) o << (i ? "," : "") << (i < kN ? 1.0 : 0.8);
    o << "]" << extra << "}";
    return o.str();
}

// ---- brute force ---------------------------------------------------------------------
static double G(double u, double k) {
    if (u <= 0) return 0.0;
    const double x = k * u;
    const double om = x < 1e-2 ? x * (0.5 - x / 6 + x * x / 24 - x * x * x / 120) : 1 - (-std::expm1(-x)) / x;
    return u * om / k;
}
static double brute_mass(double a, double b, const std::vector<double> &I, double k) {
    const double q = std::exp(-k * kT);
    double m = 0;
    for (int j = 0; j < static_cast<int>(I.size()); ++j) {
        if (I[j] == 0) continue;
        const double c = j * kDt, d = c + kDt;
        const double box0 = G(b - c, k) - G(b - d, k) - G(a - c, k) + G(a - d, k);
        const double later = (std::exp(-k * (b - c)) - std::exp(-k * (b - d)) - std::exp(-k * (a - c)) +
                              std::exp(-k * (a - d))) / (k * k) * (q / (1 - q));
        m += I[j] / kDt * (box0 + later);
    }
    return m;
}
static double brute_ll(const std::vector<int> &micro, const std::vector<signed char> &pol, double tau,
                       double gam, double r0, double rho) {
    std::vector<double> I[2] = {irf_half(), irf_half()};
    for (double &v : I[1]) v *= 0.9;
    const double g = 1.1, l1 = 0.02, l2 = 0.03;
    const double beta[2] = {1, 1 / g}, alpha[2] = {2 - 3 * l1, (-1 + 3 * l2) / g};
    const double k1 = 1 / tau, k2 = 1 / tau + 1 / rho;
    double Z = 0;
    for (int p = 0; p < 2; ++p)
        Z += beta[p] * brute_mass(kLo * kDt, kHi * kDt, I[p], k1) + r0 * alpha[p] * brute_mass(kLo * kDt, kHi * kDt, I[p], k2);
    const double zb = (kHi - kLo) * (1.0 + 0.8);
    double ll = 0;
    for (size_t i = 0; i < micro.size(); ++i) {
        const int p = pol[i], bin = micro[i];
        if (bin < kLo || bin >= kHi) continue;
        const double a = bin * kDt, b = a + kDt;
        const double F = beta[p] * brute_mass(a, b, I[p], k1) + r0 * alpha[p] * brute_mass(a, b, I[p], k2);
        ll += std::log((1 - gam) * F / Z + gam * (p ? 0.8 : 1.0) / zb);
    }
    return ll;
}

// ---- sampler: the model's own photons -------------------------------------------------
static void draw(std::mt19937_64 &rng, int n, double tau, double rho, double r0, double gam,
                 std::vector<int> &micro, std::vector<signed char> &pol) {
    std::vector<double> I = irf_half();
    std::discrete_distribution<int> pick(I.begin(), I.end());
    std::uniform_real_distribution<double> U(0, 1);
    std::exponential_distribution<double> E(1 / tau);
    const double g = 1.1, l1 = 0.02, l2 = 0.03, amp[2] = {1.0, 0.9};
    int got = 0;
    while (got < n) {
        int p, bin;
        if (U(rng) < gam) {
            p = U(rng) < 1.0 / 1.8 ? 0 : 1;
            bin = kLo + static_cast<int>(U(rng) * (kHi - kLo));
        } else {
            double t;
            for (;;) {
                p = U(rng) < 0.5 ? 0 : 1;
                const double s = (pick(rng) + U(rng)) * kDt, td = E(rng);
                const double r = r0 * std::exp(-td / rho);
                const double w = (p == 0 ? 1 + (2 - 3 * l1) * r : (1 - (1 - 3 * l2) * r) / g) * amp[p];
                if (U(rng) * 1.8 < w) { t = std::fmod(s + td, kT); break; }
            }
            bin = static_cast<int>(t / kDt);
            if (bin < kLo || bin >= kHi) continue;
        }
        micro.push_back(bin);
        pol.push_back(static_cast<signed char>(p));
        ++got;
    }
}

static void check_scorer() {
    PhotonMLE pm(config());
    std::mt19937_64 rng(11);
    std::vector<int> m;
    std::vector<signed char> p;
    draw(rng, 400, 3.5, 1.2, 0.38, 0.1, m, p);
    const double P[3][4] = {{3.5, 0.1, 0.38, 1.2}, {0.9, 0.3, 0.3, 0.3}, {9.0, 0.0, 0.25, 6.0}};
    for (const auto &q : P) {
        const double b = brute_ll(m, p, q[0], q[1], q[2], q[3]);
        const std::vector<double> par = {q[0], q[1], q[2], q[3], 0.0};
        const double e = pm.log_likelihood(par, m.data(), (int)m.size(), p.data(), (int)p.size(), true);
        const double t = pm.log_likelihood(par, m.data(), (int)m.size(), p.data(), (int)p.size(), false);
        CHECK(std::fabs(e - b) <= 1e-9 * std::fabs(b), "exact %.15g vs brute %.15g", e, b);
        CHECK(std::fabs(t - e) <= 1e-5 * std::fabs(e), "table %.15g vs exact %.15g", t, e);
    }
}

static void check_fits() {
    std::mt19937_64 rng(5);
    std::vector<int> m;
    std::vector<signed char> p;
    std::vector<long long> off = {0};
    const int sizes[4] = {12, 60, 200, 500};
    for (int b = 0; b < 60; ++b) {
        draw(rng, sizes[b % 4], 3.5, 1.2, 0.38, 0.1, m, p);
        off.push_back(static_cast<long long>(m.size()));
    }
    PhotonMLE one(config(",\"n_threads\":1,\"min_photons\":20"));
    PhotonMLE four(config(",\"n_threads\":4,\"min_photons\":20"));
    auto a = one.fit_photons(m.data(), (int)m.size(), p.data(), (int)p.size(), off.data(), (int)off.size());
    auto c = four.fit_photons(m.data(), (int)m.size(), p.data(), (int)p.size(), off.data(), (int)off.size());
    double *ta, *tc;
    long long *ra;
    int n;
    a->column("tau", &ta, &n);
    c->column("tau", &tc, &n);
    a->index_column("reason", &ra, &n);
    int same = 0, rejected = 0;
    double sum = 0;
    int big = 0;
    for (int b = 0; b < n; ++b) {
        same += (std::isnan(ta[b]) && std::isnan(tc[b])) || ta[b] == tc[b];
        if (b % 4 == 0) { rejected += ra[b] == 1 && std::isnan(ta[b]); continue; }
        if (b % 4 == 3 && ra[b] == 0) { sum += ta[b]; ++big; }
    }
    CHECK(same == n, "thread count changed %d of %d results", n - same, n);
    CHECK(rejected == 15, "12-photon bursts not rejected: %d", rejected);
    CHECK(big == 15 && std::fabs(sum / big - 3.5) < 0.25, "mean tau of 500-photon bursts %g (%d)", sum / big, big);
}

int main() {
    check_scorer();
    check_fits();
    if (failures) { std::printf("%d failure(s)\n", failures); return 1; }
    std::printf("all passed\n");
    return 0;
}
