// SPDX-License-Identifier: BSD-3-Clause
#include "PhotonMLE.h"

#include "DampedNewton.h"
#include "DecayConvolution.h"
#include "FitConvolution.h"
#include "FitRange.h"
#include "DecayStatistics.h"
#include "DecayFit.h"
#include "Dual.h"
#include "GradVec.h"
#include "i_lbfgs.h"
#include "TTTRHeader.h"
#include <nlohmann/json.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace tttrlib {

using json = nlohmann::json;

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kRhoFloorPerrin = 1.0e-4;   // DecayFit23's rho floor
constexpr double kProbFloor = 1.0e-300;

// ---------------------------------------------------------------------------------------
// value + d/du, for the closed forms: the table needs d/dlog k at every node and the
// exact final step needs the exact gradient
// ---------------------------------------------------------------------------------------
struct D1 {
    double v = 0.0, d = 0.0;
    D1() = default;
    D1(double v_) : v(v_) {}
    D1(double v_, double d_) : v(v_), d(d_) {}
};
inline D1 operator+(D1 a, D1 b) { return {a.v + b.v, a.d + b.d}; }
inline D1 operator-(D1 a, D1 b) { return {a.v - b.v, a.d - b.d}; }
inline D1 operator-(D1 a) { return {-a.v, -a.d}; }
inline D1 operator*(D1 a, D1 b) { return {a.v * b.v, a.d * b.v + a.v * b.d}; }
inline D1 operator/(D1 a, D1 b) { return {a.v / b.v, (a.d * b.v - a.v * b.d) / (b.v * b.v)}; }
inline D1 &operator+=(D1 &a, D1 b) { a.v += b.v; a.d += b.d; return a; }
inline D1 exp(D1 a) { const double e = std::exp(a.v); return {e, a.d * e}; }
inline D1 expm1(D1 a) { return {std::expm1(a.v), a.d * std::exp(a.v)}; }
inline double val(double a) { return a; }
inline double val(D1 a) { return a.v; }
using std::exp;
using std::expm1;

/// 1 - (1 - e^-x)/x, by its series where the difference cancels
template <class T> inline T om_psi(T x) {
    if (val(x) < 1e-2) {
        return x * (0.5 + x * (-1.0 / 6.0 + x * (1.0 / 24.0 + x * (-1.0 / 120.0 + x * (1.0 / 720.0)))));
    }
    return 1.0 - (-expm1(-x)) / x;
}
template <class T> inline T psi(T x) { return 1.0 - om_psi(x); }

/// q * v * ((e^{kv} - 1)/(kv) - 1), the t < s part of a same-bin integral; never forms e^{kv}
template <class T> inline T qh(T v, T k, T q, double period) {
    const T kv = k * v;
    if (val(kv) < 1e-2)
        return q * v * (kv * (0.5 + kv * (1.0 / 6.0 + kv * (1.0 / 24.0 + kv * (1.0 / 120.0)))));
    return (exp(-k * (period - v)) - q) / k - q * v;
}

/*!
 * The exact convolution of one polarisation's piecewise-constant IRF with the periodic
 * exponential of rate k, as the sums every mass and density needs (one O(n) pass).
 *
 * With r = e^{-k dt}, D = T - n dt:
 *   S1(n)  = sum_{j<n} I_j r^{n-1-j}                    (IRF bins before bin n)
 *   S2(n)  = sum_{j>=n} I_j e^{-k (T - (j+1-n) dt)}       (the previous pulse's, j >= n)
 *   S2x(n) = the same over j > n
 * S2 is e^{-k(D + n dt)} R(n), R(n) = sum_{j>=n} I_j r^{n_irf-1-j}: summed downwards in
 * decreasing powers, so nothing is ever divided by r (the naive backward recursion
 * multiplies by 1/r and underflows to 0 for fast rates where the exact value is ~1).
 */
template <class T> struct ConvSums {
    std::vector<T> s1, s2, s2x;   // n_irf + 1 entries (edge n_irf included)
    T k, x, q, omq, psi_x, ompsi_x;
    void compute(const std::vector<double> &irf, T k_, double dt, double period) {
        const int n = static_cast<int>(irf.size());
        k = k_;
        x = k * dt;
        q = exp(-k * period);
        omq = -expm1(-k * period);
        ompsi_x = om_psi(x);
        psi_x = 1.0 - ompsi_x;
        const T r = exp(-x);
        double gap = period - n * dt;
        if (gap < 0.0) gap = 0.0;   // n dt == T up to rounding
        s1.assign(n + 1, T(0.0));
        s2.assign(n + 1, T(0.0));
        s2x.assign(n + 1, T(0.0));
        for (int i = 0; i < n; ++i) s1[i + 1] = r * s1[i] + T(irf[i]);
        std::vector<T> R(n + 2, T(0.0));
        T pw(1.0);
        for (int j = n - 1; j >= 0; --j) {
            R[j] = R[j + 1] + T(irf[j]) * pw;
            pw = pw * r;
        }
        for (int i = 0; i <= n; ++i) {
            const T e = exp(-k * (gap + i * dt));
            s2[i] = e * R[i];
            s2x[i] = e * R[i + 1];
        }
    }
    /// density at the bin edge i * dt
    T density(int i) const { return psi_x / omq * (s1[i] + s2[i]); }
    /// mass over [alpha, beta] (ns, local to bin i, 0 <= alpha < beta <= dt)
    T mass(int i, double irf_i, double alpha, double beta, double dt, double period) const {
        const T ea = exp(-k * alpha);
        const T dE = ea * (-expm1(-k * (beta - alpha)));
        const T part1 = (s1[i] + s2x[i]) * psi_x * dE / k / omq;
        if (irf_i == 0.0) return part1;
        const T tb = T(beta) * om_psi(k * beta);
        const T ta = alpha > 0.0 ? T(alpha) * om_psi(k * alpha) : T(0.0);
        const T part3 = T(irf_i / dt) / omq / k *
                        (tb - ta + qh(T(dt - alpha), k, q, period) - qh(T(dt - beta), k, q, period));
        return part1 + part3;
    }
    /// mass of the whole bin i
    T bin_mass(int i, double irf_i, double dt, double period) const {
        T m = T(dt) * psi_x * psi_x * (s1[i] + s2x[i]) / omq;
        if (irf_i != 0.0) {
            // q (phi+ - 1) = q (e^x - 1)/x - q, never forming e^x
            // q (phi+ - 1) = q (e^x - 1)/x - q, without e^x once x is large
            const T qphi = val(x) < 1.0 ? q * (expm1(x) / x - 1.0)
                                        : (exp(-(k * period - x)) - q) / x - q;
            m = m + T(irf_i) / (k * omq) * (ompsi_x + qphi);
        }
        return m;
    }
};

/*!
 * The fit23 single-exponential discrete response, evaluated with the same
 * trapezoidal recurrence as fconv_per_cs_ad_serial. Keeping this scalar
 * recurrence here avoids a dependency from burst onto the decay fit module.
 * Its values are native-bin probabilities, uniformly apportioned if the raw
 * TAC has sub-bins; they are not continuous-IRF convolution integrals.
 */
template <class T> struct ExpComponent {
    ConvSums<T> continuous;
    std::vector<T> bins;
    bool discrete = false;
    void compute(const std::vector<double> &irf, T k, double dt, double period,
                 bool discrete_, int conv_stop) {
        discrete = discrete_;
        if (!discrete) { continuous.compute(irf, k, dt, period); return; }
        const int n = static_cast<int>(irf.size());
        const int period_n = static_cast<int>(std::ceil(period / dt - 0.5));
        const int stop1 = std::min(period_n, n - 1);
        const T r = exp(-dt * k);
        const T tail = 1.0 / (1.0 - exp(-period * k));
        bins.assign(n, T(0.0));
        if (is_no_response(irf.data(), n)) {
            add_geometric(bins.data(), n, (dt * 0.5 * irf[0]) * (r + 1.0) * tail, r);
            return;
        }
        T current(0.0);
        bins[0] = (dt * 0.5 * irf[0]) * (r + 1.0);
        int j = 1;
        for (; j <= conv_stop; ++j) {
            current = (current + dt * 0.5 * irf[j - 1]) * r + dt * 0.5 * irf[j];
            bins[j] += current;
        }
        for (; j <= stop1; ++j) { current = current * r; bins[j] += current; }
        current = current * exp(-(period_n - stop1) * dt * k);
        for (j = 0; j < n; ++j) { bins[j] += current * tail; current = current * r; }
    }
    T density(int i, double dt) const {
        return discrete ? (i < static_cast<int>(bins.size()) ? bins[i] / dt : T(0.0))
                        : continuous.density(i);
    }
    T bin_mass(int i, double irf_i, double dt, double period) const {
        return discrete ? bins[i] : continuous.bin_mass(i, irf_i, dt, period);
    }
    T mass(int i, double irf_i, double a, double b, double dt, double period) const {
        return discrete ? bins[i] * ((b - a) / dt) : continuous.mass(i, irf_i, a, b, dt, period);
    }
};

// cubic Hermite basis at t in [0, 1]: values, first and second derivatives (in t)
inline void hermite(double t, double h[4], double h1[4], double h2[4]) {
    const double t2 = t * t, t3 = t2 * t;
    h[0] = 2 * t3 - 3 * t2 + 1; h[1] = t3 - 2 * t2 + t; h[2] = -2 * t3 + 3 * t2; h[3] = t3 - t2;
    h1[0] = 6 * t2 - 6 * t; h1[1] = 3 * t2 - 4 * t + 1; h1[2] = -6 * t2 + 6 * t; h1[3] = 3 * t2 - 2 * t;
    h2[0] = 12 * t - 6; h2[1] = 6 * t - 4; h2[2] = -12 * t + 6; h2[3] = 6 * t - 2;
}

/// weights of a rate's cell on the log-k grid: value, d/du, d2/du2 of (V0, D0, V1, D1)
struct KCell {
    int j = 0;
    double w0[4], w1[4], w2[4];
};

/// one photon, ready to score (the parameter-free part, prepared once per burst)
struct Ph {
    int bin = 0;            // IRF bin
    float w = 1.0f;         // weight (1, or a CSR count)
    uint8_t in[2] = {0, 0}; // inside the window of VV / VH (both for an unlabelled photon)
    int8_t pol = 0;         // 0 VV, 1 VH, 2 unlabelled
    int ea[2], eb[2];       // table cell of each endpoint, per polarisation
    double sa[2], sb[2];    // position in that cell, [0, 1)
    double alpha, beta;     // interval in ns, local to the bin
    double bmass, smass;    // background / scatter probability (normalised)
    double tmid;            // interval centre, ns
};

struct Bounds { double lo, hi; };

}  // namespace

// ---------------------------------------------------------------------------------------
// PhotonMLEResult
// ---------------------------------------------------------------------------------------

static const char *kF64Cols[] = {"tau", "rho", "gamma", "r0", "sigma", "r", "r_scatter",
                                 "r_experimental", "log_likelihood", "log_likelihood_table",
                                 "two_istar", "tau_start", "log_likelihood_joint", "duration_nll",
                                 "expected_background", "background_count_nll"};
static const char *kI64Cols[] = {"n_vv", "n_vh", "n_photons", "iterations", "converged", "reason"};

void PhotonMLEResult::resize(long long n) {
    n_bursts_ = n;
    for (const char *c : kF64Cols) f64[c].assign(static_cast<size_t>(n), kNaN);
    for (const char *c : kI64Cols) i64[c].assign(static_cast<size_t>(n), 0);
    i64["reason"].assign(static_cast<size_t>(n), 1);
}

std::vector<std::string> PhotonMLEResult::column_names() const {
    std::vector<std::string> out;
    for (const auto &kv : f64) out.push_back(kv.first);
    for (const auto &kv : i64) out.push_back(kv.first);
    return out;
}
bool PhotonMLEResult::has_column(const std::string &name) const { return f64.count(name) > 0; }
bool PhotonMLEResult::has_index_column(const std::string &name) const { return i64.count(name) > 0; }

void PhotonMLEResult::column(const std::string &name, double **view, int *n) {
    auto it = f64.find(name);
    if (it == f64.end()) throw std::invalid_argument("PhotonMLEResult: no float column " + name);
    *view = it->second.data();
    *n = static_cast<int>(it->second.size());
}
void PhotonMLEResult::index_column(const std::string &name, long long **view, int *n) {
    auto it = i64.find(name);
    if (it == i64.end()) throw std::invalid_argument("PhotonMLEResult: no integer column " + name);
    *view = it->second.data();
    *n = static_cast<int>(it->second.size());
}

// ---------------------------------------------------------------------------------------
// PhotonMLE::Impl
// ---------------------------------------------------------------------------------------

struct PhotonMLE::Impl {
    // ---- setup ----
    double dt = 1.0, period = 0.0, g = 1.0, l1 = 0.0, l2 = 0.0;
    int binning = 1, n_hist = 0, nf = 0, shift = 0;
    bool mirror = false, fit23_discrete = false, fit23_fitting = false, soft_bifl = false;
    bool polarization_resolved = true;
    int fit_objective = 0;
    int convolution_stop = -1;
    std::vector<double> irf[2], bg[2];
    int w0[2] = {0, 0}, w1[2] = {0, 0};
    std::vector<int> channels;
    signed char role_of[256];
    long long min_photons = 0;
    double bg_rate_khz = 0.0, macro_res = 0.0;
    bool duration_likelihood = false, conditional_window = false;
    //! Soft BIFL of the photon fit (`background_count_prior`): a Poisson prior on the burst's
    //! background photons gamma*N with mean `background_rate_khz` x burst duration.
    bool count_prior = false;
    int two_istar_channels = 0, reject_lo = 0, reject_hi = 0;
    // amplitudes: component 1 (beta) and 2 (alpha, times r0)
    double beta_p[2], alpha_p[2];
    // ---- parameters ----
    double x0[5] = {4.0, 0.0, 0.38, 1.0, 0.0};   // tau gamma r0 rho sigma
    bool free_tau = true, free_gamma = true, free_r0 = false, free_sigma = false;
    enum RhoMode { kRhoFit, kRhoPerrin, kRhoFixed } rho_mode = kRhoFit;
    Bounds b_tau{1e-3, 0}, b_rho{0.01, 1e3}, b_gamma{0.0, 0.999}, b_r0{-0.2, 0.6}, b_sigma{0.0, 0.5};
    int max_iter = 50;
    bool exact_final = true;
    int n_threads = 0;
    // ---- table ----
    double du = 0.1, u_min = 0, u_max = 0, coarsen_n = 8.0;
    int m = 1, J = 0;
    double fwhm = 0.0, build_s = 0.0;
    std::vector<int> edges[2];       // table edges per polarisation, in IRF bins
    std::vector<double> tab[2];      // [(e * J + j) * 4 + {C, dC/du, f, df/du}]
    std::vector<double> zmom[2];     // per node: [light, first moment] in the window, light on the axis
    int n_lit = 0;                   // nodes 0 to n_lit - 1 have light in the window
    bool mean_falls = true;          // the mean arrival time falls with k over these nodes

    double node_light(int j) const { return beta_p[0] * zmom[0][3 * j] + beta_p[1] * zmom[1][3 * j]; }
    double node_mean(int j) const {
        return (beta_p[0] * zmom[0][3 * j + 1] + beta_p[1] * zmom[1][3 * j + 1]) / node_light(j);
    }
    /*! False when a pulse outside the window leaves less than 1e-10 of a lifetime's light in it. */
    bool node_is_lit(int j) const {
        return node_light(j) > 1e-10 * (beta_p[0] * zmom[0][3 * j + 2] + beta_p[1] * zmom[1][3 * j + 2]);
    }
    /*! The same for any lifetime. */
    bool has_light(double tau) const {
        const int j = static_cast<int>(std::lround((-std::log(tau) - u_min) / du));
        return node_is_lit(std::min(std::max(j, 0), J - 1));
    }
    double zb = 0.0, zs = 0.0, tb_mean = 0.0, bfrac[2] = {0, 0}, bg_sum[2] = {0, 0};

    void configure(const json &j);
    void build_table();
    int edge_count(int p) const { return static_cast<int>(edges[p].size()); }

    KCell kcell(double u) const {
        KCell c;
        double s = (u - u_min) / du;
        int jj = static_cast<int>(std::floor(s));
        if (jj < 0) jj = 0;
        if (jj > J - 2) jj = J - 2;
        const double t = s - jj;
        double h[4], h1[4], h2[4];
        hermite(t, h, h1, h2);
        c.j = jj;
        c.w0[0] = h[0]; c.w0[1] = du * h[1]; c.w0[2] = h[2]; c.w0[3] = du * h[3];
        c.w1[0] = h1[0] / du; c.w1[1] = h1[1]; c.w1[2] = h1[2] / du; c.w1[3] = h1[3];
        c.w2[0] = h2[0] / (du * du); c.w2[1] = h2[1] / du; c.w2[2] = h2[2] / (du * du); c.w2[3] = h2[3] / du;
        return c;
    }

    /// interpolated CDF of polarisation p at (edge e, position s) and rate cell c: value, d/du, d2/du2
    inline void cdf(int p, int e, double s, const KCell &c, double out[3]) const {
        const double *a = tab[p].data() + (static_cast<size_t>(e) * J + c.j) * 4;
        if (s == 0.0) {
            const double v[4] = {a[0], a[1], a[4], a[5]};
            out[0] = c.w0[0] * v[0] + c.w0[1] * v[1] + c.w0[2] * v[2] + c.w0[3] * v[3];
            out[1] = c.w1[0] * v[0] + c.w1[1] * v[1] + c.w1[2] * v[2] + c.w1[3] * v[3];
            out[2] = c.w2[0] * v[0] + c.w2[1] * v[1] + c.w2[2] * v[2] + c.w2[3] * v[3];
            return;
        }
        const double *b = a + static_cast<size_t>(J) * 4;
        const double hcell = (edges[p][e + 1] - edges[p][e]) * dt;
        double h[4], h1[4], h2[4];
        hermite(s, h, h1, h2);
        // time weights on (C_e, f_e, C_e+1, f_e+1)
        const double tw[4] = {h[0], hcell * h[1], h[2], hcell * h[3]};
        const double *src[4] = {a, a + 2, b, b + 2};
        out[0] = out[1] = out[2] = 0.0;
        for (int q = 0; q < 4; ++q) {
            const double *v = src[q];
            const double vv[4] = {v[0], v[1], v[4], v[5]};
            out[0] += tw[q] * (c.w0[0] * vv[0] + c.w0[1] * vv[1] + c.w0[2] * vv[2] + c.w0[3] * vv[3]);
            out[1] += tw[q] * (c.w1[0] * vv[0] + c.w1[1] * vv[1] + c.w1[2] * vv[2] + c.w1[3] * vv[3]);
            out[2] += tw[q] * (c.w2[0] * vv[0] + c.w2[1] * vv[1] + c.w2[2] * vv[2] + c.w2[3] * vv[3]);
        }
    }

    // ---- photons ----
    bool prepare(Ph &ph, int pol, int micro, float w) const;
    bool prepare_interval(Ph &ph, int pol, int bin, double alpha, double beta, float w) const;
    // ---- scoring ----
    struct Theta {
        double y[5];   // log tau, log rho, gamma, r0, sigma
    };
    struct U2 {
        double u2, g[5], H[5][5];
        double rho;
    };
    U2 rate2(const double y[5], double Sp, double Ss, double N) const;
    double eval(const std::vector<Ph> &ph, const double y[5], double Sp, double Ss, double N,
                double grad[5], double H[5][5], int order) const;
    double eval_exact(const std::vector<Ph> &ph, const double y[5], double Sp, double Ss, double N,
                      double grad[5], std::vector<double> *per_photon = nullptr,
                      double *two_istar = nullptr) const;
    double score_v(const std::vector<Ph> &ph, double u1, double u2, double r0, double gam,
                   double sig, double gv[5], double Hv[5][5], int order, bool exact,
                   std::vector<double> *per_photon) const;
    double r_corrected(double Sp, double Ss, double N, double gam) const;
    struct Fit23Work {
        const Impl *owner;
        std::vector<int> counts, occupied, paired;
        std::vector<double> model, ir, background;
        double Sp = 0, Ss = 0, N = 0;
        bool derive_rho = false;
        int iterations = 0;
        Fit23Work(const Impl &o, const std::vector<Ph> &ph);
        double corrected(double gamma) const { return owner->r_corrected(Sp, Ss, N, gamma); }
        double score(double *x, bool report = false);
        static double target(double *x, void *v) { return static_cast<Fit23Work *>(v)->score(x); }
        static double gradient(double *x, double *out, void *v);
    };
    void fit_burst23(std::vector<Ph> &ph, PhotonMLEResult &res, long long b) const;
    void fit_burst(std::vector<Ph> &ph, double duration_ms, PhotonMLEResult &res, long long b,
                   bool initial_stage = false) const;
    template <class Fill> std::shared_ptr<PhotonMLEResult> batch(long long n, Fill fill) const;
};

void PhotonMLE::Impl::configure(const json &j) {
    polarization_resolved = j.value("polarization_resolved", true);
    // `setup` is the mle setup block; a named entry of the configuration goes first
    const std::vector<double> setup = j.value("setup", std::vector<double>());
    auto slot = [&](int s, double fallback) { return setup_at(setup, s, fallback); };
    const std::string convolution_mode = j.value("convolution_mode", std::string("continuous"));
    if (convolution_mode != "continuous" && convolution_mode != "fit23")
        throw std::invalid_argument("PhotonMLE: convolution_mode must be continuous or fit23");
    fit23_discrete = convolution_mode == "fit23";
    const std::string fit_mode = j.value("fit_mode", std::string("photon"));
    if (fit_mode != "photon" && fit_mode != "fit23")
        throw std::invalid_argument("PhotonMLE: fit_mode must be photon or fit23");
    fit23_fitting = fit_mode == "fit23";
    if (fit23_fitting) fit23_discrete = true;
    soft_bifl = j.value("soft_bifl", slot(mle_setup::kSoftBifl, 0.0) != 0.0);
    fit_objective = j.value("objective_code", static_cast<int>(slot(mle_setup::kObjective, 0.0)));
    if (fit_objective < 0 || fit_objective > 3) throw std::invalid_argument("PhotonMLE: invalid objective code");
    dt = j.value("dt", slot(mle_setup::kDt, 1.0));
    period = j.value("period", slot(mle_setup::kPeriod, 0.0));
    g = j.value("g", slot(mle_setup::kGFactor, 1.0));
    l1 = j.value("l1", slot(mle_setup::kL1, 0.0));
    l2 = j.value("l2", slot(mle_setup::kL2, 0.0));
    binning = std::max(1, j.value("binning", 1));
    std::vector<double> ir = j.value("irf", std::vector<double>());
    std::vector<double> bk = j.value("background", std::vector<double>());
    if (!polarization_resolved) {
        if (fit23_fitting) throw std::invalid_argument("PhotonMLE: scalar observations require fit_mode photon");
        const size_t scalar_n = j.value("n", static_cast<int>(ir.size()));
        if (ir.size() == scalar_n) { const auto copy = ir; ir.insert(ir.end(), copy.begin(), copy.end()); }
        if (bk.size() == scalar_n) { const auto copy = bk; bk.insert(bk.end(), copy.begin(), copy.end()); }
        g = 1.0; l1 = l2 = 0.0;
    }
    if (ir.empty() || ir.size() % 2)
        throw std::invalid_argument("PhotonMLE: irf must hold 2 * n values (VV then VH)");
    nf = static_cast<int>(ir.size() / 2);
    if (bk.empty()) bk.assign(ir.size(), 0.0);
    if (bk.size() != ir.size())
        throw std::invalid_argument("PhotonMLE: background must have the irf's length");
    for (int p = 0; p < 2; ++p) {
        irf[p].assign(ir.begin() + p * nf, ir.begin() + (p + 1) * nf);
        bg[p].assign(bk.begin() + p * nf, bk.begin() + (p + 1) * nf);
    }
    if (!polarization_resolved) {
        for (int i = 0; i < nf; ++i) {
            irf[0][i] = irf[1][i] = 0.5 * (irf[0][i] + irf[1][i]);
            bg[0][i] = bg[1][i] = 0.5 * (bg[0][i] + bg[1][i]);
        }
    }
    const int conv_stop = j.value("convolution_stop", static_cast<int>(slot(mle_setup::kConvolutionStop, -1.0)));
    convolution_stop = conv_stop < 0 ? nf - 1 : std::min(conv_stop, nf - 1);
    if (!fit23_discrete && conv_stop >= 0 && conv_stop + 1 < nf)
        for (int p = 0; p < 2; ++p) std::fill(irf[p].begin() + conv_stop + 1, irf[p].end(), 0.0);
    n_hist = j.value("n", nf);
    if (!(dt > 0)) throw std::invalid_argument("PhotonMLE: dt must be > 0");
    if (!(period > 0)) period = nf * dt;
    if (nf * dt > period * (1 + 1e-9) + 1e-12)
        throw std::invalid_argument("PhotonMLE: the IRF covers more than one period");
    if (!(g > 0)) throw std::invalid_argument("PhotonMLE: g must be > 0");
    const int setup_stop = static_cast<int>(slot(mle_setup::kFitStop, -1.0));
    const int fit_start = j.value("fit_start", static_cast<int>(slot(mle_setup::kFitStart, 0.0)));
    const int fit_stop = j.value("fit_stop", setup_stop < 0 ? nf : setup_stop);
    const int sb = j.value("sb", 0), eb = j.value("eb", nf);
    const int vsb = j.value("vh_sb", sb), veb = j.value("vh_eb", eb);
    w0[0] = std::max({0, sb, fit_start}); w1[0] = std::min({nf, eb, fit_stop});
    w0[1] = std::max({0, vsb, fit_start}); w1[1] = std::min({nf, veb, fit_stop});
    for (int p = 0; p < 2; ++p)
        if (w1[p] <= w0[p]) throw std::invalid_argument("PhotonMLE: empty fit window");
    shift = j.value("shift", 0);
    channels = j.value("channels", std::vector<int>());
    mirror = j.value("mirror", channels.size() == 1);
    if (!polarization_resolved) {
        mirror = true;
        shift = 0;
        if (w0[0] != w0[1] || w1[0] != w1[1])
            throw std::invalid_argument("PhotonMLE: scalar observations require one common fit window");
    }
    std::fill(role_of, role_of + 256, static_cast<signed char>(-1));
    for (size_t i = 0; i < channels.size(); ++i) {
        const int c = channels[i];
        if (c >= -128 && c < 128)
            role_of[static_cast<unsigned char>(static_cast<signed char>(c))] =
                    mirror ? 2 : static_cast<signed char>(i % 2);
    }
    min_photons = j.value("min_photons", 0LL);
    bg_rate_khz = j.value("background_rate_khz", 0.0);
    duration_likelihood = j.value("background_duration_likelihood", false);
    conditional_window = duration_likelihood || j.value("conditional_window", false);
    if (duration_likelihood && (!std::isfinite(bg_rate_khz) || bg_rate_khz < 0 || !j.contains("background_rate_khz")))
        throw std::invalid_argument("PhotonMLE: duration likelihood requires a nonnegative background_rate_khz");
    count_prior = j.value("background_count_prior", false);
    if (count_prior && (!std::isfinite(bg_rate_khz) || bg_rate_khz < 0 || !j.contains("background_rate_khz")))
        throw std::invalid_argument("PhotonMLE: the background count prior requires a nonnegative background_rate_khz");
    if (count_prior && duration_likelihood)
        throw std::invalid_argument("PhotonMLE: soft BIFL and the duration likelihood both constrain gamma; choose one");
    macro_res = j.value("macro_time_resolution", 0.0);
    two_istar_channels = j.value("two_istar_channels", fit_stop > 0 ? std::min(fit_stop, nf) : nf);
    reject_lo = j.value("reject_lo", w0[0]);
    reject_hi = j.value("reject_hi", w1[0]);

    std::vector<double> xs = j.value("x0", std::vector<double>());
    for (size_t i = 0; i < xs.size() && i < 5; ++i) x0[i] = xs[i];
    std::vector<int> link = j.value("link", std::vector<int>());
    if (link.size() > 0) free_tau = link[0] != -1;
    if (link.size() > 1) free_gamma = link[1] != -1;
    if (link.size() > 2) free_r0 = link[2] != -1;
    free_tau = j.value("free_tau", free_tau);
    free_gamma = j.value("free_gamma", free_gamma);
    free_r0 = j.value("free_r0", free_r0);
    if (fit23_fitting) free_r0 = false;
    free_sigma = j.value("free_sigma", free_sigma);
    const std::string rm = j.value("rho_mode", std::string("fit"));
    if (rm == "fit") rho_mode = kRhoFit;
    else if (rm == "perrin") rho_mode = kRhoPerrin;
    else if (rm == "fixed") rho_mode = kRhoFixed;
    else throw std::invalid_argument("PhotonMLE: rho_mode is fit, perrin or fixed");
    if (fit23_fitting) rho_mode = link.size() > 3 && link[3] == -1 ? kRhoFixed : kRhoPerrin;
    b_tau = {j.value("tau_min", 1e-3), j.value("tau_max", period)};
    b_rho = {j.value("rho_min", 0.01), j.value("rho_max", 1e3)};
    b_gamma = {0.0, j.value("gamma_max", 0.999)};
    b_sigma = {0.0, j.value("sigma_max", 0.5)};
    b_r0 = {j.value("r0_min", -0.2), j.value("r0_max", 0.6)};
    max_iter = j.value("max_iter", 50);
    exact_final = j.value("exact_final", true);
    n_threads = j.value("n_threads", 0);
    du = j.value("du", 0.1);
    m = j.value("coarsen", 0);
    coarsen_n = j.value("coarsen_n", 8.0);
    if (!(du > 0)) throw std::invalid_argument("PhotonMLE: du must be > 0");

    beta_p[0] = 1.0; alpha_p[0] = 2.0 - 3.0 * l1;
    beta_p[1] = 1.0 / g; alpha_p[1] = (-1.0 + 3.0 * l2) / g;
    if (!polarization_resolved) {
        alpha_p[0] = alpha_p[1] = 0.0;
        free_r0 = false; x0[2] = 0.0;
        rho_mode = kRhoFixed; x0[3] = 1.0;
    }

    // the IRF's FWHM (VV + VH), linear between bins
    std::vector<double> s(nf);
    for (int i = 0; i < nf; ++i) s[i] = irf[0][i] + irf[1][i];
    const int pk = static_cast<int>(std::max_element(s.begin(), s.end()) - s.begin());
    const double half = 0.5 * s[pk];
    if (!(s[pk] > 0)) throw std::invalid_argument("PhotonMLE: the IRF has no counts");
    double left = pk, right = pk;
    for (int i = pk; i > 0; --i)
        if (s[i - 1] < half) { left = (i - 1) + (half - s[i - 1]) / (s[i] - s[i - 1]); break; }
    for (int i = pk; i < nf - 1; ++i)
        if (s[i + 1] < half) { right = i + (s[i] - half) / (s[i] - s[i + 1]); break; }
    fwhm = std::max(1.0, right - left) * dt;
    if (m <= 0) m = std::max(1, static_cast<int>(std::floor(fwhm / (coarsen_n * dt))));

    // fit23 bin masses require the native table grid
    if (fit23_discrete) m = 1;
    // fit23 retains the supplied full-range background pattern
    zb = 0.0; zs = 0.0; tb_mean = 0.0;
    for (int p = 0; p < 2; ++p) {
        bfrac[p] = 0.0;
        for (int i = fit23_discrete && !conditional_window ? 0 : w0[p];
             i < (fit23_discrete && !conditional_window ? nf : w1[p]); ++i) {
            zb += bg[p][i]; bfrac[p] += bg[p][i]; zs += irf[p][i];
            tb_mean += bg[p][i] * (i + 0.5) * dt;
        }
    }
    bg_sum[0] = bfrac[0]; bg_sum[1] = bfrac[1];
    if (zb > 0) { tb_mean /= zb; const double divisor = fit23_discrete && !conditional_window ? std::max(1.0, zb) : zb; bfrac[0] /= divisor; bfrac[1] /= divisor; }
    if (!(zb > 0) && !fit23_fitting) { free_gamma = false; x0[1] = 0.0; }
    if (duration_likelihood && (fit23_fitting || (bg_rate_khz > 0 && (!(zb > 0) || !free_gamma))))
        throw std::invalid_argument("PhotonMLE: duration likelihood requires the photon fit, a background pattern and free gamma");
    if (count_prior && (fit23_fitting || (bg_rate_khz > 0 && (!(zb > 0) || !free_gamma))))
        throw std::invalid_argument("PhotonMLE: the background count prior requires the photon fit (fit23 mode has soft_bifl), a background pattern and free gamma");
}

void PhotonMLE::Impl::build_table() {
    const auto t0 = std::chrono::steady_clock::now();
    const double k_lo = 1.0 / std::max(b_tau.hi, 1e-6);
    const double k_hi = 1.0 / b_tau.lo + 1.0 / std::min(b_rho.lo, kRhoFloorPerrin);
    u_min = std::log(k_lo) - du;
    J = static_cast<int>(std::ceil((std::log(k_hi) + du - u_min) / du)) + 1;
    u_max = u_min + (J - 1) * du;
    for (int p = 0; p < 2; ++p) {
        edges[p].clear();
        for (int e = fit23_discrete ? 0 : w0[p]; e < (fit23_discrete ? nf : w1[p]); e += m) edges[p].push_back(e);
        edges[p].push_back(fit23_discrete ? nf : w1[p]);
        const int E = static_cast<int>(edges[p].size());
        tab[p].assign(static_cast<size_t>(E) * J * 4, 0.0);
        zmom[p].assign(static_cast<size_t>(J) * 3, 0.0);
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if (J > 4 && n_threads != 1) num_threads(n_threads > 0 ? n_threads : omp_get_max_threads())
#endif
    for (int jj = 0; jj < 2 * J; ++jj) {
        const int p = jj / J, j = jj % J;
        const double u = u_min + j * du, k = std::exp(u);
        ExpComponent<D1> cs;
        cs.compute(irf[p], D1(k, k), dt, period, fit23_discrete, convolution_stop);
        const int E = static_cast<int>(edges[p].size());
        D1 C(0.0, 0.0);
        double light = 0.0, mom = 0.0;
        int e = 0;
        for (int n = fit23_discrete ? 0 : w0[p]; n <= (fit23_discrete ? nf : w1[p]); ++n) {
            if (e < E && edges[p][e] == n) {
                const D1 f = cs.density(n, dt);
                double *t = tab[p].data() + (static_cast<size_t>(e) * J + j) * 4;
                t[0] = C.v; t[1] = C.d; t[2] = f.v; t[3] = f.d;
                ++e;
            }
            if (n == (fit23_discrete ? nf : w1[p])) break;
            const D1 M = cs.bin_mass(n, irf[p][n], dt, period);
            C += M;
            if (conditional_window && (n < w0[p] || n >= w1[p])) continue;
            light += M.v;
            mom += M.v * (n + 0.5) * dt;
        }
        zmom[p][3 * j] = light;
        zmom[p][3 * j + 1] = mom;
        zmom[p][3 * j + 2] = C.v;
    }
    for (n_lit = 0; n_lit < J && node_is_lit(n_lit);) ++n_lit;
    mean_falls = n_lit > 0;
    for (int j = 1; j < n_lit; ++j) mean_falls = mean_falls && node_mean(j) <= node_mean(j - 1) + dt;
    build_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

bool PhotonMLE::Impl::prepare(Ph &ph, int pol, int micro, float w) const {
    if (pol == 1 && shift != 0) {
        const long long span = static_cast<long long>(n_hist) * binning;
        long long c = (static_cast<long long>(micro) + static_cast<long long>(shift) * binning) % span;
        if (c < 0) c += span;
        micro = static_cast<int>(c);
    }
    if (micro < 0) return false;
    const double d = dt / binning;
    const int sub = micro % binning;
    return prepare_interval(ph, pol, micro / binning, sub * d, (sub + 1) * d, w);
}

bool PhotonMLE::Impl::prepare_interval(Ph &ph, int pol, int bin, double alpha, double beta,
                                       float w) const {
    ph.bin = bin;
    ph.w = w;
    ph.pol = static_cast<int8_t>(pol);
    ph.alpha = alpha;
    ph.beta = beta;
    ph.tmid = bin * dt + 0.5 * (ph.alpha + ph.beta);
    bool any = false;
    ph.bmass = 0.0; ph.smass = 0.0;
    for (int p = 0; p < 2; ++p) {
        ph.in[p] = 0;
        if (!(pol == p || pol == 2)) continue;
        if (bin < w0[p] || bin >= w1[p]) continue;
        ph.in[p] = 1;
        any = true;
        // endpoints in table cells
        const double xa = bin + ph.alpha / dt, xb = bin + ph.beta / dt;
        const int E = static_cast<int>(edges[p].size());
        auto locate = [&](double x, int &e, double &s) {
            int ee = static_cast<int>(std::floor((x - edges[p].front()) / m));
            if (ee > E - 2) ee = E - 2;
            if (ee < 0) ee = 0;
            const double lo = edges[p][ee], hi = edges[p][ee + 1];
            double ss = (x - lo) / (hi - lo);
            if (ss >= 1.0 - 1e-12) { ss = 0.0; ++ee; }   // on the next edge
            if (ss < 1e-12) ss = 0.0;
            e = ee; s = ss;
        };
        locate(xa, ph.ea[p], ph.sa[p]);
        locate(xb, ph.eb[p], ph.sb[p]);
        const double frac = (ph.beta - ph.alpha) / dt;
        if (zb > 0) ph.bmass += bg[p][bin] * frac / (fit23_discrete && !conditional_window ? 1.0 : zb);
        if (zs > 0) ph.smass += irf[p][bin] * frac / zs;
    }
    return any;
}

double PhotonMLE::Impl::r_corrected(double Sp, double Ss, double N, double gam) const {
    const double Bp = fit23_discrete && !conditional_window ? bg_sum[0] * (N / std::max(1.0, zb)) : N * bfrac[0];
    const double Bs = fit23_discrete && !conditional_window ? bg_sum[1] * (N / std::max(1.0, zb)) : N * bfrac[1];
    const double fp = gam < 1 ? (Sp - gam * Bp) / (1 - gam) : Sp - Bp;
    const double fs = gam < 1 ? (Ss - gam * Bs) / (1 - gam) : Ss - Bs;
    return (fp - g * fs) / (fp * (1 - 3 * l2) + (2 - 3 * l1) * g * fs);
}

/*!
 * u2 = log k2 and its derivatives with respect to y = (log tau, log rho, gamma, r0, sigma).
 *
 * fit / fixed: k2 = 1/tau + 1/rho. perrin (DecayFit23): rho = tau / (r0/r(gamma) - 1),
 * so k2 = k1 r0 / r, with r(gamma) = (A0 - gamma A1)/(B0 - gamma B1) the corrected
 * steady-state anisotropy (the 1 - gamma cancels), and rho floored at 1e-4 ns.
 */
PhotonMLE::Impl::U2 PhotonMLE::Impl::rate2(const double y[5], double Sp, double Ss, double N) const {
    U2 o{};
    const double k1 = std::exp(-y[0]);
    auto harmonic = [&](double inv_rho) {
        const double k2 = k1 + inv_rho;
        o.u2 = std::log(k2);
        const double a = k1 / k2, c = 1 - a;
        o.g[0] = -a;
        o.H[0][0] = a * c;
        return c;
    };
    if (rho_mode == kRhoFit) {
        const double c = harmonic(std::exp(-y[1]));
        o.g[1] = -c;
        o.H[0][1] = o.H[1][0] = -o.H[0][0];
        o.H[1][1] = o.H[0][0];
        o.rho = std::exp(y[1]);
        return o;
    }
    if (rho_mode == kRhoFixed) {
        harmonic(1.0 / x0[3]);
        o.rho = x0[3];
        return o;
    }
    const double r0 = y[3];
    const double Bp = N * bfrac[0], Bs = N * bfrac[1];
    const double A0 = Sp - g * Ss, A1 = Bp - g * Bs;
    const double c3 = (2 - 3 * l1) * g;
    const double B0 = Sp * (1 - 3 * l2) + c3 * Ss, B1 = Bp * (1 - 3 * l2) + c3 * Bs;
    const double gam = y[2];
    const double a = A0 - gam * A1, b = B0 - gam * B1;
    const double r = a / b;
    const double rho = std::exp(y[0]) / (r0 / r - 1);
    if (!(r > 0) || !(r0 > r) || !(rho >= kRhoFloorPerrin) || !std::isfinite(rho)) {
        if (r0 == r) { harmonic(0.0); o.rho = std::numeric_limits<double>::infinity(); return o; }
        harmonic(1.0 / kRhoFloorPerrin);
        o.rho = kRhoFloorPerrin;
        return o;
    }
    o.rho = rho;
    o.u2 = -y[0] + std::log(r0) - std::log(r);
    const double dl = -A1 / a + B1 / b;               // d log r / d gamma
    const double d2l = -A1 * A1 / (a * a) + B1 * B1 / (b * b);
    o.g[0] = -1.0;
    o.g[2] = -dl;
    o.g[3] = 1.0 / r0;
    o.H[2][2] = -d2l;
    o.H[3][3] = -1.0 / (r0 * r0);
    return o;
}

/*!
 * The burst log-likelihood in v = (u1, u2, r0, gamma, sigma), its gradient and Hessian
 * (order 2), from the table or (exact) from the closed form. order 0: value only.
 */
double PhotonMLE::Impl::score_v(const std::vector<Ph> &ph, double u1, double u2, double r0,
                                double gam, double sig, double gv[5], double Hv[5][5],
                                int order, bool exact, std::vector<double> *per_photon) const {
    // per polarisation: masses of each photon from rate 1 and 2 and the window totals
    const KCell c1 = kcell(u1), c2 = kcell(u2);
    double Z1[3] = {0, 0, 0}, Z2[3] = {0, 0, 0}, Zr[2] = {0, 0};
    // Z = sum_p beta_p Zp(u1) + r0 sum_p alpha_p Zp(u2); Z1 = d/du1 (val, d1, d2), Z2 = d/du2
    ExpComponent<D1> ex[2][2];
    if (exact) {
        for (int p = 0; p < 2; ++p) {
            ex[p][0].compute(irf[p], D1(std::exp(u1), std::exp(u1)), dt, period, fit23_discrete, convolution_stop);
            ex[p][1].compute(irf[p], D1(std::exp(u2), std::exp(u2)), dt, period, fit23_discrete, convolution_stop);
        }
    }
    double zp1[2][3], zp2[2][3];
    for (int p = 0; p < 2; ++p) {
        if (exact) {
            D1 a(0.0), b(0.0);
            for (int n = fit23_discrete && !conditional_window ? 0 : w0[p];
                 n < (fit23_discrete && !conditional_window ? nf : w1[p]); ++n) {
                a += ex[p][0].bin_mass(n, irf[p][n], dt, period);
                b += ex[p][1].bin_mass(n, irf[p][n], dt, period);
            }
            zp1[p][0] = a.v; zp1[p][1] = a.d; zp1[p][2] = 0;
            zp2[p][0] = b.v; zp2[p][1] = b.d; zp2[p][2] = 0;
        } else {
            const int E = edge_count(p);
            cdf(p, E - 1, 0.0, c1, zp1[p]);
            cdf(p, E - 1, 0.0, c2, zp2[p]);
            if (fit23_discrete && conditional_window) {
                double a[3], b[3], c[3], d[3];
                cdf(p, w0[p], 0.0, c1, a); cdf(p, w1[p], 0.0, c1, b);
                cdf(p, w0[p], 0.0, c2, c); cdf(p, w1[p], 0.0, c2, d);
                for (int k = 0; k < 3; ++k) { zp1[p][k] = b[k] - a[k]; zp2[p][k] = d[k] - c[k]; }
            }
        }
        for (int q = 0; q < 3; ++q) {
            Z1[q] += beta_p[p] * zp1[p][q];
            Z2[q] += r0 * alpha_p[p] * zp2[p][q];
        }
        Zr[0] += alpha_p[p] * zp2[p][0];
        Zr[1] += alpha_p[p] * zp2[p][1];
    }
    const double Zt = Z1[0] + Z2[0];
    const double phi = 1.0 - gam - sig;
    double f = 0.0;
    if (order > 0) {
        for (int a = 0; a < 5; ++a) { gv[a] = 0; for (int b = 0; b < 5; ++b) Hv[a][b] = 0; }
    }
    // dZ in (u1, u2, r0) and second derivatives
    const double Za[3] = {Z1[1], Z2[1], Zr[0]};
    double Zab[3][3] = {{Z1[2], 0, 0}, {0, Z2[2], Zr[1]}, {0, Zr[1], 0}};
    for (size_t i = 0; i < ph.size(); ++i) {
        const Ph &P = ph[i];
        double F = 0, F1 = 0, F11 = 0, F2 = 0, F22 = 0, Fr = 0, Fr2 = 0;
        for (int p = 0; p < 2; ++p) {
            if (!P.in[p]) continue;
            double m1[3], m2[3];
            if (exact) {
                const D1 a = ex[p][0].mass(P.bin, irf[p][P.bin], P.alpha, P.beta, dt, period);
                const D1 b = ex[p][1].mass(P.bin, irf[p][P.bin], P.alpha, P.beta, dt, period);
                m1[0] = a.v; m1[1] = a.d; m1[2] = 0;
                m2[0] = b.v; m2[1] = b.d; m2[2] = 0;
            } else {
                double a0[3], a1[3], b0[3], b1[3];
                cdf(p, fit23_discrete ? P.bin + 1 : P.eb[p], fit23_discrete ? 0.0 : P.sb[p], c1, a1);
                cdf(p, fit23_discrete ? P.bin : P.ea[p], fit23_discrete ? 0.0 : P.sa[p], c1, a0);
                cdf(p, fit23_discrete ? P.bin + 1 : P.eb[p], fit23_discrete ? 0.0 : P.sb[p], c2, b1);
                cdf(p, fit23_discrete ? P.bin : P.ea[p], fit23_discrete ? 0.0 : P.sa[p], c2, b0);
                const double frac = fit23_discrete ? (P.beta - P.alpha) / dt : 1.0;
                for (int q = 0; q < 3; ++q) { m1[q] = (a1[q] - a0[q]) * frac; m2[q] = (b1[q] - b0[q]) * frac; }
            }
            F += beta_p[p] * m1[0] + r0 * alpha_p[p] * m2[0];
            F1 += beta_p[p] * m1[1]; F11 += beta_p[p] * m1[2];
            F2 += r0 * alpha_p[p] * m2[1]; F22 += r0 * alpha_p[p] * m2[2];
            Fr += alpha_p[p] * m2[0]; Fr2 += alpha_p[p] * m2[1];
        }
        const double qv = F / Zt;
        double L = phi * qv + gam * P.bmass + sig * P.smass;
        if (!(L > kProbFloor)) L = kProbFloor;
        const double lL = std::log(L);
        f += P.w * lL;
        if (per_photon) (*per_photon)[i] = lL;
        if (order == 0) continue;
        const double Fa[3] = {F1, F2, Fr};
        const double Fab[3][3] = {{F11, 0, 0}, {0, F22, Fr2}, {0, Fr2, 0}};
        double qa[3], qab[3][3];
        for (int a = 0; a < 3; ++a) qa[a] = (Fa[a] - qv * Za[a]) / Zt;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                qab[a][b] = (Fab[a][b] - qa[a] * Za[b] - qa[b] * Za[a] - qv * Zab[a][b]) / Zt;
        // L in v = (u1, u2, r0, gamma, sigma)
        double La[5] = {phi * qa[0], phi * qa[1], phi * qa[2], P.bmass - qv, P.smass - qv};
        double Lab[5][5] = {};
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) Lab[a][b] = phi * qab[a][b];
            Lab[a][3] = Lab[3][a] = -qa[a];
            Lab[a][4] = Lab[4][a] = -qa[a];
        }
        const double w = P.w, iL = 1.0 / L;
        for (int a = 0; a < 5; ++a) {
            gv[a] += w * La[a] * iL;
            for (int b = 0; b < 5; ++b) Hv[a][b] += w * (Lab[a][b] * iL - La[a] * La[b] * iL * iL);
        }
    }
    return f;
}

/// -logL in y, with gradient and Hessian (order 2), from the table
double PhotonMLE::Impl::eval(const std::vector<Ph> &ph, const double y[5], double Sp, double Ss,
                             double N, double grad[5], double H[5][5], int order) const {
    const U2 u = rate2(y, Sp, Ss, N);
    if (fit23_discrete && !free_r0 && !free_sigma && rho_mode != kRhoFit) {
        const KCell c1 = kcell(-y[0]), c2 = kcell(u.u2);
        const int ix[2] = {0, 2};
        const double u1[2] = {-1.0, 0.0}, u2[2] = {u.g[0], u.g[2]};
        double Z = 0, Za[2] = {}, Zab[2][2] = {};
        for (int p = 0; p < 2; ++p) {
            double a[3], b[3];
            cdf(p, edge_count(p) - 1, 0.0, c1, a);
            cdf(p, edge_count(p) - 1, 0.0, c2, b);
            if (conditional_window) {
                double a0[3], a1[3], b0[3], b1[3];
                cdf(p, w0[p], 0.0, c1, a0); cdf(p, w1[p], 0.0, c1, a1);
                cdf(p, w0[p], 0.0, c2, b0); cdf(p, w1[p], 0.0, c2, b1);
                for (int k = 0; k < 3; ++k) { a[k] = a1[k] - a0[k]; b[k] = b1[k] - b0[k]; }
            }
            const double aa = beta_p[p], bb = y[3] * alpha_p[p];
            Z += aa * a[0] + bb * b[0];
            for (int i = 0; i < 2; ++i) {
                Za[i] += aa * a[1] * u1[i] + bb * b[1] * u2[i];
                for (int j = 0; j < 2; ++j)
                    Zab[i][j] += aa * a[2] * u1[i] * u1[j] + bb * (b[2] * u2[i] * u2[j] + b[1] * u.H[ix[i]][ix[j]]);
            }
        }
        if (order > 0) {
            for (int i = 0; i < 5; ++i) { grad[i] = 0; for (int j = 0; j < 5; ++j) H[i][j] = 0; }
        }
        const double phi = 1.0 - y[2] - y[4];
        double result = 0;
        for (const Ph &P : ph) {
            double F = 0, Fa[2] = {}, Fab[2][2] = {};
            for (int p = 0; p < 2; ++p) {
                if (!P.in[p]) continue;
                double a0[3], a1[3], b0[3], b1[3];
                cdf(p, P.bin, 0.0, c1, a0); cdf(p, P.bin + 1, 0.0, c1, a1);
                cdf(p, P.bin, 0.0, c2, b0); cdf(p, P.bin + 1, 0.0, c2, b1);
                const double frac = (P.beta - P.alpha) / dt;
                const double aa = beta_p[p] * frac, bb = y[3] * alpha_p[p] * frac;
                F += aa * (a1[0] - a0[0]) + bb * (b1[0] - b0[0]);
                if (order == 0) continue;
                for (int i = 0; i < 2; ++i) {
                    Fa[i] += aa * (a1[1] - a0[1]) * u1[i] + bb * (b1[1] - b0[1]) * u2[i];
                    for (int j = 0; j < 2; ++j)
                        Fab[i][j] += aa * (a1[2] - a0[2]) * u1[i] * u1[j] + bb * ((b1[2] - b0[2]) * u2[i] * u2[j] + (b1[1] - b0[1]) * u.H[ix[i]][ix[j]]);
                }
            }
            const double q = F / Z;
            const double L = std::max(phi * q + y[2] * P.bmass + y[4] * P.smass, kProbFloor);
            result -= P.w * std::log(L);
            if (order == 0) continue;
            double qa[2];
            for (int i = 0; i < 2; ++i) qa[i] = (Fa[i] - q * Za[i]) / Z;
            double La[2] = {phi * qa[0], phi * qa[1] + P.bmass - q};
            for (int i = 0; i < 2; ++i) {
                grad[ix[i]] -= P.w * La[i] / L;
                for (int j = 0; j < 2; ++j) {
                    const double qab = (Fab[i][j] - qa[i] * Za[j] - qa[j] * Za[i] - q * Zab[i][j]) / Z;
                    const double Lab = phi * qab - (i == 1 ? qa[j] : 0.0) - (j == 1 ? qa[i] : 0.0);
                    H[ix[i]][ix[j]] -= P.w * (Lab / L - La[i] * La[j] / (L * L));
                }
            }
        }
        return result;
    }
    double gv[5], Hv[5][5];
    const double f = score_v(ph, -y[0], u.u2, y[3], y[2], y[4], gv, Hv, order, false, nullptr);
    if (order == 0) return -f;
    // Jacobian rows of v = (u1, u2, r0, gamma, sigma) in y
    double Jm[5][5] = {};
    Jm[0][0] = -1.0;
    for (int b = 0; b < 5; ++b) Jm[1][b] = u.g[b];
    Jm[2][3] = 1.0; Jm[3][2] = 1.0; Jm[4][4] = 1.0;
    for (int a = 0; a < 5; ++a) {
        double s = 0;
        for (int v = 0; v < 5; ++v) s += gv[v] * Jm[v][a];
        grad[a] = -s;
        for (int b = 0; b < 5; ++b) {
            double h = gv[1] * u.H[a][b];
            for (int v = 0; v < 5; ++v)
                for (int w = 0; w < 5; ++w) h += Jm[v][a] * Hv[v][w] * Jm[w][b];
            H[a][b] = -h;
        }
    }
    return -f;
}

/// -logL in y and its exact gradient, from the closed form; optionally 2I*
double PhotonMLE::Impl::eval_exact(const std::vector<Ph> &ph, const double y[5], double Sp,
                                   double Ss, double N, double grad[5],
                                   std::vector<double> *per_photon, double *two_istar) const {
    const U2 u = rate2(y, Sp, Ss, N);
    double gv[5], Hv[5][5];
    double f = 0.0;
    if (grad || per_photon) {
        f = score_v(ph, -y[0], u.u2, y[3], y[2], y[4], gv, Hv, 1, true, per_photon);
        if (grad) {
            double Jm[5][5] = {};
            Jm[0][0] = -1.0;
            for (int b = 0; b < 5; ++b) Jm[1][b] = u.g[b];
            Jm[2][3] = 1.0; Jm[3][2] = 1.0; Jm[4][4] = 1.0;
            for (int a = 0; a < 5; ++a) {
                double s = 0;
                for (int v = 0; v < 5; ++v) s += gv[v] * Jm[v][a];
                grad[a] = -s;
            }
        }
    }
    if (two_istar) {
        // DecayFit23's 2I*: -sum_c n_c log(N P_c / n_c) / n_channels over (polarisation, bin)
        const double k1 = std::exp(-y[0]), k2 = std::exp(u.u2);
        ExpComponent<double> e[2][2];
        double Zt = 0;
        for (int p = 0; p < 2; ++p) {
            e[p][0].compute(irf[p], k1, dt, period, fit23_discrete, convolution_stop);
            e[p][1].compute(irf[p], k2, dt, period, fit23_discrete, convolution_stop);
            for (int n = fit23_discrete && !conditional_window ? 0 : w0[p];
                 n < (fit23_discrete && !conditional_window ? nf : w1[p]); ++n)
                Zt += beta_p[p] * e[p][0].bin_mass(n, irf[p][n], dt, period) +
                      y[3] * alpha_p[p] * e[p][1].bin_mass(n, irf[p][n], dt, period);
        }
        const double gam = y[2], sig = y[4], phi = 1 - gam - sig;
        std::vector<std::pair<long long, double>> cells;
        cells.reserve(ph.size());
        for (const Ph &P : ph) {
            const long long key = static_cast<long long>(P.pol == 2 ? 0 : P.pol) * (nf + 1) + P.bin;
            cells.emplace_back(key, P.w);
        }
        std::sort(cells.begin(), cells.end());
        double W = 0;
        for (size_t i = 0; i < cells.size();) {
            size_t k = i;
            double n = 0;
            while (k < cells.size() && cells[k].first == cells[i].first) n += cells[k++].second;
            const int pol = static_cast<int>(cells[i].first / (nf + 1));
            const int bin = static_cast<int>(cells[i].first % (nf + 1));
            double P = 0;
            for (int p = 0; p < 2; ++p) {
                const bool use = mirror ? true : (p == pol);
                if (!use || bin < w0[p] || bin >= w1[p]) continue;
                const double F = beta_p[p] * e[p][0].bin_mass(bin, irf[p][bin], dt, period) +
                                 y[3] * alpha_p[p] * e[p][1].bin_mass(bin, irf[p][bin], dt, period);
                P += phi * F / Zt + (zb > 0 ? gam * bg[p][bin] / (fit23_discrete && !conditional_window ? 1.0 : zb) : 0) +
                     (zs > 0 ? sig * irf[p][bin] / zs : 0);
            }
            if (P > 0) W += n * std::log(N * P / n);
            i = k;
        }
        *two_istar = -W / std::max(1, two_istar_channels);
    }
    return -f;
}


template <typename Feval>
inline double brent_minimize_tau(double a, double b, Feval &&feval,
                                 double tol, int max_iter) {
    const double gc = 0.5 * (3.0 - std::sqrt(5.0));  // golden-section fraction
    const double eps = std::sqrt(std::numeric_limits<double>::epsilon());
    double x = a + gc * (b - a), w = x, v = x;
    double fx = feval(x), fw = fx, fv = fx;
    double d = 0.0, e = 0.0;
    for (int iter = 0; iter < max_iter; ++iter) {
        double m = 0.5 * (a + b);
        double tol1 = eps * std::fabs(x) + tol;
        double tol2 = 2.0 * tol1;
        if (std::fabs(x - m) <= tol2 - 0.5 * (b - a)) break;
        double pp = 0.0, q = 0.0, r = 0.0;
        bool golden = true;
        if (std::fabs(e) > tol1) {  // try a parabolic interpolation step
            r = (x - w) * (fx - fv);
            q = (x - v) * (fx - fw);
            pp = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if (q > 0.0) pp = -pp;
            q = std::fabs(q);
            double etemp = e;
            e = d;
            if (std::fabs(pp) < std::fabs(0.5 * q * etemp) &&
                pp > q * (a - x) && pp < q * (b - x)) {
                d = pp / q;
                double u = x + d;
                if (u - a < tol2 || b - u < tol2)
                    d = (m > x) ? tol1 : -tol1;
                golden = false;
            }
        }
        if (golden) {  // fall back to a golden-section step
            e = (x < m) ? (b - x) : (a - x);
            d = gc * e;
        }
        double u = (std::fabs(d) >= tol1) ? (x + d)
                                          : (x + ((d > 0.0) ? tol1 : -tol1));
        double fu = feval(u);
        if (fu <= fx) {
            if (u < x) b = x; else a = x;
            v = w; fv = fw; w = x; fw = fx; x = u; fx = fu;
        } else {
            if (u < x) a = u; else b = u;
            if (fu <= fw || w == x) { v = w; fv = fw; w = u; fw = fu; }
            else if (fu <= fv || v == x || v == w) { v = u; fv = fu; }
        }
    }
    return x;
}


PhotonMLE::Impl::Fit23Work::Fit23Work(const Impl &o, const std::vector<Ph> &ph) : owner(&o) {
    counts.assign(2 * o.nf, 0); model.resize(2 * o.nf);
    for (const Ph &p : ph) {
        if (p.pol == 2 && o.mirror) { counts[p.bin] += static_cast<int>(p.w); counts[o.nf + p.bin] += static_cast<int>(p.w); }
        else if (p.pol < 2) counts[p.pol * o.nf + p.bin] += static_cast<int>(p.w);
    }
    for (int j = 0; j < o.nf; ++j) {
        Sp += counts[j]; Ss += counts[o.nf + j];
        if (counts[j] || counts[o.nf + j]) paired.push_back(j);
    }
    N = Sp + Ss;
    for (int j = 0; j < 2 * o.nf; ++j) if (counts[j]) occupied.push_back(j);
    for (int p = 0; p < 2; ++p) {
        ir.insert(ir.end(), o.irf[p].begin(), o.irf[p].end());
        background.insert(background.end(), o.bg[p].begin(), o.bg[p].end());
    }
}

double PhotonMLE::Impl::Fit23Work::score(double *x, bool report) {
    const Impl &o = *owner;
    ++iterations;
    const double tau = soft_floor(x[0], 1e-3), gamma = std::max(0.0, std::min(0.999, x[1]));
    double rho = x[3];
    if (derive_rho) { rho = std::max(tau / (x[2] / corrected(gamma) - 1.0), 1e-4); x[3] = rho; }
    rho = soft_floor(rho, 1e-6);
    const double taurho = 1.0 / (1.0 / tau + 1.0 / rho);
    double vp[4] = {1.0, tau, x[2] * (2.0 - 3.0 * o.l1), taurho};
    double vs[4] = {1.0 / o.g, tau, (1.0 / o.g) * x[2] * (-1.0 + 3.0 * o.l2), taurho};
    fit_fconv_per_cs_2ch(model.data(), model.data() + o.nf, vp, vs, ir.data(), ir.data() + o.nf,
                         2, o.nf, o.period, o.convolution_stop, o.dt);
    double sum = 0;
    for (double v : model) sum += v;
    const double scale = sum > 0 ? (1 - gamma) / sum : 0;
    for (int j = 0; j < 2 * o.nf; ++j) model[j] = model[j] * scale + background[j] * gamma;
    for (int j = 0; j < 2 * o.nf; ++j) model[j] *= N;
    if (report) return decay_objective_score(o.fit_objective, counts.data(), model.data(), o.nf, true);
    double w = 0;
    if (o.fit_objective == 0) {
        for (int j : occupied) w += counts[j] * log_m_ext(model[j]);
        w = -w;
    } else if (o.fit_objective == 1) {
        for (int j : paired) w += wcm_p2s(counts[j] + 2 * counts[j + o.nf], model[j], model[j + o.nf]);
        w = -w;
    } else w = decay_objective_score(o.fit_objective, counts.data(), model.data(), o.nf, false);
    if (o.soft_bifl) {
        const double b = gamma * std::max(1.0, o.zb);
        if (b > 0) w -= b * std::log(b) - loggammaf(b + 1.0);
    }
    return w / o.nf;
}

double PhotonMLE::Impl::Fit23Work::gradient(double *x, double *out, void *v) {
    auto &w = *static_cast<Fit23Work *>(v);
    const Impl &o = *w.owner;
    using G = GradVec<2>;
    using T = Dual<G>;
    T raw_tau(x[0]), raw_gamma(x[1]); raw_tau.grad[0] = 1; raw_gamma.grad[1] = 1;
    const T tau = soft_floor_ad(raw_tau, 1e-3), gamma = clamp_value_ad(raw_gamma, 0.0, 0.999);
    T rho(x[3]);
    if (w.derive_rho) {
        const double scale = w.N / std::max(1.0, o.zb);
        const T fp = (w.Sp - gamma * (o.bg_sum[0] * scale)) / (1 - gamma);
        const T fs = (w.Ss - gamma * (o.bg_sum[1] * scale)) / (1 - gamma);
        const T r = (fp - o.g * fs) / (fp * (1 - 3 * o.l2) + (2 - 3 * o.l1) * o.g * fs);
        rho = tau / (x[2] / r - 1);
        if (rho < 1e-4) rho = T(1e-4);
    }
    rho = soft_floor_ad(rho, 1e-6);
    const T taurho = 1.0 / (1.0 / tau + 1.0 / rho);
    T vp[4] = {T(1), tau, T(x[2] * (2 - 3 * o.l1)), taurho};
    T vs[4] = {T(1.0 / o.g), tau, T((1.0 / o.g) * x[2] * (-1 + 3 * o.l2)), taurho};
    std::vector<T> model(2 * o.nf);
    fit_fconv_per_cs_ad(model.data(), vp, w.ir.data(), 2, o.nf, o.period, o.convolution_stop, o.dt);
    fit_fconv_per_cs_ad(model.data() + o.nf, vs, w.ir.data() + o.nf, 2, o.nf, o.period, o.convolution_stop, o.dt);
    T sum(0);
    for (const T &m : model) sum += m;
    if (sum > 0) {
        const T scale = (1 - gamma) / sum;
        for (int j = 0; j < 2 * o.nf; ++j) model[j] = (model[j] * scale + T(w.background[j]) * gamma) * w.N;
    } else for (int j = 0; j < 2 * o.nf; ++j) model[j] = T(w.background[j]) * gamma * w.N;
    T score(0);
    for (int j : w.occupied) score += w.counts[j] * log_m_ext_ad(model[j]);
    score = -score;
    if (o.soft_bifl) {
        const double B = std::max(1.0, o.zb), gam = gamma.val;
        auto term = [&](double z) { const double b = z * B; return b > 0 ? b * std::log(b) - loggammaf(b + 1) : 0.0; };
        const double h = 1e-6 * std::max(1.0, std::fabs(gam));
        const double d = (term(gam + h) - term(gam - h)) / (2 * h);
        G grad = gamma.grad; grad *= d;
        score = score - T(term(gam), grad);
    }
    score = score / double(o.nf);
    out[0] = score.grad[0]; out[1] = score.grad[1]; out[2] = out[3] = 0;
    return score.val;
}

void PhotonMLE::Impl::fit_burst23(std::vector<Ph> &ph, PhotonMLEResult &res, long long b) const {
    Fit23Work w(*this, ph);
    res.i64["n_vv"][b] = static_cast<long long>(w.Sp);
    res.i64["n_vh"][b] = mirror ? 0 : static_cast<long long>(w.Ss);
    res.i64["n_photons"][b] = res.i64["n_vv"][b] + res.i64["n_vh"][b];
    if (res.i64["n_photons"][b] < min_photons || w.N <= 0) return;
    w.derive_rho = rho_mode != kRhoFixed;
    double x[4] = {x0[0], x0[1], x0[2], x0[3]};
    res.f64["tau_start"][b] = x[0];
    int info = 1;
    if (free_tau && !free_gamma && rho_mode == kRhoFixed) {
        auto f = [&](double tau) { x[0] = tau; return w.score(x); };
        x[0] = brent_minimize_tau(1e-3, period, f, 1e-4, 100);
        w.score(x);
    } else {
        bfgs solver(Fit23Work::target, 4);
        if (fit_objective == 0) solver.set_gradient(Fit23Work::gradient);
        solver.set_bounds(0, 1e-3, std::numeric_limits<double>::infinity());
        solver.set_bounds(1, 0.0, 0.999);
        solver.fix(1); solver.fix(2); solver.fix(3);
        if (free_tau) info = solver.minimize(x, &w); else solver.fix(0);
        if (free_gamma) { solver.free(1); info = solver.minimize(x, &w); }
    }
    // As in fit23, the reported objective is that of the returned parameters: the optimizer's
    // last evaluation is a line-search trial.
    const double target = w.score(x);
    const double objective = decay_objective_score(fit_objective, w.counts.data(),
                                                    w.model.data(), nf, true);
    x[1] = std::max(0.0, std::min(0.999, x[1]));
    if (info == 5 || x[0] < 0) x[0] = -1;
    for (int j = 0; j < 4; ++j) res.f64[j == 0 ? "tau" : j == 1 ? "gamma" : j == 2 ? "r0" : "rho"][b] = x[j];
    res.f64["sigma"][b] = 0;
    res.f64["r_scatter"][b] = w.corrected(x[1]);
    res.f64["r_experimental"][b] = w.corrected(0);
    res.f64["r"][b] = x[2] / (1 + x[0] / x[3]);
    res.f64["two_istar"][b] = objective;
    res.f64["log_likelihood"][b] = -target * nf;
    res.f64["log_likelihood_table"][b] = kNaN;
    res.i64["iterations"][b] = w.iterations;
    res.i64["converged"][b] = x[0] >= 0;
    int reason = 0;
    if (!std::isfinite(x[0])) reason = 3;
    else if (x[0] < 0) reason = 2;
    else if (x[0] <= 0.5 * dt || x[0] <= 0) reason = 4;
    else if ((reject_hi - reject_lo) * dt > 0 && x[0] > (reject_hi - reject_lo) * dt) reason = 5;
    else if (x[1] >= 0.99) reason = 6;
    res.i64["reason"][b] = reason;
}

namespace {
//! psi(x), x > 0: recurrence to x >= 6, then the asymptotic series (|error| < 1e-12).
double digamma_pos(double x) {
    double r = 0.0;
    while (x < 6.0) { r -= 1.0 / x; x += 1.0; }
    const double f = 1.0 / (x * x);
    return r + std::log(x) - 0.5 / x - f * (1.0 / 12 - f * (1.0 / 120 - f * (1.0 / 252 - f / 240)));
}
//! psi'(x), x > 0, the same way.
double trigamma_pos(double x) {
    double r = 0.0;
    while (x < 6.0) { r += 1.0 / (x * x); x += 1.0; }
    const double f = 1.0 / (x * x);
    return r + 1.0 / x + 0.5 * f + f / x * (1.0 / 6 - f * (1.0 / 30 - f * (1.0 / 42 - f / 30)));
}
}  // namespace

void PhotonMLE::Impl::fit_burst(std::vector<Ph> &ph, double duration_ms, PhotonMLEResult &res,
                                long long b, bool initial_stage) const {
    if (fit23_fitting) { fit_burst23(ph, res, b); return; }
    if (fit23_discrete && binning == 1 && ph.size() >= 70 && ph.size() <= 1000000 &&
        std::all_of(ph.begin(), ph.end(), [](const Ph &p) { return p.w == 1.0f; })) {
        std::sort(ph.begin(), ph.end(), [](const Ph &a, const Ph &b) {
            return a.pol == b.pol ? a.bin < b.bin : a.pol < b.pol;
        });
        size_t write = 0;
        for (size_t read = 0; read < ph.size(); ++read) {
            if (write && ph[write - 1].pol == ph[read].pol && ph[write - 1].bin == ph[read].bin)
                ph[write - 1].w += ph[read].w;
            else
                ph[write++] = ph[read];
        }
        ph.resize(write);
    }
    double Sp = 0, Ss = 0, N = 0;
    for (const Ph &P : ph) {
        N += P.w;
        if (P.pol == 1) Ss += P.w; else Sp += P.w;
    }
    res.i64["n_vv"][b] = static_cast<long long>(Sp);
    res.i64["n_vh"][b] = static_cast<long long>(Ss);
    res.i64["n_photons"][b] = static_cast<long long>(N);
    res.i64["reason"][b] = 1;
    if (N <= 0 || N < static_cast<double>(min_photons)) return;
    const bool use_duration = duration_likelihood && !initial_stage;
    if (use_duration && (N < 2 || !std::isfinite(duration_ms) || duration_ms <= 0)) {
        res.i64["reason"][b] = 3;
        return;
    }
    const bool use_bifl = count_prior && !initial_stage;
    if (use_bifl && (!std::isfinite(duration_ms) || duration_ms <= 0)) {
        res.i64["reason"][b] = 3;
        return;
    }
    if (mirror) { Sp = N; Ss = 0; }

    double warm_tau = kNaN, warm_gamma = kNaN;
    long long warm_iterations = 0;
    if (use_duration && bg_rate_khz > 0) {
        PhotonMLEResult initial;
        initial.resize(1);
        fit_burst(ph, duration_ms, initial, 0, true);
        warm_tau = initial.f64["tau"][0];
        warm_gamma = initial.f64["gamma"][0];
        warm_iterations = initial.i64["iterations"][0];
    }

    // ---- start values ----
    double gam0 = x0[1];
    if (!initial_stage && free_gamma && bg_rate_khz > 0 && duration_ms > 0)
        gam0 = bg_rate_khz * duration_ms / N;
    if (std::isfinite(warm_gamma)) gam0 = std::max(1e-6, warm_gamma);
    if (free_gamma) gam0 = std::min(std::max(gam0, 0.0), std::isfinite(warm_gamma) ? b_gamma.hi : 0.9);
    if (!(zb > 0)) gam0 = 0.0;
    double tau0 = x0[0];
    if (free_tau) {
        double tm = 0;
        for (const Ph &P : ph) tm += P.w * P.tmid;
        tm /= N;
        const double sig0 = x0[4];
        const double phi0 = 1 - gam0 - sig0;
        double tf = (tm - gam0 * tb_mean) / std::max(phi0, 1e-3);
        // the lifetime whose window mean is that of the photons
        double u = u_min;
        if (mean_falls) {
            int jlo = 0, jhi = n_lit - 1;
            if (tf >= node_mean(jlo)) u = u_min;
            else if (tf <= node_mean(jhi)) u = u_min + jhi * du;
            else {
                while (jhi - jlo > 1) {
                    const int mid = (jlo + jhi) / 2;
                    if (node_mean(mid) > tf) jlo = mid; else jhi = mid;
                }
                const double a = node_mean(jlo), c = node_mean(jhi);
                u = u_min + du * (jlo + (a - tf) / (a - c));
            }
        }
        tau0 = std::exp(-u);
    }
    if (free_tau) tau0 = std::min(std::max(tau0, b_tau.lo * 1.01), b_tau.hi * 0.99);
    if (std::isfinite(warm_tau) && warm_tau > 0) tau0 = std::min(std::max(warm_tau, b_tau.lo), b_tau.hi);
    double rho0 = x0[3];
    if (rho_mode == kRhoFit) {
        const double r = r_corrected(Sp, Ss, N, gam0);
        if (r > 0.01 && r < 0.95 * x0[2]) rho0 = tau0 / (x0[2] / r - 1);
        rho0 = std::min(std::max(rho0, b_rho.lo * 1.01), b_rho.hi * 0.99);
    }
    res.f64["tau_start"][b] = tau0;

    double y[5] = {std::log(tau0), std::log(rho0 > 0 ? rho0 : 1.0), gam0, x0[2], x0[4]};
    bool free_[5] = {free_tau, rho_mode == kRhoFit, free_gamma, free_r0, free_sigma};
    if ((use_duration || use_bifl) && bg_rate_khz == 0) { y[2] = 0.0; free_[2] = false; }
    const double lo[5] = {std::log(b_tau.lo), std::log(b_rho.lo), b_gamma.lo, b_r0.lo, b_sigma.lo};
    const double hi[5] = {std::log(b_tau.hi), std::log(b_rho.hi), b_gamma.hi, b_r0.hi, b_sigma.hi};
    auto clampy = [&](double *z) {
        for (int i = 0; i < 5; ++i) if (free_[i]) z[i] = std::min(std::max(z[i], lo[i]), hi[i]);
        if (z[2] + z[4] > 0.999) z[4] = std::max(0.0, 0.999 - z[2]);
    };
    clampy(y);

    const double expected_bg = bg_rate_khz * duration_ms;
    auto count_nll = [&](const double *z, double *g, double h[5][5]) {
        if (!use_duration || expected_bg == 0) return 0.0;
        const double gamma = z[2];
        if (!(gamma > 0)) return std::numeric_limits<double>::infinity();
        const double expected_total = expected_bg / gamma;
        const double intervals = N - 1.0;
        if (g) g[2] += (intervals - expected_total) / gamma;
        if (h) h[2][2] += (2.0 * expected_total - intervals) / (gamma * gamma);
        return expected_total - intervals - intervals * std::log(expected_total / intervals);
    };
    // Soft BIFL: the gamma*N background photons of the burst are Poisson with mean
    // `expected_bg`: -ln P = mu - x ln mu + lnGamma(x + 1), x = gamma N. Reported relative
    // to its value at x = mu, so 0 means "as much background as the rate predicts" (the
    // minimum, about half a photon below mu, is slightly negative).
    const double bifl_ref = expected_bg > 0
            ? expected_bg - expected_bg * std::log(expected_bg) + std::lgamma(expected_bg + 1.0) : 0.0;
    auto bifl_nll = [&](const double *z, double *g, double h[5][5]) {
        if (!use_bifl || expected_bg == 0) return 0.0;
        const double x = std::max(z[2], 0.0) * N;
        if (g) g[2] += N * (digamma_pos(x + 1.0) - std::log(expected_bg));
        if (h) h[2][2] += N * N * trigamma_pos(x + 1.0);
        return expected_bg - x * std::log(expected_bg) + std::lgamma(x + 1.0) - bifl_ref;
    };
    auto table_eval = [&](const double *z, double *g, double h[5][5], int order) {
        const double v = eval(ph, z, Sp, Ss, N, g, h, order);
        return v + count_nll(z, order ? g : nullptr, order ? h : nullptr)
                 + bifl_nll(z, order ? g : nullptr, order ? h : nullptr);
    };
    auto exact_eval = [&](const double *z, double *g) {
        const double v = eval_exact(ph, z, Sp, Ss, N, g, nullptr, nullptr);
        return v + count_nll(z, g, nullptr) + bifl_nll(z, g, nullptr);
    };

    // With a pulse late in the window or after it, the mean arrival time does not fall with k:
    // short lifetimes have their light at the end of the window, or none in it. The start is
    // then the most likely of some lifetimes.
    if (free_tau && !mean_falls && !(std::isfinite(warm_tau) && warm_tau > 0)) {
        constexpr int kStarts = 32;
        double best = std::numeric_limits<double>::infinity(), z[5];
        std::copy(y, y + 5, z);
        for (int i = 0; i < kStarts; ++i) {
            z[0] = lo[0] + (hi[0] - lo[0]) * (i + 0.5) / kStarts;
            if (!has_light(std::exp(z[0]))) continue;
            const double v = table_eval(z, nullptr, nullptr, 0);
            if (v < best) { best = v; y[0] = z[0]; }
        }
        res.f64["tau_start"][b] = std::exp(y[0]);
    }

    // ---- bounded LM-damped Newton on the table ----
    double grad[5], H[5][5];
    double f = table_eval(y, grad, H, 2);
    int it = 0;
    bool converged = false;
    double lambda = 1e-3;
    const double ftol = 1e-10 * (1 + std::fabs(f));
    for (; it < max_iter && std::isfinite(f); ++it) {
        int idx[5], nfree = 0;
        for (int i = 0; i < 5; ++i) {
            if (!free_[i]) continue;
            const bool at_lo = y[i] <= lo[i] + 1e-12 && grad[i] > 0;
            const bool at_hi = y[i] >= hi[i] - 1e-12 && grad[i] < 0;
            if (at_lo || at_hi) continue;
            idx[nfree++] = i;
        }
        if (nfree == 0) { converged = true; break; }
        double gmax = 0;
        for (int a = 0; a < nfree; ++a) gmax = std::max(gmax, std::fabs(grad[idx[a]]));
        if (gmax < 1e-8 * std::max(1.0, N)) { converged = true; break; }
        bool accepted = false;
        double fn = f, yn[5];
        for (int tries = 0; tries < 30; ++tries) {
            double A[25], rhs[5], step[5];
            for (int a = 0; a < nfree; ++a) {
                rhs[a] = -grad[idx[a]];
                for (int c = 0; c < nfree; ++c) A[a * nfree + c] = H[idx[a]][idx[c]];
                A[a * nfree + a] += lambda * std::max(std::fabs(H[idx[a]][idx[a]]), 1e-8);
            }
            if (!cholesky_solve(A, rhs, static_cast<size_t>(nfree), step)) { lambda *= 10; continue; }
            for (int i = 0; i < 5; ++i) yn[i] = y[i];
            for (int a = 0; a < nfree; ++a) yn[idx[a]] += step[a];
            clampy(yn);
            fn = table_eval(yn, nullptr, nullptr, 0);
            if (std::isfinite(fn) && fn <= f) { accepted = true; break; }
            lambda *= 10;
            if (lambda > 1e14) break;
        }
        if (!accepted) { converged = true; break; }   // no descent left at this precision
        double dmax = 0;
        for (int i = 0; i < 5; ++i) dmax = std::max(dmax, std::fabs(yn[i] - y[i]));
        const double df = f - fn;
        for (int i = 0; i < 5; ++i) y[i] = yn[i];
        lambda = std::max(lambda * 0.1, 1e-12);
        f = table_eval(y, grad, H, 2);
        if (df < ftol && dmax < 1e-7) { converged = true; ++it; break; }
    }
    // ---- exact final step: Newton with the exact gradient, the table's Hessian ----
    double ge[5];
    double fe = exact_final ? exact_eval(y, ge) : f;
    if (exact_final && std::isfinite(fe)) {
        for (int k = 0; k < 4; ++k) {
            int idx[5], nfree = 0;
            for (int i = 0; i < 5; ++i) {
                if (!free_[i]) continue;
                if ((y[i] <= lo[i] + 1e-12 && ge[i] > 0) || (y[i] >= hi[i] - 1e-12 && ge[i] < 0)) continue;
                idx[nfree++] = i;
            }
            if (nfree == 0) break;
            double A[25], rhs[5], step[5];
            for (int a = 0; a < nfree; ++a) {
                rhs[a] = -ge[idx[a]];
                for (int c = 0; c < nfree; ++c) A[a * nfree + c] = H[idx[a]][idx[c]];
                A[a * nfree + a] += 1e-12 * std::max(std::fabs(H[idx[a]][idx[a]]), 1e-8);
            }
            if (!cholesky_solve(A, rhs, static_cast<size_t>(nfree), step)) break;
            double dec = 0;
            for (int a = 0; a < nfree; ++a) dec -= step[a] * ge[idx[a]];
            if (!(dec > 1e-14 * (1 + std::fabs(fe)))) break;
            double yn[5];
            for (int i = 0; i < 5; ++i) yn[i] = y[i];
            for (int a = 0; a < nfree; ++a) yn[idx[a]] += step[a];
            clampy(yn);
            double gn[5];
            const double fn = exact_eval(yn, gn);
            if (!(std::isfinite(fn) && fn <= fe + 1e-13 * (1 + std::fabs(fe)))) break;
            for (int i = 0; i < 5; ++i) { y[i] = yn[i]; ge[i] = gn[i]; }
            fe = fn;
            double gtmp[5];
            table_eval(y, gtmp, H, 2);
        }
    }
    double two_istar = kNaN;
    double gdummy[5];
    if (std::isfinite(fe)) {
        if (exact_final && !use_duration) eval_exact(ph, y, Sp, Ss, N, nullptr, nullptr, &two_istar);
        else fe = eval_exact(ph, y, Sp, Ss, N, gdummy, nullptr, &two_istar);
    }
    const double ft = eval(ph, y, Sp, Ss, N, nullptr, nullptr, 0);
    const U2 u = rate2(y, Sp, Ss, N);

    // a lifetime that sends no light into the window is no result
    const bool lit = has_light(std::exp(y[0]));
    if (free_tau && !lit) { converged = false; two_istar = kNaN; }
    const double tau = free_tau && !lit ? kNaN : std::exp(y[0]);
    res.f64["tau"][b] = tau;
    res.f64["rho"][b] = u.rho;
    res.f64["gamma"][b] = y[2];
    res.f64["r0"][b] = y[3];
    res.f64["sigma"][b] = y[4];
    res.f64["r"][b] = y[3] / (1 + tau / u.rho);
    res.f64["r_scatter"][b] = r_corrected(Sp, Ss, N, y[2]);
    res.f64["r_experimental"][b] = (Sp - g * Ss) / (Sp * (1 - 3 * l2) + (2 - 3 * l1) * g * Ss);
    if (!polarization_resolved)
        for (const char *name : {"rho", "r0", "r", "r_scatter", "r_experimental"}) res.f64[name][b] = kNaN;
    res.f64["log_likelihood"][b] = -fe;
    res.f64["log_likelihood_table"][b] = -ft;
    if (use_bifl) {
        res.f64["expected_background"][b] = expected_bg;
        res.f64["background_count_nll"][b] = bifl_nll(y, nullptr, nullptr);
    }
    if (use_duration) {
        const double penalty = count_nll(y, nullptr, nullptr);
        res.f64["duration_nll"][b] = penalty;
        res.f64["log_likelihood_joint"][b] = -fe - penalty;
    }
    res.f64["two_istar"][b] = two_istar;
    res.i64["iterations"][b] = it + warm_iterations;
    res.i64["converged"][b] = converged ? 1 : 0;
    // the fused pipeline's reject_reason
    int reason = 0;
    const double span = (reject_hi - reject_lo) * dt;
    if (!std::isfinite(tau) || !std::isfinite(fe)) reason = 3;
    else if (!converged) reason = 2;
    else if (tau <= 0.5 * dt) reason = 4;
    else if (span > 0 && tau > span) reason = 5;
    else if (y[2] >= 0.99) reason = 6;
    res.i64["reason"][b] = reason;
}

template <class Fill>
std::shared_ptr<PhotonMLEResult> PhotonMLE::Impl::batch(long long n, Fill fill) const {
    auto res = std::make_shared<PhotonMLEResult>();
    res->resize(n);
    const auto t0 = std::chrono::steady_clock::now();
    int threads = 1;
#ifdef _OPENMP
    threads = n_threads > 0 ? n_threads : omp_get_max_threads();
#endif
    long long photons = 0;
#pragma omp parallel num_threads(threads) reduction(+ : photons)
    {
        std::vector<Ph> ph;
#pragma omp for schedule(dynamic, 16)
        for (long long b = 0; b < n; ++b) {
            ph.clear();
            double duration = 0.0;
            fill(b, ph, duration);
            photons += static_cast<long long>(ph.size());
            fit_burst(ph, duration, *res, b);
        }
    }
    const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    json st = {{"seconds", s}, {"threads", threads}, {"bursts", n}, {"photons_scored", photons},
               {"table_seconds", build_s}};
    res->stats_json_ = st.dump();
    return res;
}

// ---------------------------------------------------------------------------------------
// PhotonMLE
// ---------------------------------------------------------------------------------------

PhotonMLE::PhotonMLE(const std::string &config) : impl_(std::make_shared<Impl>()) {
    json j;
    try {
        j = json::parse(config);
    } catch (const std::exception &e) {
        throw std::invalid_argument(std::string("PhotonMLE: config is not JSON: ") + e.what());
    }
    impl_->configure(j);
    impl_->build_table();
}

PhotonMLE::~PhotonMLE() = default;

std::shared_ptr<PhotonMLEResult> PhotonMLE::fit_photons(int *micro, int n_micro, signed char *pol,
                                                        int n_pol, long long *offsets, int n_offsets,
                                                        double *durations, int n_durations) {
    if (n_micro != n_pol) throw std::invalid_argument("PhotonMLE.fit_photons: micro and pol differ in length");
    if (n_offsets < 1) throw std::invalid_argument("PhotonMLE.fit_photons: offsets needs n_bursts + 1 entries");
    for (int i = 1; i < n_offsets; ++i)
        if (offsets[i] < offsets[i - 1] || offsets[i] > n_micro || offsets[0] < 0)
            throw std::invalid_argument("PhotonMLE.fit_photons: offsets must be increasing and inside the photons");
    const Impl &I = *impl_;
    const long long n = n_offsets - 1;
    if ((I.duration_likelihood || I.count_prior) && n_durations != n)
        throw std::invalid_argument("PhotonMLE.fit_photons: the duration likelihood and the background count prior need one duration per burst");
    return I.batch(n, [&](long long b, std::vector<Ph> &ph, double &dur) {
        dur = (durations != nullptr && b < n_durations) ? durations[b] : 0.0;
        for (long long i = offsets[b]; i < offsets[b + 1]; ++i) {
            Ph p;
            int q = pol[i];
            if (I.mirror) q = 2;
            if (q < 0 || q > 2) continue;
            if (I.prepare(p, q, micro[i], 1.0f)) ph.push_back(p);
        }
    });
}

std::shared_ptr<PhotonMLEResult> PhotonMLE::fit_tttr(std::shared_ptr<TTTR> tttr, long long *first,
                                                     int n_first, long long *last, int n_last) {
    if (!tttr) throw std::invalid_argument("PhotonMLE.fit_tttr: no TTTR");
    if (n_first != n_last) throw std::invalid_argument("PhotonMLE.fit_tttr: first and last differ in length");
    if (impl_->channels.empty()) throw std::invalid_argument("PhotonMLE.fit_tttr: the config has no channels");
    const Impl &I = *impl_;
    TTTR &t = *tttr;
    const long long N = static_cast<long long>(t.size());
    double res_ms = I.macro_res > 0 ? I.macro_res * 1e3 : t.get_header()->get_macro_time_resolution() * 1e3;
    if (I.duration_likelihood && (!(res_ms > 0) || !std::isfinite(res_ms)))
        throw std::invalid_argument("PhotonMLE.fit_tttr: duration likelihood needs macro-time resolution");
    return I.batch(n_first, [&](long long b, std::vector<Ph> &ph, double &dur) {
        const long long s = std::max(0LL, first[b]), e = std::min(N - 1, last[b]);
        dur = e >= s ? static_cast<double>(t.get_macro_time_at(e) - t.get_macro_time_at(s)) * res_ms : 0.0;
        long long first_selected = -1, last_selected = -1;
        for (long long i = s; i <= e; ++i) {
            const signed char ch = t.get_routing_channel_at(static_cast<size_t>(i));
            const int q = I.role_of[static_cast<unsigned char>(ch)];
            if (q < 0) continue;
            Ph p;
            if (I.prepare(p, q, t.get_micro_time_at(static_cast<size_t>(i)), 1.0f)) {
                ph.push_back(p);
                if (first_selected < 0) first_selected = i;
                last_selected = i;
            }
        }
        if (I.duration_likelihood)
            dur = last_selected > first_selected && first_selected >= 0
                    ? static_cast<double>(t.get_macro_time_at(last_selected) - t.get_macro_time_at(first_selected)) * res_ms : 0.0;
    });
}

std::shared_ptr<PhotonMLEResult> PhotonMLE::fit_csr(long long *indptr, int n_indptr, int *bins,
                                                    int n_bins, int *counts, int n_counts,
                                                    int n_columns_per_role,
                                                    double *durations, int n_durations) {
    if (n_bins != n_counts) throw std::invalid_argument("PhotonMLE.fit_csr: bins and counts differ in length");
    if (n_indptr < 1) throw std::invalid_argument("PhotonMLE.fit_csr: indptr needs n_rows + 1 entries");
    if (indptr[0] != 0 || indptr[n_indptr - 1] != n_bins)
        throw std::invalid_argument("PhotonMLE.fit_csr: indptr must span the bins");
    for (int i = 1; i < n_indptr; ++i)
        if (indptr[i] < indptr[i - 1] || indptr[i] > n_bins)
            throw std::invalid_argument("PhotonMLE.fit_csr: indptr must be increasing and inside the bins");
    for (int i = 0; i < n_bins; ++i)
        if (bins[i] < 0) throw std::invalid_argument("PhotonMLE.fit_csr: negative column index");
    const Impl &I = *impl_;
    if (I.duration_likelihood)
        throw std::invalid_argument("PhotonMLE.fit_csr: duration likelihood requires photon timestamps");
    if (I.count_prior && n_durations != n_indptr - 1)
        throw std::invalid_argument("PhotonMLE.fit_csr: the background count prior needs one burst duration (ms) per row");
    const int ncol = n_columns_per_role > 0 ? n_columns_per_role : I.n_hist;
    if (ncol <= 0) throw std::invalid_argument("PhotonMLE.fit_csr: invalid column count");
    return I.batch(n_indptr - 1, [&](long long b, std::vector<Ph> &ph, double &dur) {
        dur = (durations != nullptr && b < n_durations) ? durations[b] : 0.0;
        for (long long k = indptr[b]; k < indptr[b + 1] && k < n_bins; ++k) {
            const int c = bins[k];
            int role = c / ncol;
            const int bin = c % ncol;
            if (role > 1) continue;
            if (I.mirror) role = 2;
            if (counts[k] <= 0) continue;
            int at = bin;
            if (role == 1 && I.shift != 0) { at = (bin + I.shift) % I.n_hist; if (at < 0) at += I.n_hist; }
            Ph p;
            if (I.prepare_interval(p, role, at, 0.0, I.dt, static_cast<float>(counts[k]))) ph.push_back(p);
        }
    });
}

double PhotonMLE::fit23_objective(const std::vector<double> &params, int *micro, int n_micro,
                                      signed char *pol, int n_pol) const {
    if (params.size() < 4 || n_micro != n_pol) throw std::invalid_argument("PhotonMLE.fit23_objective: invalid input");
    std::vector<Ph> ph;
    for (int i = 0; i < n_micro; ++i) { Ph p; if (impl_->prepare(p, impl_->mirror ? 2 : pol[i], micro[i], 1.0f)) ph.push_back(p); }
    Impl::Fit23Work w(*impl_, ph);
    double x[4] = {params[0], params[1], params[2], params[3]};
    return w.score(x);
}

double PhotonMLE::log_likelihood(const std::vector<double> &params, int *micro, int n_micro,
                                 signed char *pol, int n_pol, bool exact) const {
    std::vector<double> lp = photon_log_prob(params, micro, n_micro, pol, n_pol, exact);
    double s = 0;
    for (double v : lp) if (!std::isnan(v)) s += v;
    return s;
}

std::vector<double> PhotonMLE::photon_log_prob(const std::vector<double> &params, int *micro,
                                               int n_micro, signed char *pol, int n_pol,
                                               bool exact) const {
    if (n_micro != n_pol) throw std::invalid_argument("PhotonMLE: micro and pol differ in length");
    if (params.size() < 4) throw std::invalid_argument("PhotonMLE: params = [tau, gamma, r0, rho(, sigma)]");
    const Impl &I = *impl_;
    std::vector<Ph> ph;
    std::vector<int> where;
    for (int i = 0; i < n_micro; ++i) {
        Ph p;
        int q = I.mirror ? 2 : pol[i];
        if (q < 0 || q > 2) continue;
        if (I.prepare(p, q, micro[i], 1.0f)) { ph.push_back(p); where.push_back(i); }
    }
    const double tau = params[0], gam = params[1];
    const double r0 = I.polarization_resolved ? params[2] : 0.0;
    const double rho = I.polarization_resolved ? params[3] : 1.0;
    const double sig = params.size() > 4 ? params[4] : 0.0;
    const double u1 = -std::log(tau), u2 = std::log(1.0 / tau + 1.0 / rho);
    std::vector<double> lp(ph.size());
    double gv[5], Hv[5][5];
    I.score_v(ph, u1, u2, r0, gam, sig, gv, Hv, 0, exact, &lp);
    std::vector<double> out(static_cast<size_t>(n_micro), kNaN);
    for (size_t i = 0; i < ph.size(); ++i) out[where[i]] = lp[i];
    return out;
}

int PhotonMLE::table_step() const { return impl_->m; }
int PhotonMLE::table_nodes() const { return impl_->J; }
double PhotonMLE::table_du() const { return impl_->du; }
long long PhotonMLE::table_bytes() const {
    return static_cast<long long>((impl_->tab[0].size() + impl_->tab[1].size()) * sizeof(double));
}
double PhotonMLE::irf_fwhm() const { return impl_->fwhm; }
double PhotonMLE::table_seconds() const { return impl_->build_s; }

std::string PhotonMLE::info_json() const {
    const Impl &I = *impl_;
    json j = {{"convolution_mode", I.fit23_discrete ? "fit23" : "continuous"}, {"dt", I.dt}, {"period", I.period}, {"binning", I.binning}, {"g", I.g}, {"l1", I.l1},
              {"l2", I.l2}, {"window_vv", {I.w0[0], I.w1[0]}}, {"window_vh", {I.w0[1], I.w1[1]}},
              {"mirror", I.mirror}, {"polarization_resolved", I.polarization_resolved}, {"irf_fwhm_ns", I.fwhm}, {"table_step", I.m},
              {"background_duration_likelihood", I.duration_likelihood}, {"background_count_prior", I.count_prior}, {"background_rate_khz", I.bg_rate_khz},
              {"coarsen_n", I.coarsen_n}, {"du", I.du}, {"nodes", I.J},
              {"k_range", {std::exp(I.u_min), std::exp(I.u_max)}},
              {"edges", {I.edges[0].size(), I.edges[1].size()}}, {"table_bytes", table_bytes()},
              {"table_seconds", I.build_s},
              {"rho_mode", I.rho_mode == Impl::kRhoFit ? "fit" : (I.rho_mode == Impl::kRhoPerrin ? "perrin" : "fixed")},
              {"free", {{"tau", I.free_tau}, {"gamma", I.free_gamma}, {"r0", I.free_r0}, {"sigma", I.free_sigma}}}};
    return j.dump();
}

}  // namespace tttrlib
