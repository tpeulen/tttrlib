// SPDX-License-Identifier: BSD-3-Clause
#include "ReferenceDecayLinearization.h"
#include "Registry.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>

namespace {

// dense solve, partial pivoting; the systems are ~10x10
bool solve(std::vector<double> A, std::vector<double> b, std::vector<double>& x) {
    const size_t n = b.size();
    for (size_t c = 0; c < n; ++c) {
        size_t piv = c;
        for (size_t r = c + 1; r < n; ++r)
            if (std::fabs(A[r * n + c]) > std::fabs(A[piv * n + c])) piv = r;
        if (std::fabs(A[piv * n + c]) < 1e-300) return false;
        if (piv != c) {
            for (size_t k = 0; k < n; ++k) std::swap(A[c * n + k], A[piv * n + k]);
            std::swap(b[c], b[piv]);
        }
        for (size_t r = c + 1; r < n; ++r) {
            double f = A[r * n + c] / A[c * n + c];
            if (f == 0.0) continue;
            for (size_t k = c; k < n; ++k) A[r * n + k] -= f * A[c * n + k];
            b[r] -= f * b[c];
        }
    }
    x.assign(n, 0.0);
    for (size_t i = n; i-- > 0;) {
        double s = b[i];
        for (size_t k = i + 1; k < n; ++k) s -= A[i * n + k] * x[k];
        x[i] = s / A[i * n + i];
    }
    return true;
}

bool invert(const std::vector<double>& A, size_t n, std::vector<double>& inv) {
    inv.assign(n * n, 0.0);
    std::vector<double> col;
    for (size_t j = 0; j < n; ++j) {
        std::vector<double> e(n, 0.0);
        e[j] = 1.0;
        if (!solve(A, e, col)) return false;
        for (size_t i = 0; i < n; ++i) inv[i * n + j] = col[i];
    }
    return true;
}

// local mean of v over the codes with ok != 0, Hann weights of half-width h
std::vector<double> local_mean(const std::vector<double>& v, const std::vector<char>& ok, int h) {
    const int n = static_cast<int>(v.size());
    std::vector<double> kern(2 * h + 1);
    for (int i = -h; i <= h; ++i) kern[i + h] = 0.5 + 0.5 * std::cos(M_PI * i / (h + 1.0));
    std::vector<double> out(n, 1.0);
    for (int c = 0; c < n; ++c) {
        double num = 0.0, den = 0.0;
        for (int i = std::max(0, c - h); i <= std::min(n - 1, c + h); ++i)
            if (ok[i]) {
                num += kern[i - c + h] * v[i];
                den += kern[i - c + h];
            }
        if (den > 0) out[c] = num / den;
    }
    return out;
}

double poisson_nll(double y, double mu) {
    mu = std::max(mu, 1e-300);
    return y > 0 ? mu - y * std::log(mu) : mu;
}

}  // namespace

ReferenceDecayLinearization::ReferenceDecayLinearization(int n_codes, double code_width, double period)
    : _n(n_codes), _dt(code_width), _period(period), _lo(0), _hi(n_codes), _p(1), _window(128),
      _max_iter(60), _active(0), _tol(0.05), _tau_fixed(0.0), _tau0(3.0), _tau(0.0), _tau_error(0.0),
      _iterations(0) {
    if (n_codes <= 1) throw std::invalid_argument("n_codes must be larger than one");
    if (!(code_width > 0) || !(period > 0))
        throw std::invalid_argument("code_width and period must be positive");
}

int ReferenceDecayLinearization::add_decay(int channel, const std::vector<double>& counts, int tail_start,
                                           int tail_stop, int pre_start, int pre_stop) {
    if (static_cast<int>(counts.size()) != _n)
        throw std::invalid_argument("counts must have n_codes entries");
    if (tail_start < 0 || tail_stop > _n || tail_stop - tail_start < 2)
        throw std::invalid_argument("the tail window [tail_start, tail_stop) is empty or outside the codes");
    Hist h{channel, counts, std::vector<char>(_n, 0), std::vector<char>(_n, 0), false, 1.0, 0.0};
    for (int c = tail_start; c < tail_stop; ++c) h.cov[c] = 1;
    if (pre_start >= 0 && pre_stop > pre_start) {
        if (pre_stop > tail_start) throw std::invalid_argument("the pre-pulse window must end before the tail window");
        for (int c = pre_start; c < pre_stop; ++c) h.cov[c] = h.pre[c] = 1;
    }
    _hists.push_back(h);
    return static_cast<int>(_hists.size()) - 1;
}

int ReferenceDecayLinearization::add_flat(int channel, const std::vector<double>& counts, int start, int stop) {
    if (static_cast<int>(counts.size()) != _n)
        throw std::invalid_argument("counts must have n_codes entries");
    if (start < 0 || stop > _n || stop - start < 2)
        throw std::invalid_argument("the flat window [start, stop) is empty or outside the codes");
    Hist h{channel, counts, std::vector<char>(_n, 0), std::vector<char>(_n, 0), true, 0.0, 1.0};
    for (int c = start; c < stop; ++c) h.cov[c] = 1;
    _hists.push_back(h);
    return static_cast<int>(_hists.size()) - 1;
}

void ReferenceDecayLinearization::set_range(int start, int stop) {
    if (start < 0 || stop > _n || stop - start < 2) throw std::invalid_argument("invalid usable range");
    _lo = start;
    _hi = stop;
}

void ReferenceDecayLinearization::set_free_edges(int start_codes, int end_codes) {
    if (start_codes < 0 || end_codes < 0) throw std::invalid_argument("free edge zones cannot be negative");
    _fs = start_codes;
    _fe = end_codes;
}

void ReferenceDecayLinearization::set_gap_window(int codes) {
    if (codes < 0) throw std::invalid_argument("the gap window cannot be negative");
    _gap_window = codes;
}

void ReferenceDecayLinearization::fill_gaps() {
    if (_gap_window <= 0) return;
    const int W = _gap_window;
    for (auto& kv : _d) {
        const int ch = kv.first;
        std::vector<double> cnt(_n, 0.0);
        for (const auto& h : _hists)
            if (h.channel == ch && !h.flat)
                for (int c = 0; c < _n; ++c) cnt[c] += h.y[c];
        auto& d = kv.second;
        auto& cov = _covered[ch];
        auto& sig = _sigma[ch];
        std::vector<char> gap(_n, 0);
        std::vector<double> e(_n, 0.0);
        // the scatter of d the fitted windows show: what a local fit may leave as residual
        double vd = 0.0, nd = 0.0;
        for (int c = core_lo(); c < core_hi(); ++c)
            if (cov[c] && d[c] > 0) { vd += (d[c] - 1.0) * (d[c] - 1.0); nd += 1.0; }
        vd = nd > 0 ? vd / nd : 0.0;
        for (int c = _lo; c < _hi; ++c) {
            if (cov[c] || is_free(c) || cnt[c] <= 0) continue;
            // count-weighted quadratic of log(counts) in x = (j - c) / W, value at x = 0. Where
            // the response is steep (the rise) a wide quadratic does not follow it: halve the
            // window until the residual is what DNL and Poisson noise explain.
            bool done = false;
            for (int Wc = W; Wc >= 6 && !done; Wc /= 2) {
                double A[9] = {0}, b[3] = {0};
                for (int j = std::max(_lo, c - Wc); j < std::min(_hi, c + Wc + 1); ++j) {
                    if (cnt[j] <= 0) continue;
                    const double x = static_cast<double>(j - c) / Wc, wt = cnt[j];
                    const double v[3] = {1.0, x, x * x}, ly = std::log(cnt[j]);
                    for (int r = 0; r < 3; ++r) {
                        b[r] += wt * v[r] * ly;
                        for (int q = 0; q < 3; ++q) A[3 * r + q] += wt * v[r] * v[q];
                    }
                }
                std::vector<double> q;
                if (!solve(std::vector<double>(A, A + 9), std::vector<double>(b, b + 3), q)) break;
                double res = 0.0, expect = 0.0, m = 0.0;
                for (int j = std::max(_lo, c - Wc); j < std::min(_hi, c + Wc + 1); ++j) {
                    if (cnt[j] <= 0) continue;
                    const double x = static_cast<double>(j - c) / Wc;
                    const double r = std::log(cnt[j]) - (q[0] + q[1] * x + q[2] * x * x);
                    res += r * r;
                    expect += 1.0 / cnt[j] + vd;
                    m += 1.0;
                }
                if (res <= 2.0 * expect || Wc / 2 < 6) {
                    e[c] = cnt[c] / std::exp(q[0]);
                    gap[c] = 1;
                    done = true;
                }
            }
        }
        // missing codes inside the gap stay zero and count in the local mean, as elsewhere
        std::vector<char> pool(_n, 0);
        for (int c = 0; c < _n; ++c) pool[c] = gap[c] || (!cov[c] && !is_free(c) && d[c] == 0.0 && c >= _lo && c < _hi);
        const std::vector<double> m = local_mean(e, pool, _window);
        for (int c = 0; c < _n; ++c)
            if (gap[c] && m[c] > 0) {
                // a width from the local fit, not from the decay model: get_covered stays false
                d[c] = e[c] / m[c];
                sig[c] = d[c] / std::sqrt(cnt[c]);
            }
    }
}

void ReferenceDecayLinearization::set_inl_order(int p) {
    if (p < 0 || p > 3) throw std::invalid_argument("the INL order must be between 0 and 3");
    _p = p;
}

void ReferenceDecayLinearization::set_window(int codes) {
    if (codes < 4) throw std::invalid_argument("the window must span at least 4 codes");
    _window = codes;
}

void ReferenceDecayLinearization::set_fixed_lifetime(double tau) { _tau_fixed = tau > 0 ? tau : 0.0; }
void ReferenceDecayLinearization::set_initial_lifetime(double tau) {
    if (!(tau > 0)) throw std::invalid_argument("the initial lifetime must be positive");
    _tau0 = tau;
}
void ReferenceDecayLinearization::set_iterations(int max_iter, double tolerance) {
    _max_iter = std::max(1, max_iter);
    _tol = tolerance > 0 ? tolerance : 0.05;
}

void ReferenceDecayLinearization::check_channel(int channel) const {
    if (!_w.count(channel))
        throw std::invalid_argument("no result for routing channel " + std::to_string(channel) +
                                    " (not added, or compute() not run)");
}

std::vector<double> ReferenceDecayLinearization::slow(int channel) const {
    std::vector<double> S(_n, 1.0);
    const auto& k = _kappa.at(channel);
    for (int c = core_lo(); c < core_hi(); ++c) {
        double e = 0.0;
        for (int j = 0; j < _p; ++j) e += k[j] * _legendre[c][j];
        S[c] = std::exp(e);
    }
    return S;
}

void ReferenceDecayLinearization::update_widths() {
    for (auto& kv : _d) {
        const int ch = kv.first;
        std::vector<double> S = slow(ch), w(_n, 1.0);
        double mean = 0.0;
        for (int c = _lo; c < _hi; ++c) mean += S[c] * kv.second[c];
        mean /= (_hi - _lo);
        for (int c = _lo; c < _hi; ++c) w[c] = S[c] * kv.second[c] / mean;
        _w[ch] = w;
    }
}

void ReferenceDecayLinearization::fit() {
    // theta = [log tau, kappa (p per channel), (a_k, b_k) per histogram]
    std::vector<int> chans;
    for (auto& kv : _d) chans.push_back(kv.first);
    const size_t nc = chans.size(), nh = _hists.size(), p = static_cast<size_t>(_p);
    const size_t np = 1 + p * nc + 2 * nh;
    auto chan_index = [&](int ch) { return static_cast<size_t>(std::find(chans.begin(), chans.end(), ch) - chans.begin()); };

    std::map<int, std::vector<double>> tc;
    for (int ch : chans) {
        const auto& w = _w[ch];
        std::vector<double> t(_n);
        double acc = 0.0;
        for (int c = 0; c < _n; ++c) {
            t[c] = _dt * (acc + 0.5 * w[c]);
            acc += w[c];
        }
        tc[ch] = t;
    }
    std::vector<double> th(np, 0.0);
    th[0] = std::log(_tau);
    for (size_t i = 0; i < nc; ++i)
        for (size_t j = 0; j < p; ++j) th[1 + i * p + j] = _kappa[chans[i]][j];
    for (size_t k = 0; k < nh; ++k) {
        th[1 + p * nc + 2 * k] = _hists[k].a;
        th[2 + p * nc + 2 * k] = _hists[k].b;
    }
    std::vector<char> free(np, 1);
    if (_tau_fixed > 0) free[0] = 0;
    for (size_t i = 0; i < nc; ++i)
        for (size_t j = static_cast<size_t>(_active); j < p; ++j) free[1 + i * p + j] = 0;
    for (size_t k = 0; k < nh; ++k)
        if (_hists[k].flat) free[1 + p * nc + 2 * k] = 0;

    auto accumulate = [&](const std::vector<double>& t_, std::vector<double>* g, std::vector<double>* F) {
        double nll = 0.0;
        const double tau = std::exp(t_[0]);
        std::vector<double> J(np);
        for (size_t k = 0; k < nh; ++k) {
            const Hist& h = _hists[k];
            const size_t ci = chan_index(h.channel);
            const auto& d = _d[h.channel];
            const auto& t = tc[h.channel];
            const double a = t_[1 + p * nc + 2 * k], b = t_[2 + p * nc + 2 * k];
            for (int c = 0; c < _n; ++c) {
                if (!h.cov[c] || d[c] <= 0 || is_free(c)) continue;
                double e = 0.0;
                if (c >= core_lo() && c < core_hi())
                    for (size_t j = 0; j < p; ++j) e += t_[1 + ci * p + j] * _legendre[c][j];
                const double base = _dt * d[c] * std::exp(e);
                const double tt = h.pre[c] ? t[c] + _period : t[c];
                const double E = std::exp(-tt / tau);
                const double mu = std::max(base * (a * E + b), 1e-300);
                nll += poisson_nll(h.y[c], mu);
                if (!g) continue;
                std::fill(J.begin(), J.end(), 0.0);
                J[0] = base * a * E * tt / tau;
                if (c >= core_lo() && c < core_hi())
                    for (size_t j = 0; j < p; ++j) J[1 + ci * p + j] = mu * _legendre[c][j];
                J[1 + p * nc + 2 * k] = base * E;
                J[2 + p * nc + 2 * k] = base;
                const double r = h.y[c] / mu - 1.0;
                for (size_t i = 0; i < np; ++i) {
                    if (J[i] == 0.0) continue;
                    (*g)[i] += J[i] * r;
                    for (size_t m = i; m < np; ++m) (*F)[i * np + m] += J[i] * J[m] / mu;
                }
            }
        }
        if (F)
            for (size_t i = 0; i < np; ++i)
                for (size_t m = 0; m < i; ++m) (*F)[i * np + m] = (*F)[m * np + i];
        return nll;
    };

    double lambda = 1e-3;
    double f0 = accumulate(th, nullptr, nullptr);
    std::vector<size_t> idx;
    for (size_t i = 0; i < np; ++i)
        if (free[i]) idx.push_back(i);
    const size_t nf = idx.size();
    std::vector<double> Ffree(nf * nf), D(nf);
    for (int iter = 0; iter < 60; ++iter) {
        std::vector<double> g(np, 0.0), F(np * np, 0.0);
        accumulate(th, &g, &F);
        std::vector<double> gi(nf);
        for (size_t i = 0; i < nf; ++i) {
            D[i] = 1.0 / std::sqrt(std::max(F[idx[i] * np + idx[i]], 1e-300));
            gi[i] = g[idx[i]] * D[i];
            for (size_t m = 0; m < nf; ++m) Ffree[i * nf + m] = F[idx[i] * np + idx[m]] * D[i] * D[m];
        }
        std::vector<double> trial, step;
        double f1 = f0;
        bool accepted = false;
        while (lambda < 1e10) {
            std::vector<double> A = Ffree;
            for (size_t i = 0; i < nf; ++i) A[i * nf + i] += lambda;
            if (!solve(A, gi, step)) {
                lambda *= 10;
                continue;
            }
            trial = th;
            for (size_t i = 0; i < nf; ++i) trial[idx[i]] += step[i] * D[i];
            for (size_t k = 0; k < nh; ++k) {
                trial[1 + p * nc + 2 * k] = std::max(trial[1 + p * nc + 2 * k], 0.0);
                trial[2 + p * nc + 2 * k] = std::max(trial[2 + p * nc + 2 * k], 0.0);
            }
            f1 = accumulate(trial, nullptr, nullptr);
            if (f1 <= f0) {
                accepted = true;
                break;
            }
            lambda *= 10;
        }
        if (!accepted) break;
        lambda = std::max(lambda / 10, 1e-8);
        const bool done = f0 - f1 < 1e-10 * std::fabs(f0) + 1e-9;
        th = trial;
        f0 = f1;
        if (done) break;
    }
    // Fisher error of tau at the optimum
    {
        std::vector<double> g(np, 0.0), F(np * np, 0.0), inv;
        accumulate(th, &g, &F);
        for (size_t i = 0; i < nf; ++i) {
            D[i] = 1.0 / std::sqrt(std::max(F[idx[i] * np + idx[i]], 1e-300));
            for (size_t m = 0; m < nf; ++m) Ffree[i * nf + m] = F[idx[i] * np + idx[m]] * D[i] * D[m];
        }
        _tau_error = 0.0;
        if (free[0] && invert(Ffree, nf, inv)) _tau_error = std::exp(th[0]) * std::sqrt(std::max(inv[0], 0.0)) * D[0];
    }
    _tau = std::exp(th[0]);
    for (size_t i = 0; i < nc; ++i)
        for (size_t j = 0; j < p; ++j) _kappa[chans[i]][j] = th[1 + i * p + j];
    for (size_t k = 0; k < nh; ++k) {
        _hists[k].a = th[1 + p * nc + 2 * k];
        _hists[k].b = th[2 + p * nc + 2 * k];
    }
}

void ReferenceDecayLinearization::compute() {
    bool any_decay = false;
    for (const auto& h : _hists) any_decay |= !h.flat;
    if (!any_decay) throw std::invalid_argument("add at least one reference decay");
    _d.clear();
    _w.clear();
    _sigma.clear();
    _covered.clear();
    _kappa.clear();
    for (const auto& h : _hists) {
        _d[h.channel] = std::vector<double>(_n, 1.0);
        _kappa[h.channel] = std::vector<double>(_p, 0.0);
    }
    _legendre.assign(_n, std::vector<double>(_p, 0.0));
    if (core_hi() - core_lo() < 2) throw std::invalid_argument("the free edge zones leave no core range");
    for (int c = core_lo(); c < core_hi(); ++c) {
        const double x = 2.0 * (c - core_lo() + 0.5) / (core_hi() - core_lo()) - 1.0;
        double pm = 1.0, pj = x;
        for (int j = 1; j <= _p; ++j) {
            _legendre[c][j - 1] = pj;
            const double pn = ((2.0 * j + 1.0) * x * pj - j * pm) / (j + 1.0);
            pm = pj;
            pj = pn;
        }
    }
    _tau = _tau_fixed > 0 ? _tau_fixed : _tau0;
    update_widths();
    // a, b start: least squares of y = dt (a E + b) per histogram at the starting lifetime
    for (auto& h : _hists) {
        double sEE = 0, sE1 = 0, s11 = 0, syE = 0, sy1 = 0, ysum = 0;
        double acc = 0.0;
        for (int c = 0; c < _n; ++c) {
            const double t = _dt * (acc + 0.5);
            acc += 1.0;
            if (!h.cov[c]) continue;
            const double E = _dt * std::exp(-(h.pre[c] ? t + _period : t) / _tau);
            sEE += E * E; sE1 += E * _dt; s11 += _dt * _dt;
            syE += h.y[c] * E; sy1 += h.y[c] * _dt; ysum += h.y[c];
        }
        if (ysum <= 0) throw std::invalid_argument("a histogram has no counts in its window");
        if (h.flat) {
            h.a = 0.0;
            h.b = sy1 / s11;
        } else {
            const double det = sEE * s11 - sE1 * sE1;
            double a = det != 0 ? (syE * s11 - sy1 * sE1) / det : syE / sEE;
            double b = det != 0 ? (sEE * sy1 - sE1 * syE) / det : 0.0;
            h.a = std::max(a, 1e-9 * ysum);
            h.b = std::max(b, 0.0);
        }
    }

    // continuation: order q is started from the converged order q - 1 (a cold start of
    // kappa_2.. on real data runs away -- kappa_2 to -1.9, chi2/n in the thousands)
    _iterations = 0;
    for (_active = std::min(_p, 1); _active <= _p; ++_active)
    for (int it = 1; it <= _max_iter; ++it) {
        ++_iterations;
        fit();
        double worst = 0.0;
        for (auto& kv : _d) {
            const int ch = kv.first;
            const std::vector<double> S = slow(ch);
            std::vector<double> num(_n, 0.0), den(_n, 0.0), cnt(_n, 0.0);
            const auto& w = _w[ch];
            std::vector<double> t(_n);
            double acc = 0.0;
            for (int c = 0; c < _n; ++c) {
                t[c] = _dt * (acc + 0.5 * w[c]);
                acc += w[c];
            }
            for (const auto& h : _hists) {
                if (h.channel != ch) continue;
                for (int c = 0; c < _n; ++c) {
                    cnt[c] += h.y[c];
                    if (!h.cov[c]) continue;
                    const double tt = h.pre[c] ? t[c] + _period : t[c];
                    num[c] += h.y[c];
                    den[c] += _dt * S[c] * (h.a * std::exp(-tt / _tau) + h.b);
                }
            }
            std::vector<char> cov(_n, 0);
            std::vector<double> d(_n, 1.0), sig(_n, 0.0);
            for (int c = 0; c < _n; ++c)
                if (den[c] > 0) {
                    cov[c] = 1;
                    d[c] = num[c] / den[c];
                }
            // free-zone codes keep their absolute width and stay out of the local mean
            std::vector<char> core(_n, 0);
            for (int c = 0; c < _n; ++c) core[c] = cov[c] && !is_free(c);
            const std::vector<double> m = local_mean(d, core, _window);
            for (int c = 0; c < _n; ++c)
                if (core[c]) d[c] /= (m[c] > 0 ? m[c] : 1.0);
            // missing codes the decays cannot see: none counted where the neighbours expect plenty
            const std::vector<char> all(_n, 1);
            const std::vector<double> cm = local_mean(cnt, all, 8);
            std::vector<char> uncov(_n, 0);
            for (int c = 0; c < _n; ++c) {
                uncov[c] = !cov[c] && !is_free(c);
                if (!cov[c] && cnt[c] == 0 && cm[c] > 20.0) d[c] = 0.0;
            }
            // the codes around a missing one share its time: local mean 1, as for covered codes
            // (left at 1 they shrink the time axis -- tau 0.5 % high with every 16th code missing)
            const std::vector<double> um = local_mean(d, uncov, _window);
            for (int c = 0; c < _n; ++c)
                if (uncov[c] && um[c] > 0) d[c] /= um[c];
            const auto& old = kv.second;
            for (int c = 0; c < _n; ++c) {
                if (!cov[c]) continue;
                sig[c] = num[c] > 0 ? d[c] / std::sqrt(num[c]) : 0.0;
                if (sig[c] > 0) worst = std::max(worst, std::fabs(d[c] - old[c]) / sig[c]);
            }
            kv.second = d;
            _sigma[ch] = sig;
            _covered[ch] = cov;
        }
        update_widths();
        if (worst < _tol && it > 1) break;
    }
    fill_gaps();
    update_widths();
}

std::vector<int> ReferenceDecayLinearization::get_channels() const {
    std::set<int> s;
    for (const auto& h : _hists) s.insert(h.channel);
    return std::vector<int>(s.begin(), s.end());
}

std::vector<double> ReferenceDecayLinearization::get_widths(int channel) const {
    check_channel(channel);
    return _w.at(channel);
}

std::vector<double> ReferenceDecayLinearization::get_width_errors(int channel) const {
    check_channel(channel);
    // sigma of d scaled by the normalised slow part
    const auto& w = _w.at(channel);
    const auto& d = _d.at(channel);
    std::vector<double> out = _sigma.at(channel);
    for (int c = 0; c < _n; ++c) out[c] = d[c] > 0 ? out[c] * w[c] / d[c] : 0.0;
    return out;
}

std::vector<int> ReferenceDecayLinearization::get_covered(int channel) const {
    check_channel(channel);
    const auto& c = _covered.at(channel);
    return std::vector<int>(c.begin(), c.end());
}

std::vector<double> ReferenceDecayLinearization::get_inl(int channel) const {
    check_channel(channel);
    return slow(channel);
}

std::vector<double> ReferenceDecayLinearization::get_inl_coefficients(int channel) const {
    check_channel(channel);
    return _kappa.at(channel);
}

std::vector<double> ReferenceDecayLinearization::get_ntac_fract(int channel, int ntac_required) const {
    check_channel(channel);
    if (ntac_required <= 0) throw std::invalid_argument("ntac_required must be positive");
    const auto& w = _w.at(channel);
    std::vector<double> out(_n);
    double acc = 0.0;
    for (int c = 0; c < _n; ++c) out[c] = (acc += w[c]);
    const double f = acc > 0 ? ntac_required / acc : 0.0;
    for (double& v : out) v *= f;
    return out;
}

std::vector<double> ReferenceDecayLinearization::smoothed_widths(int channel, int window) const {
    check_channel(channel);
    const auto& w = _w.at(channel);
    if (window <= 0) return w;
    std::vector<double> k(2 * window + 1), out(w);
    for (int i = 0; i <= 2 * window; ++i) k[i] = 0.5 - 0.5 * std::cos(2.0 * M_PI * (i + 1) / (2.0 * window + 2.0));
    for (int c = _lo; c < _hi; ++c) {
        double num = 0.0, den = 0.0;
        for (int j = -window; j <= window; ++j) {
            const int q = c + j;
            if (q < _lo || q >= _hi) continue;
            num += k[j + window] * w[q];
            den += k[j + window];
        }
        out[c] = den > 0 ? num / den : w[c];
    }
    // same total as the widths: the smoothed LUT keeps the stretch onto the period exactly
    double s0 = 0.0, s1 = 0.0;
    for (int c = _lo; c < _hi; ++c) { s0 += w[c]; s1 += out[c]; }
    if (s1 > 0) for (int c = _lo; c < _hi; ++c) out[c] *= s0 / s1;
    return out;
}

std::vector<double> ReferenceDecayLinearization::get_time_lut(int channel, int ntac_required, int smooth_window) const {
    check_channel(channel);
    if (ntac_required <= 0) throw std::invalid_argument("ntac_required must be positive");
    if (!(_period > 0)) throw std::invalid_argument("a time axis needs the laser period");
    const std::vector<double> w = smoothed_widths(channel, smooth_window);
    const double scale = _dt / (_period / ntac_required);  // widths are in code units, mean 1
    std::vector<double> out(_n, 0.0);
    double acc = 0.0;
    for (int c = _lo; c < _n; ++c) out[c] = (acc += (c < _hi ? w[c] : 0.0)) * scale;
    if (out[_hi - 1] > ntac_required * (1.0 + 1e-9))
        throw std::runtime_error("the recorded range is longer than one laser period: the code width is too large");
    return out;
}

std::vector<double> ReferenceDecayLinearization::get_linearization(int channel, int ntac_required, int smooth_window,
                                                                   int lin_window) const {
    const std::vector<double> lut = get_time_lut(channel, ntac_required, smooth_window);
    const std::vector<double> w1 = smoothed_widths(channel, smooth_window);
    const auto& w = _w.at(channel);
    const double scale = _dt / (_period / ntac_required);
    // centre of each raw code on the corrected axis, and the part of its width stage 1 left out
    std::vector<double> xc, rc;
    for (int c = _lo; c < _hi; ++c) {
        if (!(w1[c] > 0)) continue;
        xc.push_back(lut[c] - 0.5 * w1[c] * scale);
        rc.push_back(w[c] / w1[c]);
    }
    std::vector<double> lin(ntac_required, 1.0);
    std::vector<char> in(ntac_required, 0);
    if (xc.size() < 2) return lin;
    size_t j = 0;
    for (int k = 0; k < ntac_required; ++k) {
        const double x = k + 0.5;
        if (x < xc.front() || x > xc.back()) continue;
        while (j + 1 < xc.size() && xc[j + 1] < x) ++j;
        const double f = (x - xc[j]) / std::max(xc[j + 1] - xc[j], 1e-12);
        lin[k] = rc[j] + f * (rc[j + 1] - rc[j]);
        in[k] = 1;
    }
    std::vector<double> out(lin);
    if (lin_window > 0) {
        std::vector<double> kw(2 * lin_window + 1);
        for (int i = 0; i <= 2 * lin_window; ++i) kw[i] = 0.5 - 0.5 * std::cos(2.0 * M_PI * (i + 1) / (2.0 * lin_window + 2.0));
        for (int k = 0; k < ntac_required; ++k) {
            if (!in[k]) continue;
            double num = 0.0, den = 0.0;
            for (int q = -lin_window; q <= lin_window; ++q) {
                const int m = k + q;
                if (m < 0 || m >= ntac_required || !in[m]) continue;
                num += kw[q + lin_window] * lin[m];
                den += kw[q + lin_window];
            }
            out[k] = den > 0 ? num / den : lin[k];
        }
    }
    double mean = 0.0;
    int n = 0;
    for (int k = 0; k < ntac_required; ++k) if (in[k]) { mean += out[k]; ++n; }
    if (n > 0 && mean > 0) for (int k = 0; k < ntac_required; ++k) out[k] = in[k] ? out[k] * n / mean : 1.0;
    return out;
}

std::vector<double> ReferenceDecayLinearization::get_amplitudes() const {
    std::vector<double> out;
    for (const auto& h : _hists) out.push_back(h.a);
    return out;
}

std::vector<double> ReferenceDecayLinearization::get_backgrounds() const {
    std::vector<double> out;
    for (const auto& h : _hists) out.push_back(h.b);
    return out;
}

// ---- registry entries (Registry.h, core): registered when this library loads.
namespace {
const char* const kReferenceDecayEntry = R"JSON({
  "name": "reference_decay_linearization",
  "label": "TAC linearisation from a reference-dye decay",
  "summary": "Time widths of the TAC codes from decays of a reference dye, for data without a flat-light measurement.",
  "description": "Each routing channel gets a slow non-linearity, a smooth polynomial over the TAC range, times a fast width per code with a local mean of one. All decays share the single lifetime of the dye, and the block before the pulse ties the slow part to that lifetime through the laser period. Everything is fitted by Poisson maximum likelihood. Codes under the instrument response are not determined by a decay, so their fast widths come from a local fit or stay at one. The dye must decay with one lifetime.",
  "operation_type": "calibration",
  "method": "compute",
  "params_schema": {
    "type": "object",
    "properties": {
      "inl_order": {
        "type": "integer",
        "title": "Order of the slow part",
        "default": 1,
        "minimum": 0,
        "maximum": 3
      },
      "window": {
        "type": "integer",
        "title": "Averaging window",
        "unit": "codes",
        "default": 128,
        "minimum": 1
      }
    }
  },
  "inputs": {
    "required": [
      "reference_decay_histograms"
    ]
  },
  "outputs": {
    "columns": [
      "code width",
      "lifetime"
    ]
  },
  "row_grain": "micro-time code",
  "references": [
    {
      "type": "article",
      "authors": "Felekyan, S.; Kühnemuth, R.; Kudryavtsev, V.; Sandhagen, C.; Becker, W.; Seidel, C. A. M.",
      "title": "Full correlation from picoseconds to seconds by time-resolved and time-correlated single photon detection",
      "journal": "Review of Scientific Instruments",
      "year": 2005,
      "doi": "10.1063/1.1946088"
    }
  ],
  "api": [
    "ReferenceDecayLinearization"
  ],
  "can_replay": false
})JSON";
bool register_referencedecay_entries() {
    tttrlib::register_algorithm_json("calibration", "reference_decay_linearization", kReferenceDecayEntry);
    return true;
}
const bool kReferenceDecayRegistered = register_referencedecay_entries();
}  // namespace
