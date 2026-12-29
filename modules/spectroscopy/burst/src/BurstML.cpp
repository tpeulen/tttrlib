// SPDX-License-Identifier: BSD-3-Clause
#include "BurstML.h"
#include "Registry.h"

#include "NelderMead.h"
#include "SymmetricEigen.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace tttrlib {

// ===========================================================================
// Public API
// ===========================================================================

void BurstML::set_burst_data(
    const std::vector<double>& times,
    const std::vector<int32_t>& colours,
    const std::vector<int64_t>& offsets
) {
    times_   = times;
    colours_ = colours;
    offsets_ = offsets;
    clear_microtime_emissions();
}

void BurstML::set_microtime_emissions(const std::vector<double>& signal,
                                     const std::vector<double>& background) {
    if (n_states_ < 1 || signal.size() != times_.size() * static_cast<size_t>(n_states_) ||
        background.size() != times_.size() || times_.empty())
        throw std::invalid_argument("BurstML: micro-time emissions must match photons and states");
    for (const auto *values : {&signal, &background})
        for (double value : *values)
            if (!std::isfinite(value) || value < 0)
                throw std::invalid_argument("BurstML: micro-time emissions must be finite and nonnegative");
    microtime_signal_ = signal;
    microtime_background_ = background;
    microtime_states_ = n_states_;
}

void BurstML::clear_microtime_emissions() {
    microtime_signal_.clear();
    microtime_background_.clear();
    microtime_states_ = 0;
}

int BurstML::n_bursts() const {
    return offsets_.size() > 1 ? static_cast<int>(offsets_.size()) - 1 : 0;
}

int BurstML::n_photons() const {
    return static_cast<int>(times_.size());
}

double BurstML::neg_log_likelihood(const std::vector<double>& params) const {
    double ll = compute_log_likelihood(params);
    return -ll;
}

BurstML::FitResult BurstML::fit(
    const std::vector<double>& init_params,
    const std::vector<double>& lower_bounds,
    const std::vector<double>& upper_bounds,
    int n_states,
    int n_colours,
    int jmax,
    double qmax,
    double t_th,
    double n_th
) {
    n_states_  = n_states;
    n_colours_ = n_colours;
    jmax_      = jmax;
    qmax_      = qmax;
    t_th_      = t_th;
    n_th_      = n_th;

    // initial simplex step sizes: 10% of range, or 0.1 if degenerate
    int np = static_cast<int>(init_params.size());
    std::vector<double> init_step(np);
    for (int i = 0; i < np; ++i) {
        double range = upper_bounds[i] - lower_bounds[i];
        init_step[i] = std::max(range * 0.1, 0.01);
    }

    auto objective = [this](const std::vector<double>& p) -> double {
        return this->neg_log_likelihood(p);
    };

    auto result = nelder_mead(
        objective, init_params, lower_bounds, upper_bounds, init_step,
        2000, 1e-3, 1e-6
    );

    FitResult fr;
    fr.params = result.x;
    fr.log_likelihood = -result.fval;
    fr.iterations = result.iterations;
    fr.status = result.status;

    // BIC
    int total_ph = n_photons();
    if (total_ph > 0) {
        fr.bic = -2.0 * fr.log_likelihood + static_cast<double>(np) * std::log(static_cast<double>(total_ph));
    } else {
        fr.bic = std::numeric_limits<double>::quiet_NaN();
    }

    return fr;
}

// ===========================================================================
// Likelihood of the bursts
//
// Gopich, Kim, Chung, J. Chem. Phys. 159 (2023). Diffusion and exchange both
// obey detailed balance with the equilibrium weights u = p_i c_j^2. Hence
// U^(-1/2) L U^(1/2), with U = diag(u), is symmetric. All work is done with
// this symmetric form: its eigenvectors are orthonormal, the arithmetic is
// real, and an unpopulated state (u = 0) needs no special case.
// ===========================================================================

namespace {

constexpr double kMinusInfinity = -std::numeric_limits<double>::infinity();

/// Parameters by name, in the order of the parameter vector.
struct BurstParameters {
    const double *brightness, *diffusion_time, *rate, *fraction, *efficiency, *background;

    BurstParameters(const double* first, int states, int colours)
        : brightness(first),
          diffusion_time(brightness + states),
          rate(diffusion_time + states),
          fraction(rate + states - 1),
          efficiency(fraction + states - 1),
          background(efficiency + static_cast<size_t>(states) * (colours - 1)) {}

    static size_t count(int states, int colours) {
        return static_cast<size_t>(4 * states - 2) +
               static_cast<size_t>(states) * (colours - 1) + colours;
    }
};

/// One parameter set, ready to score bursts. Sites are (state, cell) pairs,
/// the state is the slow index. "Modes" are the eigenvectors of L.
class BurstScorer {
public:
    BurstScorer(const BurstParameters& par, int states, int colours, int cells, double qmax)
        : colours_(colours), size_(states * cells), cells_(cells),
          background_(par.background, par.background + colours) {
        valid_ = usable(par, states) && fill_weights(par, states, qmax) &&
                 decompose(par, states, qmax);
    }

    bool valid() const { return valid_; }

    /// Prepares the common first factor P u, the normalisation of a burst with
    /// at least `least` photons that ends by a gap `gap`, and the colour matrices.
    bool set_selection(double gap, double least, bool colour_matrices) {
        const size_t n = size_;
        gap_decay_.resize(n);
        for (size_t k = 0; k < n; ++k) gap_decay_[k] = std::exp(modes_[k] * gap);
        start_ = to_modes(root_weight_);
        for (size_t k = 0; k < n; ++k) start_[k] *= gap_decay_[k];

        // x = P A^(M-1) (1-A)^(-1) N v with A = N G. With R = N^(1/2) this is
        // P R B^(M-1) (1-B)^(-1) R v, and B = R G R is symmetric.
        std::vector<double> root_rate(n);
        for (size_t s = 0; s < n; ++s) root_rate[s] = std::sqrt(total_[s]);
        std::vector<double> integral(n);
        for (size_t k = 0; k < n; ++k)
            integral[k] = modes_[k] == 0.0 ? gap : std::expm1(modes_[k] * gap) / modes_[k];
        std::vector<double> chain = sandwich(integral, root_rate);
        std::vector<double> gain;
        if (!symmetric_eigen(chain, size_, gain)) return false;
        const double top = *std::max_element(gain.begin(), gain.end());
        if (!(top > 0.0 && top < 1.0)) return false;

        std::vector<double> x = to_sites(start_);
        for (size_t s = 0; s < n; ++s) x[s] *= root_rate[s];
        std::vector<double> y(n, 0.0);
        for (size_t k = 0; k < n; ++k) {
            if (gain[k] <= 0.0 && least != 1.0) continue;   // rounding of a zero
            const double* row = &chain[k * n];
            double overlap = 0.0;
            for (size_t s = 0; s < n; ++s) overlap += row[s] * x[s];
            // the largest gain is taken out, so that a large M cannot underflow
            overlap *= std::pow(gain[k] / top, least - 1.0) / (1.0 - gain[k]);
            for (size_t s = 0; s < n; ++s) y[s] += overlap * row[s];
        }
        for (size_t s = 0; s < n; ++s) y[s] *= root_rate[s];
        const double norm = final_sum(to_modes(y));
        if (!(norm > 0.0 && std::isfinite(norm))) return false;
        log_norm_ = std::log(norm) + (least - 1.0) * std::log(top);

        if (colour_matrices) {
            photon_matrix_.resize(colours_);
            for (int c = 0; c < colours_; ++c) photon_matrix_[c] = rate_in_modes(c);
        }
        return true;
    }

    /// Log-likelihood of the photons [0, count). `signal` (count x states) and
    /// `background` are the micro-time emissions, or null.
    double score(const double* times, const int32_t* colour, int64_t count,
                 const double* signal, const double* background, int states) const {
        const size_t n = size_;
        std::vector<double> z(start_), next(n);
        double log_scale = 0.0;
        for (int64_t m = 0; m < count; ++m) {
            if (m > 0) {
                const double wait = times[m] - times[m - 1];
                for (size_t k = 0; k < n; ++k) z[k] *= std::exp((modes_[k] - slowest_) * wait);
                log_scale += slowest_ * wait;
            }
            if (signal) {
                next = to_sites(z);
                const std::vector<double>& rate = signal_[colour[m]];
                const double dark = background_[colour[m]] * background[m];
                for (int i = 0; i < states; ++i) {
                    const double mark = signal[m * states + i];
                    for (int j = 0; j < cells_; ++j) {
                        const size_t s = static_cast<size_t>(i) * cells_ + j;
                        next[s] *= rate[s] * mark + dark;
                    }
                }
                z = to_modes(next);
            } else {
                const double* matrix = photon_matrix_[colour[m]].data();
                std::fill(next.begin(), next.end(), 0.0);
                for (size_t k = 0; k < n; ++k) {
                    const double factor = z[k];
                    const double* row = matrix + k * n;
                    for (size_t l = 0; l < n; ++l) next[l] += factor * row[l];
                }
                z.swap(next);
            }
            double largest = 0.0;
            for (double value : z) largest = std::max(largest, std::abs(value));
            if (largest == 0.0) break;
            for (double& value : z) value /= largest;
            log_scale += std::log(largest);
        }
        const double sum = final_sum(z);
        if (sum == 0.0) return signal ? kMinusInfinity : -700.0 - log_norm_;
        return std::log(sum) + log_scale - log_norm_;
    }

private:
    /// Brightness and diffusion time must be positive.
    static bool usable(const BurstParameters& par, int states) {
        for (int i = 0; i < states; ++i)
            if (!(par.brightness[i] > 0.0 && par.diffusion_time[i] > 0.0)) return false;
        return true;
    }

    /// Photon rates and equilibrium weights of all sites.
    bool fill_weights(const BurstParameters& par, int states, double qmax) {
        const double width = qmax / cells_;
        double dark = 0.0;
        for (double b : background_) dark += b;
        signal_.assign(colours_, std::vector<double>(size_));
        total_.resize(size_);
        root_weight_.resize(size_);
        population_.resize(states);

        double rest = 1.0;
        for (int i = 0; i < states; ++i) {
            const double taken = i + 1 < states ? par.fraction[i] : 1.0;
            population_[i] = rest * taken;
            rest *= 1.0 - taken;
            if (!(population_[i] >= 0.0)) return false;
        }
        for (int i = 0; i < states; ++i) {
            for (int j = 0; j < cells_; ++j) {
                const size_t s = static_cast<size_t>(i) * cells_ + j;
                const double centre = (j + 0.5) * width;
                const double bright = par.brightness[i] * std::exp(-2.0 * centre * centre);
                double last = 1.0;
                for (int c = 0; c + 1 < colours_; ++c) {
                    const double share = par.efficiency[static_cast<size_t>(c) * states + i];
                    signal_[c][s] = share * bright;
                    last -= share;
                }
                signal_[colours_ - 1][s] = last * bright;
                total_[s] = bright + dark;
                root_weight_[s] = std::sqrt(population_[i]) * centre;
                if (!(total_[s] >= 0.0)) return false;
            }
        }
        return true;
    }

    /// Symmetric form of L and its modes.
    bool decompose(const BurstParameters& par, int states, double qmax) {
        const size_t n = size_;
        const double width = qmax / cells_;
        vectors_.assign(n * n, 0.0);
        const auto add = [&](size_t a, size_t b, double value) { vectors_[a * n + b] += value; };

        for (size_t s = 0; s < n; ++s) add(s, s, -total_[s]);
        for (int i = 0; i < states; ++i) {
            for (int j = 0; j + 1 < cells_; ++j) {   // the wall between cells j and j+1
                const size_t in = static_cast<size_t>(i) * cells_ + j, out = in + 1;
                const double flux = (j + 1) * (j + 1) / (par.diffusion_time[i] * width * width);
                const double inner = j + 0.5, outer = j + 1.5;
                add(in, in, -flux / (inner * inner));
                add(out, out, -flux / (outer * outer));
                add(in, out, flux / (inner * outer));
                add(out, in, flux / (inner * outer));
            }
        }
        for (int i = 0; i + 1 < states; ++i) {
            const double here = population_[i], there = population_[i + 1];
            const double both = here + there;
            if (both == 0.0) continue;   // nobody in either state
            const double rate = par.rate[i] / both;
            for (int j = 0; j < cells_; ++j) {
                const size_t a = static_cast<size_t>(i) * cells_ + j, b = a + cells_;
                add(a, a, -rate * there);
                add(b, b, -rate * here);
                add(a, b, rate * std::sqrt(here * there));
                add(b, a, rate * std::sqrt(here * there));
            }
        }
        if (!symmetric_eigen(vectors_, size_, modes_)) return false;
        slowest_ = *std::max_element(modes_.begin(), modes_.end());
        return true;
    }

    std::vector<double> to_modes(const std::vector<double>& site) const {
        const size_t n = size_;
        std::vector<double> out(n);
        for (size_t k = 0; k < n; ++k) {
            const double* row = &vectors_[k * n];
            double sum = 0.0;
            for (size_t s = 0; s < n; ++s) sum += row[s] * site[s];
            out[k] = sum;
        }
        return out;
    }

    std::vector<double> to_sites(const std::vector<double>& mode) const {
        const size_t n = size_;
        std::vector<double> out(n, 0.0);
        for (size_t k = 0; k < n; ++k) {
            const double factor = mode[k];
            const double* row = &vectors_[k * n];
            for (size_t s = 0; s < n; ++s) out[s] += factor * row[s];
        }
        return out;
    }

    /// Waits for the closing gap and adds up all sites.
    double final_sum(std::vector<double> mode) const {
        for (size_t k = 0; k < mode.size(); ++k) mode[k] *= gap_decay_[k];
        const std::vector<double> site = to_sites(mode);
        double sum = 0.0;
        for (size_t s = 0; s < site.size(); ++s) sum += std::abs(site[s] * root_weight_[s]);
        return sum;
    }

    /// diag(d) V^T diag(f) V diag(d), site by site.
    std::vector<double> sandwich(const std::vector<double>& f, const std::vector<double>& d) const {
        const size_t n = size_;
        std::vector<double> out(n * n, 0.0);
#pragma omp parallel for schedule(static) if (size_ >= 64)
        for (int a = 0; a < size_; ++a) {
            double* row = &out[a * n];
            for (size_t k = 0; k < n; ++k) {
                const double* v = &vectors_[k * n];
                const double factor = d[a] * v[a] * f[k];
                for (size_t b = 0; b < n; ++b) row[b] += factor * v[b] * d[b];
            }
        }
        return out;
    }

    /// V diag(N_c) V^T: the detection of a photon of colour c, mode by mode.
    std::vector<double> rate_in_modes(int c) const {
        const size_t n = size_;
        std::vector<double> out(n * n);
#pragma omp parallel for schedule(static) if (size_ >= 64)
        for (int k = 0; k < size_; ++k) {
            const double* left = &vectors_[k * n];
            for (size_t l = 0; l < n; ++l) {
                const double* right = &vectors_[l * n];
                double sum = 0.0;
                for (size_t s = 0; s < n; ++s)
                    sum += left[s] * (signal_[c][s] + background_[c]) * right[s];
                out[k * n + l] = sum;
            }
        }
        return out;
    }

    int colours_, size_, cells_;
    bool valid_ = false;
    std::vector<double> background_;            // per colour
    std::vector<std::vector<double>> signal_;   // per colour and site, without background
    std::vector<double> total_;                 // all photons, per site
    std::vector<double> population_;            // per state
    std::vector<double> root_weight_;           // sqrt(u), up to a common factor
    std::vector<double> modes_, vectors_;       // row k of vectors_ is mode k
    double slowest_ = 0.0;                      // the largest eigenvalue
    std::vector<double> gap_decay_, start_;
    std::vector<std::vector<double>> photon_matrix_;
    double log_norm_ = 0.0;
};

} // namespace

double BurstML::compute_log_likelihood(const std::vector<double>& params) const {
    const bool marks = !microtime_signal_.empty();
    if (marks && microtime_states_ != n_states_)
        throw std::invalid_argument("BurstML: micro-time emissions were set for another number of states");
    if (n_states_ < 1 || n_colours_ < 1 || jmax_ < 1)
        throw std::invalid_argument("BurstML: at least one state, colour and radial bin are needed");
    if (params.size() < BurstParameters::count(n_states_, n_colours_))
        throw std::invalid_argument("BurstML: too few parameters for the number of states and colours");
    if (colours_.size() != times_.size())
        throw std::invalid_argument("BurstML: one colour per photon time is needed");
    for (int32_t c : colours_)
        if (c < 0 || c >= n_colours_)
            throw std::invalid_argument("BurstML: a photon colour is outside the number of colours");
    for (size_t b = 0; b < offsets_.size(); ++b)
        if (offsets_[b] < 0 || offsets_[b] > static_cast<int64_t>(times_.size()))
            throw std::invalid_argument("BurstML: a burst boundary is outside the photons");

    BurstScorer scorer(BurstParameters(params.data(), n_states_, n_colours_),
                       n_states_, n_colours_, jmax_, qmax_);
    if (!scorer.valid() || !scorer.set_selection(t_th_, n_th_, !marks)) return kMinusInfinity;

    const int bursts = n_bursts();
    std::vector<double> part(static_cast<size_t>(bursts), 0.0);
#pragma omp parallel for schedule(dynamic)
    for (int b = 0; b < bursts; ++b) {
        const int64_t first = offsets_[b], count = offsets_[b + 1] - first;
        if (count < 2) continue;
        part[b] = scorer.score(&times_[first], &colours_[first], count,
                               marks ? &microtime_signal_[first * n_states_] : nullptr,
                               marks ? &microtime_background_[first] : nullptr, n_states_);
    }
    // added in the order of the bursts: the same result with any number of threads
    double sum = 0.0;
    for (double value : part) sum += value;
    return std::isnan(sum) ? kMinusInfinity : sum;
}

} // namespace tttrlib

// ---- registry entries (Registry.h, core): declared next to the code, registered
// when this library loads; a static consumer links the archive whole.
namespace {
const char* const kBurstMlEntry = R"JSON({
  "name": "burst_ml",
  "label": "Burst maximum likelihood (FRET states + rates)",
  "summary": "Fits a discrete-state FRET model with interconversion rates to the photon colour sequences of many bursts at once by maximum likelihood.",
  "description": "The photon-by-photon likelihood of Gopich & Szabo for a set of bursts: each burst's donor/acceptor colour string is scored against a hidden-state model whose states carry FRET efficiencies (per colour) and whose transitions are the interconversion rates. Bursts are combined into one likelihood, so slow exchange between states that no single burst resolves is still identifiable. Use it when the E histogram is broadened by dynamics rather than by heterogeneity; it assumes the states are exchanging on the burst timescale and that photon colours are independent given the state. The method is that of Gopich, Kim and Chung (2023).",
  "operation_type": "model_fitting",
  "params_schema": {
    "type": "object",
    "properties": {
      "n_states": {
        "type": "integer",
        "title": "States",
        "minimum": 1,
        "default": 2
      },
      "n_colours": {
        "type": "integer",
        "title": "Colours",
        "minimum": 2,
        "default": 2
      },
      "qmax": {
        "type": "integer",
        "title": "Max photons per burst",
        "default": 0
      },
      "jmax": {
        "type": "integer",
        "title": "Max bursts",
        "default": 0
      },
      "t_th": {
        "type": "number",
        "title": "Rate threshold"
      },
      "n_th": {
        "type": "integer",
        "title": "Photon threshold"
      }
    }
  },
  "inputs": {
    "required": [
      "burst_photon_colours",
      "burst_photon_times"
    ],
    "description": "Per burst the colour (detector) sequence and arrival times."
  },
  "outputs": {
    "columns": [
      "E per state",
      "k per transition",
      "neg_log_likelihood"
    ]
  },
  "row_grain": "burst",
  "references": [
    {
      "type": "journal",
      "authors": "Gopich, I. V., Kim, J.-Y., Chung, H. S.",
      "title": "Analysis of photon trajectories from diffusing single molecules",
      "journal": "J Chem Phys",
      "year": 2023,
      "volume": "159"
    },
    {
      "type": "journal",
      "authors": "Gopich, I. V., Szabo, A.",
      "title": "Decoding the pattern of photon colors in single-molecule FRET",
      "journal": "J Phys Chem B",
      "year": 2009,
      "volume": "113",
      "pages": "10965-10973"
    },
    {
      "type": "journal",
      "authors": "Gopich, I. V., Szabo, A.",
      "title": "Theory of photon statistics in single-molecule Förster resonance energy transfer",
      "journal": "J Chem Phys",
      "year": 2005,
      "volume": "122",
      "pages": "014707"
    }
  ],
  "api": [
    "BurstML",
    "BurstMLFitResult"
  ],
  "can_replay": true
})JSON";
bool register_burstml_entries() {
    tttrlib::register_algorithm_json("burst", "burst_ml", kBurstMlEntry);
    return true;
}
const bool kBurstMLRegistered = register_burstml_entries();
}  // namespace
