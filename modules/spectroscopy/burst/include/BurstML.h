// SPDX-License-Identifier: BSD-3-Clause
/*!
 * \file BurstML.h
 * \brief Maximum-likelihood analysis of multi-state FRET bursts with diffusion.
 *
 * Ports the FRET_burstML algorithm (burstML, Gopich, Kim & Chung 2023) from MATLAB/MEX (GSL-based)
 * to std-only C++17. The method models burst photon sequences from freely
 * diffusing molecules using a combined diffusion-kinetics-photon observation
 * operator, eigendecomposed once per parameter set.
 *
 * For an n-state, 2-colour model the (5n) fitting parameters are:
 *   1..n         : per-state molecular brightness n0(i)      [cnt/ms]
 *   n+1..2n      : per-state diffusion time tau(i)            [ms]
 *   2n+1..3n-1   : relaxation rates k(i) between adjacent states  [1/ms]
 *   3n..4n-2     : relative fractions f(i), reparameterised populations
 *   4n-1..5n-2   : per-state FRET efficiency E(i)
 *   5n-1..5n     : background rates [acceptor, donor]         [cnt/ms]
 *
 * The spatial coordinate q (radial distance from optical axis, normalised
 * by the beam waist) is discretised into jmax bins; the 3D Gaussian detection
 * profile enters as exp(-2*q^2). Photon arrival times are in ms.
 *
 * The combined evolution operator L = D + K - N (diffusion + kinetics -
 * observation) is eigendecomposed via Francis double-shift QR; the per-photon
 * propagation is then a diagonal scaling in the eigenbasis. The log-likelihood
 * of all bursts is minimised via Nelder-Mead simplex.
 *
 * Reference: I. V. Gopich, J.-Y. Kim, H. S. Chung, "Analysis of photon
 * trajectories from diffusing single molecules", J. Chem. Phys. 159(2) (2023)
 * (burstML); see also Manual_FRET_burstML.pdf.
 */
#ifndef TTTRLIB_BURSTML_H
#define TTTRLIB_BURSTML_H

// Validation: A/B-TESTED 2026-08-17 -- neg_log_likelihood vs the original FRET_burstML MEX (mlhDiffNTRbkg_MT.cpp
//   from junk/FRET_burstML/burstMLProject.zip, compiled natively with GSL via
//   test/cpp/burstml_mex_shim): identical to 1e-12 rel for 2 and 3 states, 2 and 3
//   colours, jmax 12-20. test/python/burstfilter/test_ab_burst_reference.py.
//   Register: okf/testing/algorithm-validation.md

#include <complex>
#include <cstdint>
#include <string>
#include <vector>

namespace tttrlib {

/// Fit result returned by BurstML::fit().
struct BurstMLFitResult {
    std::vector<double> params;     ///< fitted parameters (physical)
    std::vector<double> errors;     ///< parameter uncertainties (from Hessian)
    double log_likelihood;          ///< maximised log-likelihood
    double bic;                     ///< Bayesian Information Criterion
    int iterations;                 ///< optimiser iterations
    int status;                     ///< convergence code (2,3=converged, 0=maxiter)
};

/*!
 * \brief Maximum-likelihood analysis of single-molecule FRET bursts from freely
 *        diffusing molecules (FRET_burstML, Gopich, Kim & Chung 2023).
 *
 * The likelihood of every burst's photon sequence is evaluated under a joint
 * model of (i) diffusion through the 3D-Gaussian focus on a discretised radial
 * coordinate q (jmax bins up to qmax, detection profile exp(-2 q^2)),
 * (ii) first-order conformational kinetics between n_states FRET states, and
 * (iii) Poisson photon counting in n_colours detection channels with per-colour
 * background. The combined operator L = D + K - N is eigendecomposed once per
 * parameter set (Francis QR, QREigen.h), so a photon's propagation is a diagonal
 * scaling in the eigenbasis; the burst likelihood is the product over photons.
 * No binning of the bursts, no fixed transit time.
 *
 * Usage: `set_burst_data(times_ms, colours, offsets)` (times in **ms**, colours
 * 0 = acceptor, 1 = donor [, 2 = third colour], `offsets` the burst
 * boundaries), then either `fit(init, lb, ub, n_states, ...)` (Nelder-Mead on
 * the negative log-likelihood, returns fitted parameters, Hessian errors, BIC)
 * or `neg_log_likelihood(params)` after `set_n_states/set_n_colours/set_jmax/
 * set_qmax/set_t_th/set_n_th` for a manual optimiser or a profile. Parameter
 * layout: see the file header. `t_th` (ms) is the inter-photon time that ends a
 * burst and `n_th` the minimum photon count, both part of the likelihood.
 *
 * Bit-identical (1e-12) to the original GSL-based MEX `mlhDiffNTRbkg_MT.cpp`,
 * 8x faster on the benchmark set (PERF.md). Example:
 * `examples/single_molecule/plot_burstml_two_state.py`.
 */
class BurstML {
public:
    BurstML() = default;
    ~BurstML() = default;

    /// Photon data for a set of bursts. All bursts concatenated.
    /// @param times   Photon arrival times in ms (all bursts concatenated)
    /// @param colours Photon colour/channel indices: 0=acceptor, 1=donor
    /// @param offsets Burst boundaries; burst b spans [offsets[b], offsets[b+1])
    void set_burst_data(
        const std::vector<double>& times,
        const std::vector<int32_t>& colours,
        const std::vector<int64_t>& offsets
    );

    /*!
     * Attach micro-time emission probabilities to the loaded photons.
     *
     * `signal` is photon-major, with one value per conformational state for
     * each photon; `background` has one value per photon. Each value is a
     * probability mass (or density in consistent units) conditional on the
     * photon's detection colour. The caller must normalize each underlying
     * micro-time distribution over its observation domain. Signal and background
     * must be supplied separately: BurstML mixes them using its fitted brightness,
     * spatial profile and background rates. Do not include those rates or a
     * background fraction in these arrays.
     *
     * The marks change photon observations only, leaving evolution and burst
     * selection normalization unchanged. Set the state count and burst data
     * first. Replacing burst data clears the emissions; a different state count
     * requires replacing or clearing them. Throws std::invalid_argument for
     * inconsistent lengths or nonfinite/negative values.
     */
    void set_microtime_emissions(const std::vector<double>& signal,
                                const std::vector<double>& background);

    /*! Restore the original colour-only photon observations. */
    void clear_microtime_emissions();

    using FitResult = BurstMLFitResult;

    /*!
     * \brief Fit burst data to recover parameters.
     *
     * Uses Nelder-Mead simplex on the negative log-likelihood. The parameter
     * vector layout depends on n_states and n_colours (see file header).
     *
     * \param init_params  Initial parameter guess (unbounded physical values)
     * \param lower_bounds Lower bounds for each parameter
     * \param upper_bounds Upper bounds for each parameter
     * \param n_states     Number of conformational states
     * \param n_colours    Number of detection colours (2 or 3)
     * \param jmax         Number of radial spatial bins (default 50)
     * \param qmax         Max normalised radial coordinate (default 4)
     * \param t_th         Burst inter-photon time threshold in ms
     * \param n_th         Minimum photons per burst
     * \return             Fit result
     */
    FitResult fit(
        const std::vector<double>& init_params,
        const std::vector<double>& lower_bounds,
        const std::vector<double>& upper_bounds,
        int n_states,
        int n_colours = 2,
        int jmax = 50,
        double qmax = 4.0,
        double t_th = 0.3,
        double n_th = 30.0
    );

    /*!
     * \brief Evaluate negative log-likelihood for a given parameter set.
     * Exposed for testing and manual optimisation.
     */
    double neg_log_likelihood(const std::vector<double>& params) const;

    /// Number of bursts currently loaded.
    int n_bursts() const;

    /// Total photon count across all bursts.
    int n_photons() const;

    // ---- configuration ----
    /// @brief Sets the number of conformational states of the model for `neg_log_likelihood`.
    ///
    /// `fit` takes the number as an argument and overwrites this setting.
    /// @param n number of states (default 2); the parameter vector has 5 n entries
    ///        for two colours
    void set_n_states(int n) { n_states_ = n; }
    /// @brief Sets the number of detection colours of the model for `neg_log_likelihood`.
    ///
    /// `fit` takes the number as an argument and overwrites this setting.
    /// @param n number of colours, 2 or 3 (default 2)
    void set_n_colours(int n) { n_colours_ = n; }
    /// @brief Sets the number of bins of the radial coordinate q for `neg_log_likelihood`.
    ///
    /// More bins follow the focus more finely and cost more time. `fit` takes the
    /// number as an argument and overwrites this setting.
    /// @param j number of bins of q between 0 and qmax (default 50)
    void set_jmax(int j) { jmax_ = j; }
    /// @brief Sets the largest radial coordinate q of the model for `neg_log_likelihood`.
    ///
    /// q is the distance from the optical axis divided by the beam waist. `fit`
    /// takes the value as an argument and overwrites this setting.
    /// @param q upper end of the q axis (beam waists, default 4.0)
    void set_qmax(double q) { qmax_ = q; }
    /// @brief Sets the time between two photons that ends a burst, for `neg_log_likelihood`.
    ///
    /// It must be the threshold the bursts were cut with: it is part of the
    /// likelihood. `fit` takes the value as an argument and overwrites this setting.
    /// @param t threshold of the time between photons (milliseconds, default 0.3)
    void set_t_th(double t) { t_th_ = t; }
    /// @brief Sets the smallest number of photons of a burst, for `neg_log_likelihood`.
    ///
    /// It must be the threshold the bursts were selected with: it is part of the
    /// likelihood. `fit` takes the value as an argument and overwrites this setting.
    /// @param n smallest photon count of a burst (photons, default 30)
    void set_n_th(double n) { n_th_ = n; }

    /// @brief Gives the number of conformational states of the model.
    /// @return number of states (default 2); after `fit` the number given to it
    int get_n_states() const { return n_states_; }
    /// @brief Gives the number of detection colours of the model.
    /// @return number of colours (default 2); after `fit` the number given to it
    int get_n_colours() const { return n_colours_; }
    /// @brief Gives the number of bins of the radial coordinate q.
    /// @return number of bins (default 50); after `fit` the number given to it
    int get_jmax() const { return jmax_; }
    /// @brief Gives the largest radial coordinate q of the model.
    /// @return upper end of the q axis (beam waists, default 4.0); after `fit` the
    ///         value given to it
    double get_qmax() const { return qmax_; }
    /// @brief Gives the time between two photons that ends a burst.
    /// @return threshold (milliseconds, default 0.3); after `fit` the value given to it
    double get_t_th() const { return t_th_; }
    /// @brief Gives the smallest number of photons of a burst.
    /// @return photon count (photons, default 30); after `fit` the value given to it
    double get_n_th() const { return n_th_; }

private:
    // burst data
    std::vector<double> times_;       // photon times in ms
    std::vector<int32_t> colours_;    // 0=A, 1=D for 2-colour
    std::vector<int64_t> offsets_;    // burst boundaries
    std::vector<double> microtime_signal_, microtime_background_;
    int microtime_states_ = 0;

    // config
    int n_states_ = 2;
    int n_colours_ = 2;
    int jmax_ = 50;
    double qmax_ = 4.0;
    double t_th_ = 0.3;   // ms
    double n_th_ = 30.0;

    /*!
     * \brief Core likelihood computation for a parameter vector.
     *
     * Decomposes the combined diffusion-kinetics-observation operator once,
     * then iterates over all bursts accumulating the log-likelihood.
     * The heavy lifting (eigendecomposition, matrix products) is done here;
     * the per-burst photon loop is OpenMP-parallel.
     *
     * \return The total log-likelihood (higher is better), or -inf on error.
     */
    double compute_log_likelihood(const std::vector<double>& params) const;
};

} // namespace tttrlib

#endif // TTTRLIB_BURSTML_H
