// SPDX-License-Identifier: BSD-3-Clause
/*!
 * \file PhotonMLE.h
 * \brief Photon-by-photon micro-time maximum likelihood of a burst's lifetime and
 *        rotational correlation time: the micro-time observation model of `BurstML`.
 *
 * A burst of a few dozen photons is fitted from the photons themselves rather than
 * from a histogram of them: every photon contributes the log-probability of its own
 * micro-time interval (its TAC channel) and polarisation channel under a normalised
 * model. The physical components are VV and VH convolutions of the
 * IRF with a single lifetime and a single rotational correlation time, a background
 * pattern and a scatter fraction. The convolution is looked up in a table built once
 * per detector over a grid of decay rates `k`, so a likelihood evaluation costs a few
 * dozen operations per photon instead of a convolution over every channel.
 *
 * The design, the derivation of the closed forms and the coarsening rule are in
 * `okf/design/photon-mle.md`.
 */
#ifndef TTTRLIB_PHOTONMLE_H
#define TTTRLIB_PHOTONMLE_H

#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "TTTR.h"

namespace tttrlib {

/*! Register the PhotonMLE decay-model adapter and its descriptor. */
void register_photon_mle_model();

/*!
 * \brief Per-burst results of a `PhotonMLE` batch, one column per quantity.
 *
 * Float columns (`column`): `tau`, `rho`, `gamma`, `r0`, `sigma` (the fitted or held
 * parameters, ns and fractions), `r` (the model's steady-state anisotropy
 * `r0 / (1 + tau / rho)`), `r_scatter` (the anisotropy of the photon counts corrected for
 * the fitted background, DecayFit23's `r_scatter`), `r_experimental` (of the raw counts),
 * `log_likelihood` (exact model at the solution), `log_likelihood_table` (the table's at
 * the same parameters), `two_istar` (DecayFit23's 2I* from the photons grouped per bin),
 * `tau_start`. When the duration likelihood is enabled, `duration_nll` is its
 * nonnegative count contribution relative to its own optimum, and
 * `log_likelihood_joint` is photon log likelihood minus that contribution.
 * Both columns are NaN when the duration likelihood is disabled.
 *
 * Integer columns (`index_column`): `n_vv`, `n_vh` (photons scored per polarisation;
 * unlabelled photons of a one-channel detector count as VV), `n_photons`, `iterations`,
 * `converged` (1/0), `reason` (0 fitted; 1 under the photon floor, not fitted, every float
 * NaN; 2 not converged; 3 not finite, or no lifetime: the fit went to one that sends no light
 * into the window, which has its pulse outside, and tau is NaN; 4 tau at or below half a bin; 5 tau longer than the
 * window; 6 gamma at its bound — the codes of the fused pipeline's fits).
 *
 * The buffers do not move after the call that filled them returns, so a view stays valid
 * for the lifetime of this object.
 */
class PhotonMLEResult {
public:
    /// @brief Gives the number of bursts of the fit (in Python also `len(result)`).
    /// @return number of bursts; every column has one value per burst
    long long n_bursts() const { return n_bursts_; }
    /// @brief Gives the names of all columns of the result.
    /// @return the names of the float columns in alphabetical order, then the names
    ///         of the integer columns in alphabetical order; in Python a tuple of str.
    ///         `column_view(name)` gives the values of one column
    std::vector<std::string> column_names() const;
    /// @brief Tells whether the result has a float column of this name.
    /// @param name name of the column, for example "tau"
    /// @return True for a float column; False for an integer column and for an
    ///         unknown name
    bool has_column(const std::string &name) const;
    /// @brief Tells whether the result has an integer column of this name.
    /// @param name name of the column, for example "n_photons"
    /// @return True for an integer column; False for a float column and for an
    ///         unknown name
    bool has_index_column(const std::string &name) const;
    /*! Zero-copy view of a float column (`std::invalid_argument` if unknown). */
    void column(const std::string &name, double **view, int *n);
    /*! Zero-copy view of an integer column (`std::invalid_argument` if unknown). */
    void index_column(const std::string &name, long long **view, int *n);
    /*! Wall seconds of the batch, threads used, and table use, as JSON. */
    std::string stats_json() const { return stats_json_; }

#ifndef SWIG
    std::map<std::string, std::vector<double>> f64;
    std::map<std::string, std::vector<long long>> i64;
    long long n_bursts_ = 0;
    std::string stats_json_ = "{}";
    void resize(long long n);
#endif
};

/*!
 * \brief Photon-by-photon micro-time maximum-likelihood fit of bursts (lifetime,
 *        rotation, background fraction, scatter), one detector per object.
 *
 * **Model.** For a photon in polarisation `p` with micro-time interval `[a, b)` inside
 * the window of `p`,
 *
 *     P = (1 - gamma - sigma) F_p(a, b) / Z_F + gamma B_p(a, b) / Z_B + sigma S_p(a, b) / Z_S
 *     F_VV = IRF_VV (x) [exp(-k1 t) + r0 (2 - 3 l1) exp(-k2 t)]
 *     F_VH = IRF_VH (x) [exp(-k1 t) - r0 (1 - 3 l2) exp(-k2 t)] / G
 *     k1 = 1 / tau,  k2 = 1 / tau + 1 / rho
 *
 * — DecayFit23's convention. `(x)` is the exact convolution of the IRF taken as piecewise
 * constant per bin with the periodically summed exponential (period `T`). `F(a, b)` is a
 * mass over the interval and `Z_F` the mass over both windows, so the model is normalised
 * over the fit window. `B` is the background pattern and `S` the IRF as the scatter
 * shape, both piecewise constant per bin. A one-channel detector (`mirror`) has
 * unlabelled photons, scored by the sum of both polarisations.
 *
 * **Table.** Once per detector, for each polarisation, on a grid uniform in `log k`
 * (spacing `du`): the window CDF and the density at every table edge and their
 * `d/dlog k`. A likelihood evaluation interpolates in `log k` (cubic Hermite, which
 * also gives the gradient and Hessian) and in time (cubic Hermite of the CDF from its
 * values and slopes), so a photon's own micro-time is scored. The time step of the table
 * is `m` IRF bins, `m = max(1, floor(FWHM_IRF / (coarsen_n * dt)))` unless `coarsen` sets
 * it: nothing is coarsened when the bins are already coarse relative to the IRF.
 *
 * **Fit.** Start values from the photons (mean arrival time through the table's window
 * first moment; the corrected anisotropy; background rate x duration when known), then
 * a bounded Levenberg–Marquardt-damped Newton on `(log tau, log rho, gamma, r0, sigma)` with
 * the analytic gradient and Hessian, then Newton steps with the exact model's gradient
 * toward a stationary point. The reported likelihood is the exact model's.
 *
 * `convolution_mode: "continuous"` (the default) uses the piecewise-constant
 * IRF and fit-window normalization described above. `convolution_mode: "fit23"`
 * uses fit23's native-bin discrete convolution and full fitted-range
 * fluorescence normalization, and retains the supplied background bin values
 * without renormalizing them. For valid physical parameters and sigma=0 its
 * per-photon emissions equal fit23's forward-model bin values. Windows select
 * photons without renormalizing that full-range model. Raw TAC sub-bins share
 * their native IRF-bin mass uniformly; table coarsening is disabled in this mode.
 * If the supplied background does not sum to one, the fit23-compatible mixture
 * does not sum to one either. Normalize it before using it as a conditional
 * emission distribution in a rate-based kinetic model.
 *
 * Both modes retain the per-photon API for coupling to BurstML. Neither turns
 * fit23's grouped P+2S objective into independent photon log probabilities, and
 * this Newton optimizer need not reproduce fit23's optimization trajectory.
 *
 * **Configuration** (JSON, one detector; the keys of a fused-pipeline fit entry are
 * accepted as they are):
 *
 * - `dt` (ns per IRF bin), `period` (ns), `binning` (raw TAC channels per IRF bin, 1),
 *   `n` (bins per polarisation of the photon histogram; default the IRF's half length).
 * - `irf` (`2 * nf` values, VV then VH), `background` (same, optional).
 * - `polarization_resolved: false` selects a scalar decay observation: no
 *   anisotropy component, no G/leakage correction, every event counted once.
 *   With explicit `n`, scalar `n`-bin IRF/background arrays are also accepted;
 *   paired arrays are summed. Scalar results report NaN for anisotropy and rho.
 * - `g`, `l1`, `l2`, or `setup` (fit23's setup vector, `setup_vector("photonmle", ...)`;
 *   an entry of the configuration with the same name goes first).
 * - Windows in bins: `sb`, `eb` (VV), `vh_sb`, `vh_eb` (VH), `fit_start`, `fit_stop`;
 *   `shift` (VH bins, applied to the photons as the pipeline rolls the VH half);
 *   `mirror`; `channels` (routing channels, even positions VV, odd VH, for `fit_tttr`).
 * - `x0`: `[tau, gamma, r0, rho]` (fit23 order), optional fifth `sigma`;
 *   `link`: fit23's `-1` = held, per slot; `rho_mode`: `"fit"` (default), `"perrin"`
 *   (fit23's derived rho), `"fixed"`; `free_r0`, `free_sigma` (false).
 * - Bounds: `tau_min` (1e-3), `tau_max` (the period), `rho_min` (0.01), `rho_max` (1e3),
 *   `gamma_max` (0.999), `sigma_max` (0.5), `r0_min` (-0.2), `r0_max` (0.6).
 * - Table: `du` (0.1), `coarsen` (0 = from the IRF), `coarsen_n` (8).
 * - `convolution_mode`: `"continuous"` or `"fit23"`; the latter preserves
 *   the discrete native-bin forward model and the supplied background pattern.
 * - `min_photons` (0), `max_iter` (50), `exact_final` (true), `n_threads` (0 = OpenMP's),
 *   `background_rate_khz` (counts per ms in the detector's fitted windows),
 *   `background_duration_likelihood` (false): include the Poisson rate
 *   likelihood of the N-1 intervals between the first and last selected
 *   photons. This requires a measured background rate and positive duration;
 *   it assumes a stationary Poisson rate and does not correct for burst-search
 *   selection or background-rate uncertainty. A zero rate holds gamma at zero.
 *   Signal and background probabilities are normalized over the selected
 *   detector windows, and gamma is the fraction in those windows. This differs
 *   from fit23's full-range normalization if the windows omit model mass.
 *   `macro_time_resolution` (s, for durations in `fit_tttr`), `two_istar_channels`
 *   (2I*'s divisor; default `fit_stop`), `reject_lo`, `reject_hi` (window for reason 5).
 * - `background_count_prior` (false): soft BIFL of the photon fit, with the expected count per burst. The gamma*N
 *   background photons of a burst are Poisson with mean `background_rate_khz` x burst
 *   duration: the fit adds `mu - gamma N ln mu + lnGamma(gamma N + 1)` to the negative log
 *   likelihood. Without it gamma is free and trades off against tau when the background
 *   pattern resembles the fluorescence (a pattern taken from out-of-burst photons of a
 *   sample with free dye), which inflates gamma and with it `r_scatter`. Needs a duration
 *   per burst (`fit_photons`' `durations`, `fit_csr`'s, or the TTTR in `fit_tttr`); a burst
 *   without one gets reason 3. Columns `expected_background` (mu) and `background_count_nll`
 *   (the term relative to gamma N = mu; about half a photon below mu it dips under zero). Not combined with the duration likelihood, and not
 *   with fit23 mode, whose own `soft_bifl` scores fit23's term.
 *
 * Throws `std::invalid_argument` for an inconsistent configuration (an IRF of odd length
 * or no counts, a window outside the IRF, a TAC range longer than the period).
 */
class PhotonMLE {
public:
    explicit PhotonMLE(const std::string &config);
    ~PhotonMLE();

    /*!
     * \brief Fit bursts given as concatenated photons.
     *
     * \param micro raw micro-times (TAC channels; `binning` of them make one IRF bin).
     * \param pol per photon: 0 VV, 1 VH, 2 unlabelled (both polarisations).
     * \param offsets `n_bursts + 1` boundaries into the photon arrays.
     * \param durations burst durations in ms (for the gamma start), or empty.
     *        With `background_duration_likelihood`, provide one positive
     *        first-to-last selected-photon duration per burst.
     */
    std::shared_ptr<PhotonMLEResult> fit_photons(int *micro, int n_micro,
                                                 signed char *pol, int n_pol,
                                                 long long *offsets, int n_offsets,
                                                 double *durations = nullptr, int n_durations = 0);

    /*!
     * \brief Fit bursts read from a TTTR in place: burst `b` is photons
     *        `[first[b], last[b]]` (inclusive), classified by `channels`. No copy.
     */
    std::shared_ptr<PhotonMLEResult> fit_tttr(std::shared_ptr<TTTR> tttr,
                                              long long *first, int n_first,
                                              long long *last, int n_last);

    /*!
     * \brief Fit bursts from CSR decay rows (the fused pipeline's): row `b` holds
     *        `(column, count)` pairs, `column = role * n_columns_per_role + bin`. Each
     *        bin is one interval of the IRF grid, scored with its count as the weight.
     *        `durations` (ms, one per row) are the burst durations `background_count_prior` needs.
     */
    std::shared_ptr<PhotonMLEResult> fit_csr(long long *indptr, int n_indptr,
                                             int *bins, int n_bins,
                                             int *counts, int n_counts,
                                             int n_columns_per_role = 0,
                                             double *durations = nullptr, int n_durations = 0);

    /*!
     * \brief Log-likelihood of one burst at `params = [tau, gamma, r0, rho, sigma]`.
     *
     * Same photon convention as `fit_photons`. `exact` scores the closed-form model,
     * otherwise the table. Photons outside the windows are not scored.
     */
    /*! Fit23's configured target at held parameters, scored from the supplied photons. */
    double fit23_objective(const std::vector<double> &params, int *micro, int n_micro,
                          signed char *pol, int n_pol) const;

    /// @brief Gives the log likelihood of the photons of one burst for given model parameters.
    ///
    /// It is the sum of `photon_log_prob` over the photons inside the fit windows;
    /// photons outside the windows and photons with a detector code other than 0, 1
    /// or 2 are left out. Nothing is fitted.
    /// @param params [tau, gamma, r0, rho] and, optional, sigma as fifth value
    ///        (default 0): lifetime (nanoseconds), fraction of background, fundamental
    ///        anisotropy, rotational correlation time (nanoseconds), fraction of
    ///        scattered light. Fewer than 4 values raise an error
    /// @param micro micro time of every photon (raw TAC channels; `binning` of them
    ///        make one IRF bin); in Python one numpy array of int32
    /// @param n_micro number of photons; not given in Python
    /// @param pol detector of every photon: 0 VV, 1 VH, 2 not known (scored with the
    ///        sum of VV and VH); in Python one numpy array of int8 as long as `micro`,
    ///        another length raises an error
    /// @param n_pol length of `pol`; not given in Python
    /// @param exact True (default): the model is computed in closed form; False: it
    ///        is read from the table of the detector, which is faster and approximate
    /// @return the log likelihood (natural logarithm); 0 when no photon is inside the windows
    double log_likelihood(const std::vector<double> &params, int *micro, int n_micro,
                          signed char *pol, int n_pol, bool exact = true) const;

    /*!
     * \brief Per-photon log-probability at `params` (`-inf`-free: a photon outside the
     *        windows gets NaN). For combining with a macro-time model (`BurstML`).
     */
    std::vector<double> photon_log_prob(const std::vector<double> &params, int *micro,
                                        int n_micro, signed char *pol, int n_pol,
                                        bool exact = true) const;

    /*! IRF bins per table cell (the coarsening `m`). */
    int table_step() const;
    /*! Nodes of the `log k` grid. */
    int table_nodes() const;
    /*! Spacing of the `log k` grid. */
    double table_du() const;
    /*! Bytes of the table. */
    long long table_bytes() const;
    /*! The IRF's full width at half maximum, ns. */
    double irf_fwhm() const;
    /*! Seconds the table took to build. */
    double table_seconds() const;
    /*! The resolved configuration and table geometry, as JSON. */
    std::string info_json() const;

#ifndef SWIG
    struct Impl;
#endif

private:
    std::shared_ptr<Impl> impl_;
};

}  // namespace tttrlib

#endif  // TTTRLIB_PHOTONMLE_H
