// SPDX-License-Identifier: BSD-3-Clause
#ifndef TTTRLIB_REFERENCE_DECAY_LINEARIZATION_H
#define TTTRLIB_REFERENCE_DECAY_LINEARIZATION_H

#include <map>
#include <vector>

/*!
 * \brief TAC code widths from reference-dye decays, for when no flat-light
 * measurement exists.
 *
 * The usual TAC linearisation (Felekyan et al., Rev. Sci. Instrum. 76, 083104,
 * 2005) histograms uncorrelated light: every code then collects photons in
 * proportion to its width. This class obtains the same widths from decays of a
 * reference dye of unknown single lifetime, recorded with the same TAC
 * settings, and optionally from flat histograms (buffer, dark counts).
 *
 * Model. For routing channel \f$ch\f$ the width of code \f$c\f$ (in units of
 * the nominal code width \f$\Delta\f$) is
 * \f[ w_c = S(t_c)\, d_c, \qquad S(t) = \exp\Big(\sum_{j=1}^{p} \kappa_j P_j(x)\Big), \f]
 * with \f$P_j\f$ the Legendre polynomials of the position \f$x\in[-1,1]\f$ in
 * the usable range. \f$S\f$ is the slow (integral) non-linearity, smooth across
 * the codes under the instrument response; \f$d\f$ is the fast differential
 * non-linearity, normalised to a local mean of one over a Hann window. A
 * decay histogram \f$k\f$ is Poisson with mean
 * \f$\Delta\, w_c\, (a_k e^{-t'/\tau} + b_k)\f$, where \f$t_c\f$ is the corrected
 * time of the code centre and \f$t' = t_c\f$ after the pulse or
 * \f$t' = t_c + T\f$ in the pre-pulse block, which holds the tail of the
 * previous pulse. A flat histogram has \f$a_k = 0\f$. One lifetime \f$\tau\f$ is
 * shared by every decay (one dye); \f$S\f$, \f$\tau\f$, \f$a_k\f$ and \f$b_k\f$
 * are fitted jointly by Poisson maximum likelihood (Fisher scoring), then
 * \f$d\f$ is updated from the data, until \f$d\f$ moves by less than a fraction
 * of its Poisson error.
 *
 * What is identifiable. The pre-pulse block, tied to the tail by the laser
 * period, and flat histograms are what fix the slow part: with the tail alone,
 * an exponential-shaped integral non-linearity is degenerate with
 * \f$\tau\f$ and is absorbed by it. The fast part is identified on scales
 * shorter than the curvature of the decay. Codes under the instrument response
 * are not covered by any decay: there \f$d = 1\f$ and only \f$S\f$ is known,
 * unless another reference whose peak sits elsewhere, or a flat histogram,
 * covers them. A covered code without counts has width zero (a missing ADC
 * code), as does an uncovered code with no counts where its neighbours expect
 * more than twenty.
 *
 * The widths are normalised to a mean of one over the usable range
 * [range_start, range_stop): the nominal code width holds for the range as a
 * whole, and normalising over the covered codes only would rescale the time
 * axis whenever \f$S\f$ has a slope. Codes outside the range get width one.
 *
 * Synthetic validation (3e8 photons, tau = 4 ns, IRF sigma 80 ps, 4.069 ps
 * codes, period 13.596 ns): sinusoidal ripple, every 16th code missing and
 * random +-5 % widths are recovered at chi2/n 1.0-1.5 of their Poisson errors
 * with p = 0; an exponential INL with p = 1 and tail + pre-pulse at chi2/n 1.5
 * with tau within 0.7 %; missing codes come out at exactly zero. A given code
 * pattern also projects onto the lifetime: over four random +-5 % patterns the
 * lifetime scattered by -0.026..+0.007 ns (half that at +-2 %), whatever the
 * photon draw, so the lifetime this returns is a by-product, not a calibration.
 */
class ReferenceDecayLinearization {
public:
    /*!
     * \param n_codes number of raw TAC codes of every histogram
     * \param code_width nominal width of one code, in the unit of \p period
     * \param period laser period (same unit)
     */
    ReferenceDecayLinearization(int n_codes, double code_width, double period);

    /*!
     * \brief Add the decay histogram of a reference dye.
     *
     * \param channel routing channel; each channel gets its own widths
     * \param counts photons per raw code (length n_codes)
     * \param tail_start, tail_stop codes after the instrument response, where
     *        only the decay and the background remain
     * \param pre_start, pre_stop codes before the rise (the previous pulse's
     *        tail); -1 when the TAC window has none
     * \return index of the histogram
     */
    int add_decay(int channel, const std::vector<double>& counts, int tail_start, int tail_stop,
                  int pre_start = -1, int pre_stop = -1);

    /*!
     * \brief Add a flat histogram (uncorrelated light: buffer, dark counts,
     * room light) of the same channel and TAC settings over [start, stop).
     */
    int add_flat(int channel, const std::vector<double>& counts, int start, int stop);

    /*! \brief Usable range [start, stop): Legendre coordinate and normalisation. Default: all codes. */
    void set_range(int start, int stop);
    /*!
     * \brief Free widths in the first \p start_codes and the last \p end_codes of the range.
     *
     * The ends of a TAC often widen steeply (the decay curves up over the last few hundred
     * codes of an SPC-130), faster than S can follow and too broad for d, which is held to
     * local mean 1. In these zones every width is estimated alone, counts over the decay
     * the rest of the range predicts there: w_c = sum_k y_kc / sum_k dt lambda_k(t_c). They
     * are left out of the lifetime / INL fit -- a free width per code carries no
     * information on tau -- so they cannot pull it, and S and its Legendre coordinate cover
     * the core between them. The widths are still normalised over the whole range. Default
     * 0, 0.
     */
    void set_free_edges(int start_codes, int end_codes);
    /*!
     * \brief Half-width (codes) of the local fit that gives the widths between the windows.
     *
     * Between the pre-pulse window and the tail the instrument response is not modelled, but
     * it is smooth on a longer scale than most of the differential non-linearity. There d is
     * the counts over a count-weighted local quadratic of log(counts) over +-\p codes,
     * normalised to local mean 1. Structure slower than about the half-width
     * stays in the response there: from one measurement it cannot be told from an instrumental ripple locked to the pulse, which must not go into a LUT (okf/design/tac-ripple-vs-code-widths.md). Where the response is steep the window is halved until the residual is what DNL and Poisson noise explain. These widths are not flagged in get_covered. Default 16 (65 ps at 4 ps codes); 0 leaves the gap at d = 1.
     */
    void set_gap_window(int codes);
    /*!
     * \brief Order p (0..3) of the slow non-linearity S. Default 1.
     *
     * 0 corrects the differential non-linearity only. 1 adds an exponential-shaped
     * INL, identified through the pre-pulse window (without one it is degenerate
     * with the lifetime and the fit returns the lifetime of the uncorrected data).
     * Higher orders are fitted by continuation from the order below; on real
     * Rh110 data (BH SPC-130, three days) p = 1 was stable across days and
     * usable-range stops, p >= 2 was not.
     */
    void set_inl_order(int p);
    /*! \brief Half-width of the Hann window that defines the local mean of d, in codes. Default 128 (64 aliases against a missing code every 16 codes: chi2/n 3.8 instead of 1.2). */
    void set_window(int codes);
    /*! \brief Fix the lifetime (an external input, used as given); a value <= 0 fits it. */
    void set_fixed_lifetime(double tau);
    /*! \brief Starting value of the lifetime fit. Default 3 (unit of the period). */
    void set_initial_lifetime(double tau);
    /*! \brief Iteration limit and the convergence threshold on d in units of its Poisson error. */
    void set_iterations(int max_iter, double tolerance);

    /*! \brief Run the estimate; throws std::invalid_argument on inconsistent input. */
    void compute();

    /// @brief Gives the routing channels that have at least one histogram.
    /// @return the channel numbers given to `add_decay` and `add_flat`, each once, in
    ///         rising order; in Python a tuple of int
    std::vector<int> get_channels() const;
    /*! \brief Code widths w (mean one over the usable range). */
    std::vector<double> get_widths(int channel) const;
    /*! \brief Poisson error of w; zero where the code is not covered. */
    std::vector<double> get_width_errors(int channel) const;
    /*! \brief 1 where a decay or flat histogram covers the code, else 0. */
    std::vector<int> get_covered(int channel) const;
    /*! \brief The slow non-linearity S per code. */
    std::vector<double> get_inl(int channel) const;
    /*! \brief Legendre coefficients kappa_1..kappa_p of S. */
    std::vector<double> get_inl_coefficients(int channel) const;
    /*!
     * \brief Cumulative widths scaled to \p ntac_required bins: the NTAC_fract
     * table the stochastic re-binning of a flat-light LUT takes.
     */
    std::vector<double> get_ntac_fract(int channel, int ntac_required) const;
    /*!
     * \brief The NTAC_fract table on a time axis: \p ntac_required bins span one laser
     * period, each period / ntac_required wide, and the first code of the range starts
     * bin 0. The recorded part of the TAC then lies at its true times from bin 0, and the
     * part of the period it did not record is the empty bins at the end, so a model that
     * wraps at ntac_required bins wraps at the period. Codes below the range map to 0;
     * a range longer than one period throws (the code width is wrong). \p smooth_window > 0
     * builds it from the widths smoothed with a Hann window of that half-width (codes): stage 1
     * of a two-stage correction (see get_linearization).
     */
    std::vector<double> get_time_lut(int channel, int ntac_required, int smooth_window = 0) const;
    /*!
     * \brief Stage 2 of a two-stage correction: the linearization table on the bins of
     * get_time_lut(channel, ntac_required, smooth_window). A decay model multiplied by it
     * gives the expected counts of photons re-binned with that LUT: it is the part of the
     * widths the smoothed LUT left out (code-to-code DNL, waves), w / smoothed w, carried to
     * the corrected bins and smoothed with a Hann window of half-width \p lin_window bins
     * (the reference's counting noise). Mean one over the recorded bins, one elsewhere.
     * The photons then carry only the smooth LUT's noise; the rest goes into the model,
     * where it adds no noise to the data.
     */
    std::vector<double> get_linearization(int channel, int ntac_required, int smooth_window, int lin_window) const;

    /// @brief Gives the fluorescence lifetime of the reference dye that `compute` used.
    /// @return the lifetime fitted together with the code widths, or the value of
    ///         `set_fixed_lifetime` when one was set (in the unit of the period); 0
    ///         before `compute`
    double get_lifetime() const { return _tau; }
    /*! \brief Fisher standard error of the lifetime, from the last joint fit (the widths held fixed: a lower bound). */
    double get_lifetime_error() const { return _tau_error; }
    /*! \brief a_k per histogram (zero for flat ones). */
    std::vector<double> get_amplitudes() const;
    /*! \brief b_k per histogram, counts per unit time. */
    std::vector<double> get_backgrounds() const;
    /// @brief Gives the number of iterations the last `compute` needed.
    /// @return number of iterations, summed over the steps of the estimate (one step
    ///         per order of the slow width polynomial, at least one); 0 before
    ///         `compute`. The limit of `set_iterations` (default 60) holds for every
    ///         step
    int get_iterations() const { return _iterations; }

private:
    struct Hist {
        int channel;
        std::vector<double> y;
        std::vector<char> cov, pre;
        bool flat;
        double a, b;
    };
    int _n;
    double _dt, _period;
    int _lo, _hi, _p, _window, _max_iter, _active;
    int _fs = 0, _fe = 0;  ///< free-width zones at the start / end of the range
    int _gap_window = 16;  ///< half-width of the local fit between the windows
    void fill_gaps();
    std::vector<double> smoothed_widths(int channel, int window) const;
    int core_lo() const { return _lo + _fs; }
    int core_hi() const { return _hi - _fe; }
    bool is_free(int c) const { return (c >= _lo && c < core_lo()) || (c >= core_hi() && c < _hi); }
    double _tol, _tau_fixed, _tau0;
    double _tau, _tau_error;
    int _iterations;
    std::vector<Hist> _hists;
    std::map<int, std::vector<double>> _d, _w, _sigma;
    std::map<int, std::vector<char>> _covered;
    std::map<int, std::vector<double>> _kappa;
    std::vector<std::vector<double>> _legendre;  // [code][j-1]

    void check_channel(int channel) const;
    std::vector<double> slow(int channel) const;
    void update_widths();
    void fit();
};

#endif  // TTTRLIB_REFERENCE_DECAY_LINEARIZATION_H
