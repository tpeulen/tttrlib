// SPDX-License-Identifier: BSD-3-Clause
#ifndef TTTRLIB_TWOCDE_H
#define TTTRLIB_TWOCDE_H

// Validation: A/B-TESTED 2026-08-17 -- vs FRETBursts' own kde_laplace / kde_gaussian run live in
//   benchmarks/.venvs/fretbursts on the same timestamps, assembled with Tomov's FRET-2CDE and
//   ALEX-2CDE burst formulas (1e-9); the NumPy transcription is pinned in test_twocde.py.
//   test/python/bva/test_ab_bva_2cde_recurrence_reference.py.
//   KNOWN-ANSWER 2026-10-29 -- simulated PIE and µs-ALEX bursts (static, FRET switching,
//   acceptor blinking): test/python/twocde/test_twocde_known_answers.py.
//   Register: okf/testing/algorithm-validation.md

#include <vector>
#include <memory>
#include <utility>

#include "BurstFeature.h"

namespace tttrlib {

/**
 * @brief Two-Channel Kernel Density Estimator dynamics features (2CDE).
 *
 * 2CDE (Tomov et al., Biophys. J. 102:1163, 2012, doi:10.1016/j.bpj.2011.11.4025)
 * is a per-burst *feature* that quantifies within-burst kinetics without a
 * kinetic model, from per-photon kernel-density estimates of two photon
 * streams.  This class only *computes* the feature; selecting bursts on the
 * values happens downstream.
 *
 * Kernel density (eq. 4) at photon i of stream X from stream Y:
 * @f$ KDE^Y_{X_i} = \sum_j \exp(-|t_{X_i} - t_{Y_j}|/\tau) @f$ (::LAPLACE, the
 * paper's kernel, 5 tau cut-off; ::GAUSSIAN is the FRETBursts smooth variant,
 * 3 tau cut-off).  No-bias KDE (eq. 5): the self term removed and scaled,
 * @f$ nbKDE^X_{X_i} = (1 + 2/N_X)(KDE^X_{X_i} - 1) @f$, N_X the photons of X in
 * the burst (Laplace only; the Gaussian variant uses the raw KDE).
 *
 *  - **FRET-2CDE** flags fluctuating FRET efficiency (eqs. 6-8):
 *    @f$ (E)_D = \frac{1}{N_D}\sum_{i \in D} \frac{KDE^A_{D_i}}{KDE^A_{D_i} + nbKDE^D_{D_i}} @f$,
 *    @f$ (1-E)_A = \frac{1}{N_A}\sum_{i \in A} \frac{KDE^D_{A_i}}{KDE^D_{A_i} + nbKDE^A_{A_i}} @f$,
 *    @f$ 110 - 100\,[(E)_D + (1-E)_A] @f$: ~10 for a static burst, 30..100
 *    under ms dynamics.  Streams: donor detector(s) and acceptor detector(s)
 *    **under donor excitation only** (DexDem, DexAem) -- with PIE/ALEX give both
 *    the prompt / donor-laser window, or acceptor-excitation photons count as
 *    "acceptor" and bias it.
 *
 *  - **ALEX-2CDE** flags acceptor blinking/bleaching and donor- or
 *    acceptor-only contamination (eqs. 10-12):
 *    @f$ BR_{Dex} = \frac{1}{N_{Aex}}\sum_{i \in Dex} KDE^{Aex}_{i} / KDE^{Dex}_{i} @f$,
 *    @f$ BR_{Aex} = \frac{1}{N_{Dex}}\sum_{i \in Aex} KDE^{Dex}_{i} / KDE^{Aex}_{i} @f$,
 *    @f$ 100 - 50\,[BR_{Dex} + BR_{Aex}] @f$: each ratio is ~1 when the
 *    Dex/Aex brightness ratio is constant, so a clean burst scores ~0 and
 *    blinking raises it (raw KDE).  Streams: **all detectors under donor
 *    excitation** (DexDem + DexAem) and **acceptor detector(s) under acceptor
 *    excitation** (AexAem).  The streams must be separated by excitation --
 *    PIE micro-time windows or µs-ALEX alternation phases (::set_alternation);
 *    two ungated detectors (green vs red) are not, and ::compute refuses them:
 *    that compares donor- vs acceptor-detector photons, which is FRET-2CDE's
 *    question, and reads FRET dynamics as "blinking".
 *
 * Audit (2026-10-29) against the paper's equations as quoted by the FRETBursts
 * 2CDE notebook (junk/FRETBursts): kernel, nbKDE, (E)_D, (1-E)_A, the 110 offset
 * of FRET-2CDE and the BR normalisations (BR_Dex over N_Aex, BR_Aex over N_Dex)
 * agree; ALEX-2CDE uses "+" (sign fixed 2026-09, 04d83cd29). The notebook's
 * markdown prints the ALEX offset as 110, its code as 100; this port uses 100
 * (constant ratio -> 0), so ALEX-2CDE is ~10 lower than a "110" reading.
 * What was wrong was the streams, not the formulas: nothing enforced excitation
 * separation for ALEX-2CDE.
 *
 * KDEs are computed on the full photon stream (no burst-edge artefacts) with an
 * ascending-index two-pointer sliding window (FRETBursts bit-exact), then
 * sliced per burst.  Both the global KDE and the per-burst reduction are
 * parallelised (see tttrlib::BurstFeature).
 *
 * Usage: `TwoCDE(tttr)`; FRET-2CDE: `set_donor(channels, prompt)` +
 * `set_acceptor(channels, prompt)`; ALEX-2CDE (PIE):
 * `set_donor_excitation(all_channels, prompt)` +
 * `set_acceptor_excitation(acceptor_channels, delayed)`; ALEX-2CDE (µs-ALEX):
 * `set_alternation(period, offset)` and the same setters with empty micro
 * ranges and macro-phase windows; then `compute(bursts, tau_seconds, variant,
 * kernel)` with `bursts` an (n, 2) array of inclusive photon-index pairs.
 * `get_two_cde()` returns one value per burst (NaN where a required stream is
 * empty in the burst). Example: `examples/single_molecule/plot_two_cde.py`.
 */
class TwoCDE : public BurstFeature {
public:
    /// Which 2CDE quantity to compute.
    enum Variant {
        FRET_2CDE = 0,  ///< donor/acceptor FRET dynamics
        ALEX_2CDE = 1   ///< ALEX/PIE excitation-scheme dynamics (acceptor blinking)
    };

    explicit TwoCDE(std::shared_ptr<TTTR> tttr) : BurstFeature(std::move(tttr)) {}
    explicit TwoCDE(std::shared_ptr<BurstFilter> burst_filter)
        : BurstFeature(std::move(burst_filter)) {}

    /// FRET-2CDE donor stream: donor detector(s) under donor excitation (DexDem).
    /// ``micro_time_ranges``: inclusive PIE windows; ``macro_phase_ranges``: µs-ALEX
    /// phase windows [start, stop) in macro ticks (needs ::set_alternation).
    void set_donor(
        const std::vector<int>& channels,
        const std::vector<std::pair<int, int>>& micro_time_ranges = {},
        const std::vector<std::pair<double, double>>& macro_phase_ranges = {}
    ) { set_stream(DONOR, channels, micro_time_ranges, macro_phase_ranges); }

    /// FRET-2CDE acceptor stream: acceptor detector(s) under donor excitation (DexAem).
    /// ``micro_time_ranges``: inclusive PIE windows; ``macro_phase_ranges``: µs-ALEX
    /// phase windows [start, stop) in macro ticks (needs ::set_alternation).
    void set_acceptor(
        const std::vector<int>& channels,
        const std::vector<std::pair<int, int>>& micro_time_ranges = {},
        const std::vector<std::pair<double, double>>& macro_phase_ranges = {}
    ) { set_stream(ACCEPTOR, channels, micro_time_ranges, macro_phase_ranges); }

    /// ALEX-2CDE donor-excitation stream: every detector under donor excitation (DexDem + DexAem).
    /// ``micro_time_ranges``: inclusive PIE windows; ``macro_phase_ranges``: µs-ALEX
    /// phase windows [start, stop) in macro ticks (needs ::set_alternation).
    void set_donor_excitation(
        const std::vector<int>& channels,
        const std::vector<std::pair<int, int>>& micro_time_ranges = {},
        const std::vector<std::pair<double, double>>& macro_phase_ranges = {}
    ) { set_stream(DONOR_EXC, channels, micro_time_ranges, macro_phase_ranges); }

    /// ALEX-2CDE acceptor-excitation stream: acceptor detector(s) under acceptor excitation (AexAem).
    /// ``micro_time_ranges``: inclusive PIE windows; ``macro_phase_ranges``: µs-ALEX
    /// phase windows [start, stop) in macro ticks (needs ::set_alternation).
    void set_acceptor_excitation(
        const std::vector<int>& channels,
        const std::vector<std::pair<int, int>>& micro_time_ranges = {},
        const std::vector<std::pair<double, double>>& macro_phase_ranges = {}
    ) { set_stream(ACCEPTOR_EXC, channels, micro_time_ranges, macro_phase_ranges); }

    /**
     * @brief Compute the per-burst 2CDE feature value into ::get_result.
     * @param bursts Interleaved inclusive index ranges ``[s0, e0, s1, e1, ...]``
     *        as an (n_bursts, 2) array (as produced by every burst search).
     * @param tau Kernel time constant in **seconds** (converted to macro-time
     *        ticks via the header resolution).
     * @param variant ::FRET_2CDE or ::ALEX_2CDE.
     * @param kernel ::LAPLACE (Tomov original) or ::GAUSSIAN (smooth variant).
     *
     * Bursts lacking photons in a required stream yield NaN.
     * @throws std::invalid_argument for ::ALEX_2CDE when the donor- and
     *         acceptor-excitation streams are not separated by excitation (see
     *         ::excitation_separated).
     */
    void compute(
        long long* bursts, int n_bursts, int n_cols,
        double tau = 100e-6,
        int variant = FRET_2CDE,
        int kernel = LAPLACE
    );

    /// Compute using the bursts of the source BurstFilter (throws if none).
    void compute(
        double tau = 100e-6,
        int variant = FRET_2CDE,
        int kernel = LAPLACE
    );

    /**
     * @brief Whether the donor- and acceptor-excitation streams are separated by
     *        excitation: both carry micro-time windows (PIE) and none of one
     *        overlaps one of the other, or an alternation period is set and both
     *        carry macro-phase windows (µs-ALEX) that do not overlap. Detector
     *        channels alone do not separate excitation.
     */
    bool excitation_separated() const;

    /// Per-burst 2CDE value (alias of ::get_result).
    const std::vector<double>& get_two_cde() const { return get_result(); }

private:
    // Internal stream keys for the base's named-stream map (role identifiers,
    // not user-facing — streams are configured through the setters above).
    static constexpr const char* DONOR = "donor";
    static constexpr const char* ACCEPTOR = "acceptor";
    static constexpr const char* DONOR_EXC = "donor_excitation";
    static constexpr const char* ACCEPTOR_EXC = "acceptor_excitation";

    std::function<double(int, int64_t, int64_t)> make_reducer(int variant, int kernel) const;
    void require_streams(int variant) const;
};

} // namespace tttrlib

#endif // TTTRLIB_TWOCDE_H
