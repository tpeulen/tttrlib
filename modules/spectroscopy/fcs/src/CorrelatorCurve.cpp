// SPDX-License-Identifier: BSD-3-Clause
#include "CorrelatorCurve.h"

#include <algorithm>
#include <utility>

#include "Verbose.h"

void CorrelatorCurve::get_x_axis(double **output, int *n_output){
    (*n_output) = (int) x_axis.size();
    auto* t = (double*) malloc((*n_output) * sizeof(double));
    for(int i = 0; i<(*n_output); i++){
        t[i] = this->x_axis[i] * settings.macro_time_duration;
    }
    *output = t;
}

void CorrelatorCurve::set_x_axis(std::vector<long long unsigned int> input){
    resize(input.size());
    std::fill(correlation.begin(), correlation.end(), 0.0);
    std::fill(corr_normalized.begin(), corr_normalized.end(), 0.0);
    this->x_axis = std::move(input);
}

void CorrelatorCurve::get_corr(double** output, int* n_output){
    (*n_output) = (int) correlation.size();
    auto* t = (double *) malloc((*n_output) * sizeof(double));
    for(int i = 0; i < (*n_output); i++){
        t[i] = this->correlation[i];
    }
    *output = t;
}

void CorrelatorCurve::get_corr_normalized(double** output, int* n_output){
    (*n_output) = (int) corr_normalized.size();
    auto* t = (double *) malloc((*n_output) * sizeof(double));
    for(int i = 0; i < (*n_output); i++) t[i] = corr_normalized[i];
    *output = t;
}

void CorrelatorCurve::update_axis(){
    resize(settings.get_ncorr());
if (is_verbose()) {
    std::clog << "-- Updating x-axis..." << std::endl;
    std::clog << "-- n_casc: " << settings.n_casc << std::endl;
    std::clog << "-- n_bins: " << settings.n_bins << std::endl;
    std::clog << "-- n_corr: " << settings.get_ncorr() << std::endl;
}
    x_axis[0] = 0;
    if (settings.correlation_method == "felekyan") {
        // Felekyan's block structure (Felekyan et al. 2005): block 0 is
        // n_bins lags at spacing 1, block k >= 1 is n_bins lags at spacing
        // 2^(k-1), contiguous. That is what ccf_felekyan counts (pw =
        // 2^(k-1), one coarsening per block after the first) and what
        // normalize_ccf_felekyan divides by; labelling those bins with the
        // wahl axis below (spacing 2^k) put every block-k label at up to
        // twice its true lag -- caught by the A/B against a closed-form
        // G(tau), 2026-08-17.
        uint64_t step = 1;
        for (size_t j = 1; j < size(); j++) {
            x_axis[j] = x_axis[j-1] + step;
            const size_t block = j / settings.n_bins;   // block about to start
            if (j % settings.n_bins == 0 && block >= 2) step <<= 1;
        }
        return;
    }
    // multi-tau axis: n_bins lags per cascade, the spacing doubling from one
    // cascade to the next. In cascade i the kernel (ccf_wahl_correlate) counts
    // the pairs of coarse lag d = offset + m, m = 1..n_bins, with the INTEGER
    // offset = x_axis[i*n_bins] >> i, and those pairs are centred on the true
    // lag d << i. The labels are therefore (offset + m) << i. Accumulating
    // x_axis[j-1] + 2^i instead labelled a bin with the exact, non-integer
    // offset: from the cascade where x_axis[i*n_bins] stops being a multiple
    // of 2^i (cascade 4 for n_bins = 8) every label sat up to one coarse bin
    // above the lag it holds -- 6-10 % in lag at n_bins = 8; caught against a
    // closed-form G(tau) and the legacy Seidel-lab correlator, 2026-11-23.
    const size_t nb = settings.n_bins;
    for (size_t j = 1; j < size(); j++) {
        const size_t i = (j - 1) / nb;           // cascade of bin j
        if (i == 0) { x_axis[j] = j; continue; }
        const size_t first = i * nb;             // last bin of the previous cascade
        const unsigned long long offset = x_axis[first] >> i;
        x_axis[j] = (offset + (j - first)) << i;
    }
}
