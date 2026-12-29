// SPDX-License-Identifier: BSD-3-Clause
%{#include "BlindIRF.h"%}
namespace tttrlib {};
%include "BlindIRF.h"

// The array form: an (n_bins x n_channels) decay stack in, the IRF stack of the
// same shape out -- one call, NumPy typemaps (okf/bindings/marshalling-cost.md).
// The std::vector form above stays for the other bindings and for callers with
// a flat list; this one adds nothing to the algorithm, only removes the reshape
// and the element-by-element marshalling the example writers ran into.
%apply(double* IN_ARRAY2, int DIM1, int DIM2) {(const double* blind_irf_data, int blind_irf_n_bins, int blind_irf_n_channels)}
%apply(double** ARGOUTVIEWM_ARRAY2, int* DIM1, int* DIM2) {(double** blind_irf_out, int* blind_irf_dim1, int* blind_irf_dim2)}
%feature("docstring") blind_irf_estimate_array "
Estimate the instrument response function (IRF) from measured fluorescence decays
alone, without a scatter measurement.

The tail of every decay is fitted with A * exp(-k t) + C: one decay rate k for all
channels, an amplitude A and a constant background C for each channel. C is
subtracted, and the decay is deconvolved (Richardson-Lucy) with the exponential of
the rate k. What is left is the IRF. The decay is taken as periodic: what leaves the
end of the time axis comes back at its start. At the end the median of the last
values of the estimate is subtracted and values below 0 are set to 0.

The IRF stays at its place on the time axis of the data. It is not scaled to the
sum 1: its sum is about the number of counts of the decay above the background.

Parameters
----------
* `blind_irf_data` :
    the decays, a float64 array of the shape (time bins, detection channels): one
    column for each decay
* `dt` :
    width of a time bin (any unit of time). Default: 1.0
* `rl_iterations` :
    number of Richardson-Lucy iterations. Default: 500
* `regularization` :
    a median filter smooths the estimate after every iteration when this value is
    above 1; its window is 2 * (regularization // 2) + 1 bins. 0 or 1: no filter.
    Default: 3
* `sg_window` :
    window of the Savitzky-Golay derivative that finds the start and the end of the
    decay (bins); an odd number. Default: 11
* `sg_order` :
    order of the polynomial of the Savitzky-Golay derivative. Default: 3

Returns
-------
float64 array of the same shape as the data: the IRF of every channel in its column.
";
%inline %{
void blind_irf_estimate_array(
        const double* blind_irf_data, int blind_irf_n_bins, int blind_irf_n_channels,
        double** blind_irf_out, int* blind_irf_dim1, int* blind_irf_dim2,
        double dt = 1.0, int rl_iterations = 500, int regularization = 3,
        int sg_window = 11, int sg_order = 3) {
    std::vector<double> data(blind_irf_data,
                             blind_irf_data + (size_t) blind_irf_n_bins * blind_irf_n_channels);
    std::vector<double> irf = tttrlib::blind_irf_estimate(
            data, blind_irf_n_bins, blind_irf_n_channels, dt, rl_iterations, regularization,
            sg_window, sg_order);
    double* out = (double*) malloc(std::max<size_t>(irf.size(), 1) * sizeof(double));
    if (!out) throw std::bad_alloc();
    std::copy(irf.begin(), irf.end(), out);
    *blind_irf_out = out;
    *blind_irf_dim1 = blind_irf_n_bins;
    *blind_irf_dim2 = blind_irf_n_channels;
}
%}
%clear (const double* blind_irf_data, int blind_irf_n_bins, int blind_irf_n_channels);
%clear (double** blind_irf_out, int* blind_irf_dim1, int* blind_irf_dim2);
