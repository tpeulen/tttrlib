// SPDX-License-Identifier: BSD-3-Clause
%{
#include "DecayPhasor.h"
%}

// The native compute_phasor_bincounts takes std::vector<int>&, which every
// binding marshals differently and which R cannot pass at all: SWIG's R
// overload dispatcher wants a typed S4 proxy, and VectorInt32() hands back a
// bare externalptr it will not match. The house style for an array INPUT in
// this project is (T* IN_ARRAY1, int DIM1) -- a NumPy array in Python, a
// numeric vector in R, an int[] in Java, a TypedArray in JavaScript.
//
// Distinctive parameter names: %apply is global and keyed by name, so a
// generic (int* data, int n) here would redefine that pair for every other
// interface file too.
%apply (int* IN_ARRAY1, int DIM1) { (const int* bincounts_in, int n_bincounts_in) }
// The micro-time list form: an array of micro times, optional index selection.
%apply (unsigned short* IN_ARRAY1, int DIM1) { (unsigned short* microtimes, int n_microtimes) }
// The stack form: (n_decays x n_bins) counts in, (n_decays x 2) phasors out.
%apply (int* IN_ARRAY2, int DIM1, int DIM2) { (const int* bincounts2d, int n_decays, int n_bins) }
%apply (int* IN_ARRAY1, int DIM1) { (const int* phasor_idxs, int n_phasor_idxs) }

%feature("docstring") DecayPhasor::phasor_of_bincounts "
Gives the phasor (g, s) of one decay histogram given as a numpy array.

g and s are the count weighted means of cos(2 pi frequency i) and
sin(2 pi frequency i) over the bins i = 0, 1, ..., divided by the phasor of the
instrument response.

Parameters
----------
* `bincounts_in` :
    counts per micro time bin, a 1D numpy array of int32 (counts); bins may be
    negative, as after a background subtraction
* `frequency` :
    frequency of the phasor in cycles per bin: the harmonic divided by the
    number of bins of one excitation period. The default 1.0 gives g = 1 and
    s = 0 for every decay, so give a value. Must be above 0
* `minimum_number_of_photons` :
    the phasor is computed only if the sum of the counts is larger than this
    number (default 1) and above 0
* `g_irf` :
    g of the phasor of the instrument response (default 1.0)
* `s_irf` :
    s of the phasor of the instrument response (default 0.0); g_irf and s_irf
    must not both be 0

Returns
-------
(g, s), in Python a tuple of two float; (-1.0, -1.0) for a histogram with too
few counts.
";

%feature("docstring") DecayPhasor::compute_phasor_selection "
Gives the phasor (g, s) of selected photons from their micro times.

g and s are the means of cos(2 pi frequency t) and sin(2 pi frequency t) over
the micro times t of the selected photons, divided by the phasor of the
instrument response.

Parameters
----------
* `microtimes` :
    micro time of every photon, a 1D numpy array of uint16 (micro time channels)
* `phasor_idxs` :
    indices into `microtimes` of the photons to use, a 1D numpy array of int32;
    an index below 0 or beyond the last photon raises a ValueError. An index
    given twice counts twice
* `frequency` :
    frequency of the phasor in cycles per micro time channel: the harmonic
    divided by the number of channels of one excitation period. The default 1.0
    gives g = 1 and s = 0 for every decay, so give a value. Must be above 0
* `minimum_number_of_photons` :
    the phasor is computed only if more photons than this number are selected
    (default 1)
* `g_irf` :
    g of the phasor of the instrument response (default 1.0)
* `s_irf` :
    s of the phasor of the instrument response (default 0.0); g_irf and s_irf
    must not both be 0

Returns
-------
(g, s), in Python a tuple of two float; (-1.0, -1.0) when too few photons are
selected.
";

%extend DecayPhasor {
    // Same computation as compute_phasor_bincounts, reached through an array
    // rather than a std::vector proxy. Returns [g, s]; the not-a-value pair
    // (-1, -1) when the histogram holds too few photons, which is the native
    // method's contract and not an error.
    static std::vector<double> phasor_of_bincounts(
            const int* bincounts_in, int n_bincounts_in,
            double frequency = 1.0,
            int minimum_number_of_photons = 1,
            double g_irf = 1.0, double s_irf = 0.0) {
        std::vector<int> counts(bincounts_in, bincounts_in + n_bincounts_in);
        return DecayPhasor::compute_phasor_bincounts(
                counts, frequency, minimum_number_of_photons, g_irf, s_irf);
    }
}

%extend DecayPhasor {
    // compute_phasor with the selection as an array (the native form takes a
    // std::vector<int>* that only Python's VectorInt32 could build).
    static std::vector<double> compute_phasor_selection(
            unsigned short* microtimes, int n_microtimes,
            const int* phasor_idxs, int n_phasor_idxs,
            double frequency = 1.0,
            int minimum_number_of_photons = 1,
            double g_irf = 1.0, double s_irf = 0.0) {
        std::vector<int> idxs(phasor_idxs, phasor_idxs + n_phasor_idxs);
        return DecayPhasor::compute_phasor(
                microtimes, n_microtimes, frequency, minimum_number_of_photons,
                g_irf, s_irf, &idxs);
    }
}

%include "DecayPhasor.h"

%clear (const int* bincounts_in, int n_bincounts_in);
%clear (unsigned short* microtimes, int n_microtimes);
%clear (const int* bincounts2d, int n_decays, int n_bins);
%clear (const int* phasor_idxs, int n_phasor_idxs);
