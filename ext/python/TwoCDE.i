// SPDX-License-Identifier: BSD-3-Clause
%{
#include "TwoCDE.h"
%}

// Burst boundaries arrive as a NumPy int array (Python) / numeric vector (R) /
// long[] (Java): one buffer conversion, no per-element list boxing. BurstVariance.i
// applies the same typemap earlier; re-apply so this file is self-contained.
%apply (long long* IN_ARRAY2, int DIM1, int DIM2) {(long long* bursts, int n_bursts, int n_cols)};

// Release the GIL around the (parallel) KDE + burst reduction.
TTTRLIB_NOGIL(tttrlib::TwoCDE::compute)

%include "TwoCDE.h"
%feature("docstring") tttrlib::TwoCDE::compute_bursts "
Computes the 2CDE value of every burst of an array of bursts.

The same as compute(bursts, tau, variant, kernel), with every argument given:
no defaults. Set the photon streams first: set_donor and set_acceptor for
FRET-2CDE, set_donor_excitation and set_acceptor_excitation for ALEX-2CDE; a
stream that is not set raises a ValueError. The values are read afterwards from
two_cde or get_two_cde(): one per burst, NaN for a burst without photons in one
of the two streams.

Parameters
----------
* `bursts` :
    2D numpy array of int64 with the shape (n_bursts, 2): index of the first and
    of the last photon of every burst; the last photon belongs to the burst. An
    array with another number of columns gives no results and no error
* `tau` :
    time constant of the kernel (seconds); compute uses 100e-6 as default
* `variant` :
    0 (TwoCDE.FRET_2CDE): donor against acceptor photons under donor
    excitation; 1 (TwoCDE.ALEX_2CDE): photons under donor excitation against
    acceptor photons under acceptor excitation. ALEX-2CDE raises a ValueError
    when the two streams are not separated by excitation windows
* `kernel` :
    0 (LAPLACE): exp(-|dt| / tau), cut at 5 tau; 1 (GAUSSIAN):
    exp(-dt^2 / (2 tau^2)), cut at 3 tau
";

%extend tttrlib::TwoCDE {
// A non-overloaded entry point for the burst-array form.
//
// SWIG's R overload dispatcher calls extends(class(arg), ...), and since R 4.0
// class(matrix) is TWO values -- c("matrix", "array") -- so extends() raises
// "'class1' must be the name of a class or a class definition" and NO overload
// can be selected. Any overloaded R function taking a matrix hits this.
//
// One signature and no default arguments means SWIG emits a single function
// and no dispatcher, so the matrix arrives. The overloaded compute() is
// unchanged and is what every other language keeps using.
    void compute_bursts(long long* bursts, int n_bursts, int n_cols,
                        double tau, int variant, int kernel) {
        $self->compute(bursts, n_bursts, n_cols, tau, variant, kernel);
    }
}


#ifdef SWIGPYTHON
%extend tttrlib::TwoCDE {
    %pythoncode %{
    @property
    def two_cde(self):
        """Per-burst 2CDE value as a NumPy array (NaN where undefined)."""
        import numpy as np
        return np.asarray(self.get_result(), dtype=float)
    %}
}
#endif
