// SPDX-License-Identifier: BSD-3-Clause
//
// Photon-by-photon micro-time ML of burst lifetimes (PhotonMLE). Inputs are numpy
// arrays taken in place (IN_ARRAY1 does not copy a contiguous array of the right
// dtype); result columns are views of buffers PhotonMLEResult owns, tied to it.
%{
#include "PhotonMLE.h"
%}

%init %{
tttrlib::register_photon_mle_model();
%}

%shared_ptr(tttrlib::PhotonMLEResult)
%shared_ptr(tttrlib::PhotonMLE)

%apply (double** ARGOUTVIEW_ARRAY1, int* DIM1) {(double **view, int *n)};
%apply (long long** ARGOUTVIEW_ARRAY1, int* DIM1) {(long long **view, int *n)};
%apply (int* IN_ARRAY1, int DIM1) {(int *micro, int n_micro), (int *bins, int n_bins), (int *counts, int n_counts)};
%apply (signed char* IN_ARRAY1, int DIM1) {(signed char *pol, int n_pol)};
%apply (long long* IN_ARRAY1, int DIM1) {(long long *offsets, int n_offsets), (long long *indptr, int n_indptr),
                                         (long long *first, int n_first), (long long *last, int n_last)};
%apply (double* IN_ARRAY1, int DIM1) {(double *durations, int n_durations)};

%rename(_column) tttrlib::PhotonMLEResult::column;
%rename(_index_column) tttrlib::PhotonMLEResult::index_column;
%rename(_fit_photons) tttrlib::PhotonMLE::fit_photons;
%rename(_fit_csr) tttrlib::PhotonMLE::fit_csr;

#ifdef SWIGPYTHON
%pythoncode %{
import numpy as _np_pmle


class _PmleBuffer(object):
    """A result column's raw view, holding the PhotonMLEResult it points into."""

    __slots__ = ("_owner", "__array_interface__")

    def __init__(self, owner, flat):
        self._owner = owner
        self.__array_interface__ = flat.__array_interface__


def _pmle_wrap(owner, flat):
    flat = _np_pmle.asarray(flat)
    if flat.size == 0:
        return _np_pmle.zeros(0, dtype=flat.dtype)
    return _np_pmle.asarray(_PmleBuffer(owner, flat))
%}

%extend tttrlib::PhotonMLEResult {
%pythoncode %{
    def column_view(self, name):
        """Zero-copy view of the column *name* (float64 or int64); keeps this result alive.

        Raises:
            KeyError: no column of that name.
        """
        if self.has_column(name):
            return _pmle_wrap(self, self._column(name))
        if self.has_index_column(name):
            return _pmle_wrap(self, self._index_column(name))
        raise KeyError(name)

    def columns(self):
        """Every column as ``{name: view}``; nothing is copied."""
        return {str(n): self.column_view(str(n)) for n in self.column_names()}

    def __len__(self):
        return int(self.n_bursts())
%}
}

%extend tttrlib::PhotonMLE {
%pythoncode %{
    def fit_photons(self, micro, pol, offsets, durations=None):
        """Fit bursts; optional durations are in milliseconds."""
        if durations is None:
            durations = _np_pmle.empty(0, dtype=_np_pmle.float64)
        return self._fit_photons(micro, pol, offsets, durations)

    def fit_csr(self, indptr, bins, counts, n_columns_per_role=0, durations=None):
        """Fit CSR decay rows; optional burst durations (ms, one per row) for the background count prior."""
        if durations is None:
            durations = _np_pmle.empty(0, dtype=_np_pmle.float64)
        return self._fit_csr(indptr, bins, counts, int(n_columns_per_role), durations)

    def info(self):
        """The resolved configuration and table geometry, as a dict."""
        import json as _json
        return _json.loads(self.info_json())
%}
}
#endif

%include "PhotonMLE.h"

%clear (double **view, int *n);
%clear (long long **view, int *n);
%clear (int *micro, int n_micro);
%clear (int *bins, int n_bins);
%clear (int *counts, int n_counts);
%clear (signed char *pol, int n_pol);
%clear (long long *offsets, int n_offsets);
%clear (long long *indptr, int n_indptr);
%clear (long long *first, int n_first);
%clear (long long *last, int n_last);
%clear (double *durations, int n_durations);
