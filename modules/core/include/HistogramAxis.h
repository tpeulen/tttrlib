// SPDX-License-Identifier: BSD-3-Clause
#ifndef TTTRLIB_HISTOGRAMAXIS_H
#define TTTRLIB_HISTOGRAMAXIS_H

// Validation: A/B-TESTED 2026-08-17 -- make_bin_edges vs np.linspace / np.geomspace (1e-12); HistogramBinning
//   lin/log10 through histogram1D vs np.histogram; the search path's dropped
//   first/last bin is pinned as a known defect. test/python/test_ab_core_reference.py.
//   Register: okf/testing/algorithm-validation.md

#include <algorithm>
#include <vector>
#include <cstdio>
#include <string>
#include <map>
#include <cmath>
#include <cstring>

template <typename T>
inline void linspace(double start, double stop, T *bin_edges, int n_bins){
    double bin_width = (stop - start) / n_bins;
    for(int i=0; i<n_bins; i++){
        bin_edges[i] = start + ((T) i) * bin_width;
    }
}


template <typename T>
inline void logspace(double start, double stop, T *bin_edges, int n_bins){
    linspace(std::log(start), std::log(stop), bin_edges, n_bins);
    for(int i=0; i<n_bins; i++){
        bin_edges[i] = std::pow(10.0, bin_edges[i]);
    }
}

/*! Searches for the bin index of a value within a list of bin edges
 *
 * If a value is inside the bounds find the bin.
 * The search partitions the bin_edges in upper and lower ranges and
 * adapts the edge for the upper and lower range depending if the target
 * value is bigger or smaller than the bin in the middle.

 * Bin i is `[bin_edges[i], bin_edges[i+1])`; the last bin is closed on the
 * right, as numpy.histogram's is. (Until 2026-08-17 the search rejected the
 * last bin and the caller rejected index 0, so the first and last bin were
 * never filled -- found by the A/B against np.histogram.)
 *
 * @tparam T
 * @param value
 * @param bin_edges
 * @param n_bins number of EDGES in `bin_edges` (bins = n_bins - 1)
 * @return negative value if the search value is out of the bounds. Otherwise the bin number
 * is returned.
 */
template <typename T>
inline int search_bin_idx(T value, T *bin_edges, int n_bins){
    const int last = n_bins - 1;
    if (n_bins < 2 || !(value >= bin_edges[0]) || !(value <= bin_edges[last])) {
        return -1;
    }
    if (value == bin_edges[last]) return last - 1;
    // invariant: bin_edges[b] <= value < bin_edges[e]
    int b = 0, e = last;
    while (e - b > 1) {
        const int m = b + (e - b) / 2;
        if (value >= bin_edges[m]) b = m; else e = m;
    }
    return b;
}


/*!
 * Calculates for a linear axis the bin index for a particular value.
 *
 * @tparam T
 * @param begin
 * @param bin_width
 * @param value
 * @return
 */
template <typename T>
inline int calc_bin_idx(T begin, T bin_width, T value){
    return  ((value - begin) / bin_width);
}


/// @brief Write evenly spaced bin starts from lo to hi into an array.
///
/// For an array of n entries, entry i is lo + i * (hi - lo) / (n - 1); with log = true the
/// entries are evenly spaced in the logarithm, from lo to hi. These are the bin starts that
/// histogram1D_range and histogram2D_range use for the same lo, hi and number of bins, so the
/// array labels their bins without a shift. An array of one entry gets lo.
/// In Python: make_bin_edges_double(edges_out, lo, hi, log) fills a float64 array in place.
/// @param edges_out the array that is filled
/// @param n_edges_out number of entries; in Python taken from the array
/// @param lo first entry (in the unit of the values that are binned)
/// @param hi last entry (in the unit of the values that are binned)
/// @param log if true, the entries have equal ratio and not equal distance; lo and hi must be
///        above zero
template<typename T>
inline void make_bin_edges(T* edges_out, int n_edges_out, double lo, double hi, bool log) {
    // edges_out, not bin_edges: this one is written to rather than read from, so
    // it needs a different SWIG typemap -- and %apply is global and keyed by
    // parameter name, so reusing the name silently redefines what
    // (double* bin_edges, int n_bins) means for histogram1D as well.
    if (edges_out == nullptr || n_edges_out <= 0) return;
    if (n_edges_out == 1) { edges_out[0] = static_cast<T>(lo); return; }
    if (log) {
        const double a = std::log(lo), b = std::log(hi);
        const double w = (b - a) / (n_edges_out - 1);
        for (int i = 0; i < n_edges_out; i++)
            edges_out[i] = static_cast<T>(std::exp(a + w * i));
    } else {
        const double w = (hi - lo) / (n_edges_out - 1);
        for (int i = 0; i < n_edges_out; i++)
            edges_out[i] = static_cast<T>(lo + w * i);
    }
}


/*!
 * \brief A binning rule reduced to what an inner loop needs.
 *
 * Every histogram in tttrlib was doing the same three things per value --
 * decide linear or logarithmic, work out where the axis starts and how wide a
 * bin is, then map the value -- and doing them per VALUE rather than per axis.
 * histogram1D recomputed `log10(bin_edges[0])` and `log10(bin_edges[n-1])` for
 * every photon it binned. This does that work once, in the constructor, and
 * leaves the loop with a subtract, a multiply and a floor.
 *
 * Three conventions have to coexist, because they are all in use:
 *
 * - **edges**: bins start at `bin_edges[0]`, and the listed edges are edges.
 *   What histogram1D and histogram2D use.
 * - **centered**: the listed values are bin CENTRES, so the axis actually
 *   starts half a bin lower. What Pda::get_1dhistogram uses -- its bins are
 *   the x values it reports back, and shifting them by half a bin would move
 *   every point in a published PDA plot.
 * - **search**: arbitrary, not-necessarily-uniform edges, resolved by binary
 *   search. No affine map exists, so this one keeps its loop.
 *
 * Logarithms are natural, not base 10, even for a "log10" axis. The bin index
 * is `(log(v) - log(lo)) / ((log(hi) - log(lo)) / (n - 1))`, and the base
 * cancels out of that ratio exactly; std::log is the cheaper of the two.
 */
template<typename T>
class HistogramBinning {
public:
    /// Bins delimited by `bin_edges`. `axis_type` is "lin", "log10", or
    /// anything else to mean arbitrary edges resolved by search.
    HistogramBinning(const T* bin_edges, int n_bins, const char* axis_type)
            : n_bins_(n_bins), edges_(bin_edges) {
        const bool is_log = axis_type != nullptr && !strcmp(axis_type, "log10");
        const bool is_lin = axis_type != nullptr && !strcmp(axis_type, "lin");
        if (!is_log && !is_lin) { search_ = true; return; }
        if (n_bins < 2 || bin_edges == nullptr) { degenerate_ = true; return; }
        log_ = is_log;
        double lo = static_cast<double>(bin_edges[0]);
        double hi = static_cast<double>(bin_edges[n_bins - 1]);
        if (log_) {
            if (!(lo > 0.0) || !(hi > 0.0)) { degenerate_ = true; return; }
            lo = std::log(lo);
            hi = std::log(hi);
        }
        set_affine(lo, hi, n_bins, /*centered=*/false);
    }

    /*!
     * Bins CENTRED on `n_bins` values spanning `lo` to `hi`.
     *
     * \param lo, hi first and last bin centre
     * \param n_bins number of bins
     * \param log the centres are geometrically rather than linearly spaced
     */
    static HistogramBinning<T> centered(double lo, double hi, int n_bins, bool log) {
        HistogramBinning<T> b;
        b.n_bins_ = n_bins;
        if (n_bins < 2) { b.degenerate_ = true; return b; }
        b.log_ = log;
        if (log) {
            if (!(lo > 0.0) || !(hi > 0.0)) { b.degenerate_ = true; return b; }
            lo = std::log(lo);
            hi = std::log(hi);
        }
        b.set_affine(lo, hi, n_bins, /*centered=*/true);
        return b;
    }

    /// The bin for `value`, or -1 if it falls outside the axis.
    inline int bin_of(T value) const {
        if (search_) {
            const int idx = search_bin_idx(value, const_cast<T*>(edges_), n_bins_);
            return (idx >= 0 && idx < n_bins_) ? idx : -1;
        }
        if (degenerate_) return -1;
        double v = static_cast<double>(value);
        if (log_) {
            // log of a non-positive value is not a bin index.
            if (!(v > 0.0)) return -1;
            v = std::log(v);
        }
        const int idx = static_cast<int>(std::floor((v - offset_) * inv_width_));
        return (idx >= 0 && idx < n_bins_) ? idx : -1;
    }

    int n_bins() const { return n_bins_; }
    /// Width of one bin, in the axis's own (possibly logarithmic) units.
    double bin_width() const { return inv_width_ != 0.0 ? 1.0 / inv_width_ : 0.0; }

private:
    HistogramBinning() = default;

    void set_affine(double lo, double hi, int n_bins, bool centered) {
        const double width = (hi - lo) / (static_cast<double>(n_bins) - 1.0);
        if (!(width != 0.0) || !std::isfinite(width)) { degenerate_ = true; return; }
        inv_width_ = 1.0 / width;
        offset_ = centered ? lo - 0.5 * width : lo;
    }

    int n_bins_ = 0;
    const T* edges_ = nullptr;
    double offset_ = 0.0;
    double inv_width_ = 0.0;
    bool log_ = false;
    bool search_ = false;
    bool degenerate_ = false;
};

/// @brief One axis of a Histogram: a name, a range from begin to end and a number of bins.
///
/// In Python the class is doubleAxis (float64 values). Make one with
/// doubleAxis(name, begin, end, n_bins, "lin") and give it to a histogram with
/// doubleHistogram.set_axis(column, axis). getBinIdx(value) tells the bin of a value,
/// getBins(array) copies the bin starts. With "lin" the bins have the width
/// (end - begin) / n_bins and bin i starts at begin + i * width. If begin is above end, the two
/// are swapped. An axis made without arguments, doubleAxis(), is not set up.
/// With "log10" bin i starts at 10 to the power of ln(begin) + i * w with
/// w = (ln(end) - ln(begin)) / n_bins, and the bin of a value is (log10(value) - begin) / w, cut
/// to a whole number: these bins do not divide the range from begin to end.
template<class T>
class HistogramAxis{

private:
    std::string name;
    double begin;
    double end;
    int n_bins;
    double bin_width; // for logarithmic spacing the bin_width in logarithms
    std::vector<T> bin_edges;
    int axis_type;

public:

    /*!
     * Recalculates the bin edges of the axis
    */
    void update(){
        bin_edges.resize(n_bins);
        switch (HistogramAxis::axis_type){
            case 0:
                // linear axis
                bin_width = (end - begin) / n_bins;
                linspace(begin, end, bin_edges.data(), bin_edges.size());
                break;
            case 1:
                // logarithmic axis
                bin_width = (log(end) - log(begin)) / n_bins;
                logspace(begin, end, bin_edges.data(), bin_edges.size());
                break;
        }
    }

    /// @brief Choose how the bins of the axis are spaced.
    ///
    /// The bin starts keep their values until update() computes them again; Histogram::update
    /// does that for its axes.
    /// @param axis_type "lin" or "log10" (see the class description); any other text leaves the
    ///        type as it is
    void setAxisType(const std::string &axis_type) {
        if(axis_type == "log10")
            HistogramAxis::axis_type = 1;
        if(axis_type == "lin")
            HistogramAxis::axis_type = 0;
    }

    /// @brief The number of bins of the axis.
    /// @return number of bins, as given when the axis was made
    int getNumberOfBins(){
        return n_bins;
    }

    /// @brief The bin that a value falls into.
    ///
    /// For a "lin" axis the result is (value - begin) / (bin width), cut towards zero. It is
    /// not limited to the bins of the axis: a value at or above end gives n_bins or more, a
    /// value more than one bin width below begin gives a negative number, and a value up to
    /// one bin width below begin gives 0. For a "log10" axis see the class description.
    /// @param value the value (in the unit of the axis)
    /// @return index of the bin, counted from 0
    int getBinIdx(T value){
        switch (axis_type){
            case 0:
                // linear
                return calc_bin_idx(begin, bin_width, value);
            case 1:
                // logarithm
                return calc_bin_idx(begin, bin_width, std::log10(value));
            default:
                return search_bin_idx(value, bin_edges.data(), bin_edges.size());
        }
    }

    /// @brief The bin starts of the axis as a pointer into the axis (C++).
    ///
    /// In Python this form, getBins() without an argument, returns a raw pointer that cannot
    /// be read as an array; use getBins(array).
    /// @return pointer to getNumberOfBins() bin starts (in the unit of the axis)
    T* getBins(){
        return bin_edges.data();
    }

    /// @brief Copy the bin starts of the axis into an array.
    ///
    /// In Python: getBins(array) with a C-contiguous float64 array, which is filled in place.
    /// The length is not checked: the array must not have more entries than the axis has bins.
    /// @param bin_edges the array that receives the bin starts (in the unit of the axis)
    /// @param n_bins number of entries to copy, at most getNumberOfBins(); in Python taken from
    ///        the array
    void getBins(T* bin_edges, int n_bins){
        for(int i = 0; i < n_bins; i++){
            bin_edges[i] = this->bin_edges[i];
        }
    }

    /// @brief The name of the axis.
    /// @return the label given when the axis was made or set with setName
    const std::string &getName() const {
        return name;
    }

    /// @brief Set the name of the axis. The name is a label only; it changes no bin.
    /// @param name the new label
    void setName(const std::string &name) {
        HistogramAxis::name = name;
    }

    HistogramAxis() = default;
    HistogramAxis(
            std::string name,
            T begin,
            T end,
            int n_bins,
            std::string axis_type
            ){

        // make sure that begin < end
        if(begin > end){
            T temp = begin;
            begin = end;
            end = temp;
        }

        HistogramAxis::begin = begin;
        HistogramAxis::end = end;
        HistogramAxis::n_bins = n_bins;
        HistogramAxis::setAxisType(axis_type);
        HistogramAxis::name = name;
        HistogramAxis::update();
    }
};

#endif //TTTRLIB_HISTOGRAMAXIS_H
