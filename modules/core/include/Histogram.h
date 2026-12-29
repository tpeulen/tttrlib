// SPDX-License-Identifier: BSD-3-Clause
#ifndef TTTRLIB_HISTOGRAM_H
#define TTTRLIB_HISTOGRAM_H

// Validation: A/B-TESTED 2026-08-17 -- histogram1D_double/int lin and log10 axes vs np.histogram (exact away from
//   edges, on-edge FP round-off <= 1 count), range forms vs make_bin_edges +
//   numpy, bincount1D vs np.bincount (harness; no usable Python binding); the
//   2-D functions bin for bin vs np.histogram2d in test/python/test_histogram2d.py.
//   The 'search' axis (any axis_type other than lin/log10) fills [e_i, e_{i+1}) with a closed
//   last edge, as numpy does. test/python/test_ab_core_reference.py.
//   Register: okf/testing/algorithm-validation.md

#include <algorithm>
#include <vector>   
#include <cstdio>
#include <cstdlib>
#include <string.h>
#include <string>

#include <map>
#include <cmath>

#include "HistogramAxis.h"
#include "Threads.h"

#include <atomic>
#include <thread>

/*!
 * Point count above which a histogram fill is worth threading.
 *
 * Below it the private per-thread buffers and the reduction cost more than the
 * fill saves. The figure is not tuned to a machine -- it is the order of
 * magnitude at which the fill stops being dominated by setup, and it matches
 * where boost-histogram's own users switch their `threads=` argument on.
 */
#ifndef TTTRLIB_HIST_PARALLEL_MIN_POINTS
#define TTTRLIB_HIST_PARALLEL_MIN_POINTS 200000
#endif

/*!
 * Largest histogram, in bins, that is filled with private per-thread buffers.
 *
 * Threading a fill costs one full copy of the histogram per thread. At 4M bins
 * and 8 threads that is 256 MB of scratch to save a few milliseconds, so past
 * this the fill stays serial -- which is also where the fill is memory-bound
 * anyway and threads buy least.
 */
#ifndef TTTRLIB_HIST_PARALLEL_MAX_BINS
#define TTTRLIB_HIST_PARALLEL_MAX_BINS 4194304
#endif


/*!
 * Total size of the private per-thread histograms, in bytes.
 *
 * This strategy -- a private copy per thread, summed at the end -- is the right
 * one while the copies stay small: the scatter parallelises perfectly and each
 * thread's copy is cache-resident. It stops being right when they do not.
 * boost-histogram never replicates at all; it batches 16384 points, computes
 * their bin indices in parallel, and scatters into ONE shared histogram
 * serially (see detail/fill_n.hpp, "Parallelization options" B). That costs a
 * serial scatter but no scratch, and it is why boost wins on a 1024x1024
 * histogram, where eight private copies are 64 MB.
 *
 * Rather than carry two fill strategies, the number of copies is bounded. Past
 * the budget the extra threads were not buying anything anyway: measured on an
 * 8-core Apple part, a 1024x1024 fill of ten million points took 31 ms with
 * four threads and 35 ms with eight.
 */
#ifndef TTTRLIB_HIST_PARALLEL_BUDGET_BYTES
#define TTTRLIB_HIST_PARALLEL_BUDGET_BYTES (32 << 20)
#endif


/*!
 * True when private per-thread copies would exceed the scratch budget, so the
 * partitioned strategy should be used instead. See histogram_partitioned_fill.
 */
inline bool histogram_should_partition(long long n_bins, unsigned n_threads) {
    if (n_threads < 2) return false;
    const long long scratch =
            (n_threads - 1) * n_bins * static_cast<long long>(sizeof(double));
    return scratch > TTTRLIB_HIST_PARALLEL_BUDGET_BYTES;
}


/*!
 * \brief How many threads to fill with, or 1 to stay on the serial path.
 *
 * \param n_requested 0 to decide from the data, 1 to force serial, or an
 *        explicit count. A caller that already knows how much of the machine it
 *        may use -- a GUI keeping a core free for the interface, a fit running
 *        histograms inside an outer parallel loop -- knows better than a
 *        heuristic here, and nesting two thread pools is worse than either.
 */
inline unsigned histogram_fill_threads(long long n_points, long long n_bins,
                                       int n_requested = 0) {
    if (n_requested == 1) return 1;
    if (n_requested > 1) return tttrlib::usable_threads(static_cast<unsigned>(n_requested));
    if (n_points < TTTRLIB_HIST_PARALLEL_MIN_POINTS) return 1;
    if (n_bins > TTTRLIB_HIST_PARALLEL_MAX_BINS) return 1;
    unsigned hw = std::thread::hardware_concurrency();
    if (hw < 2) return 1;
    // One chunk per thread, but never so many that a chunk is trivial.
    const long long max_useful = n_points / (TTTRLIB_HIST_PARALLEL_MIN_POINTS / 4);
    if (max_useful < 2) return 1;
    // No cap by histogram size: a histogram too large to replicate is filled by
    // partitioning instead of by fewer threads. See histogram_should_partition.
    (void) n_bins;
    const long long n = std::min<long long>(hw, max_useful);
    return n < 2 ? 1 : static_cast<unsigned>(n);
}


/*!
 * Fill `hist` by running `fill_chunk(begin, end, local)` on each of several
 * ranges in parallel, each into its own private histogram, then summing.
 *
 * Private buffers rather than atomics: the whole reason a fill is fast is that
 * the inner loop is a multiply and an add, and an atomic on every point undoes
 * exactly that.
 */
/*!
 * Points per unit of work handed to a thread.
 *
 * Small enough that a slow core cannot hold up the join by much, large enough
 * that claiming one is not the cost. See histogram_parallel_fill.
 */
#ifndef TTTRLIB_HIST_CHUNK_POINTS
#define TTTRLIB_HIST_CHUNK_POINTS 65536
#endif


/// Run `body(t)` on `n_threads` threads, t in [0, n_threads), and join.
template<typename Fn>
inline void histogram_run_threads(unsigned n_threads, Fn body) {
    std::vector<std::thread> workers;
    workers.reserve(n_threads - 1);
    for (unsigned t = 1; t < n_threads; t++) workers.emplace_back([&, t] { body(t); });
    body(0);
    for (auto& w : workers) w.join();
}


/*!
 * \brief Fill a LARGE histogram in parallel without replicating it.
 *
 * The private-copy strategy below is the right one while the copies stay
 * cache-resident, and the wrong one when they do not: eight private copies of a
 * 1024x1024 histogram are 64 MB, and obtaining, zeroing and summing them costs
 * more than the threading saves.
 *
 * boost-histogram's answer is to not replicate at all -- batch the points,
 * compute their bin indices in parallel, and scatter into one shared histogram
 * SERIALLY (detail/fill_n.hpp, "Parallelization options" B). That removes the
 * scratch but leaves the scatter, which is the expensive half, on one thread.
 *
 * The same file describes a better option C and does not implement it: partition
 * the indices so that each thread owns a disjoint set of bins, and then the
 * scatter parallelises with no synchronisation at all, because two threads can
 * never touch the same cell. That is what this does. Each thread's share of the
 * histogram is n_cells/n_threads, so for the sizes where replication fails the
 * scatter target is back to being cache-resident -- which is the whole reason
 * replication worked in the first place.
 *
 * The cost is that every point is written once more and read once more, to get
 * it into its owner's bucket. That is streaming traffic, and it buys turning a
 * cache-missing scatter into a cache-hitting one.
 *
 * \param cell_of maps a point index to a flat cell index, or -1 to drop it
 */
template<typename WeightFn, typename CellFn>
inline void histogram_partitioned_fill(
        double* hist, int n_cells, long long n_points, unsigned n_threads,
        WeightFn weight_of, bool use_weights, CellFn cell_of) {
    const unsigned owners = n_threads;
    const long long cells_per_owner =
            (static_cast<long long>(n_cells) + owners - 1) / owners;

    // Buckets are reused across batches, so the allocation happens once.
    std::vector<std::vector<int>> bucket_cells(
            static_cast<std::size_t>(n_threads) * owners);
    std::vector<std::vector<double>> bucket_weights(
            use_weights ? static_cast<std::size_t>(n_threads) * owners : 0);

    // Batched so the buckets stay bounded regardless of how many points there
    // are: a hundred million points would otherwise mean 400 MB of indices.
    const long long batch = 1LL << 22;
    for (long long start = 0; start < n_points; start += batch) {
        const long long stop = std::min(start + batch, n_points);
        const long long n = stop - start;

        histogram_run_threads(n_threads, [&](unsigned t) {
            for (unsigned o = 0; o < owners; o++) {
                const std::size_t k = static_cast<std::size_t>(t) * owners + o;
                bucket_cells[k].clear();
                if (use_weights) bucket_weights[k].clear();
            }
            // Hoisted: the bucket vectors for THIS thread are contiguous, so
            // the inner loop indexes an array rather than walking back into the
            // outer vector every point.
            std::vector<int>* my_cells = &bucket_cells[static_cast<std::size_t>(t) * owners];
            std::vector<double>* my_weights =
                    use_weights ? &bucket_weights[static_cast<std::size_t>(t) * owners] : nullptr;
            const long long a = start + (n * t) / n_threads;
            const long long b = start + (n * (t + 1)) / n_threads;
            for (long long i = a; i < b; i++) {
                const int c = cell_of(i);
                if (c < 0) continue;
                // Integer division, measured against a reciprocal multiply and
                // found no slower -- the loop is bound by the memory it touches,
                // not by this.
                unsigned o = static_cast<unsigned>(c / cells_per_owner);
                if (o >= owners) o = owners - 1;
                my_cells[o].push_back(c);
                if (use_weights) my_weights[o].push_back(weight_of(i));
            }
        });

        // Owner o writes only cells in its own range, so no two threads ever
        // touch the same cell and no synchronisation is needed.
        histogram_run_threads(n_threads, [&](unsigned o) {
            for (unsigned t = 0; t < n_threads; t++) {
                const std::size_t k = static_cast<std::size_t>(t) * owners + o;
                const std::vector<int>& cs = bucket_cells[k];
                if (use_weights) {
                    const std::vector<double>& ws = bucket_weights[k];
                    for (std::size_t j = 0; j < cs.size(); j++) hist[cs[j]] += ws[j];
                } else {
                    for (std::size_t j = 0; j < cs.size(); j++) hist[cs[j]] += 1.0;
                }
            }
        });
    }
}


/*!
 * Fill `hist` by running `fill_chunk(begin, end, out)` over the data in
 * parallel, each thread into its own private histogram, then summing.
 *
 * Private buffers rather than atomics: the whole reason a fill is fast is that
 * the inner loop is a multiply and an add, and an atomic on every point undoes
 * exactly that.
 *
 * Work is claimed from a shared counter rather than split into one equal chunk
 * per thread. Equal chunks assume equal cores, and on a machine with
 * performance and efficiency cores -- every recent laptop -- they are not:
 * every thread waits for the slowest, so the fill runs at efficiency-core
 * speed. Measured on an 8-core Apple part, a 512x512 fill of ten million points
 * took 10.9 ms with eight equal chunks and 8.3 ms with six, because two threads
 * fewer meant two efficiency cores fewer. Claiming chunks dynamically gets the
 * six-thread number out of eight threads without anybody tuning a constant, and
 * it degrades gracefully when the machine is busy with something else.
 */
template<typename Fn>
inline void histogram_parallel_fill(double* hist, int n_cells,
                                    long long n_points, unsigned n_threads,
                                    Fn fill_chunk) {
    // One allocation for all the private copies, not one per thread. At a
    // 512x512 histogram and eight threads this is 16 MB of scratch, and the
    // cost of obtaining and zeroing it is a measurable part of the fill.
    //
    // The first worker writes straight into the caller's histogram: nothing
    // else touches it until the joins, it already holds the right starting
    // values, and it saves both a copy's worth of zeroing and a whole pass of
    // the reduction.
    const unsigned n_private = n_threads - 1;
    std::vector<double> scratch(static_cast<std::size_t>(n_private) * n_cells, 0.0);
    auto partial = [&](unsigned t) {
        return t == 0 ? hist : scratch.data() + static_cast<std::size_t>(t - 1) * n_cells;
    };

    std::atomic<long long> next_chunk{0};
    const long long chunk = TTTRLIB_HIST_CHUNK_POINTS;
    auto worker = [&](unsigned t) {
        double* out = partial(t);
        for (;;) {
            const long long begin = next_chunk.fetch_add(chunk, std::memory_order_relaxed);
            if (begin >= n_points) break;
            fill_chunk(begin, std::min(begin + chunk, n_points), out);
        }
    };

    std::vector<std::thread> workers;
    workers.reserve(n_threads - 1);
    for (unsigned t = 1; t < n_threads; t++) {
        workers.emplace_back([&, t] { worker(t); });
    }
    worker(0);
    for (auto& w : workers) w.join();
    if (n_private == 0) return;

    // Reduce in parallel too, by bin range rather than by thread. For a large
    // 2D histogram this is not a rounding error: eight private copies of a
    // 512x512 histogram is 16 MB to walk, and doing it on one thread cost more
    // than the threaded fill saved. Each range is written by exactly one
    // thread, so no locking.
    auto reduce_range = [&](int begin, int end) {
        for (unsigned t = 0; t < n_private; t++) {
            const double* src = scratch.data() + static_cast<std::size_t>(t) * n_cells;
            for (int b = begin; b < end; b++) hist[b] += src[b];
        }
    };
    workers.clear();
    const int cell_chunk = (n_cells + static_cast<int>(n_threads) - 1) /
                           static_cast<int>(n_threads);
    for (unsigned t = 0; t + 1 < n_threads; t++) {
        const int begin = static_cast<int>(t) * cell_chunk;
        const int end = std::min(begin + cell_chunk, n_cells);
        if (begin >= end) continue;
        workers.emplace_back([&, begin, end] { reduce_range(begin, end); });
    }
    const int last = static_cast<int>(n_threads - 1) * cell_chunk;
    if (last < n_cells) reduce_range(last, n_cells);
    for (auto& w : workers) w.join();
}


/// @brief A histogram over one or more axes, counted from a table of values with one row per point.
///
/// In Python the class is doubleHistogram: values and counts are float64. Make one with
/// doubleHistogram(), give every column of the table an axis with
/// set_axis(column, name, begin, end, n_bins, "lin"), count with update(data), where data has
/// the shape (points, axes), and read the counts with get_histogram(). Every update() starts
/// from zero. A point is counted only when it is inside every axis; a value up to one bin width
/// below the begin of a "lin" axis counts as inside and falls into the first bin.
template<class T>
class Histogram {

private:

    std::map<size_t , HistogramAxis<T>> axes;

    T* histogram = nullptr; // A 1D array of that contains the histogram
    int number_of_axis = 0;
    int n_total_bins = 0;
    size_t getAxisDimensions(){
        return axes.size();
    }

public:

    /// @brief Count the rows of a table into the histogram, starting from zero.
    ///
    /// Each row is one point; the value in a column is binned by the axis set for that column.
    /// The table must have exactly one column per axis, and the axes must be set for the columns
    /// 0, 1, 2, ...: the value of a point is read at row * (number of axes) + column. The bin
    /// edges of all axes are computed again before counting. In Python the call is update(data)
    /// with a float64 array of shape (points, axes).
    /// @param data the table of values, row after row (each column in the unit of its axis)
    /// @param n_rows_data number of points (rows); in Python taken from the array
    /// @param n_cols_data number of columns; in Python taken from the array; not used
    void update(T *data, int n_rows_data, int n_cols_data){
        int axis_index;
        int global_bin_idx;
        int global_bin_offset;
        int n_axis;
        int current_bin_idx, current_n_bins;
        HistogramAxis<T> *current_axis;
        T data_value;

        // update the axes
        for(const auto& p : axes){
            axes[p.first].update();
        }

        // initialize a new empty histogram
        // clear the memory of the old histogram
        if (histogram != nullptr) {
            free(histogram);
        }
        // 1. count the total number of bins
        n_total_bins = 1;
        n_axis = 0;
        for(const auto& p : axes){
            axis_index = p.first;
            n_axis += 1;
            n_total_bins *= axes[axis_index].getNumberOfBins();
        }
        // 2. fill the histogram with zeros
        histogram = (T*) malloc(sizeof(T) * (n_total_bins));
        for(global_bin_idx=0; global_bin_idx < n_total_bins; global_bin_idx++){
            histogram[global_bin_idx] = 0.0;
        }

        // Fill the histogram
        // Very instructive for multi-dimensional array indexing
        // https://eli.thegreenplace.net/2015/memory-layout-of-multi-dimensional-arrays/
        bool is_inside;
        for(int i_row=0; i_row<n_rows_data; i_row++){
            // in this loop the position within the 1D array is calculated
            global_bin_offset = 0;
            is_inside = true;
            for(const auto& p : axes){
                axis_index = p.first;
                current_axis = &axes[axis_index];

                data_value = data[i_row*n_axis + axis_index];
                current_bin_idx = current_axis->getBinIdx(data_value);
                current_n_bins = current_axis->getNumberOfBins();

                if( (current_bin_idx < 0) || (current_bin_idx >= current_n_bins) ){
                    is_inside = false;
                    break;
                }
                global_bin_offset = current_bin_idx + current_n_bins * global_bin_offset;
            }
            if(is_inside){
                histogram[global_bin_offset] += 1.0;
            }
        }
    }

    /// @brief The counts of the last update().
    ///
    /// In Python the call takes no argument and returns a new float64 array with one count per
    /// bin: (bins of axis 0) * (bins of axis 1) * ... values. The array is flat and the last
    /// axis runs fastest, so reshape(bins of axis 0, bins of axis 1, ...) gives the counts by
    /// axis. Before the first update() there are no counts, and in Python the call raises an
    /// error.
    /// @param hist (C++) receives a copy of the counts, made with malloc; the caller frees it.
    ///        Before the first update() it receives a null pointer
    /// @param dim (C++) receives the number of bins; 0 before the first update()
    /// @return in Python: array of counts, one per bin
    void get_histogram(T** hist, int* dim){
        if (histogram == nullptr || n_total_bins <= 0) {
            *hist = nullptr;
            *dim = 0;
            return;
        }
        // Allocate a copy using malloc() so Python can safely free() it
        // This aligns with SWIG's ARGOUTVIEWM_ARRAY1 typemap
        *hist = (T*) malloc(sizeof(T) * n_total_bins);
        if (*hist != nullptr) {
            memcpy(*hist, histogram, sizeof(T) * n_total_bins);
        }
        *dim = n_total_bins;
    }

    /// @brief Set the axis that bins one column of the table, from an axis object.
    ///
    /// The axis replaces the one the column had. The counts change with the next update().
    /// @param data_column index of the column of the table (starts at 0)
    /// @param new_axis the axis; the histogram keeps a copy
    void set_axis(size_t data_column, HistogramAxis<T> &new_axis){
        axes[data_column] = new_axis;
    }

    /// @brief Set the axis that bins one column of the table, from its range and number of bins.
    ///
    /// The axis replaces the one the column had. The counts change with the next update().
    /// @param data_column index of the column of the table (starts at 0)
    /// @param name label of the axis
    /// @param begin lower end of the axis (in the unit of the column); if begin is above end,
    ///        the two are swapped
    /// @param end upper end of the axis (in the unit of the column)
    /// @param n_bins number of bins
    /// @param axis_type "lin" for bins of equal width, or "log10"; see HistogramAxis for what
    ///        "log10" computes
    void set_axis(
            size_t data_column,
            std::string name,
            T begin, T end, int n_bins,
            std::string axis_type
            ){
        HistogramAxis<T> new_axis(name, begin, end, n_bins, axis_type);
        set_axis(data_column, new_axis);
    }

    /// @brief A copy of the axis that bins one column of the table.
    ///
    /// Reading an axis does not change the histogram. For a column without an axis the call
    /// returns an axis that is not set up, and adds none. The method is const on purpose: a
    /// lookup with `axes[axis_index]` adds an axis for a column that has none, and the next
    /// update() then counts with one axis more.
    /// @param axis_index index of the column of the table (starts at 0)
    /// @return the axis of the column (in Python a doubleAxis); a change of the returned axis
    ///         does not reach the histogram, give it back with set_axis
    HistogramAxis<T> get_axis(size_t axis_index) const {
        const auto it = axes.find(axis_index);
        return it != axes.end() ? it->second : HistogramAxis<T>();
    }

    Histogram() = default;

    virtual ~Histogram() {
        if (histogram != nullptr) {
            free(histogram);
            histogram = nullptr;
        }
    }

};


/// @brief Count how often each whole number occurs in an array.
///
/// For every value v of `data` with 0 <= v < n_bins the entry bins[v] is raised by one. Other
/// values are skipped. The counts are added to what `bins` holds: start with zeros for a plain
/// count. In Python the call is bincount1D(bincount_data, bincount_out) with two int32 arrays;
/// the second is changed in place.
/// @param data the values to count
/// @param n_data number of values; in Python taken from the array
/// @param bins the counts, entry v for the value v; added to, not cleared
/// @param n_bins number of entries of bins; in Python taken from the array
void bincount1D(int *data, int n_data, int *bins, int n_bins);


/// @brief Count values into the bins of one axis, or add a weight per value.
///
/// The counts are added to `hist`, which is not cleared first. With the axis_type "lin" or
/// "log10" only the first and the last entry of bin_edges are used: the axis has n_bins bins of
/// equal width, bin i starts at first + i * (last - first) / (n_bins - 1), and the last bin
/// starts at the last entry. For "log10" the same holds for the logarithm of the values, and
/// values that are not above zero are skipped. With any other axis_type the entries are searched:
/// they are the edges of n_bins - 1 bins, bin i is [bin_edges[i], bin_edges[i+1]), and the last
/// bin includes its upper edge. Values outside the axis are skipped.
/// In Python the functions are histogram1D_double (float64 values and edges) and histogram1D_int
/// (int32 values and edges), called as histogram1D_double(data, weights, bin_edges, hist,
/// axis_type, use_weights): the lengths come from the arrays. `hist` must be a C-contiguous
/// float64 array, it is changed in place; a list or an array of another type is copied first
/// and the counts are lost.
/// @param data the values (in the unit of the axis)
/// @param n_data number of values
/// @param weights one weight per value. Read only when use_weights is true; it must then have
///        at least n_data entries
/// @param n_weights number of weights; not checked
/// @param bin_edges bin starts or bin edges in ascending order (in the unit of the values)
/// @param n_bins number of entries of bin_edges, at least 2
/// @param hist the counts or summed weights, one entry per bin; added to
/// @param n_hist number of entries of hist; bins beyond it are not filled
/// @param axis_type "lin", "log10", or any other text for edges that are searched
/// @param use_weights if true, weights[i] is added for value i; if false, 1 is added
/// @param n_threads_requested 0: the function decides (more than one thread from 200000 values
///        on); 1: one thread; a larger number: that many threads
template<typename T>
void histogram1D(
        T *data, int n_data,
        double *weights, int n_weights,
        T *bin_edges, int n_bins,
        double *hist, int n_hist,
        const char *axis_type,
        bool use_weights,
        int n_threads_requested = 0
) {
    // The axis is worked out once here rather than per value. It used to be per
    // value, which meant two std::log10 calls on the same two constants for
    // every photon binned.
    //
    // The bound is also now `< n_bins` rather than `<= n_bins`. It was a heap
    // buffer overflow: a value one bin past the top edge produced index n_bins,
    // and callers size `hist` to exactly n_bins.
    const HistogramBinning<T> axis(bin_edges, n_bins, axis_type);
    const int limit = std::min(n_bins, n_hist);
    if (limit <= 0) return;

    const unsigned n_threads = histogram_fill_threads(n_data, limit, n_threads_requested);
    auto fill_chunk = [&](long long begin, long long end, double* out) {
        for (long long i = begin; i < end; i++) {
            const int bin_idx = axis.bin_of(data[i]);
            if (bin_idx >= 0 && bin_idx < limit) {
                out[bin_idx] += (use_weights) ? weights[i] : 1;
            }
        }
    };
    if (n_threads > 1) {
        if (histogram_should_partition(limit, n_threads)) {
            histogram_partitioned_fill(
                    hist, limit, n_data, n_threads,
                    [weights](long long i) { return weights[i]; }, use_weights,
                    [&](long long i) { return axis.bin_of(data[i]); });
        } else {
            histogram_parallel_fill(hist, limit, n_data, n_threads, fill_chunk);
        }
        return;
    }

    for (int i = 0; i < n_data; i++) {
        const int bin_idx = axis.bin_of(data[i]);
        if (bin_idx >= 0 && bin_idx < limit) {
            hist[bin_idx] += (use_weights) ? weights[i] : 1;
        }
    }
}


/// @brief Count pairs of values into the bins of two axes, or add a weight per pair.
///
/// Each axis is binned as in histogram1D; the two axes may have different numbers of bins and
/// different axis types, so one can be linear and the other logarithmic. The counts are added
/// to `hist`, which is not cleared first: entry i * n_bins_y + j holds x bin i and y bin j, so
/// in Python hist.reshape(n_bins_x, n_bins_y) gives the counts by axis. A pair is skipped when
/// one of its two values is outside its axis; it is not put into a bin at the border. Only as
/// many pairs are read as the shorter of the two data arrays has. Nothing is counted when
/// hist has fewer than n_bins_x * n_bins_y entries.
/// In Python the functions are histogram2D_double (float64 values and edges) and
/// histogram2D_int (int32 values and edges), called as histogram2D_double(data_x, data_y,
/// weights, bin_edges_x, bin_edges_y, hist, axis_type_x, axis_type_y, use_weights): the lengths
/// come from the arrays. `hist` must be a C-contiguous float64 array, it is changed in place; a
/// list or an array of another type is copied first and the counts are lost.
/// @tparam T type of the values and of the bin edges
/// @param data_x first value of each pair (in the unit of the x axis)
/// @param n_data_x number of x values
/// @param data_y second value of each pair (in the unit of the y axis)
/// @param n_data_y number of y values
/// @param weights one weight per pair; read only when use_weights is true
/// @param n_weights number of weights. With fewer weights than pairs, a pair without a weight
///        counts as 1; when a large histogram is filled with threads, all pairs then count as 1
/// @param bin_edges_x bin starts or bin edges of the x axis in ascending order
/// @param n_bins_x number of entries of bin_edges_x
/// @param bin_edges_y bin starts or bin edges of the y axis in ascending order
/// @param n_bins_y number of entries of bin_edges_y
/// @param hist the counts or summed weights, n_bins_x * n_bins_y entries; added to
/// @param n_hist number of entries of hist
/// @param axis_type_x "lin", "log10", or any other text for edges that are searched
/// @param axis_type_y the same for the y axis
/// @param use_weights if true, weights[i] is added for pair i; if false, 1 is added
/// @param n_threads_requested 0: the function decides (more than one thread from 200000 pairs
///        on); 1: one thread; a larger number: that many threads
template<typename T>
void histogram2D(
        T *data_x, int n_data_x,
        T *data_y, int n_data_y,
        double *weights, int n_weights,
        T *bin_edges_x, int n_bins_x,
        T *bin_edges_y, int n_bins_y,
        double *hist, int n_hist,
        const char *axis_type_x,
        const char *axis_type_y,
        bool use_weights,
        int n_threads_requested = 0
) {
    // A shorter y array would otherwise be read past its end for every pair
    // beyond it -- silently, and with plausible-looking output.
    const int n = std::min(n_data_x, n_data_y);
    if (n_hist < n_bins_x * n_bins_y) return;

    const HistogramBinning<T> ax(bin_edges_x, n_bins_x, axis_type_x);
    const HistogramBinning<T> ay(bin_edges_y, n_bins_y, axis_type_y);
    const int n_cells = n_bins_x * n_bins_y;

    const unsigned n_threads = histogram_fill_threads(n, n_cells, n_threads_requested);
    auto fill_chunk = [&](long long begin, long long end, double* out) {
        for (long long i = begin; i < end; i++) {
            const int ix = ax.bin_of(data_x[i]);
            if (ix < 0) continue;
            const int iy = ay.bin_of(data_y[i]);
            if (iy < 0) continue;
            out[ix * n_bins_y + iy] +=
                    (use_weights && i < n_weights) ? weights[i] : 1;
        }
    };
    if (n_threads > 1) {
        if (histogram_should_partition(n_cells, n_threads)) {
            histogram_partitioned_fill(
                    hist, n_cells, n, n_threads,
                    [weights](long long i) { return weights[i]; },
                    use_weights && n_weights >= n,
                    [&](long long i) {
                        const int ix = ax.bin_of(data_x[i]);
                        if (ix < 0) return -1;
                        const int iy = ay.bin_of(data_y[i]);
                        if (iy < 0) return -1;
                        return ix * n_bins_y + iy;
                    });
        } else {
            histogram_parallel_fill(hist, n_cells, n, n_threads, fill_chunk);
        }
        return;
    }

    for (int i = 0; i < n; i++) {
        const int ix = ax.bin_of(data_x[i]);
        if (ix < 0) continue;
        const int iy = ay.bin_of(data_y[i]);
        if (iy < 0) continue;
        hist[ix * n_bins_y + iy] +=
                (use_weights && i < n_weights) ? weights[i] : 1;
    }
}



/// @brief histogram1D for bins given by a range: n_bins bins of equal width, the first starts
/// at lo and the last starts at hi.
///
/// No array of bin edges is needed. Bin i starts at lo + i * (hi - lo) / (n_bins - 1); with
/// log = true the same holds for the logarithm of the values. These are the bins histogram1D
/// makes from the n_bins entries that make_bin_edges writes for the same lo and hi, so the two
/// forms can be mixed. The counts are added to `hist`, which is not cleared first.
/// In Python: histogram1D_range_double(data, weights, lo, hi, n_bins, hist, log, use_weights)
/// with float64 arrays. `hist` must be a C-contiguous float64 array, it is changed in place; a
/// list or an array of another type is copied first and the counts are lost.
/// @param data the values
/// @param n_data number of values
/// @param weights one weight per value. Read only when use_weights is true; it must then have
///        at least n_data entries
/// @param n_weights number of weights; not checked
/// @param lo start of the first bin (in the unit of the values)
/// @param hi start of the last bin (in the unit of the values)
/// @param n_bins number of bins, at least 2
/// @param hist the counts or summed weights, one entry per bin; added to
/// @param n_hist number of entries of hist; bins beyond it are not filled
/// @param log if true, the bins have equal width in the logarithm; lo and hi must be above zero
/// @param use_weights if true, weights[i] is added for value i; if false, 1 is added
/// @param n_threads_requested 0: the function decides (more than one thread from 200000 values
///        on); 1: one thread; a larger number: that many threads
template<typename T>
void histogram1D_range(
        T *data, int n_data,
        double *weights, int n_weights,
        double lo, double hi, int n_bins,
        double *hist, int n_hist,
        bool log,
        bool use_weights,
        int n_threads_requested = 0
) {
    std::vector<T> edges(n_bins > 0 ? n_bins : 0);
    make_bin_edges(edges.data(), n_bins, lo, hi, log);
    histogram1D(data, n_data, weights, n_weights, edges.data(), n_bins,
                hist, n_hist, log ? "log10" : "lin", use_weights,
                n_threads_requested);
}


/// @brief histogram2D for bins given by two ranges: on each axis bins of equal width, the first
/// starts at lo and the last starts at hi.
///
/// No arrays of bin edges are needed. On the x axis bin i starts at
/// lo_x + i * (hi_x - lo_x) / (n_bins_x - 1), with log_x = true the same holds for the logarithm
/// of the values; the y axis likewise. The counts are added to `hist`, which is not cleared
/// first: entry i * n_bins_y + j holds x bin i and y bin j. A pair with a value outside its
/// axis is skipped. Nothing is counted when hist has fewer than n_bins_x * n_bins_y entries.
/// In Python: histogram2D_range_double(data_x, data_y, weights, lo_x, hi_x, n_bins_x, lo_y,
/// hi_y, n_bins_y, hist, log_x, log_y, use_weights) with float64 arrays. `hist` must be a
/// C-contiguous float64 array, it is changed in place; a list or an array of another type is
/// copied first and the counts are lost.
/// @param data_x first value of each pair
/// @param n_data_x number of x values
/// @param data_y second value of each pair
/// @param n_data_y number of y values; only as many pairs are read as the shorter array has
/// @param weights one weight per pair; read only when use_weights is true
/// @param n_weights number of weights; see histogram2D for fewer weights than pairs
/// @param lo_x start of the first x bin (in the unit of data_x)
/// @param hi_x start of the last x bin (in the unit of data_x)
/// @param n_bins_x number of x bins, at least 2
/// @param lo_y start of the first y bin (in the unit of data_y)
/// @param hi_y start of the last y bin (in the unit of data_y)
/// @param n_bins_y number of y bins, at least 2
/// @param hist the counts or summed weights, n_bins_x * n_bins_y entries; added to
/// @param n_hist number of entries of hist
/// @param log_x if true, the x bins have equal width in the logarithm; lo_x and hi_x must be
///        above zero
/// @param log_y the same for the y axis
/// @param use_weights if true, weights[i] is added for pair i; if false, 1 is added
/// @param n_threads_requested 0: the function decides (more than one thread from 200000 pairs
///        on); 1: one thread; a larger number: that many threads
template<typename T>
void histogram2D_range(
        T *data_x, int n_data_x,
        T *data_y, int n_data_y,
        double *weights, int n_weights,
        double lo_x, double hi_x, int n_bins_x,
        double lo_y, double hi_y, int n_bins_y,
        double *hist, int n_hist,
        bool log_x, bool log_y,
        bool use_weights,
        int n_threads_requested = 0
) {
    std::vector<T> ex(n_bins_x > 0 ? n_bins_x : 0);
    std::vector<T> ey(n_bins_y > 0 ? n_bins_y : 0);
    make_bin_edges(ex.data(), n_bins_x, lo_x, hi_x, log_x);
    make_bin_edges(ey.data(), n_bins_y, lo_y, hi_y, log_y);
    histogram2D(data_x, n_data_x, data_y, n_data_y, weights, n_weights,
                ex.data(), n_bins_x, ey.data(), n_bins_y, hist, n_hist,
                log_x ? "log10" : "lin", log_y ? "log10" : "lin",
                use_weights, n_threads_requested);
}


#endif //TTTRLIB_HISTOGRAM_H
