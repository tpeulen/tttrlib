// SPDX-License-Identifier: BSD-3-Clause
#ifndef TTTRLIB_CORRELATORCURVE_H
#define TTTRLIB_CORRELATORCURVE_H

// Validation: A/B-TESTED 2026-08-17 -- the multi-tau axis (step doubling every n_bins) equals the
//   NumPy construction used by the pair-count references; corr / corr_normalized round-trip
//   through the reference checks. test/python/correlator/test_ab_correlator_reference.py.
//   Register: okf/testing/algorithm-validation.md

#include <iostream>
#include <vector>
#include <algorithm>  /* std::max */
#include <cmath> /* pow */
#include <cstdint> // include this header for uint64_t



/// @brief The lag axis of a correlation curve: how many lag times it has, how they are spaced and
/// how long one clock tick is.
///
/// Every CorrelatorCurve has one as its field `settings`. A Correlator fills it: the tick
/// duration when it gets TTTR data, the method when a correlation method is chosen. To change
/// the number of lag times use set_n_bins and set_n_casc of the curve or of the Correlator (in
/// Python the attributes n_bins and n_casc): they compute the lag times again. Writing a field
/// here does not.
struct CorrelationCurveSettings{

    /// Duration of one clock tick of the lag axis (seconds). CorrelatorCurve::get_x_axis
    /// multiplies the lag times by it. A Correlator sets it from the macro time resolution of
    /// its TTTR data, divided by the number of micro time channels when the micro times are
    /// used. Default: 1.0, the lag times are then in clock ticks.
    double macro_time_duration = 1.0;

    /// Number of cascades. From one cascade to the next the spacing of the lag times doubles
    /// (with the method "felekyan" the first two cascades have the same spacing). Default: 25.
    unsigned int n_casc = 25;

    /// Number of lag times in one cascade. Default: 17.
    unsigned int n_bins = 17;

    /// The number of points in a correlation curve
    unsigned int get_ncorr() const{
        return n_casc * n_bins + 1;
    }

    /// Name of the correlation method that the lag times are made for. "felekyan" has lag
    /// times of its own; every other name, and the empty string, gives the multi-tau lag times.
    /// Correlator::set_correlation_method writes it. Default: empty string.
    std::string correlation_method;

};


/// @brief A correlation curve: the lag times, the correlation as counted and the normalized
/// correlation.
///
/// A Correlator owns its curve and fills it. Get it with Correlator.get_curve(), which computes
/// the correlation first when that is needed. get_x_axis() gives the lag times (clock ticks
/// times settings.macro_time_duration; seconds for TTTR data), get_corr() the correlation before
/// normalization and get_corr_normalized() the normalized correlation; all three are arrays
/// of size() values. In Python `curve.x` is get_x_axis() and
/// `curve.y` is get_corr_normalized(). A curve made by itself, CorrelatorCurve(), has no lag
/// times until set_n_bins or set_n_casc is called, and its correlation stays zero.
class CorrelatorCurve{

    friend class Correlator;

private:

    /*!
     *
     * @brief Updates x-axis (correlation bins) to the current parameters
     *
     * Multi-tau axis: tau_0 = 0 and the first cascade is 1 ... n_bins. Cascade i (i >= 1)
     * has the step 2^i and counts its pairs at whole multiples of it:
     * tau_j = (floor(tau_(i n_bins) / 2^i) + m) 2^i for bin m = 1 ... n_bins of the cascade.
     *
     * for n_casc = 3, n_bins = 10 tau_j = [0, 1, 2, ..., 10, 12, 14, ..., 30, 32, 36, ..., 68]
     * (j = 0 ... n_casc * n_bins)
     *
     * The method "felekyan" has an axis of its own: n_bins lags with the step 1, then
     * cascades of n_bins lags with the steps 1, 2, 4, ...
     */
    void update_axis();

protected:

    /// The x-axis (the time axis) of the correlation
    std::vector<unsigned long long> x_axis;

    /// The non-normalized correlation
    std::vector<double> correlation;

    /// The normalized correlation
    std::vector<double> corr_normalized;

    /**
     * @brief Resizes the internal vectors to a specified size.
     *
     * @param n The new size for the vectors.
     */
    void resize(size_t n){
        x_axis.resize(n);
        correlation.resize(n);
        corr_normalized.resize(n);
    }

    /**
     * @brief Clear the correlation values.
     *
     * This method sets all values in the correlation vector to zero, effectively
     * resetting the correlation curve. After calling this method, the correlation
     * curve will be empty.
     *
     * Example Usage:
     * @code
     *   // Clear the correlation values
     *   correlatorCurve.clear();
     * @endcode
     */
    void clear(){
        std::fill(correlation.begin(), correlation.end(), 0.0);
    }

    /*!
     * @brief Replace the lag axis and empty the curve.
     *
     * Correlator::set_x_axis is the way in: it checks the method and the lags
     * and has the curve computed again.
     *
     * @param[in] input Lags in clock ticks.
     */
    void set_x_axis(std::vector<long long unsigned int> input);

public:

    /// Stores the settings of the correlation curve, i.e., the number of correlation bins
    CorrelationCurveSettings settings;

    /**
     * @brief Get the size of the correlation curve.
     *
     * This method returns the size of the correlation curve, which corresponds
     * to the number of elements in the x-axis and correlation vectors.
     *
     * @return The size of the correlation curve.
     *
     * Example Usage:
     * @code
     *   // Get the size of the correlation curve
     *   size_t curveSize = correlatorCurve.size();
     * @endcode
     */
    size_t size(){
        return x_axis.size();
    }

    /**
     * @brief Get the x-axis of the correlation.
     *
     * This method retrieves the x-axis (time axis) of the correlation curve.
     *
     * @param[out] output A pointer to an array that will contain the x-axis.
     * @param[out] n_output A pointer to an integer that will contain the
     * number of elements in the x-axis.
     */
    void get_x_axis(double **output, int *n_output);

    /*!
     * @brief Set the number of equally spaced correlation channels per block.
     *
     * This method updates the number of bins in the correlation curve. The number
     * of bins is set to the maximum of the specified value and 1. After updating
     * the settings, the x-axis (correlation bins) is also updated accordingly.
     *
     * @param[in] v The number of equally spaced correlation channels per block.
     */
    void set_n_bins(int v) {
        settings.n_bins = std::max(1, v);
        update_axis();
    }

    /*!
     * @brief Get the number of equally spaced correlation channels per block.
     *
     * This method retrieves the number of bins in the correlation curve.
     *
     * @return The number of equally spaced correlation channels per block.
     */
    unsigned int get_n_bins() {
        return settings.n_bins;
    }

    /*!
     * @brief Set the number of cascades (blocks) in the correlation curve and update the correlation axis.
     *
     * This method sets the number of cascades (blocks) in the correlation curve and ensures it is at least 1.
     * It then updates the correlation axis accordingly.
     *
     * @param[in] v The desired number of cascades.
     */
    void set_n_casc(int v) {
        settings.n_casc = std::max(1, v);
        update_axis();
    }

    /*!
     * @brief Get the number of cascades (blocks) in the correlation curve.
     *
     * This method returns the current number of cascades (blocks) in the correlation curve.
     *
     * @return The number of cascades.
     */
    unsigned int get_n_casc() const {
        return settings.n_casc;
    }

    /*!
     * @brief Get the non-normalized correlation values.
     *
     * @param[out] output A pointer to an array that will contain the non-normalized correlation values.
     * @param[out] n_output A pointer to an integer that will contain the number of elements in the correlation array.
     */
    void get_corr(double** output, int* n_output);

    /*!
     * @brief Get the normalized correlation values.
     *
     * @param[out] output A pointer to an array that will contain the normalized correlation values.
     * @param[out] n_output A pointer to an integer that will contain the number of elements in the normalized correlation array.
     */
    void get_corr_normalized(double** output, int* n_output);

};


#endif //TTTRLIB_CORRELATORCURVE_H
