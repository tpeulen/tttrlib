// SPDX-License-Identifier: BSD-3-Clause
#ifndef TTTRLIB_STREAMING_DECAY_HISTOGRAM_H
#define TTTRLIB_STREAMING_DECAY_HISTOGRAM_H

// Validation: EQUIVALENCE-TESTED 2026-08-17 -- vs np.bincount per channel at random chunk cuts, push_np == push_photon
//   (exact) -- test/python/streaming/test_ab_streaming_equivalence.py; vs TTTR.get_microtime_histogram in
//   test/python/streaming/test_streaming_decay_and_phasor.py.
//   Register: okf/testing/algorithm-validation.md

#include <cstdint>
#include <vector>
#include <cmath>
#include <algorithm>
#include <stdexcept>

namespace tttrlib {

// StreamingDecayHistogram — incremental fluorescence decay histogram.
//
// Accumulates microtimes into a per-channel histogram one photon at a time.
// Supports multiple routing channels (e.g., the detectors VV and VH) and
// provides the raw histogram at any point for online model fitting.
//
// Usage (live TCSPC):
//   StreamingDecayHistogram hist(4096, 2);  // 4096 microtime bins, 2 channels
//   for each photon:
//     hist.push_photon(microtime, routing_channel);
//   auto decay = hist.get_histogram();       // [n_channels][n_bins]
//
//! \brief Live micro-time histogram per routing channel.
class StreamingDecayHistogram {
public:
    StreamingDecayHistogram(int n_microtime_bins = 4096, int n_channels = 1)
        : n_bins_(n_microtime_bins),
          n_channels_(n_channels),
          data_(static_cast<size_t>(n_channels) * n_microtime_bins, 0.0),
          counts_(n_channels, 0) {}

    /// @brief Adds one photon to the histogram of its channel.
    ///
    /// A photon with a channel outside 0 to n_channels() - 1, or with a micro time of n_bins() or
    /// more, is ignored and not counted. In Python the channel and the weight may be left out.
    /// @param microtime micro time of the photon (micro time channels); it is the index of the bin
    /// @param channel index of the histogram, 0 to n_channels() - 1; default 0
    /// @param weight value that is added to the bin; default 1.0
    void push_photon(uint16_t microtime, int channel = 0, double weight = 1.0) {
        if (channel < 0 || channel >= n_channels_) return;
        if (microtime >= n_bins_) return;
        data_[static_cast<size_t>(channel) * n_bins_ + microtime] += weight;
        counts_[channel]++;
        total_++;
    }

    /// @brief Adds a chunk of photons, each with the weight 1.
    ///
    /// This is the C++ entry for a chunk. From Python use push_np (any array-like) or push_arrays
    /// (numpy arrays); both hand the whole chunk over in one call.
    /// @param microtimes micro times of the photons (micro time channels)
    /// @param channels channel of every photon; a null pointer puts every photon in channel 0
    /// @param n number of photons
    void push_photons(const uint16_t* microtimes, const int* channels, int n) {
        for (int i = 0; i < n; ++i)
            push_photon(microtimes[i], channels ? channels[i] : 0);
    }

    void clear() {
        std::fill(data_.begin(), data_.end(), 0.0);
        std::fill(counts_.begin(), counts_.end(), 0);
        total_ = 0;
    }

    /// @brief Pointer to the histogram of one channel, without a copy (for C++).
    ///
    /// In Python the result is a bare pointer that cannot be read; use get_histogram(channel) there.
    /// @param channel index of the histogram, 0 to n_channels() - 1
    /// @return pointer to n_bins() values; a null pointer (None in Python) for a channel out of range
    const double* get_channel(int channel) const {
        if (channel < 0 || channel >= n_channels_) return nullptr;
        return &data_[static_cast<size_t>(channel) * n_bins_];
    }

    /// @brief The histograms of all channels in one flat list.
    ///
    /// The values of channel 0 come first, then those of channel 1 and so on: the value of channel c
    /// and bin b is at c x n_bins() + b. In Python the property histogram gives the same values as a
    /// numpy array of the shape (n_channels, n_bins).
    /// @return n_channels() x n_bins() values: the sum of the weights in each bin (counts for the weight 1)
    std::vector<double> get_histogram() const { return data_; }
    /// @brief The histogram of one channel.
    /// @param channel index of the histogram, 0 to n_channels() - 1
    /// @return n_bins() values: the sum of the weights in each bin (counts for the weight 1);
    /// empty for a channel out of range
    std::vector<double> get_histogram(int channel) const {
        if (channel < 0 || channel >= n_channels_) return {};
        return std::vector<double>(
            data_.begin() + static_cast<size_t>(channel) * n_bins_,
            data_.begin() + static_cast<size_t>(channel + 1) * n_bins_);
    }

    /// @brief Number of photons that were added to one channel.
    ///
    /// Every photon that was added counts 1, whatever its weight.
    /// @param channel index of the histogram, 0 to n_channels() - 1; default 0
    /// @return number of photons; 0 for a channel out of range
    long long get_count(int channel = 0) const {
        if (channel < 0 || channel >= n_channels_) return 0;
        return counts_[channel];
    }

    /// @brief Number of photons that were added to all channels together.
    ///
    /// Every photon that was added counts 1, whatever its weight; ignored photons do not count.
    /// @return number of photons
    long long total_count() const { return total_; }
    /// @brief Number of micro time bins of each histogram, as given to the constructor.
    /// @return number of bins; default 4096
    int n_bins() const { return n_bins_; }
    /// @brief Number of channels, each with its own histogram, as given to the constructor.
    /// @return number of channels; default 1
    int n_channels() const { return n_channels_; }

private:
    int n_bins_;
    int n_channels_;
    std::vector<double> data_;     // n_channels × n_bins, row-major
    std::vector<long long> counts_;
    long long total_ = 0;
};


// StreamingPhasor — incremental phasor (g, s) computation for FLIM.
//
// Accumulates cos and sin of the microtime-modulated signal, enabling
// real-time phasor plots without buffering individual photons.
//
// Usage (live FLIM):
//   StreamingPhasor phasor(80.0, 4096, 12.5e-9 / 4096);  // 80 MHz, one period on 4096 channels
//   for each photon:
//     phasor.push_photon(microtime);
//   auto gs = phasor.get_phasor();  // {g, s}
//
//! \brief Live phasor (g, s) of the micro times for one modulation frequency.
class StreamingPhasor {
public:
    StreamingPhasor(double frequency_MHz, int n_microtime_bins, double microtime_resolution)
        : n_bins_(n_microtime_bins) {
        if (n_microtime_bins < 1)
            throw std::invalid_argument("StreamingPhasor: n_microtime_bins must be > 0");
        // angular frequency × time-resolution = phase per microtime bin
        double omega = 2.0 * 3.14159265358979323846 * frequency_MHz * 1e6;
        double dt = microtime_resolution;
        phase_per_bin_ = omega * dt;
    }

    /// @brief Adds one photon to the phasor.
    ///
    /// The phase of a photon is 2 pi x f x t. f is the frequency of the constructor (given in MHz) and
    /// t the micro time x the micro time resolution of the constructor (seconds per micro time
    /// channel). The photon adds weight x cos(phase) to g and weight x sin(phase) to s. In Python the
    /// weight may be left out. A photon with a micro time of n_bins() or more lies outside the micro
    /// time axis: it is ignored and not counted, as in StreamingDecayHistogram.
    /// @param microtime micro time of the photon (micro time channels)
    /// @param weight weight of the photon; default 1.0. g and s are divided by the sum of the weights
    void push_photon(uint16_t microtime, double weight = 1.0) {
        if (microtime >= n_bins_) return;
        double phase = static_cast<double>(microtime) * phase_per_bin_;
        g_sum_ += weight * std::cos(phase);
        s_sum_ += weight * std::sin(phase);
        weight_sum_ += weight;
        count_++;
    }

    /// @brief Adds a chunk of photons, each with the weight 1.
    ///
    /// This is the C++ entry for a chunk. From Python use push_np (any array-like) or push_arrays
    /// (numpy array, uint16); both hand the whole chunk over in one call.
    /// @param microtimes micro times of the photons (micro time channels)
    /// @param n number of photons
    void push_photons(const uint16_t* microtimes, int n) {
        for (int i = 0; i < n; ++i)
            push_photon(microtimes[i]);
    }

    void clear() { g_sum_ = s_sum_ = weight_sum_ = 0.0; count_ = 0; }

    // Returns {g, s, n} where g = Σ w cos / Σ w, s = Σ w sin / Σ w.
    /// @brief The phasor and the number of photons behind it.
    ///
    /// g is the weighted mean of cos(phase) and s the weighted mean of sin(phase) over the photons
    /// pushed. In Python the property phasor gives the same values.
    /// @return three values: g, s and the number of photons; g and s are 0 before the first photon
    /// and when the weights add up to 0
    std::vector<double> get_phasor() const {
        return {g(), s(), static_cast<double>(count_)};
    }

    /// @brief The g coordinate of the phasor: the sum of weight x cos(phase) over the sum of the weights.
    /// @return g (no unit); 0 before the first photon and when the weights add up to 0
    double g() const { return weight_sum_ != 0.0 ? g_sum_ / weight_sum_ : 0.0; }
    /// @brief The s coordinate of the phasor: the sum of weight x sin(phase) over the sum of the weights.
    /// @return s (no unit); 0 before the first photon and when the weights add up to 0
    double s() const { return weight_sum_ != 0.0 ? s_sum_ / weight_sum_ : 0.0; }
    /// @brief Number of photons in the phasor; photons outside the micro time axis are not counted.
    /// @return number of photons
    long long count() const { return count_; }
    /// @brief Number of channels of the micro time axis, as given to the constructor.
    /// @return number of channels
    int n_bins() const { return n_bins_; }

private:
    int n_bins_;
    double phase_per_bin_;
    double g_sum_ = 0.0;
    double s_sum_ = 0.0;
    double weight_sum_ = 0.0;
    long long count_ = 0;
};

} // namespace tttrlib

#endif // TTTRLIB_STREAMING_DECAY_HISTOGRAM_H
