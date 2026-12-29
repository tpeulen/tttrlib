// SPDX-License-Identifier: BSD-3-Clause
// Validation: A/B-TESTED 2026-08-17 -- per-channel photon counts and E = A/(D+A) vs NumPy on the index pairs. test/python/burstfilter/test_ab_burst_reference.py.
//   Register: okf/testing/algorithm-validation.md
#pragma once
#include <vector>
#include <map>
#include <string>
#include "BurstFilter.h"

namespace tttrlib {
    /// @brief Makes the table of the bursts of a BurstFilter: one row per burst with its photons, duration, count rate, counts per channel and FRET efficiency.
    ///
    /// `features = tttrlib.BurstFeatureExtractor(burst_filter)` computes the table at
    /// once from the bursts and the named channels of the filter; bursts or channels
    /// that change later are not followed, make a new object then. The FRET
    /// efficiency needs channels with the names "donor" and "acceptor".
    ///
    /// First calls in Python: `features.burst_properties` (numpy array with the fields
    /// start, stop, size, duration, count_rate), `features.fret_efficiencies`,
    /// `features.channel_photons()` and `features.to_dict()`.
    class BurstFeatureExtractor {
    public:
        // Non-const reference to allow use of BurstFilter getters that are non-const
        explicit BurstFeatureExtractor(BurstFilter& burst_filter);
        
        // Get burst properties (per-burst: [start, stop, size, duration, rate])
        /// @brief Gives five numbers for every burst (in Python `burst_properties` gives them as a numpy array with named fields).
        /// @return one row per burst: index of the first photon, index of the last
        ///         photon (it belongs to the burst), number of events from the first
        ///         to the last (photons), time from the first to the last photon
        ///         (seconds), number of events divided by that time (photons per
        ///         second; 0 for a burst of zero duration)
        std::vector<std::vector<double>> get_burst_properties() const;
        
        // Get channel-specific information aggregated per burst
        /// @brief Gives the number of photons of every burst in every named channel of the BurstFilter.
        ///
        /// A photon counts for a channel when its routing channel and its micro time
        /// fit one part of the channel; both ends of the micro time range of a part
        /// belong to it.
        /// @return for every channel name one count per burst (photons); empty when
        ///         the filter has no channels. In Python `channel_photons()` gives the
        ///         same as a dict of numpy arrays
        std::map<std::string, std::vector<double>> get_burst_channel_photons() const;
        /// @brief Gives the indices of the photons of every burst in every named channel of the BurstFilter.
        ///
        /// The indices are found anew at every call, with the bursts as they were
        /// when this object was made and the channels of the filter as they are at the call.
        /// @return for every channel name one list per burst with the photon indices
        ///         in the TTTR data. In Python `channel_indices()` gives the same as a
        ///         dict of lists
        std::map<std::string, std::vector<std::vector<int64_t>>> get_burst_channel_indices() const;
        
        // Get FRET efficiencies (acceptor / (donor + acceptor)) if channels exist
        /// @brief Gives the uncorrected FRET efficiency of every burst (in Python also `fret_efficiencies`, a numpy array).
        ///
        /// E = A / (D + A), with D and A the photons of the burst in the channels
        /// named "donor" and "acceptor". No background, crosstalk or gamma correction
        /// is applied.
        /// @return one value per burst, from 0 to 1; 0 for a burst without photons in
        ///         the two channels and when the filter has no such channels
        std::vector<double> get_fret_efficiencies() const;
        
    private:
        BurstFilter& burst_filter_;
        void compute_features();
        
        // Cached features
        std::vector<std::vector<double>> burst_properties_;
        std::map<std::string, std::vector<double>> channel_photons_;
        std::map<std::string, std::vector<std::vector<int64_t>>> channel_indices_;
        std::vector<double> fret_efficiencies_;
    };
}
