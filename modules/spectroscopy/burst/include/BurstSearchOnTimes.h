// SPDX-License-Identifier: BSD-3-Clause
/*!
 * \file BurstSearchOnTimes.h
 * \brief The registered burst searches on a bare macro-time array, by name.
 *
 * `TTTR.burst_search_by_name` needs a TTTR object and goes through the JSON
 * registry. A live search runs a few times per second on photons that are in no
 * TTTR object yet (`StreamingBurstAnalyzer::set_block_search`); it needs the same
 * searches, with the same names, parameters and defaults, on the times alone.
 */
#ifndef TTTRLIB_BURSTSEARCHONTIMES_H
#define TTTRLIB_BURSTSEARCHONTIMES_H

// Validation: A/B-TESTED 2026-12-14 -- index for index vs TTTR.burst_search_by_name, defaults and
//   changed parameters, for every name: test/python/streaming/test_streaming_block_search.py

#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace tttrlib {

/// The searches `burst_search_on_times` knows (names of the `burst_search` registry).
std::vector<std::string> burst_search_on_times_names();

/*!
 * \brief Run a burst search on sorted macro times.
 *
 * \param algorithm one of burst_search_on_times_names().
 * \param parameters the search's own parameters by name; omitted ones take the
 *        registry default. An unknown name throws std::invalid_argument.
 * \param macro_times sorted macro times in ticks.
 * \param macro_time_resolution seconds per tick.
 * \return interleaved inclusive [start, stop] photon indices, as every burst
 *         search of this library returns them.
 */
std::vector<long long> burst_search_on_times(
    const std::string& algorithm,
    const std::map<std::string, double>& parameters,
    const std::vector<int64_t>& macro_times,
    double macro_time_resolution);

/// Throws std::invalid_argument when the search or one of its parameters is unknown.
void check_burst_search_on_times(const std::string& algorithm,
                                 const std::map<std::string, double>& parameters);

} // namespace tttrlib

#endif // TTTRLIB_BURSTSEARCHONTIMES_H
