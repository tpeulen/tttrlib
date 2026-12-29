// SPDX-License-Identifier: BSD-3-Clause
#include "AccurateFretCalibrate.h"

#include <array>
#include <cmath>
#include <stdexcept>

namespace tttrlib {

namespace {

/// One acceptor channel and one donor channel that see the same light.
struct ChannelPair {
    size_t acceptor, donor;
    double side;   ///< +1 parallel, -1 perpendicular, 0 without polarisation
};

/// Sorts the channels into pairs: parallel first, or in the order given.
std::vector<ChannelPair> pair_channels(const std::vector<std::string>& species,
                                       const std::vector<std::string>& polarisation) {
    std::vector<size_t> acceptors, donors;
    for (size_t i = 0; i < species.size(); ++i) {
        if (species[i] == "A") acceptors.push_back(i);
        if (species[i] == "D") donors.push_back(i);
    }
    if (acceptors.size() != donors.size() || acceptors.empty() || acceptors.size() > 2)
        throw std::invalid_argument(
            "rcm_from_dye_solutions: one or two acceptor and as many donor channels are needed");
    if (acceptors.size() == 1) return {{acceptors[0], donors[0], 0.0}};

    if (!polarisation.empty()) {
        // Swaps a pair of channels into the order P, S; false if it is not one of each.
        const auto parallel_first = [&](std::vector<size_t>& channels) {
            if (polarisation[channels[0]] == "S") std::swap(channels[0], channels[1]);
            return polarisation[channels[0]] == "P" && polarisation[channels[1]] == "S";
        };
        std::vector<size_t> a = acceptors, d = donors;
        if (parallel_first(a) && parallel_first(d)) return {{a[0], d[0], 1.0}, {a[1], d[1], -1.0}};
    }
    return {{acceptors[0], donors[0], 0.0}, {acceptors[1], donors[1], 0.0}};
}

} // namespace

std::vector<double> rcm_from_dye_solutions(const std::vector<double>& donor,
                                           const std::vector<double>& acceptor,
                                           double absorbance_ratio,
                                           const std::vector<std::string>& species,
                                           const std::vector<std::string>& polarisation,
                                           double r_donor, double r_acceptor) {
    const size_t n = species.size();
    if (donor.size() != n || acceptor.size() != n ||
        (!polarisation.empty() && polarisation.size() != n))
        throw std::invalid_argument("rcm_from_dye_solutions: one value per channel is needed");

    // Excess of the parallel light of a dye with anisotropy r0
    const auto excess = [](double r0) { return 3.0 * r0 / (2.0 + r0); };
    const double excess_a = excess(r_acceptor), excess_d = excess(r_donor);

    std::vector<double> matrix(n * n, 0.0);
    for (size_t i = 0; i < n; ++i) matrix[i * n + i] = 1.0;

    double unit = 0.0;   // the first element; everything is given relative to it
    for (const ChannelPair& pair : pair_channels(species, polarisation)) {
        // Columns: what the acceptor dye and the donor dye give in this pair
        const double share_a = 1.0 + pair.side * excess_a, share_d = 1.0 + pair.side * excess_d;
        const double a_in_a = acceptor[pair.acceptor] / share_a;
        const double a_in_d = acceptor[pair.donor] / share_a;
        const double d_in_a = absorbance_ratio * donor[pair.acceptor] / share_d;
        const double d_in_d = absorbance_ratio * donor[pair.donor] / share_d;

        const double direct = a_in_a * d_in_d, crossed = d_in_a * a_in_d;
        const double determinant = direct - crossed;
        if (!std::isfinite(determinant) ||
            std::abs(determinant) <= 1e-14 * (std::abs(direct) + std::abs(crossed)))
            throw std::invalid_argument("rcm_from_dye_solutions: the rate matrix is singular");

        if (unit == 0.0) unit = d_in_d / determinant;
        if (unit == 0.0)
            throw std::invalid_argument(
                "rcm_from_dye_solutions: the donor dye gives no signal in its own channel");
        const double scale = 1.0 / (determinant * unit);
        matrix[pair.acceptor * n + pair.acceptor] = d_in_d * scale;
        matrix[pair.acceptor * n + pair.donor] = -d_in_a * scale;
        matrix[pair.donor * n + pair.acceptor] = -a_in_d * scale;
        matrix[pair.donor * n + pair.donor] = a_in_a * scale;
    }
    return matrix;
}

} // namespace tttrlib
