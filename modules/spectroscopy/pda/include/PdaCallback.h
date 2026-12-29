// SPDX-License-Identifier: BSD-3-Clause
#ifndef TTTRLIB_PDACALLBACK_H
#define TTTRLIB_PDACALLBACK_H

/// @brief The function that `Pda.get_1dhistogram` uses to turn the photon counts of two channels into the x value of the 1D histogram.
///
/// A plain `PdaCallback()` gives the ratio ch1 / ch2; every `Pda` starts with one.
/// For another quantity make a subclass in Python, write its `run(ch1, ch2)` and
/// give an object to `Pda.set_callback`; call `__disown__()` on the object first,
/// because the `Pda` deletes its callback. Shorter:
/// `pda.histogram_function = lambda ch1, ch2: ch2 / (ch1 + ch2)` does all of this
/// for a Python function.
class PdaCallback{

public:

    /// @brief Gives the x value of the 1D histogram for one pair of photon counts.
    ///
    /// `Pda.get_1dhistogram` calls it once for every pair of counts and keeps the
    /// answers as long as the range and the bins of the histogram stay the same.
    /// @param ch1 number of photons in channel 1 (photons)
    /// @param ch2 number of photons in channel 2 (photons)
    /// @return ch1 / ch2 in this class, without a check for ch2 = 0; a subclass
    ///         returns its own quantity, for example ch2 / (ch1 + ch2)
    virtual double run(double ch1, double ch2){
        return ch1 / ch2;
    }

    PdaCallback() = default;
    virtual ~PdaCallback()=default;
};

#include <vector>
#include <iostream>
#include <cmath>
#include "TTTR.h"

#endif //TTTRLIB_PDACALLBACK_H
