// SPDX-License-Identifier: BSD-3-Clause
#ifndef TTTRLIB_CLSMPIXEL_H
#define TTTRLIB_CLSMPIXEL_H

#include <utility>

#include "TTTR.h"
#include "TTTRRange.h"

/// @brief One pixel of a CLSMLine: the sorted list of the indices of its photons in the TTTR data.
///
/// A pixel comes from an image: `pixel = image[frame_number][line_number][pixel_number]`.
/// `pixel.tttr_indices` (also `get_tttr_indices()`) gives the photon indices as a numpy
/// array and `pixel.size()` the number of photons. `get_mean_microtime(tttr)`,
/// `get_microtime_histogram(tttr, ...)` and `get_mean_lifetime(tttr)` work on these photons.
/// The list is empty before the image is filled.
class CLSMPixel : public TTTRRange{
    // Inherit directly from TTTRRange, not TTTRSelection
    // Pixels don't need selection flags (always dense, never inverted)
    // This saves 8 bytes per pixel (1 byte + 7 padding) = 26.4 MB for 3.3M pixels

    friend class CLSMLine;
    friend class CLSMImage;

public:

    virtual ~CLSMPixel() = default;

    CLSMPixel() = default;

    CLSMPixel(const CLSMPixel& p2) : TTTRRange(p2){}

    CLSMPixel& operator=(const CLSMPixel& other) = default;
    
    // Pixels are always dense (no need for flag)
    /// @brief Tells that a pixel stores a list of photon indices and not a range.
    /// @return always True
    bool is_dense() const { return true; }
    /// @brief Tells that the list of a pixel is the photons of the pixel and not their complement.
    /// @return always False
    bool is_inverted() const { return false; }

    /*!
     * \brief Get the memory usage of this pixel in bytes.
     *
     * @return Total memory usage in bytes.
     */
    size_t get_memory_usage_bytes() const {
        size_t total = sizeof(CLSMPixel);
        // With lazy allocation (unique_ptr):
        // - Empty: just the pointer (8 bytes)
        // - Non-empty: pointer + heap allocation
        auto& indices_ptr = get_indices_ptr();
        if (indices_ptr) {
            // Use actual capacity (after shrink_to_fit, capacity == size)
            total += indices_ptr->capacity() * sizeof(int);
        }
        return total;
    }

};

#endif //TTTRLIB_CLSMPIXEL_H
