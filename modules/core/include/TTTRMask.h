// SPDX-License-Identifier: BSD-3-Clause
#ifndef TTTRLIB_MASKEDTTTR_H
#define TTTRLIB_MASKEDTTTR_H

#include "TTTR.h"
#include "BitOps.h"
#include <vector>
#include <string>

class TTTR;

namespace tttrlib {
    class BurstFilter;
}

/// @brief A mask over the events of a TTTR object: one entry per event, 1 for masked (left out), 0 for selected.
///
/// `mask = tttrlib.TTTRMask(tttr)` makes a mask with one entry per event of `tttr`, all
/// selected. `select_microtime_ranges(tttr, [(start, stop)])` masks the events outside the
/// micro time ranges (micro time channels; start belongs to the range, stop does not).
/// `select_channels(tttr, channels, mask)` sets the entries of the events of the given
/// routing channels to `mask`. Entries that a call does not set stay as they are, so
/// the calls add up.
///
/// `get_indices()` gives the indices of the selected events, `mask.mask` the entries as a
/// numpy array, `flip()` exchanges masked and selected, `to_json()` stores the mask.
class TTTRMask{

    friend class TTTR;
    friend class tttrlib::BurstFilter;

private:

    /// Packed mask bits (64 events per word); bit i == 1 means event i is
    /// masked (excluded). Pad bits past masked_size are kept at 0.
    std::vector<uint64_t> masked_words;
    size_t masked_size = 0;

    /// Scratch buffer backing get_mask()'s numpy view (per-call snapshot).
    std::vector<uint8_t> byte_cache;

    bool get_bit(size_t i) const {
        return tttrlib::bitops::get_bit(masked_words, i);
    }

    void set_bit(size_t i, bool v) {
        tttrlib::bitops::set_bit(masked_words, i, v);
    }

    /// Resize to n bits. Preserves existing bits (like the previous
    /// vector::resize semantics) unless clear is true; pad bits stay 0.
    void resize_bits(size_t n, bool clear = false) {
        size_t nw = tttrlib::bitops::word_count(n);
        if (clear) {
            masked_words.assign(nw, 0);
        } else {
            masked_words.resize(nw, 0);
            if (!masked_words.empty()) {
                masked_words.back() &= tttrlib::bitops::tail_mask(n);
            }
        }
        masked_size = n;
    }

public:

    ~TTTRMask() = default;

    TTTRMask() = default;

    TTTRMask(TTTR* data);

    int size(){
        return static_cast<int>(masked_size);
    }

    /// @brief Exchanges masked and selected: every masked event becomes selected and every selected event masked.
    ///
    /// The number of entries stays the same.
    void flip() {
        for (auto& w : masked_words) {
            w = ~w;
        }
        if (!masked_words.empty()) {
            masked_words.back() &= tttrlib::bitops::tail_mask(masked_size);
        }
    }

    /// @brief Sets the mask from a list of booleans, one per event.
    ///
    /// The mask takes the length of the list.
    /// @param mask True masks the event (leaves it out), False selects it
    void set_mask(std::vector<bool> mask){
        resize_bits(mask.size(), true);
        for (size_t i = 0; i < mask.size(); i++) {
            if (mask[i]) set_bit(i, true);
        }
    }

    std::vector<bool> get_mask_as_vector(){
        std::vector<bool> result(masked_size);
        for (size_t i = 0; i < masked_size; i++) {
            result[i] = get_bit(i);
        }
        return result;
    }

    /// @brief Gives the mask as an array, one entry per event (in Python `get_mask_array()`, also `mask.mask`).
    ///
    /// Python gets the two output arguments as the returned numpy array. The array
    /// shows memory of the mask that is written anew by the next call, and it does not
    /// follow later changes of the mask. Copy it if you keep it.
    /// @param output in Python not given: the returned array
    /// @param n_output in Python not given: the length of the returned array
    /// @return in Python a numpy array (uint8) with one entry per event: 1 masked
    ///         (left out), 0 selected
    void get_mask(unsigned char** output, int* n_output){
        byte_cache.resize(masked_size);
        for (size_t i = 0; i < masked_size; i++) {
            byte_cache[i] = get_bit(i) ? 1 : 0;
        }
        *n_output = static_cast<int>(masked_size);
        *output = byte_cache.data();
    }

    /// @brief Sets the mask from an array, one entry per event (in Python `set_mask_array(array)`, also `mask.mask = array`).
    ///
    /// The mask takes the length of the array; entries from before are dropped.
    /// @param input array (uint8 or bool) with one entry per event: a value other than
    ///        0 masks the event (leaves it out), 0 selects it
    /// @param n_input in Python not given: the length of the array
    void set_mask(unsigned char* input, int n_input){
        resize_bits(static_cast<size_t>(n_input < 0 ? 0 : n_input), true);
        for (int i = 0; i < n_input; i++) {
            if (input[i]) set_bit(static_cast<size_t>(i), true);
        }
    }

    /// @brief Gives the mask the length of a TTTR object: one entry per event.
    ///
    /// Only the number of events is taken; the mask keeps no link to the TTTR object.
    /// Entries that are there stay as they are, added entries are 0 (selected), and
    /// entries beyond the number of events are dropped.
    /// @param tttr TTTR object whose number of events sets the length of the mask
    void set_tttr(TTTR* tttr);

    /*!
     * @brief Selects a subset of indices by a list of routing channel numbers.
     *
     * The returned set of indices will have routing channel numbers that are in
     * the list of the provided routing channel numbers.
     *
     * @param tttr Pointer to TTTR object.
     * @param routing_channels Array of routing channel numbers. A subset of this
     * array will be selected by the input.
     * @param n_routing_channels Length of the routing channel number array.
     * @param mask Default value if a channel is selected.
     */
    void select_channels(
            TTTR* tttr,
            signed char *routing_channels,
            int n_routing_channels,
            bool mask = false
    );

    /*!
     * Selects a subset of indices a count rate of a sliding time-window
     * @param tttr pointer to TTTR object
     * @param time_window time window size in units of seconds
     * @param n_ph_max maximum number of photons in time window
     * @param invert boolean used to invert selection
     */
    void select_count_rate(TTTR* tttr, double time_window, int n_ph_max, bool invert);

    /*!
     * Masks every photon outside the micro-time ranges: a photon stays selected when
     * ``start <= micro_time < stop`` for one of the half-open ranges (a detector setup's
     * windows and gates); no ranges masks nothing.
     * @param tttr
     * @param micro_time_ranges half-open [start, stop) micro-time channel ranges
     */
    void select_microtime_ranges(TTTR* tttr,
            std::vector<std::pair<int,int>> micro_time_ranges =
                    std::vector<std::pair<int,int>>()
    );

    /*!
     *
     * @param selected if selected is true returns selected (unmasked)
     * indices otherwise masked indices are returned
     * @return
     */
    std::vector<int> get_indices(bool selected=true);

    std::vector<int> get_selected_ranges();

    /**
     * @brief Serialize TTTRMask to JSON string
     *
     * @warning One JSON integer **per event**: a 10 M-photon mask is ~20 MB of
     * decimal text.  Use ``to_msgpack`` for anything at photon scale; this stays
     * for small masks and for compatibility with existing payloads.
     *
     * @return JSON string containing TTTRMask data
     */
    std::string to_json() const;

    /**
     * @brief Load TTTRMask from JSON string
     * @param payload JSON string containing TTTRMask data
     */
    void from_json(const std::string& payload);

    /**
     * @brief Serialize to msgpack, carrying the bit-packed words verbatim.
     *
     * The mask is already stored 64 events to a word; msgpack's ``bin`` type
     * lets those bytes travel as bytes, so the payload is ``size/8`` bytes plus
     * a small header rather than the ~2 bytes *per event* ``to_json`` costs.
     *
     * @param msgpack_out msgpack byte buffer (caller-owned).
     * @param n_msgpack_out Length of the buffer.
     */
    void to_msgpack(unsigned char** msgpack_out, int* n_msgpack_out) const;

    /**
     * @brief Load from a msgpack buffer produced by ``to_msgpack``.
     * @param input msgpack byte buffer.
     * @param n_input Length of the buffer.
     */
    void from_msgpack(unsigned char* input, int n_input);

    /// Write ``to_msgpack`` straight to a file.
    void write_msgpack(const std::string& filename) const;

    /// Load a mask written by ``write_msgpack``.
    void read_msgpack(const std::string& filename);

};


#endif //TTTRLIB_MASKEDTTTR_H
