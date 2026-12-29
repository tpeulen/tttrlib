// SPDX-License-Identifier: BSD-3-Clause
#ifndef TTTRLIB_TTTRSELECTION_H
#define TTTRLIB_TTTRSELECTION_H

#include <cstdint>
#include <memory>       /* shared_ptr */
#include <utility>
#include <vector>
#include <string>

#include "TTTRRange.h"

/// @brief A set of photon indices of a TTTR object, with five flags.
///
/// A selection is a range or a list. A range (sparse, the default) stores a first and a
/// last index and stands for every index from the first to the last, both included. A
/// list (dense) stores the indices themselves, sorted; with the inverted flag it stands
/// for the indices between its first and its last index that are not in the list.
/// CLSMFrame and CLSMLine are selections.
///
/// Make a range with `TTTRSelection(start, stop)`, or an empty selection with
/// `TTTRSelection()` and add indices with `insert` (this makes it a list). Read it with
/// `get_tttr_indices()` (numpy array of indices), `get_index_count()`, `start` and `stop`.
class TTTRSelection : public TTTRRange{

protected:

    struct SelectionBits{
        unsigned char dense : 1;         // 0x01
        unsigned char inverted : 1;      // 0x02
        unsigned char channel_flip : 1;  // 0x04 - when set on a frame, indicates a channel change at this selection
        unsigned char is_z_stack : 1;    // 0x08 - frame belongs to a Z-stack acquisition
        unsigned char is_time_series : 1;// 0x10 - frame belongs to a time-series acquisition
        unsigned char reserved : 3;      // remaining reserved bits
    };

    union SelectionMask{
        uint8_t value;
        SelectionBits bits;

        SelectionMask() : value(0U){}
    };

    SelectionMask _selection_mask{};
    // Removed _range_start and _range_stop - use get_start()/get_stop() from TTTRRange
    // This saves 8 bytes per pixel (26.4 MB for 3.3M pixels)
    // Removed _tttr - moved to CLSMLine (only lines need it, not pixels)
    // This saves 16 bytes per pixel (52.8 MB for 3.3M pixels)

public:

    enum SelectionFlags : uint8_t {
        SelectionDense        = 0x01,
        SelectionInverted     = 0x02,
        SelectionChannelFlip  = 0x04,
        SelectionFrameZStack  = 0x08,
        SelectionFrameTime    = 0x10
    };

    static_assert(sizeof(SelectionMask) == sizeof(uint8_t), "SelectionMask must remain a single byte");

    /// @brief Gives the five flags of the selection as one number.
    ///
    /// The bits are the values of `SelectionFlags`: 1 dense, 2 inverted, 4 channel flip,
    /// 8 frame of a z-stack, 16 frame of a time series.
    /// @return sum of the bits that are set (0 to 31)
    uint8_t get_selection_flags() const{
        return _selection_mask.value;
    }

    /// @brief Sets the five flags of the selection from one number.
    ///
    /// Dense and inverted are set as `set_dense` and `set_inverted` do it: a list that
    /// becomes a range keeps only its first and its last index.
    /// @param flags sum of the bits to set: 1 dense, 2 inverted, 4 channel flip,
    ///        8 frame of a z-stack, 16 frame of a time series; higher bits are dropped
    void set_selection_flags(uint8_t flags);

    /// @brief Tells whether the selection is a list of indices (dense).
    /// @return True for a list; False for a range from start to stop (the default)
    bool is_dense() const{
        return _selection_mask.bits.dense != 0U;
    }

    /// @brief Tells whether the selection is a range from start to stop (sparse).
    /// @return True for a range (the default); False for a list of indices
    bool is_sparse() const{
        return !is_dense();
    }

    /// @brief Makes the selection a list of indices (dense) or a range (sparse).
    ///
    /// A range that becomes a list has its start and its stop as the only two indices.
    /// A list that becomes a range keeps only its first and its last index, and then
    /// stands for every index between them.
    /// @param dense True for a list, False for a range
    void set_dense(bool dense);

    /// @brief Tells whether the selection stands for the indices that are not in its list.
    ///
    /// Only a list (dense) can be inverted. It then gives the indices between its first
    /// and its last index that are not in the list. An inverted range gives no indices.
    /// @return True if the selection is inverted (default False)
    bool is_inverted() const{
        return _selection_mask.bits.inverted != 0U;
    }

    /// @brief Inverts a list: the selection then gives the indices that are not in it.
    ///
    /// The indices come from the span between the first and the last index of the list.
    /// A range (sparse) that is inverted gives no indices.
    /// @param inverted True to invert, False for the list as stored (the default)
    void set_inverted(bool inverted){
        _selection_mask.bits.inverted = inverted ? 1U : 0U;
    }

    // Channel flip flag indicates a change in channel sequence at this selection (usually on frames)
    /// @brief Tells whether a new channel starts at this selection.
    ///
    /// A CLSMImage that is split by channel sets this mark on the first frame of every
    /// channel block but the first; it finds the blocks by this mark.
    /// @return True if the mark is set (default False)
    bool has_channel_flip() const{
        return _selection_mask.bits.channel_flip != 0U;
    }

    /// @brief Sets or removes the mark that a new channel starts at this selection.
    ///
    /// A CLSMImage counts its channels by this mark on its frames.
    /// @param flip True to set the mark, False to remove it (the default state)
    void set_channel_flip(bool flip){
        _selection_mask.bits.channel_flip = flip ? 1U : 0U;
    }

    // Frame-type markers (optional metadata)
    /// @brief Tells whether the selection is marked as a frame of a z-stack.
    ///
    /// The mark is a note for the user. No function of the library sets or reads it.
    /// @return True if the mark is set (default False)
    bool is_z_stack_frame() const{
        return _selection_mask.bits.is_z_stack != 0U;
    }

    /// @brief Marks the selection as a frame of a z-stack, or removes the mark.
    ///
    /// The mark is a note for the user. No function of the library sets or reads it.
    /// @param v True to set the mark, False to remove it (the default state)
    void set_z_stack_frame(bool v){
        _selection_mask.bits.is_z_stack = v ? 1U : 0U;
    }

    /// @brief Tells whether the selection is marked as a frame of a time series.
    ///
    /// The mark is a note for the user. No function of the library sets or reads it.
    /// @return True if the mark is set (default False)
    bool is_time_series_frame() const{
        return _selection_mask.bits.is_time_series != 0U;
    }

    /// @brief Marks the selection as a frame of a time series, or removes the mark.
    ///
    /// The mark is a note for the user. No function of the library sets or reads it.
    /// @param v True to set the mark, False to remove it (the default state)
    void set_time_series_frame(bool v){
        _selection_mask.bits.is_time_series = v ? 1U : 0U;
    }

    /// @brief Sets the first photon index of a range and keeps its stop.
    ///
    /// Works on a range (sparse) only; a list (dense) is left as it is. The two stored
    /// indices are kept sorted: a start above the stop becomes the stop, and the old
    /// stop becomes the start. A negative start removes the start, so that the range
    /// is the stop alone.
    /// @param start index of the first photon of the range (photon index in the TTTR)
    void set_range_start(int start);

    /// @brief Sets the last photon index of a range and keeps its start.
    ///
    /// Works on a range (sparse) only; a list (dense) is left as it is. The two stored
    /// indices are kept sorted: a stop below the start becomes the start, and the old
    /// start becomes the stop. A negative stop removes the stop, so that the range is
    /// the start alone.
    /// @param stop index of the last photon of the range, included (photon index in the TTTR)
    void set_range_stop(int stop);

    /// @brief Sets the first and the last photon index of a range.
    ///
    /// Works on a range (sparse) only; a list (dense) is left as it is. If stop is below
    /// start the two are swapped. The start is set first and the stored indices are kept
    /// sorted: when the stop before the call is below the start asked for, the range
    /// begins at that earlier stop and not at start. On an empty selection the range is
    /// start to stop.
    /// @param start index of the first photon (photon index in the TTTR)
    /// @param stop index of the last photon, included (photon index in the TTTR)
    void set_range(int start, int stop);

    /// @brief Gives the first photon index of the selection.
    /// @return smallest stored index (photon index in the TTTR), -1 for an empty selection
    int get_range_start() const{
        return get_start();  // Use TTTRRange::get_start()
    }

    /// @brief Gives the last photon index of the selection; it belongs to the selection.
    /// @return largest stored index (photon index in the TTTR), -1 for an empty selection
    int get_range_stop() const{
        return get_stop();  // Use TTTRRange::get_stop()
    }

    void insert(int idx);

    void clear();

    /// @brief Counts the photons the selection stands for.
    ///
    /// Range: stop - start + 1. List: the number of stored indices. Inverted list: the
    /// indices from its first to its last index that are not in it. An empty selection
    /// and an inverted range give 0.
    /// @return number of photon indices that `get_tttr_indices` gives
    size_t get_index_count() const;

    std::vector<int> get_tttr_indices() const override;

    /**
     * @brief Gets TTTR indices as a raw pointer and size (optimized for Python/NumPy).
     * 
     * This zero-copy accessor provides direct access to the internal data.
     * For TTTRSelection, this only works efficiently for dense, non-inverted selections.
     * For inverted or sparse selections, use the vector-returning version.
     * The pointer remains valid as long as the TTTRSelection object is not modified.
     *
     * @param output Pointer to receive the data pointer (const int*)
     * @param n_output Pointer to receive the number of elements
     */
    void get_tttr_indices(int** output, int* n_output) const override;

private:
    int resolve_start(const std::vector<int>& values) const;
    int resolve_stop(const std::vector<int>& values) const;

public:
    TTTRSelection() = default;
    
    TTTRSelection(int start, int stop){
        set_range(start, stop);
    }

    /// Copy constructor
    TTTRSelection(const TTTRSelection& p2) : TTTRRange(p2){
        _selection_mask.value = p2._selection_mask.value;
    }
    
    /**
     * @brief Serialize TTTRSelection to JSON string
     * @return JSON string containing TTTRSelection data
     */
    std::string to_json() const;
    
    /**
     * @brief Load TTTRSelection from JSON string
     * @param payload JSON string containing TTTRSelection data
     */
    void from_json(const std::string& payload);

};


#endif //TTTRLIB_TTTRSELECTION_H
