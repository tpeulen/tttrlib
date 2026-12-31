// SPDX-License-Identifier: MIT AND BSD-3-Clause
#ifndef TTTRLIB_CLSMIMAGE_H
#define TTTRLIB_CLSMIMAGE_H

// Validation: A/B-TESTED 2026-08-17 -- intensity image, pixel TTTR indices, per-pixel decays,
//   masked decays, mean micro-time and moment-lifetime images vs an independent NumPy
//   marker reconstruction (default routine on the HT3 sample and the SP5 routine on
//   LSM_1.ptu: exact counts, means to 1e-12); crop/rebin vs slices/block sums;
//   compute_ics vs a NumPy FFT correlation, vs pysimfcs autocorr2d (0.0) and vs Kolin & Wiseman's
//   stics.m / corrfunc.m in Octave (STICS lags 0-3 and the normalised ACF bit-identical;
//   test_clsm_ics.py). test/python/clsm/test_ab_clsm_reference.py,
//   test/python/clsm/test_clsm_ics.py.
//   Register: okf/testing/algorithm-validation.md

#include <iostream> /* cout, clog */
#include <vector>
#include <utility>
#include <algorithm> // Required for std::any_of
#include <stdexcept>

#include <cstring>
#include <complex>
#include <cmath>

#include "TTTR.h" /* TTTR */

#include "CLSMFrame.h"
#include "CLSMLine.h"
#include "CLSMPixel.h"
#include "DecayPhasor.h"
#include "Correlator.h"


/// Sentinel value indicating no stop marker (BH SPC-130 start-only mode)
/// When marker_line_stop equals this value, lines are paired start-to-start
constexpr int CLSM_MARKER_NO_STOP = 255;


/// Different types of distances between two accessible volumes
typedef enum{
    CLSM_DEFAULT,         /// Default reading routine
    CLSM_SP5,             /// Leica SP5
    CLSM_SP8,             /// Leica SP8
    CLSM_BH_SPC130        /// Becker & Hickl SPC-130
} ReadingRoutine;


/// What a TTTR record is in a scanning measurement: a photon, or which of the
/// scanner's markers. Returned per record by CLSMImage::classify_records.
/// Overflow records are not listed: tttrlib folds them into the macro times
/// while reading, so they never appear as records.
typedef enum{
    CLSM_RECORD_PHOTON = 0,             /// A detected photon
    CLSM_RECORD_PIXEL_MARKER = 1,       /// Pixel clock (BH pixel-marker binning)
    CLSM_RECORD_LINE_START_MARKER = 2,  /// Line start
    CLSM_RECORD_LINE_STOP_MARKER = 3,   /// Line stop
    CLSM_RECORD_FRAME_MARKER = 4,       /// Frame start
    CLSM_RECORD_OTHER_MARKER = 5        /// A marker the scan settings do not name
} CLSMRecordKind;


template<typename TS, typename TE>
static std::pair<int, int> find_clsm_start_stop(
        int &i_event,
        int marker_start, int marker_stop, int marker_event,
        unsigned long long* macro_time_arr,
        TS start_stop_arr,
        TE event_type_arr,
        size_t n,
        long duration = -1
){
    int start = -1;
    int stop = -1;
    for(; i_event < n; i_event++)
    {
        if(event_type_arr[i_event] != marker_event) continue;
        if(start_stop_arr[i_event] == marker_start)
            // start found -> search stop and break
        {
            start = i_event;
            if(marker_stop > 0) // search for stop idx using stop event
            {
                for(;i_event < n; i_event++){
                    if(event_type_arr[i_event] != marker_event) continue;
                    if(start_stop_arr[i_event] == marker_stop){
                        stop = i_event;
                        break;
                    }
                }
            }
            else if(duration > 0) // search for stop idx using duration
            {
                // Not `unsigned long`: that is 32 bits on Windows, and a macro
                // time passes 2^32 after a couple of minutes of acquisition.
                unsigned long long stop_time =
                        macro_time_arr[i_event] + (unsigned long long) duration;
                for(;i_event < n; i_event++){
                    if(macro_time_arr[i_event] >= stop_time){
                        stop = i_event;
                        break;
                    }
                }
            }
            else // do not search for stop idx
            {
                stop = 0;
            }
            break;
        }
    }
    return {start, stop};
}



/// @brief The settings that tell a CLSMImage where frames, lines and pixels are in the records of a TTTR object.
///
/// A scanning microscope writes marker records at the start of a frame and at the start and the
/// stop of a line. The settings name these markers, the size of the image and the reading routine
/// of the microscope. Make one with
/// CLSMSettings(marker_frame_start=[4], marker_line_start=1, marker_line_stop=2, ...); every field
/// can be read and set afterwards. In Python, CLSMImage(tttr, marker_frame_start=..., ...) takes
/// the same names as keyword arguments and makes the settings itself.
/// CLSMImage.get_settings() gives the settings an image works with: what was left open is filled
/// in from the file header, and a reading routine other than CLSM_DEFAULT sets its own markers.
/// CLSMImage.classify_records(tttr, settings) uses the settings to tell photons from markers.
class CLSMSettings {
    friend class CLSMImage;

public:
    /// If true, the records before the first frame marker belong to no frame. If false, they
    /// form a frame, which stays in the image only when it has the full number of lines.
    /// Default: false.
    bool skip_before_first_frame_marker = false;

    /// If true, the records after the last frame marker belong to no frame. If false, they
    /// form the last frame, which stays in the image only when it has the full number of lines.
    /// Default: false.
    bool skip_after_last_frame_marker  = false;

    /// The reading routine of the microscope: CLSM_DEFAULT (0), CLSM_SP5 (1, Leica SP5),
    /// CLSM_SP8 (2, Leica SP8) or CLSM_BH_SPC130 (3, Becker & Hickl SPC-130). With CLSM_SP5,
    /// CLSM_SP8 and CLSM_BH_SPC130 the image sets the marker fields itself and does not use the
    /// values given here. Default: CLSM_DEFAULT.
    int reading_routine = CLSM_DEFAULT;

    /// Marker number of a line start: the routing channel of the marker record (with CLSM_SP8
    /// its micro time). Default: 3.
    int marker_line_start = 0;

    /// Marker number of a line stop: the routing channel of the marker record (with CLSM_SP8
    /// its micro time). With 255 (CLSM_MARKER_NO_STOP) or the number of the line start, a line
    /// ends where the next line starts. With a negative number, a line ends after the line
    /// duration of the file header. Default: 2.
    int marker_line_stop = 0;

    /// Marker numbers that start a frame: routing channels of marker records (with CLSM_SP8
    /// their micro times). With an empty list all records form one frame. Default: [1].
    std::vector<int> marker_frame_start = {};

    /// Event type of the marker records. With CLSM_SP8 it is the routing channel that carries
    /// the markers (15). Default: 1.
    int marker_event_type = 0;

    /// Number of pixels in a line (pixels). 0 means: take the image size from the file header
    /// (with CLSM_BH_SPC130 else from the pixel markers of the first line). If nothing gives
    /// it, the lines have no pixels. Default: 0.
    int n_pixel_per_line = 0;

    /// Number of lines in a frame (lines). 0 or a negative number means: use the line count
    /// that most frames have. When the image size is taken from the file header
    /// (n_pixel_per_line is 0), the header sets this field too. Frames with another line count
    /// are left out; if no frame has the count, the frames with the most lines stay.
    /// Default: -1.
    int n_lines = 0;

    /// If true, every second line (line 1, 3, 5, ... counted from 0) was scanned backwards:
    /// filling the image puts the photons of these lines into the pixels in reverse order.
    /// When the image size comes from the file header, the header also sets this field.
    /// Default: false.
    bool bidirectional_scan = false;

    /// If true, filling the image with more than one routing channel repeats the frames once
    /// per channel, and each block of frames holds the photons of one channel. If false, the
    /// photons of all chosen channels go into the same frames. Default: false.
    bool split_by_channel = false;

    /// If true, pixel marker records set the pixel edges in a line (Becker & Hickl pixel
    /// clock). If false, a line is cut into pixels of equal duration. Default: false.
    bool use_pixel_markers = false;

    /// Routing channel of the pixel marker records; used when use_pixel_markers is true.
    /// Default: 1.
    int marker_pixel = 1;

    /// If true, the image makes its pixels (the containers for the photons of each pixel) when
    /// it is built. If false, only frames and lines are made: get_intensity_masked works and is
    /// faster, but fill() and access to pixels need the pixels first. Default: true.
    bool build_pixels = true;

public:
    /*!
     * \brief CLSMSettings Constructor.
     *
     * Constructs a CLSMSettings object with the specified parameters.
     *
     * @param skip_before_first_frame_marker If true, skip TTTR events before the first frame marker (default: false).
     * @param skip_after_last_frame_marker   If true, skip TTTR events after the last frame marker (default: false).
     * @param reading_routine               Integer specifying the reading routine used to
     *                                      decode a CLSM image out of TTTR data. By default, CLSM_DEFAULT.
     * @param marker_line_start             Routing‐channel or micro‐time index serving as a marker
     *                                      for the start of a new line (default: 3).
     * @param marker_line_stop              Routing‐channel or micro‐time index serving as a marker
     *                                      for the end of a line (default: 2).
     * @param marker_frame_start            Vector of routing‐channel (or micro‐time) indices serving
     *                                      as frame‐start markers (default: {1}).
     * @param marker_event_type             Event type to treat as a “marker” (default: 1).
     * @param n_pixel_per_line              Number of pixels per line (default: 1). If set to zero,
     *                                      the code will auto‐determine based on the first frame.
     * @param n_lines                       Number of lines per frame. If -1, auto‐detect from the first frame (default: -1).
     * @param bidirectional_scan            If true, every odd line was scanned in reverse direction (default: false).
     * @param split_by_channel              If true, split frames into multiple channels using channel-flip markers (default: false).
     * @param use_pixel_markers             If true, use markers to determine pixel edges (default: false).
     * @param marker_pixel                  Routing channel of pixel markers (default: 1).
     */
    explicit CLSMSettings(
            bool skip_before_first_frame_marker = false,
            bool skip_after_last_frame_marker  = false,
            int reading_routine                = CLSM_DEFAULT,
            int marker_line_start              = 3,
            int marker_line_stop               = 2,
            std::vector<int> marker_frame_start = std::vector<int>({1}),
            int marker_event_type              = 1,
            int n_pixel_per_line               = 0,
            int n_lines                        = -1,
            bool bidirectional_scan            = false,
            bool split_by_channel              = false,
            bool use_pixel_markers             = false,
            int marker_pixel                   = 1,
            bool build_pixels                  = true
    ) {
        this->skip_before_first_frame_marker = skip_before_first_frame_marker;
        this->skip_after_last_frame_marker  = skip_after_last_frame_marker;
        this->reading_routine                = reading_routine;
        this->marker_line_start              = marker_line_start;
        this->marker_line_stop               = marker_line_stop;
        this->marker_frame_start             = std::move(marker_frame_start);
        this->marker_event_type              = marker_event_type;
        this->n_pixel_per_line               = n_pixel_per_line;
        this->n_lines                        = n_lines;
        this->bidirectional_scan             = bidirectional_scan;
        this->split_by_channel               = split_by_channel;
        this->use_pixel_markers              = use_pixel_markers;
        this->marker_pixel                   = marker_pixel;
        this->build_pixels                   = build_pixels;
    }
};


/// Container-agnostic CLSM imaging metadata parsed from a TTTR header.
///
/// All fields are decoded from the header tags of whichever container the data
/// lives in (PicoQuant PTU/HT3, Becker & Hickl SPC-130 sidecar, ...) into one
/// uniform representation. The marker channels are normalized: whatever the
/// source container stores (PTU stores an index and needs 2^(idx-1), HT3 stores
/// the routing channel directly), the fields here always hold the actual
/// routing-channel values that the record stream uses.
struct CLSMImageInfo {
    /// Source container type (see TTTRHeaderTypes.h, e.g. PQ_PTU_CONTAINER)
    int container_type = -1;

    /// Number of pixels per line (ImgHdr_PixX)
    int n_pixel = 0;

    /// Number of lines per frame (ImgHdr_PixY)
    int n_lines = 0;

    /// Number of frames (ImgHdr_MaxFrames; 0 when not recorded)
    int n_frames = 0;

    /// Raster dimensionality (ImgHdr_Dimensions, typically 2 or 3)
    int dimensions = 0;

    /// Routing channel of the line-start marker
    int marker_line_start = 0;

    /// Routing channel of the line-stop marker
    int marker_line_stop = 0;

    /// Routing channel(s) of the frame-start markers
    std::vector<int> marker_frame_start = {};

    /// Event type that marks a marker event (usually 1)
    int marker_event_type = 0;

    /// Photons are binned by pixel-clock marker events rather than by dwell
    /// time. Becker & Hickl records this as SP_PIX_CLK in the .set sidecar,
    /// normalized to the BH_UsePixelClock header tag.
    bool use_pixel_markers = false;

    /// Skip events before the first frame marker (BH SPC scans start mid-frame).
    bool skip_before_first_frame_marker = false;

    /// Reading routine implied by the header (CLSM_DEFAULT when not indicated).
    /// A BH SPC measurement records BH_SPC_ReadingRoutine, which selects
    /// CLSM_BH_SPC130 together with that instrument's marker conventions.
    int reading_routine = CLSM_DEFAULT;

    /// Raw, undecoded ImgHdr_LineStart / ImgHdr_LineStop values. The default
    /// routine decodes PTU marker *indices* into routing channels (2^idx), but
    /// the Leica SP8 routine uses the raw values, so both are kept.
    int marker_line_start_raw = 0;
    int marker_line_stop_raw = 0;

    /// Whether the header actually carried line-marker tags.
    bool has_line_markers = false;

    /// Nominal dwell time per pixel in seconds (ImgHdr_TimePerPixel)
    double time_per_pixel_s = 0.0;

    /// Nominal line scan frequency in Hz (ImgHdr_LineFrequency)
    double line_frequency_hz = 0.0;

    /// Macro-time clock resolution in seconds (MeasDesc_GlobalResolution)
    double macro_time_resolution_s = 0.0;

    /// Micro-time clock resolution in seconds (MeasDesc_Resolution)
    double micro_time_resolution_s = 0.0;

    /// Physical pixel size in microns (ImgHdr_PixResol)
    double pixel_resolution_um = 0.0;

    /// Scan start coordinates (ImgHdr_X0/Y0/Z0)
    double x0 = 0.0;
    double y0 = 0.0;
    double z0 = 0.0;

    /// Scan acceleration (ImgHdr_Acceleration)
    double acceleration = 0.0;

    /// Scan direction (ImgHdr_ScanDirection)
    int scan_direction = 0;

    /// Bidirectional scan flag (ImgHdr_BiDirect)
    bool bidirectional_scan = false;

    /// PicoQuant hardware identifier (ImgHdr_Ident)
    int ident = 0;

    /// True when geometry could be read from the header
    bool is_valid() const { return n_pixel > 0 && n_lines > 0; }

    /// Dwell time per magnified pixel in macro-time units
    /// (rounds time_per_pixel_s / macro_time_resolution_s).
    unsigned long long pixel_duration_macro() const {
        if (macro_time_resolution_s <= 0.0) return 0;
        return static_cast<unsigned long long>(
                std::llround(time_per_pixel_s / macro_time_resolution_s));
    }

    /// Line duration in macro-time units (pixel_duration * n_pixel).
    unsigned long long line_duration_macro() const {
        return static_cast<unsigned long long>(n_pixel) * pixel_duration_macro();
    }

    /// Parse CLSM imaging metadata from a TTTR header. Handles the marker
    /// encoding differences between containers (PTU 2^idx vs HT3 raw) and the
    /// geometry/calibration tags common to imaging acquisitions.
    static CLSMImageInfo from_header(TTTRHeader* header);
};


/// @brief An image of a laser scanning microscope made from TTTR data: frames of lines of pixels, every pixel with the indices of its photons.
///
/// `image = tttrlib.CLSMImage(tttr, channels=[0, 1])` takes the scan settings (markers,
/// pixels per line) from the header of the file, builds frames and lines from the markers
/// and puts the photons of the routing channels into the pixels; without `channels` all
/// used channels are taken. `micro_time_ranges=[(start, stop)]` keeps the photons with
/// start <= micro time <= stop (micro time channels; both ends belong to the range).
/// `split_by_channel=True` makes one block of frames per channel.
///
/// First calls: `image.intensity` (counts; frames x lines x pixels), `image.shape`,
/// `image.get_mean_lifetime(tttr)`, `image.get_phasor(tttr)`,
/// `image.get_fluorescence_decay(tttr)`. `image[i]` is a CLSMFrame.
class CLSMImage {

    friend class CLSMFrame;
    friend class CLSMLine;
    friend class CLSMPixel;

private:

    CLSMSettings settings;

    /// Imaging metadata parsed from the TTTR header at construction time.
    /// Populated whenever the header carries CLSM imaging tags (see
    /// CLSMImageInfo::from_header); stays default-constructed otherwise.
    CLSMImageInfo image_info_;

    /// Used to tack if the CLSMImage is in a filled state
    bool _is_filled_ = false;

    /// Tracks whether per-pixel containers have been allocated. When
    /// build_pixels=false the constructor defers this; ensure_pixels_built()
    /// materializes them lazily the first time a pixel-consuming op runs.
    bool _pixels_ready_ = false;

    /// Cached per-pixel raw moments, shared by the mean-lifetime and
    /// mean-micro-time (FastLifetime) images: m0 = photon count, m1 = integer
    /// sum of micro times. Both are independent of the IRF, the background and
    /// the micro-time resolution, so a changed IRF / background / resolution
    /// only re-runs the O(pixels) correction, not a photon rescan. The mean
    /// micro time is m1/m0 (agrees with the legacy iterative mean to ~1e-15).
    /// Invalidated whenever pixel/mask content changes via invalidate_derived_caches().
    std::vector<double> _lt_m0_cache_, _lt_m1_cache_;
    bool _lt_cache_valid_ = false;
    bool _lt_cache_stacked_ = false;

    /// Cached per-pixel phasor sums: g = Sum cos(mt*2*pi*f), s = Sum sin(...),
    /// cnt = photon count. These depend on the modulation frequency (keyed
    /// below) but NOT on the IRF, whose calibration is a cheap output rotation.
    std::vector<double> _ph_g_cache_, _ph_s_cache_, _ph_cnt_cache_;
    bool _ph_cache_valid_ = false;
    bool _ph_cache_stacked_ = false;
    double _ph_cache_freq_ = 0.0;

    std::vector<CLSMFrame *> frames;

    // Channel layout: frames may be grouped by channel. If only one channel, fall back to flat frames.
    size_t n_channels = 1;
    std::vector<size_t> channel_offsets; // starting frame index for each channel in 'frames'
    std::vector<size_t> channel_counts;  // number of frames per channel

    /// Optional per-pixel dwell times (lines x pixels, in macro time units),
    /// applied to every frame. Owned copy; empty when durations are uniform.
    std::vector<std::vector<double>> pixel_duration_matrix;

    /// Prefix sums of pixel_duration_matrix (same shape). Rebuilt whenever the
    /// matrix is set so fill() only needs a binary search per photon.
    std::vector<std::vector<double>> pixel_duration_cumsum;

    void rebuild_pixel_duration_cumsum();

    /// Bounds-checked access to the precomputed cumulative durations of a
    /// line. Returns nullptr when no durations are available for the line.
    const std::vector<double>* line_cumsum(size_t l) const{
        if(l >= pixel_duration_cumsum.size()) return nullptr;
        const std::vector<double>& c = pixel_duration_cumsum[l];
        return c.empty() ? nullptr : &c;
    }

    // ------------------------------------------------------------------
    // Lazy fill state. The primary representation of a filled image is a
    // packed per-event acceptance bitmask on the TTTR stream; the per-pixel
    // photon index vectors are materialized from it on demand. This keeps
    // fill() at the cost of one pass over the stream (~n_events/8 bytes)
    // until someone actually needs per-pixel indices.
    // Note: mask_tttr_ keeps the fill-time TTTR alive until the masks are
    // consumed or dropped. Lazy materialization is not thread-safe for
    // concurrent readers (same non-guarantee as the previous eager fill).
    // ------------------------------------------------------------------

    /// One mask per channel block (split fill) or a single mask
    std::vector<std::vector<uint64_t>> stream_masks_;

    /// Frames per channel block at fill time (split fill)
    size_t mask_block_size_ = 0;

    /// True when stream_masks_ holds one mask per channel block
    bool mask_split_ = false;

    /// The TTTR stream the masks were built on (fill may receive a stream
    /// different from the stored tttr member)
    std::shared_ptr<TTTR> mask_tttr_;

    /// True when the per-pixel index vectors reflect the fill state
    /// (an empty image counts as materialized)
    bool pixels_materialized_ = true;

    /// Sticky: set once a frame/line/pixel handle escaped to the caller;
    /// from then on fill() materializes eagerly so held handles stay valid
    bool pixel_access_observed_ = false;

    void ensure_pixels_materialized();

    void materialize_pixel_handles(){
        pixel_access_observed_ = true;
        ensure_pixels_materialized();
    }

    void drop_stream_masks(){
        stream_masks_.clear();
        stream_masks_.shrink_to_fit();
        mask_tttr_.reset();
        mask_block_size_ = 0;
        mask_split_ = false;
    }

    /// Insert the photons selected by 'masks' into the pixels (never clears)
    void consume_masks_into_pixels(
            const std::vector<std::vector<uint64_t>>& masks,
            size_t block_size, bool split, std::shared_ptr<TTTR> tttr_data);

    /// Fused intensity from the stored stream masks (no materialization)
    void get_intensity_from_masks(unsigned short** output, int* dim1, int* dim2, int* dim3);

    /// As get_intensity_from_masks, with 32-bit counters (no wrap at 65536).
    void get_intensity_from_masks_u32(unsigned int** output, int* dim1, int* dim2, int* dim3);

    /// Counter-width-generic implementation behind the two above.
    /// Instantiated for unsigned short and unsigned int in CLSMImage.cpp.
    template<typename T>
    void get_intensity_from_masks_t(T** output, int* dim1, int* dim2, int* dim3);

    /*!
     * Visit every accepted photon of the stored stream masks together with
     * its pixel assignment: visit(f_idx, l_idx, line, pixel_nbr, event_i).
     * Photons are visited in ascending event order per line; frames are
     * iterated in ascending order when parallel_frames is false (required by
     * order-dependent accumulations such as running means), otherwise the
     * frame loop runs under OpenMP. Defined in CLSMImage.cpp — all
     * instantiations live there.
     */
    template<typename Visitor>
    void for_each_mask_photon(bool parallel_frames, Visitor&& visit);

    void remove_incomplete_frames();

    void create_pixels_in_lines();

    /// Allocate per-pixel containers if they were deferred (build_pixels=false).
    /// Idempotent; a no-op once pixels are materialized.
    void ensure_pixels_built();

    /// Drop the cached per-pixel moment and phasor sums and free their memory (call when
    /// pixel/mask content changes so the next lifetime / micro-time / phasor call rebuilds).
    void invalidate_derived_caches() {
        _lt_cache_valid_ = false;
        _ph_cache_valid_ = false;
        // clear() would keep the memory: 40 bytes per pixel and frame
        for (auto* v : {&_lt_m0_cache_, &_lt_m1_cache_, &_ph_g_cache_, &_ph_s_cache_, &_ph_cnt_cache_})
            std::vector<double>().swap(*v);
    }

    /// Build (if stale) the shared per-pixel moment cache (m0, m1, iterative
    /// micro-time mean) for the given stacking, from the stream masks or the
    /// materialized pixel indices.
    void ensure_moment_cache(TTTR* tttr_data, bool stack_frames);

    /// Build (if stale) the per-pixel phasor sums for the given stacking and
    /// modulation frequency.
    void ensure_phasor_cache(TTTR* tttr_data, bool stack_frames, double frequency);

protected:

    /// The number of frames in an CLSMImage
    size_t n_frames = 0;

    /// The number of lines per frames
    size_t n_lines = 0;

    /// The number if pixels per line
    size_t n_pixel = 0;

    /// Pointer to tttr data that used to construct the Image
    std::shared_ptr<TTTR> tttr = nullptr;

    void create_frames(bool clear_first = true);

    void create_lines();

    void determine_number_of_lines();

    // Recompute channel grouping from per-frame selection flags (channel flip)
    void compute_channel_layout();

public:

    /*!
     * \brief Set per-pixel dwell times used by fill() to assign photons to pixels.
     *
     * The matrix is indexed as durations[line][pixel], is given in macro time
     * units, and applies to every frame. The values are copied; cumulative
     * sums are precomputed once so filling stays fast. Pass an empty vector
     * to return to uniform pixel durations.
     */
    void set_pixel_duration_matrix(const std::vector<std::vector<double>>& durations);

    /*!
     * \brief Set per-pixel dwell times from a flat row-major 2D array.
     *
     * @param data Row-major matrix of dwell times (macro time units), copied.
     * @param nx   Number of lines.
     * @param ny   Number of pixels per line.
     */
    void set_pixel_duration_matrix(double* data, int nx, int ny);

    /*!
     * \brief Get the per-pixel dwell times as a newly allocated flat row-major
     *        2D array (nx lines, ny pixels per line). Outputs nullptr / 0 when
     *        no matrix is set. The caller owns the array.
     */
    void get_pixel_duration_matrix(double** data, int* nx, int* ny) const;

    /// Per-pixel dwell time matrix (lines x pixels); empty when uniform.
    const std::vector<std::vector<double>>& get_pixel_duration_matrix() const;

    /// True when a per-pixel dwell time matrix is set.
    bool has_non_uniform_durations() const;

    /// Cumulative dwell times of one line (empty when out of range or unset).
    /// The durations apply to all frames; frame_idx only needs to be >= 0.
    std::vector<double> get_cumulative_durations(int frame_idx, int line_idx) const;

    /*!
     * \brief Compute an intensity image directly from a per-event acceptance
     *        bitmask on the TTTR stream, without filling pixels ("virtual fill").
     *
     * Instead of storing photon indices in every pixel (fill + get_intensity),
     * a packed acceptance bitmask (one bit per TTTR event; photon type,
     * channel and micro time acceptance) is built in a single pass and the
     * photons are scatter-added into the intensity image on the fly. The
     * pixels of the image are not modified. Uses the line event ranges of the
     * existing image structure; pixel-marker binning (use_pixel_markers) is
     * not supported here.
     *
     * @param[out] output Intensity image (frames x lines x pixel), allocated by the function.
     * @param[out] dim1 Number of frames.
     * @param[out] dim2 Number of lines.
     * @param[out] dim3 Number of pixels per line.
     * @param tttr_data TTTR stream (uses the stored tttr when nullptr).
     * @param channels Routing channels (all used channels when empty).
     * @param micro_time_ranges Optional inclusive micro time ranges.
     */
    void get_intensity_masked(
            unsigned short **output, int *dim1, int *dim2, int *dim3,
            std::shared_ptr<TTTR> tttr_data = nullptr,
            std::vector<int> channels = std::vector<int>(),
            std::vector<std::pair<int,int>> micro_time_ranges =
                    std::vector<std::pair<int,int>>()
    );

    /*!
     * \brief Get the sorted TTTR indices of all photons contained in the image.
     *
     * Union over all pixels (all channel blocks in split mode). Derived from
     * the stream acceptance bitmask when the image has not been materialized,
     * otherwise aggregated from the pixels. The output array is allocated by
     * the function.
     */
    void get_tttr_indices(int** output, int* n_output);

    /*!
     * \brief Get per-photon positions with exact fractional x coordinates
     *
     * This method extracts frame, line, exact fractional x, line index, and TTTR event
     * indices for all photons. The x coordinate is computed exactly from macro times
     * within each line, giving sub-pixel resolution along the fast scan axis.
     *
     * @param tttr                    TTTR object for macro time access
     * @param out_frame               Output frame indices (n_photons), caller must free
     * @param out_line                Output line indices (n_photons), caller must free
     * @param out_x_exact             Output exact fractional x coordinates (n_photons), caller must free
     * @param out_y_line              Output y line coordinates (n_photons), caller must free
     * @param out_event_idx           Output TTTR event indices (n_photons), caller must free
     * @param n_photons               Output number of photons
     */
    void get_photon_positions(
        TTTR* tttr,
        int** out_frame,
        int** out_line,
        double** out_x_exact,
        double** out_y_line,
        int** out_event_idx,
        int* n_photons
    );

    /// @brief Gives the TTTR object that the image keeps.
    ///
    /// It is the object the image was made from, or the one given to `set_tttr`.
    /// `fill` and `get_intensity_masked` use it when they get no TTTR object.
    /// @return the TTTR object; None if the image has none
    std::shared_ptr<TTTR> get_tttr(){
        return tttr;
    }

    /// @brief Sets the TTTR object that the image keeps.
    ///
    /// Frames, lines and the photons in the pixels stay as they are; call `fill` to
    /// put the photons of the given object into the pixels. The photon indices of the
    /// image are only right for data with the same events in the same order.
    /// @param v TTTR object that the image uses from this call on
    void set_tttr(std::shared_ptr<TTTR> v){
        tttr = v;
    }

    /// @brief Gives the scan settings the image was made with.
    ///
    /// They hold the reading routine, the marker numbers of frame start, line start
    /// and line stop, the number of pixels per line and the switches given to the
    /// constructor, as the image resolved them from the header and the arguments.
    /// @return the CLSMSettings of the image (read only; it belongs to the image)
    const CLSMSettings* get_settings(){
        return &settings;
    }

    /// Imaging metadata parsed from the TTTR header (geometry, markers,
    /// pixel/line timing, physical calibration). Container-agnostic.
    CLSMImageInfo get_image_info() const {
        return image_info_;
    }

    /*!
     * \brief The kind of every record of this image's TTTR data (CLSMRecordKind).
     *
     * Uses the marker settings this image resolved from the file header and
     * its reading routine, so a record is called a line marker exactly when
     * the image reconstruction treats it as one.
     *
     * @param output   Per-record kinds (CLSMRecordKind), one per TTTR record.
     * @param n_output Number of records.
     */
    void get_record_kinds(signed char** output, int* n_output);

    /*!
     * \brief Classify every record of a TTTR object as photon or marker kind.
     *
     * A record whose event type is RECORD_PHOTON is a photon. A marker is a
     * frame, line-start, line-stop or pixel marker when it matches the
     * corresponding setting the way the frame/line/pixel edge search matches
     * it (routing channel; micro-time bits on channel marker_event_type for
     * CLSM_SP8), and an "other" marker otherwise. Pass the settings of a
     * CLSMImage built on the same data (CLSMImage::get_settings) to classify
     * by the conventions the file header implies.
     *
     * @param output   Per-record kinds (CLSMRecordKind).
     * @param n_output Number of records.
     * @param tttr     The TTTR data.
     * @param settings The marker settings (reading routine, marker channels).
     */
    static void classify_records(
            signed char** output, int* n_output,
            TTTR* tttr, CLSMSettings settings
    );

    /*!
     * \brief classify_records on raw record arrays (the ``*_events`` form).
     *
     * The three arrays are the per-record event types, routing channels and
     * micro times (TTTR::get_event_type, get_routing_channel, get_micro_times)
     * and must have the same length; the shortest length is used otherwise.
     */
    static void classify_records_events(
            signed char** output, int* n_output,
            signed char* event_types, int n_event_types,
            signed char* routing_channels, int n_routing_channels,
            unsigned short* micro_times, int n_microtimes,
            CLSMSettings settings
    );

    /// Get the number of frames in the CLSMImage
    size_t size(){
        return frames.size();
    }

    /// Vector containing the tttr indices of the frame markers
    std::vector<int> marker_frame;

    /// Defines the marker for a line start
    int marker_line_start;

    /// Defines the marker for a line stop
    int marker_line_stop;

    /// The event type used for the marker
    int marker_event;

    std::string reading_routine = "default";

    /// CLSM TTTR data starts can have incomplete frame. Thus skipping
    /// data can make sense
    bool skip_before_first_frame_marker = false;
    bool skip_after_last_frame_marker = false;

    /*!
     * \brief Split frames by routing channel.
     *
     * Duplicates each original frame for every routing channel, creating separate
     * frame copies that can be filled independently per channel. This is useful for
     * multi-channel CLSM data where you want to separate photons by routing channel.
     *
     * After calling this method:
     * - settings.split_by_channel is set to true
     * - n_frames is multiplied by the number of channels
     * - Each channel block is marked with channel flip flags
     * - Original frames are replaced with empty copies (structure preserved)
     *
     * @param channels            List of routing channels to split by.
     * @param tttr_data           TTTR data pointer (uses stored tttr if nullptr).
     * @return                    The channel block size (original number of frames).
     */
    size_t split_frames_by_channel(
            const std::vector<int>& channels,
            std::shared_ptr<TTTR> tttr_data = nullptr
    );

    /*!
     * \brief Fills the time-tagged time-resolved (TTTR) indices of the pixels with the
     *        indices of the photons that fall within each pixel.
     *
     * This function processes the TTTR data to associate routing channels with pixels based
     * on specified criteria. The TTTR indices of the channels within each pixel are stored.
     *
     * @param tttr_data           Pointer to the TTTR object containing the data to be
     *                            processed (default is nullptr).
     * @param channels            List of routing channels. Events that have routing
     *                            channels in this vector are added to pixels of corresponding
     *                            time.
     * @param clear               If set to true (default), the pixels are cleared before
     *                            being filled. If set to false, new TTTR indices are added
     *                            to the pixels.
     * @param micro_time_ranges   List of pairs representing micro-time ranges. If provided,
     *                            only events within these ranges are considered.
     *                            Can be a single range list (applied to all channels) or
     *                            a vector of range lists (one per channel).
     * @param micro_time_bitmap   Pre-computed bitmap for micro-time filtering (65536 elements).
     *                            If provided (not nullptr), this is used instead of micro_time_ranges.
     *                            - If n_micro_time_bitmap == 65536: single bitmap for all channels
     *                            - If n_micro_time_bitmap == 65536 * n_channels: per-channel bitmaps
     * @param n_micro_time_bitmap Size of the bitmap array (65536 for single, 65536*n_channels for per-channel).
     */
    void fill(
            std::shared_ptr<TTTR> tttr_data = nullptr,
            std::vector<int> channels = std::vector<int>(),
            bool clear = true,
            const std::vector<std::pair<int,int>> &micro_time_ranges = std::vector<std::pair<int,int>>(),
            bool* micro_time_bitmap = nullptr,
            int n_micro_time_bitmap = 0
    );

    /*!
     * \deprecated Use the 'fill' function instead.
     * \brief Fills the time-tagged time-resolved (TTTR) indices of the pixels with the
     *        indices of the channels that fall within each pixel.
     *
     * This function is deprecated in favor of 'fill'. It processes the TTTR data to
     * associate routing channels with pixels based on specified criteria. The TTTR indices
     * of the channels within each pixel are stored.
     *
     * @param tttr_data           Pointer to the TTTR object containing the data to be
     *                            processed.
     * @param channels            List of routing channels. Events that have routing
     *                            channels in this vector are added to pixels of corresponding
     *                            time.
     * @param clear_pixel         If set to true (default), the pixels are cleared before
     *                            being filled. If set to false, new TTTR indices are added
     *                            to the pixels.
     * @param micro_time_ranges   List of pairs representing micro-time ranges. If provided,
     *                            only events within these ranges are considered.
     */
    void fill_pixels(
            std::shared_ptr<TTTR> tttr_data,
            std::vector<int> channels,
            bool clear_pixel = true,
            std::vector<std::pair<int,int>> micro_time_ranges = std::vector<std::pair<int,int>>()
    ){
        std::clog << "WARNING: 'fill_pixels' deprecated.  Use 'fill'." << std::endl;
        fill(tttr_data, channels, clear_pixel, micro_time_ranges);
    }

    /*!
     * \brief Clears the time-tagged time-resolved (TTTR) indices stored in the pixels.
     */
    void clear();

    /*!
     * \deprecated Use the 'clear' function instead.
     * \brief Clears the time-tagged time-resolved (TTTR) indices stored in the pixels.
     *
     * This function is deprecated in favor of 'clear'. It removes the stored TTTR indices
     * from the pixels.
     */
    void clear_pixels(){
        std::clog << "WARNING: 'clear_pixels' deprecated.  Use 'clear'." << std::endl;
        clear();
    }

    /*!
     * \brief Strips time-tagged time-resolved (TTTR) indices from all pixels in the image.
     *
     * This function removes specified TTTR indices from all pixels in the image. It assumes
     * that each TTTR index is present only once in the image.
     *
     * @param tttr_indices List of TTTR indices to be removed from the pixels.
     * @param offset       Offset value added to the TTTR indices before removal
     *                     (default is 0).
     */
    void strip(const std::vector<int> &tttr_indices, int offset = 0);

    /*!
     * \brief Computes an image where pixels represent correlation curves.
     *
     * This function calculates a correlation image where each pixel corresponds to a
     * correlation curve. The resulting image is determined by the specified parameters
     * and is stored in the provided output array.
     *
     * @param output                Pointer to the array that will contain the correlation
     *                              image. The array is allocated by the function.
     * @param dim1                  Number of correlation curves in the image (frames or
     *                              time bins).
     * @param dim2                  Number of lines per frame in the correlation image.
     * @param dim3                  Number of pixels per line in the correlation image.
     * @param dim4                  Number of cascades in the correlation image.
     * @param tttr                  Shared pointer to the TTTR object containing the data.
     * @param clsm_other            Pointer to another CLSMImage object (default is nullptr).
     * @param correlation_method    Method used for correlation computation (default is
     *                              "default").
     * @param n_bins                Number of bins used for correlation computation
     *                              (default is 50).
     * @param n_casc                Number of cascades in the correlation image
     *                              (default is 1).
     * @param stack_frames          If true, correlation curves are stacked into a single
     *                              image (default is false).
     * @param normalized_correlation If true, correlation curves are normalized
     *                              (default is false).
     * @param min_photons           Minimum number of photons required for correlation
     *                              computation (default is 2).
     */
    void get_fcs_image(
        float **output, int *dim1, int *dim2, int *dim3, int *dim4,
        std::shared_ptr<TTTR> tttr,
        CLSMImage *clsm_other = nullptr,
        std::string correlation_method = "default",
        int n_bins = 50,
        int n_casc = 1,
        bool stack_frames = false,
        bool normalized_correlation = false,
        int min_photons = 2
    );

    /*!
     * \brief Retrieves the frames stored in the CLSMImage.
     *
     * @return Vector of CLSMFrame pointers representing the frames in the CLSMImage.
     */
    std::vector<CLSMFrame *> get_frames() {
        materialize_pixel_handles();
        return frames;
    }

    /*!
     * \brief Computes an intensity image.
     *
     * This function calculates an intensity image and stores it in the provided output
     * array. The dimensions of the intensity image are returned in the output parameters.
     *
     * @param output Pointer to the array that will contain the intensity image. The array
     *               is allocated by the function.
     * @param dim1   Number of frames in the intensity image.
     * @param dim2   Number of lines per frame in the intensity image.
     * @param dim3   Number of pixels per line in the intensity image.
     */
    void get_intensity(unsigned short **output, int *dim1, int *dim2, int *dim3);

    /*!
     * \brief Computes an intensity image with 32-bit photon counters.
     *
     * Identical to get_intensity(), but per-pixel counts are neither truncated
     * nor wrapped at 65536. Prefer this for long acquisitions; get_intensity()
     * is retained unchanged for backward compatibility.
     *
     * @param output Pointer to the array that will contain the intensity image. The array
     *               is allocated by the function.
     * @param dim1   Number of frames in the intensity image.
     * @param dim2   Number of lines per frame in the intensity image.
     * @param dim3   Number of pixels per line in the intensity image.
     */
    void get_intensity_u32(unsigned int **output, int *dim1, int *dim2, int *dim3);

    /// Counter-width-generic implementation behind get_intensity/get_intensity_u32.
    /// Instantiated for unsigned short and unsigned int in CLSMImage.cpp.
    template<typename T>
    void get_intensity_t(T **output, int *dim1, int *dim2, int *dim3);

    /*!
     * \brief Computes an image stack where the value of each pixel corresponds to a histogram
     *        of micro times in each pixel. The micro times can be coarsened by integer
     *        numbers.
     *
     * This function calculates an image stack where each pixel represents a histogram of
     * micro times. The resulting image stack is stored in the provided output array, and
     * the dimensions of the image stack are returned in the output parameters.
     *
     * @param tttr_data           Pointer to a TTTR object.
     * @param output              Pointer to the output array of unsigned chars that will
     *                            contain the image stack. The array is allocated by the
     *                            function.
     * @param dim1                Number of frames in the image stack.
     * @param dim2                Number of lines per frame in the image stack.
     * @param dim3                Number of pixels per line in the image stack.
     * @param dim4                Number of micro time channels in the histogram.
     * @param micro_time_coarsening Constant used to coarsen the micro times. The default
     *                            value is 1, and the micro times are binned without
     *                            coarsening.
     * @param stack_frames        If true, the frames are stacked.
     * @param max_micro_time_channels If positive, cap the returned micro-time
     *                            axis at this many channels. This avoids
     *                            allocating unused bins beyond one excitation
     *                            period while the default (-1) preserves the
     *                            full hardware TAC axis.
     */
    void get_fluorescence_decay(
        TTTR *tttr_data,
        unsigned char **output, int *dim1, int *dim2, int *dim3, int *dim4,
        int micro_time_coarsening = 1,
        bool stack_frames = false,
        int max_micro_time_channels = -1
    );


    /*!
     * \brief Computes micro time histograms for the stacks of images and a selection of
     *        pixels. Photons in pixels that are selected by the selection array contribute
     *        to the returned array of micro time histograms.
     *
     * This function calculates micro time histograms for selected pixels in the image stack,
     * based on a provided mask. The resulting micro time histograms are stored in the
     * provided output array, and the dimensions of the output array are returned in the
     * output parameters.
     *
     * @param tttr_data         Pointer to a TTTR object.
     * @param mask              A stack of images used as a mask to select pixels.
     * @param dmask1            Number of frames in the mask.
     * @param dmask2            Number of lines in the mask.
     * @param dmask3            Number of pixels per line in the mask.
     * @param output            Pointer to the output array of unsigned int that contains the
     *                          micro time histograms. The array is allocated by the function.
     * @param dim1              Dimension of the output array, i.e., the number of stacks.
     * @param dim2              Dimension of the output array, i.e., the number of micro time
     *                          channels.
     * @param tac_coarsening    Constant used to coarsen the micro times.
     * @param stack_frames      If true, the frames are stacked.
     * @param channels          Optional routing channels. If non-empty, the output
     *                          holds one decay per channel (frames stacked),
     *                          vstacked as [n_channels][n_tac] with dim1 = n_channels;
     *                          photons on channels not listed are ignored. Empty
     *                          (default) keeps the per-frame behaviour above.
     */
    void get_decay_of_pixels(
        TTTR *tttr_data,
        uint8_t* mask, int dmask1, int dmask2, int dmask3,
        unsigned int **output, int *dim1, int *dim2,
        int tac_coarsening,
        bool stack_frames,
        std::vector<int> channels = std::vector<int>()
    );


    /*!
     * \brief Calculates an image stack where the value of each pixel corresponds to the
     *        mean micro time (in units of the micro channel resolution).
     *
     * Pixels with fewer than `minimum_number_of_photons` photons are discriminated and
     * written as -1 (a pixel with exactly the minimum is kept); a mean micro time is
     * never negative, so -1 is an unambiguous "no estimate" a caller can mask on.
     *
     * @param tttr_data               Pointer to a TTTR object.
     * @param output                  Pointer to the output array that will contain the
     *                                image stack. The array is allocated by the function.
     * @param dim1                    Returns the number of frames.
     * @param dim2                    Returns the number of lines.
     * @param dim3                    Returns the number of pixels per line.
     * @param microtime_resolution    Micro channel resolution (default is -1.0, which
     *                                means it will be obtained from the TTTR object).
     * @param minimum_number_of_photons The minimum number of photons in a micro time
     *                                (default is 2).
     * @param stack_frames            If true, the frames are stacked (default is false).
     *                                If stack frames is set to true, the mean arrival time
     *                                is computed using the TTTR indices of all pixels
     *                                (corresponding to the photon-weighted mean arrival time).
     */
    void get_mean_micro_time(
        TTTR *tttr_data,
        double **output, int *dim1, int *dim2, int *dim3,
        double microtime_resolution = -1.0,
        int minimum_number_of_photons = 2,
        bool stack_frames = false,
        bool correct_irf_offset = false
    );

    /*!
     * \brief Estimate the instrument-response (IRF) offset from the decay rise.
     *
     * Returns the position of the rising edge of the micro time histogram of all
     * photons: the first channel after channel 0 that holds at least half of the
     * counts of the fullest channel, times microtime_resolution. Subtracting
     * this offset from a mean-arrival-time image yields an IRF-referenced
     * FastLifetime image.
     *
     * @param tttr_data            TTTR stream (uses the stored one when nullptr).
     * @param microtime_resolution Micro-time resolution; if < 0 the header value
     *                             is used. The returned offset is in the same unit
     *                             as get_mean_micro_time (channel * resolution).
     */
    double get_decay_irf_offset(TTTR *tttr_data = nullptr,
                                double microtime_resolution = -1.0);


    /*!
     * \brief Computes the phasor values for every pixel.
     *
     * Pixels with at most `minimum_number_of_photons` photons are discriminated and
     * written as (g, s) = (-1, -1) -- outside the universal semicircle, so a caller
     * can mask on it.
     *
     * @param output                  Pointer to the output array that will contain the
     *                                image stack. The array is allocated by the function.
     * @param dim1                    Returns the number of frames.
     * @param dim2                    Returns the number of lines.
     * @param dim3                    Returns the number of pixels per line.
     * @param dim4                    Returns 2 (first is the g phasor value (cos),
     *                                second the s phasor (sin)).
     * @param tttr_data               Pointer to a TTTR object.
     * @param tttr_irf                Pointer to a TTTR object representing the Instrument
     *                                Response Function (IRF) (default is nullptr).
     * @param frequency               Frequency of the phasor in cycles per micro time
     *                                channel (default is -1: the micro time resolution
     *                                divided by the macro time resolution of the header).
     * @param minimum_number_of_photons A pixel needs more photons than this number,
     *                                with and without stacked frames (default is 2).
     * @param stack_frames            If true, the photons of all frames are added and one
     *                                frame is returned (default is false).
     * @param correct_irf_offset      If true and tttr_irf is nullptr, the phasor is turned
     *                                back by the phase of the rising edge of the decay of
     *                                all photons (get_decay_irf_offset).
     */
    void get_phasor(
        float **output, int *dim1, int *dim2, int *dim3, int *dim4,
        TTTR *tttr_data,
        TTTR *tttr_irf = nullptr,
        double frequency = -1,
        int minimum_number_of_photons = 2,
        bool stack_frames = false,
        bool correct_irf_offset = false
    );


    /*!
     * \brief Computes an image of average lifetimes.
     *
     * The average lifetimes are computed (not fitted) by the methods of moments
     * (Irvin Isenberg, 1973, Biophysical journal).
     *
     * Pixels with at most `minimum_number_of_photons` photons are discriminated and
     * written as 0.
     *
     * By default, the fluorescence lifetimes of the pixels are computed in units of
     * nanoseconds.
     *
     * @param tttr_data               Pointer to a TTTR object.
     * @param output                  Pointer to the output array that will contain the
     *                                image stack. The array is allocated by the function.
     * @param dim1                    Returns the number of frames.
     * @param dim2                    Returns the number of lines.
     * @param dim3                    Returns the number of pixels per line.
     * @param minimum_number_of_photons The minimum number of photons in a micro time
     *                                (default is 3).
     * @param tttr_irf                Pointer to a TTTR object of the Instrument Response
     *                                Function (IRF) (default is nullptr).
     * @param m0_irf                  The zero moment of the IRF (optional, default is 1.0).
     * @param m1_irf                  The first moment of the IRF (optional, default is 1.0).
     * @param stack_frames            If true, the frames are stacked (default is false).
     * @param background              Vector of background values (optional, default is an
     *                                empty vector).
     * @param m0_bg                   The zero moment of the background (optional, default is 0.0).
     * @param m1_bg                   The first moment of the background (optional, default is 0.0).
     * @param background_fraction     Fraction of the photons that is background. It needs `background`, a
     *                                histogram over the laser period, or its moments.
     *                                (default is -1.0, which disables discrimination).
     */
    void get_mean_lifetime(
            TTTR *tttr_data,
            double **output, int *dim1, int *dim2, int *dim3,
            int minimum_number_of_photons = 3,
            TTTR *tttr_irf = nullptr, double m0_irf = 1.0, double m1_irf = 1.0,
            bool stack_frames = false,
            std::vector<double> background = std::vector<double>(),
            double m0_bg = 0.0, double m1_bg = 0.0,
            double background_fraction = -1.0
    );

    /*!
     * \brief Convert three-dimensional coordinates (frame, line, pixel) to a one-dimensional index.
     *
     * This inline function calculates a unique one-dimensional index for a given set of
     * three-dimensional coordinates representing a position in an array.
     *
     * @param frame Index of the frame.
     * @param line  Index of the line within the frame.
     * @param pixel Index of the pixel within the line.
     * @return      One-dimensional index corresponding to the input coordinates.
     */
    inline int to1D(int frame, int line, int pixel) {
        size_t total = static_cast<size_t>(frame) * n_lines * n_pixel
                     + static_cast<size_t>(line) * n_pixel
                     + static_cast<size_t>(pixel);
        return static_cast<int>(total);
    }


    /*!
     * \brief Convert a one-dimensional index to three-dimensional coordinates (frame, line, pixel).
     *
     * This inline function calculates the three-dimensional coordinates (frame, line, pixel)
     * corresponding to a given one-dimensional index in an array.
     *
     * @param idx   One-dimensional index to be converted.
     * @return      Vector containing frame, line, and pixel indices in that order.
     */
    inline std::vector<int> to3D(int idx) {
        size_t denom = n_lines * n_pixel;
        size_t sidx = static_cast<size_t>(idx);
        int frame = static_cast<int>(sidx / denom);
        sidx -= static_cast<size_t>(frame) * denom;
        int line = static_cast<int>(sidx / n_pixel);
        int pixel = static_cast<int>(sidx % n_pixel);
        return std::vector<int>{frame, line, pixel};
    }


    /*!
     * \brief Get a pointer to a CLSMPixel object based on a one-dimensional index.
     *
     * This member function calculates the three-dimensional coordinates (frame, line, pixel)
     * corresponding to a given one-dimensional index and returns a pointer to the
     * corresponding CLSMPixel object.
     *
     * @param idx   One-dimensional index to determine the CLSMPixel.
     * @return      Pointer to the CLSMPixel object.
     */
    CLSMPixel* getPixel(unsigned int idx) {
        materialize_pixel_handles();
        size_t sidx = static_cast<size_t>(idx);
        size_t denom = n_lines * n_pixel;

        int frame = static_cast<int>(sidx / denom);
        sidx -= static_cast<size_t>(frame) * denom;
        int line = static_cast<int>(sidx / n_pixel);
        int pixel = static_cast<int>(sidx % n_pixel);

        CLSMFrame* s_frame = frames[static_cast<size_t>(frame)];
        CLSMLine*  s_line  = s_frame->lines[static_cast<size_t>(line)];
        CLSMPixel* s_pixel = &(s_line->pixels[static_cast<size_t>(pixel)]);
        return s_pixel;
    }


    /*!
     * \brief Get the number of frames in the CLSM image.
     *
     * This member function returns the number of frames in the CLSM image.
     *
     * @return The number of frames in the CLSM image.
     */
    int get_n_frames() const {
        return static_cast<int>(n_frames);
    }


    /*!
     * \brief Get the number of lines per frame in the CLSMImage.
     *
     * This member function returns the number of lines per frame in the CLSMImage.
     *
     * @return The number of lines per frame in the CLSMImage.
     */
    int get_n_lines() const {
        return static_cast<int>(n_lines);
    }


    /*!
     * \brief Get the number of pixels per line in a frame of the CLSMImage.
     *
     * This member function returns the number of pixels per line in a frame of the CLSMImage.
     *
     * @return The number of pixels per line in a frame of the CLSMImage.
     */
    int get_n_pixel() const {
        return static_cast<int>(n_pixel);
    }

    // Channel-aware accessors
    int get_n_channels() const {
        return static_cast<int>(n_channels);
    }

    /// @brief Gives the number of frames of one channel block.
    ///
    /// An image that is split by channel holds one block of frames per channel, in
    /// the order of the channels given to the constructor.
    /// @param ch number of the block, counted from 0 (not the routing channel number)
    /// @return number of frames of the block; 0 if there is no such block. For an
    ///         image that is not split: the number of all frames, for every ch
    int get_channel_frame_count(int ch) const {
        if (n_channels <= 1) return static_cast<int>(n_frames);
        if (ch < 0 || static_cast<size_t>(ch) >= channel_counts.size()) return 0;
        return static_cast<int>(channel_counts[static_cast<size_t>(ch)]);
    }

    /// Channel a flat frame index belongs to. Frames of one channel are stored
    /// as a contiguous block, so this is the inverse of get_frame_for_channel.
    /// Returns 0 for an unsplit image and -1 for an out-of-range index.
    int get_channel_of_frame(int frame) const {
        if (frame < 0) return -1;
        const size_t f = static_cast<size_t>(frame);
        if (n_channels <= 1) return f < frames.size() ? 0 : -1;
        for (size_t c = 0; c < channel_offsets.size(); ++c) {
            if (f >= channel_offsets[c] && f < channel_offsets[c] + channel_counts[c])
                return static_cast<int>(c);
        }
        return -1;
    }

    /// First flat frame index of a channel (see get_channel_of_frame).
    int get_channel_frame_offset(int ch) const {
        if (n_channels <= 1) return 0;
        if (ch < 0 || static_cast<size_t>(ch) >= channel_offsets.size()) return -1;
        return static_cast<int>(channel_offsets[static_cast<size_t>(ch)]);
    }

    /// The frame at a flat index over all channels; negative counts from the end.
    /// Throws std::out_of_range beyond the frames.
    CLSMFrame* frame_at(int i_frame) {
        const int n = static_cast<int>(frames.size());
        if (i_frame < 0) i_frame += n;
        if (i_frame < 0 || i_frame >= n)
            throw std::out_of_range("CLSMImage: frame index out of range");
        materialize_pixel_handles();
        return frames[i_frame];
    }

    // Channel+frame accessor
    /// @brief Gives one frame of one channel block.
    ///
    /// For an image that is not split by channel, ch is not used and frame counts
    /// over all frames. The frame belongs to the image.
    /// @param ch number of the channel block, counted from 0 (not the routing channel number)
    /// @param frame number of the frame in the block, counted from 0; negative numbers
    ///        do not count from the end
    /// @return the CLSMFrame; None if ch or frame is out of range
    CLSMFrame* get_frame_for_channel(int ch, int frame) {
        materialize_pixel_handles();
        if (n_channels <= 1) {
            // Fallback: interpret 'ch' as 0 and frame as flat index
            if (frame < 0) return nullptr;
            if (static_cast<size_t>(frame) >= frames.size()) return nullptr;
            return frames[static_cast<size_t>(frame)];
        }
        if (ch < 0) return nullptr;
        size_t c = static_cast<size_t>(ch);
        if (c >= channel_offsets.size()) return nullptr;
        size_t off = channel_offsets[c];
        size_t cnt = channel_counts[c];
        if (frame < 0) return nullptr;
        size_t f = static_cast<size_t>(frame);
        if (f >= cnt) return nullptr;
        return frames[off + f];
    }

    /*!
     * \brief Copy information from another CLSMImage object.
     *
     * Copies the information from another CLSMImage object, including pixel indices,
     * if the `fill` parameter is set to true (default is false).
     *
     * @param p2   The CLSMImage object from which information is copied.
     * @param fill If set to true (default is false), the time-tagged time-resolved
     *             indices of the pixels are copied.
     */
    void copy(const CLSMImage &p2, bool fill = false);

    /*!
     * \brief Append a CLSMFrame to the CLSM image.
     *
     * Appends a CLSMFrame to the CLSM image.
     *
     * @param frame The CLSMFrame to be appended.
     */
    void append(CLSMFrame *frame);

    /*!
     * \brief Move the content of the Pixels based on source and target pixel indices.
     *
     * The input is an interleaved array of source and target pixel indices.
     * A pixel index is a mapping from frames, lines, and pixel combination to an index.
     *
     * @param[in] input Pointer to an interleaved array containing source and target pixel indices.
     * @param[in] n_input Number of elements in the input array.
     */
    void transform(unsigned int* input, int n_input);

    /*!
     * \brief Rebin a CLSMImage.
     *
     * Rebinning redistributes photons and macro times in pixels.
     *
     * Note: Rebinning may alter the distribution of photons and macro times in the image.
     *
     * @param[in] bin_line Binning factor for lines.
     * @param[in] bin_pixel Binning factor for pixels within lines.
     */
    void rebin(int bin_line, int bin_pixel);




    /*!
     * \brief Crop the CLSMImage.
     *
     * Crop the image by specifying the range of frames, lines, and pixels to keep.
     *
     * @param[in] frame_start Starting frame index for cropping.
     * @param[in] frame_stop Stopping frame index for cropping.
     * @param[in] line_start Starting line index for cropping.
     * @param[in] line_stop Stopping line index for cropping.
     * @param[in] pixel_start Starting pixel index for cropping.
     * @param[in] pixel_stop Stopping pixel index for cropping.
     */
    void crop(
        int frame_start, int frame_stop,
        int line_start, int line_stop,
        int pixel_start, int pixel_stop
    );

    /**
     * Reshape the image from (n_frames × n_lines × n_pixel) into
     * (new_n_frames × new_n_lines × new_n_pixel). The total number of pixels
     * must remain constant. After calling reshape, pixel (f, l, p) in the old
     * layout moves to the new position in row‐major order.
     */
    void reshape(int new_n_frames, int new_n_lines, int new_n_pixel);

    /*!
     * \brief Stack frames in the CLSMImage.
     *
     * This function stacks the frames in the CLSMImage by summing the pixel values
     * of each corresponding pixel in all frames.
     */
    void stack_frames() {
        materialize_pixel_handles();
        drop_stream_masks();  // pixel contents change; masks are stale
        CLSMFrame* f0 = frames[0];
        for (unsigned int i = 1; i < n_frames; i++) {
            *f0 += *frames[i];
            delete frames[i];  // Free merged frame to avoid memory leak
        }
        frames.resize(1);
        n_frames = 1;
    }


    /*!
     * \brief Copy constructor for CLSMImage.
     *
     * Constructs a new CLSMImage by copying the content of another CLSMImage.
     *
     * @param[in] p2 The CLSMImage object from which the content is copied.
     * @param[in] fill If set to true (default is false), the time-tagged time-resolved
     * indices of the pixels are copied.
     */
    CLSMImage(const CLSMImage &p2, bool fill = false);

    /*!
     * \brief Constructs a CLSMImage object from TTTR data.
     *
     * Constructs a CLSMImage object from Time-Tagged Time-Resolved (TTTR) data, using
     * specified markers, settings, and optional source CLSMImage.
     *
     * @param[in] tttr_data Pointer to TTTR object containing the raw data.
     * @param[in] settings CLSMSettings object specifying parameters for image construction.
     * @param[in] source A CLSMImage object used as a template. All frames and lines are copied,
     * and empty pixels are created. If fill is set to true (default), the pixels get the photons of the
     * channels and micro time ranges. Without channels and ranges, the content of the pixels is copied.
     * @param[in] fill If set to true (default), the lines are filled with pixels containing either
     * the photons of the specified channels or the photons from the source CLSMImage instance.
     * @param[in] channels The channel number of the events used to fill the pixels.
     * @param[in] micro_time_ranges Vector of pairs specifying the micro time ranges.
     * @see CLSMSettings for more details on available settings.
     */
    explicit CLSMImage(
            std::shared_ptr<TTTR> tttr_data = nullptr,
            CLSMSettings settings = CLSMSettings(),
            CLSMImage *source = nullptr,
            bool fill = true,
            std::vector<int> channels = std::vector<int>(),
            std::vector<std::pair<int, int>> micro_time_ranges =
                    std::vector<std::pair<int, int>>()
    );

    ~CLSMImage(){
        for (auto& f : frames) {
            delete f;
        }
    }

    CLSMImage& operator=(const CLSMImage& other) {
        if (this != &other) {
            // Free existing resources
            for (auto& f : frames) {
                delete f;
            }
            frames.clear();
            // Copy new data
            copy(other, true);
        }
        return *this;
    }

    /*!
     * \brief Accessor for CLSMFrame at the specified index in CLSMImage.
     *
     * Returns a pointer to the CLSMFrame located at the given index in the frames vector.
     *
     * @param[in] i_frame Index of the desired CLSMFrame.
     * @return Pointer to the CLSMFrame at the specified index.
     */
    CLSMFrame* operator[](unsigned int i_frame) {
        materialize_pixel_handles();
        return frames[i_frame];
    }


    /*!
     * \brief Performs an image correlation spectroscopy analysis via FFTs for a set of frames.
     *
     * This function computes the image correlation for a set of frames, either specified
     * by an array or a CLSMImage object. It can compute image cross-correlation and image
     * auto-correlations based on the type of correlation specified by a vector of pairs.
     *
     * @param[out] output Array that will contain the Image Correlation Spectrscopy analysis (ICS).
     * @param[out] dim1 Number of frames in the ICS.
     * @param[out] dim2 Number of lines (line shifts) in the ICS.
     * @param[out] dim3 Number of pixels (pixel shifts) in the ICS.
     * @param[in] tttr_data Pointer to TTTR object containing the raw data (optional).
     * @param[in] clsm Optional pointer to a CLSMImage object.
     * @param[in] images Optional pointer to an image array.
     * @param[in] input_frames Number of frames in the image array.
     * @param[in] input_lines Number of lines in the image array.
     * @param[in] input_pixel Number of pixels per line in the image array.
     * @param[in] x_range Defines the region of interest (ROI) in the image (pixel).
     * @param[in] y_range Defines the ROI in y-direction (lines).
     * @param[in] frames_index_pairs Vector of integer pairs corresponding to frame numbers
     *                                 used for cross-correlation (default computes auto-correlation).
     * @param[in] subtract_average Specifies background correction: "stack" subtracts the average over all frames,
     *                              "frame" subtracts the average of each frame. Default is no correction.
     * @param[in] mask Stack of images used as a mask to select pixels (optional).
     * @param[in] dmask1 Number of frames; if smaller than ROI, the first mask frame
     *                      is applied to all ROI frames greater than dmask1.
     * @param[in] dmask2 Number of lines; if smaller than ROI, the outside region is
     *                      selected, and the mask is applied to all lines smaller than
     *                      dmask2.
     * @param[in] dmask3 Number of pixels per line in the mask.
     */
    static void compute_ics(
            double **output, int *dim1, int *dim2, int *dim3,
            std::shared_ptr<TTTR> tttr_data = nullptr,
            CLSMImage* clsm = nullptr,
            double *images = nullptr, int input_frames = -1, int input_lines = -1, int input_pixel = 1,
            std::vector<int> x_range = std::vector<int>({0, -1}),
            std::vector<int> y_range = std::vector<int>({0, -1}),
            std::vector<std::pair<int, int>> frames_index_pairs = std::vector<std::pair<int, int>>(),
            std::string subtract_average = "",
            uint8_t *mask = nullptr, int dmask1 = -1, int dmask2 = -1, int dmask3 = -1
    );


    /*!
     * \brief Copies a region of interest (ROI) from the input images, performs background
     *        correction, and stores the result in a new array.
     *
     * The ROI is defined by specifying ranges for pixels and lines. The function supports
     * various correction options, such as subtracting a constant background value,
     * clipping output values, and correcting by the mean intensity of frames.
     *
     * @param output        Pointer to the array that will contain the ROI. The array is
     *                      allocated by the function.
     * @param dim1          Number of frames in the output ROI.
     * @param dim2          Number of lines per frame in the output ROI.
     * @param dim3          Number of pixels per line in the output ROI.
     * @param clsm          Pointer to a CLSMImage object (default is nullptr).
     * @param x_range       Range (selection) of pixels for the ROI.
     * @param y_range       Range (selection) of lines for the ROI.
     * @param subtract_average If set to "stack," the mean image of the ROIs computed by
     *                        averaging over all frames is subtracted from each frame, and
     *                        the mean intensity of all frames and pixels is added to the
     *                        pixels. If set to "frame," the average of each frame is
     *                        subtracted from that frame. Default is no correction.
     * @param background    Constant number subtracted from each pixel.
     * @param clip          If true, values in the ROI are clipped to the range
     *                      [clip_min, clip_max] (default is false).
     * @param clip_max      Maximum value when output ROIs are clipped.
     * @param clip_min      Minimum value when output ROIs are clipped.
     * @param images        Input array of images used to define ROIs (default is nullptr).
     * @param n_frames      Number of frames in the input array images.
     * @param n_lines       Number of lines in the input array images.
     * @param n_pixels      Number of pixels per line in the input array images.
     * @param mask          Stack of images used to select pixels (default is nullptr).
     * @param dmask1        Number of frames; if smaller than ROI, the first mask frame
     *                      is applied to all ROI frames greater than dmask1.
     * @param dmask2        Number of lines; if smaller than ROI, the outside region is
     *                      selected, and the mask is applied to all lines smaller than
     *                      dmask2.
     * @param dmask3        Number of pixels per line in the mask.
     * @param selected_frames List of frames used to define the ROIs. If empty, all frames
     *                        in the input are used.
     */
    static void get_roi(
             double** output, int* dim1, int* dim2, int* dim3,
             CLSMImage* clsm = nullptr,
             std::vector<int> x_range=std::vector<int>({0,-1}),
             std::vector<int> y_range=std::vector<int>({0,-1}),
             std::string subtract_average = "",
             double background = 0.0,
             bool clip=false, double clip_max=1e6, double clip_min=-1e6,
             double *images = nullptr, int n_frames=-1, int n_lines=-1, int n_pixels=1,
             uint8_t *mask = nullptr, int dmask1 = -1, int dmask2 = -1, int dmask3 = -1,
             std::vector<int> selected_frames = std::vector<int>()
    );


    /*!
     * \brief Retrieves the time-tagged time-resolved (TTTR) indices of frame markers for
     *        a Leica SP8 microscope.
     *
     * This function analyzes a TTTR object to extract frame marker information. The frame
     * markers are identified by specified parameters, and the corresponding TTTR indices
     * are returned as a vector.
     *
     * @param tttr                        Pointer to the TTTR object that is inspected
     *                                   (default is nullptr).
     * @param start_event                 Starting event index for analysis (default is 0).
     * @param stop_event                  Stopping event index for analysis (default is -1,
     *                                   indicating the end of the TTTR data).
     * @param marker_frame_start         Vector specifying the frame markers to consider
     *                                   (default is {4, 6}).
     * @param marker_event_type           Event type associated with frame markers
     *                                   (default is 15).
     * @param reading_routine            Type of reading routine, e.g., CLSM_SP8
     *                                   (default is CLSM_SP8).
     * @param skip_before_first_frame_marker  If true, skip events before the first frame
     *                                   marker (default is false).
     * @param skip_after_last_frame_marker   If true, skip events after the last frame
     *                                   marker (default is false).
     * @return                            Vector of TTTR indices corresponding to frame
     *                                   markers.
     */
    static std::vector<int> get_frame_edges(
            TTTR* tttr = nullptr,
            int start_event = 0,
            int stop_event = -1,
            std::vector<int> marker_frame_start = std::vector<int>({4, 6}),
            int marker_event_type = 15,
            int reading_routine = CLSM_SP8,
            bool skip_before_first_frame_marker = false,
            bool skip_after_last_frame_marker = false,
            int marker_line_start = 0,
            int expected_n_lines = 0
    );

#ifndef SWIG
    /*!
     * \brief Retrieves frame boundaries with an explicit closing line marker.
     *
     * Opening line or pixel markers at the frame marker's macro time belong
     * to that frame regardless of their event ordering. A distinct line-stop
     * marker at the same time closes the preceding frame and must remain
     * there. Otherwise its stop is paired with the next line's start, giving
     * zero-duration lines and silently discarding their photons.
     *
     * The original overload and its binary symbol are retained for callers
     * without a closing-marker configuration. CLSM reconstruction supplies
     * its configured stop marker through this overload. Other arguments keep
     * the semantics documented for the original overload.
     *
     * This overload is C++-only; Python reconstruction passes its settings
     * internally while its original keyword-callable helper stays unchanged.
     *
     * @param marker_line_stop Closing marker routing channel. A negative value,
     *                         CLSM_MARKER_NO_STOP, or marker_line_start has no
     *                         distinct stop barrier (a single-channel line clock).
     */
    static std::vector<int> get_frame_edges(
            TTTR* tttr,
            int start_event,
            int stop_event,
            std::vector<int> marker_frame_start,
            int marker_event_type,
            int reading_routine,
            bool skip_before_first_frame_marker,
            bool skip_after_last_frame_marker,
            int marker_line_start,
            int expected_n_lines,
            int marker_line_stop
    );
#endif

    /*!
     * \brief Identifies line edges by reading start and stop markers in a time-tagged
     *        time-resolved (TTTR) dataset.
     *
     * This function analyzes a TTTR object to extract line edges based on specified
     * start and stop markers. The corresponding TTTR indices are returned as a vector.
     *
     * @param tttr                   Pointer to the TTTR object that is inspected.
     * @param start_event            Starting event index for analysis.
     * @param stop_event             Stopping event index for analysis.
     * @param marker_line_start      Marker value indicating the start of a line
     *                               (default is 1).
     * @param marker_line_stop       Marker value indicating the stop of a line
     *                               (default is 2).
     * @param marker_event_type      Event type associated with line markers
     *                               (default is 15).
     * @param reading_routine       Type of reading routine, e.g., CLSM_SP8
     *                               (default is CLSM_SP8).
     * @param marker_pixel           Routing channel of the pixel clock, or -1 for
     *                               none (default). Only consulted when the
     *                               hardware emits line starts without stops: the
     *                               pixel clock is then what closes the final
     *                               line, which start-to-start pairing alone has
     *                               to discard.
     * @return                       Vector of TTTR indices corresponding to line edges.
     */
    static std::vector<int> get_line_edges(
        TTTR* tttr,
        int start_event, int stop_event,
        int marker_line_start = 1, int marker_line_stop = 2,
        int marker_event_type = 15,
        int reading_routine = CLSM_SP8,
        int marker_pixel = -1
    );


    /*!
     * \brief Identifies line edges by reading a start marker and using line duration as
     *        the stop criterion in a time-tagged time-resolved (TTTR) dataset.
     *
     * This function analyzes a TTTR object to extract line edges based on a specified
     * start marker and line duration. The corresponding TTTR indices are returned as a
     * vector.
     *
     * @param tttr                   Pointer to the TTTR object that is inspected.
     * @param start_event            Starting event index for analysis.
     * @param stop_event             Stopping event index for analysis.
     * @param marker_line_start      Marker value indicating the start of a line
     *                               (default is 1).
     * @param line_duration          Duration of a line, used as the stop criterion
     *                               (default is 2).
     * @param marker_event_type      Event type associated with line markers
     *                               (default is 15).
     * @param reading_routine       Type of reading routine, e.g., CLSM_SP8
     *                               (default is CLSM_SP8).
     * @return                       Vector of TTTR indices corresponding to line edges.
     */
    static std::vector<int> get_line_edges_by_duration(
        TTTR* tttr,
        int start_event, int stop_event,
        int marker_line_start = 1,
        int line_duration = 2,
        int marker_event_type = 15,
        int reading_routine = CLSM_SP8
    );

    /*!
     * \brief Detect if BH SPC-130 Frame 1 has an extra initialization line.
     *
     * For BH SPC data, Frame 1 often has an extra partial line at the start
     * that should be skipped. This compares line marker counts between Frame 1 and Frame 2.
     *
     * @param tttr Pointer to TTTR data
     * @param frame_marker Frame marker routing channel (default 4)
     * @param line_marker Line marker routing channel (default 2)
     * @param marker_event_type Marker event type (default 1)
     * @return true if Frame 1 has one extra line marker compared to Frame 2
     */
    static bool detect_bh_frame1_extra_line(
        TTTR* tttr,
        int frame_marker = 4,
        int line_marker = 2,
        int marker_event_type = 1,
        int expected_n_lines = 0
    );


    /*!
     * \brief Obtains the duration of a line (in milliseconds) for a specified frame and line.
     *
     * This function calculates the duration of a line in milliseconds for a given frame and
     * line based on the time-tagged time-resolved (TTTR) data and header information.
     *
     * @param frame  Number of the frame in the image (default is 0).
     * @param line   Number of the line in the image (default is 0).
     * @return       Duration of the line in the selected frame in milliseconds. Returns -1.0
     *               if the TTTR object is not initialized or if frame and line indices are
     *               out of bounds.
     */
    double get_line_duration(int frame = 0, int line = 0){
        double re = -1.0;
        if(tttr != nullptr){
            if(frame < 0 || static_cast<size_t>(frame) >= frames.size()) return re;
            auto f = frames[frame];
            if(line < 0 || static_cast<size_t>(line) >= f->lines.size()) return re;
            auto header = tttr->get_header();

            auto l = f->lines[line];

            int start = l->get_start();
            int stop = l->get_stop();

            unsigned long long t_stop = tttr->get_macro_time_at(stop);
            unsigned long long t_start = tttr->get_macro_time_at(start);
            unsigned long long dt = t_stop - t_start;
            double res = header->get_macro_time_resolution() * 1000.0;
            re = dt * res;
        }
        return re;
    }

    /*!
     * \brief Obtains the duration of a pixel (in milliseconds) for a specified frame and line.
     *
     * This function calculates the duration of a pixel in milliseconds for a given frame and
     * line, based on the time-tagged time-resolved (TTTR) data, header information, and the
     * number of pixels per line.
     *
     * @param frame Selected frame number (default is 0).
     * @param line  Selected line number (default is 0).
     * @return      Duration of the pixel in the selected frame in milliseconds. Returns -1.0
     *              if the TTTR object is not initialized, or if frame and line indices are
     *              out of bounds.
     */
    double get_pixel_duration(int frame = 0, int line = 0){
        if(settings.n_pixel_per_line <= 0) return -1.0;
        double line_duration = get_line_duration(frame, line);
        if(line_duration < 0.0) return -1.0;
        return line_duration / settings.n_pixel_per_line;
    }

    /*!
     * \brief Get the total memory usage of the CLSMImage in bytes.
     *
     * This function calculates the total memory used by the CLSMImage, including:
     * - Frame, line, and pixel container overhead
     * - TTTR indices stored in pixels
     * - Range markers (start/stop) for frames, lines, and pixels
     *
     * @return Total memory usage in bytes.
     */
    size_t get_memory_usage_bytes() const;

    /*!
     * \brief Get detailed memory usage statistics for the CLSMImage.
     *
     * This function provides a breakdown of memory usage by component:
     * - overhead: Container and object overhead
     * - indices: TTTR photon indices storage
     * - ranges: Start/stop range markers
     *
     * @param[out] overhead Memory used by container overhead (bytes)
     * @param[out] indices Memory used by TTTR indices (bytes)
     * @param[out] ranges Memory used by range markers (bytes)
     */
    void get_memory_usage_detailed(
        size_t* overhead,
        size_t* indices,
        size_t* ranges
    ) const;

};


#endif //TTTRLIB_CLSMIMAGE_H
