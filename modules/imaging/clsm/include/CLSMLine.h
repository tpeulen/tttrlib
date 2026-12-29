// SPDX-License-Identifier: BSD-3-Clause
#include "Verbose.h"
#ifndef TTTRLIB_CLSMLINE_H
#define TTTRLIB_CLSMLINE_H

#include <vector>
#include "TTTR.h" /* TTTRRange */
#include "CLSMPixel.h"
#include "TTTRSelection.h"

/// @brief One scanned line of a CLSMFrame: its pixels, and the range of events of the line in the TTTR data.
///
/// A line comes from an image: `line = image[frame_number][line_number]`. `line[i]` is a
/// CLSMPixel and `len(line)` the number of pixels. A line is a TTTRSelection: `line.start`
/// and `line.stop` are the first and the last event of the line, and `line.tttr_indices`
/// gives all events between them, not only the photons that are in the pixels.
/// `line.pixel_duration` is the duration of one pixel (macro time clock ticks).
class CLSMLine : public TTTRSelection{

    friend class CLSMImage;
    friend class CLSMFrame;

private:

    std::vector<CLSMPixel> pixels;
    std::vector<double> pixel_durations;
    int pixel_duration = -1;
    std::shared_ptr<TTTR> _tttr = nullptr;

public:

    /// Get the number of pixels per line a frame of the CLSMImage
    size_t size() const override final{
        return pixels.size();
    }

/// @brief Gives the pixels of the line, in the order of the scan.
/// @return the list of CLSMPixel of the line. In Python it is a plain handle without
///         list functions: use `line[i]` and `len(line)` for the pixels
    std::vector<CLSMPixel>& get_pixels(){
        return pixels;
    }
    
/// @brief Gives the TTTR object of the line.
///
/// The image sets it when it builds the line. The line reads the macro times of its
/// first and last event from it for the duration of a pixel.
/// @return the TTTR object; None if the line has none
    std::shared_ptr<TTTR> get_tttr(){
        return _tttr;
    }

/// @brief Sets the TTTR object of the line.
///
/// The pixels and the range of events of the line stay as they are.
/// @param tttr TTTR object whose macro times give the duration of the line
    void set_tttr(std::shared_ptr<TTTR> tttr){
        _tttr = std::move(tttr);
    }

/// @brief Sets one duration for all pixels of the line.
///
/// `CLSMImage.fill` uses this duration to put the photons of the line into its pixels.
/// @param v duration of one pixel (macro time clock ticks). A negative value (the
///        default is -1) means: the time from the first to the last event of the
///        line, divided by the number of pixels
    void set_pixel_duration(int v){
        this->pixel_duration = v;
    }

/// @brief Stores a list of pixel durations in the line.
///
/// With a list that is not empty, `pixel_duration` gives its first entry and
/// `has_non_uniform_durations` is True. `CLSMImage.fill` does not read this list: to
/// fill an image with pixels of unequal duration, give the durations to
/// `CLSMImage.set_pixel_duration_matrix`.
/// @param durations one duration per pixel (macro time clock ticks); an empty list
///        removes the list
    void set_pixel_durations(const std::vector<double>& durations){
        this->pixel_durations = durations;
    }

/// @brief Gives the list of pixel durations stored with `set_pixel_durations`.
/// @return one duration per pixel (macro time clock ticks), in Python a tuple; empty
///         if no list was set
    const std::vector<double>& get_pixel_durations() const{
        return pixel_durations;
    }

/// @brief Tells whether the line has a list of pixel durations.
/// @return True if `set_pixel_durations` stored a list that is not empty (default False)
    bool has_non_uniform_durations() const{
        return !pixel_durations.empty();
    }

/// @brief Gives the running sum of the list of pixel durations.
///
/// Entry i is the time from the start of the line to the end of pixel i.
/// @return one sum per pixel (macro time clock ticks), in Python a tuple; empty if
///         no list was set with `set_pixel_durations`
    std::vector<double> get_cumulative_durations() const{
        if(pixel_durations.empty()){
            return {};
        }
        std::vector<double> cumulative;
        cumulative.resize(pixel_durations.size());
        double sum = 0.0;
        for(size_t i = 0; i < pixel_durations.size(); i++){
            sum += pixel_durations[i];
            cumulative[i] = sum;
        }
        return cumulative;
    }

    unsigned long long get_pixel_duration(){
        if(!pixel_durations.empty()){
            return static_cast<unsigned long long>(pixel_durations[0]);
        }
        if(pixel_duration < 0){
            if(_tttr && size() > 0){
                return (size_t) (get_duration(_tttr) / size());
            }
            return 0;
        } else{
            return pixel_duration;
        }
    }

    /// Like get_pixel_duration() but derives the per-pixel dwell time from an
    /// externally supplied pixel count (the image's n_pixel) instead of this
    /// line's materialized pixel vector size(). Identical to get_pixel_duration()
    /// once pixels are built (then size() == n_pixel), but also correct when the
    /// pixels were never allocated (the "virtual fill" intensity path).
    unsigned long long get_pixel_duration_for(size_t n_pixel){
        if(!pixel_durations.empty()){
            return static_cast<unsigned long long>(pixel_durations[0]);
        }
        if(pixel_duration < 0){
            if(_tttr && n_pixel > 0){
                return (size_t) (get_duration(_tttr) / n_pixel);
            }
            return 0;
        } else{
            return pixel_duration;
        }
    }

    CLSMLine(){
        set_dense(false);
    }

    CLSMLine(const CLSMLine& old_line, bool fill=true) : TTTRSelection(old_line){
        pixel_duration = old_line.pixel_duration;
        pixel_durations = old_line.pixel_durations;
        _tttr = old_line._tttr;
        pixels.resize(old_line.pixels.size());
        pixels = old_line.pixels;
        if(!fill){
            for(auto &p: pixels) p.clear();
        }
    }

    explicit CLSMLine(unsigned int line_start){
        set_dense(false);
        set_range(static_cast<int>(line_start), static_cast<int>(line_start));
    }

    CLSMLine(int line_start, unsigned int n_pixel){
        set_dense(false);
        set_range(line_start, line_start);
        pixels.resize(n_pixel);
    }

    virtual ~CLSMLine() = default;

    void append(CLSMPixel& pixel){
        pixels.emplace_back(pixel);
    }

    CLSMPixel* operator[](unsigned int i_pixel){
        return &pixels[i_pixel];
    }

/// @brief Cuts the line down to a range of its pixels.
///
/// The pixels pixel_start to pixel_stop - 1 stay; the others are removed with their
/// photons. The range of events of the line does not change. pixel_start must not be
/// above pixel_stop and pixel_stop must not be negative; the line does not check this.
/// @param pixel_start number of the first pixel that stays, counted from 0; a
///        negative number is taken as 0
/// @param pixel_stop number of the first pixel that is removed again; a number above
///        the number of pixels is taken as the number of pixels
    void crop(int pixel_start, int pixel_stop){
        pixel_stop = std::min(pixel_stop, (int) size());
        pixel_start = std::max(0, pixel_start);

        if (is_verbose()) {
        std::clog << "Crop line" << std::endl;
        std::clog << "-- Pixel range: " << pixel_start << ", " << pixel_stop << std::endl;
}

        pixels.erase(pixels.begin() + pixel_stop, pixels.end());
        pixels.erase(pixels.begin(), pixels.begin() + pixel_start);
    }

    CLSMLine& operator+=(const CLSMLine& rhs){
        for(size_t i = 0; i < pixels.size(); i++){
            pixels[i] += rhs.pixels[i];
        }
        return *this;
    }

    /*!
     * \brief Get the memory usage of this line in bytes.
     *
     * @return Total memory usage in bytes.
     */
    size_t get_memory_usage_bytes() const {
        size_t total = sizeof(CLSMLine);
        total += pixels.capacity() * sizeof(CLSMPixel);
        for (const auto& p : pixels) {
            total += p.get_memory_usage_bytes() - sizeof(CLSMPixel);
        }
        return total;
    }

};

#endif //TTTRLIB_CLSMLINE_H
