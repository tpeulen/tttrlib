// SPDX-License-Identifier: BSD-3-Clause
%{
#include "CLSMPixel.h"
#include "CLSMLine.h"
#include "CLSMFrame.h"
#include "CLSMImage.h"
#include "TTTR.h"
static int myErr = 0; // flag to save error state
%}

// Note: std_vector.i is already included in misc_types.i
// Only define custom vector templates for CLSM-specific types
%template(vector_CLSMFrame) std::vector<CLSMFrame*>;
%template(vector_CLSMLine) std::vector<CLSMLine*>;
%template(vector_CLSMPixel) std::vector<CLSMPixel*>;

%apply (unsigned char* INPLACE_ARRAY3, int DIM1, int DIM2, int DIM3) {
    (uint8_t* mask, int dmask1, int dmask2, int dmask3)
}
%apply (double* IN_ARRAY3, int DIM1, int DIM2, int DIM3) {
    (double *images, int input_frames, int input_lines, int input_pixel),
    (double *images_2, int input_frames_2, int input_lines_2, int input_pixel_2)
}
// Typemap for CLSMFrame::get_intensity (2D array output)
%apply (unsigned short** ARGOUTVIEW_ARRAY2, int* DIM1, int* DIM2) {
    (unsigned short** output, int* dim1, int* dim2)
}
// Typemap for CLSMFrame::get_intensity_u32 (2D array output, 32-bit counters).
// ARGOUTVIEWM (managed) so numpy takes ownership of the malloc'd buffer; the
// 3-D CLSMImage::get_intensity_u32 case is already covered by misc_types.i.
%apply (unsigned int** ARGOUTVIEWM_ARRAY2, int* DIM1, int* DIM2) {
    (unsigned int** output, int* dim1, int* dim2)
}

// Typemap for CLSMImage::get_memory_usage_detailed (size_t* output parameters)
%apply size_t *OUTPUT { size_t* overhead, size_t* indices, size_t* ranges }
// documentation see
// https://github.com/swig/swig/blob/6f2399e86da13a9feb436e3977e15d2b9738294e/Lib/typemaps/attribute.swg
%attribute(CLSMImage, int, n_frames, get_n_frames);
%attribute(CLSMImage, int, n_lines, get_n_lines);
%attribute(CLSMImage, int, n_pixel, get_n_pixel);
%attribute(CLSMImage, int, n_channels, get_n_channels);
%attribute(CLSMFrame, size_t, n_lines, size);
%attribute(CLSMLine, size_t, n_pixel, size);
%attribute(CLSMLine, unsigned long long, pixel_duration, get_pixel_duration);

// Python does not support overloading. Thus, ignore the copy constructor
%ignore CLSMImage();
%ignore CLSMImage(const CLSMImage& p2, bool fill=false);

// Keep the raw-pointer pixel-duration overloads C++-only; Python uses the
// nested-vector forms (VectorDouble_2D converts from nested lists)
%ignore CLSMImage::set_pixel_duration_matrix(double*, int, int);
%ignore CLSMImage::get_pixel_duration_matrix(double**, int*, int*) const;

%shared_ptr(CLSMImage)

// Release the Python GIL around the (OpenMP-parallelized) image fill, which
// touches no Python objects. Results are only returned once the fill completes.
TTTRLIB_NOGIL(CLSMImage::fill)      // src/CLSMImage.cpp:1394
TTTRLIB_NOGIL(CLSMImage::CLSMImage) // filling constructor calls fill() (src/CLSMImage.cpp:641)

// Frames, lines and pixels are pointers into their container; the returned
// proxies must keep it alive (the same use-after-free class as TTTR.header,
// BUGS 2026-08-11). SWIG returns the pointer vectors as tuples of element
// proxies, so each element carries its owner.
//
// Python-only: %pythonappend is an unknown directive to the R, Java and
// JavaScript backends, which parse this same file and stop at it.
#ifdef SWIGPYTHON
%pythonappend CLSMFrame::get_lines() %{
        for _e in (val or ()):
            _e._keepalive_owner = self
%}
%pythonappend CLSMImage::get_frames() %{
        for _e in (val or ()):
            _e._keepalive_owner = self
%}
%pythonappend CLSMImage::get_frame_for_channel(int, int) %{
        if val is not None:
            val._keepalive_owner = self
%}
#endif

%include "CLSMPixel.h"
%include "CLSMLine.h"
%include "CLSMFrame.h"
%include "CLSMImage.h"

// https://stackoverflow.com/questions/8776328/swig-interfacing-c-library-to-python-creating-iterable-python-data-type-from
%exception CLSMImage::__getitem__ {
    assert(!myErr);
    $action
    if (myErr) {
        myErr = 0; // clear flag for next time
        // You could also check the value in $result, but it's a PyObject here
        SWIG_exception(SWIG_IndexError, "Index out of bounds");
    }
}

%feature("docstring") CLSMImage::get_phasor_v "
Gives the phasor of every pixel as one flat sequence of numbers.

The same numbers as get_phasor without an IRF measurement, in the order frame,
line, pixel and then g and s: the value of pixel p of line l of frame f is at
position 2 * ((f * n_lines + l) * n_pixel + p) for g and one further for s.
A pixel with minimum_number_of_photons photons or fewer has g = s = -1.

Parameters
----------
* `tttr_data` :
    TTTR object with the micro times of the photons of the image
* `frequency` :
    modulation frequency (cycles per micro time channel). A negative value
    (default -1) takes the micro time resolution divided by the macro time
    resolution of the header: one cycle per macro time clock tick
* `minimum_number_of_photons` :
    a pixel needs more photons than this number (photons, default 2)
* `stack_frames` :
    True sums the photons of all frames into one frame (default False)
* `correct_irf_offset` :
    True turns every phasor back by the phase of the rising edge of the decay of
    all photons, the first channel that reaches half of the maximum (default False)

Returns
-------
in Python a tuple of floats of length frames * n_lines * n_pixel * 2; frames is
1 with stack_frames
";

%feature("docstring") CLSMImage::get_fluorescence_decay_v "
Gives the micro time histogram of every pixel as one flat sequence of counts.

The same numbers as get_fluorescence_decay, in the order frame, line, pixel,
micro time bin. Every count is kept in 8 bits: a bin with more than 255 photons
starts again at 0.

Parameters
----------
* `tttr_data` :
    TTTR object with the micro times of the photons of the image
* `micro_time_coarsening` :
    number of micro time channels per bin of the histogram (default 1)
* `stack_frames` :
    True sums the photons of all frames into one frame (default False)
* `max_micro_time_channels` :
    largest number of bins per pixel (bins). The default -1 gives all bins: the
    number of micro time channels of the header divided by micro_time_coarsening

Returns
-------
in Python a tuple of integers of length frames * n_lines * n_pixel * bins; frames
is 1 with stack_frames
";

%feature("docstring") CLSMImage::get_decay_of_pixels_v "
Gives the micro time histogram of the photons in the pixels that a mask selects,
as one flat sequence of counts.

The same numbers as get_decay_of_pixels without a channel list. All three
arguments after tttr_data must be given.

Parameters
----------
* `tttr_data` :
    TTTR object with the micro times of the photons of the image
* `mask` :
    numpy array (uint8) of the shape n_frames x n_lines x n_pixel of the image; the
    photons of a pixel are counted where the mask is not 0. With another shape a
    message goes to the error output and all counts are 0
* `tac_coarsening` :
    number of micro time channels per bin of the histogram
* `stack_frames` :
    True gives one histogram for all frames, False one histogram per frame

Returns
-------
in Python a tuple of integers (counts) of length histograms * bins, one histogram
after the other; bins is the number of micro time channels of the header divided
by tac_coarsening
";

%extend CLSMImage {

    // Cross-language phasor accessor. The native get_phasor() has a pointer-typed
    // default argument (TTTR* tttr_irf = nullptr) that R's SWIG overload dispatch
    // cannot resolve, so R could not call it. This wrapper takes only scalar
    // arguments and returns the phasor image flattened as [frame, line, pixel, 2]
    // (g and s interleaved per pixel), which every binding marshals as a plain
    // numeric vector. Length = n_frames*n_lines*n_pixel*2 (or n_lines*n_pixel*2
    // when stack_frames = true). The native get_phasor() is retained unchanged.
    std::vector<double> get_phasor_v(TTTR* tttr_data,
                                     double frequency = -1,
                                     int minimum_number_of_photons = 2,
                                     bool stack_frames = false,
                                     bool correct_irf_offset = false) {
        float* out = 0; int d1 = 0, d2 = 0, d3 = 0, d4 = 0;
        $self->get_phasor(&out, &d1, &d2, &d3, &d4, tttr_data, nullptr,
                          frequency, minimum_number_of_photons,
                          stack_frames, correct_irf_offset);
        size_t n = (size_t) d1 * d2 * d3 * d4;
        std::vector<double> v(n);
        for (size_t i = 0; i < n; ++i) v[i] = out[i];
        if (out) free(out);
        return v;
    }

    // Cross-language decay accessor, and the same story as get_phasor_v above:
    // SWIG's R overload dispatcher matches against the C++ parameter list, so it
    // tests the four output-pointer arguments that the array typemaps remove
    // from the R signature. Its argc branches end up off by one and only the
    // all-defaults call resolves -- which means a coarsening of 1, a
    // 268-million-element block. A plain vector return sidesteps all of it.
    //
    // Flattened [frame, line, pixel, tac] (or [line, pixel, tac] when
    // stack_frames = true). Returned as int rather than the native unsigned
    // char because a Java byte and an R integer are both signed, and a bin with
    // more than 127 counts would come back negative. The native
    // get_fluorescence_decay() is retained unchanged.
    std::vector<int> get_fluorescence_decay_v(TTTR* tttr_data,
                                              int micro_time_coarsening = 1,
                                              bool stack_frames = false,
                                              int max_micro_time_channels = -1) {
        unsigned char* out = 0; int d1 = 0, d2 = 0, d3 = 0, d4 = 0;
        $self->get_fluorescence_decay(tttr_data, &out, &d1, &d2, &d3, &d4,
                                      micro_time_coarsening, stack_frames,
                                      max_micro_time_channels);
        size_t n = (size_t) d1 * d2 * d3 * d4;
        std::vector<int> v(n);
        for (size_t i = 0; i < n; ++i) v[i] = out[i];
        if (out) free(out);
        return v;
    }

    // The masked decay, and the third method to need this treatment (see
    // get_phasor_v and get_fluorescence_decay_v): SWIG's R overload dispatcher
    // matches on the C++ parameter list, so the two output pointers make every
    // explicit call unresolvable from R. A vector return has none.
    //
    // The mask keeps its INPLACE_ARRAY3 mapping -- it is the only live user of
    // that typemap category in the library, and this is what exercises it.
    // Flattened [dim1, n_tac]. The native get_decay_of_pixels() is unchanged.
    //
    // No default arguments, deliberately. Defaults make SWIG emit overloads,
    // and an overload set brings back the R dispatcher this wrapper exists to
    // avoid -- worse here than for get_phasor_v, because the mask collapses
    // four C++ parameters into one R argument, so the dispatcher's argc
    // branches cannot line up for ANY call. One signature, one function, no
    // dispatch.
    std::vector<unsigned int> get_decay_of_pixels_v(
            TTTR* tttr_data,
            uint8_t* mask, int dmask1, int dmask2, int dmask3,
            int tac_coarsening,
            bool stack_frames) {
        unsigned int* out = 0; int d1 = 0, d2 = 0;
        $self->get_decay_of_pixels(tttr_data, mask, dmask1, dmask2, dmask3,
                                   &out, &d1, &d2, tac_coarsening, stack_frames);
        size_t n = (size_t) d1 * (size_t) d2;
        std::vector<unsigned int> v(n);
        for (size_t i = 0; i < n; ++i) v[i] = out[i];
        if (out) free(out);
        return v;
    }

    CLSMFrame* __getitem__(int i) {
        const int n = static_cast<int>($self->size());
        if (i < 0) i += n;
        if (i < 0 || i >= n){
            myErr = 1;
            return 0;
        }
        return (*($self))[i];
    }

    size_t __len__(){
        return $self->size();
    }

#ifdef SWIGPYTHON
    %pythoncode %{
        @property
        def tttr_indices(self):
            """Zero-copy access to TTTR indices as numpy array.
            
            Returns a view into C++ memory. The array is valid as long as this
            object exists. Store a reference to this object if you need the array
            to outlive the immediate scope.
            
            Example (safe):
                img = tttrlib.CLSMImage('file.ptu', fill=True)
                line = img[0][1]
                indices = line.tttr_indices  # Safe: 'line' and 'img' are alive
                
            Example (also safe - image keeps everything alive):
                img = tttrlib.CLSMImage('file.ptu', fill=True)
                indices = img[0][1].tttr_indices  # Safe: 'img' owns the line
            """
            return self.get_tttr_indices()
    %}

    %pythoncode "./ext/python/CLSMImage.py"
#endif
}

%exception CLSMFrame::__getitem__ {
    assert(!myErr);
    $action
    if (myErr) {
        myErr = 0; // clear flag for next time
        // You could also check the value in $result, but it's a PyObject here
        SWIG_exception(SWIG_IndexError, "Index out of bounds");
    }
}

%extend CLSMFrame {

    CLSMLine* __getitem__(int i) {
        if (i < 0){
            i = $self->size() + i;
        }
        if (i >= $self->size()){
            myErr = 1;
            return 0;
        }
        return (*($self))[i];
    }

    size_t __len__(){
        return $self->size();
    }
    
    CLSMFrame* copy(bool fill=true) {
        return new CLSMFrame(*$self, fill);
    }

#ifdef SWIGPYTHON
    %pythoncode %{
        @property
        def tttr_indices(self):
            """Zero-copy access to TTTR indices as numpy array.
            
            Returns a view into C++ memory. Keep the parent CLSMImage alive.
            """
            return self.get_tttr_indices()
    %}

    %pythoncode "./ext/python/CLSMFrame.py"
#endif
}

%exception CLSMLine::__getitem__ {
    assert(!myErr);
    $action
    if (myErr) {
        myErr = 0; // clear flag for next time
        // You could also check the value in $result, but it's a PyObject here
        SWIG_exception(SWIG_IndexError, "Index out of bounds");
    }
}

%extend CLSMLine {

    CLSMPixel* __getitem__(int i) {
        if (i < 0){
            i = $self->size() + i;
        }
        if (i >= $self->size()){
            myErr = 1;
            return 0;
        }
        return (*($self))[i];
    }
    size_t __len__(){
        return $self->size();
    }

#ifdef SWIGPYTHON
    %pythoncode %{
        @property
        def tttr_indices(self):
            """Zero-copy access to TTTR indices as numpy array.
            
            Returns a view into C++ memory. Keep the parent CLSMImage alive.
            """
            return self.get_tttr_indices()
    %}
#endif
}

%extend CLSMPixel {
#ifdef SWIGPYTHON
    %pythoncode %{
        @property
        def tttr_indices(self):
            """Zero-copy access to TTTR indices as numpy array.
            
            Returns a view into C++ memory. Keep the parent CLSMImage alive.
            """
            return self.get_tttr_indices()
    %}
#endif
}

