// SPDX-License-Identifier: BSD-3-Clause
%{
#include "ImageLocalization.h"
struct LocalizationAccess : localization {
    using localization::model2DGaussian;
};
%}

// The module is generated with -threads, which drops the GIL around every
// wrapped call. These two run the Python C-API inside their C++ bodies
// (PyList_GetItem and friends), so for them the GIL has to stay held.
%feature("nothread") localization::fit2DGaussian_array;
%feature("nothread") localization::model2DGaussian_array;

%feature("docstring") localization::fit2DGaussian_array "
Fits one, two or three 2D Gaussians to an image given as a list of lists.

The same fit as fit2DGaussian_numpy, for an image that is not a numpy array.

Parameters
----------
* `vars` :
    tttrlib.VectorDouble with 18 values: the start values and settings going in,
    the result coming out. The layout is that of fit2DGaussian: 0 x0 and 1 y0
    (pixels; x counts columns, y counts rows), 2 amplitude (counts), 3 sigma
    (pixels), 4 ellipticity (width along y divided by width along x), 5
    background (counts per pixel), 6 to 11 position and amplitude of the second
    and third Gaussian, 12 stop code of the optimizer (output), 14 set to 1 to
    hold the background, 15 set to 1 to hold the ellipticity at 1, 16 the model
    (0 one, 1 two, 2 three Gaussians), 17 the 2I* of the result per pixel
    (output). A Python list is not taken
* `input` :
    the image as a list of rows, each row a list of numbers (counts); all rows
    of the same length. A numpy array is not taken: use fit2DGaussian_numpy

Returns
-------
1 when the optimizer converged, 0 when it did not; -1 for rows of different
length. How it stopped is in vars[12]: 1, 2 or 4 converged, 5 the limit of 1000
iterations, 0 not started.
";

%feature("docstring") localization::fit2DGaussian_numpy "
Fits one, two or three 2D Gaussians to an image given as a numpy array.

The fit minimizes the Poisson likelihood ratio between image and model. The
positions stay inside the image; sigma, ellipticity and background stay above
zero.

Parameters
----------
* `vars` :
    tttrlib.VectorDouble with 18 values: the start values and settings going in,
    the result coming out. The layout is that of fit2DGaussian: 0 x0 and 1 y0
    (pixels; x counts columns, y counts rows), 2 amplitude (counts), 3 sigma
    (pixels), 4 ellipticity (width along y divided by width along x), 5
    background (counts per pixel), 6 to 11 position and amplitude of the second
    and third Gaussian, 12 stop code of the optimizer (output), 14 set to 1 to
    hold the background, 15 set to 1 to hold the ellipticity at 1, 16 the model
    (0 one, 1 two, 2 three Gaussians), 17 the 2I* of the result per pixel
    (output). A Python list is not taken
* `input` :
    the image, a 2D numpy array of float64 with the shape (rows, columns)
    (counts)

Returns
-------
1 when the optimizer converged, 0 when it did not; -1 for an image without
rows or columns. How it stopped is in vars[12]: 1, 2 or 4 converged, 5 the
limit of 1000 iterations, 0 not started.
";

%feature("docstring") localization::model2DGaussian_array "
Gives the image of one 2D Gaussian on a constant background as a list of lists.

The value of the pixel in row y and column x is
A exp(-(x - x0)^2 / (2 sigma^2) - (y - y0)^2 / (2 (sigma eps)^2)) + bg.

Parameters
----------
* `vars` :
    at least 6 values: x0 (pixels, along the columns), y0 (pixels, along the
    rows), amplitude A (counts), sigma (pixels), ellipticity eps (width along y
    divided by width along x), background bg (counts per pixel). Fewer values
    raise a ValueError; values after the sixth are not read
* `rows` :
    number of rows of the image (pixels); must be above 0
* `cols` :
    number of columns of the image (pixels); must be above 0

Returns
-------
the image as a list of `rows` lists with `cols` float values each.
";

%feature("docstring") localization::model2DGaussian_numpy "
Gives the image of one 2D Gaussian on a constant background as a numpy array.

The value of the pixel in row y and column x is
A exp(-(x - x0)^2 / (2 sigma^2) - (y - y0)^2 / (2 (sigma eps)^2)) + bg.

Parameters
----------
* `vars` :
    6 values: x0 (pixels, along the columns), y0 (pixels, along the rows),
    amplitude A (counts), sigma (pixels), ellipticity eps (width along y divided
    by width along x), background bg (counts per pixel). The length is not
    checked: give at least 6 values. Values after the sixth are not read
* `rows` :
    number of rows of the image (pixels)
* `cols` :
    number of columns of the image (pixels)

Returns
-------
in Python a numpy array of float64 with the shape (rows, cols). With rows or
cols of 0 or less no image is made.
";

%extend localization{
#ifdef SWIGPYTHON
    // Python-friendly wrapper for fit2DGaussian that accepts nested lists
    static int fit2DGaussian_array(std::vector<double> &vars, PyObject* input) {
        // Convert Python nested list to std::vector<std::vector<double>>
        if (!PyList_Check(input)) {
            PyErr_SetString(PyExc_ValueError, "Expected a list of lists");
            return -1;
        }
        
        int rows = PyList_Size(input);
        if (rows == 0) {
            PyErr_SetString(PyExc_ValueError, "Empty input array");
            return -1;
        }
        
        std::vector<std::vector<double>> cpp_data;
        cpp_data.reserve(rows);
        
        for (int i = 0; i < rows; i++) {
            PyObject* row = PyList_GetItem(input, i);
            if (!PyList_Check(row)) {
                PyErr_SetString(PyExc_ValueError, "Expected a list of lists");
                return -1;
            }
            
            int cols = PyList_Size(row);
            std::vector<double> cpp_row;
            cpp_row.reserve(cols);
            
            for (int j = 0; j < cols; j++) {
                PyObject* item = PyList_GetItem(row, j);
                double value = PyFloat_AsDouble(item);
                if (PyErr_Occurred()) {
                    return -1;
                }
                cpp_row.push_back(value);
            }
            cpp_data.push_back(cpp_row);
        }
        
        // Call the original method
        return localization::fit2DGaussian(vars, cpp_data);
    }
#endif

    // NumPy-friendly overload using existing global typemaps from misc_types.i
    // Accepts a contiguous 2D double array (numpy) via (double* input, int n_input1, int n_input2)
    static int fit2DGaussian_numpy(std::vector<double> &vars, double *input, int n_input1, int n_input2) {
        // Build a view into the flat buffer without Python APIs
        const int rows = n_input1;
        const int cols = n_input2;
        if (rows <= 0 || cols <= 0) {
            return -1;
        }
        std::vector<std::vector<double>> cpp_data(rows, std::vector<double>(cols));
        for (int i = 0; i < rows; ++i) {
            const double *src = input + static_cast<size_t>(i) * static_cast<size_t>(cols);
            std::copy(src, src + cols, cpp_data[i].begin());
        }
        return localization::fit2DGaussian(vars, cpp_data);
    }

#ifdef SWIGPYTHON
    // Python-friendly wrapper for model2DGaussian that returns nested lists
    static PyObject* model2DGaussian_array(std::vector<double> vars, int rows, int cols) {
        if (rows <= 0 || cols <= 0) {
            PyErr_SetString(PyExc_ValueError, "Rows and columns must be positive");
            return nullptr;
        }
        if (vars.size() < 6) {
            PyErr_SetString(PyExc_ValueError, "Expected at least 6 parameters for Gaussian model");
            return nullptr;
        }

        const size_t total = static_cast<size_t>(rows) * static_cast<size_t>(cols);
        std::vector<double> buffer(total, 0.0);
        LocalizationAccess::model2DGaussian(vars.data(), buffer.data(), cols, rows);

        PyObject* result = PyList_New(rows);
        for (int i = 0; i < rows; i++) {
            PyObject* row = PyList_New(cols);
            for (int j = 0; j < cols; j++) {
                double value = buffer[static_cast<size_t>(i) * static_cast<size_t>(cols) + j];
                PyList_SetItem(row, j, PyFloat_FromDouble(value));
            }
            PyList_SetItem(result, i, row);
        }

        return result;
    }
#endif

    // NumPy-friendly output (matches CLSMImage::get_intensity style)
    // Typemaps from misc_types.i:
    //   %apply(double** ARGOUTVIEWM_ARRAY2, int* DIM1, int* DIM2){(double** output, int* dim1, int* dim2)}
    static void model2DGaussian_numpy(std::vector<double> vars,
                                      int rows,
                                      int cols,
                                      double **output,
                                      int *dim1,
                                      int *dim2) {
        if (rows <= 0 || cols <= 0) {
            *output = nullptr;
            *dim1 = *dim2 = 0;
            return;
        }
        const size_t total = static_cast<size_t>(rows) * static_cast<size_t>(cols);
        double *buf = (double*) malloc(total * sizeof(double));
        if (!buf) {
            *output = nullptr;
            *dim1 = *dim2 = 0;
#ifdef SWIGPYTHON
            PyErr_NoMemory();
#endif
            return;
        }

        LocalizationAccess::model2DGaussian(vars.data(), buf, cols, rows);

        *output = buf;
        *dim1 = rows;
        *dim2 = cols;
    }
}

%include "ImageLocalization.h"

#ifdef SWIGPYTHON
%pythoncode "./ext/python/ImageLocalizer.py"
#endif
