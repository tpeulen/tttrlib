// SPDX-License-Identifier: BSD-3-Clause
// CLSMSuperRes SWIG interface (embedded into the main tttrlib module)
%include "misc_types.i"

%{
#include "CLSMSuperRes.h"
%}

// Ignore pointer-returning overloads; only expose the array+dims variants
%ignore CLSMSuperRes::rgc_map(const double*, int, int, int, double, int, bool);
%ignore CLSMSuperRes::temporal_combine(const double*, int, int, int, const char*);

// Apply NumPy typemaps for input arrays (dimension arguments auto-extracted).
%apply (double* IN_ARRAY2, int DIM1, int DIM2) {(const double* img, int ny, int nx)};
%apply (double* IN_ARRAY3, int DIM1, int DIM2, int DIM3) {(const double* stack, int n_frames, int ny, int nx)};
%apply (double* IN_ARRAY1, int DIM1) {(const double* detector_offsets, int n_detector_offsets)};
%apply (double* IN_ARRAY1, int DIM1) {(const double* detector_coords, int detector_coords_len)};
%apply (double** ARGOUTVIEWM_ARRAY2, int* DIM1, int* DIM2) {(double** output, int* out_dim1, int* out_dim2)};
%apply (double* IN_ARRAY4, int DIM1, int DIM2, int DIM3, int DIM4) {(const double* data, int n_time, int n_det, int ny, int nx)};
%apply (double* IN_ARRAY3, int DIM1, int DIM2, int DIM3) {(const double* data, int n_ch, int ny, int nx)};
%apply (double* IN_ARRAY4, int DIM1, int DIM2, int DIM3, int DIM4) {(const double* psf, int psf_nz, int psf_nch, int psf_ny, int psf_nx)};

// Typemap for temporal_combine's double** output parameter
#ifdef SWIGPYTHON
%typemap(in, numinputs=0) double** output (double* temp = NULL) {
  $1 = &temp;
}

%typemap(argout, fragment="NumPy_Backward_Compatibility,NumPy_Utilities")
  (const double* stack, int n_frames, int ny, int nx, const char* mode, double** output)
{
  npy_intp dims[2] = { (npy_intp)$3, (npy_intp)$4 };
  PyObject* obj = PyArray_SimpleNewFromData(2, dims, NPY_DOUBLE, (void*)(*$6));
  PyArrayObject* array = (PyArrayObject*) obj;
  if (!array) SWIG_fail;
  PyObject* cap = PyCapsule_New((void*)(*$6), SWIGPY_CAPSULE_NAME, free_cap);
  PyArray_SetBaseObject(array, cap);
  $result = SWIG_AppendOutput($result, obj);
}
#endif

// Rename native methods for Python shim binding
%rename(_native_rgc_map) CLSMSuperRes::rgc_map;
%rename(_native_temporal_combine) CLSMSuperRes::temporal_combine;
%rename(_native_reassign_photons) CLSMSuperRes::reassign_photons;
%rename(_native_shift_vectors) CLSMSuperRes::shift_vectors;
%rename(_native_sofism_reconstruction) CLSMSuperRes::sofism_reconstruction;
%rename(_native_s2ism_reconstruction) CLSMSuperRes::s2ism_reconstruction;
%rename(_native_apr_reconstruction) CLSMSuperRes::apr_reconstruction(const double* data, int dim0, int dim1, int dim2, bool channels_last, double** output, int* out_dim1, int* out_dim2, int* out_dim3, int usf, int ref_idx, double filter_sigma, int n_det);
%rename(_native_focus_reconstruction) CLSMSuperRes::focus_reconstruction(const double* data, int dim0, int dim1, int dim2, bool channels_last, double** output, int* out_dim1, int* out_dim2, int* out_dim3, double sigma_bound, double threshold, int calibration_size, bool parallelize, int n_det, const double* detector_coords, int detector_coords_len);

// get_photon_positions: five output arrays sharing a single count (n_photons).
#ifdef SWIGPYTHON
%typemap(in, numinputs=0)
  (int** out_frame, int** out_line, double** out_x_exact, double** out_y_line, int** out_event_idx, int* n_photons)
  (int* frame_temp = NULL, int* line_temp = NULL, double* x_temp = NULL, double* y_temp = NULL, int* event_temp = NULL, int count_temp = 0)
{
  $1 = &frame_temp; $2 = &line_temp; $3 = &x_temp; $4 = &y_temp; $5 = &event_temp; $6 = &count_temp;
}

%typemap(argout, fragment="NumPy_Backward_Compatibility,NumPy_Utilities")
  (int** out_frame, int** out_line, double** out_x_exact, double** out_y_line, int** out_event_idx, int* n_photons)
{
  npy_intp dims[1] = { *$6 };
  {
    PyObject* obj = PyArray_SimpleNewFromData(1, dims, NPY_INT, (void*)(*$1));
    PyArrayObject* array = (PyArrayObject*) obj;
    if (!array) SWIG_fail;
    PyObject* cap = PyCapsule_New((void*)(*$1), SWIGPY_CAPSULE_NAME, free_cap);
    PyArray_SetBaseObject(array, cap);
    $result = SWIG_AppendOutput($result, obj);
  }
  {
    PyObject* obj = PyArray_SimpleNewFromData(1, dims, NPY_INT, (void*)(*$2));
    PyArrayObject* array = (PyArrayObject*) obj;
    if (!array) SWIG_fail;
    PyObject* cap = PyCapsule_New((void*)(*$2), SWIGPY_CAPSULE_NAME, free_cap);
    PyArray_SetBaseObject(array, cap);
    $result = SWIG_AppendOutput($result, obj);
  }
  {
    PyObject* obj = PyArray_SimpleNewFromData(1, dims, NPY_DOUBLE, (void*)(*$3));
    PyArrayObject* array = (PyArrayObject*) obj;
    if (!array) SWIG_fail;
    PyObject* cap = PyCapsule_New((void*)(*$3), SWIGPY_CAPSULE_NAME, free_cap);
    PyArray_SetBaseObject(array, cap);
    $result = SWIG_AppendOutput($result, obj);
  }
  {
    PyObject* obj = PyArray_SimpleNewFromData(1, dims, NPY_DOUBLE, (void*)(*$4));
    PyArrayObject* array = (PyArrayObject*) obj;
    if (!array) SWIG_fail;
    PyObject* cap = PyCapsule_New((void*)(*$4), SWIGPY_CAPSULE_NAME, free_cap);
    PyArray_SetBaseObject(array, cap);
    $result = SWIG_AppendOutput($result, obj);
  }
  {
    PyObject* obj = PyArray_SimpleNewFromData(1, dims, NPY_INT, (void*)(*$5));
    PyArrayObject* array = (PyArrayObject*) obj;
    if (!array) SWIG_fail;
    PyObject* cap = PyCapsule_New((void*)(*$5), SWIGPY_CAPSULE_NAME, free_cap);
    PyArray_SetBaseObject(array, cap);
    $result = SWIG_AppendOutput($result, obj);
  }
}
#endif

%include "CLSMSuperRes.h"

#ifdef SWIGPYTHON
%pythoncode %{
import tttrlib
import numpy as np
from pathlib import Path

# ``np.trapezoid`` is the NumPy >= 2.0 spelling of ``np.trapz``. Bind whichever
# one this NumPy has: the old name is deprecated in 2.x and slated for removal,
# the new one does not exist in 1.x, so neither can be referenced directly.
try:
    _trapezoid = np.trapezoid
except AttributeError:  # NumPy < 2.0
    _trapezoid = np.trapz

tttrlib.mark_experimental(
    CLSMSuperRes,
    "Photon-level super-resolution (eSRRF) is experimental. API may change."
)

# Keyword-friendly wrappers over the flat native entry points. These must not be
# wrapped in a try/except: a failure here would silently leave the class without
# its methods, which is far harder to diagnose than an import error.
_cls = globals()['CLSMSuperRes']


def _rgc_map(img, magnification=2, fwhm=1.5, sensitivity=1, intensity_weighting=False):
    """Radial Gradient Convergence map of a 2-D image on an M-times finer grid."""
    arr = np.ascontiguousarray(img, dtype=np.float64)
    if arr.ndim != 2:
        raise ValueError(f"rgc_map expects a 2-D image, got shape {arr.shape}")
    return _cls._native_rgc_map(
        arr, int(magnification), float(fwhm), int(sensitivity), bool(intensity_weighting)
    )


def _temporal_combine(stack, mode="AVG"):
    """Combine a stack of per-frame images: AVG, VAR, TAC2 or INT."""
    arr = np.ascontiguousarray(stack, dtype=np.float64)
    if arr.ndim != 3:
        raise ValueError(f"temporal_combine expects a 3-D stack, got shape {arr.shape}")
    return _cls._native_temporal_combine(arr, str(mode))


def _read_tiff(filename):
    """Read a TIFF stack as a float64 array."""
    return np.ascontiguousarray(imread(str(filename)), dtype=np.float64)


def _as_detector_cube(data):
    """Coerce a TIFF path, CLSMImage or array-like into a (n_det, ny, nx) cube."""
    if isinstance(data, (str, Path)):
        arr = _read_tiff(data)
    elif hasattr(data, 'intensity'):
        arr = np.asarray(getattr(data, 'intensity'), dtype=np.float64)
    else:
        arr = np.asarray(data, dtype=np.float64)
    if arr.ndim != 3:
        raise ValueError(
            f"Expected a 3-D detector cube (n_det, ny, nx), got shape {arr.shape}"
        )
    return np.ascontiguousarray(arr, dtype=np.float64)


def _shift_vectors(data, usf=10, ref_idx=-1, filter_sigma=0.0,
                   channels_last=False, n_det=-1):
    """Per-element shift vectors of an array-detector cube, as (n_det, 2) = (dy, dx)."""
    cube = _as_detector_cube(data)
    return _cls._native_shift_vectors(
        cube, bool(channels_last), int(usf), int(ref_idx), float(filter_sigma), int(n_det)
    )


def _apr_reconstruction(data, usf=10, ref_idx=-1, filter_sigma=0.0,
                        channels_last=False, n_det=-1):
    """Adaptive pixel reassignment of an array-detector cube; returns (1, ny, nx)."""
    cube = _as_detector_cube(data)
    return _cls._native_apr_reconstruction(
        cube, bool(channels_last), int(usf), int(ref_idx), float(filter_sigma), int(n_det)
    )


def _focus_reconstruction(data, sigma_bound=2.0, threshold=0.0, calibration_size=10,
                          parallelize=False, channels_last=False, n_det=-1,
                          detector_coords=None):
    """Focus-ISM: returns (3, ny, nx) = in-focus signal, background, APR sum."""
    cube = _as_detector_cube(data)
    if detector_coords is None:
        coords1d = np.empty((0,), dtype=np.float64)
    else:
        coords1d = np.ascontiguousarray(
            np.asarray(detector_coords, dtype=np.float64).ravel(order='C'), dtype=np.float64
        )
    return _cls._native_focus_reconstruction(
        cube, bool(channels_last), float(sigma_bound), float(threshold),
        int(calibration_size), bool(parallelize), int(n_det), coords1d
    )


def _sofism_reconstruction(data, lag=0, usf=10, ref_idx=-1, filter_sigma=0.0,
                           include_auto=False):
    """
    SOFISM image from a time-resolved array-detector acquisition.

    `data` is (n_time, n_det, ny, nx): at every scan position the array records
    a short time series, one plane per detector element. Returns (ny, nx).
    """
    cube = np.ascontiguousarray(np.asarray(data, dtype=np.float64))
    if cube.ndim != 4:
        raise ValueError(
            f"sofism_reconstruction expects (n_time, n_det, ny, nx), got shape {cube.shape}"
        )
    return _cls._native_sofism_reconstruction(
        cube, int(lag), int(usf), int(ref_idx), float(filter_sigma), bool(include_auto)
    )


def _s2ism_reconstruction(data, psf, max_iter=100, threshold=1e-3,
                          auto_stop=False, init_from_sum=False):
    """
    s2ISM: joint super-resolution and optical sectioning by adaptive
    maximum-likelihood deconvolution over a stack of axial planes.

    `data` is (n_ch, ny, nx); `psf` is (nz, n_ch, ny, nx), centred in the frame.
    Returns the (nz, ny, nx) object estimate, focal plane at index nz // 2.
    """
    cube = np.ascontiguousarray(np.asarray(data, dtype=np.float64))
    h = np.ascontiguousarray(np.asarray(psf, dtype=np.float64))
    if cube.ndim != 3:
        raise ValueError(f"s2ism_reconstruction expects (n_ch, ny, nx), got {cube.shape}")
    if h.ndim != 4:
        raise ValueError(f"the PSF must be (nz, n_ch, ny, nx), got {h.shape}")
    return _cls._native_s2ism_reconstruction(
        cube, h, int(max_iter), float(threshold), bool(auto_stop), bool(init_from_sum)
    )


def _fourier_reweight(image, otf, epsilon=1e-3):
    """
    Wiener-type Fourier reweighting of a SOFISM image: multiply the spectrum by
    W(k) = 1 / (OTF(k)^2 + epsilon). (Sroda et al., Optica 7, 1308, use another
    filter: 1 / (MTF(k) + epsilon k / k_max), cut off at k_max.)

    `otf` is the modulus of the ISM optical transfer function on the same grid,
    normalised to 1 at zero frequency -- in practice measured on a calibration
    bead, or computed from a known PSF.
    """
    img = np.asarray(image, dtype=np.float64)
    h = np.asarray(otf, dtype=np.float64)
    if img.shape != h.shape:
        raise ValueError("image and otf must have the same shape")
    h = np.abs(h) / (np.abs(h).max() + 1e-300)
    weighted = np.fft.fft2(img) * np.fft.ifftshift(1.0 / (h ** 2 + epsilon))
    return np.real(np.fft.ifft2(weighted))


# --- optical models -------------------------------------------------------
# The point-spread functions the array-detector reconstructions are
# validated against. Kept here rather than in a prototype directory so a
# consumer -- a GUI, a deconvolution -- can import them from the installed
# library instead of reaching into the repository.

def _psf_vectorial_intensity(jones, phi, i0, i1, i2):
    """
    Focal intensity for an arbitrary input Jones vector.

    Superposition of the x- and y-polarized Richards-Wolf solutions, which is
    exact because the focusing operator is linear in the pupil field.
    """
    a, b = jones
    c2, s2 = np.cos(2.0 * phi), np.sin(2.0 * phi)
    ex = a * (i0 + i2 * c2) + b * (i2 * s2)
    ey = a * (i2 * s2) + b * (i0 - i2 * c2)
    ez = -2.0 * i1 * (a * np.cos(phi) + b * np.sin(phi))
    return np.abs(ex) ** 2 + np.abs(ey) ** 2 + np.abs(ez) ** 2


def jones_vector(polarization, angle_deg: float = 0.0):
    """
    Jones vector of the light entering the objective pupil.

    Accepts a name or an explicit ``(Ex, Ey)`` pair of complex amplitudes, so
    any elliptical state can be given directly.

    ============== ===================================================
    ``'x'``        linear along x
    ``'y'``        linear along y
    ``'linear'``   linear at ``angle_deg`` from x
    ``'circular'`` right-circular (identical in intensity to left)
    ``'left'``     left-circular
    ``'right'``    right-circular
    ============== ===================================================

    Returns
    -------
    np.ndarray
        Normalized complex ``(2,)`` Jones vector.
    """
    if not isinstance(polarization, str):
        v = np.asarray(polarization, dtype=complex).ravel()
        if v.size != 2:
            raise ValueError("a Jones vector must have two components")
        norm = np.sqrt(np.abs(v[0]) ** 2 + np.abs(v[1]) ** 2)
        if norm == 0:
            raise ValueError("the Jones vector must not be zero")
        return v / norm

    name = polarization.lower()
    if name == "x":
        return np.array([1.0, 0.0], dtype=complex)
    if name == "y":
        return np.array([0.0, 1.0], dtype=complex)
    if name == "linear":
        a = np.deg2rad(angle_deg)
        return np.array([np.cos(a), np.sin(a)], dtype=complex)
    if name in ("circular", "right"):
        return np.array([1.0, 1j], dtype=complex) / np.sqrt(2.0)
    if name == "left":
        return np.array([1.0, -1j], dtype=complex) / np.sqrt(2.0)
    raise ValueError(
        "polarization must be 'x', 'y', 'linear', 'circular', 'left', 'right', "
        "'radial', 'azimuthal', 'unpolarized', or an (Ex, Ey) pair")


def vectorial_psf(shape, na: float, wavelength_nm: float, pixel_size_nm: float,
                  n_immersion: float = 1.518, polarization="circular",
                  angle_deg: float = 0.0,
                  z_nm: float = 0.0, centre=None, n_theta: int = 300,
                  normalize: bool = True) -> np.ndarray:
    r"""
    Vectorial (polarization-aware) PSF from the Richards-Wolf integral.

    Above roughly NA 1.0 the scalar approximation stops being defensible: the
    strong focusing of an aplanatic lens tips the field out of the transverse
    plane, and the longitudinal component :math:`E_z` it creates is not small.
    With *linear* illumination that makes the focal spot measurably **elongated
    along the polarization axis** -- an asymmetry a scalar or Gaussian model
    cannot produce at all, and which propagates straight into any ISM shift
    vector or reconstruction derived from it.

    Richards & Wolf, *Proc. R. Soc. A* **253**, 358 (1959):

    .. math::

        E_x \propto I_0 + I_2\cos 2\phi, \quad
        E_y \propto I_2 \sin 2\phi, \quad
        E_z \propto -2 i I_1 \cos\phi

    with

    .. math::

        I_0 &= \int_0^\alpha \sqrt{\cos\theta}\,\sin\theta\,(1+\cos\theta)\,
                J_0(k r \sin\theta)\, e^{i k z \cos\theta}\, d\theta \\
        I_1 &= \int_0^\alpha \sqrt{\cos\theta}\,\sin^2\theta\,
                J_1(k r \sin\theta)\, e^{i k z \cos\theta}\, d\theta \\
        I_2 &= \int_0^\alpha \sqrt{\cos\theta}\,\sin\theta\,(1-\cos\theta)\,
                J_2(k r \sin\theta)\, e^{i k z \cos\theta}\, d\theta

    where :math:`\alpha = \arcsin(\mathrm{NA}/n)` and :math:`k = 2\pi n/\lambda`.

    Parameters
    ----------
    shape : tuple
        ``(ny, nx)``.
    na, wavelength_nm, pixel_size_nm : float
        Numerical aperture, wavelength, pixel size.
    n_immersion : float
        Refractive index of the immersion medium; 1.518 for oil, 1.0 for air.
        ``na`` must not exceed it.
    polarization : str or tuple
        State of the light entering the pupil. Names are those of
        :func:`jones_vector`, plus ``'unpolarized'`` (an incoherent average of
        two orthogonal linear states) and the cylindrical vector beams
        ``'radial'`` and ``'azimuthal'``. An explicit ``(Ex, Ey)`` pair of
        complex amplitudes gives any elliptical state.
    angle_deg : float
        Orientation of ``'linear'``, measured from the x axis.
    z_nm : float
        Defocus, in nanometres.
    n_theta : int
        Quadrature points over the aperture angle.

    Returns
    -------
    np.ndarray
        Intensity PSF :math:`|E_x|^2 + |E_y|^2 + |E_z|^2`, peak-normalized.

    Notes
    -----
    As NA/n falls this converges to the scalar Airy pattern, which is the check
    :func:`airy_psf` provides. At NA 1.4 it agrees with BrightEyes-ISM /
    PyFocus's vectorial propagator to 5e-5 of the peak (x, y and circular
    states, in focus and defocused; ``test_ab_localization_superres_reference.py``).
    Note PyFocus indexes its PSF ``[x, y]`` and defines the pixel as
    ``fov / (Nx - 1)``; this function is ``[y, x]`` with the pixel as given.
    """
    from scipy.special import jv

    if na >= n_immersion:
        raise ValueError(f"NA {na} must be below the immersion index {n_immersion}")
    if isinstance(polarization, str) and polarization.lower() not in (
            "x", "y", "linear", "circular", "left", "right",
            "unpolarized", "radial", "azimuthal"):
        raise ValueError(f"unknown polarization {polarization!r}")

    ny, nx = shape
    cy, cx = ((ny - 1) / 2.0, (nx - 1) / 2.0) if centre is None else centre
    yy, xx = np.mgrid[0:ny, 0:nx]
    dx = (xx - cx) * pixel_size_nm
    dy = (yy - cy) * pixel_size_nm
    r = np.hypot(dx, dy).ravel()
    phi = np.arctan2(dy, dx).ravel()

    alpha = np.arcsin(na / n_immersion)
    theta = np.linspace(0.0, alpha, n_theta)
    k = 2.0 * np.pi * n_immersion / wavelength_nm

    st, ct = np.sin(theta), np.cos(theta)
    common = np.sqrt(ct) * st * np.exp(1j * k * z_nm * ct)
    krs = k * r[:, None] * st[None, :]

    i0 = _trapezoid(common * (1.0 + ct) * jv(0, krs), theta, axis=1)
    i1 = _trapezoid(common * st * jv(1, krs), theta, axis=1)
    i2 = _trapezoid(common * (1.0 - ct) * jv(2, krs), theta, axis=1)

    if isinstance(polarization, str) and polarization.lower() == "unpolarized":
        # incoherent average of two orthogonal linear states
        intensity = 0.5 * (
            _psf_vectorial_intensity(np.array([1.0, 0.0], complex), phi, i0, i1, i2)
            + _psf_vectorial_intensity(np.array([0.0, 1.0], complex), phi, i0, i1, i2))
    elif isinstance(polarization, str) and polarization.lower() in ("radial", "azimuthal"):
        # cylindrical vector beams need their own aperture integrals: the pupil
        # field is not a constant Jones vector across it
        j0 = _trapezoid(common * st * jv(0, krs), theta, axis=1)
        if polarization.lower() == "radial":
            e_r = _trapezoid(common * ct * jv(1, krs), theta, axis=1)
            # e_r has sin(t) cos(t), half of the usual sin(2 t), so e_z has no factor 2
            e_z = 1j * j0
            intensity = np.abs(e_r) ** 2 + np.abs(e_z) ** 2
        else:
            e_phi = _trapezoid(common * jv(1, krs), theta, axis=1)
            intensity = np.abs(e_phi) ** 2
    else:
        jones = jones_vector(polarization, angle_deg)
        intensity = _psf_vectorial_intensity(jones, phi, i0, i1, i2)

    intensity = intensity.reshape(ny, nx)
    if not normalize:
        # the caller is stacking planes and must keep the axial profile: peak
        # normalizing each plane would flatten it away
        return intensity
    peak = intensity.max()
    return intensity / peak if peak > 0 else intensity


def airy_psf(shape, na: float, wavelength_nm: float, pixel_size_nm: float,
             centre=None) -> np.ndarray:
    """
    Scalar diffraction-limited PSF: the Airy pattern ``(2 J1(v) / v) ** 2``.

    The exact scalar result rather than the Gaussian approximation to it. The
    difference is in the *wings*: a Gaussian has none, so it understates both
    the out-of-focus background and the crosstalk between neighbouring
    detector elements.
    """
    from scipy.special import j1

    ny, nx = shape
    cy, cx = ((ny - 1) / 2.0, (nx - 1) / 2.0) if centre is None else centre
    y, x = np.mgrid[0:ny, 0:nx]
    r_nm = np.hypot(x - cx, y - cy) * pixel_size_nm
    v = 2.0 * np.pi * na * r_nm / wavelength_nm
    out = np.ones_like(v)
    nz = v > 1e-12
    out[nz] = (2.0 * j1(v[nz]) / v[nz]) ** 2
    return out


def detector_grid(n_side: int, geometry: str = "rect") -> np.ndarray:
    """
    Positions of the elements of an array detector, in units of their pitch.

    Parameters
    ----------
    n_side : int
        Elements along one side, an odd number.
    geometry : str
        ``'rect'``: a square lattice. ``'hex'``: rows closer together by
        ``sqrt(3) / 2``, every second one displaced by half a pitch; elements
        that would stick out at the side are left out.

    Returns
    -------
    np.ndarray
        ``(n_elements, 2)``, centred on (0, 0). The first coordinate is the
        slow one.
    """
    half = int(n_side) // 2
    index = np.arange(-half, half + 1)
    slow, fast = (part.ravel() for part in np.meshgrid(index, index, indexing="ij"))
    if geometry == "rect":
        return np.column_stack([slow, fast]).astype(np.float64)
    if geometry == "hex":
        across = fast - 0.5 * (slow % 2)
        inside = np.abs(across) <= half
        return np.column_stack([slow * (np.sqrt(3.0) / 2.0), across])[inside]
    raise ValueError("geometry must be 'rect' or 'hex'")


def psf_volume(shape, na: float, wavelength_nm: float, pixel_size_nm: float,
               z_step_nm: float = 100.0, n_immersion: float = 1.518,
               polarization="circular", angle_deg: float = 0.0,
               model: str = "vectorial", n_theta: int = 300) -> np.ndarray:
    """
    A 3-D PSF stack as a plain numpy array, ready to save or view.

    Parameters
    ----------
    shape : tuple
        ``(nz, ny, nx)``. The stack is centred on focus, so ``nz`` planes span
        ``(nz - 1) * z_step_nm`` symmetrically about z = 0.
    z_step_nm : float
        Axial spacing between planes.
    model : str
        ``'vectorial'`` (Richards-Wolf, polarization-aware), ``'airy'`` (scalar,
        z ignored) or ``'gaussian'`` (a Gaussian beam as wide as the focus,
        0.5 wavelength / NA; its axial width is 2 z_R).

    Returns
    -------
    np.ndarray
        ``(nz, ny, nx)`` float64 intensity volume, normalized to a peak of 1.

    Examples
    --------
    >>> vol = psf_volume((41, 64, 64), na=1.4, wavelength_nm=520.0,
    ...                  pixel_size_nm=20.0, z_step_nm=50.0)
    >>> np.save("psf.npy", vol)                           # doctest: +SKIP
    """
    nz, ny, nx = shape
    z = (np.arange(nz) - (nz - 1) / 2.0) * z_step_nm

    if model == "vectorial":
        planes = [vectorial_psf((ny, nx), na, wavelength_nm, pixel_size_nm,
                                n_immersion=n_immersion, polarization=polarization,
                                angle_deg=angle_deg, z_nm=zi, n_theta=n_theta,
                                normalize=False)
                  for zi in z]
    elif model == "airy":
        planes = [airy_psf((ny, nx), na, wavelength_nm, pixel_size_nm)] * nz
    elif model == "gaussian":
        sigma_px = ((0.5 * wavelength_nm / na) / 2.35482) / pixel_size_nm
        yy, xx = np.mgrid[0:ny, 0:nx]
        r2 = (xx - (nx - 1) / 2.0) ** 2 + (yy - (ny - 1) / 2.0) ** 2
        # a Gaussian beam: its waist, where the intensity falls to 1/e^2, is 2 sigma
        waist = 2.0 * sigma_px * pixel_size_nm
        z_r = np.pi * waist ** 2 * n_immersion / wavelength_nm
        planes = []
        for zi in z:
            w2 = 1.0 + (zi / z_r) ** 2
            planes.append(np.exp(-r2 / (2.0 * sigma_px ** 2 * w2)) / w2)
    else:
        raise ValueError("model must be 'vectorial', 'airy' or 'gaussian'")

    volume = np.stack(planes).astype(np.float64)
    peak = volume.max()
    return volume / peak if peak > 0 else volume


# Points of the smoothed Fourier ring correlation per ring
_FRC_OVERSAMPLING = 100


def _frc_rings(shape):
    """Ring number of every pixel of a centred transform of this shape."""
    axes = [np.arange(n) - (n + n % 2) // 2 for n in shape]
    return np.hypot(axes[0][:, None], axes[1][None, :]).astype(np.int64)


def _frc_curve(image_a, image_b):
    """
    Fourier ring correlation of two images of the same object.

    The correlation of the two transforms on rings of equal spatial frequency
    (van Heel, Schatz, J. Struct. Biol. 151, 250 (2005)). A Hann window keeps
    the edges of the images out of the result.

    Parameters
    ----------
    image_a, image_b : array_like
        Two images of one shape with independent noise.

    Returns
    -------
    np.ndarray
        One value per ring of one pixel width, from the centre of the transform
        to its corner. Rings without signal are 0.
    """
    a = np.asarray(image_a, dtype=np.float64)
    b = np.asarray(image_b, dtype=np.float64)
    if a.ndim != 2 or a.shape != b.shape:
        raise ValueError("the FRC needs two 2-D images of the same shape")

    window = np.outer(np.hanning(a.shape[0]), np.hanning(a.shape[1]))
    fa, fb = (np.fft.fftshift(np.fft.fft2(image * window)) for image in (a, b))
    rings = _frc_rings(a.shape).ravel()

    def per_ring(values):
        return np.bincount(rings, weights=values.ravel())

    common = per_ring((fa * fb.conj()).real)
    power = np.sqrt(per_ring(np.abs(fa) ** 2) * per_ring(np.abs(fb) ** 2))
    return np.divide(common, power, out=np.zeros_like(common), where=power > 0)


def _frc_local_line(y, n_near):
    """
    Local straight-line smoothing of evenly spaced points (Cleveland 1979).

    On an even grid the weighted least squares line at a point is a fixed
    linear combination of its neighbours, so the inside is one correlation and
    only the points near the ends need weights of their own.

    Parameters
    ----------
    y : np.ndarray
        Values at evenly spaced positions.
    n_near : int
        Number of neighbours of each line.

    Returns
    -------
    np.ndarray
        The value of the line at each point.
    """
    n = y.size
    r = min(int(n_near), n)
    if r < 3:
        return y.copy()

    def weights(place):   # of the window, for the point at this place in it
        x = np.arange(r) - float(place)
        w = (1.0 - (np.abs(x) / np.abs(x).max()) ** 3) ** 3
        s0, s1, s2 = w.sum(), (w * x).sum(), (w * x * x).sum()
        return w * (s2 - s1 * x) / (s0 * s2 - s1 * s1)

    before = r // 2
    out = np.empty(n)
    out[before:before + n - r + 1] = np.correlate(y, weights(before), mode="valid")
    for i in range(before):
        out[i] = weights(i) @ y[:r]
    for i in range(before + n - r + 1, n):
        out[i] = weights(i - (n - r)) @ y[n - r:]
    return out


def _frc_refine(k, values):
    """
    A curve on a grid 100 times as fine, smoothed by local lines.

    Parameters
    ----------
    k, values : np.ndarray
        Evenly spaced positions and the values there.

    Returns
    -------
    tuple of np.ndarray
        The fine positions and the smooth values.
    """
    fine = np.linspace(k[0], k[-1], _FRC_OVERSAMPLING * k.size)
    dense = np.interp(fine, k, values)
    return fine, _frc_local_line(dense, int(np.ceil(0.05 * fine.size)))


def _frc_sigmoid(k, frc, pixel_size):
    """
    Fit ``a / (1 + exp((k - b) / c)) + d`` and scale it to run from 1 to 0.

    Parameters
    ----------
    k, frc : np.ndarray
        Spatial frequencies and the correlation. The fit uses the frequencies
        below half a cycle per pixel.
    pixel_size : float
        Pixel size, in the unit ``1 / k`` has.

    Returns
    -------
    tuple of np.ndarray
        The scaled correlation, the fine frequencies, the scaled fit on them.
    """
    from scipy.optimize import curve_fit
    from scipy.special import expit

    def model(x, a, b, c, d):
        return a * expit((b - x) / c) + d

    used = k * pixel_size < 0.5
    (a, b, c, d), _ = curve_fit(model, k[used], frc[used], p0=(1.0, 1.0, 10.0, 0.0),
                                bounds=(0.0, np.inf))
    fine = np.linspace(k[0], k[-1], _FRC_OVERSAMPLING * k.size)
    return (frc - d) / a, fine, (model(fine, a, b, c, d) - d) / a


def _frc_resolution(image_a, image_b, pixel_size=1.0, method="fixed",
                    smoothing="lowess"):
    """
    Resolution of an image from the Fourier ring correlation of two of its copies.

    Parameters
    ----------
    image_a, image_b : array_like
        Two images of one shape with independent noise.
    pixel_size : float
        Pixel size; the resolution has its unit.
    method : str
        The threshold: ``'fixed'`` is 1/7; ``'3sigma'`` and ``'5sigma'`` are
        that many standard deviations of the correlation of pure noise.
    smoothing : str
        ``'lowess'``: local straight lines. ``'fit'``: a sigmoid.

    Returns
    -------
    tuple
        ``(resolution, k, frc, k_fine, frc_smooth, threshold)``: the resolution
        (infinity if the curve does not cross the threshold), the correlation
        at the frequencies ``k``, and the smooth curve and the threshold at the
        frequencies ``k_fine``.
    """
    n_sigma = {"fixed": None, "3sigma": 3.0, "5sigma": 5.0}
    if method not in n_sigma:
        raise ValueError("method must be 'fixed', '3sigma' or '5sigma'")
    if smoothing not in ("lowess", "fit"):
        raise ValueError("smoothing must be 'lowess' or 'fit'")

    frc = _frc_curve(image_a, image_b)
    k = np.linspace(0.0, 1.0 / (np.sqrt(2.0) * pixel_size), frc.size)
    if smoothing == "fit":
        frc, k_fine, smooth = _frc_sigmoid(k, frc, pixel_size)
    else:
        k_fine, smooth = _frc_refine(k, frc)

    if n_sigma[method] is None:
        threshold = np.full(k_fine.size, 1.0 / 7.0)
        which = 0
    else:
        # The centre has so few pixels that the threshold starts above the
        # curve: the first crossing is the way in, the second one counts.
        pixels = np.bincount(_frc_rings(np.shape(image_a)).ravel())
        threshold = _frc_refine(k, n_sigma[method] / np.sqrt(pixels / 2.0))[1]
        which = 1

    crossings = np.flatnonzero(np.diff(np.sign(smooth - threshold)))
    resolution = np.inf
    if crossings.size > which and k_fine[crossings[which]] > 0:
        resolution = 1.0 / k_fine[crossings[which]]
    return resolution, k, frc, k_fine, smooth, threshold


def _reassign_photons(clsm, tttr, magnification=2, fwhm=1.5, sensitivity=1,
                      search_radius=0.75, channel_mode="merged", seed=42,
                      method="esrrf", detector_offsets=None, ism_shift_factor=0.5):
    """Redistribute the photons of a CLSMImage onto an M-times finer raster."""
    if detector_offsets is None:
        coords1d = np.empty((0,), dtype=np.float64)
    else:
        coords1d = np.ascontiguousarray(
            np.asarray(detector_offsets, dtype=np.float64).ravel(order='C'), dtype=np.float64
        )
    return _cls._native_reassign_photons(
        clsm, tttr, int(magnification), float(fwhm), int(sensitivity),
        float(search_radius), str(channel_mode), int(seed), str(method),
        coords1d, float(ism_shift_factor)
    )


_cls.read_tiff = staticmethod(_read_tiff)
_cls.rgc_map = staticmethod(_rgc_map)
_cls.temporal_combine = staticmethod(_temporal_combine)
_cls.reassign_photons = staticmethod(_reassign_photons)
_cls.shift_vectors = staticmethod(_shift_vectors)
_cls.sofism_reconstruction = staticmethod(_sofism_reconstruction)
_cls.s2ism_reconstruction = staticmethod(_s2ism_reconstruction)
_cls.fourier_reweight = staticmethod(_fourier_reweight)
_cls.apr_reconstruction = staticmethod(_apr_reconstruction)
_cls.focus_reconstruction = staticmethod(_focus_reconstruction)
_cls.jones_vector = staticmethod(jones_vector)
_cls.airy_psf = staticmethod(airy_psf)
_cls.vectorial_psf = staticmethod(vectorial_psf)
_cls.detector_grid = staticmethod(detector_grid)
_cls.psf_volume = staticmethod(psf_volume)
_cls.frc_curve = staticmethod(_frc_curve)
_cls.frc_resolution = staticmethod(_frc_resolution)
%}
#endif
