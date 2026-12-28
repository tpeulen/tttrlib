"""The focus models of `CLSMSuperRes` against the integrals they stand for.

The vectorial focus is compared with a sum of plane waves over the pupil: each ray keeps the
angle between its field and its direction when the lens bends it, and nothing else goes in.
Radial polarisation once had its field along the axis twice too strong and gave a focus of
181 nm at NA 1.4, narrower than the 209 nm of circular polarisation; the sum gives 241 nm. The
Gaussian model once had a quarter of its Rayleigh range.
"""

import numpy as np
import pytest

import tttrlib

SR = tttrlib.CLSMSuperRes
WAVELENGTH = 520.0


def _pupil_sum(x_nm, na, n, polarization):
    """Intensity along x in the focal plane: plane waves from the whole pupil (aplanatic lens)."""
    theta = (np.arange(400) + 0.5) * np.arcsin(na / n) / 400
    phi = np.arange(96) * 2 * np.pi / 96
    theta, phi = (v.ravel() for v in np.meshgrid(theta, phi, indexing="ij"))
    # in the plane of the ray and across it, after the lens
    inward = np.stack([np.cos(theta) * np.cos(phi), np.cos(theta) * np.sin(phi), -np.sin(theta)])
    across = np.stack([-np.sin(phi), np.cos(phi), 0 * phi])
    field = {
        "radial": inward,
        "azimuthal": across,
        "x": np.cos(phi) * inward - np.sin(phi) * across,
        "circular": np.exp(1j * phi) * (inward + 1j * across),
    }[polarization]
    wave = np.exp(2j * np.pi * n / WAVELENGTH * np.outer(x_nm, np.sin(theta) * np.cos(phi)))
    e = wave @ (np.sqrt(np.cos(theta)) * np.sin(theta) * field).T
    return (np.abs(e) ** 2).sum(axis=1)


def _fwhm(profile, step):
    """Full width at half maximum about the middle, linear between the points."""
    y, half = np.asarray(profile, float), 0.5 * np.max(profile)
    above = np.nonzero(y >= half)[0]
    a, b = above[0], above[-1]
    right = b + (y[b] - half) / (y[b] - y[b + 1])
    left = a - (y[a] - half) / (y[a] - y[a - 1])
    return (right - left) * step


@pytest.mark.parametrize("na, n", [(0.3, 1.0), (0.9, 1.0), (1.2, 1.333), (1.4, 1.518)])
@pytest.mark.parametrize("polarization", ["radial", "azimuthal", "x", "circular"])
def test_the_vectorial_focus_is_the_sum_of_plane_waves(polarization, na, n):
    step = WAVELENGTH / na / 40
    x = (np.arange(81) - 40) * step
    psf = SR.vectorial_psf((1, 81), na, WAVELENGTH, step, n_immersion=n, polarization=polarization)
    expected = _pupil_sum(x, na, n, polarization)
    np.testing.assert_allclose(psf[0] / psf[0].max(), expected / expected.max(), atol=1e-4)


def test_the_width_of_the_radial_focus_at_high_aperture():
    step = 4.0
    widths = {
        p: _fwhm(SR.vectorial_psf((1, 201), 1.4, WAVELENGTH, step, polarization=p)[0], step)
        for p in ("radial", "circular")
    }
    assert widths["radial"] == pytest.approx(241.0, abs=1.5)
    assert widths["circular"] == pytest.approx(209.0, abs=1.5)


@pytest.mark.parametrize("na, n", [(0.3, 1.0), (1.2, 1.333), (1.4, 1.518)])
def test_the_gaussian_model_is_a_gaussian_beam(na, n):
    """The intensity on the axis is 1 / (1 + (z / z_R)^2), with z_R = pi w0^2 n / wavelength of the
    waist w0 that the model has in the focal plane."""
    step = WAVELENGTH / na / 40
    lateral = SR.psf_volume((1, 1, 161), na, WAVELENGTH, step, 1.0, n, model="gaussian")[0, 0]
    waist = _fwhm(lateral, step) / np.sqrt(2 * np.log(2))
    rayleigh = np.pi * waist**2 * n / WAVELENGTH
    dz = rayleigh / 40
    axial = SR.psf_volume((201, 1, 1), na, WAVELENGTH, step, dz, n, model="gaussian")[:, 0, 0]
    assert _fwhm(axial, dz) == pytest.approx(2 * rayleigh, rel=5e-3)
