# SPDX-License-Identifier: MIT
"""Array-detector reconstructions and the FRC on data with known answers."""
import numpy as np
import pytest

import tttrlib

SR = tttrlib.CLSMSuperRes


def _blobs(ny, nx, dy=0.0, dx=0.0, spots=((0.45, 0.4, 3.0, 5.0), (0.6, 0.65, 2.5, 3.0))):
    y, x = np.mgrid[0:ny, 0:nx]
    return sum(a * np.exp(-((y - fy * ny - dy) ** 2 + (x - fx * nx - dx) ** 2) / (2 * s * s))
               for fy, fx, s, a in spots)


# ---- detector grids

def test_detector_grids():
    assert SR.detector_grid(3, "rect").tolist() == [
        [-1, -1], [-1, 0], [-1, 1], [0, -1], [0, 0], [0, 1], [1, -1], [1, 0], [1, 1]]
    row = np.sqrt(3) / 2
    np.testing.assert_allclose(SR.detector_grid(3, "hex"), [
        [-row, -0.5], [-row, 0.5], [0, -1], [0, 0], [0, 1], [row, -0.5], [row, 0.5]], atol=1e-15)
    hexagonal = SR.detector_grid(7, "hex")
    apart = np.linalg.norm(hexagonal[:, None] - hexagonal[None], axis=-1)
    np.fill_diagonal(apart, np.inf)
    np.testing.assert_allclose(apart.min(axis=1), 1.0)
    with pytest.raises(ValueError):
        SR.detector_grid(3, "round")


# ---- pixel reassignment

def test_whole_pixel_shifts_are_found_and_undone():
    image = _blobs(48, 40)
    moves = [(0, 0), (3, -2), (0, 0), (-4, 1), (2, 3)]
    cube = np.stack([np.roll(image, m, axis=(0, 1)) for m in moves])
    found = SR.shift_vectors(cube, usf=1)
    np.testing.assert_allclose(found, -np.array(moves), atol=1e-12)
    out = SR.apr_reconstruction(cube, usf=1)
    assert out.shape == (1, 48, 40)
    np.testing.assert_allclose(out[0], 5 * image, atol=1e-12 * image.max() * 48)


def test_fractional_shifts():
    moves = np.array([(0.7, -1.3), (-0.4, 0.2), (0.0, 0.0), (1.5, 0.6)])
    cube = np.stack([_blobs(48, 40, *m) for m in moves])
    found = SR.shift_vectors(cube, usf=20, ref_idx=2)
    np.testing.assert_allclose(found, -moves, atol=0.16)
    assert (found[2] == 0).all()
    np.testing.assert_allclose(SR.shift_vectors(np.moveaxis(cube, 0, 2), usf=20, ref_idx=2,
                                                channels_last=True), found, atol=1e-12)
    out = SR.apr_reconstruction(cube, usf=20, ref_idx=2)[0]
    plain = cube.sum(axis=0)
    truth = 4 * _blobs(48, 40)
    assert np.abs(out - truth).max() < 0.25 * np.abs(plain - truth).max()
    assert out.sum() == pytest.approx(cube.sum(), rel=1e-6)


# ---- focus-ISM

def _spot(position, sigma):
    g = np.exp(-(position ** 2).sum(axis=1) / (2 * sigma ** 2))
    return g / g.sum()


@pytest.mark.parametrize("geometry", ["rect", "hex"])
@pytest.mark.parametrize("parallelize", [False, True])
def test_focus_ism_of_a_known_mixture(geometry, parallelize):
    # The centre holds focal light only. Outside, the background fraction grows
    # with the distance; the pattern is symmetric, so nothing has to be shifted.
    position = SR.detector_grid(5, geometry)
    y, x = np.mgrid[-20:21, -20:21]
    fraction = np.clip((np.maximum(abs(y), abs(x)) - 7) / 16.0, 0, 0.8)
    counts = 1000.0 + 0 * fraction
    cube = counts * ((1 - fraction) * _spot(position, 1.1)[:, None, None]
                     + fraction * _spot(position, 3.7)[:, None, None])
    given = {} if geometry == "rect" else {"detector_coords": position}
    signal, background, total = SR.focus_reconstruction(cube, parallelize=parallelize, **given)
    np.testing.assert_allclose(total, counts, rtol=1e-9)
    np.testing.assert_allclose(signal + background, total, rtol=1e-12)
    np.testing.assert_allclose(background / total, fraction, atol=1e-3)


def test_focus_ism_threshold_and_layout():
    cube = 4.0 * _spot(SR.detector_grid(3), 1.0)[:, None, None] * np.ones((1, 24, 24))
    signal, background, total = SR.focus_reconstruction(cube, threshold=5.0)
    assert (signal == 0).all()
    np.testing.assert_allclose(background, total)
    with pytest.raises(RuntimeError):
        SR.focus_reconstruction(cube[:7])


# ---- s2ISM

def _step_by_sums(data, psf, start, steps):
    """Richardson-Lucy with the convolutions written out as sums over pixels."""
    nz, nc, ny, nx = psf.shape
    psf = psf / psf.sum(axis=(1, 2, 3), keepdims=True)
    yy, xx = np.arange(ny), np.arange(nx)
    ly = (yy[:, None] - yy[None] + ny // 2) % ny      # [to, from]
    lx = (xx[:, None] - xx[None] + nx // 2) % nx
    spread = psf[:, :, ly[:, None, :, None], lx[None, :, None, :]]
    obj = start.copy()
    for _ in range(steps):
        model = np.einsum("zcyxab,zab->cyx", spread, obj)
        obj = obj * np.einsum("zcyxab,cyx->zab", spread, data / model)   # the transpose
    return obj


@pytest.mark.parametrize("shape", [(7, 5), (6, 5), (4, 6)])
@pytest.mark.parametrize("from_sum", [False, True])
def test_s2ism_equals_written_out_sums(shape, from_sum):
    rng = np.random.default_rng(1)
    data = rng.uniform(1, 9, (3, *shape))
    psf = rng.uniform(0, 1, (2, 3, *shape))
    start = np.full((2, *shape), data.sum() / (2 * shape[0] * shape[1]))
    if from_sum:
        start = np.stack([data.sum(axis=0) / 2] * 2)
    got = SR.s2ism_reconstruction(data, psf, max_iter=4, init_from_sum=from_sum)
    np.testing.assert_allclose(got, _step_by_sums(data, psf, start, 4), rtol=1e-10)


@pytest.mark.parametrize("ny, nx", [(21, 17), (22, 16), (21, 16)])
def test_s2ism_delta_psf_returns_the_data(ny, nx):
    # every element sees the object displaced, and one step undoes it
    truth = 1.0 + _blobs(ny, nx)
    moves = [(0, 0), (1, -2), (-3, 1)]
    psf = np.zeros((1, 3, ny, nx))
    for c, (dy, dx) in enumerate(moves):
        psf[0, c, ny // 2 + dy, nx // 2 + dx] = 1.0
    data = np.stack([np.roll(truth, m, axis=(0, 1)) for m in moves]) / 3
    for steps in (1, 5):
        got = SR.s2ism_reconstruction(data, psf, max_iter=steps)
        np.testing.assert_allclose(got[0], truth, rtol=1e-10)


def _two_plane_psf(n):
    """A focal plane with a small spot and a defocused one with a wide spot."""
    y, x = np.mgrid[0:n, 0:n] - n // 2
    psf = np.empty((2, 9, n, n))
    for z, (spot, array) in enumerate([(2.5, 2.0), (1.2, 0.7)]):
        for c, (dy, dx) in enumerate(SR.detector_grid(3)):
            weight = np.exp(-(dy ** 2 + dx ** 2) / (2 * array ** 2))
            psf[z, c] = weight * np.exp(-((y - dy / 2) ** 2 + (x - dx / 2) ** 2) / (2 * spot ** 2))
    return psf / psf.sum(axis=(1, 2, 3), keepdims=True)


def _seen(obj, psf):
    n = psf.shape[-1]
    transfer = np.fft.fft2(np.roll(psf, (-(n // 2), -(n // 2)), axis=(2, 3)))
    return np.clip(np.fft.ifft2((np.fft.fft2(obj)[:, None] * transfer).sum(axis=0)).real, 0, None)


@pytest.mark.parametrize("n", [32, 33])
def test_s2ism_keeps_the_counts_and_separates_two_planes(n):
    psf = _two_plane_psf(n)
    obj = np.full((2, n, n), 0.05)
    obj[1, 8, 9] = 4000.0     # in focus, on the left
    obj[0, 24, 23] = 4000.0   # out of focus, on the right
    data = _seen(obj, psf)
    got = SR.s2ism_reconstruction(data, psf, max_iter=150)
    assert got.sum() == pytest.approx(data.sum(), rel=1e-6)
    left = got[:, :16, :16].sum(axis=(1, 2))
    right = got[:, 17:, 17:].sum(axis=(1, 2))
    assert left[1] > 0.85 * left.sum()
    assert right[0] > 0.85 * right.sum()
    # sharper than the plain sum of the elements
    assert got[1].max() > 3 * data.sum(axis=0)[:16, :16].max()


def test_s2ism_auto_stop():
    psf = _two_plane_psf(15)
    rng = np.random.default_rng(4)
    data = rng.poisson(_seen(rng.uniform(0, 30, (2, 15, 15)), psf)).astype(float)

    def run(**kw):
        return SR.s2ism_reconstruction(data, psf, **kw)

    # always quiet: two steps; never quiet: all of them
    np.testing.assert_array_equal(run(max_iter=9, auto_stop=True, threshold=1e9), run(max_iter=2))
    np.testing.assert_array_equal(run(max_iter=9, auto_stop=True, threshold=0.0), run(max_iter=9))
    # the rule itself, from the counts after every number of steps
    focal = [data.sum() / 2] + [run(max_iter=i)[1].sum() for i in range(1, 40)]
    change = np.abs(np.diff(focal)) / data.sum()
    limit = np.sort(change)[20:22].mean()   # between two values: no tie
    quiet = change < limit
    stop = next(i for i in range(1, 39) if quiet[i] and quiet[i - 1]) + 1
    np.testing.assert_array_equal(run(max_iter=39, auto_stop=True, threshold=limit), run(max_iter=stop))
    with pytest.raises(RuntimeError):
        run(max_iter=0)


# ---- Fourier ring correlation

def test_frc_of_copies_and_ring_count():
    rng = np.random.default_rng(0)
    for shape, rings in [((64, 64), 46), ((65, 65), 47), ((32, 64), 36)]:
        a = rng.normal(size=shape)
        same = SR.frc_curve(a, 3 * a)
        assert same.size == rings
        np.testing.assert_allclose(same, 1.0, atol=1e-12)
        np.testing.assert_allclose(SR.frc_curve(a, -a), -1.0, atol=1e-12)
    assert (SR.frc_curve(np.zeros((16, 16)), np.ones((16, 16))) == 0).all()
    with pytest.raises(ValueError):
        SR.frc_curve(np.ones((8, 8)), np.ones((8, 9)))


def _band_limited_pair(cut, n=128, seed=7):
    """Two noisy images of an object without detail beyond `cut` cycles per pixel."""
    rng = np.random.default_rng(seed)
    spectrum = np.fft.fft2(rng.normal(size=(n, n)))
    f = np.hypot(np.fft.fftfreq(n)[:, None], np.fft.fftfreq(n)[None])
    truth = np.fft.ifft2(np.where(f < cut, spectrum, 0)).real
    truth /= truth.std()
    return [truth + 0.05 * rng.normal(size=(n, n)) for _ in range(2)]


@pytest.mark.parametrize("smoothing", ["lowess", "fit"])
@pytest.mark.parametrize("method", ["fixed", "3sigma", "5sigma"])
def test_frc_resolution_of_a_band_limited_object(method, smoothing):
    a, b = _band_limited_pair(0.25)
    result = SR.frc_resolution(a, b, pixel_size=50.0, method=method, smoothing=smoothing)
    # the smoothing window is 0.035 cycles per pixel wide and moves a sharp edge by up to half of it
    assert result[0] == pytest.approx(50.0 / 0.25, rel=0.1)
    resolution, k, frc, k_fine, smooth, threshold = result
    assert k.size == frc.size and k_fine.size == smooth.size == 100 * k.size
    assert k[-1] == pytest.approx(1 / (np.sqrt(2) * 50.0))


def test_frc_smoothing_is_a_tricube_weighted_line():
    a, b = _band_limited_pair(0.2, n=48)
    _, k, frc, k_fine, smooth, threshold = SR.frc_resolution(a, b)
    np.testing.assert_allclose(threshold, 1 / 7)
    dense = np.interp(k_fine, k, frc)
    n = k_fine.size
    r = int(np.ceil(0.05 * n))
    for i in (0, 3, r // 2, n // 3, n - r // 3, n - 1):
        first = min(max(i - r // 2, 0), n - r)
        near = np.arange(first, first + r)
        u = np.abs(near - i) / np.abs(near - i).max()
        # polyfit squares its weights
        line = np.polyfit(near - i, dense[near], 1, w=np.sqrt((1 - u ** 3) ** 3))
        assert smooth[i] == pytest.approx(line[1], abs=1e-10)


def test_frc_without_a_crossing():
    a = np.random.default_rng(1).normal(size=(32, 32))
    assert SR.frc_resolution(a, a)[0] == np.inf
    for bad in ({"method": "2sigma"}, {"smoothing": "spline"}):
        with pytest.raises(ValueError):
            SR.frc_resolution(a, a, **bad)
