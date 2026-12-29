"""`ImageLocalizer(model=1)` and `model=2`: two and three Gaussians.

The model image holds all Gaussians of the fit, and a fit without start values finds
the second and third spot.
"""
import numpy as np
import pytest
import tttrlib

SIZE, SIGMA, BACKGROUND = 15, 1.6, 5.0
SPOTS = [(4.5, 7.0, 250.0), (10.5, 7.0, 180.0), (7.5, 12.0, 120.0)]


def spots(n):
    y, x = np.mgrid[0:SIZE, 0:SIZE]
    image = np.full((SIZE, SIZE), BACKGROUND)
    for x0, y0, amplitude in SPOTS[:n]:
        image += amplitude * np.exp(-((x - x0) ** 2 + (y - y0) ** 2) / (2 * SIGMA ** 2))
    return image


def parameters_of(n):
    p = np.zeros(18)
    p[0:3] = SPOTS[0]
    p[3], p[4], p[5] = SIGMA, 1.0, BACKGROUND
    for k in range(1, n):
        p[3 + 3 * k:6 + 3 * k] = SPOTS[k]
    p[15] = 1.0
    p[16] = n - 1
    return p


@pytest.mark.parametrize("n", [1, 2, 3])
def test_the_model_image_holds_every_gaussian(n):
    localizer = tttrlib.ImageLocalizer(model=n - 1)
    np.testing.assert_allclose(localizer.model_image(parameters_of(n), (SIZE, SIZE)), spots(n), rtol=1e-9)


@pytest.mark.parametrize("n", [2, 3])
def test_a_fit_without_start_values_finds_every_spot(n):
    image = spots(n)
    result = tttrlib.ImageLocalizer(model=n - 1).fit(image, return_model=True)
    found = sorted((round(result.parameters[i], 1), round(result.parameters[i + 1], 1))
                   for i in (0, 6, 9)[:n])
    np.testing.assert_allclose(found, sorted((x0, y0) for x0, y0, _ in SPOTS[:n]), rtol=0, atol=0.15)
    np.testing.assert_allclose(result.model, image, atol=0.02 * image.max())
