"""What a localisation fit reports: whether it converged, and the Poisson deviance.

`fit2DGaussian` returns 1 when the minimiser converged and 0 when it did not; the
code of the minimiser is in `vars[12]`. `vars[17]` is the Poisson deviance per pixel,
2 / n sum [M - C + C ln(C / M)], near 1 when the model describes the image.
"""
import numpy as np
import pytest
import tttrlib


def image_of(seed, amplitude=60.0, sigma=1.4, background=2.0, size=15):
    y, x = np.mgrid[0:size, 0:size]
    expected = background + amplitude * np.exp(-((x - 7.3) ** 2 + (y - 6.6) ** 2) / (2 * sigma ** 2))
    return np.random.default_rng(seed).poisson(expected).astype(float)


def deviance(image, model):
    seen = image > 0
    return 2.0 * ((model - image).sum() + (image[seen] * np.log(image[seen] / model[seen])).sum()) / image.size


@pytest.mark.parametrize("seed", [1, 2, 3, 4])
def test_chi2_is_the_poisson_deviance_per_pixel(seed):
    image = image_of(seed)
    assert (image == 0).any() or seed != 1, "seed 1 has pixels without a count"
    result = tttrlib.ImageLocalizer().fit(image, return_model=True)
    assert result.chi2 == pytest.approx(deviance(image, result.model), rel=1e-9)


def test_the_deviance_is_near_one_for_an_image_drawn_from_the_model():
    values = [tttrlib.ImageLocalizer().fit(image_of(seed)).chi2 for seed in range(40)]
    assert np.mean(values) == pytest.approx(1.0, abs=0.1)


def test_a_fit_that_converged_reports_success():
    result = tttrlib.ImageLocalizer().fit(image_of(1))
    assert result.parameters[12] in (1, 2, 4)
    assert result.status == 1
    assert result.success is True


def test_a_fit_that_could_not_start_reports_no_success():
    """An amplitude that is not a number gives no finite start value: the minimiser returns 0."""
    result = tttrlib.ImageLocalizer().fit(image_of(1), guess={"amplitude": float("nan")})
    assert result.parameters[12] == 0
    assert result.status == 0
    assert result.success is False


def test_the_function_returns_what_the_minimiser_says():
    start = [7.0, 7.0, float("nan"), 1.5, 1.0, 2.0] + [0.0] * 12
    start[15] = 1.0
    vars_ = tttrlib.VectorDouble(start)
    assert tttrlib.localization.fit2DGaussian_numpy(vars_, image_of(1)) == 0
    assert vars_[12] == 0
