"""A scalar decay has one observation per detected photon, with no polarization labels."""
import numpy as np
import pytest
import tttrlib


def problem(n=128):
    p = tttrlib.DecayFitProblem(1, n, .1)
    prompt = np.exp(-.5*((np.arange(n)-10)/1.5)**2)
    prompt /= prompt.sum()
    p.irf = tttrlib.VectorDouble(prompt.tolist())
    p.background = tttrlib.VectorDouble((np.ones(n)/n).tolist())
    return p


@pytest.mark.parametrize('name,x,fixed', [
    ('fit23', [3., .1, .38, 1.2], [0, 0, 0, 0]),
    ('fit24', [1., .08, 4., .3, 0.], [0, 0, 0, 0, -1]),
    ('fit25', [.5, 1.5, 3., 5., .1, .38], [-1, -1, -1, -1, 0, 0]),
])
def test_scalar_fit_recovers_lifetime_and_counts_once(name,x,fixed):
    p = problem()
    setup = tttrlib.setup_vector(name, dt=.1, period=12.8, g_factor=1.8, l1=.12, l2=.07,
                                soft_bifl_scatter_flag=False)
    fit = tttrlib.DecayFit2(name, setup, list(p.irf))
    truth = x.copy()
    if name == 'fit25': truth[0] = 3.
    expected = np.asarray(fit.model_curve(truth,p))
    assert expected.shape == (128,)
    assert expected.sum() == pytest.approx(1, rel=1e-6)
    data = np.random.default_rng(231).poisson(expected * 500000)
    p.data = tttrlib.VectorDouble(data.astype(float).tolist())
    outcome = fit.fit(x, tttrlib.DecayFitConstraints(tttrlib.VectorInt32(fixed)), p)
    model = np.asarray(p.model)
    assert model.sum() == pytest.approx(data.sum(), rel=.01)
    assert outcome.parameters[0] == pytest.approx(truth[0], rel=.08)
    assert np.mean((data-model)**2/np.maximum(model,1)) < 2
    assert np.isnan(outcome.results[-1]) and np.isnan(outcome.results[-2])
    assert fit.evaluate(list(outcome.parameters), p) == pytest.approx(outcome.objective, rel=.01)


def test_scalar_fit23_ignores_anisotropy_and_polarization_corrections():
    p = problem()
    a = tttrlib.DecayFit2('fit23', tttrlib.setup_vector('fit23',dt=.1,period=12.8,g_factor=1),list(p.irf))
    b = tttrlib.DecayFit2('fit23', tttrlib.setup_vector('fit23',dt=.1,period=12.8,g_factor=2,l1=.2,l2=.1),list(p.irf))
    np.testing.assert_allclose(a.model_curve([3,.1,0,1],p), b.model_curve([3,.1,.38,8],p),rtol=1e-12)
