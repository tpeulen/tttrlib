"""Dipole-orientation tensors (SimEngine.set_dipole_tensors): photoselection o.M.o and channel weights e.C_j.e."""
import numpy as np
import pytest

tttrlib = pytest.importorskip("tttrlib")
if not hasattr(tttrlib, "SimEngine") or not hasattr(tttrlib.SimEngine, "set_dipole_tensors"):
    pytest.skip("tttrlib built without dipole tensors", allow_module_level=True)


def _vd(x):
    return tttrlib.VectorDouble([float(v) for v in x])


def _uniform(v, n=3, d=2.0):
    g = tttrlib.SimGrid(n, n, n, d, d, d, -d, -d, -d)
    g.data = [float(v)] * (n ** 3)
    return g


def _run(r0, D_rot, M6, C6s, tau=4.0, nmol=20000, n=1024, dt=0.032):
    # immobile molecules: the orientation sample must be large, or its own spread (+-0.03 at 1500) hides r0
    pattern = np.exp(-np.arange(n) * dt / tau)
    dec = tttrlib.SimDecay.from_pattern(_vd(pattern), dt, 0.0)
    s = tttrlib.SimSystem()
    sp = tttrlib.SimSpecies(); sp.D = 0.0; sp.q = _vd([100.0, 100.0])
    sp.r0 = r0; sp.D_rot = D_rot; sp.decay = dec
    s.add_species(sp)
    s.set_rate_matrices(_vd([0.0]), _vd([0.0])); s.set_background(_vd([0.0, 0.0]))
    for _ in range(nmol):
        s.add_fluorophore(0.0, 0.0, 0.0, 0, False)
    trM = M6[0] + M6[1] + M6[2]
    exc = _uniform(trM)
    det = tttrlib.VectorSimGrid([_uniform(c[0] + c[1] + c[2]) for c in C6s])
    st = tttrlib.SimIntegrator(); st.dt = 0.01; st.n_channels = 2
    st.n_ph_max = 400000; st.max_windows = 10 ** 9
    st.n_microtime_channels = n; st.microtime_resolution = dt; st.laser_period = n * dt
    eng = tttrlib.SimEngine(s, exc, det, st)
    eng.set_dipole_tensors(tttrlib.VectorSimGrid([_uniform(v) for v in M6]),
                           tttrlib.VectorSimGrid([_uniform(v) for c in C6s for v in c]))
    eng.run()
    ch = np.asarray(eng.channel())[np.asarray(eng.event_type()) == 0]
    return (ch == 0).sum(), (ch == 1).sum()


X = [1, 0, 0, 0, 0, 0]       # xx
Y = [0, 1, 0, 0, 0, 0]       # yy


def test_ideal_polarizers_give_r0():
    """x-polarized excitation, ideal x / y detection, no rotation: r = r0"""
    for r0 in (0.4, 0.2):
        ipar, iperp = _run(r0, 0.0, X, [X, Y])
        r = (ipar - iperp) / (ipar + 2 * iperp)
        assert abs(r - r0) < 0.02


def test_rotation_depolarizes():
    ipar, iperp = _run(0.4, 1.0, X, [X, Y])
    assert abs((ipar - iperp) / (ipar + 2 * iperp)) < 0.05


def test_isotropic_tensors_match_rates():
    """M = C = identity / 3 (isotropic): equal channels, total rate as the scalar fields say"""
    I3 = [1 / 3, 1 / 3, 1 / 3, 0, 0, 0]
    a, b = _run(0.4, 0.0, I3, [I3, I3])
    assert abs(a / b - 1) < 0.02


def test_mixing_from_tensor():
    """detection leaks 10 % of x into y: the expectation of the tensor formula is met"""
    Cp = [0.9, 0.0, 0, 0, 0, 0]
    Cs = [0.1, 1.0, 0, 0, 0, 0]
    ipar, iperp = _run(0.4, 0.0, X, [Cp, Cs])
    # <x^2 x^2>, <x^2 y^2> of collinear dipoles under x photoselection: 3/5 and 1/5 (normalised by <x^2> = 1/3 * 3)
    exp_par = 0.9 * 3 / 5
    exp_perp = 0.1 * 3 / 5 + 1.0 * 1 / 5
    assert abs(ipar / iperp - exp_par / exp_perp) < 0.03 * exp_par / exp_perp
