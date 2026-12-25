# SPDX-License-Identifier: BSD-3-Clause
"""Independent references for PhotonMLE: an exact sampler of its model and a brute-force
photon-by-photon likelihood.

Neither shares code with the C++ class. The brute force sums, for every photon interval and
every IRF bin, the box integral of the periodically summed exponential written through its
second antiderivative ``G(u) = u/k - (1 - e^{-ku})/k^2`` (``u > 0``) and the geometric sum of
the later periods -- no recursion over bins, which is what the class uses. The sampler draws
from the same model the class scores (piecewise-constant IRF, periodic wrap, window
truncation), so a fit of its photons has a known answer.
"""
from __future__ import annotations

import json

import numpy as np


def gaussian_irf(n: int, dt: float, t0: float, fwhm: float, g_vh: float = 1.0) -> np.ndarray:
    """Expected counts of a Gaussian IRF per bin (VV | VH), 1e4 counts per half."""
    edges = np.arange(n + 1) * dt
    from math import erf, sqrt

    s = fwhm / (2 * np.sqrt(2 * np.log(2)))
    cdf = np.array([0.5 * (1 + erf((e - t0) / (sqrt(2) * s))) for e in edges])
    h = np.diff(cdf) * 1e4
    return np.concatenate([h, h * g_vh])


def config(irf, *, dt, period, binning=1, g=1.0, l1=0.0, l2=0.0, background=None,
           window=None, **kw) -> str:
    n = len(irf) // 2
    lo, hi = window if window is not None else (0, n)
    c = {"dt": dt, "period": period, "binning": binning, "g": g, "l1": l1, "l2": l2,
         "irf": list(map(float, irf)), "fit_start": int(lo), "fit_stop": int(hi), "n": n}
    if background is not None:
        c["background"] = list(map(float, background))
    c.update(kw)
    return json.dumps(c)


def simulate_burst(rng, n_photons, *, tau, rho, r0, gamma, irf, background, dt, period,
                   window, binning=1, g=1.0, l1=0.0, l2=0.0):
    """Photons ``(micro, pol)`` of one burst, drawn from PhotonMLE's model.

    ``micro`` in raw TAC channels (``binning`` per IRF bin). Fluorescence: an IRF bin by
    its counts, uniform inside it, plus an exponential decay time; the polarisation by
    rejection on ``1 + (2 - 3 l1) r(t)`` (VV) and ``(1 - (1 - 3 l2) r(t)) / g`` (VH);
    wrapped by the period; photons outside the window are discarded and redrawn.
    Background: a (polarisation, bin) by the pattern inside the window, uniform inside.
    """
    n = len(irf) // 2
    lo, hi = window
    irf = np.asarray(irf, float).reshape(2, n)
    bg = np.asarray(background, float).reshape(2, n)
    bgw = bg.copy()
    bgw[:, :lo] = 0
    bgw[:, hi:] = 0
    micro, pol = [], []
    wmax = max(1 + abs(2 - 3 * l1) * abs(r0), (1 + abs(1 - 3 * l2) * abs(r0)) / g)
    d = dt / binning
    while len(micro) < n_photons:
        if gamma > 0 and rng.random() < gamma and bgw.sum() > 0:
            flat = bgw.ravel() / bgw.sum()
            k = rng.choice(flat.size, p=flat)
            p, b = divmod(int(k), n)
            t = (b + rng.random()) * dt
        else:
            while True:
                p = int(rng.integers(0, 2))
                ip = irf[p] / irf[p].sum()
                j = rng.choice(n, p=ip)
                s = (j + rng.random()) * dt
                td = rng.exponential(tau)
                r = r0 * np.exp(-td / rho)
                w = (1 + (2 - 3 * l1) * r) if p == 0 else (1 - (1 - 3 * l2) * r) / g
                # the two IRF halves have their own areas: weight by them as the model does
                w *= irf[p].sum() / irf.sum(axis=1).max()
                if rng.random() * wmax < w:
                    t = (s + td) % period
                    b = int(t // dt)
                    if lo <= b < hi:
                        break
        micro.append(int(t // d))
        pol.append(p)
    return np.array(micro, np.int32), np.array(pol, np.int8)


def _G(u, k):
    u = np.asarray(u, float)
    x = k * u
    out = np.zeros_like(u)
    pos = u > 0
    xs = x[pos]
    small = xs < 1e-2
    om = np.where(small, xs * (0.5 - xs / 6 + xs * xs / 24 - xs ** 3 / 120),
                  1 - (-np.expm1(-xs)) / np.where(xs == 0, 1, xs))
    out[pos] = u[pos] * om / k
    return out


def component_mass(a, b, irf_half, k, dt, period):
    """Mass over each ``[a, b)`` (ns) of ``IRF (x) e^{-kt}``, periodic, by brute force."""
    a = np.asarray(a, float)[:, None]
    b = np.asarray(b, float)[:, None]
    n = len(irf_half)
    c = (np.arange(n) * dt)[None, :]
    d = c + dt
    w = np.asarray(irf_half, float)[None, :] / dt
    box0 = _G(b - c, k) - _G(b - d, k) - _G(a - c, k) + _G(a - d, k)
    q = np.exp(-k * period)
    # later periods: every argument positive, the linear part of G cancels
    later = (np.exp(-k * (b - c)) - np.exp(-k * (b - d)) - np.exp(-k * (a - c))
             + np.exp(-k * (a - d))) / (k * k) * (q / (1 - q))
    return np.sum(w * (box0 + later), axis=1)


def log_likelihood(micro, pol, params, *, irf, background, dt, period, window, binning=1,
                   g=1.0, l1=0.0, l2=0.0, mirror=False):
    """Brute-force ``sum log P`` of PhotonMLE's model at ``[tau, gamma, r0, rho, sigma]``."""
    tau, gamma, r0, rho = params[:4]
    sigma = params[4] if len(params) > 4 else 0.0
    n = len(irf) // 2
    lo, hi = window
    irf = np.asarray(irf, float).reshape(2, n)
    bg = np.asarray(background, float).reshape(2, n)
    k1, k2 = 1 / tau, 1 / tau + 1 / rho
    beta = [1.0, 1.0 / g]
    alpha = [2 - 3 * l1, (-1 + 3 * l2) / g]
    edges = np.arange(lo, hi) * dt
    Z = 0.0
    for p in range(2):
        Z += beta[p] * component_mass(edges, edges + dt, irf[p], k1, dt, period).sum()
        Z += r0 * alpha[p] * component_mass(edges, edges + dt, irf[p], k2, dt, period).sum()
    zb = bg[:, lo:hi].sum()
    zs = irf[:, lo:hi].sum()
    micro = np.asarray(micro)
    pol = np.asarray(pol)
    d = dt / binning
    a = micro * d
    b = a + d
    bins = micro // binning
    keep = (bins >= lo) & (bins < hi)
    a, b, bins, pol = a[keep], b[keep], bins[keep], pol[keep]
    P = np.zeros(a.size)
    for p in range(2):
        sel = (pol == p) | (pol == 2) if not mirror else np.ones(a.size, bool)
        if not sel.any():
            continue
        F = (beta[p] * component_mass(a[sel], b[sel], irf[p], k1, dt, period)
             + r0 * alpha[p] * component_mass(a[sel], b[sel], irf[p], k2, dt, period))
        frac = (b[sel] - a[sel]) / dt
        P[sel] += (1 - gamma - sigma) * F / Z
        if zb > 0:
            P[sel] += gamma * bg[p][bins[sel]] * frac / zb
        P[sel] += sigma * irf[p][bins[sel]] * frac / zs
    return float(np.sum(np.log(P)))
