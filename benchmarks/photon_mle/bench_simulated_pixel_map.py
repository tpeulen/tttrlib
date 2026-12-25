"""Compare raster-pixel photon aggregation and global VV/VH lifetime fitting.

Each pixel receives a fixed number of consecutive stationary SimEngine photons.
This is a synthetic pixel workload, not an image acquisition, reconstruction or
ChiSurf UI benchmark. Both paths start with the same per-photon arrays: fit23
includes dense histogram construction and PhotonMLE includes CSR construction
and its lookup-table build. Bias and RMSE are reported against simulated truth;
mutual fit acceptance is reported separately to expose rejected observations.
"""
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import numpy as np
import tttrlib

from bench_simengine_global import simulate, vd


def trial(seed: int, count: int, pixels: int, background_rate: float) -> dict:
    """Time both estimators on the same simulated fixed-count pixel photons."""
    micro, pol, is_bg, irf, bg, dt, tau, rho, _ = simulate(
        seed, background_rate, n_photons=pixels * count + 10
    )
    pixels = min(pixels, len(micro) // count)
    if pixels < 10:
        raise RuntimeError("too few simulated photons for ten pixels")
    n = len(irf)
    micro = micro[:pixels * count]
    pol = pol[:pixels * count]
    gamma = float(np.mean(is_bg[:pixels * count]))
    irfs = np.r_[irf, irf]
    bgs = np.r_[bg, bg]
    bgs /= bgs.sum()
    x0 = [4.0, .1, .38, 1.0]
    links = [0, 0, -1, 0]
    problem = tttrlib.DecayFitProblem(2, n, dt)
    problem.irf, problem.background = vd(irfs), vd(bgs)
    setup = tttrlib.setup_vector("fit23", dt=dt, period=n * dt, g_factor=1.0,
                                 l1=0.0, l2=0.0, soft_bifl_scatter_flag=False,
                                 objective="poisson_mle")
    fit = tttrlib.DecayFit2("fit23", list(setup), irfs.tolist())
    constraints = tttrlib.DecayFitConstraints(tttrlib.VectorInt32(links))

    start = time.process_time()
    row = np.repeat(np.arange(pixels), count)
    index = row * (2 * n) + pol.astype(np.int64) * n + micro
    dense = np.bincount(index, minlength=pixels * 2 * n).astype(float)
    old = fit.fit_many(problem, dense.tolist(), pixels, 2 * n, x0, constraints)
    old_seconds = time.process_time() - start

    start = time.process_time()
    config = dict(convolution_mode="fit23", dt=dt, period=n * dt, n=n,
                  irf=irfs.tolist(), background=bgs.tolist(), g=1.0, l1=0.0,
                  l2=0.0, x0=x0, link=links, rho_mode="perrin", n_threads=1,
                  exact_final=True, du=.1)
    mle = tttrlib.PhotonMLE(json.dumps(config))
    offsets = np.arange(pixels + 1, dtype=np.int64) * count
    result = mle.fit_photons(np.ascontiguousarray(micro), np.ascontiguousarray(pol), offsets)
    new_seconds = time.process_time() - start
    a = np.asarray(old.parameters).reshape(-1, 4)[:, 0]
    b = np.asarray(result.column_view("tau"))
    reason = np.asarray(result.column_view("reason"))
    old_ok = np.isfinite(a) & (a > dt / 2) & (a <= n * dt)
    new_ok = np.isfinite(b) & (b > dt / 2) & (b <= n * dt) & (reason == 0)
    both = old_ok & new_ok
    def statistics(values, valid):
        errors = values[valid] - tau
        return {"accepted": int(valid.sum()), "median_bias_ns": float(np.median(errors)),
                "rmse_ns": float(np.sqrt(np.mean(errors ** 2)))} if len(errors) else {"accepted": 0}
    return dict(seed=seed, photons=count, pixels=pixels, background_rate=background_rate,
                observed_background_fraction=gamma, true_tau_ns=tau, true_rho_ns=rho,
                fit23_s=old_seconds, photonmle_s=new_seconds,
                speedup=old_seconds / new_seconds,
                fit23=statistics(a, old_ok), photonmle=statistics(b, new_ok),
                mutually_accepted=int(both.sum()),
                p95_relative_difference=float(np.quantile(np.abs(a[both] - b[both]) / a[both], .95)) if both.any() else None)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--pixels", type=int, default=100)
    parser.add_argument("--seeds", default="11,22,33")
    args = parser.parse_args()
    records = []
    for seed in map(int, args.seeds.split(",")):
        for background in (0.0, 250.0):
            for count in (20, 70, 200):
                result = trial(seed, count, args.pixels, background)
                records.append(result)
                print(json.dumps(result), flush=True)
    args.output.write_text(json.dumps({"measurement": __doc__,
        "tttrlib": tttrlib.__version__, "omp_num_threads": os.getenv("OMP_NUM_THREADS"),
        "results": records}, indent=2) + "\n")


if __name__ == "__main__":
    main()
