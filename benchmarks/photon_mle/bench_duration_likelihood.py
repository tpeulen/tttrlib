"""Experimental global micro-time plus burst-duration count likelihood.

An independently simulated blank supplies the background rate. For this
fixed-photon-count experiment the first photon defines time zero, so the
remaining N-1 inter-arrival intervals give the rate likelihood. Given
expected background B=rate*duration and background fraction gamma, the
total expected count is B/gamma. This conditioning does not by itself model
real burst-search selection, diffusion, or uncertainty in the blank rate.
SciPy is used for this research benchmark only.
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import tttrlib
from scipy.optimize import minimize

from bench_calibrated_background import blank_rate
from bench_simengine_global import simulate


def duration_count_nll(photon_count, expected_background, gamma):
    """Negative rate log-likelihood for first-to-last fixed-count intervals."""
    if photon_count < 2 or expected_background < 0:
        raise ValueError("duration likelihood needs at least two photons and nonnegative background")
    if expected_background == 0:
        return 0.0 if gamma == 0 else np.inf
    if not 0 < gamma <= 1:
        return np.inf
    total = expected_background / gamma
    return total - (photon_count - 1) * np.log(total)


def main():
    baseline = np.load(sys.argv[1]); output = Path(sys.argv[2]); rows = []; arrays = {}
    rate_scale = float(os.environ.get("PHOTON_BACKGROUND_RATE_SCALE", "1"))
    if not np.isfinite(rate_scale) or rate_scale < 0:
        raise ValueError("invalid background rate scale")
    for seed in tuple(int(x) for x in os.environ.get("PHOTON_SIM_SEEDS", "11,22,33").split(",")):
        for rate in (0.0, 250.0):
            measured_rate = blank_rate(seed, rate) * rate_scale
            micro, pol, _, irf, bg, dt, truth_tau, _rho, times = simulate(seed, rate)
            n = len(irf); bgs = np.r_[bg, bg]; bgs /= bgs.sum()
            config = dict(convolution_mode="fit23", dt=dt, period=n * dt,
                          irf=np.r_[irf, irf].tolist(), background=bgs.tolist(),
                          g=1.0, l1=0.0, l2=0.0, rho_mode="perrin", n_threads=1)
            model = tttrlib.PhotonMLE(json.dumps(config))
            for count in (20, 70, 200):
                key = f"{seed}_{rate:g}_{count}"; size = min(100, len(micro) // count)
                legacy = baseline[key + "_fit23_tau"]; free = baseline[key + "_tau"]
                gamma_start = baseline[key + "_gamma"]; free_reason = baseline[key + "_reason"]
                candidate = np.full(size, np.nan); status = np.zeros(size, dtype=bool)
                fitted_gamma = np.full(size, np.nan)
                for b in range(size):
                    start, end = b * count, (b + 1) * count
                    m = np.ascontiguousarray(micro[start:end]); p = np.ascontiguousarray(pol[start:end])
                    background_count = measured_rate * (times[end - 1] - times[start])
                    sp = int(np.count_nonzero(p == 0)); ss = count - sp
                    def objective(x):
                        t, gamma = float(x[0]), float(x[1])
                        fp = sp - gamma * count * 0.5; fs = ss - gamma * count * 0.5
                        denom = fp + 2 * fs
                        if denom == 0:
                            return 1e100
                        r = (fp - fs) / denom
                        rho = 1e6 if abs(0.38 - r) < 1e-15 else max(t * r / (0.38 - r), 1e-4)
                        ll = model.log_likelihood([t, gamma, 0.38, rho, 0.0], m, p, False)
                        return -ll + duration_count_nll(count, background_count, gamma)
                    initial = [min(max(float(free[b]), 0.001), n * dt),
                               0.0 if rate == 0 else min(max(float(gamma_start[b]), 1e-6), .999)]
                    gamma_bounds = (0.0, 0.0) if rate == 0 else (1e-8, 0.999)
                    opt = minimize(objective, initial, method="L-BFGS-B",
                                   bounds=((0.001, n * dt), gamma_bounds))
                    candidate[b], fitted_gamma[b] = opt.x
                    status[b] = np.isfinite(opt.fun) and dt / 2 < opt.x[0] <= n * dt and opt.x[1] < .99
                ok = (legacy > dt / 2) & (legacy <= n * dt) & (free_reason == 0) & status
                arrays[key + "_fit23"] = legacy; arrays[key + "_photon_free"] = free
                arrays[key + "_photon_duration"] = candidate; arrays[key + "_gamma"] = fitted_gamma
                arrays[key + "_mutual"] = ok
                row = dict(seed=seed, rate=rate, measured_rate=measured_rate, rate_scale=rate_scale, photons=count,
                           selected=int(ok.sum()))
                if ok.any():
                    for name, values in (("fit23", legacy), ("photon_free", free), ("photon_duration", candidate)):
                        x = values[ok]
                        row[name] = dict(median_bias=float(np.median(x) - truth_tau),
                                         spread_iqr=float(np.subtract(*np.percentile(x, [75, 25])) / 1.349),
                                         rmse=float(np.sqrt(np.mean((x - truth_tau) ** 2))))
                rows.append(row); print(json.dumps(row), flush=True)
    output.write_text(json.dumps(rows, indent=2) + "\n")
    np.savez_compressed(output.with_suffix(".npz"), **arrays)


if __name__ == "__main__":
    main()
