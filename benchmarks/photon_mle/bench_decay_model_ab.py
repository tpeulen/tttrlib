"""Global fit23 and registered PhotonMLE on identical low-count decay rows.

This measures the generic decay-model interface used for histogram/pixel
fitting, including its Python conversion and a cold first call. It is not a
complete FLIM-image workflow. Set OMP_NUM_THREADS=1 for single-core timing.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import tttrlib


def main():
    n, dt = 256, .08
    t = np.arange(n) * dt
    irf = np.exp(-.5 * ((t - 1.4) / .16) ** 2)
    irf = np.r_[irf, irf]
    bg = np.ones(2 * n) / (2 * n)
    p = tttrlib.DecayFitProblem(2, n, dt)
    p.irf = tttrlib.VectorDouble(irf.tolist()); p.background = tttrlib.VectorDouble(bg.tolist())
    setup = dict(dt=dt, period=n * dt, g_factor=1.2, l1=.02, l2=.03,
                 soft_bifl_scatter_flag=False, objective="poisson_mle")
    models = {name: tttrlib.DecayFit2(name, list(tttrlib.setup_vector(name, **setup)), irf.tolist())
              for name in ("fit23", "photonmle")}
    curve = np.asarray(models["fit23"].model_curve([3.5, .15, .38, 1.2], p))
    curve /= curve.sum()
    records = []
    for count in (20, 70, 200):
        data = np.random.default_rng(201 + count).multinomial(count, curve, size=128).astype(float)
        flat = data.ravel().tolist()
        for fixed_bg in (True, False):
            links = [0, -1 if fixed_bg else 0, -1, 0]
            constraints = tttrlib.DecayFitConstraints(tttrlib.VectorInt32(links))
            outputs, timings = {}, {}
            for name, model in models.items():
                times = []
                for _ in range(3):
                    start = time.process_time()
                    outputs[name] = model.fit_many(p, flat, len(data), 2 * n, [3., .15, .38, 1.2], constraints)
                    times.append(time.process_time() - start)
                timings[name] = {"first_s": times[0], "best_s": min(times)}
            a = np.asarray(outputs["fit23"].parameters).reshape(-1, 4)[:, 0]
            b = np.asarray(outputs["photonmle"].parameters).reshape(-1, 4)[:, 0]
            valid = (a > dt / 2) & (b > dt / 2) & np.isfinite(a) & np.isfinite(b)
            err = np.abs(a[valid] - b[valid]) / a[valid]
            row = dict(photons=count, fixed_background=fixed_bg, rows=len(data),
                       timings=timings, mutually_valid=int(valid.sum()),
                       median_relative_tau_error=float(np.median(err)),
                       p95_relative_tau_error=float(np.quantile(err, .95)))
            records.append(row); print(json.dumps(row), flush=True)
    Path(sys.argv[1]).write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    main()
