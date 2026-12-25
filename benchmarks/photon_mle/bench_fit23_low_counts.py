"""Single-thread fit23 A/B on sparse FLIM-pixel or burst decays.

Run each build with OUT.npz; compare the parameter/objective arrays between builds.
The measured time includes the native batch fit, excluding simulation and list conversion.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import tttrlib


def main():
    out = Path(sys.argv[1])
    n, dt = 512, 0.08
    t = np.arange(n) * dt
    irf = np.concatenate([np.exp(-0.5 * ((t - 2) / 0.15) ** 2),
                          0.9 * np.exp(-0.5 * ((t - 2.08) / 0.18) ** 2)])
    bg = np.concatenate([1 + 0.5 * np.sin(t), 0.7 + 0.2 * np.cos(t)])
    bg /= bg.sum()
    rows, report = {}, {}
    for photons in (20, 70, 200):
        p = tttrlib.DecayFitProblem(2, n, dt)
        p.irf = tttrlib.VectorDouble(irf.tolist())
        p.background = tttrlib.VectorDouble(bg.tolist())
        for objective in ("poisson_mle", "p2s_mle"):
            for mode in ("fixed_background", "pattern", "soft_bifl"):
                setup = list(tttrlib.setup_vector("fit23", dt=dt, period=n * dt,
                    g_factor=1.2, l1=0.02, l2=0.03,
                    soft_bifl_scatter_flag=mode == "soft_bifl", objective=objective))
                fit = tttrlib.DecayFit2("fit23", setup, irf.tolist())
                curve = np.asarray(fit.model_curve([3.5, 0.15, 0.38, 1.2], p))
                curve = np.maximum(curve, 0); curve /= curve.sum()
                rng = np.random.default_rng(816 + photons)
                data = rng.multinomial(photons, curve, size=64).astype(float).ravel().tolist()
                links = [0, -1 if mode == "fixed_background" else 0, -1, 0]
                constraints = tttrlib.DecayFitConstraints(tttrlib.VectorInt32(links))
                best = float("inf")
                for _ in range(3):
                    start = time.process_time()
                    result = fit.fit_many(p, data, 64, 2 * n, [3.0, 0.15, 0.38, 1.2], constraints)
                    best = min(best, time.process_time() - start)
                key = f"{photons}/{objective}/{mode}"
                rows[key + "/parameters"] = np.asarray(result.parameters)
                rows[key + "/objective"] = np.asarray(result.objective)
                rows[key + "/results"] = np.asarray(result.results)
                report[key] = {"cpu_s": best, "us_per_fit": best * 1e6 / 64}
    np.savez_compressed(out, **rows)
    out.with_suffix(".json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
