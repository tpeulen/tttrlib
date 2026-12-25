"""Fixed-parameter fit23-mode photon emissions: LUT versus exact convolution."""
import json
import sys
import time
from pathlib import Path

import numpy as np
import tttrlib


def main():
    n, dt = 512, 0.08
    t = np.arange(n) * dt
    irf = np.concatenate([np.exp(-((t - 2) / 0.2) ** 2),
                          0.9 * np.exp(-((t - 2.08) / 0.23) ** 2)])
    bg = np.concatenate([1 + 0.2 * np.sin(t), 0.8 + 0.1 * np.cos(t)])
    bg /= bg.sum()
    model = tttrlib.PhotonMLE(json.dumps(dict(convolution_mode="fit23", dt=dt,
        period=n * dt, irf=irf.tolist(), background=bg.tolist(), g=1.2,
        l1=0.02, l2=0.03, rho_mode="fixed")))
    rng = np.random.default_rng(981)
    params = [3.5, 0.15, 0.38, 1.2, 0.0]
    report = {"table_bytes": model.table_bytes(), "cases": {}}
    for photons in (20, 70, 200):
        micro = rng.integers(0, n, photons, dtype=np.int32)
        pol = rng.integers(0, 2, photons, dtype=np.int8)
        case = {}
        for exact in (False, True):
            best = float("inf")
            for _ in range(3):
                start = time.process_time()
                for _ in range(1000):
                    score = model.log_likelihood(params, micro, pol, exact)
                best = min(best, (time.process_time() - start) / 1000)
            case["exact" if exact else "table"] = {"cpu_us": best * 1e6, "log_likelihood": score}
        case["speedup"] = case["exact"]["cpu_us"] / case["table"]["cpu_us"]
        report["cases"][str(photons)] = case
    Path(sys.argv[1]).write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
