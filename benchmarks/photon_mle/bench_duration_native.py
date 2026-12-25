"""Native PhotonMLE duration likelihood against the independent simulator prototype."""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import tttrlib

from bench_calibrated_background import blank_rate
from bench_simengine_global import simulate


def main():
    reference = np.load(sys.argv[1]); output = Path(sys.argv[2]); rows = []; arrays = {}
    for seed in tuple(int(x) for x in os.environ.get("PHOTON_SIM_SEEDS", "44,55,66,77,88,99").split(",")):
        for rate in (0.0, 250.0):
            measured = blank_rate(seed, rate)
            micro, pol, _, irf, bg, dt, truth, _rho, times = simulate(seed, rate)
            n = len(irf); bgs = np.r_[bg, bg]; bgs /= bgs.sum()
            config = dict(convolution_mode="fit23", dt=dt, period=n * dt,
                          irf=np.r_[irf, irf].tolist(), background=bgs.tolist(),
                          g=1.0, l1=0.0, l2=0.0, rho_mode="perrin", n_threads=1,
                          x0=[4.0, .1, .38, 1.0], background_rate_khz=measured / 1000,
                          background_duration_likelihood=True)
            start = time.process_time(); model = tttrlib.PhotonMLE(json.dumps(config))
            build_s = time.process_time() - start
            for count in (20, 70, 200):
                size = min(100, len(micro) // count); end = size * count
                m = np.ascontiguousarray(micro[:end]); p = np.ascontiguousarray(pol[:end])
                offsets = np.arange(size + 1, dtype=np.int64) * count
                durations = (times[offsets[1:] - 1] - times[offsets[:-1]]) * 1000
                best = float("inf")
                for _ in range(3):
                    start = time.process_time(); fit = model.fit_photons(m, p, offsets, durations)
                    best = min(best, time.process_time() - start)
                cols = fit.columns(); key = f"{seed}_{rate:g}_{count}"
                tau = np.array(cols["tau"]); reason = np.array(cols["reason"])
                a = reference[key + "_photon_duration"]; base = reference[key + "_fit23"]
                ok = reference[key + "_mutual"] & (reason == 0) & np.isfinite(tau)
                arrays[key + "_tau"] = tau; arrays[key + "_reason"] = reason
                arrays[key + "_gamma"] = np.array(cols["gamma"])
                error = np.abs(tau[ok] - a[ok]) / a[ok]
                gaps = []
                for b in np.flatnonzero(ok & (np.abs(tau - a) / np.maximum(a, 1e-12) > .1)):
                    sl = slice(offsets[b], offsets[b + 1]); mm, pp = m[sl], p[sl]
                    expected = measured * durations[b] / 1000
                    def joint(t, gamma, rho):
                        ll = model.log_likelihood([t, gamma, .38, rho, 0.0], mm, pp, True)
                        if expected <= 0:
                            return ll
                        total = expected / max(gamma, 1e-12); intervals = count - 1
                        return ll - (total - intervals - intervals * np.log(total / intervals))
                    gamma_ref = reference[key + "_gamma"][b]
                    sp = int(np.count_nonzero(pp == 0)); ss = count - sp
                    fp = sp - gamma_ref * count * .5; fs = ss - gamma_ref * count * .5
                    anisotropy = (fp - fs) / (fp + 2 * fs)
                    rho_ref = max(a[b] * anisotropy / (.38 - anisotropy), 1e-4)
                    gaps.append(joint(tau[b], cols["gamma"][b], cols["rho"][b]) - joint(a[b], gamma_ref, rho_ref))
                row = dict(seed=seed, rate=rate, photons=count, selected=int(ok.sum()),
                           native_seconds=best, table_build_seconds=build_s,
                           median_relative_vs_prototype=float(np.median(error)),
                           p95_relative_vs_prototype=float(np.quantile(error, .95)),
                           fraction_over_10_percent=float(np.mean(error > .1)),
                           discrepancies=int(len(gaps)), native_lower_joint=int(np.sum(np.asarray(gaps) < -1e-6)),
                           native_higher_joint=int(np.sum(np.asarray(gaps) > 1e-6)),
                           median_bias_native=float(np.median(tau[ok]) - truth),
                           median_bias_fit23=float(np.median(base[ok]) - truth))
                rows.append(row); print(json.dumps(row), flush=True)
    output.write_text(json.dumps(rows, indent=2) + "\n")
    np.savez_compressed(output.with_suffix(".npz"), **arrays)


if __name__ == "__main__":
    main()
