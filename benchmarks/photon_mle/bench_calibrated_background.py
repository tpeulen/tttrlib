"""Independent simulated background calibration for low-count global fits.

Uses a separate tttrlib SimEngine blank to estimate a count rate, then computes
each observation's expected background fraction from that rate and its own
first-to-last photon duration. It never uses simulated species labels to set a
fit parameter. The free-background fit23 baseline is from the same simulated
photon streams produced by bench_simengine_global.py.
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import tttrlib

from bench_simengine_global import simulate, vd


def blank_rate(seed, rate):
    if rate == 0:
        return 0.0
    system = tttrlib.SimSystem()
    sp = tttrlib.SimSpecies(); sp.D = 0.0; sp.q = vd([0.0, 0.0])
    system.add_species(sp)
    system.set_rate_matrices(vd([0.0]), vd([0.0]))
    system.set_background(vd([rate, rate]))
    system.add_fluorophore(0.0, 0.0, 0.0, 0, False)
    settings = tttrlib.SimIntegrator(); settings.dt = 0.01
    settings.n_channels = 2; settings.n_ph_max = 1000
    settings.seed_diffusion = seed + 1000; settings.seed_emission = seed + 2000
    engine = tttrlib.SimEngine(system, tttrlib.SimGrid.gaussian3d(0.5, 1, 1, 2, 0.05, 1),
                               tttrlib.VectorSimGrid([]), settings)
    engine.run()
    selected = np.asarray(engine.event_type()) == 0
    t = (np.asarray(engine.macro_window(), dtype=float)[selected] * settings.dt +
         np.asarray(engine.arrival_time(), dtype=float)[selected])
    return (len(t) - 1) / (t[-1] - t[0])


def main():
    baseline = np.load(sys.argv[1])
    output = Path(sys.argv[2]); rows, arrays = [], {}
    rate_scale = float(os.environ.get("PHOTON_BACKGROUND_RATE_SCALE", "1"))
    g = float(os.environ.get("PHOTON_SIM_G", "1.0"))
    l1 = float(os.environ.get("PHOTON_SIM_L1", "0.0"))
    l2 = float(os.environ.get("PHOTON_SIM_L2", "0.0"))
    if not np.isfinite(rate_scale) or rate_scale < 0:
        raise ValueError("invalid background rate scale")
    for seed in tuple(int(x) for x in os.environ.get("PHOTON_SIM_SEEDS", "11,22,33").split(",")):
        for rate in (0.0, 250.0):
            estimated_rate = blank_rate(seed, rate) * rate_scale
            micro, pol, _, irf, bg, dt, tau, rho, times = simulate(seed, rate)
            n = len(irf); bgs = np.r_[bg, bg]; bgs /= bgs.sum()
            irfs = np.r_[irf, irf]
            setup = list(tttrlib.setup_vector("fit23", dt=dt, period=n * dt,
                g_factor=g, l1=l1, l2=l2, soft_bifl_scatter_flag=False, objective="poisson_mle"))
            legacy_model = tttrlib.DecayFit2("fit23", setup, irfs.tolist())
            problem = tttrlib.DecayFitProblem(2, n, dt)
            problem.irf = vd(irfs); problem.background = vd(bgs)
            fixed = tttrlib.DecayFitConstraints(tttrlib.VectorInt32([0, -1, -1, 0]))
            for count in (20, 70, 200):
                size = min(100, len(micro) // count)
                key = f"{seed}_{rate:g}_{count}"
                legacy = baseline[key + "_fit23_tau"]
                free = baseline[key + "_tau"]
                free_reason = baseline[key + "_reason"]
                tau_out, legacy_fixed, reasons, fractions = [], [], [], []
                for b in range(size):
                    start, end = b * count, (b + 1) * count
                    gamma = min(0.999, max(0.0, estimated_rate * (times[end - 1] - times[start]) / count))
                    cfg = dict(convolution_mode="fit23", dt=dt, period=n * dt,
                        irf=np.r_[irf, irf].tolist(), background=bgs.tolist(),
                        g=g, l1=l1, l2=l2, x0=[4.0, gamma, 0.38, 1.0],
                        link=[0, -1, -1, 0], rho_mode="perrin", n_threads=1)
                    result = tttrlib.PhotonMLE(json.dumps(cfg)).fit_photons(
                        np.ascontiguousarray(micro[start:end]), np.ascontiguousarray(pol[start:end]),
                        np.array([0, count], np.int64)).columns()
                    tau_out.append(result["tau"][0]); reasons.append(result["reason"][0]); fractions.append(gamma)
                    bins = pol[start:end].astype(np.int32) * n + micro[start:end]
                    problem.data = vd(np.bincount(bins, minlength=2 * n))
                    reference = legacy_model.fit([4.0, gamma, 0.38, 1.0], fixed, problem)
                    legacy_fixed.append(reference.parameters[0])
                calibrated = np.array(tau_out); legacy_fixed = np.array(legacy_fixed); reasons = np.array(reasons)
                ok = ((legacy > dt / 2) & (legacy <= n * dt) & (free_reason == 0) & (reasons == 0) &
                      (legacy_fixed > dt / 2) & (legacy_fixed <= n * dt))
                if ok.sum() == 0:
                    raise RuntimeError("no mutually accepted fits")
                arrays[key + "_fit23"] = np.array(legacy)
                arrays[key + "_photon_free"] = np.array(free)
                arrays[key + "_photon_calibrated"] = calibrated
                arrays[key + "_fit23_calibrated"] = legacy_fixed
                arrays[key + "_calibrated_reason"] = reasons
                arrays[key + "_fraction"] = np.array(fractions)
                arrays[key + "_mutual"] = ok
                row = dict(seed=seed, rate=rate, calibration_rate=estimated_rate, rate_scale=rate_scale, photons=count, g=g, l1=l1, l2=l2,
                           selected=int(ok.sum()), fraction_median=float(np.median(fractions)))
                for name, values in (("fit23_free", legacy), ("photon_free", free),
                                     ("fit23_calibrated", legacy_fixed), ("photon_calibrated", calibrated)):
                    x = values[ok]
                    row[name] = dict(median_bias=float(np.median(x) - tau),
                        spread_iqr=float(np.subtract(*np.percentile(x, [75, 25])) / 1.349),
                        rmse=float(np.sqrt(np.mean((x - tau) ** 2))))
                rows.append(row); print(json.dumps(row), flush=True)
    output.write_text(json.dumps(rows, indent=2) + "\n")
    np.savez_compressed(output.with_suffix(".npz"), **arrays)


if __name__ == "__main__":
    main()
