"""Benchmark global PhotonMLE against fit23 on tttrlib SimEngine photons.

Each seed simulates a stationary fluorophore with a known monoexponential
lifetime, rotational diffusion, a measured-shaped IRF and a separate
micro-time background. Consecutive photons are grouped into pixel/burst-sized
observations. Timing includes PhotonMLE table construction and the fit;
tttrlib's fit23 receives the already-created decay matrix. Set OMP_NUM_THREADS=1.
"""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import tttrlib


def vd(x):
    return tttrlib.VectorDouble(np.asarray(x, dtype=float).tolist())


def simulate(seed, background_rate, n_photons=30000):
    n, dt, tau, rho = 256, 0.08, 3.5, 1.2
    t = np.arange(n) * dt
    irf = np.exp(-0.5 * ((t - 1.0) / 0.16) ** 2)
    irf /= irf.sum()
    decay = np.exp(-t / tau)
    pattern = tttrlib.SimDecay.convolve(vd(decay), vd(irf))
    species = tttrlib.SimSpecies()
    species.D = 0.0
    g = float(os.environ.get("PHOTON_SIM_G", "1.0"))
    l1 = float(os.environ.get("PHOTON_SIM_L1", "0.0"))
    l2 = float(os.environ.get("PHOTON_SIM_L2", "0.0"))
    species.q = vd([1000.0, 1000.0 / g])
    species.r0 = 0.38
    species.l1 = l1
    species.l2 = l2
    species.D_rot = 1.0 / (6.0 * rho)
    species.decay = tttrlib.SimDecay.from_pattern(pattern, dt, 0.0)
    system = tttrlib.SimSystem()
    system.add_species(species)
    system.set_rate_matrices(vd([0.0]), vd([0.0]))
    system.set_background(vd([background_rate, background_rate]))
    bg = 1.0 + 0.3 * np.cos(2 * np.pi * t / (n * dt))
    system.set_background_decay(tttrlib.SimDecay.from_pattern(vd(bg), dt, 0.0))
    system.add_fluorophore(0.0, 0.0, 0.0, 0, False)
    settings = tttrlib.SimIntegrator()
    settings.dt = 0.01
    settings.n_channels = 2
    settings.n_ph_max = n_photons
    settings.n_microtime_channels = n
    settings.microtime_resolution = dt
    settings.laser_period = n * dt
    settings.seed_diffusion = seed
    settings.seed_emission = seed + 100
    excitation = tttrlib.SimGrid.gaussian3d(0.5, 1.0, 1.0, 2.0, 0.05, 1.0)
    engine = tttrlib.SimEngine(system, excitation, tttrlib.VectorSimGrid([]), settings)
    engine.run()
    selected = np.asarray(engine.event_type()) == 0
    micro = np.asarray(engine.micro_time(), dtype=np.int32)[selected]
    pol = np.asarray(engine.channel(), dtype=np.int8)[selected]
    truth_bg = np.asarray(engine.emitting_species())[selected] == 1
    times = (np.asarray(engine.macro_window(), dtype=float)[selected] * settings.dt +
             np.asarray(engine.arrival_time(), dtype=float)[selected])
    return micro, pol, truth_bg, irf, bg, dt, tau, rho, times


def main():
    output = Path(sys.argv[1])
    records, fitted = [], {}
    g = float(os.environ.get("PHOTON_SIM_G", "1.0"))
    l1 = float(os.environ.get("PHOTON_SIM_L1", "0.0"))
    l2 = float(os.environ.get("PHOTON_SIM_L2", "0.0"))
    fixed_background = os.environ.get("PHOTON_SIM_FIXED_BACKGROUND") == "1"
    rho_mode = os.environ.get("PHOTON_SIM_RHO_MODE", "perrin")
    seeds = tuple(int(s) for s in os.environ.get("PHOTON_SIM_SEEDS", "11,22,33").split(","))
    for seed in seeds:
        for bg_rate in (0.0, 250.0):
            micro, pol, is_bg, irf, bg, dt, tau, rho, _times = simulate(seed, bg_rate)
            n = irf.size
            irfs = np.r_[irf, irf]
            bgs = np.r_[bg, bg]; bgs /= bgs.sum()
            setup = list(tttrlib.setup_vector("fit23", dt=dt, period=n * dt,
                g_factor=g, l1=l1, l2=l2, soft_bifl_scatter_flag=False,
                objective="poisson_mle"))
            problem = tttrlib.DecayFitProblem(2, n, dt)
            problem.irf = vd(irfs); problem.background = vd(bgs)
            fit = tttrlib.DecayFit2("fit23", setup, irfs.tolist())
            for count in (20, 70, 200):
                size = min(100, len(micro) // count)
                if size < 10:
                    raise RuntimeError("too few simulated photons")
                gamma = float(np.mean(is_bg[:size * count]))
                m = np.ascontiguousarray(micro[:size * count]); c = np.ascontiguousarray(pol[:size * count])
                offsets = np.arange(size + 1, dtype=np.int64) * count
                dense = np.zeros((size, 2 * n), dtype=float)
                for b in range(size):
                    sl = slice(offsets[b], offsets[b + 1])
                    dense[b] = np.bincount(c[sl].astype(np.int32) * n + m[sl], minlength=2 * n)
                config = dict(convolution_mode="fit23", dt=dt, period=n * dt, n=n,
                    irf=irfs.tolist(), background=bgs.tolist(), g=g, l1=l1, l2=l2,
                    x0=[4.0, gamma if fixed_background else max(gamma, 0.01), 0.38,
                        float(os.environ.get("PHOTON_SIM_RHO_START", "1.0"))],
                    link=[0, -1 if fixed_background else 0, -1, 0],
                    rho_mode=rho_mode, n_threads=1,
                    exact_final=os.environ.get("PHOTON_SIM_TABLE_ONLY") != "1",
                    du=float(os.environ.get("PHOTON_SIM_DU", "0.1")))
                t0 = time.process_time()
                model = tttrlib.PhotonMLE(json.dumps(config))
                build = time.process_time() - t0
                bounds = tttrlib.DecayFitConstraints(tttrlib.VectorInt32(config["link"]))
                old_t, new_t = [], []
                for _ in range(3):
                    t0 = time.process_time()
                    old = fit.fit_many(problem, dense.ravel().tolist(), size, 2 * n, config["x0"], bounds)
                    old_t.append(time.process_time() - t0)
                    t0 = time.process_time()
                    new = model.fit_photons(m, c, offsets)
                    new_t.append(time.process_time() - t0)
                old_params = np.asarray(old.parameters).reshape(-1, 4)
                old_tau = old_params[:, 0]
                new_tau = np.asarray(new.column_view("tau"))
                key = f"{seed}_{bg_rate:g}_{count}"
                for column in ("tau", "gamma", "rho", "log_likelihood", "reason"):
                    fitted[key + "_" + column] = np.array(new.column_view(column))
                fitted[key + "_fit23_tau"] = old_tau.copy()
                ok = ((old_tau > dt / 2) & (old_tau <= n * dt) & (old_params[:, 1] < 0.99) &
                      np.isfinite(new_tau) & (new.column_view("reason") == 0))
                if not ok.any():
                    raise RuntimeError("no mutually accepted fits")
                rel = np.abs(new_tau[ok] - old_tau[ok]) / old_tau[ok]
                records.append(dict(seed=seed, background_rate=bg_rate, actual_gamma=gamma, g=g, l1=l1, l2=l2, fixed_background=fixed_background, rho_mode=rho_mode,
                    photons=count, bursts=size, accepted=int(ok.sum()), true_tau=tau, true_rho=rho,
                    fit23_cpu_s=min(old_t), photon_cpu_s=min(new_t), table_build_cpu_s=build,
                    median_relative_tau_error=float(np.median(rel)), p95_relative_tau_error=float(np.quantile(rel, .95)),
                    frac_tau_error_over_10_percent=float(np.mean(rel > 0.10)),
                    photon_reason_counts={str(int(k)): int(v) for k, v in zip(*np.unique(new.column_view("reason"), return_counts=True))},
                    fit23_median_tau=float(np.median(old_tau[ok])), photon_median_tau=float(np.median(new_tau[ok]))))
                print(json.dumps(records[-1]), flush=True)
    output.write_text(json.dumps(records, indent=2) + "\n")
    np.savez_compressed(output.with_suffix(".npz"), **fitted)


if __name__ == "__main__":
    main()
