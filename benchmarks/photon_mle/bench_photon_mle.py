# SPDX-License-Identifier: BSD-3-Clause
"""PhotonMLE against DecayFit23 (``BurstPipeline.fit``) on the same bursts, in one process.

Both run natively on one ``BurstPipeline.decays`` result: fit23 on its CSR decays through
``fit`` (the fused pipeline's fit, ChiSurf's Burst MLE), PhotonMLE on the TTTR's photons
through ``photon_mle`` -- one Python -> C++ call each per measurement.

Sub-commands (heavy: run on ``ssh home`` only):

* ``dna CAPTURE OUT`` -- the captured Burst MLE inputs of DNA13bp_3 (``capture.py``):
  every burst, the fit23 detectors, rho in ``perrin`` (fit23's rule) and ``fit`` mode.
* ``poisson CAPTURE OUT`` -- the same bursts, with fit23's Poisson objective selected.
* ``compat CAPTURE OUT`` -- compare the fit23 compatibility backend with fit23.
* ``ref CAPTURE PTU DET OUT`` -- a reference measurement: the whole file as one decay, and
  70-photon pseudo-bursts against it.
* ``sim CAPTURE OUT`` -- bursts drawn from the model with DNA13bp_3's G|G IRF, known tau,
  rho, gamma; 20-600 photons, 0-30 % background.
* ``hires OUT`` -- a 2 ps TAC with a 0.15 ns IRF: the coarsening and three table sizes.
* ``figure OUTDIR PNG`` -- the figure from the JSON/NPZ outputs.
"""
from __future__ import annotations

import json
import os
import pickle
import resource
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "test" / "python" / "photonmle"))


def _rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def _pipe(detectors: dict, dets, binning, n):
    import tttrlib

    cfg = {"detectors": [{"name": d, "chs": [int(c) for c in detectors[d]["chs"]], "gates": []} for d in dets],
           "windows": [], "search": {"algorithm": "sliding_window"},
           "decays": {"binning": int(binning), "n_bins": int(n)}, "features": False, "confidence": False}
    return tttrlib.BurstPipeline(json.dumps(cfg))


def _pmle_entry(entry, chs, period, **opts):
    e = dict(entry)
    e.update({"channels": [int(c) for c in chs], "period": float(period), "binning": 1})
    e.update(opts)
    return e


def pair(tttr, first, last, entries: dict, detectors: dict, period: float, *, threads=8,
         modes=("perrin", "fit"), opts=None, repeat=1):
    """fit23 and PhotonMLE on the same bursts: per detector, columns + wall times."""
    import tttrlib

    dets = list(entries)
    n = int(entries[dets[0]]["n"])
    pipe = _pipe(detectors, dets, 1, n)
    first = np.ascontiguousarray(first, np.int64)
    last = np.ascontiguousarray(last, np.int64)
    res = pipe.decays(tttr, first, last, 1, n)
    out = {"n_bursts": int(first.size), "threads": threads}
    names = list(tttrlib.result_names("fit23"))
    rss0 = _rss_mb()
    best = 1e9
    for _ in range(repeat):
        t = time.perf_counter()
        pipe.fit(res, json.dumps({"fits": [entries[d] for d in dets], "n_threads": threads}))
        best = min(best, time.perf_counter() - t)
    out["fit23_s"] = best
    for d in dets:
        p = f"fit|{d}|"
        out[d] = {"fit23": {"tau": np.array(res.column_view(p + "x|0")), "gamma": np.array(res.column_view(p + "x|1")),
                            "r0": np.array(res.column_view(p + "x|2")), "rho": np.array(res.column_view(p + "x|3")),
                            "reason": np.array(res.column_view(p + "reason")),
                            "ng": np.array(res.column_view(p + "ng_p")) + np.array(res.column_view(p + "ng_s")),
                            "two_istar": np.array(res.column_view(p + "objective")),
                            "r_scatter": np.array(res.column_view(p + "r|" + str(names.index("r_scatter"))))
                            if "r_scatter" in names else None}}
    for mode in modes:
        cfg = {"fits": [_pmle_entry(entries[d], detectors[d]["chs"], period, rho_mode=mode, **(opts or {}))
                        for d in dets], "n_threads": threads, "fit23_compatible": False}
        best = 1e9
        for _ in range(repeat):
            t = time.perf_counter()
            pipe.photon_mle(res, tttr, json.dumps(cfg))
            best = min(best, time.perf_counter() - t)
        out[f"pmle_{mode}_s"] = best
        st = res.stats()
        if isinstance(st, str):
            st = json.loads(st)
        out[f"pmle_{mode}_stats"] = st.get("photon_mle")
        for d in dets:
            p = f"pmle|{d}|"
            out[d][mode] = {k: np.array(res.column_view(p + k)) for k in
                            ("tau", "rho", "gamma", "r0", "r", "r_scatter", "log_likelihood",
                             "log_likelihood_table", "two_istar", "iterations", "reason", "n_photons",
                             "tau_start")}
    out["rss_mb"] = _rss_mb() - rss0
    return out


def summarise(out: dict, dets, mode="perrin") -> dict:
    s = {"n_bursts": out["n_bursts"], "fit23_s": out["fit23_s"]}
    for m in ("perrin", "fit"):
        if f"pmle_{m}_s" in out:
            s[f"pmle_{m}_s"] = out[f"pmle_{m}_s"]
    for d in dets:
        f = out[d]["fit23"]
        dd = {}
        for m in ("perrin", "fit"):
            if m not in out[d]:
                continue
            q = out[d][m]
            ok = (f["reason"] == 0) & (q["reason"] == 0)
            ph = q["n_photons"][q["reason"] != 1].sum()
            st = (out.get(f"pmle_{m}_stats") or {}).get(d, {})
            dtau = np.abs(q["tau"] - f["tau"])[ok]
            dd[m] = {
                "fitted": int((q["reason"] != 1).sum()), "ok_both": int(ok.sum()),
                "rejected_pmle": int(((q["reason"] != 0) & (q["reason"] != 1)).sum()),
                "rejected_fit23": int(((f["reason"] != 0) & (f["reason"] != 1)).sum()),
                "photons": int(ph),
                "seconds_detector": st.get("seconds"), "table_bytes": st.get("table_bytes"),
                "table_step": st.get("table_step"), "table_seconds": st.get("table_seconds"),
                "iterations_median": float(np.median(q["iterations"][q["reason"] != 1])) if ph else None,
                "dtau_median": float(np.median(dtau)) if dtau.size else None,
                "dtau_p99": float(np.percentile(dtau, 99)) if dtau.size else None,
                "dtau_rel_median": float(np.median(dtau / f["tau"][ok])) if dtau.size else None,
                "drho_median": float(np.median(np.abs(q["rho"] - f["rho"])[ok])) if dtau.size else None,
                "dgamma_median": float(np.median(np.abs(q["gamma"] - f["gamma"])[ok])) if dtau.size else None,
                "tau_median": float(np.median(q["tau"][ok])) if dtau.size else None,
                "tau_median_fit23": float(np.median(f["tau"][ok])) if dtau.size else None,
                "ll_table_vs_exact_rel_median": float(np.median(np.abs(
                    (q["log_likelihood_table"] - q["log_likelihood"]) / q["log_likelihood"])[q["reason"] == 0]))
                if (q["reason"] == 0).any() else None,
            }
        s[d] = dd
    return s


def _save(out, path: Path):
    flat = {}
    for d, v in out.items():
        if isinstance(v, dict) and "fit23" in v:
            for m, cols in v.items():
                for k, a in cols.items():
                    if a is not None:
                        flat[f"{d}/{m}/{k}"] = a
    np.savez_compressed(path.with_suffix(".npz"), **flat)


def cmd_dna(capture: Path, out: Path):
    import tttrlib

    cap = pickle.loads(capture.read_bytes())
    tttr = tttrlib.TTTR(cap["ptu"])
    dets = [d for d in cap["det_order"] if cap["entries"][d]["model"] == "fit23"]
    entries = {d: cap["entries"][d] for d in dets}
    period = cap["timing"][dets[0]][1]
    res = {}
    for thr in (8, 1):
        o = pair(tttr, cap["first"], cap["last"], entries, cap["detectors"], period, threads=thr,
                 repeat=3 if thr == 8 else 1)
        res[f"threads_{thr}"] = summarise(o, dets)
        if thr == 8:
            _save(o, out)
    # table sizes (rate grid density; RVZMT150 is never coarsened)
    sizes = {}
    for du in (0.4, 0.2, 0.1, 0.05):
        o = pair(tttr, cap["first"], cap["last"], entries, cap["detectors"], period, threads=8,
                 modes=("perrin",), opts={"du": du, "exact_final": False}, repeat=2)
        ref = np.load(out.with_suffix(".npz"))
        s = summarise(o, dets)
        for d in dets:
            q = o[d]["perrin"]
            t_ex = ref[f"{d}/perrin/tau"]
            ok = (q["reason"] == 0) & np.isfinite(t_ex)
            s[d]["perrin"]["dtau_vs_exact_max"] = float(np.max(np.abs(q["tau"] - t_ex)[ok]))
            s[d]["perrin"]["dtau_vs_exact_median"] = float(np.median(np.abs(q["tau"] - t_ex)[ok]))
        sizes[str(du)] = s
    res["table_sizes_no_exact_step"] = sizes
    res["crossings"] = {"fit23": "1 BurstPipeline.fit call per measurement",
                        "photon_mle": "1 BurstPipeline.photon_mle call per measurement (all detectors), "
                                      "photons read in place from the TTTR"}
    res["fused_fit_session_s_captured"] = cap.get("fit23_seconds")
    out.write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res["threads_8"], indent=1, default=float))


def cmd_compat(capture: Path, out: Path):
    import tttrlib

    cap = pickle.loads(capture.read_bytes())
    dets = [d for d in cap["det_order"] if cap["entries"][d]["model"] == "fit23"]
    entries = [cap["entries"][d] for d in dets]
    n = int(entries[0]["n"])
    tttr = tttrlib.TTTR(cap["ptu"])
    pipe = _pipe(cap["detectors"], dets, 1, n)
    result = pipe.decays(tttr, np.ascontiguousarray(cap["first"], np.int64),
                         np.ascontiguousarray(cap["last"], np.int64), 1, n)
    config = {"fits": entries, "n_threads": 8}
    pairs = [("tau", "x|0"), ("gamma", "x|1"), ("r0", "x|2"), ("rho", "x|3"),
             ("two_istar", "objective"), ("reason", "reason"), ("n_vv", "ng_p"),
             ("n_vh", "ng_s"), ("r_scatter", "r|3"), ("r_experimental", "r|4")]
    t = time.perf_counter()
    pipe.fit(result, json.dumps(config))
    fit_seconds = time.perf_counter() - t
    expected = {(d, pm): np.array(result.column_view(f"fit|{d}|{fit}"))
                for d in dets for pm, fit in pairs}
    t = time.perf_counter()
    pipe.photon_mle(result, tttr, json.dumps(dict(config, fit23_compatible=True)))
    compat_seconds = time.perf_counter() - t
    comparisons = {}
    for d in dets:
        comparisons[d] = {}
        for pm, _ in pairs:
            a, b = expected[d, pm], np.asarray(result.column_view(f"pmle|{d}|{pm}"))
            same = np.isclose(a, b, rtol=1e-7, atol=1e-8, equal_nan=True)
            comparisons[d][pm] = int(np.count_nonzero(~same))
    summary = {"n_bursts": int(len(cap["first"])), "fit23_s": fit_seconds,
               "compat_s": compat_seconds, "mismatches": comparisons,
               "backend": result.stats().get("photon_mle_backend")}
    out.write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary, indent=1))
    if any(count for fields in comparisons.values() for count in fields.values()):
        raise SystemExit("fit23 compatibility mismatch")


def cmd_poisson(capture: Path, out: Path):
    import tttrlib

    cap = pickle.loads(capture.read_bytes())
    dets = [d for d in cap["det_order"] if cap["entries"][d]["model"] == "fit23"]
    entries = {}
    for d in dets:
        entry = dict(cap["entries"][d])
        entry["setup"] = list(entry["setup"])
        entry["setup"][7] = 0
        entries[d] = entry
    tttr = tttrlib.TTTR(cap["ptu"])
    o = pair(tttr, cap["first"], cap["last"], entries, cap["detectors"],
             cap["timing"][dets[0]][1], threads=8, repeat=3)
    res = summarise(o, dets)
    _save(o, out)
    out.write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float))


def cmd_ref(capture: Path, ptu: str, det: str, out: Path, chunk: int = 70, max_bursts: int = 20000):
    import tttrlib

    cap = pickle.loads(capture.read_bytes())
    tttr = tttrlib.TTTR(ptu)
    entry = cap["entries"][det]
    chs = cap["detectors"][det]["chs"]
    period = cap["timing"][det][1]
    rout = np.asarray(tttr.routing_channels)
    micro = np.asarray(tttr.micro_times)
    lo, hi = int(entry["fit_start"]), int(entry["fit_stop"])
    idx = np.flatnonzero(np.isin(rout, chs) & (micro >= lo) & (micro < hi))
    res = {"photons_in_window": int(idx.size)}
    # the whole file as one decay
    whole = pair(tttr, [0], [len(tttr) - 1], {det: dict(entry, min_photons=0)}, cap["detectors"], period,
                 threads=8, modes=("perrin", "fit"))
    res["whole"] = {m: {k: float(whole[det][m][k][0]) for k in ("tau", "rho", "gamma", "r", "log_likelihood", "two_istar")}
                    for m in ("perrin", "fit")}
    res["whole"]["fit23"] = {k: float(whole[det]["fit23"][k][0]) for k in ("tau", "rho", "gamma", "two_istar")}
    res["whole"]["seconds"] = {"fit23": whole["fit23_s"], "perrin": whole["pmle_perrin_s"], "fit": whole["pmle_fit_s"]}
    # pseudo-bursts of `chunk` window photons
    nb = min(max_bursts, idx.size // chunk)
    first = idx[np.arange(nb) * chunk]
    last = idx[np.arange(nb) * chunk + chunk - 1]
    o = pair(tttr, first, last, {det: entry}, cap["detectors"], period, threads=8, repeat=2)
    s = summarise(o, [det])
    for m in ("fit23", "perrin", "fit"):
        q = o[det][m]
        ok = q["reason"] == 0
        truth = res["whole"]["fit23" if m == "fit23" else m]
        s[det].setdefault("vs_whole", {})[m] = {
            k: {"bias": float(np.median(q[k][ok]) - truth[k]), "spread": float(np.std(q[k][ok])),
                "iqr_sigma": float(np.subtract(*np.percentile(q[k][ok], [75, 25])) / 1.349)}
            for k in ("tau", "rho", "gamma") if k in q and k in truth}
    res["pseudo"] = s
    _save(o, out)
    out.write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float))


def _sim_tttr(cap, det, cells, seed=1):
    """A TTTR of simulated bursts on `det`'s channels, model photons; burst ranges."""
    import photon_mle_reference as ref
    import tttrlib

    e = cap["entries"][det]
    nf = int(e["fit_stop"])
    irf = np.asarray(e["irf"], float)
    bg = np.asarray(e["background"], float)
    dt, period = cap["timing"][det]
    g, l1, l2 = e["setup"][2], e["setup"][3], e["setup"][4]
    chs = cap["detectors"][det]["chs"]
    window = (int(e["fit_start"]), nf)
    rng = np.random.default_rng(seed)
    macro, micro, rout, first, last, truth = [], [], [], [], [], []
    t = 0
    pos = 0
    for (n, gamma, tau, rho, reps) in cells:
        for _ in range(reps):
            m, p = ref.simulate_burst(rng, n, tau=tau, rho=rho, r0=0.38, gamma=gamma, irf=irf, background=bg,
                                      dt=dt, period=period, window=window, g=g, l1=l1, l2=l2)
            macro.append(t + np.arange(n) * 10); micro.append(m); rout.append(np.asarray(chs)[p])
            first.append(pos); last.append(pos + n - 1); pos += n; t += n * 10 + 100000
            truth.append((n, gamma, tau, rho))
    tt = tttrlib.TTTR()
    rr = np.concatenate(rout).astype(np.int8)
    tt.append_events(np.concatenate(macro).astype(np.uint64), np.concatenate(micro).astype(np.uint16), rr,
                     np.zeros_like(rr), False, 0)
    tt.header.set_macro_time_resolution(cap["macro_res"])
    tt.header.set_micro_time_resolution(dt * 1e-9)
    return tt, np.array(first), np.array(last), np.array(truth), period


def cmd_sim(capture: Path, out: Path):
    cap = pickle.loads(capture.read_bytes())
    det = "G|G"
    cells = [(n, gm, 4.0, 1.5, 300) for n in (20, 40, 70, 150, 300, 600) for gm in (0.0, 0.1, 0.3)]
    tt, first, last, truth, period = _sim_tttr(cap, det, cells)
    entry = dict(cap["entries"][det], min_photons=5)
    o = pair(tt, first, last, {det: entry}, cap["detectors"], period, threads=8, repeat=2)
    res = {"timing": {k: o[k] for k in ("fit23_s", "pmle_perrin_s", "pmle_fit_s")}, "cells": []}
    r_true = 0.38 / (1 + 4.0 / 1.5)
    for (n, gm, tau, rho, _) in cells:
        sel = (truth[:, 0] == n) & (truth[:, 1] == gm)
        row = {"n": n, "gamma": gm}
        for m in ("fit23", "perrin", "fit"):
            q = o[det][m]
            ok = sel & (q["reason"] == 0)
            r = q["r"] if m != "fit23" else 0.38 / (1 + q["tau"] / q["rho"])
            row[m] = {"ok": int(ok.sum())}
            for k, v, tr in (("tau", q["tau"], tau), ("rho", q["rho"], rho), ("gamma", q["gamma"], gm), ("r", r, r_true)):
                vv = v[ok]
                row[m][k] = {"bias": float(np.median(vv) - tr), "spread": float(np.subtract(*np.percentile(vv, [75, 25])) / 1.349)}
            if m != "fit23":
                f = o[det]["fit23"]
                both = ok & (f["reason"] == 0)
                row[m]["dtau_fit23_median"] = float(np.median(np.abs(q["tau"] - f["tau"])[both]))
        res["cells"].append(row)
    _save(o, out)
    np.save(out.with_name(out.stem + "_truth.npy"), truth)
    out.write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res["timing"], indent=1))


def cmd_hires(out: Path):
    import photon_mle_reference as ref
    import tttrlib

    dt, period, nf = 0.002, 12.5, 6250
    irf = ref.gaussian_irf(nf, dt, 1.5, 0.15, g_vh=1.0) * 10
    bg = np.ones(2 * nf)
    window = (300, 6000)
    rng = np.random.default_rng(3)
    micro, pol, off, truth = [], [], [0], []
    for n in (40, 70, 150, 300):
        for _ in range(250):
            m, p = ref.simulate_burst(rng, n, tau=3.0, rho=1.0, r0=0.38, gamma=0.1, irf=irf, background=bg,
                                      dt=dt, period=period, window=window)
            micro.append(m); pol.append(p); off.append(off[-1] + n); truth.append(n)
    micro = np.concatenate(micro).astype(np.int32); pol = np.concatenate(pol).astype(np.int8)
    off = np.array(off, np.int64)
    base = json.loads(ref.config(irf, background=bg, window=window, dt=dt, period=period,
                                 x0=[4.0, 0.05, 0.38, 1.0], n_threads=8))
    variants = {"large (m=1, du=0.1)": {"coarsen": 1, "du": 0.1},
                "medium (FWHM/8, du=0.2)": {"coarsen_n": 8, "du": 0.2},
                "small (FWHM/2, du=0.4)": {"coarsen_n": 2, "du": 0.4},
                "FWHM/4, du=0.2": {"coarsen_n": 4, "du": 0.2},
                "FWHM/16, du=0.2": {"coarsen_n": 16, "du": 0.2}}
    res = {"photons": int(micro.size), "bursts": int(off.size - 1), "variants": {}}
    exact = None
    for name, v in variants.items():
        for final in (True, False):
            cfg = dict(base, **v, exact_final=final)
            t0 = time.perf_counter()
            pm = tttrlib.PhotonMLE(json.dumps(cfg))
            build = time.perf_counter() - t0
            best = 1e9
            for _ in range(2):
                t = time.perf_counter()
                r = pm.fit_photons(micro, pol, off).columns()
                best = min(best, time.perf_counter() - t)
            if exact is None and final:
                exact = {k: np.array(r[k]) for k in ("tau", "rho", "gamma")}
            ok = (r["reason"] == 0) & np.isfinite(exact["tau"])
            res["variants"][f"{name} exact_final={final}"] = {
                "table_step": pm.table_step(), "table_nodes": pm.table_nodes(), "table_bytes": pm.table_bytes(),
                "table_build_s": build, "fit_s": best, "wall_ns_per_photon": 1e9 * best / micro.size,
                "dtau_vs_exact_max": float(np.max(np.abs(r["tau"] - exact["tau"])[ok])),
                "dtau_vs_exact_median": float(np.median(np.abs(r["tau"] - exact["tau"])[ok])),
                "drho_vs_exact_median": float(np.median(np.abs(r["rho"] - exact["rho"])[ok])),
                "tau_median": float(np.median(r["tau"][ok])), "tau_spread": float(np.std(r["tau"][ok])),
                "iterations_median": float(np.median(r["iterations"])), "irf_fwhm": pm.irf_fwhm()}
    # scorer cost: table vs the exact closed form (direct evaluation on the native bins)
    pm = tttrlib.PhotonMLE(json.dumps(dict(base, coarsen_n=8, du=0.2)))
    s = slice(0, 300 * 40)
    for ex in (False, True):
        t = time.perf_counter()
        for _ in range(5):
            pm.log_likelihood([3.0, 0.1, 0.38, 1.0, 0.0], micro[s], pol[s], ex)
        res[f"scorer_ns_per_photon_{'exact' if ex else 'table'}"] = 1e9 * (time.perf_counter() - t) / 5 / (s.stop - s.start)
    out.write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float))


def cmd_figure(d: Path, png: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    dna = np.load(d / "dna.npz")
    dna_j = json.loads((d / "dna.json").read_text())
    sim = json.loads((d / "sim.json").read_text())
    hires = json.loads((d / "hires.json").read_text())
    fig, ax = plt.subplots(2, 3, figsize=(15, 9))
    a = ax[0, 0]
    for det, c in (("G|G", "tab:green"), ("R|R", "tab:red")):
        f, q = dna[f"{det}/fit23/tau"], dna[f"{det}/perrin/tau"]
        ok = (dna[f"{det}/fit23/reason"] == 0) & (dna[f"{det}/perrin/reason"] == 0)
        a.plot(f[ok], q[ok], ".", ms=1, alpha=0.3, color=c, label=f"{det} ({ok.sum()} bursts)")
    a.plot([0, 12], [0, 12], "k-", lw=0.8)
    a.set(xlim=(0, 12), ylim=(0, 12), xlabel="fit23 tau (ns)", ylabel="PhotonMLE tau (ns), rho perrin",
          title="DNA13bp_3: per burst")
    a.legend(markerscale=10)
    a = ax[0, 1]
    t8 = dna_j["threads_8"]
    labels = ["fit23", "PhotonMLE\nrho perrin", "PhotonMLE\nrho fit"]
    vals = [t8["fit23_s"], t8["pmle_perrin_s"], t8["pmle_fit_s"]]
    a.bar(labels, vals, color=["0.6", "tab:blue", "tab:purple"])
    for i, v in enumerate(vals):
        a.text(i, v, f"{v:.2f} s", ha="center", va="bottom")
    a.set(ylabel="wall s (8 threads, G|G + R|R)", title=f"DNA13bp_3: {t8['n_bursts']} bursts x 2 detectors")
    a = ax[0, 2]
    for name, v in hires["variants"].items():
        if "exact_final=False" in name:
            a.loglog(v["table_bytes"], max(v["dtau_vs_exact_median"], 1e-12), "o")
            a.annotate(f"{name.split(' exact')[0]}\n{v['wall_ns_per_photon']:.0f} wall ns/ph", (v["table_bytes"], max(v["dtau_vs_exact_median"], 1e-12)), fontsize=7)
    a.set(xlabel="table bytes", ylabel="median |dtau| vs exact optimum (ns)", title="2 ps TAC: table size vs error (no exact step)")
    for col, k, unit in ((0, "tau", "ns"), (1, "rho", "ns"), (2, "r", "")):
        a = ax[1, col]
        for gm, ls in ((0.0, "-"), (0.3, "--")):
            rows = [r for r in sim["cells"] if r["gamma"] == gm]
            n = [r["n"] for r in rows]
            for m, c in (("fit23", "0.4"), ("perrin", "tab:blue"), ("fit", "tab:purple")):
                a.plot(n, [r[m][k]["spread"] for r in rows], ls, color=c, marker="o", ms=3,
                       label=f"{m} spread, gamma {gm}")
                a.plot(n, [r[m][k]["bias"] for r in rows], ls, color=c, marker="x", ms=4, alpha=0.6)
        a.set(xscale="log", xlabel="photons per burst", ylabel=f"{k} spread (o) / bias (x) {unit}",
              title=f"simulated: tau 4, rho 1.5, {k}")
        a.axhline(0, color="k", lw=0.5)
        if col == 0:
            a.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(png, dpi=110)
    print(png)


def main(argv=None):
    a = sys.argv[1:] if argv is None else argv
    cmd = a[0]
    if cmd == "dna":
        cmd_dna(Path(a[1]), Path(a[2]))
    elif cmd == "poisson":
        cmd_poisson(Path(a[1]), Path(a[2]))
    elif cmd == "compat":
        cmd_compat(Path(a[1]), Path(a[2]))
    elif cmd == "ref":
        cmd_ref(Path(a[1]), a[2], a[3], Path(a[4]))
    elif cmd == "sim":
        cmd_sim(Path(a[1]), Path(a[2]))
    elif cmd == "hires":
        cmd_hires(Path(a[1]))
    elif cmd == "figure":
        cmd_figure(Path(a[1]), Path(a[2]))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
