"""Benchmark the registered lifetime models on a real marker-based FLIM stream.

Includes TTTR read, CLSM reconstruction, per-pixel histogram construction and
registered ``fit_image`` calls, but excludes instrument acquisition and GUI.
The test HT3 file has no matched IRF in this benchmark; an estimated prompt is
used for both models, so reported agreement is not a lifetime-accuracy claim.
The CLSM histogram API stores uint8 counts, and the output reports saturation.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import tttrlib


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--coarsen", type=int, default=256)
    parser.add_argument("--min-counts", type=int, default=30)
    args = parser.parse_args()
    t0 = time.perf_counter()
    tt = tttrlib.TTTR(str(args.input))
    t1 = time.perf_counter()
    img = tttrlib.CLSMImage(tttr_data=tt, marker_frame_start=[4], marker_line_start=1,
        marker_line_stop=2, marker_event_type=1, n_pixel_per_line=256,
        reading_routine="default", skip_before_first_frame_marker=True)
    img.fill(tttr_data=tt, channels=[0])
    t2 = time.perf_counter()
    cube = np.asarray(img.get_fluorescence_decay(tt, micro_time_coarsening=args.coarsen,
                                                   stack_frames=True))[0]
    t3 = time.perf_counter()
    n = cube.shape[-1]
    dt = tt.header.micro_time_resolution * 1e9 * args.coarsen
    irf = np.zeros(n, dtype=float)
    irf[int(np.argmax(cube.sum(axis=(0, 1))))] = 1.0
    bg = np.ones(n, dtype=float) / n
    p = tttrlib.DecayFitProblem(1, n, dt)
    p.irf, p.background = tttrlib.VectorDouble(irf.tolist()), tttrlib.VectorDouble(bg.tolist())
    initial = [3., .1, .38, 1.]
    constraints = tttrlib.DecayFitConstraints(tttrlib.VectorInt32([0, 0, -1, -1]))
    outputs, timings = {}, {}
    for name in ("fit23", "photonmle"):
        start = time.perf_counter()
        setup = tttrlib.setup_vector(name, dt=dt, period=n * dt, g_factor=1., l1=0., l2=0.,
                                     soft_bifl_scatter_flag=False, objective="poisson_mle")
        fit = tttrlib.DecayFit2(name, list(setup), irf.tolist())
        output = tttrlib.fit_image(fit, p, cube, initial, constraints, min_counts=args.min_counts)
        timings[name] = time.perf_counter() - start
        outputs[name] = output
    a, b = (outputs[name]["parameters"][..., 0] for name in ("fit23", "photonmle"))
    valid = outputs["fit23"]["valid"] & outputs["photonmle"]["valid"] & np.isfinite(a) & np.isfinite(b) & (a > dt / 2) & (b > dt / 2) & (a <= n * dt) & (b <= n * dt)
    relative = np.abs(a[valid] - b[valid]) / a[valid]
    record = dict(input=str(args.input), photons=len(tt), cube_shape=list(cube.shape),
        reconstructed_counts=int(cube.sum()), saturated_bins=int(np.count_nonzero(cube == 255)),
        dt_ns=dt, estimated_irf_bin=int(np.argmax(irf)), min_counts=args.min_counts,
        fitted_pixels=int(valid.sum()), read_s=t1-t0, reconstruct_s=t2-t1, histogram_s=t3-t2,
        fit_seconds=timings, fit_speedup=timings["fit23"] / timings["photonmle"],
        pipeline_speedup=(t3-t0+timings["fit23"])/(t3-t0+timings["photonmle"]),
        median_relative_tau_difference=float(np.median(relative)),
        p95_relative_tau_difference=float(np.quantile(relative,.95)),
        fraction_relative_difference_over_10_percent=float(np.mean(relative > .1)))
    print(json.dumps(record, indent=2), flush=True)
    args.output.write_text(json.dumps({"measurement": __doc__, "result": record}, indent=2) + "\n")


if __name__ == "__main__":
    main()
