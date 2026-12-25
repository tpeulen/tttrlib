"""Global per-photon fitting versus fit23 on a captured burst measurement.

Usage: bench_real_global.py CAPTURE.pkl OUTPUT.json. Both methods use the
same native micro-times, background, corrections, gates and global objective.
The fit23 decay construction is outside the timer; PhotonMLE table setup is
inside it. This is a fit-stage comparison, not an end-to-end workflow time.
"""
import json
import pickle
import sys
from pathlib import Path

import numpy as np
import tttrlib

from bench_photon_mle import pair, summarise, _save


def main():
    capture, output = Path(sys.argv[1]), Path(sys.argv[2])
    cap = pickle.loads(capture.read_bytes())
    detectors = [d for d in cap["det_order"] if cap["entries"][d]["model"] == "fit23"]
    entries = {}
    for d in detectors:
        e = dict(cap["entries"][d])
        e["setup"] = list(e["setup"])
        e["setup"][7] = 0  # global polarized Poisson objective
        entries[d] = e
    tttr = tttrlib.TTTR(cap["ptu"])
    out = pair(tttr, cap["first"], cap["last"], entries, cap["detectors"],
               cap["timing"][detectors[0]][1], threads=8, modes=("perrin",),
               opts={"convolution_mode": "fit23"}, repeat=3)
    result = summarise(out, detectors)
    for d in detectors:
        a, b = out[d]["fit23"], out[d]["perrin"]
        mask = ((a["reason"] == 0) & (b["reason"] == 0) &
                np.isfinite(a["tau"]) & np.isfinite(b["tau"]) & (a["tau"] > 0))
        error = np.abs(a["tau"][mask] - b["tau"][mask]) / a["tau"][mask]
        result[d]["perrin"]["fraction_over_10_percent"] = float(np.mean(error > .1))
        result[d]["perrin"]["relative_tau_p95"] = float(np.quantile(error, .95))
    _save(out, output)
    output.write_text(json.dumps(result, indent=2, default=float))
    print(json.dumps(result, indent=2, default=float))


if __name__ == "__main__":
    main()
