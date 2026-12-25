"""Compare exact global likelihoods at discrepant fit23 and PhotonMLE solutions."""
import json
import pickle
import sys
from pathlib import Path

import numpy as np
import tttrlib

from bench_photon_mle import _pmle_entry


def main():
    cap = pickle.loads(Path(sys.argv[1]).read_bytes())
    data = np.load(sys.argv[2])
    tttr = tttrlib.TTTR(cap["ptu"])
    micro, route = np.asarray(tttr.micro_times), np.asarray(tttr.routing_channels)
    result = {}
    for det in ("G|G", "R|R"):
        entry = cap["entries"][det]
        channels = list(cap["detectors"][det]["chs"])
        cfg = _pmle_entry(entry, channels, cap["timing"][det][1],
                          convolution_mode="fit23", rho_mode="perrin")
        pm = tttrlib.PhotonMLE(json.dumps(cfg))
        f, p = det + "/fit23/", det + "/perrin/"
        tf, tp = data[f + "tau"], data[p + "tau"]
        ok = ((data[f + "reason"] == 0) & (data[p + "reason"] == 0) & (tf > 0))
        bad = np.flatnonzero(ok & (np.abs(tp - tf) / np.maximum(tf, 1e-20) > .1))
        differences = []
        for i in bad:
            sl = slice(cap["first"][i], cap["last"][i] + 1)
            m, ch = micro[sl], route[sl]
            selected = np.isin(ch, channels)
            m = np.ascontiguousarray(m[selected], dtype=np.int32)
            ch = ch[selected]
            pol = np.ascontiguousarray([channels.index(int(c)) % 2 for c in ch], dtype=np.int8)
            xf = [data[f + k][i] for k in ("tau", "gamma", "r0", "rho")] + [0.0]
            xp = [data[p + k][i] for k in ("tau", "gamma", "r0", "rho")] + [0.0]
            differences.append(pm.log_likelihood(xp, m, pol, True) - pm.log_likelihood(xf, m, pol, True))
        x = np.asarray(differences)
        result[det] = dict(discrepant=int(len(x)), photon_higher=int(np.sum(x > 1e-8)),
                           fit23_higher=int(np.sum(x < -1e-8)), ties=int(np.sum(np.abs(x) <= 1e-8)),
                           median_log_likelihood_gain=float(np.median(x)) if len(x) else None,
                           p05=float(np.quantile(x, .05)) if len(x) else None,
                           p95=float(np.quantile(x, .95)) if len(x) else None)
    Path(sys.argv[3]).write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
