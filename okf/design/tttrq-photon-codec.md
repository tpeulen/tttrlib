---
okf_version: "0.2"
---

# tttrq: a transparent photon codec for `.pto` (stub; prototype only, 2026-11/12)

**Status:** a Python prototype outside this repository. Nothing is in tttrlib or ptolib yet. This page records what
exists, what was measured and what a port would need. The full evidence is in
`/Users/tpeulen/dev/imp.bff/okf/photon-information-and-coding.md` (imp.bff bundle).

## What exists

- **Prototype:** `/Users/tpeulen/dev/imp.bff/prototypes/fret_network_landscape/2026_11_30_145_pto_codec.py`
  (local prototype repository, gitignored in imp.bff).
  - tttrq-0.1 (commit 7380294 there) used zstd.
  - tttrq-0.2 uses an adaptive context arithmetic coder (62-bit, counts incremented by 24, halved at 2^16).
  - Contexts: gap | previous gap class; channel | previous channel and class; gate | channel and class; event type.
- **Container:** ptolib `.pto`, `PtoKind "photons"`, encodings `dstore+zstd+tttrq` (0.1) and `raw+tttrq` (0.2). The
  codec parameters go into self-describing `_tttrq.*` tags. Decoding is reproducible (shared dither seed).
- **Reading:** ptolib refuses to decode `raw+tttrq` because no codec is registered. Read the raw bytes with
  `bytes(PtoReader.data(obj))`.
- **Run on home:** with `PYTHONPATH=/home/tpeulen/tmp/ptolib_py` (a fork's ptolib copy, to be removed) in the chisurf
  env, which has tttrlib.

## Measured (2026-11-30, 60 s tttrlib SimEngine streams, raw 32 bits/photon)

| Preset | bits/photon | vs 32-bit | vs xz |
|---|---|---|---|
| q100 (exact) | 29.5 | 1.08× | |
| q90 | 20.0 | 1.60× | 1.49× |
| q75 | 16.8 | 1.90× | 1.77× |

- The arithmetic coder is 1.7 bits/photon better than zstd (0.1).
- **Downstream checks at q90/q75 (run 146):**
  - Fano factors (10 µs–10 ms) Δ ≤ 0.04σ;
  - background-gap KS p = 1;
  - dead-time edge Δ 1e-4;
  - bursts and burstML bursts identical;
  - decays χ²/dof < 1, lifetimes ≤ 0.05σ.
- **G(τ):** the worst lag was 1.9–3.7σ. Version 0.2 still uses own-gap precision. The fix is lookahead precision
  (below).
- **Lossless is shot-noise bound.** A model-free coder is within 1.5 % of the true-model floor, so no lossless codec
  can go much beyond ~1.2–1.5×.

## What a tttrq-0.3 needs (from later runs)

- **Macrotime:** a lookahead dithered log-gap code with ε ≤ 0.05.
  - Photon j is quantised at the precision of min(g_j, g_{j+1}). The side symbol is r_j = floor(log2(g_j / g_{j+1})).
  - The log-gap is floored at one tick via log(g + 1/ε).
  - Effect: G(τ) is then within ~1σ, and PIT finds nothing.
  - Sizes: 9.8 bits/photon at ε 0.05; log-gap ε 0.1 keeps ≥ 99.3 % of the Fisher information in every tested
    scenario.
- **Microtime:** edge + log gates, 48 per colour. They keep ≥ 97 % of the lifetime information at 5.8 bits/photon.
  The decoder redraws within the gate from a model with per-state lifetimes. Do not use the pooled decay: PIT detects
  it.
- **Entropy coding:** an adaptive arithmetic coder with the previous-gap and dither-bucket context. It is 0.3–2.2 %
  above the model floor, and xz on its output gains nothing.
- **Tags:** register the `_tttrq.*` tags in MMFDB. A self-describing header and a calibration-lossless policy
  (calibration files stay exact).
- **Code:** C++ in tttrlib (encoder and decoder) and a ptolib codec registration.

## Acceptance test for any lossy photon codec

Use the probability integral transform (PIT; the time-rescaling theorem). Under the best available model, the
predictive CDF values of gap, channel and microtime must be iid U(0, 1). Check KS per component and the lag-1
correlation of the gap PIT, against fresh re-simulations.
- G(τ) and the mean log-likelihood are blind to symmetric jitter: ε 0.3 passed both and failed PIT lag-1.
- On real data the yardstick is experiment vs experiment: decoded-vs-raw must be no worse than the second half of the
  measurement vs the first half.
