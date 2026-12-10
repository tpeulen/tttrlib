---
okf_version: "0.2"
---

# BurstML, GopichSzabo and Correlator: notes from the FRET-network prototype (2026-11/12)

Found while the imp.bff prototype `/Users/tpeulen/dev/imp.bff/prototypes/fret_network_landscape/` used tttrlib
0.27.0 (chisurf env on `ssh home`). Items marked **unverified** were raised by an agent reading the code. They have
not been reproduced and must not go into BUGS.md until someone checks them.

## 1. `Correlator` x_axis units depend on how it is built (verified, 2026-12-02)

- `Correlator(channels=..., tttr=t, n_bins=..., n_casc=...)` returns `x_axis` in **seconds**. The TTTR header's
  macrotime resolution is applied.
- `Correlator(n_bins=..., n_casc=...)` with `set_events(t1, w1, t2, w2)` returns `x_axis` in **macrotime ticks**.
  This form takes weights, so it is the one for filtered FCS.

The trap: an FCS fit that assumed ticks (or ms) for the `tttr=` form ran into its parameter bounds (T4L twin
generator, run 162). Convert explicitly; the prototype uses `x * 1e3` for ms.

## 2. `HMM` (H2MM) needs coarse time units (verified, 2026-12-02)

Pass photon times in coarse units, e.g. 1 µs. At 15.6 ns ticks the set of unique Δt explodes and `fit`/`sample`
become far too slow (a test timed out at 900 s).

With 1 µs units on T4L bursts:
- 3 states were not identifiable (label switching between two low-E states);
- 2 states with 4 chains × 500 draws reached split-R̂ ≤ 1.1 on E-ordered draws.

`HMM.sample(...).draws_np` has shape (chains, draws, parameters). The parameter layout is prior (n) | transitions
(n·n) | observations (n·streams).

## 3. BurstML (unverified suspicions, 2026-11-30)

- **The `f` value in the example.** `examples/single_molecule/plot_burstml_two_state.py` simulates populations
  (0.4, 0.6) and passes `f = 0.4 / 0.6 = 0.667` as the truth (`p_true`). The notebook prints "simulated 0.667".
  The header calls f "relative fractions f(i), reparameterised populations". The agent suspected the intended value
  is 0.4. Check against the MEX manual's definition of f before changing either.
- **The τ convention.** The header gives `tau(i)` in ms as the "diffusion time". The suspicion is that the code's τ
  is w0²/D, not the FCS convention w0²/(4D), a factor 4. Unverified; check `BurstML.cpp`'s diffusion operator
  against the manual.
- **No error bars.** `fit()` returned empty `errors` (no Hessian), also seen in imp.bff
  `okf/counterfactuals.md` §6.2. Callers need a numerical Hessian until `fit()` provides one.
- **Only a spherical Gaussian focus.** BurstML's operator is a spherical radial Laplacian with profile exp(−2q²),
  i.e. w0 = z0. That is a model limit, not a bug, but it matters: real foci (elongated, chromatic) bias every
  photon-by-photon FRET likelihood that does not model them. See imp.bff `okf/volume-models.md`.

## 4. GopichSzabo rate-matrix convention (unverified suspicion, 2026-11-30)

The rate-matrix convention in `modules/spectroscopy/kinetics/include/GopichSzabo.h` (row vs column generator,
sign of the diagonal) may not match the one in the FRET benchmark (`bench_fret.py`). Check which convention each
uses before comparing their rates.

## 5. Attribution (fixed 2026-11-30)

burstML is Gopich, Kim & Chung, J. Chem. Phys. 159(2), 2023. It is not Hoffmann et al.; Hoffmann et al. PCCP 2011
is RASP. The fix touched:
- tttrlib commit 5ce1fac94 on `dev`: `BurstML.h`, the BurstML example `.py`/`.ipynb`, the benchmark README,
  `bench_fret.py`, `driver.cpp`, `test_ab_burst_reference.py` and the `BurstML.cpp` registry reference;
- chisurf 4d50293e8;
- imp.bff e3a24e369.
