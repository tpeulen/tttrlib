---
okf_version: "0.2"
---

# Detector artifacts and instrument response for photon-by-photon fits (measured on T4L HT3 data, Dec 2026)

## Summary

- **Status:** prototype findings; nothing is in tttrlib C++ yet.
- **Where measured:** on the T4L deposit, with the imp.bff prototype
  `/Users/tpeulen/dev/imp.bff/prototypes/fret_network_landscape/`:
  - scripts `2026_12_08_183_references.py` (response) and `2026_12_08_187_detector_artifacts.py` (artifacts)
  - their use in the model `2026_12_08_184_real_photophysics.py`
- **Context and the fits they feed:** `/Users/tpeulen/dev/imp.bff/okf/smfret-photons-to-physics.md`.
- **Why it belongs in tttrlib:** these are photon-level corrections that every downstream analysis needs.

## Detector artifacts (187)

**Method: each detector against its twin detector.**
- Twin pairs: 0-4, 1-5, 2-6, 3-7 (same colour and polarisation).
- Compare at the same lag after a photon. Then the molecules are the same, so only the detector differs.

| Artifact | Measured | Use in a fit |
|---|---|---|
| Afterpulses | 0.1–0.7% of the photons within 10 µs, flat in TAC (share 0.8–1.2) | A known intensity a_i(lag) added for every earlier photon of the same detector. It depends only on recorded photons, so it enters the likelihood exactly (a Hawkes term). +2684 nats on real 5-44. |
| Timing shift | Red detectors 2, 3, 7: about 250 ps **early** 1–5 µs after their own photon, about 100 ps at 15 µs, gone by 0.3 ms. Detector 6 differs (later below 0.5 µs, −50 ps at 5 µs). Green detectors: < 20 ps from 1 µs on. | Take the shift out of each photon's TAC from the detector's own history (prototype `HIST=1`, kernel up to −300 ps). Mean red correction in a sample about −6 ps; 1.6% of photons beyond 100 ps. |
| Dead time | 80 ns per detector | Not modelled yet. |

- **The same kernels** appear in the Rh101, DNA and protein files, so they belong to the detectors, not the samples.

## Instrument response and background

1. **Water IRF dark-count baseline.**
   - Subtract each detector's level before the pulse (first 1.1 ns), without clipping.
   - In the red detectors, 2/3 of the water-IRF counts were this baseline.
   - Effect on real 5-44: +20,000 nats. Without it, the fit gave σ 0.1 Å, τD 2.7 ns and τA 0.53 ns.
2. **One response per detector, aligned photon by photon.**
   - Fit a spline response per detector to the water and dye reference files, with Poisson data (deviance/bin
     0.94–1.10).
   - Red detectors peak 2.01–2.30 ns; summing unaligned detectors is wrong.
3. **Keep the response tied to the water data.**
   - A free ns tail in the red response creates false short distances (ucfret lesson).
   - In a sample fit, let the response move only within its reference posterior.
4. **Do not use a raw buffer histogram as background.**
   - A 60 s buffer histogram put its noise into every model decay (chi²/bin 4.5–6).
   - Use per detector: scatter (the water response) + weak fluorescence + constant. Take the shapes from the buffer
     counts and fit the amounts per colour in the sample.
   - In 5-44 the constant background of detector 2 was 40% higher in the sample than in the buffer.
5. **Reference dyes are not always single-exponential.**
   - The T4L "Rh101" file has more green than red counts. One exponential gave an impossible rotation and −240 ps
     shifts.
   - With two exponentials and bounded rotation: Rh110 4.06/1.46 ns, ρ 0.11 ns; "Rh101" 3.47/0.91 ns, ρ 0.23 ns.
6. **Polarisation labels are possibly swapped in the 5-44 deposit (unconfirmed).**
   - Channels 1, 3, 5, 7 see about 2× the water scatter.
   - The rotation of both dyes has the sign of "1, 3, 5, 7 parallel" (2.5 sd each).
7. **PIE IRFs:**
   - Find pulses with a smoothed (64-bin), baseline-subtracted prominence > 0.35. At 0.02, reflections and
     afterpulsing gave 4 "pulses".
   - Keep each pulse's IRF uncut over the whole period. More than 50% of the T4L water IRF mass is flat baseline;
     cutting at PIE window edges gave τD0 5.1 instead of 4.0 ns.
   - The acceptor pulse reaches the red detectors only.

## Same findings on CBM56 (ucfret), and where they differ

ucfret (`/Users/tpeulen/dev/ucfret/investigation/n_pulse_model`, CBM56 data) found the same problems independently:
- The red water IRFs are about 70 % flat baseline.
- A free ns tail on the red response put 29–33 % of molecules at false short distances.
- On a realistic twin, the mean distance was biased by −14 % with all three twin difficulties together. The wrong
  water acquisition alone moved it by only +0.4 %, but the fit failed (D/dof 1.38). Details:
  `/Users/tpeulen/dev/ucfret/okf/investigation-instrument-response.md`.

Two points the short form above misses:
- **The green-pulse tail is real.** Every response after the green pulse has a 16–21 % tail beyond 1 ns, and it must
  be kept. Only a *free* tail is dangerous.
- **15–20 % of p(R) stays below 42 Å** even with the response tied to water. Only the red detectors after the green
  pulse ask for it, and it is unexplained.

Contradiction to resolve: ucfret's production settings still cut the water IRF (15 bins before, 150 after the peak).
This page says keep it uncut.

Hypothesis worth one test (unchecked): the reproducible Rh110 VH misfit in ucfret may be the count-rate-dependent
detector timing shift measured above.

## Open

- Dead time (80 ns) in the likelihood.
- Afterpulses later than 10 µs.
- A C++ home for the kernels: measurement from twin-detector pairs, per-photon TAC correction, and the afterpulse
  intensity.
- Whether older real-data analyses that used the raw IRF and buffer histogram are affected.
- Waves after the response peak: uneven TAC codes or an instrumental ripple locked to the pulse? Open for
  discussion in [tac-ripple-vs-code-widths](tac-ripple-vs-code-widths.md).
