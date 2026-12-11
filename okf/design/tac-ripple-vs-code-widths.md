---
okf_version: "0.2"
---

# Waves after the response peak: uneven TAC codes or an instrumental ripple? (open, for discussion)

## Summary

- **Status:** open, needs a decision. `ReferenceDecayLinearization` makes the choice below by
  default, but it is a working rule, not a resolution.
- **Raised by:** the owner on 2026-12-11, looking at LUT-corrected reference decays. The waves
  after the peak "could be instrumental ripple, needs additional correction, is another error
  source, not uneven bins". The proposal was to "correct the waves, or consider the waves in the
  analysis — in chisurf fluorescence models, model perturbed".

## The two sources look alike

A decay histogram is the product of two factors:

- **code widths** `w_c`: a property of the TAC codes. They are the same wherever the pulse falls
  on the TAC. A LUT corrects them.
- **an instrumental ripple** `ρ(t − t_pulse)`: tied to the laser pulse. Possible causes are ringing
  of the timing electronics, reflections, and detector after-pulse structure. It moves with the
  pulse when the delay changes. A LUT must *not* absorb it: a LUT applies to every measurement,
  including ones where the pulse sits at another code.

From one measurement the counts only fix the product `w_c · ρ(t_c)`, as follows:

- **Where the decay is modelled** (the tail and pre-pulse windows), `w = S · d`.
  - `d` is normalised to local mean 1 over a Hann window of ±128 codes (0.5 ns).
  - A ripple faster than that window goes into `d`, so it becomes part of the LUT.
  - A slower ripple goes into the residuals.
- **Between the windows** (the response itself; `set_gap_window`, default ±16 codes):
  - `d` comes from a local quadratic of log(counts).
  - Code-to-code structure goes into the LUT.
  - Anything slower than ±16 codes (65 ps at 4 ps codes) stays in the response, whether it is a
    slow width ripple or an instrumental one.
- **Measured on synthetic data** (`ReferenceDecayLinearization`, 2026-12-11):

  | Width structure in the gap | ±16 codes | ±128 codes (halved where steep) |
  |---|---|---|
  | Random ±5 % per code | corrected (0.6–0.9 % vs 0.4 % Poisson) | corrected |
  | 37-code (150 ps) sine ripple | **left in** (4.8 %) | corrected (0.4–1.3 %) |

  The ±128 window would equally fold a real instrumental ripple of that period into the LUT. That
  is why the default is ±16.
- **On the steepest 40–80 codes of the rise**, no single-measurement method separates the two:
  4–8 % width error against 1–2 % counting noise.

## What would separate them

- **Flat light.** It has no pulse, so it sees `w` alone. Any wave that is left in a flat-light-
  corrected decay is instrumental.
- **The same reference dye at two or more delays** (cable or delay setting). The waves that stay
  on the same codes are widths; the waves that move with the peak are ripple.
  - `ReferenceDecayLinearization` already joins several histograms of one channel in one
    likelihood with shared `d`.
  - What is missing is a per-histogram ripple term `ρ_k(t − t_k)` shared across histograms in
    pulse time.
- **Modelling the ripple in the analysis instead** (the owner's "model perturbed"):
  - the fit model of a decay is multiplied by `1 + ρ(t − t_pulse)`;
  - ρ is estimated once from a reference (dye or IRF residuals) and carried as an instrument
    property beside the IRF, like the LUT;
  - if the ripple is in the detector response itself, a measured IRF already contains it and the
    convolution reproduces it, so the perturbation is only needed for ripple that the IRF
    measurement does not share (e.g. TAC or electronic crosstalk that scales with the count
    rate).

## Open questions

1. Which source is it on real SPC-130 data?
   - Take a flat-light measurement and an Rh110 measurement at two delays on the same setup.
   - If the waves move with the delay, they are instrumental.
2. If instrumental, where is the correction applied: as data (a second, pulse-locked correction
   beside the LUT) or as a model (`1 + ρ` in chisurf's fluorescence models)? The model route
   keeps the photon data untouched and propagates the uncertainty.
3. Should `ReferenceDecayLinearization` take a known ρ (an input, like the fixed lifetime), so
   that the widths are estimated with the ripple divided out?

Related: [detector artifacts and response](detector-artifacts-and-response.md); chisurf's TAC
linearisation concept (`docs/concepts/tac_linearization.md`).

## Measured on real data (2026-12-11)

hGBP1 SPC-130, three days, Rh110 in water, 73.5 MHz, code width 3.7 ps. The LUT was built
from one binomial half of Rh110 with τ fixed at 4.0 ns. The other half was fitted globally
(VV/VH, H₂O response): ±16 against ±128 under the peak.

| day | window | τ [ns] | ρ [ps] | dev/dof |
|---|---|---|---|---|
| Q344C | ±16 / ±128 | 4.01 / 4.01 | 143 / 150 | 2.23 / 2.31 |
| Q525C | ±16 / ±128 | 4.06 / 4.06 | 175 / 196 | 1.73 / 1.75 |
| Q344C.Q525C | ±16 / ±128 | 3.98 / 3.99 | 119 / 148 | 1.68 / 1.72 |

On every day absorbing the waves into the LUT made the fit slightly worse and the
rotational correlation time longer (expected ≈ 120 ps). This is consistent with a
response-side (convolutive) ripple, which the measured IRF already carries. ±16 stays the
default. The dev/dof above 1 is the LUT's own counting noise, ≈ 1 + N_data/N_ref, not the
ripple.
