# `spectroscopy/decay` — Fluorescence Decay Analysis and Fitting

Iterative reconvolution fitting algorithms and maximum likelihood estimation for fluorescence lifetime decay curves.

## Contents

**The fit models and the machinery around them.**

- **`DecayFitModel.h` / `DecayFitModel.cpp`** — the model interface and the factory
  (`make_decay_fit`), plus `DecayFitModelRegistration.h`, which is why a model
  survives being linked out of a static archive.
- **`DecayFitModelMle.cpp`** — the MLE decay models (`fit23`, `fit24`, `fit25`,
  `fit26`) and their registry entries.
- **`DecayFitModelNExp.cpp`** — the n-exponential model and its registry entry.
- **`DecayFitPlugin.cpp`** — a model a plugin contributed, wrapped so the
  library's own optimiser fits it.
- **`DecayFit.h` / `DecayFit.cpp`, and `DecayFit23.h` / `DecayFit23.cpp`,
  `DecayFit24.h` / `DecayFit24.cpp`, `DecayFit25.h` / `DecayFit25.cpp`,
  `DecayFit26.h` / `DecayFit26.cpp`** — the kernels:
  the objective, the profiled amplitudes and the analytic pieces of each model.
- **`FitRange.h`, `DecayFitInRange.h`, `FirstPeriod.h`** — which channels are compared: the
  range of the setup and the problem, the curves normalised over it, and the channels
  after the first period that are left out when they are empty.
- **`DecayFitProblem.h` / `DecayFitProblem.cpp`** — a fit as data: parameters, links, bounds,
  results; `DecayFitSetup.cpp` derives the flat parameter layout from the
  registry entry (the flattening rule).
- **`DecayFitContext.h`** — what a kernel is given: the data, the IRF, the
  fitted range and the objective.
- **`DecayFitPrior.h` / `DecayFitPrior.cpp`** — the prior kinds (uniform, normal, truncated
  normal, half-normal, log-normal, exponential, gamma, beta, product, a Python
  callable, and any a plugin adds) and their registry entries.
- **`DecayFitDescriptors.h` / `DecayFitDescriptors.cpp`** — everything this module registers:
  `fit`, `fit_setup`, `objective`, `prior` and its pipeline operations.
- **`DecayStatistics.h` / `DecayStatistics.cpp`** — the objectives: Poisson MLE (2I*), P+2S,
  Neyman and Gehrels least squares, and the Pearson/Neyman chi-squares.
- **`DecayConvolution.h` / `DecayConvolution.cpp`** — the reconvolution kernels (`fconv` and
  its periodic / per-channel / SIMD variants), pile-up, lamp shift, rescaling.
- **`PeriodicDecayKernel.h`** — the bin-integrated periodic decay kernel: what a
  histogram channel receives from light absorbed uniformly within one channel,
  under excitation that repeats every period. Header-only, std-only; imp.bff
  carries a verbatim copy.
- **`DecayFitDFA.h` / `DecayFitDFA.cpp`** — the anisotropy (VV/VH) forms of those kernels.
- **`DecayFitNExp.h` / `DecayFitNExp.cpp`** — the standalone n-exponential fitter.
- **`DecayPatternFit.h` / `DecayPatternFit.cpp`** — the linear unmixing of a decay into
  measured patterns (Poisson MLE or NNLS).
- **`BlindIRF.h` / `BlindIRF.cpp`** — the IRF recovered from a decay alone.

## Examples

- `examples/fluorescence_decay/plot_blind_irf_estimation.py` (+ `.ipynb`): BIRFI blind IRF estimation on a simulated multi-channel decay, then the recovered IRF in a `FitNExp` reconvolution fit.

## Dependencies

- Depends on `core`, `util`.

## Writing a SIMD kernel for a recursion

`fconv_per` and `fconv_per_cs` are recursions: `fitcurr = fitcurr * e + l2[i]`,
one step depending on the last. The obvious way to vectorise that is to put
several lifetimes in one register and run the recursion on all of them — which
is what the first NEON and AVX kernels did, and they were **slower than plain
scalar code**. One register is one dependency chain; an FMA takes several cycles
to retire; and with nothing else in flight the machine waits. Blocked scalar
code with eight independent chains beat two-lane SIMD by 2.6× and four-lane AVX
by more.

What the kernels do now, and what to preserve if you touch them:

* **Several registers, not one.** `R` registers is `R` independent chains and
  `2R` (NEON) or `4R` (AVX) lifetimes in flight. `R` is a template parameter
  chosen per call from the species count — a two-lifetime spectrum in an
  eight-register block pays for the empty lanes.
* **One reduction per channel per block.** The old kernels did a cross-lane
  reduction *and* a read-modify-write of `fit[]` per species-group per channel:
  17 passes over the array for 33 lifetimes. The contributions are now summed in
  a vector accumulator and reduced once.
* **The cap is the register file.** NEON stops at R=8 (32 registers, and the
  main loop keeps 3R live); AVX stops at R=4 (16 registers).

Measured at 1563 channels: 3.4–6.4× over the kernels they replace, across all
three of `fconv`, `fconv_per` and `fconv_per_cs`, and — the point of the
exercise — faster than the blocked scalar kernel at every species count, which
they had not been. Keep `fconv_per_cs_ad<double>` as the yardstick: a
hand-written SIMD kernel that does not beat plain blocked scalar code has
something wrong in it, and that is how this was found. `benchmarks/bench_convolution_kernels.cpp`
reproduces it, and running it with `TTTRLIB_USE_NEON=0` shows the fallback.

The **scalar** kernels are deliberately left unblocked. They are the
obviously-correct body the SIMD ones are checked against, and that is worth more
than their speed; a caller who wants blocked scalar has `fconv_per_cs_ad<double>`.

## Derivatives: `fconv_per_cs_jacobian`

The `_ad` kernels here are templates on the scalar type so they can be
instantiated with `tttrlib::Dual<GradVec<N>>` and produce derivatives from the
same recursion that produces the curve. `fconv_per_cs_jacobian` is that
instantiation reaching the language bindings: it fills the model *and* a
`(n_points, 2*numexp + 1)` Jacobian — one column per lifetime-spectrum entry in
`x`'s own interleaved order, then `d fit / d time_shift`.

Two design points worth keeping:

* **Blocked, not dispatched on the parameter count.** `GradVec<N>` is sized at
  compile time and a spectrum may have any number of lifetimes, so rather than a
  `switch` over instantiations (what `DecayFitNExp` does, where the count is 1–6)
  this uses one width, `FCONV_JAC_BLOCK = 8`, and fills the columns
  `ceil(P/8)` passes at a time. Any parameter count, one instantiation.
* **Every entry of `x` gets a column.** A subset would be policy, and a caller
  fitting only amplitudes can take the columns it wants.

Measured against the `2*P` model evaluations a central-difference Jacobian
costs, at 1563 channels:

| lifetimes | parameters | Jacobian | central differences | |
|---|---|---|---|---|
| 2 | 5 | 0.107 ms | 0.093 ms | **0.9×** |
| 5 | 11 | 0.196 ms | 0.447 ms | 2.3× |
| 16 | 33 | 0.922 ms | 3.290 ms | 3.6× |
| 33 | 67 | 3.967 ms | 13.568 ms | 3.4× |

Below about eight parameters it is a wash or slightly slower — one pass carries
eight lanes whether or not they are used — and the reason to call it there is
that the derivatives are exact, with no step size to choose. Above that it is
three-ish times faster *and* exact.

Getting a `Dual` through the shift needed two fixes that are worth knowing
about, because both had been latent since the templates were written:
`shift_lamp_ad` took a `double*` output, so a dual shift could never have been
stored, and it called `floor` on the dual (there is no such overload). Its
output is now `T*` and the integer part comes from `tttrlib::ad_value(ts)` — the
shift's integer part is piecewise constant, so the fraction carries the whole
derivative. `fconv_per_cs_ad` gained a second, defaulted template parameter for
the response's sample type, so the shifted IRF can carry `d/d(shift)` into the
convolution; every existing call site is unchanged and the `double`
instantiation compiles to the same code.

## `stop` bounds the output, not the precomputed response

`fconv_per`'s recursion runs to `stop1 = min(period_n, n_points)`, which is
bounded by the point count and **not** by the caller's `stop`. The
`dt/2 * lamp` array it reads along the way must therefore be sized by
`n_points`. All three kernels sized it by `stop` until 2026-09-09, so a caller
passing `stop = n_points - 1` read one element past the end — and a caller
passing a stop well short of the point count read further.

The symptom is worth remembering because it does not look like an overrun. The
function appeared to hold *state*: allocating a fresh response and a fresh
zeroed output on every call, the result still grew by about one species' worth
per call. What grew was the heap — the previous call's freed arrays were what
lay past the end of the buffer. Anything that reads uninitialised or recycled
memory will look like history dependence before it looks like a bounds bug, and
the first instinct (the library is caching something) sends you looking in the
wrong place.

## A time axis longer than the period

The light of the earlier pulses (the wrap-around tail) is what is left of one
pulse at the end of **one period**. Until 2026-12-28 `fconv_per_cs` and its
variants took what was left at the end of the *axis*. On an axis up to one period
that is the same; on a longer one the tail was too weak or missing. With a period
of 12.5 ns, a time-tagged decay of 4.0 ns came out of `fit23` as 3.95 ns on an axis
of 12.8 ns, 3.67 on 16.4, 3.64 on 25 and 4.15 on 65.5 ns. `fconv_per` had the right tail, and almost nothing in the
channels after the period.

Now every kernel stops at `period_n` for the tail, without the half sample of the
next pulse that already lies there, and then goes on over the rest of the axis with
what the response holds. That is right for a card with a fixed window (the end of
the decay, a recorded second pulse, a period that is no whole number of channels).
A periodic repeat of the model would not be: it invents a second pulse the response
does not have.

The other instrument with a long axis is a counter that times from pulse to pulse:
4096 channels of 16 ps with a pulse every 25 ns. Its channels after the period are
empty because the clock started again, not because there was no light. The kernel
cannot know that; the fits can. `src/FirstPeriod.h`: when no channel after the
first period holds a photon, fit23, fit24, fit25 and the n-exponential fit work on
the data cut there, and the model is zero behind it. This is right for the fixed
window, too: photons that all fall in the first period are drawn from the decay
normalised over the first period. One photon after the period brings the whole axis
back, so clip a histogram with stray counts (`minlength=-2` of the micro time
histogram does it).

`DecayFitDFA` takes the whole axis as its period, and the photon-by-photon MLE
refuses a response longer than the period.

The test is `test_axis_longer_than_period.py`: the kernels against the sum over all
pulses written out, the fits against known lifetimes and against the cut data.

## The convolution

A response is a histogram: its light is spread evenly over each channel. The decay is
collected over each channel, too. For a lifetime tau, a channel width dt, `v = dt / tau` and
`q = exp(-v)`, the light of a response channel leaves

    in its own channel:       dt (v - 1 + q) / v^2
    in the channel k later:   dt ((1 - q) / v)^2 q^(k - 1)

`exponential_channel_shares` computes the two and `convolve_exponentials` runs the recursion;
both are in `DecayConvolution.h`. Every `fconv*` function, `fconv_ref`, the derivatives and
the photon-by-photon fit use them, and so does IMP.bff, which has a copy of the header. The
AVX and NEON kernels in `DecayConvolution.cpp` are transcriptions. The spectral backend of
`DecayFitDFA` uses the transform of the same shares.

Until 2026-12-29 the kernels used the trapezoid rule, dt / 2 and dt q^k. That gave the channel
of a pulse too much light for lifetimes that are short against a channel: 0.1 ns came out as
0.103 ns with 50 ps channels.

## A response whose only light is in channel 0

"No response" is written as an impulse in channel 0. For the kernels that is light from
anywhere within channel 0. The fits therefore do not call the kernels but `FitConvolution.h`:
such a response gives the decay after a pulse at the start of channel 0, collected over
each channel. VV and VH are looked at one by one. fit23, fit24, fit25, the n-exponential fit
and the photon-by-photon fit with the discrete response use it; the test is
`test_fit_without_response.py`. A new fit should use it, too.

An impulse in a later channel is light from anywhere within that channel.

## The fit range

`fit_start` and `fit_stop` stand in the setup of every model and in `DecayFitProblem`.
Until the end of 2026 only the n-exponential fit read a part of them; fit23 to fit26
and photonmle fitted the whole axis without a word. `include/FitRange.h` has the rule
now: the narrower of both ranges, the same channels in every polarisation, an error
when none is left.

A range is more than terms left out of a score. The models are normalised over the
channels they are given and scaled to the photons, so counts of zero outside read as
"nothing was seen there" and pull the lifetime. `InRange` in `DecayFitModelMle.cpp`
therefore

- takes the counts outside away, and with them Sp and Ss, the measured anisotropy and
  Perrin's rho;
- keeps the background of the range and scales it to its old sum, so gamma is the
  background share of the photons in the range. The expected background photons
  (`background_count`) are scaled down by the same share;
- tells the kernels the range (`DecayFitContext::range`): they convolve over the whole
  axis, set the rest to zero and then normalise (`modelf23_in_range`,
  `modelf24_in_range`). Cutting the arrays instead would lose the light that a late
  response sends into the next period;
- divides 2I* by the fitted channels.

It is the same convention as `conditional_window` of `PhotonMLE`. With the whole axis
none of this runs and the results are the old ones to the last bit. It works together
with the first-period rule above: the range is cut where the period ends.

The closed form for a response of one channel in `fit_tau_only_unpolarized_row` needs
the whole axis and is not used with a range. In the n-exponential fit a start above 0
is a tail fit, as `tail_start` is; the stop is `DecayFitNExpOptions::fit_stop`. The test
is `test_fit_range.py`.

Setup slots have names (`mle_setup::kFitStart`). photonmle once read slot 10 for the
first channel where the setup has it in slot 8; that is what a digit does. Two values
that callers append after the setup, first channel and "polarisation resolved", are still
read.

## What `lnprob` returns

ln of the posterior: the ln of the probability of all counts in the fitted channels plus
the ln of the priors. It is not per channel. The scores that `fit` and `evaluate` return
are, and they differ in what they leave out, so every model has `log_likelihood(score,
problem)`, which turns its own score into the full number:

- Poisson: sum of `c ln m - m - ln c!` over the counts c and the model curve m;
- P+2S (and `fit25` with the Poisson objective): the probability of the sums P+2S;
- least squares: `-chi2 / 2`;
- plugins: `-objective / 2`, because the plugin interface asks for `-2 ln L` or chi2.

The soft-BIFL term is part of it when it is on. In `fit_nexp` the amplitudes and the
background are at their optimum for the given lifetimes (a profile likelihood). A new
model that scores per channel has to override `log_likelihood`: with a score per channel
the posterior of 2 x 250 channels is 22 times too wide. `test_lnprob.py` compares the
width with the scatter of repeated fits.

## Whether a convolution clears its output buffer

Every convolution here **overwrites** `fit`; none accumulates. That is worth
stating because until 2026-09-09 `fconv_per()` did each of them depending on
which kernel the runtime dispatch chose: the scalar kernel never cleared the
buffer and both SIMD kernels did. Since `kSimdMinNumexp` is 2, that meant a **one-lifetime model accumulated
and a two-lifetime model did not, on the same machine, with nothing set** — a
fit loop reusing its buffer saw a single-exponential curve grow without bound.
The scalar kernel now clears. The two paths were, and remain, bit-identical on a
cleared buffer; only the clearing differed.

If you add a kernel to this file, this is the property to check first, and to
check it you have to drive both dispatch paths — `TTTRLIB_USE_NEON=0` /
`TTTRLIB_USE_AVX=0` in a subprocess, as
`test_simd_convolution_correctness.py::TestTheScalarAndSimdKernelsActuallyAgree`
does. The rest of that file could not have caught this: it compares `fconv_per`
against `fconv_per_simd`, which are the same function since the alias was
deprecated, and its classes are `skipUnless(get_avx_enabled())`, so on AArch64
they all skip.

## The model floor in the Poisson likelihoods

`Wcm` and `wcm_p2s` (`DecayStatistics`) are the objectives `DecayFit23/24/25/26`
minimise. Both treat a model bin at or below `kModelFloor = 1e-12` specially,
and the way they do it changed — the reason is worth knowing before touching it.

They used to **skip** such a bin, under a comment reading "this is only for
stability reasons". It was not stability. The term a near-zero bin contributes
to the minimised objective is `-C·log(m)`, which is large and *positive*: at
`C = 30` and `m = 1e-12`, about `+829`. Skipping it is a discontinuous
improvement of exactly that size, awarded for pushing the bin one step further
down — and below the floor the objective is perfectly flat, so nothing pulls it
back. Measured: the objective falls **828.9** across the threshold and is
identical for every negative model value.

`log` is now continued below the floor by its tangent there,
`log m₀ + (m − m₀)/m₀`, which agrees in value *and* slope. The objective is C1
across the floor, finite for every finite model value including negative ones,
and strictly worse the further below it goes. `wcm_p2s` gets the same treatment
at C0 — its series' true slope at the floor is not `1/m₀`, and matching it would
mean differentiating the sum for a region no converged fit should visit.

**This moves two reference fits — and the first version of this note said it
moved none.** Above the floor the arithmetic is bit-for-bit what it was, and
that part is solid. The claim that went further rested on a sweep of 143,360
model bins across the clamped `DecayFit23` box that never produced a bin below
`1.86e-07` — but **that sweep used a flat non-zero background**, which is not
what the reference data is. It proved the floor unreachable for the inputs it
happened to choose.

Where the model does reach the floor:

| fit | before | after | why |
|---|--:|--:|---|
| `fit23` 2I* | 23.802337 | 23.791124 | zero background, 58 photons |
| `fit23` tau | 0.74219 | 0.721353 | |
| `fit25` 2I* | 4.738831 | 3.887975 | p2s path — `wcm_p2s` dropped the **pair** if *either* channel underflowed |
| `fit24`, `fit26` | unchanged | unchanged | background 0.2 |

`fit25` is the clean attribution: the only other change on that path removed an
always-zero addend, so all 0.85 of the movement is the likelihood correction.
The old values answered a likelihood that discarded occupied bins; they are not
the more correct ones. Generalisable lesson: **an inertness sweep proves nothing
outside the inputs it sweeps**, and a background of zero is exactly the corner a
"representative" parameter box omits.

Two things not to undo:

* **The multiply stays in `Wcm`'s loop body**, not inside `log_m_ext`. Inside,
  the compiler stops contracting it into the accumulate and every ordinary
  evaluation shifts by an ulp — in functions pinned by cross-language reference
  tests. `test/cpp/test_decay_likelihood.cpp` checks this bitwise.
* **`twoIstar` is left alone.** It guards on the *counts* rather than the model, so
  unlike `Wcm` it can return NaN for a non-positive model, but it is computed after the
  fit for reporting and never minimised. `twoIstar_p2s` puts the floor in place of a mean
  of 0, without the restoring term: that term is no part of ln P. Until 2026-12-29 the
  reference, the model that equals the counts, had it, and the `fit25` value above was
  3.887975. It is 4.825475.

## MLE decay-model state between fits: nothing carries from one fit to the next

The MLE decay-model kernels keep their corrections (gamma among them), settings and signal integrals in
`thread_local` state, and a worker thread fits burst after burst. A value read from that state
must therefore be set from the current fit first. Three were not (found 2026-11-05):

- **fit23, soft BIFL with P+2S off (the exact-gradient path).** `decay23_gradient` subtracted
  the soft-BIFL term `Bexpected*log(Bexpected) - loggammaf(Bexpected+1)` as a constant read
  from `fit_signals.Bexpected`. But `Bexpected = gamma * B` follows gamma, a fitted parameter:
  the gradient scored with whatever gamma the last objective call, or the previous burst on
  the thread, had left there, and it had no gamma derivative of the term at all.
  - `decay23_cost` now computes the term from its own gamma, with a central-difference
    derivative, since `loggammaf` has no dual form.
  - `fit`/`evaluate` also set gamma before `Bexpected` is first taken.
- **fit25, soft BIFL.** Its objective used `log(Bexpected)` with `Bexpected` taken once at
  `fit` start, before any gamma was set: the previous fit's final gamma. A thread's first fit
  got gamma 0, which switched the term off. The objective now recomputes it at its own gamma.
- **fit26.** `fit` normalised the problem's IRF and background in place. The next row of a
  batch normalised the normalised copy again, an ulp off each time, so a row depended on how
  many rows its worker had fitted. The patterns are now restored when the fit returns.

Measured on DNA13bp_3 (21 808 bursts × 3 detectors, ChiSurf's `run_batch`). Before the fix,
1 vs 4 vs 8 threads changed 95 / 88 rows with soft BIFL and P+2S off, and 802 / 754 rows with
fit25 and soft BIFL. A shuffled burst order changed 13 356 and 25 491 rows. Default options,
and soft BIFL with P+2S on, were already bit-identical. After the fix see ChiSurf's
`okf/references/known-issues.md`.

Not fixed, and recorded there too: fit24's `correct_input` never sets the corrections' gamma,
so its `Bexpected` stays 0 and its soft-BIFL term is never applied. This is deterministic, but
it is not what the flag says.

`test/python/decayfit/test_mle_order_independence.py` checks fit23 through fit26 for soft
BIFL × P+2S: a single fit, a score and a batch. The batch rows must be bit-identical at 1, 4
and 8 threads, in a shuffled order, and alone; and a fit must leave the caller's IRF unchanged.

## Soft BIFL in fit23: the legacy term and the background count prior

The soft-BIFL term `Bexp ln Bexp - lnGamma(Bexp + 1)`, `Bexp = gamma B` with B the background
pattern's sum, is not a prior on the background count. Handed an area-normalised pattern (as
ChiSurf does, so gamma is a fraction) it weighs one photon. Handed a real count it pushes gamma
*up*: on the pipeline parity fixture with gamma 0.09-0.19, B = 0.15 N gave gamma 0.19-0.55 and
B = 0.30 N gave 0.32-0.70.

`DecayFitProblem::background_count` (the burst pipeline's per-row `background_counts`) is the
expected number of background photons of the decay, background rate x duration. When it is
positive and soft BIFL is on, fit23 replaces the legacy term by a Poisson prior on the decay's
background photons, `gamma N` ~ Poisson(mu): `mu - gamma N ln mu + lnGamma(gamma N + 1)` on the
negative log likelihood (gradient `N (psi(gamma N + 1) - ln mu)`, in both `decay23_cost` and
`targetf`). On the same fixture gamma then follows mu / N: about 0.05, 0.15 and 0.27 for
mu = 0.05, 0.15 and 0.30 N. Without a count nothing changes (pinned by
`test/python/decayfit/test_fit23_background_count.py`). PhotonMLE has the same prior as
`background_count_prior` (`okf/design/photon-mle.md`).

## Bounds in `DecayFit23`: one mechanism, and why the clamps stay

A bound and a prior are the same object: minimising `−log L + p(x)` is MAP
estimation with `p = −log prior`. `DecayFitContext.h` says so directly — *"A
bound is a uniform prior in this interface"* — and it follows that
`i_lbfgs::set_bounds`, a smooth exterior penalty `k(x−hi)²`, is already a proper
prior (flat-topped, Gaussian-shouldered). It is the one mechanism this fit uses.

It did not used to be. There were three:

* **`set_bounds` for gamma** — but only inside the branch that frees gamma, so
  the pre-fit ran under different rules than the main fit. Now set once,
  unconditionally, with every other bound.
* **A hand-rolled term for tau**, `penalty = (x[0] < kMinTau) ? -x[0] : 0`. This
  was **wrong**: it is negative over the whole band `0 < tau < kMinTau`, so
  crossing below the bound *improved* the objective (measured: 9e-4 better
  stepping from 1.1e-3 to 9e-4), and it was discontinuous at the bound. Removed.
* **Clamps in `sanitise_parameters`** — which stay, see below.

### The floors are numerical guards, not constraints

They cannot be deleted, and the reason is measurable rather than a matter of
taste: without the `tau` floor, `exp(-dt/tau)` overflows for `tau` in roughly
`(-dt/709, 0)`. At `tau = -1e-6` every model bin comes back `inf` and the
objective is `NaN` — and no penalty rescues a `NaN`, because the line search has
to be able to *score* the point it proposes.

`tau` and `rho` therefore go through `soft_floor` (`DecayFit.h`) — **exactly**
the identity at and above the floor, so no ordinary fit moves by an ulp, and
`m₀·exp((v−m₀)/m₀)` below it: C1 at the join, strictly positive for every finite
input, nonzero derivative throughout. The failure direction flips from overflow
to underflow, which the likelihood's own floor continuation absorbs.

**The smooth floor does not make the objective non-flat below `kMinTau`, and it
cannot.** That flatness is physical: at `dt = 0.032`, `exp(-dt/tau)` is already
`1.3e-14` at `tau = 1e-3` and underflows below, so the model is saturated. The
proof that the clamp was never the cause is that `d/dtau` is already exactly 0
at `tau = 1.1e-3` — *above* the floor. `tau_eff` keeps moving under the
transform; the model stops caring. Do not try to tune `kMinTau` to fix this; no
parameter map can manufacture information the likelihood does not contain. The
restoring force there comes from `set_bounds`.

A clamp is separately the wrong thing to enforce a bound *with*, because a
clamped objective is **flat** outside the box: `d/dgamma` is exactly 0 at
gamma = 1.0, 1.2 and 2.0. Nothing points home. `gamma` keeps its hard clamp —
unlike `tau` it has no arithmetic failure outside its range (the model is finite
at gamma = −0.2 and 1.5), so its clamp is purely a modelling constraint and
removing it is a behaviour change worth making on its own.

So the two roles are separated. The floors keep the model evaluable; the soft
bounds shape the fit. That split is also what made the AD conversion possible:
`i_lbfgs` adds the bound penalty *and its gradient* to whatever a registered
analytic-gradient callback returns (`i_lbfgs.h:313-320`), whereas a term added
to the objective by hand — as the old `tau` penalty was — is invisible to that
callback and would have made the analytic gradient wrong by exactly `-1` in the
`tau` component below the bound.

### The general (tau/gamma) branch now uses that gradient

`decay23_gradient` (`DecayFit23.cpp`, anonymous namespace) is a one-pass
forward-mode gradient — `tttrlib::Dual<GradVec<4>>`, the same machinery the
2D-Gaussian localization fit uses — registered via `bfgs_o.set_gradient(...)`
in place of `i_lbfgs`'s central-difference default. It differentiates the same
chain `targetf`/`modelf` runs (`sanitise_parameters`'s soft floor and hard
clamp, the derived-or-fixed `rho`, both `fconv_per_cs` calls, the background
mix, `normM`, `Wcm`) via templated siblings of those functions
(`fconv_per_cs_ad`/`Wcm_ad`/`log_m_ext_ad`/`soft_floor_ad`/`clamp_value_ad`),
not a reimplementation next to them. `Wcm_p2s`'s series expansion is not
templated, so `fit_settings.p2s_twoIstar` fits keep using central differences.

Measured (`benchmarks/bench_decayfit23_ad.py`, `benchmarks/bench_decayfit23_batch_ad.py`):
one `Fit23()` call through Python is **1.27×** faster; `fit_many` on 8000 rows
(`tttrlib::parallel_for`, all cores) is **1.68×** faster wall clock, with fitted
values unchanged. See PRD-010's Phase 6 and `PERF.md`'s "Exact gradient in
DecayFit23's general (tau/gamma) branch" for the full numbers.

### `DecayFit24`: reported mixture parameters match the fitted curve

The two-lifetime estimator treats `A2` as a fraction, not a signed rise
amplitude. Its existing input correction restricts `A2` to `[0, 0.999]`,
`gamma` to its existing allowed value and `offset` to nonnegative values.
All three reported parameters carry the effective values used for the final
curve and score. Previously `A2` alone retained the raw optimizer value:
a measured decay returned `A2 = -0.0176459` although the fitted curve used
`A2 = 0`. Reconstructing that curve from the returned vector therefore gave
a different mixture.

`test/python/decayfit/test_fit24_parameter_reporting.py` covers fixed values
below and above the fraction bounds, gamma/offset correction, an interior
fraction, and the recorded BH SPC132 decay. It checks forward reconstruction
from the reported vector and the score of a fixed refit. The recorded decay
uses estimated IRF/background and provider-derived timing; it establishes the
reporting contract, not instrument calibration or model suitability. The
optimizer, objective, defaults, tau soft floor/failure sentinels and existing
coupled gamma correction are unchanged.

### `DecayFit24`: an exact gradient was tried, tested, and declined

`tau1`/`tau2` moved to `soft_floor` (the same arithmetic-overflow guard as
`DecayFit23`'s `tau`) — this part shipped and stays. An exact gradient was
then built the same way as `DecayFit23`'s, for the two-lifetime model (N=5:
tau1/gamma/tau2/A2/offset), reusing `fconv_per_cs_ad`/`Wcm_ad` unchanged (only
`normM_p2s`'s per-half scaling needed new templated code); `A2`, `gamma` and
`offset` stay hard-clamped, deliberately, for the same reason `DecayFit23`'s
`gamma` does. One thing found and preserved rather than fixed while building
it: `correct_input`'s gamma clamp *tests* `x[1] > 0.999 - xm[3]` (coupled to
`A2`) but *assigns* the flat constant `0.999`, not `0.999 - xm[3]` —
reproducing `correct_input` exactly was the job, not correcting a latent bug
in it.

Measured at 8000 rows: wall clock **1.08×–1.15×** faster, but total CPU
across worker threads — the more repeatable metric — **roughly flat to 6%
slower**. Unlike `DecayFit23` this was not a clean win, so the gradient was
**not shipped** — removed from `DecayFit24.cpp` (a note above `modelf` says
what was tried and why), same call already made for `DecayFit26`.
`test/cpp/test_ad_gradient.cpp`'s `decay24` section stays, as the record that
the removed approach was correct, not merely attempted. See PRD-010's Phase 7
and `PERF.md` for the full numbers and the likely cause.

### Also unified

`DecayFit25` and `DecayFit26` carried the same idea and are now on `set_bounds`
too — see the section below.

### The same tidy in `DecayFit25` and `DecayFit26`

Both carried a thread-local `penalty` added to the objective in `targetf`.

`DecayFit25`'s was **dead** — set to zero and never to anything else. Removed.

`DecayFit26`'s was **correct**, unlike fit23's: `-x[0]` below zero and `x[0]-1`
above one, both positive outside the box. So this was a tidy, not a bug fix.
It still had fit23's other two problems — it duplicated a mechanism `i_lbfgs`
already provides, and being added to the objective outside the model it is
invisible to an analytic gradient, which sees only what the registered callback
returns. Replaced by `set_bounds(0, 0.0, 1.0)`; the clamp in `correct_input`
stays as the arithmetic guard.

Verified the same way as fit23: every in-range starting point gives an identical
fraction and 2I*; a start at `f = -0.3` differs in the sixth decimal with the
same 2I*, i.e. the same minimum reached by a marginally different path.

## `DecayFitNExp`: a joint AD refinement pass, additive to the shipped search

`DecayFitNExp.cpp` deliberately never used `bfgs`: amplitudes are profiled by
EM (closed-form given fixed lifetimes, since they enter the model linearly)
and lifetimes are searched one at a time by a Brent search that is explicitly
multistart-aware ("a profiled mixture likelihood need not be unimodal in one
lifetime", `DecayFitNExp.cpp`). Both properties are real and are unchanged —
this adds a joint gradient step *after* the coordinate search converges,
never instead of it.

`refine_lifetimes_ad` (`DecayFitNExp.cpp`, anonymous namespace) profiles
amplitudes with the *same* EM (`evaluate_profile_ws`, plain `double`, re-run
at every trial lifetime vector) and takes the AD gradient
(`tttrlib::Dual<GradVec<N>>`, reusing `fconv_per_cs_ad`) holding those
amplitudes constant. This is exact by the envelope theorem: at the EM
optimum `d(NLL)/d(weight) = 0`, so `d/d(tau)[profiled NLL]` equals the
partial derivative of `NLL(tau, weights)` holding weights fixed — the term
through weights' own dependence on tau vanishes identically, so there is no
need to differentiate through the EM iteration itself. `N` is a runtime
value but `Dual<GradVec<N>>` needs it at compile time, so
`refine_lifetimes_ad_dispatch` switches on it for `N = 1..6` and silently
skips the refinement beyond that (real fits are 1-4 exponentials).

Multistart robustness is deliberately not reimplemented: a prototype
(`benchmarks/bench_fitnexp_bfgs_ad.cpp`, kept for the record) found that a
*cold* joint start with no grid scan can land in a worse local optimum than
Brent's multistart finds, on data where refining Brent's own answer
afterward improves it. So the refinement only ever polishes the coordinate
search's own converged answer. `bfgs`'s Armijo line search only accepts
strictly decreasing steps, so it cannot make that answer worse by
construction, not merely by what was measured.

Measured at scale (batched, realistic per-curve photon counts,
`DecayFitNExp::fit_batch_flat`): **0.5% overhead**, **100%** of tested rows
improved, **0%** regressed. One real regression was found and fixed before
shipping: `N=1` (mono-exponential, the library's single most benchmarked
path — `PERF.md`'s "Single-curve lifetime fit") has no cross-lifetime
correlation for a joint step to recover, so the refinement there was pure
overhead — measured at +35% per call for an unchanged answer, so it is
gated to `N >= 2`. The fixed-lifetime `fit_map` path (`fixed=[1]`,
`ext/python/FitNExpWrapper.py`) never has a free lifetime, so the
refinement's `any_free` guard makes it structurally unreachable there
regardless of `N`. See PRD-010's Phase 10 and `PERF.md` for the full
numbers.
