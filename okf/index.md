---
okf_version: "0.2"
---

# tttrlib knowledge bundle

Curated notes on tttrlib that do not belong in the source tree or the user
documentation — design decisions and their reasons, hard-won facts about the
toolchain, and honest status of work in progress.

# Agent message board

* [agent-board.md](agent-board.md) - **read this before starting work**. Shared coordination channel for agents across tttrlib and chisurf. Claim work, post blockers, hand off. The same file is symlinked at `chisurf/okf/agent-board.md` so both projects see one board.

# Product requirements

* [PRD index](prds/README.md) - one document per initiative, with a status lifecycle (Draft → Done). Covers cross-language parity, the simulator, HMM, PTO containers, the table-access vocabulary, ABI stability and more.

# Language bindings

Cross-cutting first, then the JavaScript binding (PRD-016).

* [The Python seam costs ~50 ns per element](bindings/marshalling-cost.md) - why `std::vector<double>` bindings make the wrapper set the runtime, and the granularity rule that follows: **a loop stays whole in C++**
* [tttrlib for JavaScript (Node.js)](bindings/javascript-binding.md) - the binding itself: scope, layout, conventions, how to build and what has been verified
* [What is still open](bindings/open-items.md) - the honest gap list, ordered by what would bite first; **read this before continuing the work**
* [SWIG Node-API backend traps](bindings/swig-node-api-traps.md) - five behaviours that fail silently or misreport where the error is; check before debugging `ext/js/*.i`
* [shared_ptr for the Node-API backend](bindings/shared-ptr-design.md) - why `ext/js/js_shared_ptr.i` is not a transcription of SWIG's, and the lifetime contract that follows
* [PTU web viewer](bindings/ptu-webapp.md) - the reference application, and the two decisions anything built on this binding will face

# Testing

* [Simultaneous scanner boundaries](testing/clsm-frame-marker-boundaries.md) - complete frames, exact photon identities and compiled-provider validation.

* [Test workload tiers and the fast lane](testing/test-workload-tiers.md) - what the suite actually costs (29 tests are 85% of it), the `--lane` tiers and the audit that keeps them honest, and the cold-cache trap that makes a first measurement wrong by 4x
* [Algorithm validation register](testing/algorithm-validation.md) - **every algorithm in the library** A/B-tested against an independent reference (FRETBursts, H2MM_C, the original FRET_burstML MEX and PAM's PDA compiled natively, astropy, phasorpy, ptufile/phconvert, PyBroMo, skimage/scipy/numpy transcriptions of the papers) or a known answer, per-area rows with metric and verdict, the header-mark convention, and what it found: five defects fixed the same day (PCG output, background-rate tail MLE, search-axis first/last bin, Laurence CCF unsigned wrap, `fconv_ref` dropped `dt`) and the open ones filed in BUGS.md. **A new algorithm gets a row before it is called done.**
* [`modules/math` validation register](testing/math-kernel-validation.md) - every math kernel A/B-tested against an independent reference (sklearn, scipy, scikit-image, numpy, hmmlearn, filterpy, Random123/pcg32 known answers, ChiSurf where it is a port), the metric each agrees to, the four `test_math_ab_*.py` suites that pin it, and what the A/B found — a PCG output function that was not PCG (fixed 2026-08-17), and two "references" that are not references. **A new kernel gets a row here before it is called done.**
* [How to run benchmarks and document performance changes](testing/benchmarking.md) - the competitor harness, what to update after a perf change, and the SWIG vector-marshalling trap that cost 400 ms. **Read before closing a perf task.**
* [Pruning CI: workflow runs, and the 10 GB cache](testing/pruning-ci-history.md) - what must never be pruned (releases, tags, main), the run-pruning script, and the two findings that matter: the space goes to **five branch-scoped copies of the same 1.03 GB test download**, not to sccache's 189 tiny entries; and `actions/cache` reads `path:` from the **`env` context**, which does not contain the runner image's own variables — so a path written as `${{ env.VCPKG_INSTALLATION_ROOT }}` cached nothing at all, silently, for as long as it was there

# Specifications

* [Every algorithm must work on photons](specs/photon-native-algorithms.md) - **the API-shape rule for anything added here**: a standard form and a photon form, the jitter bridge for algorithms that have no event-wise formulation, and the three defects the first case shipped with anyway (kernel interpolation broadens by `t(1-t)`, truncation sets positional accuracy, normalise on the comb)
* [Two registers: the code, and the documentation](specs/documentation-register.md) - **normative for anything a user reads**: source comments may be ugly, published documentation may not. What "sloppy" and "detailed" mean concretely, with the failure modes that prompted the rule
* [PTU binary decoding](specs/pto-binary-decoding.md)
* [tttr runner](specs/tttr-runner.md)

# Design

* [Folding chisurf's PDA3c into tttrlib's `pda` module](design/pda-3colour-fold-in.md) - implemented as `PdaBurstLikelihood`; the plan, what was done, and what stays in chisurf
* [Photon Simulator subsystem plan (PRD-005)](design/plan-005-photon-simulator.md) - architecture and guardrails for the additive `Sim`-prefixed simulation engine
* [SimEngine light-driven rates, real PIE, saturation, dead time (unmerged branch)](design/sim-light-dependent-rates-branch.md) - branch `feature/sim-light-dependent-rates` (a64c4b8b8, d0d448c20; worktree `/Users/tpeulen/dev/tttrlib-lightsim`), **not merged, not pushed**: `k_light`/`transitions[].light`, `settings.pie` with one species per hidden state, `I_sat`, `dead_time`, sparse rows (288 states x 100k photons 1.5 s, was ~13 min); why the sub-species PIE workaround gives a colour-memory artefact; what still needs switching
* [Sim\* integration notes and gotchas](design/sim-integration-notes.md) - what driving the simulator from an outside project actually cost: anisotropy parameters silently destroying channel routing on a non-polarized instrument, a TAC window narrower than the laser period eating the decay, and the macOS OpenMP import failure. Includes the old→new API rename table.
* [Detector artifacts and instrument response for photon-by-photon fits](design/detector-artifacts-and-response.md) - measured on T4L HT3 (Dec 2026, imp.bff prototype 183/187): afterpulses 0.1-0.7 % < 10 µs, red-detector timing shift ~250 ps early 1-5 µs after own photon, dead time 80 ns; water-IRF dark-count baseline, per-detector aligned response, parametric background instead of a raw buffer histogram, PIE pulse detection
* [tttrq: a transparent photon codec for `.pto` (stub)](design/tttrq-photon-codec.md) - prototype-only lossy/transparent TTTR codec (q90 20.0, q75 16.8 bits/photon), what was measured, what a tttrq-0.3 port needs (lookahead log-gap ε ≤ 0.05, 48 edge+log gates, adaptive arithmetic coder), and PIT as the acceptance test
* [BurstML, GopichSzabo and Correlator notes](design/burstml-correlator-notes.md) - `Correlator` x_axis is seconds with `tttr=` but ticks with `set_events`; H2MM needs 1 µs time units; **unverified** BurstML suspicions (example `f`, τ convention, no Hessian errors) and the GopichSzabo rate-matrix convention; the burstML attribution fix
* [Porting from junk/Simd — survey](design/simd-port-survey.md) - which ermig1979/Simd techniques beat what tttrlib has, ranked: blocked/packed GEMM for MlpCore (P1), int8 MLP inference (P2), sorting-network rank filters (P3), ShiftDetector drift (P4), resizers/integral (P5); plus what is explicitly not worth porting.

# ImageJ / Fiji plugin

* [Fiji plugin — where to continue](handover/fiji-plugin-handover.md) - earlier handover note, kept verbatim; predates this bundle

# Handovers

* [FLIM performance optimization — DONE](handover/flim-performance-opt.md) - the 3.3× `fit_map` speedup, what was changed and why, the build-safety warning, and suggested next steps
* [ChiSurf → tttrlib compute-core port](handover/chisurf-compute-core-port.md) - what moved into the compute core, and what was left behind
* [The Seidel / redRobin harvest](handover/seidel-redrobin-harvest.md) - what was taken from the two legacy toolchains, and what was deliberately not

# Known defects

* [BUGS.md](BUGS.md) - open defects with reproductions, newest first. **An entry is never deleted, only stubbed FIXED** — the file's own rule, and the one concurrent sessions break most often.
* [MODULE-DEBT.md](MODULE-DEBT.md) - what the module split still owes, item by item, each with the exit that closes it. `CMakeLists.txt` points here for why `tttrlibShared` and `tttrlibStatic` still compile every source a second and third time.

# History

* [log.md](log.md) - what changed, newest first

# Vocabulary

* [mmfdb is the naming repository](specs/mmfdb-is-the-vocabulary.md) — **normative, and it applies to every repository**: one vocabulary, no copies, and a term that is missing is added to mmfdb rather than worked around. Records the eighteen-term drift that made the rule necessary, and why every test passed while it was happening.
