---
okf_version: "0.2"
---

# SimEngine: light-driven rates, real PIE, saturation, dead time (branch, not merged)

**Status (checked 2026-12-10):**
- Branch `feature/sim-light-dependent-rates`: two commits, **not merged into `dev`**.
- **Not pushed**: no remote branch.
- Worktree: `/Users/tpeulen/dev/tttrlib-lightsim`.
- Branch base: `ec1104585`. `dev` has moved on since.
- Merging needs a rebase onto `dev` and a rerun of the simulation suite.

| Commit | Date | Content |
|---|---|---|
| `a64c4b8b8` | 2026-10-27 | light-driven rates per excitation field, `transitions` list, PIE mode, saturation, dead time |
| `d0d448c20` | 2026-10-27 | sparse transition rows; per-(pulse, channel) decays, so that under PIE a hidden state is one species |

## Why it was written

- **Owner, 2026-10-27:** Burbulator had a light-dependent simulator, and tttrlib's reproduction of it was incomplete.
- **What was missing.** tttrlib scaled `k_rad` by the active ALEX laser only. So these could not be declared:
  - a rate driven by one laser and not the other (donor-pulse ISC, acceptor-pulse cis–trans);
  - a real PIE mode.
- **The workaround and its trap.** The imp.bff landscape prototype faked PIE instead
  (`/Users/tpeulen/dev/imp.bff/prototypes/fret_network_landscape/tttrlib_pie.py`):
  - every state was split into four (pulse, channel) sub-species switching at 5000 per ms;
  - that gives consecutive photons a **colour memory**: photons < 0.1 µs apart share channel and pulse with P 0.70
    instead of 0.34;
  - an HMM fits this as a spurious fast two-state exchange.

  See `/Users/tpeulen/dev/imp.bff/okf/landscapes-from-burst-networks.md`, §2.
- **Speed.** A joint conformer × dye-state model (288 states → 1152 sub-species) took ~13 min per 100k photons.

## What the branch adds

| Key | Meaning |
|---|---|
| `k_light` | one N×N matrix per excitation field: a rate per unit intensity of that field, evaluated at the molecule's position every window |
| `transitions` | a declarative list `{from, to, rate, light}` (species by index or name), added to `k_nrad` / `k_light`. A bare `light` value is rejected when there is more than one field. |
| `settings.pie` | all fields act in every window; emission is summed over pulses and each photon is attributed to its pulse |
| `pulse_delays`, `species[].decay_by_laser` | the micro-time per pulse. Since `d0d448c20` this is one pattern per (field, channel), so a hidden state is **one species**: `q_alex` for its emission, `decay_by_laser` for its micro-times, sparse transitions for its kinetics |
| `species[].I_sat` | two-level saturation of emission and of the light-driven rates |
| `settings.dead_time` | non-paralysable, per channel, on all three record paths (window, fast-forwarded background, independent merge) |
| sparse rows | transition targets come from CSR rows in ascending column order, so the same random draw picks the same target as before |

**Compatibility:** configs without the new keys keep the legacy loop. Blinking/`k_rad`, ALEX+anisotropy and
independent-mode reference streams are bit-identical to `dev`.

## Measured

- 1152 sub-species, sparse rows: 38 s → 2.2 s per 5000 photons.
- 288 states, 100k photons:

| Form | Time |
|---|---|
| sub-species on the old rows | ~13 min |
| sub-species on sparse rows | 30 s |
| one species per state under `settings.pie` | **1.5 s** |

- Tests: `test/python/simulation/test_light_rates.py`.
  - Known answers for the light-driven rates, saturation and dead time.
  - A check of the PIE form against the sub-species form: channel × pulse-window fractions and mean micro-time,
    6 seeds.
- 170 simulation tests pass on the branch.

## Documents on the branch only

These files are on the branch and not yet on `dev`:
- `okf/design/sim-burbulator-parity.md`: the feature diff against Burbulator. Gaps listed there:
  - the Rigler pinhole CEF as a named type;
  - afterpulsing and paralysable dead time;
  - `smdif_ov4`, whose source is missing;
  - a per-photon exciting-pulse column.
- `doc/simulator-guide.rst` sections.
- `examples/simulation/sim.schema.json`.
- A CHANGELOG entry.

**Burbulator sources:**
- `~/dev/cmc/cmc_insights/photon_acquisition/tcspc_devices/simulation/`: `smdif_ov3.cpp`, `focus.cpp`,
  `data2spc_tac.cpp`, `rotdiff.cpp`.
- Binary and manual: `~/Desktop/ma-a2hbq/experiment_simulation/Burbulator/`.

## What still needs doing

1. Rebase onto `dev`, rerun the simulation suite, merge. Push only if the owner asks.
2. Switch `/Users/tpeulen/dev/imp.bff/prototypes/fret_network_landscape/tttrlib_pie.py` (`config`) to one species per
   hidden state with `settings.pie` and per-(pulse, channel) `decay_by_laser`. Declare light-driven dye rates as
   `transitions[].light`, and do **not** also put them into bff's generator K.
   Until then, prototype data from `tttrlib_pie.py` need the 0.5 µs dead-time workaround.
3. Move the branch's `okf/design/sim-burbulator-parity.md` onto `dev` with the merge, and link it from `index.md`.

Related:
- [plan-005-photon-simulator.md](plan-005-photon-simulator.md)
- [sim-integration-notes.md](sim-integration-notes.md)
- The SimEngine memory leak fix `24decd29b` (`%newobject` for `from_json` engines) is on `dev`. It is recorded in
  `/Users/tpeulen/dev/chisurf/okf/log.md`.

## Review 2026-12-10 (before landing)

- **Silent physics conflict with dev:** dev commit a1b610d11 (dipole tensors) is read only by the legacy anisotropy loop.
  The branch's new loop (`photophysics_general`) has its own copy of the anisotropy code without the tensors. With
  tensors set and any new key in use (pie, k_light/transitions, I_sat, decay_by_laser, pulse_delays), the tensors are
  ignored without an error. git merges this cleanly. Fix before merging: port the tensor block into the new loop or
  raise when both are set, with a test.
- **dev moved 51 commits** since the base ec1104585. A trial `git merge-tree` conflicts only in CHANGELOG.md,
  okf/index.md and okf/log.md. The merged SimEngine.cpp passes `clang++ -fsyntax-only`.
- **Gaps:**
  - unused locals `kr`, `kn`, `nsp` (`-Wall` warnings)
  - the dead-time unit is undocumented (ms)
  - dead time is tested only in window mode, without background
  - no Python object-API test, no `k_light` + ALEX test
  - perf obligations not done (benchmark, PERF.md, module README, plots); the CHANGELOG label should be "Performance:"
- **The stale lightsim build** fails to import in the current arm64 env; rebuild before testing.
- **Steps:**
  1. Claim on the agent board.
  2. Rebase in the lightsim worktree.
  3. Fix the tensor conflict, with a test.
  4. Clean the warnings.
  5. Rebuild and run test/python/simulation; check that old configs still give identical output.
  6. Add the missing tests.
  7. Do the perf paperwork.
  8. Merge into dev once its worktree is clean.
  9. Switch the prototype's `tttrlib_pie.py`, keeping the sub-species path selectable so old results stay reproducible.
- **Users:** 11 prototype files import `tttrlib_pie.py`; about 11 more reuse the 0.5 µs dead-time workaround.
- **Stale branch:** worktree-agent-ad3175317f74c01ce has no own commits (it points at origin/main a5db74b02) and can
  be deleted with `git branch -D` once the owner agrees.
