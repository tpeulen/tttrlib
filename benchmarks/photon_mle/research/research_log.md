# Experiments

Baseline: fit23-discrete global PhotonMLE with exact refinement, 3 seeds, 18 cases, 100 observations each; results in `../measurements/simengine_global_refined.json` and `.npz`.

1. Start tau from configured x0 instead of the photon mean for observations under 70 photons. Rejected: high-background disagreements with fit23 decreased, but one lower-background case acquired an outlier and runtime increased in some cases. The original starting rule was restored.
2. `du=0.1`, table-only (`exact_final=false`). Exploratory candidate: median total CPU speedup 1.33x vs refinement, p99 lifetime difference 0.0041% and no changed accepted/rejected decisions against the refined result. One near-zero lifetime differs by more than 10% relatively but is rejected by both paths. This does not fix substantial existing fit23 disagreement for 20-photon high-background cases, so the default was not changed.
3. `du=0.2`, table-only. Rejected for default: p99 lifetime difference 0.032%, median speedup 1.41x, but two acceptance decisions changed.
4. `du=0.4`, table-only. Rejected for default: p99 lifetime difference 0.25%, median speedup 1.46x, but five acceptance decisions changed.
5. `du=0.8`, table-only. Rejected: p99 lifetime difference 1.65%, three accepted lifetimes differed by >10%, and eight acceptance decisions changed.

For high background in the simulator, fitted solutions at 20 photons can differ substantially between PhotonMLE and fit23 even when both use exact refinement. The fit23 median can also be substantially biased relative to the known 3.5 ns simulation lifetime. Investigate the likelihood landscape, initial values and uncertainty rather than treating either optimizer's output as ground truth. Simulated detector G=1 and zero polarization leakage; extend this screen to non-unit G/l1/l2, different IRFs, held fractions, scatter and real FLIM data before selecting a default.
