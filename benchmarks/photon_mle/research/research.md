# Global PhotonMLE simulation optimization

Goal: speed up global per-photon lifetime fitting while retaining 5–10% accuracy and the configured corrections.

Evaluator: `OMP_NUM_THREADS=1 PYTHONPATH=build-arm64-env/ext:ext/python python benchmarks/photon_mle/bench_simengine_global.py OUT.json`, with `PHOTON_SIM_TABLE_ONLY=1` and `PHOTON_SIM_DU` for lookup experiments. It uses tttrlib SimEngine with three seeds, 20/70/200 photons, polarized signal, an IRF and a separate background pattern. The table build is included in total timing. Each observation size uses the first 100 consecutive photon groups; gamma is measured from their emitting-species labels. Save JSON and NPZ from both candidates and compare only finite, physically accepted lifetimes, while separately counting changed rejection decisions.

Success requires lower median batch CPU time, no changed accepted/rejected decisions, and less than 5% p99 lifetime error against the refined PhotonMLE fit. Also measure differences against fit23 and bias against the known lifetime; do not promote a default while high-background discrepancies remain unresolved. This is a small synthetic screen, not a substitute for real data or a FLIM-image benchmark.

Bounded exploratory budget: five candidates. Results and limitations are in `research_log.md`; input files and working-tree changes must not be reverted wholesale.
