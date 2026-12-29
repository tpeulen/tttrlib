# `math` — Numerical Kernels and Linear Algebra

The `math` module houses tttrlib's shared numerical infrastructure: dense linear algebra, optimisers, and random number generators. None of these knows what a photon is — they are pure mathematics, shared across spectroscopy, imaging, and simulation modules.

## Contents

- **`Mat.h`**: Standalone, dependency-free dense matrix library with Armadillo-flavoured syntax. SIMD GEMM (NEON / SSE2 / AVX) with register-blocked micro-kernel, cache-blocked transpose, and zero-copy transpose proxy. Element-wise math, reductions, broadcasting. Also the shared dense solvers: `mat_solve` (Gaussian elimination with partial pivoting), `mat_lstsq_minnorm` (one-sided Jacobi SVD, minimum-norm least squares), `mat_inverse_inplace` (Gauss-Jordan, with an allocation-free overload for per-bin loops) and `mat_power`.
- **`QREigen.h`**: Eigendecomposition of real non-symmetric matrices — Parlett-Reinsch balancing, Householder Hessenberg reduction, Francis double-shift QR with LAPACK's exceptional shift, and eigenvectors by inverse iteration on the Hessenberg form. Plus the complex dense kernels (`zmatmul`, `zmatvec`, `zinv`). Used by `GopichSzabo`.
- **`SymmetricEigen.h`**: Eigenvalues and orthonormal eigenvectors of a real symmetric matrix (tridiagonal reduction, QR steps with Wilkinson's shift). Used by `BurstML`.
- **`NelderMead.h`**: Header-only simplex optimiser for derivative-free problems.
- **`LatticeDiffusion.h`**: Explicit propagation of a density on a masked cubic lattice — `dp/dt = ∇·(D∇p) − kp`, 7-point stencil, rate as the factor `e^{−k dt}`, Smoluchowski or Itô flux — and its **adjoint**: the transposed stencil run backwards through √n-checkpointed forward states, returning `dL/dD`, `dL/dk`, `dL/dp₀` for every voxel from one pass (no tape). Header-only, std-only; imp.bff vendors it verbatim as the field model of dye quenching (`GridDiffusionSolver`) and its gradient. See below.
- **`i_lbfgs.h`**: Header-only limited-memory BFGS optimiser with central-difference numerical gradients and Armijo backtracking line search. A consumer may supply an exact gradient instead; `imaging/localization` does.
- **`AdamUpdate.h`**: One Adam step (Kingma & Ba, ICLR 2015) with its state — the one implementation shared by the model-search self-play value model and a first-order pre-optimiser in front of a Fisher-scoring fit. Header-only, std-only; imp.bff carries a verbatim copy.
- **`DampedNewton.h`**: Given a curvature and a gradient, a step that actually improves the objective — Cholesky solves, the SPD log determinant, ridge least squares on a kept factor, and a damped Newton (Fisher scoring, Levenberg-Marquardt) stepper with backtracking. Header-only, std-only; imp.bff carries a verbatim copy.
- **`PoissonScore.h`**: A Poisson count model's goodness and its derivatives — the deviance, the deviance residuals, and the gradient and information matrix a Fisher scoring (or Newton-Raphson) step needs. Header-only, std-only; imp.bff carries a verbatim copy.
- **`Dual.h`**: Forward-mode dual number, `val + eps*grad` with `eps^2 = 0`, templated on what sits in the derivative slot. `Dual<double>` is one directional derivative; `Dual<GradVec<N>>` is a whole gradient from one pass. See below.
- **`GradVec.h`**: Fixed-size vector of doubles used as the *derivative part* of a vectorized forward-mode dual number, so one pass through an objective yields all N partial derivatives. See below.
- **`HmmLattice.h` / `HmmLattice.cpp`**: The log-domain HMM recursions over a **caller-supplied** `log_frameprob` (T×K) — `hmm_forward_log`, a fused `hmm_backward_posteriors_xi` sweep, `hmm_viterbi_log`, a standalone `hmm_backward_log` for tests, and `hmm_estep_log` for concatenated sequences. Emissions belong to the caller, which is what lets one lattice serve a Gaussian mixture, a Poisson rate and a lookup table. Not to be confused with `spectroscopy/hmm`: that is a photon-stream model with Δt-dependent transitions and a *scaled* recursion, and it stays. Two contracts worth knowing before calling: `xi_sum` is **accumulated** (`+=`, never zeroed inside) because a fit sums it across sequences, and `-inf` is a value — an impossible sequence returns `-inf` with no `nan` and contributes zero transition counts. That is also why the CMakeLists pins fast math **off** on that translation unit.
- **`Random.h`**: Centralised RNG: counter-based engines (Philox / PCG / SplitMix64) for thread-safe deterministic parallel draws, and MT19937 for sequential draws.
- **`Cluster.h` / `Cluster.cpp`**: Single-linkage bundling on a mutual-reachability
  MST (the reader and the union-find in one pass, sorted edge list in, node
  counts out), plus the whole of HDBSCAN downstream of it: condensed tree,
  cluster selection (excess of mass and leaf, with `allow_single_cluster`,
  `cluster_selection_epsilon` and `max_cluster_size`), per-point label read-off
  and membership strengths.
  The MST end of the pipeline is called by `spectroscopy/burst`, the HDBSCAN
  end was ported verbatim from ChiSurf's pure-Python implementation and must
  agree with it bit for bit — which is why the translation unit is compiled
  without fused multiply-adds (one changes a tied edge, then the dendrogram;
  see the CMakeLists comment).
- **`NdImage.h` / `NdImage.cpp`** (+ the binding facade `NdImageOps.h`): the
  part of `scipy.ndimage` image analysis uses, N-D and std-only -- separable
  and N-D correlation, Gaussian (and its derivatives / Laplacian), box, min/max,
  rank and median filters in every boundary mode, connected-component labels
  and `find_objects`, binary erosion/dilation (iterated, masked) and hole
  filling, the exact Euclidean feature transform, and B-spline prefilter +
  sampling (`map_coordinates`, `shift`, orders 0-5). Ports of scipy's C, not
  re-derivations, and **bit-identical** to scipy 1.18.0 where scipy's wheels
  fuse multiply-adds (arm64), within a few ulp elsewhere -- see below. Python:
  `tttrlib.ndimage`, a module with scipy's names and signatures.
- **`Lsap.h` / `Lsap.cpp`**: `linear_sum_assignment` (rectangular, Crouse's
  shortest augmenting path), scipy's port line for line so tied costs pick the
  same pairs.
- **`Hierarchy.h` / `Hierarchy.cpp`**: agglomerative clustering from a condensed
  distance matrix (single, complete, average/UPGMA, weighted, ward) and the
  `fcluster` cuts (distance, maxclust, inconsistent, monocrit,
  maxclust_monocrit), producing scipy's `Z` and scipy's cluster numbers.
- **`Signal.h` / `Signal.cpp`**: `lfilter` (direct form II transposed) and the
  fixed-knot least-squares B-spline (`splrep` with given knots, `splev`), ports
  of scipy's C and FITPACK. Python: `tttrlib.signal`, `tttrlib.interpolate`.
- **`ConvexHull.h`**: the 2-D convex hull (monotone chain), shaped like
  `scipy.spatial.ConvexHull` (`vertices`, `equations`, `volume`, `area`).
- **`SpatialOps.h`**: batch k-d tree queries -- k nearest neighbours,
  ball (Minkowski p) and pair queries -- behind `KDTree.query`,
  `.query_ball_point` and `.query_pairs`, which follow `cKDTree`.
- **`Embedding.h`**: t-SNE and UMAP, non-linear 2-D/3-D embeddings of a point
  cloud (burst parameters, per-pixel lifetime/intensity/phasor features) in
  which clusters that overlap in every single projection come apart, for gating
  and for HDBSCAN segmentation. Non-parametric, like k-means and HDBSCAN:
  nothing is trained or kept. `Tsne.cpp`: scikit-learn's t-SNE step for step
  (perplexity search on float32 squared distances, exact joint P or the kNN
  form, early exaggeration, delta-bar-delta gains, PCA init), exact or
  Barnes-Hut through a 2^c-ary space-partitioning tree. `Umap.cpp`:
  umap-learn's UMAP step for step (exact kNN, `smooth_knn_dist`, fuzzy union,
  the a/b fit, pruning, negative-sampling SGD), seeded PCG32, and the spectral
  initialisation by thick-restart Lanczos (`umap_spectral_layout`; the
  continuation is orthogonalised against the *full* basis before each restart,
  without which the clustered eigenvalues near 1 of a path-like graph never
  converge). `Embedding.cpp`: the shared exact kNN (KDTree), Jacobi
  eigensolver and PCA (`EmbeddingDetail.h`), `embedding_trustworthiness`, and
  the `tsne_embedding` / `umap_embedding` registry entries. Python adds
  `tsne`, `umap`, `image_features_to_points` and `points_to_label_image`.
  A/B-tested against scikit-learn and umap-learn from a recorded fixture:
  joint P, a/b, fuzzy graph, spectral layout and trustworthiness to rounding;
  embeddings as good by KL, trustworthiness and cluster recovery
  (`test/python/misc/test_embedding.py`).
- **`KMeans.h` / `KMeans.cpp`**: k-means. k-means++ seeding over **caller-supplied
  uniforms** (the consumer owns the RNG and the reproducibility contract) plus
  the Lloyd sweeps and a final assignment pass that re-measures the inertia of
  the *returned* centres. The whole fit is one call. Exactness is carried in
  source: the file opens with `#pragma STDC FP_CONTRACT OFF` (GCC ignores the
  pragma, so `CMakeLists.txt` gives it `-ffp-contract=off`), because a
  compiled-in multiply-add would round `acc += diff*diff` once instead of
  twice and drift the inertia — the number restarts are ranked on — by one
  ulp while centres and labels stay identical. (The contract lives in the
  pragma deliberately: a per-file compile flag alone silently skipped MSVC and
  any other build that did not apply it.) See PRD-037.
- **`Nnls.h` / `Nnls.cpp`**: Non-negative least squares by the classical Lawson-Hanson (1974) algorithm — KKT-correct. Verified against `scipy.optimize.nnls`.
- **`Kalman.h` / `Kalman.cpp`**: The Kalman filter recursion over a whole count-rate trace in one call — `kalman_filter(y, x0, P0, Q, dt, r_scale)` → `(x_filt, P_filt, D_mahal)`. A bit-exact port of ChiSurf's `_kalman_filter_loop` (`core/fluorescence/burst/kalman.py`), which since ChiSurf dropped numba runs as plain Python per trace. The closed-form 2×2 inverse (`_inv2x2`) is ported as-is, so the two-channel single-molecule case agrees with the reference digit for digit; dimensions above two fall back to the library's own Gauss-Jordan inverse and are *not* bit-parity with ChiSurf's LAPACK path. Parity rides on two things carried in source: `#pragma STDC FP_CONTRACT OFF`, and reproducing BLAS's fused-second-product inner sum (`std::fma`) that numpy's `@` emits for 2×2 — a plain `a0*b0 + a1*b1` disagrees with numpy ~44% of the time, one ulp, and the Mahalanobis threshold ChiSurf's fcs plugin bursts on moves. See PRD-037 B3.
- **`Watershed.h` / `Watershed.cpp`**: Two region-segmentation kernels — a priority-queue watershed flood (`watershed(image, markers, mask, connectivity)`, label image out) and iso-contour extraction by marching squares (`marching_squares(image, level, vertex_connect_high)`, `(n, 4)` endpoint pairs out). Both match **scikit-image exactly**, digit for digit (current upstream, ≥ 0.25.1 — see the marker-seed note in the header), not ChiSurf: ChiSurf's `core/roi` is documented as skimage-exact `regionprops` and its tests compare against skimage, so a merely-correct port fails them. The two places ChiSurf's own `segmentation.py` diverges were measured and settled in skimage's favour — the flood seeds its queue with markers at their own image value (skimage 0.25.0 briefly used `-inf`, reverted upstream in 0.25.1 — the port now follows ChiSurf and current skimage), and the marching-squares case bits are `ul=1, ur=2, ll=4, lr=8` in raster emission order (ChiSurf swaps the lower row and inverts the ambiguous squares). Raster order is part of the marching-squares contract because skimage chains the segments into polygons in that order. `#pragma STDC FP_CONTRACT OFF` carries the exactness: a fused `_fraction` interpolation rounds once instead of twice and moves a contour endpoint by a ulp. The mask argument is required (an all-true uint8 image is skimage's `mask=None`); padding, footprint and output are allocated inside the call. See PRD-037 B4.
- **`Deconvolution.h` / `Deconvolution.cpp`**: Richardson-Lucy (2-D, 3-D and
  event-based with PSF oversampling) and Wiener deconvolution over the vendored
  FFT, plus `scan_blur_kernel_1d` (the dwell/jitter kernel of a scan) and the
  event <-> count-image conversions. Richardson-Lucy is scikit-image-exact; the
  Wiener estimator differs from scikit-image's by design (documented in the
  test).
- **`Jitter.h` / `Jitter.cpp`**: sub-pixel dithering of integer coordinates
  (`jitter_coordinates_2d`, in place) — what turns a pixel grid back into
  positions for list-mode deconvolution and super-resolution.
- **`Sampling.h`**: drawing from a distribution given as data —
  `sample_from_cdf` and `weighted_choice`, both on caller-supplied uniforms so
  the consumer owns the reproducibility contract.
- **`SimPcgRandom.h`**: Compact inline PCG32 PRNG for per-stream reproducible randomness.
- **`RankFilters.h`, `IntegralImage.h`, `ResizeImage.h`, `FastGaussian.h`,
  `DriftEstimator.h`, `Gradients.h`, `WarpAffine.h`, `ImageStat.h`**:
  2-D image kernels ported as *concepts* from ermig1979/Simd (MIT,
  `junk/Simd`, survey in `okf/design/simd-port-survey.md`) — median/min/max/
  midpoint filters over the reference's window shapes with replicated edges
  (the median on integer pixels rides a sliding histogram — the histogram
  *is* the window multiset, so exactness is structural; 2.4× a naive
  window-sort on 5×5, with the row-transition subtlety that the window must
  slide back to column 0 before each vertical step, a bug the brute-force A/B
  caught in one run); summed-area tables (`(rows+1)x(cols+1)`, sum and
  sum-of-squares in one pass, ~1100× on repeated rectangle sums); area,
  bilinear and bicubic (Keys a = −0.5) resizers — the area kernel is
  separable over precomputed per-axis weight tables and threaded, 6× its
  first per-pixel-weight draft; a 3-box gaussian (σ-independent cost, running
  sums, threaded: ≤ 5% of a direct gaussian on band-limited input for σ ≤ 2,
  10% at σ = 6 — the box widths are quantised to odd integers — and ~10× the
  direct convolution at σ=4 on 512²); a pyramid shift estimator
  (coarse-to-fine SAD + parabolic sub-pixel refinement) that recovers synthetic
  translations to < 0.05 px and costs ~0.5 ms at 192×160; Sobel-x/y and
  Laplace-8 derivatives with clamped-column borders; an inverse-mapped
  bilinear affine warp (2×3 forward matrix, OpenCV convention, singular
  matrix refused); and the value histogram plus intensity-weighted image
  moments (m00…m02; the centroid primitive that seeds Gaussian fits).
  Benchmarks and the honest caveats (the 3×3 min/max keeps the plain 9-tap
  gather — the separable two-pass measured *slower* there and was reverted;
  the general area resizer is ~2.5× a hardcoded 2×2 mean loop now, the price
  of fractional scales) in `benchmarks/bench_image_kernels.cpp`; A/B against
  brute-force references in `test/cpp/`.
- **`ImageOps.h` / `ImageOps.cpp` + `ext/python/ImageOps.i`**: the concrete, non-template
  facade and the SWIG interface that expose all of the above to Python as
  NumPy-in/NumPy-out calls — `tttrlib.median_filter/min_filter/max_filter/
  midpoint_filter` (float64 and uint16, window by name), `resize` (area /
  bilinear / bicubic), `gaussian_blur`, `sobel_dx/sobel_dy/laplace`,
  `warp_affine`, `estimate_drift`, `integral_image_u16` + `rect_sum_u64`,
  `image_histogram`, `moments`. Outputs come back as ARGOUTVIEWM views (no
  per-element marshalling — the ~50 ns/element lesson of the seam), every
  long-running entry releases the GIL. Binding-level parity:
  `test/python/misc/test_image_ops.py` (14 tests against numpy references);
  the end-to-end tutorial with its own smoke test:
  `examples/miscellaneous/plot_image_kernels.py` +
  `test/python/misc/test_image_kernel_examples.py`.

## Examples

- `examples/miscellaneous/plot_watershed_marching_squares.py` (+ `.ipynb`): `watershed` and `marching_squares` on a simulated field of touching cells -- markers, mask, labels as ROIs, iso-contour outlines, connectivity 1 vs 2.
- `examples/miscellaneous/plot_richardson_lucy_deconvolution.py` (+ `.ipynb`): `richardson_lucy_2d` on a simulated blurred, Poisson-noised image -- the iteration count as the regularisation (error-vs-truth minimum), `wiener_deconvolve_2d` for comparison, and the list-mode `richardson_lucy_events_2d` on photon coordinates.
- `examples/single_molecule/plot_burst_feature_clustering.py` (+ `.ipynb`): `kmeans` (caller-owned uniforms) and `hdbscan` (the whole pipeline in one call, plus membership strengths and the leaf policy) on a simulated burst table with two FRET populations and noise.
- `examples/single_molecule/plot_kalman_burst_detection.py` (+ `.ipynb`): `kalman_filter` on a simulated two-channel count trace -- filtered background rate, Mahalanobis distance as burst score, and `TTTR.burst_search_kalman` on the same photons.
- `examples/single_molecule/plot_hmm_lattice_two_state.py` (+ `.ipynb`): `hmm_forward_log`, `hmm_backward_posteriors_xi`, `hmm_viterbi_log` on a simulated two-state Poisson trace -- the caller builds `log_frameprob`, the lattice returns log-likelihood, posteriors, xi sums (one M-step shown) and the Viterbi path.

## Dependencies

- `util` (for CPU feature detection, verbose output)

No Eigen, no autodiff, and no other external numerics. `Mat.h` and `GradVec.h`
between them removed the last two Eigen consumers, and `Dual.h` removed the
vendored autodiff package; see below and `benchmarks/bench_mat.cpp`.
`Dual.h`, `GradVec.h` and `LatticeDiffusion.h` have no dependency at all, not
even on the rest of this module: that is the condition for imp.bff to vendor
them (see below).

## Why a separate module?

Previously these files lived in `util`, which meant every module that needed `Verbose.h` also transitively pulled the matrix library. The split separates "stuff that does math" from "stuff that does plumbing" (logging, progress, byte order, bit ops).

## `Dual.h` + `GradVec.h` — vectorized forward-mode AD

Forward-mode automatic differentiation carries one derivative alongside each
value. Seed the derivative with an N-vector instead — `e_j` in slot `j` — and a
single evaluation of the objective propagates all N partials at once. That is
what makes forward mode cheaper than the 2N objective evaluations a central
difference costs. `Dual<G>` is the number; `GradVec<N>` is what it carries.

**`Dual.h` replaced autodiff.** The vendored package was ~10k lines — forward
dual, forward real, reverse var, four Eigen bridges, Taylor series — of which
the library used one class template and two elementary functions, and it only
worked at all because an undocumented `NumberTraits` hook let a vector sit in a
slot the documentation describes as a scalar. `Dual.h` is ~200 lines with no
hook: the carrier is a template parameter because that is the point of the
class. The conversion was checked against autodiff as an A/B before autodiff was
deleted — see the log entry — and the replacement came out marginally *more*
accurate against a long-double reference and faster wherever the parameter count
is large enough to matter.

`GradVec`'s operator set is deliberately not general-purpose: it is exactly what
`Dual<G>` calls on its `grad` member. Two details are load-bearing:

* **`operator/=` divides; it does not multiply by a reciprocal.** `x / s` and
  `x * (1/s)` differ in the last place, and the scalar `Dual<double>` — the
  reference the vectorized path is tested against — divides. The shortcut bought
  nothing and cost exact agreement.
* **`scalar * grad` returns a proxy, not a vector.** `Dual` never uses that
  product alone; every occurrence is immediately accumulated (`grad += val *
  aux` in the product rule, `grad -= val * other.grad` in the quotient rule).
  Returning a `GradVec` would materialise an N-double temporary and then run a
  second loop over it. `ScaledGradVec` lets the multiply and the accumulate fuse
  into one pass — the one part of Eigen's expression-template machinery that
  matters here. It also restored bitwise agreement with the scalar reference,
  because the fused form contracts to the same FMA the scalar path does.

**This replaced Eigen.** `Eigen::Array<double, N, 1>` was the last use of Eigen
in tttrlib, and it made a header-only third-party package a hard `REQUIRED` of
the entire build — CI installs on four platforms, a vcpkg port on Windows, a
Homebrew keg and a `dnf` package in the wheel builds — for one struct member in
one file. Measured head to head on the localization objective at its real
free-parameter counts (`benchmarks/bench_gradvec.cpp`), `GradVec` is at parity
at N=9 and 13–16% slower at N=6 and N=12. That is a real cost and it is
recorded rather than rounded away; it is also small against the 3.95–5.44× that
AD wins over central differences in the first place. Numbers and method are in
[`PERF.md`](../../PERF.md).

The two headers know nothing about each other beyond that operator list, which
is what lets `benchmarks/bench_gradvec.cpp` keep an Eigen column (via a
`DualGradTraits` specialization, because `Eigen::Array<double, N, 1>(0.0)` reads
its argument as a size) without the library depending on Eigen.

`test/cpp/test_ad_gradient.cpp` checks every operator of both against
hand-written derivatives, then differentiates the localization objective four
ways — vectorized dual, scalar dual, long-double dual, central differences — and
requires agreement. The layering matters because the failure mode here is
silent: a sign, an aliasing bug in `*=`, a missing term in the product rule
compiles, runs, and converges to the wrong place.

## Neural networks live in IMP.bff

The feed-forward network (`NeuralNet`, with its header-only core MlpCore.h) and
the HMM surrogate built on it moved to IMP.bff, as `IMP.bff.NeuralNet` and
`IMP.bff.HmmSurrogate`. tttrlib is ML-free: learned models and neural networks
live in imp.bff even when their inputs are photons. The forward-mode AD
headers `Dual.h` and `GradVec.h` stay here; imp.bff vendors them verbatim.

## `LatticeDiffusion.h` — a differentiable field solver, shared with imp.bff

The field-solver half of the "learned physics" toolkit whose network half lives
in imp.bff. imp.bff's
dye-quenching field model is `dp/dt = ∇·(D∇p) − kp` on the accessible-volume
lattice, and calibrating it — or a network that parametrises `D(r)`, `k(r)` —
needs `dL/dD`, `dL/dk` for every voxel. Finite differences cost one solve per
parameter; this header's `lattice_propagate_adjoint` costs about four forwards
for all of them: the sweep is linear in the density (`p_{n+1} = A p_n`), so the
adjoint density obeys `p̄_n = Aᵀ p̄_{n+1}` — the transposed 7-point stencil run
backwards — and the parameter gradients are local products of forward state
and adjoint at each step. Written as a gather (each output voxel owned by one
iteration), templated on the flux form, √n-checkpointed with segment re-run.
Measured 4.4× one forward on 41³ (imp.bff `okf/validation/diffusion_adjoint.md`:
one checkpointed forward, one re-run, a memory-bound reverse sweep at ~2.5×;
a tabulated-stencil variant was slower). Validated by the dot-product identity
against the forward (`test/cpp/test_lattice_diffusion.cpp`, 1e-8–1e-12).

Why here and not only in imp.bff: it is a numerical kernel with no notion of a
dye, the same family as the 3-D deconvolution and the HMM lattice already in
this module, and imp.bff's rule (header vendored, tttrlib the source) applies
to it verbatim. imp.bff's `src/DiffusionSolver.cpp`
is a thin IMP-facing wrapper over the copy; `test/test_vendored_headers.py`
there fails when the copies diverge.

## Validation status

Every header in this module is A/B-tested against an independent reference
implementation (sklearn, scipy, scikit-image, numpy, hmmlearn, filterpy,
Random123 / pcg32 known answers; ChiSurf's Python where the kernel is a port of
it) and carries a `// Validation: A/B-TESTED <date> -- ...` block after its
include guard naming the reference, the metric and the test. The register with
every row, and what the A/B found, is
[`okf/testing/math-kernel-validation.md`](../../okf/testing/math-kernel-validation.md);
the suites are `test/python/misc/test_math_ab_{clustering,imaging,probabilistic,numerics}.py`
(the last one compiles `test/cpp/ab_numerics_harness.cpp` for the unbound C++).
A new kernel is not done until it has a row, a block and a test.

## Correctness and performance

Two things about the solvers are worth knowing before changing them.

**Singularity tests are relative to the matrix scale.** `mat_solve` and
`mat_inverse_inplace` compare the pivot against `eps * max|A|`, not against an
absolute floor. An absolute floor is not a rank test: a rank-1 outer product
with entries around 1e8 leaves pivots at rounding level rather than at zero, is
declared regular, and returns components of size 1e24. Likewise
`mat_lstsq_minnorm`'s `rcond` is relative to `sigma_max`, the way numpy's
`lstsq` defines it — an absolute cutoff deletes every direction of a uniformly
small matrix and returns zero.

**The kernels have their own benchmark and baseline.** A change here moves
the Kalman burst search, the HMMs, Gopich-Szabo and BurstML at
once, and none of their benchmarks would say which kernel did it:

```bash
c++ -std=c++17 -O3 -I modules/math/include \
    benchmarks/bench_linalg.cpp -o benchmarks/bench_linalg
./benchmarks/bench_linalg --write baseline.tsv         # before the change
./benchmarks/bench_linalg --check baseline.tsv         # after it
```

Properties (residual, orthogonality, minimum norm, rank detection,
reconstruction) are checked by `test/cpp/test_mat_linalg.cpp` and
`test/cpp/test_qreigen.cpp`, which build against the include path alone. Numbers
and method are in [`PERF.md`](../../PERF.md).


## Cluster.h — nearest neighbours, and the spanning tree HDBSCAN is built on

`Cluster.h` is a k-d tree over a row-major `(n_samples x n_features)` table of
doubles, plus the two kernels that density-based clustering spends all of its
time in:

* `core_distances(k)` — the distance from every point to its `k`-th nearest
  neighbour, which is the local density estimate HDBSCAN rests on. The `k`
  neighbours themselves are cached, because the spanning tree below needs an
  upper bound on each point's shortest outgoing edge and a point's own
  neighbours are the tightest one available.
* `mutual_reachability_mst(core, alpha)` — the minimum spanning tree of the
  graph whose edge weight is `max(core_i, core_j, d(i, j))`. Borůvka over the
  tree, `O(n log n)` while the tree prunes.
* `mst_prim(core, alpha)` — the same tree by Prim's algorithm, `O(n^2 d)`, no
  tree and nothing clever. It is kept because it is *obviously* correct, which
  makes it what the Borůvka is checked against: the two must agree edge for
  edge. Nothing dispatches to it.

Both return their edges **sorted in the total order below**, which is what the
linkage downstream requires — it rejects an unsorted edge list rather than
building a plausible, wrong dendrogram from one.

It lives here rather than in an analysis module because none of it knows what a
photon is, and because a k-d tree over a table of doubles is wanted in several
places at once.

### Downstream of the MST: the rest of HDBSCAN

Four calls, because the third of them is *policy* and a caller must be able to
substitute its own:

* `hdbscan_condensed_tree(sources, targets, weights, min_cluster_size)` — union-find
  single linkage over the sorted edge list, condensed into
  `(parent, child, lambda, size)`. `n_samples` is the root and cluster ids run
  upward from it; `lambda` is `1 / merge distance`.
* `hdbscan_select_clusters(parent, child, lambda, size, method, allow_single_cluster,
  cluster_selection_epsilon, max_cluster_size)` — which clusters to keep, as one
  byte per node id. `"eom"` is the excess-of-mass optimisation of Campello,
  Moulavi & Sander (PAKDD 2013, §4); `"leaf"` takes every leaf of the cluster
  tree. The corner cases follow `sklearn.cluster.HDBSCAN` deliberately: it is
  what the A/B test compares against, and matching it is worth more than being
  tidy.
* `hdbscan_label_points(parent, child, is_selected, n_points)` — collapse the
  unselected clusters into their parents and read a root off per point. A point
  left at the root cluster was claimed by nothing; calling that noise is again
  the caller's policy.
* `hdbscan_cluster_stability(parent, child, lambda, size)` — each cluster's
  stability, `sum over its rows of (lambda - lambda_birth) * size`: the mass
  excess of mass optimises, indexed by node id like the selection is. It scales
  with cluster size, so the comparable form is the reference implementation's
  *persistence*, `stability / (points in the cluster * max lambda)`, which
  `tttrlib.hdbscan` returns: how much of the density range a cluster survives.
  It is **not** a purity signal — two overlapping populations are one density
  mode and persist as one, which is why excess of mass merges them, and in
  simulation the merged mixture outscored the pure population. Whether a cluster
  is one population or two is answered by its *cluster children* in the
  condensed tree, not by this.
* `hdbscan_membership_strengths(parent, child, lambda, roots)` — how firmly each
  point sits in the cluster it landed in, `lambda_point / lambda_death` clamped
  to one. This is scikit-learn's `probabilities_`, and it is what one thresholds
  to drop the points at a cluster's edge.

Python has `tttrlib.hdbscan(x, min_cluster_size, ...)`, which is those four plus
the MST and the label numbering — the five lines every caller would otherwise
write. It returns `(labels, probabilities, persistence)`. Mind which of the last
two is which: `probabilities` ranks points *within* a cluster (every cluster
reaches one, however diffuse) and `persistence` compares clusters. The kernels stay separate because a
caller with its own selection rule has to be able to step in between them; that
they are separate is not a reason for the standard policies to be missing.

### The edge order is part of the contract

Read the header comment before changing `edge_less`. Mutual-reachability weights
tie constantly — whenever the maximum is a *core* distance, every edge that core
distance dominates carries the same weight — so the minimum spanning tree is not
unique, and Borůvka and Prim pick different ones. That changes the dendrogram
built from it and with it the cluster count. The order is therefore **total**:
by weight, then by the sorted endpoint pair. Under a total edge order the MST is
unique and every correct algorithm returns the same one.

The second half of the guarantee is how `Cluster.cpp` is compiled: without fused
multiply-adds, by `#pragma STDC FP_CONTRACT OFF` and, for GCC, which ignores it,
by `-ffp-contract=off` in `CMakeLists.txt`. A fused multiply-add changes the last place of a distance,
which is enough to break a tie the other way. Callers keep their own
implementation of the same algorithm for environments without this library, and
the two must agree bit for bit.


### Two things that were tried and are not here

Both were implemented against the reference implementation, measured, and
removed; the measurements are the reason, so they are written down rather than
left for someone to re-derive.

* **A dual-tree traversal**, which prunes the query side of the search as well
  as the reference side and is what keeps the reference implementation fast in
  high dimensions. It is correct and it is *slower here*, at every dimension
  measured, for a reason that has nothing to do with the traversal: the
  candidate edges are shared mutable state across one recursion, so it runs on
  one core, while the per-point search threads over points and uses eight.
* **A free first Borůvka round from the neighbour list.** For a point `i` every
  edge weighs at least `core[i]`, so a neighbour at least as dense gives an edge
  of exactly that weight with no search. Fast, correct as a spanning tree, and
  it produced a *different* one from Prim's — which this module may not do.

### The comparison happens in distance space, and that is not cosmetic

Both kernels compare a candidate edge by computing `sqrt(acc)` and testing the
weight, rather than testing the accumulated `acc` against a squared threshold.
The squared form is the faster one and it was written first. It is wrong at
exactly the values this module has to get right: the threshold is derived from
a weight that is *itself* a square root, and `sqrt(x) * sqrt(x)` is not `x`, so
an edge that ties reads as one unit in the last place too far and is skipped.
The tie-break never sees it, and the kernel returns a different — perfectly
valid — minimum spanning tree. That is the failure the whole total-order
apparatus exists to prevent, and it hid for a while because the two kernels
still agreed on most fixtures.


## NdImage.h, Lsap.h, Hierarchy.h -- scipy's image, assignment and clustering code, ported

These exist so that ChiSurf (and anything else) can drop scipy without a
number moving, so they keep scipy's operation order: every filter, the
morphology, labelling, the feature transform, the spline sampler, the
assignment and the dendrogram are compared with scipy 1.18.0 in
`test/python/misc/test_ndimage_parity.py` (74 tests). Shapes, dtypes, labels
and integers must be equal; floating-point values must agree to 1e-12 of the
largest one, and **to the bit** (`TTTRLIB_BIT_EXACT=1`) where both libraries
were compiled with the same contraction of multiply-adds, which is macOS arm64.
The k-d tree distances and the hull area -- an equally correct, differently
ordered sum -- are compared to a few ulp everywhere.

What identity cost, so nobody "simplifies" it away:

- **`FP_CONTRACT ON` in `NdImage.cpp`**, the opposite of `Cluster.cpp`.
  scipy's wheels are compiled with clang's default contraction, so its
  `acc += x * w` is an fma. With contraction off, 162 of the 582 cases in
  the exploratory sweep differed by 1-8 ulp (every Gaussian, correlate,
  spline); with it on, none. (Measured with clang on arm64. GCC ignores the
  pragma and x86-64 wheels of scipy are built without fma, so there the last
  bits differ whatever this file says.)
- **Two boundary schemes.** Line filters extend each line with
  `extend_line` (NI_ExtendLine); footprint filters map each coordinate with
  `map_filter_index` (NI_InitFilterOffsets' switch, its `(int)` casts
  included). They disagree once a pad is longer than the line, as scipy's do.
- **dtype is written pass by pass.** scipy stores each 1-D pass of a
  multi-axis filter in the *output* dtype, so a uint8 image smoothed along two
  axes is truncated twice. The kernels work in double; `tttrlib.ndimage`
  does the casts at the same points, including `CASE_FILTER_OUT_SAFE`'s
  wrap of negatives into unsigned types for N-D filters.
- **Order is part of the answer.** Labels are numbered by each component's
  first pixel in a C-order scan (what scipy's merge-table compaction yields);
  the Voronoi feature transform keeps scipy's tie-break; `linkage` keeps the
  nearest-neighbour chain's "prefer the previous element" rule, the stable
  sort and the union-find relabelling; `linear_sum_assignment` keeps the
  reversed `remaining` fill and the prefer-a-free-column tie.
- **The Gaussian kernel is built in Python**, with numpy, exactly as scipy
  builds it, because its normalising sum is numpy's pairwise sum. The C++
  `gaussian_kernel1d` exists for C++ callers and is ulp-close, not identical.

Measured against scipy (Apple M-series, best of 5, single thread both sides):

| case | scipy | tttrlib | ratio |
|---|---:|---:|---:|
| gaussian 512^2, s=2 | 3.26 ms | 3.67 ms | 1.13 |
| gaussian 64x128x128, s=1.5 | 26.3 ms | 41.3 ms | 1.57 |
| uniform 512^2, size 5 | 3.15 ms | 4.45 ms | 1.41 |
| median 512^2, size 3 / 5 | 27.6 / 94.1 ms | 38.7 / 97.4 ms | 1.40 / 1.04 |
| maximum, cross footprint, 512^2 | 1.55 ms | 1.67 ms | 1.07 |
| convolve 512^2, 5x5 | 4.77 ms | 4.17 ms | 0.87 |
| label 512^2 | 1.55 ms | 2.59 ms | 1.67 |
| binary_dilation, 3 iterations | 5.68 ms | 11.9 ms | 2.09 |
| binary_fill_holes 512^2 | 9.15 ms | 16.9 ms | 1.84 |
| distance_transform_edt + indices | 13.2 ms | 14.9 ms | 1.13 |
| map_coordinates o3, 62.5k points | 9.36 ms | 8.06 ms | 0.86 |
| shift o3 512^2 | 22.1 ms | 17.4 ms | 0.79 |
| linear_sum_assignment 300x300 | 2.24 ms | 2.23 ms | 1.00 |
| linkage average, n=1500 | 14.7 ms | 12.3 ms | 0.83 |
| k-d tree build + 4-NN, n=20k | 20.3 ms | 20.1 ms | 0.99 |

The slow rows are the morphology (a per-pixel structure walk where scipy
keeps a coordinate list of the border) and the line filters along a strided
axis of a large volume (scipy buffers many lines at once, the port copies one).
Neither is on a hot path today; both are where to look first if one becomes so.

## Deconvolution.h — undoing a known blur

`richardson_lucy` is the Poisson maximum-likelihood restoration: the fixed-point
iteration that divides the measurement by the reblurred estimate and pushes the
ratio back through the point spread function. It belongs in a photon library
because its noise model is the one photon counting actually obeys, and because
the estimate stays non-negative and flux-conserving by construction — neither of
which a linear filter can promise. `wiener_deconvolve` is the linear
Gaussian-noise alternative, one transform pair and a single knob.

Three implementation points carry the whole thing:

* **The PSF is transformed once.** Each iteration needs two convolutions with
  it, so a spatial implementation costs `O(iterations x pixels x psf_pixels)` —
  minutes on a stack. Transforming the kernel once makes every iteration four
  transforms of the padded image, `O(iterations x n log n)`, independent of how
  big the PSF is.
* **The padding is correctness, not speed.** An FFT convolution is circular, so
  without padding to at least `n + m - 1` per axis the top of the image bleeds
  into the bottom. The padded extent is then rounded up to a 5-smooth length,
  which is free (the extra region is zeros either way) and avoids Bluestein.
* **The "same" crop offset is `(m - 1) / 2` per axis.** That single expression is
  the compatibility surface with every other implementation: get it wrong by one
  and the output is the right image shifted by a pixel, which looks entirely
  plausible and is caught by exactly one test.

Biggs-Andrews acceleration is available and **off by default**, for a measured
reason: it walks the same path with larger steps, so thirty accelerated
iterations land where four hundred plain ones do. That reaches the optimum in
about five iterations instead of twenty — and sails past it just as fast, which
matters because in Richardson-Lucy the iteration count *is* the regularisation.
