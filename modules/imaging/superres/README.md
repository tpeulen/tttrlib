# `imaging/superres` — Super-Resolution Microscopy

Super-resolution reconstruction from photon streams and array detectors (eSRRF, SOFI, image scanning microscopy).

## Contents

- **`CLSMSuperRes.h` / `CLSMSuperRes.cpp`**: Spatial grid pixel binning for super-resolution image reconstruction (eSRRF, SOFI, ISM photon reassignment), plus the array-detector (ISM) kernels ported from VicidominiLab's BrightEyes-ISM and s2ISM: `shift_vectors` / `apr_reconstruction` (adaptive pixel reassignment), `focus_reconstruction` (focus-ISM in/out-of-focus split), `s2ism_reconstruction` (joint super-resolution + sectioning), `sofism_reconstruction`, FRC, detector lattices and PSF models.

## Validation and speed against the upstream code

The ISM kernels are written from the papers: pixel reassignment (Sheppard et
al. 2013; Castello et al. 2019), focus-ISM (Tortarolo et al. 2022), s2ISM
(Zunino et al. 2025) and the Fourier ring correlation (van Heel, Schatz 2005).
`test/python/clsm/test_ism_known_answers.py` tests them on data with known
answers.

`max_iter` of s2ISM is the number of updates. `apr_reconstruction` shifts the
images periodically; focus-ISM keeps a zero-padded margin of a few times the
shift, and the half-frame padded `subpixel_shift` remains for the eSRRF/SOFISM
paths, where wrapped tails would be read as structure. Per-element
work runs in OpenMP.

## Dependencies

- Depends on `imaging/clsm`, `core`, `math`, `util`.
- No third-party dependencies. The module's `CMakeLists.txt` previously declared
  `tttrlib::eigen` and `tttrlib::autodiff` while including neither; both targets
  are gone, and so are the packages behind them. Its dense arithmetic is `simd_scale`/`simd_add` from `Mat.h` and its
  randomness is `Random.h`, both in `math`.
