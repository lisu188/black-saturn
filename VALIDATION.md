# Validation

These results were obtained for the original version 2.0 source, SHA-256 48f34324f6cf5dfd4daaf5e35f30f8d944ebe5ee446142766f580304fbe40789. The source was imported byte-for-byte into this repository. Run black_saturn --self-test or CTest to reproduce the in-program checks.

- 10/10 analytical integrator checks: 4+1-dimensional Minkowski timelike and null lines, proper/affine time, exact radial Tangherlini trajectories, local photon speed/blueshift, photon sphere, invalid starts and horizon/axis classification.
- 12/12 metric checks: Lorentz signature, inverse identity, canonical determinant, automatic derivatives versus finite differences, reduced vacuum equations and conformal factor, regular axes, null horizon generators, asymptotic flatness, reversal of spin, ergosurface continuity and axis limits.
- 5/5 scenario checks: 15 scenarios, 28 particles; finite normalized trajectories, expected terminal states, stability and frame dragging, both horizons, photon thresholds, future-directed velocities, independent step-size and tolerance refinement.

Reference maximum normalized mass-shell residual: 4.086623511e-8. Reference refinement difference: 6.47588649372e-11 in the chosen seven-component state norm. These are not universal position-error bounds.

Default geometry: k1=0.8, k2=0.5, k3=0.3, L=1. Default solver relative tolerance 2e-12, absolute tolerance 2e-14, maximum step 0.035, rho cutoff 0.001.

The earlier separate mpmath validation checked the full Ricci tensor and comparison of alternative metric formulations. The very small high-precision Ricci residuals do not imply equivalent floating-point trajectory accuracy.

E, Lpsi and Lphi are fixed by Hamiltonian reduction. Their lack of drift is not an independent test. A stable test-particle orbit does not establish stability of the black-hole configuration itself.

The earlier native Linux software-renderer and SDL dummy-window smoke tests checked keyboard/mouse scene selection, Weyl/ergoregion toggles, single stepping, photon energy scaling, CSV/BMP exports and clean exit. The final source change explicitly rejected rho<=0 before initialization; a targeted CLI test checked that change. Windows x64 was cross-compiled with MinGW-w64 and PE dependencies checked, but not executed on Windows. No physical display/GPU, MSVC or macOS runtime validation was performed.

See TEST-RESULTS.txt for the raw earlier numerical results. These results are not a new CI run on GitHub.
