# Black Saturn GR / SDL3

C++17 / SDL3 simulator of massive-particle and photon geodesics in the exact stationary five-dimensional Black Saturn metric of Elvang and Figueras (2007). Version 2.0 replaces the earlier Newtonian approximation with general relativity. The complete implementation, integrator, scenarios, tests and embedded glyphs are in main.cpp.

## Build and run

Requires CMake 3.24+, a C++17 compiler and SDL3 3.2+. CMake uses an installed SDL3 SDK or downloads the pinned SDL3 3.4.22 source archive with SHA-256 verification.

Linux / macOS:

~~~sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
./build/black_saturn
~~~

Windows (Visual Studio multi-config):

~~~powershell
cmake -S . -B build
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
.\build\Release\black_saturn.exe
~~~

To use an installed SDK without downloading:

~~~sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DSATURN_FETCH_SDL=OFF -DCMAKE_PREFIX_PATH=/path/to/SDL3
cmake --build build --parallel
~~~

## Scenarios

15 scenarios, 28 reference trajectories.

| Scenario ID | Description |
|---|---|
| stable-torus | Stable toroidal geodesic, constant rho and z, motion in both angles |
| stable-perturbed | Reference orbit and ±1% perturbations in local v_psi |
| unstable-torus | Unstable circular geodesic and ±0.3% perturbations |
| prograde-retrograde | Prograde and retrograde particles |
| frame-dragging | Angular motion with zero L_psi |
| reversed-spin | Opposite direction of source rotation |
| two-horizons | Massive particles approaching both horizons |
| null-deflection | Light deflection |
| null-critical | Nearby photon initial directions with different outcomes |
| null-two-horizons | Photons approaching each horizon |
| negative-energy | Future-directed motion with negative Killing energy in the ergoregion |
| axis-chart-limit | Arrival at a coordinate axis, not a horizon |
| initial-boundary | Initial condition at positive rho cutoff |
| far-field | Far-field flyby |
| relativistic-speed | Initial speeds 0.95c and 0.995c |

## Controls

| Input | Action |
|---|---|
| Click scenario / Left / Right | Select scenario |
| Space / R | Pause or resume / reset |
| . | Single step of 0.02 and pause |
| + / - | Animation speed |
| [ / ] / slider | Initial massive-particle velocity scale or photon energy scale |
| V | Switch projection, including Weyl diagram |
| Q / E | Rotate auxiliary projection in x-w plane |
| Mouse drag / wheel | Rotate / zoom |
| T / G / A | Trails / ergoregion / automatic framing |
| C / F12 | Export CSV / save BMP |
| H / Escape | Help / close |

## Command-line examples

~~~sh
./build/black_saturn --list
./build/black_saturn --self-test
./build/black_saturn --scenario stable-perturbed
./build/black_saturn --headless --scenario unstable-torus --duration 80 --csv unstable.csv
./build/black_saturn --headless --scenario null-critical --duration 40 --csv photons.csv
./build/black_saturn --render-test preview.bmp --scenario stable-perturbed --duration 28
./build/black_saturn --rho 0.36 --z 0.60 --v 0,0,0.3667051179204249,0.7472190644323995
./build/black_saturn --rho 3 --z 0.5 --v -1,0,0.4,0.1 --photon --photon-energy 1
~~~

The local ZAMO velocity components are ordered v_rho,v_z,v_psi,v_phi, in units of c. Massive particles require norm(v)<1; a photon uses a nonzero direction and positive local energy. --q x,y,z,w is an alternative to --rho and --z, but velocity components remain local ZAMO components.

Geometry options: --k1, --k2, --k3, with 0<k3<k2<k1<1; --spin-sign -1 reverses source rotation. --rho-cutoff sets the positive coordinate cutoff; --outer-radius sets the outer domain radius. --initial-scale scales initial massive-particle velocities or photon energies. Changing geometry does not automatically recompute the reference stable orbit. Invalid initial states return exit code 2 in headless mode; invalid command-line arguments return 1.

CSV includes affine/proper time, coordinate time, Weyl coordinates and momenta, auxiliary coordinates, E,Lpsi,Lphi, local speed, normalization residual and status. Interactive export retains the last 25,000 rows across particles.

## Physics and limitations

The exact background is the singly spinning Black Saturn family from 2007, not the doubly spinning extension from 2026. Particles may carry both orbital angular momenta. The code integrates the reduced geodesic Hamiltonian with adaptive Dormand–Prince 5(4) and automatic differentiation of the metric. Frame dragging is a metric effect; no Newtonian force or artificial rotation is added.

Particles are test particles on a fixed vacuum background. There is no backreaction, particle-particle force, merger dynamics or gravitational-wave evolution. Weyl coordinates are singular at rho=0. The simulator stops at a positive cutoff and distinguishes horizon approach from an ordinary axis limit; it does not integrate across a horizon or axis. Exiting a finite domain does not prove escape to infinity. Screen distances in the auxiliary 4D projection are not proper distances, and equal animation parameters are not equal coordinate times.

See [MODEL.md](MODEL.md), [METRIC-DETAILS.md](METRIC-DETAILS.md) and [VALIDATION.md](VALIDATION.md). Prior validation results are recorded in [TEST-RESULTS.txt](TEST-RESULTS.txt). Linux software rendering and event handling were tested; Windows x64 was cross-compiled but not executed on Windows. The embedded DejaVu glyph license is in [FONT-LICENSE.txt](FONT-LICENSE.txt).

## Reference

H. Elvang and P. Figueras, [Black Saturn](https://arxiv.org/abs/hep-th/0701035), JHEP 05 (2007) 050, [DOI](https://doi.org/10.1088/1126-6708/2007/05/050).
