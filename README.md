# MPS 1D Quantum Ising Simulator (C++17 / Eigen)

[![C++](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus&logoColor=white)](https://isocpp.org/)
[![Eigen](https://img.shields.io/badge/Linear%20Algebra-Eigen%203.4-informational)](https://eigen.tuxfamily.org/)
[![Python](https://img.shields.io/badge/Plotting-Matplotlib%20%7C%20Pandas-3776AB?logo=python&logoColor=white)](https://matplotlib.org/)
[![License](https://img.shields.io/badge/Status-Research%20Prototype-2ea44f)](results/ising_benchmark.csv)

Custom **Matrix Product States (MPS)** engine in C++17 for simulating 1D quantum spin chains with **SVD-based bond truncation**, **von Neumann entanglement entropy** tracking, and **runtime/accuracy diagnostics** on the transverse-field Ising model.

## Key Results

- **Bell-state entanglement invariant:** `S = 0.693147` (matching `ln(2)`), with `<Z_0> = 0.000000`[cite: 5].
- **Sub-exponential scaling up to `N = 20` (`chi_max = 16`, 15 Trotter steps):** wall-clock runtime spans `2.73 ms` (`N = 6`) to `484.50 ms` (`N = 20`), diverging sharply from `2^N` statevector growth after `N = 12`[cite: 5, 7].
- **Bond-dimension convergence (`N = 20`):** increasing `chi_max` across `4 -> 8 -> 16 -> 32` reduces maximum SVD truncation error by nearly two orders of magnitude (from `~1.6e-2` down to `~1.0e-4`)[cite: 6, 7].
- **Mid-chain entanglement saturation:** at `chi_max = 16`, half-chain entropy rises from `1.0043` (`N = 6`) to `1.0918` (`N = 20`), with peak truncation error `7.77e-04`[cite: 5, 7].

## Visual Diagnostics

| Runtime Scaling, Entropy & Truncation (`chi_max = 16`) | Truncation Convergence vs `chi_max` (`N = 20`) |
| :---: | :---: |
| ![Benchmark Summary](results/benchmark_summary.png) | ![Chi Convergence](results/chi_convergence.png) |

## Architecture & Methods

- **MPS Representation (`include/mps.hpp`, `src/mps.cpp`):** Stores each site tensor as two complex `Eigen::MatrixXcd` blocks (`s in {0, 1}`), tracks Schmidt spectra per bond, and evaluates `<Z_q>` via transfer-matrix contraction[cite: 1, 8].
- **SVD Truncation & Normalization:** Contracts adjacent sites `(q, q+1)` under a two-qubit gate, computes thin SVD via `Eigen::JacobiSVD`, records the discarded singular-value norm (`sqrt(sum_{i >= k} s_i^2)`), normalizes retained weights, and splits `sqrt(S)` symmetrically for entropy diagnostics.
- **Gate Set (`include/gates.hpp`):** Header-only unitary builders for `H`, `RX(theta)`, `RZ(theta)`, `CNOT`, and `RZZ(theta)`[cite: 1, 8].
- **Benchmark Driver (`src/main.cpp`):** Runs a second-order/staggered even-odd Trotterized transverse-field Ising evolution (`J = 1.0`, `h = 1.0`, `dt = 0.1`, `15` steps) across `N in {6, 8, 10, 12, 16, 20}` and a bond-dimension scan `chi_max in {4, 8, 16, 32}` at `N = 20`[cite: 5, 6, 8].

## Repository Layout

```text
mps-ising-cpp/
├── include/
│   ├── gates.hpp                 # 1- and 2-qubit unitary gate constructors
│   └── mps.hpp                   # MPS class interface & SVD truncation API
├── src/
│   ├── main.cpp                  # Bell test, Ising scaling & chi scan CLI
│   └── mps.cpp                   # Tensor contraction, SVD, entropy & <Z_q>
├── scripts/
│   └── plot_results.py           # Publication-style scaling & convergence plots
└── results/
    ├── ising_benchmark.csv       # Runtime, mid-chain entropy & error vs N
    ├── chi_scan.csv              # Truncation & runtime scan vs chi_max (N=20)
    ├── benchmark_summary.png     # 2-panel runtime & entanglement figure
    └── chi_convergence.png       # Log-log SVD truncation error vs chi_max
```

## Build & Reproduction

Place the header-only `Eigen/` directory under `third_party/Eigen/` (ignored by Git; verify `third_party/Eigen/Dense` exists)[cite: 1, 4, 8].

```powershell
g++ -O3 -std=c++17 -Iinclude -Ithird_party src/main.cpp src/mps.cpp -o mps_sim.exe
.\mps_sim.exe
python scripts/plot_results.py
```

## Scope & Limitations

- **Symmetric split vs canonical form:** The current engine uses a symmetric `sqrt(S)` split after each two-qubit update rather than maintaining strict left/right canonical gauges or TEBD/TDVP bond-environment updates, which is suitable for small-to-moderate Trotter depths but approximates full canonical orthogonality.
- **Trotter & finite-`chi` bias:** Reported truncation errors measure per-gate singular-value discard norms; they do not include first-order/even-odd Trotterization error or exact statevector cross-checks at larger `N`.
- **Single-thread CPU execution:** Benchmarks reflect unparallelized `g++ -O3` runs on a single Windows workstation without OpenMP/SIMD tuning.
