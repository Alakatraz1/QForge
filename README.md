# QForge

**Zero-Dependency Pure C++20 + Optional NVIDIA CUDA Statevector Quantum Circuit Simulator**

![C++20](https://img.shields.io/badge/C%2B%2B-20%20Zero--Dep-00599C?logo=cplusplus&logoColor=white)
![CUDA](https://img.shields.io/badge/CUDA-Optional%20GPU%20Auto--Detect-76B900?logo=nvidia&logoColor=white)
![Platform](https://img.shields.io/badge/Platform-Linux%20%7C%20Windows%20%7C%20macOS-lightgrey)
![License](https://img.shields.io/badge/License-MIT-blue)

> **1M1B Quantum Computing Virtual Internship — Handbook Project 18 (Extended)**
> Rebuild the linear-algebra engine behind quantum simulators from first principles — zero external libraries (`Eigen`, `Boost`, `Qiskit`, `OpenMP`, `Python` not required), **one-command run on Windows & Linux**, automatic **NVIDIA CUDA GPU** acceleration with seamless **multi-threaded CPU fallback**, and an **offline Interactive Quantum Workbench GUI**.

![QForge Interactive Quantum Workbench](assets/workbench_preview.png)

---

## One-Command Quickstart (`git clone` → Run)

### Linux / macOS
```bash
git clone https://github.com/Alakatraz1/QForge.git
cd QForge
./run.sh
```

### Windows (CMD, PowerShell, or simply double-click `run.bat`)
```bat
git clone https://github.com/Alakatraz1/QForge.git
cd QForge
run.bat
```

Both scripts automatically:
1. Detect an **NVIDIA GPU + CUDA toolkit** (`nvidia-smi` + `nvcc`, with automatic `clang++` native CUDA fallback on GCC 13/14 + CUDA 12.2 toolchains).
2. Fall back cleanly to a **pure C++20 multi-threaded CPU build** (`MSVC`, `MinGW g++`, or `Clang++`) if no GPU is available.
3. Fall back to a **portable prebuilt binary** (`bin/qforge-linux-x64` or `bin/qforge-win-x64.exe`) if no compiler is installed.
4. Run the full verification suite, **7 quantum algorithms**, **multi-run averaged 20-layer scaling benchmarks**, and launch a **localhost Live Engine Lab server** (`http://127.0.0.1:8765/`) so you can run custom circuits, noise sweeps, algorithms, and benchmarks directly on the real compiled C++20/CUDA binary.

---

## Live Engine Lab (Custom Real-Time Testing on C++20 / CUDA)

When launched via `./run.sh` or `run.bat`, QForge starts a **zero-dependency localhost-only (`127.0.0.1`) HTTP/JSON server** (POSIX sockets on Linux/macOS, Winsock2 on Windows) right inside the binary and opens the dashboard with a green **`LIVE`** indicator:

- **Custom OpenQASM 2.0 Runner**: Pick any backend (`Stride MT`, `Stride 1T`, `Kronecker ≤ 11Q`, `CUDA GPU`), cross-verify against a second backend (`F = 1.000000000000`), set shots/seed/Pauli observable, toggle **depolarizing / bit-flip / phase-flip noise**, and inspect the live C++-rendered SVG circuit and results.
- **Custom Algorithm Lab**: Run **Grover** (custom `2–16Q` target), **Bernstein–Vazirani** (custom `2–16`-bit secret), and **17-Qubit Shor `[[9,1,3]]` QEC** (inject any single-qubit `X/Y/Z` error on `q0..q8`) live on CPU or GPU.
- **Live Custom Benchmark**: Run any `n` (`2–24`), `layers` (`1–50`), and `seed` head-to-head across backends with live speedups and exact cross-fidelity.
- **On-Demand Verification**: Re-run the full cross-backend verification suite live with one click.
- **One-Click Bridge from Quantum Workbench**: Click **`Run on Live C++/CUDA →`** to execute any circuit you compose visually on the real compiled binary.

*(Offline `file://` mode still works cleanly — run `./run.sh --serve-only` anytime to reconnect immediately without re-running benchmarks.)*

---

## Interactive Quantum Workbench (100% Offline, Built Into `report/index.html`)

- **Live Circuit Composer (`2–6` qubits, `12` columns)**: `H, X, Y, Z, S, S†, T, T†, √X`, continuous parameterized `Rx/Ry/Rz/P` with real-time angle slider (`-2π` to `+2π`), 2-click entanglers (`CX, CZ, SWAP`), right-click erase, Undo/Clear, and **8 exact scientific presets** (`Bell`, `GHZ-3`, `GHZ-4`, `W-State`, `QFT-3`, `Grover-3`, `Superdense 11`, `Phase Kickback`).
- **Step-Through Debugger**: Scrub column-by-column (`Prev / Next / Play / Reset`) to watch superposition, phase interference, and entanglement evolve live.
- **Per-Qubit Bloch Spheres & Entanglement Entropy**: Live orthographic Bloch vectors `(x, y, z)`, purity `|r|`, and Von Neumann entropy `S(ρ_q)` collapsing to the origin when qubits entangle.
- **Amplitude, Probability & Phase Inspector**: Complex amplitudes `a + bi`, circular phase wheels `∠c_k`, Born-rule **`Run 1,024 Shots`**, and **`Single-Shot Collapse`**.
- **Live Pauli Observable Meter**: Exact `⟨ψ|P|ψ⟩ ∈ [-1, +1]` on a bipolar precision gauge (Qiskit MSB→LSB order).
- **Bidirectional OpenQASM 2.0 Bridge**: Copy, download `circuit.qasm` (feed straight into `./run.sh --qasm circuit.qasm`), or load any QASM snippet directly onto the grid.
- **Obsidian Dark + 1-Click Light (Slide Print) Mode**, interactive hover tooltips on benchmark charts, series toggles, and downloadable standalone SVGs.

---

## Architecture — Three Competing Simulation Backends

| Backend | Complexity | Memory | Details |
| :--- | :--- | :--- | :--- |
| **`KroneckerEngine`** *(CPU)* | O(2²ⁿ) | Dense 2ⁿ × 2ⁿ | Reusable ping-pong buffer Kronecker-product baseline with explicit P₀/P₁ projector decomposition. |
| **`StrideEngine`** *(CPU Default)* | O(2ⁿ) | 16 B × 2ⁿ | Zero-allocation in-place bitwise stride contraction + reusable C++20 `std::thread` pool + Monte Carlo Kraus noise trajectories. |
| **`CudaEngine`** *(NVIDIA GPU)* | O(2ⁿ) VRAM | 16 B × 2ⁿ | Pure CUDA C++ `double2` (`complex128`) kernels for 1Q, MC1Q, SWAP/iSWAP/CSWAP, measurement collapse, and matrix-free Pauli reduction. |

Strict **Qiskit little-endian convention** is enforced everywhere: qubit `q` sits at bit `(i >> q) & 1`, bitstrings print MSB→LSB, and Pauli strings index `str[0]` on qubit `n-1`.

---

## Live Measured Benchmarks (RTX 3050 Laptop GPU + 12-Thread CPU)

*Multi-run averaged 20-layer random parameterized circuits (`Rx/Ry/Rz` + entangling `CX`), `complex128` double precision, zero external libraries. Fidelity `F = 1.000000000000` verified directly across backends through 16 qubits.*

| Qubits (n) | Kronecker C++ | Stride 1T C++ | Stride 12T C++ | CUDA RTX 3050 | State RAM | Ref: Python/NumPy Tensor* |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **2** | 5.3 µs (896 B) | 1.9 µs | 1.9 µs | 114.4 µs | 64 B | — |
| **4** | 83.2 µs (12.5 KB) | 6.6 µs | 6.5 µs | 253.9 µs | 256 B | — |
| **6** | 2.72 ms (194.0 KB) | 25.7 µs | 25.7 µs | 371.7 µs | 1.0 KB | — |
| **8** | 35.83 ms (3.01 MB) | 122.1 µs | 121.1 µs | 659.1 µs | 4.0 KB | — |
| **10** | 1.23 s (48.0 MB) | 586.6 µs | 581.4 µs | 1.11 ms | 16.0 KB | 4.5 ms / 64 KB |
| **12** | Capped† | 2.79 ms | 2.80 ms | **1.34 ms** *(2.1× vs 1T)* | 64.0 KB | 8.2 ms / 256 KB |
| **14** | — | 13.26 ms | 13.02 ms | **2.41 ms** *(5.5× vs 1T)* | 256.0 KB | — |
| **16** | OOM (> 68 GB) | 60.18 ms | **21.23 ms** *(2.8×)* | **8.14 ms** *(7.4× vs 1T)* | 1.00 MB | 65.0 ms / 4.2 MB |
| **18** | — | 278.44 ms | 64.06 ms *(4.3×)* | **32.59 ms** *(8.5× vs 1T)* | 4.00 MB | — |
| **20** | — | 1.27 s | 282.07 ms *(4.5×)* | **138.54 ms** *(9.2× vs 1T)* | 16.0 MB | — |
| **22** | — | 5.85 s | 3.21 s *(1.8×)* | **508.19 ms** *(11.5× vs 1T)* | 64.0 MB | — |
| **24** | — | 25.32 s | 14.07 s *(1.8×)* | **2.12 s** *(12.0× vs 1T)* | 256.0 MB | — |

*\*Reference: 1M1B Quantum Internship Handbook, Project 18 (pp. 85–86) Python/NumPy TensorEngine. At 16 qubits, QForge CUDA is **8.0× faster** with **4.2× less RAM** than Python/NumPy, and at 24 qubits (16.7M complex amplitudes) it is **12.0× faster** than single-threaded C++ and **6.6× faster** than 12-threaded C++.*

*†Dense `KroneckerEngine` n=12 is capped in default `./run.sh` so startup finishes quickly (unbuffered baseline measured 107.1 s / 512.1 MB).*

---

## Verification & Built-In Showcase Highlights

- **50 / 50 Automated Unit & Fidelity Tests PASSED** (zero warnings under `g++` and `clang++` with `-Wall -Wextra -Werror`)
- **Cross-backend fidelity `F = 1.000000000000`** across Kronecker CPU, Stride 1T CPU, Stride 12T CPU, and CUDA GPU (verified directly through 16 qubits)
- **Bell State `|Φ+⟩` & 5-Qubit GHZ**: `<ZZ> = 1.0000`, `<XXXXX> = 1.0000`, Von Neumann entropy `S = 1.0000 bit`
- **Dynamic Quantum Teleportation** (mid-circuit `MEASURE` + classical feed-forward `c_if`): **500 / 500** exact recoveries (`avg F = 1.000000`)
- **12-Bit Bernstein–Vazirani**: Recovers `101101001110` in **1 oracle query** (`P = 100.0000%`)
- **12-Qubit Grover Search (4,096 states)**: Amplifies target `|101010101010⟩` to **`P = 99.9945%`** in **27.65 ms**
- **4-Qubit QFT & QPE**: Exact `QFT† · QFT(|5⟩)` round-trip **`F = 1.000000000000`**, plus spectral sharpening sweep (`t = 3..8` ancillas for θ = 1/8 and θ = 1/3)
- **17-Qubit Shor `[[9,1,3]]` Quantum Error Correction Code**: Recovers **28 / 28** single-qubit error cases (`I` + `X, Y, Z` on all 9 data qubits, `min F = 1.000000000000`) in **2.75 ms / run**
- **Authentic Quantum QEC Sweep**: 400 statevector trajectories/point tracking the exact theoretical curve `3p² − 2p³` with break-even at `p = 50%`
- **OpenQASM 2.0 Interoperability**: Native import/export including exact zero-ancilla `CCCZ`/`CCCX` decomposition (`round-trip F = 1.000000000000`)

---

## CLI Flags

```text
./run.sh [options]    (or run.bat [options] on Windows)
  --all             Run verification, 7 demos, benchmarks & HTML/SVG report (default)
  --verify          Run cross-backend fidelity & Pauli verification suite
  --demo            Run all 7 showcase quantum algorithms
  --bench           Run 20-layer random circuit scaling benchmarks
  --cpu-only        Force pure CPU fallback even when NVIDIA CUDA is available
  --max-qubits N    Max qubits for scaling benchmark (up to 26, VRAM-guarded)
  --shots N         Measurement shots per demo (default: 2048)
  --qasm <file>     Parse and simulate any OpenQASM 2.0 circuit file
  --report-dir DIR  Output directory for HTML/SVG/QASM report (default: report)
  --no-report       Skip writing HTML/SVG report files
  --serve           Start localhost live C++/CUDA testing server after report
  --serve-only      Start live testing server immediately for existing report
  --no-serve        Disable automatic live server launch
  --port N          Preferred localhost port for live server (default: 8765)
  --open-browser    Open default browser to live server URL automatically
  --help            Show usage
```

### Optional Qiskit Cross-Check & CMake Build
```bash
python3 tests/verify_qiskit.py
cmake -B build && cmake --build build --config Release && ctest --test-dir build --output-on-failure
```

---

## Repository Structure

```text
QForge/
├── run.sh / run.bat              # One-command Linux/macOS & Windows launchers
├── CMakeLists.txt                # Standard CMake 3.18+ build (optional CUDA)
├── .github/workflows/build.yml   # CI: GCC, Clang, MSVC & static MinGW builds
├── assets/
│   └── workbench_preview.png     # Interactive Quantum Workbench screenshot
├── include/qforge/               # Pure C++20 core IR, gates & interfaces
├── src/
│   ├── main.cpp                  # CLI & hardware telemetry dashboard
│   ├── kronecker_engine.cpp      # Backend 1: Dense O(2^2n) Kronecker + projectors
│   ├── stride_engine.cpp         # Backend 2: O(2^n) bitwise stride + ThreadPool + noise
│   ├── cuda_backend.cu           # Backend 3: Optional pure CUDA C++ double2 kernels
│   ├── algorithms.cpp            # 7 algorithms, verification & scaling benchmarks
│   ├── live_server.cpp           # Zero-dependency POSIX/Winsock2 live testing server
│   └── visualizer.cpp            # Zero-dependency SVG, Workbench GUI & HTML5 exporter
└── tests/
    ├── test_suite.cpp            # Standalone 50-check unit & fidelity test suite
    └── verify_qiskit.py          # Optional Qiskit Statevector cross-verifier
```

---

## Acknowledgments & License
- Inspired by **1M1B Quantum Computing Virtual Internship Handbook — Project 18** (*Build a Statevector Quantum Circuit Simulator from Scratch*) and extended with multi-threaded C++20 bitwise kernels, NVIDIA CUDA acceleration, dynamic feed-forward circuits, noise trajectories, 17-qubit Shor QEC, OpenQASM 2.0 I/O, and an offline Interactive Quantum Workbench GUI.
- Released under the [MIT License](LICENSE).
