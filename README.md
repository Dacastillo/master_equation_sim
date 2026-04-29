# Lindblad Master Equation Simulator

> C++ implementation of the Lindblad master equation for two-level quantum systems, with optional Python bindings.

---

## Overview

This project provides a clean, well-documented implementation of the Lindblad master equation solver for two-level systems (TLS). It's designed for atomic physics simulations, particularly saturation absorption spectroscopy (SAS).

## Features

- **Header-only C++ library** - Easy to integrate into existing projects
- **No external dependencies** (except Eigen3)
- **Python bindings** (optional, via pybind11)
- **Well-documented** with physics explanations
- **Benchmark-ready** for performance comparison

## Installation

### Prerequisites

- C++17 compiler
- [Eigen3](http://eigen.tuxfamily.org/) library

```bash
# Ubuntu/Debian
sudo apt install libeigen3-dev

# macOS
brew install eigen

# Or download from http://eigen.tuxfamily.org/
```

### Build

```bash
mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
make
```

## Quick Start

### Demo Application

Run the basic demo:

```bash
./lindblad_demo
```

### Example: Absorption Spectrum

Compute the absorption spectrum of a two-level atom:

```bash
# Compile the example
cd master_equation_sim
g++ -O3 -march=native -std=c++17 -I. examples/absorption_spectrum.cpp -o absorption_spectrum

# Run
./absorption_spectrum
```

This will:
1. Compute steady-state populations for 100 detuning points
2. Compare with analytical solution
3. Apply Doppler averaging over 161 velocity classes
4. Save results to `absorption_data.csv`

### Plot the Results

```bash
# Generate plots (requires matplotlib)
pip install matplotlib
python3 examples/plot_results.py
```

This creates `absorption_spectrum.png` with:
- Panel 1: Numerical vs analytical solution
- Panel 2: Effect of Doppler broadening

## Usage

### C++

```cpp
#include "lindblad.hpp"

using namespace Lindblad;

// Parameters
double Omega = 1.0;   // Rabi frequency
double gamma0 = 0.5;  // Decay rate
double delta = 0.0;   // Detuning

// Setup
CMat s11, s22, sp, sm, sz, sx;
setup_tls_operators(s11, s22, sp, sm, sz, sx);

// Hamiltonian
CMat Hs = build_hamiltonian(delta, Omega, sz, sx);

// Liouvillian
CMat L = build_liouvillian(Hs, sm, sp, gamma0, 0.0);

// Steady state
CMat rho_ss = steady_state(L, 2);

// Time evolution
std::vector<CMat> rho_t = time_evolution_rk4(L, rho0, t0, tf, Nt);
```

### Python

```python
import lindblad_python as lindblad

# Same interface as C++ version
s11, s22, sp, sm, sz, sx = lindblad.setup_tls_operators()
Hs = lindblad.build_hamiltonian(delta, Omega, sz, sx)
L = lindblad.build_liouvillian(Hs, sm, sp, gamma0)
rho_ss = lindblad.steady_state(L, 2)

# Or use high-level function
delta_list, n_ss = lindblad.compute_doppler_spectrum(Omega, gamma0, sigmaD)
```

## Physics

### Master Equation

For an open quantum system, the Lindblad master equation is:

$$\frac{d\rho}{dt} = -\frac{i}{\hbar}[H, \rho] + \mathcal{D}[\rho]$$

where the dissipator is:

$$\mathcal{D}[\rho] = \gamma \left( \sigma_- \rho \sigma_+ - \frac{1}{2}\{\sigma_+\sigma_-, \rho\} \right)$$

### Rotating Frame Hamiltonian

For a two-level system driven by a laser:

$$H = -\frac{\delta}{2}\sigma_z - \frac{\Omega}{2}\sigma_x$$

where $\delta = \omega_L - \omega_0$ is the detuning and $\Omega$ is the Rabi frequency.

### Vectorization

The matrix equation is converted to a linear system using the Kronecker product:

$$\frac{d}{dt}\text{vec}(\rho) = L \cdot \text{vec}(\rho)$$

where $L$ is the Liouvillian superoperator.

## Performance

Typical benchmark (500 detuning × 161 velocity classes):

| Implementation | Time |
|---------------|------|
| C++ (this)    | ~0.2s |
| Python/numpy  | ~15s  |
| MATLAB        | ~10-20s |

Speedup: **~70x** over Python implementation.

## Project Structure

```
master_equation_sim/
├── CMakeLists.txt           # Build configuration
├── README.md                # This file
├── LICENSE                  # MIT License
├── src/
│   ├── lindblad.hpp        # Main library (header-only)
│   └── main.cpp           # Demo application
├── examples/
│   └── absorption_spectrum.cpp  # Example: absorption spectrum
└── docs/
    └── physics.md          # Physics background
```

## Building Examples

### Basic Demo

```bash
cd master_equation_sim
mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
make
./lindblad_demo
```

### Absorption Spectrum Example

```bash
# Direct compilation (no CMake needed)
cd master_equation_sim
g++ -O3 -march=native -std=c++17 -I. examples/absorption_spectrum.cpp -o absorption_spectrum
./absorption_spectrum
```

This produces:
- Console output with computed values
- `absorption_data.csv` file with results

## References

1. Steck, D. A. "Rubidium 87 D Line Data" (2001)
2. Carmichael, H. J. "Statistical Methods in Quantum Optics" (1999)
3. Breuer, H.-P. & Petruccione, F. "The Theory of Open Quantum Systems" (2002)

## License

MIT License - see LICENSE file for details.
