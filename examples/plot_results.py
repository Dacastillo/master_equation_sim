#!/usr/bin/env python3
"""
Plot absorption spectrum results from C++ example.

Run this after running absorption_spectrum:
    ./absorption_spectrum
    python3 plot_results.py
"""

import numpy as np
import matplotlib.pyplot as plt

# Load data
data = np.loadtxt("absorption_data.csv", delimiter=",", skiprows=1)
delta = data[:, 0]
rho_numerical = data[:, 1]
rho_analytical = data[:, 2]
rho_doppler = data[:, 3]

# Create figure
fig, axes = plt.subplots(2, 1, figsize=(10, 8))

# Panel 1: Compare numerical vs analytical
ax1 = axes[0]
ax1.plot(delta, rho_analytical, "b-", linewidth=2, label="Analytical")
ax1.plot(delta, rho_numerical, "r--", linewidth=1.5, alpha=0.7, label="Numerical")
ax1.set_xlabel("Detuning $\delta$ (units of $\Omega$)")
ax1.set_ylabel("Excited state population $\\rho_{ee}$")
ax1.set_title("Steady-State Absorption: Numerical vs Analytical")
ax1.legend()
ax1.grid(True, alpha=0.3)

# Panel 2: With and without Doppler
ax2 = axes[1]
ax2.plot(delta, rho_numerical, "b-", linewidth=1.5, alpha=0.7, label="No Doppler")
ax2.plot(delta, rho_doppler, "r-", linewidth=2, label="With Doppler")
ax2.set_xlabel("Detuning $\delta$ (units of $\Omega$)")
ax2.set_ylabel("Excited state population $\\rho_{ee}$")
ax2.set_title("Effect of Doppler Broadening")
ax2.legend()
ax2.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig("absorption_spectrum.png", dpi=150)
print("Saved: absorption_spectrum.png")

# Also show
plt.show()
