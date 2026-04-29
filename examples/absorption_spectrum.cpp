/**
 * @file absorption_spectrum.cpp
 * @brief Example: Compute absorption spectrum for a two-level atom
 * 
 * This example demonstrates how to use the Lindblad solver to compute
 * the absorption spectrum of a two-level atom, including:
 * - Steady-state computation for various detunings
 * - Doppler averaging over velocity distribution
 * - Comparison with analytical results
 * 
 * Compile:
 *   g++ -O3 -march=native -std=c++17 -I../src ../examples/absorption_spectrum.cpp -o absorption_spectrum
 * 
 * Run:
 *   ./absorption_spectrum
 */

#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <cmath>
#include "../src/lindblad.hpp"

using namespace Lindblad;

// Analytical solution for steady-state excited state population
double analytical_population(double delta, double Omega, double gamma0) {
    double s = (Omega * Omega / 2.0) / (delta * delta + (gamma0 / 2.0) * (gamma0 / 2.0));
    return s / (2.0 * (s + 1.0));
}

int main() {
    std::cout << "============================================================" << std::endl;
    std::cout << "Example: Absorption Spectrum of Two-Level Atom" << std::endl;
    std::cout << "============================================================" << std::endl;
    
    // Physical parameters (normalized units)
    double Omega = 1.0;   // Rabi frequency
    double gamma0 = 0.5;   // Spontaneous emission rate
    double sigmaD = 1.0;   // Doppler width
    
    std::cout << "\nParameters:" << std::endl;
    std::cout << "  Rabi frequency (Omega)    = " << Omega << std::endl;
    std::cout << "  Decay rate (gamma0)      = " << gamma0 << std::endl;
    std::cout << "  Doppler width (sigmaD)    = " << sigmaD << std::endl;
    
    // Setup operators
    CMat s11, s22, sp, sm, sz, sx;
    setup_tls_operators(s11, s22, sp, sm, sz, sx);
    
    // =========================================================================
    // Part 1: Compute steady-state absorption without Doppler
    // =========================================================================
    std::cout << "\n[Part 1] Computing steady-state spectrum (no Doppler)..." << std::endl;
    
    int Nd = 100;
    std::vector<double> delta_list(Nd);
    std::vector<double> rho_ee_numerical(Nd);
    std::vector<double> rho_ee_analytical(Nd);
    
    for (int i = 0; i < Nd; i++) {
        delta_list[i] = -5.0 * Omega + i * (10.0 * Omega / (Nd - 1));
        
        // Build Hamiltonian and Liouvillian
        CMat Hs = build_hamiltonian(delta_list[i], Omega, sz, sx);
        CMat L = build_liouvillian(Hs, sm, sp, gamma0, 0.0);
        
        // Solve steady-state
        CMat rho_ss = steady_state(L, 2);
        
        // Extract excited state population
        rho_ee_numerical[i] = (s11 * rho_ss).trace().real();
        rho_ee_analytical[i] = analytical_population(delta_list[i], Omega, gamma0);
    }
    
    // Compute error
    double max_error = 0.0;
    for (int i = 0; i < Nd; i++) {
        double err = std::abs(rho_ee_numerical[i] - rho_ee_analytical[i]);
        if (err > max_error) max_error = err;
    }
    std::cout << "  Max error vs analytical: " << max_error << std::endl;
    
    // =========================================================================
    // Part 2: Compute Doppler-averaged spectrum
    // =========================================================================
    std::cout << "\n[Part 2] Computing Doppler-averaged spectrum..." << std::endl;
    
    int ND = 161;  // Number of velocity classes
    std::vector<double> rho_ee_doppler(Nd, 0.0);
    
    // Doppler grid
    std::vector<double> DeltaD(ND), PD(ND);
    for (int i = 0; i < ND; i++) {
        DeltaD[i] = -5 * sigmaD + i * (10.0 * sigmaD / (ND - 1));
        PD[i] = std::exp(-DeltaD[i] * DeltaD[i] / (2.0 * sigmaD * sigmaD));
    }
    
    // Normalize
    double pd_sum = 0;
    for (double p : PD) pd_sum += p;
    double dDelta = DeltaD[1] - DeltaD[0];
    for (double& p : PD) p /= pd_sum;
    
    // Average over velocities
    for (int id = 0; id < Nd; id++) {
        double n_local = 0.0;
        for (int iv = 0; iv < ND; iv++) {
            double delta_eff = delta_list[id] - DeltaD[iv];
            CMat Hs = build_hamiltonian(delta_eff, Omega, sz, sx);
            CMat L = build_liouvillian(Hs, sm, sp, gamma0, 0.0);
            CMat rho_ss = steady_state(L, 2);
            n_local += PD[iv] * (s11 * rho_ss).trace().real();
        }
        rho_ee_doppler[id] = n_local * dDelta;
    }
    
    std::cout << "  Done. Sample values:" << std::endl;
    for (int i = 0; i < 5; i++) {
        int idx = i * (Nd / 5);
        std::cout << "    delta = " << std::setw(6) << delta_list[idx] 
                  << " -> rho_ee (no Doppler) = " << std::setw(6) << rho_ee_numerical[idx]
                  << ", rho_ee (Doppler) = " << std::setw(6) << rho_ee_doppler[idx] << std::endl;
    }
    
    // =========================================================================
    // Part 3: Save results to file
    // =========================================================================
    std::cout << "\n[Part 3] Saving results to file..." << std::endl;
    
    std::ofstream out("absorption_data.csv");
    out << "detuning,rho_ee_numerical,rho_ee_analytical,rho_ee_doppler\n";
    for (int i = 0; i < Nd; i++) {
        out << delta_list[i] << ","
            << rho_ee_numerical[i] << ","
            << rho_ee_analytical[i] << ","
            << rho_ee_doppler[i] << "\n";
    }
    out.close();
    
    std::cout << "  Saved to: absorption_data.csv" << std::endl;
    
    // =========================================================================
    // Summary
    // =========================================================================
    std::cout << "\n============================================================" << std::endl;
    std::cout << "Summary:" << std::endl;
    std::cout << "  - Computed " << Nd << " detuning points" << std::endl;
    std::cout << "  - Averaged over " << ND << " velocity classes" << std::endl;
    std::cout << "  - Numerical solution matches analytical within " << max_error << std::endl;
    std::cout << "============================================================" << std::endl;
    
    return 0;
}
