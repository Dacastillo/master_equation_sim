/**
 * @file main.cpp
 * @brief Standalone demonstration of Lindblad master equation solver
 * 
 * This file provides a standalone demonstration without pybind11.
 * Compile with:
 *   g++ -O3 -march=native -std=c++17 -I/usr/include/eigen3 main.cpp -o main
 * 
 * Or with OpenBLAS:
 *   g++ -O3 -march=native -std=c++17 -I/usr/include/eigen3 main.cpp -lopenblas -o main
 */

#include <iostream>
#include <iomanip>
#include <chrono>
#include "lindblad.hpp"

using namespace Lindblad;
using Clock = std::chrono::high_resolution_clock;

int main() {
    std::cout << "============================================================" << std::endl;
    std::cout << "Lindblad Master Equation Solver - Demonstration" << std::endl;
    std::cout << "============================================================" << std::endl;
    
    // Parameters
    double Omega = 1.0;   // Rabi frequency (normalized units)
    double gamma0 = 0.5;  // Spontaneous emission rate
    double delta = Omega; // Detuning
    
    // Setup TLS operators
    CMat s11, s22, sp, sm, sz, sx;
    setup_tls_operators(s11, s22, sp, sm, sz, sx);
    
    std::cout << "\n[1] Two-Level System Operators" << std::endl;
    std::cout << "    σ_z = " << std::endl << sz << std::endl;
    std::cout << "    σ_x = " << std::endl << sx << std::endl;
    
    // Build Hamiltonian
    CMat Hs = build_hamiltonian(delta, Omega, sz, sx);
    std::cout << "\n[2] Hamiltonian (δ = " << delta << ", Ω = " << Omega << ")" << std::endl;
    std::cout << "    H = " << std::endl << Hs << std::endl;
    
    // Build Liouvillian
    CMat L = build_liouvillian(Hs, sm, sp, gamma0, 0.0);
    std::cout << "\n[3] Liouvillian Superoperator (γ = " << gamma0 << ", N_th = 0)" << std::endl;
    std::cout << "    L (real part):" << std::endl;
    std::cout << "    " << L.real() << std::endl;
    
    // Steady state
    auto start = Clock::now();
    CMat rho_ss = steady_state(L, 2);
    auto end = Clock::now();
    double t_ss = std::chrono::duration<double>(end - start).count();
    
    std::cout << "\n[4] Steady-State Solution (computed in " << t_ss * 1e6 << " μs)" << std::endl;
    std::cout << "    ρ_ss = " << std::endl << rho_ss << std::endl;
    std::cout << "    Tr(ρ) = " << rho_ss.trace().real() << std::endl;
    std::cout << "    ρ_ee = " << (s11 * rho_ss).trace().real() << std::endl;
    
    // Time evolution
    CMat rho0 = s22; // Start in ground state |g⟩⟨g|
    double t0 = 0, tf = 50.0 / Omega;
    int Nt = 500;
    
    start = Clock::now();
    std::vector<CMat> rho_t = time_evolution_rk4(L, rho0, t0, tf, Nt);
    end = Clock::now();
    double t_ev = std::chrono::duration<double>(end - start).count();
    
    std::cout << "\n[5] Time Evolution (" << Nt << " steps, " << t_ev * 1e3 << " ms)" << std::endl;
    std::cout << "    Initial ρ_ee = " << (s11 * rho_t.front()).trace().real() << std::endl;
    std::cout << "    Final ρ_ee   = " << (s11 * rho_t.back()).trace().real() << std::endl;
    std::cout << "    (Expected: 0 → " << (s11 * rho_ss).trace().real() << ")" << std::endl;
    
    // Doppler-averaged spectrum
    double sigmaD = Omega;
    int Nd = 100, ND = 50;
    
    start = Clock::now();
    auto [delta_list, n_ss] = compute_doppler_spectrum(Omega, gamma0, sigmaD, Nd, ND);
    end = Clock::now();
    double t_dop = std::chrono::duration<double>(end - start).count();
    
    std::cout << "\n[6] Doppler-Averaged Spectrum (" << Nd << "×" << ND << " = " << Nd*ND << " solves, " << t_dop << " s)" << std::endl;
    std::cout << "    Detuning range: [" << delta_list.front() << ", " << delta_list.back() << "]" << std::endl;
    std::cout << "    Sample values:" << std::endl;
    for (int i = 0; i < 5; i++) {
        int idx = i * (Nd / 5);
        std::cout << "      δ = " << std::setw(6) << delta_list[idx] 
                  << " → ρ_ee = " << std::setw(6) << n_ss[idx] << std::endl;
    }
    
    std::cout << "\n============================================================" << std::endl;
    std::cout << "Demonstration complete!" << std::endl;
    std::cout << "============================================================" << std::endl;
    
    return 0;
}
