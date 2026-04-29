/**
 * @file lindblad.hpp
 * @brief Lindblad Master Equation Solver for Open Quantum Systems
 * 
 * This header-only library provides a complete implementation of the
 * Lindblad master equation solver for two-level systems, including:
 * - Liouvillian superoperator construction
 * - Steady-state computation
 * - Time evolution via RK4
 * - Doppler averaging for absorption spectroscopy
 * 
 * The implementation uses Eigen for linear algebra and is designed
 * to be compatible with Python bindings (pybind11).
 * 
 * Usage:
 *   #include "lindblad.hpp"
 *   using namespace Lindblad;
 * 
 * Author: Simulation Team
 * License: MIT
 */

#ifndef LINDLAD_HPP
#define LINDLAD_HPP

#include <iostream>
#include <vector>
#include <complex>
#include <chrono>
#include <cmath>
#include <numeric>
#include <Eigen/Dense>
#include <Eigen/SVD>

namespace Lindblad {

// =============================================================================
// Type Definitions
// =============================================================================

using Scalar = std::complex<double>;
using CMat = Eigen::MatrixXcd;
using CVec = Eigen::VectorXcd;
using RVec = Eigen::VectorXd;

// =============================================================================
// Mathematical Utilities
// =============================================================================

/**
 * @brief Kronecker product (tensor product) of two matrices
 * @param A First matrix (ra × ca)
 * @param B Second matrix (rb × cb)
 * @return Kronecker product ((ra*rb) × (ca*cb))
 */
CMat kron(const CMat& A, const CMat& B) {
    int ra = A.rows(), ca = A.cols();
    int rb = B.rows(), cb = B.cols();
    CMat C(ra * rb, ca * cb);
    for (int i = 0; i < ra; i++) {
        for (int j = 0; j < ca; j++) {
            C.block(i * rb, j * cb, rb, cb) = A(i, j) * B;
        }
    }
    return C;
}

// =============================================================================
// Two-Level System Operators
// =============================================================================

/**
 * @brief Create Pauli matrices for a two-level system
 * 
 * Sets up the fundamental operators for a TLS in the basis {|e⟩, |g⟩}:
 * - σ_+ = |e⟩⟨g| (raising operator)
 * - σ_- = |g⟩⟨e| (lowering operator)
 * - σ_z = |e⟩⟨e| - |g⟩⟨g|
 * - σ_x = σ_+ + σ_-
 * 
 * @param[out] s11 Population operator |e⟩⟨e|
 * @param[out] s22 Population operator |g⟩⟨g|
 * @param[out] sp Raising operator σ_+
 * @param[out] sm Lowering operator σ_-
 * @param[out] sz Pauli-Z operator
 * @param[out] sx Pauli-X operator
 */
void setup_tls_operators(CMat& s11, CMat& s22, CMat& sp, CMat& sm, 
                        CMat& sz, CMat& sx) {
    int dim = 2;
    CMat Is = CMat::Identity(dim, dim);
    
    Eigen::VectorXcd v1(dim), v2(dim);
    v1 << 1, 0;
    v2 << 0, 1;
    
    s11 = v1 * v1.adjoint();  // |e⟩⟨e|
    s22 = v2 * v2.adjoint();  // |g⟩⟨g|
    sp = v1 * v2.adjoint();   // σ_+
    sm = v2 * v1.adjoint();   // σ_-
    sz = s11 - s22;           // σ_z
    sx = sp + sm;              // σ_x
}

/**
 * @brief Build Hamiltonian in the rotating frame
 * 
 * For a two-level system driven by a laser with detuning δ and Rabi frequency Ω:
 * H = -δ·σ_z/2 - Ω·σ_x/2
 * 
 * @param delta Detuning δ = ω_L - ω_0 (laser - transition frequency)
 * @param Omega Rabi frequency Ω (proportional to laser amplitude)
 * @param sz Pauli-Z operator
 * @param sx Pauli-X operator
 * @return Hamiltonian matrix in the rotating frame
 */
CMat build_hamiltonian(double delta, double Omega, const CMat& sz, const CMat& sx) {
    return -delta / 2.0 * sz - Omega / 2.0 * sx;
}

// =============================================================================
// Liouvillian Superoperator
// =============================================================================

/**
 * @brief Build Lindblad Liouvillian superoperator
 * 
 * Constructs the Liouvillian superoperator L in vectorized form:
 * L = L_coherent + L_dissipative
 * 
 * Coherent part (Hamiltonian evolution):
 * L_coherent = -i(I⊗H - H^T⊗I)
 * 
 * Dissipative part (spontaneous emission):
 * L_dissipative = γ(N_th+1)[σ_-*⊗σ_- - ½(I⊗σ_+σ_-) - ½((σ_+σ_-)^T⊗I)]
 *               + γ·N_th[σ_+*⊗σ_+ - ½(I⊗σ_-σ_+) - ½((σ_-σ_+)^T⊗I)]
 * 
 * Where:
 * - γ is the spontaneous emission rate
 * - N_th is the thermal photon number
 * - σ_+ and σ_- are the raising/lowering operators
 * 
 * @param Hs Hamiltonian matrix
 * @param sm Lowering operator σ_-
 * @param sp Raising operator σ_+
 * @param gamma0 Spontaneous emission rate γ
 * @param Nth Thermal photon number (default: 0, T=0)
 * @return Liouvillian superoperator (4×4 for TLS)
 */
CMat build_liouvillian(const CMat& Hs, const CMat& sm, const CMat& sp, 
                      double gamma0, double Nth = 0.0) {
    int dim = Hs.rows();
    CMat Is = CMat::Identity(dim, dim);
    
    // Coherent part: -i[H, ρ] → -i(I⊗H - H^T⊗I)
    CMat L_coherent = Scalar(0, -1) * kron(Is, Hs) 
                    + Scalar(0, 1) * kron(Hs.transpose(), Is);
    
    // Dissipative operators
    CMat sm_dag = sm.adjoint();
    CMat sp_dag = sp.adjoint();
    
    // Emission: γ(N_th+1) D[σ_-]ρ
    CMat L_emission = gamma0 * (Nth + 1) * (
        kron(sm.conjugate(), sm)
        - 0.5 * kron(Is, sm_dag * sm)
        - 0.5 * kron((sm_dag * sm).transpose(), Is)
    );
    
    // Absorption: γ·N_th D[σ_+]ρ
    CMat L_absorption = gamma0 * Nth * (
        kron(sp.conjugate(), sp)
        - 0.5 * kron(Is, sp_dag * sp)
        - 0.5 * kron((sp_dag * sp).transpose(), Is)
    );
    
    return L_coherent + L_emission + L_absorption;
}

// =============================================================================
// Steady-State Solver
// =============================================================================

/**
 * @brief Compute steady-state density matrix
 * 
 * Finds the stationary solution of the master equation:
 * L·ρ_ss = 0,  Tr(ρ_ss) = 1
 * 
 * Method: Replace one row of the Liouvillian with the trace constraint
 * and solve the resulting linear system.
 * 
 * @param L Liouvillian superoperator (N×N where N = dim²)
 * @param dim Hilbert space dimension
 * @return Steady-state density matrix (dim × dim)
 */
CMat steady_state(const CMat& L, int dim) {
    int N = dim * dim;
    
    // Copy L to modify
    CMat A = L;
    CVec b = CVec::Zero(N);
    
    // Trace constraint: diagonal elements sum to 1
    for (int i = 0; i < dim; i++) {
        A(N - 1, i * (dim + 1)) = 1.0;
    }
    b(N - 1) = 1.0;
    
    // Solve linear system
    CVec rho_vec = A.fullPivLu().solve(b);
    
    // Reshape to density matrix
    CMat rho_ss(dim, dim);
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            rho_ss(i, j) = rho_vec(i * dim + j);
        }
    }
    
    // Enforce hermiticity and normalize
    rho_ss = 0.5 * (rho_ss + rho_ss.adjoint());
    rho_ss /= rho_ss.trace();
    
    return rho_ss;
}

// =============================================================================
// Time Evolution (RK4)
// =============================================================================

/**
 * @brief Solve master equation via 4th-order Runge-Kutta
 * 
 * Integrates dρ/dt = L·ρ from t0 to tf with initial condition rho0.
 * Uses the standard RK4 method with fixed timestep.
 * 
 * @param L Liouvillian superoperator
 * @param rho0 Initial density matrix
 * @param t0 Initial time
 * @param tf Final time
 * @param Nt Number of time points
 * @return Vector of density matrices at each time point
 */
std::vector<CMat> time_evolution_rk4(const CMat& L, const CMat& rho0, 
                                     double t0, double tf, int Nt) {
    int N = L.rows();
    int dim = static_cast<int>(sqrt(N));
    double dt = (tf - t0) / (Nt - 1);
    
    // Vectorize initial state
    CVec y = CVec::Zero(N);
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            y(i * dim + j) = rho0(i, j);
        }
    }
    
    std::vector<CMat> rho_t;
    rho_t.reserve(Nt);
    
    CMat Ldt = L * dt;
    
    for (int n = 0; n < Nt; n++) {
        // Store current state
        CMat rho(dim, dim);
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j < dim; j++) {
                rho(i, j) = y(i * dim + j);
            }
        }
        rho_t.push_back(rho);
        
        if (n < Nt - 1) {
            // RK4 step
            CVec k1 = Ldt * y;
            CVec k2 = Ldt * (y + 0.5 * k1);
            CVec k3 = Ldt * (y + 0.5 * k2);
            CVec k4 = Ldt * (y + k3);
            y += (k1 + 2.0*k2 + 2.0*k3 + k4) / 6.0;
        }
    }
    
    return rho_t;
}

// =============================================================================
// Matrix Exponential (Taylor Series)
// =============================================================================

/**
 * @brief Compute exp(A)·v using Taylor series
 * 
 * For small matrices and moderate spectral radii,
 * this converges quickly. More efficient than computing
 * full matrix exponential.
 * 
 * @param A Matrix
 * @param v Vector to multiply
 * @param terms Number of Taylor terms (default: 30)
 * @return exp(A)·v
 */
CVec expm_multiply(const CMat& A, const CVec& v, int terms = 30) {
    CVec result = v;
    CVec term = v;
    
    for (int k = 1; k <= terms; k++) {
        term = A * term / static_cast<double>(k);
        result += term;
    }
    
    return result;
}

// =============================================================================
// Spectroscopy Utilities
// =============================================================================

/**
 * @brief Compute absorption spectrum with Doppler averaging
 * 
 * For a vapor cell at temperature T, atoms have velocities following
 * a Maxwell-Boltzmann distribution. The Doppler shift is:
 * ΔD = k·v = (ω_L/c)·v
 * 
 * This function computes the average absorption over velocity classes:
 * α(δ)_D = ∫ P(ΔD) · α(δ - ΔD) dΔD
 * 
 * where P(ΔD) is a Gaussian with standard deviation σ_D.
 * 
 * @param Omega Rabi frequency
 * @param gamma0 Spontaneous emission rate
 * @param sigmaD Doppler width (std dev in frequency units)
 * @param Nd Number of detuning points
 * @param ND Number of velocity classes
 * @return Pair of (detuning array, Doppler-averaged excited state population)
 */
std::pair<std::vector<double>, std::vector<double>> 
compute_doppler_spectrum(double Omega, double gamma0, double sigmaD, 
                        int Nd = 500, int ND = 161) {
    // Setup TLS operators
    CMat s11, s22, sp, sm, sz, sx;
    setup_tls_operators(s11, s22, sp, sm, sz, sx);
    
    // Detuning grid
    std::vector<double> delta_list(Nd);
    for (int i = 0; i < Nd; i++) {
        delta_list[i] = -7 * Omega + i * (14 * Omega / (Nd - 1));
    }
    
    // Doppler grid (velocity classes)
    std::vector<double> DeltaD(ND), PD(ND);
    for (int i = 0; i < ND; i++) {
        DeltaD[i] = -5 * sigmaD + i * (10 * sigmaD / (ND - 1));
        PD[i] = std::exp(-DeltaD[i] * DeltaD[i] / (2 * sigmaD * sigmaD));
    }
    
    // Normalize probability distribution
    double pd_sum = 0;
    for (double p : PD) pd_sum += p;
    double dDelta = DeltaD[1] - DeltaD[0];
    for (double& p : PD) p /= pd_sum;
    
    std::vector<double> nss_D(Nd, 0);
    
    // Compute for each detuning
    for (int id = 0; id < Nd; id++) {
        double n_local = 0;
        
        for (int iv = 0; iv < ND; iv++) {
            double delta_eff = delta_list[id] - DeltaD[iv];
            CMat Hs = build_hamiltonian(delta_eff, Omega, sz, sx);
            CMat L = build_liouvillian(Hs, sm, sp, gamma0, 0.0);
            CMat rho_ss = steady_state(L, 2);
            
            // Excited state population: Tr(|e⟩⟨e| ρ)
            double n_val = (s11 * rho_ss).trace().real();
            n_local += PD[iv] * n_val;
        }
        
        nss_D[id] = n_local * dDelta;
    }
    
    return {delta_list, nss_D};
}

// =============================================================================
// Python Bindings (pybind11) - Optional
// =============================================================================

#ifdef LINDLAD_PYBIND

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/eigen.h>

namespace py = pybind11;

PYBIND11_MODULE(lindblad, m) {
    m.doc() = "Lindblad Master Equation Solver";
    
    // Setup TLS operators
    m.def("setup_tls_operators", &setup_tls_operators,
          "Setup two-level system operators");
    
    // Build Hamiltonian
    m.def("build_hamiltonian", &build_hamiltonian,
          "Build Hamiltonian in rotating frame");
    
    // Liouvillian
    m.def("build_liouvillian", &build_liouvillian,
          "Build Lindblad Liouvillian superoperator",
          py::arg("Hs"), py::arg("sm"), py::arg("sp"),
          py::arg("gamma0"), py::arg("Nth") = 0.0);
    
    // Steady state
    m.def("steady_state", &steady_state,
          "Compute steady-state density matrix",
          py::arg("L"), py::arg("dim"));
    
    // Time evolution
    m.def("time_evolution_rk4", &time_evolution_rk4,
          "Solve master equation via RK4",
          py::arg("L"), py::arg("rho0"), py::arg("t0"),
          py::arg("tf"), py::arg("Nt"));
    
    // Doppler spectrum
    m.def("compute_doppler_spectrum", &compute_doppler_spectrum,
          "Compute absorption spectrum with Doppler averaging",
          py::arg("Omega"), py::arg("gamma0"), py::arg("sigmaD"),
          py::arg("Nd") = 500, py::arg("ND") = 161);
}

#endif // LINDLAD_PYBIND

} // namespace Lindblad

#endif // LINDLAD_HPP
