#pragma once

#include "qforge/engine.hpp"

#include <thread>

namespace qforge {

// Backend 2: Zero-allocation in-place O(2^n) bitwise stride contraction engine.
// Mathematically identical to tensor contraction without any matrix or tensor reshaping overhead.
// Automatically parallelizes across all CPU cores using std::thread for n >= 14.
class StrideEngine : public SimulatorEngine {
public:
    explicit StrideEngine(int num_threads = 0) {
        if (num_threads <= 0) {
            unsigned hw = std::thread::hardware_concurrency();
            num_threads_ = hw > 0 ? static_cast<int>(hw) : 1;
        } else {
            num_threads_ = num_threads;
        }
    }

    std::string name() const override {
        return num_threads_ == 1
            ? "StrideEngine (CPU 1T)"
            : "StrideEngine (CPU " + std::to_string(num_threads_) + "T)";
    }

    int num_threads() const { return num_threads_; }
    void set_noise(const NoiseConfig& cfg) { noise_ = cfg; }
    const NoiseConfig& noise() const { return noise_; }

    void run(const QuantumCircuit& circuit, uint64_t seed = 42) override;

    // Runs multiple stochastic noisy (or dynamic) trajectories and aggregates bitstring counts.
    std::map<std::string, int> run_shots(
        const QuantumCircuit& circuit,
        int shots,
        uint64_t seed = 42);

    const SimStats& last_stats() const override { return stats_; }
    const std::vector<Complex>& statevector() const override { return psi_; }
    const std::vector<int>& classical_bits() const override { return clbits_; }

private:
    int num_threads_ = 1;
    NoiseConfig noise_;
    std::vector<Complex> psi_;
    std::vector<int> clbits_;
    SimStats stats_;

    void apply_mc1q(int n_qubits, uint64_t ctrl_mask, int target, const Mat2& u);
    void apply_swap(int n_qubits, uint64_t ctrl_mask, int a, int b, bool is_iswap);
    int measure_and_collapse(int n_qubits, int q, double rand01, bool do_reset);
    void apply_pauli_gate(int n_qubits, int q, char p);
    void apply_noise_after_gate(
        const Instruction& op,
        int n_qubits,
        std::mt19937_64& rng,
        std::uniform_real_distribution<double>& u01);
};

} // namespace qforge
