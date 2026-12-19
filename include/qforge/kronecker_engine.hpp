#pragma once

#include "qforge/engine.hpp"

namespace qforge {

// Backend 1: Naive dense O(2^(2n)) Kronecker-product matrix simulator.
// Mirrors Handbook Project 18's KroneckerEngine baseline to empirically demonstrate
// the exponential memory wall around n = 12-14 qubits.
class KroneckerEngine : public SimulatorEngine {
public:
    static constexpr int MAX_QUBITS = 13;

    std::string name() const override { return "KroneckerEngine (Dense O(2^2n))"; }
    void run(const QuantumCircuit& circuit, uint64_t seed = 42) override;
    const SimStats& last_stats() const override { return stats_; }
    const std::vector<Complex>& statevector() const override { return psi_; }
    const std::vector<int>& classical_bits() const override { return clbits_; }

    // Builds an explicit dense 2^n x 2^n operator for a single instruction (also used in tests).
    static std::vector<Complex> build_operator(const Instruction& inst, int n_qubits);

    // Explicit dense matrix expectation <psi|P|psi> for cross-checking matrix-free Pauli code.
    static double dense_pauli_expectation(
        const std::vector<Complex>& psi,
        int n_qubits,
        const std::string& pauli_str);

private:
    std::vector<Complex> psi_;
    std::vector<int> clbits_;
    SimStats stats_;
};

} // namespace qforge
