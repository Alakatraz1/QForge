#pragma once

#include "qforge/circuit.hpp"
#include "qforge/gates.hpp"
#include "qforge/types.hpp"

#include <algorithm>
#include <array>
#if __cplusplus >= 202002L
#include <bit>
#endif
#include <cmath>
#include <cstdint>
#include <map>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace qforge {

// Shared measurement & analysis primitives operating on any statevector (Qiskit convention).
inline std::vector<double> compute_probabilities(const std::vector<Complex>& psi) {
    std::vector<double> probs(psi.size());
    for (size_t i = 0; i < psi.size(); ++i) {
        probs[i] = std::norm(psi[i]);
    }
    return probs;
}

// Born-rule multinomial shot sampling via binary-search CDF (matches Qiskit get_counts()).
inline std::map<std::string, int> sample_shots(
    const std::vector<Complex>& psi,
    int n_qubits,
    int shots = 1024,
    uint64_t seed = 42) {
    const size_t dim = psi.size();
    std::vector<double> cdf(dim);
    double running = 0.0;
    for (size_t i = 0; i < dim; ++i) {
        running += std::norm(psi[i]);
        cdf[i] = running;
    }
    if (running <= 0.0) {
        throw std::runtime_error("Cannot sample from zero-norm statevector");
    }
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> dist(0.0, running);
    std::map<std::string, int> counts;
    for (int s = 0; s < shots; ++s) {
        double r = dist(rng);
        auto it = std::lower_bound(cdf.begin(), cdf.end(), r);
        size_t idx = static_cast<size_t>(it - cdf.begin());
        if (idx >= dim) idx = dim - 1;
        counts[format_bitstring(static_cast<uint64_t>(idx), n_qubits)]++;
    }
    return counts;
}

inline int portable_popcount64(uint64_t x) {
#if __cplusplus >= 202002L
    return std::popcount(x);
#elif defined(_MSC_VER)
    return static_cast<int>(__popcnt64(x));
#else
    return __builtin_popcountll(x);
#endif
}

// Matrix-free O(2^n) Pauli expectation value <psi|P|psi>.
// Pauli string uses Qiskit ordering: str[0] acts on qubit n-1 (MSB), str[n-1] acts on qubit 0 (LSB).
inline double pauli_expectation(
    const std::vector<Complex>& psi,
    int n_qubits,
    const std::string& pauli_str) {
    if (static_cast<int>(pauli_str.size()) != n_qubits) {
        throw std::invalid_argument("Pauli string length must equal number of qubits");
    }
    uint64_t x_mask = 0, z_mask = 0;
    int y_count = 0;
    for (int k = 0; k < n_qubits; ++k) {
        int q = n_qubits - 1 - k;
        char ch = pauli_str[static_cast<size_t>(k)];
        uint64_t bit = 1ULL << q;
        if (ch == 'I' || ch == 'i') continue;
        else if (ch == 'X' || ch == 'x') { x_mask |= bit; }
        else if (ch == 'Z' || ch == 'z') { z_mask |= bit; }
        else if (ch == 'Y' || ch == 'y') { x_mask |= bit; z_mask |= bit; ++y_count; }
        else throw std::invalid_argument(std::string("Invalid Pauli character: ") + ch);
    }
    // i^y_count: 0->1, 1->i, 2->-1, 3->-i
    constexpr Complex ipow[4] = {
        Complex(1, 0), Complex(0, 1), Complex(-1, 0), Complex(0, -1)
    };
    const Complex global_phase = ipow[y_count & 3];
    const size_t dim = psi.size();
    Complex acc(0.0, 0.0);
    for (size_t i = 0; i < dim; ++i) {
        size_t j = i ^ x_mask;
        // Sign from Z and Y acting on ket |j>: (-1)^popcount(j & z_mask)
        double sgn = (portable_popcount64(static_cast<uint64_t>(j) & z_mask) & 1) ? -1.0 : 1.0;
        acc += std::conj(psi[i]) * (sgn * psi[j]);
    }
    return (global_phase * acc).real();
}

inline double hamiltonian_expectation(
    const std::vector<Complex>& psi,
    int n_qubits,
    const std::vector<PauliTerm>& terms) {
    double total = 0.0;
    for (const auto& t : terms) {
        total += t.coeff * pauli_expectation(psi, n_qubits, t.pauli);
    }
    return total;
}

// Single-qubit Bloch vector (x, y, z) from reduced density matrix rho_q.
inline std::array<double, 3> bloch_vector(
    const std::vector<Complex>& psi,
    int /*n_qubits*/,
    int qubit) {
    const uint64_t stride = 1ULL << qubit;
    const uint64_t low_mask = stride - 1ULL;
    const size_t pairs = psi.size() >> 1;
    double rho00 = 0.0, rho11 = 0.0;
    Complex rho01(0.0, 0.0);
    for (size_t p = 0; p < pairs; ++p) {
        size_t i0 = ((p & ~low_mask) << 1) | (p & low_mask);
        size_t i1 = i0 | stride;
        const Complex a = psi[i0];
        const Complex b = psi[i1];
        rho00 += std::norm(a);
        rho11 += std::norm(b);
        rho01 += a * std::conj(b);
    }
    return {2.0 * rho01.real(), -2.0 * rho01.imag(), rho00 - rho11};
}

// Von Neumann entanglement entropy S(rho_q) in bits: 0 = separable, 1 = maximally entangled.
inline double entanglement_entropy(
    const std::vector<Complex>& psi,
    int n_qubits,
    int qubit) {
    auto r = bloch_vector(psi, n_qubits, qubit);
    double rlen = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    rlen = std::min(rlen, 1.0);
    double l0 = 0.5 * (1.0 + rlen);
    double l1 = 0.5 * (1.0 - rlen);
    double s = 0.0;
    if (l0 > 1e-15) s -= l0 * std::log2(l0);
    if (l1 > 1e-15) s -= l1 * std::log2(l1);
    return s;
}

inline std::vector<std::pair<std::string, double>> top_probabilities(
    const std::vector<Complex>& psi,
    int n_qubits,
    size_t max_items = 16) {
    std::vector<std::pair<double, size_t>> items;
    items.reserve(std::min(psi.size(), size_t(65536)));
    for (size_t i = 0; i < psi.size(); ++i) {
        double p = std::norm(psi[i]);
        if (p > 1e-10) items.emplace_back(p, i);
    }
    std::sort(items.begin(), items.end(),
              [](const auto& a, const auto& b) { return a.first > b.first; });
    if (items.size() > max_items) items.resize(max_items);
    std::vector<std::pair<std::string, double>> out;
    out.reserve(items.size());
    for (const auto& it : items) {
        out.emplace_back(format_bitstring(static_cast<uint64_t>(it.second), n_qubits), it.first);
    }
    return out;
}

// Abstract simulator engine interface.
class SimulatorEngine {
public:
    virtual ~SimulatorEngine() = default;
    virtual std::string name() const = 0;
    virtual void run(const QuantumCircuit& circuit, uint64_t seed = 42) = 0;
    virtual const SimStats& last_stats() const = 0;
    virtual const std::vector<Complex>& statevector() const = 0;
    virtual const std::vector<int>& classical_bits() const = 0;
};

} // namespace qforge
