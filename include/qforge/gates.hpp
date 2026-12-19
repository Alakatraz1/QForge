#pragma once

#include "qforge/types.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace qforge {

struct Mat2 {
    Complex m[2][2];
};

inline Mat2 gate_I() {
    return {{{Complex(1, 0), Complex(0, 0)}, {Complex(0, 0), Complex(1, 0)}}};
}

inline Mat2 gate_X() {
    return {{{Complex(0, 0), Complex(1, 0)}, {Complex(1, 0), Complex(0, 0)}}};
}

inline Mat2 gate_Y() {
    return {{{Complex(0, 0), Complex(0, -1)}, {Complex(0, 1), Complex(0, 0)}}};
}

inline Mat2 gate_Z() {
    return {{{Complex(1, 0), Complex(0, 0)}, {Complex(0, 0), Complex(-1, 0)}}};
}

inline Mat2 gate_H() {
    return {{{Complex(INV_SQRT2, 0), Complex(INV_SQRT2, 0)},
             {Complex(INV_SQRT2, 0), Complex(-INV_SQRT2, 0)}}};
}

inline Mat2 gate_S() {
    return {{{Complex(1, 0), Complex(0, 0)}, {Complex(0, 0), Complex(0, 1)}}};
}

inline Mat2 gate_Sdg() {
    return {{{Complex(1, 0), Complex(0, 0)}, {Complex(0, 0), Complex(0, -1)}}};
}

inline Mat2 gate_T() {
    return {{{Complex(1, 0), Complex(0, 0)},
             {Complex(0, 0), Complex(INV_SQRT2, INV_SQRT2)}}};
}

inline Mat2 gate_Tdg() {
    return {{{Complex(1, 0), Complex(0, 0)},
             {Complex(0, 0), Complex(INV_SQRT2, -INV_SQRT2)}}};
}

// sqrt(X) = 1/2 * [[1+i, 1-i], [1-i, 1+i]] (matches Qiskit SXGate)
inline Mat2 gate_SX() {
    return {{{Complex(0.5, 0.5), Complex(0.5, -0.5)},
             {Complex(0.5, -0.5), Complex(0.5, 0.5)}}};
}

inline Mat2 gate_Rx(double theta) {
    double c = std::cos(theta * 0.5);
    double s = std::sin(theta * 0.5);
    return {{{Complex(c, 0), Complex(0, -s)},
             {Complex(0, -s), Complex(c, 0)}}};
}

inline Mat2 gate_Ry(double theta) {
    double c = std::cos(theta * 0.5);
    double s = std::sin(theta * 0.5);
    return {{{Complex(c, 0), Complex(-s, 0)},
             {Complex(s, 0), Complex(c, 0)}}};
}

inline Mat2 gate_Rz(double theta) {
    double h = theta * 0.5;
    return {{{Complex(std::cos(-h), std::sin(-h)), Complex(0, 0)},
             {Complex(0, 0), Complex(std::cos(h), std::sin(h))}}};
}

inline Mat2 gate_P(double lam) {
    return {{{Complex(1, 0), Complex(0, 0)},
             {Complex(0, 0), Complex(std::cos(lam), std::sin(lam))}}};
}

// Standard Qiskit U3(theta, phi, lam)
inline Mat2 gate_U3(double theta, double phi, double lam) {
    double c = std::cos(theta * 0.5);
    double s = std::sin(theta * 0.5);
    Complex eip(std::cos(phi), std::sin(phi));
    Complex eil(std::cos(lam), std::sin(lam));
    Complex eipl(std::cos(phi + lam), std::sin(phi + lam));
    return {{{Complex(c, 0), -eil * s},
             {eip * s, eipl * c}}};
}

inline Mat2 single_qubit_matrix(const Instruction& inst) {
    auto p0 = [&]() -> double {
        if (inst.params.empty()) {
            throw std::invalid_argument(std::string("Missing parameter for gate ") + gate_name(inst.type));
        }
        return inst.params[0];
    };
    switch (inst.type) {
        case GateType::I:   return gate_I();
        case GateType::X:
        case GateType::CX:
        case GateType::CCX:
        case GateType::MCX: return gate_X();
        case GateType::Y:
        case GateType::CY:  return gate_Y();
        case GateType::Z:
        case GateType::CZ:
        case GateType::MCZ: return gate_Z();
        case GateType::H:
        case GateType::CH:  return gate_H();
        case GateType::S:   return gate_S();
        case GateType::Sdg: return gate_Sdg();
        case GateType::T:   return gate_T();
        case GateType::Tdg: return gate_Tdg();
        case GateType::SX:  return gate_SX();
        case GateType::Rx:
        case GateType::CRx: return gate_Rx(p0());
        case GateType::Ry:
        case GateType::CRy: return gate_Ry(p0());
        case GateType::Rz:
        case GateType::CRz: return gate_Rz(p0());
        case GateType::P:
        case GateType::CP:  return gate_P(p0());
        case GateType::U3:
            if (inst.params.size() < 3) {
                throw std::invalid_argument("U3 gate requires 3 parameters (theta, phi, lam)");
            }
            return gate_U3(inst.params[0], inst.params[1], inst.params[2]);
        default:
            throw std::invalid_argument(std::string("Not a 1Q/controlled-1Q gate: ") + gate_name(inst.type));
    }
}

// Little-endian bitstring: qubit n-1 at index 0 (leftmost), qubit 0 at index n-1 (rightmost).
inline std::string format_bitstring(uint64_t idx, int n) {
    std::string s(static_cast<size_t>(n), '0');
    for (int q = 0; q < n; ++q) {
        if ((idx >> q) & 1ULL) {
            s[static_cast<size_t>(n - 1 - q)] = '1';
        }
    }
    return s;
}

inline Complex inner_product(const std::vector<Complex>& a, const std::vector<Complex>& b) {
    if (a.size() != b.size()) {
        throw std::invalid_argument("Statevector size mismatch in inner_product");
    }
    Complex acc(0.0, 0.0);
    for (size_t i = 0; i < a.size(); ++i) {
        acc += std::conj(a[i]) * b[i];
    }
    return acc;
}

// Quantum state fidelity F = |<a|b>|^2
inline double state_fidelity(const std::vector<Complex>& a, const std::vector<Complex>& b) {
    Complex ip = inner_product(a, b);
    return std::norm(ip);
}

inline double state_norm_sq(const std::vector<Complex>& psi) {
    double acc = 0.0;
    for (const auto& c : psi) {
        acc += std::norm(c);
    }
    return acc;
}

} // namespace qforge
