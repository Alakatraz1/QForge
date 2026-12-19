#pragma once

#include <complex>
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace qforge {

using Complex = std::complex<double>;
constexpr double PI = 3.14159265358979323846;
constexpr double INV_SQRT2 = 0.70710678118654752440;

enum class GateType {
    I,
    X,
    Y,
    Z,
    H,
    S,
    Sdg,
    T,
    Tdg,
    SX,
    Rx,
    Ry,
    Rz,
    P,
    U3,
    CX,
    CY,
    CZ,
    CH,
    CP,
    CRx,
    CRy,
    CRz,
    SWAP,
    ISWAP,
    CCX,
    CSWAP,
    MCX,
    MCZ,
    MEASURE,
    RESET,
    BARRIER
};

inline const char* gate_name(GateType g) {
    switch (g) {
        case GateType::I:       return "I";
        case GateType::X:       return "X";
        case GateType::Y:       return "Y";
        case GateType::Z:       return "Z";
        case GateType::H:       return "H";
        case GateType::S:       return "S";
        case GateType::Sdg:     return "Sdg";
        case GateType::T:       return "T";
        case GateType::Tdg:     return "Tdg";
        case GateType::SX:      return "SX";
        case GateType::Rx:      return "Rx";
        case GateType::Ry:      return "Ry";
        case GateType::Rz:      return "Rz";
        case GateType::P:       return "P";
        case GateType::U3:      return "U3";
        case GateType::CX:      return "CX";
        case GateType::CY:      return "CY";
        case GateType::CZ:      return "CZ";
        case GateType::CH:      return "CH";
        case GateType::CP:      return "CP";
        case GateType::CRx:     return "CRx";
        case GateType::CRy:     return "CRy";
        case GateType::CRz:     return "CRz";
        case GateType::SWAP:    return "SWAP";
        case GateType::ISWAP:   return "iSWAP";
        case GateType::CCX:     return "CCX";
        case GateType::CSWAP:   return "CSWAP";
        case GateType::MCX:     return "MCX";
        case GateType::MCZ:     return "MCZ";
        case GateType::MEASURE: return "M";
        case GateType::RESET:   return "RST";
        case GateType::BARRIER: return "|";
    }
    return "?";
}

struct Instruction {
    GateType type = GateType::I;
    std::vector<int> targets;
    std::vector<int> controls;
    std::vector<double> params;
    int clbit = -1;
    bool has_condition = false;
    int cond_clbit = -1;
    int cond_value = 1;

    bool is_unitary() const {
        return type != GateType::MEASURE && type != GateType::RESET && type != GateType::BARRIER;
    }

    bool is_two_or_more_qubit() const {
        return (targets.size() + controls.size()) >= 2 && is_unitary();
    }
};

struct NoiseConfig {
    bool enabled = false;
    double p_depol_1q = 0.0;
    double p_depol_2q = 0.0;
    double p_bit_flip = 0.0;
    double p_phase_flip = 0.0;
    double p_amp_damp = 0.0;
};

struct HardwareInfo {
    std::string os_name;
    std::string compiler_name;
    int cpu_threads = 1;
    bool cuda_compiled = false;
    bool cuda_available = false;
    std::string gpu_name = "None";
    int gpu_vram_mb = 0;
    int gpu_compute_major = 0;
    int gpu_compute_minor = 0;
    int gpu_sm_count = 0;
    int cuda_runtime_version = 0;
    std::string active_backend = "StrideEngine (CPU)";
};

struct SimStats {
    std::string engine_name;
    int num_qubits = 0;
    size_t num_gates = 0;
    double elapsed_ms = 0.0;
    size_t peak_bytes = 0;
    size_t state_bytes = 0;
    int threads_used = 1;
};

struct BenchmarkRow {
    int n_qubits = 0;
    int layers = 20;
    bool kronecker_ok = false;
    double kronecker_ms = 0.0;
    double kronecker_mb = 0.0;
    bool stride_1t_ok = false;
    double stride_1t_ms = 0.0;
    double stride_1t_mb = 0.0;
    bool stride_mt_ok = false;
    double stride_mt_ms = 0.0;
    double stride_mt_mb = 0.0;
    bool cuda_ok = false;
    double cuda_ms = 0.0;
    double cuda_mb = 0.0;
    double fidelity_stride_vs_kron = -1.0;
    double fidelity_cuda_vs_stride = -1.0;
};

struct VerificationResult {
    std::string name;
    int n_qubits = 0;
    std::string comparison;
    double metric_value = 0.0;
    double tolerance = 1e-12;
    bool passed = false;
    std::string detail;
};

struct PauliTerm {
    double coeff = 1.0;
    std::string pauli; // MSB at index 0, LSB at index n-1 (Qiskit convention)
};

} // namespace qforge
