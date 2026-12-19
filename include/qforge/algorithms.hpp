#pragma once

#include "qforge/circuit.hpp"
#include "qforge/types.hpp"

#include <map>
#include <string>
#include <utility>
#include <vector>

namespace qforge {

// --- Circuit Builders ---
QuantumCircuit build_bell_circuit();
QuantumCircuit build_ghz_circuit(int n_qubits);
QuantumCircuit build_teleportation_circuit(double rx_theta, double rz_phi);
QuantumCircuit build_bernstein_vazirani_circuit(const std::string& secret_msb_first);
QuantumCircuit build_grover_circuit(int n_qubits, uint64_t target_state, int iterations = -1);
QuantumCircuit build_qft_circuit(int n_qubits, bool include_swaps = true);
QuantumCircuit build_qpe_circuit(int n_counting, double phase_theta);
QuantumCircuit build_shor_qec_circuit(
    double prep_ry,
    double prep_rz,
    int error_qubit,
    char error_pauli); // 'I', 'X', 'Y', or 'Z'
QuantumCircuit build_random_circuit(int n_qubits, int layers, uint64_t seed = 1337);
QuantumCircuit build_3q_bitflip_qec(double prep_ry, int error_qubit);

// --- Full Demo & Report Data Structures ---
struct QecErrorRow {
    double p_phys = 0.0;
    double unencoded_error = 0.0;
    double bitflip3_logical_error = 0.0;
    double theoretical_logical_error = 0.0;
};

struct QpeSweepResult {
    int counting_qubits = 0;
    double target_phase = 0.0;
    double estimated_phase = 0.0;
    double top_prob = 0.0;
    std::string top_bitstring;
    std::vector<std::pair<std::string, double>> distribution;
};

struct DemoBundle {
    // Bell & GHZ
    QuantumCircuit bell_qc{2};
    std::map<std::string, int> bell_counts;
    double bell_zz_expect = 0.0;
    double bell_entropy = 0.0;

    QuantumCircuit ghz5_qc{5};
    std::map<std::string, int> ghz5_counts;
    double ghz5_parity = 0.0;
    double ghz5_entropy = 0.0;

    // Teleportation
    QuantumCircuit teleport_qc{3};
    int teleport_trials = 0;
    int teleport_passes = 0;
    double teleport_avg_fidelity = 0.0;
    double teleport_input_bloch[3] = {0, 0, 0};
    double teleport_output_bloch[3] = {0, 0, 0};

    // Bernstein-Vazirani
    std::string bv_secret;
    QuantumCircuit bv_visual_qc{6};
    std::string bv_recovered;
    double bv_success_prob = 0.0;
    std::map<std::string, int> bv_counts;

    // Grover
    QuantumCircuit grover4_qc{4};
    std::map<std::string, int> grover4_counts;
    double grover4_target_prob = 0.0;
    uint64_t grover4_target = 10;
    int grover12_qubits = 12;
    uint64_t grover12_target = 2730;
    int grover12_iters = 0;
    double grover12_target_prob = 0.0;
    double grover12_ms = 0.0;

    // QFT & QPE
    QuantumCircuit qft4_qc{4};
    double qft_roundtrip_fidelity = 0.0;
    QuantumCircuit qpe_visual_qc{5};
    std::vector<QpeSweepResult> qpe_exact_sweep;   // theta = 1/8
    std::vector<QpeSweepResult> qpe_nonexact_sweep; // theta = 1/3

    // 17-Qubit Shor QEC
    QuantumCircuit shor_visual_qc{17};
    int shor_cases_tested = 0;
    int shor_cases_passed = 0;
    double shor_min_fidelity = 0.0;
    double shor_avg_ms = 0.0;
    std::vector<QecErrorRow> qec_noise_sweep;
};

DemoBundle run_all_demos(int shots, bool use_cuda, bool verbose);
std::vector<VerificationResult> run_verification_suite(bool use_cuda, bool verbose);
std::vector<BenchmarkRow> run_scaling_benchmarks(int max_qubits, bool use_cuda, bool verbose);

} // namespace qforge
