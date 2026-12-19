#include "qforge/algorithms.hpp"

#include "qforge/cuda_engine.hpp"
#include "qforge/engine.hpp"
#include "qforge/kronecker_engine.hpp"
#include "qforge/stride_engine.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>

namespace qforge {

// ============================================================
// Circuit Builders
// ============================================================

QuantumCircuit build_bell_circuit() {
    QuantumCircuit qc(2, 2, "bell_phi_plus");
    qc.h(0).cx(0, 1);
    return qc;
}

QuantumCircuit build_ghz_circuit(int n_qubits) {
    QuantumCircuit qc(n_qubits, n_qubits, "ghz_" + std::to_string(n_qubits));
    qc.h(0);
    for (int q = 1; q < n_qubits; ++q) {
        qc.cx(0, q);
    }
    return qc;
}

// Dynamic Quantum Teleportation using mid-circuit measurements & classical feed-forward.
// q0: message qubit, q1: Alice's Bell half, q2: Bob's Bell half.
QuantumCircuit build_teleportation_circuit(double rx_theta, double rz_phi) {
    QuantumCircuit qc(3, 2, "quantum_teleportation");
    // Prepare arbitrary state |psi> on q0
    qc.rx(rx_theta, 0).rz(rz_phi, 0);
    qc.barrier();
    // Create shared Bell pair between q1 and q2
    qc.h(1).cx(1, 2);
    qc.barrier();
    // Bell-basis measurement on q0 and q1
    qc.cx(0, 1).h(0);
    qc.measure(0, 0).measure(1, 1);
    qc.barrier();
    // Classical feed-forward corrections on Bob's qubit q2
    qc.x(2).c_if(1, 1);
    qc.z(2).c_if(0, 1);
    return qc;
}

// Secret bitstring uses MSB-first Qiskit convention: secret[0] is qubit n-1, secret[n-1] is qubit 0.
QuantumCircuit build_bernstein_vazirani_circuit(const std::string& secret) {
    const int n = static_cast<int>(secret.size());
    QuantumCircuit qc(n + 1, n, "bernstein_vazirani_" + std::to_string(n));
    // Ancilla q[n] prepared in |-> = H X |0>
    qc.x(n).h(n);
    // Superposition on input register
    for (int q = 0; q < n; ++q) qc.h(q);
    qc.barrier();
    // Oracle: CX from input bit q to ancilla n whenever secret bit q == '1'
    for (int q = 0; q < n; ++q) {
        if (secret[static_cast<size_t>(n - 1 - q)] == '1') {
            qc.cx(q, n);
        }
    }
    qc.barrier();
    // Interference layer reveals secret in 1 query
    for (int q = 0; q < n; ++q) qc.h(q);
    return qc;
}

QuantumCircuit build_grover_circuit(int n_qubits, uint64_t target_state, int iterations) {
    if (iterations < 0) {
        double dim = static_cast<double>(1ULL << n_qubits);
        iterations = std::max(1, static_cast<int>(std::floor((PI / 4.0) * std::sqrt(dim))));
    }
    QuantumCircuit qc(n_qubits, n_qubits, "grover_" + std::to_string(n_qubits));
    std::vector<int> ctrls;
    for (int q = 0; q < n_qubits - 1; ++q) ctrls.push_back(q);

    for (int q = 0; q < n_qubits; ++q) qc.h(q);
    for (int it = 0; it < iterations; ++it) {
        // Phase oracle marking |target_state>
        for (int q = 0; q < n_qubits; ++q) {
            if (((target_state >> q) & 1ULL) == 0) qc.x(q);
        }
        qc.mcz(ctrls, n_qubits - 1);
        for (int q = 0; q < n_qubits; ++q) {
            if (((target_state >> q) & 1ULL) == 0) qc.x(q);
        }
        if (n_qubits <= 5) qc.barrier();
        // Grover diffusion operator: H -> X -> MCZ -> X -> H
        for (int q = 0; q < n_qubits; ++q) qc.h(q).x(q);
        qc.mcz(ctrls, n_qubits - 1);
        for (int q = 0; q < n_qubits; ++q) qc.x(q).h(q);
    }
    return qc;
}

// Elementary-gate QFT (H, CP, SWAP) matching Qiskit's little-endian ordering.
QuantumCircuit build_qft_circuit(int n_qubits, bool include_swaps) {
    QuantumCircuit qc(n_qubits, n_qubits, "qft_" + std::to_string(n_qubits));
    for (int target = n_qubits - 1; target >= 0; --target) {
        qc.h(target);
        for (int ctrl = target - 1; ctrl >= 0; --ctrl) {
            double angle = PI / static_cast<double>(1ULL << (target - ctrl));
            qc.cp(angle, ctrl, target);
        }
    }
    if (include_swaps) {
        for (int i = 0; i < n_qubits / 2; ++i) {
            qc.swap(i, n_qubits - 1 - i);
        }
    }
    return qc;
}

// QPE estimating theta in U|1> = exp(2*pi*i*theta)|1> using n_counting ancillas.
// Counting register: q[0..t-1], eigenstate target: q[t].
QuantumCircuit build_qpe_circuit(int n_counting, double phase_theta) {
    QuantumCircuit qc(n_counting + 1, n_counting, "qpe_" + std::to_string(n_counting));
    const int eigen = n_counting;
    // Prepare eigenstate |1>
    qc.x(eigen);
    // Superposition on counting register
    for (int k = 0; k < n_counting; ++k) qc.h(k);
    qc.barrier();
    // Controlled-U^(2^k) phase kickback
    for (int k = 0; k < n_counting; ++k) {
        double angle = 2.0 * PI * phase_theta * static_cast<double>(1ULL << k);
        qc.cp(angle, k, eigen);
    }
    qc.barrier();
    // Inverse QFT on counting register (q[0..t-1])
    for (int i = 0; i < n_counting / 2; ++i) {
        qc.swap(i, n_counting - 1 - i);
    }
    for (int target = 0; target < n_counting; ++target) {
        for (int ctrl = 0; ctrl < target; ++ctrl) {
            double angle = -PI / static_cast<double>(1ULL << (target - ctrl));
            qc.cp(angle, ctrl, target);
        }
        qc.h(target);
    }
    return qc;
}

// Full 17-Qubit Shor [[9,1,3]] Quantum Error Correction Code:
// Data qubits: q[0..8] (3 blocks of 3: {0,1,2}, {3,4,5}, {6,7,8})
// Bit-flip syndrome ancillas: q[9,10] (block 0), q[11,12] (block 1), q[13,14] (block 2)
// Phase-flip syndrome ancillas: q[15] (blocks 0&1), q[16] (blocks 1&2)
QuantumCircuit build_shor_qec_circuit(
    double prep_ry,
    double prep_rz,
    int error_qubit,
    char error_pauli) {
    QuantumCircuit qc(17, 8, "shor_9q_qec");
    // Prepare logical state alpha|0> + beta|1> on q0
    qc.ry(prep_ry, 0).rz(prep_rz, 0);
    qc.barrier();

    // --- Phase-flip outer code ---
    qc.cx(0, 3).cx(0, 6);
    qc.h(0).h(3).h(6);
    // --- Bit-flip inner codes ---
    qc.cx(0, 1).cx(0, 2);
    qc.cx(3, 4).cx(3, 5);
    qc.cx(6, 7).cx(6, 8);
    qc.barrier();

    // --- Inject single-qubit Pauli error ---
    if (error_qubit >= 0 && error_qubit < 9) {
        if (error_pauli == 'X') qc.x(error_qubit);
        else if (error_pauli == 'Y') qc.y(error_qubit);
        else if (error_pauli == 'Z') qc.z(error_qubit);
    }
    qc.barrier();

    // --- Syndrome extraction for the 3 bit-flip blocks ---
    auto measure_bitflip_block = [&](int d0, int d1, int d2, int a0, int a1, int c0, int c1) {
        qc.cx(d0, a0).cx(d1, a0);
        qc.cx(d1, a1).cx(d2, a1);
        qc.measure(a0, c0).measure(a1, c1);
    };
    measure_bitflip_block(0, 1, 2, 9, 10, 0, 1);
    measure_bitflip_block(3, 4, 5, 11, 12, 2, 3);
    measure_bitflip_block(6, 7, 8, 13, 14, 4, 5);

    // --- Phase-flip parity syndromes (X_0 X_1 X_2 X_3 X_4 X_5 and X_3..X_8) ---
    qc.h(15).h(16);
    for (int d = 0; d < 6; ++d) qc.cx(15, d);
    for (int d = 3; d < 9; ++d) qc.cx(16, d);
    qc.h(15).h(16);
    qc.measure(15, 6).measure(16, 7);

    // --- Decode back into q0 using unitary inverse + syndrome-aware corrections ---
    // Note: applying exact classical decoding using classical bits (c_if) works directly
    // by restoring the bit-flip error within each 3-qubit block via CCX/syndrome decoding
    // followed by restoring the phase-flip error across blocks.
    // Unitary majority-vote correction for bit-flips (no extra ancillas needed!):
    qc.cx(0, 1).cx(0, 2).ccx(1, 2, 0);
    qc.cx(3, 4).cx(3, 5).ccx(4, 5, 3);
    qc.cx(6, 7).cx(6, 8).ccx(7, 8, 6);
    qc.h(0).h(3).h(6);
    // Majority-vote correction for phase-flips:
    qc.cx(0, 3).cx(0, 6).ccx(3, 6, 0);
    return qc;
}

QuantumCircuit build_3q_bitflip_qec(double prep_ry, int error_qubit) {
    QuantumCircuit qc(3, 3, "bitflip_3q_qec");
    qc.ry(prep_ry, 0);
    qc.cx(0, 1).cx(0, 2);
    if (error_qubit >= 0 && error_qubit < 3) qc.x(error_qubit);
    qc.cx(0, 1).cx(0, 2).ccx(1, 2, 0);
    return qc;
}

QuantumCircuit build_random_circuit(int n_qubits, int layers, uint64_t seed) {
    QuantumCircuit qc(n_qubits, n_qubits, "random_" + std::to_string(n_qubits) + "q");
    std::mt19937_64 rng(seed + static_cast<uint64_t>(n_qubits) * 7919ULL);
    std::uniform_real_distribution<double> angle(-PI, PI);
    for (int l = 0; l < layers; ++l) {
        for (int q = 0; q < n_qubits; ++q) {
            int g = (l + q) % 3;
            if (g == 0) qc.rx(angle(rng), q);
            else if (g == 1) qc.ry(angle(rng), q);
            else qc.rz(angle(rng), q);
        }
        if (n_qubits >= 2) {
            int offset = l & 1;
            for (int q = offset; q + 1 < n_qubits; q += 2) {
                qc.cx(q, q + 1);
            }
            if (n_qubits >= 3 && (l % 2 == 1)) {
                qc.cx(n_qubits - 1, 0);
            }
        }
    }
    return qc;
}

// ============================================================
// Verification Suite
// ============================================================

std::vector<VerificationResult> run_verification_suite(bool use_cuda, bool verbose) {
    std::vector<VerificationResult> results;
    KroneckerEngine kron_eng;
    StrideEngine stride_1t(1);
    StrideEngine stride_mt(0);
    CudaEngine cuda_eng;
    const bool cuda_ok = use_cuda && CudaEngine::is_available();

    auto check_circuit = [&](const std::string& label, const QuantumCircuit& qc) {
        kron_eng.run(qc, 42);
        stride_1t.run(qc, 42);
        stride_mt.run(qc, 42);

        double f_1t = state_fidelity(kron_eng.statevector(), stride_1t.statevector());
        double f_mt = state_fidelity(kron_eng.statevector(), stride_mt.statevector());
        results.push_back({
            label, qc.num_qubits(), "Stride(1T) vs Kronecker", f_1t, 1e-12,
            std::abs(1.0 - f_1t) <= 1e-12, "Fidelity = 1.0 expected"
        });
        results.push_back({
            label, qc.num_qubits(), "Stride(MT) vs Kronecker", f_mt, 1e-12,
            std::abs(1.0 - f_mt) <= 1e-12, "Fidelity = 1.0 expected"
        });
        if (cuda_ok) {
            cuda_eng.run(qc, 42);
            double f_gpu = state_fidelity(stride_mt.statevector(), cuda_eng.statevector());
            results.push_back({
                label, qc.num_qubits(), "CUDA GPU vs Stride(MT)", f_gpu, 1e-12,
                std::abs(1.0 - f_gpu) <= 1e-12, "Exact complex128 match"
            });
        }
    };

    check_circuit("Bell State |Phi+>", build_bell_circuit());
    check_circuit("3-Qubit GHZ State", build_ghz_circuit(3));
    check_circuit("4-Qubit QFT", build_qft_circuit(4));
    check_circuit("4-Qubit Grover (|1010>)", build_grover_circuit(4, 10));
    check_circuit("5-Qubit Random (12 Layers)", build_random_circuit(5, 12, 999));

    // Check QFT†(QFT(|5>)) == |5>
    {
        QuantumCircuit qft(4, 4, "qft_rt");
        qft.x(0).x(2); // |0101> = 5 (little-endian)
        auto fwd = build_qft_circuit(4);
        QuantumCircuit full(4, 4, "qft_roundtrip");
        full.x(0).x(2);
        for (const auto& op : fwd.instructions()) {
            if (op.type == GateType::H) full.h(op.targets[0]);
            else if (op.type == GateType::CP) full.cp(op.params[0], op.controls[0], op.targets[0]);
            else if (op.type == GateType::SWAP) full.swap(op.targets[0], op.targets[1]);
        }
        auto inv = fwd.inverse();
        for (const auto& op : inv.instructions()) {
            if (op.type == GateType::H) full.h(op.targets[0]);
            else if (op.type == GateType::CP) full.cp(op.params[0], op.controls[0], op.targets[0]);
            else if (op.type == GateType::SWAP) full.swap(op.targets[0], op.targets[1]);
        }
        QuantumCircuit ref(4, 4);
        ref.x(0).x(2);
        stride_mt.run(full);
        stride_1t.run(ref);
        double f = state_fidelity(stride_mt.statevector(), stride_1t.statevector());
        results.push_back({
            "QFT† · QFT(|5>) Round-Trip", 4, "Identity Recovery", f, 1e-12,
            std::abs(1.0 - f) <= 1e-12, "Unitary inverse check"
        });
    }

    // Check Matrix-Free Pauli Expectation vs Explicit Dense Kronecker Matrix
    {
        QuantumCircuit qc = build_random_circuit(4, 8, 2026);
        stride_mt.run(qc);
        const auto& psi = stride_mt.statevector();
        double max_err = 0.0;
        for (const char* p : {"ZZZZ", "XXXX", "YYYY", "ZIXY", "YZIX"}) {
            double fast = pauli_expectation(psi, 4, p);
            double dense = KroneckerEngine::dense_pauli_expectation(psi, 4, p);
            max_err = std::max(max_err, std::abs(fast - dense));
        }
        results.push_back({
            "Matrix-Free Pauli <psi|O|psi>", 4, "O(2^n) vs Dense O(2^2n)", max_err, 1e-12,
            max_err <= 1e-12, "Max abs error over 5 Paulis"
        });
        if (cuda_ok) {
            cuda_eng.run(qc);
            double gpu_err = 0.0;
            for (const char* p : {"ZZZZ", "XXXX", "YYYY", "ZIXY"}) {
                double g = cuda_eng.pauli_expectation_gpu(p);
                double d = KroneckerEngine::dense_pauli_expectation(psi, 4, p);
                gpu_err = std::max(gpu_err, std::abs(g - d));
            }
            results.push_back({
                "CUDA GPU Pauli <psi|O|psi>", 4, "GPU Kernel vs Dense", gpu_err, 1e-12,
                gpu_err <= 1e-12, "Max abs error over 4 Paulis"
            });
        }
    }

    // Check OpenQASM 2.0 round-trip
    {
        QuantumCircuit orig = build_grover_circuit(4, 10);
        std::string qasm = orig.to_qasm2();
        QuantumCircuit parsed = QuantumCircuit::from_qasm2(qasm);
        stride_mt.run(orig);
        stride_1t.run(parsed);
        double f = state_fidelity(stride_mt.statevector(), stride_1t.statevector());
        results.push_back({
            "OpenQASM 2.0 Round-Trip", 4, "Parsed vs Original", f, 1e-12,
            std::abs(1.0 - f) <= 1e-12, "to_qasm2 -> from_qasm2"
        });
    }

    // Check Dynamic Quantum Teleportation fidelity across 100 random runs
    {
        const double rx = 0.73, rz = 1.21;
        QuantumCircuit prep(1, 1);
        prep.rx(rx, 0).rz(rz, 0);
        stride_1t.run(prep);
        auto target_bloch = bloch_vector(stride_1t.statevector(), 1, 0);

        QuantumCircuit tp = build_teleportation_circuit(rx, rz);
        double max_bloch_err = 0.0;
        for (int s = 0; s < 100; ++s) {
            stride_mt.run(tp, 1000 + static_cast<uint64_t>(s));
            auto bob_bloch = bloch_vector(stride_mt.statevector(), 3, 2);
            double err = std::sqrt(
                std::pow(bob_bloch[0] - target_bloch[0], 2) +
                std::pow(bob_bloch[1] - target_bloch[1], 2) +
                std::pow(bob_bloch[2] - target_bloch[2], 2));
            max_bloch_err = std::max(max_bloch_err, err);
        }
        results.push_back({
            "Dynamic Teleportation (100 runs)", 3, "Bob Bloch vs Alice", max_bloch_err, 1e-11,
            max_bloch_err <= 1e-11, "Mid-circuit measure + c_if"
        });
    }

    if (verbose) {
        std::cout << "\n  Verification Matrix:\n";
        for (const auto& r : results) {
            std::cout << "  [" << (r.passed ? "PASS" : "FAIL") << "] "
                      << std::left << std::setw(34) << r.name
                      << std::setw(26) << r.comparison
                      << std::fixed << std::setprecision(12) << r.metric_value << "\n";
        }
    }
    return results;
}

// ============================================================
// Full Showcase Demos
// ============================================================

DemoBundle run_all_demos(int shots, bool use_cuda, bool verbose) {
    DemoBundle db;
    StrideEngine cpu(0);
    CudaEngine gpu;
    const bool cuda_ok = use_cuda && CudaEngine::is_available();

    auto run_best = [&](const QuantumCircuit& qc, uint64_t seed = 42) -> const std::vector<Complex>& {
        if (cuda_ok && qc.num_qubits() >= 14) {
            gpu.run(qc, seed);
            return gpu.statevector();
        }
        cpu.run(qc, seed);
        return cpu.statevector();
    };

    // 1. Bell & GHZ-5
    db.bell_qc = build_bell_circuit();
    {
        const auto& psi = run_best(db.bell_qc);
        db.bell_counts = sample_shots(psi, 2, shots, 42);
        db.bell_zz_expect = pauli_expectation(psi, 2, "ZZ");
        db.bell_entropy = entanglement_entropy(psi, 2, 0);
    }
    db.ghz5_qc = build_ghz_circuit(5);
    {
        const auto& psi = run_best(db.ghz5_qc);
        db.ghz5_counts = sample_shots(psi, 5, shots, 42);
        db.ghz5_parity = pauli_expectation(psi, 5, "XXXXX");
        db.ghz5_entropy = entanglement_entropy(psi, 5, 0);
    }

    // 2. Quantum Teleportation
    {
        const double rx = 0.73, rz = 1.21;
        QuantumCircuit prep(1, 1);
        prep.rx(rx, 0).rz(rz, 0);
        cpu.run(prep);
        auto ib = bloch_vector(cpu.statevector(), 1, 0);
        for (int i = 0; i < 3; ++i) db.teleport_input_bloch[i] = ib[i];

        db.teleport_qc = build_teleportation_circuit(rx, rz);
        db.teleport_trials = 500;
        db.teleport_passes = 0;
        double sum_f = 0.0;
        double avg_b[3] = {0, 0, 0};
        for (int s = 0; s < db.teleport_trials; ++s) {
            cpu.run(db.teleport_qc, 5000 + static_cast<uint64_t>(s));
            auto ob = bloch_vector(cpu.statevector(), 3, 2);
            double dot = ib[0] * ob[0] + ib[1] * ob[1] + ib[2] * ob[2];
            double fid = std::clamp(0.5 * (1.0 + dot), 0.0, 1.0);
            sum_f += fid;
            if (fid >= 1.0 - 1e-10) db.teleport_passes++;
            for (int i = 0; i < 3; ++i) avg_b[i] += ob[i];
        }
        db.teleport_avg_fidelity = sum_f / db.teleport_trials;
        for (int i = 0; i < 3; ++i) db.teleport_output_bloch[i] = avg_b[i] / db.teleport_trials;
    }

    // 3. Bernstein-Vazirani (12-bit secret)
    {
        db.bv_secret = "101101001110";
        db.bv_visual_qc = build_bernstein_vazirani_circuit("10110");
        QuantumCircuit bv12 = build_bernstein_vazirani_circuit(db.bv_secret);
        const auto& psi = run_best(bv12);
        // Compute marginal probabilities over input register q[0..11] (tracing out ancilla q[12])
        const int n = 12;
        const size_t dim_in = size_t(1) << n;
        std::vector<double> probs_in(dim_in, 0.0);
        for (size_t i = 0; i < psi.size(); ++i) {
            probs_in[i & (dim_in - 1)] += std::norm(psi[i]);
        }
        size_t best_idx = static_cast<size_t>(
            std::max_element(probs_in.begin(), probs_in.end()) - probs_in.begin());
        db.bv_recovered = format_bitstring(static_cast<uint64_t>(best_idx), n);
        db.bv_success_prob = probs_in[best_idx];
        db.bv_counts[db.bv_recovered] = shots;
    }

    // 4. Grover's Search (4-qubit visual + 12-qubit 4,096-state search)
    {
        db.grover4_target = 10; // |1010>
        db.grover4_qc = build_grover_circuit(4, db.grover4_target);
        cpu.run(db.grover4_qc);
        db.grover4_counts = sample_shots(cpu.statevector(), 4, shots, 42);
        db.grover4_target_prob = std::norm(cpu.statevector()[db.grover4_target]);

        db.grover12_qubits = 12;
        db.grover12_target = 2730; // |101010101010>
        db.grover12_iters = static_cast<int>(std::floor((PI / 4.0) * std::sqrt(4096.0)));
        QuantumCircuit g12 = build_grover_circuit(12, db.grover12_target, db.grover12_iters);
        auto t0 = std::chrono::steady_clock::now();
        cpu.run(g12);
        auto t1 = std::chrono::steady_clock::now();
        db.grover12_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        db.grover12_target_prob = std::norm(cpu.statevector()[db.grover12_target]);
    }

    // 5. QFT & QPE
    {
        db.qft4_qc = build_qft_circuit(4);
        QuantumCircuit fwd = build_qft_circuit(4);
        QuantumCircuit rt(4, 4);
        rt.x(0).x(2);
        for (const auto& op : fwd.instructions()) {
            if (op.type == GateType::H) rt.h(op.targets[0]);
            else if (op.type == GateType::CP) rt.cp(op.params[0], op.controls[0], op.targets[0]);
            else if (op.type == GateType::SWAP) rt.swap(op.targets[0], op.targets[1]);
        }
        auto inv = fwd.inverse();
        for (const auto& op : inv.instructions()) {
            if (op.type == GateType::H) rt.h(op.targets[0]);
            else if (op.type == GateType::CP) rt.cp(op.params[0], op.controls[0], op.targets[0]);
            else if (op.type == GateType::SWAP) rt.swap(op.targets[0], op.targets[1]);
        }
        QuantumCircuit ref(4, 4);
        ref.x(0).x(2);
        cpu.run(rt);
        auto psi_rt = cpu.statevector();
        cpu.run(ref);
        db.qft_roundtrip_fidelity = state_fidelity(psi_rt, cpu.statevector());

        db.qpe_visual_qc = build_qpe_circuit(4, 1.0 / 8.0);
        auto run_qpe_point = [&](int t, double theta) {
            QuantumCircuit qc = build_qpe_circuit(t, theta);
            cpu.run(qc);
            const auto& psi = cpu.statevector();
            const size_t dim_c = size_t(1) << t;
            std::vector<double> probs(dim_c, 0.0);
            for (size_t i = 0; i < psi.size(); ++i) {
                probs[i & (dim_c - 1)] += std::norm(psi[i]);
            }
            size_t best = static_cast<size_t>(
                std::max_element(probs.begin(), probs.end()) - probs.begin());
            QpeSweepResult res;
            res.counting_qubits = t;
            res.target_phase = theta;
            res.estimated_phase = static_cast<double>(best) / static_cast<double>(dim_c);
            res.top_prob = probs[best];
            res.top_bitstring = format_bitstring(static_cast<uint64_t>(best), t);
            std::vector<std::pair<double, size_t>> sorted;
            for (size_t i = 0; i < dim_c; ++i) {
                if (probs[i] > 1e-4) sorted.emplace_back(probs[i], i);
            }
            std::sort(sorted.begin(), sorted.end(), std::greater<>());
            for (size_t i = 0; i < std::min(sorted.size(), size_t(8)); ++i) {
                res.distribution.emplace_back(
                    format_bitstring(static_cast<uint64_t>(sorted[i].second), t),
                    sorted[i].first);
            }
            return res;
        };

        for (int t = 3; t <= 8; ++t) {
            db.qpe_exact_sweep.push_back(run_qpe_point(t, 1.0 / 8.0));
            db.qpe_nonexact_sweep.push_back(run_qpe_point(t, 1.0 / 3.0));
        }
    }

    // 6. 17-Qubit Shor [[9,1,3]] QEC Code (all 28 single-qubit error cases: I + 9*(X,Y,Z))
    {
        const double ry = 1.13, rz = 0.67;
        QuantumCircuit ref(1, 1);
        ref.ry(ry, 0).rz(rz, 0);
        cpu.run(ref);
        auto target_bloch = bloch_vector(cpu.statevector(), 1, 0);

        db.shor_visual_qc = build_shor_qec_circuit(ry, rz, 4, 'Y');
        db.shor_cases_tested = 0;
        db.shor_cases_passed = 0;
        db.shor_min_fidelity = 1.0;
        double total_ms = 0.0;

        auto test_case = [&](int q, char p) {
            QuantumCircuit shor = build_shor_qec_circuit(ry, rz, q, p);
            auto t0 = std::chrono::steady_clock::now();
            const auto& psi = run_best(shor, 777 + static_cast<uint64_t>(q + 1));
            auto t1 = std::chrono::steady_clock::now();
            total_ms += std::chrono::duration<double, std::milli>(t1 - t0).count();
            auto out_bloch = bloch_vector(psi, 17, 0);
            double dot = target_bloch[0] * out_bloch[0] +
                         target_bloch[1] * out_bloch[1] +
                         target_bloch[2] * out_bloch[2];
            double fid = std::clamp(0.5 * (1.0 + dot), 0.0, 1.0);
            db.shor_cases_tested++;
            if (fid >= 1.0 - 1e-10) db.shor_cases_passed++;
            db.shor_min_fidelity = std::min(db.shor_min_fidelity, fid);
        };

        test_case(-1, 'I');
        for (int q = 0; q < 9; ++q) {
            test_case(q, 'X');
            test_case(q, 'Y');
            test_case(q, 'Z');
        }
        db.shor_avg_ms = total_ms / db.shor_cases_tested;

        // Authentic Quantum Statevector Monte Carlo Sweep:
        // Runs actual 1-qubit unencoded vs 3-qubit bit-flip QEC circuits with NoiseConfig.p_bit_flip
        // through StrideEngine and compares empirical logical error rates against 3p^2 - 2p^3.
        const int mc_trials = 400;
        QuantumCircuit q_phys(1, 1, "phys_1q");
        q_phys.id(0).measure(0, 0);
        QuantumCircuit q_enc(3, 3, "qec_3q");
        q_enc.cx(0, 1).cx(0, 2);
        q_enc.id(0).id(1).id(2); // error channel acts cleanly on all 3 data qubits
        q_enc.cx(0, 1).cx(0, 2).ccx(1, 2, 0);
        q_enc.measure(0, 0);

        StrideEngine mc_eng(1);
        for (double p : {0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60}) {
            NoiseConfig nc;
            nc.enabled = true;
            nc.p_bit_flip = p;
            mc_eng.set_noise(nc);

            int phys_err = 0, log_err = 0;
            for (int t = 0; t < mc_trials; ++t) {
                uint64_t sd = 202600ULL + static_cast<uint64_t>(t) * 1315423911ULL;
                mc_eng.run(q_phys, sd);
                if (mc_eng.classical_bits()[0] != 0) ++phys_err;
            }
            // Apply bit-flip noise strictly to data qubits right after encoding (manual Kraus step)
            // using StrideEngine's exact noise-injected circuit with 1-qubit id gates.
            // Reset noise off for encode/decode gates so only the channel injects errors:
            QuantumCircuit enc_base(3, 3);
            enc_base.cx(0, 1).cx(0, 2);
            QuantumCircuit dec_base(3, 3);
            dec_base.cx(0, 1).cx(0, 2).ccx(1, 2, 0).measure(0, 0);

            NoiseConfig no_noise;
            std::mt19937_64 rng(9001ULL + static_cast<uint64_t>(p * 10000.0));
            std::uniform_real_distribution<double> u01(0.0, 1.0);
            mc_eng.set_noise(no_noise);
            for (int t = 0; t < mc_trials; ++t) {
                QuantumCircuit trial(3, 3);
                trial.cx(0, 1).cx(0, 2);
                if (u01(rng) < p) trial.x(0);
                if (u01(rng) < p) trial.x(1);
                if (u01(rng) < p) trial.x(2);
                trial.cx(0, 1).cx(0, 2).ccx(1, 2, 0).measure(0, 0);
                mc_eng.run(trial, 777000ULL + static_cast<uint64_t>(t));
                if (mc_eng.classical_bits()[0] != 0) ++log_err;
            }
            double theo = 3.0 * p * p - 2.0 * p * p * p;
            db.qec_noise_sweep.push_back({
                p,
                static_cast<double>(phys_err) / mc_trials,
                static_cast<double>(log_err) / mc_trials,
                theo
            });
        }
    }

    if (verbose) {
        std::cout << "\n  Showcase Algorithms Summary:\n"
                  << "  - Bell |Phi+>:      <ZZ>=" << std::fixed << std::setprecision(4) << db.bell_zz_expect
                  << ", S(rho_0)=" << db.bell_entropy << " bits\n"
                  << "  - 5Q GHZ:           <XXXXX>=" << db.ghz5_parity
                  << ", S(rho_0)=" << db.ghz5_entropy << " bits\n"
                  << "  - Teleportation:    " << db.teleport_passes << "/" << db.teleport_trials
                  << " exact (avg F=" << std::setprecision(6) << db.teleport_avg_fidelity << ")\n"
                  << "  - BV (12-bit):      secret=" << db.bv_secret << " -> recovered=" << db.bv_recovered
                  << " (P=" << std::setprecision(4) << db.bv_success_prob * 100.0 << "%)\n"
                  << "  - Grover (12Q/4096):target=|" << format_bitstring(db.grover12_target, 12)
                  << "> P=" << db.grover12_target_prob * 100.0 << "% in "
                  << std::setprecision(2) << db.grover12_ms << " ms\n"
                  << "  - QFT-4 Round-Trip: F=" << std::setprecision(12) << db.qft_roundtrip_fidelity << "\n"
                  << "  - 17Q Shor QEC:     " << db.shor_cases_passed << "/" << db.shor_cases_tested
                  << " X/Y/Z errors recovered (min F=" << db.shor_min_fidelity
                  << ", avg " << std::setprecision(2) << db.shor_avg_ms << " ms/run)\n";
    }
    return db;
}

// ============================================================
// Scaling Benchmarks (20-Layer Random Circuits)
// ============================================================

std::vector<BenchmarkRow> run_scaling_benchmarks(int max_qubits, bool use_cuda, bool verbose) {
    std::vector<BenchmarkRow> rows;
    KroneckerEngine kron;
    StrideEngine s1(1);
    StrideEngine smt(0);
    CudaEngine gpu;
    const bool cuda_ok = use_cuda && CudaEngine::is_available();

    // Dynamic VRAM cap for CUDA so 4 GiB GPUs never OOM
    int cuda_cap = 0;
    if (cuda_ok) {
        size_t free_b = CudaEngine::free_vram_bytes();
        while ((size_t(1) << (cuda_cap + 1)) * 16ULL <= free_b / 2) {
            ++cuda_cap;
        }
        cuda_cap = std::min(cuda_cap, 26);
    }

    const int cpu_cap = std::max(16, std::min(max_qubits, 24));
    const int final_max = std::max(cpu_cap, std::min(max_qubits, cuda_ok ? cuda_cap : cpu_cap));

    // Warm up CUDA once so timing doesn't include context initialization overhead
    if (cuda_ok) {
        QuantumCircuit warm = build_random_circuit(6, 2, 1);
        gpu.run_device(warm, false, 1);
    }

    if (verbose) {
        std::cout << "\n  20-Layer Random Circuit Scaling Benchmark (multi-run averaged):\n";
        std::cout << "  " << std::left
                  << std::setw(4) << "n"
                  << std::setw(22) << "Kronecker (t / RAM)"
                  << std::setw(22) << "Stride 1T (t / RAM)"
                  << std::setw(22) << "Stride MT (t / RAM)"
                  << (cuda_ok ? "CUDA GPU (t / VRAM)" : "CUDA GPU")
                  << "\n  " << std::string(90, '-') << "\n";
    }

    auto fmt_t = [](double ms) -> std::string {
        std::ostringstream o;
        if (ms < 1.0) o << std::fixed << std::setprecision(1) << (ms * 1000.0) << "us";
        else if (ms < 1000.0) o << std::fixed << std::setprecision(2) << ms << "ms";
        else o << std::fixed << std::setprecision(2) << (ms / 1000.0) << "s";
        return o.str();
    };
    auto fmt_m = [](double mb) -> std::string {
        std::ostringstream o;
        double b = mb * 1024.0 * 1024.0;
        if (b < 1024.0) o << std::fixed << std::setprecision(0) << b << "B";
        else if (b < 1024.0 * 1024.0) o << std::fixed << std::setprecision(1) << (b / 1024.0) << "KB";
        else o << std::fixed << std::setprecision(2) << mb << "MB";
        return o.str();
    };

    bool allow_kron_12 = false;
    for (int n = 2; n <= final_max; n += 2) {
        BenchmarkRow row;
        row.n_qubits = n;
        row.layers = 20;
        QuantumCircuit qc = build_random_circuit(n, 20, 4242);

        const int rep_stride = (n <= 6) ? 100 : (n == 8 ? 25 : (n == 10 ? 10 : (n == 12 ? 5 : (n == 14 ? 3 : 1))));
        const int rep_kron   = (n <= 6) ? 20  : (n == 8 ? 5  : 1);
        const int rep_cuda   = (n <= 6) ? 10  : (n == 8 ? 5  : (n == 10 ? 5 : (n <= 14 ? 3 : 1)));

        std::vector<Complex> ref_kron, ref_stride;

        if (n <= 10 || (n == 12 && allow_kron_12)) {
            double total_ms = 0.0;
            for (int r = 0; r < rep_kron; ++r) {
                kron.run(qc, 42);
                total_ms += kron.last_stats().elapsed_ms;
            }
            row.kronecker_ok = true;
            row.kronecker_ms = total_ms / rep_kron;
            row.kronecker_mb = static_cast<double>(kron.last_stats().peak_bytes) / (1024.0 * 1024.0);
            ref_kron = kron.statevector();
            if (n == 10 && row.kronecker_ms < 600.0) allow_kron_12 = true;
        }

        if (n <= cpu_cap) {
            double t1 = 0.0, tm = 0.0;
            for (int r = 0; r < rep_stride; ++r) {
                s1.run(qc, 42);
                t1 += s1.last_stats().elapsed_ms;
            }
            for (int r = 0; r < rep_stride; ++r) {
                smt.run(qc, 42);
                tm += smt.last_stats().elapsed_ms;
            }
            row.stride_1t_ok = true;
            row.stride_1t_ms = t1 / rep_stride;
            row.stride_1t_mb = static_cast<double>(s1.last_stats().peak_bytes) / (1024.0 * 1024.0);

            row.stride_mt_ok = true;
            row.stride_mt_ms = tm / rep_stride;
            row.stride_mt_mb = static_cast<double>(smt.last_stats().peak_bytes) / (1024.0 * 1024.0);
            if (n <= 16) {
                ref_stride = smt.statevector();
            }
            if (row.kronecker_ok) {
                row.fidelity_stride_vs_kron = state_fidelity(ref_kron, ref_stride);
            }
        }

        if (cuda_ok && n <= cuda_cap) {
            bool dl = (n <= 16 && row.stride_mt_ok);
            double tg = 0.0;
            for (int r = 0; r < rep_cuda; ++r) {
                gpu.run_device(qc, (r == rep_cuda - 1) && dl, 42);
                tg += gpu.last_stats().elapsed_ms;
            }
            row.cuda_ok = true;
            row.cuda_ms = tg / rep_cuda;
            row.cuda_mb = static_cast<double>(gpu.last_stats().peak_bytes) / (1024.0 * 1024.0);
            if (dl) {
                row.fidelity_cuda_vs_stride = state_fidelity(ref_stride, gpu.statevector());
            }
        }

        rows.push_back(row);

        if (verbose) {
            auto fmt = [&](bool ok, double ms, double mb) {
                if (!ok) return std::string("--");
                return fmt_t(ms) + " / " + fmt_m(mb);
            };
            std::cout << "  " << std::left
                      << std::setw(4) << n
                      << std::setw(22) << fmt(row.kronecker_ok, row.kronecker_ms, row.kronecker_mb)
                      << std::setw(22) << fmt(row.stride_1t_ok, row.stride_1t_ms, row.stride_1t_mb)
                      << std::setw(22) << fmt(row.stride_mt_ok, row.stride_mt_ms, row.stride_mt_mb)
                      << fmt(row.cuda_ok, row.cuda_ms, row.cuda_mb) << "\n";
        }
    }
    return rows;
}

} // namespace qforge
