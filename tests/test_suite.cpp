#include "qforge/algorithms.hpp"
#include "qforge/cuda_engine.hpp"
#include "qforge/engine.hpp"
#include "qforge/kronecker_engine.hpp"
#include "qforge/stride_engine.hpp"

#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <string>

using namespace qforge;

namespace {

int g_pass = 0;
int g_fail = 0;

void expect_true(const std::string& name, bool cond, const std::string& detail = "") {
    if (cond) {
        ++g_pass;
        std::cout << "[PASS] " << name << "\n";
    } else {
        ++g_fail;
        std::cout << "[FAIL] " << name << (detail.empty() ? "" : (" — " + detail)) << "\n";
    }
}

void expect_close(const std::string& name, double got, double want, double tol = 1e-12) {
    double err = std::abs(got - want);
    if (err <= tol) {
        ++g_pass;
        std::cout << "[PASS] " << name << " (err=" << std::scientific << std::setprecision(2) << err << ")\n";
    } else {
        ++g_fail;
        std::cout << "[FAIL] " << name << " got=" << std::setprecision(12) << got
                  << " want=" << want << " err=" << err << "\n";
    }
}

} // namespace

int main() {
    std::cout << "=== QForge Automated Unit & Fidelity Test Suite ===\n";
    KroneckerEngine kron;
    StrideEngine s1(1);
    StrideEngine smt(0);

    // 1. Little-endian ordering check: H(0) on 2 qubits gives (|00> + |01>)/sqrt(2), NOT (|00> + |10>)/sqrt(2)
    {
        QuantumCircuit qc(2, 2);
        qc.h(0);
        kron.run(qc);
        s1.run(qc);
        expect_close("Little-endian H(0) |00> prob", std::norm(s1.statevector()[0]), 0.5);
        expect_close("Little-endian H(0) |01> prob", std::norm(s1.statevector()[1]), 0.5);
        expect_close("Little-endian H(0) |10> prob", std::norm(s1.statevector()[2]), 0.0);
        expect_close("Little-endian H(0) Kron==Stride", state_fidelity(kron.statevector(), s1.statevector()), 1.0);
    }

    // 2. Non-adjacent controlled gates (CX(0,3), CX(3,0), CCX(0,3,1), SWAP(0,3), CSWAP(2,0,3), CP)
    {
        QuantumCircuit qc(4, 4);
        qc.h(0).ry(0.7, 1).rx(1.1, 2).rz(0.5, 3);
        qc.cx(0, 3).cx(3, 0).cz(1, 3).cp(0.9, 2, 0);
        qc.ccx(0, 3, 1).swap(0, 3).cswap(2, 0, 3).iswap(1, 2);
        qc.cy(0, 2).ch(3, 1).crx(0.4, 0, 1).cry(0.6, 1, 3).crz(0.8, 2, 0);
        qc.u3(0.3, 0.5, 0.7, 2).sx(0).s(1).sdg(1).t(2).tdg(2);
        kron.run(qc);
        s1.run(qc);
        smt.run(qc);
        expect_close("All-gates 4Q Stride(1T) vs Kronecker", state_fidelity(kron.statevector(), s1.statevector()), 1.0);
        expect_close("All-gates 4Q Stride(MT) vs Kronecker", state_fidelity(kron.statevector(), smt.statevector()), 1.0);
        expect_close("Statevector unitarity norm", state_norm_sq(smt.statevector()), 1.0);
        if (CudaEngine::is_available()) {
            CudaEngine gpu;
            gpu.run(qc);
            expect_close("All-gates 4Q CUDA vs Kronecker", state_fidelity(kron.statevector(), gpu.statevector()), 1.0);
        }
    }

    // 3. Multi-qubit Stride(MT) parallelism test (n = 15 >= parallel threshold)
    {
        QuantumCircuit qc = build_random_circuit(15, 6, 31415);
        s1.run(qc);
        smt.run(qc);
        expect_close("15Q Parallel Stride(MT) vs Stride(1T)", state_fidelity(s1.statevector(), smt.statevector()), 1.0);
        expect_close("15Q Norm preservation", state_norm_sq(smt.statevector()), 1.0);
        if (CudaEngine::is_available()) {
            CudaEngine gpu;
            gpu.run(qc);
            expect_close("15Q CUDA GPU vs Stride(1T)", state_fidelity(s1.statevector(), gpu.statevector()), 1.0);
        }
    }

    // 4. Matrix-free Pauli expectation vs dense Kronecker operator
    {
        QuantumCircuit qc = build_random_circuit(4, 10, 777);
        s1.run(qc);
        const auto& psi = s1.statevector();
        for (const char* p : {"IIII", "ZIII", "IIIZ", "XXXX", "YYYY", "ZZZZ", "XYZI", "ZYIX"}) {
            double fast = pauli_expectation(psi, 4, p);
            double dense = KroneckerEngine::dense_pauli_expectation(psi, 4, p);
            expect_close(std::string("Pauli <") + p + ">", fast, dense);
        }
        if (CudaEngine::is_available()) {
            CudaEngine gpu;
            gpu.run(qc);
            for (const char* p : {"XXXX", "YYYY", "ZZZZ", "XYZI"}) {
                double gp = gpu.pauli_expectation_gpu(p);
                double dense = KroneckerEngine::dense_pauli_expectation(psi, 4, p);
                expect_close(std::string("CUDA Pauli <") + p + ">", gp, dense);
            }
        }
    }

    // 5. Bloch vector & entanglement entropy
    {
        QuantumCircuit yplus(1, 1);
        yplus.h(0).s(0); // |+i> -> Bloch (0, +1, 0)
        s1.run(yplus);
        auto b = bloch_vector(s1.statevector(), 1, 0);
        expect_close("|+i> Bloch X", b[0], 0.0);
        expect_close("|+i> Bloch Y", b[1], 1.0);
        expect_close("|+i> Bloch Z", b[2], 0.0);
        expect_close("|+i> Separable entropy", entanglement_entropy(s1.statevector(), 1, 0), 0.0);

        s1.run(build_bell_circuit());
        expect_close("Bell |Phi+> Entanglement entropy", entanglement_entropy(s1.statevector(), 2, 0), 1.0);
    }

    // 6. Verify suite (includes Teleportation, QFT round-trip, OpenQASM 2.0 round-trip)
    auto vres = run_verification_suite(CudaEngine::is_available(), false);
    for (const auto& r : vres) {
        expect_true(r.name + " [" + r.comparison + "]", r.passed,
                    "metric=" + std::to_string(r.metric_value));
    }

    // 7. 17-qubit Shor QEC full X/Y/Z error correction check
    {
        const double ry = 0.91, rz = 1.44;
        QuantumCircuit ref(1, 1);
        ref.ry(ry, 0).rz(rz, 0);
        s1.run(ref);
        auto tb = bloch_vector(s1.statevector(), 1, 0);
        bool all_ok = true;
        for (int q = 0; q < 9; ++q) {
            for (char p : {'X', 'Y', 'Z'}) {
                QuantumCircuit sh = build_shor_qec_circuit(ry, rz, q, p);
                smt.run(sh, 100 + static_cast<uint64_t>(q));
                auto ob = bloch_vector(smt.statevector(), 17, 0);
                double f = 0.5 * (1.0 + tb[0] * ob[0] + tb[1] * ob[1] + tb[2] * ob[2]);
                if (f < 1.0 - 1e-11) all_ok = false;
            }
        }
        expect_true("17-Qubit Shor [[9,1,3]] recovers all 27 single-qubit X/Y/Z errors", all_ok);
    }

    // 8. Run noisy shot simulation sanity check
    {
        StrideEngine noisy(1);
        NoiseConfig nc;
        nc.enabled = true;
        nc.p_depol_1q = 0.05;
        nc.p_depol_2q = 0.08;
        noisy.set_noise(nc);
        auto counts = noisy.run_shots(build_bell_circuit(), 400, 42);
        int total = 0;
        for (const auto& kv : counts) total += kv.second;
        expect_true("Noisy Monte Carlo trajectory shots sum == 400", total == 400);
    }

    std::cout << "\n=== Summary: " << g_pass << " PASSED, " << g_fail << " FAILED ===\n";
    return g_fail == 0 ? 0 : 1;
}
