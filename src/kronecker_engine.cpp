#include "qforge/kronecker_engine.hpp"

#include <algorithm>
#include <chrono>
#include <random>
#include <stdexcept>

namespace qforge {

namespace {

using DenseMat = std::vector<Complex>;

constexpr size_t kZero = 0;

Mat2 mat2_eye() {
    return {{{Complex(1, 0), Complex(0, 0)}, {Complex(0, 0), Complex(1, 0)}}};
}

Mat2 mat2_p0() {
    return {{{Complex(1, 0), Complex(0, 0)}, {Complex(0, 0), Complex(0, 0)}}};
}

Mat2 mat2_p1() {
    return {{{Complex(0, 0), Complex(0, 0)}, {Complex(0, 0), Complex(1, 0)}}};
}

Mat2 mat2_sub_eye(const Mat2& u) {
    return {{{u.m[0][0] - Complex(1.0, 0.0), u.m[0][1]},
             {u.m[1][0], u.m[1][1] - Complex(1.0, 0.0)}}};
}

inline bool is_nonzero(const Complex& c) {
    return c.real() != 0.0 || c.imag() != 0.0;
}

// Compute dense little-endian Kronecker product (A (x) B) into pre-allocated dst.
// Skips zero entries in A and B so sparse projectors remain fast while still materializing
// the genuine full 2^n x 2^n matrix in memory.
void kron_into(
    const DenseMat& A,
    size_t da,
    const Mat2& B,
    DenseMat& dst) {
    const size_t d = da * 2;
    std::fill_n(dst.begin(), d * d, Complex(0.0, 0.0));
    const Complex b00 = B.m[0][0], b01 = B.m[0][1];
    const Complex b10 = B.m[1][0], b11 = B.m[1][1];
    const bool nb00 = is_nonzero(b00), nb01 = is_nonzero(b01);
    const bool nb10 = is_nonzero(b10), nb11 = is_nonzero(b11);

    for (size_t rA = 0; rA < da; ++rA) {
        const size_t r0 = (rA * 2) * d;
        const size_t r1 = r0 + d;
        const size_t a_row = rA * da;
        for (size_t cA = 0; cA < da; ++cA) {
            const Complex a = A[a_row + cA];
            if (!is_nonzero(a)) continue;
            const size_t c0 = cA * 2;
            if (nb00) dst[r0 + c0]     = a * b00;
            if (nb01) dst[r0 + c0 + 1] = a * b01;
            if (nb10) dst[r1 + c0]     = a * b10;
            if (nb11) dst[r1 + c0 + 1] = a * b11;
        }
    }
}

// Folds per-qubit 2x2 matrices from MSB (q = n-1) down to LSB (q = 0) using ping-pong buffers.
// Returns pointer to whichever buffer holds the final dim x dim dense matrix.
DenseMat* build_kron_chain_buffered(
    const std::vector<Mat2>& ops,
    int n_qubits,
    DenseMat& bufA,
    DenseMat& bufB) {
    const Mat2& top = ops[static_cast<size_t>(n_qubits - 1)];
    bufA[0] = top.m[0][0];
    bufA[1] = top.m[0][1];
    bufA[2] = top.m[1][0];
    bufA[3] = top.m[1][1];

    DenseMat* cur = &bufA;
    DenseMat* nxt = &bufB;
    size_t dim = 2;
    for (int q = n_qubits - 2; q >= 0; --q) {
        kron_into(*cur, dim, ops[static_cast<size_t>(q)], *nxt);
        std::swap(cur, nxt);
        dim *= 2;
    }
    return cur;
}

// Accumulates dense Kronecker chain into target matrix using scratch buffers.
void build_operator_buffered(
    const Instruction& inst,
    int n_qubits,
    DenseMat& bufA,
    DenseMat& bufB,
    DenseMat& acc,
    const DenseMat*& out_ptr,
    bool& used_projector_pair) {
    const size_t dim = size_t(1) << n_qubits;
    const size_t total = dim * dim;
    used_projector_pair = false;

    if (inst.type == GateType::SWAP || inst.type == GateType::ISWAP || inst.type == GateType::CSWAP) {
        std::fill_n(bufA.begin(), total, Complex(0.0, 0.0));
        const uint64_t ba = 1ULL << inst.targets[0];
        const uint64_t bb = 1ULL << inst.targets[1];
        uint64_t ctrl_mask = 0;
        for (int c : inst.controls) ctrl_mask |= (1ULL << c);
        const Complex swap_val = (inst.type == GateType::ISWAP) ? Complex(0.0, 1.0) : Complex(1.0, 0.0);
        for (size_t col = 0; col < dim; ++col) {
            if (((col & ctrl_mask) == ctrl_mask) && (((col & ba) != 0) != ((col & bb) != 0))) {
                size_t row = col ^ ba ^ bb;
                bufA[row * dim + col] = swap_val;
            } else {
                bufA[col * dim + col] = Complex(1.0, 0.0);
            }
        }
        out_ptr = &bufA;
        return;
    }

    const Mat2 I2 = mat2_eye();
    const Mat2 P0 = mat2_p0();
    const Mat2 P1 = mat2_p1();

    if (inst.controls.empty()) {
        std::vector<Mat2> ops(static_cast<size_t>(n_qubits), I2);
        ops[static_cast<size_t>(inst.targets[0])] = single_qubit_matrix(inst);
        out_ptr = build_kron_chain_buffered(ops, n_qubits, bufA, bufB);
        return;
    }

    used_projector_pair = true;
    const Mat2 u2 = single_qubit_matrix(inst);
    if (inst.controls.size() == 1) {
        // Explicit projector decomposition: CU = (P0 on c) + (P1 on c, U on t)
        std::vector<Mat2> ops0(static_cast<size_t>(n_qubits), I2);
        ops0[static_cast<size_t>(inst.controls[0])] = P0;
        DenseMat* t0 = build_kron_chain_buffered(ops0, n_qubits, bufA, bufB);
        std::copy_n(t0->begin(), total, acc.begin());

        std::vector<Mat2> ops1(static_cast<size_t>(n_qubits), I2);
        ops1[static_cast<size_t>(inst.controls[0])] = P1;
        ops1[static_cast<size_t>(inst.targets[0])] = u2;
        DenseMat* t1 = build_kron_chain_buffered(ops1, n_qubits, bufA, bufB);
        for (size_t i = kZero; i < total; ++i) {
            acc[i] += (*t1)[i];
        }
        out_ptr = &acc;
        return;
    }

    // Multi-controlled gate: MCU = I_full + (P1 on all controls) (x) (U - I on target)
    std::vector<Mat2> ops(static_cast<size_t>(n_qubits), I2);
    for (int c : inst.controls) ops[static_cast<size_t>(c)] = P1;
    ops[static_cast<size_t>(inst.targets[0])] = mat2_sub_eye(u2);
    DenseMat* delta = build_kron_chain_buffered(ops, n_qubits, bufA, bufB);
    for (size_t i = 0; i < dim; ++i) {
        (*delta)[i * dim + i] += Complex(1.0, 0.0);
    }
    out_ptr = delta;
}

void mat_vec_mul(const DenseMat& M, const std::vector<Complex>& v, std::vector<Complex>& out) {
    const size_t dim = v.size();
    for (size_t r = 0; r < dim; ++r) {
        Complex acc(0.0, 0.0);
        const size_t off = r * dim;
        for (size_t c = 0; c < dim; ++c) {
            acc += M[off + c] * v[c];
        }
        out[r] = acc;
    }
}

} // namespace

DenseMat KroneckerEngine::build_operator(const Instruction& inst, int n_qubits) {
    if (n_qubits > MAX_QUBITS) {
        throw std::runtime_error(
            "KroneckerEngine capped at " + std::to_string(MAX_QUBITS) +
            " qubits to avoid dense O(2^2n) RAM exhaustion");
    }
    const size_t dim = size_t(1) << n_qubits;
    DenseMat bufA(dim * dim, Complex(0.0, 0.0));
    DenseMat bufB(dim * dim, Complex(0.0, 0.0));
    DenseMat acc;
    if (inst.controls.size() == 1) acc.resize(dim * dim, Complex(0.0, 0.0));
    const DenseMat* out_ptr = nullptr;
    bool used_pair = false;
    build_operator_buffered(inst, n_qubits, bufA, bufB, acc, out_ptr, used_pair);
    return *out_ptr;
}

double KroneckerEngine::dense_pauli_expectation(
    const std::vector<Complex>& psi,
    int n_qubits,
    const std::string& pauli_str) {
    const Mat2 I2 = mat2_eye();
    const Mat2 X2 = {{{Complex(0, 0), Complex(1, 0)}, {Complex(1, 0), Complex(0, 0)}}};
    const Mat2 Y2 = {{{Complex(0, 0), Complex(0, -1)}, {Complex(0, 1), Complex(0, 0)}}};
    const Mat2 Z2 = {{{Complex(1, 0), Complex(0, 0)}, {Complex(0, 0), Complex(-1, 0)}}};

    std::vector<Mat2> ops(static_cast<size_t>(n_qubits), I2);
    for (int k = 0; k < n_qubits; ++k) {
        int q = n_qubits - 1 - k;
        char ch = pauli_str[static_cast<size_t>(k)];
        if (ch == 'X' || ch == 'x') ops[static_cast<size_t>(q)] = X2;
        else if (ch == 'Y' || ch == 'y') ops[static_cast<size_t>(q)] = Y2;
        else if (ch == 'Z' || ch == 'z') ops[static_cast<size_t>(q)] = Z2;
    }
    const size_t dim = size_t(1) << n_qubits;
    DenseMat bufA(dim * dim, Complex(0.0, 0.0));
    DenseMat bufB(dim * dim, Complex(0.0, 0.0));
    DenseMat* O = build_kron_chain_buffered(ops, n_qubits, bufA, bufB);
    std::vector<Complex> tmp(psi.size());
    mat_vec_mul(*O, psi, tmp);
    return inner_product(psi, tmp).real();
}

void KroneckerEngine::run(const QuantumCircuit& circuit, uint64_t seed) {
    const int n = circuit.num_qubits();
    if (n > MAX_QUBITS) {
        throw std::runtime_error(
            "KroneckerEngine capped at " + std::to_string(MAX_QUBITS) +
            " qubits (dense 2^" + std::to_string(n) + "x2^" + std::to_string(n) +
            " matrix would exhaust RAM)");
    }

    auto t0 = std::chrono::steady_clock::now();
    const size_t dim = size_t(1) << n;
    const size_t mat_elems = dim * dim;

    psi_.assign(dim, Complex(0.0, 0.0));
    psi_[0] = Complex(1.0, 0.0);
    std::vector<Complex> scratch(dim, Complex(0.0, 0.0));
    clbits_.assign(static_cast<size_t>(circuit.num_clbits()), 0);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    bool has_unitary = false;
    bool has_1ctrl = false;
    for (const auto& op : circuit.instructions()) {
        if (op.is_unitary()) {
            has_unitary = true;
            if (op.controls.size() == 1 && op.type != GateType::CSWAP) has_1ctrl = true;
        }
    }

    // Pre-allocate reusable dense matrices ONCE per circuit (eliminates per-gate OS mmap thrashing)
    DenseMat bufA;
    DenseMat bufB;
    DenseMat acc;
    size_t peak_bytes = sizeof(Complex) * (dim * 2);
    if (has_unitary) {
        bufA.resize(mat_elems, Complex(0.0, 0.0));
        bufB.resize(mat_elems, Complex(0.0, 0.0));
        peak_bytes += sizeof(Complex) * mat_elems * 2;
        if (has_1ctrl) {
            acc.resize(mat_elems, Complex(0.0, 0.0));
            peak_bytes += sizeof(Complex) * mat_elems;
        }
    }

    for (const auto& op : circuit.instructions()) {
        if (op.type == GateType::BARRIER) continue;
        if (op.has_condition) {
            if (clbits_[static_cast<size_t>(op.cond_clbit)] != op.cond_value) continue;
        }
        if (op.type == GateType::MEASURE || op.type == GateType::RESET) {
            int q = op.targets[0];
            uint64_t bit = 1ULL << q;
            double p1 = 0.0;
            for (size_t i = 0; i < dim; ++i) {
                if (i & bit) p1 += std::norm(psi_[i]);
            }
            int outcome = (u01(rng) < p1) ? 1 : 0;
            if (op.type == GateType::MEASURE && op.clbit >= 0) {
                clbits_[static_cast<size_t>(op.clbit)] = outcome;
            }
            double norm = std::sqrt(outcome ? p1 : (1.0 - p1));
            double inv_norm = (norm > 1e-15) ? (1.0 / norm) : 0.0;
            for (size_t i = 0; i < dim; ++i) {
                int b = (i & bit) ? 1 : 0;
                if (b == outcome) psi_[i] *= inv_norm;
                else psi_[i] = Complex(0.0, 0.0);
            }
            if (op.type == GateType::RESET && outcome == 1) {
                for (size_t i = 0; i < dim; ++i) {
                    if (i & bit) {
                        size_t j = i ^ bit;
                        psi_[j] = psi_[i];
                        psi_[i] = Complex(0.0, 0.0);
                    }
                }
            }
            continue;
        }

        const DenseMat* U = nullptr;
        bool used_pair = false;
        build_operator_buffered(op, n, bufA, bufB, acc, U, used_pair);
        mat_vec_mul(*U, psi_, scratch);
        psi_.swap(scratch);
    }

    auto t1 = std::chrono::steady_clock::now();
    stats_.engine_name = name();
    stats_.num_qubits = n;
    stats_.num_gates = circuit.gate_count();
    stats_.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    stats_.state_bytes = sizeof(Complex) * dim;
    stats_.peak_bytes = peak_bytes;
    stats_.threads_used = 1;
}

} // namespace qforge
