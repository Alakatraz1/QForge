#include "qforge/cuda_engine.hpp"

#include <cuda_runtime.h>

#include <chrono>
#include <cmath>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace qforge {

namespace {

inline void cuda_check(cudaError_t err, const char* msg) {
    if (err != cudaSuccess) {
        throw std::runtime_error(std::string("CUDA error (") + msg + "): " + cudaGetErrorString(err));
    }
}

__device__ __forceinline__ double2 c_mul(double2 a, double2 b) {
    return make_double2(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x);
}

__device__ __forceinline__ double2 c_add(double2 a, double2 b) {
    return make_double2(a.x + b.x, a.y + b.y);
}

__device__ __forceinline__ double c_norm2(double2 a) {
    return a.x * a.x + a.y * a.y;
}

__global__ void k_apply_1q(
    double2* psi,
    uint64_t pairs,
    uint64_t stride,
    uint64_t low_mask,
    double2 u00,
    double2 u01,
    double2 u10,
    double2 u11) {
    uint64_t p = static_cast<uint64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (p >= pairs) return;
    uint64_t i0 = ((p & ~low_mask) << 1) | (p & low_mask);
    uint64_t i1 = i0 | stride;
    double2 a = psi[i0];
    double2 b = psi[i1];
    psi[i0] = c_add(c_mul(u00, a), c_mul(u01, b));
    psi[i1] = c_add(c_mul(u10, a), c_mul(u11, b));
}

__global__ void k_apply_mc1q(
    double2* psi,
    uint64_t pairs,
    uint64_t stride,
    uint64_t low_mask,
    uint64_t ctrl_mask,
    double2 u00,
    double2 u01,
    double2 u10,
    double2 u11) {
    uint64_t p = static_cast<uint64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (p >= pairs) return;
    uint64_t i0 = ((p & ~low_mask) << 1) | (p & low_mask);
    if ((i0 & ctrl_mask) != ctrl_mask) return;
    uint64_t i1 = i0 | stride;
    double2 a = psi[i0];
    double2 b = psi[i1];
    psi[i0] = c_add(c_mul(u00, a), c_mul(u01, b));
    psi[i1] = c_add(c_mul(u10, a), c_mul(u11, b));
}

__global__ void k_apply_swap(
    double2* psi,
    uint64_t dim,
    uint64_t ba,
    uint64_t bb,
    uint64_t ctrl_mask,
    int is_iswap) {
    uint64_t i = static_cast<uint64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= dim) return;
    if ((i & ba) != 0ULL || (i & bb) == 0ULL) return;
    if ((i & ctrl_mask) != ctrl_mask) return;
    uint64_t j = i ^ ba ^ bb;
    double2 va = psi[i];
    double2 vb = psi[j];
    if (is_iswap) {
        psi[i] = make_double2(-vb.y, vb.x);
        psi[j] = make_double2(-va.y, va.x);
    } else {
        psi[i] = vb;
        psi[j] = va;
    }
}

__global__ void k_prob_qubit1(
    const double2* psi,
    uint64_t pairs,
    uint64_t stride,
    uint64_t low_mask,
    double* block_sums) {
    __shared__ double sdata[256];
    uint64_t tid = threadIdx.x;
    uint64_t p = static_cast<uint64_t>(blockIdx.x) * blockDim.x + tid;
    double val = 0.0;
    if (p < pairs) {
        uint64_t i0 = ((p & ~low_mask) << 1) | (p & low_mask);
        val = c_norm2(psi[i0 | stride]);
    }
    sdata[tid] = val;
    __syncthreads();
    for (unsigned s = 128; s > 0; s >>= 1) {
        if (tid < s) sdata[tid] += sdata[tid + s];
        __syncthreads();
    }
    if (tid == 0) block_sums[blockIdx.x] = sdata[0];
}

__global__ void k_collapse_qubit(
    double2* psi,
    uint64_t pairs,
    uint64_t stride,
    uint64_t low_mask,
    int outcome,
    int do_reset,
    double inv_norm) {
    uint64_t p = static_cast<uint64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (p >= pairs) return;
    uint64_t i0 = ((p & ~low_mask) << 1) | (p & low_mask);
    uint64_t i1 = i0 | stride;
    if (outcome == 0) {
        psi[i0].x *= inv_norm;
        psi[i0].y *= inv_norm;
        psi[i1] = make_double2(0.0, 0.0);
    } else if (do_reset) {
        psi[i0] = make_double2(psi[i1].x * inv_norm, psi[i1].y * inv_norm);
        psi[i1] = make_double2(0.0, 0.0);
    } else {
        psi[i0] = make_double2(0.0, 0.0);
        psi[i1].x *= inv_norm;
        psi[i1].y *= inv_norm;
    }
}

__global__ void k_pauli_expect(
    const double2* psi,
    uint64_t dim,
    uint64_t x_mask,
    uint64_t z_mask,
    double2* block_sums) {
    __shared__ double sx[256];
    __shared__ double sy[256];
    uint64_t tid = threadIdx.x;
    uint64_t i = static_cast<uint64_t>(blockIdx.x) * blockDim.x + tid;
    double rx = 0.0, ry = 0.0;
    if (i < dim) {
        uint64_t j = i ^ x_mask;
        double sgn = (__popcll(j & z_mask) & 1) ? -1.0 : 1.0;
        double2 a = psi[i];
        double2 b = psi[j];
        // conj(a) * (sgn * b)
        rx = sgn * (a.x * b.x + a.y * b.y);
        ry = sgn * (a.x * b.y - a.y * b.x);
    }
    sx[tid] = rx;
    sy[tid] = ry;
    __syncthreads();
    for (unsigned s = 128; s > 0; s >>= 1) {
        if (tid < s) {
            sx[tid] += sx[tid + s];
            sy[tid] += sy[tid + s];
        }
        __syncthreads();
    }
    if (tid == 0) block_sums[blockIdx.x] = make_double2(sx[0], sy[0]);
}

inline double2 to_d2(Complex c) {
    return make_double2(c.real(), c.imag());
}

} // namespace

bool CudaEngine::is_compiled() {
    return true;
}

bool CudaEngine::is_available() {
    int count = 0;
    cudaError_t err = cudaGetDeviceCount(&count);
    return (err == cudaSuccess && count > 0);
}

void CudaEngine::fill_hardware_info(HardwareInfo& info) {
    info.cuda_compiled = true;
    int count = 0;
    if (cudaGetDeviceCount(&count) != cudaSuccess || count <= 0) {
        info.cuda_available = false;
        return;
    }
    cudaDeviceProp prop{};
    if (cudaGetDeviceProperties(&prop, 0) != cudaSuccess) {
        info.cuda_available = false;
        return;
    }
    int rt_ver = 0;
    cudaRuntimeGetVersion(&rt_ver);
    info.cuda_available = true;
    info.gpu_name = prop.name;
    info.gpu_vram_mb = static_cast<int>(prop.totalGlobalMem / (1024ULL * 1024ULL));
    info.gpu_compute_major = prop.major;
    info.gpu_compute_minor = prop.minor;
    info.gpu_sm_count = prop.multiProcessorCount;
    info.cuda_runtime_version = rt_ver;
}

size_t CudaEngine::free_vram_bytes() {
    if (!is_available()) return 0;
    size_t free_b = 0, total_b = 0;
    if (cudaMemGetInfo(&free_b, &total_b) != cudaSuccess) return 0;
    return free_b;
}

void CudaEngine::run(const QuantumCircuit& circuit, uint64_t seed) {
    run_device(circuit, true, seed);
}

void CudaEngine::run_device(const QuantumCircuit& circuit, bool download_state, uint64_t seed) {
    if (!is_available()) {
        throw std::runtime_error("No CUDA-capable NVIDIA GPU detected at runtime");
    }
    const int n = circuit.num_qubits();
    const uint64_t dim = 1ULL << n;
    const size_t state_bytes = static_cast<size_t>(dim) * sizeof(double2);
    size_t free_b = free_vram_bytes();
    if (state_bytes > free_b * 9 / 10) {
        throw std::runtime_error(
            "Circuit requires " + std::to_string(state_bytes / (1024 * 1024)) +
            " MiB VRAM, exceeding available GPU memory");
    }

    double2* d_psi = nullptr;
    double* d_prob_buf = nullptr;
    const unsigned threads = 256;
    const uint64_t pairs = dim >> 1;
    const unsigned pair_blocks = static_cast<unsigned>((pairs + threads - 1) / threads);
    const unsigned dim_blocks = static_cast<unsigned>((dim + threads - 1) / threads);

    cuda_check(cudaMalloc(&d_psi, state_bytes), "cudaMalloc statevector");
    cuda_check(cudaMemset(d_psi, 0, state_bytes), "cudaMemset statevector");
    double2 one = make_double2(1.0, 0.0);
    cuda_check(cudaMemcpy(d_psi, &one, sizeof(double2), cudaMemcpyHostToDevice), "init |0>");

    clbits_.assign(static_cast<size_t>(circuit.num_clbits()), 0);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::vector<double> h_prob_buf;

    cuda_check(cudaDeviceSynchronize(), "pre-sync");
    auto t0 = std::chrono::steady_clock::now();

    try {
        for (const auto& op : circuit.instructions()) {
            if (op.type == GateType::BARRIER || op.type == GateType::I) continue;
            if (op.has_condition) {
                if (clbits_[static_cast<size_t>(op.cond_clbit)] != op.cond_value) continue;
            }
            if (op.type == GateType::MEASURE || op.type == GateType::RESET) {
                int q = op.targets[0];
                uint64_t stride = 1ULL << q;
                uint64_t low_mask = stride - 1ULL;
                if (!d_prob_buf) {
                    cuda_check(cudaMalloc(&d_prob_buf, pair_blocks * sizeof(double)), "cudaMalloc prob");
                    h_prob_buf.resize(pair_blocks);
                }
                k_prob_qubit1<<<pair_blocks, threads>>>(d_psi, pairs, stride, low_mask, d_prob_buf);
                cuda_check(cudaMemcpy(h_prob_buf.data(), d_prob_buf,
                                      pair_blocks * sizeof(double), cudaMemcpyDeviceToHost),
                           "copy prob");
                double p1 = 0.0;
                for (double v : h_prob_buf) p1 += v;
                int outcome = (u01(rng) < p1) ? 1 : 0;
                if (op.type == GateType::MEASURE && op.clbit >= 0) {
                    clbits_[static_cast<size_t>(op.clbit)] = outcome;
                }
                double norm = std::sqrt(outcome ? p1 : std::max(0.0, 1.0 - p1));
                double inv_norm = (norm > 1e-15) ? (1.0 / norm) : 0.0;
                k_collapse_qubit<<<pair_blocks, threads>>>(
                    d_psi, pairs, stride, low_mask, outcome,
                    op.type == GateType::RESET ? 1 : 0, inv_norm);
                continue;
            }

            uint64_t ctrl_mask = 0;
            for (int c : op.controls) ctrl_mask |= (1ULL << c);

            if (op.type == GateType::SWAP || op.type == GateType::CSWAP || op.type == GateType::ISWAP) {
                uint64_t ba = 1ULL << op.targets[0];
                uint64_t bb = 1ULL << op.targets[1];
                k_apply_swap<<<dim_blocks, threads>>>(
                    d_psi, dim, ba, bb, ctrl_mask, op.type == GateType::ISWAP ? 1 : 0);
            } else {
                Mat2 u = single_qubit_matrix(op);
                uint64_t stride = 1ULL << op.targets[0];
                uint64_t low_mask = stride - 1ULL;
                if (ctrl_mask == 0) {
                    k_apply_1q<<<pair_blocks, threads>>>(
                        d_psi, pairs, stride, low_mask,
                        to_d2(u.m[0][0]), to_d2(u.m[0][1]),
                        to_d2(u.m[1][0]), to_d2(u.m[1][1]));
                } else {
                    k_apply_mc1q<<<pair_blocks, threads>>>(
                        d_psi, pairs, stride, low_mask, ctrl_mask,
                        to_d2(u.m[0][0]), to_d2(u.m[0][1]),
                        to_d2(u.m[1][0]), to_d2(u.m[1][1]));
                }
            }
        }
        cuda_check(cudaGetLastError(), "kernel launch");
        cuda_check(cudaDeviceSynchronize(), "post-sync");
    } catch (...) {
        if (d_prob_buf) cudaFree(d_prob_buf);
        cudaFree(d_psi);
        throw;
    }

    auto t1 = std::chrono::steady_clock::now();

    if (download_state) {
        psi_.resize(static_cast<size_t>(dim));
        cuda_check(cudaMemcpy(psi_.data(), d_psi, state_bytes, cudaMemcpyDeviceToHost),
                   "download statevector");
    }

    if (d_prob_buf) cudaFree(d_prob_buf);
    cudaFree(d_psi);

    stats_.engine_name = name();
    stats_.num_qubits = n;
    stats_.num_gates = circuit.gate_count();
    stats_.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    stats_.state_bytes = state_bytes;
    stats_.peak_bytes = state_bytes + (h_prob_buf.size() * sizeof(double));
    stats_.threads_used = static_cast<int>(pair_blocks * threads);
}

double CudaEngine::pauli_expectation_gpu(const std::string& pauli_str) {
    if (psi_.empty()) throw std::runtime_error("No statevector available on CudaEngine");
    const uint64_t dim = psi_.size();
    const int n = static_cast<int>(pauli_str.size());
    if ((1ULL << n) != dim) throw std::invalid_argument("Pauli string length mismatch");

    uint64_t x_mask = 0, z_mask = 0;
    int y_count = 0;
    for (int k = 0; k < n; ++k) {
        int q = n - 1 - k;
        char ch = pauli_str[static_cast<size_t>(k)];
        uint64_t bit = 1ULL << q;
        if (ch == 'X' || ch == 'x') x_mask |= bit;
        else if (ch == 'Z' || ch == 'z') z_mask |= bit;
        else if (ch == 'Y' || ch == 'y') { x_mask |= bit; z_mask |= bit; ++y_count; }
    }

    const unsigned threads = 256;
    const unsigned blocks = static_cast<unsigned>((dim + threads - 1) / threads);
    const size_t state_bytes = static_cast<size_t>(dim) * sizeof(double2);
    double2* d_psi = nullptr;
    double2* d_sums = nullptr;
    cuda_check(cudaMalloc(&d_psi, state_bytes), "cudaMalloc pauli psi");
    cuda_check(cudaMalloc(&d_sums, blocks * sizeof(double2)), "cudaMalloc pauli sums");
    cuda_check(cudaMemcpy(d_psi, psi_.data(), state_bytes, cudaMemcpyHostToDevice), "upload psi");
    k_pauli_expect<<<blocks, threads>>>(d_psi, dim, x_mask, z_mask, d_sums);
    std::vector<double2> h_sums(blocks);
    cuda_check(cudaMemcpy(h_sums.data(), d_sums, blocks * sizeof(double2), cudaMemcpyDeviceToHost),
               "download pauli sums");
    cudaFree(d_sums);
    cudaFree(d_psi);

    Complex acc(0.0, 0.0);
    for (const auto& s : h_sums) acc += Complex(s.x, s.y);
    constexpr Complex ipow[4] = {
        Complex(1, 0), Complex(0, 1), Complex(-1, 0), Complex(0, -1)
    };
    return (ipow[y_count & 3] * acc).real();
}

} // namespace qforge
