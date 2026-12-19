#pragma once

#include "qforge/engine.hpp"

#include <cstdint>
#include <string>

namespace qforge {

// Backend 3: Optional NVIDIA CUDA GPU statevector engine (double2 / complex128).
// Compiled with pure CUDA C++ when nvcc + NVIDIA GPU are detected; otherwise a zero-cost stub
// whose is_available() returns false so callers seamlessly fall back to StrideEngine (CPU).
class CudaEngine : public SimulatorEngine {
public:
    static bool is_compiled();
    static bool is_available();
    static void fill_hardware_info(HardwareInfo& info);
    static size_t free_vram_bytes();

    std::string name() const override { return "CudaEngine (NVIDIA GPU)"; }
    void run(const QuantumCircuit& circuit, uint64_t seed = 42) override;

    // Runs circuit on GPU and keeps statevector on device for ultra-fast benchmarking
    // (copies statevector back to host only when download_state == true).
    void run_device(const QuantumCircuit& circuit, bool download_state, uint64_t seed = 42);

    // GPU matrix-free O(2^n) Pauli expectation value on last device run.
    double pauli_expectation_gpu(const std::string& pauli_str);

    const SimStats& last_stats() const override { return stats_; }
    const std::vector<Complex>& statevector() const override { return psi_; }
    const std::vector<int>& classical_bits() const override { return clbits_; }

private:
    std::vector<Complex> psi_;
    std::vector<int> clbits_;
    SimStats stats_;
};

#ifndef QFORGE_ENABLE_CUDA
inline bool CudaEngine::is_compiled() { return false; }
inline bool CudaEngine::is_available() { return false; }
inline void CudaEngine::fill_hardware_info(HardwareInfo& info) {
    info.cuda_compiled = false;
    info.cuda_available = false;
}
inline size_t CudaEngine::free_vram_bytes() { return 0; }
inline void CudaEngine::run(const QuantumCircuit&, uint64_t) {
    throw std::runtime_error("CudaEngine not compiled in this CPU-only build");
}
inline void CudaEngine::run_device(const QuantumCircuit&, bool, uint64_t) {
    throw std::runtime_error("CudaEngine not compiled in this CPU-only build");
}
inline double CudaEngine::pauli_expectation_gpu(const std::string&) {
    throw std::runtime_error("CudaEngine not compiled in this CPU-only build");
}
#endif

} // namespace qforge
