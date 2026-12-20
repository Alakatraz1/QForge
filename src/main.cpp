#include "qforge/algorithms.hpp"
#include "qforge/cuda_engine.hpp"
#include "qforge/engine.hpp"
#include "qforge/live_server.hpp"
#include "qforge/stride_engine.hpp"
#include "qforge/types.hpp"
#include "qforge/visualizer.hpp"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#endif

namespace {

void enable_utf8_console() {
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
    HANDLE h = GetStdHandle(STD_OUTPUT_HANDLE);
    if (h != INVALID_HANDLE_VALUE) {
        DWORD mode = 0;
        if (GetConsoleMode(h, &mode)) {
            SetConsoleMode(h, mode | ENABLE_VIRTUAL_TERMINAL_PROCESSING);
        }
    }
#endif
}

std::string detect_os() {
#ifdef _WIN32
    return "Windows";
#elif defined(__APPLE__)
    return "macOS";
#elif defined(__linux__)
    return "Linux";
#else
    return "POSIX";
#endif
}

std::string detect_compiler() {
#if defined(__clang__)
    return "Clang " + std::to_string(__clang_major__) + "." + std::to_string(__clang_minor__);
#elif defined(__GNUC__)
    return "GCC " + std::to_string(__GNUC__) + "." + std::to_string(__GNUC_MINOR__);
#elif defined(_MSC_VER)
    return "MSVC " + std::to_string(_MSC_VER);
#else
    return "Unknown C++20";
#endif
}

qforge::HardwareInfo collect_hw_info(bool cpu_only) {
    qforge::HardwareInfo hw;
    hw.os_name = detect_os();
    hw.compiler_name = detect_compiler();
    unsigned threads = std::thread::hardware_concurrency();
    hw.cpu_threads = threads > 0 ? static_cast<int>(threads) : 1;
    qforge::CudaEngine::fill_hardware_info(hw);
    if (!cpu_only && hw.cuda_available) {
        hw.active_backend = "CudaEngine (NVIDIA GPU) + StrideEngine (CPU)";
    } else {
        hw.active_backend = "StrideEngine (CPU " + std::to_string(hw.cpu_threads) + "T)";
    }
    return hw;
}

void print_banner() {
    std::cout << "\033[36m"
              << "  ==========================================================================\n"
              << "    ___  _____                    \n"
              << "   / _ \\|  ___|__  _ __ __ _  ___ \n"
              << "  | | | | |_ / _ \\| '__/ _` |/ _ \\\n"
              << "  | |_| |  _| (_) | | | (_| |  __/\n"
              << "   \\__\\_\\_|  \\___/|_|  \\__, |\\___|\n"
              << "                       |___/      \n"
              << "\033[0m"
              << "  Pure C++20 + Optional NVIDIA CUDA Statevector Quantum Simulator\n"
              << "  Zero External Libraries | 1M1B Quantum Internship Handbook Project 18+\n"
              << "  ==========================================================================\n";
}

void print_hw(const qforge::HardwareInfo& hw, bool cpu_only) {
    std::cout << "  System:      " << hw.os_name << " | " << hw.compiler_name
              << " | " << hw.cpu_threads << " CPU threads\n";
    if (hw.cuda_available && !cpu_only) {
        std::cout << "  GPU:         \033[32m" << hw.gpu_name << " (" << hw.gpu_vram_mb
                  << " MiB VRAM, SM " << hw.gpu_compute_major << "." << hw.gpu_compute_minor
                  << ", " << hw.gpu_sm_count << " SMs)\033[0m\n";
    } else if (cpu_only && hw.cuda_available) {
        std::cout << "  GPU:         Detected (" << hw.gpu_name << ") — disabled via --cpu-only\n";
    } else if (hw.cuda_compiled) {
        std::cout << "  GPU:         CUDA compiled, no NVIDIA GPU detected -> CPU fallback\n";
    } else {
        std::cout << "  GPU:         Pure CPU build (no nvcc/CUDA) -> StrideEngine fallback\n";
    }
    std::cout << "  Backend:     \033[1m" << hw.active_backend << "\033[0m\n";
}

void print_usage() {
    std::cout << "Usage: qforge [options]\n"
              << "  --all             Run verification, 7 showcase demos, benchmarks & HTML report (default)\n"
              << "  --verify          Run cross-backend fidelity & Pauli verification suite\n"
              << "  --demo            Run Bell, GHZ, Teleportation, BV, Grover, QFT/QPE & 17Q Shor QEC\n"
              << "  --bench           Run 20-layer random circuit scaling benchmarks\n"
              << "  --cpu-only        Force CPU-only fallback even when NVIDIA CUDA is available\n"
              << "  --max-qubits N    Max qubits for scaling benchmark (default: 22 CPU / 24 GPU)\n"
              << "  --shots N         Measurement shots per demo (default: 2048)\n"
              << "  --qasm <file>     Parse and simulate any OpenQASM 2.0 circuit file\n"
              << "  --report-dir DIR  Output directory for HTML/SVG/QASM report (default: report)\n"
              << "  --no-report       Skip writing HTML/SVG report files\n"
              << "  --serve           Start localhost live C++/CUDA testing server after report\n"
              << "  --serve-only      Start live testing server immediately for existing report\n"
              << "  --no-serve        Disable automatic live server launch\n"
              << "  --port N          Preferred localhost port for live server (default: 8765)\n"
              << "  --open-browser    Open default browser to live server URL automatically\n"
              << "  --help            Show this help message\n";
}

void print_terminal_histogram(
    const std::string& title,
    const std::map<std::string, int>& counts,
    size_t max_rows = 8) {
    int total = 0;
    int max_c = 1;
    for (const auto& kv : counts) {
        total += kv.second;
        if (kv.second > max_c) max_c = kv.second;
    }
    std::cout << "\n  " << title << " (" << total << " shots):\n";
    std::vector<std::pair<std::string, int>> sorted(counts.begin(), counts.end());
    std::sort(sorted.begin(), sorted.end(),
              [](const auto& a, const auto& b) { return a.second > b.second; });
    size_t shown = std::min(sorted.size(), max_rows);
    for (size_t i = 0; i < shown; ++i) {
        double pct = total > 0 ? (100.0 * sorted[i].second / total) : 0.0;
        int bar_len = static_cast<int>((static_cast<double>(sorted[i].second) / max_c) * 28.0);
        std::cout << "  |" << sorted[i].first << "> : "
                  << "\033[36m" << std::string(static_cast<size_t>(bar_len), '#') << "\033[0m"
                  << std::string(static_cast<size_t>(28 - bar_len), ' ')
                  << " " << std::setw(5) << sorted[i].second
                  << " (" << std::fixed << std::setprecision(1) << pct << "%)\n";
    }
}

int run_qasm_file(const std::string& path, int shots, bool use_cuda) {
    std::ifstream ifs(path);
    if (!ifs) {
        std::cerr << "Error: Cannot open QASM file: " << path << "\n";
        return 1;
    }
    std::ostringstream oss;
    oss << ifs.rdbuf();
    qforge::QuantumCircuit qc = qforge::QuantumCircuit::from_qasm2(oss.str());
    std::cout << "\n  Loaded OpenQASM 2.0: " << path << " ("
              << qc.num_qubits() << " qubits, " << qc.gate_count()
              << " gates, depth " << qc.depth() << ")\n\n";
    std::cout << qc.to_ascii(24);

    if (use_cuda && qforge::CudaEngine::is_available() && qc.num_qubits() >= 14) {
        qforge::CudaEngine gpu;
        gpu.run(qc, 42);
        auto counts = qforge::sample_shots(gpu.statevector(), qc.num_qubits(), shots, 42);
        print_terminal_histogram("CUDA GPU Simulation", counts);
        std::cout << "  Elapsed: " << std::fixed << std::setprecision(3)
                  << gpu.last_stats().elapsed_ms << " ms\n";
    } else {
        qforge::StrideEngine cpu(0);
        auto counts = cpu.run_shots(qc, shots, 42);
        print_terminal_histogram(cpu.name() + " Simulation", counts);
        std::cout << "  Elapsed: " << std::fixed << std::setprecision(3)
                  << cpu.last_stats().elapsed_ms << " ms\n";
    }
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    enable_utf8_console();

    bool do_verify = false;
    bool do_demo = false;
    bool do_bench = false;
    bool explicit_mode = false;
    bool cpu_only = false;
    bool write_report = true;
    bool do_serve = false;
    bool serve_only = false;
    bool no_serve = false;
    bool open_browser = false;
    int server_port = 8765;
    int shots = 2048;
    int max_qubits = 24;
    std::string qasm_path;
    std::string report_dir = "report";

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--all") {
            do_verify = do_demo = do_bench = true;
            explicit_mode = true;
        } else if (arg == "--verify") {
            do_verify = true;
            explicit_mode = true;
        } else if (arg == "--demo") {
            do_demo = true;
            explicit_mode = true;
        } else if (arg == "--bench") {
            do_bench = true;
            explicit_mode = true;
        } else if (arg == "--cpu-only") {
            cpu_only = true;
        } else if (arg == "--no-report") {
            write_report = false;
        } else if (arg == "--serve") {
            do_serve = true;
        } else if (arg == "--serve-only") {
            serve_only = true;
            do_serve = true;
            explicit_mode = true;
        } else if (arg == "--no-serve") {
            no_serve = true;
        } else if (arg == "--open-browser") {
            open_browser = true;
        } else if (arg == "--port" && i + 1 < argc) {
            server_port = std::max(1024, std::min(65535, std::stoi(argv[++i])));
        } else if (arg == "--shots" && i + 1 < argc) {
            shots = std::max(1, std::stoi(argv[++i]));
        } else if (arg == "--max-qubits" && i + 1 < argc) {
            max_qubits = std::max(12, std::min(26, std::stoi(argv[++i])));
        } else if (arg == "--qasm" && i + 1 < argc) {
            qasm_path = argv[++i];
        } else if (arg == "--report-dir" && i + 1 < argc) {
            report_dir = argv[++i];
        } else if (arg == "--help" || arg == "-h") {
            print_usage();
            return 0;
        } else {
            std::cerr << "Unknown option: " << arg << "\n";
            print_usage();
            return 1;
        }
    }

    if (!explicit_mode && qasm_path.empty()) {
        do_verify = do_demo = do_bench = true;
    }

    qforge::HardwareInfo hw = collect_hw_info(cpu_only);
    const bool use_cuda = (!cpu_only && hw.cuda_available);

    print_banner();
    print_hw(hw, cpu_only);

    if (!qasm_path.empty()) {
        return run_qasm_file(qasm_path, shots, use_cuda);
    }

    if (serve_only) {
        qforge::LiveServerConfig scfg;
        scfg.report_dir = report_dir;
        scfg.start_port = server_port;
        scfg.use_cuda = use_cuda;
        scfg.open_browser = open_browser;
        return qforge::run_live_server(hw, scfg);
    }

    std::vector<qforge::VerificationResult> verification;
    qforge::DemoBundle demos;
    std::vector<qforge::BenchmarkRow> benchmarks;

    int exit_code = 0;
    if (do_verify) {
        verification = qforge::run_verification_suite(use_cuda, true);
        for (const auto& v : verification) {
            if (!v.passed) exit_code = 1;
        }
    }
    if (do_demo) {
        demos = qforge::run_all_demos(shots, use_cuda, true);
        std::cout << "\n  Sample ASCII Circuit — Bell State:\n";
        std::cout << demos.bell_qc.to_ascii();
        print_terminal_histogram("Bell State |Phi+>", demos.bell_counts);
        print_terminal_histogram("4-Qubit Grover Search (Target |1010>)", demos.grover4_counts, 6);
    }
    if (do_bench) {
        benchmarks = qforge::run_scaling_benchmarks(max_qubits, use_cuda, true);
    }

    if (write_report && do_verify && do_demo && do_bench) {
        std::string idx = qforge::export_full_report(report_dir, hw, verification, demos, benchmarks);
        std::cout << "\n  \033[32m[REPORT READY]\033[0m Interactive HTML5 Dashboard: "
                  << std::filesystem::absolute(idx).string() << "\n"
                  << "  SVGs exported to: " << std::filesystem::absolute(report_dir).string() << "/svg/\n"
                  << "  QASM exported to: " << std::filesystem::absolute(report_dir).string() << "/qasm/\n";
    }

    std::cout << "  ==========================================================================\n";
    if (exit_code == 0) {
        std::cout << "  \033[32mALL CHECKS PASSED\033[0m — QForge completed cleanly.\n";
    } else {
        std::cout << "  \033[31mSOME CHECKS FAILED\033[0m — review verification output above.\n";
    }

    if (do_serve && !no_serve && write_report && do_verify && do_demo && do_bench) {
        qforge::LiveServerConfig scfg;
        scfg.report_dir = report_dir;
        scfg.start_port = server_port;
        scfg.use_cuda = use_cuda;
        scfg.open_browser = open_browser;
        return qforge::run_live_server(hw, scfg);
    }
    std::cout << "\n";
    return exit_code;
}
