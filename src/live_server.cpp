#include "qforge/live_server.hpp"

#include "qforge/algorithms.hpp"
#include "qforge/circuit.hpp"
#include "qforge/cuda_engine.hpp"
#include "qforge/engine.hpp"
#include "qforge/gates.hpp"
#include "qforge/kronecker_engine.hpp"
#include "qforge/stride_engine.hpp"
#include "qforge/visualizer.hpp"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <winsock2.h>
#include <ws2tcpip.h>
#include <windows.h>
#include <shellapi.h>
using qf_sock_t = SOCKET;
constexpr qf_sock_t QF_INVALID_SOCK = INVALID_SOCKET;
inline void qf_close_sock(qf_sock_t s) { closesocket(s); }
#else
#include <arpa/inet.h>
#include <netinet/in.h>
#include <sys/socket.h>
#include <sys/time.h>
#include <unistd.h>
using qf_sock_t = int;
constexpr qf_sock_t QF_INVALID_SOCK = -1;
inline void qf_close_sock(qf_sock_t s) { close(s); }
#endif

namespace qforge {

namespace {

constexpr size_t MAX_BODY_BYTES = 262144; // 256 KB

// ----------------------------------------------------------------------------
// Minimal Zero-Dependency JSON helpers
// ----------------------------------------------------------------------------
std::string json_esc(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 16);
    for (unsigned char c : s) {
        switch (c) {
            case '"':  out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    std::ostringstream o;
                    o << "\\u" << std::hex << std::setw(4) << std::setfill('0') << static_cast<int>(c);
                    out += o.str();
                } else {
                    out.push_back(static_cast<char>(c));
                }
        }
    }
    return out;
}

std::string json_num(double v, int prec = 6) {
    if (!std::isfinite(v)) return "0";
    std::ostringstream o;
    o << std::fixed << std::setprecision(prec) << v;
    return o.str();
}

// Simple flat JSON object parser supporting strings, numbers, booleans, null.
struct JsonVal {
    enum Type { Null, Bool, Num, Str } type = Null;
    bool b = false;
    double d = 0.0;
    std::string s;
};

using JsonObj = std::unordered_map<std::string, JsonVal>;

void skip_ws(const std::string& in, size_t& i) {
    while (i < in.size() && std::isspace(static_cast<unsigned char>(in[i]))) ++i;
}

std::string parse_json_str(const std::string& in, size_t& i) {
    if (i >= in.size() || in[i] != '"') throw std::runtime_error("Expected JSON string");
    ++i;
    std::string out;
    while (i < in.size()) {
        char c = in[i++];
        if (c == '"') return out;
        if (c == '\\') {
            if (i >= in.size()) throw std::runtime_error("Truncated JSON escape");
            char e = in[i++];
            switch (e) {
                case '"':  out.push_back('"'); break;
                case '\\': out.push_back('\\'); break;
                case '/':  out.push_back('/'); break;
                case 'b':  out.push_back('\b'); break;
                case 'f':  out.push_back('\f'); break;
                case 'n':  out.push_back('\n'); break;
                case 'r':  out.push_back('\r'); break;
                case 't':  out.push_back('\t'); break;
                case 'u': {
                    if (i + 4 > in.size()) throw std::runtime_error("Invalid \\u escape");
                    unsigned code = static_cast<unsigned>(std::stoul(in.substr(i, 4), nullptr, 16));
                    i += 4;
                    if (code < 0x80) out.push_back(static_cast<char>(code));
                    else out.push_back('?');
                    break;
                }
                default: throw std::runtime_error("Unknown JSON escape");
            }
        } else {
            out.push_back(c);
        }
    }
    throw std::runtime_error("Unterminated JSON string");
}

JsonObj parse_json_object(const std::string& in) {
    JsonObj obj;
    size_t i = 0;
    skip_ws(in, i);
    if (i >= in.size()) return obj;
    if (in[i] != '{') throw std::runtime_error("Expected JSON object '{'");
    ++i;
    skip_ws(in, i);
    if (i < in.size() && in[i] == '}') return obj;
    while (i < in.size()) {
        skip_ws(in, i);
        std::string key = parse_json_str(in, i);
        skip_ws(in, i);
        if (i >= in.size() || in[i] != ':') throw std::runtime_error("Expected ':' in JSON object");
        ++i;
        skip_ws(in, i);
        if (i >= in.size()) throw std::runtime_error("Unexpected end of JSON");

        JsonVal v;
        if (in[i] == '"') {
            v.type = JsonVal::Str;
            v.s = parse_json_str(in, i);
        } else if (in.compare(i, 4, "true") == 0) {
            v.type = JsonVal::Bool;
            v.b = true;
            i += 4;
        } else if (in.compare(i, 5, "false") == 0) {
            v.type = JsonVal::Bool;
            v.b = false;
            i += 5;
        } else if (in.compare(i, 4, "null") == 0) {
            v.type = JsonVal::Null;
            i += 4;
        } else {
            size_t start = i;
            if (in[i] == '-' || in[i] == '+') ++i;
            while (i < in.size() && (std::isdigit(static_cast<unsigned char>(in[i])) ||
                   in[i] == '.' || in[i] == 'e' || in[i] == 'E' || in[i] == '+' || in[i] == '-')) {
                ++i;
            }
            if (i == start) throw std::runtime_error("Unsupported JSON value for key: " + key);
            v.type = JsonVal::Num;
            v.d = std::stod(in.substr(start, i - start));
        }
        obj[key] = std::move(v);
        skip_ws(in, i);
        if (i < in.size() && in[i] == ',') { ++i; continue; }
        if (i < in.size() && in[i] == '}') { ++i; break; }
        throw std::runtime_error("Expected ',' or '}' in JSON object");
    }
    return obj;
}

std::string j_str(const JsonObj& o, const std::string& k, const std::string& def = "") {
    auto it = o.find(k);
    if (it != o.end() && it->second.type == JsonVal::Str) return it->second.s;
    return def;
}

double j_num(const JsonObj& o, const std::string& k, double def = 0.0) {
    auto it = o.find(k);
    if (it != o.end() && it->second.type == JsonVal::Num) return it->second.d;
    return def;
}

int j_int(const JsonObj& o, const std::string& k, int def = 0) {
    return static_cast<int>(std::llround(j_num(o, k, static_cast<double>(def))));
}

bool j_bool(const JsonObj& o, const std::string& k, bool def = false) {
    auto it = o.find(k);
    if (it != o.end() && it->second.type == JsonVal::Bool) return it->second.b;
    return def;
}

std::string json_err(const std::string& msg) {
    return "{\"ok\":false,\"error\":\"" + json_esc(msg) + "\"}";
}

// ----------------------------------------------------------------------------
// Engine Dispatcher
// ----------------------------------------------------------------------------
struct RunResult {
    std::string backend_used;
    SimStats stats;
    std::vector<Complex> psi;
    std::vector<int> clbits;
};

RunResult execute_backend(
    const QuantumCircuit& qc,
    const std::string& requested,
    bool allow_cuda,
    const NoiseConfig& noise,
    uint64_t seed) {
    RunResult out;
    const int n = qc.num_qubits();
    if (n > 24) throw std::invalid_argument("Live lab safety cap: max 24 qubits");

    if (requested == "kronecker") {
        if (n > 11) throw std::invalid_argument("KroneckerEngine live limit is 11 qubits (dense O(2^2n) RAM safety)");
        KroneckerEngine eng;
        eng.run(qc, seed);
        out.backend_used = eng.name();
        out.stats = eng.last_stats();
        out.psi = eng.statevector();
        out.clbits = eng.classical_bits();
        return out;
    }
    if (requested == "cuda") {
        if (!allow_cuda || !CudaEngine::is_available()) {
            throw std::runtime_error("CUDA GPU backend is unavailable on this machine — choose Stride MT or Stride 1T");
        }
        CudaEngine eng;
        eng.run(qc, seed);
        out.backend_used = eng.name();
        out.stats = eng.last_stats();
        out.psi = eng.statevector();
        out.clbits = eng.classical_bits();
        return out;
    }
    if (requested == "stride_1t") {
        StrideEngine eng(1);
        if (noise.enabled) eng.set_noise(noise);
        eng.run(qc, seed);
        out.backend_used = eng.name();
        out.stats = eng.last_stats();
        out.psi = eng.statevector();
        out.clbits = eng.classical_bits();
        return out;
    }
    // Default: stride_mt
    StrideEngine eng(0);
    if (noise.enabled) eng.set_noise(noise);
    eng.run(qc, seed);
    out.backend_used = eng.name();
    out.stats = eng.last_stats();
    out.psi = eng.statevector();
    out.clbits = eng.classical_bits();
    return out;
}

std::string serialize_probs(const std::vector<std::pair<std::string, double>>& tp) {
    std::ostringstream o;
    o << "[";
    for (size_t i = 0; i < tp.size(); ++i) {
        if (i > 0) o << ",";
        o << "[\"" << json_esc(tp[i].first) << "\"," << json_num(tp[i].second, 8) << "]";
    }
    o << "]";
    return o.str();
}

std::string serialize_counts(const std::map<std::string, int>& counts, size_t max_items = 16) {
    std::vector<std::pair<std::string, int>> items(counts.begin(), counts.end());
    std::sort(items.begin(), items.end(),
              [](const auto& a, const auto& b) { return a.second > b.second; });
    if (items.size() > max_items) items.resize(max_items);
    std::ostringstream o;
    o << "[";
    for (size_t i = 0; i < items.size(); ++i) {
        if (i > 0) o << ",";
        o << "[\"" << json_esc(items[i].first) << "\"," << items[i].second << "]";
    }
    o << "]";
    return o.str();
}

// ----------------------------------------------------------------------------
// API Handlers
// ----------------------------------------------------------------------------
std::string handle_status(const HardwareInfo& hw, int port, bool use_cuda) {
    std::ostringstream o;
    o << "{\"ok\":true"
      << ",\"os\":\"" << json_esc(hw.os_name) << "\""
      << ",\"compiler\":\"" << json_esc(hw.compiler_name) << "\""
      << ",\"cpu_threads\":" << hw.cpu_threads
      << ",\"cuda_compiled\":" << (hw.cuda_compiled ? "true" : "false")
      << ",\"cuda_available\":" << ((use_cuda && hw.cuda_available) ? "true" : "false")
      << ",\"gpu_name\":\"" << json_esc(hw.gpu_name) << "\""
      << ",\"gpu_vram_mb\":" << hw.gpu_vram_mb
      << ",\"gpu_sm_count\":" << hw.gpu_sm_count
      << ",\"active_backend\":\"" << json_esc(hw.active_backend) << "\""
      << ",\"port\":" << port
      << "}";
    return o.str();
}

std::string handle_run_qasm(const std::string& body, bool use_cuda) {
    JsonObj req = parse_json_object(body);
    std::string qasm = j_str(req, "qasm");
    if (qasm.empty()) return json_err("QASM input is empty");
    std::string backend = j_str(req, "backend", "stride_mt");
    std::string verify_backend = j_str(req, "verify_backend", "");
    int shots = std::clamp(j_int(req, "shots", 1024), 1, 200000);
    uint64_t seed = static_cast<uint64_t>(std::max(0, j_int(req, "seed", 42)));
    std::string pauli = j_str(req, "pauli", "");

    NoiseConfig nc;
    nc.p_depol_1q = std::clamp(j_num(req, "p_depol_1q", 0.0), 0.0, 0.5);
    nc.p_depol_2q = std::clamp(j_num(req, "p_depol_2q", 0.0), 0.0, 0.5);
    nc.p_bit_flip = std::clamp(j_num(req, "p_bit_flip", 0.0), 0.0, 0.5);
    nc.p_phase_flip = std::clamp(j_num(req, "p_phase_flip", 0.0), 0.0, 0.5);
    nc.enabled = (nc.p_depol_1q > 0.0 || nc.p_depol_2q > 0.0 || nc.p_bit_flip > 0.0 || nc.p_phase_flip > 0.0);

    QuantumCircuit qc = QuantumCircuit::from_qasm2(qasm);
    const int n = qc.num_qubits();
    if (n > 20) return json_err("Custom QASM runner capped at 20 qubits for instant interactive response");

    if (nc.enabled && (backend == "kronecker" || backend == "cuda")) {
        backend = "stride_mt"; // Kraus noise trajectories run on StrideEngine
    }

    RunResult res = execute_backend(qc, backend, use_cuda, nc, seed);
    double norm2 = state_norm_sq(res.psi);
    auto b0 = bloch_vector(res.psi, n, 0);
    double s0 = entanglement_entropy(res.psi, n, 0);

    bool has_pauli = false;
    double pauli_val = 0.0;
    if (!pauli.empty()) {
        std::string pnorm;
        for (char c : pauli) {
            char u = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
            if (u == 'I' || u == 'X' || u == 'Y' || u == 'Z') pnorm.push_back(u);
        }
        if (static_cast<int>(pnorm.size()) == n) {
            pauli_val = pauli_expectation(res.psi, n, pnorm);
            pauli = pnorm;
            has_pauli = true;
        }
    }

    bool has_fid = false;
    double cross_fid = 0.0;
    std::string verify_used;
    if (!verify_backend.empty() && !nc.enabled) {
        bool has_meas = false;
        for (const auto& op : qc.instructions()) {
            if (op.type == GateType::MEASURE || op.type == GateType::RESET || op.has_condition) has_meas = true;
        }
        if (!has_meas || seed > 0) {
            RunResult vres = execute_backend(qc, verify_backend, use_cuda, NoiseConfig{}, seed);
            cross_fid = state_fidelity(res.psi, vres.psi);
            verify_used = vres.backend_used;
            has_fid = true;
        }
    }

    std::map<std::string, int> counts;
    if (nc.enabled) {
        StrideEngine noisy(0);
        noisy.set_noise(nc);
        int eff_shots = std::min(shots, 2000);
        counts = noisy.run_shots(qc, eff_shots, seed);
        shots = eff_shots;
    } else {
        counts = sample_shots(res.psi, n, shots, seed);
    }

    auto tp = top_probabilities(res.psi, n, 12);
    std::string svg = (n <= 12) ? render_circuit_svg(qc, "Live Submitted Circuit (" + std::to_string(n) + "Q)", 28) : "";

    std::ostringstream o;
    o << "{\"ok\":true"
      << ",\"num_qubits\":" << n
      << ",\"gate_count\":" << qc.gate_count()
      << ",\"depth\":" << qc.depth()
      << ",\"backend_used\":\"" << json_esc(res.backend_used) << "\""
      << ",\"elapsed_ms\":" << json_num(res.stats.elapsed_ms, 4)
      << ",\"peak_bytes\":" << res.stats.peak_bytes
      << ",\"threads_used\":" << res.stats.threads_used
      << ",\"noise_applied\":" << (nc.enabled ? "true" : "false")
      << ",\"shots\":" << shots
      << ",\"norm_sq\":" << json_num(norm2, 12)
      << ",\"bloch_q0\":[" << json_num(b0[0], 6) << "," << json_num(b0[1], 6) << "," << json_num(b0[2], 6) << "]"
      << ",\"entropy_q0\":" << json_num(s0, 6)
      << ",\"pauli\":\"" << json_esc(pauli) << "\""
      << ",\"pauli_value\":" << (has_pauli ? json_num(pauli_val, 8) : "null")
      << ",\"verify_backend\":\"" << json_esc(verify_used) << "\""
      << ",\"cross_fidelity\":" << (has_fid ? json_num(cross_fid, 12) : "null")
      << ",\"top_probs\":" << serialize_probs(tp)
      << ",\"counts\":" << serialize_counts(counts, 12)
      << ",\"ascii_diagram\":\"" << json_esc(qc.to_ascii(26)) << "\""
      << ",\"svg_circuit\":\"" << json_esc(svg) << "\""
      << "}";
    return o.str();
}

std::string handle_custom_algo(const std::string& body, bool use_cuda) {
    JsonObj req = parse_json_object(body);
    std::string algo = j_str(req, "algo");
    std::string backend = j_str(req, "backend", "stride_mt");

    if (algo == "grover") {
        int n = std::clamp(j_int(req, "n_qubits", 8), 2, 16);
        std::string tgt_s = j_str(req, "target", "");
        if (static_cast<int>(tgt_s.size()) != n) {
            tgt_s.assign(static_cast<size_t>(n), '0');
            for (int i = 0; i < n; i += 2) tgt_s[static_cast<size_t>(i)] = '1';
        }
        uint64_t target = 0;
        for (int k = 0; k < n; ++k) {
            char ch = tgt_s[static_cast<size_t>(k)];
            if (ch != '0' && ch != '1') return json_err("Target bitstring must contain only 0 and 1");
            if (ch == '1') target |= (1ULL << (n - 1 - k));
        }
        int iters = std::max(1, static_cast<int>(std::floor((PI / 4.0) * std::sqrt(static_cast<double>(1ULL << n)))));
        QuantumCircuit qc = build_grover_circuit(n, target, iters);
        RunResult res = execute_backend(qc, backend, use_cuda, NoiseConfig{}, 42);
        double target_prob = std::norm(res.psi[static_cast<size_t>(target)]);
        auto tp = top_probabilities(res.psi, n, 8);
        std::ostringstream o;
        o << "{\"ok\":true,\"algo\":\"grover\""
          << ",\"n_qubits\":" << n
          << ",\"target\":\"" << json_esc(tgt_s) << "\""
          << ",\"iterations\":" << iters
          << ",\"target_prob\":" << json_num(target_prob, 8)
          << ",\"backend_used\":\"" << json_esc(res.backend_used) << "\""
          << ",\"elapsed_ms\":" << json_num(res.stats.elapsed_ms, 4)
          << ",\"peak_bytes\":" << res.stats.peak_bytes
          << ",\"top_probs\":" << serialize_probs(tp)
          << "}";
        return o.str();
    }

    if (algo == "bv") {
        std::string secret = j_str(req, "secret", "101101");
        if (secret.size() < 2 || secret.size() > 16) return json_err("Secret string must be 2 to 16 bits");
        for (char c : secret) {
            if (c != '0' && c != '1') return json_err("Secret string must contain only 0 and 1");
        }
        int n = static_cast<int>(secret.size());
        QuantumCircuit qc = build_bernstein_vazirani_circuit(secret);
        RunResult res = execute_backend(qc, backend, use_cuda, NoiseConfig{}, 42);
        const size_t dim_in = size_t(1) << n;
        std::vector<double> probs_in(dim_in, 0.0);
        for (size_t i = 0; i < res.psi.size(); ++i) {
            probs_in[i & (dim_in - 1)] += std::norm(res.psi[i]);
        }
        size_t best_idx = static_cast<size_t>(
            std::max_element(probs_in.begin(), probs_in.end()) - probs_in.begin());
        std::string rec = format_bitstring(static_cast<uint64_t>(best_idx), n);
        std::ostringstream o;
        o << "{\"ok\":true,\"algo\":\"bv\""
          << ",\"n_qubits\":" << (n + 1)
          << ",\"secret\":\"" << json_esc(secret) << "\""
          << ",\"recovered\":\"" << json_esc(rec) << "\""
          << ",\"exact_match\":" << (rec == secret ? "true" : "false")
          << ",\"success_prob\":" << json_num(probs_in[best_idx], 8)
          << ",\"backend_used\":\"" << json_esc(res.backend_used) << "\""
          << ",\"elapsed_ms\":" << json_num(res.stats.elapsed_ms, 4)
          << ",\"peak_bytes\":" << res.stats.peak_bytes
          << "}";
        return o.str();
    }

    if (algo == "shor") {
        int eq = std::clamp(j_int(req, "error_qubit", 4), -1, 8);
        std::string ep_s = j_str(req, "error_pauli", "Y");
        char ep = ep_s.empty() ? 'I' : static_cast<char>(std::toupper(static_cast<unsigned char>(ep_s[0])));
        if (ep != 'I' && ep != 'X' && ep != 'Y' && ep != 'Z') return json_err("error_pauli must be I, X, Y, or Z");
        double ry = j_num(req, "ry", 1.13);
        double rz = j_num(req, "rz", 0.67);

        QuantumCircuit ref(1, 1);
        ref.ry(ry, 0).rz(rz, 0);
        StrideEngine sref(1);
        sref.run(ref, 42);
        auto in_b = bloch_vector(sref.statevector(), 1, 0);

        QuantumCircuit shor = build_shor_qec_circuit(ry, rz, eq, ep);
        if (backend == "kronecker") backend = "stride_mt"; // 17Q cannot run on dense Kronecker
        RunResult res = execute_backend(shor, backend, use_cuda, NoiseConfig{}, 777);
        auto out_b = bloch_vector(res.psi, 17, 0);
        double dot = in_b[0] * out_b[0] + in_b[1] * out_b[1] + in_b[2] * out_b[2];
        double fid = std::clamp(0.5 * (1.0 + dot), 0.0, 1.0);

        std::ostringstream o;
        o << "{\"ok\":true,\"algo\":\"shor\""
          << ",\"error_qubit\":" << eq
          << ",\"error_pauli\":\"" << ep << "\""
          << ",\"ry\":" << json_num(ry, 4)
          << ",\"rz\":" << json_num(rz, 4)
          << ",\"input_bloch\":[" << json_num(in_b[0], 6) << "," << json_num(in_b[1], 6) << "," << json_num(in_b[2], 6) << "]"
          << ",\"output_bloch\":[" << json_num(out_b[0], 6) << "," << json_num(out_b[1], 6) << "," << json_num(out_b[2], 6) << "]"
          << ",\"fidelity\":" << json_num(fid, 12)
          << ",\"recovered\":" << (fid >= 1.0 - 1e-10 ? "true" : "false")
          << ",\"backend_used\":\"" << json_esc(res.backend_used) << "\""
          << ",\"elapsed_ms\":" << json_num(res.stats.elapsed_ms, 4)
          << ",\"peak_bytes\":" << res.stats.peak_bytes
          << "}";
        return o.str();
    }

    return json_err("Unknown algo. Expected: grover, bv, or shor");
}

std::string handle_custom_bench(const std::string& body, bool use_cuda) {
    JsonObj req = parse_json_object(body);
    int n = std::clamp(j_int(req, "n_qubits", 16), 2, 24);
    int layers = std::clamp(j_int(req, "layers", 20), 1, 50);
    uint64_t seed = static_cast<uint64_t>(std::max(0, j_int(req, "seed", 4242)));
    bool inc_kron = j_bool(req, "include_kron", n <= 10) && (n <= 11);
    bool inc_cuda = j_bool(req, "include_cuda", true) && use_cuda && CudaEngine::is_available();

    QuantumCircuit qc = build_random_circuit(n, layers, seed);
    std::vector<Complex> ref_kron, ref_mt;

    bool kron_ok = false;
    double kron_ms = 0.0;
    size_t kron_b = 0;
    if (inc_kron) {
        KroneckerEngine k;
        k.run(qc, 42);
        kron_ok = true;
        kron_ms = k.last_stats().elapsed_ms;
        kron_b = k.last_stats().peak_bytes;
        ref_kron = k.statevector();
    }

    StrideEngine s1(1);
    s1.run(qc, 42);
    double s1_ms = s1.last_stats().elapsed_ms;
    size_t s1_b = s1.last_stats().peak_bytes;

    StrideEngine smt(0);
    smt.run(qc, 42);
    double smt_ms = smt.last_stats().elapsed_ms;
    size_t smt_b = smt.last_stats().peak_bytes;
    if (n <= 16) ref_mt = smt.statevector();

    double fid_sk = -1.0;
    if (kron_ok && n <= 16) fid_sk = state_fidelity(ref_kron, ref_mt);

    bool cuda_ok = false;
    double cuda_ms = 0.0;
    size_t cuda_b = 0;
    double fid_cs = -1.0;
    if (inc_cuda) {
        CudaEngine gpu;
        bool dl = (n <= 16);
        gpu.run_device(qc, dl, 42);
        cuda_ok = true;
        cuda_ms = gpu.last_stats().elapsed_ms;
        cuda_b = gpu.last_stats().peak_bytes;
        if (dl) fid_cs = state_fidelity(ref_mt, gpu.statevector());
    }

    std::ostringstream o;
    o << "{\"ok\":true"
      << ",\"n_qubits\":" << n
      << ",\"layers\":" << layers
      << ",\"seed\":" << seed
      << ",\"gate_count\":" << qc.gate_count()
      << ",\"kronecker_ok\":" << (kron_ok ? "true" : "false")
      << ",\"kronecker_ms\":" << json_num(kron_ms, 4)
      << ",\"kronecker_bytes\":" << kron_b
      << ",\"stride_1t_ms\":" << json_num(s1_ms, 4)
      << ",\"stride_1t_bytes\":" << s1_b
      << ",\"stride_mt_ms\":" << json_num(smt_ms, 4)
      << ",\"stride_mt_bytes\":" << smt_b
      << ",\"cuda_ok\":" << (cuda_ok ? "true" : "false")
      << ",\"cuda_ms\":" << json_num(cuda_ms, 4)
      << ",\"cuda_bytes\":" << cuda_b
      << ",\"fidelity_stride_vs_kron\":" << (fid_sk >= 0.0 ? json_num(fid_sk, 12) : "null")
      << ",\"fidelity_cuda_vs_stride\":" << (fid_cs >= 0.0 ? json_num(fid_cs, 12) : "null")
      << "}";
    return o.str();
}

std::string handle_verify(bool use_cuda) {
    auto t0 = std::chrono::steady_clock::now();
    auto rows = run_verification_suite(use_cuda, false);
    auto t1 = std::chrono::steady_clock::now();
    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    int passed = 0;
    std::ostringstream o;
    o << "{\"ok\":true,\"elapsed_ms\":" << json_num(ms, 2) << ",\"results\":[";
    for (size_t i = 0; i < rows.size(); ++i) {
        const auto& r = rows[i];
        if (r.passed) ++passed;
        if (i > 0) o << ",";
        o << "{\"name\":\"" << json_esc(r.name) << "\""
          << ",\"n_qubits\":" << r.n_qubits
          << ",\"comparison\":\"" << json_esc(r.comparison) << "\""
          << ",\"metric\":" << json_num(r.metric_value, 12)
          << ",\"tolerance\":" << r.tolerance
          << ",\"passed\":" << (r.passed ? "true" : "false") << "}";
    }
    o << "],\"passed\":" << passed << ",\"total\":" << rows.size() << "}";
    return o.str();
}

// ----------------------------------------------------------------------------
// HTTP Utilities
// ----------------------------------------------------------------------------
bool is_safe_filename(const std::string& name) {
    if (name.empty() || name.size() > 128) return false;
    if (name.find("..") != std::string::npos) return false;
    for (char c : name) {
        if (!(std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '-' || c == '.')) {
            return false;
        }
    }
    return true;
}

std::string read_file_bytes(const std::filesystem::path& p, bool& ok) {
    std::ifstream ifs(p, std::ios::binary);
    if (!ifs) { ok = false; return ""; }
    std::ostringstream oss;
    oss << ifs.rdbuf();
    ok = true;
    return oss.str();
}

void send_all(qf_sock_t sock, const std::string& data) {
    size_t sent = 0;
    while (sent < data.size()) {
#ifdef _WIN32
        int n = send(sock, data.data() + sent, static_cast<int>(data.size() - sent), 0);
#else
        ssize_t n = send(sock, data.data() + sent, data.size() - sent, MSG_NOSIGNAL);
#endif
        if (n <= 0) break;
        sent += static_cast<size_t>(n);
    }
}

void send_http(qf_sock_t sock, int status, const char* status_text, const char* content_type, const std::string& body) {
    std::ostringstream hdr;
    hdr << "HTTP/1.1 " << status << " " << status_text << "\r\n"
        << "Content-Type: " << content_type << "\r\n"
        << "Content-Length: " << body.size() << "\r\n"
        << "Cache-Control: no-store\r\n"
        << "Access-Control-Allow-Origin: *\r\n"
        << "Access-Control-Allow-Methods: GET, POST, OPTIONS\r\n"
        << "Access-Control-Allow-Headers: Content-Type\r\n"
        << "Connection: close\r\n\r\n";
    send_all(sock, hdr.str());
    if (!body.empty()) send_all(sock, body);
}

void open_url_in_browser(const std::string& url) {
#ifdef _WIN32
    ShellExecuteA(nullptr, "open", url.c_str(), nullptr, nullptr, SW_SHOWNORMAL);
#elif defined(__APPLE__)
    std::string cmd = "open \"" + url + "\" >/dev/null 2>&1 &";
    int rc = std::system(cmd.c_str());
    (void)rc;
#else
    if (std::getenv("DISPLAY") || std::getenv("WAYLAND_DISPLAY")) {
        std::string cmd = "xdg-open \"" + url + "\" >/dev/null 2>&1 &";
        int rc = std::system(cmd.c_str());
        (void)rc;
    }
#endif
}

} // namespace

int run_live_server(const HardwareInfo& hw, const LiveServerConfig& cfg) {
#ifdef _WIN32
    WSADATA wsa{};
    if (WSAStartup(MAKEWORD(2, 2), &wsa) != 0) {
        std::cerr << "Error: WSAStartup failed.\n";
        return 1;
    }
#endif

    qf_sock_t srv = QF_INVALID_SOCK;
    int bound_port = -1;
    for (int p = cfg.start_port; p < cfg.start_port + cfg.max_port_tries; ++p) {
        qf_sock_t s = socket(AF_INET, SOCK_STREAM, 0);
        if (s == QF_INVALID_SOCK) continue;
        int opt = 1;
#ifdef _WIN32
        setsockopt(s, SOL_SOCKET, SO_REUSEADDR, reinterpret_cast<const char*>(&opt), sizeof(opt));
#else
        setsockopt(s, SOL_SOCKET, SO_REUSEADDR, &opt, sizeof(opt));
#endif
        sockaddr_in addr{};
        addr.sin_family = AF_INET;
        addr.sin_port = htons(static_cast<uint16_t>(p));
        addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK); // Strictly 127.0.0.1
        if (bind(s, reinterpret_cast<sockaddr*>(&addr), sizeof(addr)) == 0 && listen(s, 16) == 0) {
            srv = s;
            bound_port = p;
            break;
        }
        qf_close_sock(s);
    }

    if (srv == QF_INVALID_SOCK) {
        std::cerr << "Error: Could not bind localhost live server on ports "
                  << cfg.start_port << ".." << (cfg.start_port + cfg.max_port_tries - 1) << "\n";
#ifdef _WIN32
        WSACleanup();
#endif
        return 1;
    }

    std::string url = "http://127.0.0.1:" + std::to_string(bound_port) + "/";
    std::cout << "\n  \033[32m[LIVE ENGINE LAB READY]\033[0m Interactive C++20/CUDA Server: " << url << "\n"
              << "  Press Ctrl+C in terminal (or click 'Stop Server' in the browser) to exit.\n\n"
              << std::flush;

    if (cfg.open_browser) {
        open_url_in_browser(url);
    }

    std::atomic<bool> stop_requested{false};
    const std::filesystem::path report_root(cfg.report_dir);

    while (!stop_requested.load()) {
        qf_sock_t cli = accept(srv, nullptr, nullptr);
        if (cli == QF_INVALID_SOCK) continue;

#ifdef _WIN32
        DWORD tv = 5000;
        setsockopt(cli, SOL_SOCKET, SO_RCVTIMEO, reinterpret_cast<const char*>(&tv), sizeof(tv));
#else
        timeval tv{};
        tv.tv_sec = 5;
        tv.tv_usec = 0;
        setsockopt(cli, SOL_SOCKET, SO_RCVTIMEO, &tv, sizeof(tv));
#endif

        std::string raw;
        char buf[8192];
        size_t header_end = std::string::npos;
        size_t content_length = 0;
        bool too_large = false;

        while (true) {
#ifdef _WIN32
            int n = recv(cli, buf, sizeof(buf), 0);
#else
            ssize_t n = recv(cli, buf, sizeof(buf), 0);
#endif
            if (n <= 0) break;
            raw.append(buf, static_cast<size_t>(n));
            if (header_end == std::string::npos) {
                header_end = raw.find("\r\n\r\n");
                if (header_end != std::string::npos) {
                    std::string hlow = raw.substr(0, header_end);
                    std::transform(hlow.begin(), hlow.end(), hlow.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
                    size_t clp = hlow.find("content-length:");
                    if (clp != std::string::npos) {
                        size_t val_s = clp + 15;
                        while (val_s < hlow.size() && hlow[val_s] == ' ') ++val_s;
                        size_t val_e = hlow.find("\r\n", val_s);
                        content_length = static_cast<size_t>(std::strtoull(
                            hlow.substr(val_s, val_e - val_s).c_str(), nullptr, 10));
                        if (content_length > MAX_BODY_BYTES) {
                            too_large = true;
                            break;
                        }
                    }
                }
            }
            if (header_end != std::string::npos) {
                size_t got_body = raw.size() - (header_end + 4);
                if (got_body >= content_length) break;
            }
            if (raw.size() > MAX_BODY_BYTES + 16384) {
                too_large = true;
                break;
            }
        }

        if (too_large) {
            send_http(cli, 413, "Payload Too Large", "application/json", json_err("Request exceeds 256 KB limit"));
            qf_close_sock(cli);
            continue;
        }
        if (header_end == std::string::npos) {
            qf_close_sock(cli);
            continue;
        }

        std::string first_line = raw.substr(0, raw.find("\r\n"));
        std::istringstream fls(first_line);
        std::string method, path;
        fls >> method >> path;
        size_t qpos = path.find('?');
        if (qpos != std::string::npos) path = path.substr(0, qpos);
        std::string body = raw.substr(header_end + 4);
        if (body.size() > content_length) body.resize(content_length);

        try {
            if (method == "OPTIONS") {
                send_http(cli, 204, "No Content", "text/plain", "");
            } else if (method == "GET" && (path == "/" || path == "/index.html")) {
                bool ok = false;
                std::string html = read_file_bytes(report_root / "index.html", ok);
                if (ok) send_http(cli, 200, "OK", "text/html; charset=utf-8", html);
                else send_http(cli, 404, "Not Found", "text/plain", "report/index.html not found");
            } else if (method == "GET" && path.rfind("/svg/", 0) == 0) {
                std::string name = path.substr(5);
                bool ok = false;
                std::string data = is_safe_filename(name) ? read_file_bytes(report_root / "svg" / name, ok) : "";
                if (ok) send_http(cli, 200, "OK", "image/svg+xml", data);
                else send_http(cli, 404, "Not Found", "text/plain", "SVG not found");
            } else if (method == "GET" && path.rfind("/qasm/", 0) == 0) {
                std::string name = path.substr(6);
                bool ok = false;
                std::string data = is_safe_filename(name) ? read_file_bytes(report_root / "qasm" / name, ok) : "";
                if (ok) send_http(cli, 200, "OK", "text/plain; charset=utf-8", data);
                else send_http(cli, 404, "Not Found", "text/plain", "QASM not found");
            } else if (method == "GET" && path == "/api/status") {
                send_http(cli, 200, "OK", "application/json", handle_status(hw, bound_port, cfg.use_cuda));
            } else if (method == "POST" && path == "/api/run-qasm") {
                send_http(cli, 200, "OK", "application/json", handle_run_qasm(body, cfg.use_cuda));
            } else if (method == "POST" && path == "/api/custom-algo") {
                send_http(cli, 200, "OK", "application/json", handle_custom_algo(body, cfg.use_cuda));
            } else if (method == "POST" && path == "/api/custom-bench") {
                send_http(cli, 200, "OK", "application/json", handle_custom_bench(body, cfg.use_cuda));
            } else if (method == "POST" && path == "/api/verify") {
                send_http(cli, 200, "OK", "application/json", handle_verify(cfg.use_cuda));
            } else if (method == "POST" && path == "/api/shutdown") {
                send_http(cli, 200, "OK", "application/json", "{\"ok\":true,\"message\":\"Server stopping\"}");
                stop_requested.store(true);
            } else {
                send_http(cli, 404, "Not Found", "application/json", json_err("Unknown route: " + path));
            }
        } catch (const std::exception& ex) {
            send_http(cli, 400, "Bad Request", "application/json", json_err(ex.what()));
        }

        qf_close_sock(cli);
    }

    qf_close_sock(srv);
#ifdef _WIN32
    WSACleanup();
#endif
    std::cout << "  [LIVE SERVER STOPPED] Clean shutdown.\n";
    return 0;
}

} // namespace qforge
