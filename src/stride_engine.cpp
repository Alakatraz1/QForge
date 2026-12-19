#include "qforge/stride_engine.hpp"

#include <chrono>
#include <cmath>
#include <condition_variable>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>

namespace qforge {

namespace {

constexpr int PARALLEL_THRESHOLD_QUBITS = 15;

// Lightweight reusable C++20 thread pool (eliminates OS thread spawn overhead per gate).
class ReusablePool {
public:
    explicit ReusablePool(int num_threads) {
        if (num_threads <= 1) return;
        workers_.reserve(static_cast<size_t>(num_threads - 1));
        for (int t = 1; t < num_threads; ++t) {
            workers_.emplace_back([this, t]() { worker_loop(t); });
        }
    }

    ~ReusablePool() {
        {
            std::lock_guard<std::mutex> lk(mu_);
            stop_ = true;
            ++epoch_;
        }
        cv_start_.notify_all();
        for (auto& w : workers_) w.join();
    }

    void run(size_t total, int active_threads, const std::function<void(size_t, size_t)>& fn) {
        int n = std::min(active_threads, static_cast<int>(workers_.size()) + 1);
        if (n <= 1 || total < 8192) {
            fn(0, total);
            return;
        }
        {
            std::lock_guard<std::mutex> lk(mu_);
            fn_ = &fn;
            total_ = total;
            active_ = n;
            chunk_ = (total + static_cast<size_t>(n) - 1) / static_cast<size_t>(n);
            remaining_ = n - 1;
            ++epoch_;
        }
        cv_start_.notify_all();

        // Calling thread executes slice 0
        fn(0, std::min(chunk_, total));

        std::unique_lock<std::mutex> lk(mu_);
        cv_done_.wait(lk, [this]() { return remaining_ == 0; });
    }

private:
    void worker_loop(int tid) {
        uint64_t seen = 0;
        while (true) {
            const std::function<void(size_t, size_t)>* fn = nullptr;
            size_t begin = 0, end = 0;
            bool run_slice = false;
            {
                std::unique_lock<std::mutex> lk(mu_);
                cv_start_.wait(lk, [this, seen]() { return epoch_ != seen; });
                seen = epoch_;
                if (stop_) return;
                if (tid < active_) {
                    fn = fn_;
                    begin = static_cast<size_t>(tid) * chunk_;
                    end = std::min(begin + chunk_, total_);
                    run_slice = true;
                }
            }
            if (run_slice) {
                if (begin < end) (*fn)(begin, end);
                std::lock_guard<std::mutex> lk(mu_);
                if (--remaining_ == 0) cv_done_.notify_one();
            }
        }
    }

    std::vector<std::thread> workers_;
    std::mutex mu_;
    std::condition_variable cv_start_;
    std::condition_variable cv_done_;
    uint64_t epoch_ = 0;
    bool stop_ = false;
    const std::function<void(size_t, size_t)>* fn_ = nullptr;
    size_t total_ = 0;
    size_t chunk_ = 0;
    int active_ = 1;
    int remaining_ = 0;
};

ReusablePool& global_pool() {
    static unsigned hw = std::thread::hardware_concurrency();
    static ReusablePool pool(hw > 0 ? static_cast<int>(hw) : 1);
    return pool;
}

template <typename Fn>
void parallel_for_range(size_t total, int num_threads, Fn&& fn) {
    if (num_threads <= 1 || total < 8192) {
        fn(0, total);
        return;
    }
    std::function<void(size_t, size_t)> wrapped = std::ref(fn);
    global_pool().run(total, num_threads, wrapped);
}

} // namespace

void StrideEngine::apply_mc1q(int n_qubits, uint64_t ctrl_mask, int target, const Mat2& u) {
    const uint64_t stride = 1ULL << target;
    const uint64_t low_mask = stride - 1ULL;
    const size_t pairs = psi_.size() >> 1;
    const Complex u00 = u.m[0][0], u01 = u.m[0][1];
    const Complex u10 = u.m[1][0], u11 = u.m[1][1];
    Complex* data = psi_.data();

    const int threads = (n_qubits >= PARALLEL_THRESHOLD_QUBITS) ? num_threads_ : 1;

    if (ctrl_mask == 0) {
        parallel_for_range(pairs, threads, [=](size_t begin, size_t end) {
            for (size_t p = begin; p < end; ++p) {
                const size_t i0 = ((p & ~low_mask) << 1) | (p & low_mask);
                const size_t i1 = i0 | stride;
                const Complex a = data[i0];
                const Complex b = data[i1];
                data[i0] = u00 * a + u01 * b;
                data[i1] = u10 * a + u11 * b;
            }
        });
    } else {
        parallel_for_range(pairs, threads, [=](size_t begin, size_t end) {
            for (size_t p = begin; p < end; ++p) {
                const size_t i0 = ((p & ~low_mask) << 1) | (p & low_mask);
                if ((static_cast<uint64_t>(i0) & ctrl_mask) != ctrl_mask) continue;
                const size_t i1 = i0 | stride;
                const Complex a = data[i0];
                const Complex b = data[i1];
                data[i0] = u00 * a + u01 * b;
                data[i1] = u10 * a + u11 * b;
            }
        });
    }
}

void StrideEngine::apply_swap(int n_qubits, uint64_t ctrl_mask, int a, int b, bool is_iswap) {
    const uint64_t ba = 1ULL << a;
    const uint64_t bb = 1ULL << b;
    const size_t dim = psi_.size();
    Complex* data = psi_.data();
    const int threads = (n_qubits >= PARALLEL_THRESHOLD_QUBITS) ? num_threads_ : 1;
    const Complex imag_i(0.0, 1.0);

    parallel_for_range(dim, threads, [=](size_t begin, size_t end) {
        for (size_t i = begin; i < end; ++i) {
            // Only visit |a=0, b=1> half so each pair is swapped exactly once.
            if ((i & ba) != 0 || (i & bb) == 0) continue;
            if ((static_cast<uint64_t>(i) & ctrl_mask) != ctrl_mask) continue;
            const size_t j = i ^ ba ^ bb;
            const Complex va = data[i];
            const Complex vb = data[j];
            if (is_iswap) {
                data[i] = imag_i * vb;
                data[j] = imag_i * va;
            } else {
                data[i] = vb;
                data[j] = va;
            }
        }
    });
}

int StrideEngine::measure_and_collapse(int n_qubits, int q, double rand01, bool do_reset) {
    const uint64_t stride = 1ULL << q;
    const uint64_t low_mask = stride - 1ULL;
    const size_t pairs = psi_.size() >> 1;
    Complex* data = psi_.data();
    double p1 = 0.0;
    for (size_t p = 0; p < pairs; ++p) {
        size_t i0 = ((p & ~low_mask) << 1) | (p & low_mask);
        p1 += std::norm(data[i0 | stride]);
    }
    int outcome = (rand01 < p1) ? 1 : 0;
    double norm = std::sqrt(outcome ? p1 : std::max(0.0, 1.0 - p1));
    double inv_norm = (norm > 1e-15) ? (1.0 / norm) : 0.0;

    const int threads = (n_qubits >= PARALLEL_THRESHOLD_QUBITS) ? num_threads_ : 1;
    parallel_for_range(pairs, threads, [=](size_t begin, size_t end) {
        for (size_t p = begin; p < end; ++p) {
            const size_t i0 = ((p & ~low_mask) << 1) | (p & low_mask);
            const size_t i1 = i0 | stride;
            if (outcome == 0) {
                data[i0] *= inv_norm;
                data[i1] = Complex(0.0, 0.0);
            } else if (do_reset) {
                data[i0] = data[i1] * inv_norm;
                data[i1] = Complex(0.0, 0.0);
            } else {
                data[i0] = Complex(0.0, 0.0);
                data[i1] *= inv_norm;
            }
        }
    });
    return outcome;
}

void StrideEngine::apply_pauli_gate(int n_qubits, int q, char p) {
    if (p == 'X') apply_mc1q(n_qubits, 0, q, gate_X());
    else if (p == 'Y') apply_mc1q(n_qubits, 0, q, gate_Y());
    else if (p == 'Z') apply_mc1q(n_qubits, 0, q, gate_Z());
}

void StrideEngine::apply_noise_after_gate(
    const Instruction& op,
    int n_qubits,
    std::mt19937_64& rng,
    std::uniform_real_distribution<double>& u01) {
    if (!noise_.enabled || !op.is_unitary()) return;

    auto apply_1q_channels = [&](int q) {
        if (noise_.p_depol_1q > 0.0) {
            double r = u01(rng);
            if (r < noise_.p_depol_1q) {
                double which = u01(rng) * 3.0;
                if (which < 1.0) apply_pauli_gate(n_qubits, q, 'X');
                else if (which < 2.0) apply_pauli_gate(n_qubits, q, 'Y');
                else apply_pauli_gate(n_qubits, q, 'Z');
            }
        }
        if (noise_.p_bit_flip > 0.0 && u01(rng) < noise_.p_bit_flip) {
            apply_pauli_gate(n_qubits, q, 'X');
        }
        if (noise_.p_phase_flip > 0.0 && u01(rng) < noise_.p_phase_flip) {
            apply_pauli_gate(n_qubits, q, 'Z');
        }
        if (noise_.p_amp_damp > 0.0) {
            // Monte Carlo Kraus operators:
            // K0 = [[1, 0], [0, sqrt(1-gamma)]], K1 = [[0, sqrt(gamma)], [0, 0]]
            const double gamma = noise_.p_amp_damp;
            const uint64_t stride = 1ULL << q;
            const uint64_t low_mask = stride - 1ULL;
            const size_t pairs = psi_.size() >> 1;
            double p1_pop = 0.0;
            for (size_t p = 0; p < pairs; ++p) {
                size_t i0 = ((p & ~low_mask) << 1) | (p & low_mask);
                p1_pop += std::norm(psi_[i0 | stride]);
            }
            double prob_jump = gamma * p1_pop;
            if (u01(rng) < prob_jump && prob_jump > 1e-15) {
                double inv = 1.0 / std::sqrt(p1_pop);
                for (size_t p = 0; p < pairs; ++p) {
                    size_t i0 = ((p & ~low_mask) << 1) | (p & low_mask);
                    size_t i1 = i0 | stride;
                    psi_[i0] = psi_[i1] * inv;
                    psi_[i1] = Complex(0.0, 0.0);
                }
            } else {
                double damp = std::sqrt(1.0 - gamma);
                double norm = std::sqrt(std::max(1e-15, 1.0 - prob_jump));
                double inv = 1.0 / norm;
                double d_inv = damp * inv;
                for (size_t p = 0; p < pairs; ++p) {
                    size_t i0 = ((p & ~low_mask) << 1) | (p & low_mask);
                    size_t i1 = i0 | stride;
                    psi_[i0] *= inv;
                    psi_[i1] *= d_inv;
                }
            }
        }
    };

    if (op.is_two_or_more_qubit() && noise_.p_depol_2q > 0.0) {
        std::vector<int> qubits = op.controls;
        for (int t : op.targets) qubits.push_back(t);
        for (int q : qubits) {
            if (u01(rng) < noise_.p_depol_2q * 0.5) {
                double which = u01(rng) * 3.0;
                if (which < 1.0) apply_pauli_gate(n_qubits, q, 'X');
                else if (which < 2.0) apply_pauli_gate(n_qubits, q, 'Y');
                else apply_pauli_gate(n_qubits, q, 'Z');
            }
        }
    } else {
        for (int q : op.targets) apply_1q_channels(q);
    }
}

void StrideEngine::run(const QuantumCircuit& circuit, uint64_t seed) {
    const int n = circuit.num_qubits();
    if (n > 29) {
        throw std::runtime_error("StrideEngine exceeds 29-qubit addressing safety limit");
    }
    auto t0 = std::chrono::steady_clock::now();
    const size_t dim = size_t(1) << n;
    psi_.assign(dim, Complex(0.0, 0.0));
    psi_[0] = Complex(1.0, 0.0);
    clbits_.assign(static_cast<size_t>(circuit.num_clbits()), 0);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    for (const auto& op : circuit.instructions()) {
        if (op.type == GateType::BARRIER) continue;
        if (op.has_condition) {
            if (clbits_[static_cast<size_t>(op.cond_clbit)] != op.cond_value) continue;
        }
        if (op.type == GateType::MEASURE) {
            int outcome = measure_and_collapse(n, op.targets[0], u01(rng), false);
            if (op.clbit >= 0) clbits_[static_cast<size_t>(op.clbit)] = outcome;
            continue;
        }
        if (op.type == GateType::RESET) {
            measure_and_collapse(n, op.targets[0], u01(rng), true);
            continue;
        }

        uint64_t ctrl_mask = 0;
        for (int c : op.controls) ctrl_mask |= (1ULL << c);

        if (op.type == GateType::SWAP || op.type == GateType::CSWAP) {
            apply_swap(n, ctrl_mask, op.targets[0], op.targets[1], false);
        } else if (op.type == GateType::ISWAP) {
            apply_swap(n, 0, op.targets[0], op.targets[1], true);
        } else if (op.type == GateType::I) {
            // no-op (still runs noise channel if enabled)
        } else {
            apply_mc1q(n, ctrl_mask, op.targets[0], single_qubit_matrix(op));
        }

        if (noise_.enabled) {
            apply_noise_after_gate(op, n, rng, u01);
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    stats_.engine_name = name();
    stats_.num_qubits = n;
    stats_.num_gates = circuit.gate_count();
    stats_.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    stats_.state_bytes = sizeof(Complex) * dim;
    stats_.peak_bytes = sizeof(Complex) * dim;
    stats_.threads_used = (n >= PARALLEL_THRESHOLD_QUBITS) ? num_threads_ : 1;
}

std::map<std::string, int> StrideEngine::run_shots(
    const QuantumCircuit& circuit,
    int shots,
    uint64_t seed) {
    bool has_mid_measure = false;
    for (const auto& op : circuit.instructions()) {
        if (op.type == GateType::MEASURE || op.type == GateType::RESET || op.has_condition) {
            has_mid_measure = true;
            break;
        }
    }
    if (!noise_.enabled && !has_mid_measure) {
        run(circuit, seed);
        return sample_shots(psi_, circuit.num_qubits(), shots, seed);
    }

    std::map<std::string, int> counts;
    const int n = circuit.num_qubits();
    const int nc = circuit.num_clbits();
    for (int s = 0; s < shots; ++s) {
        run(circuit, seed + static_cast<uint64_t>(s) * 2654435761ULL);
        if (has_mid_measure) {
            std::string bits(static_cast<size_t>(nc), '0');
            for (int c = 0; c < nc; ++c) {
                if (clbits_[static_cast<size_t>(c)]) bits[static_cast<size_t>(nc - 1 - c)] = '1';
            }
            counts[bits]++;
        } else {
            auto one = sample_shots(psi_, n, 1, seed + static_cast<uint64_t>(s) * 11400714819323198485ULL);
            for (const auto& kv : one) counts[kv.first] += kv.second;
        }
    }
    return counts;
}

} // namespace qforge
