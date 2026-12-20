#pragma once

#include "qforge/types.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace qforge {

class QuantumCircuit {
public:
    explicit QuantumCircuit(int num_qubits, int num_clbits = 0, std::string name = "circuit")
        : n_qubits_(num_qubits),
          n_clbits_(num_clbits > 0 ? num_clbits : num_qubits),
          name_(std::move(name)) {
        if (num_qubits < 1) {
            throw std::invalid_argument("QuantumCircuit requires at least 1 qubit");
        }
    }

    int num_qubits() const { return n_qubits_; }
    int num_clbits() const { return n_clbits_; }
    const std::string& name() const { return name_; }
    void set_name(std::string n) { name_ = std::move(n); }
    const std::vector<Instruction>& instructions() const { return ops_; }

    // --- Single-qubit gates ---
    QuantumCircuit& id(int q) { return add_1q(GateType::I, q); }
    QuantumCircuit& x(int q) { return add_1q(GateType::X, q); }
    QuantumCircuit& y(int q) { return add_1q(GateType::Y, q); }
    QuantumCircuit& z(int q) { return add_1q(GateType::Z, q); }
    QuantumCircuit& h(int q) { return add_1q(GateType::H, q); }
    QuantumCircuit& s(int q) { return add_1q(GateType::S, q); }
    QuantumCircuit& sdg(int q) { return add_1q(GateType::Sdg, q); }
    QuantumCircuit& t(int q) { return add_1q(GateType::T, q); }
    QuantumCircuit& tdg(int q) { return add_1q(GateType::Tdg, q); }
    QuantumCircuit& sx(int q) { return add_1q(GateType::SX, q); }

    QuantumCircuit& rx(double theta, int q) { return add_1q(GateType::Rx, q, {theta}); }
    QuantumCircuit& ry(double theta, int q) { return add_1q(GateType::Ry, q, {theta}); }
    QuantumCircuit& rz(double theta, int q) { return add_1q(GateType::Rz, q, {theta}); }
    QuantumCircuit& p(double lam, int q) { return add_1q(GateType::P, q, {lam}); }
    QuantumCircuit& u3(double theta, double phi, double lam, int q) {
        return add_1q(GateType::U3, q, {theta, phi, lam});
    }

    // --- Controlled two-qubit gates ---
    QuantumCircuit& cx(int ctrl, int targ) { return add_c1q(GateType::CX, {ctrl}, targ); }
    QuantumCircuit& cy(int ctrl, int targ) { return add_c1q(GateType::CY, {ctrl}, targ); }
    QuantumCircuit& cz(int ctrl, int targ) { return add_c1q(GateType::CZ, {ctrl}, targ); }
    QuantumCircuit& ch(int ctrl, int targ) { return add_c1q(GateType::CH, {ctrl}, targ); }
    QuantumCircuit& cp(double lam, int ctrl, int targ) { return add_c1q(GateType::CP, {ctrl}, targ, {lam}); }
    QuantumCircuit& crx(double theta, int ctrl, int targ) { return add_c1q(GateType::CRx, {ctrl}, targ, {theta}); }
    QuantumCircuit& cry(double theta, int ctrl, int targ) { return add_c1q(GateType::CRy, {ctrl}, targ, {theta}); }
    QuantumCircuit& crz(double theta, int ctrl, int targ) { return add_c1q(GateType::CRz, {ctrl}, targ, {theta}); }

    QuantumCircuit& swap(int a, int b) {
        check_qubit(a);
        check_qubit(b);
        if (a == b) throw std::invalid_argument("SWAP qubits must be distinct");
        Instruction inst;
        inst.type = GateType::SWAP;
        inst.targets = {a, b};
        ops_.push_back(std::move(inst));
        return *this;
    }

    QuantumCircuit& iswap(int a, int b) {
        check_qubit(a);
        check_qubit(b);
        if (a == b) throw std::invalid_argument("iSWAP qubits must be distinct");
        Instruction inst;
        inst.type = GateType::ISWAP;
        inst.targets = {a, b};
        ops_.push_back(std::move(inst));
        return *this;
    }

    // --- Multi-qubit gates ---
    QuantumCircuit& ccx(int c1, int c2, int targ) { return add_c1q(GateType::CCX, {c1, c2}, targ); }

    QuantumCircuit& cswap(int ctrl, int a, int b) {
        check_qubit(ctrl);
        check_qubit(a);
        check_qubit(b);
        if (ctrl == a || ctrl == b || a == b) {
            throw std::invalid_argument("CSWAP qubits must be distinct");
        }
        Instruction inst;
        inst.type = GateType::CSWAP;
        inst.controls = {ctrl};
        inst.targets = {a, b};
        ops_.push_back(std::move(inst));
        return *this;
    }

    QuantumCircuit& mcx(const std::vector<int>& ctrls, int targ) {
        if (ctrls.empty()) return x(targ);
        if (ctrls.size() == 1) return cx(ctrls[0], targ);
        if (ctrls.size() == 2) return ccx(ctrls[0], ctrls[1], targ);
        return add_c1q(GateType::MCX, ctrls, targ);
    }

    QuantumCircuit& mcz(const std::vector<int>& ctrls, int targ) {
        if (ctrls.empty()) return z(targ);
        if (ctrls.size() == 1) return cz(ctrls[0], targ);
        return add_c1q(GateType::MCZ, ctrls, targ);
    }

    // --- Dynamic operations ---
    QuantumCircuit& measure(int q, int cbit = -1) {
        check_qubit(q);
        int c = (cbit >= 0) ? cbit : q;
        check_clbit(c);
        Instruction inst;
        inst.type = GateType::MEASURE;
        inst.targets = {q};
        inst.clbit = c;
        ops_.push_back(std::move(inst));
        return *this;
    }

    QuantumCircuit& measure_all() {
        int m = std::min(n_qubits_, n_clbits_);
        for (int q = 0; q < m; ++q) {
            measure(q, q);
        }
        return *this;
    }

    QuantumCircuit& reset(int q) {
        check_qubit(q);
        Instruction inst;
        inst.type = GateType::RESET;
        inst.targets = {q};
        ops_.push_back(std::move(inst));
        return *this;
    }

    QuantumCircuit& barrier() {
        Instruction inst;
        inst.type = GateType::BARRIER;
        ops_.push_back(std::move(inst));
        return *this;
    }

    // Attach classical feed-forward condition to the last added instruction.
    QuantumCircuit& c_if(int clbit, int val = 1) {
        if (ops_.empty()) {
            throw std::logic_error("c_if called on an empty circuit");
        }
        check_clbit(clbit);
        ops_.back().has_condition = true;
        ops_.back().cond_clbit = clbit;
        ops_.back().cond_value = val;
        return *this;
    }

    // Append inverse of a unitary circuit (for QFT†, uncomputation, etc.)
    QuantumCircuit inverse() const {
        QuantumCircuit inv(n_qubits_, n_clbits_, name_ + "_dg");
        for (auto it = ops_.rbegin(); it != ops_.rend(); ++it) {
            const auto& op = *it;
            if (!op.is_unitary()) continue;
            Instruction rev = op;
            switch (op.type) {
                case GateType::S:   rev.type = GateType::Sdg; break;
                case GateType::Sdg: rev.type = GateType::S; break;
                case GateType::T:   rev.type = GateType::Tdg; break;
                case GateType::Tdg: rev.type = GateType::T; break;
                case GateType::SX:
                    rev.type = GateType::Rx;
                    rev.params = {-PI * 0.5};
                    break;
                case GateType::Rx:
                case GateType::Ry:
                case GateType::Rz:
                case GateType::P:
                case GateType::CP:
                case GateType::CRx:
                case GateType::CRy:
                case GateType::CRz:
                    rev.params[0] = -op.params[0];
                    break;
                case GateType::U3:
                    // U3(theta, phi, lam)^dg = U3(-theta, -lam, -phi)
                    rev.params = {-op.params[0], -op.params[2], -op.params[1]};
                    break;
                case GateType::ISWAP:
                    // iSWAP^dg = iSWAP then Z on both qubits
                    inv.ops_.push_back(rev);
                    inv.z(op.targets[0]);
                    inv.z(op.targets[1]);
                    continue;
                default:
                    // Self-inverse: I, X, Y, Z, H, CX, CY, CZ, CH, SWAP, CCX, CSWAP, MCX, MCZ
                    break;
            }
            inv.ops_.push_back(std::move(rev));
        }
        return inv;
    }

    // --- Metrics ---
    size_t gate_count() const {
        size_t c = 0;
        for (const auto& op : ops_) {
            if (op.type != GateType::BARRIER) ++c;
        }
        return c;
    }

    size_t unitary_gate_count() const {
        size_t c = 0;
        for (const auto& op : ops_) {
            if (op.is_unitary()) ++c;
        }
        return c;
    }

    size_t two_qubit_gate_count() const {
        size_t c = 0;
        for (const auto& op : ops_) {
            if (op.is_two_or_more_qubit()) ++c;
        }
        return c;
    }

    int depth() const {
        std::vector<int> layer(static_cast<size_t>(n_qubits_), 0);
        int max_d = 0;
        for (const auto& op : ops_) {
            if (op.type == GateType::BARRIER) {
                for (int& l : layer) l = max_d;
                continue;
            }
            int lo = n_qubits_, hi = -1;
            int d = 0;
            for (int q : op.controls) { lo = std::min(lo, q); hi = std::max(hi, q); }
            for (int q : op.targets)  { lo = std::min(lo, q); hi = std::max(hi, q); }
            if (hi < lo) continue;
            for (int q = lo; q <= hi; ++q) d = std::max(d, layer[static_cast<size_t>(q)]);
            int nd = d + 1;
            for (int q = lo; q <= hi; ++q) layer[static_cast<size_t>(q)] = nd;
            max_d = std::max(max_d, nd);
        }
        return max_d;
    }

    // --- Clean ASCII Circuit Diagram ---
    std::string to_ascii(size_t max_cols = 28) const {
        // Assign instructions to columns
        struct Placed {
            size_t op_idx;
            int col;
        };
        std::vector<int> wire_col(static_cast<size_t>(n_qubits_), 0);
        std::vector<Placed> placed;
        int total_cols = 0;
        for (size_t i = 0; i < ops_.size(); ++i) {
            const auto& op = ops_[i];
            if (op.type == GateType::BARRIER) {
                int c = total_cols;
                placed.push_back({i, c});
                total_cols = c + 1;
                std::fill(wire_col.begin(), wire_col.end(), total_cols);
                continue;
            }
            int lo = n_qubits_, hi = -1;
            for (int q : op.controls) { lo = std::min(lo, q); hi = std::max(hi, q); }
            for (int q : op.targets)  { lo = std::min(lo, q); hi = std::max(hi, q); }
            if (hi < lo) continue;
            int c = 0;
            for (int q = lo; q <= hi; ++q) c = std::max(c, wire_col[static_cast<size_t>(q)]);
            placed.push_back({i, c});
            for (int q = lo; q <= hi; ++q) wire_col[static_cast<size_t>(q)] = c + 1;
            total_cols = std::max(total_cols, c + 1);
        }

        int shown_cols = std::min(total_cols, static_cast<int>(max_cols));
        bool truncated = total_cols > shown_cols;

        // Build cell matrix: cell[row][col]
        int n_rows = n_qubits_ * 2 - 1;
        std::vector<std::vector<std::string>> grid(
            static_cast<size_t>(n_rows),
            std::vector<std::string>(static_cast<size_t>(shown_cols)));
        for (int r = 0; r < n_rows; ++r) {
            for (int c = 0; c < shown_cols; ++c) {
                grid[static_cast<size_t>(r)][static_cast<size_t>(c)] = (r % 2 == 0) ? "-----" : "     ";
            }
        }

        auto center = [](const std::string& s, char fill = '-') {
            std::string t = s.size() > 5 ? s.substr(0, 5) : s;
            size_t pad = 5 - t.size();
            size_t l = pad / 2;
            size_t r = pad - l;
            return std::string(l, fill) + t + std::string(r, fill);
        };

        for (const auto& p : placed) {
            if (p.col >= shown_cols) continue;
            const auto& op = ops_[p.op_idx];
            if (op.type == GateType::BARRIER) {
                for (int r = 0; r < n_rows; ++r) {
                    grid[static_cast<size_t>(r)][static_cast<size_t>(p.col)] = "  :  ";
                }
                continue;
            }
            int lo = n_qubits_, hi = -1;
            for (int q : op.controls) { lo = std::min(lo, q); hi = std::max(hi, q); }
            for (int q : op.targets)  { lo = std::min(lo, q); hi = std::max(hi, q); }
            for (int r = lo * 2; r <= hi * 2; ++r) {
                if (r % 2 == 1) {
                    grid[static_cast<size_t>(r)][static_cast<size_t>(p.col)] = "  |  ";
                } else if (grid[static_cast<size_t>(r)][static_cast<size_t>(p.col)] == "-----") {
                    grid[static_cast<size_t>(r)][static_cast<size_t>(p.col)] = "--|--";
                }
            }
            for (int q : op.controls) {
                grid[static_cast<size_t>(q * 2)][static_cast<size_t>(p.col)] = "--*--";
            }
            if (op.type == GateType::SWAP || op.type == GateType::CSWAP) {
                for (int q : op.targets) {
                    grid[static_cast<size_t>(q * 2)][static_cast<size_t>(p.col)] = "--x--";
                }
            } else if (op.type == GateType::CX || op.type == GateType::CCX || op.type == GateType::MCX) {
                grid[static_cast<size_t>(op.targets[0] * 2)][static_cast<size_t>(p.col)] = "-[X]-";
            } else if (op.type == GateType::CZ || op.type == GateType::MCZ) {
                grid[static_cast<size_t>(op.targets[0] * 2)][static_cast<size_t>(p.col)] = "-[Z]-";
            } else if (op.type == GateType::MEASURE) {
                grid[static_cast<size_t>(op.targets[0] * 2)][static_cast<size_t>(p.col)] = "-[M]-";
            } else if (op.type == GateType::ISWAP) {
                grid[static_cast<size_t>(op.targets[0] * 2)][static_cast<size_t>(p.col)] = "[iSw]";
                grid[static_cast<size_t>(op.targets[1] * 2)][static_cast<size_t>(p.col)] = "[iSw]";
            } else {
                std::string lbl = std::string("[") + gate_name(op.type) + "]";
                if (op.has_condition) lbl = std::string("{") + gate_name(op.type) + "}";
                for (int q : op.targets) {
                    grid[static_cast<size_t>(q * 2)][static_cast<size_t>(p.col)] = center(lbl);
                }
            }
        }

        std::ostringstream oss;
        for (int r = 0; r < n_rows; ++r) {
            if (r % 2 == 0) {
                oss << "q" << std::setw(2) << (r / 2) << ": ";
            } else {
                oss << "     ";
            }
            for (int c = 0; c < shown_cols; ++c) {
                oss << grid[static_cast<size_t>(r)][static_cast<size_t>(c)];
            }
            if (truncated) {
                oss << (r % 2 == 0 ? " ..." : "    ");
            }
            oss << "\n";
        }
        return oss.str();
    }

    // --- OpenQASM 2.0 Export (Interoperates with Qiskit / OpenQASM 2.0) ---
    std::string to_qasm2() const {
        std::ostringstream oss;
        oss << std::setprecision(10);
        oss << "OPENQASM 2.0;\n";
        oss << "include \"qelib1.inc\";\n";
        oss << "qreg q[" << n_qubits_ << "];\n";
        oss << "creg c[" << n_clbits_ << "];\n";
        for (const auto& op : ops_) {
            if (op.has_condition) {
                oss << "if(c[" << op.cond_clbit << "]==" << op.cond_value << ") ";
            }
            switch (op.type) {
                case GateType::I:       oss << "id q[" << op.targets[0] << "];\n"; break;
                case GateType::X:       oss << "x q[" << op.targets[0] << "];\n"; break;
                case GateType::Y:       oss << "y q[" << op.targets[0] << "];\n"; break;
                case GateType::Z:       oss << "z q[" << op.targets[0] << "];\n"; break;
                case GateType::H:       oss << "h q[" << op.targets[0] << "];\n"; break;
                case GateType::S:       oss << "s q[" << op.targets[0] << "];\n"; break;
                case GateType::Sdg:     oss << "sdg q[" << op.targets[0] << "];\n"; break;
                case GateType::T:       oss << "t q[" << op.targets[0] << "];\n"; break;
                case GateType::Tdg:     oss << "tdg q[" << op.targets[0] << "];\n"; break;
                case GateType::SX:      oss << "sx q[" << op.targets[0] << "];\n"; break;
                case GateType::Rx:      oss << "rx(" << op.params[0] << ") q[" << op.targets[0] << "];\n"; break;
                case GateType::Ry:      oss << "ry(" << op.params[0] << ") q[" << op.targets[0] << "];\n"; break;
                case GateType::Rz:      oss << "rz(" << op.params[0] << ") q[" << op.targets[0] << "];\n"; break;
                case GateType::P:       oss << "p(" << op.params[0] << ") q[" << op.targets[0] << "];\n"; break;
                case GateType::U3:
                    oss << "u3(" << op.params[0] << "," << op.params[1] << "," << op.params[2]
                        << ") q[" << op.targets[0] << "];\n";
                    break;
                case GateType::CX:
                    oss << "cx q[" << op.controls[0] << "],q[" << op.targets[0] << "];\n"; break;
                case GateType::CY:
                    oss << "cy q[" << op.controls[0] << "],q[" << op.targets[0] << "];\n"; break;
                case GateType::CZ:
                    oss << "cz q[" << op.controls[0] << "],q[" << op.targets[0] << "];\n"; break;
                case GateType::CH:
                    oss << "ch q[" << op.controls[0] << "],q[" << op.targets[0] << "];\n"; break;
                case GateType::CP:
                    oss << "cp(" << op.params[0] << ") q[" << op.controls[0] << "],q[" << op.targets[0] << "];\n"; break;
                case GateType::CRx:
                    oss << "crx(" << op.params[0] << ") q[" << op.controls[0] << "],q[" << op.targets[0] << "];\n"; break;
                case GateType::CRy:
                    oss << "cry(" << op.params[0] << ") q[" << op.controls[0] << "],q[" << op.targets[0] << "];\n"; break;
                case GateType::CRz:
                    oss << "crz(" << op.params[0] << ") q[" << op.controls[0] << "],q[" << op.targets[0] << "];\n"; break;
                case GateType::SWAP:
                    oss << "swap q[" << op.targets[0] << "],q[" << op.targets[1] << "];\n"; break;
                case GateType::CCX:
                    oss << "ccx q[" << op.controls[0] << "],q[" << op.controls[1]
                        << "],q[" << op.targets[0] << "];\n";
                    break;
                case GateType::CSWAP:
                    oss << "cswap q[" << op.controls[0] << "],q[" << op.targets[0]
                        << "],q[" << op.targets[1] << "];\n";
                    break;
                case GateType::MCZ:
                case GateType::MCX:
                    if (op.controls.size() == 3) {
                        int a = op.controls[0], b = op.controls[1], c = op.controls[2], t = op.targets[0];
                        if (op.type == GateType::MCX) oss << "h q[" << t << "];\n";
                        oss << "cp(pi/4) q[" << a << "],q[" << t << "];\n"
                            << "cx q[" << a << "],q[" << b << "];\n"
                            << "cp(-pi/4) q[" << b << "],q[" << t << "];\n"
                            << "cx q[" << a << "],q[" << b << "];\n"
                            << "cp(pi/4) q[" << b << "],q[" << t << "];\n"
                            << "cx q[" << b << "],q[" << c << "];\n"
                            << "cp(-pi/4) q[" << c << "],q[" << t << "];\n"
                            << "cx q[" << a << "],q[" << c << "];\n"
                            << "cp(pi/4) q[" << c << "],q[" << t << "];\n"
                            << "cx q[" << b << "],q[" << c << "];\n"
                            << "cp(-pi/4) q[" << c << "],q[" << t << "];\n"
                            << "cx q[" << a << "],q[" << c << "];\n"
                            << "cp(pi/4) q[" << c << "],q[" << t << "];\n";
                        if (op.type == GateType::MCX) oss << "h q[" << t << "];\n";
                    } else if (op.controls.size() == 2 && op.type == GateType::MCZ) {
                        int a = op.controls[0], b = op.controls[1], t = op.targets[0];
                        oss << "h q[" << t << "];\n"
                            << "ccx q[" << a << "],q[" << b << "],q[" << t << "];\n"
                            << "h q[" << t << "];\n";
                    } else {
                        oss << "// unsupported multi-control gate in QASM2: " << gate_name(op.type)
                            << " (" << op.controls.size() << " controls)\n";
                    }
                    break;
                case GateType::MEASURE:
                    oss << "measure q[" << op.targets[0] << "] -> c[" << op.clbit << "];\n"; break;
                case GateType::RESET:
                    oss << "reset q[" << op.targets[0] << "];\n"; break;
                case GateType::BARRIER:
                    oss << "barrier q;\n"; break;
                default:
                    oss << "// unsupported in QASM2: " << gate_name(op.type) << "\n"; break;
            }
        }
        return oss.str();
    }

    // --- OpenQASM 2.0 Import (Zero-dependency parser) ---
    static QuantumCircuit from_qasm2(const std::string& text) {
        auto trim = [](std::string s) {
            while (!s.empty() && std::isspace(static_cast<unsigned char>(s.front()))) s.erase(s.begin());
            while (!s.empty() && std::isspace(static_cast<unsigned char>(s.back()))) s.pop_back();
            return s;
        };
        auto eval_angle = [](std::string expr) -> double {
            expr.erase(std::remove_if(expr.begin(), expr.end(),
                       [](unsigned char ch) { return std::isspace(ch); }), expr.end());
            auto parse_atom = [](const std::string& a) -> double {
                if (a == "pi") return PI;
                if (a == "-pi") return -PI;
                size_t p = a.find("pi");
                if (p != std::string::npos) {
                    std::string pre = a.substr(0, p);
                    double scale = 1.0;
                    if (pre == "-") scale = -1.0;
                    else if (pre == "+" || pre.empty()) scale = 1.0;
                    else {
                        if (pre.back() == '*') pre.pop_back();
                        scale = std::stod(pre);
                    }
                    std::string post = a.substr(p + 2);
                    if (post.empty()) return scale * PI;
                    if (post[0] == '/') return scale * PI / std::stod(post.substr(1));
                    if (post[0] == '*') return scale * PI * std::stod(post.substr(1));
                }
                return std::stod(a);
            };
            size_t slash = expr.find('/');
            if (slash != std::string::npos && expr.find("pi") == std::string::npos) {
                return std::stod(expr.substr(0, slash)) / std::stod(expr.substr(slash + 1));
            }
            return parse_atom(expr);
        };
        auto parse_idx = [](const std::string& tok) -> int {
            size_t l = tok.find('[');
            size_t r = tok.find(']');
            if (l == std::string::npos || r == std::string::npos || r <= l + 1) {
                throw std::invalid_argument("Invalid qubit/clbit index token: " + tok);
            }
            return std::stoi(tok.substr(l + 1, r - l - 1));
        };
        auto split_commas = [&](const std::string& s) {
            std::vector<std::string> out;
            std::string cur;
            for (char ch : s) {
                if (ch == ',') { out.push_back(trim(cur)); cur.clear(); }
                else cur.push_back(ch);
            }
            if (!trim(cur).empty()) out.push_back(trim(cur));
            return out;
        };

        int nq = 0, nc = 0;
        std::vector<std::string> stmts;
        std::istringstream iss(text);
        std::string line;
        std::string buf;
        while (std::getline(iss, line)) {
            size_t cpos = line.find("//");
            if (cpos != std::string::npos) line = line.substr(0, cpos);
            buf += " " + line;
            size_t semi;
            while ((semi = buf.find(';')) != std::string::npos) {
                std::string st = trim(buf.substr(0, semi));
                buf = buf.substr(semi + 1);
                if (!st.empty()) stmts.push_back(st);
            }
        }

        // Pass 1: find register sizes
        for (const auto& st : stmts) {
            if (st.rfind("qreg ", 0) == 0) {
                nq = std::max(nq, parse_idx(st.substr(5)));
            } else if (st.rfind("creg ", 0) == 0) {
                nc = std::max(nc, parse_idx(st.substr(5)));
            }
        }
        if (nq <= 0) throw std::invalid_argument("QASM file contains no valid qreg declaration");
        if (nc <= 0) nc = nq;

        QuantumCircuit qc(nq, nc, "qasm_imported");
        for (std::string st : stmts) {
            if (st.rfind("OPENQASM", 0) == 0 || st.rfind("include", 0) == 0 ||
                st.rfind("qreg", 0) == 0 || st.rfind("creg", 0) == 0) {
                continue;
            }
            bool has_cond = false;
            int cond_c = 0, cond_v = 1;
            if (st.rfind("if(", 0) == 0 || st.rfind("if (", 0) == 0) {
                size_t lp = st.find('(');
                size_t rp = st.find(')');
                std::string cond = st.substr(lp + 1, rp - lp - 1);
                size_t eq = cond.find("==");
                if (eq != std::string::npos) {
                    cond_c = parse_idx(trim(cond.substr(0, eq)));
                    cond_v = std::stoi(trim(cond.substr(eq + 2)));
                    has_cond = true;
                }
                st = trim(st.substr(rp + 1));
            }
            if (st.rfind("barrier", 0) == 0) {
                qc.barrier();
                continue;
            }
            if (st.rfind("measure", 0) == 0) {
                size_t arrow = st.find("->");
                int q = parse_idx(st.substr(7, arrow - 7));
                int c = parse_idx(st.substr(arrow + 2));
                qc.measure(q, c);
                continue;
            }
            if (st.rfind("reset", 0) == 0) {
                qc.reset(parse_idx(st.substr(5)));
                continue;
            }

            // Parse gate[(params)] args
            size_t sp = st.find_first_of(" \t");
            size_t lp = st.find('(');
            std::string gname;
            std::vector<double> params;
            std::string args_str;
            if (lp != std::string::npos && (sp == std::string::npos || lp < sp)) {
                gname = trim(st.substr(0, lp));
                size_t rp = st.find(')', lp);
                for (const auto& ptok : split_commas(st.substr(lp + 1, rp - lp - 1))) {
                    params.push_back(eval_angle(ptok));
                }
                args_str = trim(st.substr(rp + 1));
            } else {
                gname = trim(st.substr(0, sp));
                args_str = trim(st.substr(sp + 1));
            }
            std::transform(gname.begin(), gname.end(), gname.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            auto arg_toks = split_commas(args_str);
            std::vector<int> qs;
            for (const auto& t : arg_toks) qs.push_back(parse_idx(t));

            if (gname == "id") qc.id(qs[0]);
            else if (gname == "x") qc.x(qs[0]);
            else if (gname == "y") qc.y(qs[0]);
            else if (gname == "z") qc.z(qs[0]);
            else if (gname == "h") qc.h(qs[0]);
            else if (gname == "s") qc.s(qs[0]);
            else if (gname == "sdg") qc.sdg(qs[0]);
            else if (gname == "t") qc.t(qs[0]);
            else if (gname == "tdg") qc.tdg(qs[0]);
            else if (gname == "sx") qc.sx(qs[0]);
            else if (gname == "rx") qc.rx(params[0], qs[0]);
            else if (gname == "ry") qc.ry(params[0], qs[0]);
            else if (gname == "rz") qc.rz(params[0], qs[0]);
            else if (gname == "p" || gname == "u1") qc.p(params[0], qs[0]);
            else if (gname == "u3" || gname == "u") qc.u3(params[0], params[1], params[2], qs[0]);
            else if (gname == "cx") qc.cx(qs[0], qs[1]);
            else if (gname == "cy") qc.cy(qs[0], qs[1]);
            else if (gname == "cz") qc.cz(qs[0], qs[1]);
            else if (gname == "ch") qc.ch(qs[0], qs[1]);
            else if (gname == "cp" || gname == "crz" || gname == "cry" || gname == "crx") {
                if (gname == "cp") qc.cp(params[0], qs[0], qs[1]);
                else if (gname == "crx") qc.crx(params[0], qs[0], qs[1]);
                else if (gname == "cry") qc.cry(params[0], qs[0], qs[1]);
                else qc.crz(params[0], qs[0], qs[1]);
            }
            else if (gname == "swap") qc.swap(qs[0], qs[1]);
            else if (gname == "ccx") qc.ccx(qs[0], qs[1], qs[2]);
            else if (gname == "cswap") qc.cswap(qs[0], qs[1], qs[2]);
            else throw std::invalid_argument("Unsupported QASM2 gate: " + gname);

            if (has_cond) qc.c_if(cond_c, cond_v);
        }
        return qc;
    }

private:
    int n_qubits_;
    int n_clbits_;
    std::string name_;
    std::vector<Instruction> ops_;

    void check_qubit(int q) const {
        if (q < 0 || q >= n_qubits_) {
            throw std::out_of_range("Qubit index " + std::to_string(q) +
                                    " out of range [0, " + std::to_string(n_qubits_ - 1) + "]");
        }
    }

    void check_clbit(int c) const {
        if (c < 0 || c >= n_clbits_) {
            throw std::out_of_range("Classical bit index " + std::to_string(c) +
                                    " out of range [0, " + std::to_string(n_clbits_ - 1) + "]");
        }
    }

    QuantumCircuit& add_1q(GateType g, int q, std::vector<double> params = {}) {
        check_qubit(q);
        Instruction inst;
        inst.type = g;
        inst.targets = {q};
        inst.params = std::move(params);
        ops_.push_back(std::move(inst));
        return *this;
    }

    QuantumCircuit& add_c1q(GateType g, std::vector<int> ctrls, int targ, std::vector<double> params = {}) {
        check_qubit(targ);
        for (int c : ctrls) {
            check_qubit(c);
            if (c == targ) {
                throw std::invalid_argument("Control and target qubits must be distinct");
            }
        }
        Instruction inst;
        inst.type = g;
        inst.controls = std::move(ctrls);
        inst.targets = {targ};
        inst.params = std::move(params);
        ops_.push_back(std::move(inst));
        return *this;
    }
};

} // namespace qforge
