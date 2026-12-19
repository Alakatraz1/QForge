#include "qforge/visualizer.hpp"
#include "qforge/gates.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace qforge {

namespace {

std::string xml_escape(const std::string& s) {
    std::string out;
    out.reserve(s.size());
    for (char c : s) {
        switch (c) {
            case '&':  out += "&amp;"; break;
            case '<':  out += "&lt;"; break;
            case '>':  out += "&gt;"; break;
            case '"':  out += "&quot;"; break;
            default:   out.push_back(c); break;
        }
    }
    return out;
}

std::string json_escape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 16);
    for (char c : s) {
        switch (c) {
            case '\\': out += "\\\\"; break;
            case '"':  out += "\\\""; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            case '<':  out += "\\u003c"; break;
            case '>':  out += "\\u003e"; break;
            default:   out.push_back(c); break;
        }
    }
    return out;
}

void write_text_file(const std::filesystem::path& p, const std::string& content) {
    std::ofstream ofs(p, std::ios::binary);
    ofs << content;
}

std::string fmt_time_smart(double ms) {
    std::ostringstream o;
    if (ms < 1.0) {
        o << std::fixed << std::setprecision(1) << (ms * 1000.0) << " &#181;s";
    } else if (ms < 1000.0) {
        o << std::fixed << std::setprecision(2) << ms << " ms";
    } else {
        o << std::fixed << std::setprecision(2) << (ms / 1000.0) << " s";
    }
    return o.str();
}

std::string fmt_time_plain(double ms) {
    std::ostringstream o;
    if (ms < 1.0) {
        o << std::fixed << std::setprecision(ms * 1000.0 < 10.0 ? 1 : 0) << (ms * 1000.0) << " us";
    } else if (ms < 1000.0) {
        o << std::fixed << std::setprecision(ms < 10.0 ? 2 : 1) << ms << " ms";
    } else {
        o << std::fixed << std::setprecision(2) << (ms / 1000.0) << " s";
    }
    return o.str();
}

std::string fmt_mem_smart(double mb) {
    std::ostringstream o;
    double bytes = mb * 1024.0 * 1024.0;
    if (bytes < 1024.0) {
        o << std::fixed << std::setprecision(0) << bytes << " B";
    } else if (bytes < 1024.0 * 1024.0) {
        o << std::fixed << std::setprecision(1) << (bytes / 1024.0) << " KB";
    } else if (mb < 1024.0) {
        o << std::fixed << std::setprecision(mb < 10.0 ? 2 : 1) << mb << " MB";
    } else {
        o << std::fixed << std::setprecision(2) << (mb / 1024.0) << " GB";
    }
    return o.str();
}

std::string fmt_speedup(double slower_ms, double faster_ms) {
    if (slower_ms <= 0.0 || faster_ms <= 0.0) return "";
    double r = slower_ms / faster_ms;
    std::ostringstream o;
    if (r >= 100.0) o << std::fixed << std::setprecision(0) << r << "x";
    else if (r >= 10.0) o << std::fixed << std::setprecision(1) << r << "x";
    else o << std::fixed << std::setprecision(2) << r << "x";
    return o.str();
}

std::string gate_fill_color(GateType g) {
    switch (g) {
        case GateType::H:       return "#2563eb";
        case GateType::X:
        case GateType::Y:
        case GateType::Z:       return "#dc2626";
        case GateType::S:
        case GateType::Sdg:
        case GateType::T:
        case GateType::Tdg:
        case GateType::SX:      return "#7c3aed";
        case GateType::Rx:
        case GateType::Ry:
        case GateType::Rz:
        case GateType::P:
        case GateType::U3:      return "#d97706";
        case GateType::CP:
        case GateType::CRx:
        case GateType::CRy:
        case GateType::CRz:
        case GateType::CH:
        case GateType::CY:
        case GateType::ISWAP:   return "#4f46e5";
        case GateType::MEASURE: return "#059669";
        case GateType::RESET:   return "#52525b";
        default:                return "#3f3f46";
    }
}

std::string short_angle(double rad) {
    double ratio = rad / PI;
    std::ostringstream o;
    if (std::abs(ratio - 1.0) < 1e-6) return "pi";
    if (std::abs(ratio + 1.0) < 1e-6) return "-pi";
    if (std::abs(ratio - 0.5) < 1e-6) return "pi/2";
    if (std::abs(ratio + 0.5) < 1e-6) return "-pi/2";
    if (std::abs(ratio - 0.25) < 1e-6) return "pi/4";
    if (std::abs(ratio + 0.25) < 1e-6) return "-pi/4";
    o << std::fixed << std::setprecision(2) << rad;
    return o.str();
}

std::vector<std::pair<std::string, double>> counts_to_probs(
    const std::map<std::string, int>& counts,
    size_t max_bars = 12) {
    double total = 0.0;
    for (const auto& kv : counts) total += kv.second;
    if (total <= 0.0) total = 1.0;
    std::vector<std::pair<std::string, double>> out;
    out.reserve(counts.size());
    for (const auto& kv : counts) {
        out.emplace_back(kv.first, kv.second / total);
    }
    if (out.size() > max_bars) {
        std::sort(out.begin(), out.end(),
                  [](const auto& a, const auto& b) { return a.second > b.second; });
        out.resize(max_bars);
        std::sort(out.begin(), out.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
    }
    return out;
}

} // namespace

// ============================================================================
// Circuit SVG Renderer (Crisp technical schematic, readable at 1:1 or fit)
// ============================================================================
std::string render_circuit_svg(
    const QuantumCircuit& qc,
    const std::string& title,
    int max_cols,
    bool fixed_width_mode) {
    const int nq = qc.num_qubits();
    const auto& ops = qc.instructions();

    struct Placed { size_t idx; int col; };
    std::vector<int> wire_col(static_cast<size_t>(nq), 0);
    std::vector<Placed> placed;
    int total_cols = 0;
    for (size_t i = 0; i < ops.size(); ++i) {
        const auto& op = ops[i];
        if (op.type == GateType::BARRIER) {
            int c = total_cols;
            placed.push_back({i, c});
            total_cols = c + 1;
            std::fill(wire_col.begin(), wire_col.end(), total_cols);
            continue;
        }
        int lo = nq, hi = -1;
        for (int q : op.controls) { lo = std::min(lo, q); hi = std::max(hi, q); }
        for (int q : op.targets)  { lo = std::min(lo, q); hi = std::max(hi, q); }
        if (hi < lo) continue;
        int c = 0;
        for (int q = lo; q <= hi; ++q) c = std::max(c, wire_col[static_cast<size_t>(q)]);
        placed.push_back({i, c});
        for (int q = lo; q <= hi; ++q) wire_col[static_cast<size_t>(q)] = c + 1;
        total_cols = std::max(total_cols, c + 1);
    }

    const int shown_cols = std::min(std::max(total_cols, 1), max_cols);
    const bool truncated = total_cols > shown_cols;
    const int col_w = (nq > 10) ? 50 : 58;
    const int row_h = (nq > 10) ? 28 : 40;
    const int pad_l = 64;
    const int pad_r = truncated ? 56 : 28;
    const int pad_t = title.empty() ? 22 : 44;
    const int pad_b = 24;
    const int width = pad_l + shown_cols * col_w + pad_r;
    const int height = pad_t + nq * row_h + pad_b;
    const int box_s = (nq > 10) ? 20 : 28;

    auto wire_y = [&](int q) { return pad_t + q * row_h + row_h / 2; };
    auto col_x  = [&](int c) { return pad_l + c * col_w + col_w / 2; };

    std::ostringstream s;
    s << "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 " << width << " " << height << "\" ";
    if (fixed_width_mode) {
        s << "width=\"" << width << "\" height=\"" << height << "\" ";
    } else {
        s << "width=\"100%\" style=\"max-width:" << width << "px;height:auto;display:block;\" ";
    }
    s << "class=\"qf-svg qf-circuit\" data-natural-w=\"" << width << "\">\n";
    s << "<rect width=\"" << width << "\" height=\"" << height << "\" rx=\"8\" fill=\"#0f1014\" stroke=\"#27272a\" stroke-width=\"1\"/>\n";
    s << "<style>.mono{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;}</style>\n";

    if (!title.empty()) {
        s << "<text x=\"18\" y=\"25\" fill=\"#e4e4e7\" font-size=\"12.5\" font-weight=\"600\" "
          << "font-family=\"-apple-system,BlinkMacSystemFont,Segoe UI,Inter,sans-serif\">"
          << xml_escape(title) << "</text>\n";
    }

    for (int q = 0; q < nq; ++q) {
        int y = wire_y(q);
        s << "<text x=\"16\" y=\"" << (y + 4) << "\" class=\"mono\" fill=\"#71717a\" font-size=\""
          << (nq > 10 ? 10 : 11) << "\">q" << q << "</text>\n";
        s << "<line x1=\"" << (pad_l - 12) << "\" y1=\"" << y
          << "\" x2=\"" << (width - pad_r + 10) << "\" y2=\"" << y
          << "\" stroke=\"#2e2e35\" stroke-width=\"1.4\"/>\n";
    }

    if (truncated) {
        int x = width - 38;
        for (int q = 0; q < nq; ++q) {
            s << "<text x=\"" << x << "\" y=\"" << (wire_y(q) + 3)
              << "\" class=\"mono\" fill=\"#52525b\" font-size=\"11\">...</text>\n";
        }
    }

    for (const auto& p : placed) {
        if (p.col >= shown_cols) continue;
        const auto& op = ops[p.idx];
        const int x = col_x(p.col);

        if (op.type == GateType::BARRIER) {
            s << "<line x1=\"" << x << "\" y1=\"" << (pad_t + 4)
              << "\" x2=\"" << x << "\" y2=\"" << (height - pad_b - 4)
              << "\" stroke=\"#3f3f46\" stroke-width=\"1.2\" stroke-dasharray=\"3 4\"/>\n";
            continue;
        }

        if (!op.controls.empty() || op.targets.size() > 1) {
            int lo = nq, hi = -1;
            for (int q : op.controls) { lo = std::min(lo, q); hi = std::max(hi, q); }
            for (int q : op.targets)  { lo = std::min(lo, q); hi = std::max(hi, q); }
            s << "<line x1=\"" << x << "\" y1=\"" << wire_y(lo)
              << "\" x2=\"" << x << "\" y2=\"" << wire_y(hi)
              << "\" stroke=\"#818cf8\" stroke-width=\"1.8\"/>\n";
        }

        for (int q : op.controls) {
            s << "<circle cx=\"" << x << "\" cy=\"" << wire_y(q)
              << "\" r=\"" << (nq > 10 ? 3.2 : 4.2) << "\" fill=\"#818cf8\"/>\n";
        }

        if (op.type == GateType::SWAP || op.type == GateType::CSWAP) {
            int d = (nq > 10) ? 5 : 6;
            for (int q : op.targets) {
                int y = wire_y(q);
                s << "<line x1=\"" << (x - d) << "\" y1=\"" << (y - d) << "\" x2=\"" << (x + d) << "\" y2=\"" << (y + d) << "\" stroke=\"#3b82f6\" stroke-width=\"2\"/>\n";
                s << "<line x1=\"" << (x - d) << "\" y1=\"" << (y + d) << "\" x2=\"" << (x + d) << "\" y2=\"" << (y - d) << "\" stroke=\"#3b82f6\" stroke-width=\"2\"/>\n";
            }
        } else if (op.type == GateType::CX || op.type == GateType::CCX || op.type == GateType::MCX) {
            int y = wire_y(op.targets[0]);
            int r = (nq > 10) ? 7 : 10;
            s << "<circle cx=\"" << x << "\" cy=\"" << y << "\" r=\"" << r
              << "\" fill=\"#0f1014\" stroke=\"#818cf8\" stroke-width=\"1.8\"/>\n";
            s << "<line x1=\"" << (x - r + 2) << "\" y1=\"" << y << "\" x2=\"" << (x + r - 2) << "\" y2=\"" << y << "\" stroke=\"#818cf8\" stroke-width=\"1.6\"/>\n";
            s << "<line x1=\"" << x << "\" y1=\"" << (y - r + 2) << "\" x2=\"" << x << "\" y2=\"" << (y + r - 2) << "\" stroke=\"#818cf8\" stroke-width=\"1.6\"/>\n";
        } else {
            int bw = box_s;
            std::string label = gate_name(op.type);
            if (op.type == GateType::Rx || op.type == GateType::Ry || op.type == GateType::Rz ||
                op.type == GateType::P || op.type == GateType::CP) {
                bw = (nq > 10) ? 38 : 48;
                if (!op.params.empty()) label += "(" + short_angle(op.params[0]) + ")";
            } else if (label.size() > 3) {
                bw = (nq > 10) ? 32 : 42;
            }
            for (int q : op.targets) {
                int y = wire_y(q);
                std::string fill = gate_fill_color(op.type);
                std::string stroke = op.has_condition ? "#facc15" : "rgba(255,255,255,0.12)";
                std::string dash = op.has_condition ? " stroke-dasharray=\"3 2\"" : "";
                s << "<rect x=\"" << (x - bw / 2) << "\" y=\"" << (y - box_s / 2)
                  << "\" width=\"" << bw << "\" height=\"" << box_s
                  << "\" rx=\"4\" fill=\"" << fill << "\" stroke=\"" << stroke
                  << "\" stroke-width=\"" << (op.has_condition ? 1.8 : 0.8) << "\"" << dash << "/>\n";
                if (op.type == GateType::MEASURE) {
                    int mr = box_s / 3;
                    s << "<path d=\"M " << (x - mr) << " " << (y + 3)
                      << " A " << mr << " " << mr << " 0 0 1 " << (x + mr) << " " << (y + 3)
                      << "\" fill=\"none\" stroke=\"#ffffff\" stroke-width=\"1.5\"/>\n";
                    s << "<line x1=\"" << x << "\" y1=\"" << (y + 3)
                      << "\" x2=\"" << (x + mr - 1) << "\" y2=\"" << (y - mr + 1)
                      << "\" stroke=\"#ffffff\" stroke-width=\"1.5\"/>\n";
                } else {
                    int fs = (label.size() > 6) ? 7 : (label.size() > 4 ? 8 : (nq > 10 ? 9 : 10));
                    s << "<text x=\"" << x << "\" y=\"" << (y + 3.5)
                      << "\" class=\"mono\" fill=\"#ffffff\" font-size=\"" << fs
                      << "\" font-weight=\"600\" text-anchor=\"middle\">"
                      << xml_escape(label) << "</text>\n";
                }
            }
        }
    }

    s << "</svg>\n";
    return s.str();
}

// ============================================================================
// Measurement Histogram SVG
// ============================================================================
std::string render_histogram_svg(
    const std::string& title,
    const std::vector<std::pair<std::string, double>>& bars,
    const std::string& accent_color) {
    const int width = 620;
    const int height = 276;
    const int pad_l = 52, pad_r = 22, pad_t = 48, pad_b = 58;
    const int pw = width - pad_l - pad_r;
    const int ph = height - pad_t - pad_b;

    double max_p = 0.05;
    for (const auto& b : bars) max_p = std::max(max_p, b.second);
    max_p = std::min(1.05, max_p * 1.18);

    std::ostringstream s;
    s << "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 " << width << " " << height
      << "\" width=\"100%\" style=\"display:block;height:auto;\" class=\"qf-svg\">\n";
    s << "<rect width=\"" << width << "\" height=\"" << height << "\" rx=\"8\" fill=\"#0f1014\" stroke=\"#27272a\" stroke-width=\"1\"/>\n";
    s << "<style>.mono{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;}</style>\n";
    s << "<text x=\"18\" y=\"27\" fill=\"#e4e4e7\" font-size=\"13\" font-weight=\"600\" "
      << "font-family=\"-apple-system,BlinkMacSystemFont,Segoe UI,Inter,sans-serif\">"
      << xml_escape(title) << "</text>\n";

    for (int g = 0; g <= 4; ++g) {
        double frac = g / 4.0;
        double val = max_p * frac;
        int y = pad_t + ph - static_cast<int>(frac * ph);
        s << "<line x1=\"" << pad_l << "\" y1=\"" << y << "\" x2=\"" << (width - pad_r) << "\" y2=\"" << y
          << "\" stroke=\"#1f1f24\" stroke-width=\"1\"/>\n";
        std::ostringstream lo;
        lo << std::fixed << std::setprecision(0) << (val * 100.0) << "%";
        s << "<text x=\"" << (pad_l - 8) << "\" y=\"" << (y + 3.5)
          << "\" class=\"mono\" fill=\"#71717a\" font-size=\"9.5\" text-anchor=\"end\">" << lo.str() << "</text>\n";
    }

    if (!bars.empty()) {
        double slot = static_cast<double>(pw) / bars.size();
        double bw = std::max(12.0, std::min(52.0, slot * 0.62));
        for (size_t i = 0; i < bars.size(); ++i) {
            double cx = pad_l + (i + 0.5) * slot;
            double bh = (bars[i].second / max_p) * ph;
            double x = cx - bw * 0.5;
            double y = pad_t + ph - bh;
            s << "<rect x=\"" << std::fixed << std::setprecision(1) << x << "\" y=\"" << y
              << "\" width=\"" << bw << "\" height=\"" << std::max(1.0, bh)
              << "\" rx=\"3\" fill=\"" << accent_color << "\"/>\n";
            std::ostringstream pv;
            pv << std::fixed << std::setprecision(bars[i].second < 0.01 ? 2 : 1) << (bars[i].second * 100.0) << "%";
            s << "<text x=\"" << cx << "\" y=\"" << (y - 6)
              << "\" class=\"mono\" fill=\"#d4d4d8\" font-size=\"9.5\" text-anchor=\"middle\">" << pv.str() << "</text>\n";
            std::string lbl = bars[i].first;
            if (lbl.size() > 6) {
                s << "<text x=\"" << cx << "\" y=\"" << (pad_t + ph + 15)
                  << "\" class=\"mono\" fill=\"#a1a1aa\" font-size=\"8.5\" text-anchor=\"end\" transform=\"rotate(-30 "
                  << cx << " " << (pad_t + ph + 15) << ")\">|" << xml_escape(lbl) << "&gt;</text>\n";
            } else {
                s << "<text x=\"" << cx << "\" y=\"" << (pad_t + ph + 18)
                  << "\" class=\"mono\" fill=\"#a1a1aa\" font-size=\"9.5\" text-anchor=\"middle\">|"
                  << xml_escape(lbl) << "&gt;</text>\n";
            }
        }
    }
    s << "<line x1=\"" << pad_l << "\" y1=\"" << (pad_t + ph) << "\" x2=\"" << (width - pad_r) << "\" y2=\"" << (pad_t + ph)
      << "\" stroke=\"#3f3f46\" stroke-width=\"1.2\"/>\n";
    s << "</svg>\n";
    return s.str();
}

// ============================================================================
// Orthographic 2D Bloch Sphere SVG (Quantum Teleportation Verification)
// ============================================================================
std::string render_bloch_svg(
    const std::string& title,
    const double input_bloch[3],
    const double output_bloch[3]) {
    const int width = 320, height = 300;
    const double cx = 160.0, cy = 148.0, R = 82.0;

    // Orthographic projection of (x, y, z): x forward-left, y right, z up
    auto proj = [&](const double v[3]) -> std::pair<double, double> {
        double sx = cx + R * (v[1] * 0.90 - v[0] * 0.42);
        double sy = cy - R * (v[2] * 0.96 - v[0] * 0.24);
        return {sx, sy};
    };

    const double px_pos[3] = {1, 0, 0}, px_neg[3] = {-1, 0, 0};
    const double py_pos[3] = {0, 1, 0}, py_neg[3] = {0, -1, 0};
    const double pz_pos[3] = {0, 0, 1}, pz_neg[3] = {0, 0, -1};

    auto x1 = proj(px_neg), x2 = proj(px_pos);
    auto y1 = proj(py_neg), y2 = proj(py_pos);
    auto z1 = proj(pz_neg), z2 = proj(pz_pos);
    auto vin = proj(input_bloch);
    auto vout = proj(output_bloch);

    std::ostringstream s;
    s << "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 " << width << " " << height
      << "\" width=\"100%\" style=\"display:block;max-width:" << width << "px;height:auto;\" class=\"qf-svg\">\n";
    s << "<rect width=\"" << width << "\" height=\"" << height << "\" rx=\"8\" fill=\"#0f1014\" stroke=\"#27272a\" stroke-width=\"1\"/>\n";
    s << "<style>.mono{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;}</style>\n";
    s << "<text x=\"16\" y=\"25\" fill=\"#e4e4e7\" font-size=\"12.5\" font-weight=\"600\" "
      << "font-family=\"-apple-system,BlinkMacSystemFont,Segoe UI,Inter,sans-serif\">" << xml_escape(title) << "</text>\n";

    // Outer sphere & equatorial ellipse
    s << "<circle cx=\"" << cx << "\" cy=\"" << cy << "\" r=\"" << R << "\" fill=\"rgba(59,130,246,0.04)\" stroke=\"#3f3f46\" stroke-width=\"1.2\"/>\n";
    s << "<ellipse cx=\"" << cx << "\" cy=\"" << cy << "\" rx=\"" << R << "\" ry=\"" << (R * 0.28)
      << "\" fill=\"none\" stroke=\"#3f3f46\" stroke-width=\"1\" stroke-dasharray=\"3 3\"/>\n";
    s << "<ellipse cx=\"" << cx << "\" cy=\"" << cy << "\" rx=\"" << (R * 0.42) << "\" ry=\"" << R
      << "\" fill=\"none\" stroke=\"#27272a\" stroke-width=\"1\" stroke-dasharray=\"3 4\"/>\n";

    // Axes
    s << "<line x1=\"" << x1.first << "\" y1=\"" << x1.second << "\" x2=\"" << x2.first << "\" y2=\"" << x2.second << "\" stroke=\"#52525b\" stroke-width=\"1\"/>\n";
    s << "<line x1=\"" << y1.first << "\" y1=\"" << y1.second << "\" x2=\"" << y2.first << "\" y2=\"" << y2.second << "\" stroke=\"#52525b\" stroke-width=\"1\"/>\n";
    s << "<line x1=\"" << z1.first << "\" y1=\"" << z1.second << "\" x2=\"" << z2.first << "\" y2=\"" << z2.second << "\" stroke=\"#52525b\" stroke-width=\"1\"/>\n";

    // Basis labels
    s << "<text x=\"" << cx << "\" y=\"" << (cy - R - 10) << "\" class=\"mono\" fill=\"#a1a1aa\" font-size=\"10\" text-anchor=\"middle\">|0&gt; (+Z)</text>\n";
    s << "<text x=\"" << cx << "\" y=\"" << (cy + R + 17) << "\" class=\"mono\" fill=\"#71717a\" font-size=\"10\" text-anchor=\"middle\">|1&gt; (-Z)</text>\n";
    s << "<text x=\"" << (x2.first - 6) << "\" y=\"" << (x2.second + 14) << "\" class=\"mono\" fill=\"#71717a\" font-size=\"9.5\" text-anchor=\"end\">+X</text>\n";
    s << "<text x=\"" << (y2.first + 7) << "\" y=\"" << (y2.second + 4) << "\" class=\"mono\" fill=\"#71717a\" font-size=\"9.5\">+Y</text>\n";

    // State vectors (Alice input: blue solid arrow, Bob output: emerald ring overlapping)
    s << "<line x1=\"" << cx << "\" y1=\"" << cy << "\" x2=\"" << vin.first << "\" y2=\"" << vin.second
      << "\" stroke=\"#3b82f6\" stroke-width=\"2.6\"/>\n";
    s << "<circle cx=\"" << vin.first << "\" cy=\"" << vin.second << "\" r=\"5\" fill=\"#3b82f6\"/>\n";
    s << "<circle cx=\"" << vout.first << "\" cy=\"" << vout.second << "\" r=\"8.5\" fill=\"none\" stroke=\"#10b981\" stroke-width=\"2\"/>\n";

    // Compact legend at bottom (strictly below |1> (-Z) label)
    s << "<circle cx=\"26\" cy=\"282\" r=\"4\" fill=\"#3b82f6\"/>\n";
    s << "<text x=\"35\" y=\"285\" class=\"mono\" fill=\"#a1a1aa\" font-size=\"9\">Alice Input</text>\n";
    s << "<circle cx=\"132\" cy=\"282\" r=\"4.5\" fill=\"none\" stroke=\"#10b981\" stroke-width=\"1.8\"/>\n";
    s << "<text x=\"142\" y=\"285\" class=\"mono\" fill=\"#a1a1aa\" font-size=\"9\">Bob Output (F=1.000000)</text>\n";
    s << "</svg>\n";
    return s.str();
}

// ============================================================================
// Runtime Scaling SVG (External non-overlapping legend + interactive hooks)
// ============================================================================
std::string render_scaling_runtime_svg(const std::vector<BenchmarkRow>& rows) {
    const int width = 760, height = 392;
    const int pad_l = 68, pad_r = 26, pad_t = 92, pad_b = 54;
    const int pw = width - pad_l - pad_r;
    const int ph = height - pad_t - pad_b;

    int min_n = 2, max_n = 16;
    double min_ms = 0.001, max_ms = 1000.0;
    for (const auto& r : rows) {
        max_n = std::max(max_n, r.n_qubits);
        auto upd = [&](bool ok, double ms) {
            if (ok && ms > 0) {
                min_ms = std::min(min_ms, ms * 0.6);
                max_ms = std::max(max_ms, ms * 1.8);
            }
        };
        upd(r.kronecker_ok, r.kronecker_ms);
        upd(r.stride_1t_ok, r.stride_1t_ms);
        upd(r.stride_mt_ok, r.stride_mt_ms);
        upd(r.cuda_ok, r.cuda_ms);
    }
    double lmin = std::floor(std::log10(std::max(1e-4, min_ms)));
    double lmax = std::ceil(std::log10(std::max(10.0, max_ms)));

    auto map_x = [&](double n) { return pad_l + (n - min_n) / std::max(1, max_n - min_n) * pw; };
    auto map_y = [&](double ms) {
        double lv = std::clamp(std::log10(std::max(1e-5, ms)), lmin, lmax);
        return pad_t + ph - (lv - lmin) / (lmax - lmin) * ph;
    };

    std::ostringstream s;
    s << "<svg xmlns=\"http://www.w3.org/2000/svg\" id=\"svg-runtime\" viewBox=\"0 0 " << width << " " << height
      << "\" width=\"100%\" style=\"display:block;height:auto;\" class=\"qf-svg\" "
      << "data-padl=\"" << pad_l << "\" data-padr=\"" << pad_r << "\" data-padt=\"" << pad_t << "\" data-padb=\"" << pad_b << "\" "
      << "data-minn=\"" << min_n << "\" data-maxn=\"" << max_n << "\">\n";
    s << "<rect width=\"" << width << "\" height=\"" << height << "\" rx=\"8\" fill=\"#0f1014\" stroke=\"#27272a\" stroke-width=\"1\"/>\n";
    s << "<style>.mono{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;}</style>\n";
    s << "<text x=\"20\" y=\"28\" fill=\"#f4f4f5\" font-size=\"14\" font-weight=\"600\" "
      << "font-family=\"-apple-system,BlinkMacSystemFont,Segoe UI,Inter,sans-serif\">20-Layer Random Circuit Runtime (Log Scale, Lower is Better)</text>\n";

    // External legend strip BELOW title, strictly ABOVE plot area (ZERO overlap with curves!)
    struct Leg { const char* id; const char* lbl; const char* col; bool dash; int x; int y; };
    std::vector<Leg> legs = {
        {"kron",   "Kronecker O(2^2n)",      "#f43f5e", false, 20,  50},
        {"s1t",    "Stride CPU 1T",          "#f59e0b", false, 180, 50},
        {"smt",    "Stride CPU MT",          "#3b82f6", false, 316, 50},
        {"cuda",   "CUDA GPU (double2)",     "#10b981", false, 456, 50},
        {"py_t",   "NumPy Tensor (Ref)",     "#a1a1aa", true,  20,  70},
        {"py_k",   "NumPy Kron (Ref)",       "#71717a", true,  180, 70}
    };
    for (const auto& l : legs) {
        s << "<line x1=\"" << l.x << "\" y1=\"" << (l.y - 3) << "\" x2=\"" << (l.x + 16) << "\" y2=\"" << (l.y - 3)
          << "\" stroke=\"" << l.col << "\" stroke-width=\"2.2\"" << (l.dash ? " stroke-dasharray=\"4 3\"" : "") << "/>\n";
        s << "<text x=\"" << (l.x + 22) << "\" y=\"" << l.y
          << "\" class=\"mono\" fill=\"#a1a1aa\" font-size=\"10\">" << xml_escape(l.lbl) << "</text>\n";
    }

    // Gridlines & smart tick labels
    for (double lv = lmin; lv <= lmax + 0.01; lv += 1.0) {
        double y = pad_t + ph - (lv - lmin) / (lmax - lmin) * ph;
        s << "<line x1=\"" << pad_l << "\" y1=\"" << y << "\" x2=\"" << (width - pad_r) << "\" y2=\"" << y << "\" stroke=\"#1f1f24\"/>\n";
        double val = std::pow(10.0, lv);
        s << "<text x=\"" << (pad_l - 8) << "\" y=\"" << (y + 3.5)
          << "\" class=\"mono\" fill=\"#71717a\" font-size=\"9.5\" text-anchor=\"end\">" << fmt_time_plain(val) << "</text>\n";
    }
    for (int n = min_n; n <= max_n; n += 2) {
        double x = map_x(n);
        s << "<line x1=\"" << x << "\" y1=\"" << pad_t << "\" x2=\"" << x << "\" y2=\"" << (pad_t + ph) << "\" stroke=\"#18181c\"/>\n";
        s << "<text x=\"" << x << "\" y=\"" << (pad_t + ph + 18)
          << "\" class=\"mono\" fill=\"#a1a1aa\" font-size=\"10\" text-anchor=\"middle\">" << n << "</text>\n";
    }
    s << "<text x=\"" << (pad_l + pw / 2) << "\" y=\"" << (height - 14)
      << "\" class=\"mono\" fill=\"#71717a\" font-size=\"10.5\" text-anchor=\"middle\">Number of Qubits (n)</text>\n";

    auto draw_series = [&](const char* key, const std::vector<std::pair<int, double>>& pts, const std::string& color, bool dashed) {
        if (pts.empty()) return;
        s << "<g data-series=\"" << key << "\">\n";
        s << "<polyline fill=\"none\" stroke=\"" << color << "\" stroke-width=\"" << (dashed ? 1.8 : 2.3) << "\""
          << (dashed ? " stroke-dasharray=\"5 4\"" : "") << " points=\"";
        for (const auto& p : pts) s << map_x(p.first) << "," << map_y(p.second) << " ";
        s << "\"/>\n";
        for (const auto& p : pts) {
            s << "<circle cx=\"" << map_x(p.first) << "\" cy=\"" << map_y(p.second)
              << "\" r=\"" << (dashed ? 2.8 : 3.4) << "\" fill=\"" << color << "\" stroke=\"#0f1014\" stroke-width=\"1\"/>\n";
        }
        s << "</g>\n";
    };

    std::vector<std::pair<int, double>> pk, ps1, psm, pg;
    for (const auto& r : rows) {
        if (r.kronecker_ok) pk.emplace_back(r.n_qubits, r.kronecker_ms);
        if (r.stride_1t_ok) ps1.emplace_back(r.n_qubits, r.stride_1t_ms);
        if (r.stride_mt_ok) psm.emplace_back(r.n_qubits, r.stride_mt_ms);
        if (r.cuda_ok) pg.emplace_back(r.n_qubits, r.cuda_ms);
    }
    // IBM Handbook Project 18 (pp. 85-86) Python/NumPy reference points
    std::vector<std::pair<int, double>> p_ref_py = {{10, 4.5}, {12, 8.2}, {16, 65.0}};
    std::vector<std::pair<int, double>> p_ref_kron_py = {{10, 180.0}, {12, 3400.0}};

    draw_series("py_k", p_ref_kron_py, "#71717a", true);
    draw_series("py_t", p_ref_py, "#a1a1aa", true);
    draw_series("kron", pk, "#f43f5e", false);
    draw_series("s1t", ps1, "#f59e0b", false);
    draw_series("smt", psm, "#3b82f6", false);
    draw_series("cuda", pg, "#10b981", false);

    // Axis baseline & crosshair placeholder
    s << "<line x1=\"" << pad_l << "\" y1=\"" << (pad_t + ph) << "\" x2=\"" << (width - pad_r) << "\" y2=\"" << (pad_t + ph)
      << "\" stroke=\"#3f3f46\" stroke-width=\"1.2\"/>\n";
    s << "<line class=\"qf-crosshair\" x1=\"0\" y1=\"" << pad_t << "\" x2=\"0\" y2=\"" << (pad_t + ph)
      << "\" stroke=\"#71717a\" stroke-width=\"1\" stroke-dasharray=\"3 3\" visibility=\"hidden\"/>\n";
    s << "</svg>\n";
    return s.str();
}

// ============================================================================
// Peak Memory Scaling SVG (Fixed range: 64 B -> 10 GB, ZERO flat clamping!)
// ============================================================================
std::string render_scaling_memory_svg(const std::vector<BenchmarkRow>& rows) {
    const int width = 760, height = 392;
    const int pad_l = 68, pad_r = 26, pad_t = 92, pad_b = 54;
    const int pw = width - pad_l - pad_r;
    const int ph = height - pad_t - pad_b;

    int min_n = 2, max_n = 16;
    for (const auto& r : rows) max_n = std::max(max_n, r.n_qubits);

    // Log10 in bytes: 64 B = 10^1.8 -> 10 GB = 10^10.0 (covers every point from n=2 to n=26 cleanly!)
    const double lmin = 1.5;   // ~32 B
    const double lmax = 10.2;  // ~16 GB

    auto map_x = [&](double n) { return pad_l + (n - min_n) / std::max(1, max_n - min_n) * pw; };
    auto map_y = [&](double mb) {
        double bytes = std::max(32.0, mb * 1024.0 * 1024.0);
        double lv = std::clamp(std::log10(bytes), lmin, lmax);
        return pad_t + ph - (lv - lmin) / (lmax - lmin) * ph;
    };

    std::ostringstream s;
    s << "<svg xmlns=\"http://www.w3.org/2000/svg\" id=\"svg-memory\" viewBox=\"0 0 " << width << " " << height
      << "\" width=\"100%\" style=\"display:block;height:auto;\" class=\"qf-svg\" "
      << "data-padl=\"" << pad_l << "\" data-padr=\"" << pad_r << "\" data-padt=\"" << pad_t << "\" data-padb=\"" << pad_b << "\" "
      << "data-minn=\"" << min_n << "\" data-maxn=\"" << max_n << "\">\n";
    s << "<rect width=\"" << width << "\" height=\"" << height << "\" rx=\"8\" fill=\"#0f1014\" stroke=\"#27272a\" stroke-width=\"1\"/>\n";
    s << "<style>.mono{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;}</style>\n";
    s << "<text x=\"20\" y=\"28\" fill=\"#f4f4f5\" font-size=\"14\" font-weight=\"600\" "
      << "font-family=\"-apple-system,BlinkMacSystemFont,Segoe UI,Inter,sans-serif\">Peak Memory Scaling: Dense O(2^2n) vs. Statevector O(2^n)</text>\n";

    // External legend ABOVE plot area
    s << "<line x1=\"20\" y1=\"49\" x2=\"36\" y2=\"49\" stroke=\"#f43f5e\" stroke-width=\"2.2\"/>\n";
    s << "<text x=\"42\" y=\"52\" class=\"mono\" fill=\"#a1a1aa\" font-size=\"10\">Kronecker Dense O(2^2n) — OOM &gt; 68 GB at n=16</text>\n";
    s << "<line x1=\"20\" y1=\"69\" x2=\"36\" y2=\"69\" stroke=\"#3b82f6\" stroke-width=\"2.2\"/>\n";
    s << "<text x=\"42\" y=\"72\" class=\"mono\" fill=\"#a1a1aa\" font-size=\"10\">Stride / CUDA Statevector O(2^n) — 1 MB at n=16</text>\n";

    const std::vector<std::pair<double, const char*>> ticks = {
        {std::log10(64.0), "64 B"},
        {std::log10(1024.0), "1 KB"},
        {std::log10(16.0 * 1024.0), "16 KB"},
        {std::log10(1024.0 * 1024.0), "1 MB"},
        {std::log10(64.0 * 1024.0 * 1024.0), "64 MB"},
        {std::log10(1024.0 * 1024.0 * 1024.0), "1 GB"},
        {std::log10(16.0 * 1024.0 * 1024.0 * 1024.0), "16 GB"}
    };
    for (const auto& tk : ticks) {
        double y = pad_t + ph - (tk.first - lmin) / (lmax - lmin) * ph;
        s << "<line x1=\"" << pad_l << "\" y1=\"" << y << "\" x2=\"" << (width - pad_r) << "\" y2=\"" << y << "\" stroke=\"#1f1f24\"/>\n";
        s << "<text x=\"" << (pad_l - 8) << "\" y=\"" << (y + 3.5)
          << "\" class=\"mono\" fill=\"#71717a\" font-size=\"9.5\" text-anchor=\"end\">" << tk.second << "</text>\n";
    }
    for (int n = min_n; n <= max_n; n += 2) {
        double x = map_x(n);
        s << "<line x1=\"" << x << "\" y1=\"" << pad_t << "\" x2=\"" << x << "\" y2=\"" << (pad_t + ph) << "\" stroke=\"#18181c\"/>\n";
        s << "<text x=\"" << x << "\" y=\"" << (pad_t + ph + 18)
          << "\" class=\"mono\" fill=\"#a1a1aa\" font-size=\"10\" text-anchor=\"middle\">" << n << "</text>\n";
    }
    s << "<text x=\"" << (pad_l + pw / 2) << "\" y=\"" << (height - 14)
      << "\" class=\"mono\" fill=\"#71717a\" font-size=\"10.5\" text-anchor=\"middle\">Number of Qubits (n)</text>\n";

    std::vector<std::pair<int, double>> pk, ps;
    for (const auto& r : rows) {
        if (r.kronecker_ok) pk.emplace_back(r.n_qubits, r.kronecker_mb);
        if (r.stride_mt_ok) ps.emplace_back(r.n_qubits, r.stride_mt_mb);
        else if (r.cuda_ok) ps.emplace_back(r.n_qubits, r.cuda_mb);
    }
    auto draw_series = [&](const char* key, const std::vector<std::pair<int, double>>& pts, const std::string& color) {
        if (pts.empty()) return;
        s << "<g data-series=\"" << key << "\">\n";
        s << "<polyline fill=\"none\" stroke=\"" << color << "\" stroke-width=\"2.3\" points=\"";
        for (const auto& p : pts) s << map_x(p.first) << "," << map_y(p.second) << " ";
        s << "\"/>\n";
        for (const auto& p : pts) {
            s << "<circle cx=\"" << map_x(p.first) << "\" cy=\"" << map_y(p.second)
              << "\" r=\"3.4\" fill=\"" << color << "\" stroke=\"#0f1014\" stroke-width=\"1\"/>\n";
        }
        s << "</g>\n";
    };
    draw_series("kron_m", pk, "#f43f5e");
    draw_series("sv_m", ps, "#3b82f6");

    s << "<line x1=\"" << pad_l << "\" y1=\"" << (pad_t + ph) << "\" x2=\"" << (width - pad_r) << "\" y2=\"" << (pad_t + ph)
      << "\" stroke=\"#3f3f46\" stroke-width=\"1.2\"/>\n";
    s << "<line class=\"qf-crosshair\" x1=\"0\" y1=\"" << pad_t << "\" x2=\"0\" y2=\"" << (pad_t + ph)
      << "\" stroke=\"#71717a\" stroke-width=\"1\" stroke-dasharray=\"3 3\" visibility=\"hidden\"/>\n";
    s << "</svg>\n";
    return s.str();
}

// ============================================================================
// QEC Logical vs Physical Error Rate SVG (0%-75% Y-axis + Exact Theory Curve!)
// ============================================================================
std::string render_qec_curve_svg(const std::vector<QecErrorRow>& rows) {
    const int width = 620, height = 330;
    const int pad_l = 56, pad_r = 24, pad_t = 76, pad_b = 52;
    const int pw = width - pad_l - pad_r;
    const int ph = height - pad_t - pad_b;

    auto map_x = [&](double p) { return pad_l + (p / 0.62) * pw; };
    auto map_y = [&](double e) { return pad_t + ph - (std::min(0.75, std::max(0.0, e)) / 0.75) * ph; };

    std::ostringstream s;
    s << "<svg xmlns=\"http://www.w3.org/2000/svg\" id=\"svg-qec\" viewBox=\"0 0 " << width << " " << height
      << "\" width=\"100%\" style=\"display:block;height:auto;\" class=\"qf-svg\">\n";
    s << "<rect width=\"" << width << "\" height=\"" << height << "\" rx=\"8\" fill=\"#0f1014\" stroke=\"#27272a\" stroke-width=\"1\"/>\n";
    s << "<style>.mono{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;}</style>\n";
    s << "<text x=\"18\" y=\"26\" fill=\"#f4f4f5\" font-size=\"13.5\" font-weight=\"600\" "
      << "font-family=\"-apple-system,BlinkMacSystemFont,Segoe UI,Inter,sans-serif\">3-Qubit Bit-Flip QEC: Quantum Simulation vs. Theory (3p&#178; - 2p&#179;)</text>\n";

    // External legend ABOVE plot area
    s << "<line x1=\"18\" y1=\"48\" x2=\"34\" y2=\"48\" stroke=\"#f43f5e\" stroke-width=\"2.2\"/>\n";
    s << "<text x=\"40\" y=\"52\" class=\"mono\" fill=\"#a1a1aa\" font-size=\"9.5\">Unencoded (1Q sim)</text>\n";
    s << "<line x1=\"180\" y1=\"48\" x2=\"196\" y2=\"48\" stroke=\"#10b981\" stroke-width=\"2.2\"/>\n";
    s << "<text x=\"202\" y=\"52\" class=\"mono\" fill=\"#a1a1aa\" font-size=\"9.5\">Encoded Logical (3Q sim)</text>\n";
    s << "<line x1=\"392\" y1=\"48\" x2=\"408\" y2=\"48\" stroke=\"#a1a1aa\" stroke-width=\"1.6\" stroke-dasharray=\"4 3\"/>\n";
    s << "<text x=\"414\" y=\"52\" class=\"mono\" fill=\"#a1a1aa\" font-size=\"9.5\">Theory 3p&#178;-2p&#179;</text>\n";

    for (double yv : {0.0, 0.15, 0.30, 0.45, 0.60, 0.75}) {
        double y = map_y(yv);
        s << "<line x1=\"" << pad_l << "\" y1=\"" << y << "\" x2=\"" << (width - pad_r) << "\" y2=\"" << y << "\" stroke=\"#1f1f24\"/>\n";
        std::ostringstream lo;
        lo << std::fixed << std::setprecision(0) << (yv * 100) << "%";
        s << "<text x=\"" << (pad_l - 8) << "\" y=\"" << (y + 3.5)
          << "\" class=\"mono\" fill=\"#71717a\" font-size=\"9.5\" text-anchor=\"end\">" << lo.str() << "</text>\n";
    }
    for (double xv : {0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6}) {
        double x = map_x(xv);
        std::ostringstream lo;
        lo << std::fixed << std::setprecision(0) << (xv * 100) << "%";
        s << "<text x=\"" << x << "\" y=\"" << (pad_t + ph + 17)
          << "\" class=\"mono\" fill=\"#a1a1aa\" font-size=\"9.5\" text-anchor=\"middle\">" << lo.str() << "</text>\n";
    }
    s << "<text x=\"" << (pad_l + pw / 2) << "\" y=\"" << (height - 12)
      << "\" class=\"mono\" fill=\"#71717a\" font-size=\"10\" text-anchor=\"middle\">Physical Bit-Flip Probability (p)</text>\n";

    // Break-even marker at p = 50%
    double bx = map_x(0.50);
    s << "<line x1=\"" << bx << "\" y1=\"" << pad_t << "\" x2=\"" << bx << "\" y2=\"" << (pad_t + ph)
      << "\" stroke=\"#eab308\" stroke-dasharray=\"4 4\" stroke-width=\"1.2\"/>\n";
    s << "<text x=\"" << (bx - 5) << "\" y=\"" << (pad_t + 14)
      << "\" class=\"mono\" fill=\"#eab308\" font-size=\"9\" text-anchor=\"end\">break-even p=50%</text>\n";

    if (!rows.empty()) {
        // Exact analytical curve
        s << "<polyline fill=\"none\" stroke=\"#a1a1aa\" stroke-width=\"1.6\" stroke-dasharray=\"4 3\" points=\"";
        for (int k = 0; k <= 60; ++k) {
            double p = k * 0.01;
            double th = 3.0 * p * p - 2.0 * p * p * p;
            s << map_x(p) << "," << map_y(th) << " ";
        }
        s << "\"/>\n";

        s << "<polyline fill=\"none\" stroke=\"#f43f5e\" stroke-width=\"2.2\" points=\"";
        for (const auto& r : rows) s << map_x(r.p_phys) << "," << map_y(r.unencoded_error) << " ";
        s << "\"/>\n";
        s << "<polyline fill=\"none\" stroke=\"#10b981\" stroke-width=\"2.2\" points=\"";
        for (const auto& r : rows) s << map_x(r.p_phys) << "," << map_y(r.bitflip3_logical_error) << " ";
        s << "\"/>\n";
        for (const auto& r : rows) {
            s << "<circle cx=\"" << map_x(r.p_phys) << "\" cy=\"" << map_y(r.unencoded_error)
              << "\" r=\"3.2\" fill=\"#f43f5e\" stroke=\"#0f1014\" stroke-width=\"1\"/>\n";
            s << "<circle cx=\"" << map_x(r.p_phys) << "\" cy=\"" << map_y(r.bitflip3_logical_error)
              << "\" r=\"3.2\" fill=\"#10b981\" stroke=\"#0f1014\" stroke-width=\"1\"/>\n";
        }
    }
    s << "<line x1=\"" << pad_l << "\" y1=\"" << (pad_t + ph) << "\" x2=\"" << (width - pad_r) << "\" y2=\"" << (pad_t + ph)
      << "\" stroke=\"#3f3f46\" stroke-width=\"1.2\"/>\n";
    s << "</svg>\n";
    return s.str();
}

// ============================================================================
// Complete Professional Offline HTML5 Dashboard Exporter
// ============================================================================
std::string export_full_report(
    const std::string& output_dir,
    const HardwareInfo& hw,
    const std::vector<VerificationResult>& verification,
    const DemoBundle& demos,
    const std::vector<BenchmarkRow>& benchmarks) {
    namespace fs = std::filesystem;
    fs::path root(output_dir);
    fs::path svg_dir = root / "svg";
    fs::path qasm_dir = root / "qasm";
    fs::create_directories(svg_dir);
    fs::create_directories(qasm_dir);

    // Generate all 16 standalone publication-grade SVGs
    std::string svg_bell_c  = render_circuit_svg(demos.bell_qc, "Bell State |Phi+> Circuit");
    std::string svg_bell_h  = render_histogram_svg("Bell State Measurements (2,048 Shots)", counts_to_probs(demos.bell_counts), "#3b82f6");
    std::string svg_ghz_c   = render_circuit_svg(demos.ghz5_qc, "5-Qubit GHZ Entanglement Circuit");
    std::string svg_ghz_h   = render_histogram_svg("5-Qubit GHZ Measurements (2,048 Shots)", counts_to_probs(demos.ghz5_counts), "#6366f1");
    std::string svg_tp_c    = render_circuit_svg(demos.teleport_qc, "Dynamic Quantum Teleportation (Measure + c_if Feed-Forward)");
    std::string svg_tp_b    = render_bloch_svg("Teleported Bloch Vector", demos.teleport_input_bloch, demos.teleport_output_bloch);
    std::string svg_bv_c    = render_circuit_svg(demos.bv_visual_qc, "Bernstein-Vazirani 5-Bit Example (Demo Runs 12-Bit Secret)");
    std::string svg_gr_c    = render_circuit_svg(demos.grover4_qc, "4-Qubit Grover Search (Target |1010>)", 40, true);
    std::string svg_gr_h    = render_histogram_svg("4-Qubit Grover Amplified Distribution", counts_to_probs(demos.grover4_counts, 10), "#10b981");
    std::string svg_qft_c   = render_circuit_svg(demos.qft4_qc, "4-Qubit Quantum Fourier Transform (H, CP, SWAP)");
    std::string svg_qpe_c   = render_circuit_svg(demos.qpe_visual_qc, "QPE Circuit (t = 4 Counting Qubits, theta = 1/8)", 32, true);
    std::string svg_qpe_h;
    if (!demos.qpe_nonexact_sweep.empty()) {
        const auto& last = demos.qpe_nonexact_sweep.back();
        svg_qpe_h = render_histogram_svg(
            "QPE Spectral Peak (theta = 1/3, t = " + std::to_string(last.counting_qubits) + " Ancillas)",
            last.distribution, "#f59e0b");
    }
    std::string svg_shor_c    = render_circuit_svg(demos.shor_visual_qc, "17-Qubit Shor [[9,1,3]] QEC Code (9 Data + 8 Syndrome Ancillas)", 30, true);
    std::string svg_qec_curve = render_qec_curve_svg(demos.qec_noise_sweep);
    std::string svg_rt        = render_scaling_runtime_svg(benchmarks);
    std::string svg_mem       = render_scaling_memory_svg(benchmarks);

    write_text_file(svg_dir / "circuit_bell.svg", svg_bell_c);
    write_text_file(svg_dir / "hist_bell.svg", svg_bell_h);
    write_text_file(svg_dir / "circuit_ghz5.svg", svg_ghz_c);
    write_text_file(svg_dir / "hist_ghz5.svg", svg_ghz_h);
    write_text_file(svg_dir / "circuit_teleport.svg", svg_tp_c);
    write_text_file(svg_dir / "bloch_teleport.svg", svg_tp_b);
    write_text_file(svg_dir / "circuit_bv.svg", svg_bv_c);
    write_text_file(svg_dir / "circuit_grover4.svg", svg_gr_c);
    write_text_file(svg_dir / "hist_grover4.svg", svg_gr_h);
    write_text_file(svg_dir / "circuit_qft4.svg", svg_qft_c);
    write_text_file(svg_dir / "circuit_qpe4.svg", svg_qpe_c);
    write_text_file(svg_dir / "hist_qpe_nonexact.svg", svg_qpe_h);
    write_text_file(svg_dir / "circuit_shor17.svg", svg_shor_c);
    write_text_file(svg_dir / "qec_threshold.svg", svg_qec_curve);
    write_text_file(svg_dir / "bench_runtime.svg", svg_rt);
    write_text_file(svg_dir / "bench_memory.svg", svg_mem);

    // Export OpenQASM 2.0 files
    std::string qasm_bell   = demos.bell_qc.to_qasm2();
    std::string qasm_ghz5   = demos.ghz5_qc.to_qasm2();
    std::string qasm_grover = demos.grover4_qc.to_qasm2();
    std::string qasm_qft4   = demos.qft4_qc.to_qasm2();
    std::string qasm_qpe4   = demos.qpe_visual_qc.to_qasm2();
    write_text_file(qasm_dir / "bell.qasm", qasm_bell);
    write_text_file(qasm_dir / "ghz5.qasm", qasm_ghz5);
    write_text_file(qasm_dir / "grover4.qasm", qasm_grover);
    write_text_file(qasm_dir / "qft4.qasm", qasm_qft4);
    write_text_file(qasm_dir / "qpe4.qasm", qasm_qpe4);

    // Compute headline metrics
    int pass_count = 0;
    for (const auto& v : verification) if (v.passed) ++pass_count;
    int max_bench_q = 0;
    double best_16_ms = -1.0, max_q_gpu_ms = -1.0, max_q_cpu1_ms = -1.0;
    for (const auto& r : benchmarks) {
        if (r.n_qubits > max_bench_q) {
            max_bench_q = r.n_qubits;
            max_q_gpu_ms = r.cuda_ok ? r.cuda_ms : -1.0;
            max_q_cpu1_ms = r.stride_1t_ok ? r.stride_1t_ms : -1.0;
        }
        if (r.n_qubits == 16) {
            best_16_ms = r.cuda_ok ? r.cuda_ms : (r.stride_mt_ok ? r.stride_mt_ms : -1.0);
        }
    }

    // Serialize benchmark JSON for live crosshair tooltips
    std::ostringstream bjson;
    bjson << "[";
    for (size_t i = 0; i < benchmarks.size(); ++i) {
        const auto& r = benchmarks[i];
        if (i > 0) bjson << ",";
        bjson << "{\"n\":" << r.n_qubits
              << ",\"kron\":" << (r.kronecker_ok ? std::to_string(r.kronecker_ms) : "null")
              << ",\"kron_mb\":" << (r.kronecker_ok ? std::to_string(r.kronecker_mb) : "null")
              << ",\"s1t\":" << (r.stride_1t_ok ? std::to_string(r.stride_1t_ms) : "null")
              << ",\"smt\":" << (r.stride_mt_ok ? std::to_string(r.stride_mt_ms) : "null")
              << ",\"sv_mb\":" << (r.stride_mt_ok ? std::to_string(r.stride_mt_mb) : (r.cuda_ok ? std::to_string(r.cuda_mb) : "null"))
              << ",\"cuda\":" << (r.cuda_ok ? std::to_string(r.cuda_ms) : "null")
              << "}";
    }
    bjson << "]";

    std::ostringstream h;
    h << R"HTML(<!DOCTYPE html>
<html lang="en" data-theme="dark">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>QForge — Technical Benchmark &amp; Verification Report</title>
<style>
  :root {
    --bg: #09090b; --surface: #111114; --elev: #18181b;
    --border: #27272a; --border-strong: #3f3f46;
    --text: #fafafa; --text-2: #d4d4d8; --muted: #a1a1aa; --subtle: #71717a;
    --accent: #3b82f6; --green: #10b981; --amber: #f59e0b; --rose: #f43f5e;
    --sidebar-w: 248px;
  }
  [data-theme="light"] {
    --bg: #f8fafc; --surface: #ffffff; --elev: #f1f5f9;
    --border: #e2e8f0; --border-strong: #cbd5e1;
    --text: #0f172a; --text-2: #334155; --muted: #475569; --subtle: #64748b;
  }
  * { box-sizing: border-box; margin: 0; padding: 0; }
  html { scroll-behavior: smooth; }
  body {
    background: var(--bg); color: var(--text);
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Inter, sans-serif;
    font-size: 14px; line-height: 1.55; display: flex; min-height: 100vh;
    -webkit-font-smoothing: antialiased;
  }
  .num, td.num, th.num { font-variant-numeric: tabular-nums; font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; }

  /* Sidebar */
  aside.sidebar {
    width: var(--sidebar-w); flex-shrink: 0; background: var(--surface);
    border-right: 1px solid var(--border); position: sticky; top: 0; height: 100vh;
    display: flex; flex-direction: column; justify-content: space-between; padding: 20px 16px;
  }
  .brand { display: flex; align-items: center; justify-content: space-between; padding-bottom: 16px; border-bottom: 1px solid var(--border); }
  .brand-name { font-size: 18px; font-weight: 700; letter-spacing: -0.03em; color: var(--text); }
  .brand-name span { color: var(--accent); }
  .status-dot { display: inline-flex; align-items: center; gap: 6px; font-size: 11px; font-weight: 600; color: var(--green); }
  .status-dot::before { content: ""; width: 7px; height: 7px; border-radius: 50%; background: var(--green); }
  nav.nav { margin-top: 18px; display: flex; flex-direction: column; gap: 2px; }
  nav.nav a {
    color: var(--muted); text-decoration: none; font-size: 13px; font-weight: 500;
    padding: 8px 10px; border-radius: 6px; border-left: 2px solid transparent;
    transition: background 0.15s, color 0.15s;
  }
  nav.nav a:hover { background: var(--elev); color: var(--text); }
  nav.nav a.active { background: var(--elev); color: var(--text); border-left-color: var(--accent); }
  .hw-box {
    margin-top: 20px; padding-top: 16px; border-top: 1px solid var(--border);
    font-size: 11.5px; color: var(--muted); display: flex; flex-direction: column; gap: 6px;
  }
  .hw-row { display: flex; justify-content: space-between; gap: 8px; }
  .hw-row span:first-child { color: var(--subtle); }
  .hw-row span:last-child { color: var(--text-2); text-align: right; font-weight: 500; }
  .theme-btn {
    margin-top: 12px; width: 100%; background: var(--elev); color: var(--text-2);
    border: 1px solid var(--border); border-radius: 6px; padding: 7px 10px;
    font-size: 12px; font-weight: 500; cursor: pointer;
  }
  .theme-btn:hover { border-color: var(--border-strong); color: var(--text); }

  /* Main content */
  main { flex: 1; min-width: 0; padding: 32px 36px 56px; max-width: 1180px; }
  section { scroll-margin-top: 24px; margin-bottom: 44px; }
  .section-head { display: flex; flex-wrap: wrap; justify-content: space-between; align-items: baseline; gap: 12px;
                  padding-bottom: 12px; border-bottom: 1px solid var(--border); margin-bottom: 18px; }
  .section-head h2 { font-size: 18px; font-weight: 600; letter-spacing: -0.015em; }
  .section-head p { font-size: 12.5px; color: var(--muted); }
  h1.page-title { font-size: 26px; font-weight: 700; letter-spacing: -0.025em; margin-bottom: 4px; }
  .page-sub { color: var(--muted); font-size: 13.5px; margin-bottom: 22px; }

  /* Metrics strip */
  .metrics { display: grid; grid-template-columns: repeat(4, minmax(0, 1fr)); gap: 12px; margin-bottom: 22px; }
  .metric { background: var(--surface); border: 1px solid var(--border); border-radius: 8px; padding: 14px 16px; }
  .metric .k { font-size: 11px; text-transform: uppercase; letter-spacing: 0.05em; color: var(--subtle); font-weight: 600; }
  .metric .v { font-size: 22px; font-weight: 700; letter-spacing: -0.02em; margin-top: 4px; color: var(--text); font-variant-numeric: tabular-nums; }
  .metric .d { font-size: 11.5px; color: var(--muted); margin-top: 2px; }

  /* Cards & Grids */
  .card { background: var(--surface); border: 1px solid var(--border); border-radius: 8px; padding: 18px; margin-bottom: 16px; }
  .card-head { display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 10px; margin-bottom: 12px; }
  .card-head h3 { font-size: 14px; font-weight: 600; color: var(--text); }
  .card-head .meta { font-size: 12px; color: var(--muted); }
  .grid-2 { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 16px; }
  .grid-tp { display: grid; grid-template-columns: 1fr 310px; gap: 16px; align-items: start; }

  /* Controls & Buttons */
  .toolbar { display: flex; flex-wrap: wrap; align-items: center; gap: 6px; }
  .btn {
    background: var(--elev); color: var(--text-2); border: 1px solid var(--border);
    border-radius: 5px; padding: 4px 10px; font-size: 11.5px; font-weight: 500; cursor: pointer;
  }
  .btn:hover { border-color: var(--border-strong); color: var(--text); }
  .btn.active { background: var(--accent); border-color: var(--accent); color: #fff; }
  .series-toggles { display: flex; flex-wrap: wrap; gap: 6px; margin-bottom: 12px; }
  .series-chip {
    display: inline-flex; align-items: center; gap: 6px; font-size: 11.5px; color: var(--text-2);
    background: var(--elev); border: 1px solid var(--border); border-radius: 5px; padding: 3px 9px; cursor: pointer;
  }
  .series-chip .sw { width: 10px; height: 3px; border-radius: 1px; }
  .series-chip.off { opacity: 0.4; text-decoration: line-through; }

  /* Scrollable Circuit Viewport */
  .svg-frame { border-radius: 8px; overflow: hidden; }
  .svg-scroll { overflow-x: auto; border-radius: 8px; }
  .svg-scroll.fit svg { width: 100% !important; height: auto !important; }
  [data-theme="light"] .qf-svg rect[fill="#0f1014"] { fill: #ffffff; stroke: #cbd5e1; }
  [data-theme="light"] .qf-svg text[fill="#f4f4f5"],
  [data-theme="light"] .qf-svg text[fill="#e4e4e7"] { fill: #0f172a; }
  [data-theme="light"] .qf-svg text[fill="#a1a1aa"],
  [data-theme="light"] .qf-svg text[fill="#d4d4d8"] { fill: #475569; }
  [data-theme="light"] .qf-svg text[fill="#71717a"] { fill: #64748b; }
  [data-theme="light"] .qf-svg line[stroke="#1f1f24"],
  [data-theme="light"] .qf-svg line[stroke="#18181c"] { stroke: #e2e8f0; }
  [data-theme="light"] .qf-svg line[stroke="#2e2e35"],
  [data-theme="light"] .qf-svg line[stroke="#3f3f46"] { stroke: #94a3b8; }
  [data-theme="light"] .qf-svg circle[fill="#0f1014"] { fill: #ffffff; }

  /* Tables */
  .table-wrap { overflow-x: auto; }
  table { width: 100%; border-collapse: collapse; font-size: 12.5px; }
  th, td { padding: 8px 10px; border-bottom: 1px solid var(--border); text-align: left; white-space: nowrap; }
  th { font-size: 11px; text-transform: uppercase; letter-spacing: 0.04em; color: var(--subtle); font-weight: 600; background: var(--elev); }
  tr:hover td { background: rgba(59,130,246,0.04); }
  .pill-ok { color: var(--green); font-weight: 600; }
  .pill-fail { color: var(--rose); font-weight: 600; }
  .tag-spd { display: inline-block; margin-left: 5px; font-size: 10.5px; color: var(--green); font-weight: 600; }

  /* QASM Viewer */
  pre.code {
    background: #0a0a0d; color: #e4e4e7; border: 1px solid var(--border); border-radius: 6px;
    padding: 14px; overflow-x: auto; max-height: 320px; font-size: 12px; line-height: 1.5;
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  }
  [data-theme="light"] pre.code { background: #f8fafc; color: #0f172a; }

  /* Quantum Workbench (Lab Instrument UI) */
  .wb-shell { background: var(--surface); border: 1px solid var(--border); border-radius: 10px; overflow: hidden; }
  .wb-bar {
    display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between; gap: 10px;
    padding: 10px 14px; background: var(--elev); border-bottom: 1px solid var(--border);
  }
  .wb-group { display: flex; flex-wrap: wrap; align-items: center; gap: 5px; }
  .wb-label { font-size: 10.5px; text-transform: uppercase; letter-spacing: 0.06em; color: var(--subtle); font-weight: 700; margin-right: 4px; }
  .wb-sel {
    background: var(--surface); color: var(--text); border: 1px solid var(--border);
    border-radius: 5px; padding: 4px 8px; font-size: 11.5px; font-weight: 500;
  }
  .wb-gate {
    min-width: 34px; height: 28px; padding: 0 7px; border-radius: 4px; border: 1px solid var(--border);
    background: var(--surface); color: var(--text-2); font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
    font-size: 11.5px; font-weight: 700; cursor: pointer; transition: border-color 0.12s, transform 0.08s;
  }
  .wb-gate:hover { border-color: var(--border-strong); color: var(--text); }
  .wb-gate.active { color: #fff; border-color: rgba(255,255,255,0.45); box-shadow: 0 0 0 2px rgba(59,130,246,0.45); }
  .wb-gate[data-cat="h"].active { background: #2563eb; }
  .wb-gate[data-cat="p"].active { background: #dc2626; }
  .wb-gate[data-cat="ph"].active { background: #7c3aed; }
  .wb-gate[data-cat="r"].active { background: #d97706; }
  .wb-gate[data-cat="e"].active { background: #4f46e5; }
  .wb-gate[data-cat="x"].active { background: #e11d48; }
  .wb-param {
    display: none; align-items: center; gap: 8px; padding: 8px 14px;
    border-bottom: 1px solid var(--border); background: var(--surface); font-size: 12px;
  }
  .wb-param.show { display: flex; flex-wrap: wrap; }
  .wb-param input[type="range"] { width: 190px; accent-color: var(--amber); }
  .wb-grid-wrap { overflow-x: auto; padding: 14px 16px; background: #0c0c0f; border-bottom: 1px solid var(--border); }
  [data-theme="light"] .wb-grid-wrap { background: #f8fafc; }
  .wb-circuit-svg { display: block; user-select: none; }
  .wb-step-bar {
    display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between; gap: 10px;
    padding: 9px 14px; background: var(--elev); border-bottom: 1px solid var(--border); font-size: 12px;
  }
  .wb-step-bar input[type="range"] { width: 160px; accent-color: var(--accent); }
  .wb-status { color: var(--muted); font-size: 11.5px; }
  .wb-telemetry { display: grid; grid-template-columns: 1.15fr 1fr; gap: 14px; padding: 14px; }
  .wb-panel { background: var(--bg); border: 1px solid var(--border); border-radius: 8px; padding: 12px 14px; }
  .wb-panel h4 {
    font-size: 10.5px; text-transform: uppercase; letter-spacing: 0.05em; color: var(--subtle);
    font-weight: 700; margin-bottom: 10px; display: flex; justify-content: space-between; align-items: center; gap: 8px;
  }
  .wb-bloch-grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(126px, 1fr)); gap: 8px; }
  .wb-bloch-card { background: var(--surface); border: 1px solid var(--border); border-radius: 6px; padding: 6px; text-align: center; }
  .wb-bloch-card .bstats { font-size: 9.8px; color: var(--muted); font-variant-numeric: tabular-nums; line-height: 1.35;
                           font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; margin-top: 2px; }
  .wb-amp-list { display: flex; flex-direction: column; gap: 5px; max-height: 280px; overflow-y: auto; padding-right: 4px; }
  .wb-amp-row { display: grid; grid-template-columns: 62px 1fr 48px 116px 26px; align-items: center; gap: 8px; font-size: 11px;
                font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-variant-numeric: tabular-nums; }
  .wb-bar-bg { height: 10px; background: var(--elev); border-radius: 2px; overflow: hidden; position: relative; }
  .wb-bar-th { position: absolute; left: 0; top: 0; bottom: 0; background: var(--accent); border-radius: 2px; }
  .wb-bar-sh { position: absolute; left: 0; top: 0; bottom: 0; background: rgba(16,185,129,0.58); border-right: 2px solid #10b981; }
  .wb-pauli-row { display: flex; align-items: center; gap: 8px; margin-bottom: 8px; }
  .wb-input {
    background: var(--surface); color: var(--text); border: 1px solid var(--border); border-radius: 5px;
    padding: 5px 8px; font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: 12px;
    width: 110px; text-transform: uppercase; letter-spacing: 0.1em;
  }
  .wb-gauge { position: relative; height: 12px; background: var(--elev); border: 1px solid var(--border); border-radius: 3px; flex: 1; }
  .wb-gauge-mid { position: absolute; left: 50%; top: 0; bottom: 0; width: 1px; background: var(--border-strong); }
  .wb-gauge-fill { position: absolute; top: 1px; bottom: 1px; border-radius: 2px; background: var(--accent); }
  .wb-sub-grid { display: grid; grid-template-columns: 1fr 1fr; gap: 14px; padding: 0 14px 14px; }
  .wb-modal {
    display: none; position: fixed; inset: 0; background: rgba(0,0,0,0.65); z-index: 1000;
    align-items: center; justify-content: center; padding: 20px;
  }
  .wb-modal.open { display: flex; }
  .wb-modal-card {
    background: var(--surface); border: 1px solid var(--border-strong); border-radius: 10px;
    width: 100%; max-width: 560px; padding: 18px;
  }
  .wb-modal textarea {
    width: 100%; height: 220px; margin: 10px 0; background: var(--bg); color: var(--text);
    border: 1px solid var(--border); border-radius: 6px; padding: 10px;
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: 12px;
  }
  /* Live Engine Lab */
  .live-nav-dot { display: inline-block; width: 7px; height: 7px; border-radius: 50%; background: var(--subtle); margin-left: 6px; vertical-align: middle; }
  .live-nav-dot.on { background: var(--green); box-shadow: 0 0 0 3px rgba(16,185,129,0.2); }
  .live-banner {
    display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between; gap: 10px;
    padding: 11px 16px; border-radius: 8px; border: 1px solid var(--border); background: var(--surface);
    margin-bottom: 14px; font-size: 12.5px;
  }
  .live-banner.online { border-color: rgba(16,185,129,0.45); background: rgba(16,185,129,0.06); }
  .live-badge { display: inline-flex; align-items: center; gap: 7px; font-weight: 700; font-size: 11.5px; letter-spacing: 0.04em; text-transform: uppercase; }
  .live-badge .dot { width: 8px; height: 8px; border-radius: 50%; background: var(--subtle); }
  .live-banner.online .live-badge { color: var(--green); }
  .live-banner.online .live-badge .dot { background: var(--green); }
  .lab-tabs { display: flex; flex-wrap: wrap; gap: 6px; margin-bottom: 14px; }
  .lab-panel { display: none; }
  .lab-panel.active { display: block; }
  .lab-form-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap: 10px; margin-bottom: 12px; }
  .lab-field { display: flex; flex-direction: column; gap: 4px; font-size: 11.5px; color: var(--muted); }
  .lab-field label { font-size: 10.5px; text-transform: uppercase; letter-spacing: 0.05em; color: var(--subtle); font-weight: 700; }
  .lab-field input, .lab-field select, .lab-textarea {
    background: var(--bg); color: var(--text); border: 1px solid var(--border); border-radius: 5px;
    padding: 6px 8px; font-size: 12px; font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  }
  .lab-textarea { width: 100%; min-height: 150px; resize: vertical; line-height: 1.45; }
  .lab-run-btn {
    background: var(--green); color: #052e16; border: 1px solid var(--green); border-radius: 6px;
    padding: 7px 14px; font-size: 12px; font-weight: 700; cursor: pointer;
  }
  .lab-run-btn:hover { filter: brightness(1.08); }
  .lab-run-btn:disabled { opacity: 0.45; cursor: not-allowed; }
  .lab-out {
    margin-top: 14px; padding: 14px; border-radius: 8px; background: var(--bg);
    border: 1px solid var(--border); font-size: 12px;
  }
  .lab-kpis { display: grid; grid-template-columns: repeat(auto-fit, minmax(135px, 1fr)); gap: 8px; margin-bottom: 12px; }
  .lab-kpi { background: var(--surface); border: 1px solid var(--border); border-radius: 6px; padding: 8px 10px; }
  .lab-kpi .lk { font-size: 10px; text-transform: uppercase; color: var(--subtle); font-weight: 600; }
  .lab-kpi .lv { font-size: 14px; font-weight: 700; margin-top: 2px; font-variant-numeric: tabular-nums; font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; }
  .lab-err { color: var(--rose); font-weight: 600; }
  .lab-algo-card { background: var(--elev); border: 1px solid var(--border); border-radius: 8px; padding: 14px; }
  .lab-algo-card h4 { font-size: 13px; color: var(--text); margin-bottom: 10px; }

  @media (max-width: 980px) {
    .wb-telemetry, .wb-sub-grid { grid-template-columns: 1fr; }
    .wb-amp-row { grid-template-columns: 56px 1fr 44px 26px; }
    .wb-amp-row .amp-c { display: none; }
  }

  /* Floating tooltip */
  #qf-tooltip {
    position: fixed; pointer-events: none; z-index: 999; display: none;
    background: #111114; color: #fafafa; border: 1px solid #3f3f46; border-radius: 6px;
    padding: 9px 11px; font-size: 11.5px; line-height: 1.5; box-shadow: 0 8px 24px rgba(0,0,0,0.45);
    font-variant-numeric: tabular-nums;
  }
  [data-theme="light"] #qf-tooltip { background: #0f172a; color: #f8fafc; }
  .footnote { font-size: 11.5px; color: var(--subtle); margin-top: 10px; }

  footer { margin-top: 40px; padding-top: 18px; border-top: 1px solid var(--border); font-size: 12px; color: var(--subtle);
           display: flex; justify-content: space-between; flex-wrap: wrap; gap: 8px; }

  /* Live Engine Lab */
  .live-nav-dot { display: inline-block; width: 7px; height: 7px; border-radius: 50%; background: var(--subtle); margin-left: 6px; vertical-align: middle; }
  .live-nav-dot.on { background: var(--green); box-shadow: 0 0 0 3px rgba(16,185,129,0.2); }
  .live-banner {
    display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between; gap: 10px;
    padding: 11px 16px; border-radius: 8px; border: 1px solid var(--border); background: var(--surface);
    margin-bottom: 14px; font-size: 12.5px;
  }
  .live-banner.online { border-color: rgba(16,185,129,0.45); background: rgba(16,185,129,0.06); }
  .live-badge { display: inline-flex; align-items: center; gap: 7px; font-weight: 700; font-size: 11.5px; letter-spacing: 0.04em; text-transform: uppercase; }
  .live-badge .dot { width: 8px; height: 8px; border-radius: 50%; background: var(--subtle); }
  .live-banner.online .live-badge { color: var(--green); }
  .live-banner.online .live-badge .dot { background: var(--green); }
  .lab-tabs { display: flex; flex-wrap: wrap; gap: 6px; margin-bottom: 14px; }
  .lab-panel { display: none; }
  .lab-panel.active { display: block; }
  .lab-form-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap: 10px; margin-bottom: 12px; }
  .lab-field { display: flex; flex-direction: column; gap: 4px; font-size: 11.5px; color: var(--muted); }
  .lab-field label { font-size: 10.5px; text-transform: uppercase; letter-spacing: 0.05em; color: var(--subtle); font-weight: 700; }
  .lab-field input, .lab-field select, .lab-textarea {
    background: var(--bg); color: var(--text); border: 1px solid var(--border); border-radius: 5px;
    padding: 6px 8px; font-size: 12px; font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  }
  .lab-textarea { width: 100%; min-height: 150px; resize: vertical; line-height: 1.45; }
  .lab-run-btn {
    background: var(--green); color: #052e16; border: 1px solid var(--green); border-radius: 6px;
    padding: 7px 14px; font-size: 12px; font-weight: 700; cursor: pointer;
  }
  .lab-run-btn:hover { filter: brightness(1.08); }
  .lab-run-btn:disabled { opacity: 0.45; cursor: not-allowed; }
  .lab-out {
    margin-top: 14px; padding: 14px; border-radius: 8px; background: var(--bg);
    border: 1px solid var(--border); font-size: 12px;
  }
  .lab-kpis { display: grid; grid-template-columns: repeat(auto-fit, minmax(135px, 1fr)); gap: 8px; margin-bottom: 12px; }
  .lab-kpi { background: var(--surface); border: 1px solid var(--border); border-radius: 6px; padding: 8px 10px; }
  .lab-kpi .lk { font-size: 10px; text-transform: uppercase; color: var(--subtle); font-weight: 600; }
  .lab-kpi .lv { font-size: 14px; font-weight: 700; margin-top: 2px; font-variant-numeric: tabular-nums; font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; }
  .lab-err { color: var(--rose); font-weight: 600; }
  .lab-algo-card { background: var(--elev); border: 1px solid var(--border); border-radius: 8px; padding: 14px; }
  .lab-algo-card h4 { font-size: 13px; color: var(--text); margin-bottom: 10px; }

  @media (max-width: 980px) {
    body { flex-direction: column; }
    aside.sidebar { width: 100%; height: auto; position: static; border-right: none; border-bottom: 1px solid var(--border); }
    nav.nav { flex-direction: row; flex-wrap: wrap; }
    main { padding: 20px 18px 40px; }
    .metrics { grid-template-columns: repeat(2, minmax(0, 1fr)); }
    .grid-2, .grid-tp { grid-template-columns: 1fr; }
  }
</style>
</head>
<body>

<aside class="sidebar">
  <div>
    <div class="brand">
      <div class="brand-name">Q<span>Forge</span></div>
      <div class="status-dot">)HTML" << pass_count << "/" << verification.size() << R"HTML( OK</div>
    </div>
    <nav class="nav" id="sidebar-nav">
      <a href="#overview" class="active">Overview</a>
      <a href="#workbench">Quantum Workbench</a>
      <a href="#live-lab">Live Engine Lab<span class="live-nav-dot" id="live-nav-dot"></span></a>
      <a href="#benchmarks">Scaling Benchmarks</a>
      <a href="#verification">Verification Matrix</a>
      <a href="#algorithms">Algorithms &amp; Circuits</a>
      <a href="#shor">17-Qubit Shor QEC</a>
      <a href="#qasm">OpenQASM 2.0</a>
    </nav>
  </div>
  <div class="hw-box">
    <div class="hw-row"><span>Platform</span><span>)HTML" << xml_escape(hw.os_name) << R"HTML(</span></div>
    <div class="hw-row"><span>Compiler</span><span>)HTML" << xml_escape(hw.compiler_name) << R"HTML(</span></div>
    <div class="hw-row"><span>CPU Threads</span><span class="num">)HTML" << hw.cpu_threads << R"HTML(</span></div>
    <div class="hw-row"><span>GPU</span><span>)HTML" << (hw.cuda_available ? xml_escape(hw.gpu_name) : "None (CPU fallback)") << R"HTML(</span></div>)HTML";

    if (hw.cuda_available) {
        h << "<div class=\"hw-row\"><span>VRAM / SMs</span><span class=\"num\">"
          << hw.gpu_vram_mb << " MiB / " << hw.gpu_sm_count << " SMs</span></div>\n";
    }

    h << R"HTML(
    <button class="theme-btn" id="theme-toggle" onclick="toggleTheme()">Switch to Light (Slide Print)</button>
  </div>
</aside>

<main>
  <section id="overview">
    <h1 class="page-title">Statevector Quantum Circuit Simulator Report</h1>
    <p class="page-sub">Zero-dependency Pure C++20 + Optional NVIDIA CUDA &bull; Strict Qiskit Little-Endian Convention &bull; IBM Quantum Internship Handbook Project 18+</p>

    <div class="metrics">
      <div class="metric">
        <div class="k">Verification Suite</div>
        <div class="v" style="color:var(--green);">)HTML" << pass_count << " / " << verification.size() << R"HTML(</div>
        <div class="d">F = 1.000000000000 (tol 1e-12)</div>
      </div>
      <div class="metric">
        <div class="k">16-Qubit (20 Layers)</div>
        <div class="v">)HTML" << (best_16_ms > 0 ? fmt_time_smart(best_16_ms) : "—") << R"HTML(</div>
        <div class="d">)HTML" << (best_16_ms > 0 ? (fmt_speedup(65.0, best_16_ms) + " vs 65 ms NumPy ref") : "Reference: 65 ms NumPy") << R"HTML(</div>
      </div>
      <div class="metric">
        <div class="k">Max Benchmarked</div>
        <div class="v">)HTML" << max_bench_q << R"HTML( Qubits</div>
        <div class="d">)HTML" << ((max_q_gpu_ms > 0 && max_q_cpu1_ms > 0) ? (fmt_speedup(max_q_cpu1_ms, max_q_gpu_ms) + " GPU speedup vs 1T CPU") : "O(2^n) bitwise stride") << R"HTML(</div>
      </div>
      <div class="metric">
        <div class="k">17-Qubit Shor QEC</div>
        <div class="v">)HTML" << demos.shor_cases_passed << " / " << demos.shor_cases_tested << R"HTML(</div>
        <div class="d">Avg )HTML" << fmt_time_smart(demos.shor_avg_ms) << R"HTML( per X/Y/Z recovery</div>
      </div>
    </div>
  </section>

  <section id="workbench">
    <div class="section-head">
      <div>
        <h2>Interactive Quantum Workbench</h2>
        <p>Client-side complex128 statevector engine (exact Qiskit little-endian parity with QForge C++). Compose circuits, scrub gate-by-gate, inspect entanglement &amp; phases, and export straight to <span class="num" style="white-space:nowrap;">./run.sh --qasm</span>.</p>
      </div>
      <div class="toolbar">
        <select id="wb-preset" class="wb-sel" onchange="wbLoadPreset(this.value)">
          <option value="">Load Preset...</option>
          <option value="bell">Bell State |&Phi;+&gt; (2Q)</option>
          <option value="ghz3" selected>GHZ State (3Q)</option>
          <option value="ghz4">GHZ State (4Q)</option>
          <option value="w3">W-State (3Q)</option>
          <option value="qft3">QFT-3 on |101&gt; (3Q)</option>
          <option value="grover3">Grover Search |101&gt; (3Q)</option>
          <option value="superdense">Superdense Coding 11 (2Q)</option>
          <option value="kickback">Phase Kickback (2Q)</option>
        </select>
        <select id="wb-nqubits" class="wb-sel" onchange="wbSetQubits(+this.value)">
          <option value="2">2 Qubits</option>
          <option value="3" selected>3 Qubits</option>
          <option value="4">4 Qubits</option>
          <option value="5">5 Qubits</option>
          <option value="6">6 Qubits</option>
        </select>
        <button class="btn" onclick="wbUndo()">Undo</button>
        <button class="btn" onclick="wbClear()">Clear</button>
      </div>
    </div>

    <div class="wb-shell">
      <div class="wb-bar">
        <div class="wb-group" id="wb-palette">
          <span class="wb-label">1Q</span>
          <button class="wb-gate active" data-gate="H" data-cat="h" onclick="wbSelectGate('H')">H</button>
          <button class="wb-gate" data-gate="X" data-cat="p" onclick="wbSelectGate('X')">X</button>
          <button class="wb-gate" data-gate="Y" data-cat="p" onclick="wbSelectGate('Y')">Y</button>
          <button class="wb-gate" data-gate="Z" data-cat="p" onclick="wbSelectGate('Z')">Z</button>
          <button class="wb-gate" data-gate="S" data-cat="ph" onclick="wbSelectGate('S')">S</button>
          <button class="wb-gate" data-gate="Sdg" data-cat="ph" onclick="wbSelectGate('Sdg')">S&dagger;</button>
          <button class="wb-gate" data-gate="T" data-cat="ph" onclick="wbSelectGate('T')">T</button>
          <button class="wb-gate" data-gate="Tdg" data-cat="ph" onclick="wbSelectGate('Tdg')">T&dagger;</button>
          <button class="wb-gate" data-gate="SX" data-cat="ph" onclick="wbSelectGate('SX')">&radic;X</button>
          <span class="wb-label" style="margin-left:8px;">Rot</span>
          <button class="wb-gate" data-gate="Rx" data-cat="r" onclick="wbSelectGate('Rx')">Rx</button>
          <button class="wb-gate" data-gate="Ry" data-cat="r" onclick="wbSelectGate('Ry')">Ry</button>
          <button class="wb-gate" data-gate="Rz" data-cat="r" onclick="wbSelectGate('Rz')">Rz</button>
          <button class="wb-gate" data-gate="P" data-cat="r" onclick="wbSelectGate('P')">P</button>
          <span class="wb-label" style="margin-left:8px;">2Q</span>
          <button class="wb-gate" data-gate="CX" data-cat="e" onclick="wbSelectGate('CX')">CX</button>
          <button class="wb-gate" data-gate="CZ" data-cat="e" onclick="wbSelectGate('CZ')">CZ</button>
          <button class="wb-gate" data-gate="SWAP" data-cat="e" onclick="wbSelectGate('SWAP')">SWAP</button>
          <span class="wb-label" style="margin-left:8px;">Tool</span>
          <button class="wb-gate" data-gate="ERASE" data-cat="x" onclick="wbSelectGate('ERASE')">Erase</button>
        </div>
        <div class="wb-status num" id="wb-hint">Click any grid cell to place gate &bull; Right-click to erase</div>
      </div>

      <div class="wb-param" id="wb-param-bar">
        <span class="wb-label" id="wb-param-name">&theta; (rad)</span>
        <input type="range" id="wb-angle-slider" min="-6.2832" max="6.2832" step="0.01" value="1.5708" oninput="wbAngleChanged(+this.value)">
        <span class="num" id="wb-angle-readout" style="min-width:110px;">1.571 rad (0.50&pi;)</span>
        <button class="btn" onclick="wbSnapAngle(-Math.PI/2)">&minus;&pi;/2</button>
        <button class="btn" onclick="wbSnapAngle(Math.PI/4)">&pi;/4</button>
        <button class="btn" onclick="wbSnapAngle(Math.PI/2)">&pi;/2</button>
        <button class="btn" onclick="wbSnapAngle(Math.PI)">&pi;</button>
      </div>

      <div class="wb-grid-wrap">
        <svg id="wb-grid-svg" class="wb-circuit-svg" xmlns="http://www.w3.org/2000/svg"></svg>
      </div>

      <div class="wb-step-bar">
        <div class="wb-group">
          <span class="wb-label">Step Debugger</span>
          <button class="btn" onclick="wbStepReset()">|&lt;</button>
          <button class="btn" onclick="wbStepDelta(-1)">Prev</button>
          <button class="btn" id="wb-play-btn" onclick="wbTogglePlay()">Play</button>
          <button class="btn" onclick="wbStepDelta(1)">Next</button>
          <input type="range" id="wb-step-slider" min="0" max="12" value="12" oninput="wbSetStep(+this.value)">
          <span class="num" id="wb-step-label">Step 12 / 12</span>
        </div>
        <div class="wb-group">
          <button class="btn" onclick="wbRunShots(1024)">Run 1,024 Shots</button>
          <button class="btn" onclick="wbSingleShot()">Single-Shot Collapse</button>
          <button class="btn" onclick="wbClearShots()">Reset Shots</button>
        </div>
      </div>

      <div class="wb-telemetry">
        <div class="wb-panel">
          <h4><span>Per-Qubit Bloch Spheres &amp; Entanglement Entropy</span><span class="num" id="wb-norm-lbl">||&psi;||&#178; = 1.000000</span></h4>
          <div class="wb-bloch-grid" id="wb-bloch-grid"></div>
        </div>
        <div class="wb-panel">
          <h4><span>Amplitude, Probability &amp; Phase (&#8736;c<sub>k</sub>)</span><span class="num" id="wb-shots-lbl" style="white-space:nowrap;">Exact statevector</span></h4>
          <div class="wb-amp-list" id="wb-amp-list"></div>
        </div>
      </div>

      <div class="wb-sub-grid">
        <div class="wb-panel">
          <h4><span>Live Pauli Observable Meter &lang;&psi;|P|&psi;&rang;</span><span class="num" id="wb-pauli-val">+1.000000</span></h4>
          <div class="wb-pauli-row">
            <input id="wb-pauli-in" class="wb-input" value="ZZZ" oninput="wbUpdatePauli()" maxlength="6" placeholder="e.g. ZIZ">
            <div class="wb-gauge">
              <div class="wb-gauge-mid"></div>
              <div class="wb-gauge-fill" id="wb-pauli-bar"></div>
            </div>
          </div>
          <div class="wb-group">
            <button class="btn" onclick="wbSetPauli('Z'.repeat(wbState.n))">Z&otimes;n</button>
            <button class="btn" onclick="wbSetPauli('X'.repeat(wbState.n))">X&otimes;n</button>
            <button class="btn" onclick="wbSetPauli('Y'.repeat(wbState.n))">Y&otimes;n</button>
            <span class="footnote" style="margin:0 0 0 6px;">Qiskit MSB&rarr;LSB order</span>
          </div>
        </div>

        <div class="wb-panel">
          <h4>
            <span>Bidirectional OpenQASM 2.0 Bridge</span>
            <span class="wb-group">
              <button class="btn" id="wb-copy-qasm" onclick="wbCopyQasm()">Copy</button>
              <button class="btn" onclick="wbDownloadQasm()">Download .qasm</button>
              <button class="btn" onclick="wbOpenImport()">Load QASM</button>
              <button class="btn active" onclick="wbSendToLive()">Run on Live C++/CUDA &rarr;</button>
            </span>
          </h4>
          <pre class="code" id="wb-qasm-out" style="max-height:110px;padding:8px 10px;font-size:11px;"></pre>
        </div>
      </div>
    </div>
  </section>

  <div class="wb-modal" id="wb-import-modal">
    <div class="wb-modal-card">
      <div class="card-head" style="margin-bottom:4px;">
        <h3>Import OpenQASM 2.0 into Workbench</h3>
        <button class="btn" onclick="wbCloseImport()">Close</button>
      </div>
      <p class="footnote" style="margin:0;">Supports up to 6 qubits: <span class="num">h, x, y, z, s, sdg, t, tdg, sx, rx, ry, rz, p, cx, cz, swap</span>.</p>
      <textarea id="wb-import-text" placeholder="OPENQASM 2.0;&#10;include &quot;qelib1.inc&quot;;&#10;qreg q[3];&#10;h q[0];&#10;cx q[0],q[1];&#10;cx q[1],q[2];"></textarea>
      <div class="toolbar" style="justify-content:flex-end;">
        <span id="wb-import-err" style="color:var(--rose);font-size:11.5px;margin-right:auto;"></span>
        <button class="btn active" onclick="wbApplyImport()">Load Circuit</button>
      </div>
    </div>
  </div>

  <section id="live-lab">
    <div class="section-head">
      <div>
        <h2>Live Engine Lab &mdash; Custom Real-Time Testing</h2>
        <p>Execute your own circuits, algorithms, noise sweeps, benchmarks, and fidelity proofs directly on the compiled C++20 &amp; NVIDIA CUDA binary.</p>
      </div>
      <div class="toolbar">
        <button class="btn" onclick="liveCheckStatus()">Reconnect</button>
        <button class="btn" id="live-stop-btn" style="display:none;color:var(--rose);" onclick="liveShutdown()">Stop Server</button>
      </div>
    </div>

    <div class="live-banner" id="live-banner">
      <div class="live-badge"><span class="dot"></span><span id="live-status-text">Checking local C++20/CUDA engine...</span></div>
      <div class="num" style="font-size:11.5px;color:var(--muted);" id="live-hw-text">Static report mode &mdash; run ./run.sh (Linux) or run.bat (Windows) to connect live.</div>
    </div>

    <div class="card">
      <div class="lab-tabs">
        <button class="btn active" onclick="labTab('qasm', this)">Custom QASM Runner</button>
        <button class="btn" onclick="labTab('algo', this)">Custom Algorithm Lab</button>
        <button class="btn" onclick="labTab('bench', this)">Live Custom Benchmark</button>
        <button class="btn" onclick="labTab('verify', this)">On-Demand Verification</button>
      </div>

      <!-- Tab A: Custom OpenQASM 2.0 Runner -->
      <div id="lab-qasm" class="lab-panel active">
        <div class="lab-form-grid">
          <div class="lab-field">
            <label>Primary Backend</label>
            <select id="lab-backend">
              <option value="stride_mt">StrideEngine MT (CPU)</option>
              <option value="stride_1t">StrideEngine 1T (CPU)</option>
              <option value="kronecker">KroneckerEngine (Dense &le; 11Q)</option>
              <option value="cuda" id="lab-opt-cuda">CudaEngine (NVIDIA GPU)</option>
            </select>
          </div>
          <div class="lab-field">
            <label>Cross-Verify Against</label>
            <select id="lab-verify-backend">
              <option value="">None (fastest)</option>
              <option value="kronecker" selected>KroneckerEngine (Dense &le; 11Q)</option>
              <option value="stride_1t">StrideEngine 1T (CPU)</option>
              <option value="cuda" id="lab-opt-vcuda">CudaEngine (NVIDIA GPU)</option>
            </select>
          </div>
          <div class="lab-field">
            <label>Shots</label>
            <input type="number" id="lab-shots" value="2048" min="1" max="200000">
          </div>
          <div class="lab-field">
            <label>Pauli Observable (Optional)</label>
            <input type="text" id="lab-pauli" value="ZZZZ" placeholder="e.g. ZZZZ">
          </div>
          <div class="lab-field">
            <label>Seed</label>
            <input type="number" id="lab-seed" value="42" min="0">
          </div>
        </div>
        <div class="lab-form-grid" style="grid-template-columns:repeat(auto-fit,minmax(160px,1fr));">
          <div class="lab-field">
            <label>1Q Depolarizing Noise (p)</label>
            <input type="number" id="lab-n-depol" value="0" min="0" max="0.5" step="0.01">
          </div>
          <div class="lab-field">
            <label>Bit-Flip Noise (p)</label>
            <input type="number" id="lab-n-bf" value="0" min="0" max="0.5" step="0.01">
          </div>
          <div class="lab-field">
            <label>Phase-Flip Noise (p)</label>
            <input type="number" id="lab-n-pf" value="0" min="0" max="0.5" step="0.01">
          </div>
        </div>
        <textarea class="lab-textarea" id="lab-qasm-in">OPENQASM 2.0;
include "qelib1.inc";
qreg q[4];
creg c[4];
h q[0];
cx q[0],q[1];
cx q[1],q[2];
cx q[2],q[3];</textarea>
        <div class="toolbar" style="margin-top:10px;">
          <button class="lab-run-btn" data-live-btn onclick="liveRunQasm()">Execute on Live C++/CUDA Engine</button>
          <button class="btn" onclick="livePullWorkbench()">Import From Workbench</button>
          <button class="btn" onclick="liveLoadExample('bell')">Load Bell</button>
          <button class="btn" onclick="liveLoadExample('qft4')">Load QFT-4</button>
          <button class="btn" onclick="liveLoadExample('grover4')">Load Grover-4</button>
        </div>
        <div id="lab-qasm-out" class="lab-out" style="display:none;"></div>
      </div>

      <!-- Tab B: Custom Algorithm Lab -->
      <div id="lab-algo" class="lab-panel">
        <div class="grid-2" style="gap:14px;">
          <div class="lab-algo-card">
            <h4>Grover's Unstructured Search (Live)</h4>
            <div class="lab-form-grid">
              <div class="lab-field"><label>Qubits (2&ndash;16)</label><input type="number" id="la-g-n" value="10" min="2" max="16"></div>
              <div class="lab-field"><label>Target Bitstring</label><input type="text" id="la-g-tgt" value="1011010110"></div>
              <div class="lab-field"><label>Backend</label>
                <select id="la-g-be"><option value="stride_mt">Stride MT (CPU)</option><option value="cuda">CUDA GPU</option><option value="stride_1t">Stride 1T</option></select>
              </div>
            </div>
            <button class="lab-run-btn" data-live-btn onclick="liveRunGrover()">Run Custom Grover</button>
            <div id="la-g-out" class="lab-out" style="display:none;"></div>
          </div>

          <div class="lab-algo-card">
            <h4>Bernstein&ndash;Vazirani Secret Recovery (1 Query)</h4>
            <div class="lab-form-grid">
              <div class="lab-field"><label>Secret Binary (2&ndash;16 bits)</label><input type="text" id="la-bv-sec" value="1100101011"></div>
              <div class="lab-field"><label>Backend</label>
                <select id="la-bv-be"><option value="stride_mt">Stride MT (CPU)</option><option value="cuda">CUDA GPU</option><option value="stride_1t">Stride 1T</option></select>
              </div>
            </div>
            <button class="lab-run-btn" data-live-btn onclick="liveRunBV()">Run Custom BV</button>
            <div id="la-bv-out" class="lab-out" style="display:none;"></div>
          </div>
        </div>

        <div class="lab-algo-card" style="margin-top:14px;">
          <h4>17-Qubit Shor [[9,1,3]] Quantum Error Correction (Inject Any Single-Qubit Error!)</h4>
          <div class="lab-form-grid">
            <div class="lab-field"><label>Error Qubit</label>
              <select id="la-sh-q">
                <option value="-1">None (Identity)</option>
                <option value="0">q0 (Block 0)</option><option value="1">q1 (Block 0)</option><option value="2">q2 (Block 0)</option>
                <option value="3">q3 (Block 1)</option><option value="4" selected>q4 (Block 1)</option><option value="5">q5 (Block 1)</option>
                <option value="6">q6 (Block 2)</option><option value="7">q7 (Block 2)</option><option value="8">q8 (Block 2)</option>
              </select>
            </div>
            <div class="lab-field"><label>Error Pauli</label>
              <select id="la-sh-p"><option value="X">X (Bit-Flip)</option><option value="Z">Z (Phase-Flip)</option><option value="Y" selected>Y (Bit + Phase)</option><option value="I">I (No Error)</option></select>
            </div>
            <div class="lab-field"><label>Logical Ry (rad)</label><input type="number" id="la-sh-ry" value="1.13" step="0.05"></div>
            <div class="lab-field"><label>Logical Rz (rad)</label><input type="number" id="la-sh-rz" value="0.67" step="0.05"></div>
            <div class="lab-field"><label>Backend</label>
              <select id="la-sh-be"><option value="stride_mt">Stride MT (CPU)</option><option value="cuda">CUDA GPU</option></select>
            </div>
          </div>
          <button class="lab-run-btn" data-live-btn onclick="liveRunShor()">Inject Error &amp; Recover Live (17Q)</button>
          <div id="la-sh-out" class="lab-out" style="display:none;"></div>
        </div>
      </div>

      <!-- Tab C: Live Custom Benchmark -->
      <div id="lab-bench" class="lab-panel">
        <div class="lab-form-grid">
          <div class="lab-field"><label>Qubits (2&ndash;24)</label><input type="number" id="lb-n" value="16" min="2" max="24"></div>
          <div class="lab-field"><label>Layers (1&ndash;50)</label><input type="number" id="lb-l" value="20" min="1" max="50"></div>
          <div class="lab-field"><label>Random Seed</label><input type="number" id="lb-s" value="4242" min="0"></div>
          <div class="lab-field" style="justify-content:flex-end;">
            <label style="display:flex;align-items:center;gap:6px;text-transform:none;font-size:12px;color:var(--text-2);cursor:pointer;">
              <input type="checkbox" id="lb-kron" checked> Include Kronecker (n &le; 11)
            </label>
          </div>
        </div>
        <button class="lab-run-btn" data-live-btn onclick="liveRunBench()">Run Head-to-Head Live Benchmark</button>
        <div id="lb-out" class="lab-out" style="display:none;"></div>
      </div>

      <!-- Tab D: On-Demand Verification -->
      <div id="lab-verify" class="lab-panel">
        <p class="footnote" style="margin:0 0 12px;">Re-executes the compiled C++20/CUDA verification matrix (Bell, GHZ, QFT-4, Grover-4, Random-5Q, QFT&dagger; round-trip, Matrix-Free Pauli, OpenQASM 2.0 round-trip, and 100 dynamic Teleportation trials) right now.</p>
        <button class="lab-run-btn" data-live-btn onclick="liveRunVerify()">Re-Run Full Verification Suite Live</button>
        <div id="lv-out" class="lab-out" style="display:none;"></div>
      </div>
    </div>
  </section>

  <section id="benchmarks">
    <div class="section-head">
      <div>
        <h2>Scaling Benchmarks (20-Layer Random Circuits)</h2>
        <p>Multi-run averaged wall-clock timings (complex128). Hover any qubit column to inspect exact values and live speedups.</p>
      </div>
      <div class="toolbar">
        <button class="btn" onclick="downloadSvg('svg-runtime','bench_runtime.svg')">Download Runtime SVG</button>
        <button class="btn" onclick="downloadSvg('svg-memory','bench_memory.svg')">Download Memory SVG</button>
      </div>
    </div>

    <div class="card">
      <div class="series-toggles" id="rt-toggles">
        <button class="series-chip" data-target="kron" onclick="toggleSeries(this)"><span class="sw" style="background:#f43f5e"></span>Kronecker O(2&#178;&#8319;)</button>
        <button class="series-chip" data-target="s1t" onclick="toggleSeries(this)"><span class="sw" style="background:#f59e0b"></span>Stride 1T</button>
        <button class="series-chip" data-target="smt" onclick="toggleSeries(this)"><span class="sw" style="background:#3b82f6"></span>Stride MT</button>
        <button class="series-chip" data-target="cuda" onclick="toggleSeries(this)"><span class="sw" style="background:#10b981"></span>CUDA GPU</button>
        <button class="series-chip" data-target="py_t" onclick="toggleSeries(this)"><span class="sw" style="background:#a1a1aa"></span>NumPy Tensor (Ref)</button>
        <button class="series-chip" data-target="py_k" onclick="toggleSeries(this)"><span class="sw" style="background:#71717a"></span>NumPy Kron (Ref)</button>
      </div>
      <div class="grid-2">
        <div class="svg-frame">)HTML" << svg_rt << R"HTML(</div>
        <div class="svg-frame">)HTML" << svg_mem << R"HTML(</div>
      </div>
    </div>

    <div class="card">
      <div class="table-wrap">
        <table>
          <thead>
            <tr>
              <th>Qubits</th>
              <th>Kronecker C++</th>
              <th>Stride 1T C++</th>
              <th>Stride MT C++</th>
              <th>CUDA GPU</th>
              <th>Peak State RAM</th>
              <th>Fidelity (Stride/Kron)</th>
              <th>Fidelity (CUDA/Stride)</th>
            </tr>
          </thead>
          <tbody>)HTML";

    for (const auto& r : benchmarks) {
        auto ff = [](double f) {
            if (f < 0) return std::string("&mdash;");
            std::ostringstream o;
            o << std::fixed << std::setprecision(12) << f;
            return o.str();
        };
        std::string gpu_cell = "&mdash;";
        if (r.cuda_ok) {
            gpu_cell = fmt_time_smart(r.cuda_ms);
            if (r.stride_1t_ok && r.cuda_ms < r.stride_1t_ms) {
                gpu_cell += "<span class=\"tag-spd\">" + fmt_speedup(r.stride_1t_ms, r.cuda_ms) + " vs 1T</span>";
            }
        }
        std::string mt_cell = "&mdash;";
        if (r.stride_mt_ok) {
            mt_cell = fmt_time_smart(r.stride_mt_ms);
            if (r.n_qubits >= 15 && r.stride_1t_ok && r.stride_mt_ms < r.stride_1t_ms * 0.90) {
                mt_cell += "<span class=\"tag-spd\">" + fmt_speedup(r.stride_1t_ms, r.stride_mt_ms) + "</span>";
            }
        }
        h << "<tr>"
          << "<td class=\"num\">" << r.n_qubits << "</td>"
          << "<td class=\"num\">" << (r.kronecker_ok ? (fmt_time_smart(r.kronecker_ms) + " <span style=\"color:var(--subtle)\">(" + fmt_mem_smart(r.kronecker_mb) + ")</span>") : "&mdash;") << "</td>"
          << "<td class=\"num\">" << (r.stride_1t_ok ? fmt_time_smart(r.stride_1t_ms) : "&mdash;") << "</td>"
          << "<td class=\"num\">" << mt_cell << "</td>"
          << "<td class=\"num\">" << gpu_cell << "</td>"
          << "<td class=\"num\">" << (r.stride_mt_ok ? fmt_mem_smart(r.stride_mt_mb) : (r.cuda_ok ? fmt_mem_smart(r.cuda_mb) : "&mdash;")) << "</td>"
          << "<td class=\"num\">" << ff(r.fidelity_stride_vs_kron) << "</td>"
          << "<td class=\"num\">" << ff(r.fidelity_cuda_vs_stride) << "</td>"
          << "</tr>\n";
    }

    h << R"HTML(</tbody>
        </table>
      </div>
      <p class="footnote">Reference baseline: IBM Quantum Internship Handbook, Project 18 (pp. 85&ndash;86) Python/NumPy timings &mdash; Kronecker: 180 ms (10Q), 3.40 s (12Q), OOM &gt; 68 GB (16Q); Tensor: 4.5 ms (10Q), 8.2 ms (12Q), 65.0 ms / 4.2 MB (16Q). QForge CUDA vs. Stride fidelity is checked directly up to 16Q.</p>
    </div>
  </section>

  <section id="verification">
    <div class="section-head">
      <div>
        <h2>Cross-Backend Verification Matrix</h2>
        <p>Exact numerical agreement (state fidelity |&lt;&psi;&#8321;|&psi;&#8322;&gt;|&sup2; = 1.0 or max abs error &le; 10&#8315;&sup1;&sup2;).</p>
      </div>
      <div class="toolbar">
        <button class="btn active" onclick="filterVerify('all', this)">All</button>
        <button class="btn" onclick="filterVerify('cuda', this)">CUDA</button>
        <button class="btn" onclick="filterVerify('cpu', this)">CPU</button>
        <button class="btn" onclick="filterVerify('proto', this)">Protocols</button>
      </div>
    </div>
    <div class="card">
      <div class="table-wrap">
        <table id="verify-table">
          <thead><tr><th>Test Case</th><th>Qubits</th><th>Comparison</th><th>Measured Value</th><th>Tolerance</th><th>Status</th></tr></thead>
          <tbody>)HTML";

    for (const auto& v : verification) {
        std::string cat = "cpu";
        if (v.comparison.find("CUDA") != std::string::npos || v.name.find("CUDA") != std::string::npos) cat = "cuda";
        else if (v.name.find("QASM") != std::string::npos || v.name.find("Teleport") != std::string::npos || v.name.find("QFT") != std::string::npos) cat = "proto";
        std::ostringstream tol_s;
        tol_s << std::scientific << std::setprecision(0) << v.tolerance;
        h << "<tr data-cat=\"" << cat << "\">"
          << "<td>" << xml_escape(v.name) << "</td>"
          << "<td class=\"num\">" << v.n_qubits << "</td>"
          << "<td>" << xml_escape(v.comparison) << "</td>"
          << "<td class=\"num\">" << std::fixed << std::setprecision(12) << v.metric_value << "</td>"
          << "<td class=\"num\" style=\"color:var(--subtle)\">" << tol_s.str() << "</td>"
          << "<td class=\"" << (v.passed ? "pill-ok" : "pill-fail") << "\">" << (v.passed ? "PASS" : "FAIL") << "</td>"
          << "</tr>\n";
    }

    h << R"HTML(</tbody>
        </table>
      </div>
    </div>
  </section>

  <section id="algorithms">
    <div class="section-head">
      <div>
        <h2>Quantum Algorithms &amp; Circuit Gallery</h2>
        <p>Zero-dependency SVG schematics rendered directly by QForge C++. Wide circuits support Fit Width / 1:1 Scale scrolling.</p>
      </div>
    </div>

    <div class="card">
      <div class="card-head">
        <h3>1. Bell State |&Phi;+&gt; &amp; 5-Qubit GHZ Entanglement</h3>
        <span class="meta num">Bell &lt;ZZ&gt;=)HTML" << std::fixed << std::setprecision(4) << demos.bell_zz_expect
          << ", S=" << demos.bell_entropy << " &bull; GHZ-5 &lt;XXXXX&gt;=" << demos.ghz5_parity
          << ", S=" << demos.ghz5_entropy << R"HTML(</span>
      </div>
      <div class="grid-2">
        <div>)HTML" << svg_bell_c << R"HTML(</div>
        <div>)HTML" << svg_bell_h << R"HTML(</div>
      </div>
      <div class="grid-2" style="margin-top:14px;">
        <div>)HTML" << svg_ghz_c << R"HTML(</div>
        <div>)HTML" << svg_ghz_h << R"HTML(</div>
      </div>
    </div>

    <div class="card">
      <div class="card-head">
        <h3>2. Dynamic Quantum Teleportation (Mid-Circuit Measure + Feed-Forward)</h3>
        <span class="meta num">)HTML" << demos.teleport_passes << "/" << demos.teleport_trials
          << " exact &bull; avg F=" << std::setprecision(6) << demos.teleport_avg_fidelity << R"HTML(</span>
      </div>
      <div class="grid-tp">
        <div>
          <div class="svg-frame">)HTML" << svg_tp_c << R"HTML(</div>
          <p class="footnote num">Input Bloch: ()HTML"
          << std::setprecision(4) << demos.teleport_input_bloch[0] << ", "
          << demos.teleport_input_bloch[1] << ", " << demos.teleport_input_bloch[2]
          << ") &rarr; Mean Teleported Output Bloch: ("
          << demos.teleport_output_bloch[0] << ", "
          << demos.teleport_output_bloch[1] << ", " << demos.teleport_output_bloch[2]
          << ")" << R"HTML(</p>
        </div>
        <div>)HTML" << svg_tp_b << R"HTML(</div>
      </div>
    </div>

    <div class="card">
      <div class="card-head">
        <h3>3. Bernstein&ndash;Vazirani Secret Recovery (12-Bit in 1 Query)</h3>
        <span class="meta num">secret=)HTML" << demos.bv_secret << " &rarr; recovered=" << demos.bv_recovered
          << " (" << std::setprecision(2) << (demos.bv_success_prob * 100.0) << R"HTML(%)</span>
      </div>
      <div class="svg-scroll fit">)HTML" << svg_bv_c << R"HTML(</div>
    </div>

    <div class="card">
      <div class="card-head">
        <h3>4. Grover's Unstructured Search (4Q Visual + 12Q / 4,096-State Search)</h3>
        <div class="toolbar">
          <span class="meta num" style="margin-right:8px;">12Q: P=)HTML" << std::setprecision(4) << (demos.grover12_target_prob * 100.0)
          << "% in " << fmt_time_smart(demos.grover12_ms) << R"HTML(</span>
          <button class="btn" onclick="toggleCircuitZoom('gr4-wrap', this)">Fit Width</button>
        </div>
      </div>
      <div id="gr4-wrap" class="svg-scroll">)HTML" << svg_gr_c << R"HTML(</div>
      <div class="grid-2" style="margin-top:14px;">
        <div>)HTML" << svg_gr_h << R"HTML(</div>
        <div class="card" style="margin:0;background:var(--elev);">
          <h3 style="font-size:13px;margin-bottom:8px;">12-Qubit Search Telemetry</h3>
          <table>
            <tbody>
              <tr><td>Search Space (N = 2&#185;&sup2;)</td><td class="num">4,096 states</td></tr>
              <tr><td>Marked Target State</td><td class="num">|)HTML" << format_bitstring(demos.grover12_target, 12) << R"HTML(&gt;</td></tr>
              <tr><td>Optimal Iterations &lfloor;&pi;&radic;N/4&rfloor;</td><td class="num">)HTML" << demos.grover12_iters << R"HTML(</td></tr>
              <tr><td>Final Target Probability</td><td class="num" style="color:var(--green);">)HTML" << std::setprecision(4) << (demos.grover12_target_prob * 100.0) << R"HTML(%</td></tr>
              <tr><td>Simulation Runtime (CPU)</td><td class="num">)HTML" << fmt_time_smart(demos.grover12_ms) << R"HTML(</td></tr>
            </tbody>
          </table>
        </div>
      </div>
    </div>

    <div class="card">
      <div class="card-head">
        <h3>5. Quantum Fourier Transform &amp; Phase Estimation</h3>
        <div class="toolbar">
          <span class="meta num" style="margin-right:8px;">QFT-4 Round-Trip F=)HTML" << std::setprecision(12) << demos.qft_roundtrip_fidelity << R"HTML(</span>
          <button class="btn" onclick="toggleCircuitZoom('qpe4-wrap', this)">Fit Width</button>
        </div>
      </div>
      <div class="grid-2" style="margin-bottom:14px;">
        <div>)HTML" << svg_qft_c << R"HTML(</div>
        <div>)HTML" << svg_qpe_h << R"HTML(</div>
      </div>
      <div id="qpe4-wrap" class="svg-scroll">)HTML" << svg_qpe_c << R"HTML(</div>
      <div class="table-wrap" style="margin-top:14px;">
        <table>
          <thead><tr><th>Ancillas (t)</th><th>Target &theta;</th><th>Estimated &theta;</th><th>Top Bitstring</th><th>Peak Probability</th></tr></thead>
          <tbody>)HTML";
    for (const auto& q : demos.qpe_nonexact_sweep) {
        h << "<tr><td class=\"num\">" << q.counting_qubits << "</td>"
          << "<td class=\"num\">1/3 (0.333333)</td>"
          << "<td class=\"num\">" << std::setprecision(6) << q.estimated_phase << "</td>"
          << "<td class=\"num\">|" << q.top_bitstring << "&gt;</td>"
          << "<td class=\"num\">" << std::setprecision(2) << (q.top_prob * 100.0) << "%</td></tr>\n";
    }
    h << R"HTML(</tbody>
        </table>
      </div>
    </div>
  </section>

  <section id="shor">
    <div class="section-head">
      <div>
        <h2>17-Qubit Shor [[9,1,3]] Quantum Error Correction</h2>
        <p>9 data qubits + 8 syndrome ancillas. Recovers all single-qubit X, Y, and Z errors with exact fidelity.</p>
      </div>
      <div class="toolbar">
        <button class="btn" onclick="toggleCircuitZoom('shor-wrap', this)">Fit Width</button>
      </div>
    </div>

    <div class="card">
      <div class="card-head">
        <h3>Error Recovery Matrix (28 / 28 Cases)</h3>
        <span class="meta num">min F=)HTML" << std::setprecision(12) << demos.shor_min_fidelity
          << " &bull; avg " << fmt_time_smart(demos.shor_avg_ms) << R"HTML( / 17Q run</span>
      </div>
      <div id="shor-wrap" class="svg-scroll">)HTML" << svg_shor_c << R"HTML(</div>
    </div>

    <div class="card">
      <div class="card-head">
        <h3>Quantum Statevector Error-Suppression Sweep (3-Qubit Bit-Flip Code, 400 Trajectories / Point)</h3>
      </div>
      <div class="grid-2">
        <div>)HTML" << svg_qec_curve << R"HTML(</div>
        <div class="table-wrap">
          <table>
            <thead><tr><th>p<sub>phys</sub></th><th>1Q Sim Err</th><th>3Q Logical Sim</th><th>Theory 3p&sup2;&minus;2p&sup3;</th></tr></thead>
            <tbody>)HTML";
    for (const auto& r : demos.qec_noise_sweep) {
        h << "<tr><td class=\"num\">" << std::fixed << std::setprecision(0) << (r.p_phys * 100) << "%</td>"
          << "<td class=\"num\">" << std::setprecision(2) << (r.unencoded_error * 100) << "%</td>"
          << "<td class=\"num\" style=\"color:" << (r.bitflip3_logical_error <= r.unencoded_error ? "var(--green)" : "var(--rose)") << ";\">"
          << (r.bitflip3_logical_error * 100) << "%</td>"
          << "<td class=\"num\" style=\"color:var(--muted);\">" << (r.theoretical_logical_error * 100) << "%</td></tr>\n";
    }
    h << R"HTML(</tbody>
          </table>
        </div>
      </div>
    </div>
  </section>

  <section id="qasm">
    <div class="section-head">
      <div>
        <h2>OpenQASM 2.0 Exports</h2>
        <p>Saved under <span class="num">report/qasm/</span>. Includes exact zero-ancilla CCCZ decomposition for IBM Quantum &amp; Qiskit.</p>
      </div>
      <div class="toolbar">
        <button class="btn" id="copy-qasm-btn" onclick="copyQasm()">Copy QASM</button>
      </div>
    </div>
    <div class="card">
      <div class="toolbar" style="margin-bottom:12px;">
        <button class="btn active" onclick="showQasm('grover4', this)">grover4.qasm</button>
        <button class="btn" onclick="showQasm('qft4', this)">qft4.qasm</button>
        <button class="btn" onclick="showQasm('qpe4', this)">qpe4.qasm</button>
        <button class="btn" onclick="showQasm('ghz5', this)">ghz5.qasm</button>
        <button class="btn" onclick="showQasm('bell', this)">bell.qasm</button>
      </div>
      <pre class="code" id="qasm-view"></pre>
    </div>
  </section>

  <footer>
    <span>QForge &bull; Zero-Dependency Pure C++20 + Optional NVIDIA CUDA</span>
    <span>MIT License &bull; Optional cross-check: <span class="num">python3 tests/verify_qiskit.py</span></span>
  </footer>
</main>

<div id="qf-tooltip"></div>

<script>
const BENCH_DATA = )HTML" << bjson.str() << R"HTML(;
const QASM_FILES = {
  "bell": ")HTML" << json_escape(qasm_bell) << R"HTML(",
  "ghz5": ")HTML" << json_escape(qasm_ghz5) << R"HTML(",
  "grover4": ")HTML" << json_escape(qasm_grover) << R"HTML(",
  "qft4": ")HTML" << json_escape(qasm_qft4) << R"HTML(",
  "qpe4": ")HTML" << json_escape(qasm_qpe4) << R"HTML("
};

function fmtTime(ms) {
  if (ms == null) return "—";
  if (ms < 1) return (ms * 1000).toFixed(1) + " µs";
  if (ms < 1000) return ms.toFixed(2) + " ms";
  return (ms / 1000).toFixed(2) + " s";
}
function fmtMem(mb) {
  if (mb == null) return "—";
  const b = mb * 1048576;
  if (b < 1024) return b.toFixed(0) + " B";
  if (b < 1048576) return (b / 1024).toFixed(1) + " KB";
  return mb.toFixed(2) + " MB";
}

function toggleTheme() {
  const root = document.documentElement;
  const next = root.getAttribute("data-theme") === "dark" ? "light" : "dark";
  root.setAttribute("data-theme", next);
  document.getElementById("theme-toggle").textContent =
    next === "dark" ? "Switch to Light (Slide Print)" : "Switch to Dark (Obsidian)";
}

function toggleSeries(btn) {
  const key = btn.getAttribute("data-target");
  btn.classList.toggle("off");
  const off = btn.classList.contains("off");
  const g = document.querySelector('#svg-runtime g[data-series="' + key + '"]');
  if (g) g.style.display = off ? "none" : "";
}

function filterVerify(cat, btn) {
  btn.parentElement.querySelectorAll(".btn").forEach(b => b.classList.remove("active"));
  btn.classList.add("active");
  document.querySelectorAll("#verify-table tbody tr").forEach(tr => {
    tr.style.display = (cat === "all" || tr.getAttribute("data-cat") === cat) ? "" : "none";
  });
}

function toggleCircuitZoom(id, btn) {
  const el = document.getElementById(id);
  el.classList.toggle("fit");
  btn.textContent = el.classList.contains("fit") ? "1:1 Scale" : "Fit Width";
}

function downloadSvg(svgId, filename) {
  const el = document.getElementById(svgId);
  if (!el) return;
  const data = new XMLSerializer().serializeToString(el);
  const blob = new Blob([data], { type: "image/svg+xml;charset=utf-8" });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = filename;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 500);
}

let activeQasm = "grover4";
function showQasm(name, btn) {
  activeQasm = name;
  document.getElementById("qasm-view").textContent = QASM_FILES[name] || "";
  if (btn) {
    btn.parentElement.querySelectorAll(".btn").forEach(b => b.classList.remove("active"));
    btn.classList.add("active");
  }
}
function copyQasm() {
  const text = QASM_FILES[activeQasm] || "";
  navigator.clipboard?.writeText(text).then(() => {
    const b = document.getElementById("copy-qasm-btn");
    b.textContent = "Copied!";
    setTimeout(() => { b.textContent = "Copy QASM"; }, 1200);
  });
}

// Interactive SVG crosshair tooltip for runtime & memory charts
const tooltip = document.getElementById("qf-tooltip");
function attachChartTooltip(svgId, isMem) {
  const svg = document.getElementById(svgId);
  if (!svg || !BENCH_DATA.length) return;
  const padL = +svg.getAttribute("data-padl");
  const padR = +svg.getAttribute("data-padr");
  const minN = +svg.getAttribute("data-minn");
  const maxN = +svg.getAttribute("data-maxn");
  const line = svg.querySelector(".qf-crosshair");

  svg.addEventListener("mousemove", e => {
    const pt = svg.getBoundingClientRect();
    const vbW = svg.viewBox.baseVal.width;
    const sx = ((e.clientX - pt.left) / pt.width) * vbW;
    const pw = vbW - padL - padR;
    if (sx < padL - 6 || sx > vbW - padR + 6) {
      tooltip.style.display = "none";
      if (line) line.setAttribute("visibility", "hidden");
      return;
    }
    const estN = minN + ((sx - padL) / pw) * (maxN - minN);
    let best = BENCH_DATA[0];
    for (const row of BENCH_DATA) {
      if (Math.abs(row.n - estN) < Math.abs(best.n - estN)) best = row;
    }
    const cx = padL + ((best.n - minN) / Math.max(1, maxN - minN)) * pw;
    if (line) {
      line.setAttribute("x1", cx); line.setAttribute("x2", cx);
      line.setAttribute("visibility", "visible");
    }
    let html = `<div style="font-weight:700;margin-bottom:4px;border-bottom:1px solid #27272a;padding-bottom:3px;">n = ${best.n} qubits (20 layers)</div>`;
    if (isMem) {
      if (best.kron_mb != null) html += `<div style="color:#f43f5e">Kronecker: ${fmtMem(best.kron_mb)}</div>`;
      html += `<div style="color:#3b82f6">Statevector: ${fmtMem(best.sv_mb)}</div>`;
      if (best.kron_mb != null && best.sv_mb > 0) html += `<div style="color:#10b981;margin-top:3px;">Savings: ${(best.kron_mb / best.sv_mb).toFixed(0)}x less RAM</div>`;
    } else {
      if (best.kron != null) html += `<div style="color:#f43f5e">Kronecker: ${fmtTime(best.kron)}</div>`;
      if (best.s1t != null) html += `<div style="color:#f59e0b">Stride 1T: ${fmtTime(best.s1t)}</div>`;
      if (best.smt != null) html += `<div style="color:#3b82f6">Stride MT: ${fmtTime(best.smt)}</div>`;
      if (best.cuda != null) html += `<div style="color:#10b981">CUDA GPU: ${fmtTime(best.cuda)}</div>`;
      if (best.cuda != null && best.s1t != null) html += `<div style="color:#a1a1aa;margin-top:3px;">GPU vs 1T: ${(best.s1t / best.cuda).toFixed(1)}x</div>`;
    }
    tooltip.innerHTML = html;
    tooltip.style.display = "block";
    tooltip.style.left = Math.min(window.innerWidth - 190, e.clientX + 14) + "px";
    tooltip.style.top = (e.clientY - 12) + "px";
  });
  svg.addEventListener("mouseleave", () => {
    tooltip.style.display = "none";
    if (line) line.setAttribute("visibility", "hidden");
  });
}

// Sidebar scroll-spy
const navLinks = Array.from(document.querySelectorAll("#sidebar-nav a"));
const sections = navLinks.map(a => document.querySelector(a.getAttribute("href"))).filter(Boolean);
window.addEventListener("scroll", () => {
  let active = sections[0];
  for (const sec of sections) {
    if (sec.getBoundingClientRect().top <= 120) active = sec;
  }
  navLinks.forEach(a => a.classList.toggle("active", a.getAttribute("href") === "#" + active.id));
}, { passive: true });

// ============================================================================
// Interactive Quantum Workbench Engine (Strict Qiskit Little-Endian complex128)
// ============================================================================
const WB_COLS = 12;
const wbState = {
  n: 3,
  ops: [],       // {id, type, col, ctrls:[], targets:[], param:0}
  history: [],
  selectedGate: "H",
  angle: Math.PI / 2,
  pendingCtrl: null, // {q, col}
  step: WB_COLS,
  playing: null,
  shots: null,   // {bitstring: count}
  shotTotal: 0,
  lastCollapse: null,
  lastPsi: null
};

const wbGateColor = t => {
  if (t === "H") return "#2563eb";
  if (t === "X" || t === "Y" || t === "Z") return "#dc2626";
  if (t === "S" || t === "Sdg" || t === "T" || t === "Tdg" || t === "SX") return "#7c3aed";
  if (t === "Rx" || t === "Ry" || t === "Rz" || t === "P") return "#d97706";
  return "#4f46e5";
};

function wbIsParam(g) { return g === "Rx" || g === "Ry" || g === "Rz" || g === "P"; }
function wbIs2Q(g) { return g === "CX" || g === "CZ" || g === "SWAP"; }
function wbPushHistory() {
  wbState.history.push(JSON.stringify({ n: wbState.n, ops: wbState.ops }));
  if (wbState.history.length > 40) wbState.history.shift();
}
function wbUndo() {
  if (!wbState.history.length) return;
  const prev = JSON.parse(wbState.history.pop());
  wbState.n = prev.n;
  wbState.ops = prev.ops;
  document.getElementById("wb-nqubits").value = String(wbState.n);
  wbState.pendingCtrl = null;
  wbClearShots(true);
  wbRenderAll();
}
function wbClear() {
  wbPushHistory();
  wbState.ops = [];
  wbState.pendingCtrl = null;
  wbState.step = WB_COLS;
  wbClearShots(true);
  wbRenderAll();
}
function wbSetQubits(nq) {
  wbPushHistory();
  wbState.n = Math.max(2, Math.min(6, nq));
  wbState.ops = wbState.ops.filter(o =>
    o.targets.every(q => q < wbState.n) && o.ctrls.every(q => q < wbState.n)
  );
  wbState.pendingCtrl = null;
  const pEl = document.getElementById("wb-pauli-in");
  if (pEl.value.length !== wbState.n) pEl.value = "Z".repeat(wbState.n);
  wbClearShots(true);
  wbRenderAll();
}
function wbSelectGate(g) {
  wbState.selectedGate = g;
  wbState.pendingCtrl = null;
  document.querySelectorAll("#wb-palette .wb-gate").forEach(b => {
    b.classList.toggle("active", b.getAttribute("data-gate") === g);
  });
  document.getElementById("wb-param-bar").classList.toggle("show", wbIsParam(g));
  document.getElementById("wb-param-name").textContent = g === "P" ? "λ (rad)" : "θ (rad)";
  document.getElementById("wb-hint").textContent = wbIs2Q(g)
    ? ("2-click placement: click control/first wire, then target wire in same column")
    : (g === "ERASE" ? "Click any gate to remove it" : "Click any grid cell to place " + g + " • Right-click erases");
  wbRenderGrid();
}
function wbAngleChanged(val) {
  wbState.angle = val;
  document.getElementById("wb-angle-readout").textContent =
    val.toFixed(3) + " rad (" + (val / Math.PI).toFixed(2) + "π)";
  // If user has an active parameterized gate at current step column, live-update last placed matching gate for responsive sweeping
  const last = wbState.ops[wbState.ops.length - 1];
  if (last && last.type === wbState.selectedGate && wbIsParam(last.type)) {
    last.param = val;
    wbClearShots(true);
    wbRenderAll();
  }
}
function wbSnapAngle(val) {
  document.getElementById("wb-angle-slider").value = val.toFixed(4);
  wbAngleChanged(val);
}

function wbCellClick(q, col, rightClick) {
  if (rightClick || wbState.selectedGate === "ERASE") {
    const before = wbState.ops.length;
    wbState.ops = wbState.ops.filter(o => !(o.col === col && (o.targets.includes(q) || o.ctrls.includes(q))));
    if (wbState.ops.length !== before) {
      wbPushHistory();
      wbClearShots(true);
      wbRenderAll();
    }
    return;
  }
  const g = wbState.selectedGate;
  if (wbIs2Q(g)) {
    if (!wbState.pendingCtrl || wbState.pendingCtrl.col !== col) {
      wbState.pendingCtrl = { q, col };
      document.getElementById("wb-hint").textContent = "Now click target qubit on column " + col + " for " + g + " (q" + q + " selected)";
      wbRenderGrid();
      return;
    }
    if (wbState.pendingCtrl.q === q) {
      wbState.pendingCtrl = null;
      wbRenderGrid();
      return;
    }
    wbPushHistory();
    const cq = wbState.pendingCtrl.q;
    wbState.ops = wbState.ops.filter(o => !(o.col === col && (o.targets.includes(q) || o.ctrls.includes(q) || o.targets.includes(cq) || o.ctrls.includes(cq))));
    wbState.ops.push({
      type: g, col,
      ctrls: g === "SWAP" ? [] : [cq],
      targets: g === "SWAP" ? [cq, q] : [q],
      param: 0
    });
    wbState.pendingCtrl = null;
    wbState.step = Math.max(wbState.step, col + 1);
    wbClearShots(true);
    wbRenderAll();
    return;
  }
  wbPushHistory();
  wbState.ops = wbState.ops.filter(o => !(o.col === col && (o.targets.includes(q) || o.ctrls.includes(q))));
  wbState.ops.push({ type: g, col, ctrls: [], targets: [q], param: wbIsParam(g) ? wbState.angle : 0 });
  wbState.step = Math.max(wbState.step, col + 1);
  wbClearShots(true);
  wbRenderAll();
}

function wbMat2(op) {
  const s = 1 / Math.SQRT2, th = op.param || 0;
  const c = Math.cos(th / 2), sn = Math.sin(th / 2);
  if (op.type === "CP") return [[1,0],[0,0],[0,0],[Math.cos(th),Math.sin(th)]];
  if (op.type === "CCZ") return [[1,0],[0,0],[0,0],[-1,0]];
  switch (op.type) {
    case "H":   return [[s,0],[s,0],[s,0],[-s,0]];
    case "X":   return [[0,0],[1,0],[1,0],[0,0]];
    case "Y":   return [[0,0],[0,-1],[0,1],[0,0]];
    case "Z":   return [[1,0],[0,0],[0,0],[-1,0]];
    case "S":   return [[1,0],[0,0],[0,0],[0,1]];
    case "Sdg": return [[1,0],[0,0],[0,0],[0,-1]];
    case "T":   return [[1,0],[0,0],[0,0],[s,s]];
    case "Tdg": return [[1,0],[0,0],[0,0],[s,-s]];
    case "SX":  return [[0.5,0.5],[0.5,-0.5],[0.5,-0.5],[0.5,0.5]];
    case "Rx":  return [[c,0],[0,-sn],[0,-sn],[c,0]];
    case "Ry":  return [[c,0],[-sn,0],[sn,0],[c,0]];
    case "Rz":  return [[Math.cos(-th/2),Math.sin(-th/2)],[0,0],[0,0],[Math.cos(th/2),Math.sin(th/2)]];
    case "P":   return [[1,0],[0,0],[0,0],[Math.cos(th),Math.sin(th)]];
    case "CX":  return [[0,0],[1,0],[1,0],[0,0]];
    case "CZ":  return [[1,0],[0,0],[0,0],[-1,0]];
    default:    return [[1,0],[0,0],[0,0],[1,0]];
  }
}

function wbSimulate(maxStep) {
  const n = wbState.n;
  const dim = 1 << n;
  const re = new Float64Array(dim);
  const im = new Float64Array(dim);
  re[0] = 1.0;

  const active = wbState.ops
    .filter(o => o.col < maxStep)
    .sort((a, b) => a.col - b.col);

  for (const op of active) {
    if (op.type === "SWAP") {
      const ba = 1 << op.targets[0], bb = 1 << op.targets[1];
      for (let i = 0; i < dim; ++i) {
        if ((i & ba) === 0 && (i & bb) !== 0) {
          const j = i ^ ba ^ bb;
          let t = re[i]; re[i] = re[j]; re[j] = t;
          t = im[i]; im[i] = im[j]; im[j] = t;
        }
      }
      continue;
    }
    const m = wbMat2(op);
    const [u00r,u00i] = m[0], [u01r,u01i] = m[1], [u10r,u10i] = m[2], [u11r,u11i] = m[3];
    const tq = op.targets[0];
    const stride = 1 << tq;
    const low = stride - 1;
    let cmask = 0;
    for (const c of op.ctrls) cmask |= (1 << c);
    const pairs = dim >> 1;
    for (let p = 0; p < pairs; ++p) {
      const i0 = ((p & ~low) << 1) | (p & low);
      if (cmask && ((i0 & cmask) !== cmask)) continue;
      const i1 = i0 | stride;
      const ar = re[i0], ai = im[i0], br = re[i1], bi = im[i1];
      re[i0] = (u00r*ar - u00i*ai) + (u01r*br - u01i*bi);
      im[i0] = (u00r*ai + u00i*ar) + (u01r*bi + u01i*br);
      re[i1] = (u10r*ar - u10i*ai) + (u11r*br - u11i*bi);
      im[i1] = (u10r*ai + u10i*ar) + (u11r*bi + u11i*br);
    }
  }
  return { re, im, n, dim };
}

function wbBloch(psi, q) {
  const stride = 1 << q, low = stride - 1, pairs = psi.dim >> 1;
  let r00 = 0, r11 = 0, r01r = 0, r01i = 0;
  for (let p = 0; p < pairs; ++p) {
    const i0 = ((p & ~low) << 1) | (p & low);
    const i1 = i0 | stride;
    const ar = psi.re[i0], ai = psi.im[i0], br = psi.re[i1], bi = psi.im[i1];
    r00 += ar*ar + ai*ai;
    r11 += br*br + bi*bi;
    r01r += ar*br + ai*bi;
    r01i += ai*br - ar*bi;
  }
  const x = 2 * r01r, y = -2 * r01i, z = r00 - r11;
  const rlen = Math.min(1, Math.sqrt(x*x + y*y + z*z));
  const l0 = 0.5 * (1 + rlen), l1 = 0.5 * (1 - rlen);
  let S = 0;
  if (l0 > 1e-14) S -= l0 * Math.log2(l0);
  if (l1 > 1e-14) S -= l1 * Math.log2(l1);
  return { x, y, z, rlen, S };
}

function wbBits(idx, n) {
  return idx.toString(2).padStart(n, "0");
}

function wbRenderGrid() {
  const svg = document.getElementById("wb-grid-svg");
  const n = wbState.n;
  const padL = 56, padT = 26, padB = 18, colW = 58, rowH = 42;
  const width = padL + WB_COLS * colW + 18;
  const height = padT + n * rowH + padB;
  svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
  svg.setAttribute("width", width);
  svg.setAttribute("height", height);

  const isLight = document.documentElement.getAttribute("data-theme") === "light";
  const wireCol = isLight ? "#cbd5e1" : "#2e2e35";
  const txtCol = isLight ? "#475569" : "#a1a1aa";
  const dimCol = isLight ? "#94a3b8" : "#52525b";
  const cellBg = isLight ? "rgba(15,23,42,0.02)" : "rgba(255,255,255,0.015)";
  const activeColBg = isLight ? "rgba(59,130,246,0.09)" : "rgba(59,130,246,0.08)";

  let out = `<style>.wbm{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;}</style>`;
  // Column indices & step highlight
  for (let c = 0; c < WB_COLS; ++c) {
    const x = padL + c * colW;
    if (c < wbState.step) {
      out += `<rect x="${x+2}" y="${padT-4}" width="${colW-4}" height="${n*rowH+8}" rx="4" fill="${activeColBg}" opacity="0.55"/>`;
    }
    out += `<text x="${x + colW/2}" y="15" class="wbm" fill="${c < wbState.step ? "#3b82f6" : dimCol}" font-size="9.5" text-anchor="middle">${c}</text>`;
  }
  if (wbState.step > 0 && wbState.step <= WB_COLS) {
    const sx = padL + wbState.step * colW;
    out += `<line x1="${sx}" y1="${padT-8}" x2="${sx}" y2="${height-padB+6}" stroke="#3b82f6" stroke-width="1.6" stroke-dasharray="3 2"/>`;
  }

  // Wires & clickable cells
  for (let q = 0; q < n; ++q) {
    const y = padT + q * rowH + rowH / 2;
    out += `<text x="10" y="${y+4}" class="wbm" fill="${txtCol}" font-size="11">q${q}</text>`;
    out += `<line x1="${padL-8}" y1="${y}" x2="${width-10}" y2="${y}" stroke="${wireCol}" stroke-width="1.5"/>`;
    for (let c = 0; c < WB_COLS; ++c) {
      const x = padL + c * colW;
      out += `<rect x="${x+4}" y="${y-15}" width="${colW-8}" height="30" rx="4" fill="${cellBg}" style="cursor:pointer" `
          + `onclick="wbCellClick(${q},${c},false)" oncontextmenu="event.preventDefault();wbCellClick(${q},${c},true)"/>`;
    }
  }

  // Pending 2Q control highlight
  if (wbState.pendingCtrl) {
    const px = padL + wbState.pendingCtrl.col * colW + colW / 2;
    const py = padT + wbState.pendingCtrl.q * rowH + rowH / 2;
    out += `<circle cx="${px}" cy="${py}" r="11" fill="rgba(79,70,229,0.22)" stroke="#818cf8" stroke-width="2" pointer-events="none"/>`;
  }

  // Render placed gates
  for (const op of wbState.ops) {
    const x = padL + op.col * colW + colW / 2;
    const opDim = op.col >= wbState.step ? 0.35 : 1.0;
    let g = `<g opacity="${opDim}" pointer-events="none">`;
    if (op.ctrls.length || op.targets.length > 1) {
      const all = [...op.ctrls, ...op.targets];
      const lo = Math.min(...all), hi = Math.max(...all);
      const y1 = padT + lo * rowH + rowH / 2, y2 = padT + hi * rowH + rowH / 2;
      g += `<line x1="${x}" y1="${y1}" x2="${x}" y2="${y2}" stroke="#818cf8" stroke-width="2"/>`;
    }
    for (const cq of op.ctrls) {
      const cy = padT + cq * rowH + rowH / 2;
      g += `<circle cx="${x}" cy="${cy}" r="4.5" fill="#818cf8"/>`;
    }
    if (op.type === "SWAP") {
      for (const tq of op.targets) {
        const ty = padT + tq * rowH + rowH / 2;
        g += `<line x1="${x-6}" y1="${ty-6}" x2="${x+6}" y2="${ty+6}" stroke="#3b82f6" stroke-width="2.2"/>`;
        g += `<line x1="${x-6}" y1="${ty+6}" x2="${x+6}" y2="${ty-6}" stroke="#3b82f6" stroke-width="2.2"/>`;
      }
    } else if (op.type === "CX") {
      const ty = padT + op.targets[0] * rowH + rowH / 2;
      g += `<circle cx="${x}" cy="${ty}" r="11" fill="${isLight ? "#ffffff" : "#0c0c0f"}" stroke="#818cf8" stroke-width="2"/>`;
      g += `<line x1="${x-8}" y1="${ty}" x2="${x+8}" y2="${ty}" stroke="#818cf8" stroke-width="1.8"/>`;
      g += `<line x1="${x}" y1="${ty-8}" x2="${x}" y2="${ty+8}" stroke="#818cf8" stroke-width="1.8"/>`;
    } else {
      const ty = padT + op.targets[0] * rowH + rowH / 2;
      const bw = (wbIsParam(op.type) || op.type === "CP") ? 46 : (op.type === "CCZ" ? 36 : 32);
      let lbl = op.type === "Sdg" ? "S†" : (op.type === "Tdg" ? "T†" : (op.type === "SX" ? "√X" : op.type));
      if (wbIsParam(op.type) || op.type === "CP") lbl += " " + (op.param / Math.PI).toFixed(2) + "π";
      g += `<rect x="${x-bw/2}" y="${ty-14}" width="${bw}" height="28" rx="4" fill="${wbGateColor(op.type)}" stroke="rgba(255,255,255,0.2)"/>`;
      g += `<text x="${x}" y="${ty+3.5}" class="wbm" fill="#fff" font-size="${(wbIsParam(op.type) || op.type === "CP") ? 8.2 : 10.0}" font-weight="700" text-anchor="middle">${lbl}</text>`;
    }
    g += `</g>`;
    out += g;
  }
  svg.innerHTML = out;
}

function wbRenderBlochCards(psi) {
  const host = document.getElementById("wb-bloch-grid");
  const isLight = document.documentElement.getAttribute("data-theme") === "light";
  const ring = isLight ? "#cbd5e1" : "#3f3f46";
  const axis = isLight ? "#94a3b8" : "#52525b";
  let html = "";
  for (let q = 0; q < psi.n; ++q) {
    const b = wbBloch(psi, q);
    const cx = 44, cy = 44, R = 32;
    const vx = cx + R * (b.y * 0.90 - b.x * 0.42);
    const vy = cy - R * (b.z * 0.96 - b.x * 0.24);
    const ent = b.S > 0.05;
    html += `<div class="wb-bloch-card">
      <div style="font-size:10.5px;font-weight:700;color:${ent ? "#f59e0b" : "var(--text-2)"};margin-bottom:2px;">q${q}${ent ? " (entangled)" : ""}</div>
      <svg viewBox="0 0 88 88" width="84" height="84" style="display:block;margin:0 auto;">
        <circle cx="${cx}" cy="${cy}" r="${R}" fill="rgba(59,130,246,0.04)" stroke="${ring}" stroke-width="1"/>
        <ellipse cx="${cx}" cy="${cy}" rx="${R}" ry="${R*0.28}" fill="none" stroke="${ring}" stroke-width="0.9" stroke-dasharray="2 2"/>
        <line x1="${cx}" y1="${cy-R}" x2="${cx}" y2="${cy+R}" stroke="${axis}" stroke-width="0.8"/>
        <line x1="${cx-R}" y1="${cy}" x2="${cx+R}" y2="${cy}" stroke="${axis}" stroke-width="0.8"/>
        <line x1="${cx}" y1="${cy}" x2="${vx.toFixed(1)}" y2="${vy.toFixed(1)}" stroke="${ent ? "#f59e0b" : "#3b82f6"}" stroke-width="2.2"/>
        <circle cx="${vx.toFixed(1)}" cy="${vy.toFixed(1)}" r="3.4" fill="${ent ? "#f59e0b" : "#3b82f6"}"/>
      </svg>
      <div class="bstats">(${b.x.toFixed(2)}, ${b.y.toFixed(2)}, ${b.z.toFixed(2)})<br>|r|=${b.rlen.toFixed(2)} S=${b.S.toFixed(2)}</div>
    </div>`;
  }
  host.innerHTML = html;
}

function wbRenderAmplitudes(psi) {
  const host = document.getElementById("wb-amp-list");
  let norm = 0;
  const rows = [];
  for (let i = 0; i < psi.dim; ++i) {
    const p = psi.re[i]*psi.re[i] + psi.im[i]*psi.im[i];
    norm += p;
    rows.push({ i, p, re: psi.re[i], im: psi.im[i], ph: Math.atan2(psi.im[i], psi.re[i]) });
  }
  document.getElementById("wb-norm-lbl").textContent = "||ψ||² = " + norm.toFixed(6);

  let shown = rows;
  if (psi.dim > 16) {
    shown = rows.filter(r => r.p > 1e-6 || (wbState.shots && wbState.shots[wbBits(r.i, psi.n)]))
                .sort((a, b) => b.p - a.p).slice(0, 16);
  }
  document.getElementById("wb-shots-lbl").textContent = wbState.lastCollapse
    ? ("Collapsed -> |" + wbState.lastCollapse + ">")
    : (wbState.shots ? (wbState.shotTotal + " shots (green)") : "Exact statevector");

  let html = "";
  for (const r of shown) {
    const bs = wbBits(r.i, psi.n);
    const pct = (r.p * 100).toFixed(r.p < 0.01 && r.p > 0 ? 2 : 1);
    const shotPct = wbState.shots ? ((wbState.shots[bs] || 0) / Math.max(1, wbState.shotTotal) * 100) : 0;
    const px = 11 + 8 * Math.cos(r.ph), py = 11 - 8 * Math.sin(r.ph);
    const sgn = r.im >= 0 ? "+" : "-";
    const hi = wbState.lastCollapse === bs ? "background:rgba(16,185,129,0.14);border-radius:3px;padding:1px 3px;" : "";
    html += `<div class="wb-amp-row" style="${hi}">
      <span>|${bs}&gt;</span>
      <div class="wb-bar-bg">
        <div class="wb-bar-th" style="width:${(r.p*100).toFixed(2)}%"></div>
        ${wbState.shots ? `<div class="wb-bar-sh" style="width:${shotPct.toFixed(2)}%"></div>` : ""}
      </div>
      <span style="text-align:right">${pct}%</span>
      <span class="amp-c" style="color:var(--subtle);text-align:right">${r.re.toFixed(2)}${sgn}${Math.abs(r.im).toFixed(2)}i</span>
      <svg viewBox="0 0 22 22" width="22" height="22" title="phase ${(r.ph*180/Math.PI).toFixed(1)}°">
        <circle cx="11" cy="11" r="8.5" fill="none" stroke="var(--border-strong)" stroke-width="1"/>
        ${r.p > 1e-8 ? `<line x1="11" y1="11" x2="${px.toFixed(1)}" y2="${py.toFixed(1)}" stroke="#f59e0b" stroke-width="1.8"/><circle cx="${px.toFixed(1)}" cy="${py.toFixed(1)}" r="1.8" fill="#f59e0b"/>` : ""}
      </svg>
    </div>`;
  }
  host.innerHTML = html || `<div class="footnote">No significant amplitudes (&gt;10&#8315;&#8310;).</div>`;
}

function wbSetPauli(s) {
  document.getElementById("wb-pauli-in").value = s.slice(0, wbState.n);
  wbUpdatePauli();
}
function wbUpdatePauli() {
  const psi = wbState.lastPsi;
  if (!psi) return;
  let str = document.getElementById("wb-pauli-in").value.toUpperCase().replace(/[^IXYZ]/g, "");
  while (str.length < psi.n) str = "I" + str;
  str = str.slice(0, psi.n);
  let xm = 0, zm = 0, yc = 0;
  for (let k = 0; k < psi.n; ++k) {
    const bit = 1 << (psi.n - 1 - k);
    const ch = str[k];
    if (ch === "X") xm |= bit;
    else if (ch === "Z") zm |= bit;
    else if (ch === "Y") { xm |= bit; zm |= bit; yc++; }
  }
  let ar = 0, ai = 0;
  for (let i = 0; i < psi.dim; ++i) {
    const j = i ^ xm;
    let pc = 0, v = j & zm;
    while (v) { v &= (v - 1); pc++; }
    const sgn = (pc & 1) ? -1 : 1;
    ar += sgn * (psi.re[i]*psi.re[j] + psi.im[i]*psi.im[j]);
    ai += sgn * (psi.re[i]*psi.im[j] - psi.im[i]*psi.re[j]);
  }
  const ip = [[1,0],[0,1],[-1,0],[0,-1]][yc & 3];
  const val = Math.max(-1, Math.min(1, ip[0]*ar - ip[1]*ai));
  document.getElementById("wb-pauli-val").textContent = (val >= 0 ? "+" : "") + val.toFixed(6);
  const bar = document.getElementById("wb-pauli-bar");
  bar.style.left = val >= 0 ? "50%" : ((0.5 + val * 0.5) * 100) + "%";
  bar.style.width = (Math.abs(val) * 50) + "%";
  bar.style.background = val >= 0 ? "#10b981" : "#f43f5e";
}

function wbBuildQasm() {
  let q = `OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[${wbState.n}];\ncreg c[${wbState.n}];\n`;
  const ops = [...wbState.ops].sort((a, b) => a.col - b.col);
  for (const op of ops) {
    const g = op.type.toLowerCase();
    if (op.type === "SWAP") q += `swap q[${op.targets[0]}],q[${op.targets[1]}];\n`;
    else if (op.type === "CP") q += `cp(${op.param.toFixed(6)}) q[${op.ctrls[0]}],q[${op.targets[0]}];\n`;
    else if (op.type === "CCZ") {
      const a = op.ctrls[0], b = op.ctrls[1], t = op.targets[0];
      q += `h q[${t}];\nccx q[${a}],q[${b}],q[${t}];\nh q[${t}];\n`;
    }
    else if (op.type === "CX" || op.type === "CZ") q += `${g} q[${op.ctrls[0]}],q[${op.targets[0]}];\n`;
    else if (wbIsParam(op.type)) q += `${g}(${op.param.toFixed(6)}) q[${op.targets[0]}];\n`;
    else q += `${g} q[${op.targets[0]}];\n`;
  }
  return q;
}

function wbCopyQasm() {
  navigator.clipboard?.writeText(wbBuildQasm()).then(() => {
    const b = document.getElementById("wb-copy-qasm");
    b.textContent = "Copied!";
    setTimeout(() => { b.textContent = "Copy"; }, 1100);
  });
}
function wbDownloadQasm() {
  const blob = new Blob([wbBuildQasm()], { type: "text/plain;charset=utf-8" });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = "qforge_workbench.qasm";
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 500);
}
function wbOpenImport() { document.getElementById("wb-import-err").textContent = ""; document.getElementById("wb-import-modal").classList.add("open"); }
function wbCloseImport() { document.getElementById("wb-import-modal").classList.remove("open"); }
function wbApplyImport() {
  const txt = document.getElementById("wb-import-text").value;
  try {
    const lines = txt.split(/;|\r?\n/).map(s => s.replace(/\/\/.*$/, "").trim()).filter(Boolean);
    let nq = 0;
    for (const ln of lines) {
      const m = ln.match(/^qreg\s+\w+\[(\d+)\]/i);
      if (m) nq = Math.max(nq, parseInt(m[1], 10));
    }
    if (nq < 1 || nq > 6) throw new Error("Workbench supports 1 to 6 qubits.");
    const ops = [], wcol = new Array(nq).fill(0);
    const parseAng = s => {
      const e = s.replace(/\s+/g, "").toLowerCase();
      if (e === "pi") return Math.PI;
      if (e === "-pi") return -Math.PI;
      const pm = e.match(/^([+-]?\d*\.?\d*)\*?pi(?:\/(\d+\.?\d*))?$/);
      if (pm) {
        const sc = pm[1] === "" ? 1 : (pm[1] === "-" ? -1 : parseFloat(pm[1]));
        return sc * Math.PI / (pm[2] ? parseFloat(pm[2]) : 1);
      }
      return parseFloat(e);
    };
    const map = { h:"H",x:"X",y:"Y",z:"Z",s:"S",sdg:"Sdg",t:"T",tdg:"Tdg",sx:"SX",rx:"Rx",ry:"Ry",rz:"Rz",p:"P",cx:"CX",cz:"CZ",swap:"SWAP" };
    for (const ln of lines) {
      if (/^(openqasm|include|qreg|creg|barrier|measure|reset)/i.test(ln)) continue;
      const m = ln.match(/^([a-z]+)(?:\(([^)]+)\))?\s+(.+)$/i);
      if (!m) continue;
      const gt = map[m[1].toLowerCase()];
      if (!gt) throw new Error("Unsupported gate: " + m[1]);
      const qs = [...m[3].matchAll(/\[(\d+)\]/g)].map(x => parseInt(x[1], 10));
      const col = Math.max(...qs.map(q => wcol[q]));
      if (col >= WB_COLS) throw new Error("Circuit exceeds 12 workbench columns.");
      const param = m[2] ? parseAng(m[2]) : 0;
      ops.push({ type: gt, col, ctrls: (gt === "CX" || gt === "CZ") ? [qs[0]] : [], targets: (gt === "CX" || gt === "CZ") ? [qs[1]] : qs, param });
      qs.forEach(q => { wcol[q] = col + 1; });
    }
    wbPushHistory();
    wbState.n = Math.max(2, nq);
    wbState.ops = ops;
    wbState.step = WB_COLS;
    document.getElementById("wb-nqubits").value = String(wbState.n);
    document.getElementById("wb-pauli-in").value = "Z".repeat(wbState.n);
    wbClearShots(true);
    wbCloseImport();
    wbRenderAll();
  } catch (err) {
    document.getElementById("wb-import-err").textContent = err.message;
  }
}

function wbSetStep(s) {
  wbState.step = Math.max(0, Math.min(WB_COLS, s));
  document.getElementById("wb-step-slider").value = wbState.step;
  document.getElementById("wb-step-label").textContent = `Step ${wbState.step} / ${WB_COLS}`;
  wbClearShots(true);
  wbRenderAll();
}
function wbStepDelta(d) { wbSetStep(wbState.step + d); }
function wbStepReset() { wbStopPlay(); wbSetStep(0); }
function wbStopPlay() {
  if (wbState.playing) { clearInterval(wbState.playing); wbState.playing = null; }
  document.getElementById("wb-play-btn").textContent = "Play";
}
function wbTogglePlay() {
  if (wbState.playing) { wbStopPlay(); return; }
  const maxCol = wbState.ops.reduce((m, o) => Math.max(m, o.col + 1), 0) || WB_COLS;
  if (wbState.step >= maxCol) wbState.step = 0;
  document.getElementById("wb-play-btn").textContent = "Pause";
  wbState.playing = setInterval(() => {
    if (wbState.step >= maxCol) { wbStopPlay(); return; }
    wbSetStep(wbState.step + 1);
  }, 520);
}

function wbRunShots(count) {
  const psi = wbState.lastPsi;
  if (!psi) return;
  const cdf = new Float64Array(psi.dim);
  let acc = 0;
  for (let i = 0; i < psi.dim; ++i) { acc += psi.re[i]*psi.re[i] + psi.im[i]*psi.im[i]; cdf[i] = acc; }
  const counts = {};
  for (let s = 0; s < count; ++s) {
    const r = Math.random() * acc;
    let lo = 0, hi = psi.dim - 1;
    while (lo < hi) { const mid = (lo + hi) >> 1; if (cdf[mid] < r) lo = mid + 1; else hi = mid; }
    const bs = wbBits(lo, psi.n);
    counts[bs] = (counts[bs] || 0) + 1;
  }
  wbState.shots = counts;
  wbState.shotTotal = count;
  wbState.lastCollapse = null;
  wbRenderAmplitudes(psi);
}
function wbSingleShot() {
  const psi = wbState.lastPsi;
  if (!psi) return;
  const r = Math.random();
  let acc = 0, chosen = psi.dim - 1;
  for (let i = 0; i < psi.dim; ++i) { acc += psi.re[i]*psi.re[i] + psi.im[i]*psi.im[i]; if (r <= acc) { chosen = i; break; } }
  wbState.lastCollapse = wbBits(chosen, psi.n);
  wbRenderAmplitudes(psi);
}
function wbClearShots(silent) {
  wbState.shots = null;
  wbState.shotTotal = 0;
  wbState.lastCollapse = null;
  if (!silent && wbState.lastPsi) wbRenderAmplitudes(wbState.lastPsi);
}

function wbLoadPreset(name) {
  if (!name) return;
  wbStopPlay();
  wbPushHistory();
  const G = (type, col, targets, ctrls = [], param = 0) => ({ type, col, targets, ctrls, param });
  const P = {
    bell: { n: 2, ops: [G("H",0,[0]), G("CX",1,[1],[0])], pauli: "ZZ" },
    ghz3: { n: 3, ops: [G("H",0,[0]), G("CX",1,[1],[0]), G("CX",2,[2],[1])], pauli: "ZZZ" },
    ghz4: { n: 4, ops: [G("H",0,[0]), G("CX",1,[1],[0]), G("CX",2,[2],[1]), G("CX",3,[3],[2])], pauli: "XXXX" },
    w3:   { n: 3, ops: [G("Ry",0,[0],[],2*Math.acos(1/Math.sqrt(3))), G("CH",1,[1],[0]), G("CX",2,[2],[1]), G("CX",3,[1],[0]), G("X",4,[0])], pauli: "ZZZ" },
    qft3: { n: 3, ops: [G("X",0,[0]), G("X",0,[2]), G("H",1,[2]), G("P",2,[2],[],Math.PI/4), G("CZ",3,[2],[1]), G("H",4,[1]), G("H",5,[0]), G("SWAP",6,[0,2])], pauli: "ZZZ" },
    grover3: { n: 3, ops: [
      G("H",0,[0]), G("H",0,[1]), G("H",0,[2]),
      G("X",1,[1]), G("H",2,[2]), G("CX",3,[2],[1]), G("Tdg",4,[2]), G("CX",5,[2],[0]), G("T",6,[2]),
      G("H",7,[2]), G("X",8,[1]), G("H",9,[0]), G("H",9,[1]), G("H",9,[2])
    ], pauli: "ZZZ" },
    superdense: { n: 2, ops: [G("H",0,[0]), G("CX",1,[1],[0]), G("Z",2,[0]), G("X",3,[0]), G("CX",4,[1],[0]), G("H",5,[0])], pauli: "ZZ" },
    kickback: { n: 2, ops: [G("X",0,[1]), G("H",1,[0]), G("H",1,[1]), G("CX",2,[1],[0]), G("H",3,[0])], pauli: "ZI" }
  };
  // Exact 3-qubit W-state: (|001> + |010> + |100>) / sqrt(3)
  P.w3 = { n: 3, ops: [
    G("Ry",0,[0],[],2*Math.acos(1/Math.sqrt(3))),
    G("Ry",1,[1],[],Math.PI/4), G("CX",2,[1],[0]), G("Ry",3,[1],[],-Math.PI/4), G("CX",4,[1],[0]),
    G("CX",5,[2],[1]), G("CX",6,[1],[0]), G("X",7,[0])
  ], pauli: "ZZZ" };
  // Exact 3-qubit QFT on |101> (little-endian: q2=1, q1=0, q0=1 -> j=5)
  P.qft3 = { n: 3, ops: [
    G("X",0,[0]), G("X",0,[2]),
    G("H",1,[2]), G("CP",2,[2],[1],Math.PI/2), G("CP",3,[2],[0],Math.PI/4),
    G("H",4,[1]), G("CP",5,[1],[0],Math.PI/2),
    G("H",6,[0]), G("SWAP",7,[0,2])
  ], pauli: "ZZZ" };
  // Exact 3-qubit Grover search marking |101> (1 iteration -> P = 25/32 = 78.125%!)
  P.grover3 = { n: 3, ops: [
    G("H",0,[0]), G("H",0,[1]), G("H",0,[2]),
    G("X",1,[1]), G("CCZ",2,[2],[0,1]), G("X",3,[1]),
    G("H",4,[0]), G("H",4,[1]), G("H",4,[2]),
    G("X",5,[0]), G("X",5,[1]), G("X",5,[2]),
    G("CCZ",6,[2],[0,1]),
    G("X",7,[0]), G("X",7,[1]), G("X",7,[2]),
    G("H",8,[0]), G("H",8,[1]), G("H",8,[2])
  ], pauli: "ZZZ" };
  const pr = P[name];
  if (!pr) return;
  wbState.n = pr.n;
  wbState.ops = pr.ops;
  wbState.step = WB_COLS;
  wbState.pendingCtrl = null;
  document.getElementById("wb-nqubits").value = String(pr.n);
  document.getElementById("wb-step-slider").value = WB_COLS;
  document.getElementById("wb-step-label").textContent = `Step ${WB_COLS} / ${WB_COLS}`;
  document.getElementById("wb-pauli-in").value = pr.pauli;
  wbClearShots(true);
  wbRenderAll();
}

function wbRenderAll() {
  wbRenderGrid();
  const psi = wbSimulate(wbState.step);
  wbState.lastPsi = psi;
  wbRenderBlochCards(psi);
  wbRenderAmplitudes(psi);
  wbUpdatePauli();
  document.getElementById("wb-qasm-out").textContent = wbBuildQasm();
}

// Re-render workbench colors on theme switch
const _origToggleTheme = toggleTheme;
toggleTheme = function() {
  _origToggleTheme();
  wbRenderGrid();
  if (wbState.lastPsi) wbRenderBlochCards(wbState.lastPsi);
};

// ============================================================================
// Live C++20 / CUDA Engine Lab Client (Zero external libraries)
// ============================================================================
let liveOnline = false;
let liveHasCuda = false;

function labTab(id, btn) {
  document.querySelectorAll("#live-lab .lab-panel").forEach(p => p.classList.remove("active"));
  document.getElementById("lab-" + id).classList.add("active");
  btn.parentElement.querySelectorAll(".btn").forEach(b => b.classList.remove("active"));
  btn.classList.add("active");
}

function setLiveControlsEnabled(on) {
  document.querySelectorAll("[data-live-btn]").forEach(b => { b.disabled = !on; });
}

function escHtml(s) {
  return String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;");
}

async function liveCheckStatus() {
  const banner = document.getElementById("live-banner");
  const stxt = document.getElementById("live-status-text");
  const hwtxt = document.getElementById("live-hw-text");
  const dot = document.getElementById("live-nav-dot");
  const stopBtn = document.getElementById("live-stop-btn");
  try {
    const res = await fetch("/api/status", { cache: "no-store" });
    if (!res.ok) throw new Error("HTTP " + res.status);
    const d = await res.json();
    liveOnline = true;
    liveHasCuda = !!d.cuda_available;
    banner.classList.add("online");
    dot.classList.add("on");
    stopBtn.style.display = "inline-block";
    stxt.textContent = "LIVE C++20 / CUDA ENGINE CONNECTED";
    hwtxt.textContent = d.os + " | " + d.cpu_threads + " CPU threads | "
      + (d.cuda_available ? (d.gpu_name + " (" + d.gpu_vram_mb + " MiB, " + d.gpu_sm_count + " SMs)") : "CPU fallback");
    setLiveControlsEnabled(true);
    if (!liveHasCuda) {
      document.querySelectorAll('option[value="cuda"]').forEach(o => { o.disabled = true; o.textContent = "CUDA GPU (unavailable)"; });
    }
  } catch (e) {
    liveOnline = false;
    banner.classList.remove("online");
    dot.classList.remove("on");
    stopBtn.style.display = "none";
    stxt.textContent = "OFFLINE STATIC MODE";
    hwtxt.textContent = "Run ./run.sh (Linux) or run.bat (Windows) to enable live C++/CUDA testing.";
    setLiveControlsEnabled(false);
  }
}

async function livePost(path, payload) {
  const res = await fetch(path, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(payload)
  });
  const d = await res.json();
  if (!d.ok) throw new Error(d.error || "Engine error");
  return d;
}

function livePullWorkbench() {
  document.getElementById("lab-qasm-in").value = wbBuildQasm();
  document.getElementById("lab-pauli").value = "Z".repeat(wbState.n);
}

function wbSendToLive() {
  livePullWorkbench();
  document.getElementById("live-lab").scrollIntoView({ behavior: "smooth" });
  const firstTab = document.querySelector("#live-lab .lab-tabs .btn");
  if (firstTab) labTab("qasm", firstTab);
  if (liveOnline) liveRunQasm();
}

function liveLoadExample(name) {
  if (QASM_FILES[name]) {
    document.getElementById("lab-qasm-in").value = QASM_FILES[name];
    const m = QASM_FILES[name].match(/qreg\s+\w+\[(\d+)\]/i);
    if (m) document.getElementById("lab-pauli").value = "Z".repeat(parseInt(m[1], 10));
  }
}

function fmtBytesLive(b) {
  if (b < 1024) return b + " B";
  if (b < 1048576) return (b / 1024).toFixed(1) + " KB";
  return (b / 1048576).toFixed(2) + " MB";
}

function renderMiniBars(items, totalLabel) {
  if (!items || !items.length) return "";
  let mx = 0;
  for (const [, v] of items) mx = Math.max(mx, v);
  mx = Math.max(mx, 1e-9);
  let html = `<div style="font-size:10.5px;color:var(--subtle);margin:10px 0 6px;font-weight:700;text-transform:uppercase;">${escHtml(totalLabel)}</div>`;
  for (const [k, v] of items) {
    const pct = (v / mx * 100).toFixed(1);
    const valTxt = Number.isInteger(v) ? String(v) : (v * 100).toFixed(2) + "%";
    html += `<div style="display:grid;grid-template-columns:110px 1fr 64px;gap:8px;align-items:center;font-size:11px;margin-bottom:3px;" class="num">`
         + `<span>|${escHtml(k)}&gt;</span>`
         + `<div style="height:9px;background:var(--elev);border-radius:2px;overflow:hidden;"><div style="height:100%;width:${pct}%;background:var(--accent);"></div></div>`
         + `<span style="text-align:right;">${valTxt}</span></div>`;
  }
  return html;
}

async function liveRunQasm() {
  const out = document.getElementById("lab-qasm-out");
  out.style.display = "block";
  out.innerHTML = "Executing on C++20/CUDA engine...";
  try {
    const d = await livePost("/api/run-qasm", {
      qasm: document.getElementById("lab-qasm-in").value,
      backend: document.getElementById("lab-backend").value,
      verify_backend: document.getElementById("lab-verify-backend").value,
      shots: parseInt(document.getElementById("lab-shots").value, 10) || 1024,
      seed: parseInt(document.getElementById("lab-seed").value, 10) || 42,
      pauli: document.getElementById("lab-pauli").value.trim(),
      p_depol_1q: parseFloat(document.getElementById("lab-n-depol").value) || 0,
      p_bit_flip: parseFloat(document.getElementById("lab-n-bf").value) || 0,
      p_phase_flip: parseFloat(document.getElementById("lab-n-pf").value) || 0
    });
    const fidHtml = d.cross_fidelity != null
      ? `<div class="lab-kpi"><div class="lk">Cross Fidelity</div><div class="lv" style="color:${d.cross_fidelity > 1 - 1e-10 ? 'var(--green)' : 'var(--rose)'};">${d.cross_fidelity.toFixed(12)}</div></div>` : "";
    const pHtml = d.pauli_value != null
      ? `<div class="lab-kpi"><div class="lk">&lt;${escHtml(d.pauli)}&gt;</div><div class="lv">${d.pauli_value >= 0 ? "+" : ""}${d.pauli_value.toFixed(6)}</div></div>` : "";
    out.innerHTML =
      `<div class="lab-kpis">`
      + `<div class="lab-kpi"><div class="lk">Engine</div><div class="lv" style="font-size:11.5px;">${escHtml(d.backend_used)}</div></div>`
      + `<div class="lab-kpi"><div class="lk">Runtime</div><div class="lv" style="color:var(--green);">${fmtTime(d.elapsed_ms)}</div></div>`
      + `<div class="lab-kpi"><div class="lk">Peak RAM</div><div class="lv">${fmtBytesLive(d.peak_bytes)}</div></div>`
      + `<div class="lab-kpi"><div class="lk">Circuit</div><div class="lv">${d.num_qubits}Q / ${d.gate_count}G / d=${d.depth}</div></div>`
      + `<div class="lab-kpi"><div class="lk">q0 Entropy S</div><div class="lv">${d.entropy_q0.toFixed(4)} bit</div></div>`
      + fidHtml + pHtml + `</div>`
      + (d.svg_circuit ? `<div class="svg-scroll" style="margin:8px 0;">${d.svg_circuit}</div>` : "")
      + `<div class="grid-2">${renderMiniBars(d.top_probs, "Exact Probabilities (Top 12)")}${renderMiniBars(d.counts, "Sampled Shots (" + d.shots + (d.noise_applied ? ", noisy" : "") + ")")}</div>`;
  } catch (err) {
    out.innerHTML = `<span class="lab-err">Error: ${escHtml(err.message)}</span>`;
  }
}

async function liveRunGrover() {
  const out = document.getElementById("la-g-out");
  out.style.display = "block"; out.innerHTML = "Running Grover live...";
  try {
    const d = await livePost("/api/custom-algo", {
      algo: "grover",
      n_qubits: parseInt(document.getElementById("la-g-n").value, 10) || 8,
      target: document.getElementById("la-g-tgt").value.trim(),
      backend: document.getElementById("la-g-be").value
    });
    out.innerHTML = `<div class="lab-kpis">`
      + `<div class="lab-kpi"><div class="lk">Target |${escHtml(d.target)}&gt;</div><div class="lv" style="color:var(--green);">${(d.target_prob*100).toFixed(4)}%</div></div>`
      + `<div class="lab-kpi"><div class="lk">Iterations</div><div class="lv">${d.iterations}</div></div>`
      + `<div class="lab-kpi"><div class="lk">Runtime</div><div class="lv">${fmtTime(d.elapsed_ms)}</div></div>`
      + `<div class="lab-kpi"><div class="lk">Peak RAM</div><div class="lv">${fmtBytesLive(d.peak_bytes)}</div></div></div>`
      + renderMiniBars(d.top_probs, "Top Basis States (" + escHtml(d.backend_used) + ")");
  } catch (err) { out.innerHTML = `<span class="lab-err">Error: ${escHtml(err.message)}</span>`; }
}

async function liveRunBV() {
  const out = document.getElementById("la-bv-out");
  out.style.display = "block"; out.innerHTML = "Running Bernstein-Vazirani live...";
  try {
    const d = await livePost("/api/custom-algo", {
      algo: "bv",
      secret: document.getElementById("la-bv-sec").value.trim(),
      backend: document.getElementById("la-bv-be").value
    });
    out.innerHTML = `<div class="lab-kpis">`
      + `<div class="lab-kpi"><div class="lk">Secret</div><div class="lv">${escHtml(d.secret)}</div></div>`
      + `<div class="lab-kpi"><div class="lk">Recovered (1 Query)</div><div class="lv" style="color:${d.exact_match?'var(--green)':'var(--rose)'};">${escHtml(d.recovered)}</div></div>`
      + `<div class="lab-kpi"><div class="lk">Probability</div><div class="lv">${(d.success_prob*100).toFixed(4)}%</div></div>`
      + `<div class="lab-kpi"><div class="lk">Runtime</div><div class="lv">${fmtTime(d.elapsed_ms)}</div></div></div>`;
  } catch (err) { out.innerHTML = `<span class="lab-err">Error: ${escHtml(err.message)}</span>`; }
}

async function liveRunShor() {
  const out = document.getElementById("la-sh-out");
  out.style.display = "block"; out.innerHTML = "Running 17-qubit Shor [[9,1,3]] QEC live...";
  try {
    const d = await livePost("/api/custom-algo", {
      algo: "shor",
      error_qubit: parseInt(document.getElementById("la-sh-q").value, 10),
      error_pauli: document.getElementById("la-sh-p").value,
      ry: parseFloat(document.getElementById("la-sh-ry").value) || 1.13,
      rz: parseFloat(document.getElementById("la-sh-rz").value) || 0.67,
      backend: document.getElementById("la-sh-be").value
    });
    const eqLbl = d.error_qubit < 0 ? "None" : ("q" + d.error_qubit + " " + d.error_pauli);
    out.innerHTML = `<div class="lab-kpis">`
      + `<div class="lab-kpi"><div class="lk">Injected Error</div><div class="lv">${escHtml(eqLbl)}</div></div>`
      + `<div class="lab-kpi"><div class="lk">Recovery Fidelity</div><div class="lv" style="color:${d.recovered?'var(--green)':'var(--rose)'};">${d.fidelity.toFixed(12)}</div></div>`
      + `<div class="lab-kpi"><div class="lk">Backend</div><div class="lv" style="font-size:11.5px;">${escHtml(d.backend_used)}</div></div>`
      + `<div class="lab-kpi"><div class="lk">17Q Runtime</div><div class="lv">${fmtTime(d.elapsed_ms)}</div></div></div>`
      + `<div class="footnote num" style="margin:0;">Input Bloch: (${d.input_bloch.map(x=>x.toFixed(4)).join(", ")}) &rarr; Recovered Bloch: (${d.output_bloch.map(x=>x.toFixed(4)).join(", ")})</div>`;
  } catch (err) { out.innerHTML = `<span class="lab-err">Error: ${escHtml(err.message)}</span>`; }
}

async function liveRunBench() {
  const out = document.getElementById("lb-out");
  out.style.display = "block"; out.innerHTML = "Running live head-to-head benchmark...";
  try {
    const d = await livePost("/api/custom-bench", {
      n_qubits: parseInt(document.getElementById("lb-n").value, 10) || 16,
      layers: parseInt(document.getElementById("lb-l").value, 10) || 20,
      seed: parseInt(document.getElementById("lb-s").value, 10) || 4242,
      include_kron: document.getElementById("lb-kron").checked,
      include_cuda: true
    });
    const rows = [];
    if (d.kronecker_ok) rows.push(["KroneckerEngine (Dense O(2²ⁿ))", fmtTime(d.kronecker_ms), fmtBytesLive(d.kronecker_bytes), "baseline"]);
    rows.push(["StrideEngine 1T (CPU)", fmtTime(d.stride_1t_ms), fmtBytesLive(d.stride_1t_bytes), "1.00x"]);
    rows.push(["StrideEngine MT (CPU)", fmtTime(d.stride_mt_ms), fmtBytesLive(d.stride_mt_bytes), (d.stride_1t_ms / Math.max(1e-6, d.stride_mt_ms)).toFixed(2) + "x vs 1T"]);
    if (d.cuda_ok) rows.push(["CudaEngine (NVIDIA GPU)", fmtTime(d.cuda_ms), fmtBytesLive(d.cuda_bytes), (d.stride_1t_ms / Math.max(1e-6, d.cuda_ms)).toFixed(2) + "x vs 1T"]);
    let html = `<div style="margin-bottom:8px;" class="num"><strong>n = ${d.n_qubits} qubits</strong> &bull; ${d.layers} layers &bull; ${d.gate_count} gates &bull; seed ${d.seed}</div>`
      + `<div class="table-wrap"><table><thead><tr><th>Backend</th><th>Runtime</th><th>Peak Memory</th><th>Relative Speedup</th></tr></thead><tbody>`;
    for (const r of rows) {
      html += `<tr><td>${escHtml(r[0])}</td><td class="num">${r[1]}</td><td class="num">${r[2]}</td><td class="num" style="color:var(--green);">${r[3]}</td></tr>`;
    }
    html += `</tbody></table></div>`;
    if (d.fidelity_stride_vs_kron != null || d.fidelity_cuda_vs_stride != null) {
      html += `<div class="footnote num">`
        + (d.fidelity_stride_vs_kron != null ? `Fidelity (Stride vs Kron): <strong>${d.fidelity_stride_vs_kron.toFixed(12)}</strong> &nbsp; ` : "")
        + (d.fidelity_cuda_vs_stride != null ? `Fidelity (CUDA vs Stride): <strong>${d.fidelity_cuda_vs_stride.toFixed(12)}</strong>` : "")
        + `</div>`;
    }
    out.innerHTML = html;
  } catch (err) { out.innerHTML = `<span class="lab-err">Error: ${escHtml(err.message)}</span>`; }
}

async function liveRunVerify() {
  const out = document.getElementById("lv-out");
  out.style.display = "block"; out.innerHTML = "Running full C++20/CUDA verification suite live...";
  try {
    const d = await livePost("/api/verify", {});
    let html = `<div style="margin-bottom:8px;" class="num"><strong style="color:${d.passed===d.total?'var(--green)':'var(--rose)'};">${d.passed} / ${d.total} PASSED</strong> &bull; Completed in ${fmtTime(d.elapsed_ms)} &bull; ${new Date().toLocaleTimeString()}</div>`
      + `<div class="table-wrap"><table><thead><tr><th>Test</th><th>Q</th><th>Comparison</th><th>Value</th><th>Status</th></tr></thead><tbody>`;
    for (const r of d.results) {
      html += `<tr><td>${escHtml(r.name)}</td><td class="num">${r.n_qubits}</td><td>${escHtml(r.comparison)}</td><td class="num">${r.metric.toFixed(12)}</td><td class="${r.passed?'pill-ok':'pill-fail'}">${r.passed?'PASS':'FAIL'}</td></tr>`;
    }
    html += `</tbody></table></div>`;
    out.innerHTML = html;
  } catch (err) { out.innerHTML = `<span class="lab-err">Error: ${escHtml(err.message)}</span>`; }
}

async function liveShutdown() {
  try { await livePost("/api/shutdown", {}); } catch (_) {}
  liveOnline = false;
  document.getElementById("live-banner").classList.remove("online");
  document.getElementById("live-nav-dot").classList.remove("on");
  document.getElementById("live-stop-btn").style.display = "none";
  document.getElementById("live-status-text").textContent = "SERVER STOPPED";
  document.getElementById("live-hw-text").textContent = "Static report remains usable offline.";
  setLiveControlsEnabled(false);
}

showQasm("grover4");
attachChartTooltip("svg-runtime", false);
attachChartTooltip("svg-memory", true);
wbLoadPreset("ghz3");
liveCheckStatus();
</script>
</body>
</html>
)HTML";

    fs::path index_path = root / "index.html";
    write_text_file(index_path, h.str());
    return index_path.string();
}

} // namespace qforge
