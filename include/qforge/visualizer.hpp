#pragma once

#include "qforge/algorithms.hpp"
#include "qforge/circuit.hpp"
#include "qforge/types.hpp"

#include <map>
#include <string>
#include <utility>
#include <vector>

namespace qforge {

// Zero-dependency scientific SVG & offline interactive HTML5 dashboard generator.
std::string render_circuit_svg(
    const QuantumCircuit& qc,
    const std::string& title = "",
    int max_cols = 34,
    bool fixed_width_mode = false);

std::string render_histogram_svg(
    const std::string& title,
    const std::vector<std::pair<std::string, double>>& bars,
    const std::string& accent_color = "#3b82f6");

std::string render_bloch_svg(
    const std::string& title,
    const double input_bloch[3],
    const double output_bloch[3]);

std::string render_scaling_runtime_svg(const std::vector<BenchmarkRow>& rows);
std::string render_scaling_memory_svg(const std::vector<BenchmarkRow>& rows);
std::string render_qec_curve_svg(const std::vector<QecErrorRow>& rows);

// Writes report/index.html, report/svg/*.svg (16 SVGs), and report/qasm/*.qasm (5 files).
// Returns the full path to index.html.
std::string export_full_report(
    const std::string& output_dir,
    const HardwareInfo& hw,
    const std::vector<VerificationResult>& verification,
    const DemoBundle& demos,
    const std::vector<BenchmarkRow>& benchmarks);

} // namespace qforge
